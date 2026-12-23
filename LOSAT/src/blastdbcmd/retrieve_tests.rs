use super::*;

#[test]
fn version5_keys_are_preprocessed_as_ncbi_s() {
    let key = preprocess_accession_for_v5;
    assert_eq!(key(b"p69905"), b"P69905");
    assert_eq!(key(b"np_000002.1"), b"NP_000002.1");
    assert_eq!(key(b"sp|P99999.2|TEST_HUMAN"), b"P99999.2");
    assert_eq!(key(b"pdb|1ABC|A"), b"1ABC_A");
    assert_eq!(key(b"28zx_m"), b"28zx_m");
    assert_eq!(key(b"lcl|myprot9"), b"myprot9");
    assert_eq!(key(b"gnl|mydb|prot10"), b"mydb:prot10");
    assert_eq!(key(b"gnl|BL_ORD_ID|3"), b"BL_ORD_ID:3");
    assert_eq!(key(b"pir||s00007"), b"pir||s00007");
    assert_eq!(key(b"gi|123456"), b"123456");
    assert_eq!(key(b"mydb:prot10"), b"MYDB:PROT10");
}

/// The answers of `x_GetOids` in the fixture database `name` (version 4) of
/// `tests/blastdbcmd/db`.
fn v4_oids(name: &str) -> impl Fn(&str) -> String {
    let path = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/blastdbcmd/db")
        .join(name);
    let db = SeqDb::open(path.to_str().unwrap(), SeqType::Protein).unwrap();
    assert!(!db.is_version5());
    move |id: &str| {
        let ids = DbIds {
            lookup: Some(db.id_lookup().unwrap()),
            version5: false,
        };
        match get_oids(&ids, id.as_bytes()) {
            Lookup::Oids(oids) => format!("oids {oids:?}"),
            Lookup::NotFound(acc) => format!("not found {}", String::from_utf8_lossy(&acc)),
            Lookup::Stop(Stop::Ncbi(message)) => format!("error {message}"),
            Lookup::Stop(Stop::NcbiBytes(message)) => {
                format!("error {}", String::from_utf8_lossy(&message))
            }
            Lookup::Stop(stop) => format!("{stop:?}"),
        }
    }
}

/// NCBI's version check of an accession (`x_CheckVersions`) reads the header of each
/// candidate (`GetSeqIDs`), and its read of a record with a UTF8String title posts NCBI's
/// warning before the lookup's own message (review 2 of RG-T5d, D2): `IdLookup::take_utf8`
/// names the read; a lookup of the stored version reads no header.
#[cfg(unix)]
#[test]
fn the_version_check_of_an_accession_notes_its_utf8_string_reads() {
    // The title tag of OID 1 (`XP_800001.1 dup one a`) made a UTF8String's.
    let dir = crate::utils::test_dir::d4_with_utf8_title("vcheck-utf8");
    let db = SeqDb::open(dir.join("d4").to_str().unwrap(), SeqType::Protein).unwrap();
    let lookup = db.id_lookup().unwrap();
    // A version that no sequence holds: the candidates' headers (`XP_800001.1` and `.2`, OIDs 1
    // and 256) are read, the first with the warning.
    assert!(accession_to_oids_v4(&lookup, b"XP_800001.3")
        .unwrap()
        .is_empty());
    let note = lookup.take_utf8().expect("the read of OID 1");
    assert_eq!(
        db.take_utf8_post_at(note.at).as_deref(),
        Some("Blast-def-line-set.E.title")
    );
    assert!(lookup.take_utf8().is_none());
    // The stored version: no header is read.
    assert_eq!(
        accession_to_oids_v4(&lookup, b"XP_800001.1").unwrap(),
        vec![1]
    );
    assert!(lookup.take_utf8().is_none());
}

#[test]
fn ordinal_ids_of_version4_are_read_without_files() {
    let oids = v4_oids("p4n");
    assert_eq!(oids("gnl|BL_ORD_ID|3"), "oids [3]");
    assert_eq!(oids("gnl|BL_ORD_ID|3|"), "oids [3]");
    assert_eq!(oids("gnl|BL_ORD_ID|3\r"), "oids [3]");
    assert_eq!(oids("gnl|BL_ORD_ID|999"), "not found gnl|BL_ORD_ID|999");
    assert_eq!(oids(" gnl|BL_ORD_ID|1"), "not found  gnl|BL_ORD_ID|1");
    assert_eq!(oids("GNL|bl_ord_id|3"), "not found GNL|bl_ord_id|3");
    assert_eq!(oids("3"), "not found 3");
    assert_eq!(oids("myprot9"), "not found myprot9");
    assert_eq!(oids(""), "not found ");
    for tag in ["0", "-1", "abc", "03"] {
        assert_eq!(
            oids(&format!("gnl|BL_ORD_ID|{tag}")),
            "error CObject_id::GetId(): Invalid choice selection: NCBI-General::Object-id.str"
        );
    }
}

#[test]
fn ids_of_a_parsed_version4_database_are_looked_up_in_its_isams() {
    let oids = v4_oids("p4");
    assert_eq!(oids("gnl|BL_ORD_ID|3"), "oids [3]");
    assert_eq!(oids("XP_000020.1"), oids("xp_000020.1"));
    assert!(oids("XP_000020.1").starts_with("oids ["));
    assert_eq!(oids("1819"), oids("gi|1819"));
    assert!(oids("1819").starts_with("oids ["));
    assert_eq!(oids("NOSUCH9"), "not found NOSUCH9");
}

#[test]
fn batch_lines_split_in_two() {
    let dir = crate::utils::test_dir::temp_dir().join(format!(
        "losat_bdc_batch_{}",
        crate::utils::test_dir::process_id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let file = dir.join("b.txt");
    std::fs::write(
        &file,
        "gnl|BL_ORD_ID|3\n  gnl|BL_ORD_ID|4\t3-\t\n\n   \nx 1-5 21\r\n",
    )
    .unwrap();
    let lines = read_batch(
        "entry_batch",
        file.as_os_str(),
        &mut Cin::new(&mut std::io::empty()),
    )
    .unwrap();
    // The `\r` of `\r\n` stays on Linux and goes on Windows and macOS (`NcbiGetlineEOL`).
    let crlf_rest = match LineEnds::HOST {
        LineEnds::Unix => "1-5 21\r",
        LineEnds::Windows | LineEnds::Darwin => "1-5 21",
    };
    assert_eq!(
        lines,
        [
            ("gnl|BL_ORD_ID|3", ""),
            ("gnl|BL_ORD_ID|4", "3-"),
            ("x", crlf_rest),
        ]
        .map(|(id, rest)| (id.as_bytes().to_vec(), rest.as_bytes().to_vec()))
    );
    std::fs::remove_dir_all(&dir).unwrap();
    assert!(
        matches!(read_batch("entry_batch", std::ffi::OsStr::new("in/nosuch.txt"), &mut Cin::new(&mut std::io::empty())),
            Err(Stop::NcbiBytes(message))
        if message == b"Argument \"entry_batch\". File is not accessible:  `in/nosuch.txt'")
    );
}

#[test]
fn the_output_reads_what_its_format_writes() {
    // Line WQA D26 (R-D26r3 M1): what a retrieval reads of each sequence, by its `-outfmt`
    // (traced: `%l` reads a nucleotide volume's sequence file, `%h` the letters, `%b` the
    // definition lines and the letters without the masked letters).
    let none = OutputReads {
        headers: false,
        letters: false,
        lengths: false,
        masks: false,
        masked_letters: false,
        tax_names: false,
    };
    let reads = |outfmt: &str| OutputReads::of_outfmt(outfmt.as_bytes());
    assert_eq!(reads("%f"), OutputReads::FASTA);
    assert_eq!(reads("x %f %l"), OutputReads::FASTA);
    assert_eq!(
        reads("%b"),
        OutputReads {
            masked_letters: false,
            ..OutputReads::FASTA
        }
    );
    assert_eq!(
        reads("%s"),
        OutputReads {
            letters: true,
            masked_letters: true,
            ..none
        }
    );
    assert_eq!(
        reads("%h"),
        OutputReads {
            letters: true,
            ..none
        }
    );
    assert_eq!(
        reads("%l"),
        OutputReads {
            lengths: true,
            ..none
        }
    );
    assert_eq!(
        reads("%a %m"),
        OutputReads {
            headers: true,
            masks: true,
            ..none
        }
    );
    // `%d` makes the whole format: the definition lines.
    assert_eq!(
        reads("%s %d"),
        OutputReads {
            headers: true,
            ..none
        }
    );
    // Line WQA D35 (R-D35r1a M1): the specifiers of the taxonomy's names look them up in the
    // taxonomy name database (`GetTaxInfo`); the taxid `%T` and the accession `%a` do not.
    for outfmt in ["%L", "%B", "%K", "%S", "%C", "%N"] {
        assert_eq!(
            reads(outfmt),
            OutputReads {
                headers: true,
                tax_names: true,
                ..none
            },
            "{outfmt}"
        );
    }
    for outfmt in ["%T", "%a", "%X"] {
        assert_eq!(
            reads(outfmt),
            OutputReads {
                headers: true,
                ..none
            },
            "{outfmt}"
        );
    }
    assert_eq!(reads("%o"), none);
    assert_eq!(reads("%%s"), none);
    // Formats the request refuses read nothing.
    assert_eq!(reads("%f %b"), none);
    assert_eq!(reads("no specifier"), none);
}

// Line WQA D41: the id kinds that `-entry` and `-entry_batch` look up decide which id index files
// the `-logfile` check counts. A bare number is a GI first and a string id after; a `gnl|ti|` id
// falls back to the string index of a volume without a trace-id index; an ordinal id reads none.
#[test]
fn entry_ids_name_the_kinds_of_index_they_look_up() {
    let kinds = |string, gi, ti, oid, numeric| EntryKinds {
        string,
        gi,
        ti,
        pig: false,
        oid,
        numeric,
        numeric_label: false,
        ti_string_fallback: ti,
    };
    let rows: [(&[u8], EntryKinds); 7] = [
        // A version 5 volume looks `gi|1001` up as the accession `1001` too (review r1a L4).
        (
            b"gi|1001",
            EntryKinds {
                numeric_label: true,
                ..kinds(false, true, false, false, false)
            },
        ),
        (b"1001", kinds(false, true, false, false, true)),
        (b"gnl|ti|7", kinds(false, false, true, false, false)),
        (b"gnl|BL_ORD_ID|3", kinds(false, false, false, true, false)),
        (b"n3", kinds(true, false, false, false, false)),
        (b"n3,1001", kinds(true, true, false, false, true)),
        (
            b"gnl|PIG|5",
            EntryKinds {
                pig: true,
                ..EntryKinds::default()
            },
        ),
    ];
    for (entry, want) in rows {
        assert_eq!(
            entry_kinds(entry),
            want,
            "{}",
            String::from_utf8_lossy(entry)
        );
    }
    let dir = crate::utils::test_dir::TempDir::unique("d41-entry-batch");
    let file = dir.join("ids.txt");
    std::fs::write(&file, "n3\n1001 1-5\n").unwrap();
    assert_eq!(
        entry_batch_kinds(file.as_os_str()),
        kinds(true, true, false, false, true)
    );
    // The standard input and a file that is not a regular one are read by the run alone: every
    // kind. A missing file stops the run before any lookup: none.
    assert_eq!(entry_batch_kinds(OsStr::new("-")), EntryKinds::ALL);
    assert_eq!(entry_batch_kinds(dir.as_os_str()), EntryKinds::ALL);
    assert_eq!(
        entry_batch_kinds(dir.join("nosuch.txt").as_os_str()),
        EntryKinds::default()
    );
}

// Line DBID item seqrank-env (review 2 B2, row SRE10): the `-logfile` check ranks the ids of
// `-entry` with the run's settled rank, which reads nothing, so the run's first read of an
// unreadable rank stays for its lookup, where NCBI's read fails.
#[test]
fn the_logfile_check_leaves_the_run_rank_unread() {
    use crate::seqid::rank::{enter, may_fail, read, GiRank, RunRank};
    let _run = enter(RunRank::new(GiRank::unreadable(
        "SEQ_ID_PREFER_ACCESSION_OVER_GI",
        "PreferAccessionOverGi",
        crate::ncbi_str::string_to_int(b"junk", 0).unwrap_err(),
        GiRank::Last,
    )));
    assert_eq!(
        entry_kinds(b"gi|111"),
        EntryKinds {
            gi: true,
            numeric_label: true,
            ..EntryKinds::default()
        }
    );
    assert!(may_fail());
    assert!(read().is_err());
}
