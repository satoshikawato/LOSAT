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
            entry_lookups(entry).all,
            want,
            "{}",
            String::from_utf8_lossy(entry)
        );
    }
    let dir = crate::utils::test_dir::TempDir::unique("d41-entry-batch");
    let file = dir.join("ids.txt");
    std::fs::write(&file, "n3\n1001 1-5\n").unwrap();
    assert_eq!(
        entry_batch_lookups(file.as_os_str()).all,
        kinds(true, true, false, false, true)
    );
    // The standard input and a file that is not a regular one are read by the run alone: every
    // kind. A missing file stops the run before any lookup: none.
    assert_eq!(entry_batch_lookups(OsStr::new("-")), EntryLookups::ALL);
    assert_eq!(entry_batch_lookups(dir.as_os_str()), EntryLookups::ALL);
    assert_eq!(
        entry_batch_lookups(dir.join("nosuch.txt").as_os_str()),
        EntryLookups::NONE
    );
}

// Row D35-ORD0: the lookups of `-entry` and `-entry_batch` keep the order of their ids. A version 4
// lookup stops the run at the first id whose simplification throws (`gnl|BL_ORD_ID|0`, whose tag
// stays text): it looks up the ids before it alone. A version 5 one skips that id and looks every
// other up.
#[test]
fn entry_lookups_stop_a_version4_lookup_at_an_id_that_throws() {
    let string = EntryKinds {
        string: true,
        ..EntryKinds::NONE
    };
    let ord0_first = entry_lookups(b"gnl|BL_ORD_ID|0,n3");
    assert_eq!(
        ord0_first,
        EntryLookups {
            all: string,
            v4: EntryKinds::NONE,
            v4_throws: true,
            v4_by_line: EntryKinds::NONE,
            v4_by_line_throws: true,
        }
    );
    let ord0_last = entry_lookups(b"n3,gnl|BL_ORD_ID|0,gnl|ti|7");
    assert!(ord0_last.v4_throws);
    assert_eq!(ord0_last.v4, string);
    assert!(ord0_last.all.ti && ord0_last.all.string);
    // An ordinal id that a version 4 lookup reads does not throw.
    let ord3 = entry_lookups(b"gnl|BL_ORD_ID|3,n3");
    assert!(!ord3.v4_throws);
    assert_eq!(ord3.v4, ord3.all);
    // A later input of the request is looked up only where no earlier one stopped the lookup.
    let mut merged = ord0_first;
    merged.merge(EntryLookups::ALL);
    assert_eq!(merged.v4, EntryKinds::NONE);
    assert_eq!(merged.all, EntryKinds::ALL);
    let mut merged = EntryLookups::NONE;
    merged.merge(ord0_last);
    assert_eq!(merged, ord0_last);
    // A batch file keeps its line order.
    let dir = crate::utils::test_dir::TempDir::unique("d35-ord0-batch");
    let file = dir.join("ids.txt");
    std::fs::write(&file, "gnl|BL_ORD_ID|0\nn3\n").unwrap();
    assert_eq!(entry_batch_lookups(file.as_os_str()), ord0_first);
}

// Review r1 M-1 of PR #2317: line by line (`-entry_batch -get_dups`) the run checks the mask
// algorithm of a line's format before it looks the line's id up, and skips the line where the
// database lacks it (blastdbcmd.cpp:456-460, `s_IsMaskAlgoIdValid` :258-269): a throwing id on a
// line whose format names an algorithm (a word that reads as an id of 0 or more) ends the
// line-by-line lookups no more, as the check does not read the database's algorithms. The batch
// without `-get_dups` looks every id up before any format (:399-407), so its lookups end there
// still.
#[test]
fn a_batch_line_that_its_mask_algorithm_may_skip_ends_no_line_by_line_lookup() {
    let string = EntryKinds {
        string: true,
        ..EntryKinds::NONE
    };
    let dir = crate::utils::test_dir::TempDir::unique("d35-ord0-format");
    let file = dir.join("ids.txt");
    for (text, by_line_ends) in [
        ("gnl|BL_ORD_ID|0 7\nn3\n", false),
        ("gnl|BL_ORD_ID|0\t1-5 minus 0\nn3\n", false),
        ("gnl|BL_ORD_ID|0\nn3\n", true),
        ("gnl|BL_ORD_ID|0 1-5\nn3\n", true),
        ("gnl|BL_ORD_ID|0 minus\nn3\n", true),
        ("gnl|BL_ORD_ID|0 x\nn3\n", true),
    ] {
        std::fs::write(&file, text).unwrap();
        let lookups = entry_batch_lookups(file.as_os_str());
        assert!(lookups.v4_throws, "{text:?}");
        assert_eq!(lookups.v4, EntryKinds::NONE, "{text:?}");
        let by_line = if by_line_ends {
            EntryKinds::NONE
        } else {
            string
        };
        assert_eq!(lookups.v4_by_line, by_line, "{text:?}");
        assert_eq!(lookups.all, string, "{text:?}");
    }
    // A line that the run surely looks up ends them where its id throws, after a skipped one too.
    std::fs::write(&file, "gnl|BL_ORD_ID|0 7\nn3\ngnl|BL_ORD_ID|0\ngnl|ti|7\n").unwrap();
    let lookups = entry_batch_lookups(file.as_os_str());
    assert_eq!(lookups.v4_by_line, string);
    assert!(lookups.all.ti);
    // `-entry` has no format: its ids end at the first that throws.
    let entry = entry_lookups(b"gnl|BL_ORD_ID|0,n3");
    assert_eq!(entry.v4_by_line, EntryKinds::NONE);
}

// The words of a batch line's format, the one reader for the run and the `-logfile` check: a word
// with a `-` is the range, `minus` the strand of a nucleotide database (the id -1 of a protein
// one), any other the mask algorithm id that `NStr::StringToNonNegativeInt` reads.
#[test]
fn batch_format_words_read_as_the_run_reads_them() {
    // A function, not a closure: the words borrow the format, which a closure's elided parameter
    // lifetime cannot return.
    fn words(format: &[u8], protein: bool) -> Vec<FormatWord<'_>> {
        format_words(format, protein).collect()
    }
    assert_eq!(
        words(b"1-5 \tMinus 3", false),
        [
            FormatWord::Range(b"1-5"),
            FormatWord::Minus,
            FormatWord::MaskAlgo(3)
        ]
    );
    assert_eq!(
        words(b"1-5 minus x", true),
        [
            FormatWord::Range(b"1-5"),
            FormatWord::MaskAlgo(-1),
            FormatWord::MaskAlgo(-1)
        ]
    );
    for (format, checks) in [
        (&b""[..], false),
        (b"1-5", false),
        (b"minus", false),
        (b"x", false),
        (b"0", true),
        (b"1-5 minus 7", true),
    ] {
        assert_eq!(
            format_checks_mask_algo(format),
            checks,
            "{:?}",
            String::from_utf8_lossy(format)
        );
    }
}
