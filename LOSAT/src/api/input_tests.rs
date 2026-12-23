use super::*;

// Test protein: N-terminal part of E. coli AsnA (RefSeq NP_418200.1), Cys51 changed to Ala.
const PROTEIN: &[u8] =
    b">p1 a protein\nMKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQ\n";

#[test]
fn records_carry_the_readers_local_ids_and_titles() {
    let query = read_fasta(Program::Blastp, Role::Query, PROTEIN).unwrap();
    let subject = read_fasta(Program::Blastp, Role::Subject, PROTEIN).unwrap();
    assert_eq!(query.len(), 1);
    assert_eq!(query[0].local_id, "Query_1");
    assert_eq!(subject[0].local_id, "Subject_1");
    assert_eq!(query[0].title(), b"p1 a protein");
    assert_eq!(query[0].seq().len(), 66);
    // An input of white space only has no record; an empty input neither.
    assert!(read_fasta(Program::Blastn, Role::Query, b" \n\t\n")
        .unwrap()
        .is_empty());
    assert!(read_fasta(Program::Blastn, Role::Query, b"")
        .unwrap()
        .is_empty());
}

#[test]
fn the_readers_flags_follow_the_programs_molecules() {
    assert!(!is_protein(Program::Blastn, Role::Query));
    assert!(!is_protein(Program::Blastn, Role::Subject));
    assert!(is_protein(Program::Blastp, Role::Query));
    assert!(is_protein(Program::Blastp, Role::Subject));
    assert!(!is_protein(Program::Blastx, Role::Query));
    assert!(is_protein(Program::Blastx, Role::Subject));
    assert!(is_protein(Program::Tblastn, Role::Query));
    assert!(!is_protein(Program::Tblastn, Role::Subject));
    assert!(!is_protein(Program::Tblastx, Role::Query));
    assert!(!is_protein(Program::Tblastx, Role::Subject));
}

#[test]
fn a_reader_error_is_the_command_lines_message() {
    // A first line that is neither a defline nor plausible data (`!`, `#` and `;` open
    // comment lines): NCBI's CFastaReader error, with the CLI's prefix.
    let error = read_fasta(Program::Blastn, Role::Query, b"xyz{}[]|~`^&*()=+\n");
    match error {
        Err(error @ Error::Input(_)) => {
            let message = error.to_string();
            assert!(
                // NCBI's text in LOSAT's words (`crate::wording::losat_text`).
                message.starts_with(&*crate::wording::losat_text(
                    "LOSAT query error: CFastaReader: Near line 1"
                )),
                "{message}"
            );
            assert!(!message.ends_with('\n'));
        }
        other => panic!("expected a reader error, got {other:?}"),
    }
}

#[test]
fn a_file_reads_as_the_command_line_opens_it() {
    use std::io::Write;
    let directory = crate::utils::test_dir::temp_dir().join(format!(
        "losat-read-input-file-{}",
        crate::utils::test_dir::process_id()
    ));
    std::fs::create_dir_all(&directory).unwrap();
    let plain = directory.join("q.fa");
    std::fs::write(&plain, PROTEIN).unwrap();
    assert_eq!(read_input_file(Role::Query, &plain).unwrap(), PROTEIN);
    let packed = directory.join("q.fa.gz");
    let mut encoder = flate2::write::GzEncoder::new(
        std::fs::File::create(&packed).unwrap(),
        flate2::Compression::default(),
    );
    encoder.write_all(PROTEIN).unwrap();
    encoder.finish().unwrap();
    assert_eq!(read_input_file(Role::Subject, &packed).unwrap(), PROTEIN);
    let missing = directory.join("none.fa");
    let error = read_input_file(Role::Subject, &missing).unwrap_err();
    assert_eq!(
        error,
        Error::Input(
            format!(
                "Command line argument error: Argument \"subject\". File is not accessible:  `{}'",
                missing.display()
            )
            .into()
        )
    );
    // A name that is not UTF-8 keeps its bytes, as on the command line (line LIB-B).
    #[cfg(unix)]
    {
        use std::os::unix::ffi::OsStrExt;
        let missing = directory.join(std::ffi::OsStr::from_bytes(b"none\xE9.fa"));
        let error = read_input_file(Role::Query, &missing).unwrap_err();
        let expected = [
            b"Command line argument error: Argument \"query\". File is not accessible:  `"
                .as_slice(),
            missing.as_os_str().as_bytes(),
            b"'",
        ]
        .concat();
        assert_eq!(error, Error::Input(expected));
    }
    std::fs::remove_dir_all(&directory).unwrap();
}

#[test]
fn inputs_default_names_are_query_and_subject() {
    let records = read_fasta(Program::Blastp, Role::Query, PROTEIN).unwrap();
    let inputs = Inputs::new(&records, &records);
    assert_eq!(
        (inputs.query_name, inputs.subject_name),
        ("query", "subject")
    );
    let named = inputs.named("q.faa", "s.faa");
    assert_eq!((named.query_name, named.subject_name), ("q.faa", "s.faa"));
}

// Line RG-XT item X7-6: a query whose Seq-id a subject record holds with other letters. The
// reading keeps the ids that found it (`InputRecords::id_scope`, which `read_search_inputs` no
// longer refuses); `read_inputs`, whose records leave those ids, refuses it, and so does a search
// of the records without them where their subjects find it (`api::run::check_inputs`), not where
// they do not.
#[test]
fn a_query_found_as_a_subject_keeps_the_ids_of_its_reading() {
    let search = crate::api::validate(Program::Blastp, &["-parse_deflines"]).unwrap();
    let subject: &[u8] = b">lcl|k1 s\nMKTAYIAKQRQISFVKSHFSRQLEERLGLIEV\n";
    let query: &[u8] =
        b">lcl|k1 q\nMKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQ\n\
          >lcl|k2 q\nMKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAP\n";
    let records = read_input_records(&search, query, subject).unwrap();
    assert!(records
        .id_scope
        .as_deref()
        .is_some_and(crate::seqid::id_scope::IdScope::differs));
    assert_eq!(records.query_end, QueryEnd::Input);
    let refusal = "a query and a subject record have the Seq-id lcl|k1 under -parse_deflines \
                   (NCBI BLAST+ shows them as one sequence); this is not supported by LOSAT's \
                   BLASTP";
    let error = read_inputs(&search, query, subject).unwrap_err();
    assert!(matches!(error, Error::Input(_)), "{error:?}");
    assert_eq!(error.to_string(), refusal);
    // The net: the records without the ids of their reading.
    let check = |inputs: Inputs<'_>| {
        crate::api::run::check_inputs(
            &search,
            inputs,
            &[crate::blastinput::app::output_format::TABULAR],
        )
        .map_err(|(refusal, _)| refusal)
    };
    let lost = check(Inputs::new(&records.query, &records.subject)).unwrap_err();
    assert!(matches!(lost, Error::Input(_)), "{lost:?}");
    assert_eq!(lost.to_string(), refusal);
    assert!(check(records.inputs()).is_ok());
    let (_, others) = read_inputs(&search, b"", b">lcl|k3 s\nMKTAYIAKQR\n").unwrap();
    assert!(check(Inputs::new(&records.query, &others)).is_ok());
    // A query of the subject's defline and letters is one record with it: no find.
    let same = subject;
    let records = read_input_records(&search, same, subject).unwrap();
    assert!(!records
        .id_scope
        .as_deref()
        .is_some_and(crate::seqid::id_scope::IdScope::differs));
    assert!(read_inputs(&search, same, subject).is_ok());
}

// Fix round F2 of #1991 (review R-c2, F2): the queries and the subjects of two readings, one of
// each, carry no ids of one reading. A search of them refuses what `read_inputs` refuses in one
// reading of both, in its words, and runs what it runs: a query found with other letters (own id;
// weakly, a `pir` accession for a query's name), and of two queries with one id the order
// decides (the first one's record is theirs: the subject's own record first is one record with
// it, a record of other letters first is refused); not the subject's own record, nor records of
// generated ids.
#[test]
fn two_readings_refuse_what_one_reading_refuses() {
    let search = crate::api::validate(Program::Blastp, &["-parse_deflines"]).unwrap();
    let subject: &[u8] = b">lcl|k1 s\nMKTAYIAKQRQISFVKSHFSRQLEERLGLIEV\n";
    let other: &[u8] = b">lcl|k1 q\nMKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAP\n";
    let (same_first, other_first) = ([subject, other].concat(), [other, subject].concat());
    let weak: [&[u8]; 2] = [
        b">pir||KCWEAK q\nMKTAYIAKQRQISFVKSHFSRQ\n",
        b">pir|KCWEAK| s\nMKTAYIAKQRQISFVKSHFSRQLEERLGLIEV\n",
    ];
    let generated: [&[u8]; 2] = [
        b">\nMKTAYIAKQRQISFVKSHFSRQ\n",
        b">\nMKTAYIAKQRQISFVKSHFSRQLEERLGLIEV\n",
    ];
    let cases: [(&[u8], &[u8], bool); 6] = [
        (other, subject, true),
        (subject, subject, false),
        (&same_first, subject, false),
        (&other_first, subject, true),
        (weak[0], weak[1], true),
        (generated[0], generated[1], false),
    ];
    for (query, subject, refused) in cases {
        let context = String::from_utf8_lossy(query);
        let one = read_inputs(&search, query, subject).map(|_| ());
        let (queries, _) = read_inputs(&search, query, b"").unwrap();
        let (_, subjects) = read_inputs(&search, b"", subject).unwrap();
        let two = crate::api::run::check_inputs(
            &search,
            Inputs::new(&queries, &subjects),
            &[crate::blastinput::app::output_format::TABULAR],
        )
        .map(drop)
        .map_err(|(refusal, _)| refusal);
        assert_eq!(one.is_err(), refused, "{context}: {one:?}");
        assert_eq!(
            two.map_err(|error| error.to_string()),
            one.map_err(|error| error.to_string()),
            "{context}"
        );
    }
}

// The command line reads the subjects before the queries: with records of two readings, the
// refusal of the subjects for the search's format (two records of one weak id family, of the
// reader of a format other than the archive) comes before the refusal of a query that the subjects
// find as a record with other contents. LOSAT's command line with these records and
// `-parse_deflines -outfmt 6`: exit status 1 and the refusal of the subjects.
#[test]
fn a_refusal_of_the_subjects_comes_before_a_query_that_they_find() {
    use crate::blastinput::app::output_format::TABULAR;
    let search = crate::api::validate(Program::Blastp, &["-parse_deflines"]).unwrap();
    let subject = std::fs::read(concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/tests/db_search/x7s7/s_v3.fa"
    ))
    .unwrap();
    let query: &[u8] = b">gb|LOCUSV.1| other\nMKVLAAGIVGLLLAAQPALAWWKKRR\n";
    let (queries, _) = read_inputs(&search, query, b"").unwrap();
    let (_, subjects) = read_inputs(&search, b"", &subject).unwrap();
    let (error, role) =
        crate::api::run::check_inputs(&search, Inputs::new(&queries, &subjects), &[TABULAR])
            .unwrap_err();
    assert_eq!(
        error.to_string(),
        "two subject records have the accession of gb|LOCUSV| with and without a version under \
         -parse_deflines (NCBI BLAST+ shows them as one sequence); this is not supported by \
         LOSAT's BLASTP"
    );
    assert_eq!(role, Some(Role::Subject));
}

// Line RG-XT item X7-6e: a query with a `>?` gap and a subject of its defline whose letters hold
// the gap's run (`X` in a protein record, `N` in a nucleotide one) are one record, as NCBI's reader
// makes one raw Bioseq of both: one reading runs them (before: `read_inputs` refused the query, as
// its reader marked the gap apart from its run), so do two readings, and its scope finds no other
// record. A gap of another length is another record, refused by both in one text.
#[test]
fn a_gap_and_its_run_are_one_record() {
    use crate::blastinput::app::output_format::TABULAR;
    let cases: [(Program, &[u8], &[u8], &[u8]); 2] = [
        (
            Program::Blastp,
            b">lcl|k1 s\nMKTAYIAKQRQISFVKSHFS\n>?3\nLEERLGLIEV\n",
            b">lcl|k1 s\nMKTAYIAKQRQISFVKSHFSXXXLEERLGLIEV\n",
            b">lcl|k1 s\nMKTAYIAKQRQISFVKSHFSXXLEERLGLIEV\n",
        ),
        (
            Program::Blastn,
            b">lcl|n1 s\nACGTTGCAACGGTTCCAAGT\n>?4\nTTGACCGGTA\n>?2\n",
            b">lcl|n1 s\nACGTTGCAACGGTTCCAAGTNNNNTTGACCGGTANN\n",
            b">lcl|n1 s\nACGTTGCAACGGTTCCAAGTNNNTTGACCGGTANN\n",
        ),
    ];
    for (program, gapped, run, other) in cases {
        let search = crate::api::validate(program, &["-parse_deflines"]).unwrap();
        let two = |query: &[u8], subject: &[u8]| {
            let (queries, _) = read_inputs(&search, query, b"").unwrap();
            let (_, subjects) = read_inputs(&search, b"", subject).unwrap();
            crate::api::run::check_inputs(&search, Inputs::new(&queries, &subjects), &[TABULAR])
                .map(drop)
                .map_err(|(refusal, _)| refusal.to_string())
        };
        for (query, subject) in [(gapped, run), (run, gapped), (gapped, gapped)] {
            let context = format!("{program}: {}", String::from_utf8_lossy(query));
            let records = read_input_records(&search, query, subject).unwrap();
            assert!(
                !records
                    .id_scope
                    .as_deref()
                    .is_some_and(crate::seqid::id_scope::IdScope::differs),
                "{context}"
            );
            assert!(read_inputs(&search, query, subject).is_ok(), "{context}");
            assert_eq!(two(query, subject), Ok(()), "{context}");
        }
        let one = read_inputs(&search, gapped, other).map(|_| ());
        let one = one.map_err(|error| error.to_string());
        assert!(one.is_err(), "{program}");
        assert_eq!(two(gapped, other), one, "{program}");
    }
}

// Line RG-XT item X7-6e: the other finds of a gapped record are those of the record of its run
// (`two_readings_refuse_what_one_reading_refuses`): of two queries of one id the first one's
// record is theirs (the gapped record first is one record with the subject of its run, a record
// of other letters first is refused), a weak find is refused whatever the letters, and records
// of generated ids are never one record; one reading and two readings alike.
#[test]
fn a_gapped_record_s_other_finds_are_those_of_its_run() {
    use crate::blastinput::app::output_format::TABULAR;
    let search = crate::api::validate(Program::Blastp, &["-parse_deflines"]).unwrap();
    let gapped: &[u8] = b">lcl|k1 s\nMKTAYIAKQRQISFVKSHFS\n>?3\nLEERLGLIEV\n";
    let run: &[u8] = b">lcl|k1 s\nMKTAYIAKQRQISFVKSHFSXXXLEERLGLIEV\n";
    let other: &[u8] = b">lcl|k1 q\nMKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAP\n";
    let (gapped_first, other_first) = ([gapped, other].concat(), [other, gapped].concat());
    let weak: [&[u8]; 2] = [
        b">pir||KCWEAK q\nMKTAYIAKQRQISFVKSHFS\n>?3\nLEERLGLIEV\n",
        b">pir|KCWEAK| s\nMKTAYIAKQRQISFVKSHFSXXXLEERLGLIEV\n",
    ];
    let generated: [&[u8]; 2] = [
        b">\nMKTAYIAKQRQISFVKSHFS\n>?3\nLEERLGLIEV\n",
        b">\nMKTAYIAKQRQISFVKSHFSXXXLEERLGLIEV\n",
    ];
    let cases: [(&[u8], &[u8], bool); 5] = [
        (&gapped_first, run, false),
        (&other_first, run, true),
        (&other_first, gapped, true),
        (weak[0], weak[1], true),
        (generated[0], generated[1], false),
    ];
    for (query, subject, refused) in cases {
        let context = String::from_utf8_lossy(query);
        let one = read_inputs(&search, query, subject).map(|_| ());
        let (queries, _) = read_inputs(&search, query, b"").unwrap();
        let (_, subjects) = read_inputs(&search, b"", subject).unwrap();
        let two =
            crate::api::run::check_inputs(&search, Inputs::new(&queries, &subjects), &[TABULAR])
                .map(drop)
                .map_err(|(refusal, _)| refusal);
        assert_eq!(one.is_err(), refused, "{context}: {one:?}");
        assert_eq!(
            two.map_err(|error| error.to_string()),
            one.map_err(|error| error.to_string()),
            "{context}"
        );
    }
}

// The archive's refusal of a record whose first word had a range (`archive_records_refusal`):
// the library's reading keeps the mark (`BelievedIds::ranged`), and a search that writes the
// archive refuses the record, as the command line's reader of `-outfmt 11` refuses it as it reads
// (a subject first, which it reads first); a search that writes another format runs.
#[test]
fn the_archive_refuses_a_record_with_a_range() {
    use crate::blastinput::app::output_format::{ARCHIVE_FORMAT, TABULAR};
    let search = crate::api::validate(Program::Blastn, &["-parse_deflines"]).unwrap();
    let good: &[u8] = b">s1 x\nACGTACGTACGTAAACCCGGGTTT\n";
    let ranged: &[u8] = b">rs:3-20 r\nACGTACGTACGTAAACCCGGGTTT\n";
    for (query, subject, role) in [
        (good, ranged, "subject"),
        (ranged, good, "query"),
        (ranged, ranged, "subject"),
    ] {
        let (queries, subjects) = read_inputs(&search, query, subject).unwrap();
        let inputs = Inputs::new(&queries, &subjects);
        assert!(crate::api::run::check_inputs(&search, inputs, &[TABULAR]).is_ok());
        let (error, _) =
            crate::api::run::check_inputs(&search, inputs, &[ARCHIVE_FORMAT]).unwrap_err();
        assert_eq!(
            error.to_string(),
            format!(
                "a {role} Seq-id with a range under -parse_deflines in the BLAST archive is not \
                 supported by LOSAT's BLASTN"
            )
        );
    }
}

// Fix round F3 of #1991 (review RR-c3, N6): the mark of a record that left its reading is of its
// whole letters (`FastaRecord::archive_letters`), as the reading's: a query cut from the subject's
// own record (`FastaRecord::cut`) runs, and one cut to the letters of a subject of its defline
// that is another record is refused, each as one reading of the whole records does.
#[test]
fn a_cut_record_is_marked_with_its_whole_letters() {
    let search = crate::api::validate(Program::Blastp, &["-parse_deflines"]).unwrap();
    let whole: &[u8] = b">lcl|k1 s\nMKTAYIAKQRQISFVKSHFSRQLEERLGLIEV\n";
    let short: &[u8] = b">lcl|k1 s\nMKTAYIAKQR\n";
    let (queries, _) = read_inputs(&search, whole, b"").unwrap();
    let cut = [queries[0].cut(0, 10)];
    assert_eq!(cut[0].seq(), b"MKTAYIAKQR");
    for (subject, refused) in [(whole, false), (short, true)] {
        let context = String::from_utf8_lossy(subject);
        let one = read_inputs(&search, whole, subject).map(|_| ());
        let (_, subjects) = read_inputs(&search, b"", subject).unwrap();
        let two = crate::api::run::check_inputs(
            &search,
            Inputs::new(&cut, &subjects),
            &[crate::blastinput::app::output_format::TABULAR],
        )
        .map(drop)
        .map_err(|(refusal, _)| refusal);
        assert_eq!(one.is_err(), refused, "{context}: {one:?}");
        assert_eq!(
            two.map_err(|error| error.to_string()),
            one.map_err(|error| error.to_string()),
            "{context}"
        );
    }
}

// Line RG-XT item lib-two-read-tx-anchored: the queries of two readings, one of each, that one
// reading of both marks as one record with a subject (`BelievedIds::shared`) are searched with that
// mark (`run::CallQueries`) by a call of a query-anchored format: a query of the subject's defline
// and letters, also after a query of another id, and the first of two queries of its id (the
// second, of other letters, is neither marked nor refused); not records of generated ids (no
// mark) nor of another id. A weak find is refused, as one reading refuses it. A call of no
// query-anchored format, and records of one reading, are searched as the caller gives them.
#[test]
fn two_readings_mark_what_one_reading_marks() {
    use crate::blastinput::app::output_format::{QUERY_ANCHORED_IDENTITIES, TABULAR};
    let search = crate::api::validate(Program::Blastp, &["-parse_deflines"]).unwrap();
    let own: &[u8] = b">lcl|k1 s\nMKTAYIAKQRQISFVKSHFSRQLEERLGLIEV\n";
    let other: &[u8] = b">lcl|k1 q\nMKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAP\n";
    let distinct: &[u8] = b">lcl|k2 d\nMKTAYIAKQRQISFVKSHFSRQ\n";
    let (own_first, distinct_first) = ([own, other].concat(), [distinct, own].concat());
    let generated: [&[u8]; 2] = [
        b">\nMKTAYIAKQRQISFVKSHFSRQ\n",
        b">\nMKTAYIAKQRQISFVKSHFSRQLEERLGLIEV\n",
    ];
    let marks = |records: &[FastaRecord]| -> Vec<bool> {
        records
            .iter()
            .map(|record| record.believed().is_some_and(|ids| ids.shared.is_some()))
            .collect()
    };
    let check = |inputs: Inputs<'_>, number: i32| {
        crate::api::run::check_inputs(&search, inputs, &[number]).map_err(|(refusal, _)| refusal)
    };
    let cases: [(&[u8], &[u8], &[bool]); 5] = [
        (own, own, &[true]),
        (&own_first, own, &[true, false]),
        (&distinct_first, own, &[false, true]),
        (generated[0], generated[1], &[false]),
        (distinct, own, &[false]),
    ];
    for (query, subject, expected) in cases {
        let context = String::from_utf8_lossy(query);
        let (one_queries, one_subjects) = read_inputs(&search, query, subject).unwrap();
        assert_eq!(marks(&one_queries), expected, "{context}: one reading");
        let (queries, _) = read_inputs(&search, query, b"").unwrap();
        let (_, subjects) = read_inputs(&search, b"", subject).unwrap();
        assert!(
            !marks(&queries).contains(&true),
            "{context}: the queries alone"
        );
        let two = Inputs::new(&queries, &subjects);
        let anchored = check(two, QUERY_ANCHORED_IDENTITIES).unwrap();
        assert_eq!(
            marks(anchored.of(two).query),
            expected,
            "{context}: outfmt 1"
        );
        let tabular = check(two, TABULAR).unwrap();
        assert!(
            std::ptr::eq(tabular.of(two).query, two.query),
            "{context}: outfmt 6"
        );
        let one = Inputs::new(&one_queries, &one_subjects);
        let kept = check(one, QUERY_ANCHORED_IDENTITIES).unwrap();
        assert!(
            std::ptr::eq(kept.of(one).query, one.query),
            "{context}: one reading"
        );
    }
    let weak: [&[u8]; 2] = [
        b">pir||KCWEAK q\nMKTAYIAKQRQISFVKSHFSRQ\n",
        b">pir|KCWEAK| s\nMKTAYIAKQRQISFVKSHFSRQLEERLGLIEV\n",
    ];
    assert!(read_inputs(&search, weak[0], weak[1]).is_err());
    let (queries, _) = read_inputs(&search, weak[0], b"").unwrap();
    let (_, subjects) = read_inputs(&search, b"", weak[1]).unwrap();
    let refused = check(Inputs::new(&queries, &subjects), QUERY_ANCHORED_IDENTITIES);
    assert!(matches!(refused, Err(Error::Input(_))), "{refused:?}");
}

// Line RG-XT item lib-two-read-tx-anchored: a query with a gap line (`>?5`) and a subject of its
// defline with the gap written as five `N`, or with its gap lines in other places, which a
// record's mark takes as their runs (`RecordMark::new`, line RG-XT item X7-6e:
// `a_gap_and_its_run_are_one_record`), are marked as one record by the call's copies of two
// readings, one of each (`run::CallQueries`), as one reading of both marks them
// (`BelievedIds::shared`); a subject of other letters is refused in both, in one text.
#[test]
fn a_gap_line_is_one_record_with_its_letters_in_one_and_in_two_readings() {
    use crate::blastinput::app::output_format::QUERY_ANCHORED_IDENTITIES;
    let search = crate::api::validate(Program::Blastn, &["-parse_deflines"]).unwrap();
    let gap: &[u8] = b">lcl|g1 s\nACGTACGTAC\n>?5\nGTACGTACGT\n";
    let letters: &[u8] = b">lcl|g1 s\nACGTACGTACNNNNNGTACGTACGT\n";
    let moved: &[u8] = b">lcl|g1 s\nACGTACGTACN\n>?4\nGTACGTACGT\n";
    let other: &[u8] = b">lcl|g1 s\nACGTACGTAC\n>?5\nGTACGTACGA\n";
    let marks = |records: &[FastaRecord]| -> Vec<bool> {
        records
            .iter()
            .map(|record| record.believed().is_some_and(|ids| ids.shared.is_some()))
            .collect()
    };
    for (query, subject, refused) in [
        (gap, letters, false),
        (letters, gap, false),
        (gap, moved, false),
        (gap, gap, false),
        (gap, other, true),
    ] {
        let context = String::from_utf8_lossy(&[query, subject].concat()).into_owned();
        let one = read_inputs(&search, query, subject).map(|(queries, _)| marks(&queries));
        let (queries, _) = read_inputs(&search, query, b"").unwrap();
        let (_, subjects) = read_inputs(&search, b"", subject).unwrap();
        let inputs = Inputs::new(&queries, &subjects);
        let two = crate::api::run::check_inputs(&search, inputs, &[QUERY_ANCHORED_IDENTITIES])
            .map(|call| marks(call.of(inputs).query))
            .map_err(|(refusal, _)| refusal.to_string());
        assert_eq!(one.is_err(), refused, "{context}: one reading {one:?}");
        if !refused {
            assert_eq!(
                one.as_deref().ok(),
                Some(&[true][..]),
                "{context}: one reading"
            );
        }
        assert_eq!(two, one.map_err(|error| error.to_string()), "{context}");
    }
}
