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
        assert_eq!(error, Error::Input(expected.into()));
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

/// What a search of `inputs` that writes the format `number` meets of `run::check_inputs`: a
/// refusal of the records before the search (its text), or the refusal that ends the query records
/// that the call searches (`run::CallQueries`, line RG-XT item lib-refusal-order-fmt: the text of
/// the reader's error on the refused query, `QueryEnd::Error`), with the number of the queries
/// before it (`call_marks`).
fn call_refusal(
    search: &Search,
    inputs: Inputs<'_>,
    number: i32,
) -> Result<(), (String, Option<usize>)> {
    call_marks(search, inputs, number).1
}

/// The query records that a search of `inputs` that writes the format `number` searches
/// (`run::CallQueries`): whether each carries the mark of one record with a subject
/// (`BelievedIds::shared`, line RG-XT item lib-two-read-tx-anchored), and what the search meets of
/// `run::check_inputs` (`call_refusal`; no records where it refuses them before the search).
fn call_marks(
    search: &Search,
    inputs: Inputs<'_>,
    number: i32,
) -> (Vec<bool>, Result<(), (String, Option<usize>)>) {
    let queries = match crate::api::run::check_inputs(search, inputs, &[number]) {
        Ok(queries) => queries,
        Err(refusal) => return (Vec::new(), Err((refusal.to_string(), None))),
    };
    let searched = queries.of(inputs);
    let marks = searched
        .query
        .iter()
        .map(|record| record.believed().is_some_and(|ids| ids.shared.is_some()))
        .collect();
    let end = match searched.end() {
        QueryEnd::Error(error) => Err((error.to_string(), Some(searched.query.len()))),
        QueryEnd::Input | QueryEnd::BlankLines => Ok(()),
    };
    (marks, end)
}

// PD-LOSAT-NCBI-DEFECTS, line RG-ID: the programs whose hits are their own records
// (`input::hits_are_own_records`: every one but PSIBLAST and DELTABLAST) refuse no query for
// a subject record that has its Seq-id with other letters, in `read_inputs` and in a search of the
// records of two readings (`run::check_inputs`). The tests below take PSIBLAST, which refuses it, as DELTABLAST.
#[test]
fn a_program_whose_hits_are_own_records_refuses_no_query_for_a_subject_with_its_id() {
    use crate::blastinput::app::output_format::TABULAR;
    let protein: [&[u8]; 2] = [
        b">lcl|k1 s\nMKTAYIAKQRQISFVKSHFSRQLEERLGLIEV\n",
        b">lcl|k1 q\nMKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAP\n>lcl|k2 q\nMKTAYIAKQRQISFVKSHFS\n",
    ];
    let nucleotide: [&[u8]; 2] = [
        b">lcl|k1 s\nACGTTGCAACGGTTCCAAGTACGTTGCAACGGTTCC\n",
        b">lcl|k1 q\nACGTTGCAACGGTTCCAAGTACGTTGCAACGGTTCCAAGT\n>lcl|k2 q\nACGTTGCAACGGTTCCAAGT\n",
    ];
    for (program, [subject, query]) in [
        (Program::Blastn, nucleotide),
        (Program::Blastp, protein),
        (Program::Blastx, [protein[0], nucleotide[1]]),
        (Program::Tblastn, [nucleotide[0], protein[1]]),
        (Program::Tblastx, nucleotide),
    ] {
        let search = crate::api::validate(program, &["-parse_deflines"]).unwrap();
        let records = read_input_records(&search, query, subject).unwrap();
        assert_eq!(records.query_end, QueryEnd::Input, "{program}");
        let (queries, subjects) = read_inputs(&search, query, subject).unwrap();
        assert_eq!(queries.len(), 2, "{program}");
        let (queries, _) = read_inputs(&search, query, b"").unwrap();
        let (_, subjects_only) = read_inputs(&search, b"", subject).unwrap();
        assert_eq!(subjects.len(), subjects_only.len(), "{program}");
        assert_eq!(
            call_refusal(&search, Inputs::new(&queries, &subjects_only), TABULAR),
            Ok(()),
            "{program}"
        );
        // Both queries are searched: the refusal would end the call's records before the first.
        let (marks, _) = call_marks(&search, Inputs::new(&queries, &subjects_only), TABULAR);
        assert_eq!(marks.len(), 2, "{program}");
    }
}

// Line RG-XT item X7-6: a query whose Seq-id a subject record holds with other letters. The
// reading keeps the ids that found it (`InputRecords::id_scope`, which `read_search_inputs` no
// longer refuses); `read_inputs`, whose records leave those ids, refuses it, and so does a search
// of the records without them where their subjects find it (`api::run::check_inputs`: the end of
// the call's query records, which keep the queries before it; line RG-XT item
// lib-refusal-order-fmt), not where they do not.
#[test]
fn a_query_found_as_a_subject_keeps_the_ids_of_its_reading() {
    for (program, name) in [
        (Program::Psiblast, "PSIBLAST"),
        (Program::Deltablast, "DELTABLAST"),
    ] {
        let search = crate::api::validate(program, &["-parse_deflines"]).unwrap();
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
        let refusal = format!(
            "a query and a subject record have the Seq-id lcl|k1 under -parse_deflines (NCBI BLAST+ \
             shows them as one sequence); this is not supported by LOSAT's {name}"
        );
        let error = read_inputs(&search, query, subject).unwrap_err();
        assert!(matches!(error, Error::Input(_)), "{error:?}");
        assert_eq!(error.to_string(), refusal);
        // The net: the records without the ids of their reading; the refused query is the first.
        let check = |inputs: Inputs<'_>| {
            call_refusal(
                &search,
                inputs,
                crate::blastinput::app::output_format::TABULAR,
            )
        };
        let lost = check(Inputs::new(&records.query, &records.subject)).unwrap_err();
        assert_eq!(lost, (refusal, Some(0)));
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
}

// Fix round F2 of #1991 (review R-c2, F2): the queries and the subjects of two readings, one of
// each, carry no ids of one reading. A search of them refuses what `read_inputs` refuses in one
// reading of both, in its words, and runs what it runs: a query found with other letters (own id;
// weakly, a `pir` accession for a query's name), and of two queries with one id the order
// decides (the first one's record is theirs: the subject's own record first is one record with
// it, a record of other letters first is refused); not the subject's own record, nor records of
// generated ids. The refusal ends the call's query records at the refused query (line RG-XT item
// lib-refusal-order-fmt): a query of another id before it is kept in them (a search meets the end
// in the refused query's batch, which is not searched: `reader_end_tests.rs`).
#[test]
fn two_readings_refuse_what_one_reading_refuses() {
    let search = crate::api::validate(Program::Psiblast, &["-parse_deflines"]).unwrap();
    let subject: &[u8] = b">lcl|k1 s\nMKTAYIAKQRQISFVKSHFSRQLEERLGLIEV\n";
    let other: &[u8] = b">lcl|k1 q\nMKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAP\n";
    let (same_first, other_first) = ([subject, other].concat(), [other, subject].concat());
    let distinct_first = [&b">lcl|k2 d\nMKTAYIAKQRQISFVKSHFSRQ\n"[..], other].concat();
    let weak: [&[u8]; 2] = [
        b">pir||KCWEAK q\nMKTAYIAKQRQISFVKSHFSRQ\n",
        b">pir|KCWEAK| s\nMKTAYIAKQRQISFVKSHFSRQLEERLGLIEV\n",
    ];
    let generated: [&[u8]; 2] = [
        b">\nMKTAYIAKQRQISFVKSHFSRQ\n",
        b">\nMKTAYIAKQRQISFVKSHFSRQLEERLGLIEV\n",
    ];
    // The query, the subject, and the queries before the refused query (none: no refusal).
    let cases: [(&[u8], &[u8], Option<usize>); 7] = [
        (other, subject, Some(0)),
        (subject, subject, None),
        (&same_first, subject, None),
        (&other_first, subject, Some(0)),
        (&distinct_first, subject, Some(1)),
        (weak[0], weak[1], Some(0)),
        (generated[0], generated[1], None),
    ];
    for (query, subject, refused) in cases {
        let context = String::from_utf8_lossy(query);
        let one = read_inputs(&search, query, subject).map(|_| ());
        let (queries, _) = read_inputs(&search, query, b"").unwrap();
        let (_, subjects) = read_inputs(&search, b"", subject).unwrap();
        let two = call_refusal(
            &search,
            Inputs::new(&queries, &subjects),
            crate::blastinput::app::output_format::TABULAR,
        );
        assert_eq!(one.is_err(), refused.is_some(), "{context}: {one:?}");
        assert_eq!(
            two,
            one.map_err(|error| (error.to_string(), refused)),
            "{context}"
        );
    }
}

// The search reads every subject record, whatever its format: with records of two readings, three
// subject records of one weak id family (`x7s7/s_v3.fa`) and one whose first word had a range are
// no refusal, and a search of the tables or of the archive ends its query records at the query
// that the subjects find as a record with other contents, with the text `read_inputs` refuses it
// with (`call_refusal`: no query before it; line RG-XT item lib-refusal-order-fmt). NCBI BLAST+
// 2.17.0 runs both (`-parse_deflines`, `-outfmt 6` and `11`).
#[test]
fn a_query_that_the_subjects_find_ends_a_search_of_a_weak_family_and_a_ranged_id() {
    use crate::blastinput::app::output_format::{ARCHIVE_FORMAT, TABULAR};
    let search = crate::api::validate(Program::Psiblast, &["-parse_deflines"]).unwrap();
    let mut subject = std::fs::read(concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/tests/db_search/x7s7/s_v3.fa"
    ))
    .unwrap();
    subject.extend_from_slice(b">rs:3-20 r\nMKVLAAGIVGLLLAAQPALAWWKKRR\n");
    let query: &[u8] = b">gb|LOCUSV.1| other\nMKVLAAGIVGLLLAAQPALAWWKKRR\n";
    let (queries, _) = read_inputs(&search, query, b"").unwrap();
    let (_, subjects) = read_inputs(&search, b"", &subject).unwrap();
    let inputs = Inputs::new(&queries, &subjects);
    let refusal = "a query and a subject record have the Seq-id gb|LOCUSV.1| under \
                   -parse_deflines (NCBI BLAST+ shows them as one sequence); this is not \
                   supported by LOSAT's PSIBLAST";
    let one = read_inputs(&search, query, &subject)
        .map(|_| ())
        .unwrap_err();
    assert_eq!(one.to_string(), refusal);
    for number in [TABULAR, ARCHIVE_FORMAT] {
        assert_eq!(
            call_refusal(&search, inputs, number),
            Err((refusal.to_string(), Some(0))),
            "outfmt {number}"
        );
    }
}

// The call's own refusal, which no run of the command line meets (`Error::Argv`): records read
// without their ids (`read_fasta`) for a search with `-parse_deflines`.
#[test]
fn records_without_their_ids_are_the_calls_own_refusal_under_parse_deflines() {
    use crate::blastinput::app::output_format::TABULAR;
    let search = crate::api::validate(Program::Blastp, &["-parse_deflines"]).unwrap();
    let query = read_fasta(Program::Blastp, Role::Query, PROTEIN).unwrap();
    let subject = read_fasta(Program::Blastp, Role::Subject, PROTEIN).unwrap();
    let error = crate::api::run::check_inputs(&search, Inputs::new(&query, &subject), &[TABULAR])
        .unwrap_err();
    assert!(matches!(error, Error::Argv(_)), "{error:?}");
    assert_eq!(
        error.to_string(),
        "-parse_deflines needs the records of read_inputs, which reads the ids"
    );
}

// Line RG-XT item X7-6e: a query with a `>?` gap and a subject of its defline whose letters hold
// the gap's run (`X` in a protein record, `N` in a nucleotide one) are one record, as NCBI's reader
// makes one raw Bioseq of both: one reading runs them (before: `read_inputs` refused the query, as
// its reader marked the gap apart from its run), so do two readings, and its scope finds no other
// record. A gap of another length is another record, refused by both in one text (two readings:
// the end of the call's query records at that query, `call_refusal`) but in a program whose hits are
// their own records (BLASTN), which searches it.
#[test]
fn a_gap_and_its_run_are_one_record() {
    use crate::blastinput::app::output_format::TABULAR;
    let cases: [(Program, &[u8], &[u8], &[u8]); 2] = [
        (
            Program::Psiblast,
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
            call_refusal(&search, Inputs::new(&queries, &subjects), TABULAR)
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
        if program == Program::Blastn {
            assert!(read_inputs(&search, gapped, other).is_ok(), "{program}");
            assert_eq!(two(gapped, other), Ok(()), "{program}");
            continue;
        }
        let one = read_inputs(&search, gapped, other).map(|_| ());
        let one = one.map_err(|error| (error.to_string(), Some(0)));
        assert_eq!(one.is_ok(), program == Program::Blastn, "{program}");
        assert_eq!(two(gapped, other), one, "{program}");
    }
}

// Line RG-XT item X7-6e: the other finds of a gapped record are those of the record of its run
// (`two_readings_refuse_what_one_reading_refuses`): of two queries of one id the first one's
// record is theirs (the gapped record first is one record with the subject of its run, a record
// of other letters first is refused), a weak find is refused whatever the letters, and records
// of generated ids are never one record; one reading and two readings alike (two readings: the
// end of the call's query records at the refused query, here the first, `call_refusal`).
#[test]
fn a_gapped_record_s_other_finds_are_those_of_its_run() {
    use crate::blastinput::app::output_format::TABULAR;
    let search = crate::api::validate(Program::Psiblast, &["-parse_deflines"]).unwrap();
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
        let two = call_refusal(&search, Inputs::new(&queries, &subjects), TABULAR);
        assert_eq!(one.is_err(), refused, "{context}: {one:?}");
        assert_eq!(
            two,
            one.map_err(|error| (error.to_string(), Some(0))),
            "{context}"
        );
    }
}

// Line RG-XT unit U11: a record whose first word had a range runs in a search that writes the
// archive, as in one that writes another format, as NCBI BLAST+ 2.17.0 runs it (its archive holds
// the record's Seq-hist alignment, `report::archive::bioseq`); the library's reading keeps the
// defline as read and marks the record (`FastaRecord::archive_hist`), from which the archive
// writes it (`range_hist`). The search refused such a record before.
#[test]
fn the_archive_runs_a_record_with_a_range() {
    use crate::blastinput::app::output_format::{ARCHIVE_FORMAT, TABULAR};
    let search = crate::api::validate(Program::Blastn, &["-parse_deflines"]).unwrap();
    let good: &[u8] = b">s1 x\nACGTACGTACGTAAACCCGGGTTT\n";
    let ranged: &[u8] = b">rs:3-20 r\nACGTACGTACGTAAACCCGGGTTT\n";
    for (query, subject) in [(good, ranged), (ranged, good), (ranged, ranged)] {
        let (queries, subjects) = read_inputs(&search, query, subject).unwrap();
        let inputs = Inputs::new(&queries, &subjects);
        for numbers in [
            &[TABULAR][..],
            &[ARCHIVE_FORMAT],
            &[ARCHIVE_FORMAT, TABULAR],
        ] {
            assert!(
                crate::api::run::check_inputs(&search, inputs, numbers).is_ok(),
                "{numbers:?}"
            );
        }
        let marked = queries.iter().chain(&subjects).filter(|record| {
            record.archive_defline() == Some(&b">rs:3-20 r"[..]) && record.archive_hist()
        });
        assert_eq!(
            marked.count(),
            usize::from(query == ranged) + usize::from(subject == ranged)
        );
    }
}

// Fix round F3 of #1991 (review RR-c3, N6): the mark of a record that left its reading is of its
// whole letters (`FastaRecord::archive_letters`), as the reading's: a query cut from the subject's
// own record (`FastaRecord::cut`) runs, and one cut to the letters of a subject of its defline
// that is another record is refused, each as one reading of the whole records does.
#[test]
fn a_cut_record_is_marked_with_its_whole_letters() {
    let search = crate::api::validate(Program::Psiblast, &["-parse_deflines"]).unwrap();
    let whole: &[u8] = b">lcl|k1 s\nMKTAYIAKQRQISFVKSHFSRQLEERLGLIEV\n";
    let short: &[u8] = b">lcl|k1 s\nMKTAYIAKQR\n";
    let (queries, _) = read_inputs(&search, whole, b"").unwrap();
    let cut = [queries[0].cut(0, 10)];
    assert_eq!(cut[0].seq(), b"MKTAYIAKQR");
    for (subject, refused) in [(whole, false), (short, true)] {
        let context = String::from_utf8_lossy(subject);
        let one = read_inputs(&search, whole, subject).map(|_| ());
        let (_, subjects) = read_inputs(&search, b"", subject).unwrap();
        let two = call_refusal(
            &search,
            Inputs::new(&cut, &subjects),
            crate::blastinput::app::output_format::TABULAR,
        );
        assert_eq!(one.is_err(), refused, "{context}: {one:?}");
        assert_eq!(
            two,
            one.map_err(|error| (error.to_string(), Some(0))),
            "{context}"
        );
    }
}

// Line RG-XT item lib-two-read-tx-anchored: the queries of two readings, one of each, that one
// reading of both marks as one record with a subject (`BelievedIds::shared`) are searched with that
// mark (`run::CallQueries`) by a call of a query-anchored format: a query of the subject's defline
// and letters, also after a query of another id, and the first of two queries of its id (the
// second, of other letters, is neither marked nor refused); not records of generated ids (no
// mark) nor of another id. A weak find is refused, as one reading refuses it (the end of the
// call's query records at it, line RG-XT item lib-refusal-order-fmt: `call_refusal`). A call of
// no query-anchored format, and records of one reading, are searched as the caller gives them.
#[test]
fn two_readings_mark_what_one_reading_marks() {
    use crate::blastinput::app::output_format::{QUERY_ANCHORED_IDENTITIES, TABULAR};
    let search = crate::api::validate(Program::Psiblast, &["-parse_deflines"]).unwrap();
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
    let check =
        |inputs: Inputs<'_>, number: i32| crate::api::run::check_inputs(&search, inputs, &[number]);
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
    let one = read_inputs(&search, weak[0], weak[1]).unwrap_err();
    let (queries, _) = read_inputs(&search, weak[0], b"").unwrap();
    let (_, subjects) = read_inputs(&search, b"", weak[1]).unwrap();
    let two = Inputs::new(&queries, &subjects);
    assert_eq!(
        call_refusal(&search, two, QUERY_ANCHORED_IDENTITIES),
        Err((one.to_string(), Some(0)))
    );
}

// Line RG-XT item lib-two-read-tx-anchored: a query with a gap line (`>?5`) and a subject of its
// defline with the gap written as five `N`, or with its gap lines in other places, which a
// record's mark takes as their runs (`RecordMark::new`, line RG-XT item X7-6e:
// `a_gap_and_its_run_are_one_record`), are marked as one record by the call's copies of two
// readings, one of each (`run::CallQueries`), as one reading of both marks them
// (`BelievedIds::shared`); a subject of other letters is another record, which neither marks
// (BLASTN refuses no query for it, `input::hits_are_own_records`; the refusal of the others:
// `a_gap_and_its_run_are_one_record`).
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
    for (query, subject, shared) in [
        (gap, letters, true),
        (letters, gap, true),
        (gap, moved, true),
        (gap, gap, true),
        (gap, other, false),
    ] {
        let context = String::from_utf8_lossy(&[query, subject].concat()).into_owned();
        let one = read_inputs(&search, query, subject).map(|(queries, _)| marks(&queries));
        let (queries, _) = read_inputs(&search, query, b"").unwrap();
        let (_, subjects) = read_inputs(&search, b"", subject).unwrap();
        let inputs = Inputs::new(&queries, &subjects);
        let two = call_marks(&search, inputs, QUERY_ANCHORED_IDENTITIES);
        let one = one.unwrap_or_else(|error| panic!("{context}: one reading: {error}"));
        assert_eq!(one, [shared], "{context}: one reading");
        assert_eq!(two, (one, Ok(())), "{context}");
    }
}

// Line RG-XT items lib-two-read-tx-anchored and lib-refusal-order-fmt together: of the queries of
// two readings, one of each, a query that one reading of both marks as one record with a subject
// (`BelievedIds::shared`) keeps that mark in the call's query records (`run::CallQueries`) before
// a later query that the subjects find as a record with other contents, whose refusal ends them
// (`call_refusal`), as one reading of both marks the first query (`read_input_records`) and
// refuses the later one (`read_inputs`): a search of a query-anchored format meets the mark in the
// query batches before the batch of the refused query (`tests/library_api.rs`). A call of no
// query-anchored format makes no copies; the refusal ends its records alike. A query that one
// reading marks after the refused query is not searched: the records end before it, with no copy
// of it (`CallQueries::marked` keeps the marks of the queries before the end only).
#[test]
fn a_query_that_two_readings_mark_keeps_its_mark_before_a_refused_query() {
    use crate::blastinput::app::output_format::{QUERY_ANCHORED_IDENTITIES, TABULAR};
    let search = crate::api::validate(Program::Psiblast, &["-parse_deflines"]).unwrap();
    let own: &[u8] = b">lcl|k1 s\nMKTAYIAKQRQISFVKSHFSRQLEERLGLIEV\n";
    let found: &[u8] = b">lcl|k3 t\nMKVLAAGIVGLLLAAQPALAWWKKRR\n";
    let other: &[u8] = b">lcl|k3 q\nMKVLAAGIVGLLLAAQPALAWWKKRRQAP\n";
    let marks = |records: &[FastaRecord]| -> Vec<bool> {
        records
            .iter()
            .map(|record| record.believed().is_some_and(|ids| ids.shared.is_some()))
            .collect()
    };
    let (query, subject) = ([own, other].concat(), [own, found].concat());
    let records = read_input_records(&search, &query, &subject).unwrap();
    assert_eq!(marks(&records.query), [true, false], "one reading");
    let refused = read_inputs(&search, &query, &subject).unwrap_err();
    let (queries, _) = read_inputs(&search, &query, b"").unwrap();
    let (_, subjects) = read_inputs(&search, b"", &subject).unwrap();
    let two = Inputs::new(&queries, &subjects);
    let end: Result<(), _> = Err((refused.to_string(), Some(1)));
    assert_eq!(
        call_marks(&search, two, QUERY_ANCHORED_IDENTITIES),
        (vec![true], end.clone()),
        "outfmt 1"
    );
    assert_eq!(
        call_marks(&search, two, TABULAR),
        (vec![false], end),
        "outfmt 6"
    );
    // The refused query first, the marked one after it.
    let later = [other, own].concat();
    let records = read_input_records(&search, &later, &subject).unwrap();
    assert_eq!(
        marks(&records.query),
        [false, true],
        "one reading, refused first"
    );
    let refused = read_inputs(&search, &later, &subject).unwrap_err();
    let (queries, _) = read_inputs(&search, &later, b"").unwrap();
    let two = Inputs::new(&queries, &subjects);
    assert_eq!(
        call_marks(&search, two, QUERY_ANCHORED_IDENTITIES),
        (Vec::new(), Err((refused.to_string(), Some(0)))),
        "outfmt 1, refused first"
    );
}

// Line LIB-API item search-read: the records of `read_input_records` carry the options of their
// reading (`ReadOptions`: the program, `-parse_deflines`, and with it the query's `-strand`), each
// input made of them carries the options of the sides it takes, and `run::check_inputs` refuses a
// search of other options before its other checks (`Error::Argv`, no input: no command line meets
// it), naming the option and both values; a subject read under another `-strand` is taken (the
// subject reader does not take the option), so is a query read under another `-strand` without
// `-parse_deflines` (its records are the same), and records without the options are checked as
// before.
#[test]
fn records_read_with_other_options_are_refused_by_name() {
    use crate::blastinput::app::output_format::TABULAR;
    const NUCLEOTIDE: &[u8] = b">n1 a nucleotide\nACGTTGCAACGGTTCCAAGTTTGACCGGTA\n";
    let search = |program, argv: &[&str]| crate::api::validate(program, argv).unwrap();
    let read = |search: &Search| read_input_records(search, NUCLEOTIDE, NUCLEOTIDE).unwrap();
    let plus = search(Program::Blastn, &["-strand", "plus", "-parse_deflines"]);
    let records = read(&plus);
    let tag = Some(ReadOptions::of(Program::Blastn, &plus.any_subject()));
    assert_eq!(records.read_options, tag);
    assert_eq!(InputRecords::default().read_options, None);
    // Each input keeps the options of the sides it takes, through `named` and the like.
    let both = search(Program::Blastn, &["-parse_deflines"]);
    let other = read(&both);
    assert_ne!(other.read_options, tag);
    let tags = |inputs: Inputs<'_>| (inputs.query_read.copied(), inputs.subject_read.copied());
    let (pssm, msa) = (
        std::path::Path::new("q.pssm"),
        std::path::Path::new("q.aln"),
    );
    assert_eq!(tags(records.inputs().named("q", "s")), (tag, tag));
    assert_eq!(tags(records.database("db")), (tag, None));
    assert_eq!(
        tags(records.against(&other)),
        (tag, other.read_options),
        "against"
    );
    assert_eq!(tags(records.pssm(pssm)), (None, tag));
    assert_eq!(tags(records.msa(msa)), (None, tag));
    assert_eq!(
        tags(Inputs::new(&records.query, &records.subject)),
        (None, None)
    );
    let refusal = |search: &Search, inputs: Inputs<'_>| {
        call_refusal(search, inputs, TABULAR)
            .err()
            .map(|(text, _)| text)
    };
    let again = "; read the records with a search of the same program and options";
    // The search's own options: taken.
    assert_eq!(refusal(&plus, records.inputs()), None);
    // The query's `-strand`.
    assert_eq!(
        refusal(&both, records.inputs()),
        Some(format!(
            "-strand: the query records were read with -strand plus, this search has -strand \
             both{again}"
        ))
    );
    // A subject read under another `-strand`: taken.
    assert_eq!(refusal(&both, other.against(&records)), None);
    // The program, of each side.
    let tblastx = search(Program::Tblastx, &["-strand", "plus", "-parse_deflines"]);
    assert_eq!(
        refusal(&tblastx, records.inputs()),
        Some(format!(
            "the query records were read for blastn, not for tblastx{again}"
        ))
    );
    let translated = read(&tblastx);
    assert_eq!(
        refusal(&tblastx, translated.against(&records)),
        Some(format!(
            "the subject records were read for blastn, not for tblastx{again}"
        ))
    );
    // `-parse_deflines` both ways, before the refusal of records without their ids.
    let unparsed = search(Program::Blastn, &["-strand", "plus"]);
    let unparsed_records = read(&unparsed);
    assert_eq!(
        refusal(&plus, unparsed_records.inputs()),
        Some(format!(
            "-parse_deflines: the query records were read without it, this search has \
             it{again}"
        ))
    );
    assert_eq!(
        refusal(&unparsed, records.inputs()),
        Some(format!(
            "-parse_deflines: the query records were read with it, this search does not have \
             it{again}"
        ))
    );
    assert_eq!(
        refusal(&unparsed, unparsed_records.against(&records)),
        Some(format!(
            "-parse_deflines: the subject records were read with it, this search does not have \
             it{again}"
        ))
    );
    // Without `-parse_deflines` the reader keeps no strand: a query read under another is taken.
    let minus = search(Program::Blastn, &["-strand", "minus"]);
    assert_eq!(refusal(&minus, unparsed_records.inputs()), None);
    // `Error::Argv`, which no run of the command line meets.
    assert!(matches!(
        crate::api::run::check_inputs(&tblastx, records.inputs(), &[TABULAR]),
        Err(Error::Argv(_))
    ));
    // Records without the options: as before (taken; the search's precondition).
    assert_eq!(
        refusal(&tblastx, Inputs::new(&records.query, &records.subject)),
        None
    );
    assert_eq!(
        refusal(&both, Inputs::new(&records.query, &records.subject)),
        None
    );
}

// A reader's error that a search meets is kept as data and made again (`QueryError::read_error`):
// it keeps the exit status of NCBI's error, and LOSAT's own refusal has 1.
#[test]
fn a_query_error_that_is_made_again_keeps_its_exit_status() {
    use crate::cli::NativeError;
    let memory = NativeError::out_of_memory();
    assert_ne!(memory.exit, 1);
    for (error, status) in [
        (anyhow::Error::from(memory.clone()), memory.exit),
        (anyhow::anyhow!("not read by LOSAT"), 1),
    ] {
        let kept = QueryError::new(ReadError::Unsupported(error), Vec::new());
        assert_eq!(kept.message.exit_status(), status);
        assert_eq!(kept.search_error().exit_status(), status);
    }
}
