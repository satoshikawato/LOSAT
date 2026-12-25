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
        Err((refusal, _)) => return (Vec::new(), Err((refusal.to_string(), None))),
    };
    let searched = queries.of(inputs);
    let marks = searched
        .query
        .iter()
        .map(|record| record.believed().is_some_and(|ids| ids.shared.is_some()))
        .collect();
    let end = match searched.end() {
        ReadingEnd::Error(error) => Err((error.to_string(), Some(searched.query.len()))),
        ReadingEnd::Input | ReadingEnd::BlankLines { .. } => Ok(()),
    };
    (marks, end)
}

// Line RG-XT item X7-6: a query whose Seq-id a subject record holds with other letters. The
// reading keeps the ids that found it (`InputRecords::id_scope`, which `read_search_inputs` no
// longer refuses); `read_inputs`, whose records leave those ids, refuses it, and so does a search
// of the records without them where their subjects find it (`api::run::check_inputs`: the end of
// the call's query records, which keep the queries before it; line RG-XT item
// lib-refusal-order-fmt), not where they do not.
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
    // The net: the records without the ids of their reading; the refused query is the first.
    let check = |inputs: Inputs<'_>| {
        call_refusal(
            &search,
            inputs,
            crate::blastinput::app::output_format::TABULAR,
        )
    };
    let lost = check(Inputs::new(&records.query, &records.subject)).unwrap_err();
    assert_eq!(lost, (refusal.to_string(), Some(0)));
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
// generated ids. The refusal ends the call's query records at the refused query (line RG-XT item
// lib-refusal-order-fmt): a query of another id before it is kept in them (a search meets the end
// in the refused query's batch, which is not searched: `reader_end_tests.rs`).
#[test]
fn two_readings_refuse_what_one_reading_refuses() {
    let search = crate::api::validate(Program::Blastp, &["-parse_deflines"]).unwrap();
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
// record. A gap of another length is another record, refused by both in one text (two readings:
// the end of the call's query records at that query, `call_refusal`).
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
        let one = read_inputs(&search, gapped, other).map(|_| ());
        let one = one.map_err(|error| (error.to_string(), Some(0)));
        assert!(one.is_err(), "{program}");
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
        let two = call_refusal(&search, Inputs::new(&queries, &subjects), TABULAR);
        assert_eq!(one.is_err(), refused, "{context}: {one:?}");
        assert_eq!(
            two,
            one.map_err(|error| (error.to_string(), Some(0))),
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

/// The records of a reading as the run reads them: local id, title, letters, messages and the
/// rank of a `gi` that their ids were made with.
type ReadRecord = (
    String,
    Vec<u8>,
    Vec<u8>,
    Vec<u8>,
    Option<crate::seqid::rank::Ranked>,
);

fn read_records(records: &[FastaRecord]) -> Vec<ReadRecord> {
    records
        .iter()
        .map(|record| {
            (
                record.local_id.clone(),
                record.title().to_vec(),
                record.seq().to_vec(),
                record.warnings.clone(),
                record.believed().map(|ids| ids.made_rank()),
            )
        })
        .collect()
}

/// The queries `query` of a `-parse_deflines` search of `program` as a library call whose run
/// starts with the rank `rank` reads them (`RankedInputs`: read before the call, outside any run,
/// then replayed with the call's rank), asserted equal to the command line's reading of them in a
/// run of that rank (`fasta_reader::read_queries`, whose reader goes on after a failed rank): the
/// records, the end, and the messages of an `eEOF` end (`ReadingEnd::BlankLines`).
fn replayed_reading(
    program: Program,
    rank: crate::seqid::rank::GiRank,
    query: &[u8],
) -> (Vec<ReadRecord>, QueryEnd, Vec<u8>) {
    use crate::seqid::rank::{enter, RunRank};
    let search = crate::api::validate(program, &["-parse_deflines"]).unwrap();
    let records = read_input_records(&search, query, b"").unwrap();
    let library = {
        let _run = enter(RunRank::new(rank));
        let ranked = RankedInputs::of(&records.inputs(), program).unwrap();
        let inputs = ranked.inputs(records.inputs());
        let (end, eof) = match inputs.end() {
            ReadingEnd::Input => (QueryEnd::Input, Vec::new()),
            ReadingEnd::BlankLines { warnings } => (QueryEnd::BlankLines, warnings.to_vec()),
            ReadingEnd::Error(error) => (QueryEnd::Error(error.clone()), Vec::new()),
        };
        (read_records(inputs.query), end, eof)
    };
    let command = search.any_subject();
    let config = reader_config(program, Role::Query, None, true).with_parse_deflines(true);
    let config = match strand_of(&command) {
        Some(strand) => config.with_strand(strand),
        None => config,
    };
    let command_line = {
        let _run = enter(RunRank::new(rank));
        let mut source = FastaInputSource::from_bytes(query, config);
        let read = crate::blastinput::fasta_reader::read_queries(&mut source);
        let (end, eof) = match read.end {
            crate::blastinput::fasta_reader::QueryEnd::EofError { warnings } => {
                (QueryEnd::BlankLines, warnings)
            }
            end => (QueryEnd::of(end), Vec::new()),
        };
        (read_records(&read.records), end, eof)
    };
    assert_eq!(library, command_line);
    library
}

// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_input.cpp:140-155
// NCBI reference (598d8ae6): c++/src/objtools/readers/fasta.cpp:386-397
/// Line DBID item seqrank-env (review 2, S1): the library reads its queries before the call,
/// outside any run, and the call reads its own rank of a `gi`: where the call's first read
/// fails at a query record, the call's queries go on from there as the command line's reader
/// goes on (`FastaReader::read_one_seq_inner`): the record's defline messages and the post,
/// then a data line is the reader's `eNoDefline` (a), a record without one is skipped, its
/// messages the next record's (b) or the end's (c); with both `SEQ_ID_*` variables unreadable
/// two records are skipped (d); a record whose data line ends the reading with another error
/// ends it with `eNoDefline` there (g). A subject's failed read ends the call (e), as does a query
/// record that left its reading, which carries no note of it (f).
#[test]
fn a_calls_failed_rank_goes_on_as_the_command_lines_reader() {
    use crate::seqid::rank::{enter, GiRank, RankError, RunRank};
    let junk = || crate::ncbi_str::string_to_int(b"junk", 0).unwrap_err();
    let avoid = GiRank::unreadable("SEQ_ID_AVOID_GI", "AvoidGi", junk(), GiRank::Default);
    let GiRank::Unreadable(avoid_param) = avoid else {
        panic!("an unreadable rank");
    };
    let post = RankError(avoid_param).post_line("BLASTN");
    // 22 nucleotide letters at the end of the id: the reader's warning at the defline.
    let warned: &[u8] = b">gi|111|lcl|ACGTACGTACGTACGTACGTAC two\n";
    let blastn = |query: &[u8]| replayed_reading(Program::Blastn, avoid, query);
    // (a) The data line after the defline: the reader's error there, after the defline's
    // messages and the post.
    let (records, end, _) = blastn(
        &[
            b">lcl|q1 one\nACGT\n".as_slice(),
            warned,
            b"ACGT\n>lcl|q3 three\nACGT\n".as_slice(),
        ]
        .concat(),
    );
    assert_eq!(records.len(), 1);
    let QueryEnd::Error(error) = &end else {
        panic!("{end:?}");
    };
    assert!(
        String::from_utf8_lossy(error.message()).ends_with("around line 4"),
        "{error}"
    );
    assert!(error
        .warnings()
        .starts_with(b"Fasta Reader: sequence id ends with 22"));
    assert!(error.warnings().ends_with(&post));
    // (b) A defline after it: the record is skipped, its messages the next record's.
    let (records, end, _) = blastn(
        &[
            b">lcl|q1 one\nACGT\n".as_slice(),
            warned,
            b"\n>lcl|q2 three\nACGT\n".as_slice(),
        ]
        .concat(),
    );
    assert_eq!(end, QueryEnd::Input);
    assert_eq!(records.len(), 2);
    assert!(records[1]
        .3
        .starts_with(b"Fasta Reader: sequence id ends with 22"));
    assert!(records[1].3.ends_with(&post));
    // (c) The end of the input after it: the post ends the reading.
    let (records, end, eof) = blastn(b">lcl|q1 one\nACGT\n>gi|111 two\n");
    assert_eq!(records.len(), 1);
    assert_eq!((end, eof), (QueryEnd::BlankLines, post.clone()));
    // (d) Both variables unreadable: two reads fail, two records are skipped.
    let prefer = GiRank::unreadable(
        "SEQ_ID_PREFER_ACCESSION_OVER_GI",
        "PreferAccessionOverGi",
        junk(),
        avoid,
    );
    let GiRank::Unreadable(prefer_param) = prefer else {
        panic!("an unreadable rank");
    };
    let (records, end, _) = replayed_reading(
        Program::Blastn,
        prefer,
        b">gi|111 one\n>gi|222 two\n>gi|333 three\nACGT\n",
    );
    assert_eq!(end, QueryEnd::Input);
    assert_eq!(records.len(), 1);
    assert_eq!(
        records[0].3,
        [RankError(prefer_param).post_line("BLASTN"), post.clone()].concat()
    );
    // (g) A data line that ends the reading with another error: `eNoDefline` there.
    let (records, end, _) = blastn(b">lcl|q1 one\nACGT\n>gi|111 two\nACGTAC%%%%\n");
    assert_eq!(records.len(), 1);
    let QueryEnd::Error(error) = &end else {
        panic!("{end:?}");
    };
    assert!(
        String::from_utf8_lossy(error.message()).ends_with("around line 4"),
        "{error}"
    );
    assert_eq!(error.warnings(), post.as_slice());
    let search = crate::api::validate(Program::Blastn, &["-parse_deflines"]).unwrap();
    // (e) A subject's failed read ends the call.
    let records = read_input_records(&search, b">lcl|q1 one\nACGT\n", b">gi|9 s\nACGT\n").unwrap();
    {
        let _run = enter(RunRank::new(avoid));
        assert!(RankedInputs::of(&records.inputs(), Program::Blastn).is_err());
    }
    // (f) The records without their reading's notes: the failed read ends the call; with them the
    // call goes on.
    let records = read_input_records(&search, b">gi|111 two\n>lcl|q2 three\nACGT\n", b"").unwrap();
    {
        let _run = enter(RunRank::new(avoid));
        let left = Inputs::new(&records.query, &records.subject);
        assert!(RankedInputs::of(&left, Program::Blastn).is_err());
    }
    {
        let _run = enter(RunRank::new(avoid));
        assert!(RankedInputs::of(&records.inputs(), Program::Blastn).is_ok());
    }
}

// NCBI reference (598d8ae6): c++/src/objmgr/data_source.cpp:1439-1471 (cited at
// `IdScope::add_record`: the scope finds a subject's id among the queries)
/// Line DBID item seqrank-idscope (review 3 S3(b)): a query record that the call's failed rank
/// of a `gi` skips (b of `a_calls_failed_rank_goes_on_as_the_command_lines_reader`) and the
/// records after the one whose data line ends the queries (a) leave the call's ids
/// (`RankedInputs::rescope`), as the command line's reader, which never adds them, leaves them
/// out: a subject with the id of such a query is not found as it, where the reading before the
/// call (outside any run) found the two as one sequence of other contents (`IdScope::differs`).
#[test]
fn a_query_that_the_calls_rank_drops_leaves_the_calls_ids() {
    use crate::seqid::id_scope::{Collision, IdScope};
    use crate::seqid::rank::{enter, GiRank, RunRank};
    let junk = crate::ncbi_str::string_to_int(b"junk", 0).unwrap_err();
    let avoid = GiRank::unreadable("SEQ_ID_AVOID_GI", "AvoidGi", junk, GiRank::Default);
    let program = Program::Blastn;
    let search = crate::api::validate(program, &["-parse_deflines"]).unwrap();
    let subject: &[u8] = b">lcl|q2 subject\nACGTACGTAC\n";
    let ids = |records: &[FastaRecord]| records[0].believed().unwrap().ids.clone();
    // (b) The skipped record holds the subject's id; (a) the record after the one that ends the
    // queries does.
    let skipped: &[u8] = b">lcl|q1 one\nACGT\n>gi|111|lcl|q2 two\n\n>lcl|q3 three\nACGT\n";
    let after_end: &[u8] = b">lcl|q1 one\nACGT\n>gi|111|lcl|q3 two\nACGT\n>lcl|q2 three\nACGT\n";
    for (query, kept) in [(skipped, 2), (after_end, 1)] {
        let records = read_input_records(&search, query, subject).unwrap();
        let reading = records.id_scope.as_deref().expect("-parse_deflines");
        assert!(reading.differs(), "the reading holds every query");
        // The call's run and the command line's are two runs: each makes its own one failed read.
        let ranked = {
            let _run = enter(RunRank::new(avoid));
            RankedInputs::of(&records.inputs(), program).unwrap()
        };
        let inputs = ranked.inputs(records.inputs());
        assert_eq!(inputs.query.len(), kept);
        // The command line's readers of the run, in one scope: the subjects, then the queries.
        let _run = enter(RunRank::new(avoid));
        let command_line = std::sync::Arc::new(IdScope::new());
        for (role, bytes) in [(Role::Subject, subject), (Role::Query, query)] {
            let config = reader_config(program, role, None, true).with_parse_deflines(true);
            let mut source = FastaInputSource::from_bytes(bytes, config);
            source.set_id_scope(Some(command_line.clone()));
            match role {
                Role::Subject => drop(read_all(&mut source, &mut |_| Ok(())).unwrap()),
                Role::Query => {
                    let read = crate::blastinput::fasta_reader::read_queries(&mut source);
                    assert_eq!(read.records.len(), kept);
                }
            }
        }
        let scope = inputs.id_scope.expect("the call's ids");
        assert!(!scope.differs() && !command_line.differs());
        let subject_ids = ids(inputs.subject);
        assert_eq!(scope.collision(&subject_ids, "subject"), Collision::None);
        assert_eq!(
            scope.collision(&subject_ids, "subject"),
            command_line.collision(&subject_ids, "subject")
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
// (`BelievedIds::shared`); a subject of other letters is refused in both, in one text (two
// readings: the end of the call's query records at that query, `call_marks`).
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
        let two = call_marks(&search, inputs, QUERY_ANCHORED_IDENTITIES);
        assert_eq!(one.is_err(), refused, "{context}: one reading {one:?}");
        match one {
            Ok(one) => {
                assert_eq!(one, [true], "{context}: one reading");
                assert_eq!(two, (one, Ok(())), "{context}");
            }
            // The refused query is the first: no query records before it.
            Err(error) => {
                let end: Result<(), _> = Err((error.to_string(), Some(0)));
                assert_eq!(two, (Vec::new(), end), "{context}");
            }
        }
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
    let search = crate::api::validate(Program::Blastp, &["-parse_deflines"]).unwrap();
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
