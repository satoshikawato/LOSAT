use super::*;
use crate::api::{run_collect, validate, FastaRecord, Program};

// Test protein: N-terminal part of E. coli AsnA (RefSeq NP_418200.1), Cys51 changed to Ala.
const PROTEIN: &[u8] = b"MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQ";

#[test]
fn a_batch_ends_where_it_reaches_its_size_and_a_query_past_the_interval_adds_nothing() {
    let query: Vec<FastaRecord> = (0..4)
        .map(|index| FastaRecord::new(format!("Query_{}", index + 1), b"q", PROTEIN))
        .collect();
    let subject = vec![FastaRecord::new("Subject_1", b"s", PROTEIN)];
    let search = validate(Program::Blastp, &[]).unwrap();
    let batches = run_batches(&search, Inputs::new(&query, &subject)).unwrap();
    assert_eq!(batches.query_count(), 4);
    let mut batches = batches;
    // The default size is 10,000 letters: one batch.
    let only = batches.next().unwrap().unwrap();
    assert_eq!(only.query_indices, 0..4);
    assert_eq!(only.hsps.len(), 4);
    assert!(batches.next().is_none());
    assert!(batches.next().is_none());
    let outcome = run_collect(&search, Inputs::new(&query, &subject), &["6"]).unwrap();
    assert_eq!(only.hsps, outcome.hsps);
    assert_eq!(only.query_stats, outcome.query_stats);
}

/// The version 4 protein database `tests/db_search/t5/phd_utf8` (its OID 1 a UTF8String
/// title) copied to `dir` as `name`, with the header record of OID 2 cut to its first byte:
/// NCBI's searches end there with exit status 0 and no message (`run::RunEnd::WithoutPost`).
#[cfg(unix)]
fn utf8_then_cut_database(dir: &std::path::Path) -> String {
    let source = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/db_search/t5");
    let read = |ext: &str| std::fs::read(source.join(format!("phd_utf8.{ext}"))).unwrap();
    let mut index = read("pin");
    let header = read("phr");
    let word = |at: usize| u32::from_be_bytes(index[at..at + 4].try_into().unwrap()) as usize;
    let mut at = 8;
    for _ in 0..2 {
        at += 4 + word(at);
    }
    let count = word(at);
    at += 4 + 8 + 4;
    let offsets: Vec<usize> = (0..=count).map(|k| word(at + 4 * k)).collect();
    let mut records: Vec<Vec<u8>> = (0..count)
        .map(|k| header[offsets[k]..offsets[k + 1]].to_vec())
        .collect();
    records[2] = vec![0x30];
    let mut offset = 0u32;
    for (k, record) in std::iter::once(&Vec::new()).chain(&records).enumerate() {
        offset += record.len() as u32;
        index[at + 4 * k..at + 4 * k + 4].copy_from_slice(&offset.to_be_bytes());
    }
    std::fs::write(dir.join("u.pin"), index).unwrap();
    std::fs::write(dir.join("u.phr"), records.concat()).unwrap();
    std::fs::write(dir.join("u.psq"), read("psq")).unwrap();
    dir.join("u").to_str().unwrap().to_string()
}

/// The batch in which the run ends without a post and with exit status 0 is the last, and
/// carries its diagnostics: NCBI's warning of the UTF8String read before the end, which the
/// command line writes (review 2 of RG-T5d, D3), in a run of one batch (with the run's own
/// messages) and in the second of two.
#[cfg(unix)]
#[test]
fn the_batch_where_the_run_ends_carries_its_diagnostics() {
    let dir = crate::utils::test_dir::temp_dir().join(format!(
        "losat-batches-end-{}-{:?}",
        crate::utils::test_dir::process_id(),
        std::thread::current().id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let db = utf8_then_cut_database(&dir);
    let fasta = std::fs::read_to_string(
        std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/db_search/t5/hd_q.faa"),
    )
    .unwrap();
    let letters: Vec<&str> = fasta
        .lines()
        .filter(|line| !line.starts_with('>'))
        .collect();
    let record = |name: &str, seq: &str| FastaRecord::new(name.to_string(), b"", seq.as_bytes());
    // NCBI's text in LOSAT's words (`crate::wording::losat_text`).
    let warning = crate::wording::losat_text(
        "Warning: (803.10) [blastp] CObjectIStreamAsnBinary: UTF8String data for \
         VisibleString member Blast-def-line-set.E.title, ASN.1 specification may \
         need an update\n",
    );
    let search = validate(Program::Blastp, &["-evalue", "1e-10"]).unwrap();
    // One batch: q0 reports OID 0, q1 reads OID 1 (the warning), q2 OID 2 (the end).
    let one: Vec<FastaRecord> = (0..3)
        .map(|k| record(&format!("q{k}"), letters[k]))
        .collect();
    let mut batches = run_batches(&search, Inputs::database(&one, &db)).unwrap();
    let only = batches.next().unwrap().unwrap();
    assert_eq!(only.query_indices, 0..3);
    assert!(only.hsps.is_empty());
    assert_eq!(only.query_stats, vec![None; 3]);
    assert_eq!(String::from_utf8_lossy(&only.diagnostics), warning);
    assert!(batches.next().is_none());
    // The messages of the batch's queries are those of the warnings that it wrote before the end.
    let mut replaced = one.clone();
    replaced[0] = record("q0", &format!("{}O", letters[0]));
    let mut batches = run_batches(&search, Inputs::database(&replaced, &db)).unwrap();
    let only = batches.next().unwrap().unwrap();
    assert_eq!(only.query_stats, vec![None; 3]);
    let diagnostics = String::from_utf8_lossy(&only.diagnostics);
    let messages: Vec<_> = only
        .query_messages
        .iter()
        .map(|message| (message.q_idx, message.text.as_str()))
        .collect();
    assert_eq!(diagnostics, warning);
    assert_eq!(messages, vec![]);
    assert!(batches.next().is_none());
    // Two batches: a first query of 10,000 letters fills the first; the second ends the run.
    let long: String = letters[0].chars().cycle().take(10_000).collect();
    let two = vec![
        record("q0", &long),
        record("q1", letters[1]),
        record("q2", letters[2]),
    ];
    let mut batches = run_batches(&search, Inputs::database(&two, &db)).unwrap();
    let first = batches.next().unwrap().unwrap();
    assert_eq!(first.query_indices, 0..1);
    assert!(first.diagnostics.is_empty());
    let last = batches.next().unwrap().unwrap();
    assert_eq!(last.query_indices, 1..3);
    assert!(last.hsps.is_empty());
    assert_eq!(String::from_utf8_lossy(&last.diagnostics), warning);
    assert!(batches.next().is_none());
    // The run ends in its second batch, with queries left for a third: the database closes there.
    let mut three = two.clone();
    three.extend([record("q3", &long), record("q4", letters[0])]);
    let mut batches = run_batches(&search, Inputs::database(&three, &db)).unwrap();
    batches.next().unwrap().unwrap();
    assert!(batches.start.databases().blastp.holds_database());
    assert_eq!(batches.next().unwrap().unwrap().query_indices, 1..4);
    assert!(!batches.start.databases().blastp.holds_database());
    assert!(batches.next().is_none());
    std::fs::remove_dir_all(&dir).unwrap();
}

/// With columns, the batch in which the run ends without a post is that of a run without them: no
/// records, so columns without values, also where a query before the end has a row in the reports.
#[cfg(unix)]
#[test]
fn the_batch_where_the_run_ends_has_columns_without_values() {
    use crate::api::{ColumnData, Columns};
    let dir = crate::utils::test_dir::TempDir::unique("columns-end");
    let db = utf8_then_cut_database(&dir);
    let path = std::path::Path::new(env!("CARGO_MANIFEST_DIR"));
    let fasta = std::fs::read(path.join("tests/db_search/t5/hd_q.faa")).unwrap();
    let queries = crate::api::read_fasta(Program::Blastp, crate::api::Role::Query, &fasta).unwrap();
    let search = validate(Program::Blastp, &["-evalue", "1e-10"]).unwrap();
    // One batch whose third query ends the run; two, where a first query of 10,000 letters fills
    // the first.
    let mut long = queries[..3].to_vec();
    let letters: Vec<u8> = queries[0]
        .seq()
        .iter()
        .copied()
        .cycle()
        .take(10_000)
        .collect();
    long[0] = FastaRecord::new("q0", b"", &letters);
    for (queries, sizes) in [(&queries[..3], &[0][..]), (&long, &[1, 0])] {
        let inputs = Inputs::database(queries, &db);
        let plain: Vec<_> = run_batches(&search, inputs).unwrap().collect();
        let mut batches = run_batches(&search, inputs)
            .unwrap()
            .with_columns(Columns::parse(["qcovs", "stitle", "evalue"]).unwrap());
        for (plain, &size) in plain.iter().zip(sizes) {
            assert_eq!(batches.next().as_ref(), Some(plain));
            assert_eq!(plain.as_ref().unwrap().hsps.is_empty(), size == 0);
            let values = batches.take_columns().unwrap();
            assert_eq!(values.len(), plain.as_ref().unwrap().hsps.len());
            for column in ["qcovs", "stitle"] {
                let held = match values.get(crate::api::Column::from_name(column).unwrap()) {
                    Some(ColumnData::Int(numbers)) => numbers.len(),
                    Some(ColumnData::Text(text)) => text.len(),
                    None => panic!("{column}"),
                };
                assert_eq!(held, values.len(), "{column}");
            }
        }
        assert_eq!(plain.len(), sizes.len());
        assert!(batches.next().is_none());
        assert!(batches.take_columns().is_none());
    }
}

/// The calls of a session give what the one-shot entries give where a call's run ends without a
/// post, and after it: the warning of the UTF8String comes with every call that reads it.
#[cfg(unix)]
#[test]
fn a_session_goes_on_after_a_run_that_ends_without_a_post() {
    let dir = crate::utils::test_dir::TempDir::unique("session-end");
    let db = utf8_then_cut_database(&dir);
    let path = std::path::Path::new(env!("CARGO_MANIFEST_DIR"));
    let fasta = std::fs::read(path.join("tests/db_search/t5/hd_q.faa")).unwrap();
    let queries = crate::api::read_fasta(Program::Blastp, crate::api::Role::Query, &fasta).unwrap();
    let search = validate(Program::Blastp, &["-evalue", "1e-10"]).unwrap();
    let mut session = crate::api::open_session(&search, &db, &mut Vec::<u8>::new()).unwrap();
    // OID 1 (the warning), OID 2 (the end), both, then OID 1 and OID 0 again.
    for call in [1..2, 2..3, 1..3, 1..2, 0..1] {
        let query = &queries[call.clone()];
        let inputs = Inputs::database(query, &db);
        let asked = crate::api::Queries::new(query);
        let over_session: Vec<_> = session.batches(asked).unwrap().collect();
        let alone: Vec<_> = run_batches(&search, inputs).unwrap().collect();
        assert_eq!(over_session, alone, "{call:?}");
        let batch = alone[0].as_ref().unwrap();
        assert_eq!(batch.hsps.is_empty(), call.contains(&2), "{call:?}");
        assert_eq!(!batch.diagnostics.is_empty(), call.contains(&1), "{call:?}");
        for outfmt in ["0", "6"] {
            assert_eq!(
                session.run_collect(asked, &[outfmt]),
                run_collect(&search, inputs, &[outfmt]),
                "{call:?}, -outfmt {outfmt}"
            );
        }
    }
}

#[test]
fn a_failure_ends_the_batches() {
    let query = vec![FastaRecord::new("Query_1", b"q", PROTEIN)];
    let search = validate(Program::Blastp, &[]).unwrap();
    let mut batches = run_batches(&search, Inputs::new(&query, &[])).unwrap();
    assert!(matches!(batches.next(), Some(Err(Error::Search(_)))));
    assert!(batches.next().is_none());
}

#[test]
fn queries_without_a_record_are_one_call() {
    let subject = vec![FastaRecord::new("Subject_1", b"s", PROTEIN)];
    let search = validate(Program::Blastp, &[]).unwrap();
    let mut batches = run_batches(&search, Inputs::new(&[], &subject)).unwrap();
    let only = batches.next().unwrap().unwrap();
    assert_eq!(only.query_indices, 0..0);
    assert_eq!(
        String::from_utf8_lossy(&only.diagnostics),
        "Warning: [blastp] Query is Empty!\n"
    );
    assert!(batches.next().is_none());
}

/// Checks that the batches of each program, one sequence against itself or its like, end as the
/// whole run: with its error, or with its records where the program is in `searching`.
#[cfg(not(target_arch = "wasm32"))]
fn check_batches_end_as_the_run(programs: &[Program], searching: &[Program]) {
    let protein = [FastaRecord::new("p", b"p", PROTEIN)];
    let letters: Vec<u8> = PROTEIN
        .iter()
        .flat_map(|&letter| [0, 1, 3].map(|shift| b"ACGT"[usize::from(letter >> shift & 3)]))
        .collect();
    let nucleotide = [FastaRecord::new("n", b"n", &letters)];
    for &program in programs {
        let (query, subject) = match program {
            Program::Blastp => (&protein, &protein),
            Program::Blastx => (&nucleotide, &protein),
            Program::Tblastn => (&protein, &nucleotide),
            _ => (&nucleotide, &nucleotide),
        };
        let search = validate(program, &[]).unwrap();
        let inputs = Inputs::new(query, subject);
        let whole = run_collect(&search, inputs, &["6"]).map(|outcome| outcome.hsps);
        let batches: Result<Vec<Batch>, Error> = run_batches(&search, inputs).unwrap().collect();
        let batches = batches.map(|all| {
            let records = all.into_iter().flat_map(|batch| batch.hsps);
            records.collect::<Vec<_>>()
        });
        assert_eq!(batches, whole, "{program:?}");
        assert_eq!(whole.is_ok(), searching.contains(&program), "{program:?}");
    }
}

/// With `-parse_deflines`, a PHI-BLAST query without letters has no id that another query meets
/// (`query_batch::scope_ids`; `PD-LOSAT-NCBI-DEFECTS`), in the batches as in the whole run: of `q1`
/// without letters, `Q1` and `q2`, the first two are one batch of one letter at least, and the run's
/// scope of `-subject` takes `Q1` for no repeat of `q1`.
#[test]
fn a_phi_query_without_letters_lends_no_id_to_the_batches() {
    let options = ["-num_iterations", "1", "-evalue", "1", "-parse_deflines"];
    let search = validate(Program::Psiblast, &options).unwrap();
    let read = |path: &str| std::fs::read(path).unwrap();
    let (queries, subjects) = crate::api::read_inputs(
        &search,
        &read("tests/fasta/psiblast/phi_empty_ids.faa"),
        &read("tests/fasta/PajaWSV.faa"),
    )
    .unwrap();
    let lengths: Vec<usize> = queries.iter().map(|query| query.seq().len()).collect();
    assert_eq!(lengths, [0, 104, 624]);
    let pattern = read("tests/fixtures/phi/c2c.pat");
    for inputs in [
        Inputs::new(&queries, &subjects),
        Inputs::database(&queries, "tests/db_search/paja"),
    ] {
        let inputs = inputs.phi_pattern(&pattern);
        let whole = run_collect(&search, inputs, &["6"]).unwrap();
        let batches: Result<Vec<Batch>, Error> = run_batches(&search, inputs).unwrap().collect();
        let batches = batches.unwrap();
        let ranges: Vec<Range<usize>> = batches.iter().map(|b| b.query_indices.clone()).collect();
        assert_eq!(ranges, [0..2, 2..3]);
        let hsps: Vec<_> = batches.into_iter().flat_map(|batch| batch.hsps).collect();
        assert_eq!(hsps, whole.hsps);
        for (query, hits) in [(0, false), (1, true), (2, true)] {
            assert_eq!(hsps.iter().any(|hsp| hsp.q_idx == query), hits, "{query}");
        }
    }
}

// NCBI reference (598d8ae6): c++/src/app/blast/tblastx_app.cpp:136-137
/// A `BATCH_SIZE` of 0 reads no query: the batches end with the run's error, but BLASTN's, whose
/// application takes 0 as no size.
#[cfg(not(target_arch = "wasm32"))]
#[test]
fn a_batch_size_of_zero_ends_the_batches_as_the_run() {
    let test = "a_batch_size_of_zero_ends_the_batches_as_the_run";
    if crate::lib_child_support::in_child(module_path!(), test, &[("BATCH_SIZE", "0")]) {
        use Program::{Blastn, Blastp, Blastx, Tblastn, Tblastx};
        check_batches_end_as_the_run(&[Blastn, Blastp, Blastx, Tblastn, Tblastx], &[Blastn]);
    }
}

// NCBI reference (598d8ae6): c++/src/app/blast/blastn_app.cpp:261-272
/// A `CHUNK_SIZE` of 1000 leaves BLASTN's batches no letters (the size less 1000): they end with
/// the run's error.
#[cfg(not(target_arch = "wasm32"))]
#[test]
fn a_chunk_size_that_leaves_no_batch_size_ends_the_batches_as_the_run() {
    let test = "a_chunk_size_that_leaves_no_batch_size_ends_the_batches_as_the_run";
    if crate::lib_child_support::in_child(module_path!(), test, &[("CHUNK_SIZE", "1000")]) {
        check_batches_end_as_the_run(&[Program::Blastn], &[]);
    }
}

// Line WQA D48 with line RG-T item W2i (merge of 2026-12-07): the end of the batches after their
// last is the run's end (`end_run`: psiblast's `-out_ascii_pssm` stream, which fails at
// `/dev/full`), then the end of its posts to the file of `-logfile` (`log_end`: a post of the
// start that the file did not take), as the command line's run ends
// (`cli::exit_on_native_error_deleting`, `cli::main_entry`): one error, "BLAST failed to write
// output" (exit status 6 on the command line), whichever failed; a run that ends with the PSSM's
// error keeps it, and the end comes once.
#[cfg(target_os = "linux")]
#[test]
fn the_batches_end_with_one_error_of_the_pssm_stream_or_the_logfile() {
    let fixture = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fasta/psiblast");
    let read = |role: crate::api::Role, name: &str| {
        let bytes = std::fs::read(fixture.join(name)).unwrap();
        crate::api::read_fasta(Program::Psiblast, role, &bytes).unwrap()
    };
    let queries = read(crate::api::Role::Query, "q1b_gi.faa");
    let subjects = read(crate::api::Role::Subject, "q1_subj_ids.faa");
    let inputs = Inputs::new(&queries, &subjects);
    let ended = |options: &[&str], log_failed: bool| {
        let search = validate(Program::Psiblast, options).unwrap();
        let mut batches = run_batches(&search, inputs).unwrap();
        if log_failed {
            batches.log = crate::api::start::RunLog::start_failed_for_tests();
        }
        let mut ends = Vec::new();
        assert!(batches.next().unwrap().is_ok(), "the one batch");
        for end in batches.by_ref() {
            ends.push(String::from_utf8_lossy(end.unwrap_err().message()).into_owned());
        }
        assert!(batches.next().is_none(), "the end comes once");
        ends
    };
    let failure = vec!["BLAST failed to write output\n".to_owned()];
    let pssm = [
        "-save_pssm_after_last_round",
        "-out_ascii_pssm",
        "/dev/full",
    ];
    assert_eq!(ended(&pssm, false), failure, "the PSSM stream");
    assert_eq!(ended(&pssm, true), failure, "the PSSM stream and the log");
    assert_eq!(ended(&[], true), failure, "the log");
    assert!(ended(&[], false).is_empty(), "no failure");
}

// NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:193-277
/// The database of a call is held between its batches and closes with the last, while the caller
/// still holds the iterator; the records of the batches on `-subject` are `run_collect`'s (those on
/// a database: `the_batches_of_a_call_read_one_restricted_database`). At 1 and 2 threads, in a
/// child process of its own (`BATCH_SIZE=1`: a batch per query).
#[cfg(all(feature = "parallel", not(target_arch = "wasm32")))]
#[test]
fn the_database_of_a_call_closes_with_its_last_batch() {
    use crate::lib_child_support;
    let test = "the_database_of_a_call_closes_with_its_last_batch";
    if !lib_child_support::in_child(module_path!(), test, &[("BATCH_SIZE", "1")]) {
        return;
    }
    let query: Vec<FastaRecord> = (0..4)
        .map(|index| FastaRecord::new(format!("Query_{}", index + 1), b"q", PROTEIN))
        .collect();
    let subject = vec![FastaRecord::new("Subject_1", b"s", PROTEIN)];
    let db = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/db_search/t5/phd_utf8");
    let db = db.to_str().unwrap();
    for threads in ["1", "2"] {
        let search = validate(Program::Blastp, &["-num_threads", threads]).unwrap();
        let batches: Vec<Batch> = run_batches(&search, Inputs::new(&query, &subject))
            .unwrap()
            .map(Result::unwrap)
            .collect();
        assert_eq!(batches.len(), 4, "{threads} threads: a batch per query");
        let outcome = run_collect(&search, Inputs::new(&query, &subject), &["6"]).unwrap();
        let hsps: Vec<_> = batches.into_iter().flat_map(|batch| batch.hsps).collect();
        assert_eq!(hsps, outcome.hsps, "{threads} threads: the records");
        let mut batches = run_batches(&search, Inputs::database(&query[..2], db)).unwrap();
        let mut held = Vec::new();
        for _ in 0..2 {
            batches.next().unwrap().unwrap();
            held.push(batches.start.databases().blastp.holds_database());
        }
        assert_eq!(held, [true, false], "{threads} threads");
        assert!(batches.next().is_none());
    }
}

// NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:364-378
/// deltablast's round 1 begins every result of a batch before it reports the first
/// (`FormatObserver::round_result`): the events of each go to its own part.
#[test]
fn a_batch_files_the_events_of_each_result_under_its_part() {
    let mut observer = BatchObserver {
        diagnostics: Arc::default(),
        queries_begin: None,
        extensions: None,
        parts: Parts::new(false),
    };
    observer.round_begin(0, 1, 0);
    observer.round_begin(1, 1, 0);
    for query in [0, 1] {
        observer.round_result(query, 1, 0);
        assert_eq!(observer.parts.current(), query);
    }
}
