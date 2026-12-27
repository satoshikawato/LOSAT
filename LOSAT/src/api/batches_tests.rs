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
    std::fs::remove_dir_all(&dir).unwrap();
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

// No NCBI counterpart: NCBI makes its search threads for each query batch
// (c++/src/algo/blast/api/prelim_stage.cpp:142-188); the batches of one call share one pool
// (`utils::threading::HeldPool`, line LIB-SESSION PR A).
/// The batches of one call at 2 threads build one pool, on one pool thread, which ends with the
/// last batch or a batch that fails, while the caller still holds the iterator, and with the
/// iterator where the caller drops it before its last batch; the call's database goes with its
/// last batch too. At 1 thread the batches build no pool and start no thread. Each call's records
/// are `run_collect`'s. In a child process of its own (`BATCH_SIZE=1`: a batch per query), which
/// counts the process's pools and pool threads.
#[cfg(all(feature = "parallel", not(target_arch = "wasm32")))]
#[test]
fn the_batches_of_a_call_share_one_pool_on_a_thread_that_ends_with_them() {
    // In a child of the test binary (`BATCH_SIZE`), which counts the process's pools.
    use crate::api::local_blast::local_blast_tests::lib_child_support;
    use crate::utils::threading::{POOLS_BUILT, POOL_THREADS};
    use std::sync::atomic::Ordering::SeqCst;
    let test = "the_batches_of_a_call_share_one_pool_on_a_thread_that_ends_with_them";
    if !lib_child_support::in_child(module_path!(), test, &[("BATCH_SIZE", "1")]) {
        return;
    }
    let query: Vec<FastaRecord> = (0..4)
        .map(|index| FastaRecord::new(format!("Query_{}", index + 1), b"q", PROTEIN))
        .collect();
    let subject = vec![FastaRecord::new("Subject_1", b"s", PROTEIN)];
    let counts = || {
        [
            POOLS_BUILT.load(SeqCst),
            POOL_THREADS[0].load(SeqCst),
            POOL_THREADS[1].load(SeqCst),
        ]
    };
    for (threads, built) in [("1", 0), ("2", 1)] {
        let search = validate(Program::Blastp, &["-num_threads", threads]).unwrap();
        let before = counts();
        let mut iterator = run_batches(&search, Inputs::new(&query, &subject)).unwrap();
        let batches: Vec<Batch> = iterator.by_ref().take(4).map(Result::unwrap).collect();
        assert_eq!(batches.len(), 4, "{threads} threads: a batch per query");
        // The iterator lives, and no `next` has said that the batches ended.
        let after = counts();
        assert!(iterator.next().is_none(), "{threads} threads: four batches");
        assert_eq!(
            after[0] - before[0],
            built,
            "{threads} threads: pools built"
        );
        assert_eq!(
            after[1] - before[1],
            built,
            "{threads} threads: pool threads"
        );
        assert_eq!(after[2], 0, "{threads} threads: the pool thread ended");
        let outcome = run_collect(&search, Inputs::new(&query, &subject), &["6"]).unwrap();
        let hsps: Vec<_> = batches.into_iter().flat_map(|batch| batch.hsps).collect();
        assert_eq!(hsps, outcome.hsps, "{threads} threads: the records");
    }
    // Dropped after its first batch: the pool thread ends and is joined with the iterator.
    let search = validate(Program::Blastp, &["-num_threads", "2"]).unwrap();
    let mut batches = run_batches(&search, Inputs::new(&query, &subject)).unwrap();
    assert_eq!(counts()[2], 0, "no thread before the first batch");
    batches.next().unwrap().unwrap();
    assert_eq!(counts()[2], 1, "the pool thread runs between batches");
    drop(batches);
    assert_eq!(counts()[2], 0, "the pool thread ended with the iterator");
    // A batch that fails (no subject).
    let mut batches = run_batches(&search, Inputs::new(&query, &[])).unwrap();
    assert!(batches.next().unwrap().is_err());
    assert_eq!(counts()[2], 0, "the pool thread ended with the failure");
    assert!(batches.next().is_none());
    // The database: held between the batches, closed after the last.
    let db = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/db_search/t5/phd_utf8");
    let db = db.to_str().unwrap();
    for threads in ["1", "2"] {
        let search = validate(Program::Blastp, &["-num_threads", threads]).unwrap();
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
