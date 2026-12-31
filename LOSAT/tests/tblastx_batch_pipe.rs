//! The batch pipe of TBLASTX (`LOSAT_X_TBXPIPE`, `src/algorithm/tblastx/x_batch_pipe.rs`) on whole
//! searches.
//!
//! The switch is in the strict set (`src/utils/xswitch.rs`): it is on unless `LOSAT_X_TBXPIPE` is
//! `0`. With it on and two or more threads, the next query
//! batch starts when the batch before has ended its seed stage, and the batch loop takes the
//! results in its order. `[X_STATS] TBXPIPE` counts the planned and taken batches and how each was
//! started; `LOSAT_X_TBXPIPEHSPS=0` admits no early start.
//!
//! NCBI reference (598d8ae6): c++/src/app/blast/tblastx_app.cpp:176-195
//! The property under test is that the reports, the messages and the exit status do not depend on
//! the switch or on the thread count: the searches are compared with the same LOSAT searches with
//! the switch off. Each query record below is longer than TBLASTX's batch size (10,002 letters),
//! so each is a batch of its own.

use std::path::Path;

use crate::support::{expect_counts, fasta, losat, LosatCommand, Run, TempFile};

const PIPE_OFF: (&str, &str) = ("LOSAT_X_TBXPIPE", "0");
const NO_EARLY: (&str, &str) = ("LOSAT_X_TBXPIPEHSPS", "0");
const STATS: (&str, &str) = ("LOSAT_X_STATS", "1");
const THREADS: [u32; 5] = [1, 2, 4, 8, 16];

fn letters(name: &str) -> Vec<u8> {
    crate::support::letters(&fasta(name)).into_bytes()
}

/// A FASTA file of `records` (title, letters) in a temporary directory of its own, removed with
/// the file when the value is dropped (kept when the test panics, to be looked at).
fn write_fasta(file: &str, records: &[(String, &[u8])]) -> TempFile {
    let path = TempFile::keep_on_failure("losat-tbxpipe", file);
    crate::support::write_fasta(path.to_path_buf(), records, 70);
    path
}

/// Four query batches of 10,500 letters each from MelaMJNV, then the records `tail`.
fn queries(file: &str, tail: &[(String, &[u8])]) -> TempFile {
    let mela = letters("MelaMJNV.fasta");
    let mut records: Vec<(String, &[u8])> = (0..4)
        .map(|i| (format!("mela_{i}"), &mela[i * 60_000..i * 60_000 + 10_500]))
        .collect();
    records.extend(tail.iter().cloned());
    write_fasta(file, &records)
}

/// Two subjects of 45,000 letters each from PemoMJNVA, written per test (the tests run in
/// parallel; the reports name the file, so the runs of a test share it).
fn subjects() -> TempFile {
    let pemo = letters("PemoMJNVA.fasta");
    write_fasta(
        "subjects.fa",
        &[
            ("pemo_a".to_string(), &pemo[..45_000]),
            ("pemo_b".to_string(), &pemo[150_000..195_000]),
        ],
    )
}

/// One search with the variables `switches`, whatever its exit status is.
fn tblastx(
    query: &Path,
    subjects: &Path,
    threads: u32,
    outfmt: &str,
    switches: &[(&str, &str)],
) -> Run {
    losat()
        .vars(switches)
        .arg("tblastx")
        .query(query)
        .subject(subjects)
        .args(["-outfmt", outfmt])
        .threads(threads)
        .run()
}

/// The counters `names` of the `[X_STATS] TBXPIPE` line.
#[track_caller]
fn counters<const N: usize>(run: &Run, names: [&str; N]) -> [u64; N] {
    expect_counts(&run.stderr, "[X_STATS] TBXPIPE ", names)
}

#[test]
fn the_report_does_not_depend_on_the_pipe_at_any_thread_count() {
    let query = queries("four.fa", &[]);
    let subjects = subjects();
    let off = tblastx(&query, &subjects, 1, "6", &[PIPE_OFF]);
    assert_eq!(off.code, Some(0), "{}", off.stderr);
    assert!(!off.stdout.is_empty(), "the pairs have hits");
    for threads in THREADS {
        let on = tblastx(&query, &subjects, threads, "6", &[STATS]);
        assert_eq!(on.code, Some(0), "threads {threads}: {}", on.stderr);
        assert_eq!(on.stdout, off.stdout, "threads {threads}");
        if threads == 1 {
            // One thread: the loop searches every batch itself, as before.
            assert!(!on.stderr.contains("TBXPIPE"), "{}", on.stderr);
            continue;
        }
        let [planned, taken, early, loop_searched, key_mismatch] =
            counters(&on, ["planned", "taken", "early", "loop", "key_mismatch"]);
        assert_eq!(
            (planned, taken, key_mismatch),
            (4, 4, 0),
            "threads {threads}"
        );
        assert_eq!(early + loop_searched, 4, "threads {threads}");
        assert!(early >= 1, "threads {threads}: no batch started early");
    }
}

#[test]
fn the_pairwise_report_does_not_depend_on_the_pipe() {
    let query = queries("four_pairwise.fa", &[]);
    let subjects = subjects();
    let off = tblastx(&query, &subjects, 4, "0", &[PIPE_OFF]);
    let on = tblastx(&query, &subjects, 4, "0", &[]);
    assert!(off.code == Some(0) && on.code == Some(0), "{}", on.stderr);
    assert_eq!(on.stdout, off.stdout);
}

#[test]
fn without_room_for_held_hsps_the_loop_starts_every_batch() {
    let query = queries("four_no_early.fa", &[]);
    let subjects = subjects();
    let off = tblastx(&query, &subjects, 4, "6", &[PIPE_OFF]);
    let held = tblastx(&query, &subjects, 4, "6", &[NO_EARLY, STATS]);
    assert_eq!(held.code, Some(0), "{}", held.stderr);
    assert_eq!(held.stdout, off.stdout);
    assert_eq!(
        counters(&held, ["planned", "taken", "early", "loop"]),
        [4, 4, 0, 4]
    );
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_setup_cxx.cpp:632-652 (a query without
// letters gets a message; a batch whose queries all lack a valid context then stops the search
// after the reports of the batches before, `LOSAT engine error:`, exit 3).
#[test]
fn a_batch_that_fails_its_checks_stops_the_search_where_the_loop_stopped_it() {
    let query = queries("four_then_empty.fa", &[("empty".to_string(), &[][..])]);
    let subjects = subjects();
    let off = tblastx(&query, &subjects, 8, "6", &[PIPE_OFF]);
    let on = tblastx(&query, &subjects, 8, "6", &[STATS]);
    assert_eq!(on.code, off.code);
    assert_eq!(off.code, Some(3), "{}", off.stderr);
    assert_eq!(on.stdout, off.stdout);
    let without_counters: String = on
        .stderr
        .lines()
        .filter(|line| !line.starts_with("[X_STATS]"))
        .map(|line| format!("{line}\n"))
        .collect();
    assert_eq!(without_counters, off.stderr);
    let [planned, taken] = counters(&on, ["planned", "taken"]);
    assert_eq!((planned, taken), (4, 4));
}
