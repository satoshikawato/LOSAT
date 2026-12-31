//! A query batch's lookup tables dropped when its preliminary stage ends
//! (`src/algorithm/blastn/blast_engine/x_lut_drop.rs`) on whole searches.
//!
//! It changes when the tables are freed, not what the search computes: the traceback reads the
//! HSPs that the preliminary stage kept, and the tables are passed to the scan only (so the
//! compiler shows that the traceback does not read them). The property under test is that the
//! search drops the tables of its batches (with `LOSAT_TIMING` it prints
//! `[TIMING] x_bn_lut_drop: batches=` with a count above 0) and that the report at four threads
//! equals the one-thread report. Every task builds its own kind of table (megablast the contiguous
//! megablast table, blastn and blastn-short the small or the direct table, dc-megablast the
//! discontiguous tables), against a subject file (`-subject`) and a database (`-db`), at one and
//! four threads. That those bytes equal NCBI's is the business of the fixture suites.

use std::path::{Path, PathBuf};

use crate::support::{fasta, letters, losat, makeblastdb, scratch, LosatCommand};

const TIMING: (&str, &str) = ("LOSAT_TIMING", "1");
const TASKS: [&str; 4] = ["megablast", "dc-megablast", "blastn", "blastn-short"];

/// The query (the first 4,000 letters of LC738874) and a database of LC738868 made with
/// `losat makeblastdb`, in `dir`.
fn inputs(dir: &Path) -> (PathBuf, PathBuf) {
    let genome = letters(&fasta("LC738874.fasta"));
    let query = dir.join("q4000.fna");
    std::fs::write(&query, format!(">q4000\n{}\n", &genome[..4_000])).expect("write the query");
    let db = dir.join("lc738868");
    makeblastdb(&fasta("LC738868.fasta"), "nucl", &db, &[]);
    (query, db)
}

/// One search of `query` against `subjects` (`-subject` or `-db`, `-outfmt 6` on standard output)
/// with the given variables. Returns the report and the standard error.
fn search(
    task: &str,
    query: &Path,
    subjects: (&str, &Path),
    threads: u32,
    switches: &[(&str, &str)],
) -> (Vec<u8>, String) {
    let run = losat()
        .arg("blastn")
        .query(query)
        .arg(subjects.0)
        .arg(subjects.1)
        .args(["-task", task])
        .args(["-outfmt", "6"])
        .threads(threads)
        .vars(switches)
        .ok();
    (run.stdout, run.stderr)
}

/// The count of `[TIMING] x_bn_lut_drop: batches=` in `stderr` (`None` without the line).
fn dropped_batches(stderr: &str) -> Option<u64> {
    stderr.lines().find_map(|line| {
        line.strip_prefix("[TIMING] x_bn_lut_drop: batches=")
            .map(|count| count.trim().parse().expect("a count"))
    })
}

// The search drops each batch's tables after its preliminary stage and says so with
// LOSAT_TIMING. The report is the same at four threads.
#[test]
fn the_batches_drop_their_tables_and_the_report_is_the_same_at_four_threads() {
    let dir = scratch("losat-lutdrop-report");
    let (query, db) = inputs(&dir);
    let subject = fasta("LC738868.fasta");
    for task in TASKS {
        for subjects in [("-subject", subject.as_path()), ("-db", db.as_path())] {
            let what = format!("{task} {}", subjects.0);
            let (default, stderr) = search(task, &query, subjects, 1, &[TIMING]);
            assert!(!default.is_empty(), "{what}: no hits");
            assert!(
                dropped_batches(&stderr).is_some_and(|count| count > 0),
                "{what}: no batch dropped its tables: {stderr}"
            );
            let (report, stderr) = search(task, &query, subjects, 4, &[]);
            assert_eq!(report, default, "{what} threads 4");
            assert_eq!(stderr, "", "{what} threads 4");
        }
    }
}
