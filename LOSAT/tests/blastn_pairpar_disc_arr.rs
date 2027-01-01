//! The two-hit seed stage of dc-megablast for the diagonal array on the search pool
//! (`LOSAT_X_PAIRPARDISCARR`, `src/algorithm/blastn/blast_engine/x_pair_seed_disc.rs`) on whole
//! searches.
//!
//! NCBI keeps the diagonals of a query block of at most 8000 letters (both strands) in an array
//! (`kQueryLenForHashTable`), so a query of at most about 4000 bases takes the array, and
//! `LOSAT_X_PAIRPARDISC` (the diagonal hash only) never takes its chunks. The switch (in the
//! strict set: on unless it is `0`) chooses between
//! two LOSAT code paths with the same result: the subject scan cut into strips that the pool
//! threads scan, and the diagonal-array fold done by the owner thread in the scan order, or the
//! scan and fold of the reference code. So the property under test is that the report does not
//! depend on it: for discontiguous templates of both word sizes, one and two templates, the
//! search with the switch on at 1, 2, 4 and 5 threads gives the bytes of the search with it at
//! `0`, and the stage took the search's chunks (`LOSAT_X_REACH`). That those bytes equal NCBI's is
//! the business of the dc-megablast fixtures (`tests/blastn_regression_fixtures.py`, `dc.*`).
//!
//! The inputs are one subject (the stage takes it on the pool of two threads or more that
//! its owner has to itself, or with `LOSAT_X_BNDCONE` on one thread; subjects that are tasks of the
//! pool: `blastn_dc_latest.rs`) and queries cut
//! from LC738874 into files of this test: one query of 3900 bases (7801 letters with both
//! strands and the sentinel), and two queries of 1900 bases (four contexts in one array).

use std::path::Path;

use crate::support::{
    expect_counts, fasta, letters, losat, write_fasta, LosatCommand, Reach, TempFile,
};

const SWITCH_OFF: (&str, &str) = ("LOSAT_X_PAIRPARDISCARR", "0");

/// A query file of this test, in a directory of its own, with the pieces `(start, length)` of
/// LC738874 as records `q<start>`.
fn query_file(test: &str, pieces: &[(usize, usize)]) -> TempFile {
    let label = format!("blastn_pairpar_disc_arr_{test}");
    let file = TempFile::keep_on_failure(&label, "query.fa");
    let seq = letters(&fasta("LC738874.fasta"));
    let records: Vec<_> = pieces
        .iter()
        .map(|&(start, len)| (format!("q{start}"), &seq[start..start + len]))
        .collect();
    write_fasta(file.to_path_buf(), &records, 70);
    file
}

/// One search of `query` against LC738868, `-outfmt 6` on standard output, with the given
/// variables (the strict set at its defaults). Returns the report and the standard error.
fn blastn(
    query: &Path,
    task_args: &[&str],
    threads: u32,
    switches: &[(&str, &str)],
) -> (Vec<u8>, String) {
    let run = losat()
        .arg("blastn")
        .query(query)
        .subject(fasta("LC738868.fasta"))
        .args(["-task", "dc-megablast"])
        .args(task_args)
        .args(["-outfmt", "6"])
        .threads(threads)
        .vars(switches)
        .ok();
    (run.stdout, run.stderr)
}

/// The `chunks=` and `seeds=` counts of the stage's `LOSAT_TIMING` line
/// (`[TIMING] x_pairpardiscarr_seed: chunks=N strips=M seeds=S ...`) in `stderr`.
fn stage_counts(stderr: &str) -> (u64, u64) {
    let [chunks, seeds] = expect_counts(
        stderr,
        "[TIMING] x_pairpardiscarr_seed: ",
        ["chunks", "seeds"],
    );
    (chunks, seeds)
}

/// For one template: the search with the switch at `0` at one thread, then by default at 1, 2,
/// 4 and 5 threads (the same bytes, nothing on standard error, the stage took the search).
fn check_template(query: &Path, template: &[&str]) {
    let (expected, expected_stderr) = blastn(query, template, 1, &[SWITCH_OFF]);
    assert!(!expected.is_empty(), "{template:?}: no hits");
    assert_eq!(expected_stderr, "", "{template:?}");
    for threads in [1, 2, 4, 5] {
        let reach = Reach::new("pairpardiscarr");
        let (report, stderr) = blastn(query, template, threads, &[reach.var()]);
        assert!(
            report == expected,
            "{template:?} threads {threads}: the report differs from {SWITCH_OFF:?}"
        );
        assert_eq!(stderr, "", "{template:?} threads {threads}");
        assert!(
            reach.sides("LOSAT_X_PAIRPARDISCARR").0,
            "{template:?} threads {threads}: the stage took no chunk"
        );
    }
}

// The byte comparisons above would also pass if the stage silently stopped running: with
// LOSAT_TIMING the stage prints how many chunks it took; with the switch at `0` it takes none
// and prints no line.
#[test]
fn the_stage_runs_by_default_and_not_when_switched_off() {
    let query = query_file("runs", &[(180_000, 3900)]);
    let (expected, _) = blastn(&query, &[], 1, &[SWITCH_OFF]);
    assert!(!expected.is_empty());
    let (report, stderr) = blastn(&query, &[], 4, &[("LOSAT_TIMING", "1")]);
    assert!(report == expected, "the report differs by default");
    let (chunks, seeds) = stage_counts(&stderr);
    assert!(chunks > 0 && seeds > 0, "the stage took nothing:\n{stderr}");
    let off = &[SWITCH_OFF, ("LOSAT_TIMING", "1")][..];
    let (report, stderr) = blastn(&query, &[], 4, off);
    assert!(report == expected, "the report differs with {off:?}");
    assert!(
        !stderr.contains("[TIMING] x_pairpardiscarr_seed:"),
        "{off:?}:\n{stderr}"
    );
}

// `LOSAT_X_BNDCONE` (in the strict set): a search on one thread has no pool, and runs the stage
// on its own thread by default (the same bytes as the reference fold, chunks and seeds counted
// by the stage's LOSAT_TIMING line), the reference fold with the switch at `0` (no chunk).
#[test]
fn the_stage_runs_at_one_thread() {
    let query = query_file("one_thread", &[(180_000, 3900)]);
    let (expected, _) = blastn(&query, &[], 1, &[SWITCH_OFF]);
    assert!(!expected.is_empty());
    for (one, taken) in [("1", true), ("0", false)] {
        let on = [("LOSAT_X_BNDCONE", one), ("LOSAT_TIMING", "1")];
        let (report, stderr) = blastn(&query, &[], 1, &on);
        assert!(report == expected, "the report differs with {on:?}");
        let (chunks, seeds) = stage_counts(&stderr);
        if taken {
            assert!(
                chunks > 0 && seeds > 0,
                "{on:?}: the stage took nothing:\n{stderr}"
            );
        } else {
            assert_eq!((chunks, seeds), (0, 0), "{on:?}:\n{stderr}");
        }
    }
}

// The default template of dc-megablast (word size 11, coding, length 18), word size 12, the
// optimal template, and two templates (coding_and_optimal: per subject offset the first
// template's chain, then the second's).
#[test]
fn templates_give_the_same_report() {
    let query = query_file("templates", &[(180_000, 3900)]);
    check_template(&query, &[]);
    check_template(
        &query,
        &[
            "-word_size",
            "12",
            "-template_type",
            "coding",
            "-template_length",
            "21",
        ],
    );
    check_template(
        &query,
        &[
            "-word_size",
            "11",
            "-template_type",
            "optimal",
            "-template_length",
            "16",
        ],
    );
    check_template(
        &query,
        &[
            "-word_size",
            "11",
            "-template_type",
            "coding_and_optimal",
            "-template_length",
            "18",
        ],
    );
}

// Two queries in one array: four contexts, each with its own cutoffs and masks, folded into one
// `hit_level_array` whose diagonals the contexts share.
#[test]
fn two_queries_in_one_array_give_the_same_report() {
    let query = query_file("two", &[(165_000, 1900), (45_000, 1900)]);
    check_template(&query, &[]);
}

// A query block longer than 8000 letters keeps the diagonal hash: the stage takes no chunk (the
// hash stage, LOSAT_X_PAIRPARDISC, takes it).
#[test]
fn the_diagonal_hash_is_not_taken() {
    let query = query_file("hash", &[(180_000, 4100)]);
    let (expected, _) = blastn(&query, &[], 1, &[SWITCH_OFF]);
    let reach = Reach::new("pairpardiscarr-hash");
    let (report, stderr) = blastn(&query, &[], 4, &[reach.var()]);
    assert!(report == expected);
    assert_eq!(stderr, "");
    assert!(
        !reach.sides("LOSAT_X_PAIRPARDISCARR").0,
        "the stage took a chunk of the diagonal hash"
    );
    let (report, stderr) = blastn(&query, &[], 4, &[("LOSAT_TIMING", "1")]);
    assert!(report == expected);
    assert_eq!(stage_counts(&stderr).0, 0, "{stderr}");
}
