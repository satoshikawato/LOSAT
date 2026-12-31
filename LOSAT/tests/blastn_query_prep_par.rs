//! The batch preparation of blastn on the search pool (`LOSAT_X_QPREPPAR`,
//! `src/algorithm/blastn/blast_engine/x_query_prep_par.rs`) on whole searches.
//!
//! The switch is in the strict set (on unless it is `0`). It chooses between
//! two LOSAT code paths with the same result: the BLASTNA encoding of a query batch and the
//! ungapped Karlin blocks of its contexts made one after the other, or as ordered parallel maps on
//! the search pool. So the property under test is that the report does not depend on it: for
//! megablast, blastn, dc-megablast and blastn-short (at `-evalue 10`) with several queries
//! (pieces of LC738874 with microsatellites, runs of `N`, lower case letters, a poly-A query, a
//! query shorter than a triplet, one of 20 letters and one of 300 `N` followed by 400 letters) at
//! 1 and 4 threads (`-dust no` and other scores: also 8 and 16), the searches without the switch
//! and with it give the same bytes. The same holds with several query batches (`BATCH_SIZE`) and
//! when a batch is split into query chunks (`CHUNK_SIZE`). That the steps run on the pool's threads
//! is checked by the unit test `steps_run_on_the_pool_threads` in `x_query_prep_par.rs`; here the
//! sides of the switch's decision (`LOSAT_X_REACH`) show that the pool path ran at 4 threads and
//! not at one. That those bytes equal NCBI's is the business of the blastn fixtures.

use std::path::Path;

use crate::support::nucl::repeat_queries;
use crate::support::{fasta, losat, LosatCommand, Reach, TempFile, PREVIOUS_DEFAULT};

const SWITCH: (&str, &str) = ("LOSAT_X_QPREPPAR", "1");

/// The file of `repeat_queries`, removed when dropped.
fn queries() -> TempFile {
    let path = TempFile::keep_on_failure("losat_qpreppar", "queries.fa");
    std::fs::write(&path, repeat_queries()).expect("write the queries");
    path
}

/// One search of the queries against LC738868, `-outfmt 6` on standard output, with the given
/// variables. Returns the report and the standard error.
fn blastn(
    queries: &Path,
    extra: &[&str],
    threads: u32,
    switches: &[(&str, &str)],
) -> (Vec<u8>, String) {
    let run = losat()
        .arg("blastn")
        .query(queries)
        .subject(fasta("LC738868.fasta"))
        .args(extra)
        .args(["-outfmt", "6"])
        .threads(threads)
        .vars(PREVIOUS_DEFAULT)
        .vars(switches)
        .ok();
    (run.stdout, run.stderr)
}

/// For one task: the search without the switch at one thread, then off at 4 threads and on at 1
/// and 4 threads, all with the same bytes and no standard error; the switch's own path runs only at
/// 4 threads (the sides of its decision).
fn check_task(task: &str, extra: &[&str]) {
    let queries = queries();
    let mut args = vec!["-task", task];
    args.extend_from_slice(extra);
    let (expected, expected_stderr) = blastn(&queries, &args, 1, &[]);
    assert!(!expected.is_empty(), "{task}: no hits");
    assert_eq!(expected_stderr, "", "{task}");
    for threads in [1, 4] {
        // At one thread the search without the switch is `expected` itself.
        if threads > 1 {
            let (report, stderr) = blastn(&queries, &args, threads, &[]);
            assert!(report == expected, "{task} threads {threads}: off differs");
            assert_eq!(stderr, "", "{task} threads {threads}");
        }
        let reach = Reach::new("qpreppar");
        let (report, stderr) = blastn(&queries, &args, threads, &[SWITCH, reach.var()]);
        assert!(report == expected, "{task} threads {threads}: on differs");
        assert_eq!(stderr, "", "{task} threads {threads}");
        let sides = reach.sides("LOSAT_X_QPREPPAR");
        assert_eq!(sides.0, threads > 1, "{task} threads {threads}: {sides:?}");
    }
}

type Var = (&'static str, &'static str);

/// The searches of `env` (`BATCH_SIZE` and `CHUNK_SIZE` values), megablast: the report without
/// the switch at one thread, then off, and with the switch, at 4 threads, all the same bytes and no standard error. Returns whether the switch's own path ran (its decision's
/// new side).
fn check_env(env: &[Var]) -> bool {
    let queries = queries();
    let args = ["-task", "megablast"];
    let with = |extra: &[Var]| -> Vec<Var> { env.iter().chain(extra).copied().collect() };
    let (expected, stderr) = blastn(&queries, &args, 1, &with(&[]));
    assert!(!expected.is_empty(), "{env:?}: no hits");
    assert_eq!(stderr, "", "{env:?}");
    let (report, stderr) = blastn(&queries, &args, 4, &with(&[]));
    assert!(report == expected, "{env:?}: off differs");
    assert_eq!(stderr, "", "{env:?}");
    let reach = Reach::new("qpreppar-env");
    let mut on: Vec<(&str, &str)> = with(&[SWITCH]);
    on.push(reach.var());
    let (report, stderr) = blastn(&queries, &args, 4, &on);
    assert!(report == expected, "{env:?}: on differs");
    assert_eq!(stderr, "", "{env:?}");
    reach.sides("LOSAT_X_QPREPPAR").0
}

// Several batches (a batch size of 10,000 letters): each batch's steps run on the pool, and the
// report is the same.
#[test]
fn batches_prepared_in_several_batches() {
    assert!(check_env(&[("BATCH_SIZE", "10000")]));
}

// A batch that is split into query chunks (`CHUNK_SIZE` below the batch's letters): each part
// of a split query is searched as a batch of its own.
#[test]
fn split_query_chunks_prepared_on_the_pool() {
    assert!(check_env(&[
        ("BATCH_SIZE", "1000000"),
        ("CHUNK_SIZE", "7000")
    ],));
}

#[test]
fn megablast_batch_prepared_on_the_pool() {
    check_task("megablast", &[]);
}

#[test]
fn blastn_batch_prepared_on_the_pool() {
    check_task("blastn", &[]);
}

#[test]
fn dc_megablast_batch_prepared_on_the_pool() {
    check_task("dc-megablast", &[]);
}

// blastn-short (word size 7, the short-query scores); `check_task` asserts that it finds hits.
// `-evalue 10` instead of the task's 1000: a search writes 53,000 rows in 1.5 CPU s instead of
// 359,000 in 6-8 s. Every row still reads its context's ungapped block: blastn-short's gap costs
// (5/2 at 1/-3) are not in the table, so the gapped block of a context is made from its ungapped
// block. At 10 every query but `two` (no hits at either E-value) has hits on both strands.
#[test]
fn blastn_short_batch_prepared_on_the_pool() {
    check_task("blastn-short", &["-evalue", "10"]);
}

// Lower-case masking and another DUST window and level do not touch the encoding or the blocks.
#[test]
fn lowercase_masking_and_dust_parameters() {
    check_task("megablast", &["-dust", "10 32 2", "-lcase_masking"]);
}

// `-dust no` and other scores (other ungapped Karlin blocks): the same bytes with the switch at 1,
// 4, 8 and 16 threads, whose own path runs above one thread only. (There is no single-strand case:
// `-strand plus` and `minus` build their buffer serially, `build_strand_query_blastna_buffer`,
// whatever the switch says; its unit tests are in `blast_engine/run.rs`, the whole searches in
// `tests/blastn_strand.rs`.)
#[test]
fn dust_no_and_other_scores() {
    let queries = queries();
    for args in [
        &["-task", "megablast", "-dust", "no"][..],
        &[
            "-task",
            "blastn",
            "-reward",
            "2",
            "-penalty",
            "-3",
            "-gapopen",
            "5",
            "-gapextend",
            "2",
        ][..],
        &[
            "-task",
            "megablast",
            "-reward",
            "1",
            "-penalty",
            "-3",
            "-gapopen",
            "2",
            "-gapextend",
            "2",
        ][..],
    ] {
        let (expected, _) = blastn(&queries, args, 1, &[]);
        for threads in [1, 4, 8, 16] {
            let reach = Reach::new("qpreppar-scores");
            let (report, _) = blastn(&queries, args, threads, &[SWITCH, reach.var()]);
            assert!(report == expected, "{args:?} threads {threads}: on differs");
            let sides = reach.sides("LOSAT_X_QPREPPAR");
            assert_eq!(
                sides.0,
                threads > 1,
                "{args:?} threads {threads}: {sides:?}"
            );
        }
    }
}

// With LOSAT_X_STATS the two steps print their summed wall times and the number of fallbacks at
// exit (`encode_s= karlin_s= fallbacks=0`), with or without the switch, when a batch was prepared.
#[test]
fn stats_line_is_printed() {
    let queries = queries();
    let args = ["-task", "megablast"];
    let (expected, _) = blastn(&queries, &args, 1, &[]);
    for switches in [
        &[("LOSAT_X_STATS", "1")][..],
        &[("LOSAT_X_STATS", "1"), SWITCH][..],
    ] {
        let (report, stderr) = blastn(&queries, &args, 4, switches);
        assert!(report == expected, "{switches:?}: the report differs");
        let line = stderr
            .lines()
            .find(|line| line.starts_with("[X_STATS] QPREPPAR "))
            .unwrap_or_else(|| panic!("{switches:?}: no stats line:\n{stderr}"));
        let numbers: Vec<f64> = line["[X_STATS] QPREPPAR ".len()..]
            .split_whitespace()
            .map(|word| {
                word.split_once('=')
                    .and_then(|(_, value)| value.parse().ok())
                    .unwrap_or_else(|| panic!("{line}"))
            })
            .collect();
        assert_eq!(numbers.len(), 3, "{line}");
        assert_eq!(numbers[2], 0.0, "{line}");
    }
}
