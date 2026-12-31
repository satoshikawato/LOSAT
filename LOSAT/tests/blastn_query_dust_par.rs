//! The DUST masks of a query batch on the search pool (`LOSAT_X_QPREPPAR`,
//! `src/algorithm/blastn/x_query_dust_par.rs`) on whole searches. The masks had a switch of their
//! own, `LOSAT_X_QDUSTPAR`, until 2026-11-01, when it was folded into `LOSAT_X_QPREPPAR` (same
//! rule: a pool of two or more threads and two or more queries).
//!
//! The switch is in the strict set (on unless it is `0`). It chooses between
//! two LOSAT code paths with the same result: the queries of a batch masked one after the other,
//! or the per-query map split over the search pool and collected in query order. So the property under
//! test is that the report does not depend on it: for megablast, blastn and dc-megablast with
//! several queries (pieces of LC738874 with microsatellites, runs of `N`, a poly-A query and a
//! query shorter than a triplet) at 1, 4, 8 and 16 threads, the searches without the switch and
//! with it give the same bytes, and `-dust no` makes no masks (no `[X_STATS] QDUSTPAR` line). The
//! same holds at 4 threads with several query batches (`BATCH_SIZE`) and when a batch is split into
//! query chunks (`CHUNK_SIZE`, which reaches `chunk_query_masks`). That the masks are made on the
//! pool's threads is checked by the unit test `masks_are_made_on_the_pool_threads` in
//! `x_query_dust_par.rs`; here the `pool=` count of the `[X_STATS] QDUSTPAR` line (the DUST calls
//! whose masks were made on the pool) shows that the pool path ran at 4, 8 and 16 threads and not
//! at one (QPREPPAR's reach marks also fire for the encoding and the Karlin blocks of the same
//! searches, so they cannot tell the masks apart). That those bytes equal NCBI's is the business of
//! the blastn fixtures.

use std::path::Path;

use crate::support::nucl::repeat_queries;
use crate::support::{fasta, losat, LosatCommand, TempFile, PREVIOUS_DEFAULT};

const SWITCH: (&str, &str) = ("LOSAT_X_QPREPPAR", "1");

/// The file of `repeat_queries`, removed when dropped.
fn queries() -> TempFile {
    let path = TempFile::keep_on_failure("losat_qdustpar", "queries.fa");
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

/// For one task: the search without the switch at one thread, then off and on at 1, 4, 8 and 16
/// threads, all with the same bytes and no standard error but the stats lines; the masks are made
/// on the pool only above one thread (`pool=` of the stats line).
fn check_task(task: &str, extra: &[&str]) {
    let queries = queries();
    let mut args = vec!["-task", task];
    args.extend_from_slice(extra);
    let (expected, expected_stderr) = blastn(&queries, &args, 1, &[]);
    assert!(!expected.is_empty(), "{task}: no hits");
    assert_eq!(expected_stderr, "", "{task}");
    for threads in [1, 4, 8, 16] {
        let (report, stderr) = blastn(&queries, &args, threads, &[]);
        assert!(report == expected, "{task} threads {threads}: off differs");
        assert_eq!(stderr, "", "{task} threads {threads}");
        let (report, stderr) = blastn(&queries, &args, threads, &[SWITCH, STATS]);
        assert!(report == expected, "{task} threads {threads}: on differs");
        assert_eq!(
            without_stats(&stderr),
            "",
            "{task} threads {threads}: {stderr}"
        );
        let pool = dust_pool_calls(&stderr);
        assert_eq!(pool > 0, threads > 1, "{task} threads {threads}: {stderr}");
    }
}

type Var = (&'static str, &'static str);

/// The searches of `env` (`BATCH_SIZE` and `CHUNK_SIZE` values), megablast: the report without
/// the switch at one thread, then off, and with the switch, at 4 threads, all the same bytes and no
/// standard error but the stats lines. Returns whether the masks were made on the pool (`pool=`).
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
    let (report, stderr) = blastn(&queries, &args, 4, &with(&[SWITCH, STATS]));
    assert!(report == expected, "{env:?}: on differs");
    assert_eq!(without_stats(&stderr), "", "{env:?}: {stderr}");
    dust_pool_calls(&stderr) > 0
}

const STATS: Var = ("LOSAT_X_STATS", "1");

/// Standard error without the `[X_STATS]` lines.
fn without_stats(stderr: &str) -> String {
    stderr
        .lines()
        .filter(|line| !line.starts_with("[X_STATS]"))
        .map(|line| format!("{line}\n"))
        .collect()
}

/// The `pool=` of the `[X_STATS] QDUSTPAR` line: the DUST calls whose masks were made on the
/// search pool (the switch's own path); 0 without the line.
fn dust_pool_calls(stderr: &str) -> u64 {
    stderr
        .lines()
        .find(|line| line.starts_with("[X_STATS] QDUSTPAR "))
        .and_then(|line| {
            line.split_whitespace()
                .find_map(|field| field.strip_prefix("pool="))
        })
        .map(|value| value.parse().expect("pool= is a count"))
        .unwrap_or(0)
}

// Several batches (a batch size of 10,000 letters): each batch's DUST masks are made on the pool,
// and the report is the same.
#[test]
fn queries_masked_in_several_batches() {
    assert!(check_env(&[("BATCH_SIZE", "10000")]));
}

// A batch that is split into query chunks (`CHUNK_SIZE` below the batch's letters): the parts of
// the split queries are masked by `chunk_query_masks`.
#[test]
fn split_query_chunks_masked_on_the_pool() {
    assert!(check_env(&[
        ("BATCH_SIZE", "1000000"),
        ("CHUNK_SIZE", "7000")
    ],));
}

#[test]
fn megablast_queries_masked_on_the_pool() {
    check_task("megablast", &[]);
}

#[test]
fn blastn_queries_masked_on_the_pool() {
    check_task("blastn", &[]);
}

#[test]
fn dc_megablast_queries_masked_on_the_pool() {
    check_task("dc-megablast", &[]);
}

// Another window and level, and the lower-case masking that merges with the DUST masks.
#[test]
fn dust_parameters_and_lowercase_masking() {
    check_task("megablast", &["-dust", "10 32 2", "-lcase_masking"]);
}

// `-dust no` makes no masks: the report is the same, and no DUST mask is made (QPREPPAR's other
// marks fire at 4, 8 and 16 threads, so the proof is the absence of the `[X_STATS] QDUSTPAR` line,
// which a masked batch prints; the same search with DUST on prints it).
#[test]
fn dust_no_is_not_acted_on() {
    let queries = queries();
    let args = ["-task", "megablast", "-dust", "no"];
    let (expected, _) = blastn(&queries, &args, 1, &[]);
    assert!(!expected.is_empty());
    for threads in [1, 4, 8, 16] {
        let (report, stderr) = blastn(&queries, &args, threads, &[SWITCH, ("LOSAT_X_STATS", "1")]);
        assert!(report == expected, "threads {threads}: on differs");
        assert!(!stderr.contains("QDUSTPAR"), "threads {threads}: {stderr}");
    }
    let (_, stderr) = blastn(
        &queries,
        &["-task", "megablast"],
        4,
        &[SWITCH, ("LOSAT_X_STATS", "1")],
    );
    assert!(stderr.contains("[X_STATS] QDUSTPAR "), "{stderr}");
}

// With LOSAT_TIMING (or LOSAT_X_STATS) the DUST step prints its summed wall time at exit, with or
// without the switch, when a batch was masked.
#[test]
fn timing_line_is_printed() {
    let queries = queries();
    let args = ["-task", "megablast"];
    let (expected, _) = blastn(&queries, &args, 1, &[]);
    for switches in [
        &[("LOSAT_TIMING", "1")][..],
        &[("LOSAT_TIMING", "1"), SWITCH][..],
    ] {
        let (report, stderr) = blastn(&queries, &args, 4, switches);
        assert!(report == expected, "{switches:?}: the report differs");
        let line = stderr
            .lines()
            .find(|line| line.starts_with("[TIMING] query_dust: "))
            .unwrap_or_else(|| panic!("{switches:?}: no timing line:\n{stderr}"));
        assert!(line.ends_with('s'), "{line}");
    }
    let (report, stderr) = blastn(&queries, &args, 4, &[("LOSAT_X_STATS", "1"), SWITCH]);
    assert!(report == expected, "the report differs with LOSAT_X_STATS");
    let line = stderr
        .lines()
        .find(|line| line.starts_with("[X_STATS] QDUSTPAR dust_s="))
        .unwrap_or_else(|| panic!("no stats line:\n{stderr}"));
    let mut fields = line["[X_STATS] QDUSTPAR ".len()..].split_whitespace();
    assert!(
        fields
            .next()
            .and_then(|field| field.strip_prefix("dust_s="))
            .is_some_and(|value| value.parse::<f64>().is_ok()),
        "{line}"
    );
    assert!(
        fields
            .next()
            .and_then(|field| field.strip_prefix("pool="))
            .is_some_and(|value| value.parse::<u64>().is_ok_and(|calls| calls > 0)),
        "{line}"
    );
    assert!(!stderr.contains("[TIMING] query_dust"), "{stderr}");
    // `-dust no` masks no batch: neither line is printed.
    let args = ["-task", "megablast", "-dust", "no"];
    let (_, stderr) = blastn(
        &queries,
        &args,
        4,
        &[("LOSAT_TIMING", "1"), ("LOSAT_X_STATS", "1"), SWITCH],
    );
    assert!(
        !stderr.contains("query_dust") && !stderr.contains("QDUSTPAR"),
        "{stderr}"
    );
}
