//! The order of the TBLASTX two-hit stage (`src/algorithm/tblastx/x_seed_bucket.rs`) on a whole
//! search, against the output of NCBI BLAST+ 2.17.0.
//!
//! The bucketed order runs by default where TBLASTX is in its scan loop with a diagonal table of at
//! least 2^21 cells. The searches of the fixture suites do not get there (the unit path takes them,
//! and their tables are smaller), so these tests bring a small search there: one thread with the
//! diagnostic chunk scan (`LOSAT_TBLASTX_SERIAL_SCAN_CHUNKS=1`, a gate of the unit path) for the
//! scan loop (`[X_STATS] PAIRPAR units=0 fallback_gate=1`), `LOSAT_X_SEEDBUCKET_MIN_CELLS=0` for
//! any table size, and `LOSAT_X_SEEDBUCKET_CELLS=256` with `LOSAT_X_SEEDBUCKET_BUDGET=64` for
//! several buckets and several flushes per scan. Every test reads the `[X_STATS] SEEDBUCKET` line
//! to check which order ran, not only that the output is equal.
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:509-516
//! NCBI handles the hits of a scan in scan order. The bucketed order handles them one range of
//! `diag_coord` after the other and must give the same report. The expected output
//! (`tests/fixtures/tblastx_link_fast/short_hsp.ncbi_2.17.0.fmt6.out`) was produced by NCBI
//! BLAST+ 2.17.0, which runs the loop above.

use crate::support::{losat, LosatCommand, Run, ShortHsp};

/// The variables that bring the fixture search to the scan loop with several buckets and
/// several flushes per scan, and print the counters. The run is at one thread (the default), where
/// the chunk scan's gate leaves the fixture search to the scan loop.
const SCAN_LOOP: [(&str, &str); 5] = [
    ("LOSAT_TBLASTX_SERIAL_SCAN_CHUNKS", "1"),
    ("LOSAT_X_SEEDBUCKET_MIN_CELLS", "0"),
    ("LOSAT_X_SEEDBUCKET_CELLS", "256"),
    ("LOSAT_X_SEEDBUCKET_BUDGET", "64"),
    ("LOSAT_X_STATS", "1"),
];

/// One TBLASTX run of the fixture pair (`-outfmt 6` on standard output) with `SCAN_LOOP` and
/// the given variables as its only variables that choose a code path.
fn tblastx(switches: &[(&str, &str)]) -> Run {
    losat()
        .arg("tblastx")
        .query(ShortHsp::query())
        .subject(ShortHsp::subject())
        .args(["-outfmt", "6"])
        .vars(&SCAN_LOOP)
        .vars(switches)
        .ok()
}

/// The counters `units` and `fallback_gate` of the `[X_STATS] PAIRPAR` line.
fn pair_par(run: &Run) -> [u64; 2] {
    ["units", "fallback_gate"].map(|name| run.number("[X_STATS] PAIRPAR ", name))
}

/// One counter of the `[X_STATS] SEEDBUCKET` line.
fn counter(run: &Run, name: &str) -> u64 {
    run.number("[X_STATS] SEEDBUCKET ", name)
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:509-516
// By default (a table of at least the minimum cells) the scans run in the bucketed order, more than
// one flush in at least one of them, and the report is NCBI's. The scan loop ran, not the units.
#[test]
fn the_bucketed_order_runs_by_default_and_matches_ncbi() {
    let run = tblastx(&[]);
    let stderr = &run.stderr;
    assert_eq!(run.stdout, ShortHsp::ncbi_report(), "default");
    assert_eq!(pair_par(&run), [0, 1], "the scan loop:\n{stderr}");
    let scans = counter(&run, "bucketed_scans");
    assert!(scans > 0, "the bucketed order did not run:\n{stderr}");
    assert!(
        counter(&run, "flushes") > scans,
        "no scan flushed more than once:\n{stderr}"
    );
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:509-516
// A table below the minimum cells (2^21, the default of `LOSAT_X_SEEDBUCKET_MIN_CELLS`; a later
// variable overrides `SCAN_LOOP`'s 0) keeps the scan order: no bucketed scan, the report is NCBI's.
#[test]
fn a_table_below_the_threshold_keeps_the_scan_order() {
    let below = ("LOSAT_X_SEEDBUCKET_MIN_CELLS", "2097152");
    let run = tblastx(&[below]);
    let stderr = &run.stderr;
    assert_eq!(run.stdout, ShortHsp::ncbi_report(), "{below:?}");
    assert_eq!(pair_par(&run), [0, 1], "the scan loop:\n{stderr}");
    assert_eq!(counter(&run, "bucketed_scans"), 0, "{below:?}:\n{stderr}");
}
