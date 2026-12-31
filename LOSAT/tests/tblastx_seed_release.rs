//! The early release of the TBLASTX seed-stage tables
//! (`src/algorithm/tblastx/x_seed_release.rs`) on whole searches.
//!
//! The unit path (`x_pair_par.rs`) with its group tables is freed when the units of the
//! batch's last subject have run, before their lists are merged; the batch's lookup table is
//! freed when the last seed stage has ended; and the worker's diagonal table is either not
//! created (the unit path takes the batch) or dropped at that point (the reference frame loop
//! ran). Every test reads the `[X_STATS] SEEDRELEASE` line to check which of these happened, not
//! only that the output is equal.
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1604-1605
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:110-113
//! NCBI keeps its lookup table and its diagonal table until every subject has been searched and
//! linked. Freeing LOSAT's copies earlier must give the same report. For the fixture pair the
//! expected output (`tests/fixtures/tblastx_link_fast/short_hsp.ncbi_2.17.0.fmt6.out`) was
//! produced by NCBI BLAST+ 2.17.0.
//!
//! The searches with several subject records are compared with the same LOSAT search on the
//! reference frame loop at one thread, not with an NCBI file: the release computes nothing, it
//! only frees memory, so the property under test is that the report does not depend on the path
//! or the thread count. That those reports equal NCBI's is the business of the fixture suites.

use std::path::Path;

use crate::support::{counted_search, expect_counts, letters, scratch, write_fasta, ShortHsp};

/// The route to the reference frame loop: the diagnostic chunk scan, a gate of the unit path
/// (`decide` in `src/algorithm/tblastx/x_pair_par.rs`) at every thread count.
const FRAME_LOOP: (&str, &str) = ("LOSAT_TBLASTX_SERIAL_SCAN_CHUNKS", "1");
const THREADS: [usize; 4] = [1, 4, 8, 16];

/// One TBLASTX run of the fixture query against `subject` (`-outfmt 6` on standard output) with
/// `switches` and `LOSAT_X_STATS`. Returns the report and the standard error.
fn tblastx(subject: &Path, threads: usize, switches: &[(&str, &str)]) -> (Vec<u8>, String) {
    counted_search(
        "tblastx",
        &ShortHsp::query(),
        subject,
        &[],
        threads,
        switches,
    )
}

/// The counters `units` and `fallback_gate` of the `[X_STATS] PAIRPAR` line.
fn pair_par(stderr: &str) -> [u64; 2] {
    expect_counts(stderr, "[X_STATS] PAIRPAR ", ["units", "fallback_gate"])
}

/// The five counters of the `[X_STATS] SEEDRELEASE` line: batches, tables_released,
/// unit_tables_released, batches_without_worker_table, worker_tables_released.
fn counters(stderr: &str) -> [u64; 5] {
    expect_counts(
        stderr,
        "[X_STATS] SEEDRELEASE ",
        [
            "batches",
            "tables_released",
            "unit_tables_released",
            "batches_without_worker_table",
            "worker_tables_released",
        ],
    )
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1604-1605
// The search of the fixture pair runs on the
// unit path: one batch, its unit path released when the units of the only subject have run, its
// lookup table (a stub) by the only seed stage, and no worker ever holds a diagonal table. The
// report is NCBI's.
#[test]
fn the_unit_path_releases_the_tables_and_holds_no_worker_table() {
    let expected = ShortHsp::ncbi_report();
    let subject = ShortHsp::subject();
    for threads in THREADS {
        let (report, stderr) = tblastx(&subject, threads, &[]);
        assert_eq!(report, expected, "threads {threads}");
        assert_eq!(
            counters(&stderr),
            [1, 1, 1, 1, 0],
            "threads {threads}:\n{stderr}"
        );
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:110-113
// The gate (`FRAME_LOOP`, at one thread) leaves the search to the reference frame loop, which
// needs the worker's diagonal table (NCBI's `ewp`): the worker has it and drops it when the
// batch's lookup table is released. There is no unit path to release (`units=0`). The report is
// NCBI's.
#[test]
fn the_frame_loop_releases_the_tables_and_its_worker_table() {
    let expected = ShortHsp::ncbi_report();
    let subject = ShortHsp::subject();
    let (report, stderr) = tblastx(&subject, 1, &[FRAME_LOOP]);
    assert_eq!(report, expected);
    assert_eq!(pair_par(&stderr), [0, 1], "{stderr}");
    assert_eq!(counters(&stderr), [1, 1, 0, 0, 1], "{stderr}");
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1429-1432
// Several subject records, one of them shorter than a word of three codons plus two bases (not
// searched: its seed stage ends without a scan), as the last record and between the others.
// With one thread the subjects are searched in order by one worker; with four, by the pool.
// The lookup table and the unit path are each released once per search, by the stage of the
// last record that ends, and every report equals the report of the same layout on the frame
// loop at one thread (see the file header for why this comparison is against LOSAT). The frame-loop
// runs take no unit (`units=0`) at either thread count.
#[test]
fn several_subjects_with_a_short_one_give_one_report_on_every_path() {
    let first = letters(&ShortHsp::subject());
    let second = letters(&ShortHsp::query());
    let third: String = first.chars().rev().collect();
    let short = "ACGTACGTAC";
    let layouts = [
        (
            "short_last",
            vec![
                ("first", first.as_str()),
                ("second", second.as_str()),
                ("third", third.as_str()),
                ("short", short),
            ],
            // The last stage is the short record's, which is dropped: no worker table to drop.
            0,
        ),
        (
            "short_between",
            vec![
                ("first", first.as_str()),
                ("short", short),
                ("second", second.as_str()),
                ("third", third.as_str()),
            ],
            1,
        ),
    ];
    for (stem, records, serial_worker_tables) in &layouts {
        let dir = scratch("losat_seed_release");
        // One line per sequence.
        let subjects = write_fasta(dir.join(format!("{stem}.fna")), records, usize::MAX);
        let (expected, _) = tblastx(&subjects, 1, &[FRAME_LOOP]);
        assert!(!expected.is_empty(), "{stem}: no hits");
        for path in [&[][..], &[FRAME_LOOP][..]] {
            let frame_loop = !path.is_empty();
            for threads in [1, 4] {
                let what = format!("{stem} {path:?} threads {threads}");
                let (report, stderr) = tblastx(&subjects, threads, path);
                assert_eq!(report, expected, "{what}");
                let [units, _] = pair_par(&stderr);
                assert_eq!(units == 0, frame_loop, "{what}:\n{stderr}");
                let [batches, tables_released, unit_tables_released, without_worker_table, worker_tables_released] =
                    counters(&stderr);
                assert_eq!((batches, tables_released), (1, 1), "{what}:\n{stderr}");
                assert_eq!(
                    unit_tables_released,
                    u64::from(!frame_loop),
                    "{what}:\n{stderr}"
                );
                assert_eq!(
                    without_worker_table,
                    u64::from(!frame_loop),
                    "{what}:\n{stderr}"
                );
                if !frame_loop {
                    assert_eq!(worker_tables_released, 0, "{what}:\n{stderr}");
                } else if threads == 1 {
                    assert_eq!(
                        worker_tables_released, *serial_worker_tables,
                        "{what}:\n{stderr}"
                    );
                } else {
                    assert!(worker_tables_released <= 1, "{what}:\n{stderr}");
                }
            }
        }
    }
}
