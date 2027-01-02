//! tblastn's linking candidates chosen by subject position (`src/algorithm/tblastn/stage_d_linking/x_link_window.rs`;
//! the former switch `LOSAT_X_TBNLINKWIN` graduated on 2026-10-26) on whole searches.
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/link_hsps.c:1713-1723
//! The search tests the candidates of NCBI's window less those that cannot be admissible, in
//! NCBI's order (the unit test `x_chosen_candidates_give_the_links_of_the_whole_window` compares
//! the links with NCBI's whole window), so its report is that of NCBI's loop (the frozen NCBI
//! hashes of the fast regressions check that). The test compares the reports at one, two and four
//! threads and reads the `[X_STATS] TBNLINKWIN heads= window= chosen= sets=` line
//! (`LOSAT_X_STATS=1`, printed when a list was linked).
//!
//! The queries are the first protein of `tests/fasta/PemoMJNVA.faa` and all 115 of them; the
//! subject is `tests/fasta/MelaMJNV.fasta`.

use std::path::Path;

use crate::support::{counted_search, counts, fasta, FirstAndAll};

/// One TBLASTN run against `MelaMJNV.fasta` (`-outfmt 6` on standard output) with `LOSAT_X_STATS`.
/// Returns the report and the standard error.
fn tblastn(query: &Path, threads: usize) -> (Vec<u8>, String) {
    counted_search(
        "tblastn",
        query,
        &fasta("MelaMJNV.fasta"),
        &[],
        threads,
        &[],
    )
}

/// The fields of the one `[X_STATS] TBNLINKWIN` line; `None` without the line.
fn stats(stderr: &str) -> Option<[u64; 4]> {
    let names = ["heads", "window", "chosen", "sets"];
    counts(stderr, "[X_STATS] TBNLINKWIN ", names)
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/link_hsps.c:1713-1723 (above). The report does not
// depend on the threads; the line is there. With the whole file of queries fewer candidates were tested than the windows
// held, and there are sets of two or more that the lookup meets.
#[test]
fn the_report_is_the_same_at_every_thread_count_and_the_lookup_ran() {
    // The first protein of `PemoMJNVA.faa` and the whole file.
    let queries = FirstAndAll::new("tblastn_link_window", fasta("PemoMJNVA.faa"), 1);
    for (query, many) in queries.files.iter().zip([false, true]) {
        let (expected, stderr) = tblastn(query, 1);
        assert!(
            !expected.is_empty(),
            "{query:?}: the search must report hits"
        );
        let [heads, window, chosen, sets] = stats(&stderr).expect("a line");
        assert!(heads > 0 && chosen <= window, "{query:?}");
        if many {
            assert!(chosen < window, "{query:?}: {chosen} of {window} tested");
            assert!(sets > 0, "{query:?}: the lookup must bring sets in");
        }
        for threads in [2, 4] {
            let (report, _) = tblastn(query, threads);
            assert!(report == expected, "{query:?}: {threads} threads");
        }
    }
}
