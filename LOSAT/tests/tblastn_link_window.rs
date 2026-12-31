//! tblastn's linking candidates chosen by subject position (`src/algorithm/tblastn/stage_d_linking/x_link_window.rs`;
//! the former switch `LOSAT_X_TBNLINKWIN` graduated on 2026-10-26) on whole searches.
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/link_hsps.c:1713-1723
//! The search tests the candidates of NCBI's window less those that cannot be admissible, in
//! NCBI's order (the unit test `x_chosen_candidates_give_the_links_of_the_whole_window` compares
//! the links with NCBI's whole window), so its report is that of NCBI's loop (the frozen NCBI
//! hashes of the fast regressions check that). These tests compare the reports at one and four
//! threads, and with `LOSAT_X_TBNLINKSETS` (the sets of two or more come from the subject lookup)
//! on and off at one and two threads, and read the
//! `[X_STATS] TBNLINKWIN heads= window= chosen= sets=` line (`LOSAT_X_STATS=1`, printed when a
//! list was linked).
//!
//! The queries are the first protein of `tests/fasta/PemoMJNVA.faa` and all 115 of them; the
//! subject is `tests/fasta/MelaMJNV.fasta`.

use std::path::Path;

use crate::support::{fasta, first_records, losat, scratch, LosatCommand};

/// One TBLASTN run against `MelaMJNV.fasta` (`-outfmt 6` on standard output) with `variables` and
/// `LOSAT_X_STATS`. Returns the report and the standard error.
fn tblastn(query: &Path, threads: usize, variables: &[(&str, &str)]) -> (Vec<u8>, String) {
    let run = losat()
        .arg("tblastn")
        .query(query)
        .subject(fasta("MelaMJNV.fasta"))
        .args(["-outfmt", "6"])
        .threads(threads)
        .env("LOSAT_X_STATS", "1")
        .vars(variables)
        .ok();
    (run.stdout, run.stderr)
}

/// The fields of the one `[X_STATS] TBNLINKWIN` line; `None` without the line.
fn stats(stderr: &str) -> Option<[u64; 4]> {
    let lines: Vec<_> = stderr
        .lines()
        .filter(|line| line.starts_with("[X_STATS] TBNLINKWIN "))
        .collect();
    assert!(lines.len() <= 1, "one line per process:\n{stderr}");
    let line = lines.first()?;
    Some(["heads", "window", "chosen", "sets"].map(|field| {
        line.split_whitespace()
            .find_map(|word| word.strip_prefix(field)?.strip_prefix('='))
            .unwrap_or_else(|| panic!("no {field} in {line}"))
            .parse()
            .expect("a number")
    }))
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/link_hsps.c:1713-1723 (above). The report does not
// depend on the threads; the line is there, and fewer candidates were tested than the windows held.
#[test]
fn the_report_is_the_same_at_every_thread_count_and_the_lookup_ran() {
    // The first protein of `PemoMJNVA.faa` and the whole file.
    let dir = scratch("tblastn_link_window");
    let all = fasta("PemoMJNVA.faa");
    let one = dir.join("one.faa");
    std::fs::write(&one, first_records(&all, 1)).expect("query file");
    for query in &[one, all] {
        let (expected, stderr) = tblastn(query, 1, &[]);
        assert!(
            !expected.is_empty(),
            "{query:?}: the search must report hits"
        );
        let [heads, window, chosen, _] = stats(&stderr).expect("a line");
        assert!(heads > 0 && chosen <= window, "{query:?}");
        let (report, _) = tblastn(query, 4, &[]);
        assert!(report == expected, "{query:?}: four threads");
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/link_hsps.c:1713-1723 (above). With the switch on, the
// sets of two or more come from the subject lookup (the whole file of queries forms sets that the
// lookup meets); with `=0` every set in the window is a candidate, as before. The reports are the
// same at one and two threads.
#[test]
fn the_sets_from_the_lookup_give_the_report_of_every_set() {
    let query = &fasta("PemoMJNVA.faa");
    for threads in [1, 2] {
        let (expected, stderr) = tblastn(query, threads, &[("LOSAT_X_TBNLINKSETS", "0")]);
        assert!(!expected.is_empty(), "the search must report hits");
        let [_, _, chosen_off, sets_off] = stats(&stderr).expect("a line");
        assert_eq!(sets_off, 0, "{threads} threads, =0: no set from the lookup");
        let (report, stderr) = tblastn(query, threads, &[]);
        assert!(report == expected, "{threads} threads: the switch on");
        let [_, _, chosen, sets] = stats(&stderr).expect("a line");
        assert!(
            sets > 0 && chosen <= chosen_off,
            "{threads} threads: the lookup must bring sets in ({sets}), no more candidates \
             ({chosen} vs {chosen_off})"
        );
    }
}
