//! The run-based one-thread fill of the megablast table (`LOSAT_X_MBFILL`,
//! `src/algorithm/blastn/x_mb_fill.rs`) on whole searches.
//!
//! The switch is in the strict set (`src/utils/xswitch.rs`): it is on unless its variable is
//! `0`. It chooses between two LOSAT code
//! paths that build the same table, so the property under test is that the report does not
//! depend on it: the default run and `LOSAT_X_MBFILL=0` give the same bytes and print nothing on
//! standard error, and the default run takes the run-based fill (`LOSAT_X_REACH`). Two searches build the
//! table on one thread: megablast (the contiguous megablast table) and blastn (word size 11 on a
//! query of 4,000 letters, fewer than 12,000 on both strands: the small table's two-stage form,
//! with its cells in the order of indexing) of a query cut from LC738874 with runs of N, against
//! LC738868; at four threads the pool builds the table and the report is the same. That those
//! bytes equal NCBI's is the business of the fixture suites.

use std::path::{Path, PathBuf};

use crate::support::{fasta, letters, losat, scratch, LosatCommand, Reach};

const SWITCH_OFF: (&str, &str) = ("LOSAT_X_MBFILL", "0");

/// The two queries: the first 60,000 letters of LC738874 with runs of 1 to 7 N every 7,000
/// letters (words stop at them), for megablast; its first 4,000 letters, for blastn.
fn queries(dir: &Path) -> [(&'static str, PathBuf); 2] {
    let genome = letters(&fasta("LC738874.fasta"));
    let mut long: Vec<u8> = genome.as_bytes()[..60_000].to_vec();
    for (k, start) in (3_000..60_000).step_by(7_000).enumerate() {
        for letter in &mut long[start..start + 1 + k % 7] {
            *letter = b'N';
        }
    }
    let long = String::from_utf8(long).unwrap();
    let mb = dir.join("q60000n.fna");
    std::fs::write(&mb, format!(">q60000n\n{long}\n")).expect("write the query");
    let bn = dir.join("q4000n.fna");
    std::fs::write(&bn, format!(">q4000n\n{}\n", &long[..4_000])).expect("write the query");
    [("megablast", mb), ("blastn", bn)]
}

/// One search of `query` against LC738868 (`-outfmt 6` on standard output) with the given
/// variables. Returns the report and the standard error.
fn search(task: &str, query: &Path, threads: u32, switches: &[(&str, &str)]) -> (Vec<u8>, String) {
    // LOSAT_X_BNCSRPACK lays out every contiguous table of 4^8 to 4^11 cells as CSR, with no
    // chains to fill: `-task blastn`'s tables keep the chains these tests are about with it off.
    let run = losat()
        .env("LOSAT_X_BNCSRPACK", "0")
        .arg("blastn")
        .query(query)
        .subject(fasta("LC738868.fasta"))
        .args(["-task", task])
        .args(["-outfmt", "6"])
        .threads(threads)
        .vars(switches)
        .ok();
    (run.stdout, run.stderr)
}

// The default one-thread search runs the run-based fill; `LOSAT_X_MBFILL=0`
// runs the queued loop, and at four threads the pool fills the table. The
// reports are equal, no run prints a line on standard error, and the default one-thread run takes
// the run-based fill.
#[test]
fn the_report_does_not_depend_on_the_run_based_fill() {
    let dir = scratch("losat-mbfill-report");
    for (task, query) in queries(&dir) {
        let reach = Reach::new("mbfill");
        let (default, default_stderr) = search(task, &query, 1, &[reach.var()]);
        assert!(!default.is_empty(), "{task}: no hits");
        assert_eq!(default_stderr, "", "{task}");
        assert!(
            reach.sides("LOSAT_X_MBFILL").0,
            "{task}: the run-based fill did not take the table"
        );
        let (report, stderr) = search(task, &query, 1, &[SWITCH_OFF]);
        assert_eq!(report, default, "{task} {SWITCH_OFF:?}");
        assert_eq!(stderr, "", "{task} {SWITCH_OFF:?}");
        let (report, stderr) = search(task, &query, 4, &[]);
        assert_eq!(report, default, "{task} threads 4");
        assert_eq!(stderr, "", "{task} threads 4");
    }
}
