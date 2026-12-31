//! The large per-split blocks of the TBLASTX unit path mapped by glibc (`LOSAT_X_SEEDUNMAP`,
//! `src/algorithm/tblastx/x_pair_par.rs`, the section above `X_MAPPED_BYTES`) on whole searches.
//!
//! The switch is in the strict set (`src/utils/xswitch.rs`): it is on unless `LOSAT_X_SEEDUNMAP`
//! is `0`. It acts on Linux with glibc only, where transparent huge pages do not round mapped
//! blocks up (THP "madvise" or "never", or disabled for the process), at two or more threads (the
//! search pool; at one thread nothing is retained), on the units of the unit path whose query-group
//! span and subject chunk both have at least 65,536 letters: their split's diagonal table and
//! record vector, and a unit's copy of its records of at least 128 KiB, get a capacity glibc always
//! maps. It changes capacities, never a value. Every test compares the report with the report of
//! the same search with `LOSAT_X_SEEDUNMAP=0` and reads the `[X_STATS] SEEDUNMAP` line, which is
//! printed only while the switch is on: its `active` field says whether the switch acts in that
//! process (it is 0 on a machine whose THP setting is "always"), and the counters say where blocks
//! were given the mapped capacity.
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_extend.c:145-146
//! NCBI allocates one diagonal table per search thread; the switch chooses only the capacity of
//! LOSAT's per-split tables and lists, so the property under test is that the report does not
//! depend on it. That reports equal NCBI's is the business of the fixture comparisons, which run
//! on the default paths. The inputs are pieces of two fixture genomes (MelaMJNV, PemoMJNVA): 210,000
//! bases against 210,000 (contexts and subject frames of about 70,000 letters: the rule holds), and
//! 3,000 bases against 210,000 and the reverse (one side of about 1,000 letters: the arenas keep
//! the blocks).

use crate::support::{expect_counts, GenomePieces};

const SWITCH_OFF: (&str, &str) = ("LOSAT_X_SEEDUNMAP", "0");
const GLIBC: bool = cfg!(all(target_os = "linux", target_env = "gnu"));
/// The bases of a long piece: frames of about 70,000 letters, above the rule's 65,536.
const LONG: usize = 210_000;
/// The bases of a short piece.
const SHORT: usize = 3_000;

/// The files of one test: the first `query_bases` of MelaMJNV and `subject_bases` of PemoMJNVA.
struct Inputs(GenomePieces);

impl Inputs {
    fn new(test: &str, query_bases: usize, subject_bases: usize) -> Self {
        let label = format!("losat-tblastx-seed-unmap-{test}");
        Self(GenomePieces::new(&label, query_bases, subject_bases))
    }

    /// One TBLASTX search (`-outfmt 6`) with `switches` and `LOSAT_X_STATS`; returns the report and
    /// the standard error.
    fn tblastx(&self, threads: usize, switches: &[(&str, &str)]) -> (Vec<u8>, String) {
        let variables = [&[("LOSAT_X_STATS", "1")][..], switches].concat();
        self.0.tblastx(threads, &variables)
    }

    /// The report with the switch off: no SEEDUNMAP line, at least one hit.
    fn report_without_the_switch(&self, threads: usize) -> Vec<u8> {
        let (report, stderr) = self.tblastx(threads, &[SWITCH_OFF]);
        assert!(!report.is_empty(), "threads {threads}: no hits");
        assert_eq!(
            line(&stderr, "[X_STATS] SEEDUNMAP "),
            None,
            "threads {threads}:\n{stderr}"
        );
        report
    }
}

/// Both sides long: the rule holds for every unit.
fn rule_holds(test: &str) -> Inputs {
    Inputs::new(test, LONG, LONG)
}

fn line<'a>(stderr: &'a str, prefix: &str) -> Option<&'a str> {
    stderr.lines().find(|line| line.starts_with(prefix))
}

/// The units the unit path ran (`[X_STATS] PAIRPAR units=`).
fn units(stderr: &str) -> u64 {
    expect_counts(stderr, "[X_STATS] PAIRPAR ", ["units"])[0]
}

/// Whether the switch acts in the process (`active`), and the three counters of
/// `[X_STATS] SEEDUNMAP`: diag, records, copies. `active` is 0 or 1, and 0 off Linux with glibc.
fn unmap(stderr: &str) -> (bool, [u64; 3]) {
    let [active, diag, records, copies] = expect_counts(
        stderr,
        "[X_STATS] SEEDUNMAP ",
        ["active", "diag", "records", "copies"],
    );
    assert!(active <= 1, "{stderr}");
    if !GLIBC {
        assert_eq!(active, 0, "{stderr}");
    }
    (active == 1, [diag, records, copies])
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_extend.c:145-146
// Where the rule holds, with no variable for the switch (it is on by default): the report is that
// of `LOSAT_X_SEEDUNMAP=0` at one and four threads; at one thread (the serial path keeps today's
// capacities) the counters are 0; at four threads, where the switch acts (`active=1`), diagonal
// tables and record vectors got the mapped capacity, and where it does not, none. The units save
// too few records here for a copy of 128 KiB, which the unit tests and the larger searches of the
// entry in diagnostics.md reach.
#[test]
fn where_the_rule_holds_the_blocks_are_mapped_and_the_report_is_the_same() {
    let inputs = rule_holds("holds");

    let expected = inputs.report_without_the_switch(1);
    let (report, stderr) = inputs.tblastx(1, &[]);
    assert_eq!(report, expected, "threads 1");
    assert!(units(&stderr) > 0, "threads 1:\n{stderr}");
    assert_eq!(unmap(&stderr).1, [0, 0, 0], "threads 1:\n{stderr}");

    let threads = 4;
    let expected = inputs.report_without_the_switch(threads);
    let (report, stderr) = inputs.tblastx(threads, &[]);
    assert_eq!(report, expected, "threads 4");
    assert!(units(&stderr) > 0, "threads 4:\n{stderr}");
    let (active, [diag, records, copies]) = unmap(&stderr);
    if active {
        assert!(diag > 0 && records > 0, "threads 4:\n{stderr}");
    } else {
        assert_eq!([diag, records, copies], [0, 0, 0], "threads 4:\n{stderr}");
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_extend.c:145-146
// With `LOSAT_X_SEEDCOMPACT=0` the units keep today's lists: only the diagonal tables are given
// the mapped capacity (where the switch acts), and the report is the same.
#[test]
fn without_the_compact_lists_only_the_tables_are_mapped() {
    let inputs = rule_holds("nocompact");
    let threads = 4;
    let expected = inputs.report_without_the_switch(threads);
    let (report, stderr) = inputs.tblastx(threads, &[("LOSAT_X_SEEDCOMPACT", "0")]);
    assert_eq!(report, expected);
    let (active, [diag, records, copies]) = unmap(&stderr);
    assert_eq!(diag > 0, active, "{stderr}");
    assert_eq!([records, copies], [0, 0], "{stderr}");
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:503-505
// A short query against a long subject (query-group spans of about 1,000 letters, chunks of about
// 70,000) and the reverse, at four threads: the line is printed (the switch is on) with zero
// counters, and the report is that of `LOSAT_X_SEEDUNMAP=0`.
#[test]
fn where_the_rule_does_not_hold_nothing_is_mapped() {
    let threads = 4;
    for (test, query_bases, subject_bases) in [("shortq", SHORT, LONG), ("shorts", LONG, SHORT)] {
        let inputs = Inputs::new(test, query_bases, subject_bases);
        let what = format!("{query_bases} bases against {subject_bases}");
        let expected = inputs.report_without_the_switch(threads);
        let (report, stderr) = inputs.tblastx(threads, &[]);
        assert_eq!(report, expected, "{what}");
        assert!(units(&stderr) > 0, "{what}:\n{stderr}");
        assert_eq!(unmap(&stderr).1, [0, 0, 0], "{what}:\n{stderr}");
    }
}
