//! The eight Newton lanes (`src/core/composition_adjustment/x_newton_lanes.rs`) on whole blastp and
//! tblastn searches.
//!
//! The lanes have no variable since `LOSAT_X_NEWTONLANES` and `LOSAT_X_NEWTONLANES8` graduated
//! (2026-10-22). On aarch64 batches of five or more problems share eight lanes; on other targets
//! the lanes stay four wide. The `[X_STATS] NEWTONLANES8` line shows that a default run takes
//! eight-lane batches on aarch64 and none elsewhere, so this test means most on the arm64 runners
//! of platform-checks. That the bytes equal NCBI's is the business of the fixture suites.

use crate::support::{counts, fasta, first_records, scratch, tabular_search, TempPath};

const STATS: (&str, &str) = ("LOSAT_X_STATS", "1");

/// One search: the program, the fixture whose first records are the queries, how many of them,
/// and the subject fixture.
type Case = (&'static str, &'static str, usize, &'static str);

/// blastp of five proteins of one nimavirus against the proteome of another, and tblastn of 20
/// proteins of one nimavirus against the genome of another. Both run the composition-based redo
/// (the default `-comp_based_stats 2`) on many matches, so the Newton lanes get batches of five
/// or more problems (on x86-64 with `LOSAT_X_STATS=1`: blastp 451 problems in 30 batches,
/// tblastn 637 in 29).
const CASES: [Case; 2] = [
    ("blastp", "MeenMJNV.faa", 5, "MejoMJNV.faa"),
    ("tblastn", "PemoMJNVA.faa", 20, "MelaMJNV.fasta"),
];

/// A query file of the first records of a fixture.
struct Queries {
    path: std::path::PathBuf,
    _dir: TempPath,
}

impl Queries {
    fn new((program, fixture_name, records, _): Case) -> Self {
        let dir = scratch("losat_newtonlanes8");
        let path = dir.join(format!("{program}.faa"));
        std::fs::write(&path, first_records(&fasta(fixture_name), records)).expect("write FASTA");
        Self { path, _dir: dir }
    }
}

/// One search (`-outfmt 6` on standard output) with the given variables, which must succeed.
/// Returns the report and the standard error.
fn search(
    (program, _, _, subject): Case,
    queries: &Queries,
    threads: u32,
    vars: &[(&str, &str)],
) -> (Vec<u8>, String) {
    tabular_search(program, &queries.path, &fasta(subject), &[], threads, vars)
}

/// The number after `key=` on the one standard-error line that starts with `prefix`, or `None` if
/// there is no such line.
fn counter(stderr: &str, prefix: &str, key: &str) -> Option<u64> {
    counts(stderr, prefix, [key]).map(|[number]| number)
}

// With `LOSAT_X_STATS=1` the lanes report their batches. The default run takes eight-lane
// batches on aarch64 and prints no `NEWTONLANES8` line elsewhere. The report is the same with
// and without the report of the counters.
#[test]
fn the_default_takes_eight_lane_batches_on_aarch64_only() {
    const LANES: &str = "[X_STATS] NEWTONLANES ";
    const LANES8: &str = "[X_STATS] NEWTONLANES8 ";
    for case in CASES {
        let queries = Queries::new(case);
        let (expected, expected_stderr) = search(case, &queries, 1, &[]);
        assert!(!expected.is_empty(), "{case:?}: no hits");
        assert_eq!(expected_stderr, "", "{case:?}");
        let (report, stderr) = search(case, &queries, 1, &[STATS]);
        assert_eq!(report, expected, "{case:?}");
        let batches = counter(&stderr, LANES, "batches")
            .unwrap_or_else(|| panic!("{case:?}: no lanes line:\n{stderr}"));
        assert!(batches > 0, "{case:?}: {stderr}");
        let batches8 = counter(&stderr, LANES8, "batches8");
        if cfg!(target_arch = "aarch64") {
            assert!(batches8.is_some_and(|n| n > 0), "{case:?}: {stderr}");
        } else {
            assert_eq!(batches8, None, "{case:?}: {stderr}");
        }
    }
}
