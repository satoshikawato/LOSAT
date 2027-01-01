//! A subject's HSPs put in lists for its queries alone (`LOSAT_X_BNHITGROUP`,
//! `src/algorithm/blastn/blast_engine/run.rs`: the collector's `PrelimHitCollector::x_add_grouped`
//! and the final hit lists' `x_update_grouped`) on whole searches.
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/hspfilter_collector.c:105-153
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_traceback.c:1632-1708
//! The switch is in the strict set (`src/utils/xswitch.rs`): it is on unless its variable is `0`.
//! It changes how the lists of one subject are made, not what they hold (the lib tests
//! `grouped_hit_lists_equal_the_lists_per_query` and
//! `hit_lists_of_a_subject_s_queries_equal_the_lists_per_query`), so the property under test is
//! that the report does not depend on it: the default run and `LOSAT_X_BNHITGROUP=0` give the same
//! bytes and print nothing on standard error, with subjects read from FASTA (`-subject`) and from a
//! database (`-db`), at 1 and 4 threads, for blastn-short and megablast, with several queries per
//! subject.
//! That those bytes equal NCBI's is the business of the fixture suites.
//!
//! The queries are 300 reads of 40 to 52 letters every 27 letters of the first 8,100 letters of
//! LC738874, every third one with its middle letter changed; the subjects 50 windows of 4,000
//! letters every 30 letters of the same genome. The searches take `-evalue 10`: blastn-short's
//! default of 1000 gave 1.44 million rows a search with 150 windows (12 to 18 CPU s each, 570 to
//! 829 s for the test in CI); at 10 a subject still has rows for up to 230 queries, 7 rows per
//! query and subject on average, more than one for 6,240 of the 11,232 pairs (80,000 rows, about
//! 1 CPU s a search), and megablast's default is 10.

use std::path::Path;

use crate::support::nucl::ReadsAndWindows;
use crate::support::{losat, LosatCommand};

const SWITCH_OFF: (&str, &str) = ("LOSAT_X_BNHITGROUP", "0");

/// One search (`-outfmt 6` on standard output) with the given variables. Returns the report and the
/// standard error.
fn search(
    query: &Path,
    target: &[&str],
    task: &str,
    threads: u32,
    switches: &[(&str, &str)],
) -> (Vec<u8>, String) {
    let run = losat()
        .arg("blastn")
        .query(query)
        .args(target)
        .args(["-task", task, "-evalue", "10", "-outfmt", "6"])
        .threads(threads)
        .vars(switches)
        .ok();
    (run.stdout, run.stderr)
}

/// The largest number of queries one subject has rows for.
fn most_queries(report: &[u8]) -> usize {
    let mut per_subject = std::collections::HashMap::<&str, std::collections::HashSet<&str>>::new();
    for line in std::str::from_utf8(report).unwrap().lines() {
        let mut fields = line.split('\t');
        let (query, subject) = (fields.next().unwrap(), fields.next().unwrap());
        per_subject.entry(subject).or_default().insert(query);
    }
    per_subject.values().map(|q| q.len()).max().unwrap_or(0)
}

// The default search visits only the queries of a subject's HSPs; `LOSAT_X_BNHITGROUP=0` makes a
// list per query of the batch and visits them all. The reports are equal, and no run prints a line on standard error.
#[test]
fn the_report_does_not_depend_on_how_a_subjects_hsps_are_grouped() {
    let inputs = ReadsAndWindows::new("losat-hitgroup-report", 40, 50);
    let set = inputs.windows.to_str().unwrap();
    let db = inputs.db.to_str().unwrap();
    for target in [["-subject", set], ["-db", db]] {
        for task in ["blastn-short", "megablast"] {
            for threads in [1, 4] {
                let what = format!("{target:?} {task} threads {threads}");
                let (default, default_stderr) = search(&inputs.reads, &target, task, threads, &[]);
                assert_eq!(default_stderr, "", "{what}");
                let most = most_queries(&default);
                assert!(most > 10, "{what}: at most {most} queries per subject");
                let (old, old_stderr) =
                    search(&inputs.reads, &target, task, threads, &[SWITCH_OFF]);
                assert_eq!(old_stderr, "", "{what} =0");
                assert!(old == default, "{what}: the reports differ");
            }
        }
    }
}
