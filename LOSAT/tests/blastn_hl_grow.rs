//! The hit lists' arrays grown as lists come (`LOSAT_X_BNHLGROW`, `src/algorithm/blastn/hsp.rs`
//! `HitList::x_room_for_one`) on whole searches.
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:3219-3240
//! The switch is in the strict set (`src/utils/xswitch.rs`): it is on unless its variable is
//! `0`. It changes only how much room a hit list's array holds (the lib test
//! `hit_list_array_grows_as_lists_come_within_ncbi_array_size`), never which lists it keeps, so
//! the property under test is that the report does not depend on it: the default run and
//! `LOSAT_X_BNHLGROW=0` give the same bytes and print nothing on standard error, with subjects
//! read from FASTA (`-subject`) and from a database (`-db`), at 1 and 4 threads, with lists that
//! pass NCBI's first array size (100 subjects) and with lists cut by `-max_target_seqs 50`
//! (the heap of a full hit list). That those bytes equal NCBI's is the business of the fixture
//! suites.
//!
//! The queries are 300 reads of 18 to 30 letters every 27 letters of the first 8,100 letters of
//! LC738874, every third one with its middle letter changed; the subjects 150 windows of 4,000
//! letters every 30 letters of the same genome, so a read lies in up to 134 subjects.

use std::path::Path;

use crate::support::nucl::ReadsAndWindows;
use crate::support::{losat, LosatCommand};

const SWITCH_OFF: (&str, &str) = ("LOSAT_X_BNHLGROW", "0");

/// One blastn-short search (`-outfmt 6` on standard output) with the given variables. Returns the
/// report and the standard error.
fn search(
    query: &Path,
    target: &[&str],
    extra: &[&str],
    threads: u32,
    switches: &[(&str, &str)],
) -> (Vec<u8>, String) {
    let run = losat()
        .arg("blastn")
        .query(query)
        .args(target)
        .args(["-task", "blastn-short", "-outfmt", "6"])
        .args(extra)
        .threads(threads)
        .vars(switches)
        .ok();
    (run.stdout, run.stderr)
}

/// The largest number of subjects one query has rows for.
fn most_subjects(report: &[u8]) -> usize {
    let mut per_query = std::collections::HashMap::<&str, std::collections::HashSet<&str>>::new();
    for line in std::str::from_utf8(report).unwrap().lines() {
        let mut fields = line.split('\t');
        let (query, subject) = (fields.next().unwrap(), fields.next().unwrap());
        per_query.entry(query).or_default().insert(subject);
    }
    per_query.values().map(|s| s.len()).max().unwrap_or(0)
}

// The default search grows the hit lists' arrays as lists come; `LOSAT_X_BNHLGROW=0` reserves
// them to NCBI's array size. The reports are equal, and no run prints a line on standard error.
#[test]
fn the_report_does_not_depend_on_how_the_hit_lists_grow() {
    let inputs = ReadsAndWindows::new("losat-hlgrow-report", 18, 150);
    let set = inputs.windows.to_str().unwrap();
    let db = inputs.db.to_str().unwrap();
    for target in [["-subject", set], ["-db", db]] {
        for extra in [&[][..], &["-max_target_seqs", "50"][..]] {
            for threads in [1, 4] {
                let what = format!("{target:?} {extra:?} threads {threads}");
                let (default, default_stderr) = search(&inputs.reads, &target, extra, threads, &[]);
                assert_eq!(default_stderr, "", "{what}");
                let most = most_subjects(&default);
                if extra.is_empty() {
                    assert!(most > 100, "{what}: at most {most} subjects per query");
                } else {
                    assert_eq!(most, 50, "{what}");
                }
                let (old, old_stderr) =
                    search(&inputs.reads, &target, extra, threads, &[SWITCH_OFF]);
                assert_eq!(old_stderr, "", "{what} =0");
                assert!(old == default, "{what}: the reports differ");
            }
        }
    }
}
