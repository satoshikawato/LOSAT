//! Blastp's searches that their caller stops (`stop.rs` has the helpers and tblastx's): a stop at
//! any look of each path of the engine ends the call and leaves the `Search` and the thread as they
//! were.
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1580-1583

use std::io::Write;
use std::path::Path;

use super::stop_support::{step, stop_everywhere, times_from_a_stop_at, watched, Case};
use super::support::{read_records, temp_path};
use crate::api::{run, validate, Error, Program, Search, StopSignal};
use crate::lib_child_support;

/// The first `count` proteins of a file in `LOSAT/tests/fasta`.
fn proteins(name: &str, count: usize) -> Vec<Vec<u8>> {
    let path = Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/fasta")
        .join(name);
    let records = read_records(&path);
    let proteins = records.iter().take(count);
    proteins.map(|record| record.seq().to_vec()).collect()
}

fn case(queries: &[Vec<u8>], subjects: &[Vec<u8>]) -> Case {
    let queries: Vec<&[u8]> = queries.iter().map(Vec::as_slice).collect();
    let subjects: Vec<&[u8]> = subjects.iter().map(Vec::as_slice).collect();
    Case::new(Program::Blastp, &queries, &subjects)
}

fn search(threads: usize, options: &[&str]) -> Search {
    let threads = threads.to_string();
    let argv = [&["-num_threads", &threads][..], options].concat();
    validate(Program::Blastp, &argv).expect("argv")
}

/// Stops `case` everywhere at `threads` and asserts that it takes `paths`.
fn stopped(name: &str, threads: usize, options: &[&str], case: &Case, paths: &[&str]) {
    let name = &format!("{name} {options:?} -num_threads {threads}");
    let took = stop_everywhere(name, &search(threads, options), case);
    for path in paths {
        assert!(took.contains(path), "{name}: {path} of {took:?}");
    }
}

#[test]
fn a_stop_in_a_subject_search_leaves_no_trace() {
    watched("a_stop_in_a_subject_search_leaves_no_trace", || {
        let case = &case(
            &proteins("PemoMJNVA.faa", 4),
            &proteins("PemoMJNVB.faa", 24),
        );
        stopped("subjects", 1, &[], case, &["redo at one thread"]);
        for threads in [2, 4] {
            let paths = ["subject runs", "redo in windows"];
            stopped("subjects", threads, &[], case, &paths);
        }
    });
}

#[test]
fn a_stop_in_a_database_search_leaves_no_trace() {
    watched("a_stop_in_a_database_search_leaves_no_trace", || {
        let folder = temp_path("blastp_stop_db");
        let case = case(
            &proteins("PemoMJNVA.faa", 4),
            &proteins("PemoMJNVB.faa", 24),
        );
        let case = &case.of_database(&folder);
        stopped("-db", 1, &[], case, &["database blocks"]);
        for threads in [2, 4] {
            stopped("-db", threads, &[], case, &["database window"]);
        }
        // The residues that the reports show are read again after the redo, one subject at a time.
        for threads in [1, 2] {
            let path = "shown subjects";
            let [[all, read]] = times_from_a_stop_at(&search(threads, &[]), case, path, [path]);
            assert!(all > 1 && read == 1, "{read} of {all} at {threads} threads");
        }
        let _ = std::fs::remove_dir_all(&folder);
    });
}

/// The tracebacks other than the composition-based redo, and the Smith-Waterman ones.
#[test]
fn a_stop_in_each_traceback_leaves_no_trace() {
    watched("a_stop_in_each_traceback_leaves_no_trace", || {
        let case = &case(
            &proteins("PemoMJNVA.faa", 2),
            &proteins("PemoMJNVB.faa", 12),
        );
        let unadjusted = ["-comp_based_stats", "0"];
        let smith_waterman = ["-comp_based_stats", "0", "-use_sw_tback"];
        for threads in [1, 2] {
            stopped("X-drop", threads, &unadjusted, case, &["traceback"]);
            stopped("adjusted", threads, &["-use_sw_tback"], case, &[]);
        }
        let path = "Smith-Waterman redo at one thread";
        stopped("Smith-Waterman", 1, &smith_waterman, case, &[path]);
        let path = "Smith-Waterman redo in windows";
        stopped("Smith-Waterman", 2, &smith_waterman, case, &[path]);
    });
}

/// `case`'s report `outfmt` in `writer`, of a call with `signal`.
fn report(
    search: &Search,
    case: &Case,
    outfmt: &str,
    signal: &StopSignal,
    writer: &mut (dyn Write + Send),
) -> Result<(), Error> {
    let inputs = case.inputs().stop(signal);
    let result = run(search, inputs, &mut [(outfmt, writer)], &mut Vec::new());
    step();
    result
}

/// Stops `case`, whose queries fill several blocks, at some looks of its report `outfmt`: the
/// report is cut, inside the blocks too, and the run is not handed over to the search of all
/// queries, as a run that LOSAT refuses is.
fn cut_between_blocks(name: &str, search: &Search, case: &Case, outfmt: &str) {
    let written = |signal: &StopSignal| {
        let mut bytes = Vec::new();
        (report(search, case, outfmt, signal, &mut bytes), bytes)
    };
    let counting = StopSignal::at_look(0);
    let (result, whole) = written(&counting);
    assert_eq!(result, Ok(()));
    let took = counting.took();
    assert!(took.contains_key("query blocks"), "{name}: {took:?}");
    assert!(!took.contains_key("handed over"), "{name}: {took:?}");
    let n = counting.looks();
    let mut cut_inside = false;
    for at in [1, n / 4, n / 2, 3 * n / 4, n - 1, n] {
        let signal = StopSignal::at_look(at);
        let (result, cut) = written(&signal);
        let stopped = signal.is_stopped();
        assert_eq!(result.is_err(), stopped, "{name} at look {at}");
        assert!(whole.starts_with(&cut), "{name} at look {at}");
        if stopped {
            assert_eq!(result, Err(Error::Stopped), "{name} at look {at}");
            cut_inside |= !cut.is_empty() && cut.len() < whole.len();
        }
        let took = signal.took();
        assert!(!took.contains_key("handed over"), "{name} at look {at}");
        assert_eq!(written(&StopSignal::new()), (Ok(()), whole.clone()));
    }
    assert!(cut_inside, "{name}: a report cut after a block's part");
}

/// More query letters than a block holds (50,000), in a call of one format: the block search, which
/// writes the report of each block as it ends.
#[test]
fn a_stop_between_query_blocks_cuts_the_report() {
    watched("a_stop_between_query_blocks_cuts_the_report", || {
        let queries = proteins("PemoMJNVA.faa", usize::MAX);
        let case = &case(&queries, &proteins("PemoMJNVB.faa", 8));
        for (task, outfmt) in [("blastp", "0"), ("blastp", "6"), ("blastp-fast", "6")] {
            for threads in [1, 2] {
                let search = &search(threads, &["-task", task]);
                let name = format!("{task} outfmt {outfmt} -num_threads {threads}");
                cut_between_blocks(&name, search, case, outfmt);
            }
        }
    });
}

/// The blocks of a `-db` run, which a block that LOSAT refuses hands over to the search of all
/// queries: a stopped block does not.
#[test]
fn a_stop_between_the_query_blocks_of_a_database_run_hands_nothing_over() {
    let test = "a_stop_between_the_query_blocks_of_a_database_run_hands_nothing_over";
    watched(test, || {
        let folder = temp_path("blastp_stop_db_blocks");
        let queries = proteins("PemoMJNVA.faa", usize::MAX);
        let case = &case(&queries, &proteins("PemoMJNVB.faa", 8)).of_database(&folder);
        for outfmt in ["0", "6"] {
            for threads in [1, 2] {
                let name = format!("-db outfmt {outfmt} -num_threads {threads}");
                cut_between_blocks(&name, &search(threads, &[]), case, outfmt);
            }
        }
        let _ = std::fs::remove_dir_all(&folder);
    });
}

/// A report's writer that asks its search to stop inside its write `at` (from 1 on; 0: never),
/// with the report's length after each write and the thread that made it.
struct StopInWrite<'a> {
    signal: &'a StopSignal,
    at: usize,
    report: Vec<u8>,
    writes: Vec<(usize, std::thread::ThreadId)>,
}

impl Write for StopInWrite<'_> {
    fn write(&mut self, buf: &[u8]) -> std::io::Result<usize> {
        self.report.extend_from_slice(buf);
        self.writes
            .push((self.report.len(), std::thread::current().id()));
        if self.writes.len() == self.at {
            self.signal.stop();
        }
        Ok(buf.len())
    }

    fn flush(&mut self) -> std::io::Result<()> {
        Ok(())
    }
}

/// A block's reports are written on another thread of the pool while the next block is searched
/// (`x_block_overlap`): a stop inside such a write lets no further one through, and ends the search
/// beside it.
#[test]
fn a_stop_in_a_report_beside_the_next_block_ends_both() {
    watched("a_stop_in_a_report_beside_the_next_block_ends_both", || {
        let mut queries = proteins("PemoMJNVA.faa", usize::MAX);
        queries.extend(proteins("PemoMJNVB.faa", usize::MAX));
        let case = &case(&queries, &proteins("PemoMJNVB.faa", 8));
        for outfmt in ["0", "6"] {
            for threads in [2, 4] {
                let search = &search(threads, &[]);
                let written = |at: usize| {
                    let signal = StopSignal::new();
                    let mut writer = StopInWrite {
                        signal: &signal,
                        at,
                        report: Vec::new(),
                        writes: Vec::new(),
                    };
                    let result = report(search, case, outfmt, &signal, &mut writer);
                    (result, writer.report, writer.writes)
                };
                let name = format!("outfmt {outfmt} -num_threads {threads}");
                let (result, whole, writes) = written(0);
                assert_eq!(result, Ok(()));
                // The last block's reports come after the block loop, on the loop's thread.
                let (_, of_loop) = writes.last().expect("a report");
                let beside: Vec<usize> = (1..=writes.len())
                    .filter(|&at| writes[at - 1].1 != *of_loop)
                    .collect();
                assert!(beside.len() > 1, "{name}: {} writes beside", beside.len());
                for at in [
                    beside[0],
                    beside[beside.len() / 2],
                    beside[beside.len() - 1],
                ] {
                    let (result, cut, writes) = written(at);
                    assert_eq!(result, Err(Error::Stopped), "{name} at write {at}");
                    assert_eq!(writes.len(), at, "{name}: a write after the stop");
                    assert!(whole.starts_with(&cut), "{name} at write {at}");
                    let (result, again, _) = written(0);
                    assert_eq!((result, again == whole), (Ok(()), true), "{name}");
                }
            }
        }
    });
}

/// The paths that the engine's switches keep as the reference: they are read once for a process.
#[test]
fn a_stop_in_the_reference_paths_leaves_no_trace() {
    let test = "a_stop_in_the_reference_paths_leaves_no_trace";
    let off = [
        ("LOSAT_X_BPREDOPAR", "0"),
        ("LOSAT_X_BPSUBJRUN", "0"),
        ("LOSAT_X_BPDBKEEP", "0"),
        ("LOSAT_X_BPDBCUT", "0"),
    ];
    if !lib_child_support::in_child(module_path!(), test, &off) {
        return;
    }
    watched("a_stop_in_the_reference_paths_leaves_no_trace", || {
        let folder = temp_path("blastp_stop_reference");
        let subjects = proteins("PemoMJNVB.faa", 24);
        let one = &case(&proteins("PemoMJNVA.faa", 1), &subjects);
        let several = case(&proteins("PemoMJNVA.faa", 4), &subjects);
        stopped("one query", 2, &[], one, &["redo by match"]);
        stopped("several queries", 2, &[], &several, &["redo by query"]);
        let database = &several.of_database(&folder);
        for threads in [1, 2] {
            stopped("-db", threads, &[], database, &[]);
        }
        let _ = std::fs::remove_dir_all(&folder);
    });
}
