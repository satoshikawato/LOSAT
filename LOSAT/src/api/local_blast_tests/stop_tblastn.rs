//! A TBLASTN search that its caller stops inside a query batch: on each of the engine's paths the
//! call gives `Stopped` and no part of a result, and leaves the `Search` and the thread as they
//! were.
//!
//! NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_def.h:347-354

use super::stop_support::{
    part, stop_everywhere, stop_in_the_second_batch, stop_while_written, watched, Case,
};
use super::support::{fixture_letters, fixture_sequence, temp_path};
use crate::api::Program;

/// Letters of a query that fills a batch of its own (20,000 letters).
const BATCH: usize = 20_100;

/// The proteins of a virus, one after another, and its genome, on which they lie in this order.
fn proteins_and_genome() -> (Vec<u8>, Vec<u8>) {
    (
        fixture_letters("tests/fasta/PemoMJNVA.faa"),
        fixture_sequence("PemoMJNVA.fasta"),
    )
}

/// Three queries and one subject: the threads share the subject's units.
fn one_subject() -> Case {
    let (proteins, genome) = proteins_and_genome();
    let queries = [0, 1_500, 3_000].map(|start| part(&proteins, start, 1_500));
    Case::new(Program::Tblastn, &queries, &[part(&genome, 0, 20_000)])
}

/// Two queries and six subjects.
fn subjects() -> Case {
    let (proteins, genome) = proteins_and_genome();
    let queries = [0, 1_500].map(|start| part(&proteins, start, 1_500));
    let subjects = [0, 1, 2, 3, 0, 1].map(|at| part(&genome, at * 4_000, 4_000));
    Case::new(Program::Tblastn, &queries, &subjects)
}

/// `count` batches of one query each, and two subjects that all of them hit.
fn batches(count: usize) -> Case {
    let (proteins, genome) = proteins_and_genome();
    let queries: Vec<&[u8]> = (0..count)
        .map(|index| part(&proteins, index * 200, BATCH))
        .collect();
    let subjects = [0, 1].map(|at| part(&genome, 6_000 + at * 4_000, 4_000));
    Case::new(Program::Tblastn, &queries, &subjects)
}

/// Stops `case` with `options` on `threads` threads, and asserts that it took each of `paths`.
fn stop_on(paths: &[&str], case: &Case, options: &[&str], threads: usize) {
    let name = format!("{paths:?} {options:?} -num_threads {threads}");
    let search = super::stop_support::search(Program::Tblastn, options, threads);
    let took = stop_everywhere(&name, &search, case);
    for path in paths {
        assert!(took.contains(path), "{name}: {took:?}");
    }
}

#[test]
fn a_stop_of_tblastn_on_one_thread_leaves_no_trace() {
    watched("a_stop_of_tblastn_on_one_thread_leaves_no_trace", || {
        for case in [one_subject(), subjects()] {
            stop_on(&["redo on one thread"], &case, &[], 1);
        }
    });
}

#[cfg(feature = "parallel")]
#[test]
fn a_stop_of_tblastn_in_a_subjects_units_leaves_no_trace() {
    watched(
        "a_stop_of_tblastn_in_a_subjects_units_leaves_no_trace",
        || {
            let paths = [
                "units on the pool",
                "linking on the pool",
                "redo on the pool",
            ];
            for threads in [2, 4] {
                stop_on(&paths, &one_subject(), &[], threads);
            }
        },
    );
}

#[cfg(feature = "parallel")]
#[test]
fn a_stop_of_tblastn_in_the_subject_flow_leaves_no_trace() {
    watched(
        "a_stop_of_tblastn_in_the_subject_flow_leaves_no_trace",
        || {
            for threads in [2, 4] {
                stop_on(&["subject flow"], &subjects(), &[], threads);
            }
        },
    );
}

/// The searches without composition statistics, and the redo with Smith-Waterman.
#[test]
fn a_stop_of_tblastn_in_each_traceback_leaves_no_trace() {
    watched(
        "a_stop_of_tblastn_in_each_traceback_leaves_no_trace",
        || {
            let case = subjects();
            let smith_waterman = ["-comp_based_stats", "2", "-use_sw_tback"];
            let ordinary = ["-comp_based_stats", "0"];
            let ungapped = ["-comp_based_stats", "0", "-ungapped"];
            stop_on(&["redo on one thread"], &case, &smith_waterman, 1);
            stop_on(&["traceback on one thread"], &case, &ordinary, 1);
            stop_on(&[], &case, &ungapped, 1);
            #[cfg(feature = "parallel")]
            {
                stop_on(&["redo on the pool"], &case, &smith_waterman, 2);
                stop_on(&["traceback on the pool"], &case, &ordinary, 2);
                stop_on(&["subject flow"], &case, &ungapped, 2);
            }
        },
    );
}

#[cfg(feature = "parallel")]
#[test]
fn a_stop_of_tblastn_in_batches_at_once_leaves_no_trace() {
    watched(
        "a_stop_of_tblastn_in_batches_at_once_leaves_no_trace",
        || {
            stop_on(&["batches side by side"], &batches(4), &[], 2);
            stop_on(&["batches on own pools"], &batches(3), &[], 4);
        },
    );
}

#[test]
fn a_stop_of_tblastn_in_a_database_leaves_no_trace() {
    watched("a_stop_of_tblastn_in_a_database_leaves_no_trace", || {
        let folder = temp_path("tblastn_stop_db");
        let case = subjects().of_database(&folder);
        for threads in [1, 2, 4] {
            stop_on(&[], &case, &[], threads);
        }
        let _ = std::fs::remove_dir_all(&folder);
    });
}

#[test]
fn a_stopped_batch_of_tblastn_gives_no_part_of_its_result() {
    watched(
        "a_stopped_batch_of_tblastn_gives_no_part_of_its_result",
        || {
            for threads in [1, 2] {
                let search = super::stop_support::search(Program::Tblastn, &[], threads);
                stop_in_the_second_batch(&search, &batches(3), threads, 3);
            }
        },
    );
}

#[test]
fn a_stopped_report_of_tblastn_is_a_prefix_of_the_whole_one() {
    watched(
        "a_stopped_report_of_tblastn_is_a_prefix_of_the_whole_one",
        || {
            let path = temp_path("tblastn_stop.out");
            for threads in [1, 2] {
                let search = super::stop_support::search(Program::Tblastn, &[], threads);
                stop_while_written(&search, &subjects(), &["0", "6"], &path);
            }
            let _ = std::fs::remove_file(&path);
        },
    );
}
