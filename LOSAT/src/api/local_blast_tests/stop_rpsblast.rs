//! An RPSBLAST or RPSTBLASTN search that its caller stops inside a query batch: in a volume's
//! units, scans, extensions and tracebacks and between two volumes, the call gives `Stopped` and no
//! part of a result, and leaves the `Search` and the thread as they were.
//!
//! NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_def.h:347-354
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:571, 851

use std::path::Path;

use super::several_formats::codon;
use super::stop_support::{
    search, stop_everywhere, stop_in_the_second_batch, stop_while_written, times_from_a_stop_at,
    watched, Case, FORMATS,
};
use super::support::{read_records, temp_path};
use crate::api::session::profile_files_tests::{profile_database, with_other_scoring};
use crate::api::Program;
use crate::lib_child_support;

/// With so high an E-value every query has hits in several profiles, chance ones too.
const MANY_HITS: [&str; 2] = ["-evalue", "1000"];

/// The last `count` of three queries (a protein of a virus, a kinase and a serpin; for rpstblastn
/// one codon for each letter) against the database of profiles `name`.
fn case(program: Program, count: usize, name: &Path) -> Case {
    let tests = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests");
    let mut queries = Vec::new();
    for file in ["fasta/rps/mask.faa", "db_search/delta/q_serpin.faa"] {
        let records = read_records(&tests.join(file));
        queries.extend(records.iter().map(|record| match program {
            Program::Rpstblastn => {
                let letters = record.seq().to_ascii_uppercase();
                let codons: String = letters.into_iter().map(codon).collect();
                codons.into_bytes()
            }
            _ => record.seq().to_vec(),
        }));
    }
    assert_eq!(queries.len(), 3);
    let queries: Vec<&[u8]> = queries[3 - count..].iter().map(Vec::as_slice).collect();
    Case::of_ready_database(program, &queries, name)
}

/// Stops `case` of `program` everywhere with each traceback, at one thread and more.
fn stop_in_each_traceback(program: Program, name: &str, case: &Case) {
    for (statistics, traceback) in [("1", "rps redo"), ("0", "rps traceback")] {
        let options = [&MANY_HITS[..], &["-comp_based_stats", statistics]].concat();
        for threads in [1, 2, 4] {
            let name = format!("{program:?}, {name} {options:?} -num_threads {threads}");
            let search = search(program, &options, threads);
            let took = stop_everywhere(&name, &search, case);
            for path in ["rps units", "rps scan", "rps gapped", traceback] {
                assert!(took.contains(&path), "{name}: no {path}, but {took:?}");
            }
        }
    }
}

fn a_stop_leaves_no_trace(program: Program, test: &'static str) {
    watched(test, || {
        let volume = profile_database("rps_mini");
        for queries in [1, 3] {
            let name = format!("{queries} queries, one volume");
            let case = case(program, queries, &volume.join("rps_mini"));
            stop_in_each_traceback(program, &name, &case);
        }
    });
}

#[test]
fn a_stop_of_rpsblast_leaves_no_trace() {
    a_stop_leaves_no_trace(Program::Rpsblast, "a_stop_of_rpsblast_leaves_no_trace");
}

#[test]
fn a_stop_of_rpstblastn_leaves_no_trace() {
    a_stop_leaves_no_trace(Program::Rpstblastn, "a_stop_of_rpstblastn_leaves_no_trace");
}

fn a_stop_over_several_volumes_leaves_no_trace(program: Program, test: &'static str) {
    watched(test, || {
        let volumes = profile_database("rps_mini3v");
        let case = case(program, 3, &volumes.join("rps_mini3v"));
        stop_in_each_traceback(program, "three volumes", &case);
    });
}

#[test]
fn a_stop_of_rpsblast_over_several_volumes_leaves_no_trace() {
    let test = "a_stop_of_rpsblast_over_several_volumes_leaves_no_trace";
    a_stop_over_several_volumes_leaves_no_trace(Program::Rpsblast, test);
}

#[test]
fn a_stop_of_rpstblastn_over_several_volumes_leaves_no_trace() {
    let test = "a_stop_of_rpstblastn_over_several_volumes_leaves_no_trace";
    a_stop_over_several_volumes_leaves_no_trace(Program::Rpstblastn, test);
}

/// Each loop that looks ends at the unit after the one that the stop meets, at most one more for
/// each other thread, and the volumes after it are not opened.
fn a_stopped_search_leaves_the_rest_of_its_units(program: Program, test: &'static str) {
    watched(test, || {
        let volumes = profile_database("rps_mini3v");
        let case = case(program, 3, &volumes.join("rps_mini3v"));
        for (statistics, path) in [
            ("1", "query statistics"),
            ("1", "rps units"),
            ("1", "rps merge"),
            ("1", "rps gapped"),
        ] {
            // (rpstblastn makes its score blocks as blastx does, with the first volume.)
            if program == Program::Rpstblastn && path == "query statistics" {
                continue;
            }
            let options = [&MANY_HITS[..], &["-comp_based_stats", statistics]].concat();
            for threads in [1, 2] {
                let search = search(program, &options, threads);
                let [[all, stopped], [volumes, opened]] =
                    times_from_a_stop_at(&search, &case, path, [path, "rps volumes"]);
                assert!(
                    all > threads && (1..=threads).contains(&stopped),
                    "{stopped} of {all} {path} at {threads} threads"
                );
                // (The merge's first use is at the second volume; the contexts come before any.)
                let met = match path {
                    "query statistics" => 0,
                    "rps merge" => 2,
                    _ => 1,
                };
                assert!(
                    volumes >= 3 && opened == met,
                    "{opened} of {volumes} volumes after {path} at {threads} threads"
                );
            }
        }
        // One query against one volume: its profiles are one loop's.
        let volume = profile_database("rps_mini");
        let case = self::case(program, 1, &volume.join("rps_mini"));
        for (statistics, path) in [("1", "rps redo"), ("0", "rps traceback")] {
            let options = [&MANY_HITS[..], &["-comp_based_stats", statistics]].concat();
            let search = search(program, &options, 1);
            let [[all, stopped]] = times_from_a_stop_at(&search, &case, path, [path]);
            assert!(all > 1 && stopped == 1, "{stopped} of {all} {path}");
        }
    });
}

#[test]
fn a_stopped_rpsblast_leaves_the_rest_of_its_units() {
    let test = "a_stopped_rpsblast_leaves_the_rest_of_its_units";
    a_stopped_search_leaves_the_rest_of_its_units(Program::Rpsblast, test);
}

#[test]
fn a_stopped_rpstblastn_leaves_the_rest_of_its_units() {
    let test = "a_stopped_rpstblastn_leaves_the_rest_of_its_units";
    a_stopped_search_leaves_the_rest_of_its_units(Program::Rpstblastn, test);
}

/// A volume of another matrix than the one before gets the queries' score blocks anew: a stop there
/// leaves the rest of them, and the search of the volume.
#[test]
fn a_stop_at_a_volume_of_another_matrix_leaves_the_rest_of_its_statistics() {
    let test = "a_stop_at_a_volume_of_another_matrix_leaves_the_rest_of_its_statistics";
    watched(test, || {
        let volumes = profile_database("rps_mini3v");
        let scoring = volumes.join("rps_mini3v.01.aux");
        let text = std::fs::read_to_string(&scoring).unwrap();
        std::fs::write(&scoring, with_other_scoring(&text)).unwrap();
        let mut case = case(Program::Rpsblast, 3, &volumes.join("rps_mini3v"));
        for threads in [1, 2] {
            let search = search(Program::Rpsblast, &MANY_HITS, threads);
            // (One format: beside the others, format 11 takes a search of its own.)
            case.formats = &["6"];
            let path = "rps volume statistics";
            let [statistics, units, opened] =
                times_from_a_stop_at(&search, &case, path, [path, "rps units", "rps volumes"]);
            // (The second volume's and, back at the first matrix, the third one's; 3 queries.)
            assert_eq!(statistics, [6, 1], "{threads} threads");
            assert_eq!(opened, [3, 2], "{threads} threads");
            assert_eq!(units, [9, 3], "{threads} threads");
            case.formats = &FORMATS;
            stop_everywhere("a volume of another matrix", &search, &case);
        }
    });
}

fn a_stopped_batch_gives_no_part_of_its_result(program: Program, test: &'static str) {
    if !lib_child_support::in_child(module_path!(), test, &[("BATCH_SIZE", "1")]) {
        return;
    }
    watched(test, || {
        let volumes = profile_database("rps_mini3v");
        let case = case(program, 3, &volumes.join("rps_mini3v"));
        for threads in [1, 2] {
            let search = search(program, &MANY_HITS, threads);
            stop_in_the_second_batch(&search, &case, threads, 3);
        }
    });
}

#[test]
fn a_stopped_batch_of_rpsblast_gives_no_part_of_its_result() {
    let test = "a_stopped_batch_of_rpsblast_gives_no_part_of_its_result";
    a_stopped_batch_gives_no_part_of_its_result(Program::Rpsblast, test);
}

#[test]
fn a_stopped_batch_of_rpstblastn_gives_no_part_of_its_result() {
    let test = "a_stopped_batch_of_rpstblastn_gives_no_part_of_its_result";
    a_stopped_batch_gives_no_part_of_its_result(Program::Rpstblastn, test);
}

fn a_stopped_report_is_a_prefix_of_the_whole_one(program: Program, test: &'static str) {
    watched(test, || {
        let volume = profile_database("rps_mini");
        let case = case(program, 3, &volume.join("rps_mini"));
        let path = temp_path(&format!("{program:?}_stop.out"));
        for threads in [1, 2] {
            let search = search(program, &MANY_HITS, threads);
            stop_while_written(&search, &case, &["0", "6", "11"], &path);
        }
        let _ = std::fs::remove_file(&path);
    });
}

#[test]
fn a_stopped_report_of_rpsblast_is_a_prefix_of_the_whole_one() {
    let test = "a_stopped_report_of_rpsblast_is_a_prefix_of_the_whole_one";
    a_stopped_report_is_a_prefix_of_the_whole_one(Program::Rpsblast, test);
}

#[test]
fn a_stopped_report_of_rpstblastn_is_a_prefix_of_the_whole_one() {
    let test = "a_stopped_report_of_rpstblastn_is_a_prefix_of_the_whole_one";
    a_stopped_report_is_a_prefix_of_the_whole_one(Program::Rpstblastn, test);
}
