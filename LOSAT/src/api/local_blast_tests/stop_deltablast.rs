//! deltablast's searches that their caller stops (`stop.rs` has the helpers and the programs'
//! common cases): the domain search, the PSSM of each query's domains, round 1 and the PSSM's
//! round, the domain sections, and the results of a subject set. The later rounds are psiblast's
//! (`stop_psiblast.rs`), and the units of a domain search rpsblast's (`stop_rpsblast.rs`).
//!
//! NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_def.h:347-354
//! NCBI reference (598d8ae6): c++/src/algo/blast/api/deltablast.cpp:83-172

use std::collections::BTreeMap;
use std::path::{Path, PathBuf};

use super::stop_support::{
    search, step, stop_everywhere, stop_in_the_second_batch, stop_while_written,
    times_from_a_stop_at, watched, Case,
};
use super::support::{read_records, temp_path};
use crate::api::{run_collect, Error, Program, Search, StopSignal};
use crate::lib_child_support;

/// The file `name` of deltablast's fixtures.
fn file(name: &str) -> PathBuf {
    let folder = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/db_search/delta");
    folder.join(name)
}

fn letters(name: &str) -> Vec<Vec<u8>> {
    let records = read_records(&file(name));
    records.iter().map(|record| record.seq().to_vec()).collect()
}

fn slices(sequences: &[Vec<u8>]) -> Vec<&[u8]> {
    sequences.iter().map(Vec::as_slice).collect()
}

/// The queries of `queries` against twelve proteins, of which the middle eight are not found: the
/// next round's PSSM of a subject set is made of the first one's result.
fn case(queries: &str) -> Case {
    let queries = letters(queries);
    let mut subjects = letters("subj_mix.faa");
    subjects.extend(vec![b"MKWVTFISLLFLFSSAYS".repeat(3); 8]);
    subjects.extend(letters("subj_nohit.faa"));
    Case::new(Program::Deltablast, &slices(&queries), &slices(&subjects))
}

/// A search with the fixtures' domain database.
fn delta(options: &[&str], threads: usize) -> Search {
    let domains = file("deltatest").display().to_string();
    let options = [&["-rpsdb", &domains], options].concat();
    search(Program::Deltablast, &options, threads)
}

/// The searches of the tests: one round, whose batch holds every query, and two, each with and
/// without the domain sections.
const SEARCHES: [&[&str]; 4] = [
    &["-num_iterations", "1"],
    &["-num_iterations", "1", "-show_domain_hits"],
    &["-num_iterations", "2"],
    &["-num_iterations", "2", "-show_domain_hits"],
];

fn stop_in_every_search(name: &str, case: &Case, searches: &[&[&str]]) {
    for &options in searches {
        for threads in [1, 3] {
            let name = format!("{name} {options:?} -num_threads {threads}");
            let took = stop_everywhere(&name, &delta(options, threads), case);
            let mut paths = vec!["rps units", "rps redo", "domain PSSM", "round 1 results"];
            if options.contains(&"-show_domain_hits") {
                paths.push("domain sections");
            }
            if options.contains(&"2") {
                paths.push("later round");
            }
            for path in paths {
                assert!(took.contains(&path), "{name}: no {path}, but {took:?}");
            }
        }
    }
}

#[test]
fn a_stop_of_a_database_search_leaves_no_trace() {
    watched("a_stop_of_a_database_search_leaves_no_trace", || {
        let folder = temp_path("deltablast_stop_db");
        let case = case("q_two.faa").of_database(&folder);
        stop_in_every_search("-db", &case, &SEARCHES);
        let _ = std::fs::remove_dir_all(&folder);
    });
}

#[test]
fn a_stop_of_a_subject_search_leaves_no_trace() {
    watched("a_stop_of_a_subject_search_leaves_no_trace", || {
        // (NCBI's arguments exclude `-show_domain_hits`.)
        let mut case = case("q_two.faa");
        stop_in_every_search("-subject", &case, &SEARCHES[..1]);
        // (NCBI has no archive of a PSSM's search of `-subject`)
        case.formats = &["0", "5", "6"];
        stop_in_every_search("-subject", &case, &SEARCHES[2..3]);
    });
}

/// Each loop of a batch ends at the unit that the stop meets: no PSSM is made of a domain search
/// that was stopped, and no query's, no section and no result follows the stopped one.
#[test]
fn a_stopped_batch_leaves_the_rest_of_its_units() {
    watched("a_stopped_batch_leaves_the_rest_of_its_units", || {
        let folder = temp_path("deltablast_stop_units");
        for database in [true, false] {
            let mut case = case("q_three.faa");
            // (A database gives each query one result, a subject set one for each subject.)
            let results = match database {
                true => 3,
                false => 3 * case.subject.len(),
            };
            if database {
                case = case.of_database(&folder);
            }
            case.formats = &["6"];
            let name = format!("-db {database}");
            for threads in [1, 3] {
                let search = delta(SEARCHES[usize::from(database)], threads);
                let mut paths = vec![
                    ("domain PSSM", 3),
                    ("round 1 results", results),
                    ("round 1 reports", results),
                ];
                if database {
                    paths.push(("domain sections", 3));
                }
                for (at, whole) in paths {
                    let [[all, stopped]] = times_from_a_stop_at(&search, &case, at, [at]);
                    assert_eq!(
                        (all, stopped),
                        (whole, 1),
                        "{name}: {at} at {threads} threads"
                    );
                }
                let [[_, made]] = times_from_a_stop_at(&search, &case, "rps redo", ["domain PSSM"]);
                assert_eq!(made, 0, "{name}: PSSMs of stopped domains");
                // The next round's PSSM, of a database's results (a subject set's has one row): no weight is computed after a stop in the purge of its
                // rows, and no position follows the one that the stop meets.
                if !database {
                    continue;
                }
                let search = delta(SEARCHES[2], threads);
                for (at, weights) in [("PSSM purge", 0), ("PSSM weights", 1)] {
                    let paths = [at, "PSSM weights"];
                    let [[all, stopped], [_, weighed]] =
                        times_from_a_stop_at(&search, &case, at, paths);
                    assert!(all > 1 && stopped == 1, "{name}: {stopped} of {all} {at}");
                    assert_eq!(weighed, weights, "{name}: positions after {at}");
                }
            }
        }
        let _ = std::fs::remove_dir_all(&folder);
    });
}

/// `-out_pssm` and `-out_ascii_pssm` of one round and of two: a stopped call leaves the files that
/// the whole call writes, or none of them, and none before the searches that NCBI writes them after.
#[test]
fn a_stopped_search_leaves_whole_pssm_files() {
    watched("a_stopped_search_leaves_whole_pssm_files", || {
        let folder = temp_path("deltablast_stop_pssm");
        std::fs::create_dir_all(&folder).expect("folder");
        let [asn, ascii] = ["pssm.asn", "pssm.txt"].map(|name| {
            let path = folder.join(name);
            path.display().to_string()
        });
        let files = || -> BTreeMap<PathBuf, Vec<u8>> {
            let entries = std::fs::read_dir(&folder).expect("the PSSM files' folder");
            let paths = entries.map(|entry| entry.expect("a file").path());
            paths
                .map(|path| (path.clone(), std::fs::read(path).expect("a PSSM")))
                .collect()
        };
        let database = temp_path("deltablast_stop_pssm_db");
        let case = case("q_serpin.faa").of_database(&database);
        for (rounds, options) in [
            ("1", &[][..]),
            ("2", &["-save_each_pssm"]),
            ("2", &["-save_each_pssm", "-save_pssm_after_last_round"]),
        ] {
            let argv = ["-num_iterations", rounds, "-out_pssm", &asn];
            let argv = [&argv[..], &["-out_ascii_pssm", &ascii], options].concat();
            for threads in [1, 3] {
                let name = format!("{rounds} rounds {options:?} -num_threads {threads}");
                let search = delta(&argv, threads);
                let written = |signal: &StopSignal| {
                    for path in files().keys() {
                        std::fs::remove_file(path).expect("remove");
                    }
                    let result = run_collect(&search, case.inputs().stop(signal), &["6"]);
                    step();
                    (result, files())
                };
                let counting = StopSignal::at_look(0);
                let (result, whole) = written(&counting);
                assert!(!result.expect("search").hsps.is_empty(), "{name}: hits");
                let pssms = match options.len() {
                    0 => 1,
                    options => options + 1,
                };
                assert_eq!(whole.len(), 2 * pssms, "{name}: {:?}", whole.keys());
                let n = counting.looks();
                let mut at: Vec<usize> = (1..=20).map(|part| (part * n / 20).max(1)).collect();
                // The first two looks of each of the engine's paths: the last before a file is
                // written and the first after it among them.
                let took = counting.took();
                at.extend(took.values().flat_map(|before| [before + 1, before + 2]));
                for at in at {
                    let signal = StopSignal::at_look(at);
                    let (result, cut) = written(&signal);
                    if !signal.is_stopped() {
                        // The number of looks may differ between two runs of several threads.
                        assert!(threads > 1, "{name}: no look {at}");
                        assert_eq!(cut, whole, "{name}: no look {at}");
                        continue;
                    }
                    assert_eq!(result, Err(Error::Stopped), "{name}: look {at}");
                    for (path, bytes) in &cut {
                        assert!(
                            whole.get(path) == Some(bytes),
                            "{name}: look {at} of {n}: {path:?} is no whole file"
                        );
                    }
                    assert!(cut.len() % 2 == 0, "{name}: look {at}: {:?}", cut.keys());
                }
            }
        }
        let _ = std::fs::remove_dir_all(&folder);
        let _ = std::fs::remove_dir_all(&database);
    });
}

#[test]
fn a_stopped_batch_gives_no_part_of_its_result() {
    let test = "a_stopped_batch_gives_no_part_of_its_result";
    if !lib_child_support::in_child(module_path!(), test, &[("BATCH_SIZE", "1")]) {
        return;
    }
    watched(test, || {
        let folder = temp_path("deltablast_stop_batches");
        let case = case("q_three.faa").of_database(&folder);
        for options in SEARCHES {
            for threads in [1, 3] {
                stop_in_the_second_batch(&delta(options, threads), &case, threads, 3);
            }
        }
        let _ = std::fs::remove_dir_all(&folder);
    });
}

#[test]
fn a_stopped_report_is_a_prefix_of_the_whole_one() {
    watched("a_stopped_report_is_a_prefix_of_the_whole_one", || {
        let path = temp_path("deltablast_stop.out");
        let folder = temp_path("deltablast_stop_report_db");
        for (case, options) in [
            (case("q_two.faa").of_database(&folder), SEARCHES[1]),
            (case("q_two.faa").of_database(&folder), SEARCHES[3]),
            (case("q_two.faa"), SEARCHES[0]),
        ] {
            for threads in [1, 3] {
                let search = delta(options, threads);
                stop_while_written(&search, &case, &["0", "6", "11"], &path);
            }
        }
        let _ = std::fs::remove_file(&path);
        let _ = std::fs::remove_dir_all(&folder);
    });
}
