//! psiblast's searches that their caller stops (`stop.rs` has the helpers and the programs'
//! common cases): the rounds, the PSSM's search, its three redos and tracebacks, PHI-BLAST's round,
//! and the PSSM files, which no stopped round reaches.
//!
//! NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_def.h:347-354
//! NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:508-532

use std::collections::BTreeMap;
use std::path::Path;

use super::stop_support::{step, stop_everywhere, watched, Case};
use super::support::temp_path;
use crate::api::{run_batches, run_collect, validate, Error, Inputs, Program, Search, StopSignal};
use crate::utils::random_tests::Random;

const LETTERS: &[u8; 20] = b"ACDEFGHIKLMNPQRSTVWY";

/// A protein of 160 letters with the motif `C-x(2)-C` at 80, and 40 relatives that keep the motif,
/// each with more letters changed than the one before (2 to 80 percent): the later rounds find
/// more of them.
fn family(seed: u64) -> (Vec<u8>, Vec<Vec<u8>>) {
    let random = &mut Random::lcg(seed);
    let mut query: Vec<u8> = (0..160).map(|_| LETTERS[random.below(20)]).collect();
    query[80] = b'C';
    query[83] = b'C';
    let relatives = (1..=40)
        .map(|relative| {
            let mut letters = query.clone();
            for (at, letter) in letters.iter_mut().enumerate() {
                if at != 80 && at != 83 && random.below(100) < 2 * relative {
                    *letter = LETTERS[random.below(20)];
                }
            }
            letters
        })
        .collect();
    (query, relatives)
}

/// Queries of families of their own against the relatives of them all.
fn case(queries: u64) -> Case {
    let (queries, relatives): (Vec<_>, Vec<_>) = (1..=queries).map(family).unzip();
    let queries: Vec<&[u8]> = queries.iter().map(Vec::as_slice).collect();
    let subjects: Vec<&[u8]> = relatives.iter().flatten().map(Vec::as_slice).collect();
    Case::new(Program::Psiblast, &queries, &subjects)
}

fn search(threads: usize, options: &[&str]) -> Search {
    let threads = threads.to_string();
    let argv = [&["-num_threads", &threads, "-num_iterations", "3"], options].concat();
    validate(Program::Psiblast, &argv).expect("argv")
}

/// The PHI-BLAST pattern of the families' motif, `C-x(2)-C`.
fn pattern() -> Vec<u8> {
    let path = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/phi/c2c.pat");
    std::fs::read(path).expect("pattern file")
}

/// The searches of the later rounds, each with the paths of the engine that it takes at one thread
/// or more, and PHI-BLAST's.
fn stop_in_every_search(name: &str, mut case: Case, database: bool) {
    for (options, path, on_pool) in [
        (&[][..], "PSSM redo", true),
        (&["-comp_based_stats", "0"], "PSSM traceback", true),
        (&["-use_sw_tback"], "PSSM Smith-Waterman redo", false),
        (&[], "PHI", false),
    ] {
        // (with rounds, `-phi_pattern` against `-subject` fails before the first search, as NCBI's)
        if path == "PHI" && !database {
            continue;
        }
        case.pattern = (path == "PHI").then(pattern);
        for threads in [1, 2, 4] {
            let name = &format!("{name} {path} {options:?} -num_threads {threads}");
            let took = stop_everywhere(name, &search(threads, options), &case);
            assert!(took.contains(&"later round"), "{name}: {took:?}");
            assert!(took.contains(&"PSSM"), "{name}: {took:?}");
            assert!(
                took.iter().any(|taken| taken.starts_with(path)),
                "{name}: {took:?}"
            );
            if database && threads > 1 && on_pool {
                assert!(
                    took.contains(&&*format!("{path} on the pool")),
                    "{name}: {took:?}"
                );
            }
        }
    }
}

#[test]
fn a_stop_in_any_round_leaves_no_trace() {
    watched("a_stop_in_any_round_leaves_no_trace", || {
        let mut case = case(1);
        // (NCBI has no archive of a PSSM's search of `-subject`)
        case.formats = &["0", "5", "6"];
        stop_in_every_search("-subject", case, false);
    });
}

#[test]
fn a_stop_in_any_round_of_a_database_search_leaves_no_trace() {
    watched(
        "a_stop_in_any_round_of_a_database_search_leaves_no_trace",
        || {
            let folder = temp_path("psiblast_stop_db");
            let case = case(1).of_database(&folder);
            stop_in_every_search("-db", case, true);
            let _ = std::fs::remove_dir_all(&folder);
        },
    );
}

/// The files of `folder`, by name.
fn files(folder: &Path) -> BTreeMap<String, Vec<u8>> {
    std::fs::read_dir(folder)
        .expect("the PSSM files' folder")
        .map(|entry| {
            let path = entry.expect("a file").path();
            let name = path.file_name().expect("a name").to_string_lossy();
            (name.into_owned(), std::fs::read(&path).expect("a PSSM"))
        })
        .collect()
}

/// `-out_pssm` and `-out_ascii_pssm`, with the PSSM of each round and the one after the last: a
/// call that is stopped at a look leaves the files of the rounds before it, as the whole call
/// writes them, and none made of the stopped round.
#[test]
fn a_stopped_round_reaches_no_pssm_file() {
    watched("a_stopped_round_reaches_no_pssm_file", || {
        let case = case(1);
        let folder = temp_path("psiblast_stop_pssm");
        std::fs::create_dir_all(&folder).expect("folder");
        let [asn, ascii] = ["pssm.asn", "pssm.txt"].map(|name| {
            let path = folder.join(name);
            path.display().to_string()
        });
        for threads in [1, 2] {
            let search = search(
                threads,
                &[
                    "-out_pssm",
                    &asn,
                    "-out_ascii_pssm",
                    &ascii,
                    "-save_each_pssm",
                    "-save_pssm_after_last_round",
                ],
            );
            let written = |signal: &StopSignal| {
                for name in files(&folder).keys() {
                    std::fs::remove_file(folder.join(name)).expect("remove");
                }
                let result = run_collect(&search, case.inputs().stop(signal), &["6"]);
                step();
                (result, files(&folder))
            };
            let counting = StopSignal::at_look(0);
            let (result, whole) = written(&counting);
            let rounds = result.expect("search").hsps.last().expect("hits").round;
            assert!(rounds >= 2, "{rounds} rounds");
            // The PSSMs of rounds 2 to the last, and the one made of the last round's results.
            assert_eq!(whole.len(), 2 * rounds as usize, "{:?}", whole.keys());
            let n = counting.looks();
            // The looks of round 1, the one before its results are used among them.
            let round_1 = counting.took()["later round"];
            assert!(round_1 > 1 && round_1 < n, "{round_1} of {n} looks");
            let mut at: Vec<usize> = (1..=40).map(|part| (part * n / 40).max(1)).collect();
            at.extend([round_1 - 1, round_1, round_1 + 1, n - 1]);
            for at in at {
                let signal = StopSignal::at_look(at);
                let (result, cut) = written(&signal);
                if !signal.is_stopped() {
                    // The number of looks may differ between two runs of several threads.
                    assert!(threads > 1, "no look {at}");
                    assert_eq!(cut, whole, "no look {at}");
                    continue;
                }
                assert_eq!(result, Err(Error::Stopped), "look {at}");
                for (name, bytes) in &cut {
                    assert!(
                        whole[name].starts_with(bytes),
                        "look {at} of {n}: {name} is of a stopped round"
                    );
                }
                if threads == 1 && at <= round_1 {
                    assert!(cut.is_empty(), "look {at} of {round_1}: {:?}", cut.keys());
                }
            }
        }
        let _ = std::fs::remove_dir_all(&folder);
    });
}

/// One round with `-save_pssm_after_last_round`, whose files the search writes, each query's after
/// its report over the one before: a stopped call leaves no file, or the whole one of a query.
#[test]
fn a_stopped_search_of_one_round_leaves_whole_pssm_files() {
    watched(
        "a_stopped_search_of_one_round_leaves_whole_pssm_files",
        || {
            let folder = temp_path("psiblast_stop_one_round");
            std::fs::create_dir_all(&folder).expect("folder");
            let [asn, ascii] = ["pssm.asn", "pssm.txt"].map(|name| {
                let path = folder.join(name);
                path.display().to_string()
            });
            let written = |search: &Search, case: &Case, signal: &StopSignal| {
                for name in files(&folder).keys() {
                    std::fs::remove_file(folder.join(name)).expect("remove");
                }
                let result = run_collect(search, case.inputs().stop(signal), &["6"]);
                step();
                (result, files(&folder))
            };
            for (threads, redo) in [(1, "2"), (2, "2"), (2, "0")] {
                let name = format!("-comp_based_stats {redo} -num_threads {threads}");
                let argv = [
                    "-num_threads",
                    &threads.to_string(),
                    "-num_iterations",
                    "1",
                    "-comp_based_stats",
                    redo,
                    "-out_pssm",
                    &asn,
                    "-out_ascii_pssm",
                    &ascii,
                    "-save_pssm_after_last_round",
                ];
                let search = &validate(Program::Psiblast, &argv).expect("argv");
                // The files of the first query, of the first two, and of all.
                let versions = [1, 2, 3].map(|queries| {
                    let mut case = case(3);
                    case.query.truncate(queries);
                    let (result, files) = written(search, &case, &StopSignal::new());
                    assert!(result.is_ok(), "{name}: {result:?}");
                    assert_eq!(files.len(), 2, "{name}: {:?}", files.keys());
                    files
                });
                assert!(versions[0] != versions[1] && versions[1] != versions[2]);
                let case = &case(3);
                let counting = StopSignal::at_look(0);
                let (result, _) = written(search, case, &counting);
                assert!(result.is_ok(), "{name}: {result:?}");
                let n = counting.looks();
                let pssms = counting.took()["PSSM after the last round"];
                let mut at: Vec<usize> = (1..=20).map(|part| (part * n / 20).max(1)).collect();
                at.extend([pssms, pssms + 1, n]);
                for at in at {
                    let signal = StopSignal::at_look(at);
                    let (result, cut) = written(search, case, &signal);
                    if !signal.is_stopped() {
                        // The number of looks may differ between two runs of several threads.
                        assert!(threads > 1, "{name}: no look {at}");
                        assert_eq!(cut, versions[2], "{name}: no look {at}");
                        continue;
                    }
                    assert_eq!(result, Err(Error::Stopped), "{name}: look {at}");
                    for (file, bytes) in &cut {
                        assert!(
                            versions.iter().any(|whole| whole[file] == *bytes),
                            "{name}: look {at} of {n}: {file} is no query's whole file"
                        );
                    }
                    if threads == 1 && at <= pssms {
                        assert!(cut.is_empty(), "{name}: look {at}: {:?}", cut.keys());
                    }
                }
            }
            let _ = std::fs::remove_dir_all(&folder);
        },
    );
}

/// A stop in a round of the second query: the first query's result is whole, then `Stopped`.
#[test]
fn a_stopped_query_gives_no_part_of_its_rounds() {
    watched("a_stopped_query_gives_no_part_of_its_rounds", || {
        let case = case(2);
        let search = &search(1, &[]);
        let counting = StopSignal::at_look(0);
        let mut ends = Vec::new();
        let mut whole = Vec::new();
        for batch in run_batches(search, case.inputs().stop(&counting)).expect("start") {
            whole.push(batch.expect("batch"));
            ends.push(counting.looks());
        }
        assert_eq!(whole.len(), 2, "one query a batch");
        let looks = ends[1] - ends[0];
        for at in [1, 2, looks / 4, looks / 2, 3 * looks / 4, looks] {
            let signal = StopSignal::at_look(ends[0] + at);
            let mut batches = run_batches(search, case.inputs().stop(&signal)).expect("start");
            assert_eq!(batches.next(), Some(Ok(whole[0].clone())));
            assert_eq!(batches.next(), Some(Err(Error::Stopped)), "look {at}");
            assert_eq!(batches.next(), None);
            step();
        }
    });
}

/// The PSSM of `-in_msa`, which the same engine makes before the first round: a stop in it ends the
/// call before any search.
#[test]
fn a_stop_in_the_pssm_of_an_alignment_starts_no_search() {
    watched(
        "a_stop_in_the_pssm_of_an_alignment_starts_no_search",
        || {
            let folder = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/msa");
            let msa = folder.join("ps6_b_db_0.aln");
            let subject = case(1).subject;
            let search = search(1, &[]);
            let call = |signal: &StopSignal| {
                let result = run_collect(&search, Inputs::msa(&msa, &subject).stop(signal), &["6"]);
                step();
                result.map(drop)
            };
            let counting = StopSignal::at_look(0);
            assert_eq!(call(&counting), Ok(()));
            for path in ["PSSM purge", "PSSM weights"] {
                let signal = StopSignal::at_path(path);
                assert_eq!(call(&signal), Err(Error::Stopped), "{path}");
                let [all, stopped] = [&counting, &signal].map(|signal| signal.times(path));
                assert!(all > 1 && stopped == 1, "{stopped} of {all} {path}");
                let [all, stopped] = [&counting, &signal].map(|signal| signal.times("PSSM"));
                assert!(
                    all > 0 && stopped == 0,
                    "{path}: {stopped} of {all} searches"
                );
            }
        },
    );
}
