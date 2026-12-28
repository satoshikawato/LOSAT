//! blastx stopped by its caller inside a query batch (`Inputs::stop`), on each of the engine's
//! schedules: the call ends, gives no part of a result, and leaves the `Search` and the thread as
//! they were (`stop.rs` has the tests of what is the same for every program).
//!
//! NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_def.h:347-354

use std::path::Path;

use super::stop::{part, stop_everywhere, watched, Case};
use super::support::{fixture_sequence, read_records, temp_path};
use crate::api::{run, run_batches, run_to_file, validate, Error, Program, Search, StopSignal};

/// The genome of AvCLPV and its 120 proteins.
fn genome_and_proteins() -> (Vec<u8>, Vec<Vec<u8>>) {
    let path = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fasta/AvCLPV.faa");
    let proteins = read_records(&path)
        .iter()
        .map(|record| record.seq().to_vec())
        .collect();
    (fixture_sequence("AvCLPV.fasta"), proteins)
}

fn case(queries: &[&[u8]], subjects: &[Vec<u8>]) -> Case {
    let subjects: Vec<&[u8]> = subjects.iter().map(Vec::as_slice).collect();
    Case::of(Program::Blastx, queries, &subjects)
}

/// Two queries of one batch and more subjects than a task of the subject flow holds.
fn subjects() -> Case {
    let (genome, proteins) = genome_and_proteins();
    let half = genome.len() / 2;
    let queries = [part(&genome, 0, 4_000), part(&genome, half, 4_000)];
    case(&queries, &proteins)
}

/// One query that is split into chunks, and few subjects.
fn chunks() -> Case {
    let (genome, proteins) = genome_and_proteins();
    case(&[part(&genome, 0, 24_000)], &proteins[..30])
}

/// `count` query batches of one query each (more than 10,002 letters), and few subjects.
fn batches(count: usize) -> Case {
    let (genome, proteins) = genome_and_proteins();
    let queries: Vec<&[u8]> = (0..count)
        .map(|index| part(&genome, index * 10_100, 10_100))
        .collect();
    case(&queries, &proteins[..30])
}

fn search(threads: usize, options: &[&str]) -> Search {
    let threads = threads.to_string();
    let mut argv = vec!["-num_threads", &threads];
    argv.extend_from_slice(options);
    validate(Program::Blastx, &argv).expect("argv")
}

/// Stops the search of `case` at some of its looks at 1, 2 and 4 threads; with a pool it takes
/// every path of `paths`.
fn stop_at_threads(name: &str, case: &Case, options: &[&str], paths: &[&str]) {
    for threads in [1, 2, 4] {
        let name = &format!("{name} {options:?} -num_threads {threads}");
        let took = stop_everywhere(name, &search(threads, options), case);
        for path in paths.iter().filter(|_| threads > 1) {
            assert!(took.contains(path), "{name}: {path} not in {took:?}");
        }
    }
}

#[test]
fn a_stop_in_the_subject_flow_leaves_no_trace() {
    watched("a_stop_in_the_subject_flow_leaves_no_trace", || {
        let paths = ["blastx subject flow", "blastx redo flow"];
        stop_at_threads("subjects", &subjects(), &[], &paths);
    });
}

#[test]
fn a_stop_in_the_chunk_waves_leaves_no_trace() {
    watched("a_stop_in_the_chunk_waves_leaves_no_trace", || {
        let case = chunks();
        stop_at_threads("chunks", &case, &[], &["blastx chunk waves"]);
        // The compressed lookup table: one chunk at a time, its subjects as tasks on the pool.
        let fast = ["-task", "blastx-fast"];
        stop_at_threads("chunks", &case, &fast, &["blastx capped chunk tasks"]);
    });
}

/// 2,048 subjects and more: the chunks are one flow of tasks.
#[test]
fn a_stop_in_the_chunk_flow_leaves_no_trace() {
    watched("a_stop_in_the_chunk_flow_leaves_no_trace", || {
        let (genome, proteins) = genome_and_proteins();
        let pieces: Vec<Vec<u8>> = proteins
            .iter()
            .flat_map(|protein| protein.chunks(40).map(<[u8]>::to_vec))
            .cycle()
            .take(2_100)
            .collect();
        let case = case(&[part(&genome, 0, 24_000)], &pieces);
        stop_at_threads("pieces", &case, &[], &["blastx chunk flow"]);
    });
}

#[test]
fn a_stop_in_the_batch_flow_leaves_no_trace() {
    watched("a_stop_in_the_batch_flow_leaves_no_trace", || {
        // More batches than the flow's threads, so that some are searched on one thread each.
        let paths = ["blastx batch flow", "blastx serial unit"];
        stop_at_threads("batches", &batches(7), &[], &paths);
    });
}

/// The ends of a batch without the X-drop redo: the traceback alone, the Smith-Waterman redo, and
/// the search without gaps.
#[test]
fn a_stop_in_each_batch_end_leaves_no_trace() {
    watched("a_stop_in_each_batch_end_leaves_no_trace", || {
        let case = subjects();
        for (options, paths) in [
            (
                &["-comp_based_stats", "0"][..],
                &["blastx ordinary traceback"][..],
            ),
            (&["-use_sw_tback"][..], &[][..]),
            (&["-ungapped", "-comp_based_stats", "0"][..], &[][..]),
        ] {
            stop_at_threads("subjects", &case, options, paths);
        }
    });
}

#[test]
fn a_stop_in_a_blastx_database_search_leaves_no_trace() {
    watched("a_stop_in_a_blastx_database_search_leaves_no_trace", || {
        let folder = temp_path("blastx_stop_db");
        for (name, case, path) in [
            ("subjects", subjects(), "blastx subject flow"),
            ("chunks", chunks(), "blastx chunk waves"),
            ("batches", batches(7), "blastx batch flow"),
        ] {
            let case = case.of_database(&folder.join(name));
            stop_at_threads(&format!("-db {name}"), &case, &[], &[path]);
        }
        let _ = std::fs::remove_dir_all(&folder);
    });
}

#[test]
fn a_stopped_blastx_batch_gives_no_part_of_its_result() {
    watched("a_stopped_blastx_batch_gives_no_part_of_its_result", || {
        let case = batches(3);
        for threads in [1, 2] {
            let search = &search(threads, &[]);
            let counting = StopSignal::at_look(0);
            let mut ends = Vec::new();
            let mut whole = Vec::new();
            for batch in run_batches(search, case.inputs().stop(&counting)).expect("start") {
                whole.push(batch.expect("batch"));
                ends.push(counting.looks());
            }
            assert_eq!(whole.len(), 3, "batches");
            for at in [ends[0] + 1, ends[0] + 2, (ends[0] + ends[1]) / 2] {
                let signal = StopSignal::at_look(at);
                let mut batches = run_batches(search, case.inputs().stop(&signal)).expect("start");
                let mut given = 0;
                let end = loop {
                    match batches.next() {
                        Some(Ok(batch)) => {
                            assert_eq!(batch, whole[given], "batch {given}, look {at}");
                            given += 1;
                        }
                        end => break end,
                    }
                };
                // With one thread the looks have an order: the second batch is the stopped one.
                if threads == 1 {
                    assert_eq!(given, 1, "look {at}");
                }
                if signal.is_stopped() {
                    assert_eq!(end, Some(Err(Error::Stopped)), "look {at}");
                    assert_eq!(batches.next(), None);
                }
            }
        }
    });
}

#[test]
fn a_stopped_blastx_report_is_a_prefix_of_the_whole_one() {
    watched(
        "a_stopped_blastx_report_is_a_prefix_of_the_whole_one",
        || {
            let case = batches(3);
            let path = temp_path("blastx_stop.out");
            for (threads, outfmt) in [(1, "0"), (1, "6"), (2, "0"), (2, "6")] {
                let search = &search(threads, &[]);
                let written = |signal: &StopSignal| {
                    let mut report = Vec::new();
                    let mut diagnostics = Vec::new();
                    let result = run(
                        search,
                        case.inputs().stop(signal),
                        &mut [(outfmt, &mut report)],
                        &mut diagnostics,
                    );
                    assert!(!diagnostics.windows(11).any(|text| text == b"interrupted"));
                    (result, report)
                };
                let counting = StopSignal::at_look(0);
                let (result, whole) = written(&counting);
                assert_eq!(result, Ok(()));
                let n = counting.looks();
                for at in [1, n / 3, n / 2, 2 * n / 3, n] {
                    let signal = StopSignal::at_look(at);
                    let (result, cut) = written(&signal);
                    assert_eq!(result.is_err(), signal.is_stopped());
                    assert!(whole.starts_with(&cut), "outfmt {outfmt} at look {at}");

                    let signal = StopSignal::at_look(at);
                    let inputs = case.inputs().stop(&signal);
                    let result = run_to_file(search, inputs, outfmt, &path, &mut Vec::new());
                    if signal.is_stopped() {
                        assert_eq!(result, Err(Error::Stopped));
                    }
                    let cut = std::fs::read(&path).expect("the -out file");
                    assert!(whole.starts_with(&cut), "-out, {outfmt} at look {at}");
                }
            }
            let _ = std::fs::remove_file(&path);
        },
    );
}
