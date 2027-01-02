//! blastx stopped by its caller inside a query batch (`Inputs::stop`), on each of the engine's
//! schedules: the call ends, gives no part of a result, and leaves the `Search` and the thread as
//! they were (`stop_support.rs`; `stop.rs` has the tests of what is the same for every program).
//!
//! NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_def.h:347-354

use std::path::Path;

use super::stop_support::{
    part, search, stop_everywhere, stop_in_the_second_batch, stop_while_written,
    times_from_a_stop_at, watched, Case,
};
use super::support::{fixture_sequence, read_records, temp_path};
use crate::api::Program;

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
    Case::new(Program::Blastx, queries, &subjects)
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

/// Stops the search of `case` at some of its looks at 1, 2 and 4 threads; with a pool it takes
/// every path of `paths`.
fn stop_at_threads(name: &str, case: &Case, options: &[&str], paths: &[&str]) {
    for threads in [1, 2, 4] {
        let name = &format!("{name} {options:?} -num_threads {threads}");
        let took = stop_everywhere(name, &search(Program::Blastx, options, threads), case);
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
            let search = search(Program::Blastx, &[], threads);
            stop_in_the_second_batch(&search, &case, threads, 3);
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
            for threads in [1, 2] {
                let search = search(Program::Blastx, &[], threads);
                stop_while_written(&search, &case, &["0", "6"], &path);
            }
            let _ = std::fs::remove_file(&path);
        },
    );
}

/// As `stop_blastn.rs`'s `a_stop_at_the_hit_list_of_a_query_leaves_the_others`: the lists put into
/// the reports' order.
#[test]
fn a_stop_at_the_hit_lists_of_a_blastx_query_leaves_the_others() {
    watched("blastx a_stop_at_the_hit_lists_of_a_query", || {
        let folder = temp_path("blastx_stop_hit_lists");
        let database = subjects().of_database(&folder);
        for (name, case) in [("-subject", subjects()), ("-db", database)] {
            for threads in [1, 2] {
                let search = search(Program::Blastx, &[], threads);
                let [[all, sorted]] =
                    times_from_a_stop_at(&search, &case, "hit lists", ["hit lists"]);
                assert!(
                    all > 1 && sorted == 1,
                    "{name}, {threads} threads: {sorted} of {all} queries"
                );
            }
        }
        let _ = std::fs::remove_dir_all(&folder);
    });
}
