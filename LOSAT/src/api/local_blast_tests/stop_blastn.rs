//! `stop.rs` for blastn: the four tasks, `-subject` and `-db`, the MegaBLAST database index, and
//! each of the engine's paths on which a thread waits for another.
//!
//! NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_def.h:347-354

use super::stop_support::{
    part, stop_everywhere, stop_in_the_second_batch, stop_while_written, watched, Case,
};
use super::support::{fixture_sequence, temp_path};
use crate::api::{Program, Search};

fn search(threads: usize, options: &[&str]) -> Search {
    super::stop_support::search(Program::Blastn, options, threads)
}

fn case(queries: &[&[u8]], subjects: &[&[u8]]) -> Case {
    Case::new(Program::Blastn, queries, subjects)
}

/// `sequence` with every 23rd letter changed (seeds of 11 letters stay, few of 28 do).
fn diverged(sequence: &[u8]) -> Vec<u8> {
    let mut diverged = sequence.to_vec();
    for letter in diverged.iter_mut().step_by(23) {
        *letter = if *letter == b'A' { b'C' } else { b'A' };
    }
    diverged
}

/// One pair, whose owner has the whole pool: the strips of each word finder, with its diagonal
/// array (a query of at most 8,000 letters) or hash.
#[test]
fn a_stop_in_each_word_finder_leaves_no_trace() {
    watched("blastn a_stop_in_each_word_finder", || {
        let a = fixture_sequence("LC738884.fasta");
        let far = diverged(part(&a, 0, 30_000));
        let long = case(&[part(&a, 0, 12_000)], &[&far]);
        let short = case(&[part(&a, 0, 3_000)], &[&far]);
        let mut other = Vec::new();
        for (task, case, options, one, more) in [
            (
                "blastn",
                &long,
                &["-task", "blastn"][..],
                "two-stage scan",
                "strips",
            ),
            (
                "blastn, small table",
                &short,
                &["-task", "blastn"][..],
                "two-stage scan",
                "two-stage scan",
            ),
            (
                "megablast",
                &long,
                &["-task", "megablast", "-word_size", "16"][..],
                "two-stage scan",
                "strips",
            ),
            (
                "dc-megablast",
                &long,
                &["-task", "dc-megablast"][..],
                "disc strips",
                "disc strips",
            ),
            (
                "dc-megablast, small table",
                &short,
                &["-task", "dc-megablast"][..],
                "disc array strips",
                "disc array strips",
            ),
            (
                "blastn-short",
                &short,
                &["-task", "blastn-short", "-evalue", "1e-5"][..],
                "na scan",
                "na scan",
            ),
        ] {
            for threads in [1, 2, 4] {
                let name = &format!("{task} -num_threads {threads}");
                let took = stop_everywhere(name, &search(threads, options), case);
                let path = if threads == 1 { one } else { more };
                if !took.contains(&path) {
                    other.push(format!("{name}: not {path}, but {took:?}"));
                }
            }
        }
        assert!(other.is_empty(), "{other:#?}");
    });
}

/// Many HSPs of one pair, whose loops have the pool's other threads compute ahead of them, and
/// several queries against one subject, each query's loops a task of the pool.
#[test]
fn a_stop_in_the_gapped_stages_leaves_no_trace() {
    watched("blastn a_stop_in_the_gapped_stages", || {
        let a = fixture_sequence("LC738884.fasta");
        let b = fixture_sequence("LC741431.fasta");
        let pair = case(&[part(&a, 0, 60_000)], &[part(&b, 0, 60_000)]);
        let far = diverged(&a[..40_000]);
        let queries: Vec<&[u8]> = (0..8).map(|at| part(&a, at * 5_000, 4_000)).collect();
        let grouped = case(&queries, &[&far]);
        for (task, case, paths) in [
            ("blastn", &pair, &["gapped ahead", "traceback ahead"][..]),
            ("blastn", &grouped, &["query groups"][..]),
            ("megablast", &grouped, &[][..]),
        ] {
            for threads in [1, 2, 4] {
                let name = &format!("{task} {paths:?} -num_threads {threads}");
                let search = search(threads, &["-task", task, "-evalue", "1000"]);
                let took = stop_everywhere(name, &search, case);
                for path in paths {
                    assert!(threads == 1 || took.contains(path), "{name}: {took:?}");
                }
            }
        }
    });
}

/// Subjects of about the same length, which the pool's threads take one after another and hand
/// over in order.
fn many_subjects() -> Case {
    let a = fixture_sequence("LC738884.fasta");
    let b = fixture_sequence("LC741431.fasta");
    let far = diverged(&a[..40_000]);
    let subjects: Vec<&[u8]> = (0..12)
        .map(|at| part([&b, &far, &a][at % 3], at * 3_000, 5_000))
        .collect();
    case(&[part(&a, 0, 9_000), part(&a, 15_000, 9_000)], &subjects)
}

#[test]
fn a_stop_between_subjects_leaves_no_trace() {
    watched("blastn a_stop_between_subjects", || {
        let subjects = many_subjects();
        for task in ["blastn", "megablast", "dc-megablast"] {
            for threads in [1, 2, 4] {
                let name = &format!("{task} -num_threads {threads}");
                let took = stop_everywhere(name, &search(threads, &["-task", task]), &subjects);
                assert!(threads == 1 || took.contains(&"window"), "{name}: {took:?}");
            }
        }
    });
}

#[test]
fn a_stop_in_a_database_search_leaves_no_trace() {
    watched("blastn a_stop_in_a_database_search", || {
        let folder = temp_path("blastn_stop_db");
        let subjects = many_subjects().of_database(&folder);
        for options in [
            &["-task", "blastn"][..],
            &["-task", "megablast"][..],
            &["-task", "dc-megablast"][..],
            &["-task", "blastn", "-ungapped"][..],
        ] {
            for threads in [1, 2, 4] {
                let name = &format!("-db {options:?} -num_threads {threads}");
                let took = stop_everywhere(name, &search(threads, options), &subjects);
                for path in ["db window", "listed"] {
                    // (an ungapped search traces nothing)
                    if threads > 1 && (path == "db window" || options.len() == 2) {
                        assert!(took.contains(&path), "{name}: {took:?}");
                    }
                }
            }
        }
        let _ = std::fs::remove_dir_all(&folder);
    });
}

#[test]
fn a_stop_in_a_search_with_a_megablast_index_leaves_no_trace() {
    watched("blastn a_stop_in_a_search_with_an_index", || {
        let folder = temp_path("blastn_stop_index");
        let subjects = many_subjects().of_database(&folder);
        let database = folder.join("db").display().to_string();
        crate::api::run_makembindex(
            &[
                "-iformat",
                "blastdb",
                "-input",
                &database,
                "-old_style_index",
                "false",
            ],
            &mut std::io::empty(),
            &mut Vec::new(),
            &mut Vec::new(),
        )
        .unwrap_or_else(|error| panic!("makembindex: {error}"));
        for threads in [1, 2, 4] {
            let name = &format!("-use_index true -num_threads {threads}");
            let options = ["-task", "megablast", "-use_index", "true"];
            let took = stop_everywhere(name, &search(threads, &options), &subjects);
            assert!(took.contains(&"index"), "{name}: {took:?}");
        }
        let _ = std::fs::remove_dir_all(&folder);
    });
}

/// Two query batches: the first one of 5,000 letters or more, the second of the other queries
/// (`CBatchSizeMixer`, whose size grows after a batch with few hits).
fn two_batches() -> Case {
    let a = fixture_sequence("LC738884.fasta");
    let far = diverged(&a[..40_000]);
    case(
        &[
            part(&a, 0, 6_000),
            part(&a, 8_000, 6_000),
            part(&a, 20_000, 6_000),
        ],
        &[part(&far, 0, 20_000), part(&far, 20_000, 20_000)],
    )
}

#[test]
fn a_stopped_batch_gives_no_part_of_its_result() {
    watched("blastn a_stopped_batch", || {
        let case = two_batches();
        for task in ["blastn", "dc-megablast"] {
            for threads in [1, 2] {
                let search = &search(threads, &["-task", task]);
                stop_in_the_second_batch(search, &case, threads, 2);
            }
        }
    });
}

#[test]
fn a_stopped_report_is_a_prefix_of_the_whole_one() {
    watched("blastn a_stopped_report", || {
        let case = two_batches();
        let path = temp_path("blastn_stop.out");
        for threads in [1, 2] {
            let search = &search(threads, &["-task", "blastn"]);
            stop_while_written(search, &case, &["0", "6"], &path);
        }
        let _ = std::fs::remove_file(&path);
    });
}

/// A subject longer than NCBI's chunks (`MAX_DBSEQ_LEN`, 5,000,000 letters).
#[test]
fn a_stop_between_the_chunks_of_a_subject_leaves_no_trace() {
    watched("blastn a_stop_between_the_chunks", || {
        let genome = fixture_sequence("EDL933.fna");
        // More letters around the longest chunk, so that the chunks are the pool's tasks.
        let long = [&genome[..], &genome[..], &genome[..4_000_000]].concat();
        let case = case(&[part(&genome, 4_990_000, 6_000)], &[&long]);
        for threads in [1, 2] {
            let name = &format!("chunks -num_threads {threads}");
            let took = stop_everywhere(name, &search(threads, &["-task", "megablast"]), &case);
            assert!(threads == 1 || took.contains(&"chunks"), "{name}: {took:?}");
        }
    });
}
