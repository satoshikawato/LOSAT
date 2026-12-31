//! `stop.rs` for blastn: the four tasks, `-subject` and `-db`, the MegaBLAST database index, and
//! each of the engine's paths on which a thread waits for another.
//!
//! NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_def.h:347-354

use super::stop_support::{
    part, step, stop_everywhere, stop_in_the_second_batch, stop_while_written,
    times_from_a_stop_at, times_until_a_stop, watched, Case,
};
use super::support::{fixture_sequence, temp_path};
use crate::api::{read_fasta, run_collect, Error, Program, Role, Search, StopSignal};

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
            (
                "blastn-short, hash",
                &long,
                &["-task", "blastn-short", "-evalue", "1e-5"][..],
                "na scan",
                "na strips",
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

/// One thread scans a chunk of dc-megablast in one strip, which is cut into parts for the looks: a
/// stop in the first part leaves the others, and the parts give what the whole strip gives.
#[test]
fn a_stop_in_a_dc_megablast_scan_of_one_thread_leaves_the_other_parts() {
    watched("blastn a_stop_in_a_dc_megablast_scan", || {
        let a = fixture_sequence("LC738884.fasta");
        let far = diverged(part(&a, 0, 30_000));
        for (table, query) in [("hash", 12_000), ("array", 3_000)] {
            let case = case(&[part(&a, 0, query)], &[&far]);
            let search = search(1, &["-task", "dc-megablast"]);
            let path = "disc strip scans";
            let [[all, scanned]] = times_from_a_stop_at(&search, &case, path, [path]);
            assert!(all > 2 && scanned == 1, "{table}: {scanned} of {all} parts");
            let signal = StopSignal::new();
            let inputs = case.inputs().stop(&signal);
            let watched = run_collect(&search, inputs, case.formats).expect("search");
            let alone = run_collect(&search, case.inputs(), case.formats).expect("search");
            assert_eq!(watched, alone, "{table}");
        }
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

/// A database sequence whose bytes stay in the file (more than 5,000,003 letters): each of the loops
/// over its chunks reads no more of them once the caller asked to stop.
#[test]
fn a_stop_between_the_chunks_of_a_database_sequence_ends_its_reads() {
    watched(
        "blastn a_stop_between_the_chunks_of_a_database_sequence",
        || {
            let folder = temp_path("blastn_stop_deferred");
            let genome = fixture_sequence("EDL933.fna");
            let query = part(&genome, 4_990_000, 6_000);
            // Five chunks: at two threads the first four are the pool's tasks, and the fifth, a
            // batch of its own, is searched by the sequence's owner.
            let subject = [&genome[..], &genome[..], &genome[..], &genome[..4_000_000]].concat();
            let case = case(&[query], &[&subject]).of_database(&folder);
            for threads in [1, 2] {
                let name = &format!("-num_threads {threads}");
                let search = &search(threads, &["-task", "megablast"]);
                let [whole, stopped] = times_until_a_stop(search, &case, "deferred bytes");
                // (each read is counted by the signal that its loop passes on)
                assert_eq!(whole, 5, "{name}");
                // (the other thread may have asked before the stop)
                assert!(stopped <= threads, "{name}: {stopped} reads");
                let took = stop_everywhere(name, search, &case);
                assert_eq!(took.contains(&"chunks"), threads == 2, "{name}: {took:?}");
            }
            let _ = std::fs::remove_dir_all(&folder);
        },
    );
}

/// An `-ungapped` search unpacks a sequence again for its HSPs: not once the caller asked to stop,
/// though the HSPs of the chunks before the stop are there.
#[test]
fn a_stop_before_the_ungapped_stage_of_a_sequence_skips_it() {
    watched("blastn a_stop_before_the_ungapped_stage", || {
        let folder = temp_path("blastn_stop_ungapped");
        let genome = fixture_sequence("EDL933.fna");
        // Two chunks, the HSP in the first: a stop in the second leaves it in the sequence's list.
        let query = part(&genome, 1_000, 2_000);
        let cases = [
            ("ungapped subject stage", case(&[query], &[&genome])),
            (
                "ungapped stage",
                case(&[query], &[&genome]).of_database(&folder),
            ),
        ];
        // (one thread: the looks of each run are the same)
        let search = &search(1, &["-task", "megablast", "-ungapped"]);
        for (stage, case) in &cases {
            let counting = StopSignal::at_look(0);
            let whole = run_collect(search, case.inputs().stop(&counting), case.formats);
            assert!(!whole.expect("search").hsps.is_empty());
            assert_eq!(counting.times(stage), 1, "{stage}");
            let last = counting.took()[stage];
            for at in 1..=last {
                let signal = StopSignal::at_look(at);
                let result = run_collect(search, case.inputs().stop(&signal), case.formats);
                assert_eq!(result, Err(Error::Stopped), "{stage}: look {at} of {last}");
                assert_eq!(signal.times(stage), 0, "{stage}: look {at} of {last}");
                step();
            }
        }
        // (a database sequence passes the look of the case before first: a stop after that one)
        let before = "ungapped subject stage";
        let [stage] = times_from_a_stop_at(search, &cases[1].1, before, ["ungapped stage"]);
        assert_eq!(stage, [1, 0]);
        let _ = std::fs::remove_dir_all(&folder);
    });
}

/// A pair with fewer HSPs than the traceback's look-ahead takes: its loop has them traced in one
/// batch by all threads, which ends with the HSPs at hand, and the loop then traces none itself.
#[test]
fn a_stop_in_a_batch_of_tracebacks_leaves_no_trace() {
    watched("blastn a_stop_in_a_batch_of_tracebacks", || {
        let a = fixture_sequence("LC738884.fasta");
        // Twelve pieces of the query in the reverse order: no two of them join.
        let pieces: Vec<&[u8]> = (0..12)
            .rev()
            .map(|at| part(&a, at * 1_500, 1_500))
            .collect();
        let case = case(&[part(&a, 0, 18_000)], &[&diverged(&pieces.concat())]);
        for task in ["blastn", "megablast"] {
            let options = ["-task", task, "-word_size", "11", "-evalue", "1e-50"];
            let search = &search(2, &options);
            let [whole, stopped] = times_until_a_stop(search, &case, "traceback batch");
            assert!((8..=16).contains(&whole), "{task}: {whole} HSPs");
            assert!(stopped < whole / 2, "{task}: {stopped} of {whole} HSPs");
            let took = stop_everywhere(task, search, &case);
            assert!(!took.contains(&"traceback ahead"), "{task}: {took:?}");

            let counting = StopSignal::at_look(0);
            run_collect(search, case.inputs().stop(&counting), case.formats).expect("search");
            let signal = StopSignal::at_look(counting.took()["traceback batch"]);
            let result = run_collect(search, case.inputs().stop(&signal), case.formats);
            assert_eq!(result, Err(Error::Stopped), "{task}");
            assert_eq!(signal.times("traceback after a batch"), 0, "{task}");
        }
    });
}

/// The sequences of a file of `tests/fixtures/diag_history` (`tests/blastn_diag_history.rs`): 20
/// queries of 255 letters (`query.fa`; over both strands more than the 8,000 letters up to which the
/// diagonals are an array) and two subjects (`db.fa`) of 100 copies of what the queries are copies of.
/// The hits of one subject copy share a bucket of the one-hit diagonal hash, so a search of a subject
/// without the history of the one-thread table makes other decisions than that table's, and the
/// subject is searched again when it is handed over.
fn dense(file: &str) -> Vec<Vec<u8>> {
    let path = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/fixtures/diag_history")
        .join(file);
    let fasta = std::fs::read(path).expect("fixture");
    let records = read_fasta(Program::Blastn, Role::Subject, &fasta).expect("records");
    records.iter().map(|record| record.seq().to_vec()).collect()
}

/// A case of the queries of `dense`, with one report (their HSPs are many).
fn dense_case(subjects: &[&[u8]]) -> Case {
    let queries = dense("query.fa");
    let queries: Vec<&[u8]> = queries.iter().map(Vec::as_slice).collect();
    let mut case = case(&queries, subjects);
    case.formats = &["6"];
    case
}

/// `length` letters of a fixed random sequence with the two subjects of `dense` in the first two of
/// its chunks, where their diagonals have the buckets, and the scan's steps the words, that they
/// have at a chunk's start (`tests/blastn_diag_history.rs`, `long_sequence`).
fn dense_chunks(length: usize) -> Vec<u8> {
    let mut state = 0xd1b5_4a32_d192_ed03_u64;
    let mut letters: Vec<u8> = (0..length)
        .map(|_| {
            state ^= state >> 12;
            state ^= state << 25;
            state ^= state >> 27;
            b"ACGT"[(state.wrapping_mul(0x2545_f491_4f6c_dd1d) >> 62) as usize]
        })
        .collect();
    for (chunk, subject) in dense("db.fa").iter().enumerate() {
        let at = chunk * (5_000_000 - 100) + 512 * 17 * 18;
        letters[at..at + subject.len()].copy_from_slice(subject);
    }
    letters
}

/// A stop where a subject or a chunk is about to be searched again: neither its second scan nor its
/// search on the one-thread table starts, and none of any other.
fn nothing_is_searched_again(name: &str, search: &Search, case: &Case) {
    let paths = ["second scan", "search again"];
    let [scans, searches] = times_from_a_stop_at(search, case, "to search again", paths);
    assert!(scans[0] > 0 && searches[0] > 0, "{name}: {scans:?}");
    assert_eq!([scans[1], searches[1]], [0, 0], "{name}: after a stop");
    let [searches] = times_from_a_stop_at(search, case, "second scan refused", ["search again"]);
    assert_eq!(searches[1], 0, "{name}: searches after a second scan");
}

#[test]
fn a_stop_before_a_subject_is_searched_again_leaves_no_trace() {
    watched("blastn a_stop_before_a_subject_is_searched_again", || {
        let dense = dense("db.fa");
        // The first subject is searched on the one-thread table: it leaves no cell in it. The others
        // are more than the threads, so that each is a task of its own.
        let first = b"GCTTAACGGATCCATTGCAGTCAAGGTACCTTGACGATCA";
        let mut subjects: Vec<&[u8]> = vec![first];
        subjects.extend((0..8).map(|at| dense[at % 2].as_slice()));
        let folder = temp_path("blastn_stop_again");
        let cases = [
            ("-subject", dense_case(&subjects)),
            ("-db", dense_case(&subjects).of_database(&folder)),
        ];
        for (from, case) in &cases {
            for options in [
                &["-task", "megablast", "-window_size", "0"][..],
                &["-task", "blastn", "-word_size", "7", "-evalue", "1e-10"][..],
            ] {
                for threads in [2, 4] {
                    let name = &format!("{from} {options:?} -num_threads {threads}");
                    let search = &search(threads, options);
                    nothing_is_searched_again(name, search, case);
                    // (the stops all over a run for one search from each source only: they are most
                    // of the test's time)
                    if threads == 2 && options.contains(&"megablast") {
                        stop_everywhere(name, search, case);
                    }
                }
            }
        }
        let _ = std::fs::remove_dir_all(&folder);
    });
}

/// The chunks of one long subject, tasks of the pool: the merge of their lists searches the second
/// one again, a database sequence's after a read of its bytes.
#[test]
fn a_stop_before_a_chunk_is_searched_again_leaves_no_trace() {
    watched("blastn a_stop_before_a_chunk_is_searched_again", || {
        let long = dense_chunks(10_400_000);
        let folder = temp_path("blastn_stop_chunk_again");
        let cases = [
            ("-subject", dense_case(&[&long]), [0, 0]),
            // (the three chunks, and the second one again)
            ("-db", dense_case(&[&long]).of_database(&folder), [4, 3]),
        ];
        for (from, case, reads) in &cases {
            for threads in [2, 4] {
                let name = &format!("{from} -num_threads {threads}");
                let search = &search(threads, &["-task", "megablast", "-window_size", "0"]);
                nothing_is_searched_again(name, search, case);
                let [read] =
                    times_from_a_stop_at(search, case, "chunk to search again", ["deferred bytes"]);
                assert_eq!(read, *reads, "{name}: reads");
                let [lists] = times_from_a_stop_at(search, case, "chunks", ["chunk lists"]);
                assert_eq!(lists, [1, 0], "{name}: merges of a batch's lists");
                let took = stop_everywhere(name, search, case);
                assert!(took.contains(&"chunks"), "{name}: {took:?}");
            }
        }
        let _ = std::fs::remove_dir_all(&folder);
    });
}

/// The hard ranges of a long database sequence: a task of the pool has a run of them, and one that a
/// stop ended before a read has lists of a part of them only, which no merge may take for the lists of
/// other ranges.
#[test]
fn a_stop_in_the_tasks_of_a_hard_masked_sequence_leaves_no_trace() {
    watched(
        "blastn a_stop_in_the_tasks_of_a_hard_masked_sequence",
        || {
            let folder = temp_path("blastn_stop_hard");
            let case = dense_case(&[&dense_chunks(10_400_000)]).of_database(&folder);
            let masks: Vec<String> = [
                170_000, 1_000_000, 2_500_000, 4_000_000, 5_170_000, 7_000_000,
            ]
            .iter()
            .map(|from| format!("{{ from {from}, to {}, id local id 1 }}", from + 25))
            .collect();
            let file = folder.join("masks.asnt").display().to_string();
            let text = format!(
                "Blast-db-mask-info ::= {{ algo-id 2, algo-program dust, algo-options \"long\", \
             masks {{ masks {{ packed-int {{ {} }} }}, more FALSE }} }}\n",
                masks.join(", ")
            );
            std::fs::write(&file, text).expect("mask file");
            // The case's database again, of the same sequence with the masks' name for it.
            let fasta = folder.join("subject.fa").display().to_string();
            let sequence = std::fs::read(&fasta).expect("subject file");
            let letters = sequence
                .iter()
                .position(|&byte| byte == b'\n')
                .expect("a line");
            std::fs::write(&fasta, [b">1", &sequence[letters..]].concat()).expect("subject file");
            let database = folder.join("db").display().to_string();
            crate::api::run_makeblastdb(
                &[
                    "-in",
                    &fasta,
                    "-dbtype",
                    "nucl",
                    "-out",
                    &database,
                    "-mask_data",
                    &file,
                ],
                &mut std::io::empty(),
                &mut Vec::new(),
                &mut Vec::new(),
            )
            .unwrap_or_else(|error| panic!("makeblastdb: {error}"));
            for threads in [2, 4] {
                let name = &format!("-num_threads {threads}");
                let search = &search(threads, &["-task", "megablast", "-db_hard_mask", "11"]);
                for at in ["chunks", "deferred bytes"] {
                    let [[whole, stopped]] =
                        times_from_a_stop_at(search, &case, at, ["chunk lists"]);
                    assert!(
                        whole > 0 && stopped == 0,
                        "{name}, {at}: {stopped} of {whole}"
                    );
                }
                let took = stop_everywhere(name, search, &case);
                assert!(took.contains(&"chunk to search again"), "{name}: {took:?}");
            }
            let _ = std::fs::remove_dir_all(&folder);
        },
    );
}

/// The hit lists of a batch's queries, finished after its last subject: a stop at the first query's
/// leaves the others.
#[test]
fn a_stop_at_the_hit_list_of_a_query_leaves_the_others() {
    watched("blastn a_stop_at_the_hit_list_of_a_query", || {
        let a = fixture_sequence("LC738884.fasta");
        let queries = [part(&a, 0, 2_000), part(&a, 4_000, 2_000)];
        let make = || case(&queries, &[part(&a, 0, 9_000), part(&a, 1_000, 6_000)]);
        let folder = temp_path("blastn_stop_hit_lists");
        for (name, case) in [("-subject", make()), ("-db", make().of_database(&folder))] {
            for threads in [1, 2] {
                let search = search(threads, &[]);
                let [[all, finished]] =
                    times_from_a_stop_at(&search, &case, "hit lists", ["hit lists"]);
                assert!(
                    all > 1 && finished == 1,
                    "{name}, {threads} threads: {finished} of {all} lists"
                );
            }
        }
        let _ = std::fs::remove_dir_all(&folder);
    });
}
