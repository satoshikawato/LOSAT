//! TBLASTN's `-db` search with each database sequence read where
//! it is searched (`tblastn/x_db_stream.rs`) on a whole run of the binary.
//!
//! The stream graduated on 2026-10-27 (the switch was `LOSAT_X_TBNDBSTREAM`, with a shadow mode
//! that compared every read with a copy of the database; the copy and the shadow are deleted, and
//! the frozen NCBI `-db` fixtures hold the reports). The properties under test are LOSAT's own: the
//! reports of the search at four, eight and sixteen threads are those of the search at one thread,
//! with composition-based statistics (the redo reads its subjects) and without (`-comp_based_stats
//! 0`: the traceback reads them), in one query batch and in several (`BATCH_SIZE`: the plans kept
//! between batches are not read again), on a database of several volumes with ambiguity codes and a
//! subject long enough to be split into units across the threads; the stages that let a subject go
//! after its last match (`LOSAT_X_TBNSTAGEDROP`) give the reports of those that hold it to their
//! end; and a database that cannot be read fails with the same error.

use std::path::{Path, PathBuf};

use crate::support::{losat, makeblastdb, scratch, test_file, LosatCommand, Run};

/// The subjects: the slices of `tslice` (ambiguity codes, an N block) and the MelaMJNV genome
/// (287 kb, a subject of its own volume, split into units at four threads); the queries: the
/// seven of `tslice_q.faa` and the first 20 proteins of PemoMJNVA, so that several queries align
/// with the same subjects.
fn inputs(dir: &Path) -> (String, PathBuf) {
    let mut subjects = std::fs::read(test_file("db_search/tslice.fna")).unwrap();
    subjects.extend_from_slice(&std::fs::read(test_file("fasta/MelaMJNV.fasta")).unwrap());
    let subjects_file = dir.join("subjects.fna");
    std::fs::write(&subjects_file, subjects).unwrap();
    let db = makeblastdb(
        &subjects_file,
        "nucl",
        &dir.join("subjects"),
        &["-max_file_sz", "20000"],
    );
    let mut queries = std::fs::read_to_string(test_file("db_search/tslice_q.faa")).unwrap();
    let proteins = std::fs::read_to_string(test_file("fasta/PemoMJNVA.faa")).unwrap();
    for record in proteins.split_inclusive('>').skip(1).take(20) {
        queries.push('>');
        queries.push_str(record.trim_end_matches('>'));
    }
    let query = dir.join("queries.faa");
    std::fs::write(&query, queries).unwrap();
    (db, query)
}

/// One search of `query` on `db` with `args` at `threads` threads.
fn tblastn(query: &Path, db: &str, args: &[&str], threads: u32, env: &[(&str, &str)]) -> Run {
    losat()
        .arg("tblastn")
        .query(query)
        .db(db)
        .args(args)
        .threads(threads)
        .vars(env)
        .run()
}

#[test]
fn the_reports_do_not_depend_on_the_threads_or_the_query_batches() {
    let dir = scratch("losat-tblastn-db-stream-reports");
    let (db, query) = inputs(&dir);
    for args in [
        &["-outfmt", "6"][..],
        &["-outfmt", "0"][..],
        &["-outfmt", "6", "-comp_based_stats", "0"][..],
    ] {
        let reference = tblastn(&query, &db, args, 1, &[]);
        assert_eq!(reference.code, Some(0), "{args:?}: {}", reference.stderr);
        assert!(
            reference.stdout.split(|&byte| byte == b'\n').count() > 20,
            "{args:?}: too few lines"
        );
        for batch in [None, Some("2000")] {
            let batch_env: Vec<(&str, &str)> =
                batch.map(|b| ("BATCH_SIZE", b)).into_iter().collect();
            for threads in [1, 4, 8, 16] {
                let run = tblastn(&query, &db, args, threads, &batch_env);
                assert!(
                    run == reference,
                    "{args:?} batch {batch:?} {threads} threads"
                );
            }
        }
    }
}

/// `LOSAT_X_TBNSTAGEDROP`: the redo and the traceback of `-comp_based_stats 0` let a subject go
/// after its last match; the reports are those of the stages that hold every subject until they
/// end, at one, four, eight and sixteen threads. The 27 queries align with the same subjects, so
/// most subjects have several matches.
#[test]
fn a_stage_lets_a_subject_go_after_its_last_match_with_the_same_reports() {
    let dir = scratch("losat-tblastn-db-stream-stagedrop");
    let (db, query) = inputs(&dir);
    for args in [
        &["-outfmt", "6"][..],
        &["-outfmt", "6", "-comp_based_stats", "0"][..],
    ] {
        for threads in [1, 4, 8, 16] {
            let held = tblastn(&query, &db, args, threads, &[("LOSAT_X_TBNSTAGEDROP", "0")]);
            assert_eq!(held.code, Some(0), "{}", held.stderr);
            let dropped = tblastn(&query, &db, args, threads, &[]);
            assert!(dropped == held, "{args:?} {threads} threads");
        }
    }
}

/// `LOSAT_X_TBNLOOPFREE`: a thread of the subject flow frees the buffers it kept between subjects
/// when its loop over the chunks ends, and makes new ones for the next query batch, and its block
/// of the sequence file goes with each chunk of subjects (was `LOSAT_X_TBNPLANCUT`). The reports
/// are those of the buffers and blocks kept (`=0`), with composition-based statistics and without:
/// one query batch and several (`BATCH_SIZE` 2000: 6 batches, 5000: 3) searched one after another
/// on one pool at 2 to 8 threads, and at 4 and 8 threads with and without pools of their own.
#[test]
fn buffers_freed_at_the_end_of_a_threads_loop_give_the_same_reports() {
    let dir = scratch("losat-tblastn-db-stream-loop-free");
    let (db, query) = inputs(&dir);
    let batches = [("BATCH_SIZE", "2000")];
    let own_pools_off = [("BATCH_SIZE", "2000"), ("LOSAT_X_TBNOWNPOOLS", "0")];
    let cases: [(u32, &[(&str, &str)]); 9] = [
        (2, &[]),
        (2, &batches),
        (4, &batches),
        (4, &[]),
        (8, &[]),
        (2, &[("BATCH_SIZE", "5000")]),
        (4, &own_pools_off),
        (8, &own_pools_off),
        (8, &[("BATCH_SIZE", "2000")]),
    ];
    for (threads, batch) in cases {
        for args in [
            &["-outfmt", "6"][..],
            &["-outfmt", "6", "-comp_based_stats", "0"],
        ] {
            let run = |off: &[(&str, &str)]| {
                let env: Vec<_> = batch.iter().chain(off).copied().collect();
                tblastn(&query, &db, args, threads, &env)
            };
            let (freed, kept) = (run(&[]), run(&[("LOSAT_X_TBNLOOPFREE", "0")]));
            assert_eq!(freed.code, Some(0), "{}", freed.stderr);
            assert!(!freed.stdout.is_empty());
            assert_eq!(
                freed.stdout, kept.stdout,
                "threads {threads} {args:?} {batch:?}"
            );
        }
    }
}

// local_blast.cpp:177-224 (`CheckInternalData`): NCBI does not search a query batch without a
// valid context, so the sequence file is read by the first batch with one (as
// `tblastn_db_search.rs` `the_sequence_file_is_read_by_the_first_batch_with_a_valid_context`).
// tblastn_app.cpp:275-305,351: LOSAT's refusal of a sequence file shorter than its index says
// comes where NCBI's read error of that batch would, after the reports of the batches before (for
// the first batch, the outfmt 0 prolog) and the batch's reader messages, as TBLASTX's (line RG
// series D, item tbn-unr-fold; before, the run stopped there without the reports of the batches
// before), in outfmt 0, 6 and 7 at 1, 2 and 4 threads (5 and 11: rows db.tbnunr.*).
#[test]
fn an_unreadable_database_fails_the_same_batch_with_the_same_error() {
    let dir = scratch("losat-tblastn-db-stream-unreadable");
    let (db, query) = inputs(&dir);
    // The last volume's sequence file cut short: the index names bytes the file does not hold
    // (LOSAT's refusal, at the first batch with a valid context).
    let last = std::fs::read_dir(&dir)
        .unwrap()
        .map(|entry| entry.unwrap().path())
        .filter(|path| path.to_string_lossy().ends_with(".nsq"))
        .max()
        .unwrap();
    let bytes = std::fs::read(&last).unwrap();
    std::fs::write(&last, &bytes[..bytes.len() / 2]).unwrap();
    let all_x = format!(">xx all X\n{}\n", "X".repeat(32));
    let mut both = all_x.into_bytes();
    both.extend_from_slice(&std::fs::read(&query).unwrap());
    let query = dir.join("xx.faa");
    std::fs::write(&query, both).unwrap();
    let env = [("BATCH_SIZE", "1")];
    for outfmt in ["0", "6", "7"] {
        let args = ["-outfmt", outfmt];
        let one = tblastn(&query, &db, &args, 1, &env);
        assert_eq!(one.code, Some(1), "outfmt {outfmt}: {}", one.stderr);
        // The first batch's warning (no valid context), then the refusal.
        let lines: Vec<&str> = one.stderr.lines().collect();
        assert!(
            lines.len() == 2
                && lines[0].starts_with("Warning: [tblastn] Query_1 xx all X: ")
                && lines[1].contains("passes the end of the file"),
            "outfmt {outfmt}: {}",
            one.stderr
        );
        // The report of the first batch only (NCBI BLAST+ 2.17.0 writes no hit count for a query
        // without a valid context), without the epilog; the two empty lines before the next
        // `Query=` are the next batch's (blast_format.cpp:1491).
        let report = one.text();
        match outfmt {
            "0" => assert!(
                report.matches("Query= ").count() == 1
                    && report.contains("Query= xx all X\n")
                    && report.ends_with("\n\nEffective search space used: 0\n")
                    && !report.contains("Posted date"),
                "{report}"
            ),
            "6" => assert!(report.is_empty(), "{report}"),
            _ => assert!(
                report.starts_with(concat!(
                    "# TBLASTN (LOSAT ",
                    env!("CARGO_PKG_VERSION"),
                    ")\n# Query: xx all X\n# Database: "
                )) && report.lines().count() == 3,
                "{report}"
            ),
        }
        for threads in [2, 4] {
            assert!(
                tblastn(&query, &db, &args, threads, &env) == one,
                "outfmt {outfmt}, {threads} threads"
            );
        }
    }
}

// A sequence longer than a block of the check is a block of its own. The check takes the index and
// the lengths of the sequence files (`common::database::x_check_nucleotide_stores`,
// `SeqDb::check_nucleotide_search_block`), without a read of the sequences.
#[test]
fn a_damaged_sequence_of_its_own_block_fails_or_reports_the_same_at_every_thread_count() {
    let dir = scratch("losat-tblastn-db-stream-damaged");
    let (_, query) = inputs(&dir);
    // The MelaMJNV genome with an ambiguity code every 1000 bases (runs of one, the old format),
    // the last sequence and alone in its volume.
    let mut letters: Vec<u8> = std::fs::read_to_string(test_file("fasta/MelaMJNV.fasta"))
        .unwrap()
        .lines()
        .filter(|line| !line.starts_with('>'))
        .flat_map(|line| line.trim().bytes())
        .collect();
    let runs = (500..letters.len()).step_by(1000).count();
    for at in (500..letters.len()).step_by(1000) {
        letters[at] = b"NRYKMSWBDHV"[at / 1000 % 11];
    }
    let mut subjects = std::fs::read(test_file("db_search/tslice.fna")).unwrap();
    subjects.extend_from_slice(b">mela_amb MelaMJNV with ambiguity codes\n");
    for line in letters.chunks(80) {
        subjects.extend_from_slice(line);
        subjects.push(b'\n');
    }
    let subjects_file = dir.join("subjects_amb.fna");
    std::fs::write(&subjects_file, subjects).unwrap();
    let db = makeblastdb(
        &subjects_file,
        "nucl",
        &dir.join("subjects_amb"),
        &["-max_file_sz", "20000"],
    );
    let last = std::fs::read_dir(&dir)
        .unwrap()
        .map(|entry| entry.unwrap().path())
        .filter(|path| {
            let name = path.to_string_lossy();
            name.contains("subjects_amb.") && name.ends_with(".nsq")
        })
        .max()
        .unwrap();
    let original = std::fs::read(&last).unwrap();
    // The sentinel byte, the 2-bit data, then the ambiguity data: a count word and a word per run.
    let ambiguity = 1 + letters.len() / 4 + 1;
    assert_eq!(original.len(), ambiguity + 4 + 4 * runs, "one sequence");
    let count =
        |bytes: &[u8]| u32::from_be_bytes(bytes[ambiguity..ambiguity + 4].try_into().unwrap());
    assert_eq!(count(&original) as usize, runs);
    let mut long_count = original.clone();
    long_count[ambiguity..ambiguity + 4].copy_from_slice(&(count(&original) + 100).to_be_bytes());
    let long_count_again = long_count.clone();
    let mut remainder = original.clone();
    remainder[ambiguity - 1] ^= 1;
    let all_x = format!(">xx all X\n{}\n", "X".repeat(32));
    let mut both = all_x.into_bytes();
    both.extend_from_slice(&std::fs::read(&query).unwrap());
    let query = dir.join("xx.faa");
    std::fs::write(&query, both).unwrap();
    let env = [("BATCH_SIZE", "1")];
    for (what, bytes, error) in [
        (
            "count past the end",
            long_count,
            Some("the ambiguity data of database sequence 5 cannot be read"),
        ),
        ("remainder", remainder, None),
        (
            // Dropping ~12 bytes stays inside the last 4 KiB page, so NCBI reads zero-filled
            // trailing ambiguity words and completes without error.
            "cut in the ambiguity data",
            original[..ambiguity + 8].to_vec(),
            None,
        ),
        (
            "cut in the 2-bit data",
            original[..ambiguity / 2].to_vec(),
            Some("passes the end of the file"),
        ),
    ] {
        std::fs::write(&last, bytes).unwrap();
        let copy = tblastn(&query, &db, &[], 1, &env);
        match error {
            Some(error) => {
                assert_ne!(copy.code, Some(0), "{what}: {}", copy.stderr);
                assert!(copy.stderr.contains(error), "{what}: {}", copy.stderr);
            }
            None => {
                assert_eq!(copy.code, Some(0), "{what}: {}", copy.stderr);
                assert!(!copy.stdout.is_empty(), "{what}");
            }
        }
        for threads in [2, 4] {
            assert!(
                tblastn(&query, &db, &[], threads, &env) == copy,
                "{what}: {threads} threads"
            );
        }
    }
    // The count past the end through an alias whose range leaves OID 0 out (line DBID ordnum):
    // the damaged sequence is the fifth searched (rank 4), and both the refusal and the reader's
    // message in it name its OID 5.
    std::fs::write(&last, &long_count_again).unwrap();
    let alias = dir.join("subjects_amb_r.nal");
    std::fs::write(
        &alias,
        "TITLE subjects_amb_r\nDBLIST subjects_amb\nFIRST_OID 2\nLAST_OID 6\n",
    )
    .unwrap();
    let restricted = dir.join("subjects_amb_r").to_str().unwrap().to_string();
    let refused = tblastn(&query, &restricted, &[], 1, &env);
    assert_ne!(refused.code, Some(0), "{}", refused.stderr);
    assert!(
        refused
            .stderr
            .contains("the ambiguity data of database sequence 5 cannot be read (")
            && refused.stderr.contains(": sequence 5: ")
            && !refused.stderr.contains("sequence 4"),
        "{}",
        refused.stderr
    );
}
