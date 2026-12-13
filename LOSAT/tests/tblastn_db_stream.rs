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
//! end; a database that cannot be read fails with the same error; the run reports one thread pool
//! (`LOSAT_WASI_THREADS_DEBUG=1`), from the check of the database to the last batch; and a thread
//! count that the run refuses is refused before the database is read.

use std::path::{Path, PathBuf};
use std::process::Command;

fn fasta(name: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests")
        .join(name)
}

/// The binary with no `LOSAT_*` variable that chooses a code path, then `env`.
/// `LOSAT_BLASTX_WORKER_LOG` stays: a binary built with the `blastx-worker-probe` feature
/// (`cargo test --all-features`, as in CI) needs that file name as soon as a search has more than
/// one thread, and it selects nothing.
fn losat(env: &[(&str, &str)]) -> Command {
    let mut command = Command::new(env!("CARGO_BIN_EXE_losat"));
    for (name, _) in std::env::vars_os() {
        if name.to_string_lossy().starts_with("LOSAT_") && name != "LOSAT_BLASTX_WORKER_LOG" {
            command.env_remove(name);
        }
    }
    command.env_remove("BATCH_SIZE");
    command.envs(env.iter().copied());
    command
}

/// A temporary directory of this test.
fn temp_dir(tag: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!(
        "losat-tblastn-db-stream-{tag}-{}",
        std::process::id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    dir
}

/// The database of `fasta_file` made by `losat makeblastdb` in `dir` under `name`, in volumes of at
/// most `max_file_sz` bytes.
fn makedb(dir: &Path, fasta_file: &Path, name: &str, max_file_sz: &str) -> String {
    let db = dir.join(name).to_str().unwrap().to_string();
    let output = losat(&[])
        .arg("makeblastdb")
        .arg("-in")
        .arg(fasta_file)
        .args(["-dbtype", "nucl", "-out", &db, "-max_file_sz", max_file_sz])
        .output()
        .expect("run LOSAT makeblastdb");
    assert!(
        output.status.success(),
        "makeblastdb: {}",
        String::from_utf8_lossy(&output.stderr)
    );
    db
}

/// The subjects: the slices of `tslice` (ambiguity codes, an N block) and the MelaMJNV genome
/// (287 kb, a subject of its own volume, split into units at four threads); the queries: the
/// seven of `tslice_q.faa` and the first 20 proteins of PemoMJNVA, so that several queries align
/// with the same subjects.
fn inputs(dir: &Path) -> (String, PathBuf) {
    let mut subjects = std::fs::read(fasta("db_search/tslice.fna")).unwrap();
    subjects.extend_from_slice(&std::fs::read(fasta("fasta/MelaMJNV.fasta")).unwrap());
    let subjects_file = dir.join("subjects.fna");
    std::fs::write(&subjects_file, subjects).unwrap();
    let db = makedb(dir, &subjects_file, "subjects", "20000");
    let mut queries = std::fs::read_to_string(fasta("db_search/tslice_q.faa")).unwrap();
    let proteins = std::fs::read_to_string(fasta("fasta/PemoMJNVA.faa")).unwrap();
    for record in proteins.split_inclusive('>').skip(1).take(20) {
        queries.push('>');
        queries.push_str(record.trim_end_matches('>'));
    }
    let query = dir.join("queries.faa");
    std::fs::write(&query, queries).unwrap();
    (db, query)
}

/// One search of `query` on `db` with `args` at `threads` threads; returns the exit status, the
/// report and the standard error.
fn tblastn(
    query: &Path,
    db: &str,
    args: &[&str],
    threads: u32,
    env: &[(&str, &str)],
) -> (Option<i32>, Vec<u8>, String) {
    let output = losat(env)
        .arg("tblastn")
        .arg("-query")
        .arg(query)
        .args(["-db", db])
        .args(args)
        .args(["-num_threads", &threads.to_string()])
        .output()
        .expect("run LOSAT");
    (
        output.status.code(),
        output.stdout,
        String::from_utf8_lossy(&output.stderr).into_owned(),
    )
}

#[test]
fn the_reports_do_not_depend_on_the_threads_or_the_query_batches() {
    let dir = temp_dir("reports");
    let (db, query) = inputs(&dir);
    for args in [
        &["-outfmt", "6"][..],
        &["-outfmt", "0"][..],
        &["-outfmt", "6", "-comp_based_stats", "0"][..],
    ] {
        let reference = tblastn(&query, &db, args, 1, &[]);
        assert_eq!(reference.0, Some(0), "{args:?}: {}", reference.2);
        assert!(
            reference.1.split(|&byte| byte == b'\n').count() > 20,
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
    std::fs::remove_dir_all(&dir).unwrap();
}

/// `LOSAT_X_TBNSTAGEDROP`: the redo and the traceback of `-comp_based_stats 0` let a subject go
/// after its last match; the reports are those of the stages that hold every subject until they
/// end, at one, four, eight and sixteen threads. The 27 queries align with the same subjects, so
/// most subjects have several matches.
#[test]
fn a_stage_lets_a_subject_go_after_its_last_match_with_the_same_reports() {
    let dir = temp_dir("stagedrop");
    let (db, query) = inputs(&dir);
    for args in [
        &["-outfmt", "6"][..],
        &["-outfmt", "6", "-comp_based_stats", "0"][..],
    ] {
        for threads in [1, 4, 8, 16] {
            let held = tblastn(&query, &db, args, threads, &[("LOSAT_X_TBNSTAGEDROP", "0")]);
            assert_eq!(held.0, Some(0), "{}", held.2);
            let dropped = tblastn(&query, &db, args, threads, &[]);
            assert!(dropped == held, "{args:?} {threads} threads");
        }
    }
    std::fs::remove_dir_all(&dir).unwrap();
}

/// `LOSAT_X_TBNPLANCUT`: a thread's block goes with its chunk of subjects; the reports are those
/// of the block kept to the next read, in one query batch and in several, with composition-based
/// statistics and without.
#[test]
fn a_block_that_goes_with_its_chunk_gives_the_same_reports() {
    let dir = temp_dir("plan-chunk");
    let (db, query) = inputs(&dir);
    for threads in [2, 4, 8] {
        for args in [
            &["-outfmt", "6"][..],
            &["-outfmt", "6", "-comp_based_stats", "0"],
        ] {
            for batch in [&[][..], &[("BATCH_SIZE", "2000")]] {
                let run = |off: &[(&str, &str)]| {
                    let env: Vec<_> = batch.iter().chain(off).copied().collect();
                    tblastn(&query, &db, args, threads, &env)
                };
                let (gone, kept) = (run(&[]), run(&[("LOSAT_X_TBNPLANCUT", "0")]));
                assert_eq!(gone.0, Some(0), "{}", gone.2);
                assert!(!gone.1.is_empty());
                assert_eq!(gone.1, kept.1, "threads {threads} {args:?} {batch:?}");
            }
        }
    }
    std::fs::remove_dir_all(&dir).unwrap();
}

/// `LOSAT_X_TBNLOOPFREE`: a thread frees the buffers it kept between subjects when its loop over
/// the chunks ends, and makes new ones for the next query batch; the reports are those of the
/// buffers kept to the next batch, with composition-based statistics and without: one query batch,
/// batches searched one after another on one pool (2 threads with 3 batches; 4 and 8 threads with
/// 6 batches and no pools of their own), and batches on pools of their own (8 threads).
#[test]
fn buffers_freed_at_the_end_of_a_threads_loop_give_the_same_reports() {
    let dir = temp_dir("loop-free");
    let (db, query) = inputs(&dir);
    let own_pools_off = [("BATCH_SIZE", "2000"), ("LOSAT_X_TBNOWNPOOLS", "0")];
    let cases: [(u32, &[(&str, &str)]); 7] = [
        (2, &[]),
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
            assert_eq!(freed.0, Some(0), "{}", freed.2);
            assert!(!freed.1.is_empty());
            assert_eq!(freed.1, kept.1, "threads {threads} {args:?} {batch:?}");
        }
    }
    std::fs::remove_dir_all(&dir).unwrap();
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
    let dir = temp_dir("unreadable");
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
        assert_eq!(one.0, Some(1), "outfmt {outfmt}: {}", one.2);
        // The first batch's warning (no valid context), then the refusal.
        let lines: Vec<&str> = one.2.lines().collect();
        assert!(
            lines.len() == 2
                && lines[0].starts_with("Warning: [tblastn] Query_1 xx all X: ")
                && lines[1].contains("passes the end of the file"),
            "outfmt {outfmt}: {}",
            one.2
        );
        // The report of the first batch only (NCBI BLAST+ 2.17.0 writes no hit count for a query
        // without a valid context), without the epilog; the two empty lines before the next
        // `Query=` are the next batch's (blast_format.cpp:1491).
        let report = String::from_utf8_lossy(&one.1);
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
                report.starts_with("# TBLASTN (LOSAT 0.2.0)\n# Query: xx all X\n# Database: ")
                    && report.lines().count() == 3,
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
    std::fs::remove_dir_all(&dir).unwrap();
}

// A sequence longer than a block of the check is a block of its own, which the check reads without
// its 2-bit data (`common::database::x_check_nucleotide_stores`, `SeqDb::x_nucleotide_check`): only
// the last 2-bit byte and the ambiguity data.
#[test]
fn a_damaged_sequence_of_its_own_block_fails_or_reports_the_same_at_every_thread_count() {
    let dir = temp_dir("damaged");
    let (_, query) = inputs(&dir);
    // The MelaMJNV genome with an ambiguity code every 1000 bases (runs of one, the old format),
    // the last sequence and alone in its volume.
    let mut letters: Vec<u8> = std::fs::read_to_string(fasta("fasta/MelaMJNV.fasta"))
        .unwrap()
        .lines()
        .filter(|line| !line.starts_with('>'))
        .flat_map(|line| line.trim().bytes())
        .collect();
    let runs = (500..letters.len()).step_by(1000).count();
    for at in (500..letters.len()).step_by(1000) {
        letters[at] = b"NRYKMSWBDHV"[at / 1000 % 11];
    }
    let mut subjects = std::fs::read(fasta("db_search/tslice.fna")).unwrap();
    subjects.extend_from_slice(b">mela_amb MelaMJNV with ambiguity codes\n");
    for line in letters.chunks(80) {
        subjects.extend_from_slice(line);
        subjects.push(b'\n');
    }
    let subjects_file = dir.join("subjects_amb.fna");
    std::fs::write(&subjects_file, subjects).unwrap();
    let db = makedb(&dir, &subjects_file, "subjects_amb", "20000");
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
                assert_ne!(copy.0, Some(0), "{what}: {}", copy.2);
                assert!(copy.2.contains(error), "{what}: {}", copy.2);
            }
            None => {
                assert_eq!(copy.0, Some(0), "{what}: {}", copy.2);
                assert!(!copy.1.is_empty(), "{what}");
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
    assert_ne!(refused.0, Some(0), "{}", refused.2);
    assert!(
        refused
            .2
            .contains("the ambiguity data of database sequence 5 cannot be read (")
            && refused.2.contains(": sequence 5: ")
            && !refused.2.contains("sequence 4"),
        "{}",
        refused.2
    );
    std::fs::remove_dir_all(&dir).unwrap();
}

/// The `[losat-thread-pool]` lines of a run's standard error (`LOSAT_WASI_THREADS_DEBUG=1`): one
/// for each pool that the run starts, or for each search of one thread.
fn pool_lines(stderr: &str) -> Vec<&str> {
    stderr
        .lines()
        .filter(|line| line.starts_with("[losat-thread-pool] "))
        .collect()
}

/// The standard error of a run without its lines of `LOSAT_WASI_THREADS_DEBUG=1`.
fn without_thread_lines(stderr: &str) -> Vec<&str> {
    stderr
        .lines()
        .filter(|line| !line.starts_with("[losat-thread-"))
        .collect()
}

/// The pool line of a TBLASTN run of `threads` threads, with the fields of dev's (the line of a
/// search of one thread names no pool).
fn pool_line(threads: u32) -> String {
    let pool = if threads > 1 { threads } else { 0 };
    format!(
        "[losat-thread-pool] program=tblastn requested_threads={threads} pool_threads={pool} \
         caller_participates={} measured_activity=null",
        threads > 1
    )
}

// No NCBI counterpart (LOSAT's diagnostics): a `-db` search runs on one pool from the check of its
// database to its last batch (`utils::threading::with_run_pool` in `tblastn_app::search`), so with
// `LOSAT_WASI_THREADS_DEBUG=1` it reports one pool line with dev's fields at 1, 2 and 4 threads,
// and the variable changes neither the report, nor the exit status, nor the other lines of the
// standard error. Where dev started a pool for each batch (a damaged database whose batches are
// searched one by one: the first batch, without a valid context, then the batch that fails),
// it reports one at 2 and 4 threads where dev reported two; at one thread no pool is started and
// each search reports its line, as dev's. An empty query file ends the run before the search
// (`Query is Empty!`): no pool line, as dev.
#[test]
fn a_db_search_reports_one_pool_from_its_check_to_its_last_batch() {
    let dir = temp_dir("one-pool");
    let (db, query) = inputs(&dir);
    let debug = ("LOSAT_WASI_THREADS_DEBUG", "1");
    let args = ["-outfmt", "6"];
    let slices = fasta("db_search/tslice_q.faa");
    for threads in [1, 2, 4] {
        let plain = tblastn(&slices, &db, &args, threads, &[]);
        assert_eq!(plain.0, Some(0), "{threads} threads: {}", plain.2);
        assert!(!plain.1.is_empty(), "{threads} threads");
        let debugged = tblastn(&slices, &db, &args, threads, &[debug]);
        assert!(
            (debugged.0, &debugged.1) == (plain.0, &plain.1)
                && without_thread_lines(&debugged.2) == without_thread_lines(&plain.2),
            "{threads} threads: {}",
            debugged.2
        );
        assert_eq!(
            pool_lines(&debugged.2),
            [pool_line(threads)],
            "{threads} threads"
        );
    }
    // The last volume's sequence file cut short (as `an_unreadable_database_fails_the_same_batch_
    // with_the_same_error`), a first batch without a valid context, batches of one query.
    let last = std::fs::read_dir(&dir)
        .unwrap()
        .map(|entry| entry.unwrap().path())
        .filter(|path| path.to_string_lossy().ends_with(".nsq"))
        .max()
        .unwrap();
    let bytes = std::fs::read(&last).unwrap();
    std::fs::write(&last, &bytes[..bytes.len() / 2]).unwrap();
    let mut both = format!(">xx all X\n{}\n", "X".repeat(32)).into_bytes();
    both.extend_from_slice(&std::fs::read(&query).unwrap());
    let query = dir.join("xx.faa");
    std::fs::write(&query, both).unwrap();
    let batches = ("BATCH_SIZE", "1");
    for threads in [1, 2, 4] {
        let plain = tblastn(&query, &db, &args, threads, &[batches]);
        assert_eq!(plain.0, Some(1), "damaged, {threads} threads: {}", plain.2);
        let debugged = tblastn(&query, &db, &args, threads, &[batches, debug]);
        assert!(
            (debugged.0, &debugged.1) == (plain.0, &plain.1)
                && without_thread_lines(&debugged.2) == without_thread_lines(&plain.2),
            "damaged, {threads} threads: {}",
            debugged.2
        );
        let lines = if threads == 1 { 2 } else { 1 };
        assert_eq!(
            pool_lines(&debugged.2),
            vec![pool_line(threads); lines],
            "damaged, {threads} threads"
        );
    }
    let empty = dir.join("empty.faa");
    std::fs::write(&empty, b"").unwrap();
    for threads in [1, 4] {
        assert_eq!(
            tblastn(&empty, &db, &args, threads, &[debug]),
            (
                Some(0),
                Vec::new(),
                "Warning: [tblastn] Query is Empty!\n".to_string()
            ),
            "empty query file, {threads} threads"
        );
    }
    std::fs::remove_dir_all(&dir).unwrap();
}

// LOSAT's refusals of a thread count (`utils::threading::validate_threads`, before any thread is
// made and before the database is read): above Rayon's maximum (65,535 threads on 64-bit targets)
// and over `LOSAT_WASI_THREAD_CAP`, with a damaged database, the standard output, the standard
// error and the exit status are dev's (observed with dev 00377569). A count that the validation
// lets through and the system cannot start (Rayon's maximum itself) is not run: it would start
// tens of thousands of threads.
#[test]
fn a_thread_count_the_run_refuses_is_refused_before_the_damaged_database() {
    let dir = temp_dir("refused-threads");
    let (db, query) = inputs(&dir);
    let last = std::fs::read_dir(&dir)
        .unwrap()
        .map(|entry| entry.unwrap().path())
        .filter(|path| path.to_string_lossy().ends_with(".nsq"))
        .max()
        .unwrap();
    let bytes = std::fs::read(&last).unwrap();
    std::fs::write(&last, &bytes[..bytes.len() / 2]).unwrap();
    let mut both = format!(">xx all X\n{}\n", "X".repeat(32)).into_bytes();
    both.extend_from_slice(&std::fs::read(&query).unwrap());
    let query = dir.join("xx.faa");
    std::fs::write(&query, both).unwrap();
    for (threads, env, error) in [
        (
            65_536,
            &[("BATCH_SIZE", "1")][..],
            "Error: requested 65536 threads exceeds Rayon maximum 65535, which is not supported by \
             LOSAT\n",
        ),
        (
            4,
            &[("BATCH_SIZE", "1"), ("LOSAT_WASI_THREAD_CAP", "2")][..],
            "Error: requested 4 threads exceeds LOSAT_WASI_THREAD_CAP=2\n",
        ),
    ] {
        assert_eq!(
            tblastn(&query, &db, &["-outfmt", "6"], threads, env),
            (Some(1), Vec::new(), error.to_string()),
            "{threads} threads {env:?}"
        );
    }
    std::fs::remove_dir_all(&dir).unwrap();
}
