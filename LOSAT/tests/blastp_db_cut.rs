//! blastp's `-db` blocks cut by the database size and the thread count with `LOSAT_X_BPDBCUT`
//! (`src/algorithm/blastp/blast_engine/database/x_db_cut.rs`) on whole searches.
//!
//! The switch is in the strict set (`src/utils/xswitch.rs`, on by default since 2026-10-17; the
//! searches here set it to `0` unless they name it, `PREVIOUS_DEFAULT`), and it acts only where a
//! `-db` search runs its rounds of blocks on the pool (more than one thread). With it on, the
//! blocks of the preliminary stage hold about a quarter of the database's sequence bytes per
//! thread (at least 4 KiB, at most the 1 MiB of the search without it), each starting at the
//! one-thread order's diagonal offset of its first sequence, and the results are merged in ordinal
//! order. These tests compare the reports with the switch off and on (blastp and blastp-fast, one
//! search of all queries and the block search of `LOSAT_X_BPQBLOCK`); the reach rows of the run
//! with the switch on (`LOSAT_X_REACH`, `tests/reach_support`) show that the cut ran (and, at one
//! thread, that the blocks keep 1 MiB). Each task and case runs at one thread count: the thread
//! count sets only the number of blocks (counted in the crate, see `FIXTURE_PSQ_BYTES`), the
//! blocks per round and the number of workers, and the report is written from the merged hit
//! lists whatever the outfmt.
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1411-1413,1553-1554

use std::path::{Path, PathBuf};

use crate::support::{
    fasta, losat, makeblastdb, scratch, LosatCommand, Reach, Run, TempPath, PREVIOUS_DEFAULT,
};

/// A protein database of the fixture's subject proteome (`MejoMJNV.faa`, 124 sequences, about 90 KB
/// of sequence: one block of 1 MiB, about 4 x threads blocks of the cut: 9 at 2 threads, 19 at 4), made with
/// `losat makeblastdb` in a directory of the test (`label`, which no other test uses); returns the
/// directory (removed when the value drops) and the database name.
fn subject_database(label: &str) -> (TempPath, PathBuf) {
    subject_database_with(label, &[])
}

/// `subject_database` with `extra` arguments for `losat makeblastdb` (`-max_file_sz` for volumes).
fn subject_database_with(label: &str, extra: &[&str]) -> (TempPath, PathBuf) {
    let dir = scratch(&format!("losat-bpdbcut-{label}"));
    let name = dir.join("MejoMJNV");
    makeblastdb(&fasta("MejoMJNV.faa"), "prot", &name, extra);
    (dir, name)
}

/// One blastp run of the fixture pair (two related nimavirus proteomes) with `-task task` against
/// the database `db`, with `vars` as its only `LOSAT_*` variables that choose a code path,
/// `BATCH_SIZE` 3000 (several query batches), `extra` arguments and `-outfmt outfmt`.
/// `LOSAT_X_BPQBLOCK` is 0 (one search of all queries) unless `vars` sets it, so that the counts do
/// not depend on the strict set's default. The run is returned whatever its exit code.
fn blastp_any_exit(
    task: &str,
    db: &Path,
    threads: u32,
    vars: &[(&str, &str)],
    extra: &[&str],
    outfmt: &str,
) -> Run {
    blastp_command(task, db, threads, vars, extra, outfmt).run()
}

/// `blastp_any_exit`, which must exit with 0.
fn blastp(
    task: &str,
    db: &Path,
    threads: u32,
    vars: &[(&str, &str)],
    extra: &[&str],
    outfmt: &str,
) -> Run {
    blastp_command(task, db, threads, vars, extra, outfmt).ok()
}

fn blastp_command(
    task: &str,
    db: &Path,
    threads: u32,
    vars: &[(&str, &str)],
    extra: &[&str],
    outfmt: &str,
) -> std::process::Command {
    let mut command = losat();
    command
        .arg("blastp")
        .args(["-task", task])
        .query(fasta("MeenMJNV.faa"))
        .db(db)
        .args(["-evalue", "0.001", "-outfmt", outfmt])
        .threads(threads)
        .args(extra)
        .env("BATCH_SIZE", "3000")
        .env("LOSAT_X_BPQBLOCK", "0")
        .vars(PREVIOUS_DEFAULT)
        .vars(vars);
    command
}

const ON: (&str, &str) = ("LOSAT_X_BPDBCUT", "1");

/// The switch off and on give the same report and standard error, the report of `one_thread` (the
/// same search at one thread without the switch). Returns the reach sides of the run with the
/// switch on (`LOSAT_X_BPDBCUT`: `(the cut ran, the blocks of 1 MiB ran)`) and of
/// `LOSAT_X_BPQBLOCK`.
fn same_reports(
    task: &str,
    db: &Path,
    threads: u32,
    base: &[(&str, &str)],
    extra: &[&str],
    outfmt: &str,
    one_thread: &Run,
) -> ((bool, bool), (bool, bool)) {
    let what = format!("{task} {base:?} {extra:?} threads {threads} outfmt {outfmt}");
    assert!(
        !one_thread.stdout.is_empty(),
        "{what}: the fixture pair has rows"
    );
    let off = blastp(task, db, threads, base, extra, outfmt);
    assert!(
        off.stdout == one_thread.stdout,
        "{what}: the report differs from one thread's without the switch"
    );
    let reach = Reach::new("dbcut");
    let on = blastp(
        task,
        db,
        threads,
        &[base, &[ON, reach.var()]].concat(),
        extra,
        outfmt,
    );
    assert!(
        on.stdout == one_thread.stdout,
        "{what}: the report differs with the switch"
    );
    assert_eq!(on.stderr, off.stderr, "{what}: standard error differs");
    (
        reach.sides("LOSAT_X_BPDBCUT"),
        reach.sides("LOSAT_X_BPQBLOCK"),
    )
}

/// The size of the sequence file (`.psq`) of the fixture database. The in-crate test
/// `fixture_tests` of `src/algorithm/blastp/blast_engine/database/x_db_cut.rs` makes the same
/// database in process and counts the blocks of the cut (several at 2 and 4 threads) on a file
/// of this size.
const FIXTURE_PSQ_BYTES: u64 = 89_564;

// blastp at 2 threads and blastp-fast at 4, one search of all queries.
#[test]
fn search_of_all_queries_reports_with_the_cut_are_the_reports_without_it() {
    let (_dir, db) = subject_database("all");
    assert_eq!(
        std::fs::metadata(db.with_extension("psq")).unwrap().len(),
        FIXTURE_PSQ_BYTES,
        "the cut is several blocks at 2 and 4 threads"
    );
    for (task, threads) in [("blastp", 2u64), ("blastp-fast", 4)] {
        let one_thread = blastp(task, &db, 1, &[], &[], "6");
        let (cut, _) = same_reports(task, &db, threads as u32, &[], &[], "6", &one_thread);
        assert!(
            cut.0,
            "{task} threads {threads}: the cut did not run: {cut:?}"
        );
    }
}

// The block search (`LOSAT_X_BPQBLOCK`, every block of queries a search of the database). Every
// outfmt's search reaches the cut through `database::search_blocks`; outfmt 0 with the cut on runs
// in `pairwise_par.rs`.
#[test]
fn block_search_reports_with_the_cut_are_the_reports_without_it() {
    let (_dir, db) = subject_database("blocks");
    let base = [("LOSAT_X_BPQBLOCK", "1")];
    let one_thread = blastp("blastp-fast", &db, 1, &base, &[], "6");
    let (cut, blocks) = same_reports("blastp-fast", &db, 4, &base, &[], "6", &one_thread);
    assert!(cut.0, "block search: the cut did not run: {cut:?}");
    assert!(
        blocks.0,
        "block search: the block search did not run: {blocks:?}"
    );
}

// At one thread the blocks keep 1 MiB: the run with the switch on takes the reference side (the
// cut's rule does not hold) and writes the report of the run without it.
#[test]
fn the_cut_does_not_act_at_one_thread() {
    let (_dir, db) = subject_database("one");
    let off = blastp("blastp", &db, 1, &[], &[], "6");
    assert!(!off.stdout.is_empty(), "the fixture pair has rows");
    let reach = Reach::new("dbcut-one");
    let on = blastp("blastp", &db, 1, &[ON, reach.var()], &[], "6");
    assert!(
        on.stdout == off.stdout,
        "the report differs with the switch"
    );
    assert_eq!(on.stderr, off.stderr, "standard error differs");
    let sides = reach.sides("LOSAT_X_BPDBCUT");
    assert_eq!(sides, (false, true), "{sides:?}");
}

// A damaged database (its `.psq` cut short by 5000 bytes, past the last 4 KiB page) through the
// command line: the search fails with the error of the one-thread order, so standard error and the
// exit code are the same at one thread and, with the switch off and on, at 4 threads. The unit test
// compares the texts of the errors; this one also pins their type, which the message of the error
// maps to.
#[test]
fn a_damaged_database_fails_with_the_same_error_with_the_cut() {
    let (_dir, db) = subject_database("damaged");
    let psq = db.with_extension("psq");
    let bytes = std::fs::read(&psq).unwrap();
    std::fs::write(&psq, &bytes[..bytes.len() - 5000]).unwrap();
    let one_thread = blastp_any_exit("blastp", &db, 1, &[], &[], "6");
    assert!(
        one_thread.code.is_some_and(|code| code != 0),
        "the damaged database must fail: {:?} {}",
        one_thread.code,
        one_thread.stderr
    );
    assert!(!one_thread.stderr.is_empty());
    for (what, vars) in [("off", vec![]), ("on", vec![ON])] {
        let run = blastp_any_exit("blastp", &db, 4, &vars, &[], "6");
        assert_eq!(run.code, one_thread.code, "{what}: exit code differs");
        assert_eq!(
            run.stderr, one_thread.stderr,
            "{what}: standard error differs from one thread's"
        );
        assert!(run.stdout == one_thread.stdout, "{what}: report differs");
    }
}

// A database of several volumes (`-max_file_sz 20000`) with the real kernel: the cut ends blocks at
// volume ends, and 4 threads with the switch on give one thread's report.
#[test]
fn a_database_of_volumes_reports_with_the_cut_are_the_reports_without_it() {
    let (_dir, db) = subject_database_with("volumes", &["-max_file_sz", "20000"]);
    let volumes = (0..100)
        .take_while(|volume| {
            db.with_file_name(format!("MejoMJNV.{volume:02}.psq"))
                .exists()
        })
        .count();
    assert!(volumes >= 3, "{volumes} volumes");
    let one_thread = blastp("blastp", &db, 1, &[], &[], "6");
    assert!(!one_thread.stdout.is_empty());
    let reach = Reach::new("dbcut-volumes");
    let on = blastp("blastp", &db, 4, &[ON, reach.var()], &[], "6");
    assert!(
        on.stdout == one_thread.stdout,
        "the report differs with the switch"
    );
    let sides = reach.sides("LOSAT_X_BPDBCUT");
    assert!(sides.0, "the cut did not run: {sides:?}");
}
