//! blastp's parallel `-subject` loop in runs of subjects with `LOSAT_X_BPSUBJRUN`
//! (`src/algorithm/blastp/blast_engine/x_subject_runs.rs`) on whole searches.
//!
//! The switch is in the strict set (`src/utils/xswitch.rs`): it is on by default, `LOSAT_X_BPSUBJRUN=0`
//! turns it off. It acts only where the
//! subjects of a `-subject` search are searched on the pool (more than one thread and more than
//! one subject). With it on, the subjects are cut into runs of
//! consecutive subjects, each run searched with one diagonal table that is filled once, at the
//! one-thread order's offset of the run's first subject. These tests compare the reports with the
//! switch off (`LOSAT_X_BPSUBJRUN=0`) and on (the default; blastp and blastp-fast, one hit and two
//! hits, the block search of `LOSAT_X_BPQBLOCK`); the reach rows of the run with the switch on
//! (`LOSAT_X_REACH`, `tests/reach_support`) show that the path ran (and, at one thread and on
//! `-db`, that it did not). Each kernel and case runs at one thread count: the runs are cut by the
//! subjects' lengths and the thread count only, and the unit tests of `x_subject_runs.rs` cut them
//! at several thread counts and check each later subject's offset and table.
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_extend.c:166-172

use std::ffi::OsStr;
use std::path::PathBuf;

use crate::support::{
    fasta, losat, makeblastdb, record_texts, scratch, LosatCommand, Reach, Run, TempPath,
};

/// The subjects of the fixture's subject proteome (`MejoMJNV.faa`).
const SUBJECTS: u64 = 124;

/// One blastp run of the fixture pair (two related nimavirus proteomes) with `-task task`,
/// against `subject` (`-subject FILE` or `-db NAME`), with `vars` as its only `LOSAT_*` variables
/// that choose a code path, `BATCH_SIZE` 3000 (several query batches), `extra` arguments and
/// `-outfmt outfmt`. `LOSAT_X_BPQBLOCK` is 0 (one search of all queries) unless `vars` sets it, so
/// that the searches do not depend on the strict set's default. The run must exit with 0.
fn blastp(
    task: &str,
    subject: &[&OsStr],
    threads: u32,
    vars: &[(&str, &str)],
    extra: &[&str],
    outfmt: &str,
) -> Run {
    losat()
        .arg("blastp")
        .args(["-task", task])
        .query(fasta("MeenMJNV.faa"))
        .args(subject)
        .args(["-evalue", "0.001", "-outfmt", outfmt])
        .threads(threads)
        .args(extra)
        .env("BATCH_SIZE", "3000")
        .env("LOSAT_X_BPQBLOCK", "0")
        .vars(vars)
        .ok()
}

fn subject_file() -> PathBuf {
    fasta("MejoMJNV.faa")
}

const OFF: (&str, &str) = ("LOSAT_X_BPSUBJRUN", "0");

/// The switch off and on (the default: the switch is in the strict set) give the same report;
/// returns the reach rows of the run with the switch on (`LOSAT_X_BPSUBJRUN`).
fn same_reports(
    task: &str,
    subject: &[&OsStr],
    threads: u32,
    base: &[(&str, &str)],
    extra: &[&str],
    outfmt: &str,
) -> Reach {
    let what = format!("{task} {base:?} {extra:?} threads {threads} outfmt {outfmt}");
    let off = blastp(
        task,
        subject,
        threads,
        &[base, &[OFF]].concat(),
        extra,
        outfmt,
    );
    assert!(!off.stdout.is_empty(), "{what}: the fixture pair has rows");
    let reach = Reach::new("subject_runs");
    let on = blastp(
        task,
        subject,
        threads,
        &[base, &[reach.var()]].concat(),
        extra,
        outfmt,
    );
    assert!(
        on.stdout == off.stdout,
        "{what}: the report differs with the switch"
    );
    reach
}

/// The runs of the switch were searched (its new side, not the one-thread loop's).
fn assert_engaged(reach: &Reach, what: &str) {
    let sides = reach.sides("LOSAT_X_BPSUBJRUN");
    assert!(sides.0, "{what}: the runs were not searched: {sides:?}");
}

// blastp and blastp-fast, the fused loops (the default; blastp-fast with the reference compressed
// table under `LOSAT_X_BPCLUT=0` and with the flat table of `LOSAT_X_BPCLUT` by default): one
// search of all queries, run by the switch, each kernel at 2 or 4 threads.
#[test]
fn search_of_all_queries_reports_with_the_switch_are_the_reports_without_it() {
    let subject = subject_file();
    let subject = [OsStr::new("-subject"), subject.as_os_str()];
    for (task, kernel, base, threads) in [
        ("blastp", "fused", &[][..], 4),
        (
            "blastp-fast",
            "reference table",
            &[("LOSAT_X_BPCLUT", "0")][..],
            4,
        ),
        ("blastp-fast", "flat table", &[][..], 2),
    ] {
        let reach = same_reports(task, &subject, threads, base, &[], "6");
        assert_engaged(&reach, &format!("{task} {kernel} threads {threads}"));
    }
}

// One hit (`-window_size 0`, the one-hit loop of `blastp_for_each_offset_pair`; the fused loop
// does not act at window 0): an entry left by an earlier subject of a run reads as a cleared one
// there too (`diff >= 0`).
#[test]
fn one_hit_reports_with_the_switch_are_the_reports_without_it() {
    let subject = subject_file();
    let subject = [OsStr::new("-subject"), subject.as_os_str()];
    let reach = same_reports("blastp", &subject, 3, &[], &["-window_size", "0"], "6");
    assert_engaged(&reach, "one hit");
}

// The block search (`LOSAT_X_BPQBLOCK`, every block a search of all subjects). A report that is
// not written in blocks is one search of all queries, as in the tests above.
#[test]
fn block_search_reports_with_the_switch_are_the_reports_without_it() {
    let subject = subject_file();
    let subject = [OsStr::new("-subject"), subject.as_os_str()];
    let base = [("LOSAT_X_BPQBLOCK", "1")];
    let reach = same_reports("blastp", &subject, 4, &base, &[], "6");
    assert!(
        reach.sides("LOSAT_X_BPQBLOCK").0,
        "the block search did not run"
    );
    assert_engaged(&reach, "block search");
}

// `-window_size 10000000`: each subject moves the diagonal offset by its length and 10,000,000, so
// the offset passes INT4_MAX / 4 twice in the fixture's subjects (after the 54th and the 108th
// subject; at 2 threads both inside runs). `finish_subject` (`Blast_ExtendWordExit`) puts it back
// to the window and clears the table inside the run, and the later subjects of the run start from
// there as in the one-thread loop. Each run allocates a diagonal table of 64 MiB.
#[test]
fn the_int4_max_quarter_reset_inside_a_run_gives_the_reports_without_the_switch() {
    let subject = subject_file();
    let subject = [OsStr::new("-subject"), subject.as_os_str()];
    let reach = same_reports(
        "blastp",
        &subject,
        2,
        &[],
        &["-window_size", "10000000"],
        "6",
    );
    assert_engaged(&reach, "window 10000000");
}

/// The fixture's subject proteome with a record without letters before its 61st record, in a file
/// of the test; returns the directory that holds the file, and its path.
fn subject_file_with_an_empty_record() -> (TempPath, PathBuf) {
    let mut texts = record_texts(&subject_file());
    assert_eq!(texts.len(), SUBJECTS as usize);
    texts.insert(60, ">empty_record\n".to_owned());
    let dir = scratch("losat-bpsubjrun-empty");
    let path = dir.join("subjects.faa");
    std::fs::write(&path, texts.concat()).unwrap();
    (dir, path)
}

// A subject without letters (NCBI's warning, not searched, the diagonal offset not moved) inside a
// run: at 2 threads the record at index 60 falls in the run of indices 55..67 (the cut depends only
// on the lengths and the thread count).
#[test]
fn a_subject_without_letters_inside_a_run_gives_the_reports_without_the_switch() {
    let (_dir, path) = subject_file_with_an_empty_record();
    let subject = [OsStr::new("-subject"), path.as_os_str()];
    let reach = same_reports("blastp", &subject, 2, &[], &[], "6");
    assert_engaged(&reach, "empty record");
}

/// A protein database of the subject proteome, made with `losat makeblastdb` in a directory of the
/// test; returns the directory, which holds the database, and the database name.
fn subject_database() -> (TempPath, String) {
    let dir = scratch("losat-bpsubjrun-db");
    let name = makeblastdb(&subject_file(), "prot", &dir.join("MejoMJNV"), &[]);
    (dir, name)
}

// Where the subjects are not searched on the pool (one thread; a database, whose blocks are
// searched with one table each already), the switch does not act: the run with the switch on
// takes no new side (`LOSAT_X_REACH`). The one-thread `-subject` loop marks the reference side
// (the run went through the switch's decision); the `-db` search marks none.
#[test]
fn the_switch_does_not_act_at_one_thread_or_on_a_database() {
    let subject = subject_file();
    let subject = [OsStr::new("-subject"), subject.as_os_str()];
    let (_dir, database) = subject_database();
    let db = [OsStr::new("-db"), OsStr::new(&database)];
    for (subject, threads) in [(&subject, 1), (&db, 4)] {
        let reach = Reach::new("subject_runs_none");
        let run = blastp("blastp", subject, threads, &[reach.var()], &[], "6");
        assert!(
            !run.stdout.is_empty(),
            "threads {threads}: the fixture pair has rows"
        );
        let sides = reach.sides("LOSAT_X_BPSUBJRUN");
        let want = if threads == 1 {
            (false, true)
        } else {
            (false, false)
        };
        assert_eq!(sides, want, "threads {threads}: the runs were searched?");
    }
}
