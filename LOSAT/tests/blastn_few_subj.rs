//! A `-subject` search whose longest 5 Mb work unit is a large part of its letters, and a subject
//! batch whose longest chunk is, searched one at a time on the whole pool (`LOSAT_X_BNFEWSUBJ`,
//! `src/algorithm/blastn/blast_engine/x_few_subj.rs`), on whole searches.
//!
//! The switch is in the strict set (on unless it is `0`). It chooses between two LOSAT shapes of
//! the search with the same result: the subjects (or the chunks of a batch) one at a time, each
//! with the subject scan in strips (PAIRPAR, `LOSAT_X_PAIRPARDISC`,
//! `LOSAT_X_PAIRPARDISCARR`) on the pool, or the subjects (the chunks) as tasks of the pool, where
//! dc-megablast runs the strips stage on the task's thread (`LOSAT_X_BNDCONE`) and the other tasks
//! none. So
//! the property under test is that the report does not depend on it or on the thread count: the
//! search with the switch at 2, 3 and 4 threads gives the bytes of the search at one thread and of
//! the search without it. With `LOSAT_TIMING` the strips report how many chunks they took and how
//! many of them were folded in partitions on the pool (`merges=`; `LOSAT_X_REACH` for the diagonal
//! array, which has no partitions), which shows which shape ran: the rule needs the longest unit's letters times the strips' speed-up at
//! the thread count to be more than all the letters (two subjects of about 300 kb each: 4 threads
//! or more; a record of 5.2 Mb, whose second chunk is short: 2 threads or more), with or without
//! lowercase masks (`-lcase_masking`: the strips cover a masked chunk's scan ranges). That those
//! bytes equal NCBI's is the business of the fixtures (`tests/blastn_regression_fixtures.py`).
//!
//! The query is LC738874 (287 kb, longer than 8000 letters: the strips take the diagonal hash),
//! and 3,000 letters of it for the diagonal array. The subjects are LC738868 and LC738869 (two
//! records), and one record of 5.2 Mb (LC738868, pseudo-random bases, LC738869, pseudo-random
//! bases: two chunks of `MAX_DBSEQ_LEN`), written per call.

use std::path::{Path, PathBuf};
use std::process::Command;

mod reach_support;
mod temp_support;
use temp_support::TempFile;

const OFF: (&str, &str) = ("LOSAT_X_BNFEWSUBJ", "0");
const TIMING: (&str, &str) = ("LOSAT_TIMING", "1");
const STATS: (&str, &str) = ("LOSAT_X_STATS", "1");

fn fasta(name: &str) -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/fasta")
        .join(name)
}

fn letters(name: &str) -> String {
    std::fs::read_to_string(fasta(name))
        .unwrap()
        .lines()
        .filter(|line| !line.starts_with('>'))
        .collect()
}

/// A FASTA file of `records` (name, letters) in a directory of its own (tests of this binary run in
/// parallel), removed with the file when the value is dropped (kept when the test panics).
fn subject_file(records: &[(&str, String)]) -> TempFile {
    let path = TempFile::keep_on_failure("losat-blastn-few-subj", "subject.fasta");
    let mut text = String::new();
    for (name, letters) in records {
        text.push('>');
        text.push_str(name);
        text.push('\n');
        for line in letters.as_bytes().chunks(80) {
            text.push_str(std::str::from_utf8(line).unwrap());
            text.push('\n');
        }
    }
    std::fs::write(&path, text).unwrap();
    path
}

/// LC738868 and LC738869, two records of one 5 Mb unit each.
fn two_subjects() -> TempFile {
    subject_file(&[
        ("LC738868", letters("LC738868.fasta")),
        ("LC738869", letters("LC738869.fasta")),
    ])
}

/// One record of 5,200,000 letters (two chunks): LC738868, pseudo-random bases, LC738869,
/// pseudo-random bases.
fn long_subject() -> TempFile {
    let (first, second) = (letters("LC738868.fasta"), letters("LC738869.fasta"));
    let filler = 5_200_000 - first.len() - second.len();
    let mut state: u32 = 12345;
    let mut random = (0..filler).map(|_| {
        state = state.wrapping_mul(1_103_515_245).wrapping_add(12345) & 0x7fff_ffff;
        b"ACGT"[((state >> 16) & 3) as usize] as char
    });
    let mut letters = first;
    letters.extend(random.by_ref().take(filler / 2));
    letters.push_str(&second);
    letters.extend(random);
    assert_eq!(letters.len(), 5_200_000);
    subject_file(&[("long", letters)])
}

/// One search of LC738874 against `subject`, `-outfmt 6` on standard output, with the given
/// variables as its only `LOSAT_*` variables that choose a code path. `LOSAT_BLASTX_WORKER_LOG`
/// stays: a binary built with the `blastx-worker-probe` feature (`cargo test --all-features`, as in
/// CI) needs that file name as soon as a search has more than one thread, and it selects nothing.
/// Returns the report and the standard error.
fn blastn(
    subject: &Path,
    task_args: &[&str],
    threads: u32,
    switches: &[(&str, &str)],
) -> (Vec<u8>, String) {
    blastn_query(
        &fasta("LC738874.fasta"),
        subject,
        task_args,
        threads,
        switches,
    )
}

/// `blastn` with another query file.
fn blastn_query(
    query: &Path,
    subject: &Path,
    task_args: &[&str],
    threads: u32,
    switches: &[(&str, &str)],
) -> (Vec<u8>, String) {
    let mut command = Command::new(env!("CARGO_BIN_EXE_losat"));
    for (name, _) in std::env::vars_os() {
        if name.to_string_lossy().starts_with("LOSAT_") && name != "LOSAT_BLASTX_WORKER_LOG" {
            command.env_remove(name);
        }
    }
    let output = command
        .arg("blastn")
        .arg("-query")
        .arg(query)
        .arg("-subject")
        .arg(subject)
        .args(task_args)
        .args(["-outfmt", "6"])
        .args(["-num_threads", &threads.to_string()])
        .envs(switches.iter().copied())
        .output()
        .expect("run LOSAT");
    let stderr = String::from_utf8_lossy(&output.stderr).into_owned();
    assert!(
        output.status.success(),
        "{task_args:?} {switches:?} threads {threads}: {stderr}"
    );
    (output.stdout, stderr)
}

/// The chunks the strips took (`chunks=` of `[TIMING] x_pairpar_seed:` plus those of
/// `[TIMING] x_pairpardisc_seed:` and `[TIMING] x_pairpardiscarr_seed:`) in `stderr`.
fn strip_chunks(stderr: &str) -> u64 {
    [
        "[TIMING] x_pairpar_seed: chunks=",
        "[TIMING] x_pairpardisc_seed: chunks=",
        "[TIMING] x_pairpardiscarr_seed: chunks=",
    ]
    .iter()
    .map(|prefix| {
        let line = stderr
            .lines()
            .find(|line| line.starts_with(prefix))
            .unwrap_or_else(|| panic!("no {prefix} line:\n{stderr}"));
        line[prefix.len()..]
            .split_whitespace()
            .next()
            .and_then(|value| value.parse::<u64>().ok())
            .unwrap_or_else(|| panic!("no count in: {line}"))
    })
    .sum()
}

/// The chunks the strips took and the merges of their partitioned folds, summed over the
/// `[TIMING] x_pairpar_seed:`, `x_pairpardisc_seed:` and `x_pairpardiscarr_seed:` lines of `stderr`
/// (`chunks=N`, and `merges=M` while LOSAT_X_PAIRPARFOLD is on).
fn timing_chunks_and_merges(stderr: &str) -> (u64, u64) {
    let field = |line: &str, name: &str| -> Option<u64> {
        line.split(name)
            .nth(1)
            .and_then(|rest| rest.split_whitespace().next())
            .and_then(|value| value.parse::<u64>().ok())
    };
    let (mut chunks, mut merges) = (0, 0);
    for line in stderr.lines().filter(|line| {
        [
            "[TIMING] x_pairpar_seed: ",
            "[TIMING] x_pairpardisc_seed: ",
            "[TIMING] x_pairpardiscarr_seed: ",
        ]
        .iter()
        .any(|prefix| line.starts_with(prefix))
    }) {
        chunks += field(line, " chunks=").unwrap_or_else(|| panic!("no chunks in: {line}"));
        merges += field(line, " merges=").unwrap_or(0);
    }
    (chunks, merges)
}

/// Asserts which shape of `task` the search with `stderr` (`LOSAT_TIMING`) ran, for a query with the
/// diagonal hash: with `on_pool` the units one at a time, every chunk in strips with a partitioned
/// fold (LOSAT_X_PAIRPARFOLD, strict set); else the units as tasks of the pool, without a
/// partitioned fold: dc-megablast's chunks in the stage on the task's thread (LOSAT_X_BNDCONE),
/// the other tasks' without strips.
fn assert_shape(stderr: &str, task: &str, on_pool: bool, at: &str) {
    let (chunks, merges) = timing_chunks_and_merges(stderr);
    let strips = on_pool || task == "dc-megablast";
    assert_eq!(chunks > 0, strips, "{at}: strips took {chunks} chunks");
    let expected = if on_pool { chunks } else { 0 };
    assert_eq!(merges, expected, "{at}: partitioned folds: {stderr}");
}

/// For one task and one subject file: the one-thread search; the switch's searches at `threads`
/// with the shape they ran (`on_pool`, `assert_shape`); the search
/// without the switch at the largest count (tasks of the pool). The later chunks of a search on the
/// pool fold after the chunks (and subjects) before them, on one scratch.
fn check(subject: &Path, task: &str, threads_and_shapes: &[(u32, bool)]) {
    let task_args = ["-task", task];
    let (expected, expected_stderr) = blastn(subject, &task_args, 1, &[]);
    assert!(!expected.is_empty(), "{task}: no hits");
    assert_eq!(expected_stderr, "", "{task}");
    for &(threads, on_pool) in threads_and_shapes {
        let (report, stderr) = blastn(subject, &task_args, threads, &[TIMING]);
        let at = format!("{task} threads {threads}");
        assert!(
            report == expected,
            "{at}: the report differs from one thread's"
        );
        assert_shape(&stderr, task, on_pool, &at);
    }
    let most = threads_and_shapes.iter().map(|&(t, _)| t).max().unwrap();
    let (report, stderr) = blastn(subject, &task_args, most, &[OFF, TIMING]);
    assert!(
        report == expected,
        "{task} threads {most}: the report differs with {OFF:?}"
    );
    let at = format!("{task} threads {most} {OFF:?}");
    assert_shape(&stderr, task, false, &at);
}

// Two subjects of about 300 kb each (the longest unit 306,008 of 606,010 letters): the subjects one
// at a time from 4 threads on (Ŝ(4) 2.5 for dc-megablast, 2.0 for megablast, 2.9 for blastn); at 2
// and 3 threads (Ŝ(2) 1.7 and 1.5) they stay tasks of the pool.
#[test]
fn two_subjects_dc_megablast() {
    check(
        &two_subjects(),
        "dc-megablast",
        &[(2, false), (3, false), (4, true)],
    );
}

#[test]
fn two_subjects_megablast() {
    check(
        &two_subjects(),
        "megablast",
        &[(2, false), (3, false), (4, true)],
    );
}

#[test]
fn two_subjects_blastn() {
    check(&two_subjects(), "blastn", &[(2, false), (4, true)]);
}

// One subject of two chunks, 5 Mb and 0.2 Mb: the chunks one at a time from 2 threads on (the
// longest chunk 0.96 of the letters).
#[test]
fn a_subject_of_two_chunks_dc_megablast() {
    check(&long_subject(), "dc-megablast", &[(2, true), (4, true)]);
}

#[test]
fn a_subject_of_two_chunks_megablast() {
    check(&long_subject(), "megablast", &[(2, true), (3, true)]);
}

/// `letters` with 2,000 lowercase letters every 50 kb (from 10 kb on): masks for
/// `-lcase_masking`.
fn lowercase_stretches(letters: &str) -> String {
    let mut text = letters.to_string();
    let mut at = 10_000;
    while at + 2000 <= text.len() {
        let stretch = text[at..at + 2000].to_ascii_lowercase();
        text.replace_range(at..at + 2000, &stretch);
        at += 50_000;
    }
    text
}

// With `-lcase_masking` the rule gives masked subjects the shape too (the strips cover a masked
// chunk's scan ranges): lowercase stretches in both subjects, which change the report, and at 4
// threads the subjects one at a time with strips and the one-thread report, as without the switch.
#[test]
fn lowercase_masking_takes_the_shape_too() {
    let subject = subject_file(&[
        ("LC738868", lowercase_stretches(&letters("LC738868.fasta"))),
        ("LC738869", lowercase_stretches(&letters("LC738869.fasta"))),
    ]);
    for task in ["megablast", "dc-megablast"] {
        let task_args = ["-task", task, "-lcase_masking"];
        let (expected, _) = blastn(&subject, &task_args, 1, &[]);
        assert!(!expected.is_empty(), "{task}: no hits");
        let (unmasked, _) = blastn(&subject, &task_args[..2], 1, &[]);
        assert!(unmasked != expected, "{task}: the masks change nothing");
        let (report, stderr) = blastn(&subject, &task_args, 4, &[TIMING]);
        assert!(
            report == expected,
            "{task}: the report differs at 4 threads"
        );
        assert_eq!(strip_chunks(&stderr), 2, "{task}: {stderr}");
        assert_shape(&stderr, task, true, task);
        let (report, stderr) = blastn(&subject, &task_args, 4, &[OFF, TIMING]);
        assert!(
            report == expected,
            "{task}: the report differs with {OFF:?}"
        );
        assert_shape(&stderr, task, false, task);
    }
}

// A masked record of two chunks (the long subject with lowercase stretches): its chunks one at a
// time with strips from 2 threads on, with the one-thread report.
#[test]
fn a_masked_subject_of_two_chunks_takes_its_chunks_one_at_a_time() {
    let long = std::fs::read_to_string(long_subject())
        .unwrap()
        .lines()
        .filter(|line| !line.starts_with('>'))
        .collect::<String>();
    let subject = subject_file(&[("long", lowercase_stretches(&long))]);
    let task_args = ["-task", "megablast", "-lcase_masking"];
    let (expected, _) = blastn(&subject, &task_args, 1, &[]);
    assert!(!expected.is_empty());
    let (report, stderr) = blastn(&subject, &task_args, 2, &[TIMING]);
    assert!(report == expected, "the report differs at 2 threads");
    assert_eq!(strip_chunks(&stderr), 2, "{stderr}");
}

// A query of at most 8000 letters with both strands has the diagonal array, whose strips are
// LOSAT_X_PAIRPARDISCARR's: dc-megablast of 3,000 letters of LC738874 against the two subjects at 4
// threads takes the shape too (one chunk per subject), with the one-thread report, and the report
// without the switch, where each subject's task runs the stage on its thread. The array's fold has
// no partitions, so `LOSAT_X_BNDCONE`'s side (the stage without a pool of its own) tells the shapes
// apart.
#[test]
fn a_short_query_takes_the_shape_with_the_diagonal_array() {
    let query = subject_file(&[(
        "piece",
        letters("LC738874.fasta")[100_000..103_000].to_string(),
    )]);
    let subject = two_subjects();
    let task_args = ["-task", "dc-megablast"];
    let (expected, _) = blastn_query(&query, &subject, &task_args, 1, &[]);
    assert!(!expected.is_empty());
    for (switch, on_tasks) in [(None, false), (Some(OFF), true)] {
        let reach = reach_support::Reach::new("few-subj-array");
        let mut vars = vec![TIMING, reach.var()];
        vars.extend(switch);
        let (report, stderr) = blastn_query(&query, &subject, &task_args, 4, &vars);
        assert!(report == expected, "the report differs with {switch:?}");
        let prefix = "[TIMING] x_pairpardiscarr_seed: chunks=2 ";
        assert!(
            stderr.lines().any(|line| line.starts_with(prefix)),
            "{switch:?}: {stderr}"
        );
        assert_eq!(
            reach.sides("LOSAT_X_BNDCONE").0,
            on_tasks,
            "{switch:?}: the stage on a task's thread"
        );
    }
}

// Both shapes in one search: the 5.2 Mb record (two chunks) and LC738869, three units: at 4 threads
// the subjects one at a time and the long subject's chunks one at a time, every chunk with strips;
// each later chunk's partitioned fold starts from the diagonal hash that the chunks before it
// filled (one scratch for the whole loop, as at one thread).
#[test]
fn a_long_subject_and_another_take_both_shapes() {
    let (first, second) = (letters("LC738868.fasta"), letters("LC738869.fasta"));
    let long = std::fs::read_to_string(long_subject())
        .unwrap()
        .lines()
        .filter(|line| !line.starts_with('>'))
        .collect::<String>();
    let subject = subject_file(&[("long", long), ("LC738869", second), ("LC738868", first)]);
    for task in ["dc-megablast", "megablast"] {
        check(&subject, task, &[(4, true)]);
        let (_, stderr) = blastn(&subject, &["-task", task], 4, &[TIMING]);
        let (chunks, merges) = timing_chunks_and_merges(&stderr);
        assert_eq!((chunks, merges), (4, 4), "{task}: {stderr}");
    }
}

// The per-query gapped stages (LOSAT_X_QGROUPPAR, strict set) run on the chunks after the first of
// a subject searched by its owner (before, only on one-chunk batches): 27 queries of 10 kb cut from
// LC738868 (3,000 letters on, as `blastn_qgroup_par.rs` cuts them) against a record of 4,990,000
// pseudo-random bases and LC738868 (two chunks; the hits in the second), blastn at 4 threads, with
// the report of one thread and the counters of `LOSAT_X_STATS` showing the stages ran per query.
#[test]
fn per_query_stages_on_a_later_chunk_give_the_one_thread_report() {
    let first = letters("LC738868.fasta");
    let pieces: Vec<(String, String)> = (0..27)
        .map(|i| {
            let start = 3000 + i * 10_000;
            (format!("p{i}"), first[start..start + 10_000].to_string())
        })
        .collect();
    let pieces: Vec<(&str, String)> = pieces
        .iter()
        .map(|(name, letters)| (name.as_str(), letters.clone()))
        .collect();
    let query = subject_file(&pieces);
    let mut state: u32 = 12345;
    let mut letters_of_tail: String = (0..4_990_000)
        .map(|_| {
            state = state.wrapping_mul(1_103_515_245).wrapping_add(12345) & 0x7fff_ffff;
            b"ACGT"[((state >> 16) & 3) as usize] as char
        })
        .collect();
    letters_of_tail.push_str(&first);
    let subject = subject_file(&[("tail", letters_of_tail)]);
    let task_args = ["-task", "blastn"];
    let (expected, _) = blastn_query(&query, &subject, &task_args, 1, &[]);
    assert!(!expected.is_empty());
    let (report, stderr) = blastn_query(&query, &subject, &task_args, 4, &[STATS, TIMING]);
    assert!(report == expected, "the report differs at 4 threads");
    assert!(strip_chunks(&stderr) >= 2, "{stderr}");
    let prefix = "[X_STATS] QGROUPPAR prelim=";
    let line = stderr
        .lines()
        .find(|line| line.starts_with(prefix))
        .unwrap_or_else(|| panic!("no QGROUPPAR line:\n{stderr}"));
    let prelim: u64 = line[prefix.len()..]
        .split_whitespace()
        .next()
        .and_then(|value| value.parse().ok())
        .unwrap_or_else(|| panic!("{line}"));
    assert!(prelim >= 2, "{line}");
}

// A query split into query chunks (`CHUNK_SIZE`, as NCBI reads it): the batch's own call has no
// lookup table (its traceback only) and keeps the subjects as tasks of the pool; each query chunk's
// call takes the one-subject shape with strips. The report is the one-thread one.
#[test]
fn query_chunks_take_the_shape_and_the_batch_keeps_its_traceback() {
    let subject = two_subjects();
    let task_args = ["-task", "megablast"];
    let split = ("CHUNK_SIZE", "100000");
    let (expected, _) = blastn(&subject, &task_args, 1, &[split]);
    assert!(!expected.is_empty());
    let (report, stderr) = blastn(&subject, &task_args, 4, &[split, TIMING]);
    assert!(report == expected, "the report differs at 4 threads");
    assert!(strip_chunks(&stderr) >= 4, "{stderr}");
    let (report, stderr) = blastn(&subject, &task_args, 4, &[split, OFF, TIMING]);
    assert!(report == expected, "the report differs with {OFF:?}");
    assert_eq!(strip_chunks(&stderr), 0, "{stderr}");
}
