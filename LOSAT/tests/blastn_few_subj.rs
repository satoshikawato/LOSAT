//! A subject (`-subject` or `-db`) whose longest 5 Mb work unit is a large part of the letters of
//! the subjects no longer than it, searched alone on the whole pool, and a subject batch whose
//! longest chunk is, its chunks one at a time
//! (`LOSAT_X_BNFEWSUBJ`, `src/algorithm/blastn/blast_engine/x_few_subj.rs`), on whole searches.
//!
//! The switch is in the strict set (on unless it is `0`). It chooses for each subject between two
//! LOSAT shapes of its search with the same result: alone (or the chunks of a batch one at a time),
//! with the subject scan in strips (PAIRPAR, `LOSAT_X_PAIRPARDISC`,
//! `LOSAT_X_PAIRPARDISCARR`), or as a task of the pool (the chunks as tasks) without strips. So
//! the property under test is that the report does not depend on it or on the thread count: the
//! search with the switch at 2, 3 and 4 threads gives the bytes of the search at one thread and of
//! the search without it. With `LOSAT_TIMING` the strips report how many chunks they took, which
//! shows which shape ran: the rule needs the longest unit's letters times the strips' speed-up at
//! the thread count to be more than all the letters (two subjects of about 300 kb each: 4 threads
//! or more; a record of 5.2 Mb, whose second chunk is short: 2 threads or more), with or without
//! lowercase masks (`-lcase_masking`: the strips cover a masked chunk's scan ranges). That those
//! bytes equal NCBI's is the business of the fixtures (`tests/blastn_regression_fixtures.py`).
//!
//! The query is LC738874 (287 kb, longer than 8000 letters: the strips take the diagonal hash),
//! and 3,000 letters of it for the diagonal array. The subjects are LC738868 and LC738869 (two
//! records), and one record of 5.2 Mb (LC738868, pseudo-random bases, LC738869, pseudo-random
//! bases: two chunks of `MAX_DBSEQ_LEN`), written per call.
//!
//! The databases (`dominant_database`, `sequences_apart`) hold one or two long sequences and short
//! ones, and are searched with the hit-dense queries of `tests/fixtures/diag_history/` too, on which
//! a sequence searched by a worker of the pool makes other decisions than the one-thread table's and
//! is searched again (`tests/blastn_diag_history.rs`): the searches without the switch take that
//! path.

use std::ffi::OsStr;
use std::path::{Path, PathBuf};
use std::process::Command;

mod temp_support;
use temp_support::{unique_dir, TempFile, TempPath};

const OFF: (&str, &str) = ("LOSAT_X_BNFEWSUBJ", "0");
const TIMING: (&str, &str) = ("LOSAT_TIMING", "1");
const STATS: (&str, &str) = ("LOSAT_X_STATS", "1");
/// One query batch for every query (the mixer's batch sizes depend on the subjects' length): each
/// batch searches every sequence, and the strips count its chunks again.
const ONE_BATCH: (&str, &str) = ("BATCH_SIZE", "1000000");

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
    let subjects = [OsStr::new("-subject"), subject.as_os_str()];
    blastn_against(query, subjects, task_args, threads, switches)
}

/// The binary without the `LOSAT_*` variables of this test run.
fn losat() -> Command {
    let mut command = Command::new(env!("CARGO_BIN_EXE_losat"));
    for (name, _) in std::env::vars_os() {
        if name.to_string_lossy().starts_with("LOSAT_") && name != "LOSAT_BLASTX_WORKER_LOG" {
            command.env_remove(name);
        }
    }
    command
}

/// `blastn_query` against `subjects`: `-subject` with its file, or `-db` with its name.
fn blastn_against(
    query: &Path,
    subjects: [&OsStr; 2],
    task_args: &[&str],
    threads: u32,
    switches: &[(&str, &str)],
) -> (Vec<u8>, String) {
    let output = losat()
        .arg("blastn")
        .arg("-query")
        .arg(query)
        .args(subjects)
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

/// For one task and one subject file: the one-thread search; the switch's searches at `threads`
/// with the chunks the strips took (`expect_strips`: more than zero, else zero); the search
/// without the switch at the largest count (no strips). Every chunk the strips took went through
/// a partitioned fold (`merges == chunks`, LOSAT_X_PAIRPARFOLD, strict set), the later ones from
/// the diagonal hash that the chunks (and subjects) before them filled.
fn check(subject: &Path, task: &str, threads_and_strips: &[(u32, bool)]) {
    let task_args = ["-task", task];
    let (expected, expected_stderr) = blastn(subject, &task_args, 1, &[]);
    assert!(!expected.is_empty(), "{task}: no hits");
    assert_eq!(expected_stderr, "", "{task}");
    for &(threads, expect_strips) in threads_and_strips {
        let (report, stderr) = blastn(subject, &task_args, threads, &[TIMING]);
        assert!(
            report == expected,
            "{task} threads {threads}: the report differs from one thread's"
        );
        let chunks = strip_chunks(&stderr);
        assert_eq!(
            chunks > 0,
            expect_strips,
            "{task} threads {threads}: strips took {chunks} chunks"
        );
        if expect_strips {
            let (chunks, merges) = timing_chunks_and_merges(&stderr);
            assert_eq!(merges, chunks, "{task} threads {threads}: {stderr}");
        }
    }
    let most = threads_and_strips.iter().map(|&(t, _)| t).max().unwrap();
    let (report, stderr) = blastn(subject, &task_args, most, &[OFF, TIMING]);
    assert!(
        report == expected,
        "{task} threads {most}: the report differs with {OFF:?}"
    );
    assert_eq!(strip_chunks(&stderr), 0, "{task} threads {most} {OFF:?}");
}

// Two subjects of about 300 kb each (the longest unit 306,008 of 606,010 letters): the longest
// alone from 4 threads on (Ŝ(4) 2.5 for dc-megablast, 2.0 for megablast, 2.9 for blastn), and then
// the other, the last one left; at 2 and 3 threads (Ŝ(2) 1.7 and 1.5) both stay tasks of the pool.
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
// threads each subject alone with strips and the one-thread report, as without the switch.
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
        let (report, stderr) = blastn(&subject, &task_args, 4, &[OFF, TIMING]);
        assert!(
            report == expected,
            "{task}: the report differs with {OFF:?}"
        );
        assert_eq!(strip_chunks(&stderr), 0, "{task}: {stderr}");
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
// without the switch (no strips).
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
    let (report, stderr) = blastn_query(&query, &subject, &task_args, 4, &[TIMING]);
    assert!(report == expected, "the report differs at 4 threads");
    let prefix = "[TIMING] x_pairpardiscarr_seed: chunks=2 ";
    assert!(
        stderr.lines().any(|line| line.starts_with(prefix)),
        "{stderr}"
    );
    let (report, stderr) = blastn_query(&query, &subject, &task_args, 4, &[OFF, TIMING]);
    assert!(report == expected, "the report differs with {OFF:?}");
    assert_eq!(strip_chunks(&stderr), 0, "{stderr}");
}

// Both shapes in one search: the 5.2 Mb record (two chunks) and LC738869, three units: at 4 threads
// each subject alone and the long subject's chunks one at a time, every chunk with strips;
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

/// The hit-dense queries of `tests/fixtures/diag_history/` and 20 kb of LC738874: more than 8,000
/// letters over both strands (the diagonal hash).
fn dense_query(dir: &Path) -> PathBuf {
    let dense = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/diag_history/query.fa");
    let mut text = std::fs::read_to_string(dense).unwrap();
    text.push_str(">piece\n");
    text.push_str(&letters("LC738874.fasta")[..20_000]);
    text.push('\n');
    let path = dir.join("query.fa");
    std::fs::write(&path, text).unwrap();
    path
}

/// Runs a program of the binary that makes a database or its index.
fn make(command: &mut Command) {
    let made = command.output().expect("run losat");
    let stderr = String::from_utf8_lossy(&made.stderr);
    assert!(made.status.success(), "{command:?}: {stderr}");
}

/// The database `name` in `dir` of `sequences` (their ids `s1`, `s2`, ...), each with the masks of
/// 100-149 and 1000-1049 as number 11.
fn make_database(dir: &Path, name: &str, sequences: &[String]) -> PathBuf {
    let (mut fasta, mut masks) = (String::new(), Vec::new());
    for (index, letters) in sequences.iter().enumerate() {
        let id = format!("s{}", index + 1);
        fasta.push_str(&format!(">{id}\n{letters}\n"));
        let items = [100, 1000].map(|from| {
            let to = from + 49;
            format!("{{ from {from}, to {to}, id local str \"{id}\" }}")
        });
        masks.push(format!("packed-int {{ {} }}", items.join(", ")));
    }
    let (fasta_file, mask_file) = (
        dir.join(format!("{name}.fa")),
        dir.join(format!("{name}.asnt")),
    );
    std::fs::write(&fasta_file, fasta).unwrap();
    let info = format!(
        "Blast-db-mask-info ::= {{ algo-id 2, algo-program dust, algo-options \"few\", \
         masks {{ masks {{ {} }}, more FALSE }} }}\n",
        masks.join(", ")
    );
    std::fs::write(&mask_file, info).unwrap();
    let db = dir.join(name);
    make(
        losat()
            .args(["makeblastdb", "-dbtype", "nucl", "-parse_seqids", "-in"])
            .arg(&fasta_file)
            .arg("-mask_data")
            .arg(&mask_file)
            .arg("-out")
            .arg(&db),
    );
    db
}

/// Four sequences: one of about 346 kb (LC738868 and a hit-dense one), of index `place`, among three
/// hit-dense ones of 10 kb each.
fn dominant_sequences(place: usize) -> Vec<String> {
    let fixture = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/diag_history/db.fa");
    let dense: Vec<String> = std::fs::read_to_string(fixture)
        .unwrap()
        .split('>')
        .skip(1)
        .map(|record| record.lines().skip(1).collect())
        .collect();
    let short = |at: usize| dense[0][at..at + 10_000].to_string();
    let mut sequences = vec![short(0), short(10_000), short(20_000)];
    sequences.insert(place, letters("LC738868.fasta") + &dense[1]);
    sequences
}

/// A directory with the query file and the database `db` of `dominant_sequences(place)`.
fn dominant_database(place: usize) -> (TempPath, PathBuf, PathBuf) {
    let dir = unique_dir("losat-blastn-few-subj-db");
    let query = dense_query(&dir);
    let db = make_database(&dir, "db", &dominant_sequences(place));
    (dir, query, db)
}

/// The searches of `db` with `args`, every query in one batch: at each of `threads_and_chunks` the
/// one-thread report and that many chunks taken by the strips; without the switch at the largest
/// count the same report and no strips.
fn check_database(query: &Path, db: &Path, args: &[&str], threads_and_chunks: &[(u32, u64)]) {
    let subjects = [OsStr::new("-db"), db.as_os_str()];
    check_subjects(query, subjects, args, threads_and_chunks);
}

/// `check_database` of either source: `-db` with a name, or `-subject` with a file.
fn check_subjects(
    query: &Path,
    subjects: [&OsStr; 2],
    args: &[&str],
    threads_and_chunks: &[(u32, u64)],
) {
    let (expected, _) = blastn_against(query, subjects, args, 1, &[ONE_BATCH]);
    assert!(!expected.is_empty(), "{subjects:?} {args:?}: no hits");
    let mut taken = Vec::new();
    for &(threads, _) in threads_and_chunks {
        let switches = [ONE_BATCH, TIMING];
        let (report, stderr) = blastn_against(query, subjects, args, threads, &switches);
        assert!(
            report == expected,
            "{subjects:?} {args:?} threads {threads}: the report differs from one thread's"
        );
        taken.push((threads, strip_chunks(&stderr)));
    }
    assert_eq!(
        taken, threads_and_chunks,
        "{subjects:?} {args:?}: (threads, chunks)"
    );
    let most = threads_and_chunks.iter().map(|&(t, _)| t).max().unwrap();
    let switches = [ONE_BATCH, OFF, TIMING];
    let (report, stderr) = blastn_against(query, subjects, args, most, &switches);
    assert!(
        report == expected,
        "{subjects:?} {args:?} threads {most}: the report differs with {OFF:?}"
    );
    assert_eq!(
        strip_chunks(&stderr),
        0,
        "{subjects:?} {args:?} threads {most} {OFF:?}"
    );
}

/// The searches that the databases with long sequences are checked with: every kind of table, the
/// ungapped search and the stored masks.
const SEARCHES: [&[&str]; 7] = [
    &["-task", "megablast"],
    &["-task", "blastn"],
    &["-task", "dc-megablast"],
    &["-task", "megablast", "-ungapped"],
    &["-task", "blastn", "-ungapped"],
    &["-task", "megablast", "-db_soft_mask", "11"],
    &["-task", "blastn", "-db_soft_mask", "11"],
];

// The dominant sequence of a database (346 of 376 kb) is searched alone from two threads on, and the
// strips take its chunk. Then the three equal ones of 10 kb are asked, against their 30 kb: they
// stay tasks of the pool where the strips' speed-up is at most 3 (megablast's 2.7 at 16 threads,
// blastn's 2.9 and dc-megablast's 2.5 at 4), and are searched alone too at 16 threads with blastn
// (4.7) and dc-megablast (3.4).
#[test]
fn a_database_with_a_dominant_sequence_takes_the_shape() {
    let (_dir, query, db) = dominant_database(1);
    for args in SEARCHES {
        let all = if args.contains(&"megablast") { 1 } else { 4 };
        check_database(&query, &db, args, &[(2, 1), (4, 1), (16, all)]);
    }
}

// The dominant sequence first or last.
#[test]
fn a_dominant_sequence_in_any_place_takes_the_shape() {
    for place in [0, 3] {
        let (_dir, query, db) = dominant_database(place);
        check_database(&query, &db, &["-task", "megablast"], &[(2, 1), (4, 1)]);
    }
}

/// Nine hit-dense sequences of 5 kb, three before, between and after two long ones that are
/// hit-dense at their ends: 346 kb (`dominant_sequences`) and 110 kb.
fn sequences_apart() -> Vec<String> {
    let dense = dominant_sequences(0);
    let pieces = dense[1..].concat();
    let mut sequences: Vec<String> = (0..9)
        .map(|i| pieces[i * 3_000..i * 3_000 + 5_000].to_string())
        .collect();
    let second = letters("LC738869.fasta")[..80_000].to_string() + &pieces;
    assert_eq!((dense[0].len(), second.len()), (345_655, 110_000));
    sequences.insert(6, second);
    sequences.insert(3, dense[0].clone());
    sequences
}

/// A FASTA file of `sequences` in `dir`, for `-subject`.
fn subjects_of(dir: &Path, sequences: &[String]) -> PathBuf {
    let text: String = (sequences.iter().enumerate())
        .map(|(index, letters)| format!(">s{}\n{letters}\n", index + 1))
        .collect();
    let path = dir.join("subjects.fa");
    std::fs::write(&path, text).unwrap();
    path
}

// Tasks, a sequence alone, tasks, a second one alone, tasks: the diagonal history of the hit-dense
// sequences goes over every border. The rule by hand, at the lowest speed-up (megablast at two
// threads, 1.5) and the highest (blastn at 16, 4.7): 346 kb of 501 kb, then 110 of 155 kb, are
// alone at 1.5; then 5 of 45 kb is not at 4.7. A database and a subject set of the same records.
#[test]
fn long_sequences_apart_among_dense_short_ones_are_searched_alone() {
    let dir = unique_dir("losat-blastn-few-subj-apart");
    let query = dense_query(&dir);
    let sequences = sequences_apart();
    let two = [(2, 2), (4, 2), (16, 2)];
    let db = make_database(&dir, "apart", &sequences);
    for args in SEARCHES {
        check_database(&query, &db, args, &two);
    }
    let file = subjects_of(&dir, &sequences);
    for args in SEARCHES
        .iter()
        .filter(|args| !args.contains(&"-db_soft_mask"))
    {
        let subjects = [OsStr::new("-subject"), file.as_os_str()];
        check_subjects(&query, subjects, args, &two);
    }
}

// A read error of a mixed search is one thread's, whichever segment meets it: the sequence file cut
// in the short sequences at the end, in the second long one, and in the first.
#[test]
fn a_read_error_of_a_mixed_search_is_one_threads() {
    let dir = unique_dir("losat-blastn-few-subj-error");
    let query = dense_query(&dir);
    let db = make_database(&dir, "cut", &sequences_apart());
    let file = dir.join("cut.nsq");
    let whole = std::fs::read(&file).unwrap();
    // The stored bytes, four letters each: 3,750 before the first long one, 86,414 of it, 3,750,
    // 27,500 of the second and 3,750. A read inside the last 4 KiB page of the cut file is no error
    // (NCBI maps the file), so each cut leaves a sequence past that page.
    for kept in [whole.len() - 3_000, 100_000, 50_000] {
        std::fs::write(&file, &whole[..kept]).unwrap();
        let search = |threads: &str| {
            let output = losat()
                .args(["blastn", "-task", "megablast", "-outfmt", "6", "-query"])
                .arg(&query)
                .arg("-db")
                .arg(&db)
                .args(["-num_threads", threads])
                .envs([ONE_BATCH])
                .output()
                .expect("run LOSAT");
            let stderr = String::from_utf8_lossy(&output.stderr).into_owned();
            (output.status.code(), output.stdout, stderr)
        };
        let expected = search("1");
        assert!(expected.0 != Some(0), "{kept}: {expected:?}");
        for threads in ["2", "16"] {
            assert!(
                search(threads) == expected,
                "{kept} at {threads} threads: not {}",
                expected.2
            );
        }
    }
}

// The sequences that count are those the search includes: without the dominant one (left out by an
// id list, or by an alias file's OID range, where the volume's header still has its length) three
// equal ones are left, which stay tasks of the pool at 4 threads (Ŝ(4) 2.9 for blastn).
#[test]
fn a_list_without_the_dominant_sequence_keeps_the_tasks() {
    let (dir, query, db) = dominant_database(0);
    let list = dir.join("list.txt");
    std::fs::write(&list, "s1\n").unwrap();
    let list = list.to_str().unwrap();
    let excluded = ["-task", "blastn", "-negative_seqidlist", list];
    check_database(&query, &db, &excluded, &[(4, 0)]);
    let alias = "TITLE short\nDBLIST \"db\"\nFIRST_OID 2\nLAST_OID 4\n";
    std::fs::write(dir.join("short.nal"), alias).unwrap();
    let short = dir.join("short");
    check_database(&query, &short, &["-task", "blastn"], &[(4, 0)]);
    // A list that keeps it: each of the two sequences alone.
    let kept = dir.join("kept.txt");
    std::fs::write(&kept, "s1\ns3\n").unwrap();
    let kept = ["-task", "blastn", "-seqidlist", kept.to_str().unwrap()];
    check_database(&query, &db, &kept, &[(4, 2)]);
}

// With `-db_hard_mask` the chunks are the ranges between the masks, and with a MegaBLAST index the
// index's seeds take the place of the scan (here of the dominant sequence's volume; the scan
// searches the other volume): both keep the pool's tasks.
#[test]
fn a_hard_mask_and_an_index_keep_the_tasks() {
    let (dir, query, db) = dominant_database(1);
    let hard = ["-task", "megablast", "-db_hard_mask", "11"];
    check_database(&query, &db, &hard, &[(4, 0)]);
    make(
        losat()
            .args(["makembindex", "-iformat", "blastdb", "-input"])
            .arg(&db),
    );
    make_database(&dir, "plain", &dominant_sequences(1)[2..]);
    let alias = "TITLE both\nDBLIST \"db\" \"plain\"\n";
    std::fs::write(dir.join("both.nal"), alias).unwrap();
    let indexed = ["-task", "megablast", "-use_index", "true"];
    check_database(&query, &dir.join("both"), &indexed, &[(4, 0)]);
}

// A database of the 5.2 Mb record (two chunks) and a short one: each sequence alone and the
// long one's chunks one at a time, whose stored bytes are read chunk by chunk; the long record alone
// takes its chunks the same way.
#[test]
fn a_long_database_sequence_takes_its_chunks_one_at_a_time() {
    let dir = unique_dir("losat-blastn-few-subj-long-db");
    let long: String = std::fs::read_to_string(long_subject())
        .unwrap()
        .lines()
        .filter(|line| !line.starts_with('>'))
        .collect();
    let short = letters("LC738869.fasta")[..10_000].to_string();
    let query = fasta("LC738874.fasta");
    let alone = make_database(&dir, "alone", std::slice::from_ref(&long));
    check_database(&query, &alone, &["-task", "megablast"], &[(2, 2), (4, 2)]);
    let both = make_database(&dir, "both", &[short, long]);
    for args in [
        &["-task", "megablast"][..],
        &["-task", "megablast", "-db_soft_mask", "11"],
    ] {
        check_database(&query, &both, args, &[(2, 3), (4, 3)]);
    }
}
