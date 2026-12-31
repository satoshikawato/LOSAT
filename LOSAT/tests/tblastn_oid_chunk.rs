//! How TBLASTN hands its subjects to the search pool (the rules that were `LOSAT_X_TBNOIDCHUNK`,
//! `LOSAT_X_TBNOIDNEXT` and `LOSAT_X_TBNOIDUNITS`, graduated 2026-10-22;
//! `src/algorithm/tblastn/stage_d_pipeline.rs`, `x_oid_flow.rs`), on whole searches of many
//! subjects.
//!
//! NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbimpl.cpp:697-707
//! With two or more threads each NCBI search thread takes a chunk of consecutive subjects whose
//! bases stay within `min(2^30, F) / (4 * threads) + 1`, at least one subject; F is the largest
//! file of the database, and for `-subject` LOSAT takes ceil(bases / 4), the `.nsq` that
//! `makeblastdb` writes for the same subjects. LOSAT's pool takes these chunks as NCBI's threads
//! do: each thread takes the next chunk when it is free, and the units of a subject longer than a
//! chunk's budget go to the pool. The rules change the schedule and nothing in the report, so the
//! tests compare the report with the one-thread search, which has no pool and searches the
//! subjects in NCBI's loop order, and read the `flow_chunks` field of the
//! `[losat-thread-activity]` line and the `prelim_units` lines (`LOSAT_WASI_THREADS_DEBUG=1`) to
//! check which path ran.
//!
//! The fixture suites have no search of many subjects, so the tests cut
//! `tests/fasta/MelaMJNV.fasta` into subjects of 1,000 bases (240 of them, or 200 with one subject
//! of 48,000 bases first, in the middle or last) and search them with the first ten proteins of
//! `tests/fasta/PemoMJNVA.faa`.

use std::path::{Path, PathBuf};

use crate::support::{fasta, losat, records, scratch, write_fasta, LosatCommand, TempPath};

const SUBJECTS: usize = 240;
const SUBJECT_LENGTH: usize = 1_000;
const QUERIES: usize = 10;
const THREADS: usize = 4;
/// The sets with one long subject: `SHORT_SUBJECTS` pieces of `SUBJECT_LENGTH` bases and one of
/// `LONG_SUBJECT` bases, which is longer than a chunk's budget at every thread count tested.
const SHORT_SUBJECTS: usize = 200;
const LONG_SUBJECT: usize = 48_000;

/// The query and subject files of the tests, in a directory of the test's own.
struct Files {
    dir: TempPath,
    query: PathBuf,
    subjects: PathBuf,
}

/// The first `QUERIES` proteins, and the genome cut into `SUBJECTS` pieces of `SUBJECT_LENGTH`
/// bases.
fn inputs() -> Files {
    let dir = scratch("tblastn_oid_chunk");
    let mut proteins = records(&fasta("PemoMJNVA.faa"));
    proteins.truncate(QUERIES);
    let width = proteins.iter().map(|(_, letters)| letters.len()).max();
    let query = write_fasta(dir.join("query.faa"), &proteins, width.expect("a query"));
    let genome = &records(&fasta("MelaMJNV.fasta"))[0].1;
    assert!(
        genome.len() >= SUBJECTS * SUBJECT_LENGTH,
        "genome too short"
    );
    let pieces: Vec<(String, &[u8])> = genome
        .chunks(SUBJECT_LENGTH)
        .take(SUBJECTS)
        .enumerate()
        .map(|(index, piece)| (format!("piece{index}"), piece))
        .collect();
    let subjects = write_fasta(dir.join("subjects.fna"), &pieces, SUBJECT_LENGTH);
    Files {
        dir,
        query,
        subjects,
    }
}

/// Where the long subject stands in its set.
#[derive(Clone, Copy, Debug)]
enum Long {
    First,
    Middle,
    Last,
}

/// The subject file in `dir` with one long subject (`LONG_SUBJECT` bases, the start of the genome)
/// and `SHORT_SUBJECTS` pieces of `SUBJECT_LENGTH` bases after it in the genome; the long subject
/// is first, after half of the pieces, or last.
fn long_subject_set(dir: &Path, position: Long) -> PathBuf {
    let genome = &records(&fasta("MelaMJNV.fasta"))[0].1;
    assert!(
        genome.len() >= LONG_SUBJECT + SHORT_SUBJECTS * SUBJECT_LENGTH,
        "genome too short"
    );
    let long = ("long".to_owned(), &genome[..LONG_SUBJECT]);
    let at = match position {
        Long::First => 0,
        Long::Middle => SHORT_SUBJECTS / 2,
        Long::Last => SHORT_SUBJECTS,
    };
    let mut subjects: Vec<(String, &[u8])> = genome[LONG_SUBJECT..]
        .chunks(SUBJECT_LENGTH)
        .take(SHORT_SUBJECTS)
        .enumerate()
        .map(|(index, piece)| (format!("piece{index}"), piece))
        .collect();
    subjects.insert(at, long);
    let name = format!("long_{position:?}.fna").to_lowercase();
    // `LONG_SUBJECT` letters per line: every sequence is on one line.
    write_fasta(dir.join(name), &subjects, LONG_SUBJECT)
}

/// One TBLASTN run of the queries `query` against `subjects` (`-outfmt 6` on standard output)
/// with the given variables. Returns the report and the standard error.
fn tblastn_on(
    query: &Path,
    subjects: &Path,
    threads: usize,
    variables: &[(&str, &str)],
) -> (Vec<u8>, String) {
    let run = losat()
        .arg("tblastn")
        .query(query)
        .subject(subjects)
        .args(["-outfmt", "6"])
        .threads(threads)
        .vars(variables)
        .ok();
    (run.stdout, run.stderr)
}

/// The subjects whose (frame, chunk) units ran on the pool: the `[losat-thread-stage]` lines of
/// the unit stage with `parallel_selected=true`, one per subject searched by units.
fn units_on_the_pool(stderr: &str) -> usize {
    stderr
        .lines()
        .filter(|line| {
            line.starts_with("[losat-thread-stage] program=tblastn stage=prelim_units ")
                && line.contains(" parallel_selected=true ")
        })
        .count()
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1409-1413
// The one-thread search runs this loop over the subjects in order. The pool's chunks must give
// its report.
#[test]
fn the_report_is_the_one_thread_report() {
    let files = inputs();
    let tblastn = |threads| tblastn_on(&files.query, &files.subjects, threads, &[]);
    let (expected, _) = tblastn(1);
    let rows = expected
        .split(|&byte| byte == b'\n')
        .filter(|row| !row.is_empty());
    let hit_subjects: std::collections::BTreeSet<_> = rows
        .map(|row| {
            row.split(|&byte| byte == b'\t')
                .nth(1)
                .expect("subject column")
                .to_vec()
        })
        .collect();
    assert!(
        hit_subjects.len() > 1,
        "the search must hit several subjects"
    );
    let (report, _) = tblastn(THREADS);
    assert!(
        report == expected,
        "{THREADS} threads differ from one thread"
    );
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbimpl.cpp:697-707
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbimpl.cpp:333-344
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:478-482
// A subject longer than a chunk's budget is a chunk of its own, wherever it stands; the chunks
// before and after it are cut short or start anew. The threads take the next chunk when they are
// free, as NCBI's do, and the lists come back in OID order (`src/algorithm/tblastn/x_oid_flow.rs`).
// NCBI's thread searches the chunks of its subject one after another; the (frame, chunk) units
// of the long subject go to the pool. With the long subject first, in the middle and last the
// report at 2, 3 and 8 threads must be the one-thread report. The 248,000 bases give
// F = 62,000; at 2 threads a chunk may hold 7,751 bases (seven short subjects), so by hand:
// first, {long}, 28 chunks of 7 and {4} (30 chunks); in the middle, 14 of 7, {2}, {long}, 14 of
// 7 and {2} (31 chunks); last, 28 of 7, {4} and {long} (30 chunks). The long subject (48,000
// bases; a chunk may hold 7,751, 5,167 and 1,938 bases at 2, 3 and 8 threads) is the only
// subject that runs its units on the pool.
#[test]
fn a_long_subject_first_in_the_middle_or_last_gives_the_one_thread_report() {
    let debug = ("LOSAT_WASI_THREADS_DEBUG", "1");
    let files = inputs();
    for (position, chunks_at_two) in [(Long::First, 30), (Long::Middle, 31), (Long::Last, 30)] {
        let subjects = long_subject_set(&files.dir, position);
        let (expected, _) = tblastn_on(&files.query, &subjects, 1, &[]);
        assert!(
            expected
                .split(|&byte| byte == b'\n')
                .any(|row| row.split(|&byte| byte == b'\t').nth(1) == Some(&b"long"[..])),
            "{position:?}: the search must hit the long subject"
        );
        for threads in [2, 3, 8] {
            let (report, stderr) = tblastn_on(&files.query, &subjects, threads, &[debug]);
            assert!(
                report == expected,
                "{position:?}: {threads} threads differ from one thread"
            );
            if threads == 2 {
                assert!(
                    stderr.contains(&format!(" flow_chunks={chunks_at_two} ")),
                    "{position:?}: {stderr}"
                );
            }
            assert_eq!(
                units_on_the_pool(&stderr),
                1,
                "{position:?} at {threads} threads"
            );
            // LOSAT_X_TBNFLOWHELP: the threads that wait in the flow run the long subject's units
            // (the default) or sleep on the flow's condition (`=0`); the report is the same.
            if matches!(position, Long::First) && threads != 3 {
                let off = ("LOSAT_X_TBNFLOWHELP", "0");
                let (report, _) = tblastn_on(&files.query, &subjects, threads, &[off]);
                assert!(
                    report == expected,
                    "{position:?}: {threads} threads with {off:?} differ from one thread"
                );
            }
        }
    }
}
