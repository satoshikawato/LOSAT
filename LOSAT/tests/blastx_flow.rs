//! BLASTX's query batches searched as a flow of tasks (`LOSAT_X_BXFLOW`,
//! `x_flow` in `src/algorithm/blastx/native.rs`) on whole searches.
//!
//! The switch is in the strict set (on unless `LOSAT_X_BXFLOW=0`); the reference runs here set it
//! to `0`. With two or more threads blastx's path without it queues short query batches (a batch is the queries up to
//! 10,002 nucleotides) and searches them in waves of `threads * 4`; with the switch every batch
//! is a task of its own (spawned once `threads` batches follow it; the last `threads` batches of
//! the input are searched with the pool inside, side by side) and the results, the reader's
//! warnings and the stop at a failing batch are written in the reader's order. So the property
//! under test is that nothing the run writes
//! depends on it: standard output (or the `-out` file), standard error (byte for byte) and the
//! exit status equal those of the same search with the switch off, for two, three and four
//! threads (the bound of `threads * 4` unwritten batches is reached at two and three), outfmt 0,
//! 6 and 7, `-max_target_seqs 1`, a database (`-db`), an input of fewer batches than threads
//! (every batch searched with the pool inside), and an error of the reader in a later batch after
//! the reports of the batches before it. That the bytes equal NCBI's is the business
//! of the BLASTX fixtures.
//!
//! The queries are 55 pieces of AP027131 of 1,500 to 3,900 letters each and, in the middle, one
//! of 30,000 letters (more than two batches, so it takes the "large" path, searched with the
//! pool inside its task): about 13 batches. The subject is every third protein of AP027131
//! (`subject`), and the searches but one keep the hits of E-values up to 1e-5 (`blastx`): 51 of
//! the 56 queries hit, at about a quarter of the CPU time of the first 400 proteins at the
//! default E-value (0.4-0.5 s a search, against 1.5-1.8 s; local, 2026-10-25). At these thread
//! counts no choice of the flow depends on the subject (`LOSAT_X_BXUNITCAP` caps the batches only
//! above eight threads): its batches, the bound and the batches searched alone depend on the
//! queries and the threads. The E-value does change one rule: a batch searched with the pool
//! inside redoes its matches on the pool in rounds of 32 per thread (at least 64), and at 1e-5 its
//! matches fit one round, so one search at two threads keeps the default E-value (10: 698
//! matches in the two batches searched alone, about six rounds of 64 each, against 17; the 30 kb
//! query's batch, searched with the pool inside in both runs, adds 383 against 21). Later records
//! carry the reader's warnings: hyphens, a title that ends with 20 nucleotide letters, and invalid
//! residues.

#![cfg(feature = "parallel")]

use std::path::Path;

use crate::support::{
    argument, fasta, letters, losat, makeblastdb, records, scratch, write_fasta, LosatCommand,
    Record, Run, TempPath,
};

const SWITCH: (&str, &str) = ("LOSAT_X_BXFLOW", "1");
/// The switch off: the waves (the switch is in the strict set, so a run without it flows).
const OFF: (&str, &str) = ("LOSAT_X_BXFLOW", "0");

/// A FASTA file of `records` in a directory of its own: the directory and the file's path.
fn temp_fasta<T: AsRef<str>>(tag: &str, records: &[(T, Vec<u8>)]) -> (TempPath, String) {
    let dir = scratch("blastx-flow");
    let path = argument(&write_fasta(dir.join(format!("{tag}.fa")), records, 70));
    (dir, path)
}

/// 55 queries cut from AP027131, 1,500 to 3,900 letters each, and the 30,000-letter query
/// `long 30 kb` as record 25.
fn queries() -> Vec<Record> {
    let genome = letters(&fasta("AP027131.fasta"));
    let letters = genome.as_bytes();
    let mut records: Vec<Record> = (0..55)
        .map(|index| {
            let start = index * 10_000;
            let length = 1_500 + (index * 373) % 2_400;
            (
                format!("q{index} piece {start}"),
                letters[start..start + length].to_vec(),
            )
        })
        .collect();
    records.insert(
        25,
        ("long 30 kb".to_string(), letters[300_000..330_000].to_vec()),
    );
    records
}

/// The proteins of AP027131 as the subject: every third record of the fixture (199 of 595). They
/// are more than the 64 subjects of a task of the subject flow (`LOSAT_X_BXSUBJFLOW`), so a batch
/// searched with the pool inside runs them as the flow of four tasks, one per thread at four
/// threads, as the first 400 ran as seven.
fn subject() -> (TempPath, String) {
    let records: Vec<Record> = records(&fasta("AP027131.faa"))
        .into_iter()
        .step_by(3)
        .collect();
    temp_fasta("subject", &records)
}

/// The queries with the reader's warnings in later batches: hyphens in a line of record 30, a
/// title ending with 24 nucleotide letters at record 36, and invalid residues (digits and `X`)
/// in lines of record 44.
fn queries_with_warnings() -> Vec<Record> {
    let mut records = queries();
    records[30].1.insert(100, b'-');
    records[30].1.insert(101, b'-');
    records[36].0.push_str(" ACGTACGTTGCATGCAACGTACGT");
    records[44].1.splice(150..150, *b"123");
    records[44].1.splice(300..300, *b"XX");
    records
}

/// The report of a run: standard output, or the `-out` file.
fn report<'a>(run: &'a Run, file: &'a Option<Vec<u8>>) -> &'a [u8] {
    file.as_deref().unwrap_or(&run.stdout)
}

/// One `losat blastx` run with `args`, after `-evalue 1e-5` unless they set `-evalue` (fewer weak
/// hits for the redo; the switch does not read it), with `env` as its only variables that choose
/// a code path. The second value is the `-out` file, if the arguments name one.
fn blastx(args: &[&str], env: &[(&str, &str)]) -> (Run, Option<Vec<u8>>) {
    let mut command = losat();
    command.arg("blastx");
    if !args.contains(&"-evalue") {
        command.args(["-evalue", "1e-5"]);
    }
    let run = command.args(args).vars(env).run();
    let file = args
        .iter()
        .position(|&arg| arg == "-out")
        .map(|at| std::fs::read(args[at + 1]).unwrap_or_default());
    (run, file)
}

/// The run with the switch gives what the run without it gives (the report, standard error
/// byte for byte, the exit status); returns the run without it. Unless `fails`, that run must
/// have succeeded and written a report, so that the comparison cannot pass vacuously.
fn same_as_without(what: &str, args: &[&str], fails: bool) -> Run {
    let (reference, reference_file) = blastx(args, &[OFF]);
    if fails {
        assert_ne!(
            reference.code,
            Some(0),
            "{what}: the search must fail\n{}",
            reference.stderr
        );
    } else {
        assert_eq!(
            reference.code,
            Some(0),
            "{what}: the reference search failed\n{}",
            reference.stderr
        );
        assert!(
            !report(&reference, &reference_file).is_empty(),
            "{what}: the reference search wrote no report"
        );
    }
    let (run, file) = blastx(args, &[SWITCH]);
    assert_eq!(
        run.code, reference.code,
        "{what}: exit status\n{}",
        run.stderr
    );
    assert!(
        run.stdout == reference.stdout,
        "{what}: standard output differs ({} and {} bytes)",
        run.stdout.len(),
        reference.stdout.len()
    );
    assert!(file == reference_file, "{what}: the -out file differs");
    assert_eq!(run.stderr, reference.stderr, "{what}: standard error");
    reference
}

/// The number of distinct query ids (first column) of a tabular report.
fn query_ids(report: &[u8]) -> usize {
    let mut ids: Vec<&[u8]> = report
        .split(|&byte| byte == b'\n')
        .filter(|line| !line.is_empty() && !line.starts_with(b"#"))
        .filter_map(|line| line.split(|&byte| byte == b'\t').next())
        .collect();
    ids.sort_unstable();
    ids.dedup();
    ids.len()
}

fn assert_warnings(run: &Run) {
    let stderr = &run.stderr;
    for expected in [
        "Hyphens are invalid and will be ignored",
        "Title ends with at least 20 valid nucleotide characters",
        "Ignoring invalid residues at position(s)",
    ] {
        assert!(stderr.contains(expected), "no {expected:?}:\n{stderr}");
    }
}

// Two, three and four threads (the bound of `threads * 4` unwritten batches is reached at two and
// three) with each outfmt, on queries with the 30 kb query in the middle and the reader's
// warnings in later batches; the first at the default E-value (several rounds of the redo on the
// pool in the batches searched alone: module comment).
#[test]
fn every_thread_count_and_outfmt_gives_the_reports_without_the_switch() {
    let (_query_dir, query) = temp_fasta("q", &queries_with_warnings());
    let (_subject_dir, subject) = subject();
    for (threads, outfmt, evalue) in [
        ("2", "6", "10"),
        ("3", "6", "1e-5"),
        ("4", "6", "1e-5"),
        ("2", "7", "1e-5"),
        ("4", "7", "1e-5"),
        ("3", "0", "1e-5"),
    ] {
        let args = [
            "-query",
            &query,
            "-subject",
            &subject,
            "-evalue",
            evalue,
            "-outfmt",
            outfmt,
            "-num_threads",
            threads,
        ];
        let what = format!("threads {threads} outfmt {outfmt} evalue {evalue}");
        let run = same_as_without(&what, &args, false);
        assert_warnings(&run);
        if outfmt == "6" {
            assert!(query_ids(&run.stdout) >= 10, "{what}: too few queries hit");
        }
    }
}

// The same queries into an `-out` file (outfmt 0, whose prolog is written with the reports, and
// outfmt 6), at the thread count where the bound is reached.
#[test]
fn an_out_file_gives_the_report_without_the_switch() {
    let (_query_dir, query) = temp_fasta("q", &queries_with_warnings());
    let (_subject_dir, subject) = subject();
    for outfmt in ["0", "6"] {
        let dir = scratch("blastx-flow-out");
        let out_text = argument(&dir.join("out.txt"));
        let args = [
            "-query",
            &query,
            "-subject",
            &subject,
            "-outfmt",
            outfmt,
            "-num_threads",
            "2",
            "-out",
            &out_text,
        ];
        let run = same_as_without(&format!("-out outfmt {outfmt}"), &args, false);
        assert!(run.stdout.is_empty());
        assert_warnings(&run);
    }
}

// `-max_target_seqs 1`.
#[test]
fn one_target_sequence_gives_the_reports_without_the_switch() {
    let (_query_dir, query) = temp_fasta("q", &queries_with_warnings());
    let (_subject_dir, subject) = subject();
    for threads in ["2", "4"] {
        let args = [
            "-query",
            &query,
            "-subject",
            &subject,
            "-max_target_seqs",
            "1",
            "-outfmt",
            "6",
            "-num_threads",
            threads,
        ];
        let what = format!("max_target_seqs 1 threads {threads}");
        let run = same_as_without(&what, &args, false);
        // Queries still hit with one target each.
        assert!(query_ids(&run.stdout) >= 10, "{what}");
    }
}

// An error of the reader in a later batch: record 40 is `@@@@` (a line that is not plausible
// data), so the run ends there after the reports of the batches before it and the warnings
// before the record. Standard output, standard error and the exit status are those without the
// switch (the batches searched past the error are dropped).
#[test]
fn an_error_at_a_later_batch_comes_as_without_the_switch() {
    let (_subject_dir, subject) = subject();
    let mut records = queries_with_warnings();
    records.insert(40, ("bad record".to_string(), b"@@@@@@@@".to_vec()));
    let (_query_dir, query) = temp_fasta("bad", &records);
    for (threads, outfmt) in [("2", "6"), ("3", "6"), ("4", "0")] {
        let args = [
            "-query",
            &query,
            "-subject",
            &subject,
            "-outfmt",
            outfmt,
            "-num_threads",
            threads,
        ];
        let what = format!("error threads {threads} outfmt {outfmt}");
        let run = same_as_without(&what, &args, true);
        // The batches before the bad record were reported, with the warning of record 30.
        assert!(!run.stdout.is_empty(), "{what}: nothing reported");
        assert!(
            run.stderr.contains("Hyphens are invalid"),
            "{what}:\n{}",
            run.stderr
        );
    }
}

// A protein database made by `losat makeblastdb` as the subject, at three threads.
#[test]
fn a_database_gives_the_reports_without_the_switch() {
    let (_query_dir, query) = temp_fasta("q", &queries_with_warnings());
    let dir = scratch("blastx-flow-db");
    let (_subject_dir, proteins) = subject();
    let name = makeblastdb(Path::new(&proteins), "prot", &dir.join("subject"), &[]);
    let args = [
        "-query",
        &query,
        "-db",
        &name,
        "-outfmt",
        "6",
        "-num_threads",
        "3",
    ];
    let run = same_as_without("-db threads 3", &args, false);
    assert_warnings(&run);
}

#[test]
fn fewer_batches_than_threads_give_the_reports_without_the_switch() {
    // The first three pieces: one batch, and the first twelve: three batches. At four threads
    // every batch is one of the input's last `threads`, searched with the pool inside; at two the
    // first of the three is searched as a task of its own.
    let (_subject_dir, subject) = subject();
    for (count, threads) in [(3, "4"), (12, "4"), (12, "2")] {
        let records: Vec<_> = queries().into_iter().take(count).collect();
        let (_query_dir, query) = temp_fasta("few", &records);
        let args = [
            "-query",
            &query,
            "-subject",
            &subject,
            "-outfmt",
            "6",
            "-num_threads",
            threads,
        ];
        same_as_without(&format!("{count} queries, threads {threads}"), &args, false);
    }
}
