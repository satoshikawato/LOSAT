//! The first reading of LOSAT_X_QSTREAM (each query record's length) read in parts at record starts
//! by the search's threads (`src/algorithm/blastn/blast_engine/x_query_scan_par.rs`) on whole
//! searches.
//!
//! The parts have no switch of their own: wherever LOSAT_X_QSTREAM acts, at two threads or more on
//! unix with the `parallel` feature and on a file of `LOSAT_X_QSCANPARMIN` bytes or more (4 MiB; 0
//! here, so that a small file is cut), the first reading is in parts, and it falls back to one
//! thread on a `\r`, a gap line (`>?`), a reader error and the like. (`LOSAT_X_QSCANPAR` was folded
//! into LOSAT_X_QSTREAM on 2026-11-01.) Since 2026-11-03 the second reading reads the same parts
//! again on the search's threads, each by a reader that starts at the part's line and record. It
//! changes who reads the lengths and the records, not them, so the property under test is that
//! nothing a run writes depends on the thread count (exit status, report and standard error), and
//! that the parts were taken where the rule says so: `scan_par=1` in the `[X_STATS] QSTREAM` line
//! (printed with `LOSAT_X_STATS`), `scan_par=0` at one thread and on the fallback files. The
//! searches keep LOSAT_X_QSTREAM acting: small batches (`BATCH_SIZE`; the query files are far above
//! two batches). Cases: 240 pieces of two genomes (lower case, `N` runs, a line with digits that
//! the reader warns about, records without letters and without ids) with dc-megablast, megablast
//! and blastn against a subject file (`-subject`) at one, two and four threads and against a
//! database (`-db`) at four (dc-megablast and megablast); the same file with `\r\n` line ends, with
//! a gap line (`>?`) and with a reader error in its last record, where the one-thread reading is
//! kept. That those bytes equal NCBI's is the business of the fixture suites.

use std::path::Path;

use crate::support::nucl::many_queries;
use crate::support::{fasta, losat, makeblastdb, scratch, LosatCommand, Run};

/// Every file is cut, whatever its size (tuning).
const ANY_SIZE: (&str, &str) = ("LOSAT_X_QSCANPARMIN", "0");

/// 240 pieces of LC738874 and Sakai of 200 to 2,600 letters in lines of 50 to 80, every fifth with
/// a run of `N` and lower case letters; a line with digits (the reader's warning), a record without
/// letters and one without an id; `tail` appended.
fn query_text(tail: &[u8]) -> Vec<u8> {
    let mut text = many_queries(240, |i| match i {
        33 => b"ACGT12ACGT\n",
        90 => b">without letters\n",
        _ => b"",
    });
    text.extend_from_slice(tail);
    text
}

/// One search of `query` with `target` (`-subject FILE` or `-db NAME`) and `task`, `-outfmt 6`,
/// `BATCH_SIZE` 20,000, `ANY_SIZE` and the given variables.
fn search(query: &Path, target: [&str; 2], task: &str, threads: u32, vars: &[(&str, &str)]) -> Run {
    losat()
        .arg("blastn")
        .args(["-task", task])
        .query(query)
        .args(target)
        .args(["-outfmt", "6"])
        .threads(threads)
        .env("BATCH_SIZE", "20000")
        .env(ANY_SIZE.0, ANY_SIZE.1)
        .vars(vars)
        .run()
}

/// The value of `field` (`scan_par`) in the one `[X_STATS] QSTREAM` line of `run`'s standard error,
/// which is left without the `[X_STATS]` lines.
fn take_stats(run: &mut Run, field: &str) -> String {
    let line = run
        .stderr
        .lines()
        .find(|line| line.starts_with("[X_STATS] QSTREAM "))
        .map(str::to_owned);
    let mut stats = run.take_stats("QSTREAM");
    let line = line.expect("one QSTREAM line");
    assert!(line.ends_with(" off=none"), "QSTREAM acted: {line}");
    stats
        .remove(field)
        .unwrap_or_else(|| panic!("no {field} in: {line}"))
}

/// For `query` against `target` with `task`: the run at one thread, then the runs at `threads`
/// with `LOSAT_X_STATS`, the same exit status, report and standard error (without the stats
/// lines); the first reading was in parts (`scan_par=1`) at two threads or more where `own`, else
/// not.
fn check(query: &Path, target: [&str; 2], task: &str, threads: &[u32], own: bool) {
    let expected = search(query, target, task, 1, &[]);
    for &n in threads {
        let mut run = search(query, target, task, n, &[("LOSAT_X_STATS", "1")]);
        let what = format!("{task} {target:?} threads {n}");
        let scan_par = take_stats(&mut run, "scan_par");
        assert_eq!(run.code, expected.code, "{what}: exit status");
        assert!(run.stdout == expected.stdout, "{what}: the report differs");
        assert_eq!(run.stderr, expected.stderr, "{what}: standard error");
        // The parts are read with `read_at` of `std::os::unix::fs::FileExt` and need the `parallel`
        // feature: elsewhere (Windows, WebAssembly) the first reading stays on one thread
        // (module doc of `x_query_scan_par.rs`).
        let took = own && n >= 2 && cfg!(all(unix, feature = "parallel"));
        assert_eq!(scan_par, if took { "1" } else { "0" }, "{what}: scan_par");
    }
}

#[test]
fn the_parts_give_the_reports_of_the_one_thread_reading() {
    let dir = scratch("losat-qscan-subject");
    let query = dir.join("q.fa");
    std::fs::write(&query, query_text(b"")).expect("write the queries");
    let subject = fasta("LC738868.fasta");
    let target = ["-subject", subject.to_str().unwrap()];
    check(&query, target, "dc-megablast", &[1, 2, 4], true);
    check(&query, target, "megablast", &[1, 2, 4], true);
    check(&query, target, "blastn", &[1, 4], true);
}

#[test]
fn a_database_search_gives_the_same_bytes() {
    let dir = scratch("losat-qscan-db");
    let query = dir.join("q.fa");
    std::fs::write(&query, query_text(b"")).expect("write the queries");
    let mut set = Vec::new();
    for name in ["LC738868", "LC738869", "LC738874"] {
        set.extend(std::fs::read(fasta(&format!("{name}.fasta"))).unwrap());
    }
    std::fs::write(dir.join("set.fna"), set).unwrap();
    let db = makeblastdb(&dir.join("set.fna"), "nucl", &dir.join("set"), &[]);
    check(&query, ["-db", &db], "dc-megablast", &[4], true);
    check(&query, ["-db", &db], "megablast", &[4], true);
}

#[test]
fn a_file_with_cr_a_gap_line_or_a_reader_error_keeps_the_one_thread_reading() {
    let dir = scratch("losat-qscan-fallback");
    let subject = fasta("LC738868.fasta");
    let target = ["-subject", subject.to_str().unwrap()];
    let crlf: Vec<u8> = query_text(b"")
        .iter()
        .flat_map(|&byte| {
            if byte == b'\n' {
                vec![b'\r', b'\n']
            } else {
                vec![byte]
            }
        })
        .collect();
    let query = dir.join("crlf.fa");
    std::fs::write(&query, crlf).expect("write the queries");
    check(&query, target, "dc-megablast", &[4], false);
    // A gap line, whose length the reader makes `N`s of.
    let query = dir.join("gap.fa");
    std::fs::write(
        &query,
        query_text(b">gapped\nACGTACGTAC\n>?40\nACGTACGTAC\n"),
    )
    .expect("write the queries");
    check(&query, target, "dc-megablast", &[4], false);
    // A line of mostly invalid letters ends the reading with an error in the last record (an
    // exit that writes no reach file: the bytes alone).
    let query = dir.join("error.fa");
    std::fs::write(&query, query_text(b">bad\n%%%%%%%%%%%%%%%%\n")).expect("write the queries");
    let expected = search(&query, target, "dc-megablast", 1, &[]);
    assert_ne!(
        expected.code,
        Some(0),
        "the error file: {}",
        expected.stderr
    );
    let again = search(&query, target, "dc-megablast", 4, &[]);
    assert_eq!(again, expected);
}
