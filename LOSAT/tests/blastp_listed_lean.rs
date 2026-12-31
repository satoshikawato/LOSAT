//! blastp `-db` reports with `LOSAT_X_BPLISTEDLEAN`
//! (`src/algorithm/blastp/blast_engine/database/x_listed_lean.rs`) on whole searches.
//!
//! The switch is in the strict set (`src/utils/xswitch.rs`): on unless its variable is `0`.
//! With it on, the reports of a `-db` search hold the titles
//! of the reported subjects only and read the letters of the listed subjects from their stored
//! residues, instead of one record (ASCII letters and title) per listed subject. These tests
//! compare the reports with the switch off and on (one search of all queries and the block search
//! of `LOSAT_X_BPQBLOCK`; pairwise, tabular with `stitle` and the rendered rows, Seq-align text and
//! XML); with `LOSAT_TIMING`, the `[TIMING] x_bplistedlean` line of each search of a run by default
//! shows that the lean path ran (and of a run with the switch off, that the records did). The
//! switch reads the titles search by search (`x_read_titles_lean` once per search), the same for a
//! block of the block search and for the search of all queries, so three queries of the fixture are
//! enough; the block search runs them in two blocks (`BLOCKS`).
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_seqalign.cpp:1569-1582

use std::path::{Path, PathBuf};

use crate::support::{
    fasta, losat, makeblastdb, records_between, scratch, LosatCommand, Run, TempPath,
};

/// A protein database of the fixture's subject proteome (`MejoMJNV.faa`, 124 sequences), made with
/// `losat makeblastdb` in a directory of this test; returns the directory, which is removed with
/// what is in it when the value is dropped, and the database name.
fn subject_database() -> (TempPath, PathBuf) {
    let dir = scratch("losat-bplistedlean");
    let name = dir.join("MejoMJNV");
    makeblastdb(&fasta("MejoMJNV.faa"), "prot", &name, &[]);
    (dir, name)
}

/// Three records of the fixture's query proteome (`MeenMJNV.faa`, a nimavirus related to the
/// subjects') from BDT62583.1 on, written to `dir`: BDT62583.1 (629 letters), whose preliminary
/// list's subjects all leave the final one, so that it reports no hits; BDT62584.1 (944) and
/// BDT62585.1 (918), which report the same five subjects, read once by a search of both. A search
/// of all three lists 53 subjects and reports 5.
fn queries(dir: &Path) -> PathBuf {
    let path = dir.join("queries.faa");
    let records = records_between(&fasta("MeenMJNV.faa"), "BDT62583.1", "BDT62585.1");
    std::fs::write(&path, records).unwrap();
    path
}

/// One blastp run of `query` against the database `db`, with `vars` as its only `LOSAT_*`
/// variables that choose a code path (and its `BATCH_SIZE`), at most 5 subjects per query (so that
/// subjects of the preliminary lists leave the final ones) and `-outfmt outfmt`; it must exit with
/// 0.
fn blastp(query: &Path, db: &Path, threads: u32, vars: &[(&str, &str)], outfmt: &str) -> Run {
    losat()
        .arg("blastp")
        .query(query)
        .db(db)
        .args([
            "-evalue",
            "0.001",
            "-max_target_seqs",
            "5",
            "-outfmt",
            outfmt,
        ])
        .threads(threads)
        .vars(vars)
        .ok()
}

/// How each search of a run with `LOSAT_TIMING` held its titles (`[TIMING] x_bplistedlean`), one
/// entry per search.
fn titles_held(run: &Run) -> Vec<&str> {
    run.stderr
        .lines()
        .filter_map(|line| line.strip_prefix("[TIMING] x_bplistedlean: titles="))
        .collect()
}

const TIMING: (&str, &str) = ("LOSAT_TIMING", "1");

/// The one search of all queries.
const ALL: &[(&str, &str)] = &[("LOSAT_X_BPQBLOCK", "0")];
/// The block search in two blocks of one query batch each: BDT62583.1 and BDT62584.1 (the batch
/// ends at the query that reaches 900 letters), then BDT62585.1. A search runs in blocks only when
/// it has more than one; at the default `BATCH_SIZE` the three queries are one batch.
const BLOCKS: &[(&str, &str)] = &[("BATCH_SIZE", "900"), ("LOSAT_X_BPQBLOCK", "1")];

#[test]
fn lean_reports_are_the_records_reports() {
    let (dir, db) = subject_database();
    let query = queries(&dir);
    // Each output format once, at one or two threads, in the search of all queries (`ALL`) or in
    // two blocks (`BLOCKS`).
    for (outfmt, threads, base) in [
        ("0", 2, ALL),
        ("7 qseqid sacc stitle qseq sseq btop ppos", 1, BLOCKS),
        (
            "6 qseqid sseqid stitle pident nident positive mismatch evalue bitscore",
            2,
            BLOCKS,
        ),
        ("8", 1, ALL),
        ("5", 2, BLOCKS),
    ] {
        let with = |extra: (&'static str, &'static str)| {
            base.iter().copied().chain([extra]).collect::<Vec<_>>()
        };
        let what = format!("outfmt {outfmt} threads {threads} {base:?}");
        let off = blastp(
            &query,
            &db,
            threads,
            &with(("LOSAT_X_BPLISTEDLEAN", "0")),
            outfmt,
        );
        assert!(!off.stdout.is_empty(), "{what}: the queries have rows");
        let on = blastp(
            &query,
            &db,
            threads,
            &with(("LOSAT_X_BPLISTEDLEAN", "1")),
            outfmt,
        );
        assert!(on.stdout == off.stdout, "{what}: report");
        assert_eq!(on.stderr, off.stderr, "{what}: standard error");
        // By default every search holds the lean titles. Outfmt 5 and 7 have rules of their own
        // for blocks: a case of `BLOCKS` runs in two blocks, a `[TIMING] blastp_total` line each.
        let timing = blastp(&query, &db, threads, &with(TIMING), outfmt);
        assert!(timing.stdout == off.stdout, "{what}: report by default");
        let searches = timing.lines("[TIMING] blastp_total:");
        let expected = if base == BLOCKS { 2 } else { 1 };
        assert_eq!(searches, expected, "{what}: {}", timing.stderr);
        assert_eq!(
            titles_held(&timing),
            vec!["lean"; expected],
            "{what}: {}",
            timing.stderr
        );
    }
    let off = [ALL, &[("LOSAT_X_BPLISTEDLEAN", "0"), TIMING]].concat();
    let off = blastp(&query, &db, 1, &off, "6");
    assert_eq!(titles_held(&off), ["records"], "=0: {}", off.stderr);
}
