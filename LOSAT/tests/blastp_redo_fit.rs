//! blastp's redone HSP lists (`src/algorithm/blastp/x_redo_fit.rs`) on whole searches.
//!
//! The composition-based redo builds each redone HSP list with room for exactly its alignments.
//! Every test states the default it runs with: the reference is the one-thread search of all
//! queries (`LOSAT_X_BPQBLOCK=0`, where one line per search is counted). These tests compare the
//! reports, alone and with the block search of `LOSAT_X_BPQBLOCK`, at one, four, eight and sixteen
//! threads, with the reference (that the reports equal NCBI's is the business of the frozen
//! fixtures), and check from the
//! `[TIMING] x_bpredofit: lists=<n> hsps=<m>` lines that lists were built that way, not only that
//! the report is equal.
//! The switch acts on each query's lists, so three queries of the fixture are enough (`queries`),
//! each its own query batch (`BATCH`); the block test sets the blocks' letters so that there are
//! two and three blocks. `blastp_redo_par.rs` runs all the fixture's queries (batches of 3,000
//! letters) at one and four threads: a query without a preliminary list and batches of many
//! queries.
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_kappa.c:321-356

use std::path::Path;

use crate::support::{fasta, losat, records_between, LosatCommand, TempFile};

const BLOCKS_OFF: (&str, &str) = ("LOSAT_X_BPQBLOCK", "0");
/// Each query its own batch: the three queries of `queries` have 629, 944 and 918 letters.
const BATCH: (&str, &str) = ("BATCH_SIZE", "500");

/// Three records of the fixture's query proteome (`MeenMJNV.faa`) from BDT62583.1 on, written to a
/// directory of the test `tag` (removed with the file when the value is dropped): BDT62583.1 (629
/// letters), which has preliminary matches but none within the E-value after the redo (no hits),
/// then BDT62584.1 (944) and BDT62585.1 (918), which have hits.
fn queries(tag: &str) -> TempFile {
    let text = records_between(&fasta("MeenMJNV.faa"), "BDT62583.1", "BDT62585.1");
    let path = TempFile::new(&format!("losat-bpredofit-{tag}"), "queries.faa");
    std::fs::write(&path, text).unwrap();
    path
}

/// One blastp run of `query` against the fixture's subject proteome (`MejoMJNV.faa`, a nimavirus
/// related to the queries') with the given variables as its only `LOSAT_*` variables that choose
/// a code path, and `extra` arguments.
/// `BATCH_SIZE` is the test's own. The run must exit with 0. Returns the standard output and the
/// (lists, HSPs) that the `[TIMING] x_bpredofit` lines report, one per search of a query set.
fn blastp(
    query: &Path,
    threads: u32,
    vars: &[(&str, &str)],
    extra: &[&str],
) -> (Vec<u8>, Vec<(usize, usize)>) {
    let run = losat()
        .arg("blastp")
        .query(query)
        .subject(fasta("MejoMJNV.faa"))
        .args(["-evalue", "0.001"])
        .threads(threads)
        .args(extra)
        .env("LOSAT_TIMING", "1")
        .vars(vars)
        .ok();
    let fitted = run
        .stderr
        .lines()
        .filter_map(|line| line.strip_prefix("[TIMING] x_bpredofit: lists="))
        .map(|counts| {
            let (lists, hsps) = counts.split_once(" hsps=").expect("lists and HSPs");
            (
                lists.parse().expect("a count of lists"),
                hsps.parse().expect("a count of HSPs"),
            )
        })
        .collect();
    (run.stdout, fitted)
}

#[test]
fn fitted_redone_lists_give_the_reports_of_the_one_thread_search() {
    let query = queries("reports");
    for outfmt in ["6", "0"] {
        let (reference, _) = blastp(&query, 1, &[BATCH, BLOCKS_OFF], &["-outfmt", outfmt]);
        assert!(!reference.is_empty(), "the queries have a report");
        for threads in [1, 4, 8, 16] {
            let vars = &[BATCH, BLOCKS_OFF][..];
            let (report, fitted) = blastp(&query, threads, vars, &["-outfmt", outfmt]);
            assert!(
                report == reference,
                "{vars:?} outfmt {outfmt} threads {threads}: the report differs"
            );
            assert_eq!(
                fitted.len(),
                1,
                "{vars:?} outfmt {outfmt} threads {threads}: {fitted:?}"
            );
            let (lists, hsps) = fitted[0];
            assert!(
                lists > 0 && hsps >= lists,
                "{vars:?} outfmt {outfmt} threads {threads}: {fitted:?}"
            );
        }
    }
}

#[test]
fn fitted_redone_lists_in_query_blocks_give_the_rows_of_the_search_of_all_queries() {
    let query = queries("blocks");
    let (reference, _) = blastp(&query, 1, &[BATCH, BLOCKS_OFF], &["-outfmt", "6"]);
    for threads in [1, 4, 8, 16] {
        // Blocks of 1,500 letters (BDT62583.1 and BDT62584.1, two batches, then BDT62585.1), as the
        // default blocks of 50,000 letters hold several batches; and one batch per block.
        for (vars, blocks) in [
            (&[BATCH, ("LOSAT_X_BPQBLOCK", "1500")][..], 2),
            (&[BATCH, ("LOSAT_X_BPQBLOCK", "1")][..], 3),
        ] {
            let (rows, fitted) = blastp(&query, threads, vars, &["-outfmt", "6"]);
            assert!(rows == reference, "threads {threads} {vars:?}: rows differ");
            assert_eq!(
                fitted.len(),
                blocks,
                "threads {threads} {vars:?}: one line per block, {fitted:?}"
            );
            assert!(
                fitted.iter().map(|(lists, _)| lists).sum::<usize>() > 0,
                "threads {threads} {vars:?}: no list fitted: {fitted:?}"
            );
        }
    }
}
