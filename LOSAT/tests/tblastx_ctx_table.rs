//! The context of a hit in the TBLASTX unit path from the `XContextTable` of blastp and blastx
//! (`LOSAT_X_TBXCTXTABLE`, `src/algorithm/tblastx/x_pair_par.rs`, module doc) on whole searches.
//!
//! The switch is in the strict set (`src/utils/xswitch.rs`): on unless it is `0`. It acts on the
//! units of the unit path: every hit that passes the two-hit test takes its context from a table
//! made once per batch instead of the binary search over the batch's frame bases.
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_query_info.c:219-243
//! The table gives the binary search's index for every offset (the lib test
//! `the_context_table_gives_the_binary_search_index`), so the property under test is that the
//! report does not depend on the switch; that reports equal NCBI's is the business of the fixture
//! comparisons. The inputs (pieces of MelaMJNV against 60,000 bases of PemoMJNVA) have frames of
//! 5,000 letters and more, so the unit path runs: one query (six contexts) and three queries in one
//! batch (eighteen). `[X_STATS] PAIRPAR ... ctx_tables=` (`LOSAT_X_STATS`) counts the batches
//! that took the table.

use std::path::PathBuf;

use crate::support::{
    counted_search, expect_counts, fasta, letters, scratch, write_fasta, TempPath,
};

const OFF: (&str, &str) = ("LOSAT_X_TBXCTXTABLE", "0");

/// The query and subject files in a directory of the test's own: `pieces` pieces of 20,000 bases
/// of MelaMJNV as the queries, the first 60,000 bases of PemoMJNVA as the subject.
struct Inputs {
    query: PathBuf,
    subject: PathBuf,
    _dir: TempPath,
}

impl Inputs {
    fn new(test: &str, pieces: usize) -> Self {
        let dir = scratch(&format!("losat-tblastx-ctx-table-{test}"));
        let mela = letters(&fasta("MelaMJNV.fasta"));
        let queries: Vec<(String, &str)> = (0..pieces)
            .map(|p| {
                (
                    format!("mela{p} MelaMJNV piece {p}"),
                    &mela[p * 20_000..(p + 1) * 20_000],
                )
            })
            .collect();
        let query = write_fasta(dir.join("q.fna"), &queries, 70);
        let pemo = letters(&fasta("PemoMJNVA.fasta"));
        let subject = write_fasta(
            dir.join("s.fna"),
            &[("pemo PemoMJNVA piece", &pemo[..60_000])],
            70,
        );
        Self {
            query,
            subject,
            _dir: dir,
        }
    }

    /// One TBLASTX search on standard output (`-outfmt 6`); returns the report and the batches
    /// that took the table (`ctx_tables`).
    fn tblastx(&self, threads: usize, switches: &[(&str, &str)]) -> (Vec<u8>, u64) {
        let (report, stderr) = counted_search(
            "tblastx",
            &self.query,
            &self.subject,
            &[],
            threads,
            switches,
        );
        let [tables] = expect_counts(&stderr, "[X_STATS] PAIRPAR ", ["ctx_tables"]);
        (report, tables)
    }
}

#[test]
fn the_context_table_gives_the_same_report() {
    for pieces in [1, 3] {
        let inputs = Inputs::new(&format!("same{pieces}"), pieces);
        for threads in [1, 2] {
            let what = format!("{pieces} queries, threads {threads}");
            let (off, tables) = inputs.tblastx(threads, &[OFF]);
            assert!(!off.is_empty(), "{what}: no hits");
            assert_eq!(tables, 0, "{what}: =0 makes no table");
            let (report, tables) = inputs.tblastx(threads, &[]);
            assert_eq!(report, off, "{what}: against =0");
            assert!(tables > 0, "{what}: its path did not run");
        }
    }
}
