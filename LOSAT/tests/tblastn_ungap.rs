//! The byte-table walks of tblastn's two-hit ungapped extension (`LOSAT_X_TBNUNGAP`,
//! `src/algorithm/tblastn/search_init.rs`, `x_tbn_ungap`) on whole searches.
//!
//! The switch is in the strict set (`src/utils/xswitch.rs`): on unless it is `0`.
//! It acts on every word finder of a matrix (class `always`, no `LOSAT_X_REACH` mark): BLOSUM62
//! (tblastn's default) takes its own table, another `-matrix` the walks with that matrix's table
//! (`x_ungapped_fast::matrix_table`); every matrix has one (unit test
//! `every_matrix_takes_the_byte_table_walks` of `search_init_tests.rs`).
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:1088-1096
//! The walks give the reference's result for every extension (the unit test of `search_init.rs`
//! compares them with the reference in one process, with every matrix), so the property under test
//! is that the report does not depend on the switch, with BLOSUM62 and with other matrices
//! (BLOSUM45, PAM30, each with its own byte table); that reports equal NCBI's is the business of
//! the fixture comparisons. `LOSAT_X_REACH` records no side of the switch. The input (the first 40
//! proteins of AvCLPV against its genome) gives extensions and HSPs.

use std::path::PathBuf;

use crate::support::{fasta, first_records, losat, scratch, LosatCommand, Reach, TempPath};

const SWITCH: &str = "LOSAT_X_TBNUNGAP";
const OFF: (&str, &str) = ("LOSAT_X_TBNUNGAP", "0");
/// The proteins of the query.
const PROTEINS: usize = 40;

/// The query file (the first `PROTEINS` records of AvCLPV.faa), in a directory of the test's own.
struct Inputs {
    query: PathBuf,
    _dir: TempPath,
}

impl Inputs {
    fn new(test: &str) -> Self {
        let dir = scratch(&format!("losat-tblastn-ungap-{test}"));
        let query = dir.join("q.faa");
        std::fs::write(&query, first_records(&fasta("AvCLPV.faa"), PROTEINS)).unwrap();
        Self { query, _dir: dir }
    }

    /// One tblastn search of the AvCLPV genome on standard output (`-outfmt 6`) with `matrix`;
    /// returns the report and the sides of the switch the run took.
    fn tblastn(
        &self,
        matrix: &str,
        threads: u32,
        switches: &[(&str, &str)],
    ) -> (Vec<u8>, (bool, bool)) {
        let reach = Reach::new("tblastn_ungap");
        let mut variables = switches.to_vec();
        variables.push(reach.var());
        let run = losat()
            .vars(&variables)
            .arg("tblastn")
            .query(&self.query)
            .subject(fasta("AvCLPV.fasta"))
            .args(["-matrix", matrix])
            .args(if matrix == "BLOSUM45" {
                // The options this case has run with since the test was written.
                &["-word_size", "2", "-comp_based_stats", "0"][..]
            } else {
                &[][..]
            })
            .args(["-outfmt", "6"])
            .threads(threads)
            .ok();
        (run.stdout, reach.sides(SWITCH))
    }
}

/// BLOSUM62 (at 1 and 2 threads), BLOSUM45 and PAM30 (at 1 thread, each with its own table) take
/// the byte-table walks: the default's report is `=0`'s, and neither run records a side.
#[test]
fn the_byte_table_walks_give_the_same_report() {
    let inputs = Inputs::new("same");
    for (matrix, threads) in [
        ("BLOSUM62", &[1, 2][..]),
        ("BLOSUM45", &[1][..]),
        ("PAM30", &[1][..]),
    ] {
        for &threads in threads {
            let (off, off_side) = inputs.tblastn(matrix, threads, &[OFF]);
            assert!(!off.is_empty(), "{matrix} threads {threads}: no hits");
            assert_eq!(
                off_side,
                (false, false),
                "{matrix} threads {threads}: =0's side"
            );
            let (report, reached) = inputs.tblastn(matrix, threads, &[]);
            assert_eq!(
                reached,
                (false, false),
                "{matrix} threads {threads}: default's side (class always)"
            );
            assert_eq!(report, off, "{matrix} threads {threads}: against =0");
        }
    }
}
