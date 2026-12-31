//! The composition-based redo of tblastn taken match by match, largest first
//! (`LOSAT_X_TBNREDOLPT`, `src/algorithm/tblastn/stage_d_pipeline.rs`, `x_redo_lpt`) on whole
//! searches.
//!
//! The switch is in the strict set (`src/utils/xswitch.rs`): on unless it is `0`. Its rule is
//! `parallel_redo`'s in `stage_d_pipeline.rs`: the redo of a query batch runs on the search pool
//! with two or more threads (any number: a limit of 16 came off once the reap index made the
//! longest match the redo's floor) and two or more (query, subject) matches, except the
//! Smith-Waterman redo of e-value mode, which reads the heaps; there it takes every chunk, also
//! one with fewer than two matches to redo (#2083 folded that chunk rule: such a chunk took the
//! `par_iter` that `=0` runs). At one thread, with one match or in the Smith-Waterman redo of
//! e-value mode the redo stays on the calling thread, the rule's reference side.
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_kappa.c:3448-3451
//! The order changes only which thread redoes which match, and when (the unit tests of
//! `stage_d_pipeline.rs` compare the scope with the `par_iter` path in one process); either way
//! the matches are applied in list order. So the property under test is that the report depends
//! neither on the switch nor on the thread count; that reports equal NCBI's is the business of the
//! fixture comparisons. `LOSAT_X_REACH` shows the side each run took. Two inputs:
//! - the first 40 proteins of AvCLPV against its genome cut into 42 pieces of 10 kb: two query
//!   batches of 429 and 415 matches, more than one chunk holds at 2 threads (64) and at 4 (128),
//!   every chunk with matches to redo;
//! - its proteins 2 and 21 against the genome cut into 416 pieces of 1 kb with
//!   `-max_target_seqs 2`: 146 matches; once both heaps are full, early termination leaves
//!   matches out before their chunk starts (at 2 threads 8 of the second chunk's 64 are redone,
//!   by the new path with the others' slots empty, and none of the third chunk's 18, which the new
//!   path takes with no task; at 4 threads none of the second chunk's 18).

use std::path::PathBuf;

use crate::support::{fasta, letters, losat, scratch, write_fasta, LosatCommand, Reach, TempPath};

const SWITCH: &str = "LOSAT_X_TBNREDOLPT";
const OFF: (&str, &str) = ("LOSAT_X_TBNREDOLPT", "0");

/// The query file (the records of AvCLPV.faa at `proteins`, 0-based) and the subject file (the
/// AvCLPV genome in pieces of `piece` bases), in a directory of the test's own.
struct Inputs {
    _dir: TempPath,
    query: PathBuf,
    subject: PathBuf,
}

impl Inputs {
    fn new(test: &str, proteins: &[usize], piece: usize) -> Self {
        let dir = scratch(&format!("losat-tblastn-redo-lpt-{test}"));
        let query = dir.join("q.faa");
        let text = std::fs::read_to_string(fasta("AvCLPV.faa")).unwrap();
        let starts: Vec<usize> = text.match_indices('>').map(|(at, _)| at).collect();
        let record = |index: usize| {
            &text[starts[index]..starts.get(index + 1).copied().unwrap_or(text.len())]
        };
        let picked: String = proteins.iter().map(|&index| record(index)).collect();
        std::fs::write(&query, picked).unwrap();
        let bases = letters(&fasta("AvCLPV.fasta"));
        let pieces: Vec<(String, &[u8])> = bases
            .as_bytes()
            .chunks(piece)
            .enumerate()
            .map(|(index, piece)| (format!("p{index}"), piece))
            .collect();
        let subject = write_fasta(dir.join("pieces.fna"), &pieces, piece);
        Self {
            _dir: dir,
            query,
            subject,
        }
    }

    /// One tblastn search on standard output (`-outfmt 6`) keeping `targets` subjects per query;
    /// returns the report and the sides of the switch the run took.
    fn tblastn(
        &self,
        targets: u32,
        threads: u32,
        switches: &[(&str, &str)],
    ) -> (Vec<u8>, (bool, bool)) {
        let reach = Reach::new("tblastn_redo_lpt");
        let mut variables = switches.to_vec();
        variables.push(reach.var());
        let run = losat()
            .arg("tblastn")
            .query(&self.query)
            .subject(&self.subject)
            .args(["-max_target_seqs", &targets.to_string()])
            .args(["-outfmt", "6"])
            .threads(threads)
            .vars(&variables)
            .ok();
        (run.stdout, reach.sides(SWITCH))
    }
}

/// At 2, 4 and 17 threads the redo of each query batch takes the new path (on the pool), at 1
/// thread the reference side of `parallel_redo`'s rule (the calling thread); every report is the
/// one-thread report of `=0`, and `=0` records no side.
#[test]
fn the_redo_largest_first_gives_the_same_report() {
    let proteins: Vec<usize> = (0..40).collect();
    let inputs = Inputs::new("same", &proteins, 10_000);
    for targets in [500, 1] {
        let (reference, _) = inputs.tblastn(targets, 1, &[OFF]);
        assert!(!reference.is_empty(), "targets {targets}: no hits");
        for (threads, side) in [
            (1, (false, true)),
            (2, (true, false)),
            (4, (true, false)),
            (17, (true, false)),
        ] {
            let (off, off_side) = inputs.tblastn(targets, threads, &[OFF]);
            assert_eq!(
                off_side,
                (false, false),
                "targets {targets} threads {threads}: =0's side"
            );
            assert_eq!(
                off, reference,
                "targets {targets} threads {threads}: =0 against one thread"
            );
            let (report, reached) = inputs.tblastn(targets, threads, &[]);
            assert_eq!(
                reached, side,
                "targets {targets} threads {threads}: default's side"
            );
            assert_eq!(
                report, reference,
                "targets {targets} threads {threads}: against =0"
            );
        }
    }
}

/// With matches that early termination leaves out before their chunk starts, the new path runs
/// with empty slots, and a chunk with none left to redo runs it with no task (since #2083: such a
/// chunk took the `par_iter` of `=0`), so at 2 and 4 threads only the new side is recorded and at
/// 1 thread the reference side of `parallel_redo`'s rule; every report is the one-thread report
/// of `=0`, and `=0` records no side.
#[test]
fn matches_left_out_before_their_chunk_give_the_same_report() {
    let inputs = Inputs::new("ended", &[1, 20], 1_000);
    let (reference, _) = inputs.tblastn(2, 1, &[OFF]);
    assert!(!reference.is_empty(), "no hits");
    for (threads, side) in [(1, (false, true)), (2, (true, false)), (4, (true, false))] {
        let (off, off_side) = inputs.tblastn(2, threads, &[OFF]);
        assert_eq!(off_side, (false, false), "threads {threads}: =0's side");
        assert_eq!(off, reference, "threads {threads}: =0 against one thread");
        let (report, reached) = inputs.tblastn(2, threads, &[]);
        assert_eq!(reached, side, "threads {threads}: default's side");
        assert_eq!(report, reference, "threads {threads}: against =0");
    }
}
