//! The Newton results computed ahead stay in the batch they were solved in, and those not taken are
//! dropped at the next prefetch (NEWTONBATCH and NEWTONDROP,
//! `src/core/composition_adjustment/x_newton_lanes.rs` `prefetch`), on whole TBLASTN searches.
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/composition_adjustment/redo_alignment.c:1143-1143
//! TBLASTN's redo walks a match's windows once, in order, and solves the Newton problems of the
//! coming windows ahead (Newton lanes); a result is taken only by the call with the same input
//! bits, and a call whose result is missing solves its problem itself with the same bits. The
//! results of earlier windows not taken when the next windows are solved ahead (HSPs found
//! contained in the redo) are never asked for again. The test compares the report with NCBI's and
//! reads the `[X_STATS] NEWTONLANES` and `[X_STATS] NEWTONDROP` lines (`LOSAT_X_STATS=1`).
//!
//! The queries are the 115 proteins of `tests/fasta/PemoMJNVA.faa`; the subject is
//! `tests/fasta/MelaMJNV.fasta` (63 of the 2,999 results computed ahead are not taken).
//! `tests/fixtures/tblastn_newton_drop.outfmt6` is the standard output of NCBI BLAST+ 2.17.0
//! `tblastn -query PemoMJNVA.faa -subject MelaMJNV.fasta -outfmt 6`.

use crate::support::{counted_search, counts, fasta, fixture};

/// The report is NCBI's at one, four, eight and sixteen threads, with the same results computed
/// ahead and taken; some of the results not taken are dropped. On a pool a thread counts the results
/// it drops at its next prefetch, so those left after its last prefetch are not counted.
#[test]
fn dropping_results_not_taken_keeps_ncbis_report() {
    let (query, subject) = (fasta("PemoMJNVA.faa"), fasta("MelaMJNV.fasta"));
    let frozen = std::fs::read(fixture("tblastn_newton_drop.outfmt6")).expect("NCBI's report");
    let mut one_thread = None;
    for threads in [1, 4, 8, 16] {
        let (report, stderr) = counted_search("tblastn", &query, &subject, &[], threads, &[]);
        assert!(
            report == frozen,
            "{threads} threads: the report is not NCBI's"
        );
        let names = ["prefetched", "hits", "misses", "unused"];
        let lanes = counts(&stderr, "[X_STATS] NEWTONLANES ", names).expect("the lanes' line");
        assert_eq!(
            lanes,
            *one_thread.get_or_insert(lanes),
            "{threads} threads: the results computed ahead and taken differ"
        );
        let unused = lanes[3];
        let [dropped] =
            counts(&stderr, "[X_STATS] NEWTONDROP ", ["dropped"]).expect("the drop's line");
        assert!(
            dropped > 0 && dropped <= unused,
            "{threads} threads: {dropped} dropped of {unused}"
        );
    }
}
