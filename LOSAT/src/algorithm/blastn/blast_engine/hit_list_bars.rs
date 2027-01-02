//! What the full preliminary hit lists still take, read by the threads that search: a subject's
//! HSPs that the hit lists of all their queries will reject are dropped where they are found,
//! instead of waiting for the hand-over in the order of the subjects. Two kinds of lists come to the
//! hit lists without that look: a long sequence's whose chunks are merged after the hand-over
//! (`HandOver::Apart`; its HSPs have no e-value before), and a list searched again at the hand-over.
//!
//! No NCBI counterpart (which results wait for LOSAT's hand-over): NCBI's threads write each list to
//! the HSP stream when it is found (blast_engine.c:1553-1554).
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:3243-3298
//!
//! Why the hit lists do not change:
//!
//! - once a hit list is full and a heap, `HitList::update` only compares a list with the heap's
//!   root, the worst list kept, by the best e-value, then the score of the first HSP by e-value,
//!   then the ordinal id (`compare_hsp_lists`), and returns when the root is before it. It changes
//!   nothing then, so a list that would be rejected need not come;
//! - a list takes the root's place only when it is not after the root in that order, which is total
//!   (the ordinal ids differ and no e-value is a NaN: a search space times the exponential of a
//!   finite number). So the root only goes towards better lists, and a list that is after any
//!   earlier root is after the root at its own hand-over: a thread may read an old bar;
//! - a list's first HSP by e-value has the best e-value, and the best score of the HSPs with that
//!   e-value, so a list is after the root exactly when each of its HSPs is, taken alone. Where a
//!   bar does not decide (an equal e-value, an equal score, whose order the ordinal ids give), the
//!   list is kept and the hit list decides.

use std::sync::atomic::{AtomicU64, Ordering};

use super::{HitList, PrelimHit, PrelimHspList};
use crate::common::{evalue_comp, BEST_EVALUE_START};

/// Marks a bar that is a score: the sign bit, which no e-value has.
const SCORE: u64 = 1 << 63;

/// One bar per query of the batch: 0 while its hit list takes every list; the bits of the root's
/// best e-value; or, where that e-value is one of those that compare as equal to 0
/// (`evalue_comp`), `SCORE` and the root's first score.
pub(super) struct HitListBars(Vec<AtomicU64>);

impl HitListBars {
    pub(super) fn new(num_queries: usize) -> Self {
        Self((0..num_queries).map(|_| AtomicU64::new(0)).collect())
    }

    /// The bar of `query` after an update of its hit list.
    #[inline]
    pub(super) fn raise(&self, query: usize, hit_list: &HitList<PrelimHspList>) {
        if !hit_list.heapified {
            return;
        }
        let Some(root) = hit_list.hsplist_array.first() else {
            return;
        };
        debug_assert!(!root.best_evalue.is_nan());
        let bar = if is_zero(root.best_evalue) {
            root.hsps
                .first()
                .map_or(0, |hit| SCORE | u64::from(hit.prelim_score.max(0) as u32))
        } else {
            root.best_evalue.to_bits()
        };
        // Most lists are rejected and leave the root: the threads that read the bar keep their copy.
        if self.0[query].load(Ordering::Relaxed) != bar {
            self.0[query].store(bar, Ordering::Relaxed);
        }
    }

    /// Whether `hit`, alone in its list, is after the root of its query's hit list.
    #[inline]
    fn rejects(&self, hit: &PrelimHit) -> bool {
        let Some(bar) = self.0.get(hit.query_idx as usize) else {
            return false;
        };
        match bar.load(Ordering::Relaxed) {
            0 => false,
            bar if bar & SCORE != 0 => {
                !is_zero(hit.prelim_evalue) || i64::from(hit.prelim_score) < (bar ^ SCORE) as i64
            }
            bar => {
                let evalue = f64::from_bits(bar);
                // A list's best e-value is at most `BEST_EVALUE_START`.
                hit.prelim_evalue > evalue && evalue < BEST_EVALUE_START
            }
        }
    }

    /// Drops a subject's HSPs when the hit lists of all their queries will reject them. A subject
    /// with one HSP that is not rejected keeps every HSP. Where no hit list is full, the look at
    /// the first HSP's bar is all that it costs.
    #[inline]
    pub(super) fn drop_rejected(&self, hits: &mut Vec<PrelimHit>) {
        if hits.iter().all(|hit| self.rejects(hit)) {
            *hits = Vec::new();
        }
    }
}

/// Whether an e-value compares as equal to 0.
#[inline]
fn is_zero(evalue: f64) -> bool {
    evalue_comp(evalue, 0.0).is_eq()
}

#[cfg(test)]
#[path = "hit_list_bars_tests.rs"]
mod tests;
