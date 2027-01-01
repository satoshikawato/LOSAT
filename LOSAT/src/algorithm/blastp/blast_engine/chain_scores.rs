//! The scores of the chains of a query's ungapped alignments (`s_ChainingAlignment`'s pair loop).
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:3551-3626

use super::InitHSP;

/// The chained alignments' starts and best chain scores, one column each, so that the loop over the
/// pairs reads three arrays in order and the compiler can take several pairs at once. NCBI's
/// `BlastInitHSPNode` also links the next alignment of the chain, which nothing reads.
#[derive(Default)]
pub(super) struct ChainScores {
    q_start: Vec<i32>,
    s_start: Vec<i32>,
    best: Vec<i32>,
}

impl ChainScores {
    pub(super) fn clear(&mut self) {
        self.q_start.clear();
        self.s_start.clear();
        self.best.clear();
    }

    /// The best score of a chain that starts at each of `hsps` (one context's, in the order of the
    /// chaining).
    pub(super) fn best_scores(
        &mut self,
        hsps: &[InitHSP],
        word_cutoff: i32,
        gap_open: i32,
    ) -> &[i32] {
        self.clear();
        self.best
            .extend(hsps.iter().map(|hsp| hsp.ungapped_data.score));
        if hsps.len() < 2 {
            return &self.best;
        }
        self.q_start
            .extend(hsps.iter().map(|hsp| hsp.ungapped_data.q_start));
        self.s_start
            .extend(hsps.iter().map(|hsp| hsp.ungapped_data.s_start));
        #[cfg(target_arch = "x86_64")]
        if std::arch::is_x86_feature_detected!("avx2") {
            // SAFETY: the CPU has AVX2.
            unsafe { self.link_avx2(hsps, word_cutoff, gap_open) };
            return &self.best;
        }
        self.link(hsps, word_cutoff, gap_open);
        &self.best
    }

    /// `link` compiled for AVX2 (eight pairs in a register).
    #[cfg(target_arch = "x86_64")]
    #[target_feature(enable = "avx2")]
    fn link_avx2(&mut self, hsps: &[InitHSP], word_cutoff: i32, gap_open: i32) {
        self.link(hsps, word_cutoff, gap_open);
    }

    /// From the last alignment to the first: its score, or the best of its score and a later
    /// alignment's chain. The later alignments' chains are final by then, so the order of the pairs
    /// of one alignment does not matter.
    ///
    /// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:3580-3626
    #[inline(always)]
    fn link(&mut self, hsps: &[InitHSP], word_cutoff: i32, gap_open: i32) {
        // below every score, and far enough from the end of `i32` for the sums below
        const NONE: i32 = i32::MIN / 2;
        for (first, hsp) in hsps.iter().enumerate().rev() {
            let left = &hsp.ungapped_data;
            let q_from = left.q_start - left.length;
            let s_from = left.s_start - left.length;
            let (done, later) = self.best.split_at_mut(first + 1);
            let mut linked = NONE;
            for ((&q_start, &s_start), &best) in self.q_start[first + 1..]
                .iter()
                .zip(&self.s_start[first + 1..])
                .zip(later.iter())
            {
                let q_diff = q_start - q_from;
                let s_diff = s_start - s_from;
                let score = best + (q_diff.min(s_diff) * 3).min(word_cutoff)
                    - (q_diff - s_diff).abs().max(1);
                linked = linked.max(if s_diff < 0 { NONE } else { score });
            }
            let own = left.score;
            done[first] = own.max(own + linked - gap_open);
        }
    }
}

#[cfg(test)]
#[path = "chain_scores_tests.rs"]
mod tests;
