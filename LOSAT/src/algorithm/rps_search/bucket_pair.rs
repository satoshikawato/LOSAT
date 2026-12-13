//! Fixed three-residue RPS word extension. Keep the three scores live across
//! prefix selection and the reverse walk. RPS aliases with a different right
//! bound use the general PSSM extension including its past-end handling.

use super::super::score_rows::{PackedIndex, PackedScoreRows};
use super::{pssm_extend_two_hit, PssmRows, RpsRows, SharedScoreRows, RPS_WORDSIZE};
use crate::algorithm::blastp::extension::{BlastpTwoHitUngappedResult, BlastpUngappedData};
use crate::algorithm::common::x_key_walk::best_of;
use crate::core::blast_util::BLASTAA_SIZE;

// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:1104-1157
// Select by row type at compile time. Whole and shared rows have exactly
// one score row per position, including the sentinel at each profile end.
pub(super) trait BucketRows: PssmRows + Sized {
    #[inline(always)]
    fn score_at(&self, pos: usize, residue: u8) -> i32 {
        self.row(pos)[usize::from(residue)]
    }

    #[inline(always)]
    fn extend_pair(
        &self,
        subject: &[u8],
        first_end: i32,
        s: i32,
        q: i32,
        dropoff: i32,
    ) -> BlastpTwoHitUngappedResult {
        extend_whole(self, subject, first_end, s as usize, q as usize, dropoff)
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:184-190
impl BucketRows for super::super::RpsRowsWhole<'_> {}
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:184-190
impl BucketRows for SharedScoreRows {}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:938-1017
// The original rows retain the ordinary length and complete-row API.
pub(super) struct PackedView<'a, R> {
    pub(super) rows: &'a R,
    pub(super) packed: &'a PackedScoreRows,
}

impl<R: PackedIndex> PssmRows for PackedView<'_, R> {
    #[inline(always)]
    fn row(&self, pos: usize) -> &[i32; BLASTAA_SIZE] {
        self.rows.row(pos)
    }

    #[inline(always)]
    fn len(&self) -> usize {
        self.rows.len()
    }
}

impl<R: PackedIndex> BucketRows for PackedView<'_, R> {
    #[inline(always)]
    fn score_at(&self, pos: usize, residue: u8) -> i32 {
        self.packed.score(self.rows.packed_index(pos), residue)
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:938-975
impl BucketRows for RpsRows<'_> {
    #[inline(always)]
    fn extend_pair(
        &self,
        subject: &[u8],
        first_end: i32,
        s: i32,
        q: i32,
        dropoff: i32,
    ) -> BlastpTwoHitUngappedResult {
        pssm_extend_two_hit(self, subject, first_end, s, q, dropoff, RPS_WORDSIZE as i32)
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:1104-1157
// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:938-1017
// Use the same score/step ordering and best_of decoder as the other
// protein word finders. A PSSM can have any signed Int4 score. Start at
// a low half of u32::MAX instead of zero so even i32::MIN keeps its sign
// after the step decrement. Each step consumes one letter and both walks
// are bounded by the subject's Int4 length. The low half never borrows
// from the score. A tie therefore keeps the earliest step.
//
// The best always comes from this or an earlier step. Subtracting the
// current key leaves exactly the Int4 score difference in the high half
// (wrapping as for the score), and a nonnegative step difference below.
// Subtract the bias only from the winning key, whose score is at least
// the nonnegative starting score.
struct Walk {
    current: i64,
    best: i64,
}

impl Walk {
    const BIAS: i64 = u32::MAX as i64;

    #[inline(always)]
    fn new(score: i32) -> Self {
        let current = (i64::from(score) << 32) | Self::BIAS;
        Self {
            current,
            best: current,
        }
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:938-1017
    #[inline(always)]
    fn step(&mut self, score: i32, drop: i64) -> bool {
        let increment = (i64::from(score) << 32).wrapping_sub(1);
        self.current = self.current.wrapping_add(increment);
        self.best = self.best.max(self.current);
        self.best.wrapping_sub(self.current) >= drop
    }

    #[inline(always)]
    fn finish(self) -> (i32, u32) {
        best_of(self.best - Self::BIAS)
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:1104-1157
// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:938-1017
// The hit lies wholly in the supplied rows. The first strictly maximal
// prefix determines the turning point. The reverse walk scores that prefix
// again in reverse order, including the drop test after every letter.
// Walking the remaining subject slices removes the second loop bound.
#[inline]
fn extend_whole<R: BucketRows>(
    rows: &R,
    subject: &[u8],
    first_end: i32,
    s: usize,
    q: usize,
    dropoff: i32,
) -> BlastpTwoHitUngappedResult {
    const { assert!(RPS_WORDSIZE == 3) };
    let word = &subject[s..s + 3];
    let a = rows.score_at(q, word[0]);
    let b = rows.score_at(q + 1, word[1]);
    let c = rows.score_at(q + 2, word[2]);
    let ab = a + b;
    let abc = ab + c;
    let prefix = if abc > ab.max(a).max(0) {
        3
    } else if ab > a.max(0) {
        2
    } else {
        usize::from(a > 0)
    };
    let q_turn = q + prefix;
    let s_turn = s + prefix;
    let drop = i64::from(dropoff) << 32;
    let mut reverse = Walk::new(0);
    'left: {
        if prefix == 3 && reverse.step(c, drop) {
            break 'left;
        }
        if prefix >= 2 && reverse.step(b, drop) {
            break 'left;
        }
        if prefix != 0 && reverse.step(a, drop) {
            break 'left;
        }
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:986-1017
        // Two adjacent positions share one loop bound. Stop on the
        // first drop, before consulting the second position.
        let (tail, pairs) = subject[s.saturating_sub(q)..s].as_rchunks::<2>();
        let mut pos = q;
        for &[earlier, later] in pairs.iter().rev() {
            if reverse.step(rows.score_at(pos - 1, later), drop) {
                break 'left;
            }
            pos -= 2;
            if reverse.step(rows.score_at(pos, earlier), drop) {
                break 'left;
            }
        }
        if let Some(&letter) = tail.first() {
            reverse.step(rows.score_at(pos - 1, letter), drop);
        }
    }
    let (mut best, left) = reverse.finish();
    let left = left as usize;
    let start = s_turn - left;
    let right_extend = left as i32 >= s_turn as i32 - first_end;
    let mut right = 0;
    let mut last = s_turn;
    if right_extend {
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:938-975
        // The high half is the signed running score. Count the stopping
        // position in the maximum but not in the diagonal's last offset.
        let span = (rows.len() - q_turn).min(subject.len() - s_turn);
        let mut forward = Walk::new(best);
        for (offset, &letter) in subject[s_turn..s_turn + span].iter().enumerate() {
            let dropped = forward.step(rows.score_at(q_turn + offset, letter), drop);
            if dropped | (forward.current <= Walk::BIAS) {
                break;
            }
            last += 1;
        }
        let (score, length) = forward.finish();
        best = score;
        right = length as usize;
    }
    BlastpTwoHitUngappedResult {
        ungapped_data: BlastpUngappedData {
            q_start: (q_turn - left) as i32,
            s_start: start as i32,
            length: (left + right) as i32,
            score: best,
        },
        right_extend,
        s_last_off: last as i32,
    }
}
