//! Fixed three-residue RPS word extension. Keep the three scores live across
//! prefix selection and the reverse walk. RPS aliases with a different right
//! bound use the general PSSM extension including its past-end handling.

use super::super::score_rows::{PackedIndex, PackedScoreRows};
use super::{pssm_extend_two_hit, PssmRows, RpsRows, SharedScoreRows, RPS_WORDSIZE};
use crate::algorithm::blastp::extension::{BlastpTwoHitUngappedResult, BlastpUngappedData};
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
    let mut score = 0;
    let mut best = 0;
    let mut start = s_turn;
    'left: {
        // Each selected letter was read above, with its original score.
        // A score tie keeps the start nearer the turning point.
        if prefix == 3 {
            score = c;
            if score > best {
                best = score;
                start = s + 2;
            }
            if best - score >= dropoff {
                break 'left;
            }
        }
        if prefix >= 2 {
            score += b;
            if score > best {
                best = score;
                start = s + 1;
            }
            if best - score >= dropoff {
                break 'left;
            }
        }
        if prefix != 0 {
            score += a;
            if score > best {
                best = score;
                start = s;
            }
            if best - score >= dropoff {
                break 'left;
            }
        }
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:986-1017
        // Two adjacent positions share one loop bound. Stop on the
        // first drop, before consulting the second position. A remaining
        // position at the beginning belongs to the final partial block.
        let (tail, pairs) = subject[s.saturating_sub(q)..s].as_rchunks::<2>();
        let mut pos = q;
        let mut cursor = s;
        for &[earlier, later] in pairs.iter().rev() {
            score += rows.score_at(pos - 1, later);
            if score > best {
                best = score;
                start = cursor - 1;
            }
            if best - score >= dropoff {
                break 'left;
            }
            pos -= 2;
            cursor -= 2;
            score += rows.score_at(pos, earlier);
            if score > best {
                best = score;
                start = cursor;
            }
            if best - score >= dropoff {
                break 'left;
            }
        }
        if let Some(&letter) = tail.first() {
            score += rows.score_at(pos - 1, letter);
            if score > best {
                best = score;
                start = cursor - 1;
            }
            // The left bound is reached regardless of the final drop.
        }
    }
    let left = s_turn - start;
    let right_extend = left as i32 >= s_turn as i32 - first_end;
    let mut right = 0;
    let mut last = s_turn;
    if right_extend {
        let span = (rows.len() - q_turn).min(subject.len() - s_turn);
        score = best;
        for (offset, &letter) in subject[s_turn..s_turn + span].iter().enumerate() {
            score += rows.score_at(q_turn + offset, letter);
            if score > best {
                best = score;
                right = offset + 1;
            }
            if score <= 0 || best - score >= dropoff {
                break;
            }
            last += 1;
        }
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
