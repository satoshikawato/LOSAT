//! Fixed three-residue RPS word extension. Keep the three scores live across
//! prefix selection and the reverse walk. RPS aliases with a different right
//! bound use the general PSSM extension including its past-end handling.

use super::{pssm_extend_two_hit, PssmRows, RpsRows, SharedScoreRows, RPS_WORDSIZE};
use crate::algorithm::blastp::extension::{BlastpTwoHitUngappedResult, BlastpUngappedData};

// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:1104-1157
// Select by row type at compile time. Whole and shared rows have exactly
// one score row per position, including the sentinel at each profile end.
pub(super) trait BucketRows: PssmRows + Sized {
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
fn extend_whole<R: PssmRows>(
    rows: &R,
    subject: &[u8],
    first_end: i32,
    s: usize,
    q: usize,
    dropoff: i32,
) -> BlastpTwoHitUngappedResult {
    const { assert!(RPS_WORDSIZE == 3) };
    let word = &subject[s..s + 3];
    let a = rows.row(q)[word[0] as usize];
    let b = rows.row(q + 1)[word[1] as usize];
    let c = rows.row(q + 2)[word[2] as usize];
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
        let mut pos = q;
        for (offset, &letter) in subject[s.saturating_sub(q)..s].iter().rev().enumerate() {
            pos -= 1;
            score += rows.row(pos)[letter as usize];
            if score > best {
                best = score;
                start = s - offset - 1;
            }
            if best - score >= dropoff {
                break;
            }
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
            score += rows.row(q_turn + offset)[letter as usize];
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
