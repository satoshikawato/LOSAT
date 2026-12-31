//! The ungapped extensions of a PSSM search: NCBI's `s_BlastPSSMExtendLeft`,
//! `s_BlastPSSMExtendRight` and the `use_pssm` branches of `s_BlastAaExtendOneHit` and
//! `s_BlastAaExtendTwoHit`, which score `matrix[query position][subject residue]`.
//!
//! The subject is `subject->sequence` (its letters without the sentinels, `subject.len()` is
//! `subject->length`); the query length is the PSSM's (`query->length` of the one query).

use super::rows::PssmRows;
use crate::algorithm::blastp::extension::{
    BlastpOneHitUngappedResult, BlastpTwoHitUngappedResult, BlastpUngappedData, ChunkLetters,
};

/// The sums of a walk along a diagonal: NCBI's `Int4`, or 64 bits, which hold every sum of `Int4`
/// scores. A search's scores are far inside `Int4`; those of a profile database made by hand can
/// be any `Int4` (`PssmRows::ANY_SCORE`), and NCBI's sums overflow in C (undefined behavior) where
/// they leave 32 bits. The extensions of such rows walk on `i32` too and take the result where
/// [`Sum::held`] says that no sum left it, else they walk again on `i64`.
pub(crate) trait Sum: Copy + Ord {
    const ZERO: Self;
    /// How far a sum lies below the walk's best one.
    type Fall: Copy + Ord;
    fn plus(self, score: i32) -> Self;
    /// The sum `sum`, 0 or more, or `INT4_MAX` for one above it that `i32` does not hold.
    fn of(sum: i64) -> Self;
    fn wide(self) -> i64;
    /// `self > other`, by value: with `PartialOrd::gt`, which takes references, LLVM keeps a walk's
    /// best sum twice, two instructions a letter.
    fn above(self, other: Self) -> bool;
    fn below(self, best: Self) -> Self::Fall;
    /// NCBI's test of the X-drop, for sums that stay in `Int4`.
    fn dropped(self, best: Self, dropoff: i32) -> bool;
    /// The fall that ends a walk of the X-drop `dropoff`: a sum is never above the best one, so an
    /// X-drop below 0 stops where 0 does.
    fn limit(dropoff: i32) -> Self::Fall;
    /// Whether every sum of a walk was exact, from its best sum (from 0 or more) and the fall at
    /// its end.
    ///
    /// For `i32` that is a best sum, a fall and a limit below 2^30. Proof, for the first sum that
    /// wraps: the sum before it is above `best - limit`, so with a best sum below 2^30 (the best
    /// one never decreases) it is within 2^30 of 0. A score that carries it above `INT4_MAX` makes
    /// it negative, and its true value above the best one makes the fall, modulo 2^32, 2^31 or
    /// more: the walk ends there with that fall. A score that carries it below `INT4_MIN` makes it
    /// 2^30 or more: the new best one.
    fn held(best: Self, fall: Self::Fall, limit: Self::Fall) -> bool;
}

impl Sum for i32 {
    const ZERO: i32 = 0;
    type Fall = u32;
    #[inline(always)]
    fn plus(self, score: i32) -> i32 {
        self.wrapping_add(score)
    }
    #[inline(always)]
    fn of(sum: i64) -> i32 {
        sum.min(i64::from(i32::MAX)) as i32
    }
    #[inline(always)]
    fn wide(self) -> i64 {
        i64::from(self)
    }
    #[inline(always)]
    fn above(self, other: i32) -> bool {
        self > other
    }
    #[inline(always)]
    fn below(self, best: i32) -> u32 {
        best.wrapping_sub(self) as u32
    }
    #[inline(always)]
    fn dropped(self, best: i32, dropoff: i32) -> bool {
        best.wrapping_sub(self) >= dropoff
    }
    #[inline(always)]
    fn limit(dropoff: i32) -> u32 {
        dropoff.max(0) as u32
    }
    #[inline(always)]
    fn held(best: i32, fall: u32, limit: u32) -> bool {
        (best as u32 | fall | limit) < 1 << 30
    }
}

impl Sum for i64 {
    const ZERO: i64 = 0;
    type Fall = i64;
    #[inline(always)]
    fn plus(self, score: i32) -> i64 {
        self + i64::from(score)
    }
    #[inline(always)]
    fn of(sum: i64) -> i64 {
        sum
    }
    #[inline(always)]
    fn wide(self) -> i64 {
        self
    }
    #[inline(always)]
    fn above(self, other: i64) -> bool {
        self > other
    }
    #[inline(always)]
    fn below(self, best: i64) -> i64 {
        best - self
    }
    #[inline(always)]
    fn dropped(self, best: i64, dropoff: i32) -> bool {
        best - self >= i64::from(dropoff)
    }
    #[inline(always)]
    fn limit(dropoff: i32) -> i64 {
        i64::from(dropoff.max(0))
    }
    #[inline(always)]
    fn held(_best: i64, _fall: i64, _limit: i64) -> bool {
        true
    }
}

/// Whether a walk over `R` ends at the sum `score` by the X-drop `dropoff`, whose `Sum::limit` is
/// `limit`: rows of ordinary scores need no more than NCBI's test.
#[inline(always)]
fn ends<S: Sum, R: PssmRows>(score: S, best: S, dropoff: i32, limit: S::Fall) -> bool {
    if R::ANY_SCORE {
        score.below(best) >= limit
    } else {
        score.dropped(best, dropoff)
    }
}

/// `s_BlastPSSMExtendRight`: (the best score, its length, `s_last_off`); `None` where `S` did not
/// hold a sum of rows of any score. `maxscore` is 0 or more.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:938-975
#[inline]
pub(crate) fn pssm_extend_right<S: Sum, R: PssmRows>(
    rows: &R,
    subject: &[u8],
    s_off: i32,
    q_off: i32,
    dropoff: i32,
    mut maxscore: S,
) -> Option<(S, i32, i32)> {
    let n = (subject.len() as i32 - s_off).min(rows.len() as i32 - q_off);
    let limit = S::limit(dropoff);
    let mut score = maxscore;
    let mut best_i = -1i32;
    let mut i = 0i32;
    while i < n {
        score = score.plus(rows.row((q_off + i) as usize)[subject[(s_off + i) as usize] as usize]);
        if score.above(maxscore) {
            maxscore = score;
            best_i = i;
        }
        if !score.above(S::ZERO) || ends::<S, R>(score, maxscore, dropoff, limit) {
            break;
        }
        i += 1;
    }
    if R::ANY_SCORE && !S::held(maxscore, score.below(maxscore), limit) {
        return None;
    }
    // NCBI's bound past the rows of this PSSM (RPS-BLAST's concatenated length above its rows,
    // `PssmRows::past_end`): the loop above it scores the next row for the next letter as well.
    if i == n {
        if let Some(past) = rows.past_end(q_off + i, subject.get((s_off + i) as usize).copied()) {
            score = score.plus(past);
            if score.above(maxscore) {
                maxscore = score;
                best_i = i;
            }
            if R::ANY_SCORE && !S::held(maxscore, score.below(maxscore), limit) {
                return None;
            }
            if score.above(S::ZERO) && !ends::<S, R>(score, maxscore, dropoff, limit) {
                i += 1;
                rows.past_end_continues(q_off + i, s_off + i < subject.len() as i32);
            }
        }
    }
    Some((maxscore, best_i + 1, s_off + i))
}

/// `s_BlastPSSMExtendLeft`: (the best score, its length); `None` where `S` did not hold a sum of
/// rows of any score. `maxscore` is 0 or more.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:986-1017
#[inline]
fn pssm_extend_left<S: Sum, R: PssmRows>(
    rows: &R,
    subject: &[u8],
    s_off: i32,
    q_off: i32,
    dropoff: i32,
    mut maxscore: S,
) -> Option<(S, i32)> {
    let n = s_off.min(q_off);
    let limit = S::limit(dropoff);
    let mut best_i = n + 1;
    let mut score = maxscore;
    let mut i = n;
    while i >= 0 {
        score = score
            .plus(rows.row((q_off - n + i) as usize)[subject[(s_off - n + i) as usize] as usize]);
        if score.above(maxscore) {
            maxscore = score;
            best_i = i;
        }
        if ends::<S, R>(score, maxscore, dropoff, limit) {
            break;
        }
        i -= 1;
    }
    if R::ANY_SCORE && !S::held(maxscore, score.below(maxscore), limit) {
        return None;
    }
    Some((maxscore, n - best_i + 1))
}

/// `s_BlastAaExtendOneHit` with `use_pssm`.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:1036-1085
pub(crate) fn pssm_extend_one_hit<R: PssmRows>(
    rows: &R,
    subject: &[u8],
    s_off: i32,
    q_off: i32,
    dropoff: i32,
    word_size: i32,
) -> BlastpOneHitUngappedResult {
    let hit = if R::ANY_SCORE {
        one_hit_on::<i64, i32, R>(rows, subject, s_off, q_off, dropoff, word_size)
    } else {
        one_hit_on::<i32, i32, R>(rows, subject, s_off, q_off, dropoff, word_size)
    };
    hit.unwrap_or_else(|| one_hit_exact(rows, subject, s_off, q_off, dropoff, word_size))
}

/// `one_hit_on` 64-bit sums.
#[cold]
#[inline(never)]
fn one_hit_exact<R: PssmRows>(
    rows: &R,
    subject: &[u8],
    s_off: i32,
    q_off: i32,
    dropoff: i32,
    word_size: i32,
) -> BlastpOneHitUngappedResult {
    one_hit_on::<i64, i64, R>(rows, subject, s_off, q_off, dropoff, word_size)
        .expect("64 bits hold every sum")
}

/// `pssm_extend_one_hit` with the word's sums on `W` and the walks' on `S`; `None` where `S` did
/// not hold one.
#[inline(always)]
fn one_hit_on<W: Sum, S: Sum, R: PssmRows>(
    rows: &R,
    subject: &[u8],
    s_off: i32,
    q_off: i32,
    dropoff: i32,
    word_size: i32,
) -> Option<BlastpOneHitUngappedResult> {
    let mut score = W::ZERO;
    let mut sum = W::ZERO;
    let mut q_left_off = q_off;
    let mut q_right_off = q_off + word_size;
    let mut q_best_left_off = q_off;
    for i in 0..word_size {
        sum = sum.plus(rows.row((q_off + i) as usize)[subject[(s_off + i) as usize] as usize]);
        if sum.above(score) {
            score = sum;
            q_best_left_off = q_left_off;
            q_right_off = q_off + i;
        } else if !sum.above(W::ZERO) {
            sum = W::ZERO;
            q_left_off = q_off + i + 1;
        }
    }
    let init_hit_width = q_right_off - q_left_off + 1;
    let q_left_off = q_best_left_off;
    let s_left_off = q_left_off + (s_off - q_off);
    let s_right_off = q_right_off + (s_off - q_off);
    let (left_score, left_disp) = pssm_extend_left(
        rows,
        subject,
        s_left_off - 1,
        q_left_off - 1,
        dropoff,
        S::of(score.wide()),
    )?;
    let (total_score, right_disp, s_last_off) = pssm_extend_right(
        rows,
        subject,
        s_right_off + 1,
        q_right_off + 1,
        dropoff,
        left_score,
    )?;
    Some(BlastpOneHitUngappedResult {
        ungapped_data: BlastpUngappedData {
            q_start: q_left_off - left_disp,
            s_start: s_left_off - left_disp,
            length: left_disp + right_disp + init_hit_width,
            score: i32::of(total_score.wide()),
        },
        s_last_off,
    })
}

/// `s_BlastAaExtendTwoHit` with `use_pssm`.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:1104-1157
pub(crate) fn pssm_extend_two_hit<R: PssmRows>(
    rows: &R,
    subject: &[u8],
    s_left_off: i32,
    s_right_off: i32,
    q_right_off: i32,
    dropoff: i32,
    word_size: i32,
) -> BlastpTwoHitUngappedResult {
    let hit = if R::ANY_SCORE {
        two_hit_on::<i64, i32, R>(
            rows,
            subject,
            s_left_off,
            s_right_off,
            q_right_off,
            dropoff,
            word_size,
        )
    } else {
        two_hit_on::<i32, i32, R>(
            rows,
            subject,
            s_left_off,
            s_right_off,
            q_right_off,
            dropoff,
            word_size,
        )
    };
    hit.unwrap_or_else(|| {
        pssm_extend_two_hit_exact(
            rows,
            subject,
            s_left_off,
            s_right_off,
            q_right_off,
            dropoff,
            word_size,
        )
    })
}

/// `pssm_extend_two_hit` on 64-bit sums, which hold those of any scores.
#[cold]
#[inline(never)]
pub(crate) fn pssm_extend_two_hit_exact<R: PssmRows>(
    rows: &R,
    subject: &[u8],
    s_left_off: i32,
    s_right_off: i32,
    q_right_off: i32,
    dropoff: i32,
    word_size: i32,
) -> BlastpTwoHitUngappedResult {
    two_hit_on::<i64, i64, R>(
        rows,
        subject,
        s_left_off,
        s_right_off,
        q_right_off,
        dropoff,
        word_size,
    )
    .expect("64 bits hold every sum")
}

/// `pssm_extend_two_hit` with the word's sums on `W` and the walks' on `S`; `None` where `S` did
/// not hold one.
#[inline(always)]
fn two_hit_on<W: Sum, S: Sum, R: PssmRows>(
    rows: &R,
    subject: &[u8],
    s_left_off: i32,
    s_right_off: i32,
    q_right_off: i32,
    dropoff: i32,
    word_size: i32,
) -> Option<BlastpTwoHitUngappedResult> {
    let mut left_score = W::ZERO;
    let mut right_d = 0i32;
    let mut score = W::ZERO;
    for i in 0..word_size {
        score = score.plus(
            rows.row((q_right_off + i) as usize)[subject[(s_right_off + i) as usize] as usize],
        );
        if score.above(left_score) {
            left_score = score;
            right_d = i + 1;
        }
    }
    let q_right_off = q_right_off + right_d;
    let s_right_off = s_right_off + right_d;
    let mut right_extend = false;
    let mut s_last_off = s_right_off;
    let (left_score, left_d) = pssm_extend_left(
        rows,
        subject,
        s_right_off - 1,
        q_right_off - 1,
        dropoff,
        S::ZERO,
    )?;
    let mut right_score = S::ZERO;
    let mut right_d = 0i32;
    if left_d >= (s_right_off - s_left_off) {
        right_extend = true;
        let (score, length, last) =
            pssm_extend_right(rows, subject, s_right_off, q_right_off, dropoff, left_score)?;
        right_score = score;
        right_d = length;
        s_last_off = last;
    }
    Some(BlastpTwoHitUngappedResult {
        ungapped_data: BlastpUngappedData {
            q_start: q_right_off - left_d,
            s_start: s_right_off - left_d,
            length: left_d + right_d,
            score: i32::of(left_score.max(right_score).wide()),
        },
        right_extend,
        s_last_off,
    })
}

/// `pssm_extend_two_hit` of a hit whose first hit (`s_left_off`) lies before its chunk, on the
/// letters around the chunk (`ChunkLetters`, whose type doc gives NCBI's reads there).
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:1104-1157, :995 and :948
#[cold]
#[inline(never)]
pub(crate) fn pssm_extend_two_hit_outside<R: PssmRows>(
    rows: &R,
    chunk: ChunkLetters<'_>,
    s_left_off: i32,
    s_right_off: i32,
    q_right_off: i32,
    dropoff: i32,
    word_size: i32,
) -> BlastpTwoHitUngappedResult {
    const { assert!(!R::ANY_SCORE) };
    let mut left_score = 0i32;
    let mut right_d = 0i32;
    let mut score = 0i32;
    for i in 0..word_size {
        score += rows.row((q_right_off + i) as usize)[chunk.at(s_right_off + i) as usize];
        if score > left_score {
            left_score = score;
            right_d = i + 1;
        }
    }
    let q_right_off = q_right_off + right_d;
    let s_right_off = s_right_off + right_d;
    let mut right_extend = false;
    let mut s_last_off = s_right_off;
    // Down to the chunk's first letter, none where the word's best end is at or before it.
    let (left_score, left_d) = pssm_extend_left(
        rows,
        chunk.chunk_onward(),
        s_right_off - 1,
        q_right_off - 1,
        dropoff,
        0i32,
    )
    .expect("the sums of these rows stay in `Int4`");
    let mut right_score = 0i32;
    let mut right_d = 0i32;
    if left_d >= (s_right_off - s_left_off) {
        right_extend = true;
        let lead = chunk.lead as i32;
        let (score, length, last) = pssm_extend_right(
            rows,
            chunk.to_chunk_end(),
            lead + s_right_off,
            q_right_off,
            dropoff,
            left_score,
        )
        .expect("the sums of these rows stay in `Int4`");
        right_score = score;
        right_d = length;
        s_last_off = last - lead;
    }
    BlastpTwoHitUngappedResult {
        ungapped_data: BlastpUngappedData {
            q_start: q_right_off - left_d,
            s_start: s_right_off - left_d,
            length: left_d + right_d,
            score: left_score.max(right_score),
        },
        right_extend,
        s_last_off,
    }
}

/// `pssm_extend_one_hit` of a word (at `s_off`) that starts before its chunk, on the letters
/// around the chunk (`ChunkLetters`).
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:1036-1085, :995 and :948
#[cold]
#[inline(never)]
pub(crate) fn pssm_extend_one_hit_outside<R: PssmRows>(
    rows: &R,
    chunk: ChunkLetters<'_>,
    s_off: i32,
    q_off: i32,
    dropoff: i32,
    word_size: i32,
) -> BlastpOneHitUngappedResult {
    const { assert!(!R::ANY_SCORE) };
    let lead = chunk.lead as i32;
    let mut score = 0i32;
    let mut sum = 0i32;
    let mut q_left_off = q_off;
    let mut q_right_off = q_off + word_size;
    let mut q_best_left_off = q_off;
    for i in 0..word_size {
        sum += rows.row((q_off + i) as usize)[chunk.at(s_off + i) as usize];
        if sum > score {
            score = sum;
            q_best_left_off = q_left_off;
            q_right_off = q_off + i;
        } else if sum <= 0 {
            sum = 0;
            q_left_off = q_off + i + 1;
        }
    }
    let init_hit_width = q_right_off - q_left_off + 1;
    let q_left_off = q_best_left_off;
    let s_left_off = q_left_off + (s_off - q_off);
    let s_right_off = q_right_off + (s_off - q_off);
    let (left_score, left_disp) = pssm_extend_left(
        rows,
        chunk.chunk_onward(),
        s_left_off - 1,
        q_left_off - 1,
        dropoff,
        score,
    )
    .expect("the sums of these rows stay in `Int4`");
    let (total_score, right_disp, s_last_off) = pssm_extend_right(
        rows,
        chunk.to_chunk_end(),
        lead + s_right_off + 1,
        q_right_off + 1,
        dropoff,
        left_score,
    )
    .expect("the sums of these rows stay in `Int4`");
    BlastpOneHitUngappedResult {
        ungapped_data: BlastpUngappedData {
            q_start: q_left_off - left_disp,
            s_start: s_left_off - left_disp,
            length: left_disp + right_disp + init_hit_width,
            score: total_score,
        },
        s_last_off: s_last_off - lead,
    }
}

#[cfg(test)]
#[path = "ungapped_tests.rs"]
pub(crate) mod tests;
