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

/// The running score of a walk along a diagonal: its best sum so far and how far the current sum
/// lies below it (NCBI's `maxscore` and `maxscore - score`). Every sum is exact whatever the cells
/// are (any `Int4`, in a profile database made by hand): NCBI adds them in `Int4`, which overflows
/// in C (undefined behavior) where a sum leaves 32 bits.
pub(crate) struct WalkScore {
    pub(crate) best: i64,
    /// Below the walk's limit (at most `INT4_MAX`) while the walk goes on.
    pub(crate) fall: u32,
}

impl WalkScore {
    #[inline(always)]
    pub(crate) fn from_best(best: i64) -> Self {
        Self { best, fall: 0 }
    }

    /// Adds a cell to the current sum; whether the sum is a new best.
    #[inline(always)]
    pub(crate) fn add(&mut self, cell: i32) -> bool {
        // `fall` is in `0..INT4_MAX`, so the gain is in `1..=INT4_MAX` and the new fall in
        // `0..2^32`: neither leaves its type.
        let fall = self.fall as i32;
        if cell > fall {
            self.best += i64::from(cell - fall);
            self.fall = 0;
            true
        } else {
            self.fall = self.fall.wrapping_sub(cell as u32);
            false
        }
    }
}

/// The fall that ends a walk of the X-drop `dropoff`: a sum is never above the best one, so an
/// X-drop below 0 stops where 0 does.
#[inline(always)]
pub(crate) fn fall_limit(dropoff: i32) -> u32 {
    dropoff.max(0) as u32
}

/// An exact sum as NCBI's `Int4` score: a sum above `INT4_MAX`, which NCBI's score cannot hold, is
/// `INT4_MAX` (RPS-BLAST's search then refuses its profile: `rps_search::prelim`).
#[inline(always)]
pub(crate) fn int4_score(sum: i64) -> i32 {
    sum.min(i64::from(i32::MAX)) as i32
}

/// `s_BlastPSSMExtendRight`: (the best score, its length, `s_last_off`). `maxscore` is the best
/// score of the walk to the left, 0 or more. The walk ends where the sum is 0 or below, or
/// `dropoff` below the best: where its fall reaches the smaller of the best and `dropoff`.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:938-975
#[inline]
pub(crate) fn pssm_extend_right<R: PssmRows>(
    rows: &R,
    subject: &[u8],
    s_off: i32,
    q_off: i32,
    dropoff: i32,
    maxscore: i64,
) -> (i64, i32, i32) {
    let n = (subject.len() as i32 - s_off).min(rows.len() as i32 - q_off);
    let dropoff = fall_limit(dropoff);
    let limit_of = |best: i64| best.min(i64::from(dropoff)) as u32;
    let mut score = WalkScore::from_best(maxscore);
    let mut limit = limit_of(maxscore);
    let mut best_i = -1i32;
    let mut i = 0i32;
    while i < n {
        if score.add(rows.row((q_off + i) as usize)[subject[(s_off + i) as usize] as usize]) {
            limit = limit_of(score.best);
            best_i = i;
        }
        if score.fall >= limit {
            break;
        }
        i += 1;
    }
    // NCBI's bound past the rows of this PSSM (RPS-BLAST's concatenated length above its rows,
    // `PssmRows::past_end`): the loop above it scores the next row for the next letter as well.
    if i == n {
        if let Some(past) = rows.past_end(q_off + i, subject.get((s_off + i) as usize).copied()) {
            if score.add(past) {
                limit = limit_of(score.best);
                best_i = i;
            }
            if score.fall < limit {
                i += 1;
                rows.past_end_continues(q_off + i, s_off + i < subject.len() as i32);
            }
        }
    }
    (score.best, best_i + 1, s_off + i)
}

/// `s_BlastPSSMExtendLeft`: (the best score, its length).
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:986-1017
#[inline]
fn pssm_extend_left<R: PssmRows>(
    rows: &R,
    subject: &[u8],
    s_off: i32,
    q_off: i32,
    dropoff: i32,
    maxscore: i64,
) -> (i64, i32) {
    let n = s_off.min(q_off);
    let limit = fall_limit(dropoff);
    let mut best_i = n + 1;
    let mut score = WalkScore::from_best(maxscore);
    let mut i = n;
    while i >= 0 {
        if score.add(rows.row((q_off - n + i) as usize)[subject[(s_off - n + i) as usize] as usize])
        {
            best_i = i;
        }
        if score.fall >= limit {
            break;
        }
        i -= 1;
    }
    (score.best, n - best_i + 1)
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
    let mut score = 0i64;
    let mut sum = 0i64;
    let mut q_left_off = q_off;
    let mut q_right_off = q_off + word_size;
    let mut q_best_left_off = q_off;
    for i in 0..word_size {
        sum += i64::from(rows.row((q_off + i) as usize)[subject[(s_off + i) as usize] as usize]);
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
        subject,
        s_left_off - 1,
        q_left_off - 1,
        dropoff,
        score,
    );
    let (total_score, right_disp, s_last_off) = pssm_extend_right(
        rows,
        subject,
        s_right_off + 1,
        q_right_off + 1,
        dropoff,
        left_score,
    );
    BlastpOneHitUngappedResult {
        ungapped_data: BlastpUngappedData {
            q_start: q_left_off - left_disp,
            s_start: s_left_off - left_disp,
            length: left_disp + right_disp + init_hit_width,
            score: int4_score(total_score),
        },
        s_last_off,
    }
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
    let mut left_score = 0i64;
    let mut right_d = 0i32;
    let mut score = 0i64;
    for i in 0..word_size {
        score += i64::from(
            rows.row((q_right_off + i) as usize)[subject[(s_right_off + i) as usize] as usize],
        );
        if score > left_score {
            left_score = score;
            right_d = i + 1;
        }
    }
    let q_right_off = q_right_off + right_d;
    let s_right_off = s_right_off + right_d;
    let mut right_extend = false;
    let mut s_last_off = s_right_off;
    let (left_score, left_d) =
        pssm_extend_left(rows, subject, s_right_off - 1, q_right_off - 1, dropoff, 0);
    let mut right_score = 0i64;
    let mut right_d = 0i32;
    if left_d >= (s_right_off - s_left_off) {
        right_extend = true;
        let (score, length, last) =
            pssm_extend_right(rows, subject, s_right_off, q_right_off, dropoff, left_score);
        right_score = score;
        right_d = length;
        s_last_off = last;
    }
    BlastpTwoHitUngappedResult {
        ungapped_data: BlastpUngappedData {
            q_start: q_right_off - left_d,
            s_start: s_right_off - left_d,
            length: left_d + right_d,
            score: int4_score(left_score.max(right_score)),
        },
        right_extend,
        s_last_off,
    }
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
    let mut left_score = 0i64;
    let mut right_d = 0i32;
    let mut score = 0i64;
    for i in 0..word_size {
        score +=
            i64::from(rows.row((q_right_off + i) as usize)[chunk.at(s_right_off + i) as usize]);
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
        0,
    );
    let mut right_score = 0i64;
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
        );
        right_score = score;
        right_d = length;
        s_last_off = last - lead;
    }
    BlastpTwoHitUngappedResult {
        ungapped_data: BlastpUngappedData {
            q_start: q_right_off - left_d,
            s_start: s_right_off - left_d,
            length: left_d + right_d,
            score: int4_score(left_score.max(right_score)),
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
    let lead = chunk.lead as i32;
    let mut score = 0i64;
    let mut sum = 0i64;
    let mut q_left_off = q_off;
    let mut q_right_off = q_off + word_size;
    let mut q_best_left_off = q_off;
    for i in 0..word_size {
        sum += i64::from(rows.row((q_off + i) as usize)[chunk.at(s_off + i) as usize]);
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
    );
    let (total_score, right_disp, s_last_off) = pssm_extend_right(
        rows,
        chunk.to_chunk_end(),
        lead + s_right_off + 1,
        q_right_off + 1,
        dropoff,
        left_score,
    );
    BlastpOneHitUngappedResult {
        ungapped_data: BlastpUngappedData {
            q_start: q_left_off - left_disp,
            s_start: s_left_off - left_disp,
            length: left_disp + right_disp + init_hit_width,
            score: int4_score(total_score),
        },
        s_last_off: s_last_off - lead,
    }
}

#[cfg(test)]
#[path = "ungapped_tests.rs"]
pub(crate) mod tests;
