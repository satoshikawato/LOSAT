//! LOSAT_X_RPSPAIR (speed, default on): the extension of a pair of hits (`extend_pair`) in the
//! two-hit step of RPS-BLAST's word finder (`wordfinder::two_hit_block`), for RPS-BLAST's fixed
//! word of three letters: the word's three scores are read once, the turning point is chosen from
//! them, and the walk to the left takes them again instead of reading the rows a second time; it
//! then walks two letters a step. The walk to the right is `pssm_extend_right`, the one
//! `pssm_extend_two_hit` calls, with its bound and NCBI's step past the rows
//! (`PssmRows::past_end`), so the kernel is the same for every row type (`RpsRowsWhole`, `RpsRows`
//! of an alias `Lc`), on the sliding, full-table and multipass finders. `LOSAT_X_RPSPAIR=0` runs
//! `pssm_extend_two_hit`.
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:1104-1157 (two-hit
//! extension), :986-1017 (left walk), :938-975 (right walk)
//!
//! Why the result is the reference's.
//! * Turning point. The reference adds the word's scores `a`, `b`, `c` in order and keeps the
//!   first strict maximum of `0, a, a+b, a+b+c`; here `a+b+c > max(a+b, a, 0)` gives 3, else
//!   `a+b > max(a, 0)` gives 2, else `a > 0` gives 1, else 0: the same index, the same sums.
//! * Left walk. The reference walks `min(s_turn, q_turn)` letters to the left of the turning
//!   point from 0, the drop test after each letter, no `score <= 0` test. The first `prefix`
//!   letters of that walk are the word's (`c`, `b`, `a`, the scores read above, at the same rows
//!   and letters), then `min(s, q)` letters before the word; the same additions in the same order,
//!   the same strict `>` for the best, the same stop. The walk reads only physical rows
//!   (`PssmRows::row`), as the reference's.
//! * Right walk and result. `pssm_extend_right` from the turning point with the left walk's best,
//!   only where the left walk reached the first hit (`left >= s_turn - first_end`); the score is
//!   the right walk's best, never below the left one's from which it starts, or the left one's
//!   where it does not walk: the larger of the two, as the reference's.
//! * Scores of any size (`PssmRows::ANY_SCORE`). The word's sums are 64 bits; the walks' are
//!   `Int4`, and where one of those did not hold (`ungapped::Sum::held`) the pair is extended again
//!   by `pssm_extend_two_hit_exact`.

use std::sync::OnceLock;

use crate::algorithm::blastp::extension::{BlastpTwoHitUngappedResult, BlastpUngappedData};
use crate::algorithm::pssm_search::rows::PssmRows;
use crate::algorithm::pssm_search::ungapped::{pssm_extend_right, pssm_extend_two_hit_exact, Sum};
use crate::seqdb::rps::RPS_WORDSIZE;

/// LOSAT_X_RPSPAIR: a strict-set switch (`utils/xswitch.rs`), read once per process.
pub(super) fn on() -> bool {
    static ON: OnceLock<bool> = OnceLock::new();
    *ON.get_or_init(|| crate::utils::xswitch::on("LOSAT_X_RPSPAIR"))
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:1104-1157
/// `pssm_extend_two_hit(rows, subject, first_end, s_off, q_off, dropoff, 3)`, the word's scores
/// read once (module doc).
#[inline]
pub(super) fn extend_pair<R: PssmRows>(
    rows: &R,
    subject: &[u8],
    first_end: i32,
    s_off: i32,
    q_off: i32,
    dropoff: i32,
) -> BlastpTwoHitUngappedResult {
    const { assert!(RPS_WORDSIZE == 3) };
    let (s, q) = (s_off as usize, q_off as usize);
    let word = &subject[s..s + 3];
    let a = rows.row(q)[usize::from(word[0])];
    let b = rows.row(q + 1)[usize::from(word[1])];
    let c = rows.row(q + 2)[usize::from(word[2])];
    let (sum_a, ab) = (i64::from(a), i64::from(a) + i64::from(b));
    let abc = ab + i64::from(c);
    let prefix = if abc > ab.max(sum_a).max(0) {
        3
    } else if ab > sum_a.max(0) {
        2
    } else {
        usize::from(a > 0)
    };
    let q_turn = q + prefix;
    let s_turn = s + prefix;
    let limit = <i32 as Sum>::limit(dropoff);
    let mut score = 0i32;
    let mut best = 0i32;
    let mut start = s_turn;
    'left: {
        if prefix == 3 {
            score = score.plus(c);
            if score > best {
                best = score;
                start = s + 2;
            }
            if score.below(best) >= limit {
                break 'left;
            }
        }
        if prefix >= 2 {
            score = score.plus(b);
            if score > best {
                best = score;
                start = s + 1;
            }
            if score.below(best) >= limit {
                break 'left;
            }
        }
        if prefix != 0 {
            score = score.plus(a);
            if score > best {
                best = score;
                start = s;
            }
            if score.below(best) >= limit {
                break 'left;
            }
        }
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:986-1017
        // The `min(s, q)` letters before the word, two a step from the right; an odd first one
        // is the last step (the drop test after the walk's last letter decides nothing).
        let (tail, pairs) = subject[s - s.min(q)..s].as_rchunks::<2>();
        let mut pos = q;
        let mut cursor = s;
        for &[earlier, later] in pairs.iter().rev() {
            score = score.plus(rows.row(pos - 1)[usize::from(later)]);
            if score > best {
                best = score;
                start = cursor - 1;
            }
            if score.below(best) >= limit {
                break 'left;
            }
            pos -= 2;
            cursor -= 2;
            score = score.plus(rows.row(pos)[usize::from(earlier)]);
            if score > best {
                best = score;
                start = cursor;
            }
            if score.below(best) >= limit {
                break 'left;
            }
        }
        if let Some(&letter) = tail.first() {
            score = score.plus(rows.row(pos - 1)[usize::from(letter)]);
            if score > best {
                best = score;
                start = cursor - 1;
            }
        }
    }
    let exact = || pssm_extend_two_hit_exact(rows, subject, first_end, s_off, q_off, dropoff, 3);
    if !<i32 as Sum>::held(best, score.below(best), limit) {
        return exact();
    }
    let left = (s_turn - start) as i32;
    let right_extend = left >= s_turn as i32 - first_end;
    let (best, right, last) = if right_extend {
        match pssm_extend_right(rows, subject, s_turn as i32, q_turn as i32, dropoff, best) {
            Some(walk) => walk,
            None => return exact(),
        }
    } else {
        (best, 0, s_turn as i32)
    };
    BlastpTwoHitUngappedResult {
        ungapped_data: BlastpUngappedData {
            q_start: q_turn as i32 - left,
            s_start: start as i32,
            length: left + right,
            score: best,
        },
        right_extend,
        s_last_off: last,
    }
}

// No NCBI counterpart: the counter (with the `xstats` feature) of the pairs `extend_pair`
// extended, for the line at exit; it changes no value.
static X_RPSPAIR_EXTENSIONS: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);

/// LOSAT_X_RPSPAIR: adds (with the `xstats` feature) the `extensions` of one block of hits.
// No NCBI counterpart: adds to a counter; it does not change any value NCBI computes.
#[inline(always)]
pub(super) fn count(extensions: u64) {
    crate::utils::xstats::add(&X_RPSPAIR_EXTENSIONS, extensions);
}

/// LOSAT_X_RPSPAIR: with LOSAT_X_STATS, the `[X_STATS] RPSPAIR extensions=N` line at exit (only
/// when N is not zero): the two-hit extensions of RPS-BLAST's word finder run by `extend_pair`;
/// none with `LOSAT_X_RPSPAIR=0`.
// No NCBI counterpart: prints a counter; it does not change any value NCBI computes.
pub(crate) fn x_rpspair_print_summary() {
    if std::env::var_os("LOSAT_X_STATS").is_none() {
        return;
    }
    let extensions = X_RPSPAIR_EXTENSIONS.load(std::sync::atomic::Ordering::Relaxed);
    if extensions > 0 {
        crate::report::ostream::diag_line!("[X_STATS] RPSPAIR extensions={extensions}");
    }
}

#[cfg(test)]
#[path = "x_pair_tests.rs"]
mod tests;
