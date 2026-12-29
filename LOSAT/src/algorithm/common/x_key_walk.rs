//! The walks of `s_BlastAaExtendLeft` / `s_BlastAaExtendRight`, and the word loop of
//! `s_BlastAaExtendTwoHit` with its left walk, on keys that carry the score and the step in one
//! `i64` (item SC2e). blastp's and BLASTX's sentinel two-hit extension
//! (`blastp/x_ungapped_sent.rs` `two_hit_in`, which `blastx/x_ungap_sent.rs` calls) and TBLASTX's
//! (`tblastx/extension/x_two_hit_fast.rs` `two_hit_sent_walks`, LOSAT_X_TBXUNGAPSENT) take them. They
//! live here, below every program, because they read only two code buffers and a table of keys.
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:804-883 (the right walk),
//! 886-921 (the left walk) and 1106-1135 (the word loop and the left walk's call). A step adds the
//! matrix score of the two codes, a score above the best becomes the best (a tie keeps the earlier
//! step), and the walk stops once the best minus the score reaches the X-drop; the right walk also
//! stops at a score of 0 or less.
//!
//! The keys: after step `i` (from 0) of a walk the key is `score << 32 - (i + 1)`, before the
//! first step `maxscore << 32`, and a step adds the matrix's key `(t << 32) - 1` for the score `t`
//! of the two codes. With `0 < i + 1 < 2^32` (a walk ends at a sentinel of a buffer of fewer than
//! `i32::MAX` bytes): `key > best` exactly when the score passes the best score (on a tie the best
//! stays at the first step, the reference's `>`); `best - key >= dropoff << 32` exactly when
//! `best_score - score >= dropoff` (the step part of the difference is in `0..2^32`); `key <= 0`
//! exactly when `score <= 0`; and the best's length is `-best & 0xffff_ffff` (`i + 1` for a best at
//! step `i`, 0 for none), its score `(best + length) >> 32` ([`best_of`]). The walk keeps no offset
//! of the best beside the key. The walks have no bound test: the callers' buffers end in sentinels
//! whose keys stop them (each caller's module comment gives the argument for its buffers).
//!
//! The left walk does not read the word again ([`word_and_left_walk`]). The reference starts it at
//! the last letter of the word's best and walks down through the word's first `right_d` letters,
//! whose scores the word loop has just added. With `F(i)` the word loop's key after `i` letters
//! (`F(0)` 0, `F(right_d)` its best), the walk's key once it has taken the letters down to letter
//! `j` is `F(right_d) - F(j)`: the score of letters `j` to `right_d - 1`, less one for each of
//! them. So its key before the word is `F(right_d)`, and its best there (0 before its first step
//! included, the first of equal scores) is `F(right_d)` less the smallest `F(j)`, `j <= right_d`,
//! of equal scores the later: the smaller key. The path takes the walk up there, one letter before
//! the word, a position that does not depend on `right_d`. That is the reference's walk unless the
//! walk stops inside the word, which takes a `k < right_d` and a `j < k` with
//! `F(j) - F(k) >= dropoff << 32`: a word in which a key falls by the X-drop below the best key
//! before it, at any letter but the last, takes the walk from the word's best down
//! (`word_and_left`).

/// The number of keys: one for each pair of codes below 32, the key of query code `q` against
/// subject code `s` at `q << 5 | s`.
pub(crate) const KEY_TABLE_LEN: usize = 32 * 32;

/// The key of a step for every pair of codes below 32 (`q << 5 | s`): `(t << 32) - 1`, `t` the
/// score of the two codes (-128 for a sentinel). The walks add it (module comment).
pub(crate) type KeyTable = [i64; KEY_TABLE_LEN];

/// The score and the length of a best key (module comment). The length is the low half of
/// `-best`, below `2^32`: as a `u32` it widens to an offset with no sign extension (TBLASTX's
/// offsets are `usize`; a sign extension put a multiply on the path from the word loop to the
/// walks, DT1-10).
// No NCBI counterpart: decodes the key of the module comment.
#[inline(always)]
pub(crate) fn best_of(best: i64) -> (i32, u32) {
    let len = best.wrapping_neg() as u32;
    (((best + i64::from(len)) >> 32) as i32, len)
}

/// A query code as the walks read it: the row of the keys (`code << 5`). blastp's block is kept
/// shifted (`u16`), BLASTX's and TBLASTX's buffers are bytes.
pub(crate) trait XQueryCode: Copy {
    /// `code << 5`.
    fn row(self) -> usize;
}

impl XQueryCode for u8 {
    #[inline(always)]
    fn row(self) -> usize {
        (self as usize) << 5
    }
}

impl XQueryCode for u16 {
    #[inline(always)]
    fn row(self) -> usize {
        self as usize
    }
}

/// One walk of `s_BlastAaExtendRight` (`RIGHT`) or `s_BlastAaExtendLeft` from `qp`, `sp`, until
/// the X-drop test (or, right, `score <= 0`) holds: (best, length, steps before the stop), on the
/// keys of the module comment.
///
/// SAFETY: walking from `qp`, `sp` in the direction, both sequences reach a sentinel (code 0)
/// with every position up to it readable and fewer than `2^32 - 1` positions before it; `keys`
/// holds the key of every pair the walk reads at `row | s` (`row` the query code's
/// [`XQueryCode::row`], `s` the subject code), the sentinel's key against every code that of a
/// score of -128; `1 <= dropoff <= 127`; and no score wraps up to the nearer sentinel.
// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:804-883 and 886-921 (module comment).
#[inline(always)]
pub(crate) unsafe fn walk<const RIGHT: bool, Q: XQueryCode>(
    keys: *const i64,
    qp: *const Q,
    sp: *const u8,
    dropoff: i32,
    maxscore: i32,
) -> (i32, u32, usize) {
    let start = (maxscore as i64) << 32;
    let (best, steps) = walk_from::<RIGHT, Q>(keys, qp, sp, dropoff, start, start);
    let (best, len) = best_of(best);
    (best, len, steps)
}

/// [`walk`] taken up again after its first steps, with the key `key` and the best key `best` it
/// has after them; `qp`, `sp` are the position of its next step. The best key it ends with, whose
/// length counts the steps before `qp` too ([`best_of`]), and the steps from `qp` before the stop.
///
/// SAFETY: as [`walk`]'s, from `qp`, `sp` on; `key` and `best` are the keys of a walk that did
/// not stop in the steps before.
// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:804-883 and 886-921 (module comment).
#[inline(always)]
unsafe fn walk_from<const RIGHT: bool, Q: XQueryCode>(
    keys: *const i64,
    qp: *const Q,
    sp: *const u8,
    dropoff: i32,
    mut key: i64,
    mut best: i64,
) -> (i64, usize) {
    let drop = (dropoff as i64) << 32;
    let mut off: isize = 0;
    let dir: isize = if RIGHT { 1 } else { -1 };
    macro_rules! step {
        ($l:lifetime) => {{
            let row = (*qp.offset(off)).row();
            let sc = *sp.offset(off) as usize;
            key += *keys.add(row | sc);
            if key > best {
                best = key;
            }
            let stop = if RIGHT {
                key <= 0 || key + drop <= best
            } else {
                key + drop <= best
            };
            if stop {
                break $l;
            }
            off += dir;
        }};
    }
    'w: loop {
        step!('w);
        step!('w);
    }
    (best, off.unsigned_abs())
}

/// The word loop of `s_BlastAaExtendTwoHit` over the `word_size` letters from `qw`, `sw`, on keys
/// from 0, and the reference's left walk from the word's best down, taken up one letter before the
/// word with the word loop's sums (module comment): the best keys of both ([`best_of`]; the word's
/// best has the length `right_d`).
///
/// SAFETY: `word_size >= 1` and the word is inside both sequences; [`walk`]'s conditions to the
/// left from the word's last letter; and no sum of the word that a code 0 is part of is above the
/// best before it (the callers' bound on `word_size` and the largest score).
// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:1106-1135 (the word loop and
// the left walk of `s_BlastAaExtendTwoHit`).
#[inline(always)]
pub(crate) unsafe fn word_and_left_walk<Q: XQueryCode>(
    keys: *const i64,
    qw: *const Q,
    sw: *const u8,
    word_size: usize,
    dropoff: i32,
) -> (i64, i64) {
    let drop = (dropoff as i64) << 32;
    let (mut key, mut best) = (0i64, 0i64);
    // the smallest key so far, and the smallest before the best's step
    let (mut low, mut low_at_best) = (0i64, 0i64);
    for i in 0..word_size - 1 {
        key += *keys.add((*qw.add(i)).row() | *sw.add(i) as usize);
        if key > best {
            best = key;
            low_at_best = low;
        }
        low = low.min(key);
        if key + drop <= best {
            // the left walk may stop inside the word
            return word_and_left(keys, qw, sw, word_size, dropoff);
        }
    }
    let last = word_size - 1;
    key += *keys.add((*qw.add(last)).row() | *sw.add(last) as usize);
    if key > best {
        best = key;
        low_at_best = low;
    }
    let (left, _) = walk_from::<false, Q>(
        keys,
        qw.sub(1),
        sw.sub(1),
        dropoff,
        best,
        best - low_at_best,
    );
    (best, left)
}

/// [`word_and_left_walk`] for a word in which the scores drop by the X-drop, where the left walk
/// may stop inside the word: the walk from the word's best down.
///
/// SAFETY: as [`word_and_left_walk`]'s.
// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:1106-1135 (as above).
#[cold]
#[inline(never)]
unsafe fn word_and_left<Q: XQueryCode>(
    keys: *const i64,
    qw: *const Q,
    sw: *const u8,
    word_size: usize,
    dropoff: i32,
) -> (i64, i64) {
    let (mut key, mut best) = (0i64, 0i64);
    for i in 0..word_size {
        key += *keys.add((*qw.add(i)).row() | *sw.add(i) as usize);
        if key > best {
            best = key;
        }
    }
    // from the best's last letter; the letter before the word when no step is above 0
    let from = best_of(best).1 as isize - 1;
    let (left, _) = walk_from::<false, Q>(keys, qw.offset(from), sw.offset(from), dropoff, 0, 0);
    (best, left)
}
