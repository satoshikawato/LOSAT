//! LOSAT_X_BNDPBOUND: a proof, made before the preliminary score-only gapped alignment of an
//! ungapped hit, that the alignment cannot reach the hit-saving cutoff; the loop then rejects the
//! hit without running the aligner.
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:2953-3016,3033-3194
//! No NCBI counterpart: NCBI runs `Blast_SemiGappedAlign` on both sides of every hit the interval
//! tree does not contain and compares the sum with the cutoff (`BLAST_GetGappedScore`). This file
//! computes an upper bound of that sum; when the bound is below the cutoff, the aligner's sum is
//! too, so the loop's test (`prelim_score < cutoff_score`) rejects the hit as it would after the
//! aligner, and nothing the aligner returns is used for a rejected hit. When the bound reaches the
//! cutoff, or the proof does not hold (below), the aligner runs as before.
//!
//! The aligner (`blast_align_packed_nucl_scalar` in `alignment/gapped.rs`, and the SIMD kernel
//! that returns the same values) fills a grid of subject rows `r` (0 = no subject letter) and
//! query columns `c` (0 = no query letter) from the origin (0, 0) of score 0. A cell's value is the
//! largest of the diagonal step from (r-1, c-1) plus the matrix score of the two letters, the
//! vertical gap state left by (r-1, c) and the horizontal gap state left by (r, c-1); a gap state
//! is the larger of the cell's value minus `gap_open + gap_extend` and the previous state minus
//! `gap_extend`. A cell lives while its value is at least `best - X`, with `best` the largest
//! value seen so far (the origin's 0 at first, rising as the cells are filled) and `X` the larger
//! of the X-dropoff and `gap_open + gap_extend`; a dead cell passes nothing on, and the aligner
//! returns `best`. Two departures of the aligner from this recurrence only carry values that are
//! already below `best - X` (a dead cell keeps its old vertical state, and the horizontal state
//! passes a dead cell without paying `gap_extend`): such a value made the cell dead, `best` never
//! falls, and every later value made from it is smaller, so it never makes a cell live and never
//! becomes `best`.
//!
//! The bound runs the same recurrence on the same letters and scores, on both sides, with these
//! differences, each of which can only raise the result:
//! - The threshold is `floor - X`, with `floor` a score that the aligner's `best` is known to have
//!   reached before the row: 0 at first, then the score of the main diagonal (the ungapped path
//!   from the anchor) while each of its cells is certain to live, that is while its score is at
//!   least the bound's own largest value so far minus `X` (the bound's values are at least the
//!   aligner's, below). `floor <= best` at every cell, so the bound keeps every cell the aligner
//!   keeps.
//! - By induction over the cells in the aligner's order, every cell the aligner keeps has in the
//!   bound a value at least the aligner's: each term of the aligner's maximum comes from a cell or
//!   gap state the aligner keeps (by the remark above), the bound has that term at least as large,
//!   and so the cell is live in the bound too. A gap state below the threshold is dropped in the
//!   bound: it, and every state made from it, is below every later threshold of the aligner.
//!   Hence the bound's largest value is at least the aligner's `best`.
//! - The bound fills only a band of `2 * HALF + 1` diagonals (`c - r` from `-HALF` to `HALF`) and
//!   `ROWS` rows. A path of the aligner that leaves the band passes a live cell of an edge
//!   diagonal; a live edge cell, or a live cell after `ROWS` rows while the subject goes on, makes
//!   the bound give up (`None`) and the aligner runs. A row with no live cell ends the aligner as
//!   it ends the bound; the end of the subject ends both, and a column past the end of the query
//!   exists in neither.
//!
//! The bound also gives up as soon as its value reaches what the cutoff needs, so a hit that the
//! aligner keeps costs the bound no more than the rows it takes to reach the cutoff.

use std::sync::atomic::{AtomicU64, Ordering};

/// LOSAT_X_BNDPBOUND, LOSAT_X_STATS: the hits whose aligner call the bound replaced, added once
/// per list of hits (`count`) and printed at exit (`print_summary`).
static X_BNDPBOUND_SKIPPED: AtomicU64 = AtomicU64::new(0);

/// LOSAT_X_STATS: adds the hits of one list whose aligner call the bound replaced.
// No NCBI counterpart: adds to a counter; it does not change any value NCBI computes.
pub(super) fn count(skipped: u64) {
    if skipped > 0 && crate::utils::xstats::on() {
        X_BNDPBOUND_SKIPPED.fetch_add(skipped, Ordering::Relaxed);
    }
}

/// LOSAT_X_STATS: the `[X_STATS] BNDPBOUND skipped=N` line at exit (only when N is not zero): the
/// hits whose preliminary score-only alignment the bound proved below the cutoff and skipped;
/// none with `LOSAT_X_BNDPBOUND=0`.
// No NCBI counterpart: prints a counter; it does not change any value NCBI computes.
pub(super) fn print_summary() {
    if !crate::utils::xstats::on() {
        return;
    }
    let skipped = X_BNDPBOUND_SKIPPED.load(Ordering::Relaxed);
    if skipped > 0 {
        crate::report::ostream::diag_line!("[X_STATS] BNDPBOUND skipped={skipped}");
    }
}

/// The score a rejected hit's value carries out of `x_prelim_extend` (the look-ahead's value of
/// the aligner call): below every cutoff `below` rejects at (those are at least 1), and below
/// every score of the aligner (at least 0), so the loop counts it as the bound's.
pub(super) const REJECTED: i32 = -1;

/// Half the band's width in diagonals, and the band's rows. Beyond them the bound gives up and the
/// aligner runs; they bound the bound's work on a hit it cannot reject, not its result.
const HALF: usize = 32;
const LANES: usize = 2 * HALF + 1;
const ROWS: usize = 128;
/// A dead cell. Far below any score, so subtracting a gap cost or adding a matrix score once
/// cannot wrap; dead values are reset to it at once.
const DEAD: i32 = i32::MIN / 4;

/// Whether the sum of the two score-only alignments of the preliminary stage from the seed
/// (`qs`, `ss`) is certainly below `cutoff`: what `extend_gapped_heuristic_with_scratch` (dynamic
/// programming) would give from these arguments, on the query's letters `query` (BLASTNA) and the
/// packed subject `packed` of `s_len` letters, with the matrix, gap costs and X-dropoff given.
/// `false` when the bound reaches the cutoff or the proof does not hold: the caller then runs the
/// aligner.
// No NCBI counterpart (the file's head).
pub(super) fn below(
    query: &[u8],
    packed: &[u8],
    s_len: usize,
    qs: usize,
    ss: usize,
    matrix: &[i32; 256],
    gap_open: i32,
    gap_extend: i32,
    x_drop: i32,
    cutoff: i32,
) -> bool {
    // Both sides' values are at least 0 (the origin), so a cutoff of 0 or less is always reached.
    if cutoff <= 0 || qs >= query.len() || ss >= s_len {
        return false;
    }
    // The anchor of `extend_gapped_heuristic_with_scratch`: the seed moved to the next byte
    // boundary of the packed subject, or back by four when that passes an end.
    let adjust = 4 - ss % 4;
    let mut ql = qs + adjust;
    let mut sl = ss + adjust;
    if ql > query.len() || sl > s_len {
        ql = ql.saturating_sub(4);
        sl = sl.saturating_sub(4);
    }
    let goe = gap_open + gap_extend;
    let scoring = Scoring {
        matrix,
        goe,
        ext: gap_extend,
        x: x_drop.max(goe),
    };
    // The left side: rows are the subject's letters before `sl`, columns the query's before `ql`.
    let Some(left) = side::<true>(&scoring, query, packed, ql, sl, sl, ql, cutoff) else {
        return false;
    };
    if ql >= query.len() || sl >= s_len {
        return left < cutoff;
    }
    side::<false>(
        &scoring,
        query,
        packed,
        ql,
        sl,
        s_len - sl,
        query.len() - ql,
        cutoff - left,
    )
    .is_some_and(|right| left + right < cutoff)
}

/// The scores of the aligner: the matrix, `gap_open + gap_extend`, `gap_extend` and the X-dropoff
/// as the aligner uses it (at least `gap_open + gap_extend`).
struct Scoring<'a> {
    matrix: &'a [i32; 256],
    goe: i32,
    ext: i32,
    x: i32,
}

/// The subject's letter of row `r` (from 1) of one side, read as the aligner reads it (a byte past
/// the end of `packed` reads as 0).
#[inline(always)]
fn subject_letter<const REVERSE: bool>(packed: &[u8], sl: usize, r: usize) -> usize {
    let (byte, shift) = if REVERSE {
        ((sl - r) / 4, (r - 1) % 4)
    } else {
        ((sl + 3) / 4 + (r - 1) / 4, 3 - (r - 1) % 4)
    };
    usize::from((packed.get(byte).copied().unwrap_or(0) >> (2 * shift)) & 3)
}

/// The query's letter of column `c` (from 1) of one side, read as the aligner reads it.
#[inline(always)]
fn query_letter<const REVERSE: bool>(query: &[u8], ql: usize, c: usize) -> usize {
    let at = if REVERSE { ql - c } else { ql + c - 1 };
    usize::from(query.get(at).copied().unwrap_or(0))
}

/// The bound of one side: `rows` subject letters and `cols` query letters from the anchor
/// (`ql`, `sl`). `Some(bound)` (the bound's largest value, at least the aligner's score of this
/// side) when it is below `need`; `None` when it reaches `need` or the proof does not hold.
// No NCBI counterpart (the file's head).
fn side<const REVERSE: bool>(
    scoring: &Scoring<'_>,
    query: &[u8],
    packed: &[u8],
    ql: usize,
    sl: usize,
    rows: usize,
    cols: usize,
    need: i32,
) -> Option<i32> {
    // The aligner returns 0 for an empty side.
    if rows == 0 || cols == 0 {
        return (0 < need).then_some(0);
    }
    let &Scoring {
        matrix,
        goe,
        ext,
        x,
    } = scoring;
    // Lane `k` holds the diagonal `c - r = k - HALF`. `h[k]`: the value of the row's cell (DEAD
    // when dead or absent); `e[k]`: the vertical gap state that the next row's cell of lane `k`
    // receives. Lanes outside the live range of the last row hold DEAD in both.
    let mut h = [DEAD; LANES];
    let mut e = [DEAD; LANES];
    let mut floor = 0i32;
    let mut thr = -x;
    let mut best = 0i32;
    // Row 0: the origin and the horizontal gap from it, while it lives (the aligner's first loop).
    h[HALF] = 0;
    e[HALF - 1] = -goe;
    let mut lo = HALF;
    let mut hi = HALF;
    let mut gap = -goe;
    while hi + 1 < LANES && hi + 1 - HALF <= cols && gap >= thr {
        hi += 1;
        h[hi] = gap;
        e[hi - 1] = (gap - goe).max(DEAD);
        if e[hi - 1] < thr {
            e[hi - 1] = DEAD;
        }
        gap -= ext;
    }
    if hi == LANES - 1 {
        return None;
    }
    // The highest lane whose `e` may be live.
    let mut e_hi = hi - 1;
    // The main diagonal's score while each of its cells is certain to live in the aligner.
    let mut diagonal = 0i32;
    let mut diagonal_live = true;
    for r in 1..=rows {
        if r > ROWS {
            return None;
        }
        // The matrix row of the subject's letter, indexed by the query's letter as the aligner does.
        let row = subject_letter::<REVERSE>(packed, sl, r) * 16;
        // Lanes with a column below 0 or past the query's end do not exist.
        let k_first = (lo - 1).max(HALF.saturating_sub(r));
        // A live lane of the last row has a column at most `cols`, so the band holds one here.
        let Some(k_last) = (cols + HALF).checked_sub(r).map(|k| k.min(LANES - 1)) else {
            return None;
        };
        let mut new_lo = usize::MAX;
        let mut new_hi = 0usize;
        let mut horizontal = DEAD;
        let mut k = k_first;
        while k <= k_last {
            let c = r + k - HALF;
            let diag = if c >= 1 && k >= lo && k <= hi {
                h[k] + matrix[row + query_letter::<REVERSE>(query, ql, c)]
            } else {
                DEAD
            };
            let vertical = e[k];
            let mut v = diag.max(vertical).max(horizontal);
            if v < thr {
                v = DEAD;
            } else {
                new_lo = new_lo.min(k);
                new_hi = k;
                best = best.max(v);
            }
            h[k] = v;
            if k > 0 {
                let next = (v - goe).max(vertical - ext);
                e[k - 1] = if next < thr { DEAD } else { next };
            }
            let next = (v - goe).max(horizontal - ext);
            horizontal = if next < thr { DEAD } else { next };
            // Past the last row's live lanes only the horizontal gap can bring a lane to life.
            if k >= hi && horizontal == DEAD {
                break;
            }
            k += 1;
        }
        let k_end = k.min(k_last);
        // Lanes not visited keep DEAD: those past `k_end` (live in the last row at most up to
        // `hi`, absent or dead now), and the states this row did not write.
        for slot in &mut h[k_end + 1..=hi.max(k_end)] {
            *slot = DEAD;
        }
        for slot in &mut e[k_end..=e_hi.max(k_end)] {
            *slot = DEAD;
        }
        e_hi = k_end.saturating_sub(1);
        if new_lo == usize::MAX {
            // No live cell: the aligner stops at this row too.
            return (best < need).then_some(best);
        }
        if new_lo == 0 || new_hi == LANES - 1 || best >= need {
            return None;
        }
        lo = new_lo;
        hi = new_hi;
        // The main diagonal (lane HALF, cell (r, r)): its score is at most the aligner's value of
        // the cell while the earlier cells live; the cell lives when that score is at least the
        // bound's largest value (at least the aligner's `best`) minus X. Then the aligner's
        // `best` has reached it.
        if diagonal_live && r <= cols {
            diagonal += matrix[row + query_letter::<REVERSE>(query, ql, r)];
            if diagonal >= best - x {
                floor = floor.max(diagonal);
                thr = floor - x;
            } else {
                diagonal_live = false;
            }
        } else {
            diagonal_live = false;
        }
    }
    // The end of the subject ends the aligner's side.
    (best < need).then_some(best)
}

#[cfg(test)]
#[path = "bounded_score_tests.rs"]
mod tests;
