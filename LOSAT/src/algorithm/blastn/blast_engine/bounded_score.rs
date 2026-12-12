//! A sufficient rejection test for packed nucleotide score-only DP.
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:2953-3016,3033-3194
//!
//! Compare only after the interval-tree decision. No score or endpoints
//! from this test are used for reporting, insertion or ordering. When the
//! bound reaches the cutoff or a path may leave the tile, run the ordinary
//! aligner on both sides. Equal scores also run that aligner.
//!
//! In each direction verify four identical canonical pairs from the
//! byte-aligned anchor. The first four diagonal cells have scores 1..4:
//! no path can exceed its number of rows, and the diagonal is never
//! dropped. Thus all cells retained in row four and later are at least
//! 3 - X (row four starts after the maximum 3 of row three). We keep
//! this fixed threshold for the whole tile, even after the maximum rises.
//!
//! At the end of row four, column 4+d has at most min(4,4+d)
//! substitutions and at least |d| gaps when d != 0. Its maximum is thus
//! 4 - (5 + 2*d) for d>0 and 4 - (5 + 3*|d|) for d<0. The vertical gap
//! entering the next row in this column pays at least two more for d<0.
//! For d>=0 the vertical gap costs at least seven on top of the horizontal
//! gaps needed for the excess columns. All these are upper bounds.
//!
//! The three affine transitions preserve upper bounds. A discarded gap
//! state cannot win a later surviving cell: extending it only subtracts
//! score, and the threshold never falls. Every cell outside the initial
//! d=-8..7 is below 3-X for X<=16. Any later path out crosses an edge,
//! which forces a fallback while live. If an entire row dies, no path
//! continues. A subject end also ends the walk. Zero encodes a dead cell, otherwise the stored value is
//! score - (3-X) + 1, at most X+2+20 <= 38. A dead diagonal is masked
//! before it can earn another match.

use core::arch::x86_64::*;

const ROWS: usize = 24;

/// Check the actual matrix used by the packed aligner. Ambiguity
/// scores may differ from a canonical mismatch. Optimistically charge
/// a match for them. Require both orientations for the two DP kernels.
pub(super) fn supports(matrix: &[i32; 256]) -> bool {
    (0..4).all(|s| {
        (0..16).all(|q| {
            let v = matrix[s * 16 + q];
            let valid = if q == s {
                v == 1
            } else if q < 4 {
                v == -3
            } else {
                (i32::MIN / 2..=1).contains(&v)
            };
            valid && matrix[q * 16 + s] == v
        })
    })
}

/// The caller checked the scoring matrix and affine penalties (5, 2).
/// `q_seed` and `s_seed` already include NCBI's preliminary seed shift.
#[inline]
pub(super) fn below(
    query: &[u8],
    subject: &[u8],
    subject_len: usize,
    q_seed: usize,
    s_seed: usize,
    x: i32,
    cutoff: i32,
) -> bool {
    if !(7..=16).contains(&x) || cutoff <= 8 {
        return false;
    }
    let adjust = 4 - (s_seed & 3);
    let q = q_seed.saturating_add(adjust);
    let s = s_seed.saturating_add(adjust);
    if q < 4
        || query.len().saturating_sub(q) < 4
        || s < 4
        || subject_len.saturating_sub(s) < 4
        || subject.len() < subject_len.div_ceil(4)
    {
        return false;
    }
    // The alignment anchor is in bounds, so the normal aligner never
    // backs it up by four. Compare raw letters, including ambiguities.
    let bases = |b: u8| [b >> 6, b >> 4 & 3, b >> 2 & 3, b & 3];
    if query[q - 4..q] != bases(subject[s / 4 - 1]) || query[q..q + 4] != bases(subject[s / 4]) {
        return false;
    }
    // An edge tile has fewer real rows. Missing columns can be
    // pessimistic for the synthetic cells: they are outside the real
    // DP and no path within the real columns depends on them.
    const HALF: usize = ROWS + 8;
    let mut padded;
    let (query, q) = if q < HALF || query.len() - q < HALF {
        padded = [255u8; 2 * HALF];
        let before = q.min(HALF);
        let after = (query.len() - q).min(HALF);
        padded[HALF - before..HALF + after].copy_from_slice(&query[q - before..q + after]);
        (&padded[..], HALF)
    } else {
        (query, q)
    };
    let Some(left) = side::<true>(query, subject, q, s, x, s) else {
        return false;
    };
    side::<false>(query, subject, q, s, x, subject_len - s)
        .is_some_and(|right| left + right < cutoff)
}

#[inline(always)]
fn side<const REVERSE: bool>(
    query: &[u8],
    subject: &[u8],
    q: usize,
    s: usize,
    x: i32,
    available: usize,
) -> Option<i32> {
    // Physical byte order always follows increasing query addresses.
    // Left extensions therefore use mirrored lanes and opposite shifts.
    // SAFETY: SSE2 is baseline on x86-64. The only unaligned load
    // starts at least q-ROWS-7 and ends before q+ROWS+8, checked by
    // below(), with an edge tile padded to that extent.
    unsafe {
        let row = if REVERSE {
            _mm_setr_epi8(19, 17, 15, 13, 11, 9, 7, 0, 8, 11, 14, 17, 20, 23, 26, 29)
        } else {
            _mm_setr_epi8(29, 26, 23, 20, 17, 14, 11, 8, 0, 7, 9, 11, 13, 15, 17, 19)
        };
        let first_gap = if REVERSE {
            _mm_setr_epi8(7, 7, 7, 7, 7, 7, 7, 7, 2, 2, 2, 2, 2, 2, 2, 2)
        } else {
            _mm_setr_epi8(2, 2, 2, 2, 2, 2, 2, 2, 7, 7, 7, 7, 7, 7, 7, 7)
        };
        let zero = _mm_setzero_si128();
        let mut h = _mm_subs_epu8(_mm_set1_epi8((x + 2) as i8), row);
        let mut e = _mm_subs_epu8(h, first_gap);
        let mut best = h;
        for i in 5..=ROWS.min(available) {
            let pos = if REVERSE { s - i } else { s + i - 1 };
            let base = (subject[pos >> 2] >> (2 * (3 - (pos & 3)))) & 3;
            let lo = if REVERSE { q - i - 7 } else { q + i - 1 - 8 };
            let letters = _mm_loadu_si128(query.as_ptr().add(lo).cast());
            let is_match = _mm_or_si128(
                _mm_cmpeq_epi8(letters, _mm_set1_epi8(base as i8)),
                _mm_cmpgt_epi8(letters, _mm_set1_epi8(3)),
            );
            let diag = _mm_subs_epu8(
                _mm_add_epi8(h, _mm_set1_epi8(1)),
                _mm_andnot_si128(is_match, _mm_set1_epi8(4)),
            );
            e = if REVERSE {
                _mm_slli_si128::<1>(e)
            } else {
                _mm_srli_si128::<1>(e)
            };
            h = _mm_max_epu8(_mm_andnot_si128(_mm_cmpeq_epi8(h, zero), diag), e);
            // Horizontal affine gap: open from each source one column
            // away, then take the decayed prefix maximum. Distances
            // 1..8 suffice: a gap of length 6 already costs 17, more
            // than X. Its starting score cannot exceed the best seen,
            // so it cannot survive X-drop anywhere in the real DP.
            macro_rules! shift {
                ($v:expr, $n:literal) => {
                    if REVERSE {
                        _mm_srli_si128::<$n>($v)
                    } else {
                        _mm_slli_si128::<$n>($v)
                    }
                };
            }
            let mut f = shift!(_mm_subs_epu8(h, _mm_set1_epi8(7)), 1);
            f = _mm_max_epu8(f, shift!(_mm_subs_epu8(f, _mm_set1_epi8(2)), 1));
            f = _mm_max_epu8(f, shift!(_mm_subs_epu8(f, _mm_set1_epi8(4)), 2));
            f = _mm_max_epu8(f, shift!(_mm_subs_epu8(f, _mm_set1_epi8(8)), 4));
            h = _mm_max_epu8(h, f);
            let dead = _mm_movemask_epi8(_mm_cmpeq_epi8(h, zero));
            if dead == 0xffff {
                return Some(score(best, x));
            }
            if dead & 0x8001 != 0x8001 {
                return None;
            }
            best = _mm_max_epu8(best, h);
            e = _mm_max_epu8(
                _mm_subs_epu8(e, _mm_set1_epi8(2)),
                _mm_subs_epu8(h, _mm_set1_epi8(7)),
            );
        }
        // The end of the subject is also the end of this DP direction.
        (available <= ROWS).then(|| score(best, x))
    }
}

#[inline(always)]
fn score(best: __m128i, x: i32) -> i32 {
    let mut lanes = [0u8; 16];
    // SAFETY: the store writes exactly the 16 bytes of lanes.
    unsafe { _mm_storeu_si128(lanes.as_mut_ptr().cast(), best) };
    i32::from(lanes.into_iter().max().unwrap()) - x + 2
}

#[cfg(test)]
#[path = "bounded_score_tests.rs"]
mod tests;
