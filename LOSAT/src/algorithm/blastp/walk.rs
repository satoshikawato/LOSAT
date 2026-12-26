//! Independent left walks from the three-letter prefix turn. A read at index
//! zero counts as a step for diagnostics, as in the existing sentinel walk.
// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:886-921
// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:1104-1136
use super::{walk, XSentQuery, XSentSubject};

#[derive(Clone, Copy, Default, Debug, PartialEq, Eq)]
pub(crate) struct Lane {
    pub q: i32,
    pub s: i32,
    pub x: i32,
}

#[derive(Clone, Copy, Default, Debug, PartialEq, Eq)]
pub(crate) struct Answer {
    pub score: i32,
    pub len: i32,
    pub steps: i32,
}

/// # Safety
/// For each of the first n lanes, q and s are nonnegative unpadded turn
/// offsets at most the respective sequence lengths, x is in 1..=127. For
/// V on x86_64 the caller has verified AVX2. The buffers meet the checked
/// sentinel contracts of the parent module.
// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:886-921
#[inline(always)]
pub(crate) unsafe fn run<const V: bool>(
    q: &XSentQuery,
    s: XSentSubject<'_>,
    lane: &[Lane; 8],
    n: usize,
) -> [Answer; 8] {
    debug_assert!(n <= 8);
    debug_assert!(lane[..n].iter().all(|p| p.q >= 0
        && p.q as usize <= q.padded.len() - 2
        && p.s >= 0
        && p.s as usize <= s.aa_seq.len() - 2
        && (1..=127).contains(&p.x)));
    #[cfg(target_arch = "x86_64")]
    if V && s.aa_seq.len() >= 4 {
        // SAFETY: CPU and positions as above. Four bytes are available for
        // a gather at subject offset zero even if one lane has very little room.
        return unsafe { vector(q, s, lane, n) };
    }
    let mut answer = [Answer::default(); 8];
    for (dst, p) in answer[..n].iter_mut().zip(lane.iter()) {
        if p.q > 0 && p.s > 0 {
            // SAFETY: in the padded arrays the turn itself indexes the
            // preceding residue. Both walks meet a checked leading sentinel.
            let (score, len, off) = unsafe {
                walk::<false, u16>(
                    q.keys.as_ptr(),
                    q.padded.as_ptr().add(p.q as usize),
                    s.aa_seq.as_ptr().add(p.s as usize),
                    p.x,
                    0,
                )
            };
            *dst = Answer {
                score,
                len: len as i32,
                steps: off as i32 + 1,
            };
        }
    }
    answer
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:886-921
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
#[inline]
unsafe fn vector(q: &XSentQuery, s: XSentSubject<'_>, lane: &[Lane; 8], n: usize) -> [Answer; 8] {
    use std::arch::x86_64::*;
    let zero = _mm256_setzero_si256();
    let two = _mm256_set1_epi32(2);
    let id = _mm256_setr_epi32(0, 1, 2, 3, 4, 5, 6, 7);
    let mut qi: __m256i = std::mem::transmute(lane.map(|p| p.q));
    let mut si: __m256i = std::mem::transmute(lane.map(|p| p.s));
    let x: __m256i = std::mem::transmute(lane.map(|p| p.x));
    let mut live = _mm256_and_si256(
        _mm256_cmpgt_epi32(_mm256_set1_epi32(n as i32), id),
        _mm256_cmpgt_epi32(_mm256_min_epi32(qi, si), zero),
    );
    qi = _mm256_and_si256(qi, live);
    si = _mm256_and_si256(si, live);
    let mut score = zero;
    let mut best = zero;
    let mut len = zero;
    let mut steps = zero;
    // SAFETY: on little-endian x86_64 the upper dword of each key holds
    // the signed substitution score minus one. The table has 1024 i64 keys.
    let high = q.keys.as_ptr().cast::<u8>().add(4).cast::<i32>();
    while _mm256_movemask_epi8(live) != 0 {
        // SAFETY: live indices only decrease, and a zero code scores -128
        // and retires its lane even at X=127. No lane decrements past zero.
        // The query dword covers u16[qi..=qi+1] up to the trailing pad.
        // Subject bytes start at max(si-2,0) and end at max(si+1,3),
        // at most the final pad. All three gathers suppress inactive loads.
        let row = _mm256_mask_i32gather_epi32::<2>(zero, q.padded.as_ptr().cast(), qi, live);
        let base = _mm256_max_epi32(zero, _mm256_sub_epi32(si, two));
        let word = _mm256_mask_i32gather_epi32::<1>(zero, s.aa_seq.as_ptr().cast(), base, live);
        let shift = _mm256_slli_epi32::<3>(_mm256_min_epi32(si, two));
        let col = _mm256_srlv_epi32(word, shift);
        let index = _mm256_or_si256(
            _mm256_and_si256(row, _mm256_set1_epi32(31 << 5)),
            _mm256_and_si256(col, _mm256_set1_epi32(31)),
        );
        // SAFETY: 0..=1023 selects byte ranges [4,8)..[8188,8192).
        let t = _mm256_mask_i32gather_epi32::<8>(zero, high, index, live);
        // live is -1 or 0. Restoring the high dword adds one only to
        // live lanes. The parent's bounds give best <= M * query length,
        // score >= -255, and steps <= query length + 1, all within i32.
        score = _mm256_add_epi32(score, _mm256_sub_epi32(t, live));
        steps = _mm256_sub_epi32(steps, live);
        let improved = _mm256_cmpgt_epi32(score, best);
        len = _mm256_blendv_epi8(len, steps, improved);
        best = _mm256_max_epi32(best, score);
        live = _mm256_and_si256(live, _mm256_cmpgt_epi32(x, _mm256_sub_epi32(best, score)));
        qi = _mm256_add_epi32(qi, live);
        si = _mm256_add_epi32(si, live);
    }
    // SAFETY: each register contains exactly eight initialized i32 values.
    let score: [i32; 8] = std::mem::transmute(best);
    let len: [i32; 8] = std::mem::transmute(len);
    let steps: [i32; 8] = std::mem::transmute(steps);
    std::array::from_fn(|i| Answer {
        score: score[i],
        len: len[i],
        steps: steps[i],
    })
}

#[cfg(test)]
#[path = "walk_tests.rs"]
mod tests;
