//! No NCBI counterpart (a vector form of one NCBI loop): the score-only X-drop extension of
//! `s_BlastAlignPackedNucl` on 16 lanes of 8 bits, for the preliminary gapped stage of blastn
//! (every task that runs the dynamic-programming extension: blastn, blastn-short, rmblastn,
//! dc-megablast). x86_64 only (SSSE3 and SSE4.1; the AVX encoding where the CPU has it).
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:3033-3194
//!
//! What it computes. The same recurrence, value representation and steps as the 16-lane blocks of
//! the 8-bit kernels (`x_xdrop_avx2.rs` `block8x`, `xdrop_simd.rs` `align_body8`), so the argument
//! at the head of `xdrop_simd.rs` holds as it stands: with `thr = best_score - x_dropoff` at the
//! moment a cell is evaluated, a surviving cell's score is decided by candidates `>= thr`, and what
//! the lanes compute differently from the C loop is below `thr` in both. Stored value =
//! `score - base + bias`, 0 = minus infinity, `bias = X + goe + max_m + 1`, rebase when the best
//! passes `127 - bias - max_m`. Blocks start at `first_b_index + 16k`; past the band a row stops at
//! the first block start where the row gap entering the block is below the threshold, or at the
//! end of the query. E of a dropped cell is stored as 0 (the `EM` form of `x_xdrop_avx2.rs`), the
//! lanes at and past the end of the query are masked in the one block that crosses it (the `LM`
//! form). The row gap is the plain prefix maximum `max_j (v[j] + (j+1)g) - i*g` of `x_xdrop_avx2.rs`,
//! exact when `v + 15g` fits a byte (`v <= 127`, so `gap_extend <= 8`). The result (offsets, score,
//! cells) is the one the 16-lane kernels return, which is the scalar port's
//! (`blast_align_packed_nucl_scalar`; test `ntso_kernel_gives_the_scalar_ports_results` in
//! `algorithm/blastn/alignment/gapped_tests.rs`).
//!
//! What it leaves out, and why that is less work per call and per row than `xdrop_align`: no
//! traceback, fence or 16/32-bit rows (score-only calls on a packed subject use none); the four row
//! tables (one per subject base) are packed from the first 64 matrix cells with saturating packs
//! (the 8-bit plane of `build_row_table`), not compared with a cached matrix; the query letters are
//! loaded in place, 16 at a time (reversed with one shuffle for the left extension), not copied;
//! the rows are not cleared before a call: each call leaves them as it found them (all zero) by
//! clearing the lanes it wrote. A call these rows cannot hold returns None and the existing
//! cascade (`xdrop_align`, then the scalar port) runs it, as the 8-bit kernels hand a call to the
//! 16-bit ones.

#![allow(clippy::too_many_arguments)]

use core::arch::x86_64::*;

type X = __m128i;
type W = __m256i;

/// Lanes below lane 0 of the rows (the first block reads lane -1).
const PAD: usize = 32;
/// Lanes past the room a row may use (as `XdropScratch::fits`).
const MARGIN: usize = 2 * PAD + 64;

/// `LANE_MASK32[32 - n..]` has the first `n` bytes set (the 32-lane blocks).
static LANE_MASK32: [u8; 64] = {
    let mut m = [0u8; 64];
    let mut i = 0;
    while i < 32 {
        m[i] = 255;
        i += 1;
    }
    m
};

/// `LANE_MASK[16 - n..]` has the first `n` bytes set.
static LANE_MASK: [u8; 32] = [
    255, 255, 255, 255, 255, 255, 255, 255, 255, 255, 255, 255, 255, 255, 255, 255, 0, 0, 0, 0, 0,
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
];

/// No NCBI counterpart: whether this kernel runs (`LOSAT_X_DPNTSO`, strict set, on unless `=0`,
/// and a CPU with SSSE3 and SSE4.1), read once. 2: the AVX encoding; 1: SSE4.1; 0: off.
pub(crate) fn level() -> u8 {
    use std::sync::OnceLock;
    static LEVEL: OnceLock<u8> = OnceLock::new();
    *LEVEL.get_or_init(|| {
        if !crate::utils::xswitch::on("LOSAT_X_DPNTSO") {
            return 0;
        }
        if !(is_x86_feature_detected!("ssse3") && is_x86_feature_detected!("sse4.1")) {
            return 0;
        }
        if is_x86_feature_detected!("avx2")
            && is_x86_feature_detected!("bmi1")
            && is_x86_feature_detected!("lzcnt")
        {
            2
        } else {
            1
        }
    })
}

static X_CALLS: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);
static X_DECLINED: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);

/// No NCBI counterpart: counts one call of `align` for the `[X_STATS] DPNTSO` line (with
/// `LOSAT_X_STATS` only: the caller tests `xstats::on`); `ran` = it returned a result.
pub(crate) fn x_count(ran: bool) {
    use std::sync::atomic::Ordering::Relaxed;
    if ran {
        X_CALLS.fetch_add(1, Relaxed);
    } else {
        X_DECLINED.fetch_add(1, Relaxed);
    }
}

/// The `[X_STATS] DPNTSO calls= declined=` line `main` prints at exit with `LOSAT_X_STATS`, once
/// the kernel was asked for a call: the calls it ran and the calls it handed to `xdrop_align`.
// No NCBI counterpart: prints two counters; it changes no value NCBI computes.
pub fn print_summary() {
    use std::sync::atomic::Ordering::Relaxed;
    let (calls, declined) = (X_CALLS.load(Relaxed), X_DECLINED.load(Relaxed));
    if crate::utils::xstats::on() && calls + declined > 0 {
        crate::report::ostream::diag_line!("[X_STATS] DPNTSO calls={calls} declined={declined}");
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:3087-3093
// `best` (two rows: the row read and the row written) and `best_gap` of NCBI's `score_array`, as
// bytes. Kept in the extension's scratch and reused, as NCBI keeps `dp_mem`. Every lane is 0
// between calls.
pub(crate) struct NtSoRows {
    h0: Vec<u8>,
    h1: Vec<u8>,
    e: Vec<u8>,
}

impl NtSoRows {
    pub(crate) const fn new() -> Self {
        Self {
            h0: Vec::new(),
            h1: Vec::new(),
            e: Vec::new(),
        }
    }

    #[inline(always)]
    fn fits(&self, lanes: usize) -> bool {
        self.e.len() >= lanes + MARGIN
    }

    #[cold]
    #[inline(never)]
    fn grow(&mut self, lanes: usize) {
        let n = (lanes + MARGIN + 64).max(2 * self.e.len()).max(1024);
        self.h0.resize(n, 0);
        self.h1.resize(n, 0);
        self.e.resize(n, 0);
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:3176-3180
    // `XdropScratch::x_room` on these rows: where NCBI grows `score_array`, the lanes from `d` on
    // move down to lane 0 when half the rows or more lie below the band start `first`, else the
    // rows grow. `dirty` is the end of the lanes written; the `d` lanes freed at the top become 0.
    #[cold]
    #[inline(never)]
    fn room(&mut self, first: usize, lanes: usize, dirty: usize) -> usize {
        let mut d = 0;
        if 2 * first >= self.e.len() {
            d = first.saturating_sub(64) & !63;
        }
        if d > 0 {
            let n = (PAD + dirty + 32).min(self.e.len());
            for v in [&mut self.h0, &mut self.h1, &mut self.e] {
                if PAD + d < n {
                    v.copy_within(PAD + d..n, PAD);
                    v[n - d..n].fill(0);
                } else if PAD < n {
                    v[PAD..n].fill(0);
                }
            }
        }
        if !self.fits(lanes - d) {
            self.grow(lanes - d);
        }
        d
    }

    /// Lanes `PAD .. PAD + dirty + 16` back to 0 (every lane a call can have written).
    #[inline(always)]
    unsafe fn clear(&mut self, dirty: usize) {
        let n = (PAD + dirty + 16).min(self.e.len());
        let z = _mm_setzero_si128();
        let (p0, p1, pe) = (
            self.h0.as_mut_ptr(),
            self.h1.as_mut_ptr(),
            self.e.as_mut_ptr(),
        );
        let mut i = PAD;
        while i + 16 <= n {
            stx(p0.add(i), z);
            stx(p1.add(i), z);
            stx(pe.add(i), z);
            i += 16;
        }
        while i < n {
            *p0.add(i) = 0;
            *p1.add(i) = 0;
            *pe.add(i) = 0;
            i += 1;
        }
    }
}

impl Default for NtSoRows {
    fn default() -> Self {
        Self::new()
    }
}

#[inline(always)]
unsafe fn ldx<T>(p: *const T) -> X {
    _mm_loadu_si128(p as *const X)
}
#[inline(always)]
unsafe fn stx<T>(p: *mut T, v: X) {
    _mm_storeu_si128(p as *mut X, v)
}
/// Inclusive prefix maximum (unsigned 8-bit) over 16 lanes.
#[inline(always)]
unsafe fn pmax8x(w: X) -> X {
    let p = _mm_max_epu8(w, _mm_bslli_si128::<1>(w));
    let p = _mm_max_epu8(p, _mm_bslli_si128::<2>(p));
    let p = _mm_max_epu8(p, _mm_bslli_si128::<4>(p));
    _mm_max_epu8(p, _mm_bslli_si128::<8>(p))
}
// The 32-lane helpers of `x_xdrop_avx2.rs` (`up1_8`, `pmax8`, `last8`), used by the AVX instance
// only (`body::<_, true>` inlined into `align_avx`).
#[inline(always)]
unsafe fn ld32<T>(p: *const T) -> W {
    _mm256_loadu_si256(p as *const W)
}
#[inline(always)]
unsafe fn st32<T>(p: *mut T, v: W) {
    _mm256_storeu_si256(p as *mut W, v)
}
/// Lanes shifted up by one across the 32 (lane 0 = 0).
#[inline(always)]
unsafe fn up1_32(v: W) -> W {
    _mm256_alignr_epi8::<15>(v, _mm256_permute2x128_si256::<0x08>(v, v))
}
/// Inclusive prefix maximum (unsigned 8-bit) over the 32 lanes.
#[inline(always)]
unsafe fn pmax32(w: W, kb15: W) -> W {
    let p = _mm256_max_epu8(w, _mm256_bslli_epi128::<1>(w));
    let p = _mm256_max_epu8(p, _mm256_bslli_epi128::<2>(p));
    let p = _mm256_max_epu8(p, _mm256_bslli_epi128::<4>(p));
    let p = _mm256_max_epu8(p, _mm256_bslli_epi128::<8>(p));
    let c = _mm256_shuffle_epi8(p, kb15);
    _mm256_max_epu8(p, _mm256_permute2x128_si256::<0x08>(c, c))
}
/// 8-bit lane 31 to every lane.
#[inline(always)]
unsafe fn last32(v: W, kb15: W) -> W {
    _mm256_permute4x64_epi64::<0xFF>(_mm256_shuffle_epi8(v, kb15))
}

/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:3074-3194
/// The score-only extension of `s_BlastAlignPackedNucl`: rows are the `subject_len` bases of the
/// packed subject (backward from its end when `reverse_sequence`, else forward from byte
/// `subject_byte_offset + 1`), columns the `query_len` query letters after `query_offset` (or
/// backward). Returns `(b_offset, a_offset, best_score, cells)` as the scalar port does, or None
/// when the 8-bit lanes cannot hold the call (the caller then runs `xdrop_align`).
#[inline]
pub(crate) fn align(
    rows: &mut NtSoRows,
    query: &[u8],
    subject_packed: &[u8],
    query_len: usize,
    subject_len: usize,
    query_offset: isize,
    matrix: &[i32; 256],
    gap_open: i32,
    gap_extend: i32,
    x_drop: i32,
    reverse_sequence: bool,
    subject_byte_offset: isize,
    level: u8,
) -> Option<(usize, usize, i32, u64)> {
    // SAFETY: `level` is `level()` (or a test's choice not above it): the CPU has the features of
    // the instance called.
    unsafe {
        match (level, reverse_sequence) {
            (2, true) => align_avx::<true>(
                rows,
                query,
                subject_packed,
                query_len,
                subject_len,
                query_offset,
                matrix,
                gap_open,
                gap_extend,
                x_drop,
                subject_byte_offset,
            ),
            (2, false) => align_avx::<false>(
                rows,
                query,
                subject_packed,
                query_len,
                subject_len,
                query_offset,
                matrix,
                gap_open,
                gap_extend,
                x_drop,
                subject_byte_offset,
            ),
            (1, true) => align_sse::<true>(
                rows,
                query,
                subject_packed,
                query_len,
                subject_len,
                query_offset,
                matrix,
                gap_open,
                gap_extend,
                x_drop,
                subject_byte_offset,
            ),
            (1, false) => align_sse::<false>(
                rows,
                query,
                subject_packed,
                query_len,
                subject_len,
                query_offset,
                matrix,
                gap_open,
                gap_extend,
                x_drop,
                subject_byte_offset,
            ),
            _ => None,
        }
    }
}

#[target_feature(enable = "avx2,bmi1,lzcnt,popcnt")]
unsafe fn align_avx<const REV: bool>(
    rows: &mut NtSoRows,
    query: &[u8],
    subject_packed: &[u8],
    query_len: usize,
    subject_len: usize,
    query_offset: isize,
    matrix: &[i32; 256],
    gap_open: i32,
    gap_extend: i32,
    x_drop: i32,
    subject_byte_offset: isize,
) -> Option<(usize, usize, i32, u64)> {
    body::<REV, true>(
        rows,
        query,
        subject_packed,
        subject_len,
        query_len,
        query_offset,
        matrix,
        gap_open,
        gap_extend,
        x_drop,
        subject_byte_offset,
    )
}

#[target_feature(enable = "ssse3,sse4.1")]
unsafe fn align_sse<const REV: bool>(
    rows: &mut NtSoRows,
    query: &[u8],
    subject_packed: &[u8],
    query_len: usize,
    subject_len: usize,
    query_offset: isize,
    matrix: &[i32; 256],
    gap_open: i32,
    gap_extend: i32,
    x_drop: i32,
    subject_byte_offset: isize,
) -> Option<(usize, usize, i32, u64)> {
    body::<REV, false>(
        rows,
        query,
        subject_packed,
        subject_len,
        query_len,
        query_offset,
        matrix,
        gap_open,
        gap_extend,
        x_drop,
        subject_byte_offset,
    )
}

/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:3125-3134
/// The subject base of row `a` (1-based), with the scalar port's index arithmetic; a byte outside
/// the packed subject reads 0, as there.
#[inline(always)]
fn row_base<const REV: bool>(data: &[u8], len1: usize, sbo: isize, a: usize) -> usize {
    let (byte, shift) = if REV {
        (data.get((len1 - a) / 4).copied().unwrap_or(0), (a - 1) % 4)
    } else {
        let i = sbo + 1 + ((a - 1) / 4) as isize;
        let byte = if i >= 0 {
            data.get(i as usize).copied().unwrap_or(0)
        } else {
            0
        };
        (byte, 3 - (a - 1) % 4)
    };
    ((byte >> (2 * shift)) & 3) as usize
}

/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:3136-3150
/// The query letters of lanes `col .. col + 16` (lane `b` holds the letter of column `b`, which
/// the diagonal into column `b` scores: `query[query_offset + b]` forward, `query[query_offset +
/// query_len - b]` backward), loaded in place; near the ends of `query` one at a time, 0 outside it.
#[inline(always)]
unsafe fn letters<const REV: bool>(query: &[u8], q0: isize, col: usize, rev: X) -> X {
    let n = query.len() as isize;
    if REV {
        // lane j: query[q0 - col - j], q0 = query_offset + query_len
        let lo = q0 - col as isize - 15;
        if lo >= 0 && lo + 16 <= n {
            return _mm_shuffle_epi8(ldx(query.as_ptr().offset(lo)), rev);
        }
    } else {
        // lane j: query[q0 + col + j], q0 = query_offset
        let lo = q0 + col as isize;
        if lo >= 0 && lo + 16 <= n {
            return ldx(query.as_ptr().offset(lo));
        }
    }
    letters_edge::<REV>(query, q0, col)
}

#[cold]
#[inline(never)]
unsafe fn letters_edge<const REV: bool>(query: &[u8], q0: isize, col: usize) -> X {
    let mut buf = [0u8; 16];
    for (j, slot) in buf.iter_mut().enumerate() {
        let i = if REV {
            q0 - (col + j) as isize
        } else {
            q0 + (col + j) as isize
        };
        if i >= 0 {
            *slot = query.get(i as usize).copied().unwrap_or(0);
        }
    }
    _mm_loadu_si128(buf.as_ptr() as *const X)
}

#[inline(always)]
unsafe fn body<const REV: bool, const W32: bool>(
    rows: &mut NtSoRows,
    query: &[u8],
    subject_packed: &[u8],
    // the rows (subject bases) and the columns (query letters), NCBI's `M` and `N`
    len1: usize,
    len2: usize,
    query_offset: isize,
    matrix: &[i32; 256],
    gap_open: i32,
    gap_extend: i32,
    x_drop: i32,
    subject_byte_offset: isize,
) -> Option<(usize, usize, i32, u64)> {
    if len1 == 0 || len2 == 0 {
        return Some((0, 0, 0, 0));
    }
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:3063-3074
    let goe = gap_open.checked_add(gap_extend)?;
    if gap_extend < 1 || gap_open < 0 || gap_extend > 8 {
        return None;
    }
    let x = x_drop.max(goe);
    if x as i64 + goe as i64 + 1 > 127 {
        return None;
    }
    // The four row tables: matrix rows 0..3 (the subject bases) over the 16 query letters, each
    // score clamped to [-128, 127] by the saturating packs (the 8-bit plane of `build_row_table`).
    let m = matrix.as_ptr() as *const X;
    let mut tabs = [_mm_setzero_si128(); 4];
    for (c, t) in tabs.iter_mut().enumerate() {
        let p = m.add(4 * c);
        *t = _mm_packs_epi16(
            _mm_packs_epi32(ldx(p), ldx(p.add(1))),
            _mm_packs_epi32(ldx(p.add(2)), ldx(p.add(3))),
        );
    }
    let mx = _mm_max_epi8(
        _mm_max_epi8(tabs[0], tabs[1]),
        _mm_max_epi8(tabs[2], tabs[3]),
    );
    let mx = _mm_max_epi8(mx, _mm_srli_si128::<8>(mx));
    let mx = _mm_max_epi8(mx, _mm_srli_si128::<4>(mx));
    let mx = _mm_max_epi8(mx, _mm_srli_si128::<2>(mx));
    let mx = _mm_max_epi8(mx, _mm_srli_si128::<1>(mx));
    let max_m = (_mm_cvtsi128_si32(mx) as i8 as i32).max(0);
    let bias = x + goe + max_m + 1;
    let limit_rebase = 127 - bias - max_m;
    if limit_rebase < 0 {
        return None;
    }
    let num_extra = (x / gap_extend + 3) as usize;

    if !rows.fits(num_extra.min(len2 + 2) + 16) {
        rows.grow(num_extra.min(len2 + 2) + 16);
    }
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:3095-3105 (row 0)
    let mut b_size = 1usize;
    {
        let h = rows.h0.as_mut_ptr().add(PAD);
        let e = rows.e.as_mut_ptr().add(PAD);
        *h = bias as u8;
        *e = (bias - goe) as u8;
        let mut score = -goe;
        for i in 1..=len2 {
            if score < -x {
                break;
            }
            *h.add(i) = (bias + score) as u8;
            *e.add(i) = (bias + score - goe) as u8;
            score -= gap_extend;
            b_size = i + 1;
        }
        // the diagonal out of the last column of row 0 is not used (the row-gap extension of the
        // next row writes its own values there)
        *h.add(b_size - 1) = 0;
    }
    let mut dirty = b_size;

    let sat = |v: i32| v.min(255) as u8 as i8;
    let mut ramp = [0u8; 16];
    for (i, r) in ramp.iter_mut().enumerate() {
        *r = (i as i32 * gap_extend) as u8;
    }
    let goev = _mm_set1_epi8(sat(goe));
    let ge1 = _mm_set1_epi8(sat(gap_extend));
    let ge16 = _mm_set1_epi8(sat(16 * gap_extend));
    let rampv = ldx(ramp.as_ptr());
    let xv = _mm_set1_epi8(sat(x));
    let k15 = _mm_set1_epi8(15);
    let zero = _mm_setzero_si128();
    let lane0 = _mm_setr_epi8(-1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0);
    let rev = _mm_setr_epi8(15, 14, 13, 12, 11, 10, 9, 8, 7, 6, 5, 4, 3, 2, 1, 0);
    // The AVX instance runs 32-lane blocks while more than 16 lanes of the band are left, then the
    // 16-lane blocks (the block starts of `align8` in `x_xdrop_avx2.rs`, whose header shows that
    // the block starts do not change a value). The prefix-maximum row gap over 32 lanes needs
    // `v + 31 * gap_extend` to fit a byte, so a call with `gap_extend > 4` runs 16-lane blocks only
    // (as `align8` hands such a call to the 128-bit kernel).
    let wide = W32 && gap_extend <= 4;
    let (goew, ge1w, ge32w, rampw, xvw, kb15w, lane0w) = if wide {
        let mut ramp32 = [0u8; 32];
        for (i, r) in ramp32.iter_mut().enumerate() {
            *r = (i as i32 * gap_extend) as u8;
        }
        (
            _mm256_set1_epi8(sat(goe)),
            _mm256_set1_epi8(sat(gap_extend)),
            _mm256_set1_epi8(sat(32 * gap_extend)),
            ld32(ramp32.as_ptr()),
            _mm256_set1_epi8(sat(x)),
            _mm256_set1_epi8(15),
            _mm256_zextsi128_si256(lane0),
        )
    } else {
        // never read (`wide` false); no AVX instruction in the SSE4.1 instance
        let z: W = core::mem::zeroed();
        (z, z, z, z, z, z, z)
    };
    let q0 = if REV {
        query_offset + len2 as isize
    } else {
        query_offset
    };
    // the largest query letter loaded: a letter above 15 is not a BLASTNA code the tables hold
    let mut letter_max = zero;

    let mut cells: u64 = 0;
    let mut base: i32 = 0;
    let mut best_rel: i32 = 0;
    let mut a_off = 0usize;
    let mut b_off = 0usize;
    let mut first = 0usize;
    let mut wend = [b_size, 0usize];
    let mut cur = 0usize;
    // the column of lane 0 (the rows move down when the band moves right: `NtSoRows::room`)
    let mut sh = 0usize;
    let mut len2 = len2;
    let mut bestv = _mm_set1_epi8(bias as u8 as i8);
    let mut thrv = _mm_subs_epu8(bestv, xv);

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:3120-3185
    for a in 1..=len1 {
        if !rows.fits(b_size + num_extra + 64) {
            let d = rows.room(first, b_size + num_extra + 64, dirty);
            first -= d;
            b_size -= d;
            len2 -= d;
            dirty -= d;
            wend[0] = wend[0].saturating_sub(d);
            wend[1] = wend[1].saturating_sub(d);
            sh += d;
        }
        let limit = len2 + 1;
        let bend = b_size;
        let t = tabs[row_base::<REV>(subject_packed, len1, subject_byte_offset, a)];
        cells += (b_size - first) as u64;
        let (hr, hw) = if cur == 0 {
            (rows.h0.as_mut_ptr().add(PAD), rows.h1.as_mut_ptr().add(PAD))
        } else {
            (rows.h1.as_mut_ptr().add(PAD), rows.h0.as_mut_ptr().add(PAD))
        };
        let e = rows.e.as_mut_ptr().add(PAD);

        if best_rel > limit_rebase {
            let dv = _mm_set1_epi8(best_rel as u8 as i8);
            let mut b = first;
            while b < b_size {
                stx(hr.add(b), _mm_subs_epu8(ldx(hr.add(b)), dv));
                stx(e.add(b), _mm_subs_epu8(ldx(e.add(b)), dv));
                b += 16;
            }
            dirty = dirty.max(b);
            base += best_rel;
            best_rel = 0;
            bestv = _mm_set1_epi8(bias as u8 as i8);
            thrv = _mm_subs_epu8(bestv, xv);
        }
        let mut carry = zero;
        let mut rec_b = 0usize;
        let mut slow = false;
        let mut lo_surv = usize::MAX;
        let mut hi_surv = 0usize;
        let mut hpm = lane0;
        let mut b0 = first;
        if wide && b0 + 16 < bend {
            // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:3146-3172
            // 32-lane blocks: `block8` of `x_xdrop_avx2.rs` without the script, with the stop
            // rule of its `LM` instances (the one block that crosses `limit` is masked and is the
            // row's last; `bend <= limit`)
            let tw = _mm256_broadcastsi128_si256(t);
            let mut carryw = _mm256_setzero_si256();
            let mut bestw = _mm256_broadcastsi128_si256(bestv);
            let mut thrw = _mm256_broadcastsi128_si256(thrv);
            let mut hpmw = lane0w;
            let stop = bend.min(limit.saturating_sub(15));
            while b0 + 16 < bend {
                let mask = b0 + 16 >= stop;
                let lo = letters::<REV>(query, q0, b0 + sh, rev);
                let hi = letters::<REV>(query, q0, b0 + 16 + sh, rev);
                letter_max = _mm_max_epu8(letter_max, _mm_max_epu8(lo, hi));
                let s = _mm256_shuffle_epi8(
                    tw,
                    _mm256_inserti128_si256::<1>(_mm256_castsi128_si256(lo), hi),
                );
                let hp = _mm256_andnot_si256(hpmw, ld32(hr.add(b0).sub(1)));
                let ep = ld32(e.add(b0));
                let d = _mm256_adds_epi8(hp, s);
                let h0 = _mm256_max_epi8(d, ep);
                let v = _mm256_subs_epu8(h0, goew);
                let fi = _mm256_subs_epu8(pmax32(_mm256_adds_epu8(up1_32(v), rampw), kb15w), rampw);
                let f = _mm256_max_epu8(fi, _mm256_subs_epu8(carryw, rampw));
                let mut hh = _mm256_max_epi8(h0, f);
                if mask {
                    hh = _mm256_and_si256(hh, ld32(LANE_MASK32.as_ptr().add(32 - (limit - b0))));
                }
                let hg = _mm256_subs_epu8(hh, goew);
                let out = last32(_mm256_max_epu8(_mm256_subs_epu8(fi, ge1w), v), kb15w);
                carryw = _mm256_max_epu8(_mm256_subs_epu8(carryw, ge32w), out);
                let es = _mm256_subs_epu8(ep, ge1w);
                let en = _mm256_max_epi8(hg, es);
                let gt = _mm256_cmpgt_epi8(hh, bestw);
                let thr;
                if _mm256_movemask_epi8(gt) != 0 {
                    let pfx = _mm256_max_epu8(pmax32(up1_32(hh), kb15w), bestw);
                    thr = _mm256_subs_epu8(pfx, xvw);
                    let rm = _mm256_movemask_epi8(_mm256_cmpgt_epi8(hh, pfx)) as u32;
                    rec_b = b0 + (31 - rm.leading_zeros()) as usize;
                    bestw = last32(_mm256_max_epu8(pfx, hh), kb15w);
                    thrw = _mm256_subs_epu8(bestw, xvw);
                    slow = true;
                } else {
                    thr = thrw;
                }
                let drop = _mm256_cmpgt_epi8(thr, hh);
                st32(hw.add(b0), _mm256_andnot_si256(drop, hh));
                st32(e.add(b0), _mm256_andnot_si256(drop, en));
                let live = !(_mm256_movemask_epi8(drop) as u32);
                if live != 0 {
                    if lo_surv == usize::MAX {
                        lo_surv = b0 + live.trailing_zeros() as usize;
                    }
                    hi_surv = b0 + (31 - live.leading_zeros() as usize);
                }
                hpmw = _mm256_setzero_si256();
                b0 += 32;
                if mask {
                    break;
                }
            }
            carry = _mm256_castsi256_si128(carryw);
            bestv = _mm256_castsi256_si128(bestw);
            thrv = _mm256_castsi256_si128(thrw);
            hpm = zero;
        }
        loop {
            if b0 >= bend {
                if b0 >= limit {
                    break;
                }
                if (_mm_cvtsi128_si32(carry) & 0xFF) < (_mm_cvtsi128_si32(thrv) & 0xFF) {
                    break;
                }
            }
            let idx = letters::<REV>(query, q0, b0 + sh, rev);
            letter_max = _mm_max_epu8(letter_max, idx);
            let s = _mm_shuffle_epi8(t, idx);
            // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:3146-3172
            // one block of 16 cells: `block8x` of `x_xdrop_avx2.rs` without the script
            let hp = _mm_andnot_si128(hpm, ldx(hr.add(b0).sub(1)));
            let ep = ldx(e.add(b0));
            let d = _mm_adds_epi8(hp, s);
            let h0 = _mm_max_epi8(d, ep);
            let v = _mm_subs_epu8(h0, goev);
            let fi = _mm_subs_epu8(pmax8x(_mm_adds_epu8(_mm_bslli_si128::<1>(v), rampv)), rampv);
            let f = _mm_max_epu8(fi, _mm_subs_epu8(carry, rampv));
            let mut hh = _mm_max_epi8(h0, f);
            let crosses = b0 + 16 > limit;
            if crosses {
                hh = _mm_and_si128(hh, ldx(LANE_MASK.as_ptr().add(16 - (limit - b0))));
            }
            let hg = _mm_subs_epu8(hh, goev);
            let out = _mm_shuffle_epi8(_mm_max_epu8(_mm_subs_epu8(fi, ge1), v), k15);
            carry = _mm_max_epu8(_mm_subs_epu8(carry, ge16), out);
            let es = _mm_subs_epu8(ep, ge1);
            let en = _mm_max_epi8(hg, es);
            let gt = _mm_cmpgt_epi8(hh, bestv);
            let thr;
            if _mm_movemask_epi8(gt) != 0 {
                let pfx = _mm_max_epu8(pmax8x(_mm_bslli_si128::<1>(hh)), bestv);
                thr = _mm_subs_epu8(pfx, xv);
                let rm = _mm_movemask_epi8(_mm_cmpgt_epi8(hh, pfx)) as u32;
                rec_b = b0 + (31 - rm.leading_zeros()) as usize;
                bestv = _mm_shuffle_epi8(_mm_max_epu8(pfx, hh), k15);
                thrv = _mm_subs_epu8(bestv, xv);
                slow = true;
            } else {
                thr = thrv;
            }
            let drop = _mm_cmpgt_epi8(thr, hh);
            stx(hw.add(b0), _mm_andnot_si128(drop, hh));
            stx(e.add(b0), _mm_andnot_si128(drop, en));
            let live = !(_mm_movemask_epi8(drop) as u32) & 0xFFFF;
            if live != 0 {
                if lo_surv == usize::MAX {
                    lo_surv = b0 + live.trailing_zeros() as usize;
                }
                hi_surv = b0 + (31 - live.leading_zeros() as usize);
            }
            hpm = zero;
            b0 += 16;
            if crosses {
                break;
            }
        }
        let proc_end = b0;
        dirty = dirty.max(proc_end);
        let wi = 1 - cur;
        let mut b = proc_end;
        while b < wend[wi] {
            stx(hw.add(b), zero);
            b += 16;
        }
        wend[wi] = proc_end;
        cur = wi;
        if slow {
            b_off = rec_b + sh;
            a_off = a;
            best_rel = (_mm_cvtsi128_si32(bestv) & 0xFF) - bias;
        }
        if lo_surv == usize::MAX {
            break;
        }
        first = lo_surv;
        b_size = hi_surv + 1;
        if b_size <= len2 {
            b_size += 1;
        }
    }
    rows.clear(dirty);
    if _mm_movemask_epi8(_mm_cmpeq_epi8(_mm_max_epu8(letter_max, k15), k15)) != 0xFFFF {
        // a letter above 15 (unsigned): the shuffle does not read it as the matrix does
        return None;
    }
    Some((b_off, a_off, base + best_rel, cells))
}

#[cfg(test)]
impl NtSoRows {
    /// Test only: whether every lane is 0 (the state between calls).
    pub(crate) fn x_all_zero(&self) -> bool {
        [&self.h0, &self.h1, &self.e]
            .iter()
            .all(|v| v.iter().all(|&b| b == 0))
    }

    /// Test only: the lanes of each row.
    pub(crate) fn x_lanes(&self) -> usize {
        self.e.len()
    }
}
