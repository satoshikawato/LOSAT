//! No NCBI counterpart (a vector form of one NCBI loop): the score-only X-drop extension of
//! `s_BlastAlignPackedNucl` on 8-bit lanes, for the preliminary gapped stage of blastn (every task
//! that runs the dynamic-programming extension: blastn, blastn-short, rmblastn, dc-megablast, and
//! megablast with `-no_greedy`).
//! x86_64 only (SSSE3 and SSE4.1: 16-lane blocks; AVX2: a band wider than 16 cells runs 32-lane
//! blocks first).
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:3033-3245
//!
//! What it computes. The same recurrence and value representation as the blocks of the 8-bit
//! kernels (`x_xdrop_avx2.rs` `block8`/`block8x`, `x_xdrop_w128.rs` `block8`), so the argument
//! at the head of `xdrop_simd.rs` holds as it stands: with `thr = best_score - x_dropoff` at the
//! moment a cell is evaluated, a surviving cell's score is decided by candidates `>= thr`, and what
//! the lanes compute differently from the C loop is below `thr` in both. Stored value =
//! `score - base + bias`, 0 = minus infinity, `bias = X + goe + max_m + 1`; a row whose best passes
//! `127 - max_m` is followed by a rebase. Blocks start at the first cell of the band; past the band
//! a row stops at the first block start where the row gap entering the block is below the
//! threshold, or at the end of the query. The lanes at and past the end of the query are masked in
//! the block that crosses it. The row gap is the prefix maximum `max_j (v[j] + j*g) - i*g`, where
//! `v[0]` is the row gap entering the block and `v[j]` the opening from lane `j - 1`; exact when
//! `v + 15g` (`31g` in a 32-lane block) fits a byte (`v <= 127`, so `g <= 8`, `g <= 4`). The result
//! (offsets, score) is the scalar port's (`blast_align_packed_nucl_scalar`; test
//! `ntso_kernel_gives_the_scalar_ports_results` in `algorithm/blastn/alignment/gapped_tests.rs`).
//!
//! What is left out. H and E are one row each, updated in place as NCBI's `score_array` is, and a
//! dropped cell is stored as 0 in both, so every lane outside the band is 0 at every row: nothing
//! is cleared before a call, after it, or past the band. The query letters are loaded in place
//! (reversed for the left extension); within a band's reach of an end of the query they come from
//! a padded copy. A query letter is a BLASTNA code below 16 (`core/blast_encoding.rs` proves its
//! table), so the 16-byte row tables hold every letter. A call the lanes cannot hold returns None
//! and the existing cascade (`xdrop_align`, then the scalar port) runs it, as the 8-bit kernels
//! hand a call to the 16-bit ones.

#![allow(clippy::too_many_arguments)]

#[cfg(target_arch = "aarch64")]
use super::x_sse_on_neon::*;
#[cfg(target_arch = "x86_64")]
use core::arch::x86_64::*;

type X = __m128i;
type W = __m256i;

/// Lanes below lane 0 of the rows (the first block reads lane -1).
const PAD: usize = 32;
/// Lanes past the room a row may use (as `XdropScratch::fits`).
const MARGIN: usize = 2 * PAD + 64;

/// `LANE_MASK[32 - n..]` has the first `n` bytes set.
static LANE_MASK: [u8; 64] = {
    let mut m = [0u8; 64];
    let mut i = 0;
    while i < 32 {
        m[i] = 255;
        i += 1;
    }
    m
};

/// `RAMP[g][j]` = `j * g` for the 32 lanes and each gap extension cost `g` the lanes hold.
static RAMP: [[u8; 32]; 9] = {
    let mut m = [[0u8; 32]; 9];
    let mut g = 0;
    while g < 9 {
        let mut j = 0;
        while j < 32 {
            m[g][j] = (g * j) as u8;
            j += 1;
        }
        g += 1;
    }
    m
};

fn probe_f() -> u8 {
    std::env::var("LOSAT_PROBE_F").map_or(0, |v| v.parse().unwrap())
}
/// `PROBE`: F & 1 = the row gap with the short carry chain, F & 2 = block starts on multiples of
/// 32 lanes, F & 4 = `shrn` masks and `umaxp` tests (aarch64).
/// No NCBI counterpart: whether this kernel runs (`LOSAT_X_DPNTSO`, strict set, on unless `=0`,
/// and a CPU with SSSE3 and SSE4.1), read once. 2: the AVX encoding; 1: SSE4.1; 0: off. The timing
/// aids of the shared kernels hold here too: `LOSAT_X_DPNO8` (no 8-bit kernel) turns it off and
/// `LOSAT_X_DPNOAVX` keeps it on SSE4.1.
pub(crate) fn level() -> u8 {
    use std::sync::OnceLock;
    static LEVEL: OnceLock<u8> = OnceLock::new();
    *LEVEL.get_or_init(|| {
        if !crate::utils::xswitch::on("LOSAT_X_DPNTSO")
            || std::env::var_os("LOSAT_X_DPNO8").is_some()
        {
            return 0;
        }
        #[cfg(target_arch = "aarch64")]
        return 2 + probe_f();
        #[cfg(target_arch = "x86_64")]
        if !(is_x86_feature_detected!("ssse3") && is_x86_feature_detected!("sse4.1")) {
            return 0;
        }
        // every feature `align_avx` enables
        #[cfg(target_arch = "x86_64")]
        if std::env::var_os("LOSAT_X_DPNOAVX").is_none()
            && is_x86_feature_detected!("avx2")
            && is_x86_feature_detected!("bmi1")
            && is_x86_feature_detected!("lzcnt")
            && is_x86_feature_detected!("popcnt")
        {
            2 + probe_f()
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
/// the kernel was asked for a call: the calls it ran and the calls it handed to `xdrop_align` after
/// `holds` (which counts nothing: a search it refuses pays its test alone).
// No NCBI counterpart: prints two counters; it changes no value NCBI computes.
pub fn print_summary() {
    use std::sync::atomic::Ordering::Relaxed;
    let (calls, declined) = (X_CALLS.load(Relaxed), X_DECLINED.load(Relaxed));
    if crate::utils::xstats::on() && calls + declined > 0 {
        crate::report::ostream::diag_line!("[X_STATS] DPNTSO calls={calls} declined={declined}");
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:3087-3093
// `best` and `best_gap` of NCBI's `score_array`, as bytes, one row of each updated in place as
// NCBI's is. Kept in the extension's scratch and reused, as NCBI keeps `dp_mem`. Every lane
// outside the band is 0, so every lane is 0 between calls.
pub(crate) struct NtSoRows {
    h: Vec<u8>,
    e: Vec<u8>,
    /// query letters copied where the band is near an end of the query (`window`)
    q: Vec<u8>,
}

impl NtSoRows {
    pub(crate) const fn new() -> Self {
        Self {
            h: Vec::new(),
            e: Vec::new(),
            q: Vec::new(),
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
        self.h.resize(n, 0);
        self.e.resize(n, 0);
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:3206-3214
    // `XdropScratch::x_room` on these rows: where NCBI grows `score_array`, the band
    // `first .. b_size` moves down to lane 0 when it starts in the upper half of the rows, else
    // the rows grow. Returns the lanes moved.
    #[cold]
    #[inline(never)]
    fn room(&mut self, first: usize, b_size: usize, lanes: usize) -> usize {
        let d = if 2 * first >= self.e.len() {
            first & !31
        } else {
            0
        };
        if d > 0 {
            for v in [&mut self.h, &mut self.e] {
                v.copy_within(PAD + first..PAD + b_size, PAD + first - d);
                v[PAD + first.max(b_size - d)..PAD + b_size].fill(0);
                v[PAD..PAD + first - d].fill(0);
            }
        }
        if !self.fits(lanes - d) {
            self.grow(lanes - d);
        }
        d
    }

    /// No NCBI counterpart (debug assertion): whether a block of `n` lanes from lane `b0` loads its
    /// letters inside `query` or the padded copy, and its cells and the next block's diagonal
    /// inside the rows. A letter read outside would change no result (its lane is masked or
    /// dropped), so no comparison of results can see one.
    fn x_inside<const REV: bool>(&self, query: &[u8], qp: *const u8, b0: usize, n: usize) -> bool {
        let from = if REV {
            (qp as usize).wrapping_sub(b0 + n - 1)
        } else {
            (qp as usize).wrapping_add(b0)
        };
        let letters = [query, &self.q[..]].iter().any(|buffer| {
            let start = buffer.as_ptr() as usize;
            start <= from && from + n <= start + buffer.len()
        });
        letters && PAD + b0 + 2 * n - 1 <= self.h.len() && PAD + b0 + n <= self.e.len()
    }

    /// The `n` letters of `query` from index `from` on, 0 outside `query`, copied to `self.q`.
    #[inline(never)]
    fn window(&mut self, query: &[u8], from: isize, n: usize) -> *const u8 {
        if self.q.len() < n {
            self.q.resize(n.max(512), 0);
        }
        let out = &mut self.q[..n];
        let lo = from.clamp(0, query.len() as isize);
        let hi = (from + n as isize).clamp(lo, query.len() as isize);
        let (k0, k1) = (
            (lo - from).min(n as isize) as usize,
            (hi - from).max(0) as usize,
        );
        if k0 < k1 {
            out[..k0].fill(0);
            out[k0..k1].copy_from_slice(&query[lo as usize..hi as usize]);
            out[k1..].fill(0);
        } else {
            out.fill(0);
        }
        self.q.as_ptr()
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
/// Lanes of `v` shifted up by one across the 32, lane 0 = lane 31 of `c`.
#[inline(always)]
unsafe fn up1_32(v: W, c: W) -> W {
    _mm256_alignr_epi8::<15>(v, _mm256_permute2x128_si256::<0x21>(c, v))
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
/// No NCBI counterpart: whether the 8-bit lanes hold these gap costs, this X-drop and `reward`, the
/// largest score of a BLASTNA matrix (its first cell): the value-range test of the shared 8-bit
/// kernels (`fits_8bit` of `xdrop_simd.rs`: `max(x_drop, goe) + goe + 2 * reward <= 126`, `goe` =
/// `gap_open + gap_extend`; its row-gap test holds for every `gap_extend` up to 8) and the bound of
/// the prefix maximum (head of this file). The caller asks it first, so a call the lanes cannot
/// hold pays these few instructions. `gap_open` and `reward` at most 62 and 63 follow from the test
/// and keep the sums inside `i32`.
#[inline(always)]
pub(crate) fn holds(gap_open: i32, gap_extend: i32, x_drop: i32, reward: i32) -> bool {
    if !(1..=8).contains(&gap_extend)
        || !(0..=62).contains(&gap_open)
        || !(0..=63).contains(&reward)
    {
        return false;
    }
    let room = 63 - (gap_open + gap_extend) - reward;
    // `x_drop + goe + 2 * reward <= 126`
    room >= 0 && x_drop <= room + 63 - reward
}

/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:3074-3245
/// The score-only extension of `s_BlastAlignPackedNucl`: rows are the `subject_len` bases of the
/// packed subject (backward from its end when `reverse_sequence`, else forward from byte
/// `subject_byte_offset + 1`), columns the `query_len` query letters after `query_offset` (or
/// backward). Returns `(b_offset, a_offset, best_score, cells)` as the scalar port does (`cells` is
/// counted in tests and with the `xstats` feature only, else 0; the callers do not use it), or None
/// when the 8-bit lanes cannot hold the call (the caller then runs `xdrop_align`).
#[inline(always)]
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
    // (one test with the caller's own `holds`, as this function is inlined into it)
    if !holds(gap_open, gap_extend, x_drop, matrix[0]) {
        return None;
    }
    // SAFETY: `level` is `level()` (or a test's choice not above it): the CPU has the features of
    // the instance called.
    unsafe {
        macro_rules! go {
            ($r:literal, $f:literal) => {
                align_avx::<$r, $f>(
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
                )
            };
        }
        match (level, reverse_sequence) {
            (2, true) => go!(true, 0),
            (2, false) => go!(false, 0),
            (3, true) => go!(true, 1),
            (3, false) => go!(false, 1),
            (4, true) => go!(true, 2),
            (4, false) => go!(false, 2),
            (5, true) => go!(true, 3),
            (5, false) => go!(false, 3),
            (6, true) => go!(true, 4),
            (6, false) => go!(false, 4),
            (9, true) => go!(true, 7),
            (9, false) => go!(false, 7),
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

#[cfg_attr(
    target_arch = "x86_64",
    target_feature(enable = "avx2,bmi1,lzcnt,popcnt")
)]
unsafe fn align_avx<const REV: bool, const F: u8>(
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
    body::<REV, true, F>(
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

#[cfg_attr(target_arch = "x86_64", target_feature(enable = "ssse3,sse4.1"))]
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
    body::<REV, false, 0>(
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

/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:3136-3150
/// Where the query letters of the band are read: the address of the letter of lane 0 (lane `b` is
/// `b` letters after it forward, before it backward: column `b` is `query[query_offset + b]`
/// forward, `query[query_offset + query_len - b]` backward) and the largest `b_size` for which
/// every block of a row reads inside the buffer. In place in `query`; near its ends the next
/// letters are copied to a buffer padded with 0 (those letters are never of a cell of the band).
#[inline(always)]
fn letters<const REV: bool>(
    rows: &mut NtSoRows,
    query: &[u8],
    // the index in `query` of the letter of lane 0
    q0: isize,
    first: usize,
    b_size: usize,
    limit: usize,
    // the lanes past `b_size` a row can load
    reach: usize,
) -> (*const u8, isize) {
    let n = query.len() as isize;
    let (inside, lim) = if REV {
        (q0 - (first as isize) < n, q0 - reach as isize)
    } else {
        (q0 + first as isize >= 0, n - q0 - reach as isize)
    };
    if inside && b_size as isize <= lim {
        return (query.as_ptr().wrapping_offset(q0), lim);
    }
    let all = limit + 32 - first;
    let part = b_size - first + reach + 128;
    let (len, lim) = if all <= part {
        (all, isize::MAX)
    } else {
        (part, (first + part - reach) as isize)
    };
    if REV {
        let p = rows.window(query, q0 - (first + len - 1) as isize, len);
        (p.wrapping_add(first + len - 1), lim)
    } else {
        let p = rows.window(query, q0 + first as isize, len);
        (p.wrapping_sub(first), lim)
    }
}

#[inline(always)]
fn start<const F: u8>(first: usize) -> usize {
    if F & 2 != 0 {
        first & !31
    } else {
        first
    }
}
#[cfg(target_arch = "aarch64")]
#[inline(always)]
unsafe fn none32<const F: u8>(v: W) -> bool {
    if F & 4 != 0 {
        none_set32(v)
    } else {
        _mm256_testz_si256(v, v) != 0
    }
}
#[cfg(target_arch = "x86_64")]
#[inline(always)]
unsafe fn none32<const F: u8>(v: W) -> bool {
    _mm256_testz_si256(v, v) != 0
}
#[inline(always)]
unsafe fn none16<const F: u8>(v: X) -> bool {
    #[cfg(target_arch = "aarch64")]
    if F & 4 != 0 {
        return none_set16(v);
    }
    _mm_testz_si128(v, v) != 0
}
/// (any lane, first lane, last lane + 1) of a lane mask
#[inline(always)]
unsafe fn ends32<const F: u8>(v: W, hint: u32) -> (bool, usize, usize) {
    #[cfg(target_arch = "aarch64")]
    if F & 4 != 0 {
        let m = nibbles32(v);
        return (
            m != 0,
            (m.trailing_zeros() >> 2) as usize,
            (32 - (m.leading_zeros() >> 2)) as usize,
        );
    }
    let _ = hint;
    let m = _mm256_movemask_epi8(v) as u32;
    (
        m != 0,
        m.trailing_zeros() as usize,
        (32 - m.leading_zeros()) as usize,
    )
}
#[inline(always)]
unsafe fn ends16<const F: u8>(v: X) -> (bool, usize, usize) {
    #[cfg(target_arch = "aarch64")]
    if F & 4 != 0 {
        let m = nibbles16(v);
        return (
            m != 0,
            (m.trailing_zeros() >> 2) as usize,
            (16 - (m.leading_zeros() >> 2)) as usize,
        );
    }
    let m = _mm_movemask_epi8(v) as u32;
    (
        m != 0,
        m.trailing_zeros() as usize,
        (32 - m.leading_zeros()) as usize,
    )
}
#[inline(always)]
unsafe fn body<const REV: bool, const W32: bool, const F: u8>(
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
    // (`align` has tested that `x + goe + 2 * matrix[0] + 1` fits 7 bits and `gap_extend` is 1 to 8)
    let goe = gap_open + gap_extend;
    let x = x_drop.max(goe);
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:3125-3134
    // The packed bytes of the rows: backward from the last (the extension starts on a byte
    // boundary, blast_gapalign.c:2975-2984), forward from byte `subject_byte_offset + 1`.
    let byte0 = if REV {
        if !len1.is_multiple_of(4) || len1 / 4 > subject_packed.len() {
            return None;
        }
        len1 / 4 - 1
    } else {
        let b = usize::try_from(subject_byte_offset + 1).ok()?;
        if b + (len1 - 1) / 4 >= subject_packed.len() {
            return None;
        }
        b
    };
    let mut bytes = subject_packed.as_ptr().add(byte0);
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
    // the largest stored best score a row may start with
    let best_max = 127 - max_m;
    // (`holds` has refused the call already where the matrix's first cell is its largest, as in every
    // BLASTNA matrix whose penalty is not above its reward)
    if best_max < bias {
        return None;
    }
    let num_extra = (x / gap_extend + 3) as usize;
    // a row's blocks start at most `num_extra` lanes past `b_size`; one block and the diagonal
    // input of the next are loaded there
    let reach = num_extra + 96;

    // The constants. 32 lanes in the AVX instance, their low half for the 16-lane blocks.
    // NCBI's `score_gap_row` over 32 lanes needs `v + 31 * gap_extend` to fit a byte, so a call
    // with `gap_extend > 4` runs 16-lane blocks only (as `align8` hands such a call to the 128-bit
    // kernel).
    let wide = W32 && gap_extend <= 4;
    let rampp = RAMP[gap_extend as usize].as_ptr();
    let revx = _mm_setr_epi8(15, 14, 13, 12, 11, 10, 9, 8, 7, 6, 5, 4, 3, 2, 1, 0);
    let zero = _mm_setzero_si128();
    // SAFETY of the zeroed values: plain bits, never read in the SSE4.1 instance (`W32` false),
    // which holds no AVX instruction
    let none: W = core::mem::zeroed();
    let (goew, ge1w, rampw, x1w, kb15w, revw) = if W32 {
        (
            _mm256_set1_epi8(goe as i8),
            _mm256_set1_epi8(gap_extend as i8),
            ld32(rampp),
            _mm256_set1_epi8((x + 1) as i8),
            _mm256_set1_epi8(15),
            _mm256_broadcastsi128_si256(revx),
        )
    } else {
        (none, none, none, none, none, none)
    };
    let (goev, ge1, rampv, x1v) = if W32 {
        (
            _mm256_castsi256_si128(goew),
            _mm256_castsi256_si128(ge1w),
            _mm256_castsi256_si128(rampw),
            _mm256_castsi256_si128(x1w),
        )
    } else {
        (
            _mm_set1_epi8(goe as i8),
            _mm_set1_epi8(gap_extend as i8),
            ldx(rampp),
            _mm_set1_epi8((x + 1) as i8),
        )
    };

    let mut r1 = [0u8; 32];
    if F & 1 != 0 {
        for (i, r) in r1.iter_mut().enumerate() {
            *r = ((i as i32 + 1) * gap_extend) as u8;
        }
    }
    let ramp1w = if W32 { ld32(r1.as_ptr()) } else { none };
    let g32w = if W32 {
        _mm256_set1_epi8((32 * gap_extend) as u8 as i8)
    } else {
        none
    };
    let g16v = _mm_set1_epi8((16 * gap_extend) as u8 as i8);
    let ramp1v = ldx(r1.as_ptr());
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:3095-3105 (row 0)
    // the columns 1 .. b_size with `-goe - (i - 1) * gap_extend >= -x`
    let mut b_size = 1 + (((x - goe) / gap_extend) as usize + 1).min(len2);
    if !rows.fits(b_size + num_extra + 64) {
        rows.grow(b_size + num_extra + 64);
    }
    {
        let h = rows.h.as_mut_ptr().add(PAD);
        let e = rows.e.as_mut_ptr().add(PAD);
        let mut top = _mm_set1_epi8((bias - gap_open) as i8);
        let ge16 = _mm_set1_epi8((16 * gap_extend) as u8 as i8);
        let mut b = 0;
        while b < b_size {
            let keep = ldx(LANE_MASK.as_ptr().add(32 - (b_size - b).min(16)));
            let v = _mm_and_si128(_mm_subs_epu8(top, rampv), keep);
            stx(h.add(b), v);
            stx(e.add(b), _mm_subs_epu8(v, goev));
            top = _mm_subs_epu8(top, ge16);
            b += 16;
        }
        *h = bias as u8;
        *e = (bias - goe) as u8;
        // the diagonal out of the last column of row 0 is not used (the row-gap extension of the
        // next row writes its own values there)
        *h.add(b_size - 1) = 0;
    }

    let mut cells: u64 = 0;
    let mut base: i32 = 0;
    let mut a_off = 0usize;
    // the lane of the best cell (below 0 once the rows moved past it)
    let mut b_off = 0isize;
    let mut first = 0usize;
    // the column of lane 0 (the rows move down when the band moves right: `NtSoRows::room`)
    let mut sh = 0usize;
    let mut limit = len2 + 1;
    let q0 = if REV {
        query_offset + len2 as isize
    } else {
        query_offset
    };
    let (mut qp, lim) = letters::<REV>(rows, query, q0, start::<F>(first), b_size, limit, reach);
    let mut lim = lim.min((rows.e.len() - MARGIN - 64 - num_extra) as isize);
    let mut h = rows.h.as_mut_ptr().add(PAD);
    let mut e = rows.e.as_mut_ptr().add(PAD);
    // the best score as stored, in every lane, and the stored score a cell must exceed to stay
    // (`best - x - 1`, never below 0)
    let mut best = bias;
    let (mut bestw, mut thrw) = if W32 {
        let b = _mm256_set1_epi8(bias as i8);
        (b, _mm256_subs_epu8(b, x1w))
    } else {
        (none, none)
    };
    let (mut bestv, mut thrv) = if W32 {
        (_mm256_castsi256_si128(bestw), _mm256_castsi256_si128(thrw))
    } else {
        let b = _mm_set1_epi8(bias as i8);
        (b, _mm_subs_epu8(b, x1v))
    };
    macro_rules! set_best {
        ($v:expr) => {{
            best = $v;
            if W32 {
                bestw = _mm256_set1_epi8(best as i8);
                thrw = _mm256_subs_epu8(bestw, x1w);
                bestv = _mm256_castsi256_si128(bestw);
                thrv = _mm256_castsi256_si128(thrw);
            } else {
                bestv = _mm_set1_epi8(best as i8);
                thrv = _mm_subs_epu8(bestv, x1v);
            }
        }};
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:3120-3242
    let mut a = 0usize;
    let mut bits = 0u32;
    loop {
        if b_size as isize > lim {
            if !rows.fits(b_size + num_extra + 64) {
                let d = rows.room(first, b_size, b_size + num_extra + 64);
                first -= d;
                b_size -= d;
                limit -= d;
                b_off -= d as isize;
                sh += d;
            }
            let q = if REV {
                q0 - sh as isize
            } else {
                q0 + sh as isize
            };
            let (p, l) = letters::<REV>(rows, query, q, start::<F>(first), b_size, limit, reach);
            qp = p;
            h = rows.h.as_mut_ptr().add(PAD);
            e = rows.e.as_mut_ptr().add(PAD);
            lim = l.min((rows.e.len() - MARGIN - 64 - num_extra) as isize);
        }
        // the subject base of the row, times 16 (the offset of its table)
        if a & 3 == 0 {
            bits = (*bytes) as u32;
            bytes = if REV {
                bits <<= 4;
                bytes.wrapping_sub(1)
            } else {
                bytes.wrapping_add(1)
            };
        }
        a += 1;
        let tp = tabs
            .as_ptr()
            .byte_add(if REV { bits & 0x30 } else { (bits >> 2) & 0x30 } as usize);
        bits = if REV { bits >> 2 } else { bits << 2 };
        if cfg!(any(test, feature = "xstats")) {
            cells += (b_size - first) as u64;
        }
        let bend = b_size;
        let mut b0 = start::<F>(first);
        // the surviving lanes of the first and of the last block that has any, and those blocks
        let (mut any, mut lo, mut hi) = (false, 0usize, 0usize);

        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:3146-3172
        // One block of 16 cells: `block8x` of `x_xdrop_avx2.rs` without the script. `carry` lane
        // 15 is the row gap entering the block; it takes part in the prefix maximum as lane 0.
        macro_rules! blk16 {
            ($t:expr, $hp:ident, $carry:ident) => {{
                debug_assert!(rows.x_inside::<REV>(query, qp, b0, 16));
                let s = if REV {
                    _mm_shuffle_epi8($t, _mm_shuffle_epi8(ldx(qp.wrapping_sub(b0 + 15)), revx))
                } else {
                    _mm_shuffle_epi8($t, ldx(qp.wrapping_add(b0)))
                };
                let ep = ldx(e.add(b0));
                let old = if F & 2 != 0 { ldx(h.add(b0)) } else { zero };
                let hp = if F & 2 != 0 {
                    _mm_alignr_epi8::<15>(old, $hp)
                } else {
                    $hp
                };
                let h0 = _mm_max_epi8(_mm_adds_epi8(hp, s), ep);
                let mut c1 = zero;
                let f = if F & 1 != 0 {
                    let pw = pmax8x(_mm_adds_epu8(_mm_subs_epu8(h0, goev), ramp1v));
                    c1 = _mm_subs_epu8(
                        _mm_max_epu8($carry, _mm_shuffle_epi8(pw, _mm_set1_epi8(15))),
                        g16v,
                    );
                    _mm_subs_epu8(_mm_max_epu8(_mm_alignr_epi8::<15>(pw, zero), $carry), rampv)
                } else {
                    let v = _mm_alignr_epi8::<15>(_mm_subs_epu8(h0, goev), $carry);
                    _mm_subs_epu8(pmax8x(_mm_adds_epu8(v, rampv)), rampv)
                };
                let mut hh = _mm_max_epi8(h0, f);
                if b0 + 16 > limit {
                    hh = _mm_and_si128(hh, ldx(LANE_MASK.as_ptr().add(32 - (limit - b0))));
                }
                let hg = _mm_subs_epu8(hh, goev);
                $carry = if F & 1 != 0 {
                    c1
                } else {
                    _mm_max_epu8(_mm_subs_epu8(f, ge1), hg)
                };
                let en = _mm_max_epu8(hg, _mm_subs_epu8(ep, ge1));
                let gt = _mm_cmpgt_epi8(hh, bestv);
                let keep;
                if !none16::<F>(gt) {
                    let p = _mm_max_epu8(pmax8x(hh), bestv);
                    keep = _mm_cmpgt_epi8(hh, _mm_subs_epu8(p, x1v));
                    set_best!(_mm_extract_epi8::<15>(p));
                    a_off = a;
                    b_off = (b0 + ends16::<F>(_mm_cmpeq_epi8(hh, bestv)).1) as isize;
                } else {
                    keep = _mm_cmpgt_epi8(hh, thrv);
                }
                // the diagonal input of the next block, before this block is written
                $hp = if F & 2 != 0 { old } else { ldx(h.add(b0 + 15)) };
                stx(h.add(b0), _mm_and_si128(keep, hh));
                stx(e.add(b0), _mm_and_si128(keep, en));
                ends16::<F>(keep)
            }};
        }
        let (t, mut hp, mut carry);
        if wide && b0 + 16 < bend {
            // 32-lane blocks while more than 16 lanes of the band are left (the block starts of
            // `align8` in `x_xdrop_avx2.rs`, whose header shows that the block starts do not
            // change a value): `block8` without the script.
            let tw = _mm256_broadcastsi128_si256(ldx(tp));
            let mut hpw = if F & 2 != 0 {
                _mm256_setzero_si256()
            } else {
                ld32(h.add(b0).sub(1))
            };
            let mut carryw = _mm256_setzero_si256();
            loop {
                debug_assert!(rows.x_inside::<REV>(query, qp, b0, 32));
                let idx = if REV {
                    _mm256_shuffle_epi8(
                        _mm256_permute4x64_epi64::<0x4E>(ld32(qp.wrapping_sub(b0 + 31))),
                        revw,
                    )
                } else {
                    ld32(qp.wrapping_add(b0))
                };
                let ep = ld32(e.add(b0));
                let old = if F & 2 != 0 { ld32(h.add(b0)) } else { ep };
                let hp = if F & 2 != 0 { up1_32(old, hpw) } else { hpw };
                let h0 = _mm256_max_epi8(_mm256_adds_epi8(hp, _mm256_shuffle_epi8(tw, idx)), ep);
                let mut c1 = ep;
                let f = if F & 1 != 0 {
                    let pw = pmax32(_mm256_adds_epu8(_mm256_subs_epu8(h0, goew), ramp1w), kb15w);
                    let l = _mm256_shuffle_epi8(_mm256_permute2x128_si256::<0x11>(pw, pw), kb15w);
                    c1 = _mm256_subs_epu8(_mm256_max_epu8(carryw, l), g32w);
                    _mm256_subs_epu8(
                        _mm256_max_epu8(up1_32(pw, _mm256_setzero_si256()), carryw),
                        rampw,
                    )
                } else {
                    let v = up1_32(_mm256_subs_epu8(h0, goew), carryw);
                    _mm256_subs_epu8(pmax32(_mm256_adds_epu8(v, rampw), kb15w), rampw)
                };
                let mut hh = _mm256_max_epi8(h0, f);
                if b0 + 32 > limit {
                    hh = _mm256_and_si256(hh, ld32(LANE_MASK.as_ptr().add(32 - (limit - b0))));
                }
                let hg = _mm256_subs_epu8(hh, goew);
                carryw = if F & 1 != 0 {
                    c1
                } else {
                    _mm256_max_epu8(_mm256_subs_epu8(f, ge1w), hg)
                };
                let en = _mm256_max_epu8(hg, _mm256_subs_epu8(ep, ge1w));
                let gt = _mm256_cmpgt_epi8(hh, bestw);
                let keep;
                if !none32::<F>(gt) {
                    let p = _mm256_max_epu8(pmax32(hh, kb15w), bestw);
                    keep = _mm256_cmpgt_epi8(hh, _mm256_subs_epu8(p, x1w));
                    set_best!(_mm_extract_epi8::<15>(_mm256_extracti128_si256::<1>(p)));
                    a_off = a;
                    b_off = (b0 + ends32::<F>(_mm256_cmpeq_epi8(hh, bestw), 0).1) as isize;
                } else {
                    keep = _mm256_cmpgt_epi8(hh, thrw);
                }
                hpw = if F & 2 != 0 {
                    old
                } else {
                    ld32(h.add(b0 + 31))
                };
                st32(h.add(b0), _mm256_and_si256(keep, hh));
                st32(e.add(b0), _mm256_and_si256(keep, en));
                let (live, l0, l1) = ends32::<F>(keep, 0);
                if live {
                    if !any {
                        any = true;
                        lo = b0 + l0;
                    }
                    hi = b0 + l1;
                }
                b0 += 32;
                if b0 + 16 >= bend {
                    break;
                }
            }
            t = _mm256_castsi256_si128(tw);
            hp = if F & 2 != 0 {
                _mm256_extracti128_si256::<1>(hpw)
            } else {
                _mm256_castsi256_si128(hpw)
            };
            carry = _mm256_extracti128_si256::<1>(carryw);
        } else {
            t = ldx(tp);
            hp = if F & 2 != 0 {
                zero
            } else {
                ldx(h.add(b0).sub(1))
            };
            carry = zero;
            let (live, l0, l1) = blk16!(t, hp, carry);
            any = live;
            lo = b0 + l0;
            hi = b0 + l1;
            b0 += 16;
        }
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:3229-3234
        // the rest of the band, then the row-gap extension past it (to `limit`, while the row gap
        // entering the block is not below the threshold)
        while b0 < bend || (b0 < limit && _mm_extract_epi8::<15>(carry) >= best - x) {
            let (live, l0, l1) = blk16!(t, hp, carry);
            if live {
                if !any {
                    any = true;
                    lo = b0 + l0;
                }
                hi = b0 + l1;
            }
            b0 += 16;
        }
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:3203-3204
        if !any {
            // no cell of the row survived: every lane is 0 again
            break;
        }
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:3170-3171,3216-3222,3237-3241
        first = lo;
        b_size = hi;
        b_size += (b_size < limit) as usize;
        if a == len1 {
            let mut b = first;
            while b < b_size {
                stx(h.add(b), zero);
                stx(e.add(b), zero);
                b += 16;
            }
            break;
        }
        if best > best_max {
            let d = best - bias;
            let dv = _mm_set1_epi8(d as i8);
            let mut b = start::<F>(first);
            while b < b_size {
                stx(h.add(b), _mm_subs_epu8(ldx(h.add(b)), dv));
                stx(e.add(b), _mm_subs_epu8(ldx(e.add(b)), dv));
                b += 16;
            }
            base += d;
            set_best!(bias);
        }
    }
    Some((
        (b_off + sh as isize) as usize,
        a_off,
        base + best - bias,
        cells,
    ))
}

#[cfg(test)]
impl NtSoRows {
    /// Test only: whether every lane is 0 (the state between calls).
    pub(crate) fn x_all_zero(&self) -> bool {
        [&self.h, &self.e].iter().all(|v| v.iter().all(|&b| b == 0))
    }

    /// Test only: the lanes of each row.
    pub(crate) fn x_lanes(&self) -> usize {
        self.e.len()
    }
}

#[cfg(test)]
#[path = "x_xdrop_ntso_tests.rs"]
mod tests;
