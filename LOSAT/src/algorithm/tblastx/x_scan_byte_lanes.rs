//! No NCBI counterpart: the lane operations of the vector forms (`x_scan_byte_vector.rs`), once per
//! target under the same names. x86_64: AVX2 and POPCNT. aarch64: NEON. wasm32: simd128. An
//! operation on 32 bytes is one AVX2 register or two of the others' 16 bytes. The pairs, indexes and
//! list entries written are the same values on all; `put_cell`'s fourth pair, which is not part of
//! the result, is not.
//!
//! Every function: the CPU has the vector forms (`vector_detected`), and its pointers have what it
//! reads or writes there.

use super::X_LIST_STEP;
use crate::algorithm::tblastx::blast_aascan::BlastOffsetPair;
use crate::algorithm::tblastx::lookup::{BackboneCell, AA_HITS_PER_CELL};

// A cell is `[num_used, e0, e1, e2]` and a pair `[q_off, s_off]`, 32 bits each (`put_cell`).
const _: () = assert!(std::mem::size_of::<BackboneCell>() == 16 && AA_HITS_PER_CELL == 3);
const _: () =
    assert!(std::mem::size_of::<BlastOffsetPair>() == 8 && cfg!(target_endian = "little"));

pub(super) use imp::*;

#[cfg(target_arch = "x86_64")]
mod imp {
    use super::*;
    use std::arch::x86_64::*;

    /// The mask of `put_indexes`.
    pub type IndexMask = __m256i;
    /// Eight lanes of 16 bits.
    pub type Lanes16 = __m128i;
    /// Eight lanes of 32 bits.
    pub type Lanes32 = __m256i;
    /// The subject offset of a cell's pairs (`put_cell`).
    pub type Offsets = __m256i;
    /// The subject offset of a chain's pairs (`put_four`).
    pub type ChainOffsets = __m256i;

    /// `X_MASK` in every lane.
    #[target_feature(enable = "avx2")]
    #[inline]
    pub unsafe fn index_mask() -> IndexMask {
        _mm256_set1_epi16(super::super::X_MASK as i16)
    }
    /// Writes at `out` the table indexes of the 16 words that start at the letters `l[0..16]`
    /// (it reads `l[0..18]`): three shifted loads of 16 letters each.
    #[target_feature(enable = "avx2")]
    #[inline]
    pub unsafe fn put_indexes(out: *mut u16, l: *const u8, mask: IndexMask) {
        let a = _mm256_cvtepu8_epi16(_mm_loadu_si128(l as *const __m128i));
        let b = _mm256_cvtepu8_epi16(_mm_loadu_si128(l.add(1) as *const __m128i));
        let c = _mm256_cvtepu8_epi16(_mm_loadu_si128(l.add(2) as *const __m128i));
        let v = _mm256_or_si256(
            _mm256_or_si256(_mm256_slli_epi16::<10>(a), _mm256_slli_epi16::<5>(b)),
            c,
        );
        _mm256_storeu_si256(out as *mut __m256i, _mm256_and_si256(v, mask));
    }

    /// The bits set in `mask`, a step's mask: POPCNT.
    #[inline(always)]
    pub unsafe fn bits_set(mask: usize) -> usize {
        mask.count_ones() as usize
    }
    /// 0 in every lane.
    #[inline(always)]
    pub unsafe fn lanes16() -> Lanes16 {
        _mm_set1_epi16(0)
    }
    /// `X_LIST_STEP` more in every lane.
    #[inline(always)]
    pub unsafe fn lanes16_on(lanes: Lanes16) -> Lanes16 {
        _mm_add_epi16(lanes, _mm_set1_epi16(X_LIST_STEP as i16))
    }
    /// Writes the eight entries `lanes + at[j]` at `out`.
    #[target_feature(enable = "avx2")]
    #[inline]
    pub unsafe fn put_lanes16(out: *mut u16, lanes: Lanes16, at: *const [u8; X_LIST_STEP]) {
        let positions = _mm_cvtepu8_epi16(_mm_loadl_epi64(at as *const __m128i));
        _mm_storeu_si128(out as *mut __m128i, _mm_add_epi16(lanes, positions));
    }
    /// `first` in every lane.
    #[target_feature(enable = "avx2")]
    #[inline]
    pub unsafe fn lanes32(first: u32) -> Lanes32 {
        _mm256_set1_epi32(first as i32)
    }
    /// `X_LIST_STEP` more in every lane.
    #[target_feature(enable = "avx2")]
    #[inline]
    pub unsafe fn lanes32_on(lanes: Lanes32) -> Lanes32 {
        _mm256_add_epi32(lanes, _mm256_set1_epi32(X_LIST_STEP as i32))
    }
    /// Writes the eight entries `lanes + at[j]` at `out`.
    #[target_feature(enable = "avx2")]
    #[inline]
    pub unsafe fn put_lanes32(out: *mut u32, lanes: Lanes32, at: *const [u8; X_LIST_STEP]) {
        let positions = _mm256_cvtepu8_epi32(_mm_loadl_epi64(at as *const __m128i));
        _mm256_storeu_si256(out as *mut __m256i, _mm256_add_epi32(lanes, positions));
    }

    /// `s_off` for `put_cell`.
    #[target_feature(enable = "avx2")]
    #[inline]
    pub unsafe fn offsets(s_off: u32) -> Offsets {
        _mm256_set1_epi32(s_off as i32)
    }
    /// The subject offset at `at` for `put_cell`: one `vpbroadcastd` from memory (no move from a
    /// general register and no shuffle); an `asm!` line, because the compiler takes the offset
    /// loaded for the index and broadcasts the register.
    #[target_feature(enable = "avx2")]
    #[inline]
    pub unsafe fn offsets_at(at: *const u32) -> Offsets {
        let s: __m256i;
        // SAFETY: (caller) `at` is the address of an initialized entry; the instruction reads its
        // four bytes and nothing else, and touches no stack or flags.
        std::arch::asm!(
            "vpbroadcastd {s}, dword ptr [{at}]",
            s = out(ymm_reg) s,
            at = in(reg) at,
            options(pure, readonly, nostack, preserves_flags),
        );
        s
    }
    /// Writes four pairs at `d` in one store, `[e0, s, e1, s, e2, s, e2, s]` from the cell
    /// `[num_used, e0, e1, e2]` and the subject offset `s`.
    #[target_feature(enable = "avx2")]
    #[inline]
    pub unsafe fn put_cell(d: *mut BlastOffsetPair, cell: *const BackboneCell, s: Offsets) {
        let order = _mm256_setr_epi32(1, 0, 2, 0, 3, 0, 0, 0);
        let c = _mm256_broadcastsi128_si256(_mm_loadu_si128(cell as *const __m128i));
        let v = _mm256_blend_epi32::<0xAA>(_mm256_permutevar8x32_epi32(c, order), s);
        _mm256_storeu_si256(d as *mut __m256i, v);
    }
    /// `s_off` for `put_four`.
    #[target_feature(enable = "avx2")]
    #[inline]
    pub unsafe fn chain_offsets(s_off: u32) -> ChainOffsets {
        _mm256_set1_epi64x((s_off as i64) << 32)
    }
    /// Writes at `d` the pairs of the four query offsets at `src`: widened to 64 bits, the subject
    /// offset in the high halves, one store.
    #[target_feature(enable = "avx2")]
    #[inline]
    pub unsafe fn put_four(d: *mut BlastOffsetPair, src: *const i32, high: ChainOffsets) {
        let q = _mm256_cvtepu32_epi64(_mm_loadu_si128(src as *const __m128i));
        _mm256_storeu_si256(d as *mut __m256i, _mm256_or_si256(q, high));
    }
}

#[cfg(target_arch = "aarch64")]
mod imp {
    use super::*;
    use std::arch::aarch64::*;

    /// The high byte of `X_MASK` in every lane (`put_indexes`).
    pub type IndexMask = uint8x16_t;
    /// Eight lanes of 16 bits.
    pub type Lanes16 = uint16x8_t;
    /// Eight lanes of 32 bits that hold one value: four of them.
    pub type Lanes32 = uint32x4_t;
    /// The subject offset of a cell's pairs (`put_cell`).
    pub type Offsets = uint32x4_t;
    /// The subject offset of a chain's pairs (`put_four`).
    pub type ChainOffsets = uint32x4_t;

    /// The high byte of `X_MASK` in every lane; the low one is 255.
    #[inline(always)]
    pub unsafe fn index_mask() -> IndexMask {
        const _: () = assert!(super::super::X_MASK & 255 == 255);
        vdupq_n_u8((super::super::X_MASK >> 8) as u8)
    }
    /// Writes at `out` the table indexes of the 16 words that start at the letters `l[0..16]`
    /// (it reads `l[0..18]`). The index `(a << 10 | b << 5 | c) & X_MASK` is made as its two bytes,
    /// 16 lanes each: low `b << 5 | c` (`a << 10` has no bit there), high `(a << 2 | b >> 3) & 127`
    /// (`c` has none), for any letter bytes.
    #[inline(always)]
    pub unsafe fn put_indexes(out: *mut u16, l: *const u8, mask: IndexMask) {
        let (a, b, c) = (vld1q_u8(l), vld1q_u8(l.add(1)), vld1q_u8(l.add(2)));
        let low = vorrq_u8(vshlq_n_u8::<5>(b), c);
        let high = vandq_u8(vorrq_u8(vshlq_n_u8::<2>(a), vshrq_n_u8::<3>(b)), mask);
        let out = out.cast::<u8>();
        vst1q_u8(out, vzip1q_u8(low, high));
        vst1q_u8(out.add(16), vzip2q_u8(low, high));
    }

    /// The bits set in each mask of a step.
    static BITS_SET: [u8; 1 << X_LIST_STEP] = {
        let mut table = [0; 1 << X_LIST_STEP];
        let mut mask = 0;
        while mask < table.len() {
            table[mask] = mask.count_ones() as u8;
            mask += 1;
        }
        table
    };
    /// The bits set in `mask`, a step's mask (below 256): read from a table.
    #[inline(always)]
    pub unsafe fn bits_set(mask: usize) -> usize {
        *BITS_SET.as_ptr().add(mask) as usize
    }
    /// 0 in every lane.
    #[inline(always)]
    pub unsafe fn lanes16() -> Lanes16 {
        vdupq_n_u16(0)
    }
    /// `X_LIST_STEP` more in every lane.
    #[inline(always)]
    pub unsafe fn lanes16_on(lanes: Lanes16) -> Lanes16 {
        vaddq_u16(lanes, vdupq_n_u16(X_LIST_STEP as u16))
    }
    /// Writes the eight entries `lanes + at[j]` at `out`.
    #[inline(always)]
    pub unsafe fn put_lanes16(out: *mut u16, lanes: Lanes16, at: *const [u8; X_LIST_STEP]) {
        vst1q_u16(out, vaddw_u8(lanes, vld1_u8(at.cast())));
    }
    /// `first` in every lane.
    #[inline(always)]
    pub unsafe fn lanes32(first: u32) -> Lanes32 {
        vdupq_n_u32(first)
    }
    /// `X_LIST_STEP` more in every lane.
    #[inline(always)]
    pub unsafe fn lanes32_on(lanes: Lanes32) -> Lanes32 {
        vaddq_u32(lanes, vdupq_n_u32(X_LIST_STEP as u32))
    }
    /// Writes the eight entries `lanes + at[j]` at `out`.
    #[inline(always)]
    pub unsafe fn put_lanes32(out: *mut u32, lanes: Lanes32, at: *const [u8; X_LIST_STEP]) {
        let positions = vmovl_u8(vld1_u8(at.cast()));
        vst1q_u32(out, vaddw_u16(lanes, vget_low_u16(positions)));
        vst1q_u32(out.add(4), vaddw_high_u16(lanes, positions));
    }

    /// `s_off` for `put_cell`.
    #[inline(always)]
    pub unsafe fn offsets(s_off: u32) -> Offsets {
        vdupq_n_u32(s_off)
    }
    /// The subject offset at `at` for `put_cell`.
    #[inline(always)]
    pub unsafe fn offsets_at(at: *const u32) -> Offsets {
        vld1q_dup_u32(at)
    }
    /// Writes four pairs at `d`, `[e0, s, e1, s, e2, s, num_used, s]` from the cell
    /// `[num_used, e0, e1, e2]` and the subject offset `s`.
    #[inline(always)]
    pub unsafe fn put_cell(d: *mut BlastOffsetPair, cell: *const BackboneCell, s: Offsets) {
        let c = vld1q_u32(cell.cast());
        let q = vextq_u32::<1>(c, c);
        let d = d.cast::<u32>();
        vst1q_u32(d, vzip1q_u32(q, s));
        vst1q_u32(d.add(4), vzip2q_u32(q, s));
    }
    /// `s_off` for `put_four`.
    #[inline(always)]
    pub unsafe fn chain_offsets(s_off: u32) -> ChainOffsets {
        vdupq_n_u32(s_off)
    }
    /// Writes at `d` the pairs of the four query offsets at `src` (`st2`).
    #[inline(always)]
    pub unsafe fn put_four(d: *mut BlastOffsetPair, src: *const i32, high: ChainOffsets) {
        vst2q_u32(d.cast(), uint32x4x2_t(vld1q_u32(src.cast()), high));
    }
}

#[cfg(all(target_arch = "wasm32", target_feature = "simd128"))]
mod imp {
    use super::*;
    use std::arch::wasm32::*;

    /// `X_MASK` in every lane.
    pub type IndexMask = v128;
    /// Eight lanes of 16 bits.
    pub type Lanes16 = v128;
    /// Eight lanes of 32 bits that hold one value: four of them.
    pub type Lanes32 = v128;
    /// The subject offset of a cell's pairs (`put_cell`).
    pub type Offsets = v128;
    /// The subject offset of a chain's pairs (`put_four`).
    pub type ChainOffsets = v128;

    /// `X_MASK` in every lane.
    #[inline(always)]
    pub unsafe fn index_mask() -> IndexMask {
        u16x8_splat(super::super::X_MASK as u16)
    }
    /// Writes at `out` the table indexes of the 16 words that start at the letters `l[0..16]`
    /// (it reads `l[0..18]`): three shifted loads of 16 letters each.
    #[inline(always)]
    pub unsafe fn put_indexes(out: *mut u16, l: *const u8, mask: IndexMask) {
        let a = v128_load(l.cast());
        let b = v128_load(l.add(1).cast());
        let c = v128_load(l.add(2).cast());
        let low = v128_or(
            v128_or(
                u16x8_shl(u16x8_extend_low_u8x16(a), 10),
                u16x8_shl(u16x8_extend_low_u8x16(b), 5),
            ),
            u16x8_extend_low_u8x16(c),
        );
        let high = v128_or(
            v128_or(
                u16x8_shl(u16x8_extend_high_u8x16(a), 10),
                u16x8_shl(u16x8_extend_high_u8x16(b), 5),
            ),
            u16x8_extend_high_u8x16(c),
        );
        v128_store(out.cast(), v128_and(low, mask));
        v128_store(out.add(8).cast(), v128_and(high, mask));
    }

    /// The bits set in `mask`, a step's mask.
    #[inline(always)]
    pub unsafe fn bits_set(mask: usize) -> usize {
        mask.count_ones() as usize
    }
    /// 0 in every lane.
    #[inline(always)]
    pub unsafe fn lanes16() -> Lanes16 {
        u16x8_splat(0)
    }
    /// `X_LIST_STEP` more in every lane.
    #[inline(always)]
    pub unsafe fn lanes16_on(lanes: Lanes16) -> Lanes16 {
        u16x8_add(lanes, u16x8_splat(X_LIST_STEP as u16))
    }
    /// Writes the eight entries `lanes + at[j]` at `out`.
    #[inline(always)]
    pub unsafe fn put_lanes16(out: *mut u16, lanes: Lanes16, at: *const [u8; X_LIST_STEP]) {
        v128_store(
            out.cast(),
            u16x8_add(lanes, u16x8_load_extend_u8x8(at.cast())),
        );
    }
    /// `first` in every lane.
    #[inline(always)]
    pub unsafe fn lanes32(first: u32) -> Lanes32 {
        u32x4_splat(first)
    }
    /// `X_LIST_STEP` more in every lane.
    #[inline(always)]
    pub unsafe fn lanes32_on(lanes: Lanes32) -> Lanes32 {
        u32x4_add(lanes, u32x4_splat(X_LIST_STEP as u32))
    }
    /// Writes the eight entries `lanes + at[j]` at `out`.
    #[inline(always)]
    pub unsafe fn put_lanes32(out: *mut u32, lanes: Lanes32, at: *const [u8; X_LIST_STEP]) {
        let positions = u16x8_load_extend_u8x8(at.cast());
        v128_store(
            out.cast(),
            u32x4_add(lanes, u32x4_extend_low_u16x8(positions)),
        );
        v128_store(
            out.add(4).cast(),
            u32x4_add(lanes, u32x4_extend_high_u16x8(positions)),
        );
    }

    /// `s_off` for `put_cell`.
    #[inline(always)]
    pub unsafe fn offsets(s_off: u32) -> Offsets {
        u32x4_splat(s_off)
    }
    /// The subject offset at `at` for `put_cell`.
    #[inline(always)]
    pub unsafe fn offsets_at(at: *const u32) -> Offsets {
        v128_load32_splat(at)
    }
    /// Writes four pairs at `d`, `[e0, s, e1, s, e2, s, e2, s]` from the cell
    /// `[num_used, e0, e1, e2]` and the subject offset `s`.
    #[inline(always)]
    pub unsafe fn put_cell(d: *mut BlastOffsetPair, cell: *const BackboneCell, s: Offsets) {
        let c = v128_load(cell.cast());
        let d = d.cast::<v128>();
        v128_store(d, u32x4_shuffle::<1, 4, 2, 5>(c, s));
        v128_store(d.add(1), u32x4_shuffle::<3, 6, 0, 7>(c, s));
    }
    /// `s_off` for `put_four`.
    #[inline(always)]
    pub unsafe fn chain_offsets(s_off: u32) -> ChainOffsets {
        u32x4_splat(s_off)
    }
    /// Writes at `d` the pairs of the four query offsets at `src`.
    #[inline(always)]
    pub unsafe fn put_four(d: *mut BlastOffsetPair, src: *const i32, high: ChainOffsets) {
        let q = v128_load(src.cast());
        let d = d.cast::<v128>();
        v128_store(d, u32x4_shuffle::<0, 4, 1, 5>(q, high));
        v128_store(d.add(1), u32x4_shuffle::<2, 6, 3, 7>(q, high));
    }
}
