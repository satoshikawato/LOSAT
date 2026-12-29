//! No NCBI counterpart: the lane operations of `x_xdrop_ntso.rs` that the 128-bit layer of
//! `xdrop_simd.rs` (`arch`) does not have, once per target under the same names: the unsigned 8-bit
//! ones, the 32-lane vector `W` and the lane masks. x86_64: `W` is an AVX2 register, for the 32-lane
//! instance only. aarch64: `W` is two NEON registers, the ones of `x_xdrop_neon2.rs`. A mask register
//! holds 0 or 255 in every lane.

#[cfg(target_arch = "x86_64")]
mod imp {
    use crate::utils::xdrop_simd::arch::V;
    use core::arch::x86_64::*;

    pub type W = __m256i;
    /// One bit per lane.
    pub type Mask = u32;

    // 16 lanes
    #[inline(always)]
    pub unsafe fn max_u8(a: V, b: V) -> V {
        _mm_max_epu8(a, b)
    }
    #[inline(always)]
    pub unsafe fn adds_u8(a: V, b: V) -> V {
        _mm_adds_epu8(a, b)
    }
    #[inline(always)]
    pub unsafe fn eq8(a: V, b: V) -> V {
        _mm_cmpeq_epi8(a, b)
    }
    #[inline(always)]
    pub unsafe fn any(v: V) -> bool {
        _mm_testz_si128(v, v) == 0
    }
    /// Lane 15.
    #[inline(always)]
    pub unsafe fn last(v: V) -> i32 {
        _mm_extract_epi8::<15>(v)
    }
    /// Lanes of `v` shifted up by one, lane 0 = lane 15 of `c`.
    #[inline(always)]
    pub unsafe fn up1(v: V, c: V) -> V {
        _mm_alignr_epi8::<15>(v, c)
    }
    /// Inclusive prefix maximum (unsigned) over the 16 lanes.
    #[inline(always)]
    pub unsafe fn pmax(w: V) -> V {
        let p = _mm_max_epu8(w, _mm_bslli_si128::<1>(w));
        let p = _mm_max_epu8(p, _mm_bslli_si128::<2>(p));
        let p = _mm_max_epu8(p, _mm_bslli_si128::<4>(p));
        _mm_max_epu8(p, _mm_bslli_si128::<8>(p))
    }
    #[inline(always)]
    pub unsafe fn mask(v: V) -> Mask {
        _mm_movemask_epi8(v) as u32
    }
    /// 16 values of 32 bits from `p` on, each clamped to [-128, 127].
    #[inline(always)]
    pub unsafe fn clamp_i32x16(p: *const i32) -> V {
        let ld = |i: usize| _mm_loadu_si128(p.add(4 * i) as *const V);
        _mm_packs_epi16(_mm_packs_epi32(ld(0), ld(1)), _mm_packs_epi32(ld(2), ld(3)))
    }
    /// The largest lane (signed).
    #[inline(always)]
    pub unsafe fn max_lane(v: V) -> i32 {
        let m = _mm_max_epi8(v, _mm_srli_si128::<8>(v));
        let m = _mm_max_epi8(m, _mm_srli_si128::<4>(m));
        let m = _mm_max_epi8(m, _mm_srli_si128::<2>(m));
        let m = _mm_max_epi8(m, _mm_srli_si128::<1>(m));
        _mm_cvtsi128_si32(m) as i8 as i32
    }

    // 32 lanes: the helpers of `x_xdrop_avx2.rs` (`up1_8`, `pmax8`, `last8`), used by the AVX
    // instance only (`body::<_, true>` inlined into `align32`).
    #[inline(always)]
    pub unsafe fn load_w<T>(p: *const T) -> W {
        _mm256_loadu_si256(p as *const W)
    }
    #[inline(always)]
    pub unsafe fn store_w<T>(p: *mut T, v: W) {
        _mm256_storeu_si256(p as *mut W, v)
    }
    #[inline(always)]
    pub unsafe fn zero_w() -> W {
        _mm256_setzero_si256()
    }
    #[inline(always)]
    pub unsafe fn splat_w(x: i8) -> W {
        _mm256_set1_epi8(x)
    }
    /// `v` in both halves.
    #[inline(always)]
    pub unsafe fn twice(v: V) -> W {
        _mm256_broadcastsi128_si256(v)
    }
    #[inline(always)]
    pub unsafe fn low(v: W) -> V {
        _mm256_castsi256_si128(v)
    }
    #[inline(always)]
    pub unsafe fn high(v: W) -> V {
        _mm256_extracti128_si256::<1>(v)
    }
    #[inline(always)]
    pub unsafe fn and_w(a: W, b: W) -> W {
        _mm256_and_si256(a, b)
    }
    #[inline(always)]
    pub unsafe fn adds8_w(a: W, b: W) -> W {
        _mm256_adds_epi8(a, b)
    }
    #[inline(always)]
    pub unsafe fn max8_w(a: W, b: W) -> W {
        _mm256_max_epi8(a, b)
    }
    #[inline(always)]
    pub unsafe fn gt8_w(a: W, b: W) -> W {
        _mm256_cmpgt_epi8(a, b)
    }
    #[inline(always)]
    pub unsafe fn eq8_w(a: W, b: W) -> W {
        _mm256_cmpeq_epi8(a, b)
    }
    #[inline(always)]
    pub unsafe fn subsu8_w(a: W, b: W) -> W {
        _mm256_subs_epu8(a, b)
    }
    #[inline(always)]
    pub unsafe fn adds_u8_w(a: W, b: W) -> W {
        _mm256_adds_epu8(a, b)
    }
    #[inline(always)]
    pub unsafe fn max_u8_w(a: W, b: W) -> W {
        _mm256_max_epu8(a, b)
    }
    #[inline(always)]
    pub unsafe fn any_w(v: W) -> bool {
        _mm256_testz_si256(v, v) == 0
    }
    /// `t`'s bytes at `idx` (below 16), half by half; `t` holds one table twice.
    #[inline(always)]
    pub unsafe fn pick_w(t: W, idx: W) -> W {
        _mm256_shuffle_epi8(t, idx)
    }
    /// The 32 lanes in reverse; `rev` = 15, 14 .. 0 in both halves.
    #[inline(always)]
    pub unsafe fn reverse_w(v: W, rev: W) -> W {
        _mm256_shuffle_epi8(_mm256_permute4x64_epi64::<0x4E>(v), rev)
    }
    /// Lanes of `v` shifted up by one across the 32, lane 0 = lane 31 of `c`.
    #[inline(always)]
    pub unsafe fn up1_w(v: W, c: W) -> W {
        _mm256_alignr_epi8::<15>(v, _mm256_permute2x128_si256::<0x21>(c, v))
    }
    /// Inclusive prefix maximum (unsigned) over the 32 lanes; `k15` = 15 in every lane.
    #[inline(always)]
    pub unsafe fn pmax_w(w: W, k15: W) -> W {
        let p = _mm256_max_epu8(w, _mm256_bslli_epi128::<1>(w));
        let p = _mm256_max_epu8(p, _mm256_bslli_epi128::<2>(p));
        let p = _mm256_max_epu8(p, _mm256_bslli_epi128::<4>(p));
        let p = _mm256_max_epu8(p, _mm256_bslli_epi128::<8>(p));
        let c = _mm256_shuffle_epi8(p, k15);
        _mm256_max_epu8(p, _mm256_permute2x128_si256::<0x08>(c, c))
    }
    #[inline(always)]
    pub unsafe fn mask_w(v: W) -> Mask {
        _mm256_movemask_epi8(v) as u32
    }

    /// The first lane set in `m` (not 0).
    #[inline(always)]
    pub fn first_lane(m: Mask) -> usize {
        m.trailing_zeros() as usize
    }
    /// The lane after the last one set in `m` (not 0).
    #[inline(always)]
    pub fn end_lane(m: Mask) -> usize {
        (32 - m.leading_zeros()) as usize
    }
}

#[cfg(target_arch = "aarch64")]
mod imp {
    use crate::utils::xdrop_simd::arch::{pick, V};
    pub(in crate::utils) use crate::utils::xdrop_simd::x_neon2::{
        adds8w as adds8_w, adds_u8, adds_u8w as adds_u8_w, andw as and_w, any, anyw as any_w,
        bc as twice, gt8w as gt8_w, ldw as load_w, max8w as max8_w, max_u8, max_u8w as max_u8_w,
        pmax_u8x as pmax, stw as store_w, subsu8w as subsu8_w, W,
    };
    use crate::utils::xdrop_simd::x_neon2::{nib8, nib8w, pmax_u8w};
    use core::arch::aarch64::*;

    /// Four bits per lane (`nib8`).
    pub type Mask = u128;

    // 16 lanes
    #[inline(always)]
    pub unsafe fn eq8(a: V, b: V) -> V {
        vceqq_u8(a, b)
    }
    /// Lane 15.
    #[inline(always)]
    pub unsafe fn last(v: V) -> i32 {
        vgetq_lane_u8::<15>(v) as i32
    }
    /// Lanes of `v` shifted up by one, lane 0 = lane 15 of `c`.
    #[inline(always)]
    pub unsafe fn up1(v: V, c: V) -> V {
        vextq_u8::<15>(c, v)
    }
    #[inline(always)]
    pub unsafe fn mask(v: V) -> Mask {
        nib8(v) as u128
    }
    /// 16 values of 32 bits from `p` on, each clamped to [-128, 127].
    #[inline(always)]
    pub unsafe fn clamp_i32x16(p: *const i32) -> V {
        let half = |i: usize| {
            vqmovn_s16(vcombine_s16(
                vqmovn_s32(vld1q_s32(p.add(i))),
                vqmovn_s32(vld1q_s32(p.add(i + 4))),
            ))
        };
        vreinterpretq_u8_s8(vcombine_s8(half(0), half(8)))
    }
    /// The largest lane (signed).
    #[inline(always)]
    pub unsafe fn max_lane(v: V) -> i32 {
        vmaxvq_s8(vreinterpretq_s8_u8(v)) as i32
    }

    // 32 lanes
    #[inline(always)]
    pub unsafe fn zero_w() -> W {
        splat_w(0)
    }
    #[inline(always)]
    pub unsafe fn splat_w(x: i8) -> W {
        twice(vdupq_n_u8(x as u8))
    }
    #[inline(always)]
    pub unsafe fn low(v: W) -> V {
        v.0
    }
    #[inline(always)]
    pub unsafe fn high(v: W) -> V {
        v.1
    }
    #[inline(always)]
    pub unsafe fn eq8_w(a: W, b: W) -> W {
        W(eq8(a.0, b.0), eq8(a.1, b.1))
    }
    /// `t`'s bytes at `idx` (below 16), half by half; `t` holds one table twice.
    #[inline(always)]
    pub unsafe fn pick_w(t: W, idx: W) -> W {
        W(pick(t.0, idx.0), pick(t.1, idx.1))
    }
    /// The 32 lanes in reverse; `rev` = 15, 14 .. 0 in both halves.
    #[inline(always)]
    pub unsafe fn reverse_w(v: W, rev: W) -> W {
        W(pick(v.1, rev.0), pick(v.0, rev.1))
    }
    /// Lanes of `v` shifted up by one across the 32, lane 0 = lane 31 of `c`.
    #[inline(always)]
    pub unsafe fn up1_w(v: W, c: W) -> W {
        W(up1(v.0, c.1), up1(v.1, v.0))
    }
    /// Inclusive prefix maximum (unsigned) over the 32 lanes (`k15` is for x86_64's shuffle).
    #[inline(always)]
    pub unsafe fn pmax_w(w: W, _k15: W) -> W {
        pmax_u8w(w)
    }
    #[inline(always)]
    pub unsafe fn mask_w(v: W) -> Mask {
        nib8w(v)
    }

    /// The first lane set in `m` (not 0).
    #[inline(always)]
    pub fn first_lane(m: Mask) -> usize {
        (m.trailing_zeros() >> 2) as usize
    }
    /// The lane after the last one set in `m` (not 0).
    #[inline(always)]
    pub fn end_lane(m: Mask) -> usize {
        (32 - (m.leading_zeros() >> 2)) as usize
    }
}

pub use imp::*;
