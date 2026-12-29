//! PROBE (not for merge): the x86 intrinsics of `x_xdrop_ntso.rs` on aarch64 NEON.
#![allow(non_camel_case_types, clippy::all, clippy::missing_safety_doc)]
use core::arch::aarch64::*;
pub type __m128i = uint8x16_t;
#[derive(Clone, Copy)]
#[repr(C)]
pub struct __m256i(pub uint8x16_t, pub uint8x16_t);
macro_rules! f { ($(fn $n:ident($($a:ident: $t:ty),*) -> $r:ty $b:block)*) => { $(#[inline(always)] pub unsafe fn $n($($a: $t),*) -> $r $b)* } }
type X = __m128i;
type W = __m256i;
#[inline(always)]
unsafe fn i(v: X) -> int8x16_t {
    vreinterpretq_s8_u8(v)
}
#[inline(always)]
unsafe fn u(v: int8x16_t) -> X {
    vreinterpretq_u8_s8(v)
}
f! {
  fn _mm_setzero_si128() -> X { vdupq_n_u8(0) }
  fn _mm_set1_epi8(x: i8) -> X { vdupq_n_u8(x as u8) }
  fn _mm_loadu_si128(p: *const X) -> X { vld1q_u8(p as *const u8) }
  fn _mm_max_epu8(a: X, b: X) -> X { vmaxq_u8(a, b) }
  fn _mm_max_epi8(a: X, b: X) -> X { u(vmaxq_s8(i(a), i(b))) }
  fn _mm_subs_epu8(a: X, b: X) -> X { vqsubq_u8(a, b) }
  fn _mm_adds_epu8(a: X, b: X) -> X { vqaddq_u8(a, b) }
  fn _mm_adds_epi8(a: X, b: X) -> X { u(vqaddq_s8(i(a), i(b))) }
  fn _mm_and_si128(a: X, b: X) -> X { vandq_u8(a, b) }
  fn _mm_cmpgt_epi8(a: X, b: X) -> X { vcgtq_s8(i(a), i(b)) }
  fn _mm_cmpeq_epi8(a: X, b: X) -> X { vceqq_u8(a, b) }
  // indices below 16 only here
  fn _mm_shuffle_epi8(t: X, x: X) -> X { vqtbl1q_u8(t, x) }
  fn _mm_testz_si128(a: X, b: X) -> i32 { (vmaxvq_u8(vandq_u8(a, b)) == 0) as i32 }
  fn _mm_cvtsi128_si32(v: X) -> i32 { vgetq_lane_s32::<0>(vreinterpretq_s32_u8(v)) }
  fn _mm_packs_epi32(a: X, b: X) -> X { vreinterpretq_u8_s16(vcombine_s16(vqmovn_s32(vreinterpretq_s32_u8(a)), vqmovn_s32(vreinterpretq_s32_u8(b)))) }
  fn _mm_packs_epi16(a: X, b: X) -> X { u(vcombine_s8(vqmovn_s16(vreinterpretq_s16_u8(a)), vqmovn_s16(vreinterpretq_s16_u8(b)))) }
  fn _mm256_setzero_si256() -> W { __m256i(vdupq_n_u8(0), vdupq_n_u8(0)) }
  fn _mm256_set1_epi8(x: i8) -> W { let v = vdupq_n_u8(x as u8); __m256i(v, v) }
  fn _mm256_loadu_si256(p: *const W) -> W { let p = p as *const u8; __m256i(vld1q_u8(p), vld1q_u8(p.add(16))) }
  fn _mm256_max_epu8(a: W, b: W) -> W { __m256i(vmaxq_u8(a.0, b.0), vmaxq_u8(a.1, b.1)) }
  fn _mm256_max_epi8(a: W, b: W) -> W { __m256i(_mm_max_epi8(a.0, b.0), _mm_max_epi8(a.1, b.1)) }
  fn _mm256_subs_epu8(a: W, b: W) -> W { __m256i(vqsubq_u8(a.0, b.0), vqsubq_u8(a.1, b.1)) }
  fn _mm256_adds_epu8(a: W, b: W) -> W { __m256i(vqaddq_u8(a.0, b.0), vqaddq_u8(a.1, b.1)) }
  fn _mm256_adds_epi8(a: W, b: W) -> W { __m256i(_mm_adds_epi8(a.0, b.0), _mm_adds_epi8(a.1, b.1)) }
  fn _mm256_and_si256(a: W, b: W) -> W { __m256i(vandq_u8(a.0, b.0), vandq_u8(a.1, b.1)) }
  fn _mm256_cmpgt_epi8(a: W, b: W) -> W { __m256i(_mm_cmpgt_epi8(a.0, b.0), _mm_cmpgt_epi8(a.1, b.1)) }
  fn _mm256_cmpeq_epi8(a: W, b: W) -> W { __m256i(vceqq_u8(a.0, b.0), vceqq_u8(a.1, b.1)) }
  fn _mm256_shuffle_epi8(t: W, x: W) -> W { __m256i(vqtbl1q_u8(t.0, x.0), vqtbl1q_u8(t.1, x.1)) }
  fn _mm256_testz_si256(a: W, b: W) -> i32 { (vmaxvq_u8(vorrq_u8(vandq_u8(a.0, b.0), vandq_u8(a.1, b.1))) == 0) as i32 }
  fn _mm256_castsi256_si128(a: W) -> X { a.0 }
  fn _mm256_broadcastsi128_si256(a: X) -> W { __m256i(a, a) }
  fn _mm_storeu_si128(p: *mut X, v: X) -> () { vst1q_u8(p as *mut u8, v) }
  fn _mm256_storeu_si256(p: *mut W, v: W) -> () { let p = p as *mut u8; vst1q_u8(p, v.0); vst1q_u8(p.add(16), v.1) }
}
#[inline(always)]
unsafe fn bits(v: X) -> X {
    const B: [u8; 16] = [1, 2, 4, 8, 16, 32, 64, 128, 1, 2, 4, 8, 16, 32, 64, 128];
    vandq_u8(v, vld1q_u8(B.as_ptr()))
}
// every mask here is 0 or 255 in each lane
#[inline(always)]
pub unsafe fn _mm_movemask_epi8(v: X) -> i32 {
    let b = bits(v);
    let p = vpaddq_u8(b, b);
    let p = vpaddq_u8(p, p);
    let p = vpaddq_u8(p, p);
    vgetq_lane_u16::<0>(vreinterpretq_u16_u8(p)) as i32
}
#[inline(always)]
pub unsafe fn _mm256_movemask_epi8(v: W) -> i32 {
    let p = vpaddq_u8(bits(v.0), bits(v.1));
    let p = vpaddq_u8(p, p);
    let p = vpaddq_u8(p, p);
    vgetq_lane_u32::<0>(vreinterpretq_u32_u8(p)) as i32
}
#[inline(always)]
pub unsafe fn _mm_setr_epi8(
    a: i8,
    b: i8,
    c: i8,
    d: i8,
    e: i8,
    f: i8,
    g: i8,
    h: i8,
    i: i8,
    j: i8,
    k: i8,
    l: i8,
    m: i8,
    n: i8,
    o: i8,
    p: i8,
) -> X {
    let v = [a, b, c, d, e, f, g, h, i, j, k, l, m, n, o, p];
    vld1q_u8(v.as_ptr() as *const u8)
}
// shifts by whole bytes: N = 1, 2, 4, 8 in the source
macro_rules! up {
    ($v:expr, $z:expr) => {
        match N {
            1 => vextq_u8::<15>($z, $v),
            2 => vextq_u8::<14>($z, $v),
            4 => vextq_u8::<12>($z, $v),
            8 => vextq_u8::<8>($z, $v),
            _ => unreachable!(),
        }
    };
}
#[inline(always)]
pub unsafe fn _mm_bslli_si128<const N: i32>(v: X) -> X {
    up!(v, vdupq_n_u8(0))
}
#[inline(always)]
pub unsafe fn _mm256_bslli_epi128<const N: i32>(v: W) -> W {
    __m256i(_mm_bslli_si128::<N>(v.0), _mm_bslli_si128::<N>(v.1))
}
#[inline(always)]
pub unsafe fn _mm_srli_si128<const N: i32>(v: X) -> X {
    let z = vdupq_n_u8(0);
    match N {
        1 => vextq_u8::<1>(v, z),
        2 => vextq_u8::<2>(v, z),
        4 => vextq_u8::<4>(v, z),
        8 => vextq_u8::<8>(v, z),
        _ => unreachable!(),
    }
}
#[inline(always)]
pub unsafe fn _mm_alignr_epi8<const N: i32>(hi: X, lo: X) -> X {
    assert!(N == 15);
    vextq_u8::<15>(lo, hi)
}
#[inline(always)]
pub unsafe fn _mm256_alignr_epi8<const N: i32>(hi: W, lo: W) -> W {
    assert!(N == 15);
    __m256i(vextq_u8::<15>(lo.0, hi.0), vextq_u8::<15>(lo.1, hi.1))
}
#[inline(always)]
pub unsafe fn _mm_extract_epi8<const N: i32>(v: X) -> i32 {
    assert!(N == 15);
    vgetq_lane_u8::<15>(v) as i32
}
#[inline(always)]
pub unsafe fn _mm256_extracti128_si256<const N: i32>(v: W) -> X {
    assert!(N == 1);
    v.1
}
#[inline(always)]
pub unsafe fn _mm256_permute2x128_si256<const N: i32>(a: W, b: W) -> W {
    match N {
        0x21 => __m256i(a.1, b.0),
        0x11 => __m256i(a.1, a.1),
        0x08 => __m256i(vdupq_n_u8(0), a.0),
        _ => unreachable!(),
    }
}
#[inline(always)]
pub unsafe fn _mm256_permute4x64_epi64<const N: i32>(v: W) -> W {
    assert!(N == 0x4E);
    __m256i(v.1, v.0)
}

#[inline(always)]
pub unsafe fn none_set16(v: X) -> bool {
    vgetq_lane_u64::<0>(vreinterpretq_u64_u32(vpmaxq_u32(
        vreinterpretq_u32_u8(v),
        vreinterpretq_u32_u8(v),
    ))) == 0
}
#[inline(always)]
pub unsafe fn none_set32(v: W) -> bool {
    none_set16(vorrq_u8(v.0, v.1))
}
#[inline(always)]
pub unsafe fn nibbles16(v: X) -> u64 {
    vget_lane_u64::<0>(vreinterpret_u64_u8(vshrn_n_u16::<4>(vreinterpretq_u16_u8(
        v,
    ))))
}
#[inline(always)]
pub unsafe fn nibbles32(v: W) -> u128 {
    nibbles16(v.0) as u128 | (nibbles16(v.1) as u128) << 64
}
