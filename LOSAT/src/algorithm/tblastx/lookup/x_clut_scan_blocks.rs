//! The block scan of LOSAT_X_CLUTBLOCK (`x_clut_scan.rs`, whose module text describes it): its list,
//! the lister of each target (`x_list_avx2`, `x_list_neon`) and the scan of the ranges by blocks.

use super::*;
use crate::algorithm::tblastx::x_scan_byte::vector::{X_LIST_STEP, X_MASK_POS};
use crate::algorithm::tblastx::x_scan_byte::vector_detected;
use crate::utils::x_hint::prefetch;
use std::cell::RefCell;

// No NCBI counterpart: reads LOSAT_X_CLUTBLOCK once and the CPU's features; it does not change any
// value NCBI computes.
/// EXPERIMENT (LOSAT_X_CLUTBLOCK): whether the scans of the compressed tables of tblastn and blastx
/// run by blocks (module text): a switch of the strict set, on unless it is `0`, on CPUs with the
/// vector forms (`vector_detected`: AVX2 and POPCNT on x86-64, always on aarch64) only.
pub(crate) fn x_block_scan_on() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| vector_detected() && crate::utils::xswitch::on("LOSAT_X_CLUTBLOCK"))
}

/// Word starts listed before their cells are copied.
const X_SCAN_BLOCK: usize = 4096;
/// The places of a list: a block's starts, then `X_STARTS_AHEAD` read only as cache hints (written
/// 0); they also hold the eight entries a step stores at the list's end.
const X_SCAN_ROOM: usize = X_SCAN_BLOCK + X_STARTS_AHEAD;
const _: () = assert!(X_STARTS_AHEAD >= 8 && X_HITS_AHEAD <= X_STARTS_AHEAD);
// A row of `X_MASK_POS` has `X_LIST_STEP` bytes: the eight that one load of a lister reads.
const _: () = assert!(X_LIST_STEP == 8);

// No NCBI counterpart: the list of a block (the starts NCBI's scan tests); NCBI copies each cell as
// it finds it.
/// A block's list: the listed starts' indexes and subject offsets; and the scaled letters,
/// alphabet's size and word size of the last table checked, with their digits where they fit
/// ([`x_scan_digits`]), so that a call on the same table compares 1 KiB instead of checking 256
/// letters.
struct XScanList {
    index: Vec<u32>,
    s_off: Vec<u32>,
    checked: [i32; 256],
    checked_alphabet: u32,
    checked_word: usize,
    checked_digits: Option<[u8; 32]>,
}

impl XScanList {
    const fn new() -> Self {
        XScanList {
            index: Vec::new(),
            s_off: Vec::new(),
            checked: [0; 256],
            checked_alphabet: 0,
            checked_word: 0,
            checked_digits: None,
        }
    }

    // No NCBI counterpart: the check of LOSAT's listing, kept for the next call.
    /// The digits of `table`'s letters for the listing of word size `W`, or `None` where they do
    /// not fit ([`XScanTable::covers`], [`x_scan_digits`]).
    fn digits<const W: usize>(&mut self, table: &XScanTable<'_>) -> Option<[u8; 32]> {
        if !table.covers::<W>() {
            return None;
        }
        if self.checked_word != W
            || self.checked_alphabet != table.alphabet
            || self.checked != *table.scaled
        {
            self.checked = *table.scaled;
            self.checked_alphabet = table.alphabet;
            self.checked_word = W;
            self.checked_digits = x_scan_digits::<W>(table.scaled, table.alphabet);
        }
        self.checked_digits
    }
}

thread_local! {
    // No NCBI counterpart: the scratch of the block lister of this thread (33 KiB).
    static X_SCAN_LIST: RefCell<XScanList> = const { RefCell::new(XScanList::new()) };
}

// No NCBI counterpart: the table's fields the listing reads.
/// What the listing reads of a table: its scaled letters, presence bits and shift, the alphabet's
/// size and its number of cell bounds.
struct XScanTable<'a> {
    scaled: &'a [i32; 256],
    pv: &'a [u32],
    pv_bts: u32,
    alphabet: u32,
    starts: usize,
}

impl<'a> XScanTable<'a> {
    // No NCBI counterpart: reads the table's fields.
    fn new<H: XQueryOffset>(table: &'a XFlatCompressedLookup<H>) -> Self {
        Self {
            scaled: &table.scaled_compress_table_u8,
            pv: &table.pv,
            pv_bts: u32::try_from(table.pv_array_bts)
                .expect("NCBI BLAST compressed PV shift must be non-negative"),
            alphabet: u32::try_from(table.compressed_alphabet_size)
                .expect("NCBI BLAST compressed alphabet size must be non-negative"),
            starts: table.starts.len(),
        }
    }

    // No NCBI counterpart: the range of LOSAT's listing; it changes no value NCBI computes.
    /// Whether the table's sizes fit the listing of word size `W`: an alphabet of 2 to 15 letters
    /// (digits below 16, weights of `maddubs`), and presence bits and cell bounds for every index
    /// below `A^W` (the loads and the cell reads take any such index).
    fn covers<const W: usize>(&self) -> bool {
        if !(2..=15).contains(&self.alphabet) || self.pv_bts > 31 {
            return false;
        }
        let indexes = u64::from(self.alphabet).pow(W as u32);
        (self.pv.len() as u64) << self.pv_bts >= indexes && self.starts as u64 > indexes
    }

    // No NCBI counterpart: the range of LOSAT's listing (uncached; the tests').
    /// The digits for the listing of word size `W` where the table fits them.
    #[cfg(test)]
    fn vector_digits<const W: usize>(&self) -> Option<[u8; 32]> {
        if self.covers::<W>() {
            x_scan_digits::<W>(self.scaled, self.alphabet)
        } else {
            None
        }
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:1337-1347
/// The digit of each code below 32 (its scaled letter over `A^(W - 1)`), or `0xFF` for a code
/// outside the alphabet, where the listing reads the letters as NCBI's scan does: the scaled
/// letters of the codes below 32 are -1 or a digit below `A` times `A^(W - 1)`, and those of the
/// codes from 32 are -1 (the listing marks those codes as outside the alphabet); else `None`.
fn x_scan_digits<const W: usize>(scaled: &[i32; 256], alphabet: u32) -> Option<[u8; 32]> {
    let a = i64::from(alphabet);
    let scale = a.pow(W as u32 - 1);
    // The codes from 32: all negative when the AND of them is.
    if scaled[32..].iter().fold(-1i32, |all, &c| all & c) >= 0 {
        return None;
    }
    let mut digits = [0xFFu8; 32];
    for (digit, &c) in digits.iter_mut().zip(&scaled[..32]) {
        if c >= 0 {
            let c = i64::from(c);
            if c % scale != 0 || c / scale >= a {
                return None;
            }
            *digit = (c / scale) as u8;
        }
    }
    Some(digits)
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:274-341
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:859-909
// NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_lookup.h:55-57 (PV_TEST)
/// The listing: the starts `0..n` of `letters` (`n + W - 1` letters, the first at subject offset
/// `b0`) whose `W` letters are in the alphabet and whose index has its presence bit, in order:
/// their indexes in `index`, their subject offsets in `s_off`; returns their number. Eight starts
/// a step.
/// A step loads the 16 letters from its first start (from a copy with zeros past `letters` where
/// fewer than 16 are left, so no load reads past `letters`), maps them to digits (`digits`, two
/// `pshufb` halves; `0xFF` or a code from 32 marks a letter outside the alphabet), and forms each
/// start's index (the sum of its digits, each times `A` to the power of its place): `maddubs` adds
/// each digit and `A` times the next one at even and odd starts (a pair); the first four digits are
/// a start's pair plus `A^2` times the pair two starts on (below `A^4 <= 50,625`, in 16 bits); the
/// digits from the fifth are one number (the fifth digit; the pair four starts on; that pair plus
/// `A^2` times the seventh digit), times `A^4` and added in 32 bits.
/// A start is skipped when a letter of its word is outside the alphabet (the letters' mask moved by
/// 0 to `W - 1`), the digits of such letters clamped to `A - 1` so that every index is below `A^W`.
/// The presence bits are read by eight loads; the starts with their bit are compacted in order
/// (`X_MASK_POS` of `x_scan_byte_vector.rs`, `vpermd`) and stored with one store each for the
/// indexes and the offsets, and the list's end moves by the mask's population count.
///
/// # Safety
///
/// The CPU has AVX2 and POPCNT, and `digits` is `x_scan_digits::<W>` of `table`'s letters where
/// [`XScanTable::covers`] holds (the loads read the presence bits of indexes below `A^W` without
/// bounds checks).
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2,popcnt")]
unsafe fn x_list_avx2<const W: usize>(
    table: &XScanTable<'_>,
    digits: &[u8; 32],
    letters: &[u8],
    b0: u32,
    index: &mut [u32],
    s_off: &mut [u32],
) -> usize {
    use std::arch::x86_64::*;
    const { assert!(matches!(W, 5..=7)) };
    let n = letters.len() + 1 - W;
    // Each step stores eight entries at the list's end, at most n - 1 + 8.
    assert!(n <= X_SCAN_BLOCK && index.len() >= n + 8 && s_off.len() >= n + 8);
    debug_assert!(table.covers::<W>());
    let a = table.alphabet as i32;
    // SAFETY: two 16-byte halves of the 32 digits.
    let lo = unsafe { _mm_loadu_si128(digits.as_ptr().cast()) };
    let hi = unsafe { _mm_loadu_si128(digits.as_ptr().add(16).cast()) };
    let weights = _mm_set1_epi16(((a << 8) | 1) as i16);
    let a2 = _mm_set1_epi16((a * a) as i16);
    let a4 = _mm256_set1_epi32(a * a * a * a);
    let top = _mm_set1_epi8((a - 1) as i8);
    let lanes = _mm256_setr_epi32(0, 1, 2, 3, 4, 5, 6, 7);
    let pv = table.pv.as_ptr();
    let mut listed = 0usize;
    let mut k = 0usize;
    while k < n {
        // The last steps of `letters` read a copy: no load past `letters` (the subject's letters
        // past its end are read as 0, as `scan_subject` reads them; the starts they reach are past
        // `n`, outside `live`).
        let input = if k + 16 <= letters.len() {
            // SAFETY: 16 letters from k are in `letters`.
            unsafe { _mm_loadu_si128(letters.as_ptr().add(k).cast()) }
        } else {
            let mut tail = [0u8; 16];
            tail[..letters.len() - k].copy_from_slice(&letters[k..]);
            // SAFETY: the copy has 16 bytes.
            unsafe { _mm_loadu_si128(tail.as_ptr().cast()) }
        };
        let mapped = _mm_blendv_epi8(
            _mm_shuffle_epi8(lo, input),
            _mm_shuffle_epi8(hi, input),
            _mm_cmpgt_epi8(input, _mm_set1_epi8(15)),
        );
        // A code from 128 has its high bit (pshufb gave 0), one from 32 to 127 the compare's.
        let outside = _mm_or_si128(input, _mm_cmpgt_epi8(input, _mm_set1_epi8(31)));
        let bad = _mm_movemask_epi8(_mm_or_si128(mapped, outside)) as u32;
        let mut skip = bad;
        for j in 1..W {
            skip |= bad >> j;
        }
        let d = _mm_min_epu8(mapped, top);
        let p = _mm_maddubs_epi16(d, weights);
        let q = _mm_maddubs_epi16(_mm_srli_si128::<1>(d), weights);
        let pair0 = _mm_unpacklo_epi16(p, q);
        let pair2 = _mm_unpacklo_epi16(_mm_srli_si128::<2>(p), _mm_srli_si128::<2>(q));
        let four = _mm_add_epi16(pair0, _mm_mullo_epi16(pair2, a2));
        let high = if W == 5 {
            _mm256_cvtepu8_epi32(_mm_srli_si128::<4>(d))
        } else {
            let pair4 = _mm_unpacklo_epi16(_mm_srli_si128::<4>(p), _mm_srli_si128::<4>(q));
            if W == 6 {
                _mm256_cvtepu16_epi32(pair4)
            } else {
                let seventh = _mm_cvtepu8_epi16(_mm_srli_si128::<6>(d));
                _mm256_cvtepu16_epi32(_mm_add_epi16(pair4, _mm_mullo_epi16(seventh, a2)))
            }
        };
        let ix = _mm256_add_epi32(_mm256_cvtepu16_epi32(four), _mm256_mullo_epi32(high, a4));
        let mut each = [0u32; 8];
        // SAFETY: the array has eight u32.
        unsafe { _mm256_storeu_si256(each.as_mut_ptr().cast(), ix) };
        let mut bits = 0u32;
        for (j, &i) in each.iter().enumerate() {
            // SAFETY: every index is below A^W, whose presence words `pv` holds (covers).
            let word = unsafe { *pv.add((i >> table.pv_bts) as usize) };
            bits |= ((word >> (i & PV_ARRAY_MASK as u32)) & 1) << j;
        }
        let live = if n - k >= 8 {
            0xFF
        } else {
            (1u32 << (n - k)) - 1
        };
        let mask = bits & !skip & live;
        // SAFETY: a mask has eight bits; each row has eight bytes (asserted at `X_LIST_STEP`).
        let row = unsafe { _mm_loadl_epi64(X_MASK_POS.0[mask as usize].as_ptr().cast()) };
        let order = _mm256_cvtepu8_epi32(row);
        let offsets = _mm256_add_epi32(_mm256_set1_epi32((b0 + k as u32) as i32), lanes);
        // SAFETY: listed <= k < n, and the lists have n + 8 places (asserted). The entries past
        // `listed` are written but never read: the copy reads `listed` entries.
        unsafe {
            _mm256_storeu_si256(
                index.as_mut_ptr().add(listed).cast(),
                _mm256_permutevar8x32_epi32(ix, order),
            );
            _mm256_storeu_si256(
                s_off.as_mut_ptr().add(listed).cast(),
                _mm256_permutevar8x32_epi32(offsets, order),
            );
        }
        listed += mask.count_ones() as usize;
        k += 8;
    }
    listed
}

#[cfg(target_arch = "x86_64")]
use x_list_avx2 as x_list;

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:274-341
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:859-909
// NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_lookup.h:55-57 (PV_TEST)
/// `x_list_avx2`'s listing with NEON: the same arguments, starts and entries; sixteen starts a
/// step.
/// First the letters' digits (two-register `tbx`; `0xFF` or a code from 32 marks a letter outside
/// the alphabet), clamped to `A - 1`, and those marks go to two arrays, with a step of marks past
/// the letters: a step's loads need no tail case, and a start past `n` has a marked letter. A step
/// loads both arrays at each place of a word: the OR of the marks is the starts to skip, and a
/// start's index is formed as in `x_list_avx2`, its pairs of digits in 8 bits
/// (`A * A <= 225`). The step's indexes go to `index` at their starts' places, the presence bits are
/// read by sixteen loads, and the offsets of the starts with their bit are compacted into `s_off`
/// (`X_MASK_POS`, two halves). Last, each listed start's index moves to its place in the list, read
/// at or after the place written.
///
/// # Safety
///
/// `digits` is `x_scan_digits::<W>` of `table`'s letters where [`XScanTable::covers`] holds (the
/// loads read the presence bits of indexes below `A^W` without bounds checks). Every aarch64 CPU
/// has NEON.
#[cfg(target_arch = "aarch64")]
unsafe fn x_list_neon<const W: usize>(
    table: &XScanTable<'_>,
    digits: &[u8; 32],
    letters: &[u8],
    b0: u32,
    index: &mut [u32],
    s_off: &mut [u32],
) -> usize {
    use crate::algorithm::tblastx::x_scan_byte::vector::step_bits;
    use std::arch::aarch64::*;
    use std::mem::MaybeUninit;
    const { assert!(matches!(W, 5..=7)) };
    /// Starts a step.
    const STEP: usize = 16;
    /// The letters of a block in whole steps, and one step past them.
    const ROOM: usize = (X_SCAN_BLOCK + 6).next_multiple_of(STEP) + STEP;
    let n = letters.len() + 1 - W;
    // Each step stores its indexes at its starts and eight offsets at the list's end, twice.
    let places = n.next_multiple_of(STEP);
    assert!(n <= X_SCAN_BLOCK && index.len() >= places && s_off.len() >= places);
    debug_assert!(table.covers::<W>());
    let a = table.alphabet;
    let mut digit = [MaybeUninit::<u8>::uninit(); ROOM];
    let mut mark = [MaybeUninit::<u8>::uninit(); ROOM];
    let (digit, mark) = (
        digit.as_mut_ptr().cast::<u8>(),
        mark.as_mut_ptr().cast::<u8>(),
    );
    // SAFETY: 32 digits; each load of `letters` reads 16 letters of it or of a copy; the two arrays
    // are written from 0 to the letters' whole steps and one step on, at most ROOM.
    unsafe {
        let map = vld1q_u8_x2(digits.as_ptr());
        let outside = vdupq_n_u8(0xFF);
        let top = vdupq_n_u8((a - 1) as u8);
        let mut k = 0usize;
        while k < letters.len() {
            let input = if k + STEP <= letters.len() {
                vld1q_u8(letters.as_ptr().add(k))
            } else {
                let mut tail = [0xFFu8; STEP];
                tail[..letters.len() - k].copy_from_slice(&letters[k..]);
                vld1q_u8(tail.as_ptr())
            };
            // `tbx`: a code from 32 keeps 0xFF.
            let mapped = vqtbx2q_u8(outside, map, input);
            vst1q_u8(mark.add(k), vcgtq_u8(mapped, top));
            vst1q_u8(digit.add(k), vminq_u8(mapped, top));
            k += STEP;
        }
        vst1q_u8(mark.add(k), outside);
        vst1q_u8(digit.add(k), top);
    }
    let bts = table.pv_bts;
    let pv = table.pv.as_ptr();
    let mut listed = 0usize;
    // SAFETY: a step's loads end at `k + W - 1 + 16 <= places + W - 1`, at most 15 past the letters
    // (`n + W - 1`), and at least 16 past them are written above; its indexes are below A^W, whose
    // presence words `pv` holds (covers); its stores end at `k + 16 <= places` (`listed <= k`, then
    // `<= k + 8`); a mask's half has eight bits.
    unsafe {
        let weight = vdupq_n_u8(a as u8);
        let a2 = vdupq_n_u8((a * a) as u8);
        let a4 = vdupq_n_u16((a * a * a * a) as u16);
        let place = vld1q_u8([1u8, 2, 4, 8, 16, 32, 64, 128, 1, 2, 4, 8, 16, 32, 64, 128].as_ptr());
        let mut k = 0usize;
        while k < n {
            let mut skip = vld1q_u8(mark.add(k));
            for j in 1..W {
                skip = vorrq_u8(skip, vld1q_u8(mark.add(k + j)));
            }
            let live = vbicq_u8(place, skip);
            let live = vpaddq_u8(live, live);
            let live = vpaddq_u8(live, live);
            let live = vpaddq_u8(live, live);
            let live = u32::from(vgetq_lane_u16::<0>(vreinterpretq_u16_u8(live)));
            let at = |j: usize| vld1q_u8(digit.add(k + j));
            let pair0 = vmlaq_u8(at(0), at(1), weight);
            let pair2 = vmlaq_u8(at(2), at(3), weight);
            let four0 = vmlal_u8(
                vmovl_u8(vget_low_u8(pair0)),
                vget_low_u8(pair2),
                vget_low_u8(a2),
            );
            let four1 = vmlal_high_u8(vmovl_high_u8(pair0), pair2, a2);
            let fifth = if W == 5 {
                at(4)
            } else {
                vmlaq_u8(at(4), at(5), weight)
            };
            let (mut high0, mut high1) = (vmovl_u8(vget_low_u8(fifth)), vmovl_high_u8(fifth));
            if W == 7 {
                let seventh = at(6);
                high0 = vmlal_u8(high0, vget_low_u8(seventh), vget_low_u8(a2));
                high1 = vmlal_high_u8(high1, seventh, a2);
            }
            let step = index.as_mut_ptr().add(k);
            for (j, four, high) in [(0, four0, high0), (8, four1, high1)] {
                let low = vmlal_u16(
                    vmovl_u16(vget_low_u16(four)),
                    vget_low_u16(high),
                    vget_low_u16(a4),
                );
                vst1q_u32(step.add(j), low);
                vst1q_u32(
                    step.add(j + 4),
                    vmlal_high_u16(vmovl_high_u16(four), high, a4),
                );
            }
            let mut bits = 0u32;
            for j in 0..STEP {
                let i = *step.add(j);
                let word = *pv.add((i >> bts) as usize);
                bits = (bits >> 1) | ((word >> (i & PV_ARRAY_MASK as u32)) << 31);
            }
            let mask = ((bits >> 16) & live) as usize;
            for (j, half) in [(0, mask & 0xFF), (8, mask >> 8)] {
                let row = vmovl_u8(vld1_u8(X_MASK_POS.0[half].as_ptr()));
                let first = vdupq_n_u32(b0 + (k + j) as u32);
                let out = s_off.as_mut_ptr().add(listed);
                vst1q_u32(out, vaddw_u16(first, vget_low_u16(row)));
                vst1q_u32(out.add(4), vaddw_high_u16(first, row));
                listed += step_bits(half);
            }
            k += STEP;
        }
    }
    for (j, &s) in s_off[..listed].iter().enumerate() {
        index[j] = index[(s - b0) as usize];
    }
    listed
}

#[cfg(target_arch = "aarch64")]
use x_list_neon as x_list;

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:274-341
/// The listing of the AVX2 form with 128-bit lanes: the same digits, marks and indexes (`d + A` times
/// the next digit by widening multiplies where the AVX2 form has `maddubs`). The starts are not
/// compacted by a shuffle: each of the eight is written at the list's end, which its presence bit
/// moves on (as fast as byte shuffles through a table, measured, and without one).
///
/// # Safety
///
/// `digits` is `x_scan_digits::<W>` of `table`'s letters where [`XScanTable::covers`] holds (the
/// loads read the presence bits of indexes below `A^W` without bounds checks).
#[cfg(all(target_arch = "wasm32", target_feature = "simd128"))]
unsafe fn x_list_8<const W: usize>(
    table: &XScanTable<'_>,
    digits: &[u8; 32],
    letters: &[u8],
    b0: u32,
    index: &mut [u32],
    s_off: &mut [u32],
) -> usize {
    use std::arch::wasm32::*;
    const { assert!(matches!(W, 5..=7)) };
    let n = letters.len() + 1 - W;
    // Each start is written at the list's end, at most n - 1 + 7.
    assert!(n <= X_SCAN_BLOCK && index.len() >= n + 8 && s_off.len() >= n + 8);
    debug_assert!(table.covers::<W>());
    let a = table.alphabet;
    // SAFETY: two 16-byte halves of the 32 digits.
    let (lo, hi) = unsafe {
        (
            v128_load(digits.as_ptr().cast()),
            v128_load(digits.as_ptr().add(16).cast()),
        )
    };
    let a1 = u16x8_splat(a as u16);
    let a2 = u16x8_splat((a * a) as u16);
    let a4 = u16x8_splat((a * a * a * a) as u16);
    let top = u8x16_splat((a - 1) as u8);
    let pv = table.pv.as_ptr();
    let mut listed = 0usize;
    let mut k = 0usize;
    while k < n {
        // The last steps read a copy, as in the AVX2 form.
        let input = if k + 16 <= letters.len() {
            // SAFETY: 16 letters from k are in `letters`.
            unsafe { v128_load(letters.as_ptr().add(k).cast()) }
        } else {
            let mut tail = [0u8; 16];
            tail[..letters.len() - k].copy_from_slice(&letters[k..]);
            // SAFETY: the copy has 16 bytes.
            unsafe { v128_load(tail.as_ptr().cast()) }
        };
        // A code from 32 reads 0 in both halves; the compare marks it.
        let mapped = v128_or(
            u8x16_swizzle(lo, input),
            u8x16_swizzle(hi, v128_xor(input, u8x16_splat(16))),
        );
        let bad = u32::from(u8x16_bitmask(v128_or(
            mapped,
            u8x16_gt(input, u8x16_splat(31)),
        )));
        let mut skip = bad;
        for j in 1..W {
            skip |= bad >> j;
        }
        let d = u8x16_min(mapped, top);
        let next = u8x16_shuffle::<1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 15>(d, d);
        let pair0 = u16x8_add(
            u16x8_extend_low_u8x16(d),
            u16x8_mul(u16x8_extend_low_u8x16(next), a1),
        );
        let pair8 = u16x8_add(
            u16x8_extend_high_u8x16(d),
            u16x8_mul(u16x8_extend_high_u8x16(next), a1),
        );
        let pair2 = u16x8_shuffle::<2, 3, 4, 5, 6, 7, 8, 9>(pair0, pair8);
        let four = u16x8_add(pair0, u16x8_mul(pair2, a2));
        let high = if W == 5 {
            u16x8_extend_low_u8x16(u32x4_shuffle::<1, 2, 3, 3>(d, d))
        } else {
            let pair4 = u16x8_shuffle::<4, 5, 6, 7, 8, 9, 10, 11>(pair0, pair8);
            if W == 6 {
                pair4
            } else {
                let seventh = u16x8_extend_low_u8x16(u16x8_shuffle::<3, 4, 5, 6, 7, 7, 7, 7>(d, d));
                u16x8_add(pair4, u16x8_mul(seventh, a2))
            }
        };
        let ix0 = u32x4_add(
            u32x4_extend_low_u16x8(four),
            u32x4_extmul_low_u16x8(high, a4),
        );
        let ix4 = u32x4_add(
            u32x4_extend_high_u16x8(four),
            u32x4_extmul_high_u16x8(high, a4),
        );
        let bit = |i: u32| -> u32 {
            // SAFETY: every index is below A^W, whose presence words `pv` holds (covers).
            let word = unsafe { *pv.add((i >> table.pv_bts) as usize) };
            (word >> (i & PV_ARRAY_MASK as u32)) & 1
        };
        let each = [
            u32x4_extract_lane::<0>(ix0),
            u32x4_extract_lane::<1>(ix0),
            u32x4_extract_lane::<2>(ix0),
            u32x4_extract_lane::<3>(ix0),
            u32x4_extract_lane::<0>(ix4),
            u32x4_extract_lane::<1>(ix4),
            u32x4_extract_lane::<2>(ix4),
            u32x4_extract_lane::<3>(ix4),
        ];
        let live = if n - k >= 8 {
            0xFF
        } else {
            (1u32 << (n - k)) - 1
        };
        let at = b0 + k as u32;
        let good = !skip & live;
        for (j, i) in each.into_iter().enumerate() {
            // SAFETY: listed <= k + j < n + 8, the lists' places (asserted).
            unsafe {
                *index.get_unchecked_mut(listed) = i;
                *s_off.get_unchecked_mut(listed) = at + j as u32;
            }
            listed += (bit(i) & (good >> j)) as usize;
        }
        k += 8;
    }
    listed
}

/// Probe (exp/spd-tbn-cwprobe2): sixteen starts a step, as `x_list_neon`; ARM 3: the list by masks and
/// a move of the indexes after the block; ARM 4: each start written at the list's end.
///
/// # Safety
/// As `x_list_8`.
#[cfg(all(target_arch = "wasm32", target_feature = "simd128"))]
unsafe fn x_list_16<const W: usize>(
    table: &XScanTable<'_>,
    digits: &[u8; 32],
    letters: &[u8],
    b0: u32,
    index: &mut [u32],
    s_off: &mut [u32],
) -> usize {
    use std::arch::wasm32::*;
    use std::mem::MaybeUninit;
    const { assert!(matches!(W, 5..=7)) };
    const STEP: usize = 16;
    const ROOM: usize = (X_SCAN_BLOCK + 6).next_multiple_of(STEP) + STEP;
    let n = letters.len() + 1 - W;
    let places = n.next_multiple_of(STEP);
    assert!(n <= X_SCAN_BLOCK && index.len() >= places && s_off.len() >= places);
    debug_assert!(table.covers::<W>());
    let a = table.alphabet;
    let mut digit = [MaybeUninit::<u8>::uninit(); ROOM];
    let mut mark = [MaybeUninit::<u8>::uninit(); ROOM];
    let mut pair = [MaybeUninit::<u8>::uninit(); ROOM];
    let (digit, mark, pair) = (
        digit.as_mut_ptr().cast::<u8>(),
        mark.as_mut_ptr().cast::<u8>(),
        pair.as_mut_ptr().cast::<u8>(),
    );
    let bts = table.pv_bts;
    let pv = table.pv.as_ptr();
    let mut listed = 0usize;
    // SAFETY: as `x_list_neon`: the arrays are written to the letters' whole steps and one on; the
    // pairs to the last whole step (each reads one digit past it).
    unsafe {
        let lo = v128_load(digits.as_ptr().cast());
        let hi = v128_load(digits.as_ptr().add(16).cast());
        let top = u8x16_splat((a - 1) as u8);
        let mut k = 0usize;
        while k < letters.len() {
            let input = if k + STEP <= letters.len() {
                v128_load(letters.as_ptr().add(k).cast())
            } else {
                let mut tail = [0xFFu8; STEP];
                tail[..letters.len() - k].copy_from_slice(&letters[k..]);
                v128_load(tail.as_ptr().cast())
            };
            let mapped = v128_or(
                u8x16_swizzle(lo, input),
                u8x16_swizzle(hi, v128_xor(input, u8x16_splat(16))),
            );
            let outside = u8x16_gt(input, u8x16_splat(31));
            v128_store(mark.add(k).cast(), v128_or(u8x16_gt(mapped, top), outside));
            v128_store(digit.add(k).cast(), u8x16_min(mapped, top));
            k += STEP;
        }
        v128_store(mark.add(k).cast(), u8x16_splat(0xFF));
        v128_store(digit.add(k).cast(), top);
        let a1 = u8x16_splat(a as u8);
        let a2 = u8x16_splat((a * a) as u8);
        let a4 = u16x8_splat((a * a * a * a) as u16);
        let mut j = 0usize;
        while j < k {
            let (d, next) = (
                v128_load(digit.add(j).cast()),
                v128_load(digit.add(j + 1).cast()),
            );
            let low = u16x8_add(u16x8_extend_low_u8x16(d), u16x8_extmul_low_u8x16(next, a1));
            let high = u16x8_add(
                u16x8_extend_high_u8x16(d),
                u16x8_extmul_high_u8x16(next, a1),
            );
            v128_store(pair.add(j).cast(), u8x16_narrow_i16x8(low, high));
            j += STEP;
        }
        v128_store(pair.add(k).cast(), top);
        let mut k = 0usize;
        while k < n {
            let mut skip = v128_load(mark.add(k).cast());
            for j in 1..W {
                skip = v128_or(skip, v128_load(mark.add(k + j).cast()));
            }
            let live = !u32::from(u8x16_bitmask(skip)) & 0xFFFF;
            let pair0 = v128_load(pair.add(k).cast());
            let pair2 = v128_load(pair.add(k + 2).cast());
            let four0 = u16x8_add(
                u16x8_extend_low_u8x16(pair0),
                u16x8_extmul_low_u8x16(pair2, a2),
            );
            let four1 = u16x8_add(
                u16x8_extend_high_u8x16(pair0),
                u16x8_extmul_high_u8x16(pair2, a2),
            );
            let fifth = if W == 5 {
                v128_load(digit.add(k + 4).cast())
            } else {
                v128_load(pair.add(k + 4).cast())
            };
            let (mut high0, mut high1) = (
                u16x8_extend_low_u8x16(fifth),
                u16x8_extend_high_u8x16(fifth),
            );
            if W == 7 {
                let seventh = v128_load(digit.add(k + 6).cast());
                high0 = u16x8_add(high0, u16x8_extmul_low_u8x16(seventh, a2));
                high1 = u16x8_add(high1, u16x8_extmul_high_u8x16(seventh, a2));
            }
            let mut here = [0u32; STEP];
            let step = if X_CW_ARM == 3 {
                index.as_mut_ptr().add(k)
            } else {
                here.as_mut_ptr()
            };
            for (j, four, high) in [(0, four0, high0), (8, four1, high1)] {
                v128_store(
                    step.add(j).cast(),
                    u32x4_add(
                        u32x4_extend_low_u16x8(four),
                        u32x4_extmul_low_u16x8(high, a4),
                    ),
                );
                v128_store(
                    step.add(j + 4).cast(),
                    u32x4_add(
                        u32x4_extend_high_u16x8(four),
                        u32x4_extmul_high_u16x8(high, a4),
                    ),
                );
            }
            let at = b0 + k as u32;
            if X_CW_ARM == 3 {
                let mut bits = 0u32;
                for j in 0..STEP {
                    let i = *step.add(j);
                    let word = *pv.add((i >> bts) as usize);
                    bits = (bits >> 1) | ((word >> (i & PV_ARRAY_MASK as u32)) << 31);
                }
                let mask = ((bits >> 16) & live) as usize;
                for (j, half) in [(0, mask & 0xFF), (8, mask >> 8)] {
                    let row = u16x8_load_extend_u8x8(X_MASK_POS.0[half].as_ptr().cast());
                    let first = u32x4_splat(at + j);
                    let out = s_off.as_mut_ptr().add(listed);
                    v128_store(out.cast(), u32x4_add(first, u32x4_extend_low_u16x8(row)));
                    v128_store(
                        out.add(4).cast(),
                        u32x4_add(first, u32x4_extend_high_u16x8(row)),
                    );
                    listed += half.count_ones() as usize;
                }
            } else {
                for j in 0..STEP {
                    let i = *step.add(j);
                    let word = *pv.add((i >> bts) as usize);
                    *index.get_unchecked_mut(listed) = i;
                    *s_off.get_unchecked_mut(listed) = at + j as u32;
                    listed += ((word >> (i & PV_ARRAY_MASK as u32)) & (live >> j) & 1) as usize;
                }
            }
            k += STEP;
        }
    }
    if X_CW_ARM == 3 {
        for (j, &s) in s_off[..listed].iter().enumerate() {
            index[j] = index[(s - b0) as usize];
        }
    }
    listed
}

/// Probe arm: 2 = `x_list_8`, 3 and 4 = `x_list_16`.
#[cfg(all(target_arch = "wasm32", target_feature = "simd128"))]
const X_CW_ARM: u8 = match option_env!("LOSAT_CW_BUILD") {
    Some(arm) => arm.as_bytes()[0] - b'0',
    None => 3,
};

/// Probe: the arm's lister.
///
/// # Safety
/// As `x_list_8`.
#[cfg(all(target_arch = "wasm32", target_feature = "simd128"))]
unsafe fn x_list<const W: usize>(
    table: &XScanTable<'_>,
    digits: &[u8; 32],
    letters: &[u8],
    b0: u32,
    index: &mut [u32],
    s_off: &mut [u32],
) -> usize {
    // SAFETY: the caller's.
    unsafe {
        if X_CW_ARM == 2 {
            x_list_8::<W>(table, digits, letters, b0, index, s_off)
        } else {
            x_list_16::<W>(table, digits, letters, b0, index, s_off)
        }
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:496-500
/// The `len` letters of `subject` from `from`, read as 0 past its end (`scan_subject`'s padded
/// word), in `padded` where they pass it.
fn x_block_letters<'a>(
    subject: &'a [u8],
    from: usize,
    len: usize,
    padded: &'a mut Vec<u8>,
) -> &'a [u8] {
    if let Some(letters) = subject.get(from..from + len) {
        return letters;
    }
    let available = subject.get(from..).unwrap_or(&[]);
    padded.clear();
    padded.extend_from_slice(available);
    padded.resize(len, 0);
    padded
}

impl<H: XQueryOffset> XFlatCompressedLookup<H> {
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:264-409
    /// The block scan of [`Self::x_scan_by_blocks`], or `None` (nothing read or written) where the
    /// word size is not 5 to 7 (no compressed table has another) or the table's letters do not fit
    /// the listing.
    ///
    /// # Safety
    ///
    /// The CPU has the vector forms (`vector_detected`).
    pub(super) unsafe fn x_scan_blocks(
        &self,
        subject: &[u8],
        seq_ranges: &[(i32, i32)],
        offset_pairs: &mut [OffsetPair],
        array_size: i32,
        s_range: &mut [i32; 3],
    ) -> Option<i32> {
        match self.word_length {
            // SAFETY: the caller's (the vector forms), here and in the next two arms.
            5 => unsafe {
                self.x_scan_blocks_of::<5>(subject, seq_ranges, offset_pairs, array_size, s_range)
            },
            // SAFETY: as above.
            6 => unsafe {
                self.x_scan_blocks_of::<6>(subject, seq_ranges, offset_pairs, array_size, s_range)
            },
            // SAFETY: as above.
            7 => unsafe {
                self.x_scan_blocks_of::<7>(subject, seq_ranges, offset_pairs, array_size, s_range)
            },
            _ => None,
        }
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:264-409
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/masksubj.inl:43-58
    /// [`Self::x_scan_blocks`] of word size `W`: `scan_subject`'s ranges
    /// (`determine_compressed_scanning_offsets`), each range's starts in blocks, each block listed
    /// and then its cells copied with `scan_subject`'s copy, `x_copy_cell` (the cache hints of
    /// `for_each_cell`, `X_STARTS_AHEAD` and `X_HITS_AHEAD` cells ahead). Not inlined: its loops
    /// are code of their own, whichever way the caller branches.
    ///
    /// # Safety
    ///
    /// The CPU has the vector forms (`vector_detected`).
    #[inline(never)]
    unsafe fn x_scan_blocks_of<const W: usize>(
        &self,
        subject: &[u8],
        seq_ranges: &[(i32, i32)],
        offset_pairs: &mut [OffsetPair],
        array_size: i32,
        s_range: &mut [i32; 3],
    ) -> Option<i32> {
        let table = XScanTable::new(self);
        X_SCAN_LIST.with(|scratch| {
            let mut scratch = scratch.borrow_mut();
            let digits = scratch.digits::<W>(&table)?;
            let XScanList { index, s_off, .. } = &mut *scratch;
            if index.len() < X_SCAN_ROOM {
                index.resize(X_SCAN_ROOM, 0);
                s_off.resize(X_SCAN_ROOM, 0);
            }
            let mut padded = Vec::new();
            let mut totalhits = 0i32;
            while determine_compressed_scanning_offsets(seq_ranges, W as i32, W as i32, s_range) {
                let s_first = usize::try_from(s_range[1])
                    .expect("NCBI BLAST compressed scan start must be non-negative");
                let s_last = usize::try_from(s_range[2])
                    .expect("NCBI BLAST compressed scan end must be non-negative");
                let mut b0 = s_first;
                while b0 <= s_last {
                    let b1 = s_last.min(b0 + X_SCAN_BLOCK - 1);
                    let letters = x_block_letters(subject, b0, b1 + W - b0, &mut padded);
                    let first = u32::try_from(b0).expect("NCBI BLAST subject offset fits Uint4");
                    // SAFETY: the CPU has the vector forms (the caller's), and `digits` is the
                    // table's (XScanList::digits: covers, x_scan_digits).
                    let listed =
                        unsafe { x_list::<W>(&table, &digits, letters, first, index, s_off) };
                    index[listed..listed + X_STARTS_AHEAD].fill(0);
                    let starts = &self.starts;
                    for (window, &s) in index[..listed + X_STARTS_AHEAD]
                        .windows(X_STARTS_AHEAD + 1)
                        .zip(&s_off[..listed])
                    {
                        // Cache hints only (as in `for_each_cell`).
                        prefetch(
                            starts
                                .as_ptr()
                                .wrapping_add(window[X_STARTS_AHEAD] as usize),
                        );
                        let later = starts[window[X_HITS_AHEAD] as usize] as usize;
                        prefetch(self.hits.as_ptr().wrapping_add(later));
                        if !x_copy_cell(
                            self.cell(window[0] as usize),
                            s as usize,
                            offset_pairs,
                            array_size,
                            &mut totalhits,
                            s_range,
                        ) {
                            return Some(totalhits);
                        }
                    }
                    b0 = b1 + 1;
                }
                s_range[1] = i32::try_from(s_last + 1)
                    .expect("NCBI BLAST compressed subject offset fits Int4");
            }
            Some(totalhits)
        })
    }
}

#[cfg(test)]
#[path = "x_clut_scan_tests.rs"]
pub(crate) mod tests;
