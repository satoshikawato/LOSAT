//! EXPERIMENT (LOSAT_X_CLUTBLOCK; class platform): the scan of the flat compressed tables of word
//! sizes 5 to 7 (`-task tblastn-fast`, `-task blastx-fast`, `-word_size` 5 to 7 of tblastn and
//! blastx) by blocks, [`XFlatCompressedLookup::x_scan_by_blocks`]: the arguments of
//! `XFlatCompressedLookup::scan_subject`, the same pairs in the same order, the same return value
//! and the same `s_range` on every call, so both callers (tblastn's `x_scan_compressed_call`,
//! blastx's `x_compressed_scan`) and every consumer of the pairs stay as they are. It runs on
//! x86-64 CPUs with AVX2 and POPCNT; `LOSAT_X_CLUTBLOCK=0`, other CPUs, aarch64 and WebAssembly
//! run `scan_subject` (a CPU choice between two forms of one list, as `LOSAT_X_LISTSTEP`'s).
//! blastp-fast's scans of the same tables do not call it. With `LOSAT_X_STATS` set, `main` prints
//! `[X_STATS] CLUTBLOCK calls= by_blocks=` at exit (`x_clutblock_print_summary`).
//!
//! The block lister. A range's word starts are cut into blocks of `X_SCAN_BLOCK` starts. For a
//! block it lists, in order, each start whose word's letters are all in the compressed alphabet
//! and whose index has its presence bit, with the index and the subject offset, eight starts a
//! step ([`x_list_avx2`]); then it copies each listed cell's hits with `scan_subject`'s copy
//! (`x_copy_cell`): a cell of `numhits` hits is copied whole when
//! `numhits <= array_size - totalhits`, else the call stops with `s_range[1]` at that start, and
//! the next call lists again from there (at most one block listed twice).
//!
//! Byte identity. NCBI's scan (blast_aascan.c:264-409) tests a start's presence bit only when its
//! word's `W` letters are all in the alphabet: a letter outside it sets the preshift to 0 and steps
//! over the `W - 1` next starts while it rolls the index in again (`skip`), and a letter outside it
//! met there restarts that count; so the starts it tests are those whose `W` letters are all in the
//! alphabet, in order, and the index it tests is the sum of the word's digits, each times the
//! alphabet's size `A` to the power of its place (the first letter's place 0): the reciprocal
//! divisions are exact below `A^W` (lib test
//! `the_scan_divisions_are_exact_below_the_indexes_of_each_word_length`: 15 letters below 15^6,
//! 10 below 10^7). Its letters past the subject are read as NULLB (`scan_subject` reads them as
//! 0), as here. The listing forms that sum for eight starts at once from a table of digits made
//! from the table's scaled letters, and lists the starts NCBI's scan tests with their indexes (lib
//! test `the_listing_equals_the_starts_ncbi_tests`); the copy is `scan_subject`'s: the same cells
//! in the same order, the same stop, the same `s_range[1]` (lib test
//! `the_block_scan_equals_scan_subject_on_every_call`).
//!
//! Where the table's letters do not give digits the listing can use ([`XScanTable::covers`],
//! [`x_scan_digits`]; no table of BLOSUM62 or another matrix's compressed alphabets fails them)
//! the call runs `scan_subject`.

use super::*;
#[cfg(any(
    target_arch = "x86_64",
    all(target_arch = "aarch64", target_endian = "little")
))]
use crate::algorithm::tblastx::x_scan_byte::vector::{X_LIST_STEP, X_MASK_POS};
#[cfg(any(
    target_arch = "x86_64",
    all(target_arch = "aarch64", target_endian = "little")
))]
use crate::utils::x_hint::prefetch;
#[cfg(any(
    target_arch = "x86_64",
    all(target_arch = "aarch64", target_endian = "little")
))]
use std::cell::RefCell;

// No NCBI counterpart: LOSAT_X_STATS counters; they do not change any value NCBI computes.
/// The calls of [`XFlatCompressedLookup::x_scan_by_blocks`] (`[0]`, `calls=`) and those of them
/// that ran by blocks (`[1]`, `by_blocks=`), counted once per call with `LOSAT_X_STATS`.
static X_CALLS: [AtomicU64; 2] = [const { AtomicU64::new(0) }; 2];

// No NCBI counterpart: counts for LOSAT_X_STATS; it does not change any value NCBI computes.
/// Counts a call of `x_scan_by_blocks`, `by_blocks` where it ran by blocks, with `LOSAT_X_STATS`.
#[inline(always)]
fn x_count_call(by_blocks: bool) {
    if crate::utils::xstats::on() {
        X_CALLS[0].fetch_add(1, Ordering::Relaxed);
        X_CALLS[1].fetch_add(u64::from(by_blocks), Ordering::Relaxed);
    }
}

/// EXPERIMENT (LOSAT_X_CLUTBLOCK): the `[X_STATS] CLUTBLOCK calls= by_blocks=` line (printed by
/// `main` at exit) with `LOSAT_X_STATS`, when tblastn or blastx scanned a flat compressed table:
/// the scan calls of those tables, and the calls that ran by blocks (all of them where the switch
/// is on and the CPU has AVX2 and POPCNT; none with `LOSAT_X_CLUTBLOCK=0`).
// No NCBI counterpart: prints the counters above; it does not change any value NCBI computes.
pub(crate) fn x_clutblock_print_summary() {
    if std::env::var_os("LOSAT_X_STATS").is_some() {
        let [calls, by_blocks] = X_CALLS.each_ref().map(|c| c.load(Ordering::Relaxed));
        if calls > 0 {
            crate::report::ostream::diag_line!(
                "[X_STATS] CLUTBLOCK calls={calls} by_blocks={by_blocks}"
            );
        }
    }
}

// No NCBI counterpart: reads LOSAT_X_CLUTBLOCK once and the CPU's features; it does not change any
// value NCBI computes.
/// EXPERIMENT (LOSAT_X_CLUTBLOCK): whether the scans of the compressed tables of tblastn and blastx
/// run by blocks (module text): a switch of the strict set, on unless it is `0`, on CPUs with AVX2
/// and POPCNT only (off x86-64 nothing reads it: the callers run `scan_subject`).
#[cfg(any(
    target_arch = "x86_64",
    all(target_arch = "aarch64", target_endian = "little")
))]
fn x_block_scan_on() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| x_block_scan_cpu() && crate::utils::xswitch::on("LOSAT_X_CLUTBLOCK"))
}

// No NCBI counterpart: the CPU's features; they change no value NCBI computes.
/// Whether the CPU runs [`x_list_avx2`]: AVX2 and POPCNT.
#[cfg(any(
    target_arch = "x86_64",
    all(target_arch = "aarch64", target_endian = "little")
))]
fn x_block_scan_cpu() -> bool {
    crate::algorithm::tblastx::x_scan_byte::vector_detected()
}

/// Word starts listed before their cells are copied.
#[cfg(any(
    target_arch = "x86_64",
    all(target_arch = "aarch64", target_endian = "little")
))]
const X_SCAN_BLOCK: usize = 4096;
/// The places of a list: a block's starts, then `X_STARTS_AHEAD` read only as cache hints (written
/// 0); they also hold the eight entries a step stores at the list's end.
#[cfg(any(
    target_arch = "x86_64",
    all(target_arch = "aarch64", target_endian = "little")
))]
const X_SCAN_ROOM: usize = X_SCAN_BLOCK + X_STARTS_AHEAD;
#[cfg(any(
    target_arch = "x86_64",
    all(target_arch = "aarch64", target_endian = "little")
))]
const _: () = assert!(X_STARTS_AHEAD >= 8 && X_HITS_AHEAD <= X_STARTS_AHEAD);
// A row of `X_MASK_POS` has `X_LIST_STEP` bytes: the eight that one `_mm_loadl_epi64` of
// `x_list_avx2` reads.
#[cfg(any(
    target_arch = "x86_64",
    all(target_arch = "aarch64", target_endian = "little")
))]
const _: () = assert!(X_LIST_STEP == 8);

// No NCBI counterpart: the list of a block (the starts NCBI's scan tests); NCBI copies each cell as
// it finds it.
/// A block's list: the listed starts' indexes and subject offsets; and the scaled letters,
/// alphabet's size and word size of the last table checked, with their digits where they fit
/// ([`x_scan_digits`]), so that a call on the same table compares 1 KiB instead of checking 256
/// letters.
#[cfg(any(
    target_arch = "x86_64",
    all(target_arch = "aarch64", target_endian = "little")
))]
struct XScanList {
    index: Vec<u32>,
    s_off: Vec<u32>,
    checked: [i32; 256],
    checked_alphabet: u32,
    checked_word: usize,
    checked_digits: Option<[u8; 32]>,
}

#[cfg(any(
    target_arch = "x86_64",
    all(target_arch = "aarch64", target_endian = "little")
))]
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

#[cfg(any(
    target_arch = "x86_64",
    all(target_arch = "aarch64", target_endian = "little")
))]
thread_local! {
    // No NCBI counterpart: the scratch of the block lister of this thread (33 KiB).
    static X_SCAN_LIST: RefCell<XScanList> = const { RefCell::new(XScanList::new()) };
}

// No NCBI counterpart: the table's fields the listing reads.
/// What the listing reads of a table: its scaled letters, presence bits and shift, the alphabet's
/// size and its number of cell bounds.
#[cfg(any(
    target_arch = "x86_64",
    all(target_arch = "aarch64", target_endian = "little")
))]
struct XScanTable<'a> {
    scaled: &'a [i32; 256],
    pv: &'a [u32],
    pv_bts: u32,
    alphabet: u32,
    starts: usize,
}

#[cfg(any(
    target_arch = "x86_64",
    all(target_arch = "aarch64", target_endian = "little")
))]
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
#[cfg(any(
    target_arch = "x86_64",
    all(target_arch = "aarch64", target_endian = "little")
))]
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
#[cfg(all(target_arch = "aarch64", target_endian = "little"))]
use x_list_neon as x_list;

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:274-341
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:859-909
// NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_lookup.h:55-57 (PV_TEST)
/// [`x_list_avx2`]'s listing with NEON: the same arguments, starts and entries.
///
/// # Safety
///
/// As `x_list_avx2`'s for `digits` and `table`; every aarch64 CPU has NEON.
#[cfg(all(target_arch = "aarch64", target_endian = "little"))]
unsafe fn x_list_neon<const W: usize>(
    table: &XScanTable<'_>,
    digits: &[u8; 32],
    letters: &[u8],
    b0: u32,
    index: &mut [u32],
    s_off: &mut [u32],
) -> usize {
    use std::arch::aarch64::*;
    const { assert!(matches!(W, 5..=7)) };
    let n = letters.len() + 1 - W;
    assert!(n <= X_SCAN_BLOCK && index.len() >= n + 8 && s_off.len() >= n + 8);
    debug_assert!(table.covers::<W>());
    let a = table.alphabet;
    // SAFETY: the loads read whole arrays of their lengths.
    unsafe {
        let digits = vld1q_u8_x2(digits.as_ptr());
        let outside = vdupq_n_u8(0xFF);
        let top = vdupq_n_u8((a - 1) as u8);
        let weight = vdupq_n_u8(a as u8);
        let a2 = vdupq_n_u16((a * a) as u16);
        let a4 = vdupq_n_u16((a * a * a * a) as u16);
        let bit = vld1_u8([1u8, 2, 4, 8, 16, 32, 64, 128].as_ptr());
        let bytes = vreinterpretq_u8_u32(vdupq_n_u32(0x0302_0100));
        let four_bytes = vdupq_n_u8(4);
        let shift = vdupq_n_s32(-(table.pv_bts as i32));
        let pv = table.pv.as_ptr();
        let mut listed = 0usize;
        let mut k = 0usize;
        while k < n {
            let input = if k + 16 <= letters.len() {
                vld1q_u8(letters.as_ptr().add(k))
            } else {
                let mut tail = [0u8; 16];
                tail[..letters.len() - k].copy_from_slice(&letters[k..]);
                vld1q_u8(tail.as_ptr())
            };
            // A code from 32 keeps 0xFF.
            let mapped = vqtbx2q_u8(outside, digits, input);
            let bad = vcgtq_u8(mapped, top);
            let bad = vorrq_u8(bad, vextq_u8::<1>(bad, bad));
            let bad = vorrq_u8(bad, vextq_u8::<2>(bad, bad));
            let skip = match W {
                5 => vorrq_u8(bad, vextq_u8::<1>(bad, bad)),
                6 => vorrq_u8(bad, vextq_u8::<2>(bad, bad)),
                _ => vorrq_u8(bad, vextq_u8::<3>(bad, bad)),
            };
            let live = u32::from(vaddv_u8(vbic_u8(bit, vget_low_u8(skip))));
            let d = vminq_u8(mapped, top);
            let next = vextq_u8::<1>(d, d);
            let p = vmlal_u8(
                vmovl_u8(vget_low_u8(d)),
                vget_low_u8(next),
                vget_low_u8(weight),
            );
            let q = vmlal_high_u8(vmovl_high_u8(d), next, weight);
            let four = vmlaq_u16(p, vextq_u16::<2>(p, q), a2);
            let high = match W {
                5 => vmovl_u8(vget_low_u8(vextq_u8::<4>(d, d))),
                6 => vextq_u16::<4>(p, q),
                _ => vmlaq_u16(
                    vextq_u16::<4>(p, q),
                    vmovl_u8(vget_low_u8(vextq_u8::<6>(d, d))),
                    a2,
                ),
            };
            let ix0 = vmlal_u16(
                vmovl_u16(vget_low_u16(four)),
                vget_low_u16(high),
                vget_low_u16(a4),
            );
            let ix1 = vmlal_high_u16(vmovl_high_u16(four), high, a4);
            let mut each = [0u32; 8];
            let mut place = [0u32; 8];
            vst1q_u32(each.as_mut_ptr(), ix0);
            vst1q_u32(each.as_mut_ptr().add(4), ix1);
            vst1q_u32(place.as_mut_ptr(), vshlq_u32(ix0, shift));
            vst1q_u32(place.as_mut_ptr().add(4), vshlq_u32(ix1, shift));
            let mut bits = 0u32;
            let mut j = 0;
            while j < 8 {
                let word = *pv.add(place[j] as usize);
                bits |= ((word >> (each[j] & PV_ARRAY_MASK as u32)) & 1) << j;
                j += 1;
            }
            if n - k < 8 {
                bits &= (1u32 << (n - k)) - 1;
            }
            let mask = (bits & live) as usize;
            let at = vld1_u8(X_MASK_POS.0[mask].as_ptr());
            let at2 = vcombine_u8(vzip1_u8(at, at), vzip2_u8(at, at));
            let sel0 = vmlaq_u8(bytes, vzip1q_u8(at2, at2), four_bytes);
            let sel1 = vmlaq_u8(bytes, vzip2q_u8(at2, at2), four_bytes);
            let ix = uint8x16x2_t(vreinterpretq_u8_u32(ix0), vreinterpretq_u8_u32(ix1));
            let first = vdupq_n_u32(b0 + k as u32);
            let wide = vmovl_u8(at);
            let (out, off) = (
                index.as_mut_ptr().add(listed),
                s_off.as_mut_ptr().add(listed),
            );
            vst1q_u8(out.cast(), vqtbl2q_u8(ix, sel0));
            vst1q_u8(out.add(4).cast(), vqtbl2q_u8(ix, sel1));
            vst1q_u32(off, vaddw_u16(first, vget_low_u16(wide)));
            vst1q_u32(off.add(4), vaddw_high_u16(first, wide));
            listed += crate::algorithm::tblastx::x_scan_byte::vector::step_bits(mask);
            k += 8;
        }
        listed
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:496-500
/// The `len` letters of `subject` from `from`, read as 0 past its end (`scan_subject`'s padded
/// word), in `padded` where they pass it.
#[cfg(any(
    target_arch = "x86_64",
    all(target_arch = "aarch64", target_endian = "little")
))]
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
    /// EXPERIMENT (LOSAT_X_CLUTBLOCK): [`Self::scan_subject`] by blocks (module text) where the
    /// switch is on and the CPU has AVX2 and POPCNT, else `scan_subject`: the same pairs, return
    /// value and `s_range` on every call. `CALLER` gives each caller a copy of `scan_subject` of
    /// its own (`X_TBLASTN`, `X_BLASTX`).
    #[inline(always)]
    pub(crate) fn x_scan_by_blocks<const CALLER: u8>(
        &self,
        subject: &[u8],
        seq_ranges: &[(i32, i32)],
        offset_pairs: &mut [OffsetPair],
        array_size: i32,
        s_range: &mut [i32; 3],
    ) -> i32 {
        #[cfg(any(
            target_arch = "x86_64",
            all(target_arch = "aarch64", target_endian = "little")
        ))]
        if x_block_scan_on() {
            // SAFETY: x_block_scan_on is true only where the CPU has AVX2 and POPCNT.
            let scanned = unsafe {
                self.x_scan_blocks(subject, seq_ranges, offset_pairs, array_size, s_range)
            };
            if let Some(totalhits) = scanned {
                x_count_call(true);
                return totalhits;
            }
        }
        x_count_call(false);
        self.scan_subject::<CALLER>(subject, seq_ranges, offset_pairs, array_size, s_range)
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:264-409
    /// The block scan of [`Self::x_scan_by_blocks`], or `None` (nothing read or written) where the
    /// word size is not 5 to 7 (no compressed table has another) or the table's letters do not fit
    /// the listing.
    ///
    /// # Safety
    ///
    /// The CPU has AVX2 and POPCNT.
    #[cfg(any(
        target_arch = "x86_64",
        all(target_arch = "aarch64", target_endian = "little")
    ))]
    unsafe fn x_scan_blocks(
        &self,
        subject: &[u8],
        seq_ranges: &[(i32, i32)],
        offset_pairs: &mut [OffsetPair],
        array_size: i32,
        s_range: &mut [i32; 3],
    ) -> Option<i32> {
        match self.word_length {
            // SAFETY: the caller's (AVX2 and POPCNT), here and in the next two arms.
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
    /// The CPU has AVX2 and POPCNT.
    #[cfg(any(
        target_arch = "x86_64",
        all(target_arch = "aarch64", target_endian = "little")
    ))]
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
                    // SAFETY: the CPU has AVX2 and POPCNT (the caller's), and `digits` is the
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

#[cfg(all(
    test,
    any(
        target_arch = "x86_64",
        all(target_arch = "aarch64", target_endian = "little")
    )
))]
#[path = "x_clut_scan_tests.rs"]
mod tests;
