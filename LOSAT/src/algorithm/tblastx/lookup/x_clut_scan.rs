//! PROBE (LOSAT_TBNC6_BUILD, read when the crate is compiled; scratch branch exp/spd-tbn-c6probe,
//! not a switch; line SPD-TBN item TBN-C6): the scan of the flat compressed table of tblastn-fast
//! and blastx-fast (`XFlatCompressedLookup::scan_subject`, word sizes 5 to 7) as a block lister,
//! [`XFlatCompressedLookup::x_scan_blocks`]: the same arguments, the same pairs in the same order,
//! the same return value and the same `s_range` on every call, so both callers (tblastn's
//! `x_scan_compressed_call`, blastx's `x_compressed_scan`) and every consumer of the pairs stay as
//! they are.
//!
//! Arms (one build per arm; the tests run every form in one build): unset or `0` = the code before
//! the probe (the callers run `scan_subject`); `1` = the block lister with the portable listing;
//! `2` = 1 with the AVX2 listing whose presence bits are gathered (`vpgatherdd`); `3` = 1 with the
//! AVX2 listing whose presence bits are read by eight scalar loads (no gather). Arms 2 and 3 take the
//! portable listing on CPUs without AVX2 and POPCNT and off x86-64 (a CPU choice between two forms
//! of one list, as TBNSCANBYTE's). Arms 4 (tblastn's table with `u16` offsets) and 5 (pairs streamed
//! to the two-hit test) are not built: arm 4 needs a `u16` variant of `XCompressedLookup`, the enum
//! blastp-fast shares, and a give-back of tblastn's table to BXCLUTPOOL, and waits for line RG-X's
//! allocator and builder work (design C6.md §2, §5).
//!
//! The block lister. A range's word starts are cut into blocks of `X_C6_BLOCK` starts. For a block
//! it lists, in order, each start whose word's letters are all in the compressed alphabet and whose
//! index has its presence bit, with the index and the subject offset; then it copies each listed
//! cell's hits as `scan_subject` does: a cell of `numhits` hits is copied whole when `numhits <=
//! array_size - totalhits`, else the call stops with `s_range[1]` at that start, and the next call
//! lists again from there.
//!
//! Byte identity. NCBI's scan (blast_aascan.c:264-409) tests a start's presence bit only when its
//! word's `W` letters are all in the alphabet: a letter outside it sets the preshift to 0 and steps
//! over the `W - 1` next starts while it rolls the index in again (`skip`), and a letter outside it
//! met there restarts that count; so the starts it tests are those whose `W` letters are all in the
//! alphabet, in order, and the index it tests is the sum of the word's digits, each times the
//! alphabet's size `A` to the power of its place (the first letter's place 0): the reciprocal
//! divisions are exact below `A^W` (the lib tests of `x_list_pairs_lean`). Its letters past the subject are read as NULLB
//! (`scan_subject` reads them as 0), as here. The portable listing rolls the index with NCBI's
//! statements (a letter outside the alphabet sets it to 0, and a start is listed once its `W`
//! letters are in the alphabet); the AVX2 listings form that sum for eight starts at once from
//! a table of digits made from the table's scaled letters. Each lists the same starts with the same
//! indexes (lib test `the_listings_equal_the_starts_ncbi_tests`), and the copy is
//! `scan_subject`'s: the same cells in the same order, the same stop, the same `s_range[1]` (lib
//! test `the_block_scan_equals_scan_subject_on_every_call`).

use super::*;
use std::cell::RefCell;

/// PROBE (LOSAT_TBNC6_BUILD): the arm of this build (module text); unset or `0` = the code before the
/// probe. Read when the crate is compiled, not at run time (line FX DECISIONS 4).
pub(crate) const X_C6_ARM: u8 = x_c6_arm(option_env!("LOSAT_TBNC6_BUILD"));

/// PROBE: the portable listing (arm 1, and arms 2 and 3 without AVX2).
pub(crate) const X_C6_PORTABLE: u8 = 1;
/// PROBE: the AVX2 listing with gathered presence bits (arm 2).
pub(crate) const X_C6_GATHER: u8 = 2;
/// PROBE: the AVX2 listing with the presence bits read by eight loads (arm 3).
pub(crate) const X_C6_LOADS: u8 = 3;

// No NCBI counterpart: reads the probe's build-time setting; it changes no value NCBI computes.
/// The arm of `LOSAT_TBNC6_BUILD`: `0`-`3`, unset or empty = 0; another value stops the build.
const fn x_c6_arm(value: Option<&str>) -> u8 {
    match value {
        None => 0,
        Some(text) => match text.as_bytes() {
            [] => 0,
            [digit @ b'0'..=b'3'] => *digit - b'0',
            _ => panic!("LOSAT_TBNC6_BUILD must be 0, 1, 2 or 3"),
        },
    }
}

/// PROBE: word starts listed before their cells are copied.
const X_C6_BLOCK: usize = 4096;
/// PROBE: the places of a list: a block's starts, then `X_STARTS_AHEAD` read only as cache hints
/// (written 0); they also hold the eight entries an AVX2 step stores at the list's end.
const X_C6_ROOM: usize = X_C6_BLOCK + X_STARTS_AHEAD;
const _: () = assert!(X_STARTS_AHEAD >= 8 && X_HITS_AHEAD <= X_STARTS_AHEAD);

// No NCBI counterpart: the list of a block (the starts NCBI's scan tests); NCBI copies each cell as
// it finds it.
/// PROBE: a block's list: the listed starts' indexes and subject offsets; and the scaled letters,
/// alphabet's size and word size of the last table checked for the AVX2 listings, with their digits
/// where they fit ([`x_c6_letter_digits`]), so that a call on the same table compares 1 KiB instead
/// of checking 256 letters.
struct XC6List {
    index: Vec<u32>,
    s_off: Vec<u32>,
    checked: [i32; 256],
    checked_alphabet: u32,
    checked_word: usize,
    checked_digits: Option<[u8; 32]>,
}

impl XC6List {
    // No NCBI counterpart: the check of LOSAT's vector listing, kept for the next call.
    /// The digits of `table`'s letters for the AVX2 listings of word size `W`, or `None` where they
    /// do not fit ([`XC6Table::covers`], [`x_c6_letter_digits`]).
    fn digits<const W: usize>(&mut self, table: &XC6Table<'_>) -> Option<[u8; 32]> {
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
            self.checked_digits = x_c6_letter_digits::<W>(table.scaled, table.alphabet);
        }
        self.checked_digits
    }
}

thread_local! {
    // No NCBI counterpart: the scratch of the block lister of this thread (33 KiB).
    static X_C6_SCRATCH: RefCell<XC6List> = const {
        RefCell::new(XC6List {
            index: Vec::new(),
            s_off: Vec::new(),
            checked: [0; 256],
            checked_alphabet: 0,
            checked_word: 0,
            checked_digits: None,
        })
    };
}

// No NCBI counterpart: the table's fields the listings read.
/// PROBE: what the listings read of a table: its scaled letters, presence bits and shift, NCBI's
/// reciprocal of the alphabet's size, the alphabet's size and its number of cell bounds.
struct XC6Table<'a> {
    scaled: &'a [i32; 256],
    pv: &'a [u32],
    pv_bts: u32,
    recip: i64,
    alphabet: u32,
    starts: usize,
}

impl<'a> XC6Table<'a> {
    // No NCBI counterpart: reads the table's fields.
    fn new<H: XQueryOffset>(table: &'a XFlatCompressedLookup<H>) -> Self {
        Self {
            scaled: &table.scaled_compress_table_u8,
            pv: &table.pv,
            pv_bts: u32::try_from(table.pv_array_bts)
                .expect("NCBI BLAST compressed PV shift must be non-negative"),
            recip: i64::from(table.reciprocal_alphabet_size),
            alphabet: u32::try_from(table.compressed_alphabet_size)
                .expect("NCBI BLAST compressed alphabet size must be non-negative"),
            starts: table.starts.len(),
        }
    }

    // No NCBI counterpart: the range of LOSAT's vector listing; it changes no value NCBI computes.
    /// Whether the table's sizes fit the AVX2 listings of word size `W`: an alphabet of 2 to 15
    /// letters (digits below 16, weights of `maddubs`), and presence bits and cell bounds for every
    /// index below `A^W` (the gather, the loads and the cell reads take any such index).
    fn covers<const W: usize>(&self) -> bool {
        if !(2..=15).contains(&self.alphabet) || self.pv_bts > 31 {
            return false;
        }
        let indexes = u64::from(self.alphabet).pow(W as u32);
        (self.pv.len() as u64) << self.pv_bts >= indexes && self.starts as u64 > indexes
    }

    // No NCBI counterpart: the range of LOSAT's vector listing (uncached; the tests' and
    // [`XC6List::digits`]'s).
    /// The digits for the AVX2 listings of word size `W` where the table fits them.
    #[cfg(test)]
    fn vector_digits<const W: usize>(&self) -> Option<[u8; 32]> {
        if self.covers::<W>() {
            x_c6_letter_digits::<W>(self.scaled, self.alphabet)
        } else {
            None
        }
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:1337-1347
/// PROBE: the digit of each code below 32 (its scaled letter over `A^(W - 1)`), or `0xFF` for a code
/// outside the alphabet, where the AVX2 listings read the letters as NCBI's scan does: the scaled
/// letters of the codes below 32 are -1 or a digit below `A` times `A^(W - 1)`, and those of the
/// codes from 32 are -1 (the listing marks those codes as outside the alphabet); else `None`.
fn x_c6_letter_digits<const W: usize>(scaled: &[i32; 256], alphabet: u32) -> Option<[u8; 32]> {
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
// NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_lookup.h:55-57 (PV_TEST)
/// PROBE: the portable listing: the starts `0..n` of `letters` (`n + W - 1` letters, the first at
/// subject offset `b0`) whose `W` letters are in the alphabet and whose index has its presence bit,
/// in order: their indexes in `index`, their subject offsets in `s_off`; returns their number. The
/// index rolls with NCBI's statements (`index / A + scaled letter`, the division NCBI's reciprocal
/// multiply); a letter outside the alphabet sets it to 0, and a start is tested once `W` letters in
/// the alphabet have rolled in. Each start tested writes its entry at the list's end and moves the
/// end by its bit (no branch on the bit).
fn x_c6_list_portable<const W: usize>(
    table: &XC6Table<'_>,
    letters: &[u8],
    b0: u32,
    index: &mut [u32],
    s_off: &mut [u32],
) -> usize {
    let n = letters.len() + 1 - W;
    assert!(index.len() >= n && s_off.len() >= n);
    let scaled = table.scaled;
    let recip = table.recip;
    let mut run = 0usize;
    let mut ix = 0i32;
    for &letter in &letters[..W - 1] {
        let c = scaled[usize::from(letter)];
        if c < 0 {
            run = 0;
            ix = 0;
        } else {
            ix = compressed_reciprocal_divide(ix, recip) + c;
            run += 1;
        }
    }
    let mut listed = 0usize;
    for (k, &letter) in letters[W - 1..].iter().enumerate() {
        let c = scaled[usize::from(letter)];
        if c < 0 {
            run = 0;
            ix = 0;
            continue;
        }
        ix = compressed_reciprocal_divide(ix, recip) + c;
        run += 1;
        if run >= W {
            // index >= 0: the sum of scaled letters of the alphabet.
            let i = ix as usize;
            let bit = (table.pv[i >> table.pv_bts] >> (i & PV_ARRAY_MASK)) & 1;
            index[listed] = ix as u32;
            s_off[listed] = b0 + k as u32;
            listed += bit as usize;
        }
    }
    listed
}

// No NCBI counterpart: the positions of the set bits of each eight-bit mask, ascending (a
// compaction table of LOSAT's vector listing).
#[cfg(target_arch = "x86_64")]
const X_C6_LANES: [[u8; 8]; 256] = {
    let mut rows = [[0u8; 8]; 256];
    let mut mask = 0;
    while mask < 256 {
        let mut lane = 0;
        let mut n = 0;
        while lane < 8 {
            if mask & (1 << lane) != 0 {
                rows[mask][n] = lane as u8;
                n += 1;
            }
            lane += 1;
        }
        mask += 1;
    }
    rows
};

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:274-341
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:859-909
// NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_lookup.h:55-57 (PV_TEST)
/// PROBE: the AVX2 listing: [`x_c6_list_portable`]'s list, eight starts a step. A step loads the 16
/// letters from its first start (a copy with zeros past `letters`, as the subject's letters past its
/// end are read as 0), maps them to digits (`digits`, two `pshufb` halves; `0xFF` or a code from 32
/// marks a letter outside the alphabet), and forms each start's index (the sum of its digits, each
/// times `A` to the power of its place): `maddubs` adds each digit and `A` times the next one at
/// even and odd starts (a pair); the first four digits are a start's pair plus `A^2` times the pair
/// two starts on (below `A^4 <= 50,625`, in 16 bits); the digits from the fifth are one number (the
/// fifth digit; the pair four starts on; that pair plus `A^2` times the seventh digit), times `A^4`
/// and added in 32 bits.
/// A start is skipped when a letter of its word is outside the alphabet (the letters' mask moved by
/// 0 to `W - 1`), the digits of such letters clamped to `A - 1` so that every index is below `A^W`.
/// The presence bits are gathered (`GATHER`) or read by eight loads; the starts with their bit are
/// compacted in order (`X_C6_LANES`, `vpermd`) and stored with one store each for the indexes and
/// the offsets, and the list's end moves by the mask's population count.
///
/// # Safety
///
/// The CPU has AVX2 and POPCNT, and `digits` is `x_c6_letter_digits::<W>` of `table`'s letters
/// where [`XC6Table::covers`] holds (the gather and loads read the presence bits of indexes below
/// `A^W` without bounds checks).
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2,popcnt")]
unsafe fn x_c6_list_avx2<const W: usize, const GATHER: bool>(
    table: &XC6Table<'_>,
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
    assert!(n <= X_C6_BLOCK && index.len() >= n + 8 && s_off.len() >= n + 8);
    debug_assert!(table.covers::<W>());
    let a = table.alphabet as i32;
    // SAFETY: two 16-byte halves of the 32 digits.
    let lo = unsafe { _mm_loadu_si128(digits.as_ptr().cast()) };
    let hi = unsafe { _mm_loadu_si128(digits.as_ptr().add(16).cast()) };
    let weights = _mm_set1_epi16(((a << 8) | 1) as i16);
    let a2 = _mm_set1_epi16((a * a) as i16);
    let a4 = _mm256_set1_epi32(a * a * a * a);
    let top = _mm_set1_epi8((a - 1) as i8);
    let shift = _mm_cvtsi32_si128(table.pv_bts as i32);
    let lanes = _mm256_setr_epi32(0, 1, 2, 3, 4, 5, 6, 7);
    let pv = table.pv.as_ptr();
    let mut listed = 0usize;
    let mut k = 0usize;
    while k < n {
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
        let bits = if GATHER {
            // SAFETY: every index is below A^W, whose presence words `pv` holds (covers).
            let words =
                unsafe { _mm256_i32gather_epi32::<4>(pv.cast(), _mm256_srl_epi32(ix, shift)) };
            // The index's bit to the sign: words << (31 - (index & 31)).
            let sign = _mm256_sllv_epi32(words, _mm256_andnot_si256(ix, _mm256_set1_epi32(31)));
            _mm256_movemask_ps(_mm256_castsi256_ps(sign)) as u32
        } else {
            let mut each = [0u32; 8];
            // SAFETY: the array has eight u32.
            unsafe { _mm256_storeu_si256(each.as_mut_ptr().cast(), ix) };
            let mut bits = 0u32;
            for (j, &i) in each.iter().enumerate() {
                // SAFETY: as for the gather.
                let word = unsafe { *pv.add((i >> table.pv_bts) as usize) };
                bits |= ((word >> (i & PV_ARRAY_MASK as u32)) & 1) << j;
            }
            bits
        };
        let live = if n - k >= 8 {
            0xFF
        } else {
            (1u32 << (n - k)) - 1
        };
        let mask = bits & !skip & live;
        // SAFETY: a mask has eight bits; each row has eight bytes.
        let row = unsafe { _mm_loadl_epi64(X_C6_LANES[mask as usize].as_ptr().cast()) };
        let order = _mm256_cvtepu8_epi32(row);
        let offsets = _mm256_add_epi32(_mm256_set1_epi32((b0 + k as u32) as i32), lanes);
        // SAFETY: listed <= k < n, and the lists have n + 8 places (asserted).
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

// No NCBI counterpart: LOSAT's choice between two forms of one list (the same entries).
/// PROBE: the listing a call runs: `form` (an AVX2 listing) where the table fits it (`vector`) and
/// the CPU has AVX2 and POPCNT, else the portable one.
fn x_c6_form(form: u8, vector: bool) -> u8 {
    #[cfg(target_arch = "x86_64")]
    if form != X_C6_PORTABLE
        && vector
        && std::is_x86_feature_detected!("avx2")
        && std::is_x86_feature_detected!("popcnt")
    {
        return form;
    }
    let _ = (form, vector);
    X_C6_PORTABLE
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:496-500
/// PROBE: the `len` letters of `subject` from `from`, read as 0 past its end (`scan_subject`'s
/// padded word), in `padded` where they pass it.
fn x_c6_letters<'a>(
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
    /// PROBE (LOSAT_TBNC6_BUILD): [`Self::scan_subject`] as a block lister (module text), with the
    /// listing `FORM` (`X_C6_PORTABLE`, `X_C6_GATHER`, `X_C6_LOADS`; [`x_c6_form`]): the same pairs,
    /// return value and `s_range` on every call. Word sizes other than 5 to 7 (no compressed table
    /// has them) run `scan_subject`. `CALLER` gives each caller a copy of its own.
    pub(crate) fn x_scan_blocks<const CALLER: u8, const FORM: u8>(
        &self,
        subject: &[u8],
        seq_ranges: &[(i32, i32)],
        offset_pairs: &mut [OffsetPair],
        array_size: i32,
        s_range: &mut [i32; 3],
    ) -> i32 {
        match self.word_length {
            5 => self.x_scan_blocks_of::<FORM, 5>(
                subject,
                seq_ranges,
                offset_pairs,
                array_size,
                s_range,
            ),
            6 => self.x_scan_blocks_of::<FORM, 6>(
                subject,
                seq_ranges,
                offset_pairs,
                array_size,
                s_range,
            ),
            7 => self.x_scan_blocks_of::<FORM, 7>(
                subject,
                seq_ranges,
                offset_pairs,
                array_size,
                s_range,
            ),
            _ => {
                self.scan_subject::<CALLER>(subject, seq_ranges, offset_pairs, array_size, s_range)
            }
        }
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:264-409
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/masksubj.inl:43-58
    /// PROBE: [`Self::x_scan_blocks`] of word size `W`: `scan_subject`'s ranges
    /// (`determine_compressed_scanning_offsets`), each range's starts in blocks, each block listed
    /// and then its cells copied with `scan_subject`'s statements (the cache hints of
    /// `for_each_cell`, `X_STARTS_AHEAD` and `X_HITS_AHEAD` cells ahead).
    fn x_scan_blocks_of<const FORM: u8, const W: usize>(
        &self,
        subject: &[u8],
        seq_ranges: &[(i32, i32)],
        offset_pairs: &mut [OffsetPair],
        array_size: i32,
        s_range: &mut [i32; 3],
    ) -> i32 {
        let table = XC6Table::new(self);
        X_C6_SCRATCH.with(|scratch| {
            let mut scratch = scratch.borrow_mut();
            // The AVX2 listing where the CPU has it and the table fits it, else the portable one.
            let digits = if x_c6_form(FORM, true) == X_C6_PORTABLE {
                None
            } else {
                scratch.digits::<W>(&table)
            };
            let form = x_c6_form(FORM, digits.is_some());
            let digits = digits.unwrap_or([0; 32]);
            // Off x86-64 every call lists with the portable form.
            #[cfg(not(target_arch = "x86_64"))]
            let _ = (digits, X_C6_GATHER, X_C6_LOADS);
            let XC6List { index, s_off, .. } = &mut *scratch;
            if index.len() < X_C6_ROOM {
                index.resize(X_C6_ROOM, 0);
                s_off.resize(X_C6_ROOM, 0);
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
                    let b1 = s_last.min(b0 + X_C6_BLOCK - 1);
                    let letters = x_c6_letters(subject, b0, b1 + W - b0, &mut padded);
                    let first = u32::try_from(b0).expect("NCBI BLAST subject offset fits Uint4");
                    let listed = match form {
                        #[cfg(target_arch = "x86_64")]
                        // SAFETY: x_c6_form chose it: the CPU has AVX2 and POPCNT, and the table
                        // fits (covers, x_c6_letter_digits); `digits` is the table's.
                        X_C6_GATHER => unsafe {
                            x_c6_list_avx2::<W, true>(&table, &digits, letters, first, index, s_off)
                        },
                        #[cfg(target_arch = "x86_64")]
                        // SAFETY: as above.
                        X_C6_LOADS => unsafe {
                            x_c6_list_avx2::<W, false>(
                                &table, &digits, letters, first, index, s_off,
                            )
                        },
                        _ => x_c6_list_portable::<W>(&table, letters, first, index, s_off),
                    };
                    index[listed..listed + X_STARTS_AHEAD].fill(0);
                    let starts = &self.starts;
                    for (window, &s) in index[..listed + X_STARTS_AHEAD]
                        .windows(X_STARTS_AHEAD + 1)
                        .zip(&s_off[..listed])
                    {
                        // Cache hints only (as in `for_each_cell`).
                        x_prefetch(
                            starts
                                .as_ptr()
                                .wrapping_add(window[X_STARTS_AHEAD] as usize),
                        );
                        let later = starts[window[X_HITS_AHEAD] as usize] as usize;
                        x_prefetch(self.hits.as_ptr().wrapping_add(later));
                        let cell = self.cell(window[0] as usize);
                        // `num_used` of the cell.
                        let numhits = cell.len() as i32;
                        if numhits != 0 {
                            if numhits <= array_size - totalhits {
                                let dest_base = usize::try_from(totalhits)
                                    .expect("NCBI BLAST compressed total hits fit usize");
                                for (pair, &q_off) in offset_pairs
                                    [dest_base..dest_base + cell.len()]
                                    .iter_mut()
                                    .zip(cell)
                                {
                                    *pair = OffsetPair {
                                        q_off: q_off.offset(),
                                        s_off: s,
                                    };
                                }
                                totalhits += numhits;
                            } else {
                                s_range[1] = i32::try_from(s)
                                    .expect("NCBI BLAST compressed subject offset fits Int4");
                                return totalhits;
                            }
                        }
                    }
                    b0 = b1 + 1;
                }
                s_range[1] = i32::try_from(s_last + 1)
                    .expect("NCBI BLAST compressed subject offset fits Int4");
            }
            totalhits
        })
    }
}

#[cfg(test)]
#[path = "x_clut_scan_tests.rs"]
mod tests;
