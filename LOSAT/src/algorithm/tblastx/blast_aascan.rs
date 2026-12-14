//! Subject scanning for TBLASTX
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:48-131
//!
//! This module contains the subject scanning functions that iterate through
//! subject sequences and find k-mer hits against the lookup table.

use super::lookup::{
    BlastAaLookupTable, XCell, XHit, AA_HITS_PER_CELL, PV_ARRAY_BTS, PV_ARRAY_MASK,
};
use super::scan::OffsetPair;

// NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_def.h:141-150
pub(crate) use super::scan::OffsetPair as BlastOffsetPair;

/// NCBI s_DetermineScanningOffsets - advance scan range across subject seq_ranges.
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/masksubj.inl:43-58
#[inline(always)]
pub(super) fn determine_scanning_offsets(
    seq_ranges: &[(i32, i32)],
    word_length: i32,
    lut_word_length: i32,
    range: &mut [i32; 3],
) -> bool {
    while range[1] > range[2] {
        range[0] += 1;
        if range[0] >= seq_ranges.len() as i32 {
            return false;
        }
        let (left, right) = seq_ranges[range[0] as usize];
        range[1] = left + word_length - lut_word_length;
        range[2] = right - lut_word_length;
    }
    true
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/masksubj.inl:43-58 (the scan moves to the next
// range of the list, never back) and c++/src/algo/blast/core/blast_aascan.c:75-127 (the words of a
// range left to right). The first range starts the scan at its left even when it holds no word
// (c++/src/algo/blast/core/aa_ungapped.c:495-500). The ranges of a database sequence with
// `-db_soft_mask` are the complement of its masks in the order stored, unsorted
// (c++/src/objtools/blast/seqdb_reader/seqdbimpl.cpp:2490-2506,
// c++/include/objtools/blast/seqdb_reader/seqdb.hpp:276-282 and 302-306 (the layout of the ranges),
// c++/src/algo/blast/api/seqsrc_seqdb.cpp:398-405, c++/src/algo/blast/core/blast_util.c:211-215).
/// Where a word finder's scan of a chunk's `seq_ranges` has come, for the order check of its hits
/// (debug builds): the range it scans and the subject offset of its last hit. The scan takes the
/// ranges in list order and the words of each from left to right, so the subject offsets of the
/// hits rise within a range and fall where a range starts before the words of one scanned before
/// it: masks stored out of order (`[600, 700)` before `[300, 390)`) give the ranges `[0, 600)`,
/// `[700, 300)` (no word) and `[390, ...)`, and the scan reads `[390, 600)` again.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub(crate) struct ScanOrder {
    range: usize,
    last: Option<i32>,
}

impl ScanOrder {
    /// Whether the scan of `seq_ranges` (words of `word_length` letters) can give its next hit at
    /// subject offset `s_off`: in the range it scans, at or after its last hit, or in a later
    /// range that has a word there. The scan is then taken to the first such range. A range's
    /// words start from its left to its right less a word; the first range's, at its left at
    /// least.
    pub(crate) fn takes(
        &mut self,
        seq_ranges: &[(i32, i32)],
        word_length: i32,
        s_off: i32,
    ) -> bool {
        for (range, &(left, right)) in seq_ranges.iter().enumerate().skip(self.range) {
            let last_start = if range == 0 {
                (right - word_length).max(left)
            } else {
                right - word_length
            };
            let after_last = range > self.range || self.last.is_none_or(|last| s_off >= last);
            if after_last && (left..=last_start).contains(&s_off) {
                self.range = range;
                self.last = Some(s_off);
                return true;
            }
        }
        false
    }
}

#[inline(always)]
fn assert_scan_output_bounds(word_length: usize, array_size: i32, offset_pairs_len: usize) {
    assert!(word_length >= 1, "lookup word_length must be at least 1");
    assert!(
        array_size >= 0 && (array_size as usize) <= offset_pairs_len,
        "array_size exceeds offset_pairs slice"
    );
}

#[inline(always)]
fn assert_scan_range_bounds(
    subject_len: usize,
    word_length: usize,
    s_range: &[i32; 3],
) -> (usize, usize) {
    assert!(
        s_range[1] >= 0 && s_range[2] >= 0,
        "negative subject scan offset"
    );
    let s_first = s_range[1] as usize;
    let s_last = s_range[2] as usize;
    assert!(
        s_last
            .checked_add(word_length)
            .is_some_and(|end| end <= subject_len),
        "subject scan range exceeds subject slice"
    );
    (s_first, s_last)
}

// NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_lookup.h:55-57 (PV_TEST)
// NCBI reads the presence vector without a check. LOSAT checks the word: a letter code above 27
// (no translated frame, query or database sequence holds one) puts its high bits into the
// index, which can then lie past the presence vector; such a word has no bit, so no hit.
/// Whether the presence vector `pv` has the bit of the word `index`; `false` past its end.
#[inline(always)]
fn x_presence_bit(pv: &[u32], index: usize) -> bool {
    pv.get(index >> PV_ARRAY_BTS)
        .is_some_and(|&bits| bits & (1u32 << (index & PV_ARRAY_MASK)) != 0)
}

// No NCBI counterpart: NCBI reads the cell of a set bit without a check
// (c++/src/algo/blast/core/blast_aascan.c:89-97).
/// The backbone cell of the word `index`, whose presence bit is set. The builders set no bit past
/// the backbone, so a bit there is a broken table (a LOSAT bug): the scan stops instead of
/// dropping the word's hits. Called for the words past `XScanCells`'s cut only.
#[inline(always)]
fn x_hit_cell<C>(backbone: &[C], index: usize) -> &C {
    assert!(
        index < backbone.len(),
        "presence vector bit {index} set past the lookup backbone of {} cells",
        backbone.len()
    );
    &backbone[index]
}

/// The words of one presence-vector entry (`u32`): the backbone cells of one entry's bits.
const PV_WORD_BITS: usize = 1 << PV_ARRAY_BTS;
const _: () = assert!(PV_ARRAY_MASK + 1 == PV_WORD_BITS);

// No NCBI counterpart: NCBI reads the presence vector and the cell of a set bit without a check
// (c++/src/algo/blast/core/blast_aascan.c:89-97, blast_lookup.h:55-57).
/// The presence vector and backbone of a table as the reference scans read them: `pv` and
/// `cells` hold the first `n` presence-vector entries and the backbone cells of their bits (`n`
/// the most both have), so a word of entry `w < n` reads its bit and its cell without a check
/// (`w < n` is the one test per word, the test `x_presence_bit` makes too); the words past the
/// cut (none on a valid input, whose letters are below 28 and whose words lie below the backbone
/// size) take `x_presence_bit` and `x_hit_cell` on the whole slices, out of the loop. A table
/// whose pv is shorter than its backbone, or longer, reads the same bits and cells as those two
/// functions on every word.
struct XScanCells<'a, C> {
    pv: &'a [u32],
    cells: &'a [[C; PV_WORD_BITS]],
    pv_all: &'a [u32],
    backbone: &'a [C],
}

impl<'a, C> XScanCells<'a, C> {
    #[inline(always)]
    fn new(pv: &'a [u32], backbone: &'a [C]) -> Self {
        let (cells, _) = backbone.as_chunks::<PV_WORD_BITS>();
        let n = pv.len().min(cells.len());
        Self {
            pv: &pv[..n],
            cells: &cells[..n],
            pv_all: pv,
            backbone,
        }
    }

    /// The cell of the word `index` where its presence bit is set (`x_presence_bit`, then
    /// `x_hit_cell`).
    #[inline(always)]
    fn cell(&self, index: usize) -> Option<&'a C> {
        let w = index >> PV_ARRAY_BTS;
        if w < self.pv.len() {
            // `pv` and `cells` have the same length, so the compiler drops both index checks;
            // `cells[w][index & PV_ARRAY_MASK]` is `backbone[index]`.
            if self.pv[w] & (1u32 << (index & PV_ARRAY_MASK)) == 0 {
                return None;
            }
            Some(&self.cells[w][index & PV_ARRAY_MASK])
        } else {
            x_cell_past_cut(self.pv_all, self.backbone, index)
        }
    }
}

/// `XScanCells::cell` of a word past the cut, out of the scans' loops.
#[cold]
#[inline(never)]
fn x_cell_past_cut<'a, C>(pv: &[u32], backbone: &'a [C], index: usize) -> Option<&'a C> {
    if x_presence_bit(pv, index) {
        Some(x_hit_cell(backbone, index))
    } else {
        None
    }
}

/// s_BlastAaScanSubject - scan subject sequence for k-mer hits
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:48-131 s_BlastAaScanSubject
///
/// This is the core scanning function that iterates through the subject
/// sequence and finds all positions where k-mers match entries in the
/// lookup table (via presence vector test).
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:35-47 (a call that fills the hit array stops early, and the next call resumes from the range it leaves)
///
/// Optimizations applied:
/// - Unsafe array access to eliminate bounds checking in hot loop
/// - Pointer-style iteration matching NCBI's C implementation
/// - Inline presence vector test
#[inline]
pub(crate) fn s_blast_aa_scan_subject(
    lookup: &BlastAaLookupTable,
    subject: &[u8],
    seq_ranges: &[(i32, i32)],
    offset_pairs: &mut [OffsetPair],
    array_size: i32,
    s_range: &mut [i32; 3], // NCBI `s_range` 3-element scan-range array
) -> i32 {
    let mut totalhits: i32 = 0;

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:64-73
    let word_length = lookup.word_length as usize;
    let word_length_i32 = lookup.word_length;
    let lut_word_length_i32 = lookup.word_length;
    let charsize = lookup.charsize as usize;
    let mask = lookup.mask as usize;
    assert_scan_output_bounds(word_length, array_size, offset_pairs.len());
    let cells = XScanCells::new(&lookup.pv, &lookup.backbone);
    let overflow_len = lookup.overflow.len();
    let overflow = lookup.overflow.as_ptr();

    // NCBI subject masking support (c++/src/algo/blast/core/masksubj.inl). This walks subject->seq_ranges.
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/masksubj.inl:43-58
    while determine_scanning_offsets(seq_ranges, word_length_i32, lut_word_length_i32, s_range) {
        let (s_first, s_last) = assert_scan_range_bounds(subject.len(), word_length, s_range);

        // Seed the initial lookup index from the first `word_length` minus 1 residues (`ComputeTableIndex`).
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:79-81
        // NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_lookup.h:96-107
        let mut index: usize = 0;
        for i in 0..(word_length - 1) {
            // SAFETY: `s_first <= s_last` and `s_last + word_length <= subject.len()`, so
            // `s_first + i < subject.len()` for every `i < word_length - 1`.
            let ch = unsafe { *subject.get_unchecked(s_first + i) } as usize;
            index = (index << charsize) | ch;
        }

        // Walk subject positions from `s_first` through `s_last` inclusive.
        let mut s = s_first;
        while s <= s_last {
            // Advance the lookup index incrementally with the next residue (`ComputeTableIndexIncremental`).
            // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:85-87
            // NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_lookup.h:121-127
            // SAFETY: `s <= s_last` and `s_last + word_length <= subject.len()`.
            let new_char = unsafe { *subject.get_unchecked(s + word_length - 1) } as usize;
            index = ((index << charsize) | new_char) & mask;

            // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:89-93
            // NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_lookup.h:55-57
            if let Some(cell) = cells.cell(index) {
                let numhits = cell.num_used;
                // A negative count (a broken table) passes the space test below, but as a
                // `usize` it lies above `isize::MAX`, so above `AA_HITS_PER_CELL` and above the
                // length of any slice: the overflow branch's cursor check stops the scan. Each
                // branch below so has `0 <= numhits`, with no test of its own per hit.
                debug_assert!(numhits >= 0, "negative backbone cell hit count");

                // Emit the cell's hits if they fit in the remaining capacity of `offset_pairs`.
                if numhits <= array_size - totalhits {
                    // NCBI BlastOffsetPair uses Uint4 offsets.
                    // NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_def.h:141-150
                    let s_off = s as u32;
                    let dest_base = totalhits as usize;
                    let count = numhits as usize;

                    if count <= AA_HITS_PER_CELL {
                        // NCBI: copy hits from backbone entries.
                        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:99-115
                        // SAFETY: `count <= AA_HITS_PER_CELL == cell.entries.len()`, so
                        // `0 <= numhits` (see the count above), and with the space test
                        // `dest_base + count <= array_size <= offset_pairs.len()`.
                        unsafe {
                            let dest = offset_pairs.as_mut_ptr().add(dest_base);
                            for i in 0..count {
                                (*dest.add(i)) = OffsetPair {
                                    q_off: cell.entries[i] as u32,
                                    s_off,
                                };
                            }
                        }
                    } else {
                        // NCBI: copy hits from overflow list.
                        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:99-115
                        let cursor = cell.cursor();
                        assert!(
                            cursor
                                .checked_add(count)
                                .is_some_and(|end| end <= overflow_len),
                            "overflow cell cursor exceeds lookup overflow slice"
                        );
                        // SAFETY: `cursor + count <= overflow_len`, so `0 <= numhits` (see the
                        // count above), and with the space test
                        // `dest_base + count <= array_size <= offset_pairs.len()`.
                        unsafe {
                            let src = overflow.add(cursor);
                            let dest = offset_pairs.as_mut_ptr().add(dest_base);
                            for i in 0..count {
                                (*dest.add(i)) = OffsetPair {
                                    q_off: *src.add(i) as u32,
                                    s_off,
                                };
                            }
                        }
                    }
                    totalhits += numhits;
                } else {
                    // Output buffer is full: record where the scan stopped and return
                    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:118-123
                    s_range[1] = s as i32;
                    return totalhits;
                }
            }

            s += 1;
        }

        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:126-127
        s_range[1] = s as i32;
    }

    totalhits
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:60-127 (cited at
// `s_blast_aa_scan_subject` and `s_blast_aa_scan_subject_one_range`)
// No NCBI counterpart for the form: the scan of `s_blast_aa_scan_subject` over a lookup table of
// either cell width, with checked reads. BLASTX's table of 16-bit hits (`BackboneCell16`, built
// where the fused loop scans it) is read by the reference scan only in the diagnostic stages and
// for a `-subject` with lower-case letters; the table of `Int4` hits keeps the functions above.
/// The pairs of `s_blast_aa_scan_subject` for a table of cells `C`: the same scan ranges, the same
/// pairs in the same order, the same early return when `offset_pairs` is full.
pub(crate) fn x_blast_aa_scan_subject_cells<C: XCell>(
    lookup: &BlastAaLookupTable<C>,
    subject: &[u8],
    seq_ranges: &[(i32, i32)],
    offset_pairs: &mut [OffsetPair],
    array_size: i32,
    s_range: &mut [i32; 3],
) -> i32 {
    let mut totalhits: i32 = 0;
    let word_length = lookup.word_length as usize;
    let charsize = lookup.charsize as usize;
    let mask = lookup.mask as usize;
    while determine_scanning_offsets(seq_ranges, lookup.word_length, lookup.word_length, s_range) {
        let (s_first, s_last) = (s_range[1] as usize, s_range[2] as usize);
        let mut index: usize = 0;
        for &ch in &subject[s_first..s_first + word_length - 1] {
            index = (index << charsize) | ch as usize;
        }
        let mut s = s_first;
        while s <= s_last {
            index = ((index << charsize) | subject[s + word_length - 1] as usize) & mask;
            if lookup.pv[index >> PV_ARRAY_BTS] & (1u32 << (index & PV_ARRAY_MASK)) != 0 {
                let cell = &lookup.backbone[index];
                let numhits = cell.count() as i32;
                if numhits > array_size - totalhits {
                    s_range[1] = s as i32;
                    return totalhits;
                }
                for (i, hit) in cell.hits(&lookup.overflow).iter().enumerate() {
                    offset_pairs[totalhits as usize + i] = OffsetPair {
                        q_off: hit.q() as u32,
                        s_off: s as u32,
                    };
                }
                totalhits += numhits;
            }
            s += 1;
        }
        s_range[1] = s as i32;
    }
    totalhits
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:495-504
//
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:75-127
#[inline]
pub(crate) fn s_blast_aa_scan_subject_one_range(
    lookup: &BlastAaLookupTable,
    subject: &[u8],
    offset_pairs: &mut [OffsetPair],
    array_size: i32,
    s_range: &mut [i32; 3],
) -> i32 {
    if s_range[1] > s_range[2] {
        return 0;
    }

    let mut totalhits: i32 = 0;

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:67-73
    let word_length = lookup.word_length as usize;
    let charsize = lookup.charsize as usize;
    let mask = lookup.mask as usize;
    assert_scan_output_bounds(word_length, array_size, offset_pairs.len());
    let cells = XScanCells::new(&lookup.pv, &lookup.backbone);
    let overflow_len = lookup.overflow.len();
    let overflow = lookup.overflow.as_ptr();

    let (s_first, s_last) = assert_scan_range_bounds(subject.len(), word_length, s_range);

    // NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_lookup.h:96-107
    let mut index: usize = 0;
    for i in 0..(word_length - 1) {
        // SAFETY: `assert_scan_range_bounds` checked `s_last + word_length <= subject.len()`
        // and `s_first <= s_last`, so `s_first + i < subject.len()`.
        let ch = unsafe { *subject.get_unchecked(s_first + i) } as usize;
        index = (index << charsize) | ch;
    }

    let mut s = s_first;
    while s <= s_last {
        // NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_lookup.h:121-127
        // SAFETY: `s <= s_last` and `s_last + word_length <= subject.len()` by
        // `assert_scan_range_bounds`.
        let new_char = unsafe { *subject.get_unchecked(s + word_length - 1) } as usize;
        index = ((index << charsize) | new_char) & mask;

        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:89-97
        if let Some(cell) = cells.cell(index) {
            let numhits = cell.num_used;
            // A negative count stops the scan at the overflow branch's cursor check, as in
            // `s_blast_aa_scan_subject`.
            debug_assert!(numhits >= 0, "negative one-range cell hit count");

            if numhits <= array_size - totalhits {
                let s_off = s as u32;
                let dest_base = totalhits as usize;
                let count = numhits as usize;

                if count <= AA_HITS_PER_CELL {
                    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:99-114
                    // SAFETY: `count <= AA_HITS_PER_CELL == cell.entries.len()`, so
                    // `0 <= numhits`, and with the space test
                    // `dest_base + count <= array_size <= offset_pairs.len()`.
                    unsafe {
                        let dest = offset_pairs.as_mut_ptr().add(dest_base);
                        for i in 0..count {
                            (*dest.add(i)) = OffsetPair {
                                q_off: cell.entries[i] as u32,
                                s_off,
                            };
                        }
                    }
                } else {
                    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:99-114
                    let cursor = cell.cursor();
                    assert!(
                        cursor
                            .checked_add(count)
                            .is_some_and(|end| end <= overflow_len),
                        "one-range overflow cursor exceeds lookup overflow slice"
                    );
                    // SAFETY: `cursor + count <= overflow_len`, so `0 <= numhits`, and with
                    // the space test `dest_base + count <= array_size <= offset_pairs.len()`.
                    unsafe {
                        let src = overflow.add(cursor);
                        let dest = offset_pairs.as_mut_ptr().add(dest_base);
                        for i in 0..count {
                            (*dest.add(i)) = OffsetPair {
                                q_off: *src.add(i) as u32,
                                s_off,
                            };
                        }
                    }
                }
                totalhits += numhits;
            } else {
                // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:118-123
                s_range[1] = s as i32;
                return totalhits;
            }
        }

        s += 1;
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:125-127
    s_range[1] = s as i32;
    totalhits
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:76-77 and :110
// NCBI's hit keeps its offset from the chunk's first letter (`Uint4`, below 0 before the chunk
// for a range of masks stored out of order).
/// The hits of a scan of the frame's letters from `lead` letters before the chunk at the chunk's
/// offsets: each subject offset less `lead`, wrapping as NCBI's `Uint4`.
#[cold]
#[inline(never)]
pub(crate) fn x_pairs_at_chunk(pairs: &mut [OffsetPair], lead: usize) {
    let lead = lead as u32;
    for pair in pairs {
        pair.s_off = pair.s_off.wrapping_sub(lead);
    }
}

#[cfg(test)]
#[path = "blast_aascan_tests.rs"]
mod tests;
