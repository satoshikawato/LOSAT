//! Subject scanning for TBLASTX
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:48-131
//!
//! This module contains the subject scanning functions that iterate through
//! subject sequences and find k-mer hits against the lookup table.

use super::lookup::{
    BackboneCell, BlastAaLookupTable, XCell, XHit, AA_HITS_PER_CELL, PV_ARRAY_BTS, PV_ARRAY_MASK,
};
use super::scan::OffsetPair;

// NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_def.h:141-150
pub(crate) use super::scan::OffsetPair as BlastOffsetPair;

// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:518-552 (NCBI adds
// `diag->offset` to the subject offset of each hit it tests)
/// What a scan adds to every subject offset it writes; its scan range has none. TBLASTX's unit path
/// adds a part of its diagonal offset (`u32`; x_pair_par.rs `XHitCtx::bias`); every other caller
/// adds nothing (`XNoBase`, a type without a value: its instance has neither an argument nor an
/// addition for it).
pub(crate) trait XScanBase: Copy {
    fn get(self) -> u32;
}

/// No base: the scans of every program but TBLASTX's unit path.
#[derive(Clone, Copy)]
pub(crate) struct XNoBase;

impl XScanBase for XNoBase {
    #[inline(always)]
    fn get(self) -> u32 {
        0
    }
}

impl XScanBase for u32 {
    #[inline(always)]
    fn get(self) -> u32 {
        self
    }
}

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
fn assert_scan_output_bounds(array_size: i32, offset_pairs_len: usize) {
    assert!(
        array_size >= 0 && (array_size as usize) <= offset_pairs_len,
        "array_size exceeds offset_pairs slice"
    );
}

/// The offsets `(s_range[1], s_range[2])` of a scan range whose words all lie in a subject of
/// `subject_len` letters, checked once per range: both are non-negative and the last word's
/// `word_length` letters end inside the subject. Every amino-acid scan checks its range here
/// (no NCBI counterpart: NCBI's callers keep the range inside the subject and its scan reads it
/// unchecked).
#[inline(always)]
pub(crate) fn assert_scan_range_bounds(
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

// No NCBI counterpart: NCBI reads the cell of a set bit without a check
// (c++/src/algo/blast/core/blast_aascan.c:89-97).
/// The backbone cell of the word `index`, whose presence bit is set. The builders set no bit past
/// the backbone, so a bit there is a broken table (a LOSAT bug): the scan stops instead of
/// dropping the word's hits. Checked per hit, not per word.
#[inline(always)]
fn x_hit_cell<C>(backbone: &[C], index: usize) -> &C {
    assert!(
        index < backbone.len(),
        "presence vector bit {index} set past the lookup backbone of {} cells",
        backbone.len()
    );
    &backbone[index]
}

// NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_lookup.h:55-57 (PV_TEST)
// NCBI reads the presence vector without a check. A letter code above 27 (no translated frame,
// query or database sequence holds one) puts its high bits into the word's index, which can then
// lie past NCBI's presence vector; LOSAT's covers every index the mask allows (`x_pv_words`).
/// A table as every amino-acid scan reads it (the reference scans here, the branch-free scans of
/// `x_aascan_bf.rs`, `x_scan_bf.rs` and `blastp/x_seed_fused.rs`): its presence vector, backbone,
/// index mask and word shape, through the table itself. `new` checks once that the word size is
/// at least 1 and that the presence vector has the entry of every masked word
/// (`pv.len() > mask >> 5`, as every builder sizes it: `x_pv_words`), so a word's index, masked
/// by `mask` (`index <= mask`), reads its entry without a further check, whatever letter codes
/// the subject holds; the table is borrowed shared, so what `new` checked holds while this lives.
/// The entries past NCBI's hold no bit, so such a word has no hit. The reference scans check the
/// cell of a set bit per hit (`x_hit_cell`). One reference, so the scans pass it in a register
/// and keep no copy of the table's fields.
pub(crate) struct XScanCells<'a, C: XCell>(&'a BlastAaLookupTable<C>);

impl<C: XCell> Clone for XScanCells<'_, C> {
    #[inline(always)]
    fn clone(&self) -> Self {
        *self
    }
}

impl<C: XCell> Copy for XScanCells<'_, C> {}

impl<'a, C: XCell> XScanCells<'a, C> {
    #[inline(always)]
    pub(crate) fn new(lookup: &'a BlastAaLookupTable<C>) -> Self {
        assert!(
            lookup.word_length as usize >= 1,
            "lookup word_length must be at least 1"
        );
        let mask = lookup.mask as usize;
        if lookup.pv.len() <= mask >> PV_ARRAY_BTS {
            x_pv_short(lookup.pv.len(), mask);
        }
        Self(lookup)
    }

    /// The index mask of the table's words.
    #[inline(always)]
    pub(crate) fn mask(self) -> usize {
        self.0.mask as usize
    }

    /// The table's presence vector: its entry `index >> 5` is readable for every
    /// `index <= self.mask()` (checked by `new`).
    #[inline(always)]
    pub(crate) fn pv(self) -> &'a [u32] {
        &self.0.pv
    }

    /// `pv()`'s first entry.
    #[inline(always)]
    pub(crate) fn pv_ptr(self) -> *const u32 {
        self.0.pv.as_ptr()
    }

    /// The table's backbone cells.
    #[inline(always)]
    pub(crate) fn backbone(self) -> &'a [C] {
        &self.0.backbone
    }

    /// The table's word size, at least 1 (checked by `new`).
    #[inline(always)]
    pub(crate) fn word_length(self) -> usize {
        self.0.word_length as usize
    }

    /// The table's letter width in bits.
    #[inline(always)]
    pub(crate) fn charsize(self) -> usize {
        self.0.charsize as usize
    }

    /// The table.
    #[inline(always)]
    pub(crate) fn table(self) -> &'a BlastAaLookupTable<C> {
        self.0
    }
}

/// The stop of a table whose presence vector lacks the entries of masked words (a broken table:
/// every builder sizes it with `x_pv_words`; a LOSAT bug), out of the scans.
#[cold]
#[inline(never)]
fn x_pv_short(entries: usize, mask: usize) -> ! {
    panic!("presence vector of {entries} entries does not cover the lookup mask {mask:#x}")
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:83-124 (the loop over the
// words of one range, shared by `s_blast_aa_scan_subject` and `s_blast_aa_scan_subject_one_range`)
/// The hits of the words of one scan range of the table `cells`: `letters[k]` is
/// the last letter of the word at subject offset `s_first + k`, and `index` holds the word's
/// first letters before `letters[0]` comes in. Writes each hit word's pairs to the front of `free` (the free part of the caller's
/// `offset_pairs`) and returns how many entries of `free` it left unwritten, with the offset of the
/// first word whose hits do not fit (NCBI's early return; `None`: every word's hits fit). `s_first`
/// only names the words (`XScanBase` moves it). Both are
/// below 2^31 (`free` is at most the caller's `i32` `array_size` long, and the offset lies in the
/// caller's `i32` scan range), so they come back as `u32`s, in registers.
///
/// A cell's hit count is read as a `usize`: a negative count (a broken table) is then larger than
/// any slice, so it takes the overflow branch and fails the cursor check there (a stop, as a
/// cursor past the overflow array), never the space test, whose early return would make the
/// caller scan the same word again.
///
/// Out of line: inside its callers' range loops the register allocator kept the loop's table
/// pointers on the stack.
#[inline(never)]
fn x_scan_words(
    cells: XScanCells<'_, BackboneCell>,
    letters: &[u8],
    s_first: usize,
    mut index: usize,
    free: &mut [OffsetPair],
) -> (u32, Option<u32>) {
    let charsize = cells.charsize();
    let (pv, backbone, mask) = (cells.pv(), cells.backbone(), cells.mask());
    let overflow = &cells.table().overflow[..];
    let mut rest = free;
    // A pointer loop: the word's offset is formed from the letters left only on a hit.
    let s_end = s_first + letters.len();
    let mut next = letters.iter();
    while let Some(&ch) = next.next() {
        // Advance the lookup index incrementally with the next residue (`ComputeTableIndexIncremental`).
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:85-87
        // NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_lookup.h:121-127
        index = ((index << charsize) | ch as usize) & mask;

        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:89-93
        // NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_lookup.h:55-57
        // SAFETY: `index <= mask` (masked above), so `index >> 5 <= mask >> 5 < pv.len()`
        // (`XScanCells::new` checked it for this `mask`).
        let bits = unsafe { *pv.get_unchecked(index >> PV_ARRAY_BTS) };
        if bits & (1u32 << (index & PV_ARRAY_MASK)) == 0 {
            continue;
        }
        let cell = x_hit_cell(backbone, index);
        let s = s_end - 1 - next.len();
        // NCBI BlastOffsetPair uses Uint4 offsets.
        // NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_def.h:141-150
        let s_off = s as u32;
        let count = cell.num_used as usize;
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:95-123 (the space
        // test `numhits <= array_size - totalhits`, then the copy from the cell or the overflow
        // array; the early return where the hits do not fit)
        if count <= AA_HITS_PER_CELL {
            if count > rest.len() {
                return (rest.len() as u32, Some(s_off));
            }
            let (dest, tail) = std::mem::take(&mut rest).split_at_mut(count);
            x_put_pairs(dest, &cell.entries[..count], s_off);
            rest = tail;
        } else {
            let cursor = cell.cursor();
            let Some(src) = cursor
                .checked_add(count)
                .and_then(|end| overflow.get(cursor..end))
            else {
                x_overflow_run_past_end()
            };
            if count > rest.len() {
                return (rest.len() as u32, Some(s_off));
            }
            let (dest, tail) = std::mem::take(&mut rest).split_at_mut(count);
            x_put_pairs(dest, src, s_off);
            rest = tail;
        }
    }
    (rest.len() as u32, None)
}

/// The pairs of one hit word: each query offset of `src` with the word's subject offset.
#[inline(always)]
fn x_put_pairs(dest: &mut [OffsetPair], src: &[i32], s_off: u32) {
    for (pair, &q) in dest.iter_mut().zip(src) {
        *pair = OffsetPair {
            q_off: q as u32,
            s_off,
        };
    }
}

/// The stop of a cell whose run lies past the overflow array, or whose count is negative (a
/// broken table, a LOSAT bug), out of the scans' loops.
#[cold]
#[inline(never)]
fn x_overflow_run_past_end() -> ! {
    panic!("overflow cell cursor exceeds lookup overflow slice")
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
    s_blast_aa_scan_subject_at(
        lookup,
        subject,
        seq_ranges,
        offset_pairs,
        array_size,
        s_range,
        XNoBase,
    )
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:48-131 (as above)
/// `s_blast_aa_scan_subject` with `base` added to every subject offset it writes (`XScanBase`).
#[inline(always)]
pub(crate) fn s_blast_aa_scan_subject_at<B: XScanBase>(
    lookup: &BlastAaLookupTable,
    subject: &[u8],
    seq_ranges: &[(i32, i32)],
    offset_pairs: &mut [OffsetPair],
    array_size: i32,
    s_range: &mut [i32; 3],
    base: B,
) -> i32 {
    let mut totalhits: i32 = 0;

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:64-73
    let word_length = lookup.word_length as usize;
    let word_length_i32 = lookup.word_length;
    let lut_word_length_i32 = lookup.word_length;
    let charsize = lookup.charsize as usize;
    assert_scan_output_bounds(array_size, offset_pairs.len());
    let cells = XScanCells::new(lookup);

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

        // Walk subject positions from `s_first` through `s_last` inclusive: the last letters of
        // their words (`s_last + word_length <= subject.len()`, and the range holds a word).
        let letters = &subject[s_first + word_length - 1..s_last + word_length];
        let free = &mut offset_pairs[totalhits as usize..array_size as usize];
        let first = s_first + base.get() as usize;
        let (left, stop) = x_scan_words(cells, letters, first, index, free);
        // `free` was `offset_pairs[totalhits..array_size]`, and `left` of it stays unwritten.
        totalhits = array_size - left as i32;
        if let Some(s) = stop {
            // Output buffer is full: record where the scan stopped and return
            // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:118-123
            s_range[1] = (s - base.get()) as i32;
            return totalhits;
        }

        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:126-127
        s_range[1] = (s_last + 1) as i32;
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
/// pairs in the same order, the same early return when `offset_pairs` is full, and the same
/// checks (`assert_scan_output_bounds`, `XScanCells::new`, `assert_scan_range_bounds`,
/// `x_hit_cell`), so it stops where that scan stops and finds no hit for a word of letter codes
/// past the alphabet where that scan finds none.
pub(crate) fn x_blast_aa_scan_subject_cells<C: XCell>(
    lookup: &BlastAaLookupTable<C>,
    subject: &[u8],
    seq_ranges: &[(i32, i32)],
    offset_pairs: &mut [OffsetPair],
    array_size: i32,
    s_range: &mut [i32; 3],
) -> i32 {
    let mut totalhits: i32 = 0;
    assert_scan_output_bounds(array_size, offset_pairs.len());
    let cells = XScanCells::new(lookup);
    let (word_length, charsize, mask) = (cells.word_length(), cells.charsize(), cells.mask());
    while determine_scanning_offsets(seq_ranges, lookup.word_length, lookup.word_length, s_range) {
        let (s_first, s_last) = assert_scan_range_bounds(subject.len(), word_length, s_range);
        let mut index: usize = 0;
        for &ch in &subject[s_first..s_first + word_length - 1] {
            index = (index << charsize) | ch as usize;
        }
        let mut s = s_first;
        while s <= s_last {
            index = ((index << charsize) | subject[s + word_length - 1] as usize) & mask;
            // `index <= mask`, so the entry is in `cells.pv()` (`XScanCells::new`).
            if cells.pv()[index >> PV_ARRAY_BTS] & (1u32 << (index & PV_ARRAY_MASK)) != 0 {
                let cell = x_hit_cell(cells.backbone(), index);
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

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:67-73
    let word_length = lookup.word_length as usize;
    let charsize = lookup.charsize as usize;
    assert_scan_output_bounds(array_size, offset_pairs.len());
    let cells = XScanCells::new(lookup);

    let (s_first, s_last) = assert_scan_range_bounds(subject.len(), word_length, s_range);

    // NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_lookup.h:96-107
    let mut index: usize = 0;
    for i in 0..(word_length - 1) {
        // SAFETY: `assert_scan_range_bounds` checked `s_last + word_length <= subject.len()`
        // and `s_first <= s_last`, so `s_first + i < subject.len()`.
        let ch = unsafe { *subject.get_unchecked(s_first + i) } as usize;
        index = (index << charsize) | ch;
    }

    // The last letters of the words at `s_first..=s_last` (`s_first <= s_last` above).
    let letters = &subject[s_first + word_length - 1..s_last + word_length];
    let free = &mut offset_pairs[..array_size as usize];
    let (left, stop) = x_scan_words(cells, letters, s_first, index, free);
    // `free` was `offset_pairs[..array_size]`, and `left` of it stays unwritten.
    let totalhits = array_size - left as i32;
    if let Some(s) = stop {
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:118-123
        s_range[1] = s as i32;
        return totalhits;
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:125-127
    s_range[1] = (s_last + 1) as i32;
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
