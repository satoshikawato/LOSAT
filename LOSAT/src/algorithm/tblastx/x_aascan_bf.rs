//! Tblastn's lookup scan without a branch on the presence
//! vector.
//!
//! Moved from `tblastn/x_scan_bf.rs` (SW6 item 3) so that `tblastx` depends on no later program:
//! the scan depends on `tblastx`'s lookup and `blast_aascan`, and tblastn, blastp and blastx use it.
//!
//! NCBI's scan (c++/src/algo/blast/core/blast_aascan.c:75-127, `s_BlastAaScanSubject`, kept
//! as `tblastx/blast_aascan.rs` `s_blast_aa_scan_subject_one_range`) tests the presence-vector
//! bit of every subject word and branches on it. On a genome searched with one protein the bit
//! is set at a hard-to-predict share of the words, and both NCBI and LOSAT spend about a quarter
//! of their cycles on mispredicted branches (perf-si-20261012 session 19, decision 169).
//!
//! Here the scan takes the subject in blocks of `X_BLOCK` words. For each word of a block it
//! writes the word's position and table index to a candidate list and advances the list's
//! length by the presence bit, with no branch; then it copies the hits of the listed words in
//! position order, exactly as NCBI's loop does, including the stop when the offset array has no
//! room for a word's hits: `s_range[1]` is then that word's position, so the next call resumes
//! there. The words after it in the block were looked at but not used; the next call looks at
//! them again. The offset pairs and the `s_range` values of every call are NCBI's.
//!
//! The hits of the listed words are copied a block at a time in two steps, without a branch on
//! whether a cell's hits are its own entries or a run of the overflow array (LOSAT_X_TBXCELLCOPY,
//! `tblastx/x_scan_bf.rs` `x_copy_block`). It writes up to three pairs after a cell's hits, so the
//! offset array must have `X_SCAN_BF_SLACK` entries after `array_size`; the entries past the
//! returned count are not part of the result. With `LOSAT_X_TBXCELLCOPY=0` a cell's own entries are
//! copied as `AA_HITS_PER_CELL` pairs, a run by a loop over its length.
//!
//! The unit path of every search scans with this loop where `tblastx/x_scan_byte.rs` does not (the former
//! switch `LOSAT_X_TBNSCANBF` graduated on 2026-10-26). With `LOSAT_X_STATS` set,
//! `main` prints `[X_STATS] TBNSCANBF units= calls=` at exit (the scan units of the unit path
//! scanned by this loop, and the scan calls they took; a call more than the unit's ranges is a stop
//! and resume), when the search scanned any. blastp keeps the
//! scan of `tblastx/blast_aascan.rs`; blastx calls this scan and the candidate loop
//! (`x_block_candidates`) always (LOSAT_X_BXSCANBF graduated 2026-10-26, `blastx/x_seed_scan.rs`); TBLASTX
//! scans the ranges of sparse tables with this loop under its own switch, LOSAT_X_TBXSCANBF
//! (`tblastx/x_scan_bf.rs`), but for the unit path's tables of 3-letter words where
//! `tblastx/x_scan_byte.rs` has its vector forms.

use crate::algorithm::tblastx::blast_aascan::{
    assert_scan_range_bounds, BlastOffsetPair, XNoBase, XScanBase, XScanCells,
};
use crate::algorithm::tblastx::lookup::{
    BlastAaLookupTable, XCell, AA_HITS_PER_CELL, PV_ARRAY_BTS, PV_ARRAY_MASK,
};
use crate::algorithm::tblastx::x_scan_bf::{x_cell_copy_call, x_copy_block};
use std::mem::MaybeUninit;
use std::sync::atomic::{AtomicU64, Ordering};

/// Subject words looked at before their hits are copied.
pub(crate) const X_BLOCK: usize = 256;

/// Offset-array entries needed after `array_size` (a cell's
/// hits are written as `AA_HITS_PER_CELL` pairs, also when the array is full; `x_scan_bf.rs`
/// `x_copy_block` writes one pair more, for cells of one hit or more).
pub(crate) const X_SCAN_BF_SLACK: usize = AA_HITS_PER_CELL;

// No NCBI counterpart: LOSAT_X_STATS counters that tell which scan ran; they do not change any
// value NCBI computes.
/// Scan units of the unit path and their scan calls, by `x_scan_one_range_bf`.
static UNITS: AtomicU64 = AtomicU64::new(0);
static CALLS: AtomicU64 = AtomicU64::new(0);

/// Whether the `[X_STATS] TBNSCANBF` counters are kept
/// (`LOSAT_X_STATS` set, `xstats::on`).
pub(crate) fn x_stats() -> bool {
    crate::utils::xstats::on()
}

/// Counts one scan unit and its `calls` for the
/// `[X_STATS] TBNSCANBF` line.
pub(crate) fn x_count_unit(calls: u64) {
    UNITS.fetch_add(1, Ordering::Relaxed);
    CALLS.fetch_add(calls, Ordering::Relaxed);
}

/// The `[X_STATS] TBNSCANBF` line (printed by `main` at exit) with `LOSAT_X_STATS`, when a
/// search scanned units of the unit path.
// No NCBI counterpart: prints the counters above; it does not change any value NCBI computes.
pub fn print_summary() {
    let units = UNITS.load(Ordering::Relaxed);
    let calls = CALLS.load(Ordering::Relaxed);
    if x_stats() && units > 0 {
        crate::report::ostream::diag_line!("[X_STATS] TBNSCANBF units={units} calls={calls}");
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:75-127
/// `s_blast_aa_scan_subject_one_range` with the presence test
/// made branch-free (see the module text). Same arguments, same result, same `s_range`, the same
/// checks of the range and the table (`assert_scan_range_bounds`, `XScanCells::new`, once per
/// call); `offset_pairs` must hold `array_size + X_SCAN_BF_SLACK` entries. Any letter codes give
/// that function's hits: a word's masked index reads its presence entry in bounds. `lookup` is an
/// uncompacted table (a compacted one goes to `x_scan_bf.rs` `x_scan_one_range_compact`; debug
/// builds refuse it here).
#[inline(always)]
pub(crate) fn x_scan_one_range_bf(
    lookup: &BlastAaLookupTable,
    subject: &[u8],
    offset_pairs: &mut [BlastOffsetPair],
    array_size: i32,
    s_range: &mut [i32; 3],
) -> i32 {
    x_scan_one_range_bf_at(lookup, subject, offset_pairs, array_size, s_range, XNoBase)
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:75-127 (as above)
/// `x_scan_one_range_bf` with `base` added to every subject offset it writes (`XScanBase`).
pub(crate) fn x_scan_one_range_bf_at<B: XScanBase>(
    lookup: &BlastAaLookupTable,
    subject: &[u8],
    offset_pairs: &mut [BlastOffsetPair],
    array_size: i32,
    s_range: &mut [i32; 3],
    base: B,
) -> i32 {
    let scan = if x_cell_copy_call() {
        x_scan_one_range_bf_by::<true, B>
    } else {
        x_scan_one_range_bf_by::<false, B>
    };
    scan(lookup, subject, offset_pairs, array_size, s_range, base)
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:75-127 (as above)
/// `x_scan_one_range_bf_at` with LOSAT_X_TBXCELLCOPY on or off (`COPY`).
pub(super) fn x_scan_one_range_bf_by<const COPY: bool, B: XScanBase>(
    lookup: &BlastAaLookupTable,
    subject: &[u8],
    offset_pairs: &mut [BlastOffsetPair],
    array_size: i32,
    s_range: &mut [i32; 3],
    base: B,
) -> i32 {
    if s_range[1] > s_range[2] {
        return 0;
    }
    assert!(
        array_size >= 0 && offset_pairs.len() >= array_size as usize + X_SCAN_BF_SLACK,
        "offset array of {} entries for array_size {array_size}",
        offset_pairs.len()
    );

    let cells = XScanCells::new(lookup);
    let word_length = cells.word_length();
    let charsize = cells.charsize();
    let (s_first, s_last) = assert_scan_range_bounds(subject.len(), word_length, s_range);
    debug_assert!(
        x_bits_in_backbone(lookup),
        "a presence bit past the backbone of {} cells (a compacted table: `x_scan_one_range_compact`)",
        lookup.backbone.len()
    );
    let backbone = lookup.backbone.as_ptr();
    let overflow = lookup.overflow.as_ptr();
    let dest = offset_pairs.as_mut_ptr();

    // NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_lookup.h:96-107 (ComputeTableIndex)
    let mut index: usize = 0;
    for i in 0..(word_length - 1) {
        // SAFETY: `s_first <= s_last` (returned above otherwise) and `s_last + word_length <=
        // subject.len()` (`assert_scan_range_bounds`), so `s_first + i < subject.len()`.
        let ch = unsafe { *subject.get_unchecked(s_first + i) } as usize;
        index = (index << charsize) | ch;
    }

    // Each candidate is `position << 32 | index`.
    let mut cand = [MaybeUninit::<u64>::uninit(); X_BLOCK];
    let mut totalhits: i32 = 0;
    let mut block_first = s_first;
    while block_first <= s_last {
        let block_last = s_last.min(block_first + X_BLOCK - 1);
        // SAFETY: `block_first <= block_last < block_first + X_BLOCK`, and `block_last + word_length
        // <= s_last + word_length <= subject.len()` (`assert_scan_range_bounds`).
        let n = unsafe {
            x_block_candidates(
                subject,
                cells,
                (block_first, block_last),
                &mut index,
                &mut cand,
                base,
            )
        };
        if COPY {
            // SAFETY: the first `n` candidates were written above. The presence bit of each is set,
            // so the backbone has a cell at its index (as below), of one hit or more: every builder
            // sets a bit only for a cell with hits. A cell of more than `AA_HITS_PER_CELL` hits has
            // its run inside the overflow array; the array has `X_SCAN_BF_SLACK` entries after
            // `array_size` (asserted above).
            let stop = unsafe {
                x_copy_block(
                    &cand,
                    n,
                    |ix| {
                        debug_assert!(ix < lookup.backbone.len());
                        backbone.add(ix)
                    },
                    &lookup.overflow,
                    dest,
                    &mut totalhits,
                    array_size,
                )
            };
            if let Some(s_off) = stop {
                // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:118-123
                s_range[1] = (s_off - base.get()) as i32;
                return totalhits;
            }
            block_first = block_last + 1;
            continue;
        }
        for c in &cand[..n] {
            // SAFETY: the first `n` candidates were written above.
            let c = unsafe { c.assume_init() };
            let s_off = (c >> 32) as u32;
            let ix = (c & 0xffff_ffff) as usize;
            debug_assert!(
                ix < lookup.backbone.len(),
                "presence bit {ix} past the backbone"
            );
            // SAFETY: a candidate's presence bit is set, and in an uncompacted table the cell of
            // the bit at `ix` is the backbone's cell `ix`: every builder sets a bit only for a
            // cell of its backbone (the bits past it stay 0: `x_pv_words`). A compacted table
            // (`x_scan_bf::x_compact`, the compacted tables of `x_pair_lut`) holds the cell of
            // a bit at its rank, so the cell at the bit's index is another one or lies past its
            // backbone; its callers scan it with `x_scan_one_range_compact` (`x_pair_par.rs`
            // `XGroup::scan`), and debug builds refuse one here once per call
            // (`x_bits_in_backbone`) and check every cell above.
            // This scan reads the cell without a check per hit, as NCBI's does
            // (blast_aascan.c:89-97); the reference scans check it per hit (`x_hit_cell`).
            let cell = unsafe { &*backbone.add(ix) };
            let numhits = cell.num_used;
            if numhits > array_size - totalhits {
                // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:118-123
                s_range[1] = (s_off - base.get()) as i32;
                return totalhits;
            }
            // SAFETY: `totalhits + numhits <= array_size` and the array has `X_SCAN_BF_SLACK`
            // entries after `array_size`, so both copies stay inside it; a cell of more than
            // `AA_HITS_PER_CELL` hits has its run of `numhits` entries inside the overflow array
            // (every builder lays them out so; debug builds check it).
            unsafe {
                let d = dest.add(totalhits as usize);
                if numhits as usize <= AA_HITS_PER_CELL {
                    for i in 0..AA_HITS_PER_CELL {
                        *d.add(i) = BlastOffsetPair {
                            q_off: cell.entries[i] as u32,
                            s_off,
                        };
                    }
                } else {
                    debug_assert!(cell.cursor() + numhits as usize <= lookup.overflow.len());
                    let src = overflow.add(cell.cursor());
                    for i in 0..numhits as usize {
                        *d.add(i) = BlastOffsetPair {
                            q_off: *src.add(i) as u32,
                            s_off,
                        };
                    }
                }
            }
            totalhits += numhits;
        }
        block_first = block_last + 1;
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:125-127
    s_range[1] = (s_last + 1) as i32;
    totalhits
}

// No NCBI counterpart: NCBI's backbone has a cell for every word (blast_aalookup.c:327-333), so
// its scan has no compacted table to refuse.
/// Whether every presence bit of `lookup` lies inside its backbone: true of every uncompacted
/// table (a builder sets a bit only for a cell of its backbone), false of a compacted one
/// (`x_scan_bf::x_compact`) unless its cells with entries are its first ones (the two layouts are
/// then the same). Reads the presence vector from its end to its last set bit; debug builds of
/// `x_scan_one_range_bf` check it once per call.
fn x_bits_in_backbone(lookup: &BlastAaLookupTable) -> bool {
    match lookup.pv.iter().rposition(|&word| word != 0) {
        None => true,
        Some(w) => {
            let last =
                (w << PV_ARRAY_BTS) + (PV_ARRAY_MASK - lookup.pv[w].leading_zeros() as usize);
            last < lookup.backbone.len()
        }
    }
}

/// The mask of a table of `word` 5-bit letters.
const fn x_mask_c5(word: usize) -> usize {
    (1 << (5 * word)) - 1
}

/// [`x_candidates`] for a table of `WORD` 5-bit letters and the mask `x_mask_c5(WORD)`, as a
/// counted loop over the new letters with the shifts and the mask as constants and the
/// candidate's position kept shifted: the same rolling index (`ComputeTableIndexIncremental`),
/// presence test and candidates.
///
/// # Safety
/// As [`x_block_candidates`], for a table of word size `WORD` whose mask is `x_mask_c5(WORD)`.
#[inline(always)]
unsafe fn x_candidates_c5<const WORD: usize, C: XCell, B: XScanBase>(
    subject: &[u8],
    cells: XScanCells<'_, C>,
    block: (usize, usize),
    index: &mut usize,
    cand: &mut [MaybeUninit<u64>; X_BLOCK],
    base: B,
) -> usize {
    debug_assert!(
        block.0 <= block.1 && block.1 - block.0 < X_BLOCK && block.1 + WORD <= subject.len()
    );
    debug_assert!(cells.word_length() == WORD && cells.mask() == x_mask_c5(WORD));
    let pv = cells.pv_ptr();
    let words = block.1 - block.0 + 1;
    // SAFETY: the new letter of the word at `s` is `subject[s + WORD - 1]`, read for
    // `s <= block.1`, and `block.1 + WORD <= subject.len()` (the caller's contract).
    let letters = unsafe { subject.as_ptr().add(block.0 + WORD - 1) };
    let out = cand.as_mut_ptr().cast::<u64>();
    let mut ix = *index;
    let mut n = 0usize;
    let mut position = (block.0 as u64 + u64::from(base.get())) << 32;
    for k in 0..words {
        // NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_lookup.h:121-127
        // SAFETY: as above.
        let new_char = unsafe { *letters.add(k) } as usize;
        ix = ((ix << 5) | new_char) & x_mask_c5(WORD);
        // NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_lookup.h:55-57 (PV_TEST)
        // SAFETY: `ix <= x_mask_c5(WORD)`, the table's mask, so its entry `ix >> 5` is in the
        // presence vector (`XScanCells::new`), whatever the letter codes.
        let bit = (unsafe { *pv.add(ix >> PV_ARRAY_BTS) } >> (ix & PV_ARRAY_MASK)) & 1;
        // SAFETY: `n <= k < X_BLOCK`.
        unsafe { out.add(n).write(position | ix as u64) };
        n += bit as usize;
        position += 1 << 32;
    }
    *index = ix;
    n
}

/// Writes the candidates of the words `block.0 ..= block.1`
/// (`position << 32 | index`, the position plus `base` (`XScanBase`), the list's length advanced by
/// the presence bit) and returns how
/// many; `index` is the rolling index of the word before `block.0` and becomes that of
/// `block.1`. The table's word size, letter width, mask and presence vector come from `cells`,
/// whose check (`XScanCells::new`) lets every masked index read its presence entry unchecked,
/// whatever the letter codes. The words read are those of NCBI's loop over the same positions
/// (`subject[s + word size - 1]` for every `s` of the block).
///
/// Out of line, one call per block: inlined into a scan, the loop shared the registers of the
/// scan's own loop, and how many it kept followed the scan's code around it (#2192's first form
/// cost blastp's AVX2 deferred instance, in the p4ab rows ps3 and dl2 of psiblast and
/// deltablast, two register moves per word and
/// the BF scan two stack reloads per word, with the same loop source). Out of line its
/// registers are its own in every caller.
///
/// # Safety
/// `block.0 <= block.1 < block.0 + X_BLOCK` and `block.1 + cells.word_length() <=
/// subject.len()`: `subject` holds the last letter of every word of the block.
#[inline(never)]
pub(crate) unsafe fn x_block_candidates<C: XCell, B: XScanBase>(
    subject: &[u8],
    cells: XScanCells<'_, C>,
    block: (usize, usize),
    index: &mut usize,
    cand: &mut [MaybeUninit<u64>; X_BLOCK],
    base: B,
) -> usize {
    // The tables of two to four 5-bit letters (every table of these word sizes that the builders
    // make) with the shifts and the mask as constants; words of one letter take the general loop.
    let c5 = |word| {
        cells.word_length() == word && cells.charsize() == 5 && cells.mask() == x_mask_c5(word)
    };
    // SAFETY: the caller's contract is that of the candidate loops, each called for the table
    // shape it reads (`x_candidates_c5::<WORD>` only when `c5(WORD)`).
    unsafe {
        if c5(3) {
            x_candidates_c5::<3, C, B>(subject, cells, block, index, cand, base)
        } else if c5(4) {
            x_candidates_c5::<4, C, B>(subject, cells, block, index, cand, base)
        } else if c5(2) {
            x_candidates_c5::<2, C, B>(subject, cells, block, index, cand, base)
        } else {
            x_candidates(subject, cells, block, index, cand, base)
        }
    }
}

/// [`x_block_candidates`] for any table shape, read from `cells`.
///
/// # Safety
/// As [`x_block_candidates`].
#[inline(always)]
unsafe fn x_candidates<C: XCell, B: XScanBase>(
    subject: &[u8],
    cells: XScanCells<'_, C>,
    block: (usize, usize),
    index: &mut usize,
    cand: &mut [MaybeUninit<u64>; X_BLOCK],
    base: B,
) -> usize {
    let (word_length, charsize) = (cells.word_length(), cells.charsize());
    debug_assert!(
        block.0 <= block.1 && block.1 - block.0 < X_BLOCK && block.1 + word_length <= subject.len()
    );
    let (pv, mask) = (cells.pv_ptr(), cells.mask());
    let mut ix = *index;
    let mut n = 0usize;
    // `block.1 + 1` does not wrap (`block.1 + word_length <= subject.len()`), and a half-open
    // range has no exhausted flag to test per word.
    for s in block.0..block.1 + 1 {
        // NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_lookup.h:121-127
        // SAFETY: `s <= block.1` and `block.1 + word_length <= subject.len()` (the caller's
        // contract), with `word_length >= 1` (`XScanCells::new`).
        let new_char = unsafe { *subject.get_unchecked(s + word_length - 1) } as usize;
        ix = ((ix << charsize) | new_char) & mask;
        // NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_lookup.h:55-57 (PV_TEST)
        // SAFETY: `ix <= mask`, so its entry `ix >> 5` is in the presence vector
        // (`XScanCells::new`), whatever the letter codes.
        let bit = (unsafe { *pv.add(ix >> PV_ARRAY_BTS) } >> (ix & PV_ARRAY_MASK)) & 1;
        // SAFETY: `n <= s - block.0 < X_BLOCK`.
        unsafe {
            cand.get_unchecked_mut(n)
                .write(((s as u64 + u64::from(base.get())) << 32) | ix as u64);
        }
        n += bit as usize;
    }
    *index = ix;
    n
}
