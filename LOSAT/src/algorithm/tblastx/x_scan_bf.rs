//! EXPERIMENT (LOSAT_X_TBXSCANBF): TBLASTX's lookup scan without a branch on the presence
//! vector.
//!
//! NCBI's scan (c++/src/algo/blast/core/blast_aascan.c:48-131, `s_BlastAaScanSubject`, kept as
//! `blast_aascan.rs` `s_blast_aa_scan_subject`) walks the subject's ranges with
//! `s_DetermineScanningOffsets` (masksubj.inl:43-58) and tests the presence-vector bit of every
//! word of a range. Here each range is scanned by tblastn's branch-free loop
//! (`tblastx/x_aascan_bf.rs` `x_scan_one_range_bf`; its module text gives how
//! it keeps NCBI's pairs and its stop for room). The ranges are walked as NCBI walks them and the
//! room left after the earlier ranges of a call is passed on, so every call returns NCBI's pairs
//! and `s_range`. The offset array must have `X_SCAN_BF_SLACK` entries after `array_size`
//! (`x_offset_pairs_len`); the entries past the returned count are not part of the result.
//!
//! The branch-free loop gains where the presence bit is set at a hard-to-predict share of the
//! subject words: on the tables of short queries. A table that holds words in half of its cells
//! or more (a translated query of more than about 60 kb: every word of the 25 common letters is
//! then in it) has its bit set at nearly every subject word, the branch is predicted, and the
//! list costs more than it saves; such a table keeps NCBI's loop (`x_scan_bf_for`, decided once
//! per table). Measured on the workstation (perf-si-20261012 session SCANBF-1, one thread, the
//! first L kb of MelaMJNV x PemoMJNVA): time with the branch-free loop over NCBI's loop 0.73 at
//! 2 and 5 kb (presence density 0.16-0.29 of the cells), 0.81 at 10 kb (0.37), 0.91 at 20 kb
//! (0.44), 0.98 at 40 kb (0.49), 1.000 at 80 kb (0.51), 1.004-1.007 from 160 kb (0.53).
//!
//! A group table of the unit path that this loop scans keeps only its cells with entries
//! (`x_compact`; `x_pair_par.rs` `XGroup::new`): every group had a backbone of 28,540 cells of 16
//! bytes, and on short query groups (50 cDNAs against a genome: entries in 8-50 % of the cells)
//! those were most of the batch's memory. `x_scan_subject_compact` scans such a table: the same
//! candidates from the same presence vector, and the cell of a candidate's index found by the
//! rank of its presence bit. The reference frame loop's table keeps its full backbone.
//!
//! The switch is read once; it is in the strict set (`utils/xswitch.rs`: on by default, `=0`
//! turns it off). It acts on the scans of the unit path (`x_pair_par.rs`)
//! and of the reference frame loop (`blast_engine/word_finder.rs`).

use super::blast_aascan::{
    assert_scan_range_bounds, determine_scanning_offsets, s_blast_aa_scan_subject_at,
    BlastOffsetPair, XScanBase, XScanCells,
};
use super::lookup::{
    BackboneCell, BlastAaLookupTable, AA_HITS_PER_CELL, PV_ARRAY_BTS, PV_ARRAY_MASK,
};
use super::x_aascan_bf::{x_block_candidates, x_scan_one_range_bf_at, X_BLOCK, X_SCAN_BF_SLACK};
use std::mem::MaybeUninit;

// No NCBI counterpart: reads LOSAT_X_TBXSCANBF once (a switch of the strict set).
/// EXPERIMENT (LOSAT_X_TBXSCANBF): whether TBLASTX scans with `x_scan_subject_bf`.
pub(crate) fn x_tbx_scan_bf() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| crate::utils::xswitch::on("LOSAT_X_TBXSCANBF"))
}

// No NCBI counterpart: the length of LOSAT's offset array (NCBI allocates `array_size` entries,
// lookup_wrap.c GetOffsetArraySize).
/// EXPERIMENT (LOSAT_X_TBXSCANBF): the offset-array length for `array_size` entries, with
/// `X_SCAN_BF_SLACK` more when the switch is on.
pub(crate) fn x_offset_pairs_len(array_size: i32) -> usize {
    let slack = if x_tbx_scan_bf() { X_SCAN_BF_SLACK } else { 0 };
    // EXPERIMENT (LOSAT_X_TBXSCANBYTE): the scan on presence bytes writes up to
    // `X_SCAN_BYTE_SLACK` entries past `array_size`.
    let slack = if x_tbx_scan_byte().on() {
        slack.max(crate::algorithm::tblastx::x_scan_byte::X_SCAN_BYTE_SLACK)
    } else {
        slack
    };
    array_size.max(0) as usize + slack
}

// No NCBI counterpart: reads LOSAT_X_TBXSCANBYTE once (a switch of the strict set) and detects CPU
// features.
/// EXPERIMENT (LOSAT_X_TBXSCANBYTE): how the unit path scans a group table of the full backbone
/// (the tables NCBI's loop scanned): tblastn's scan on presence bytes (`x_scan_byte::x_mode`). Not
/// its vector forms on aarch64: nearly every word of these tables is a candidate, and searches took
/// x1.01-1.03 of the time with NCBI's loop, which stays (`Sparse`: no such table is sparse).
pub(crate) fn x_tbx_scan_byte() -> crate::algorithm::tblastx::x_scan_byte::XScanByte {
    use crate::algorithm::tblastx::x_scan_byte::{x_mode, XScanByte};
    static MODE: std::sync::OnceLock<XScanByte> = std::sync::OnceLock::new();
    *MODE.get_or_init(|| match x_mode("LOSAT_X_TBXSCANBYTE") {
        XScanByte::On { vector: true } if cfg!(target_arch = "aarch64") => XScanByte::Sparse,
        mode => mode,
    })
}

// No NCBI counterpart: chooses LOSAT's scan for a table, once per table.
/// EXPERIMENT (LOSAT_X_TBXSCANBYTE): whether `x_tbx_scan_byte` scans `lookup` on presence bytes
/// (on, the table `fits`, sparse if the mode asks; decided from `pv`, `x_table_takes`), else
/// NCBI's loop. The unit path makes the bytes after it has built the batch's tables
/// (`x_tbx_presence`).
pub(crate) fn x_tbx_scans_byte(lookup: &BlastAaLookupTable) -> bool {
    let mode = x_tbx_scan_byte();
    if !mode.on() {
        return false;
    }
    let taken = crate::algorithm::tblastx::x_scan_byte::x_table_takes(mode, lookup);
    crate::utils::xreach::x_reach!("LOSAT_X_TBXSCANBYTE", taken);
    taken
}

// No NCBI counterpart: the presence bytes of a table, made once per table.
/// EXPERIMENT (LOSAT_X_TBXSCANBYTE): the presence bytes of a table `x_tbx_scans_byte` took. The
/// unit path makes them once every table of the batch is built (`x_pair_par.rs`
/// `XPairPar::prepare`), not between the tables (`XGroup::presence`), and frees them with the
/// table.
pub(crate) fn x_tbx_presence(
    lookup: &BlastAaLookupTable,
) -> crate::algorithm::tblastx::x_scan_byte::XPresence {
    crate::algorithm::tblastx::x_scan_byte::x_build_presence(lookup)
}

// No NCBI counterpart: the record of `LOSAT_X_REACH` for a table `x_tbx_presence` is not asked
// about (the branch-free scan takes it).
/// EXPERIMENT (LOSAT_X_TBXSCANBYTE): records a group table that keeps the scan before.
pub(crate) fn x_reach_scan_byte_not_taken() {
    if x_tbx_scan_byte().on() {
        crate::utils::xreach::x_reach!("LOSAT_X_TBXSCANBYTE", false);
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:75-130 (cited at `x_scan_subject_bf`).
/// EXPERIMENT (LOSAT_X_TBXSCANBYTE): `s_blast_aa_scan_subject` with each range scanned by
/// `x_scan_one_range_byte` on `presence` (`x_tbx_presence`). Same arguments, same result, same
/// `s_range`; `offset_pairs` must hold `array_size + X_SCAN_BYTE_SLACK` entries.
#[allow(clippy::too_many_arguments)]
pub(crate) fn x_scan_subject_byte(
    lookup: &BlastAaLookupTable,
    presence: &crate::algorithm::tblastx::x_scan_byte::XPresence,
    subject: &[u8],
    seq_ranges: &[(i32, i32)],
    offset_pairs: &mut [BlastOffsetPair],
    array_size: i32,
    s_range: &mut [i32; 3],
    base: u32,
) -> i32 {
    let mode = x_tbx_scan_byte();
    let word_length = lookup.word_length;
    let mut totalhits: i32 = 0;
    while determine_scanning_offsets(seq_ranges, word_length, word_length, s_range) {
        let s_last = s_range[2];
        totalhits += crate::algorithm::tblastx::x_scan_byte::x_scan_one_range_byte_at(
            mode,
            lookup,
            presence,
            subject,
            &mut offset_pairs[totalhits as usize..],
            array_size - totalhits,
            s_range,
            base,
        );
        if s_range[1] <= s_last {
            return totalhits;
        }
    }
    totalhits
}

// No NCBI counterpart: chooses between two scans with the same result (module text).
/// EXPERIMENT (LOSAT_X_TBXSCANBF): whether `lookup` is scanned by `x_scan_subject_bf`: the switch is
/// on and fewer than half of the table's backbone cells have their presence bit set.
pub(crate) fn x_scan_bf_for(lookup: &BlastAaLookupTable) -> bool {
    let branch_free = x_scan_bf_choice(lookup);
    x_reach_scan_bf(branch_free);
    branch_free
}

// No NCBI counterpart: the choice of `x_scan_bf_for` without the record of `LOSAT_X_REACH`, for
// the table of the reference frame loop, which is recorded for a batch without the unit path
// (`blast_engine/seed_tables.rs` `scan_tables`).
/// EXPERIMENT (LOSAT_X_TBXSCANBF): `x_scan_bf_for` without the record of `LOSAT_X_REACH`.
pub(crate) fn x_scan_bf_choice(lookup: &BlastAaLookupTable) -> bool {
    x_tbx_scan_bf() && x_table_sparse(lookup)
}

// No NCBI counterpart: `x_scan_bf_choice` from the counts a builder has before it lays a table
// out (`x_pair_lut.rs` `x_build_group`, which lays such a table out compacted, `x_compact`).
/// EXPERIMENT (LOSAT_X_TBXSCANBF): `x_scan_bf_choice` of a table of `cells` backbone cells with
/// entries in `used` of them.
pub(crate) fn x_scan_bf_takes(used: usize, cells: usize) -> bool {
    x_tbx_scan_bf() && 2 * used < cells
}

// No NCBI counterpart: records the side the switch took for a table that is scanned
// (`LOSAT_X_REACH`).
/// EXPERIMENT (LOSAT_X_TBXSCANBF): with the switch on, records whether the table scanned with
/// the branch-free loop (`branch_free`) or with NCBI's.
pub(crate) fn x_reach_scan_bf(branch_free: bool) {
    if x_tbx_scan_bf() {
        crate::utils::xreach::x_reach!("LOSAT_X_TBXSCANBF", branch_free);
    }
}

// No NCBI counterpart (module text).
/// EXPERIMENT (LOSAT_X_TBXSCANBF): fewer than half of the table's backbone cells have their
/// presence bit set.
fn x_table_sparse(lookup: &BlastAaLookupTable) -> bool {
    let set: u64 = lookup
        .x_backbone_pv()
        .iter()
        .map(|word| word.count_ones() as u64)
        .sum();
    2 * set < lookup.backbone.len() as u64
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:504-505
/// EXPERIMENT (LOSAT_X_TBXSCANBF): `s_blast_aa_scan_subject`, or `x_scan_subject_bf` when
/// `branch_free` (`x_scan_bf_for` of the table; the offset array then from `x_offset_pairs_len`).
#[inline]
pub(crate) fn x_scan_subject<B: XScanBase>(
    branch_free: bool,
    lookup: &BlastAaLookupTable,
    subject: &[u8],
    seq_ranges: &[(i32, i32)],
    offset_pairs: &mut [BlastOffsetPair],
    array_size: i32,
    s_range: &mut [i32; 3],
    base: B,
) -> i32 {
    if branch_free {
        x_scan_subject_bf(
            lookup,
            subject,
            seq_ranges,
            offset_pairs,
            array_size,
            s_range,
            base,
        )
    } else {
        s_blast_aa_scan_subject_at(
            lookup,
            subject,
            seq_ranges,
            offset_pairs,
            array_size,
            s_range,
            base,
        )
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:75-130
/// EXPERIMENT (LOSAT_X_TBXSCANBF): `s_blast_aa_scan_subject` with each range scanned by
/// `x_scan_one_range_bf`. Same arguments, same result, same `s_range`; `offset_pairs` must hold
/// `array_size + X_SCAN_BF_SLACK` entries.
pub(crate) fn x_scan_subject_bf<B: XScanBase>(
    lookup: &BlastAaLookupTable,
    subject: &[u8],
    seq_ranges: &[(i32, i32)],
    offset_pairs: &mut [BlastOffsetPair],
    array_size: i32,
    s_range: &mut [i32; 3],
    base: B,
) -> i32 {
    let word_length = lookup.word_length;
    let mut totalhits: i32 = 0;
    while determine_scanning_offsets(seq_ranges, word_length, word_length, s_range) {
        let s_last = s_range[2];
        // The room left after the earlier ranges, at the first free entry (blast_aascan.c:95-97:
        // `numhits <= (array_size - totalhits)`, `offset_pairs[i + totalhits]`).
        totalhits += x_scan_one_range_bf_at(
            lookup,
            subject,
            &mut offset_pairs[totalhits as usize..],
            array_size - totalhits,
            s_range,
            base,
        );
        if s_range[1] <= s_last {
            // Stopped for room at word `s_range[1]` (blast_aascan.c:118-123).
            return totalhits;
        }
    }
    totalhits
}

// No NCBI counterpart: the layout of a sparse group table of the unit path (`x_pair_par.rs`
// `XGroup`). NCBI's backbone has a cell for every word (blast_aalookup.c:327-333, `bbc` is
// a `calloc` of `lookup->backbone_size` elements); a group table of a short query group has entries in a
// tenth to a half of them (the tables `x_scan_bf_for` sends to the branch-free loop), and the
// empty cells were most of its memory. The kept cells, their entries, the overflow array and
// the presence vector are the table's; only the empty cells go.
/// Drops the cells without entries from `lookup`'s backbone, which then holds the cells whose
/// presence bit is set, in index order, and returns the presence-vector rank of the table:
/// `rank[w]` is the number of presence bits set in the words before word `w`, so the cell of
/// index `i` is the one at `rank[i >> 5]` plus the number of bits of word `i >> 5` below bit
/// `i & 31` (`x_scan_subject_compact`).
pub(crate) fn x_compact(lookup: &mut BlastAaLookupTable) -> Vec<u32> {
    let rank = x_rank(&lookup.pv);
    let kept = x_rank_end(&lookup.pv, &rank);
    let mut cells: Vec<BackboneCell> = Vec::with_capacity(kept);
    cells.extend(lookup.backbone.iter().filter(|cell| cell.num_used > 0));
    assert_eq!(
        cells.len(),
        kept,
        "a presence bit for every cell with entries"
    );
    lookup.backbone = cells.into();
    rank
}

// No NCBI counterpart (`x_compact`).
/// The presence-vector rank of `pv`: entry `w` is the number of bits set in the words before `w`.
pub(crate) fn x_rank(pv: &[u32]) -> Vec<u32> {
    let mut rank = Vec::with_capacity(pv.len());
    let mut set = 0u32;
    for &word in pv {
        rank.push(set);
        set += word.count_ones();
    }
    rank
}

// No NCBI counterpart (`x_compact`).
/// The number of bits set in `pv` (`rank` = `x_rank(pv)`): the cells of the compacted table.
pub(crate) fn x_rank_end(pv: &[u32], rank: &[u32]) -> usize {
    match (pv.last(), rank.last()) {
        (Some(&word), Some(&before)) => before as usize + word.count_ones() as usize,
        _ => 0,
    }
}

// No NCBI counterpart: whether this CPU runs the compact scan's presence-vector rank with the
// popcnt instruction (the default x86-64 target has none, and `count_ones` is then a dozen
// instructions); both forms count the same bits.
#[cfg(target_arch = "x86_64")]
fn x_popcnt() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::arch::is_x86_feature_detected!("popcnt"))
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:75-130 (as above `x_scan_subject_bf`)
/// `x_scan_subject_bf` for a table compacted by `x_compact` (`rank` is the rank it returned):
/// the same words, the same cells, the same offset pairs and `s_range`; `offset_pairs` must hold
/// `array_size + X_SCAN_BF_SLACK` entries.
pub(crate) fn x_scan_subject_compact(
    lookup: &BlastAaLookupTable,
    rank: &[u32],
    subject: &[u8],
    seq_ranges: &[(i32, i32)],
    offset_pairs: &mut [BlastOffsetPair],
    array_size: i32,
    s_range: &mut [i32; 3],
    base: u32,
) -> i32 {
    #[cfg(target_arch = "x86_64")]
    if x_popcnt() {
        // SAFETY: the CPU has popcnt (`x_popcnt`).
        return unsafe {
            x_scan_subject_compact_popcnt(
                lookup,
                rank,
                subject,
                seq_ranges,
                offset_pairs,
                array_size,
                s_range,
                base,
            )
        };
    }
    x_scan_subject_compact_in(
        lookup,
        rank,
        subject,
        seq_ranges,
        offset_pairs,
        array_size,
        s_range,
        base,
    )
}

/// `x_scan_subject_compact_in` compiled with popcnt.
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "popcnt")]
unsafe fn x_scan_subject_compact_popcnt(
    lookup: &BlastAaLookupTable,
    rank: &[u32],
    subject: &[u8],
    seq_ranges: &[(i32, i32)],
    offset_pairs: &mut [BlastOffsetPair],
    array_size: i32,
    s_range: &mut [i32; 3],
    base: u32,
) -> i32 {
    x_scan_subject_compact_in(
        lookup,
        rank,
        subject,
        seq_ranges,
        offset_pairs,
        array_size,
        s_range,
        base,
    )
}

/// The ranges of `x_scan_subject_compact`, as `x_scan_subject_bf` walks them.
#[inline(always)]
fn x_scan_subject_compact_in(
    lookup: &BlastAaLookupTable,
    rank: &[u32],
    subject: &[u8],
    seq_ranges: &[(i32, i32)],
    offset_pairs: &mut [BlastOffsetPair],
    array_size: i32,
    s_range: &mut [i32; 3],
    base: u32,
) -> i32 {
    let word_length = lookup.word_length;
    let mut totalhits: i32 = 0;
    while determine_scanning_offsets(seq_ranges, word_length, word_length, s_range) {
        let s_last = s_range[2];
        totalhits += x_scan_one_range_compact(
            lookup,
            rank,
            subject,
            &mut offset_pairs[totalhits as usize..],
            array_size - totalhits,
            s_range,
            base,
        );
        if s_range[1] <= s_last {
            return totalhits;
        }
    }
    totalhits
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:75-127 (as above `x_scan_one_range_bf`,
// tblastx/x_aascan_bf.rs)
/// `x_scan_one_range_bf` on a compacted table: the candidates are the same words (the presence
/// vector is the table's), and the cell of a candidate's index is found through `rank`. The same
/// checks of the range and the table as `x_scan_one_range_bf`, once per call.
#[inline(always)]
fn x_scan_one_range_compact(
    lookup: &BlastAaLookupTable,
    rank: &[u32],
    subject: &[u8],
    offset_pairs: &mut [BlastOffsetPair],
    array_size: i32,
    s_range: &mut [i32; 3],
    base: u32,
) -> i32 {
    if s_range[1] > s_range[2] {
        return 0;
    }
    assert!(
        array_size >= 0 && offset_pairs.len() >= array_size as usize + X_SCAN_BF_SLACK,
        "offset array of {} entries for array_size {array_size}",
        offset_pairs.len()
    );
    assert_eq!(rank.len(), lookup.pv.len(), "one rank per presence word");

    let table = XScanCells::new(lookup);
    let word_length = table.word_length();
    let charsize = table.charsize();
    let (s_first, s_last) = assert_scan_range_bounds(subject.len(), word_length, s_range);
    let pv = table.pv_ptr();
    let rank = rank.as_ptr();
    let kept = lookup.backbone.len();
    let cells = lookup.backbone.as_ptr();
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
                table,
                (block_first, block_last),
                &mut index,
                &mut cand,
                base,
            )
        };
        for c in &cand[..n] {
            // SAFETY: the first `n` candidates were written above.
            let c = unsafe { c.assume_init() };
            let s_off = (c >> 32) as u32;
            let ix = (c & 0xffff_ffff) as usize;
            // SAFETY: `ix <= table.mask()` (a candidate's masked index), so its word `ix >> 5`
            // is below `pv.len()` (`XScanCells::new`), which is `rank.len()` (asserted above).
            // Its bit is set, so its rank is below the number of bits set, the number of kept
            // cells (`x_compact`, and the compacted builders of `lookup/x_pair_lut.rs`); this
            // scan reads the cell without a check per hit (debug builds check it).
            let cell = unsafe {
                let word = ix >> PV_ARRAY_BTS;
                let below = *pv.add(word) & ((1u32 << (ix & PV_ARRAY_MASK)) - 1);
                let at = *rank.add(word) as usize + below.count_ones() as usize;
                debug_assert!(at < kept, "rank {at} past the {kept} kept cells");
                &*cells.add(at)
            };
            let numhits = cell.num_used;
            if numhits > array_size - totalhits {
                // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:118-123
                s_range[1] = (s_off - base) as i32;
                return totalhits;
            }
            // SAFETY: `totalhits + numhits <= array_size` and the array has `X_SCAN_BF_SLACK`
            // entries after `array_size`, so both copies stay inside it; a cell of more than
            // `AA_HITS_PER_CELL` hits has its run of `numhits` entries inside the overflow array
            // (as in `x_scan_one_range_bf`).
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

/// PROBE (not for merge): a compacted table scanned through a map from the word to its cell.
pub(crate) struct XProbe { form: u8, map: Vec<u16>, cells: Vec<BackboneCell>, overflow: Vec<i32> }

impl XProbe {
    pub(crate) fn new(lookup: &BlastAaLookupTable, rank: &[u32]) -> Option<Self> {
        static FORM: std::sync::OnceLock<u8> = std::sync::OnceLock::new();
        let form = *FORM.get_or_init(|| std::env::var("LOSAT_PROBE_COMPACT").ok().and_then(|v| v.parse().ok()).unwrap_or(0));
        if form == 0 || rank.is_empty() { return None; }
        let mut map = vec![0u16; lookup.pv.len() * 32];
        let mut next = 0u16; // cell number plus 1; 0 = no cell
        for (w, &word) in lookup.pv.iter().enumerate() {
            for bit in 0..32 {
                if (word >> bit) & 1 != 0 { next = next.checked_add(1).expect("probe: 65,535 cells"); map[w * 32 + bit] = next; }
            }
        }
        assert_eq!(usize::from(next), lookup.backbone.len());
        let mut cells: Vec<BackboneCell> = lookup.backbone.iter().copied().collect();
        cells.extend([BackboneCell::default(); 2]);
        let mut overflow: Vec<i32> = lookup.overflow.iter().copied().collect();
        overflow.extend([0; 8]);
        Some(Self { form, map, cells, overflow })
    }

    #[allow(clippy::too_many_arguments)]
    pub(crate) fn scan(&self, lookup: &BlastAaLookupTable, subject: &[u8], seq_ranges: &[(i32, i32)], out: &mut [BlastOffsetPair], array_size: i32, s_range: &mut [i32; 3], base: u32) -> i32 {
        match self.form {
            1 => self.ranges::<1>(lookup, subject, seq_ranges, out, array_size, s_range, base),
            2 => self.ranges::<2>(lookup, subject, seq_ranges, out, array_size, s_range, base),
            3 => self.ranges::<3>(lookup, subject, seq_ranges, out, array_size, s_range, base),
            5 => self.ranges::<5>(lookup, subject, seq_ranges, out, array_size, s_range, base),
            6 => self.ranges::<6>(lookup, subject, seq_ranges, out, array_size, s_range, base),
            7 => self.ranges::<7>(lookup, subject, seq_ranges, out, array_size, s_range, base),
            _ => self.ranges::<4>(lookup, subject, seq_ranges, out, array_size, s_range, base),
        }
    }

    #[inline(never)]
    #[allow(clippy::too_many_arguments)]
    fn ranges<const F: u8>(&self, lookup: &BlastAaLookupTable, subject: &[u8], seq_ranges: &[(i32, i32)], out: &mut [BlastOffsetPair], array_size: i32, s_range: &mut [i32; 3], base: u32) -> i32 {
        let word_length = lookup.word_length;
        let mut total = 0i32;
        while determine_scanning_offsets(seq_ranges, word_length, word_length, s_range) {
            let s_last = s_range[2];
            total += self.range::<F>(lookup, subject, &mut out[total as usize..], array_size - total, s_range, base);
            if s_range[1] <= s_last { return total; }
        }
        total
    }

    #[inline(always)]
    fn range<const F: u8>(&self, lookup: &BlastAaLookupTable, subject: &[u8], out: &mut [BlastOffsetPair], array_size: i32, s_range: &mut [i32; 3], base: u32) -> i32 {
        if s_range[1] > s_range[2] { return 0; }
        assert!(array_size >= 0 && out.len() >= array_size as usize + 8);
        let table = XScanCells::new(lookup);
        let word_length = table.word_length();
        let charsize = table.charsize();
        let mask = table.mask();
        assert!(mask < self.map.len());
        let (s_first, s_last) = assert_scan_range_bounds(subject.len(), word_length, s_range);
        let map = self.map.as_ptr();
        let cells = self.cells.as_ptr();
        let overflow = self.overflow.as_ptr();
        let dest = out.as_mut_ptr();
        let w3c5 = word_length == 3 && charsize == 5 && mask == 0x7fff;
        let mut lists = [[MaybeUninit::<u16>::uninit(); X_BLOCK + 8]; 2];
        let mut index = 0usize;
        for &ch in &subject[s_first..s_first + word_length - 1] { index = (index << charsize) | ch as usize; }
        let mut cand = [MaybeUninit::<u64>::uninit(); X_BLOCK];
        let mut total = 0i32;
        let mut first = s_first;
        while first <= s_last {
            let last = s_last.min(first + X_BLOCK - 1);
            // SAFETY: as in `x_scan_one_range_compact`.
            let n = unsafe {
                if F == 1 {
                    x_block_candidates(subject, table, (first, last), &mut index, &mut cand, base)
                } else if F >= 6 && w3c5 {
                    self.block6(&subject[first..last + 3], &mut lists)
                } else if F >= 5 && w3c5 {
                    self.block5(&subject[first..last + 3], &mut cand, first as u32 + base)
                } else {
                    self.block(subject, (word_length, charsize, mask), (first, last), &mut index, &mut cand, base)
                }
            };
            for k in 0..n {
                // SAFETY: as in `x_scan_one_range_compact`; the cells have one more after the last.
                unsafe {
                    let (s_off, ix) = if F >= 6 && w3c5 {
                        (lists[1].get_unchecked(k).assume_init() as u32 + first as u32 + base, lists[0].get_unchecked(k).assume_init() as usize)
                    } else {
                        let c = cand.get_unchecked(k).assume_init();
                        ((c >> 32) as u32, (c & 0xffff_ffff) as usize)
                    };
                    let at = if F == 1 { usize::from(*map.add(ix)) - 1 } else { ix - 1 };
                    let cell = &*cells.add(at);
                    let numhits = cell.num_used;
                    if numhits > array_size - total {
                        s_range[1] = (s_off - base) as i32;
                        return total;
                    }
                    let d = dest.add(total as usize);
                    if F >= 4 {
                        // the first four entries from either place without a branch
                        let inline = cell.entries.as_ptr();
                        let far = overflow.wrapping_add(cell.cursor());
                        let src = core::hint::select_unpredictable(numhits as usize <= AA_HITS_PER_CELL, inline, far);
                        put4(d, src, s_off);
                        if F == 7 { put4(d.add(4), src.add(4), s_off); }
                        let mut i = if F == 7 { 8 } else { 4 };
                        while i < numhits as usize {
                            *d.add(i) = BlastOffsetPair { q_off: *src.add(i) as u32, s_off };
                            i += 1;
                        }
                    } else if numhits as usize <= AA_HITS_PER_CELL {
                        if F == 3 {
                            put4(d, cell.entries.as_ptr(), s_off);
                        } else {
                            for i in 0..AA_HITS_PER_CELL {
                                *d.add(i) = BlastOffsetPair { q_off: cell.entries[i] as u32, s_off };
                            }
                        }
                    } else {
                        let src = overflow.add(cell.cursor());
                        for i in 0..numhits as usize {
                            *d.add(i) = BlastOffsetPair { q_off: *src.add(i) as u32, s_off };
                        }
                    }
                    total += numhits;
                }
            }
            first = last + 1;
        }
        s_range[1] = (s_last + 1) as i32;
        total
    }

    /// The candidates of a block, each with its cell number plus 1 (one load a word).
    ///
    /// # Safety
    /// As `x_block_candidates`; `mask` is below the map's length.
    #[inline(never)]
    unsafe fn block(&self, subject: &[u8], shape: (usize, usize, usize), block: (usize, usize), index: &mut usize, cand: &mut [MaybeUninit<u64>; X_BLOCK], base: u32) -> usize {
        let (word_length, charsize, mask) = shape;
        let map = self.map.as_ptr();
        let out = cand.as_mut_ptr().cast::<u64>();
        let mut ix = *index;
        let mut n = 0usize;
        let mut position = (block.0 as u64 + u64::from(base)) << 32;
        unsafe {
            let letters = subject.as_ptr().add(block.0 + word_length - 1);
            for k in 0..block.1 - block.0 + 1 {
                ix = ((ix << charsize) | usize::from(*letters.add(k))) & mask;
                let cell = *map.add(ix);
                out.add(n).write(position | u64::from(cell));
                n += usize::from(cell != 0);
                position += 1 << 32;
            }
        }
        *index = ix;
        n
    }
}

impl XProbe {
    /// The table indexes of the words of `letters` (word size 3, 5-bit letters), then one load a word.
    #[inline(never)]
    unsafe fn block5(&self, letters: &[u8], cand: &mut [MaybeUninit<u64>; X_BLOCK], first: u32) -> usize {
        let words = letters.len() - 2;
        let mut idx = [0u16; X_BLOCK];
        indexes(letters, &mut idx);
        let map = self.map.as_ptr();
        let out = cand.as_mut_ptr().cast::<u64>();
        let mut n = 0usize;
        let mut position = u64::from(first) << 32;
        for &ix in &idx[..words] {
            unsafe {
                let cell = *map.add(usize::from(ix));
                out.add(n).write(position | u64::from(cell));
                n += usize::from(cell != 0);
                position += 1 << 32;
            }
        }
        n
    }

    /// As `block5`, into a list of cell numbers and one of places in the block, eight words a step.
    #[inline(never)]
    unsafe fn block6(&self, letters: &[u8], lists: &mut [[MaybeUninit<u16>; X_BLOCK + 8]; 2]) -> usize {
        let words = letters.len() - 2;
        let mut idx = [0u16; X_BLOCK];
        indexes(letters, &mut idx);
        let map = self.map.as_ptr();
        let [cells, places] = lists;
        let (cells, places) = (cells.as_mut_ptr().cast::<u16>(), places.as_mut_ptr().cast::<u16>());
        let mut n = 0usize;
        #[allow(unused_mut)]
        let mut k = 0usize;
        #[cfg(target_arch = "aarch64")]
        unsafe {
            use core::arch::aarch64::*;
            static ORDER: [[u8; 16]; 256] = order();
            const BITS: [u16; 8] = [1, 2, 4, 8, 16, 32, 64, 128];
            const PLACES: [u16; 8] = [0, 1, 2, 3, 4, 5, 6, 7];
            let bits = vld1q_u16(BITS.as_ptr());
            let mut place = vld1q_u16(PLACES.as_ptr());
            while k + 8 <= words {
                let at = |j: usize| map.add(usize::from(*idx.get_unchecked(k + j)));
                let mut lo = vreinterpretq_u16_u32(vdupq_n_u32(0));
                lo = vld1q_lane_u16::<0>(at(0), lo);
                lo = vld1q_lane_u16::<1>(at(1), lo);
                lo = vld1q_lane_u16::<2>(at(2), lo);
                lo = vld1q_lane_u16::<3>(at(3), lo);
                let mut hi = vreinterpretq_u16_u32(vdupq_n_u32(0));
                hi = vld1q_lane_u16::<0>(at(4), hi);
                hi = vld1q_lane_u16::<1>(at(5), hi);
                hi = vld1q_lane_u16::<2>(at(6), hi);
                hi = vld1q_lane_u16::<3>(at(7), hi);
                let v = vreinterpretq_u16_u64(vzip1q_u64(vreinterpretq_u64_u16(lo), vreinterpretq_u64_u16(hi)));
                let m = vaddvq_u16(vandq_u16(vtstq_u16(v, v), bits)) as usize;
                let order = vld1q_u8(ORDER.get_unchecked(m).as_ptr());
                vst1q_u16(cells.add(n), vreinterpretq_u16_u8(vqtbl1q_u8(vreinterpretq_u8_u16(v), order)));
                vst1q_u16(places.add(n), vreinterpretq_u16_u8(vqtbl1q_u8(vreinterpretq_u8_u16(place), order)));
                n += m.count_ones() as usize;
                place = vaddq_u16(place, vdupq_n_u16(8));
                k += 8;
            }
        }
        while k < words {
            unsafe {
                let cell = *map.add(usize::from(*idx.get_unchecked(k)));
                cells.add(n).write(cell);
                places.add(n).write(k as u16);
                n += usize::from(cell != 0);
            }
            k += 1;
        }
        n
    }
}

/// The byte shuffle that brings the lanes of 16 bits whose bit is set in the index to the front.
#[cfg(target_arch = "aarch64")]
const fn order() -> [[u8; 16]; 256] {
    let mut t = [[0u8; 16]; 256];
    let mut m = 0;
    while m < 256 {
        let (mut j, mut n) = (0, 0);
        while j < 8 {
            if (m >> j) & 1 != 0 {
                t[m][2 * n] = 2 * j as u8;
                t[m][2 * n + 1] = 2 * j as u8 + 1;
                n += 1;
            }
            j += 1;
        }
        m += 1;
    }
    t
}

/// The table index of every word of `letters` (word size 3, 5-bit letters).
#[inline(always)]
fn indexes(letters: &[u8], idx: &mut [u16; X_BLOCK]) {
    let words = letters.len() - 2;
    let (a, b, c) = (&letters[..words], &letters[1..words + 1], &letters[2..words + 2]);
    for (((out, &a), &b), &c) in idx[..words].iter_mut().zip(a).zip(b).zip(c) {
        *out = (u16::from(a) << 10 | u16::from(b) << 5 | u16::from(c)) & 0x7fff;
    }
}

/// Four pairs of the entries at `src` and `s_off`.
#[inline(always)]
unsafe fn put4(d: *mut BlastOffsetPair, src: *const i32, s_off: u32) {
    #[cfg(target_arch = "aarch64")]
    unsafe {
        use core::arch::aarch64::*;
        let q = vld1q_s32(src);
        let s = vdupq_n_s32(s_off as i32);
        vst1q_s32(d.cast(), vzip1q_s32(q, s));
        vst1q_s32(d.cast::<i32>().add(4), vzip2q_s32(q, s));
    }
    #[cfg(not(target_arch = "aarch64"))]
    unsafe {
        for i in 0..4 {
            *d.add(i) = BlastOffsetPair { q_off: *src.add(i) as u32, s_off };
        }
    }
}

#[cfg(test)]
#[path = "x_scan_bf_tests.rs"]
mod tests;
