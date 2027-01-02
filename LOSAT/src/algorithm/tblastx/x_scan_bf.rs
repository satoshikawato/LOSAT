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
//! A group table of the unit path that this rule takes keeps only its cells with entries
//! (`x_compact`; `x_pair_par.rs` `XGroup::new`): every group had a backbone of 28,540 cells of 16
//! bytes, and on short query groups (50 cDNAs against a genome: entries in 8-50 % of the cells)
//! those were most of the batch's memory. The cell of a candidate's index is found by the rank of
//! its presence bit. The reference frame loop's table keeps its full backbone.
//!
//! LOSAT_X_TBXSCANBYTE (in the strict set) scans the group tables of 3-letter words, compacted or
//! not, with tblastn's scan on presence bytes (`x_scan_subject_byte`), where the CPU has its vector
//! forms (on aarch64 only the compacted ones, `x_tbx_scan_byte`). The other compacted tables are
//! scanned by `x_scan_subject_compact`: the same candidates from the presence vector, by the
//! branch-free loop.
//!
//! LOSAT_X_TBXCELLCOPY (in the strict set; always, in `x_scan_subject_compact` and in the
//! branch-free scan of a table of the full backbone, `x_aascan_bf.rs` `x_scan_one_range_bf`, which
//! tblastn and blastx use too): the scans branched, for every candidate, on whether the cell's hits
//! are its own entries or a run of the overflow array; the sizes of the cells of most tables make
//! that branch hard to predict. `x_copy_block` copies a block's hits in two steps without it: the
//! four integers of every candidate's cell, then the runs of those with more than
//! `AA_HITS_PER_CELL` hits.
//!
//! LOSAT_X_TBXSCANBF is read once; it is in the strict set (`utils/xswitch.rs`: on by default,
//! `=0` turns it off). It acts on the scans of the unit path (`x_pair_par.rs`)
//! and of the reference frame loop (`blast_engine/word_finder.rs`).

use super::blast_aascan::{
    assert_scan_range_bounds, determine_scanning_offsets, s_blast_aa_scan_subject_at,
    BlastOffsetPair, XScanBase, XScanCells,
};
use super::lookup::{
    BackboneCell, BlastAaLookupTable, AA_HITS_PER_CELL, PV_ARRAY_BTS, PV_ARRAY_MASK,
};
use super::x_aascan_bf::{x_block_candidates, x_scan_one_range_bf_at, X_BLOCK, X_SCAN_BF_SLACK};
use super::x_scan_byte::{self, XByteTable, XLayout, XPresence, XScanByte};
use std::mem::MaybeUninit;
use std::sync::atomic::{AtomicU64, Ordering};

// No NCBI counterpart: reads LOSAT_X_TBXSCANBF once (a switch of the strict set).
/// EXPERIMENT (LOSAT_X_TBXSCANBF): whether TBLASTX scans with `x_scan_subject_bf`.
pub(crate) fn x_tbx_scan_bf() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| crate::utils::xswitch::on("LOSAT_X_TBXSCANBF"))
}

// No NCBI counterpart: reads LOSAT_X_TBXCELLCOPY once (a switch of the strict set).
/// LOSAT_X_TBXCELLCOPY: whether the branch-free scans copy with `x_copy_block`.
fn x_tbx_cell_copy() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| crate::utils::xswitch::on("LOSAT_X_TBXCELLCOPY"))
}

// No NCBI counterpart: a LOSAT_X_STATS counter that tells which scan ran; it does not change a
// result.
/// Scan calls with `x_copy_block`.
static COPY_CALLS: AtomicU64 = AtomicU64::new(0);

/// `x_tbx_cell_copy` for one scan call, counted with `LOSAT_X_STATS` when it is on.
#[inline]
pub(super) fn x_cell_copy_call() -> bool {
    let copy = x_tbx_cell_copy();
    if copy && crate::utils::xstats::on() {
        COPY_CALLS.fetch_add(1, Ordering::Relaxed);
    }
    copy
}

/// The `[X_STATS] TBXCELLCOPY` line (printed by `main` at exit) with `LOSAT_X_STATS`, when a search
/// scanned with `x_copy_block`.
pub fn print_summary() {
    let calls = COPY_CALLS.load(Ordering::Relaxed);
    if calls > 0 {
        crate::report::ostream::diag_line!("[X_STATS] TBXCELLCOPY calls={calls}");
    }
}

// No NCBI counterpart: the length of LOSAT's offset array (NCBI allocates `array_size` entries,
// lookup_wrap.c GetOffsetArraySize).
/// EXPERIMENT (LOSAT_X_TBXSCANBF): the offset-array length for `array_size` entries, with
/// `X_SCAN_BF_SLACK` more when the switch is on.
pub(crate) fn x_offset_pairs_len(array_size: i32) -> usize {
    let slack = if x_tbx_scan_bf() { X_SCAN_BF_SLACK } else { 0 };
    // EXPERIMENT (LOSAT_X_TBXSCANBYTE): the scan on presence bytes writes up to
    // `X_SCAN_BYTE_SLACK` entries past `array_size`.
    let slack = if x_tbx_scan_byte(true).on() {
        slack.max(x_scan_byte::X_SCAN_BYTE_SLACK)
    } else {
        slack
    };
    array_size.max(0) as usize + slack
}

// No NCBI counterpart: reads LOSAT_X_TBXSCANBYTE once (a switch of the strict set) and detects CPU
// features.
/// EXPERIMENT (LOSAT_X_TBXSCANBYTE): how the unit path scans a group table, `compact` or of the full
/// backbone: with tblastn's scan on presence bytes (`x_scan_byte::x_mode`). A table of the full
/// backbone not with its vector forms on aarch64: nearly every word of these tables is a candidate,
/// and with the two-step copy (LOSAT_X_COPYTWO) searches took x0.99-1.00 of the time of NCBI's loop
/// for 3-4 % more instructions, so that loop stays (`Sparse`: no such table is sparse).
pub(crate) fn x_tbx_scan_byte(compact: bool) -> XScanByte {
    static MODE: std::sync::OnceLock<XScanByte> = std::sync::OnceLock::new();
    match *MODE.get_or_init(|| x_scan_byte::x_mode("LOSAT_X_TBXSCANBYTE")) {
        XScanByte::On { vector: true } if cfg!(target_arch = "aarch64") && !compact && !probe_full() => {
            XScanByte::Sparse
        }
        mode => mode,
    }
}

// No NCBI counterpart: chooses LOSAT's scan for a table, once per table.
/// EXPERIMENT (LOSAT_X_TBXSCANBYTE): whether `x_tbx_scan_byte` scans `lookup`, a `compact` table or
/// one of the full backbone, on presence bytes (on, the table `fits`, and the mode takes its layout:
/// `x_compact_table_takes`, `x_table_takes`), else the scan before: the branch-free scan of a
/// compacted table, NCBI's loop of the others. The unit path makes the bytes after it has built the
/// batch's tables (`x_tbx_presence`).
pub(crate) fn x_tbx_scans_byte(lookup: &BlastAaLookupTable, compact: bool) -> bool {
    let mode = x_tbx_scan_byte(compact);
    if !mode.on() {
        return false;
    }
    let taken = if compact {
        x_scan_byte::x_compact_table_takes(mode, lookup)
    } else {
        x_scan_byte::x_table_takes(mode, lookup)
    };
    crate::utils::xreach::x_reach!("LOSAT_X_TBXSCANBYTE", taken);
    taken
}

// No NCBI counterpart: the presence bytes of a table, made once per table.
/// EXPERIMENT (LOSAT_X_TBXSCANBYTE): the presence bytes of a table `x_tbx_scans_byte` took. The
/// unit path makes them once every table of the batch is built (`x_pair_par.rs`
/// `XPairPar::prepare`), not between the tables (`XGroup::presence`), and frees them with the
/// table.
pub(crate) fn x_tbx_presence(lookup: &BlastAaLookupTable, compact: bool) -> XPresence {
    x_scan_byte::x_build_presence(lookup, compact)
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:75-130 (cited at `x_scan_subject_bf`).
/// EXPERIMENT (LOSAT_X_TBXSCANBYTE): `s_blast_aa_scan_subject` with each range scanned by
/// `x_scan_one_range_byte` on `presence` (`x_tbx_presence`), which says whether `lookup` is
/// compacted (`x_compact`). Same arguments, same result, same `s_range`; `offset_pairs` must hold
/// `array_size + X_SCAN_BYTE_SLACK` entries.
#[allow(clippy::too_many_arguments)]
pub(crate) fn x_scan_subject_byte(
    lookup: &BlastAaLookupTable,
    presence: &XPresence,
    subject: &[u8],
    seq_ranges: &[(i32, i32)],
    offset_pairs: &mut [BlastOffsetPair],
    array_size: i32,
    s_range: &mut [i32; 3],
    base: u32,
) -> i32 {
    if !presence.compact() {
        x_scan_subject_byte_in(
            x_tbx_scan_byte(false),
            XByteTable::new(lookup, presence),
            subject,
            seq_ranges,
            offset_pairs,
            array_size,
            s_range,
            base,
        )
    } else {
        x_scan_subject_byte_in(
            x_tbx_scan_byte(true),
            XByteTable::compact(lookup, presence),
            subject,
            seq_ranges,
            offset_pairs,
            array_size,
            s_range,
            base,
        )
    }
}

/// The ranges of `x_scan_subject_byte`, as `x_scan_subject_bf` walks them.
#[allow(clippy::too_many_arguments)]
#[inline(always)]
fn x_scan_subject_byte_in<L: XLayout>(
    mode: XScanByte,
    table: XByteTable<'_, L>,
    subject: &[u8],
    seq_ranges: &[(i32, i32)],
    offset_pairs: &mut [BlastOffsetPair],
    array_size: i32,
    s_range: &mut [i32; 3],
    base: u32,
) -> i32 {
    // A table that `fits` has words of 3 letters (`XByteTable`).
    let word_length = 3;
    let mut totalhits: i32 = 0;
    while determine_scanning_offsets(seq_ranges, word_length, word_length, s_range) {
        let s_last = s_range[2];
        totalhits += x_scan_byte::x_scan_one_range_byte_at(
            mode,
            table,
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
/// EXPERIMENT (LOSAT_X_TBXSCANBF): whether `lookup` is sparse: the switch is on and fewer than half
/// of the table's backbone cells have their presence bit set. The unit path compacts such a table
/// (`x_compact`) and scans it with `x_scan_subject_byte` or `x_scan_subject_compact`; the
/// reference frame loop scans it with `x_scan_subject_bf`.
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
    x_tbx_scan_bf() && !(probe_full() && (20_000..=40_000).contains(&cells)) && (probe_all() || 2 * used < cells)
}

// No NCBI counterpart: records the side the switch took for a table that is scanned
// (`LOSAT_X_REACH`).
/// EXPERIMENT (LOSAT_X_TBXSCANBF): with the switch on, records whether `x_scan_bf_for` took the
/// table (`branch_free`) or left it as NCBI's.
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
    !(probe_full() && lookup.word_length == 3) && (probe_all() || 2 * set < lookup.backbone.len() as u64)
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
    let scan = if x_cell_copy_call() {
        x_scan_subject_compact_by::<true>
    } else {
        x_scan_subject_compact_by::<false>
    };
    scan(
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

/// `x_scan_subject_compact` with LOSAT_X_TBXCELLCOPY on or off (`COPY`), in the form for this CPU.
fn x_scan_subject_compact_by<const COPY: bool>(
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
            x_scan_subject_compact_popcnt::<COPY>(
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
    x_scan_subject_compact_in::<COPY>(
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
unsafe fn x_scan_subject_compact_popcnt<const COPY: bool>(
    lookup: &BlastAaLookupTable,
    rank: &[u32],
    subject: &[u8],
    seq_ranges: &[(i32, i32)],
    offset_pairs: &mut [BlastOffsetPair],
    array_size: i32,
    s_range: &mut [i32; 3],
    base: u32,
) -> i32 {
    x_scan_subject_compact_in::<COPY>(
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
fn x_scan_subject_compact_in<const COPY: bool>(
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
        totalhits += x_scan_one_range_compact::<COPY>(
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
/// checks of the range and the table as `x_scan_one_range_bf`, once per call. `COPY`:
/// LOSAT_X_TBXCELLCOPY.
#[inline(always)]
fn x_scan_one_range_compact<const COPY: bool>(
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

    // The cell of a candidate's index `ix`.
    // SAFETY: `ix <= table.mask()` (a candidate's masked index), so its word `ix >> 5` is below
    // `pv.len()` (`XScanCells::new`), which is `rank.len()` (asserted above). Its bit is set, so
    // its rank is below the number of bits set, the number of kept cells (`x_compact`, and the
    // compacted builders of `lookup/x_pair_lut.rs`); this scan reads the cell without a check per
    // hit (debug builds check it).
    let cell_of = |ix: usize| unsafe {
        let word = ix >> PV_ARRAY_BTS;
        let below = *pv.add(word) & ((1u32 << (ix & PV_ARRAY_MASK)) - 1);
        let at = *rank.add(word) as usize + below.count_ones() as usize;
        debug_assert!(at < kept, "rank {at} past the {kept} kept cells");
        cells.add(at)
    };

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
        if COPY {
            // SAFETY: the first `n` candidates were written above and `cell_of` gives their cells,
            // of one hit or more (a compacted table keeps no other); the array has
            // `X_SCAN_BF_SLACK` entries after `array_size` (asserted above).
            let stop = unsafe {
                x_copy_block(
                    &cand,
                    n,
                    cell_of,
                    &lookup.overflow,
                    dest,
                    &mut totalhits,
                    array_size,
                )
            };
            if let Some(s_off) = stop {
                // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:118-123
                s_range[1] = (s_off - base) as i32;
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
            // SAFETY: `ix` is a candidate's index.
            let cell = unsafe { &*cell_of(ix) };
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

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:93-123 (the same pairs in the same order,
// and the same stop)
/// LOSAT_X_TBXCELLCOPY: writes the pairs of the first `n` candidates of `cand` (subject offset in
/// the high half, index in the low half) from `dest[*totalhits]` on and adds their number to
/// `totalhits`; returns the subject offset of the first candidate whose hits do not fit
/// `array_size`, where it stops.
///
/// Two steps, without a branch on whether a cell's hits are its own entries or a run of the
/// overflow array (a run of more than eight hits takes a loop over its length). The first writes
/// the four integers of every candidate's cell as four pairs, its entries and then its count, and
/// lists where the pairs of a cell of more than `AA_HITS_PER_CELL` hits start. For a cell with its
/// own entries these are its pairs (the next cell's overwrite the rest). A longer cell has four
/// pairs or more, so what the first step wrote is still there in the second, which reads the cursor
/// of the run, its length and the subject offset from it and writes the run's pairs in their place.
///
/// # Safety
/// The first `n` entries of `cand` are written; `cell_of` gives a readable cell with one hit or
/// more for each; the cursor of a cell of more than `AA_HITS_PER_CELL` hits starts a run of that
/// many in `overflow`; `dest` is valid for `array_size + X_SCAN_BF_SLACK` pairs, and
/// `0 <= *totalhits <= array_size`.
#[inline(always)]
pub(super) unsafe fn x_copy_block(
    cand: &[MaybeUninit<u64>; X_BLOCK],
    n: usize,
    cell_of: impl Fn(usize) -> *const BackboneCell,
    overflow: &[i32],
    dest: *mut BlastOffsetPair,
    totalhits: &mut i32,
    array_size: i32,
) -> Option<u32> {
    let mut long = [MaybeUninit::<u32>::uninit(); X_BLOCK];
    let mut longs = 0usize;
    let mut total = *totalhits;
    let mut stop = None;
    for c in &cand[..n] {
        // SAFETY: (caller) written.
        let c = unsafe { c.assume_init() };
        let s_off = (c >> 32) as u32;
        let cell = cell_of((c & 0xffff_ffff) as usize);
        // SAFETY: (caller) a readable cell.
        let numhits = unsafe { (*cell).num_used };
        debug_assert!(numhits > 0);
        if numhits > array_size - total {
            stop = Some(s_off);
            break;
        }
        // SAFETY: the four integers of the cell. `total + numhits <= array_size` and
        // `numhits >= 1`, so the four pairs end at most `X_SCAN_BF_SLACK` after `array_size`.
        // `longs` is at most the number of candidates before this one, below `X_BLOCK`.
        unsafe {
            x_put4::<true>(dest.add(total as usize), cell.cast(), s_off);
            long.get_unchecked_mut(longs).write(total as u32);
        }
        longs += usize::from(numhits > AA_HITS_PER_CELL as i32);
        total += numhits;
    }
    *totalhits = total;
    for at in &long[..longs] {
        // SAFETY: the first `longs` were written above. Each is the start of the pairs of a cell of
        // four hits or more, all below `array_size`; the first step's later writes start after
        // them, so the first four still hold the cell's entries and its count. The run lies in
        // `overflow` (caller) and has four hits or more, so every `from + 4 <= numhits` and each
        // load and store stays inside the run and the cell's pairs.
        unsafe {
            let d = dest.add(at.assume_init() as usize);
            let s_off = (*d).s_off;
            let numhits = (*d.add(AA_HITS_PER_CELL)).q_off as usize;
            let cursor = BackboneCell::x_cursor_from((*d).q_off, (*d.add(1)).q_off);
            debug_assert!(numhits > AA_HITS_PER_CELL && cursor + numhits <= overflow.len());
            let src = overflow.as_ptr().add(cursor);
            // The first four, then the four that end at the last hit or at the eighth (the same
            // four again when there are four).
            x_put4::<false>(d, src, s_off);
            let second = numhits.min(8) - 4;
            x_put4::<false>(d.add(second), src.add(second), s_off);
            let mut i = 8;
            while i < numhits {
                let from = i.min(numhits - 4);
                debug_assert!(from + 4 <= numhits);
                x_put4::<false>(d.add(from), src.add(from), s_off);
                i += 4;
            }
        }
    }
    stop
}

// `x_put4` writes four pairs: with the one hit a candidate's cell has at least, three past
// `array_size`. A cell is its count and its three entries.
const _: () = assert!(
    X_SCAN_BF_SLACK >= 3
        && AA_HITS_PER_CELL == 3
        && std::mem::size_of::<BackboneCell>() == 16
        && std::mem::offset_of!(BackboneCell, num_used) == 0
);

// No NCBI counterpart: four turns of the copy loop of `s_BlastAaScanSubject`
// (blast_aascan.c:112-116).
/// Writes the pairs of the four integers at `src` with the subject offset `s_off` to `d`. `CELL`:
/// `src` is a cell (`BackboneCell`), whose first integer, the count, goes last.
///
/// # Safety
/// Four integers at `src` are readable and initialised, four pairs at `d` writable; the two do not
/// overlap.
#[inline(always)]
unsafe fn x_put4<const CELL: bool>(d: *mut BlastOffsetPair, src: *const i32, s_off: u32) {
    // SAFETY: the caller's contract; the loads and stores are the unaligned ones of 16 bytes, two
    // pairs each, and their instructions belong to the target (the `cfg` of each block).
    #[cfg(target_arch = "x86_64")]
    unsafe {
        use std::arch::x86_64::*;
        let mut q = _mm_loadu_si128(src.cast());
        if CELL {
            q = _mm_shuffle_epi32::<0b00_11_10_01>(q);
        }
        let s = _mm_set1_epi32(s_off as i32);
        _mm_storeu_si128(d.cast(), _mm_unpacklo_epi32(q, s));
        _mm_storeu_si128(d.add(2).cast(), _mm_unpackhi_epi32(q, s));
    }
    // SAFETY: as above.
    #[cfg(all(target_arch = "aarch64", target_endian = "little"))]
    unsafe {
        use std::arch::aarch64::*;
        let mut q = vld1q_s32(src);
        if CELL {
            q = vextq_s32::<1>(q, q);
        }
        let s = vdupq_n_s32(s_off as i32);
        vst1q_s32(d.cast(), vzip1q_s32(q, s));
        vst1q_s32(d.add(2).cast(), vzip2q_s32(q, s));
    }
    // SAFETY: as above.
    #[cfg(all(target_arch = "wasm32", target_feature = "simd128"))]
    unsafe {
        use std::arch::wasm32::*;
        let mut q = v128_load(src.cast());
        if CELL {
            q = i32x4_shuffle::<1, 2, 3, 0>(q, q);
        }
        let s = u32x4_splat(s_off);
        v128_store(d.cast(), i32x4_shuffle::<0, 4, 1, 5>(q, s));
        v128_store(d.add(2).cast(), i32x4_shuffle::<2, 6, 3, 7>(q, s));
    }
    // SAFETY: the caller's contract.
    #[cfg(not(any(
        target_arch = "x86_64",
        all(target_arch = "aarch64", target_endian = "little"),
        all(target_arch = "wasm32", target_feature = "simd128")
    )))]
    unsafe {
        for i in 0..4 {
            *d.add(i) = BlastOffsetPair {
                q_off: *src.add(if CELL { (i + 1) % 4 } else { i }) as u32,
                s_off,
            };
        }
    }
}

#[cfg(test)]
#[path = "x_scan_bf_tests.rs"]
mod tests;

fn probe_all() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("PROBE_ALL").is_some())
}

fn probe_full() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("PROBE_FULL").is_some())
}
