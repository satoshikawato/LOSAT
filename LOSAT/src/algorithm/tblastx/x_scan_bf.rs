//! EXPERIMENT (LOSAT_X_TBXSCANBF): TBLASTX's lookup scan without a branch on the presence
//! vector.
//!
//! NCBI's scan (c++/src/algo/blast/core/blast_aascan.c:48-131, `s_BlastAaScanSubject`, kept as
//! `blast_aascan.rs` `s_blast_aa_scan_subject`) walks the subject's ranges with
//! `s_DetermineScanningOffsets` (masksubj.inl:43-58) and tests the presence-vector bit of every
//! word of a range. Here each range of a full table is scanned by tblastn's branch-free loop
//! (`tblastx/x_aascan_bf.rs` `x_scan_one_range_bf`; its module text gives how it keeps NCBI's pairs
//! and its stop for room), and each range of a compacted one (the unit path's sparse tables) by
//! `x_scan_subject_map` (LOSAT_X_TBXCELLMAP, below). The ranges are walked as NCBI walks them and
//! the room left after the earlier ranges of a call is passed on, so every call returns NCBI's
//! pairs and `s_range`. The offset array must have `X_SCAN_BF_SLACK` entries after `array_size`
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
//! A group table of the unit path that is scanned without the branch keeps only its cells with
//! entries (`x_compact`; `x_pair_par.rs` `XGroup::new`): every group had a backbone of 28,540 cells
//! of 16 bytes, and on short query groups (50 cDNAs against a genome: entries in 8-50 % of the
//! cells) those were most of the batch's memory. The reference frame loop's table keeps its full
//! backbone.
//!
//! LOSAT_X_TBXCELLMAP (in the strict set; always, wherever a compacted table is scanned): such a
//! table comes with a map from a word's index to its cell's number (`XCellIndex`), and
//! `x_scan_subject_map` scans it: the table indexes of a block of `X_BLOCK` words first, in a loop
//! without memory reads but the letters (the compiler makes vector code of it on x86-64, aarch64
//! and wasm32 with simd128); then one map load a word, which is both the candidate test and the
//! cell; then the copy, which takes up to eight hits of a candidate without a branch, from the cell
//! or from its run in the overflow array. `=0` keeps the presence vector's rank instead of the map,
//! and `x_scan_subject_compact` scans: candidates from the presence vector as on a full table, and
//! the cell of a candidate's index from the rank and a bit count, with a branch on where its hits
//! are. Both give the pairs, the return value and the `s_range` of NCBI's scan on every call. The
//! map takes 2 bytes for every index the word's bits can give, 5 bits a letter (64 KiB at
//! `-word_size 3`), 4 where more cells are kept than 16 bits number (only `-word_size 4` has so
//! many), the rank 4 bytes for 32 indexes.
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
use crate::utils::x_regions::{XRegions, XStore, XZeroed};
use std::mem::MaybeUninit;
use std::sync::atomic::{AtomicU64, Ordering};
use std::sync::Arc;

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
/// presence bit is set, in index order, and the `X_COMPACT_END` empty ones after them; returns how
/// the scan finds a word's cell in it.
pub(crate) fn x_compact(lookup: &mut BlastAaLookupTable) -> XCellIndex {
    let kept = lookup
        .pv
        .iter()
        .map(|word| word.count_ones() as usize)
        .sum();
    let mut cells: Vec<BackboneCell> = Vec::with_capacity(kept + X_COMPACT_END);
    cells.extend(lookup.backbone.iter().filter(|cell| cell.num_used > 0));
    assert_eq!(
        cells.len(),
        kept,
        "a presence bit for every cell with entries"
    );
    cells.extend([BackboneCell::default(); X_COMPACT_END]);
    lookup.backbone = cells.into();
    XCellIndex::x_of_compacted(&lookup.pv, kept, None)
}

// No NCBI counterpart (`x_compact`).
/// The empty cells after the kept ones of a compacted backbone: `x_scan_subject_map` reads four
/// entries of a cell, one more than `AA_HITS_PER_CELL`, and the fourth of the last kept cell is
/// the first field of this one.
pub(crate) const X_COMPACT_END: usize = 1;

// No NCBI counterpart: reads LOSAT_X_TBXCELLMAP once (a switch of the strict set).
/// LOSAT_X_TBXCELLMAP: whether a compacted table gets the map of its cells (module text).
pub(crate) fn x_tbx_cell_map() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| crate::utils::xswitch::on("LOSAT_X_TBXCELLMAP"))
}

// No NCBI counterpart: LOSAT_X_STATS counters that tell which tables were made; they do not
// change any value NCBI computes.
/// Compacted tables with a map, and those of them whose map has 32-bit cell numbers.
static MAPS: AtomicU64 = AtomicU64::new(0);
static WIDE_MAPS: AtomicU64 = AtomicU64::new(0);

/// The `[X_STATS] TBXCELLMAP` line (printed by `main` at exit) with `LOSAT_X_STATS`, when a search
/// made a map.
// No NCBI counterpart: prints the counters above; it does not change any value NCBI computes.
pub fn print_summary() {
    let tables = MAPS.load(Ordering::Relaxed);
    if crate::utils::xstats::on() && tables > 0 {
        let wide = WIDE_MAPS.load(Ordering::Relaxed);
        crate::report::ostream::diag_line!("[X_STATS] TBXCELLMAP tables={tables} wide={wide}");
    }
}

// No NCBI counterpart: NCBI's backbone has a cell for every word, at the word's index.
/// How the scan finds the cell of a word's index in a table's backbone.
#[derive(Clone, Debug, PartialEq)]
pub(crate) enum XCellIndex {
    /// A table of the full backbone: cell `i` is the one of index `i`.
    Full,
    /// A compacted table (`x_compact`) with LOSAT_X_TBXCELLMAP off: the presence-vector rank
    /// (`x_rank`).
    Rank(Vec<u32>),
    /// A compacted table of at most 65,535 kept cells: for every index the presence vector covers,
    /// the number of its cell plus 1, or 0 for a word without a cell.
    Map16(XStore<u16>),
    /// `Map16` of a table that keeps more cells.
    Map32(XStore<u32>),
    /// PROBE: presence word (low half) and rank (high half) of 32 indexes side by side.
    Pair(Vec<u64>),
    /// PROBE: the cell's number plus 1 within its 128 indexes, and the cells before them.
    Near(Vec<u8>, Vec<u32>),
}

impl XCellIndex {
    // No NCBI counterpart (`x_compact`).
    /// The index of a compacted table that keeps `kept` cells, those of the presence bits of `pv`
    /// in order: the map (carved from `regions`, where given, as the table's backbone is), or the
    /// rank with LOSAT_X_TBXCELLMAP off.
    pub(crate) fn x_of_compacted(pv: &[u32], kept: usize, regions: Option<&Arc<XRegions>>) -> Self {
        if !x_tbx_cell_map() {
            return Self::Rank(x_rank(pv));
        }
        let map = match x_probe() {
            1 => Self::Pair(
                x_rank(pv)
                    .iter()
                    .zip(pv)
                    .map(|(&r, &p)| u64::from(r) << 32 | u64::from(p))
                    .collect(),
            ),
            2 => {
                let mut near = vec![0u8; pv.len() << PV_ARRAY_BTS];
                let mut first = Vec::with_capacity(pv.len().div_ceil(4));
                let mut before = 0u32;
                for (cells, words) in near.chunks_mut(128).zip(pv.chunks(4)) {
                    first.push(before);
                    let mut number = 0u8;
                    for (w, &bits) in words.iter().enumerate() {
                        let mut left = bits;
                        while left != 0 {
                            number += 1;
                            cells[32 * w + left.trailing_zeros() as usize] = number;
                            left &= left - 1;
                        }
                    }
                    before += u32::from(number);
                }
                Self::Near(near, first)
            }
            _ => Self::x_map(pv, kept, regions),
        };
        if crate::utils::xstats::on() {
            MAPS.fetch_add(1, Ordering::Relaxed);
            WIDE_MAPS.fetch_add(u64::from(matches!(map, Self::Map32(_))), Ordering::Relaxed);
        }
        map
    }

    /// The map of `x_of_compacted`.
    fn x_map(pv: &[u32], kept: usize, regions: Option<&Arc<XRegions>>) -> Self {
        if u16::try_from(kept).is_ok() {
            Self::Map16(x_cell_numbers(pv, kept, regions))
        } else {
            Self::Map32(x_cell_numbers(pv, kept, regions))
        }
    }

    /// Whether the table is a compacted one.
    pub(crate) fn x_is_compacted(&self) -> bool {
        !matches!(self, Self::Full)
    }

    /// The place in a compacted backbone of the cell of `index`, whose bit in `pv` is set (the unit
    /// tests; the scans find it in their loops).
    #[cfg(test)]
    pub(crate) fn x_place(&self, pv: &[u32], index: usize) -> usize {
        match self {
            Self::Full => index,
            Self::Rank(rank) => {
                let word = index >> PV_ARRAY_BTS;
                let below = pv[word] & ((1u32 << (index & PV_ARRAY_MASK)) - 1);
                rank[word] as usize + below.count_ones() as usize
            }
            Self::Map16(map) => usize::from(map[index]) - 1,
            Self::Map32(map) => map[index] as usize - 1,
            _ => unimplemented!("probe"),
        }
    }
}

// No NCBI counterpart: the element of a cell map.
/// A cell's number plus 1 in a map of `XCellIndex`, 0 for a word without a cell.
trait XCellNumber: XZeroed + Default + Into<u32> + TryFrom<u32> {}
impl XCellNumber for u16 {}
impl XCellNumber for u32 {}

// No NCBI counterpart (`XCellIndex`).
/// The cell numbers plus 1 of the `kept` bits set in `pv`, at the bits' indexes, 0 elsewhere.
fn x_cell_numbers<N: XCellNumber>(
    pv: &[u32],
    kept: usize,
    regions: Option<&Arc<XRegions>>,
) -> XStore<N> {
    let words = pv.len() << PV_ARRAY_BTS;
    let mut map: XStore<N> = match regions {
        Some(regions) => XStore::x_zeroed(regions, words),
        None => vec![N::default(); words].into(),
    };
    let mut number = 0u32;
    for (cells, &bits) in map.chunks_exact_mut(1 << PV_ARRAY_BTS).zip(pv) {
        let mut left = bits;
        while left != 0 {
            number += 1;
            let Ok(element) = N::try_from(number) else {
                panic!("cell {number} of a map of {kept} cells does not fit its element");
            };
            cells[left.trailing_zeros() as usize] = element;
            left &= left - 1;
        }
    }
    assert_eq!(number as usize, kept, "a kept cell for every presence bit");
    map
}

// No NCBI counterpart (`x_compact`).
/// The presence-vector rank of `pv`: entry `w` is the number of bits set in the words before `w`,
/// so the cell of index `i` of a compacted table is the one at entry `i >> 5` plus the number of
/// bits of word `i >> 5` below bit `i & 31` (`x_scan_subject_compact`).
fn x_rank(pv: &[u32]) -> Vec<u32> {
    let mut rank = Vec::with_capacity(pv.len());
    let mut set = 0u32;
    for &word in pv {
        rank.push(set);
        set += word.count_ones();
    }
    rank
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
/// `x_scan_subject_bf` for a table compacted by `x_compact` with LOSAT_X_TBXCELLMAP off (`rank` is
/// its `XCellIndex::Rank`):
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
    let kept = lookup.backbone.len() - X_COMPACT_END;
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

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:75-130 (as above `x_scan_subject_bf`)
/// LOSAT_X_TBXCELLMAP: `x_scan_subject_bf` for a compacted table whose `index` is a map (a
/// `Map16` or `Map32`): the same words, the same cells, the same offset pairs and `s_range`;
/// `offset_pairs` must hold `array_size + X_SCAN_BF_SLACK` entries.
///
/// Out of line: the units' scan loops (`x_pair_par.rs`) hold the call only.
#[inline(never)]
pub(crate) fn x_scan_subject_map(
    lookup: &BlastAaLookupTable,
    index: &XCellIndex,
    subject: &[u8],
    seq_ranges: &[(i32, i32)],
    offset_pairs: &mut [BlastOffsetPair],
    array_size: i32,
    s_range: &mut [i32; 3],
    base: u32,
) -> i32 {
    // The forms, by the number's element (`N`), the index's (`I`) and the word size: an index has
    // 5 bits a letter.
    macro_rules! ranges {
        ($index:ty, $word:literal, $map:expr) => {{
            let map = $map;
            ranges!(x_map_ranges, $index, $word, XByMap(map.as_ptr()), map.len())
        }};
        ($ranges:ident, $index:ty, $word:literal, $find:expr, $len:expr) => {
            $ranges::<_, $index, $word>(
                lookup,
                $find,
                $len,
                subject,
                seq_ranges,
                offset_pairs,
                array_size,
                s_range,
                base,
            )
        };
    }
    match (index, lookup.word_length) {
        (XCellIndex::Map16(map), 2) => ranges!(u16, 2, map),
        (XCellIndex::Map16(map), 3) => ranges!(u16, 3, map),
        (XCellIndex::Map16(map), 4) => ranges!(u32, 4, map),
        (XCellIndex::Map32(map), 4) => ranges!(u32, 4, map),
        (XCellIndex::Near(near, first), word) => {
            let (find, len) = (XByNear(near.as_ptr(), first.as_ptr()), near.len());
            match word {
                2 => ranges!(x_map_ranges, u16, 2, find, len),
                3 => ranges!(x_map_ranges, u16, 3, find, len),
                _ => ranges!(x_map_ranges, u32, 4, find, len),
            }
        }
        #[cfg(target_arch = "x86_64")]
        // SAFETY: the CPU has popcnt.
        (XCellIndex::Pair(pairs), word) if x_popcnt() => unsafe {
            let (find, len) = (XByPair(pairs.as_ptr()), pairs.len() * 32);
            match word {
                2 => ranges!(x_map_ranges_popcnt, u16, 2, find, len),
                3 => ranges!(x_map_ranges_popcnt, u16, 3, find, len),
                _ => ranges!(x_map_ranges_popcnt, u32, 4, find, len),
            }
        },
        (XCellIndex::Pair(pairs), word) => {
            let (find, len) = (XByPair(pairs.as_ptr()), pairs.len() * 32);
            match word {
                2 => ranges!(x_map_ranges, u16, 2, find, len),
                3 => ranges!(x_map_ranges, u16, 3, find, len),
                _ => ranges!(x_map_ranges, u32, 4, find, len),
            }
        }
        (_, word_length) => panic!("no cell map of this form at word size {word_length}"),
    }
}

fn x_probe() -> u32 {
    static P: std::sync::OnceLock<u32> = std::sync::OnceLock::new();
    *P.get_or_init(|| std::env::var("LOSAT_PROBE_CELLS").map_or(0, |v| v.parse().unwrap()))
}

/// PROBE: how a word's index gives its cell.
trait XFind: Copy {
    /// What the list keeps of the index, and whether the word has a cell.
    unsafe fn x_look(self, index: u32) -> (u32, usize);
    /// The cell's place, from what the list kept.
    unsafe fn x_cell(self, kept: u32) -> usize;
}
#[derive(Clone, Copy)]
struct XByMap<N>(*const N);
impl<N: XCellNumber> XFind for XByMap<N> {
    #[inline(always)]
    unsafe fn x_look(self, index: u32) -> (u32, usize) {
        let number: u32 = unsafe { *self.0.add(index as usize) }.into();
        (number, usize::from(number != 0))
    }
    #[inline(always)]
    unsafe fn x_cell(self, kept: u32) -> usize {
        kept as usize - 1
    }
}
#[derive(Clone, Copy)]
struct XByNear(*const u8, *const u32);
impl XFind for XByNear {
    #[inline(always)]
    unsafe fn x_look(self, index: u32) -> (u32, usize) {
        let number = u32::from(unsafe { *self.0.add(index as usize) });
        (index << 8 | number, usize::from(number != 0))
    }
    #[inline(always)]
    unsafe fn x_cell(self, kept: u32) -> usize {
        unsafe { *self.1.add((kept >> 15) as usize) as usize + (kept & 255) as usize - 1 }
    }
}
#[derive(Clone, Copy)]
struct XByPair(*const u64);
impl XFind for XByPair {
    #[inline(always)]
    unsafe fn x_look(self, index: u32) -> (u32, usize) {
        let pair = unsafe { *self.0.add((index >> 5) as usize) };
        (index, (pair as u32 >> (index & 31)) as usize & 1)
    }
    #[inline(always)]
    unsafe fn x_cell(self, kept: u32) -> usize {
        let pair = unsafe { *self.0.add((kept >> 5) as usize) };
        let below = pair as u32 & ((1u32 << (kept & 31)) - 1);
        (pair >> 32) as usize + below.count_ones() as usize
    }
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "popcnt")]
unsafe fn x_map_ranges_popcnt<F: XFind, I: XWordIndex, const WORD: usize>(
    lookup: &BlastAaLookupTable,
    find: F,
    words: usize,
    subject: &[u8],
    seq_ranges: &[(i32, i32)],
    offset_pairs: &mut [BlastOffsetPair],
    array_size: i32,
    s_range: &mut [i32; 3],
    base: u32,
) -> i32 {
    x_map_ranges::<F, I, WORD>(
        lookup,
        find,
        words,
        subject,
        seq_ranges,
        offset_pairs,
        array_size,
        s_range,
        base,
    )
}

/// The ranges of `x_scan_subject_map`, as `x_scan_subject_bf` walks them.
#[inline(always)]
fn x_map_ranges<F: XFind, I: XWordIndex, const WORD: usize>(
    lookup: &BlastAaLookupTable,
    find: F,
    words: usize,
    subject: &[u8],
    seq_ranges: &[(i32, i32)],
    offset_pairs: &mut [BlastOffsetPair],
    array_size: i32,
    s_range: &mut [i32; 3],
    base: u32,
) -> i32 {
    let word_length = lookup.word_length;
    let mut block = XMapBlock {
        index: [I::default(); X_BLOCK],
        cand: [MaybeUninit::uninit(); X_BLOCK],
    };
    let mut totalhits: i32 = 0;
    while determine_scanning_offsets(seq_ranges, word_length, word_length, s_range) {
        let s_last = s_range[2];
        totalhits += x_map_one_range::<F, I, WORD>(
            lookup,
            find,
            words,
            subject,
            &mut offset_pairs[totalhits as usize..],
            array_size - totalhits,
            s_range,
            base,
            &mut block,
        );
        if s_range[1] <= s_last {
            return totalhits;
        }
    }
    totalhits
}

// No NCBI counterpart: the bits of a letter in a table index (`BlastAaLookupTable::charsize` of
// NCBI's 28-letter alphabet).
const X_LETTER_BITS: u32 = 5;

// No NCBI counterpart: the integer of a block's table indexes.
/// A table index of the map scan: 16 bits hold three letters, 32 bits four.
trait XWordIndex: Copy + Default {
    /// The index with `letter` after its letters (ComputeTableIndex's step).
    fn x_with(self, letter: u8) -> Self;
    /// The index's low `bits` bits.
    fn x_low(self, bits: u32) -> usize;
    /// The index's low `bits` bits, in the same integer.
    fn x_masked(self, bits: u32) -> Self;
}

macro_rules! x_word_index {
    ($t:ty) => {
        impl XWordIndex for $t {
            #[inline(always)]
            fn x_with(self, letter: u8) -> Self {
                (self << X_LETTER_BITS) | Self::from(letter)
            }
            #[inline(always)]
            fn x_low(self, bits: u32) -> usize {
                self.x_masked(bits) as usize
            }
            #[inline(always)]
            fn x_masked(self, bits: u32) -> Self {
                self & (((1u32 << bits) - 1) as Self)
            }
        }
    };
}
x_word_index!(u16);
x_word_index!(u32);

/// What the map scan keeps of a block of words: their table indexes, and its candidates
/// (`subject offset << 32 | cell number plus 1`).
struct XMapBlock<I> {
    index: [I; X_BLOCK],
    cand: [MaybeUninit<u64>; X_BLOCK],
}

impl<I: XWordIndex> XMapBlock<I> {
    // NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_lookup.h:96-107 (ComputeTableIndex)
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:83-93
    /// Lists the words of `letters` that have a cell in `map`, `first` the subject offset (plus the
    /// scan's base) of the word at `letters[0]`, and returns how many. The list's length moves on by
    /// "not 0", without a branch. A word's index is that of NCBI's rolling index for any letter
    /// codes: both keep the low `5 * WORD` bits, which no earlier letter reaches.
    ///
    /// Out of line, one call per block, as `x_block_candidates`.
    ///
    /// # Safety
    /// `map` holds `1 << (5 * WORD)` numbers or more.
    #[inline(never)]
    unsafe fn x_list<F: XFind, const WORD: usize>(
        &mut self,
        letters: &[u8],
        find: F,
        first: u32,
    ) -> usize {
        let bits = X_LETTER_BITS * WORD as u32;
        let words = letters.len() - (WORD - 1);
        let index = &mut self.index[..words];
        for (index, word) in index.iter_mut().zip(letters.windows(WORD)) {
            let mut ix = I::default();
            for &letter in word {
                ix = ix.x_with(letter);
            }
            *index = ix.x_masked(bits);
        }
        let out = self.cand.as_mut_ptr().cast::<u64>();
        let mut n = 0usize;
        let mut position = u64::from(first) << 32;
        for index in index {
            // SAFETY: the index is below `1 << bits` (the caller's contract).
            let (kept, hit) = unsafe { find.x_look(index.x_low(bits) as u32) };
            // SAFETY: `n` is at most the number of words before this one, which is below `X_BLOCK`
            // (`self.index[..words]` above).
            unsafe { out.add(n).write(position | u64::from(kept)) };
            n += hit;
            position = position.wrapping_add(1 << 32);
        }
        n
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:75-127 (as above `x_scan_one_range_bf`,
// tblastx/x_aascan_bf.rs)
/// `x_scan_one_range_bf` on a compacted table with its map. The same checks of the range and the
/// table as `x_scan_one_range_bf`, once per call.
#[inline(always)]
fn x_map_one_range<F: XFind, I: XWordIndex, const WORD: usize>(
    lookup: &BlastAaLookupTable,
    find: F,
    words: usize,
    subject: &[u8],
    offset_pairs: &mut [BlastOffsetPair],
    array_size: i32,
    s_range: &mut [i32; 3],
    base: u32,
    block: &mut XMapBlock<I>,
) -> i32 {
    if s_range[1] > s_range[2] {
        return 0;
    }
    assert!(
        array_size >= 0 && offset_pairs.len() >= array_size as usize + X_SCAN_BF_SLACK,
        "offset array of {} entries for array_size {array_size}",
        offset_pairs.len()
    );
    let bits = X_LETTER_BITS * WORD as u32;
    assert!(
        lookup.word_length as usize == WORD
            && lookup.mask as usize == (1 << bits) - 1
            && words >= 1 << bits,
        "a cell map of {} numbers for the lookup mask {:#x}",
        words,
        lookup.mask
    );
    let (s_first, s_last) = assert_scan_range_bounds(subject.len(), WORD, s_range);
    let cells = lookup.backbone.as_ptr();
    let overflow = lookup.overflow.as_ptr();
    let dest = offset_pairs.as_mut_ptr();

    let mut totalhits: i32 = 0;
    let mut block_first = s_first;
    while block_first <= s_last {
        let block_last = s_last.min(block_first + X_BLOCK - 1);
        // SAFETY: `map` holds `1 << bits` numbers (asserted above).
        let n = unsafe {
            block.x_list::<F, WORD>(
                &subject[block_first..block_last + WORD],
                find,
                block_first as u32 + base,
            )
        };
        for c in &block.cand[..n] {
            // SAFETY: `x_list` wrote the first `n` candidates.
            let c = unsafe { c.assume_init() };
            let s_off = (c >> 32) as u32;
            let at = unsafe { find.x_cell(c as u32) };
            debug_assert!(at < lookup.backbone.len() - X_COMPACT_END);
            // SAFETY: a candidate's number is not 0, and the map's numbers go to the number of
            // kept cells (`x_cell_numbers`), which the backbone holds (`x_compact`, and the
            // compacted builders of `lookup/x_pair_lut.rs`).
            let cell = unsafe { cells.add(at) };
            // SAFETY: as above.
            let (numhits, cursor) = unsafe { ((*cell).num_used, (*cell).cursor()) };
            if numhits > array_size - totalhits {
                // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:118-123
                s_range[1] = (s_off - base) as i32;
                return totalhits;
            }
            let hits = numhits as usize;
            let in_cell = hits <= AA_HITS_PER_CELL;
            debug_assert!(hits > 0);
            debug_assert!(in_cell || cursor + hits <= lookup.overflow.len());
            // Where the hits are: the cell's own entries, or its run in the overflow array (of a
            // cell with its own entries `cursor` names nothing, and that address is not read).
            let src = std::hint::select_unpredictable(
                in_cell,
                cell.cast::<i32>().wrapping_add(1),
                overflow.wrapping_add(cursor),
            );
            // The first four of the hits, then the four that end at the last one or at the eighth
            // (the same four again when there are at most four).
            let second = hits.clamp(4, 8) - 4;
            // SAFETY: Reads. In a cell `second` is 0, and the four integers from its entries on are
            // its three entries and the first field of the cell after it, which the backbone holds
            // also for the last kept cell (`X_COMPACT_END`). A run has four hits or more, all in
            // the overflow array (the builders' cursors), and `second + 4 <= hits`, as are
            // `i.min(hits - 4) + 4` below. Every integer of the cells and the runs is initialised.
            // Writes. They end at `totalhits + max(hits, 4)`, and `totalhits + hits <= array_size`
            // with `hits >= 1` (a kept cell has hits), so at most `X_SCAN_BF_SLACK` entries past
            // `array_size`, which the array has (asserted above).
            unsafe {
                let d = dest.add(totalhits as usize);
                x_put4(d, src, s_off);
                x_put4(d.add(second), src.add(second), s_off);
                let mut i = 8;
                while i < hits {
                    let from = i.min(hits - 4);
                    x_put4(d.add(from), src.add(from), s_off);
                    i += 4;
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

// `x_put4` writes four pairs: with the one hit a kept cell has at least, three past `array_size`.
const _: () = assert!(X_SCAN_BF_SLACK >= 3 && AA_HITS_PER_CELL == 3);

// The vector forms of `x_put4` write a pair as its two 32-bit integers in this order.
const _: () = assert!(
    std::mem::size_of::<BlastOffsetPair>() == 8
        && std::mem::offset_of!(BlastOffsetPair, q_off) == 0
        && std::mem::offset_of!(BlastOffsetPair, s_off) == 4
);

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:106-116
/// Writes the four pairs of the query offsets at `src` and `s_off` to `d`: with the vector
/// instructions every CPU of the target has (the compiler made four scalar copies of the plain
/// form, or of a part of it, on x86-64, aarch64 and wasm32), else one by one.
///
/// # Safety
/// Four integers are readable at `src` and four pairs writable at `d`.
#[inline(always)]
unsafe fn x_put4(d: *mut BlastOffsetPair, src: *const i32, s_off: u32) {
    // SAFETY: the caller's contract; the loads and stores are the unaligned ones of 16 bytes, two
    // pairs each, and their instructions belong to the target (the `cfg` of each block).
    #[cfg(target_arch = "x86_64")]
    unsafe {
        use std::arch::x86_64::*;
        let q = _mm_loadu_si128(src.cast());
        let s = _mm_set1_epi32(s_off as i32);
        _mm_storeu_si128(d.cast(), _mm_unpacklo_epi32(q, s));
        _mm_storeu_si128(d.add(2).cast(), _mm_unpackhi_epi32(q, s));
    }
    // SAFETY: as above.
    #[cfg(all(target_arch = "aarch64", target_endian = "little"))]
    unsafe {
        use std::arch::aarch64::*;
        let q = vld1q_s32(src);
        let s = vdupq_n_s32(s_off as i32);
        vst1q_s32(d.cast(), vzip1q_s32(q, s));
        vst1q_s32(d.add(2).cast(), vzip2q_s32(q, s));
    }
    // SAFETY: as above.
    #[cfg(all(target_arch = "wasm32", target_feature = "simd128"))]
    unsafe {
        use std::arch::wasm32::*;
        let q = v128_load(src.cast());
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
                q_off: *src.add(i) as u32,
                s_off,
            };
        }
    }
}

#[cfg(test)]
#[path = "x_scan_bf_tests.rs"]
mod tests;
