//! Sparse backbone layout used for translated query groups. Construction
//! and scanning use the same presence-vector rank and density threshold.
//! The scanner and the counters it updates live in TBLASTX.
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:327-333

use super::{BackboneCell, BlastAaLookupTable};

// No NCBI counterpart: reads LOSAT_X_TBXSCANBF once (a switch of the strict set).
/// EXPERIMENT (LOSAT_X_TBXSCANBF): whether TBLASTX scans with `x_scan_subject_bf`.
pub(crate) fn x_tbx_scan_bf() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| crate::utils::xswitch::on("LOSAT_X_TBXSCANBF"))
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

// No NCBI counterpart (module text).
/// EXPERIMENT (LOSAT_X_TBXSCANBF): fewer than half of the table's backbone cells have their
/// presence bit set.
pub(crate) fn x_table_sparse(lookup: &BlastAaLookupTable) -> bool {
    let set: u64 = lookup.pv.iter().map(|word| word.count_ones() as u64).sum();
    2 * set < lookup.backbone.len() as u64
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
