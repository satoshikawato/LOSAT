//! Two-level binning adapted from Zhang et al., 2016, Figs. 3-4,
//! doi:10.1186/s12859-016-1302-4. The lookup, hit test, extension and
//! preliminary collector remain LOSAT's. Only the serial full-row path enters.
use super::{BlastAaLookupTable, Block, SequenceBlock, XCell};
use crate::algorithm::tblastx::lookup::XHit;
use crate::seqdb::word_index::MuIndex;

pub(super) struct Replay {
    pub(super) rows: Vec<Row>,
    pub(super) mask: i32,
    pub(super) window: i32,
}

#[derive(Default)]
pub(super) struct Row {
    pub(super) length: u16,
    // Subject offset, rank in the lookup cell, query offset. Ties on s
    // must be replayed in cell order, which need not be increasing q.
    pub(super) events: Vec<(u16, u16, u16)>,
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:75-115
// Transpose the actual lookup, including every neighbor and repeated offset.
// Store each word once per matching q. Do not rebuild a substitution matrix.
fn by_query<K: XCell>(table: &BlastAaLookupTable<K>, n: usize) -> Option<Vec<Vec<(u16, u16)>>> {
    let mut keys = vec![Vec::new(); n];
    let mut total = 0usize;
    for (base, &word) in table.pv.get(..1024)?.iter().enumerate() {
        let mut bits = word;
        while bits != 0 {
            let key = base * 32 + bits.trailing_zeros() as usize;
            bits &= bits - 1;
            let hits = table.backbone.get(key)?.hits(&table.overflow);
            total += hits.len();
            if total > 1 << 20 || hits.is_empty() {
                return None;
            }
            for (rank, &hit) in hits.iter().enumerate() {
                keys.get_mut(usize::try_from(hit.q()).ok()?)?
                    .push((key as u16, u16::try_from(rank).ok()?));
            }
        }
    }
    Some(keys)
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:509-606
// For a given row on one diagonal, retain the first usable pair and
// EVERYTHING after it. Only the real extension can decide when to reset.
// Before that first pair an overlap never replaces the previous anchor.
// A new diagonal never belongs to a previous subject's pending hit.
#[derive(Default, Clone, Copy)]
struct Anchor {
    tag: usize,
    s: u16,
    rank: u16,
    live: bool,
}

impl Block {
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_extend.c:46-65,160-173
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:509-606
    pub(crate) fn mu<K: XCell>(
        index: &MuIndex,
        block: &SequenceBlock,
        first: u32,
        table: &BlastAaLookupTable<K>,
        mask: i32,
        window: i32,
    ) -> Option<Box<Self>> {
        let n = usize::from(u16::try_from(table.query_length).ok()?);
        let size = usize::try_from(mask).ok()?.checked_add(1)?;
        // Different true diagonals using a common masked entry are separated
        // by at least a window, even at opposite ends of this query.
        if n < 3 || table.word_length != 3 || index.eligible.len() != block.len()
            || !(1..=65535).contains(&window) || !size.is_power_of_two()
            || size < n + window as usize
        {
            return None;
        }
        let keys = by_query(table, n)?;
        let mut rows: Vec<Row> = (0..block.len()).map(|_| Row::default()).collect();
        let mut last = vec![Anchor::default(); rows.len()];
        let mut bins: Vec<Vec<(u16, u16, u16)>> = Vec::new();
        let mut joined = 0usize;
        let mut saved = 0usize;
        for part in &index.blocks {
            for &row in &part.rows {
                let row = usize::from(row);
                rows[row].length = u16::try_from(block.protein(row).len()).ok()?;
            }
            bins.resize_with(n + part.max_len, Vec::new);
            let mut count = 0usize;
            // Level 1. q increases, so s also increases within a fixed
            // diagonal d=s-q. Bias by n to represent negative d.
            for (q, list) in keys.iter().enumerate() {
                let bias = n - q;
                for &(key, rank) in list {
                    let key = usize::from(key);
                    if part.is_empty(key) {
                        continue;
                    }
                    part.visit(key, |row, s| {
                        bins[bias + usize::from(s)].push((row, s, rank));
                        count += 1;
                    });
                    // Bound the transient storage, even for repetitive inputs.
                    // Abandon the complete reader block before any callback.
                    if count > 1 << 20 {
                        return None;
                    }
                }
            }
            joined += count;
            // Level 2. A row belongs to just one inner block, so a diagonal
            // tag can be reused for the next block without clearing last.
            for (tag, bin) in bins.iter_mut().enumerate().skip(1) {
                for &(row, s, rank) in bin.iter() {
                    let row = usize::from(row);
                    let a = &mut last[row];
                    if a.tag != tag || (!a.live && i32::from(s - a.s) >= window) {
                        *a = Anchor { tag, s, rank, live: false };
                        continue;
                    }
                    let q_at = |p| (usize::from(p) + n - tag) as u16;
                    if !a.live {
                        if s - a.s < 3 {
                            continue;
                        }
                        rows[row].events.push((a.s, a.rank, q_at(a.s)));
                        a.live = true;
                        saved += 1;
                    }
                    rows[row].events.push((s, rank, q_at(s)));
                    saved += 1;
                    if saved > 1 << 20 {
                        return None;
                    }
                }
                bin.clear();
            }
        }
        // Restore the order of calls to the original extension. No reorder
        // of OIDs, HSPs or scores is needed at the handoff to the collector.
        for row in &mut rows {
            row.events.sort_unstable();
        }
        Some(Box::new(Self {
            first: first as usize,
            rows: Vec::new(),
            bits: Vec::new(),
            scans: 0,
            starts: 0,
            joined,
            calls: 0,
            replay: Some(Replay { rows, mask, window }),
        }))
    }
}
