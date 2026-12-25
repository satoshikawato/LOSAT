//! Replay current-query matches from the validated 3-mer posting lists.
//! The block is query-local. One bit represents a subject start, never a
//! (query, subject) pair. Repeated query hits stay in the original lookup.
use super::{
    x_cell_per_hit, x_cell_per_hit_bf, x_hit_bf_for, x_scan_two_hit, BlastAaLookupTable,
    DiagStruct, XCell, XDiagTable, XDiagTest, X_PREFETCH_DISTANCE,
};
use crate::seqdb::{word_index::Positions, SequenceBlock};

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:64-115
#[path = "x_mu.rs"]
mod mu;

pub(crate) struct Block {
    replay: Option<mu::Replay>,
    pub(crate) joined: usize,
    pub(crate) calls: usize,
    first: usize,
    // First bitmap word and subject length (zero means the normal scan).
    rows: Vec<(u32, u16)>,
    bits: Vec<u64>,
    pub(crate) scans: usize,
    pub(crate) starts: usize,
}

impl Block {
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:75-115
    // Invert the order of enumeration, then recover scan order without a sort.
    // Gate::aa and the driver require the exact, unfolded 15-bit table.
    pub(crate) fn build(
        index: &Positions,
        block: &SequenceBlock,
        first: u32,
        pv: &[u32],
    ) -> Option<Box<Self>> {
        if index.eligible.len() != block.len() || block.len() > u16::MAX as usize {
            return None;
        }
        let mut rows = Vec::new();
        rows.try_reserve_exact(block.len()).ok()?;
        let mut size = 0usize;
        for (i, &ok) in index.eligible.iter().enumerate() {
            let len = if ok { u16::try_from(block.protein(i).len()).ok()? } else { 0 };
            rows.push((size as u32, len));
            if ok {
                size += usize::from(len.checked_sub(2)?).div_ceil(64);
            }
        }
        // At most one rounded-up word per row above the block's 2^20 starts.
        if size > (1 << 14) + rows.len() {
            return None;
        }
        let mut bits = Vec::new();
        bits.try_reserve_exact(size).ok()?;
        bits.resize(size, 0u64);
        for (base, &word) in pv.get(..1024)?.iter().enumerate() {
            let mut keys = word;
            while keys != 0 {
                let key = base * 32 + keys.trailing_zeros() as usize;
                keys &= keys - 1;
                for &(row, s) in index.get(key) {
                    let (at, len) = rows[usize::from(row)];
                    if s + 2 >= len {
                        return None;
                    }
                    bits[at as usize + usize::from(s >> 6)] |= 1u64 << (s & 63);
                }
            }
        }
        Some(Box::new(Self { first: first as usize, rows, bits, scans: 0, starts: 0, replay: None, joined: 0, calls: 0 }))
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:495-505
    fn row(&self, oid: usize, length: usize) -> Option<&[u64]> {
        let &(at, len) = self.rows.get(oid.checked_sub(self.first)?)?;
        if length < 3 || length != usize::from(len) {
            return None;
        }
        let start = at as usize;
        self.bits.get(start..start + (length - 2).div_ceil(64))
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:83-115
// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:495-606
// Each set bit selects one exact lookup cell. Read three letters only at
// those positions. Walk its inline or overflow offsets in original order.
// Reuse the normal per-hit test and the caller's original extension closure.
#[allow(clippy::too_many_arguments)]
pub(crate) fn scan<K: XCell, F>(
    direct: Option<(&mut Block, usize)>,
    lookup: &BlastAaLookupTable<K>,
    subject: &[u8],
    length: usize,
    diag_array: &mut [DiagStruct],
    mask: i32,
    offset: i32,
    window: i32,
    width: i32,
    mut candidate: F,
) where
    F: FnMut(i32, i32, i32, i32, &mut DiagStruct),
{
    let mut direct = direct;
    if let Some((block, oid)) = direct.as_mut() {
        if let Some(replay) = block.replay.as_ref() {
            if let Some(row) = oid.checked_sub(block.first).and_then(|i| replay.rows.get(i)) {
                if width == 3 && row.length != 0 && usize::from(row.length) == length
                    && replay.mask == mask && replay.window == window
                {
                    let table = &mut XDiagTable::new(diag_array, mask);
                    let mut calls = 0;
                    for &(s, _, q) in &row.events {
                        let (s, q) = (i32::from(s), i32::from(q));
                        let entry = table.entry(q, s);
                        if let Some((last, diff)) = super::x_test_hit(entry, s, offset, window, 3) {
                            candidate(q, s, last, diff, entry);
                            calls += 1;
                        }
                    }
                    block.scans += 1;
                    block.starts += row.events.len();
                    block.calls += calls;
                    return;
                }
            }
            return x_scan_two_hit(
                lookup, subject, length, diag_array, mask, offset, window, width, candidate,
            );
        }
    }
    let ready = direct.and_then(|(block, oid)| {
        if width != 3 || window <= 0 || block.row(oid, length).is_none() {
            return None;
        }
        Some((block, oid))
    });
    let Some((block, oid)) = ready else {
        return x_scan_two_hit(
            lookup, subject, length, diag_array, mask, offset, window, width, candidate,
        );
    };
    let bits = block.row(oid, length).expect("eligible row");
    let test = XDiagTest { diag_offset: offset, window, word_size: width, prefetch: X_PREFETCH_DISTANCE };
    let table = &mut XDiagTable::new(diag_array, mask);
    let bf = x_hit_bf_for(true, offset, length, window, width);
    let mut count = 0;
    for (i, &word) in bits.iter().enumerate() {
        let mut live = word;
        count += word.count_ones() as usize;
        while live != 0 {
            let s = i * 64 + live.trailing_zeros() as usize;
            live &= live - 1;
            let w = &subject[s..s + 3];
            let key = (usize::from(w[0]) << 10) | (usize::from(w[1]) << 5) | usize::from(w[2]);
            let hits = lookup.backbone[key].hits(&lookup.overflow);
            if let Some(bf) = bf {
                x_cell_per_hit_bf(hits, s as i32, table, test, bf, &mut candidate);
            } else {
                x_cell_per_hit(hits, s as i32, table, test, &mut candidate);
            }
        }
    }
    block.scans += 1;
    block.starts += count;
}
