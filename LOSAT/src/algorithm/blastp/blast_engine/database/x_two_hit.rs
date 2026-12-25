//! A conservative join of the current query lookup and a complete protein block.
//! Only the decision to read a subject is made here, never a reported hit.
use crate::algorithm::blastp::blast_engine::BlastpRuntimeLookup;
use crate::algorithm::tblastx::lookup::{BlastAaLookupTable, XCell, XHit};
use crate::seqdb::word_index::Positions;

const NONE: u16 = u16::MAX;
const MULTIPLE: u16 = NONE - 1;

// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:509-573
// A two-hit extension needs two non-overlapping starts on the same masked
// diagonal, strictly less than window apart. Positions arrive in word order.
// After two incompatible starts, keep any third event. This can add reads,
// but cannot hide any pair. No valid stored start equals either sentinel.
#[inline]
fn possible(slot: &mut u16, s: u16, window: i32) -> bool {
    match *slot {
        NONE => *slot = s,
        MULTIPLE => return true,
        first if first == s => {}
        first => {
            let d = i32::from(first.abs_diff(s));
            if d >= 3 && d < window {
                return true;
            }
            *slot = MULTIPLE;
        }
    }
    false
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:64-112
// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:509-573
// The current table already contains the neighbourhood words and all offsets.
// Fold only low bits of the diagonal when needed to cap scratch at 8 MiB.
// Equal diagonals stay equal, and a collision can only keep more subjects.
fn select<C: XCell>(
    index: &Positions,
    table: &BlastAaLookupTable<C>,
    diag_mask: i32,
    window: i32,
) -> Option<Vec<bool>> {
    let mut skip = index.eligible.to_vec();
    let mut columns = usize::try_from(diag_mask).ok()?.checked_add(1)?;
    if skip.is_empty() || !columns.is_power_of_two() || window <= 0 || table.word_length != 3 {
        return None;
    }
    while columns > (1 << 22) / skip.len() {
        columns /= 2;
    }
    let mut cells = Vec::new();
    cells.try_reserve_exact(columns * skip.len()).ok()?;
    cells.resize(columns * skip.len(), NONE);
    for (b, &bits) in table.pv.iter().take(1 << 10).enumerate() {
        let mut pending = bits;
        while pending != 0 {
            let key = b * 32 + pending.trailing_zeros() as usize;
            pending &= pending - 1;
            let list = index.get(key);
            if list.is_empty() {
                continue;
            }
            let offsets = table.backbone.get(key)?.hits(&table.overflow);
            if offsets.is_empty() {
                return None;
            }
            for &(row, s) in list {
                let row = usize::from(row);
                if !skip[row] {
                    continue;
                }
                for &offset in offsets {
                    let d = (offset.q() as usize).wrapping_sub(usize::from(s)) & (columns - 1);
                    if possible(&mut cells[row * columns + d], s, window) {
                        skip[row] = false;
                        break;
                    }
                }
            }
        }
    }
    Some(skip)
}

pub(super) fn exclusions(
    index: &Positions,
    lookup: &BlastpRuntimeLookup,
    diag_mask: i32,
    window: i32,
) -> Option<Vec<bool>> {
    match lookup {
        BlastpRuntimeLookup::Aa(t) => select(index, t, diag_mask, window),
        BlastpRuntimeLookup::Aa16(t) => select(index, t, diag_mask, window),
        _ => None,
    }
}

#[cfg(test)]
#[path = "x_two_hit_tests.rs"]
mod tests;
