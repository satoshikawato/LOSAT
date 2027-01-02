//! The purge of similar rows on bit planes (`LOSAT_X_PSIROWS`): the same decisions as
//! `stages::purge_biased_segments`, 64 positions of a pair of rows at a time.
//!
//! NCBI walks every pair of rows over the whole query, one position at a time. A row here is a
//! list of blocks of 64 positions, and a block holds one bit per position for each fact the walk
//! reads: the cell is aligned, its letter is not X, and the letter's bits. Two letters are equal
//! where no bit differs, so the walk's counts of a region (a maximal run of positions where either
//! row is aligned) are population counts.
//!
//! What the walk does in one region, from `_PSIPurgeSimilarAlignments`' two states:
//! - it starts to count at the region's first position where neither letter is X, or at the
//!   region's first position when that is position 0 (the walk starts in the counting state);
//! - `effective_length` is the number of positions where neither letter is X: none of them lies
//!   before the start;
//! - `n_identical` is the number of those where both rows are aligned with one letter;
//! - at the region's end, when `effective_length` is not 0 and the identity reaches the limit, it
//!   purges the second row from the start to the region's end (`start + effective_length +
//!   n_x_residues`: every position from the start on is counted in one of the two).
//!
//! A purge changes only cells that the walk has passed, so the rest of the pair reads the same
//! bits as before it.
//
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_psi_priv.c:947-988
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_psi_priv.c:1066-1252

use super::stages::{PackedMsa, K_PSI_IDENTICAL, K_PSI_NEAR_IDENTICAL, K_QUERY_INDEX, X};
use super::PsiMsaCell;

const LETTER_BITS: usize = 6;

/// 64 positions of a row, in one cache line.
#[derive(Clone, Copy)]
#[repr(align(64))]
struct Block {
    aligned: u64,
    not_x: u64,
    letter: [u64; LETTER_BITS],
}

impl Block {
    /// Cells of letter 0 that are not aligned, which a purge leaves.
    const PURGED: Self = Self {
        aligned: 0,
        not_x: u64::MAX,
        letter: [0; LETTER_BITS],
    };

    fn new(cells: &[PsiMsaCell]) -> Self {
        let mut block = Self::PURGED;
        for (bit, cell) in cells.iter().enumerate() {
            // The readers of sequences and alignments give NCBIstdaa codes, all below 28.
            debug_assert!(cell.letter < 1 << LETTER_BITS);
            block.aligned |= u64::from(cell.is_aligned) << bit;
            block.not_x &= !(u64::from(cell.letter == X) << bit);
            for (plane, bits) in block.letter.iter_mut().enumerate() {
                *bits |= u64::from(cell.letter >> plane & 1) << bit;
            }
        }
        block
    }

    /// The positions where the two rows hold the same letter.
    #[inline(always)]
    fn same_letter(&self, other: &Self) -> u64 {
        let mut differs = 0;
        for (a, b) in self.letter.iter().zip(&other.letter) {
            differs |= a ^ b;
        }
        !differs
    }

    fn purge(&mut self, mask: u64) {
        self.aligned &= !mask;
        self.not_x |= mask;
        for bits in &mut self.letter {
            *bits &= !mask;
        }
    }
}

/// The bits `from..to` (`from < to <= 64`).
#[inline(always)]
fn bits(from: usize, to: usize) -> u64 {
    (u64::MAX >> (64 - (to - from))) << from
}

/// The region that the walk of a pair is in.
struct Region {
    start: Option<usize>,
    effective_length: u32,
    n_identical: u32,
}

impl Region {
    fn open(position: usize) -> Self {
        Self {
            start: (position == 0).then_some(0),
            effective_length: 0,
            n_identical: 0,
        }
    }

    /// Counts the region's positions in one block: `neither_is_x` and `identical` are its bits
    /// there.
    #[inline(always)]
    fn count(&mut self, block: usize, neither_is_x: u64, identical: u64) {
        if self.start.is_none() && neither_is_x != 0 {
            self.start = Some(block * 64 + neither_is_x.trailing_zeros() as usize);
        }
        self.effective_length += neither_is_x.count_ones();
        self.n_identical += identical.count_ones();
    }

    /// Where the walk's purge at the region's end starts, when it purges.
    #[inline(always)]
    fn purge_start(&self, max_percent_identity: f64) -> Option<usize> {
        let percent_identity = self.n_identical as f64 / self.effective_length as f64;
        self.start
            .filter(|_| self.effective_length > 0 && percent_identity >= max_percent_identity)
    }
}

/// `_PSIPurgeSimilarAlignments` of the rows `first` and `second`; `first_is_query` makes the first
/// row's cells count as not aligned for the regions. Calls `purged` with each range it purges from
/// `second`.
fn purge_pair(
    first: &[Block],
    second: &mut [Block],
    first_is_query: bool,
    max_percent_identity: f64,
    mut purged: impl FnMut(usize, usize),
) {
    let mut region: Option<Region> = None;
    for index in 0..second.len() {
        let (a, b) = (first[index], second[index]);
        let either = b.aligned | if first_is_query { 0 } else { a.aligned };
        let neither_is_x = either & a.not_x & b.not_x;
        let identical = neither_is_x & a.aligned & b.aligned & a.same_letter(&b);
        if either == u64::MAX {
            region
                .get_or_insert_with(|| Region::open(index * 64))
                .count(index, neither_is_x, identical);
            continue;
        }
        let mut from = 0;
        while from < 64 {
            let rest = either >> from;
            let length = if region.is_some() || rest & 1 != 0 {
                rest.trailing_ones() as usize
            } else if rest == 0 {
                break;
            } else {
                from += rest.trailing_zeros() as usize;
                continue;
            };
            let to = from + length;
            if length > 0 {
                let mask = bits(from, to);
                region
                    .get_or_insert_with(|| Region::open(index * 64 + from))
                    .count(index, neither_is_x & mask, identical & mask);
            }
            if to < 64 {
                let ended = region.take();
                if let Some(start) =
                    ended.and_then(|region| region.purge_start(max_percent_identity))
                {
                    purge_range(second, start, index * 64 + to, &mut purged);
                }
            }
            from = to;
        }
    }
    // A region that reaches the end of a query whose length is a multiple of 64.
    if let Some(start) = region.and_then(|region| region.purge_start(max_percent_identity)) {
        let stop = second.len() * 64;
        purge_range(second, start, stop, &mut purged);
    }
}

fn purge_range(
    row: &mut [Block],
    start: usize,
    stop: usize,
    purged: &mut impl FnMut(usize, usize),
) {
    for (index, block) in row
        .iter_mut()
        .enumerate()
        .take(stop.div_ceil(64))
        .skip(start / 64)
    {
        let from = start.saturating_sub(index * 64);
        let to = (stop - index * 64).min(64);
        block.purge(bits(from, to));
    }
    purged(start, stop);
}

/// `_PSIPurgeBiasedSegments`: each row against the query, then the pairs of rows by their distance.
pub(super) fn purge_biased_segments(msa: &mut PackedMsa) {
    let blocks = msa.query_length.div_ceil(64);
    if blocks == 0 {
        return;
    }
    let mut planes: Vec<Block> = Vec::with_capacity(blocks * msa.data.len());
    for row in &msa.data {
        planes.extend(row.chunks(64).map(Block::new));
    }
    let mut purge = |first: usize, second: usize, max_percent_identity: f64| {
        if !msa.use_sequence[first] || !msa.use_sequence[second] {
            return;
        }
        let (before, from_second) = planes.split_at_mut(second * blocks);
        let cells = &mut msa.data[second];
        let mut any_purge = false;
        purge_pair(
            &before[first * blocks..][..blocks],
            &mut from_second[..blocks],
            first == K_QUERY_INDEX,
            max_percent_identity,
            |start, stop| {
                cells[start..stop].fill(PsiMsaCell::default());
                any_purge = true;
            },
        );
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_psi_priv.c:2761-2804
        if any_purge && from_second[..blocks].iter().all(|block| block.aligned == 0) {
            msa.use_sequence[second] = false;
        }
    };
    let rows = msa.num_seqs + 1;
    for second in K_QUERY_INDEX + 1..rows {
        purge(K_QUERY_INDEX, second, K_PSI_IDENTICAL);
    }
    for distance in 1..rows {
        for first in 1..rows - distance {
            purge(first, first + distance, K_PSI_NEAR_IDENTICAL);
        }
    }
}

#[cfg(test)]
#[path = "x_purge_planes_tests.rs"]
mod tests;
