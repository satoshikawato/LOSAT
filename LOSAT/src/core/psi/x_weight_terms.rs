//! The normalized sequence weights of a position from tables that go with it along the query
//! (`LOSAT_X_PSIROWS`): the same sums, in the same order, as
//! `stages::calculate_normalized_sequence_weights`.
//!
//! At every position NCBI counts the letters of each column of the aligned block over the rows
//! aligned at the position, and then adds to each row's sum, column by column, the term of the
//! row's letter: 1 / (the letter's count x the column's distinct letters). The next position does
//! it all again, though the rows change only where an aligned region starts or ends. Here the
//! counts of each column stay: a row that enters or leaves changes its own letters' counts, a
//! column that enters the block is counted once, and positions with the same rows and the same
//! block take the weights as they are. The terms are made once per column and letter instead of
//! once per row, and each row's sum adds the same terms from the left column to the right one.
//
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_psi_priv.c:1785-1871

use super::stages::{AlignedBlock, Msa, SequenceWeights, EFFECTIVE_ALPHABET, GAP, X};
use crate::utils::matrix::BLASTAA_SIZE;

/// Rows whose sums are added side by side.
const LANES: usize = 8;

/// Columns whose terms are made at once: every row adds them before the next ones are made.
const RUN: usize = 64;

/// A table over the letters, a power of two long so that a masked letter needs no check.
const TERMS: usize = 32;
const _: () = assert!(BLASTAA_SIZE <= TERMS);

/// The letters of one column over the rows of the tables.
#[derive(Clone, Copy)]
struct Column {
    /// `residue_counts_for_column`.
    counts: [u32; BLASTAA_SIZE],
    /// `num_distinct_residues_for_column`.
    distinct: u32,
}

impl Column {
    const EMPTY: Self = Self {
        counts: [0; BLASTAA_SIZE],
        distinct: 0,
    };

    #[inline(always)]
    fn enter(&mut self, letter: u8) {
        let count = &mut self.counts[letter as usize];
        self.distinct += u32::from(*count == 0);
        *count += 1;
    }

    #[inline(always)]
    fn leave(&mut self, letter: u8) {
        let count = &mut self.counts[letter as usize];
        *count -= 1;
        self.distinct -= u32::from(*count == 0);
    }

    /// `num_local_std_letters`, at most `EFFECTIVE_ALPHABET`.
    fn std_letters(&self) -> usize {
        let not_std =
            u32::from(self.counts[GAP as usize] != 0) + u32::from(self.counts[X as usize] != 0);
        ((self.distinct - not_std) as usize).min(EFFECTIVE_ALPHABET)
    }

    fn terms(&self, terms: &mut [f64; TERMS]) {
        for (term, &count) in terms.iter_mut().zip(&self.counts) {
            *term = 1.0 / (count.wrapping_mul(self.distinct)) as f64;
        }
    }
}

/// Adds to `sums`, the sums of `rows` (at most `LANES`), the terms of the columns from `from` on.
#[inline(always)]
fn add_terms(msa: &Msa, rows: &[usize], from: usize, terms: &[[f64; TERMS]], sums: &mut [f64]) {
    let columns = from..from + terms.len();
    if let (Ok(rows), Ok(sums)) = (
        <&[usize; LANES]>::try_from(rows),
        <&mut [f64; LANES]>::try_from(&mut *sums),
    ) {
        let cells = rows.map(|row| &msa.cell[row][columns.clone()]);
        let mut lanes = *sums;
        for (i, terms) in terms.iter().enumerate() {
            for (sum, cells) in lanes.iter_mut().zip(&cells) {
                *sum += terms[cells[i].letter as usize % TERMS];
            }
        }
        *sums = lanes;
        return;
    }
    for (sum, &row) in sums.iter_mut().zip(rows) {
        for (cell, terms) in msa.cell[row][columns.clone()].iter().zip(terms) {
            *sum += terms[cell.letter as usize % TERMS];
        }
    }
}

/// The tables, and the position they stand at.
pub(super) struct WeightTerms {
    columns: Vec<Column>,
    /// `row_sigma` of the position's rows, in their order.
    sums: Vec<f64>,
    /// The rows counted in `columns[block]`.
    rows: Vec<usize>,
    /// The columns counted, `left..end`.
    block: (usize, usize),
    /// The position that `rows` and `block` were last used for.
    position: Option<usize>,
}

impl WeightTerms {
    pub(super) fn new(query_length: usize) -> Self {
        Self {
            columns: vec![Column::EMPTY; query_length],
            sums: Vec::new(),
            rows: Vec::new(),
            block: (0, 0),
            position: None,
        }
    }

    /// `_PSICalculateNormalizedSequenceWeights` of `position`: its sigma, its distribution of
    /// distinct letters, and `norm_seq_weights` of the rows `aligned_seqs` (the other rows'
    /// entries are not written).
    pub(super) fn calculate(
        &mut self,
        msa: &Msa,
        aligned_blocks: &AlignedBlock,
        position: usize,
        aligned_seqs: &[usize],
        seq_weights: &mut SequenceWeights,
    ) {
        let (left, right) = aligned_blocks.pos_extnt[position];
        // The loop over the columns compares them as `Uint4`: none where the block starts at -1.
        let (first, end) = if left as u32 <= right as u32 {
            (left as usize, right as usize + 1)
        } else {
            (0, 0)
        };
        if let Some(before) = self.position {
            if self.rows == aligned_seqs && aligned_blocks.pos_extnt[before] == (left, right) {
                seq_weights.sigma[position] = seq_weights.sigma[before];
                seq_weights.pos_distinct_distrib[position] =
                    seq_weights.pos_distinct_distrib[before];
                self.position = Some(position);
                return;
            }
        }
        self.count(msa, aligned_seqs, (first, end));
        self.position = Some(position);

        let mut sigma: u32 = 0;
        let mut distinct_residues_found = false;
        self.sums.clear();
        self.sums.resize(aligned_seqs.len(), 0.0);
        let mut terms = [[0.0; TERMS]; RUN];
        for from in (first..end).step_by(RUN) {
            let to = (from + RUN).min(end);
            let terms = &mut terms[..to - from];
            for (column, terms) in self.columns[from..to].iter().zip(terms.iter_mut()) {
                sigma = sigma.wrapping_add(column.distinct);
                seq_weights.pos_distinct_distrib[position][column.std_letters()] += 1;
                distinct_residues_found |= column.distinct > 1;
                column.terms(terms);
            }
            for (rows, sums) in aligned_seqs.chunks(LANES).zip(self.sums.chunks_mut(LANES)) {
                add_terms(msa, rows, from, terms, sums);
            }
        }
        seq_weights.sigma[position] = sigma as f64;
        if !distinct_residues_found {
            for &seq_idx in aligned_seqs {
                seq_weights.norm_seq_weights[seq_idx] = 1.0 / aligned_seqs.len() as f64;
            }
            return;
        }
        let extent = (right - left + 1) as f64;
        for (&seq_idx, sum) in aligned_seqs.iter().zip(&self.sums) {
            seq_weights.norm_seq_weights[seq_idx] = sum / extent;
        }
        let mut weight_sum = 0.0;
        for &seq_idx in aligned_seqs {
            weight_sum += seq_weights.norm_seq_weights[seq_idx];
        }
        for &seq_idx in aligned_seqs {
            seq_weights.norm_seq_weights[seq_idx] /= weight_sum;
        }
    }

    /// Makes the counts those of `rows` over the columns of `block`.
    fn count(&mut self, msa: &Msa, rows: &[usize], block: (usize, usize)) {
        let (first, end) = block;
        let kept = (first.max(self.block.0), end.min(self.block.1));
        let (mut enter, mut leave) = (Vec::new(), Vec::new());
        let (mut old, mut new) = (self.rows.iter().peekable(), rows.iter().peekable());
        loop {
            match (old.peek(), new.peek()) {
                (Some(a), Some(b)) if a == b => {
                    old.next();
                    new.next();
                }
                (Some(&&a), b) if b.is_none_or(|&&b| a < b) => {
                    leave.push(a);
                    old.next();
                }
                (_, Some(&&b)) => {
                    enter.push(b);
                    new.next();
                }
                (_, None) => break,
            }
        }
        // The columns that stay, when fewer rows change than the block has.
        let kept = if kept.0 < kept.1 && enter.len() + leave.len() < rows.len() {
            for &row in &leave {
                for (column, cell) in self.columns[kept.0..kept.1]
                    .iter_mut()
                    .zip(&msa.cell[row][kept.0..kept.1])
                {
                    column.leave(cell.letter);
                }
            }
            for &row in &enter {
                for (column, cell) in self.columns[kept.0..kept.1]
                    .iter_mut()
                    .zip(&msa.cell[row][kept.0..kept.1])
                {
                    column.enter(cell.letter);
                }
            }
            kept
        } else {
            (first, first)
        };
        for (from, to) in [(first, kept.0), (kept.1, end)] {
            self.columns[from..to].fill(Column::EMPTY);
            for &row in rows {
                for (column, cell) in self.columns[from..to]
                    .iter_mut()
                    .zip(&msa.cell[row][from..to])
                {
                    column.enter(cell.letter);
                }
            }
        }
        self.rows.clear();
        self.rows.extend_from_slice(rows);
        self.block = block;
    }
}

#[cfg(test)]
#[path = "x_weight_terms_tests.rs"]
mod tests;
