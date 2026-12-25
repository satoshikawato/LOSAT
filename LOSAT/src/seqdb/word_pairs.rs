//! Inverted lists for 15-bit BLASTP words in a validated block.
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:64-99
use super::{BlockRange, WordIndex, BUDGET, ROW};
use crate::seqdb::SequenceBlock;
use std::sync::Arc;

const KEYS: usize = 1 << 15;
const MAX_POSITIONS: usize = 1 << 20;

#[derive(Debug)]
pub(crate) struct Positions {
    start: Box<[u32]>,
    data: Box<[(u16, u16)]>,
    pub(crate) eligible: Box<[bool]>,
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:64-99
// Store every window. Short or oversized subjects keep their ordinary read.
impl Positions {
    fn build(block: &SequenceBlock) -> Option<Self> {
        if block.len() > u16::MAX as usize || block.protein_bytes().len() > MAX_POSITIONS + 2 {
            return None;
        }
        let mut start = vec![0u32; KEYS + 1];
        let mut eligible = Vec::with_capacity(block.len());
        let key = |w: &[u8]| {
            (usize::from(w[0]) << 10) | (usize::from(w[1]) << 5) | usize::from(w[2])
        };
        for row in 0..block.len() {
            let letters = block.protein(row);
            let ok = (3..=u16::MAX as usize).contains(&letters.len())
                && letters.iter().all(|&b| usize::from(b) < crate::utils::matrix::BLASTAA_SIZE);
            eligible.push(ok);
            if ok {
                for w in letters.windows(3) {
                    start[key(w) + 1] += 1;
                }
            }
        }
        for i in 1..start.len() {
            let previous = start[i - 1];
            start[i] += previous;
        }
        let count = start[KEYS] as usize;
        if count > MAX_POSITIONS {
            return None;
        }
        let mut data = Vec::new();
        data.try_reserve_exact(count).ok()?;
        data.resize(count, (0, 0));
        let mut next = start.clone();
        for (row, &ok) in eligible.iter().enumerate() {
            if ok {
                for (s, w) in block.protein(row).windows(3).enumerate() {
                    let at = &mut next[key(w)];
                    data[*at as usize] = (row as u16, s as u16);
                    *at += 1;
                }
            }
        }
        Some(Self {
            start: start.into_boxed_slice(),
            data: data.into_boxed_slice(),
            eligible: eligible.into_boxed_slice(),
        })
    }

    pub(crate) fn get(&self, key: usize) -> &[(u16, u16)] {
        &self.data[self.start[key] as usize..self.start[key + 1] as usize]
    }

    fn cost(&self) -> usize {
        ROW + self.eligible.len() + 4 * (self.start.len() + self.data.len())
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1409-1454
// Publish a complete inverted list within the regular cache's limits.
impl WordIndex {
    pub(crate) fn positions(&self, range: BlockRange) -> Option<Arc<Positions>> {
        self.cache.lock().ok()?.positions.get(&super::Span::from(range)).cloned()
    }

    pub(crate) fn record_positions(&self, range: BlockRange, block: &SequenceBlock) {
        if range.len() as usize != block.len() {
            return;
        }
        let Ok(_writer) = self.writer.try_lock() else { return };
        let key = super::Span::from(range);
        {
            let Ok(c) = self.cache.lock() else { return };
            if c.sealed || c.positions.contains_key(&key) {
                return;
            }
        }
        let Some(index) = Positions::build(block) else { return };
        let Ok(mut c) = self.cache.lock() else { return };
        if c.used + index.cost() > BUDGET || c.positions.try_reserve(1).is_err() {
            c.sealed = true;
            return;
        }
        c.used += index.cost();
        c.positions.insert(key, Arc::new(index));
    }
}
