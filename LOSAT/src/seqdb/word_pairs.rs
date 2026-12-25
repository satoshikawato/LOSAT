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

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:64-115
// LOSAT layout experiment inspired by Zhang et al., 2016, Fig. 1
// (doi:10.1186/s12859-016-1302-4). Blocking and compression change only
// storage. All overlapping starts and the reader's original row IDs survive.
const MU_LETTERS: usize = 128 * 1024;

#[derive(Debug)]
pub(crate) struct MuIndex {
    pub(crate) eligible: Box<[bool]>,
    pub(crate) blocks: Box<[MuBlock]>,
}

#[derive(Debug)]
pub(crate) struct MuBlock {
    pub(crate) rows: Box<[u16]>,
    pub(crate) max_len: usize,
    start: Box<[u32]>,
    lists: MuLists,
}

#[derive(Debug)]
enum MuLists {
    Raw(Box<[(u16, u16)]>),
    Packed(Box<[u16]>),
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:75-115
// Split counts above 255 into adjacent runs with a zero delta. For large gaps
// emit zero-count headers. Empty lists consume no headers. A sparse long row
// could otherwise introduce many headers, so bound the encoded size as well.
fn mu_pack(start: &mut [u32], data: &[(u16, u16)], limit: usize) -> Option<Box<[u16]>> {
    let mut packed = Vec::new();
    packed.try_reserve_exact((2 * data.len()).min(limit)).ok()?;
    let mut first = 0;
    for end in start.iter_mut().skip(1) {
        let mut list = &data[first..*end as usize];
        first = *end as usize;
        let mut previous = 0;
        while let Some(&(_, s)) = list.first() {
            let mut n = 1;
            while n < 255 && n < list.len() && list[n].1 == s {
                n += 1;
            }
            let mut delta = s - previous;
            let extra = n + usize::from(delta.saturating_sub(1) / 255) + 1;
            if packed.len() + extra > limit {
                return None;
            }
            packed.try_reserve(extra).ok()?;
            while delta > 255 {
                packed.push(255 << 8);
                delta -= 255;
            }
            packed.push((delta << 8) | n as u16);
            packed.extend(list[..n].iter().map(|&(row, _)| row));
            previous = s;
            list = &list[n..];
        }
        *end = packed.len() as u32;
    }
    Some(packed.into_boxed_slice())
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:75-115
impl MuBlock {
    #[inline]
    pub(crate) fn is_empty(&self, key: usize) -> bool {
        self.start[key] == self.start[key + 1]
    }

    #[inline]
    pub(crate) fn visit(&self, key: usize, mut hit: impl FnMut(u16, u16)) {
        let range = self.start[key] as usize..self.start[key + 1] as usize;
        match &self.lists {
            MuLists::Raw(data) => {
                for &(row, s) in &data[range] {
                    hit(row, s);
                }
            }
            MuLists::Packed(data) => {
                let mut list = &data[range];
                let mut s = 0;
                while let Some((&head, tail)) = list.split_first() {
                    s += head >> 8;
                    let (rows, rest) = tail.split_at(usize::from(head & 255));
                    for &row in rows {
                        hit(row, s);
                    }
                    list = rest;
                }
            }
        }
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:75-115
    // Two stable counting passes give (key, subject_offset, row) in linear
    // time, even for a single key shared by the whole block.
    fn build(block: &SequenceBlock, rows: &[u16], compact: bool, budget: usize) -> Option<Self> {
        let max_len = block.protein(usize::from(*rows.last()?)).len();
        let mut in_part = vec![false; block.len()];
        let mut offsets = vec![0u32; max_len - 2];
        let mut count = 0u32;
        let mut first = 0;
        for (s, dst) in offsets.iter_mut().enumerate() {
            while block.protein(usize::from(rows[first])).len() < s + 3 {
                first += 1;
            }
            *dst = count;
            count += (rows.len() - first) as u32;
        }
        let mut by_offset = Vec::new();
        by_offset.try_reserve_exact(count as usize).ok()?;
        by_offset.resize(count as usize, (0u16, 0u16));
        let mut start = vec![0u32; KEYS + 1];
        for &row in rows {
            in_part[usize::from(row)] = true;
        }
        for (row, &here) in in_part.iter().enumerate() {
            if !here {
                continue;
            }
            for (at, w) in offsets.iter_mut().zip(block.protein(row).windows(3)) {
                let key = (u16::from(w[0]) << 10) | (u16::from(w[1]) << 5) | u16::from(w[2]);
                start[usize::from(key) + 1] += 1;
                by_offset[*at as usize] = (row as u16, key);
                *at += 1;
            }
        }
        for i in 1..start.len() {
            let previous = start[i - 1];
            start[i] += previous;
        }
        let mut next = start.clone();
        let mut data = Vec::new();
        data.try_reserve_exact(count as usize).ok()?;
        data.resize(count as usize, (0u16, 0u16));
        let mut begin = 0;
        for (s, &end) in offsets.iter().enumerate() {
            for &(row, key) in &by_offset[begin..end as usize] {
                let at = &mut next[usize::from(key)];
                data[*at as usize] = (row, s as u16);
                *at += 1;
            }
            begin = end as usize;
        }
        let lists = if compact {
            MuLists::Packed(mu_pack(&mut start, &data, budget / 2)?)
        } else {
            MuLists::Raw(data.into_boxed_slice())
        };
        Some(Self { rows: rows.into(), max_len, start: start.into_boxed_slice(), lists })
    }

    fn cost(&self) -> usize {
        let bytes = match &self.lists {
            MuLists::Raw(data) => data.len() * 4,
            MuLists::Packed(data) => data.len() * 2,
        };
        size_of::<Self>() + self.rows.len() * 2 + self.start.len() * 4 + bytes
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1409-1454
// Contain all sorting within a validated reader block. The sorted rows only
// decide membership in each sub-block. The caller still visits original OIDs.
impl MuIndex {
    pub(crate) fn build(block: &SequenceBlock, compact: bool) -> Option<Self> {
        if block.len() > u16::MAX as usize || block.protein_bytes().len() > MAX_POSITIONS + 2 {
            return None;
        }
        let mut eligible = Vec::with_capacity(block.len());
        let mut by_length = vec![0usize; usize::from(u16::MAX) + 1];
        for row in 0..block.len() {
            let seq = block.protein(row);
            let ok = (3..=usize::from(u16::MAX)).contains(&seq.len())
                && seq.iter().all(|&b| usize::from(b) < crate::utils::matrix::BLASTAA_SIZE);
            eligible.push(ok);
            if ok {
                by_length[seq.len()] += 1;
            }
        }
        let mut n = 0;
        for at in &mut by_length {
            let count = *at;
            *at = n;
            n += count;
        }
        let mut sorted = vec![0u16; n];
        for (row, &ok) in eligible.iter().enumerate() {
            if ok {
                let at = &mut by_length[block.protein(row).len()];
                sorted[*at] = row as u16;
                *at += 1;
            }
        }
        let mut blocks = Vec::new();
        let mut remaining = BUDGET.checked_sub(ROW + eligible.len())?;
        let mut rest = sorted.as_slice();
        while !rest.is_empty() {
            let mut letters = 0;
            let mut end = 0;
            for &row in rest {
                letters += block.protein(usize::from(row)).len();
                if letters > MU_LETTERS {
                    break;
                }
                end += 1;
            }
            let part = MuBlock::build(block, &rest[..end], compact, remaining)?;
            remaining = remaining.checked_sub(part.cost())?;
            blocks.push(part);
            rest = &rest[end..];
        }
        Some(Self { eligible: eligible.into_boxed_slice(), blocks: blocks.into_boxed_slice() })
    }

    fn cost(&self) -> usize {
        ROW + self.eligible.len() + self.blocks.iter().map(MuBlock::cost).sum::<usize>()
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1409-1454
// Publish complete, immutable lists only. Missing blocks use the original scan.
impl WordIndex {
    pub(crate) fn mu_block(&self, range: BlockRange) -> Option<Arc<MuIndex>> {
        self.cache.lock().ok()?.mu_blocks.get(&super::Span::from(range)).cloned()
    }

    pub(crate) fn record_mu(&self, range: BlockRange, block: &SequenceBlock, compact: bool) {
        if range.len() as usize != block.len() {
            return;
        }
        let Ok(_writer) = self.writer.try_lock() else { return };
        let key = super::Span::from(range);
        {
            let Ok(c) = self.cache.lock() else { return };
            if c.sealed || c.mu_blocks.contains_key(&key) {
                return;
            }
        }
        let Some(index) = MuIndex::build(block, compact) else { return };
        let Ok(mut c) = self.cache.lock() else { return };
        let cost = index.cost();
        if c.used + cost > BUDGET || c.mu_blocks.try_reserve(1).is_err() {
            c.sealed = true;
            return;
        }
        c.used += cost;
        c.mu_blocks.insert(key, Arc::new(index));
    }
}

#[cfg(test)]
#[path = "word_pairs_tests.rs"]
mod tests;
