//! The list of a scan's records.
//!
//! No NCBI counterpart: the memory of LOSAT Web's engine.

use std::ops::Index;

use super::ScanRecord;

/// The records of a scan: a first block that grows with its records, as a `Vec` does, and behind it
/// blocks of `BLOCK` records each. A full block stays where it is, so the list of a long input never
/// needs one piece of memory for all its records, nor a second one while it grows; and a short list
/// is its first block alone and takes what a `Vec` takes, with no list of blocks.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct RecordList {
    /// At most `BLOCK` records.
    first: Vec<ScanRecord>,
    /// The blocks behind the first, which is full then: each but the last is full, and none is empty.
    later: Vec<Vec<ScanRecord>>,
}

impl RecordList {
    /// The records of a block: 56 KiB in wasm32, which with the allocator's header is less than a
    /// page (64 KiB), the step in which the module's memory grows.
    pub const BLOCK: usize = 1024;

    pub fn push(&mut self, record: ScanRecord) {
        if self.first.len() < Self::BLOCK {
            return self.first.push(record);
        }
        match self.later.last_mut() {
            Some(block) if block.len() < Self::BLOCK => block.push(record),
            _ => {
                let mut block = Vec::with_capacity(Self::BLOCK);
                block.push(record);
                self.later.push(block);
            }
        }
    }

    pub fn len(&self) -> usize {
        let behind = self
            .later
            .last()
            .map_or(0, |last| (self.later.len() - 1) * Self::BLOCK + last.len());
        self.first.len() + behind
    }

    pub fn is_empty(&self) -> bool {
        self.first.is_empty()
    }

    pub fn iter(&self) -> impl Iterator<Item = &ScanRecord> + '_ {
        self.first.iter().chain(self.later.iter().flatten())
    }
}

impl Index<usize> for RecordList {
    type Output = ScanRecord;

    fn index(&self, at: usize) -> &ScanRecord {
        match at.checked_sub(Self::BLOCK) {
            None => &self.first[at],
            Some(at) => &self.later[at / Self::BLOCK][at % Self::BLOCK],
        }
    }
}

#[cfg(test)]
#[path = "list_tests.rs"]
mod tests;
