//! The list of a scan's records.
//!
//! No NCBI counterpart: the memory of LOSAT Web's engine.

use std::ops::Index;

use super::ScanRecord;

/// The records of a scan, in blocks of `BLOCK` records: a full block stays where it is, so the list
/// of a long input never needs one piece of memory for all its records, nor a second one while it
/// grows. The first block grows with its records, so that a short list takes what a `Vec` takes, and the
/// list of its one block.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct RecordList {
    /// Every block but the last is full, and none is empty.
    blocks: Vec<Vec<ScanRecord>>,
}

impl RecordList {
    /// The records of a block: 56 KiB in wasm32, which with the allocator's header is less than a
    /// page (64 KiB), the step in which the module's memory grows.
    pub const BLOCK: usize = 1024;

    pub fn push(&mut self, record: ScanRecord) {
        match self.blocks.last_mut() {
            Some(block) if block.len() < Self::BLOCK => block.push(record),
            last => {
                let room = last.map_or(0, |_| Self::BLOCK);
                let mut block = Vec::with_capacity(room);
                block.push(record);
                self.blocks.push(block);
            }
        }
    }

    pub fn len(&self) -> usize {
        self.blocks
            .last()
            .map_or(0, |last| (self.blocks.len() - 1) * Self::BLOCK + last.len())
    }

    pub fn is_empty(&self) -> bool {
        self.blocks.is_empty()
    }

    pub fn iter(&self) -> impl Iterator<Item = &ScanRecord> + '_ {
        self.blocks.iter().flatten()
    }
}

impl Index<usize> for RecordList {
    type Output = ScanRecord;

    fn index(&self, at: usize) -> &ScanRecord {
        &self.blocks[at / Self::BLOCK][at % Self::BLOCK]
    }
}

#[cfg(test)]
#[path = "list_tests.rs"]
mod tests;
