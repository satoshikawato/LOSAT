//! A query's letters, in one buffer for the frame, the lookup context and the redo that read them.

use std::ops::{Deref, Range};
use std::sync::Arc;

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_kappa.c:2326-2328
/// A range of a buffer of letters; a clone shares the buffer (NCBI's contexts are offsets into one
/// `query->sequence`). The buffer is copied once, when it is made from a `Vec`.
#[derive(Debug, Clone)]
pub struct SharedLetters {
    block: Arc<[u8]>,
    start: usize,
    end: usize,
}

impl SharedLetters {
    #[inline]
    pub fn as_slice(&self) -> &[u8] {
        &self.block[self.start..self.end]
    }

    /// The letters `range` of these, in the same buffer.
    pub fn range(&self, range: Range<usize>) -> Self {
        assert!(range.start <= range.end && range.end <= self.len());
        Self {
            block: Arc::clone(&self.block),
            start: self.start + range.start,
            end: self.start + range.end,
        }
    }
}

impl Default for SharedLetters {
    fn default() -> Self {
        Vec::new().into()
    }
}

impl From<Vec<u8>> for SharedLetters {
    #[inline]
    fn from(letters: Vec<u8>) -> Self {
        Self {
            start: 0,
            end: letters.len(),
            block: letters.into(),
        }
    }
}

impl Deref for SharedLetters {
    type Target = [u8];

    #[inline]
    fn deref(&self) -> &[u8] {
        self.as_slice()
    }
}

impl PartialEq for SharedLetters {
    fn eq(&self, other: &Self) -> bool {
        self.as_slice() == other.as_slice()
    }
}

impl Eq for SharedLetters {}

#[cfg(test)]
#[path = "shared_letters_tests.rs"]
mod tests;
