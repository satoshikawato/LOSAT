//! The letters of a query, held once and shared by all that read them.

use std::ops::{Deref, Range};
use std::sync::Arc;

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_kappa.c:2326-2328
/// A range of a letter buffer; a clone shares the buffer (NCBI's contexts are offsets into one
/// `query->sequence`). The `Vec` is moved in, not copied. A loop over letters takes the slice once.
#[derive(Debug, Clone, Default)]
pub struct SharedLetters {
    block: Arc<Vec<u8>>,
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

    /// The letters to write: a buffer that others hold too is copied first, so they keep theirs.
    pub fn make_mut(&mut self) -> &mut [u8] {
        let (start, end) = (self.start, self.end);
        &mut Arc::make_mut(&mut self.block)[start..end]
    }

    /// The whole buffer, when nothing else holds it.
    pub fn into_unshared(self) -> Option<Vec<u8>> {
        Arc::try_unwrap(self.block).ok()
    }
}

impl From<Vec<u8>> for SharedLetters {
    #[inline]
    fn from(letters: Vec<u8>) -> Self {
        Self {
            start: 0,
            end: letters.len(),
            block: Arc::new(letters),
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
