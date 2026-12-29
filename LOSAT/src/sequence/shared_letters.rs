//! A query's letters, in one buffer for the frame, the lookup context and the redo that read them.

use std::ops::{Deref, Range};
use std::ptr::NonNull;
use std::sync::Arc;

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_kappa.c:2326-2328
/// A range of a buffer of letters; a clone shares the buffer (NCBI's contexts are offsets into one
/// `query->sequence`). The buffer is the `Vec` it was made from: no letter is copied. The value
/// holds the address and the length of its letters, so a read costs what a `Vec`'s does (the
/// two-hit extensions read a context's letters at every pair of hits), in the size of a `Vec`.
#[derive(Clone)]
pub struct SharedLetters {
    /// Letters inside `buffer`.
    letters: NonNull<[u8]>,
    /// Keeps the letters allocated. Nothing writes to it after `from`.
    buffer: Arc<Vec<u8>>,
}

// SAFETY: `letters` points into `buffer`, which every thread only reads and which is freed with
// the last `Arc` of it; an `Arc<Vec<u8>>` and a `&[u8]` are both `Send` and `Sync`.
unsafe impl Send for SharedLetters {}
// SAFETY: as for `Send`.
unsafe impl Sync for SharedLetters {}

impl SharedLetters {
    #[inline(always)]
    pub fn as_slice(&self) -> &[u8] {
        // SAFETY: `letters` was made from a slice of the `Vec` in `buffer` (`from`, `range`), which
        // this value keeps alive; the `Vec` is private and never borrowed mutably, so its letters
        // neither move nor change.
        unsafe { self.letters.as_ref() }
    }

    /// The letters `range` of these, in the same buffer.
    pub fn range(&self, range: Range<usize>) -> Self {
        Self {
            letters: NonNull::from(&self.as_slice()[range]),
            buffer: Arc::clone(&self.buffer),
        }
    }
}

impl std::fmt::Debug for SharedLetters {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        self.as_slice().fmt(f)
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
        let buffer = Arc::new(letters);
        Self {
            letters: NonNull::from(buffer.as_slice()),
            buffer,
        }
    }
}

impl Deref for SharedLetters {
    type Target = [u8];

    #[inline(always)]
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
