//! Short buffers that a thread keeps between pieces of work.
//!
//! No NCBI counterpart: it chooses only where LOSAT's short arrays lie; no value NCBI computes
//! changes.
//!
//! TBLASTX links many groups of a few HSPs (20 D. melanogaster cDNAs x the zebrafish cDNAs: 314,358
//! groups in the first batch of queries). In threaded WebAssembly all threads share one allocator
//! behind one lock, and an allocation for each group made them wait for it. So a thread takes its
//! short buffers from an `XKept` and gives them back. Every buffer of an `XKept` has the same size;
//! of memory that is new from the system only the pages its users write are resident.

use std::cell::RefCell;

/// No NCBI counterpart: the most buffers a thread keeps in one `XKept` (the index arrays of a replay
/// are three).
const X_KEPT_BUFFERS: usize = 4;

/// No NCBI counterpart: the buffers of one thread (a `thread_local!`) that are done, and the number
/// of elements that each has room for.
pub(crate) struct XKept<T>(RefCell<Vec<Vec<T>>>, usize);

impl<T> XKept<T> {
    /// No buffer yet; each will have `bytes` bytes.
    pub(crate) const fn new(bytes: usize) -> Self {
        Self(RefCell::new(Vec::new()), bytes / std::mem::size_of::<T>())
    }

    /// An empty buffer with room for `n` elements, when a kept buffer is that large.
    pub(crate) fn take(&self, n: usize) -> Option<Vec<T>> {
        (n <= self.1).then(|| {
            let kept = self.0.borrow_mut().pop();
            kept.unwrap_or_else(|| Vec::with_capacity(self.1))
        })
    }

    /// Keeps `v` when it is a buffer of `take` (`v` becomes a new empty `Vec`); any other stays as it
    /// is. Returns whether `v` was one.
    pub(crate) fn give(&self, v: &mut Vec<T>) -> bool {
        if v.capacity() != self.1 {
            return false;
        }
        let mut v = std::mem::take(v);
        v.clear();
        let mut kept = self.0.borrow_mut();
        if kept.len() < X_KEPT_BUFFERS {
            kept.push(v);
        }
        true
    }
}

#[cfg(test)]
#[path = "x_kept_tests.rs"]
mod tests;
