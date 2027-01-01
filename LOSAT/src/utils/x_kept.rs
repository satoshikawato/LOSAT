//! Short buffers that a thread keeps between pieces of work.
//!
//! No NCBI counterpart: it chooses only where LOSAT's short arrays lie; no value NCBI computes
//! changes.
//!
//! TBLASTX links many groups of a few HSPs (20 D. melanogaster cDNAs x the zebrafish cDNAs: 314,358
//! groups in the first batch of queries). In threaded WebAssembly all threads share one allocator
//! behind one lock, and an allocation for each group made them wait for it. So a thread takes its
//! short buffers from an `XKept` and gives them back.

use std::cell::RefCell;

/// No NCBI counterpart: the size of a kept buffer, in bytes: the arrays of a group of 130 to 156 HSPs,
/// or the positions of 4,096 HSPs. The work on a longer list hides its allocation.
pub(crate) const X_KEPT_BYTES: usize = 32 << 10;

/// No NCBI counterpart: the most buffers a thread keeps in one `XKept` (the index arrays of a replay
/// are three).
const X_KEPT_BUFFERS: usize = 4;

/// No NCBI counterpart: the buffers of one thread (a `thread_local!`) that are done, each with room
/// for `X_KEPT_BYTES`.
pub(crate) struct XKept<T>(RefCell<Vec<Vec<T>>>);

impl<T> XKept<T> {
    const ELEMENTS: usize = X_KEPT_BYTES / std::mem::size_of::<T>();

    pub(crate) const fn new() -> Self {
        Self(RefCell::new(Vec::new()))
    }

    /// An empty buffer with room for `n` elements, when a kept buffer is that large.
    pub(crate) fn take(&self, n: usize) -> Option<Vec<T>> {
        (n <= Self::ELEMENTS).then(|| {
            let kept = self.0.borrow_mut().pop();
            kept.unwrap_or_else(|| Vec::with_capacity(Self::ELEMENTS))
        })
    }

    /// Keeps `v` when it is a buffer of `take` (`v` becomes a new empty `Vec`); any other stays as it
    /// is. Returns whether `v` was one.
    pub(crate) fn give(&self, v: &mut Vec<T>) -> bool {
        if v.capacity() != Self::ELEMENTS {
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
