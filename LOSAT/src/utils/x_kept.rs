//! Short buffers that a thread keeps between pieces of work.
//!
//! No NCBI counterpart: it chooses only where LOSAT's short arrays lie; no value NCBI computes
//! changes.
//!
//! TBLASTX links many groups of a few HSPs (20 D. melanogaster cDNAs x the zebrafish cDNAs: 314,358
//! groups in the first batch of queries). In threaded WebAssembly all threads share one allocator
//! behind one lock, and an allocation for each group made them wait for it. With glibc, arrays of
//! 32 to 128 KiB that are freed at the top of the heap go back to the system, and the next ones are
//! faulted in again. So a thread takes its short buffers from an `XKept` and gives them back.

use std::cell::RefCell;

/// No NCBI counterpart: the size of the longest kept buffer, in bytes: glibc maps a buffer from this
/// size on for itself (its first `M_MMAP_THRESHOLD`), and `x_mapped` from `X_MAPPED_FROM` on.
pub(crate) const X_KEPT_BYTES: usize = 128 << 10;

/// No NCBI counterpart: the most buffers a thread keeps in one `XKept` (the index arrays of a replay
/// are three).
const X_KEPT_BUFFERS: usize = 4;

/// No NCBI counterpart: the buffers of one thread (a `thread_local!`) that are done, each with room
/// for a power of two (`take`).
pub(crate) struct XKept<T>(RefCell<Vec<Vec<T>>>);

impl<T> XKept<T> {
    const MOST: usize = X_KEPT_BYTES / std::mem::size_of::<T>();

    pub(crate) const fn new() -> Self {
        Self(RefCell::new(Vec::new()))
    }

    /// An empty buffer with room for `n` elements, when that is at most `X_KEPT_BYTES`: a kept one
    /// with the room, else a new one in place of a kept one. A new one has room for a power of two,
    /// so that lists of growing lengths do not each need their own.
    pub(crate) fn take(&self, n: usize) -> Option<Vec<T>> {
        if n > Self::MOST {
            return None;
        }
        let kept = {
            let mut kept = self.0.borrow_mut();
            let fits = kept.iter().rposition(|v| v.capacity() >= n);
            match fits {
                Some(i) => Some(kept.swap_remove(i)),
                None => {
                    kept.pop();
                    None
                }
            }
        };
        Some(kept.unwrap_or_else(|| Vec::with_capacity(n.next_power_of_two().min(Self::MOST))))
    }

    /// Keeps `v` when it is at most `X_KEPT_BYTES` long (`v` becomes a new empty `Vec`); a longer one
    /// stays as it is. Returns whether `v` was short.
    pub(crate) fn give(&self, v: &mut Vec<T>) -> bool {
        if v.capacity() > Self::MOST {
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
