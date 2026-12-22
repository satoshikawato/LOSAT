//! The buffer a worker keeps for its database blocks from one read to the next.
//!
//! No NCBI counterpart: these choose only the capacity of LOSAT buffers and when they are freed;
//! no value NCBI computes changes.
//!
//! A worker that reads its database blocks into one buffer (BLASTN and BLASTP, `x_filled_kept`)
//! keeps it below `X_MAPPED_FROM` bytes only: a longer read takes a new buffer, which is freed
//! after it (`x_keep`), so that the worker does not keep an outlier's room. Large freed blocks go
//! to the idle list of LOSAT's allocator (`utils::x_alloc`), which hands them to the next large
//! request of any thread, its pages already resident.

/// No NCBI counterpart: the bytes from which a worker does not keep its block buffer.
pub(crate) const X_MAPPED_FROM: usize = 1 << 20;

/// No NCBI counterpart: glibc's largest dynamic mmap threshold (DEFAULT_MMAP_THRESHOLD_MAX on
/// 64-bit), and one page more.
pub(crate) const X_MAPPED_BYTES: usize = (32 << 20) + 4096;

/// No NCBI counterpart: a buffer of `len` elements, each `fill` past the elements `kept` held:
/// `kept` itself (taken) grown to exactly `len`, unless `len` reaches `X_MAPPED_FROM` bytes and
/// `kept` does not hold it; then a new buffer, and `kept` stays.
pub(crate) fn x_filled_kept<T: Copy>(kept: &mut Vec<T>, len: usize, fill: T) -> Vec<T> {
    let size = std::mem::size_of::<T>().max(1);
    if len.saturating_mul(size) >= X_MAPPED_FROM && kept.capacity() < len {
        return vec![fill; len];
    }
    let mut v = std::mem::take(kept);
    if v.capacity() < len {
        v.reserve_exact(len - v.len());
    }
    v.resize(len, fill);
    v
}

/// No NCBI counterpart: gives back a buffer of `x_filled_kept`: into `kept` below
/// `X_MAPPED_FROM` bytes; a larger one is freed, so that a worker keeps only a buffer below
/// `X_MAPPED_FROM` bytes.
pub(crate) fn x_keep<T>(kept: &mut Vec<T>, v: Vec<T>) {
    if v.capacity().saturating_mul(std::mem::size_of::<T>().max(1)) < X_MAPPED_FROM {
        *kept = v;
    }
}

#[cfg(test)]
#[path = "x_mapped_tests.rs"]
mod tests;
