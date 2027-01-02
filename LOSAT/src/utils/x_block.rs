//! One buffer for all the arrays of plain numbers that a piece of work needs, cut into them.
//!
//! No NCBI counterpart: it chooses only where LOSAT's arrays lie and when their memory is freed; no
//! value NCBI computes changes.

use super::x_kept::XKept;
use super::x_mapped::{x_pool_idle_bytes, XPool};

/// No NCBI counterpart: the mapped blocks that are done, for the next block of any thread
/// (`x_free_idle_blocks` frees them).
static X_BLOCKS: XPool<u128> = XPool::new(x_pool_idle_bytes);

/// No NCBI counterpart: the size of a block that a thread keeps, in bytes (a group of about 600
/// HSPs). With glibc at one thread, blocks of 32 to 128 KiB that are freed at the top of the heap
/// go back to the system, and the next ones are faulted in again.
const X_SHORT_BLOCK_BYTES: usize = 128 << 10;

thread_local! {
    /// No NCBI counterpart: the thread's short blocks that are done, for its next ones.
    static X_SHORT_BLOCKS: XKept<u128> = const { XKept::new(X_SHORT_BLOCK_BYTES) };
}

/// No NCBI counterpart: gives the idle blocks back to the system, when the work whose pieces take
/// blocks one after another is done.
pub(crate) fn x_free_idle_blocks() {
    X_BLOCKS.x_clear_idle();
}

/// No NCBI counterpart: one buffer for all the arrays of plain numbers that a piece of work needs
/// (TBLASTX's linking of one group of HSPs), so that they are allocated and freed as one block. With
/// 64-bit glibc a block of `x_mapped::X_MAPPED_FROM` bytes or more is mapped, and its free raises no
/// threshold (`x_mapped`'s module documentation); a block that is done is lent to the next piece of
/// work, on whichever thread, so that its pages are not faulted again for each, until
/// `x_free_idle_blocks`. A smaller one comes from the heap: a mapping for each of many
/// small groups costs time in the kernel, where the threads wait for each other. A block of up to
/// `X_SHORT_BLOCK_BYTES` is one that its thread keeps, so that no small group allocates its block.
/// Second field: the words asked for (the capacity of a mapped or kept block is larger).
pub(crate) struct XBlock(Vec<u128>, usize);

impl XBlock {
    /// A block with room for arrays of `words` words in all (`x_words`).
    pub(crate) fn new(words: usize) -> Self {
        let short = X_SHORT_BLOCKS.with(|kept| kept.take(words));
        Self(short.unwrap_or_else(|| X_BLOCKS.x_with_room(words)), words)
    }

    /// The block's room, to be cut into arrays.
    pub(crate) fn room(&mut self) -> XRoom<'_> {
        XRoom(&mut self.0.spare_capacity_mut()[..self.1])
    }
}

impl Drop for XBlock {
    fn drop(&mut self) {
        if !X_SHORT_BLOCKS.with(|kept| kept.give(&mut self.0)) {
            X_BLOCKS.x_give_touched(&mut self.0, self.1);
        }
    }
}

/// No NCBI counterpart: the words of an `XBlock` that an array of `n` elements takes; more words than
/// any block has when the array's size overflows, so that no room holds such an array.
pub(crate) const fn x_words<T>(n: usize) -> usize {
    n.saturating_mul(std::mem::size_of::<T>())
        .div_ceil(std::mem::size_of::<u128>())
}

/// No NCBI counterpart: the part of an `XBlock` that no array holds yet.
pub(crate) struct XRoom<'a>(&'a mut [std::mem::MaybeUninit<u128>]);

impl<'a> XRoom<'a> {
    /// The next `n` elements of the room, set to `value(0)`, `value(1)`, ... (a panic when the room
    /// is too small).
    #[inline]
    pub(crate) fn array<T: Copy>(
        &mut self,
        n: usize,
        mut value: impl FnMut(usize) -> T,
    ) -> &'a mut [T] {
        const { assert!(std::mem::align_of::<T>() <= std::mem::align_of::<u128>()) };
        let (words, rest) = std::mem::take(&mut self.0).split_at_mut(x_words::<T>(n));
        self.0 = rest;
        let base = words.as_mut_ptr().cast::<std::mem::MaybeUninit<T>>();
        // SAFETY: `words` is at least `n * size_of::<T>()` bytes (`x_words`; a size that overflows is
        // more words than the room has, so `split_at_mut` panicked), aligned for `u128` and so for
        // `T`, borrowed for `'a` by this array alone (`split_at_mut`); a `MaybeUninit` element needs
        // no initialized bytes.
        let array = unsafe { std::slice::from_raw_parts_mut(base, n) };
        for (i, element) in array.iter_mut().enumerate() {
            element.write(value(i));
        }
        // SAFETY: the loop above wrote every element, and `MaybeUninit<T>` has `T`'s layout.
        unsafe { &mut *(std::ptr::from_mut(array) as *mut [T]) }
    }

    /// The words that no array holds yet.
    pub(crate) fn words_left(&self) -> usize {
        self.0.len()
    }

    /// The same room for arrays that are done before the next array is cut from it.
    pub(crate) fn scratch(&mut self) -> XRoom<'_> {
        XRoom(&mut *self.0)
    }
}

#[cfg(test)]
#[path = "x_block_tests.rs"]
mod tests;
