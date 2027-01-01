//! One buffer for all the arrays of plain numbers that a piece of work needs, cut into them.
//!
//! No NCBI counterpart: it chooses only where LOSAT's arrays lie and when their memory is freed; no
//! value NCBI computes changes.

use super::x_kept::XKept;
use super::x_mapped::{x_pool_idle_bytes, XPool};
use std::mem::MaybeUninit;

/// No NCBI counterpart: the mapped blocks that are done, for the next block of any thread
/// (`x_free_idle_blocks` frees them).
static X_BLOCKS: XPool<u128> = XPool::new(x_pool_idle_bytes);

thread_local! {
    /// No NCBI counterpart: the thread's short blocks that are done, for its next ones.
    static X_SHORT_BLOCKS: XKept<u128> = const { XKept::new() };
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
/// `x_kept::X_KEPT_BYTES` is one that its thread keeps, so that no small group allocates its block.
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
pub(crate) struct XRoom<'a>(&'a mut [MaybeUninit<u128>]);

impl<'a> XRoom<'a> {
    /// The next `n` elements of the room, not written yet (a panic when the room is too small).
    #[inline]
    fn cut<T: Copy>(&mut self, n: usize) -> &'a mut [MaybeUninit<T>] {
        const { assert!(std::mem::align_of::<T>() <= std::mem::align_of::<u128>()) };
        let (words, rest) = std::mem::take(&mut self.0).split_at_mut(x_words::<T>(n));
        self.0 = rest;
        let base = words.as_mut_ptr().cast::<MaybeUninit<T>>();
        // SAFETY: `words` is at least `n * size_of::<T>()` bytes (`x_words`; a size that overflows is
        // more words than the room has, so `split_at_mut` panicked), aligned for `u128` and so for
        // `T`, borrowed for `'a` by this array alone (`split_at_mut`); a `MaybeUninit` element needs
        // no initialized bytes.
        unsafe { std::slice::from_raw_parts_mut(base, n) }
    }

    /// The next `n` elements of the room, set to `value(0)`, `value(1)`, ... (a panic when the room
    /// is too small).
    #[inline]
    pub(crate) fn array<T: Copy>(
        &mut self,
        n: usize,
        mut value: impl FnMut(usize) -> T,
    ) -> &'a mut [T] {
        let array = self.cut(n);
        for (i, element) in array.iter_mut().enumerate() {
            element.write(value(i));
        }
        // SAFETY: the loop above wrote every element, and `MaybeUninit<T>` has `T`'s layout.
        unsafe { &mut *(std::ptr::from_mut(array) as *mut [T]) }
    }

    /// An empty list with the next `n` elements of the room as its own (a panic when the room is too
    /// small). Its memory is touched only as far as it is filled.
    #[inline]
    pub(crate) fn list<T: Copy>(&mut self, n: usize) -> XList<'a, T> {
        XList {
            room: self.cut(n),
            len: 0,
        }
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

/// No NCBI counterpart: a list in an `XBlock` (`XRoom::list`). It never grows: its maker knows a bound
/// of its length, and `push` panics beyond it.
pub(crate) struct XList<'a, T> {
    room: &'a mut [MaybeUninit<T>],
    len: usize,
}

impl<T: Copy> XList<'_, T> {
    #[inline]
    pub(crate) fn push(&mut self, value: T) {
        self.room[self.len].write(value);
        self.len += 1;
    }

    #[inline]
    pub(crate) fn clear(&mut self) {
        self.len = 0;
    }
}

impl<T: Copy> std::ops::Deref for XList<'_, T> {
    type Target = [T];

    #[inline]
    fn deref(&self) -> &[T] {
        // SAFETY: `push` wrote the first `len` elements of `room` (its index was in bounds), nothing
        // else changes `len` but `clear`, and `MaybeUninit<T>` has `T`'s layout.
        unsafe { std::slice::from_raw_parts(self.room.as_ptr().cast::<T>(), self.len) }
    }
}

#[cfg(test)]
#[path = "x_block_tests.rs"]
mod tests;
