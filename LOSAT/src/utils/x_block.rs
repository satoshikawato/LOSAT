//! One buffer for all the arrays of plain numbers that a piece of work needs, cut into them.
//!
//! No NCBI counterpart: it chooses only where LOSAT's arrays lie and when their memory is freed; no
//! value NCBI computes changes.

use super::x_mapped::x_unthresholded_capacity;

/// No NCBI counterpart: the size in bytes from which a block is mapped: glibc's mmap threshold
/// before any free raises it (DEFAULT_MMAP_THRESHOLD_MIN). A smaller block comes from the heap, as
/// glibc itself would place it.
const X_BLOCK_MAPPED_FROM: usize = 128 << 10;

/// No NCBI counterpart: one buffer for all the arrays of plain numbers that a piece of work needs
/// (TBLASTX's linking of one group of HSPs), so that they are allocated and freed as one block: from
/// `X_BLOCK_MAPPED_FROM` bytes on it is mapped and goes back to the system when the work is done,
/// whichever thread did it, and its free raises no threshold (`x_mapped`'s module documentation).
pub(crate) struct XBlock(Vec<u128>);

impl XBlock {
    /// A block with room for arrays of `words` words in all (`x_words`).
    pub(crate) fn new(words: usize) -> Self {
        let size = std::mem::size_of::<u128>();
        Self(Vec::with_capacity(
            if words.saturating_mul(size) >= X_BLOCK_MAPPED_FROM {
                x_unthresholded_capacity(words, size)
            } else {
                words
            },
        ))
    }

    /// The block's room, to be cut into arrays.
    pub(crate) fn room(&mut self) -> XRoom<'_> {
        XRoom(self.0.spare_capacity_mut())
    }
}

/// No NCBI counterpart: the words of an `XBlock` that an array of `n` elements takes.
pub(crate) const fn x_words<T>(n: usize) -> usize {
    (n * std::mem::size_of::<T>()).div_ceil(std::mem::size_of::<u128>())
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
        // SAFETY: `words` is at least `n * size_of::<T>()` bytes (`x_words`), aligned for `u128` and
        // so for `T`, borrowed for `'a` by this array alone (`split_at_mut`); a `MaybeUninit` element
        // needs no initialized bytes.
        let array = unsafe { std::slice::from_raw_parts_mut(base, n) };
        for (i, element) in array.iter_mut().enumerate() {
            element.write(value(i));
        }
        // SAFETY: the loop above wrote every element, and `MaybeUninit<T>` has `T`'s layout.
        unsafe { &mut *(std::ptr::from_mut(array) as *mut [T]) }
    }

    /// The same room for arrays that are done before the next array is cut from it.
    pub(crate) fn scratch(&mut self) -> XRoom<'_> {
        XRoom(&mut *self.0)
    }
}

#[cfg(test)]
mod tests {
    use super::{x_words, XBlock, X_BLOCK_MAPPED_FROM};
    use crate::utils::x_mapped::{X_MAPPED_ALLOCATOR, X_MAPPED_BYTES};

    #[test]
    fn arrays_lie_apart_and_hold_their_values() {
        let n = 5;
        let words = x_words::<u8>(n) + x_words::<f64>(n) + x_words::<[u128; 2]>(n);
        assert_eq!(words, 1 + 3 + 10);
        let mut block = XBlock::new(words);
        let mut room = block.room();
        let a = room.array(n, |i| i as u8);
        let b = room.array(n, |i| i as f64 / 2.0);
        let c = room.array(n, |i| [i as u128, u128::MAX]);
        let none = room.array(0, |_| 0u32);
        a[4] = 9;
        b[0] = -1.0;
        c[4][0] = 7;
        assert_eq!(a, [0, 1, 2, 3, 9]);
        assert_eq!(b, [-1.0, 0.5, 1.0, 1.5, 2.0]);
        assert_eq!(c[0], [0, u128::MAX]);
        assert_eq!(c[4], [7, u128::MAX]);
        assert!(none.is_empty());
    }

    #[test]
    fn scratch_is_cut_again() {
        let mut block = XBlock::new(x_words::<u32>(4) + x_words::<u32>(8));
        let mut room = block.room();
        let kept = room.array(4, |i| i as u32);
        let first = room.scratch().array(8, |_| u32::MAX).as_ptr();
        let second = room.array(8, |i| 10 + i as u32);
        assert_eq!(first, second.as_ptr());
        assert_eq!(kept, [0, 1, 2, 3]);
        assert_eq!(second, [10, 11, 12, 13, 14, 15, 16, 17]);
    }

    #[test]
    #[should_panic]
    fn a_room_too_small_panics() {
        // Above the mapped size the capacity would be larger than asked.
        XBlock::new(2).room().array(9, |_| 0u32);
    }

    #[test]
    fn a_block_is_mapped_from_the_threshold_on() {
        let from = X_BLOCK_MAPPED_FROM / std::mem::size_of::<u128>();
        let bytes = |words| XBlock::new(words).0.capacity() * std::mem::size_of::<u128>();
        assert!(bytes(from - 1) < X_MAPPED_BYTES);
        assert!(bytes(from) >= X_BLOCK_MAPPED_FROM);
        assert_eq!(bytes(from) >= X_MAPPED_BYTES, X_MAPPED_ALLOCATOR);
    }
}
