//! The storage of a lookup table's arrays (`XStore`): a vector of its own, or a block carved from
//! regions that the tables of one TBLASTX query batch share (`XRegions`) and that are returned
//! together when the last of those tables is dropped.
//!
//! No NCBI counterpart: these choose only where the arrays of LOSAT's lookup tables lie in memory
//! and when that memory is returned; no value NCBI computes changes, and a table reads the same
//! cells and hits from either storage.
//!
//! TBLASTX builds the tables of a query batch (one per context group, or per slice of a cut group,
//! `tblastx/x_tbx_qslice.rs`) one after the other, and the batch's seed release frees them all at
//! once (`tblastx/x_seed_release.rs`). A table's backbone and overflow array were blocks of the
//! building thread's heap. On Sakai x MG1655 `-subject` at 16 threads the main thread built 84
//! slice tables there, 556 MiB, as vectors of 456 KB and 6.6 MB that glibc placed in the heap since
//! the masking's six 14.66 MB buffers, mapped and freed just before, had raised its dynamic mmap
//! threshold to that size. A block that outlives the tables and lands above them, where no hole
//! below fits it (which depends on which masking jobs the main thread ran and on the order of the
//! frees), pins the top of the heap: the freed tables then stayed resident after the seed release,
//! and max RSS was 190-240 MiB higher in 5 of 8 rounds of the release candidate's measurement (the
//! mechanism of #1228, whose pinning blocks were the presence bytes).
//!
//! So the direct builders (`XPairLutQuery::x_build_group`, `x_build_tables_wide`) carve each
//! table's backbone and overflow array at its exact size from the batch's `XRegions`. On 64-bit
//! glibc a region takes at least `x_mapped::X_MAPPED_BYTES` (`x_unthresholded_capacity`): glibc
//! maps it, its allocation and its free leave the mmap threshold as it is, and only the pages
//! written are resident. A region is allocated zeroed (`calloc`, which writes nothing in a fresh
//! mapping, as `vec![0; n]` did) and no byte of it is carved twice, so a block is zero until it
//! is written (`XStore::x_zeroed`). Later blocks go on in the last region while it has room, so a
//! batch reserves the address space of its arrays plus one region's unused tail per region (84 slice
//! tables of 7 MB: 19 regions of 32 MiB), not 32 MiB per array. When a block does not fit and a
//! new region is taken, the pages of the last one past its blocks are returned and kept off
//! transparent huge pages (`x_mapped::x_return_unused`): where the kernel gives anonymous memory
//! huge pages by default (`[always]`), the write of a region's last block faults the whole 2 MiB
//! page that holds its end, about 1 MiB unused per region (MG1655 x AP027133 `-subject` at 8
//! threads: max RSS 633 MiB against 612 MiB with the heap's vectors), while the
//! blocks themselves keep their huge pages. So a batch holds at most one such page, in its last
//! region, as a heap holds one at its top. Every block holds its batch's
//! `Arc<XRegions>`, and the regions are freed when the last table of the batch is dropped, wherever
//! the thread timing put the blocks around them. With other allocators, which return large blocks
//! on their own, and in WebAssembly, which has no mapping, a region is the block asked for and at
//! most `X_BLOCK_ALIGN` bytes more (from the heap, as the vector it replaces was): the same code,
//! in effect one block per region (a later block shares one only when it fits in those bytes).
//! The presence bytes of a batch's tables (LOSAT_X_TBXSCANBYTE, `tblastx/x_scan_byte.rs`
//! `x_build_presence`) are blocks of the same regions.
//!
//! The chains of a BLASTP lookup build where LOSAT_X_BPDBKEEP is on (`tblastx/lookup/backbone.rs`
//! `XChainArena::x_allocate_unthresholded`) carve their slabs and long chains from an `XRegions`
//! of their own in the same way, freed with the build's chains, and so do the temporaries of a
//! TBLASTX group build (`x_pair_lut.rs` `x_build_group`), freed when the build ends: one owner of
//! such regions, and their unused tails go back as the tables' do.
//!
//! The full table of 4-letter words (BLASTX, BLASTP, TBLASTN and TBLASTX's reference frame loop,
//! `x_pair_lut_wide.rs` `x_build_full_wide`), one table a build and of no batch, takes no region:
//! with LOSAT_X_WIDEPOOL its backbone and overflow are vectors at `x_mapped::x_mapped_capacity`
//! (from `X_MAPPED_FROM` bytes above glibc's ceiling, so that glibc maps them and their free
//! leaves the mmap threshold as it is), and a dropped BLASTX or BLASTP table gives them, as the
//! vectors they are (`x_into_heap_vec`), to the next build (`x_pair_lut_wide.rs` `X_WIDE_BLOCKS`),
//! which writes its table into them (`x_in_spare`); a block of regions is never kept apart from
//! its regions. With `LOSAT_X_WIDEPOOL=0` each is a vector of its own size (`x_uninit` without
//! regions).

use std::alloc::Layout;
use std::mem::{ManuallyDrop, MaybeUninit};
use std::ptr::NonNull;
use std::sync::{Arc, Mutex};

/// No NCBI counterpart: the alignment of a block carved from an `XRegions` (a cache line; the
/// heap's blocks were 16-byte aligned).
pub(crate) const X_BLOCK_ALIGN: usize = 64;

/// No NCBI counterpart: the alignment of a region's allocation (the heap's own).
const X_REGION_ALIGN: usize = 16;

/// No NCBI counterpart: the regions from which the tables of one TBLASTX query batch carve their
/// arrays, or the chains of one BLASTP lookup build their slabs (module doc). Shared through an
/// `Arc` by every block carved from it.
pub(crate) struct XRegions {
    inner: Mutex<XRegionsInner>,
}

/// No NCBI counterpart: the regions of an `XRegions` and the bytes used of the last one.
struct XRegionsInner {
    regions: Vec<XRegion>,
    used: usize,
}

/// No NCBI counterpart: one allocation of `bytes` bytes (alignment `X_REGION_ALIGN`).
struct XRegion {
    start: NonNull<u8>,
    bytes: usize,
}

// SAFETY: the regions are allocations owned by this value alone; the pointers are not shared
// except as the disjoint blocks handed out by `x_carve`, each owned by one `XStore`.
unsafe impl Send for XRegionsInner {}

impl Drop for XRegionsInner {
    fn drop(&mut self) {
        for region in self.regions.drain(..) {
            let layout = Layout::from_size_align(region.bytes, X_REGION_ALIGN)
                .expect("the layout of an allocated region");
            // SAFETY: `start` was returned by `std::alloc::alloc_zeroed(layout)` for this layout in
            // `x_room`, and is freed once, here; no block of it outlives the regions (each holds
            // the `Arc` that owns them).
            unsafe { std::alloc::dealloc(region.start.as_ptr(), layout) };
        }
    }
}

impl XRegions {
    /// No NCBI counterpart: an empty set of regions (nothing is allocated before the first block).
    pub(crate) fn new() -> Arc<Self> {
        Arc::new(Self {
            inner: Mutex::new(XRegionsInner {
                regions: Vec::new(),
                used: 0,
            }),
        })
    }

    /// No NCBI counterpart: `len` elements of `T` (`len > 0`, `T` not zero-sized) carved from the
    /// last region, or from a new one when the last has no room for them.
    fn x_carve<T>(self: &Arc<Self>, len: usize) -> XStore<MaybeUninit<T>> {
        let bytes = len
            .checked_mul(std::mem::size_of::<T>())
            .expect("a lookup table array's size in bytes fits usize");
        let align = std::mem::align_of::<T>().max(X_BLOCK_ALIGN);
        let start = self
            .inner
            .lock()
            .unwrap_or_else(std::sync::PoisonError::into_inner)
            .x_room(bytes, align);
        XStore {
            ptr: start.cast(),
            len,
            owner: XStoreOwner::Regions {
                regions: Arc::clone(self),
            },
        }
    }

    /// No NCBI counterpart: the regions' allocated bytes (the unit tests).
    #[cfg(test)]
    pub(crate) fn x_region_bytes(&self) -> Vec<usize> {
        let inner = self
            .inner
            .lock()
            .unwrap_or_else(std::sync::PoisonError::into_inner);
        inner.regions.iter().map(|region| region.bytes).collect()
    }
}

impl XRegionsInner {
    /// No NCBI counterpart: the start of `bytes` bytes aligned to `align`, in the last region
    /// after its used bytes, or in a new zeroed region of `x_unthresholded_capacity` bytes.
    fn x_room(&mut self, bytes: usize, align: usize) -> NonNull<u8> {
        if let Some(last) = self.regions.last() {
            let at = (last.start.as_ptr().addr() + self.used).next_multiple_of(align)
                - last.start.as_ptr().addr();
            if at.checked_add(bytes).is_some_and(|end| end <= last.bytes) {
                self.used = at + bytes;
                // SAFETY: `at + bytes <= last.bytes`, so the block lies inside the region.
                return unsafe { last.start.add(at) };
            }
            // The last region takes no block more: its pages past its blocks go back (module doc).
            if crate::utils::x_mapped::x_is_mapped(last.bytes) {
                crate::utils::x_mapped::x_return_unused(
                    last.start.as_ptr().wrapping_add(self.used),
                    last.bytes - self.used,
                );
            }
        }
        let need = bytes
            .checked_add(align)
            .expect("a lookup table array's size in bytes fits usize");
        let region_bytes = crate::utils::x_mapped::x_unthresholded_capacity(need, 1);
        let layout = Layout::from_size_align(region_bytes, X_REGION_ALIGN)
            .expect("a lookup table region's layout");
        // SAFETY: `layout` has a nonzero size (`need > 0`).
        let start = NonNull::new(unsafe { std::alloc::alloc_zeroed(layout) })
            .unwrap_or_else(|| std::alloc::handle_alloc_error(layout));
        let at = start.as_ptr().addr().next_multiple_of(align) - start.as_ptr().addr();
        debug_assert!(at + bytes <= region_bytes);
        self.regions.push(XRegion {
            start,
            bytes: region_bytes,
        });
        self.used = at + bytes;
        // SAFETY: `at < align` and `region_bytes >= bytes + align`, so the block lies inside the
        // region.
        unsafe { start.add(at) }
    }
}

/// No NCBI counterpart: an element type of which all-zero bytes are a valid value, its zero (or,
/// for the lookup tables' cells, their `Default`), so that `XStore::x_zeroed` and
/// `x_try_zeroed` (`x_clut_direct.rs`) give zero elements. The one trait of that contract.
///
/// # Safety
/// Every bit pattern of `size_of::<Self>()` zero bytes is a valid `Self`.
pub(crate) unsafe trait XZeroed: Copy {}

// SAFETY: zero bytes are the integer 0.
unsafe impl XZeroed for u16 {}
// SAFETY: as above.
unsafe impl XZeroed for u32 {}
// SAFETY: as above.
unsafe impl XZeroed for i32 {}
// SAFETY: as above.
unsafe impl XZeroed for usize {}

/// No NCBI counterpart: who frees the elements of an `XStore`.
enum XStoreOwner {
    /// A vector's buffer of this capacity (`Vec::from_raw_parts` gives it back).
    Heap(usize),
    /// A block of these regions, freed with them (held for that, and for `x_regions`).
    Regions { regions: Arc<XRegions> },
}

/// No NCBI counterpart: an array of a lookup table (module doc), read and written as a slice: a
/// vector of its own (`From<Vec<T>>`) or a block of a batch's `XRegions`.
pub struct XStore<T> {
    ptr: NonNull<T>,
    len: usize,
    owner: XStoreOwner,
}

// SAFETY: an `XStore` owns its elements as a `Vec` or a `Box<[T]>` does (no other value reaches
// its block), so it may move to or be shared with another thread when `T` may.
unsafe impl<T: Send> Send for XStore<T> {}
// SAFETY: as for `Send`: `&XStore` hands out only `&[T]`.
unsafe impl<T: Sync> Sync for XStore<T> {}

impl<T> From<Vec<T>> for XStore<T> {
    fn from(vec: Vec<T>) -> Self {
        let mut vec = ManuallyDrop::new(vec);
        Self {
            ptr: NonNull::new(vec.as_mut_ptr()).expect("a vector's pointer is not null"),
            len: vec.len(),
            owner: XStoreOwner::Heap(vec.capacity()),
        }
    }
}

impl<T> Default for XStore<T> {
    fn default() -> Self {
        Self::from(Vec::new())
    }
}

impl<T> Drop for XStore<T> {
    fn drop(&mut self) {
        if let XStoreOwner::Heap(capacity) = self.owner {
            // SAFETY: `ptr`, `len` and `capacity` are those of the vector `From<Vec<T>>` took
            // apart (or of one whose element type has `T`'s size and alignment,
            // `x_assume_init`; or a buffer and its capacity with `len` at most that capacity,
            // `x_in_spare`, whose `len` elements are written before they are `T`s), and the
            // vector is rebuilt once, here.
            drop(unsafe { Vec::from_raw_parts(self.ptr.as_ptr(), self.len, capacity) });
        }
        // A block of regions: its elements are `Copy` (`x_uninit`), and the `Arc` frees the
        // regions with the last block.
    }
}

impl<T> std::ops::Deref for XStore<T> {
    type Target = [T];

    #[inline]
    fn deref(&self) -> &[T] {
        // SAFETY: `ptr` holds `len` initialised elements that this value owns.
        unsafe { std::slice::from_raw_parts(self.ptr.as_ptr(), self.len) }
    }
}

impl<T> std::ops::DerefMut for XStore<T> {
    #[inline]
    fn deref_mut(&mut self) -> &mut [T] {
        // SAFETY: as in `deref`, and `&mut self` makes the access exclusive.
        unsafe { std::slice::from_raw_parts_mut(self.ptr.as_ptr(), self.len) }
    }
}

impl<'a, T> IntoIterator for &'a XStore<T> {
    type Item = &'a T;
    type IntoIter = std::slice::Iter<'a, T>;

    fn into_iter(self) -> Self::IntoIter {
        self.iter()
    }
}

impl<'a, T> IntoIterator for &'a mut XStore<T> {
    type Item = &'a mut T;
    type IntoIter = std::slice::IterMut<'a, T>;

    fn into_iter(self) -> Self::IntoIter {
        self.iter_mut()
    }
}

impl<T: Clone> Clone for XStore<T> {
    fn clone(&self) -> Self {
        Self::from(self.to_vec())
    }
}

impl<T: std::fmt::Debug> std::fmt::Debug for XStore<T> {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        (**self).fmt(f)
    }
}

impl<T: PartialEq> PartialEq for XStore<T> {
    fn eq(&self, other: &Self) -> bool {
        **self == **other
    }
}

impl<T> XStore<T> {
    /// No NCBI counterpart: the elements the storage can hold without a new allocation (a
    /// vector's capacity; a block's length).
    pub fn capacity(&self) -> usize {
        match self.owner {
            XStoreOwner::Heap(capacity) => capacity,
            XStoreOwner::Regions { .. } => self.len,
        }
    }

    /// No NCBI counterpart: the elements as a vector: the vector itself, or a copy of a block of
    /// regions.
    pub fn into_vec(self) -> Vec<T>
    where
        T: Clone,
    {
        self.x_into_heap_vec()
            .unwrap_or_else(|block| block.to_vec())
    }

    /// No NCBI counterpart: the vector that this storage is (`From<Vec<T>>`, `x_in_spare`), its
    /// buffer and capacity, without a copy; a block of regions is given back as it is, since it is
    /// freed with its regions and never apart from them (a full table's blocks kept for the next
    /// build are vectors only, `x_pair_lut_wide.rs` `XWideBlocks::x_give_back`).
    pub(crate) fn x_into_heap_vec(self) -> Result<Vec<T>, Self> {
        match self.owner {
            XStoreOwner::Heap(capacity) => {
                let me = ManuallyDrop::new(self);
                // SAFETY: as in `Drop`; `me` is never dropped, so the vector is rebuilt once.
                Ok(unsafe { Vec::from_raw_parts(me.ptr.as_ptr(), me.len, capacity) })
            }
            XStoreOwner::Regions { .. } => Err(self),
        }
    }

    /// No NCBI counterpart: the regions this block is carved from, none for a vector (an empty block
    /// is one), for a caller that carves more of the same table from them (TBLASTX's presence
    /// bytes, `tblastx/x_scan_byte.rs` `x_build_presence`).
    pub(crate) fn x_regions(&self) -> Option<&Arc<XRegions>> {
        match &self.owner {
            XStoreOwner::Heap(_) => None,
            XStoreOwner::Regions { regions } => Some(regions),
        }
    }

    /// No NCBI counterpart: `len` zero elements carved from `regions`, not written: the regions
    /// are allocated zeroed and no byte of them is carved twice (module doc), so only the pages
    /// that are written later are touched, as with `vec![0; len]`.
    pub(crate) fn x_zeroed(regions: &Arc<XRegions>, len: usize) -> Self
    where
        T: XZeroed,
    {
        let block = XStore::<MaybeUninit<T>>::x_uninit(Some(regions), len);
        // SAFETY: the block is carved from a zeroed region and was never handed out before (or is
        // empty), and all-zero bytes are a valid `T` (`XZeroed`).
        unsafe { block.x_assume_init() }
    }

    /// No NCBI counterpart: `len` elements, each `value`, carved from `regions` (the unit tests).
    #[cfg(test)]
    pub(crate) fn x_filled(regions: &Arc<XRegions>, len: usize, value: T) -> Self
    where
        T: Copy,
    {
        let mut block = XStore::<MaybeUninit<T>>::x_uninit(Some(regions), len);
        for element in block.iter_mut() {
            element.write(value);
        }
        // SAFETY: every element was written above.
        unsafe { block.x_assume_init() }
    }
}

impl<T> XStore<MaybeUninit<T>> {
    /// No NCBI counterpart: `len` elements to be written, carved from `regions`, or a vector's
    /// buffer without them (as `Vec::with_capacity(len).spare_capacity_mut()`). Only `Copy`
    /// elements are carved: a block of regions never drops its elements.
    pub(crate) fn x_uninit(regions: Option<&Arc<XRegions>>, len: usize) -> Self
    where
        T: Copy,
    {
        match regions {
            Some(regions) if len > 0 && std::mem::size_of::<T>() > 0 => regions.x_carve::<T>(len),
            _ => Self::from(Vec::from(Box::<[T]>::new_uninit_slice(len))),
        }
    }

    /// No NCBI counterpart: `len` elements to be written in the buffer of `vec`, which the storage
    /// then owns with its capacity (as `vec.clear()` and `vec.spare_capacity_mut()[..len]`): a
    /// full table's block kept for the next build, or one made at the capacity glibc maps
    /// (`x_pair_lut_wide.rs` `XWideBlocks`). `x_into_heap_vec` gives the buffer back.
    ///
    /// # Panics
    /// When `len` passes the capacity of `vec`.
    pub(crate) fn x_in_spare(vec: Vec<T>, len: usize) -> Self
    where
        T: Copy,
    {
        // Checked before the buffer is taken apart, so that a panic here drops `vec`.
        assert!(
            len <= vec.capacity(),
            "a block of {len} elements in a buffer of {}",
            vec.capacity()
        );
        let mut vec = ManuallyDrop::new(vec);
        Self {
            ptr: NonNull::new(vec.as_mut_ptr().cast::<MaybeUninit<T>>())
                .expect("a vector's pointer is not null"),
            len,
            // `MaybeUninit<T>` has `T`'s size and alignment, so the buffer is freed with the
            // layout it was allocated with (`Drop`, `x_assume_init`).
            owner: XStoreOwner::Heap(vec.capacity()),
        }
    }

    /// No NCBI counterpart: the written elements (as `Vec::set_len` after writing the spare
    /// capacity).
    ///
    /// # Safety
    /// Every element has been written.
    pub(crate) unsafe fn x_assume_init(self) -> XStore<T> {
        let me = ManuallyDrop::new(self);
        XStore {
            ptr: me.ptr.cast(),
            len: me.len,
            // SAFETY: `me` is never dropped, so the owner is moved out once.
            owner: unsafe { std::ptr::read(&me.owner) },
        }
    }
}

#[cfg(test)]
#[path = "x_regions_tests.rs"]
mod tests;
