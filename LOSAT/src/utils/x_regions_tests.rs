use super::*;
use crate::algorithm::tblastx::lookup::AA_HITS_PER_CELL;
use crate::utils::x_mapped::{X_MAPPED_ALLOCATOR, X_MAPPED_BYTES};

// Blocks of one batch are aligned, disjoint, keep what was written into them while later blocks
// are carved and after the batch's own handle is gone, and share regions on 64-bit glibc.
#[test]
fn carved_blocks_are_aligned_disjoint_and_kept() {
    let regions = XRegions::new();
    let mut blocks: Vec<XStore<i32>> = Vec::new();
    for (k, len) in [1usize, 7, 4096, 100_000, 3, 1 << 20]
        .into_iter()
        .enumerate()
    {
        let block = XStore::x_filled(&regions, len, k as i32 + 1);
        assert_eq!(block.len(), len);
        assert_eq!(block.as_ptr().addr() % X_BLOCK_ALIGN, 0);
        assert_eq!(block.capacity(), len);
        blocks.push(block);
    }
    let mut spans: Vec<(usize, usize)> = blocks
        .iter()
        .map(|b| (b.as_ptr().addr(), b.as_ptr().addr() + b.len() * 4))
        .collect();
    spans.sort_unstable();
    assert!(spans.windows(2).all(|w| w[0].1 <= w[1].0), "{spans:?}");
    let region_bytes = regions.x_region_bytes();
    if X_MAPPED_ALLOCATOR {
        // 4.5 MB of blocks in the first 32 MiB region.
        assert_eq!(region_bytes, vec![X_MAPPED_BYTES]);
    } else {
        // A region is the block and at most `X_BLOCK_ALIGN` bytes more, which a small later block
        // may take.
        assert!(!region_bytes.is_empty() && region_bytes.len() <= blocks.len());
    }
    drop(regions);
    blocks[2][4095] = -9;
    for (k, block) in blocks.iter().enumerate() {
        let tail = if k == 2 { -9 } else { k as i32 + 1 };
        assert!(block[..block.len() - 1].iter().all(|&v| v == k as i32 + 1));
        assert_eq!(block[block.len() - 1], tail);
    }
}

// A block larger than a region takes a region of its own size (and at most `X_BLOCK_ALIGN` bytes
// more); the next block, larger than that, goes into a new region.
#[test]
fn large_block_takes_its_own_region() {
    let regions = XRegions::new();
    let big = X_MAPPED_BYTES / 4 + 1000;
    let a = XStore::x_filled(&regions, big, 5i32);
    let b = XStore::x_filled(&regions, 1000, 6i32);
    let bytes = regions.x_region_bytes();
    if X_MAPPED_ALLOCATOR {
        assert_eq!(bytes.len(), 2);
        assert!(
            bytes[0] >= big * 4 && bytes[1] == X_MAPPED_BYTES,
            "{bytes:?}"
        );
    }
    assert!(a.iter().all(|&v| v == 5) && b.iter().all(|&v| v == 6));
}

// On 64-bit glibc a region that takes no block more returns its pages past its blocks and keeps
// them off transparent huge pages (`x_return_unused`): from the first page after its last block
// to the end of the 2 MiB page that holds that block's end, no page is resident and the mapping
// carries the `nh` flag; the pages of its blocks keep huge pages. The block is given huge pages
// first (as the kernel's default `[always]` gives them, where the kernel has one free), so that
// the write of its end faults the 2 MiB page whole.
#[test]
#[cfg(all(target_os = "linux", target_env = "gnu"))]
fn a_region_left_returns_its_tail() {
    use crate::utils::x_mapped::{x_page_resident, x_vm_flags_at};
    if !X_MAPPED_ALLOCATOR || !std::path::Path::new("/sys/kernel/mm/transparent_hugepage").exists()
    {
        return;
    }
    let page = rustix::param::page_size();
    let regions = XRegions::new();
    let mut a = XStore::<MaybeUninit<u8>>::x_uninit(Some(&regions), X_MAPPED_BYTES / 2 + 1000);
    let end = a.as_ptr().addr() + a.len();
    let tail = end.next_multiple_of(page);
    let from = a.as_ptr().addr().next_multiple_of(page);
    // SAFETY: the range lies inside the region (16 MiB of it follow the block); the advice only
    // lets the system back its pages with huge pages, and changes no value.
    let _ = unsafe {
        rustix::mm::madvise(
            a.as_mut_ptr().with_addr(from).cast(),
            end.next_multiple_of(2 << 20) - from,
            rustix::mm::Advice::LinuxHugepage,
        )
    };
    for element in a.iter_mut() {
        element.write(1);
    }
    // SAFETY: every element was written above.
    let a = unsafe { a.x_assume_init() };
    assert_eq!(regions.x_region_bytes().len(), 1);
    assert!(
        !x_vm_flags_at(tail).iter().any(|flag| flag == "nh"),
        "the last region keeps its tail"
    );
    let b = XStore::x_filled(&regions, X_MAPPED_BYTES / 2, 2u8);
    assert_eq!(regions.x_region_bytes().len(), 2);
    assert!(x_vm_flags_at(tail).iter().any(|flag| flag == "nh"));
    let huge_end = end.next_multiple_of(2 << 20);
    for at in (tail..huge_end).step_by(page) {
        assert!(!x_page_resident(at), "{at:#x}");
    }
    assert!(x_page_resident(end - 1));
    assert!(
        !x_vm_flags_at(a.as_ptr().addr() + page)
            .iter()
            .any(|flag| flag == "nh"),
        "a block keeps huge pages"
    );
    assert!(a.iter().all(|&v| v == 1) && b.iter().all(|&v| v == 2));
}

// Empty blocks allocate nothing; vectors round-trip without a copy; a block of regions converts
// to a vector by a copy; clones and equality read the elements.
#[test]
fn heap_storage_and_conversions() {
    let regions = XRegions::new();
    let empty = XStore::x_filled(&regions, 0, 1u32);
    assert!(empty.is_empty() && regions.x_region_bytes().is_empty());

    let vec: Vec<u32> = (0..1000).collect();
    let ptr = vec.as_ptr();
    let store = XStore::from(vec);
    assert_eq!(store.as_ptr(), ptr);
    assert!(store.capacity() >= 1000);
    let back = store.into_vec();
    assert_eq!(back.as_ptr(), ptr);

    let mut carved = XStore::x_filled(&regions, 1000, 0u32);
    for (k, v) in carved.iter_mut().enumerate() {
        *v = k as u32;
    }
    assert_eq!(carved, XStore::from(back.clone()));
    let copied = carved.clone().into_vec();
    assert_eq!(copied, back);
    assert_ne!(copied.as_ptr(), carved.as_ptr());
    assert_eq!(XStore::<u32>::default().len(), 0);
}

// An uninitialised block, from regions or from the heap, holds what was written into it.
#[test]
fn uninit_blocks_from_regions_and_heap() {
    let regions = XRegions::new();
    for from in [Some(&regions), None] {
        let mut block = XStore::<MaybeUninit<u64>>::x_uninit(from, 513);
        for (k, v) in block.iter_mut().enumerate() {
            v.write(k as u64 * 3);
        }
        // SAFETY: every element was written above.
        let block = unsafe { block.x_assume_init() };
        assert!(block.iter().enumerate().all(|(k, &v)| v == k as u64 * 3));
    }
}

// `x_into_heap_vec` gives a heap vector back as it is (its buffer, length and capacity, without a
// copy) and a block of regions back as the block it is (its pointer and elements): a block of
// regions never becomes a vector apart from its regions.
#[test]
fn heap_vectors_come_back_whole_and_blocks_of_regions_stay() {
    let mut vec: Vec<u32> = Vec::with_capacity(4096);
    vec.extend(0..1000);
    let (ptr, cap) = (vec.as_ptr(), vec.capacity());
    let back = XStore::from(vec).x_into_heap_vec().expect("a heap vector");
    assert_eq!(
        (back.as_ptr(), back.len(), back.capacity()),
        (ptr, 1000, cap)
    );
    assert!(back.iter().enumerate().all(|(k, &v)| v == k as u32));

    let regions = XRegions::new();
    let mut carved = XStore::x_filled(&regions, 1000, 7u32);
    carved[999] = 9;
    let ptr = carved.as_ptr();
    let block = carved.x_into_heap_vec().expect_err("a block of regions");
    assert_eq!((block.as_ptr(), block.len()), (ptr, 1000));
    assert_eq!((block[0], block[998], block[999]), (7, 7, 9));
}

// `x_in_spare` lays a block into a vector's buffer whatever the vector held: the block has the
// length asked and the buffer's capacity, holds what was written into it, and gives the same
// buffer back (`x_into_heap_vec`); a block left unwritten, the whole capacity or none, drops as it
// is.
#[test]
fn a_block_in_a_vector_s_spare_capacity() {
    let mut vec: Vec<u64> = Vec::with_capacity(2048);
    vec.extend([5; 10]);
    let (ptr, cap) = (vec.as_ptr(), vec.capacity());
    let mut block = XStore::<MaybeUninit<u64>>::x_in_spare(vec, 513);
    assert_eq!((block.len(), block.capacity()), (513, cap));
    assert_eq!(block.as_ptr().cast::<u64>(), ptr);
    for (k, v) in block.iter_mut().enumerate() {
        v.write(k as u64 * 3);
    }
    // SAFETY: every element was written above.
    let block = unsafe { block.x_assume_init() };
    assert!(block.iter().enumerate().all(|(k, &v)| v == k as u64 * 3));
    let back = block.x_into_heap_vec().expect("a heap vector");
    assert_eq!(
        (back.as_ptr(), back.len(), back.capacity()),
        (ptr, 513, cap)
    );

    drop(XStore::<MaybeUninit<u64>>::x_in_spare(back, cap));
    drop(XStore::<MaybeUninit<u64>>::x_in_spare(Vec::new(), 0));
}

// A block longer than the vector's capacity is refused.
#[test]
#[should_panic(expected = "a block of")]
fn a_block_past_a_vector_s_capacity_panics() {
    let vec: Vec<u32> = Vec::with_capacity(8);
    let len = vec.capacity() + 1;
    drop(XStore::<MaybeUninit<u32>>::x_in_spare(vec, len));
}

// Threads carve blocks of one set of regions at once; every block is its own.
#[test]
fn threads_carve_disjoint_blocks() {
    let regions = XRegions::new();
    let blocks: Vec<XStore<u32>> = std::thread::scope(|s| {
        let handles: Vec<_> = (0..8u32)
            .map(|t| {
                let regions = &regions;
                s.spawn(move || {
                    (0..50u32)
                        .map(|k| XStore::x_filled(regions, 1 + (k as usize * 37) % 5000, t))
                        .collect::<Vec<_>>()
                })
            })
            .collect();
        handles
            .into_iter()
            .flat_map(|h| h.join().expect("carving thread"))
            .collect()
    });
    let mut spans: Vec<(usize, usize)> = blocks
        .iter()
        .map(|b| (b.as_ptr().addr(), b.as_ptr().addr() + b.len() * 4))
        .collect();
    spans.sort_unstable();
    assert!(spans.windows(2).all(|w| w[0].1 <= w[1].0));
    for (k, block) in blocks.iter().enumerate() {
        assert!(block.iter().all(|&v| v == (k / 50) as u32));
    }
}

// The zero guarantee of `XStore::x_zeroed`: a block carved zeroed reads as zero after blocks
// carved before it were written (dirty `x_filled` and `x_uninit` blocks of the same regions), for
// every element type of the lookup tables, across a change of region, and for length 0.
#[test]
fn zeroed_blocks_read_zero_after_dirty_blocks() {
    use crate::algorithm::tblastx::lookup::BackboneCell;
    let regions = XRegions::new();
    // Dirty blocks first, so that a zeroed block carved later could not be zero by luck of an
    // untouched region.
    let _dirty32 = XStore::x_filled(&regions, 5000, u32::MAX);
    let mut dirty_bytes = XStore::<MaybeUninit<u8>>::x_uninit(Some(&regions), 7000);
    for element in dirty_bytes.iter_mut() {
        element.write(0xA5);
    }
    let _dirty_bytes = unsafe { dirty_bytes.x_assume_init() };
    // A zeroed block of each type, three times: the third round starts after a block larger than
    // a region, which makes a new region.
    for round in 0..3 {
        if round == 2 {
            let _big = XStore::x_filled(&regions, X_MAPPED_BYTES / 4 + 1000, -1i32);
        }
        let a = XStore::<u32>::x_zeroed(&regions, 3001);
        let b = XStore::<i32>::x_zeroed(&regions, 17);
        let c = XStore::<usize>::x_zeroed(&regions, 4099);
        let d = XStore::<BackboneCell>::x_zeroed(&regions, 1001);
        assert!(a.iter().all(|&v| v == 0));
        assert!(b.iter().all(|&v| v == 0));
        assert!(c.iter().all(|&v| v == 0));
        assert!(d
            .iter()
            .all(|cell| cell.num_used == 0 && cell.entries.iter().all(|&v| v == 0)));
        assert_eq!(a.as_ptr().addr() % X_BLOCK_ALIGN, 0);
        assert_eq!(d.as_ptr().addr() % X_BLOCK_ALIGN, 0);
        // Writing them dirties them; later blocks of the same round must still be zero.
        let mut a = a;
        a.fill(7);
        let mut d = d;
        d.fill(BackboneCell {
            num_used: 9,
            entries: [9; AA_HITS_PER_CELL],
        });
        let e = XStore::<u32>::x_zeroed(&regions, 3001);
        assert!(e.iter().all(|&v| v == 0));
    }
    let empty = XStore::<u32>::x_zeroed(&regions, 0);
    assert!(empty.is_empty());
    assert_eq!(empty.capacity(), 0);
}

// `x_zeroed` writes nothing, so it rests on "no byte of a region is carved twice": the blocks of
// one set of regions, carved zeroed, dirtied and kept, never overlap, and a block carved after
// others were dropped (their bytes stay used) is disjoint from the live ones too.
#[test]
fn no_byte_is_carved_twice() {
    let regions = XRegions::new();
    let mut live: Vec<XStore<u32>> = Vec::new();
    let mut spans: Vec<(usize, usize)> = Vec::new();
    for k in 0..200usize {
        let len = 1 + (k * 7919) % 20_000;
        let mut block = XStore::<u32>::x_zeroed(&regions, len);
        assert!(block.iter().all(|&v| v == 0), "block {k} is not zero");
        block.fill(0xFFFF_FFFF);
        spans.push((block.as_ptr().addr(), block.as_ptr().addr() + len * 4));
        // Every third block is dropped at once: its bytes must not be carved again.
        if k % 3 != 0 {
            live.push(block);
        }
    }
    spans.sort_unstable();
    assert!(spans.windows(2).all(|w| w[0].1 <= w[1].0), "overlap");
    assert!(live.iter().all(|b| b.iter().all(|&v| v == 0xFFFF_FFFF)));
}

// `BackboneCell`'s `XZeroed` impl says that zero bytes are its `Default`: the bytes of a default
// cell are all zero.
#[test]
fn backbone_cell_default_is_zero_bytes() {
    use crate::algorithm::tblastx::lookup::BackboneCell;
    let cell = BackboneCell::default();
    // SAFETY: `BackboneCell` is `#[repr(C)]` of four `i32`: no padding, every byte is initialised.
    let bytes = unsafe {
        std::slice::from_raw_parts(
            (&raw const cell).cast::<u8>(),
            std::mem::size_of::<BackboneCell>(),
        )
    };
    assert_eq!(bytes.len(), 16);
    assert!(bytes.iter().all(|&b| b == 0));
}
