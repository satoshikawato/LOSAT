//! No NCBI counterpart: LOSAT's global allocator (`losat::LosatAlloc`, `src/utils/x_alloc.rs`)
//! installed as this process's, as in the `losat` binary: blocks keep their bytes across a
//! `realloc` over and under its large-block size (128 KiB), blocks asked for zeroed read zero after
//! the allocator reuses a freed block, blocks aligned past a page are served, and threads that
//! allocate, resize and free at once keep their bytes. The bounds of its idle list are tested in
//! the crate (`src/utils/x_alloc_tests.rs`).

use std::alloc::{alloc, alloc_zeroed, dealloc, realloc, Layout};

#[global_allocator]
static ALLOC: losat::LosatAlloc = losat::LosatAlloc;

const KIB: usize = 1 << 10;
const MIB: usize = 1 << 20;

/// The byte at offset `i` of a block filled with `seed`.
fn pattern(seed: u64, i: usize) -> u8 {
    let x = (i as u64).wrapping_mul(0x9e37_79b9_7f4a_7c15) ^ seed;
    (x >> 29) as u8
}

/// Fills `len` bytes at `p` with `seed`'s pattern.
///
/// # Safety
/// `p` holds at least `len` writable bytes.
unsafe fn fill(p: *mut u8, len: usize, seed: u64) {
    // SAFETY: the caller's block of `len` bytes.
    let s = unsafe { std::slice::from_raw_parts_mut(p, len) };
    for (i, b) in s.iter_mut().enumerate() {
        *b = pattern(seed, i);
    }
}

/// The first offset below `len` at `p` that does not hold `seed`'s pattern.
///
/// # Safety
/// `p` holds at least `len` readable bytes.
unsafe fn first_wrong(p: *const u8, len: usize, seed: u64) -> Option<usize> {
    // SAFETY: the caller's block of `len` bytes.
    let s = unsafe { std::slice::from_raw_parts(p, len) };
    s.iter()
        .enumerate()
        .position(|(i, &b)| b != pattern(seed, i))
}

fn layout(size: usize, align: usize) -> Layout {
    Layout::from_size_align(size, align).expect("a valid layout")
}

#[test]
fn realloc_keeps_the_bytes_over_and_under_the_large_size() {
    // small -> large -> larger -> smaller large -> small, each step keeping the shorter length
    let sizes = [
        100 * KIB,
        200 * KIB,
        MIB + 3,
        3 * MIB,
        512 * KIB + 1,
        128 * KIB,
        127 * KIB,
        64 * KIB,
        5 * MIB,
        4 * KIB,
    ];
    for align in [1, 8, 64, 4096] {
        let mut l = layout(sizes[0], align);
        // SAFETY: a nonzero size.
        let mut p = unsafe { alloc(l) };
        assert!(!p.is_null());
        // SAFETY: `p` holds `l.size()` bytes.
        unsafe { fill(p, l.size(), 7) };
        for &size in &sizes[1..] {
            // SAFETY: `p` is this allocator's block with layout `l`; `size` is nonzero.
            let q = unsafe { realloc(p, l, size) };
            assert!(!q.is_null());
            let kept = l.size().min(size);
            assert_eq!(
                // SAFETY: `q` holds `size >= kept` bytes.
                unsafe { first_wrong(q, kept, 7) },
                None,
                "align {align}: {} -> {size}",
                l.size()
            );
            l = layout(size, align);
            p = q;
            // SAFETY: `p` holds `size` bytes.
            unsafe { fill(p, size, 7) };
        }
        // SAFETY: `p` is this allocator's block with layout `l`.
        unsafe { dealloc(p, l) };
    }
}

#[test]
fn vec_growth_and_shrink_keep_the_elements() {
    let mut v: Vec<u32> = Vec::new();
    for i in 0..(2 * MIB as u32) {
        v.push(i.wrapping_mul(2_654_435_761));
    }
    v.truncate(20_000);
    v.shrink_to_fit();
    assert!(v
        .iter()
        .enumerate()
        .all(|(i, &x)| x == (i as u32).wrapping_mul(2_654_435_761)));
    v.truncate(100);
    v.shrink_to_fit();
    assert!(v
        .iter()
        .enumerate()
        .all(|(i, &x)| x == (i as u32).wrapping_mul(2_654_435_761)));
}

#[test]
fn zeroed_blocks_read_zero_after_reuse() {
    // a dirty block freed, then zeroed requests of the same, a shorter and a longer size (the
    // allocator takes the freed block for each: as it is, by giving back its tail, by growing it)
    for (dirty, want) in [
        (MIB, MIB),
        (MIB, 600 * KIB),
        (MIB, MIB + 300 * KIB),
        (2 * MIB + 5, 2 * MIB + 1),
        (300 * KIB, 128 * KIB),
    ] {
        for _ in 0..3 {
            let l = layout(dirty, 8);
            // SAFETY: a nonzero size.
            let p = unsafe { alloc(l) };
            assert!(!p.is_null());
            // SAFETY: `p` holds `dirty` bytes.
            unsafe { std::ptr::write_bytes(p, 0xa5, dirty) };
            // SAFETY: `p` is this allocator's block with layout `l`.
            unsafe { dealloc(p, l) };
            let z = layout(want, 8);
            // SAFETY: a nonzero size.
            let q = unsafe { alloc_zeroed(z) };
            assert!(!q.is_null());
            // SAFETY: `q` holds `want` bytes.
            let s = unsafe { std::slice::from_raw_parts(q, want) };
            assert_eq!(s.iter().position(|&b| b != 0), None, "{dirty} -> {want}");
            // SAFETY: `q` holds `want` bytes.
            unsafe { std::ptr::write_bytes(q, 0x5a, want) };
            // SAFETY: `q` is this allocator's block with layout `z`.
            unsafe { dealloc(q, z) };
        }
    }
    // a zeroed vector after dirty ones of the same size
    for _ in 0..3 {
        let dirty = vec![0xffu8; 3 * MIB];
        drop(dirty);
        let clean = vec![0u8; 3 * MIB];
        assert!(clean.iter().all(|&b| b == 0));
    }
}

#[test]
fn blocks_aligned_past_a_page_are_served() {
    for align in [8 * KIB, 64 * KIB, 2 * MIB] {
        let l = layout(MIB, align);
        // SAFETY: a nonzero size.
        let p = unsafe { alloc(l) };
        assert!(!p.is_null());
        assert_eq!(p as usize % align, 0);
        // SAFETY: `p` holds `MIB` bytes.
        unsafe { fill(p, MIB, 11) };
        // SAFETY: `p` is this allocator's block with layout `l`; the new size is nonzero.
        let q = unsafe { realloc(p, l, 3 * MIB) };
        assert!(!q.is_null());
        assert_eq!(q as usize % align, 0);
        // SAFETY: `q` holds `3 * MIB >= MIB` bytes.
        assert_eq!(unsafe { first_wrong(q, MIB, 11) }, None);
        // SAFETY: `q` is this allocator's block with layout `(3 MiB, align)`.
        unsafe { dealloc(q, layout(3 * MIB, align)) };
        let z = layout(2 * MIB, align);
        // SAFETY: a nonzero size.
        let r = unsafe { alloc_zeroed(z) };
        assert!(!r.is_null());
        assert_eq!(r as usize % align, 0);
        // SAFETY: `r` holds `2 * MIB` bytes.
        assert!(unsafe { std::slice::from_raw_parts(r, 2 * MIB) }
            .iter()
            .all(|&b| b == 0));
        // SAFETY: `r` is this allocator's block with layout `z`.
        unsafe { dealloc(r, z) };
    }
}

/// xorshift64*, so that every run draws the same sizes.
struct Draw(u64);

impl Draw {
    fn next(&mut self) -> u64 {
        self.0 ^= self.0 >> 12;
        self.0 ^= self.0 << 25;
        self.0 ^= self.0 >> 27;
        self.0.wrapping_mul(0x2545_f491_4f6c_dd1d)
    }
    /// A size from 1 KiB to 4 MiB, most near the large-block size.
    fn size(&mut self) -> usize {
        let r = self.next();
        let top = match r % 4 {
            0 => 64 * KIB,
            1 => 256 * KIB,
            2 => MIB,
            _ => 4 * MIB,
        };
        KIB + (r >> 8) as usize % top
    }
}

#[test]
fn threads_keep_their_bytes_while_others_allocate() {
    let workers: Vec<_> = (0..8u64)
        .map(|t| {
            std::thread::spawn(move || {
                let mut draw = Draw(0x1234_5678_9abc_def1 ^ (t + 1).wrapping_mul(0x9e37_79b9));
                let mut held: Vec<(*mut u8, Layout, u64)> = Vec::new();
                for step in 0..600u64 {
                    let seed = (t << 32) | step;
                    match draw.next() % 5 {
                        0 | 1 => {
                            let l = layout(draw.size(), 8);
                            let zero = draw.next().is_multiple_of(2);
                            // SAFETY: a nonzero size.
                            let p = unsafe {
                                if zero {
                                    alloc_zeroed(l)
                                } else {
                                    alloc(l)
                                }
                            };
                            assert!(!p.is_null());
                            if zero {
                                // SAFETY: `p` holds `l.size()` bytes.
                                let s = unsafe { std::slice::from_raw_parts(p, l.size()) };
                                assert!(s.iter().all(|&b| b == 0), "thread {t} step {step}");
                            }
                            // SAFETY: `p` holds `l.size()` bytes.
                            unsafe { fill(p, l.size(), seed) };
                            held.push((p, l, seed));
                        }
                        2 if !held.is_empty() => {
                            let i = draw.next() as usize % held.len();
                            let (p, l, s) = held[i];
                            let size = draw.size();
                            // SAFETY: `p` is this allocator's block with layout `l`.
                            let q = unsafe { realloc(p, l, size) };
                            assert!(!q.is_null());
                            let kept = l.size().min(size);
                            // SAFETY: `q` holds `size >= kept` bytes.
                            assert_eq!(unsafe { first_wrong(q, kept, s) }, None);
                            // SAFETY: `q` holds `size` bytes.
                            unsafe { fill(q, size, seed) };
                            held[i] = (q, layout(size, 8), seed);
                        }
                        _ if !held.is_empty() => {
                            let i = draw.next() as usize % held.len();
                            let (p, l, s) = held.swap_remove(i);
                            // SAFETY: `p` holds `l.size()` bytes.
                            assert_eq!(unsafe { first_wrong(p, l.size(), s) }, None);
                            // SAFETY: `p` is this allocator's block with layout `l`.
                            unsafe { dealloc(p, l) };
                        }
                        _ => {}
                    }
                    if held.len() > 24 {
                        let (p, l, s) = held.remove(0);
                        // SAFETY: `p` holds `l.size()` bytes.
                        assert_eq!(unsafe { first_wrong(p, l.size(), s) }, None);
                        // SAFETY: `p` is this allocator's block with layout `l`.
                        unsafe { dealloc(p, l) };
                    }
                }
                for (p, l, s) in held {
                    // SAFETY: `p` holds `l.size()` bytes.
                    assert_eq!(unsafe { first_wrong(p, l.size(), s) }, None);
                    // SAFETY: `p` is this allocator's block with layout `l`.
                    unsafe { dealloc(p, l) };
                }
            })
        })
        .collect();
    for w in workers {
        w.join().expect("a worker that kept its bytes");
    }
}
