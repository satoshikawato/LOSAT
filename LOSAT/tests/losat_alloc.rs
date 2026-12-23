//! No NCBI counterpart: LOSAT's global allocator (`losat::api::LosatAlloc`, `src/utils/x_alloc.rs`)
//! installed as this process's, as in the `losat` binary: blocks keep their bytes across a
//! `realloc` over and under its large-block size (128 KiB), blocks asked for zeroed read zero after
//! the allocator reuses a freed block, blocks aligned past a page are served, and threads that
//! allocate, resize and free at once keep their bytes. On 64-bit Linux with glibc also: a freed
//! block serves the next request of its size, a shorter one and (joined with the idle bytes next to
//! it) a longer one, a zeroed reuse keeps which pages are resident, a block grows in place into the
//! idle bytes after it, its large blocks begin on a page, freed blocks do not pile up in the
//! address space, and a forked child reads its own `/proc/<pid>/statm` and allocates although a
//! thread of its parent held the idle list's lock at the fork. The bounds of its idle list and its lock are tested in the crate
//! (`src/utils/x_alloc_tests.rs`).

use std::alloc::{alloc, alloc_zeroed, dealloc, realloc, Layout};

#[global_allocator]
static ALLOC: losat::api::LosatAlloc = losat::api::LosatAlloc;

const KIB: usize = 1 << 10;
const MIB: usize = 1 << 20;
#[cfg(all(target_os = "linux", target_env = "gnu", target_pointer_width = "64"))]
const GIB: usize = 1 << 30;

/// One test at a time: the idle list and the resident counts are the process's, and the reuse
/// and leak checks read them.
fn serial() -> std::sync::MutexGuard<'static, ()> {
    static ONE: std::sync::Mutex<()> = std::sync::Mutex::new(());
    ONE.lock()
        .unwrap_or_else(std::sync::PoisonError::into_inner)
}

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
    let _one = serial();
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
    // 8 KiB: past a page, so every step is System's, also those the allocator decides out of line
    // (an old or new size of `LARGE` or more)
    for align in [1, 8, 64, 4096, 8 * KIB] {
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
    let _one = serial();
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
    let _one = serial();
    // Sizes above every block the other tests leave idle (8 MiB at most), so that the block each
    // case frees is the closest idle block to its next request.
    let lay = |size| layout(size, 8);
    // The run's resident high water raised past every block below: a block touched whole, then
    // an event while it is live (the anchor's allocation). The first dirty block takes the peak
    // block's first bytes; the rest stays idle after it.
    let peak = 24 * MIB;
    // SAFETY: nonzero sizes; each block is freed with its own layout.
    let anchor = unsafe {
        // (black_box: an allocation that nothing reads may be removed by the optimizer)
        let big = std::hint::black_box(alloc(lay(peak)));
        assert!(!big.is_null());
        std::ptr::write_bytes(big, 1, peak);
        let anchor = std::hint::black_box(alloc(lay(128 * KIB)));
        assert!(!anchor.is_null());
        dealloc(std::hint::black_box(big), lay(peak));
        anchor
    };
    // a dirty block freed, then zeroed requests of the same, a shorter and a longer size (on
    // 64-bit Linux with glibc the allocator takes the freed block for each: as it is, its first
    // bytes, or joined again with the rest of the peak's block, which the first request split)
    for (dirty, want) in [
        (16 * MIB, 16 * MIB),
        (16 * MIB, 12 * MIB + 600 * KIB),
        (16 * MIB, 16 * MIB + 300 * KIB),
        (20 * MIB + 5, 20 * MIB + 1),
        (14 * MIB + 300 * KIB, 12 * MIB + 128 * KIB),
    ] {
        for _ in 0..3 {
            // SAFETY: nonzero sizes; `p`, `p2` hold `dirty` bytes and `q` holds `want` bytes,
            // each freed with its own layout.
            unsafe {
                let p = alloc(lay(dirty));
                assert!(!p.is_null());
                std::ptr::write_bytes(p, 0xa5, dirty);
                dealloc(p, lay(dirty));
                let p2 = alloc(lay(dirty));
                // the freed block stays idle: a request of its size takes it back
                #[cfg(all(target_os = "linux", target_env = "gnu", target_pointer_width = "64"))]
                assert_eq!(p2, p, "{dirty}: the freed block is idle");
                std::ptr::write_bytes(p2, 0xa5, dirty);
                dealloc(p2, lay(dirty));
                let q = alloc_zeroed(lay(want));
                assert!(!q.is_null());
                #[cfg(all(target_os = "linux", target_env = "gnu", target_pointer_width = "64"))]
                assert_eq!(q, p, "{dirty} -> {want}: the idle block taken");
                let s = std::slice::from_raw_parts(q, want);
                assert_eq!(s.iter().position(|&b| b != 0), None, "{dirty} -> {want}");
                std::ptr::write_bytes(q, 0x5a, want);
                dealloc(q, lay(want));
            }
        }
    }
    // SAFETY: the anchor's block, with its layout.
    unsafe { dealloc(anchor, lay(128 * KIB)) };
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
    let _one = serial();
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
    let _one = serial();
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

/// The process's virtual size in KiB (`VmSize` of `/proc/self/status`).
#[cfg(all(target_os = "linux", target_env = "gnu", target_pointer_width = "64"))]
fn vm_size_kib() -> usize {
    let status = std::fs::read_to_string("/proc/self/status").expect("/proc/self/status");
    let line = status
        .lines()
        .find(|l| l.starts_with("VmSize:"))
        .expect("a VmSize line");
    line.split_whitespace()
        .nth(1)
        .expect("a size")
        .parse()
        .expect("KiB")
}

/// Which pages of `[p, p + len)` are resident (`mincore`, one entry per page).
#[cfg(all(target_os = "linux", target_env = "gnu", target_pointer_width = "64"))]
fn resident_pages(p: *mut u8, len: usize) -> Vec<bool> {
    // SAFETY: sysconf has no preconditions.
    let pg = unsafe { libc::sysconf(libc::_SC_PAGESIZE) } as usize;
    let mut v = vec![0u8; len.div_ceil(pg)];
    // SAFETY: `p` is page-aligned (a large block) and `v` has one byte per page of the range.
    let rc = unsafe { libc::mincore(p.cast(), len, v.as_mut_ptr()) };
    assert_eq!(rc, 0, "mincore");
    v.iter().map(|&b| b & 1 != 0).collect()
}

#[cfg(all(target_os = "linux", target_env = "gnu", target_pointer_width = "64"))]
#[test]
fn zeroed_reuse_keeps_which_pages_are_resident() {
    let _one = serial();
    // SAFETY: sysconf has no preconditions.
    let pg = unsafe { libc::sysconf(libc::_SC_PAGESIZE) } as usize;
    let size = 2 * MIB + 3 * pg;
    let lay = layout(size, 8);
    // SAFETY: a nonzero size; the block is freed with its layout; madvise covers whole pages of it.
    unsafe {
        let p = std::hint::black_box(alloc(lay));
        assert!(!p.is_null());
        std::ptr::write_bytes(p, 0xa5, size);
        // every page but the first two handed back, as pages its user never touched
        assert_eq!(
            libc::madvise(p.add(2 * pg).cast(), size - 2 * pg, libc::MADV_DONTNEED),
            0
        );
        dealloc(std::hint::black_box(p), lay);
        let q = std::hint::black_box(alloc_zeroed(lay));
        assert_eq!(q, p, "the freed block taken");
        // the pages the last user left resident stay resident (written zero, not faulted again);
        // the others stay absent until touched
        let res = resident_pages(q, size);
        assert_eq!(&res[..2], &[true, true]);
        assert_eq!(
            res[2..].iter().position(|&r| r),
            None,
            "untouched pages absent"
        );
        *q.add(5 * pg) = 1;
        let res = resident_pages(q, size);
        assert_eq!(res.iter().filter(|&&r| r).count(), 3);
        *q.add(5 * pg) = 0;
        let s = std::slice::from_raw_parts(q, size);
        assert_eq!(s.iter().position(|&b| b != 0), None);
        dealloc(std::hint::black_box(q), lay);
    }
}

#[cfg(all(target_os = "linux", target_env = "gnu", target_pointer_width = "64"))]
#[test]
fn a_block_grows_in_place_into_idle_bytes() {
    let _one = serial();
    // Sizes above every block the other tests leave idle (24 MiB at most), so that the freed
    // block is the closest idle block to the next request.
    let lay = |size| layout(size, 8);
    // SAFETY: nonzero sizes; each block is freed or resized with its own layout.
    unsafe {
        let big = std::hint::black_box(alloc(lay(40 * MIB)));
        assert!(!big.is_null());
        std::ptr::write_bytes(big, 1, 40 * MIB);
        dealloc(std::hint::black_box(big), lay(40 * MIB));
        // its first bytes, the rest idle after them
        let p = std::hint::black_box(alloc(lay(33 * MIB)));
        assert_eq!(p, big);
        fill(p, 33 * MIB, 7);
        // grown into the idle bytes that follow: same place, no copy
        let q = realloc(p, lay(33 * MIB), 36 * MIB);
        assert_eq!(q, p, "grown in place");
        assert_eq!(first_wrong(q, 33 * MIB, 7), None);
        fill(q, 36 * MIB, 8);
        // past them (the next request found no idle block that long): `mremap`, bytes kept
        let r = realloc(q, lay(36 * MIB), 50 * MIB);
        assert!(!r.is_null());
        assert_eq!(first_wrong(r, 36 * MIB, 8), None);
        // shrunk: its tail freed, the block in place
        let t = realloc(r, lay(50 * MIB), 20 * MIB);
        assert_eq!(t, r);
        assert_eq!(first_wrong(t, 20 * MIB, 8), None);
        dealloc(std::hint::black_box(t), lay(20 * MIB));
    }
}

#[cfg(all(target_os = "linux", target_env = "gnu", target_pointer_width = "64"))]
#[test]
fn large_blocks_begin_on_a_page() {
    let _one = serial();
    for align in [1, 8, 64, 4096] {
        for size in [128 * KIB, 128 * KIB + 1, MIB + 3] {
            let l = layout(size, align);
            // SAFETY: nonzero sizes; each block is freed or resized with its own layout.
            unsafe {
                let p = alloc(l);
                assert!(!p.is_null());
                assert_eq!(p as usize % 4096, 0, "alloc {size} align {align}");
                dealloc(p, l);
                let z = alloc_zeroed(l);
                assert!(!z.is_null());
                assert_eq!(z as usize % 4096, 0, "alloc_zeroed {size} align {align}");
                dealloc(z, l);
                // from a small block up to a large one
                let small = layout(KIB, align);
                let s = alloc(small);
                assert!(!s.is_null());
                let r = realloc(s, small, size);
                assert!(!r.is_null());
                assert_eq!(r as usize % 4096, 0, "realloc {size} align {align}");
                dealloc(r, l);
            }
        }
    }
}

#[cfg(all(target_os = "linux", target_env = "gnu", target_pointer_width = "64"))]
#[test]
fn freed_blocks_do_not_pile_up() {
    let _one = serial();
    let before = vm_size_kib();
    // 600 blocks of distinct sizes (about 1.8 GiB in all), each freed before the next
    for i in 0..600usize {
        let size = 256 * KIB + i * 12 * KIB + 7;
        let l = layout(size, 8);
        // SAFETY: a nonzero size; the block is freed with its layout.
        unsafe {
            // (black_box: an allocation that nothing reads may be removed by the optimizer)
            let p = std::hint::black_box(alloc(l));
            assert!(!p.is_null());
            *p = 1;
            *p.add(size - 1) = 2;
            dealloc(std::hint::black_box(p), l);
        }
    }
    let grown = vm_size_kib().saturating_sub(before);
    assert!(grown < 256 * 1024, "the virtual size grew by {grown} KiB");
}

/// Waits up to 30 s for child `pid`; its exit status, or `None` when it did not end (it is then
/// killed).
#[cfg(all(target_os = "linux", target_env = "gnu", target_pointer_width = "64"))]
fn wait_child(pid: libc::pid_t) -> Option<i32> {
    let start = std::time::Instant::now();
    loop {
        let mut status = 0;
        // SAFETY: `pid` is a child of this process; `status` is a valid out-parameter.
        let r = unsafe { libc::waitpid(pid, &mut status, libc::WNOHANG) };
        if r == pid {
            return Some(if libc::WIFEXITED(status) {
                libc::WEXITSTATUS(status)
            } else {
                -1
            });
        }
        assert_eq!(r, 0, "waitpid");
        if start.elapsed() > std::time::Duration::from_secs(30) {
            // SAFETY: `pid` is a child of this process that has not been reaped.
            unsafe {
                libc::kill(pid, libc::SIGKILL);
                libc::waitpid(pid, &mut status, 0);
            }
            return None;
        }
        std::thread::sleep(std::time::Duration::from_millis(5));
    }
}

/// One large block allocated, touched and freed.
#[cfg(all(target_os = "linux", target_env = "gnu", target_pointer_width = "64"))]
fn large_event(size: usize) {
    let l = layout(size, 8);
    // SAFETY: a nonzero size; the block is freed with its layout.
    unsafe {
        // (black_box: an allocation that nothing reads may be removed by the optimizer)
        let p = std::hint::black_box(alloc(l));
        assert!(!p.is_null());
        std::ptr::write_bytes(p, 3, size);
        dealloc(std::hint::black_box(p), l);
    }
}

/// One large block of `size` bytes allocated and freed, untouched. Longer than every idle block, it
/// is a new mapping (or the longest idle block grown by `mremap`): pages the block can make
/// resident, so the allocator reads the process's resident bytes (`/proc/<pid>/statm`) for it. A
/// block taken from the idle list adds no resident page and reads nothing.
#[cfg(all(target_os = "linux", target_env = "gnu", target_pointer_width = "64"))]
fn untouched_event(size: usize) {
    let l = layout(size, 8);
    // SAFETY: a nonzero size; the block is freed with its layout.
    unsafe {
        let p = std::hint::black_box(alloc(l));
        assert!(!p.is_null());
        dealloc(std::hint::black_box(p), l);
    }
}

/// Whether this process holds a descriptor of its own `/proc/<pid>/statm`.
#[cfg(all(target_os = "linux", target_env = "gnu", target_pointer_width = "64"))]
fn holds_own_statm() -> bool {
    // SAFETY: getpid cannot fail.
    let me = unsafe { libc::getpid() };
    let own = format!("/proc/{me}/statm");
    std::fs::read_dir("/proc/self/fd").is_ok_and(|dir| {
        dir.flatten()
            .any(|e| std::fs::read_link(e.path()).is_ok_and(|t| t.as_os_str() == own.as_str()))
    })
}

#[cfg(all(target_os = "linux", target_env = "gnu", target_pointer_width = "64"))]
#[test]
fn forked_child_reads_its_own_statm() {
    let _one = serial();
    // A child (which inherits this process's idle list) and its own child, so that the descriptor
    // the grandchild inherits names its parent's statm whatever the other tests left idle here.
    // SAFETY: the child only allocates, forks, reads /proc and exits with `_exit`.
    let pid = unsafe { libc::fork() };
    assert!(pid >= 0, "fork");
    if pid == 0 {
        // far longer than every block the tests leave idle: the child opens its statm
        untouched_event(GIB);
        let opened = holds_own_statm();
        // SAFETY: as above.
        let grandchild = unsafe { libc::fork() };
        if grandchild == 0 {
            // longer than the 1 GiB block idle now: grown by `mremap`, statm read again
            untouched_event(2 * GIB);
            // SAFETY: ends the grandchild without running the exit handlers.
            unsafe { libc::_exit(if holds_own_statm() { 0 } else { 1 }) };
        }
        let code = match (opened, grandchild) {
            (false, _) => 2,
            (true, g) if g < 0 => 3,
            (true, g) => wait_child(g).unwrap_or(4),
        };
        // SAFETY: ends the child without running the parent's exit handlers.
        unsafe { libc::_exit(code) };
    }
    assert_eq!(
        wait_child(pid),
        Some(0),
        "a forked process opens its own /proc/<pid>/statm (1: the grandchild did not, 2: the \
         child did not)"
    );
}

#[cfg(all(target_os = "linux", target_env = "gnu", target_pointer_width = "64"))]
#[test]
fn forked_child_allocates_while_parent_threads_held_the_lock() {
    use std::sync::atomic::{AtomicBool, Ordering};
    let _one = serial();
    // A long idle list (2,048 blocks), so that each event's scans hold the lock a while and a fork
    // often lands while a thread holds it.
    let small = layout(128 * KIB, 8);
    let blocks: Vec<usize> = (0..2048)
        .map(|_| {
            // SAFETY: a nonzero size.
            let p = unsafe { alloc(small) };
            assert!(!p.is_null());
            p as usize
        })
        .collect();
    for p in blocks {
        // SAFETY: each block with its layout.
        unsafe { dealloc(p as *mut u8, small) };
    }
    let stop = AtomicBool::new(false);
    std::thread::scope(|s| {
        for t in 0..4usize {
            let stop = &stop;
            s.spawn(move || {
                let mut held: Vec<(*mut u8, Layout)> = Vec::new();
                let mut i = 0usize;
                while !stop.load(Ordering::Relaxed) {
                    i += 1;
                    let l = layout(128 * KIB + ((i * 7 + t) % 64) * 4 * KIB, 8);
                    // SAFETY: a nonzero size; each block is freed with its layout.
                    unsafe {
                        let p = alloc(l);
                        assert!(!p.is_null());
                        held.push((p, l));
                        if held.len() > 8 {
                            let (p, l) = held.swap_remove(i % held.len());
                            dealloc(p, l);
                        }
                    }
                }
                for (p, l) in held {
                    // SAFETY: each block with its layout.
                    unsafe { dealloc(p, l) };
                }
            });
        }
        let mut hung = 0;
        for _ in 0..500 {
            // SAFETY: the child only allocates large blocks and exits with `_exit`.
            let pid = unsafe { libc::fork() };
            assert!(pid >= 0, "fork");
            if pid == 0 {
                large_event(256 * KIB);
                large_event(512 * KIB);
                // SAFETY: ends the child without running the parent's exit handlers.
                unsafe { libc::_exit(0) };
            }
            if wait_child(pid) != Some(0) {
                hung += 1;
                break;
            }
        }
        stop.store(true, Ordering::Relaxed);
        assert_eq!(
            hung, 0,
            "a child forked while a thread held the idle list's lock hung"
        );
    });
}
