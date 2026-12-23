//! The global allocator of the `losat` binary (`src/main.rs`) and of the Python module
//! (`python/src/lib.rs`), which takes it from `losat::api`, its only way into the engine
//! (`PD-LOSAT-PYTHON-BINDING-BOUNDARY #2241`).
//!
//! No NCBI counterpart: where LOSAT's blocks live; no value NCBI computes changes.
//!
//! On 64-bit Linux with glibc, a block of at least `LARGE` bytes (glibc's own smallest mmap
//! threshold) is mapped by LOSAT itself (rustix `mmap_anonymous`, `mremap`, `munmap`), so glibc
//! never frees a mapped block: its dynamic mmap threshold never rises (glibc raises it to the size
//! of each mapped block freed, up to 32 MiB, after which large blocks come from the per-thread
//! arenas and the space they leave stays resident there), and its arenas hold only small blocks.
//! A freed large block goes to one idle list shared by every thread, joined with the idle blocks
//! next to it, so that its resident pages serve the next large requests of any thread instead of
//! fresh pages that fault. An idle page is reused only where its new user will write it:
//! - a request takes the closest idle block: the shortest at least as long (its first bytes; the
//!   rest stays idle), else the longest, grown by `mremap`;
//! - a request for zeroed bytes hands the taken pages back first (`madvise`, `MADV_DONTNEED`): it
//!   then holds the pages its user touches, as a fresh mapping does;
//! - a growing `realloc` grows by `mremap` (the pages move without a copy and the new tail stays
//!   absent until touched, as glibc grows a mapped chunk); only where `mremap` refuses (a block
//!   over two mappings, idle blocks joined when freed) it takes the idle bytes that follow it, else
//!   the closest idle block long enough (the live bytes copied there), else a new mapping; a
//!   shrinking one frees the tail.
//!
//! The idle list's bounds come from the run itself, no number of LOSAT's:
//! - capacity: the bytes of live and idle large blocks together never exceed the most bytes of live
//!   large blocks the run has held (`hw`);
//! - resident: at every large-block event (a request, a resize, a free) the idle blocks hold no
//!   resident byte above the most resident bytes the run has held outside the idle list (`h`): the
//!   resident bytes (`/proc/self/statm`) plus those the event can add (a fresh map, a grown tail,
//!   the pages a taken block does not hold) less the idle blocks' resident bytes raise `h`, and the
//!   oldest idle blocks that hold resident pages are unmapped while the resident bytes plus those
//!   added exceed `h`. An idle block's resident bytes are read from `/proc/self/pagemap` when it
//!   goes idle and when a request takes part of it. Without `/proc/self/statm` only the capacity
//!   bound holds; without `/proc/self/pagemap` every page counts resident.
//! - the idle list goes back to the kernel when a search's workers finish
//!   (`utils::threading::with_search_pool`), so that one search's blocks do not stay for the next
//!   program part.
//!
//! Smaller blocks, and blocks aligned past the smallest page, are `System`'s. So is every block of a
//! process whose page size the kernel does not give (`kernel_page_size_errno`, asked once, before
//! the first large block, without `/proc` and without allocating). The idle list's lock carries the
//! process that holds it, so that a child forked while another thread of its parent held it takes
//! it and starts an empty list. Every other target (macOS, Windows, musl, Wasm, 32-bit) uses
//! `System` for everything.

use std::alloc::{GlobalAlloc, Layout, System};

/// No NCBI counterpart: the global allocator of the `losat` binary (`src/main.rs`) and of the
/// Python module `pylosat`. A program that searches through `losat::api` holds the command line's
/// memory when it installs it too:
/// `#[global_allocator] static ALLOC: losat::api::LosatAlloc = losat::api::LosatAlloc;`.
/// On 64-bit Linux with glibc it maps blocks of 128 KiB and more itself and keeps the freed ones
/// for reuse only within what the run has itself needed; on every other target it is `System`.
pub struct LosatAlloc;

#[cfg(all(target_os = "linux", target_env = "gnu", target_pointer_width = "64"))]
mod large {
    use std::cell::UnsafeCell;
    use std::sync::atomic::{
        AtomicBool, AtomicU32, AtomicU64, AtomicUsize, Ordering::Acquire, Ordering::Relaxed,
        Ordering::Release,
    };

    /// No NCBI counterpart: glibc's smallest dynamic mmap threshold (DEFAULT_MMAP_THRESHOLD_MIN on
    /// 64-bit, also its default M_MMAP_THRESHOLD): a request of this size or more is LOSAT's.
    pub(super) const LARGE: usize = 128 << 10;

    /// `/proc/self/statm` as this process opened it (`statm_slot`): 0 = not yet.
    static STATM: AtomicU64 = AtomicU64::new(0);

    /// `/proc/self/pagemap` as this process opened it (`statm_slot`): 0 = not yet.
    static PAGEMAP: AtomicU64 = AtomicU64::new(0);

    /// The value of `STATM` for descriptor `fd` (-2 = unavailable) opened by process `pid`: the
    /// process in the high half, so that a forked child (a Python module's process can fork)
    /// opens its own; the descriptor it inherits names its parent's `/proc/<pid>/statm`.
    pub(super) fn statm_slot(pid: i32, fd: i32) -> u64 {
        (u64::from(pid as u32) << 32) | u64::from(fd as u32)
    }

    /// The descriptor that `STATM`'s value `slot` holds for process `pid` (`Some(-2)` =
    /// unavailable), `None` when the value is not that process's.
    pub(super) fn statm_of(slot: u64, pid: i32) -> Option<i32> {
        (slot != 0 && (slot >> 32) as u32 == pid as u32).then_some(slot as u32 as i32)
    }

    /// The descriptor of `path` (a file of `/proc/self`) that `cell` keeps for process `pid`,
    /// opened once per process (`None` when it cannot be opened). A descriptor inherited from a
    /// parent stays open, unused: a thread may still be reading it.
    fn proc_fd(cell: &AtomicU64, path: &std::ffi::CStr, pid: i32) -> Option<i32> {
        use std::os::fd::{FromRawFd, IntoRawFd};
        let slot = cell.load(Relaxed);
        let fd = match statm_of(slot, pid) {
            Some(fd) => fd,
            None => {
                let raw = match rustix::fs::open(
                    path,
                    rustix::fs::OFlags::RDONLY | rustix::fs::OFlags::CLOEXEC,
                    rustix::fs::Mode::empty(),
                ) {
                    Ok(owned) => owned.into_raw_fd(),
                    Err(_) => -2,
                };
                match cell.compare_exchange(slot, statm_slot(pid, raw), Relaxed, Relaxed) {
                    Ok(_) => raw,
                    Err(other) => {
                        if raw >= 0 {
                            // SAFETY: `raw` is the descriptor just opened here, owned by no one
                            // else.
                            drop(unsafe { std::os::fd::OwnedFd::from_raw_fd(raw) });
                        }
                        // another thread of this process opened it first
                        statm_of(other, pid).unwrap_or(-2)
                    }
                }
            }
        };
        (fd >= 0).then_some(fd)
    }

    /// The resident bytes of process `pid` (this one) now (statm's second field), `None` when
    /// unreadable.
    fn rss_bytes(pid: u32) -> Option<usize> {
        let fd = proc_fd(&STATM, c"/proc/self/statm", pid as i32)?;
        // SAFETY: `fd` is the statm descriptor, open for the rest of the process.
        let file = unsafe { std::os::fd::BorrowedFd::borrow_raw(fd) };
        let mut buf = [0u8; 160];
        let n = rustix::io::pread(file, &mut buf[..], 0).ok()?;
        statm_resident(&buf[..n]).map(|pages| pages * page())
    }

    /// The second field (resident pages) of a `/proc/<pid>/statm` line.
    pub(super) fn statm_resident(line: &[u8]) -> Option<usize> {
        let field = line.split(|&c| c == b' ').nth(1)?;
        if field.is_empty() {
            return None;
        }
        let mut pages = 0usize;
        for &c in field {
            if !c.is_ascii_digit() {
                return None;
            }
            pages = pages.checked_mul(10)?.checked_add(usize::from(c - b'0'))?;
        }
        Some(pages)
    }

    /// An idle block: whole pages of this allocator's mappings, one range (a freed block joined
    /// with the idle ones next to it, or what a request left of one), and when it went idle.
    #[derive(Clone, Copy, Debug, PartialEq, Eq)]
    pub(super) struct Idle {
        pub(super) base: usize,
        pub(super) len: usize,
        /// Its resident bytes (`/proc/self/pagemap`; at most these for the rest of a block a
        /// request took part of, until `took_resident`).
        pub(super) res: usize,
        seq: u64,
    }

    /// Bytes a request took off the idle list: `len` bytes at `base`, `res` the resident bytes of
    /// the idle block they came from, and the rest of that block left idle (its base and age), if
    /// it was longer than the request.
    #[derive(Clone, Copy, Debug, PartialEq, Eq)]
    pub(super) struct Taken {
        pub(super) base: usize,
        pub(super) len: usize,
        res: usize,
        rest: Option<(usize, u64)>,
    }

    /// The large blocks' bytes and the idle list. The list lives in a mapping of its own, grown
    /// by doubling, so its length is the most blocks idle at once.
    pub(super) struct State {
        /// Bytes of live large blocks.
        pub(super) live: usize,
        /// The most bytes of live large blocks the run has held.
        pub(super) hw: usize,
        /// Bytes of idle blocks.
        pub(super) idle_bytes: usize,
        /// Resident bytes of idle blocks.
        pub(super) idle_res: usize,
        /// The most resident bytes the run has held outside the idle list (statm less
        /// `idle_res` at large-block events).
        pub(super) h: usize,
        seq: u64,
        /// Idle blocks.
        pub(super) n: usize,
        cap: usize,
        list: usize,
    }

    /// The bit of a lock word set while a thread waits for the lock (process IDs stay below 2^22,
    /// Linux's PID_MAX_LIMIT).
    const WAITERS: u32 = 1 << 31;

    /// A list and its lock.
    pub(super) struct Locked {
        /// 0 = free; else the process whose thread holds the lock, with `WAITERS` set while
        /// another thread of that process waits.
        word: AtomicU32,
        state: UnsafeCell<State>,
    }

    // SAFETY: `state` is reached only through a `Guard`, and `word` lets one thread of a process
    // hold a `Guard` at a time.
    unsafe impl Sync for Locked {}

    /// The lock held, until it drops.
    pub(super) struct Guard<'a>(&'a Locked);

    impl Locked {
        pub(super) const fn new() -> Self {
            Locked {
                word: AtomicU32::new(0),
                state: UnsafeCell::new(State::new()),
            }
        }

        /// Takes the lock for process `pid`. A word that names another process was copied from a
        /// parent by `fork` while a thread of the parent held the lock, maybe in the middle of an
        /// update. That thread does not exist in this process, so this process takes the lock and
        /// starts an empty list: the parent's idle blocks stay mapped here, unused, and the live
        /// ones are freed as usual.
        pub(super) fn lock(&self, pid: u32) -> Guard<'_> {
            use rustix::thread::futex;
            let mut want = pid;
            let mut spins = 0;
            loop {
                let cur = match self.word.compare_exchange(0, want, Acquire, Relaxed) {
                    Ok(_) => return Guard(self),
                    Err(cur) => cur,
                };
                if cur & !WAITERS != pid {
                    if self
                        .word
                        .compare_exchange(cur, want, Acquire, Relaxed)
                        .is_ok()
                    {
                        // SAFETY: the lock is this thread's now; the copied list is left as it is
                        // (neither read nor dropped).
                        unsafe { self.state.get().write(State::new()) };
                        return Guard(self);
                    }
                    continue;
                }
                // Another thread of this process holds it: spin a little, as std's lock does,
                // then sleep on the word.
                if spins < 100 && cur & WAITERS == 0 {
                    spins += 1;
                    std::hint::spin_loop();
                    continue;
                }
                want = pid | WAITERS;
                if cur & WAITERS == 0
                    && self
                        .word
                        .compare_exchange(cur, cur | WAITERS, Relaxed, Relaxed)
                        .is_err()
                {
                    continue;
                }
                let _ = futex::wait(&self.word, futex::Flags::PRIVATE, cur | WAITERS, None);
            }
        }
    }

    impl std::ops::Deref for Guard<'_> {
        type Target = State;
        fn deref(&self) -> &State {
            // SAFETY: this guard holds the lock.
            unsafe { &*self.0.state.get() }
        }
    }

    impl std::ops::DerefMut for Guard<'_> {
        fn deref_mut(&mut self) -> &mut State {
            // SAFETY: this guard holds the lock.
            unsafe { &mut *self.0.state.get() }
        }
    }

    impl Drop for Guard<'_> {
        fn drop(&mut self) {
            if self.0.word.swap(0, Release) & WAITERS != 0 {
                let _ = rustix::thread::futex::wake(
                    &self.0.word,
                    rustix::thread::futex::Flags::PRIVATE,
                    1,
                );
            }
        }
    }

    static STATE: Locked = Locked::new();

    /// This process's ID, read once per large-block event.
    fn pid() -> u32 {
        rustix::process::getpid().as_raw_nonzero().get() as u32
    }

    /// The kernel's page size as asked once per process (`kernel_page_size_errno`): 0 = not yet,
    /// `usize::MAX` = the kernel did not give it.
    static PAGE: AtomicUsize = AtomicUsize::new(0);

    /// Whether the kernel gave its page size. Asked at the first request of `LARGE` bytes or more,
    /// before any block is this allocator's, and set once: alloc and dealloc so always agree on
    /// whose a block is. Without it every block is `System`'s.
    pub(super) fn ready() -> bool {
        let mut p = PAGE.load(Relaxed);
        if p == 0 {
            let found = match super::kernel_page_size_errno() {
                Ok(Some(size)) => size,
                _ => usize::MAX,
            };
            p = match PAGE.compare_exchange(0, found, Relaxed, Relaxed) {
                Ok(_) => found,
                Err(set) => set,
            };
        }
        p != usize::MAX
    }

    /// Whether this allocator has mapped a block in this process, that is, whether `LosatAlloc` is
    /// the process's global allocator (a block of `LARGE` bytes or more made before this is
    /// `System`'s).
    pub(super) static MAPPED: AtomicBool = AtomicBool::new(false);

    /// The page size (after `ready()` returned true).
    pub(super) fn page() -> usize {
        let p = PAGE.load(Relaxed);
        debug_assert!(p != 0 && p != usize::MAX);
        p
    }

    /// `size` rounded up to whole pages (`None` past the address space).
    pub(super) fn round(size: usize) -> Option<usize> {
        let p = page();
        size.checked_add(p - 1).map(|s| s & !(p - 1))
    }

    /// Blocks to unmap once the lock is released, in batches.
    pub(super) struct Evict {
        list: [(usize, usize); 32],
        n: usize,
    }

    impl Evict {
        pub(super) fn new() -> Self {
            Evict {
                list: [(0, 0); 32],
                n: 0,
            }
        }
        fn full(&self) -> bool {
            self.n == self.list.len()
        }
        fn push(&mut self, block: (usize, usize)) {
            self.list[self.n] = block;
            self.n += 1;
        }
        #[cfg(test)]
        pub(super) fn blocks(&self) -> &[(usize, usize)] {
            &self.list[..self.n]
        }
        fn run(&mut self) {
            for &(base, len) in &self.list[..self.n] {
                unmap(base, len);
            }
            self.n = 0;
        }
    }

    fn unmap(base: usize, len: usize) {
        // SAFETY: [base, base + len) are whole pages of mappings this allocator made, which
        // nothing uses any more.
        let _ = unsafe { rustix::mm::munmap(base as *mut std::ffi::c_void, len) };
    }

    /// A new private anonymous mapping of `len` bytes (null when the kernel refuses).
    fn fresh(len: usize) -> *mut u8 {
        // SAFETY: a new private anonymous mapping; no existing memory is touched.
        match unsafe {
            rustix::mm::mmap_anonymous(
                std::ptr::null_mut(),
                len,
                rustix::mm::ProtFlags::READ | rustix::mm::ProtFlags::WRITE,
                rustix::mm::MapFlags::PRIVATE,
            )
        } {
            Ok(p) => p.cast(),
            Err(_) => std::ptr::null_mut(),
        }
    }

    /// The pages `[base, base + old)` of this allocator grown to `new` bytes (they may move; null
    /// when the kernel refuses, among others when they lie in two mappings, the old pages then
    /// unchanged).
    fn grow(base: usize, old: usize, new: usize) -> *mut u8 {
        // SAFETY: [base, base + old) are whole pages of this allocator that the caller owns.
        match unsafe {
            rustix::mm::mremap(
                base as *mut std::ffi::c_void,
                old,
                new,
                rustix::mm::MremapFlags::MAYMOVE,
            )
        } {
            Ok(q) => q.cast(),
            Err(_) => std::ptr::null_mut(),
        }
    }

    // A test's own list gives its mapping back (the process's list lives as long as the process).
    #[cfg(test)]
    impl Drop for State {
        fn drop(&mut self) {
            if self.cap != 0 {
                unmap(self.list, self.cap * std::mem::size_of::<Idle>());
            }
        }
    }

    impl State {
        pub(super) const fn new() -> Self {
            State {
                live: 0,
                hw: 0,
                idle_bytes: 0,
                idle_res: 0,
                h: 0,
                seq: 0,
                n: 0,
                cap: 0,
                list: 0,
            }
        }

        fn slot(&self, i: usize) -> Idle {
            debug_assert!(i < self.n);
            // SAFETY: `i < n <= cap`, and the list's mapping holds `cap` blocks.
            unsafe { *(self.list as *const Idle).add(i) }
        }

        fn set(&mut self, i: usize, block: Idle) {
            debug_assert!(i < self.cap);
            // SAFETY: `i < cap`, and the list's mapping holds `cap` blocks.
            unsafe { *(self.list as *mut Idle).add(i) = block }
        }

        /// The idle blocks, in no order.
        #[cfg(test)]
        pub(super) fn idle(&self) -> impl Iterator<Item = Idle> + '_ {
            (0..self.n).map(|i| self.slot(i))
        }

        /// Takes block `i` off the idle list.
        pub(super) fn remove(&mut self, i: usize) -> Idle {
            let block = self.slot(i);
            let last = self.slot(self.n - 1);
            self.n -= 1;
            if i != self.n {
                self.set(i, last);
            }
            self.idle_bytes -= block.len;
            self.idle_res -= block.res;
            block
        }

        /// Puts a block on the idle list as it is; `false` when the list could not grow.
        fn insert(&mut self, block: Idle) -> bool {
            if self.n == self.cap && !self.grow_list() {
                return false;
            }
            self.set(self.n, block);
            self.n += 1;
            self.idle_bytes += block.len;
            self.idle_res += block.res;
            true
        }

        /// Puts the freed bytes `[base, base + len)`, `res` of them resident, on the idle list,
        /// joined with the idle blocks that end where they begin and begin where they end (one
        /// block, idle from now); `false` when the list could not grow (the caller unmaps the
        /// bytes then).
        pub(super) fn push(&mut self, base: usize, len: usize, res: usize) -> bool {
            let (mut before, mut after) = (None, None);
            for i in 0..self.n {
                let b = self.slot(i);
                if b.base + b.len == base {
                    before = Some(i);
                } else if base + len == b.base {
                    after = Some(i);
                }
            }
            let (mut base, mut len, mut res) = (base, len, res);
            // the higher index first: `remove` moves the last block into the place it frees
            let mut joined = [before, after];
            joined.sort_unstable_by(|a, b| b.cmp(a));
            for i in joined.into_iter().flatten() {
                let b = self.remove(i);
                base = base.min(b.base);
                len += b.len;
                res += b.res;
            }
            self.seq += 1;
            self.insert(Idle {
                base,
                len,
                res,
                seq: self.seq,
            })
        }

        /// Takes block `i` off the list for a request of `len` bytes: a longer block gives the
        /// request its first `len` bytes and stays idle with the rest (as old as it was, counted
        /// with at most the block's resident bytes until `took_resident`), so that its pages are
        /// not handed back.
        fn split_take(&mut self, i: usize, len: usize) -> Taken {
            let block = self.remove(i);
            if block.len <= len {
                return Taken {
                    base: block.base,
                    len: block.len,
                    res: block.res,
                    rest: None,
                };
            }
            let rest = Idle {
                base: block.base + len,
                len: block.len - len,
                res: block.res.min(block.len - len),
                seq: block.seq,
            };
            // a slot was freed by `remove`: the list has room
            let kept = self.insert(rest);
            debug_assert!(kept);
            Taken {
                base: block.base,
                len,
                res: block.res,
                rest: Some((rest.base, rest.seq)),
            }
        }

        /// The bytes `t` held `res` resident bytes when read (once they were the caller's): the
        /// rest of their idle block, if it is still idle as it was left, holds the block's other
        /// resident bytes.
        pub(super) fn took_resident(&mut self, t: &Taken, res: usize) {
            let Some((base, seq)) = t.rest else { return };
            let Some(i) = (0..self.n).find(|&i| {
                let b = self.slot(i);
                b.base == base && b.seq == seq
            }) else {
                return;
            };
            let mut b = self.slot(i);
            let now = t.res.saturating_sub(res).min(b.res);
            self.idle_res -= b.res - now;
            b.res = now;
            self.set(i, b);
        }

        /// Doubles the list's mapping (one page at first).
        fn grow_list(&mut self) -> bool {
            let size = std::mem::size_of::<Idle>();
            let old = self.cap * size;
            let new = if old == 0 { page() } else { old * 2 };
            let p = if old == 0 {
                fresh(new)
            } else {
                grow(self.list, old, new)
            };
            if p.is_null() {
                return false;
            }
            self.list = p as usize;
            self.cap = new / size;
            true
        }

        /// The oldest idle block (of those that hold resident bytes, when `resident`), if any.
        fn oldest(&self, resident: bool) -> Option<usize> {
            let mut k: Option<usize> = None;
            for i in 0..self.n {
                let b = self.slot(i);
                if (!resident || b.res > 0) && k.is_none_or(|k| b.seq < self.slot(k).seq) {
                    k = Some(i);
                }
            }
            k
        }

        /// The idle block closest to `len`: the shortest at least `len` long, else the longest.
        pub(super) fn pick(&self, len: usize) -> Option<usize> {
            let mut fit: Option<usize> = None;
            let mut short: Option<usize> = None;
            for i in 0..self.n {
                let l = self.slot(i).len;
                if l >= len {
                    if fit.is_none_or(|k| l < self.slot(k).len) {
                        fit = Some(i);
                        if l == len {
                            break;
                        }
                    }
                } else if short.is_none_or(|k| l > self.slot(k).len) {
                    short = Some(i);
                }
            }
            fit.or(short)
        }

        /// The closest idle block to a request of `len` bytes, taken off the list (at most `len`
        /// bytes of it), if there is one.
        pub(super) fn take(&mut self, len: usize) -> Option<Taken> {
            self.pick(len).map(|i| self.split_take(i, len))
        }

        /// `len` bytes of the closest idle block at least `len` long, taken off the list, if
        /// there is one.
        pub(super) fn take_fit(&mut self, len: usize) -> Option<Taken> {
            let i = self.pick(len).filter(|&i| self.slot(i).len >= len)?;
            Some(self.split_take(i, len))
        }

        /// Takes the `len` bytes at `at` off the idle list when an idle block begins there and is
        /// at least `len` long (a live block that ends at `at` grows into them).
        pub(super) fn take_at(&mut self, at: usize, len: usize) -> Option<Taken> {
            let i = (0..self.n).find(|&i| self.slot(i).base == at)?;
            (self.slot(i).len >= len).then(|| self.split_take(i, len))
        }

        /// A large block of `len` bytes went live (after it was mapped).
        pub(super) fn went_live(&mut self, len: usize) {
            self.live += len;
            self.hw = self.hw.max(self.live);
        }

        /// The capacity bound: moves idle blocks to `ev` (the oldest first) while live and idle
        /// bytes exceed the high water of live bytes; `false` when `ev` filled before that held.
        pub(super) fn trim(&mut self, ev: &mut Evict) -> bool {
            while self.live + self.idle_bytes > self.hw {
                let Some(k) = self.oldest(false) else { break };
                if ev.full() {
                    return false;
                }
                let block = self.remove(k);
                ev.push((block.base, block.len));
            }
            true
        }

        /// The resident bound at a large-block event, given the process's resident bytes `rss`
        /// and the bytes `add` the event can make resident: raises `h` to the resident bytes
        /// outside the idle list, and returns the idle resident bytes to hand back so that the
        /// resident bytes and those added stay at most `h` (all of them, when the bytes outside
        /// the idle list pass it).
        pub(super) fn rss_excess(&mut self, rss: usize, add: usize) -> usize {
            self.h = self.h.max(rss.saturating_sub(self.idle_res));
            rss.saturating_add(add)
                .saturating_sub(self.h)
                .min(self.idle_res)
        }

        /// Moves idle blocks to `ev`, the oldest that hold resident bytes first, until they held
        /// `bytes` resident bytes or no idle byte is resident; returns the bytes still to go (0
        /// when done, else `ev` is full).
        pub(super) fn evict(&mut self, mut bytes: usize, ev: &mut Evict) -> usize {
            while bytes > 0 && !ev.full() {
                let Some(k) = self.oldest(true) else { return 0 };
                let block = self.remove(k);
                bytes = bytes.saturating_sub(block.res);
                ev.push((block.base, block.len));
            }
            if self.idle_res == 0 {
                0
            } else {
                bytes
            }
        }
    }

    /// The capacity bound on the process's list.
    fn trim_all(pid: u32) {
        loop {
            let mut ev = Evict::new();
            let done = STATE.lock(pid).trim(&mut ev);
            ev.run();
            if done {
                return;
            }
        }
    }

    /// Unmaps idle blocks that hold `excess` resident bytes (the oldest first), in batches.
    fn evict_all(pid: u32, mut excess: usize) {
        while excess > 0 {
            let mut ev = Evict::new();
            excess = STATE.lock(pid).evict(excess, &mut ev);
            ev.run();
        }
    }

    /// The resident bound on the process's list at an event that can make `add` bytes resident:
    /// the excess is reckoned once, from one reading of the resident bytes (other threads keep
    /// touching pages meanwhile).
    fn rss_trim(pid: u32, add: usize) {
        let Some(rss) = rss_bytes(pid) else { return };
        let excess = STATE.lock(pid).rss_excess(rss, add);
        evict_all(pid, excess);
    }

    /// Hands the pages of `[base, base + len)` (this allocator's, owned by the caller) back to
    /// the kernel: they read zero after it, and are resident only once touched again. Where the
    /// kernel refuses (locked pages), they are written zero instead.
    fn drop_pages(base: usize, len: usize) {
        // SAFETY: private anonymous pages of this allocator that no one else uses; MADV_DONTNEED
        // on them leaves zero-fill pages.
        let dropped = unsafe {
            rustix::mm::madvise(
                base as *mut std::ffi::c_void,
                len,
                rustix::mm::Advice::LinuxDontNeed,
            )
        };
        if dropped.is_err() {
            // SAFETY: the same pages, writable.
            unsafe { std::ptr::write_bytes(base as *mut u8, 0, len) };
        }
    }

    /// Whether a page is in memory by its `/proc/self/pagemap` entry (bit 63;
    /// Documentation/admin-guide/mm/pagemap.rst).
    pub(super) fn present(entry: u64) -> bool {
        entry & (1 << 63) != 0
    }

    /// The resident bytes of the whole pages `[base, base + len)` (this allocator's, owned by the
    /// caller), by `/proc/self/pagemap`; the pages it does not give count resident.
    pub(super) fn resident(pid: u32, base: usize, len: usize) -> usize {
        let pg = page();
        let pages = len / pg;
        let mut done = 0;
        let mut absent = 0;
        if let Some(fd) = proc_fd(&PAGEMAP, c"/proc/self/pagemap", pid as i32) {
            // SAFETY: `fd` is the pagemap descriptor, open for the rest of the process.
            let file = unsafe { std::os::fd::BorrowedFd::borrow_raw(fd) };
            let mut entries = [0u64; 512];
            while done < pages {
                let want = (pages - done).min(entries.len());
                // SAFETY: the bytes of `entries`' first `want` elements, any value valid.
                let bytes = unsafe {
                    std::slice::from_raw_parts_mut(entries.as_mut_ptr().cast::<u8>(), want * 8)
                };
                let at = ((base / pg + done) * 8) as u64;
                let got = match rustix::io::pread(file, bytes, at) {
                    Ok(n) => n / 8,
                    Err(_) => 0,
                };
                if got == 0 {
                    break;
                }
                absent += entries[..got].iter().filter(|&&e| !present(e)).count();
                done += got;
            }
        }
        len - absent * pg
    }

    /// A large block of `size` bytes (zero when `zero`), null when the kernel refuses.
    #[cold]
    #[inline(never)]
    pub(super) unsafe fn alloc(size: usize, zero: bool) -> *mut u8 {
        let Some(len) = round(size) else {
            return std::ptr::null_mut();
        };
        let pid = pid();
        let taken = STATE.lock(pid).take(len);
        // `add`: the bytes the block can make resident that are not resident now
        let (p, add, held) = match taken {
            None => (fresh(len), len, None),
            Some(t) => {
                // the taken pages' resident bytes, read now that they are the caller's (for
                // `add`, and for the rest of their idle block)
                let res = if zero && t.rest.is_none() {
                    0
                } else {
                    resident(pid, t.base, t.len)
                };
                // a zeroed request hands back what the last user left: it then holds the pages
                // its user touches, as a fresh mapping does
                let absent = if zero {
                    drop_pages(t.base, t.len);
                    t.len
                } else {
                    t.len - res
                };
                let p = if t.len < len {
                    // past the block come new pages (zero)
                    let q = grow(t.base, t.len, len);
                    if q.is_null() {
                        // `mremap` refuses a range of two mappings (blocks joined when freed)
                        unmap(t.base, t.len);
                        fresh(len)
                    } else {
                        q
                    }
                } else {
                    t.base as *mut u8
                };
                (p, len - t.len + absent, Some((t, res)))
            }
        };
        if p.is_null() {
            return p;
        }
        if !MAPPED.load(Relaxed) {
            MAPPED.store(true, Relaxed);
        }
        {
            let mut st = STATE.lock(pid);
            st.went_live(len);
            if let Some((t, res)) = held {
                st.took_resident(&t, res);
            }
        }
        trim_all(pid);
        rss_trim(pid, add);
        p
    }

    /// The bytes `[p, p + len)` of a live large block go to the idle list with their resident
    /// bytes. The resident bound holds at this event too, reckoned with the bytes still outside
    /// the idle list (a free adds no page; idle pages that other threads' touches left above `h`
    /// go).
    fn to_idle(pid: u32, p: usize, len: usize) {
        let res = resident(pid, p, len);
        let rss = rss_bytes(pid);
        let (kept, excess) = {
            let mut st = STATE.lock(pid);
            // saturating: a block a forked child inherited from its parent is not in the child's
            // count when its lock started an empty list
            st.live = st.live.saturating_sub(len);
            let excess = rss.map_or(0, |rss| st.rss_excess(rss, 0));
            (st.push(p, len, res), excess)
        };
        if !kept {
            unmap(p, len);
        }
        evict_all(pid, excess);
    }

    /// Frees a large block of `size` bytes: it goes to the idle list.
    #[cold]
    #[inline(never)]
    pub(super) unsafe fn free(p: *mut u8, size: usize) {
        let len = round(size).expect("a live block's length");
        to_idle(pid(), p as usize, len);
    }

    /// A large block of `old` bytes resized to `new` bytes (both large), null when the kernel
    /// refuses (the old block then unchanged). It grows by `mremap`; where `mremap` refuses (a
    /// block over two mappings), into the idle bytes that follow it when there are enough, else
    /// into the closest idle block long enough or a new mapping (its bytes copied there, itself
    /// freed). It shrinks by freeing its tail.
    #[cold]
    #[inline(never)]
    pub(super) unsafe fn realloc(p: *mut u8, old: usize, new: usize) -> *mut u8 {
        let ol = round(old).expect("a live block's length");
        let Some(nl) = round(new) else {
            return std::ptr::null_mut();
        };
        if nl == ol {
            return p;
        }
        let pid = pid();
        let at = p as usize;
        if nl < ol {
            to_idle(pid, at + nl, ol - nl);
            return p;
        }
        let q = grow(at, ol, nl);
        if !q.is_null() {
            STATE.lock(pid).went_live(nl - ol);
            trim_all(pid);
            // the grown tail is about to be touched
            rss_trim(pid, nl - ol);
            return q;
        }
        let (in_place, taken) = {
            let mut st = STATE.lock(pid);
            match st.take_at(at + ol, nl - ol) {
                Some(t) => (true, Some(t)),
                None => (false, st.take_fit(nl)),
            }
        };
        let (q, add, held) = match taken {
            Some(t) => {
                let res = resident(pid, t.base, t.len);
                let q = if in_place {
                    p
                } else {
                    // SAFETY: `t` is `nl >= old` bytes taken off the idle list, apart from `p`'s
                    // `old` live bytes.
                    unsafe { std::ptr::copy_nonoverlapping(p, t.base as *mut u8, old) };
                    t.base as *mut u8
                };
                (q, t.len - res, Some((t, res)))
            }
            None => {
                // out of memory, `fresh` fails too
                let q = fresh(nl);
                if q.is_null() {
                    return q;
                }
                // SAFETY: a new mapping of `nl >= old` bytes, apart from `p`'s `old` live bytes.
                unsafe { std::ptr::copy_nonoverlapping(p, q, old) };
                (q, nl, None)
            }
        };
        {
            let mut st = STATE.lock(pid);
            st.went_live(if in_place { nl - ol } else { nl });
            if let Some((t, res)) = held {
                st.took_resident(&t, res);
            }
        }
        if !in_place {
            to_idle(pid, at, ol);
        }
        trim_all(pid);
        rss_trim(pid, add);
        q
    }

    /// Hands every idle block back to the kernel.
    #[cold]
    #[inline(never)]
    pub(super) fn release_idle() {
        if PAGE.load(Relaxed) == 0 {
            // no large block yet
            return;
        }
        let pid = pid();
        loop {
            let mut ev = Evict::new();
            let more = {
                let mut st = STATE.lock(pid);
                while st.n > 0 && !ev.full() {
                    let last = st.n - 1;
                    let block = st.remove(last);
                    ev.push((block.base, block.len));
                }
                st.n > 0
            };
            ev.run();
            if !more {
                return;
            }
        }
    }
}

/// No NCBI counterpart: a search's workers have finished (`utils::threading::with_search_pool`):
/// the idle large blocks go back to the kernel (a no-op where `System` holds every block).
pub(crate) fn x_release_idle() {
    #[cfg(all(target_os = "linux", target_env = "gnu", target_pointer_width = "64"))]
    large::release_idle();
}

/// Whether a block of `size` bytes aligned to `align` is `large`'s: at least `LARGE` bytes, and an
/// alignment that a mapping's base meets (4 KiB, Linux's smallest page).
#[cfg(all(target_os = "linux", target_env = "gnu", target_pointer_width = "64"))]
#[inline]
fn owned(size: usize, align: usize) -> bool {
    size >= large::LARGE && align <= 4096 && large::ready()
}

/// No NCBI counterpart: whether a block of `size` bytes aligned to `align` is a mapping of its own,
/// so that once freed it does not stay in a C library's arena: in a process whose global allocator
/// is `LosatAlloc`, a block that LOSAT's allocator maps (its idle list's bounds hold it once
/// freed); in a process that keeps glibc's (a program of the library that keeps its own, the
/// crate's unit tests) or before `LosatAlloc` mapped any block, a block above 32 MiB, which glibc
/// maps whatever its dynamic mmap threshold (DEFAULT_MMAP_THRESHOLD_MAX); `false` elsewhere.
pub(crate) fn x_alloc_maps(size: usize, align: usize) -> bool {
    #[cfg(all(target_os = "linux", target_env = "gnu", target_pointer_width = "64"))]
    if large::MAPPED.load(std::sync::atomic::Ordering::Relaxed) {
        return owned(size, align);
    }
    let _ = align;
    cfg!(all(target_os = "linux", target_env = "gnu")) && size > 32 << 20
}

/// No NCBI counterpart: the kernel's page size on Linux, `Ok(None)` when no offset below 1 MiB of
/// a new mapping is page-aligned. It is the alignment `mprotect` asks of an address (POSIX:
/// `EINVAL` when the address is not a multiple of the page size), tried on a fresh mapping without
/// access rights, whose start is page-aligned, at offsets 1, 2, 4, ... until one is accepted.
/// Fails only when the kernel refuses `mmap` or `mprotect` altogether (no memory for a mapping, or
/// a seccomp filter); no size is guessed. It reads neither `/proc` nor the C library and
/// allocates nothing, so the global allocator can ask it (`writedb::platform::kernel_page_size`
/// gives its answer as an `io::Result`).
#[cfg(any(target_os = "linux", target_os = "android"))]
pub(crate) fn kernel_page_size_errno() -> Result<Option<usize>, rustix::io::Errno> {
    use rustix::io::Errno;
    use rustix::mm::{mmap_anonymous, mprotect, munmap, MapFlags, MprotectFlags, ProtFlags};
    // Larger than any page size Linux has (at most 256 KiB, hexagon; 64 KiB on arm64,
    // powerpc64 and loongarch64).
    const SPAN: usize = 1 << 20;
    // SAFETY: a new private anonymous mapping that nothing else knows of; it is unmapped below.
    let base = unsafe {
        mmap_anonymous(
            std::ptr::null_mut(),
            SPAN,
            ProtFlags::empty(),
            MapFlags::PRIVATE,
        )
    }?;
    let mut result = Ok(None);
    let mut offset = 1usize;
    while offset < SPAN {
        // SAFETY: the byte at `offset` lies inside the mapping made above, and its protection
        // stays PROT_NONE.
        let probe = unsafe {
            mprotect(
                base.cast::<u8>().add(offset).cast(),
                1,
                MprotectFlags::empty(),
            )
        };
        match probe {
            Ok(()) => {
                result = Ok(Some(offset));
                break;
            }
            Err(Errno::INVAL) => offset <<= 1,
            Err(error) => {
                result = Err(error);
                break;
            }
        }
    }
    // SAFETY: the mapping made above, of SPAN bytes, used by nothing else.
    let unmapped = unsafe { munmap(base, SPAN) };
    let size = result?;
    unmapped?;
    Ok(size)
}

/// `realloc` from a `System` block to a large one.
#[cfg(all(target_os = "linux", target_env = "gnu", target_pointer_width = "64"))]
#[cold]
#[inline(never)]
unsafe fn realloc_up(ptr: *mut u8, layout: Layout, new_size: usize) -> *mut u8 {
    // SAFETY: a request of a nonzero size.
    let q = unsafe { large::alloc(new_size, false) };
    if !q.is_null() {
        // SAFETY: both blocks hold at least `layout.size()` bytes and do not overlap; `ptr` is
        // System's with `layout`.
        unsafe {
            std::ptr::copy_nonoverlapping(ptr, q, layout.size());
            System.dealloc(ptr, layout);
        }
    }
    q
}

/// `realloc` from a large block to a `System` one.
#[cfg(all(target_os = "linux", target_env = "gnu", target_pointer_width = "64"))]
#[cold]
#[inline(never)]
unsafe fn realloc_down(ptr: *mut u8, layout: Layout, new_size: usize) -> *mut u8 {
    // SAFETY: `new_size` with the old alignment is a valid layout (realloc's contract).
    let nl = unsafe { Layout::from_size_align_unchecked(new_size, layout.align()) };
    // SAFETY: a nonzero size.
    let q = unsafe { System.alloc(nl) };
    if !q.is_null() {
        // SAFETY: both hold at least `new_size` bytes; `ptr` is `large`'s.
        unsafe {
            std::ptr::copy_nonoverlapping(ptr, q, new_size);
            large::free(ptr, layout.size());
        }
    }
    q
}

/// A request that is not `plain` (`zero`: zeroed): `large`'s block when `owned` says so, else
/// `System`'s.
// The GlobalAlloc methods are inlined at every allocation site (fat LTO); with the whole rule there
// (`owned`, whose `large::ready` reads the page size and asks the kernel at first use) the release
// binary's code was 3.7 MB (9 %) larger than with `System` alone: `large::ready` at each of 35,510
// sites. So a method tests the common case only (`plain`) and calls the rest of the rule here,
// out of line.
#[cfg(all(target_os = "linux", target_env = "gnu", target_pointer_width = "64"))]
#[cold]
#[inline(never)]
unsafe fn alloc_big(layout: Layout, zero: bool) -> *mut u8 {
    if owned(layout.size(), layout.align()) {
        // SAFETY: a request of a nonzero size.
        return unsafe { large::alloc(layout.size(), zero) };
    }
    // SAFETY: the caller's layout.
    unsafe {
        if zero {
            System.alloc_zeroed(layout)
        } else {
            System.alloc(layout)
        }
    }
}

/// Frees a block of `LARGE` bytes or more, by the rule that chose it (`alloc_big`).
#[cfg(all(target_os = "linux", target_env = "gnu", target_pointer_width = "64"))]
#[cold]
#[inline(never)]
unsafe fn dealloc_big(ptr: *mut u8, layout: Layout) {
    if owned(layout.size(), layout.align()) {
        // SAFETY: `ptr` came from `large::alloc` with this size (same rule).
        return unsafe { large::free(ptr, layout.size()) };
    }
    // SAFETY: `ptr` came from System with this layout.
    unsafe { System.dealloc(ptr, layout) }
}

/// `realloc` where the old size is `LARGE` bytes or more or the new one is not `plain`.
#[cfg(all(target_os = "linux", target_env = "gnu", target_pointer_width = "64"))]
#[cold]
#[inline(never)]
unsafe fn realloc_big(ptr: *mut u8, layout: Layout, new_size: usize) -> *mut u8 {
    let align = layout.align();
    match (owned(layout.size(), align), owned(new_size, align)) {
        // SAFETY: `ptr` is System's with `layout`.
        (false, false) => unsafe { System.realloc(ptr, layout, new_size) },
        // SAFETY: `ptr` is `large`'s block of `layout.size()` bytes.
        (true, true) => unsafe { large::realloc(ptr, layout.size(), new_size) },
        // SAFETY: `ptr` is System's with `layout`; `new_size` is nonzero.
        (false, true) => unsafe { realloc_up(ptr, layout, new_size) },
        // SAFETY: `ptr` is `large`'s block of `layout.size()` bytes.
        (true, false) => unsafe { realloc_down(ptr, layout, new_size) },
    }
}

/// Whether a request of `size` bytes aligned to `align` is `System`'s by the first test of the
/// rule: below `LARGE` bytes, at an alignment that glibc's `malloc` gives by itself (16 bytes on
/// 64-bit, std's `MIN_ALIGN`), so that `System`'s method there is one call of `malloc`, `calloc`
/// or `realloc`, inlined at the call site with this test; every other request is decided out of
/// line (`alloc_big`, `realloc_big`), by the same rule.
#[cfg(all(target_os = "linux", target_env = "gnu", target_pointer_width = "64"))]
#[inline(always)]
fn plain(size: usize, align: usize) -> bool {
    size < large::LARGE && align <= 16 && align <= size
}

// SAFETY: every block is either System's (and freed or resized by System, by the same rule of size
// and alignment that chose it) or a mapping of `large`, whose length is the request's rounded up to
// whole pages (pages are 4 KiB or more, so a mapping's base meets any alignment up to 4 KiB). A
// block below `LARGE` bytes is never `large`'s (`owned`), so each method tests the common case
// (`plain`, or the size for `dealloc`) and decides the rest out of line (`alloc_big`,
// `dealloc_big`, `realloc_big`).
unsafe impl GlobalAlloc for LosatAlloc {
    #[inline]
    unsafe fn alloc(&self, layout: Layout) -> *mut u8 {
        #[cfg(all(target_os = "linux", target_env = "gnu", target_pointer_width = "64"))]
        if !plain(layout.size(), layout.align()) {
            // SAFETY: the caller's layout, of a nonzero size.
            return unsafe { alloc_big(layout, false) };
        }
        // SAFETY: the caller's layout, as `GlobalAlloc::alloc` asks.
        unsafe { System.alloc(layout) }
    }

    #[inline]
    unsafe fn alloc_zeroed(&self, layout: Layout) -> *mut u8 {
        #[cfg(all(target_os = "linux", target_env = "gnu", target_pointer_width = "64"))]
        if !plain(layout.size(), layout.align()) {
            // SAFETY: the caller's layout, of a nonzero size.
            return unsafe { alloc_big(layout, true) };
        }
        // SAFETY: the caller's layout.
        unsafe { System.alloc_zeroed(layout) }
    }

    #[inline]
    unsafe fn dealloc(&self, ptr: *mut u8, layout: Layout) {
        #[cfg(all(target_os = "linux", target_env = "gnu", target_pointer_width = "64"))]
        if layout.size() >= large::LARGE {
            // SAFETY: `ptr` came from this allocator with `layout`.
            return unsafe { dealloc_big(ptr, layout) };
        }
        // SAFETY: `ptr` came from System with this layout (below `LARGE`, never `large`'s).
        unsafe { System.dealloc(ptr, layout) }
    }

    #[inline]
    unsafe fn realloc(&self, ptr: *mut u8, layout: Layout, new_size: usize) -> *mut u8 {
        #[cfg(all(target_os = "linux", target_env = "gnu", target_pointer_width = "64"))]
        if layout.size() >= large::LARGE || !plain(new_size, layout.align()) {
            // SAFETY: `ptr` came from this allocator with `layout`; `new_size` is nonzero.
            return unsafe { realloc_big(ptr, layout, new_size) };
        }
        // SAFETY: `ptr` is System's with `layout` (both sizes below `LARGE`).
        unsafe { System.realloc(ptr, layout, new_size) }
    }
}

#[cfg(all(
    test,
    target_os = "linux",
    target_env = "gnu",
    target_pointer_width = "64"
))]
#[path = "x_alloc_tests.rs"]
mod tests;
