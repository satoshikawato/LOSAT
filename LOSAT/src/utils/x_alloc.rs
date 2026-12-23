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
//! A freed large block goes to one idle list shared by every thread, from which the next large
//! request of any thread takes the closest block, so that its resident pages are not faulted again
//! (a longer block gives back its tail, a shorter one grows by `mremap`; a request for zeroed bytes
//! hands the taken block's pages back to the kernel (`madvise`, `MADV_DONTNEED`), after which they
//! read zero and are resident only where the new user touches them, as in a fresh mapping).
//!
//! The idle list's bounds come from the run itself, no number of LOSAT's:
//! - capacity: the bytes of live and idle large blocks together never exceed the most bytes of live
//!   large blocks the run has held (`hw`);
//! - resident: at each large-block event the process's resident bytes (`/proc/self/statm`), plus
//!   the bytes the event is about to add (a fresh map, a taken block's grown tail, a grown
//!   `realloc`), must not exceed the most resident bytes the run has held outside the idle list
//!   (`h`); while they do, the oldest idle blocks are unmapped (a taken block before it is
//!   handed back). Idle blocks so never hold pages the run's own peak did not need. Without
//!   `/proc/self/statm` only the capacity bound holds.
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

    /// The descriptor of `/proc/self/statm` for process `pid`, opened once per process (`None`
    /// when it cannot be opened). A descriptor inherited from a parent stays open, unused: a
    /// thread may still be reading it.
    fn statm_fd(pid: i32) -> Option<i32> {
        use std::os::fd::{FromRawFd, IntoRawFd};
        let slot = STATM.load(Relaxed);
        let fd = match statm_of(slot, pid) {
            Some(fd) => fd,
            None => {
                let raw = match rustix::fs::open(
                    c"/proc/self/statm",
                    rustix::fs::OFlags::RDONLY | rustix::fs::OFlags::CLOEXEC,
                    rustix::fs::Mode::empty(),
                ) {
                    Ok(owned) => owned.into_raw_fd(),
                    Err(_) => -2,
                };
                match STATM.compare_exchange(slot, statm_slot(pid, raw), Relaxed, Relaxed) {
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
        let fd = statm_fd(pid as i32)?;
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

    /// An idle block: a whole mapping of this allocator, and when it went idle.
    #[derive(Clone, Copy, Debug, PartialEq, Eq)]
    pub(super) struct Idle {
        pub(super) base: usize,
        pub(super) len: usize,
        seq: u64,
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
        /// The most resident bytes the run has held outside the idle list (statm, idle blocks
        /// counted whole).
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
        // SAFETY: [base, base + len) is a whole mapping (or a page-aligned tail of one) that this
        // allocator made and that nothing uses any more.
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

    /// The mapping `[base, base + old)` of this allocator grown to `new` bytes (it may move;
    /// null when the kernel refuses, the old mapping then unchanged).
    fn grow(base: usize, old: usize, new: usize) -> *mut u8 {
        // SAFETY: [base, base + old) is a whole mapping of this allocator that the caller owns.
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
            block
        }

        /// Puts a freed block on the idle list; `false` when the list could not grow (the
        /// caller unmaps the block then).
        pub(super) fn push(&mut self, base: usize, len: usize) -> bool {
            if self.n == self.cap && !self.grow_list() {
                return false;
            }
            self.seq += 1;
            let block = Idle {
                base,
                len,
                seq: self.seq,
            };
            self.set(self.n, block);
            self.n += 1;
            self.idle_bytes += len;
            true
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

        /// The oldest idle block.
        fn oldest(&self) -> usize {
            let mut k = 0;
            for i in 1..self.n {
                if self.slot(i).seq < self.slot(k).seq {
                    k = i;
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

        /// The closest idle block to a request of `len` bytes, taken off the list, if there is one.
        pub(super) fn take(&mut self, len: usize) -> Option<Idle> {
            self.pick(len).map(|i| self.remove(i))
        }

        /// A large block of `len` bytes went live (after it was mapped).
        pub(super) fn went_live(&mut self, len: usize) {
            self.live += len;
            self.hw = self.hw.max(self.live);
        }

        /// The capacity bound: moves idle blocks to `ev` (the oldest first) while live and idle
        /// bytes exceed the high water of live bytes; `false` when `ev` filled before that held.
        pub(super) fn trim(&mut self, ev: &mut Evict) -> bool {
            while self.live + self.idle_bytes > self.hw && self.n > 0 {
                if ev.full() {
                    return false;
                }
                let k = self.oldest();
                let block = self.remove(k);
                ev.push((block.base, block.len));
            }
            true
        }

        /// The resident bound, given the process's resident bytes `rss` and the bytes `add` the
        /// event is about to make resident: raises `h`, then moves idle blocks to `ev` (the oldest
        /// first) while `rss + add` exceeds it; `false` when nothing had to go.
        pub(super) fn rss_bound(&mut self, rss: usize, add: usize, ev: &mut Evict) -> bool {
            self.h = self.h.max(rss.saturating_sub(self.idle_bytes));
            let want = rss.saturating_add(add);
            if self.n == 0 || want <= self.h {
                return false;
            }
            let mut excess = want - self.h;
            while excess > 0 && self.n > 0 && !ev.full() {
                let k = self.oldest();
                let block = self.remove(k);
                excess = excess.saturating_sub(block.len);
                ev.push((block.base, block.len));
            }
            true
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

    /// The resident bound on the process's list, `add` bytes about to be made resident; read
    /// again after each batch unmapped.
    fn rss_trim(pid: u32, add: usize) {
        loop {
            let Some(rss) = rss_bytes(pid) else { return };
            let mut ev = Evict::new();
            if !STATE.lock(pid).rss_bound(rss, add, &mut ev) {
                return;
            }
            ev.run();
        }
    }

    /// Hands the pages of `[base, base + len)`, a private anonymous mapping of this allocator that
    /// the caller owns, back to the kernel: they read zero after it, and are resident only once
    /// touched again. Where the kernel refuses (locked pages), the first `used` bytes are written
    /// zero instead.
    fn clear(base: usize, len: usize, used: usize) {
        // SAFETY: a mapping of this allocator that no one else uses; MADV_DONTNEED on private
        // anonymous memory leaves zero-fill pages.
        let dropped = unsafe {
            rustix::mm::madvise(
                base as *mut std::ffi::c_void,
                len,
                rustix::mm::Advice::LinuxDontNeed,
            )
        };
        if dropped.is_err() {
            // SAFETY: `used <= len` bytes of the same mapping.
            unsafe { std::ptr::write_bytes(base as *mut u8, 0, used) };
        }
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
        let (p, add) = match taken {
            None => (fresh(len), len),
            Some(block) => {
                if block.len > len {
                    unmap(block.base + len, block.len - len);
                }
                let kept = block.len.min(len);
                if zero {
                    // the kept bytes hold what the last user wrote; the bytes past them are new
                    // pages (zero)
                    clear(block.base, kept, kept.min(size));
                }
                let reused = if zero { 0 } else { kept };
                if block.len < len {
                    let q = grow(block.base, block.len, len);
                    if q.is_null() {
                        unmap(block.base, block.len);
                        // a fresh mapping reads zero already
                        (fresh(len), len)
                    } else {
                        (q, len - reused)
                    }
                } else {
                    (block.base as *mut u8, len - reused)
                }
            }
        };
        if p.is_null() {
            rss_trim(pid, 0);
            return p;
        }
        if !MAPPED.load(Relaxed) {
            MAPPED.store(true, Relaxed);
        }
        STATE.lock(pid).went_live(len);
        trim_all(pid);
        rss_trim(pid, add);
        p
    }

    /// Frees a large block of `size` bytes: it goes to the idle list.
    #[cold]
    #[inline(never)]
    pub(super) unsafe fn free(p: *mut u8, size: usize) {
        let len = round(size).expect("a live block's length");
        let pid = pid();
        let kept = {
            let mut st = STATE.lock(pid);
            // saturating: a block a forked child inherited from its parent is not in the child's
            // count when its lock started an empty list
            st.live = st.live.saturating_sub(len);
            st.push(p as usize, len)
        };
        if !kept {
            unmap(p as usize, len);
        }
        rss_trim(pid, 0);
    }

    /// A large block of `old` bytes resized to `new` bytes (both large), null when the kernel
    /// refuses (the old block then unchanged).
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
        if nl < ol {
            unmap(p as usize + nl, ol - nl);
            {
                let mut st = STATE.lock(pid);
                st.live = st.live.saturating_sub(ol - nl);
            }
            rss_trim(pid, 0);
            return p;
        }
        let q = grow(p as usize, ol, nl);
        if q.is_null() {
            return q;
        }
        STATE.lock(pid).went_live(nl - ol);
        trim_all(pid);
        // the grown tail is about to be touched
        rss_trim(pid, nl - ol);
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

/// No NCBI counterpart: whether LOSAT's allocator maps a block of `size` bytes aligned to `align`
/// itself, so that a freed one goes to its idle list, whose bounds hold it: `false` where `System`
/// holds every block, and in a process whose global allocator is not `LosatAlloc` (the crate's
/// unit tests, a program of the library that keeps its own).
pub(crate) fn x_alloc_maps(size: usize, align: usize) -> bool {
    #[cfg(all(target_os = "linux", target_env = "gnu", target_pointer_width = "64"))]
    return owned(size, align) && large::MAPPED.load(std::sync::atomic::Ordering::Relaxed);
    #[cfg(not(all(target_os = "linux", target_env = "gnu", target_pointer_width = "64")))]
    {
        let _ = (size, align);
        false
    }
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

/// A request of `LARGE` bytes or more (`zero`: zeroed): `large`'s block when `owned` says so, else
/// `System`'s.
// The GlobalAlloc methods are inlined at every allocation site (fat LTO); with the whole rule there
// (`owned`, whose `large::ready` reads the page size and asks the kernel at first use) the release
// binary's code was 3.7 MB (9 %) larger than with `System` alone: `large::ready` at each of 35,510
// sites. So a method tests the size only and calls the rest of the rule here, out of line.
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

/// `realloc` where the old or the new size is `LARGE` bytes or more.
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

// SAFETY: every block is either System's (and freed or resized by System, by the same rule of size
// and alignment that chose it) or a mapping of `large`, whose length is the request's rounded up to
// whole pages (pages are 4 KiB or more, so a mapping's base meets any alignment up to 4 KiB). A
// block below `LARGE` bytes is never `large`'s (`owned`), so each method decides the rest out of
// line (`alloc_big`, `dealloc_big`, `realloc_big`).
unsafe impl GlobalAlloc for LosatAlloc {
    #[inline]
    unsafe fn alloc(&self, layout: Layout) -> *mut u8 {
        #[cfg(all(target_os = "linux", target_env = "gnu", target_pointer_width = "64"))]
        if layout.size() >= large::LARGE {
            // SAFETY: the caller's layout, of a nonzero size.
            return unsafe { alloc_big(layout, false) };
        }
        // SAFETY: the caller's layout, as `GlobalAlloc::alloc` asks.
        unsafe { System.alloc(layout) }
    }

    #[inline]
    unsafe fn alloc_zeroed(&self, layout: Layout) -> *mut u8 {
        #[cfg(all(target_os = "linux", target_env = "gnu", target_pointer_width = "64"))]
        if layout.size() >= large::LARGE {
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
        if layout.size().max(new_size) >= large::LARGE {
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
