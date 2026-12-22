//! The global allocator of the `losat` binary (`src/main.rs`) and of the Python module
//! (`python/src/lib.rs`).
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
//! clears the bytes the last user had).
//!
//! The idle list's bounds come from the run itself, no number of LOSAT's:
//! - capacity: the bytes of live and idle large blocks together never exceed the most bytes of live
//!   large blocks the run has held (`hw`);
//! - resident: at each large-block event the process's resident bytes (`/proc/self/statm`), plus
//!   the bytes the event is about to add (a fresh map, a taken block's grown tail, a grown
//!   `realloc`), must not exceed the most resident bytes the run has held outside the idle list
//!   (`h`); while they do, the oldest idle blocks are unmapped (a taken block before it is
//!   cleared). Idle blocks so never hold pages the run's own peak did not need. Without
//!   `/proc/self/statm` only the capacity bound holds.
//! - the idle list goes back to the kernel when a search's workers finish
//!   (`utils::threading::with_search_pool`), so that one search's blocks do not stay for the next
//!   program part.
//!
//! Smaller blocks, and blocks aligned past the smallest page, are `System`'s. Every other target
//! (macOS, Windows, musl, Wasm, 32-bit) uses `System` for everything.

use std::alloc::{GlobalAlloc, Layout, System};

/// No NCBI counterpart: the global allocator of the `losat` binary (`src/main.rs`).
pub struct LosatAlloc;

#[cfg(all(target_os = "linux", target_env = "gnu", target_pointer_width = "64"))]
mod large {
    use std::sync::atomic::{AtomicU64, Ordering::Relaxed};
    use std::sync::Mutex;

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

    /// The descriptor of `/proc/self/statm`, opened once per process (`None` when it cannot be
    /// opened). A descriptor inherited from a parent stays open, unused: a thread may still be
    /// reading it.
    fn statm_fd() -> Option<i32> {
        use std::os::fd::{FromRawFd, IntoRawFd};
        let pid = rustix::process::getpid().as_raw_nonzero().get();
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

    /// The process's resident bytes now (statm's second field), `None` when unreadable.
    fn rss_bytes() -> Option<usize> {
        let fd = statm_fd()?;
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

    static STATE: Mutex<State> = Mutex::new(State::new());

    fn lock() -> std::sync::MutexGuard<'static, State> {
        STATE
            .lock()
            .unwrap_or_else(std::sync::PoisonError::into_inner)
    }

    pub(super) fn page() -> usize {
        rustix::param::page_size()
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
            self.n -= 1;
            if i != self.n {
                let last = self.slot(self.n);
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

        /// A large block of `len` bytes goes live: the closest idle block if there is one.
        pub(super) fn take(&mut self, len: usize) -> Option<Idle> {
            let taken = self.pick(len).map(|i| self.remove(i));
            self.live += len;
            self.hw = self.hw.max(self.live);
            taken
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
    fn trim_all() {
        loop {
            let mut ev = Evict::new();
            let done = lock().trim(&mut ev);
            ev.run();
            if done {
                return;
            }
        }
    }

    /// The resident bound on the process's list, `add` bytes about to be made resident; read
    /// again after each batch unmapped.
    fn rss_trim(add: usize) {
        loop {
            let Some(rss) = rss_bytes() else { return };
            let mut ev = Evict::new();
            if !lock().rss_bound(rss, add, &mut ev) {
                return;
            }
            ev.run();
        }
    }

    /// A large block of `size` bytes (cleared when `zero`), null when the kernel refuses.
    // Out of line, so that each GlobalAlloc method stays a size test and a call.
    #[cold]
    #[inline(never)]
    pub(super) unsafe fn alloc(size: usize, zero: bool) -> *mut u8 {
        let Some(len) = round(size) else {
            return std::ptr::null_mut();
        };
        let taken = lock().take(len);
        trim_all();
        let (p, add) = match taken {
            None => (fresh(len), len),
            Some(block) => {
                if block.len > len {
                    unmap(block.base + len, block.len - len);
                }
                let p = if block.len < len {
                    let q = grow(block.base, block.len, len);
                    if q.is_null() {
                        unmap(block.base, block.len);
                        fresh(len)
                    } else {
                        q
                    }
                } else {
                    block.base as *mut u8
                };
                if !p.is_null() {
                    // the pages past the old block's length are new, and about to be touched
                    rss_trim(len - block.len.min(len));
                    if zero {
                        // the bytes past the old block's length are new pages (zero); the old
                        // block's own bytes hold what its last user wrote
                        // SAFETY: `p` is a block of `len >= size` bytes that this call owns.
                        unsafe { std::ptr::write_bytes(p, 0, block.len.min(size)) };
                    }
                    return p;
                }
                (p, 0)
            }
        };
        if p.is_null() {
            lock().live -= len;
            rss_trim(0);
        } else {
            rss_trim(add);
        }
        p
    }

    /// Frees a large block of `size` bytes: it goes to the idle list.
    // Out of line, so that each GlobalAlloc method stays a size test and a call.
    #[cold]
    #[inline(never)]
    pub(super) unsafe fn free(p: *mut u8, size: usize) {
        let len = round(size).expect("a live block's length");
        let kept = {
            let mut st = lock();
            st.live -= len;
            st.push(p as usize, len)
        };
        if !kept {
            unmap(p as usize, len);
        }
        rss_trim(0);
    }

    /// A large block of `old` bytes resized to `new` bytes (both large), null when the kernel
    /// refuses (the old block then unchanged).
    // Out of line, so that each GlobalAlloc method stays a size test and a call.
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
        if nl < ol {
            unmap(p as usize + nl, ol - nl);
            lock().live -= ol - nl;
            rss_trim(0);
            return p;
        }
        let q = grow(p as usize, ol, nl);
        if q.is_null() {
            return q;
        }
        {
            let mut st = lock();
            st.live += nl - ol;
            st.hw = st.hw.max(st.live);
        }
        trim_all();
        // the grown tail is about to be touched
        rss_trim(nl - ol);
        q
    }

    /// Hands every idle block back to the kernel.
    #[cold]
    #[inline(never)]
    pub(super) fn release_idle() {
        loop {
            let mut ev = Evict::new();
            let more = {
                let mut st = lock();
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
    size >= large::LARGE && align <= 4096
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

// SAFETY: every block is either System's (and freed or resized by System, by the same rule of size
// and alignment that chose it) or a mapping of `large`, whose length is the request's rounded up to
// whole pages (pages are 4 KiB or more, so a mapping's base meets any alignment up to 4 KiB).
unsafe impl GlobalAlloc for LosatAlloc {
    #[inline]
    unsafe fn alloc(&self, layout: Layout) -> *mut u8 {
        #[cfg(all(target_os = "linux", target_env = "gnu", target_pointer_width = "64"))]
        if owned(layout.size(), layout.align()) {
            // SAFETY: a request of a nonzero size.
            return unsafe { large::alloc(layout.size(), false) };
        }
        // SAFETY: the caller's layout, as `GlobalAlloc::alloc` asks.
        unsafe { System.alloc(layout) }
    }

    #[inline]
    unsafe fn alloc_zeroed(&self, layout: Layout) -> *mut u8 {
        #[cfg(all(target_os = "linux", target_env = "gnu", target_pointer_width = "64"))]
        if owned(layout.size(), layout.align()) {
            // SAFETY: a request of a nonzero size.
            return unsafe { large::alloc(layout.size(), true) };
        }
        // SAFETY: the caller's layout.
        unsafe { System.alloc_zeroed(layout) }
    }

    #[inline]
    unsafe fn dealloc(&self, ptr: *mut u8, layout: Layout) {
        #[cfg(all(target_os = "linux", target_env = "gnu", target_pointer_width = "64"))]
        if owned(layout.size(), layout.align()) {
            // SAFETY: `ptr` came from `large::alloc` with this size (same rule).
            return unsafe { large::free(ptr, layout.size()) };
        }
        // SAFETY: `ptr` came from System with this layout.
        unsafe { System.dealloc(ptr, layout) }
    }

    #[inline]
    unsafe fn realloc(&self, ptr: *mut u8, layout: Layout, new_size: usize) -> *mut u8 {
        #[cfg(all(target_os = "linux", target_env = "gnu", target_pointer_width = "64"))]
        {
            let align = layout.align();
            match (owned(layout.size(), align), owned(new_size, align)) {
                (false, false) => {}
                // SAFETY: `ptr` is `large`'s block of `layout.size()` bytes.
                (true, true) => return unsafe { large::realloc(ptr, layout.size(), new_size) },
                // SAFETY: `ptr` is System's with `layout`; `new_size` is nonzero.
                (false, true) => return unsafe { realloc_up(ptr, layout, new_size) },
                // SAFETY: `ptr` is `large`'s block of `layout.size()` bytes.
                (true, false) => return unsafe { realloc_down(ptr, layout, new_size) },
            }
        }
        // SAFETY: `ptr` is System's with `layout`.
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
