//! PROTOTYPE (line RG-X TBX-SUBJ16-MEM, TBS-FIX-1, 2026-12-22): LOSAT's global allocator.
//!
//! No NCBI counterpart: where LOSAT's blocks live; no value NCBI computes changes.
//!
//! On 64-bit Linux with glibc, a block of at least `LARGE` bytes (glibc's own smallest mmap
//! threshold, 128 KiB) is mapped by LOSAT itself (rustix `mmap_anonymous`, `mremap`, `munmap`), so
//! glibc never frees a mapped block: its dynamic mmap threshold never rises, and its per-thread
//! arenas hold only small blocks. A freed large block goes to one idle list shared by every thread,
//! from which the next large request of any thread takes the closest block (its resident pages are
//! not faulted again; a longer block gives back its tail, a shorter one grows by `mremap`). The idle
//! list's bound comes from the run itself: the bytes of live and idle large blocks together never
//! exceed the most bytes of live large blocks the run has held (`hw`), so idle blocks never raise
//! the run's peak above what its live blocks reached. Smaller blocks, and blocks aligned past a
//! page, are `System`'s. Every other target uses `System` for everything.
//!
//! Probe modes (`LOSAT_PALLOC`, read at the first large request; prototype only): `sys` gives
//! every block to `System` and keeps the pads of `utils::x_mapped` (= dev), `unmap` maps large
//! blocks and unmaps them when freed (= a fixed mmap threshold), `hw` (default) is the form above,
//! `hwpads` is `hw` with the pads kept. `LOSAT_PALLOC_STATS` prints the counters at the end.
//! TBS-FIX-2 arms: `LOSAT_PALLOC_ZERO=drop` gives a reused block asked for zeroed back to the
//! kernel (`madvise(DONTNEED)`, zero pages on touch, as a fresh map) instead of clearing it;
//! `LOSAT_PALLOC_BOUND=rss` keeps idle blocks only in the headroom below the run's own high water
//! of resident bytes outside the idle list (`/proc/self/statm` read at each large-block event).

use std::alloc::{GlobalAlloc, Layout, System};

/// The global allocator of the `losat` binary (`src/main.rs`).
pub struct LosatAlloc;

#[cfg(all(target_os = "linux", target_env = "gnu", target_pointer_width = "64"))]
mod large {
    use std::sync::atomic::{AtomicU8, AtomicUsize, Ordering::Relaxed};
    use std::sync::Mutex;

    /// glibc's smallest dynamic mmap threshold (DEFAULT_MMAP_THRESHOLD_MIN on 64-bit, also its
    /// default M_MMAP_THRESHOLD): a request of this size or more is LOSAT's.
    pub(super) const LARGE: usize = 128 << 10;

    pub(super) const M_SYS: u8 = 1;
    pub(super) const M_UNMAP: u8 = 2;
    pub(super) const M_HW: u8 = 3;
    pub(super) const M_HWPADS: u8 = 4;
    static MODE: AtomicU8 = AtomicU8::new(0);

    #[inline]
    pub(super) fn mode() -> u8 {
        let m = MODE.load(Relaxed);
        if m != 0 {
            return m;
        }
        mode_init()
    }

    // TBS-FIX-3: the first read of the probe mode, out of line (cold).
    #[cold]
    #[inline(never)]
    fn mode_init() -> u8 {
        let v = std::env::var_os("LOSAT_PALLOC");
        let m = match v.as_ref().and_then(|s| s.to_str()) {
            Some("sys") => M_SYS,
            Some("unmap") => M_UNMAP,
            Some("hwpads") => M_HWPADS,
            _ => M_HW,
        };
        MODE.store(m, Relaxed);
        m
    }

    static ZDROP: AtomicU8 = AtomicU8::new(0);
    static BRSS: AtomicU8 = AtomicU8::new(0);

    fn flag(cell: &AtomicU8, var: &str, on: &str) -> bool {
        let m = cell.load(Relaxed);
        if m != 0 {
            return m == 2;
        }
        let v = std::env::var_os(var);
        let yes = v.as_ref().and_then(|s| s.to_str()) == Some(on);
        cell.store(if yes { 2 } else { 1 }, Relaxed);
        yes
    }
    fn zero_drop() -> bool {
        flag(&ZDROP, "LOSAT_PALLOC_ZERO", "drop")
    }
    fn bound_rss() -> bool {
        flag(&BRSS, "LOSAT_PALLOC_BOUND", "rss")
    }

    /// TBS-FIX-5 arm A4 `LOSAT_PALLOC_ADD=grow|res` (with `BOUND=rss`): at each large-block event
    /// the pages the event is about to add are counted on top of statm before the resident bound
    /// compares, so idle blocks go before those pages are touched. `grow`: a grown take's new tail
    /// and a realloc grow (a fresh map whole); `res`: as `grow`, and a taken block's pages that are
    /// not resident (`/proc/self/pagemap`), which its new user may touch first.
    pub(super) const ADD_GROW: u8 = 1;
    pub(super) const ADD_RES: u8 = 2;
    static ADDM: AtomicU8 = AtomicU8::new(0);
    fn add_mode() -> u8 {
        let m = ADDM.load(Relaxed);
        if m != 0 {
            return m & 3;
        }
        let v = std::env::var_os("LOSAT_PALLOC_ADD");
        let b = match v.as_ref().and_then(|s| s.to_str()) {
            Some("grow") => ADD_GROW,
            Some("res") => ADD_RES,
            _ => 0,
        };
        ADDM.store(b | 4, Relaxed);
        b
    }
    /// TBS-FIX-5 diagnostic arm `LOSAT_PALLOC_TAKE=drop`: a taken block's old pages go back to
    /// the kernel (`madvise(DONTNEED)`) before its new user gets it: the residency of a fresh map
    /// with the VMA reused (measures what reuse carries over; not a form).
    static TDROP: AtomicU8 = AtomicU8::new(0);
    fn take_drop() -> bool {
        flag(&TDROP, "LOSAT_PALLOC_TAKE", "drop")
    }

    /// `/proc/self/statm`, opened once (-1 = not yet, -2 = unavailable).
    static STATM: std::sync::atomic::AtomicI32 = std::sync::atomic::AtomicI32::new(-1);
    /// `/proc/self/pagemap` (arm `ADD=res`), opened once.
    static PAGEMAP: std::sync::atomic::AtomicI32 = std::sync::atomic::AtomicI32::new(-1);

    /// A `/proc/self` file's descriptor, opened once (`None` when it cannot be opened).
    fn proc_fd(cell: &std::sync::atomic::AtomicI32, path: &std::ffi::CStr) -> Option<i32> {
        use std::os::fd::{FromRawFd, IntoRawFd};
        let mut fd = cell.load(Relaxed);
        if fd == -1 {
            match rustix::fs::open(
                path,
                rustix::fs::OFlags::RDONLY | rustix::fs::OFlags::CLOEXEC,
                rustix::fs::Mode::empty(),
            ) {
                Ok(o) => {
                    let raw = o.into_raw_fd();
                    match cell.compare_exchange(-1, raw, Relaxed, Relaxed) {
                        Ok(_) => fd = raw,
                        Err(cur) => {
                            // SAFETY: `raw` is the descriptor just opened here, owned by no one else.
                            drop(unsafe { std::os::fd::OwnedFd::from_raw_fd(raw) });
                            fd = cur;
                        }
                    }
                }
                Err(_) => {
                    cell.store(-2, Relaxed);
                    return None;
                }
            }
        }
        (fd >= 0).then_some(fd)
    }

    /// Bytes of `[base, base + len)` (page-aligned, this allocator's mapping) whose pages are not
    /// resident (pagemap bit 63 clear: never touched, dropped or swapped); 0 when unreadable.
    fn nonresident(base: usize, len: usize) -> usize {
        let Some(fd) = proc_fd(&PAGEMAP, c"/proc/self/pagemap") else {
            return 0;
        };
        // SAFETY: `fd` is the pagemap descriptor, open for the rest of the process.
        let b = unsafe { std::os::fd::BorrowedFd::borrow_raw(fd) };
        let p = page();
        let (mut at, end) = (base / p, (base + len) / p);
        let mut buf = [0u8; 4096];
        let mut miss = 0usize;
        while at < end {
            let k = (end - at).min(buf.len() / 8);
            let Ok(n) = rustix::io::pread(b, &mut buf[..k * 8], (at * 8) as u64) else {
                return 0;
            };
            let got = n / 8;
            if got == 0 {
                return 0;
            }
            for e in buf[..got * 8].chunks_exact(8) {
                let v = u64::from_ne_bytes([e[0], e[1], e[2], e[3], e[4], e[5], e[6], e[7]]);
                if v >> 63 == 0 {
                    miss += 1;
                }
            }
            at += got;
        }
        ST_PMREAD.fetch_add(1, Relaxed);
        miss * p
    }

    /// The process's resident bytes now (statm's second field), `None` when unreadable.
    fn rss_bytes() -> Option<usize> {
        let fd = proc_fd(&STATM, c"/proc/self/statm")?;
        // SAFETY: `fd` is the statm descriptor, open for the rest of the process.
        let b = unsafe { std::os::fd::BorrowedFd::borrow_raw(fd) };
        let mut buf = [0u8; 160];
        let n = rustix::io::pread(b, &mut buf[..], 0).ok()?;
        let mut it = buf[..n].split(|&c| c == b' ');
        it.next()?;
        let f = it.next()?;
        let mut pages = 0usize;
        for &c in f {
            if !c.is_ascii_digit() {
                return None;
            }
            pages = pages * 10 + (c - b'0') as usize;
        }
        ST_RSSREAD.fetch_add(1, Relaxed);
        Some(pages * page())
    }

    /// `LOSAT_PALLOC_BOUND=rss`: the resident bytes outside the idle list (estimated low: idle
    /// blocks are counted whole) set a high water `h`; while the process holds more than `h`, the
    /// idle list holds memory the run never needed without it, so its oldest blocks are unmapped.
    /// `add` (arm A4): the bytes the event is about to make resident, counted on top of statm
    /// before the compare (the high water itself comes from statm alone).
    fn rss_trim(add: usize) {
        if !bound_rss() || mode() == M_UNMAP {
            return;
        }
        if add != 0 {
            ST_ADD_BYTES.fetch_add(add, Relaxed);
        }
        loop {
            let Some(r) = rss_bytes() else { return };
            let mut ev = Evict::new();
            {
                let mut st = lock();
                if r > st.rmax {
                    st.rmax = r;
                    st.idle_at_rmax = st.idle_bytes;
                }
                let nonidle = r.saturating_sub(st.idle_bytes);
                if nonidle > st.h {
                    st.h = nonidle;
                }
                let want = r.saturating_add(add);
                if st.n == 0 || want <= st.h {
                    return;
                }
                let mut excess = want - st.h;
                while excess > 0 && st.n > 0 && !ev.full() {
                    let k = st.oldest();
                    let b = st.remove(k);
                    excess = excess.saturating_sub(b.len);
                    ev.push((b.base, b.len));
                }
            }
            ST_RSSEVICT.fetch_add(ev.n, Relaxed);
            ev.run();
        }
    }

    #[derive(Clone, Copy)]
    struct Idle {
        base: usize,
        len: usize,
        seq: u64,
    }

    const SLOTS: usize = 8192;

    struct State {
        live: usize,
        hw: usize,
        idle_bytes: usize,
        n: usize,
        seq: u64,
        h: usize,
        rmax: usize,
        idle_at_rmax: usize,
        idle: [Idle; SLOTS],
    }

    static STATE: Mutex<State> = Mutex::new(State {
        live: 0,
        hw: 0,
        idle_bytes: 0,
        n: 0,
        seq: 0,
        h: 0,
        rmax: 0,
        idle_at_rmax: 0,
        idle: [Idle {
            base: 0,
            len: 0,
            seq: 0,
        }; SLOTS],
    });

    pub(super) static ST_MAP: AtomicUsize = AtomicUsize::new(0);
    pub(super) static ST_UNMAP: AtomicUsize = AtomicUsize::new(0);
    pub(super) static ST_REUSE: AtomicUsize = AtomicUsize::new(0);
    pub(super) static ST_TAIL: AtomicUsize = AtomicUsize::new(0);
    pub(super) static ST_GROWTAKE: AtomicUsize = AtomicUsize::new(0);
    pub(super) static ST_REMAP: AtomicUsize = AtomicUsize::new(0);
    pub(super) static ST_SHRINK: AtomicUsize = AtomicUsize::new(0);
    pub(super) static ST_EVICT: AtomicUsize = AtomicUsize::new(0);
    pub(super) static ST_FULL: AtomicUsize = AtomicUsize::new(0);
    pub(super) static ST_ZERO: AtomicUsize = AtomicUsize::new(0);
    pub(super) static ST_ZERO_BYTES: AtomicUsize = AtomicUsize::new(0);
    pub(super) static ST_MAXN: AtomicUsize = AtomicUsize::new(0);
    pub(super) static ST_SCAN: AtomicUsize = AtomicUsize::new(0);
    pub(super) static ST_ZDROP: AtomicUsize = AtomicUsize::new(0);
    pub(super) static ST_RSSREAD: AtomicUsize = AtomicUsize::new(0);
    pub(super) static ST_RSSEVICT: AtomicUsize = AtomicUsize::new(0);
    pub(super) static ST_REL: AtomicUsize = AtomicUsize::new(0);
    pub(super) static ST_REL_BYTES: AtomicUsize = AtomicUsize::new(0);
    pub(super) static ST_ADD_BYTES: AtomicUsize = AtomicUsize::new(0);
    pub(super) static ST_PMREAD: AtomicUsize = AtomicUsize::new(0);
    pub(super) static ST_TDROP: AtomicUsize = AtomicUsize::new(0);

    /// TBS-FIX-3 arm `LOSAT_PALLOC_REL=start|end|both`: bit 1 = when a search's workers start,
    /// bit 2 = when they finish (`utils::threading::with_search_pool`).
    static REL: AtomicU8 = AtomicU8::new(0);
    pub(super) fn rel_bits() -> u8 {
        let m = REL.load(Relaxed);
        if m != 0 {
            return m & 3;
        }
        let v = std::env::var_os("LOSAT_PALLOC_REL");
        let b = match v.as_ref().and_then(|s| s.to_str()) {
            Some("start") => 1,
            Some("end") => 2,
            Some("both") => 3,
            _ => 0,
        };
        REL.store(b | 4, Relaxed);
        b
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
                    let k = st.n - 1;
                    let b = st.remove(k);
                    ST_REL_BYTES.fetch_add(b.len, Relaxed);
                    ev.push((b.base, b.len));
                }
                st.n > 0
            };
            ST_REL.fetch_add(ev.n, Relaxed);
            ev.run();
            if !more {
                return;
            }
        }
    }

    fn lock() -> std::sync::MutexGuard<'static, State> {
        STATE.lock().unwrap_or_else(|e| e.into_inner())
    }

    fn page() -> usize {
        rustix::param::page_size()
    }

    fn round(size: usize) -> Option<usize> {
        let p = page();
        size.checked_add(p - 1).map(|s| s & !(p - 1))
    }

    /// Blocks to unmap once the lock is released.
    struct Evict {
        list: [(usize, usize); 32],
        n: usize,
    }

    impl Evict {
        fn new() -> Self {
            Evict {
                list: [(0, 0); 32],
                n: 0,
            }
        }
        fn full(&self) -> bool {
            self.n == self.list.len()
        }
        fn push(&mut self, b: (usize, usize)) {
            self.list[self.n] = b;
            self.n += 1;
        }
        fn run(&mut self) {
            for &(base, len) in &self.list[..self.n] {
                unmap(base, len);
                ST_EVICT.fetch_add(1, Relaxed);
            }
            self.n = 0;
        }
    }

    fn unmap(base: usize, len: usize) {
        // SAFETY: [base, base + len) is a whole mapping (or a page-aligned tail of one) that this
        // allocator made and that nothing uses any more.
        let _ = unsafe { rustix::mm::munmap(base as *mut std::ffi::c_void, len) };
    }

    impl State {
        fn remove(&mut self, i: usize) -> Idle {
            let b = self.idle[i];
            self.n -= 1;
            self.idle[i] = self.idle[self.n];
            self.idle_bytes -= b.len;
            b
        }
        fn oldest(&self) -> usize {
            let mut k = 0;
            for i in 1..self.n {
                if self.idle[i].seq < self.idle[k].seq {
                    k = i;
                }
            }
            k
        }
        /// The idle block closest to `len`: the shortest at least `len` long, else the longest.
        fn pick(&self, len: usize) -> Option<usize> {
            let mut fit: Option<usize> = None;
            let mut short: Option<usize> = None;
            for i in 0..self.n {
                let l = self.idle[i].len;
                if l >= len {
                    if fit.is_none_or(|k| l < self.idle[k].len) {
                        fit = Some(i);
                        if l == len {
                            break;
                        }
                    }
                } else if short.is_none_or(|k| l > self.idle[k].len) {
                    short = Some(i);
                }
            }
            ST_SCAN.fetch_add(self.n, Relaxed);
            fit.or(short)
        }
        /// Moves idle blocks to `ev` (the oldest first) while live and idle bytes exceed the
        /// high water of live bytes; `false` when `ev` filled before that held.
        fn trim(&mut self, ev: &mut Evict) -> bool {
            while self.live + self.idle_bytes > self.hw && self.n > 0 {
                if ev.full() {
                    return false;
                }
                let k = self.oldest();
                let b = self.remove(k);
                ev.push((b.base, b.len));
            }
            true
        }
    }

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
            Ok(p) => {
                ST_MAP.fetch_add(1, Relaxed);
                p.cast()
            }
            Err(_) => std::ptr::null_mut(),
        }
    }

    // TBS-FIX-3: out of line, so each GlobalAlloc method stays a size test and a call.
    #[cold]
    #[inline(never)]
    pub(super) unsafe fn alloc(size: usize, zero: bool) -> *mut u8 {
        let Some(len) = round(size) else {
            return std::ptr::null_mut();
        };
        let m = mode();
        let taken = {
            let mut st = lock();
            let taken = if m == M_UNMAP {
                None
            } else {
                st.pick(len).map(|i| st.remove(i))
            };
            st.live += len;
            if st.live > st.hw {
                st.hw = st.live;
            }
            taken
        };
        trim_all();
        // TBS-FIX-5: arm A4 counts what this take is about to add and trims before the clear
        let am = if bound_rss() { add_mode() } else { 0 };
        let mut add = 0usize;
        let mut trimmed = false;
        let p = match taken {
            None => {
                add = len;
                fresh(len)
            }
            Some(b) => {
                ST_REUSE.fetch_add(1, Relaxed);
                if b.len > len {
                    unmap(b.base + len, b.len - len);
                    ST_TAIL.fetch_add(1, Relaxed);
                }
                let p = if b.len < len {
                    ST_GROWTAKE.fetch_add(1, Relaxed);
                    // SAFETY: the block is this allocator's whole mapping, taken from the idle
                    // list, which nothing else holds.
                    match unsafe {
                        rustix::mm::mremap(
                            b.base as *mut std::ffi::c_void,
                            b.len,
                            len,
                            rustix::mm::MremapFlags::MAYMOVE,
                        )
                    } {
                        Ok(q) => q.cast::<u8>(),
                        Err(_) => {
                            unmap(b.base, b.len);
                            fresh(len)
                        }
                    }
                } else {
                    b.base as *mut u8
                };
                let mut tdropped = false;
                if !p.is_null() {
                    // the old block's pages in the new block (whole pages: both lengths are)
                    let oldp = b.len.min(len);
                    if take_drop() {
                        // SAFETY: [p, p + oldp) lies in this call's own private anonymous mapping
                        // of `len` bytes (p is its page-aligned base); DONTNEED makes those pages
                        // read as zero on the next touch, as a fresh map's.
                        tdropped = unsafe {
                            rustix::mm::madvise(p.cast(), oldp, rustix::mm::Advice::LinuxDontNeed)
                        }
                        .is_ok();
                        if tdropped {
                            ST_TDROP.fetch_add(1, Relaxed);
                        }
                    }
                    if am != 0 {
                        add = if am == ADD_RES {
                            nonresident(p as usize, len)
                        } else {
                            len - oldp
                        };
                        rss_trim(add);
                        trimmed = true;
                    }
                }
                if zero && !p.is_null() && !tdropped {
                    // the bytes past the old block's length are new pages (zero); the old
                    // block's own bytes hold what its last user wrote
                    let old = b.len.min(size);
                    ST_ZERO.fetch_add(1, Relaxed);
                    ST_ZERO_BYTES.fetch_add(old, Relaxed);
                    let dropped = zero_drop() && {
                        let pl = round(old).unwrap_or(len).min(len);
                        // SAFETY: [p, p + pl) lies in this call's own private anonymous mapping
                        // of `len` bytes (p is its page-aligned base); DONTNEED makes those pages
                        // read as zero on the next touch.
                        unsafe {
                            rustix::mm::madvise(p.cast(), pl, rustix::mm::Advice::LinuxDontNeed)
                        }
                        .is_ok()
                    };
                    if dropped {
                        ST_ZDROP.fetch_add(1, Relaxed);
                    } else {
                        // SAFETY: `p` is a block of at least `len >= old` bytes that this call owns.
                        unsafe { std::ptr::write_bytes(p, 0, old) };
                    }
                }
                p
            }
        };
        if p.is_null() {
            lock().live -= len;
            add = 0;
        }
        if !trimmed {
            rss_trim(if am != 0 { add } else { 0 });
        }
        p
    }

    // TBS-FIX-3: out of line, so each GlobalAlloc method stays a size test and a call.
    #[cold]
    #[inline(never)]
    pub(super) unsafe fn free(p: *mut u8, size: usize) {
        let len = round(size).expect("a block's own length");
        if mode() == M_UNMAP {
            lock().live -= len;
            unmap(p as usize, len);
            ST_UNMAP.fetch_add(1, Relaxed);
            return;
        }
        let mut ev = Evict::new();
        {
            let mut st = lock();
            st.live -= len;
            if st.n == SLOTS {
                let k = st.oldest();
                let b = st.remove(k);
                ev.push((b.base, b.len));
                ST_FULL.fetch_add(1, Relaxed);
            }
            st.seq += 1;
            let seq = st.seq;
            let n = st.n;
            st.idle[n] = Idle {
                base: p as usize,
                len,
                seq,
            };
            st.n += 1;
            st.idle_bytes += len;
            if st.n > ST_MAXN.load(Relaxed) {
                ST_MAXN.store(st.n, Relaxed);
            }
        }
        ev.run();
        rss_trim(0);
    }

    // TBS-FIX-3: out of line, so each GlobalAlloc method stays a size test and a call.
    #[cold]
    #[inline(never)]
    pub(super) unsafe fn realloc(p: *mut u8, old: usize, new: usize) -> *mut u8 {
        let ol = round(old).expect("a block's own length");
        let Some(nl) = round(new) else {
            return std::ptr::null_mut();
        };
        if nl == ol {
            return p;
        }
        if nl < ol {
            unmap(p as usize + nl, ol - nl);
            lock().live -= ol - nl;
            ST_SHRINK.fetch_add(1, Relaxed);
            rss_trim(0);
            return p;
        }
        // SAFETY: `p` is this allocator's whole mapping of `ol` bytes, owned by the caller.
        let q = match unsafe {
            rustix::mm::mremap(
                p.cast(),
                ol,
                nl,
                rustix::mm::MremapFlags::MAYMOVE,
            )
        } {
            Ok(q) => q.cast::<u8>(),
            Err(_) => return std::ptr::null_mut(),
        };
        ST_REMAP.fetch_add(1, Relaxed);
        {
            let mut st = lock();
            st.live += nl - ol;
            if st.live > st.hw {
                st.hw = st.live;
            }
        }
        trim_all();
        // arm A4: the grown tail is about to be touched
        rss_trim(if bound_rss() && add_mode() != 0 { nl - ol } else { 0 });
        q
    }

    pub(super) fn stats() -> String {
        let r_end = rss_bytes().unwrap_or(0);
        let st = lock();
        let g = |a: &AtomicUsize| a.load(Relaxed);
        format!(
            "[PALLOC] mode={} maps={} unmaps={} reuses={} tails={} growtakes={} remaps={} shrinks={} evicts={} full={} zero_reuses={} zero_mib={:.1} max_idle_n={} scan={} hw_mib={:.1} live_mib={:.1} idle_mib={:.1} zdrop={} bound_rss={} rss_reads={} rss_evicts={} h_mib={:.1} rmax_mib={:.1} rel={} rel_mib={:.1} idle_at_rmax_mib={:.1} r_end_mib={:.1} add={} add_mib={:.1} pm_reads={} tdrop={}",
            mode(),
            g(&ST_MAP),
            g(&ST_UNMAP),
            g(&ST_REUSE),
            g(&ST_TAIL),
            g(&ST_GROWTAKE),
            g(&ST_REMAP),
            g(&ST_SHRINK),
            g(&ST_EVICT),
            g(&ST_FULL),
            g(&ST_ZERO),
            g(&ST_ZERO_BYTES) as f64 / 1048576.0,
            g(&ST_MAXN),
            g(&ST_SCAN),
            st.hw as f64 / 1048576.0,
            st.live as f64 / 1048576.0,
            st.idle_bytes as f64 / 1048576.0,
            g(&ST_ZDROP),
            bound_rss() as u8,
            g(&ST_RSSREAD),
            g(&ST_RSSEVICT),
            st.h as f64 / 1048576.0,
            st.rmax as f64 / 1048576.0,
            g(&ST_REL),
            g(&ST_REL_BYTES) as f64 / 1048576.0,
            st.idle_at_rmax as f64 / 1048576.0,
            r_end as f64 / 1048576.0,
            add_mode(),
            g(&ST_ADD_BYTES) as f64 / 1048576.0,
            g(&ST_PMREAD),
            g(&ST_TDROP),
        )
    }
}

/// PROTOTYPE: whether the pads of `utils::x_mapped` stay (modes `sys` and `hwpads`).
pub(crate) fn x_pads_on() -> bool {
    #[cfg(all(target_os = "linux", target_env = "gnu", target_pointer_width = "64"))]
    {
        matches!(large::mode(), large::M_SYS | large::M_HWPADS)
    }
    #[cfg(not(all(target_os = "linux", target_env = "gnu", target_pointer_width = "64")))]
    {
        true
    }
}

/// PROTOTYPE (TBS-FIX-3 arm): a search's workers start (`start`) or finish; with
/// `LOSAT_PALLOC_REL` naming that moment, the idle list goes back to the kernel.
pub fn x_search_boundary(start: bool) {
    #[cfg(all(target_os = "linux", target_env = "gnu", target_pointer_width = "64"))]
    {
        let b = large::rel_bits();
        if b & (if start { 1 } else { 2 }) != 0 {
            large::release_idle();
        }
    }
    #[cfg(not(all(target_os = "linux", target_env = "gnu", target_pointer_width = "64")))]
    let _ = start;
}

/// PROTOTYPE: prints the counters to stderr when `LOSAT_PALLOC_STATS` is set.
pub fn x_palloc_stats() {
    #[cfg(all(target_os = "linux", target_env = "gnu", target_pointer_width = "64"))]
    if std::env::var_os("LOSAT_PALLOC_STATS").is_some() {
        eprintln!("{}", large::stats());
    }
}

#[cfg(all(target_os = "linux", target_env = "gnu", target_pointer_width = "64"))]
#[inline]
fn owned(size: usize, align: usize) -> bool {
    size >= large::LARGE && align <= 4096 && large::mode() != large::M_SYS
}

// TBS-FIX-3: realloc across 128 KiB, out of line (cold).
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
            let old_own = owned(layout.size(), align);
            let new_own = owned(new_size, align);
            match (old_own, new_own) {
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
