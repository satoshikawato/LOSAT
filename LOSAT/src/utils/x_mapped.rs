//! The buffer a worker keeps for its database blocks from one read to the next.
//!
//! No NCBI counterpart: these choose only the capacity of LOSAT buffers and when they are freed;
//! no value NCBI computes changes.
//!
//! A worker that reads its database blocks into one buffer (BLASTN and BLASTP, `x_filled_kept`)
//! keeps it below `X_MAPPED_FROM` bytes only: a longer read takes a new buffer, which is freed
//! after it (`x_keep`), so that the worker does not keep an outlier's room. Large freed blocks go
//! to the idle list of LOSAT's allocator (`utils::x_alloc`), which hands them to the next large
//! request of any thread, its pages already resident.

/// No NCBI counterpart: the bytes from which a worker does not keep its block buffer.
pub(crate) const X_MAPPED_FROM: usize = 1 << 20;

/// No NCBI counterpart: glibc's largest dynamic mmap threshold (DEFAULT_MMAP_THRESHOLD_MAX on
/// 64-bit), and one page more.
pub(crate) const X_MAPPED_BYTES: usize = (32 << 20) + 4096;

/// No NCBI counterpart: a buffer of `len` elements, each `fill` past the elements `kept` held:
/// `kept` itself (taken) grown to exactly `len`, unless `len` reaches `X_MAPPED_FROM` bytes and
/// `kept` does not hold it; then a new buffer, and `kept` stays.
pub(crate) fn x_filled_kept<T: Copy>(kept: &mut Vec<T>, len: usize, fill: T) -> Vec<T> {
    let size = std::mem::size_of::<T>().max(1);
    if len.saturating_mul(size) >= X_MAPPED_FROM && kept.capacity() < len {
        return vec![fill; len];
    }
    let mut v = std::mem::take(kept);
    if v.capacity() < len {
        v.reserve_exact(len - v.len());
    }
    v.resize(len, fill);
    v
}

/// No NCBI counterpart: gives back a buffer of `x_filled_kept`: into `kept` below
/// `X_MAPPED_FROM` bytes; a larger one is freed, so that a worker keeps only a buffer below
/// `X_MAPPED_FROM` bytes.
pub(crate) fn x_keep<T>(kept: &mut Vec<T>, v: Vec<T>) {
    if v.capacity().saturating_mul(std::mem::size_of::<T>().max(1)) < X_MAPPED_FROM {
        *kept = v;
    }
}

#[cfg(test)]
#[path = "x_mapped_tests.rs"]
mod tests;

/// No NCBI counterpart: whether the allocator is 64-bit glibc's (the only one that keeps large
/// freed blocks this way; on 32 bits its ceiling is 512 KiB and a padded capacity would only
/// spend address space).
pub(crate) const X_MAPPED_ALLOCATOR: bool = cfg!(all(
    target_os = "linux",
    target_env = "gnu",
    target_pointer_width = "64"
));

/// No NCBI counterpart: whether a buffer of `bytes` is mapped (`x_mapped_capacity`).
pub(crate) fn x_is_mapped(bytes: usize) -> bool {
    X_MAPPED_ALLOCATOR && bytes >= X_MAPPED_FROM
}

/// No NCBI counterpart: the capacity, in elements of `size` bytes, of a buffer that must hold
/// `elements`: above glibc's ceiling once it reaches `X_MAPPED_FROM` bytes.
pub(crate) fn x_mapped_capacity(elements: usize, size: usize) -> usize {
    let size = size.max(1);
    if X_MAPPED_ALLOCATOR && elements.saturating_mul(size) >= X_MAPPED_FROM {
        elements.max(X_MAPPED_BYTES.div_ceil(size))
    } else {
        elements
    }
}


/// No NCBI counterpart: `Vec::reserve(additional)` (the same doubling), with the capacity of
/// `x_mapped_capacity` once the buffer reaches `X_MAPPED_FROM` bytes.
pub(crate) fn x_reserve_mapped<T>(v: &mut Vec<T>, additional: usize) {
    let more = x_mapped_growth(v, additional);
    v.reserve_exact(more);
}

/// No NCBI counterpart: the entries past `v`'s length that `x_reserve_mapped(v, additional)`
/// reserves (`reserve_exact`'s argument), 0 where `v` has the room; a caller that meets the
/// allocator's refusal reserves them with `try_reserve_exact` (`XBucketChunks::open`).
pub(crate) fn x_mapped_growth<T>(v: &Vec<T>, additional: usize) -> usize {
    let need = v.len().saturating_add(additional);
    if v.capacity() >= need {
        return 0;
    }
    let grown = need.max(v.capacity().saturating_mul(2));
    x_mapped_capacity(grown, std::mem::size_of::<T>()) - v.len()
}

/// No NCBI counterpart: the built-in bound of `x_pool_idle_bytes`, in MiB (BLASTN of 1,500 cDNAs
/// x the D. melanogaster genome at 16 threads, max RSS: 273 MiB with 0, 317-331 with 64, 346-367
/// with 256; with 0 every reuse faults again, x1.04 wall).
const X_POOL_IDLE_MIB: usize = 64;

/// No NCBI counterpart: the idle buffers of `X_BYTES` may hold this many touched bytes
/// (`LOSAT_X_POOLIDLE` MiB, a tuning variable; built-in `X_POOL_IDLE_MIB`); the oldest ones
/// beyond it are freed.
pub(crate) fn x_pool_idle_bytes() -> usize {
    static IDLE: std::sync::OnceLock<usize> = std::sync::OnceLock::new();
    *IDLE.get_or_init(|| x_idle_bytes("LOSAT_X_POOLIDLE", X_POOL_IDLE_MIB))
}

/// No NCBI counterpart: the idle bound of a pool in bytes from the tuning variable `var`, in MiB
/// (0 to 65,536; unset or any other value gives `builtin_mib`).
pub(crate) fn x_idle_bytes(var: &str, builtin_mib: usize) -> usize {
    std::env::var(var)
        .ok()
        .and_then(|v| v.trim().parse::<usize>().ok())
        .filter(|v| *v <= 65_536)
        .unwrap_or(builtin_mib)
        .saturating_mul(1 << 20)
}

/// No NCBI counterpart: idle buffers of at least `X_MAPPED_FROM` bytes, shared by all threads
/// (see the module header). Each idle buffer is kept with the bytes it may have touched (the
/// most it held while lent out, as far as the pool saw it).
pub(crate) struct XPool<T> {
    state: std::sync::Mutex<XPoolState<T>>,
    // the bound of the idle buffers' touched bytes
    idle_bytes: fn() -> usize,
}

struct XPoolState<T> {
    idle: Vec<(Vec<T>, usize)>,
    idle_touched: usize,
    // address -> touched bytes of the buffers lent out
    lent: Vec<(usize, usize)>,
}

impl<T> XPoolState<T> {
    // Records `v`, lent out, with its `touched` bytes at its address. A buffer lent before at
    // this address and never given back (dropped on an error path, or kept by its user without
    // `x_disown`) left its entry; this one replaces it.
    fn lend(&mut self, v: &[T], touched: usize) {
        let addr = v.as_ptr() as usize;
        self.lent.retain(|&(a, _)| a != addr);
        self.lent.push((addr, touched));
    }
}

impl<T: Copy> XPool<T> {
    /// A pool whose idle buffers may hold `idle_bytes()` touched bytes.
    pub(crate) const fn new(idle_bytes: fn() -> usize) -> Self {
        Self {
            state: std::sync::Mutex::new(XPoolState {
                idle: Vec::new(),
                idle_touched: 0,
                lent: Vec::new(),
            }),
            idle_bytes,
        }
    }

    /// An empty idle buffer with room for `need` elements, if there is one: of those that have
    /// touched enough bytes already, the one that touched the fewest, else the one that touched
    /// the most (all are mapped, so capacity says nothing about the resident pages). Only a
    /// buffer that holds `need` is lent, so that it is not moved before it is given back (its
    /// touched bytes are kept by its address).
    pub(crate) fn take(&self, need: usize) -> Option<Vec<T>> {
        self.take_touched::<false>(need, usize::MAX).map(|mut v| {
            v.clear();
            v
        })
    }

    /// No NCBI counterpart: an idle buffer that has touched `need` elements' bytes already (of
    /// those, the one that touched the fewest), so that `need` elements in it add no resident
    /// page; `None` where there is none, and below `X_MAPPED_FROM` bytes, where the pool lends
    /// none (`x_filled`). It keeps the elements its last user left in it, as `x_filled`'s does;
    /// it goes back with `give`.
    pub(crate) fn x_take_resident(&self, need: usize) -> Option<Vec<T>> {
        if need.saturating_mul(std::mem::size_of::<T>().max(1)) < X_MAPPED_FROM {
            return None;
        }
        self.take_touched::<true>(need, usize::MAX)
    }

    /// `reserve` of an empty buffer for `len` elements, then the buffer filled to `len` elements:
    /// a buffer taken from the pool keeps the elements its last user left in it (`give` keeps
    /// them), so only the elements past those are set to `fill`, as `resize` sets only the
    /// elements past a buffer's length. For a reader that then writes all `len` elements (the
    /// database's block reads, `seqdb::file`), which need not have them zeroed first.
    pub(crate) fn x_filled(&self, len: usize, fill: T) -> Vec<T> {
        let mut v = Vec::new();
        if len.saturating_mul(std::mem::size_of::<T>().max(1)) >= X_MAPPED_FROM {
            if let Some(pooled) = self.take_touched::<false>(len, usize::MAX) {
                v = pooled;
                v.truncate(len);
            }
        }
        let additional = len - v.len();
        x_reserve_mapped(&mut v, additional);
        v.resize(len, fill);
        v
    }

    /// No NCBI counterpart: `x_filled(len, fill)` for a worker that keeps `kept`, its own buffer,
    /// from one read to the next (a worker's database blocks, `seqdb::file`; `x_keep` gives the
    /// buffer back). Below `X_MAPPED_FROM` bytes the buffer is `kept`, taken, with the elements its
    /// last read left in it, grown to exactly `len` if it is shorter; only the elements past its
    /// length are set to `fill`. From `X_MAPPED_FROM` bytes on, when `kept` does not hold `len`
    /// (it never does after `x_keep`), it is `x_filled`'s buffer of the pool, and `kept` stays as
    /// it is, so that the worker does not keep an outlier's room for its next reads.
    pub(crate) fn x_filled_kept(&self, kept: &mut Vec<T>, len: usize, fill: T) -> Vec<T> {
        let size = std::mem::size_of::<T>().max(1);
        if len.saturating_mul(size) >= X_MAPPED_FROM && kept.capacity() < len {
            return self.x_filled(len, fill);
        }
        let mut v = std::mem::take(kept);
        if v.capacity() < len {
            v.reserve_exact(len - v.len());
        }
        v.resize(len, fill);
        v
    }

    /// No NCBI counterpart: gives back a buffer of `x_filled_kept`: one of `X_MAPPED_FROM` bytes
    /// or more to the pool (`give`; freed where the pool keeps none), a smaller one to `kept`, so
    /// that a worker keeps only a buffer below `X_MAPPED_FROM` bytes.
    pub(crate) fn x_keep(&self, kept: &mut Vec<T>, mut v: Vec<T>) {
        if v.capacity().saturating_mul(std::mem::size_of::<T>().max(1)) >= X_MAPPED_FROM {
            self.give(&mut v);
        } else {
            *kept = v;
        }
    }

    /// `take` among the idle buffers that touched at most twice
    /// the bytes of `need`: a buffer lent for as long as it is used (a TBLASTN frame) holds its
    /// touched pages, which the pool's idle bound no longer counts.
    pub(crate) fn x_take_near(&self, need: usize) -> Option<Vec<T>> {
        let bytes = need.saturating_mul(std::mem::size_of::<T>().max(1));
        self.take_touched::<false>(need, bytes.saturating_mul(2))
            .map(|mut v| {
                v.clear();
                v
            })
    }

    /// The idle buffer `take` lends among those that touched at most `most` bytes, with the
    /// elements its last user left in it (`give`); with `RESIDENT` only one that touched `need`
    /// elements' bytes already (a constant, so that the other callers' code has no test of it).
    fn take_touched<const RESIDENT: bool>(&self, need: usize, most: usize) -> Option<Vec<T>> {
        if !X_MAPPED_ALLOCATOR {
            return None;
        }
        let bytes = need.saturating_mul(std::mem::size_of::<T>().max(1));
        let mut st = self.state.lock().unwrap_or_else(|e| e.into_inner());
        let fits = |(_, (v, touched)): &(usize, &(Vec<T>, usize))| {
            v.capacity() >= need && *touched <= most
        };
        let pick = st
            .idle
            .iter()
            .enumerate()
            .filter(fits)
            .filter(|(_, (_, touched))| *touched >= bytes)
            .min_by_key(|(_, (_, touched))| *touched)
            .or_else(|| {
                if RESIDENT {
                    return None;
                }
                st.idle
                    .iter()
                    .enumerate()
                    .filter(fits)
                    .max_by_key(|(_, (_, touched))| *touched)
            })
            .map(|(i, _)| i)?;
        // `remove`, not `swap_remove`: `give` frees the oldest idle buffers first.
        let (v, touched) = st.idle.remove(pick);
        st.idle_touched -= touched;
        st.lend(&v, touched);
        Some(v)
    }

    /// `x_reserve_mapped(v, additional)`; when `v` then needs `X_MAPPED_FROM` bytes or more for
    /// the first time, its contents move into an idle buffer of the pool first, if there is one.
    pub(crate) fn reserve(&self, v: &mut Vec<T>, additional: usize) {
        let size = std::mem::size_of::<T>().max(1);
        let need = v.len().saturating_add(additional);
        if v.capacity() >= need {
            return;
        }
        if v.capacity().saturating_mul(size) < X_MAPPED_FROM
            && need.saturating_mul(size) >= X_MAPPED_FROM
        {
            if let Some(mut pooled) = self.take(need) {
                pooled.extend_from_slice(v);
                *v = pooled;
            }
        }
        x_reserve_mapped(v, additional);
    }

    /// Forgets the buffer at `v`, lent by `take` and kept by its
    /// user (a TBLASTN store made of a read buffer, freed and never given back) or about to be moved
    /// by it (a BLASTX bucket-fill arena grown past its room, `XBucketChunks::open`), so that a
    /// buffer mapped later at the same address does not inherit its touched bytes.
    pub(crate) fn x_disown(&self, v: &[T]) {
        let addr = v.as_ptr() as usize;
        let mut st = self.state.lock().unwrap_or_else(|e| e.into_inner());
        st.lent.retain(|&(a, _)| a != addr);
    }

    /// Frees every idle buffer (the last TBLASTN `-db` stream of
    /// the process is closed, and its frames would stay resident until the next search; a joint
    /// build's lists are made, `x_pair_lut_wide.rs` `X_WIDE_LISTS`).
    pub(crate) fn x_clear_idle(&self) {
        let freed = {
            let mut st = self.state.lock().unwrap_or_else(|e| e.into_inner());
            st.idle_touched = 0;
            std::mem::take(&mut st.idle)
        };
        drop(freed);
    }

    /// No NCBI counterpart: the idle buffer of the largest capacity, emptied and grown or shrunk
    /// in place to a capacity of `cap` elements, never below (`reserve_exact` / `shrink_to`: glibc
    /// moves a mapped block with `mremap`, and a shrunk block's tail is unmapped), for a full
    /// table's overflow (`x_pair_lut_wide.rs` `XWideBlocks::x_overflow`); `None` when there is
    /// none. It is recorded as lent at its address after that, with the bytes it touched up to its
    /// new capacity (those still resident), so that `give` counts them and not only the elements
    /// it then holds.
    pub(crate) fn x_take_largest(&self, cap: usize) -> Option<Vec<T>> {
        let (mut v, touched) = {
            let mut st = self.state.lock().unwrap_or_else(|e| e.into_inner());
            let i = (0..st.idle.len()).max_by_key(|&i| st.idle[i].0.capacity())?;
            let (v, touched) = st.idle.remove(i);
            st.idle_touched -= touched;
            (v, touched)
        };
        v.clear();
        if v.capacity() < cap {
            v.reserve_exact(cap);
        } else if v.capacity() > cap {
            v.shrink_to(cap);
        }
        let held = touched.min(v.capacity().saturating_mul(std::mem::size_of::<T>().max(1)));
        let mut st = self.state.lock().unwrap_or_else(|e| e.into_inner());
        st.lend(&v, held);
        Some(v)
    }

    /// Puts `v` into the pool when its capacity is at least `X_MAPPED_FROM` bytes (`v` becomes a
    /// new empty `Vec`); a smaller `v` stays as it is. The pool keeps its elements (`Copy`
    /// values, so nothing is dropped), which `x_filled` does not write again; `take` empties it.
    /// Idle buffers beyond the pool's bound of touched bytes are freed, the oldest first; a buffer
    /// that alone touched more is freed at once. Returns whether the pool kept `v`: `false` where
    /// `v` stays as it is (a smaller one, or any elsewhere than glibc) or is freed at once.
    pub(crate) fn give(&self, v: &mut Vec<T>) -> bool {
        let size = std::mem::size_of::<T>().max(1);
        if !X_MAPPED_ALLOCATOR || v.capacity().saturating_mul(size) < X_MAPPED_FROM {
            return false;
        }
        let v = std::mem::take(v);
        let used = v.len() * size;
        let mut freed = Vec::new();
        let kept;
        {
            let mut st = self.state.lock().unwrap_or_else(|e| e.into_inner());
            let addr = v.as_ptr() as usize;
            let before = match st.lent.iter().position(|&(a, _)| a == addr) {
                Some(i) => st.lent.swap_remove(i).1,
                None => 0,
            };
            let touched = used.max(before);
            let cap = (self.idle_bytes)();
            kept = touched <= cap;
            if kept {
                st.idle_touched += touched;
                st.idle.push((v, touched));
            } else {
                freed.push(v);
            }
            // A kept `v`, alone within the bound, is never freed here.
            while st.idle_touched > cap && !st.idle.is_empty() {
                let (old, t) = st.idle.remove(0);
                st.idle_touched -= t;
                freed.push(old);
            }
        }
        drop(freed);
        kept
    }

    /// Whether an idle buffer with backing pointer `addr` is currently held by the pool.
    #[cfg(test)]
    pub(crate) fn contains_idle(&self, addr: usize) -> bool {
        let st = self.state.lock().unwrap_or_else(|e| e.into_inner());
        st.idle.iter().any(|(v, _)| v.as_ptr() as usize == addr)
    }

    /// The idle buffers: (address, capacity, touched bytes), ascending.
    #[cfg(test)]
    pub(crate) fn x_idle(&self) -> Vec<(usize, usize, usize)> {
        let st = self.state.lock().unwrap_or_else(|e| e.into_inner());
        let mut idle: Vec<(usize, usize, usize)> = st
            .idle
            .iter()
            .map(|(v, touched)| (v.as_ptr() as usize, v.capacity(), *touched))
            .collect();
        idle.sort_unstable();
        idle
    }

    /// The buffers lent out whose address the pool still holds (`take` lends; `give` and
    /// `x_disown` forget): 0 once every buffer a user took went back or was forgotten.
    #[cfg(test)]
    pub(crate) fn x_lent_count(&self) -> usize {
        let st = self.state.lock().unwrap_or_else(|e| e.into_inner());
        st.lent.len()
    }

    /// The number of idle buffers the pool holds.
    #[cfg(test)]
    pub(crate) fn x_idle_count(&self) -> usize {
        let st = self.state.lock().unwrap_or_else(|e| e.into_inner());
        st.idle.len()
    }
}
