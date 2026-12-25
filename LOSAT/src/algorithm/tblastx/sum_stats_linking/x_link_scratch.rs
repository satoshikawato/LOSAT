//! The scratch of `link_group` (`linking_incr.rs`, the per-group kernel of TBLASTX's HSP linking):
//! sets of its arrays that the linking threads take from one pool per key for a group and give
//! back after it.
//!
//! No NCBI counterpart: NCBI's s_BlastEvenGapLinkHSPs links a group in the arrays of its own
//! call; these sets choose only where the kernel's arrays come from and how long their memory
//! stays. No value the kernel computes changes: `link_group` clears every array of a set and
//! fills or pushes every element before it reads it, as it did with arrays of its own.
//!
//! # Memory
//!
//! `link_group` keeps about 40 arrays of up to the group's number of HSPs, some 200 bytes per HSP.
//! Made and freed by each call, they came from the arena of the thread that linked the group, and
//! glibc keeps a thread's freed space in its arena for that thread only (`utils/x_mapped.rs`): with
//! many threads each linking thread kept the room of the largest group it had linked (TBLASTX
//! `-subject`, 8 threads, the laptop on 2026-12-25: 17-26 MiB of link scratch per thread at its
//! high water, the largest owner of the peak's free arena space). Here a group takes an idle set
//! from the pool of its key, shared by all threads, and gives it back when it is linked, so the
//! resident sets are those in use at the busiest moment plus the idle ones, whose touched bytes are
//! bounded by `x_pool_idle_bytes` (the bound of `X_BYTES`; the oldest beyond it are freed). An
//! array that needs `X_MAPPED_FROM` bytes or more gets the capacity of `x_reserve_mapped`, above
//! glibc's largest mmap threshold, so that it is mapped and its free never raises the threshold
//! (an array below that size comes from an arena, as before). An array is made with the room of
//! the largest group of the call (`XLinkPools::room`), so that no later group of the call has to
//! replace it; the room past a group's elements is not written. The grid's hash map of index 0 is
//! made per group, as before (hashbrown's table, whose capacity `x_reserve_mapped` cannot choose).
//!
//! A search's idle sets live only while a linking call is in flight: each call holds an `XLinkCall`
//! while its groups are linked (`x_link_slices::link_groups_as`), and when the last call in
//! flight ends, by its return or by an unwind, the idle sets of both pools are freed. Kept from
//! one call to the next, they stayed resident beside the main heap while the next subject was
//! searched, where the arrays of dev's kernel had time-shared the heap with the other owners
//! (TBLASTX `-subject`, one thread, ws on 2026-12-25, medians of three: max RSS 161.4 MiB with
//! dev's arrays, 180.1 with the idle sets kept, 153.6 with them freed between calls).
//! The diagnostic runs of the reference body (`linking.rs`; `LOSAT_DIAGNOSTICS`,
//! `LOSAT_DEBUG_CUTOFFS`) hold no `XLinkCall`: their groups' arrays have the room of the group,
//! and their idle sets stay, within the bound, to the end of the next linking call that holds one
//! or of the process. The form is the same for every group size, thread count and input: the idle
//! sets stay within their bound, and a set is taken and given once per group. Elsewhere than
//! 64-bit glibc (`X_MAPPED_ALLOCATOR` false) the pools keep nothing: every group gets a new set,
//! as before.

use std::cmp::Reverse;
use std::sync::Mutex;

use super::Children;
use crate::utils::x_mapped::{x_reserve_mapped, X_MAPPED_ALLOCATOR};

/// No NCBI counterpart: one set of `link_group`'s arrays, under the names of its locals (`heap`:
/// the elements of its `BinaryHeap`, `nodes`: those of its `MaxTree`), and what its pool knows of
/// it: the largest group it was taken for (`most`) and the bytes it may have touched
/// (`touched`, `held`).
#[derive(Default)]
pub(super) struct XLinkScratch<K> {
    pub(super) score: Vec<i32>,
    pub(super) qo: Vec<i32>,
    pub(super) so: Vec<i32>,
    pub(super) qe: Vec<i32>,
    pub(super) se: Vec<i32>,
    pub(super) sl: Vec<f64>,
    pub(super) lk: Vec<f64>,
    pub(super) sum: [Vec<i64>; 2],
    pub(super) xsum: [Vec<f64>; 2],
    pub(super) num: [Vec<i16>; 2],
    pub(super) link: [Vec<u32>; 2],
    pub(super) indeg: Vec<i32>,
    pub(super) alive: Vec<bool>,
    pub(super) next_active: Vec<u32>,
    pub(super) prev_active: Vec<u32>,
    pub(super) children: [Children; 2],
    pub(super) queued: [Vec<bool>; 2],
    pub(super) sum_changed: [Vec<bool>; 2],
    pub(super) sum_changed_list: Vec<(u8, u32)>,
    pub(super) leaf_dirty: Vec<bool>,
    pub(super) leaf_list: Vec<u32>,
    pub(super) seeds: [Vec<u32>; 2],
    pub(super) addback_hsps: Vec<u32>,
    pub(super) removed: Vec<u32>,
    pub(super) heap: Vec<Reverse<u32>>,
    pub(super) cells: Vec<(u64, u32)>,
    pub(super) grid_items: Vec<u32>,
    pub(super) elig1: Vec<u32>,
    pub(super) qorder: Vec<u32>,
    pub(super) iorder: Vec<u32>,
    pub(super) so_vals: Vec<i32>,
    pub(super) rr: Vec<u32>,
    pub(super) kq: Vec<u32>,
    pub(super) fen: Vec<K>,
    pub(super) nodes: Vec<[K; 2]>,
    pub(super) most: usize,
    pub(super) touched: usize,
}

impl<K> XLinkScratch<K> {
    /// The bytes the arrays of the set may hold resident after a group of `n` HSPs (`x_held` of
    /// each; every field is named, so that a new array cannot be left out).
    pub(super) fn held(&self, n: usize) -> usize {
        let Self {
            score,
            qo,
            so,
            qe,
            se,
            sl,
            lk,
            sum,
            xsum,
            num,
            link,
            indeg,
            alive,
            next_active,
            prev_active,
            children,
            queued,
            sum_changed,
            sum_changed_list,
            leaf_dirty,
            leaf_list,
            seeds,
            addback_hsps,
            removed,
            heap,
            cells,
            grid_items,
            elig1,
            qorder,
            iorder,
            so_vals,
            rr,
            kq,
            fen,
            nodes,
            most: _,
            touched: _,
        } = self;
        let i32s = [score, qo, so, qe, se, indeg, so_vals];
        let u32s = [
            next_active,
            prev_active,
            leaf_list,
            addback_hsps,
            removed,
            grid_items,
            elig1,
            qorder,
            iorder,
            rr,
            kq,
        ];
        let pairs = sum.iter().map(|v| x_held(v, n)).sum::<usize>()
            + xsum.iter().map(|v| x_held(v, n)).sum::<usize>()
            + num.iter().map(|v| x_held(v, n)).sum::<usize>()
            + link.iter().map(|v| x_held(v, n)).sum::<usize>()
            + children
                .iter()
                .map(|c| x_held(&c.first, n) + x_held(&c.next, n) + x_held(&c.prev, n))
                .sum::<usize>()
            + queued.iter().map(|v| x_held(v, n)).sum::<usize>()
            + sum_changed.iter().map(|v| x_held(v, n)).sum::<usize>()
            + seeds.iter().map(|v| x_held(v, n)).sum::<usize>();
        i32s.iter().map(|&v| x_held(v, n)).sum::<usize>()
            + u32s.iter().map(|&v| x_held(v, n)).sum::<usize>()
            + pairs
            + x_held(sl, n)
            + x_held(lk, n)
            + x_held(alive, n)
            + x_held(sum_changed_list, n)
            + x_held(leaf_dirty, n)
            + x_held(heap, n)
            + x_held(cells, n)
            + x_held(fen, n)
            + x_held(nodes, n)
    }
}

/// No NCBI counterpart: the bytes `v` may have touched for a group of `n` HSPs: those of the
/// elements it held, its length or `n` if that is more, within its capacity. The room past them
/// (`x_room`) is that of a larger group, whose pages are resident only once it is touched.
fn x_held<T>(v: &Vec<T>, n: usize) -> usize {
    v.capacity().min(v.len().max(n)) * std::mem::size_of::<T>()
}

/// No NCBI counterpart: empties `v`, which is to hold `n` elements. One with less room is replaced
/// by a new one with room for `room` elements, those of the call's largest group
/// (`XLinkPools::room`; `n` if that is more), of `x_reserve_mapped`'s capacity (exactly that room
/// below `X_MAPPED_FROM` bytes, above glibc's largest mmap threshold from there on); the old one
/// is freed, not copied.
pub(super) fn x_room<T>(v: &mut Vec<T>, n: usize, room: usize) {
    v.clear();
    if v.capacity() < n {
        *v = Vec::new();
        x_reserve_mapped(v, room.max(n));
    }
}

/// No NCBI counterpart: `x_room(v, n, room)`, then `n` copies of `value` (the `vec![value; n]` of
/// the kernel's arrays).
pub(super) fn x_set<T: Clone>(v: &mut Vec<T>, n: usize, room: usize, value: T) {
    x_room(v, n, room);
    v.resize(n, value);
}

/// No NCBI counterpart: the idle scratch sets of one key, shared by all threads (module
/// documentation), with the sum of their touched bytes and their bound.
pub(super) struct XLinkPool<K> {
    idle: Mutex<(Vec<XLinkScratch<K>>, usize)>,
    bound: fn() -> usize,
}

impl<K> XLinkPool<K> {
    /// A pool whose idle sets may hold `bound()` touched bytes.
    pub(super) const fn new(bound: fn() -> usize) -> Self {
        Self {
            idle: Mutex::new((Vec::new(), 0)),
            bound,
        }
    }

    /// A set for a group of `n` HSPs: of the idle sets taken before for a group of `n` or more,
    /// the one that touched the fewest bytes, else the one that touched the most; a new empty set
    /// where none is idle. Its arrays hold what its last group left in them (`link_group` empties
    /// each before it fills it).
    pub(super) fn take(&self, n: usize) -> XLinkScratch<K>
    where
        K: Default,
    {
        if !X_MAPPED_ALLOCATOR {
            return XLinkScratch::default();
        }
        let mut idle = self.idle.lock().unwrap_or_else(|e| e.into_inner());
        let (sets, touched) = &mut *idle;
        let pick = (0..sets.len())
            .filter(|&i| sets[i].most >= n)
            .min_by_key(|&i| sets[i].touched)
            .or_else(|| (0..sets.len()).max_by_key(|&i| sets[i].touched));
        match pick {
            // `remove`, not `swap_remove`: `give` frees the oldest idle sets first.
            Some(i) => {
                let set = sets.remove(i);
                *touched -= set.touched;
                set
            }
            None => XLinkScratch::default(),
        }
    }

    /// Gives back `set`, taken for a group of `n` HSPs, as an idle set; the idle sets beyond the
    /// bound of touched bytes are freed, the oldest first, and a set that alone touched more is
    /// freed at once (outside the lock). Where `take` lends no set, `set` is freed.
    pub(super) fn give(&self, mut set: XLinkScratch<K>, n: usize) {
        if !X_MAPPED_ALLOCATOR {
            return;
        }
        set.most = set.most.max(n);
        set.touched = set.touched.max(set.held(n));
        let bound = (self.bound)();
        let mut freed = Vec::new();
        {
            let mut idle = self.idle.lock().unwrap_or_else(|e| e.into_inner());
            let (sets, touched) = &mut *idle;
            if set.touched <= bound {
                *touched += set.touched;
                sets.push(set);
            } else {
                freed.push(set);
            }
            while *touched > bound && !sets.is_empty() {
                let old = sets.remove(0);
                *touched -= old.touched;
                freed.push(old);
            }
        }
        drop(freed);
    }

    /// Takes every idle set out of the pool (`XLinkCall`, which frees them).
    fn take_idle(&self) -> Vec<XLinkScratch<K>> {
        let mut idle = self.idle.lock().unwrap_or_else(|e| e.into_inner());
        idle.1 = 0;
        std::mem::take(&mut idle.0)
    }

    /// The idle sets' (largest group, touched bytes), oldest first, and the sum of their touched
    /// bytes (the unit tests).
    #[cfg(test)]
    pub(super) fn idle_state(&self) -> (Vec<(usize, usize)>, usize) {
        let idle = self.idle.lock().unwrap_or_else(|e| e.into_inner());
        (idle.0.iter().map(|s| (s.most, s.touched)).collect(), idle.1)
    }
}

/// No NCBI counterpart: the pools of both keys (`narrow`: the u64 key's sets, `wide`: the u128
/// key's), and the number of linking calls in flight, whose last one frees the idle sets of both,
/// with the number of HSPs of their largest group (module documentation, "Memory").
pub(super) struct XLinkPools {
    pub(super) narrow: XLinkPool<u64>,
    pub(super) wide: XLinkPool<u128>,
    // (calls in flight, HSPs of their largest group)
    calls: Mutex<(usize, usize)>,
}

impl XLinkPools {
    /// Pools whose idle sets may hold `bound()` touched bytes each, with no call in flight.
    pub(super) const fn new(bound: fn() -> usize) -> Self {
        Self {
            narrow: XLinkPool::new(bound),
            wide: XLinkPool::new(bound),
            calls: Mutex::new((0, 0)),
        }
    }

    /// One more linking call in flight, whose largest group has `largest` HSPs, until the
    /// `XLinkCall` is dropped.
    pub(super) fn call(&self, largest: usize) -> XLinkCall<'_> {
        let mut calls = self.calls.lock().unwrap_or_else(|e| e.into_inner());
        *calls = (calls.0 + 1, calls.1.max(largest));
        XLinkCall(self)
    }

    /// The room, in HSPs, that a group of `n` HSPs gives an array it makes (`x_room`): that of the
    /// largest group of the calls in flight, so that no later group of its call replaces the
    /// array. `n` where the pools keep no set for a later group.
    pub(super) fn room(&self, n: usize) -> usize {
        if !X_MAPPED_ALLOCATOR {
            return n;
        }
        self.calls
            .lock()
            .unwrap_or_else(|e| e.into_inner())
            .1
            .max(n)
    }

    /// The number of linking calls in flight (the unit tests).
    #[cfg(test)]
    pub(super) fn calls(&self) -> usize {
        self.calls.lock().unwrap_or_else(|e| e.into_inner()).0
    }
}

/// No NCBI counterpart: one linking call in flight (`XLinkPools::call`). Its drop, at the call's
/// return or in an unwind, counts the call out; if it was the last call in flight, the idle sets
/// of both pools are taken out under the count's lock, so that no call starts in between, and
/// freed after it.
#[must_use = "the call is in flight only while this value lives"]
pub(crate) struct XLinkCall<'a>(&'a XLinkPools);

impl Drop for XLinkCall<'_> {
    fn drop(&mut self) {
        let pools = self.0;
        let freed = {
            let mut calls = pools.calls.lock().unwrap_or_else(|e| e.into_inner());
            calls.0 -= 1;
            (calls.0 == 0).then(|| {
                calls.1 = 0;
                (pools.narrow.take_idle(), pools.wide.take_idle())
            })
        };
        drop(freed);
    }
}

#[cfg(test)]
impl<K: super::LinkKey> XLinkPool<K> {
    /// The unit tests: fills the arrays of every idle set, and of one new idle set, with `n`
    /// stale values each (those of no group) and makes each set one that any group may take
    /// (`most`), so that the next groups take sets whose arrays `link_group` must empty and fill
    /// before it reads them. Where `take` lends no set, nothing is kept.
    pub(super) fn x_poison_idle(&self, n: usize) {
        if !X_MAPPED_ALLOCATOR {
            return;
        }
        let mut idle = self.idle.lock().unwrap_or_else(|e| e.into_inner());
        let (sets, touched) = &mut *idle;
        sets.push(XLinkScratch::default());
        for set in sets.iter_mut() {
            x_poison(set, n);
            set.most = usize::MAX;
            set.touched = set.touched.max(set.held(n));
        }
        *touched = sets.iter().map(|set| set.touched).sum();
    }
}

/// The unit tests: `n` stale values in every array of `set` (every field is named).
#[cfg(test)]
fn x_poison<K: super::LinkKey>(set: &mut XLinkScratch<K>, n: usize) {
    fn stale<T: Clone>(v: &mut Vec<T>, n: usize, value: T) {
        v.clear();
        v.resize(n, value);
    }
    fn stale_idx(v: &mut Vec<u32>, n: usize) {
        v.clear();
        v.extend((0..n).map(|i| (i % 7) as u32));
    }
    let XLinkScratch {
        score,
        qo,
        so,
        qe,
        se,
        sl,
        lk,
        sum,
        xsum,
        num,
        link,
        indeg,
        alive,
        next_active,
        prev_active,
        children,
        queued,
        sum_changed,
        sum_changed_list,
        leaf_dirty,
        leaf_list,
        seeds,
        addback_hsps,
        removed,
        heap,
        cells,
        grid_items,
        elig1,
        qorder,
        iorder,
        so_vals,
        rr,
        kq,
        fen,
        nodes,
        most: _,
        touched: _,
    } = set;
    for (k, v) in [score, qo, so, qe, se, indeg, so_vals]
        .into_iter()
        .enumerate()
    {
        stale(v, n, 3 - k as i32 * 5);
    }
    for v in [
        next_active,
        prev_active,
        leaf_list,
        addback_hsps,
        removed,
        grid_items,
        elig1,
        qorder,
        iorder,
        rr,
        kq,
    ] {
        stale_idx(v, n);
    }
    for v in link.iter_mut().chain(seeds.iter_mut()) {
        stale_idx(v, n);
    }
    for c in children.iter_mut() {
        for v in [&mut c.first, &mut c.next, &mut c.prev] {
            stale_idx(v, n);
        }
    }
    for v in sum.iter_mut() {
        stale(v, n, i64::MAX / 3);
    }
    for v in xsum.iter_mut() {
        stale(v, n, f64::NAN);
    }
    for v in num.iter_mut() {
        stale(v, n, -5);
    }
    for v in queued.iter_mut().chain(sum_changed.iter_mut()) {
        stale(v, n, true);
    }
    stale(sl, n, f64::NAN);
    stale(lk, n, -0.5);
    stale(alive, n, false);
    stale(sum_changed_list, n, (1, 2));
    stale(leaf_dirty, n, true);
    stale(heap, n, Reverse(3));
    stale(cells, n, (5, 1));
    stale(fen, n, K::new(1 << 20, 3));
    stale(nodes, n, [K::new(1 << 20, 3); 2]);
}

#[cfg(test)]
#[path = "x_link_scratch_tests.rs"]
mod tests;
