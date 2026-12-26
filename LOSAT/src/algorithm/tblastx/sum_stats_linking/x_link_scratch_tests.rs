use super::*;
use crate::utils::x_mapped::{X_MAPPED_ALLOCATOR, X_MAPPED_BYTES, X_MAPPED_FROM};

/// A set without arrays that its pool counts with `touched` bytes and with room for groups of up to
/// `most` HSPs.
fn marked(most: usize, touched: usize) -> XLinkScratch<u64> {
    XLinkScratch {
        most,
        touched,
        ..XLinkScratch::default()
    }
}

fn bound_3_mib() -> usize {
    3 << 20
}

/// The capacity of every array of `set`, by name (every field is named, so that a new array cannot
/// be left out).
fn rooms<K>(set: &XLinkScratch<K>) -> Vec<(&'static str, usize)> {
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
    let mut rooms = vec![
        ("score", score.capacity()),
        ("qo", qo.capacity()),
        ("so", so.capacity()),
        ("qe", qe.capacity()),
        ("se", se.capacity()),
        ("sl", sl.capacity()),
        ("lk", lk.capacity()),
        ("indeg", indeg.capacity()),
        ("alive", alive.capacity()),
        ("next_active", next_active.capacity()),
        ("prev_active", prev_active.capacity()),
        ("sum_changed_list", sum_changed_list.capacity()),
        ("leaf_dirty", leaf_dirty.capacity()),
        ("leaf_list", leaf_list.capacity()),
        ("addback_hsps", addback_hsps.capacity()),
        ("removed", removed.capacity()),
        ("heap", heap.capacity()),
        ("cells", cells.capacity()),
        ("grid_items", grid_items.capacity()),
        ("elig1", elig1.capacity()),
        ("qorder", qorder.capacity()),
        ("iorder", iorder.capacity()),
        ("so_vals", so_vals.capacity()),
        ("rr", rr.capacity()),
        ("kq", kq.capacity()),
        ("fen", fen.capacity()),
        ("nodes", nodes.capacity()),
    ];
    for m in 0..2 {
        rooms.extend([
            ("sum", sum[m].capacity()),
            ("xsum", xsum[m].capacity()),
            ("num", num[m].capacity()),
            ("link", link[m].capacity()),
            ("children.first", children[m].first.capacity()),
            ("children.next", children[m].next.capacity()),
            ("children.prev", children[m].prev.capacity()),
            ("queued", queued[m].capacity()),
            ("sum_changed", sum_changed[m].capacity()),
            ("seeds", seeds[m].capacity()),
        ]);
    }
    rooms
}

/// Every array of `set` has room for what a group of `n` HSPs can put in it.
fn assert_room_for<K>(set: &XLinkScratch<K>, n: usize) {
    assert!(set.most >= n, "most {} for {n} HSPs", set.most);
    for (name, room) in rooms(set) {
        let need = match name {
            "sum_changed_list" | "nodes" => 2 * n,
            "fen" => n + 1,
            _ => n,
        };
        assert!(
            room >= need,
            "{name}: room {room} of {need} for {n} HSPs, most {}",
            set.most
        );
    }
}

// No NCBI counterpart: the buffers of `link_group`'s arrays.
/// `x_set` empties an array and fills it in its own buffer; a new array has exactly the asked room
/// below `X_MAPPED_FROM` bytes and, on 64-bit glibc, a capacity above glibc's largest mmap
/// threshold from there on.
#[test]
fn x_room_makes_an_array_and_x_set_fills_it_in_place() {
    let mut v: Vec<u32> = x_room(100);
    assert_eq!((v.len(), v.capacity()), (0, 100));
    let buffer = v.as_ptr();
    x_set(&mut v, 100, 2);
    assert_eq!(v, vec![2; 100]);
    x_set(&mut v, 20, 1);
    assert_eq!(v, vec![1; 20]);
    assert_eq!((v.as_ptr(), v.capacity()), (buffer, 100));

    let n = X_MAPPED_FROM / 4;
    assert_eq!(x_room::<u32>(n - 1).capacity(), n - 1);
    let mapped = if X_MAPPED_ALLOCATOR {
        X_MAPPED_BYTES.div_ceil(4)
    } else {
        n
    };
    assert_eq!(x_room::<u32>(n).capacity(), mapped);
}

// No NCBI counterpart: the room of a set.
/// A new set's arrays are empty, each with room for a group of the size the set was made for.
#[test]
fn a_new_set_has_room_for_its_group_in_every_array() {
    for n in [0, 1, 7, 1000] {
        let narrow = XLinkScratch::<u64>::x_new(n);
        assert_eq!((narrow.most, narrow.touched), (n, 0));
        assert_room_for(&narrow, n);
        // All of these arrays are below `X_MAPPED_FROM` bytes: no more than the room asked for.
        let most = rooms(&narrow).iter().map(|&(_, room)| room).max();
        assert_eq!(most, Some(2 * n.max(1)));
        assert_room_for(&XLinkScratch::<u128>::x_new(n), n);
    }
}

// No NCBI counterpart: the pool's replacement of a set.
/// A set is replaced whole: a group no larger than the idle set was made for takes that set with
/// its buffers; a larger one frees it and gets a set of which every array has room for the group.
/// Elsewhere than 64-bit glibc every group gets a new set.
#[test]
fn a_larger_group_replaces_the_whole_set_and_a_smaller_one_keeps_it() {
    let pool = XLinkPool::<u64>::new(bound_3_mib);
    let mut set = pool.take(100);
    assert_room_for(&set, 100);
    set.score.push(7);
    let (rooms_100, buffer) = (rooms(&set), set.score.as_ptr());
    pool.give(set, 100);
    for n in [100, 30] {
        let kept = pool.take(n);
        assert_room_for(&kept, n);
        if X_MAPPED_ALLOCATOR {
            assert_eq!((kept.most, kept.score.as_ptr()), (100, buffer));
            assert_eq!(rooms(&kept), rooms_100);
        }
        pool.give(kept, n);
    }
    let larger = pool.take(101);
    assert_eq!((larger.most, larger.touched), (101, 0));
    assert!(larger.score.is_empty());
    assert_room_for(&larger, 101);
    assert_eq!(pool.idle_state(), (vec![], 0), "the smaller set was freed");
}

// No NCBI counterpart: the pool's count of a set's bytes.
/// `held` counts an array of less than `X_MAPPED_FROM` bytes by its capacity, whatever it held (its
/// arena space may be resident), and a mapped one by the elements it held or was to hold.
#[test]
fn held_counts_the_capacity_of_an_arena_array_and_the_elements_of_a_mapped_one() {
    let mut set = XLinkScratch::<u64>::default();
    assert_eq!(set.held(1000), 0);
    set.score = x_room(100);
    assert_eq!((set.held(0), set.held(1000)), (400, 400));
    set.sum_changed_list = x_room(200);
    let list = 200 * std::mem::size_of::<(u8, u32)>();
    assert_eq!(set.held(100), 400 + list);
    set.sum_changed_list = Vec::new();
    if X_MAPPED_ALLOCATOR {
        let n = X_MAPPED_FROM / 8;
        set.sl = x_room(n);
        assert_eq!(set.held(n), 400 + n * 8);
        assert_eq!(set.held(10), 400 + 80);
        x_set(&mut set.sl, 20, 0.0);
        assert_eq!(set.held(10), 400 + 160);
    }
    // A whole set: the capacity of each array, once.
    let whole = XLinkScratch::<u64>::x_new(1000);
    let per_hsp = 5 * 4 + 2 * 8 + 2 * (8 + 8 + 2 + 4) + 4 + 1 + 2 * 4 + 2 * 3 * 4;
    let lists = 2 * 2 + 2 * std::mem::size_of::<(u8, u32)>() + 1 + 4 + 2 * 4 + 3 * 4;
    let scans = std::mem::size_of::<(u64, u32)>() + 5 * 4 + 2 * 4 + 8 + 2 * 16;
    assert_eq!(whole.held(1), 1000 * (per_hsp + lists + scans) + 8);
}

// No NCBI counterpart: the pool's choice of a set.
/// Of the idle sets with room for the group, the one that touched the fewest bytes; else a new set,
/// for which the idle set that touched the most is freed. Given back, a set keeps its room and its
/// touched bytes. Elsewhere than 64-bit glibc the pool keeps no set.
#[test]
fn the_pool_lends_the_smallest_set_with_the_room_else_replaces_the_largest() {
    let pool = XLinkPool::<u64>::new(bound_3_mib);
    pool.give(marked(100, 300), 100);
    pool.give(marked(1000, 900), 1000);
    pool.give(marked(500, 600), 500);
    let taken = pool.take(400);
    if !X_MAPPED_ALLOCATOR {
        assert_eq!((taken.most, taken.touched), (400, 0));
        assert_eq!(pool.idle_state(), (vec![], 0));
        return;
    }
    assert_eq!((taken.most, taken.touched), (500, 600));
    assert_eq!(pool.idle_state(), (vec![(100, 300), (1000, 900)], 1200));
    let larger = pool.take(5000);
    assert_eq!((larger.most, larger.touched), (5000, 0));
    assert_eq!(pool.idle_state(), (vec![(100, 300)], 300));
    let small = pool.take(50);
    assert_eq!((small.most, small.touched), (100, 300));
    assert_eq!(pool.idle_state(), (vec![], 0));
    let fresh = pool.take(1);
    assert_eq!((fresh.most, fresh.touched), (1, 0));
    pool.give(taken, 20);
    pool.give(small, 100);
    assert_eq!(pool.idle_state(), (vec![(500, 600), (100, 300)], 900));
}

// No NCBI counterpart: the pool's bound.
/// The idle sets' touched bytes stay within the bound: beyond it the oldest sets are freed first,
/// and a set that alone touched more is freed at once.
#[test]
fn the_pool_bounds_its_idle_sets_and_frees_the_oldest_first() {
    let mib = 1 << 20;
    let pool = XLinkPool::<u64>::new(bound_3_mib);
    pool.give(marked(10, mib), 10);
    pool.give(marked(1000, mib), 1000);
    if !X_MAPPED_ALLOCATOR {
        assert_eq!(pool.idle_state(), (vec![], 0));
        return;
    }
    assert_eq!(pool.idle_state(), (vec![(10, mib), (1000, mib)], 2 * mib));
    pool.give(marked(50, 2 * mib), 50);
    assert_eq!(
        pool.idle_state(),
        (vec![(1000, mib), (50, 2 * mib)], 3 * mib)
    );
    pool.give(marked(5, 4 * mib), 5);
    assert_eq!(
        pool.idle_state(),
        (vec![(1000, mib), (50, 2 * mib)], 3 * mib)
    );
    // A set's own arrays count (`held`) when they hold more than it was counted with.
    let mut set = marked(10, 0);
    x_set(&mut set.score, 1000, 0);
    pool.give(set, 10);
    assert_eq!(
        pool.idle_state(),
        (vec![(50, 2 * mib), (10, 4000)], 2 * mib + 4000)
    );
}

/// An idle set of each key in `pools`, with room for a group of `n` HSPs and counted with `n`
/// touched bytes.
fn give_both(pools: &XLinkPools, n: usize) {
    pools.narrow.give(marked(n, n), n);
    let wide = XLinkScratch::<u128> {
        most: n,
        touched: n,
        ..XLinkScratch::default()
    };
    pools.wide.give(wide, n);
}

type IdleState = (Vec<(usize, usize)>, usize);

/// `idle_state` of both pools.
fn idle_of_both(pools: &XLinkPools) -> (IdleState, IdleState) {
    (pools.narrow.idle_state(), pools.wide.idle_state())
}

/// Both pools without an idle set.
const NONE_IDLE: (IdleState, IdleState) = ((Vec::new(), 0), (Vec::new(), 0));

// No NCBI counterpart: how long the idle sets stay.
/// The idle sets of both pools stay while a linking call is in flight and are freed when the last
/// call in flight drops its value; the count of calls in flight is then 0, and a later call starts
/// from empty pools. Elsewhere than 64-bit glibc the pools keep no set.
#[test]
fn the_last_call_in_flight_frees_the_idle_sets_of_both_pools() {
    let pools = XLinkPools::new(bound_3_mib);
    let kept = |sets: Vec<(usize, usize)>| {
        if X_MAPPED_ALLOCATOR {
            let touched = sets.iter().map(|s| s.1).sum::<usize>();
            (sets, touched)
        } else {
            (vec![], 0)
        }
    };
    let outer = pools.call();
    let inner = pools.call();
    assert_eq!(pools.calls(), 2);
    give_both(&pools, 10);
    give_both(&pools, 20);
    drop(inner);
    assert_eq!(pools.calls(), 1);
    let both = kept(vec![(10, 10), (20, 20)]);
    assert_eq!(idle_of_both(&pools), (both.clone(), both));
    drop(outer);
    assert_eq!(pools.calls(), 0);
    assert_eq!(idle_of_both(&pools), NONE_IDLE);

    let again = pools.call();
    assert_eq!(pools.calls(), 1);
    give_both(&pools, 30);
    let one = kept(vec![(30, 30)]);
    assert_eq!(idle_of_both(&pools), (one.clone(), one));
    drop(again);
    assert_eq!(pools.calls(), 0);
    assert_eq!(idle_of_both(&pools), NONE_IDLE);
}

// No NCBI counterpart: how long the idle sets stay.
/// A linking call that unwinds counts itself out as one that returns: the count of calls in
/// flight goes back to 0 and the idle sets of both pools are freed.
#[cfg(panic = "unwind")]
#[test]
fn a_call_that_unwinds_counts_out_and_frees_the_idle_sets() {
    let pools = XLinkPools::new(bound_3_mib);
    let unwound = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
        let _call = pools.call();
        give_both(&pools, 40);
        assert_eq!(pools.calls(), 1);
        panic!("a linking call that unwinds (expected by this test)");
    }));
    assert!(unwound.is_err());
    assert_eq!(pools.calls(), 0);
    assert_eq!(idle_of_both(&pools), NONE_IDLE);
}
