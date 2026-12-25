use super::*;
use crate::utils::x_mapped::{X_MAPPED_ALLOCATOR, X_MAPPED_BYTES, X_MAPPED_FROM};

/// An empty set that its pool counts with `touched` bytes, taken before for groups of up to `most`
/// HSPs.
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

// No NCBI counterpart: the buffers of `link_group`'s arrays.
/// `x_room` empties an array and keeps its buffer when it has the room; `x_set` fills it with
/// exactly `n` values; a new buffer has exactly `n` places below `X_MAPPED_FROM` bytes and, on
/// 64-bit glibc, a capacity above glibc's largest mmap threshold from there on.
#[test]
fn x_room_and_x_set_empty_and_fill_an_array() {
    let mut v: Vec<u32> = vec![9; 50];
    let buffer = v.as_ptr();
    x_set(&mut v, 20, 20, 1);
    assert_eq!(v, vec![1; 20]);
    assert_eq!(v.as_ptr(), buffer, "the room was there: the same buffer");
    x_room(&mut v, 10, 10);
    assert!(v.is_empty() && v.capacity() >= 10);
    x_set(&mut v, 100, 100, 2);
    assert_eq!(v, vec![2; 100]);
    assert_eq!(v.capacity(), 100);
    // The room of the call's largest group, given with the first array: a larger group keeps it.
    x_set(&mut v, 110, 300, 5);
    assert_eq!(v, vec![5; 110]);
    assert_eq!(v.capacity(), 300);
    let buffer = v.as_ptr();
    x_set(&mut v, 300, 300, 6);
    assert_eq!((v.len(), v.as_ptr()), (300, buffer));

    let n = X_MAPPED_FROM / 4;
    x_set(&mut v, n, n, 3);
    assert_eq!(v.len(), n);
    assert!(v.iter().all(|&x| x == 3));
    let mapped = if X_MAPPED_ALLOCATOR {
        X_MAPPED_BYTES.div_ceil(4)
    } else {
        n
    };
    assert_eq!(v.capacity(), mapped);
    // A smaller group in the same buffer: its values only.
    x_set(&mut v, 7, 7, 4);
    assert_eq!(v, vec![4; 7]);
    assert_eq!(v.capacity(), mapped);
}

// No NCBI counterpart: the pool's count of a set's bytes.
/// `held` counts an array by the elements it held or was to hold, within its capacity, not by the
/// room past them.
#[test]
fn held_counts_the_elements_of_the_group_not_the_room() {
    let mut set = XLinkScratch::<u64>::default();
    assert_eq!(set.held(1000), 0);
    x_set(&mut set.score, 100, 100, 0);
    assert_eq!(set.held(100), 400);
    assert_eq!(set.held(1000), 400);
    x_set(&mut set.qo, 100, 1000, 0);
    assert_eq!(set.held(100), 800);
    set.qo = Vec::new();
    let n = X_MAPPED_FROM / 8;
    x_set(&mut set.sl, n, n, 0.0);
    assert_eq!(set.held(n), 400 + n * 8);
    x_room(&mut set.sl, 10, 10);
    assert_eq!(set.held(10), 400 + 80);
}

// No NCBI counterpart: the pool's choice of a set.
/// Of the idle sets taken before for the group's size or more, the one that touched the fewest
/// bytes; else the one that touched the most; else a new set. Given back, a set keeps its largest
/// group and its touched bytes. Elsewhere than 64-bit glibc the pool keeps no set.
#[test]
fn the_pool_lends_the_smallest_set_that_held_the_group_else_the_largest() {
    let pool = XLinkPool::<u64>::new(bound_3_mib);
    pool.give(marked(100, 300), 100);
    pool.give(marked(1000, 900), 1000);
    pool.give(marked(500, 600), 500);
    let taken = pool.take(400);
    if !X_MAPPED_ALLOCATOR {
        assert_eq!((taken.most, taken.touched), (0, 0));
        assert_eq!(pool.idle_state(), (vec![], 0));
        return;
    }
    assert_eq!((taken.most, taken.touched), (500, 600));
    assert_eq!(pool.idle_state(), (vec![(100, 300), (1000, 900)], 1200));
    let largest = pool.take(5000);
    assert_eq!((largest.most, largest.touched), (1000, 900));
    let small = pool.take(50);
    assert_eq!((small.most, small.touched), (100, 300));
    let fresh = pool.take(1);
    assert_eq!((fresh.most, fresh.touched), (0, 0));
    assert_eq!(pool.idle_state(), (vec![], 0));
    pool.give(largest, 20);
    assert_eq!(pool.idle_state(), (vec![(1000, 900)], 900));
    pool.give(fresh, 7000);
    assert_eq!(pool.idle_state(), (vec![(1000, 900), (7000, 0)], 900));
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
    x_set(&mut set.score, 1000, 1000, 0);
    pool.give(set, 10);
    assert_eq!(
        pool.idle_state(),
        (vec![(50, 2 * mib), (10, 4000)], 2 * mib + 4000)
    );
}

/// An idle set of each key in `pools`, taken before for a group of `n` HSPs and counted with `n`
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
    let outer = pools.call(0);
    let inner = pools.call(0);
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

    let again = pools.call(0);
    assert_eq!(pools.calls(), 1);
    give_both(&pools, 30);
    let one = kept(vec![(30, 30)]);
    assert_eq!(idle_of_both(&pools), (one.clone(), one));
    drop(again);
    assert_eq!(pools.calls(), 0);
    assert_eq!(idle_of_both(&pools), NONE_IDLE);
}

// No NCBI counterpart: the room of the arrays the groups of a call make.
/// The room is that of the largest group of the calls in flight, at least the group's own, and
/// starts again when no call is in flight. Elsewhere than 64-bit glibc it is the group's own.
#[test]
fn the_room_is_that_of_the_largest_group_of_the_calls_in_flight() {
    let pools = XLinkPools::new(bound_3_mib);
    let room = |n: usize, largest: usize| if X_MAPPED_ALLOCATOR { largest } else { n };
    assert_eq!(pools.room(7), 7);
    let outer = pools.call(100);
    assert_eq!(pools.room(7), room(7, 100));
    assert_eq!(pools.room(200), 200);
    let inner = pools.call(50);
    assert_eq!(pools.room(7), room(7, 100));
    drop(outer);
    assert_eq!(pools.room(60), room(60, 100));
    drop(inner);
    assert_eq!(pools.room(7), 7);
    let again = pools.call(20);
    assert_eq!(pools.room(7), room(7, 20));
    drop(again);
}

// No NCBI counterpart: how long the idle sets stay.
/// A linking call that unwinds counts itself out as one that returns: the count of calls in
/// flight goes back to 0 and the idle sets of both pools are freed.
#[cfg(panic = "unwind")]
#[test]
fn a_call_that_unwinds_counts_out_and_frees_the_idle_sets() {
    let pools = XLinkPools::new(bound_3_mib);
    let unwound = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
        let _call = pools.call(0);
        give_both(&pools, 40);
        assert_eq!(pools.calls(), 1);
        panic!("a linking call that unwinds (expected by this test)");
    }));
    assert!(unwound.is_err());
    assert_eq!(pools.calls(), 0);
    assert_eq!(idle_of_both(&pools), NONE_IDLE);
}
