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
    x_set(&mut v, 20, 1);
    assert_eq!(v, vec![1; 20]);
    assert_eq!(v.as_ptr(), buffer, "the room was there: the same buffer");
    x_room(&mut v, 10);
    assert!(v.is_empty() && v.capacity() >= 10);
    x_set(&mut v, 100, 2);
    assert_eq!(v, vec![2; 100]);
    assert_eq!(v.capacity(), 100);

    let n = X_MAPPED_FROM / 4;
    x_set(&mut v, n, 3);
    assert_eq!(v.len(), n);
    assert!(v.iter().all(|&x| x == 3));
    let mapped = if X_MAPPED_ALLOCATOR {
        X_MAPPED_BYTES.div_ceil(4)
    } else {
        n
    };
    assert_eq!(v.capacity(), mapped);
    // A smaller group in the same buffer: its values only.
    x_set(&mut v, 7, 4);
    assert_eq!(v, vec![4; 7]);
    assert_eq!(v.capacity(), mapped);
}

// No NCBI counterpart: the pool's count of a set's bytes.
/// `held` counts an arena array by its capacity and a mapped one by the elements it held or was
/// given room for.
#[test]
fn held_counts_arena_capacity_and_mapped_room() {
    let mut set = XLinkScratch::<u64>::default();
    assert_eq!(set.held(1000), 0);
    x_set(&mut set.score, 100, 0);
    assert_eq!(set.held(100), 400);
    let n = X_MAPPED_FROM / 8;
    x_set(&mut set.sl, n, 0.0);
    assert_eq!(set.held(n), 400 + n * 8);
    x_room(&mut set.sl, 10);
    let sl = if X_MAPPED_ALLOCATOR {
        80
    } else {
        set.sl.capacity() * 8
    };
    assert_eq!(set.held(10), 400 + sl);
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
    x_set(&mut set.score, 1000, 0);
    pool.give(set, 10);
    assert_eq!(
        pool.idle_state(),
        (vec![(50, 2 * mib), (10, 4000)], 2 * mib + 4000)
    );
}
