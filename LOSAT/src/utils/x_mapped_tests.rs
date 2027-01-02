use super::*;
use crate::utils::random_tests::Random;

#[test]
fn capacity_is_mapped_from_the_bound_on_glibc_only() {
    assert_eq!(x_mapped_capacity(X_MAPPED_FROM - 1, 1), X_MAPPED_FROM - 1);
    let at = x_mapped_capacity(X_MAPPED_FROM, 1);
    let rows = x_mapped_capacity(X_MAPPED_FROM / 12 + 1, 12);
    if X_MAPPED_ALLOCATOR {
        assert_eq!(at, X_MAPPED_BYTES);
        assert!(rows * 12 >= X_MAPPED_BYTES && (rows - 1) * 12 < X_MAPPED_BYTES);
    } else {
        assert_eq!(at, X_MAPPED_FROM);
        assert_eq!(rows, X_MAPPED_FROM / 12 + 1);
    }
    assert_eq!(x_mapped_capacity(40 << 20, 1), 40 << 20);
}

#[test]
fn zeros_have_their_length_and_the_mapped_capacity() {
    for length in [
        0,
        1,
        X_MAPPED_FROM - 1,
        X_MAPPED_FROM,
        X_MAPPED_FROM + 5000,
        40 << 20,
    ] {
        let zeros: Vec<u8> = x_mapped_zeros(length);
        assert_eq!(zeros.len(), length);
        assert!(zeros.iter().all(|&b| b == 0));
        assert_eq!(zeros.capacity(), x_mapped_capacity(length, 1));
        let zeros: Vec<u32> = x_mapped_zeros(length / 4);
        assert_eq!(zeros.len(), length / 4);
        assert!(zeros.iter().all(|&b| b == 0));
        assert_eq!(zeros.capacity(), x_mapped_capacity(length / 4, 4));
    }
}

#[test]
fn a_lent_buffer_keeps_its_bytes_with_zeros_past_them() {
    let pool: XPool<u8> = XPool::new(|| 64 << 20);
    let mut first = pool.x_zeros_or_lent(X_MAPPED_FROM + 10);
    assert_eq!(first, x_mapped_zeros(X_MAPPED_FROM + 10));
    first.fill(7);
    let at = first.as_ptr();
    pool.give(&mut first);
    // A buffer below the bound is never the pool's.
    let small = pool.x_zeros_or_lent(X_MAPPED_FROM - 1);
    assert_eq!(small, vec![0; X_MAPPED_FROM - 1]);
    let longer = pool.x_zeros_or_lent(X_MAPPED_FROM + 30);
    assert_eq!(longer.len(), X_MAPPED_FROM + 30);
    let kept = if X_MAPPED_ALLOCATOR { 7 } else { 0 };
    assert!(longer[..X_MAPPED_FROM + 10].iter().all(|&b| b == kept));
    assert!(longer[X_MAPPED_FROM + 10..].iter().all(|&b| b == 0));
    if X_MAPPED_ALLOCATOR {
        assert_eq!(longer.as_ptr(), at);
    }
}

// A buffer lent at a shorter length gives back the pages past it, reads as zeros there when it is
// lent longer again, and the pool counts it by the shorter length; the advice against huge pages
// covers what `x_mapped_zeros` leaves untouched.
#[cfg(all(target_os = "linux", target_env = "gnu", target_pointer_width = "64"))]
#[test]
fn a_buffer_lent_shorter_returns_the_pages_past_its_length() {
    let pool: XPool<u8> = XPool::new(|| 64 << 20);
    let (long, short) = (3 * X_MAPPED_FROM, X_MAPPED_FROM + 10);
    let mut lent = pool.x_zeros_or_lent(long);
    let at = lent.as_ptr() as usize;
    let page = rustix::param::page_size();
    assert!(x_vm_flags_at(at + long + page).iter().any(|f| f == "nh"));
    lent.fill(7);
    assert!(x_page_held(at + long - page));
    pool.give(&mut lent);
    let mut lent = pool.x_zeros_or_lent(short);
    assert_eq!(lent.as_ptr() as usize, at);
    assert!(lent.iter().all(|&b| b == 7));
    assert!(x_page_held(at + short - 1));
    for past in (short + page..long).step_by(page) {
        assert!(!x_page_held(at + past), "{past}");
    }
    pool.give(&mut lent);
    assert_eq!(pool.x_idle(), [(at, x_mapped_capacity(long, 1), short)]);
    let lent = pool.x_zeros_or_lent(long);
    assert!(lent[..short].iter().all(|&b| b == 7) && lent[short..].iter().all(|&b| b == 0));
}

#[test]
fn reserve_doubles_as_vec_below_the_bound() {
    let mut v: Vec<u8> = Vec::with_capacity(1000);
    v.resize(1000, 7);
    x_reserve_mapped(&mut v, 1);
    assert_eq!(v.capacity(), 2000);
    assert_eq!(v.len(), 1000);
    x_reserve_mapped(&mut v, 10);
    assert_eq!(v.capacity(), 2000);
    x_reserve_mapped(&mut v, X_MAPPED_FROM);
    assert!(v.capacity() >= 1000 + X_MAPPED_FROM);
    assert!(v.iter().all(|&b| b == 7));
}

#[test]
fn sort_by_mapped_is_stable_and_equals_sort_by() {
    // (key, position): sorted by key only, so equal keys must keep their order.
    let mut random = Random::xorshift(0x2545_f491_4f6c_dd1d);
    for &n in &[0usize, 1, 5, 7, 9, 70_000, 200_003] {
        let v: Vec<(u32, u32)> = (0..n as u32).map(|i| (random.below(1000_u32), i)).collect();
        let mut a = v.clone();
        a.sort_by(|x, y| y.0.cmp(&x.0));
        let mut b = v.clone();
        static POOL: XPool<(u32, u32)> = XPool::new(|| 64 << 20);
        x_sort_by_mapped(&mut b, |x, y| y.0.cmp(&x.0), &POOL);
        assert_eq!(a, b, "n = {n}");
        // The merges alone, with runs of 4 (every merge path, odd tails).
        let mut c = v.clone();
        for run in c.chunks_mut(4) {
            run.sort_by(|x, y| y.0.cmp(&x.0));
        }
        x_merge_runs(
            &mut c,
            &mut |x: &(u32, u32), y: &(u32, u32)| y.0.cmp(&x.0),
            4,
            &POOL,
        );
        assert_eq!(a, c, "n = {n}, runs of 4");
    }
}

#[test]
fn pool_lends_idle_buffers_and_keeps_small_ones_out() {
    let pool: XPool<u8> = XPool::new(|| 64 << 20);
    let mut small = vec![1u8; 100];
    pool.give(&mut small);
    assert_eq!(small.len(), 100);
    assert!(pool.take(1).is_none());
    let mut v: Vec<u8> = vec![5; 10];
    pool.reserve(&mut v, X_MAPPED_FROM);
    assert_eq!(&v[..], &[5u8; 10][..]);
    assert!(v.capacity() >= 10 + X_MAPPED_FROM);
    let addr = v.as_ptr();
    v.resize(X_MAPPED_FROM + 10, 0);
    pool.give(&mut v);
    // Elsewhere than glibc `give` keeps nothing and leaves `v` as it is.
    assert_eq!(v.capacity() == 0, X_MAPPED_ALLOCATOR);
    if X_MAPPED_ALLOCATOR {
        let mut w: Vec<u8> = vec![9; 3];
        pool.reserve(&mut w, X_MAPPED_FROM);
        assert_eq!(w.as_ptr(), addr);
        assert_eq!(&w[..], &[9u8; 3][..]);
    }
    // Only a buffer that holds what is asked is lent (a smaller one would be moved).
    let mut big: Vec<u8> = Vec::new();
    x_reserve_mapped(&mut big, X_MAPPED_FROM);
    let cap = big.capacity();
    pool.give(&mut big);
    assert!(pool.take(cap + 1).is_none());
    if X_MAPPED_ALLOCATOR {
        assert_eq!(pool.take(cap).map(|v| v.capacity()), Some(cap));
    }
}

#[test]
fn pool_frees_beyond_its_bound() {
    // A buffer that alone touched more than the bound is not kept.
    let none: XPool<u8> = XPool::new(|| 0);
    let mut v: Vec<u8> = Vec::new();
    x_reserve_mapped(&mut v, X_MAPPED_FROM);
    v.resize(X_MAPPED_FROM, 1);
    none.give(&mut v);
    assert_eq!(v.capacity() == 0, X_MAPPED_ALLOCATOR);
    assert!(none.take(1).is_none());
    // With room for one touched buffer, the older one is freed when a second comes back.
    let one: XPool<u8> = XPool::new(|| X_MAPPED_FROM + X_MAPPED_FROM / 2);
    let (mut a, mut b): (Vec<u8>, Vec<u8>) = (Vec::new(), Vec::new());
    x_reserve_mapped(&mut a, X_MAPPED_FROM);
    x_reserve_mapped(&mut b, X_MAPPED_FROM);
    a.resize(X_MAPPED_FROM, 1);
    b.resize(X_MAPPED_FROM, 2);
    let b_addr = b.as_ptr();
    one.give(&mut a);
    one.give(&mut b);
    if X_MAPPED_ALLOCATOR {
        let kept = one.take(1).expect("the newer buffer is kept");
        assert_eq!(kept.as_ptr(), b_addr);
        assert!(one.take(1).is_none());
    } else {
        assert!(one.take(1).is_none());
    }
}

// `x_with_room`, `x_collect` and `x_give_touched` (TBLASTX's linking blocks, index arrays and lists of
// final HSPs): a buffer whose elements were moved out goes back with the bytes it touched, is lent
// again empty, and one below `X_MAPPED_FROM` never enters the pool; elements need not be `Copy`.
#[test]
fn a_buffer_moved_out_of_is_lent_again() {
    let pool: XPool<Box<u64>> = XPool::new(|| 64 << 20);
    let n = X_MAPPED_FROM / std::mem::size_of::<Box<u64>>();
    let mut v = pool.x_with_room(n);
    assert_eq!(v.capacity() > n, X_MAPPED_ALLOCATOR);
    v.push(Box::new(7));
    let addr = v.as_ptr() as usize;
    let moved = v.pop().expect("the element");
    assert_eq!(pool.x_give_touched(&mut v, n), X_MAPPED_ALLOCATOR);
    drop(v);
    assert_eq!(*moved, 7);
    if X_MAPPED_ALLOCATOR {
        assert_eq!(pool.x_idle()[0].2, X_MAPPED_FROM);
        let again = pool.x_with_room(n);
        assert!(again.is_empty());
        assert_eq!(again.as_ptr() as usize, addr);
        assert_eq!((pool.x_idle_count(), pool.x_lent_count()), (0, 1));
        let mut again = again;
        pool.x_give_touched(&mut again, 1);
        // The pages touched before are still counted.
        assert_eq!(pool.x_idle()[0].2, X_MAPPED_FROM);
        pool.x_clear_idle();
    }
    assert_eq!(pool.x_idle_count(), 0);
    let mut small = pool.x_collect([0, 1, 2].map(Box::new).into_iter());
    assert_eq!(small, [Box::new(0), Box::new(1), Box::new(2)]);
    assert!(!pool.give(&mut small));
    assert_eq!((small.len(), pool.x_idle_count()), (3, 0));
}

// `x_exact_room` and `x_free_exact`: the room asked for and no more, on either side of `X_MAPPED_FROM`;
// a vector freed with elements in it drops them, and one of another origin is freed as well.
#[test]
fn an_exact_buffer_has_its_size_and_is_freed_with_its_elements() {
    for n in [0, 3, X_MAPPED_FROM / 8, 5 * X_MAPPED_FROM / 8 + 1] {
        let mut v: Vec<std::rc::Rc<u8>> = x_exact_room(n);
        assert_eq!(v.capacity(), n);
        let one = std::rc::Rc::new(1);
        v.extend(std::iter::repeat_n(&one, n.min(3)).cloned());
        assert_eq!(std::rc::Rc::strong_count(&one), 1 + n.min(3));
        x_free_exact(&mut v);
        assert_eq!((v.capacity(), std::rc::Rc::strong_count(&one)), (0, 1));
    }
    let mut other = vec![7u8; 2 * X_MAPPED_FROM];
    x_free_exact(&mut other);
    assert_eq!(other.capacity(), 0);
}

// `x_past_ceiling`: a vector of `X_MAPPED_FROM` bytes or more that glibc mapped ends empty above its
// ceiling; a smaller one, and one on the heap, keeps its room.
#[test]
fn a_grown_vector_goes_past_the_ceiling_before_it_is_freed() {
    for n in [100, X_MAPPED_FROM, 3 * X_MAPPED_FROM + 1] {
        let mut v: Vec<u8> = Vec::with_capacity(n);
        v.push(1);
        let mapped = x_is_mapped(n) && x_at_mapping_start(&v);
        x_past_ceiling(&mut v);
        assert!(v.is_empty());
        if mapped {
            assert!(v.capacity() >= X_MAPPED_BYTES);
        } else {
            assert_eq!(v.capacity(), n);
        }
    }
}

// `x_with_room` for more elements than any idle buffer holds: the largest one grows in place, so that
// none stays idle beside the buffer lent, and it is still counted with the bytes it touched.
#[test]
fn an_idle_buffer_too_small_grows_for_the_next_one() {
    let pool: XPool<u8> = XPool::new(|| 64 << 20);
    let mut v = pool.x_with_room(2 * X_MAPPED_FROM);
    let small = v.capacity();
    v.resize(2 * X_MAPPED_FROM, 7);
    assert_eq!(pool.give(&mut v), X_MAPPED_ALLOCATOR);
    let mut larger = pool.x_with_room(small + 1);
    assert!(larger.is_empty() && larger.capacity() > small);
    assert_eq!(pool.x_idle_count(), 0);
    if X_MAPPED_ALLOCATOR {
        assert_eq!(pool.x_lent_count(), 1);
        larger.push(1);
        pool.give(&mut larger);
        assert_eq!(pool.x_idle()[0].2, 2 * X_MAPPED_FROM);
    }
}

// `x_filled` (the database's block reads, C4-2 I): a buffer of the pool keeps the bytes its
// last user left and only the bytes past them are filled; `take` still lends an empty buffer; a
// buffer below `X_MAPPED_FROM` is a new one, filled.
#[test]
fn pool_fills_only_past_the_kept_bytes() {
    let pool: XPool<u8> = XPool::new(|| 64 << 20);
    let mut v: Vec<u8> = Vec::new();
    x_reserve_mapped(&mut v, 3 * X_MAPPED_FROM);
    v.resize(2 * X_MAPPED_FROM, 7);
    let addr = v.as_ptr();
    pool.give(&mut v);
    let longer = pool.x_filled(2 * X_MAPPED_FROM + 5, 0);
    assert_eq!(longer.len(), 2 * X_MAPPED_FROM + 5);
    if X_MAPPED_ALLOCATOR {
        assert_eq!(longer.as_ptr(), addr);
        assert!(longer[..2 * X_MAPPED_FROM].iter().all(|&b| b == 7));
        assert!(longer[2 * X_MAPPED_FROM..].iter().all(|&b| b == 0));
    } else {
        assert!(longer.iter().all(|&b| b == 0));
    }
    let mut longer = longer;
    pool.give(&mut longer);
    let shorter = pool.x_filled(X_MAPPED_FROM, 0);
    assert_eq!(shorter.len(), X_MAPPED_FROM);
    let kept = if X_MAPPED_ALLOCATOR { 7 } else { 0 };
    assert!(shorter.iter().all(|&b| b == kept));
    let mut shorter = shorter;
    pool.give(&mut shorter);
    let empty = pool.take(1);
    assert_eq!(empty.is_some(), X_MAPPED_ALLOCATOR);
    assert!(empty.is_none_or(|empty| empty.is_empty()));
    assert_eq!(pool.x_filled(10, 3), vec![3u8; 10]);
}

// `x_filled_room` (one job's bytes of a long database sequence, `StageWindow`): a buffer with room
// for the longest read touches only what is read; of the pool's buffers with that room it is the one
// that touched the fewest bytes among those that touched enough.
#[test]
fn pool_touches_only_the_filled_part_of_a_room() {
    let pool: XPool<u8> = XPool::new(|| 64 << 20);
    let (short, room) = (X_MAPPED_FROM / 8, X_MAPPED_FROM + 1);
    let mut a = pool.x_filled_room(short, room, 3);
    assert_eq!(a, vec![3u8; short]);
    assert!(a.capacity() >= room);
    let mut b = pool.x_filled_room(room, room, 4);
    let (a_addr, b_addr) = (a.as_ptr(), b.as_ptr());
    pool.give(&mut b);
    pool.give(&mut a);
    if X_MAPPED_ALLOCATOR {
        let touched: Vec<usize> = pool.x_idle().iter().map(|&(_, _, t)| t).collect();
        assert_eq!(touched.iter().sum::<usize>(), short + room);
        let again = pool.x_filled_room(short - 1, room, 0);
        assert_eq!(again.as_ptr(), a_addr);
        assert_eq!(again, vec![3u8; short - 1]);
        let long = pool.x_filled_room(short + 1, room, 0);
        assert_eq!(long.as_ptr(), b_addr);
        assert_eq!(long, vec![4u8; short + 1]);
    }
}

// `x_filled_kept` and `x_keep` (a worker's database blocks, C4-3): below `X_MAPPED_FROM` the
// worker's buffer is read again, filled only past its length, grown to exactly the length
// asked; from `X_MAPPED_FROM` on the pool's buffer, which goes back to the pool, and the
// worker's buffer stays.
#[test]
fn a_kept_buffer_is_filled_only_past_its_bytes_and_outliers_go_to_the_pool() {
    let pool: XPool<u8> = XPool::new(|| 64 << 20);
    let mut kept: Vec<u8> = Vec::new();
    let mut v = pool.x_filled_kept(&mut kept, 100, 0);
    assert_eq!((v.len(), v.capacity()), (100, 100));
    assert!(v.iter().all(|&b| b == 0));
    v.fill(7);
    pool.x_keep(&mut kept, v);
    assert_eq!(kept.len(), 100);
    let mut v = pool.x_filled_kept(&mut kept, 150, 0);
    assert!(kept.is_empty() && kept.capacity() == 0);
    assert_eq!((v.len(), v.capacity()), (150, 150));
    assert!(v[..100].iter().all(|&b| b == 7) && v[100..].iter().all(|&b| b == 0));
    v.fill(5);
    pool.x_keep(&mut kept, v);
    let v = pool.x_filled_kept(&mut kept, 40, 0);
    assert_eq!((v.len(), v.capacity()), (40, 150));
    assert!(v.iter().all(|&b| b == 5));
    pool.x_keep(&mut kept, v);
    let small = kept.as_ptr();
    // One long sequence: the pool's buffer; the worker's stays.
    let mut long = pool.x_filled_kept(&mut kept, X_MAPPED_FROM, 0);
    assert_eq!((kept.as_ptr(), kept.len()), (small, 40));
    assert_eq!(long.len(), X_MAPPED_FROM);
    assert!(long.iter().all(|&b| b == 0));
    long.fill(9);
    let addr = long.as_ptr();
    pool.x_keep(&mut kept, long);
    assert_eq!((kept.as_ptr(), kept.len()), (small, 40));
    let again = pool.x_filled_kept(&mut kept, X_MAPPED_FROM + 3, 0);
    assert_eq!(kept.as_ptr(), small);
    if X_MAPPED_ALLOCATOR {
        assert_eq!(again.as_ptr(), addr);
        assert!(again[..X_MAPPED_FROM].iter().all(|&b| b == 9));
        assert!(again[X_MAPPED_FROM..].iter().all(|&b| b == 0));
    } else {
        assert!(again.iter().all(|&b| b == 0));
    }
    let mut again = again;
    pool.give(&mut again);
}

// `x_take_near`, `x_disown` and `x_clear_idle`.
#[test]
fn pool_lends_near_buffers_forgets_kept_ones_and_clears() {
    let pool: XPool<u8> = XPool::new(|| 64 << 20);
    let touched = |pool: &XPool<u8>, addr: usize| {
        let st = pool.state.lock().unwrap();
        st.lent.iter().find(|&&(a, _)| a == addr).map(|&(_, t)| t)
    };
    let mut v: Vec<u8> = Vec::new();
    x_reserve_mapped(&mut v, 4 * X_MAPPED_FROM);
    v.resize(4 * X_MAPPED_FROM, 1);
    pool.give(&mut v);
    // A buffer that touched more than twice what is asked is not lent near.
    assert!(pool.x_take_near(X_MAPPED_FROM).is_none());
    let near = pool.x_take_near(2 * X_MAPPED_FROM);
    assert_eq!(near.is_some(), X_MAPPED_ALLOCATOR);
    if let Some(near) = near {
        let addr = near.as_ptr() as usize;
        assert_eq!(touched(&pool, addr), Some(4 * X_MAPPED_FROM));
        // Kept by its user: the pool forgets it.
        pool.x_disown(&near);
        assert_eq!(touched(&pool, addr), None);
    }
    let mut w: Vec<u8> = Vec::new();
    x_reserve_mapped(&mut w, X_MAPPED_FROM);
    w.resize(X_MAPPED_FROM, 2);
    pool.give(&mut w);
    pool.x_clear_idle();
    assert!(pool.take(1).is_none());
    assert_eq!(pool.state.lock().unwrap().idle.touched, 0);
}

// `x_take_largest` (a full table's overflow for the next build, `x_pair_lut_wide.rs`
// `XWideBlocks::x_overflow`): the idle buffer of the largest capacity, emptied, its touched bytes
// out of the pool's count, shrunk or grown to the capacity asked and recorded as lent with the
// bytes it touched up to that capacity; given back holding fewer, it counts those; then none.
#[test]
fn pool_lends_its_largest_idle_buffer_resized_with_its_resident_bytes() {
    let pool: XPool<u8> = XPool::new(|| 64 << 20);
    assert!(pool.x_take_largest(X_MAPPED_FROM).is_none());
    let (mut small, mut large): (Vec<u8>, Vec<u8>) = (Vec::new(), Vec::new());
    x_reserve_mapped(&mut small, X_MAPPED_FROM);
    x_reserve_mapped(&mut large, 2 * X_MAPPED_BYTES);
    small.resize(X_MAPPED_FROM, 1);
    large.resize(3 * X_MAPPED_FROM, 2);
    let small_capacity = small.capacity();
    // The larger buffer is given first: the order does not choose.
    pool.give(&mut large);
    pool.give(&mut small);
    if !X_MAPPED_ALLOCATOR {
        assert!(pool.x_take_largest(X_MAPPED_FROM).is_none());
        return;
    }
    assert!(small_capacity < 2 * X_MAPPED_BYTES);
    assert_eq!(pool.state.lock().unwrap().idle.touched, 4 * X_MAPPED_FROM);
    // The larger one, shrunk to 1 MiB: 1 MiB of its 3 touched stays resident.
    let mut shrunk = pool
        .x_take_largest(X_MAPPED_FROM)
        .expect("the larger buffer");
    let shrunk_addr = shrunk.as_ptr() as usize;
    assert_eq!((shrunk.len(), shrunk.capacity()), (0, X_MAPPED_FROM));
    {
        let st = pool.state.lock().unwrap();
        assert_eq!(st.idle.touched, X_MAPPED_FROM);
        assert_eq!(st.lent, [(shrunk_addr, X_MAPPED_FROM)]);
    }
    // Given back with one element, it counts its resident 1 MiB, not its one byte.
    shrunk.push(3);
    assert!(pool.give(&mut shrunk));
    assert_eq!(pool.x_lent_count(), 0);
    assert!(pool
        .x_idle()
        .contains(&(shrunk_addr, X_MAPPED_FROM, X_MAPPED_FROM)));
    // Now the smaller one is the largest, grown: its touched 1 MiB moves with it.
    let mut grown = pool
        .x_take_largest(2 * X_MAPPED_BYTES)
        .expect("the smaller buffer");
    let grown_addr = grown.as_ptr() as usize;
    assert_eq!((grown.len(), grown.capacity()), (0, 2 * X_MAPPED_BYTES));
    assert_eq!(
        pool.state.lock().unwrap().lent,
        [(grown_addr, X_MAPPED_FROM)]
    );
    assert!(pool.give(&mut grown));
    let mut idle = vec![
        (shrunk_addr, X_MAPPED_FROM, X_MAPPED_FROM),
        (grown_addr, 2 * X_MAPPED_BYTES, X_MAPPED_FROM),
    ];
    idle.sort_unstable();
    assert_eq!(pool.x_idle(), idle);
    assert_eq!(pool.state.lock().unwrap().idle.touched, 2 * X_MAPPED_FROM);
    pool.x_clear_idle();
    assert!(pool.x_take_largest(X_MAPPED_FROM).is_none());
}

// `give` says whether the pool kept the buffer: not one below `X_MAPPED_FROM` bytes (it stays
// with its caller), nor one that alone touched more than the bound (freed at once), nor any
// elsewhere than glibc.
#[test]
fn give_says_whether_the_pool_kept_the_buffer() {
    let pool: XPool<u8> = XPool::new(|| 2 * X_MAPPED_FROM);
    let mut below: Vec<u8> = vec![1; 16];
    assert!(!pool.give(&mut below));
    assert_eq!(below.len(), 16);
    let (mut within, mut over): (Vec<u8>, Vec<u8>) = (Vec::new(), Vec::new());
    x_reserve_mapped(&mut within, X_MAPPED_FROM);
    x_reserve_mapped(&mut over, 3 * X_MAPPED_FROM);
    within.resize(2 * X_MAPPED_FROM, 1);
    over.resize(3 * X_MAPPED_FROM, 2);
    assert!(!pool.give(&mut over));
    assert!(pool.x_idle().is_empty());
    assert_eq!(pool.give(&mut within), X_MAPPED_ALLOCATOR);
    assert_eq!(pool.x_idle_count(), usize::from(X_MAPPED_ALLOCATOR));
    assert_eq!(over.capacity() == 0, X_MAPPED_ALLOCATOR);
}

// Line RG-X item M8-FIX-W6HSAP: `XIdle` keeps a buffer by the bytes it is told it may hold resident,
// not its room (BLASTX's arenas: slabs of 32 MiB, most of them untouched): one past the bound is
// freed, one within it is kept and frees the oldest; a take lends the one with the fewest bytes
// that has enough, else the one with the most.
#[test]
fn idle_buffers_are_kept_and_lent_by_the_bytes_they_are_told() {
    let mut idle = XIdle::new();
    let give = |idle: &mut XIdle<&'static str>, v, touched| idle.give(v, touched, 10);
    assert_eq!(give(&mut idle, "over", 11), (false, vec!["over"]));
    for (v, touched) in [("a", 4), ("b", 1), ("c", 5)] {
        assert_eq!(give(&mut idle, v, touched), (true, vec![]));
    }
    assert_eq!(give(&mut idle, "d", 3), (true, vec!["a"]));
    assert_eq!(idle.take::<false>(2, |_, _| true), Some(("d", 3)));
    assert_eq!(idle.take::<true>(6, |_, _| true), None);
    assert_eq!(idle.take::<false>(6, |_, _| true), Some(("c", 5)));
    assert_eq!(idle.take::<false>(0, |v, _| *v != "b"), None);
    assert_eq!(idle.touched, 1);
}

// Line RG-X item M8-FIX-W6HSAP: `XIdle::make_room` tells which buffers the gives after it leave in
// the pool, beside other owners' idle ones; with the idle ones it takes out freed and only the kept
// ones given, the pool ends as after every give. Mutations caught: an order or a bound of its own
// (a buffer that alone passes the bound, the newest freed first, the idle ones not counted), an
// idle buffer that the gives free left in the pool, one that they keep taken out.
#[test]
fn make_room_and_the_kept_gives_end_as_every_give() {
    let mut random = Random::xorshift(0x9E37_79B9_7F4A_7C15);
    let mut rand = |below: usize| random.below(below);
    let cap = 100;
    let mut seen = [0usize; 2];
    let mut taken_out = 0;
    for case in 0..2_000 {
        let mut every = XIdle::new();
        let mut idle = XIdle::new();
        for i in 0..rand(5) {
            let bytes = rand(60);
            every.give(i, bytes, cap);
            idle.give(i, bytes, cap);
        }
        let touched: Vec<usize> = (0..rand(9)).map(|_| rand(120)).collect();
        let what = format!("case {case}: {touched:?} given to {:?}", idle.buffers);
        let mut left: Vec<usize> = Vec::new();
        for (i, &bytes) in touched.iter().enumerate() {
            left.extend(every.give(10 + i, bytes, cap).1);
        }
        let (kept, freed) = idle.make_room(&touched, cap);
        taken_out += freed.len();
        let mut gone = freed;
        for (i, (&bytes, &kept)) in touched.iter().zip(&kept).enumerate() {
            seen[usize::from(kept)] += 1;
            if kept {
                assert_eq!(idle.give(10 + i, bytes, cap), (true, vec![]), "{what}");
            } else {
                gone.push(10 + i);
            }
        }
        assert_eq!(idle.buffers, every.buffers, "{what}: the pool's end");
        assert_eq!(idle.touched, every.touched, "{what}: its bytes");
        left.sort_unstable();
        gone.sort_unstable();
        assert_eq!(gone, left, "{what}: what is freed");
    }
    assert!(seen.iter().all(|&n| n > 1_000), "both outcomes: {seen:?}");
    assert!(taken_out > 1_000, "idle buffers taken out: {taken_out}");
}

// A new buffer's bytes are zeros, also where its room held others, and where the kernel takes
// MADV_POPULATE_WRITE (Linux 5.14 on) its whole pages are resident before a byte is written, none
// past it.
#[test]
fn a_new_buffer_is_zeros_and_its_pages_are_resident() {
    let page = 4096;
    for length in [0, 1, page, 50 * page + 1000] {
        let mut used = vec![7u8; 60 * page];
        used.clear();
        x_fill_new(&mut used, length);
        assert_eq!(used.len(), length);
        assert!(used.iter().all(|&byte| byte == 0), "{length}");
    }
    #[cfg(all(target_os = "linux", target_env = "gnu", target_pointer_width = "64"))]
    {
        let page = rustix::param::page_size();
        let length = 50 * page;
        let mut new = Vec::with_capacity(X_MAPPED_BYTES);
        // Also where an arena's free chunk gave the room, with pages resident.
        x_return_unused(new.as_ptr(), X_MAPPED_BYTES);
        x_fill_new(&mut new, length);
        let (start, len) = x_whole_pages(new.as_ptr(), length).expect("whole pages");
        // The page at the buffer's end is touched by its last bytes.
        let (from, to) = (start.addr(), start.addr() + len);
        let resident = (from..to).step_by(page).filter(|&at| x_page_held(at));
        let resident = resident.count();
        assert!(!x_page_held(to + page));
        let other = start.with_addr(to + 2 * page);
        // SAFETY: a page of the buffer's room past its bytes; the advice changes no byte.
        let known = unsafe {
            rustix::mm::madvise(other, page, rustix::mm::Advice::LinuxPopulateWrite).is_ok()
        };
        assert_eq!(resident, if known { len / page } else { 0 });
    }
}
