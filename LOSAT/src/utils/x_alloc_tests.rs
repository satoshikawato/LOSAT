//! No NCBI counterpart: the bounds of the idle list of `x_alloc` on a list of the test's own (the
//! blocks' addresses are made up and never mapped; only the list's own mapping is real). The
//! allocator installed as a process's global allocator is tested in `tests/losat_alloc.rs`.

use super::large::{round, statm_of, statm_resident, statm_slot, Evict, Idle, Locked, State};

fn p() -> usize {
    assert!(super::large::ready(), "the kernel's page size");
    super::large::page()
}

/// A list holding blocks `(base, len)` in this order (the first is the oldest).
fn with_idle(blocks: &[(usize, usize)]) -> State {
    let mut st = State::new();
    for &(base, len) in blocks {
        assert!(st.push(base, len));
    }
    st
}

fn bases(st: &State) -> Vec<usize> {
    let mut v: Vec<usize> = st.idle().map(|b: Idle| b.base).collect();
    v.sort_unstable();
    v
}

#[test]
fn statm_second_field_is_resident_pages() {
    assert_eq!(statm_resident(b"52341 1234 567 89 0 4321 0\n"), Some(1234));
    assert_eq!(statm_resident(b"1 0 0"), Some(0));
    assert_eq!(statm_resident(b""), None);
    assert_eq!(statm_resident(b"52341"), None);
    assert_eq!(statm_resident(b"52341  12"), None);
    assert_eq!(statm_resident(b"52341 12x 3"), None);
    assert_eq!(statm_resident(b"1 99999999999999999999999999 3"), None);
}

#[test]
fn statm_descriptor_belongs_to_the_process_that_opened_it() {
    // not opened yet
    assert_eq!(statm_of(0, 4242), None);
    let s = statm_slot(4242, 7);
    assert_eq!(statm_of(s, 4242), Some(7));
    // a forked child (another process id) opens its own
    assert_eq!(statm_of(s, 4243), None);
    // unavailable stays unavailable in the process that found it so
    assert_eq!(statm_of(statm_slot(4242, -2), 4242), Some(-2));
    assert_eq!(statm_of(statm_slot(4242, -2), 4243), None);
    // the largest process id Linux gives (2^22) and descriptor numbers keep their halves apart
    let big = statm_slot(1 << 22, i32::MAX);
    assert_eq!(statm_of(big, 1 << 22), Some(i32::MAX));
    assert_eq!(statm_of(big, i32::MAX), None);
}

#[test]
fn round_is_whole_pages() {
    assert_eq!(round(1), Some(p()));
    assert_eq!(round(p()), Some(p()));
    assert_eq!(round(p() + 1), Some(2 * p()));
    assert_eq!(round(usize::MAX), None);
}

#[test]
fn take_picks_the_closest_block() {
    let pg = p();
    let mut st = with_idle(&[
        (0x10_0000, 4 * pg),
        (0x20_0000, 16 * pg),
        (0x30_0000, 8 * pg),
    ]);
    // the shortest block at least as long
    let b = st.take(6 * pg).expect("a block");
    assert_eq!((b.base, b.len), (0x30_0000, 8 * pg));
    // an exact length
    let b = st.take(4 * pg).expect("a block");
    assert_eq!((b.base, b.len), (0x10_0000, 4 * pg));
    // taking moves no count: a block counts as live once it is mapped
    assert_eq!((st.live, st.hw), (0, 0));
    st.went_live(6 * pg);
    st.went_live(4 * pg);
    assert_eq!((st.live, st.hw), (10 * pg, 10 * pg));
    // none long enough: the longest
    st.push(0x40_0000, 2 * pg);
    let b = st.take(32 * pg).expect("a block");
    assert_eq!((b.base, b.len), (0x20_0000, 16 * pg));
    assert_eq!(bases(&st), vec![0x40_0000]);
    assert_eq!(st.idle_bytes, 2 * pg);
    st.went_live(32 * pg);
    assert_eq!(st.hw, 42 * pg);
    // a block that went live and was freed lowers `live`, not the high water
    st.live -= 32 * pg;
    assert_eq!((st.live, st.hw), (10 * pg, 42 * pg));
    // an empty list gives nothing, and a request whose mapping fails counts nowhere
    let mut st = State::new();
    assert!(st.take(pg).is_none());
    assert_eq!((st.live, st.hw), (0, 0));
}

#[test]
fn removing_any_block_keeps_the_others() {
    let pg = p();
    let blocks: Vec<(usize, usize)> = (1..=6).map(|k| (k << 24, k * pg)).collect();
    for i in 0..blocks.len() {
        let mut st = with_idle(&blocks);
        let b = st.remove(i);
        assert_eq!((b.base, b.len), blocks[i]);
        let mut rest: Vec<usize> = blocks.iter().map(|&(base, _)| base).collect();
        rest.remove(i);
        assert_eq!(bases(&st), rest);
        assert_eq!(st.idle_bytes, (21 - (i + 1)) * pg);
    }
}

#[test]
fn lock_left_held_by_a_parent_process_starts_an_empty_list() {
    let pg = p();
    let list = Locked::new();
    {
        let mut st = list.lock(100);
        assert!(st.push(0x10_0000, 4 * pg));
        st.went_live(8 * pg);
    }
    // a thread of process 100 holds the lock in the middle of an update when the process forks
    let held = list.lock(100);
    std::mem::forget(held);
    // the child (another process ID) takes it and starts an empty list
    let mut st = list.lock(200);
    assert_eq!((st.n, st.idle_bytes, st.live, st.hw), (0, 0, 0, 0));
    assert!(st.push(0x20_0000, 2 * pg));
    drop(st);
    // a free lock keeps the list across processes (a fork while no thread held it)
    let st = list.lock(300);
    assert_eq!(bases(&st), vec![0x20_0000]);
}

#[test]
fn lock_serializes_the_threads_of_a_process() {
    let list = Locked::new();
    let pid = 4242;
    std::thread::scope(|s| {
        for _ in 0..8 {
            s.spawn(|| {
                for _ in 0..20_000 {
                    let mut st = list.lock(pid);
                    // a read and a write apart, so that a second holder would lose counts
                    let v = st.live;
                    std::hint::black_box(&v);
                    st.live = v + 1;
                }
            });
        }
    });
    assert_eq!(list.lock(pid).live, 8 * 20_000);
}

#[test]
fn list_grows_past_its_first_page() {
    let pg = p();
    let count = 3 * pg / std::mem::size_of::<Idle>() + 7;
    let mut st = State::new();
    for i in 0..count {
        assert!(st.push((i + 1) * 0x1000_0000, pg));
    }
    assert_eq!(st.n, count);
    assert_eq!(st.idle_bytes, count * pg);
    let expected: Vec<usize> = (0..count).map(|i| (i + 1) * 0x1000_0000).collect();
    assert_eq!(bases(&st), expected);
    // removal moves the last block into the hole; every other block stays
    let gone = st.remove(0);
    assert_eq!(gone.base, 0x1000_0000);
    assert_eq!(bases(&st), expected[1..].to_vec());
}

#[test]
fn capacity_bound_unmaps_the_oldest_first() {
    let pg = p();
    let mut st = with_idle(&[(0xa000_0000, 4 * pg), (0xb000_0000, 4 * pg)]);
    st.live = 6 * pg;
    st.hw = 10 * pg;
    let mut ev = Evict::new();
    assert!(st.trim(&mut ev));
    assert_eq!(ev.blocks(), &[(0xa000_0000, 4 * pg)]);
    assert_eq!(bases(&st), vec![0xb000_0000]);
    assert_eq!(st.live + st.idle_bytes, st.hw);
    // within the bound: nothing goes
    let mut ev = Evict::new();
    assert!(st.trim(&mut ev));
    assert!(ev.blocks().is_empty());
}

#[test]
fn capacity_bound_goes_on_after_a_full_batch() {
    let pg = p();
    let blocks: Vec<(usize, usize)> = (0..40).map(|i| ((i + 1) * 0x1_0000_0000, pg)).collect();
    let mut st = with_idle(&blocks);
    let mut ev = Evict::new();
    assert!(!st.trim(&mut ev));
    // the oldest go first
    let first: Vec<usize> = ev.blocks().iter().map(|b| b.0).collect();
    assert_eq!(
        first,
        blocks[..first.len()]
            .iter()
            .map(|b| b.0)
            .collect::<Vec<_>>()
    );
    let mut ev = Evict::new();
    assert!(st.trim(&mut ev));
    assert_eq!(first.len() + ev.blocks().len(), 40);
    assert_eq!((st.n, st.idle_bytes), (0, 0));
}

#[test]
fn resident_bound_follows_the_runs_own_high_water() {
    let pg = p();
    let (a, b) = (0xa000_0000, 0xb000_0000);
    // the first reading sets the high water outside the idle list: 20 - 8 = 12 pages, so the 8
    // idle pages are over it and go, the oldest first
    let mut st = with_idle(&[(a, 4 * pg), (b, 4 * pg)]);
    let mut ev = Evict::new();
    assert!(st.rss_bound(20 * pg, 0, &mut ev));
    assert_eq!(st.h, 12 * pg);
    assert_eq!(ev.blocks(), &[(a, 4 * pg), (b, 4 * pg)]);
    assert_eq!(st.n, 0);

    // under the high water: nothing goes, and the high water stays
    let mut st = with_idle(&[(a, 4 * pg), (b, 4 * pg)]);
    st.h = 16 * pg;
    let mut ev = Evict::new();
    assert!(!st.rss_bound(14 * pg, 0, &mut ev));
    assert_eq!(st.h, 16 * pg);
    assert!(ev.blocks().is_empty());

    // the bytes the event is about to add count: 14 + 3 > 16, one block covers the excess
    let mut ev = Evict::new();
    assert!(st.rss_bound(14 * pg, 3 * pg, &mut ev));
    assert_eq!(ev.blocks(), &[(a, 4 * pg)]);
    assert_eq!(bases(&st), vec![b]);

    // the resident bytes outside the idle list raise the high water; at a new high the idle
    // block's pages are over it
    let mut ev = Evict::new();
    assert!(st.rss_bound(30 * pg, 0, &mut ev));
    assert_eq!(st.h, 26 * pg);
    assert_eq!(ev.blocks(), &[(b, 4 * pg)]);
    assert_eq!(st.n, 0);

    // with nothing idle there is nothing to give back
    let mut st = State::new();
    let mut ev = Evict::new();
    assert!(!st.rss_bound(10 * pg, 10 * pg, &mut ev));
    assert_eq!(st.h, 10 * pg);
}
