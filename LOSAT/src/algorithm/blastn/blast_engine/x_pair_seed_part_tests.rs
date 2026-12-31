use super::super::super::{
    advance_diag_table_offset, x_diag_lv::LvSeeds, QueryContext, UngappedData,
};
use super::super::copy_hash;
use super::*;
use crate::utils::thread_wait_tests::{wait_for, Signal};

struct Lcg(u64);
impl Lcg {
    fn next(&mut self) -> u64 {
        self.0 = self
            .0
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        self.0 >> 33
    }
    fn below(&mut self, n: u64) -> u64 {
        self.next() % n.max(1)
    }
}

type HashState = (
    Vec<u32>,
    Vec<(i32, i32, bool, i32, u32)>,
    u32,
    u32,
    i32,
    Vec<i32>,
    Vec<super::super::super::x_diag_lv::LvLast>,
);

/// Everything of a table a later seed can read: the heads, the cells up to
/// the occupancy, the occupancy, the capacity, the offset, the level bounds and the memo
/// (LOSAT_X_DIAGLV2).
fn hash_state(h: &DiagHashTable) -> HashState {
    assert_eq!(
        h.chain.len(),
        h.capacity as usize,
        "capacity and chain length"
    );
    (
        h.backbone.clone(),
        h.chain[..h.occupancy as usize]
            .iter()
            .map(|c| (c.diag, c.level, c.hit_saved, c.hit_len, c.next))
            .collect(),
        h.occupancy,
        h.capacity,
        h.offset,
        h.max_level.clone(),
        h.x_last.clone(),
    )
}

// A seed outcome of the one-hit fold, as `fold` takes it: the retrieve, the `last_hit`
// test, then an insert of a seed that is extended below the cutoff (`hit_len` =
// `s_end_pos - s_off_pos`, not saved) or above it (a hit; the ungapped end, saved).
#[derive(Clone, Copy, Debug)]
struct Op {
    diag: i32,
    s_off_pos: i32,
    s_end_pos: i32,
    pass: bool,
    ungapped_end: i32,
}

/// The seed of op `index`: its diagonal as `s - q`.
fn seed_of(index: usize, op: &Op) -> Seed {
    const Q0: i64 = 1 << 20;
    Seed {
        context: index as u32,
        q: Q0 as u32,
        s: (Q0 + i64::from(op.diag)) as u32,
        s_range: 0,
    }
}

fn last_hit<const MEMO: bool>(hash: &DiagHashTable, op: &Op) -> i32 {
    let found = if hash.x_lv_on() {
        hash.retrieve_below::<MEMO>(op.diag, &LvSeeds::new(false, 11, 0), op.s_off_pos as usize)
    } else {
        hash.retrieve(op.diag)
    };
    found.map_or(0, |(level, _, _)| level)
}

/// The reference: op after op on one table; the hits are op indices. With `MEMO` it reads
/// and keeps the table's memo (LOSAT_X_DIAGLV2) as the folds of a strips stage do, without it
/// neither, as the reference fold.
fn reference<const MEMO: bool>(
    hash: &mut DiagHashTable,
    ops: &[Op],
    first: usize,
    window: i32,
) -> Vec<usize> {
    let insert = if MEMO {
        DiagHashTable::insert_memo
    } else {
        DiagHashTable::insert_plain
    };
    let mut hits = Vec::new();
    for (k, op) in ops.iter().enumerate() {
        if op.s_off_pos < last_hit::<MEMO>(hash, op) {
            continue;
        }
        if op.pass {
            hits.push(first + k);
            insert(
                hash,
                op.diag,
                op.ungapped_end,
                0,
                true,
                op.s_off_pos,
                window,
            );
        } else {
            insert(
                hash,
                op.diag,
                op.s_end_pos,
                op.s_end_pos - op.s_off_pos,
                false,
                op.s_off_pos,
                window,
            );
        }
    }
    hits
}

/// A hit of context 0 whose seed's query offset is `index` (the hit's identity here).
fn hit_of(index: usize) -> UngappedHit {
    let ctx = QueryContext {
        query_idx: 0,
        frame: 1,
        query_offset: 0,
        len: 0,
        masks: Vec::new(),
    };
    let ungapped = UngappedData {
        q_start: 0,
        s_start: 0,
        length: 0,
        score: 0,
    };
    UngappedHit::saved(0, &ctx, index, 0, &ungapped)
}

// No NCBI counterpart (X_HITS_MAX, decision X-68-3): the merge of a stage whose hits would fill
// the list (here this thread's bound of 50, `XHitsMaxGuard`) puts them after the list's own
// through `x_push_ungapped`, which stops at the bound: the list ends full, with no panic, its
// capacity within the bound, also where a partition is full (its keys past its hits have none,
// as a fold that `x_push_ungapped` refused leaves them). A stage one below the bound keeps the
// strips' order, its capacity cut at the bound. On the code before the bound the list took every
// hit (and a full partition's keys with no hit ended in an index panic).
#[test]
fn a_stage_that_would_fill_the_list_leaves_it_full() {
    let _bound = super::super::super::XHitsMaxGuard::set(50);
    // partitions of `sizes` hits (keys ascending in strip 0), `extra` keys with no hit in the
    // first, and `before` hits already in a list of capacity `capacity`
    let run = |sizes: &[usize], extra: usize, before: usize, capacity: usize| {
        let mut states: Vec<PartState> = sizes.iter().map(|_| PartState::new()).collect();
        let mut index = 0usize;
        for (p, &size) in sizes.iter().enumerate() {
            for _ in 0..size {
                states[p].out.hit_keys.push(index as u64);
                states[p].hits.push(hit_of(index));
                index += 1;
            }
        }
        for k in 0..extra {
            states[0].out.hit_keys.push((index + k) as u64);
        }
        let mut hits: Vec<UngappedHit> = Vec::with_capacity(capacity);
        hits.extend((0..before).map(|i| hit_of(1_000_000 + i)));
        let mut hash = DiagHashTable::new(16);
        let (mut order, mut apps) = (Vec::new(), Vec::new());
        merge(
            StageHashes::one(&mut hash),
            &mut hits,
            &mut states,
            1,
            &mut order,
            &mut apps,
        );
        assert!(hits.capacity() <= 50, "capacity {}", hits.capacity());
        hits.iter()
            .map(|hit| hit.seed_q_off as usize)
            .collect::<Vec<usize>>()
    };
    let full = run(&[15, 15, 15], 0, 10, 10);
    assert_eq!(full.len(), 50);
    assert!(full[..10].iter().all(|&q| q >= 1_000_000));
    let full = run(&[50, 3], 10, 0, 0);
    assert_eq!(full.len(), 50);
    let below = run(&[15, 15, 15], 0, 4, 30);
    assert_eq!(below.len(), 49);
    let mut want: Vec<usize> = (0..4).map(|i| 1_000_000 + i).collect();
    want.extend(0..45);
    assert_eq!(below, want);
}

// Copies of the partitions' lists as the merge takes them (it empties them, `PartHits`).
fn lists_of(states: &[PartState]) -> Vec<PartHits> {
    states
        .iter()
        .map(|st| PartHits::of(st.hits.clone(), st.out.hit_keys.clone()))
        .collect()
}

// No NCBI counterpart (LOSAT_X_PAIRPARMERGE, LOSAT_X_BNMAPPED): the merge gives the pages of the
// partitions' lists back as it reads them, only those, and reads no key of the next range, whose
// page that range may have given back: two partitions of 200,000 hits in mapped lists, 64 strips.
// While strip 32 of 64 is put on one thread, the page of a hit of strip 8 is gone and that of one of
// strip 56 is there; on a pool of 3 threads the hits come in the order of their keys, and then none
// of the lists' inner pages is left. Lists held to the end of the merge had both pages.
#[test]
#[cfg(all(target_os = "linux", target_env = "gnu", target_pointer_width = "64"))]
fn the_merge_gives_the_partitions_pages_back_as_it_reads_them() {
    use crate::utils::x_mapped::{x_page_held, x_reserve_mapped};
    let (n, strips) = (200_000usize, 64usize);
    let make = || -> Vec<PartHits> {
        (0..2)
            .map(|p| {
                let (mut hits, mut keys) = (Vec::new(), Vec::new());
                x_reserve_mapped(&mut hits, n);
                x_reserve_mapped(&mut keys, n);
                for j in 0..n {
                    let strip = j * strips / n;
                    keys.push(((strip as u64) << 32) | (2 * j + p) as u64);
                    hits.push(hit_of(2 * j + p));
                }
                PartHits::of(hits, keys)
            })
            .collect()
    };
    let resident = |lists: &[PartHits], j: usize| {
        lists.iter().any(|list| {
            x_page_held(list.hits.as_ptr().wrapping_add(j) as usize)
                || x_page_held(list.keys.as_ptr().wrapping_add(j) as usize)
        })
    };
    let lists = make();
    let (mut cur, mut put, mut seen) = (vec![0; 2], 0usize, false);
    hits_of_strips(
        &lists,
        0..strips,
        &mut cur,
        &[n; 2],
        &mut Vec::new(),
        |hit| {
            assert_eq!(hit.seed_q_off as usize, put);
            if put == n {
                // (the first hit of strip 32)
                assert!(!resident(&lists, n / 8), "the hits read are given back");
                assert!(resident(&lists, n - n / 8), "those to read are there");
                seen = true;
            }
            put += 1;
        },
    );
    assert!(seen && put == 2 * n);
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(3)
        .build()
        .unwrap();
    let (lists, mut hits) = (make(), Vec::new());
    pool.install(|| hits_by_strips_on_pool(&mut hits, &lists, strips, 6));
    assert!(hits.iter().map(|hit| hit.seed_q_off as usize).eq(0..2 * n));
    for j in [n / 20, n / 4 + n / 20, n / 2 + n / 20, n - n / 20] {
        assert!(!resident(&lists, j), "hit {j}");
    }
}

// No NCBI counterpart (LOSAT_X_PAIRPARMERGE, LOSAT_X_BNMAPPED): the pages that hold the hits of two
// ranges go back too, on a pool and on one thread: 16 partitions of 20,000 hits in mapped lists, cut into
// 200 ranges of a strip each, so that a range has 100 hits of a partition, less than a page of 4 KiB. After the
// merge no page of the lists is held but for the 64 KiB at both ends of each, which the test leaves
// out (a list's first and last pages may stay). On the pool, ranges that gave back only the pages
// whole inside them left all of these.
#[test]
#[cfg(all(target_os = "linux", target_env = "gnu", target_pointer_width = "64"))]
fn the_pages_between_two_ranges_of_the_merge_go_back() {
    use crate::utils::x_mapped::{x_page_held, x_reserve_mapped};
    let (parts, n, strips) = (16usize, 20_000usize, 200usize);
    let make = || -> Vec<PartHits> {
        (0..parts)
            .map(|p| {
                let (mut hits, mut keys) = (Vec::new(), Vec::new());
                x_reserve_mapped(&mut hits, 40_000);
                x_reserve_mapped(&mut keys, 140_000);
                for j in 0..n {
                    let strip = j * strips / n;
                    keys.push(((strip as u64) << 32) | (parts * j + p) as u64);
                    hits.push(hit_of(parts * j + p));
                }
                PartHits::of(hits, keys)
            })
            .collect()
    };
    let held = |lists: &[PartHits]| -> usize {
        // (the system's page is at most 64 KiB: `PartHits::give_back`)
        let inner = |base: usize, bytes: usize| {
            (base + (1 << 16)..(base + bytes).saturating_sub(1 << 16))
                .step_by(4096)
                .filter(|&at| x_page_held(at))
                .count()
        };
        lists
            .iter()
            .map(|list| {
                inner(list.hits.as_ptr() as usize, n * size_of::<UngappedHit>())
                    + inner(list.keys.as_ptr() as usize, n * size_of::<u64>())
            })
            .sum()
    };
    let lists = make();
    assert!(held(&lists) > parts * 100, "the lists are there before");
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(3)
        .build()
        .unwrap();
    let mut hits = Vec::new();
    pool.install(|| hits_by_strips_on_pool(&mut hits, &lists, strips, strips));
    let in_order = |hits: &[UngappedHit]| {
        assert!(hits
            .iter()
            .map(|hit| hit.seed_q_off as usize)
            .eq(0..parts * n));
    };
    in_order(&hits);
    assert_eq!(held(&lists), 0, "on a pool");
    let (lists, mut hits) = (make(), Vec::new());
    hits_by_strips_here(&mut hits, &lists, strips, &mut Vec::new());
    in_order(&hits);
    assert_eq!(held(&lists), 0, "on one thread");
}

// No NCBI counterpart (LOSAT_X_PAIRPARMERGE, LOSAT_X_BNMAPPED): the merge of a stage of several NCBI
// batches is one merge of the partitions of all of them (`SeedParts`): 200,000 hits, four fifths of
// one batch and a fifth of another, 4 mapped partitions each, 64 strips that have hits of both. The
// hits come in the order of the scan whatever their batch, no page of any partition is held after it
// (but for the 64 KiB at both ends of a list), and no batch's hash changes, as nothing was appended.
// The lists keep their room: the next stage, of another pair of the 3 batches, folds into them. On a
// pool of 3 threads and on one thread. A merge of each batch by itself put the hits batch after batch.
#[test]
#[cfg(all(target_os = "linux", target_env = "gnu", target_pointer_width = "64"))]
fn the_merge_of_several_batches_gives_all_their_pages_back() {
    use crate::utils::x_mapped::{x_page_held, x_reserve_mapped};
    let (per_batch, total, strips) = (4usize, 200_000usize, 64usize);
    // (each partition's hits and keys: the address, the bytes written)
    let written = |states: &[PartState]| -> Vec<(usize, usize)> {
        (states.iter())
            .flat_map(|st| {
                let (hits, keys) = (&st.hits, &st.out.hit_keys);
                [
                    (hits.as_ptr() as usize, size_of_val(&hits[..])),
                    (keys.as_ptr() as usize, size_of_val(&keys[..])),
                ]
            })
            .collect()
    };
    let held = |lists: &[(usize, usize)]| -> usize {
        // (the system's page is at most 64 KiB: `PartHits::give_back`)
        (lists.iter())
            .flat_map(|&(at, bytes)| {
                (at + (1 << 16)..(at + bytes).saturating_sub(1 << 16)).step_by(4096)
            })
            .filter(|&at| x_page_held(at))
            .count()
    };
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(3)
        .build()
        .unwrap();
    let mut states: Vec<PartState> = (0..2 * per_batch).map(|_| PartState::new()).collect();
    let mut hashes: Vec<DiagHashTable> = (0..3).map(|_| DiagHashTable::new(16)).collect();
    for (searched, on_pool) in [([0, 2], true), ([1, 2], false), ([0, 1], true)] {
        for (p, st) in states.iter_mut().enumerate() {
            st.reset();
            st.batch = searched[p / per_batch];
            x_reserve_mapped(&mut st.hits, 40_000);
            x_reserve_mapped(&mut st.out.hit_keys, 140_000);
        }
        for index in 0..total {
            let of_second = usize::from(index % 5 == 4);
            let st = &mut states[of_second * per_batch + index / 5 % per_batch];
            let strip = (index * strips / total) as u64;
            st.out.hit_keys.push((strip << 32) | index as u64);
            st.hits.push(hit_of(index));
        }
        let lists = written(&states);
        assert!(held(&lists) > 1_000, "the lists are there before");
        let before: Vec<HashState> = hashes.iter().map(hash_state).collect();
        let mut hits = Vec::new();
        let mut run = || {
            merge(
                StageHashes::of_searched(&mut hashes, &searched),
                &mut hits,
                &mut states,
                strips,
                &mut Vec::new(),
                &mut Vec::new(),
            );
        };
        if on_pool {
            pool.install(run);
        } else {
            run();
        }
        assert!(hits.iter().map(|hit| hit.seed_q_off as usize).eq(0..total));
        assert_eq!(
            held(&lists),
            0,
            "batches {searched:?}, on a pool: {on_pool}"
        );
        assert!(before.into_iter().eq(hashes.iter().map(hash_state)));
        assert!(states.iter().all(|st| st.hits.capacity() >= 40_000));
    }
}

// No NCBI counterpart (LOSAT_X_PAIRPARMERGE): the ranges of the merge on the pool (`range_bounds`).
// Where the strips have equal hits the ranges have as many strips each (32 partitions of 3,125 hits, 2,048 strips, 64
// ranges). Where half of the hits of 4 partitions of 25,000 lie in 10 strips of 1,000, no range of 50
// has more than twice the mean or, if that is more, one strip's hits (ranges of equal strips had one of half the
// hits). The bounds ascend from 0 to the strips, each with the lists' first hits at or after it, also
// for more ranges than strips, for lists without hits and for no list.
#[test]
fn the_ranges_of_the_merge_have_about_equal_hits() {
    let check = |of_list: &[usize], parts: usize, strips: usize, ranges: usize| -> Vec<usize> {
        let lists: Vec<PartHits> = (0..parts)
            .map(|_| {
                let keys = of_list
                    .iter()
                    .enumerate()
                    .map(|(j, &strip)| ((strip as u64) << 32) | j as u64);
                PartHits::of((0..of_list.len()).map(hit_of).collect(), keys.collect())
            })
            .collect();
        let (bounds, starts) = range_bounds(&lists, strips, ranges);
        assert_eq!((bounds[0], bounds[bounds.len() - 1]), (0, strips));
        assert!(bounds.windows(2).all(|w| w[0] < w[1]), "the bounds ascend");
        let before = |bound: usize| of_list.iter().filter(|&&strip| strip < bound).count();
        for (&bound, first) in bounds.iter().zip(&starts) {
            assert_eq!(first, &vec![before(bound); parts], "strip {bound}");
        }
        assert_eq!(starts.len(), bounds.len());
        bounds
            .windows(2)
            .map(|w| parts * (before(w[1]) - before(w[0])))
            .collect()
    };
    let even: Vec<usize> = (0..3_125).map(|j| j * 2_048 / 3_125).collect();
    let hits = check(&even, 32, 2_048, 64);
    assert_eq!(hits.len(), 64);
    assert!(hits.iter().all(|&n| n.abs_diff(100_000 / 64) <= 32));
    let skewed: Vec<usize> = (0..25_000)
        .map(|j| match j {
            0..6_250 => j * 200 / 6_250,
            6_250..18_750 => 200 + (j - 6_250) * 10 / 12_500,
            _ => 210 + (j - 18_750) * 790 / 6_250,
        })
        .collect();
    let hits = check(&skewed, 4, 1_000, 50);
    let (mean, strip) = (100_000 / 50, 50_000 / 10);
    let most = *hits.iter().max().unwrap();
    assert!(most <= strip.max(2 * mean), "{most} hits in a range");
    assert!(hits.len() <= 100, "{} ranges", hits.len());
    check(&skewed, 4, 1_000, 5_000);
    check(&[], 3, 1_000, 50);
    check(&[], 0, 7, 50);
}

// No NCBI counterpart (LOSAT_X_PAIRPARMERGE): the ranges of the merge whose pages go back
// (`RangesRead`): never one that a range before it still reads, each once, all of them by the end, in
// at most `STEPS` steps and one more: random hit counts, some ranges empty, ended in random orders.
#[test]
fn a_range_goes_back_once_and_after_every_range_before_it() {
    let mut rng = Lcg(0x2601_0041);
    for round in 0..200u64 {
        let ranges = 1 + (rng.next() % 60) as usize;
        let mut before = vec![0usize];
        for _ in 0..ranges {
            let hits = if round % 4 == 0 { 0 } else { rng.next() % 5 };
            before.push(before[before.len() - 1] + hits as usize);
        }
        let mut order: Vec<usize> = (0..ranges).collect();
        for i in (1..ranges).rev() {
            order.swap(i, (rng.next() % (i as u64 + 1)) as usize);
        }
        let (mut read, mut ended) = (RangesRead::new(ranges), vec![false; ranges]);
        let (mut back, mut steps) = (0usize, 0usize);
        for r in order {
            ended[r] = true;
            if let Some(of) = read.take_back(r, &before) {
                assert_eq!(of.start, back, "each range once, in order");
                assert!(of.end > of.start && ended[..of.end].iter().all(|&e| e));
                (back, steps) = (of.end, steps + 1);
            }
        }
        assert_eq!(back, ranges);
        assert!(steps <= RangesRead::STEPS + 1, "{steps} steps");
    }
}

// No NCBI counterpart (LOSAT_X_BNMAPPED): the merge of a stage grows its list as the seed stages'
// pushes do (`x_reserve_ungapped` with `x_bn_mapped()`), so that a long list is a mapped buffer
// and goes back to the system when the chunk's gapped stage has read it, whichever way the hits came:
// 40,000 hits (1.25 MiB, past the 1 MiB from which a buffer is mapped) put after an empty list on a
// pool of two threads (`hits_by_strips_on_pool`), on this thread (`hits_by_strips_here`) and by
// `merge` give the capacity of that growth.
#[test]
fn the_merge_grows_its_list_as_the_pushes_do() {
    let strips = 4;
    let mut states: Vec<PartState> = (0..2).map(|_| PartState::new()).collect();
    for index in 0..40_000usize {
        let st = &mut states[index % 2];
        st.out
            .hit_keys
            .push((((index / 10_000) as u64) << 32) | (index % 10_000) as u64);
        st.hits.push(hit_of(index));
    }
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(2)
        .build()
        .unwrap();
    let mut on_pool = Vec::new();
    pool.install(|| hits_by_strips_on_pool(&mut on_pool, &lists_of(&states), strips, 4));
    let mut here = Vec::new();
    hits_by_strips_here(&mut here, &lists_of(&states), strips, &mut Vec::new());
    let mut merged = Vec::new();
    let mut hash = DiagHashTable::new(16);
    merge(
        StageHashes::one(&mut hash),
        &mut merged,
        &mut states,
        strips,
        &mut Vec::new(),
        &mut Vec::new(),
    );
    let mut want = Vec::new();
    super::super::super::x_reserve_ungapped(&mut want, 40_000, super::super::super::x_bn_mapped());
    for (name, hits) in [("pool", &on_pool), ("here", &here), ("merge", &merged)] {
        assert_eq!(
            (hits.len(), hits.capacity()),
            (40_000, want.capacity()),
            "{name}"
        );
    }
}

// LOSAT_X_PAIRPARMERGE: `hits_by_strips_on_pool` on pools of 2, 3 and 8 threads, cut into 1,
// 2, 7, one per strip and more ranges than strips, and `hits_by_strips_here` off a pool (its
// `runs` left over from the stage before), put the hits after those already in the list in
// the order of `merge`'s sort of all of them (the same states): random stages of 1 to 9
// partitions whose keys ascend, 1 to 300 strips, strips without hits, an empty partition.
#[test]
fn hits_by_strips_is_the_sort_of_merge() {
    let mut rng = Lcg(0xA15_5EED);
    let mut runs: Vec<(u64, u32, u32)> = Vec::new();
    let pools: Vec<rayon::ThreadPool> = [2, 3, 8]
        .iter()
        .map(|&t| {
            rayon::ThreadPoolBuilder::new()
                .num_threads(t)
                .build()
                .unwrap()
        })
        .collect();
    for round in 0..48u64 {
        let parts = 1 + (rng.next() % 9) as usize;
        let strips = 1 + (rng.next() % 300) as usize;
        let mut states: Vec<PartState> = (0..parts).map(|_| PartState::new()).collect();
        let mut index = 0usize;
        for strip in 0..strips {
            // a strip of `seeds` seeds in scan order, a third of them without a hit
            let seeds = rng.next() % 40;
            for pos in 0..seeds {
                if rng.next().is_multiple_of(3) {
                    continue;
                }
                let mut p = (rng.next() % parts as u64) as usize;
                if parts >= 3 && round % 2 == 0 && p == parts - 1 {
                    p = 0;
                }
                states[p].out.hit_keys.push(((strip as u64) << 32) | pos);
                states[p].hits.push(hit_of(index));
                index += 1;
            }
        }
        let before: Vec<UngappedHit> = (0..(round % 3) as usize)
            .map(|i| hit_of(1_000_000 + i))
            .collect();
        // `merge`'s sort
        let mut order: Vec<(u64, u32, u32)> = Vec::new();
        for (p, st) in states.iter().enumerate() {
            order.extend(
                st.out
                    .hit_keys
                    .iter()
                    .enumerate()
                    .map(|(j, &key)| (key, p as u32, j as u32)),
            );
        }
        order.sort_unstable();
        let mut want: Vec<usize> = before.iter().map(|h| h.seed_q_off as usize).collect();
        want.extend(
            order
                .iter()
                .map(|&(_, p, j)| states[p as usize].hits[j as usize].seed_q_off as usize),
        );
        for pool in &pools {
            for ranges in [1, 2, 7, strips, 4 * strips] {
                let got = pool.install(|| {
                    let mut hits = before.clone();
                    hits_by_strips_on_pool(&mut hits, &lists_of(&states), strips, ranges);
                    hits
                });
                let got: Vec<usize> = got.iter().map(|h| h.seed_q_off as usize).collect();
                assert_eq!(
                    got,
                    want,
                    "round {round}: {parts} partitions, {strips} strips, {ranges} ranges, {} threads",
                    pool.current_num_threads()
                );
            }
        }
        let mut hits = before.clone();
        hits_by_strips_here(&mut hits, &lists_of(&states), strips, &mut runs);
        let got: Vec<usize> = hits.iter().map(|h| h.seed_q_off as usize).collect();
        assert_eq!(
            got, want,
            "round {round}: {parts} partitions, {strips} strips, this thread"
        );
    }
}

/// The same ops as a partitioned stage: strips cut at `cuts`, `parts` partitions on
/// `threads` threads (in a pool of that many). `nested` runs a parallel iterator inside
/// every scan and fold call. With `owner_waits` a fold on the owner's thread first waits
/// until a helper has folded in this stage (100 us at a time, 200 ms at most in the stage),
/// so that the helpers get to fold on any machine (even on one CPU, or on a loaded one,
/// where the owner could otherwise fold the whole stage before a helper job starts). `home`: LOSAT_X_PAIRPARHOME's way of sharing the folds.
/// Returns the hits (op indices), the stage's counters and the number of threads that
/// folded.
#[allow(clippy::too_many_arguments)]
fn partitioned(
    pool: &rayon::ThreadPool,
    hash: &mut DiagHashTable,
    scratch: &mut PartScratch,
    ops: &[Op],
    first: usize,
    cuts: &[usize],
    parts: usize,
    ahead: usize,
    window: i32,
    nested: bool,
    owner_waits: bool,
    home: bool,
) -> (Vec<usize>, PartStats, usize) {
    let threads = pool.current_num_threads();
    partitioned_on(
        pool,
        threads,
        None,
        hash,
        scratch,
        ops,
        first,
        cuts,
        parts,
        ahead,
        window,
        nested,
        owner_waits,
        home,
    )
}

/// How `partitioned_on` slows a participant down.
#[derive(Clone, Copy, Debug)]
enum Slow {
    /// every scan call on this pool thread sleeps 1 ms first
    Scans(usize),
    /// the first scan on the owner's thread holds the stage (`hold_until_helpers_leave`)
    OwnerFirstScan,
}

/// (`Slow::OwnerFirstScan`) The owner's first scan begun, a helper's scan begun, and the other
/// threads of the pool that ran a job of `hold_until_helpers_leave`'s `spawn_broadcast`.
#[derive(Default)]
struct Scans {
    owner_scanned: bool,
    helper_scanned: bool,
    others: usize,
}

/// `Slow::OwnerFirstScan`, on the owner's thread in its first scan (no partition can fold
/// past that strip, so the stage makes no progress once the helpers have scanned the strips
/// the window lets them): waits until a helper has started a scan (it is in the stage; a
/// helper's scans wait for the owner's first one, so that the helpers cannot do the whole
/// stage before the owner holds a strip), then until every other thread of the pool has run
/// a job of `spawn_broadcast`. A helper's thread runs that job only once its participant has
/// returned (the participants of these stages make no rayon calls, the test's scans and
/// folds none without `nested`), and while the owner holds the strip a helper returns only
/// through the stall exit, so the hold ends after every helper that came has left; how soon
/// the OS runs the helpers does not matter. The owner's own job runs after the hold. The waits
/// block (`Signal`) and give up only after a minute (a stall exit that never fires, or a
/// participant that never comes), and `partitioned_in` then fails the test instead of hanging.
fn hold_until_helpers_leave(pool: &rayon::ThreadPool, scans: &Arc<Signal<Scans>>) {
    scans.wait_until(|scans| scans.helper_scanned);
    let owner = rayon::current_thread_index();
    let ran = Arc::clone(scans);
    pool.spawn_broadcast(move |ctx| {
        if Some(ctx.index()) != owner {
            ran.update(|scans| scans.others += 1);
        }
    });
    let threads = pool.current_num_threads();
    scans.wait_until(|scans| scans.others + 1 >= threads);
}

/// `partitioned` with the stage's thread count given (`threads` participants whatever the
/// pool's size) and a participant slowed down as `slow` says.
#[allow(clippy::too_many_arguments)]
fn partitioned_on(
    pool: &rayon::ThreadPool,
    threads: usize,
    slow: Option<Slow>,
    hash: &mut DiagHashTable,
    scratch: &mut PartScratch,
    ops: &[Op],
    first: usize,
    cuts: &[usize],
    parts: usize,
    ahead: usize,
    window: i32,
    nested: bool,
    owner_waits: bool,
    home: bool,
) -> (Vec<usize>, PartStats, usize) {
    partitioned_with(
        pool,
        threads,
        slow,
        hash,
        scratch,
        ops,
        first,
        cuts,
        parts,
        ahead,
        window,
        nested,
        owner_waits,
        home,
        // (a test that asks for pieces asks for the lists' stage they replace)
        scratch.x_pieces.is_some_and(|k| k > 0),
    )
}

/// `partitioned_on`; with `lists` the stage of LOSAT_X_DCSEEDLEAN (`seed_stage_part_lists`):
/// the folds do not record their buckets (`insert_t` without `TRACK`) and the home stage
/// scans the strips into the partitions' lists (`PartSink`), or with `home` and
/// `scratch.x_pieces` `Some(k)` (k > 0) into pieces of `k` seeds (LOSAT_X_SEEDPIECE,
/// `piece::seed_stage_pieces`; the scan stops at the first seed a piece has no room for and
/// goes on from it).
#[allow(clippy::too_many_arguments)]
fn partitioned_with(
    pool: &rayon::ThreadPool,
    threads: usize,
    slow: Option<Slow>,
    hash: &mut DiagHashTable,
    scratch: &mut PartScratch,
    ops: &[Op],
    first: usize,
    cuts: &[usize],
    parts: usize,
    ahead: usize,
    window: i32,
    nested: bool,
    owner_waits: bool,
    home: bool,
    lists: bool,
) -> (Vec<usize>, PartStats, usize) {
    let pieces = if lists && home {
        scratch.x_pieces.filter(|&k| k > 0)
    } else {
        None
    };
    partitioned_in(
        pool,
        threads,
        slow,
        hash,
        scratch,
        ops,
        first,
        cuts,
        parts,
        ahead,
        window,
        nested,
        owner_waits,
        home,
        lists,
        pieces,
    )
}

/// `partitioned_with` with the pieces given (`None`: the strips' lists).
#[allow(clippy::too_many_arguments)]
fn partitioned_in(
    pool: &rayon::ThreadPool,
    threads: usize,
    slow: Option<Slow>,
    hash: &mut DiagHashTable,
    scratch: &mut PartScratch,
    ops: &[Op],
    first: usize,
    cuts: &[usize],
    parts: usize,
    ahead: usize,
    window: i32,
    nested: bool,
    owner_waits: bool,
    home: bool,
    lists: bool,
    pieces: Option<usize>,
) -> (Vec<usize>, PartStats, usize) {
    let folders = Mutex::new(std::collections::BTreeSet::new());
    let helper_folded = AtomicBool::new(false);
    let owner_waited = AtomicUsize::new(0);
    let scans = Arc::new(Signal::<Scans>::default());
    let result = pool.install(|| {
        let owner = rayon::current_thread_index();
        let slow_scans = match slow {
            Some(Slow::Scans(t)) => Some(t),
            _ => None,
        };
        let before_scan = || {
            if slow_scans.is_some() && rayon::current_thread_index() == slow_scans {
                std::thread::sleep(std::time::Duration::from_millis(1));
            }
            if matches!(slow, Some(Slow::OwnerFirstScan)) {
                if rayon::current_thread_index() != owner {
                    scans.wait_until(|scans| scans.owner_scanned);
                    scans.update(|scans| scans.helper_scanned = true);
                } else if scans.update(|scans| !std::mem::replace(&mut scans.owner_scanned, true)) {
                    hold_until_helpers_leave(pool, &scans);
                }
            }
            if nested {
                use rayon::prelude::*;
                let sum: u64 = (0..64u64).into_par_iter().map(|v| v * v).sum();
                assert_eq!(sum, 85344);
            }
        };
        let scan = |i: usize, out: &mut Vec<Seed>| {
            before_scan();
            for k in cuts[i]..cuts[i + 1] {
                out.push(seed_of(first + k, &ops[k]));
            }
        };
        let scan_lists = |i: usize, out: &mut PartSink<'_>| {
            before_scan();
            for k in cuts[i]..cuts[i + 1] {
                out.push(seed_of(first + k, &ops[k]));
            }
        };
        // (a piece's scan: `Resume::s` is the seed's index in its strip)
        let scan_piece = |i: usize, from: Option<Resume>, out: &mut PieceSink<'_>| {
            before_scan();
            let start = cuts[i] + from.map_or(0, |r| r.s);
            for k in start..cuts[i + 1] {
                if out.room() == 0 {
                    return Some(Resume::at(k - cuts[i]));
                }
                out.push(seed_of(first + k, &ops[k]));
            }
            None
        };
        #[allow(clippy::too_many_arguments)]
        fn put(
            lists: bool,
            hash: &mut DiagHashTable,
            out: &mut PartOut,
            key: u64,
            diag: i32,
            level: i32,
            hit_len: i32,
            hit_saved: bool,
            s_off: i32,
            window: i32,
        ) {
            if lists {
                insert_t::<true, false, true, false, true>(
                    hash, out, key, diag, level, hit_len, hit_saved, s_off, window,
                );
            } else {
                insert::<true, false, true>(
                    hash, out, key, diag, level, hit_len, hit_saved, s_off, window,
                );
            }
        }
        let fold = |st: &mut PartState, seeds: &[Seed], pos: &[u32]| {
            if nested {
                use rayon::prelude::*;
                let sum: u64 = (0..64u64).into_par_iter().map(|v| v + 1).sum();
                assert_eq!(sum, 2080);
            }
            let here = rayon::current_thread_index();
            lock(&folders).insert(here);
            if owner_waits {
                if here != owner {
                    helper_folded.store(true, Ordering::Relaxed);
                } else {
                    // (200 ms at most in a stage: on a loaded machine a helper may start late)
                    while !helper_folded.load(Ordering::Relaxed)
                        && owner_waited.load(Ordering::Relaxed) < 2000
                    {
                        std::thread::sleep(std::time::Duration::from_micros(100));
                        owner_waited.fetch_add(1, Ordering::Relaxed);
                    }
                }
            }
            for (k, seed) in seeds.iter().enumerate() {
                let index = seed.context as usize;
                let op = &ops[index - first];
                let key = st.out.key(pos, k);
                st.counts.seeds += 1;
                if op.s_off_pos < last_hit::<true>(&st.hash, op) {
                    st.counts.skipped += 1;
                    continue;
                }
                if op.pass {
                    st.hits.push(hit_of(index));
                    st.out.hit_keys.push(key);
                    put(
                        lists,
                        &mut st.hash,
                        &mut st.out,
                        key,
                        op.diag,
                        op.ungapped_end,
                        0,
                        true,
                        op.s_off_pos,
                        window,
                    );
                } else {
                    put(
                        lists,
                        &mut st.hash,
                        &mut st.out,
                        key,
                        op.diag,
                        op.s_end_pos,
                        op.s_end_pos - op.s_off_pos,
                        false,
                        op.s_off_pos,
                        window,
                    );
                }
            }
        };
        let mut hits = Vec::new();
        let stats = if let Some(piece_seeds) = pieces {
            let seed_parts = SeedParts::new(parts, &StageHashes::one(hash), TableBatches::one());
            rebuild(
                scratch,
                &mut StageHashes::one(hash),
                &seed_parts,
                true,
                None,
            );
            piece::seed_stage_pieces(
                cuts.len() - 1,
                threads,
                ahead.max(1),
                StageHashes::one(hash),
                &mut hits,
                scratch,
                &seed_parts,
                piece_seeds,
                &scan_piece,
                &fold,
                false,
                None,
            )
        } else {
            seed_stage_in(
                home,
                cuts.len() - 1,
                threads,
                ahead,
                StageHashes::one(hash),
                TableBatches::one(),
                &mut hits,
                FoldPart {
                    scratch,
                    parts,
                    latest: None,
                    helpers: None,
                },
                &scan,
                lists.then_some(&scan_lists),
                &fold,
                false,
            )
        };
        let folders = lock(&folders).len();
        (
            hits.iter().map(|h| h.seed_q_off as usize).collect(),
            stats,
            folders,
        )
    });
    assert!(
        !scans.gave_up(),
        "a wait of the stalled stage lasted a minute"
    );
    result
}

/// Random ops: diagonals of a few buckets' worth (d + 512 k share a bucket) and many
/// others, positions from `s` on, a few per position.
fn random_ops(rng: &mut Lcg, n: usize, s: &mut i32, diagonals: usize) -> Vec<Op> {
    let base = rng.below(1000) as i32 - 500;
    let diags: Vec<i32> = (0..diagonals)
        .map(|k| {
            if k < 16 {
                base + 512 * k as i32
            } else {
                rng.below(40_000) as i32 - 20_000
            }
        })
        .collect();
    (0..n)
        .map(|_| {
            *s += rng.below(4) as i32;
            let s_end = *s + 11 + rng.below(4) as i32;
            Op {
                diag: diags[rng.below(diags.len() as u64) as usize],
                s_off_pos: *s,
                s_end_pos: s_end,
                pass: rng.below(3) == 0,
                ungapped_end: s_end + rng.below(200) as i32,
            }
        })
        .collect()
}

fn random_cuts(rng: &mut Lcg, n: usize) -> Vec<usize> {
    let mut cuts = vec![0usize];
    while *cuts.last().unwrap() < n {
        // some empty strips
        let step = if rng.below(10) == 0 {
            0
        } else {
            1 + rng.below(80) as usize
        };
        cuts.push((cuts.last().unwrap() + step).min(n));
    }
    cuts
}

fn advance(hash: &mut DiagHashTable, subject_len: usize) {
    let mut diag_table_offset = 0;
    let (mut levels, mut lens) = (Vec::new(), Vec::new());
    let window = hash.window;
    advance_diag_table_offset(
        &mut diag_table_offset,
        window,
        subject_len,
        false,
        &mut levels,
        &mut lens,
        hash,
    );
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:396-449
// `seed_stage_part` (and LOSAT_X_DCSEEDLEAN's `seed_stage_part_lists`, alternating with it
// and with LOSAT_X_PAIRPARHOME's two ways) against the reference on random op streams, for 2,
// 3, 7 and 16 partitions on 1..8 threads, with and without level bounds, all stages of a case
// on one scratch (its strip buffers passing from one form to the other): a stage on a new table that grows past 256 cells (many diagonals within the
// insert window), a second stage after the offset moved on (the next subject or chunk), a
// third after the clear of the offset (occupancy 1), a chunk the reference folds, a stage
// after it, a stage of no strips, and a stage with another partition count. Every stage
// gives the reference's hits and table cell for cell (heads, cells, occupancy, capacity,
// bounds). In every other case on 2+ threads the owner sleeps in its folds until a helper
// has folded (`partitioned`, at most 200 ms in a stage), so that these cases check the
// equality on folds by several threads on any machine. That a helper folded is not
// guaranteed for one case (a helper may start after the owner's wait on a loaded machine:
// the review of 2026-10 and three gate runs to 2026-11-11), so the test asserts it for some
// case, not for each.
#[test]
fn seed_stage_part_equals_the_reference_fold() {
    let mut rng = Lcg(0x9A27_F01D);
    let mut case = 0usize;
    let mut waited_cases = 0usize;
    let mut shared_cases = 0usize;
    for parts in [2usize, 3, 7, 16] {
        for threads in 1..=8usize {
            let pool = rayon::ThreadPoolBuilder::new()
                .num_threads(threads)
                .build()
                .unwrap();
            for levels in [false, true] {
                case += 1;
                let window = [12, 40, 5000][case % 3];
                // the bounds (LOSAT_X_DIAGLV) and the memo (LOSAT_X_DIAGLV2) as `levels` says,
                // whatever the environment says
                let mut reference_hash = DiagHashTable::new(16);
                reference_hash.max_level = Vec::new();
                reference_hash.x_last = Vec::new();
                if levels {
                    reference_hash.x_lv_start();
                    reference_hash.x_lv2_start();
                }
                let mut hash = copy_hash(&reference_hash);
                let mut scratch = PartScratch::default();
                let mut s = 50i32;
                let mut first = 0usize;
                let mut most_folders = 0usize;
                let mut most_ahead = 0usize;
                // one of the two cases of each (parts, threads), alternating with threads
                let owner_waits = threads >= 2 && (threads + usize::from(levels)).is_multiple_of(2);
                for stage in 0..7 {
                    let at = format!(
                        "case {case} parts {parts} threads {threads} levels {levels} stage {stage}"
                    );
                    match stage {
                        1 | 4 => {
                            advance(&mut reference_hash, 3000);
                            advance(&mut hash, 3000);
                        }
                        2 => {
                            // the clear: offset >= INT4_MAX / 4
                            reference_hash.offset = i32::MAX / 4;
                            hash.offset = i32::MAX / 4;
                            advance(&mut reference_hash, 3000);
                            advance(&mut hash, 3000);
                            assert_eq!(hash.occupancy, 1);
                            s = 50;
                        }
                        _ => {}
                    }
                    let n = if stage == 5 {
                        0
                    } else {
                        500 + rng.below(2500) as usize
                    };
                    let diagonals = if stage == 0 {
                        1200
                    } else {
                        60 + rng.below(600) as usize
                    };
                    let ops = random_ops(&mut rng, n, &mut s, diagonals);
                    // as the search: the strips stages keep the memo (LOSAT_X_DIAGLV2) from stage
                    // to stage; the reference fold (stage 3) neither reads nor keeps it, and
                    // the stage after it makes it again (`seed_stage`)
                    let expected = if stage == 3 {
                        reference_hash.x_memo_left = true;
                        reference::<false>(&mut reference_hash, &ops, first, window)
                    } else {
                        if !reference_hash.x_last.is_empty() {
                            reference_hash.x_lv2_begin();
                        }
                        reference::<true>(&mut reference_hash, &ops, first, window)
                    };
                    if stage == 3 {
                        // a chunk folded by the reference (the partition tables do not see it)
                        let _ = reference::<false>(&mut hash, &ops, first, window);
                        hash.x_memo_left = true;
                    } else {
                        if !hash.x_last.is_empty() {
                            hash.x_lv2_begin();
                        }
                        let stage_parts = if stage == 6 { parts + 1 } else { parts };
                        let cuts = if n == 0 {
                            vec![0]
                        } else {
                            random_cuts(&mut rng, n)
                        };
                        let ahead = 1 + rng.below(2 * threads as u64) as usize;
                        most_ahead = most_ahead.max(ahead);
                        // LOSAT_X_SEEDPIECE in the stages of the lists and home folds: the
                        // strips' lists, or pieces of 1 seed, a few, or hundreds to thousands
                        let piece_seeds = match (case * 7 + stage) % 4 {
                            0 => 0,
                            1 => 1,
                            2 => 2 + rng.below(40) as usize,
                            _ => 100 + rng.below(4000) as usize,
                        };
                        scratch.x_pieces = Some(piece_seeds);
                        let (got, stats, folders) = partitioned_with(
                            &pool,
                            threads,
                            None,
                            &mut hash,
                            &mut scratch,
                            &ops,
                            first,
                            &cuts,
                            stage_parts,
                            ahead,
                            window,
                            false,
                            owner_waits,
                            // both ways of sharing the folds (LOSAT_X_PAIRPARHOME), the
                            // stages of a case alternating
                            (case + stage) % 2 == 1,
                            // and with or without LOSAT_X_DCSEEDLEAN's lists and untracked
                            // folds: every pairing with the above, for each `levels`, over
                            // two neighbouring cases' stages
                            (case / 2 + stage / 2).is_multiple_of(2),
                        );
                        most_folders = most_folders.max(folders);
                        assert_eq!(got, expected, "{at}: hits");
                        assert_eq!(stats.counts.seeds, n as u64, "{at}");
                        // the strips' buffers stay within the window: the strips claimed
                        // past the slowest partition (the window and the claims that passed
                        // its test at the same time; a strip given back never to the spare
                        // buffers would make one buffer per strip)
                        assert!(
                            scratch.spare.len() <= most_ahead + threads,
                            "{at}: {} strip buffers, window {most_ahead}",
                            scratch.spare.len()
                        );
                        // the pieces: the pool's arenas at most, and every seed a piece of
                        // its own where a piece holds one seed
                        let used = scratch.arenas.iter().filter(|a| a.allocated()).count();
                        assert!(
                            used <= piece::PIECES_PER_THREAD * threads + piece::RESERVED,
                            "{at}: {used} arenas"
                        );
                        // a piece takes the slot of one every partition has folded before a
                        // slot no piece has used, and a strip's next piece in the same turn
                        // only a slot given back: one thread folds a turn's pieces before it
                        // makes the next turn's, so it holds at most two
                        if threads == 1 {
                            assert!(used <= 2, "{at}: {used} arenas on one thread");
                        }
                        let pieced = (case + stage) % 2 == 1
                            && (case / 2 + stage / 2).is_multiple_of(2)
                            && piece_seeds > 0;
                        if pieced && piece_seeds == 1 {
                            assert!(
                                stats.units >= n as u64 * stage_parts as u64,
                                "{at}: {} piece units for {n} seeds",
                                stats.units
                            );
                        }
                    }
                    assert_eq!(
                        hash_state(&hash),
                        hash_state(&reference_hash),
                        "{at}: table"
                    );
                    if stage == 0 {
                        assert!(
                            hash.occupancy > 256,
                            "{at}: the table did not grow ({})",
                            hash.occupancy
                        );
                    }
                    first += n;
                }
                if owner_waits {
                    waited_cases += 1;
                    if most_folders >= 2 {
                        shared_cases += 1;
                    }
                }
            }
        }
    }
    assert_eq!(waited_cases, 28);
    // the helpers folded too, in a stage of some case where the owner waited
    assert!(
        shared_cases >= 1,
        "the owner waited in its folds in {waited_cases} cases, but no stage of them was folded on more than one thread"
    );
}

// A parallel iterator inside every scan and fold call of every participant (the pattern
// that hung LOSAT_X_BNSTREAM, #218): a thread waiting inside it (the participant, or a thread
// that stole a piece of the call) may steal a helper job of the stage, which must not wait
// for the stage while the stage waits for the call below it (the helper returns at once on a
// participant's thread, and leaves a stage that has stalled for `HELPER_STALL`). The stages
// end and give the reference's hits and table.
#[test]
fn a_nested_parallel_call_in_every_participant_does_not_hang() {
    let mut rng = Lcg(0x4E57_ED00);
    for threads in 2..=8usize {
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(threads)
            .build()
            .unwrap();
        let mut reference_hash = DiagHashTable::new(16);
        let mut hash = copy_hash(&reference_hash);
        let mut scratch = PartScratch::default();
        let mut s = 50i32;
        let mut first = 0usize;
        for stage in 0..4 {
            let n = 2000 + rng.below(2000) as usize;
            let ops = random_ops(&mut rng, n, &mut s, 400);
            let expected = reference::<true>(&mut reference_hash, &ops, first, 40);
            let cuts = random_cuts(&mut rng, n);
            // stages 2 and 3 in pieces (LOSAT_X_SEEDPIECE) of a few seeds and of hundreds
            scratch.x_pieces = match stage {
                2 => Some(1 + rng.below(16) as usize),
                3 => Some(100 + rng.below(400) as usize),
                _ => None,
            };
            let (got, _, _) = partitioned(
                &pool,
                &mut hash,
                &mut scratch,
                &ops,
                first,
                &cuts,
                threads,
                2 * threads,
                40,
                true,
                false,
                // both ways of sharing the folds (LOSAT_X_PAIRPARHOME): stage 1 without
                stage != 1,
            );
            assert_eq!(got, expected, "threads {threads} stage {stage}");
            assert_eq!(
                hash_state(&hash),
                hash_state(&reference_hash),
                "threads {threads} stage {stage}"
            );
            first += n;
        }
    }
}

/// (`a_panicking_participant_ends_the_stage*`) `random_cuts` with strips 0 and 2 of `parts`
/// seeds or more, whose first `parts` ops are moved to diagonals of partitions 0, 1, ...,
/// `parts - 1` (`bucket % parts`; the next such diagonal from the op's own): the first unit
/// of strips 0 and 2 (the strip, or its first piece with pieces of `parts` seeds or more)
/// holds a seed of every partition, so that no partition passes it without a fold call.
fn cuts_with_every_partition(rng: &mut Lcg, ops: &mut [Op], parts: usize) -> Vec<usize> {
    let mut cuts = random_cuts(rng, ops.len());
    for i in [0, 2] {
        cuts[i + 1] = cuts[i + 1].max(cuts[i] + parts);
        for k in i + 2..cuts.len() {
            cuts[k] = cuts[k].max(cuts[k - 1]);
        }
        for (p, op) in ops[cuts[i]..cuts[i] + parts].iter_mut().enumerate() {
            while bucket_of_diag(op.diag) % parts != p {
                op.diag += 1;
            }
        }
    }
    cuts
}

/// (`a_panicking_participant_ends_the_stage*`) Makes a case's panicking fold happen on the
/// participant the case names, whatever the OS runs when. (A 1 ms sleep in every fold made it
/// only likely: on a loaded machine a helper that came while the owner slept in a fold of the
/// helper's home partition, which the owner folded as an orphan, `Run::Orphan`, found nothing
/// to do in the closed window, left the stalled stage after `HELPER_STALL` for good, and the
/// owner folded the whole stage: "helper fold, home true: no panic".) The stage's data is
/// `cuts_with_every_partition`'s, with a partition per thread.
/// - "owner fold": a helper's fold of strip 2 or later waits until the owner has entered one
///   (which panics). Until then no partition passes strip 2's first unit: a helper that folds
///   it waits there holding that partition, and the folds before it run freely. Every
///   partition reaches that unit (the owner alone can fold every unit before it), which is
///   then the slowest one, which the window and the pool of pieces always let the stage scan;
///   the helpers are fewer than the partitions, so the owner, which never leaves the stage,
///   folds a partition there that no helper holds: its home, else by `Run::Slowest` (without
///   `home`, any partition).
/// - "helper fold": the owner's folds wait until a helper has entered one (which panics), and
///   a helper's scans other than of strip 0's first unit wait until the owner has entered a
///   fold (or a helper has). The owner's first fold is in strip 0's first unit, where every
///   other partition then waits with a ready unit, so a helper in the stage folds one (its
///   home, else the slowest partition by `Run::Slowest`; without `home`, any). Before that
///   fold a helper finds nothing to do (and may leave a stalled stage) only while strip 0's
///   first unit is being scanned: by a helper, which then folds its home there, or by the
///   owner, and then the next strip (or piece) went to a helper, whose scan waits. Either way
///   a helper stays in the stage, and a helper that starts later finds the folds.
///
/// The waits block (`Signal`) and give up only after a minute, which ends every wait of the case;
/// the tests then fail (they assert that no wait gave up: a stage let go on by a wait that gave up
/// may still panic, and a wait that panicked would pass them), so that a broken guarantee fails
/// the test instead of hanging it.
struct Forced<'a> {
    place: &'static str,
    owner: Option<usize>,
    folded: &'a Signal<Folded>,
}

/// (`Forced`) Whether the owner, and a helper, has entered a fold that panics or waits.
#[derive(Default)]
struct Folded {
    owner: bool,
    helper: bool,
}

impl<'a> Forced<'a> {
    /// In the owner's `pool.install`; `folded` is made outside the stage's `catch_unwind`.
    fn new(place: &'static str, folded: &'a Signal<Folded>) -> Self {
        Forced {
            place,
            owner: rayon::current_thread_index(),
            folded,
        }
    }

    /// Before a scan; `first`: of strip 0's first unit.
    fn scan(&self, first: bool) {
        if self.place == "helper fold" && !first && rayon::current_thread_index() != self.owner {
            self.folded
                .wait_until(|folded| folded.owner || folded.helper);
        }
    }

    /// Before a fold of strip `strip`: panics or waits as the place says.
    fn fold(&self, strip: u64) {
        let on_owner = rayon::current_thread_index() == self.owner;
        match self.place {
            "owner fold" if strip >= 2 => {
                if on_owner {
                    self.folded.update(|folded| folded.owner = true);
                    panic!("a test fold panics on the owner");
                }
                self.folded.wait_until(|folded| folded.owner);
            }
            "helper fold" => {
                if !on_owner {
                    self.folded.update(|folded| folded.helper = true);
                    panic!("a test fold panics on a helper");
                }
                self.folded.update(|folded| folded.owner = true);
                self.folded.wait_until(|folded| folded.helper);
            }
            _ => {}
        }
    }
}

// A participant that panics (in a fold on the owner, in a fold on a helper, in a scan) makes
// the stage panic instead of hang and leaves the table untouched, and the next stage on the
// same scratch gives the reference's result. Every case panics whatever the OS runs when
// (`Forced`).
#[test]
fn a_panicking_participant_ends_the_stage() {
    let mut rng = Lcg(0x9A41_C000);
    for threads in [2usize, 4, 8] {
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(threads)
            .build()
            .unwrap();
        for (case, (place, home)) in ["owner fold", "helper fold", "scan"]
            .into_iter()
            .flat_map(|place| [(place, false), (place, true)])
            .enumerate()
        {
            let mut reference_hash = DiagHashTable::new(16);
            let mut hash = copy_hash(&reference_hash);
            let mut scratch = PartScratch::default();
            let mut s = 50i32;
            let n = 3000;
            let mut ops = random_ops(&mut rng, n, &mut s, 300);
            let cuts = cuts_with_every_partition(&mut rng, &mut ops, threads);
            let expected = reference::<true>(&mut reference_hash, &ops, 0, 40);
            let strips = cuts.len() - 1;
            let folded = Signal::<Folded>::default();
            let result = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
                pool.install(|| {
                    let forced = Forced::new(place, &folded);
                    let scan = |i: usize, out: &mut Vec<Seed>| {
                        if place == "scan" && i == strips / 2 {
                            panic!("a test scan panics");
                        }
                        forced.scan(i == 0);
                        for k in cuts[i]..cuts[i + 1] {
                            out.push(seed_of(k, &ops[k]));
                        }
                    };
                    let fold = |st: &mut PartState, seeds: &[Seed], _pos: &[u32]| {
                        forced.fold(st.out.strip);
                        st.counts.seeds += seeds.len() as u64;
                    };
                    let mut hits = Vec::new();
                    seed_stage_in(
                        home,
                        strips,
                        threads,
                        2,
                        StageHashes::one(&mut hash),
                        TableBatches::one(),
                        &mut hits,
                        FoldPart {
                            scratch: &mut scratch,
                            parts: threads,
                            latest: None,
                            helpers: None,
                        },
                        &scan,
                        None::<&NoLists>,
                        &fold,
                        false,
                    )
                    .counts
                    .seeds
                })
            }));
            assert!(
                !folded.gave_up(),
                "threads {threads} case {case} ({place}, home {home}): a wait lasted a minute"
            );
            assert!(
                result.is_err(),
                "threads {threads} case {case} ({place}, home {home}): no panic"
            );
            // the table is the one before the stage: a merge never ran
            let fresh = DiagHashTable::new(16);
            assert_eq!(hash_state(&hash), hash_state(&fresh), "{place}");
            let (got, _, _) = partitioned(
                &pool,
                &mut hash,
                &mut scratch,
                &ops,
                0,
                &cuts,
                threads,
                2,
                40,
                false,
                false,
                !home,
            );
            assert_eq!(got, expected, "threads {threads} {place} home {home}");
            assert_eq!(
                hash_state(&hash),
                hash_state(&reference_hash),
                "threads {threads} {place}"
            );
        }
    }
}

// EXPERIMENT (LOSAT_X_SEEDPIECE): a participant that panics in the stage in pieces (in a
// piece's scan, in a fold on the owner, in a fold on a helper) makes the stage panic instead
// of hang and leaves the table untouched, and the next stage on the same scratch gives the
// reference's result. Every case panics whatever the OS runs when (`Forced`; pieces of 8
// seeds, so that a piece can hold a seed of each of 8 partitions).
#[test]
fn a_panicking_participant_ends_the_stage_in_pieces() {
    // (the seeds of a piece)
    const PIECE: usize = 8;
    let mut rng = Lcg(0x9A41_C0DE);
    for threads in [2usize, 4, 8] {
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(threads)
            .build()
            .unwrap();
        for place in ["scan", "owner fold", "helper fold"] {
            let mut reference_hash = DiagHashTable::new(16);
            let mut hash = copy_hash(&reference_hash);
            let mut scratch = PartScratch::default();
            let mut s = 50i32;
            let n = 3000;
            let mut ops = random_ops(&mut rng, n, &mut s, 300);
            let cuts = cuts_with_every_partition(&mut rng, &mut ops, threads);
            let expected = reference::<true>(&mut reference_hash, &ops, 0, 40);
            let strips = cuts.len() - 1;
            // ("scan": the first strip from the middle on with a second piece)
            let panics = (strips / 2..strips)
                .find(|&i| cuts[i + 1] - cuts[i] > PIECE)
                .unwrap();
            let folded = Signal::<Folded>::default();
            let result = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
                pool.install(|| {
                    let forced = Forced::new(place, &folded);
                    let scan = |i: usize, from: Option<Resume>, out: &mut PieceSink<'_>| {
                        if place == "scan" && i == panics && from.is_some() {
                            panic!("a test piece scan panics");
                        }
                        forced.scan(i == 0 && from.is_none());
                        let start = cuts[i] + from.map_or(0, |r| r.s);
                        for k in start..cuts[i + 1] {
                            if out.room() == 0 {
                                return Some(Resume::at(k - cuts[i]));
                            }
                            out.push(seed_of(k, &ops[k]));
                        }
                        None
                    };
                    let fold = |st: &mut PartState, seeds: &[Seed], _pos: &[u32]| {
                        forced.fold(st.out.strip);
                        st.counts.seeds += seeds.len() as u64;
                    };
                    let mut hits = Vec::new();
                    let seed_parts =
                        SeedParts::new(threads, &StageHashes::one(&mut hash), TableBatches::one());
                    rebuild(
                        &mut scratch,
                        &mut StageHashes::one(&mut hash),
                        &seed_parts,
                        true,
                        None,
                    );
                    piece::seed_stage_pieces(
                        strips,
                        threads,
                        2,
                        StageHashes::one(&mut hash),
                        &mut hits,
                        &mut scratch,
                        &seed_parts,
                        PIECE,
                        &scan,
                        &fold,
                        false,
                        None,
                    )
                    .counts
                    .seeds
                })
            }));
            assert!(
                !folded.gave_up(),
                "threads {threads} ({place}): a wait lasted a minute"
            );
            assert!(result.is_err(), "threads {threads} ({place}): no panic");
            let fresh = DiagHashTable::new(16);
            assert_eq!(hash_state(&hash), hash_state(&fresh), "{place}");
            // (the arenas of the failed stage are lost with it; the next stage makes its own)
            scratch.x_pieces = Some(29);
            let (got, _, _) = partitioned(
                &pool,
                &mut hash,
                &mut scratch,
                &ops,
                0,
                &cuts,
                threads,
                2,
                40,
                false,
                false,
                true,
            );
            assert_eq!(got, expected, "threads {threads} {place}");
            assert_eq!(
                hash_state(&hash),
                hash_state(&reference_hash),
                "threads {threads} {place}"
            );
        }
    }
}

// LOSAT_X_PAIRPARHOME: a home participant whose scans are slow (1 ms each on one pool
// thread; its partition lags while it scans, and it does not hold its partition's lock
// then) has its partition folded by the others (`Run::Slowest`, and at the tail
// `Run::Tail`), and a stage on more participants than the pool has threads (the helper jobs
// start only after the owner finished the stage alone) has its partitions folded without a
// participant at home (`Run::Orphan`). Both give the reference's hits and table. (Who folds
// what depends on the timing: the slow cases get up to five stages to fold a strip away
// from home.)
#[test]
fn home_partitions_are_folded_away_from_home() {
    let mut rng = Lcg(0x4053_A11D);
    for (pool_threads, threads, slow) in [(4usize, 4usize, true), (8, 8, true), (1, 4, false)] {
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(pool_threads)
            .build()
            .unwrap();
        let owner = pool.install(rayon::current_thread_index);
        let slow = slow.then(|| Slow::Scans((owner.unwrap_or(0) + 1) % pool_threads));
        let mut reference_hash = DiagHashTable::new(16);
        let mut hash = copy_hash(&reference_hash);
        let mut scratch = PartScratch::default();
        let mut s = 50i32;
        let mut first = 0usize;
        let mut away = false;
        for stage in 0..if slow.is_some() { 5 } else { 2 } {
            let at = format!("pool {pool_threads} threads {threads} slow {slow:?} stage {stage}");
            let n = 3000;
            let ops = random_ops(&mut rng, n, &mut s, 400);
            let expected = reference::<true>(&mut reference_hash, &ops, first, 40);
            let cuts: Vec<usize> = (0..=60).map(|k| k * n / 60).collect();
            let (got, stats, _) = partitioned_on(
                &pool,
                threads,
                slow,
                &mut hash,
                &mut scratch,
                &ops,
                first,
                &cuts,
                threads,
                2,
                40,
                false,
                false,
                true,
            );
            assert_eq!(got, expected, "{at}: hits");
            assert_eq!(
                hash_state(&hash),
                hash_state(&reference_hash),
                "{at}: table"
            );
            if pool_threads == 1 {
                // the owner alone, every partition but its own without a participant at home
                assert_eq!(stats.away, 60 * (threads as u64 - 1), "{at}");
            }
            first += n;
            away |= stats.away > 0;
            if away && slow.is_some() {
                break;
            }
        }
        assert!(
            away,
            "pool {pool_threads} threads {threads} slow {slow:?}: no strip folded away from home"
        );
    }
}

// A stage that stalls (the owner holds its first strip, `Slow::OwnerFirstScan`, and no
// partition can fold past that strip) makes the idle helpers leave once it has made no
// progress for `HELPER_STALL` (`helpers_left`); the owner finishes the stage alone, with
// LOSAT_X_PAIRPARHOME folding the helpers' home partitions away from home (they have no
// participant at home any more). Both ways give the reference's hits and table. The owner
// holds the strip from the time a helper is in the stage until every helper has left, and
// the helpers' scans wait for the owner's first one (`hold_until_helpers_leave`), so one
// stage of each way shows it on any machine, whatever its CPU count and load: this test
// needs no stage in which the OS happens to run a helper while the owner sleeps, nor one in
// which the owner takes a strip before the helpers have done the whole stage.
// (`a_stall_is_seen_on_the_first_turn_after_helper_stall` checks when a helper looks.)
#[test]
fn a_stalled_stage_lets_the_helpers_leave() {
    let mut rng = Lcg(0x57A1_1ED0);
    for threads in [2usize, 4] {
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(threads)
            .build()
            .unwrap();
        // (and LOSAT_X_SEEDPIECE's stage, in pieces of 37 seeds: the owner holds its first
        // piece, strip 0 half-scanned)
        for (home, pieces) in [(false, None), (true, None), (true, Some(37))] {
            let at = format!("threads {threads} home {home} pieces {pieces:?}");
            let mut reference_hash = DiagHashTable::new(16);
            let mut hash = copy_hash(&reference_hash);
            let mut scratch = PartScratch {
                x_pieces: pieces,
                ..PartScratch::default()
            };
            let mut s = 50i32;
            let n = 2000;
            let ops = random_ops(&mut rng, n, &mut s, 300);
            let expected = reference::<true>(&mut reference_hash, &ops, 0, 40);
            let cuts: Vec<usize> = (0..=40).map(|k| k * n / 40).collect();
            let started = std::time::Instant::now();
            let (got, stats, _) = partitioned_on(
                &pool,
                threads,
                Some(Slow::OwnerFirstScan),
                &mut hash,
                &mut scratch,
                &ops,
                0,
                &cuts,
                threads,
                2 * threads,
                40,
                false,
                false,
                home,
            );
            assert_eq!(got, expected, "{at}: hits");
            assert_eq!(
                hash_state(&hash),
                hash_state(&reference_hash),
                "{at}: table"
            );
            assert!(
                stats.helpers_left > 0,
                "{at}: no helper left the stalled stage in {:?}",
                started.elapsed()
            );
            if home {
                assert!(stats.away > 0, "{at}: no strip folded away from home");
            }
        }
    }
}

// A helper looks at the stage on every turn without work after the spinning ones (`Stall`),
// so it leaves on the first look after the stage has made no progress for `HELPER_STALL`,
// however few turns that took (one turn that yields can take a scheduler quantum on a loaded
// machine); the spinning turns do not read the progress, and a change of the progress or work
// done starts the watch again. A look within `HELPER_STALL` of the move does not leave: the
// test asserts it of a pair of looks that this thread made within `HELPER_STALL` by the clock (a
// loaded host may hold the thread back longer between the two; such a pair decides nothing, and
// the stage moves again for the next pair: `wait_for`, a minute at most).
#[test]
fn a_stall_is_seen_on_the_first_turn_after_helper_stall() {
    let mut stall = Stall::default();
    for idle in 1..SPIN_TURNS {
        assert!(!stall.leaves(idle, || unreachable!("a spinning turn reads the progress")));
    }
    assert!(!stall.leaves(SPIN_TURNS, || 7));
    std::thread::sleep(HELPER_STALL);
    // the stage moved: the watch starts again
    let (stall, progress) = (std::cell::RefCell::new(stall), std::cell::Cell::new(7));
    wait_for(
        || {
            let mut stall = stall.borrow_mut();
            progress.set(progress.get() + 1);
            let moved = std::time::Instant::now();
            assert!(!stall.leaves(SPIN_TURNS + 1, || progress.get()));
            let left = stall.leaves(SPIN_TURNS + 2, || progress.get());
            let within = moved.elapsed() < HELPER_STALL;
            if within {
                assert!(!left, "a look within HELPER_STALL of the move left");
            }
            within
        },
        "two looks within HELPER_STALL",
    );
    let (mut stall, progress) = (stall.into_inner(), progress.get());
    std::thread::sleep(HELPER_STALL);
    assert!(stall.leaves(SPIN_TURNS + 3, || progress));
    // work done: the watch starts again
    stall.reset();
    assert!(!stall.leaves(SPIN_TURNS, || 8));
    std::thread::sleep(HELPER_STALL);
    assert!(stall.leaves(SPIN_TURNS + 1, || 8));
}

// Every stage starts from a copy of the stage's table: a change of the table between two
// partitioned stages on one scratch that keeps the occupancy (here the level of every cell
// raised, which no fold does) is seen by the next stage, which gives the reference's result
// on the changed table and not the one on the table before the change.
#[test]
fn a_table_changed_between_stages_is_seen() {
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(2)
        .build()
        .unwrap();
    let mut rng = Lcg(0xBAD0_7AB1);
    let mut reference_hash = DiagHashTable::new(16);
    let mut hash = copy_hash(&reference_hash);
    let mut scratch = PartScratch::default();
    let mut s = 50i32;
    let ops = random_ops(&mut rng, 2000, &mut s, 300);
    let expected = reference::<true>(&mut reference_hash, &ops, 0, 40);
    let cuts = random_cuts(&mut rng, ops.len());
    let (got, _, _) = partitioned(
        &pool,
        &mut hash,
        &mut scratch,
        &ops,
        0,
        &cuts,
        2,
        2,
        40,
        false,
        false,
        true,
    );
    assert_eq!(got, expected, "first stage: hits");
    assert_eq!(
        hash_state(&hash),
        hash_state(&reference_hash),
        "first stage: table"
    );
    // the same diagonals again, further on
    let more: Vec<Op> = ops
        .iter()
        .map(|op| Op {
            s_off_pos: op.s_off_pos + 1000,
            s_end_pos: op.s_end_pos + 1000,
            ungapped_end: op.ungapped_end + 1000,
            ..*op
        })
        .collect();
    let unchanged = reference::<true>(&mut copy_hash(&reference_hash), &more, 2000, 40);
    let occupancy = hash.occupancy;
    for h in [&mut hash, &mut reference_hash] {
        for cell in &mut h.chain[1..occupancy as usize] {
            cell.level = i32::MAX / 2;
        }
        // the bounds (LOSAT_X_DIAGLV) and the memo (LOSAT_X_DIAGLV2) describe the cells the
        // inserts wrote; made again from the changed cells
        if h.x_lv_on() {
            let memo = !h.x_last.is_empty();
            h.x_lv_start();
            if memo {
                h.x_lv2_start();
            }
        }
    }
    let expected = reference::<true>(&mut reference_hash, &more, 2000, 40);
    assert_ne!(expected, unchanged, "the change does not matter");
    let cuts = random_cuts(&mut rng, more.len());
    let (got, _, _) = partitioned(
        &pool,
        &mut hash,
        &mut scratch,
        &more,
        2000,
        &cuts,
        2,
        2,
        40,
        false,
        false,
        false,
    );
    assert_eq!(got, expected, "second stage: hits");
    assert_eq!(
        hash_state(&hash),
        hash_state(&reference_hash),
        "second stage: table"
    );
}

// EXPERIMENT (LOSAT_X_BNUNITS): the scratches of a batch's stages (`PartPool`). A stage after
// another one takes its scratch, here from a stage of another subject on another table, further on,
// with other diagonals, and gives the reference's hits and table; two stages at once hold two; a
// stage that unwinds frees its own; the subject scratches' own stay empty.
#[test]
fn the_stages_of_a_batch_share_its_scratches() {
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(2)
        .build()
        .unwrap();
    let mut rng = Lcg(0x0D2B_3001);
    let folds = PartPool::default();
    // the free scratches, each by an allocation it keeps
    let free = || -> Vec<*const bool> {
        lock(&folds.0)
            .iter()
            .map(|scratch| scratch.parts[0].out.touched.as_ptr())
            .collect()
    };
    // a subject's stage, its first seed at `s`
    let mut stage = |mut s: i32, diagonals: usize, home: bool, own: &mut PartScratch| {
        let mut reference_hash = DiagHashTable::new(16);
        let mut hash = copy_hash(&reference_hash);
        let ops = random_ops(&mut rng, 2000, &mut s, diagonals);
        let expected = reference::<true>(&mut reference_hash, &ops, 0, 40);
        let cuts = random_cuts(&mut rng, ops.len());
        let mut scratch = FoldScratch {
            own,
            pool: Some(&folds),
        }
        .take();
        let (got, _, _) = partitioned(
            &pool,
            &mut hash,
            &mut scratch,
            &ops,
            0,
            &cuts,
            2,
            2,
            40,
            false,
            false,
            home,
        );
        assert_eq!(got, expected, "{diagonals} diagonals: hits");
        assert_eq!(
            hash_state(&hash),
            hash_state(&reference_hash),
            "{diagonals} diagonals: table"
        );
    };
    let (mut own_a, mut own_b) = (PartScratch::default(), PartScratch::default());
    stage(50_000, 300, true, &mut own_a);
    let first = free();
    assert_eq!(first.len(), 1, "one stage");
    stage(50, 40, false, &mut own_b);
    assert_eq!(free(), first, "a stage after another one");
    let held = FoldScratch {
        own: &mut own_a,
        pool: Some(&folds),
    }
    .take();
    assert!(free().is_empty(), "the scratch is held");
    stage(7_000, 120, true, &mut own_b);
    let second = free();
    assert_eq!(second.len(), 1, "a stage beside another one");
    assert_ne!(second, first, "two stages at once on one scratch");
    drop(held);
    assert_eq!(free(), [second[0], first[0]], "both given back");
    assert!(own_a.parts.is_empty() && own_b.parts.is_empty());
    let unwound = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
        let _held = FoldScratch {
            own: &mut own_a,
            pool: Some(&folds),
        }
        .take();
        panic!("a stage that unwinds");
    }));
    assert!(unwound.is_err());
    assert_eq!(free(), second, "a stage that unwinds frees its scratch");
    assert!(own_a.parts.is_empty());
    folds.clear();
    assert!(free().is_empty(), "the batch has no more stages");
}

// EXPERIMENT (LOSAT_X_BNUNITS): a stage gives its scratch back to the batch without the partitions'
// long lists of hits and keys (1 MiB of them or more, `PartState::give_back`); the short ones stay
// for the next stage.
#[test]
fn a_scratch_goes_back_without_its_long_lists() {
    let folds = PartPool::default();
    let mut own = PartScratch::default();
    let mut held = FoldScratch {
        own: &mut own,
        pool: Some(&folds),
    }
    .take();
    for hits in [40_000usize, 100] {
        let mut st = PartState::new();
        st.room_for_keys(hits * 5);
        for index in 0..hits {
            st.hits.push(hit_of(index));
        }
        st.out.hit_keys.resize(hits * 5, 0);
        held.parts.push(st);
    }
    held.store.room_for_test();
    drop(held);
    let free = lock(&folds.0);
    let kept = |p: usize| {
        let st = &free[0].parts[p];
        (st.hits.capacity(), st.out.hit_keys.capacity())
    };
    assert_eq!(kept(0), (0, 0), "the long lists");
    assert!(kept(1).0 >= 100 && kept(1).1 >= 500, "the short lists");
    assert_eq!(free[0].store.capacity_for_test(), 0, "the pieces' seeds");
}

// Stage D2c: the helpers that join a stage while it runs (`Late`, through `run_participants` and
// `run_strips`), with stand-ins for the scan and fold of a strip.
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
mod late {
    use super::super::super::super::x_bnunits::{x_claim_chunks, XUnits};
    use super::super::run_participants;
    use crate::utils::thread_wait_tests::wait_for;
    use crate::utils::threading::{XHelpers, XIdle};
    use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering::SeqCst};
    use std::sync::Mutex;

    fn pool(threads: usize) -> rayon::ThreadPool {
        rayon::ThreadPoolBuilder::new()
            .num_threads(threads)
            .build()
            .expect("a test pool")
    }

    // A stage of three seats that starts with one helper takes one more thread once one becomes
    // idle while strips are left, and no third though five more are idle then: `joined()` is 1 and
    // no participant has a seat past the third. Fails on stage D2b, whose stages kept the helpers of
    // their start, and on a late helper without the count of seats.
    #[test]
    fn a_running_stage_takes_a_thread_that_becomes_idle() {
        const N: usize = 40;
        let idle = XIdle::new(8);
        let _busy = idle.busy();
        let promised = Mutex::new((0..6).map(|_| idle.try_take()).collect::<Vec<_>>());
        assert_eq!(idle.idle(), 1);
        let helpers = XHelpers::new(&idle);
        assert_eq!(helpers.top_up(2), 1);
        let (cursor, seats) = (AtomicUsize::new(0), Mutex::new(Vec::new()));
        let participant = |me: usize, owner: bool, late: &dyn Fn(usize)| {
            seats.lock().unwrap().push(me);
            assert_eq!(owner, me == 0);
            loop {
                let i = cursor.fetch_add(1, SeqCst);
                if i >= N {
                    return (0, 0, 0);
                }
                if i == 0 {
                    late(N - 1);
                    assert_eq!(helpers.joined(), 0, "no thread is idle yet");
                    promised.lock().unwrap().clear();
                }
                // (the strips after the first two wait for the late participant)
                if i > 1 {
                    wait_for(|| helpers.joined() == 1, "a late participant");
                }
                late(N.saturating_sub(cursor.load(SeqCst)));
            }
        };
        pool(3).install(|| run_participants(N, 3, Some(&helpers), &participant));
        assert_eq!(helpers.joined(), 1, "a seat past the pool's threads");
        let mut seats = seats.into_inner().unwrap();
        seats.sort_unstable();
        assert_eq!(seats, [0, 1, 2]);
        drop(helpers);
        assert_eq!(idle.idle(), 7, "every token is back");
    }

    // The owner's fold (`run_strips`, two helper jobs at most) started with one takes one more
    // thread that becomes idle too, and still consumes every strip once in order. Fails on stage D2b
    // (no late helper job).
    #[test]
    fn a_running_fold_takes_a_thread_that_becomes_idle() {
        const N: usize = 40;
        for ahead in [0usize, 4] {
            let idle = XIdle::new(6);
            let _busy = idle.busy();
            let promised = Mutex::new((0..4).map(|_| idle.try_take()).collect::<Vec<_>>());
            let helpers = XHelpers::new(&idle);
            assert_eq!(helpers.top_up(2), 1);
            // (the first strip lets the threads go idle; the others wait for the late job)
            let produce = |i: usize, out: &mut Vec<usize>| {
                out.push(i);
                if i == 0 {
                    promised.lock().unwrap().clear();
                } else {
                    wait_for(|| helpers.joined() == 1, "a late helper job");
                }
            };
            let mut consumed = Vec::new();
            let (mut scan_ns, mut wait_ns) = (0, 0);
            pool(3).install(|| {
                super::super::super::run_strips(
                    N,
                    2,
                    Some(&helpers),
                    ahead,
                    &produce,
                    |i, strip: &[usize]| {
                        assert_eq!(strip, [i]);
                        consumed.push(i);
                    },
                    &mut scan_ns,
                    &mut wait_ns,
                    false,
                )
            });
            assert_eq!(consumed, (0..N).collect::<Vec<_>>(), "ahead {ahead}");
            assert_eq!(helpers.joined(), 1, "ahead {ahead}: past the helper jobs");
            drop(helpers);
            assert_eq!(idle.idle(), 5, "ahead {ahead}: every token is back");
        }
    }

    // A claimant whose subject's chunk 0 is in a stage started without a helper joins that stage
    // instead of claiming chunk 1, which it claims once chunk 0's strips are handed out. On the way
    // no thread is idle, so its offer is what the stage took. Fails on stage D2b, where chunk 0 kept
    // no helper after its start and no claimant could offer itself.
    #[test]
    fn a_claimant_joins_its_subjects_stage() {
        const N: usize = 30;
        let units = XUnits::new(2);
        let (cursor, left_at_one) = (AtomicUsize::new(0), AtomicUsize::new(usize::MAX));
        let joined_ran = AtomicBool::new(false);
        let search = |_: &mut (), chunk: usize| {
            let helpers = XHelpers::new(units.idle());
            if chunk == 1 {
                left_at_one.store(N.saturating_sub(cursor.load(SeqCst)), SeqCst);
                return chunk;
            }
            // the claimant's job has started: both threads are counted
            wait_for(|| units.idle().idle() == 0, "the claimant");
            let participant = |me: usize, _: bool, late: &dyn Fn(usize)| {
                if me == 1 {
                    assert_eq!(
                        units.idle().idle(),
                        0,
                        "a claimant in the stage it joined is not idle"
                    );
                    joined_ran.store(true, SeqCst);
                }
                loop {
                    let i = cursor.fetch_add(1, SeqCst);
                    if i >= N {
                        return (0, 0, 0);
                    }
                    let left = N.saturating_sub(cursor.load(SeqCst));
                    if i == 0 {
                        // (looked at before the stage asks: once its offer is taken the claimant can
                        // do all that is left, chunk 1 too, and is idle then)
                        let turn = || {
                            assert_eq!(units.idle().idle(), 0, "a claimant is not idle");
                            late(left);
                            helpers.joined() == 1
                        };
                        wait_for(turn, "an offer");
                        wait_for(|| joined_ran.load(SeqCst), "the joined participant");
                    }
                    late(left);
                }
            };
            run_participants(N, 2, Some(&helpers), &participant);
            assert_eq!(helpers.joined(), 1);
            chunk
        };
        let merge = |merged: &mut Vec<usize>, _: usize, chunk: usize| {
            merged.push(chunk);
            true
        };
        let merged = pool(2)
            .install(|| x_claim_chunks(&units, &[1, 2], 2, &|| (), &search, Vec::new(), &merge));
        assert_eq!(merged, (vec![0, 1], true));
        assert_eq!(
            left_at_one.into_inner(),
            0,
            "strips of chunk 0 were left when chunk 1 was claimed"
        );
    }

    // Once the last strip of chunk 0 is handed out, the claimant claims chunk 1 while chunk 0's stage
    // still runs, not at its end. Catches a chunk that stays open past its last strip.
    #[test]
    fn the_last_strip_lets_the_claimants_go_on() {
        let units = XUnits::new(2);
        let one_started = AtomicBool::new(false);
        let search = |_: &mut (), chunk: usize| {
            let helpers = XHelpers::new(units.idle());
            if chunk == 1 {
                one_started.store(true, SeqCst);
                return chunk;
            }
            wait_for(|| units.idle().idle() == 0, "the claimant");
            let participant = |_: usize, _: bool, late: &dyn Fn(usize)| {
                std::thread::sleep(std::time::Duration::from_millis(20));
                assert!(!one_started.load(SeqCst), "a strip is left");
                late(0);
                wait_for(|| one_started.load(SeqCst), "the claim of chunk 1");
                (0, 0, 0)
            };
            run_participants(2, 2, Some(&helpers), &participant);
            assert_eq!(helpers.joined(), 0);
            chunk
        };
        let merge = |merged: &mut Vec<usize>, _: usize, chunk: usize| {
            merged.push(chunk);
            true
        };
        let merged = pool(2)
            .install(|| x_claim_chunks(&units, &[1, 2], 2, &|| (), &search, Vec::new(), &merge));
        assert_eq!(merged, (vec![0, 1], true));
    }
}
