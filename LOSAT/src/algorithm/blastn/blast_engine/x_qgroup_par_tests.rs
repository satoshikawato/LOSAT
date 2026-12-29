use super::*;

/// No NCBI counterpart (test input): the query indices of a list that holds `counts[q]` HSPs of
/// query `q`, the queries taken in turn from the last, so the list is in no query order.
fn interleaved(counts: &[u32]) -> Vec<u32> {
    let mut left = counts.to_vec();
    let mut list = Vec::new();
    while left.iter().any(|&count| count > 0) {
        for query in (0..left.len()).rev() {
            if left[query] > 0 {
                left[query] -= 1;
                list.push(query as u32);
            }
        }
    }
    list
}

/// No NCBI counterpart (test input): the census of a list with these counts per query.
fn census_of(counts: &[u32]) -> Census {
    Census::of(interleaved(counts).into_iter(), counts.len())
}

#[test]
fn the_plan_hands_out_the_largest_queries_first() {
    let mut census = census_of(&[3, 0, 3, 3, 1, 2]);
    let order = plan(&mut census, Stage::Prelim, true).expect("no query above a quarter");
    let queries: Vec<u32> = order.iter().map(|&group| census.query(group)).collect();
    assert_eq!(queries, vec![0, 2, 3, 5, 4]);
    // Laid out in query order: group `g` is the g-th query with HSPs.
    assert_eq!(order, vec![0, 1, 2, 4, 3]);
    assert_eq!(census.starts, vec![0, 3, 6, 9, 10, 12]);
}

#[test]
fn the_owner_loop_stays_for_one_query_or_a_dominant_one() {
    assert!(plan(&mut census_of(&[0, 7, 0]), Stage::Traceback, true).is_none());
    assert!(plan(&mut census_of(&[]), Stage::Traceback, true).is_none());
    // 5 of 16 is above a quarter, 4 of 16 is not.
    assert!(plan(&mut census_of(&[5, 4, 4, 3]), Stage::Traceback, true).is_none());
    assert!(plan(&mut census_of(&[4, 4, 4, 4]), Stage::Traceback, true).is_some());
}

#[test]
fn group_in_place_keeps_each_querys_order() {
    let mut items = [(2u32, 'a'), (0, 'b'), (2, 'c'), (1, 'd'), (0, 'e')];
    let mut census = Census::of(items.iter().map(|item| item.0), 4);
    // The queries in the order of their first HSP until laid out.
    assert_eq!(census.groups, vec![(2, 2), (0, 2), (1, 1)]);
    census.lay_out();
    assert_eq!(census.groups, vec![(0, 2), (1, 1), (2, 2)]);
    assert_eq!(census.starts, vec![0, 2, 3, 5]);
    group_in_place(&mut items, |item| item.0, &census);
    assert_eq!(items, [(0, 'b'), (0, 'e'), (1, 'd'), (2, 'a'), (2, 'c')]);
    assert_eq!(
        (0..3).map(|group| census.range(group)).collect::<Vec<_>>(),
        vec![0..2, 2..3, 3..5]
    );
    // Longer cycles: a reversed list of 3 queries x 50 items, each query's items numbered.
    let mut items: Vec<(u32, u32)> = (0..150u32).rev().map(|i| (i % 3, i)).collect();
    let mut three = Census::of(items.iter().map(|item| item.0), 3);
    three.lay_out();
    group_in_place(&mut items, |item| item.0, &three);
    let mut want: Vec<(u32, u32)> = (0..150u32).rev().map(|i| (i % 3, i)).collect();
    want.sort_by_key(|item| item.0);
    assert_eq!(items, want);
}

#[test]
fn a_census_of_runs_reads_slices() {
    let census = Census::of_runs([0u32, 0, 1, 3, 3].into_iter()).expect("in query order");
    assert_eq!(census.groups, vec![(0, 2), (1, 1), (3, 2)]);
    assert_eq!(census.starts, vec![0, 2, 3, 5]);
    assert!(census.laid_out());
    // The same census as counting the list and laying it out.
    let mut counted = Census::of([0u32, 0, 1, 3, 3].into_iter(), 5);
    counted.lay_out();
    assert_eq!(counted, census);
    let empty = Census::of_runs(std::iter::empty()).expect("an empty list is in query order");
    assert_eq!(
        (empty.len(), empty.total(), &empty.starts[..]),
        (0, 0, &[0][..])
    );
    assert!(Census::of_runs([0u32, 2, 1].into_iter()).is_none());
    assert_eq!(
        Census::of_runs([4u32].into_iter()).map(|census| (census.groups, census.starts)),
        Some((vec![(4, 1)], vec![0, 1]))
    );
}

#[test]
fn the_rule_names_empty_stages_and_dominant_queries() {
    assert_eq!(choose(&census_of(&[0, 0, 0]), true), Choice::Empty);
    assert_eq!(choose(&census_of(&[]), true), Choice::Empty);
    assert_eq!(choose(&census_of(&[0, 7, 0]), true), Choice::Owner);
    assert_eq!(choose(&census_of(&[5, 4, 4, 3]), true), Choice::Owner);
    assert_eq!(choose(&census_of(&[4, 4, 4, 4]), true), Choice::Queries);
    // Without look-ahead helpers a dominant query does not keep the owner loop; one query does.
    assert_eq!(choose(&census_of(&[5, 4, 4, 3]), false), Choice::Queries);
    assert_eq!(choose(&census_of(&[9, 1]), false), Choice::Queries);
    assert_eq!(choose(&census_of(&[0, 7, 0]), false), Choice::Owner);
    assert_eq!(choose(&census_of(&[0, 0, 0]), false), Choice::Empty);
    // No list of fewer queries than `least_queries` runs per query, and one of that many can.
    for ahead_possible in [true, false] {
        let least = least_queries(ahead_possible);
        assert_eq!(
            choose(&census_of(&vec![3; least]), ahead_possible),
            Choice::Queries
        );
        assert_eq!(
            choose(&census_of(&vec![3; least - 1]), ahead_possible),
            Choice::Owner
        );
    }
}

/// No NCBI counterpart (test oracle): the form before `Census`, one entry per query of the batch
/// (the dense counts, the rule over them, the plan over all queries, the starts and the
/// grouping), as `x_qgroup_par.rs` had it.
mod dense {
    use super::Choice;

    pub(super) fn counts(query_of: impl Iterator<Item = u32>, num_queries: usize) -> Vec<u32> {
        let mut counts = vec![0u32; num_queries];
        for query in query_of {
            counts[query as usize] += 1;
        }
        counts
    }

    pub(super) fn choose(counts: &[u32]) -> Choice {
        let total: u64 = counts.iter().map(|&count| u64::from(count)).sum();
        let largest = counts.iter().copied().max().unwrap_or(0);
        let with_hsps = counts.iter().filter(|&&count| count > 0).count();
        if total == 0 {
            Choice::Empty
        } else if with_hsps < 2 || u64::from(largest) * 4 > total {
            Choice::Owner
        } else {
            Choice::Queries
        }
    }

    pub(super) fn plan(counts: &[u32]) -> Option<Vec<u32>> {
        if choose(counts) != Choice::Queries {
            return None;
        }
        let mut order: Vec<u32> = (0..counts.len() as u32)
            .filter(|&query| counts[query as usize] > 0)
            .collect();
        order.sort_by(|&a, &b| counts[b as usize].cmp(&counts[a as usize]).then(a.cmp(&b)));
        Some(order)
    }

    pub(super) fn starts(counts: &[u32]) -> Vec<usize> {
        let mut starts = Vec::with_capacity(counts.len() + 1);
        let mut at = 0usize;
        starts.push(at);
        for &count in counts {
            at += count as usize;
            starts.push(at);
        }
        starts
    }

    pub(super) fn group_in_place<T>(items: &mut [T], query_of: impl Fn(&T) -> u32, counts: &[u32]) {
        let mut next = starts(counts);
        next.pop();
        let mut destination: Vec<u32> = items
            .iter()
            .map(|item| {
                let query = query_of(item) as usize;
                let at = next[query];
                next[query] += 1;
                at as u32
            })
            .collect();
        for at in 0..items.len() {
            while destination[at] as usize != at {
                let to = destination[at] as usize;
                items.swap(at, to);
                destination.swap(at, to);
            }
        }
    }
}

/// No NCBI counterpart (test input): a list of `(query, number)` items, the queries drawn from
/// `queries` (distinct indices of a batch of `num_queries`), each with a random count, in a random
/// order, numbered in that order.
fn random_items(seed: &mut u64, queries: &[u32], most: u64) -> Vec<(u32, u32)> {
    let mut list: Vec<u32> = queries
        .iter()
        .flat_map(|&query| std::iter::repeat_n(query, 1 + draw(seed, most) as usize))
        .collect();
    for at in (1..list.len()).rev() {
        list.swap(at, draw(seed, at as u64 + 1) as usize);
    }
    (0u32..)
        .zip(list)
        .map(|(number, query)| (query, number))
        .collect()
}

/// The census form against the dense form it replaced, on the same lists: a batch of 100,000
/// queries of which a few (1 to 9, at random places) have HSPs, in random order with repeated
/// queries, and the edge cases (no HSPs; one query; every query of a batch of 600 with HSPs, also
/// in query order; every query of 100,000 with HSPs). Per list: the same rule, the same order of
/// queries handed out, the same slices at the same places after the grouping, and the same results
/// in the same order out of `run` (serially, and on a pool of four threads). Counting a list of a
/// large batch then one of a small one (the thread's scratch reused) and the same list twice gives
/// the same census each time.
#[test]
fn the_census_gives_the_dense_forms_groups_results_and_order() {
    let mut seed = 0xC0FF_EE00_D1B4_0A2Bu64;
    let mut cases: Vec<(usize, Vec<(u32, u32)>)> = Vec::new();
    for round in 0..60 {
        let num_queries = 100_000usize;
        let with_hsps = 1 + round % 9;
        let mut queries: Vec<u32> = Vec::new();
        while queries.len() < with_hsps {
            let query = draw(&mut seed, num_queries as u64) as u32;
            if !queries.contains(&query) {
                queries.push(query);
            }
        }
        cases.push((num_queries, random_items(&mut seed, &queries, 6)));
    }
    cases.push((100_000, Vec::new()));
    cases.push((1, Vec::new()));
    cases.push((1, random_items(&mut seed, &[0], 30)));
    cases.push((100_000, random_items(&mut seed, &[99_999], 30)));
    let every: Vec<u32> = (0..600).collect();
    cases.push((600, random_items(&mut seed, &every, 4)));
    let mut ordered = random_items(&mut seed, &every, 4);
    ordered.sort_by_key(|item| item.0);
    cases.push((600, ordered));
    let all: Vec<u32> = (0..100_000).collect();
    cases.push((100_000, random_items(&mut seed, &all, 2)));

    let check = |pool: &SearchPool<'_>| {
        for (case, (num_queries, items)) in cases.iter().enumerate() {
            let query_of = |item: &(u32, u32)| item.0;
            let counts = dense::counts(items.iter().map(query_of), *num_queries);
            let mut census = Census::of(items.iter().map(query_of), *num_queries);
            assert_eq!(
                census,
                Census::of(items.iter().map(query_of), *num_queries),
                "case {case}: the scratch is zero again after a census"
            );
            assert_eq!(choose(&census, true), dense::choose(&counts), "case {case}");
            assert_eq!(census.total(), items.len() as u64, "case {case}");
            let want = dense::plan(&counts);
            let order = plan(&mut census, Stage::Prelim, true);
            assert_eq!(
                order.as_ref().map(|order| order
                    .iter()
                    .map(|&group| census.query(group))
                    .collect::<Vec<u32>>()),
                want,
                "case {case}"
            );
            // The layout the per-query stages use, laid out here also where the rule keeps the
            // owner loop (`plan` lays it out only for the tasks).
            census.lay_out();
            let with_hsps: Vec<u32> = (0..*num_queries as u32)
                .filter(|&query| counts[query as usize] > 0)
                .collect();
            assert_eq!(
                (0..census.len() as u32)
                    .map(|group| census.query(group))
                    .collect::<Vec<_>>(),
                with_hsps,
                "case {case}"
            );
            let starts = dense::starts(&counts);
            for (group, &query) in (0u32..).zip(&with_hsps) {
                assert_eq!(
                    census.range(group),
                    starts[query as usize]..starts[query as usize + 1],
                    "case {case}, query {query}"
                );
            }
            let mut grouped = items.clone();
            group_in_place(&mut grouped, query_of, &census);
            let mut dense_grouped = items.clone();
            dense::group_in_place(&mut dense_grouped, query_of, &counts);
            assert_eq!(grouped, dense_grouped, "case {case}");
            // Each task's result: its slice's numbers folded in their order, and its query.
            let fold = |slice: &[(u32, u32)]| {
                slice.iter().fold(17u64, |acc, item| {
                    acc.wrapping_mul(1_000_003).wrapping_add(u64::from(item.1))
                })
            };
            let groups: Vec<u32> = (0..census.len() as u32).rev().collect();
            let order = order.unwrap_or(groups);
            let results: Vec<(u32, u64)> = run(
                pool,
                Stage::Prelim,
                &order,
                census.len(),
                || (),
                |_, group| (census.query(group), fold(&grouped[census.range(group)])),
            )
            .into_iter()
            .map(|result| result.expect("every group is in the order"))
            .collect();
            let dense_order: Vec<u32> = with_hsps.iter().rev().copied().collect();
            let dense_results: Vec<(u32, u64)> = run(
                pool,
                Stage::Prelim,
                &dense::plan(&counts).unwrap_or(dense_order),
                *num_queries,
                || (),
                |_, query| {
                    let range = starts[query as usize]..starts[query as usize + 1];
                    (query, fold(&dense_grouped[range]))
                },
            )
            .into_iter()
            .flatten()
            .collect();
            assert_eq!(results, dense_results, "case {case}");
        }
        // The thread's scratch, grown by the batches above, counts a small batch from zero.
        let mut small = Census::of([1u32, 0, 1].into_iter(), 2);
        small.lay_out();
        assert_eq!(
            (small.groups, small.starts),
            (vec![(0, 1), (1, 2)], vec![0, 1, 3])
        );
    };
    check(&SearchPool::x_serial(crate::utils::stop::Stop::NONE));
    #[cfg(feature = "parallel")]
    crate::utils::threading::with_search_pool(4, "blastn", |pool| {
        check(pool);
        Ok(())
    })
    .unwrap();
}

#[test]
fn sort_stable_keeps_ties_in_order() {
    let items: Vec<(u32, u32)> = (0..2_000u32).map(|i| ((i * 7) % 13, i)).collect();
    let mut want = items.clone();
    want.sort_by_key(|item| item.0);
    let mut serial = items.clone();
    sort_stable(
        &SearchPool::x_serial(crate::utils::stop::Stop::NONE),
        &mut serial,
        |a, b| a.0.cmp(&b.0),
    );
    assert_eq!(serial, want);
    #[cfg(feature = "parallel")]
    crate::utils::threading::with_search_pool(4, "blastn", |pool| {
        let mut pooled = items.clone();
        sort_stable(pool, &mut pooled, |a, b| a.0.cmp(&b.0));
        assert_eq!(pooled, want);
        Ok(())
    })
    .unwrap();
}

/// On a pool of four threads every query of the order runs exactly once and its result lands
/// at its index, also with more threads than queries.
#[cfg(feature = "parallel")]
#[test]
fn run_on_a_pool_runs_each_query_once() {
    use std::sync::atomic::AtomicUsize;
    crate::utils::threading::with_search_pool(4, "blastn", |pool| {
        for order in [(0..40u32).rev().collect::<Vec<_>>(), vec![3u32, 1]] {
            let calls: Vec<AtomicUsize> = (0..41).map(|_| AtomicUsize::new(0)).collect();
            let results = run(
                pool,
                Stage::Prelim,
                &order,
                41,
                || (),
                |_, query| {
                    calls[query as usize].fetch_add(1, Ordering::SeqCst);
                    query * 3
                },
            );
            for (query, result) in results.iter().enumerate() {
                let ran = order.contains(&(query as u32));
                assert_eq!(*result, ran.then_some(query as u32 * 3), "query {query}");
                assert_eq!(calls[query].load(Ordering::SeqCst), usize::from(ran));
            }
        }
        Ok(())
    })
    .unwrap();
}

#[test]
fn run_gives_every_query_its_own_result() {
    let order = [4u32, 1, 2];
    let serial = run(
        &SearchPool::x_serial(crate::utils::stop::Stop::NONE),
        Stage::Traceback,
        &order,
        6,
        || 0usize,
        |calls, query| {
            *calls += 1;
            query * 10
        },
    );
    assert_eq!(serial, vec![None, Some(10), Some(20), None, Some(40), None]);
}

/// A thread of `run` makes its state when it takes its first query: at most one per thread
/// (`min(threads, order.len())`), at least one for a non-empty order, none for an empty one, at
/// pools of 1, 2, 4 and 16 threads.
#[cfg(feature = "parallel")]
#[test]
fn run_makes_a_state_only_on_a_thread_that_takes_a_query() {
    use std::sync::atomic::AtomicUsize;
    for threads in [1usize, 2, 4, 16] {
        crate::utils::threading::with_search_pool(threads, "blastn", |pool| {
            for len in [0usize, 1, 2, 3, 40] {
                let order: Vec<u32> = (0..len as u32).rev().collect();
                let made = AtomicUsize::new(0);
                let results = run(
                    pool,
                    Stage::Traceback,
                    &order,
                    len,
                    || {
                        made.fetch_add(1, Ordering::SeqCst);
                    },
                    |_, query| query + 1,
                );
                let want: Vec<Option<u32>> = (1..=len as u32).map(Some).collect();
                assert_eq!(results, want, "{threads} threads, {len} queries");
                let made = made.load(Ordering::SeqCst);
                if len == 0 {
                    assert_eq!(made, 0, "{threads} threads");
                } else {
                    assert!(
                        (1..=threads.min(len)).contains(&made),
                        "{threads} threads, {len} queries: {made} states"
                    );
                }
            }
            Ok(())
        })
        .unwrap();
    }
}

/// No NCBI counterpart (test input): xorshift64, so the tests draw the same values on every run.
fn draw(seed: &mut u64, bound: u64) -> u64 {
    *seed ^= *seed << 13;
    *seed ^= *seed >> 7;
    *seed ^= *seed << 17;
    *seed % bound
}

/// No NCBI counterpart (test input): `rounds` steps of a hash, the work of one task (and a
/// short sleep for every seventh, so that the threads take the jobs in changing orders).
#[cfg(feature = "parallel")]
fn busy(rounds: u64) -> u64 {
    if rounds % 7 == 3 {
        std::thread::sleep(std::time::Duration::from_micros(rounds % 50));
    }
    (0..rounds).fold(rounds, |acc, x| acc.wrapping_mul(31).wrapping_add(x))
}

/// No NCBI counterpart (test input): `values` folded in their order, so that a value
/// in the wrong place changes the result.
#[cfg(feature = "parallel")]
fn fold_in_order(values: impl IntoIterator<Item = u64>) -> u64 {
    values.into_iter().fold(17u64, |acc, value| {
        acc.wrapping_mul(1_000_003).wrapping_add(value)
    })
}

/// The per-query jobs of a listed sequence inside the parallel iterator of the `-db` traceback
/// (LOSAT_X_BNQGANY): `run` inside the tasks of a `par_iter` on the same pool, the outer items of
/// random sizes (one holds most of the work) and the inner queries in two orders, with random
/// work: every outer result is the serial loop's, at pools of 2, 3, 4 and 16 threads.
#[cfg(feature = "parallel")]
#[test]
fn a_run_nested_in_a_parallel_iterator_gives_the_serial_results() {
    let mut seed = 0x9E37_79B9_7F4A_7C15u64;
    for threads in [2usize, 3, 4, 16] {
        for round in 0..4 {
            let mut items: Vec<Vec<u64>> = (0..30)
                .map(|_| {
                    let len = draw(&mut seed, 9) as usize;
                    (0..len).map(|_| draw(&mut seed, 4_000)).collect()
                })
                .collect();
            // One item with most of the work.
            let heavy = draw(&mut seed, items.len() as u64) as usize;
            items[heavy] = (0..24).map(|_| 20_000 + draw(&mut seed, 4_000)).collect();
            let serial: Vec<u64> = items
                .iter()
                .map(|inner| fold_in_order(inner.iter().map(|&rounds| busy(rounds))))
                .collect();
            crate::utils::threading::with_search_pool(threads, "blastn", |pool| {
                let found: Vec<u64> = pool.install(|| {
                    items
                        .par_iter()
                        .enumerate()
                        .map(|(at, inner)| {
                            let mut inner_order: Vec<u32> = (0..inner.len() as u32).collect();
                            inner_order.reverse();
                            if at % 2 == 0 {
                                inner_order.sort_by_key(|&q| std::cmp::Reverse(inner[q as usize]));
                            }
                            let parts = run(
                                pool,
                                Stage::Traceback,
                                &inner_order,
                                inner.len(),
                                || (),
                                |_, query| busy(inner[query as usize]),
                            );
                            fold_in_order(parts.into_iter().map(|part| part.expect("every query")))
                        })
                        .collect()
                });
                assert_eq!(found, serial, "{threads} threads, round {round}");
                Ok(())
            })
            .unwrap();
        }
    }
}

/// The thread of a listed sequence that waits for the sequence's queries (`run` inside a
/// `par_iter` item) starts no other sequence on its stack, so a thread holds one sequence's letters
/// at a time: the depth of items per thread stays 1. (A `run` that waits in the pool takes other
/// items there.)
#[cfg(feature = "parallel")]
#[test]
fn a_run_starts_no_other_item_of_the_parallel_iterator() {
    use std::sync::atomic::AtomicUsize;
    thread_local! {
        static DEPTH: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
    }
    let deepest = AtomicUsize::new(0);
    crate::utils::threading::with_search_pool(4, "blastn", |pool| {
        pool.install(|| {
            (0..64u32).into_par_iter().for_each(|item| {
                DEPTH.with(|depth| {
                    depth.set(depth.get() + 1);
                    deepest.fetch_max(depth.get(), Ordering::SeqCst);
                });
                run(
                    pool,
                    Stage::Traceback,
                    &[0, 1, 2, 3],
                    4,
                    || (),
                    |_, query| {
                        let micros = 200 * u64::from((item + query) % 4);
                        std::thread::sleep(std::time::Duration::from_micros(micros));
                    },
                );
                DEPTH.with(|depth| depth.set(depth.get() - 1));
            });
        });
        Ok(())
    })
    .unwrap();
    assert_eq!(deepest.load(Ordering::SeqCst), 1);
}

/// A panic of a query's task, on whichever thread, is raised by `run`'s caller with its own
/// payload, and the pool runs the next stage.
#[cfg(feature = "parallel")]
#[test]
fn a_panicking_query_is_raised_by_the_caller() {
    crate::utils::threading::with_search_pool(4, "blastn", |pool| {
        let order: Vec<u32> = (0..40).collect();
        for panicking in [0u32, 1, 2, 3, 39] {
            let task = |_: &mut (), query: u32| {
                assert_ne!(query, panicking, "the panicking query");
                busy(u64::from(query) * 100)
            };
            let result = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
                run(pool, Stage::Traceback, &order, 40, || (), task)
            }));
            let panic = result.expect_err("a query panicked");
            let message = panic.downcast_ref::<String>().expect("a message");
            assert!(message.contains("the panicking query"), "{message}");
        }
        let found = run(pool, Stage::Traceback, &order, 40, || (), |_, query| query);
        assert!(found.into_iter().eq(order.iter().map(|&query| Some(query))));
        Ok(())
    })
    .unwrap();
}

/// No NCBI counterpart (test input): one item of `runs_nested_in_a_pass_with_look_ahead_helpers_do_not_hang`,
/// in one of three forms that the BLASTN stages take under LOSAT_X_BNQGANY: (0) the per-query
/// jobs of a subject (`run`, its tasks without helpers); (1) an owner loop with look-ahead
/// helpers (`xahead::with_blocking_helpers`, the loop only takes values), then the per-query jobs;
/// (2) the parallel iterator over listed sequences with per-query jobs nested in its tasks, then
/// such an owner loop. Returns the same value as `serial_item`.
#[cfg(feature = "parallel")]
fn nested_item(pool: &SearchPool<'_>, works: &[u64], form: usize) -> u64 {
    use crate::utils::xahead::{with_blocking_helpers, Ahead};
    let compute = |index: usize, _: &mut ()| busy(works[index]);
    let owner_loop = || {
        let ahead: Ahead<u64> = Ahead::new(4);
        let body = || {
            let values: Vec<u64> = (0..works.len())
                .map(|index| {
                    ahead.announce(index, works.len(), |_| true);
                    ahead
                        .take(index, &mut (), &compute)
                        .unwrap_or_else(|| compute(index, &mut ()))
                })
                .collect();
            fold_in_order(values)
        };
        with_blocking_helpers(Some(&ahead), 2, &|| (), &compute, body)
    };
    let per_query = |works: &[u64]| {
        let order: Vec<u32> = (0..works.len() as u32).rev().collect();
        let parts = run(
            pool,
            Stage::Traceback,
            &order,
            works.len(),
            || (),
            |_, query| {
                with_blocking_helpers(None::<&Ahead<u64>>, 0, &|| (), &compute, || {
                    busy(works[query as usize])
                })
            },
        );
        fold_in_order(parts.into_iter().map(|part| part.expect("every query")))
    };
    match form {
        0 => per_query(works),
        1 => owner_loop().wrapping_add(per_query(works)),
        _ => {
            let pieces: Vec<&[u64]> = works.chunks(3).collect();
            let listed: Vec<u64> =
                pool.install(|| pieces.par_iter().map(|&piece| per_query(piece)).collect());
            fold_in_order(listed).wrapping_add(owner_loop())
        }
    }
}

/// No NCBI counterpart (test input): `nested_item`'s value, computed on this thread alone.
#[cfg(feature = "parallel")]
fn serial_item(works: &[u64], form: usize) -> u64 {
    let owner_loop = || fold_in_order(works.iter().map(|&rounds| busy(rounds)));
    let per_query = |works: &[u64]| fold_in_order(works.iter().map(|&rounds| busy(rounds)));
    match form {
        0 => per_query(works),
        1 => owner_loop().wrapping_add(per_query(works)),
        _ => fold_in_order(works.chunks(3).map(per_query)).wrapping_add(owner_loop()),
    }
}

/// The pattern of `x_pair_seed_part_tests::a_nested_parallel_call_in_every_participant_does_not_hang`
/// for the nesting LOSAT_X_BNQGANY adds: per-query jobs (and a parallel iterator with per-query jobs
/// nested in its tasks) inside the items of a `-db` pass (`x_bnstream::search_in_order` with `assist`,
/// whose waiting threads run the pool's pending jobs), some items also with an owner loop whose
/// look-ahead helpers spin until it ends. A thread waiting in a join may take any of these jobs;
/// none waits for one below it on its own stack, so every pass ends: at pools of 2, 3, 4 and 16
/// threads, 50 passes each, under a timeout, every item handed over once, in item order, with the
/// serial value.
#[cfg(feature = "parallel")]
#[test]
fn runs_nested_in_a_pass_with_look_ahead_helpers_do_not_hang() {
    let (sender, receiver) = std::sync::mpsc::channel();
    let worker = std::thread::spawn(move || {
        let mut seed = 0x5DEE_CE66_D1B4_0001u64;
        for threads in [2usize, 3, 4, 16] {
            crate::utils::threading::with_search_pool(threads, "blastn", |pool| {
                for pass in 0..50usize {
                    let items: Vec<(Vec<u64>, usize)> = (0..6 + pass % 7)
                        .map(|item| {
                            let len = 1 + draw(&mut seed, 12) as usize;
                            let works = (0..len).map(|_| draw(&mut seed, 3_000)).collect();
                            (works, (item + pass) % 3)
                        })
                        .collect();
                    let want: Vec<(usize, u64)> = items
                        .iter()
                        .enumerate()
                        .map(|(item, (works, form))| (item, serial_item(works, *form)))
                        .collect();
                    let mut handed = Vec::with_capacity(items.len());
                    super::super::x_bnstream::search_in_order(
                        items.len(),
                        4,
                        true,
                        &|| (),
                        &|_: &mut (), item: usize| {
                            let (works, form) = &items[item];
                            nested_item(pool, works, *form)
                        },
                        &mut |item: usize, value: u64| handed.push((item, value)),
                    );
                    assert_eq!(handed, want, "{threads} threads, pass {pass}");
                }
                Ok(())
            })
            .unwrap();
        }
        let _ = sender.send(());
    });
    match receiver.recv_timeout(std::time::Duration::from_secs(600)) {
        Ok(()) => worker.join().expect("the passes ended"),
        Err(std::sync::mpsc::RecvTimeoutError::Disconnected) => {
            std::panic::resume_unwind(worker.join().expect_err("the worker panicked"))
        }
        Err(std::sync::mpsc::RecvTimeoutError::Timeout) => {
            panic!("the passes did not end within 600 s: a nested job waits for its own stack")
        }
    }
}

/// Whole searches whose preliminary loops are all stopped at a chosen hit
/// (`x_ask::cut_at::CutAt`), against one thread's report.
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
mod whole_searches {
    use super::super::super::{
        run_local, run_local_database,
        x_ask::cut_at::{CutAt, BEFORE_SORT},
        HeldBlastn,
    };
    use super::super::CUT;
    use super::draw;
    use crate::api::local_blast::{OutputSink, ReportOutputs};
    use crate::blastinput::fasta_reader::{read_all, FastaInputSource, FastaRecord, ReaderConfig};
    use crate::blastinput::ncbi_environment::ApplicationSettings;
    use std::sync::atomic::Ordering;

    fn random_letters(seed: &mut u64, count: usize) -> Vec<u8> {
        (0..count)
            .map(|_| b"ACGT"[draw(seed, 4) as usize])
            .collect()
    }

    /// `letters` with one letter inserted or left out every 90 to 189 letters, so that one gapped
    /// alignment covers several initial hits on different diagonals.
    fn with_gaps(seed: &mut u64, letters: &[u8]) -> Vec<u8> {
        let mut copy = Vec::with_capacity(letters.len() + 16);
        let mut left = 90 + draw(seed, 100);
        for &letter in letters {
            if left > 0 {
                left -= 1;
                copy.push(letter);
                continue;
            }
            left = 90 + draw(seed, 100);
            if draw(seed, 2) == 0 {
                copy.extend([letter, b"ACGT"[draw(seed, 4) as usize]]);
            }
        }
        copy
    }

    /// Six copies `with_gaps` of each query, the queries in turn, every second round on the other
    /// strand: no query has more than about an eighth of the initial hits.
    fn copies(seed: &mut u64, queries: &[Vec<u8>]) -> Vec<u8> {
        let mut letters = Vec::new();
        for round in 0..6 {
            for query in queries {
                let mut copy = with_gaps(seed, query);
                if round % 2 == 1 {
                    copy.reverse();
                    for letter in &mut copy {
                        *letter = match *letter {
                            b'A' => b'T',
                            b'C' => b'G',
                            b'G' => b'C',
                            _ => b'A',
                        };
                    }
                }
                letters.extend(copy);
                letters.extend(random_letters(seed, 50));
            }
        }
        letters
    }

    fn fasta(name: &str, records: &[Vec<u8>]) -> String {
        records
            .iter()
            .enumerate()
            .map(|(k, letters)| format!(">{name}{k}\n{}\n", String::from_utf8_lossy(letters)))
            .collect()
    }

    fn records(text: &str, config: ReaderConfig) -> Vec<FastaRecord> {
        read_all(
            &mut FastaInputSource::from_bytes(text.as_bytes(), config),
            &mut |_| Ok(()),
        )
        .unwrap()
    }

    enum Target {
        Subjects(Vec<FastaRecord>),
        Database(String),
    }

    fn report(queries: &[FastaRecord], target: &Target, task: &str, threads: &str) -> String {
        let (option, name) = match target {
            Target::Subjects(_) => ("-subject", "memory-subject"),
            Target::Database(name) => ("-db", name.as_str()),
        };
        let argv = [
            "losat",
            "blastn",
            "-query",
            "memory-query",
            option,
            name,
            "-task",
            task,
            "-outfmt",
            "6",
            "-num_threads",
            threads,
        ];
        let args = crate::cli::try_parse_from(argv).unwrap().blastn();
        let (mut output, mut diagnostics) = (Vec::new(), Vec::new());
        let end = crate::api::QueryEnd::Input;
        {
            let mut outputs =
                ReportOutputs::single("6", OutputSink::Writer(&mut output), &mut diagnostics);
            match target {
                Target::Subjects(subjects) => {
                    run_local(args, queries, &end, subjects, &mut outputs)
                }
                Target::Database(_) => {
                    let settings = ApplicationSettings::default();
                    run_local_database(
                        args,
                        queries,
                        None,
                        &end,
                        settings,
                        &mut HeldBlastn::default(),
                        &mut outputs,
                    )
                }
            }
            .unwrap();
        }
        String::from_utf8(output).unwrap()
    }

    /// At 4 threads, with every preliminary loop stopped at each hit of `cuts` (`BEFORE_SORT`: every
    /// stage run per query without a loop), the report is one thread's, and stages were cut.
    fn same_report_at_every_cut(
        queries: &[Vec<u8>],
        target: &Target,
        tasks: &[&str],
        cuts: &[usize],
    ) {
        let queries = records(
            &fasta("q", queries),
            ReaderConfig::query("BLASTN", false, false),
        );
        for &task in tasks {
            let expected = report(&queries, target, task, "1");
            assert!(
                expected.lines().count() > 40,
                "{task}: a report of many HSPs"
            );
            let cut = CutAt::hold();
            for &at in cuts {
                cut.set(at);
                let before = CUT.load(Ordering::Relaxed);
                let found = report(&queries, target, task, "4");
                assert!(
                    CUT.load(Ordering::Relaxed) > before,
                    "{task}: no stage was cut at hit {at}"
                );
                assert!(
                    found == expected,
                    "{task}: the report of the stages cut at hit {at} differs from one thread's"
                );
            }
        }
    }

    /// Eight queries of 1,200 letters and four subjects of near-equal length with their copies.
    fn queries_and_subjects() -> (Vec<Vec<u8>>, Vec<Vec<u8>>) {
        let mut seed = 0xD1B4_2078_0000_0B25u64;
        let queries: Vec<Vec<u8>> = (0..8).map(|_| random_letters(&mut seed, 1_200)).collect();
        let subjects = (0..4).map(|_| copies(&mut seed, &queries)).collect();
        (queries, subjects)
    }

    const CUTS: [usize; 8] = [BEFORE_SORT, 0, 1, 2, 7, 31, 32, 33];

    /// `-subject` with four records that the pool searches in parallel (near-equal lengths, so not
    /// one at a time under LOSAT_X_BNFEWSUBJ, whose stages are never cut).
    #[test]
    fn subjects_searched_in_parallel_cut_at_any_hit_give_one_threads_report() {
        let (queries, subjects) = queries_and_subjects();
        let subjects = records(
            &fasta("s", &subjects),
            ReaderConfig::subject("BLASTN", false, false),
        );
        same_report_at_every_cut(
            &queries,
            &Target::Subjects(subjects),
            &["megablast", "blastn"],
            &CUTS,
        );
    }

    /// A nucleotide database of `subjects` in the directory `dir`: its `-db` name.
    fn database(dir: &std::path::Path, subjects: &[Vec<u8>]) -> Target {
        let name = dir.join("subjects");
        let args = crate::writedb::makeblastdb::MakedbArgs {
            input: std::ffi::OsString::from("-"),
            input_type: "fasta".to_string(),
            dbtype: "nucl".to_string(),
            title: Some(std::ffi::OsString::from("subjects")),
            out: Some(name.as_os_str().to_os_string()),
            blastdb_version: 5,
            max_file_sz: std::ffi::OsString::from("1GB"),
            metadata_output_prefix: None,
            oid_masks: None,
            logfile: None,
            parse_seqids: false,
            hash_index: false,
            taxid: None,
            taxid_map: None,
            mask_data: None,
            mask_id: None,
            mask_desc: None,
            gi_mask: false,
            gi_mask_name: None,
            randomize: false,
        };
        let now = crate::writedb::time::LocalTime {
            year: 2026,
            month: 12,
            day: 26,
            hour: 12,
            minute: 0,
            second: 0,
            unix_seconds: 1_798_254_000,
        };
        let text = fasta("s", subjects);
        let (mut log, mut messages) = (Vec::new(), Vec::new());
        let status = crate::writedb::makeblastdb::run_with(
            &args,
            &ApplicationSettings::default(),
            Some(&now),
            crate::writedb::Platform::host(),
            &mut text.as_bytes(),
            &mut log,
            &mut messages,
        );
        assert_eq!(status, 0, "{}", String::from_utf8_lossy(&messages));
        Target::Database(name.to_str().expect("a UTF-8 path").to_string())
    }

    /// `-db` with the same four records.
    #[test]
    fn a_database_search_cut_at_any_hit_gives_one_threads_report() {
        let (queries, subjects) = queries_and_subjects();
        let dir = crate::utils::test_dir::TempDir::unique("blastn-qgroup-cut");
        let target = database(&dir, &subjects);
        same_report_at_every_cut(&queries, &target, &["megablast", "blastn"], &CUTS);
    }

    /// A database of one subject longer than a chunk (`MAX_DBSEQ_LEN`, 5,000,000 letters), whose
    /// two chunks are tasks of the pool: copies of the queries at the start of the first chunk and
    /// in the second.
    #[test]
    fn a_long_subject_in_chunks_cut_at_any_hit_gives_one_threads_report() {
        let mut seed = 0xD1B4_2078_0000_0B26u64;
        let queries: Vec<Vec<u8>> = (0..8).map(|_| random_letters(&mut seed, 1_200)).collect();
        let mut subject = copies(&mut seed, &queries);
        let random = 5_000_500 - subject.len();
        subject.extend(random_letters(&mut seed, random));
        subject.extend(copies(&mut seed, &queries));
        let dir = crate::utils::test_dir::TempDir::unique("blastn-qgroup-cut-long");
        let target = database(&dir, &[subject]);
        same_report_at_every_cut(&queries, &target, &["megablast"], &[BEFORE_SORT, 0, 7, 33]);
    }
}
