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
    let order = plan(&mut census, Stage::Prelim).expect("no query above a quarter");
    let queries: Vec<u32> = order.iter().map(|&group| census.query(group)).collect();
    assert_eq!(queries, vec![0, 2, 3, 5, 4]);
    // Laid out in query order: group `g` is the g-th query with HSPs.
    assert_eq!(order, vec![0, 1, 2, 4, 3]);
    assert_eq!(census.starts, vec![0, 3, 6, 9, 10, 12]);
}

#[test]
fn the_owner_loop_stays_for_one_query_or_a_dominant_one() {
    assert!(plan(&mut census_of(&[0, 7, 0]), Stage::Traceback).is_none());
    assert!(plan(&mut census_of(&[]), Stage::Traceback).is_none());
    // 5 of 16 is above a quarter, 4 of 16 is not.
    assert!(plan(&mut census_of(&[5, 4, 4, 3]), Stage::Traceback).is_none());
    assert!(plan(&mut census_of(&[4, 4, 4, 4]), Stage::Traceback).is_some());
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
    assert_eq!(choose(&census_of(&[0, 0, 0])), Choice::Empty);
    assert_eq!(choose(&census_of(&[])), Choice::Empty);
    assert_eq!(choose(&census_of(&[0, 7, 0])), Choice::Owner);
    assert_eq!(choose(&census_of(&[5, 4, 4, 3])), Choice::Owner);
    assert_eq!(choose(&census_of(&[4, 4, 4, 4])), Choice::Queries);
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
            assert_eq!(choose(&census), dense::choose(&counts), "case {case}");
            assert_eq!(census.total(), items.len() as u64, "case {case}");
            let want = dense::plan(&counts);
            let order = plan(&mut census, Stage::Prelim);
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
    check(&SearchPool::x_serial());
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
    sort_stable(&SearchPool::x_serial(), &mut serial, |a, b| a.0.cmp(&b.0));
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
        &SearchPool::x_serial(),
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

/// A job of `run` makes its state when it takes its first query: at most one per job
/// (`min(threads, order.len())`), at least one for a non-empty order, none for an empty one, at
/// pools of 1, 2, 4 and 16 threads.
#[cfg(feature = "parallel")]
#[test]
fn run_makes_a_state_only_in_a_job_that_takes_a_query() {
    use std::sync::atomic::AtomicUsize;
    for threads in [1usize, 2, 4, 16] {
        crate::utils::threading::with_search_pool(threads, "blastn", |pool| {
            for len in [0usize, 1, 2, 3, 40] {
                let order: Vec<u32> = (0..len as u32).rev().collect();
                let made = AtomicUsize::new(0);
                let results = run(
                    pool,
                    Stage::Listed,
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

/// The per-query jobs of a listed sequence inside the claim jobs of `Stage::Listed`
/// (LOSAT_X_BNQGANY): `run` inside the tasks of an outer `run` on the same pool, the outer items
/// handed out by weight (random sizes, one item holding most of the work, ties) and the inner
/// queries in a random order, with random work: every outer result is the serial loop's, at
/// pools of 2, 3, 4 and 16 threads.
#[cfg(feature = "parallel")]
#[test]
fn a_run_nested_in_the_tasks_of_a_run_gives_the_serial_results() {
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
            let mut order: Vec<u32> = (0..items.len() as u32).collect();
            order.sort_by_key(|&at| std::cmp::Reverse(items[at as usize].len()));
            crate::utils::threading::with_search_pool(threads, "blastn", |pool| {
                let found = run(
                    pool,
                    Stage::Listed,
                    &order,
                    items.len(),
                    || 0u64,
                    |claimed, at| {
                        *claimed += 1;
                        let inner = &items[at as usize];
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
                    },
                );
                let found: Vec<u64> = found
                    .into_iter()
                    .map(|item| item.expect("every item"))
                    .collect();
                assert_eq!(found, serial, "{threads} threads, round {round}");
                Ok(())
            })
            .unwrap();
        }
    }
}

/// No NCBI counterpart (test input): one item of `runs_nested_in_a_pass_with_look_ahead_helpers_do_not_hang`,
/// in one of three forms that the BLASTN stages take under LOSAT_X_BNQGANY: (0) the per-query
/// jobs of a subject (`run`, its tasks without helpers); (1) an owner loop with look-ahead
/// helpers (`xahead::with_helpers`, the loop only takes values), then the per-query jobs; (2) the
/// claim jobs of listed sequences with per-query jobs nested in their tasks, then an owner loop
/// with helpers. Returns the same value as `serial_item`.
#[cfg(feature = "parallel")]
fn nested_item(pool: &SearchPool<'_>, works: &[u64], form: usize) -> u64 {
    use crate::utils::xahead::{with_helpers, Ahead};
    let compute = |index: usize, _: &mut ()| busy(works[index]);
    let owner_loop = || {
        let ahead: Ahead<u64> = Ahead::new(4);
        with_helpers(Some(&ahead), vec![(), ()], &compute, || {
            let values: Vec<u64> = (0..works.len())
                .map(|index| {
                    ahead.announce(index, works.len(), |_| true);
                    ahead
                        .take(index, &mut (), &compute)
                        .unwrap_or_else(|| compute(index, &mut ()))
                })
                .collect();
            fold_in_order(values)
        })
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
                with_helpers(None::<&Ahead<u64>>, std::iter::empty(), &compute, || {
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
            let order: Vec<u32> = (0..pieces.len() as u32).collect();
            let listed = run(
                pool,
                Stage::Listed,
                &order,
                pieces.len(),
                || (),
                |_, at| per_query(pieces[at as usize]),
            );
            fold_in_order(listed.into_iter().map(|piece| piece.expect("every piece")))
                .wrapping_add(owner_loop())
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
/// for the nesting LOSAT_X_BNQGANY adds: per-query jobs (and claim jobs with per-query jobs nested
/// in their tasks) inside the items of a `-db` pass (`x_bnstream::search_in_order` with `assist`,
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

/// A job's state goes back to its thread's slot when the job drops it, and the next job of the
/// thread takes that state, not a new one; a job nested on the thread in a job that holds the
/// state makes one of its own, which goes back to the empty slot, and the outer job's state is
/// then freed, not put over it. On a thread of its own, so its slot starts empty.
#[test]
fn a_held_query_state_goes_back_to_its_threads_slot() {
    std::thread::spawn(|| {
        let filled = || QUERY_STATE.with(|slot| slot.borrow().is_some());
        assert!(!filled());
        let first = HeldQueryState::take();
        assert!(!filled());
        drop(first);
        assert!(filled(), "the first job's state went back");
        let second = HeldQueryState::take();
        assert!(!filled(), "the second job took the thread's state");
        let nested = HeldQueryState::take();
        assert!(!filled());
        drop(nested);
        assert!(
            filled(),
            "the nested job's state went back to the empty slot"
        );
        drop(second);
        assert!(filled(), "the slot kept the nested job's state");
        let third = HeldQueryState::take();
        assert!(!filled());
        drop(third);
    })
    .join()
    .unwrap();
}

/// No NCBI counterpart (test input): LC738868 in four records of 76,502 letters, and the
/// `-subject` file `subject.fasta` in `dir` that holds them (near-equal lengths, so the pool
/// searches them in parallel at 4 threads).
#[cfg(feature = "parallel")]
fn lc738868_records(dir: &std::path::Path) -> (Vec<Vec<u8>>, std::path::PathBuf) {
    let text = std::fs::read(
        std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fasta/LC738868.fasta"),
    )
    .unwrap();
    let genome: Vec<u8> = text
        .split(|&byte| byte == b'\n')
        .skip(1)
        .flat_map(|line| {
            line.iter()
                .copied()
                .filter(|byte| !byte.is_ascii_whitespace())
        })
        .collect();
    let records: Vec<Vec<u8>> = genome
        .chunks(genome.len().div_ceil(4))
        .map(<[u8]>::to_vec)
        .collect();
    let mut fasta = Vec::new();
    for (k, record) in records.iter().enumerate() {
        fasta.extend_from_slice(format!(">LC738868_{k}\n").as_bytes());
        fasta.extend_from_slice(record);
        fasta.push(b'\n');
    }
    let path = dir.join("subject.fasta");
    std::fs::write(&path, fasta).unwrap();
    (records, path)
}

/// No NCBI counterpart (test input): queries cut from each record, for each j below 8 one of
/// `len` letters at `start` + 9,000 j per (`len`, `start`) of `shapes`, in the FASTA file
/// `<tag>.fasta` in `dir`.
#[cfg(feature = "parallel")]
fn lc738868_queries(
    dir: &std::path::Path,
    records: &[Vec<u8>],
    shapes: &[(usize, usize)],
    tag: &str,
) -> std::path::PathBuf {
    let mut fasta = Vec::new();
    for (k, record) in records.iter().enumerate() {
        for j in 0..8 {
            for &(len, start) in shapes {
                let from = start + 9_000 * j;
                fasta.extend_from_slice(format!(">q{k}_{j}_{len}\n").as_bytes());
                fasta.extend_from_slice(&record[from..from + len]);
                fasta.push(b'\n');
            }
        }
    }
    let path = dir.join(format!("{tag}.fasta"));
    std::fs::write(&path, fasta).unwrap();
    path
}

/// The report (`-outfmt 6`) of a megablast search of `query` against `subject` at `threads`,
/// in process.
#[cfg(feature = "parallel")]
fn megablast_report(
    query: &std::path::Path,
    subject: &std::path::Path,
    threads: usize,
    out: &std::path::Path,
) -> Vec<u8> {
    let threads = threads.to_string();
    let args = crate::cli::try_parse_from([
        "losat",
        "blastn",
        "-query",
        query.to_str().unwrap(),
        "-subject",
        subject.to_str().unwrap(),
        "-task",
        "megablast",
        "-num_threads",
        threads.as_str(),
        "-outfmt",
        "6",
        "-out",
        out.to_str().unwrap(),
    ])
    .unwrap()
    .blastn();
    super::super::run(
        args,
        crate::blastinput::ncbi_environment::ApplicationSettings::default(),
    )
    .unwrap();
    std::fs::read(out).unwrap()
}

/// A state that the jobs of larger queries used gives the jobs of smaller ones the results of a
/// new state. Searches of four records of LC738868 at 4 threads, which run both gapped stages per
/// query (by default; a search at one thread keeps the owner loop): 32 queries of 3,000 letters,
/// then 32 of 300 on the same thread, whose state the first search's jobs left in its slot (the
/// pool's other threads are the search's own), give the reports of the searches at one thread, as
/// does the search of the short queries on a thread whose slot is empty.
#[cfg(feature = "parallel")]
#[test]
fn a_reused_query_state_gives_the_reports_of_a_new_one() {
    let dir = crate::utils::test_dir::TempDir::unique("qgroup-state");
    let (records, subject) = lc738868_records(&dir);
    let long = lc738868_queries(&dir, &records, &[(3_000, 2_000)], "long");
    let short = lc738868_queries(&dir, &records, &[(300, 6_500)], "short");
    let long_serial = megablast_report(&long, &subject, 1, &dir.join("long-1.tsv"));
    let short_serial = megablast_report(&short, &subject, 1, &dir.join("short-1.tsv"));
    assert!(!long_serial.is_empty() && !short_serial.is_empty());
    let new_state = std::thread::scope(|scope| {
        scope
            .spawn(|| megablast_report(&short, &subject, 4, &dir.join("short-new.tsv")))
            .join()
            .unwrap()
    });
    assert_eq!(new_state, short_serial, "short queries, empty slot");
    std::thread::scope(|scope| {
        scope
            .spawn(|| {
                let long_parallel = megablast_report(&long, &subject, 4, &dir.join("long-4.tsv"));
                assert_eq!(long_parallel, long_serial, "long queries");
                let reused = megablast_report(&short, &subject, 4, &dir.join("short-reused.tsv"));
                assert_eq!(reused, short_serial, "short queries after the long ones");
            })
            .join()
            .unwrap()
    });
}

/// The per-query stages, whose jobs take one state per thread for both stages (`HeldQueryState`),
/// give the owner loop's lists: four records of LC738868 against 64 queries, of 3,000 and 300
/// letters in turn (so a thread's state goes from larger queries to smaller ones and back, and
/// from the preliminary stage to the traceback), searched at 2 and 4 threads (both stages per
/// query, by default), give the report of the search at one thread (the owner loop).
#[cfg(feature = "parallel")]
#[test]
fn the_per_query_stages_give_the_owner_loops_report() {
    let dir = crate::utils::test_dir::TempDir::unique("qgroup-stages");
    let (records, subject) = lc738868_records(&dir);
    let query = lc738868_queries(&dir, &records, &[(3_000, 2_000), (300, 6_500)], "mixed");
    let serial = megablast_report(&query, &subject, 1, &dir.join("mixed-1.tsv"));
    assert!(!serial.is_empty());
    for threads in [2usize, 4] {
        let out = dir.join(format!("mixed-{threads}.tsv"));
        let parallel = megablast_report(&query, &subject, threads, &out);
        assert_eq!(parallel, serial, "{threads} threads");
    }
}
