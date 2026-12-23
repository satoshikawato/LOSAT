use super::*;

#[test]
fn the_plan_hands_out_the_largest_queries_first() {
    let order = plan(&[3, 0, 3, 3, 1, 2], Stage::Prelim).expect("queries with HSPs");
    assert_eq!(order, vec![0, 2, 3, 5, 4]);
}

#[test]
fn every_stage_with_hsps_runs_per_query() {
    assert!(plan(&[0, 0], Stage::Traceback).is_none());
    assert!(plan(&[], Stage::Traceback).is_none());
    // One query with HSPs, or one with most of them, runs per query too.
    assert_eq!(plan(&[0, 7, 0], Stage::Traceback), Some(vec![1]));
    assert_eq!(plan(&[1, 90, 2], Stage::Traceback), Some(vec![1, 2, 0]));
}

#[test]
fn group_in_place_keeps_each_querys_order() {
    let mut items = [(2u32, 'a'), (0, 'b'), (2, 'c'), (1, 'd'), (0, 'e')];
    let counts = counts(items.iter().map(|item| item.0), 4);
    assert_eq!(counts, vec![2, 1, 2, 0]);
    group_in_place(&mut items, |item| item.0, &counts);
    assert_eq!(items, [(0, 'b'), (0, 'e'), (1, 'd'), (2, 'a'), (2, 'c')]);
    assert_eq!(starts(&counts), vec![0, 2, 3, 5, 5]);
    // Longer cycles: a reversed list of 3 queries x 50 items, each query's items numbered.
    let mut items: Vec<(u32, u32)> = (0..150u32).rev().map(|i| (i % 3, i)).collect();
    let three = super::counts(items.iter().map(|item| item.0), 3);
    group_in_place(&mut items, |item| item.0, &three);
    let mut want: Vec<(u32, u32)> = (0..150u32).rev().map(|i| (i % 3, i)).collect();
    want.sort_by_key(|item| item.0);
    assert_eq!(items, want);
}

#[test]
fn in_query_order_reads_slices() {
    assert!(in_query_order([0u32, 0, 1, 3, 3].into_iter()));
    assert!(in_query_order(std::iter::empty()));
    assert!(!in_query_order([0u32, 2, 1].into_iter()));
}

#[test]
fn the_rule_names_empty_stages_only() {
    assert_eq!(choose(&[0, 0, 0]), Choice::Empty);
    assert_eq!(choose(&[]), Choice::Empty);
    assert_eq!(choose(&[0, 7, 0]), Choice::Queries);
    assert_eq!(choose(&[5, 4, 4, 3]), Choice::Queries);
    assert_eq!(choose(&[4, 4, 4, 4]), Choice::Queries);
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

/// No NCBI counterpart (test input): xorshift64, so the tests below draw the same values on
/// every run.
#[cfg(feature = "parallel")]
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
/// jobs of a subject (`run`), each task a loop over its query's list with the owner loop's
/// schedule: look-ahead helpers (`xahead::with_helpers`, the loop only takes values), or, for a
/// list too short for them, a fork-join on the pool (the speculative batches); (1) an owner loop
/// with look-ahead helpers, then the per-query jobs; (2) the claim jobs of listed sequences with
/// per-query jobs nested in their tasks, then an owner loop with helpers. Returns the same value
/// as `serial_item`.
#[cfg(feature = "parallel")]
fn nested_item(pool: &SearchPool<'_>, works: &[u64], form: usize) -> u64 {
    use crate::utils::xahead::{with_helpers, Ahead};
    use rayon::prelude::*;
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
    // A query's list (`query_list`), run with helpers (even queries) or with a fork-join.
    let task_loop = |work: u64, with_ahead: bool| {
        let list = query_list(work);
        let compute = |index: usize, _: &mut ()| busy(list[index]);
        if with_ahead {
            let ahead: Ahead<u64> = Ahead::new(1);
            with_helpers(Some(&ahead), vec![(), ()], &compute, || {
                fold_in_order((0..list.len()).map(|index| {
                    ahead.announce(index, list.len(), |_| true);
                    ahead
                        .take(index, &mut (), &compute)
                        .unwrap_or_else(|| compute(index, &mut ()))
                }))
            })
        } else {
            let values: Vec<u64> = pool.install(|| list[..].par_iter().map(|&w| busy(w)).collect());
            fold_in_order(values)
        }
    };
    let per_query = |works: &[u64]| {
        let order: Vec<u32> = (0..works.len() as u32).rev().collect();
        let parts = run(
            pool,
            Stage::Traceback,
            &order,
            works.len(),
            || (),
            |_, query| task_loop(works[query as usize], query % 2 == 0),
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

/// No NCBI counterpart (test input): the list of one query of `nested_item`, its work in four
/// parts.
#[cfg(feature = "parallel")]
fn query_list(work: u64) -> [u64; 4] {
    [work / 4, work / 4 + 1, work / 3, work / 2]
}

/// No NCBI counterpart (test input): `nested_item`'s value, computed on this thread alone.
#[cfg(feature = "parallel")]
fn serial_item(works: &[u64], form: usize) -> u64 {
    let owner_loop = || fold_in_order(works.iter().map(|&rounds| busy(rounds)));
    let per_query = |works: &[u64]| {
        fold_in_order(
            works
                .iter()
                .map(|&work| fold_in_order(query_list(work).into_iter().map(busy))),
        )
    };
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
