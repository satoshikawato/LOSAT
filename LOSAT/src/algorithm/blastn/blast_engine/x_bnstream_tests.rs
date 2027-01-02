use super::{
    drive, hand_over_all, search_in_order, Finish, InOrder, InTurn, Stored, Waiting, WaitingBound,
    Window,
};
use crate::utils::thread_wait_tests::Signal;
use std::convert::Infallible;
use std::sync::atomic::{AtomicUsize, Ordering};

fn pool(threads: usize) -> rayon::ThreadPool {
    rayon::ThreadPoolBuilder::new()
        .num_threads(threads)
        .build()
        .expect("a test pool")
}

// One pass with LOSAT_X_BNHANDANY's value `hand_any`, as `search_in_order_bounded` runs it. The
// tests run both paths in one process (`search_in_order` reads the variable once per process), so
// that the `=0` path (the owner and its helpers) keeps the tests it had.
#[allow(clippy::too_many_arguments)]
fn pass<S, R: Send>(
    hand_any: bool,
    n: usize,
    window: usize,
    assist: bool,
    bound: Option<WaitingBound<'_>>,
    init: &(impl Fn() -> S + Sync),
    search: &(impl Fn(&mut S, usize) -> R + Sync),
    hand_over: &mut (dyn FnMut(usize, R) + Send),
) {
    if n > 0 {
        drive(
            hand_any,
            Window::new(n, window, assist, bound),
            init,
            search,
            hand_over,
        );
    }
}

// Uneven work per item (a few slow items), so that results arrive out of order.
fn work(i: usize) -> u64 {
    let rounds = if i % 37 == 5 {
        20_000
    } else {
        50 + (i * 7919) % 300
    };
    (0..rounds as u64).fold(i as u64, |acc, x| acc.wrapping_mul(31).wrapping_add(x))
}

#[test]
fn hands_over_every_item_once_in_item_order() {
    for (threads, n, window) in [
        (1, 10, 4),
        (4, 0, 8),
        (4, 1, 8),
        (4, 500, 1),
        (4, 500, 16),
        (8, 1000, 64),
        (3, 7, 100),
    ] {
        for assist in [false, true] {
            for hand_any in [false, true] {
                let handed = pool(threads).install(|| {
                    let mut handed: Vec<(usize, u64)> = Vec::new();
                    pass(
                        hand_any,
                        n,
                        window,
                        assist,
                        None,
                        &|| 0usize,
                        &|calls: &mut usize, i| {
                            *calls += 1;
                            work(i)
                        },
                        &mut |i, value| handed.push((i, value)),
                    );
                    handed
                });
                let want: Vec<(usize, u64)> = (0..n).map(|i| (i, work(i))).collect();
                assert_eq!(
                    handed, want,
                    "threads {threads} n {n} window {window} assist {assist} hand_any {hand_any}"
                );
            }
        }
    }
}

// A search with a nested parallel stage (as the speculative traceback has): a thread that
// waits for its nested work must not pick up a second loop of this pass.
#[test]
fn a_nested_parallel_stage_does_not_block_the_pass() {
    use rayon::prelude::*;
    let threads = 4;
    let nested = |i: usize| -> u64 {
        (0..64usize)
            .into_par_iter()
            .map(|x| work(i + x))
            .reduce(|| 0, u64::wrapping_add)
    };
    let want: Vec<(usize, u64)> = (0..400).map(|i| (i, nested(i))).collect();
    for assist in [false, true] {
        for hand_any in [false, true] {
            let handed = pool(threads).install(|| {
                let mut handed: Vec<(usize, u64)> = Vec::new();
                pass(
                    hand_any,
                    400,
                    8,
                    assist,
                    None,
                    &|| (),
                    &|_: &mut (), i| nested(i),
                    &mut |i, value| handed.push((i, value)),
                );
                handed
            });
            assert_eq!(handed, want, "assist {assist} hand_any {hand_any}");
        }
    }
}

// A thread of the pool that is busy when the pass starts holds back every item until it has
// started its loop (`wait_for_every_loop`): before then it could take a nested job of an item
// and start its loop inside the wait for that job.
#[test]
fn no_item_is_searched_before_every_thread_has_started_its_loop() {
    use std::sync::atomic::AtomicBool;
    use std::sync::Arc;
    use std::time::Duration;
    for hand_any in [false, true] {
        let pool = pool(4);
        let busy = Arc::new(Signal::<bool>::default());
        let release = Arc::new(AtomicBool::new(false));
        {
            let (busy, release) = (Arc::clone(&busy), Arc::clone(&release));
            pool.spawn(move || {
                busy.update(|busy| *busy = true);
                while !release.load(Ordering::SeqCst) {
                    std::hint::spin_loop();
                }
            });
        }
        busy.wait_until(|&busy| busy);
        assert!(!busy.gave_up(), "no thread of the pool took the busy job");
        let releaser = {
            let release = Arc::clone(&release);
            std::thread::spawn(move || {
                std::thread::sleep(Duration::from_millis(200));
                release.store(true, Ordering::SeqCst);
            })
        };
        // items searched while the busy thread had not been released
        let early = AtomicUsize::new(0);
        let handed = pool.install(|| {
            let mut handed = Vec::new();
            pass(
                hand_any,
                32,
                4,
                true,
                None,
                &|| (),
                &|_: &mut (), i| {
                    if !release.load(Ordering::SeqCst) {
                        early.fetch_add(1, Ordering::SeqCst);
                    }
                    work(i)
                },
                &mut |i, _| handed.push(i),
            );
            handed
        });
        releaser.join().unwrap();
        assert_eq!(handed, (0..32).collect::<Vec<_>>(), "hand_any {hand_any}");
        assert_eq!(
            early.load(Ordering::SeqCst),
            0,
            "items were searched before the busy thread started its loop (hand_any {hand_any})"
        );
    }
}

// The threads that wait for the window run the chunks that a slow item's search hands out (with
// `=0` only with `assist`, with LOSAT_X_BNHANDANY whatever `assist` says): a pass whose first item
// is long and parallel (the long subject of a `-db` search) ends with the other threads' help, in
// item order.
//
// The first chunk (run inline by the thread that searches item 0, while the other chunks wait
// in its deque) holds until another thread has run a chunk (`Signal`), so that the test does not
// depend on the other threads being scheduled before item 0 ends on a loaded host (CI ran it at
// ~50 % failures). An owner and helpers of `=0` that ignored `assist` (the `-db` path's) would
// never take a chunk: the wait gives up after a minute, and the assertion fails instead of the
// test hanging. The `=0` loop without `assist` (the `-subject` path's) runs no pending job: there
// the first chunk holds until the other threads have searched the items that the window lets
// them claim before item 0 is handed over (1 to 7, `Signal`), and then 200 ms more, so that each
// of them is refused its next claim and waits; in that time a waiting loop that ran a pending job
// would take a chunk. That time decides nothing for a right loop (no other thread can take a chunk
// before item 0 ends, nor leave the pass); it only bounds how long a wrong one has to show itself.
#[test]
fn waiting_threads_run_a_long_items_nested_jobs_with_assist() {
    use rayon::prelude::*;
    use std::collections::HashSet;
    const WINDOW: usize = 8;
    let threads = 4;
    for (hand_any, assist, helped) in [
        (false, true, true),
        (false, false, false),
        (true, true, true),
        (true, false, true),
    ] {
        let runners = Signal::<HashSet<usize>>::default();
        // how many of the items 1 to `WINDOW - 1` have been searched
        let searched = Signal::<usize>::default();
        let search = |_: &mut (), i: usize| -> u64 {
            if i == 0 {
                (0..256usize)
                    .into_par_iter()
                    .map(|x| {
                        runners.update(|runners| {
                            runners.insert(rayon::current_thread_index().unwrap());
                        });
                        if x == 0 {
                            if helped {
                                runners.wait_until(|runners| runners.len() >= 2);
                            } else {
                                searched.wait_until(|&searched| searched == WINDOW - 1);
                                std::thread::sleep(std::time::Duration::from_millis(200));
                            }
                        }
                        (0..20_000u64).fold(x as u64, |a, y| a.wrapping_mul(31).wrapping_add(y))
                    })
                    .reduce(|| 0, u64::wrapping_add)
            } else {
                let value = work(i);
                if i < WINDOW {
                    searched.update(|searched| *searched += 1);
                }
                value
            }
        };
        let handed = pool(threads).install(|| {
            let mut handed: Vec<usize> = Vec::new();
            pass(
                hand_any,
                64,
                WINDOW,
                assist,
                None,
                &|| (),
                &search,
                &mut |i, _| handed.push(i),
            );
            handed
        });
        let what = format!("hand_any {hand_any} assist {assist}");
        assert_eq!(handed, (0..64).collect::<Vec<_>>(), "{what}");
        let ran = runners.read(|runners| runners.len());
        if helped {
            assert!(ran > 1, "the long item ran on one thread ({what})");
        } else {
            assert!(
                !searched.gave_up(),
                "the other threads did not search items 1 to {} ({what})",
                WINDOW - 1
            );
            assert_eq!(ran, 1, "a waiting thread ran a chunk ({what})");
        }
    }
}

#[test]
fn claims_stay_within_the_window() {
    let threads = 6;
    let window = 12;
    for hand_any in [false, true] {
        let handed = AtomicUsize::new(0);
        let worst = AtomicUsize::new(0);
        pool(threads).install(|| {
            pass(
                hand_any,
                2000,
                window,
                false,
                None,
                &|| (),
                &|_: &mut (), i| {
                    let ahead = i - handed.load(Ordering::SeqCst).min(i);
                    worst.fetch_max(ahead, Ordering::SeqCst);
                    work(i)
                },
                &mut |i, _| handed.store(i + 1, Ordering::SeqCst),
            );
        });
        // The thread that hands an item over counts it as handed over (`handed`) just before
        // `hand_over` runs.
        assert!(
            worst.load(Ordering::SeqCst) <= window,
            "hand_any {hand_any}"
        );
    }
}

#[test]
fn makes_one_state_per_thread_at_most() {
    let threads = 4;
    for hand_any in [false, true] {
        let states = AtomicUsize::new(0);
        pool(threads).install(|| {
            pass(
                hand_any,
                300,
                32,
                false,
                None,
                &|| {
                    states.fetch_add(1, Ordering::SeqCst);
                },
                &|_: &mut (), i| work(i),
                &mut |_, _| {},
            );
        });
        let made = states.load(Ordering::SeqCst);
        assert!(
            (1..=threads).contains(&made),
            "{made} states (hand_any {hand_any})"
        );
    }
}

#[test]
fn a_failed_search_stops_the_pass() {
    for failing in [0usize, 3, 299] {
        for hand_any in [false, true] {
            let outcome = std::panic::catch_unwind(|| {
                pool(4).install(|| {
                    pass(
                        hand_any,
                        300,
                        16,
                        false,
                        None,
                        &|| (),
                        &|_: &mut (), i| {
                            assert!(i != failing, "item {i} fails");
                            work(i)
                        },
                        &mut |_, _| {},
                    );
                })
            });
            assert!(outcome.is_err(), "item {failing} hand_any {hand_any}");
        }
    }
}

// While the bytes are above the bound, no item past `floor` is claimed until the first ones are
// handed over; below it, the claims go on to the whole window. Item 0 holds the start of the
// window until every other thread has been refused a claim: it queues one job per other thread on
// its own deque, and only a thread whose claim found no room runs one (a thread that waits for
// room runs a pending job of the pool: with `=0` only with `assist`, with LOSAT_X_BNHANDANY
// whatever `assist` says; nothing else in the pass does, and item 0's thread is in the item). Each
// job holds its thread until all of them have started, so that then no thread can claim and each
// has searched every item it claimed: the highest item searched is the last one the window let
// them claim, `floor - 1` with the bytes above the bound and `window - 1` below it, whatever the
// scheduling. A window that lets one more item be claimed, or narrows when it should not, gives
// another value. The wait (`Signal`) gives up after a minute (a thread that is never refused a
// claim), and the test then fails. With `reopen`, the hand-over of item 0 lowers the bytes, so
// that the window opens again.
fn bytes_narrow_the_window_to_its_floor(hand_any: bool, assist: bool, reopen: bool) {
    use std::sync::Arc;
    const N: usize = 64;
    const WINDOW: usize = 32;
    const FLOOR: usize = 8;
    const THREADS: usize = 4;
    for (waiting, last_while_held) in [(1usize, FLOOR - 1), (0, WINDOW - 1)] {
        let what = format!("waiting {waiting} hand_any {hand_any} assist {assist}");
        let waiting_bytes = AtomicUsize::new(waiting);
        let highest = AtomicUsize::new(0);
        // (the jobs started on refused threads, whether item 0 has read `highest`)
        let refused = Arc::new(Signal::<(usize, bool)>::default());
        let mut handed = Vec::new();
        pool(THREADS).install(|| {
            pass(
                hand_any,
                N,
                WINDOW,
                assist,
                Some(WaitingBound {
                    floor: FLOOR,
                    waiting_bytes: &waiting_bytes,
                    max_bytes: 0,
                }),
                &|| (),
                &|_: &mut (), i| {
                    highest.fetch_max(i, Ordering::SeqCst);
                    if i == 0 {
                        for _ in 1..THREADS {
                            let refused = Arc::clone(&refused);
                            rayon::spawn(move || {
                                refused.update(|state| state.0 += 1);
                                // item 0 sets `.1` whether or not every job started
                                refused.wait_until(|state| state.1);
                            });
                        }
                        refused.wait_until(|state| state.0 == THREADS - 1);
                        let seen = highest.load(Ordering::SeqCst);
                        refused.update(|state| state.1 = true);
                        assert!(
                            !refused.gave_up(),
                            "{what}: a thread was never refused a claim"
                        );
                        assert_eq!(seen, last_while_held, "{what}");
                    }
                    i
                },
                &mut |i, value| {
                    assert_eq!(i, value);
                    if reopen && i == 0 {
                        // the first hand-over lowers the bytes: the window opens
                        waiting_bytes.store(0, Ordering::SeqCst);
                    }
                    handed.push(i);
                },
            );
        });
        assert_eq!(handed, (0..N).collect::<Vec<_>>(), "{what}");
    }
}

#[test]
fn the_bytes_narrow_the_window_to_its_floor() {
    for hand_any in [false, true] {
        bytes_narrow_the_window_to_its_floor(hand_any, true, false);
    }
}

// Outside a pool both paths search and hand over the items on this thread, and so does the
// entry point with the switch's value from the environment.
#[test]
fn runs_on_one_thread_outside_a_pool() {
    let want: Vec<(usize, usize)> = (0..20).map(|i| (i, i * 2)).collect();
    for hand_any in [false, true] {
        let mut handed = Vec::new();
        pass(
            hand_any,
            20,
            4,
            false,
            None,
            &|| (),
            &|_: &mut (), i| i * 2,
            &mut |i, value| handed.push((i, value)),
        );
        assert_eq!(handed, want, "hand_any {hand_any}");
    }
    let mut handed = Vec::new();
    search_in_order(
        20,
        4,
        false,
        None,
        &|| (),
        &|_: &mut (), i| i * 2,
        &mut |i, value| handed.push((i, value)),
    );
    assert_eq!(handed, want, "search_in_order");
}

// B17 probe (run by hand with `--ignored`): many passes whose first item hands out nested jobs
// at once, on more threads than CPUs, with `=0` and then with LOSAT_X_BNHANDANY. A pool thread
// that steals one of those jobs before it has started its loop runs the loop nested inside the
// stolen job's join wait (rayon-core 1.13 `take_local_job` pops the thread's own broadcast deque
// there), above unfinished work of item 0. A pass that makes no progress for LOSAT_B17_STALL_S
// seconds ends the process (exit 3).
#[test]
#[ignore]
fn probe_b17_many_passes_with_a_nested_first_item() {
    use rayon::prelude::*;
    use std::time::{Duration, Instant};
    let var = |name: &str, default: usize| {
        std::env::var(name)
            .ok()
            .and_then(|v| v.parse().ok())
            .unwrap_or(default)
    };
    let threads = var("LOSAT_B17_THREADS", 32);
    let passes = var("LOSAT_B17_PASSES", 100_000);
    let stall = var("LOSAT_B17_STALL_S", 20) as u64;
    let assist = var("LOSAT_B17_ASSIST", 1) == 1;
    let chunks = var("LOSAT_B17_CHUNKS", 256);
    let light = |x: usize| (0..200u64).fold(x as u64, |a, y| a.wrapping_mul(31).wrapping_add(y));
    for hand_any in [false, true] {
        let done = AtomicUsize::new(0);
        let start = Instant::now();
        std::thread::scope(|s| {
            s.spawn(|| {
                let mut last = 0;
                let mut since = Instant::now();
                loop {
                    std::thread::sleep(Duration::from_millis(200));
                    let now = done.load(Ordering::Relaxed);
                    if now >= passes {
                        return;
                    }
                    if now != last {
                        last = now;
                        since = Instant::now();
                    } else if since.elapsed() > Duration::from_secs(stall) {
                        eprintln!(
                            "B17 HANG at pass {now} of {passes} after {:.1} s (threads {threads} assist {assist} hand_any {hand_any})",
                            start.elapsed().as_secs_f64()
                        );
                        std::process::exit(3);
                    }
                }
            });
            pool(threads).install(|| {
                for p in 0..passes {
                    pass(
                        hand_any,
                        16,
                        2,
                        assist,
                        None,
                        &|| (),
                        &|_: &mut (), i: usize| -> u64 {
                            if i == 0 {
                                (0..chunks)
                                    .into_par_iter()
                                    .map(light)
                                    .reduce(|| 0, u64::wrapping_add)
                            } else {
                                light(i)
                            }
                        },
                        &mut |_, _| {},
                    );
                    done.store(p + 1, Ordering::Relaxed);
                }
            });
        });
        eprintln!(
            "B17 {passes} passes in {:.3} s (threads {threads} assist {assist} hand_any {hand_any})",
            start.elapsed().as_secs_f64()
        );
    }
}

// A delay of item `i` in pass `seed`: none, a spin, or a sleep of up to 2 ms, so that results
// arrive in an order that changes from pass to pass.
fn delay(seed: u64, i: usize) {
    let mut x = seed ^ (i as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15);
    x ^= x >> 31;
    x = x.wrapping_mul(0xBF58_476D_1CE4_E5B9);
    x ^= x >> 29;
    match x % 16 {
        0 => std::thread::sleep(std::time::Duration::from_micros(200 + x % 1800)),
        1..=4 => {
            let _ = work(i + (x % 64) as usize);
        }
        _ => {}
    }
}

// The search of `-db`'s window (`x_db_stream::search_window`): an item fails (`Err`) when `fails`
// says so, a search after the hand-over of the first error returns an empty result, and the
// hand-over merges in item order up to the first error. Returns what was merged and the error.
fn db_like_pass(
    hand_any: bool,
    threads: usize,
    n: usize,
    window: usize,
    seed: u64,
    fails: &(impl Fn(usize) -> bool + Sync),
) -> (Vec<(usize, u64)>, Option<usize>) {
    use std::sync::atomic::AtomicBool;
    let stop = AtomicBool::new(false);
    let mut merged = Vec::new();
    let mut first_error = None;
    pool(threads).install(|| {
        pass(
            hand_any,
            n,
            window,
            true,
            None,
            &|| (),
            &|_: &mut (), i| -> Result<Option<u64>, usize> {
                if stop.load(Ordering::Relaxed) {
                    return Ok(None);
                }
                delay(seed, i);
                if fails(i) {
                    Err(i)
                } else {
                    Ok(Some(work(i)))
                }
            },
            &mut |i, found| {
                if first_error.is_some() {
                    return;
                }
                match found {
                    Ok(Some(value)) => merged.push((i, value)),
                    Ok(None) => unreachable!("item {i} skipped before the first error"),
                    Err(item) => {
                        stop.store(true, Ordering::Relaxed);
                        first_error = Some(item);
                    }
                }
            },
        );
    });
    (merged, first_error)
}

// The hand-over of the finishing thread gives the owner's items, values and order, under random
// delays, for windows of one item to more than the items, at 1 to 8 threads, with and without the
// pending jobs (`assist`, which the switch's path runs anyway).
#[test]
fn hand_any_hands_over_what_the_owner_hands_over_in_its_order() {
    for (threads, n, window) in [
        (1, 10, 4),
        (2, 2, 128),
        (2, 300, 1),
        (3, 7, 100),
        (4, 1, 8),
        (4, 500, 2),
        (4, 500, 16),
        (8, 1000, 64),
    ] {
        for seed in 0..3u64 {
            for assist in [false, true] {
                let handed = |hand_any: bool| {
                    pool(threads).install(|| {
                        let mut handed: Vec<(usize, u64)> = Vec::new();
                        pass(
                            hand_any,
                            n,
                            window,
                            assist,
                            None,
                            &|| (),
                            &|_: &mut (), i| {
                                delay(seed, i);
                                work(i)
                            },
                            &mut |i, value| handed.push((i, value)),
                        );
                        handed
                    })
                };
                let want: Vec<(usize, u64)> = (0..n).map(|i| (i, work(i))).collect();
                let what = format!("threads {threads} n {n} window {window} seed {seed}");
                assert_eq!(handed(false), want, "owner, {what}");
                assert_eq!(handed(true), want, "hand any, {what}");
            }
        }
    }
}

// Items that fail (the `-db` window's read errors) under random delays: the first error in item
// order ends the merge after every item before it, with and without the switch.
#[test]
fn hand_any_returns_the_first_error_in_item_order_after_the_items_before_it() {
    for threads in [2usize, 4, 8] {
        for seed in 0..4u64 {
            let fails = |i: usize| (i as u64 * 7 + seed).is_multiple_of(61) && i >= 5;
            let first = (0..400).find(|&i| fails(i));
            let want: Vec<(usize, u64)> = (0..first.unwrap_or(400)).map(|i| (i, work(i))).collect();
            for hand_any in [false, true] {
                let (merged, error) = db_like_pass(hand_any, threads, 400, 16, seed, &fails);
                let what = format!("threads {threads} seed {seed} hand_any {hand_any}");
                assert_eq!(error, first, "{what}");
                assert_eq!(merged, want, "{what}");
            }
        }
        // no error, and an error in the first item
        for (fails, first) in [(400usize, None), (0, Some(0))] {
            for hand_any in [false, true] {
                let (merged, error) = db_like_pass(hand_any, threads, 400, 16, 9, &|i| i == fails);
                assert_eq!(error, first, "threads {threads} hand_any {hand_any}");
                assert_eq!(merged.len(), first.map_or(400, |_| 0));
            }
        }
    }
}

// The switch's threads claim no item `window` or more past the last one handed over.
#[test]
fn hand_any_claims_stay_within_the_window() {
    for (threads, window) in [(2usize, 1usize), (6, 12), (8, 3)] {
        let handed = AtomicUsize::new(0);
        let worst = AtomicUsize::new(0);
        pool(threads).install(|| {
            pass(
                true,
                2000,
                window,
                false,
                None,
                &|| (),
                &|_: &mut (), i| {
                    let ahead = i - handed.load(Ordering::SeqCst).min(i);
                    worst.fetch_max(ahead, Ordering::SeqCst);
                    delay(7, i);
                    work(i)
                },
                &mut |i, _| handed.store(i + 1, Ordering::SeqCst),
            );
        });
        // `handed` moves just before `hand_over` runs, as the owner's.
        assert!(
            worst.load(Ordering::SeqCst) <= window,
            "threads {threads} window {window}: {}",
            worst.load(Ordering::SeqCst)
        );
    }
}

// The bytes narrow the switch's window to its floor as they narrow the owner's
// (`the_bytes_narrow_the_window_to_its_floor`), also without `assist`, and the window opens again
// when a hand-over lowers them.
#[test]
fn hand_any_bytes_narrow_the_window_to_its_floor() {
    bytes_narrow_the_window_to_its_floor(true, false, true);
}

// A search that panics, and a hand-over that panics, end the switch's pass (the panic reaches the
// caller) without a thread left waiting.
#[test]
fn hand_any_a_failed_search_or_hand_over_stops_the_pass() {
    for failing in [0usize, 3, 299] {
        for in_hand_over in [false, true] {
            let outcome = std::panic::catch_unwind(|| {
                pool(4).install(|| {
                    pass(
                        true,
                        300,
                        16,
                        false,
                        None,
                        &|| (),
                        &|_: &mut (), i| {
                            assert!(in_hand_over || i != failing, "item {i} fails");
                            delay(1, i);
                            work(i)
                        },
                        &mut |i, _| assert!(!in_hand_over || i != failing, "hand-over {i}"),
                    );
                })
            });
            assert!(
                outcome.is_err(),
                "item {failing} in hand-over {in_hand_over}"
            );
        }
    }
}

// A parallel iterator inside every item (the pattern that hung LOSAT_X_BNSTREAM, #218), with
// random delays, at 2 to 8 threads: the switch's pass ends and hands over every item in order.
#[test]
fn hand_any_a_nested_parallel_call_in_every_participant_does_not_hang() {
    use rayon::prelude::*;
    for threads in 2..=8usize {
        let seed = threads as u64;
        let nested = |i: usize| -> u64 {
            delay(seed, i);
            (0..32usize)
                .into_par_iter()
                .map(|x| work(i + x))
                .reduce(|| 0, u64::wrapping_add)
        };
        let want: Vec<(usize, u64)> = (0..200).map(|i| (i, nested(i))).collect();
        for window in [1usize, 4, 64] {
            let handed = pool(threads).install(|| {
                let mut handed: Vec<(usize, u64)> = Vec::new();
                pass(
                    true,
                    200,
                    window,
                    false,
                    None,
                    &|| (),
                    &|_: &mut (), i| nested(i),
                    &mut |i, value| handed.push((i, value)),
                );
                handed
            });
            assert_eq!(handed, want, "threads {threads} window {window}");
        }
    }
}

// No owner waits for the slow first item: the thread that searched the other item finds none
// left and runs the chunks that the slow item's search hands out: as a free worker of the pool, for
// it leaves the pass, or, where it calls the pass and so holds the hand-over, as pending jobs
// (without `assist`; with `=0` the owner, when it is not the thread of item 0,
// spins and runs none). The first chunk holds until another thread has run a chunk (`Signal`);
// the wait gives up after a minute, and the assertion fails instead of the test hanging.
#[test]
fn hand_any_a_thread_with_no_item_left_helps_the_slow_item() {
    use rayon::prelude::*;
    use std::collections::HashSet;
    for _ in 0..4 {
        let runners = Signal::<HashSet<usize>>::default();
        let search = |_: &mut (), i: usize| -> u64 {
            if i == 0 {
                (0..64usize)
                    .into_par_iter()
                    .map(|x| {
                        runners.update(|runners| {
                            runners.insert(rayon::current_thread_index().unwrap());
                        });
                        if x == 0 {
                            runners.wait_until(|runners| runners.len() >= 2);
                        }
                        work(x)
                    })
                    .reduce(|| 0, u64::wrapping_add)
            } else {
                work(i)
            }
        };
        let handed = pool(2).install(|| {
            let mut handed: Vec<usize> = Vec::new();
            pass(true, 2, 128, false, None, &|| (), &search, &mut |i, _| {
                handed.push(i)
            });
            handed
        });
        assert_eq!(handed, vec![0, 1]);
        assert_eq!(
            runners.read(|runners| runners.len()),
            2,
            "the slow item's chunks ran on one thread"
        );
    }
}

// EXPERIMENT (LOSAT_X_BNUNITS, stage D1): with the batch's registry and no chunk claim open, a
// participant claims a new item before it runs a pending job of the pool, as without the registry.
// Item 0 queues a job (the second half of a `rayon::join`, as a look-ahead helper is queued) and
// waits until item 2 has started; item 1, on the other thread, waits until that job is queued, so
// that its thread comes back to its loop with the job pending and item 2 to claim. Catches a
// pending job run before every claim: the job would run (and, a look-ahead helper, wait for its
// loop's end) before item 2 is claimed.
#[test]
fn units_a_new_item_comes_before_a_pending_job_with_no_claim_open() {
    use std::sync::atomic::AtomicBool;
    use std::sync::Mutex;
    use std::time::{Duration, Instant};
    let wait_for = |flag: &AtomicBool| {
        let start = Instant::now();
        while !flag.load(Ordering::SeqCst) && start.elapsed() < Duration::from_secs(60) {
            std::thread::yield_now();
        }
    };
    for _ in 0..8 {
        let units = super::super::x_bnunits::XUnits::new(2);
        let (queued, item_2) = (AtomicBool::new(false), AtomicBool::new(false));
        let job_saw_item_2 = Mutex::new(None);
        let search = |_: &mut (), i: usize| -> usize {
            match i {
                0 => {
                    rayon::join(
                        || {
                            queued.store(true, Ordering::SeqCst);
                            wait_for(&item_2);
                        },
                        || {
                            *job_saw_item_2.lock().unwrap() = Some(item_2.load(Ordering::SeqCst));
                        },
                    );
                }
                1 => wait_for(&queued),
                _ => item_2.store(true, Ordering::SeqCst),
            }
            i
        };
        let handed = pool(2).install(|| {
            let mut handed: Vec<usize> = Vec::new();
            let mut shared = Window::new(3, 3, false, None);
            shared.units = Some(&units);
            drive(true, shared, &|| (), &search, &mut |i, _| handed.push(i));
            handed
        });
        assert_eq!(handed, vec![0, 1, 2]);
        assert_eq!(
            job_saw_item_2.into_inner().unwrap(),
            Some(true),
            "the pending job ran before item 2 was claimed"
        );
    }
}

// EXPERIMENT (LOSAT_X_BNUNITS): two threads of a pass with the batch's registry, both searching
// (items 0 and 1 meet); while item 0 is handed over the other thread searches item 1, claims item
// 2 or searches it, so neither is idle. With LOSAT_X_BNHANDANY item 2 waits for that hand-over,
// unless the thread that calls the pass searches it (which hands item 0 over after it); with `=0` it
// waits for nothing (its thread may be the owner), and once it has ended a thread may have left the
// pass: not looked at then.
// Each search holds its own guard, as a subject's search does. Catches a thread counted
// idle between two items (its hand-over and its next claim), whose token another thread's stage
// would take; and a guard kept after the pass.
#[test]
fn units_a_thread_between_two_items_is_not_idle() {
    use std::sync::atomic::AtomicBool;
    use std::time::{Duration, Instant};
    let wait_for = |done: &dyn Fn() -> bool| {
        let start = Instant::now();
        while !done() && start.elapsed() < Duration::from_secs(60) {
            std::thread::yield_now();
        }
    };
    for hand_any in [true, false] {
        for _ in 0..8 {
            let units = super::super::x_bnunits::XUnits::new(2);
            let (met, looked) = (AtomicUsize::new(0), AtomicBool::new(false));
            let ended_2 = AtomicBool::new(false);
            let mut in_hand_over = None;
            pool(2).install(|| {
                let caller = rayon::current_thread_index();
                let search = |_: &mut (), i: usize| {
                    let _busy = units.idle().busy();
                    if i < 2 {
                        met.fetch_add(1, Ordering::SeqCst);
                        wait_for(&|| met.load(Ordering::SeqCst) == 2);
                    } else {
                        if hand_any && rayon::current_thread_index() != caller {
                            wait_for(&|| looked.load(Ordering::SeqCst));
                        }
                        ended_2.store(true, Ordering::SeqCst);
                    }
                };
                let mut shared = Window::new(3, 3, false, None);
                shared.units = Some(&units);
                drive(hand_any, shared, &|| (), &search, &mut |i, ()| {
                    if i == 0 {
                        // (the count first: a thread leaves the pass after `ended_2`)
                        // (without `claimable`: item 2 may be unclaimed, and `idle` is then 0)
                        let idle = units.idle().uncounted();
                        in_hand_over = Some((idle, ended_2.load(Ordering::SeqCst)));
                        looked.store(true, Ordering::SeqCst);
                    }
                });
            });
            let (idle, ended) = in_hand_over.expect("item 0 is handed over");
            assert!(ended || idle == 0, "hand_any {hand_any}: {idle} idle");
            assert_eq!(units.idle().idle(), 2, "hand_any {hand_any}: a guard left");
        }
    }
}

// EXPERIMENT (LOSAT_X_BNUNITS, stage D1): items that hand their chunks to the ordered claim
// (`x_bnunits::x_claim_chunks`, one to six jobs) in a pass with the batch's registry, at 2 to 4
// threads, with LOSAT_X_BNHANDANY and with `=0`: every item is handed over once in item order with
// its chunks' lists merged in chunk order, no claimant job is left open, and the passes end within
// the test's timeout. Catches a claim inside a pass that hangs (a claimant job that no thread
// takes, a thread of the pass held in a claim's wait) and a claim or a merge out of order.
#[test]
fn units_items_with_ordered_claims_hand_over_in_order_without_a_hang() {
    use super::super::x_bnunits::{x_claim_chunks, XUnits};
    use std::sync::mpsc::RecvTimeoutError;
    use std::time::Duration;
    let chunk = |i: usize, c: usize| work(i * 100 + c);
    let want: Vec<(usize, Vec<u64>)> = (0..40)
        .map(|i| (i, (0..1 + i % 6).map(|c| chunk(i, c)).collect()))
        .collect();
    let (send, receive) = std::sync::mpsc::channel();
    let passes = std::thread::spawn(move || {
        for hand_any in [true, false] {
            for threads in 2..=4usize {
                let units = XUnits::new(threads);
                let search = |_: &mut (), i: usize| -> Vec<u64> {
                    let job_ends: Vec<usize> = (1..=1 + i % 6).collect();
                    let (merged, every) = x_claim_chunks(
                        &units,
                        &job_ends,
                        threads,
                        &|| (),
                        &|_: &mut (), c: usize| chunk(i, c),
                        Vec::<u64>::new(),
                        &|merged: &mut Vec<u64>, _: usize, list: u64| {
                            merged.push(list);
                            true
                        },
                    );
                    assert!(every, "item {i}: every list merged");
                    merged
                };
                let handed = pool(threads).install(|| {
                    let mut handed: Vec<(usize, Vec<u64>)> = Vec::new();
                    let mut shared = Window::new(40, 2 * threads, false, None);
                    shared.units = Some(&units);
                    drive(hand_any, shared, &|| (), &search, &mut |i, merged| {
                        handed.push((i, merged))
                    });
                    handed
                });
                assert_eq!(handed, want, "hand_any {hand_any} threads {threads}");
                assert!(!units.claims_open(), "every claimant job started");
            }
        }
        send.send(()).unwrap();
    });
    match receive.recv_timeout(Duration::from_secs(300)) {
        Ok(()) => passes.join().unwrap(),
        Err(RecvTimeoutError::Disconnected) => {
            std::panic::resume_unwind(passes.join().unwrap_err())
        }
        Err(RecvTimeoutError::Timeout) => panic!("a pass with ordered claims did not end in 300 s"),
    }
}

// EXPERIMENT (LOSAT_X_BNUNITS, stage D2d): the window as a source of items to claim
// (`XUnits::to_claim`), two threads, 4 items, a window of 2: on at the start, off once a claim
// found the window full (item 0's search waits for that), on again when items 0 and 1 are handed
// over (item 2 may be claimed then, and its search waits for this check; item 3 is left), off when
// the search of item 3, the last, starts (no other claim has looked: item 2's search waits for item
// 3's) and after the pass; with it the idle count's own mark of a pass (`XIdle::claimable`). Catches
// a source that is not set where the window moves (then the look-ahead helpers would stay on their
// loops beside items to claim), not cleared where a claim finds nothing (no thread would look
// ahead) or not cleared by the last claim (the last item's chunks would find no idle thread until
// another thread looked for an item).
#[test]
fn units_the_window_is_a_source_while_it_has_an_item() {
    use crate::utils::thread_wait_tests::wait_for;
    use std::sync::atomic::AtomicBool;
    for hand_any in [true, false] {
        let units = super::super::x_bnunits::XUnits::new(2);
        let (seen_on, last) = (AtomicBool::new(false), AtomicBool::new(false));
        let off = || !units.to_claim() && !units.idle().claimable();
        let search = |_: &mut (), i: usize| match i {
            0 => wait_for(|| !units.to_claim(), "a claim that finds the window full"),
            1 => assert!(
                units.to_claim() && units.idle().claimable(),
                "on until a claim finds nothing"
            ),
            2 => {
                wait_for(|| seen_on.load(Ordering::SeqCst), "the window's move");
                if hand_any {
                    wait_for(|| last.load(Ordering::SeqCst), "item 3's search");
                }
            }
            _ => {
                // (with `=0` the owner's hand-over of item 2 may set it for a moment)
                assert!(!hand_any || off(), "on in the last item's search");
                last.store(true, Ordering::SeqCst);
            }
        };
        let handed = pool(2).install(|| {
            let mut handed: Vec<usize> = Vec::new();
            let mut shared = Window::new(4, 2, false, None);
            shared.units = Some(&units);
            drive(hand_any, shared, &|| (), &search, &mut |i, ()| {
                if i == 1 {
                    // (off for a moment at most, where the other thread's claim found none just
                    // before the window moved)
                    wait_for(|| units.to_claim(), "the source on with item 3 left");
                    seen_on.store(true, Ordering::SeqCst);
                }
                handed.push(i);
            });
            handed
        });
        assert_eq!(handed, vec![0, 1, 2, 3], "hand_any {hand_any}");
        assert!(off(), "hand_any {hand_any}: on after the pass");
    }
}

// EXPERIMENT (LOSAT_X_BNUNITS, stage D2d): a look-ahead helper that waits on its loop goes back to
// the pass when the window moves, and claims the item: three threads, 3 items, a window of 2. Item
// 1's search runs an ordered loop with look-ahead, whose helper is the third thread (the window is
// full, so that thread is idle); it evaluates the two open indexes and stays, as the loop has more
// to open. Then item 0 ends, and its hand-over and the loop both wait until item 2 has started,
// which only the helper's thread can claim. A helper held to its loop's end hangs both (they give
// up after a minute, and the test fails).
#[test]
fn units_a_look_ahead_helper_claims_the_item_when_the_window_moves() {
    use super::super::x_bnunits::{x_ahead_loop, XUnits};
    use super::super::XAheadScratch;
    use crate::utils::thread_wait_tests::wait_for;
    use crate::utils::xahead::Ahead;
    use std::sync::atomic::AtomicBool;
    let units = XUnits::new(3);
    let ahead: Ahead<usize> = Ahead::new(8);
    let (zero_started, two_started) = (AtomicBool::new(false), AtomicBool::new(false));
    let compute = |index: usize, _: &mut XAheadScratch<'_>| index + 100;
    let wait_for_two = || wait_for(|| two_started.load(Ordering::SeqCst), "item 2's search");
    let search = |_: &mut (), i: usize| match i {
        0 => {
            zero_started.store(true, Ordering::SeqCst);
            wait_for(|| ahead.counts().0 == 2, "the helper's two values");
        }
        1 => {
            wait_for(|| zero_started.load(Ordering::SeqCst), "item 0's search");
            wait_for(
                || !units.to_claim() && units.idle().idle() == 1,
                "an idle thread and nothing to claim",
            );
            x_ahead_loop(Some(&units), Some(&ahead), 3, &compute, |offer| {
                // opens 0 and 1, then "not yet" at 2 of a loop of 6
                assert!(ahead.x_announce_while(0, 6, |j| (j < 2).then_some(true)));
                offer();
                wait_for_two();
            });
        }
        _ => two_started.store(true, Ordering::SeqCst),
    };
    let handed = pool(3).install(|| {
        let mut handed: Vec<usize> = Vec::new();
        let mut shared = Window::new(3, 2, false, None);
        shared.units = Some(&units);
        drive(true, shared, &|| (), &search, &mut |i, ()| {
            if i == 0 {
                wait_for_two();
            }
            handed.push(i);
        });
        handed
    });
    assert_eq!(handed, vec![0, 1, 2]);
    assert_eq!(ahead.counts().0, 2);
    wait_for(|| units.idle().idle() == 3, "every guard and token back");
}

// EXPERIMENT (LOSAT_X_BNHANDANY, `Window::wake_for_items`): the thread that hands results over wakes
// the sleeping threads once for a run of results, where the run ends or half the window is open,
// and in a window with a bound again when a hand-over lowers the bytes that filled it meanwhile.
// Catches a wake per item (the wakes of 28,000 short subjects were a cost of their own) and a run
// whose end wakes nobody. With no thread waiting it wakes nobody (the write of every wake took
// the line from all threads, 336,000 short subjects), unless the window's source came on, for which
// a thread that is not counted may sleep: then once.
#[test]
fn a_run_of_results_wakes_the_sleepers_once() {
    let store = |shared: &Window<'_, usize, Infallible>, items: std::ops::Range<usize>| {
        for i in items {
            *shared.slots[i % shared.window].lock().unwrap() = Some(Stored::Found(i));
            shared.ready[i % shared.window].store(true, Ordering::SeqCst);
        }
    };
    let hand = |shared: &Window<'_, usize, Infallible>,
                each: &mut (dyn FnMut(usize, usize) + Send)| {
        let before = shared.wakes.0.load(Ordering::SeqCst);
        shared.hand_over_ready(0, &InTurn::new(each));
        shared.wakes.0.load(Ordering::SeqCst) - before
    };
    // 8 of 20 items claimed, a window of 8: full, no thread waiting.
    let units = super::super::x_bnunits::XUnits::new(1);
    for (source, wakes) in [(false, 0), (true, 1)] {
        let mut shared = Window::new(20, 8, false, None);
        shared.next.0.store(8, Ordering::SeqCst);
        if source {
            shared.source = Some(units.pass_source());
            shared.note_source();
            assert!(!units.to_claim(), "full");
        }
        store(&shared, 0..3);
        assert_eq!(hand(&shared, &mut |_, _| {}), wakes, "source {source}");
        store(&shared, 3..5);
        assert_eq!(hand(&shared, &mut |_, _| {}), 0, "source {source}, on");
    }

    // The same window with a thread that waits.
    let shared = Window::new(20, 8, false, None);
    let _waiting = Waiting::new(&shared.waiting.0);
    shared.next.0.store(8, Ordering::SeqCst);
    let mut handed = Vec::new();
    store(&shared, 0..3);
    assert_eq!(hand(&shared, &mut |i, _| handed.push(i)), 1, "a run of 3");
    store(&shared, 3..8);
    assert_eq!(hand(&shared, &mut |i, _| handed.push(i)), 1, "a run of 5");
    assert_eq!(handed, (0..8).collect::<Vec<_>>());

    // 4 items claimed; past 2 an item needs the waiting bytes at 10 or fewer. Item 0's hand-over
    // stands for a search that adds bytes after the wake, item 1's lowers them.
    let bytes = AtomicUsize::new(0);
    let bound = WaitingBound {
        floor: 2,
        waiting_bytes: &bytes,
        max_bytes: 10,
    };
    let shared = Window::new(20, 8, false, Some(bound));
    let _waiting = Waiting::new(&shared.waiting.0);
    shared.next.0.store(4, Ordering::SeqCst);
    store(&shared, 0..2);
    let wakes = hand(&shared, &mut |i, _| {
        bytes.store(if i == 0 { 100 } else { 0 }, Ordering::SeqCst);
    });
    assert_eq!(wakes, 2, "the bytes went down again");
}

// EXPERIMENT (LOSAT_X_BNHANDANY, `Window::participant`): a thread that finds no room to claim is
// counted as waiting until its next item. Two threads, a window of one item: item 0's search ends
// once the other thread is counted; either thread hands item 0 over (the one that waits may still be
// spinning) and stays there until the other has claimed item 1. That thread then holds the hand-over
// with no item left: it is counted, sleeps, and is the only one counted while item 1 is searched.
// Catches a thread that sleeps without the count (no hand-over wakes it) and a count that stays
// (every hand-over wakes).
#[test]
fn a_thread_counts_as_waiting_until_its_next_item() {
    use crate::utils::thread_wait_tests::wait_for;
    use std::sync::atomic::AtomicBool;
    let shared = Window::new(2, 1, false, None);
    let waiting = || shared.waiting.0.load(Ordering::SeqCst);
    let started_1 = AtomicBool::new(false);
    let search = |_: &mut (), i: usize| {
        if i == 0 {
            wait_for(|| waiting() == 1, "the other thread counted as waiting");
        } else {
            started_1.store(true, Ordering::SeqCst);
            let asleep = || shared.sleepers.0.load(Ordering::SeqCst) == 1;
            wait_for(asleep, "the holder's sleep");
            assert_eq!(waiting(), 1, "the holder alone is counted during item 1");
        }
    };
    let mut handed = Vec::new();
    let mut each = |i: usize, (): ()| {
        if i == 0 {
            wait_for(|| started_1.load(Ordering::SeqCst), "item 1's search");
        }
        handed.push(i);
    };
    let hand_over = InTurn::new(&mut each);
    pool(2).broadcast(|ctx| shared.participant(ctx.index(), &|| (), &search, &hand_over));
    assert_eq!(handed, [0, 1]);
    assert_eq!(waiting(), 0, "no thread is counted after the pass");
}

// EXPERIMENT (LOSAT_X_BNHANDANY, `Window::hands_over`): after a result is stored the hand-over is
// the thread's that held it last; another thread's from an item claimed half a window past the last
// one handed over. Catches a hand-over that goes from thread to thread with every short subject,
// and one that waits for its holder however much is waiting.
#[test]
fn the_hand_over_stays_with_its_last_holder_until_half_a_window_is_claimed() {
    let shared = Window::<usize, Infallible>::new(20, 8, false, None);
    shared.next.0.store(1, Ordering::SeqCst);
    *shared.slots[0].lock().unwrap() = Some(Stored::Found(0));
    shared.ready[0].store(true, Ordering::SeqCst);
    let mut handed = Vec::new();
    let mut each = |i: usize, _: usize| handed.push(i);
    assert!(shared.hand_over_ready(1, &InTurn::new(&mut each)));
    assert!(!shared.hand_over_ready(2, &InTurn::new(&mut each)));
    assert_eq!(handed, [0]);
    for (ahead, other) in [(0, false), (3, false), (4, true), (7, true)] {
        assert!(
            shared.hands_over(1, 1 + ahead, 1),
            "the holder, {ahead} ahead"
        );
        assert_eq!(
            shared.hands_over(2, 1 + ahead, 1),
            other,
            "another thread, {ahead} ahead"
        );
    }
    // the window reaches the last item (19) once 12 are handed over: a hand-over opens none
    assert!(shared.hands_over(2, 18, 11) && !shared.hands_over(2, 19, 12));
    assert!(shared.hands_over(1, 12, 12));
}

// EXPERIMENT (LOSAT_X_BNHANDANY, `drive`): the hand-over of a pass starts with the thread that calls
// it. Two threads, a window of all 40 items, item 0's result stored before the pass: the other
// thread ends an item first (the caller's items end after it started a second one) and leaves item 0
// to the caller (its second item waits for that hand-over). Catches a first holder left to chance:
// the hit lists of each pass then grew in another thread's heap.
#[test]
fn the_hand_over_of_a_pass_starts_with_the_thread_that_calls_it() {
    use crate::utils::thread_wait_tests::wait_for;
    use std::sync::atomic::AtomicBool;
    let others = AtomicUsize::new(0);
    let handed_0 = AtomicBool::new(false);
    pool(2).install(|| {
        let caller = rayon::current_thread_index();
        let search = |_: &mut (), _: usize| {
            if rayon::current_thread_index() == caller {
                let second = "the other thread's second item";
                wait_for(|| others.load(Ordering::SeqCst) >= 2, second);
            } else if others.fetch_add(1, Ordering::SeqCst) >= 1 {
                wait_for(|| handed_0.load(Ordering::SeqCst), "the first hand-over");
            }
        };
        let shared = Window::new(40, 40, false, None);
        shared.next.0.store(1, Ordering::SeqCst);
        *shared.slots[0].lock().unwrap() = Some(Stored::Found(()));
        shared.ready[0].store(true, Ordering::SeqCst);
        let mut handed = Vec::new();
        drive(true, shared, &|| (), &search, &mut |i, ()| {
            if i == 0 {
                assert_eq!(rayon::current_thread_index(), caller);
                handed_0.store(true, Ordering::SeqCst);
            }
            handed.push(i);
        });
        assert_eq!(handed, (0..40).collect::<Vec<_>>());
    });
}

// EXPERIMENT (LOSAT_X_BNHANDANY, `Window::participant`): a thread that does not hold the hand-over
// takes it after the item it claimed half a window ahead: the fifth of a window of 8 (the holder,
// thread 1, never comes). Catches a thread that hands over only where it finds the window full.
#[test]
fn a_thread_takes_the_hand_over_after_an_item_half_a_window_ahead() {
    let shared = Window::<usize, Infallible>::new(20, 8, false, None);
    shared.holder.0.store(1, Ordering::SeqCst);
    let searched = AtomicUsize::new(0);
    let search = |_: &mut (), i: usize| {
        searched.fetch_add(1, Ordering::SeqCst);
        i
    };
    let mut handed = Vec::new();
    let mut each = |i: usize, _: usize| handed.push((i, searched.load(Ordering::SeqCst)));
    shared.participant(2, &|| (), &search, &InTurn::new(&mut each));
    assert_eq!(handed.len(), 20);
    assert_eq!(
        handed[..6],
        [(0, 5), (1, 5), (2, 5), (3, 5), (4, 5), (5, 6)]
    );
}

// EXPERIMENT (LOSAT_X_BNHANDANY, `Window::participant`): with no item left a thread leaves the pass
// and what is there to the holder of the hand-over, which hands it over (`Window::leaves`). Catches a
// hand-over that goes to whichever thread ends last.
#[test]
fn with_no_item_left_only_the_holder_hands_over() {
    let shared = Window::<usize, Infallible>::new(8, 8, false, None);
    shared.next.0.store(8, Ordering::SeqCst);
    shared.handed.0.store(7, Ordering::SeqCst);
    shared.holder.0.store(1, Ordering::SeqCst);
    *shared.slots[7].lock().unwrap() = Some(Stored::Found(7));
    shared.ready[7].store(true, Ordering::SeqCst);
    assert!(!shared.hands_over(2, 7, 7), "thread 1 holds it");
    let mut handed = Vec::new();
    let mut each = |i: usize, _: usize| handed.push(i);
    let search = |_: &mut (), i: usize| -> usize { panic!("no item is left, {i} searched") };
    shared.participant(2, &|| (), &search, &InTurn::new(&mut each));
    assert!(shared.ready[7].load(Ordering::SeqCst), "left to thread 1");
    shared.participant(1, &|| (), &search, &InTurn::new(&mut each));
    assert_eq!(handed, [7]);
}

// EXPERIMENT (LOSAT_X_BNHANDANY, `drive`): a pass whose items all fit in its window is handed over by
// the thread that calls it alone, also the results of items that end after it found none left (random
// delays). Catches a hit list that grows in the heaps of several threads.
#[test]
fn a_pass_within_its_window_is_handed_over_by_the_thread_that_calls_it() {
    for (threads, n) in [(2usize, 3usize), (4, 9), (8, 40)] {
        for seed in 0..8u64 {
            pool(threads).install(|| {
                let caller = rayon::current_thread_index();
                let mut handed = Vec::new();
                let search = |_: &mut (), i: usize| delay(seed, i);
                pass(true, n, n, true, None, &|| (), &search, &mut |i, ()| {
                    handed.push((i, rayon::current_thread_index()));
                });
                assert_eq!(handed, (0..n).map(|i| (i, caller)).collect::<Vec<_>>());
            });
        }
    }
}

// EXPERIMENT (LOSAT_X_BNHANDANY, `Window::participant`): a result does not wait for the holder where
// another thread finds no room to claim (`Claim::Full`). Two threads: the one that searched item 0
// hands it over and holds the hand-over; its next item, 2, waits until item 1 is handed over, which
// the other thread stores with less than half a window claimed. That thread hands it over when the
// bytes leave it no room (a floor of 2 items). Else item 2 gives up after a minute and the test
// fails.
#[test]
fn a_thread_with_no_room_to_claim_hands_over_for_a_holder_in_a_long_item() {
    use crate::utils::thread_wait_tests::wait_for;
    use std::sync::atomic::AtomicBool;
    let bytes = AtomicUsize::new(100);
    let bound = WaitingBound {
        floor: 2,
        waiting_bytes: &bytes,
        max_bytes: 10,
    };
    let (started_2, handed_1) = (AtomicBool::new(false), AtomicBool::new(false));
    let search = |_: &mut (), i: usize| match i {
        1 => wait_for(|| started_2.load(Ordering::SeqCst), "item 2's search"),
        2 => {
            started_2.store(true, Ordering::SeqCst);
            wait_for(|| handed_1.load(Ordering::SeqCst), "item 1's hand-over");
        }
        _ => {}
    };
    let handed = pool(2).install(|| {
        let mut handed: Vec<usize> = Vec::new();
        // (the window is all 40 items: half of it is not claimed before item 2 ends)
        pass(
            true,
            40,
            64,
            false,
            Some(bound),
            &|| (),
            &search,
            &mut |i, ()| {
                if i == 1 {
                    handed_1.store(true, Ordering::SeqCst);
                }
                handed.push(i);
            },
        );
        handed
    });
    assert_eq!(handed, (0..40).collect::<Vec<_>>());
}

// EXPERIMENT (LOSAT_X_BNUNITS, stage D2d, `Window::note_moved`): the source comes on again when a
// hand-over lowers the waiting bytes, not only when the window's start moves. 3 of 20 items
// claimed, room for a fourth (past the floor of 2) only by the bytes.
#[test]
fn a_hand_over_that_lowers_the_bytes_turns_the_source_on() {
    let units = super::super::x_bnunits::XUnits::new(1);
    let bytes = AtomicUsize::new(100);
    let bound = WaitingBound {
        floor: 2,
        waiting_bytes: &bytes,
        max_bytes: 10,
    };
    let mut shared = Window::<usize, Infallible>::new(20, 8, false, Some(bound));
    shared.source = Some(units.pass_source());
    shared.next.0.store(3, Ordering::SeqCst);
    shared.note_source();
    assert!(!units.to_claim(), "full by the bytes");
    *shared.slots[0].lock().unwrap() = Some(Stored::Found(0));
    shared.ready[0].store(true, Ordering::SeqCst);
    let mut each = |_: usize, _: usize| {
        assert!(
            !units.to_claim(),
            "item 3 is at the floor, the bytes are up"
        );
        bytes.store(0, Ordering::SeqCst);
    };
    assert!(shared.hand_over_ready(0, &InTurn::new(&mut each)));
    assert!(units.to_claim(), "the bytes went down");
}

/// Steps whose every third item, and item 0, has a finish: what each step was given, in order.
#[derive(Default)]
struct Steps {
    settled: Vec<usize>,
    saved: Vec<(usize, u64)>,
}

/// The finish of `Steps`: how many run at once, and the most that did.
#[derive(Clone, Copy)]
struct Slow<'a> {
    running: &'a AtomicUsize,
    most: &'a AtomicUsize,
    wait_for: usize,
}

/// Waits until `done`; a test whose pass waits for ever fails here.
fn wait_until(done: impl Fn() -> bool) {
    let start = std::time::Instant::now();
    while !done() {
        assert!(start.elapsed().as_secs() < 120, "nothing came");
        std::thread::yield_now();
    }
}

impl Finish<usize, u64, u64> for Slow<'_> {
    fn has_finish(&self, found: &u64) -> bool {
        found.is_multiple_of(3)
    }

    // The first finishes wait for each other: one thread at a time would never end.
    fn finish(&self, _: usize, settled: &mut u64) {
        if !self.has_finish(settled) {
            return;
        }
        let running = self.running.fetch_add(1, Ordering::SeqCst) + 1;
        self.most.fetch_max(running, Ordering::SeqCst);
        wait_until(|| self.most.load(Ordering::SeqCst) >= self.wait_for);
        *settled += 1_000_000;
        self.running.fetch_sub(1, Ordering::SeqCst);
    }
}

struct WithFinish<'a>(Steps, Slow<'a>);

impl<'a> InOrder<usize, u64> for WithFinish<'a> {
    type Settled = u64;
    type Finish = Slow<'a>;

    fn finisher(&self) -> Slow<'a> {
        self.1
    }

    fn hand_over(&mut self, i: usize, found: u64) {
        assert!(!self.1.has_finish(&found));
        self.0.settled.push(i);
        self.0.saved.push((i, found));
    }

    fn settle_next(&mut self, i: usize, found: u64) -> (u64, bool) {
        self.0.settled.push(i);
        (found, self.1.has_finish(&found))
    }

    fn save(&mut self, i: usize, settled: u64) {
        self.0.saved.push((i, settled));
    }
}

// LOSAT_X_BNHANDANY on and off: items are settled and saved in item order, each finished once where it
// has a finish, whatever order the finishes end in, and with the switch `threads` finishes run at once
// (the test fails where the thread that hands over runs them one after another). Catches a finish run under the hand-over's lock, an
// item saved before its finish, one settled out of order, and a pass that leaves a finish behind.
#[test]
fn finishes_run_beside_each_other_and_their_items_are_saved_in_order() {
    for hand_any in [true, false] {
        for (threads, n, window) in [(2, 40, 8), (4, 200, 16), (4, 5, 64), (8, 300, 130)] {
            let (running, most) = (AtomicUsize::new(0), AtomicUsize::new(0));
            // (with LOSAT_X_BNHANDANY=0 only the owner settles, and it takes finishes too)
            let at_once = if hand_any { threads } else { 1 };
            let wait_for = at_once.min(n / 3).min(window / 3);
            let slow = Slow {
                running: &running,
                most: &most,
                wait_for,
            };
            let mut steps = WithFinish(Steps::default(), slow);
            let search = |_: &mut (), i: usize| {
                std::hint::black_box(work(i));
                i as u64
            };
            pool(threads).install(|| {
                let shared = Window::new(n, window, true, None);
                drive(hand_any, shared, &|| (), &search, &mut steps);
            });
            let finished = |i: usize| i as u64 + if i.is_multiple_of(3) { 1_000_000 } else { 0 };
            let want: Vec<_> = (0..n).map(|i| (i, finished(i))).collect();
            assert_eq!(steps.0.saved, want, "{hand_any} {threads} {n}");
            assert!(steps.0.settled.iter().copied().eq(0..n), "settled in order");
            assert!(most.load(Ordering::SeqCst) >= wait_for);
        }
    }
}

// The drivers without a window (`hand_over_all`): the same steps.
#[test]
fn results_that_are_all_there_are_settled_finished_and_saved_in_order() {
    let (running, most) = (AtomicUsize::new(0), AtomicUsize::new(0));
    let slow = Slow {
        running: &running,
        most: &most,
        wait_for: 2,
    };
    // (the first items have no finish, so they are saved at once)
    let results: Vec<u64> = (1..40).collect();
    let mut steps = WithFinish(Steps::default(), slow);
    pool(4).install(|| hand_over_all(results, &mut steps));
    assert!(steps.0.settled.iter().copied().eq(0..39));
    let finished = |found: u64| {
        found
            + if found.is_multiple_of(3) {
                1_000_000
            } else {
                0
            }
    };
    let want: Vec<_> = (0..39).map(|i| (i, finished(i as u64 + 1))).collect();
    assert_eq!(steps.0.saved, want);
}

// A job of the pool on the thread that holds the hand-over (a wait inside a chunk's search again) leaves
// the finish alone, and the hand-over starts a job for it again when it lets go. Catches a long
// finish that keeps the hand-over from every other item.
#[test]
fn the_thread_that_hands_over_leaves_a_finish_to_the_others() {
    let (running, most) = (AtomicUsize::new(0), AtomicUsize::new(0));
    let slow = Slow {
        running: &running,
        most: &most,
        wait_for: 1,
    };
    let shared = Window::<u64, u64>::new(4, 4, false, None);
    let mut steps = WithFinish(Steps::default(), slow);
    let started = AtomicUsize::new(0);
    let start_job = || {
        started.fetch_add(1, Ordering::SeqCst);
        // (here the job comes at once, to the thread that settles the item)
        shared.ticket(Some(1), &slow);
    };
    let in_turn = InTurn {
        start_job: Some(&start_job),
        ..InTurn::new(&mut steps)
    };
    shared.store(0, Stored::Found(0));
    shared.store(1, Stored::Found(1));
    assert!(shared.hand_over_ready(1, &in_turn));
    // Declined under the hand-over, then started again and taken after it.
    assert_eq!(started.load(Ordering::SeqCst), 2);
    assert_eq!(shared.handed.0.load(Ordering::SeqCst), 2);
    assert_eq!(steps.0.saved, [(0, 1_000_000), (1, 1)]);
}

// LOSAT_X_BNHANDANY, every item claimed: while the thread that held the hand-over runs a finish, or a
// long search, another one settles the next long item before it leaves. Each of four threads has one
// item; the searches of the later ones end once the first finish runs, which ends only beside the
// three others. Catches a finish that waits for the thread that held the hand-over.
#[test]
fn a_long_item_is_settled_while_its_holder_runs_a_finish() {
    for round in 0..50 {
        let (running, most) = (AtomicUsize::new(0), AtomicUsize::new(0));
        let slow = Slow {
            running: &running,
            most: &most,
            wait_for: 4,
        };
        let claimed = AtomicUsize::new(0);
        let search = |_: &mut (), i: usize| {
            claimed.fetch_add(1, Ordering::SeqCst);
            wait_until(|| claimed.load(Ordering::SeqCst) == 4);
            wait_until(|| i == 0 || most.load(Ordering::SeqCst) > 0);
            3 * i as u64
        };
        let mut steps = WithFinish(Steps::default(), slow);
        pool(4).install(|| {
            let shared = Window::new(4, 64, true, None);
            drive(true, shared, &|| (), &search, &mut steps);
        });
        let want: Vec<_> = (0..4).map(|i| (i, 1_000_000 + 3 * i as u64)).collect();
        assert_eq!(steps.0.saved, want, "round {round}");
    }
}

/// The items of a short pass: one without a finish, one with, and one that has none once it is
/// settled (a long sequence without a hit).
#[derive(Clone, Copy, PartialEq)]
enum Item {
    Short,
    Long,
    Empty,
}

#[derive(Default)]
struct Nothing(usize);

struct FinishNothing;

impl Finish<usize, Item, Item> for FinishNothing {
    fn has_finish(&self, found: &Item) -> bool {
        *found != Item::Short
    }

    fn finish(&self, _: usize, _: &mut Item) {}
}

impl InOrder<usize, Item> for Nothing {
    type Settled = Item;
    type Finish = FinishNothing;

    fn finisher(&self) -> FinishNothing {
        FinishNothing
    }

    fn hand_over(&mut self, i: usize, found: Item) {
        self.save(i, found);
    }

    fn settle_next(&mut self, _: usize, found: Item) -> (Item, bool) {
        (found, found == Item::Long)
    }

    fn save(&mut self, i: usize, _: Item) {
        assert_eq!(i, self.0);
        self.0 += 1;
    }
}

// LOSAT_X_BNHANDANY: many passes of one to three items whose searches and finishes take no time, in
// several pools at once with more threads than CPUs, so that a thread stops anywhere between two
// steps: every pass saves every item. (A thread that leaves the pass as its last holder while an
// item is not saved, `Window::leaves`, ends it with a panic, but which order the threads take is
// chance: the passes here seldom show it.)
#[test]
fn short_passes_on_more_threads_than_cpus_save_every_item() {
    use Item::{Empty, Long, Short};
    const PASSES: usize = 2_000;
    let items: [&[Item]; 6] = [
        &[Long],
        &[Short, Long],
        &[Long, Short],
        &[Empty, Short],
        &[Long, Long, Short],
        &[Empty, Long, Short],
    ];
    let cpus = std::thread::available_parallelism().map_or(4, usize::from);
    let start = std::time::Instant::now();
    let passes = AtomicUsize::new(0);
    std::thread::scope(|scope| {
        for number in 0..(cpus / 2 + 1).max(4) {
            let passes = &passes;
            scope.spawn(move || {
                let pool = pool(2 + number % 3);
                for pass in 0..PASSES {
                    if start.elapsed().as_secs() >= 3 {
                        break;
                    }
                    let items = items[(pass + number) % items.len()];
                    let mut steps = Nothing::default();
                    pool.install(|| {
                        let shared = Window::new(items.len(), 64, true, None);
                        let search = |_: &mut (), i: usize| items[i];
                        drive(true, shared, &|| (), &search, &mut steps);
                    });
                    assert_eq!(steps.0, items.len());
                    passes.fetch_add(1, Ordering::Relaxed);
                }
            });
        }
    });
    eprintln!("{passes:?} passes in {:?}", start.elapsed());
}

/// Every item has a finish, and that of item 6 panics; keeps the items saved.
struct Panics<'a>(&'a mut Vec<usize>);

struct PanicsAtSix;

impl Finish<usize, usize, usize> for PanicsAtSix {
    fn has_finish(&self, _: &usize) -> bool {
        true
    }

    fn finish(&self, i: usize, _: &mut usize) {
        assert!(i != 6, "the finish of item 6");
    }
}

impl InOrder<usize, usize> for Panics<'_> {
    type Settled = usize;
    type Finish = PanicsAtSix;

    fn finisher(&self) -> PanicsAtSix {
        PanicsAtSix
    }

    fn hand_over(&mut self, _: usize, _: usize) {
        unreachable!("every item has a finish");
    }

    fn settle_next(&mut self, _: usize, found: usize) -> (usize, bool) {
        (found, true)
    }

    fn save(&mut self, i: usize, _: usize) {
        self.0.push(i);
    }
}

// A panic in a finish, on a thread of the pass or in a job of the pool, ends the pass with that panic:
// no thread waits for the item, and nothing after it is saved. Catches a pass that hangs (each runs
// on a thread of its own, which the test waits for no longer than two minutes), or that returns as
// if it had handed over every item.
#[test]
fn a_panic_in_a_finish_ends_the_pass() {
    for hand_any in [true, false] {
        for (threads, n, window) in [(2, 40, 8), (4, 8, 64), (4, 200, 16)] {
            let (ended, end) = std::sync::mpsc::channel();
            std::thread::spawn(move || {
                let mut saved = Vec::new();
                let mut steps = Panics(&mut saved);
                let search = |_: &mut (), i: usize| {
                    std::hint::black_box(work(i));
                    i
                };
                let pass = std::panic::AssertUnwindSafe(|| {
                    pool(threads).install(|| {
                        let shared = Window::new(n, window, true, None);
                        drive(hand_any, shared, &|| (), &search, &mut steps);
                    });
                });
                let result = std::panic::catch_unwind(pass);
                let _ = ended.send((result, saved));
            });
            let (result, saved) = end
                .recv_timeout(std::time::Duration::from_secs(120))
                .expect("the pass ends");
            let panic = result.expect_err("the pass fails");
            if hand_any {
                let text = panic.downcast_ref::<&str>().copied();
                assert_eq!(text, Some("the finish of item 6"), "{threads} {n}");
            }
            assert!(saved.len() <= 6 && saved.iter().copied().eq(0..saved.len()));
        }
    }
}
