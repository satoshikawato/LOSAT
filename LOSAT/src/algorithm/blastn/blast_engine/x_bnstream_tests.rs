use super::{drive, search_in_order, WaitingBound, Window};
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
        let busy = Arc::new(AtomicBool::new(false));
        let release = Arc::new(AtomicBool::new(false));
        {
            let (busy, release) = (Arc::clone(&busy), Arc::clone(&release));
            pool.spawn(move || {
                busy.store(true, Ordering::SeqCst);
                while !release.load(Ordering::SeqCst) {
                    std::hint::spin_loop();
                }
            });
        }
        while !busy.load(Ordering::SeqCst) {
            std::thread::yield_now();
        }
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
// in its deque) holds until another thread has run a chunk, so that the test does not depend
// on the other threads being scheduled before item 0 ends on a loaded host (CI ran it at ~50 %
// failures), or until a deadline. Where help must come the deadline is 30 s, so that the
// assertion fails instead of the test hanging: an owner and helpers of `=0` that ignored
// `assist` (the `-db` path's) would never take a chunk. The `=0` loop without `assist` (the
// `-subject` path's) runs no pending job, so no other thread takes a chunk there before the
// deadline of 200 ms: one that took one would have changed that loop.
#[test]
fn waiting_threads_run_a_long_items_nested_jobs_with_assist() {
    use rayon::prelude::*;
    use std::collections::HashSet;
    use std::sync::Mutex;
    use std::time::{Duration, Instant};
    let threads = 4;
    for (hand_any, assist, helped) in [
        (false, true, true),
        (false, false, false),
        (true, true, true),
        (true, false, true),
    ] {
        let hold = Duration::from_millis(if helped { 30_000 } else { 200 });
        let runners: Mutex<HashSet<usize>> = Mutex::new(HashSet::new());
        let search = |_: &mut (), i: usize| -> u64 {
            if i == 0 {
                (0..256usize)
                    .into_par_iter()
                    .map(|x| {
                        runners
                            .lock()
                            .unwrap()
                            .insert(rayon::current_thread_index().unwrap());
                        if x == 0 {
                            let deadline = Instant::now() + hold;
                            while runners.lock().unwrap().len() < 2 && Instant::now() < deadline {
                                std::thread::yield_now();
                            }
                        }
                        (0..20_000u64).fold(x as u64, |a, y| a.wrapping_mul(31).wrapping_add(y))
                    })
                    .reduce(|| 0, u64::wrapping_add)
            } else {
                work(i)
            }
        };
        let handed = pool(threads).install(|| {
            let mut handed: Vec<usize> = Vec::new();
            pass(
                hand_any,
                64,
                8,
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
        let ran = runners.lock().unwrap().len();
        if helped {
            assert!(ran > 1, "the long item ran on one thread ({what})");
        } else {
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
// window until the other threads have gone as far as they may.
#[test]
fn the_bytes_narrow_the_window_to_its_floor() {
    const N: usize = 64;
    const WINDOW: usize = 32;
    const FLOOR: usize = 8;
    for hand_any in [false, true] {
        for (waiting, last_while_held) in [(1usize, FLOOR - 1), (0, WINDOW - 1)] {
            let waiting_bytes = AtomicUsize::new(waiting);
            let highest = AtomicUsize::new(0);
            let mut handed = Vec::new();
            pool(4).install(|| {
                pass(
                    hand_any,
                    N,
                    WINDOW,
                    true,
                    Some(WaitingBound {
                        floor: FLOOR,
                        waiting_bytes: &waiting_bytes,
                        max_bytes: 0,
                    }),
                    &|| (),
                    &|_: &mut (), i| {
                        highest.fetch_max(i, Ordering::SeqCst);
                        if i == 0 {
                            let deadline =
                                std::time::Instant::now() + std::time::Duration::from_secs(30);
                            while highest.load(Ordering::SeqCst) < last_while_held
                                && std::time::Instant::now() < deadline
                            {
                                std::thread::yield_now();
                            }
                            std::thread::sleep(std::time::Duration::from_millis(50));
                            assert_eq!(highest.load(Ordering::SeqCst), last_while_held);
                        }
                        i
                    },
                    &mut |i, value| {
                        assert_eq!(i, value);
                        handed.push(i);
                    },
                );
            });
            assert_eq!(
                handed,
                (0..N).collect::<Vec<_>>(),
                "waiting {waiting} hand_any {hand_any}"
            );
        }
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
// (`the_bytes_narrow_the_window_to_its_floor`), and the window opens again when a hand-over
// lowers them.
#[test]
fn hand_any_bytes_narrow_the_window_to_its_floor() {
    const N: usize = 64;
    const WINDOW: usize = 32;
    const FLOOR: usize = 8;
    for (waiting, last_while_held) in [(1usize, FLOOR - 1), (0, WINDOW - 1)] {
        let waiting_bytes = AtomicUsize::new(waiting);
        let highest = AtomicUsize::new(0);
        let mut handed = Vec::new();
        pool(4).install(|| {
            pass(
                true,
                N,
                WINDOW,
                false,
                Some(WaitingBound {
                    floor: FLOOR,
                    waiting_bytes: &waiting_bytes,
                    max_bytes: 0,
                }),
                &|| (),
                &|_: &mut (), i| {
                    highest.fetch_max(i, Ordering::SeqCst);
                    if i == 0 {
                        let deadline =
                            std::time::Instant::now() + std::time::Duration::from_secs(30);
                        while highest.load(Ordering::SeqCst) < last_while_held
                            && std::time::Instant::now() < deadline
                        {
                            std::thread::yield_now();
                        }
                        std::thread::sleep(std::time::Duration::from_millis(50));
                        assert_eq!(highest.load(Ordering::SeqCst), last_while_held);
                    }
                    i
                },
                &mut |i, value| {
                    assert_eq!(i, value);
                    if i == 0 {
                        // the first hand-over lowers the bytes: the window opens
                        waiting_bytes.store(0, Ordering::SeqCst);
                    }
                    handed.push(i);
                },
            );
        });
        assert_eq!(handed, (0..N).collect::<Vec<_>>(), "waiting {waiting}");
    }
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
// left, leaves the pass and, a free worker of the pool, runs the chunks that the slow item's
// search hands out (without `assist`; with `=0` the owner, when it is not the thread of item 0,
// spins and runs none). The first chunk holds until another thread has run a chunk; the deadline
// ends the wait so that the assertion fails instead of the test hanging.
#[test]
fn hand_any_a_thread_with_no_item_left_leaves_the_pass() {
    use rayon::prelude::*;
    use std::collections::HashSet;
    use std::sync::Mutex;
    use std::time::{Duration, Instant};
    for _ in 0..4 {
        let runners: Mutex<HashSet<usize>> = Mutex::new(HashSet::new());
        let search = |_: &mut (), i: usize| -> u64 {
            if i == 0 {
                (0..64usize)
                    .into_par_iter()
                    .map(|x| {
                        runners
                            .lock()
                            .unwrap()
                            .insert(rayon::current_thread_index().unwrap());
                        if x == 0 {
                            let deadline = Instant::now() + Duration::from_secs(30);
                            while runners.lock().unwrap().len() < 2 && Instant::now() < deadline {
                                std::thread::yield_now();
                            }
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
            runners.lock().unwrap().len(),
            2,
            "the slow item's chunks ran on one thread"
        );
    }
}
