//! Unit tests for `XAheadBoard`: most-remaining scheduling, holds' suppression/wakeup (BLASTX's
//! `starting_batches`), owner cross-loop help in `Ahead::take_or`, and helper panic propagation
//! (moved from BLASTX's redo board, `blastx/runtime/x_redo_board_tests.rs`, with the board); and a
//! loop on the board (`x_run_loop`, blastn's loops with LOSAT_X_BNUNITS): helpers that leave and
//! are offered again, an owner that never waits for a helper, a helper's panic, the owner's help to
//! another loop, and one scratch per thread for two loops at once (the first three moved from
//! `utils/xahead_tests.rs`, where they ran on stage D2a's units).

use super::XAheadBoard;
use crate::utils::thread_wait_tests::{wait_for, Signal};
use crate::utils::xahead::Ahead;
use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};
use std::sync::{Arc, Barrier, Mutex};

fn test_pool(threads: usize) -> rayon::ThreadPool {
    rayon::ThreadPoolBuilder::new()
        .num_threads(threads)
        .build()
        .unwrap()
}

fn new_board() -> Arc<XAheadBoard<()>> {
    Arc::new(XAheadBoard::new())
}

fn new_ahead(cap: usize) -> Arc<Ahead<usize>> {
    Arc::new(Ahead::x_new_napping(cap))
}

#[test]
fn run_one_prefers_set_with_most_remaining_matches() {
    let board = new_board();
    let small = Arc::new(Ahead::<usize>::x_new_napping(8));
    let large = Arc::new(Ahead::<usize>::x_new_napping(16));
    small.announce(0, 4, |_| true);
    large.announce(0, 12, |_| true);

    let small_hits = AtomicUsize::new(0);
    let large_hits = AtomicUsize::new(0);
    let step_small = || {
        let Some(i) = small.claim() else {
            return false;
        };
        small.evaluate(i, &mut (), &|idx, _| {
            small_hits.fetch_add(1, Ordering::Relaxed);
            idx
        });
        true
    };
    let step_large = || {
        let Some(i) = large.claim() else {
            return false;
        };
        large.evaluate(i, &mut (), &|idx, _| {
            large_hits.fetch_add(1, Ordering::Relaxed);
            idx
        });
        true
    };

    let g_small = board.register(&*small, &step_small);
    let g_large = board.register(&*large, &step_large);

    // First 8 steps must drain `large` down from 12 remaining to 4 remaining before touching `small`.
    for _ in 0..8 {
        assert!(board.run_one(None));
    }
    assert_eq!(large_hits.load(Ordering::Relaxed), 8);
    assert_eq!(small_hits.load(Ordering::Relaxed), 0);

    // Excluding `large` lets `small` run even while `large` still has remaining items.
    assert!(board.run_one(Some(g_large.set())));
    assert_eq!(small_hits.load(Ordering::Relaxed), 1);

    assert!(g_small.finish().is_none());
    assert!(g_large.finish().is_none());
}

#[test]
fn starting_batches_suppresses_and_resumes_helpers() {
    let pool = test_pool(3);
    let board = new_board();
    let ahead = new_ahead(16);
    ahead.announce(0, 16, |_| true);

    let step = || {
        let Some(i) = ahead.claim() else {
            return false;
        };
        ahead.evaluate(i, &mut (), &|idx, _| idx * 3);
        true
    };
    let g_start = board.register(&*ahead, &step);

    pool.install(|| {
        let starting = board.x_hold();
        board.spawn_helper();
        // Helpers must not be queued or claim while a batch is marked as starting.
        assert_eq!(board.helpers.queued.load(Ordering::SeqCst), 0);
        assert_eq!(ahead.counts().0, 0);
        // Dropping the starting guard wakes helpers, which must drain all 16 items themselves.
        drop(starting);
        wait_for(
            || ahead.counts().0 == 16,
            "resumed helpers to evaluate all 16 items",
        );
        let mut results = Vec::new();
        for i in 0..16 {
            let v = ahead
                .take_or(
                    i,
                    &mut (),
                    &|idx, _| panic!("owner should not compute item {idx} after helpers resumed"),
                    || false,
                )
                .expect("resumed helpers must have evaluated every item");
            results.push(v);
        }
        assert_eq!(ahead.counts(), (16, 16));
        assert_eq!(results, (0..16).map(|i| i * 3).collect::<Vec<_>>());
    });
    assert!(g_start.finish().is_none());
}

#[test]
fn waiting_owner_helps_other_batch_in_take_or() {
    let pool = test_pool(2);
    let board = new_board();
    let a = Arc::new(Ahead::<usize>::x_new_napping(2));
    let b = Arc::new(Ahead::<usize>::x_new_napping(8));
    a.announce(0, 1, |_| true);
    b.announce(0, 4, |_| true);

    let b_helped = Signal::<usize>::default();
    let gate = Arc::new(Barrier::new(2));

    let step_b = || {
        let Some(i) = b.claim() else {
            return false;
        };
        b.evaluate(i, &mut (), &|idx, _| {
            b_helped.update(|helped| *helped += 1);
            idx + 10
        });
        true
    };
    let g_b = board.register(&*b, &step_b);

    let step_a = || {
        let Some(i) = a.claim() else {
            return false;
        };
        a.evaluate(i, &mut (), &|idx, _| {
            gate.wait();
            // Wait until owner A has helped at least one item of B while waiting for A[0]
            // (`Signal`: a minute at most; then the test fails).
            b_helped.wait_until(|&helped| helped > 0);
            idx + 100
        });
        true
    };
    let g_a = board.register(&*a, &step_a);

    pool.install(|| {
        rayon::join(
            || {
                assert!(board.run_one(Some(g_b.set())));
            },
            || {
                gate.wait();
                let got = a.take_or(0, &mut (), &|idx, _| idx + 100, || {
                    board.run_one(Some(g_a.set()))
                });
                assert_eq!(got, Some(100));
            },
        );
    });
    assert!(!b_helped.gave_up() && b_helped.read(|&helped| helped >= 1));
    assert!(g_a.finish().is_none());
    assert!(g_b.finish().is_none());
}

#[test]
fn helper_panic_is_propagated_by_finish() {
    let pool = test_pool(2);
    let board = new_board();
    let ahead = Arc::new(Ahead::<usize>::x_new_napping(4));
    ahead.announce(0, 4, |_| true);
    let calls = AtomicUsize::new(0);

    // Panic before claiming any item: `run_one` must close the panicking set on the first failure
    // and return `false` instead of spinning while `ahead.has_open()` stays true.
    let step = || -> bool {
        calls.fetch_add(1, Ordering::Relaxed);
        panic!("redo helper boom");
    };
    let guard = board.register(&*ahead, &step);
    pool.install(|| {
        assert!(!board.run_one(None));
    });
    assert_eq!(calls.load(Ordering::Relaxed), 1);
    let payload = guard.finish().expect("helper panic must be captured");
    let msg = payload
        .downcast_ref::<&str>()
        .copied()
        .or_else(|| payload.downcast_ref::<String>().map(String::as_str))
        .unwrap_or("");
    assert_eq!(msg, "redo helper boom");
}

#[test]
fn spawn_helper_wakes_multiple_helpers_in_parallel() {
    let pool = test_pool(4);
    let board = new_board();
    let ahead = Arc::new(Ahead::<usize>::x_new_napping(8));
    ahead.announce(0, 3, |_| true);
    let entered = Arc::new(Barrier::new(3));
    let done = AtomicUsize::new(0);

    let step = || {
        let Some(i) = ahead.claim() else {
            return false;
        };
        ahead.evaluate(i, &mut (), &|idx, _| {
            // All 3 helpers must be running concurrently for this barrier to release.
            entered.wait();
            done.fetch_add(1, Ordering::Relaxed);
            idx
        });
        true
    };
    let g_par = board.register(&*ahead, &step);
    pool.install(|| {
        board.spawn_helper();
        wait_for(|| done.load(Ordering::Relaxed) == 3, "3 parallel helpers");
    });
    assert!(g_par.finish().is_none());
    assert_eq!(ahead.counts().0, 3);
}

#[test]
fn helper_loop_yields_mid_burst_when_batch_starts_and_resumes() {
    let pool = test_pool(2);
    let board = new_board();
    let ahead = new_ahead(16);
    ahead.announce(0, 8, |_| true);
    let first_started = Arc::new(Barrier::new(2));
    let release_first = Arc::new(Barrier::new(2));

    let step = || {
        let Some(i) = ahead.claim() else {
            return false;
        };
        ahead.evaluate(i, &mut (), &|idx, _| {
            if idx == 0 {
                first_started.wait();
                release_first.wait();
            }
            idx * 5
        });
        true
    };
    let g_yield = board.register(&*ahead, &step);
    pool.install(|| {
        board.spawn_helper();
        first_started.wait();
        // Take a hold (BLASTX's starting batch) before item 0 finishes so the helper loop exits right after
        // item 0 without claiming items 1..8.
        let starting_guard = board.x_hold();
        release_first.wait();
        wait_for(
            || {
                board.helpers.running.load(Ordering::SeqCst) == 0
                    && board.helpers.queued.load(Ordering::SeqCst) == 0
            },
            "helper to yield on the hold",
        );
        assert_eq!(ahead.counts().0, 1);
        drop(starting_guard);
        wait_for(
            || ahead.counts().0 == 8,
            "resumed helper loop to drain remaining items",
        );
    });
    assert!(g_yield.finish().is_none());
    assert_eq!(ahead.counts().0, 8);
}

// No NCBI counterpart (scheduling only): runs `test` on a thread of its own and fails if it does
// not end within a minute (a unit test of a schedule that must not hang).
fn within_a_minute(test: impl FnOnce() + Send + 'static) {
    let (done, ended) = std::sync::mpsc::channel();
    let runner = std::thread::spawn(move || {
        test();
        let _ = done.send(());
    });
    match ended.recv_timeout(std::time::Duration::from_secs(60)) {
        Ok(()) => runner.join().unwrap(),
        // The test panicked: its thread ended without sending; join gives its panic.
        Err(std::sync::mpsc::RecvTimeoutError::Disconnected) => {
            std::panic::resume_unwind(runner.join().unwrap_err())
        }
        Err(std::sync::mpsc::RecvTimeoutError::Timeout) => panic!("hung for a minute"),
    }
}

// No NCBI counterpart (scheduling only): a helper of a loop on the board (`x_run_loop`) evaluates
// what it can claim, then gives its scratch back to its thread's slot, stops counting its thread
// helping and returns, so that the thread runs another job of the pool while the loop goes on; the
// owner's next offer spawns a helper again, which evaluates the newly opened indexes with the same
// scratch. A helper held to the loop's end (`utils::xahead::with_helpers`) keeps its thread: the
// other job would not run.
#[test]
fn run_loop_helpers_leave_and_are_offered_again() {
    within_a_minute(|| {
        let compute = |index: usize, scratch: &mut u64| {
            *scratch += 1;
            index + 100
        };
        let ahead: Ahead<usize> = Ahead::new(8);
        let board = Arc::new(XAheadBoard::<u64>::new());
        let made = AtomicUsize::new(0);
        let make = || {
            made.fetch_add(1, Ordering::SeqCst);
            0u64
        };
        let free_scratches = || {
            let mut count = 0;
            board.x_each_slot(|_| count += 1);
            count
        };
        let idle = crate::utils::threading::XIdle::new(2);
        let pool = test_pool(2);
        pool.install(|| {
            board.x_run_loop(&ahead, Some(&idle), &make, &compute, |offer, _help| {
                // Offers 0 and 1, then "not yet" at 2 of a loop of 6.
                assert!(ahead.x_announce_while(0, 6, |j| (j < 2).then_some(true)));
                offer();
                wait_for(|| ahead.counts().0 == 2, "the helper's first two values");
                wait_for(|| free_scratches() == 1, "the helper's scratch back");
                wait_for(|| idle.idle() == 2, "the helper's thread no longer helping");
                // The other thread is free: it runs a job spawned now (the owner never runs it,
                // it only sleeps in `wait_for`).
                let ran = Arc::new(AtomicBool::new(false));
                let flag = Arc::clone(&ran);
                rayon::spawn(move || flag.store(true, Ordering::SeqCst));
                wait_for(
                    || ran.load(Ordering::SeqCst),
                    "another job on the helper's thread",
                );
                // New indexes: the offer spawns a helper, which evaluates the later four.
                assert!(ahead.x_announce_while(2, 6, |_| Some(true)));
                offer();
                wait_for(|| ahead.counts().0 == 6, "the later values");
                for index in 0..6 {
                    assert_eq!(
                        ahead.take_or(index, &mut 0, &compute, || false),
                        Some(index + 100)
                    );
                }
            })
        });
        assert_eq!(ahead.counts(), (6, 6));
        assert_eq!(made.load(Ordering::SeqCst), 1);
        let mut left = Vec::new();
        board.x_each_slot(|scratch| left.push(*scratch));
        assert_eq!(left, [6u64]);
        // A search that ends frees them while a queued helper job still holds the board.
        board.x_clear_slots();
        board.x_each_slot(|_| panic!("a scratch left in the board"));
    });
}

// No NCBI counterpart (scheduling only): the owner never waits for a helper to start. The pool's
// other thread is held by another job until the loop is over, so no helper runs: the owner
// evaluates every index itself, and the loop ends (the helper it spawned runs on its thread after
// the loop and claims nothing: the loop is off the board).
#[test]
fn run_loop_owner_never_waits_for_a_helper() {
    within_a_minute(|| {
        let compute = |index: usize, _: &mut u64| index * 2;
        let ahead: Ahead<usize> = Ahead::new(8);
        let board = Arc::new(XAheadBoard::<u64>::new());
        let made = AtomicUsize::new(0);
        let make = || {
            made.fetch_add(1, Ordering::SeqCst);
            0u64
        };
        let pool = test_pool(2);
        let started = Arc::new(AtomicBool::new(false));
        let release = Arc::new(AtomicBool::new(false));
        let (held, free) = (Arc::clone(&started), Arc::clone(&release));
        pool.spawn(move || {
            held.store(true, Ordering::SeqCst);
            while !free.load(Ordering::SeqCst) {
                std::thread::sleep(std::time::Duration::from_millis(1));
            }
        });
        wait_for(
            || started.load(Ordering::SeqCst),
            "the job that holds a thread",
        );
        let total = pool.install(|| {
            board.x_run_loop(&ahead, None, &make, &compute, |offer, help| {
                let mut total = 0;
                for index in 0..100 {
                    if ahead.announce(index, 100, |_| true) {
                        offer();
                    }
                    total += ahead
                        .take_or(index, &mut 0, &compute, help)
                        .unwrap_or_else(|| compute(index, &mut 0));
                }
                total
            })
        });
        release.store(true, Ordering::SeqCst);
        assert_eq!(total, 9900);
        assert_eq!(ahead.counts(), (0, 0));
        assert_eq!(made.load(Ordering::SeqCst), 0);
    });
}

// No NCBI counterpart (scheduling only): a helper whose evaluation panics puts its index back on
// offer (`Reopen`) and closes its loop on the board; the owner evaluates that index and the rest
// itself, the loop ends with the serial result, and the helper's panic comes out of `x_run_loop`
// after it.
#[test]
fn run_loop_helper_panic_is_evaluated_by_the_owner() {
    within_a_minute(|| {
        let ahead: Ahead<usize> = Ahead::new(8);
        let board = Arc::new(XAheadBoard::<u64>::new());
        let made = AtomicUsize::new(0);
        let make = || {
            made.fetch_add(1, Ordering::SeqCst);
            0u64
        };
        let idle = crate::utils::threading::XIdle::new(2);
        let pool = test_pool(2);
        let panicked = AtomicBool::new(false);
        let total = Mutex::new(None);
        let unwound = pool.install(|| {
            let owner = rayon::current_thread_index();
            let compute = |index: usize, _: &mut u64| {
                if index == 5 && rayon::current_thread_index() != owner {
                    panicked.store(true, Ordering::SeqCst);
                    panic!("a helper's evaluation of 5");
                }
                index * 3
            };
            std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
                board.x_run_loop(&ahead, Some(&idle), &make, &compute, |offer, help| {
                    let mut sum = 0;
                    for index in 0..40 {
                        if ahead.announce(index, 40, |_| true) {
                            offer();
                        }
                        if index == 0 {
                            wait_for(|| panicked.load(Ordering::SeqCst), "the helper's panic");
                        }
                        sum += ahead
                            .take_or(index, &mut 0, &compute, help)
                            .unwrap_or_else(|| compute(index, &mut 0));
                    }
                    *total.lock().unwrap() = Some(sum);
                })
            }))
        });
        assert_eq!(*total.lock().unwrap(), Some((0..40).map(|i| i * 3).sum()));
        let payload = unwound.expect_err("the helper's panic");
        assert_eq!(
            payload.downcast_ref::<&str>(),
            Some(&"a helper's evaluation of 5")
        );
        assert_eq!(idle.idle(), 2);
        assert!(made.load(Ordering::SeqCst) <= 2);
    });
}

// No NCBI counterpart (scheduling only): the owner of a loop on the board whose next index a
// helper is producing, with none of its own loop left to claim, evaluates an index of another open
// loop of the board (the help `x_run_loop` hands its body, which the body passes to
// `Ahead::take_or`) instead of idling. Loop B (registered by hand) has one index; loop A two. The
// helper (the pool's other thread) picks A, which has more left, and its evaluation of A's index 0
// ends only after B's index ran; the owner claims A's index 1 itself, then, with A's index 0 still
// running, runs B's index on its own thread. Without the help the owner would idle and the helper
// would wait for B: the test fails (a minute at most).
#[test]
fn run_loop_owner_helps_another_loop_while_its_index_runs() {
    within_a_minute(|| {
        let pool = test_pool(2);
        let board = Arc::new(XAheadBoard::<u64>::new());
        let b: Ahead<usize> = Ahead::new(8);
        b.announce(0, 1, |_| true);
        let b_thread = Signal::<Option<usize>>::default();
        let step_b = || {
            let Some(index) = b.claim() else {
                return false;
            };
            b.evaluate(index, &mut (), &|index, _| {
                b_thread.update(|thread| *thread = rayon::current_thread_index());
                index + 10
            });
            true
        };
        let g_b = board.register(&b, &step_b);
        let a: Ahead<usize> = Ahead::new(8);
        let a_started = AtomicBool::new(false);
        let compute = |index: usize, scratch: &mut u64| {
            *scratch += 1;
            if index == 0 {
                a_started.store(true, Ordering::SeqCst);
                // `Signal`: a minute at most; then the test fails.
                b_thread.wait_until(|thread| thread.is_some());
            }
            index + 100
        };
        let (owner, values) = pool.install(|| {
            let owner = rayon::current_thread_index();
            let values = board.x_run_loop(&a, None, &|| 0u64, &compute, |offer, help| {
                assert!(a.announce(0, 2, |_| true));
                offer();
                wait_for(
                    || a_started.load(Ordering::SeqCst),
                    "the helper on A's index 0",
                );
                (0..2)
                    .map(|index| a.take_or(index, &mut 0, &compute, help))
                    .collect::<Vec<_>>()
            });
            (owner, values)
        });
        assert_eq!(values, [Some(100), Some(101)]);
        assert!(!b_thread.gave_up());
        assert_eq!(b_thread.read(|thread| *thread), owner);
        assert_eq!(
            b.take_or(0, &mut (), &|index, _| index + 10, || false),
            Some(10)
        );
        assert!(g_b.finish().is_none());
    });
}

// No NCBI counterpart (scheduling only): the board keeps one scratch per thread of its pool for all
// the loops on it: two loops at once on a pool of 4, each owner helping the other's loop, make at
// most 4 scratches (a scratch per evaluation, or per loop and helper, would make more), and each
// owner's result is the serial one.
#[test]
fn run_loop_two_loops_share_one_scratch_per_thread() {
    within_a_minute(|| {
        let n = 3000;
        let value = |index: usize| -> u64 {
            let mut x = index as u64 ^ 0x9E37_79B9_7F4A_7C15;
            for _ in 0..(index % 5) * 2000 {
                x = x
                    .wrapping_mul(6364136223846793005)
                    .wrapping_add(1442695040888963407);
            }
            x
        };
        let serial = (0..n).fold(0u64, |sum, index| {
            sum.wrapping_mul(31).wrapping_add(value(index))
        });
        let board = Arc::new(XAheadBoard::<u64>::new());
        let made = AtomicUsize::new(0);
        let make = || {
            made.fetch_add(1, Ordering::SeqCst);
            0u64
        };
        let compute = |index: usize, scratch: &mut u64| {
            *scratch += 1;
            value(index)
        };
        let idle = crate::utils::threading::XIdle::new(4);
        let run = |window: usize| {
            let ahead: Ahead<u64> = Ahead::new(window);
            let sum = board.x_run_loop(&ahead, Some(&idle), &make, &compute, |offer, help| {
                let mut sum = 0u64;
                let mut own = 0u64;
                for index in 0..n {
                    if ahead.announce(index, n, |_| true) {
                        offer();
                    }
                    let value = ahead
                        .take_or(index, &mut own, &compute, help)
                        .unwrap_or_else(|| compute(index, &mut own));
                    sum = sum.wrapping_mul(31).wrapping_add(value);
                }
                sum
            });
            eprintln!(
                "window {window}: evaluated ahead, taken {:?}",
                ahead.counts()
            );
            sum
        };
        let pool = test_pool(4);
        let sums = pool.install(|| rayon::join(|| run(16), || run(64)));
        assert_eq!(sums, (serial, serial));
        let made = made.load(Ordering::SeqCst);
        assert!(made <= 4, "{made} scratches for 4 threads");
        assert_eq!(idle.idle(), 4);
    });
}
