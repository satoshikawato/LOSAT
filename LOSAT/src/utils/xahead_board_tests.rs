//! Unit tests for `XAheadBoard`: most-remaining scheduling, holds' suppression/wakeup (BLASTX's
//! `starting_batches`), owner cross-loop help in `Ahead::take_or`, and helper panic propagation
//! (moved from BLASTX's redo board, `blastx/runtime/x_redo_board_tests.rs`, with the board); and a
//! loop on the board (`x_run_loop`, blastn's loops with LOSAT_X_BNUNITS): helper jobs for idle
//! threads only, a helper that stays on its loop and leaves it when something can be claimed or the
//! loop ends, an owner that never waits for a helper, a helper's panic, and one scratch
//! per helping thread, freed when it leaves, also for two loops at once.

use super::XAheadBoard;
use crate::utils::thread_wait_tests::{wait_for, Signal};
use crate::utils::threading::XIdle;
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

// No NCBI counterpart (scheduling only): a board of blastn's loops, the idle count of its pool's
// `threads`, and its helpers' scratches: made, alive now, the most alive at once, and the last
// values of those freed.
struct Loops {
    board: Arc<XAheadBoard<()>>,
    idle: Arc<XIdle>,
    made: AtomicUsize,
    live: AtomicUsize,
    live_max: AtomicUsize,
    freed: Mutex<Vec<u64>>,
}

// No NCBI counterpart (scheduling only): a helper's scratch, counted in its `Loops`.
struct Scratch<'a> {
    value: u64,
    loops: &'a Loops,
}

impl Drop for Scratch<'_> {
    fn drop(&mut self) {
        self.loops.freed.lock().unwrap().push(self.value);
        self.loops.live.fetch_sub(1, Ordering::SeqCst);
    }
}

impl Loops {
    fn new(threads: usize) -> Self {
        Loops {
            board: Arc::new(XAheadBoard::new()),
            idle: Arc::new(XIdle::new(threads)),
            made: AtomicUsize::new(0),
            live: AtomicUsize::new(0),
            live_max: AtomicUsize::new(0),
            freed: Mutex::default(),
        }
    }

    // `x_run_loop` on this board, whose helpers' scratches are counted.
    fn run<R: Send, T>(
        &self,
        ahead: &Ahead<R>,
        to_claim: &(impl Fn() -> bool + Sync),
        compute: &(impl Fn(usize, &mut u64) -> R + Sync),
        body: impl FnOnce(&dyn Fn()) -> T,
    ) -> T {
        self.board.x_run_loop(
            ahead,
            &self.idle,
            to_claim,
            &|| {
                self.made.fetch_add(1, Ordering::SeqCst);
                let now = self.live.fetch_add(1, Ordering::SeqCst) + 1;
                self.live_max.fetch_max(now, Ordering::SeqCst);
                Scratch {
                    value: 0,
                    loops: self,
                }
            },
            &|index: usize, scratch: &mut Scratch<'_>| compute(index, &mut scratch.value),
            body,
        )
    }

    // The scratches alive now.
    fn live(&self) -> usize {
        self.live.load(Ordering::SeqCst)
    }

    // The helper jobs the offers spawned.
    fn jobs(&self) -> usize {
        self.board.x_jobs.load(Ordering::SeqCst)
    }

    // Every helper job has ended, or will not start before its token is back: no thread counted, no
    // token out (a job leaves the count a moment after its loop let it go).
    fn wait_for_no_helper(&self, threads: usize) {
        wait_for(|| self.idle.idle() == threads, "every helper job's end");
    }
}

// No NCBI counterpart (scheduling only): an offer spawns one helper job per idle thread: none with
// every thread counted, `free` with that many idle, and none more while they stay on the loop; and
// none while there is something to claim. An offer that spawned a job per opened index whoever is
// idle would spawn 3 in each case.
#[test]
fn run_loop_offers_a_job_only_to_an_idle_thread() {
    within_a_minute(|| {
        for (free, claimable) in [(0, false), (1, false), (2, false), (3, false), (3, true)] {
            let loops = Loops::new(4);
            let ahead: Ahead<usize> = Ahead::new(8);
            let compute = |index: usize, _: &mut u64| index + 100;
            let want = if claimable { 0 } else { free };
            test_pool(4).install(|| {
                // (the owner is the fourth thread)
                let counted: Vec<_> = (free..3)
                    .map(|_| loops.idle.try_take().expect("an idle thread"))
                    .collect();
                loops.run(&ahead, &|| claimable, &compute, |offer| {
                    assert!(ahead.x_announce_while(0, 12, |j| (j < 6).then_some(true)));
                    offer();
                    assert_eq!(loops.jobs(), want, "{free} idle");
                    if want > 0 {
                        wait_for(|| ahead.counts().0 == 6, "the first values");
                    }
                    assert!(ahead.x_announce_while(4, 12, |_| Some(true)));
                    offer();
                    assert_eq!(loops.jobs(), want, "{free} idle, the second offer");
                    for index in 4..12 {
                        let value = ahead
                            .take_or(index, &mut 0, &compute, || false)
                            .unwrap_or_else(|| compute(index, &mut 0));
                        assert_eq!(value, index + 100);
                    }
                });
                drop(counted);
            });
            loops.wait_for_no_helper(4);
            assert!(loops.made.load(Ordering::SeqCst) <= want);
        }
    });
}

// No NCBI counterpart (scheduling only): a helper stays on its loop, counted and with its scratch,
// while the window is empty, and evaluates the indexes opened next without a new offer. A helper
// that returned to the pool whenever none was open would leave them to a new job. The 20 ms sleep
// only gives a helper that leaves wrongly the time to leave.
#[test]
fn run_loop_helper_stays_over_an_empty_window() {
    within_a_minute(|| {
        let loops = Loops::new(2);
        let ahead: Ahead<usize> = Ahead::new(8);
        let compute = |index: usize, scratch: &mut u64| {
            *scratch += 1;
            index + 100
        };
        test_pool(2).install(|| {
            loops.run(&ahead, &|| false, &compute, |offer| {
                // Offers 0 and 1, then "not yet" at 2 of a loop of 6.
                assert!(ahead.x_announce_while(0, 6, |j| (j < 2).then_some(true)));
                offer();
                wait_for(|| ahead.counts().0 == 2, "the helper's first two values");
                std::thread::sleep(std::time::Duration::from_millis(20));
                assert_eq!(loops.idle.idle(), 0, "the helper is on the loop");
                assert_eq!(loops.live(), 1, "with its scratch");
                assert!(ahead.x_announce_while(2, 6, |_| Some(true)));
                wait_for(|| ahead.counts().0 == 6, "the later values");
                for index in 0..6 {
                    assert_eq!(
                        ahead.take_or(index, &mut 0, &compute, || false),
                        Some(index + 100)
                    );
                }
            });
            // The one scratch, of all six values, is gone with the loop, not with the board.
            assert_eq!(loops.live(), 0, "a scratch left after the loop");
        });
        assert_eq!(*loops.freed.lock().unwrap(), [6u64]);
        loops.wait_for_no_helper(2);
        assert_eq!(ahead.counts(), (6, 6));
        assert_eq!(loops.jobs(), 1);
        assert_eq!(loops.made.load(Ordering::SeqCst), 1);
    });
}

// No NCBI counterpart (scheduling only): a helper leaves its loop before its next index once there
// is something to claim (set while it evaluates index 2: it evaluates no fourth), also where it
// waits at an empty window, and its thread is idle and free for another job while the loop goes on;
// no offer spawns a job until nothing is left to claim. A helper held to the loop's end would keep
// its thread.
#[test]
fn run_loop_helper_leaves_when_something_can_be_claimed() {
    within_a_minute(|| {
        let loops = Loops::new(2);
        let ahead: Ahead<usize> = Ahead::new(8);
        let claimable = AtomicBool::new(false);
        let compute = |index: usize, _: &mut u64| {
            if index == 2 {
                claimable.store(true, Ordering::SeqCst);
            }
            index + 100
        };
        test_pool(2).install(|| {
            loops.run(
                &ahead,
                &|| claimable.load(Ordering::SeqCst),
                &compute,
                |offer| {
                    assert!(ahead.x_announce_while(0, 8, |j| (j < 6).then_some(true)));
                    offer();
                    wait_for(|| ahead.counts().0 == 3, "the helper's first three values");
                    wait_for(|| loops.idle.idle() == 1, "the helper's thread idle");
                    assert_eq!(loops.live(), 0, "a scratch left by a helper that left");
                    assert_eq!(ahead.counts().0, 3);
                    // The other thread is free: it runs a job spawned now (the owner never runs
                    // it, it only sleeps in `wait_for`).
                    let ran = Arc::new(AtomicBool::new(false));
                    let flag = Arc::clone(&ran);
                    rayon::spawn(move || flag.store(true, Ordering::SeqCst));
                    wait_for(
                        || ran.load(Ordering::SeqCst),
                        "another job on the helper's thread",
                    );
                    offer();
                    assert_eq!(loops.jobs(), 1, "no job while something can be claimed");
                    claimable.store(false, Ordering::SeqCst);
                    offer();
                    assert_eq!(loops.jobs(), 2);
                    wait_for(|| ahead.counts().0 == 6, "the later values");
                    // It waits at index 6, not offered yet.
                    assert_eq!(loops.idle.idle(), 0);
                    claimable.store(true, Ordering::SeqCst);
                    wait_for(|| loops.idle.idle() == 1, "the waiting helper's leave");
                    assert_eq!(loops.live(), 0, "a scratch left by the waiting helper");
                    for index in 0..6 {
                        assert_eq!(
                            ahead.take_or(index, &mut 0, &compute, || false),
                            Some(index + 100)
                        );
                    }
                },
            )
        });
        loops.wait_for_no_helper(2);
        assert_eq!(ahead.counts(), (6, 6));
        // One per stay.
        assert_eq!(loops.made.load(Ordering::SeqCst), 2);
        assert_eq!(loops.live_max.load(Ordering::SeqCst), 1);
    });
}

// No NCBI counterpart (scheduling only): the end of a loop waits for the index a helper is at (its
// frame is the loop's) and ends a helper's wait at an empty window, on a pool of two threads; the
// helper's job then ends beside another open loop of the board (its thread is idle; that loop's own
// offer spawns the job that helps it). A guard that waited for a helper which only the loop's end
// lets go would hang here; a helper that went on from loop to loop would keep its thread from the
// work it has in the pool.
#[test]
fn run_loop_end_waits_for_a_running_index_and_frees_a_waiting_helper() {
    within_a_minute(|| {
        // A running index.
        let loops = Loops::new(2);
        let ahead: Ahead<usize> = Ahead::new(8);
        let (started, ended) = (AtomicBool::new(false), AtomicBool::new(false));
        let compute = |index: usize, _: &mut u64| {
            started.store(true, Ordering::SeqCst);
            std::thread::sleep(std::time::Duration::from_millis(20));
            ended.store(true, Ordering::SeqCst);
            index
        };
        let pool = test_pool(2);
        pool.install(|| {
            loops.run(&ahead, &|| false, &compute, |offer| {
                ahead.announce(0, 1, |_| true);
                offer();
                wait_for(|| started.load(Ordering::SeqCst), "the helper on index 0");
            });
            assert!(
                ended.load(Ordering::SeqCst),
                "the loop ended under a helper"
            );
        });
        loops.wait_for_no_helper(2);

        // A waiting helper, and another loop (`outer`) open beside.
        let loops = Loops::new(2);
        let compute = |index: usize, _: &mut u64| index;
        let (outer, inner): (Ahead<usize>, Ahead<usize>) = (Ahead::new(8), Ahead::new(8));
        pool.install(|| {
            loops.run(&outer, &|| false, &compute, |offer_outer| {
                loops.run(&inner, &|| false, &compute, |offer| {
                    inner.x_announce_while(0, 6, |j| (j < 2).then_some(true));
                    offer();
                    wait_for(|| inner.counts().0 == 2, "the inner loop's helper");
                    outer.announce(0, 4, |_| true);
                });
                wait_for(|| loops.idle.idle() == 1, "the inner loop's helper gone");
                assert_eq!((outer.counts().0, loops.jobs()), (0, 1));
                offer_outer();
                wait_for(|| outer.counts().0 == 4, "a helper on the outer loop");
            })
        });
        loops.wait_for_no_helper(2);
        assert_eq!(loops.jobs(), 2);
        // One per stay, never two at once.
        assert_eq!(loops.made.load(Ordering::SeqCst), 2);
        assert_eq!(loops.live_max.load(Ordering::SeqCst), 1);
        assert_eq!(loops.live(), 0);
    });
}

// No NCBI counterpart (scheduling only): the owner never waits for a helper to start. The pool's
// other thread is held by another job until the loop is over, so no helper runs: the owner
// evaluates every index itself, and the loop ends (the helper job runs on that thread after the
// loop and evaluates nothing: the loop is closed). A helper job that starts on a thread counted
// already (here the owner's own, which runs the pool's pending job once) gives its token back and
// does not stay: it would wait on the owner's thread for the owner's loop to end.
#[test]
fn run_loop_owner_never_waits_for_a_helper() {
    within_a_minute(|| {
        let loops = Loops::new(2);
        let ahead: Ahead<usize> = Ahead::new(8);
        let compute = |index: usize, _: &mut u64| index * 2;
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
            loops.run(&ahead, &|| false, &compute, |offer| {
                let mut total = 0;
                for index in 0..100 {
                    if ahead.announce(index, 100, |_| true) {
                        offer();
                    }
                    if index == 0 {
                        assert_eq!((loops.jobs(), loops.idle.idle()), (1, 0));
                        assert!(matches!(rayon::yield_now(), Some(rayon::Yield::Executed)));
                        assert_eq!(loops.idle.idle(), 1, "the token is back");
                    }
                    total += ahead
                        .take_or(index, &mut 0, &compute, || false)
                        .unwrap_or_else(|| compute(index, &mut 0));
                }
                total
            })
        });
        release.store(true, Ordering::SeqCst);
        loops.wait_for_no_helper(2);
        assert_eq!(total, 9900);
        assert_eq!(ahead.counts(), (0, 0));
        assert_eq!(loops.jobs(), 2);
        assert_eq!(loops.made.load(Ordering::SeqCst), 0);
    });
}

// No NCBI counterpart (scheduling only): a helper whose evaluation panics puts its index back on
// offer (`Reopen`) and closes its loop on the board (no job more); the owner evaluates that index
// and the rest itself, the loop ends with the serial result, the helper's panic comes out of
// `x_run_loop` after it, and the thread and its token are back in the count.
#[test]
fn run_loop_helper_panic_is_evaluated_by_the_owner() {
    within_a_minute(|| {
        let loops = Loops::new(2);
        let ahead: Ahead<usize> = Ahead::new(8);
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
                loops.run(&ahead, &|| false, &compute, |offer| {
                    let mut sum = 0;
                    for index in 0..40 {
                        if ahead.announce(index, 40, |_| true) {
                            offer();
                        }
                        if index == 0 {
                            wait_for(|| panicked.load(Ordering::SeqCst), "the helper's panic");
                        }
                        sum += ahead
                            .take_or(index, &mut 0, &compute, || false)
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
        loops.wait_for_no_helper(2);
        assert_eq!(loops.jobs(), 1);
        assert_eq!(loops.made.load(Ordering::SeqCst), 1);
        assert_eq!(loops.live(), 0, "a scratch left by the panic");
    });
}

// No NCBI counterpart (scheduling only): the scratches alive are those of the threads that help
// now: two loops at once on a pool of 4 hold at most 3 (an owner is on the fourth; `threads - 1`
// helpers per loop would hold more), none is left after them (scratches kept for the next loop
// would be), and each owner's result is the serial one.
#[test]
fn run_loop_two_loops_hold_one_scratch_per_helping_thread() {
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
        let loops = Loops::new(4);
        let compute = |index: usize, scratch: &mut u64| {
            *scratch += 1;
            value(index)
        };
        let run = |window: usize| {
            let ahead: Ahead<u64> = Ahead::new(window);
            let sum = loops.run(&ahead, &|| false, &compute, |offer| {
                let mut sum = 0u64;
                let mut own = 0u64;
                for index in 0..n {
                    if ahead.announce(index, n, |_| true) {
                        offer();
                    }
                    let value = ahead
                        .take_or(index, &mut own, &compute, || false)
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
        loops.wait_for_no_helper(4);
        let most = loops.live_max.load(Ordering::SeqCst);
        assert!(most <= 3, "{most} scratches at once for 4 threads");
        assert_eq!(loops.live(), 0);
    });
}
