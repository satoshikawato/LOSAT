//! Unit tests for `XRedoBoard`: most-remaining scheduling, `starting_batches` suppression/wakeup,
//! owner cross-batch help in `Ahead::take_or`, and helper panic propagation.

use super::XRedoBoard;
use crate::utils::xahead::Ahead;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::{Arc, Barrier};

fn test_pool(threads: usize) -> rayon::ThreadPool {
    rayon::ThreadPoolBuilder::new()
        .num_threads(threads)
        .build()
        .unwrap()
}

fn new_board() -> Arc<XRedoBoard> {
    Arc::new(XRedoBoard::new())
}

fn new_ahead(cap: usize) -> Arc<Ahead<usize>> {
    Arc::new(Ahead::x_new_napping(cap))
}

fn wait_until(cond: impl Fn() -> bool, what: &str) {
    let deadline = std::time::Instant::now() + std::time::Duration::from_secs(10);
    while !cond() {
        assert!(
            std::time::Instant::now() < deadline,
            "timed out waiting for {what}"
        );
        std::thread::yield_now();
    }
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

    let g_small = board.register(Arc::clone(&small) as _, &step_small);
    let g_large = board.register(Arc::clone(&large) as _, &step_large);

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
    let g_start = board.register(Arc::clone(&ahead) as _, &step);

    pool.install(|| {
        let starting = board.begin_starting_batch();
        board.spawn_helper();
        // Helpers must not be queued or claim while a batch is marked as starting.
        assert_eq!(board.helpers.queued.load(Ordering::SeqCst), 0);
        assert_eq!(ahead.counts().0, 0);
        // Dropping the starting guard wakes helpers, which must drain all 16 items themselves.
        drop(starting);
        wait_until(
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

    let b_helped = Arc::new(AtomicUsize::new(0));
    let gate = Arc::new(Barrier::new(2));

    let step_b = || {
        let Some(i) = b.claim() else {
            return false;
        };
        b.evaluate(i, &mut (), &|idx, _| {
            b_helped.fetch_add(1, Ordering::Relaxed);
            idx + 10
        });
        true
    };
    let g_b = board.register(Arc::clone(&b) as _, &step_b);

    let step_a = || {
        let Some(i) = a.claim() else {
            return false;
        };
        a.evaluate(i, &mut (), &|idx, _| {
            gate.wait();
            // Wait until owner A has helped at least one item of B while waiting for A[0].
            while b_helped.load(Ordering::Relaxed) == 0 {
                std::thread::yield_now();
            }
            idx + 100
        });
        true
    };
    let g_a = board.register(Arc::clone(&a) as _, &step_a);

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
    assert!(b_helped.load(Ordering::Relaxed) >= 1);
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
    let guard = board.register(Arc::clone(&ahead) as _, &step);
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
    let g_par = board.register(Arc::clone(&ahead) as _, &step);
    pool.install(|| {
        board.spawn_helper();
        wait_until(|| done.load(Ordering::Relaxed) == 3, "3 parallel helpers");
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
    let g_yield = board.register(Arc::clone(&ahead) as _, &step);
    pool.install(|| {
        board.spawn_helper();
        first_started.wait();
        // Hold `starting_batches` before item 0 finishes so the helper loop exits right after
        // item 0 without claiming items 1..8.
        let starting_guard = board.begin_starting_batch();
        release_first.wait();
        wait_until(
            || {
                board.helpers.running.load(Ordering::SeqCst) == 0
                    && board.helpers.queued.load(Ordering::SeqCst) == 0
            },
            "helper to yield on starting_batches",
        );
        assert_eq!(ahead.counts().0, 1);
        drop(starting_guard);
        wait_until(
            || ahead.counts().0 == 8,
            "resumed helper loop to drain remaining items",
        );
    });
    assert!(g_yield.finish().is_none());
    assert_eq!(ahead.counts().0, 8);
}

#[test]
fn per_thread_slots_keep_workers_pinned_without_migration() {
    use crate::algorithm::blastx::input::FastaRecord;
    use crate::algorithm::blastx::kappa::KappaState;
    use crate::algorithm::blastx::parameters::score_block;
    use crate::algorithm::blastx::query_setup::prepare_queries;
    use crate::algorithm::blastx::stage_c_tests::options;

    let mut opts = options();
    opts.gapped = true;
    opts.composition = 2;
    let rec = FastaRecord {
        internal_id: "q0".to_string(),
        title: b"q0".to_vec(),
        sequence: b"ATGGCTAGCATGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAG".to_vec(),
        lowercase_masks: Vec::new(),
        source: None,
        around: None,
        skipped: None,
    };
    let batch = prepare_queries(&[rec], &opts).unwrap();
    let full = score_block(&batch);
    let make_state = || KappaState::new(&batch, &full, &opts).unwrap();

    let pool = test_pool(2);
    let board = new_board();
    let template = make_state().x_template();
    let borrow_ptr = |on_hold: Option<&Barrier>| -> usize {
        let mut worker = board.take_worker(&template);
        if let Some(barrier) = on_hold {
            barrier.wait();
        }
        worker.as_mut() as *mut KappaState as usize
    };

    pool.install(|| {
        let tid0 = rayon::current_thread_index().unwrap();
        board.seed_thread_worker(make_state());
        let ptr0_first = borrow_ptr(None);
        // Seeding a second state on the same thread must keep the existing slot worker.
        board.seed_thread_worker(make_state());
        let ptr0_second = borrow_ptr(None);
        assert_eq!(ptr0_first, ptr0_second);

        // Concurrent checkouts on both pool threads must pin each thread to its own worker pointer.
        let gate = Barrier::new(2);
        let run_pinned = || {
            let p1 = borrow_ptr(Some(&gate));
            let p2 = borrow_ptr(None);
            (rayon::current_thread_index().unwrap(), p1, p2)
        };
        let (a_ptrs, b_ptrs) = rayon::join(run_pinned, run_pinned);
        assert_ne!(a_ptrs.0, b_ptrs.0);
        assert_eq!(a_ptrs.1, a_ptrs.2);
        assert_eq!(b_ptrs.1, b_ptrs.2);
        assert_ne!(a_ptrs.1, b_ptrs.1);
        if a_ptrs.0 == tid0 {
            assert_eq!(a_ptrs.1, ptr0_first);
        } else {
            assert_eq!(b_ptrs.1, ptr0_first);
        }
        assert!(board.fallback_workers.lock().unwrap().is_empty());
    });
}

#[test]
fn released_batch_lets_pooled_workers_drop_its_query_infos() {
    use crate::algorithm::blastx::input::FastaRecord;
    use crate::algorithm::blastx::kappa::KappaState;
    use crate::algorithm::blastx::parameters::score_block;
    use crate::algorithm::blastx::query_setup::prepare_queries;
    use crate::algorithm::blastx::stage_c_tests::options;

    let mut opts = options();
    opts.gapped = true;
    opts.composition = 2;
    let rec = FastaRecord {
        internal_id: "q0".to_string(),
        title: b"q0".to_vec(),
        sequence: b"ATGGCTAGCATGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAGCTAG".to_vec(),
        lowercase_masks: Vec::new(),
        source: None,
        around: None,
        skipped: None,
    };
    let batch = prepare_queries(&[rec], &opts).unwrap();
    let full = score_block(&batch);
    let make_state = || KappaState::new(&batch, &full, &opts).unwrap();

    let pool = test_pool(2);
    let board = new_board();
    // Two batches of one run: `ended` ends, `running` goes on.
    let ended = make_state().x_template();
    let running = make_state().x_template();
    assert_eq!(ended.x_infos_holders(), 1);
    pool.install(|| {
        board.seed_thread_worker(make_state());
        drop(board.take_worker(&ended));
        assert_eq!(
            ended.x_infos_holders(),
            2,
            "the pooled worker keeps the batch bound"
        );
        // A worker off the thread slots (the fallback list) is released too.
        board
            .fallback_workers
            .lock()
            .unwrap()
            .push(super::super::XKappaWorker(Box::new(ended.build())));
        assert_eq!(ended.x_infos_holders(), 3);
        board
            .fallback_workers
            .lock()
            .unwrap()
            .push(super::super::XKappaWorker(Box::new(running.build())));
        assert_eq!(running.x_infos_holders(), 2);

        board.x_release_batch(&ended);
        assert_eq!(
            ended.x_infos_holders(),
            1,
            "only the batch's own template is left"
        );
        assert_eq!(
            running.x_infos_holders(),
            2,
            "another batch's worker keeps its binding"
        );

        // The released worker is rebound before its next match.
        let mut worker = board.take_worker(&running);
        let _ = worker.as_mut();
        assert_eq!(running.x_infos_holders(), 3);
    });
}
