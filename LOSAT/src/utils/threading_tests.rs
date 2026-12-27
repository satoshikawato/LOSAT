use super::*;

// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:3152-3187
#[test]
fn invalid_request_never_enters_search() {
    assert!(with_search_pool(0, "test", |_| -> Result<()> {
        panic!("invalid request entered search")
    })
    .is_err());
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/prelim_stage.cpp:145-188
#[cfg(all(feature = "parallel", not(target_arch = "wasm32")))]
#[test]
fn repeated_pools_include_caller_and_preserve_errors() {
    let caller = std::thread::current().id();
    for n in [1, 2, 4, 2, 1] {
        let error = with_search_pool(n, "test", |search| -> Result<()> {
            assert_eq!(search.threads(), n);
            assert_eq!(std::thread::current().id(), caller);
            if let Some(pool) = search.pool {
                let workers = pool.broadcast(|_| std::thread::current().id());
                assert_eq!(workers.len(), n);
                assert_eq!(workers.iter().filter(|id| **id == caller).count(), 1);
            }
            anyhow::bail!("original search error")
        })
        .unwrap_err();
        assert_eq!(format!("{error:#}"), "original search error");
        assert_eq!(rayon::current_thread_index(), None);
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/prelim_stage.cpp:172-180
#[test]
#[cfg(all(feature = "parallel", not(target_arch = "wasm32")))]
fn caller_registration_is_cleared_after_panic() {
    let failed = std::panic::catch_unwind(|| {
        let _ = with_search_pool(2, "test", |_| -> Result<()> { panic!("search panic") });
    });
    assert!(failed.is_err());
    assert_eq!(rayon::current_thread_index(), None);
    with_search_pool(4, "test", |_| Ok(())).unwrap();
    assert_eq!(rayon::current_thread_index(), None);
}

// The log of the probe opens once, before a thread of the pool starts, and stays open: a thread
// that starts while a search holds as many files as the process may open cannot open it.
#[test]
#[cfg(all(
    feature = "blastx-worker-probe",
    feature = "parallel",
    target_os = "linux"
))]
fn the_log_of_the_probe_stays_open() {
    // Without the variable the probe has no log.
    let Some(log) = std::env::var_os("LOSAT_BLASTX_WORKER_LOG") else {
        return;
    };
    with_search_pool(2, "test", |_| {
        let log = std::fs::canonicalize(&log)?;
        let open = std::fs::read_dir("/proc/self/fd")?
            .filter_map(|entry| std::fs::read_link(entry.ok()?.path()).ok())
            .filter(|path| *path == log)
            .count();
        assert_eq!(open, 1, "{}", log.display());
        Ok(())
    })
    .unwrap();
}

// The searches of a run share its pool: the same worker threads, no pool of their own; a
// search of another size cannot start inside it, and after the run a search builds its pool.
#[test]
#[cfg(all(feature = "parallel", not(target_arch = "wasm32")))]
fn searches_of_a_run_share_its_pool() {
    let workers = |search: &SearchPool<'_>| {
        let mut ids = search
            .pool
            .expect("a pool")
            .broadcast(|_| format!("{:?}", std::thread::current().id()));
        ids.sort();
        ids
    };
    let (first, second) = with_run_pool(3, "test", || {
        let first = with_search_pool(3, "test", |search| Ok(workers(search))).unwrap();
        let second = with_search_pool(3, "test", |search| Ok(workers(search))).unwrap();
        assert!(with_search_pool(2, "test", |_| Ok(())).is_err());
        assert!(!with_search_pool(1, "test", |search| Ok(search.enabled())).unwrap());
        (first, second)
    });
    assert_eq!(first.len(), 3);
    assert_eq!(first, second);
    // A search after the run builds its pool: new threads besides the caller.
    let caller = format!("{:?}", std::thread::current().id());
    let after = with_search_pool(3, "test", |search| Ok(workers(search))).unwrap();
    assert!(after
        .iter()
        .filter(|id| **id != caller)
        .all(|id| !first.contains(id)));
    // A run of one thread has no pool, and its searches none either.
    assert!(
        !with_run_pool(1, "test", || with_search_pool(1, "test", |search| Ok(
            search.enabled()
        )))
        .unwrap()
    );
    // A run whose pool cannot be built runs without it: its search fails as on its own.
    let too_many = rayon::max_num_threads() + 1;
    let mut ran = false;
    let error = with_run_pool(too_many, "test", || {
        ran = true;
        with_search_pool(too_many, "test", |_| Ok(()))
    })
    .unwrap_err();
    assert!(ran);
    assert_eq!(
        format!("{error:#}"),
        format!(
            "{:#}",
            with_search_pool(too_many, "test", |_| Ok(())).unwrap_err()
        )
    );
}

// No NCBI counterpart (scheduling only): the wait of `blastx::native::x_flow`'s writing thread
// (`x_flow_wait`; line RG item X-K1, PR #1893 review 2). A wakeup after `seen` ends it before it
// asks for a result; a ready result ends it; a sleeper is woken by `x_flow_wake` (the sleeps here
// last up to `LONG`, not `FALLBACK_TIMEOUT`, so a lost wakeup fails the test); without a wakeup it
// ends after `FALLBACK_TIMEOUT`. Other tests of the process may wake it too, which only ends a wait
// sooner.
#[test]
#[cfg(all(feature = "parallel", not(target_arch = "wasm32")))]
fn flow_wait_ends_at_a_wakeup_or_a_ready_result() {
    use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};
    use std::time::{Duration, Instant};
    const LONG: Duration = Duration::from_secs(60);
    const SOON: Duration = Duration::from_secs(30);

    let seen = x_flow_seq();
    x_flow_wake();
    assert_ne!(x_flow_seq(), seen, "a wakeup advances the generation");
    let t0 = Instant::now();
    x_flow_signal::wait_up_to(
        seen,
        || -> bool { panic!("a wakeup after `seen` ends the wait first") },
        LONG,
    );
    assert!(t0.elapsed() < SOON, "a wakeup before the wait");

    let t0 = Instant::now();
    x_flow_signal::wait_up_to(x_flow_seq(), || true, LONG);
    assert!(t0.elapsed() < SOON, "a ready result");

    // `has_ready`'s second call is made under the signal's lock with the sleeper counted, right
    // before it sleeps; the wakeup takes that lock, so it comes while the sleeper sleeps.
    let sleeping = AtomicBool::new(false);
    let calls = AtomicUsize::new(0);
    let seen = x_flow_seq();
    let slept = std::thread::scope(|scope| {
        let sleeper = scope.spawn(|| {
            let t0 = Instant::now();
            x_flow_signal::wait_up_to(
                seen,
                || {
                    if calls.fetch_add(1, Ordering::SeqCst) == 1 {
                        sleeping.store(true, Ordering::SeqCst);
                    }
                    false
                },
                LONG,
            );
            t0.elapsed()
        });
        while !sleeping.load(Ordering::SeqCst) && !sleeper.is_finished() {
            std::thread::yield_now();
        }
        x_flow_wake();
        sleeper.join().expect("the sleeper")
    });
    assert!(slept < SOON, "the sleeper slept {slept:?} after the wakeup");

    let t0 = Instant::now();
    x_flow_wait(x_flow_seq(), || false);
    assert!(t0.elapsed() < SOON, "no wakeup: the fallback timeout");
}

/// The pool (its address) that a search of `requested` threads gets on this thread, and this
/// thread.
#[cfg(all(feature = "parallel", not(target_arch = "wasm32")))]
fn search_pool_here(requested: usize) -> (usize, std::thread::ThreadId) {
    let pool = with_search_pool(requested, "test", |search| {
        Ok(search
            .pool
            .map_or(0, |pool| std::ptr::from_ref(pool) as usize))
    })
    .unwrap();
    (pool, std::thread::current().id())
}

// No NCBI counterpart (scheduling only; `HeldPool`): NCBI makes its search threads for each query
// batch (c++/src/algo/blast/api/prelim_stage.cpp:142-188).
/// The calls of a held pool of 2 threads run on its one pool thread, not the caller's, and their
/// searches find its one pool; dropping it joins the pool thread.
#[test]
#[cfg(all(feature = "parallel", not(target_arch = "wasm32")))]
fn the_calls_of_a_held_pool_search_on_its_one_pool_thread() {
    thread_local! {
        static KEEP: std::cell::RefCell<Option<std::sync::mpsc::Sender<()>>> =
            const { std::cell::RefCell::new(None) };
    }
    let mut held = HeldPool::new(2, "test");
    assert!(held.thread.is_none(), "no thread before the first call");
    let calls: Vec<_> = (0..3)
        .map(|_| held.handle(None).run(|| search_pool_here(2)).unwrap())
        .collect();
    assert_ne!(calls[0].0, 0, "the call searches on a pool");
    assert_ne!(
        calls[0].1,
        std::thread::current().id(),
        "on the pool thread"
    );
    assert!(calls.iter().all(|call| *call == calls[0]), "{calls:?}");
    // The pool thread keeps a sender until it ends.
    let (keep, kept) = std::sync::mpsc::channel();
    held.handle(None)
        .run(|| KEEP.with(|slot| *slot.borrow_mut() = Some(keep)))
        .unwrap();
    assert_eq!(kept.try_recv(), Err(std::sync::mpsc::TryRecvError::Empty));
    drop(held);
    assert_eq!(
        kept.try_recv(),
        Err(std::sync::mpsc::TryRecvError::Disconnected),
        "the pool thread ended and was joined"
    );
}

// No NCBI counterpart (scheduling only; `HeldPool`): NCBI runs a search of one thread without
// its thread launch (c++/src/algo/blast/api/prelim_stage.cpp:253-261).
/// A held pool of 1 thread starts no thread and builds no pool: its calls run on the caller.
#[test]
fn a_held_pool_of_one_thread_runs_its_calls_in_place() {
    let mut held = HeldPool::new(1, "test");
    let caller = std::thread::current().id();
    let ran = held
        .handle(None)
        .run(|| {
            with_search_pool(1, "test", |search| {
                assert!(!search.enabled());
                Ok(std::thread::current().id())
            })
            .unwrap()
        })
        .unwrap();
    assert_eq!(ran, caller);
    #[cfg(feature = "parallel")]
    assert!(held.thread.is_none());
}

// No NCBI counterpart (scheduling only; `HeldPool`, `MainDiag`): each run has its own diagnostic
// stream (cited at `ncbi_exception::COMMAND_LINE`).
/// Two calls of one held pool, each with the stream of a run of its own: what a worker of the pool posts
/// goes to its call's stream, not the other's.
#[test]
#[cfg(all(feature = "parallel", not(target_arch = "wasm32")))]
fn the_workers_of_a_held_pool_post_to_each_calls_stream() {
    use crate::ncbi_exception::{main_diag_failbit, set_main_diag_failbit, MainDiag};
    let mut held = HeldPool::new(2, "test");
    let first: std::sync::Arc<MainDiag> = Default::default();
    let second: std::sync::Arc<MainDiag> = Default::default();
    {
        held.handle(Some(first.clone()))
            .run(|| {
                search_pool_here(2);
                rayon::broadcast(|context| {
                    if context.index() != 0 {
                        set_main_diag_failbit();
                    }
                })
            })
            .unwrap();
    }
    assert!(
        first.failed(),
        "the worker posted to the first call's stream"
    );
    {
        let failed = held
            .handle(Some(second.clone()))
            .run(|| rayon::broadcast(|_| main_diag_failbit()))
            .unwrap();
        assert_eq!(
            failed,
            [false, false],
            "the second call's stream on every thread"
        );
    }
    assert!(!second.failed());
}

// No NCBI counterpart (scheduling only; `HeldPool`, `MainDiag`).
/// Calls of a held pool that do not search start no worker, and do not wait for one; the workers
/// start at the first call that searches, on its stream, not on that of the call that built the
/// pool. Red with a stream taken as the pool is built, or with a broadcast to waiting threads
/// (which does not return).
#[test]
#[cfg(all(feature = "parallel", not(target_arch = "wasm32")))]
fn the_workers_of_a_held_pool_start_on_the_stream_of_the_call_that_searches() {
    use crate::ncbi_exception::{main_diag_failbit, MainDiag};
    let mut held = HeldPool::new(2, "test");
    let first: std::sync::Arc<MainDiag> = Default::default();
    first.fail();
    for _ in 0..2 {
        let read = held
            .handle(Some(first.clone()))
            .run(|| {
                let run = run_pool().expect("the held pool");
                // SAFETY: on the pool thread, inside its `with_run_pool`.
                (main_diag_failbit(), unsafe { run.threads.all_run() })
            })
            .unwrap();
        assert_eq!(read, (true, false), "the call's stream, no worker");
    }
    let second: std::sync::Arc<MainDiag> = Default::default();
    let failed = held
        .handle(Some(second))
        .run(|| {
            search_pool_here(2);
            rayon::broadcast(|_| main_diag_failbit())
        })
        .unwrap();
    assert_eq!(failed, [false, false], "the searching call's stream");
}

// No NCBI counterpart (scheduling only; `HeldPool`): the panic of a call's work comes back to its
// caller, as `with_search_pool`'s does (`caller_registration_is_cleared_after_panic`).
/// A call that panics resumes its panic in its caller; the pool thread then serves the next call
/// on the same pool.
#[test]
#[cfg(all(feature = "parallel", not(target_arch = "wasm32")))]
fn a_panic_of_a_held_pools_call_resumes_in_the_caller_and_the_next_call_works() {
    let mut held = HeldPool::new(2, "test");
    let before = held.handle(None).run(|| search_pool_here(2)).unwrap();
    let failed = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
        held.handle(None)
            .run::<_, ()>(|| panic!("batch panic"))
            .unwrap()
    }))
    .unwrap_err();
    assert_eq!(failed.downcast_ref::<&str>(), Some(&"batch panic"));
    assert_eq!(
        held.handle(None).run(|| search_pool_here(2)).unwrap(),
        before
    );
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/prelim_stage.cpp:145-188
/// A call of a held pool from inside a Rayon worker fails as a search does there.
#[test]
#[cfg(all(feature = "parallel", not(target_arch = "wasm32")))]
fn a_held_pools_call_from_a_rayon_worker_fails_as_a_search() {
    let mut held = HeldPool::new(2, "test");
    let outer = rayon::ThreadPoolBuilder::new()
        .num_threads(2)
        .build()
        .unwrap();
    let (call, search) = outer.install(|| {
        (
            held.handle(None).run(|| ()).unwrap_err().to_string(),
            with_search_pool(2, "test", |_| Ok(()))
                .unwrap_err()
                .to_string(),
        )
    });
    assert_eq!(call, search);
    assert!(call.contains("already registered Rayon worker"), "{call}");
}

// No NCBI counterpart (scheduling only; `HeldPool`, `MainDiag`).
/// A pool thread whose pool could not be built (here a count that no pool takes, so no other thread
/// starts) serves its calls without one, each on its own stream.
#[test]
#[cfg(all(feature = "parallel", not(target_arch = "wasm32")))]
fn a_pool_thread_without_its_pool_reads_each_calls_stream() {
    use crate::ncbi_exception::{main_diag_failbit, MainDiag};
    let too_many = rayon::max_num_threads() + 1;
    let mut held = HeldPool::new(too_many, "test");
    held.thread = PoolThread::start(too_many, "test");
    assert!(held.thread.is_some());
    let failed: std::sync::Arc<MainDiag> = Default::default();
    failed.fail();
    let sound: std::sync::Arc<MainDiag> = Default::default();
    let read = [&failed, &sound, &failed].map(|diag| {
        held.handle(Some(diag.clone()))
            .run(|| (main_diag_failbit(), run_pool().is_some()))
            .unwrap()
    });
    assert_eq!(read, [(true, false), (false, false), (true, false)]);
}

// No NCBI counterpart (scheduling only; `HeldPool`).
/// `end` joins the pool thread, and the pool that the next call starts is another.
#[test]
#[cfg(all(feature = "parallel", not(target_arch = "wasm32")))]
fn an_ended_pool_has_no_thread() {
    let mut held = HeldPool::new(2, "test");
    let before = held.handle(None).run(|| search_pool_here(2)).unwrap();
    held.end();
    assert!(held.thread.is_none());
    let after = held.handle(None).run(|| search_pool_here(2)).unwrap();
    assert_ne!(before.1, after.1, "another pool thread");
}

// No NCBI counterpart (scheduling only; `HeldPool`).
/// In a process forked from the pool's (here the pool of another process id) a call fails without
/// waiting, and the end of the pool waits for no thread. `python/tests/test_batches.py` forks one.
#[test]
#[cfg(all(feature = "parallel", not(target_arch = "wasm32")))]
fn a_forked_process_neither_waits_for_the_pool_nor_joins_it() {
    let mut held = HeldPool::new(2, "test");
    held.handle(None).run(|| ()).unwrap();
    let thread = held.thread.as_mut().expect("the pool thread");
    thread.process = thread.process.wrapping_add(1);
    let error = held.handle(None).run(|| ()).unwrap_err().to_string();
    assert!(error.contains("this process was forked"), "{error}");
    // The pool thread waits for its next call: a join would not return.
    drop(held);
}
