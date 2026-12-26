//! Search-scoped execution; NCBI owns search semantics, Rayon only schedules.
use anyhow::{ensure, Context, Result};

// NCBI reference (598d8ae6): c++/src/algo/blast/api/prelim_stage.cpp:145-188
// This borrow cannot outlive the one search, or the run (`with_run_pool`), that owns the pool.
pub struct SearchPool<'a> {
    requested: &'a usize,
    #[cfg(feature = "parallel")]
    pool: Option<&'a rayon::ThreadPool>,
    // TBLASTN subject plans (was LOSAT_X_TBNSSIDE): state the owner of the search attaches for
    // the stages below it, which all receive the pool.
    // No NCBI counterpart: read-only shared state (for example a subject translation) that the
    // owner of the search attaches for the stages below. It only lets stages share a value instead
    // of computing it again; it does not change any value NCBI computes.
    x_ext: Option<&'a (dyn std::any::Any + Send + Sync)>,
}

impl SearchPool<'static> {
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/prelim_stage.cpp:253-261
    // NCBI runs a search without the thread launch when it is not multithreaded. This pool is what a
    // search that is itself one task of a parallel loop gets: it runs on one thread, in the NCBI
    // order. Scheduling only.
    /// The pool a one-thread search gets, for a search that is itself one task of a parallel loop.
    pub fn x_serial() -> Self {
        SearchPool {
            requested: &1,
            #[cfg(feature = "parallel")]
            pool: None,
            x_ext: None,
        }
    }
}

impl<'a> SearchPool<'a> {
    // No NCBI counterpart: it returns the same pool (same thread count, same rayon pool) with a
    // reference to shared state attached. It does not change any value NCBI computes.
    /// TBLASTN subject plans (was LOSAT_X_TBNSSIDE): this pool with `ext` attached.
    pub fn x_with_ext<'b>(&'b self, ext: &'b (dyn std::any::Any + Send + Sync)) -> SearchPool<'b>
    where
        'a: 'b,
    {
        SearchPool {
            requested: self.requested,
            #[cfg(feature = "parallel")]
            pool: self.pool,
            x_ext: Some(ext),
        }
    }

    // No NCBI counterpart: reads back the shared state attached above; it does not change any value
    // NCBI computes.
    /// TBLASTN subject plans (was LOSAT_X_TBNSSIDE): the attached state, if it is a `T`.
    pub fn x_ext<T: std::any::Any>(&self) -> Option<&'a T> {
        self.x_ext.and_then(|ext| ext.downcast_ref::<T>())
    }
}

impl SearchPool<'_> {
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/prelim_stage.cpp:145,147
    pub fn threads(&self) -> usize {
        *self.requested
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/api/prelim_stage.cpp:177-188
    pub fn enabled(&self) -> bool {
        #[cfg(feature = "parallel")]
        return self.pool.is_some();
        #[cfg(not(feature = "parallel"))]
        false
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/api/prelim_stage.cpp:177-188
    // Nested DP/linking/redo work uses this same pool, never the global pool.
    pub fn install<F, R>(&self, work: F) -> R
    where
        F: FnOnce() -> R + Send,
        R: Send,
    {
        #[cfg(feature = "parallel")]
        if let Some(pool) = self.pool {
            return pool.install(work);
        }
        work()
    }

    // No NCBI counterpart: scheduling only. NCBI runs its batches one after the other; the two
    // works given here share no state that either changes, so their results are those of
    // `side()` then `main()` on one thread, which is how a pool without threads runs them.
    /// EXPERIMENT (LOSAT_X_BPQBLOCK): `side` on another thread of this pool while `main` runs on
    /// this thread (`rayon::ThreadPool::in_place_scope`); both results once both have returned.
    /// Every call runs `side` on the same thread of the pool (the one after this thread, or the
    /// first where this thread is not one of the pool's): the memory a side work leaves free for
    /// the next is then in that one thread's allocator arena, not in whichever thread took it.
    pub fn x_beside<RS, RM>(
        &self,
        side: impl FnOnce() -> RS + Send,
        main: impl FnOnce() -> RM,
    ) -> (RS, RM)
    where
        RS: Send,
    {
        #[cfg(all(
            feature = "parallel",
            any(not(target_arch = "wasm32"), feature = "wasm-threads")
        ))]
        if let Some(pool) = self.pool {
            let side_thread = pool
                .current_thread_index()
                .map_or(0, |index| (index + 1) % pool.current_num_threads());
            let side = std::sync::Mutex::new(Some(side));
            let side_out = std::sync::Mutex::new(None);
            let main_out = pool.in_place_scope(|scope| {
                // Each thread of the pool runs this once; only `side_thread` runs `side`.
                scope.spawn_broadcast(|_, thread| {
                    if thread.index() != side_thread {
                        return;
                    }
                    let side = side
                        .lock()
                        .unwrap_or_else(std::sync::PoisonError::into_inner)
                        .take();
                    if let Some(side) = side {
                        let out = side();
                        *side_out
                            .lock()
                            .unwrap_or_else(std::sync::PoisonError::into_inner) = Some(out);
                    }
                });
                main()
            });
            let side_out = side_out
                .into_inner()
                .unwrap_or_else(std::sync::PoisonError::into_inner);
            return (side_out.expect("the scope ran the side work"), main_out);
        }
        let side_out = side();
        (side_out, main())
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:3152-3187,3205-3236
// NCBI warns when restricting threads. LOSAT's explicit-N contract instead
// rejects unsupported requests, without silently reducing the requested pool.
pub fn validate_threads(requested: usize) -> Result<()> {
    ensure!(requested > 0, "num_threads must be greater than zero");
    if let Some(raw) = std::env::var_os("LOSAT_WASI_THREAD_CAP") {
        let cap = raw
            .to_str()
            .context("LOSAT_WASI_THREAD_CAP must be a positive integer")?
            .parse::<usize>()
            .context("LOSAT_WASI_THREAD_CAP must be a positive integer")?;
        ensure!(cap > 0, "LOSAT_WASI_THREAD_CAP must be a positive integer");
        ensure!(
            requested <= cap,
            "requested {requested} threads exceeds LOSAT_WASI_THREAD_CAP={cap}"
        );
    }
    if requested == 1 {
        return Ok(());
    }
    ensure!(
        cfg!(all(
            feature = "parallel",
            any(
                not(target_arch = "wasm32"),
                all(losat_wasi_threads, feature = "wasm-threads")
            )
        )),
        "unsupported num_threads={requested}: this build does not support parallel search"
    );
    #[cfg(feature = "parallel")]
    ensure!(
        requested <= rayon::max_num_threads(),
        "requested {requested} threads exceeds Rayon maximum {}, which is not supported by LOSAT",
        rayon::max_num_threads()
    );
    Ok(())
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/prelim_stage.cpp:145-188
// The caller occupies slot zero, so N includes the caller and N-1 children.
// rayon-core 1.13.0: src/registry.rs:910-938,687-693
// `main_loop` runs start_handler inside the worker loop; WorkerThread::drop clears its TLS
// registration on return.
// Unlike use_current_thread(), running that loop does not leak caller state.
pub fn with_search_pool<F, R>(requested: usize, program: &str, work: F) -> Result<R>
where
    F: FnOnce(&SearchPool<'_>) -> Result<R> + Send,
    R: Send,
{
    validate_threads(requested)?;
    #[cfg(feature = "parallel")]
    if requested > 1 {
        // The run's pool was reported once, when the run built it.
        if let Some(pool) = run_pool(requested) {
            return work(&SearchPool {
                requested: &requested,
                pool: Some(pool),
                x_ext: None,
            });
        }
        ensure!(
            rayon::current_thread_index().is_none(),
            "cannot start a search from an already registered Rayon worker"
        );
        let pool_slot = std::cell::RefCell::new(None::<rayon::ThreadPool>);
        let result_slot = std::cell::RefCell::new(None);
        let mut work = Some(work);
        let mut body = || {
            let pool = pool_slot
                .borrow_mut()
                .take()
                .expect("constructed search pool");
            // Catch before Rayon's start_handler catch boundary, which otherwise
            // aborts. Drop the pool even after an error/panic to release workers.
            let result = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
                ensure!(
                    pool.current_num_threads() == requested,
                    "search pool size mismatch"
                );
                report_pool(program, requested, pool.current_num_threads());
                let search = SearchPool {
                    requested: &requested,
                    pool: Some(&pool),
                    x_ext: None,
                };
                search.install(|| work.take().expect("one search per pool")(&search))
            }));
            *result_slot.borrow_mut() = Some(result);
            drop(pool);
        };
        // SAFETY: only captured slot zero invokes this callback, synchronously
        // on this caller below. body lives until its loop and all scoped children
        // have returned; failed construction never starts slot zero.
        let callback = unsafe { CallerCallback::new(&mut body) };
        // The workers run for the caller's run: they post to its diagnostic stream
        // (`ncbi_exception::MainDiag`; a library call's own, or the command line's).
        let diag = crate::ncbi_exception::MainDiag::current();
        std::thread::scope(|scope| -> Result<()> {
            let mut caller = None;
            let pool = rayon::ThreadPoolBuilder::new()
                .num_threads(requested)
                .start_handler(move |index| {
                    #[cfg(feature = "blastx-worker-probe")]
                    probe_lifecycle("started", index);
                    if index == 0 {
                        // SAFETY: slot zero is run only by the owning caller.
                        unsafe { callback.call() };
                    } else {
                        crate::ncbi_exception::MainDiag::adopt(diag.clone());
                    }
                })
                .exit_handler(|_index| {
                    #[cfg(feature = "blastx-worker-probe")]
                    probe_lifecycle("exited", _index);
                })
                .spawn_handler(|thread| {
                    #[cfg(feature = "blastx-worker-probe")]
                    probe_lifecycle("spawn_attempt", thread.index());
                    if thread.index() == 0 {
                        caller = Some(thread);
                    } else {
                        std::thread::Builder::new().spawn_scoped(scope, || thread.run())?;
                    }
                    Ok(())
                })
                .build()
                .with_context(|| {
                    format!("failed to build {program} pool with {requested} threads; a thread count that the system cannot start is not supported by LOSAT")
                })?;
            *pool_slot.borrow_mut() = Some(pool);
            caller.expect("caller owns pool slot zero").run();
            Ok(())
        })?;
        #[cfg(feature = "blastx-worker-probe")]
        for index in 0..requested {
            probe_lifecycle("joined", index);
        }
        // The caller loop cleared its TLS and scope joined all children before
        // returning or resuming the original user panic.
        return match result_slot.into_inner().expect("caller completed search") {
            Ok(result) => result,
            Err(panic) => std::panic::resume_unwind(panic),
        };
    }
    report_pool(program, requested, 0);
    work(&SearchPool {
        requested: &requested,
        #[cfg(feature = "parallel")]
        pool: None,
        x_ext: None,
    })
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/prelim_stage.cpp:145-149,242-262
// NCBI launches its search threads for each query chunk (lines 253-257) and joins them before
// the next chunk. Here one pool is built for the whole loop of query batches instead of one per
// batch. Each batch is still searched by the same function with the same inputs, and the results
// are used in the input order, so only the placement of work on threads changes.
/// `with_search_pool` for work that is not `Send` (it borrows the caller's output stream, for
/// instance), so that one pool can span a whole loop of query batches instead of being rebuilt,
/// threads and all, for every batch.
pub fn x_with_search_pool_local<F, R>(requested: usize, program: &str, work: F) -> Result<R>
where
    F: FnOnce(&SearchPool<'_>) -> Result<R>,
{
    struct Local<T>(T);
    // SAFETY: `with_search_pool` calls `work` exactly once, synchronously, on
    // the thread that called it: without a pool directly, with a pool as slot
    // zero, which is the caller's own thread running the Rayon worker loop
    // (`caller.run()` above), from where `ThreadPool::install` runs its
    // closure in place, or inside a run (`with_run_pool`) on the run's pool
    // from this same thread. The result is written to and read from a slot on that
    // same thread's stack. Neither value is ever touched by another thread.
    unsafe impl<T> Send for Local<T> {}
    let work = Local(work);
    let result = with_search_pool(requested, program, move |pool| {
        // Use the wrapper as a whole so that the closure captures it, not its field.
        let work: Local<F> = work;
        Ok(Local((work.0)(pool)))
    })?;
    result.0
}

// No NCBI counterpart: the pool of a run that searches more than once. The Web adapter's run
// searches once for each hit list size of its formats (docs/web/abi_v2.md §7), and BLASTP's
// block search can search again when it does not apply; each search builds its own pool in the
// CLI. In the browser a thread worker is held for each thread that may start, and the threads of
// one pool may not have returned when the next pool spawns (they need the lock that wasi-libc's
// spawn holds), so every pool after the first needed thread workers of its own.
/// Runs `work`, which may start several searches of `requested` threads, with one pool for all of
/// them: inside `work`, `with_search_pool(requested, ..)` on this thread searches on this pool
/// instead of building one. Each search is the same function on the same inputs, so only the
/// threads that run its work change, as for the batches of `x_with_search_pool_local`. When the
/// pool cannot be built (a thread count that `validate_threads` rejects, or threads that do not
/// start), `work` runs without it, and its first search fails as it does without a run.
pub fn with_run_pool<F, R>(requested: usize, program: &str, work: F) -> R
where
    F: FnOnce() -> R,
{
    let mut work = Some(work);
    #[cfg(feature = "parallel")]
    if requested > 1 {
        let pooled = x_with_search_pool_local(requested, program, |search| {
            let work = work.take().expect("one run per pool");
            let Some(pool) = search.pool else {
                return Ok(work());
            };
            struct Restore(Option<(usize, *const rayon::ThreadPool)>);
            impl Drop for Restore {
                fn drop(&mut self) {
                    RUN_POOL.with(|slot| slot.set(self.0));
                }
            }
            let _restore =
                Restore(RUN_POOL.with(|slot| {
                    slot.replace(Some((requested, pool as *const rayon::ThreadPool)))
                }));
            Ok(work())
        });
        // `work` is left only when the pool was not built.
        if let Ok(done) = pooled {
            return done;
        }
    }
    let _ = (requested, program);
    work.take().expect("work not run")()
}

#[cfg(feature = "parallel")]
thread_local! {
    /// The pool of the `with_run_pool` running on this thread, with its size.
    static RUN_POOL: std::cell::Cell<Option<(usize, *const rayon::ThreadPool)>> =
        const { std::cell::Cell::new(None) };
}

/// The pool of the `with_run_pool` running on this thread, if it has `requested` threads.
#[cfg(feature = "parallel")]
fn run_pool<'a>(requested: usize) -> Option<&'a rayon::ThreadPool> {
    let (size, pool) = RUN_POOL.with(std::cell::Cell::get)?;
    // SAFETY: `with_run_pool` sets the slot on this thread only while its `work` runs inside
    // the pool, which `with_search_pool` owns until `work` has returned, and restores it before
    // then. A search that finds the pool here runs and returns within that `work`, and its
    // `SearchPool` does not outlive the search.
    (size == requested).then(|| unsafe { &*pool })
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/prelim_stage.cpp:172-180
// Erase only the scoped caller callback's lifetime for Rayon's 'static startup
// hook. No borrowed data is dereferenced by a child, and scope joins all children.
#[cfg(feature = "parallel")]
struct CallerCallback {
    data: *mut (),
    invoke: unsafe fn(*mut ()),
}

// SAFETY: the hook checks slot zero; it is captured instead of spawned and runs
// on the borrowing caller. Other threads only retain the pointer without use.
#[cfg(feature = "parallel")]
unsafe impl Send for CallerCallback {}
// SAFETY: the callback is invoked exactly once, by that same caller.
#[cfg(feature = "parallel")]
unsafe impl Sync for CallerCallback {}

#[cfg(feature = "parallel")]
impl CallerCallback {
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/prelim_stage.cpp:172-180; Run precedes Join.
    // SAFETY: body must remain live until slot zero and all children return.
    unsafe fn new<F: FnMut()>(body: &mut F) -> Self {
        unsafe fn invoke<F: FnMut()>(data: *mut ()) {
            // SAFETY: new stored this exact F, kept live by the enclosing scope.
            unsafe { (&mut *data.cast::<F>())() };
        }
        Self {
            data: std::ptr::from_mut(body).cast(),
            invoke: invoke::<F>,
        }
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/api/prelim_stage.cpp:172-180; Run precedes Join.
    // SAFETY: invoke once, on the caller which owns the still-live body.
    unsafe fn call(&self) {
        unsafe { (self.invoke)(self.data) };
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1659-1668
// Diagnostics state is kept thread-local rather than shared across worker threads.
// LOSAT_WASI_THREADS_DEBUG is read once per process, as LOSAT's other switches are: the stage
// reports run once per subject chunk, and a read of the environment there cost about 340
// instructions each (3 % of a megablast search of 20,000 short subjects).
#[inline]
pub fn diagnostics_enabled() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| {
        std::env::var("LOSAT_WASI_THREADS_DEBUG")
            .is_ok_and(|v| v == "1" || v.eq_ignore_ascii_case("true"))
    })
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/prelim_stage.cpp:147,177-188
fn report_pool(program: &str, requested: usize, pool: usize) {
    if diagnostics_enabled() {
        crate::report::ostream::diagnostic_post(format!("[losat-thread-pool] program={program} requested_threads={requested} pool_threads={pool} caller_participates={} measured_activity=null\n", pool > 0).as_bytes());
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1659-1668
// Diagnostics state is kept thread-local rather than shared across worker threads.
// Record stage selection separately from the already verified pool size.
// The test is taken where the stage runs (blastn reports a stage for every subject chunk); the
// line is written out of line.
#[inline]
pub fn report_stage(program: &str, stage: &str, work_items: usize, parallel: bool) {
    if diagnostics_enabled() {
        report_stage_line(program, stage, work_items, parallel);
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1659-1668
// Diagnostics state is kept thread-local rather than shared across worker threads.
// The line of `report_stage`, written only when LOSAT_WASI_THREADS_DEBUG is on.
#[cold]
#[inline(never)]
fn report_stage_line(program: &str, stage: &str, work_items: usize, parallel: bool) {
    crate::report::ostream::diagnostic_post(format!("[losat-thread-stage] program={program} stage={stage} work_items={work_items} parallel_selected={parallel} measured_activity=null\n").as_bytes());
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1659-1664
// Diagnostic-only host clock/worker identity; never read by search or reporting.
#[cfg(feature = "blastx-worker-probe")]
fn probe_lifecycle(event: &str, index: usize) {
    probe_write(|| {
        format!(
            "[blastx-pool-probe] event={event} index={index} thread={:?}\n",
            std::thread::current().id()
        )
    });
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1660-1664
// Diagnostic-only host recording uses a separate append file.
/// Appends `message` to the file that `LOSAT_BLASTX_WORKER_LOG` names. Without the variable the
/// probe is silent and makes no message. A log that cannot be written never ends a run: the log
/// ends there, one line on standard error says so, once per process, and the run goes on.
#[cfg(feature = "blastx-worker-probe")]
pub(crate) fn probe_write(message: impl FnOnce() -> String) {
    use std::io::Write;
    static FAILED: std::sync::Once = std::sync::Once::new();
    let Some(path) = std::env::var_os("LOSAT_BLASTX_WORKER_LOG") else {
        return;
    };
    if FAILED.is_completed() {
        return;
    }
    let written = std::fs::OpenOptions::new()
        .create(true)
        .append(true)
        .open(path)
        .and_then(|mut log| log.write_all(message().as_bytes()));
    if let Err(error) = written {
        FAILED.call_once(|| {
            crate::report::ostream::diag_line!(
                "LOSAT_BLASTX_WORKER_LOG: the worker log cannot be written ({error}); the run goes on without it"
            );
        });
    }
}

// No NCBI counterpart: scheduling wakeup for a pool worker waiting in `blastx::native::x_flow`.
// `seq` advances whenever a batch finishes or pool work is spawned; `sleepers` counts threads
// parked on the condvar, so `x_flow_wake` does one atomic add + load when nobody is sleeping.
#[cfg(feature = "parallel")]
mod x_flow_signal {
    use std::sync::atomic::{AtomicU64, AtomicUsize, Ordering};
    use std::sync::{Condvar, Mutex, PoisonError};
    use std::time::Duration;

    struct Signal {
        seq: AtomicU64,
        sleepers: AtomicUsize,
        mu: Mutex<()>,
        cv: Condvar,
    }

    static SIGNAL: Signal = Signal {
        seq: AtomicU64::new(0),
        sleepers: AtomicUsize::new(0),
        mu: Mutex::new(()),
        cv: Condvar::new(),
    };

    const WAIT_SPINS: u32 = 1 << 11;
    // The longest a waiter sleeps without a wakeup: the 1 ms of the poll this signal replaced.
    // Pool work spawned by code that does not call `x_flow_wake` (the searches' own tasks inside
    // a batch) wakes no one, so the flow's writing thread finds it, or a result, no later than
    // it did with the poll.
    const FALLBACK_TIMEOUT: Duration = Duration::from_millis(1);

    #[inline(always)]
    pub(super) fn seq() -> u64 {
        SIGNAL.seq.load(Ordering::Acquire)
    }

    #[inline(always)]
    pub(super) fn wake() {
        SIGNAL.seq.fetch_add(1, Ordering::SeqCst);
        if SIGNAL.sleepers.load(Ordering::SeqCst) > 0 {
            let _guard = SIGNAL.mu.lock().unwrap_or_else(PoisonError::into_inner);
            SIGNAL.cv.notify_all();
        }
    }

    pub(super) fn wait(seen: u64, has_ready: impl FnMut() -> bool) {
        wait_up_to(seen, has_ready, FALLBACK_TIMEOUT);
    }

    /// `wait` with `timeout` for the longest sleep without a wakeup (`FALLBACK_TIMEOUT`; the tests
    /// sleep longer, so that only a wakeup ends their sleep at once).
    pub(super) fn wait_up_to(seen: u64, mut has_ready: impl FnMut() -> bool, timeout: Duration) {
        for _ in 0..WAIT_SPINS {
            if SIGNAL.seq.load(Ordering::Acquire) != seen {
                return;
            }
            std::hint::spin_loop();
        }
        if has_ready() {
            return;
        }
        struct Sleeper;
        impl Drop for Sleeper {
            fn drop(&mut self) {
                SIGNAL.sleepers.fetch_sub(1, Ordering::SeqCst);
            }
        }
        let guard = SIGNAL.mu.lock().unwrap_or_else(PoisonError::into_inner);
        SIGNAL.sleepers.fetch_add(1, Ordering::SeqCst);
        let _sleeper = Sleeper;
        if SIGNAL.seq.load(Ordering::SeqCst) != seen || has_ready() {
            return;
        }
        let _ = SIGNAL
            .cv
            .wait_timeout(guard, timeout)
            .unwrap_or_else(PoisonError::into_inner);
    }
}

/// No NCBI counterpart (scheduling only): the current wakeup generation of `x_flow_wake`.
#[cfg(feature = "parallel")]
#[inline(always)]
pub(crate) fn x_flow_seq() -> u64 {
    x_flow_signal::seq()
}

/// No NCBI counterpart (scheduling only): wakes any pool worker waiting in `x_flow_wait` after a
/// batch completes or new pool tasks are spawned.
#[cfg(feature = "parallel")]
#[inline(always)]
pub(crate) fn x_flow_wake() {
    x_flow_signal::wake();
}

/// No NCBI counterpart (scheduling only): waits for `x_flow_wake` to advance past `seen` or for
/// `has_ready` to report an arrived batch result.
#[cfg(feature = "parallel")]
pub(crate) fn x_flow_wait(seen: u64, has_ready: impl FnMut() -> bool) {
    x_flow_signal::wait(seen, has_ready);
}

#[cfg(test)]
#[path = "threading_tests.rs"]
mod tests;
