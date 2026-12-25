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
// Rayon-core 1.13.0 registry.rs:910-938 runs start_handler inside the worker
// loop; WorkerThread::drop at 687-693 clears its TLS registration on return.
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
    probe_write(format!(
        "[blastx-pool-probe] event={event} index={index} thread={:?}\n",
        std::thread::current().id()
    ));
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1660-1664
// Diagnostic-only host recording uses a separate append file. Native reporting
// owns stderr's lock throughout search; workers must never acquire that lock.
#[cfg(feature = "blastx-worker-probe")]
pub(crate) fn probe_write(message: String) {
    use std::io::Write;
    let path = std::env::var_os("LOSAT_BLASTX_WORKER_LOG")
        .expect("diagnostic probe requires LOSAT_BLASTX_WORKER_LOG");
    let mut file = std::fs::OpenOptions::new()
        .create(true)
        .append(true)
        .open(path)
        .expect("diagnostic worker log must be writable");
    file.write_all(message.as_bytes())
        .expect("diagnostic worker log write");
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

// No NCBI counterpart (scheduling only): EXPERIMENT (LOSAT_X_BNUNITS). NCBI's threads take whole
// subjects; this count only says which threads of LOSAT's pool are free to help a stage of
// another thread, and changes no value NCBI computes.
/// The threads of one query batch's search pool that are busy (a level-1 item: a subject's
/// search; a chunk task) or helping (a helper job of a wide stage: strips, partition
/// participants, look-ahead helpers, per-query jobs), and the tokens out. A token is the promise
/// of one idle thread to the stage that took it: the helper job it hands the token to takes it up
/// (`XToken::take_up`: the job's helping guard, then the token back), and a token that no job
/// takes up goes back when it drops. Idle = the pool's threads less those counted and the tokens
/// out; `try_take` never hands out a token while that is 0. Made once per query batch
/// (`PrelimBatch::x_idle`); a plain building block (stage D's registry extends it).
/// It also counts the chunks that ask for help (`asking`, stage D2b): the ordered claim of a
/// subject's chunks takes no chunk while one asks or a token is out (`try_ask`), so its threads
/// stay idle for the chunk that asks, and help it before they search another; a subject's own
/// first claim does not wait (`ask`), nor do those of a subject started below another's wait.
pub(crate) struct XIdle {
    threads: u64,
    /// the threads counted (the low 32 bits) and the tokens out (the high 32 bits): one word, so
    /// that `try_take` reads both and adds its token in one compare-and-swap
    word: std::sync::atomic::AtomicU64,
    /// the live chunks that want help and have none yet: each ask is owned by its chunk's
    /// `XHelpers` (`asks`), or by its claim until then (`XAsk`), and given back once
    asking: std::sync::atomic::AtomicUsize,
}

const X_IDLE_COUNTED: u64 = 1;
const X_IDLE_TOKEN: u64 = 1 << 32;

thread_local! {
    // No NCBI counterpart: the count this thread is counted in (its address, 0 for none) and the
    // depth of its guards there, so that nested guards on one thread (a chunk task inside its
    // subject's search, a pending helper job run inside a wait) count the thread once.
    static X_IDLE_HELD: std::cell::Cell<(usize, u32)> = const { std::cell::Cell::new((0, 0)) };
    // No NCBI counterpart: the count (its address, 0 for none) whose ask this thread holds from the
    // claim of a chunk (`XAsk`) to the chunk's helpers, which take it over (`XHelpers::new`).
    static X_ASK_HELD: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
}

/// Wakes the threads that wait to help or to claim (`x_flow_wait`): an ask or the last token went
/// back, or a helper job started.
fn x_idle_wake() {
    #[cfg(feature = "parallel")]
    x_flow_wake();
}

/// Test counters: the guards that counted a thread, and the counts dropped with a thread or a
/// token still in them.
#[cfg(test)]
pub(crate) static X_IDLE_ENTERED: std::sync::atomic::AtomicU64 =
    std::sync::atomic::AtomicU64::new(0);
#[cfg(test)]
pub(crate) static X_IDLE_UNBALANCED: std::sync::atomic::AtomicU64 =
    std::sync::atomic::AtomicU64::new(0);

impl XIdle {
    /// The count of a pool of `threads` threads, none counted.
    pub(crate) fn new(threads: usize) -> Self {
        XIdle {
            threads: threads as u64,
            word: std::sync::atomic::AtomicU64::new(0),
            asking: std::sync::atomic::AtomicUsize::new(0),
        }
    }

    fn idle_in(&self, word: u64) -> u64 {
        self.threads
            .saturating_sub((word & (X_IDLE_TOKEN - 1)) + (word >> 32))
    }

    /// The idle threads now (the pool's threads less those counted and the tokens out).
    pub(crate) fn idle(&self) -> usize {
        self.idle_in(self.word.load(std::sync::atomic::Ordering::Acquire)) as usize
    }

    /// Counts this thread as busy while the guard lives (a level-1 item, a chunk task).
    pub(crate) fn busy(&self) -> XCount<'_> {
        XCount::enter(self)
    }

    /// Counts this thread as helping while the guard lives (inside a helper job).
    pub(crate) fn helping(&self) -> XCount<'_> {
        XCount::enter(self)
    }

    /// A token, if a thread is idle now: one compare-and-swap of the word, so two threads never
    /// take more tokens than there were idle threads.
    pub(crate) fn try_take(&self) -> Option<XToken<'_>> {
        use std::sync::atomic::Ordering;
        let mut word = self.word.load(Ordering::Acquire);
        loop {
            if self.idle_in(word) == 0 {
                return None;
            }
            match self.word.compare_exchange_weak(
                word,
                word + X_IDLE_TOKEN,
                Ordering::AcqRel,
                Ordering::Acquire,
            ) {
                Ok(_) => return Some(XToken { idle: self }),
                Err(now) => word = now,
            }
        }
    }

    /// The tests' token without the idle test (a split the test chooses; given back as any).
    #[cfg(test)]
    pub(crate) fn force_take(&self) -> XToken<'_> {
        self.word
            .fetch_add(X_IDLE_TOKEN, std::sync::atomic::Ordering::AcqRel);
        XToken { idle: self }
    }

    /// Gives back `tokens` tokens that a stage held (`XHelpers`); with the last one out, wakes the
    /// threads that wait to claim (`try_ask`).
    fn give_back(&self, tokens: usize) {
        if tokens > 0 {
            let back = tokens as u64 * X_IDLE_TOKEN;
            let word = self
                .word
                .fetch_sub(back, std::sync::atomic::Ordering::SeqCst);
            if (word - back) >> 32 == 0 {
                x_idle_wake();
            }
        }
    }

    fn tokens_out(&self) -> u64 {
        self.word.load(std::sync::atomic::Ordering::SeqCst) >> 32
    }

    /// One more chunk asks for help.
    fn add_ask(&self) {
        self.asking
            .fetch_add(1, std::sync::atomic::Ordering::SeqCst);
    }

    /// An ask goes back (its chunk got a token, cannot be helped, or ended); the last one wakes the
    /// threads that wait to claim.
    fn end_ask(&self) {
        if self
            .asking
            .fetch_sub(1, std::sync::atomic::Ordering::SeqCst)
            == 1
        {
            x_idle_wake();
        }
    }

    /// Whether a chunk could be claimed now: no live chunk asks for help, and no helper job is
    /// promised (a token out) that has not started.
    // (the ordered claim that uses it runs only in a pool build)
    #[cfg_attr(
        not(all(
            feature = "parallel",
            any(not(target_arch = "wasm32"), feature = "wasm-threads")
        )),
        allow(dead_code)
    )]
    pub(crate) fn can_ask(&self) -> bool {
        self.asking.load(std::sync::atomic::Ordering::SeqCst) == 0 && self.tokens_out() == 0
    }

    /// The ask of a chunk about to be claimed, if one can be (`can_ask`): one compare-and-swap from
    /// no ask, so of the threads that wait one claims at a time, then the tokens again: a chunk
    /// that got a token counted it before its ask went back.
    // (the ordered claim that uses it runs only in a pool build)
    #[cfg_attr(
        not(all(
            feature = "parallel",
            any(not(target_arch = "wasm32"), feature = "wasm-threads")
        )),
        allow(dead_code)
    )]
    pub(crate) fn try_ask(&self) -> Option<XAsk<'_>> {
        use std::sync::atomic::Ordering::SeqCst;
        if !self.can_ask() {
            return None;
        }
        self.asking.compare_exchange(0, 1, SeqCst, SeqCst).ok()?;
        let ask = XAsk::hold(self);
        (self.tokens_out() == 0).then_some(ask)
    }

    /// The ask of a chunk claimed without waiting for the others (a subject's own first chunk).
    // (the ordered claim that uses it runs only in a pool build)
    #[cfg_attr(
        not(all(
            feature = "parallel",
            any(not(target_arch = "wasm32"), feature = "wasm-threads")
        )),
        allow(dead_code)
    )]
    pub(crate) fn ask(&self) -> XAsk<'_> {
        self.add_ask();
        XAsk::hold(self)
    }

    /// How deep this thread's guards of this count are nested (0: not counted here).
    // (the ordered claim that uses it runs only in a pool build)
    #[cfg_attr(
        not(all(
            feature = "parallel",
            any(not(target_arch = "wasm32"), feature = "wasm-threads")
        )),
        allow(dead_code)
    )]
    pub(crate) fn depth_here(&self) -> u32 {
        let (count, depth) = X_IDLE_HELD.with(std::cell::Cell::get);
        if count == self as *const XIdle as usize {
            depth
        } else {
            0
        }
    }

    /// This thread idle while the guard lives, whatever guards of this count it is in (a subject's
    /// own thread while it waits or runs other chunks' jobs, whose guards count it again).
    // (the ordered claim that uses it runs only in a pool build)
    #[cfg_attr(
        not(all(
            feature = "parallel",
            any(not(target_arch = "wasm32"), feature = "wasm-threads")
        )),
        allow(dead_code)
    )]
    pub(crate) fn pause(&self) -> XPause<'_> {
        let depth = self.depth_here();
        if depth > 0 {
            self.word
                .fetch_sub(X_IDLE_COUNTED, std::sync::atomic::Ordering::AcqRel);
            X_IDLE_HELD.with(|held| held.set((0, 0)));
        }
        XPause {
            idle: self,
            depth,
            _thread: std::marker::PhantomData,
        }
    }
}

impl Drop for XIdle {
    fn drop(&mut self) {
        let left = *self.word.get_mut();
        let asking = *self.asking.get_mut();
        #[cfg(test)]
        if left != 0 || asking != 0 {
            X_IDLE_UNBALANCED.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
        }
        if !std::thread::panicking() {
            debug_assert_eq!(
                left, 0,
                "XIdle: a thread or a token still counted at batch end"
            );
            debug_assert_eq!(asking, 0, "XIdle: a chunk still asks at batch end");
        }
    }
}

/// No NCBI counterpart (scheduling only): a busy or helping guard of `XIdle` (RAII; also undone
/// when its scope unwinds). It stays on its thread.
pub(crate) struct XCount<'a> {
    idle: &'a XIdle,
    /// what this thread was counted in before (`None`: nested in a guard of the same count)
    outer: Option<(usize, u32)>,
    _thread: std::marker::PhantomData<*const ()>,
}

impl<'a> XCount<'a> {
    fn enter(idle: &'a XIdle) -> Self {
        let at = idle as *const XIdle as usize;
        let outer = X_IDLE_HELD.with(|held| {
            let (count, depth) = held.get();
            if count == at && depth > 0 {
                held.set((at, depth + 1));
                return None;
            }
            // (a thread counted in another batch's count is counted here too: such nesting can
            // only make the idle threads look fewer)
            idle.word
                .fetch_add(X_IDLE_COUNTED, std::sync::atomic::Ordering::AcqRel);
            #[cfg(test)]
            X_IDLE_ENTERED.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
            held.set((at, 1));
            Some((count, depth))
        });
        XCount {
            idle,
            outer,
            _thread: std::marker::PhantomData,
        }
    }
}

impl Drop for XCount<'_> {
    fn drop(&mut self) {
        X_IDLE_HELD.with(|held| match self.outer {
            None => {
                let (at, depth) = held.get();
                held.set((at, depth - 1));
            }
            Some(outer) => {
                self.idle
                    .word
                    .fetch_sub(X_IDLE_COUNTED, std::sync::atomic::Ordering::AcqRel);
                held.set(outer);
            }
        });
    }
}

/// No NCBI counterpart (scheduling only): a thread's guards of `XIdle` set aside
/// (`XIdle::pause`), put back when it drops (also when its scope unwinds).
pub(crate) struct XPause<'a> {
    idle: &'a XIdle,
    /// the depth of the guards set aside (0: none, nothing to put back)
    depth: u32,
    _thread: std::marker::PhantomData<*const ()>,
}

impl Drop for XPause<'_> {
    fn drop(&mut self) {
        if self.depth > 0 {
            self.idle
                .word
                .fetch_add(X_IDLE_COUNTED, std::sync::atomic::Ordering::AcqRel);
            let at = self.idle as *const XIdle as usize;
            X_IDLE_HELD.with(|held| held.set((at, self.depth)));
        }
    }
}

/// No NCBI counterpart (scheduling only): the ask of a claimed chunk (`XIdle::try_ask`,
/// `XIdle::ask`), held on the claiming thread until the chunk's helpers take it over
/// (`XHelpers::new`); given back when this drops if none did (a chunk without a seed stage, or a
/// search that unwound).
pub(crate) struct XAsk<'a> {
    idle: &'a XIdle,
    /// what the thread held before
    outer: usize,
    _thread: std::marker::PhantomData<*const ()>,
}

impl<'a> XAsk<'a> {
    /// An ask already counted in `idle.asking`.
    fn hold(idle: &'a XIdle) -> Self {
        XAsk {
            idle,
            outer: X_ASK_HELD.with(|held| held.replace(idle as *const XIdle as usize)),
            _thread: std::marker::PhantomData,
        }
    }
}

impl Drop for XAsk<'_> {
    fn drop(&mut self) {
        let left = X_ASK_HELD.with(|held| held.replace(self.outer));
        if left == self.idle as *const XIdle as usize {
            self.idle.end_ask();
        }
    }
}

/// No NCBI counterpart (scheduling only): the promise of one idle thread (`XIdle::try_take`);
/// given back when it drops.
pub(crate) struct XToken<'a> {
    idle: &'a XIdle,
}

impl<'a> XToken<'a> {
    /// The helper job that got this token takes it up on its thread: its helping guard first,
    /// then the token back, so the thread is never seen idle in between and is counted once (a
    /// job that runs on a thread already counted only gives the token back).
    // (the helper jobs that use it are spawned only in a pool build)
    #[cfg_attr(
        not(all(
            feature = "parallel",
            any(not(target_arch = "wasm32"), feature = "wasm-threads")
        )),
        allow(dead_code)
    )]
    pub(crate) fn take_up(self) -> XCount<'a> {
        let idle = self.idle;
        let count = idle.helping();
        drop(self);
        // (the last token's return wakes them itself)
        if idle.tokens_out() > 0 {
            // jobs of other tokens are queued with this one: for the threads that sleep
            x_idle_wake();
        }
        count
    }

    /// Kept by the stage that took it (`XHelpers`, one of the tokens it counts), which gives it
    /// back (`XIdle::give_back`) or hands it to a job as a token again.
    fn hold(self) {
        std::mem::forget(self);
    }
}

impl Drop for XToken<'_> {
    fn drop(&mut self) {
        self.idle.give_back(1);
    }
}

/// No NCBI counterpart (scheduling only): the tokens one wide stage holds for its helper jobs,
/// one job per token (EXPERIMENT LOSAT_X_BNUNITS). The stage tops them up from the idle threads
/// at its start (`top_up`; none: it is `wanted` and leaves its chunk to the reference scan, which
/// asks `split` before each segment), keeps as many as it spawns jobs (`keep`), and each job takes
/// one up on its thread (`take_up`). A token that no job took up goes back when this drops.
/// The tokens are counted, not kept as `XToken`s: they are all of `idle`, and a count keeps the
/// type covariant in `'a`, so that a stage's inputs can borrow it for less than `'a`.
pub(crate) struct XHelpers<'a> {
    idle: &'a XIdle,
    /// the tokens held (each one out in `idle`'s count)
    tokens: std::sync::Mutex<usize>,
    /// a stage asked for helpers and found no idle thread (`top_up` returned 0)
    wanted: std::sync::atomic::AtomicBool,
    /// this chunk's ask is counted (`XIdle::asking`): taken over from its claim (`new`) or taken by
    /// a `top_up` that found no idle thread, and given back once (`answered`)
    asks: std::sync::atomic::AtomicBool,
    /// the tests' split (`XHelpers::held`): `top_up` takes nothing, so a stage runs only from the
    /// point where the test's hook gave it a token
    #[cfg(test)]
    held: bool,
}

impl<'a> XHelpers<'a> {
    /// The helpers of one stage of a chunk: none yet; the ask of the chunk's claim, if this thread
    /// claimed it (`XAsk`), is theirs from here.
    pub(crate) fn new(idle: &'a XIdle) -> Self {
        let at = idle as *const XIdle as usize;
        let claimed = X_ASK_HELD.with(|held| {
            let claimed = held.get() == at;
            if claimed {
                held.set(0);
            }
            claimed
        });
        XHelpers {
            idle,
            tokens: std::sync::Mutex::new(0),
            wanted: std::sync::atomic::AtomicBool::new(false),
            asks: std::sync::atomic::AtomicBool::new(claimed),
            #[cfg(test)]
            held: false,
        }
    }

    /// The tests' helpers whose `top_up` takes no token (only `push` gives them one).
    #[cfg(test)]
    pub(crate) fn held(idle: &'a XIdle) -> Self {
        let mut helpers = XHelpers::new(idle);
        helpers.held = true;
        helpers
    }

    fn tokens(&self) -> std::sync::MutexGuard<'_, usize> {
        self.tokens
            .lock()
            .unwrap_or_else(std::sync::PoisonError::into_inner)
    }

    /// Takes tokens of idle threads (`XIdle::try_take`) until this holds `need` or no thread is
    /// idle; returns how many it holds. None held: the stage is `wanted` and its chunk asks
    /// (`XIdle::asking`); else its ask, if any, goes back, after the tokens are counted.
    pub(crate) fn top_up(&self, need: usize) -> usize {
        use std::sync::atomic::Ordering::Relaxed;
        #[cfg(test)]
        let need = if self.held { 0 } else { need };
        let holds = {
            let mut tokens = self.tokens();
            while *tokens < need {
                let Some(token) = self.idle.try_take() else {
                    break;
                };
                token.hold();
                *tokens += 1;
            }
            *tokens
        };
        if holds > 0 {
            self.answered();
        } else {
            self.wanted.store(true, Relaxed);
            if !self.asks.swap(true, Relaxed) {
                self.idle.add_ask();
            }
        }
        holds
    }

    /// Gives this chunk's ask back, if it has one.
    fn answered(&self) {
        if self.asks.swap(false, std::sync::atomic::Ordering::Relaxed) {
            self.idle.end_ask();
        }
    }

    /// Before the reference scan of the chunk: unless a stage is `wanted` (the scan then has the
    /// split hook), the chunk is out of every stage's scope and cannot be helped, so its ask goes
    /// back and holds no claim up.
    pub(crate) fn end_ask_unless_wanted(&self) {
        if !self.wanted() {
            self.answered();
        }
    }

    /// Whether a stage found no idle thread (`top_up`), so its chunk goes to the reference scan
    /// with a split hook.
    pub(crate) fn wanted(&self) -> bool {
        self.wanted.load(std::sync::atomic::Ordering::Relaxed)
    }

    /// The test of a split hook before a segment: one load of the count while no thread is idle,
    /// else a token for this stage (`true`: the scan stops here and the stage takes the rest).
    pub(crate) fn split(&self) -> bool {
        if self.idle.idle() == 0 {
            return false;
        }
        match self.idle.try_take() {
            Some(token) => {
                self.push(token);
                true
            }
            None => false,
        }
    }

    /// Adds a token (a split's); the chunk's ask goes back, after the token is counted.
    pub(crate) fn push(&self, token: XToken<'a>) {
        token.hold();
        *self.tokens() += 1;
        self.answered();
    }

    /// The tests' split: a token without the idle test (`XIdle::force_take`).
    #[cfg(test)]
    pub(crate) fn force(&self) {
        self.push(self.idle.force_take());
    }

    /// Keeps at most `jobs` tokens (the others go back now) and returns how many it keeps: the
    /// helper jobs to spawn, one per token.
    // (the helper jobs that use it are spawned only in a pool build)
    #[cfg_attr(
        not(all(
            feature = "parallel",
            any(not(target_arch = "wasm32"), feature = "wasm-threads")
        )),
        allow(dead_code)
    )]
    pub(crate) fn keep(&self, jobs: usize) -> usize {
        let mut tokens = self.tokens();
        if *tokens > jobs {
            self.idle.give_back(*tokens - jobs);
            *tokens = jobs;
        }
        *tokens
    }

    /// In a helper job: its thread counted helping, then one token back (`XToken::take_up`); a
    /// job without a token left (more jobs than `keep` said) is counted helping only.
    // (the helper jobs that use it are spawned only in a pool build)
    #[cfg_attr(
        not(all(
            feature = "parallel",
            any(not(target_arch = "wasm32"), feature = "wasm-threads")
        )),
        allow(dead_code)
    )]
    pub(crate) fn take_up(&self) -> XCount<'a> {
        let token = {
            let mut tokens = self.tokens();
            (*tokens > 0).then(|| {
                *tokens -= 1;
                XToken { idle: self.idle }
            })
        };
        match token {
            Some(token) => token.take_up(),
            None => self.idle.helping(),
        }
    }
}

impl Drop for XHelpers<'_> {
    fn drop(&mut self) {
        let tokens = *self
            .tokens
            .get_mut()
            .unwrap_or_else(std::sync::PoisonError::into_inner);
        self.idle.give_back(tokens);
        self.answered();
    }
}

#[cfg(test)]
#[path = "threading_tests.rs"]
mod tests;
