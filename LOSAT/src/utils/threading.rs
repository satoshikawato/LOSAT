//! Search-scoped execution; NCBI owns search semantics, Rayon only schedules.
use super::stop::{self, Stop};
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
    // NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_def.h:347-354
    // NCBI's engine functions take `interrupt_search`; LOSAT's take the pool.
    stop: Stop<'a>,
}

impl<'a> SearchPool<'a> {
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/prelim_stage.cpp:253-261
    // NCBI runs a search without the thread launch when it is not multithreaded. This pool is what a
    // search that is itself one task of a parallel loop gets: it runs on one thread, in the NCBI
    // order. Scheduling only.
    /// The pool a one-thread search gets, for a search that is itself one task of a parallel loop;
    /// `stop` is that of the pool or batch it belongs to.
    pub fn x_serial(stop: Stop<'a>) -> Self {
        SearchPool {
            requested: &1,
            #[cfg(feature = "parallel")]
            pool: None,
            x_ext: None,
            stop,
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
            stop: self.stop,
        }
    }

    // No NCBI counterpart: reads back the shared state attached above; it does not change any value
    // NCBI computes.
    /// TBLASTN subject plans (was LOSAT_X_TBNSSIDE): the attached state, if it is a `T`.
    pub fn x_ext<T: std::any::Any>(&self) -> Option<&'a T> {
        self.x_ext.and_then(|ext| ext.downcast_ref::<T>())
    }

    /// The request of the search's caller to stop it.
    pub fn stop(&self) -> Stop<'a> {
        self.stop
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
    /// `side` runs with the stop signal of the thread that calls this (`stop::current`): a report
    /// that it writes ends as one of that thread's.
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
            let signal = stop::current();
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
                        let _signal = stop::enter(signal.clone());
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
/// Runs `work`, one search of `requested` threads, on a pool of that many threads (the caller and
/// `requested - 1` others), or on the caller alone for one thread. Inside a run
/// (`with_run_pool`) the search first starts the threads of the run's pool, where they have not
/// started yet, and with the run's thread count searches on that pool.
pub fn with_search_pool<F, R>(requested: usize, program: &str, work: F) -> Result<R>
where
    F: FnOnce(&SearchPool<'_>) -> Result<R> + Send,
    R: Send,
{
    validate_threads(requested)?;
    // The signal of the call that this thread runs, for every thread of the search.
    let signal = stop::current();
    let stop = Stop::of(&signal);
    #[cfg(feature = "parallel")]
    if let Some(run) = run_pool() {
        // The threads of the run's pool start here, at the run's first search, after that
        // search's preparation of its database (`restrict_database`), as those of a search's own
        // pool start after it. A search of one thread starts them too: it runs on the run's slot
        // zero, where the steps that ask the current pool for its threads find the run's.
        // SAFETY: `run_pool` returns the run of this thread only while its `work` runs (`RunPool`).
        unsafe { run.threads.start(program, run.size) }?;
        if requested == run.size {
            // The run's pool was reported once, when the run built it.
            return work(&SearchPool {
                requested: &requested,
                // SAFETY: as above; the search returns within the run's `work`.
                pool: Some(unsafe { &*run.pool }),
                x_ext: None,
                stop,
            });
        }
    }
    #[cfg(feature = "parallel")]
    if requested > 1 {
        return pooled(requested, program, Start::Now, stop, |search, _| {
            work(search)
        });
    }
    report_pool(program, requested, 0);
    work(&SearchPool {
        requested: &requested,
        #[cfg(feature = "parallel")]
        pool: None,
        x_ext: None,
        stop,
    })
}

/// When the threads of a pool other than its caller (slot zero) start.
#[cfg(feature = "parallel")]
#[derive(Clone, Copy, PartialEq, Eq)]
enum Start {
    /// When the pool is built, before its work (a search's own pool).
    Now,
    /// At the first search of its work (`with_search_pool`; a run's pool).
    AtFirstSearch,
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/prelim_stage.cpp:145-188
/// Builds a pool of `requested` threads whose slot zero is the caller and runs `work` there, with
/// the start of the other threads (`ThreadStart`), which `start` says when to call. Rayon-core
/// 1.13.0 builds the registry without waiting for its threads (registry.rs:239-327; only the
/// global pool waits, lib.rs:279) and wakes only threads that sleep in it (sleep/mod.rs:242-272),
/// so until they start, the pool's work runs on the caller: `join`, `scope` and parallel
/// iterators take their jobs back there, and no `broadcast` is made outside a search.
#[cfg(feature = "parallel")]
fn pooled<F, R>(requested: usize, program: &str, start: Start, stop: Stop<'_>, work: F) -> Result<R>
where
    F: FnOnce(&SearchPool<'_>, ThreadStart) -> Result<R> + Send,
    R: Send,
{
    ensure!(
        rayon::current_thread_index().is_none(),
        "cannot start a search from an already registered Rayon worker"
    );
    let pool_slot = std::cell::RefCell::new(None::<rayon::ThreadPool>);
    let start_slot = std::cell::Cell::new(None::<ThreadStart>);
    let result_slot = std::cell::RefCell::new(None);
    let mut work = Some(work);
    let mut body = || {
        let pool = pool_slot
            .borrow_mut()
            .take()
            .expect("constructed search pool");
        let threads = start_slot.get().expect("the start of the pool's threads");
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
                stop,
            };
            search.install(|| work.take().expect("one search per pool")(&search, threads))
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
    // They read the database for that run, so they record its files where it does.
    let files = super::files_read::current();
    std::thread::scope(|scope| -> Result<()> {
        let mut caller = None;
        // The other threads, until they start (`start_waiting`).
        let waiting = std::cell::RefCell::new(Vec::new());
        let unstarted = std::cell::RefCell::new(None);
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
                    super::files_read::adopt(files.clone());
                }
            })
            .exit_handler(|_index| {
                #[cfg(feature = "blastx-worker-probe")]
                probe_lifecycle("exited", _index);
            })
            .spawn_handler(|thread| {
                if thread.index() == 0 {
                    #[cfg(feature = "blastx-worker-probe")]
                    probe_lifecycle("spawn_attempt", 0);
                    caller = Some(thread);
                } else {
                    waiting.borrow_mut().push(thread);
                }
                Ok(())
            })
            .build()
            .with_context(|| unbuilt(program, requested))?;
        let start_threads = || start_waiting(scope, &waiting, &unstarted);
        // SAFETY: `start_threads` lives until this closure returns, after slot zero's loop, in
        // which every use of `threads` is made (`with_run_pool` keeps it only while its `work`
        // runs).
        let threads = unsafe { ThreadStart::new(&start_threads) };
        if start == Start::Now {
            // SAFETY: as above, on this thread.
            if let Err(error) = unsafe { threads.start(program, requested) } {
                // The pool's end ends the threads that started, which the scope then joins.
                drop(pool);
                return Err(error);
            }
        }
        *pool_slot.borrow_mut() = Some(pool);
        start_slot.set(Some(threads));
        caller.expect("caller owns pool slot zero").run();
        Ok(())
    })?;
    #[cfg(feature = "blastx-worker-probe")]
    for index in 0..requested {
        probe_lifecycle("joined", index);
    }
    // The caller loop cleared its TLS and scope joined all children before
    // returning or resuming the original user panic.
    match result_slot.into_inner().expect("caller completed search") {
        Ok(result) => result,
        Err(panic) => std::panic::resume_unwind(panic),
    }
}

/// The error of a pool whose threads the system does not build or start.
#[cfg(feature = "parallel")]
fn unbuilt(program: &str, requested: usize) -> String {
    format!("failed to build {program} pool with {requested} threads; a thread count that the system cannot start is not supported by LOSAT")
}

/// Starts the threads of a pool that wait (`waiting`), in the scope that joins them, once: where
/// one of them does not start, this and every later call fail with its error (`unstarted`), and
/// those after it do not start.
#[cfg(feature = "parallel")]
fn start_waiting<'scope>(
    scope: &'scope std::thread::Scope<'scope, '_>,
    waiting: &std::cell::RefCell<Vec<rayon::ThreadBuilder>>,
    unstarted: &std::cell::RefCell<Option<(std::io::ErrorKind, String)>>,
) -> std::io::Result<()> {
    if let Some((kind, text)) = &*unstarted.borrow() {
        return Err(std::io::Error::new(*kind, text.clone()));
    }
    let threads = std::mem::take(&mut *waiting.borrow_mut());
    #[cfg(all(test, target_os = "linux"))]
    if !threads.is_empty() {
        note_thread_start();
    }
    for thread in threads {
        #[cfg(feature = "blastx-worker-probe")]
        probe_lifecycle("spawn_attempt", thread.index());
        if let Err(error) = std::thread::Builder::new().spawn_scoped(scope, move || thread.run()) {
            *unstarted.borrow_mut() = Some((error.kind(), error.to_string()));
            return Err(error);
        }
    }
    Ok(())
}

/// The error of a thread that did not start, shown as the system's (`Display` and `source`), as
/// Rayon shows the error of a thread that its build does not start (`ThreadPoolBuildError`,
/// rayon-core 1.13.0 lib.rs:769-779), so that the error reads as it did when the threads started
/// with the pool.
#[cfg(feature = "parallel")]
#[derive(Debug)]
struct Unstarted(std::io::Error);

#[cfg(feature = "parallel")]
impl std::fmt::Display for Unstarted {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        std::fmt::Display::fmt(&self.0, f)
    }
}

#[cfg(feature = "parallel")]
impl std::error::Error for Unstarted {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        Some(&self.0)
    }
}

/// The start of a pool's threads other than its caller (`start_waiting` of `pooled`), with its
/// lifetime erased, as `CallerCallback` erases slot zero's.
#[cfg(feature = "parallel")]
#[derive(Clone, Copy)]
struct ThreadStart {
    data: *const (),
    invoke: unsafe fn(*const ()) -> std::io::Result<()>,
}

// SAFETY: only the caller that runs the pool's slot zero calls it (`pooled`, and the searches of
// a run through this thread's `RUN_POOL`); the closure that `SearchPool::install` needs to be
// `Send` carries it only on that thread.
#[cfg(feature = "parallel")]
unsafe impl Send for ThreadStart {}
// SAFETY: as for `Send`: no other thread calls it.
#[cfg(feature = "parallel")]
unsafe impl Sync for ThreadStart {}

#[cfg(feature = "parallel")]
impl ThreadStart {
    // SAFETY: `start` must stay live while the value, or a copy of it, may be called.
    unsafe fn new<F: Fn() -> std::io::Result<()>>(start: &F) -> Self {
        unsafe fn invoke<F: Fn() -> std::io::Result<()>>(data: *const ()) -> std::io::Result<()> {
            // SAFETY: new stored this exact F, kept live by its caller.
            unsafe { (*data.cast::<F>())() }
        }
        Self {
            data: std::ptr::from_ref(start).cast(),
            invoke: invoke::<F>,
        }
    }

    /// Starts the pool's threads where they have not started (a pool of `program` with
    /// `requested` threads, for the error).
    // SAFETY: call it on the caller of the pool's slot zero, while the start given to `new` lives.
    unsafe fn start(&self, program: &str, requested: usize) -> Result<()> {
        unsafe { (self.invoke)(self.data) }.map_err(|error| {
            anyhow::Error::new(Unstarted(error)).context(unbuilt(program, requested))
        })
    }
}

/// The size of the process's table of open files when the threads of a pool start
/// (`start_waiting`), read where a test has set it to `Some(0)`: the test of a library call's room
/// for its files (`api/run_files_tests.rs`), in a child process of its own.
#[cfg(all(test, target_os = "linux", feature = "parallel"))]
pub(crate) static TABLE_AT_THREAD_START: std::sync::Mutex<Option<usize>> =
    std::sync::Mutex::new(None);

#[cfg(all(test, target_os = "linux", feature = "parallel"))]
fn note_thread_start() {
    let mut table = TABLE_AT_THREAD_START
        .lock()
        .unwrap_or_else(std::sync::PoisonError::into_inner);
    if *table == Some(0) {
        *table = Some(crate::lib_child_support::table_size());
    }
}

/// A value that only the thread that made it uses, carried where Rust asks for `Send`.
struct Local<T>(T);
// SAFETY: its users (`x_with_search_pool_local`, `pooled_local`) hand it to a function that calls
// their `work` exactly once, synchronously, on the thread that called it: without a pool directly,
// with a pool as slot zero, which is the caller's own thread running the Rayon worker loop
// (`caller.run()` of `pooled`), from where `ThreadPool::install` runs its closure in place, or
// inside a run (`with_run_pool`) on the run's pool from this same thread. The result is written to
// and read from a slot on that same thread's stack. Neither value is ever touched by another
// thread.
unsafe impl<T> Send for Local<T> {}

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
    let work = Local(work);
    let result = with_search_pool(requested, program, move |pool| {
        // Use the wrapper as a whole so that the closure captures it, not its field.
        let work: Local<F> = work;
        Ok(Local((work.0)(pool)))
    })?;
    result.0
}

/// `pooled` for work that is not `Send` (`with_run_pool`'s), as `x_with_search_pool_local` is
/// `with_search_pool`'s.
#[cfg(feature = "parallel")]
fn pooled_local<F, R>(requested: usize, program: &str, start: Start, work: F) -> Result<R>
where
    F: FnOnce(&SearchPool<'_>, ThreadStart) -> Result<R>,
{
    let work = Local(work);
    // A run's pool: each search in it reads the call's stop signal itself (`with_search_pool`).
    let result = pooled(
        requested,
        program,
        start,
        Stop::NONE,
        move |pool, threads| {
            // Use the wrapper as a whole so that the closure captures it, not its field.
            let work: Local<F> = work;
            Ok(Local((work.0)(pool, threads)))
        },
    )?;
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
/// threads that run its work change, as for the batches of `x_with_search_pool_local`. The pool's
/// threads other than this one start at the run's first search (`with_search_pool` inside
/// `work`), after that search's preparation of its database (`restrict_database`, whose last step
/// makes room for the files that the search opens while its threads run), as the threads of a
/// search's own pool start after it; until then `work` runs on this thread alone. Where the
/// threads do not start, every search of the run fails with the error of a pool whose threads do
/// not start. When the pool cannot be built (a thread count that `validate_threads` rejects, or a
/// pool that Rayon does not build), `work` runs without it, and its first search fails as it does
/// without a run.
pub fn with_run_pool<F, R>(requested: usize, program: &str, work: F) -> R
where
    F: FnOnce() -> R,
{
    let mut work = Some(work);
    #[cfg(feature = "parallel")]
    if requested > 1 && validate_threads(requested).is_ok() {
        let ran = pooled_local(
            requested,
            program,
            Start::AtFirstSearch,
            |search, threads| {
                let work = work.take().expect("one run per pool");
                let pool = search.pool.expect("a run's pool");
                struct Restore(Option<RunPool>);
                impl Drop for Restore {
                    fn drop(&mut self) {
                        RUN_POOL.with(|slot| slot.set(self.0));
                    }
                }
                let _restore = Restore(RUN_POOL.with(|slot| {
                    slot.replace(Some(RunPool {
                        size: requested,
                        pool: pool as *const rayon::ThreadPool,
                        threads,
                    }))
                }));
                Ok(work())
            },
        );
        // `work` is left only when the pool was not built.
        if let Ok(done) = ran {
            return done;
        }
    }
    let _ = (requested, program);
    work.take().expect("work not run")()
}

/// The pool of a `with_run_pool` running on this thread: its size, the pool, and the start of its
/// threads.
#[cfg(feature = "parallel")]
#[derive(Clone, Copy)]
struct RunPool {
    size: usize,
    pool: *const rayon::ThreadPool,
    threads: ThreadStart,
}

#[cfg(feature = "parallel")]
thread_local! {
    /// The pool of the `with_run_pool` running on this thread.
    static RUN_POOL: std::cell::Cell<Option<RunPool>> = const { std::cell::Cell::new(None) };
}

/// The pool of the `with_run_pool` running on this thread, if one runs.
// SAFETY (of its use): `with_run_pool` sets the slot on this thread only while its `work` runs
// inside the pool, which `pooled` owns until `work` has returned, and restores it before then. A
// search that finds the pool here runs and returns within that `work`, and its `SearchPool` does
// not outlive the search; the start of the threads lives as long as the pool.
#[cfg(feature = "parallel")]
fn run_pool() -> Option<RunPool> {
    RUN_POOL.with(std::cell::Cell::get)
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
    let Some(mut log) = probe_log() else {
        return;
    };
    if FAILED.is_completed() {
        return;
    }
    if let Err(error) = log.write_all(message().as_bytes()) {
        FAILED.call_once(|| probe_log_ends(&error));
    }
}

/// The log of the diagnostic probe, open from its first use (`probe_open`, else the first line) to
/// the end of the process: a thread that starts while the search holds as many files as the
/// process may open (its databases under `ulimit -n`) has its line written too. None without
/// `LOSAT_BLASTX_WORKER_LOG`, and where the file does not open.
#[cfg(feature = "blastx-worker-probe")]
fn probe_log() -> Option<&'static std::fs::File> {
    static LOG: std::sync::OnceLock<Option<std::fs::File>> = std::sync::OnceLock::new();
    LOG.get_or_init(|| {
        let path = std::env::var_os("LOSAT_BLASTX_WORKER_LOG")?;
        let log = std::fs::OpenOptions::new()
            .create(true)
            .append(true)
            .open(path);
        log.map_err(|error| probe_log_ends(&error)).ok()
    })
    .as_ref()
}

#[cfg(feature = "blastx-worker-probe")]
fn probe_log_ends(error: &std::io::Error) {
    crate::report::ostream::diag_line!(
        "LOSAT_BLASTX_WORKER_LOG: the worker log cannot be written ({error}); the run goes on without it"
    );
}

// No NCBI counterpart: the diagnostic probe's log, which only a build with the
// `blastx-worker-probe` feature has.
/// Opens the log of the diagnostic probe where the environment names one, before the run opens a
/// file of its own (the command line's entry calls it first). Else a program that starts its pool
/// after its database files are open (TBLASTN, TBLASTX) would open the log for the pool's first
/// line where the run may hold as many files as the process may open, and the log would end there.
#[cfg(feature = "blastx-worker-probe")]
pub(crate) fn probe_open() {
    probe_log();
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
