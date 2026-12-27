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
            });
        }
    }
    #[cfg(feature = "parallel")]
    if requested > 1 {
        return pooled(requested, program, Start::Now, |search, _| work(search));
    }
    report_pool(program, requested, 0);
    work(&SearchPool {
        requested: &requested,
        #[cfg(feature = "parallel")]
        pool: None,
        x_ext: None,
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
/// iterators take their jobs back there. A `broadcast` would wait for them: outside a search only
/// `serve` makes one, once they all run (`ThreadStart::all_run`).
#[cfg(feature = "parallel")]
fn pooled<F, R>(requested: usize, program: &str, start: Start, work: F) -> Result<R>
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
            #[cfg(test)]
            POOLS_BUILT.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
            report_pool(program, requested, pool.current_num_threads());
            let search = SearchPool {
                requested: &requested,
                pool: Some(&pool),
                x_ext: None,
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
    std::thread::scope(|scope| -> Result<()> {
        let mut caller = None;
        let waiting = Waiting::default();
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(requested)
            .start_handler(move |index| {
                #[cfg(feature = "blastx-worker-probe")]
                probe_lifecycle("started", index);
                if index == 0 {
                    // SAFETY: slot zero is run only by the owning caller.
                    unsafe { callback.call() };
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
                    waiting.threads.borrow_mut().push(thread);
                }
                Ok(())
            })
            .build()
            .with_context(|| unbuilt(program, requested))?;
        let start_threads = || start_waiting(scope, &waiting);
        // SAFETY: `start_threads` and `waiting` live until this closure returns, after slot zero's
        // loop, in which every use of `threads` is made (`with_run_pool` keeps it only while its
        // `work` runs).
        let threads = unsafe { ThreadStart::new(&start_threads, &waiting) };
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

/// The threads of a pool other than its caller, until they start (`start_waiting`).
#[cfg(feature = "parallel")]
#[derive(Default)]
struct Waiting {
    threads: std::cell::RefCell<Vec<rayon::ThreadBuilder>>,
    /// The error of the one that did not start.
    unstarted: std::cell::RefCell<Option<(std::io::ErrorKind, String)>>,
}

/// Starts the threads of a pool that wait (`waiting`), in the scope that joins them, once: where
/// one of them does not start, this and every later call fail with its error (`unstarted`), and
/// those after it do not start. The workers run for the caller's run: each takes, as it starts,
/// the diagnostic stream that the caller has now (`ncbi_exception::MainDiag`; a library call's
/// own, or the command line's), which for a held pool need not be the one that the caller had when
/// the pool was built (`HeldPool`).
#[cfg(feature = "parallel")]
fn start_waiting<'scope>(
    scope: &'scope std::thread::Scope<'scope, '_>,
    waiting: &Waiting,
) -> std::io::Result<()> {
    if let Some((kind, text)) = &*waiting.unstarted.borrow() {
        return Err(std::io::Error::new(*kind, text.clone()));
    }
    let threads = std::mem::take(&mut *waiting.threads.borrow_mut());
    #[cfg(all(test, target_os = "linux"))]
    if !threads.is_empty() {
        note_thread_start();
    }
    for thread in threads {
        #[cfg(feature = "blastx-worker-probe")]
        probe_lifecycle("spawn_attempt", thread.index());
        let diag = crate::ncbi_exception::MainDiag::current();
        let started = std::thread::Builder::new().spawn_scoped(scope, move || {
            crate::ncbi_exception::MainDiag::adopt(diag);
            thread.run()
        });
        if let Err(error) = started {
            *waiting.unstarted.borrow_mut() = Some((error.kind(), error.to_string()));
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

/// The start of a pool's threads other than its caller (`start_waiting` of `pooled`) and those
/// that wait for it, with their lifetimes erased, as `CallerCallback` erases slot zero's.
#[cfg(feature = "parallel")]
#[derive(Clone, Copy)]
struct ThreadStart {
    data: *const (),
    invoke: unsafe fn(*const ()) -> std::io::Result<()>,
    waiting: *const Waiting,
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
    // SAFETY: `start` and `waiting` must stay live while the value, or a copy of it, may be used.
    unsafe fn new<F: Fn() -> std::io::Result<()>>(start: &F, waiting: &Waiting) -> Self {
        unsafe fn invoke<F: Fn() -> std::io::Result<()>>(data: *const ()) -> std::io::Result<()> {
            // SAFETY: new stored this exact F, kept live by its caller.
            unsafe { (*data.cast::<F>())() }
        }
        Self {
            data: std::ptr::from_ref(start).cast(),
            invoke: invoke::<F>,
            waiting: std::ptr::from_ref(waiting),
        }
    }

    /// Whether all the pool's threads have started: none waits, and none failed to start.
    // SAFETY: call it on the caller of the pool's slot zero, while the `waiting` given to `new`
    // lives.
    unsafe fn all_run(&self) -> bool {
        let waiting = unsafe { &*self.waiting };
        waiting.threads.borrow().is_empty() && waiting.unstarted.borrow().is_none()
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
    let result = pooled(requested, program, start, move |pool, threads| {
        // Use the wrapper as a whole so that the closure captures it, not its field.
        let work: Local<F> = work;
        Ok(Local((work.0)(pool, threads)))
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

/// The test-only count of the pools that `pooled`, the one function that builds a pool, has built
/// in this process (a test reads it in a child process of its own).
#[cfg(all(test, feature = "parallel"))]
pub(crate) static POOLS_BUILT: std::sync::atomic::AtomicUsize =
    std::sync::atomic::AtomicUsize::new(0);

/// The test-only counts of the pool threads of `HeldPool` started in this process, and of those
/// still running (a test reads them in a child process of its own).
#[cfg(all(test, feature = "parallel"))]
pub(crate) static POOL_THREADS: [std::sync::atomic::AtomicUsize; 2] = [
    std::sync::atomic::AtomicUsize::new(0),
    std::sync::atomic::AtomicUsize::new(0),
];

// No NCBI counterpart (scheduling only): the threads of a pool take the diagnostic stream of the
// run whose work they do, as `MainDiag::adopt` says.
/// The threads of a held pool take `diag`, the diagnostic stream of the call that it serves next,
/// after its first (`serve`): every thread of `pool`, the calling one (its slot zero) too; the
/// calling thread alone where there is no pool whose threads all run. The workers take the stream
/// of the call that starts them as they start (`start_waiting`).
#[cfg(feature = "parallel")]
fn adopt_diag(
    pool: Option<&rayon::ThreadPool>,
    diag: &Option<std::sync::Arc<crate::ncbi_exception::MainDiag>>,
) {
    use crate::ncbi_exception::MainDiag;
    match pool {
        Some(pool) => {
            pool.broadcast(|_| MainDiag::adopt(diag.clone()));
        }
        None => MainDiag::adopt(diag.clone()),
    }
}

// No NCBI counterpart: NCBI's search makes its preliminary stage's threads for each query batch
// and joins them before the next (c++/src/algo/blast/api/prelim_stage.cpp:142-188); it keeps
// their count, not the threads. A library call that searches one batch at a time
// (`api::run_batches`), and the search session that holds it across calls (line LIB-SESSION
// PR B), keep one pool instead, on the basis of the approved plan's sentence
// 「DBとスレッドプールを保持する検索セッションを試作する」 (Owner, 2026-12-25). Each search is the same
// function on the same inputs with a pool of the same size, so only the threads that run its work
// change, as for the searches of one `with_run_pool`.
/// The thread pool that a library call holds for all its searches (each batch of
/// `api::run_batches`). With 2 or more threads it starts, at its first call, a thread of its own
/// (the pool thread), which runs `with_run_pool(requested, ..)` and serves each call handed to it
/// ([`PoolHandle::run`]): every search of every call finds that one pool, as the searches of one
/// `with_run_pool` find it, and the pool's threads take each call's diagnostic stream at the
/// call's start once they all run, and the workers as they start (`start_waiting`). With 1 thread, or
/// a build without threads, it holds no pool and no thread, and each call runs on its caller's
/// thread. [`HeldPool::end`], or dropping it, ends the pool thread and joins it, after the pool's
/// workers. The threads belong to the process that started them: in
/// a process forked from it, which has none of them, a call fails and the end joins nothing.
/// WebAssembly: each call runs on its caller's thread and each of its searches
/// makes its own pool there, since only the main thread can start threads (the WASI thread hosts
/// give a thread a `thread-spawn` that fails, `tests/wasi_thread_host.js`), so the pool thread
/// could not start the pool's.
pub(crate) struct HeldPool {
    requested: usize,
    program: &'static str,
    #[cfg(feature = "parallel")]
    thread: Option<PoolThread>,
}

impl HeldPool {
    /// The pool of `requested` threads for the searches of `program`: no thread yet.
    pub(crate) fn new(requested: usize, program: &'static str) -> Self {
        HeldPool {
            requested,
            program,
            #[cfg(feature = "parallel")]
            thread: None,
        }
    }

    /// Where the next call runs, a call of the run whose diagnostic stream is `diag` (`None`: the
    /// command line's): on the pool thread, which starts here at the first call, where
    /// the pool has 2 or more threads of a count that `validate_threads` takes, the build is not
    /// WebAssembly and the thread starts; else in place, where the call's first search fails as it
    /// does without a held pool (as `with_run_pool` does where its pool cannot be built).
    pub(crate) fn handle(
        &mut self,
        diag: Option<std::sync::Arc<crate::ncbi_exception::MainDiag>>,
    ) -> PoolHandle {
        #[cfg(feature = "parallel")]
        if !cfg!(target_family = "wasm")
            && self.thread.is_none()
            && self.requested > 1
            && validate_threads(self.requested).is_ok()
        {
            self.thread = PoolThread::start(self.requested, self.program);
        }
        #[cfg(not(feature = "parallel"))]
        let _ = (self.requested, self.program);
        PoolHandle {
            diag,
            #[cfg(feature = "parallel")]
            jobs: self.thread.as_ref().and_then(|thread| thread.jobs.clone()),
            #[cfg(feature = "parallel")]
            forked: self.thread.as_ref().is_some_and(PoolThread::forked),
        }
    }

    /// Ends the pool thread and the pool's workers, and joins them, as dropping the pool does: for
    /// an owner that lives on after its last call.
    pub(crate) fn end(&mut self) {
        #[cfg(feature = "parallel")]
        {
            self.thread = None;
        }
    }
}

/// The stack of the pool thread: the work of a call that it runs (slot zero of the pool) ran on
/// the caller's thread before, whose stack is 8 MiB where the system gives its default (the main
/// thread and the threads of Linux and macOS); the pool's workers keep Rayon's.
#[cfg(feature = "parallel")]
const POOL_THREAD_STACK: usize = 8 << 20;

/// The pool thread of a `HeldPool` and the sending end of its calls.
#[cfg(feature = "parallel")]
struct PoolThread {
    /// `None` once the pool ends (`Drop`): its thread's loop of calls ends when the last
    /// sender is dropped.
    jobs: Option<std::sync::mpsc::Sender<HandedWork>>,
    thread: Option<std::thread::JoinHandle<()>>,
    /// The process that started the thread (`PoolThread::forked`).
    process: u32,
}

#[cfg(feature = "parallel")]
impl PoolThread {
    /// The pool thread, started: it waits for its first call, takes that call's diagnostic
    /// stream, builds the pool, whose workers start at the first search of its calls
    /// (`with_run_pool`), and serves the calls (`serve`) inside `with_run_pool`, until its pool
    /// ends. `None` where the thread does not start.
    fn start(requested: usize, program: &'static str) -> Option<PoolThread> {
        let (jobs, calls) = std::sync::mpsc::channel::<HandedWork>();
        let thread = std::thread::Builder::new()
            .stack_size(POOL_THREAD_STACK)
            .spawn(move || {
                #[cfg(test)]
                let _live = LiveThread::start();
                let Ok(first) = calls.recv() else {
                    return;
                };
                adopt_diag(None, &first.diag);
                with_run_pool(requested, program, || serve(first, &calls));
            })
            .ok()?;
        Some(PoolThread {
            jobs: Some(jobs),
            thread: Some(thread),
            process: crate::utils::process_id::process_id(),
        })
    }

    /// Whether this process is one forked from the process that started the thread: it has a copy
    /// of the pool's memory, but none of its threads.
    fn forked(&self) -> bool {
        self.process != crate::utils::process_id::process_id()
    }
}

#[cfg(feature = "parallel")]
impl Drop for PoolThread {
    fn drop(&mut self) {
        if self.forked() {
            // Nothing to end or to join here (`PoolThread::forked`). The handles are left as they
            // are: the channel's lock may have been copied while the pool thread held it, and the
            // thread's handle names a thread that this process does not have.
            std::mem::forget((self.jobs.take(), self.thread.take()));
            return;
        }
        // No call runs: `PoolHandle::run` returns after its call, and the handle's sender is
        // dropped with it. The loop of calls ends, `with_run_pool` joins the pool's workers, and
        // the thread returns.
        drop(self.jobs.take());
        if let Some(thread) = self.thread.take() {
            let _ = thread.join();
        }
    }
}

/// The test-only count of a running pool thread (`POOL_THREADS`).
#[cfg(all(test, feature = "parallel"))]
struct LiveThread;

#[cfg(all(test, feature = "parallel"))]
impl LiveThread {
    fn start() -> LiveThread {
        use std::sync::atomic::Ordering::SeqCst;
        POOL_THREADS[0].fetch_add(1, SeqCst);
        POOL_THREADS[1].fetch_add(1, SeqCst);
        LiveThread
    }
}

#[cfg(all(test, feature = "parallel"))]
impl Drop for LiveThread {
    fn drop(&mut self) {
        POOL_THREADS[1].fetch_sub(1, std::sync::atomic::Ordering::SeqCst);
    }
}

/// The pool thread's loop: the call `first`, whose diagnostic stream this thread took
/// (`PoolThread::start`), then each of `calls`, one after the other, with the pool's threads on the
/// call's stream, until the pool ends. Until the pool's workers all run, only this thread takes a
/// call's stream: a broadcast would wait for those that have not started. They start at the first
/// call that searches, on its stream (`start_waiting`); where one did not start, every search of
/// the later calls fails.
#[cfg(feature = "parallel")]
fn serve(first: HandedWork, calls: &std::sync::mpsc::Receiver<HandedWork>) {
    // SAFETY: each hand-off is received once and called once, here or below, before it is
    // dropped, right after its call (see `PoolHandle::run`).
    unsafe { first.call() };
    drop(first);
    for work in calls {
        // SAFETY: this loop runs inside `with_run_pool`, on the thread of the pool's slot zero:
        // the pool and the start of its threads live until it returns (`run_pool`).
        let pool = run_pool()
            .filter(|run| unsafe { run.threads.all_run() })
            .map(|run| unsafe { &*run.pool });
        adopt_diag(pool, &work.diag);
        // SAFETY: as `first`'s; `work` is dropped at the end of this iteration.
        unsafe { work.call() };
    }
}

/// Where one call of a `HeldPool` runs (`HeldPool::handle`): on its pool thread, or in place.
pub(crate) struct PoolHandle {
    /// The diagnostic stream of the call's run, which every thread that does its work posts to.
    diag: Option<std::sync::Arc<crate::ncbi_exception::MainDiag>>,
    #[cfg(feature = "parallel")]
    jobs: Option<std::sync::mpsc::Sender<HandedWork>>,
    /// Whether the pool thread runs in another process (`PoolThread::forked`).
    #[cfg(feature = "parallel")]
    forked: bool,
}

impl PoolHandle {
    // No NCBI counterpart (scheduling only; see `HeldPool`).
    /// Runs `work` where the handle says, and returns its value after it has ended: on the pool
    /// thread, where it searches on the held pool, while this thread waits; a panic of `work`
    /// resumes here, and the pool serves the next call. A call from inside a Rayon worker fails
    /// as a search's `with_search_pool` fails there, and one in a process forked from the pool's
    /// fails too, where it would wait forever for a thread that the process does not have.
    pub(crate) fn run<F, R>(self, work: F) -> Result<R>
    where
        F: FnOnce() -> R + Send,
        R: Send,
    {
        #[cfg(feature = "parallel")]
        if let Some(jobs) = self.jobs {
            ensure!(
                !self.forked,
                "the search started its threads before this process was forked: a forked process cannot go on with it"
            );
            ensure!(
                rayon::current_thread_index().is_none(),
                "cannot start a search from an already registered Rayon worker"
            );
            let mut work = Some(work);
            let mut ran = None;
            let mut body = || {
                let work = work.take().expect("one call per hand-off");
                ran = Some(std::panic::catch_unwind(std::panic::AssertUnwindSafe(work)));
            };
            let (done, ended) = std::sync::mpsc::channel::<()>();
            // SAFETY: `body` and what it borrows (`work`, `ran`, and what `work` borrows) stay
            // on this frame until `ended.recv()` below returns, which it does only when every
            // sender of `done` has been dropped. The one sender is moved into `handed`, which the
            // pool thread drops after its one `call` has returned (`serve`), or unrun (its loop
            // ended, or a failed `send` gives it back here). So no thread reaches `body` after
            // `recv` returns, and this thread touches neither `body` nor its captures while the
            // pool thread may call it. `body` catches the panic of `work`, so its call returns,
            // and the panic resumes on this thread. `body` is `Send` (`F` and `R` are).
            let handed = unsafe { HandedWork::new(&mut body, self.diag, done) };
            let _ = jobs.send(handed);
            // No value is ever sent: this returns once the hand-off has been dropped.
            let _ = ended.recv();
            return match ran {
                Some(Ok(value)) => Ok(value),
                Some(Err(panic)) => std::panic::resume_unwind(panic),
                None => anyhow::bail!("the thread pool of the search has ended"),
            };
        }
        let _run = crate::ncbi_exception::MainDiag::enter(self.diag);
        Ok(work())
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/prelim_stage.cpp:172-180; Run precedes Join.
// Erase only the lifetime of a call's work, which its caller hands to the pool thread
// (`PoolHandle::run`) and waits for, as `CallerCallback` does for slot zero's.
/// One call's work handed to the pool thread, with the call's diagnostic stream; dropping it
/// wakes the caller (`done`).
#[cfg(feature = "parallel")]
struct HandedWork {
    data: *mut (),
    invoke: unsafe fn(*mut ()),
    diag: Option<std::sync::Arc<crate::ncbi_exception::MainDiag>>,
    _done: std::sync::mpsc::Sender<()>,
}

// SAFETY: `data` points to a `Send` closure (`HandedWork::new`), which only the pool thread
// calls, while its caller waits without touching it.
#[cfg(feature = "parallel")]
unsafe impl Send for HandedWork {}

#[cfg(feature = "parallel")]
impl HandedWork {
    // SAFETY: `body` must stay live, untouched by its caller, until the hand-off is dropped.
    unsafe fn new<F: FnMut() + Send>(
        body: &mut F,
        diag: Option<std::sync::Arc<crate::ncbi_exception::MainDiag>>,
        done: std::sync::mpsc::Sender<()>,
    ) -> Self {
        unsafe fn invoke<F: FnMut()>(data: *mut ()) {
            // SAFETY: new stored this exact F, which its waiting caller keeps live.
            unsafe { (&mut *data.cast::<F>())() };
        }
        Self {
            data: std::ptr::from_mut(body).cast(),
            invoke: invoke::<F>,
            diag,
            _done: done,
        }
    }

    // SAFETY: call at most once, before the hand-off is dropped.
    unsafe fn call(&self) {
        unsafe { (self.invoke)(self.data) };
    }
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
