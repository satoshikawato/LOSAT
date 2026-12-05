//! No NCBI counterpart (scheduling only): a run-scoped board of active BLASTX composition-redo
//! flows (`LOSAT_X_BXREDOFLOW`, `kappa_batch.rs`).
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_kappa.c:3448-3451,3499-3502
//! NCBI redoes matches per thread inside `Blast_RedoAlignmentCore_MT`. LOSAT's composition-redo
//! flow evaluates independent matches ahead (`x_speculate_match`) in a look-ahead ring
//! (`utils::xahead::Ahead`) while the batch owner walks matches in stream order.
//!
//! # Why
//!
//! Spawning `threads - 1` monolithic `while !finished` helper tasks per batch held pool threads
//! inside the first batch's redo until every match of that batch was claimed:
//! 1. Later query batches spawned by `scan_end` (`native.rs`, `x_flow`) could not start on those
//!    threads until the first batch drained.
//! 2. When a batch's look-ahead ring filled up or only one long match remained on a helper, other
//!    helpers and the waiting owner slept in `x_idle` while other batches still had open matches.
//! 3. Helpers drained batches in arrival order rather than balancing across active batches,
//!    leaving the heaviest batch alone at the end.
//!
//! # How
//!
//! Each active `kappa_redo_batch` registers its look-ahead ring on the run's `XRedoBoard` and
//! leaves its closure lifetime bounded by `XRedoGuard` (exact same lifetime proof as
//! `utils::xitems::XSet` / `XOwned`):
//! - Each helper job keeps claiming open matches across all active batches on the board (re-picking
//!   the open batch with the most remaining unclaimed matches and re-checking `starting_batches`
//!   before every match) and returns to Rayon as soon as nothing is open or a batch is waiting to
//!   start.
//! - While `x_flow` has a newly spawned batch waiting to start (`starting_batches > 0`), helper
//!   jobs exit immediately without re-spawning so pool threads pick up the waiting batch first;
//!   when the waiting batch starts, it decrements `starting_batches` and wakes helpers.
//! - When a batch owner waits in `Ahead::take_or` with nothing left to claim in its own ring, it
//!   calls `XRedoBoard::run_one(Some(&my_set))` to evaluate one match of another active batch
//!   instead of sleeping (and never calls `rayon::yield_now`, avoiding nested batch execution).
//! - Per-thread `KappaState` scratch workers are kept in thread-indexed slots on the run-scoped
//!   board (`seed_thread_worker`, `take_worker`) and rebound to whichever batch that thread
//!   evaluates next (`KappaState::x_rebind`), bounding grown `GapAlignScratch` and `SwMatchScratch`
//!   instances across all concurrent batches to at most one per pool thread without migrating
//!   workers across threads or glibc arenas.

use crate::algorithm::blastx::kappa::{KappaState, XKappaTemplate};
use crate::utils::xahead::Ahead;
use std::any::Any;
use std::marker::PhantomData;
use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};
use std::sync::{Arc, Condvar, Mutex, OnceLock};

/// Lock-free progress queries of a look-ahead ring registered on `XRedoBoard`.
pub(crate) trait XRedoQueue: Send + Sync {
    /// Whether an announced match has not yet been claimed.
    fn has_open(&self) -> bool {
        self.open_count() > 0
    }
    /// Number of announced matches not yet claimed.
    fn open_count(&self) -> usize;
    /// Total matches of the batch not yet claimed.
    fn remaining(&self) -> usize;
}

impl<R: Send> XRedoQueue for Ahead<R> {
    fn open_count(&self) -> usize {
        Ahead::open_count(self)
    }

    fn remaining(&self) -> usize {
        Ahead::remaining(self)
    }
}

type StepFn<'a> = dyn Fn() -> bool + Sync + 'a;

/// One active `kappa_redo_batch` registered on `XRedoBoard`.
pub(crate) struct XRedoSet {
    queue: Arc<dyn XRedoQueue>,
    step: *const StepFn<'static>,
    closing: AtomicBool,
    active: Mutex<usize>,
    all_done: Condvar,
    panic: Mutex<Option<Box<dyn Any + Send>>>,
}

// SAFETY: `step` is a `Sync` closure called only while `active` holds a count acquired before
// `closing` is set; `XRedoGuard::drop` sets `closing` under `active` and blocks until `active`
// returns to 0 before the owner's stack frame can return or unwind.
unsafe impl Send for XRedoSet {}
unsafe impl Sync for XRedoSet {}

struct XRedoActive<'a>(&'a XRedoSet);

impl Drop for XRedoActive<'_> {
    fn drop(&mut self) {
        let mut active = self.0.active.lock().unwrap_or_else(|e| e.into_inner());
        *active -= 1;
        if *active == 0 && self.0.closing.load(Ordering::Acquire) {
            self.0.all_done.notify_all();
        }
    }
}

impl XRedoSet {
    fn try_enter(&self) -> Option<XRedoActive<'_>> {
        let mut active = self.active.lock().unwrap_or_else(|e| e.into_inner());
        if self.closing.load(Ordering::Acquire) {
            return None;
        }
        *active += 1;
        Some(XRedoActive(self))
    }

    /// Runs one step of this batch if it is still open; catches any panic for the owner.
    fn try_step(&self) -> bool {
        let Some(_active) = self.try_enter() else {
            return false;
        };
        match std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
            // SAFETY: `_active` keeps `XRedoGuard::drop` from returning until this call ends.
            unsafe { (*self.step)() }
        })) {
            Ok(ran) => ran,
            Err(payload) => {
                // Close this set immediately so `run_one` never re-selects a panicking closure
                // (even if the panic occurred before `claim()` advanced the cursor).
                self.closing.store(true, Ordering::Release);
                self.panic
                    .lock()
                    .unwrap_or_else(|e| e.into_inner())
                    .get_or_insert(payload);
                false
            }
        }
    }
}

/// Owner's lifetime guard for a registered `XRedoSet`.
pub(crate) struct XRedoGuard<'a> {
    board: Arc<XRedoBoard>,
    set: Arc<XRedoSet>,
    _step: PhantomData<&'a StepFn<'a>>,
}

impl XRedoGuard<'_> {
    /// The registered set handle (passed as `exclude` to `XRedoBoard::run_one`).
    pub(crate) fn set(&self) -> &Arc<XRedoSet> {
        &self.set
    }

    /// Deregisters the set, waits for every active helper step to finish, and returns the first
    /// helper panic (if any).
    pub(crate) fn finish(self) -> Option<Box<dyn Any + Send>> {
        let set = Arc::clone(&self.set);
        drop(self);
        let panic = set.panic.lock().unwrap_or_else(|e| e.into_inner()).take();
        panic
    }
}

impl Drop for XRedoGuard<'_> {
    fn drop(&mut self) {
        {
            let mut sets = self.board.sets.lock().unwrap_or_else(|e| e.into_inner());
            sets.retain(|entry| !Arc::ptr_eq(entry, &self.set));
        }
        self.board.registered.fetch_sub(1, Ordering::Release);
        let mut active = self.set.active.lock().unwrap_or_else(|e| e.into_inner());
        self.set.closing.store(true, Ordering::Release);
        while *active > 0 {
            active = self
                .set
                .all_done
                .wait(active)
                .unwrap_or_else(|e| e.into_inner());
        }
    }
}

/// Cache-line-padded per-thread worker slot so each pool thread reuses its own `KappaState`
/// scratch without contending on a shared pool mutex or migrating allocations across glibc arenas.
#[repr(align(128))]
struct PaddedWorkerSlot(Mutex<Option<super::XKappaWorker>>);

/// RAII guard borrowing a run-scoped `XKappaWorker` from `XRedoBoard` for one match evaluation.
pub(super) struct XBoardWorker<'a> {
    board: &'a XRedoBoard,
    slot: Option<usize>,
    worker: Option<super::XKappaWorker>,
}

impl XBoardWorker<'_> {
    pub(super) fn as_mut(&mut self) -> &mut KappaState {
        &mut self
            .worker
            .as_mut()
            .expect("pooled redo worker present until drop")
            .0
    }
}

impl Drop for XBoardWorker<'_> {
    fn drop(&mut self) {
        if let Some(mut worker) = self.worker.take() {
            if !std::thread::panicking() {
                worker.0.x_set_matrix(None);
                if let Some(tid) = self.slot {
                    if let Some(slot) = self.board.thread_workers.get().and_then(|s| s.get(tid)) {
                        let mut guard = PaddedWorkerSlot::lock(slot);
                        if guard.is_none() {
                            *guard = Some(worker);
                            return;
                        }
                    }
                }
                self.board
                    .fallback_workers
                    .lock()
                    .unwrap_or_else(|e| e.into_inner())
                    .push(worker);
            }
        }
    }
}

/// Guard held between `x_flow::spawn_search` and the start of the spawned batch task so redo
/// helpers yield the pool to waiting batches first.
pub(crate) struct XStartingBatch(Arc<XRedoBoard>);

impl Drop for XStartingBatch {
    fn drop(&mut self) {
        if self.0.starting_batches.fetch_sub(1, Ordering::SeqCst) == 1 {
            self.0.spawn_helper();
        }
    }
}

/// Run-scoped board of active BLASTX composition-redo flows.
#[derive(Default)]
pub(crate) struct XRedoBoard {
    sets: Mutex<Vec<Arc<XRedoSet>>>,
    thread_workers: OnceLock<Box<[PaddedWorkerSlot]>>,
    fallback_workers: Mutex<Vec<super::XKappaWorker>>,
    registered: AtomicUsize,
    helpers: helper_spawn::XHelperCounts,
    starting_batches: AtomicUsize,
}

impl PaddedWorkerSlot {
    #[inline]
    fn lock(&self) -> std::sync::MutexGuard<'_, Option<super::XKappaWorker>> {
        self.0.lock().unwrap_or_else(|e| e.into_inner())
    }
}

impl XRedoBoard {
    pub(crate) fn new() -> Self {
        Self::default()
    }

    fn thread_slots(&self) -> &[PaddedWorkerSlot] {
        self.thread_workers.get_or_init(|| {
            (0..rayon::current_num_threads())
                .map(|_| PaddedWorkerSlot(Mutex::new(None)))
                .collect::<Vec<_>>()
                .into_boxed_slice()
        })
    }

    #[inline]
    fn current_thread_slot(&self) -> Option<(usize, &PaddedWorkerSlot)> {
        let tid = rayon::current_thread_index()?;
        let slot = self.thread_slots().get(tid)?;
        Some((tid, slot))
    }

    #[inline]
    fn rebind_or_build(
        existing: Option<super::XKappaWorker>,
        template: &XKappaTemplate,
    ) -> super::XKappaWorker {
        match existing {
            Some(mut worker) => {
                worker.0.x_rebind(template);
                worker
            }
            None => super::XKappaWorker(Box::new(template.build())),
        }
    }

    /// Moves the batch owner's already-initialized `KappaState` into the current pool thread's
    /// slot if that slot is still empty (otherwise drops `state` immediately so it does not sit
    /// unused alongside the thread's already-grown worker).
    pub(super) fn seed_thread_worker(&self, mut state: KappaState) {
        if let Some((_, slot)) = self.current_thread_slot() {
            let mut guard = slot.lock();
            if guard.is_none() {
                state.x_set_matrix(None);
                *guard = Some(super::XKappaWorker(Box::new(state)));
            }
        }
    }

    /// Borrows this thread's pooled `XKappaWorker` from the run-scoped board, rebinding it to
    /// `template` (or building one on first use), and returns it to the same thread's slot on drop.
    pub(super) fn take_worker(&self, template: &XKappaTemplate) -> XBoardWorker<'_> {
        let (slot, existing) = if let Some((tid, slot)) = self.current_thread_slot() {
            (Some(tid), slot.lock().take())
        } else {
            let popped = self
                .fallback_workers
                .lock()
                .unwrap_or_else(|e| e.into_inner())
                .pop();
            (None, popped)
        };
        XBoardWorker {
            board: self,
            slot,
            worker: Some(Self::rebind_or_build(existing, template)),
        }
    }

    /// No NCBI counterpart (memory only): at the end of a batch's redo, the pooled workers still
    /// bound to that batch drop its query information (`template`), so it is freed with the
    /// batch as when each batch had its own workers; a later batch rebinds them.
    pub(super) fn x_release_batch(&self, template: &XKappaTemplate) {
        for slot in self
            .thread_workers
            .get()
            .into_iter()
            .flat_map(|slots| slots.iter())
        {
            if let Some(worker) = slot.lock().as_mut() {
                worker.0.x_release_infos(template);
            }
        }
        for worker in self
            .fallback_workers
            .lock()
            .unwrap_or_else(|e| e.into_inner())
            .iter_mut()
        {
            worker.0.x_release_infos(template);
        }
    }

    /// Marks one spawned query batch as waiting to start on the pool (`x_flow::spawn_search`).
    pub(crate) fn begin_starting_batch(self: &Arc<Self>) -> XStartingBatch {
        self.starting_batches.fetch_add(1, Ordering::SeqCst);
        XStartingBatch(Arc::clone(self))
    }

    /// Registers an active redo flow on the board until the returned `XRedoGuard` drops.
    ///
    /// Callers must let the returned `XRedoGuard` drop (never `mem::forget` it), just as with
    /// `utils::xitems::XSet`, so `step` is never invoked after its stack frame exits.
    pub(crate) fn register<'a>(
        self: &Arc<Self>,
        queue: Arc<dyn XRedoQueue>,
        step: &'a StepFn<'a>,
    ) -> XRedoGuard<'a> {
        // SAFETY: `XRedoGuard::drop` sets `closing` and waits for `active == 0` before the caller's
        // frame can exit or unwind, so `step` is never dereferenced past its lifetime.
        let step: *const StepFn<'static> = unsafe { std::mem::transmute(step) };
        let set = Arc::new(XRedoSet {
            queue,
            step,
            closing: AtomicBool::new(false),
            active: Mutex::new(0),
            all_done: Condvar::new(),
            panic: Mutex::new(None),
        });
        self.sets
            .lock()
            .unwrap_or_else(|e| e.into_inner())
            .push(Arc::clone(&set));
        self.registered.fetch_add(1, Ordering::Release);
        XRedoGuard {
            board: Arc::clone(self),
            set,
            _step: PhantomData,
        }
    }

    /// Claims and evaluates one match from the active batch (excluding `exclude`) with the most
    /// remaining unclaimed matches. Returns `true` if a match ran.
    pub(crate) fn run_one(&self, exclude: Option<&Arc<XRedoSet>>) -> bool {
        let min_sets = usize::from(exclude.is_some()) + 1;
        if self.registered.load(Ordering::Acquire) < min_sets {
            return false;
        }
        loop {
            let best = {
                let sets = self.sets.lock().unwrap_or_else(|e| e.into_inner());
                sets.iter()
                    .filter(|set| {
                        !exclude.is_some_and(|ex| Arc::ptr_eq(ex, set))
                            && !set.closing.load(Ordering::Acquire)
                            && set.queue.has_open()
                    })
                    .max_by_key(|set| set.queue.remaining())
                    .cloned()
            };
            let Some(set) = best else {
                return false;
            };
            if set.try_step() {
                return true;
            }
        }
    }
}

#[cfg(not(all(target_arch = "wasm32", not(feature = "wasm-threads"))))]
mod helper_spawn {
    use super::XRedoBoard;
    use std::sync::atomic::{AtomicUsize, Ordering};
    use std::sync::Arc;

    #[derive(Default)]
    pub(super) struct XHelperCounts {
        pub(super) queued: AtomicUsize,
        pub(super) running: AtomicUsize,
    }

    impl XRedoBoard {
        fn has_any_open(&self) -> bool {
            self.sets
                .lock()
                .unwrap_or_else(|e| e.into_inner())
                .iter()
                .any(|set| !set.closing.load(Ordering::Acquire) && set.queue.has_open())
        }

        fn run_helper(self: &Arc<Self>) {
            struct RunningGuard<'a>(&'a XRedoBoard);
            impl Drop for RunningGuard<'_> {
                fn drop(&mut self) {
                    self.0.helpers.running.fetch_sub(1, Ordering::SeqCst);
                }
            }
            self.helpers.running.fetch_add(1, Ordering::SeqCst);
            let guard = RunningGuard(self);
            self.helpers.queued.fetch_sub(1, Ordering::SeqCst);
            while self.starting_batches.load(Ordering::SeqCst) == 0 && self.run_one(None) {}
            drop(guard);
            // Pairs with the fence in `spawn_helpers`: either the announcer sees this job gone
            // and queues another, or this job sees the index it announced.
            std::sync::atomic::fence(Ordering::SeqCst);
            if self.starting_batches.load(Ordering::SeqCst) == 0 && self.has_any_open() {
                self.spawn_helper();
            }
        }

        /// Ensures helper jobs are queued on the current Rayon pool (up to the lesser of open
        /// matches and `threads - 1`) while open matches exist and no spawned batch is waiting to
        /// start.
        pub(super) fn spawn_helpers(board: &Arc<XRedoBoard>) {
            // The announcer's store of a new index (`Ahead::x_announce_while`, Release) comes
            // before the loads of the helper counts below; with the fence in `run_helper` either
            // side sees the other's write (store-buffer pattern). The fence stays on this path so
            // the other users of `Ahead` keep a plain store per index.
            std::sync::atomic::fence(Ordering::SeqCst);
            if rayon::current_thread_index().is_none()
                || board.starting_batches.load(Ordering::SeqCst) > 0
            {
                return;
            }
            let max_helpers = rayon::current_num_threads().saturating_sub(1);
            if max_helpers == 0
                || board.helpers.queued.load(Ordering::SeqCst)
                    + board.helpers.running.load(Ordering::SeqCst)
                    >= max_helpers
            {
                return;
            }
            let total_open: usize = board
                .sets
                .lock()
                .unwrap_or_else(|e| e.into_inner())
                .iter()
                .filter(|set| !set.closing.load(Ordering::Acquire))
                .map(|set| set.queue.open_count())
                .sum();
            let want = total_open.min(max_helpers);
            if want == 0 {
                return;
            }
            let mut spawned = false;
            loop {
                let queued = board.helpers.queued.load(Ordering::SeqCst);
                let running = board.helpers.running.load(Ordering::SeqCst);
                if queued + running >= want || board.starting_batches.load(Ordering::SeqCst) > 0 {
                    break;
                }
                if board
                    .helpers
                    .queued
                    .compare_exchange(queued, queued + 1, Ordering::SeqCst, Ordering::SeqCst)
                    .is_err()
                {
                    continue;
                }
                let next = Arc::clone(board);
                rayon::spawn(move || {
                    next.run_helper();
                });
                spawned = true;
            }
            if spawned {
                crate::utils::threading::x_flow_wake();
            }
        }
    }
}

#[cfg(all(target_arch = "wasm32", not(feature = "wasm-threads")))]
mod helper_spawn {
    use super::XRedoBoard;
    use std::sync::Arc;

    #[derive(Default)]
    pub(super) struct XHelperCounts;

    impl XRedoBoard {
        /// No-op on single-threaded `wasm32` targets without `wasm-threads`.
        pub(super) fn spawn_helpers(b: &Arc<XRedoBoard>) {
            let _ = &b.helpers;
        }
    }
}

impl XRedoBoard {
    /// Ensures helper jobs are queued on the current Rayon pool while open matches exist and no
    /// spawned batch is waiting to start (no-op on single-threaded `wasm32` targets).
    pub(crate) fn spawn_helper(self: &Arc<Self>) {
        Self::spawn_helpers(self);
    }
}

#[cfg(all(test, not(target_arch = "wasm32")))]
#[path = "x_redo_board_tests.rs"]
mod tests;
