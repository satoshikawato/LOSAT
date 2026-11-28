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
//! - Each helper job claims and evaluates at most one match across all active batches on the board
//!   (picking the open batch with the most remaining unclaimed matches) and then returns to Rayon.
//! - While `x_flow` has a newly spawned batch waiting to start (`starting_batches > 0`), helper
//!   jobs exit immediately without re-spawning so pool threads pick up the waiting batch first;
//!   when the waiting batch starts, it decrements `starting_batches` and wakes helpers.
//! - When a batch owner waits in `Ahead::take_or` with nothing left to claim in its own ring, it
//!   calls `XRedoBoard::run_one(Some(&my_set))` to evaluate one match of another active batch
//!   instead of sleeping (and never calls `rayon::yield_now`, avoiding nested batch execution).

use crate::utils::xahead::Ahead;
use std::any::Any;
use std::marker::PhantomData;
use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};
use std::sync::{Arc, Condvar, Mutex};

/// Lock-free progress queries of a look-ahead ring registered on `XRedoBoard`.
pub(crate) trait XRedoQueue: Send + Sync {
    /// Whether an announced match has not yet been claimed.
    fn has_open(&self) -> bool;
    /// Total matches of the batch not yet claimed.
    fn remaining(&self) -> usize;
}

impl<R: Send> XRedoQueue for Ahead<R> {
    fn has_open(&self) -> bool {
        Ahead::has_open(self)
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
    #[cfg_attr(
        all(target_arch = "wasm32", not(feature = "wasm-threads")),
        expect(
            dead_code,
            reason = "helper jobs spawn only on native and wasm-threads"
        )
    )]
    queued: AtomicBool,
    starting_batches: AtomicUsize,
}

impl XRedoBoard {
    pub(crate) fn new() -> Self {
        Self::default()
    }

    /// Marks one spawned query batch as waiting to start on the pool (`x_flow::spawn_search`).
    pub(crate) fn begin_starting_batch(self: &Arc<Self>) -> XStartingBatch {
        self.starting_batches.fetch_add(1, Ordering::SeqCst);
        XStartingBatch(Arc::clone(self))
    }

    /// Registers an active redo flow on the board until the returned `XRedoGuard` drops.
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
        XRedoGuard {
            board: Arc::clone(self),
            set,
            _step: PhantomData,
        }
    }

    /// Whether any registered batch currently has an open match to claim.
    #[cfg(any(not(target_arch = "wasm32"), feature = "wasm-threads"))]
    fn any_open(&self) -> bool {
        self.sets
            .lock()
            .unwrap_or_else(|e| e.into_inner())
            .iter()
            .any(|set| !set.closing.load(Ordering::Acquire) && set.queue.has_open())
    }

    /// Claims and evaluates one match from the active batch (excluding `exclude`) with the most
    /// remaining unclaimed matches. Returns `true` if a match ran.
    pub(crate) fn run_one(&self, exclude: Option<&Arc<XRedoSet>>) -> bool {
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

    /// Ensures one helper job is queued on the current Rayon pool while open matches exist and no
    /// spawned batch is waiting to start.
    pub(crate) fn spawn_helper(self: &Arc<Self>) {
        #[cfg(any(not(target_arch = "wasm32"), feature = "wasm-threads"))]
        {
            if rayon::current_thread_index().is_none()
                || self.starting_batches.load(Ordering::SeqCst) > 0
                || !self.any_open()
                || self.queued.swap(true, Ordering::SeqCst)
            {
                return;
            }
            let board = Arc::clone(self);
            rayon::spawn(move || {
                board.queued.store(false, Ordering::SeqCst);
                if board.starting_batches.load(Ordering::SeqCst) > 0 {
                    return;
                }
                board.spawn_helper();
                if board.run_one(None) && board.starting_batches.load(Ordering::SeqCst) == 0 {
                    board.spawn_helper();
                }
            });
        }
    }
}

#[cfg(all(test, not(target_arch = "wasm32")))]
#[path = "x_redo_board_tests.rs"]
mod tests;
