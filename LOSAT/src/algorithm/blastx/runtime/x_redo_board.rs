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
//! The run's board is the generic look-ahead board (`utils::xahead_board::XAheadBoard`, whose
//! module doc says how its helpers claim, leave and re-spawn), with a `KappaState` worker in each
//! pool thread's slot. This file adds the composition redo's layer on top:
//! - Each active `kappa_redo_batch` registers its look-ahead ring and a step (claim one match,
//!   evaluate it with this thread's worker) on the board, offers helpers when it opened new
//!   matches, and, waiting in `Ahead::take_or` with nothing left to claim in its own ring, runs one
//!   match of another batch (`XRedoBoard::run_one(Some(&my_set))`).
//! - While `x_flow` has a newly spawned batch waiting to start (`XStartingBatch`, a hold on the
//!   board's helpers), helper jobs exit immediately without re-spawning so pool threads pick up the
//!   waiting batch first; when the waiting batch starts, it drops the hold and wakes helpers.
//! - Per-thread `KappaState` scratch workers are kept in the board's thread-indexed slots
//!   (`seed_thread_worker`, `take_worker`) and rebound to whichever batch that thread evaluates
//!   next (`KappaState::x_rebind`), bounding grown `GapAlignScratch` and `SwMatchScratch` instances
//!   across all concurrent batches to at most one per pool thread without migrating workers across
//!   threads or glibc arenas; at a batch's end they let go of its query information
//!   (`x_release_batch`).

use crate::algorithm::blastx::kappa::{KappaState, XKappaTemplate};
use crate::utils::xahead_board::{XAheadBoard, XHelperHold, XSlotted};
use std::sync::Arc;

/// Run-scoped board of active BLASTX composition-redo flows: the look-ahead board with a
/// `KappaState` worker per pool thread.
pub(in crate::algorithm::blastx) type XRedoBoard = XAheadBoard<super::XKappaWorker>;

/// Guard held between `x_flow::spawn_search` and the start of the spawned batch task so redo
/// helpers yield the pool to waiting batches first.
pub(in crate::algorithm::blastx) type XStartingBatch = XHelperHold<super::XKappaWorker>;

/// RAII guard borrowing a run-scoped `XKappaWorker` from `XRedoBoard` for one match evaluation.
pub(super) struct XBoardWorker<'a>(XSlotted<'a, super::XKappaWorker>);

impl XBoardWorker<'_> {
    pub(super) fn as_mut(&mut self) -> &mut KappaState {
        &mut self.0.get_mut().0
    }
}

impl Drop for XBoardWorker<'_> {
    fn drop(&mut self) {
        // The worker leaves its matrix before it goes back to its slot (`XSlotted`'s drop, after
        // this), not when the thread unwinds.
        if !std::thread::panicking() {
            self.0.get_mut().0.x_set_matrix(None);
        }
    }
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
        None => super::XKappaWorker(template.build()),
    }
}

impl XRedoBoard {
    /// Moves the batch owner's already-initialized `KappaState` into the current pool thread's
    /// slot if that slot is still empty (otherwise drops `state` immediately so it does not sit
    /// unused alongside the thread's already-grown worker).
    pub(super) fn seed_thread_worker(&self, mut state: Box<KappaState>) {
        self.x_seed_slot(|| {
            state.x_set_matrix(None);
            super::XKappaWorker(state)
        });
    }

    /// Borrows this thread's pooled `XKappaWorker` from the run-scoped board, rebinding it to
    /// `template` (or building one on first use), and returns it to the same thread's slot on drop.
    pub(super) fn take_worker(&self, template: &XKappaTemplate) -> XBoardWorker<'_> {
        XBoardWorker(self.x_take_slot(|existing| rebind_or_build(existing, template)))
    }

    /// No NCBI counterpart (memory only): at the end of a batch's redo, the pooled workers still
    /// bound to that batch drop its query information (`template`), so it is freed with the
    /// batch as when each batch had its own workers; a later batch rebinds them.
    pub(super) fn x_release_batch(&self, template: &XKappaTemplate) {
        self.x_each_slot(|worker| worker.0.x_release_infos(template));
    }

    /// Marks one spawned query batch as waiting to start on the pool (`x_flow::spawn_search`).
    pub(in crate::algorithm::blastx) fn begin_starting_batch(self: &Arc<Self>) -> XStartingBatch {
        self.x_hold()
    }
}

#[cfg(all(test, not(target_arch = "wasm32")))]
#[path = "x_redo_board_tests.rs"]
mod tests;
