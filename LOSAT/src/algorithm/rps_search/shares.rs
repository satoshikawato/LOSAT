//! The rest of a query's search on a volume, once its words are found (the gapped stage and the
//! traceback), shared out over the profiles: what is done on one profile reads nothing that is
//! written for another (`prelim::RpsPrelim::gapped_score`, `traceback::RpsTraceback::trace_query`),
//! so the threads without work of their own take profiles of a query that another thread finishes.
//!
//! The thread that finishes a query offers the pool a share for each thread and works through the
//! first one itself. A share takes profiles while there are any, so the threads that come decide
//! how the work is split: with all threads busy the finishing thread does every profile, and the
//! shares it offered end without one. A thread that waits for the last profiles of its query may do
//! other shares meanwhile; it holds no `RpsProfileScratch` then, so there are never more of them
//! than threads.

use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::Mutex;

use anyhow::Result;

use crate::algorithm::blastn::interval_tree::BlastIntervalTree;
use crate::algorithm::pssm_search::gapalign::PssmGapScratch;
use crate::algorithm::pssm_search::redo1::smith_waterman::PssmSwScratch;
use crate::algorithm::pssm_search::rows::QueryPssm;
use crate::utils::threading::SearchPool;

/// The memory that the gapped stage and the traceback of a profile use, kept from profile to
/// profile.
pub(crate) struct RpsProfileScratch {
    pub(super) tree: BlastIntervalTree,
    pub(super) gap: PssmGapScratch,
    pub(super) pssm: QueryPssm,
    /// The frequency-ratio rows of the profile being redone, as the `.freq` file holds them
    /// (`TracebackProfile::freq_rows` reads the ratios from these bytes).
    pub(super) freq_bytes: Vec<u8>,
    /// The Smith-Waterman redo's memory (`-use_sw_tback`).
    pub(super) sw: PssmSwScratch,
}

impl Default for RpsProfileScratch {
    fn default() -> Self {
        Self {
            tree: BlastIntervalTree::new(0, 1, 0, 1),
            gap: PssmGapScratch::new(),
            pssm: QueryPssm::new(Vec::new()),
            freq_bytes: Vec::new(),
            sw: PssmSwScratch::new(),
        }
    }
}

/// Scratches handed out one to a thread: there are as many as threads held one at one time.
pub(crate) struct FreeList<T>(pub(super) Mutex<Vec<T>>);

impl<T: Default> FreeList<T> {
    pub(super) fn new() -> Self {
        Self(Mutex::new(Vec::new()))
    }

    /// A scratch of the list, or a new one; it goes back to the list when it is dropped.
    pub(super) fn hold(&self) -> Held<'_, T> {
        let free = self
            .0
            .lock()
            .unwrap_or_else(|poisoned| poisoned.into_inner())
            .pop();
        Held {
            list: self,
            scratch: Some(free.unwrap_or_default()),
        }
    }
}

/// A scratch of `FreeList`, held until it is dropped.
pub(super) struct Held<'a, T> {
    list: &'a FreeList<T>,
    scratch: Option<T>,
}

impl<T> Held<'_, T> {
    pub(super) fn scratch(&mut self) -> &mut T {
        self.scratch.as_mut().expect("held until drop")
    }
}

impl<T> Drop for Held<'_, T> {
    fn drop(&mut self) {
        let mut free = self
            .list
            .0
            .lock()
            .unwrap_or_else(|poisoned| poisoned.into_inner());
        free.extend(self.scratch.take());
    }
}

/// The threads that share out a query's profiles, and their scratches.
#[derive(Clone, Copy)]
pub(crate) struct ProfileShares<'a> {
    pub(super) pool: &'a SearchPool<'a>,
    pub(super) free: &'a FreeList<RpsProfileScratch>,
}

impl ProfileShares<'_> {
    // No NCBI counterpart: scheduling only. NCBI does the profiles one after the other.
    /// The results of `run` for `0..count`, in that order, or the first error in that order. The
    /// numbers are taken in the order too, and none after an error, so every one before the first
    /// error has been done. Once the search's caller asked to stop, no result more is made: those
    /// that are there are a part, with holes on several threads, which the search's end drops.
    pub(super) fn each<T: Send>(
        &self,
        count: usize,
        run: impl Fn(&mut RpsProfileScratch, usize) -> Result<T> + Sync,
    ) -> Result<Vec<T>> {
        let stop = self.pool.stop();
        let next = AtomicUsize::new(0);
        let share = || {
            let mut done: Vec<(usize, Result<T>)> = Vec::new();
            let mut held = None;
            loop {
                let index = next.fetch_add(1, Ordering::Relaxed);
                if index >= count || stop.asked() {
                    return done;
                }
                let held = held.get_or_insert_with(|| self.free.hold());
                let result = run(held.scratch(), index);
                if result.is_err() {
                    next.store(count, Ordering::Relaxed);
                }
                done.push((index, result));
            }
        };
        #[cfg(all(
            feature = "parallel",
            any(not(target_arch = "wasm32"), feature = "wasm-threads")
        ))]
        {
            let threads = self.pool.threads().min(count);
            if self.pool.enabled() && threads > 1 {
                use rayon::prelude::*;
                let mut done: Vec<(usize, Result<T>)> = self.pool.install(|| {
                    let shares = (0..threads).into_par_iter().with_max_len(1);
                    shares.flat_map_iter(|_| share()).collect()
                });
                done.sort_unstable_by_key(|&(index, _)| index);
                return done.into_iter().map(|(_, result)| result).collect();
            }
        }
        // Without a pool the caller's thread does every profile.
        share().into_iter().map(|(_, result)| result).collect()
    }
}

#[cfg(test)]
#[path = "shares_tests.rs"]
mod tests;
