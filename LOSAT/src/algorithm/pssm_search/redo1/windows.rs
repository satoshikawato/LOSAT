//! psiblast's redo of a query's matches in windows on the search's pool (`PssmRedo1::run`), with
//! the output of the one-thread loop at every thread count.
//!
//! The one-thread loop takes the matches of a query's preliminary hit list in order: a match
//! whose list has no HSPs is skipped; the early termination test (`early_termination`, on every
//! heap) ends a match; any other match is redone (its subject read, then `RedoMatch::redo_match`
//! on the run's PSSM), which gives a list, none, or an error that ends the redo; a list goes into
//! the query's heap where `would_insert` says so. Here the matches go in windows: a window's
//! matches are redone as jobs of one match each (`WindowJobs::compute`: on the pool, one
//! `RedoRun` per task, the largest subjects first, with `x_redo_par`'s `x_lpt_order` and
//! `x_compute_window_lpt`; without the pool, on the calling thread's run, in order), and then the
//! calling thread replays the window in the loop's order (`replay`). Why the output is the loop's:
//! - The early termination test. A heap's `ecutoff` is fixed, `n` only grows, and a heap filled
//!   to its cutoff stays so (`x_redo_par`'s header): for a match's fixed best e-value the test is
//!   monotone over the replay. A match whose test is true at a window's start is not computed,
//!   and the replay skips it (asserted). A window of query q changes no heap but q's, and only by
//!   `would_insert`/`insert`: before the first of them the heaps are those of the window's start,
//!   where the test was false; after it the replay runs the test again and drops the result of a
//!   match that it ends, an error included.
//! - The first error. The replay reads the results in the loop's order and returns the first
//!   error of a match that the test does not end; it reads nothing after it.
//! - The PSSM that a match finds. NCBI's thread-local copy holds the matrix of the last
//!   adjustment. `pssm_composition_based_stats` sets every cell of the query's rows from the
//!   search's start matrix and the subject's probabilities, and reads none of the old cells (the
//!   rows past the query of a `-query_loc` round are never adjusted: they stay the search's PSSM
//!   in every copy). So a matrix is the probabilities of the last adjustment that succeeded
//!   (`MatrixOf`; `None`: the search's PSSM). A match reads the matrix it found only where it
//!   redoes an alignment before an adjustment of its own succeeds (its first one failed: the
//!   query or the subject's range has no true amino acid); `RedoRun::read_found` says so. The
//!   replay keeps the loop's matrix (`carried`); a match that read another matrix is redone again
//!   on the calling thread on the loop's (`WindowJobs::redo_on`), and the replay takes that redo.
//!   The matrix a match leaves is that of its last adjustment, or the one it found where none
//!   succeeded.
//! - What else a match leaves. Its subject read (`XRedoSubjects::read`) marks only a subject with
//!   letters that NCBI counts again, a mark read for the subjects of the final lists, which every
//!   such subject has whether or not it is read twice; the gap scratch carries no value from one
//!   match to the next; `redone` (`RedoneHeaps`) reads the heaps only.
//!
//! The windows. A window holds at most `1 + 64 x (threads - 1)` computed matches, and at most a
//! cap of matches at risk (computed while the test may end them at their replay: `may_be_ended`):
//! `threads` at first, grown by a window's matches at risk after a window that dropped none, and
//! `threads` again after one that dropped a result (`x_redo_par`'s rule). At one thread a window
//! computes one match, which its replay never drops, on the calling thread's run in the loop's
//! order, so the run holds the loop's matrix: the loop's work, no match redone twice. Memory: a
//! PSSM copy and a gap scratch per task of a window and one for the calling thread, and a window's
//! results.

use anyhow::Result;

use super::{early_termination, PssmRedo1, RedoRun};
use crate::algorithm::blastp::gapalign::BlastpPreliminaryHsp;
use crate::algorithm::blastp::hsp::{BlastCompoHeap, BlastpHspList, COMPO_HEAP_EVALUE_STRETCH};
use crate::core::blast_util::BLASTAA_SIZE;
use crate::core::composition_adjustment::compo_scale::{pssm_composition_based_stats, XDropRedo};
use crate::utils::threading::SearchPool;

/// A match of a query's preliminary hit list: its subject's OID, its best e-value and its HSPs.
pub(super) type Match = (u32, f64, Vec<BlastpPreliminaryHsp>);

/// The redo of a match: its list with the list's best score and e-value, `None` when no HSP
/// passes.
pub(super) type Redone = Option<(BlastpHspList, i32, f64)>;

/// A matrix of the redo, as the subject probabilities of the adjustment that made it
/// (`pssm_composition_based_stats`); `None` is the search's PSSM.
pub(super) type MatrixOf = Option<[f64; BLASTAA_SIZE]>;

// No NCBI counterpart: the size of a window decides only which matches are computed together; it
// changes no value NCBI computes.
/// The computed matches of a window per thread past the first (blastp's windows take as many
/// jobs, `x_redo_par`'s `X_WINDOW_JOBS_PER_THREAD`).
const WINDOW_MATCHES_PER_THREAD: usize = 64;

/// The redo of one match as a job made it.
pub(super) struct Computed {
    pub(super) redone: Result<Redone>,
    /// The matrix the match found.
    pub(super) found: MatrixOf,
    /// Whether an alignment of the match read it (`RedoRun::read_found`).
    pub(super) read_found: bool,
    /// The matrix of the match's last adjustment, `None` where none succeeded.
    pub(super) adjusted: MatrixOf,
}

/// The bounds of a query's windows: the matches a window computes, and its matches at risk at
/// first.
#[derive(Clone, Copy, Debug)]
pub(super) struct WindowLimits {
    pub(super) jobs: usize,
    pub(super) at_risk_jobs: usize,
}

impl WindowLimits {
    /// The windows of a redo at `threads` threads: one computed match at one thread.
    pub(super) fn of_threads(threads: usize) -> Self {
        let threads = threads.max(1);
        WindowLimits {
            jobs: WINDOW_MATCHES_PER_THREAD
                .saturating_mul(threads - 1)
                .saturating_add(1),
            at_risk_jobs: threads,
        }
    }
}

/// How the matches of a window are redone.
pub(super) trait WindowJobs {
    /// Redoes the matches at `positions` of `matches` into `results`, in that order.
    fn compute(&mut self, matches: &[Match], positions: &[usize], results: &mut Vec<Computed>);
    /// Redoes `matched` again on `matrix`.
    fn redo_on(&mut self, matched: &Match, matrix: MatrixOf) -> Computed;
}

/// The memory of the windows from one window to the next.
#[derive(Default)]
pub(super) struct Window {
    /// The positions of the matches that the window computes, in order.
    computed: Vec<usize>,
    /// Their results, in the same order.
    results: Vec<Computed>,
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_kappa.c:3398-3399,3447-3449,3735-3738
/// Redoes the matches of query `q_idx` (`matches`, in the order of its preliminary hit list)
/// window by window with `jobs`, each window replayed in order into `heaps`. `carried` is the
/// matrix of the one-thread loop's run, kept from one query to the next.
pub(super) fn redo_query(
    matches: &[Match],
    q_idx: usize,
    heaps: &mut [BlastCompoHeap],
    limits: WindowLimits,
    carried: &mut MatrixOf,
    window: &mut Window,
    jobs: &mut dyn WindowJobs,
) -> Result<()> {
    let budget = limits.jobs.max(limits.at_risk_jobs);
    let mut cap = limits.at_risk_jobs;
    let mut start = 0;
    while start < matches.len() {
        let (end, at_risk) = build_window(
            matches,
            start,
            q_idx,
            heaps,
            limits.jobs,
            cap,
            &mut window.computed,
        );
        window.results.clear();
        if !window.computed.is_empty() {
            jobs.compute(matches, &window.computed, &mut window.results);
        }
        debug_assert_eq!(
            window.results.len(),
            window.computed.len(),
            "one result per computed match"
        );
        let dropped = replay(matches, start..end, q_idx, heaps, carried, window, jobs)?;
        cap = if dropped {
            limits.at_risk_jobs
        } else {
            cap.saturating_add(at_risk).min(budget)
        };
        start = end;
    }
    Ok(())
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_kappa.c:3525-3532
/// The window of query `q_idx` from `start`, on the heaps as the replay of the windows before left
/// them: its end, and its matches at risk. `computed` gets the positions of the matches it
/// computes: those with HSPs whose early termination test is false now, at most `jobs`, and a
/// match at risk only while the window holds fewer than `cap` of them (a window computes at least
/// one match). A match with HSPs is tested once here, unless it is at risk and goes to the next
/// window.
fn build_window(
    matches: &[Match],
    start: usize,
    q_idx: usize,
    heaps: &[BlastCompoHeap],
    jobs: usize,
    cap: usize,
    computed: &mut Vec<usize>,
) -> (usize, usize) {
    computed.clear();
    let mut at_risk = 0;
    let mut position = start;
    while let Some((_, best_evalue, hsps)) = matches.get(position) {
        if !hsps.is_empty() {
            if computed.len() >= jobs {
                break;
            }
            if !early_termination(*best_evalue, heaps) {
                let may_end = may_be_ended(*best_evalue, q_idx, heaps, computed.len());
                if may_end && at_risk >= cap && !computed.is_empty() {
                    break;
                }
                at_risk += usize::from(may_end);
                computed.push(position);
            }
        }
        position += 1;
    }
    (position, at_risk)
}

// NCBI reference (598d8ae6): c++/src/algo/blast/composition_adjustment/redo_alignment.c:1560-1576
// No NCBI counterpart for the bound: it decides only which results are computed at risk; the
// replay runs the test where it can have changed.
/// Whether the early termination test may end a match of query `q_idx` with `best_evalue` at its
/// replay, after `before` computed matches of its window: each of them inserts at most one list
/// into q's heap, and the window changes no other heap. The test needs every heap filled to its
/// cutoff and the e-value above `EVALUE_STRETCH` times each heap's cutoff.
fn may_be_ended(best_evalue: f64, q_idx: usize, heaps: &[BlastCompoHeap], before: usize) -> bool {
    heaps.iter().enumerate().all(|(index, heap)| {
        let filled = if index == q_idx {
            heap.may_fill(before)
        } else {
            heap.filled_to_cutoff()
        };
        filled
            && crate::common::evalue_not_at_most(
                best_evalue,
                COMPO_HEAP_EVALUE_STRETCH * heap.ecutoff,
            )
    })
}

/// The replay of the window `range` of query `q_idx` (module header), in the loop's order:
/// whether it dropped a computed result.
fn replay(
    matches: &[Match],
    range: std::ops::Range<usize>,
    q_idx: usize,
    heaps: &mut [BlastCompoHeap],
    carried: &mut MatrixOf,
    window: &mut Window,
    jobs: &mut dyn WindowJobs,
) -> Result<bool> {
    // Whether a heap may have changed since the window's start.
    let mut changed = false;
    let mut dropped = false;
    let mut from = range.start;
    for (&position, computed) in window.computed.iter().zip(window.results.drain(..)) {
        debug_assert!(
            skipped_by_the_loop(&matches[from..position], heaps),
            "a match that the window did not compute is one that the loop skips"
        );
        from = position + 1;
        let matched = &matches[position];
        let (oid, best_evalue, _) = *matched;
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_kappa.c:3525-3532
        if changed && early_termination(best_evalue, heaps) {
            dropped = true;
            continue;
        }
        let Computed {
            redone, adjusted, ..
        } = if computed.read_found && !same_matrix(computed.found, *carried) {
            jobs.redo_on(matched, *carried)
        } else {
            computed
        };
        let redone = redone?;
        *carried = adjusted.or(*carried);
        let Some((hsp_list, best_score, best_evalue)) = redone else {
            continue;
        };
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_kappa.c:3705-3720
        let heap = &mut heaps[q_idx];
        changed = true;
        if heap.would_insert(best_evalue, best_score, oid) {
            heap.insert(hsp_list, best_evalue, best_score, oid);
        }
    }
    debug_assert!(
        skipped_by_the_loop(&matches[from..range.end], heaps),
        "a match that the window did not compute is one that the loop skips"
    );
    Ok(dropped)
}

/// Whether the one-thread loop skips each of `matches` on `heaps`: no HSPs, or the early
/// termination test true. No NCBI counterpart: a check of the windows.
fn skipped_by_the_loop(matches: &[Match], heaps: &[BlastCompoHeap]) -> bool {
    matches
        .iter()
        .all(|(_, best_evalue, hsps)| hsps.is_empty() || early_termination(*best_evalue, heaps))
}

/// Whether two matrices are the same: the same probabilities, bit for bit.
fn same_matrix(a: MatrixOf, b: MatrixOf) -> bool {
    match (a, b) {
        (None, None) => true,
        (Some(a), Some(b)) => a.iter().zip(&b).all(|(x, y)| x.to_bits() == y.to_bits()),
        _ => false,
    }
}

/// The jobs of `PssmRedo1::run`: on the pool where the search has one, else on the calling
/// thread's run, which also redoes a match on the loop's matrix (`redo_on`); it is made at its
/// first use.
pub(super) struct RunJobs<'r, 'a> {
    redo: &'r PssmRedo1<'a>,
    pool: &'r SearchPool<'r>,
    run: Option<RedoRun<'r>>,
}

impl<'r, 'a> RunJobs<'r, 'a> {
    pub(super) fn new(redo: &'r PssmRedo1<'a>, pool: &'r SearchPool<'r>) -> Self {
        Self {
            redo,
            pool,
            run: None,
        }
    }

    fn run(&mut self) -> &mut RedoRun<'r> {
        let redo = self.redo;
        self.run.get_or_insert_with(|| redo.redo_run())
    }
}

impl WindowJobs for RunJobs<'_, '_> {
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_kappa.c:3447-3449,3493-3497
    // No NCBI counterpart for the order: NCBI's threads take fixed shares of its loop; here the
    // threads take the matches one at a time, largest first. Scheduling only.
    fn compute(&mut self, matches: &[Match], positions: &[usize], results: &mut Vec<Computed>) {
        let redo = self.redo;
        // Only how the jobs run: the windows and the replay are the same without the pool.
        #[cfg(all(
            feature = "parallel",
            any(not(target_arch = "wasm32"), feature = "wasm-threads")
        ))]
        if self.pool.enabled() {
            use crate::algorithm::blastp::{x_compute_window_lpt, x_lpt_order};
            let query = redo.context.aa_len as u64;
            let costs: Vec<u64> = positions
                .iter()
                .map(|&position| {
                    let subject = redo
                        .subjects
                        .aa_len(matches[position].0 as usize)
                        .map_or(0, |length| length as u64);
                    query.saturating_mul(subject)
                })
                .collect();
            *results = x_compute_window_lpt(
                self.pool,
                self.pool.threads().min(positions.len()),
                &x_lpt_order(&costs),
                || redo.redo_run(),
                |run, job| redo.redo_job(run, &matches[positions[job]]),
            );
            return;
        }
        let _ = self.pool;
        let run = self.run();
        results.extend(
            positions
                .iter()
                .map(|&position| redo.redo_job(run, &matches[position])),
        );
    }

    fn redo_on(&mut self, matched: &Match, matrix: MatrixOf) -> Computed {
        let redo = self.redo;
        let run = self.run();
        redo.set_matrix(run, matrix);
        redo.redo_job(run, matched)
    }
}

impl PssmRedo1<'_> {
    /// The redo of `matched` on `run` (`redo_match`), with the matrix it found and left.
    fn redo_job(&self, run: &mut RedoRun<'_>, (oid, _, hsps): &Match) -> Computed {
        let found = run.adjusted.take();
        run.read_found = false;
        let redone = self.redo_match(run, *oid, hsps);
        let adjusted = run.adjusted;
        run.adjusted = adjusted.or(found);
        Computed {
            redone,
            found,
            read_found: run.read_found,
            adjusted,
        }
    }

    /// Makes `matrix` the matrix of `run`: the search's PSSM, or its adjustment to the subject
    /// probabilities as `RedoMatch::redo_one_match` makes it.
    fn set_matrix(&self, run: &mut RedoRun<'_>, matrix: MatrixOf) {
        match &matrix {
            None => run.matrix.rows.copy_from_slice(&self.pssm.rows),
            Some(prob) => {
                pssm_composition_based_stats::<XDropRedo>(&mut run.matrix.rows, self.info, prob);
            }
        }
        run.adjusted = matrix;
    }
}

#[cfg(test)]
#[path = "windows_tests.rs"]
mod tests;
