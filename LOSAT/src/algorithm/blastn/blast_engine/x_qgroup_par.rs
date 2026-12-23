//! EXPERIMENT (LOSAT_X_QGROUPPAR): the gapped stages of a
//! blastn query batch against one subject run per query on the search pool: the preliminary
//! gapped loop with its purge, and the traceback loop with its two purges and the
//! re-evaluation between them.
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:3850,3917-3922
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_traceback.c:375,404-405
//! NCBI runs both loops for one subject on one thread, over the HSPs of all queries of the batch
//! in one order (score order for the preliminary loop, the hit lists' order for the traceback),
//! with one interval tree. `search_query_batch` does the same on the thread that owns the subject;
//! with one subject (`-subject` with one record) the other threads of the pool only compute
//! alignments ahead of that loop (the look-ahead of `utils/xahead.rs`), which leaves most of them waiting: at 16 threads
//! the two loops, the purges and the sorts around them were 57 % of a blastn batch's wall
//! (31,168 cDNAs against 3 Mb; v4-D session 8 probe).
//!
//! Why a query's results do not depend on the other queries: the tree's answers are per context.
//! `containing_hsp` returns false across contexts, and `add_hsp`'s walk over the HSPs that share
//! an endpoint with the new one (which rejects the new HSP or unlinks an old one) also compares
//! only HSPs of the same context; both walks visit every node that can hold such an HSP, so the
//! tree's shape (which depends on what else it holds) cannot change an answer, and the
//! interval-tree grid gives the tree's yes / no (`interval_tree.rs`). Only the trace reads
//! which HSP contains another, and the trace keeps the owner loop. The purges sort by context
//! first and compare only within a context (`purge_prelim_hits_with_common_endpoints`,
//! `purge_hsps_with_common_endpoints_ex`), the re-evaluation and the identity test read one HSP
//! and its context's cutoff and statistics, the alignment scratch carries nothing from one call
//! to the next that changes a result (the look-ahead helpers already compute with scratch of
//! their own), and the sorts are stable. So running the loop of one query over that query's HSPs,
//! in the relative order they have in the batch's list, with a tree of its own, gives the HSPs the
//! batch's loop gives for that query, in the same relative order.
//!
//! With the switch on and a search pool of two or more threads, for every subject searched: one
//! subject at a time on the owner thread (`!use_parallel`: one subject, or several one at a time
//! under LOSAT_X_BNFEWSUBJ), and with LOSAT_X_BNQGANY (on unless `=0`) also the subjects that the
//! pool searches in parallel (`use_parallel`: `-db`, `-subject` with several records) and the
//! chunks of a long subject searched as tasks on the pool; their per-query jobs are taken by the
//! threads that are idle or wait in a join (with `LOSAT_X_BNQGANY=0` those keep the owner loop):
//! - Preliminary stage (`prelim_hsp_list::gapped_hsp_list`, which
//!   `prelim_subject::prelim_chunk_hits` calls for one chunk at a time on the owner): the chunk's
//!   ungapped hits are split by query in the order the seed stage saved them, each query's hits are
//!   sorted with the batch's comparator (stable, so in the batch's relative order), looped and
//!   purged; the purged lists are concatenated in query order. The serial purge's output is ordered
//!   by context first, so this concatenation is the serial purge's output itself, and the stable
//!   score sort after it (unchanged) gives the serial `chunk_prelim_hits` element for element: the
//!   merge of a subject's chunks and `-subject_besthit` see the same list.
//! - Traceback (`traceback_list::traceback_subject_hits`, which
//!   `traceback_subject::traceback_subject` calls with the kept HSPs): the kept HSPs are the hit
//!   lists of the queries one after another (`prelim_hits_by_subject`), so each query's HSPs are
//!   one slice. Each slice runs the traceback loop, the first purge (trimmed HSPs at its end), the
//!   re-evaluation of the trimmed HSPs, the second purge, the score sort, the final tree and the
//!   e-values; the final lists are concatenated in query order and sorted by score with the same
//!   stable sort. The first purge leaves the HSPs it keeps in context order, then the HSPs its
//!   second pass trimmed, then those its first pass trimmed, each group in the reverse order of
//!   trimming; one query's trims happen in the same relative order in both forms, so its HSPs come
//!   in the same relative order, and the re-evaluation takes the same HSPs (the trimmed ones). The
//!   second purge orders by context first and keeps, within a context, the input's relative order
//!   for its ties, so a query's list after it is the serial list's part for that query; the score
//!   sort, the tree and the e-values keep that per query; and the serial score sort leaves ties
//!   between queries in the order of its input, which is query order, as the stable sort of the
//!   concatenation does. So the subject's final list is the serial one element for element.
//!
//! The queries are handed out to the threads from an atomic counter, the query with the most HSPs
//! first (the counts are known before each stage), each thread with its own tree and alignment
//! scratch; measured on 5,000 cDNAs, that order keeps 16 threads 0.99 busy where contiguous groups
//! of queries kept them 0.66-0.79 busy. Every stage with HSPs runs so, also where one query has
//! them all or most of them (a long genome query): each task runs its query's list with the owner
//! loop's schedule (the look-ahead helpers where the list holds at least two windows of HSPs, else
//! the traceback's speculative batches), so one query alone is the owner loop on that query's
//! list, and a query far longer than the others gets the pool's idle threads as helpers while the
//! other tasks run. The owner loop over the subject's list stays only on the diagnostic paths
//! (`-verbose`, LOSAT_DEBUG_BLASTN, BLEMIR_DEBUG, LOSAT_DEBUG_COORDS, the trace of
//! `utils/blastn_trace`), which print in the loop's order. The first job of `run` that takes a
//! query works with the subject's scratch (`QueryScratch::Lent`: its tree, alignment scratch and
//! the helpers' and batches' scratch), each other job makes a state of its own when it takes its
//! first query (`QueryScratch::Own`), so a stage with one query makes no state, and a stage makes
//! at most one state per job that found work besides the subject's.
//!
//! With LOSAT_X_BNQGANY, a `-db` search's traceback (`database::traceback_listed`) hands its
//! listed sequences out through `run` too (`Stage::Listed`), the sequence with the most kept HSPs
//! first (ties in listed order), each claim job with one scratch, and puts every result back at
//! its listed place, so the results and the first error come in the order of the ordinal ids, as
//! with the parallel iterator that `=0` runs. It does so where the batch's gapped stages run per
//! query (`x_qgroup_batch`), so LOSAT_X_QGROUPPAR=0 and the diagnostic paths keep the parallel
//! iterator too: either switch `=0` runs the form without LOSAT_X_BNQGANY. Nesting cannot hang:
//! a thread waiting in a join (of a stage, of a speculative batch, or at the end of a loop's
//! helpers' scope) may take any job of the pool, but every job is finite except the look-ahead
//! helpers (`utils/xahead.rs`), which end when their owner's loop ends, and a loop with helpers
//! never waits on the pool until it has ended (it only takes values, and runs no speculative
//! batch: only a loop without look-ahead does). So the loop a stolen helper waits for runs on a
//! thread that is not suspended below that helper, and no job waits for one below it on its own
//! thread's stack.
//!
//! With `LOSAT_X_STATS`, `main` prints
//! `[X_STATS] QGROUPPAR prelim= prelim_queries= traceback= traceback_queries=` when a stage was
//! planned: the stages run per query and the query tasks they ran. With
//! `LOSAT_WASI_THREADS_DEBUG=1` each stage run per query
//! prints `[losat-thread-stage] program=blastn stage=prelim_queries|traceback_queries` (and a
//! `-db` traceback's listed sequences under LOSAT_X_BNQGANY `stage=traceback_listed`). In the
//! per-query form the `[TIMING]` steps inside the stages (alignment, purge passes, re-evaluation,
//! final tree) are sums over the threads, while `gapped_extend` and `traceback_prune` stay the
//! stages' wall times; with LOSAT_X_BNQGANY, inside subjects searched in parallel (and a long
//! subject's chunk tasks) these are sums over the threads too, since each call adds its own wall
//! time (`gapped_ns` is added once per call) while other subjects' stages run.
//!
//! The chunk's ungapped hits are grouped by query in place (a counting sort's destinations, 4
//! bytes per hit, applied by swaps), so the stage holds no second copy of them.
//!
//! Programs that reach it: BLASTN only (megablast, dc-megablast, blastn, blastn-short), from
//! `search_query_batch` (the subject loop, its subjects searched in parallel, and a `-db`
//! search's traceback of its listed sequences).

use std::sync::atomic::{AtomicU64, Ordering};
use std::sync::{Mutex, OnceLock};

use super::{BlastIntervalTree, GapAlignScratch, GreedyAlignScratch};
use crate::utils::threading::SearchPool;

#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
use rayon::prelude::*;

// No NCBI counterpart: reads the switch once (LOSAT_X_QGROUPPAR is a strict-set switch: on
// unless it is `0`). It chooses between two LOSAT code paths with the same result and changes no
// value NCBI computes.
/// Whether the stages may run per query (the switch).
pub(super) fn on() -> bool {
    static ON: OnceLock<bool> = OnceLock::new();
    *ON.get_or_init(|| crate::utils::xswitch::on("LOSAT_X_QGROUPPAR"))
}

// No NCBI counterpart: reads the switch once (LOSAT_X_BNQGANY is a strict-set switch: on
// unless it is `0`). It chooses between LOSAT code paths with the same result (the per-query form
// for every subject, the order of the listed sequences) and changes no value NCBI computes.
/// Whether the stages may run per query for every subject (also while the pool searches subjects
/// in parallel, and in a long subject's chunk tasks), and a database's traceback hands its listed
/// sequences out most kept HSPs first (the switch; it acts only within LOSAT_X_QGROUPPAR's gate,
/// `subject_env`'s `x_qgroup_batch`).
pub(super) fn any() -> bool {
    static ANY: OnceLock<bool> = OnceLock::new();
    *ANY.get_or_init(|| crate::utils::xswitch::on("LOSAT_X_BNQGANY"))
}

// No NCBI counterpart: counters of the summary lines; they change no value NCBI computes.
static PRELIM: AtomicU64 = AtomicU64::new(0);
static PRELIM_QUERIES: AtomicU64 = AtomicU64::new(0);
static TRACEBACK: AtomicU64 = AtomicU64::new(0);
static TRACEBACK_QUERIES: AtomicU64 = AtomicU64::new(0);

/// Which stage a plan or a `run` is for.
#[derive(Clone, Copy)]
pub(super) enum Stage {
    Prelim,
    Traceback,
    /// The listed sequences of a database's traceback (`database::traceback_listed`, which
    /// orders them itself: never planned). Only a build with threads hands them out.
    #[cfg_attr(
        not(all(
            feature = "parallel",
            any(not(target_arch = "wasm32"), feature = "wasm-threads")
        )),
        allow(dead_code)
    )]
    Listed,
}

impl Stage {
    /// The summary line's counters of a stage planned per query (stages, query tasks).
    fn counters(self) -> Option<(&'static AtomicU64, &'static AtomicU64)> {
        match self {
            Stage::Prelim => Some((&PRELIM, &PRELIM_QUERIES)),
            Stage::Traceback => Some((&TRACEBACK, &TRACEBACK_QUERIES)),
            Stage::Listed => None,
        }
    }
}

/// The number of HSPs of each of `num_queries` queries in `query_of` (query indices). The
/// preliminary stage's list, a chunk's initial hits, holds fewer than `X_HITS_MAX`, so each of
/// its counts is a `u32`.
pub(super) fn counts(query_of: impl Iterator<Item = u32>, num_queries: usize) -> Vec<u32> {
    let mut counts = vec![0u32; num_queries];
    for query in query_of {
        counts[query as usize] += 1;
    }
    counts
}

/// What a stage does with its HSPs per query.
#[derive(Debug, PartialEq, Eq)]
enum Choice {
    /// No HSPs: nothing to run.
    Empty,
    /// The queries with HSPs as tasks on the pool (one query alone runs on this thread).
    Queries,
}

fn choose(counts: &[u32]) -> Choice {
    if counts.iter().any(|&count| count > 0) {
        Choice::Queries
    } else {
        Choice::Empty
    }
}

/// The order in which the queries with HSPs are handed out (most HSPs first, then query order),
/// or `None` when there are no HSPs.
pub(super) fn plan(counts: &[u32], stage: Stage) -> Option<Vec<u32>> {
    match choose(counts) {
        Choice::Empty => return None,
        Choice::Queries => {
            crate::utils::xreach::x_reach!("LOSAT_X_QGROUPPAR", true);
        }
    }
    let mut order: Vec<u32> = (0..counts.len() as u32)
        .filter(|&query| counts[query as usize] > 0)
        .collect();
    order.sort_by(|&a, &b| counts[b as usize].cmp(&counts[a as usize]).then(a.cmp(&b)));
    if let Some((stages, queries)) = stage.counters() {
        stages.fetch_add(1, Ordering::Relaxed);
        queries.fetch_add(order.len() as u64, Ordering::Relaxed);
    }
    Some(order)
}

/// Where each query's HSPs start in a list ordered by query whose per-query counts are `counts`
/// (one more entry than `counts`: the last is the list's length).
pub(super) fn starts(counts: &[u32]) -> Vec<usize> {
    let mut starts = Vec::with_capacity(counts.len() + 1);
    let mut at = 0usize;
    starts.push(at);
    for &count in counts {
        at += count as usize;
        starts.push(at);
    }
    starts
}

/// Groups `items` by query (`query_of`) in place, each query's items in their order in `items`:
/// the destinations of a counting sort (4 bytes per item) applied by swaps, so no second copy of
/// the items is made. With `starts(counts)` the slice of query `q` is then
/// `starts[q]..starts[q + 1]`. `items` is a list of initial hits, which holds fewer than
/// `X_HITS_MAX` (a full one ends the search before it is grouped,
/// `prelim_subject::chunk_hsp_list`), so each destination is a `u32`.
pub(super) fn group_in_place<T>(items: &mut [T], query_of: impl Fn(&T) -> u32, counts: &[u32]) {
    debug_assert!(
        items.len() < super::x_hits_max(),
        "a full list ends the search before it is grouped"
    );
    let mut next = starts(counts);
    next.pop();
    let mut destination: Vec<u32> = items
        .iter()
        .map(|item| {
            let query = query_of(item) as usize;
            let at = next[query];
            next[query] += 1;
            at as u32
        })
        .collect();
    // Each swap puts the item at `at` where it belongs, so at most one swap per item.
    for at in 0..items.len() {
        while destination[at] as usize != at {
            let to = destination[at] as usize;
            items.swap(at, to);
            destination.swap(at, to);
        }
    }
}

/// Whether the query indices of `query_of` never decrease (each query's items are one slice).
pub(super) fn in_query_order(mut query_of: impl Iterator<Item = u32>) -> bool {
    let Some(mut last) = query_of.next() else {
        return true;
    };
    for query in query_of {
        if query < last {
            return false;
        }
        last = query;
    }
    true
}

/// Runs `task` once for every query of `order` on `pool`: the threads take the queries from an
/// atomic counter in the order given, each job with a state of its own that `new_state` makes when
/// the job takes its first query (a job that finds every query taken makes none; serially one
/// state, none for an empty `order`). Returns each query's result at its query index (`None` for
/// the queries not in `order`).
pub(super) fn run<S, R>(
    pool: &SearchPool<'_>,
    stage: Stage,
    order: &[u32],
    num_queries: usize,
    new_state: impl Fn() -> S + Sync,
    task: impl Fn(&mut S, u32) -> R + Sync,
) -> Vec<Option<R>>
where
    R: Send,
{
    let mut results: Vec<Option<R>> = Vec::with_capacity(num_queries);
    results.resize_with(num_queries, || None);
    #[cfg(all(
        feature = "parallel",
        any(not(target_arch = "wasm32"), feature = "wasm-threads")
    ))]
    {
        let workers = pool.threads().min(order.len());
        crate::utils::threading::report_stage(
            "blastn",
            match stage {
                Stage::Prelim => "prelim_queries",
                Stage::Traceback => "traceback_queries",
                Stage::Listed => "traceback_listed",
            },
            order.len(),
            pool.enabled() && workers > 1,
        );
        if pool.enabled() && workers > 1 {
            let next = std::sync::atomic::AtomicUsize::new(0);
            let parts: Vec<Vec<(u32, R)>> = pool.install(|| {
                (0..workers)
                    .into_par_iter()
                    .map(|_| {
                        let mut state: Option<S> = None;
                        let mut done = Vec::new();
                        loop {
                            let at = next.fetch_add(1, Ordering::Relaxed);
                            let Some(&query) = order.get(at) else {
                                break;
                            };
                            let state = state.get_or_insert_with(&new_state);
                            done.push((query, task(state, query)));
                        }
                        done
                    })
                    .collect()
            });
            for (query, result) in parts.into_iter().flatten() {
                results[query as usize] = Some(result);
            }
            return results;
        }
    }
    let _ = stage;
    let _ = pool;
    let mut state: Option<S> = None;
    for &query in order {
        let state = state.get_or_insert_with(&new_state);
        results[query as usize] = Some(task(state, query));
    }
    results
}

/// The scratch one task of a stage works with: the interval tree, the alignment scratch, and the
/// scratch of the look-ahead helpers and of the traceback's speculative batches (`None` where the
/// caller gave none: the loop then runs without them, as the owner loop does with that state).
pub(super) struct ScratchParts<'a> {
    pub(super) tree: &'a mut BlastIntervalTree,
    pub(super) gap: &'a mut GapAlignScratch,
    pub(super) greedy: &'a mut GreedyAlignScratch,
    pub(super) helpers: Option<&'a mut Vec<(GapAlignScratch, GreedyAlignScratch)>>,
    pub(super) spec: Option<&'a mut Vec<(GapAlignScratch, GreedyAlignScratch)>>,
}

/// The scratch of a job of `run` other than the one that took the subject's: made when the job
/// takes its first query, the helpers' and batches' scratch empty until a loop needs them (the
/// loops make it, `traceback_list::trace_hsp_list`, `prelim_hsp_list::gapped_score_list`).
pub(super) struct OwnScratch {
    tree: BlastIntervalTree,
    gap: GapAlignScratch,
    greedy: GreedyAlignScratch,
    helpers: Vec<(GapAlignScratch, GreedyAlignScratch)>,
    spec: Vec<(GapAlignScratch, GreedyAlignScratch)>,
}

/// The state of one job of `run` in a stage: the subject's scratch, lent to the first job that
/// takes a query (so a stage with one query works with the scratch the owner loop has, and makes
/// none), or scratch of the job's own.
pub(super) enum QueryScratch<'s> {
    Lent(ScratchParts<'s>),
    Own(Box<OwnScratch>),
}

impl<'s> QueryScratch<'s> {
    /// The subject's scratch from `lent` if no job has taken it yet, else new scratch whose tree
    /// has the ranges of the subject's (`0..q_max` and `0..s_max`, the ranges `lent`'s tree was
    /// given by the caller).
    pub(super) fn first_or_own(
        lent: &Mutex<Option<ScratchParts<'s>>>,
        q_max: i32,
        s_max: i32,
    ) -> Self {
        let first = lent
            .lock()
            .unwrap_or_else(std::sync::PoisonError::into_inner)
            .take();
        match first {
            Some(parts) => QueryScratch::Lent(parts),
            None => QueryScratch::Own(Box::new(OwnScratch {
                tree: BlastIntervalTree::new(0, q_max, 0, s_max),
                gap: GapAlignScratch::new(),
                greedy: GreedyAlignScratch::new(),
                helpers: Vec::new(),
                spec: Vec::new(),
            })),
        }
    }

    /// The scratch for one task.
    pub(super) fn parts(&mut self) -> ScratchParts<'_> {
        match self {
            QueryScratch::Lent(parts) => ScratchParts {
                tree: &mut *parts.tree,
                gap: &mut *parts.gap,
                greedy: &mut *parts.greedy,
                helpers: parts.helpers.as_deref_mut(),
                spec: parts.spec.as_deref_mut(),
            },
            QueryScratch::Own(own) => ScratchParts {
                tree: &mut own.tree,
                gap: &mut own.gap,
                greedy: &mut own.greedy,
                helpers: Some(&mut own.helpers),
                spec: Some(&mut own.spec),
            },
        }
    }
}

/// Sorts `items` stably by `compare`: on `pool` with rayon's parallel merge sort, which is stable
/// as `sort_by` is, so both give the same order; serially without a pool of two or more threads.
pub(super) fn sort_stable<T: Send>(
    pool: &SearchPool<'_>,
    items: &mut [T],
    compare: impl Fn(&T, &T) -> std::cmp::Ordering + Send + Sync,
) {
    #[cfg(all(
        feature = "parallel",
        any(not(target_arch = "wasm32"), feature = "wasm-threads")
    ))]
    if pool.enabled() && pool.threads() > 1 {
        pool.install(|| items.par_sort_by(compare));
        return;
    }
    let _ = pool;
    items.sort_by(compare);
}

/// The line `main` prints at exit: the counters (with `LOSAT_X_STATS`, when a stage was planned).
/// No NCBI counterpart: it prints counters and changes no value NCBI computes.
pub(super) fn print_summary() {
    let planned = PRELIM.load(Ordering::Relaxed) + TRACEBACK.load(Ordering::Relaxed);
    if std::env::var_os("LOSAT_X_STATS").is_some() && planned > 0 {
        crate::report::ostream::diag_line!(
            "[X_STATS] QGROUPPAR prelim={} prelim_queries={} traceback={} traceback_queries={}",
            PRELIM.load(Ordering::Relaxed),
            PRELIM_QUERIES.load(Ordering::Relaxed),
            TRACEBACK.load(Ordering::Relaxed),
            TRACEBACK_QUERIES.load(Ordering::Relaxed)
        );
    }
}

#[cfg(test)]
#[path = "x_qgroup_par_tests.rs"]
mod tests;
