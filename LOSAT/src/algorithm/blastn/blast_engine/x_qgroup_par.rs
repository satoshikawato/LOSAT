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
//! With the switch on and a search pool of two or more threads (`subject_env`'s `x_qgroup_batch`):
//! - Preliminary stage of a subject that its owner searches while the other threads have nothing to
//!   do (`!use_parallel`: one subject, or several one at a time under LOSAT_X_BNFEWSUBJ; one chunk
//!   at a time): per query from its first hit. `prelim_hsp_list::sort_ungapped_hits_for_gapped`
//!   splits the chunk's ungapped hits by query in the order the seed stage saved them;
//!   `prelim_hsp_list::gapped_hsp_list` sorts each query's hits with the batch's comparator
//!   (stable, so in the batch's relative order), loops over them and purges the result, and
//!   concatenates the purged lists in query order. The serial purge's output is ordered by context
//!   first, so this concatenation is the serial purge's output itself, and the stable score sort
//!   after it (unchanged) gives the serial `chunk_prelim_hits` element for element: the merge of a
//!   subject's chunks and `-subject_besthit` see the same list.
//! - Every other preliminary stage, with LOSAT_X_BNQGANY (on unless `=0`): the subjects that the
//!   pool searches in parallel (`use_parallel`: `-db`, `-subject` with several records) and the
//!   chunks of a long subject searched as tasks. The stage asks for a thread of the pool that has
//!   nothing to do (`x_ask.rs`), first while it numbers its hits, before it sorts them: when one
//!   came by then, the stage runs per query from its first hit, as above. Otherwise it is the owner
//!   loop over the whole list until a thread comes; the hits left then run per query, each query's
//!   tree filled first with the HSPs the loop has kept for it (`prelim_hsp_list::cut_rest`, which
//!   says why no result depends on where the loop stopped), and the serial purge and sort follow.
//!   With `LOSAT_X_BNQGANY=0` the owner loop runs to its end.
//! - Traceback (`traceback_list::traceback_subject_hits`, which
//!   `traceback_subject::traceback_subject` calls with the kept HSPs), per query from its first
//!   HSP, with LOSAT_X_BNQGANY also for subjects searched in parallel: the kept HSPs are the hit
//!   lists of the queries one after another (`prelim_hits_by_subject`), so each query's HSPs are
//!   one slice. Each slice runs the traceback loop, the first purge (trimmed HSPs at its end), the
//!   re-evaluation of the trimmed HSPs, the second purge, the score sort, the final tree and the
//!   e-values; the final lists go to the hit lists in query order (`SubjectHits::ByQuery`). The
//!   first purge leaves the HSPs it keeps in context order, then the HSPs its second pass trimmed,
//!   then those its first pass trimmed, each group in the reverse order of trimming; one query's
//!   trims happen in the same relative order in both forms, so its HSPs come in the same relative
//!   order, and the re-evaluation takes the same HSPs (the trimmed ones). The second purge orders
//!   by context first and keeps, within a context, the input's relative order for its ties, so a
//!   query's list after it is the serial list's part for that query; the score sort, the tree and
//!   the e-values keep that per query. The hit lists take the subject's HSPs query by query, so
//!   each query's final list is the serial one element for element.
//!
//! The queries are handed out from an atomic counter, the query with the most HSPs first (the
//! counts are known before each stage), to the owner and the idle threads of the pool, each with
//! its own tree and alignment scratch, made when it takes its first query (`run`); measured on
//! 5,000 cDNAs, that order keeps 16 threads 0.99 busy where contiguous groups of queries kept them
//! 0.66-0.79 busy. The owner loop stays (`plan`) where a stage has fewer than two queries with
//! HSPs, or where one query holds more than a quarter of the stage's HSPs and the loop can have
//! look-ahead helpers (a long genome query: the helpers then do better than the queries). A
//! traceback counts as one that can; a preliminary loop can when it is the owner's serial call over
//! two look-ahead windows of hits, 32, or more (`x_ahead_window_for`; with `LOSAT_X_BNQGANY=0` the
//! quarter alone decides). It also stays on the diagnostic paths
//! (`-verbose`, LOSAT_DEBUG_BLASTN, BLEMIR_DEBUG, BLEMIR_DEBUG_WINDOW, LOSAT_DEBUG_COORDS, the
//! trace of `utils/blastn_trace`), which print in the loop's order. Each task's tree has the ranges
//! of the tree it stands in for and that tree's grid once the task's HSPs need that many cells,
//! else a grid sized by its HSPs (`x_group_grid_cells`: 64 cells per HSP; the grid only answers the
//! tree's question, so its size changes no answer): a query with many HSPs gets no coarser grid
//! than that tree's, and a query with few does not zero a grid sized by the batch's range.
//!
//! The stages' bookkeeping follows the subject's HSPs, not the batch's queries (`Census`): what a
//! stage plans, slices, runs and concatenates is its queries with HSPs, counted in a dense scratch
//! per thread that is zeroed through the queries it touched (a chunk's initial hits, in any order)
//! or read off the runs of a list in query order (the traceback's kept HSPs). A batch of many
//! short queries against a database, where most subjects are hit by a few of them, then pays per
//! subject for its HSPs, where a census of every query of the batch cost each subject with hits
//! time and memory in proportion to the batch.
//!
//! A `-db` search's traceback (`database::traceback_listed`) runs these per-query stages inside its
//! parallel iterator over the listed sequences. Nesting cannot hang: the owner of a stage (`run`)
//! and of a loop's look-ahead helpers or speculative batch runs no pool job while it waits; it
//! blocks until the items other threads took have ended (`utils/xitems.rs`). A query's task runs
//! without helpers, makes no pool call and waits for nothing, so it ends; so does a slot of a
//! speculative batch; and a look-ahead helper ends with its owner's loop, which never waits on the
//! pool.
//!
//! With `LOSAT_X_STATS`, `main` prints `[X_STATS] QGROUPPAR` when a stage was counted: `prelim=`
//! and `traceback=` the stages run per query (from the start or after a cut), `prelim_queries=` and
//! `traceback_queries=` their query tasks, `owner=` the times `plan` kept the owner loop, `uncut=`
//! the preliminary stages under LOSAT_X_BNQGANY that ran to their end on the owner (those with too
//! few queries to be cut included), `cut=` those cut for an idle thread whose rest ran per query,
//! `cut_queries=` their tasks, `posts=` the jobs that asked for an idle thread (`x_ask.rs`) and
//! `helper_items=` the tasks after a cut in the loop that another thread than the owner ran (a
//! stage cut before its first hit adds none). With
//! `LOSAT_WASI_THREADS_DEBUG=1` each stage run per query
//! prints `[losat-thread-stage] program=blastn stage=prelim_queries|traceback_queries`. In the
//! per-query form the `[TIMING]` steps inside the stages (alignment, purge passes, re-evaluation,
//! final tree) are sums over the threads, while `gapped_extend` and `traceback_prune` stay the
//! stages' wall times; with LOSAT_X_BNQGANY, inside subjects searched in parallel (and a long
//! subject's chunk tasks) these are sums over the threads too, since each call adds its own wall
//! time (`gapped_ns` is added once per call) while other subjects' stages run.
//!
//! The chunk's ungapped hits (and at a cut the HSPs kept) are grouped by query in place (a counting
//! sort's destinations, 4 bytes per hit, applied by swaps; the queries' next destinations in the
//! thread's dense scratch), so the stage holds no second copy of them.
//!
//! Programs that reach it: BLASTN only (megablast, dc-megablast, blastn, blastn-short), from
//! `search_query_batch` (the subject loop, its subjects searched in parallel, and a `-db`
//! search's traceback of its listed sequences).

use std::sync::atomic::{AtomicU64, Ordering};
use std::sync::OnceLock;

use crate::utils::threading::SearchPool;

#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
use {crate::utils::xitems::x_each_state, rayon::prelude::*, std::sync::Mutex};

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
// for every subject) and changes no value NCBI computes.
/// Whether the stages may run per query for every subject (also while the pool searches subjects
/// in parallel, and in a long subject's chunk tasks; the switch; it acts only within
/// LOSAT_X_QGROUPPAR's gate, `subject_env`'s `x_qgroup_batch`).
pub(super) fn any() -> bool {
    static ANY: OnceLock<bool> = OnceLock::new();
    *ANY.get_or_init(|| crate::utils::xswitch::on("LOSAT_X_BNQGANY"))
}

// No NCBI counterpart: counters of the summary lines; they change no value NCBI computes.
static PRELIM: AtomicU64 = AtomicU64::new(0);
static PRELIM_QUERIES: AtomicU64 = AtomicU64::new(0);
static TRACEBACK: AtomicU64 = AtomicU64::new(0);
static TRACEBACK_QUERIES: AtomicU64 = AtomicU64::new(0);
static OWNER: AtomicU64 = AtomicU64::new(0);
static UNCUT: AtomicU64 = AtomicU64::new(0);
static CUT: AtomicU64 = AtomicU64::new(0);
static CUT_QUERIES: AtomicU64 = AtomicU64::new(0);
static HELPER_ITEMS: AtomicU64 = AtomicU64::new(0);

/// Counts a preliminary stage under LOSAT_X_BNQGANY that ran to its end on its owner thread: no
/// thread was idle, or its list has too few queries to ask.
pub(super) fn count_uncut() {
    crate::utils::xreach::x_reach!("LOSAT_X_QGROUPPAR", false);
    UNCUT.fetch_add(1, Ordering::Relaxed);
}

/// Counts a preliminary stage cut for an idle thread, in its loop or before its first hit (`plan`
/// counts it as a stage run per query too): its query tasks after the cut, and those of them that
/// other threads ran (0 for a cut before the first hit, which does not count them).
pub(super) fn count_cut(queries: usize, helper_items: usize) {
    CUT.fetch_add(1, Ordering::Relaxed);
    CUT_QUERIES.fetch_add(queries as u64, Ordering::Relaxed);
    HELPER_ITEMS.fetch_add(helper_items as u64, Ordering::Relaxed);
}

/// This thread's index in its pool (`None` outside one or without pools).
pub(super) fn thread_index() -> Option<usize> {
    #[cfg(all(
        feature = "parallel",
        any(not(target_arch = "wasm32"), feature = "wasm-threads")
    ))]
    return rayon::current_thread_index();
    #[cfg(not(all(
        feature = "parallel",
        any(not(target_arch = "wasm32"), feature = "wasm-threads")
    )))]
    None
}

/// Which stage a plan or a `run` is for.
#[derive(Clone, Copy)]
pub(super) enum Stage {
    Prelim,
    Traceback,
}

// No NCBI counterpart (scheduling only): the dense scratch of `Census::of` and
// `group_in_place`, one per thread.
thread_local! {
    /// One entry per query of the batch, zero between uses: `Census::of` counts a list's HSPs in it
    /// and `group_in_place` keeps its next destinations in it, each zeroing the entries of the
    /// queries it touched (the census's queries) before it returns. It grows to the largest batch
    /// the thread has worked on, 4 bytes per query, and is never scanned.
    static SEEN: std::cell::RefCell<Vec<u32>> = const { std::cell::RefCell::new(Vec::new()) };
}

/// The HSPs of a stage per query, for the queries that have any: each query with HSPs (a group)
/// and its count, and, once laid out (`plan`, for a stage that runs per query), the groups in
/// ascending query order with where each group's HSPs start in the list grouped by query. The
/// stage's bookkeeping follows its HSPs (h) and its queries with HSPs (t), never the batch's
/// queries (Q): `of` counts in O(h + t) with the thread's dense scratch, `of_runs` reads a list
/// in query order in O(h), laying out sorts the t groups, and the plan, the grouping, the slices,
/// the results and their concatenation go over the groups. A query without HSPs adds nothing to
/// the layout (its slice is empty), so the groups are the dense form's non-empty slices in the
/// same order, at the same places.
#[derive(Debug, PartialEq, Eq)]
pub(super) struct Census {
    /// (query, count) per group: in the order of each query's first HSP until laid out, then
    /// ascending by query (the queries are distinct).
    groups: Vec<(u32, u32)>,
    /// Empty until laid out; then t + 1 entries: group `g`'s HSPs are `starts[g]..starts[g + 1]`
    /// and the last entry is the list's length.
    starts: Vec<usize>,
}

impl Census {
    /// The census of `query_of` (query indices of a list in any order, each below `num_queries`):
    /// the counts in the thread's dense scratch, the queries in the order of their first HSP. The
    /// preliminary stage's list, a chunk's initial hits, holds fewer than `X_HITS_MAX`, so each
    /// count is a `u32`.
    pub(super) fn of(query_of: impl Iterator<Item = u32>, num_queries: usize) -> Census {
        SEEN.with_borrow_mut(|seen| {
            if seen.len() < num_queries {
                seen.resize(num_queries, 0);
            }
            let mut queries: Vec<u32> = Vec::new();
            for query in query_of {
                debug_assert!((query as usize) < num_queries, "a query of the batch");
                let count = &mut seen[query as usize];
                if *count == 0 {
                    queries.push(query);
                }
                *count += 1;
            }
            let groups = queries
                .into_iter()
                .map(|query| (query, std::mem::take(&mut seen[query as usize])))
                .collect();
            Census {
                groups,
                starts: Vec::new(),
            }
        })
    }

    /// The census of a list whose query indices never decrease (each query's HSPs one slice), laid
    /// out; `None` when an index decreases.
    pub(super) fn of_runs(query_of: impl Iterator<Item = u32>) -> Option<Census> {
        let mut groups: Vec<(u32, u32)> = Vec::new();
        let mut starts = vec![0usize];
        let mut len = 0usize;
        for (at, query) in query_of.enumerate() {
            match groups.last().map(|&(last, _)| last) {
                Some(last) if query < last => return None,
                Some(last) if query == last => {}
                Some(_) => {
                    starts.push(at);
                    groups.push((query, 0));
                }
                None => groups.push((query, 0)),
            }
            let group = groups.len() - 1;
            groups[group].1 += 1;
            len = at + 1;
        }
        if len > 0 {
            starts.push(len);
        }
        Some(Census { groups, starts })
    }

    /// The number of groups (queries with HSPs).
    pub(super) fn len(&self) -> usize {
        self.groups.len()
    }

    /// The query of group `group`.
    pub(super) fn query(&self, group: u32) -> u32 {
        self.groups[group as usize].0
    }

    /// Where group `group`'s HSPs lie in the list grouped by query (laid out).
    pub(super) fn range(&self, group: u32) -> std::ops::Range<usize> {
        debug_assert!(self.laid_out(), "a census is laid out before it is sliced");
        self.starts[group as usize]..self.starts[group as usize + 1]
    }

    /// Where the HSPs of `query` lie in the list grouped by query (laid out); empty when it has
    /// none.
    pub(super) fn find(&self, query: u32) -> std::ops::Range<usize> {
        match self
            .groups
            .binary_search_by_key(&query, |&(query, _)| query)
        {
            Ok(group) => self.range(group as u32),
            Err(_) => 0..0,
        }
    }

    /// The number of HSPs.
    pub(super) fn total(&self) -> u64 {
        self.groups.iter().map(|&(_, count)| u64::from(count)).sum()
    }

    fn laid_out(&self) -> bool {
        self.starts.len() == self.groups.len() + 1
    }

    /// The groups in ascending query order with their starts (a no-op once laid out).
    pub(super) fn lay_out(&mut self) {
        if self.laid_out() {
            return;
        }
        self.groups.sort_unstable_by_key(|&(query, _)| query);
        self.starts.clear();
        self.starts.reserve_exact(self.groups.len() + 1);
        let mut at = 0usize;
        self.starts.push(at);
        for &(_, count) in &self.groups {
            at += count as usize;
            self.starts.push(at);
        }
    }
}

/// MEASUREMENT ONLY (never for dev): nanoseconds and stages; 0 = loop chosen at the start, 1 = the
/// rest after a cut, 2 = traceback (owner loops over two or more queries); 3 = prelim, 4 =
/// traceback per-query stages' wall; 5, 6 = their tails after the last query was taken; 7, 8 =
/// the idle share of those tails (thread time / workers).
pub(super) static MSR_NS: [AtomicU64; 9] = [const { AtomicU64::new(0) }; 9];
pub(super) static MSR_N: [AtomicU64; 9] = [const { AtomicU64::new(0) }; 9];
pub(super) fn msr(slot: usize, t: std::time::Duration) {
    MSR_NS[slot].fetch_add(t.as_nanos() as u64, Ordering::Relaxed);
    MSR_N[slot].fetch_add(1, Ordering::Relaxed);
}

/// What a stage does with its HSPs per query.
#[derive(Debug, PartialEq, Eq)]
enum Choice {
    /// No HSPs: nothing to run.
    Empty,
    /// The owner loop: fewer than two queries with HSPs, or one query with more than a quarter
    /// where the owner loop has look-ahead helpers.
    Owner,
    /// The queries as tasks on the pool.
    Queries,
}

/// The fewest queries with HSPs that `choose` can run as tasks: with fewer than four, one has more
/// than a quarter of the HSPs.
pub(super) fn least_queries(ahead_possible: bool) -> usize {
    if ahead_possible {
        4
    } else {
        2
    }
}

fn choose(census: &Census, ahead_possible: bool) -> Choice {
    let total = census.total();
    let largest = census
        .groups
        .iter()
        .map(|&(_, count)| count)
        .max()
        .unwrap_or(0);
    let with_hsps = census.len();
    if total == 0 {
        Choice::Empty
    } else if with_hsps < 2 || (ahead_possible && u64::from(largest) * 4 > total) {
        Choice::Owner
    } else {
        Choice::Queries
    }
}

/// The order in which the groups are handed out (most HSPs first, then query order), with the
/// census laid out, or `None` when the owner loop stays: no HSPs, fewer than two queries with
/// HSPs, or one query with more than a quarter of the HSPs where the owner loop would have
/// look-ahead helpers (`ahead_possible`; without them it would leave the pool idle). Counted as
/// `owner=` unless there are no HSPs.
pub(super) fn plan(census: &mut Census, stage: Stage, ahead_possible: bool) -> Option<Vec<u32>> {
    match choose(census, ahead_possible) {
        Choice::Empty => return None,
        Choice::Owner => {
            crate::utils::xreach::x_reach!("LOSAT_X_QGROUPPAR", false);
            OWNER.fetch_add(1, Ordering::Relaxed);
            return None;
        }
        Choice::Queries => {
            crate::utils::xreach::x_reach!("LOSAT_X_QGROUPPAR", true);
        }
    }
    census.lay_out();
    // The groups are in query order, so the group index breaks ties as the query does.
    let mut order: Vec<u32> = (0..census.len() as u32).collect();
    order.sort_by(|&a, &b| {
        let count = |group: u32| census.groups[group as usize].1;
        count(b).cmp(&count(a)).then(a.cmp(&b))
    });
    let (stages, queries) = match stage {
        Stage::Prelim => (&PRELIM, &PRELIM_QUERIES),
        Stage::Traceback => (&TRACEBACK, &TRACEBACK_QUERIES),
    };
    stages.fetch_add(1, Ordering::Relaxed);
    queries.fetch_add(order.len() as u64, Ordering::Relaxed);
    Some(order)
}

/// Groups `items` by query (`query_of`; `census` is theirs, laid out) in place, each query's items
/// in their order in `items`: the destinations of a counting sort (4 bytes per item, the next
/// destination of each query in the thread's dense scratch) applied by swaps, so no second copy of
/// the items is made. The slice of group `g` is then `census.range(g)`. `items` is a list of
/// initial hits, which holds fewer than `X_HITS_MAX` (a full one ends the search before it is
/// grouped, `prelim_subject::chunk_hsp_list`), so each destination is a `u32`.
pub(super) fn group_in_place<T>(items: &mut [T], query_of: impl Fn(&T) -> u32, census: &Census) {
    debug_assert!(
        items.len() < super::x_hits_max(),
        "a full list ends the search before it is grouped"
    );
    debug_assert!(census.laid_out(), "a census is laid out before it groups");
    debug_assert_eq!(census.total(), items.len() as u64, "the census of `items`");
    let mut destination: Vec<u32> = SEEN.with_borrow_mut(|next| {
        if let Some(&(last, _)) = census.groups.last() {
            if next.len() <= last as usize {
                next.resize(last as usize + 1, 0);
            }
        }
        for (&(query, _), &start) in census.groups.iter().zip(&census.starts) {
            next[query as usize] = start as u32;
        }
        let destination: Vec<u32> = items
            .iter()
            .map(|item| {
                let next = &mut next[query_of(item) as usize];
                let at = *next;
                *next += 1;
                at
            })
            .collect();
        for &(query, _) in &census.groups {
            next[query as usize] = 0;
        }
        destination
    });
    // Each swap puts the item at `at` where it belongs, so at most one swap per item.
    for at in 0..items.len() {
        while destination[at] as usize != at {
            let to = destination[at] as usize;
            items.swap(at, to);
            destination.swap(at, to);
        }
    }
}

/// Runs `task` once for every item of `order` (indices below `items`: a stage's groups, the
/// census's) on `pool`: this thread and the idle threads take the items from an atomic counter in
/// the order given (`xitems::x_each_state`), each with a state of its own that `new_state` makes
/// when the thread takes its first item (none for an empty `order`) and that it drops when no item
/// is left. This thread runs no other job of the pool meanwhile: it blocks until the items other
/// threads took have run, so a sequence of the `-db` traceback starts no other sequence on top of
/// itself. Returns each item's result at its index (`None` for the items not in `order`), so a
/// stage's results are its groups' in query order.
pub(super) fn run<S, R>(
    pool: &SearchPool<'_>,
    stage: Stage,
    order: &[u32],
    items: usize,
    new_state: impl Fn() -> S + Sync,
    task: impl Fn(&mut S, u32) -> R + Sync,
) -> Vec<Option<R>>
where
    R: Send,
{
    let mut results: Vec<Option<R>> = Vec::with_capacity(items);
    results.resize_with(items, || None);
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
            },
            order.len(),
            pool.enabled() && workers > 1,
        );
        if pool.enabled() && workers > 1 {
            let slots: Vec<Mutex<Option<R>>> = order.iter().map(|_| Mutex::new(None)).collect();
            let msr_t0 = std::time::Instant::now();
            let msr_at: Vec<[AtomicU64; 2]> = order
                .iter()
                .map(|_| [AtomicU64::new(0), AtomicU64::new(0)])
                .collect();
            pool.install(|| {
                x_each_state(order.len(), &new_state, &|state: &mut S, at| {
                    msr_at[at][0].store(msr_t0.elapsed().as_nanos() as u64, Ordering::Relaxed);
                    let result = task(state, order[at]);
                    msr_at[at][1].store(msr_t0.elapsed().as_nanos() as u64, Ordering::Relaxed);
                    *slots[at].lock().unwrap_or_else(|e| e.into_inner()) = Some(result);
                });
            });
            {
                let wall = msr_t0.elapsed().as_nanos() as u64;
                let get = |i: usize, k: usize| msr_at[i][k].load(Ordering::Relaxed);
                let last = (0..order.len()).map(|i| get(i, 0)).max().unwrap_or(0);
                let busy: u64 = (0..order.len()).map(|i| get(i, 1).saturating_sub(last)).sum();
                let tail = wall.saturating_sub(last);
                let k = usize::from(matches!(stage, Stage::Traceback));
                let ns = std::time::Duration::from_nanos;
                msr(3 + k, ns(wall));
                msr(5 + k, ns(tail));
                msr(7 + k, ns(tail.saturating_sub(busy / workers as u64)));
            }
            for (&item, slot) in order.iter().zip(slots) {
                results[item as usize] = slot.into_inner().unwrap_or_else(|e| e.into_inner());
            }
            return results;
        }
    }
    let _ = stage;
    let _ = pool;
    let mut state: Option<S> = None;
    for &item in order {
        let state = state.get_or_insert_with(&new_state);
        results[item as usize] = Some(task(state, item));
    }
    results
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

/// The line `main` prints at exit: the counters (with `LOSAT_X_STATS`, when a stage was counted).
/// No NCBI counterpart: it prints counters and changes no value NCBI computes.
pub(super) fn print_summary() {
    let planned = PRELIM.load(Ordering::Relaxed)
        + TRACEBACK.load(Ordering::Relaxed)
        + OWNER.load(Ordering::Relaxed)
        + UNCUT.load(Ordering::Relaxed);
    if std::env::var_os("LOSAT_X_STATS").is_some() && planned > 0 {
        crate::report::ostream::diag_line!(
            "[X_STATS] QGROUPPAR prelim={} prelim_queries={} traceback={} traceback_queries={} owner={} uncut={} cut={} cut_queries={} posts={} helper_items={}",
            PRELIM.load(Ordering::Relaxed),
            PRELIM_QUERIES.load(Ordering::Relaxed),
            TRACEBACK.load(Ordering::Relaxed),
            TRACEBACK_QUERIES.load(Ordering::Relaxed),
            OWNER.load(Ordering::Relaxed),
            UNCUT.load(Ordering::Relaxed),
            CUT.load(Ordering::Relaxed),
            CUT_QUERIES.load(Ordering::Relaxed),
            super::x_ask::posts(),
            HELPER_ITEMS.load(Ordering::Relaxed)
        );
        for (i, name) in ["own_start", "own_cut", "own_tb", "pq_prelim", "pq_tb", "tail_prelim", "tail_tb", "idle_prelim", "idle_tb"].iter().enumerate() {
            crate::report::ostream::diag_line!(
                "[MSR] {} n={} s={:.4}", name,
                MSR_N[i].load(Ordering::Relaxed),
                MSR_NS[i].load(Ordering::Relaxed) as f64 / 1e9
            );
        }
    }
}

#[cfg(test)]
#[path = "x_qgroup_par_tests.rs"]
mod tests;
