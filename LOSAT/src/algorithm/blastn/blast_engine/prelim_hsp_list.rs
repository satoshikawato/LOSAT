//! The preliminary HSP list of one blastn subject chunk, made from the chunk's initial (ungapped)
//! hits once its word finder is done. A gapped search sorts the hits by score, or groups them by
//! query (`sort_ungapped_hits_for_gapped`), then (`gapped_hsp_list`) runs the loop of the gapped
//! preliminary search over one list of them (`gapped_score_list`: each hit tested against the
//! interval tree, extended score-only and, at or above its context's hit-saving cutoff, put into
//! the tree and the list) per query on the pool (LOSAT_X_QGROUPPAR) or over the chunk's list, then
//! purges and sorts the list and moves it to the subject's coordinates. That extension as a
//! function of the hit alone (`x_prelim_extend`) is what the look-ahead helpers compute ahead of
//! the loop. An ungapped search (`ungapped_hsp_list`) makes the list from the sorted hits.
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:503-578 (the chunk loop of
//! `s_BlastSearchEngineOneContext` after the word finder: `GetGappedScore`, which is
//! `BLAST_GetGappedScore`, c++/src/algo/blast/core/blast_gapalign.c:3664-4114, with its loop on
//! the initial hits at :3850; the purge and the sort; or `BLAST_GetUngappedHSPList`,
//! blast_gapalign.c:4719-4775; the offsets)
//!
//! This module is a child of `run` for the types it keeps private (`UngappedHit`, `PrelimHit`,
//! `SubjectChunk`, `XAheadScratch`, the sorts). Its functions are the code of
//! `prelim_subject::prelim_chunk_hits` after the scan loop: `gapped_score_list` and
//! `x_prelim_extend` the bodies of what were the closures `x_prelim_list` and `x_prelim_extend`,
//! and `ungapped_hsp_list`, `sort_ungapped_hits_for_gapped` and `gapped_hsp_list` the code around
//! them. The values they read are the fields of `GappedPrelim` (the batch's
//! `prelim_subject::PrelimBatch` and the chunk's own) and `GappedDrive`; what the loop works on is
//! `GappedListState`. The query group tasks of `x_qgroup_par` run `gapped_score_list`, and the
//! look-ahead helpers `x_prelim_extend`, on the threads of the pool, so what they read is `Sync`.

use super::prelim_subject::PrelimBatch;
use super::x_greedy_prelim::{GreedyPrelim, XPrelimChunkCopy, XPrelimSubject};
use super::{
    blastn_trace, context_query, extend_gapped_heuristic_with_scratch,
    purge_prelim_hits_with_common_endpoints, score_compare_prelim_hits, sort_prelim_hits_by_score,
    x_ask, x_bn_mapped, x_bn_sort_in_place, x_number_hits, x_qgroup_par, x_sort_chunk_hits,
    x_sort_numbered_chunk_hits, x_sort_ungapped_hits, BlastIntervalTree, DiagHashTable,
    FastaRecord, GapAlignScratch, GreedyAlignScratch, IndexMethod, PrelimHit, QueryContext,
    SubjectChunk, TreeHsp, UngappedHit, XAheadScratch, COMPRESSION_RATIO,
};
use crate::algorithm::blastn::interval_tree::x_group_grid_cells;
use crate::algorithm::common::database::PASS_BATCHES;
use crate::utils::x_mapped::{x_is_mapped, x_reserve_mapped, x_return_unused};
use crate::utils::xahead::Ahead;

/// The HSP list of one subject chunk of an ungapped (`-ungapped`) search, made from its initial
/// hits: the hits sorted by score, then the list in the subject's coordinates, sorted
/// by score.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:503,522-526,560-563
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:4719,4742,4760-4772
/// An ungapped (`-ungapped`) search sorts the initial hits by score first, as a gapped
/// search does (`BlastNaWordFinder` ends with `Blast_InitHitListSortByScore` of `init_hitlist`
/// when `word_params->ungapped_extension` is set, na_ungapped.c:1691-1692, and
/// `ungapped_extension` is TRUE for every program but PHI: blast_parameters.c:189-192),
/// with the same comparator (`score_compare_ungapped_hits` = `score_compare_match`:
/// score descending, s_start, length descending, the concatenated query's q_start;
/// stable, as the oracle's glibc qsort). The order of ties (a plus and a minus hit
/// with the same score and context-relative ranges) then comes out as NCBI's, and
/// `Blast_HSPListSortByScore` below keeps it. Then the HSP list of the chunk is made
/// from those hits (no gapped extension), the subject chunk's offset is taken
/// (blast_engine.c:564-580), and there is no purge of common end points (a gapped
/// search's step).
pub(super) fn ungapped_hsp_list(
    ungapped_hits: &mut [UngappedHit],
    query_contexts: &[QueryContext],
    chunk: &SubjectChunk,
) -> Vec<PrelimHit> {
    // The same sort as the gapped search's (`sort_ungapped_hits_for_gapped`, review 2 S5;
    // `x_sort_chunk_hits`: in place with LOSAT_X_BNSORTINPLACE, else stable with the scratch of
    // LOSAT_X_BNMAPPED, a mapped buffer, not a plain `sort_by` scratch of up to 8 MB left in the
    // thread's arena). The order is `sort_by`'s with the comparator. LOSAT_X_QGROUPPAR is not used
    // for an ungapped search.
    x_sort_chunk_hits(ungapped_hits);
    let mut chunk_prelim_hits: Vec<PrelimHit> = ungapped_hits
        .iter()
        .map(|uh| {
            // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:4760-4767
            // NCBI's HSP of a hit that passes an end of its context (`UngappedHit::saved`) has
            // the hit's `Int4` offsets, outside the context.
            let ctx = uh.context(query_contexts);
            PrelimHit {
                context_idx: uh.context_idx,
                query_idx: ctx.query_idx,
                query_frame: ctx.frame,
                query_context_offset: ctx.query_offset,
                prelim_qs: uh.qs(query_contexts),
                prelim_qe: uh.qe(query_contexts),
                prelim_ss: (uh.ss() as usize).saturating_add(chunk.offset),
                prelim_se: (uh.se() as usize).saturating_add(chunk.offset),
                prelim_score: uh.score(),
                seed_qs: uh.seed_q_off as i32,
                seed_ss: (uh.seed_s_off as usize).saturating_add(chunk.offset),
                prelim_evalue: 0.0,
            }
        })
        .collect();
    sort_prelim_hits_by_score(&mut chunk_prelim_hits);
    chunk_prelim_hits
}

/// When a chunk's gapped loop may run per query (LOSAT_X_QGROUPPAR).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum PerQuery {
    /// Never.
    No,
    /// From its first hit: the other threads of the pool have nothing to do, since this thread
    /// searches the batch's subjects itself.
    FromStart,
    /// Once another thread has nothing to do (LOSAT_X_BNQGANY): from its first hit when one had
    /// none before the hits are sorted, else from the hit at which the loop is cut.
    WhenIdle,
}

/// Whether `hits` are of enough queries to run per query (`x_qgroup_par::least_queries`). Few hits
/// are read where there are.
fn x_enough_queries(
    hits: &[UngappedHit],
    query_contexts: &[QueryContext],
    ahead_possible: bool,
) -> bool {
    let least = x_qgroup_par::least_queries(ahead_possible);
    let mut queries: Vec<u32> = Vec::new();
    hits.iter().any(|hit| {
        let query = hit.query_idx(query_contexts);
        if !queries.contains(&query) {
            queries.push(query);
        }
        queries.len() == least
    })
}

/// The initial hits of one subject chunk of a gapped search, sorted by score for the gapped loop
/// or grouped by query for its query group tasks: returns `(x_census, x_order,
/// x_asks, total_ungapped)`, where `x_census` (the hits of each query with hits,
/// `x_qgroup_par::Census`) is `Some` when the hits are counted by query (`x_per_query` is
/// `FromStart`, or `WhenIdle` and a thread was idle while the hits were numbered,
/// `x_ask::idle_meanwhile`), and `x_order` (the order of the tasks, over the census's groups) is
/// `Some` only when the loop then runs per query from its first hit (`x_qgroup_par::plan`, which
/// then lays the census out). Any other list is sorted whole; `x_asks` says whether its loop is
/// cut when a thread of the pool is idle (`gapped_hsp_list`): `WhenIdle`, nobody idle yet, and
/// hits of enough queries. (A loop with helpers over two or three queries keeps its last hits,
/// fewer than two windows, to itself.) `x_ahead_window` is the loop's look-ahead (`None` for a
/// chunk task).
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:1688-1692
/// The end of NCBI's word finder (`BlastNaWordFinder`): the hits sorted, after they are counted
/// (`prelim_subject::chunk_hsp_list`). No NCBI counterpart for the query groups (scheduling only).
pub(super) fn sort_ungapped_hits_for_gapped(
    ungapped_hits: &mut [UngappedHit],
    query_contexts: &[QueryContext],
    x_per_query: PerQuery,
    x_ahead_window: Option<usize>,
    queries: &[FastaRecord],
) -> (Option<x_qgroup_par::Census>, Option<Vec<u32>>, bool, usize) {
    // ============================================================
    // NCBI ARCHITECTURE: Batch process ungapped hits in score order
    // ============================================================
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:3824
    // Asserts that `init_hitlist` is sorted by score (`Blast_InitHitListIsSortedByScore`).
    // NCBI processes init_hsp_array sorted by score DESCENDING
    // High-score HSPs are processed first, their GAPPED HSPs added to interval tree
    // Lower-score HSPs are then checked for containment against these GAPPED HSPs

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_extend.c:306-310
    // The oracle's qsort (glibc 2.39) is a stable merge sort: hits that
    // compare equal keep the order in which they were saved. `sort_by`
    // is stable too.
    // EXPERIMENT (LOSAT_X_QGROUPPAR): with the stage run per query, each query's hits are
    // taken in the order the seed stage saved them and sorted by the task (the comparator and
    // the sort are those below, so each query's hits come in the relative order the batch's
    // sort gives them).
    // With LOSAT_X_BNQGANY=0 one query with more than a quarter of the hits always keeps the owner
    // loop, as before that switch.
    let x_ahead_possible = !x_qgroup_par::any()
        || x_ahead_window_for(x_ahead_window, true, false, ungapped_hits.len()).is_some();
    // EXPERIMENT (LOSAT_X_BNQGANY): a list asks for an idle thread, unless it has too few queries.
    let x_asks = x_per_query == PerQuery::WhenIdle
        && x_enough_queries(ungapped_hits, query_contexts, x_ahead_possible);
    // EXPERIMENT (LOSAT_X_BNSORTINPLACE): the hits are numbered in the order the seed stage
    // saved them before they are sorted or grouped, so each query's in-place sort
    // (`gapped_hsp_list`) breaks ties as the stable sort of that order does.
    let x_came = x_ask::idle_meanwhile(x_asks, || {
        if x_bn_sort_in_place() {
            x_number_hits(ungapped_hits);
        }
    });
    let mut x_census = (x_came || x_per_query == PerQuery::FromStart).then(|| {
        x_qgroup_par::Census::of(
            ungapped_hits
                .iter()
                .map(|hit| hit.query_idx(query_contexts)),
            queries.len(),
        )
    });
    let x_order = x_census.as_mut().and_then(|census| {
        x_qgroup_par::plan(census, x_qgroup_par::Stage::Prelim, x_ahead_possible)
    });
    match (&x_order, &x_census) {
        (Some(_), Some(census)) => {
            x_qgroup_par::group_in_place(ungapped_hits, |hit| hit.query_idx(query_contexts), census)
        }
        // EXPERIMENT (LOSAT_X_BNSORTINPLACE, LOSAT_X_BNMAPPED): the same order as `sort_by`'s
        // with the comparator (`x_sort_chunk_hits`).
        _ => x_sort_numbered_chunk_hits(ungapped_hits),
    }
    if x_came {
        // Cut before its first hit.
        match &x_order {
            Some(order) => x_qgroup_par::count_cut(order.len(), 0),
            None => x_qgroup_par::count_uncut(),
        }
    }

    (x_census, x_order, x_asks && !x_came, ungapped_hits.len())
}

/// What the gapped preliminary loop of one subject chunk (`gapped_score_list`) and one hit's
/// extension (`x_prelim_extend`) read: the batch's (`PrelimBatch`, or its copy per subject: the
/// trace and verbose switches, the queries' contexts, the scoring, the look-ahead's schedule), and
/// the chunk's own: the subject (its index, its trace id, its letters for the greedy aligner), the
/// chunk (its offset, packed letters and length), whether the chunk is the owner's serial call (not
/// one of a chunk batch on the pool) and the chunk's number of initial hits. Built once per chunk
/// by `prelim_subject::prelim_chunk_hits`, where the closures were; every field is a shared
/// reference or a `Copy` value, so the struct is `Sync` for the query group tasks and the
/// look-ahead helpers on the pool.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:3664-3675
/// NCBI's function takes the query, the subject and the parameters; the look-ahead's fields
/// have no NCBI counterpart (scheduling only).
pub(super) struct GappedPrelim<'a> {
    /// The batch's values: the trace lines (`blastn_trace`) and the verbose lines; the queries'
    /// contexts (their letters in blastna, their lengths and frames, and their hit-saving cutoffs,
    /// by context); the scoring, the aligner (dynamic programming or greedy) and its X-dropoff,
    /// and the interval tree's diagonal separation; the look-ahead window (`None` when the helpers
    /// do not run), the rule of LOSAT_X_GREEDYSPEC (kept as its `x_reach!` key) and the threads of
    /// the pool.
    pub(super) batch: &'a PrelimBatch<'a>,
    /// The subject's index in the batch, its trace id, and its letters one per byte for the
    /// greedy aligner (`XPrelimSubject`).
    pub(super) s_idx: usize,
    pub(super) s_id: &'a str,
    pub(super) x_prelim_subject: &'a XPrelimSubject,
    /// The chunk (its offset in the subject), the greedy aligner's one-byte copy of it (made on
    /// its first fenced call, shared by every call of the chunk), its packed letters and its
    /// length.
    pub(super) chunk: &'a SubjectChunk,
    pub(super) x_chunk_copy: &'a XPrelimChunkCopy<'a>,
    pub(super) s_seq_packed: &'a [u8],
    pub(super) s_len: usize,
    /// Whether this is the owner's serial call for the chunk (the look-ahead's condition), and the
    /// chunk's number of initial hits (the verbose line).
    pub(super) reuse_prelim_hits: bool,
    pub(super) total_ungapped: usize,
    /// With LOSAT_TIMING and a lookup table of several NCBI batches, each one's gapped extensions,
    /// which a search of that batch again takes back (`query_batches.rs`).
    pub(super) batch_calls: Option<[std::sync::atomic::AtomicU64; PASS_BATCHES]>,
}

/// What the gapped preliminary loop over one list works on and fills: the interval tree, the
/// scratch of its score-only calls, whether it may have look-ahead helpers (not a query group task)
/// and the list that the hits it keeps go to. The owner's tree, greedy scratch and hit list come
/// from the subject's scratch (`SubjectScratch`), its gap scratch from
/// `prelim_subject::prelim_chunk_hits`; a query group task's tree and scratch come from its state,
/// its list from the task.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:3830-3831,4084-4088
/// NCBI's loop works on its `tree`, the `gap_align` of its call and its `hsp_list`; the helpers
/// have no NCBI counterpart (scheduling only).
pub(super) struct GappedListState<'s> {
    pub(super) interval_tree: &'s mut BlastIntervalTree,
    pub(super) gap_scratch: &'s mut GapAlignScratch,
    pub(super) greedy_align_scratch: &'s mut GreedyAlignScratch,
    pub(super) x_may_have_helpers: bool,
    pub(super) prelim_hits: &'s mut Vec<PrelimHit>,
}

impl GappedListState<'_> {
    /// The same state for one of several loops.
    fn reborrow(&mut self) -> GappedListState<'_> {
        GappedListState {
            interval_tree: &mut *self.interval_tree,
            gap_scratch: &mut *self.gap_scratch,
            greedy_align_scratch: &mut *self.greedy_align_scratch,
            x_may_have_helpers: self.x_may_have_helpers,
            prelim_hits: &mut *self.prelim_hits,
        }
    }
}

/// The look-ahead window of a loop over `hits` initial hits, `None` when it runs without helpers:
/// only the owner's serial call (`reuse_prelim_hits`; chunk batches already occupy the pool), not
/// traced, over two windows of hits or more. No NCBI counterpart (scheduling only).
fn x_ahead_window_for(
    x_ahead_window: Option<usize>,
    reuse_prelim_hits: bool,
    blastn_trace_enabled: bool,
    hits: usize,
) -> Option<usize> {
    x_ahead_window
        .filter(|&x_window| reuse_prelim_hits && !blastn_trace_enabled && hits >= 2 * x_window)
}

/// The kept gapped HSP `hit` of context `ctx` as the interval tree holds it.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:4084-4088
/// NCBI adds the HSP that it saves in the list to the tree.
#[inline(always)]
fn prelim_tree_hsp(hit: &PrelimHit, ctx: &QueryContext) -> TreeHsp {
    TreeHsp {
        query_offset: hit.prelim_qs,
        query_end: hit.prelim_qe,
        subject_offset: hit.prelim_ss as i32,
        subject_end: hit.prelim_se as i32,
        score: hit.prelim_score,
        query_frame: ctx.frame,
        query_length: ctx.len as i32,
        query_context_offset: ctx.query_offset,
        subject_frame_sign: 1,
    }
}

/// One ungapped hit's score-only gapped extension on the scratch `x_scratch`: the value of the
/// aligner call of the ordered loop (`gapped_score_list`) for that hit, which the look-ahead
/// helpers compute ahead of the loop on the other threads of the pool, and the loop takes
/// (`Ahead::take_or`) or computes itself.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:2959-2963,4012-4025,4041-4046
/// This function is what each branch of the ordered loop (`gapped_score_list`) computes for hit
/// `x_index`, as a function of the index alone: the seed shift by 3, the X-drop limited by the
/// ungapped score, and the aligner call, for the dynamic-programming branch and the greedy branch.
/// The branches of that loop make the same calls on the same arguments, so the function gives the
/// same value. The tree test and the tree insertion are not part of it.
/// No NCBI counterpart: the gapped extension of `gapped_score_list`'s loop
/// as a function of the hit's index (the two branches of the loop,
/// without their trace logging).
pub(super) fn x_prelim_extend(
    gapped: &GappedPrelim<'_>,
    uh: &UngappedHit,
    x_scratch: &mut XAheadScratch<'_>,
) -> Option<GreedyPrelim> {
    let &GappedPrelim {
        batch,
        x_prelim_subject,
        chunk,
        x_chunk_copy,
        s_seq_packed,
        s_len,
        ..
    } = gapped;
    let &PrelimBatch {
        encoded_query_concat_blastna,
        encoded_queries_blastna,
        query_contexts,
        reward,
        penalty,
        gap_open,
        gap_extend,
        score_matrix,
        use_dp,
        x_drop_gapped,
        ..
    } = batch;
    let q_seq_blastna = encoded_queries_blastna[uh.context_idx as usize];
    if use_dp {
        let mut seed_qs = uh.seed_q_off as usize;
        let mut seed_ss = uh.seed_s_off as usize;
        if uh.se() as usize >= (uh.seed_s_off as usize).saturating_add(8) {
            seed_qs = seed_qs.saturating_add(3);
            seed_ss = seed_ss.saturating_add(3);
        }
        let x_drop_score_only = x_drop_gapped.min(uh.score());
        let (p_qs, p_qe, p_ss, p_se, p_score, _, _, _, _, _) = extend_gapped_heuristic_with_scratch(
            q_seq_blastna,
            s_seq_packed,
            s_len,
            seed_qs,
            seed_ss,
            1,
            reward,
            penalty,
            score_matrix,
            gap_open,
            gap_extend,
            x_drop_score_only,
            &mut *x_scratch.gap,
            true,
        );
        // The dynamic-programming alignment runs on the context (`query_tmp`), from a seed in it.
        Some((
            p_qs as i32,
            p_qe as i32,
            p_ss,
            p_se,
            p_score,
            seed_qs as i32,
            seed_ss,
        ))
    } else {
        // NCBI's `Int4` seed, outside the context for a hit that passes an end of it
        // (`UngappedHit::greedy_seed`); the alignment reads the concatenated query there
        // (`greedy_gapped_alignment_internal`).
        let (seed_qs, seed_ss) = uh.greedy_seed(query_contexts);
        x_prelim_subject.score_only(
            x_chunk_copy,
            chunk.offset,
            s_len,
            (uh.ss() as usize, uh.se() as usize),
            context_query(
                encoded_query_concat_blastna,
                &query_contexts[uh.context_idx as usize],
            ),
            seed_qs,
            seed_ss as usize,
            reward,
            penalty,
            gap_open,
            gap_extend,
            x_drop_gapped,
            &mut *x_scratch.greedy,
        )
    }
}

/// The preliminary gapped loop over one list of ungapped hits in score order: the chunk's on the
/// owner (with LOSAT_X_BNUNITS the next piece of it, `x_give_back_hits`), or the rest of it after a
/// cut that keeps the owner loop (both may have look-ahead helpers), or one query's
/// (LOSAT_X_QGROUPPAR, no helpers); `first` is the place of its first hit in the chunk's list (what
/// `ask` and the verbose line count from). Returns the alignments run, the hits the tree held and,
/// when `ask` found an idle thread, the index in `ungapped_hits` of the first hit left (`None` when
/// the loop reached the list's end).
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:3850
/// Look-ahead for the preliminary loop. When the conditions below do not hold,
/// `x_ahead` is `None` and the loop runs as ported.
/// Only the caller's own (single-chunk) loop gets helpers; chunk
/// batches already occupy the pool.
pub(super) fn gapped_score_list(
    gapped: &GappedPrelim<'_>,
    ungapped_hits: &[UngappedHit],
    first: usize,
    ask: x_ask::Ask<'_>,
    state: GappedListState<'_>,
) -> (usize, usize, Option<usize>) {
    let &GappedPrelim {
        batch,
        s_idx,
        s_id,
        x_prelim_subject,
        chunk,
        x_chunk_copy,
        s_seq_packed,
        s_len,
        reuse_prelim_hits,
        total_ungapped,
        ..
    } = gapped;
    let &PrelimBatch {
        blastn_trace_enabled,
        verbose,
        encoded_query_concat_blastna,
        encoded_queries_blastna,
        query_contexts,
        hit_saving_cutoff_scores,
        reward,
        penalty,
        gap_open,
        gap_extend,
        score_matrix,
        use_dp,
        x_drop_gapped,
        min_diag_separation,
        x_ahead_window,
        x_greedy_spec,
        num_threads,
        x_units,
        ..
    } = batch;
    let GappedListState {
        interval_tree,
        gap_scratch,
        greedy_align_scratch,
        x_may_have_helpers,
        prelim_hits,
    } = state;
    let mut dbg_containment_skipped = 0usize;
    let mut dbg_gapped_calls = 0usize;
    let x_ungapped: &[UngappedHit] = ungapped_hits;
    let x_prelim_compute = |x_index: usize, x_scratch: &mut XAheadScratch<'_>| {
        x_prelim_extend(gapped, &x_ungapped[x_index], x_scratch)
    };
    let x_ahead = x_ahead_window_for(
        x_ahead_window,
        reuse_prelim_hits,
        blastn_trace_enabled,
        x_ungapped.len(),
    )
    .filter(|_| x_may_have_helpers)
    .map(Ahead::new);
    if x_ahead_window.is_some() && crate::utils::xreach::recording() {
        crate::utils::xreach::x_reach!("LOSAT_X_AHEAD", x_ahead.is_some());
        if x_greedy_spec {
            crate::utils::xreach::x_reach!("LOSAT_X_GREEDYSPEC", x_ahead.is_some());
        }
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:3850,4087-4088
    // `x_ahead_loop` runs the closure on this thread (with the helpers of `with_blocking_helpers`,
    // or with LOSAT_X_BNUNITS's look-ahead board, whose helpers the closure offers by `x_offer` when
    // it opened new hits). The closure is the port of this NCBI loop, in NCBI order; the other
    // threads of the pool only evaluate values ahead (`utils/xahead.rs`).
    // Process each ungapped hit in score order
    let body = |x_offer: &dyn Fn()| {
        for (idx, uh) in ungapped_hits.iter().enumerate() {
            // No NCBI counterpart (scheduling only): an idle thread of the pool ends the loop here;
            // the caller runs the hits left per query (`cut_rest`).
            if first + idx + 1 < total_ungapped && ask.now(first + idx, x_ahead.as_ref()) {
                return Some(idx);
            }
            // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:3850,3918-3919
            // The owner offers later indexes to the helpers, leaving out the ones the tree already contains.
            // The tree is only read here. A wrong guess costs time only, because the loop decides each index
            // itself.
            // No NCBI counterpart: offer the next hits to the helpers,
            // leaving out those the tree already contains.
            if let Some(x_ahead) = x_ahead.as_ref() {
                let x_opened = x_ahead.announce(idx, x_ungapped.len(), |x_index| {
                    let u = &x_ungapped[x_index];
                    let u_ctx = u.context(query_contexts);
                    let h = TreeHsp {
                        query_offset: u.qs(query_contexts),
                        query_end: u.qe(query_contexts),
                        subject_offset: u.ss() as i32,
                        subject_end: u.se() as i32,
                        score: u.score(),
                        query_frame: u_ctx.frame,
                        query_length: u_ctx.len as i32,
                        query_context_offset: u_ctx.query_offset,
                        subject_frame_sign: 1,
                    };
                    interval_tree
                        .containing_hsp(&h, u_ctx.query_offset, min_diag_separation)
                        .is_none()
                });
                if x_opened {
                    x_offer();
                }
            }
            // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:3886-4090 (no per-HSP logging)
            if verbose && (first + idx).is_multiple_of(100) {
                crate::report::ostream::diag_line!(
                    "[INFO] Gapped extension: {}/{}",
                    first + idx,
                    total_ungapped
                );
            }
            // Get query sequence for this hit (context-specific)
            let ctx = &query_contexts[uh.context_idx as usize];
            let q_seq_blastna = encoded_queries_blastna[uh.context_idx as usize];
            let subject_len = s_len;

            // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:2762-2793
            // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_traceback.c:503-507 (traceback uses uncompressed subject)
            // The dynamic-programming score-only call below reads the packed subject
            // (`s_seq_score`); the greedy one runs on the bases one per byte
            // (`x_prelim_subject`), NCBI's form with `compressed_subject` false.
            let s_seq_score = s_seq_packed;

            // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:3908-3914
            // NCBI uses 0-based coordinates internally for the tree: the `Int4` offsets in the
            // context, outside it for a hit that passes an end of it (`UngappedHit::saved`), and
            // so for a greedy alignment from such a hit (`x_prelim_extend`); the tree holds them
            // at the context's offset (`BlastIntervalTreeAddHSP`), inside the concatenated query.
            let subject_frame_sign = 1i32;
            let ungapped_tree_hsp = TreeHsp {
                query_offset: uh.qs(query_contexts),
                query_end: uh.qe(query_contexts),
                subject_offset: uh.ss() as i32,
                subject_end: uh.se() as i32,
                score: uh.score(),
                query_frame: ctx.frame,
                query_length: ctx.len as i32,
                query_context_offset: ctx.query_offset,
                subject_frame_sign,
            };

            // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:3918 BlastIntervalTreeContainsHSP
            // Check if UNGAPPED HSP is contained in existing GAPPED HSPs
            let containing_hsp = interval_tree.containing_hsp(
                &ungapped_tree_hsp,
                ctx.query_offset,
                min_diag_separation,
            );
            let is_contained = containing_hsp.is_some();

            // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:3908-3919
            if blastn_trace_enabled
                && blastn_trace::should_trace_range(
                    "prelim",
                    uh.context_idx,
                    s_idx,
                    s_id,
                    uh.qs(query_contexts),
                    uh.qe(query_contexts),
                    (uh.ss() as usize).saturating_add(chunk.offset),
                    (uh.se() as usize).saturating_add(chunk.offset),
                    ctx.len,
                    ctx.frame,
                )
            {
                blastn_trace::log(
                "prelim",
                format!(
                    "subject={}({}) context={} ungapped=q{}..{} s{}..{} raw_score={} tree_contains={} containing_hsp={:?} min_diag_separation={}",
                    s_id,
                    s_idx,
                    uh.context_idx,
                    uh.qs(query_contexts),
                    uh.qe(query_contexts),
                    (uh.ss() as usize).saturating_add(chunk.offset),
                    (uh.se() as usize).saturating_add(chunk.offset),
                    uh.score(),
                    is_contained,
                    containing_hsp,
                    min_diag_separation
                ),
            );
            }

            if is_contained {
                // NCBI: Skip gapped extension if ungapped HSP is contained
                dbg_containment_skipped += 1;
                // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:3918-3921
                // When the tree contains the hit, NCBI skips the aligner call for this index. The helpers are
                // told that nobody needs its value.
                if let Some(x_ahead) = x_ahead.as_ref() {
                    x_ahead.skip(idx);
                }
                continue;
            }

            // Select gapped-start seed within the ungapped HSP.
            // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:4012-4046
            //
            // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:3924-3927,4058
            // The score-only gapped HSP enters the preliminary HSP list and
            // interval tree only if it reaches the hit-saving cutoff, not
            // the lower BlastInitialWordParameters cutoff used for saving
            // ungapped HSPs.
            let cutoff_score = hit_saving_cutoff_scores[uh.context_idx as usize];
            let (prelim_qs, prelim_qe, prelim_ss, prelim_se, prelim_score, seed_qs, seed_ss) =
                if let Some(x_ahead) = x_ahead.as_ref() {
                    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:4012-4025,4041-4046
                    // Look-ahead: the value of the aligner call comes from a helper or is
                    // computed here with `x_prelim_compute`. Without helpers the `else if use_dp` branch and the greedy
                    // branch below port these calls.
                    // No NCBI counterpart: the value of the branches
                    // below, taken from a helper or evaluated here.
                    let mut x_scratch = XAheadScratch {
                        gap: &mut *gap_scratch,
                        greedy: &mut *greedy_align_scratch,
                    };
                    let x_value =
                        match x_ahead.take_or(idx, &mut x_scratch, &x_prelim_compute, || false) {
                            Some(x_value) => x_value,
                            None => x_prelim_compute(idx, &mut x_scratch),
                        };
                    match x_value {
                        Some(x_value) => x_value,
                        None => continue,
                    }
                } else if use_dp {
                    // DP seed selection (blastn)
                    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:4033-4045
                    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:4071-4076
                    let mut seed_qs = uh.seed_q_off as usize;
                    let mut seed_ss = uh.seed_s_off as usize;
                    if uh.se() as usize >= (uh.seed_s_off as usize).saturating_add(8) {
                        seed_qs = seed_qs.saturating_add(3);
                        seed_ss = seed_ss.saturating_add(3);
                    }

                    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:2959-2963 (x_dropoff limited by ungapped score)
                    let x_drop_score_only = x_drop_gapped.min(uh.score());
                    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:2973-3003
                    if blastn_trace_enabled
                        && blastn_trace::should_trace_seed(
                            "prelim",
                            uh.context_idx,
                            s_idx,
                            s_id,
                            seed_qs as i32,
                            seed_ss.saturating_add(chunk.offset),
                        )
                    {
                        let offset_adjustment = COMPRESSION_RATIO - (seed_ss % COMPRESSION_RATIO);
                        let mut score_q_anchor = seed_qs.saturating_add(offset_adjustment);
                        let mut score_s_anchor = seed_ss.saturating_add(offset_adjustment);
                        if score_q_anchor > q_seq_blastna.len() || score_s_anchor > subject_len {
                            score_q_anchor = score_q_anchor.saturating_sub(COMPRESSION_RATIO);
                            score_s_anchor = score_s_anchor.saturating_sub(COMPRESSION_RATIO);
                        }
                        blastn_trace::log(
                        "prelim",
                        format!(
                            "subject={}({}) context={} score_only_seed=({}, {}) local_seed_s={} offset_adjustment={} score_anchor=({}, {}) global_score_anchor_s={} x_drop_score_only={} ungapped_score={}",
                            s_id,
                            s_idx,
                            uh.context_idx,
                            seed_qs,
                            seed_ss.saturating_add(chunk.offset),
                            seed_ss,
                            offset_adjustment,
                            score_q_anchor,
                            score_s_anchor,
                            score_s_anchor.saturating_add(chunk.offset),
                            x_drop_score_only,
                            uh.score()
                        ),
                    );
                    }

                    // Preliminary DP gapped extension (score-only)
                    // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_nucl_options.cpp:176-183
                    let (p_qs, p_qe, p_ss, p_se, p_score, _, _, _, _, _) =
                        extend_gapped_heuristic_with_scratch(
                            q_seq_blastna,
                            s_seq_score,
                            subject_len,
                            seed_qs,
                            seed_ss,
                            1,
                            reward,
                            penalty,
                            score_matrix,
                            gap_open,
                            gap_extend,
                            x_drop_score_only,
                            gap_scratch,
                            true,
                        );
                    // The dynamic-programming alignment runs on the context (`query_tmp`), from a
                    // seed in it.
                    (
                        p_qs as i32,
                        p_qe as i32,
                        p_ss,
                        p_se,
                        p_score,
                        seed_qs as i32,
                        seed_ss,
                    )
                } else {
                    // Greedy seed selection (megablast)
                    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:4012-4017
                    // (`UngappedHit::greedy_seed`: NCBI's `Int4` seed, outside the context for a
                    // hit that passes an end of it).
                    let (seed_qs, seed_ss) = uh.greedy_seed(query_contexts);

                    let prelim = match x_prelim_subject.score_only(
                        x_chunk_copy,
                        chunk.offset,
                        subject_len,
                        (uh.ss() as usize, uh.se() as usize),
                        context_query(encoded_query_concat_blastna, ctx),
                        seed_qs,
                        seed_ss as usize,
                        reward,
                        penalty,
                        gap_open,
                        gap_extend,
                        x_drop_gapped,
                        greedy_align_scratch,
                    ) {
                        Some(value) => value,
                        None => {
                            continue;
                        }
                    };

                    let (p_qs, p_qe, p_ss, p_se, p_score, seed_qs, seed_ss) = prelim;
                    (p_qs, p_qe, p_ss, p_se, p_score, seed_qs, seed_ss)
                };

            dbg_gapped_calls += 1;
            if let Some(calls) = &gapped.batch_calls {
                calls[batch.query_batches.of(uh.context_idx as usize)]
                    .fetch_add(1, std::sync::atomic::Ordering::Relaxed);
            }
            // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:4058-4091
            let trace_prelim_seed = blastn_trace_enabled
                && blastn_trace::should_trace_seed(
                    "prelim",
                    uh.context_idx,
                    s_idx,
                    s_id,
                    seed_qs,
                    seed_ss.saturating_add(chunk.offset),
                );
            if blastn_trace_enabled
                && (trace_prelim_seed
                    || blastn_trace::should_trace_range(
                        "prelim",
                        uh.context_idx,
                        s_idx,
                        s_id,
                        prelim_qs,
                        prelim_qe,
                        prelim_ss.saturating_add(chunk.offset),
                        prelim_se.saturating_add(chunk.offset),
                        ctx.len,
                        ctx.frame,
                    ))
            {
                blastn_trace::log(
                "prelim",
                format!(
                    "subject={}({}) context={} seed=({}, {}) prelim=q{}..{} s{}..{} raw_score={} cutoff={} x_drop_score_only={} accepted={}",
                    s_id,
                    s_idx,
                    uh.context_idx,
                    seed_qs,
                    seed_ss.saturating_add(chunk.offset),
                    prelim_qs,
                    prelim_qe,
                    prelim_ss.saturating_add(chunk.offset),
                    prelim_se.saturating_add(chunk.offset),
                    prelim_score,
                    cutoff_score,
                    if use_dp { x_drop_gapped.min(uh.score()) } else { x_drop_gapped },
                    prelim_score >= cutoff_score
                ),
            );
            }
            if prelim_score < cutoff_score {
                continue;
            }

            // Add preliminary GAPPED HSP to interval tree for containment checks
            // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:3908-3914
            // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:4012-4031
            // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:4058-4077
            // Every HSP added to the tree is pushed and no other: `cut_rest` fills a query's tree
            // from this list.
            let prelim_hit = PrelimHit {
                context_idx: uh.context_idx,
                query_idx: ctx.query_idx,
                query_frame: ctx.frame,
                query_context_offset: ctx.query_offset,
                prelim_qs,
                prelim_qe,
                prelim_ss,
                prelim_se,
                prelim_score,
                seed_qs,
                seed_ss,
                prelim_evalue: 0.0,
            };
            interval_tree.add_hsp(
                prelim_tree_hsp(&prelim_hit, ctx),
                ctx.query_offset,
                IndexMethod::QueryAndSubject,
            );
            prelim_hits.push(prelim_hit);
        }
        None
    };
    let x_stopped = super::x_bnunits::x_ahead_loop(
        x_units,
        x_ahead.as_ref(),
        num_threads,
        &x_prelim_compute,
        body,
    );
    // No NCBI counterpart: LOSAT_X_STATS work counters (xstats feature); they do not change any
    // value NCBI computes.
    if let Some(x_ahead) = x_ahead.as_ref() {
        let (x_evaluated, x_taken) = x_ahead.counts();
        crate::utils::xstats::AHEAD_PRELIM_EVALUATED
            .fetch_add(x_evaluated, std::sync::atomic::Ordering::Relaxed);
        crate::utils::xstats::AHEAD_PRELIM_TAKEN
            .fetch_add(x_taken, std::sync::atomic::Ordering::Relaxed);
    }

    (dbg_gapped_calls, dbg_containment_skipped, x_stopped)
}

/// No NCBI counterpart: LOSAT's `-verbose` line of a chunk's gapped stage (its time, the
/// alignments run, the hits the tree held and the chunk's initial hits); a chunk without initial
/// hits writes it from `prelim_subject::prelim_chunk_hits` (no stage ran: zeros). Out of line,
/// off the chunk's path.
#[cold]
#[inline(never)]
pub(super) fn verbose_gapped_line(
    gapped_elapsed: std::time::Duration,
    dbg_gapped_calls: usize,
    dbg_containment_skipped: usize,
    total_ungapped: usize,
) {
    crate::report::ostream::diag_line!(
        "[INFO] Gapped extension took {:?}: calls={}, skipped={}, total_ungapped={}",
        gapped_elapsed,
        dbg_gapped_calls,
        dbg_containment_skipped,
        total_ungapped
    );
}

/// What the gapped HSP list of one subject chunk (`gapped_hsp_list`) reads besides `GappedPrelim`:
/// the query groups' census and order (`sort_ungapped_hits_for_gapped`; the order is `None` unless
/// the loop runs per query from its first hit, LOSAT_X_QGROUPPAR), whether the loop asks for an
/// idle thread (LOSAT_X_BNQGANY) and the start of the gapped
/// stage's clock (`None` unless LOSAT_TIMING or `-verbose` reads it). The length that bounds a
/// query group task's interval tree (the concatenated queries; the chunk's is
/// `GappedPrelim::s_len`), the pool and the LOSAT_TIMING counters are the batch's
/// (`GappedPrelim::batch`).
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:3830-3831
/// The bounds of each query group task's tree are those of the chunk's tree. No NCBI counterpart
/// for the query groups themselves and the clock (scheduling and diagnostics only).
pub(super) struct GappedDrive<'d> {
    /// Borrowed from the caller, which owns them (they are dropped where they were before).
    pub(super) x_census: &'d Option<x_qgroup_par::Census>,
    pub(super) x_order: &'d Option<Vec<u32>>,
    pub(super) x_asks: bool,
    /// The hits the loop over the chunk's list takes at a time (`x_gapped_piece`): a list of more
    /// than that has given its memory back when the gapped stage ends.
    pub(super) x_piece: usize,
    pub(super) gapped_start_time: Option<std::time::Instant>,
}

/// No NCBI counterpart (EXPERIMENT LOSAT_X_BNUNITS): the initial hits that the gapped loop takes at
/// a time from a chunk's list (`x_give_back_hits`): 2 MiB of them.
const X_GAPPED_PIECE: usize = (2 << 20) / size_of::<UngappedHit>();

/// No NCBI counterpart (EXPERIMENT LOSAT_X_BNUNITS): `GappedDrive::x_piece` of a batch: the whole
/// list without the batch's registry (`=0`, one thread).
pub(super) fn x_gapped_piece(batch: &PrelimBatch<'_>) -> usize {
    if batch.x_units.is_some() {
        X_GAPPED_PIECE
    } else {
        usize::MAX
    }
}

/// No NCBI counterpart (EXPERIMENT LOSAT_X_BNUNITS): calls `run` on the list `hits` in order, at most
/// `piece` hits at a time, with the place in the list of the first of them, and gives the memory of
/// the hits back as they are taken: the list is turned round, so that its next hits are its last
/// ones, which a buffer of one piece takes, and the pages they lay on go back (`x_return_unused`;
/// a list that glibc does not map shrinks by them). Both buffers are mapped where glibc would else
/// raise its mmap threshold at their free and keep later ones resident (`utils/x_mapped.rs`).
/// While a chunk's gapped loop runs (seconds on a chunk of 5 Mb with a million hits, 40 MB) it so
/// holds what it has still to read, half of the list on average. A list of one piece is run where it is. The hits are
/// those of the whole list in its order, so the loop, whose state (the tree, the list it fills)
/// goes on from piece to piece, does the same.
///
/// `run` returns the index in its piece of the first hit it left (an idle thread stopped the loop,
/// `x_ask`), or `None` at the piece's end. After a stop `hits` holds the hits left, in the list's
/// order, from the index returned on: the piece's from there, then those not yet taken. `None`:
/// every hit was run.
pub(super) fn x_give_back_hits(
    hits: &mut Vec<UngappedHit>,
    piece: usize,
    mut run: impl FnMut(&[UngappedHit], usize) -> Option<usize>,
) -> Option<usize> {
    if hits.len() <= piece {
        return run(hits, 0);
    }
    hits.reverse();
    let mapped = x_bn_mapped() && x_is_mapped(hits.capacity() * size_of::<UngappedHit>());
    let mut taken: Vec<UngappedHit> = Vec::new();
    if mapped {
        x_reserve_mapped(&mut taken, piece);
    } else {
        taken.reserve_exact(piece);
    }
    let mut first = 0;
    while !hits.is_empty() {
        let left = hits.len().saturating_sub(piece);
        taken.clear();
        taken.extend(hits[left..].iter().rev());
        hits.truncate(left);
        if mapped {
            // (the read hits lie past the list's length, inside its block)
            let read = hits.spare_capacity_mut();
            x_return_unused(read.as_ptr().cast(), taken.len() * size_of::<UngappedHit>());
        } else {
            hits.shrink_to_fit();
        }
        if let Some(at) = run(&taken, first) {
            hits.reserve_exact(taken.len() - at);
            hits.extend(taken[at..].iter().rev());
            hits.reverse();
            return Some(0);
        }
        first += taken.len();
    }
    *hits = Vec::new();
    None
}

/// A query group job's state: a tree with the ranges of the chunk's (the task sizes its grid) and
/// the two alignment scratches.
type XGroupState = (BlastIntervalTree, GapAlignScratch, GreedyAlignScratch);

fn x_group_state(q_max: i32, s_max: i32) -> XGroupState {
    (
        BlastIntervalTree::new(0, q_max, 0, s_max),
        GapAlignScratch::new(),
        GreedyAlignScratch::new(),
    )
}

/// The hits left (`rest`, in score order; the first one has place `first` in the chunk's list)
/// when `gapped_score_list` stopped for an idle thread, per query on the pool: each query's task
/// fills a tree of its own with the HSPs that the loop has kept for the query
/// (`state.prelim_hits`), in their order, and runs the loop over the query's hits left. The new
/// HSPs follow the kept ones, both grouped by query. Where `x_qgroup_par::plan` keeps the owner
/// loop, it goes on over `rest` with the same tree. Returns the alignments run and the hits the
/// trees held.
///
/// Why no result depends on where the loop stopped: the HSPs kept for a query are all the HSPs
/// added to the tree for it, the tree's answers for a query depend on those alone (header of
/// `x_qgroup_par`), so each hit meets the answer it would have met in the owner loop. Each query's
/// HSPs keep that loop's order, and the purge that follows sorts stably by context first.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:3850,3918-3921,4084-4088
/// No NCBI counterpart for the query groups (scheduling only).
fn cut_rest(
    gapped: &GappedPrelim<'_>,
    rest: &mut [UngappedHit],
    first: usize,
    state: GappedListState<'_>,
) -> (usize, usize) {
    let &GappedPrelim {
        batch,
        s_len,
        reuse_prelim_hits,
        ..
    } = gapped;
    let &PrelimBatch {
        blastn_trace_enabled,
        query_contexts,
        queries,
        query_concat_length,
        parallel_pool,
        x_ahead_window,
        x_idle,
        ..
    } = batch;
    let mut census = x_qgroup_par::Census::of(
        rest.iter().map(|hit| hit.query_idx(query_contexts)),
        queries.len(),
    );
    let ahead_possible = x_ahead_window_for(
        x_ahead_window,
        reuse_prelim_hits,
        blastn_trace_enabled,
        rest.len(),
    )
    .is_some();
    let Some(order) = x_qgroup_par::plan(&mut census, x_qgroup_par::Stage::Prelim, ahead_possible)
    else {
        let (calls, skipped, _) = gapped_score_list(gapped, rest, first, x_ask::Ask::NEVER, state);
        return (calls, skipped);
    };
    let GappedListState { prelim_hits, .. } = state;
    x_qgroup_par::group_in_place(rest, |hit| hit.query_idx(query_contexts), &census);
    let mut kept_census =
        x_qgroup_par::Census::of(prelim_hits.iter().map(|hit| hit.query_idx), queries.len());
    kept_census.lay_out();
    x_qgroup_par::group_in_place(prelim_hits, |hit| hit.query_idx, &kept_census);

    let rest: &[UngappedHit] = rest;
    let kept: &[PrelimHit] = prelim_hits;
    let q_max = (query_concat_length + 1) as i32;
    let s_max = (s_len + 1) as i32;
    let owner = x_qgroup_par::thread_index();
    let results = x_qgroup_par::run(
        parallel_pool,
        x_qgroup_par::Stage::Prelim,
        &order,
        census.len(),
        || x_group_state(q_max, s_max),
        |(tree, gap, greedy), group| {
            // EXPERIMENT (LOSAT_X_BNUNITS): as the jobs of `gapped_hsp_list`.
            let _x_helping = x_idle.map(crate::utils::threading::XIdle::helping);
            let hits = &rest[census.range(group)];
            let kept = &kept[kept_census.find(census.query(group))];
            tree.reset_with_bounds_cells(
                0,
                q_max,
                0,
                s_max,
                x_group_grid_cells(kept.len() + hits.len()),
            );
            for hit in kept {
                let ctx = &query_contexts[hit.context_idx as usize];
                tree.add_hsp(
                    prelim_tree_hsp(hit, ctx),
                    ctx.query_offset,
                    IndexMethod::QueryAndSubject,
                );
            }
            let mut out = Vec::new();
            let (calls, skipped, _) = gapped_score_list(
                gapped,
                hits,
                0,
                x_ask::Ask::NEVER,
                GappedListState {
                    interval_tree: tree,
                    gap_scratch: gap,
                    greedy_align_scratch: greedy,
                    x_may_have_helpers: false,
                    prelim_hits: &mut out,
                },
            );
            let helped = x_qgroup_par::thread_index() != owner;
            (out, calls, skipped, helped)
        },
    );
    prelim_hits.reserve(results.iter().flatten().map(|(hits, ..)| hits.len()).sum());
    let (mut calls, mut skipped, mut helper_items) = (0usize, 0usize, 0usize);
    for (hits, task_calls, task_skipped, helped) in results.into_iter().flatten() {
        prelim_hits.extend(hits);
        calls += task_calls;
        skipped += task_skipped;
        helper_items += usize::from(helped);
    }
    x_qgroup_par::count_cut(order.len(), helper_items);
    (calls, skipped)
}

/// The owner loop over a chunk's list `hits`, at most `piece` hits at a time (`x_give_back_hits`),
/// until, with `asks`, it finds an idle thread; the hits left then run per query (`cut_rest`), and
/// a list of more than one piece has given its memory back at the end. Returns the alignments run,
/// the hits the trees held and whether it was cut. No result depends on the pieces nor on the cut
/// (`x_give_back_hits`, `cut_rest`).
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:3850
fn gapped_list_in_pieces(
    gapped: &GappedPrelim<'_>,
    hits: &mut Vec<UngappedHit>,
    piece: usize,
    asks: bool,
    mut state: GappedListState<'_>,
) -> (usize, usize, bool) {
    let in_pieces = hits.len() > piece;
    let (mut calls, mut skipped) = (0, 0);
    // The place in the chunk's list of the hit where the loop stopped.
    let mut place = 0;
    let rest = x_ask::with_ask(asks, |ask| {
        x_give_back_hits(hits, piece, |taken, first| {
            let (ran, held, stopped) =
                gapped_score_list(gapped, taken, first, ask, state.reborrow());
            calls += ran;
            skipped += held;
            place = first + stopped.unwrap_or(0);
            stopped
        })
    });
    if let Some(at) = rest {
        let (ran, held) = cut_rest(gapped, &mut hits[at..], place, state);
        calls += ran;
        skipped += held;
        if in_pieces {
            *hits = Vec::new();
        }
    }
    (calls, skipped, rest.is_some())
}

/// The gapped HSP list of one subject chunk, from its initial hits in score order: the gapped loop
/// (`gapped_score_list`) per query on the pool (LOSAT_X_QGROUPPAR: each query's hits sorted, looped
/// with a tree and scratch of the task's own and purged; the lists concatenated in query order) or
/// over the chunk's list on this thread with the subject's tree and scratch (`state`), with
/// LOSAT_X_BNQGANY until a thread of the pool is idle (`cut_rest` runs the rest); then the
/// LOSAT_TIMING counters and the verbose line, the list taken from `prelim_hits`, purged and sorted
/// by score (only sorted when the tasks purged it, on the pool for a subject its owner searches
/// alone), and moved to the subject's coordinates.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:522-526,545,555,578
/// No NCBI counterpart: the query groups on the pool (LOSAT_X_QGROUPPAR), scheduling only; NCBI
/// runs the loop of one chunk on one thread (blast_gapalign.c:3850).
pub(super) fn gapped_hsp_list(
    gapped: &GappedPrelim<'_>,
    drive: &GappedDrive<'_>,
    ungapped_hits: &mut Vec<UngappedHit>,
    state: GappedListState<'_>,
    diag_hash: &mut DiagHashTable,
) -> Vec<PrelimHit> {
    let &GappedPrelim {
        batch,
        chunk,
        s_len,
        reuse_prelim_hits,
        total_ungapped,
        ..
    } = gapped;
    let &PrelimBatch {
        verbose,
        query_concat_length,
        parallel_pool,
        use_parallel,
        x_qgroup_batch,
        timing_ref,
        x_idle,
        ..
    } = batch;
    let &GappedDrive {
        x_census,
        x_order,
        x_asks,
        x_piece,
        gapped_start_time,
    } = drive;
    let GappedListState {
        interval_tree,
        gap_scratch,
        greedy_align_scratch,
        x_may_have_helpers,
        prelim_hits,
    } = state;
    // Debug counters for containment analysis
    let mut dbg_containment_skipped = 0usize;
    let mut dbg_gapped_calls = 0usize;
    // Dispatch point of LOSAT_X_QGROUPPAR for the preliminary loop: per query on the
    // pool, each query's purged list concatenated in query order (the serial purge's
    // output, see x_qgroup_par.rs), or the loop over the chunk's list.
    // The query groups' list (LOSAT_X_QGROUPPAR), already purged by their tasks; `None` when the
    // loop ran over the chunk's list into `prelim_hits`.
    let mut x_grouped_hits: Option<Vec<PrelimHit>> = None;
    if let (Some(order), Some(census)) = (x_order.as_ref(), x_census.as_ref()) {
        // One slice per group (query with hits), in query order: the hits as
        // `sort_ungapped_hits_for_gapped` grouped them.
        let mut x_rest: &mut [UngappedHit] = ungapped_hits;
        let mut x_slices = Vec::with_capacity(census.len());
        for group in 0..census.len() as u32 {
            let (head, tail) = x_rest.split_at_mut(census.range(group).len());
            x_slices.push(std::sync::Mutex::new(head));
            x_rest = tail;
        }
        let x_tree_q_max = (query_concat_length + 1) as i32;
        let x_tree_s_max = (s_len + 1) as i32;
        let x_in_place = x_bn_sort_in_place();
        let x_results = x_qgroup_par::run(
            parallel_pool,
            x_qgroup_par::Stage::Prelim,
            order,
            census.len(),
            || x_group_state(x_tree_q_max, x_tree_s_max),
            |(tree, gap, greedy), group| {
                // EXPERIMENT (LOSAT_X_BNUNITS): a per-query job counts its thread helping (once,
                // on the thread whose list this is).
                let _x_helping = x_idle.map(crate::utils::threading::XIdle::helping);
                let mut hits = x_slices[group as usize]
                    .lock()
                    .expect("each query's hits are taken by one task");
                // EXPERIMENT (LOSAT_X_BNSORTINPLACE): in place on the keys and the places that
                // `sort_ungapped_hits_for_gapped` numbered before the grouping, else `sort_by`.
                x_sort_ungapped_hits(&mut hits, x_in_place, None);
                // The tree's ranges as before; its grid the batch tree's once the query's hits
                // need that many cells, else sized by them (the tree holds at most one HSP per
                // hit; the grid's size changes no answer).
                tree.reset_with_bounds_cells(
                    0,
                    x_tree_q_max,
                    0,
                    x_tree_s_max,
                    x_group_grid_cells(hits.len()),
                );
                let mut out = Vec::new();
                let (calls, skipped, _) = gapped_score_list(
                    gapped,
                    &hits,
                    0,
                    x_ask::Ask::NEVER,
                    GappedListState {
                        interval_tree: tree,
                        gap_scratch: gap,
                        greedy_align_scratch: greedy,
                        x_may_have_helpers: false,
                        prelim_hits: &mut out,
                    },
                );
                (
                    purge_prelim_hits_with_common_endpoints(out),
                    (calls, skipped),
                )
            },
        );
        // The queries' purged lists concatenated in query order. Room for their total length is
        // reserved once (exactly that much where the buffer must grow), so the list does not grow
        // while they are added. The owner's serial calls (`reuse_prelim_hits`) build it in the
        // subject scratch's own buffer, which the owner puts back after the chunk's merge
        // (`prelim_subject::collect_subject_prelim`), as without query groups; a chunk task's list
        // is its own, and its scratch keeps the empty buffer for the task's next chunk. The scratch
        // is empty here: each chunk clears it on entry (`prelim_subject::prelim_chunk_hits`,
        // `neg_window::neg_chunk_hits`, `mb_index_seeds::index_chunk_hits`), and the query group
        // tasks fill lists of their own.
        debug_assert!(prelim_hits.is_empty());
        let x_total: usize = x_results.iter().flatten().map(|(hits, _)| hits.len()).sum();
        let mut x_hits: Vec<PrelimHit> = if reuse_prelim_hits {
            std::mem::take(prelim_hits)
        } else {
            Vec::new()
        };
        x_hits.reserve_exact(x_total);
        for (hits, (calls, skipped)) in x_results.into_iter().flatten() {
            dbg_gapped_calls += calls;
            dbg_containment_skipped += skipped;
            x_hits.extend(hits);
        }
        x_grouped_hits = Some(x_hits);
        // EXPERIMENT (LOSAT_X_BNUNITS): the queries' tasks have read a long list whole, and it goes
        // back as after the loop in pieces (`gapped_list_in_pieces`): this thread's scratch would
        // else hold its pages while other threads search (the hand-over of a `-db` search may
        // search the same sequence again then, on a list of its own, `diag_spec.rs`).
        if ungapped_hits.len() > x_piece {
            *ungapped_hits = Vec::new();
        }
    } else {
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:3706-3707,3826-3831
        // query->length is the concatenated length for both strands (2*len + 1). The tree is
        // the subject scratch's (`x_tree`), given this chunk's ranges here, inside the gapped
        // stage of a chunk with initial hits (a chunk without one returns before it,
        // `prelim_subject::prelim_chunk_hits`); the query group tasks above set up their own.
        interval_tree.reset_with_bounds(
            0,                                // q_min
            (query_concat_length + 1) as i32, // q_max
            0,                                // s_min
            (s_len + 1) as i32,               // s_max
        );
        let state = GappedListState {
            interval_tree,
            gap_scratch,
            greedy_align_scratch,
            x_may_have_helpers,
            prelim_hits,
        };
        let (calls, skipped, cut) =
            gapped_list_in_pieces(gapped, ungapped_hits, x_piece, x_asks, state);
        dbg_gapped_calls = calls;
        dbg_containment_skipped = skipped;
        if !cut && x_qgroup_batch && x_qgroup_par::any() && x_census.is_none() {
            x_qgroup_par::count_uncut();
        }
    }

    // DEBUG: Log gapped extension stats (the clock is read only when LOSAT_TIMING or `-verbose`
    // is on, `prelim_subject::prelim_chunk_hits`).
    let gapped_elapsed = gapped_start_time
        .map(|start| start.elapsed())
        .unwrap_or_default();
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:3917-3922
    if let Some(timing) = timing_ref {
        timing.gapped_ns.fetch_add(
            gapped_elapsed.as_nanos() as u64,
            std::sync::atomic::Ordering::Relaxed,
        );
        timing.gapped_calls.fetch_add(
            dbg_gapped_calls as u64,
            std::sync::atomic::Ordering::Relaxed,
        );
        // No NCBI counterpart: a search of the chunk again takes the count back (`diag_spec.rs`).
        if gapped.batch_calls.is_none() {
            diag_hash.note_gapped(dbg_gapped_calls as u64);
        }
    }
    if verbose {
        verbose_gapped_line(
            gapped_elapsed,
            dbg_gapped_calls,
            dbg_containment_skipped,
            total_ungapped,
        );
    }

    let x_purged = x_grouped_hits.is_some();
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:488-491
    #[expect(
        clippy::drain_collect,
        reason = "without reuse the scratch keeps its buffer for the next chunk; mem::take would hand the buffer away and allocate again"
    )]
    let mut chunk_prelim_hits: Vec<PrelimHit> = if let Some(hits) = x_grouped_hits {
        hits
    } else if reuse_prelim_hits {
        std::mem::take(prelim_hits)
    } else {
        prelim_hits.drain(..).collect()
    };
    if !chunk_prelim_hits.is_empty() {
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:4058-4088
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:540-557
        // NCBI purges redundant preliminary score-only gapped HSPs
        // before subject chunk offset adjustment and final traceback.
        // With LOSAT_X_QGROUPPAR the queries' lists were purged by their tasks. The same stable
        // sort runs on the pool where the other threads have nothing to do; a thread that shares
        // the pool with other subjects or chunks sorts alone, since a wait in the pool could
        // start one of those on top of this one.
        if !x_purged {
            chunk_prelim_hits = purge_prelim_hits_with_common_endpoints(chunk_prelim_hits);
        }
        if x_purged && reuse_prelim_hits && !use_parallel {
            x_qgroup_par::sort_stable(
                parallel_pool,
                &mut chunk_prelim_hits,
                score_compare_prelim_hits,
            );
        } else {
            sort_prelim_hits_by_score(&mut chunk_prelim_hits);
        }
        for hit in chunk_prelim_hits.iter_mut() {
            hit.prelim_ss = hit.prelim_ss.saturating_add(chunk.offset);
            hit.prelim_se = hit.prelim_se.saturating_add(chunk.offset);
            hit.seed_ss = hit.seed_ss.saturating_add(chunk.offset);
        }
    }
    chunk_prelim_hits
}

#[cfg(all(
    test,
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
#[path = "prelim_hsp_list_tests.rs"]
mod tests;
