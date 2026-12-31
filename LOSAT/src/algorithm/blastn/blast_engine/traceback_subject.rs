//! The blastn traceback of one subject (`traceback_subject`, `search_subject`'s traceback stage):
//! the HSPs that the preliminary stage kept, the subject's letters in blastna, which the traceback
//! aligns on (`traceback_subject_blastna`), then the traceback of the kept HSPs
//! (`traceback_list::traceback_subject_hits`), or that of an ungapped (`-ungapped`) search, which
//! aligns nothing (`ungapped_traceback_hits`).
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_traceback.c:1521-1713 (one subject of
//! the loop of `BLAST_ComputeTraceback_MT`), of which :1526-1528,1556-1573 fetch the subject for
//! the traceback and :1691-1696 keep the preliminary HSPs of a search without a traceback.
//!
//! This module is a child of `run` for the types it keeps private (`BlastnSubjectRef`,
//! `SubjectCtx`, `PrelimHit`, `SubjectScratch`, `SubjectHits`, the e-value helpers).
//! `traceback_subject` is the statements of `search_subject`'s traceback side, in their order;
//! what it reads of a batch is `TraceBatch` (or `special_subject`'s copy with the statistics of
//! each subject), and what `search_subject` read of the call is `SubjectCtx`. The values the
//! other two functions read are the fields of `traceback_finish::TracebackCtx`, which
//! `traceback_subject` builds.

use super::traceback_finish::TracebackCtx;
use super::traceback_hsp::x_trace_read_span;
use super::{
    adjust_blastn_offsets, calculate_blastn_context_statistics, database, encode_iupac_to_blastna,
    traceback_list, ungapped, x_blastna_into_pool, x_bn_tb_range, x_fence, x_tb_range_min,
    BlastnHsp, BlastnSubjectRef, BlastnTiming, ContextKarlin, GapAlignScratch, PrelimHit,
    QueryContext, SubjectCtx, SubjectHits, SubjectScratch,
};
use crate::algorithm::blastn::alignment::gapped::BlastnaMatrix;
use crate::algorithm::blastn::x_subject_store::x_record_blastna_ranges;
use crate::algorithm::common::database::x_partial_ranges_held;
use crate::seqdb::BasePieces;
use crate::utils::threading::SearchPool;
use indicatif::ProgressBar;

/// What the traceback of a subject reads of its batch, in groups below. Built once per batch by
/// `search_query_batch`, beside `prelim_subject::PrelimBatch`, with the names there (the types
/// that `TracebackCtx`, `traceback_list::TraceSchedule` and `traceback_list::TraceDrive` take);
/// with the statistics of each subject also once per subject, by `SubjectPasses::special_subject`:
/// a copy with the subject's own cutoffs (and, in an `-ungapped` search, spaces). Every field is a
/// shared reference or a `Copy` value, so the struct is `Sync`, as `search_subject`, which reads
/// it, must be.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_traceback.c:1436-1440
/// (`BLAST_ComputeTraceback_MT`'s parameters)
/// The schedule on the pool, the progress bar and the diagnostics have no NCBI counterpart.
pub(super) struct TraceBatch<'a> {
    /// The shortest subject that the preliminary stage searches (`prelim_subject::
    /// shortest_subject`): a shorter one has no HSPs to trace.
    pub(super) shortest_subject: usize,
    /// The queries: each context's letters with and without the query's masks, each query's
    /// length, the length of the concatenated query (the interval tree's bounds), the Karlin
    /// blocks by context and whether an e-value is rounded down from its score.
    pub(super) encoded_queries_blastna: &'a Vec<&'a [u8]>,
    pub(super) encoded_queries_nomask: &'a [&'a [u8]],
    /// The same letters concatenated, with masks (`PrelimBatch::encoded_query_concat_blastna`,
    /// NCBI's `query_blk->sequence`) and without (`PrelimBatch::encoded_query_concat_nomask`,
    /// `query_blk->sequence_nomask`): what the greedy traceback, the reevaluation and the
    /// identities read at an HSP's offsets, which can lie outside its context
    /// (`ContextQuery`).
    pub(super) encoded_query_concat_blastna: &'a [u8],
    pub(super) encoded_query_concat_nomask: &'a [u8],
    pub(super) query_lengths: &'a [usize],
    pub(super) query_concat_length: usize,
    pub(super) search_karlin_ref: &'a Vec<ContextKarlin>,
    pub(super) round_down_evalue_score: bool,
    /// The queries' contexts (as `PrelimBatch` holds them), each context's effective
    /// search space, cutoff and hit-saving cutoff (`batch_setup::batch_cutoffs`: the setup's; in
    /// an `-ungapped` search, which has no traceback, the preliminary stage's, `PrelimBatch`'s; in
    /// `special_subject`'s copy the subject's own cutoffs), and the LOSAT_TIMING counters (`None`
    /// when timing is off).
    pub(super) query_contexts: &'a [QueryContext],
    pub(super) query_eff_searchsp: &'a Vec<i64>,
    pub(super) cutoff_scores: &'a Vec<i32>,
    pub(super) hit_saving_cutoff_scores: &'a Vec<i32>,
    pub(super) timing_ref: Option<&'a BlastnTiming>,
    /// The alignment: the score matrix, the reward and penalty, the gap costs, the X-dropoff of the
    /// traceback and the aligner (dynamic programming or greedy).
    pub(super) score_matrix: &'a BlastnaMatrix,
    pub(super) reward: i32,
    pub(super) penalty: i32,
    pub(super) gap_open: i32,
    pub(super) gap_extend: i32,
    pub(super) x_drop_final: i32,
    pub(super) use_dp: bool,
    /// The hit-saving options: the minimum percent identity, the interval tree's diagonal
    /// separation and the e-value threshold.
    pub(super) percent_identity: f64,
    pub(super) min_diag_separation: i32,
    pub(super) evalue_threshold: f64,
    /// The schedule on the pool: whether the speculative batches may run, the rule of
    /// LOSAT_X_GREEDYSPEC (kept as its `x_reach!` key), the look-ahead window (`None` when the
    /// helpers do not run), the threads and the pool, and the query group tasks
    /// (LOSAT_X_QGROUPPAR).
    pub(super) speculative_traceback: bool,
    pub(super) x_greedy_spec: bool,
    pub(super) x_ahead_window: Option<usize>,
    pub(super) num_threads: usize,
    pub(super) parallel_pool: &'a SearchPool<'a>,
    pub(super) x_qgroup_batch: bool,
    /// The progress bar (one step per subject traced) and the diagnostics: BLEMIR_DEBUG,
    /// LOSAT_DEBUG_BLASTN and the trace lines (`blastn_trace`).
    pub(super) progress_bar: &'a Option<ProgressBar>,
    pub(super) debug_mode: bool,
    pub(super) blastn_debug: bool,
    pub(super) blastn_trace_enabled: bool,
}

/// The traceback of one subject, `search_subject`'s traceback stage: the early return of a subject
/// shorter than a word and the debug line of its cutoffs (each stage has its own: the preliminary
/// stage reads a database sequence's masks before them); the HSPs that the preliminary stage kept
/// (`kept`, copied into the list this function owns); if there are any, the subject's letters in
/// blastna (`traceback_subject_blastna`) and the values the traceback reads (`TracebackCtx`); then
/// an ungapped search's hits (`ungapped_traceback_hits`), or the interval tree set to the
/// subject's bounds and the traceback of the kept HSPs with the purges and the final list
/// (`traceback_list::traceback_subject_hits`), its debug line, and the lengths of its edit scripts
/// and alignments and its time (LOSAT_TIMING). The hits go to `subject_hits`; the progress bar
/// moves on by one, unless a fence dropped the trace. `subject_ctx` is what `search_subject` read of
/// the call after its early return without a valid context.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_traceback.c:1526,1632-1633,1644,1691-1695,1701-1706
/// (one subject of the loop of `BLAST_ComputeTraceback_MT`, :1521-1713)
/// The progress bar has no NCBI counterpart.
pub(super) fn traceback_subject<const UNGAPPED: bool>(
    batch: &TraceBatch<'_>,
    subject_ctx: &SubjectCtx<'_>,
    subject: BlastnSubjectRef<'_>,
    kept: &Vec<PrelimHit>,
    gap_scratch: &mut GapAlignScratch,
    subject_scratch: &mut SubjectScratch,
    subject_hits: &mut Option<SubjectHits>,
) {
    let &TraceBatch {
        shortest_subject,
        encoded_queries_blastna,
        encoded_queries_nomask,
        encoded_query_concat_blastna,
        encoded_query_concat_nomask,
        query_lengths,
        query_concat_length,
        search_karlin_ref,
        round_down_evalue_score,
        score_matrix,
        reward,
        penalty,
        gap_open,
        gap_extend,
        x_drop_final,
        use_dp,
        percent_identity,
        min_diag_separation,
        evalue_threshold,
        speculative_traceback,
        x_greedy_spec,
        x_ahead_window,
        num_threads,
        parallel_pool,
        x_qgroup_batch,
        progress_bar,
        debug_mode,
        blastn_debug,
        blastn_trace_enabled,
        query_contexts,
        query_eff_searchsp,
        cutoff_scores,
        hit_saving_cutoff_scores,
        timing_ref,
    } = batch;
    let &SubjectCtx {
        s_idx,
        s_id,
        s_len_full,
    } = subject_ctx;
    let timing_enabled = timing_ref.is_some();
    // EXPERIMENT (LOSAT_X_BNTBRANGE): set when a traceback alignment, or the re-evaluation's
    // extension where that counts, met a fence.
    let x_fenced = subject.x_fenced;
    let x_walk_fenced = subject.x_walk_fenced;
    let x_walk_ends = subject.x_walk_ends;
    // A subject that the preliminary stage did not search kept nothing; returning here keeps its
    // debug line off, as before.
    if s_len_full < shortest_subject {
        return;
    }

    // BLASTN debug: Log cutoff scores for this query-subject pair
    if blastn_debug {
        subject_ctx.debug_cutoffs(cutoff_scores);
    }

    let mut combined_prelim_hits: Vec<PrelimHit> = Vec::new();
    // The traceback of the HSPs that the preliminary stage kept (`search_subjects`).
    combined_prelim_hits.clone_from(kept);
    if combined_prelim_hits.is_empty() {
        return;
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_traceback.c:358-373
    let traceback_start = if timing_enabled {
        Some(std::time::Instant::now())
    } else {
        None
    };

    let hits = &mut subject_scratch.hits;
    hits.clear();
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_traceback.c:1567-1573 (the
    // subject of the traceback, `traceback_subject_blastna`). The letters made for it are this
    // buffer's, which lives as long as `s_seq_blastna` is read.
    let mut s_seq_blastna_vec: Vec<u8> = Vec::new();
    let s_seq_blastna = traceback_subject_blastna(subject, parallel_pool, &mut s_seq_blastna_vec);

    // The values the traceback reads (`traceback_subject.rs`, `traceback_hsp.rs` and
    // `traceback_finish.rs`), for the query group tasks, the look-ahead helpers and the
    // speculative batch's jobs on the pool as for the owner thread.
    let traceback_ctx = TracebackCtx {
        timing_ref,
        timing_enabled,
        blastn_trace_enabled,
        s_idx,
        s_id,
        s_seq_blastna,
        x_fenced,
        x_walk_fenced,
        x_walk_ends,
        encoded_queries_blastna,
        encoded_queries_nomask,
        encoded_query_concat_blastna,
        encoded_query_concat_nomask,
        query_contexts,
        query_lengths,
        cutoff_scores,
        hit_saving_cutoff_scores,
        query_eff_searchsp,
        search_karlin_ref,
        round_down_evalue_score,
        reward,
        penalty,
        gap_open,
        gap_extend,
        x_drop_final,
        score_matrix,
        use_dp,
        percent_identity,
        min_diag_separation,
        evalue_threshold,
    };

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_traceback.c:1526,1701-1706
    // The traceback of an ungapped (`-ungapped`) search aligns nothing and purges nothing
    // (`ungapped_traceback_hits`); a subject with hits gives them to the results.
    if UNGAPPED {
        let final_hits = ungapped_traceback_hits(&traceback_ctx, &combined_prelim_hits);
        if !final_hits.is_empty() {
            *subject_hits = Some(SubjectHits::Mixed(final_hits));
        }
        if let Some(bar) = progress_bar.as_ref() {
            bar.inc(1);
        }
        return;
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_traceback.c:371-373
    // The tree is the scratch's (`x_tree`), given this subject's ranges.
    let interval_tree = &mut subject_scratch.x_tree;
    interval_tree.reset_with_bounds(
        0,
        (query_concat_length + 1) as i32,
        0,
        (s_len_full + 1) as i32,
    );
    let mut traceback_edit_script_lengths: Vec<u32> = Vec::new();
    let mut traceback_alignment_lengths: Vec<u32> = Vec::new();

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_traceback.c:375
    // What schedules the traceback loop of a list (`traceback_list::trace_hsp_list`) on the
    // pool: the speculative batches and the look-ahead helpers of the owner's loop.
    // No NCBI counterpart: scheduling only (NCBI runs the loop on one thread).
    let trace_schedule = traceback_list::TraceSchedule {
        speculative_traceback,
        x_greedy_spec,
        x_ahead_window,
        num_threads,
        parallel_pool,
    };

    // =================================================================
    // NCBI POST-GAPPED PROCESSING
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_traceback.c:633-692
    // =================================================================

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_traceback.c:1632-1633,1644
    // The traceback of the subject's kept HSPs (`traceback_list::traceback_subject_hits`): the
    // traceback loop, the purges and the final list, per query on the pool (LOSAT_X_QGROUPPAR)
    // or over the subject's list on this thread with the subject's scratch.
    let prelim_hits = &mut combined_prelim_hits;
    let (final_hits, [hits_step1, hits_step2, hits_step3, hits_step4, final_tree_hit_count]) =
        traceback_list::traceback_subject_hits(
            &traceback_ctx,
            &trace_schedule,
            &traceback_list::TraceDrive {
                x_qgroup_batch,
                query_concat_length,
                s_len_full,
            },
            prelim_hits,
            traceback_list::TraceListState {
                interval_tree,
                gap_scratch,
                greedy_align_scratch: &mut subject_scratch.greedy_align_scratch,
                x_spec_scratch: Some(&mut subject_scratch.x_spec_scratch),
                hits,
                traceback_edit_script_lengths: &mut traceback_edit_script_lengths,
                traceback_alignment_lengths: &mut traceback_alignment_lengths,
            },
        );
    prelim_hits.clear();

    // Phase 2 debug output
    if debug_mode || blastn_debug {
        let phase2_tree_removed = hits_step4 - final_tree_hit_count;
        let evalue_removed = final_tree_hit_count.saturating_sub(final_hits.len());
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_traceback.c:234-246
        // Report tree containment and the later E-value reap as separate
        // phases, preserving the same ordering as NCBI traceback cleanup.
        crate::report::ostream::diag_line!(
                "[DEBUG] Phase 2 breakdown: step1(extract)={}, step2(purge1)={} (-{}), step3(reeval)={} (-{}), step4(purge2)={} (-{}), step6(tree)={} (-{}), evalue_reap={} (-{})",
                hits_step1,
                hits_step2, hits_step1 - hits_step2,
                hits_step3, hits_step2 - hits_step3,
                hits_step4, hits_step3 - hits_step4,
                final_tree_hit_count, phase2_tree_removed,
                final_hits.len(), evalue_removed
            );
    }

    if !final_hits.is_empty() {
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_traceback.c:633-692 (post-gapped processing is per-subject)
        *subject_hits = Some(final_hits);
    }
    if let Some(timing) = timing_ref {
        timing.record_traceback_lengths(
            std::mem::take(&mut traceback_edit_script_lengths),
            std::mem::take(&mut traceback_alignment_lengths),
        );
    }
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_traceback.c:358-373
    if let Some(timing) = timing_ref {
        if let Some(traceback_start) = traceback_start {
            let elapsed_ns = traceback_start.elapsed().as_nanos() as u64;
            timing
                .traceback_ns
                .fetch_add(elapsed_ns, std::sync::atomic::Ordering::Relaxed);
            timing
                .traceback_calls
                .fetch_add(1, std::sync::atomic::Ordering::Relaxed);
        }
    }
    // A trace dropped for a fence is made again, and that one counts.
    if x_fence::x_fenced(x_fenced) {
        return;
    }
    if let Some(bar) = progress_bar.as_ref() {
        bar.inc(1);
    }
}

/// The subject's BLASTNA letters as its traceback reads them: all of them, or, of a long subject
/// decoded in the ranges of its kept HSPs (`database::traceback_listed`, `trace_record`), the pieces
/// of the sequence that hold the ranges and every letter that the alignment of a kept HSP can read
/// (`traceback_hsp::x_trace_read_span`). The offsets of the traceback are the whole subject's; each
/// call on the letters takes the piece it reads and that piece's first offset (`piece`, `around`).
///
/// No NCBI counterpart: NCBI's partial fetch allocates the whole length and writes the slices
/// (seqdbvol.cpp:1541-1600), so its pages outside them are never touched; in WebAssembly the
/// allocator writes every byte it gives.
#[derive(Clone, Copy)]
pub(super) struct TracedLetters<'a> {
    length: usize,
    letters: &'a [u8],
    pieces: Option<&'a BasePieces>,
}

impl<'a> TracedLetters<'a> {
    pub(super) fn whole(letters: &'a [u8]) -> Self {
        TracedLetters {
            length: letters.len(),
            letters,
            pieces: None,
        }
    }

    /// The `pieces` of a subject of `length` letters, one after another in `letters`.
    pub(super) fn in_pieces(length: usize, letters: &'a [u8], pieces: &'a BasePieces) -> Self {
        TracedLetters {
            length,
            letters,
            pieces: Some(pieces),
        }
    }

    /// The length of the whole subject.
    pub(super) fn len(&self) -> usize {
        self.length
    }

    /// The number of the piece that holds `[from, to)`; `None` where no piece does: that counts as a
    /// fence that this thread met (`alignment::x_fence`), and where the result is needed the caller
    /// marks the sequence as for one. The whole subject is one piece.
    pub(super) fn piece_with(&self, from: usize, to: usize) -> Option<usize> {
        let Some(pieces) = self.pieces else {
            return Some(0);
        };
        let held = pieces.piece_with(from, to);
        if held.is_none() {
            x_fence::x_fence_met();
        }
        held
    }

    /// As `piece_with`, for a range that `piece` most likely holds (it meets one that `piece`
    /// holds): no search then.
    #[inline]
    pub(super) fn piece_with_from(&self, piece: usize, from: usize, to: usize) -> Option<usize> {
        match self.pieces {
            Some(pieces) if !pieces.covers(piece, from, to) => self.piece_with(from, to),
            _ => Some(piece),
        }
    }

    /// The letters of the piece `piece` (`piece_with`) and the subject offset of the first of them.
    #[inline]
    pub(super) fn piece(&self, piece: usize) -> (&'a [u8], usize) {
        match self.pieces {
            None => (self.letters, 0),
            Some(pieces) => pieces.letters(self.letters, piece),
        }
    }

    /// The letters of the piece that holds `[from, to)` and the subject offset of the first of them
    /// (`piece_with`, `piece`).
    pub(super) fn around(&self, from: usize, to: usize) -> Option<(&'a [u8], usize)> {
        self.piece_with(from, to).map(|piece| self.piece(piece))
    }
}

/// The subject's letters in blastna for its traceback: a database sequence's own, a record's
/// in the ranges of its HSPs (`trace_record`), or the letters made into `s_seq_blastna_vec`, which
/// the caller keeps while it reads them.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_traceback.c:1528, 1567-1573
/// The traceback fetches the uncompressed (blastna) subject of each subject with
/// preliminary HSPs; the preliminary stage reads only the packed one. The blastna letters
/// are made here, for this subject only, instead of being kept for every subject of the
/// search. A database sequence comes with its blastna letters, read with its
/// ambiguity codes (`database::traceback_listed`).
pub(super) fn traceback_subject_blastna<'v>(
    subject: BlastnSubjectRef<'v>,
    parallel_pool: &SearchPool<'_>,
    s_seq_blastna_vec: &'v mut Vec<u8>,
) -> TracedLetters<'v> {
    match (subject.blastna, subject.store) {
        (Some(blastna), _) => blastna,
        // EXPERIMENT (LOSAT_X_BNSTORE): made from the packed subject, on the threads of the
        // pool (one thread decoding a long subject left the others waiting at every batch).
        (None, Some(store)) => {
            *s_seq_blastna_vec = Vec::new();
            x_blastna_into_pool(store, s_seq_blastna_vec, parallel_pool);
            TracedLetters::whole(s_seq_blastna_vec)
        }
        (None, None) => {
            *s_seq_blastna_vec = encode_iupac_to_blastna(
                subject
                    .letters
                    .expect("a subject reaches the traceback with its letters"),
            );
            TracedLetters::whole(s_seq_blastna_vec)
        }
    }
}

/// `trace` of one subject whose kept HSPs are `kept` (`traceback_subject` with the values of its
/// caller).
///
/// EXPERIMENT (LOSAT_X_BNTBRANGE): a record of a subject set of at least `x_tb_range_min` bases is
/// traced on its letters in the ranges of its kept HSPs only (`x_hsp_spans`), after a fence once
/// more on the ranges of what their alignments can read (`x_read_spans`), and after a fence there on
/// its whole letters, each time from `kept`: as a database's sequence is where NCBI fetches it whole
/// (`database::traceback_listed` without `partial`, which also says why a trace that meets no fence
/// gives what the whole subject gives). So a fence that stops the re-evaluation's extension counts
/// on both ranges. The traceback of an `-ungapped` search reads only the HSPs.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_traceback.c:1640-1688 (the same for a
/// database's sequence; NCBI has a `-subject` record whole)
pub(super) fn trace_record<const UNGAPPED: bool, R>(
    subject: BlastnSubjectRef<'_>,
    kept: &[PrelimHit],
    query_contexts: &[QueryContext],
    pool: &SearchPool<'_>,
    mut trace: impl FnMut(BlastnSubjectRef<'_>) -> R,
) -> R {
    if !x_record_in_ranges(&subject, kept) {
        return trace(subject);
    }
    let length = subject.length;
    let mut record = RecordLetters::with_room(length);
    let spans = x_hsp_spans(kept);
    let reads = match UNGAPPED {
        true => spans.clone(),
        false => x_read_spans(kept, query_contexts, length),
    };
    // The trace on the ranges of `spans`, or `None` after a fence; the ranges, and the bases held.
    let mut in_ranges = |spans: Vec<(usize, usize)>| {
        record.decode(&subject, spans, reads.clone(), pool);
        let fenced = std::sync::atomic::AtomicBool::new(false);
        let traced = trace(BlastnSubjectRef {
            blastna: Some(record.traced()),
            x_fenced: Some(&fenced),
            x_walk_fenced: Some(&fenced),
            ..subject
        });
        let traced = (!fenced.into_inner()).then_some(traced);
        (
            traced,
            std::mem::take(&mut record.ranges),
            record.letters.len(),
        )
    };
    let (mut traced, ranges, held) = in_ranges(spans);
    let (mut again, mut held) = (None, [held, 0]);
    if traced.is_none() {
        let (second, ranges, bases) = in_ranges(reads.clone());
        (traced, again, held[1]) = (second, Some(ranges), bases);
    }
    if database::x_tb_range_log() {
        database::x_tb_range_count(length, &ranges, again.as_deref(), held, traced.is_none());
    }
    // The whole letters take the room of the ranges' buffer.
    drop(record);
    traced.unwrap_or_else(|| trace(subject))
}

/// EXPERIMENT (LOSAT_X_BNTBRANGE): the letters of a subject set's record in the ranges of its HSPs
/// (`x_record_blastna_ranges`), in a buffer with room for the whole record that is written only as
/// far as the ranges need: allocated where the whole letters would be, at their size, it lies where
/// they would lie, and touches no memory that they would not. A buffer of the ranges' own size, which
/// differs from one query batch to the next, moved the search's other tables in the heap: max RSS
/// rose by 4 MB (all fruit fly cDNAs against one chromosome arm, one thread).
pub(super) struct RecordLetters {
    length: usize,
    ranges: Vec<(usize, usize)>,
    letters: Vec<u8>,
    pieces: BasePieces,
}

impl RecordLetters {
    /// No letters yet, with room for those of a record of `length` bases.
    pub(super) fn with_room(length: usize) -> Self {
        RecordLetters {
            length,
            ranges: Vec::new(),
            letters: Vec::with_capacity(length),
            pieces: BasePieces::new(Vec::new(), length),
        }
    }

    /// The letters of the record `subject` in the ranges of `spans` (one for each HSP), in pieces
    /// that hold these and what is read for each HSP (`reads`; `x_partial_ranges_held`), in place of
    /// those before.
    pub(super) fn decode(
        &mut self,
        subject: &BlastnSubjectRef<'_>,
        spans: Vec<(usize, usize)>,
        reads: Vec<(usize, usize)>,
        pool: &SearchPool<'_>,
    ) {
        let (ranges, held) = x_partial_ranges_held(spans, reads, self.length);
        self.ranges = ranges;
        self.pieces = BasePieces::new(held, self.length);
        x_record_blastna_ranges(
            subject.store,
            subject.letters,
            self.length,
            &self.ranges,
            &self.pieces,
            pool,
            &mut self.letters,
        );
    }

    pub(super) fn traced(&self) -> TracedLetters<'_> {
        TracedLetters::in_pieces(self.length, &self.letters, &self.pieces)
    }
}

/// EXPERIMENT (LOSAT_X_BNTBRANGE): whether the record `subject` of a subject set is decoded in the
/// ranges of its HSPs `hits` only. Its whole letters are read of a record below `x_tb_range_min`
/// bases, with no HSP, and with the switch at `0`. `false` too for a database's sequence, which
/// comes with its letters or has none here (`database::traceback_listed` and
/// `BlastnDatabase::with_blastna` decode it).
pub(super) fn x_record_in_ranges(subject: &BlastnSubjectRef<'_>, hits: &[PrelimHit]) -> bool {
    let record = subject.store.is_some() || subject.letters.is_some();
    if !record || subject.blastna.is_some() || hits.is_empty() || !x_bn_tb_range() {
        return false;
    }
    let in_ranges = subject.length >= x_tb_range_min();
    crate::utils::xreach::x_reach!("LOSAT_X_BNTBRANGE", in_ranges);
    in_ranges
}

/// The spans `[from, to)` of the HSPs `hits` on their subject.
pub(super) fn x_hsp_spans(hits: &[PrelimHit]) -> Vec<(usize, usize)> {
    hits.iter()
        .map(|hit| (hit.prelim_ss, hit.prelim_se))
        .collect()
}

/// EXPERIMENT (LOSAT_X_BNTBRANGE): what the alignment of each of the HSPs `kept` can read of a
/// subject of `length` bases (`traceback_hsp::x_trace_read_span`): what the buffer of a subject
/// decoded in ranges holds, and the ranges of the second trace of one whose first trace met a
/// fence.
pub(super) fn x_read_spans(
    kept: &[PrelimHit],
    query_contexts: &[QueryContext],
    length: usize,
) -> Vec<(usize, usize)> {
    kept.iter()
        .map(|hit| {
            let query_len = query_contexts[hit.context_idx as usize].len as i32;
            x_trace_read_span(hit, query_len, length)
        })
        .collect()
}

/// The hits of the traceback of an ungapped (`-ungapped`) search on one subject: it aligns
/// nothing and purges nothing. The HSPs the preliminary stage kept (re-evaluated, with their
/// e-values) become the subject's hits in the kept order, with the identities counted again on
/// the subject's BLASTNA letters (the ranges the traceback decoded include the HSPs').
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_traceback.c:1526,1691-1696
pub(super) fn ungapped_traceback_hits(
    traceback_ctx: &TracebackCtx<'_>,
    combined_prelim_hits: &[PrelimHit],
) -> Vec<BlastnHsp> {
    let &TracebackCtx {
        s_idx,
        s_seq_blastna,
        x_fenced,
        encoded_query_concat_nomask,
        query_eff_searchsp,
        search_karlin_ref,
        round_down_evalue_score,
        query_lengths,
        ..
    } = traceback_ctx;

    let mut final_hits: Vec<BlastnHsp> = Vec::with_capacity(combined_prelim_hits.len());
    for prelim in combined_prelim_hits.iter() {
        let context_idx = prelim.context_idx as usize;
        let length = (prelim.prelim_qe - prelim.prelim_qs) as usize;
        // In the concatenated letters from NCBI's start, which an HSP that NCBI keeps outside its
        // context has outside it (`ungapped_subject_stage`).
        let Some((s_seq, s_first)) =
            s_seq_blastna.around(prelim.prelim_ss, prelim.prelim_ss + length)
        else {
            x_fence::x_fence_set(x_fenced);
            continue;
        };
        let matches = ungapped::count_identities_ungapped(
            encoded_query_concat_nomask,
            s_seq,
            (prelim.query_context_offset as isize + prelim.prelim_qs as isize) as usize,
            prelim.prelim_ss - s_first,
            length,
        );
        let eff_searchsp = query_eff_searchsp[context_idx];
        let (bit_score, eval) = calculate_blastn_context_statistics(
            prelim.prelim_score,
            &search_karlin_ref[context_idx].gapped,
            eff_searchsp,
            round_down_evalue_score,
        );
        let identity = if length > 0 {
            ((matches as f64 / length as f64) * 100.0).min(100.0)
        } else {
            0.0
        };
        let query_length = query_lengths[prelim.query_idx as usize];
        let (hit_q_start, hit_q_end, hit_s_start, hit_s_end) = adjust_blastn_offsets(
            prelim.prelim_qs,
            prelim.prelim_qe,
            prelim.prelim_ss,
            prelim.prelim_se,
            query_length,
            prelim.query_frame,
        );
        final_hits.push(BlastnHsp {
            identity,
            length,
            mismatch: length - matches,
            gapopen: 0,
            q_start: hit_q_start,
            q_end: hit_q_end,
            s_start: hit_s_start,
            s_end: hit_s_end,
            e_value: eval,
            bit_score,
            num_ident: matches,
            query_frame: prelim.query_frame,
            query_length,
            q_idx: prelim.query_idx,
            s_idx: s_idx as u32,
            raw_score: prelim.prelim_score,
            internal_q_offset_0: prelim.prelim_qs,
            internal_q_end_0: prelim.prelim_qe,
            internal_s_offset_0: prelim.prelim_ss,
            internal_s_end_0: prelim.prelim_se,
            internal_query_context_offset: prelim.query_context_offset,
            gap_info: None,
            num_positives: matches,
        });
    }
    final_hits
}
