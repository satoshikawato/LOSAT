//! BLASTP search coordination and execution
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c

use crate::blastinput::coded_subjects::{CodedLetters, CodedOnce, FastaSubjects};
use crate::utils::glibc_fma_libm::GlibcLibm;
use anyhow::{bail, Context, Result};
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
use rayon::prelude::*;
use std::io::Write;
use std::sync::{
    atomic::{AtomicU64, Ordering as AtomicOrdering},
    Arc,
};
use std::time::Instant;

use crate::algorithm::blastn::blast_engine::QueryReading;
use crate::algorithm::blastn::interval_tree::{BlastIntervalTree, TreeHsp};
use crate::algorithm::common::db_mask_search::SearchMask;
use crate::algorithm::common::hard_chunk_walk::{HardTable, NcbiStart};
use crate::algorithm::common::query_batch_tables::QueryBatchTables;
use crate::algorithm::tblastx::blast_aascan::{
    s_blast_aa_scan_subject_one_range, BlastOffsetPair as OffsetPair,
};
use crate::algorithm::tblastx::blast_extend::DiagStruct;
use crate::algorithm::tblastx::lookup::compressed::x_clut_direct::{
    x_bp_build_compressed_lookup, x_bp_build_compressed_lookup_of, x_bpclut_on, x_bpffill_on,
    XCompressedLookup, XFlatCompressedLookup, X_BLASTP, X_BLASTP_MATRIX,
};
use crate::algorithm::tblastx::lookup::compressed::BlastCompressedAaLookupTable;
use crate::algorithm::tblastx::lookup::{
    x_bp_build_ncbi_lookup, x_bp_build_ncbi_lookup_as, BackboneCell16, BlastAaLookupTable,
    QueryContext, TableWords, XBpLookup,
};
use crate::algorithm::tblastx::ncbi_cutoffs::{gap_trigger_raw_score, x_drop_raw_score};
use crate::algorithm::tblastx::translation::QueryFrame;
use crate::api::local_blast::{FormatObserver, FormatProbe, HspIndex, OutputSink, ReportOutputs};
use crate::api::QueryEnd;
use crate::blastinput::fasta_reader::FastaRecord;
use crate::blastinput::query_batch::QueryScopeSpan;
use crate::blastinput::seq_range;
use crate::common::{GapEditOp, Hit};
use crate::config::ScoringMatrix;
use crate::core::composition_adjustment::adjust_scores::BlastCompositionWorkspace;
use crate::core::composition_adjustment::redo_alignment::BlastCompoAdjustMode;
use crate::report::row_letters::RowSide;
use crate::report::subject_titles::SubjectTitles;
use crate::report::{
    write_blastp_pairwise_report, BlastpPairwiseReport, OutputFormat, PairwiseConfig, PairwiseHit,
    ReportContext,
};
use crate::stats::compute_blosum62_ideal_karlin_params;
use crate::stats::karlin::evalue_from_raw_score_with_log_k;
use crate::stats::search_space::SearchSpace;
use crate::stats::{
    blast_spouge_etos, blast_spouge_stoe, lookup_protein_gumbel_params,
    lookup_protein_params_ungapped, BlastGumbelBlk, KarlinParams,
};
use crate::utils::matrix::standard_score;

// `-best_hit_overhang` / `-best_hit_score_edge` (series NP, O6a-2): the best hit writer and pipe.
mod besthit;
mod culling;
mod database;
pub(crate) use database::HeldBlastp;
// `-db_soft_mask` and `-db_hard_mask` (series NP, M4b): the kernels of a masked database search,
// chosen once per call in place of the kernel (`prelim_run::run_preliminary_with`).
mod db_masked;
// What the replay of the parallel redo's windows (`x_redo_par.rs`, built where they run) reads of
// the one-thread loop's Smith-Waterman redo: the marks of the lists that the redo's fetch excludes
// and the loop's reader of a query's marks, the errors of a batch and of a match (with the refusal
// or the warning of a header read before them), and the notes they read (the status of a query
// batch is core's `smith_waterman_match::SwBatchStatus`, which both import).
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
pub(super) use {
    database::{FetchExcludedMatch, FetchNotes},
    redo_run::{query_fetch_excluded_reached, sw_batch_failed_after, sw_endless_after},
};
// The errors that the windows' tests expect (`x_redo_par_tests.rs`).
#[cfg(all(
    test,
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
pub(super) use redo_run::{sw_batch_failed, sw_endless, SwErrorText};
// The kernel of one subject (`BlastpPrelimKernel::search_subject`): its scan and ungapped
// extensions, then its gapped half, from the subject's letters to its HSP lists.
mod prelim_kernel;
// The scores of the chains of a query's ungapped alignments, which the gapped half drops by.
mod chain_scores;
// The preliminary stage of a call after its kernel (`run_call`): the choice of the pool and the
// call's branch (RPS-BLAST, PSSM, query blocks, a database's blocks, a subject set); the close of
// its stream and the sort of its preliminary lists.
mod prelim_run;
// EXPERIMENT (LOSAT_X_BPIHPOOL): the arrays of initial hits past NCBI's first size in one pool
// shared by the threads.
mod x_ih_pool;
// EXPERIMENT (LOSAT_X_BPHITSFLAT): a subject's preliminary HSPs grouped by query through one array
// of their positions.
mod x_hits_flat;
// EXPERIMENT (LOSAT_X_BPSUBJRUN): the parallel `-subject` loop in runs of subjects, one diagonal
// table fill per run.
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
mod x_subject_runs;
// EXPERIMENT (LOSAT_X_BPQBLOCK): the subjects' tabular IDs of the block search made once for all
// blocks (held by `x_query_blocks::XBlockSubjects`).
pub(super) mod x_subject_meta;
// `-comp_based_stats 0`: NCBI's ordinary traceback in place of the composition-based redo; the
// choice of the final hit lists where the redo does not make them (`NonRedoTraceback`); the steps
// after any traceback on the final hit lists.
mod traceback;
// The composition-based redo: its parameters of each query, its plan and its paths (`run_call`).
mod redo_run;
// `-comp_based_stats 0 -use_sw_tback` (item X4-c0): the OID-ordered Smith-Waterman redo without
// composition adjustment (one-thread loop and windowed parallel path).
mod sw_c0;
// psiblast `-in_pssm` (series PS, item PS4a): the stages of a PSSM search, reached through the
// `psi_search` hooks of `run_call` and its preliminary stage (`blast_engine/prelim_run.rs`).
mod pssm_hooks;
// psiblast `-phi_pattern` (series PS, item PS8a): the stages of a PHI-BLAST search, reached through
// the `phi` hooks of `run_call` and its preliminary stage (`blast_engine/prelim_run.rs`).
mod phi_hooks;
// rpsblast (series PR, item PS11a): the RPS engine's search, reached through the `rps_search`
// hooks of `search_cli`, `run_call` and its preliminary stage (`blast_engine/prelim_run.rs`).
mod rps_hooks;
// deltablast's domain search and conserved-domain PSSM (series PR, item PS13a).
mod delta_hooks;
pub(crate) use delta_hooks::{section_in_archive, DeltaRun, DomainFormatter, DomainRun};
// psiblast's rounds of FASTA queries (series PS, item PS5a): the round driver, reached from
// `search_after_formatter`, and the round's outcome hook of `run_call`.
mod psi_round;
#[cfg(test)]
pub(crate) use psi_round::run_delta_subjects;
// The reads of the PSSMs at the boundaries between rounds, which decide whether psiblast's archive
// goes on sharing another format's search (`LOSAT_X_PSIARCH`).
pub(crate) mod archive_reads;
// The rendered rows of the final hits a window of queries at a time, as the reports read them.
pub(super) mod query_rows;
// The setup of a call before its search: its requested reports, query frames, subjects, scoring
// values, lookup table, search spaces, cutoffs, hit lists and scan's sizes (`run_call`).
mod call_setup;
// BLASTP's split query batches and where the failures of a call's setup come when a split batch
// meets them first (`run_call`, `search_split_query_batches`, psiblast's first read).
mod split_steps;
// The warning lines of a call's queries, the checks and the prefetch of its reported subjects and
// its refusals before any format is written (`run_call`).
mod report_prep;
// The reports of a call's final hits, one function per arm of the loop over the formats
// (`run_call`).
mod report_write;
// An ungapped HSP of length 0 in the final hit lists: outfmt 1 to 4's refusal and `-subject`'s
// exception (`run_call`).
mod empty_alignments;

use super::alignment::{build_alignment_view_with_matrix, build_phi_alignment_view_with_matrix};
use super::args::{
    BlastpApp, BlastpArgs, BlastpCompositionMode, BlastpLookupTableType, ResolvedBlastpArgs,
};
use super::encoding::{
    encode_protein_query_frame_lcase, encode_protein_query_frame_soft_masked,
    encode_protein_query_frame_with_seg, encode_protein_query_frame_with_seg_timed,
    encode_protein_sequence, ncbistdaa_to_ascii, EncodedProtein,
};
use super::extension::BlastpUngappedData;
#[cfg(test)]
use super::extension::{extend_one_hit, extend_two_hit};
use super::gapalign::{
    blastp_get_start_for_gapped_alignment, blastp_score_only_gapped_alignment_with_scratch,
    BlastpGappedAlignmentMode, BlastpPreliminaryHsp, GapAlignScratch,
};
use super::hsp::{
    collect_hits_and_methods_from_hit_lists, fill_results_from_compo_heaps, reap_hsplist_by_evalue,
    BlastCompoHeap, BlastpHitList, BlastpHsp, BlastpHspList,
};
use super::kappa::{
    blastp_kappa_range_counters_env_enabled, print_blastp_kappa_range_counters,
    reset_blastp_kappa_range_counters, BlastpTraceHspTarget,
};
use super::protein_query_split::protein_query_split_sizes;
use super::x_prelim_compact::{x_expanded_lists, x_finish_compact_lists, XPrelimHsp};
// No NCBI counterpart: matches per Newton lanes prefetch in the BLASTP redo loops; it does not
// change any value NCBI computes.
const X_NEWTON_LANES_MATCHES: usize = 16;
// No NCBI counterpart: the size limit of the preliminary interval tree's grid index under
// LOSAT_X_BPTREECELLS (the tree's own limit is 1 << 16 cells); it does not change any value NCBI
// computes.
const X_BP_TREE_MAX_CELLS: usize = 1 << 14;
// No NCBI counterpart: reads the LOSAT_X_BPTREECELLS switch once; it does not change any value
// NCBI computes.
/// EXPERIMENT (LOSAT_X_BPTREECELLS): strict set (on unless `0`). The grid cells of the
/// preliminary interval tree at most, per subject.
fn x_bp_tree_max_cells() -> usize {
    static CELLS: std::sync::OnceLock<usize> = std::sync::OnceLock::new();
    *CELLS.get_or_init(|| {
        if crate::utils::xswitch::on("LOSAT_X_BPTREECELLS") {
            X_BP_TREE_MAX_CELLS
        } else {
            1 << 16
        }
    })
}
// NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_extend.h:142-155
#[derive(Clone, Copy, Debug)]
struct InitHSP {
    // NCBI BlastInitHSP::offsets.qs_offsets.{q_off,s_off}.
    q_seed_absolute: i32,
    s_seed: i32,
    // NCBI BlastInitHSP::ungapped_data payload.
    ungapped_data: BlastpUngappedData,
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:3900-3905
impl InitHSP {
    #[inline]
    fn query_end_absolute(self) -> i32 {
        self.ungapped_data.q_start + self.ungapped_data.length
    }

    #[inline]
    fn subject_end(self) -> i32 {
        self.ungapped_data.s_start + self.ungapped_data.length
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1409-1498
//
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1350
struct BlastpSubjectResult {
    subject_index: usize,
    // The lists with the compact element (`x_prelim_compact.rs`).
    x_compact_hsp_lists: Vec<(usize, BlastpHspList<XPrelimHsp>)>,
}

impl BlastpSubjectResult {
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1553-1554
    fn new(subject_index: usize) -> Self {
        Self {
            subject_index,
            x_compact_hsp_lists: Vec::new(),
        }
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1409-1554
    fn reset(&mut self, subject_index: usize) {
        self.subject_index = subject_index;
        self.x_compact_hsp_lists.clear();
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:991-1041
//
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_extend.c:109-146
/// The statistics of one subject that NCBI's preliminary search computes for a database length of
/// 0 (`BLAST_OneSubjectUpdateParameters`, `call_setup::subject_parameters`): each context's search
/// space (the preliminary e-values without the Gumbel block and the linking) and the cutoffs at
/// the subject's length (`blastp_prelim_cutoffs`: hit-saving and word cutoffs, and with psiblast's
/// `-sum_stats true` the subject's sum statistics, the lowered hit-saving cutoffs and the
/// linking's small-gap cutoff).
struct BlastpSubjectParameters {
    search_spaces: Vec<SearchSpace>,
    cutoffs: BlastpPrelimCutoffs,
}

impl BlastpSubjectParameters {
    /// The values the kernel reads of these statistics; the preliminary e-value of a subject's own
    /// statistics is the options' (`-evalue`, `run_call`'s `prelim_evalue` without the
    /// composition-based statistics' stretch).
    fn values(&self, evalue: f64) -> BlastpPrelimValues<'_> {
        BlastpPrelimValues {
            word_cutoff_scores: &self.cutoffs.word_cutoff_scores,
            hit_cutoff_scores: &self.cutoffs.hit_cutoff_scores,
            search_spaces: &self.search_spaces,
            prelim_evalue: evalue,
            sum_stats: self.cutoffs.sum_stats.as_ref(),
        }
    }
}

/// What `run_call`'s kernel (`BlastpPrelimKernel::search_subject`, `blast_engine/prelim_kernel.rs`)
/// reads of the preliminary statistics: the word and
/// hit-saving cutoffs of each context, the search spaces, the preliminary e-value and psiblast's
/// sum statistics; the setup's (made once per call) or a subject's own
/// (`BlastpSubjectParameters::values`). One pointer per subject, so that the default path reads
/// the setup's as it did before the statistics of each subject.
struct BlastpPrelimValues<'a> {
    word_cutoff_scores: &'a [i32],
    hit_cutoff_scores: &'a [i32],
    search_spaces: &'a [SearchSpace],
    prelim_evalue: f64,
    sum_stats: Option<&'a BlastpSumStats>,
}

struct BlastpSubjectScratch {
    offset_pairs: Vec<OffsetPair>,
    diag_array: Vec<DiagStruct>,
    diag_offset: i32,
    // The diagonal offset of a search with a negative `-window_size` (a search strategy's: the
    // command line takes none), which the one-hit scan of `BlastpPrelimKernel::search_subject_in_neg`
    // reads and moves in 64 bits where NCBI's `Int4` would overflow; `diag_offset` is the offset of
    // the searches with a window of 0 or more and does not move for it.
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_extend.c:36-66,162-172
    neg_offset: i64,
    // Per-batch carried diagonal rings (`QueryBatchTables`) for a multi-batch call with a negative
    // `-window_size` (`None` for every non-negative window and every single-batch call); their
    // shared 64-bit offset lives in `neg_offset`.
    neg_batches: Option<QueryBatchTables>,
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_extend.c:216-227
    init_hsps: Vec<InitHSP>,
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:3524-3527
    chaining_scores: chain_scores::ChainScores,
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:3628-3633
    chaining_keep: Vec<bool>,
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:3971-4008
    preliminary_hsp_list: Vec<BlastpPreliminaryHsp>,
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:3975-3997
    //
    // Rust tracks how many accepted preliminary HSPs belong to each query so
    // the redo path can tell when NCBI's remove/rebuild loop would leave the
    // interval tree unchanged.
    preliminary_hsp_counts_by_query: Vec<usize>,
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/hspfilter_collector.c:117-149
    preliminary_hits_by_query: Vec<Vec<BlastpPreliminaryHsp>>,
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/hspfilter_collector.c:112
    // EXPERIMENT (LOSAT_X_BPHITSFLAT): in place of `preliminary_hits_by_query`, the positions of
    // the HSPs in query order and each query's start (`x_hits_flat.rs`).
    x_hits_order: Vec<u32>,
    x_hits_starts: Vec<u32>,
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:3748-3786
    restricted_align_found: Vec<bool>,
    restricted_align_array: Vec<bool>,
    // NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_gapalign.h:69-80
    preliminary_gap_scratch: GapAlignScratch,
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:3830-3831
    preliminary_interval_tree: BlastIntervalTree,
    // `-db_soft_mask` and `-db_hard_mask`: the masked kernels' reader, plan and buffers
    // (`db_masked.rs`), made at a worker's first masked sequence; a search without them keeps
    // `None` (one word in the scratch).
    db_mask: Option<Box<db_masked::BlastpMaskScratch>>,
    // What the search counted of the sequences since the count was last taken (PHI-BLAST's pattern
    // hits, `phi_hooks::phi_prelim`): a database's drivers take it after each block
    // (`ScanEnd::counted`).
    counted: u64,
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1633-1681
//
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1409-1554
struct BlastpTiming {
    query_encoding_ns: AtomicU64,
    subject_encoding_ns: AtomicU64,
    lookup_ns: AtomicU64,
    scan_ungapped_ns: AtomicU64,
    scan_ungapped_calls: AtomicU64,
    preliminary_gapped_ns: AtomicU64,
    preliminary_gapped_calls: AtomicU64,
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:3955-4009
    preliminary_exact_retry_count: AtomicU64,
    preliminary_retry_removed_hsps: AtomicU64,
    preliminary_interval_tree_rebuilds: AtomicU64,
    preliminary_interval_tree_rebuild_nodes: AtomicU64,
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:2478-2525
    preliminary_endpoint_duplicates_purged: AtomicU64,
    prelim_merge_sort_ns: AtomicU64,
    prelim_merge_sort_calls: AtomicU64,
    kappa_redo_ns: AtomicU64,
    kappa_redo_calls: AtomicU64,
    final_traceback_ns: AtomicU64,
    final_traceback_calls: AtomicU64,
    output_format_ns: AtomicU64,
    output_format_calls: AtomicU64,
}

impl BlastpTiming {
    fn new() -> Self {
        Self {
            query_encoding_ns: AtomicU64::new(0),
            subject_encoding_ns: AtomicU64::new(0),
            lookup_ns: AtomicU64::new(0),
            scan_ungapped_ns: AtomicU64::new(0),
            scan_ungapped_calls: AtomicU64::new(0),
            preliminary_gapped_ns: AtomicU64::new(0),
            preliminary_gapped_calls: AtomicU64::new(0),
            preliminary_exact_retry_count: AtomicU64::new(0),
            preliminary_retry_removed_hsps: AtomicU64::new(0),
            preliminary_interval_tree_rebuilds: AtomicU64::new(0),
            preliminary_interval_tree_rebuild_nodes: AtomicU64::new(0),
            preliminary_endpoint_duplicates_purged: AtomicU64::new(0),
            prelim_merge_sort_ns: AtomicU64::new(0),
            prelim_merge_sort_calls: AtomicU64::new(0),
            kappa_redo_ns: AtomicU64::new(0),
            kappa_redo_calls: AtomicU64::new(0),
            final_traceback_ns: AtomicU64::new(0),
            final_traceback_calls: AtomicU64::new(0),
            output_format_ns: AtomicU64::new(0),
            output_format_calls: AtomicU64::new(0),
        }
    }

    #[inline]
    fn record_duration(counter: &AtomicU64, start: Option<Instant>) {
        if let Some(start) = start {
            let elapsed_ns = start.elapsed().as_nanos().min(u64::MAX as u128) as u64;
            counter.fetch_add(elapsed_ns, AtomicOrdering::Relaxed);
        }
    }

    #[inline]
    fn record_call(counter: &AtomicU64, calls: &AtomicU64, start: Option<Instant>) {
        Self::record_duration(counter, start);
        calls.fetch_add(1, AtomicOrdering::Relaxed);
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1633-1705
    #[inline]
    fn record_count(counter: &AtomicU64, value: usize) {
        counter.fetch_add(value.min(u64::MAX as usize) as u64, AtomicOrdering::Relaxed);
    }

    #[inline]
    fn seconds(counter: &AtomicU64) -> f64 {
        counter.load(AtomicOrdering::Relaxed) as f64 / 1e9
    }

    #[inline]
    fn calls(counter: &AtomicU64) -> u64 {
        counter.load(AtomicOrdering::Relaxed)
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1470-1475
#[inline]
fn blastp_timing_start(enabled: bool) -> Option<Instant> {
    if enabled {
        Some(Instant::now())
    } else {
        None
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1674-1681
#[inline]
fn blastp_timing_env_enabled() -> bool {
    #[cfg(target_arch = "wasm32")]
    {
        false
    }
    #[cfg(not(target_arch = "wasm32"))]
    {
        std::env::var_os("LOSAT_TIMING").is_some()
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1633-1705
fn print_blastp_timing(timing: &BlastpTiming, total_start: Option<Instant>) {
    crate::report::ostream::diag_line!(
        "[TIMING] blastp_query_encoding_seg: {:.3}s",
        BlastpTiming::seconds(&timing.query_encoding_ns)
    );
    crate::report::ostream::diag_line!(
        "[TIMING] blastp_subject_encoding: {:.3}s",
        BlastpTiming::seconds(&timing.subject_encoding_ns)
    );
    crate::report::ostream::diag_line!(
        "[TIMING] blastp_build_lookup: {:.3}s",
        BlastpTiming::seconds(&timing.lookup_ns)
    );
    crate::report::ostream::diag_line!(
        "[TIMING] blastp_scan_ungapped: {:.3}s (calls={})",
        BlastpTiming::seconds(&timing.scan_ungapped_ns),
        BlastpTiming::calls(&timing.scan_ungapped_calls)
    );
    crate::report::ostream::diag_line!(
        "[TIMING] blastp_prelim_gapped: {:.3}s (calls={})",
        BlastpTiming::seconds(&timing.preliminary_gapped_ns),
        BlastpTiming::calls(&timing.preliminary_gapped_calls)
    );
    crate::report::ostream::diag_line!(
        "[TIMING] blastp_prelim_exact_retries: {} (removed_hsps={}, interval_tree_rebuilds={}, rebuild_nodes={}, endpoint_duplicates_purged={})",
        BlastpTiming::calls(&timing.preliminary_exact_retry_count),
        BlastpTiming::calls(&timing.preliminary_retry_removed_hsps),
        BlastpTiming::calls(&timing.preliminary_interval_tree_rebuilds),
        BlastpTiming::calls(&timing.preliminary_interval_tree_rebuild_nodes),
        BlastpTiming::calls(&timing.preliminary_endpoint_duplicates_purged)
    );
    crate::report::ostream::diag_line!(
        "[TIMING] blastp_prelim_merge_sort: {:.3}s (calls={})",
        BlastpTiming::seconds(&timing.prelim_merge_sort_ns),
        BlastpTiming::calls(&timing.prelim_merge_sort_calls)
    );
    crate::report::ostream::diag_line!(
        "[TIMING] blastp_kappa_redo: {:.3}s (calls={})",
        BlastpTiming::seconds(&timing.kappa_redo_ns),
        BlastpTiming::calls(&timing.kappa_redo_calls)
    );
    crate::report::ostream::diag_line!(
        "[TIMING] blastp_final_traceback_stats: {:.3}s (calls={})",
        BlastpTiming::seconds(&timing.final_traceback_ns),
        BlastpTiming::calls(&timing.final_traceback_calls)
    );
    crate::report::ostream::diag_line!(
        "[TIMING] blastp_output_format: {:.3}s (calls={})",
        BlastpTiming::seconds(&timing.output_format_ns),
        BlastpTiming::calls(&timing.output_format_calls)
    );
    // EXPERIMENT (LOSAT_X_BPDIAG): the cells the fused loop tested in batches (`x_seed_fused.rs`).
    super::x_seed_fused::x_bp_diag_print_timing();
    if let Some(total_start) = total_start {
        crate::report::ostream::diag_line!(
            "[TIMING] blastp_total: {:.3}s",
            total_start.elapsed().as_secs_f64()
        );
    }
    // The redone lists kept with fitted room (`x_redo_fit.rs`).
    super::x_redo_fit::x_bp_redo_fit_print_timing();
}

impl BlastpSubjectScratch {
    fn new(offset_array_size: i32, diag_array_size: i32, window: i32, query_span: i32) -> Self {
        Self {
            offset_pairs: vec![
                OffsetPair::default();
                usize::try_from(offset_array_size)
                    .expect("NCBI BLAST offset pair array size must fit in usize")
            ],
            diag_array: vec![
                DiagStruct::default();
                usize::try_from(diag_array_size)
                    .expect("NCBI BLAST diagonal array size must fit in usize")
            ],
            diag_offset: window,
            neg_offset: i64::from(window),
            neg_batches: None,
            // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_extend.c:223-224
            init_hsps: x_ih_pool::own_array(),
            // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:3524-3527
            chaining_scores: chain_scores::ChainScores::default(),
            chaining_keep: Vec::new(),
            // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:3971-3975
            preliminary_hsp_list: Vec::new(),
            preliminary_hsp_counts_by_query: Vec::new(),
            preliminary_hits_by_query: Vec::new(),
            x_hits_order: Vec::new(),
            x_hits_starts: Vec::new(),
            restricted_align_found: Vec::new(),
            restricted_align_array: Vec::new(),
            preliminary_gap_scratch: GapAlignScratch::new(),
            // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:3830-3831
            preliminary_interval_tree: BlastIntervalTree::new(0, query_span, 0, 1),
            db_mask: None,
            counted: 0,
        }
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_extend.c:109-146
    #[cfg(all(
        feature = "parallel",
        any(not(target_arch = "wasm32"), feature = "wasm-threads")
    ))]
    fn prepare_independent_subject(&mut self, diag_offset: i32) {
        self.diag_offset = diag_offset;
        self.diag_array.fill(DiagStruct::default());
        self.reset_subject_state();
    }

    // No NCBI counterpart as a function: the per-subject resets of `prepare_independent_subject`
    // other than the diagonal table's, split out of it unchanged (each with its NCBI reference
    // below); EXPERIMENT (LOSAT_X_BPSUBJRUN) runs them alone before each later subject of a run
    // (`blast_engine/x_subject_runs.rs`). It changes no value NCBI computes.
    #[cfg(all(
        feature = "parallel",
        any(not(target_arch = "wasm32"), feature = "wasm-threads")
    ))]
    fn reset_subject_state(&mut self) {
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_extend.c:229-235
        self.init_hsps.clear();
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:3524-3578
        self.chaining_scores.clear();
        self.chaining_keep.clear();
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:3971-3975
        self.preliminary_hsp_list.clear();
        self.preliminary_hsp_counts_by_query.clear();
        for query_hits in &mut self.preliminary_hits_by_query {
            query_hits.clear();
        }
        self.restricted_align_found.clear();
        self.restricted_align_array.clear();
        self.preliminary_interval_tree.reset();
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_extend.c:87-107
    /// The table cleared (`s_BlastDiagClear`: every entry the window less than 0, the offset the
    /// window): by `Blast_ExtendWordExit` where the offset reached INT4_MAX / 4 (`finish_chunk`),
    /// and in a `-db_hard_mask` search between two sequences where moving the offset to keep them
    /// apart would take it there (`db_masked.rs`, `common::hard_chunk_walk::DiagonalWalk::start`,
    /// `DiagonalWalk::after`).
    #[cold]
    fn clear_table(&mut self, window: i32) {
        self.diag_offset = window;
        for diag in &mut self.diag_array {
            *diag = DiagStruct::clear(window);
        }
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_extend.c:152-172
    fn finish_subject(&mut self, subject_length: usize, window: i32) {
        self.finish_chunk(subject_length as i32, window);
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_extend.c:162-173
    /// `Blast_ExtendWordExit` after a subject, or a hard chunk, of `length` letters (NCBI's
    /// `Int4`: negative for a chunk between overlapping masks, `db_masked.rs`).
    #[inline(always)]
    fn finish_chunk(&mut self, length: i32, window: i32) {
        if self.diag_offset >= i32::MAX / 4 {
            self.clear_table(window);
        } else {
            self.diag_offset += length + window;
        }
    }
}

// The search with `-db_hard_mask` moves the table between its sequences
// (`common::hard_chunk_walk::TableStart::apply`, `TableEnd::apply`; `db_masked.rs`).
impl HardTable for BlastpSubjectScratch {
    type Error = std::convert::Infallible;

    fn ncbi_table(&mut self, start: NcbiStart, window: i32) {
        self.diag_offset = start.offset;
        let entry = if start.cleared {
            DiagStruct::clear(window)
        } else {
            DiagStruct::default()
        };
        self.diag_array.fill(entry);
    }

    fn clear_table(&mut self, window: i32) {
        BlastpSubjectScratch::clear_table(self, window);
    }

    // Below INT4_MAX / 4 after the move (`DiagonalWalk::start`, `DiagonalWalk::after` clear the
    // table instead), so it never passes Int4.
    fn move_offset(&mut self, by: i32) -> Result<(), Self::Error> {
        self.diag_offset += by;
        Ok(())
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:3698-3699
const BLASTP_RESTRICTED_MULT: f64 = 0.68;
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_kappa.c:672-676
const BLASTP_KAPPA_SCALING_FACTOR: f64 = 32.0;
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_kappa.c:2397-2399,2402-2404
const BLASTP_NEAR_IDENTICAL_BITS_PER_POSITION: f64 = 1.74;
// NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_options.h:163
/// The inclusion threshold of the options of every program (`PSIBlastOptionsNew`), which
/// psiblast's `-inclusion_ethresh` changes (`ResolvedBlastpArgs::inclusion_ethresh`).
pub(super) const PSI_INCLUSION_ETHRESH: f64 = 0.002;

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_kappa.c:2380-2382
// `final_bits` is `-xdrop_gap_final` or BLASTP's default (`ResolvedBlastpArgs`); the conversion is
// the protein programs' (`core::x_drop::redo_x_dropoff`).
fn blastp_redo_x_dropoff(
    final_bits: f64,
    scaled_gapped_lambda: f64,
    x_drop_gapped_final: i32,
) -> i32 {
    crate::core::x_drop::redo_x_dropoff(final_bits, scaled_gapped_lambda, x_drop_gapped_final)
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_kappa.c:2438-2448
fn blastp_redo_near_identical_cutoff(scaled_gapped_lambda: f64) -> f64 {
    (BLASTP_NEAR_IDENTICAL_BITS_PER_POSITION * std::f64::consts::LN_2) / scaled_gapped_lambda
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_kappa.c:2450-2462
fn blastp_redo_cutoff_score(
    do_link_hsps: bool,
    cutoff_score: i32,
    local_scaling_factor: f64,
) -> i32 {
    if do_link_hsps {
        ((cutoff_score as f64) * local_scaling_factor) as i32
    } else {
        1
    }
}

// NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_parameters.h:187-193
//
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_parameters.c:844-855
//
// The program is blastp's only: psiblast's first round of a FASTA query runs this engine, but
// its program is `eBlastTypePsiBlast` and its gapped alignments are exact.
// NCBI reference (598d8ae6): c++/src/algo/blast/api/psiblast_options.cpp:50
// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_aux.cpp:739-741
fn blastp_restricted_align_enabled(app: BlastpApp, expect_value: f64) -> bool {
    app == BlastpApp::Blastp && expect_value <= 10.0
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_parameters.c:932-941
fn blastp_prelim_evalue(expect_value: f64, comp_based_stats: BlastpCompositionMode) -> f64 {
    let cbs_stretch = match comp_based_stats {
        BlastpCompositionMode::CompositionMatrixAdjust
        | BlastpCompositionMode::ForceFullMatrixAdjust => 5.0,
        _ => 1.0,
    };
    cbs_stretch * expect_value
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_parameters.c:932-941
fn blastp_cutoff_score_max(
    expect_value: f64,
    query_length: i32,
    subject_length_for_hit_cutoff: i32,
    comp_based_stats: BlastpCompositionMode,
    gapped_params: &crate::stats::KarlinParams,
    gumbel_params: Option<&crate::stats::BlastGumbelBlk>,
    search_space: i64,
) -> i32 {
    match gumbel_params {
        Some(gumbel_params) => blast_spouge_etos(
            blastp_prelim_evalue(expect_value, comp_based_stats),
            gapped_params,
            gumbel_params,
            query_length,
            i64::from(subject_length_for_hit_cutoff),
        ),
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_parameters.c:942-944
        None => {
            crate::stats::cutoffs::cutoff_score(expect_value, gapped_params, search_space, None)
        }
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:825-886
fn blastp_compo_adjust_mode(mode: BlastpCompositionMode) -> BlastCompoAdjustMode {
    match mode {
        BlastpCompositionMode::NoCompositionBasedStats => {
            BlastCompoAdjustMode::NoCompositionBasedStats
        }
        BlastpCompositionMode::CompositionBasedStats => BlastCompoAdjustMode::CompositionBasedStats,
        BlastpCompositionMode::CompositionMatrixAdjust => {
            BlastCompoAdjustMode::CompositionMatrixAdjust
        }
        BlastpCompositionMode::ForceFullMatrixAdjust => BlastCompoAdjustMode::ForceFullMatrixAdjust,
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_kappa.c:3329-3334
/// The composition-based redo's workspace of another matrix than BLOSUM62 (item SC2b), put in
/// place of `workspace` (BLOSUM62's, which its callers make as before): cold and in place, so that
/// the callers' frames do not grow by a second workspace (SC1's `use_matrix_workspace` of
/// TBLASTN). Every matrix whose search runs the redo has NCBI's data; IDENTITY keeps BLOSUM62's
/// workspace unused (`blastp_redo_matrix`).
#[cold]
#[inline(never)]
pub(super) fn blastp_use_matrix_workspace(
    workspace: &mut BlastCompositionWorkspace,
    matrix: ScoringMatrix,
) {
    if blastp_redo_matrix(matrix) == ScoringMatrix::Blosum62 {
        return;
    }
    *workspace = BlastCompositionWorkspace::new(matrix)
        .expect("BLASTP searches only the matrices with NCBI's composition data");
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_traceback.c:1486-1499
/// The matrix whose composition data the redo's workspace and initial matrix take: the search's,
/// but BLOSUM62 for IDENTITY, which has none. IDENTITY is searched in mode 0 only
/// (`ResolvedBlastpArgs::identity_cbs_reset`), whose redo has no input (the preliminary lists are
/// taken before it, item SC4a), so those tables stay unused, as NCBI, which does not run the redo
/// below mode 1, makes none.
fn blastp_redo_matrix(matrix: ScoringMatrix) -> ScoringMatrix {
    if matrix == ScoringMatrix::Identity {
        ScoringMatrix::Blosum62
    } else {
        matrix
    }
}

fn blastp_local_scaling_factor(mode: BlastpCompositionMode, matrix: ScoringMatrix) -> f64 {
    if mode == BlastpCompositionMode::NoCompositionBasedStats {
        return 1.0;
    }
    let _ = matrix;
    BLASTP_KAPPA_SCALING_FACTOR
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_kappa.c:3119-3128
fn build_redone_match_heaps(
    num_queries: usize,
    heap: impl Fn() -> BlastCompoHeap,
) -> Vec<BlastCompoHeap> {
    // `heap`: one query's heap as BlastCompo_HeapInitialize leaves it
    // (`ResolvedBlastpArgs::redone_match_heap`), built anew for each query.
    (0..num_queries).map(|_| heap()).collect()
}
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1409-1475
//
// NCBI reference (598d8ae6): c++/src/algo/blast/api/prelim_stage.cpp:82-88
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
fn blastp_should_parallelize_stage(
    stage: &str,
    _requested_threads: usize,
    effective_threads: usize,
    _subject_records: usize,
    worker_jobs: usize,
) -> bool {
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1409-1475
    // Iterate subject OIDs with `BlastSeqSrcIteratorNext` until `BLAST_SEQSRC_EOF`.
    // This stage selects existing independent jobs within the verified pool.
    let parallel = effective_threads > 1 && worker_jobs > 1;
    crate::utils::threading::report_stage("blastp", stage, worker_jobs, parallel);
    parallel
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_extend.c:152-172
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
fn blastp_subject_diag_offsets(subjects: &[EncodedProtein], window: i32) -> Vec<i32> {
    let mut offsets = Vec::with_capacity(subjects.len());
    let mut diag_offset = window;
    for subject in subjects {
        offsets.push(diag_offset);
        // A subject without letters is not searched (blast_engine.c:1429-1432,
        // `process_subject`), so the offset does not move for it.
        if subject.aa_len == 0 {
            continue;
        }
        if diag_offset >= i32::MAX / 4 {
            diag_offset = window;
        } else {
            diag_offset += subject.aa_len as i32 + window;
        }
    }
    offsets
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_kappa.c:3429-3449
// The matches of query `q_idx` (`hsplist_count` of its preliminary hit list), from the compact
// list while it is not expanded yet (`x_prelim_compact.rs`).
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
fn x_prelim_hsplist_count(
    preliminary_hit_lists: &[Option<BlastpHitList>],
    x_compact_hit_lists: &[Option<BlastpHitList<XPrelimHsp>>],
    q_idx: usize,
) -> usize {
    match (&preliminary_hit_lists[q_idx], &x_compact_hit_lists[q_idx]) {
        (Some(hit_list), _) => hit_list.hsplist_count,
        (None, Some(hit_list)) => hit_list.hsplist_count,
        (None, None) => 0,
    }
}

// No NCBI counterpart: NCBI's `BlastHSPStreamWrite` writes into the HSP stream's writer, a
// collector, a culling writer or a best hit writer (`CreateHspWriter`). The database search takes
// the writer as a type, so the default search is the collector's instance of
// `database::search_blocks` and a filtering option's writer (`PrelimFilter`) is a second instance
// (the choice is made once per call, outside the loops).
/// Where a subject's preliminary HSP lists go: the order of the calls is the subject (OID) order.
trait PrelimSink {
    /// `BlastHSPStreamWrite` of one subject's lists; the subject result is emptied.
    fn add(&mut self, subject_result: &mut BlastpSubjectResult);
}

/// The default writer: `hspfilter_collector.c`, a heap of `prelim_hitlist_size` lists per query.
struct PrelimCollector<'a> {
    x_compact_hit_lists: &'a mut [Option<BlastpHitList<XPrelimHsp>>],
    prelim_hitlist_size: usize,
}

impl PrelimSink for PrelimCollector<'_> {
    #[inline(always)]
    fn add(&mut self, subject_result: &mut BlastpSubjectResult) {
        update_blastp_preliminary_hit_lists(
            self.x_compact_hit_lists,
            subject_result,
            self.prelim_hitlist_size,
        );
    }
}

/// The writer of a filtering option in place of the collector (`CreateHspWriter`,
/// setup_factory.cpp:305-342): `-culling_limit`'s culling writer or the best hit writer of
/// `-best_hit_overhang` / `-best_hit_score_edge`, which exclude each other.
enum PrelimFilter {
    Culling(culling::PrelimCulling),
    BestHit(besthit::PrelimBestHit),
}

impl PrelimFilter {
    /// The writer of the call's options, if one of them is given.
    fn of_options(args: &ResolvedBlastpArgs, prelim_hitlist_size: usize) -> Option<Self> {
        if args.culling_limit > 0 {
            Some(Self::Culling(culling::PrelimCulling::new(
                prelim_hitlist_size,
                args.culling_limit,
            )))
        } else {
            args.best_hit.map(|params| {
                Self::BestHit(besthit::PrelimBestHit::new(prelim_hitlist_size, params))
            })
        }
    }

    /// `BlastHSPStreamWrite` of one subject's lists; the subject result is emptied.
    fn add(&mut self, subject_result: &mut BlastpSubjectResult) {
        match self {
            Self::Culling(culling) => culling.add(subject_result),
            Self::BestHit(best_hit) => best_hit.add(subject_result),
        }
    }

    /// The writer's `Final`: the hit lists of the queries go into `compact_lists`.
    fn finish(self, compact_lists: &mut [Option<BlastpHitList<XPrelimHsp>>]) {
        match self {
            Self::Culling(culling) => culling.finish(compact_lists),
            Self::BestHit(best_hit) => best_hit.finish(compact_lists),
        }
    }
}

impl PrelimSink for PrelimFilter {
    fn add(&mut self, subject_result: &mut BlastpSubjectResult) {
        PrelimFilter::add(self, subject_result);
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/hspfilter_collector.c:139-161
fn update_blastp_preliminary_hit_lists(
    x_compact_hit_lists: &mut [Option<BlastpHitList<XPrelimHsp>>],
    subject_result: &mut BlastpSubjectResult,
    prelim_hitlist_size: usize,
) {
    let _subject_index = subject_result.subject_index;
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/hspfilter_collector.c:139-159,161
    for (q_idx, provisional_hsp_list) in subject_result.x_compact_hsp_lists.drain(..) {
        x_compact_hit_lists[q_idx]
            .get_or_insert_with(|| BlastpHitList::new(prelim_hitlist_size))
            .update(provisional_hsp_list);
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1553-1554
//
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hspstream.c:271-327
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
fn merge_blastp_subject_results_in_order(
    x_compact_hit_lists: &mut [Option<BlastpHitList<XPrelimHsp>>],
    subject_results: Vec<Option<BlastpSubjectResult>>,
    prelim_hitlist_size: usize,
) {
    for (subject_index, subject_result) in subject_results.into_iter().enumerate() {
        let Some(mut subject_result) = subject_result else {
            continue;
        };
        debug_assert_eq!(subject_result.subject_index, subject_index);
        update_blastp_preliminary_hit_lists(
            x_compact_hit_lists,
            &mut subject_result,
            prelim_hitlist_size,
        );
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1553-1554
/// `merge_blastp_subject_results_in_order` with a filtering option's writer in place of the
/// collector: the same order, the subjects by index.
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
fn merge_blastp_subject_results_filtered(
    filter: &mut PrelimFilter,
    subject_results: Vec<Option<BlastpSubjectResult>>,
) {
    for (subject_index, subject_result) in subject_results.into_iter().enumerate() {
        let Some(mut subject_result) = subject_result else {
            continue;
        };
        debug_assert_eq!(subject_result.subject_index, subject_index);
        filter.add(&mut subject_result);
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_util.c:1098-1101
//
// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_setup_cxx.cpp:500-503
//
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_util.c:112-127
fn build_blastp_concatenated_query(contexts: &[QueryContext]) -> Vec<u8> {
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_query_info.c:246-250
    //
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_util.c:112-127
    //
    // `ctx.aa_seq[1..]` is the per-context `query->sequence` slice
    // (residues plus that context's trailing NULLB). Concatenating those slices
    // already produces the full `query->sequence` buffer; the extra calloc'd
    // byte that exists after `query->length` in NCBI is not part of
    // `query->sequence` itself and must not contribute to Rust slice length.
    let total_len = contexts
        .iter()
        .map(|ctx| ctx.aa_seq.len() - 1)
        .sum::<usize>();
    let mut concatenated = Vec::with_capacity(total_len);
    for ctx in contexts {
        concatenated.extend_from_slice(&ctx.aa_seq[1..]);
    }
    concatenated
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_query_info.c:246-250
//
// LOSAT's `query_length` mirrors `BLAST_SequenceBlk->length`, which excludes
// the final trailing NULLB but includes shared inter-context boundary sentinels.
fn blastp_concatenated_query_length(contexts: &[QueryContext]) -> i32 {
    contexts
        .last()
        .map(|ctx| ctx.frame_base + ctx.aa_len as i32)
        .unwrap_or(0)
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_parameters.c:204-221
// `bits` is `-xdrop_ungap` or BLASTP's default (`ResolvedBlastpArgs`).
fn blastp_x_dropoff_init_for_context(ctx: &QueryContext, bits: f64) -> i32 {
    if !ctx.is_valid {
        return 0;
    }
    x_drop_raw_score(bits, &ctx.karlin_params, 1.0)
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_parameters.c:904-940
fn blastp_hit_cutoff_score_for_context(
    ctx: &QueryContext,
    evalue: f64,
    subject_length: i32,
    mode: BlastpCompositionMode,
    gapped_params: &KarlinParams,
    gapped_gumbel: Option<&BlastGumbelBlk>,
    search_space: i64,
) -> i32 {
    if !ctx.is_valid {
        return i32::MAX;
    }
    blastp_cutoff_score_max(
        evalue,
        ctx.aa_len as i32,
        subject_length,
        mode,
        gapped_params,
        gapped_gumbel,
        search_space,
    )
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_parameters.c:324-345
// `bits` is psiblast's `-gap_trigger` or the protein default (`ResolvedBlastpArgs`).
fn blastp_word_cutoff_score_for_context(
    hit_cutoff_score: i32,
    ctx: &QueryContext,
    bits: f64,
) -> i32 {
    if !ctx.is_valid {
        return i32::MAX;
    }
    let gap_trigger = gap_trigger_raw_score(bits, &ctx.karlin_params);
    gap_trigger.min(hit_cutoff_score)
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_parameters.c:346-374
// NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_parameters.h:77
/// The word cutoff of a valid context in an ungapped search: `BLAST_Cutoffs` for the e-value
/// `CUTOFF_E_BLASTP` (1e-300) in the search space of the shorter of the subject and the query
/// times the subject's length, with the context's own block, at most the gap trigger and the hit-saving cutoff
/// `hit_cutoff_score` (`cutoff_score_max`): `word_cutoff_score_for_update`, the function that
/// ports these lines for TBLASTX too, with BLASTP's E-value. `word_subject_length` is the sequence
/// source's average length (`BlastSeqSrcGetAvgSeqLen`), or the subject's length with the
/// statistics of each subject (`BlastInitialWordParametersUpdate`). There is no link parameter
/// set in BLASTP, so the gap decay rate is 0 (the hit parameters have no link parameters) and the
/// scale factor 1.
fn blastp_ungapped_word_cutoff_score_for_context(
    hit_cutoff_score: i32,
    ctx: &QueryContext,
    bits: f64,
    word_subject_length: i32,
) -> i32 {
    if !ctx.is_valid {
        return i32::MAX;
    }
    let gap_trigger = gap_trigger_raw_score(bits, &ctx.karlin_params);
    crate::algorithm::tblastx::ncbi_cutoffs::word_cutoff_score_for_update(
        crate::algorithm::tblastx::ncbi_cutoffs::CUTOFF_E_BLASTP,
        ctx.aa_len as i64,
        i64::from(word_subject_length),
        gap_trigger,
        hit_cutoff_score,
        0.0,
        &ctx.karlin_params,
        1.0,
    )
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_parameters.c:949-976
/// The sum statistics' cutoff score of each context (`stats::cutoffs::SumStatsCutoffs`:
/// `BLAST_Cutoffs` with the gap decay, from a cutoff of 1, in the search space of the average
/// query and subject lengths, the e-value carried from one valid context to the next), `i32::MAX`
/// for an invalid context (NCBI skips it).
pub(super) fn sum_stats_hit_cutoffs(
    contexts: &[QueryContext],
    avg_subject_length: i32,
    gapped_params: &KarlinParams,
) -> Vec<i32> {
    let concat_qlen = contexts
        .last()
        .map(|ctx| ctx.frame_base + ctx.aa_len as i32)
        .unwrap_or(0);
    let avg_qlen = concat_qlen / contexts.len().max(1) as i32;
    let mut sum_stats = crate::stats::cutoffs::SumStatsCutoffs::new(
        avg_qlen,
        avg_subject_length,
        crate::core::link_hsps::BLAST_GAP_DECAY_RATE_GAPPED,
    );
    contexts
        .iter()
        .map(|ctx| {
            if ctx.is_valid {
                sum_stats.next_valid_context(gapped_params)
            } else {
                i32::MAX
            }
        })
        .collect()
}

/// psiblast's `-sum_stats true` in a search with the matrix (round 1): the lowered cutoff of the
/// HSPs the search keeps and the linking parameters of the preliminary stage.
pub(super) struct BlastpSumStats {
    /// The sum statistics' cutoff of each context (`sum_stats_hit_cutoffs`).
    hit_cutoffs: Vec<i32>,
    /// The preliminary stage's linking parameters (`cutoff_small_gap` = the words' smallest
    /// cutoff, `word_params->cutoff_score_min`).
    pub(super) preliminary: crate::core::link_hsps::EvenGapLinkParams,
}

impl BlastpSumStats {
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_parameters.c:396-416
    pub(super) fn new(
        contexts: &[QueryContext],
        avg_subject_length: i32,
        gapped_params: &KarlinParams,
        word_cutoff_scores: &[i32],
    ) -> Self {
        let word_cutoff_score_min = contexts
            .iter()
            .zip(word_cutoff_scores)
            .filter(|(ctx, _)| ctx.is_valid)
            .map(|(_, &cutoff)| cutoff)
            .min()
            .unwrap_or(i32::MAX);
        Self {
            hit_cutoffs: sum_stats_hit_cutoffs(contexts, avg_subject_length, gapped_params),
            preliminary: crate::core::link_hsps::EvenGapLinkParams::preliminary(
                word_cutoff_score_min,
            ),
        }
    }

    /// Sets `cutoff_score` to the smaller of `new_cutoff` and `cutoff_score` for each valid context.
    pub(super) fn lower_hit_cutoffs(
        &self,
        contexts: &[QueryContext],
        mut cutoffs: Vec<i32>,
    ) -> Vec<i32> {
        for ((cutoff, ctx), &sum_cutoff) in cutoffs.iter_mut().zip(contexts).zip(&self.hit_cutoffs)
        {
            if ctx.is_valid {
                *cutoff = (*cutoff).min(sum_cutoff);
            }
        }
        cutoffs
    }
}

/// The cutoffs of a BLASTP preliminary stage with the matrix at one subject length
/// (`blastp_prelim_cutoffs`), for each context.
struct BlastpPrelimCutoffs {
    /// The hit-saving cutoffs (`hit_params->cutoffs[context].cutoff_score`), lowered by psiblast's
    /// `-sum_stats true`.
    hit_cutoff_scores: Vec<i32>,
    /// The initial words' cutoffs (`word_params->cutoffs[context].cutoff_score`).
    word_cutoff_scores: Vec<i32>,
    /// psiblast's `-sum_stats true`: the sum statistics and the preliminary linking.
    sum_stats: Option<BlastpSumStats>,
}

/// The cutoffs of a BLASTP preliminary stage with the matrix at one subject length: the setup's
/// (`cutoff_subject_length`, `-comp_based_stats`, the preliminary stage's search spaces) or, with
/// the statistics of each subject, the subject's (`BLAST_OneSubjectUpdateParameters`: its length,
/// a composition-based statistics of 0, its search spaces). The hit-saving cutoffs
/// (`cutoff_score_max`) come first, the words' cutoffs read them before the sum statistics lower
/// them (`BlastInitialWordParametersUpdate` reads `cutoff_score_max`), and with psiblast's
/// `-sum_stats true` the sum statistics at that length take the words' smallest cutoff as the
/// linking's small-gap cutoff (`BlastLinkHSPParametersUpdate`) and lower each hit-saving cutoff to
/// their own where that is smaller (`cutoff_score`). `exact_spaces` are the contexts' effective
/// search spaces (0 where none is exact). The PSSM rounds' counterpart is
/// `pssm_hooks::psi_prelim_cutoffs`.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_setup.c:1015-1025 (cited at
/// `call_setup::subject_parameters`)
fn blastp_prelim_cutoffs(
    args: &ResolvedBlastpArgs,
    contexts: &[QueryContext],
    subject_length: i32,
    word_subject_length: i32,
    mode: BlastpCompositionMode,
    exact_spaces: &[Option<i64>],
    gapped_params: &KarlinParams,
    gapped_gumbel: Option<&BlastGumbelBlk>,
) -> BlastpPrelimCutoffs {
    if args.ungapped {
        blastp_prelim_cutoffs_of::<true>(
            args,
            contexts,
            subject_length,
            word_subject_length,
            mode,
            exact_spaces,
            gapped_params,
            gapped_gumbel,
        )
    } else {
        blastp_prelim_cutoffs_of::<false>(
            args,
            contexts,
            subject_length,
            word_subject_length,
            mode,
            exact_spaces,
            gapped_params,
            gapped_gumbel,
        )
    }
}

/// `blastp_prelim_cutoffs` of a search whose mode is `UNGAPPED` (`args.ungapped`), for the
/// callers that decide the mode once outside their loops (`call_setup::subject_parameters`): the
/// instance of a gapped search reads the call's gapped block and takes the gapped word cutoff for
/// every context, with no test of the mode in the loops over the contexts. An ungapped search
/// reads each context's block (`call_setup::block_of`) and takes the word cutoff of
/// `BlastInitialWordParametersUpdate` for its programs without gapped extension
/// (`blastp_ungapped_word_cutoff_score_for_context`).
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_setup.c:1015-1025 (cited at
/// `call_setup::subject_parameters`)
#[inline(always)]
fn blastp_prelim_cutoffs_of<const UNGAPPED: bool>(
    args: &ResolvedBlastpArgs,
    contexts: &[QueryContext],
    subject_length: i32,
    word_subject_length: i32,
    mode: BlastpCompositionMode,
    exact_spaces: &[Option<i64>],
    gapped_params: &KarlinParams,
    gapped_gumbel: Option<&BlastGumbelBlk>,
) -> BlastpPrelimCutoffs {
    let hit_cutoff_scores: Vec<i32> = contexts
        .iter()
        .zip(exact_spaces)
        .map(|(ctx, space)| {
            blastp_hit_cutoff_score_for_context(
                ctx,
                args.evalue,
                subject_length,
                mode,
                call_setup::block_of::<UNGAPPED>(gapped_params, ctx),
                gapped_gumbel,
                space.unwrap_or(0),
            )
        })
        .collect();
    let word_cutoff_scores: Vec<i32> = hit_cutoff_scores
        .iter()
        .zip(contexts)
        .map(|(&hit_cutoff_score, ctx)| {
            if UNGAPPED {
                blastp_ungapped_word_cutoff_score_for_context(
                    hit_cutoff_score,
                    ctx,
                    args.gap_trigger_bits,
                    word_subject_length,
                )
            } else {
                blastp_word_cutoff_score_for_context(hit_cutoff_score, ctx, args.gap_trigger_bits)
            }
        })
        .collect();
    let sum_stats = args
        .sum_stats
        .then(|| BlastpSumStats::new(contexts, subject_length, gapped_params, &word_cutoff_scores));
    let hit_cutoff_scores = match &sum_stats {
        Some(sum_stats) => sum_stats.lower_hit_cutoffs(contexts, hit_cutoff_scores),
        None => hit_cutoff_scores,
    };
    BlastpPrelimCutoffs {
        hit_cutoff_scores,
        word_cutoff_scores,
        sum_stats,
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_setup.c:969-1017
//
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1369-1439
//
// For multi-sequence subject sets NCBI keeps the hit-saving cutoff baseline
// fixed from setup-time sequence-source statistics; it does not recompute
// blastp protein cutoffs for each subject unless `db_length == 0`.
// NCBI reference (598d8ae6): c++/src/algo/blast/api/local_db_adapter.cpp:133-135
// NCBI reference (598d8ae6): c++/src/algo/blast/api/seqsrc_multiseq.cpp:226-240
// NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_seqsrc.h:205
// The local `-subject` sequences are a multi-sequence source: the shortest record (an
// empty one counts as 0) is raised to 10.
#[inline]
fn blastp_preliminary_cutoff_subject_length(subjects: &[EncodedProtein]) -> i32 {
    const BLAST_SEQSRC_MINLENGTH: i32 = 10;
    subjects
        .iter()
        .map(|subject| subject.aa_len as i32)
        .min()
        .unwrap_or(i32::MAX)
        .max(BLAST_SEQSRC_MINLENGTH)
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_traceback.c:234-242
// The preliminary HSP list of a subject for a query with the compact element, with the E-values
// `Blast_HSPListGetEvalues` gives (`x_prelim_compact.rs`).
#[allow(clippy::too_many_arguments)]
fn x_build_compact_preliminary_hsp_list<'h>(
    preliminary_hits: impl ExactSizeIterator<Item = &'h BlastpPreliminaryHsp>,
    oid: u32,
    query_index: u32,
    query_length: usize,
    subject_length: usize,
    karlin_params: &KarlinParams,
    gumbel_params: Option<&BlastGumbelBlk>,
    search_space: &crate::stats::search_space::SearchSpace,
    link: Option<&crate::core::link_hsps::EvenGapLinkParams>,
) -> BlastpHspList<XPrelimHsp> {
    if let Some(link) = link {
        return x_link_compact_preliminary_hsp_list(
            preliminary_hits,
            oid,
            query_index,
            query_length,
            subject_length,
            karlin_params,
            search_space,
            link,
        );
    }
    let search_space = search_space.effective_space;
    let hsps: Vec<XPrelimHsp> = match gumbel_params {
        Some(gumbel_params) => preliminary_hits
            .map(|hit| XPrelimHsp {
                hsp: *hit,
                e_value: blast_spouge_stoe(
                    hit.raw_score,
                    karlin_params,
                    gumbel_params,
                    query_length as i32,
                    subject_length as i64,
                ),
            })
            .collect(),
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:1886-1891
        None => {
            let log_k = karlin_params.k.glibc_ln();
            preliminary_hits
                .map(|hit| XPrelimHsp {
                    hsp: *hit,
                    e_value: evalue_from_raw_score_with_log_k(
                        hit.raw_score,
                        karlin_params,
                        log_k,
                        search_space,
                    ),
                })
                .collect()
        }
    };
    let mut hsp_list = BlastpHspList {
        oid,
        query_index,
        hsps,
        best_evalue: f64::MAX,
    };
    super::hsp::update_best_evalue(&mut hsp_list);
    hsp_list
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:870-873
// With sum statistics the preliminary list of a subject takes the e-values of the linked sets
// (`core::link_hsps`) in the place of `Blast_HSPListGetEvalues`, and is sorted by score
// (`BLAST_LinkHsps` ends with `Blast_HSPListSortByScore`). NCBI links the subject's list of all
// queries; the linking never joins HSPs of different contexts and the sort is a total order, so
// each query's list is the same.
#[allow(clippy::too_many_arguments)]
fn x_link_compact_preliminary_hsp_list<'h>(
    preliminary_hits: impl ExactSizeIterator<Item = &'h BlastpPreliminaryHsp>,
    oid: u32,
    query_index: u32,
    query_length: usize,
    subject_length: usize,
    karlin_params: &KarlinParams,
    search_space: &crate::stats::search_space::SearchSpace,
    link: &crate::core::link_hsps::EvenGapLinkParams,
) -> BlastpHspList<XPrelimHsp> {
    let mut hsp_list = BlastpHspList {
        oid,
        query_index,
        hsps: preliminary_hits
            .map(|hit| XPrelimHsp {
                hsp: *hit,
                e_value: f64::MAX,
            })
            .collect(),
        best_evalue: f64::MAX,
    };
    super::hsp::link_hsp_list(
        &mut hsp_list,
        blastp_link_context(karlin_params, query_length, search_space),
        subject_length as i32,
        link,
    );
    hsp_list
}

/// The context of a query as the linking reads it: the gapped Karlin block (`kbp_gap`), the
/// query's length and its length adjustment and effective search space (`query_info->contexts`).
pub(super) fn blastp_link_context(
    karlin_params: &KarlinParams,
    query_length: usize,
    search_space: &crate::stats::search_space::SearchSpace,
) -> crate::core::link_hsps::LinkContext {
    crate::core::link_hsps::LinkContext {
        lambda: karlin_params.lambda,
        log_k: karlin_params.k.glibc_ln(),
        query_length: query_length as i32,
        length_adjustment: search_space.length_adjustment as i32,
        eff_searchsp: search_space.effective_space as i64,
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:151-178
pub(super) fn blastp_hsp_from_preliminary(hit: &BlastpPreliminaryHsp, e_value: f64) -> BlastpHsp {
    BlastpHsp {
        num: 1,
        identity: 0.0,
        length: usize::try_from(hit.query_end - hit.query_start)
            .expect("preliminary blastp HSP query span must be non-negative"),
        mismatch: 0,
        gapopen: 0,
        q_start: usize::try_from(hit.query_start + 1)
            .expect("preliminary blastp query start must be non-negative"),
        q_end: usize::try_from(hit.query_end)
            .expect("preliminary blastp query end must be non-negative"),
        s_start: usize::try_from(hit.subject_start + 1)
            .expect("preliminary blastp subject start must be non-negative"),
        s_end: usize::try_from(hit.subject_end)
            .expect("preliminary blastp subject end must be non-negative"),
        gapped_q_start: hit.gapped_query_start,
        gapped_s_start: hit.gapped_subject_start,
        e_value,
        bit_score: 0.0,
        num_ident: 0,
        query_context: hit.query_context,
        query_frame: hit.query_frame,
        subject_frame: hit.subject_frame,
        query_length: hit.query_length,
        q_idx: hit.q_idx,
        s_idx: hit.s_idx,
        raw_score: hit.raw_score,
        gap_info: None,
        num_positives: 0,
        // Blast_HSPInit callocs the HSP: no composition adjustment yet.
        comp_adjustment_method: 0,
        seqalign_ends_from_ops: false,
        engine_uncounted: false,
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_extend.c:358-372
fn blastp_save_init_hsp(
    init_hsps: &mut Vec<InitHSP>,
    q_start_absolute: i32,
    s_start: i32,
    q_off_absolute: i32,
    s_off: i32,
    len: i32,
    score: i32,
) {
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_extend.c:336-341
    if init_hsps.len() == init_hsps.capacity() {
        x_ih_pool::before_full_push(init_hsps);
    }
    init_hsps.push(InitHSP {
        q_seed_absolute: q_off_absolute,
        s_seed: s_off,
        ungapped_data: BlastpUngappedData {
            q_start: q_start_absolute,
            s_start,
            length: len,
            score,
        },
    });
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:2370-2374
//
// NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_query_info.h:85-88
#[derive(Clone, Copy, Debug, Default)]
struct BlastpContextLookupBounds {
    min_length: i32,
    max_length: i32,
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_setup_cxx.cpp:178-181
//
// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_setup_cxx.cpp:227-228
#[inline]
fn blastp_context_lookup_bounds(contexts: &[QueryContext]) -> BlastpContextLookupBounds {
    let mut min_length = i32::MAX;
    let mut max_length = 0i32;
    for ctx in contexts {
        let length =
            i32::try_from(ctx.aa_len).expect("NCBI BLAST protein query length must fit Int4");
        min_length = min_length.min(length);
        max_length = max_length.max(length);
    }
    if min_length == i32::MAX {
        min_length = 0;
    }
    BlastpContextLookupBounds {
        min_length,
        max_length,
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_aux_priv.cpp:206-213
// NCBI reference (598d8ae6): c++/src/algo/blast/api/split_query_aux_priv.cpp:192-201
// The lookup segments of the compressed table's queries (`locations`, the lookup segments of the
// queries in query order): a query chunk's call (`query_chunk`, a search of its own here,
// `search_split_query_batches`) keeps them all, another call those of the queries of the batches
// that NCBI does not split (`CallTableWords`). One table holds the words of all those batches
// where NCBI builds one for each batch, which bounded only its overflow banks; LOSAT takes as many
// banks as the words need (approved exception Q-BANK, `compressed_list_get_new_cell`).
fn call_table_segments(
    args: &ResolvedBlastpArgs,
    query_batches: &[seq_range::RangedBatch],
    query_lengths: &[usize],
    contexts: &[QueryContext],
    locations: &mut Vec<(i32, i32)>,
    query_chunk: bool,
) -> Result<()> {
    if !query_chunk {
        CallTableWords::of(args, query_batches, query_lengths, false)?
            .words()
            .keep_segments(locations, contexts);
    }
    Ok(())
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/split_query_aux_priv.cpp:192-201
/// The searched queries of each query batch that has a table of its own in
/// `call_table_segments` (a call of the search, not a query chunk's), in order: a
/// batch with searched queries that NCBI does not split (`split_steps::splits_batches`: an
/// ungapped search splits none, `search_split_query_batches`).
fn ncbi_table_batches<'a>(
    args: &ResolvedBlastpArgs,
    query_batches: &'a [seq_range::RangedBatch],
    query_lengths: &'a [usize],
) -> Result<impl Iterator<Item = std::ops::Range<usize>> + 'a> {
    let sizes = protein_query_split_sizes(10000)?;
    let splits_queries = split_steps::splits_batches(args);
    Ok(query_batches
        .iter()
        .map(|batch| batch.searched.clone())
        .filter(|searched| !searched.is_empty())
        .filter(move |searched| {
            !splits_queries
                || crate::algorithm::blastp::protein_query_split::split_protein_batch(
                    &query_lengths[searched.clone()],
                    sizes,
                )
                .is_none()
        }))
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_aux_priv.cpp:206-215
// NCBI reference (598d8ae6): c++/src/algo/blast/api/prelim_stage.cpp:219-283
/// The queries whose words the lookup table of a call holds (`TableWords`), for either table
/// (`call_setup::call_lookup`; the build of a block's table ahead of the block,
/// `x_lookup_ahead.rs`; the compressed table's segments, `call_table_segments`): a query
/// chunk's call (`query_chunk`) all of its queries', its one table; another call those of the
/// searched queries of each batch that has a table of NCBI's own (`ncbi_table_batches`), all where
/// no searched batch is split. NCBI builds no table for a batch that it splits and searches only
/// its chunks, each with its own table (`search_split_query_batches`), whose merged lists replace
/// the call's lists of the batch's queries: the call's table holds no word of them, so its scan
/// finds no hit of them. The call keeps their contexts, its set-up (`split_steps::first_batch_setup`,
/// where a split batch meets the failures of its set-up first) and its pass over the subjects (the
/// reads and each subject's statistics of all its queries), so every error comes where it came;
/// where the table holds no word at all (`is_empty`) that pass scans no subject.
#[derive(Default)]
struct CallTableWords(Option<Vec<std::ops::Range<usize>>>);

impl CallTableWords {
    fn of(
        args: &ResolvedBlastpArgs,
        query_batches: &[seq_range::RangedBatch],
        query_lengths: &[usize],
        query_chunk: bool,
    ) -> Result<Self> {
        if query_chunk || !split_steps::splits_batches(args) {
            return Ok(Self(None));
        }
        let tables: Vec<std::ops::Range<usize>> =
            ncbi_table_batches(args, query_batches, query_lengths)?.collect();
        let searched = query_batches
            .iter()
            .filter(|batch| !batch.searched.is_empty())
            .count();
        Ok(Self((tables.len() < searched).then_some(tables)))
    }

    /// The queries as the builders take them.
    fn words(&self) -> TableWords<'_> {
        match &self.0 {
            None => TableWords::All,
            Some(queries) => TableWords::Of(queries),
        }
    }

    /// Whether a searched batch is split: the call's table leaves its queries' words out, and its
    /// chunks build their own tables after the call's scan (`search_split_query_batches`).
    fn splits(&self) -> bool {
        self.0.is_some()
    }

    /// Whether the table holds no word: every searched batch is split.
    fn is_empty(&self) -> bool {
        self.0.as_ref().is_some_and(Vec::is_empty)
    }

    /// Whether the table holds the words of the batch whose searched queries are `searched` (a
    /// batch of `of`'s batches): every batch but one that NCBI splits.
    fn holds_batch(&self, searched: &std::ops::Range<usize>) -> bool {
        self.0.as_ref().is_none_or(|tables| {
            tables
                .binary_search_by_key(&searched.start, |table| table.start)
                .is_ok()
        })
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_query_info.c:219-242
#[cfg(test)]
#[inline]
fn blastp_context_idx_for_query_offset(contexts: &[QueryContext], concat_off: i32) -> usize {
    blastp_context_idx_for_query_offset_with_bounds(
        contexts,
        blastp_context_lookup_bounds(contexts),
        concat_off,
    )
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_query_info.c:225-236
#[inline]
fn blastp_context_idx_for_query_offset_with_bounds(
    contexts: &[QueryContext],
    bounds: BlastpContextLookupBounds,
    concat_off: i32,
) -> usize {
    let size = contexts.len();
    if size == 0 {
        return 0;
    }
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_query_info.c:219-242
    if size == 1 {
        return 0;
    }

    let mut lo = 0usize;
    let mut hi = size;
    if bounds.min_length > 0 && bounds.max_length > 0 {
        let n = usize::try_from(concat_off)
            .expect("NCBI BLAST query offset for context lookup must be non-negative");
        let max_length =
            usize::try_from(bounds.max_length).expect("NCBI BLAST max query length must fit usize");
        let min_length =
            usize::try_from(bounds.min_length).expect("NCBI BLAST min query length must fit usize");
        lo = (n / (max_length + 1)).min(size - 1);
        hi = (n / (min_length + 1) + 1).min(size);
    }

    while lo < hi.saturating_sub(1) {
        let mid = (lo + hi) / 2;
        if concat_off < contexts[mid].frame_base {
            hi = mid;
        } else {
            lo = mid;
        }
    }
    lo
}

#[inline]
fn blastp_get_ungapped_hsp_context_with_bounds(
    contexts: &[QueryContext],
    bounds: BlastpContextLookupBounds,
    init_hsp: &InitHSP,
) -> usize {
    blastp_context_idx_for_query_offset_with_bounds(contexts, bounds, init_hsp.q_seed_absolute)
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:3870-3879
#[inline]
fn blastp_advance_preliminary_hit_index(
    hit_index: usize,
    redo_index: Option<usize>,
    next_same_query_index: &[Option<usize>],
) -> usize {
    if let Some(redo_index) = redo_index {
        if hit_index < redo_index && !next_same_query_index.is_empty() {
            return next_same_query_index
                .get(hit_index)
                .and_then(|index| *index)
                .map(|index| index.min(redo_index))
                .unwrap_or(redo_index);
        }
    }
    hit_index + 1
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:2374-2389
#[inline]
fn blastp_adjust_initial_hsp_offsets(init_hsp: &mut InitHSP, query_start: i32) {
    init_hsp.q_seed_absolute -= query_start;
    init_hsp.ungapped_data.q_start -= query_start;
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:2399-2466
//
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:2445-2467
// Inlined into both callers (`prelim_kernel`'s `gapped_subject` and `ungapped_subject`): run once
// per initial HSP, a call of its own cost gapped blastp 0.019 % more instructions than dev's one
// inlined caller (callgrind, `O4b` A/B).
#[inline(always)]
fn blastp_adjust_hsp_offsets_and_get_query_data<'a>(
    concatenated_query: &'a [u8],
    contexts: &'a [QueryContext],
    context_lookup_bounds: BlastpContextLookupBounds,
    init_hsp: &mut InitHSP,
) -> (usize, &'a QueryContext, &'a [u8]) {
    let context_idx =
        blastp_get_ungapped_hsp_context_with_bounds(contexts, context_lookup_bounds, init_hsp);
    let ctx = &contexts[context_idx];
    let query_start = ctx.frame_base;

    assert!(
        init_hsp.ungapped_data.q_start >= query_start,
        "NCBI BLAST requires local-query adjustment to keep q_start non-negative"
    );
    blastp_adjust_initial_hsp_offsets(init_hsp, query_start);
    assert!(
        init_hsp.ungapped_data.q_start >= 0,
        "NCBI BLAST requires adjusted ungapped q_start >= 0"
    );
    let query_start_usize = usize::try_from(query_start)
        .expect("NCBI BLAST concatenated blastp query offsets must be non-negative");
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:2426-2466
    //
    // `query_tmp.sequence` points at the current query context only; it does
    // not run into later concatenated queries. Keep the trailing NULLB so the
    // local slice matches the C buffer layout.
    let query_end_usize = query_start_usize
        .checked_add(ctx.aa_len + 1)
        .expect("NCBI BLAST local blastp query span must fit in usize");
    let query_sequence = &concatenated_query[query_start_usize..query_end_usize];
    (context_idx, ctx, query_sequence)
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/lookup_wrap.c:255-288
const BLASTP_OFFSET_ARRAY_SIZE: i32 = 4096;

// NCBI reference (598d8ae6): c++/src/algo/blast/core/lookup_wrap.c:255-288
#[inline]
fn blastp_offset_array_size(longest_chain: i32) -> i32 {
    BLASTP_OFFSET_ARRAY_SIZE + longest_chain.max(0)
}

pub(crate) enum BlastpRuntimeLookup {
    Aa(BlastAaLookupTable),
    // EXPERIMENT (LOSAT_X_BPLK16): the exact table of a block whose lookup query is at most 65,535
    // letters, with 16-bit hits and 8-byte cells (lookup/backbone.rs `BackboneCell16`); the same
    // hits in the same order. Only for a search with a window (the fused two-hit loop reads it).
    Aa16(BlastAaLookupTable<BackboneCell16>),
    Compressed(BlastCompressedAaLookupTable),
    // EXPERIMENT (LOSAT_X_BPCLUT): the compressed table built flat (lookup/x_clut_direct.rs); the
    // same cells, PV array and parameters.
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/lookup_wrap.c:104-107
    CompressedFlat(XFlatCompressedLookup),
}

impl BlastpRuntimeLookup {
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:481-496
    #[inline]
    fn word_length(&self) -> i32 {
        match self {
            Self::Aa(lookup) => lookup.word_length,
            Self::Aa16(lookup) => lookup.word_length,
            Self::Compressed(lookup) => lookup.word_length,
            Self::CompressedFlat(lookup) => lookup.word_length,
        }
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/lookup_wrap.c:255-288
    #[inline]
    fn longest_chain(&self) -> i32 {
        match self {
            Self::Aa(lookup) => lookup.longest_chain,
            Self::Aa16(lookup) => lookup.longest_chain,
            Self::Compressed(lookup) => lookup.longest_chain,
            Self::CompressedFlat(lookup) => lookup.longest_chain,
        }
    }
}

#[derive(Clone, Copy)]
enum BlastpOffsetPairScanMode {
    OneHit,
    // The two-hit search scans with the fused loop; the offset-pair two-hit scan stays as the unit tests' reference.
    #[cfg(test)]
    TwoHit,
}

impl BlastpOffsetPairScanMode {
    /// aa_ungapped.c clamps the scan end for the two-hit search only.
    fn clamps_scan_end(self) -> bool {
        match self {
            Self::OneHit => false,
            #[cfg(test)]
            Self::TwoHit => true,
        }
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:111-114
#[inline(always)]
fn blastp_visit_scanned_offset_pairs<F>(offset_pairs: &[OffsetPair], hits: i32, visit: &mut F)
where
    F: FnMut(OffsetPair),
{
    let offset_pairs_ptr = offset_pairs.as_ptr();
    for i in 0..hits as usize {
        // SAFETY: the selected NCBI-shaped scan callback returns at most
        // `array_size`, which is set to `offset_pairs.len()` for this buffer.
        let pair = unsafe { *offset_pairs_ptr.add(i) };
        visit(pair);
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:492-505
//
// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:762-769
//
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_util.c:112-127
fn blastp_for_each_offset_pair<F>(
    lookup: &BlastpRuntimeLookup,
    subject_sequence: &[u8],
    subject_length: usize,
    offset_pairs: &mut [OffsetPair],
    scan_mode: BlastpOffsetPairScanMode,
    mut visit: F,
) where
    F: FnMut(OffsetPair),
{
    let word_size = lookup.word_length();
    let seq_ranges = [(0, subject_length as i32)];
    let mut scan_range = [0, seq_ranges[0].0, seq_ranges[0].1 - word_size];

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:498-500
    if scan_mode.clamps_scan_end() && scan_range[2] < scan_range[1] {
        scan_range[2] = scan_range[1];
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:492-505,763-769
    let array_size =
        i32::try_from(offset_pairs.len()).expect("NCBI BLAST offset pair array size must fit Int4");

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aascan.c:552-568
    match lookup {
        BlastpRuntimeLookup::Aa(lookup) => {
            while scan_range[1] <= scan_range[2] {
                let hits = s_blast_aa_scan_subject_one_range(
                    lookup,
                    subject_sequence,
                    offset_pairs,
                    array_size,
                    &mut scan_range,
                );
                blastp_visit_scanned_offset_pairs(offset_pairs, hits, &mut visit);
            }
        }
        // EXPERIMENT (LOSAT_X_BPLK16): the table of 16-bit hits is built only for a search with a
        // window, which scans with the fused two-hit loop; this offset-pair scan (a search without a
        // window) never gets one.
        BlastpRuntimeLookup::Aa16(_) => {
            unreachable!("a table of 16-bit hits is built only for a search with a window")
        }
        BlastpRuntimeLookup::Compressed(lookup) => {
            while scan_range[1] <= scan_range[2] {
                let hits = lookup.scan_subject(
                    subject_sequence,
                    &seq_ranges,
                    offset_pairs,
                    array_size,
                    &mut scan_range,
                );
                blastp_visit_scanned_offset_pairs(offset_pairs, hits, &mut visit);
            }
        }
        // EXPERIMENT (LOSAT_X_BPCLUT): the same scan on the flat table (`scan_subject`'s statements, a
        // cell's hits copied from its slice; lookup/x_clut_direct.rs).
        BlastpRuntimeLookup::CompressedFlat(lookup) => {
            while scan_range[1] <= scan_range[2] {
                let hits = lookup.scan_subject::<X_BLASTP>(
                    subject_sequence,
                    &seq_ranges,
                    offset_pairs,
                    array_size,
                    &mut scan_range,
                );
                blastp_visit_scanned_offset_pairs(offset_pairs, hits, &mut visit);
            }
        }
    }
}
// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:763-769 (see
// `blastp_for_each_offset_pair`)
/// [`blastp_for_each_offset_pair`] for the tables of another matrix than BLOSUM62 (item SC2b), with
/// the same statements: the scan of the flat compressed table is a copy of its own
/// (`X_BLASTP_MATRIX`), so that BLOSUM62's keeps its one caller.
fn blastp_for_each_offset_pair_of<F>(
    lookup: &BlastpRuntimeLookup,
    subject_sequence: &[u8],
    subject_length: usize,
    offset_pairs: &mut [OffsetPair],
    scan_mode: BlastpOffsetPairScanMode,
    mut visit: F,
) where
    F: FnMut(OffsetPair),
{
    let word_size = lookup.word_length();
    let seq_ranges = [(0, subject_length as i32)];
    let mut scan_range = [0, seq_ranges[0].0, seq_ranges[0].1 - word_size];
    if scan_mode.clamps_scan_end() && scan_range[2] < scan_range[1] {
        scan_range[2] = scan_range[1];
    }
    let array_size =
        i32::try_from(offset_pairs.len()).expect("NCBI BLAST offset pair array size must fit Int4");
    match lookup {
        BlastpRuntimeLookup::Aa(lookup) => {
            while scan_range[1] <= scan_range[2] {
                let hits = s_blast_aa_scan_subject_one_range(
                    lookup,
                    subject_sequence,
                    offset_pairs,
                    array_size,
                    &mut scan_range,
                );
                blastp_visit_scanned_offset_pairs(offset_pairs, hits, &mut visit);
            }
        }
        BlastpRuntimeLookup::Aa16(_) => {
            unreachable!("a table of 16-bit hits is built only for a search with a window")
        }
        BlastpRuntimeLookup::Compressed(lookup) => {
            while scan_range[1] <= scan_range[2] {
                let hits = lookup.scan_subject(
                    subject_sequence,
                    &seq_ranges,
                    offset_pairs,
                    array_size,
                    &mut scan_range,
                );
                blastp_visit_scanned_offset_pairs(offset_pairs, hits, &mut visit);
            }
        }
        BlastpRuntimeLookup::CompressedFlat(lookup) => {
            while scan_range[1] <= scan_range[2] {
                let hits = lookup.scan_subject::<X_BLASTP_MATRIX>(
                    subject_sequence,
                    &seq_ranges,
                    offset_pairs,
                    array_size,
                    &mut scan_range,
                );
                blastp_visit_scanned_offset_pairs(offset_pairs, hits, &mut visit);
            }
        }
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_options.c:1163-1169
//
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_kappa.c:3036-3062
//
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:4209-4319
fn validate_requested_blastp_support(args: &ResolvedBlastpArgs) -> Result<()> {
    let program = args.program_name();
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_extend.c:137,162-172
    // A negative `-window_size` (a search strategy's; the command line takes none) runs in
    // BLASTP's scan, one-hit, on NCBI's one table; PSI-BLAST's and RPS-BLAST's scans (a later
    // round's PSSM, the profiles' database) do not take it.
    if args.window_size < 0 && args.app != BlastpApp::Blastp {
        bail!(
            "a -window_size of {} is not supported by LOSAT's {program}",
            args.window_size
        );
    }
    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:917-918
    // LOSAT's limits, checked where NCBI starts the search: the options that NCBI runs and
    // LOSAT's blastp engine does not implement. `-ungapped` is searched (series NP, O4b: the
    // ungapped search, `prelim_kernel::BlastpPrelimKernel::ungapped_subject`).
    // An infinite -evalue or DBL_MAX with the composition-based redo of BLASTP and PSIBLAST
    // (decision D12; `protein_options_check::check_evalue_limit`). A smaller -evalue such as
    // 1e308 runs, and RPSBLAST's redo takes both (line RG item X-evalue-nan).
    crate::blastinput::protein_options_check::check_evalue_limit(
        args.evalue,
        crate::blastinput::protein_options_check::composition_redo_reads_empty_lists(
            args.comp_based_stats.is_enabled(),
            args.app == BlastpApp::Rpsblast,
        ),
        program,
    )?;
    // psiblast `-phi_pattern` (item PS8a): LOSAT's refusals of a pattern whose compilation
    // NCBI's code does not define (`phi_search::pattern::PhiError::Refusal`).
    if let Some(Err(crate::algorithm::phi_search::pattern::PhiError::Refusal(message))) =
        args.phi.as_deref()
    {
        bail!("{message}");
    }
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_traceback.c:1486-1487
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hspstream.c:678-686
    // `-use_sw_tback` (items X4, X4-c0, line PS-SW, item DL-SW): BLASTP, PSIBLAST and DELTABLAST
    // (round 1 and the PSSM rounds) run NCBI's Smith-Waterman redo in modes 0 to 3
    // (`kappa::smith_waterman`, `sw_c0` and `pssm_search::redo1::smith_waterman`); deltablast's
    // domain search runs without it, as NCBI's (`deltablast::args` turns its flag off there), and
    // rpsblast's redo reads its own flag (`RpsSearch::use_sw_tback`) and leaves this one off. With
    // `-ungapped` (allowed only in mode 0), NCBI crashes at the redo's set-up of every searched
    // batch, and LOSAT refuses there (`redo_run::sw_ungapped_check`).
    // PHI-BLAST's round 1 takes no Smith-Waterman traceback, and the rounds after it take it as
    // the PSI-BLAST options of NCBI's second `SetOptions` say (`PhiLaterOptions::use_sw_tback`,
    // item PS8b).
    debug_assert!(!(args.use_sw_tback && args.app == BlastpApp::Rpsblast));
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_options.c:1389-1392
    // The compressed lookup table runs at each of its word sizes, 5 to 7
    // (`validate_protein_options` has refused the others), and so does the lookup table at 2
    // (blastp-short, item SC3), 3 and 4 (item SC8b); this refuses no word size that the options
    // handler lets through.
    if !matches!(args.word_size, 2..=4)
        && args.lookup_table_type != BlastpLookupTableType::CompressedAaLookupTable
        && args.psi_search.is_none()
        && args.phi.is_none()
    {
        bail!(
            "-word_size {} (the lookup table) is not supported by LOSAT's {program}",
            args.word_size
        );
    }
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_stat.c:258-271
    // BLASTP reads the gap costs of the search at run time (the gapped alignments, the chaining
    // and the composition-based redo) and their Karlin and Gumbel values from NCBI's table
    // (`lookup_protein_params`, `lookup_protein_gumbel_params`), and the options handler has
    // checked them against the table (`validate_protein_options`). It reads the matrix at run
    // time too: the lookup table's words and the contexts' Karlin blocks (`blastp_aa_lookup`,
    // `blastp_compressed_lookup`), the ideal Karlin block (`ideal_karlin_params_of`), the
    // ungapped extensions (`x_candidate_of!`), the gapped ones (`BlastpScoreMatrix`), the
    // chaining (the typed spelling) and the composition-based redo (its matrix information and
    // workspace). Every matrix of NCBI's tables runs with any of its rows; IDENTITY, which has no
    // composition data, in mode 0 (the options handler resets the others, `identity_cbs_reset`;
    // item SC4b). psiblast's first round is BLASTP's search, and its later rounds search the PSSM
    // of the previous one with the matrix and the gap costs of the search (its background and
    // frequency ratios, `score_block`; the contexts' Karlin blocks, `pssm_hooks::psi_contexts`;
    // the positives, `pssm_search::traceback0::final_hsp`; and the table's gapped block): every
    // matrix of NCBI's tables but IDENTITY, which psiblast's options handler refuses as NCBI's
    // does (`std_matrix_only`). `-in_pssm` and `-in_msa` run with every supported matrix and gap
    // pair too (line PS, PS7b): `PssmReader` carries the options' matrix and gap costs for
    // frequency-ratios-only PSSMs, and the search's contexts, cutoffs, traceback, redo and later
    // rounds read them.
    // Unified P-values (a `u` after the mode, BLASTP only) run in the composition-based redo
    // (`kappa::evalue_adjust_contexts`: each query's E-values take the lengths and the search
    // space that NCBI 2.17.0 reads, the next query's of the batch; item X5 of line RG). A search
    // that IDENTITY resets to mode 0 has none (`identity_cbs_reset`).
    // Every composition mode runs (item SC5 of line NP). Mode 0 runs BLASTP's ordinary traceback
    // (`traceback.rs`), psiblast's first round of a FASTA query too (with psiblast's hit list
    // size, `traceback_hitlist_size`), and the PSSM's of psiblast `-in_pssm` and of its later
    // rounds (`pssm_search::traceback0`). Modes 1 to 3 run the composition-based redo, whose
    // matrix adjustment rule the mode picks (`blast_adjust_scores`: 1 scales the matrix by the
    // ratio of the Lambdas, 3 always adjusts it to the target relative entropy), psiblast's first
    // round of a FASTA query too; psiblast's PSSM searches run modes 2 and 3 as 1
    // (`PsiBlastSetupScoreBlock`, the options), and mode 1 as the position-based redo
    // (`pssm_search::redo1`). rpsblast's search reads its modes in `rps_search` (item PS11b of
    // line PS).
    Ok(())
}

/// `protein_options_check::check_identity_compressed_lookup` of a BLASTP or psiblast search.
fn check_identity_compressed_lookup_of(args: &ResolvedBlastpArgs) -> Result<()> {
    crate::blastinput::protein_options_check::check_identity_compressed_lookup(
        &args.matrix_name,
        args.lookup_table_type == BlastpLookupTableType::CompressedAaLookupTable,
        args.word_size as i32,
        args.app.ncbi_name(),
        args.program_name(),
    )
}

/// The report of one requested BLASTP format: the pairwise report (outfmt 0, and the
/// query-anchored outfmt 1 to 4: `PairwiseView`), the default outfmt 6 and 7, the tabular reports with a field list or a delimiter and outfmt 10
/// and 20 (`tabular`), the Seq-annot of Seq-aligns of each query (outfmt 8, 9, 12;
/// `seqalign`), BLAST XML (outfmt 5; `blast_xml`), or the XML2 / JSON documents (outfmt 15 and
/// 16; `blast_xml2`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum BlastpReport {
    /// Outfmt 0 to 4 (`Text` holds 6 and 7 only).
    Pairwise(crate::report::pairwise::PairwiseView),
    Text(OutputFormat),
    /// NCBI's `CBlastTabularInfo` with a field list or a delimiter
    /// (`tabular::custom_tabular_spec`, `TabularSpec::of_app`), through the shared writer
    /// (`report::tabular`, `tabular::write_blastp_tabular`).
    CustomTabular(&'static crate::report::tabular::TabularSpec),
    Seqalign(crate::report::serial::SerialFormat),
    Xml,
    Xml2(crate::report::blast_xml2::Xml2Kind),
    /// The BLAST archive (outfmt 11, `archive`): one document per NCBI query batch.
    Archive,
}

impl BlastpReport {
    /// Whether the report's writer writes the warnings that come after the last query's report
    /// before its epilog (`QueryWarnings::after_last_query`): psiblast's reports, outfmt 0, 5
    /// (before `m_SerialXmlEnd`, blast_format.cpp:2242), 6, 7, 10, 13 to 16 (before `PrintEpilog`
    /// writes the held last report and master file, blast_format.cpp:2204-2235; the XML2 and JSON
    /// epilog makes the held report, `blast_xml::write_blastp_xml`) and 20.
    fn writes_after_last_query(self) -> bool {
        matches!(
            self,
            BlastpReport::Pairwise(_)
                | BlastpReport::Xml
                | BlastpReport::Xml2(_)
                | BlastpReport::Text(OutputFormat::Tabular | OutputFormat::TabularWithComments)
                | BlastpReport::CustomTabular(_)
        )
    }

    /// The report as the first format of a run that NCBI's prefetch of each query batch
    /// asks (`shared::PrefetchFormat`, the one owner of whether a batch prefetches).
    fn prefetch_format(
        self,
        archive_after_prefetch: bool,
    ) -> crate::algorithm::common::database::PrefetchFormat {
        use crate::blastinput::app::output_format::{
            ARCHIVE_FORMAT, JSON, JSON_S, TABULAR, TABULAR_WITH_COMMENTS, XML, XML2, XML2_S,
        };
        use crate::report::blast_xml2::Xml2Kind;
        crate::algorithm::common::database::PrefetchFormat::of(
            match self {
                BlastpReport::Pairwise(view) => view.outfmt(),
                BlastpReport::Text(outfmt) => outfmt as i32,
                // NCBI's `s_IsPrefetchFormat` prefetches for every tabular format (6, 7, 10 and
                // 20): they read the subjects as 6 and 7 do; the rows' own lookups of the taxonomy
                // names come with the rows (`report::tabular::TabularNames`).
                BlastpReport::CustomTabular(spec) => match spec.kind {
                    crate::report::tabular::TabularKind::Commented => TABULAR_WITH_COMMENTS,
                    _ => TABULAR,
                },
                BlastpReport::Xml => XML,
                BlastpReport::Seqalign(serial) => serial.outfmt(),
                BlastpReport::Xml2(kind) => match kind {
                    Xml2Kind::Single16 => XML2_S,
                    Xml2Kind::Single15 => JSON_S,
                    Xml2Kind::Files14 => XML2,
                    Xml2Kind::Files13 => JSON,
                },
                BlastpReport::Archive => ARCHIVE_FORMAT,
            },
            archive_after_prefetch,
        )
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1066-1133 (cited at
    // `shared::PrefetchFormat::report_rows`)
    /// Which rows of the report, as the first format of a run (`archive_after_prefetch`, as
    /// `prefetch_format`), read the subjects' Bioseqs, which NCBI's formatters fetch one by one
    /// where a batch's prefetch does not run: a custom tabular report's only for fields that read
    /// them (`TabularSpec::subject_fetch`); none of the Seq-annots (8, 9 and 12) and the archive
    /// (11) (`shared::PrefetchFormat::report_rows`, the one owner); every row of the other formats.
    /// The one answer of the loads of a database's subjects (`report_prep::
    /// prefetch_reported_subjects`) and of the reads of the `-subject` records
    /// (`report_prep::RecordReads`).
    fn report_rows(self, archive_after_prefetch: bool) -> crate::report::tabular::SubjectFetch {
        self.prefetch_format(archive_after_prefetch)
            .report_rows(match self {
                BlastpReport::CustomTabular(spec) => {
                    spec.subject_fetch(crate::blastinput::app::Program::Blastp)
                }
                _ => crate::report::tabular::SubjectFetch::Every,
            })
    }

    /// Whether NCBI prefetches the subjects that each query batch reports before the batch's
    /// reports (outfmt 0 to 7 and 13 to 18, 10 and 20 as 6 and 7; with
    /// `PRE_FETCH_SEQS_LIMIT=2147483647` also 8, 9 and 12, and psiblast's / multi-round
    /// deltablast's archive 11, `database::prefetches_subjects`): as the call's first
    /// report, the posts of that prefetch go with the query warnings. The archive of the other
    /// applications fetches nothing; the XML2 and JSON `Hit`s write only the texts of their own
    /// lookups (`database::RowLookups::Taxids`). At the call's limit `limit`
    /// (`BlastpReports::prefetch_limit`), which every reader of the call's prefetch takes.
    fn prefetches_subjects(self, archive_after_prefetch: bool, limit: Option<i32>) -> bool {
        crate::algorithm::common::database::prefetches_subjects_at(
            Some(self.prefetch_format(archive_after_prefetch)),
            limit,
        )
    }

    /// Whether the report reads the sequence that NCBI's formatters find by a subject's Seq-align
    /// id: every one but the Seq-annots, the archive and a table of fields that read nothing of
    /// the subject (`report::tabular::reads_subject`).
    fn reads_subjects(self) -> bool {
        match self {
            BlastpReport::Seqalign(_) | BlastpReport::Archive => false,
            BlastpReport::CustomTabular(spec) => {
                spec.reads_subject(crate::blastinput::app::Program::Blastp)
            }
            BlastpReport::Pairwise(_)
            | BlastpReport::Text(_)
            | BlastpReport::Xml
            | BlastpReport::Xml2(_) => true,
        }
    }

    // NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:250-258
    /// The report as its writer reads the subjects, the one owner of what psiblast
    /// `-phi_pattern`'s archive reads (`phi`: the call is PHI-BLAST's round): that archive is the
    /// round's outfmt 0 report (`report_write::write_phi_archive_round`, NCBI's `PrintPhiResult`
    /// after the round's prefetch, which the archive asks: `report_prep::prefetch_format`), so it
    /// loads the subjects as outfmt 0's report does, one by one where that prefetch is off. Every
    /// other report reads as itself.
    fn read_as(self, phi: bool) -> Self {
        match self {
            BlastpReport::Archive if phi => {
                BlastpReport::Pairwise(crate::report::pairwise::PairwiseView::Pairwise)
            }
            report => report,
        }
    }

    /// The call's reports `formats` as their writers read the subjects (`read_as`), in their order.
    fn read_plans(formats: &[BlastpReport], args: &ResolvedBlastpArgs) -> Vec<BlastpReport> {
        formats
            .iter()
            .map(|report| report.read_as(args.phi.is_some()))
            .collect()
    }

    /// The `-outfmt` value `outfmt` of a requested format whose writer reads the subjects as
    /// `self` (its read plan, `read_as`): a pairwise report's own number (PHI-BLAST's archive
    /// reads as outfmt 0's report), else `outfmt`. The rules of a format's subject loads that
    /// take `-outfmt` values take this (`report_prep::ReportPrep::read_outfmts`).
    fn read_outfmt(self, outfmt: &[u8]) -> std::borrow::Cow<'_, [u8]> {
        match self {
            BlastpReport::Pairwise(view) => {
                std::borrow::Cow::Owned(view.outfmt().to_string().into_bytes())
            }
            _ => std::borrow::Cow::Borrowed(outfmt),
        }
    }

    // NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:296-310
    // NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:391-395,521-524,571-574
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/psi_pssm_input.cpp:409-445
    /// Whether the call's reports `formats` resolve the subjects' Seq-align ids in NCBI's scope
    /// (`common::database::ParsedShown::resolves_subject`), where a query of the batch that holds
    /// such an id takes the subject's place (`ListedTitles::refuse_ids_of_queries`): a report
    /// reads their Bioseqs, or the batches' prefetch loads them (the first format's, unless the
    /// call's `PRE_FETCH_SEQS_LIMIT`, `limit`, turns it off for every batch: 0 for a domain section
    /// with rounds, which NCBI formats with no prefetch, `BlastpReports::prefetch_limit`; review 6
    /// of line DBID item dlzpdb, row `db.dlz.x7.ql.pd.it2.f6e`). psiblast's and deltablast's rounds
    /// read the aligned letters of the subjects from that scope for a PSSM, whatever the format,
    /// where the call can make one (`psi_reads`, `psi_reads_scope`; review 3 of line RG-KB item
    /// 12, F1).
    fn resolve_subjects(
        formats: &[BlastpReport],
        app: BlastpApp,
        archive_after_prefetch: bool,
        (psi_reads, limit): (bool, Option<i32>),
    ) -> bool {
        (app.is_psi() && psi_reads)
            || formats.iter().any(|format| format.reads_subjects())
            || (formats
                .first()
                .is_some_and(|format| format.prefetches_subjects(archive_after_prefetch, limit))
                && !crate::algorithm::common::database::prefetch_always_off_at(
                    report_prep::prefetch_format(archive_after_prefetch, formats),
                    limit,
                ))
    }

    /// Whether the call reads its subjects' letters from NCBI's scope for a PSSM: psiblast's
    /// one round that saves its PSSM (`-save_pssm_after_last_round` with `-out_pssm` or
    /// `-out_ascii_pssm`: `args.psi_pssm`, `psiblast::pssm::PsiblastPssmOptions::request`) or a
    /// round (`round`) that makes the PSSM of the next round or the last one saved
    /// (`PsiRoundIo::may_make_next`).
    ///
    /// NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:296-310
    fn psi_reads(
        args: &ResolvedBlastpArgs,
        round: Option<&crate::algorithm::psiblast::rounds::PsiRoundIo>,
    ) -> bool {
        args.psi_pssm.is_some()
            || round.is_some_and(crate::algorithm::psiblast::rounds::PsiRoundIo::may_make_next)
    }

    /// The call's reports `formats` of the round `round` as line RG item X7 sorts them
    /// (`report::query_bioseq::FoundWriters`). A call that makes a PSSM (`psi_reads`: a psiblast
    /// or deltablast round that makes the next round's or the saved one) reads the found query's
    /// letters as NCBI's (`psi_round::SubjectKeys::letters`, line RG-XT item X7-2d), so its
    /// writers are any other call's, but that its `FoundWriters::search_reads` says so for the one
    /// walk that reads it, which notes each scope apart (decision KB-65-PERFMT): LOSAT's one PSSM
    /// of the call reads the notes of one batch's scope (`query_bioseq::check`).
    fn found_writers(
        args: &ResolvedBlastpArgs,
        formats: &[BlastpReport],
        round: Option<&crate::algorithm::psiblast::rounds::PsiRoundIo>,
    ) -> crate::report::query_bioseq::FoundWriters<'static> {
        Self::found_writers_of(args, formats, round, args.subject_finds.is_some())
    }

    /// `found_writers`, where `subject_set` says whether the run's `-subject` records have finds
    /// (`ResolvedBlastpArgs::subject_finds`, or their resolution): its archive is then the
    /// `-subject` archive (`FoundWriter::SubjectArchive`, line RG-XT item X7-6).
    fn found_writers_of(
        args: &ResolvedBlastpArgs,
        formats: &[BlastpReport],
        round: Option<&crate::algorithm::psiblast::rounds::PsiRoundIo>,
        subject_set: bool,
    ) -> crate::report::query_bioseq::FoundWriters<'static> {
        use crate::report::query_bioseq::FoundWriter;
        crate::report::query_bioseq::FoundWriters {
            program: crate::blastinput::app::Program::Blastp,
            writers: formats
                .iter()
                .map(|format| match *format {
                    BlastpReport::Pairwise(crate::report::pairwise::PairwiseView::Pairwise) => {
                        FoundWriter::Pairwise
                    }
                    BlastpReport::Pairwise(_) => FoundWriter::Anchored,
                    BlastpReport::Text(
                        OutputFormat::Tabular | OutputFormat::TabularWithComments,
                    ) => FoundWriter::Table(None),
                    BlastpReport::CustomTabular(spec) => FoundWriter::Table(Some(spec)),
                    BlastpReport::Archive if args.phi.is_some() => FoundWriter::Pairwise,
                    BlastpReport::Archive if subject_set => FoundWriter::SubjectArchive,
                    BlastpReport::Seqalign(_) | BlastpReport::Archive => FoundWriter::Annots,
                    BlastpReport::Xml => FoundWriter::Xml,
                    BlastpReport::Text(_) | BlastpReport::Xml2(_) => FoundWriter::Structured,
                })
                .collect(),
            search_reads: if Self::psi_reads(args, round) {
                match args.app {
                    BlastpApp::Deltablast => crate::report::query_bioseq::SearchReads::Deltablast,
                    _ => crate::report::query_bioseq::SearchReads::Psiblast,
                }
            } else {
                crate::report::query_bioseq::SearchReads::None
            },
            finds: Self::written_finds(args),
            alone: false,
            split: false,
        }
    }

    // NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:535-537
    /// Which finds of a reported sequence as a query the reports of `args`' calls may write
    /// (`report::query_bioseq::WrittenFinds`): none with a PSSM query (`-in_pssm`, `-in_msa`) of
    /// iupacaa letters with one in lower case (`BioseqLetters::LowerCasePssm`, which NCBI's found
    /// Bioseq shows and counts as they are while LOSAT's found query holds the capitals; review 1
    /// A2 of line XT item X7-2b, B3, decisions XT-115-6, XT-X7-2b-17; deltablast's `-query_loc`
    /// letters, `BioseqLetters::QueryLocRecord`, are the found query's: XT-X7-2b-20), only
    /// non-letter-reading tables and the organism report with a pattern (`-phi_pattern`,
    /// `TabularSubjects::of_occurrences`, item PS8b, while letter-reading tables and generated-id
    /// finds stay refused per decision XT-X7-2b-12, and its archive is pairwise in
    /// `found_writers`), else all (blastp; psiblast, also its PSSM searches, `-in_pssm`, `-in_msa`
    /// and the later rounds, whose scope holds the PSSM query's Bioseq with its ids,
    /// psiblast_app.cpp:535-537, and finds it by a reported sequence's Seq-align id as it finds a
    /// FASTA query; deltablast, which always reads FASTA queries into its scope,
    /// deltablast_app.cpp:293; and rpsblast, whose scope finds a query by a profile's Seq-id as
    /// blastp's finds it by a subject's, line RG item X7-3 slice b-4; a `-query_loc` range's own
    /// ids are the caller's refusal, `resolve_seen_queries`' `can_show`).
    fn written_finds(args: &ResolvedBlastpArgs) -> crate::report::query_bioseq::WrittenFinds {
        use crate::algorithm::pssm_search::BioseqLetters;
        use crate::report::query_bioseq::WrittenFinds;
        let lower_case_pssm = args
            .psi_search
            .as_ref()
            .is_some_and(|psi| matches!(psi.bioseq_letters, Some(BioseqLetters::LowerCasePssm(_))));
        if lower_case_pssm {
            return WrittenFinds::Refused;
        }
        if args.phi.is_some() {
            return WrittenFinds::WithoutRows;
        }
        WrittenFinds::All
    }

    /// Whether the report is tabular (outfmt 6, 7, 10 and 20), which reads the tabular subject
    /// IDs (`report::tabular::writes_rows`: not the organism report).
    fn is_tabular(self) -> bool {
        match self {
            BlastpReport::Text(OutputFormat::Tabular | OutputFormat::TabularWithComments) => true,
            BlastpReport::CustomTabular(spec) => spec.writes_rows(),
            _ => false,
        }
    }

    /// The subject ids that the report prints (`PrintedIds`): none but in a table.
    fn printed_ids(self) -> crate::report::tabular::PrintedIds {
        match self {
            BlastpReport::CustomTabular(spec) => crate::report::tabular::PrintedIds::of(Some(spec)),
            _ if self.is_tabular() => crate::report::tabular::PrintedIds::of(None),
            _ => crate::report::tabular::PrintedIds::default(),
        }
    }
}

/// The Seq-annot format of a `-outfmt` value (outfmt 8, 12), read as NCBI reads the value
/// (`app::parse_formatting_string`, which drops a custom specification of these formats);
/// `None` for the other formats.
fn blastp_seqalign_format(outfmt: impl AsRef<[u8]>) -> Option<crate::report::serial::SerialFormat> {
    let choice = crate::blastinput::app::parse_formatting_string(outfmt).ok()?;
    crate::report::serial::SerialFormat::of(crate::blastinput::app::ReportFormat::from_number(
        choice.number,
    )?)
}

/// Whether NCBI's result of each query has no alignment set: a query of a batch that was not
/// searched (`query_batch_skipped`), but the merge of several volumes gives each query a set, empty
/// for such a batch, so outfmt 7 counts `# 0 hits found` there (review A of PS12a, S2's rpsblast
/// half), XML2 and JSON write `hits` and the plain message, the organism report its header
/// (PS15a-2 review B1).
/// NCBI reference (598d8ae6): c++/src/algo/blast/api/rpsblast_local.cpp:155-180
fn no_alignment_sets(
    query_batch_skipped: &[bool],
    rps_multi_volume: bool,
) -> std::borrow::Cow<'_, [bool]> {
    if rps_multi_volume {
        std::borrow::Cow::Owned(vec![false; query_batch_skipped.len()])
    } else {
        std::borrow::Cow::Borrowed(query_batch_skipped)
    }
}

/// Whether an RPS search of `app` counts the identities of its HSPs again for the report `outfmt`
/// (a `-outfmt` value): not for a custom table, whose writer counts on the rows itself, nor for the
/// Seq-aligns as they are (outfmt 8, 9, 11 and 12, `ReportFormat::writes_seqaligns`), whose
/// `num_ident` is the traceback's count, nor for the organism report (outfmt 18), which shows none.
/// A search counts once for all its reports (`PrelimRun::rps_recount_identities`), so the library
/// searches the formats of the two answers apart (`api::run::call_groups`; 11 and 18 have a search
/// of their own by `BlastpApp::list_cut`).
pub(crate) fn rps_counts_again(app: BlastpApp, outfmt: impl AsRef<[u8]>) -> bool {
    use crate::blastinput::app::{parse_formatting_string, ReportFormat};
    let outfmt = outfmt.as_ref();
    super::tabular::custom_tabular_spec(outfmt, app).is_none()
        && !parse_formatting_string(outfmt)
            .ok()
            .and_then(|choice| ReportFormat::from_number(choice.number))
            .is_some_and(ReportFormat::writes_seqaligns)
}

/// The pairwise view (`PairwiseView::of`) of the format number `number`: outfmt 0 and the
/// query-anchored 1 to 4, which BLASTP, RPSBLAST and PSIBLAST all write (psiblast's since item
/// PS15b-2, each round's section as its outfmt 0 round). NCBI's application writes 0 to 4 through
/// one frame (`PrintProlog`, the query batches, `PrintOneResultSet`), and so does LOSAT; `None`
/// for the other formats.
fn blastp_pairwise_view_of(number: i32) -> Option<crate::report::pairwise::PairwiseView> {
    crate::blastinput::app::ReportFormat::from_number(number)
        .and_then(crate::report::pairwise::PairwiseView::of)
}

/// The format of a `-outfmt` value that is outfmt 0, 6 or 7 to LOSAT's own writers (not a custom
/// table, `tabular::custom_tabular_spec`), its number read as NCBI reads it
/// (`app::parse_formatting_string`: `06` and `+6` are 6), on the command line (its value
/// `FormatChoice::normalized`) and in the library (the caller's value as given) alike; an error
/// for the other numbers.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:2829
fn blastp_text_format(outfmt: impl AsRef<[u8]>) -> std::result::Result<OutputFormat, String> {
    let outfmt = outfmt.as_ref();
    match crate::blastinput::app::parse_formatting_string(outfmt).map(|choice| choice.number) {
        Ok(0) => Ok(OutputFormat::Pairwise),
        Ok(6) => Ok(OutputFormat::Tabular),
        Ok(7) => Ok(OutputFormat::TabularWithComments),
        _ => Err(format!(
            "Unsupported output format: {}. Supported: 0, 6, 7",
            OutputFormat::split_fields(&String::from_utf8_lossy(outfmt)).0
        )),
    }
}

/// The query-anchored view of a `-outfmt` value of 1 to 4 (`blastp_pairwise_view_of`), read as NCBI reads the value; `None` for the other formats. The
/// words after the number (the library's value as given) are dropped, as NCBI drops them for
/// every format but the tables (`parse_formatting_string`) and the command line's value does
/// (`FormatChoice::normalized`).
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:2845-2851
fn blastp_query_anchored_view(
    outfmt: impl AsRef<[u8]>,
) -> Option<crate::report::pairwise::PairwiseView> {
    let choice = crate::blastinput::app::parse_formatting_string(outfmt).ok()?;
    blastp_pairwise_view_of(choice.number)
        .filter(|view| *view != crate::report::pairwise::PairwiseView::Pairwise)
}

/// Whether a `-outfmt` value is the BLAST archive (outfmt 11), read as NCBI reads it (a
/// specification after the number is ignored).
fn blastp_is_archive(outfmt: impl AsRef<[u8]>) -> bool {
    crate::blastinput::app::parse_formatting_string(outfmt).is_ok_and(|choice| {
        crate::blastinput::app::ReportFormat::from_number(choice.number)
            == Some(crate::blastinput::app::ReportFormat::ArchiveFormat)
    })
}

/// Whether a `-outfmt` value is BLAST XML (outfmt 5), read as NCBI reads it.
fn blastp_is_xml(outfmt: impl AsRef<[u8]>) -> bool {
    crate::blastinput::app::parse_formatting_string(outfmt).is_ok_and(|choice| {
        crate::blastinput::app::ReportFormat::from_number(choice.number)
            == Some(crate::blastinput::app::ReportFormat::Xml)
    })
}

/// The XML2 / JSON document of a `-outfmt` value (outfmt 13 to 16), read as NCBI reads it;
/// `None` for the other formats. Outfmt 13 and 14 write files next to `-out`: only the command
/// line reaches them (`resolve_for_formats` stops the other callers at NCBI's XInclude check).
fn blastp_xml2_kind(outfmt: impl AsRef<[u8]>) -> Option<crate::report::blast_xml2::Xml2Kind> {
    use crate::blastinput::app::ReportFormat;
    let choice = crate::blastinput::app::parse_formatting_string(outfmt).ok()?;
    crate::report::blast_xml2::Xml2Kind::of(ReportFormat::from_number(choice.number)?)
}

/// Whether the block search takes this XML2 / JSON document: all four (outfmt 13 to 16). Outfmt 13
/// and 14 (`Files13`, `Files14`) write one side file per report and a master file at `-out`; the
/// side files are made by the same `Xml2Document` as the single-stream forms, whose only state
/// that outlives a report (`written`, which numbers the side file and the master's list, `started`
/// and the held report of a `-subject` run) is in `Xml2Carry`, and `FsSideFiles` keeps nothing
/// between calls (`x_query_blocks.rs`, module doc). No NCBI counterpart: chooses LOSAT's path.
fn x_xml2_kind_takes_blocks(kind: crate::report::blast_xml2::Xml2Kind) -> bool {
    use crate::report::blast_xml2::Xml2Kind;
    matches!(
        kind,
        Xml2Kind::Single15 | Xml2Kind::Single16 | Xml2Kind::Files13 | Xml2Kind::Files14
    )
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:1264-1283
fn write_blastp_outfmt7_header<W: Write>(
    writer: &mut W,
    context: &ReportContext,
    query_title: &[u8],
    fields: &[crate::report::tabular::TabularField],
    num_hits: usize,
    batch_skipped: bool,
    iteration: Option<u32>,
) -> std::io::Result<()> {
    let version_str = crate::wording::REPORT_VERSION;
    writeln!(
        writer,
        "# {} {}",
        context.program.to_uppercase(),
        version_str
    )?;
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:1297-1298
    // psiblast's tabular reports carry their round (`x_PrintTabularReport` of `results` and `itr_num`,
    // blast_format.cpp:1458): 1, or the round of the round driver (`psi_round`).
    if let Some(iteration) = iteration {
        writeln!(writer, "# Iteration: {iteration}")?;
    }
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:1305-1308
    // The title's bytes (`write_outfmt7_query_line`), as NCBI's reader keeps them
    // (`FastaRecord::title`).
    crate::report::outfmt6::write_outfmt7_query_line(writer, query_title)?;
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:790-803
    if let Some(db) = context
        .database_name
        .as_deref()
        .or(context.subject_name.as_deref())
    {
        writer.write_all(b"# Database: ")?;
        writer.write_all(db)?;
        writer.write_all(b"\n")?;
    }
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:1277-1278
    // A query of an unsearched batch has no Seq-align set, so no hit count is written.
    if batch_skipped {
        return Ok(());
    }
    if num_hits > 0 {
        let field_list = fields
            .iter()
            .map(|field| field.header_name())
            .collect::<Vec<_>>()
            .join(", ");
        writeln!(writer, "# Fields: {}", field_list)?;
    }
    writeln!(writer, "# {} hits found", num_hits)?;
    Ok(())
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:225-231
/// The subject ID of the tabular formats of every subject, by subject index
/// (`report::defline::tabular_subject_id`: the title's first word, or the local ID, and
/// for `lcl|Subject_...` the first word of `GenerateDefline`, which is `unnamed` for a
/// protein without a title), as the other programs'; `None` where `GenerateDefline` throws
/// (`common::tabular::SubjectId`), whose rows NCBI writes with its catch's values
/// (`report::tabular::SubjectLookup::Failed`) or stops at (`report::tabular::row_stop_end`).
///
/// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:863-870
fn tabular_subject_ids(
    subjects: &[FastaRecord],
) -> Vec<crate::algorithm::common::tabular::SubjectId> {
    subjects
        .iter()
        .map(|subject| {
            subject
                .subject_tabular_id(true)
                .ok()
                .flatten()
                .map(Arc::from)
        })
        .collect()
}

/// The records of the call's `-subject` set as `-parse_deflines` reads them, by subject index (the
/// set's one table, `FastaSubjects::parsed`); none for a database's listed titles, which parse
/// their own, and without the option.
fn set_parsed<'a>(
    subject_source: BlastpSubjectSource<'a>,
    args: &ResolvedBlastpArgs,
    listed_titles: bool,
) -> &'a [Option<Arc<crate::report::db_subject::ParsedSubject>>] {
    match subject_source.fasta() {
        Some(set) if args.parse_deflines && !listed_titles => set.parsed(args.show_gis),
        _ => &[],
    }
}

/// The tabular subject ids of a subject set under `-parse_deflines`: `tabular_subject_ids`, with
/// `sseqid`, `sacc` and `saccver` of the records in `parsed` (`ParsedSubject::tabular_ids`). A
/// record whose ids LOSAT refuses is noted (`ParsedIds::problems`), for the call that reads it to
/// refuse (`parsed_ids_of`).
fn record_tabular_ids(
    subjects: &[FastaRecord],
    parsed: &[Option<Arc<crate::report::db_subject::ParsedSubject>>],
) -> crate::blastinput::coded_subjects::ParsedIds {
    let mut ids = tabular_subject_ids(subjects);
    let mut accessions = vec![None; ids.len()];
    let mut problems = Vec::new();
    for (index, subject) in parsed.iter().enumerate() {
        let Some(subject) = subject else {
            continue;
        };
        // No ids where the lookup throws (`ParsedSubject::tabular_ids`).
        match subject.tabular_ids(true) {
            Err(problem) => problems.push((index, problem)),
            Ok(found) => {
                ids[index] = found.as_ref().map(|[id, _, _]| Arc::from(id.as_slice()));
                accessions[index] =
                    found.map(|[_, accession, version]| [Arc::from(accession), Arc::from(version)]);
            }
        }
    }
    crate::blastinput::coded_subjects::ParsedIds {
        ids,
        accessions,
        problems,
    }
}

/// The tabular ids of the subjects `set` under `-parse_deflines` (`record_tabular_ids`, made once
/// for the whole set), with the `parsed` records of the set's subjects. The refusal of the first
/// record whose ids LOSAT refuses, as one call that reads the set's records meets it first.
fn parsed_ids_of<'a>(
    set: FastaSubjects<'a>,
    show_gis: bool,
    parsed: &[Option<Arc<crate::report::db_subject::ParsedSubject>>],
    program: &str,
) -> Result<crate::blastinput::coded_subjects::ParsedIdsOf<'a>> {
    let ids = set.parsed_ids(show_gis, record_tabular_ids);
    if let Some((index, problem)) = ids.problem {
        let subject = parsed[index]
            .as_ref()
            .expect("a record whose ids are refused is parsed");
        return Err(anyhow::anyhow!(
            "the subject record {} has {problem}, which is not supported by LOSAT's {program}",
            String::from_utf8_lossy(&subject.alignment_fasta())
        ));
    }
    Ok(ids)
}

/// The tabular subject id field of one subject that the default fields print: `saccver`. It is
/// the same id as `sseqid` and `sacc` for a `-subject` record and for a database sequence without
/// parsed Seq-ids; a database sequence with parsed Seq-ids has its own three
/// (`ParsedSubject::tabular_ids`).
#[derive(Clone, Copy)]
struct SubjectIdFields<'a> {
    accession_version: &'a [u8],
}

impl<'a> SubjectIdFields<'a> {
    /// The fields of one id.
    fn same(id: &'a [u8]) -> Self {
        SubjectIdFields {
            accession_version: id,
        }
    }

    /// The fields of subject `s_idx`: its id among `ids` (empty for none; a failed lookup's
    /// row stops before its `saccver`, `report::tabular::TabularRows::default_stop`), and its
    /// `saccver` among `accessions` where it has one.
    fn of(
        ids: &'a [crate::algorithm::common::tabular::SubjectId],
        accessions: &'a [Option<[Arc<[u8]>; 2]>],
        s_idx: usize,
    ) -> Self {
        let id = crate::algorithm::common::tabular::printed_id(ids, s_idx);
        match accessions.get(s_idx).and_then(Option::as_ref) {
            Some([_, version]) => SubjectIdFields {
                accession_version: version,
            },
            None => SubjectIdFields::same(id),
        }
    }

    /// The fields of subject `s_idx` in a report where the scope of its query finds the query
    /// Bioseq `found` for it (line RG item X7-2b, `database::ListedTitles::found_at`): that
    /// query's, as every table shows them (`tabular::TabularSubjects::values_for`); else `of`.
    fn shown(
        found: Option<&'a crate::report::shown_bioseq::FoundBioseq>,
        ids: &'a [crate::algorithm::common::tabular::SubjectId],
        accessions: &'a [Option<[Arc<[u8]>; 2]>],
        s_idx: usize,
    ) -> Self {
        match found {
            Some(found) => SubjectIdFields::same(&found.tabular_ids()[2]),
            None => SubjectIdFields::of(ids, accessions, s_idx),
        }
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hspstream.c:271-327
/// The Seq-aligns NCBI makes of the results `hit_lists`: one for each HSP of a `gapped` search,
/// one for each subject of an ungapped one (`-ungapped`, `shared::subject_seq_aligns`), which
/// the prefetch counts against `PRE_FETCH_SEQS_LIMIT` (`shared::prefetch_off`). Outfmt 7's
/// count takes those of the formatter, one for each HSP in both modes (`gapped` true).
fn blastp_seq_aligns(hit_lists: &[Option<BlastpHitList>], gapped: bool) -> usize {
    hit_lists
        .iter()
        .filter_map(|hit_list| hit_list.as_ref())
        .map(|hit_list| {
            hit_list
                .hsplist_array
                .iter()
                .take(hit_list.hsplist_count)
                .map(|hsp_list| {
                    crate::algorithm::common::database::subject_seq_aligns(
                        hsp_list.hsps.len(),
                        gapped,
                    )
                })
                .sum::<usize>()
        })
        .sum()
}

/// The tabular ids of the holder that the batch of the call's query `q_idx` only loads for the
/// subject `s_idx` (`report_prep::HeldLetters::batch_holder`, line DBID hlb), which its rows show
/// in the subject's place: `Some(None)` where the lookup gives none
/// (`tabular::parsed_tabular_ids`; one that throws is refused before the reports where a table
/// reads it, `ListedTitles::tabular_subject_ids`). `None` where the rows show no batch holder.
#[cold]
#[inline(never)]
fn batch_holder_ids(
    held: &report_prep::HeldLetters,
    q_idx: usize,
    s_idx: usize,
) -> Option<Option<[Vec<u8>; 3]>> {
    let (holder, _) = held.batch_holder(q_idx, s_idx)?;
    Some(super::tabular::parsed_tabular_ids(holder, false).unwrap_or_default())
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:1100-1108
/// The default tabular reports (outfmt 6 and 7 with the `std` fields and a tab), from the final
/// hit lists; the others are written by `tabular::write_blastp_tabular`. A row where NCBI has no
/// result (`TabularRows::default_stop`) ends the run with `application`'s refusal, which names
/// its subject as `stopped` says of the row's query and subject (`report::tabular::row_stop_end`).
/// A subject for which the scope of the rows' query finds a query Bioseq (`listed_titles`,
/// `ListedTitles::found_at`; a `-subject` record's, `subject_seen` by its subject index, line
/// RG-XT item X7-6) shows that query's `saccver`, as every table does
/// (`tabular::TabularSubjects::values_for`); one for which the rows' query's batch only loads a
/// holder (`held`, `report_prep::HeldLetters::batch_holder`, line DBID hlb) shows the holder's.
/// The throws (`loads`) and the holders are those of the rows' query, or of `rows_query` where
/// that is given (psiblast `-phi_pattern`'s batch whose rows are its first query's, the subjects
/// its query's with letters; line DBID hlb 2c, review rv2c S1).
fn write_blastp_tabular_hit_lists(
    hit_lists: &[Option<BlastpHitList>],
    outfmt: OutputFormat,
    writer: &mut impl crate::report::ostream::ReportWrite,
    query_ids: &[Arc<[u8]>],
    query_titles: &[Arc<[u8]>],
    subject_ids: &[crate::algorithm::common::tabular::SubjectId],
    subject_accessions: &[Option<[Arc<[u8]>; 2]>],
    (listed_titles, subject_seen): (
        Option<&database::ListedTitles<'_>>,
        crate::report::query_bioseq::FoundFrom<'_>,
    ),
    (loads, held, rows_query): (
        &crate::report::db_subject::HitLoads,
        &report_prep::HeldLetters,
        Option<usize>,
    ),
    query_batch_skipped: &[bool],
    hits_found: Option<&[usize]>,
    context: &ReportContext,
    probe: Option<&mut FormatProbe<'_>>,
    warnings: Option<&mut crate::report::query_warnings::QueryWarnings<'_>>,
    epilog: bool,
    queries_before: usize,
    iteration: Option<u32>,
    query_other_coding: Option<i32>,
    (stopped, application): (
        &dyn Fn(usize, usize) -> crate::report::tabular::StoppedSubject,
        &str,
    ),
) -> Result<()> {
    // The query Bioseqs that NCBI's scope finds for reported subjects (line RG item X7-2b) and the
    // holders that some query batches only load (line DBID hlb); none in an ordinary run, which
    // specializes with `HAS_FOUND = false` so the hot loop pays no found-subject checks or extra
    // live registers.
    let finding = listed_titles.filter(|titles| titles.seen().any());
    if finding.is_some() || subject_seen.any() || held.reads_pairs() {
        let found_at = |query: usize, rank: usize| match finding {
            Some(titles) => titles.found_at(query, rank).map(|(found, _)| found),
            None => subject_seen.of(query, u32::try_from(rank).ok()?),
        };
        write_blastp_tabular_hit_lists_with::<true>(
            hit_lists,
            outfmt,
            writer,
            query_ids,
            query_titles,
            subject_ids,
            subject_accessions,
            Some(&found_at),
            (loads, held, rows_query),
            query_batch_skipped,
            hits_found,
            context,
            probe,
            warnings,
            epilog,
            queries_before,
            iteration,
            query_other_coding,
            (stopped, application),
        )
    } else {
        write_blastp_tabular_hit_lists_with::<false>(
            hit_lists,
            outfmt,
            writer,
            query_ids,
            query_titles,
            subject_ids,
            subject_accessions,
            None,
            (loads, held, rows_query),
            query_batch_skipped,
            hits_found,
            context,
            probe,
            warnings,
            epilog,
            queries_before,
            iteration,
            query_other_coding,
            (stopped, application),
        )
    }
}

#[allow(clippy::type_complexity)]
fn write_blastp_tabular_hit_lists_with<'f, const HAS_FOUND: bool>(
    hit_lists: &[Option<BlastpHitList>],
    outfmt: OutputFormat,
    writer: &mut impl crate::report::ostream::ReportWrite,
    query_ids: &[Arc<[u8]>],
    query_titles: &[Arc<[u8]>],
    subject_ids: &[crate::algorithm::common::tabular::SubjectId],
    subject_accessions: &[Option<[Arc<[u8]>; 2]>],
    finding: Option<&dyn Fn(usize, usize) -> Option<&'f crate::report::shown_bioseq::FoundBioseq>>,
    (loads, held, rows_query): (
        &crate::report::db_subject::HitLoads,
        &report_prep::HeldLetters,
        Option<usize>,
    ),
    query_batch_skipped: &[bool],
    hits_found: Option<&[usize]>,
    context: &ReportContext,
    mut probe: Option<&mut FormatProbe<'_>>,
    mut warnings: Option<&mut crate::report::query_warnings::QueryWarnings<'_>>,
    epilog: bool,
    queries_before: usize,
    iteration: Option<u32>,
    query_other_coding: Option<i32>,
    (stopped, application): (
        &dyn Fn(usize, usize) -> crate::report::tabular::StoppedSubject,
        &str,
    ),
) -> Result<()> {
    // Index of the next HSP in the final hit list (collect_hits_from_hit_lists order).
    let mut hsp_index = 0;
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:1264-1283,1322-1325
    for (q_idx, hit_list_opt) in hit_lists.iter().enumerate() {
        // The query's warnings come before its lines (`QueryWarnings`).
        if let Some(warnings) = warnings.as_deref_mut() {
            warnings.before_query(q_idx, &mut *writer)?;
        }
        if outfmt == OutputFormat::TabularWithComments {
            write_blastp_outfmt7_header(
                writer,
                context,
                &query_titles[q_idx],
                &crate::report::tabular::STD_FIELDS,
                // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:763-764
                // The formatter splits an ungapped search's Seq-align of a subject into one for
                // each HSP before the header counts them.
                hits_found.map_or_else(
                    || blastp_seq_aligns(std::slice::from_ref(hit_list_opt), true),
                    |found| found[q_idx],
                ),
                query_batch_skipped[q_idx],
                iteration,
            )?;
        }
        let Some(hit_list) = hit_list_opt else {
            // `~CBlastTabularInfo` of the query's report flushes the stream.
            writer.ncbi_flush()?;
            continue;
        };
        // The query's formatter (`report::tabular::TabularRows`): the subject that a row whose
        // load throws keeps (`TabularRows::write_thrown_default`).
        let mut rows = crate::report::tabular::TabularRows::default();
        for hsp_list in hit_list.hsplist_array.iter().take(hit_list.hsplist_count) {
            // The query Bioseq that the scope of the rows' query finds for the subject, looked
            // up once for its rows (`SubjectIdFields::shown`), else the ids of the holder that the
            // rows' query's batch only loads for it (`batch_holder_ids`, line DBID hlb).
            let (found_acc, held_ids) = if HAS_FOUND {
                let found = finding.and_then(|found_at| {
                    hsp_list
                        .hsps
                        .first()
                        .and_then(|first| found_at(first.q_idx as usize, first.s_idx as usize))
                        .map(|found| &found.tabular_ids()[2][..])
                });
                let held_ids = match found {
                    Some(_) => None,
                    None => hsp_list.hsps.first().and_then(|first| {
                        let q_idx = rows_query.unwrap_or(first.q_idx as usize);
                        batch_holder_ids(held, q_idx, first.s_idx as usize)
                    }),
                };
                (found, held_ids)
            } else {
                (None, None)
            };
            let found_acc = found_acc.or_else(|| {
                held_ids
                    .as_ref()
                    .map(|ids| ids.as_ref().map_or(&[][..], |[_, _, version]| &version[..]))
            });
            // The subject's load throws in the query's report where its batch has its prefetch
            // off (`report::db_subject::HitLoads::thrown_in`; none where the scope of its batch
            // finds the subject as a query): each row is written as the catch leaves it.
            let thrown = hsp_list.hsps.first().is_some_and(|first| {
                loads
                    .thrown_in(
                        rows_query.unwrap_or(first.q_idx as usize),
                        first.s_idx as usize,
                    )
                    .is_some()
            });
            // The subject's lookups that fail at its rows' `saccver` (`TabularRows::default_stop`):
            // a holder's where its rows show one.
            let failure = match &held_ids {
                Some(ids) => crate::algorithm::common::tabular::default_failure(
                    &[ids.as_ref().map(|_| Arc::from(&b""[..]))],
                    thrown,
                    0,
                ),
                None => hsp_list.hsps.first().and_then(|first| {
                    crate::algorithm::common::tabular::default_failure(
                        subject_ids,
                        thrown,
                        first.s_idx as usize,
                    )
                }),
            };
            // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:837-838
            // The subject's first row (the default fields read it) loads it where the query's
            // batch did not prefetch it (`QueryWarnings::subject_read`).
            if let (Some(first), Some(warnings), false) =
                (hsp_list.hsps.first(), warnings.as_deref_mut(), thrown)
            {
                warnings.subject_read(q_idx, first.s_idx, &mut *writer)?;
            }
            for hsp in &hsp_list.hsps {
                // The default fields read the letters of the query (`pident`, `mismatch`): a query
                // whose molecule is `other` ends the run at the first row.
                if let Some(coding) = query_other_coding {
                    return Err(crate::report::tabular::query_sequence_end(
                        writer,
                        &[],
                        coding,
                    ));
                }
                // NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_hits.h:153-166
                let query_id = query_ids
                    .get(hsp.q_idx as usize)
                    .map_or(&b""[..], |id| id.as_ref());
                // A row where NCBI has no result ends the run after its bytes before the stop.
                if let Some((written, stop)) =
                    rows.default_stop(query_id, failure, hsp.s_idx as usize)
                {
                    return Err(crate::report::tabular::row_stop_end(
                        writer,
                        &written,
                        stop,
                        stopped(rows_query.unwrap_or(hsp.q_idx as usize), stop.subject),
                        application,
                        || {
                            if let Some(warnings) = warnings.as_deref_mut() {
                                warnings.end_run();
                            }
                        },
                    ));
                }
                // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:1100-1108
                // One row per HSP; the probe marks the row without changing its bytes.
                if thrown {
                    if let Some(probe) = probe.as_mut() {
                        writer.flush()?;
                        probe.begin(hsp_index);
                    }
                    rows.write_thrown_default(
                        writer,
                        query_id,
                        |kept| {
                            let found = if HAS_FOUND {
                                finding.and_then(|found_at| found_at(hsp.q_idx as usize, kept))
                            } else {
                                None
                            };
                            let kept_held = match found {
                                None if HAS_FOUND => {
                                    let q_idx = rows_query.unwrap_or(hsp.q_idx as usize);
                                    batch_holder_ids(held, q_idx, kept)
                                }
                                _ => None,
                            };
                            match kept_held {
                                Some(ids) => std::borrow::Cow::Owned(
                                    ids.map_or_else(Vec::new, |[_, _, version]| version),
                                ),
                                None => std::borrow::Cow::Borrowed(
                                    SubjectIdFields::shown(
                                        found,
                                        subject_ids,
                                        subject_accessions,
                                        kept,
                                    )
                                    .accession_version,
                                ),
                            }
                        },
                        hsp.e_value,
                        hsp.bit_score,
                    )?;
                    if let Some(probe) = probe.as_mut() {
                        writer.flush()?;
                        probe.end(hsp_index);
                    }
                    hsp_index += 1;
                    continue;
                }
                rows.found(hsp.s_idx as usize);
                let subject_id = if HAS_FOUND {
                    match found_acc {
                        Some(acc) => SubjectIdFields::same(acc),
                        None => {
                            SubjectIdFields::of(subject_ids, subject_accessions, hsp.s_idx as usize)
                        }
                    }
                } else {
                    SubjectIdFields::of(subject_ids, subject_accessions, hsp.s_idx as usize)
                };
                // The columns inside the query row's range (a Smith-Waterman alignment's end gaps
                // in the query's row, and any trailing all-gap segment of a remapped `-subject`
                // PHI-BLAST HSP, are left out), as every table counts them.
                let counts = crate::report::serial::seqalign::AlignLengths {
                    length: hsp.length,
                    gaps: hsp.gap_letters(),
                    gap_opens: hsp.gapopen,
                }
                .within_query_range_for_score(
                    hsp.gap_info.as_deref().unwrap_or_default(),
                    hsp.raw_score,
                    0,
                );
                // The Seq-align's ends (`BlastpHsp::seqalign_ends`).
                let (q_end, s_end) = hsp.seqalign_ends();
                let marks = probe.as_deref_mut().map(|probe| (probe, hsp_index));
                crate::report::outfmt6::write_hit_row(writer, marks, || {
                    crate::report::outfmt6::HitFields {
                        query_id,
                        // The default fields' subject is `saccver`.
                        subject_id: subject_id.accession_version,
                        num_ident: hsp.num_ident,
                        length: counts.length,
                        mismatch: hsp.mismatch,
                        gapopen: counts.gap_opens,
                        q_start: hsp.q_start,
                        q_end,
                        s_start: hsp.s_start,
                        s_end,
                        e_value: hsp.e_value,
                        bit_score: hsp.bit_score,
                    }
                })?;
                hsp_index += 1;
            }
        }
        writer.ncbi_flush()?;
    }

    // The warnings after the last query's report (`QueryWarnings::after_last_query`).
    if let Some(warnings) = warnings {
        warnings.after_last_query(hit_lists.len(), &mut *writer)?;
    }
    // A search that stops at a query batch (`Empty CBlastQueryVector` with `-query_loc`)
    // writes no epilog (blastp_app.cpp:294-295, `PrintEpilog`). The count is every query
    // formatted (NCBI's `m_QueriesFormatted`): EXPERIMENT (LOSAT_X_BPQBLOCK) the last block of
    // the block search adds the queries of the blocks before it (`queries_before`).
    if outfmt == OutputFormat::TabularWithComments && epilog {
        writeln!(
            writer,
            "# BLAST processed {} queries",
            queries_before + query_titles.len()
        )?;
        // The epilog's `CBlastTabularInfo` flushes the stream in its destructor.
        writer.ncbi_flush()?;
    }
    Ok(())
}

fn decode_alignment(seq: &[u8], start: usize, end: usize) -> Option<String> {
    if start > end || end > seq.len() {
        return None;
    }
    Some(
        seq[start..end]
            .iter()
            .map(|&aa| ncbistdaa_to_ascii(aa))
            .collect(),
    )
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_kappa.c:518-523
//
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_traceback.c:649-653
#[inline]
fn query_nomask_sequence(ctx: &QueryContext) -> &[u8] {
    let query_nomask_full = ctx.aa_seq_nomask.as_deref().unwrap_or(&ctx.aa_seq);
    &query_nomask_full[1..query_nomask_full.len() - 1]
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1554
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1547-1556
// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_aux.cpp:936-951
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:4305-4318
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:2518-2521
/// The outfmt 0 rows `hits` (the report's copies, or the library's: `report_write::RowMasks`)
/// with their masks in lower case (`HspMasks::lower_row`): a query row's SEG masks of
/// `query_masks` (`query_record_masks`), a subject row's runs of each list of `subject_masks`
/// (the record's lower-case runs with `-lcase_masking`, `x_soft_subject::x_subject_masks`; a
/// masked database search's masks, `db_mask_search::shown_db_subject_masks`), at the columns of
/// `x_FillLocList` (`query_anchored::fill_row_loc_list`: a mask position outside the aligned range
/// is the row's first or last residue; a mask that misses its own row goes through the other where
/// the pair's Seq-ids match, `pairs`), which `x_OutputSeq` puts in lower case when it writes the
/// row. The lists are not kept (`query_anchored::output_seq`): one `HspMasks` serves every row,
/// except under `-html`, where each HSP's go to `html_masks` in the order of `hits`
/// (`HspMasks::copy_rows`, `report::pairwise::HtmlRowMasks`: their spans). Once the caller of a
/// library call asked to stop, the rows left keep their letters and have no entry in `html_masks`:
/// a look (`utils::stop::check`) comes before the rows are used (`report_write::RowMasks::lower`).
pub(crate) fn set_row_masks(
    hits: &mut [PairwiseHit],
    query_masks: Option<&[Vec<(i32, i32)>]>,
    subject_masks: [&std::collections::HashMap<(u32, u32), Vec<(i32, i32)>>; 2],
    pairs: &crate::seqid::relation::RowPairs,
    mut html_masks: Option<&mut Vec<crate::report::query_anchored::HspMasks>>,
) {
    use crate::report::query_anchored::{shown_residue, LocRow};
    let signal = crate::utils::stop::current();
    let stop = crate::utils::stop::Stop::of(&signal);
    let mut masks = crate::report::query_anchored::HspMasks::default();
    for (row, hit) in hits.iter_mut().enumerate() {
        let look = row % crate::utils::stop::LOOK_ROWS == 0;
        if look && stop.asked() {
            return;
        }
        #[cfg(test)]
        if look {
            stop.note("masked rows");
        }
        if html_masks.is_some() {
            masks.clear();
        }
        let query = query_masks.map_or(&[][..], |masks| &masks[hit.hit.q_idx as usize][..]);
        let key = (hit.hit.q_idx, hit.hit.s_idx);
        let mut runs = subject_masks
            .iter()
            .filter_map(|masks| masks.get(&key))
            .flatten()
            .peekable();
        // A row without letters (`-ungapped`'s HSP of length 0, whose range ends before it
        // starts) has no mask.
        let query_row = hit.query_seq.as_deref().filter(|row| !row.is_empty());
        let subject_row = hit.subject_seq.as_deref().filter(|row| !row.is_empty());
        let (query_stored, subject_stored) = (&hit.query_stored_gaps, &hit.subject_stored_gaps);
        // Each row's range and strand are those of its ends (`LocRow::of_ends`): a minus-strand
        // row runs down from its high end (blast_formatter's subject row of a minus-strand BLASTN
        // HSP, whose query masks then reach it where the rows' Seq-ids match).
        let query_loc = query_row.map(|row| {
            LocRow::of_ends(
                row.as_bytes(),
                // A `-` is a residue at a column of `query_stored_gaps` (a PSSM query's gap
                // residue, or in blast_formatter a column that the Seq-align gives the row past
                // the end of the Bioseq read for it).
                shown_residue(row.as_bytes(), query_stored),
                (hit.hit.q_start, hit.hit.q_end),
                1,
            )
        });
        // TBLASTN's row in blast_formatter (a protein query, `query_frame` none, and a frame of the
        // subject): its nucleotides on the strand of its ends, three to a column, as the TBLASTN
        // search places them (`tblastn::stage_e_report`); `hsp_core` writes a minus frame's ends
        // down from the high end. A row that the archive gives no strand (frame 0, which NCBI's
        // programs do not write) is a plus-strand row, as NCBI's `IsPositiveStrand` reads it; it
        // was a minus-strand row (`frame > 0`) before line RG-KB item bf-minus-loc.
        // Only a row with letters has a range (a row the formatter could not convert has none).
        let subject_loc = subject_row.map(|row| {
            let width = match (hit.query_frame, hit.subject_frame) {
                (None, Some(_)) => 3,
                _ => 1,
            };
            LocRow::of_ends(
                row.as_bytes(),
                // A stored `-` is a residue of the subject (`PairwiseHit::subject_stored_gaps`).
                shown_residue(row.as_bytes(), subject_stored),
                (hit.hit.s_start, hit.hit.s_end),
                width,
            )
        });
        let pair = pairs.matches(key.0, key.1);
        let set_query = match query_loc {
            Some(own) if !query.is_empty() => {
                masks.set_row(
                    0,
                    0,
                    own,
                    subject_loc.filter(|_| pair),
                    query.iter().map(|&(from, to)| (from as u32, to as u32, 0)),
                );
                true
            }
            _ => false,
        };
        let set_subject = match subject_loc {
            Some(own) if runs.peek().is_some() => {
                masks.set_row(
                    1,
                    0,
                    own,
                    query_loc.filter(|_| pair),
                    runs.map(|&(from, to)| (from as u32, to as u32, 0)),
                );
                true
            }
            _ => false,
        };
        let rows = [
            (0, set_query, &mut hit.query_seq),
            (1, set_subject, &mut hit.subject_seq),
        ];
        for (row, set, shown) in rows {
            if let Some(shown) = shown.as_mut().filter(|_| set) {
                let mut letters = std::mem::take(shown).into_bytes();
                masks.lower_row(row, &mut letters);
                *shown = String::from_utf8(letters).expect("ASCII alignment row");
            }
        }
        if let Some(table) = html_masks.as_deref_mut() {
            table.push(masks.copy_rows());
        }
    }
}

/// The query masks of the search's results, which every report of the call reads (outfmt 0's
/// lower case, BLAST XML's masked letters, the archive's masks, outfmt 0's refusal of a query
/// that is also a subject): `query_record_masks`, or none for each query of a PSSM search
/// (`report::record::carries_query_masks` of `app`'s program type: psiblast in every round).
fn result_query_masks(
    app: crate::algorithm::blastp::args::BlastpApp,
    query_frames: &[Vec<QueryFrame>],
    offsets: &seq_range::Placements,
) -> Vec<Vec<(i32, i32)>> {
    if !crate::report::record::carries_query_masks(app.program_type()) {
        return vec![Vec::new(); query_frames.len()];
    }
    query_record_masks(query_frames, offsets)
}

/// The masked regions of each query as NCBI's `TMaskedQueryRegions` holds them (`Map`,
/// api/blast_aux.cpp:825-842): the SEG masks merged, a mask that covers the whole query
/// dropped, and the rest moved into the query's record by the start of its interval
/// (`offsets`, with `-query_loc`, as the hits' coordinates); inclusive 0-based positions.
fn query_record_masks(
    query_frames: &[Vec<QueryFrame>],
    offsets: &seq_range::Placements,
) -> Vec<Vec<(i32, i32)>> {
    query_frames
        .iter()
        .map(|frames| {
            let Some(frame) = frames.first() else {
                return Vec::new();
            };
            let ranges = frame
                .seg_masks
                .iter()
                .map(|&(start, end)| (start as i32, end as i32 - 1))
                .collect();
            crate::algorithm::common::masks::combine_masks(ranges)
                .into_iter()
                .filter(|&(from, to)| from <= to && !(from == 0 && to == frame.aa_len as i32 - 1))
                .collect()
        })
        .enumerate()
        .map(|(q_idx, masks): (usize, Vec<(i32, i32)>)| {
            let offset = offsets.offset(q_idx) as i32;
            masks
                .into_iter()
                .map(|(from, to)| (from + offset, to + offset))
                .collect()
        })
        .collect()
}

/// Moves a row's reported coordinates from the letters that it read to the records, by the
/// start of the query's interval and `s_shift` (the shift that `shift_hsp_to_records` gave the
/// subject, 0 where the row read a found query's or a holder's Bioseq:
/// `RowBuildInputs::subject_shift`), and sets
/// its query length to the `-query_loc` range as given (the tabular `qlen`). Without ranges
/// nothing changes.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_seqalign.cpp:1630-1637
/// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:884-885
fn shift_to_records(hit: &mut Hit, ranges: &BlastpRanges<'_>, s_shift: usize) {
    let q_shift = ranges.query_input.placements.offset(hit.q_idx as usize);
    hit.q_start += q_shift;
    hit.q_end += q_shift;
    hit.s_start += s_shift;
    hit.s_end += s_shift;
    if let Some(length) = ranges.query_input.range_length {
        hit.query_length = length;
    }
}

/// `shift_to_records` for an HSP of the hit lists (the tabular rows that are written
/// without the alignment).
fn shift_hsp_to_records(hsp: &mut BlastpHsp, ranges: &BlastpRanges<'_>) {
    let q_shift = ranges.query_input.placements.offset(hsp.q_idx as usize);
    let s_shift = ranges.subject_placements.remap_offset(
        ranges.subject_kept,
        hsp.q_idx as usize,
        hsp.s_idx as usize,
    );
    hsp.q_start += q_shift;
    hsp.q_end += q_shift;
    hsp.s_start += s_shift;
    hsp.s_end += s_shift;
    if let Some(length) = ranges.query_input.range_length {
        hsp.query_length = length;
    }
}

/// The Seq-aligns of psiblast's PSSMs after its round (`-save_pssm_after_last_round` with
/// `-out_pssm` and/or `-out_ascii_pssm`, `psiblast_pssms`), by query, from the hit lists before
/// the formatter's cut (`None` for a query without results), kept for the PSSMs that the call
/// makes after its reports (`psi_round::PssmMaking`). The rows of each query's PSSM are the
/// handles of the Seq-align ids that it takes (`SubjectKeys`): an id that NCBI's handles never take
/// for one with an equal id is refused here, before any PSSM is made (`SetKey::check_handles`).
fn psiblast_pssm_aligns(
    args: &ResolvedBlastpArgs,
    hit_lists: &[Option<BlastpHitList>],
    ranges: &BlastpRanges<'_>,
    keys: psi_round::SubjectKeys<'_>,
) -> Result<Vec<Option<crate::algorithm::psiblast::pssm::PssmSeqAligns>>> {
    use crate::algorithm::psiblast::pssm::{PssmAlignment, PssmSeqAligns};
    for hit_list in hit_lists.iter().flatten() {
        let count = hit_list.hsplist_count.min(hit_list.hsplist_array.len());
        let rows: std::collections::BTreeSet<crate::algorithm::psiblast::rounds::SetKey> = hit_list
            .hsplist_array[..count]
            .iter()
            .filter_map(|hsp_list| {
                (hsp_list.hsps.iter())
                    .find(|hsp| psi_round::included(hsp.e_value, args.inclusion_ethresh))
            })
            .map(|hsp| keys.key(hsp.s_idx))
            .collect();
        crate::algorithm::psiblast::rounds::SetKey::check_handles(&rows, args.app)?;
    }
    Ok(hit_lists
        .iter()
        .enumerate()
        .map(|(query, hit_list)| {
            let hit_list = hit_list.as_ref()?;
            let count = hit_list.hsplist_count.min(hit_list.hsplist_array.len());
            let q_shift = ranges.query_input.placements.offset(query);
            Some(PssmSeqAligns::of(
                hit_list.hsplist_array[..count]
                    .iter()
                    .flat_map(|hsp_list| &hsp_list.hsps)
                    .map(|hsp| PssmAlignment::of_hsp(hsp, q_shift)),
                args.inclusion_ethresh,
            ))
        })
        .collect())
}

/// psiblast's PSSMs after its round (`-save_pssm_after_last_round` with `-out_pssm` and/or
/// `-out_ascii_pssm`): one for each query whose results have alignments, in the order of the
/// queries, from the query's whole record and its Seq-aligns before the formatter's cut
/// (`aligns`, `psiblast_pssm_aligns`; `algorithm::psiblast::pssm`). They are made after the
/// round's reports, with the letters that NCBI's reads by the Seq-align ids give there
/// (`SubjectKeys::letters`), and each is saved after its query's report (`PssmFiles`: a save among
/// the posts that follow the report), where an ASN.1 file that cannot be written ends the run as
/// NCBI's. A query whose PSSM fails stops the run after its report (`PssmStop`, handled by
/// `search_after_formatter`), with the PSSMs of the queries before it. A read that NCBI's scope
/// answers with a found query's Bioseq takes that query's letters (`SubjectKeys::letters`, line
/// RG-XT item X7-2d). Only the queries whose reports
/// NCBI's run passes (`passes`, `HitLoads::passes`) have PSSMs: where a load ends the run, their
/// files are written before its error (`run_call`).
// NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:147-162
// The query is its record's Bioseq, whole also with `-query_loc`; its Seq-align id is
// `Query_<n>` (`n` its position in the input, as the reports name it); the ancillary data are
// the query's (`CBlastAncillaryData`, blast_results.cpp:71-114: the ungapped block of its
// context and the gapped one, and in the first round the PSI blocks are copies of them).
#[cold]
#[inline(never)]
#[allow(clippy::too_many_arguments)]
fn psiblast_pssms(
    args: &ResolvedBlastpArgs,
    request: &crate::algorithm::psiblast::pssm::PssmRequest,
    aligns: &[Option<crate::algorithm::psiblast::pssm::PssmSeqAligns>],
    ranges: &BlastpRanges<'_>,
    shown_subjects: ShownSubjects<'_>,
    contexts: &[QueryContext],
    gapped: &KarlinParams,
    (keys, passes): (psi_round::SubjectKeys<'_>, &dyn Fn(usize) -> bool),
) -> Result<crate::algorithm::psiblast::pssm::PssmFiles> {
    use crate::algorithm::psiblast::pssm::{
        query_pssm, PssmAncillary, PssmFiles, PssmQueryRecord, PssmScoring, PssmStop,
    };
    use crate::core::psi::KarlinBlk;
    let scoring = PssmScoring {
        matrix: args.scoring.matrix,
        matrix_name: &args.matrix_name,
        gap_open: args.scoring.gap_open,
        gap_extend: args.scoring.gap_extend,
    };
    let gapped = KarlinBlk {
        lambda: gapped.lambda,
        k: gapped.k,
        h: gapped.h,
    };
    let mut files = PssmFiles::new(request, args.app.ncbi_name());
    // The search's pool ended with it; this thread runs the call.
    let signal = crate::utils::stop::current();
    let stop = crate::utils::stop::Stop::of(&signal);
    #[cfg(test)]
    stop.note("PSSM after the last round");
    // The queries whose reports NCBI's run passes: a load that ends the run (at a query's report,
    // its PSSM's reads, or the next arrival, where a held report throws) leaves the files of the
    // queries before it (`HitLoads::passes`).
    let passed = (0..aligns.len()).take_while(|&query| passes(query)).count();
    for (query, aligns) in aligns[..passed].iter().enumerate() {
        let Some(aligns) = aligns.as_ref().filter(|aligns| !aligns.is_empty()) else {
            continue;
        };
        // Not a `PssmStop`: no file of this call is written.
        stop.check()?;
        let alignments = aligns.alignments();
        let subject = |s_idx: u32| keys.letters(shown_subjects, query, s_idx);
        let ordinal = ranges.query_input.ordinal(query);
        let record = &ranges.input_records[ordinal];
        let id = crate::algorithm::psiblast::pssm::fasta_query_id(
            record,
            args.first_query_ordinal + ranges.x_ordinal_base + ordinal + 1,
        );
        let ungapped = &contexts[query].karlin_params;
        let ungapped = KarlinBlk {
            lambda: ungapped.lambda,
            k: ungapped.k,
            h: ungapped.h,
        };
        let ancillary = PssmAncillary {
            ungapped,
            gapped,
            psi_ungapped: Some(ungapped),
            psi_gapped: Some(gapped),
        };
        let mut unread = Vec::new();
        let query_letters = [
            record.seq(),
            args.psi_search
                .as_deref()
                .map_or(&[][..], |psi| psi.query_tail.as_slice()),
        ]
        .concat();
        let made = query_pssm(
            request,
            scoring,
            gapped,
            args.inclusion_ethresh,
            PssmQueryRecord {
                letters: &query_letters,
                id: &id,
                title: record.title(),
            },
            &alignments,
            &subject,
            &|s_idx| keys.key(s_idx),
            ancillary,
            &mut unread,
            // The PSSM after the last round, which no archive holds.
            false,
            args.app,
        );
        let mut warnings = crate::algorithm::psiblast::pssm::PssmReadMessages::default();
        keys.unread_warnings(args.app.ncbi_name(), &unread, shown_subjects, &mut warnings);
        files.add_read_warnings(query, warnings);
        // NCBI's posts of the bytes replaced in the file come as it is written, after the
        // PSSM's read messages (`PssmFiles::take_read_warnings`), and before a write fault of the
        // file, which NCBI meets at the first flush of its 4 KiB buffer
        // (`report::ostream::write_object_file`), as the rounds write them
        // (`psi_round::write_round_pssm`).
        let made = made.map(|pssm| {
            files.add_file_posts(
                query,
                crate::algorithm::psiblast::pssm::file_posts(args.app.ncbi_name(), &pssm.asn_posts),
            );
            files.add(query, pssm.asn, pssm.object, pssm.ascii);
        });
        if let Err(error) = made {
            return Err(PssmStop {
                query,
                error,
                files: files.stopped(),
            }
            .into());
        }
    }
    Ok(files)
}

/// The stored residue of pyrrolysine (O): the only code that `ncbistdaa_to_ascii` shows as O
/// (`NCBISTDAA_TO_AMINOACID`, blast_encoding.c:115-121, cited above it).
const STORED_O: u8 = 26;

/// The stored gap character (`-`): the code that `ncbistdaa_to_ascii` shows as `-`, the letter
/// of a gap in the rows of an alignment.
const STORED_GAP: u8 = 0;

// No NCBI counterpart: how LOSAT's reports reach the letters they read; NCBI reads each
// sequence from its Bioseq (alnvec.cpp:116-121, cited above `restore_displayed_o`).
/// The letters of one sequence as the reports read them (ASCII, as read).
#[derive(Clone, Copy)]
enum ShownLetters<'a> {
    /// A record's letters.
    Ascii(&'a [u8]),
    /// EXPERIMENT (LOSAT_X_BPLISTEDLEAN): a database subject's stored residues (without the
    /// sentinels), each read as `ncbistdaa_to_ascii` gives it, as
    /// `database::ListedSubjects::read_titles` writes the letters of its records.
    Stored(&'a [u8]),
    /// The letters of a PSSM query's Bioseq where they are not its record's
    /// (`PsiSearch::bioseq_letters`: iupacaa letters with one in lower case, or deltablast's
    /// `-query_loc` record), which the reports show and compare as they are
    /// (`report::row_letters::QueryCase::Bioseq`).
    Bioseq(&'a [u8]),
    /// A `-subject` record's letters, as the set holds them.
    Coded(CodedLetters<'a>),
}

impl<'a> ShownLetters<'a> {
    /// A query's letters: those of its Bioseq where they are not its record's (`bioseq`,
    /// `PsiSearch::bioseq_letters`), its record's (`record`) otherwise.
    fn query(record: &'a [u8], bioseq: Option<&'a [u8]>) -> Self {
        bioseq.map_or(Self::Ascii(record), Self::Bioseq)
    }

    /// The letters at the positions `start..end` (0-based), those of them that these letters hold
    /// (none past their end): the letters that a row reading those positions reads
    /// (`restore_displayed_o`). A Bioseq's stay a Bioseq's.
    fn within(self, start: usize, end: usize) -> Self {
        let range = |letters: &'a [u8]| {
            let end = end.min(letters.len());
            letters.get(start.min(end)..end).unwrap_or_default()
        };
        match self {
            Self::Ascii(letters) => Self::Ascii(range(letters)),
            Self::Stored(residues) => Self::Stored(range(residues)),
            Self::Bioseq(letters) => Self::Bioseq(range(letters)),
            Self::Coded(letters) => Self::Coded(letters.within(start, end)),
        }
    }

    /// Whether a letter is a pyrrolysine (O).
    fn has_o(self) -> bool {
        match self {
            // Two byte searches (memchr) instead of one case-folding loop: the same answer.
            Self::Ascii(letters) | Self::Bioseq(letters) => {
                letters.contains(&b'O') || letters.contains(&b'o')
            }
            Self::Stored(residues) => residues.contains(&STORED_O),
            Self::Coded(letters) => letters.has_o(),
        }
    }

    /// Whether the reports show a letter that the search did not read: an O, which it read as X
    /// (`displayed_letter`), or a Bioseq's letter (`Bioseq`).
    fn shows_other_letters(self) -> bool {
        matches!(self, Self::Bioseq(_)) || self.has_o()
    }

    /// Whether the recount (`recount_shown_identities`) counts the HSPs of these letters again:
    /// the reports show a letter that the search did not read (`shows_other_letters`), or a gap
    /// character, a residue that shows as the letter of a gap (`-`: makeblastdb stores it in a
    /// protein database, a PSSM query holds it as the gap residue; a `-` of a FASTA input is
    /// dropped as NCBI drops it). Each test is a byte search of the letters (`contains`).
    fn recounted(self) -> bool {
        match self {
            Self::Ascii(letters) => letters.contains(&b'-') || self.has_o(),
            Self::Stored(residues) => {
                residues.contains(&STORED_GAP) || residues.contains(&STORED_O)
            }
            Self::Bioseq(_) => true,
            Self::Coded(letters) => letters.has_o() || letters.has_gap(),
        }
    }

    /// The letter at `index` (0-based).
    fn get(self, index: usize) -> Option<u8> {
        match self {
            Self::Ascii(letters) | Self::Bioseq(letters) => letters.get(index).copied(),
            Self::Stored(residues) => residues
                .get(index)
                .map(|&residue| ncbistdaa_to_ascii(residue) as u8),
            Self::Coded(letters) => letters.get(index),
        }
    }

    /// The letter that the reports show at `index` (0-based) where the search read `letter`
    /// (`ncbistdaa_to_ascii`): a Bioseq's letter as it is, otherwise `displayed_letter`.
    fn shown(self, letter: char, index: usize) -> char {
        match self {
            Self::Bioseq(letters) => letters
                .get(index)
                .map_or(letter, |&shown| char::from(shown)),
            _ => displayed_letter(letter, self.get(index)),
        }
    }

    /// How the reports compare a row of these letters (a query's).
    fn case(self) -> crate::report::row_letters::QueryCase {
        match self {
            Self::Bioseq(_) => crate::report::row_letters::QueryCase::Bioseq,
            Self::Ascii(_) | Self::Stored(_) | Self::Coded(_) => {
                crate::report::row_letters::QueryCase::Masked
            }
        }
    }
}

/// The 0-based position of the first residue of `side` in the protein alignment `hit`.
fn row_start(hit: &Hit, side: RowSide) -> usize {
    match side {
        RowSide::Query => hit.q_start.saturating_sub(1),
        RowSide::Subject => hit.s_start.min(hit.s_end).saturating_sub(1),
    }
}

// No NCBI counterpart: how LOSAT's reports reach the queries' letters.
/// The queries whose letters the reports read, by query index: their records, the letters of a
/// PSSM query's Bioseq where they are not its record's (`bioseq`, `PsiSearch::bioseq_letters`; a
/// run of such a query has no other query), and PHI-BLAST's letters of a query whose results NCBI
/// shows with the Bioseq of its batch's first query, which has none (`phi_shown`,
/// `phi_hooks::PhiCall::shown_gaps`; empty without a pattern).
#[derive(Clone, Copy)]
struct ShownQueries<'a> {
    records: &'a [FastaRecord],
    bioseq: Option<&'a [u8]>,
    phi_shown: &'a [Option<Box<[u8]>>],
}

impl<'a> ShownQueries<'a> {
    /// The queries `records` of the run `args` and of its PHI-BLAST call `phi`.
    fn of(
        records: &'a [FastaRecord],
        args: &'a ResolvedBlastpArgs,
        phi: Option<&'a phi_hooks::PhiCall>,
    ) -> Self {
        Self::of_shown(
            records,
            args,
            phi.map_or(&[][..], |phi| &phi.shown_gaps[..]),
        )
    }

    /// The queries `records` of the run `args` whose PHI-BLAST call shows the letters `phi_shown`
    /// (`phi_hooks::PhiCall::shown_gaps`; empty without a pattern).
    fn of_shown(
        records: &'a [FastaRecord],
        args: &'a ResolvedBlastpArgs,
        phi_shown: &'a [Option<Box<[u8]>>],
    ) -> Self {
        let bioseq = args
            .psi_search
            .as_deref()
            .and_then(|psi| psi.bioseq_letters.as_deref());
        Self {
            records,
            bioseq,
            phi_shown,
        }
    }

    /// PHI-BLAST's letters of the query `q_idx` (`phi_shown`).
    fn phi_letters(self, q_idx: usize) -> Option<&'a [u8]> {
        self.phi_shown.get(q_idx)?.as_deref()
    }

    /// The record letters of the query `q_idx` (none past the queries), PHI-BLAST's where it has
    /// them (`phi_letters`).
    fn record(self, q_idx: usize) -> &'a [u8] {
        if let Some(letters) = self.phi_letters(q_idx) {
            return letters;
        }
        self.records
            .get(q_idx)
            .map_or(&[][..], |record| record.seq())
    }

    /// The letters of the query `q_idx` as the reports read them (`ShownLetters::query`), shown as
    /// a Bioseq's where PHI-BLAST has them (`phi_letters`).
    fn letters(self, q_idx: usize) -> Option<ShownLetters<'a>> {
        if let Some(letters) = self.phi_letters(q_idx) {
            return Some(ShownLetters::Bioseq(letters));
        }
        self.records
            .get(q_idx)
            .map(|record| ShownLetters::query(record.seq(), self.bioseq))
    }

    /// `letters`, past the queries `ShownLetters::query` of no letters.
    fn shown(self, q_idx: usize) -> ShownLetters<'a> {
        self.letters(q_idx)
            .unwrap_or(ShownLetters::query(&[], self.bioseq))
    }
}

// No NCBI counterpart: how LOSAT's reports reach the subjects' letters and titles.
/// The subjects whose letters and titles the reports read, by subject index.
#[derive(Clone, Copy)]
enum ShownSubjects<'a> {
    /// The subjects of a subject set.
    Set(FastaSubjects<'a>),
    /// The records of a database's listed subjects (`database::ListedTitles::records`).
    Records(&'a [FastaRecord]),
    /// EXPERIMENT (LOSAT_X_BPLISTEDLEAN): a database's listed subjects, by rank: their stored
    /// residues (`database::ListedSubjects::encoded`) and the titles of the reported ones
    /// (`database::ListedTitles::titles`).
    Listed {
        subjects: &'a [EncodedProtein],
        titles: &'a [Arc<[u8]>],
    },
}

impl<'a> ShownSubjects<'a> {
    /// The letters of the subject `s_idx`.
    fn letters(self, s_idx: usize) -> Option<ShownLetters<'a>> {
        match self {
            Self::Set(subjects) => subjects.letters(s_idx).map(ShownLetters::Coded),
            Self::Records(records) => records
                .get(s_idx)
                .map(|record| ShownLetters::Ascii(record.seq())),
            // A subject without residues has no O and no HSP with
            // a query that has one; no report reads its letters (`ListedSubjects::x_read_shown`).
            Self::Listed { subjects, .. } => subjects.get(s_idx).map(|subject| {
                ShownLetters::Stored(subject.aa_seq.get(1..=subject.aa_len).unwrap_or_default())
            }),
        }
    }

    /// The title of the subject `s_idx`.
    fn title(self, s_idx: usize) -> Option<&'a [u8]> {
        match self {
            Self::Set(subjects) => (subjects.records().get(s_idx)).map(|record| &record.title[..]),
            Self::Records(records) => records.get(s_idx).map(|record| &record.title[..]),
            Self::Listed { titles, .. } => titles.get(s_idx).map(|title| &title[..]),
        }
    }

    /// The records of the subjects; none for listed subjects without them.
    fn records(self) -> &'a [FastaRecord] {
        match self {
            Self::Set(subjects) => subjects.records(),
            Self::Records(records) => records,
            Self::Listed { .. } => &[],
        }
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnvec.cpp:116-121
/// The displayed row `row` of the `side` of the alignment `hit`, whose letters are `sequence`:
/// the reports read the input sequence, so a pyrrolysine (O) that the search read as X is shown
/// as O, and a PSSM query's Bioseq letters as they are (`ShownLetters::shown`). The columns of
/// the residues are those of the alignment's operations (`RowSide::reads`), not the row's
/// letters other than `-`: a gap character is a residue too (`recounted`).
///
/// A column changes only where the letter that the row reads at its position shows other than the
/// search's (`ShownLetters::shown`), and the row reads the positions of its residues alone
/// (`RowSide::residues` from `row_start`), so the test of those letters alone
/// (`ShownLetters::within`) shows every row as the test of the whole sequence did, and reads no
/// more letters than the row: a test of the whole sequence for each HSP read all of a long
/// subject's letters again for each of its HSPs.
fn restore_displayed_o(
    row: Option<String>,
    sequence: ShownLetters<'_>,
    hit: &Hit,
    side: RowSide,
) -> Option<String> {
    let row = row?;
    let implicit = [GapEditOp::Sub(hit.length as u32)];
    let ops = hit.gap_info.as_deref().unwrap_or(&implicit);
    let start = row_start(hit, side);
    let end = start.saturating_add(side.residues(ops));
    if !sequence.within(start, end).shows_other_letters() {
        return Some(row);
    }
    let mut position = start;
    let mut columns = row.chars();
    let mut shown = String::with_capacity(row.len());
    for op in ops {
        let reads = side.reads(op);
        for column in columns.by_ref().take(op.num() as usize) {
            if reads {
                shown.push(sequence.shown(column, position));
                position += 1;
            } else {
                shown.push(column);
            }
        }
    }
    shown.extend(columns);
    Some(shown)
}

/// The letter that the reports show for the searched letter `letter` (`ncbistdaa_to_ascii`) where
/// the input sequence holds `input` (`ShownLetters::get`): a pyrrolysine (O) that the search read
/// as X is shown as O (`restore_displayed_o`, the query-anchored sections' letters).
#[inline]
fn displayed_letter(letter: char, input: Option<u8>) -> char {
    match input {
        Some(residue) if residue.eq_ignore_ascii_case(&b'O') && letter == 'X' => 'O',
        _ => letter,
    }
}

// No NCBI counterpart: reads the LOSAT_X_BPRECOUNTO switch once; it does not change any value NCBI
// computes.
/// EXPERIMENT (LOSAT_X_BPRECOUNTO): strict set (on unless `0`). `recount_shown_identities` tests
/// each query's letters for an O, and each subject's for an O or a gap character, once per call, not
/// once per HSP: a sequence's test reads all its letters, and a query with many HSPs, or a subject
/// in many of them, was read again for each (line BPF s12: about 0.15 s of the human x yeast
/// `-task blastp-fast` search at 16 threads, on the search's thread between the blocks, while the
/// pool waited).
fn x_bprecounto() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| crate::utils::xswitch::on("LOSAT_X_BPRECOUNTO"))
}

// No NCBI counterpart: remembers a test's answer (LOSAT_X_BPRECOUNTO); it does not change any value
// NCBI computes.
/// EXPERIMENT (LOSAT_X_BPRECOUNTO): `test()` for the sequence `index`, run the first time that index
/// is asked and remembered in `memo` (0 = not tested, 1 = false, 2 = true). The tests read
/// sequences that do not change during the call, so each answer is the one a new test would give.
fn x_tested_once(memo: &mut Vec<u8>, index: usize, test: impl FnOnce() -> bool) -> bool {
    if memo.len() <= index {
        memo.resize(index + 1, 0);
    }
    if memo[index] == 0 {
        memo[index] = 1 + u8::from(test());
    }
    memo[index] == 2
}

/// Recounts the identities, mismatches and positives of the HSPs whose query or subject has
/// pyrrolysine (O) or a gap character (`-`, stored in a protein database or a PSSM query's gap
/// residue), or whose query shows its Bioseq's letters (`ShownQueries::bioseq`, the letters of a
/// PSSM query's Bioseq where they are not its record's: `PsiSearch::bioseq_letters`), and of every
/// HSP of a search that read other letters than the query
/// record's (`searched_other_letters`: psiblast's later rounds, whose engine counts on the letters
/// that the rounds before masked, `psi_round::RoundQuery`); `ShownLetters::recounted`.
/// The search reads O as X (`encode_protein_sequence`) and a lower-case letter of a PSSM query as
/// its capital, but NCBI's reports compare the letters of the alignment as read, where O is
/// identical only to O (and O and X are not identical), and a lower-case letter to no subject
/// letter (`report::row_letters::QueryCase::Bioseq`).
/// A gap character shows as the letter of a gap, so a column of a gap in one sequence and that
/// residue in the other is an identity (and a gap), and the mismatches (the columns less the
/// identities and the gaps) can be fewer than none.
///
/// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:1006-1020
///
/// The Seq-aligns (outfmt 8, 12) show the engine's counts, NCBI's `num_ident` and
/// `num_positives` of the search's letters (blast_seqalign.cpp:1199-1222), and the outfmt 0
/// report reads that `num_ident` back for `-sorthits` and `-sorthsps`
/// (`PairwiseHit::seqalign_num_ident`): the counts of each HSP that the recount changes are
/// kept in `engine_counts` first. An HSP that the engine handed back uncounted
/// (`BlastpHsp::engine_uncounted`: rpsblast's and rpstblastn's lists that their composition-based
/// redo hands back raw, `redo1::Kept::hand_back_counts`) is counted from its letters, its engine
/// counts 0 and 0.
///
/// With `held` (the letters of the holders whose records the reports write for subjects,
/// `report_prep::HeldLetters`), the HSPs of those subjects alone are counted again, on those
/// letters (line DBID hr-2: NCBI counts every program's identities but BLASTN's on the letters
/// of the Bioseq that the scope gives, tabular.cpp:1006-1020 cited above). Those HSPs are in
/// the records' coordinates (`shift_hsp_to_records`) and the held letters are whole, while the
/// queries' letters are the searched ones (a `-query_loc` interval): a query's letters are read
/// back by the start of its interval (the `Placements` given with `held`), as the rows read them
/// (`RowBuildInputs::rows`; line RG item X7-2b, row `db.x7.ps.qloc.i2.f6`). The held
/// letters of an HSP are those of the pair of its query (the call's, `BlastpHsp::q_idx`) and
/// subject, as the tables read them (`batch_holder_ids`): PHI-BLAST's occurrence lists of a query
/// are numbered by occurrence (line DBID hlb 2c, review rv2c S1). A pair whose identities this
/// recount changes shows a count that is not the hit's own (`EngineCounts::note_other`).
///
/// `PHI`: the call is PHI-BLAST's, whose rows past the end of a sequence's letters show the gap
/// character (`phi_gap_past_the_end`); an HSP that runs past them and is not recounted keeps its
/// final HSP's counts, which compare the rows the same way (`phi_hooks::padded_final_hsp`).
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_kappa.c:3687-3733
fn recount_shown_identities<const PHI: bool, const HAS_HELD: bool>(
    hit_lists: &mut [Option<BlastpHitList>],
    queries: ShownQueries<'_>,
    subjects: ShownSubjects<'_>,
    matrix: ScoringMatrix,
    (searched_other_letters, held): (
        bool,
        Option<(&report_prep::HeldLetters, &seq_range::Placements)>,
    ),
    engine_counts: &mut super::seqalign::EngineCounts,
) {
    // EXPERIMENT (LOSAT_X_BPRECOUNTO): the answers of the tests by query and by subject index
    // (`ShownLetters::recounted`, `x_tested_once`).
    let x_once = x_bprecounto();
    let mut x_query_o = Vec::new();
    let mut x_subject_o = Vec::new();
    for (q_idx, hit_list) in hit_lists.iter_mut().enumerate() {
        let Some(hit_list) = hit_list else {
            continue;
        };
        let count = hit_list.hsplist_count.min(hit_list.hsplist_array.len());
        for (list_index, hsp_index, hsp) in hit_list.hsplist_array[..count]
            .iter_mut()
            .enumerate()
            .flat_map(|(list_index, hsp_list)| {
                hsp_list
                    .hsps
                    .iter_mut()
                    .enumerate()
                    .map(move |(hsp_index, hsp)| (list_index, hsp_index, hsp))
            })
        {
            let subject = if HAS_HELD {
                match held {
                    Some((held, _)) => held.letters(hsp.q_idx as usize, hsp.s_idx as usize),
                    None => subjects.letters(hsp.s_idx as usize),
                }
            } else {
                subjects.letters(hsp.s_idx as usize)
            };
            let (Some(query), Some(subject)) = (queries.letters(hsp.q_idx as usize), subject)
            else {
                continue;
            };
            // LOSAT_X_BPRECOUNTO: each query's and each subject's letters read once per call.
            let recounted = searched_other_letters
                || HAS_HELD
                || if x_once {
                    x_tested_once(&mut x_query_o, hsp.q_idx as usize, || query.recounted())
                        || x_tested_once(&mut x_subject_o, hsp.s_idx as usize, || {
                            subject.recounted()
                        })
                } else {
                    query.recounted() || subject.recounted()
                };
            if !recounted && !hsp.engine_uncounted {
                continue;
            }
            // The HSPs of the holders' recount are in the records' coordinates (above).
            let q_offset = if HAS_HELD {
                held.map_or(0, |(_, offsets)| offsets.offset(hsp.q_idx as usize))
            } else {
                0
            };
            if let Some(before) = recount_hsp::<PHI>(hsp, (query, subject), matrix, q_offset) {
                if before != (hsp.num_ident, hsp.num_positives) {
                    engine_counts.keep((q_idx as u32, list_index as u32, hsp_index as u32), before);
                }
                // The count before is of the hit's own letters, but rpsblast's, which is the
                // masked query's (`RpsSearchRun::recount_identities`).
                if HAS_HELD && before.0 != hsp.num_ident {
                    engine_counts.note_other(hsp.q_idx, hsp.s_idx);
                }
            }
        }
    }
}

/// Counts the identities, mismatches and positives of `hsp` again on the letters that the reports
/// show for its query and subject (`query`, `subject`; the per-HSP body of
/// `recount_shown_identities`): the rows of the alignment as read (`PHI`: PHI-BLAST's, whose rows
/// past the end of a sequence's letters show the gap character), the query's read back by
/// `q_offset` (the start of its `-query_loc` interval, where the HSP is in the records'
/// coordinates). The engine's counts that it replaced (`num_ident`, `num_positives`), or `None`
/// where the rows do not read all its letters (the HSP is left as it is).
fn recount_hsp<const PHI: bool>(
    hsp: &mut crate::algorithm::blastp::hsp::BlastpHsp,
    (query, subject): (ShownLetters<'_>, ShownLetters<'_>),
    matrix: ScoringMatrix,
    q_offset: usize,
) -> Option<(usize, usize)> {
    let implicit = [GapEditOp::Sub(hsp.length as u32)];
    let ops = hsp.gap_info.as_deref().unwrap_or(&implicit);
    let mut query_row = String::new();
    let mut subject_row = String::new();
    let mut q_index = hsp.q_start.saturating_sub(q_offset).saturating_sub(1);
    let mut s_index = hsp.s_start.saturating_sub(1);
    let mut complete = true;
    let compared = query.case().compared_letters();
    for op in ops {
        // A deletion is a gap in the query, an insertion a gap in the subject.
        let (in_query, in_subject) = match *op {
            GapEditOp::Sub(_) => (true, true),
            GapEditOp::Del(_) => (false, true),
            GapEditOp::Ins(_) => (true, false),
        };
        for _ in 0..op.num() as usize {
            let q = if in_query {
                query.get(q_index).or_else(phi_gap_past_the_end::<PHI>)
            } else {
                Some(b'-')
            };
            let s = if in_subject {
                subject.get(s_index).or_else(phi_gap_past_the_end::<PHI>)
            } else {
                Some(b'-')
            };
            let (Some(q), Some(s)) = (q, s) else {
                complete = false;
                break;
            };
            query_row.push(compared[usize::from(q)] as char);
            subject_row.push(s.to_ascii_uppercase() as char);
            q_index += usize::from(in_query);
            s_index += usize::from(in_subject);
        }
    }
    if !complete || query_row.len() != hsp.length {
        return None;
    }
    // NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnvec.cpp:361-373
    // End gaps of a PHI-BLAST alignment compare as spaces, not `-`.
    if PHI && crate::report::serial::seqalign::has_any_end_gaps(ops) {
        use crate::report::serial::seqalign::{ops_span_len, row_end_gaps, AlignRow};
        let q_span = row_end_gaps(ops, AlignRow::Query).span(ops_span_len(ops, query_row.len()));
        let s_span =
            row_end_gaps(ops, AlignRow::Subject).span(ops_span_len(ops, subject_row.len()));
        let mask_end_gaps = |row: &mut String, span: (usize, usize)| {
            // SAFETY: `query_row` and `subject_row` contain only ASCII characters.
            let bytes = unsafe { row.as_bytes_mut() };
            bytes[..span.0].fill(b' ');
            bytes[span.1..].fill(b' ');
        };
        mask_end_gaps(&mut query_row, q_span);
        mask_end_gaps(&mut subject_row, s_span);
    }
    let num_ident = query_row
        .bytes()
        .zip(subject_row.bytes())
        .filter(|&(q, s)| q == s)
        .count();
    // The gaps of the Dense-seg (`GetAlignLengths`), not the `-` letters of the rows.
    let gap_letters: usize = ops
        .iter()
        .filter(|op| !op.is_sub())
        .map(|op| op.num() as usize)
        .sum();
    let num_positives = crate::report::row_letters::display_positives(
        query_row.as_bytes(),
        subject_row.as_bytes(),
        matrix,
        query.case(),
    );
    let before = (hsp.num_ident, hsp.num_positives);
    hsp.num_ident = num_ident;
    hsp.num_positives = num_positives;
    hsp.mismatch = hsp.length as i64 - (num_ident + gap_letters) as i64;
    hsp.identity = if hsp.length > 0 {
        (num_ident as f64 * 100.0) / hsp.length as f64
    } else {
        0.0
    };
    Some(before)
}

// NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnvec.cpp:282-300
/// The letter that the recount of a PHI-BLAST call (`PHI`) reads past the end of a sequence's
/// letters: the row's gap character, which NCBI's alignment vector fills in where the Seq-align of
/// a long subject's merged HSP runs past the end of its query or subject
/// (`BlastpHsp::seqalign_ends`, `alignment::sequence_letter`). No other HSP runs past its letters,
/// so the recount of another call reads none (and leaves an HSP whose letters are not all there).
#[inline(always)]
fn phi_gap_past_the_end<const PHI: bool>() -> Option<u8> {
    PHI.then_some(b'-')
}

/// The columns (0-based) of the rows of `hit` whose letter on `side` is a gap character, a
/// residue `gap` of `sequence` (`row_letters::stored_gap_columns`): the subject's stored residues
/// and `STORED_GAP`, or the query record's letters and `-` (a PSSM query's gap residue).
fn stored_gap_columns(
    sequence: &[u8],
    gap: u8,
    hit: &Hit,
    side: RowSide,
) -> crate::report::row_letters::ColumnRuns {
    let implicit = [GapEditOp::Sub(hit.length as u32)];
    let ops = hit.gap_info.as_deref().unwrap_or(&implicit);
    crate::report::row_letters::stored_gap_columns(sequence, gap, row_start(hit, side), ops, side)
}

/// The rows of the final HSPs `hits`, which show the letters of the queries as `queries` reads them
/// (a PSSM query's Bioseq letters where they are not its record's: `ShownQueries::letters`), and
/// of a subject whose holder's record the reports write, the holder's letters and length (`held`,
/// line DBID hr-2).
#[allow(clippy::too_many_arguments)]
fn build_pairwise_hits(
    hits: Vec<(Hit, u8, usize, i32)>,
    query_contexts: &[QueryContext],
    (subjects, held): (&[EncodedProtein], &report_prep::HeldLetters),
    matrix: ScoringMatrix,
    render_alignment: bool,
    is_phi: bool,
    queries: ShownQueries<'_>,
    shown_subjects: ShownSubjects<'_>,
    x_pool: Option<&crate::utils::threading::SearchPool<'_>>,
) -> Result<Vec<PairwiseHit>> {
    let held = (!held.is_empty()).then_some(held);
    let row = |entry: (Hit, u8, usize, i32)| -> Result<PairwiseHit> {
        let q_idx = entry.0.q_idx as usize;
        let s_idx = entry.0.s_idx as usize;
        let held_subject = held.and_then(|held| held.subject(q_idx, s_idx));
        let letters = RowLetters {
            query: query_nomask_sequence(&query_contexts[q_idx]),
            query_record: queries.record(q_idx),
            query_letters: queries.shown(q_idx),
            subject: held_subject.unwrap_or(&subjects[s_idx]),
            subject_letters: held_subject
                .map(report_prep::HeldLetters::encoded_letters)
                .or_else(|| shown_subjects.letters(s_idx))
                .unwrap_or(ShownLetters::Ascii(&[])),
            subject_title: shown_subjects.title(s_idx),
        };
        pairwise_row(entry, letters, matrix, (render_alignment, is_phi))
    };
    // EXPERIMENT (LOSAT_X_PAIRWISEPAR): the rows of the final list as an indexed map on the
    // search's pool (`report::x_pairwise_par`), the first error in the list order; each row is
    // `row` of its hit, which reads nothing another hit writes.
    #[cfg(all(
        feature = "parallel",
        any(not(target_arch = "wasm32"), feature = "wasm-threads")
    ))]
    if let Some(pool) = x_pool {
        use rayon::prelude::*;
        let rows: Vec<Result<PairwiseHit>> =
            pool.install(|| hits.into_par_iter().map(&row).collect());
        let mut kept = Vec::with_capacity(rows.len());
        for row in rows {
            kept.push(row?);
        }
        return Ok(kept);
    }
    #[cfg(not(all(
        feature = "parallel",
        any(not(target_arch = "wasm32"), feature = "wasm-threads")
    )))]
    let _ = x_pool;
    // The rows in a vector of the hits' count (a `Result` collect grows its vector from empty,
    // copying the rows of every window at each growth), the first error in the list order.
    let mut rows = Vec::with_capacity(hits.len());
    for hit in hits {
        rows.push(row(hit)?);
    }
    Ok(rows)
}

/// The letters that the row of one HSP reads (`pairwise_row`): its query's searched letters
/// (`query`, `query_nomask_sequence`), the query's record and the letters that the reports show for
/// it (`ShownQueries::record`, `ShownQueries::shown`), the subject's residues and length as the row
/// reads them (`subject`: a holder's where the reports write its record, `HeldLetters::subject`)
/// and the letters shown for them (`subject_letters`), and the subject's title (`subject_title`,
/// `ShownSubjects::title`).
#[derive(Clone, Copy)]
struct RowLetters<'a> {
    query: &'a [u8],
    query_record: &'a [u8],
    query_letters: ShownLetters<'a>,
    subject: &'a EncodedProtein,
    subject_letters: ShownLetters<'a>,
    subject_title: Option<&'a [u8]>,
}

/// The row of one final HSP `hit` (with its composition adjustment, its Seq-align's `num_ident`
/// and its linked set's size, `collect_hits_and_methods_from_hit_lists`) on the letters `letters`,
/// with the rows' matrix `matrix`, rendered or not and PHI-BLAST's or not (`render`): the per-HSP
/// body of `build_pairwise_hits`.
fn pairwise_row(
    (mut hit, comp_adjustment_method, seqalign_num_ident, num): (Hit, u8, usize, i32),
    letters: RowLetters<'_>,
    matrix: ScoringMatrix,
    (render_alignment, is_phi): (bool, bool),
) -> Result<PairwiseHit> {
    let RowLetters {
        query,
        query_record,
        query_letters,
        subject: encoded,
        subject_letters,
        subject_title,
    } = letters;
    let subject = &encoded.aa_seq[1..encoded.aa_seq.len() - 1];

    let (query_seq, subject_seq) = if render_alignment {
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:746-824
        let rendered = if is_phi {
            build_phi_alignment_view_with_matrix(query, subject, &hit, matrix)
        } else {
            build_alignment_view_with_matrix(query, subject, &hit, matrix)
        };
        if let Some(view) = rendered {
            (Some(view.query_aln), Some(view.subject_aln))
        } else {
            let q_start = hit.q_start.saturating_sub(1);
            let q_end = hit.q_end.min(query.len());
            let s_start = hit.s_start.saturating_sub(1);
            let s_end = hit.s_end.min(subject.len());
            let ungapped_span = q_end
                .saturating_sub(q_start)
                .min(s_end.saturating_sub(s_start));
            if ungapped_span == hit.length {
                (
                    decode_alignment(query, q_start, q_start + ungapped_span),
                    decode_alignment(subject, s_start, s_start + ungapped_span),
                )
            } else {
                (None, None)
            }
        }
    } else {
        (None, None)
    };
    let query_seq = restore_displayed_o(query_seq, query_letters, &hit, RowSide::Query);
    let subject_seq = restore_displayed_o(subject_seq, subject_letters, &hit, RowSide::Subject);
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:996-1028
    let positives = if render_alignment {
        let (Some(query), Some(subject)) = (&query_seq, &subject_seq) else {
            anyhow::bail!("unimplemented BLASTP report alignment for final HSP");
        };
        crate::report::row_letters::display_positives_with_ops(
            query.as_bytes(),
            subject.as_bytes(),
            hit.gap_info.as_deref().unwrap_or_default(),
            matrix,
            query_letters.case(),
        )
    } else {
        hit.num_positives
    };
    hit.num_positives = positives;
    let gaps = hit.gap_letters();
    let [query_stored_gaps, subject_stored_gaps] = if subject_seq.is_some() {
        [
            stored_gap_columns(query_record, b'-', &hit, RowSide::Query),
            stored_gap_columns(subject, STORED_GAP, &hit, RowSide::Subject),
        ]
    } else {
        [
            crate::report::row_letters::ColumnRuns::new(),
            crate::report::row_letters::ColumnRuns::new(),
        ]
    };

    Ok(PairwiseHit {
        hit,
        query_seq,
        subject_seq,
        // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:1049-1093
        query_frame: Some(1),
        subject_frame: Some(1),
        positives: Some(positives),
        gaps: Some(gaps),
        subject_length: Some(encoded.aa_len),
        subject_title: subject_title.and_then(crate::blastinput::fasta_reader::hit_subject_title),
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_kappa.c:332-342: the HSP's composition adjustment.
        comp_adjust_method: Some(comp_adjustment_method),
        // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_seqalign.cpp:1180-1182
        // The linked set's size with psiblast's `-sum_stats true` (the number in parentheses
        // after the alignment's `Expect`, showalign.cpp:3595-3598); an HSP outside a set has
        // no "sum_n" score.
        sum_n: (num > 1).then_some(crate::report::pairwise::SumN::Linked(num)),
        subject_stored_gaps,
        query_stored_gaps,
        query_case: query_letters.case(),
        // The Seq-align's `num_ident` (`collect_hits_and_methods_from_hit_lists`): the
        // engine's, which `hit.num_ident` holds unless the display recount replaced it
        // (`recount_shown_identities`).
        seqalign_num_ident: seqalign_num_ident as i64,
        edge: crate::report::pairwise::PairwiseEdge::Normal,
    })
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_extend.c:52-61
fn compute_diag_table_shape(query_length: i32, window: i32) -> (i32, i32) {
    let mut diag_array_size = 1i32;
    while diag_array_size < query_length + window {
        diag_array_size <<= 1;
    }

    (diag_array_size, diag_array_size - 1)
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:3746-3786
//
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:3752-3786
#[cfg(test)]
fn build_restricted_align_array(
    init_hsps: &[InitHSP],
    contexts: &[QueryContext],
    hit_cutoff_scores: &[i32],
    num_queries: usize,
) -> Vec<bool> {
    let mut found = Vec::new();
    let mut restricted = Vec::new();
    build_restricted_align_array_into(
        init_hsps,
        contexts,
        blastp_context_lookup_bounds(contexts),
        hit_cutoff_scores,
        num_queries,
        &mut found,
        &mut restricted,
    );
    restricted
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:3748-3786
fn build_restricted_align_array_into(
    init_hsps: &[InitHSP],
    contexts: &[QueryContext],
    context_lookup_bounds: BlastpContextLookupBounds,
    hit_cutoff_scores: &[i32],
    num_queries: usize,
    found: &mut Vec<bool>,
    restricted: &mut Vec<bool>,
) {
    found.clear();
    found.resize(num_queries, false);
    restricted.clear();
    restricted.resize(num_queries, false);
    for init_hsp in init_hsps {
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:3753-3765
        let context_idx =
            blastp_get_ungapped_hsp_context_with_bounds(contexts, context_lookup_bounds, init_hsp);
        let query_index = usize::try_from(contexts[context_idx].q_idx)
            .expect("NCBI BLAST requires blastp context query indices to fit in usize");
        if query_index >= num_queries || found[query_index] {
            continue;
        }
        found[query_index] = true;
        restricted[query_index] = init_hsp.ungapped_data.score
            < (BLASTP_RESTRICTED_MULT * hit_cutoff_scores[context_idx] as f64) as i32;
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:3468-3499
fn compare_init_hsps_by_query_offset_score(a: &InitHSP, b: &InitHSP) -> std::cmp::Ordering {
    a.ungapped_data
        .q_start
        .cmp(&b.ungapped_data.q_start)
        .then_with(|| b.ungapped_data.score.cmp(&a.ungapped_data.score))
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_extend.c:274-300
fn compare_init_hsps_by_score_ncbi(a: &InitHSP, b: &InitHSP) -> std::cmp::Ordering {
    b.ungapped_data
        .score
        .cmp(&a.ungapped_data.score)
        .then_with(|| a.ungapped_data.s_start.cmp(&b.ungapped_data.s_start))
        .then_with(|| b.ungapped_data.length.cmp(&a.ungapped_data.length))
        .then_with(|| a.ungapped_data.q_start.cmp(&b.ungapped_data.q_start))
        .then_with(|| b.ungapped_data.length.cmp(&a.ungapped_data.length))
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:3532-3533
fn ncbi_qsort_init_hsps_by_query_offset_score(init_hsps: &mut [InitHSP]) {
    if init_hsps.len() <= 1 {
        return;
    }
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:3584-3613
    // Stable, as glibc's qsort under the pinned NCBI BLAST+: ungapped alignments
    // with the same query start and score tie, and their order decides which one
    // the chaining links to the other.
    init_hsps.sort_by(compare_init_hsps_by_query_offset_score);
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_extend.c:306-309
fn ncbi_qsort_init_hsps_by_score(init_hsps: &mut [InitHSP]) {
    if init_hsps.len() <= 1 {
        return;
    }
    // Stable, as glibc's qsort under the pinned NCBI BLAST+: score_compare_match
    // ties ungapped alignments of the same segment from other seeds.
    init_hsps.sort_by(compare_init_hsps_by_score_ncbi);
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:3639-3657
fn compact_chained_init_hsps_ncbi(init_hsps: &mut Vec<InitHSP>, keep: &mut Vec<bool>) {
    while init_hsps
        .last()
        .is_some_and(|_| !keep[keep.len().saturating_sub(1)])
    {
        init_hsps.pop();
        keep.pop();
    }

    if init_hsps.len() <= 1 {
        return;
    }

    let mut index = 0usize;
    while index + 1 < init_hsps.len() {
        if keep[index] {
            index += 1;
            continue;
        }

        let end = init_hsps.len() - 1;
        debug_assert!(end > index);
        init_hsps[index] = init_hsps[end];
        keep[index] = keep[end];
        init_hsps.pop();
        keep.pop();

        while init_hsps.len() > index + 1 && init_hsps.last().is_some_and(|_| !keep[keep.len() - 1])
        {
            init_hsps.pop();
            keep.pop();
        }
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:3502-3658
fn chain_blastp_init_hsps(
    mut init_hsps: Vec<InitHSP>,
    contexts: &[QueryContext],
    word_cutoff_scores: &[i32],
    hit_cutoff_scores: &[i32],
    gap_open: i32,
    gap_extend: i32,
    keep: &mut Vec<bool>,
    chain_scores: &mut chain_scores::ChainScores,
) -> Vec<InitHSP> {
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:3707-3708
    // A list of one ungapped alignment is chained too: its node keeps its own score
    // and the drop test below can remove it.
    if init_hsps.is_empty() {
        return init_hsps;
    }

    let gap_score = gap_open + gap_extend;
    ncbi_qsort_init_hsps_by_query_offset_score(&mut init_hsps);

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:3524-3527
    keep.clear();
    keep.resize(init_hsps.len(), true);
    let mut i = 0usize;
    let mut context_idx = 0usize;
    while i < init_hsps.len() {
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:3536-3558
        while context_idx < contexts.len()
            && init_hsps[i].q_seed_absolute
                > contexts[context_idx].frame_base + contexts[context_idx].aa_len as i32
        {
            context_idx += 1;
        }
        assert!(
            context_idx < contexts.len(),
            "NCBI BLAST chaining requires InitHSP q_off to resolve to a query context"
        );
        let context_end = contexts[context_idx].frame_base + contexts[context_idx].aa_len as i32;
        let start = i;
        while i < init_hsps.len() && init_hsps[i].q_seed_absolute < context_end {
            i += 1;
        }
        let end = i;

        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:3551-3636
        let word_cutoff = word_cutoff_scores[context_idx];
        let best_scores = chain_scores.best_scores(&init_hsps[start..end], word_cutoff, gap_open);
        for (kept, &best_score) in keep[start..end].iter_mut().zip(best_scores) {
            *kept = best_score - gap_score + word_cutoff > hit_cutoff_scores[context_idx];
        }
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:3658
    compact_chained_init_hsps_ncbi(&mut init_hsps, keep);
    ncbi_qsort_init_hsps_by_score(&mut init_hsps);
    init_hsps
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:3949-4010
fn should_retry_exact_preliminary_gapped_alignment(
    restricted_alignment: bool,
    raw_score: i32,
    cutoff: i32,
    restricted_cutoff: i32,
) -> bool {
    restricted_alignment && raw_score < cutoff && raw_score >= restricted_cutoff
}

fn preliminary_tree_hsp(
    preliminary_hsp: &BlastpPreliminaryHsp,
    query_context_offset: i32,
) -> TreeHsp {
    TreeHsp {
        query_offset: preliminary_hsp.query_start,
        query_end: preliminary_hsp.query_end,
        subject_offset: preliminary_hsp.subject_start,
        subject_end: preliminary_hsp.subject_end,
        score: preliminary_hsp.raw_score,
        query_context_offset,
        subject_frame_sign: preliminary_hsp.subject_frame.signum(),
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:3900-3919
#[inline]
fn blastp_trace_init_hsp_overlaps_target(target: BlastpTraceHspTarget, init_hsp: &InitHSP) -> bool {
    let q_start = match usize::try_from(init_hsp.ungapped_data.q_start + 1) {
        Ok(value) => value,
        Err(_) => return false,
    };
    let q_end = match usize::try_from(init_hsp.query_end_absolute()) {
        Ok(value) => value,
        Err(_) => return false,
    };
    let s_start = match usize::try_from(init_hsp.ungapped_data.s_start + 1) {
        Ok(value) => value,
        Err(_) => return false,
    };
    let s_end = match usize::try_from(init_hsp.subject_end()) {
        Ok(value) => value,
        Err(_) => return false,
    };

    q_start >= target.q_start
        && q_end <= target.q_end
        && s_start >= target.s_start
        && s_end <= target.s_end
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:1329-1356
fn preliminary_score_compare(
    a: &BlastpPreliminaryHsp,
    b: &BlastpPreliminaryHsp,
) -> std::cmp::Ordering {
    b.raw_score
        .cmp(&a.raw_score)
        .then_with(|| a.subject_start.cmp(&b.subject_start))
        .then_with(|| b.subject_end.cmp(&a.subject_end))
        .then_with(|| a.query_start.cmp(&b.query_start))
        .then_with(|| b.query_end.cmp(&a.query_end))
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:2267-2315
fn preliminary_query_offset_compare(
    a: &BlastpPreliminaryHsp,
    b: &BlastpPreliminaryHsp,
) -> std::cmp::Ordering {
    a.query_context
        .cmp(&b.query_context)
        .then_with(|| a.query_start.cmp(&b.query_start))
        .then_with(|| a.subject_start.cmp(&b.subject_start))
        .then_with(|| b.raw_score.cmp(&a.raw_score))
        .then_with(|| b.query_end.cmp(&a.query_end))
        .then_with(|| b.subject_end.cmp(&a.subject_end))
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:2332-2379
fn preliminary_query_end_compare(
    a: &BlastpPreliminaryHsp,
    b: &BlastpPreliminaryHsp,
) -> std::cmp::Ordering {
    a.query_context
        .cmp(&b.query_context)
        .then_with(|| a.query_end.cmp(&b.query_end))
        .then_with(|| a.subject_end.cmp(&b.subject_end))
        .then_with(|| b.raw_score.cmp(&a.raw_score))
        .then_with(|| b.query_start.cmp(&a.query_start))
        .then_with(|| b.subject_start.cmp(&a.subject_start))
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:2478-2505
fn ncbi_qsort_preliminary_hits(
    hits: &mut [BlastpPreliminaryHsp],
    compar: fn(&BlastpPreliminaryHsp, &BlastpPreliminaryHsp) -> std::cmp::Ordering,
) {
    if hits.len() <= 1 {
        return;
    }
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:2478-2495,2504-2520
    //
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:2320,2385
    hits.sort_by(compar);
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:1355-1369
fn preliminary_hits_is_sorted_by_score_ncbi(hits: &[BlastpPreliminaryHsp]) -> bool {
    if hits.len() <= 1 {
        return true;
    }

    for index in 0..hits.len() - 1 {
        if preliminary_score_compare(&hits[index], &hits[index + 1]) == std::cmp::Ordering::Greater
        {
            return false;
        }
    }
    true
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:2478-2502
#[inline]
fn preliminary_hits_share_query_offset_endpoint(
    first: &BlastpPreliminaryHsp,
    candidate: &BlastpPreliminaryHsp,
) -> bool {
    first.query_context == candidate.query_context
        && first.query_start == candidate.query_start
        && first.subject_start == candidate.subject_start
        && first.subject_frame == candidate.subject_frame
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:2504-2527
#[inline]
fn preliminary_hits_share_query_end_endpoint(
    first: &BlastpPreliminaryHsp,
    candidate: &BlastpPreliminaryHsp,
) -> bool {
    first.query_context == candidate.query_context
        && first.query_end == candidate.query_end
        && first.subject_end == candidate.subject_end
        && first.subject_frame == candidate.subject_frame
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:2493-2500,2519-2525
fn purge_sorted_preliminary_endpoint_duplicates(
    hits: &mut Vec<BlastpPreliminaryHsp>,
    same_endpoint: fn(&BlastpPreliminaryHsp, &BlastpPreliminaryHsp) -> bool,
) -> usize {
    if hits.len() <= 1 {
        return 0;
    }

    let mut write_index = 1usize;
    for read_index in 1..hits.len() {
        if same_endpoint(&hits[write_index - 1], &hits[read_index]) {
            continue;
        }
        if write_index != read_index {
            hits[write_index] = hits[read_index];
        }
        write_index += 1;
    }
    let removed = hits.len().saturating_sub(write_index);
    hits.truncate(write_index);
    removed
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:3870-3878
fn blastp_query_index_from_preliminary_context(
    contexts: &[QueryContext],
    query_context: i32,
) -> usize {
    let context_idx = usize::try_from(query_context)
        .expect("NCBI BLAST requires preliminary blastp query context to be non-negative");
    usize::try_from(contexts[context_idx].q_idx)
        .expect("NCBI BLAST requires blastp query index to fit in usize")
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:2455-2538
fn purge_preliminary_hits_with_common_endpoints(
    mut hits: Vec<BlastpPreliminaryHsp>,
) -> (Vec<BlastpPreliminaryHsp>, usize) {
    if hits.len() <= 1 {
        return (hits, 0);
    }

    ncbi_qsort_preliminary_hits(&mut hits, preliminary_query_offset_compare);
    let mut purged = purge_sorted_preliminary_endpoint_duplicates(
        &mut hits,
        preliminary_hits_share_query_offset_endpoint,
    );

    ncbi_qsort_preliminary_hits(&mut hits, preliminary_query_end_compare);
    purged += purge_sorted_preliminary_endpoint_duplicates(
        &mut hits,
        preliminary_hits_share_query_end_endpoint,
    );

    (hits, purged)
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:540-555
//
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_kappa.c:3580-3581
#[cfg(test)]
fn prepare_preliminary_hits_for_kappa(
    mut hits: Vec<BlastpPreliminaryHsp>,
) -> Vec<BlastpPreliminaryHsp> {
    prepare_preliminary_hits_for_kappa_in_place(&mut hits);
    hits
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:540-555
fn prepare_preliminary_hits_for_kappa_in_place(hits: &mut Vec<BlastpPreliminaryHsp>) -> usize {
    let (purged, purged_count) = purge_preliminary_hits_with_common_endpoints(std::mem::take(hits));
    *hits = purged;
    if !preliminary_hits_is_sorted_by_score_ncbi(hits) {
        ncbi_qsort_preliminary_hits(hits, preliminary_score_compare);
    }
    purged_count
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/hspfilter_collector.c:117-149
#[cfg(test)]
fn split_preliminary_hits_by_query(
    preliminary_hits: Vec<BlastpPreliminaryHsp>,
    contexts: &[QueryContext],
    num_queries: usize,
) -> Vec<Vec<BlastpPreliminaryHsp>> {
    let mut hits_by_query = vec![Vec::new(); num_queries];
    let mut preliminary_hits = preliminary_hits;
    split_preliminary_hits_by_query_into(
        &mut preliminary_hits,
        contexts,
        num_queries,
        &mut hits_by_query,
    );
    hits_by_query
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/hspfilter_collector.c:117-149
fn split_preliminary_hits_by_query_into(
    preliminary_hits: &mut Vec<BlastpPreliminaryHsp>,
    contexts: &[QueryContext],
    num_queries: usize,
    hits_by_query: &mut Vec<Vec<BlastpPreliminaryHsp>>,
) {
    if hits_by_query.len() < num_queries {
        hits_by_query.resize_with(num_queries, Vec::new);
    }
    for query_hits in hits_by_query.iter_mut() {
        query_hits.clear();
    }
    for preliminary_hsp in preliminary_hits.drain(..) {
        let query_index =
            blastp_query_index_from_preliminary_context(contexts, preliminary_hsp.query_context);
        if query_index < num_queries {
            hits_by_query[query_index].push(preliminary_hsp);
        }
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:3975-3997
fn remove_preliminary_hits_for_query(
    preliminary_hits: &mut Vec<BlastpPreliminaryHsp>,
    query_index: usize,
    contexts: &[QueryContext],
) -> usize {
    let before = preliminary_hits.len();
    preliminary_hits.retain(|hsp| {
        blastp_query_index_from_preliminary_context(contexts, hsp.query_context) != query_index
    });
    before.saturating_sub(preliminary_hits.len())
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_kappa.c:3577-3584
//
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:151-178
pub(super) fn preliminary_hit_from_local_match_hsp(local_hsp: &BlastpHsp) -> BlastpPreliminaryHsp {
    BlastpPreliminaryHsp {
        query_start: i32::try_from(
            local_hsp
                .q_start
                .checked_sub(1)
                .expect("NCBI BLAST localMatch query start must be 1-based"),
        )
        .expect("NCBI BLAST localMatch query start must fit in Int4"),
        query_end: i32::try_from(local_hsp.q_end)
            .expect("NCBI BLAST localMatch query end must fit in Int4"),
        subject_start: i32::try_from(
            local_hsp
                .s_start
                .checked_sub(1)
                .expect("NCBI BLAST localMatch subject start must be 1-based"),
        )
        .expect("NCBI BLAST localMatch subject start must fit in Int4"),
        subject_end: i32::try_from(local_hsp.s_end)
            .expect("NCBI BLAST localMatch subject end must fit in Int4"),
        gapped_query_start: local_hsp.gapped_q_start,
        gapped_subject_start: local_hsp.gapped_s_start,
        raw_score: local_hsp.raw_score,
        query_context: local_hsp.query_context,
        query_frame: local_hsp.query_frame,
        subject_frame: local_hsp.subject_frame,
        query_length: local_hsp.query_length,
        q_idx: local_hsp.q_idx,
        s_idx: local_hsp.s_idx,
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:3975-4000
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_itree.c:510-795 (cited at
// `BlastIntervalTree::try_add_hsp`)
/// The interval tree rebuilt from the HSPs `preliminary_hits` that the exact retry keeps: their
/// count, or `None` where NCBI's insertion of one of them never ends (an HSP out of the tree's
/// bounds, of a hard chunk shorter than the word: `BlastpPrelimKernel::one_word_gapped`).
fn rebuild_preliminary_interval_tree_from_list(
    interval_tree: &mut BlastIntervalTree,
    preliminary_hits: &[BlastpPreliminaryHsp],
    contexts: &[QueryContext],
) -> Option<usize> {
    interval_tree.reset();
    let mut inserted = 0usize;
    for preliminary_hsp in preliminary_hits {
        let context_idx = usize::try_from(preliminary_hsp.query_context)
            .expect("preliminary blastp query context must be non-negative");
        if !interval_tree.try_add_hsp(
            preliminary_tree_hsp(preliminary_hsp, contexts[context_idx].frame_base),
            contexts[context_idx].frame_base,
        ) {
            return None;
        }
        inserted += 1;
    }
    Some(inserted)
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:3777-3786
//
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_traceback.c:635-688
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:3900-3949
// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:1054,1083
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:3394,3401,3419-3420,3435-3437
// The one-hit extension's best segment can end before the last reset of its running
// sum, so the Int4 length can be negative (a low -threshold with -window_size 0). NCBI
// passes it as Uint4: above HSP_MAX_WINDOW, and `q_start` plus `min(q_length, s_length)` wraps
// back to q_start + length, so only the first window of HSP_MAX_WINDOW letters is scored.
// A window that runs past the context or the subject holds its NULLB, whose
// BLAST_SCORE_MIN makes the sum negative whatever letters follow, so it gives q_start.
fn blastp_get_start_for_gapped_alignment_int4_length(
    query: &[u8],
    subject: &[u8],
    q_start: usize,
    length: i32,
    s_start: usize,
    matrix: ScoringMatrix,
) -> usize {
    if let Ok(length) = usize::try_from(length) {
        return blastp_get_start_for_gapped_alignment(
            query, subject, q_start, length, s_start, length, matrix,
        );
    }
    const HSP_MAX_WINDOW: usize = 11;
    let letter = |sequence: &[u8], index: usize| sequence.get(index).copied().unwrap_or(0);
    let score: i32 = (0..HSP_MAX_WINDOW)
        .map(|offset| {
            standard_score(
                matrix,
                letter(query, q_start + offset),
                letter(subject, s_start + offset),
            )
        })
        .sum();
    if score > 0 {
        q_start + HSP_MAX_WINDOW - 1 - HSP_MAX_WINDOW / 2
    } else {
        q_start
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:4246-4258, 4262-4295
// The left extension reads the subject's letters from its start to the gapped start, the right one
// runs only where the gapped start lies before the subject's last letter, over the rest of its
// length; a subject shorter than 90,000 letters (MAX_SUBJECT_OFFSET) is not shifted.
/// The preliminary gapped alignment of `init_hsp` on the subject whose letters after the leading
/// sentinel are `subject_sequence` (the sentinel after them included) and whose length is
/// `subject_length` (NCBI's `subject->length`: the subject's letters, or the length of a hard chunk
/// shorter than the word, `Int4`, whose seed lies in the stored letters past it,
/// `BlastpPrelimKernel::one_word_gapped`). The alignment reads the letters up to the larger of
/// that length and one past the gapped start, which gives NCBI's two extensions in both cases.
#[allow(clippy::too_many_arguments)]
fn extend_preliminary_blastp_hit(
    init_hsp: &mut InitHSP,
    s_idx: u32,
    context_idx: usize,
    ctx: &QueryContext,
    query_sequence: &[u8],
    subject_sequence: &[u8],
    subject_length: i32,
    matrix: ScoringMatrix,
    gap_open: i32,
    gap_extend: i32,
    x_dropoff: i32,
    mode: BlastpGappedAlignmentMode,
    scratch: &mut GapAlignScratch,
) -> BlastpPreliminaryHsp {
    let query_raw = &query_sequence[..ctx.aa_len];
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:3900-3905
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:3900-3945
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:3936-3945
    let gapped_q_start = blastp_get_start_for_gapped_alignment_int4_length(
        query_sequence,
        subject_sequence,
        usize::try_from(init_hsp.ungapped_data.q_start)
            .expect("NCBI BLAST preliminary q_start must be non-negative"),
        init_hsp.ungapped_data.length,
        usize::try_from(init_hsp.ungapped_data.s_start)
            .expect("NCBI BLAST preliminary s_start must be non-negative"),
        matrix,
    );
    let gapped_q_start = i32::try_from(gapped_q_start)
        .expect("NCBI BLAST preliminary gapped query start must fit in Int4");
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:3943-3945
    init_hsp.s_seed += gapped_q_start - init_hsp.q_seed_absolute;
    init_hsp.q_seed_absolute = gapped_q_start;
    let s_seed = usize::try_from(init_hsp.s_seed)
        .expect("NCBI BLAST preliminary gapped subject start must be non-negative");
    let subject_raw =
        &subject_sequence[..usize::try_from(subject_length).unwrap_or(0).max(s_seed + 1)];
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:3943-3949
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:3949-3978
    let aligned = blastp_score_only_gapped_alignment_with_scratch(
        query_raw,
        subject_raw,
        usize::try_from(gapped_q_start)
            .expect("NCBI BLAST preliminary gapped query start must be non-negative"),
        s_seed,
        matrix,
        gap_open,
        gap_extend,
        x_dropoff,
        mode,
        scratch,
    );

    BlastpPreliminaryHsp {
        query_start: aligned.query_start,
        query_end: aligned.query_stop,
        subject_start: aligned.subject_start,
        subject_end: aligned.subject_stop,
        gapped_query_start: gapped_q_start,
        gapped_subject_start: init_hsp.s_seed,
        raw_score: aligned.score,
        query_context: i32::try_from(context_idx)
            .expect("NCBI BLAST preliminary blastp context index must fit in Int4"),
        query_frame: 0,
        subject_frame: 0,
        query_length: ctx.aa_len,
        q_idx: ctx.q_idx,
        s_idx,
    }
}

/// `settings` are the NCBI application settings that LOSAT reproduces
/// (`ncbi_environment::ApplicationSettings`): the readers of the query and the
/// subjects use their data loaders (`ReaderConfig`).
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_scope_src.cpp:67-72
pub fn run(
    mut args: BlastpArgs,
    settings: crate::blastinput::ncbi_environment::ApplicationSettings,
) -> Result<()> {
    // An `-import_search_strategy` was imported by the caller (`import::apply`), before the run.
    args.id_scope = args
        .parse_deflines
        .then(|| std::sync::Arc::new(crate::seqid::id_scope::IdScope::new()));
    use crate::blastinput::app;
    // NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:128-133
    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:3624-3627
    // `ArchiveFormatRequested` parses `-outfmt` (blast_args.cpp:2745-2748) before the
    // option handlers run; a format that NCBI runs and LOSAT does not write is rejected
    // there too. `GetExportSearchStrategyStream` comes first: it creates the search strategy
    // file (`strategy::open_strategy_file`), which an error after it leaves empty; with it,
    // or with an imported strategy, a value that does not parse is left to the formatting
    // handler (`app::early_format_choice`).
    let strategy_file = crate::report::archive::strategy::open_strategy_file(
        args.export_search_strategy.as_deref(),
        args.app.name(),
    )?;
    let outfmt_bytes = crate::utils::os_bytes::os_str_bytes(&args.outfmt).into_owned();
    let choice = app::early_format_choice(
        &outfmt_bytes,
        strategy_file.is_some() || args.import.is_some(),
    )?;
    let format = choice.report_format(app::Program::Blastp, args.out.as_deref())?;
    // The BLAST archive (outfmt 11): its request, before anything is read or written.
    // The error archives follow the `-outfmt` text (`writes_error_archive`).
    // The run's options handle, which its archive and its search strategy share.
    let options = crate::report::archive::OptionsHandle::default();
    args.archive = super::archive::handle_for(
        &args,
        format == Some(crate::blastinput::app::ReportFormat::ArchiveFormat),
        &options,
    )
    .map(|handle| handle.with_outfmt_text(&outfmt_bytes));
    // The search strategy's request, with the archive's options handle.
    args.strategy = strategy_file.map(|file| {
        crate::report::archive::strategy::StrategyExport::for_args(
            &args,
            file,
            choice.number(),
            &options,
        )
    });
    // LOSAT's thread capability is checked before any input or output, as for BLASTN.
    crate::utils::threading::validate_threads(args.num_threads)?;
    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:2472-2476
    // With `-db` the handler of the database arguments keeps the name and reads the list: the
    // database is opened after every option handler has run (`search_cli`). With `-subject` it
    // reads the subjects here, before the query and the output are opened.
    let archive = args.archive.clone();
    let mut stderr = crate::cli::CliStderr::process();
    let mut archive_tee;
    let diagnostics: &mut (dyn Write + Send) = match &archive {
        Some(handle) => {
            archive_tee = crate::report::archive::DiagTee::new(&mut stderr, handle.clone());
            &mut archive_tee
        }
        None => &mut stderr,
    };
    // The run of an imported strategy takes `-query_loc`, `-query`, `-out` and the formatting
    // options here, before the database arguments (`import::before_database`).
    let early = match crate::report::archive::read::import::before_database(
        &args,
        &mut *diagnostics,
        archive.as_ref(),
    ) {
        Ok(early) => early,
        Err(error) => {
            write_run_error_archive(&args, archive.as_ref(), &error);
            return Err(error);
        }
    };
    let (early_query, early_out) = early.map(|files| (files.query, files.out)).unzip();
    // The taxid or seqid list (line DI-8): NCBI's handler of the database arguments
    // (`s_GetTaxIDList`, `CSeqDBFileGiList`) comes before the other option handlers
    // (`m_BlastDbArgs` is among the first of `CBlastpAppArgs`' `m_Args`, blastp_args.cpp:61-65)
    // and before `CStdCmdLineArgs`, which opens the query and the output: its warning before
    // theirs (probe F04 of line DI-8), and a list error leaves no `-out`, only the error archive
    // that NCBI's `PrintErrorArchive` writes for outfmt 11 (probe E of line DI-8).
    let list = match args.db {
        Some(_) => match resolve_db_list(
            &mut args,
            &settings,
            &mut HeldBlastp::default(),
            &mut *diagnostics,
        ) {
            Ok(list) => list,
            Err(error) => {
                write_run_error_archive(&args, archive.as_ref(), &error);
                return Err(error);
            }
        },
        None => None,
    };
    let subjects = match args.db {
        Some(_) => SubjectSet::none(),
        None => match read_cli_subjects(
            &args,
            &settings,
            &mut *diagnostics,
            crate::api::input::RecordFiles::new(archive.is_some(), args.strategy.is_some()),
        ) {
            Ok(subjects) => subjects,
            Err(error) => {
                // NCBI reads the `-subject` file inside `Run`, after the diagnostics handler
                // that saves the messages is set: an error archive follows the error.
                write_run_error_archive(&args, archive.as_ref(), &error);
                return Err(error);
            }
        },
    };
    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:3456-3481
    // The query is opened and the output file created before the options are checked;
    // `-` is standard input and standard output.
    //
    // NCBI reference (598d8ae6): c++/src/corelib/ncbiargs.cpp:717-721
    // NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:448-453
    // psiblast `-in_pssm` (`pssm_query`): the query is the PSSM, which the options' handler
    // reads (`check_options`). `-in_pssm` excludes `-query` (blast_args.cpp:1242-1244, the
    // parser's exclusion), so the query is the default `-` (`kDfltArgQuery`,
    // blast_args.cpp:3425-3427), which NCBI takes as `&cin` (no platform refuses it) and never
    // reads. LOSAT opens no query input then, as tblastn's `-in_pssm` (`tblastn_app`).
    let query_file = if pssm_query(&args) {
        None
    } else {
        // NCBI opens the query file inside `Run` too: its error is saved and an error archive
        // follows.
        match early_query.map_or_else(
            || crate::blastinput::input_files::open_input(&args.query, "query", args.app.name()),
            Ok,
        ) {
            Ok(file) => Some(file),
            Err(error) => {
                write_run_error_archive(&args, archive.as_ref(), &error);
                return Err(error);
            }
        }
    };
    let out_file = early_out.map_or_else(|| open_out_file(&args), Ok)?;
    // LOSAT's reports read the format number and the custom fields that NCBI keeps; a custom
    // tabular report of a delimiter, which `normalized` drops, reads the value as given, as the
    // library's: whether the app's formatter gets the delimiter (blastp's does, psiblast's and
    // rpsblast's do not, so their `6 delim=@` is the default outfmt 6) is the spec's, the one
    // that the reports read (`tabular::custom_tabular_spec`, `TabularSpec::of_app`).
    // A value not read yet (`EarlyFormat::Deferred`) fails at the options' handlers below.
    let outfmt: Vec<u8> = match choice.parsed() {
        Some(parsed)
            if parsed.delimiter.is_empty()
                || super::tabular::custom_tabular_spec(&outfmt_bytes, args.app).is_none() =>
        {
            parsed.normalized()
        }
        _ => outfmt_bytes.clone(),
    };
    let mut stream = crate::cli::ReportStream::of_cli(
        out_file,
        args.app.post_name(),
        &outfmt_bytes,
        args.strategy.as_ref(),
    );
    let strategy = args.strategy.clone();
    let result = {
        let mut outputs =
            ReportOutputs::single(&outfmt, OutputSink::Report(&mut stream), &mut *diagnostics);
        search_cli(
            args,
            list,
            query_file,
            &subjects,
            &mut outputs,
            choice,
            settings,
        )
    };
    // A post of the search strategy left unwritten is LOSAT's internal error (`end_run`).
    let result = crate::report::archive::strategy::end_run(
        strategy.as_ref(),
        &mut *diagnostics,
        archive.as_ref(),
        result,
    );
    // `~CBlastFormat` and `CATCH_ALL`: a failed report ends the run as NCBI's does.
    let result = stream.finish(result);
    // NCBI writes an error archive after the archives of the batches before when the
    // application stops with one of its own errors, and when the run ends with messages that
    // no archive carried (`PrintErrorArchive` after its `CATCH_ALL`, whatever the status).
    if let Some(handle) = &archive {
        match &result {
            Err(error) => {
                // psiblast's `-in_pssm` file, which NCBI opens inside `Run` too.
                let in_run = crate::algorithm::pssm_search::in_pssm::file_error_in_run(error);
                if let Some(lines) = super::archive::error_lines(error, in_run) {
                    let _ = crate::report::archive::write_error_archive_after_post(
                        handle,
                        error,
                        &lines,
                        &mut stream,
                    );
                } else if let Some(lines) = crate::report::archive::silent_end_lines(handle, error)
                {
                    // NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:573-576
                    // A run that `CATCH_ALL` ended without a post (`cli::NativeError::silent_end`:
                    // psiblast's `-in_pssm` reader, a database header record): the archive of the
                    // messages saved before it, with no text before it, as tblastn's end writes.
                    let _ =
                        crate::report::archive::write_error_archive(handle, &lines, &mut stream);
                }
            }
            Ok(()) => {
                if handle.has_messages() {
                    let _ = crate::report::archive::write_error_archive(handle, &[], &mut stream);
                }
            }
        }
    }
    // The run's end: a failed write of the report that the run went on after (SAM's records,
    // outfmt 11's 802.4 post, a write NCBI makes unchecked) ends it with exit status 6
    // (`ReportStream::end`; Owner decision RGCUT-1, 2026-12-04, Q-RGCUT=A).
    stream.end(result)
}

/// The error archive of a run that stopped in `Run` with `error` before its search wrote
/// anything, when NCBI writes one (`PrintErrorArchive`): into `-out`, or nothing when that
/// cannot be opened (NCBI's call swallows that).
fn write_run_error_archive(
    args: &BlastpArgs,
    archive: Option<&crate::report::archive::ArchiveHandle>,
    error: &anyhow::Error,
) {
    crate::report::archive::write_run_error_archive(
        archive,
        error,
        args.out.as_deref(),
        args.app.post_name(),
        &args.outfmt,
    );
}

/// The `-out` file, created (`-`: standard output).
fn open_out_file(args: &BlastpArgs) -> Result<Option<std::fs::File>> {
    args.out
        .as_deref()
        .filter(|path| path.as_os_str() != "-")
        .map(crate::cli::create_out_file)
        .transpose()
}

/// The subjects of the command line's `-subject`, read where NCBI's handler of the
/// database arguments reads them (`run`). `diagnostics` takes the reader's messages;
/// `files` is what the search writes of the records (`ReaderConfig::with_record_files`).
fn read_cli_subjects(
    args: &BlastpArgs,
    settings: &crate::blastinput::ncbi_environment::ApplicationSettings,
    diagnostics: &mut (dyn Write + Send),
    files: crate::api::input::RecordFiles,
) -> Result<SubjectSet<'static>> {
    use crate::blastinput::app;
    use crate::blastinput::fasta_reader::{FastaInputSource, ReaderConfig};
    use crate::blastinput::input_files;
    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:2553-2562
    // The handler of the database arguments reads the subjects (an empty subject set
    // fails there), before the query and the output are opened.
    // An imported strategy's subject Bioseqs (`import::apply`) stand for `-subject`.
    let subject_file = match args.import.as_ref().and_then(|run| run.subjects.as_ref()) {
        Some(text) => crate::report::archive::read::import::ImportRun::input_of("subject", text)?,
        None => {
            let Some(subject_path) = args.subject.as_deref() else {
                return Err(app::missing_subject_error());
            };
            input_files::open_input(subject_path, "subject", args.app.name())?
        }
    };
    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:2537-2545
    // The subject range is read after the subject file is opened, before it is read.
    let subject_range = seq_range::parse_optional_range(
        args.subject_loc.as_deref(),
        seq_range::RangeRole::Subject,
    )?;
    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_input_aux.cpp:242-246
    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_fasta_input.cpp:328-330
    // The subjects of blastp are read as proteins (`IsProtein()`). NCBI reads the records
    // one at a time, writes each one's messages as it reads it, and checks each one's range
    // after reading it: a range that starts past the end of a record stops the reading
    // there (`read_subjects_held`). Records without residues (and intervals without letters) are
    // read without a message and reported when the formatter sets up the subjects
    // (`make_formatter`).
    let mut subject_source = FastaInputSource::from_file(
        subject_file,
        ReaderConfig::subject(args.app.name(), true, settings.data_loaders)
            .with_record_files(files)
            .with_parse_deflines(args.parse_deflines),
    );
    subject_source.set_id_scope(args.id_scope.clone());
    // Diagnostic (LOSAT_TIMING): the subject FASTA, read and coded, for the common line
    // (utils/xtiming.rs). No NCBI counterpart.
    let t_read_fasta = crate::utils::xtiming::clock();
    let (records, coded, placements) = crate::blastinput::coded_subjects::read_coded_subjects(
        &mut subject_source,
        subject_range.as_ref(),
        args.lcase_masking,
        files.keeps_deflines(),
        &mut |message: &[u8]| std::io::Write::write_all(&mut *diagnostics, message),
    )?;
    crate::utils::xtiming::add(crate::utils::xtiming::Phase::ReadFasta, t_read_fasta);
    drop(subject_source);
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/objmgr_query_data.cpp:375-380
    // `Reset` of `m_Subjects` with a new `blast::CObjMgr_QueryFactory` of `subjects` (blast_args.cpp:2557)
    // fails for a subject input without records.
    if records.is_empty() {
        return Err(app::empty_subjects_error());
    }
    Ok(SubjectSet {
        records: std::borrow::Cow::Owned(records),
        coded,
        placements,
    })
}

/// The checks of the options alone, without the inputs (the `validate` of web ABI v2):
/// NCBI's processing of the options (`BlastpArgs::check_options`) and LOSAT's limits.
pub fn check_options(args: &BlastpArgs) -> Result<()> {
    // `-db`, `-in_pssm` and `-in_msa` are checked as the command line checks them without reading
    // files: the run opens them from its working directory (`run_local` / `run_local_database`).
    let resolved = args.resolve_without_files()?;
    validate_requested_blastp_support(&resolved)?;
    // Without the inputs: IDENTITY with the compressed lookup table, which `search_after_formatter`
    // refuses where it searches its first query batch.
    check_identity_compressed_lookup_of(&resolved)?;
    // The host validates the argv it runs, with its `-num_threads` (docs/web/abi_v2.md).
    crate::utils::threading::validate_threads(args.num_threads)
}

/// Whether each run record of the run of `outputs`' formats keeps earlier batches' scopes, by
/// throw answer (`report_prep::run_answers`, the one owner of the run's answers, made here from
/// the formats alone, as every call of the run makes them, so that a call's answer is the index
/// of its record): each answer's formats alone (`FormatThrow::record_keeps_scope`; one answer:
/// all the formats). Where the formats do not parse (`call_setup::requested_reports`), one record
/// of all of them: the call refuses them before it walks a load.
fn run_record_keeps(
    resolved: &ResolvedBlastpArgs,
    outputs: &ReportOutputs<'_>,
) -> Vec<Option<bool>> {
    let keeps = |formats: &mut dyn Iterator<Item = usize>| {
        crate::report::db_subject::FormatThrow::record_keeps_scope(
            formats.map(|format| outputs.formats[format].outfmt),
        )
    };
    // The limit that the calls take (`report_prep::refuse_prefetch_environment`, whose error ends
    // a run before a call walks a load).
    let limit = crate::algorithm::common::database::prefetch_seqs_limit;
    let Some(answers) = answers_at_open(resolved, outputs, limit) else {
        return vec![keeps(&mut (0..outputs.formats.len()))];
    };
    (0..answers.answers().len())
        .map(|answer| {
            keeps(&mut report_prep::answer_formats(
                &answers,
                outputs.formats.len(),
                answer,
            ))
        })
        .collect()
}

/// The throw answers of the run of `outputs`' formats (`report_prep::run_answers`) from the
/// formats and the run's `PRE_FETCH_SEQS_LIMIT` (`limit`, read where the run has two formats or
/// more) alone, before any call; `None` where the formats do not parse.
fn answers_at_open(
    resolved: &ResolvedBlastpArgs,
    outputs: &ReportOutputs<'_>,
    limit: impl FnOnce() -> Option<i32>,
) -> Option<crate::report::db_subject::FormatAnswers> {
    let (requested, _) = call_setup::requested_reports(resolved, outputs).ok()?;
    let plans = BlastpReport::read_plans(&requested, resolved);
    // The formats whose batches prefetch by the other answer than the first's.
    let by_other = if requested.len() > 1 {
        let formats: Vec<_> = requested
            .iter()
            .map(|report| report.prefetch_format(resolved.archive_after_prefetch()))
            .collect();
        crate::algorithm::common::database::FormatBatches::formats_by_other(&formats, limit())
    } else {
        Vec::new()
    };
    Some(report_prep::run_answers(
        resolved,
        &report_prep::read_outfmts_of(&outputs.formats, &plans),
        |format| by_other.get(format) == Some(&true),
    ))
}

/// Whether a run of the arguments `args` that writes the reports of `outputs` looks the names of
/// its subjects' taxids up (`TaxNameReads::of_formats`): asked for the database of `-db`
/// (`open_search_database`) and for deltablast's domain database (`give_delta_settings`).
fn looks_tax_names_up(
    args: &BlastpArgs,
    resolved: &ResolvedBlastpArgs,
    outputs: &ReportOutputs<'_>,
) -> bool {
    args.psiblast_pssm
        .as_ref()
        .map_or(
            crate::algorithm::common::database::TaxNameReads::NONE,
            |pssm| pssm.tax_name_reads(resolved.archive_after_prefetch()),
        )
        .of_formats(outputs.formats.iter().map(|format| format.outfmt))
}

/// Gives deltablast the application's settings, with which it opens its domain database where its
/// first domain search needs it, and whether the run looks names up (`DeltaRun::set_settings`), in
/// a search of `-db` and of `-subject` alike: `settings`, or, in a search of records of the library
/// (`run_local_formats`), those of its run's start (`DomainRun::with_settings`).
fn give_delta_settings(
    args: &BlastpArgs,
    resolved: &ResolvedBlastpArgs,
    settings: Option<&crate::blastinput::ncbi_environment::ApplicationSettings>,
    outputs: &ReportOutputs<'_>,
) {
    let Some(delta) = resolved.delta.as_deref() else {
        return;
    };
    let settings = settings.or_else(|| args.delta.as_ref()?.domain_run.settings());
    if let Some(settings) = settings {
        delta.set_settings(
            settings.clone(),
            looks_tax_names_up(args, resolved, outputs),
        );
    }
}

/// What the RPS programs of blastp's driver do between their options and the opening of the
/// database (`open_search_database`), on the command line (`search_cli`) and in a search of the
/// library (`search_database`) alike: deltablast gets the application's settings
/// (`give_delta_settings`), and rpsblast checks the database's frequency ratios
/// (`rps_hooks::check_freq_ratio_file`).
fn before_database(
    args: &BlastpArgs,
    resolved: &mut ResolvedBlastpArgs,
    settings: &crate::blastinput::ncbi_environment::ApplicationSettings,
    outputs: &mut ReportOutputs<'_>,
) -> Result<()> {
    give_delta_settings(args, resolved, Some(settings), outputs);
    if resolved.rps_search.is_some() {
        rps_hooks::check_freq_ratio_file(resolved, settings, outputs.diagnostics)?;
    }
    Ok(())
}

/// What follows the opening of the database, for the callers of `before_database`: rpsblast's
/// `-num_threads 0` is one thread for each volume of the database.
fn after_database(resolved: &mut ResolvedBlastpArgs, database: Option<&database::BlastpDatabase>) {
    if let (Some(rps), Some(database)) = (resolved.rps_search.as_deref(), database) {
        if rps.auto_threads {
            resolved.num_threads = rps_hooks::volume_count(database);
        }
    }
}

/// What `search_cli` and `run_local_database` do after the options are processed and before the
/// query: the opening of the database of `-db` (`list`: its taxid or seqid list, `None` for a
/// search without `-db`), and what the requested reports ask of it. The open's lines that NCBI
/// writes to its standard error stream are no messages of the run's BLAST archive
/// (`diagnostics_archive`, the handle that saves what `outputs.diagnostics` writes: the run's,
/// also for deltablast's domain database).
fn open_search_database(
    args: &BlastpArgs,
    resolved: &mut ResolvedBlastpArgs,
    list: Option<&crate::seqdb::DbList>,
    settings: &crate::blastinput::ncbi_environment::ApplicationSettings,
    outputs: &mut ReportOutputs<'_>,
    diagnostics_archive: Option<&crate::report::archive::ArchiveHandle>,
    held: &mut HeldBlastp,
) -> Result<Option<database::BlastpDatabase>> {
    // NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:194-199
    // NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:213-219
    // The database of `-db` is opened here: after the option handlers (the query file is
    // open and the output file exists) and before the test for an empty query.
    let database = match resolved.db.as_deref() {
        Some(name) => {
            let keeps_scope = crate::report::db_subject::FormatThrow::first_keeps_scope(
                outputs.formats.first().map(|format| format.outfmt),
            );
            let program = resolved.program_name();
            // rpsblast's database (and deltablast's domain database, opened here too) is an RPS
            // database; deltablast's `-db` has its domain database beside it.
            let profiles = match resolved.rps_search.as_deref() {
                Some(rps) if rps.domain_search => crate::seqdb::SearchProfiles::DomainDatabase,
                Some(_) => crate::seqdb::SearchProfiles::Rps,
                None if resolved.delta.is_some() => crate::seqdb::SearchProfiles::Domain,
                None => crate::seqdb::SearchProfiles::None,
            };
            // NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:193-277
            // NCBI reference (598d8ae6): c++/src/algo/blast/api/uniform_search.cpp:242-296
            // One opening per run (a library call: `held`), which every search of the run reads
            // as NCBI's batches read the run's one `CSeqDB` (`BlastpDatabase::open_held`).
            let database = database::BlastpDatabase::open_held(
                held,
                name,
                args.first_query_ordinal,
                settings,
                program,
                list,
                resolved.db_mask.as_ref(),
                profiles,
                &mut *outputs.diagnostics,
                diagnostics_archive,
            )?
            .reading_tax_names(looks_tax_names_up(args, resolved, outputs))
            .showing_gis(args.show_gis)
            .keeping_scope(keeps_scope, run_record_keeps(resolved, outputs));
            let rps = resolved.rps_search.is_some();
            // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:3205-3222
            // NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:96-171
            // NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:243,254
            // NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:325
            // NCBI reference (598d8ae6): c++/src/algo/blast/api/deltablast.cpp:150-152
            // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbimpl.cpp:339-344,699-707
            // psiblast and deltablast (`CPsiBlast` with the run's threads) have no split by
            // queries: their search is multithreaded at more than one thread.
            let mt_stop = if rps {
                false
            } else if args.app.is_psi() {
                crate::algorithm::common::database::ncbi_effective_threads(resolved.num_threads) > 1
            } else {
                let max_db = if resolved.word_size > 4 {
                    2_500_000_000
                } else {
                    740_000_000
                };
                crate::algorithm::common::database::ncbi_mt_splits_db(
                    resolved.num_threads,
                    args.mt_mode,
                    database.seqdb().total_length(),
                    Some(args.query.as_path()),
                    max_db,
                    200_000,
                )
            };
            let database = database.with_mt_stop_at_negative(mt_stop);
            // rpsblast: its search units read the statistics where the formatter reads the
            // database (`rps_hooks::with_units`, `make_formatter`).
            let database = if rps {
                rps_hooks::with_units(resolved, database, settings)
            } else {
                database
            };
            // The requests of the archive and of the search strategy, which a `-in_pssm` run that
            // the object manager ends as its query joins the scope never writes
            // (`PsiSearch::joins_scope`; NCBI saves the strategy in `DoIterations`, after it).
            // rpsblast: each batch's `EffectiveSearchSpace` option is its last search unit's own
            // (`rps_hooks::request_space`, `run_call`'s `set_call_searched`), and its units read
            // `-dbsize` themselves (`rps_search::volumes::RpsUnits`): no program of RPS-BLAST takes
            // a list.
            if resolved
                .psi_search
                .as_deref()
                .is_none_or(crate::algorithm::pssm_search::PsiSearch::joins_scope)
            {
                crate::algorithm::common::database::note_archive_database_filter(
                    args.archive.as_ref(),
                    args.strategy.as_ref(),
                    &args.db_filter,
                    database.list_gis(),
                    database.list_taxids(),
                    database.seqdb().request_numbers(),
                    false,
                    rps || args.searchsp.is_some_and(|space| space != 0),
                    !rps && args.dbsize.is_some_and(|size| size > 0),
                    resolved.program_name(),
                )?;
            }
            Some(database)
        }
        None => None,
    };
    note_program_handle_sets(args, resolved)?;
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:126-133
    // A custom tabular field list that looks every taxid up (the plural names of the taxonomy
    // database, the organism report) asks whether `taxdb.bti` is on the search path: the plural
    // names' formatters warn without it. A `-db` search asks its database (`BlastpDatabase::
    // taxdb_found`, at the search); a `-subject` search the search path of NCBI's databases, as
    // BLASTN's (`subject_taxonomy`).
    if database.is_none() {
        subject_taxonomy(
            args,
            resolved,
            Some(&crate::algorithm::common::database::TaxdbSetting::of(
                settings,
            )),
            outputs,
        );
    }
    // LOSAT's refusal of a database name for the Seq-annot formats, before the search
    // (`report::serial::seqalign::check_database`).
    if let Some(database) = database.as_ref() {
        for format in &outputs.formats {
            let choice = crate::blastinput::app::parse_formatting_string(format.outfmt)?;
            if let Some(serial) = crate::blastinput::app::ReportFormat::from_number(choice.number)
                .and_then(crate::report::serial::SerialFormat::of)
            {
                crate::report::serial::seqalign::check_database(
                    serial,
                    database.name(),
                    crate::blastinput::app::Program::Blastp,
                )?;
            }
        }
    }
    Ok(database)
}

/// What psiblast's PHI-BLAST and deltablast set in the options handle that the BLAST archive's
/// and the search strategy's requests hold, with `-db` and with `-subject`: the command line's
/// search and the database's (`open_search_database`) and the search of the subject records
/// (`run_local_formats`, LOSAT Web's and the library's `-subject`), so that the three write the
/// same requests.
fn note_program_handle_sets(args: &BlastpArgs, resolved: &ResolvedBlastpArgs) -> Result<()> {
    let Some(handle) = args
        .archive
        .as_ref()
        .map(crate::report::archive::ArchiveHandle::options)
        .or_else(|| args.strategy.as_ref().map(|strategy| strategy.options()))
    else {
        return Ok(());
    };
    // psiblast `-phi_pattern`: what psiblast sets in the options handle after each batch
    // (`phi_hooks::note_handle_sets`).
    if resolved.phi.is_some() {
        phi_hooks::note_handle_sets(handle)?;
    }
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/psiblast_aux_priv.cpp:196-205
    // NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:297-326
    // deltablast: a PSSM search resets composition-based statistics 2 and 3 to 1 in the shared
    // options handle (`delta_hooks::note_handle_sets`).
    if resolved.delta.is_some()
        && matches!(
            resolved.comp_based_stats.mode,
            BlastpCompositionMode::CompositionMatrixAdjust
                | BlastpCompositionMode::ForceFullMatrixAdjust
        )
    {
        delta_hooks::note_handle_sets(handle)?;
    }
    Ok(())
}

/// What the reports of `outputs` of a `-subject` search ask of the taxonomy database, through
/// `setting` (`common::database::subject_taxonomy`): asked by the command line
/// (`open_search_database`) and by a search of records (`run_local_formats`) at the same point,
/// after the options are processed.
fn subject_taxonomy(
    args: &BlastpArgs,
    resolved: &mut ResolvedBlastpArgs,
    setting: Option<&crate::algorithm::common::database::TaxdbSetting>,
    outputs: &ReportOutputs<'_>,
) {
    let taxonomy = crate::algorithm::common::database::subject_taxonomy(
        setting,
        outputs
            .formats
            .iter()
            .filter_map(|format| super::tabular::custom_tabular_spec(format.outfmt, args.app)),
    );
    resolved.subject_taxdb = taxonomy.taxdb;
    resolved.subject_taxdb_found = taxonomy.found.unwrap_or(false);
}

/// The part of `run` after the files are opened: NCBI's processing of the options,
/// `Query is Empty!`, the formatter (`make_formatter`), the prologs (`write_prolog`), the reading
/// of the queries and the search.
fn search_cli(
    mut args: BlastpArgs,
    list: Option<crate::seqdb::DbList>,
    query_file: Option<crate::blastinput::input_files::InputFile>,
    subjects: &SubjectSet<'_>,
    outputs: &mut ReportOutputs<'_>,
    choice: crate::blastinput::app::EarlyFormat,
    settings: crate::blastinput::ncbi_environment::ApplicationSettings,
) -> Result<()> {
    use crate::blastinput::fasta_reader::{
        read_queries, FastaInputSource, QueryEnd, QueryRecords, ReaderConfig,
    };
    // An ungapped search's `-matrix` that NCBI's tables do not have is looked for as a file with
    // the settings' search when the options are resolved (`BlastpArgs::matrix_search`); a
    // query batch reads it (`ungapped_setup_failure`), and a run without a batch reads no file.
    args.matrix_search = Some(settings.matrix_search.clone());
    let mut resolved = args.check_options(outputs.diagnostics)?;
    before_database(&args, &mut resolved, &settings, outputs)?;
    // The command line's run opens its database once (its own `HeldBlastp`).
    let database = open_search_database(
        &args,
        &mut resolved,
        list.as_ref(),
        &settings,
        outputs,
        args.archive.as_ref(),
        &mut HeldBlastp::default(),
    )?;
    after_database(&mut resolved, database.as_ref());
    // psiblast sets its subjects up here, before the query (`psiblast_check_subject_letters`);
    // deltablast's subjects are searched together in its round 1 (`CPsiBl2Seq`'s one search of the
    // set), which warns of each subject without letters and runs (NCBI 2.17.0 probes `se1`,
    // `se1_0`, `se2`, `se1_e1` of PS13a's fix round 2a).
    if resolved.app == BlastpApp::Psiblast && database.is_none() {
        psiblast_check_subject_letters(subjects.subjects())?;
    }
    // psiblast `-in_pssm`: the query is the PSSM's (read with the options, `check_options`);
    // NCBI reads no query input (c++/src/app/blast/psiblast_app.cpp:452-471). LOSAT's limits of the PSSM search
    // come when the options are processed and the subjects set up (`search_pssm_query`).
    if let Some(psi) = resolved.psi_search.clone() {
        let choice_to_standard_output = resolved
            .out
            .as_deref()
            .is_none_or(|path| path.as_os_str() == "-");
        return search_pssm_query(
            resolved,
            &psi,
            args.id_scope.as_deref(),
            subjects,
            database.as_ref(),
            "",
            outputs,
            choice.parsed().filter(|_| choice_to_standard_output),
        );
    }
    // NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:202-216
    // NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:856-860
    // The query of blastp is a protein (`QueryIsProtein()`, `fAssumeProt`) and its data
    // loaders are those of the subjects (`SDataLoaderConfig`). The position is taken on the
    // opened file, before it is read (`stream_is_empty`). When the subjects were read from
    // standard input too, `cin` has reached its end (a failed stream), so NCBI gets no
    // position for the query either, and its reader is at its end: no query batch is read.
    // The query input is opened for every query but the PSSM of `-in_pssm` (`pssm_query`), which
    // the branch above searched (`psi_search` is that PSSM, read with the options).
    let Some(query_file) = query_file else {
        return Err(anyhow::anyhow!(
            "LOSAT internal error: a FASTA query search without its query input"
        ));
    };
    let shared_standard_input = args.query.as_os_str() == "-"
        && args
            .subject
            .as_deref()
            .is_some_and(|path| path.as_os_str() == "-");
    let mut query_config = ReaderConfig::query(args.app.name(), true, settings.data_loaders)
        .with_record_files(crate::api::input::RecordFiles::new(
            args.archive.is_some(),
            args.strategy.is_some(),
        ))
        .with_parse_deflines(args.parse_deflines);
    // deltablast's `-out_pssm` holds the query's definition line as read (`cdd_query_pssm`).
    if args.delta.is_some()
        && args
            .psiblast_pssm
            .as_ref()
            .is_some_and(|pssm| pssm.out_pssm.is_some())
    {
        query_config = query_config.with_defline(true);
    }
    let mut query_source = FastaInputSource::from_file(query_file, query_config);
    query_source.set_id_scope(args.id_scope.clone());
    if !shared_standard_input && query_source.stream_is_empty() {
        // psiblast_app.cpp:461-464 is the same test, with psiblast's prefix.
        writeln!(
            outputs.diagnostics,
            "Warning: [{}] Query is Empty!",
            args.app.ncbi_name()
        )?;
        // NCBI returns from `Run` here, before its `PrintErrorArchive`: the message is not an
        // archive's.
        if let Some(handle) = &args.archive {
            handle.take_messages();
        }
        return Ok(());
    }
    let subject_source = blastp_subject_source(subjects, database.as_ref());
    // The XInclude formats fail only on standard output; to a file they take its name as the
    // base of their side files.
    let choice_to_standard_output = resolved
        .out
        .as_deref()
        .is_none_or(|path| path.as_os_str() == "-");
    let xinclude = choice.parsed().filter(|_| choice_to_standard_output);
    // NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:225-259
    // NCBI makes its formatter after `Query is Empty!` and the batch size, and before it reads
    // the first batch of queries (`make_formatter`): a search that ends there has read no query
    // record.
    let formatter = make_formatter(
        &mut resolved,
        subjects,
        database.as_ref(),
        outputs,
        xinclude,
    )?;
    // NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:253
    // The prologs come before the queries are read (`write_prolog`): a run that ends there reads
    // none of them.
    write_prolog(
        &resolved,
        subject_source,
        "",
        database.as_ref(),
        None,
        outputs,
    )?;
    // NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:256-259
    // The records are read here, and their messages are written batch by batch
    // (`read_query_batches`). What ends the reading (the end of the input, an `eEOF`, a
    // reader error or LOSAT's rejection of a Seq-id line) comes in the batch that NCBI reads
    // it in, after the reports of the batches before.
    // Diagnostic (LOSAT_TIMING): the query FASTA for the common line (utils/xtiming.rs). No NCBI
    // counterpart.
    let t_read_fasta = crate::utils::xtiming::clock();
    let QueryRecords { records, end } = read_queries(&mut query_source);
    crate::utils::xtiming::add(crate::utils::xtiming::Phase::ReadFasta, t_read_fasta);
    drop(query_source);
    let reading = match end {
        QueryEnd::Input => QueryReading::End,
        QueryEnd::EofError => QueryReading::BlankLines,
        QueryEnd::Error { error, warnings } => QueryReading::Error { error, warnings },
    };
    search_after_formatter(
        resolved,
        formatter,
        subject_source,
        &records,
        reading,
        subjects,
        database.as_ref(),
        "",
        outputs,
        &pssm_check_scope(&args),
    )
}

// NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:195-295
// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:2891-2978
/// Runs one BLASTP search over records read as NCBI's reader reads them
/// (`blastinput::fasta_reader`; their messages are written where NCBI reads them) and
/// writes every requested output format from the same result (the shared entry of the
/// CLI, web ABI v1 and v2). Queries without a record are NCBI's `Query is Empty!`.
///
/// Each requested `-outfmt` is parsed as on the command line, before the search starts.
/// The search options are resolved once per format and must not differ between formats:
/// NCBI derives the hitlist size from the output format only through `-num_descriptions`
/// and `-num_alignments`, which BLASTP does not accept, so a difference is an error here.
///
/// The BLAST archive (outfmt 11) among the formats writes each record's DefLine as the reader
/// kept it (`ReaderConfig::with_defline(true)`). Records without a kept defline get `>` and
/// their title, which differs from NCBI for a defline with extra spaces or control bytes.
pub fn run_local(
    mut args: BlastpArgs,
    query_records: &[FastaRecord],
    query_end: &QueryEnd,
    subject_records: &[FastaRecord],
    query_label: &str,
    subject_label: &str,
    outputs: &mut ReportOutputs<'_>,
) -> Result<()> {
    // The warnings of an imported strategy, as the command line's import posts them before its run.
    crate::report::archive::read::import::ImportRun::post_warnings(
        args.import.as_ref(),
        &mut *outputs.diagnostics,
    )?;
    // NCBI's options factory checks the task first (`TaskParser::check`); the command line's
    // parser has checked it, a caller of `run_local` has not.
    super::args::BLASTP_TASK.check(&mut args.task)?;
    // `run_local` searches subject records (the library, `api::run`; LOSAT Web's adapter; ABI v1);
    // a `-db` search runs through `run_local_database` (or the command line's `run`).
    if args.db.is_some() {
        bail!(crate::api::local_blast::RUN_LOCAL_DB_REFUSAL);
    }
    report_formats(&args, outputs)?;
    // The BLAST archive (outfmt 11) among the formats: its request and a diagnostics stream that
    // saves the messages.
    let archive_requested = outputs
        .formats
        .iter()
        .any(|format| blastp_is_archive(format.outfmt));
    // The archive shares the options handle of the run's search strategy (LOSAT Web's
    // `-export_search_strategy`, `web_adapter::give_strategy`), as on the command line (`run`).
    if archive_requested {
        args.archive = super::archive::handle_for(
            &args,
            true,
            &crate::report::archive::strategy::options_of(args.strategy.as_ref()),
        )
        .map(|handle| outputs.with_archive_outfmt(handle));
    }
    let archive = args.archive.clone();
    let strategy = args.strategy.clone();
    let no_query = query_records.is_empty() && query_end.is_input() && !pssm_query(&args);
    outputs.run_records(
        args,
        strategy.as_ref(),
        archive.as_ref(),
        no_query,
        |args, outputs| {
            run_local_formats(
                args,
                query_records,
                query_end,
                subject_records,
                query_label,
                subject_label,
                outputs,
            )
        },
    )
}

// NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:534-543
/// psiblast `-in_pssm`: the search of the PSSM's query (the file read with the options,
/// `check_options`), from where the entries would read their FASTA queries: the command line's
/// (`search_cli`) and those of the records (`run_local_formats`, `search_database`, the library
/// API's `Inputs::pssm`). LOSAT's refusals of the files and of the archive that NCBI writes for the
/// PSSM come where NCBI writes them, after the formatter and the prologs, as those of a FASTA
/// query's (`check_psiblast_pssm_files`, `check_in_pssm_options`, `search_after_formatter`): NCBI
/// opens the database, makes its formatter (psiblast_app.cpp:482), writes its prolog (:506) and
/// adds the query to its scope (:537) before it writes any of them (`DoIterations`, :548), and a
/// run that ends there ends with NCBI's own error. (Unsupported `-outfmt` numbers are refused
/// earlier, by `PsiblastArgs::check_outfmt`.)
///
/// The query is the PSSM's Bioseq as the reports show it (`PsiSearch::query_record`). Where NCBI
/// adds it to its scope, with `-parse_deflines` its ids join `scope`, the scope of the `-subject`
/// records: NCBI shows a subject with one of them as the query, which LOSAT refuses there
/// (`PsiSearch::join_subject_scope`). Its messages are those of NCBI's object manager about the
/// query's annotations (`PsiSearch::annot`), written after the prolog as a FASTA query's batch
/// writes its reader's.
/// The library's observer receives it (`FormatObserver::pssm_query`). One search, no query
/// batches.
#[allow(clippy::too_many_arguments)]
fn search_pssm_query(
    mut resolved: ResolvedBlastpArgs,
    psi: &std::sync::Arc<crate::algorithm::pssm_search::PsiSearch>,
    scope: Option<&crate::seqid::id_scope::IdScope>,
    subjects: &SubjectSet<'_>,
    database: Option<&database::BlastpDatabase>,
    subject_label: &str,
    outputs: &mut ReportOutputs<'_>,
    xinclude: Option<&crate::blastinput::app::FormatChoice>,
) -> Result<()> {
    // NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:482-484 (the formatter's
    // `believe_query` is `-parse_deflines`, with `-in_pssm` too)
    // With `-parse_deflines` the reports believe the PSSM query's local Seq-id as they believe
    // a FASTA query's (NCBI BLAST+ 2.17.0: `Query= Query_1 <title>`, `qseqid` `Query_1`); its
    // other ids they show without it (`PsiSearch::query_record`).
    let mut record = psi.query_record(resolved.parse_deflines);
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_aux.cpp:1155-1172
    // The messages of NCBI's object manager about the query's annotations are the PSSM query's
    // batch's (`psiblast_stop_at_pssm_query` marks the stream they fail). With the archive as the
    // first format each of these posts is saved as one message of its severity, as tblastn's
    // (`PsiSearch::write_annot_posts`), where the diagnostics stream would save each of its lines
    // as a warning: they are written below.
    let first = outputs
        .formats
        .first()
        .map(|format| crate::blastinput::app::parse_formatting_string(format.outfmt))
        .transpose()?;
    let posts_archive = resolved
        .archive
        .clone()
        .filter(|_| first.is_some_and(|choice| choice.number == 11));
    if posts_archive.is_none() {
        record.warnings = psi.annot.posts.text();
    }
    let records = vec![record];
    if let Some(observer) = outputs.observer.as_deref_mut() {
        observer.pssm_query(&records[0]);
    }
    let subject_source = blastp_subject_source(subjects, database);
    let formatter = make_formatter(&mut resolved, subjects, database, outputs, xinclude)?;
    write_prolog(
        &resolved,
        subject_source,
        subject_label,
        database,
        Some(&records),
        outputs,
    )?;
    // NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:537
    // The query joins the scope: with the archive as the first format the object manager's messages
    // (else they come with the batch's report, which a refused run does not reach), then LOSAT's
    // refusal of a `-subject` record that the scope finds as the query (a database's sequences:
    // `query_batch::QueryScopes`).
    if let Some(handle) = &posts_archive {
        psi.annot
            .posts
            .write(&mut *outputs.diagnostics, Some(handle))?;
    }
    if psi.searches(resolved.strategy.is_some(), database.is_some()) {
        psi.join_subject_scope(&records[0], scope, resolved.program_name())?;
    }
    search_after_formatter(
        resolved,
        formatter,
        subject_source,
        &records,
        QueryReading::End,
        subjects,
        database,
        subject_label,
        outputs,
        &crate::algorithm::psiblast::pssm::PssmCheckScope::Call,
    )
}

/// Whether the query of `args` is a PSSM (psiblast's `-in_pssm` or `-in_msa`): a run of the records' entries
/// with no query record then has a query (`ReportOutputs::finish_archive`).
fn pssm_query(args: &BlastpArgs) -> bool {
    args.psiblast_pssm
        .as_ref()
        .is_some_and(|options| options.in_pssm.is_some() || options.in_msa.is_some())
}

// NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:340, 213-229, 248, 320 and
// c++/src/app/blast/deltablast_app.cpp:293-297, 353 or 405
/// Before the search of the first query batch: LOSAT's refusals of the PSSM files that it cannot
/// write as NCBI does: the input PSSM of `-in_pssm` that NCBI would write back in a way LOSAT does
/// not (`InPssmRounds::refuse_written_back`), and a name that is one of the report streams or a
/// named pipe (`check_pssm_files`), of the PSSM after the last round (`psi_pssm`) or of those of the
/// rounds (`PsiRoundPlan::file_request`). (A query title with a byte that NCBI's stream replaces is
/// written as NCBI writes it, `pssm::file_posts`.)
///
/// One place for every run (the command line's, the records' and a PSSM query's): NCBI writes no
/// PSSM file before the request of its first batch (`SaveSearchStrategy`, whose own refusal
/// `check_first_request_stream` makes just before), so a run that ends earlier ends with NCBI's
/// error: at the formatter (`make_formatter`), at the prolog, at the read of its first batch, at
/// that batch's set-up (`batches.starts` empty, as for LOSAT's limits of the search, or, asked only
/// where a file is refused, `first_batch_fails_set_up`), or in deltablast's domain stage, before its
/// call of this check (`psi_round::search_delta_batch`). A PSSM query's run writes its input PSSM's
/// files before the query's set-up, so that a set-up that fails for the subjects comes after them
/// (NCBI 2.17.0 probes `in.*` of line WQA-LOG D35-E1-INPSSM), and none where the object manager or
/// the request ends it (`PsiSearch::writes_round_files`). `scope` says how many queries the names of
/// `-save_each_pssm` count: the call's `records`, or the run's in the first of the library's query
/// batches (none in the later ones, whose first batch made the check). `subjects` are the database,
/// or the records of `-subject` as searched.
fn check_psiblast_pssm_files(
    resolved: &ResolvedBlastpArgs,
    (records, searched_queries): (&[FastaRecord], &[FastaRecord]),
    batches: &crate::blastinput::query_batch::QueryBatches,
    subjects: (Option<&database::BlastpDatabase>, FastaSubjects<'_>),
    scope: &crate::algorithm::psiblast::pssm::PssmCheckScope,
) -> Result<()> {
    use crate::algorithm::psiblast::pssm::PssmCheckScope;
    // The first query of a FASTA run's first batch, `None` for a PSSM's.
    let first_query = match resolved.psi_search.as_deref() {
        Some(psi) if psi.writes_round_files(resolved.strategy.is_some(), subjects.0.is_some()) => {
            None
        }
        Some(_) => return Ok(()),
        None => match batches.starts.first() {
            Some(&(_, first)) => Some(&searched_queries[first]),
            None => return Ok(()),
        },
    };
    if let Some(input) = resolved
        .psi_rounds
        .as_deref()
        .and_then(|plan| plan.input.as_ref())
    {
        input.refuse_written_back()?;
    }
    let queries = match scope {
        PssmCheckScope::Call => records.len(),
        PssmCheckScope::Run { queries } => *queries,
        PssmCheckScope::Checked => return Ok(()),
    };
    if let Some(request) = resolved.psi_pssm.as_ref().or_else(|| {
        resolved
            .psi_rounds
            .as_deref()
            .and_then(crate::algorithm::psiblast::rounds::PsiRoundPlan::file_request)
    }) {
        let checked = crate::algorithm::psiblast::pssm::check_pssm_files(
            request,
            queries,
            resolved.app.ncbi_name(),
        );
        if checked.is_err()
            && first_query.is_some_and(|query| first_batch_fails_set_up(resolved, query, subjects))
        {
            return Ok(());
        }
        checked?;
    }
    Ok(())
}

// NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:213-229, 246-258, 320
// NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:326-353 and 405
/// Whether NCBI writes no PSSM file in a FASTA run of psiblast or deltablast for what its first
/// batch meets before its search, in the run's order: with `-phi_pattern` the error of the second
/// `SetOptions` (`PhiRounds::later`, `psi_round::phi_second_set_options`), then as
/// `split_steps::first_batch_setup` that of the pattern or of the first query `query` (as searched,
/// `phi_hooks::first_batch`; a batch that is not searched ends with a report without hits), then
/// the subjects' (`split_steps::subjects_fail_set_up`; NCBI 2.17.0 probes `ps.short`, `ps.al`,
/// `dl.short` and `dl.al` of line WQA-LOG D35-E1-READERR: exit 3, no PSSM file). LOSAT's own
/// refusal of a pattern is not such an end: that of the file comes first.
#[cold]
#[inline(never)]
fn first_batch_fails_set_up(
    resolved: &ResolvedBlastpArgs,
    query: &FastaRecord,
    (database, subjects): (Option<&database::BlastpDatabase>, FastaSubjects<'_>),
) -> bool {
    if resolved.phi.is_some() {
        let rounds = resolved.phi_rounds.as_deref();
        if rounds.is_some_and(|rounds| rounds.later.is_err()) {
            return true;
        }
        let frames = blastp_query_frames(resolved, std::slice::from_ref(query));
        match phi_hooks::first_batch(resolved, &frames) {
            Ok(phi_hooks::PhiBatchStart::Searched) => {}
            // No batch searched, no alignments: NCBI writes no PSSM file.
            Ok(phi_hooks::PhiBatchStart::Error(_) | phi_hooks::PhiBatchStart::NotSearched) => {
                return true;
            }
            Err(_) => return false,
        }
    }
    split_steps::subjects_fail_set_up(resolved, database, subjects)
}

/// The queries that the call's checks of its PSSM files cover (`PsiblastArgs::pssm_check`).
fn pssm_check_scope(args: &BlastpArgs) -> crate::algorithm::psiblast::pssm::PssmCheckScope {
    args.psiblast_pssm
        .as_ref()
        .map(|options| options.check_scope.clone())
        .unwrap_or_default()
}

fn run_local_formats(
    args: BlastpArgs,
    query_records: &[FastaRecord],
    query_end: &QueryEnd,
    subject_records: &[FastaRecord],
    _query_label: &str,
    subject_label: &str,
    outputs: &mut ReportOutputs<'_>,
) -> Result<()> {
    // The thread count is checked before the inputs are read, as on the command line (`run`).
    crate::utils::threading::validate_threads(args.num_threads)?;
    // The subject range and its record checks come where NCBI reads the subjects (`run`):
    // the messages of each record read, up to a record whose range starts past its end.
    let subject_range = seq_range::parse_optional_range(
        args.subject_loc.as_deref(),
        seq_range::RangeRole::Subject,
    )?;
    for record in
        &subject_records[..seq_range::subjects_read(subject_records, subject_range.as_ref())]
    {
        outputs.diagnostics.write_all(&record.warnings)?;
    }
    let x_whole = (args.lcase_masking && subject_range.is_some()).then(|| {
        let mut records = subject_records.to_vec();
        x_soft_subject::x_keep_whole_letters(&mut records);
        records
    });
    let subjects = match seq_range::cut_subjects(
        x_whole.as_deref().unwrap_or(subject_records),
        subject_range.as_ref(),
    )? {
        Some((cut, placements)) => SubjectSet {
            records: std::borrow::Cow::Owned(cut),
            coded: CodedOnce::of_records(args.lcase_masking),
            placements,
        },
        None => SubjectSet {
            records: std::borrow::Cow::Borrowed(subject_records),
            coded: CodedOnce::of_records(args.lcase_masking),
            placements: seq_range::Placements::default(),
        },
    };
    if subject_records.is_empty() {
        return Err(crate::blastinput::app::empty_subjects_error());
    }
    // `-out` (`run_to_file`) is made where the command line opens it (`run`).
    outputs.open_out()?;
    let mut resolved = resolve_for_formats(&args, outputs)?;
    give_delta_settings(&args, &resolved, None, outputs);
    // What the command line's search sets in the options handle (`open_search_database`).
    note_program_handle_sets(&args, &resolved)?;
    // The taxonomy database of the reports, where the command line asks (`open_search_database`).
    subject_taxonomy(&args, &mut resolved, args.taxdb_setting.as_ref(), outputs);
    let xinclude = xinclude_format(&args, outputs)?;
    // The queries that the check of the run's PSSM files counts (`check_psiblast_pssm_files`).
    let scope = pssm_check_scope(&args);
    let args = resolved;
    if args.app == BlastpApp::Psiblast {
        psiblast_check_subject_letters(subjects.subjects())?;
    }
    // psiblast `-in_pssm` (the library API's `Inputs::pssm`): the query is the PSSM's, whose ids
    // join the scope of the subject records read (`PsiSearch::scope_of_subjects`).
    if let Some(psi) = args.psi_search.clone() {
        let id_scope =
            crate::algorithm::pssm_search::scope_of_subjects(args.parse_deflines, subject_records);
        return search_pssm_query(
            args,
            &psi,
            id_scope.as_ref(),
            &subjects,
            None,
            subject_label,
            outputs,
            xinclude.as_ref(),
        );
    }
    search(
        args,
        query_records,
        query_end.reading(),
        &subjects,
        None,
        subject_label,
        outputs,
        xinclude.as_ref(),
        &scope,
    )
}

// NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:194-199
/// Runs one BLASTP search of the records `query_records` against the database of `args` and
/// writes every requested output format from the same result (the library API's entry; the
/// command line's is `run`). `settings` are the NCBI application settings, which find the
/// database. The steps are `run`'s and `search_cli`'s, in their order; what differs is what they
/// read: the records are read already, and the outputs are the caller's. An archive (outfmt 11)
/// ends as the command line's does (`ReportOutputs::finish_archive`). A later format whose
/// batches' prefetch stops where the call's first format goes on fails with LOSAT's refusal of
/// that stop, which in a call of several formats of the library or LOSAT Web diverges the format
/// (`run_local_database_call`).
/// Outfmt 5 and the formats whose scope holds one query batch are searched apart where a later
/// batch reads a record that meets an earlier batch's (`ReportOutputs::search_spans_apart`).
/// The searches of one run (a library call or a run of LOSAT Web) share their
/// database (`held`, `api::held`): every search of the run reads the database that its first
/// opened.
pub(crate) fn run_local_database(
    args: BlastpArgs,
    query_records: &[FastaRecord],
    query_end: &QueryEnd,
    settings: crate::blastinput::ncbi_environment::ApplicationSettings,
    held: &mut HeldBlastp,
    outputs: &mut ReportOutputs<'_>,
) -> Result<()> {
    // Outfmt 5 and the formats of one batch's scope read the queries apart where a later batch
    // meets an earlier batch's query (line RG-XT item X7-2h V1).
    outputs.search_spans_apart(
        (args, settings),
        |(args, _)| {
            crate::blastinput::query_batch::BatchCount::later_batch_meets_earlier(
                args.app.name(),
                args.parse_deflines && !pssm_query(args),
                query_records,
                crate::report::archive::read::import::ImportRun::query_range_of(
                    args.import.as_ref(),
                    args.query_loc.as_deref(),
                ),
                // The size of the resolved options (deltablast's rounds decide it).
                || {
                    args.resolve_without_files()
                        .and_then(|resolved| resolved.query_batch_size())
                        .map(crate::blastinput::query_batch::LoopBatchSizes::Fixed)
                },
            )
        },
        |(args, _)| args.later_search(),
        |(args, settings), outputs| {
            run_local_database_call(args, query_records, query_end, settings, held, outputs)
        },
    )
}

/// [`run_local_database`] of the call's formats together. A later format whose batches prefetch
/// by the other answer and stop where the call's first format goes on fails with LOSAT's refusal
/// of that stop (`report_prep::other_stop_error`); in a call of several formats of the library
/// or LOSAT Web the refusal diverges the format, and its run alone gives its error
/// (`ReportOutputs::search_formats_alone`, line RG-XT X7-2h unit U1b: the one owner of a format's
/// run alone, which took over `alone_stop_errors`). The call's arguments are not copied for it
/// (PLAN_X72H rule 4).
fn run_local_database_call(
    mut args: BlastpArgs,
    query_records: &[FastaRecord],
    query_end: &QueryEnd,
    settings: crate::blastinput::ncbi_environment::ApplicationSettings,
    held: &mut HeldBlastp,
    outputs: &mut ReportOutputs<'_>,
) -> Result<()> {
    // The warnings of an imported strategy, as the command line's import posts them before its run.
    crate::report::archive::read::import::ImportRun::post_warnings(
        args.import.as_ref(),
        &mut *outputs.diagnostics,
    )?;
    // NCBI's options factory checks the task first (`TaskParser::check`); the command line's
    // parser has checked it, a caller of `run_local` has not.
    super::args::BLASTP_TASK.check(&mut args.task)?;
    report_formats(&args, outputs)?;
    let archive_requested = outputs
        .formats
        .iter()
        .any(|format| blastp_is_archive(format.outfmt));
    // The archive shares the options handle of the run's search strategy (LOSAT Web's
    // `-export_search_strategy`, `web_adapter::give_strategy`), as on the command line (`run`).
    args.archive = super::archive::handle_for(
        &args,
        archive_requested,
        &crate::report::archive::strategy::options_of(args.strategy.as_ref()),
    )
    .map(|handle| outputs.with_archive_outfmt(handle));
    crate::utils::threading::validate_threads(args.num_threads)?;
    let archive = args.archive.clone();
    let strategy = args.strategy.clone();
    let no_query = query_records.is_empty() && query_end.is_input() && !pssm_query(&args);
    outputs.run_records(
        args,
        strategy.as_ref(),
        archive.as_ref(),
        no_query,
        |mut args, outputs| {
            search_database(
                &mut args,
                query_records,
                query_end,
                &settings,
                &mut *held,
                outputs,
            )
        },
    )
}

/// The taxid or seqid list of `-db` as the handler of the database arguments reads it
/// (`DbFilterArgs::resolve`), once per opening of the database of the run `held`
/// (`HeldDatabase::list`), its writes written to `diagnostics` as the run's diagnostics handler
/// writes them (`RunDiagnostics` of the run's archive) and kept with their kinds in `args` for
/// psiblast's second `SetOptions`, which runs that handler again (`BlastpArgs::db_handler_writes`).
fn resolve_db_list(
    args: &mut BlastpArgs,
    settings: &crate::blastinput::ncbi_environment::ApplicationSettings,
    held: &mut HeldBlastp,
    diagnostics: &mut dyn Write,
) -> Result<Option<crate::seqdb::DbList>> {
    let list = held.list(
        args.database_name().as_deref(),
        diagnostics,
        args.archive.as_ref(),
        |writes| {
            args.db_filter
                .resolve(settings, args.app.ncbi_name(), writes)
        },
    )?;
    args.db_handler_writes = held.list_writes();
    Ok(list)
}

/// `run_local_database` from the taxid or seqid list on, of the call's arguments `args`, which it
/// leaves to the call (`run_local_database_call`).
fn search_database(
    args: &mut BlastpArgs,
    query_records: &[FastaRecord],
    query_end: &QueryEnd,
    settings: &crate::blastinput::ncbi_environment::ApplicationSettings,
    held: &mut HeldBlastp,
    outputs: &mut ReportOutputs<'_>,
) -> Result<()> {
    // The handler of the database arguments reads the list before the other handlers (`run`).
    let list = resolve_db_list(args, settings, &mut *held, &mut *outputs.diagnostics)?;
    // `-out` (`run_to_file`) is made where the command line opens it (`run`).
    outputs.open_out()?;
    args.matrix_search = Some(settings.matrix_search.clone());
    let args: &BlastpArgs = args;
    let mut resolved = resolve_for_formats(args, outputs)?;
    before_database(args, &mut resolved, settings, outputs)?;
    let database = open_search_database(
        args,
        &mut resolved,
        list.as_ref(),
        settings,
        outputs,
        args.archive.as_ref(),
        &mut *held,
    )?
    .ok_or_else(crate::blastinput::app::missing_subject_error)?;
    after_database(&mut resolved, Some(&database));
    // The call's later searches read the database (`api::held`).
    held.search_opened(database, |database| {
        search_opened_database(args, resolved, database, query_records, query_end, outputs)
    })
}

/// `search_database` from the opened database `database` on.
fn search_opened_database(
    args: &BlastpArgs,
    resolved: ResolvedBlastpArgs,
    database: &database::BlastpDatabase,
    query_records: &[FastaRecord],
    query_end: &QueryEnd,
    outputs: &mut ReportOutputs<'_>,
) -> Result<()> {
    let xinclude = xinclude_format(args, outputs)?;
    let no_subjects = SubjectSet::none();
    // psiblast `-in_pssm` (the library API's `Inputs::pssm_database`): the query is the PSSM's. No
    // subject record holds an id (the database's sequences are checked against the query's,
    // `query_batch::QueryScopes`).
    if let Some(psi) = resolved.psi_search.clone() {
        return search_pssm_query(
            resolved,
            &psi,
            None,
            &no_subjects,
            Some(database),
            "",
            outputs,
            xinclude.as_ref(),
        );
    }
    // The queries that the check of the run's PSSM files counts (`check_psiblast_pssm_files`).
    let scope = pssm_check_scope(args);
    search(
        resolved,
        query_records,
        query_end.reading(),
        &no_subjects,
        Some(database),
        "",
        outputs,
        xinclude.as_ref(),
        &scope,
    )
}

/// The first requested format that is an XInclude format (13 or 14) without a file
/// (`ReportOutputs::xinclude_choice`), which `make_formatter` refuses where the command line
/// refuses its `-outfmt` (after `Query is Empty!` and the subjects without letters).
fn xinclude_format(
    args: &BlastpArgs,
    outputs: &ReportOutputs<'_>,
) -> Result<Option<crate::blastinput::app::FormatChoice>> {
    outputs.xinclude_choice(args.out.as_deref())
}

/// LOSAT's rejection of a protein subject title of punctuation that NCBI's
/// `x_CleanAndCompress` reads past the end of in the outfmt 0 titles of the subjects that
/// the report shows (NCBI BLAST+ 2.17.0 crashes there). The approved exception 2 of
/// PD-LOSAT-NCBI-DEFECTS covers the nucleotide subjects of BLASTN, TBLASTX and TBLASTN
/// only (DW-17), so LOSAT's BLASTP keeps the rejection.
///
/// NCBI reference (598d8ae6): c++/src/objmgr/util/create_defline.cpp:4092-4095
pub(crate) fn check_shown_subject_titles(
    shown: impl IntoIterator<Item = usize>,
    subject_records: &[FastaRecord],
) -> Result<()> {
    for index in shown {
        let title = &subject_records[index].title;
        let reads_past_end = [false, true].into_iter().any(|leave_prefix| {
            crate::report::defline::generate_defline(title, true, leave_prefix)
                .is_ok_and(|defline| defline.reads_past_end)
        });
        if reads_past_end {
            bail!(
                concat!(
                    "subject record {} has a title ",
                    crate::report::defline::punctuation_title!(
                        "NCBI BLAST+ 2.17.0 crashes in outfmt 0"
                    ),
                    "; this is not supported by LOSAT's BLASTP"
                ),
                index + 1
            );
        }
    }
    Ok(())
}

/// The titles that a pairwise report (`pairwise`) shows, the subjects of the final lists
/// (`shown`), checked where the subjects are a database's (`ListedTitles::check_shown_titles`,
/// which takes the subjects whose load throws from the view's `hit_loads`, then
/// `ListedTitles::refuse_described_lines` of the subjects of the final hit lists whose
/// description lines the report prints, `report_prep::described_in`: the first review of line
/// RG-KB item 12) or a FASTA set's (`check_shown_subject_titles`, then the same refusals of the
/// description lines of the records whose ids `-parse_deflines` read, the view's
/// `listed_parsed`: the second review, N2). `rows_of` is `run_call`'s closure of the rows of a
/// range of queries.
fn check_pairwise_shown_titles(
    view: &report_write::ReportView<'_>,
    pairwise: crate::report::pairwise::PairwiseView,
    rows_of: &impl Fn(std::ops::Range<usize>) -> Result<Vec<PairwiseHit>>,
    shown: &std::collections::BTreeSet<usize>,
) -> Result<()> {
    let described = report_prep::described_in(
        pairwise,
        view.args,
        view.pairwise_hits,
        rows_of,
        view.listed_parsed,
        view.psi_found_before,
    );
    match view.listed_titles {
        Some(titles) => {
            // The subjects that a report of the run shows (`RankReads::shows` of the format's
            // throw answer, `ReportView::rank_reads`; line RG-XT item X7-2h-U12, U10G's KNOWN 1 in
            // BLASTP and psiblast, rows `db.runend.bp.src.0`, `db.runend.ps.src.0`): not one that
            // only its batch's Seq-aligns read, nor one of a batch that the run does not reach.
            let reads = view.rank_reads;
            let shows = |rank: &usize| {
                reads.is_none_or(|reads| reads.get(*rank).is_none_or(|read| read.shows()))
            };
            titles.check_shown_titles(
                view.database.expect("listed titles are a database's"),
                shown.iter().copied().filter(shows),
                view.hit_loads,
            )?;
            titles.refuse_described_lines(view.hit_lists, view.hit_loads, described)
        }
        None => {
            check_shown_subject_titles(shown.iter().copied(), view.subject_records)?;
            if view.listed_parsed.is_empty() {
                return Ok(());
            }
            crate::algorithm::common::database::refuse_described_records(
                view.hit_lists.len(),
                |query| match &view.hit_lists[query] {
                    Some(hit_list) => hit_list
                        .hsplist_array
                        .iter()
                        .take(hit_list.hsplist_count)
                        .filter_map(|hsp_list| hsp_list.hsps.first().map(|hsp| hsp.s_idx))
                        .collect(),
                    None => Vec::new(),
                },
                described,
                view.listed_parsed,
                true,
                view.args.program_name(),
            )
        }
    }
}

/// The rows of a range of queries, of a record set (`run_call`'s closures).
type RowsOf<'r> = dyn Fn(std::ops::Range<usize>) -> Result<Vec<PairwiseHit>> + 'r;

/// LOSAT's refusal of the titles (`check_pairwise_shown_titles`) of the subjects that a pairwise
/// report shows, those of the final lists of `view` (the rows' subjects).
fn check_shown_in_pairwise(
    view: &report_write::ReportView<'_>,
    pairwise: crate::report::pairwise::PairwiseView,
    rows_of: &RowsOf<'_>,
) -> Result<()> {
    let shown: std::collections::BTreeSet<usize> = (view.hit_lists.iter().flatten())
        .flat_map(|hit_list| hit_list.hsplist_array.iter().take(hit_list.hsplist_count))
        .flat_map(|hsp_list| &hsp_list.hsps)
        .map(|hsp| hsp.s_idx as usize)
        .collect();
    check_pairwise_shown_titles(view, pairwise, &rows_of, &shown)
}

/// The subjects of a search as it searches them (each cut to its `-subject_loc` interval)
/// and where each lies in its record.
struct SubjectSet<'a> {
    /// Their names; those that the command line read hold no searched letters
    /// (`coded_subjects::read_coded_subjects`).
    records: std::borrow::Cow<'a, [FastaRecord]>,
    /// Their letters, as every part of the search reads them (`SubjectSet::subjects`).
    coded: CodedOnce,
    placements: seq_range::Placements,
}

impl SubjectSet<'_> {
    /// The set of a `-db` search.
    fn none() -> Self {
        Self {
            records: std::borrow::Cow::Borrowed(&[]),
            coded: CodedOnce::default(),
            placements: seq_range::Placements::default(),
        }
    }

    fn subjects(&self) -> FastaSubjects<'_> {
        FastaSubjects::new(&self.records, &self.coded)
    }
}

/// What a search reads its subjects from: a FASTA subject set (`-subject`; its records' names and
/// coded letters are kept for the whole search), or a database (`-db`; read in
/// blocks, and only the sequences of the hit lists are kept, `database`).
#[derive(Clone, Copy)]
enum BlastpSubjectSource<'a> {
    Fasta(FastaSubjects<'a>),
    Database(&'a database::BlastpDatabase),
}

impl<'a> BlastpSubjectSource<'a> {
    /// The records of a FASTA subject set; none for a database.
    fn fasta_records(self) -> &'a [FastaRecord] {
        match self {
            Self::Fasta(subjects) => subjects.records(),
            Self::Database(_) => &[],
        }
    }

    /// The subjects of a FASTA subject set.
    fn fasta(self) -> Option<FastaSubjects<'a>> {
        match self {
            Self::Fasta(subjects) => Some(subjects),
            Self::Database(_) => None,
        }
    }

    fn database(self) -> Option<&'a database::BlastpDatabase> {
        match self {
            Self::Fasta(_) => None,
            Self::Database(database) => Some(database),
        }
    }

    // NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_gapalign.h:53-54
    /// A subject longer than `MAX_DBSEQ_LEN`, which NCBI searches in overlapping parts: the first
    /// such record of a subject set, or a database's longest sequence, described as the refusal
    /// names it (`too_long_subject_refusal`) with its length.
    fn longest_split(self) -> Option<(String, usize)> {
        match self {
            Self::Fasta(subjects) => (subjects.lengths().enumerate())
                .find(|&(_, length)| length > crate::core::subject_split::MAX_DBSEQ_LEN)
                .map(|(index, length)| (format!("subject sequence {}", index + 1), length)),
            Self::Database(database) => {
                let db = database.seqdb();
                // A volume whose longest length lies past NCBI's mapping of its index file
                // (`SeqDb::max_length`) has its offset arrays past it too: none of its sequences
                // is searched (their reads are refused), so the other volumes' longest decides
                // (as `SeqDb::max_length`, an `int` per volume). NCBI BLAST+ 2.17.0 `-ungapped`
                // on such a volume of one page writes what it writes for one whose arrays alone
                // pass the page (line RG item T8t).
                let longest = db.max_length().unwrap_or_else(|_| {
                    db.volumes()
                        .iter()
                        .filter_map(|volume| volume.index().max_length().ok())
                        .fold(0, |max, longest| max.max(longest as i32)) as u64
                }) as usize;
                (longest > crate::core::subject_split::MAX_DBSEQ_LEN)
                    .then(|| ("a database sequence".to_string(), longest))
            }
        }
    }

    /// The number of sequences and of letters that the `Database:` lines of the reports
    /// show: the real totals, also with `-dbsize`, as NCBI's `Int8` (`PairwiseDatabase`).
    fn shown_totals(self) -> (i64, i64) {
        match self {
            Self::Fasta(subjects) => (
                subjects.records().len() as i64,
                subjects.lengths().map(|length| length as i64).sum(),
            ),
            Self::Database(database) => {
                let shown = database.pairwise_database();
                (shown.num_sequences, shown.total_letters)
            }
        }
    }
}

/// One subject as the search kernel reads it: the residues in NCBIstdaa with the
/// sentinel byte before and after them (`EncodedProtein::aa_seq`, or the bytes of a
/// database block), and their number. Every byte is an NCBIstdaa code (below 28), as its
/// producer made sure: the encoder of a FASTA subject (`CodedSubjects`), the check of a database block
/// (`database::prepare_search_block`, which refuses a block with another byte), or a copy of
/// the letters of either; the kernel does not check them again
/// (`x_ungapped_sent::XSentSubject::of_residues`).
#[derive(Clone, Copy)]
struct BlastpSubjectRef<'a> {
    aa_seq: &'a [u8],
    aa_len: usize,
}

impl<'a> BlastpSubjectRef<'a> {
    fn of(subject: &'a EncodedProtein) -> Self {
        Self {
            aa_seq: &subject.aa_seq,
            aa_len: subject.aa_len,
        }
    }
}

/// The ranges of a search as the search and the report use them: the query input (every
/// record read, and where each searched query lies in its record) and where each
/// subject's searched letters lie in its record.
struct BlastpRanges<'a> {
    input_records: &'a [FastaRecord],
    query_input: &'a seq_range::QueryInput,
    subject_placements: &'a seq_range::Placements,
    /// The pairs of the call's queries and `-subject`'s records whose Seq-aligns `-subject_loc`'s
    /// remap keeps at the searched coordinates (`Placements::remap_offset`, line WUX item
    /// D-59-3): made by the call's reports (`prefetch_call`, `subject_kept_of`) from its queries
    /// and subjects, empty where a call is built.
    subject_kept: &'a seq_range::KeptSearched,
    // EXPERIMENT (LOSAT_X_BPQBLOCK): the input position of the first query of a block (0 for a
    // search of every query), added to `query_input`'s positions where a query is named; and
    // psiblast's rounds of one query (`psi_round::run_queries`): its input position.
    x_ordinal_base: usize,
    /// The index among the run's searched queries of the call's first query: where the search
    /// strategy's requests of the call's batches start (`CallRequests`). It is the input position
    /// of `x_ordinal_base` unless `-query_loc` skips records before the call's queries (a range
    /// that starts past the end of its record: psiblast's rounds of a query after such a record).
    searched_base: usize,
    // NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:236-240
    // NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:364-369
    // NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:487-501
    /// deltablast's round 1, whose calls are the batch's queries' (`psi_round`'s `DeltaCall`):
    /// the input position of the batch's first query. NCBI's one prefetch of the round's results
    /// (with one round, and in `DoPsiBlastIterations` with `-num_iterations 0`, whose batch keeps
    /// several queries; other round counts have batches of one query) loads every query's
    /// subjects into the batch's one scope before the first report, so the calls number their
    /// loads in the run's record by the batch, not by their query (`batch_base`); `None` for
    /// every other call.
    shared_batch: Option<usize>,
    /// A query chunk's search (`search_split_query_batches`): the options' search space of each
    /// context of the chunk's whole batch, which NCBI sets as the chunk's options
    /// (`SplitQuery_SetEffectiveSearchSpace`: 0 for a context that is not valid, unless
    /// `-searchsp` gives it) and the chunk reads by its own context index
    /// (`split_option_space`); `None` for every other search.
    split_search_spaces: Option<&'a [i64]>,
}

impl<'a> BlastpRanges<'a> {
    /// The ranges of the queries `input_records` (`query_input`) of a search's call that starts at
    /// its query `base`, searched against `-subject`'s records at `subject_placements` (or a
    /// database's): one call of its own (no shared batch, no split search spaces), whose kept
    /// pairs its report call makes (`prefetch_call`, line WUX item D-59-3).
    fn searched(
        input_records: &'a [FastaRecord],
        query_input: &'a seq_range::QueryInput,
        subject_placements: &'a seq_range::Placements,
        base: usize,
    ) -> Self {
        Self {
            input_records,
            query_input,
            subject_placements,
            subject_kept: seq_range::KeptSearched::none(),
            x_ordinal_base: base,
            shared_batch: None,
            searched_base: base,
            split_search_spaces: None,
        }
    }
    /// The number of the query batch of the call's first query in the run's record of NCBI's
    /// scopes (`BatchPrefetch::report_read`, `TaxdbRun::note_loaded`): `shared_batch`, else
    /// `x_ordinal_base`.
    fn batch_base(&self) -> usize {
        self.shared_batch.unwrap_or(self.x_ordinal_base)
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_setup.c:676-697
/// The option space that a query chunk's context `context_index` reads of its batch's
/// (`BlastpRanges::split_search_spaces`, one per batch query): the batch's space of the same
/// index, the one space of a batch of one query, or the user's `-searchsp` (`options_searchsp`,
/// which `SplitQuery_SetEffectiveSearchSpace` leaves in the options).
fn split_option_space(batch: &[i64], context_index: usize, options_searchsp: i64) -> i64 {
    if options_searchsp != 0 {
        return options_searchsp;
    }
    match batch {
        [one] => *one,
        _ => batch[context_index],
    }
}

/// Each requested format as NCBI parses `-outfmt` before its option handlers run, and LOSAT's
/// rejection of a format that its BLASTP does not write (`ReportOutputs::early_choices`): the
/// command line's checks before it opens `-out` (`run`). The formatting handler's come after
/// (`resolve_for_formats`), and so does the error of a value left to it with a search strategy
/// file.
fn report_formats(args: &BlastpArgs, outputs: &ReportOutputs<'_>) -> Result<()> {
    outputs
        .early_choices(
            crate::blastinput::app::Program::Blastp,
            args.out.as_deref(),
            args.export_search_strategy.is_some() || args.import.is_some(),
        )
        .map(drop)
}

// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:2894-2978
fn resolve_for_formats(
    args: &BlastpArgs,
    outputs: &mut ReportOutputs<'_>,
) -> Result<ResolvedBlastpArgs> {
    // Each format is checked as the CLI checks its single `-outfmt`; NCBI's warnings of the
    // option handlers are written once, for the first format, and the formatting handler's of
    // the archive alone are saved in the archive (`HandlerLines`): the first format's check reads
    // the run's format numbers. `report_formats` read every format before, so none fails here.
    let choices: Vec<crate::blastinput::app::EarlyFormat> = outputs
        .formats
        .iter()
        .map(|format| {
            crate::blastinput::app::early_format_choice(
                format.outfmt,
                args.export_search_strategy.is_some(),
            )
        })
        .collect::<Result<_>>()?;
    let run_numbers: Vec<i32> = choices
        .iter()
        .filter_map(crate::blastinput::app::EarlyFormat::number)
        .collect();
    let mut resolved_formats = Vec::with_capacity(outputs.formats.len());
    // The PSSM query as the first format read it, kept for the later formats where the call has
    // them (`BlastpArgs::resolve_later_format`): the run alone reads the file and posts its
    // reader's messages once. The last format takes the kept read, the others a copy of it.
    let mut first_read = None;
    let later_formats = outputs.formats.len() > 1;
    for (index, (format, choice)) in outputs.formats.iter().zip(&choices).enumerate() {
        let mut requested = args.clone();
        requested.outfmt = crate::utils::os_bytes::os_string_from_bytes(format.outfmt.to_vec());
        let program = crate::blastinput::app::Program::Blastp;
        let out = format.side_out(args.out.as_deref());
        // A format without a report: NCBI's formatting handler refuses SAM, AIRR and FASTA here;
        // the XInclude formats without a file come after `Query is Empty!`, in `make_formatter`
        // (`xinclude_format`). A value left to the formatting handler
        // (`app::EarlyFormat::Deferred`) fails in `check_options`, after the query options.
        if let Some(choice) = choice.parsed() {
            if crate::blastinput::app::report_format(choice, program, out)?.is_none() {
                crate::blastinput::app::formatting_handler_check(choice, program)?;
            }
        }
        // The options handlers of every format (`check_options`, also through `resolve`) make
        // the formatting handler's checks, the custom delimiter's among them.
        resolved_formats.push(if index == 0 {
            requested.check_options_for_formats(
                &run_numbers,
                &mut *outputs.diagnostics,
                later_formats.then_some(&mut first_read),
            )?
        } else {
            requested.resolve_later_format(&mut first_read, index + 1 == outputs.formats.len())?
        });
    }
    // The numbers of descriptions and alignments belong to the format (only the pairwise
    // format reads them); the hit list size is the search's and must be one.
    let counts: Vec<crate::blastinput::report_counts::ReportCounts> = resolved_formats
        .iter()
        .map(|resolved| crate::blastinput::report_counts::ReportCounts {
            hitlist_size: resolved.max_target_seqs,
            num_descriptions: resolved.num_descriptions,
            num_alignments: resolved.num_alignments,
        })
        .collect();
    let numbers: Vec<i32> = outputs
        .formats
        .iter()
        .map(|format| {
            crate::blastinput::app::parse_formatting_string(format.outfmt).map(|c| c.number)
        })
        .collect::<Result<_>>()?;
    let shared = crate::blastinput::report_counts::common_report_counts(&numbers, &counts)?;
    // The hit lists are cut once for every report of the search (`report_prep::report_values`),
    // so its formats' cuts must be one (`BlastpApp::search_cuts`: the archive after a format that
    // cuts a copy after the round's PSSM reads the lists that the search keeps before the cut,
    // under the rule of `BlastpArgs::archive_joins`): the library searches formats of other cuts
    // apart (`api::run::search_groups`).
    let cuts = args.app.search_cuts(&numbers, || args.archive_joins());
    if cuts.iter().any(|&cut| cut != cuts[0]) {
        bail!(
            "output formats that cut the hit lists differently in one search (outfmt 11 and 18 keep the search's lists, psiblast's outfmt 5 and 13 to 16 cut them before each round's PSSM) are not supported by LOSAT's {}; request them in separate runs",
            args.app.name()
        );
    }
    let search_options = |resolved: &ResolvedBlastpArgs| {
        let mut options = resolved.clone();
        options.outfmt.clear();
        options.num_descriptions = 0;
        options.num_alignments = 0;
        // The `-html` links belong to the format as well: only the reports of outfmt 0 to 4 read
        // them (`blastinput::app::html_links`), so a run of outfmt 0 and 6 has them for 0 alone.
        options.html = None;
        // The archive's own handler lines of a `-phi_pattern` search with rounds belong to the
        // run's formats (the first format's check alone reads them, `HandlerLines::saved`); the
        // lines written (`shown`) stay compared.
        if let Some(rounds) = options.phi_rounds.as_mut() {
            std::sync::Arc::make_mut(rounds).handler.saved = None;
        }
        format!("{options:?}")
    };
    let mut resolved_formats = resolved_formats.into_iter();
    let mut first = resolved_formats
        .next()
        .ok_or_else(|| anyhow::anyhow!("no output format was requested"))?;
    let first_options = search_options(&first);
    for resolved in resolved_formats {
        if search_options(&resolved) != first_options {
            bail!("the requested output formats resolve to different search options");
        }
        // The run's `-html` links are those of the format that reads them (outfmt 0 to 4, in
        // any place among the formats).
        first.html = first.html.or(resolved.html);
    }
    first.num_descriptions = shared.num_descriptions;
    first.num_alignments = shared.num_alignments;
    // How the archives share the search of the call's first format where it makes a PSSM of its
    // subjects: checked at each round's boundary or stopped before the search, whatever their
    // refusal (`BlastpArgs::archive_share`).
    first.archive_share = args.archive_share(&numbers);
    Ok(first)
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_aux_priv.cpp:173-183
// NCBI reference (598d8ae6): c++/src/algo/blast/api/prelim_stage.cpp:310-314
// NCBI reference (598d8ae6): c++/src/algo/blast/api/prelim_stage.cpp:277-289
// NCBI reference (598d8ae6): c++/src/algo/blast/api/psiblast_impl.cpp:131-137
/// psiblast's batches up to the first query whose Karlin-Altschul parameters cannot be computed:
/// blastp's `CLocalBlast` does not search such a batch (`CheckInternalData`, local_blast.cpp:
/// 177-180), but psiblast runs its preliminary search, which fails with `BLAST engine error:
/// Could not calculate ungapped Karlin-Altschul parameters ...` (exit 3) after the reports of the
/// queries before and the reader's messages of the batch. A query long enough to be split into
/// chunks (`split_protein_batch`) takes the split search instead, which ignores the chunks' error,
/// and NCBI's psiblast crashes in the traceback (exit 139; 2.17.0, 20,000 X letters at the default
/// CHUNK_SIZE): LOSAT rejects it. NCBI's psiblast also crashes, after the prolog, on such a PSSM
/// query (`-in_pssm`, which is never split): LOSAT rejects that too. Each batch of `batches` holds
/// one query
/// (`read_psiblast_query_batches`); its validity is that of the search's contexts (the query with
/// its SEG masks, or its letters with `-soft_masking true`: `blastp_query_frames`), and for a PSSM
/// query also that of `kbp_psi`, which a negative ungapped value of its file makes invalid (NCBI
/// 2.17.0: the same error, exit 3; line PS DECISIONS 30).
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_parameters.c:183-184
/// Before that, the setup of the first batch's search reads the length of the database's first
/// sequence when the database has no letters: a database without sequences has none, and
/// psiblast stops with `BLAST Database error: OID not found` (exit 2), after the prolog, whatever
/// its query (NCBI 2.17.0 with `tk.faa` and an all-X query; probes `n.ps.empty.*` of the PS5c review;
/// blastp's `CLocalBlast` fails earlier, `run_call`; line PS DECISIONS 30).
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_setup.c:932-936
/// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbimpl.cpp:425
/// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.hpp:199-201
/// A database whose sequence file cannot be opened fails the first read of the preliminary
/// search of a valid query in the same way: psiblast's `CBlastPrelimSearch` runs without
/// `CLocalBlast`, whose catch makes it `Database memory map file error` for blastp
/// (local_blast.cpp:229-252, cited at `seqdb::SeqDbError`), so the reader's own text reaches
/// the application (`BLAST Database error: Error: File (<path>.psq) not found.`, exit 2, after
/// the prolog; NCBI 2.17.0, probe `y.g.ps.tk.nopsq.0` of the PS5c review; line PS DECISIONS 31).
///
/// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbfile.cpp:123-129
/// LOSAT's refusal of a PSSM search whose query letters give no Karlin-Altschul parameters
/// (`kbp_std`): NCBI's psiblast crashes where `PsiBlastSetupScoreBlock` reads the `kbp_psi` block
/// that `Blast_ScoreBlkKbpUngappedCalc` did not make (2.17.0, exit 139): a PSSM query
/// (`psiblast_stop_at_invalid_query`), and a later round whose masks leave no letter
/// (`psi_round::run_queries`; deltablast's later rounds are psiblast's searches, `CPsiBlast`,
/// deltablast_app.cpp:486-530). `app` names the program.
fn invalid_pssm_query_refusal(app: BlastpApp) -> anyhow::Error {
    anyhow::anyhow!(
        "a PSSM query whose letters give no Karlin-Altschul parameters (with which NCBI BLAST+'s {} crashes) is not supported by LOSAT's {}",
        app.ncbi_name(),
        app.name()
    )
}

fn psiblast_stop_at_invalid_query(
    args: &ResolvedBlastpArgs,
    (input_records, query_input): (&[FastaRecord], &seq_range::QueryInput),
    searched_queries: &[FastaRecord],
    database: Option<&database::BlastpDatabase>,
    mut batches: crate::blastinput::query_batch::QueryBatches,
) -> crate::blastinput::query_batch::QueryBatches {
    // The PSSM search's own stops (`PsiSearch::stop_before_search`: NCBI's check of the PSSM, its
    // scores, the query's set-up, blast_aux_priv.cpp:149-151) come before the score block whose
    // Karlin-Altschul parameters and the database read that this function checks
    // (`psiblast_stop_at_pssm_query` makes them; a query of invalid residues only has no valid
    // context here, M4a-1c E probe `old_ps_lower_ncbieaa.ps.strat`).
    if args.psi_search.as_deref().is_some_and(|psi| {
        psi.stop_before_search(args.strategy.is_some(), database.is_some())
            .is_some()
    }) {
        return batches;
    }
    let frames: Vec<Vec<QueryFrame>> = batches
        .starts
        .iter()
        .flat_map(|&(_, query)| {
            blastp_query_frames(args, std::slice::from_ref(&searched_queries[query]))
        })
        .collect();
    let contexts = pssm_hooks::psi_contexts(args, &frames);
    // `kbp_psi` of a PSSM query, valid as `s_BlastKarlinBlkIsValid` holds it
    // (`PsiSearch::ungapped_karlin_valid`).
    let kbp_psi_valid = |context: &QueryContext| {
        args.psi_search
            .as_deref()
            .is_none_or(|psi| psi.ungapped_karlin_valid(&context.karlin_params))
    };
    // The first read of the database (`PsiSearchReadFailure`, PSI-TBLASTN's too): no OID, or a
    // sequence file that cannot be opened.
    use crate::algorithm::common::database::PsiSearchReadFailure;
    let read_failure = database.and_then(|database| PsiSearchReadFailure::of(database.seqdb()));
    // NCBI's order (`PsiSearchReadFailure::precedes_setup_checks`): the empty database before the
    // PSSM's Karlin-Altschul check, for a query with a valid context (the PSSM query whose letters
    // give no Karlin-Altschul parameters crashes NCBI before, below); a sequence file that cannot
    // be opened stops the first batch when its query and `kbp_psi` are valid (the first read of the
    // preliminary search; volumes in the order NCBI reads them).
    // deltablast's first batch stops at its domain search before (`delta_hooks`) where its query's
    // context is not valid. PHI-BLAST's first batch reads where the second `SetOptions`
    // (`PhiRounds::later`), the pattern and its table let it (`phi_hooks::first_batch`). A batch
    // that fails before the read is the search's call to report (`split_steps::first_batch_setup`).
    let mut read_stop = match (&read_failure, contexts.first()) {
        (Some(failure), Some(context)) => {
            let precedes = failure.precedes_setup_checks();
            let searched = if args.phi.is_some() {
                let batch = batches.searched_span(batches.starts[0].1);
                let frames = blastp_query_frames(args, &searched_queries[batch]);
                let rounds = args.phi_rounds.as_deref();
                rounds.is_none_or(|rounds| rounds.later.is_ok())
                    && matches!(
                        phi_hooks::first_batch(args, &frames),
                        Ok(phi_hooks::PhiBatchStart::Searched)
                    )
            } else if precedes {
                (args.psi_search.is_none() && args.delta.is_none()) || context.is_valid
            } else {
                context.is_valid && kbp_psi_valid(context)
            };
            searched && (precedes || split_steps::setup_checks(args, database, &[], true).is_ok())
        }
        _ => false,
    };
    // A query that NCBI splits meets its chunks' stops before the read, and the read where a chunk
    // gets to it; one whose chunks have no valid context reads nothing, and the next valid query
    // reads (`split_steps::split_query_reads`; NCBI 2.17.0 probe `p4_epF` of line RG item X-bpgap).
    let (mut read_at, mut split_stop) = (0, None);
    if let Some(failure) = read_failure.as_ref().filter(|_| read_stop) {
        let class = match failure.precedes_setup_checks() {
            true => crate::algorithm::blastp::protein_query_split::ReadFails::Setup,
            false => crate::algorithm::blastp::protein_query_split::ReadFails::Search,
        };
        loop {
            let query = batches.starts[read_at].1;
            let whole = (
                input_records[query_input.ordinal(query)].seq(),
                query_input.placements.offset(query),
            );
            match split_steps::split_query_reads(args, &searched_queries[query], whole, class) {
                Some(Err(stop)) => split_stop = Some(stop),
                Some(Ok(false)) => {
                    read_at += 1;
                    read_stop = contexts
                        .get(read_at)
                        .is_some_and(|context| context.is_valid && kbp_psi_valid(context));
                    if read_stop {
                        continue;
                    }
                }
                None | Some(Ok(true)) => {}
            }
            break;
        }
    }
    // PHI-BLAST's score block is the pattern table's (`s_PHIScoreBlkFill`, blast_setup.c:504-506):
    // no query's letters are checked, and a query without letters to search has no occurrence
    // (`phi_hooks::phi_start`).
    let first_stop = if read_stop {
        Some(read_at)
    } else if args.delta.is_some() {
        None
    } else {
        contexts.iter().position(|context| {
            (!context.is_valid && args.phi.is_none()) || !kbp_psi_valid(context)
        })
    };
    let Some(batch) = first_stop else {
        return batches;
    };
    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbimpl.cpp:300-313
    // The search's read of a sequence file that cannot be opened follows its first request of
    // OIDs, which builds the OID list (`SeqDb::set_up_search_oid_list`; the stop's writer puts the
    // alias files' lines before its error); the setup's read of OID 0 and a chunk's stop come
    // before the request (probes of line DBID dlz-alias-sl).
    let search_read = read_stop
        && split_stop.is_none()
        && read_failure
            .as_ref()
            .is_some_and(|failure| !failure.precedes_setup_checks());
    if let (true, Some(database)) = (search_read, database) {
        database.seqdb().set_up_search_oid_list();
    }
    let (input_start, searched_start) = batches.starts[batch];
    let span = batches.searched_span(searched_start);
    let query_length = searched_queries[searched_start].seq().len();
    let error = match protein_query_split_sizes(10000) {
        _ if split_stop.is_some() => split_stop.expect("the chunks' stop"),
        // PHI-BLAST's first round is `CLocalBlast`'s (psiblast_app.cpp:251-255), the others
        // `CPsiBlast`'s.
        _ if read_stop && args.phi.is_some() => read_failure
            .expect("the first read's failure")
            .local_blast_error(args.program_name()),
        _ if read_stop => read_failure
            .expect("the first read's failure")
            .error(args.program_name()),
        // A PSSM query (`-in_pssm`, never split: `search_split_query_batches`) whose letters give no
        // Karlin-Altschul parameters: NCBI's psiblast crashes (2.17.0, exit 139) where
        // `PsiBlastSetupScoreBlock` reads the `kbp_psi` block that `Blast_ScoreBlkKbpUngappedCalc`
        // did not make (psiblast_aux_priv.cpp:89-107, blast_stat.c:2783-2799).
        Ok(_) if args.psi_search.is_some() && !contexts[batch].is_valid => {
            invalid_pssm_query_refusal(args.app)
        }
        // Its letters give them, but the file's ungapped values make `kbp_psi` invalid.
        Ok(_) if args.psi_search.is_some() => crate::blastinput::app::engine_error(
            crate::report::query_warnings::INVALID_QUERY_MESSAGE,
        ),
        Ok(sizes)
            if crate::algorithm::blastp::protein_query_split::split_protein_batch(
                &[query_length],
                sizes,
            )
            .is_none() =>
        {
            crate::blastinput::app::engine_error(
                crate::report::query_warnings::INVALID_QUERY_MESSAGE,
            )
        }
        Ok(_) => anyhow::anyhow!(
            "a query whose Karlin-Altschul parameters cannot be computed and that is split into chunks (with which NCBI BLAST+'s psiblast crashes) is not supported by LOSAT's PSIBLAST"
        ),
        Err(error) => error,
    };
    let warnings = std::mem::take(&mut batches.warnings[searched_start]);
    batches.starts.truncate(batch);
    batches.input_done = input_start;
    batches.searched_done = searched_start;
    // NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:337-340
    // NCBI made the batch's query factory and wrote its search strategy request
    // (`SaveSearchStrategy` at the start of `DoIterations`) before the search that fails
    // (`QueryBatches::stop_batch`; NCBI 2.17.0 `p9.ps.err.x_pol`, `p9.ps.err.nopsq`); a refusal of
    // LOSAT's writes none.
    batches.stop_batch = error.is::<crate::cli::NativeError>().then_some(span);
    batches.stop_set_up = None;
    batches.stop = Some((warnings, error));
    // The stop of a batch before LOSAT's refusal of a later batch's two queries with one id
    // replaces it (`QueryBatches::scope_refusal`): NCBI 2.17.0 stops at the query without
    // Karlin-Altschul parameters (line WQA D10 round 4, 2026-11-20, `r3-psiblast-probe`).
    batches.scope_refusal = false;
    batches
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_setup_cxx.cpp:629-652
/// The queries of `search_after_formatter` as NCBI's set-up of their batches (`batches`) holds them
/// (line RG-KB item 7d): where a query of a batch that NCBI searches reads past its earlier record
/// (`views`, NCBI's view of the records, `query_batch::repeat_views`; `None` in a run without such
/// a query: all is returned as it is), the records, the searched queries cut from them again with
/// `-query_loc`, and the input whose repeats count their earlier records' letters as the reader's
/// batches do (`query_batch::repeat_counted_input`).
fn repeat_view_queries<'r>(
    args: &ResolvedBlastpArgs,
    batches: &crate::blastinput::query_batch::QueryBatches,
    views: Option<&'r [FastaRecord]>,
    (query_records, searched_queries): (&'r [FastaRecord], std::borrow::Cow<'r, [FastaRecord]>),
    query_input: seq_range::QueryInput,
) -> (
    &'r [FastaRecord],
    std::borrow::Cow<'r, [FastaRecord]>,
    seq_range::QueryInput,
) {
    let searched_queries = match (views, args.query_range.as_ref()) {
        (None, _) => searched_queries,
        (Some(views), Some(range)) => {
            std::borrow::Cow::Owned(seq_range::cut_queries(views, range).records)
        }
        (Some(views), None) => std::borrow::Cow::Borrowed(views),
    };
    let query_input = crate::blastinput::query_batch::repeat_counted_input(
        batches.query_scopes.as_ref(),
        query_input,
    );
    (
        views.unwrap_or(query_records),
        searched_queries,
        query_input,
    )
}

/// The stops of the query batches of LOSAT's refusals of two queries of one scope with one id
/// (`QueryBatches::resolve_refusals`), in the one form of every program
/// (`query_batch::refused_batch_error`; line WQA D10 round 5, 2026-11-20): NCBI's error of the
/// batch's set-up where it fails after the batch's request (`ScopeRefusal::setup_queries_error`;
/// with `-export_search_strategy` that request is written with the views of the batch's repeats,
/// `stop_batch`), else with `-export_search_strategy` the refusal (no request of the batch is
/// written: `stop_batch` stays `None`), else NCBI's error of the set-up of the batch's records
/// that are first in the scope (`split_steps::refused_batch_setup_error`), else, where that set-up
/// passes and the run's XML failure for its matrix name takes the refusal
/// (`ScopeRefusal::xml_takes`), the batch's search, else the refusal. NCBI's errors of the batches
/// before come first: their searches fail before the stop is acted on.
fn refused_batch_stop(
    args: &ResolvedBlastpArgs,
    database: Option<&database::BlastpDatabase>,
    subjects: FastaSubjects<'_>,
    (input_records, searched): (&[FastaRecord], &[FastaRecord]),
    input: &seq_range::QueryInput,
    mut batches: crate::blastinput::query_batch::QueryBatches,
) -> crate::blastinput::query_batch::QueryBatches {
    use crate::blastinput::query_batch::BatchSetUp;
    batches.resolve_refusals(
        args.strategy.is_some(),
        |(input_start, searched_start), first| {
            // psiblast's batch holds the repeated query alone; rpsblast's set-up reads its
            // database's files first (`rps_hooks::RpsEngineError`): both refuse.
            if args.app != BlastpApp::Blastp {
                return BatchSetUp::Unknown;
            }
            // NCBI's batch: each searched query, with its whole record where it is first in its
            // scope (`split_steps::refused_batch_setup_error`).
            let batch: Vec<(&FastaRecord, Option<(&[u8], usize)>)> = (searched_start
                ..searched.len())
                .take_while(|&query| input.ordinal(query) < input_start + first.len())
                .map(|query| {
                    let ordinal = input.ordinal(query);
                    let whole = (input_records[ordinal].seq(), input.placements.offset(query));
                    (
                        &searched[query],
                        first[ordinal - input_start].then_some(whole),
                    )
                })
                .collect();
            split_steps::refused_batch_setup_error(args, database, subjects, &batch)
        },
    );
    batches
}

/// psiblast: LOSAT's refusal of a subject set (`-subject`) none of whose sequences has letters
/// (records without residues, `-subject_loc` intervals that start just past their records' ends).
/// NCBI's psiblast checks its subjects as one sequence block when it sets them up, after the
/// options are processed (the PSSM read too) and before the query is read or anything is written
/// (`InitializeSubject`, psiblast_app.cpp:444-445). The block of such a set is not made, and the
/// check reads through a null pointer: NCBI 2.17.0 exits 139 with empty standard output and error
/// (with `-query` and with `-in_pssm`; one empty record, two, or a cut to no letters), while a set
/// with one sequence that has letters runs with the warning of each empty one, as blastp runs
/// every set (`CBl2Seq`, without this check).
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/api/local_db_adapter.cpp:73-76
/// NCBI reference (598d8ae6): c++/src/algo/blast/api/psiblast_aux_priv.cpp:651-663
#[cold]
#[inline(never)]
fn psiblast_check_subject_letters(subjects: FastaSubjects<'_>) -> Result<()> {
    if !subjects.records().is_empty() && subjects.lengths().all(|length| length == 0) {
        bail!(
            "a subject set whose sequences all have no letters (with which NCBI BLAST+'s psiblast crashes) is not supported by LOSAT's PSIBLAST"
        );
    }
    Ok(())
}

/// psiblast `-in_pssm`: what stops the run at its one query batch before the PSSM's search, after
/// the outfmt 0 prolog, with NCBI's error or LOSAT's refusal (`PsiSearch::stop_before_search`, the
/// rule tblastn's `-in_pssm` shares): with `-export_search_strategy` and `-subject` (no database,
/// `database`) the search strategy's "Remote PSI-BL2SEQ is not supported" (the options error, exit
/// status 1; without the strategy NCBI runs the search), else a PSSM that NCBI's
/// `CPsiBlastValidate::Pssm` refuses (the engine error; the PSSM is checked before the query's
/// Karlin-Altschul parameters, `psiblast_stop_at_invalid_query`), else LOSAT's refusal of a request
/// whose write NCBI stops in with its exception (`PssmQueryStop::RequestRefused`, exit status 1),
/// else the PSSM engine's error for the scores of a PSSM of frequency ratios only (or LOSAT's
/// refusal of a value that NCBI reads first there, `StopError::Refused`), else the query
/// set-up's error that `CPsiBlast::Run` starts with (or LOSAT's refusal of a value that the
/// search or its reports read, `PsiSearch::setup_error`), which comes after round 1 wrote the
/// input PSSM's files (`PssmQueryStop::Setup`, `after_round_files`: `psi_round` writes them
/// first). The first three write no request (`QueryBatches::stop_batch` cleared); the last two
/// stop after the request (`stop_batch`: the PSSM query's batch), as NCBI's `SaveSearchStrategy`
/// comes before `CPsiBlast` (psiblast_app.cpp:340; the local rounds make `CPsiBlast` later,
/// psiblast_app.cpp:239).
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/api/psiblast_impl.cpp:58-67 (cited at
/// `PsiSearch::stop_before_search`)
#[cold]
#[inline(never)]
fn psiblast_stop_at_pssm_query(
    args: &ResolvedBlastpArgs,
    database: Option<&database::BlastpDatabase>,
    mut batches: crate::blastinput::query_batch::QueryBatches,
) -> crate::blastinput::query_batch::QueryBatches {
    // NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:537-540 (the object manager's
    // index of the query's annotations, `scope->AddTopLevelSeqEntry`, before `DoIterations` and its
    // `SaveSearchStrategy` and `CPsiBlast`)
    // The PSSM query's batch carries the object manager's messages (`PsiSearch::annot`); a
    // diagnostic stream that they fail silences the run's later messages from here on, and an
    // exception of the index stops the run at its query, after the prolog and those messages,
    // with no search strategy's request.
    if let Some(psi) = args.psi_search.as_deref() {
        psi.fail_diag_stream();
        if let Some(abort) = psi.annot_abort() {
            // Before the search's own stops (`psiblast_stop_at_invalid_query`, which took the
            // batch's messages already).
            let warnings = match batches.stop.take() {
                Some((warnings, _)) => warnings,
                None => batches
                    .warnings
                    .first_mut()
                    .map(std::mem::take)
                    .unwrap_or_default(),
            };
            batches.starts.clear();
            batches.input_done = 0;
            batches.searched_done = 0;
            batches.stop_set_up = None;
            batches.stop = Some((warnings, abort));
            batches.stop_batch = None;
            // The query's ids never join the scope (`PsiSearch::joins_scope`): no refusal of
            // another record with one of them (NCBI BLAST+ 2.17.0, line RG D3-1 fix 4 d01-d06).
            batches.scope_refusal = false;
            return batches;
        }
    }
    let Some(stop) = args
        .psi_search
        .as_deref()
        .and_then(|psi| psi.stop_before_search(args.strategy.is_some(), database.is_some()))
    else {
        return batches;
    };
    let request = stop
        .after_request()
        .then(|| batches.first_request_end().map(|end| 0..end))
        .flatten();
    let warnings = batches
        .warnings
        .first_mut()
        .map(std::mem::take)
        .unwrap_or_default();
    batches.starts.clear();
    batches.input_done = 0;
    batches.searched_done = 0;
    batches.stop_set_up = None;
    batches.stop = Some((warnings, stop.error()));
    batches.stop_batch = request;
    batches.scope_refusal = false;
    batches
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:121, :196 (cited at
// `blast_xml2::reports_held`)
/// Where blastp's (and psiblast's) run of the formats of `outputs` stops for a matrix name that
/// NCBI's BLAST XML report data does not know (`blast_xml::matrix::xml_formatting_failure`), with
/// the facts of the search: no database (`-subject`, `m_IsBl2Seq`) and psiblast (`m_IsIterative`).
/// The one decision behind the search strategy's last request (`search_after_formatter`) and the
/// formats' error (`run_call`, at the run's query of `blastp_xml_failing_query`).
fn blastp_xml_matrix_failure(
    args: &ResolvedBlastpArgs,
    outputs: &ReportOutputs<'_>,
    database: bool,
) -> Option<crate::report::blast_xml::matrix::XmlMatrixFailure> {
    crate::report::blast_xml::matrix::xml_formatting_failure(
        outputs.formats.iter().map(|format| format.outfmt),
        args.shown_matrix_name(),
        !database,
        // PHI-BLAST's search is not iterative (`ResolvedBlastpArgs::xml2_program_type`).
        args.xml2_program_type()
            .is_some_and(crate::report::record::ProgramType::is_iterative),
    )
}

/// The run's query at which blastp's formats of `outputs` fail for the matrix name
/// (`blastp_xml_matrix_failure`), of the run's scopes of the batches added (`scopes`, under
/// `-parse_deflines`): `QueryScopes::xml_failing_query`.
fn blastp_xml_failing_query(
    args: &ResolvedBlastpArgs,
    outputs: &ReportOutputs<'_>,
    database: bool,
    scopes: Option<&crate::blastinput::query_batch::QueryScopes>,
) -> Option<crate::blastinput::query_batch::XmlFailingQuery> {
    blastp_xml_matrix_failure(args, outputs, database).map(|failure| {
        crate::blastinput::query_batch::QueryScopes::xml_failing_query(scopes, failure)
    })
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2358-2416
// NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:291
/// psiblast's and deltablast's XML2 and JSON documents (outfmt 13 to 16) against a database, whose
/// reports NCBI holds (`blast_xml2::reports_held`) and makes at the first result of another
/// Seq-id, after that query's search and prefetch, or at the epilog: LOSAT's refusals before the
/// search, and the queries it drops whose reports differ from the default
/// (`ResolvedBlastpArgs::dropped_queries`).
///
/// - deltablast's with `-show_domain_hits` (the domain database in the scope, `domain`) where
///   loads write texts or throw (a damaged taxonomy database on the search path,
///   `BlastpDatabase::loads_write_texts`): the domain database's (its domain sections' `Hit`s,
///   which the domain database's walk makes where NCBI makes their report, at the next domain
///   section's arrival or the epilog, but whose texts LOSAT does not write there), and with
///   rounds (`-num_iterations` other than 1) `-db`'s: NCBI formats a batch's domain sections
///   before round 1's prefetch (`deltablast_app.cpp:404-416`), so the arrival of the first
///   section makes the `-db` report that the batch before held, and writes the texts of its
///   loads, before that prefetch's texts; LOSAT's walk loads them there (`HeldCarry::made_first`)
///   but writes their texts at the arrival of the batch's round 1, after the prefetch's. The one
///   warning of a short `taxdb.btd` is no such text (`TaxdbRun::loads_write_texts`): with it the
///   run is written, and may lack the warning where NCBI posts it at one of these loads. Elsewhere
///   every call takes the held report's `Hit`s of its database and hands its own on (psiblast's
///   rounds, deltablast's results of round 1, its later rounds and its domain sections:
///   `held_report::HeldCarries`), and the report's loads write their texts where NCBI makes it
///   (`BlastpDatabase::held_arrival`).
/// - Of FASTA queries, made after NCBI drops the batch's queries from its scope
///   (`blast_xml2::queries_dropped`): the query of a batch's last report, whose Seq-id a later
///   batch's query has, or the database holds in a sequence that the report cannot show, or in a
///   run of several searched batches holds in another sequence as an id of its handle (another
///   letter case, or the same accession under GenBank, EMBL or DDBJ)
///   (`report::query_bioseq::found_dropped_query`: else the report shows the sequence that holds
///   the id for the query, `DroppedFind`, and in a run of one batch the catch's `Hit` for a
///   sequence that holds it in another case, `DroppedReport::hit`; where the load of the id
///   throws, the catch's query and the catch's `Hit` for the sequence with the id, in a run of
///   one batch or several, `DroppedLoad::Throws`); the reports before it in the
///   batch are made in the scope. Those queries are the batch's trailing joined run
///   (`QueryBatches::dropped_run`; psiblast's batches are of one query) and the query its report
///   shows (`QueryBatches::report_query`); with rounds (`-num_iterations` other than 1), a
///   deltablast batch of several queries ends with its first query's later rounds where that
///   query's round 1 has alignments, in the run's report where they join it
///   (`QueryBatches::rounds_join`), else with the run's round 1s, which the search decides: all
///   are asked (`searched_queries` by `batches`). With `-parse_deflines`, the
///   lookup asks first the queries of the batch whose result makes the report (NCBI's scope then,
///   `held_report_maker`). deltablast's `-show_domain_hits` adds the domain database (`domain`)
///   to the scope ahead of `-db` (`deltablast_app.cpp:252-256`). A reported sequence whose
///   Seq-align id that scope finds in a query of the batch that makes the report (with or
///   without `-parse_deflines`: a generated id `lcl|Query_N` of that batch) shows that query's
///   record (`held_report::MadeRecord::of_found`); one that the domain database may serve, where
///   the scope of the report's query found it as a query when the call loaded it, is refused at
///   its call's prefetch (`refuse_dropped_hits`); the domain database's other sequences are the
///   call's domain records (`ListedTitles::domain_shown`, line DBID item dlz).
/// - With `-parse_deflines` and rounds, where that batch or the next has several queries, the
///   next batch's first query with the Seq-id of a query whose report may end the batch
///   (`refuse_rounds_join`).
///
/// These refusals (`check_held_xml2_reports`) are those formats' own (line RG item X7-2h, review
/// RV2H-1 A3): they fail the call, or those formats alone, and the others go on
/// (`query_bioseq::refuse_xml2_formats`). A refused check sets no dropped queries, which only the
/// refused formats would read.
#[cold]
#[inline(never)]
fn refuse_held_xml2_reports(
    args: &ResolvedBlastpArgs,
    outputs: &mut ReportOutputs<'_>,
    database: Option<&database::BlastpDatabase>,
    domain: Option<&database::BlastpDatabase>,
    searched_queries: &[FastaRecord],
    batches: &crate::blastinput::query_batch::QueryBatches,
) -> Result<()> {
    let Some(database) = database else {
        return Ok(());
    };
    let iterative = args
        .xml2_program_type()
        .is_some_and(crate::report::record::ProgramType::is_iterative);
    let xml2 = outputs.formats.iter().any(|format| {
        format
            .report_format()
            .and_then(crate::report::blast_xml2::Xml2Kind::of)
            .is_some()
    });
    if !xml2 || !crate::report::blast_xml2::reports_held(false, iterative) {
        return Ok(());
    }
    match check_held_xml2_reports(
        args,
        iterative,
        (database, domain),
        searched_queries,
        batches,
    ) {
        Ok(()) => Ok(()),
        Err(refusal) => {
            crate::report::query_bioseq::refuse_xml2_formats(&mut outputs.formats, refusal)
        }
    }
}

/// The refusals of `refuse_held_xml2_reports` for a call with XML2 or JSON formats, over the
/// database `database` and deltablast's domain database `domain` (`iterative`: the program type
/// of those reports), and the run's dropped queries, set where none is refused.
#[cold]
#[inline(never)]
fn check_held_xml2_reports(
    args: &ResolvedBlastpArgs,
    iterative: bool,
    (database, domain): (&database::BlastpDatabase, Option<&database::BlastpDatabase>),
    searched_queries: &[FastaRecord],
    batches: &crate::blastinput::query_batch::QueryBatches,
) -> Result<()> {
    let rounds = args
        .psi_rounds
        .as_ref()
        .is_some_and(|plan| plan.num_iterations != 1);
    if args.app == BlastpApp::Deltablast
        && domain.is_some_and(|domain| {
            domain.loads_write_texts() || rounds && database.loads_write_texts()
        })
    {
        anyhow::bail!(
            "-outfmt 13 to 16 with -show_domain_hits and a damaged taxonomy database on the \
             search path whose lookups write messages or fail, for the domain database's \
             sequences or, with -num_iterations other than 1, for the database's: NCBI BLAST+ \
             writes those messages as it loads the sequences of the XML2 and JSON report that \
             the next query makes (a domain section's report with its query's results; with \
             rounds, the batch's first domain section makes the report held before it, before \
             the batch's prefetch); this is not supported by LOSAT's {}",
            args.program_name()
        );
    }
    if !crate::report::blast_xml2::queries_dropped(
        false,
        iterative,
        args.psi_search.is_none(),
        true,
    ) {
        return Ok(());
    }
    let program = args.program_name();
    // NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:252-256
    // The databases of the scope in its order, whose sequences the finds read.
    use crate::report::query_bioseq::{ScopeLookups, DATABASE_SEQUENCE, DOMAIN_DATABASE_SEQUENCE};
    let domain_lookups = domain.map(|domain| ScopeLookups::of(domain.seqdb()));
    let main = ScopeLookups::of(database.seqdb());
    let mut databases = Vec::with_capacity(2);
    if let Some(lookups) = &domain_lookups {
        databases.push(lookups.database(DOMAIN_DATABASE_SEQUENCE));
    }
    databases.push(main.database(DATABASE_SEQUENCE));
    let searched = &searched_queries[..batches.searched_done.min(searched_queries.len())];
    // The searched batches, whose number decides what the scope gives a dropped query
    // (`found_dropped_query`).
    let searched_batches = batches
        .starts
        .iter()
        .filter(|&&(_, first)| !batches.searched_span(first).is_empty())
        .count();
    let mut dropped = Vec::new();
    for &(_, first) in &batches.starts {
        let span = batches.searched_span(first);
        if span.is_empty() {
            continue;
        }
        // The batch's trailing joined run (`QueryBatches::dropped_run`): each result of it asks
        // the scope for its own Seq-loc id once NCBI has dropped the batch, and so does the query
        // that the run's report shows where it is an earlier query of the batch
        // (`QueryBatches::report_query`). With rounds, the first query's later rounds too, in
        // that report where they join it (`QueryBatches::rounds_join`), else in their own.
        let run = batches.dropped_run(span.clone());
        let last = span.end - 1;
        let shown = Some(batches.report_query(batches.held_lead(last)))
            .filter(|&shown| shown >= span.start && !run.contains(shown));
        let joined = rounds && batches.rounds_join(span.clone());
        let first_rounds = (rounds && span.len() > 1)
            .then_some(span.start)
            .filter(|&first| !run.contains(first) && Some(first) != shown)
            .map(|first| (first, if joined { last } else { first }));
        // Each query with a query of its report (`held_report_maker`).
        let asked = first_rounds
            .into_iter()
            .chain(shown.map(|shown| (shown, last)))
            .chain(run.queries().map(|query| (query, query)));
        for (query, of_report) in asked {
            let id = held_query_id(&searched[query]);
            let (found, domain_ask) = crate::report::query_bioseq::found_dropped_query(
                &id,
                held_report_maker(batches, searched, of_report)
                    .and_then(|maker| Some(batches.query_scopes.as_ref()?.of_query_batch(maker))),
                &databases,
                searched_batches,
                program,
            )?;
            use crate::report::query_bioseq::DroppedLoad;
            // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:579-597
            // A load that throws is no find: the report's catch writes the query by its Seq-loc
            // id (`DroppedLoad::Throws`).
            let find = match found {
                Some(DroppedLoad::Find(source, oid)) => {
                    Some(crate::report::query_bioseq::DroppedFind::read(
                        &databases[source],
                        oid,
                        &id,
                        program,
                    )?)
                }
                Some(DroppedLoad::Throws(..)) | None => None,
            };
            // `-db`'s answer (the last of `databases`), which the run checks against its
            // batch's loads at the end of the batch (`DroppedQueries::refuse_batch_loads`); none
            // where the domain database answered the query.
            let database_answer = match found {
                Some(DroppedLoad::Find(source, oid) | DroppedLoad::Throws(source, oid)) => {
                    (source + 1 == databases.len()).then_some(Some(oid))
                }
                None => Some(None),
            };
            // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:356-417
            // A query that no lookup finds keeps the default report, but where a run of one
            // batch reports a sequence that its id ties to it (`DroppedReport::hit`); a query
            // whose own load throws ties such a sequence to it in a run of several batches too
            // (`DroppedHit::Caught`). Keyed by its number among the run's searched queries
            // (`DroppedQueries`).
            let throws = matches!(found, Some(DroppedLoad::Throws(..)));
            if find.is_some() || throws || searched_batches == 1 {
                dropped.push((
                    query,
                    crate::report::query_bioseq::DroppedQuery::new(&id, find, database_answer)
                        .with_domain(domain_ask),
                ));
            }
        }
        if rounds {
            refuse_rounds_join(batches, searched, span, program)?;
        }
    }
    args.dropped_queries.set(dropped, searched_batches == 1);
    Ok(())
}

/// The Seq-id of a searched query (`record`) as NCBI's formatter meets it, the id of its Seq-loc:
/// the best of the ids that `-parse_deflines` read of its own record (a repeated query's, not the
/// earlier record's that its view shows: `FastaRecord::seq_loc_believed`), else its generated
/// local id. Borrowed from the record where `-parse_deflines` read it.
fn held_query_id(record: &FastaRecord) -> std::borrow::Cow<'_, crate::seqid::ParsedSeqId> {
    match record.seq_loc_believed() {
        Some(ids) => std::borrow::Cow::Borrowed(&ids.best),
        None => std::borrow::Cow::Owned(crate::seqid::ParsedSeqId::Local(
            crate::seqid::model::ObjectId::Str(record.local_id.as_bytes().to_vec()),
        )),
    }
}

/// Whether two queries' Seq-ids match as NCBI's formatter joins their results into one held report
/// (`CSeq_id::Match`, `seqid::defline_set::compare`).
fn same_held_id(a: &crate::seqid::ParsedSeqId, b: &crate::seqid::ParsedSeqId) -> bool {
    crate::seqid::defline_set::compare(a, b) == crate::seqid::defline_set::Sic::Yes
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2376-2394
// NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:291
/// The searched query whose first result makes the held report of the searched query `query`,
/// whose report ends its batch (`DroppedRun`), of the run's batches `batches` and searched queries
/// `searched`: the first searched query after the batch whose Seq-id does not match the Seq-id
/// (`held_query_id`) of the report's first query (`QueryBatches::held_lead`, NCBI's
/// `m_AccumulatedResults[0]`), after `ResetScopeHistory` has put that query's batch in NCBI's scope
/// (`QueryBatches::searched_span`); `None` where no searched query does (the epilog makes it, with
/// no query in the scope). Under `-parse_deflines`, the scope of the maker's batch alone
/// (`QueryScopes::of_query_batch`, also where the call writes BLAST XML, whose scope NCBI keeps
/// for the run) is asked for the dropped query's own id (`refuse_held_xml2_reports`); without it,
/// a dropped query's own generated id is unique in the run, so no query of that batch has it. The
/// reported sequences that a query of the maker's batch takes the place of (a database sequence
/// `lcl|Query_2` in the report of the first of two psiblast queries shows as the second query,
/// review 30 of line RG item X7-2c, C1) are the records that the held report's walk makes there
/// (`report_prep`'s finds of the making scope, `held_report::MadeRecord::of_found`), and the scope
/// that a round's call asks for the `Hit`s it hands on (`ScopeRecords::next`).
fn held_report_maker(
    batches: &crate::blastinput::query_batch::QueryBatches,
    searched: &[FastaRecord],
    query: usize,
) -> Option<usize> {
    if query >= batches.searched_done {
        return None;
    }
    let id = held_query_id(searched.get(batches.held_lead(query))?);
    let after = batches.searched_span(query).end;
    let maker = searched
        .get(after..batches.searched_done.min(searched.len()))?
        .iter()
        .position(|record| !same_held_id(&held_query_id(record), &id))?;
    Some(after + maker)
}

// NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:364-368
// NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:256-264
/// LOSAT's refusals of the call's XML2 and JSON reports, which NCBI makes after it dropped the
/// call's queries: `refuse_dropped_loads` of the call's loads (`loads`), then, where such a query
/// is dropped (`dropped`), `refuse_dropped_hits`.
fn refuse_dropped(
    prep: &report_prep::ReportPrep<'_, '_>,
    loads: &[(std::ops::Range<usize>, Vec<usize>)],
    dropped: bool,
) -> Result<()> {
    let titles = prep.listed_titles.as_ref();
    let ends_batch = prep.reports.scope_records.is_none();
    refuse_dropped_loads(prep.args, prep.database, titles, loads, ends_batch)?;
    match titles {
        Some(titles) if dropped => refuse_dropped_hits(
            titles,
            prep.hit_lists,
            prep.args,
            prep.query_records,
            prep.ranges.searched_base,
        ),
        _ => Ok(()),
    }
}

// NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:364-368
// NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:256-264
/// The call's part of LOSAT's check of the dropped queries' Seq-ids against `-db`'s loads
/// (`BlastpDatabase::refuse_dropped_loads`; the rule's owner is
/// `report::query_bioseq::DroppedQueries::refuse_batch_loads`: once per batch, at its end): the
/// call hands on, for each batch of the run that its queries are of, the OIDs that it loads for
/// that batch (`loads`, `ReportedPrefetch::dropped_loads`, by rank of the call's `titles`), and
/// where the call holds its batches whole (`ends_batch`: not a round call of psiblast or
/// deltablast, whose batches `psi_round::run_queries` ends) the batch ends here, with the check
/// of deltablast's domain database of `-show_domain_hits` (`DeltaRun::scope_domain`).
#[cold]
#[inline(never)]
fn refuse_dropped_loads(
    args: &ResolvedBlastpArgs,
    database: Option<&database::BlastpDatabase>,
    titles: Option<&database::ListedTitles<'_>>,
    loads: &[(std::ops::Range<usize>, Vec<usize>)],
    ends_batch: bool,
) -> Result<()> {
    let Some(database) = database else {
        return Ok(());
    };
    let side = args.delta.as_deref().and_then(DeltaRun::scope_domain);
    for (batch, ranks) in loads {
        database.refuse_dropped_loads(
            &args.dropped_queries,
            batch.clone(),
            || titles.map_or_else(Vec::new, |titles| titles.loaded_oids(ranks)),
            ends_batch,
            side.as_deref().map(|side| side.database()),
        )?;
    }
    Ok(())
}

// NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:252-256
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2376-2394
/// The prefetch's refusals of the sequences that the call's XML2 and JSON reports show, which
/// NCBI makes after it dropped the call's queries from its scope (`prefetch_call`;
/// `ListedTitles::refuse_dropped_hits` of the call's `titles`). Each query's report
/// (`DroppedReport`) asks with the run's record of the query and deltablast's domain database
/// (`-show_domain_hits`, `DeltaRun::scope_domain`); the writer, after it, asks with the record
/// alone (`blast_xml::SubjectNameCache::held`). A sequence whose Seq-align id a query of the
/// batch whose result makes the report has is that query's record where the held report is made
/// (`report_prep`'s finds of the making scope, `held_report::MadeRecord::of_found`). `first`: the
/// run's searched query of the call's first query (`BlastpRanges::searched_base`). The domain
/// database's asks take `-db`'s posts of NCBI's warning of a UTF8String header into account, as
/// it shares their state (`SeqDb::share_utf8_post_of`). The report asks the scope for the query
/// itself first, which `-db`'s loader answers with a sequence that the query's batch loaded where
/// it holds the query's Seq-id: the run checks that once per batch, at its end
/// (`refuse_dropped_loads`, before this).
#[cold]
#[inline(never)]
fn refuse_dropped_hits(
    titles: &database::ListedTitles<'_>,
    hit_lists: &[Option<BlastpHitList>],
    args: &ResolvedBlastpArgs,
    query_records: &[FastaRecord],
    first: usize,
) -> Result<()> {
    use crate::report::query_bioseq::{
        DroppedReport, ReportDomain, ScopeLookups, DOMAIN_DATABASE_SEQUENCE,
    };
    if titles.parsed.is_empty() {
        return Ok(());
    }
    // deltablast's main calls (`args.delta`; the calls of the domain reports have none).
    let side = args.delta.as_deref().and_then(DeltaRun::scope_domain);
    let lookups = side
        .as_deref()
        .map(|side| ScopeLookups::of(side.database().seqdb()));
    let domain = lookups
        .as_ref()
        .map(|lookups| lookups.database(DOMAIN_DATABASE_SEQUENCE));
    // `false` before the queries are set: the reports then ask the domain loader with
    // `LoaderLoads::OtherBatches`, which refuses what `LoaderLoads::Domain` refuses, and note no
    // ask.
    let several_batches = !args.dropped_queries.one_batch();
    let asks = titles.refuse_dropped_hits(hit_lists, |query| DroppedReport {
        query: query_records
            .get(query)
            .and_then(|_| args.dropped_queries.of(first + query)),
        domain: domain.as_ref().map(|database| ReportDomain {
            database,
            several_batches,
        }),
    })?;
    args.dropped_queries.note_hit_asks(asks);
    Ok(())
}

// NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:291-300, 423-431
/// With `-parse_deflines` and rounds (`-num_iterations` other than 1), LOSAT's refusal of the next
/// batch's first query (after the searched queries `span` of a batch) with the Seq-id of a query
/// of `span` that may lead the report that ends the batch (its first query, whose later rounds
/// lead a report of their own unless they join the trailing run's; the lead of the report of its
/// trailing joined run, `QueryBatches::held_lead` of its last query, R7c3 cells `j4`/`j5`),
/// where `span` or the next batch has several queries. NCBI's formatter joins the next result to
/// the held report by the Seq-id of the report's first result (`m_AccumulatedResults[0]`), and
/// the first query's later rounds come after the batch's round 1s, which the search decides
/// (review of line PS item PS15b-6, `C.dup.it0.15`); LOSAT's reports join by the order of the
/// queries' round 1s (`QueryScopes::xml_show`).
fn refuse_rounds_join(
    batches: &crate::blastinput::query_batch::QueryBatches,
    searched: &[FastaRecord],
    span: std::ops::Range<usize>,
    program: &str,
) -> Result<()> {
    let Some(next) = batches.query_scopes.as_ref().and(searched.get(span.end)) else {
        return Ok(());
    };
    if span.len() == 1 && batches.searched_span(span.end).len() == 1 {
        return Ok(());
    }
    let next_id = held_query_id(next);
    let lead = batches.held_lead(span.end - 1);
    for query in [span.start, lead] {
        let id = held_query_id(&searched[query]);
        if same_held_id(&id, &next_id) {
            let mut label = Vec::new();
            crate::seqid::label::fasta(&id, &mut label);
            anyhow::bail!(
                "the query {} and the first query of the next batch have one Seq-id, with rounds \
                 (-num_iterations other than 1) and several queries read together: NCBI BLAST+ \
                 makes the XML2 and JSON reports (outfmt 13 to 16) in the order of its results, \
                 where the first query's later rounds come after the other queries' round 1 if \
                 its round 1 has alignments, and joins the results of one Seq-id that follow each \
                 other into one report; this is not supported by LOSAT's {program}",
                String::from_utf8_lossy(&label)
            );
        }
    }
    Ok(())
}

// NCBI reference (598d8ae6): c++/src/objmgr/data_source.cpp:1439-1471
/// The `-subject` records `subjects` of a run under `-parse_deflines` that NCBI's scope finds as a
/// query of the run's input records `input` with other contents
/// (`query_batch::SubjectFinds::resolve`, for the run's reports): `None` where the reads give
/// it nothing to judge (`IdScope::resolves`, an ordinary run) or no batch is searched. The `-subject` scope is
/// the run's (`QueryScopeSpan::Run`), and the run reads its queries before it searches: a refused
/// find stops the run at the batch of its found query (`QueryBatches::resolve_run_finds`).
#[cold]
#[inline(never)]
fn resolve_subject_finds(
    args: &ResolvedBlastpArgs,
    subjects: &[FastaRecord],
    input: &[FastaRecord],
    outputs: &mut ReportOutputs<'_>,
    batches: &mut crate::blastinput::query_batch::QueryBatches,
) -> Option<Arc<crate::blastinput::query_batch::SubjectFinds>> {
    let scope = args.id_scope.as_deref().filter(|scope| scope.resolves())?;
    // The reports' requests fail the run in its call where they fail; no find is resolved then.
    let (formats, _) = call_setup::requested_reports(args, outputs).ok()?;
    let writers = BlastpReport::found_writers_of(args, &formats, None, true);
    let parsed = crate::report::db_subject::parsed_records(
        subjects
            .iter()
            .map(|record| (record.believed(), record.title.as_slice())),
        args.show_gis,
    );
    batches
        .resolve_run_finds(
            scope,
            &parsed,
            input,
            (&writers, &mut outputs.formats[..]),
            args.program_name(),
        )
        .map(Arc::new)
}

/// Under `-parse_deflines`, the scopes of the batches' queries (`QueryScopes`); with `-in_pssm`, of
/// the PSSM's query when the reports show its ids (`PsiSearch::query_record`); the query
/// scopes that `search_after_formatter` reads its batches with (`QueryScopes::of_search`).
fn blastp_query_scopes(
    args: &ResolvedBlastpArgs,
    query_records: &[FastaRecord],
    outputs: &ReportOutputs<'_>,
    database: Option<&database::BlastpDatabase>,
) -> Option<crate::blastinput::query_batch::QueryScopes> {
    let believed_queries = crate::blastinput::query_batch::believed_queries(
        args.parse_deflines,
        args.psi_search.is_some(),
        query_records,
    );
    crate::blastinput::query_batch::QueryScopes::of_search(
        believed_queries,
        database.is_none(),
        believed_queries
            && crate::blastinput::query_batch::outfmts_have_xml(
                outputs.formats.iter().map(|format| format.outfmt),
            ),
        args.program_name(),
    )
    .map(|scopes| {
        scopes
            .with_batch_scope(args.batch_scope.clone())
            .after_calls(args.first_query_ordinal > 0)
            .with_query_range(args.query_range)
            .with_xml_matrix_failure(blastp_xml_matrix_failure(args, outputs, database.is_some()))
            .with_batch_starts(database.is_some())
            // A held XML2 or JSON report made after NCBI drops its query asks its maker's batch
            // scope alone (`held_report_maker`), also where BLAST XML gives the call the run's
            // scope (a psiblast library call), and so do the description lines beside outfmt 5 of
            // a database search (`common::database::DisplayIdScope`): the batches keep their keys
            // only in such calls.
            .with_batch_keys(
                (outputs.formats.iter().any(|format| {
                    format
                        .report_format()
                        .and_then(crate::report::blast_xml2::Xml2Kind::of)
                        .is_some()
                }) && report_write::xml2_query_dropped(
                    args,
                    database.is_some(),
                    (args.psi_search.is_none(), true),
                )) || (database.is_some()
                    && crate::blastinput::query_batch::outfmts_describe_beside_xml(
                        outputs.formats.iter().map(|format| format.outfmt),
                    )),
            )
    })
}

/// The search of the records handed in by `run_local`'s entries (`run_local_formats`,
/// `search_database`), read before, after NCBI's processing of the options and the reading of the
/// subjects: `Query is Empty!` for records without a query, the formatter (`make_formatter`), the
/// prologs (`write_prolog`), then the search (`search_after_formatter`; `pssm_scope`: the queries
/// that its check of the PSSM files counts): the command line's order, which makes its formatter
/// and writes its prologs before it reads its queries (`search_cli`), and a PSSM query's
/// (`search_pssm_query`).
#[allow(clippy::too_many_arguments)]
fn search(
    mut args: ResolvedBlastpArgs,
    query_records: &[FastaRecord],
    reading: QueryReading,
    subjects: &SubjectSet<'_>,
    database: Option<&database::BlastpDatabase>,
    subject_label: &str,
    outputs: &mut ReportOutputs<'_>,
    xinclude: Option<&crate::blastinput::app::FormatChoice>,
    pssm_scope: &crate::algorithm::psiblast::pssm::PssmCheckScope,
) -> Result<()> {
    let subject_source = blastp_subject_source(subjects, database);
    // NCBI reads the subjects before the queries (`run`); the records are those of NCBI's
    // reader (`fasta_reader`; `run_local`'s callers read them so). The CLI has already
    // reported an empty query file (`search_cli`); the records of the other callers get NCBI's
    // warning for an input without records.
    if query_records.is_empty() && matches!(reading, QueryReading::Records) {
        writeln!(
            outputs.diagnostics,
            "Warning: [{}] Query is Empty!",
            args.app.ncbi_name()
        )?;
        return Ok(());
    }
    let formatter = make_formatter(&mut args, subjects, database, outputs, xinclude)?;
    write_prolog(
        &args,
        subject_source,
        subject_label,
        database,
        Some(query_records),
        outputs,
    )?;
    search_after_formatter(
        args,
        formatter,
        subject_source,
        query_records,
        reading,
        subjects,
        database,
        subject_label,
        outputs,
        pssm_scope,
    )
}

/// What the search reads its subjects from: the database of `-db` (then `subjects` has no
/// record), or the subject records. Made before `Query is Empty!` of `search`'s records (the
/// command line's, after its own).
fn blastp_subject_source<'a>(
    subjects: &'a SubjectSet<'_>,
    database: Option<&'a database::BlastpDatabase>,
) -> BlastpSubjectSource<'a> {
    match database {
        Some(database) => BlastpSubjectSource::Database(database),
        None => BlastpSubjectSource::Fasta(subjects.subjects()),
    }
}

/// What the formatter leaves the search (`make_formatter`).
struct Formatter {
    /// The query batch size (`ResolvedBlastpArgs::query_batch_size`).
    batch_size: u32,
}

// NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:215-253
/// The steps of a search from `Query is Empty!` to the point where NCBI reads its first batch of
/// queries: the batch size, deltablast's `-show_domain_hits` database, NCBI's formatter
/// (`CBlastFormat`: the database masking and each name opened again, the `-db` list's sums, the
/// empty subjects' warnings), the check of the XInclude formats (`xinclude`) and the reads of the
/// database there (`BlastpDatabase::read_at_formatter`). None reads the queries: the command line
/// reads them after it (`search_cli`), as NCBI does.
fn make_formatter(
    args: &mut ResolvedBlastpArgs,
    subjects: &SubjectSet<'_>,
    database: Option<&database::BlastpDatabase>,
    outputs: &mut ReportOutputs<'_>,
    xinclude: Option<&crate::blastinput::app::FormatChoice>,
) -> Result<Formatter> {
    // NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:215-216
    // The batch size is read before the formatter is made and before the queries, which
    // NCBI reads one batch at a time after the outfmt 0 prolog (`read_query_batches`).
    let batch_size = args.query_batch_size()?;
    // NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:244-259
    // deltablast's `-show_domain_hits` opens the domain database after the batch size, before the
    // formatter, whose outfmt 0 prolog shows it (`DeltaRun::open_shown_database`).
    if let Some(delta) = args
        .delta
        .as_deref()
        .filter(|delta| delta.show_domain_hits())
    {
        delta.open_shown_database(
            args.db.as_deref(),
            &mut crate::report::archive::RunDiagnostics::new(
                &mut *outputs.diagnostics,
                args.archive.as_ref(),
            ),
        )?;
    }
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:140-153 (cited at
    // `algorithm::common::database::open_names_at_formatter`)
    // The formatter resolves the database masking into `args.db_mask_resolved` and opens each
    // name of the database again before its other work; formats that have all failed alone at
    // LOSAT's refusal of the `-db` list's sums end the call here (`open_database_at_formatter`).
    if let Some(database) = database {
        open_database_at_formatter(args, database, outputs)?;
    }
    // NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:225-227
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_setup_cxx.cpp:773-789
    // The formatter, made after the query batch size and before the outfmt 0 prolog, sets
    // up the subjects: a subject without letters (a record without residues, or an
    // interval that starts just past its record's end) gets its warning, stays in the
    // database statistics with no letters, and is never searched.
    crate::blastinput::input_files::write_empty_subject_warnings_by_length(
        &subjects.records,
        |index| subjects.subjects().length(index),
        args.app.ncbi_name(),
        outputs.diagnostics,
    )?;
    // NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:250-253
    // An XInclude format written to standard output fails after the formatter is made.
    // (`run_local` checks its formats with the options, `resolve_for_formats`.)
    if let Some(choice) = xinclude {
        crate::blastinput::app::xinclude_check(choice)?;
    }
    // Where NCBI makes the formatter, LOSAT reads the first headers of the database, for every
    // caller (`BlastpDatabase::read_at_formatter`): a search that ended before reads none (line
    // D35-E1). rpsblast's search units are built there, from the statistics read (line WQA-LOG
    // item D35-RPSOID0).
    if let Some(database) = database {
        database.read_at_formatter()?;
        rps_hooks::take_scoring(args, database);
        // rpsblast: what the application and each batch's RPS set-up set in the options handle,
        // which the requests of the archive and of the search strategy hold (written batch by
        // batch, after this point): the database's length is its search units'.
        if let (Some(rps), Some(handle)) = (
            args.rps_search.as_deref(),
            args.archive
                .as_ref()
                .map(crate::report::archive::ArchiveHandle::options)
                .or_else(|| args.strategy.as_ref().map(|strategy| strategy.options())),
        ) {
            rps_hooks::note_handle_sets(handle, rps, args, database)?;
        }
    }
    Ok(Formatter { batch_size })
}

// NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:253-259
/// What a search writes and refuses between its formatter (`make_formatter`) and its first query
/// batch, none of which reads a query: outfmt 20's warning of the taxonomy database, LOSAT's
/// refusals of the masked search and of its environment, then the prologs
/// (`write_pairwise_prologs`), where NCBI writes them (`PrintProlog`, before the first
/// `GetNextSeqBatch`). The command line writes them before it reads its queries (`search_cli`): a
/// run that ends at the prolog (a failed write, the prolog's error under `-html`) reads none of
/// them, as NCBI's. `queries`: `search`'s records, read before; `None` for the command line's.
fn write_prolog(
    args: &ResolvedBlastpArgs,
    subject_source: BlastpSubjectSource<'_>,
    subject_label: &str,
    database: Option<&database::BlastpDatabase>,
    queries: Option<&[FastaRecord]>,
    outputs: &mut ReportOutputs<'_>,
) -> Result<()> {
    // `PrintProlog`: outfmt 20's formatter warns here when its field list asks for a name of the
    // taxonomy database that it cannot find (`tabular::write_tabular_prolog_warning`); its line
    // of the field names comes with outfmt 0 to 4's prolog (`write_pairwise_prologs`), after
    // LOSAT's refusals of the set-up below and before those of a query batch or its report.
    let (first, later_search) = (outputs.lead(), outputs.later_search());
    for (index, format) in outputs.formats.iter().enumerate() {
        if format.refusal.refused() {
            continue;
        }
        if let Some(spec) = super::tabular::custom_tabular_spec(format.outfmt, args.app)
            .filter(|spec| spec.checks_taxdb())
        {
            let taxdb_found = match database {
                Some(database) => database.taxdb_found(),
                None => args.subject_taxdb_found,
            };
            let mut stderr = crate::api::local_blast::run_part_stderr(
                (&mut outputs.later_warnings, index, later_search),
                Some(index) == first,
                &mut *outputs.diagnostics,
            );
            let name = args.app.ncbi_name();
            crate::report::query_warnings::unsaved(args.archive.as_ref(), || {
                super::tabular::write_tabular_prolog_warning(spec, taxdb_found, name, &mut stderr)
            })?;
        }
    }
    // LOSAT's refusals of the masked search (`ResolvedMask::check_losat_limits`) come where NCBI
    // starts the search, after its checks. The lookup table can hold a word with the residue 0
    // only where a query holds the gap `-` (`common::hard_chunk_walk::DiagonalWalk::new`; a
    // query's masked letters are counted too, which can only refuse more). The FASTA reader drops
    // `-` with NCBI's warning (its gap lines give `X`), so a query read from FASTA never holds it:
    // the command line's queries, read after this, have no such word. `search`'s records are
    // checked as searched (their `-query_loc` intervals).
    if let (Some(database), Some(mask)) = (database, args.db_mask_resolved.as_ref()) {
        let zero_words = queries.is_some_and(|records| {
            let holds_gap = |record: &FastaRecord| record.sequence.contains(&b'-');
            match args.query_range.as_ref() {
                Some(range) => seq_range::cut_queries(records, range)
                    .records
                    .iter()
                    .any(holds_gap),
                None => records.iter().any(holds_gap),
            }
        });
        mask.check_losat_limits(
            database.seqdb(),
            args.program_name(),
            crate::blastinput::db_mask::HardScan::Protein {
                word: args.word_size as i32,
                window: args.window_size,
                zero_words,
            },
        )?;
    }
    check_blastp_environment(args.app, database.is_none())?;
    // What the run writes before its query batches ends here.
    if let Some(observer) = outputs.observer.as_deref_mut() {
        observer.queries_begin();
    }
    // The outfmt 0 to 4 prolog and outfmt 20's line of the field names, before the first batch is
    // read and its request written (`write_pairwise_prologs`), as in every program.
    crate::report::query_warnings::unsaved(args.archive.as_ref(), || {
        write_pairwise_prologs(args, subject_source, subject_label, outputs, true)
    })
}

/// The search after its prologs (`write_prolog`), of the queries `query_records` (read after them
/// by the command line, before its formatter by `search`'s callers): the query batches
/// (`read_query_batches`), the search of the batches that NCBI searches and their reports.
#[allow(clippy::too_many_arguments)]
fn search_after_formatter(
    mut args: ResolvedBlastpArgs,
    formatter: Formatter,
    subject_source: BlastpSubjectSource<'_>,
    query_records: &[FastaRecord],
    reading: QueryReading,
    subjects: &SubjectSet<'_>,
    database: Option<&database::BlastpDatabase>,
    subject_label: &str,
    outputs: &mut ReportOutputs<'_>,
    pssm_scope: &crate::algorithm::psiblast::pssm::PssmCheckScope,
) -> Result<()> {
    let Formatter { batch_size } = formatter;
    // The query range applies to every query record as NCBI's batch reader reads it
    // (`seq_range::cut_queries`): a record is searched cut, and one whose interval starts
    // just past its end is a query without data.
    let (searched_queries, query_input) = match args.query_range.as_ref() {
        Some(range) => {
            let ranged = seq_range::cut_queries(query_records, range);
            (std::borrow::Cow::Owned(ranged.records), ranged.input)
        }
        None => (
            std::borrow::Cow::Borrowed(query_records),
            seq_range::QueryInput::whole(query_records),
        ),
    };
    let query_scopes = blastp_query_scopes(&args, query_records, outputs, database);
    let batches = match args.app {
        // NCBI reference (598d8ae6): c++/src/app/blast/rpsblast_app.cpp:158-159
        // NCBI never splits an RPS-BLAST query, so it does not read OVERLAP_CHUNK_SIZE for it
        // (`SplitQuery_ShouldSplit`, split_query_aux_priv.cpp:73-97).
        BlastpApp::Blastp | BlastpApp::Rpsblast => {
            crate::blastinput::query_batch::read_query_batches(
                query_records,
                &searched_queries,
                &query_input,
                reading,
                batch_size,
                args.app != BlastpApp::Rpsblast,
                query_scopes,
            )
        }
        BlastpApp::Psiblast => psiblast_stop_at_invalid_query(
            &args,
            (query_records, &query_input),
            &searched_queries,
            database,
            crate::blastinput::query_batch::read_psiblast_query_batches(
                query_records,
                &searched_queries,
                &query_input,
                reading,
                query_scopes,
                // PHI-BLAST's one round (`phi_hooks::PhiBatch`), or its rounds against `-subject`.
                args.psiblast_phi(database.is_some()),
            ),
        ),
        // NCBI reference (598d8ae6): c++/src/algo/blast/api/deltablast.cpp:83-156
        // deltablast's batches are NCBI's (`read_deltablast_query_batches`); a query whose letters
        // give no Karlin-Altschul parameters stops at `cdd_pssm` (`delta_hooks`), and an empty or
        // unopenable `-db` fails inside `CPsiBlast::Run` (`search_delta_batch`) only after the
        // domain search opens `-rpsdb` and checks its options.
        BlastpApp::Deltablast => crate::blastinput::query_batch::read_deltablast_query_batches(
            query_records,
            &searched_queries,
            &query_input,
            reading,
            batch_size,
            query_scopes,
        ),
    };
    // `-subject` records that NCBI's scope finds as a query with other contents (line RG-XT item
    // X7-6): resolved once the queries are read, before any batch is searched; a refusal stops
    // the run where the read's refusal did (`resolve_subject_finds`).
    let mut batches = batches;
    if database.is_none() {
        args.subject_finds = resolve_subject_finds(
            &args,
            &subjects.records,
            query_records,
            outputs,
            &mut batches,
        );
    }
    // psiblast `-in_pssm`: the object manager's stop as the query joins the scope, NCBI's check of
    // the PSSM, or the search strategy's request without a database, stops the run at its query
    // (`psiblast_stop_at_pssm_query`); a query that never joins NCBI's scope meets no other record
    // there.
    // LOSAT's refusal of two queries of one scope with one id is the stop of their batch
    // (`QueryBatches::scope_refusal`): the run writes the reports of the batches before, unless
    // NCBI stops at one of them first (line WQA D10 round 4, 2026-11-20).
    let batches = psiblast_stop_at_pssm_query(&args, database, batches);
    // The batch of LOSAT's refusal stops with NCBI's error of its set-up where NCBI's set-up of the
    // batch fails for the subjects (`refused_batch_stop`; line WQA D10 round 5, 2026-11-20).
    let batches = refused_batch_stop(
        &args,
        database,
        subjects.subjects(),
        (query_records, &searched_queries),
        &query_input,
        batches,
    );
    // A query whose set-up NCBI reads past its earlier record in a batch that it searches is an
    // invalid query of the earlier record's title: the run searches and reports NCBI's view of the
    // records (`query_batch::repeat_views`, `repeat_view_queries`; line RG-KB item 7d).
    let views = crate::blastinput::query_batch::repeat_views(
        batches.query_scopes.as_ref(),
        query_records,
        |query| query_input.ordinal(query),
        false,
    );
    let (query_records, searched_queries, query_input) = repeat_view_queries(
        &args,
        &batches,
        views.as_deref(),
        (query_records, searched_queries),
        query_input,
    );
    // NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:259-262
    // LOSAT's refusal of a strategy file on a report stream comes where NCBI writes its first
    // request (`first_request_end`).
    check_first_request_stream(&args, &batches, subject_source, subject_label, outputs)?;
    // Those of the PSSM files come after it, before the batch is searched; deltablast's after its
    // domain stage, where its round 1 starts (`psi_round::search_delta_batch`).
    if args.delta.is_none() {
        check_psiblast_pssm_files(
            &args,
            (query_records, &searched_queries),
            &batches,
            (database, subjects.subjects()),
            pssm_scope,
        )?;
    }
    // LOSAT's limits come where NCBI starts the search, after its checks: a run that stops at its
    // first batch (`batches.starts` empty: a reader's error, NCBI's check of a PSSM, the object
    // manager's stop as a PSSM's query joins the scope) never searches, and gives NCBI's error
    // (NCBI BLAST+ 2.17.0 with `-evalue 1e999`, `-use_sw_tback`, `-gapopen 9 -gapextend 2` and
    // `-matrix BLOSUM45`: line RG D3-1 fix 4 `r4/probe`). NCBI crashes with IDENTITY's compressed
    // lookup table once it searches a query batch, so that refusal follows the same rule.
    // deltablast's search starts after its domain stage, where its round 1 checks them
    // (`psi_round::refuse_at_round_one`).
    if !batches.starts.is_empty() && args.delta.is_none() {
        validate_requested_blastp_support(&args)?;
        check_identity_compressed_lookup_of(&args)?;
        // psiblast `-in_pssm`: the archive's report of the PSSM (`WriteArchive`,
        // psiblast_app.cpp:275, after the round's search).
        if let Some(psi) = args.psi_search.as_ref() {
            crate::algorithm::psiblast::in_pssm::check_in_pssm_options(
                &args,
                psi,
                &mut outputs.formats,
            )?;
        }
        // psiblast's XML2 and JSON reports against a database are held, and those of FASTA
        // queries made after NCBI drops each query from its scope (`refuse_held_xml2_reports`).
        if args.app == BlastpApp::Psiblast {
            refuse_held_xml2_reports(&args, outputs, database, None, &searched_queries, &batches)?;
            // A call whose formats all failed alone there ends before the search, where each
            // one's run alone ended (`ReportOutputs::end_if_all_failed`; review RV2H-2 N8).
            outputs.end_if_all_failed()?;
        }
    }
    // LOSAT_X_PSIARCH: where the rule refuses the archives the reads of the search's first format
    // (`ArchiveShare::Alone`, after the organism report), they stop before anything of the search
    // is written, so that they write nothing of it: the caller runs them alone (`api::alone`), or
    // the call fails where an archive fails it.
    if args.archive_share == Some(crate::algorithm::blastp::args::ArchiveShare::Alone) {
        psi_round::stop_archives(outputs, |_| true)?;
    }
    // NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:513-523
    // psiblast's rounds of FASTA queries (`-num_iterations` other than 1): the round driver,
    // one search per round per query (`psi_round`), with `-phi_pattern` too: PHI-BLAST's round 1,
    // then PSI-BLAST's rounds (item PS8b).
    if let Some(plan) = args.psi_rounds.clone() {
        return psi_round::search_rounds(
            &args,
            &plan,
            query_records,
            &searched_queries,
            &query_input,
            batches,
            subjects,
            subject_source,
            subject_label,
            outputs,
            pssm_scope,
        );
    }
    // NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:294-295
    // A run that stops at a query batch writes the reports of the batches before it
    // without the epilog.
    let epilog = batches.stop.is_none();
    // NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:274
    // IDENTITY's reset of the composition mode (`ResolvedBlastpArgs::identity_cbs_reset`) writes
    // through the options memento into the options that every query batch reuses: the first
    // batch resets the mode and warns its queries, and the later batches start in mode 0 without
    // the warning. These are the searched queries of the first batch.
    let identity_warned =
        batches.identity_warned(args.identity_cbs_reset, args.first_query_ordinal);
    // When a single letter-window of a compressed table absorbs all queries during in-build
    // block closing (case 3a), Block 0's already-built lookup moves here so the single-call
    // search below uses it without rebuilding.
    let x_initial_lookup: std::sync::Mutex<Option<x_lookup_ahead::XAheadLookup>> =
        std::sync::Mutex::new(None);
    // The `-subject` records with hits in the run's calls so far (`BlastpReports::record_hits`),
    // and the archive's listing of the records, made before the search
    // (`RunRecords::archive_queries`: the query records whose handles its lookups know).
    let archive_queries = RunRecords::archive_queries(args.app, query_records, &batches);
    let record_hits = RunRecords::of_run(&subjects.records, archive_queries, outputs);
    // The searches and reports of the batches up to the input record `input_done` and
    // the searched query `searched_done`; `stopped`: the PSSM files of a PSSM's stop at the last
    // of them (`BlastpReports::stopped_pssms`).
    let search_batches_once = |args: ResolvedBlastpArgs,
                               outputs: &mut ReportOutputs<'_>,
                               pool: &crate::utils::threading::SearchPool<'_>,
                               input_done: usize,
                               searched_done: usize,
                               epilog: bool,
                               stopped: Option<crate::algorithm::psiblast::pssm::PssmFiles>,
                               next: Option<NextRequest<'_>>|
     -> Result<()> {
        let done_input = seq_range::QueryInput {
            placements: seq_range::Placements(
                query_input
                    .placements
                    .0
                    .iter()
                    .take(searched_done)
                    .copied()
                    .collect(),
            ),
            ordinals: query_input.ordinals[..searched_done].to_vec(),
            input_lengths: query_input.input_lengths[..input_done].to_vec(),
            skipped: query_input.skipped[..input_done].to_vec(),
            range_length: query_input.range_length,
        };
        let ranges = BlastpRanges::searched(
            &query_records[..input_done],
            &done_input,
            &subjects.placements,
            0,
        );
        let stopped = std::sync::Mutex::new(stopped);
        let reports = BlastpReports {
            reader_warnings: &batches.warnings[..searched_done],
            identity_warned,
            epilog,
            x_prolog: true,
            x_queries_before: 0,
            x_queries_apart: &[],
            xml2_carries: None,
            last_call: true,
            psi_round: None,
            stopped_pssms: Some(&stopped),
            query_scopes: batches
                .query_scopes
                .as_ref()
                .map(|scopes| scopes.numbered_from(0)),
            all_searched_queries: None,
            x_run_queries: None,
            run_batches: Some(&batches),
            scope_records: None,
            strategy_next: next,
            call_requests: None,
            x_plan_blocks: true,
            domain_results: None,
            record_hits: Some(&record_hits),
            delta_result: None,
            batch_pass: &[],
            pass_made: false,
            batch_others: BatchOthers::default(),
            x_staged: false,
        };
        run_resolved_in_pool(
            args,
            &searched_queries[..searched_done],
            subject_source,
            "",
            subject_label,
            outputs,
            pool,
            None,
            &ranges,
            &reports,
            x_lookup_ahead::XAheadBlock::from_initial(&x_initial_lookup),
        )
    };
    // NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:513-523
    // psiblast makes each query's PSSM after its report: a PSSM that fails, or that LOSAT refuses
    // (`psiblast::pssm::PssmStop`; line RG item X7: its reads take a found query's letters),
    // stops the run there, after the reports of the queries up to it (without the epilog) and
    // the PSSMs of those before it. LOSAT searches all queries together, so those queries are
    // searched again and reported alone.
    let search_batches = |args: ResolvedBlastpArgs,
                          outputs: &mut ReportOutputs<'_>,
                          pool: &crate::utils::threading::SearchPool<'_>,
                          input_done: usize,
                          searched_done: usize,
                          epilog: bool,
                          next: Option<NextRequest<'_>>|
     -> Result<()> {
        if args.psi_pssm.is_none() {
            return search_batches_once(
                args,
                outputs,
                pool,
                input_done,
                searched_done,
                epilog,
                None,
                next,
            );
        }
        // The search strategy's requests (`CallRequests`): the first search releases those of
        // every batch and of the batch after the call (`next`) when no PSSM stops it; a PSSM's stop
        // comes before the call marks its end, so the first search releases none, and the search
        // again of the queries up to the failing one releases theirs (NCBI wrote each query's
        // before its search, and none after the failing query's).
        let again_args = args.clone();
        match search_batches_once(
            args,
            outputs,
            pool,
            input_done,
            searched_done,
            epilog,
            None,
            next,
        ) {
            Err(error) if error.is::<crate::algorithm::psiblast::pssm::PssmStop>() => {
                let crate::algorithm::psiblast::pssm::PssmStop {
                    query,
                    error,
                    files,
                } = error
                    .downcast::<crate::algorithm::psiblast::pssm::PssmStop>()
                    .expect("the error was checked to be a PssmStop");
                let after = batches
                    .starts
                    .partition_point(|&(_, searched)| searched <= query);
                let input_end = batches
                    .starts
                    .get(after)
                    .map_or(input_done, |&(input, _)| input.min(input_done));
                // The queries up to the failing one, searched and reported again with the PSSMs
                // made before it (`BlastpReports::stopped_pssms`): the reads of each PSSM (up to
                // the failing query's) look their taxids up after the query's report, and their
                // messages follow it, before the next query's warnings (the failing query's after
                // its report), as where no PSSM stops (review 1 of line DBID pssmread, L1; review
                // 3, H1). The files are written after the reports, then the run stops with the
                // PSSM's error.
                search_batches_once(
                    again_args,
                    outputs,
                    pool,
                    input_end,
                    query + 1,
                    false,
                    Some(files),
                    None,
                )?;
                // Not after formats that have all failed alone in those reports
                // (`ReportOutputs::end_if_all_failed`).
                outputs.end_if_all_failed()?;
                Err(error)
            }
            other => other,
        }
    };
    // EXPERIMENT (LOSAT_X_BPQBLOCK): the queries in blocks of whole batches, each block a search
    // of its own whose report is written before the next block is searched
    // (`x_query_blocks.rs`, exactness argument in its header). These reports take it: tabular
    // format 6, outfmt 0 or 7 (the outfmt 0 prolog with the first block, the epilog and outfmt 7's
    // count of the queries with the last), outfmt 8, 9, 11 or 12, outfmt 5 (the header with the
    // first block, the end with the last), outfmt 13 to 16 (as outfmt 5, the framing state handed
    // from block to block, `Xml2Carry`), also several of them, the hit records and an observer
    // (`run_local`; not outfmt 11 or 13 to 16 in such a call, see `x_query_block_plan`). One block is the search of all queries below, which needs none of
    // the checks: a refusal in it has no block's bytes before it. Where a check fails, the search
    // of all queries below refuses as NCBI does. With `-db` each block's call checks the subjects
    // it reports (their definition lines, Seq-ids, taxids and the prefetch's lookups) before its
    // own first byte, so a refusal in a later block comes after the reports of the blocks before
    // (decision X-98-1); NCBI's failure of a batch (`ErrorAfterBatchReports`) is written as the
    // search of all queries writes it (`run_one_block`, `XBlockFailure`). With outfmt 0 and
    // `-subject` the blocks are searched only when no subject's title is refused where the report shows
    // it (`x_block_shown_titles_allowed`), with outfmt 5, 15 and 16 only when no title of the
    // queries and the subjects is refused (`names::Refusal`; `x_query_blocks.rs`
    // `x_block_xml_*_allowed`).
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/data4xmlformat.cpp:213-218 (the BLAST
    // XML report data of the first result NCBI formats: the matrix of its formatting table,
    // found by the name as typed)
    // NCBI fails when it formats a batch's results in BLAST XML with a matrix name that its XML
    // data does not know ("unsupported score matrix", `run_resolved_in_pool`'s format loop): the
    // batch of the run's first searched query, or where the report is held
    // (`blastp_xml_matrix_failure`; `XmlMatrixFailure::SecondQueryOrEnd`) of NCBI's next query of
    // another Seq-id (`QueryScopes::xml_failing_query` of the batches' scopes); the
    // search strategy's file then holds the requests up to that
    // batch's (probe 7 of RG-F1, probe K4f of line RG), whichever call writes them. A held report
    // that fails at the run's end, or a run that stops before, writes every request it makes, as a
    // call's shared search, which goes on for its other formats (`ends_at_xml_failure`).
    let strategy = args.strategy.as_ref();
    if let Some(strategy) = strategy.filter(|_| outputs.ends_at_xml_failure()) {
        if let Some(end) = blastp_xml_matrix_failure(&args, outputs, database.is_some())
            .and_then(|failure| batches.xml_matrix_request_end(failure))
        {
            strategy.stop_after(end);
        }
    }
    let x_plan = x_query_block_plan(
        &args,
        &searched_queries,
        &query_input,
        &batches,
        subject_source,
        outputs,
        batch_size,
        record_hits.refusable,
    );
    if x_plan.is_none() {
        super::x_query_blocks::x_reach_block_search(false);
    }
    let all_queries = AllQueriesSearch {
        args: &args,
        subject_source,
        subject_label,
        database,
        batches: &batches,
        searched_queries: &searched_queries,
        query_input: &query_input,
        epilog,
    };
    if let Some((x_kinds, blocks, all_batches)) = x_plan {
        use super::x_query_blocks::{XBlockReport, XBlockSink};
        // The run's state here and what the blocks write from here on: a block that LOSAT refuses
        // hands the run over to the search of all queries.
        let run_start = x_hand_over::XRunStart::of_run(&args, database, outputs);
        let written = x_hand_over::XRunWritten::of_run(run_start.as_ref());
        let reader_warnings = &batches.warnings;
        let ReportOutputs {
            other_outfmts,
            formats,
            diagnostics,
            later_warnings,
            hits,
            observer,
            html_posts,
        } = &mut *outputs;
        // EXPERIMENT (LOSAT_X_BPQBLOCK): the outputs' `-outfmt` values, in request order.
        let outfmts: Vec<&[u8]> = formats.iter().map(|format| format.outfmt).collect();
        // EXPERIMENT (LOSAT_X_BPQBLOCK): the hit records of all blocks, each with the index of its
        // query among the call's queries (the block's index plus the block's first query), handed to
        // the caller's sink once, after the last block: one call with the final list of all
        // queries, as the search of all queries makes it.
        let x_want_records = hits.is_some();
        let mut x_records: Option<Vec<PairwiseHit>> = x_want_records.then(Vec::new);
        // The values of the blocks' subjects (`FormatObserver::subject_scores`; a subject's values
        // read its own query's HSPs only) and the pattern occurrence of each record
        // (`FormatObserver::phi_occurrences`), handed over with the records.
        let mut x_list_values = super::x_query_blocks::XListValues {
            subject_scores: crate::api::local_blast::wants_subject_scores(
                x_want_records,
                observer.as_deref(),
            )
            .then(Vec::new),
            phi_occurrences: None,
        };
        // EXPERIMENT (LOSAT_X_BPQBLOCK): the framing state that the blocks of an outfmt 13 to 16
        // run hand on (such a run has one output, `x_query_block_plan`).
        let x_xml2_carries = crate::algorithm::blastp::held_report::HeldCarries::default();
        let searched_in_blocks =
            crate::utils::threading::with_search_pool(args.num_threads, "blastp", |pool| {
                // The blocks first (`x_resolve_block_mode`, as dev's `x_word_blocks`): a first
                // block that holds every query leaves its table to the search of all queries
                // before any check below (titles, definition lines) runs; a failed check returns.
                let block_letters = super::x_query_blocks::x_bp_qblock().unwrap_or(usize::MAX);
                let Some(block_mode) = x_resolve_block_mode(
                    &args,
                    &searched_queries,
                    &query_input,
                    batch_size,
                    &blocks,
                    &all_batches,
                    block_letters,
                    pool,
                    &x_initial_lookup,
                ) else {
                    super::x_query_blocks::x_reach_block_search(false);
                    return Ok(false);
                };
                // With `-db` each block's call checks its own reported subjects before its own
                // first byte (`run_call`: the generated and display ids of the queries, the
                // parsed reports, the tabular ids, the Seq-annot prefetch, the taxonomy
                // database), as NCBI's batch loop formats each batch after its
                // search (`blastp_app.cpp` below): a LOSAT refusal in a later block comes after
                // the reports of the blocks before (DECISIONS X-98-1: the form of Q-F1-REFUSAL =
                // A, drop-in DECISIONS 44, X2c), and a failure that NCBI makes in a batch
                // (`ErrorAfterBatchReports`) after the reports of the batches before it, the
                // block's own written from the run's state at the block's start (below). With
                // outfmt 0 and `-subject` the blocks are searched only when no subject's title
                // is refused where the report shows it (`x_block_shown_titles_allowed`), with
                // outfmt 5, 15 and 16 only when no title of the queries and the subjects is
                // refused (`names::Refusal`; `x_query_blocks.rs` `x_block_xml_*_allowed`).
                let titles_allowed = |x_kind: XBlockReport| match (database, x_kind) {
                    (Some(_), _) => true,
                    (None, XBlockReport::Pairwise) => {
                        x_block_shown_titles_allowed(&subjects.records, pool)
                    }
                    (None, XBlockReport::Xml | XBlockReport::Xml2) => {
                        super::x_query_blocks::x_block_xml_subjects_allowed(&subjects.records, pool)
                    }
                    (None, _) => true,
                };
                if !x_kinds
                    .iter()
                    .enumerate()
                    .filter(|&(index, x_kind)| !x_kinds[..index].contains(x_kind))
                    .all(|(_, &x_kind)| titles_allowed(x_kind))
                {
                    super::x_query_blocks::x_reach_block_search(false);
                    return Ok(false);
                }
                // EXPERIMENT (LOSAT_X_BPQBLOCK): the XML report's refusals of the queries'
                // titles (`names::Refusal`), which it makes before its first byte.
                if x_kinds.iter().any(|x_kind| x_kind.is_xml())
                    && !super::x_query_blocks::x_block_xml_run_allowed(query_records, pool)
                {
                    super::x_query_blocks::x_reach_block_search(false);
                    return Ok(false);
                }

                super::x_query_blocks::x_reach_block_search(true);
                #[cfg(test)]
                pool.stop().note("query blocks");
                // EXPERIMENT (LOSAT_X_BPQBLOCK): what the blocks share of the set's coded subjects
                // (`x_query_blocks::XBlockSubjects`); a library caller's set is coded here, on the
                // search's pool.
                // Diagnostic (LOSAT_TIMING): that coding for the common
                // line (utils/xtiming.rs). No NCBI counterpart.
                let t_encode = crate::utils::xtiming::clock();
                subjects.subjects().code_on(pool);
                let mut x_subjects = super::x_query_blocks::XBlockSubjects::new(
                    &subjects.records,
                    subjects.subjects().encoded(),
                );
                crate::utils::xtiming::add(crate::utils::xtiming::Phase::Encode, t_encode);
                if let XBlockRunMode::Static(ref blocks, ref x_block_words) = block_mode {
                    x_subjects.x_set_block_words(
                        blocks
                            .iter()
                            .zip(x_block_words)
                            .map(|(block, &words)| (&searched_queries[block.clone()], words)),
                    );
                }
                let pool = &pool.x_with_ext(&x_subjects);
                // The caller's receivers of the side files of outfmt 13 and 14, which every
                // block's output keeps.
                let side_sinks: Vec<_> = formats
                    .iter()
                    .map(|format| (format.sink.side_files()).map(|side| written.side_sink(side)))
                    .collect();
                let mut sinks: Vec<XBlockSink<'_>> = formats
                    .iter_mut()
                    .map(|format| XBlockSink::new(&mut format.sink, &written.report))
                    .collect();
                let mut diagnostics = x_hand_over::XCounted {
                    inner: &mut **diagnostics,
                    written: &written.diagnostics,
                    archive: args.archive.as_ref(),
                };
                let mut html_posts =
                    (html_posts.as_deref_mut()).map(|posts| x_hand_over::XCounted {
                        inner: posts,
                        written: &written.html_posts,
                        archive: None,
                    });
                let mut writers = XBlockWriters {
                    other_outfmts,
                    sinks: &mut sinks,
                    outfmts: &outfmts,
                    side_sinks: &side_sinks,
                    diagnostics: &mut diagnostics,
                    later_warnings: later_warnings.as_deref_mut(),
                    html_posts: html_posts
                        .as_mut()
                        .map(|posts| posts as &mut (dyn std::io::Write + Send)),
                };
                // The HSPs of the blocks before: the first index of the block's HSPs in the list
                // of all queries.
                let mut x_hsps_before: HspIndex = 0;
                // EXPERIMENT (LOSAT_X_BPLKPAHEAD): each block's search builds the next block's lookup
                // table beside it, on the pool (`blast_engine/x_lookup_ahead.rs`).
                let x_repeat = x_has_repeat_counts(views.is_some(), args.batch_scope.as_ref());
                let mut x_ahead = x_lookup_ahead::XLookupAhead::new(&args, pool, batch_size);
                // The reports of the block's queries `block` (or of its batches before a failed
                // one): `prolog` for the first block, `last` and `ends` (the epilog) for the
                // last block.
                let block_reports =
                    |block: &std::ops::Range<usize>, prolog: bool, last: bool, ends: bool| {
                        BlastpReports {
                            reader_warnings: &reader_warnings[block.clone()],
                            identity_warned,
                            epilog: ends,
                            x_prolog: prolog,
                            x_queries_before: block.start,
                            x_queries_apart: &[],
                            xml2_carries: x_kinds
                                .contains(&XBlockReport::Xml2)
                                .then_some(&x_xml2_carries),
                            last_call: last,
                            psi_round: None,
                            stopped_pssms: None,
                            query_scopes: batches
                                .query_scopes
                                .as_ref()
                                .map(|scopes| scopes.numbered_from(block.start)),
                            all_searched_queries: None,
                            x_run_queries: Some(XRunQueries {
                                input_records: query_records,
                                searched: &searched_queries,
                                skipped: &query_input.skipped,
                                input_base: block.start,
                            }),
                            run_batches: Some(&batches),
                            scope_records: None,
                            strategy_next: None,
                            call_requests: None,
                            x_plan_blocks: false,
                            domain_results: None,
                            record_hits: Some(&record_hits),
                            delta_result: None,
                            batch_pass: &[],
                            pass_made: false,
                            batch_others: BatchOthers::default(),
                            x_staged: false,
                        }
                    };
                // The block whose call failed in one of its batches (`ErrorAfterBatchReports`), and
                // the run's state at its start (`x_mark`).
                let mut x_failed: Option<XFailedBlock> = None;
                let mut x_mark: Option<database::RunMark> = None;
                // Each block's call in two parts: its final stage, prefetch and reports (its
                // tail) beside the next block's search through its redo (`x_block_overlap`).
                let x_run = x_block_overlap::XBlockRun {
                    args: &args,
                    subject_source,
                    subject_label,
                    pool,
                    query_records,
                    searched_queries: &searched_queries,
                    query_input: &query_input,
                    all_batches: &all_batches,
                    x_repeat,
                    placements: &subjects.placements,
                    database,
                    block_reports: &block_reports,
                    epilog,
                    want_records: x_want_records,
                };
                let mut x_pending = None;
                let mut x_state = x_block_overlap::XBlockState {
                    writers: &mut writers,
                    records: &mut x_records,
                    list_values: &mut x_list_values,
                    observer: &mut *observer,
                    hsps_before: &mut x_hsps_before,
                    mark: &mut x_mark,
                    failed: &mut x_failed,
                };
                let run_one_block = |index: usize,
                                     block: std::ops::Range<usize>,
                                     is_last: bool,
                                     x_block: x_lookup_ahead::XAheadBlock<'_>|
                 -> Result<()> {
                    x_block_overlap::x_block_step(
                        &x_run,
                        &mut x_state,
                        &mut x_pending,
                        (index, block, is_last, x_block),
                    )
                };

                let blocks_run = x_run_block_mode(
                    &mut x_ahead,
                    block_mode,
                    &searched_queries,
                    &all_batches,
                    block_letters,
                    |range| {
                        x_block_input_of(
                            &searched_queries,
                            (&query_input, &all_batches, x_repeat),
                            range,
                        )
                    },
                    run_one_block,
                );
                // The last block's tail; a block's tail comes before an error of the blocks after.
                let blocks_run =
                    x_block_overlap::x_last_tail(&x_run, &mut x_state, x_pending.take())
                        .and(blocks_run);
                let Some((index, block, failure)) = x_failed.take() else {
                    blocks_run?;
                    for sink in &mut sinks {
                        sink.flush()?;
                    }
                    return Ok(true);
                };
                let failure = x_search_block_again(
                    (index, block, failure),
                    (&args, subject_source, subject_label, pool),
                    (
                        query_records,
                        &searched_queries,
                        &query_input,
                        &subjects.placements,
                    ),
                    (&batches, &all_batches, x_repeat),
                    (database, x_mark.take()),
                    (&mut x_records, &mut x_list_values, observer, x_hsps_before),
                    &mut writers,
                    &block_reports,
                )?;
                for sink in &mut sinks {
                    sink.flush()?;
                }
                drop(sinks);
                Err(failure.into())
            });
        let searched_in_blocks = match searched_in_blocks {
            Err(error) if error.is::<XBlockFailure>() => {
                return Err(x_write_block_failure(
                    &args,
                    (subject_source, subject_label, outputs),
                    (database, &batches, &searched_queries, &query_input),
                    (&mut x_records, &mut x_list_values),
                    error,
                ));
            }
            Err(error) => {
                let Some(start) = run_start else {
                    return Err(error);
                };
                if !start.hands_over(&error, &written, outputs) {
                    return Err(error);
                }
                #[cfg(test)]
                {
                    let signal = crate::utils::stop::current();
                    crate::utils::stop::Stop::of(&signal).note("handed over");
                }
                // The blocks' state goes before the search of all queries.
                drop((x_xml2_carries, x_records, x_list_values));
                super::x_query_blocks::x_reach_block_search(false);
                return start.restart(&args, database, outputs, &written, |outputs| {
                    all_queries.run(outputs, &search_batches)
                });
            }
            Ok(searched) => searched,
        };
        if let Some(start) = run_start {
            start.done(&args)?;
        }
        if searched_in_blocks {
            // EXPERIMENT (LOSAT_X_BPQBLOCK): the hit records of all queries, once.
            x_hand_block_records(hits, &mut x_records, observer, &mut x_list_values);
            return Ok(());
        }
    }
    all_queries.run(outputs, &search_batches)?;
    // The stopping batch's reader messages, NCBI's posts of the bytes replaced in its request
    // (released after the reports of the batches before, or written alone), the lines of the
    // database's OID list where the batch's search made its first request of OIDs before its
    // failure (psiblast's read of a sequence file, `psiblast_stop_at_invalid_query`; none for the
    // other stops), its error.
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/rpsblast_local.cpp:250-262
    // rpsblast's batch whose set-up fails (`QueryBatches::stop_batch`, its queries all without
    // letters, or the query splitter's environment) opens the database for its RPS search first:
    // its lines where that open builds the OID list, the first batch or a later one (NCBI 2.17.0,
    // probes `e3e`, `e3ae`, `e3c` of O4-9 and O4-10 of line RG-F3).
    if let Some((warnings, error)) = batches.stop {
        write_batch_messages(&args, outputs, (Some(warnings.as_slice()), &error))?;
        if let Some(database) = database {
            database
                .failed_batch_posts(
                    args.domain_formatter.is_some(),
                    batches.stop_batch.is_some(),
                )
                .write(&mut *outputs.diagnostics, args.archive.as_ref())?;
        }
        return Err(error);
    }
    Ok(())
}

/// The searches of the batches of a run, called by `AllQueriesSearch::run` with the run's arguments,
/// its outputs, the search's pool, the ends of the input records and of the searched queries,
/// whether the epilog is written, and the batch after the last one (`search_after_formatter`'s
/// `search_batches`).
type SearchBatches<'a> = dyn Fn(
        ResolvedBlastpArgs,
        &mut ReportOutputs<'_>,
        &crate::utils::threading::SearchPool<'_>,
        usize,
        usize,
        bool,
        Option<NextRequest<'_>>,
    ) -> Result<()>
    + Sync
    + 'a;

/// The search of all queries of a run in one call (`search_after_formatter`), with the reports of
/// the batches before one that fails or stops the run.
struct AllQueriesSearch<'a> {
    args: &'a ResolvedBlastpArgs,
    subject_source: BlastpSubjectSource<'a>,
    subject_label: &'a str,
    database: Option<&'a database::BlastpDatabase>,
    batches: &'a crate::blastinput::query_batch::QueryBatches,
    searched_queries: &'a [FastaRecord],
    query_input: &'a seq_range::QueryInput,
    epilog: bool,
}

impl AllQueriesSearch<'_> {
    /// Searches the batches and writes their reports; the messages and the error of a batch that
    /// stops the run (`QueryBatches::stop`) are the caller's.
    fn run(
        &self,
        outputs: &mut ReportOutputs<'_>,
        search_batches: &SearchBatches<'_>,
    ) -> Result<()> {
        let &AllQueriesSearch {
            args,
            subject_source,
            subject_label,
            database,
            batches,
            searched_queries,
            query_input,
            epilog,
        } = self;
        // The search strategy's request of a batch outside every call (`-export_search_strategy`): the
        // batch that stops or fails the run when no batch before it was searched, written before any
        // output of the run (`CallRequests` releases the others); NCBI's posts of the bytes replaced
        // in it follow the batch's reader messages, before its error (`write_request_posts`).
        let write_alone = |span: std::ops::Range<usize>| -> Result<()> {
            match args.strategy.as_ref() {
                Some(strategy) => super::archive::requests(
                    subject_source.fasta(),
                    args.lcase_masking,
                    args.psi_search.as_ref().and_then(|psi| psi.request_pssm()),
                )
                .write(
                    strategy,
                    span.start,
                    &searched_queries[span.clone()],
                    query_input.placements.get(span.start),
                ),
                None => Ok(()),
            }
        };
        // A batch whose request follows the reports of the batches searched before it (`NextRequest`):
        // the batch that stops the run (every query without letters), or the batch that fails with a
        // header file NCBI cannot read; NCBI writes its request once those are formatted.
        let next_request = |span: std::ops::Range<usize>| NextRequest {
            first_query: span.start,
            records: &searched_queries[span.clone()],
            placement: query_input.placements.get(span.start),
        };
        if batches.searched_done > 0 {
            crate::utils::threading::with_search_pool(args.num_threads, "blastp", |pool| {
                let result = search_batches(
                    args.clone(),
                    outputs,
                    pool,
                    batches.input_done,
                    batches.searched_done,
                    epilog,
                    batches.stop_batch.clone().map(next_request),
                );
                // NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:257-276
                // A header file that NCBI cannot read (or rpsblast's profile sequences, read by a
                // batch's traceback, or blastp's `-use_sw_tback` redo whose batch's last redone match
                // fails, `Traceback failed`, `redo_run::sw_batch_failed`) fails the batch whose
                // hit lists reach it first (`ErrorAfterBatchReports`), after the outfmt 0 prolog,
                // the reports of the batches before (without the epilog) and that batch's reader
                // messages; so do LOSAT's refusals of a step where NCBI's search of the batch stops or
                // never ends or crashes (`redo_run::sw_endless`, `redo_run::sw_batch_failed` where the
                // batch's first query holds a redone match, a query chunk split again or without a
                // query in `search_split_query_batches`), as TBLASTX's and TBLASTN's
                // (`blastinput::app::ErrorAfterBatchReports`), and rpsblast's refusals of a batch's
                // search and of its reports (`rps_hooks::batch_report_error`: a refusal of a volume's
                // search at the first batch with a valid query, the first one NCBI searches). LOSAT
                // searches all batches together: the batches before are searched again alone. A
                // failure that the first search meets before its redo (unified P-values refused for a batch,
                // `redo_run::evalue_adjust_contexts`) may come after a batch whose failure only the
                // redo finds (`-use_sw_tback`): the search again then fails at that earlier batch,
                // which NCBI reached first, and the batches before it are searched again in turn
                // (review R3 of line RG item X5, M1).
                // The failing batch is the one whose first query the error names (every step of
                // this search names it: `split_steps::batch_failure`).
                let as_failure = |result: Result<()>| match result {
                    Err(error) => {
                        match error.downcast::<crate::blastinput::app::ErrorAfterBatchReports>() {
                            Ok(failure) => match failure.query {
                                Some(query) => Ok((query, failure)),
                                None => Err(Err(failure.into())),
                            },
                            Err(error) => Err(Err(error)),
                        }
                    }
                    Ok(()) => Err(Ok(())),
                };
                let (mut failed, mut failure) = match as_failure(result) {
                    Ok(failure) => failure,
                    Err(other) => return other,
                };
                let (searched_start, failed_end) = loop {
                    let (input_start, searched_start) = batches.start_of(failed);
                    // The failed batch's search strategy request, which NCBI writes before its
                    // search: after the requests of the batches before, which their search again
                    // releases with it (`NextRequest`), or alone, after the prologs.
                    let span = batches.searched_span(failed);
                    let failed_end = span.end;
                    if searched_start == 0 {
                        // Formats that have all failed alone (at their prologs' checks) end the call
                        // there, as each one's run alone (`write_first_failure_prologs`).
                        write_first_failure_prologs(args, subject_source, subject_label, outputs)?;
                        write_alone(span)?;
                        break (searched_start, failed_end);
                    }
                    // The first search looked the taxonomy up for the batches before (their
                    // prefetch and reports): the search again writes those texts again, from the
                    // state of a run that has looked nothing up (review 1 of line DBID mixdb2, H1).
                    if let Some(database) = database {
                        database.restart_taxonomy();
                    }
                    match as_failure(search_batches(
                        args.clone(),
                        outputs,
                        pool,
                        input_start,
                        searched_start,
                        false,
                        Some(next_request(span)),
                    )) {
                        Ok(earlier) => (failed, failure) = earlier,
                        Err(Ok(())) => break (searched_start, failed_end),
                        Err(other) => return other,
                    }
                };
                // The failed batch's messages and posts (`write_failed_batch`), then its error.
                let messages = batches.warnings[searched_start].as_slice();
                write_failed_batch(args, outputs, database, messages, failed_end, &failure)?;
                Err(failure.error)
            })?;
        } else if batches.stop.is_some() {
            // NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:253
            // The first batch fails after the prologs (those of the first report here). A batch whose
            // set-up fails (every query without letters) has its search strategy request: NCBI made
            // its query factory before the search (`QueryBatches::stop_batch`).
            write_pairwise_prologs(args, subject_source, subject_label, outputs, false)?;
            // Formats that have all failed alone at their prologs' checks end the call there; those
            // that did at the stop's own check (`FormatsAllFailed`) go on to its messages, as each
            // one's run alone (`ReportOutputs::end_if_all_failed_before`).
            outputs.end_if_all_failed_before(batches.stop.as_ref().map(|(_, error)| error))?;
            if let Some(span) = batches.stop_batch.clone() {
                // NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:506, 340
                // NCBI's stream that throws while it writes the request (an empty descriptor of a
                // PSSM query, `encoder::NullElement`) ends the run after the prolog (NCBI BLAST+
                // 2.17.0, probe D3c-3b `probe5` `t_dn1.strat0`).
                write_alone(span)?;
            }
        } else {
            // A reader at the end of its input reads no batch (its `End()` is true): the reports of
            // no query (an empty pipe, or `-query -` after `-subject -`).
            write_reports_without_queries(args, subject_source, subject_label, outputs)?;
        }
        Ok(())
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:140-153 (cited at
// `algorithm::common::database::open_names_at_formatter`)
/// What NCBI's formatter does with the `-db` database before its other work: it resolves the
/// database masking (`-db_soft_mask`, `-db_hard_mask`; series NP, M4b) into
/// `args.db_mask_resolved` and opens each name of the database again (line D35-E1 step 3b;
/// `BlastpDatabase::open_at_formatter`). Then LOSAT's refusal
/// of the `-db` list's sums that the report formats 0 to 4 print, which NCBI computes where its
/// formatter opens each name (`GetBlastDbInfo`): right after that opening (line D35-E1 step 3b;
/// before it, at the open, an empty query ended at this refusal in place of `Query is Empty!`).
/// Formats that have all failed alone at it end the call here, before the search, as each one's
/// run alone ended with its refusal (`ReportOutputs::end_if_all_failed`; line RG item X7-2h PR 1,
/// docs check FC2H-7 3).
fn open_database_at_formatter(
    args: &mut ResolvedBlastpArgs,
    database: &database::BlastpDatabase,
    outputs: &mut ReportOutputs<'_>,
) -> Result<()> {
    args.db_mask_resolved = database.open_at_formatter(
        args.db_mask.as_ref(),
        args.app.ncbi_name(),
        args.archive.as_ref(),
        args.strategy.as_ref(),
        &mut *outputs.diagnostics,
    )?;
    crate::algorithm::common::database::check_formats_report_sums(
        || database.pairwise_database(),
        outputs
            .formats
            .iter_mut()
            .map(|format| (format.outfmt, &mut format.refusal)),
        args.program_name(),
    )?;
    outputs.end_if_all_failed()
}

/// What `search_after_formatter` writes before the error of the batch that fails the run after the
/// reports of the batches before it (`failure`, the batch's searched queries ending at
/// `failed_end`): the batch's reader messages `messages` and its request's posts
/// (`write_batch_messages`, which ends the call where its formats have all failed alone), the
/// lines of the OID list builds that the batch made (`BlastpDatabase::failed_batch_posts`), then
/// NCBI's posts of the batch's reads.
fn write_failed_batch(
    args: &ResolvedBlastpArgs,
    outputs: &mut ReportOutputs<'_>,
    database: Option<&database::BlastpDatabase>,
    messages: &[u8],
    failed_end: usize,
    failure: &crate::blastinput::app::ErrorAfterBatchReports,
) -> Result<()> {
    write_batch_messages(args, outputs, (Some(messages), &failure.error))?;
    if let Some(database) = database {
        database
            .failed_batch_posts(args.domain_formatter.is_some(), true)
            .write(&mut *outputs.diagnostics, args.archive.as_ref())?;
    }
    // NCBI's warning of its first read of a UTF8String header, where the failed batch
    // made it (before its failure; a batch before posted its own in its reports), then
    // the posts of the titles that its Seq-aligns read before the failure, then those of
    // its prefetch where it fails after it (`ErrorAfterBatchReports::prefetch_posts`).
    let utf8 = database.and_then(|database: &database::BlastpDatabase| {
        database::Utf8Read::post_in(
            failure.utf8.as_ref(),
            0..failed_end,
            database.seqdb(),
            args.app.ncbi_name(),
            args.archive_prefetches(crate::algorithm::common::database::prefetch_seqs_limit()),
        )
    });
    // Whether the read posted the warning on the diagnostics (not for the archive alone).
    let posted = utf8
        .as_ref()
        .is_some_and(crate::report::diag_log::Posts::has_text);
    let titled = match database {
        Some(database) => database.failed_title_posts(failure, posted)?,
        None => Default::default(),
    };
    for posts in utf8.iter().chain([&titled, &failure.prefetch_posts]) {
        posts.write(&mut *outputs.diagnostics, args.archive.as_ref())?;
    }
    Ok(())
}

// EXPERIMENT (LOSAT_X_BPQBLOCK): the blocks of the block search (with the batches of the input
// they are cut from, whose input records each block's search takes: `x_block_input`), or `None`
// for the search of all queries. The block search is taken only where the blocks' reports written one after the other
// are the report of the search of all queries: tabular format 6, outfmt 0, 7, 8, 9, 12, 5 or 13 to
// 16 (`x_query_blocks.rs`; the kind of report of each output is returned with the blocks), also
// several outputs, the hit records and an observer (`run_local`, ABI v2 of the Web build) where
// every output is a writer of the caller, no `-db` is searched and an observer comes with the hit
// records (an outfmt 13 to 16 output is not taken in such a call: see the arm below), no
// `-query_loc` (every record is searched whole), every batch read, more than one block (one block
// is the search of all queries), no subject whose tabular ID the reference path rejects before it
// writes any row with `-subject` (`tabular_subject_ids`, for outfmt 6 and 7; outfmt 0's titles,
// `x_block_shown_titles_allowed`; outfmt 5's names, `x_query_blocks::x_block_xml_subjects_allowed`
// and `x_block_xml_run_allowed`; each check where any output is of its kind; with `-db` each
// block's call checks the subjects it reports before its own first byte, decision X-98-1), and
// none of the other refusals of the search of all queries that come before its rows
// (`x_block_search_refuses_nothing`): a block search would have written the reports of the
// blocks before. A failure of a batch after the reports of the batches before
// (`ErrorAfterBatchReports`: a search space past NCBI's `Int8`, a setup count LOSAT refuses, a
// definition line that does not read, `-use_sw_tback`'s failed or endless redo, unified P-values
// refused for a batch) is the block's, written as the search of all queries
// writes it (`run_one_block`, `XBlockFailure`). Both lookup tables
// (`AaLookupTable`, and `CompressedAaLookupTable` of blastp-fast) take it.
// No NCBI counterpart: chooses LOSAT's path; it does not change any value NCBI computes.
#[allow(clippy::too_many_arguments)]
fn x_query_block_plan(
    args: &ResolvedBlastpArgs,
    queries: &[FastaRecord],
    query_input: &seq_range::QueryInput,
    batches: &crate::blastinput::query_batch::QueryBatches,
    subject_source: BlastpSubjectSource<'_>,
    outputs: &ReportOutputs<'_>,
    batch_size: u32,
    reads_refusable: bool,
) -> Option<(
    Vec<super::x_query_blocks::XBlockReport>,
    Vec<std::ops::Range<usize>>,
    Vec<seq_range::RangedBatch>,
)> {
    use super::x_query_blocks::XBlockReport;
    super::x_query_blocks::x_bp_qblock()?;
    // psiblast's PSSMs (`psiblast_ascii_pssms`) are written by the search of all queries. An
    // ungapped search plans no blocks (`args.ungapped`). A search with a negative `-window_size`
    // has its own blocks in the preliminary stage only (`x_prelim_block_plan`: one batch each,
    // NCBI's diagonal table of each batch). So is a `-subject` search with records that NCBI's
    // scope finds as queries (`ResolvedBlastpArgs::subject_finds`, line RG-XT item X7-6): each
    // reported pair is checked against the scope of the run's queries (`check_subject_finds`),
    // which a block's call, that knows its own queries alone, would refuse where NCBI writes the
    // found query.
    // A `-use_sw_tback` search and a search with unified P-values without a search space given
    // (`-searchsp`) run in blocks. Their failures of a batch after the reports of the batches
    // before are the block's (`ErrorAfterBatchReports` of the call, naming the call's first query
    // of the batch): a later batch's Smith-Waterman redo that fails NCBI's traceback
    // (`redo_run::sw_batch_failed`; NCBI's crash there is LOSAT's refusal), the redo that NCBI
    // never ends (LOSAT's refusal, `redo_run::sw_endless`), and the unified P-values' refusal of a
    // batch in which a query is followed by one without a search space
    // (`kappa::evalue_adjust_contexts`, before the batch's redo). Each reads the state of its batch
    // alone, and a block holds whole batches: the redo's status of a batch starts at 0 at each
    // batch (`x_redo_par::XSwBatch`, `smith_waterman_match::SwBatchStatus`), an E-value context is
    // the next query's of the same batch, and the refusal's text names the two queries by their
    // ids. `run_one_block` writes the failure as the search of all queries does: the block's
    // batches before the failed one are searched again, and where that search fails at an earlier
    // batch of the block (the redo's failure, which the first search only meets after the
    // unified P-values' refusal of a later batch), that batch is the failed one in turn.
    if args.subject_finds.is_some()
        || args.query_range.is_some()
        || args.window_size < 0
        || args.psi_pssm.is_some()
        || args.psi_search.is_some()
        || args.rps_search.is_some()
        || args.ungapped
        || outputs.formats.is_empty()
        || batches.stop.is_some()
        || batches.searched_done != queries.len()
        || batches.input_done != queries.len()
    {
        return None;
    }
    // Several outputs, the hit records or an observer. Each
    // output of several is a writer of the caller: the search of all queries writes each output's
    // whole report in turn and opens its sink just before (`OutputSink::open`), while the block
    // search opens every sink once and writes them block by block, so two outputs on standard
    // output or to one file (one handle, `KeptFile`; the search of all queries leaves the reports
    // one after the other) would get each block's formats in turn, and a file that cannot be
    // created would stop the run after the first block's part of the outputs before it instead of
    // after their whole reports (test `several_file_outputs_are_written_one_after_the_other`); no `-db` (the records' `s_idx` of a
    // database search rank the subjects that the call's lists name); an observer only with the hit
    // records, which count the HSPs of each block for the observer's indices (`XOffsetObserver`).
    let x_web = outputs.formats.len() > 1 || outputs.hits.is_some() || outputs.observer.is_some();
    if x_web
        && (subject_source.database().is_some()
            || (outputs.observer.is_some() && outputs.hits.is_none())
            || (outputs.formats.len() > 1
                && !outputs.formats.iter().all(|format| format.sink.is_writer())))
    {
        return None;
    }
    // Outfmt 1 to 4, 8, 9, 12, 5, 15 and 16 are the ones `blastp_text_format` does not know.
    // The custom tabular reports of outfmt 6 and 7 (a field list or a delimiter, `tabular`) as
    // the default ones: each query's lines depend only on its final list and fixed inputs (the
    // subjects' ids, lengths and titles, a `-subject` search's taxonomy database warning), outfmt
    // 7's last line counts the queries before (`BlastpReports::x_queries_before`). With `-db`, a
    // field list that reads more of the definition lines than the default report (`sall*`) or
    // the taxonomy (`staxid`, `staxids`, the names) can be refused where a block's rows are
    // written (`tabular::write_blastp_tabular`, `ListedTitles::tabular_taxonomy`,
    // `BlastpDatabase::tabular_names`): in the block that reports the subject, after the reports
    // of the blocks before (decision X-98-1). Outfmt 10 and 20 (whose header line is the run's)
    // take the reference path.
    let default_kind = |outfmt: &[u8]| match blastp_text_format(outfmt) {
        Ok(OutputFormat::Tabular | OutputFormat::TabularWithComments) => {
            Some(XBlockReport::Tabular)
        }
        Ok(OutputFormat::Pairwise) => Some(XBlockReport::Pairwise),
        // Outfmt 1 to 4 (`blastp_pairwise_view_of`): outfmt 0's report with each
        // query's alignments as one section, which reads only that query's hits and the
        // sequences (`report::query_anchored`).
        Err(_)
            if crate::blastinput::app::parse_formatting_string(outfmt)
                .is_ok_and(|choice| blastp_pairwise_view_of(choice.number).is_some()) =>
        {
            Some(XBlockReport::Pairwise)
        }
        Err(_) if blastp_seqalign_format(outfmt).is_some() => Some(XBlockReport::Seqalign),
        // Outfmt 11 (the BLAST archive: one document per NCBI batch, `x_query_blocks.rs`). Only in a
        // call of one output without hit records and observer, as outfmt 15 and 16: the run-level
        // `ArchiveHandle` and the batches' messages were argued for the CLI's shape (Owner-delegated
        // 2026-10-23, DECISIONS 44).
        Err(_) if blastp_is_archive(outfmt) => (!x_web).then_some(XBlockReport::Seqalign),
        Err(_) if blastp_is_xml(outfmt) => Some(XBlockReport::Xml),
        // Outfmt 13 to 16 (`x_xml2_kind_takes_blocks`; 13 and 14 write side files). Only in a
        // call of one output without hit records and observer (the CLI's shape): the run-level
        // frame and carry of the XML2 document (`Xml2Carry`) were checked for that call only
        // (Owner-delegated 2026-10-22).
        Err(_) if blastp_xml2_kind(outfmt).is_some_and(x_xml2_kind_takes_blocks) => {
            (!x_web).then_some(XBlockReport::Xml2)
        }
        _ => None,
    };
    // A custom tabular report of outfmt 6 or 7 takes the default one's kind.
    let kind_of = |outfmt: &[u8]| match super::tabular::custom_tabular_spec(outfmt, args.app) {
        Some(spec) => match spec.kind {
            crate::report::tabular::TabularKind::Tabular => default_kind(b"6"),
            crate::report::tabular::TabularKind::Commented => default_kind(b"7"),
            _ => None,
        },
        None => default_kind(outfmt),
    };
    let kinds = outputs
        .formats
        .iter()
        .map(|format| kind_of(format.outfmt))
        .collect::<Option<Vec<_>>>()?;
    // Outfmt 1 to 4 refuse a section that NCBI BLAST+ aborts on, and a database sequence that NCBI
    // shows as a query, in the call that reports the query, before any byte of it (`run_call`): in
    // a block search, after the bytes of the blocks before (NCBI's own bytes before its abort depend on
    // its buffers, so no prefix is NCBI's); the blocks are taken as for outfmt 0, and the second
    // (a sequence with parsed Seq-ids) is refused by the block that reports it (decision X-98-1).
    // A subject set whose tabular id lookup fails (a row at which NCBI stops,
    // `report::tabular::row_stop_end`) or, for outfmt 0 to 4, whose title of punctuation
    // `check_shown_subject_titles` refuses takes the search of all queries, which writes NCBI's
    // bytes before such a row and refuses before any byte of such a title: there LOSAT Web's
    // format that the argv does not ask for fails alone (`FormatRefusal`), and the block search's
    // outputs fail the call.
    let tabular = kinds.contains(&XBlockReport::Tabular);
    let pairwise = kinds.contains(&XBlockReport::Pairwise);
    match subject_source {
        BlastpSubjectSource::Fasta(subjects) => {
            let subjects = subjects.records();
            if tabular
                && subjects
                    .iter()
                    .any(|subject| !matches!(subject.subject_tabular_id(true), Ok(Some(_))))
            {
                return None;
            }
            if pairwise && check_shown_subject_titles(0..subjects.len(), subjects).is_err() {
                return None;
            }
            // Two `-subject` records that NCBI's scope takes for one (line DBID item S7): the
            // refusal of the reports that read the records one by one holds the records of the
            // run's earlier batches (`db_subject::refuse_weak_batches`), which a block's call
            // would not see. The run's answer, made once (`RunRecords::refusable`, the caller's
            // `reads_refusable`): `db_subject::records_find_each_other` of these records, as the
            // archive lists a record as another or refuses only where one finds another.
            if reads_refusable {
                return None;
            }
        }
        // A database without sequences fails in the first batch (`run_call`), before any byte
        // and before any search: the search of all queries makes that failure (the block search
        // would make it in its first block, with the same bytes; both hold the run's query records
        // read before, and neither searches, so blocks bound nothing there). A setup count that
        // LOSAT refuses (`common::database::setup_count_refused`, `call_setup::check_setup_count`)
        // is refused by the call that holds a valid query, after the reports of the batches before
        // its first searched one (`split_steps::first_batch_setup`, `ErrorAfterBatchReports`): the
        // first block that holds a valid query makes it, and `run_one_block` writes it as the
        // search of all queries does (review D of line RG D1a-4, SF1; line RG item bp-SF1).
        BlastpSubjectSource::Database(database) => {
            if database.num_sequences() == 0 {
                return None;
            }
        }
    }
    let lengths: Vec<usize> = queries.iter().map(|record| record.seq().len()).collect();
    // A query whose effective search space passes NCBI's `Int8` (`blastp_database_search_space`)
    // fails its batch after the reports of the batches before (`call_setup::overflow_failure`,
    // `ErrorAfterBatchReports`), in the block that holds it: `run_one_block` writes it as the
    // search of all queries does.
    let query_batches = query_input.batches(batch_size);
    let blocks = x_batch_blocks(args, queries, &query_batches, true)?;
    // Asked of a run of several blocks alone: it may read the taxids of the database.
    if let BlastpSubjectSource::Database(database) = subject_source {
        if kinds.contains(&XBlockReport::Xml2) && x_handed_on_loads(args, database) {
            return None;
        }
    }
    x_block_search_refuses_nothing(args, queries, &query_batches, &lengths).then_some((
        kinds,
        blocks,
        query_batches,
    ))
}

/// Whether the `Hit`s of a report that one block of the block search would hand on to the next may
/// make a load that the blocks do not follow: psiblast's one round holds each query's XML2 or JSON
/// report until the next query's result ([`report_prep::holds_reports`]), so NCBI makes a block's
/// last report after the prefetch of the next block's first batch, and its `Hit`s then load
/// sequences by their parsed Seq-ids ([`database::BlastpDatabase::hits_load_by_id`]) and look their
/// taxids up, which can fail ([`database::BlastpDatabase::hit_taxids_may_refuse`]). A block's walk
/// ends before that prefetch, its record of the loads does not hold them, and the search again of a
/// failed block does not undo them. Such a run is one search of all queries, whose one walk
/// holds these loads. Elsewhere a `Hit` loads the sequence that it is of, and the lookup of its
/// taxid gives the same answer whenever it is made.
fn x_handed_on_loads(args: &ResolvedBlastpArgs, database: &database::BlastpDatabase) -> bool {
    report_prep::holds_reports(args)
        && (database.hits_load_by_id() || database.hit_taxids_may_refuse())
}

// No NCBI counterpart: the end of the block search at a failed batch of a block
// (`ErrorAfterBatchReports`); it does not change any value NCBI computes.
/// A block's call failed in one of its batches: `run_one_block` stops the blocks with it and
/// hands the failure on in `search_after_formatter`'s `x_failed`.
#[derive(Debug)]
struct XBlockFailed;

impl std::fmt::Display for XBlockFailed {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str("a query block failed in a batch")
    }
}

impl std::error::Error for XBlockFailed {}

/// EXPERIMENT (LOSAT_X_BPQBLOCK): the run's outputs as the calls of the block search
/// (`search_after_formatter`) write them: each requested format's sink over the run's
/// (`XBlockSink`, `-outfmt` values `outfmts`, the side files of outfmt 13 and 14 `side_sinks`) and
/// the run's messages and posts.
struct XBlockWriters<'w, 's> {
    other_outfmts: &'w [&'w str],
    sinks: &'w mut [super::x_query_blocks::XBlockSink<'s>],
    outfmts: &'w [&'w [u8]],
    side_sinks: &'w [Option<crate::report::blast_xml2::SideFileSink>],
    diagnostics: &'w mut (dyn std::io::Write + Send),
    later_warnings: Option<&'w mut [crate::api::local_blast::LaterPosts]>,
    html_posts: Option<&'w mut (dyn std::io::Write + Send)>,
}

impl XBlockWriters<'_, '_> {
    /// The outputs of one call, whose every format fails the call, with the call's `hits` and
    /// `observer`.
    fn call<'c>(
        &'c mut self,
        hits: Option<&'c mut crate::api::local_blast::HitsSink<'c>>,
        observer: Option<&'c mut (dyn FormatObserver + Send)>,
    ) -> ReportOutputs<'c> {
        ReportOutputs {
            other_outfmts: self.other_outfmts,
            formats: self
                .sinks
                .iter_mut()
                .zip(self.outfmts)
                .zip(self.side_sinks)
                .map(
                    |((output, &outfmt), side)| crate::api::local_blast::FormatOutput {
                        outfmt,
                        refusal: crate::api::local_blast::FormatRefusal::FailsCall,
                        sink: output.block_sink(side.as_ref()),
                    },
                )
                .collect(),
            diagnostics: &mut *self.diagnostics,
            later_warnings: self.later_warnings.as_deref_mut(),
            html_posts: self
                .html_posts
                .as_deref_mut()
                .map(|posts| posts as &mut (dyn std::io::Write + Send)),
            hits,
            observer,
        }
    }
}

// NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:257-302
/// EXPERIMENT (LOSAT_X_BPQBLOCK): hands the caller the hit records of the blocks (`records`, to
/// its sink `hits`) and the values of their list (`list_values`, to its `observer`: the pattern
/// occurrences before the records, the subjects' values after them) once, as the search of all
/// queries hands them at its end: after the last block, or after the search again of the batches
/// before a failed one (`x_search_block_again`).
fn x_hand_block_records(
    hits: &mut Option<&mut crate::api::local_blast::HitsSink<'_>>,
    records: &mut Option<Vec<PairwiseHit>>,
    observer: &mut Option<&mut (dyn FormatObserver + Send)>,
    list_values: &mut super::x_query_blocks::XListValues,
) {
    let super::x_query_blocks::XListValues {
        subject_scores,
        phi_occurrences,
    } = std::mem::take(list_values);
    if let (Some(observer), Some(occurrences)) = (observer.as_deref_mut(), phi_occurrences) {
        observer.phi_occurrences(occurrences);
    }
    if let (Some(sink), Some(records)) = (hits.as_mut(), records.take()) {
        sink(std::sync::Arc::new(records));
    }
    if let (Some(observer), Some(scores)) = (observer.as_deref_mut(), subject_scores) {
        observer.subject_scores(scores);
    }
}

/// EXPERIMENT (LOSAT_X_BPQBLOCK): the block of the block search (`search_after_formatter`) whose
/// call failed in one of its batches: its index, its searched queries and the failure
/// (`ErrorAfterBatchReports`, naming the call's query of its batch).
type XFailedBlock = (
    usize,
    std::ops::Range<usize>,
    crate::blastinput::app::ErrorAfterBatchReports,
);

/// EXPERIMENT (LOSAT_X_BPQBLOCK): the search again of the block `index` (the searched queries
/// `block`) of the block search (`search_after_formatter`) whose call failed in one of its batches
/// (`failure`, `ErrorAfterBatchReports`, naming the call's query of its batch), on the run's
/// outputs `writers`, with the block's reports `block_reports`. NCBI's failure in a batch of the
/// block: NCBI wrote the reports of the batches before it (the blocks before and the block's own),
/// then the batch's reader messages and posts, then the error (its `CATCH_ALL`). The block's
/// batches before the failed one are searched again as one call, from the run's state at the
/// block's start (`x_mark`, `BlastpDatabase::restore_run`: the lookups, the loads' texts and the
/// models of the header reads that the failed call made are undone), as the search of all queries
/// searches the batches before a failed one again from the run's start (`restart_taxonomy`). That
/// search can fail at an earlier batch of the block (`-use_sw_tback`'s order of failures), which is
/// searched again in turn. The search again gives its hit records to the run's records of the
/// blocks before (`records`, where the caller takes them; with the values of their list,
/// `list_values`) and its HSPs to the caller's `observer` after the `hsps_before` of the blocks
/// before, as each block's call does. The failed batch (`XBlockFailure`), whose messages and error
/// the run writes next (`x_write_block_failure`).
#[allow(clippy::too_many_arguments)]
fn x_search_block_again<'r>(
    (index, block, failure): XFailedBlock,
    (args, subject_source, subject_label, pool): (
        &ResolvedBlastpArgs,
        BlastpSubjectSource<'_>,
        &str,
        &crate::utils::threading::SearchPool<'_>,
    ),
    (query_records, searched_queries, query_input, placements): (
        &[FastaRecord],
        &'r [FastaRecord],
        &'r seq_range::QueryInput,
        &seq_range::Placements,
    ),
    (batches, all_batches, x_repeat): (
        &crate::blastinput::query_batch::QueryBatches,
        &[seq_range::RangedBatch],
        bool,
    ),
    (database, mut x_mark): (Option<&database::BlastpDatabase>, Option<database::RunMark>),
    (records, list_values, observer, hsps_before): (
        &mut Option<Vec<PairwiseHit>>,
        &mut super::x_query_blocks::XListValues,
        &mut Option<&mut (dyn FormatObserver + Send)>,
        HspIndex,
    ),
    writers: &mut XBlockWriters<'_, '_>,
    block_reports: &dyn Fn(&std::ops::Range<usize>, bool, bool, bool) -> BlastpReports<'r>,
) -> Result<XBlockFailure> {
    // The block's call numbers its queries from the block's first: the run's numbering from here
    // on, for the failed batch's query and its UTF8String read alike (`write_failed_batch`).
    let mut failure = failure.in_run_from(block.start);
    let mut failed = failure.query.expect("a failure of a batch");
    let failed_start = loop {
        let (_, searched_start) = batches.start_of(failed);
        // As the search of all queries (`search_after_formatter`): a failed batch after the run's
        // first goes on from the state of the batches before alone (there `restart_taxonomy` and
        // their search again; here the block's mark, the state at the block's start, and the search
        // again of the block's batches before it), also where it is the block's first; the run's
        // first goes on from the failed search's.
        if searched_start > 0 {
            if let (Some(database), Some(mark)) = (database, x_mark.take()) {
                database.restore_run(mark);
                if searched_start > block.start {
                    x_mark = Some(database.run_mark());
                }
            }
        }
        if searched_start <= block.start {
            break searched_start;
        }
        let span = block.start..searched_start;
        let span_input = x_block_input_of(
            searched_queries,
            (query_input, all_batches, x_repeat),
            &span,
        );
        let mut found = Vec::new();
        let mut collect = |hits: std::sync::Arc<Vec<PairwiseHit>>| found.push(hits);
        let mut offset =
            observer
                .as_deref_mut()
                .map(|inner| super::x_query_blocks::XOffsetObserver {
                    inner,
                    base: hsps_before,
                    first_query: block.start,
                    list_values: &mut *list_values,
                });
        let mut span_outputs = writers.call(
            records
                .is_some()
                .then_some(&mut collect as &mut crate::api::local_blast::HitsSink<'_>),
            offset
                .as_mut()
                .map(|offset| offset as &mut (dyn FormatObserver + Send)),
        );
        let again = run_resolved_in_pool(
            args.clone(),
            &searched_queries[span.clone()],
            subject_source,
            "",
            subject_label,
            &mut span_outputs,
            pool,
            None,
            &BlastpRanges::searched(
                &query_records[span.clone()],
                &span_input,
                placements,
                span.start,
            ),
            // The failed batch's request (`-export_search_strategy`) follows the
            // reports of the batches before it (`NextRequest`).
            &BlastpReports {
                strategy_next: Some(NextRequest {
                    first_query: searched_start,
                    records: &searched_queries[batches.searched_span(failed)],
                    placement: query_input.placements.get(searched_start),
                }),
                ..block_reports(&span, index == 0, true, false)
            },
            x_lookup_ahead::XAheadBlock::none(),
        );
        drop(span_outputs);
        match again {
            Ok(()) => {
                x_append_block_hits(
                    records,
                    found,
                    u32::try_from(block.start).expect("a query index of the call fits q_idx"),
                );
                break searched_start;
            }
            Err(error) => {
                match error.downcast::<crate::blastinput::app::ErrorAfterBatchReports>() {
                    Ok(earlier) if earlier.query.is_some() => {
                        failure = earlier.in_run_from(block.start);
                        failed = failure.query.expect("checked above");
                    }
                    Ok(earlier) => return Err(earlier.into()),
                    Err(error) => return Err(error),
                }
            }
        }
    };
    Ok(XBlockFailure {
        failed,
        searched_start: failed_start,
        again: failed_start > block.start,
        failure,
    })
}

/// EXPERIMENT (LOSAT_X_BPQBLOCK): what the block search (`search_after_formatter`) writes of its
/// failed batch (`error`, the `XBlockFailure` of `x_search_block_again`) before the batch's error
/// ends the run, as the search of all queries writes it: the hit records of the blocks and of the
/// search again of the batches before the failed one (none where it is the run's first,
/// `x_hand_block_records`), then on the run's `outputs` the batch's messages and posts
/// (`x_write_failed_block_batch`). The error that ends the run: the batch's, or a write's.
fn x_write_block_failure(
    args: &ResolvedBlastpArgs,
    (subject_source, subject_label, outputs): (
        BlastpSubjectSource<'_>,
        &str,
        &mut ReportOutputs<'_>,
    ),
    run: (
        Option<&database::BlastpDatabase>,
        &crate::blastinput::query_batch::QueryBatches,
        &[FastaRecord],
        &seq_range::QueryInput,
    ),
    (records, list_values): (
        &mut Option<Vec<PairwiseHit>>,
        &mut super::x_query_blocks::XListValues,
    ),
    error: anyhow::Error,
) -> anyhow::Error {
    let failure = match error.downcast::<XBlockFailure>() {
        Ok(failure) => failure,
        Err(error) => return error,
    };
    if failure.searched_start > 0 {
        x_hand_block_records(
            &mut outputs.hits,
            records,
            &mut outputs.observer,
            list_values,
        );
    }
    match x_write_failed_block_batch(
        args,
        (subject_source, subject_label, outputs),
        run,
        &failure,
    ) {
        Ok(()) => failure.failure.error,
        Err(error) => error,
    }
}

/// EXPERIMENT (LOSAT_X_BPQBLOCK): the messages and posts of the block search's failed batch
/// (`failure`) on the run's `outputs` (`x_write_block_failure`), before its error.
fn x_write_failed_block_batch(
    args: &ResolvedBlastpArgs,
    (subject_source, subject_label, outputs): (
        BlastpSubjectSource<'_>,
        &str,
        &mut ReportOutputs<'_>,
    ),
    (database, batches, searched_queries, query_input): (
        Option<&database::BlastpDatabase>,
        &crate::blastinput::query_batch::QueryBatches,
        &[FastaRecord],
        &seq_range::QueryInput,
    ),
    failure: &XBlockFailure,
) -> Result<()> {
    let XBlockFailure {
        failed,
        searched_start,
        again,
        ref failure,
    } = *failure;
    // As the search of all queries (`search_after_formatter`): where no batch of the run was
    // searched before the failed one, the prologs' checks; the failed batch's request
    // (`-export_search_strategy`) where no search again released it, after the requests of the
    // blocks before; then its messages and posts (its error follows).
    if searched_start == 0 {
        write_first_failure_prologs(args, subject_source, subject_label, outputs)?;
    }
    if !again {
        if let Some(strategy) = args.strategy.as_ref() {
            let span = batches.searched_span(failed);
            super::archive::requests(
                subject_source.fasta(),
                args.lcase_masking,
                args.psi_search.as_ref().and_then(|psi| psi.request_pssm()),
            )
            .write(
                strategy,
                span.start,
                &searched_queries[span.clone()],
                query_input.placements.get(span.start),
            )?;
        }
    }
    let messages = batches.warnings[searched_start].as_slice();
    let failed_end = batches.searched_span(failed).end;
    write_failed_batch(args, outputs, database, messages, failed_end, failure)
}

// No NCBI counterpart: the failed batch of the block search, after the reports of the batches
// before it; it does not change any value NCBI computes.
/// The block search's failure in the batch of the searched query `failed`, whose first searched
/// query is `searched_start`, after the reports of the batches before it (`again`: the block's
/// batches before it were searched again, which released the batch's request):
/// `search_after_formatter` writes the batch's messages and posts and ends with `failure`'s error
/// (in the run's numbering, `ErrorAfterBatchReports::in_run_from`).
#[derive(Debug)]
struct XBlockFailure {
    failed: usize,
    searched_start: usize,
    again: bool,
    failure: crate::blastinput::app::ErrorAfterBatchReports,
}

impl std::fmt::Display for XBlockFailure {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        std::fmt::Display::fmt(&self.failure, f)
    }
}

impl std::error::Error for XBlockFailure {}

// No NCBI counterpart: appends one block's hit records with query-index offset `first_query`.
fn x_append_block_hits(
    all: &mut Option<Vec<PairwiseHit>>,
    found_groups: Vec<std::sync::Arc<Vec<PairwiseHit>>>,
    first_query: u32,
) {
    if let Some(records) = all.as_mut() {
        for found in found_groups {
            let found =
                std::sync::Arc::try_unwrap(found).unwrap_or_else(|shared| shared.as_ref().clone());
            records.extend(found.into_iter().map(|mut record| {
                record.hit.q_idx += first_query;
                record
            }));
        }
    }
}

// No NCBI counterpart: dispatches either pre-planned static blocks or dynamically closed
// compressed-table blocks through `x_ahead`.
fn x_run_block_mode(
    x_ahead: &mut x_lookup_ahead::XLookupAhead<'_, '_>,
    mode: XBlockRunMode,
    searched_queries: &[FastaRecord],
    all_batches: &[seq_range::RangedBatch],
    block_letters: usize,
    input_of: impl Fn(&std::ops::Range<usize>) -> seq_range::QueryInput,
    run_one_block: impl FnMut(
        usize,
        std::ops::Range<usize>,
        bool,
        x_lookup_ahead::XAheadBlock<'_>,
    ) -> Result<()>,
) -> Result<()> {
    match mode {
        XBlockRunMode::Static(blocks, _) => {
            x_ahead.run_static_blocks(&blocks, searched_queries, input_of, run_one_block)
        }
        XBlockRunMode::DynamicCompressed(initial) => x_ahead.run_compressed_blocks(
            initial.map(|b| *b),
            searched_queries,
            all_batches,
            block_letters,
            run_one_block,
        ),
        XBlockRunMode::Refused(error) => Err(error.into()),
    }
}

// No NCBI counterpart: chooses between pre-planned static blocks and in-build dynamic compressed
// block closing for `LOSAT_X_BPQBLOCK`; `Refused`: the allocator refused the first dynamic block's
// build (out of memory, item X-wasmcell of line RG-X), so the block search ends with that error
// where its first block would start.
enum XBlockRunMode {
    Static(Vec<std::ops::Range<usize>>, Vec<u64>),
    DynamicCompressed(Option<Box<x_lookup_ahead::XCompressedBlockBuilt>>),
    Refused(crate::cli::NativeError),
}

// No NCBI counterpart: resolves whether `blocks` run via in-build dynamic compressed closing
// (probing a single letter-window once and stashing its lookup in `x_initial_lookup` if all
// queries fit one block) or via static `x_word_blocks`.
#[allow(clippy::too_many_arguments)]
fn x_resolve_block_mode(
    args: &ResolvedBlastpArgs,
    searched_queries: &[FastaRecord],
    query_input: &seq_range::QueryInput,
    batch_size: u32,
    blocks: &[std::ops::Range<usize>],
    all_batches: &[seq_range::RangedBatch],
    block_letters: usize,
    pool: &crate::utils::threading::SearchPool<'_>,
    x_initial_lookup: &std::sync::Mutex<Option<x_lookup_ahead::XAheadLookup>>,
) -> Option<XBlockRunMode> {
    if x_cut_in_build(args) {
        if blocks.len() == 1 {
            let first = match x_lookup_ahead::x_build_next_compressed_block(
                args,
                searched_queries,
                all_batches,
                block_letters,
                pool,
                x_lookup_ahead::XCompressedBlockState::default(),
            )? {
                Ok(first) => first,
                Err(error) => return Some(XBlockRunMode::Refused(error)),
            };
            if first.block_range.end == searched_queries.len() {
                *x_initial_lookup.lock().unwrap_or_else(|e| e.into_inner()) = Some(first.lookup);
                return None;
            }
            return Some(XBlockRunMode::DynamicCompressed(Some(Box::new(first))));
        }
        return Some(XBlockRunMode::DynamicCompressed(None));
    }
    let (planned, words) = x_word_blocks(
        args,
        searched_queries,
        query_input,
        batch_size,
        blocks,
        pool,
    )
    .filter(|(blocks, _)| blocks.len() > 1)?;
    Some(XBlockRunMode::Static(planned, words))
}

// No NCBI counterpart: chooses LOSAT's blocks; it does not change any value NCBI computes.
/// EXPERIMENT (LOSAT_X_BPQBLOCK): the blocks of whole batches of `queries` (the searched queries of
/// `query_batches`, which are batches of the whole input) closed on their letters
/// (`x_query_blocks::x_query_blocks` with `x_bp_qblock`), where there is more than one block, or
/// where there is one block of letters that a table may still have to split:
/// - the standard table, whose words pass the most of a block (`x_aa_one_block_splits`; the
///   blocks are then closed on their words on the search's pool, `x_word_blocks`);
/// - the compressed table, only where `closed_in_build` (the block search, `x_query_block_plan`)
///   and `x_cut_in_build` (the table's build closes the block at a batch boundary, with no count
///   of its words before): one block of letters of more than one batch. The search of all queries
///   (`x_prelim_block_plan`, `closed_in_build` false) has no such rule: its compressed plans
///   split only on letters, as `x_aa_one_block_splits` (false for a compressed table) says.
///
/// `None` otherwise (the switch off, a batch the blocks cannot take).
fn x_batch_blocks(
    args: &ResolvedBlastpArgs,
    queries: &[FastaRecord],
    query_batches: &[seq_range::RangedBatch],
    closed_in_build: bool,
) -> Option<Vec<std::ops::Range<usize>>> {
    let block_letters = super::x_query_blocks::x_bp_qblock()?;
    let lengths: Vec<usize> = queries.iter().map(|record| record.seq().len()).collect();
    let blocks =
        super::x_query_blocks::x_query_blocks(query_batches, &lengths, block_letters, None)?;
    // The block search (`closed_in_build`) of the compressed table closes its blocks in their
    // build (`x_cut_in_build`), with no count before: any plan of more than one batch may split.
    let may_split = if closed_in_build && x_cut_in_build(args) {
        query_batches.len() > 1
    } else {
        x_aa_one_block_splits(args, queries, query_batches)
    };
    (blocks.len() > 1 || may_split).then_some(blocks)
}

// No NCBI counterpart: chooses LOSAT's path; it does not change any value NCBI computes.
/// Whether the block search closes the compressed table's blocks in their build
/// (`x_lookup_ahead::x_build_next_compressed_block`, the 4 B record fill), with no count of their
/// words before.
fn x_cut_in_build(args: &ResolvedBlastpArgs) -> bool {
    args.lookup_table_type == BlastpLookupTableType::CompressedAaLookupTable
        && x_bpclut_on()
        && x_bpffill_on()
}

// NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:215-219
// EXPERIMENT (LOSAT_X_BPQBLOCK): the blocks of the preliminary stage of the search of all queries
// (`run_call`'s `x_blocks`): the blocks of whole batches of `x_batch_blocks`, closed on their words
// on the search's pool (`x_word_blocks`), where there is more than one. Any report: the blocks
// write nothing, and the hit lists of all queries are joined before the redo and the reports, so
// the reports, their order and every error after the set-up are those of one table. The set-up's
// errors and refusals come before the first block: the call of all queries makes them, and a
// table's build refuses nothing (a compressed table takes as many overflow banks as its words
// need: approved exception Q-BANK). A split batch's chunks are searched after the blocks, in the
// call of all queries, as without blocks (`search_split_query_batches`). Only blastp:
// psiblast searches one query per batch (its `-in_pssm`, `-sum_stats` and rounds), and rpsblast
// scans with the database's table. It stays with the block search of every `-db` plan: the
// search of all queries still runs the reports and options that `x_query_block_plan` does not
// take (outfmt 10, 17, 18 and 20, `-query_loc`, a negative `-window_size`, a `run_local` call
// of several outputs with `-db`), whose
// lookup and diagonal tables this bounds to one block; without it their peak would rise.
// No NCBI counterpart: chooses LOSAT's blocks; it does not change any value NCBI computes.
fn x_prelim_block_plan(
    args: &ResolvedBlastpArgs,
    queries: &[FastaRecord],
    query_input: &seq_range::QueryInput,
    batch_size: u32,
    pool: &crate::utils::threading::SearchPool<'_>,
) -> Option<Vec<std::ops::Range<usize>>> {
    // An ungapped search plans no blocks (`args.ungapped`: its queries are not split either,
    // `search_split_query_batches`).
    if args.app != BlastpApp::Blastp
        || args.rps_search.is_some()
        || args.psi_search.is_some()
        || args.sum_stats
        || args.ungapped
    {
        return None;
    }
    let query_batches = query_input.batches(batch_size);
    // A negative `-window_size`: one block for each batch, whatever its letters.
    if args.window_size < 0 {
        let lengths: Vec<usize> = queries.iter().map(|record| record.seq().len()).collect();
        let blocks = super::x_query_blocks::x_query_blocks(&query_batches, &lengths, 0, None)?;
        return (blocks.len() > 1).then_some(blocks);
    }
    let blocks = x_batch_blocks(args, queries, &query_batches, false)?;
    let (blocks, _) = x_word_blocks(args, queries, query_input, batch_size, &blocks, pool)?;
    (blocks.len() > 1).then_some(blocks)
}

// No NCBI counterpart: the input records of a block of whole batches; it does not change any value
// NCBI computes.
/// EXPERIMENT (LOSAT_X_BPQBLOCK): the input records of `block`, whole batches of `query_batches`
/// (`x_prelim_block_plan`; the batches' searched queries follow each other, none empty): from the
/// input start of the batch whose searched queries start the block to the input end of the batch
/// whose searched queries end it.
fn x_block_input(
    query_batches: &[seq_range::RangedBatch],
    block: &std::ops::Range<usize>,
) -> std::ops::Range<usize> {
    let first =
        &query_batches[query_batches.partition_point(|batch| batch.searched.start < block.start)];
    let last =
        &query_batches[query_batches.partition_point(|batch| batch.searched.end < block.end)];
    assert!(
        first.searched.start == block.start && last.searched.end == block.end,
        "a block is whole batches of the call"
    );
    first.input.start..last.input.end
}

// NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:259-262
/// Checks LOSAT's refusal of a strategy file on a report stream where NCBI writes its first
/// request (`QueryBatches::first_request_end`), writing XML2/JSON prologs first if needed.
fn check_first_request_stream(
    args: &ResolvedBlastpArgs,
    batches: &crate::blastinput::query_batch::QueryBatches,
    subject_source: BlastpSubjectSource<'_>,
    subject_label: &str,
    outputs: &mut ReportOutputs<'_>,
) -> Result<()> {
    if batches.first_request_end().is_some() {
        let refused = crate::report::archive::strategy::StrategyExport::refused;
        if args.strategy.as_ref().is_some_and(refused) {
            write_pairwise_prologs(args, subject_source, subject_label, outputs, false)?;
        }
        crate::report::archive::strategy::check_report_stream(args.strategy.as_ref())?;
    }
    Ok(())
}

// No NCBI counterpart: chooses the fast whole-block input when no query repeats alter batch counts.
/// EXPERIMENT (LOSAT_X_BPQBLOCK): whether any searched query in the call has a repeat-adjusted
/// batch count (`query_batch::repeat_counted_input`), requiring `QueryInput::slice` per block.
fn x_has_repeat_counts(
    has_views: bool,
    batch_scope: Option<&crate::blastinput::query_batch::BatchScope>,
) -> bool {
    has_views
        || matches!(
            batch_scope,
            Some(crate::blastinput::query_batch::BatchScope::Repeats(_))
        )
}

// No NCBI counterpart: a block's part of the search's input; it does not change any value NCBI
// computes.
/// EXPERIMENT (LOSAT_X_BPQBLOCK): the input of the block of searched queries `range`: its slice of
/// `query_input` (whole batches of `query_batches`, `x_block_input`) where `repeat_counted`, else
/// `QueryInput::whole` of its queries. The block loop gives it to the block's search and, where
/// the build ahead acts, to the next block's build (`XLookupAhead::run_static_blocks`).
fn x_block_input_of(
    searched_queries: &[FastaRecord],
    (query_input, query_batches, repeat_counted): (
        &seq_range::QueryInput,
        &[seq_range::RangedBatch],
        bool,
    ),
    range: &std::ops::Range<usize>,
) -> seq_range::QueryInput {
    if repeat_counted {
        query_input.slice(x_block_input(query_batches, range))
    } else {
        seq_range::QueryInput::whole(&searched_queries[range.clone()])
    }
}

// EXPERIMENT (LOSAT_X_BPQBLOCK): whether the search of all queries passes the checks that refuse
// it before any row is written and that a block search would make only in the block that holds
// the cause, after the rows of the blocks before:
// - the diagonal table of all queries (`check_diag_table_window` in `call_setup::scan_shape`, with
//   the concatenated length of all queries; a block's is shorter);
// - the split of a long query batch (the refusals of `search_split_query_batches`).
// A search that passes them is refused by none of them in any block either: a block's batches are
// those of the whole input (`x_query_blocks.rs`).
// No NCBI counterpart: chooses LOSAT's path; it does not change any value NCBI computes.
fn x_block_search_refuses_nothing(
    args: &ResolvedBlastpArgs,
    _queries: &[FastaRecord],
    query_batches: &[seq_range::RangedBatch],
    lengths: &[usize],
) -> bool {
    use crate::algorithm::blastp::protein_query_split::{
        protein_chunk_would_be_split, split_protein_batch,
    };
    // `blastp_concatenated_query_length`: each query and the sentinel after it, but the last.
    let query_length = lengths
        .iter()
        .map(|&length| length as u64 + 1)
        .sum::<u64>()
        .saturating_sub(1);
    let Ok(query_length) = i32::try_from(query_length) else {
        return false;
    };
    let window = args.window_size;
    if crate::blastinput::app::check_diag_table_window(query_length, window, "BLASTP").is_err() {
        return false;
    }
    let Ok(sizes) = protein_query_split_sizes(10000) else {
        return false;
    };
    let searched_batches = || {
        query_batches
            .iter()
            .map(|batch| batch.searched.clone())
            .filter(|searched| !searched.is_empty())
    };
    for searched in searched_batches() {
        if let Some(chunks) = split_protein_batch(&lengths[searched], sizes) {
            if sizes.negative_chunk_size()
                || protein_chunk_would_be_split(&chunks, sizes)
                || chunks.iter().any(|chunk| chunk.queries.is_empty())
            {
                return false;
            }
        }
    }
    true
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_aux_priv.cpp:206-215
// NCBI reference (598d8ae6): c++/src/algo/blast/api/traceback_stage.cpp:208-211
// NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_aalookup.h:189,221-231
// EXPERIMENT (LOSAT_X_BPQBLOCK): the blocks' ends, found on the search's pool before the first
// block. With the compressed lookup table the blocks are closed also on their words
// (`x_query_blocks`; a batch's table has no more words than the batch's offsets add,
// `CompressedWordCount`, and takes as many overflow banks as they need: approved exception
// Q-BANK). A batch that NCBI splits has no table, and no block's table holds its words; each of
// its query chunks has a table of its own (`search_split_query_batches`). NCBI builds the table of one batch,
//   searches the batch and frees the table before the next batch (above), so its largest table is
//   that of the batch with the most words (of those it does not split, which have no table:
//   `CallTableWords`): a backbone cell has slots for four offsets whatever the
//   threshold (24 bytes with its count), and the words past them go to overflow cells of four (24
//   bytes). A block's table (`x_clut_direct.rs`: an entry of 4 bytes per word and per backbone cell)
//   is kept to the slots of that table: at most four words per backbone cell plus the words of the
//   batch with the most, so a block's finished table takes about the memory of NCBI's largest
//   table, not a multiple of it (the builder's own vectors, and at more than one thread the next
//   block's table built ahead, `x_lookup_ahead.rs`, come on top). At the default thresholds of
//   blastp-fast (word size 5, 20) and of word size 6 (21) a block of `LOSAT_X_BPQBLOCK` letters
//   holds fewer words (the backbone's slots dominate), and the blocks are those of the letters; at
//   those of word sizes 5 (19.3) and 7 (20.25) of `-task blastp` the words of a block of 50,000
//   letters come near the most, and a block can end one batch earlier; with a lowered threshold a
//   block holds one batch or a few.
// The batches are counted one by one, on the pool's threads when it has more than one, with one
// counter whose kept counts serve them all. Each block comes with its words (the sum of its
// batches'), the most appends of its table's build (`x_query_blocks::x_block_appends`).
// The standard table (`AaLookupTable`) has no overflow banks; its blocks are closed on their words
// too (`x_aa_word_blocks`, item SC8b), and come with their words, which bound the overflow entries
// of the block's table (the room of its build ahead, `x_lookup_ahead.rs` `x_room_of`; its builds
// reserve nothing).
// No NCBI counterpart: chooses LOSAT's path and blocks; it does not change any value NCBI computes.
fn x_word_blocks(
    args: &ResolvedBlastpArgs,
    queries: &[FastaRecord],
    query_input: &seq_range::QueryInput,
    batch_size: u32,
    blocks: &[std::ops::Range<usize>],
    pool: &crate::utils::threading::SearchPool<'_>,
) -> Option<(Vec<std::ops::Range<usize>>, Vec<u64>)> {
    use crate::algorithm::tblastx::lookup::compressed::{
        CompressedWordCount, COMPRESSED_HITS_PER_BACKBONE_CELL,
    };
    if args.lookup_table_type != BlastpLookupTableType::CompressedAaLookupTable {
        return Some(
            x_aa_word_blocks(args, queries, query_input, batch_size, pool)
                .unwrap_or_else(|| (blocks.to_vec(), Vec::new())),
        );
    }
    // The threshold as the table is built (`run_call`), with the words of the search's
    // matrix (`blastp_matrix_compressed_lookup` builds another matrix's table).
    let counter = CompressedWordCount::new_of(
        args.scoring.matrix,
        args.word_size,
        crate::core::blast_util::ncbi_int4_from_double(100.0 * args.threshold),
    )?;
    let query_batches = query_input.batches(batch_size);
    let lengths: Vec<usize> = queries.iter().map(|record| record.seq().len()).collect();
    // A batch that NCBI splits has no table, and no block's table holds its words
    // (`CallTableWords`): it counts no word.
    let tabled = CallTableWords::of(args, &query_batches, &lengths, false).ok()?;
    // The words of all letters of the queries: the lookup query
    // (`encode_protein_query_frame_with_seg`) has the same letters, and its lookup segments
    // (`build_lookup_segments_for_context`) leave out those that SEG or `-lcase_masking` mask, so
    // a block's table (or a chunk's) holds at most these words (all of them without masks).
    // Counting the masked letters too only closes such a block earlier and reserves room that its
    // table does not fill (`x_block_appends`) and never touches.
    fn letters(query: &EncodedProtein) -> &[u8] {
        &query.aa_seq[1..query.aa_seq.len() - 1]
    }
    let words = |searched: &std::ops::Range<usize>| {
        if !tabled.holds_batch(searched) {
            return 0;
        }
        let encoded: Vec<EncodedProtein> = queries[searched.clone()]
            .iter()
            .map(|record| encode_protein_sequence(record.seq()))
            .collect();
        counter.batch_words(&mut encoded.iter().map(letters))
    };
    let batch_words: Vec<u64> = x_each_batch_on(&query_batches, pool, &words);
    let most = (COMPRESSED_HITS_PER_BACKBONE_CELL as u64)
        .saturating_mul(counter.backbone_cells())
        .saturating_add(batch_words.iter().copied().max().unwrap_or(0));
    let blocks = super::x_query_blocks::x_query_blocks(
        &query_batches,
        &lengths,
        super::x_query_blocks::x_bp_qblock()?,
        Some((&batch_words, most)),
    )?;
    let block_words = x_block_words_of(&query_batches, &batch_words, &blocks);
    Some((blocks, block_words))
}

// No NCBI counterpart: the sums of `x_word_blocks` and `x_aa_word_blocks`; they change no value NCBI
// computes.
/// The words of each of `blocks`, from those of each of `query_batches` (`batch_words`). A block is
/// whole batches, in order (`x_query_blocks`).
fn x_block_words_of(
    query_batches: &[seq_range::RangedBatch],
    batch_words: &[u64],
    blocks: &[std::ops::Range<usize>],
) -> Vec<u64> {
    let mut block_words = vec![0u64; blocks.len()];
    let mut block = 0;
    for (batch, &words) in query_batches.iter().zip(batch_words) {
        while blocks[block].end < batch.searched.end {
            block += 1;
        }
        block_words[block] = block_words[block].saturating_add(words);
    }
    block_words
}

// No NCBI counterpart: where the counts of `x_word_blocks` run; it changes no value NCBI computes.
/// `each` of every batch's searched queries, in batch order: on the pool's threads when it has
/// more than one (with one counter, whose kept counts serve all batches), else on this thread.
fn x_each_batch_on<T: Send>(
    query_batches: &[seq_range::RangedBatch],
    pool: &crate::utils::threading::SearchPool<'_>,
    each: &(dyn Fn(&std::ops::Range<usize>) -> T + Sync),
) -> Vec<T> {
    #[cfg(all(
        feature = "parallel",
        any(not(target_arch = "wasm32"), feature = "wasm-threads")
    ))]
    if pool.enabled() && pool.threads() > 1 {
        return pool.install(|| {
            query_batches
                .par_iter()
                .map(|batch| each(&batch.searched))
                .collect()
        });
    }
    #[cfg(any(
        not(feature = "parallel"),
        all(target_arch = "wasm32", not(feature = "wasm-threads"))
    ))]
    let _ = pool;
    query_batches
        .iter()
        .map(|batch| each(&batch.searched))
        .collect()
}

// No NCBI counterpart: a floor of the most words of a block of the standard table
// (`x_aa_word_blocks`); it changes no value NCBI computes.
/// The words a block of the standard table may always hold: 2^22 (16 MiB of `Int4` offsets).
const X_AA_BLOCK_WORDS_FLOOR: u64 = 1 << 22;

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:346-357 (BlastAaLookupFinalize:
// a cell of at most AA_HITS_PER_CELL offsets keeps them in the backbone, a cell of more puts all of
// its offsets in the overflow array)
// EXPERIMENT (LOSAT_X_BPQBLOCK), item SC8b: the blocks of the standard table (`AaLookupTable`) closed
// also on their words, as the compressed table's (`x_word_blocks`). A query offset adds the cells
// T(s) of its word to the table (`XWideWordCount`: about 35 per letter for BLOSUM62's words of 3 at
// threshold 11, over a thousand for its words of 4), NCBI builds and frees the table of one batch at
// a time, and its largest table takes its backbone (cells of AA_HITS_PER_CELL offsets) and the
// overflow of the batch with the most words (of those it does not split, which have no table:
// `CallTableWords`). A block's table is kept to that: at most
// AA_HITS_PER_CELL words per backbone cell plus the words of the batch with the most, or
// `X_AA_BLOCK_WORDS_FLOOR` where that is more, so that a block of `LOSAT_X_BPQBLOCK` letters whose
// table takes at most 16 MiB of offsets ends on its letters (BLOSUM62's words of 2 and 3 at their
// default thresholds: below 2 million words in 50,000 letters, 7-9 MiB); a table of 4-letter words
// takes one batch or a few. A plan of one block of letters comes here too where its words pass the
// most (`x_aa_one_block_splits`). Each block comes with its words (the sum of its batches'), which
// bound its table's overflow entries. `None` where the word size has no counter (none of the
// standard table's).
// No NCBI counterpart: chooses LOSAT's blocks; it does not change any value NCBI computes.
fn x_aa_word_blocks(
    args: &ResolvedBlastpArgs,
    queries: &[FastaRecord],
    query_input: &seq_range::QueryInput,
    batch_size: u32,
    pool: &crate::utils::threading::SearchPool<'_>,
) -> Option<(Vec<std::ops::Range<usize>>, Vec<u64>)> {
    let counter = x_aa_word_counter(args)?;
    let query_batches = query_input.batches(batch_size);
    let lengths: Vec<usize> = queries.iter().map(|record| record.seq().len()).collect();
    // A batch that NCBI splits adds no word to a block's table (`CallTableWords`).
    let tabled = CallTableWords::of(args, &query_batches, &lengths, false).ok()?;
    let batch_words = x_each_batch_on(&query_batches, pool, &|searched| {
        if tabled.holds_batch(searched) {
            x_aa_batch_words(&counter, &queries[searched.clone()])
        } else {
            0
        }
    });
    let blocks = super::x_query_blocks::x_query_blocks(
        &query_batches,
        &lengths,
        super::x_query_blocks::x_bp_qblock()?,
        Some((&batch_words, x_aa_most_words(&counter, &batch_words))),
    )?;
    let block_words = x_block_words_of(&query_batches, &batch_words, &blocks);
    Some((blocks, block_words))
}

// No NCBI counterpart: the counts of `x_aa_word_blocks`; they change no value NCBI computes.
/// The words of `queries`' tables (`XWideWordCount::batch_words`): of all their letters, as the
/// compressed table's count in `x_word_blocks` (SEG and `-lcase_masking` only leave words out).
fn x_aa_batch_words(
    counter: &crate::algorithm::tblastx::lookup::x_pair_lut::x_pair_lut_wide::XWideWordCount,
    queries: &[FastaRecord],
) -> u64 {
    let encoded: Vec<EncodedProtein> = queries
        .iter()
        .map(|record| encode_protein_sequence(record.seq()))
        .collect();
    let mut letters = encoded
        .iter()
        .map(|query| &query.aa_seq[1..query.aa_seq.len() - 1]);
    counter.batch_words(&mut letters)
}

// No NCBI counterpart: the most words of a block (`x_aa_word_blocks`); it changes no value NCBI
// computes.
/// AA_HITS_PER_CELL words per backbone cell plus the words of the batch with the most (NCBI's
/// largest table), or `X_AA_BLOCK_WORDS_FLOOR` where that is more.
fn x_aa_most_words(
    counter: &crate::algorithm::tblastx::lookup::x_pair_lut::x_pair_lut_wide::XWideWordCount,
    batch_words: &[u64],
) -> u64 {
    (crate::algorithm::tblastx::lookup::AA_HITS_PER_CELL as u64)
        .saturating_mul(counter.backbone_cells())
        .saturating_add(batch_words.iter().copied().max().unwrap_or(0))
        .max(X_AA_BLOCK_WORDS_FLOOR)
}

// No NCBI counterpart: the counter of the standard table's blocks, kept for the process; it changes
// no value NCBI computes.
/// The counter of `args`' standard table (its matrix, word size and threshold as
/// `blastp_aa_lookup` builds the table), kept with its counts for the next call of the same
/// search (`x_aa_one_block_splits` counts in the plan, `x_aa_word_blocks` again on the pool).
fn x_aa_word_counter(
    args: &ResolvedBlastpArgs,
) -> Option<Arc<crate::algorithm::tblastx::lookup::x_pair_lut::x_pair_lut_wide::XWideWordCount>> {
    use crate::algorithm::tblastx::lookup::x_pair_lut::x_pair_lut_wide::XWideWordCount;
    type Kept = Option<((ScoringMatrix, usize, i32), Arc<XWideWordCount>)>;
    static KEPT: std::sync::Mutex<Kept> = std::sync::Mutex::new(None);
    let key = (
        args.scoring.matrix,
        args.word_size,
        crate::core::blast_util::ncbi_int4_from_double(args.threshold),
    );
    let mut kept = KEPT
        .lock()
        .unwrap_or_else(std::sync::PoisonError::into_inner);
    if let Some((kept_key, counter)) = kept.as_ref() {
        if *kept_key == key {
            return Some(Arc::clone(counter));
        }
    }
    let counter = Arc::new(XWideWordCount::new(key.0, key.1, key.2)?);
    *kept = Some((key, Arc::clone(&counter)));
    Some(counter)
}

// No NCBI counterpart: whether the block search's plan goes on with one block of letters; it
// changes no value NCBI computes.
/// Whether the queries' one block of letters (`x_query_block_plan`) would be split on its words
/// (`x_aa_word_blocks`): the standard table's words of all the queries pass the most. Not counted
/// where they cannot: a word adds at most every cell of the alphabet's words of its length (the
/// cells T(s) are distinct), so letters whose number times those cells is at most the floor
/// (`X_AA_BLOCK_WORDS_FLOOR`) never pass it.
fn x_aa_one_block_splits(
    args: &ResolvedBlastpArgs,
    queries: &[FastaRecord],
    query_batches: &[seq_range::RangedBatch],
) -> bool {
    if args.lookup_table_type != BlastpLookupTableType::AaLookupTable {
        return false;
    }
    let letters: u64 = queries.iter().map(|record| record.seq().len() as u64).sum();
    let cells = (crate::algorithm::tblastx::lookup::LOOKUP_ALPHABET_SIZE as u64)
        .saturating_pow(args.word_size as u32);
    if letters.saturating_mul(cells) <= X_AA_BLOCK_WORDS_FLOOR {
        return false;
    }
    let Some(counter) = x_aa_word_counter(args) else {
        return false;
    };
    // A batch that NCBI splits adds no word to the table (`CallTableWords`).
    let lengths: Vec<usize> = queries.iter().map(|record| record.seq().len()).collect();
    let Ok(tabled) = CallTableWords::of(args, query_batches, &lengths, false) else {
        return false;
    };
    let batch_words: Vec<u64> = query_batches
        .iter()
        .map(|batch| match queries.get(batch.searched.clone()) {
            Some(queries) if tabled.holds_batch(&batch.searched) => {
                x_aa_batch_words(&counter, queries)
            }
            _ => 0,
        })
        .collect();
    batch_words.iter().sum::<u64>() > x_aa_most_words(&counter, &batch_words)
}

// EXPERIMENT (LOSAT_X_BPQBLOCK): the outfmt 0 report of the search of all queries refuses a
// subject title that LOSAT does not write as NCBI where the report shows the subject
// (`check_shown_subject_titles`), before it writes anything; a block search would have written the reports of the blocks before. So with outfmt 0
// and `-subject` the blocks are searched only when no subject's title is refused (with `-db` each
// block's call checks the titles it shows, decision X-98-1). Tested on the pool before the first block, in groups of
// consecutive subjects on its threads when it has more than one; the outcome is whether all pass.
// No NCBI counterpart: chooses LOSAT's path; it does not change any value NCBI computes.
fn x_block_shown_titles_allowed(
    subject_records: &[FastaRecord],
    pool: &crate::utils::threading::SearchPool<'_>,
) -> bool {
    let allowed = |subjects: std::ops::Range<usize>| {
        check_shown_subject_titles(subjects, subject_records).is_ok()
    };
    #[cfg(all(
        feature = "parallel",
        any(not(target_arch = "wasm32"), feature = "wasm-threads")
    ))]
    if pool.enabled() && pool.threads() > 1 {
        let group = subject_records.len().div_ceil(pool.threads()).max(1);
        return pool.install(|| {
            (0..subject_records.len())
                .into_par_iter()
                .step_by(group)
                .all(|start| allowed(start..(start + group).min(subject_records.len())))
        });
    }
    let _ = pool;
    allowed(0..subject_records.len())
}

/// The `Database:` text of the pairwise reports of a local `-subject` search
/// (`report::pairwise::scan_mode_definition_bytes` of `blastp_subject_tag`).
fn blastp_database_name(args: &ResolvedBlastpArgs, subject_label: &str) -> Vec<u8> {
    crate::report::pairwise::scan_mode_definition_bytes(&blastp_subject_tag(args, subject_label))
}

// NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:242-243
// NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:497-499
/// The subject tag of the formatter (`m_SubjectTag`): `subject_label`, or the `-subject`
/// argument; psiblast makes its formatter without one (the default `kEmptyStr`).
fn blastp_subject_tag(args: &ResolvedBlastpArgs, subject_label: &str) -> Vec<u8> {
    match args.app {
        // NCBI reference (598d8ae6): c++/src/app/blast/rpsblast_app.cpp:182-184
        BlastpApp::Psiblast | BlastpApp::Deltablast | BlastpApp::Rpsblast => Vec::new(),
        BlastpApp::Blastp if subject_label.is_empty() => {
            crate::utils::os_bytes::os_str_bytes(args.subject.as_os_str()).into_owned()
        }
        BlastpApp::Blastp => subject_label.as_bytes().to_vec(),
    }
}

// NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:253-259
// NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:506, 340
// NCBI reference (598d8ae6): c++/src/app/blast/rpsblast_app.cpp:191-199
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:118-119
/// Writes the prologs of the formats (`PrintProlog`). `before_search`: the outfmt 0 to 4 prolog
/// (`blastp_pairwise_view_of`) and outfmt 20's line of the field names
/// (`report::tabular::write_field_names`; its formatter's warning came before, `write_prolog`) of
/// every sink (a library `File` sink is kept for the run, `api::local_blast::KeptFile`), where NCBI
/// writes them in blastp, psiblast and rpsblast: before the first query batch is read (the command
/// line reads its queries after them, `write_prolog`) and its search strategy request, so that the
/// prolog's error (a malformed `./.ncbirc` under `-html`) and a failed write end the run there,
/// before LOSAT's refusal of a strategy file on the report stream; written through
/// `cli::NcbiOstream::sink` and flushed as NCBI flushes its stream (the outfmt 0 prolog's
/// `NcbiEndl` pair, the destructor of outfmt 20's formatter). Otherwise, for a run that stops at
/// its first query batch, the prologs that come with the first report, written and flushed: the
/// start of the XML2 and JSON documents. A format that failed alone before (the `-db` list's sums)
/// has none, as its run alone ended there.
fn write_pairwise_prologs(
    args: &ResolvedBlastpArgs,
    subject_source: BlastpSubjectSource<'_>,
    subject_label: &str,
    outputs: &mut ReportOutputs<'_>,
    before_search: bool,
) -> Result<()> {
    let (num_sequences, total_letters) = subject_source.shown_totals();
    let pairwise_database = subject_source.database().map(|database| {
        with_domain_database(
            args,
            database.pairwise_database_masked(args.db_mask_resolved.as_ref()),
        )
    });
    for format in outputs.formats.iter_mut() {
        if format.refusal.refused() {
            continue;
        }
        let number = crate::blastinput::app::parse_formatting_string(format.outfmt)?.number;
        if blastp_pairwise_view_of(number).is_some() {
            if !before_search {
                continue;
            }
            let mut writer = crate::cli::NcbiOstream::sink(&mut format.sink)?;
            crate::report::pairwise::write_blastp_pairwise_prolog(
                &mut writer,
                crate::wording::REPORT_VERSION,
                args.report_program(),
                &blastp_database_name(args, subject_label),
                num_sequences,
                total_letters,
                pairwise_database.as_ref(),
                args.html.as_deref().map(|links| {
                    let posts = crate::report::query_warnings::html_posts_sink(
                        outputs.html_posts.as_deref_mut(),
                        &mut *outputs.diagnostics,
                    );
                    (links, posts as &mut dyn Write)
                }),
            )?;
            writer.flush()?;
        } else if before_search {
            // Outfmt 20's line of the field names (the format's number first: the other formats
            // parse no field list here); the other formats' prologs come with the first report.
            let spec = (number
                == crate::blastinput::app::output_format::COMMA_SEPARATED_VALUES_WITH_HEADER)
                .then(|| super::tabular::custom_tabular_spec(format.outfmt, args.app))
                .flatten();
            if let Some(spec) = spec {
                crate::report::tabular::write_field_names(
                    spec,
                    crate::blastinput::app::Program::Blastp,
                    &mut format.sink,
                )?;
            }
        } else if let Some(kind) = blastp_xml2_kind(format.outfmt) {
            // The XML2 and JSON documents start with their prolog too.
            let mut writer = format.sink.open()?;
            writer.write_all(&crate::report::blast_xml2::framing::prolog_bytes(kind))?;
            writer.flush()?;
        }
    }
    Ok(())
}

// NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:253
/// The prologs where a query batch fails before any batch of the run was searched (they come with
/// the first report, `write_pairwise_prologs`), then the end of a call whose formats have all
/// failed alone at their prologs' checks, as each one's run alone
/// (`ReportOutputs::end_if_all_failed`): one form for the search of all queries and the block
/// search (`x_write_block_failure`).
fn write_first_failure_prologs(
    args: &ResolvedBlastpArgs,
    subject_source: BlastpSubjectSource<'_>,
    subject_label: &str,
    outputs: &mut ReportOutputs<'_>,
) -> Result<()> {
    write_pairwise_prologs(args, subject_source, subject_label, outputs, false)?;
    outputs.end_if_all_failed()
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:185-193
/// `database`, the `-db` database of the outfmt 0 prolog and epilog, with the domain database of
/// deltablast's `-show_domain_hits` that they show before it (`DeltaRun::shown_database`).
fn with_domain_database(
    args: &ResolvedBlastpArgs,
    mut database: crate::report::pairwise::PairwiseDatabase,
) -> crate::report::pairwise::PairwiseDatabase {
    database.domain = args.delta.as_deref().and_then(DeltaRun::shown_database);
    database
}

// NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:253-259,294-295
// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:1322-1325
/// The reports of a run without a query batch: the outfmt 0 epilog (after the prolog that the
/// search wrote before, `write_pairwise_prologs`), the outfmt 7 count of 0 queries, nothing for
/// outfmt 6.
fn write_reports_without_queries(
    args: &ResolvedBlastpArgs,
    subject_source: BlastpSubjectSource<'_>,
    subject_label: &str,
    outputs: &mut ReportOutputs<'_>,
) -> Result<()> {
    let (num_sequences, total_db_len) = subject_source.shown_totals();
    let pairwise_database = subject_source.database().map(|database| {
        with_domain_database(
            args,
            database.pairwise_database_masked(args.db_mask_resolved.as_ref()),
        )
    });
    for format in outputs.formats.iter_mut() {
        // A format that failed alone before writes nothing more (`FormatRefusal`).
        if format.refusal.refused() {
            continue;
        }
        // A Seq-annot format writes nothing without a query. BLAST XML writes the epilog's end
        // of line alone: `m_Outfile` gets `m_BlastXMLIncremental->m_SerialXmlEnd` and `endl`, with the
        // end of the document empty (blast_format.cpp:2242-2243).
        // The archive writes one document per batch: none without a query batch.
        if blastp_seqalign_format(format.outfmt).is_some() || blastp_is_archive(format.outfmt) {
            format.sink.open()?.flush()?;
            continue;
        }
        if blastp_is_xml(format.outfmt) {
            let mut writer = format.sink.open()?;
            writer.write_all(b"\n")?;
            writer.flush()?;
            continue;
        }
        // The custom tabular reports: outfmt 7's count of 0 queries
        // (`tabular::write_tabular_without_queries`; outfmt 20's line of the field names came
        // before, `write_pairwise_prologs`).
        if let Some(spec) = super::tabular::custom_tabular_spec(format.outfmt, args.app) {
            let taxdb_found = spec.checks_taxdb()
                && match subject_source.database() {
                    Some(database) => database.taxdb_found(),
                    None => args.subject_taxdb_found,
                };
            let mut writer = crate::cli::NcbiOstream::sink(&mut format.sink)?;
            super::tabular::write_tabular_without_queries(
                spec,
                taxdb_found,
                args.report_program(),
                &mut writer,
                &mut *outputs.diagnostics,
            )?;
            writer.flush()?;
            continue;
        }
        // The XML2 and JSON documents write the prolog and the epilog without a query
        // (`PrintProlog`, `PrintEpilog`: an empty pipe), and nothing for a query file that is
        // empty (`Query is Empty!`, before the formatter).
        if let Some(kind) = blastp_xml2_kind(format.outfmt) {
            let sink = format.sink.side_files().cloned();
            let mut writer = format.sink.open()?;
            let mut bytes = Vec::new();
            crate::report::blast_xml2::Xml2Document::for_run(
                kind,
                false,
                args.out.as_deref(),
                sink.as_ref(),
            )
            .epilog(&mut bytes)?;
            writer.write_all(&bytes)?;
            writer.flush()?;
            continue;
        }
        // Outfmt 1 to 4 write what outfmt 0 writes without a query.
        let view = blastp_query_anchored_view(format.outfmt);
        let outfmt = match view {
            Some(_) => OutputFormat::Pairwise,
            None => blastp_text_format(format.outfmt).map_err(anyhow::Error::msg)?,
        };
        let mut writer = crate::cli::NcbiOstream::sink(&mut format.sink)?;
        match outfmt {
            OutputFormat::Pairwise => {
                let report = BlastpPairwiseReport {
                    version: crate::wording::REPORT_VERSION.to_string(),
                    database_name: blastp_database_name(args, subject_label),
                    database_num_sequences: num_sequences,
                    database_total_letters: total_db_len,
                    // NCBI reference (598d8ae6): c++/src/app/blast/rpsblast_app.cpp:194-229
                    // rpsblast's options name a matrix once a query batch's search has set it up
                    // (`CreateRpsStructures`): without a batch the epilog's matrix name is null
                    // (`write_matrix_line`).
                    matrix_name: args.rps_search.is_none().then(|| args.matrix_bytes.clone()),
                    gap_open: args.scoring.gap_open,
                    gap_extend: args.scoring.gap_extend,
                    word_threshold: args.threshold,
                    window_size: args.window_size,
                    // None for an ungapped search, whose gap costs NCBI does not read
                    // (`call_setup::gapped_block`).
                    gapped_karlin: call_setup::gapped_block(args).unwrap_or_default(),
                    gumbel: if args.has_gumbel() {
                        Some(
                            lookup_protein_gumbel_params(&args.scoring, total_db_len).context(
                                "missing NCBI gumbel parameters for supported blastp scoring",
                            )?,
                        )
                    } else {
                        None
                    },
                    gapped: !args.ungapped,
                    show_linked_set_size: false,
                    num_descriptions: args.num_descriptions,
                    num_alignments: args.num_alignments,
                    ancillary: None,
                };
                // (A report without queries writes no alignment and no table: the line length
                // and the sorts are those of outfmt 0, `ResolvedBlastpArgs`.)
                let config = PairwiseConfig {
                    line_length: args.formatting.line_length(),
                    show_frame: false,
                    program: args.report_program().to_string(),
                    protein_matrix: args.scoring.matrix,
                    sort: args.sort,
                    view: view.unwrap_or_default(),
                    html: args
                        .html
                        .as_ref()
                        .map(|links| crate::report::html_ids::HtmlReport::new(links, [])),
                    unreadable_query: None,
                    section: None,
                    unconverted: None,
                    global: false,
                    table_values: Vec::new(),
                    seq_scores: Vec::new(),
                    row_ranges: Vec::new(),
                    strandless_query_rows: Vec::new(),
                    unlettered_segments: Vec::new(),
                    seq_align_ids: Vec::new(),
                    sorted_hits_stand: false,
                    rows_nucleotide: None,
                };
                // No query writes warnings, and the search wrote the prolog before
                // (`write_pairwise_prologs`): the epilog alone.
                write_blastp_pairwise_report(
                    &[],
                    &mut writer,
                    &config,
                    &[],
                    &[],
                    SubjectTitles::NONE,
                    &[],
                    &[],
                    &report,
                    None,
                    pairwise_database.as_ref(),
                    None,
                    None,
                    true,
                    None,
                    &crate::report::db_subject::HitLoads::default(),
                )?;
            }
            OutputFormat::TabularWithComments => {
                writeln!(writer, "# BLAST processed 0 queries")?;
            }
            OutputFormat::Tabular => {}
        }
        writer.flush()?;
    }
    Ok(())
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/local_blast.cpp:240-251
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_message.c:227-229
/// The error of a query batch's search that fails in its setup or preliminary stage (a database
/// without sequences, a sequence file that is missing or unreadable, RPS-BLAST's files, the
/// average subject length without the Gumbel block): NCBI has written the outfmt 0 prolog and
/// read the batch (its reader's messages) when the batch's search fails with `BLAST engine error:
/// <text>`, exit status 3. LOSAT searches all batches together, so the failure is the first
/// searched batch's: the call's first batch, or, when that batch holds invalid queries only,
/// which NCBI does not search (local_blast.cpp:177-180), a later one, after the reports of the
/// batches before it, every format's (`reports_then_batch_error`; NCBI 2.17.0 blastp
/// `BATCH_SIZE=1`, an all-X query before tk, with `-subject` of `MK`, ``, `` and `-searchsp 1000`,
/// or `-db` of an empty database: outfmt 0 and 7, exit 3, line PS DECISIONS 28 and 30; `OLD_FSC`
/// and `BATCH_SIZE=1` with two all-X queries before a valid one, blastp `-subject` of `MK`, ``, ``
/// (outfmt 0, 5, 7 and 11) and rpsblast's `n1000rps` (outfmt 0, 5 and 7): exit 3, line RG item
/// bp-SF2). `first_batch` is an error of the
/// call's first batch whatever its queries' validity: a split query's chunk (its batch is
/// searched; its call has no search strategy requests, `search_split_query_batches` writes them),
/// or RPS-BLAST's files, which NCBI sets up before it checks the batch's queries
/// (`rps_hooks::RpsEngineError`). `database_name` is empty for a subject set.
#[allow(clippy::too_many_arguments)]
fn preliminary_search_error(
    args: &ResolvedBlastpArgs,
    query_records: &[FastaRecord],
    subject_source: BlastpSubjectSource<'_>,
    subject_label: &str,
    outputs: &mut ReportOutputs<'_>,
    pool: &crate::utils::threading::SearchPool<'_>,
    ranges: &BlastpRanges<'_>,
    reports: &BlastpReports<'_>,
    query_batches: &[seq_range::RangedBatch],
    query_batch_skipped: &[bool],
    first_batch: bool,
    database_name: &[u8],
    text: &[u8],
) -> anyhow::Error {
    // A block's search beside the block before's final stage writes nothing (`x_staged`).
    if reports.x_staged {
        return crate::blastinput::app::engine_error(text);
    }
    if !(first_batch || query_batch_skipped.first() == Some(&false)) {
        // The call's first searched batch, which meets the error: a batch with a valid context
        // (no other batch's search reads the subjects or sets them up).
        let Some(batch) = query_batches
            .iter()
            .find(|batch| !batch.searched.is_empty() && !query_batch_skipped[batch.searched.start])
        else {
            let searched = if database_name.is_empty() {
                "the subjects".to_string()
            } else {
                format!("the database {}", String::from_utf8_lossy(database_name))
            };
            return anyhow::anyhow!(
                "a search of {searched} that fails with NCBI BLAST+'s error \"{}\" without a query batch that NCBI BLAST+ searches is not supported by LOSAT's {}",
                crate::wording::quoted_ncbi_message(text),
                args.program_name()
            );
        };
        return reports_then_batch_error(
            args,
            query_records,
            subject_source,
            subject_label,
            outputs,
            pool,
            ranges,
            reports,
            batch,
            crate::blastinput::app::engine_error(text),
        );
    }
    first_batch_error(
        args,
        subject_source,
        subject_label,
        outputs,
        reports,
        query_batches,
        crate::blastinput::app::engine_error(text),
    )
}

/// The `error` of the search of the call's first batch, after what NCBI writes before it searches
/// the batch: the outfmt 0 prolog, the batch's search strategy request, its reader's messages and
/// its database's posts (`preliminary_search_error`).
fn first_batch_error(
    args: &ResolvedBlastpArgs,
    subject_source: BlastpSubjectSource<'_>,
    subject_label: &str,
    outputs: &mut ReportOutputs<'_>,
    reports: &BlastpReports<'_>,
    query_batches: &[seq_range::RangedBatch],
    error: anyhow::Error,
) -> anyhow::Error {
    let written = (|| -> Result<()> {
        // The prologs of the first report (EXPERIMENT (LOSAT_X_BPQBLOCK): a block after the first
        // of the block search follows those that the first block wrote).
        if reports.x_prolog {
            write_pairwise_prologs(args, subject_source, subject_label, outputs, false)?;
        }
        // The failed batch's search strategy request: the call's first, whose search fails; it is
        // written after the prologs, and NCBI's posts of the bytes replaced in it after the
        // batch's reader messages.
        if let (Some(call), Some(batch)) = (
            reports.call_requests,
            query_batches
                .iter()
                .find(|batch| !batch.searched.is_empty()),
        ) {
            call.end_at(batch.searched.end)?;
        }
        if let Some(first_batch_messages) = reports.reader_warnings.first() {
            outputs.diagnostics.write_all(first_batch_messages)?;
        }
        write_request_posts(args, &mut *outputs.diagnostics)?;
        // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbimpl.cpp:300-313
        // The lines of the database's OID list where the failed search's first request of OIDs
        // built it (`SeqDb::start_search_scan`; a read of the search that fails, none for a
        // failure of the set-up before), or of RPS-BLAST's opening of the database for the batch,
        // which comes before it reads its files: after the request's posts, before the error
        // (probes of line DBID dlz-alias-sl).
        if let Some(database) = subject_source.database() {
            database
                .failed_batch_posts(args.domain_formatter.is_some(), true)
                .write(&mut *outputs.diagnostics, args.archive.as_ref())?;
        }
        Ok(())
    })();
    match written {
        Ok(()) => error,
        Err(error) => error,
    }
}

// NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:515-560
/// psiblast `-phi_pattern` (item PS8a): NCBI's engine error of query `query`'s PHI-BLAST setup
/// (`phi_hooks::PhiStart::EngineError`). psiblast searches one query with letters per batch, and
/// PHI-BLAST searches every batch (`phi_hooks::phi_lookup`): the first batch's error follows the
/// prolog (`preliminary_search_error`); a later batch's follows the reports of the batches before
/// it, without the epilog (`reports_then_batch_error`).
#[allow(clippy::too_many_arguments)]
fn phi_setup_error(
    args: &ResolvedBlastpArgs,
    query_records: &[FastaRecord],
    subject_source: BlastpSubjectSource<'_>,
    subject_label: &str,
    outputs: &mut ReportOutputs<'_>,
    pool: &crate::utils::threading::SearchPool<'_>,
    ranges: &BlastpRanges<'_>,
    reports: &BlastpReports<'_>,
    query_batches: &[seq_range::RangedBatch],
    query_batch_skipped: &[bool],
    query: usize,
    text: &str,
) -> anyhow::Error {
    let batch = query_batches
        .iter()
        .find(|batch| batch.searched.contains(&query))
        .expect("every query is in a batch");
    let first_searched = query_batches
        .iter()
        .find(|batch| !batch.searched.is_empty());
    // Not reached for the first batch, whose error `split_steps::first_batch_setup` reports.
    if first_searched.is_none_or(|first| first.searched.start == batch.searched.start) {
        return preliminary_search_error(
            args,
            query_records,
            subject_source,
            subject_label,
            outputs,
            pool,
            ranges,
            reports,
            query_batches,
            query_batch_skipped,
            true,
            b"",
            text.as_bytes(),
        );
    }
    reports_then_batch_error(
        args,
        query_records,
        subject_source,
        subject_label,
        outputs,
        pool,
        ranges,
        reports,
        batch,
        crate::blastinput::app::engine_error(text.as_bytes()),
    )
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_options_local_priv.hpp:1718-1725
/// The `EffectiveSearchSpace` option of the call's batch whose first query is `first` (BLASTP has
/// one context per query): its context's search space (`SplitQuery_SetEffectiveSearchSpace`), or
/// for a context that is not valid `-searchsp` (0 without it). The archive's
/// (`FirstContext::context0_space`) and the search strategy's (`CallRequests::set_searched`).
fn context0_search_space(
    query_valid: &[bool],
    searchsp: Option<i64>,
    exact_search_spaces: &[Option<i64>],
    search_spaces: &[SearchSpace],
    first: usize,
) -> i64 {
    if !query_valid[first] {
        return searchsp.unwrap_or(0);
    }
    exact_search_spaces[first].unwrap_or(search_spaces[first].effective_space.round() as i64)
}

/// The batch's context 0 as the `EffectiveSearchSpace` option of the archive and the search
/// strategy reads it (`archive::RequestLength::space`): its search space
/// (`context0_search_space`) and its query length, 0 for a context that is not valid.
fn context0_searched(
    contexts: &[QueryContext],
    query_valid: &[bool],
    searchsp: Option<i64>,
    exact_search_spaces: &[Option<i64>],
    search_spaces: &[SearchSpace],
    first: usize,
) -> crate::report::archive::SearchedContext0 {
    crate::report::archive::SearchedContext0 {
        space: context0_search_space(
            query_valid,
            searchsp,
            exact_search_spaces,
            search_spaces,
            first,
        ),
        query_length: if query_valid[first] {
            contexts[first].aa_len as i64
        } else {
            0
        },
    }
}

/// What the blocks and statistics of a batch's first query are made of (`FirstContexts::first_context`).
struct FirstContexts<'a> {
    contexts: &'a [QueryContext],
    query_valid: &'a [bool],
    searchsp: Option<i64>,
    exact_search_spaces: &'a [Option<i64>],
    search_spaces: &'a [SearchSpace],
    /// RPS-BLAST's `EffectiveSearchSpace` option of each batch, by its first query
    /// (`rps_request_spaces`); `None` otherwise.
    request_spaces: Option<&'a [Option<i64>]>,
    /// rpsblast's gapped K per query (`rps_search::engine::batch_gapped_k`); `None` otherwise.
    rps_gapped_k: Option<&'a [f64]>,
    gapped_params: crate::stats::KarlinParams,
    ungapped: bool,
}

impl FirstContexts<'_> {
    /// The blocks and statistics of the batch whose first query is `first` (BLASTP has one
    /// context per query): `-1` triples for a query without a valid context, and for the gapped
    /// block of an ungapped search.
    fn first_context(&self, first: usize) -> super::archive::FirstContext {
        let context0 = context0_searched(
            self.contexts,
            self.query_valid,
            self.searchsp,
            self.exact_search_spaces,
            self.search_spaces,
            first,
        );
        // rpsblast's option is the space its last search unit leaves in the options handle.
        let option_space = self
            .request_spaces
            .and_then(|spaces| spaces[first])
            .unwrap_or(context0.space);
        if !self.query_valid[first] {
            return super::archive::FirstContext {
                karlin: None,
                search_space: 0,
                length_adjustment: 0,
                context0_space: option_space,
                context0_length: context0.query_length,
            };
        }
        // rpsblast's first query of a batch has its profile's K (`RPS_K_MULT` times the `.aux`
        // value, `rps_search::engine::batch_gapped_k`), the others the table's.
        let mut gapped = self.gapped_params;
        if let Some(k) = self.rps_gapped_k {
            gapped.k = k[first];
        }
        super::archive::FirstContext {
            karlin: Some((
                self.contexts[first].karlin_params,
                (!self.ungapped).then_some(gapped),
            )),
            search_space: context0.space,
            length_adjustment: self.search_spaces[first].length_adjustment,
            context0_space: option_space,
            context0_length: context0.query_length,
        }
    }
}

/// rpsblast's `EffectiveSearchSpace` option of each batch (by its first query `first` of
/// `firsts`), the space its last search unit leaves in the options handle
/// (`rps_hooks::request_space`); `None` for another search.
fn rps_request_spaces(
    firsts: impl Iterator<Item = usize>,
    rps_units: Option<&crate::algorithm::rps_search::volumes::RpsUnits>,
    args: &ResolvedBlastpArgs,
    contexts: &[QueryContext],
    gapped_params: &KarlinParams,
) -> Result<Option<Vec<Option<i64>>>> {
    let Some(units) = rps_units else {
        return Ok(None);
    };
    let mut spaces = vec![None; contexts.len()];
    for first in firsts {
        spaces[first] = Some(rps_hooks::request_space(
            units,
            args,
            &contexts[first],
            gapped_params,
        )?);
    }
    Ok(Some(spaces))
}

/// The searched space of each batch of `call` (`CallRequests::set_searched`): its context 0
/// (`context0_searched`) where NCBI searches the batch (not `query_batch_skipped`), with
/// rpsblast's the space its last search unit leaves in the options handle
/// (`rps_hooks::request_space`), and PHI-BLAST's the pattern's (`phi_hooks::request_searched`).
fn set_call_searched(
    call: &CallRequests<'_>,
    args: &ResolvedBlastpArgs,
    (rps_units, phi): (
        Option<&crate::algorithm::rps_search::volumes::RpsUnits>,
        Option<&phi_hooks::PhiCall>,
    ),
    contexts: &[QueryContext],
    gapped_params: &KarlinParams,
    (query_valid, query_batch_skipped): (&[bool], &[bool]),
    (exact_search_spaces, search_spaces): (&[Option<i64>], &[SearchSpace]),
) -> Result<()> {
    if let Some(phi) = phi {
        call.set_searched(|first| phi_hooks::request_searched(phi, contexts, query_valid, first));
        return Ok(());
    }
    let rps_request_spaces = rps_request_spaces(
        call.batch_firsts(),
        rps_units,
        args,
        contexts,
        gapped_params,
    )?;
    call.set_searched(|first| {
        (!query_batch_skipped[first]).then(|| {
            let mut context0 = context0_searched(
                contexts,
                query_valid,
                args.searchsp,
                exact_search_spaces,
                search_spaces,
                first,
            );
            if let Some(space) = rps_request_spaces.as_ref().and_then(|spaces| spaces[first]) {
                context0.space = space;
            }
            context0
        })
    });
    Ok(())
}

/// The batch whose search strategy request the run writes right after a call's batches are
/// reported (`BlastpReports::strategy_next`): the batch that stops the run (every query without
/// letters) after the searched batches, or the batch that fails with a header file NCBI cannot read
/// after the batches before it, which are searched again.
#[derive(Clone, Copy)]
struct NextRequest<'a> {
    /// The run's index of the batch's first query.
    first_query: usize,
    records: &'a [FastaRecord],
    /// Where the first query's letters lie in its record (`-query_loc`).
    placement: Option<seq_range::RecordPlacement>,
}

// NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:259-262
/// The search strategy's requests (`-export_search_strategy`) of a call's batches. NCBI writes a
/// batch's request before its search, and BLASTP searches a call's batches together, so the call
/// writes the requests where it ends (`end_at`: every batch before the formats, or the batch an
/// NCBI error of the call belongs to), through the run's cursor (`StrategyExport::write_with`: a
/// request written already, by a search of the batches again, is not written twice), each
/// followed by its batch's searched space, and marks that place; `run_resolved_in_pool` releases
/// the call's requests in one place (`release`): on success every batch's (those that no mark
/// wrote) and the request of the batch that follows the call (`NextRequest`). A call that ends
/// with an NCBI error without a mark is LOSAT's internal error, so that no error path drops
/// requests silently. NCBI's posts of the bytes replaced in a request wait in the run's export
/// until the run writes the start of the request's batch (`StrategyExport::take_posts`): the
/// formats place those of the call's batches before their first queries' reports (`take_posts`),
/// and an error of a batch writes those of its batch after its reader messages
/// (`write_request_posts`), wherever the request was written (a search of the batches again
/// places those of an earlier attempt).
struct CallRequests<'a> {
    strategy: crate::report::archive::strategy::StrategyExport,
    requests: crate::report::archive::requests::RunRequests<'a>,
    /// The call's queries and their placements, from the run's query `base`.
    records: &'a [FastaRecord],
    placements: &'a seq_range::Placements,
    base: usize,
    /// The call's batches (call-local, not empty), and each one's searched space once the call's
    /// set-up has computed it (`set_searched`).
    spans: Vec<std::ops::Range<usize>>,
    searched: std::sync::Mutex<Vec<Option<crate::report::archive::SearchedContext0>>>,
    /// The call's query where the requests NCBI wrote end (`end_at`).
    through: std::sync::Mutex<Option<usize>>,
    next: Option<NextRequest<'a>>,
}

impl<'a> CallRequests<'a> {
    /// The requests of the call of `query_records` (`ranges`: their batches and the run's index of
    /// the first), with the batch that follows it (`next`). `None` when the batch size cannot be
    /// read: the call stops with that error before any batch.
    fn of_call(
        strategy: crate::report::archive::strategy::StrategyExport,
        args: &ResolvedBlastpArgs,
        query_records: &'a [FastaRecord],
        subject_source: BlastpSubjectSource<'a>,
        ranges: &'a BlastpRanges<'a>,
        next: Option<NextRequest<'a>>,
    ) -> Option<Self> {
        let batch_size = args.query_batch_size().ok()?;
        let spans: Vec<std::ops::Range<usize>> = ranges
            .query_input
            .batches(batch_size)
            .into_iter()
            .map(|batch| batch.searched)
            .filter(|searched| !searched.is_empty())
            .collect();
        Some(Self {
            strategy,
            requests: super::archive::requests(
                subject_source.fasta(),
                args.lcase_masking,
                args.psi_search.as_ref().and_then(|psi| psi.request_pssm()),
            ),
            records: query_records,
            placements: &ranges.query_input.placements,
            base: ranges.searched_base,
            searched: std::sync::Mutex::new(vec![None; spans.len()]),
            spans,
            through: std::sync::Mutex::new(None),
            next,
        })
    }

    /// EXPERIMENT (LOSAT_X_BPQBLOCK): the searched space of each batch as the call's set-up set it
    /// (`set_searched`), for the same call's requests made again (`x_put_searched`,
    /// `x_block_overlap`).
    fn x_searched(&self) -> Vec<Option<crate::report::archive::SearchedContext0>> {
        self.searched
            .lock()
            .unwrap_or_else(std::sync::PoisonError::into_inner)
            .clone()
    }

    /// EXPERIMENT (LOSAT_X_BPQBLOCK): the searched spaces that the same call's requests had
    /// (`x_searched`).
    fn x_put_searched(&self, searched: Vec<Option<crate::report::archive::SearchedContext0>>) {
        *self
            .searched
            .lock()
            .unwrap_or_else(std::sync::PoisonError::into_inner) = searched;
    }

    /// The call-local index of each batch's first query, in order.
    fn batch_firsts(&self) -> impl Iterator<Item = usize> + '_ {
        self.spans.iter().map(|span| span.start)
    }

    /// The searched space of each batch (`searched(first query)`, `None` for a batch NCBI does not
    /// search), once the call's set-up has computed them.
    fn set_searched(
        &self,
        searched: impl Fn(usize) -> Option<crate::report::archive::SearchedContext0>,
    ) {
        let mut spaces = self
            .searched
            .lock()
            .unwrap_or_else(std::sync::PoisonError::into_inner);
        for (space, span) in spaces.iter_mut().zip(&self.spans) {
            *space = searched(span.start);
        }
    }

    /// The call ends at its query `through`: NCBI has written the requests of the batches before
    /// it (every batch before the formats; the batch an NCBI error belongs to), so they are
    /// written now (`write_through`), before the output of the call's end, and the place is
    /// marked. NCBI's posts of the bytes that ASN.1 text replaced in them wait for the starts of
    /// their batches (`take_posts`, `write_request_posts`). A request whose stream throws (an
    /// element stated as `NULL` in a PSSM query, `encoder::NullElement`) ends the call there too:
    /// NCBI's error follows it, so the place is marked before the error returns (`release`).
    fn end_at(&self, through: usize) -> Result<()> {
        let written = self.write_through(through);
        if matches!(&written, Err(error) if !error.is::<crate::cli::NativeError>()) {
            return written;
        }
        *self
            .through
            .lock()
            .unwrap_or_else(std::sync::PoisonError::into_inner) = Some(through);
        written
    }

    /// Takes NCBI's posts of the bytes replaced in the requests written of the call's batches,
    /// each with the call's index of its batch's first query (`StrategyExport::take_posts`).
    fn take_posts(&self) -> Vec<(usize, crate::report::diag_log::Posts)> {
        self.strategy
            .take_posts(self.base + self.records.len())
            .into_iter()
            .map(|(first, posts)| (first.saturating_sub(self.base), posts))
            .collect()
    }

    /// The end of the call's first batch, where an NCBI error of that batch's reports ends the
    /// call (`end_at`).
    fn first_batch_end(&self) -> usize {
        self.spans.first().map_or(0, |span| span.end)
    }

    /// Writes the requests of the call's batches that start before its query `through` (those
    /// written already are not made again), each followed by its batch's searched space.
    fn write_through(&self, through: usize) -> Result<()> {
        let searched = self
            .searched
            .lock()
            .unwrap_or_else(std::sync::PoisonError::into_inner)
            .clone();
        for (span, &space) in self.spans.iter().zip(&searched) {
            if span.start >= through {
                break;
            }
            let queries = self.base + span.start..self.base + span.end;
            self.requests.write(
                &self.strategy,
                queries.start,
                &self.records[span.clone()],
                self.placements.get(span.start),
            )?;
            self.strategy.note_searched(queries, space)?;
        }
        Ok(())
    }

    /// Writes the requests of the call that ended with `result` (`end_at` wrote those up to its
    /// mark): on success every batch's and the next one's, whose posts the caller writes after
    /// that batch's reader messages (`write_request_posts`); after an error those up to the
    /// call's mark. A call that stops with a header file NCBI cannot read writes none
    /// (`search_after_formatter` searches the batches before it again), and so does a refusal of
    /// LOSAT's.
    fn release(&self, result: &Result<()>) -> Result<()> {
        let mark = *self
            .through
            .lock()
            .unwrap_or_else(std::sync::PoisonError::into_inner);
        let through = match (result, mark) {
            (Ok(()), _) => self.records.len(),
            (Err(_), Some(through)) => through,
            (Err(error), None) => {
                anyhow::ensure!(
                    !error.is::<crate::cli::NativeError>(),
                    "LOSAT internal error: a blastp call ended with NCBI's error without the batch where its search strategy requests end ({error})"
                );
                return Ok(());
            }
        };
        self.write_through(through)?;
        if let (Ok(()), Some(next)) = (result, self.next) {
            self.requests.write(
                &self.strategy,
                next.first_query,
                next.records,
                next.placement,
            )?;
        }
        Ok(())
    }
}

// NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:259-276
/// Writes NCBI's posts of the bytes replaced in the search strategy requests written whose
/// batches' starts are not written (`StrategyExport::write_posts`): those of the batch whose
/// error follows, after the batch's reader messages and before the error.
fn write_request_posts(args: &ResolvedBlastpArgs, diagnostics: &mut dyn Write) -> Result<()> {
    if let Some(strategy) = args.strategy.as_ref() {
        strategy.write_posts(diagnostics, args.archive.as_ref())?;
    }
    Ok(())
}

/// Writes the messages of the batch whose error `ends` ends the run, before the error: its reader
/// messages (`messages`) and NCBI's posts of the bytes replaced in its search strategy request
/// (`write_request_posts`); none after formats that have all failed alone, in the reports before
/// or at their prologs' checks (`ReportOutputs::end_if_all_failed`): the call ends there, as each
/// format's run alone ended with its refusal (line RG item X7-2h, review RV2H-1 A3). Formats that
/// have all failed alone at the batch's own check (`ends` is `FormatsAllFailed`) are written to
/// as their runs alone, which wrote the messages before the refusal
/// (`ReportOutputs::end_if_all_failed_before`; line RG item X7-2h PR 1, audit of the `-subject`
/// finds checks).
fn write_batch_messages(
    args: &ResolvedBlastpArgs,
    outputs: &mut ReportOutputs<'_>,
    (messages, ends): (Option<&[u8]>, &anyhow::Error),
) -> Result<()> {
    outputs.end_if_all_failed_before(Some(ends))?;
    if let Some(messages) = messages {
        outputs.diagnostics.write_all(messages)?;
    }
    write_request_posts(args, &mut *outputs.diagnostics)
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/local_blast.cpp:177-180
/// NCBI's `error` of the search of `batch`, after the reports of the batches before it, which the
/// search of that prefix of the queries writes without the epilog, in this call (a block of the
/// block search too, LOSAT_X_BPQBLOCK: the prefix is the block's, after the blocks before), then
/// that batch's reader messages and its search strategy request with NCBI's posts of the bytes
/// replaced in it (NCBI writes the request before the search). The error is an engine error
/// (`BLAST engine error: <text>`, exit status 3) when the call's first batch holds invalid
/// queries only, which NCBI does not search and reports (`preliminary_search_error`), or in
/// psiblast's PHI-BLAST batch after the first (`phi_setup_error`); or the Seq-loc mapper's
/// exception of a `-subject` search in a batch after the call's first
/// (`empty_alignments::subject_start_exception`). Cold and out of line (no NCBI counterpart:
/// code placement only).
#[cold]
#[inline(never)]
#[allow(clippy::too_many_arguments)]
fn reports_then_batch_error(
    args: &ResolvedBlastpArgs,
    query_records: &[FastaRecord],
    subject_source: BlastpSubjectSource<'_>,
    subject_label: &str,
    outputs: &mut ReportOutputs<'_>,
    pool: &crate::utils::threading::SearchPool<'_>,
    ranges: &BlastpRanges<'_>,
    reports: &BlastpReports<'_>,
    batch: &seq_range::RangedBatch,
    error: anyhow::Error,
) -> anyhow::Error {
    // A block's search beside the block before's final stage writes nothing (`x_staged`).
    if reports.x_staged {
        return error;
    }
    let (searched_end, input_end) = (batch.searched.start, batch.input.start);
    let input = ranges.query_input;
    let prefix_input = seq_range::QueryInput {
        placements: seq_range::Placements(
            input
                .placements
                .0
                .iter()
                .take(searched_end)
                .copied()
                .collect(),
        ),
        ordinals: input.ordinals[..searched_end].to_vec(),
        input_lengths: input.input_lengths[..input_end].to_vec(),
        skipped: input.skipped[..input_end].to_vec(),
        range_length: input.range_length,
    };
    let prefix_ranges = BlastpRanges {
        input_records: &ranges.input_records[..input_end],
        query_input: &prefix_input,
        subject_placements: ranges.subject_placements,
        subject_kept: ranges.subject_kept,
        x_ordinal_base: ranges.x_ordinal_base,
        shared_batch: ranges.shared_batch,
        searched_base: ranges.searched_base,
        split_search_spaces: None,
    };
    // The first searched batch's search strategy request follows those of the batches before
    // (`CallRequests`), written before their reports; the reports of those batches place NCBI's
    // posts of the bytes replaced in their requests, and the failed batch's follow its reader
    // messages.
    if let Some(call) = reports.call_requests {
        if let Err(error) = call.end_at(batch.searched.end) {
            return error;
        }
    }
    let prefix_reports = BlastpReports {
        reader_warnings: &reports.reader_warnings
            [..searched_end.min(reports.reader_warnings.len())],
        identity_warned: reports.identity_warned,
        epilog: false,
        x_prolog: reports.x_prolog,
        x_queries_before: reports.x_queries_before,
        x_queries_apart: reports.x_queries_apart,
        xml2_carries: reports.xml2_carries,
        // The engine error follows this report and ends the run: it is the run's last report
        // call (`BlastpXml::stops`: an XML2 or JSON report that NCBI holds back is not written).
        last_call: true,
        psi_round: None,
        // BLASTP and psiblast's PHI-BLAST round (no PSSM): no psiblast PSSM stops here.
        stopped_pssms: None,
        query_scopes: reports.query_scopes,
        all_searched_queries: reports.all_searched_queries,
        x_run_queries: reports.x_run_queries,
        run_batches: reports.run_batches,
        scope_records: reports.scope_records,
        strategy_next: None,
        call_requests: None,
        x_plan_blocks: false,
        domain_results: None,
        record_hits: reports.record_hits,
        delta_result: None,
        batch_pass: &[],
        pass_made: false,
        batch_others: BatchOthers::default(),
        x_staged: false,
    };
    if let Err(error) = run_resolved_in_pool(
        args.clone(),
        &query_records[..searched_end],
        subject_source,
        "",
        subject_label,
        outputs,
        pool,
        None,
        &prefix_ranges,
        &prefix_reports,
        x_lookup_ahead::XAheadBlock::none(),
    ) {
        return error;
    }
    let messages = reports.reader_warnings.get(searched_end).map(Vec::as_slice);
    let written = write_batch_messages(args, outputs, (messages, &error)).and_then(|()| {
        // The lines of the OID list builds that the failed batch made, as `write_failed_batch`.
        if let Some(database) = subject_source.database() {
            database
                .failed_batch_posts(args.domain_formatter.is_some(), true)
                .write(&mut *outputs.diagnostics, args.archive.as_ref())?;
        }
        Ok(())
    });
    match written {
        Ok(()) => error,
        Err(ended) => ended,
    }
}

/// The query records of a run (`records`), the input records of one batch among them
/// (`start..end`), and the run's `-in_pssm` query if any (`in_pssm`, `None` for FASTA queries
/// including psiblast's later rounds and every deltablast round): psiblast's and deltablast's
/// rounds (`BlastpReports::scope_records`).
#[derive(Clone, Copy)]
pub(super) struct ScopeRecords<'a> {
    pub(super) records: &'a [FastaRecord],
    pub(super) start: usize,
    pub(super) end: usize,
    /// Whether the `-query_loc` range skips each of `records` (the run's
    /// `seq_range::QueryInput::skipped`; `report_prep::BatchScopes::skipped_records`).
    pub(super) skipped: &'a [bool],
    pub(super) in_pssm: Option<&'a crate::algorithm::pssm_search::PsiSearch>,
    /// The queries whose XML2 and JSON report the calls make after NCBI's loop drops the batch
    /// from the scope (`ResetScopeHistory`, before the first later result that does not join the
    /// held report, or the epilog, makes it): the queries of the batch's last report
    /// (`DroppedRun`, the batch's trailing joined run), for the calls of that report; `None` for
    /// calls that another query's report follows in the batch, whose reports NCBI makes at that
    /// query's first result (`blast_xml2::queries_dropped`, `psi_round::search_delta_batch`).
    pub(super) dropped: Option<crate::blastinput::query_batch::DroppedRun>,
    /// The report that the calls of this batch hand on after NCBI's loop drops the batch, whose
    /// maker's batch, that of the run's first later query whose result makes it
    /// (`LaterMaker::batch`, `held_report_maker`: the first of another Seq-id than the report's;
    /// `db_subject::CallReads::later_found`), is the next batch, or a later one where the next
    /// batch's first query joins the report, or none where no later query makes it (the epilog
    /// does); `None` where the calls know no run's batches.
    pub(super) next: Option<LaterMaker<'a>>,
}

/// The round's batch whose held report its calls hand on (`ScopeRecords::next`): the run's
/// batches (`batches`) and searched queries (`searched`), and the batch's last searched query
/// (`last`, of the run's numbering). The batch of the query that makes the report
/// (`LaterMaker::batch`) is asked only where a call hands a held report on after NCBI drops the
/// batch (`report_prep::BatchScopes::later_scope`), not at each batch.
#[derive(Clone, Copy)]
pub(super) struct LaterMaker<'a> {
    pub(super) batches: &'a crate::blastinput::query_batch::QueryBatches,
    pub(super) searched: &'a [FastaRecord],
    pub(super) last: usize,
}

impl LaterMaker<'_> {
    /// The batch whose query makes the held report (`NextBatch::after`).
    pub(super) fn batch(self) -> Option<NextBatch> {
        NextBatch::after(self.batches, self.searched, self.last)
    }
}

/// The batch of the query whose result makes a round's held report after NCBI drops the round's
/// batch (`LaterMaker::batch`): that query (`query`, of the run's numbering) and its batch's
/// input records (`start..end` of `ScopeRecords::records`).
#[derive(Clone, Copy)]
pub(super) struct NextBatch {
    pub(super) query: usize,
    pub(super) start: usize,
    pub(super) end: usize,
}

impl NextBatch {
    /// The batch whose query makes the held report that ends with the searched query `last` (the
    /// round's batch's last report, `ScopeRecords::dropped`), of the run's batches `batches` and
    /// searched queries `searched`: the first later query of another Seq-id than the report's
    /// (`held_report_maker`, which `refuse_held_xml2_reports` asks too), so the next batch's
    /// first query, unless that one joins the report, which a later query then makes; `None`
    /// where no later query does (the epilog makes it). With rounds a batch of several queries
    /// ends with its first query's report, whose next batch's first query `refuse_rounds_join`
    /// refuses where it has the Seq-id of that query or of the batch's last report's lead: there
    /// the two leads have one maker, which `last` (the batch's last query) names.
    pub(super) fn after(
        batches: &crate::blastinput::query_batch::QueryBatches,
        searched: &[FastaRecord],
        last: usize,
    ) -> Option<Self> {
        held_report_maker(batches, searched, last).map(|query| {
            let input = batches.input_span(query);
            Self {
                query,
                start: input.start,
                end: input.end,
            }
        })
    }
}

/// The domain search's results handed to a `-show_domain_hits` formatting call
/// (`BlastpReports::domain_results`): each query's hit list and its RPS gapped K
/// (`CCmdLineBlastXMLReportData::GetKappa`), and the scope's next loader's database.
#[derive(Clone, Copy)]
struct DomainResults<'a> {
    lists: &'a [Option<BlastpHitList>],
    gapped_k: Option<&'a [f64]>,
    /// The effective lengths of the call's query where the domain search moved them
    /// (`delta_hooks::DeltaRun::cdd_domains`).
    moved_lengths: Option<crate::stats::setup::ContextEffLengths>,
    /// `-db`, whose loader NCBI's scope asks after the domain database's for a subject's
    /// Seq-align id (`ListedTitles::section_shown`), where the scope has a domain loader of its
    /// own (`DeltaRun::scope_domain`), with the run's answers of the two loaders
    /// (`delta_hooks::DomainSide::answers`); `None` where `-rpsdb` names `-db` (one loader).
    scope_next: Option<(
        &'a database::BlastpDatabase,
        &'a std::sync::Mutex<database::LoaderAnswers>,
    )>,
    /// NCBI formats the section before its batch's `-db` results are prefetched (with rounds,
    /// `deltablast_app.cpp:405-417`; with one round after them, 364-375): the `-db` `Hit`s of the
    /// report that its arrival makes are made before that prefetch (`HeldCarry::made_first`).
    before_prefetch: bool,
    /// Whether the section's query is in its batch's trailing joined run
    /// (`QueryBatches::dropped_run`): no later section of the batch makes the XML2 or JSON report
    /// that holds the section's result (`BlastpReports::held_report_unmade`).
    batch_last: bool,
    /// The walk of `-db` that loads the `-db` `Hit`s of the report that the section's arrival
    /// makes (`blast_xml::BlastpXml::db_walk`): the made reports and their records
    /// (`report_prep::ReportedPrefetch`) of the `-db` call of the section's query that the run
    /// reports next, which joins the section (`PsiRoundIo::follows_section`); `None` at the
    /// section's search and prefetch, and where no such call follows it.
    db_walk: Option<(
        &'a [crate::report::db_subject::HeldMade],
        &'a [crate::algorithm::blastp::held_report::MadeRecord],
    )>,
    /// NCBI's prefetch of the batch's domain results, which the section's reports read
    /// (`BlastpReports::batch_seq_aligns`, `BlastpReports::prefetch_limit`).
    prefetch: DomainPrefetch,
    /// With one round, how the `-db` call of the section's query that the run reports next reads
    /// its subjects (`HitLoads::prefetch_of_report`): its batch's prefetch, which NCBI runs in the
    /// scope before the section (`deltablast_app.cpp:363-368`), and which a row that reads a
    /// subject's length alone takes (`query_bioseq::PrefetchBefore`). `None` where no such call
    /// follows the section, with rounds (`before_prefetch`) and at the section's search.
    db_read: Option<crate::report::db_subject::ReportRead>,
}

// NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:364-369
// NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:405-417
// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:741-749
/// NCBI's prefetch of the domain results of a deltablast batch with `-show_domain_hits`
/// (`DomainResults::prefetch`): one prefetch of the whole set of the batch's domain results with
/// one round, none with rounds.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum DomainPrefetch {
    /// One round: after the round's prefetch, one of all of the batch's domain results, whose
    /// count of Seq-aligns is that of all of them (`s_PreFetchSeqs`), so every section of the
    /// batch prefetches, or reads its subjects one by one, together (review 6 of line DBID item
    /// dlzpdb, S1: `1b.ab.f15.pf1`, two sections of one Seq-align each, read one by one at a
    /// limit of 1).
    Batch(usize),
    /// Rounds: NCBI formats the sections with no prefetch of their results.
    None,
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/deltablast.cpp:150-166
// NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:364-365
// NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:490-497
// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:728-753
/// A call of deltablast's round 1 (`psi_round::search_delta_batch`) as one result of its query
/// batch (`BlastpReports::delta_result`): `CDeltaBlast::Run` gathers the results of every query of
/// the batch (one for each subject of a `-subject` set), and the application prefetches them as
/// one batch, whose count of Seq-aligns is that of all of them (`s_PreFetchSeqs`), so every call
/// of the batch prefetches, or reads its subjects one by one, together; those reads follow the
/// results' order, each a lookup of NCBI's scope (`db_subject::refuse_weak_batches`).
#[derive(Clone, Copy)]
struct DeltaResult<'a> {
    /// The Seq-aligns of all results of the batch (`blastp_seq_aligns`, before the cut), the
    /// count of each of its calls' prefetch (`report_prep::report_values`).
    batch_seq_aligns: usize,
    /// The ids of the run's `-subject` records (`FastaRecord::believed`), by the run's subject
    /// indices, in which NCBI's scope holds them from result to result
    /// (`BlastpReports::record_hits`), made once for the batch's calls; empty for a database and
    /// for a run whose reads cannot be refused (`RunRecords::refusable`), whose calls read none.
    run_believed: &'a [Option<&'a crate::blastinput::fasta_reader::believed::BelievedIds>],
    /// The run's index of the call's subject 0: the subject of a later result's call, whose
    /// subject set is that one record (`psi_round::subject_results`); 0 for the first.
    first_subject: usize,
    /// Whether the call is the batch's last result, after whose prefetch the batch's archive is
    /// written (`psi_round::write_delta_batch_archive`): the loads of all of the batch's results
    /// come before its lookups (`db_subject::refuse_weak_reads`'s `archive_written`).
    last: bool,
    /// The ordinals of the subjects that the batch's one prefetch loads, where a title of the
    /// database posts: each call adds its own (`ListedTitles::title_posts`), as NCBI makes the
    /// Seq-aligns of all of the batch's results before the first load
    /// (`psi_round::search_delta_batch` takes the loads after the last call's reads).
    title_loads: &'a std::sync::Mutex<Vec<crate::seqdb::HeaderLoad>>,
}

/// EXPERIMENT (LOSAT_X_BPQBLOCK): the queries of the run whose block a call of the block search
/// reports (`BlastpReports::x_run_queries`): its input records and its searched queries, as the
/// search of all queries holds them (`BlastpRanges::input_records`, `query_records`), numbered as
/// the run's `query_scopes` number them. The run reads every query before its first block, so a
/// block's walks of NCBI's scope read them as the search of all queries' walks do: in outfmt 5,
/// whose scope the formatter keeps for the run, a block's reported sequence finds a query of an
/// earlier block (`resolve_seen_queries`, `check_subject_finds`: the queries the call has,
/// `SeenRun::known`, are the run's), and the own-record check of another batch's query reads the
/// run's record (`report_prep::BatchScopes::run_record`); the scopes of the call's own batches
/// are of the run's records too, at the block's place (`input_base`,
/// `report_prep::BatchScopes::batch_input`), so the generated id `Query_N` of a query of the
/// block's batch is found as that batch's (`GeneratedQueries::held_at_prefetch`). A later block's query stays out of a
/// batch's scope as in the search of all queries: each batch's walk holds the queries up to its
/// last (`held`), and the find of a later one keeps LOSAT's refusal but where it is the sequence's
/// own record (`query_bioseq::own_record_of_another_batch`; decision XT-X7-2c-6).
#[derive(Clone, Copy)]
struct XRunQueries<'a> {
    input_records: &'a [FastaRecord],
    searched: &'a [FastaRecord],
    /// Whether `-query_loc` skips each of `input_records` (`seq_range::QueryInput::skipped`).
    skipped: &'a [bool],
    /// The run's number of the call's input record 0: the first query of the call's block
    /// (the block search reads no `-query_loc`, so input records and searched queries are one
    /// to one, `x_query_block_plan`). The call's batches number their input records from it
    /// (`QueryInput::slice`), the run's generated ids `Query_N` from the run's first
    /// (`FastaRecord::local_id`): `report_prep::BatchScopes::batch_input` adds it.
    input_base: usize,
}

/// What the reports of the searched batches need besides the search: the reader's
/// messages before each query's report (`read_query_batches`) and whether the reports end
/// with the epilog.
#[derive(Clone, Copy)]
struct BlastpReports<'a> {
    reader_warnings: &'a [Vec<u8>],
    /// The searched queries of the run before this one have IDENTITY's warning
    /// (`report::query_warnings::IDENTITY_CBS_RESET_MESSAGE`): those of the first query batch
    /// when IDENTITY reset the composition mode, none otherwise.
    identity_warned: usize,
    epilog: bool,
    /// EXPERIMENT (LOSAT_X_BPQBLOCK): whether the call's reports start with the prologs that
    /// come with the first report (the start of the XML2 and JSON documents; outfmt 0 to 4's and
    /// outfmt 20's line of the field names came before the search, `write_pairwise_prologs`):
    /// false for the blocks after the first of the block search (`x_query_blocks.rs`).
    x_prolog: bool,
    /// EXPERIMENT (LOSAT_X_BPQBLOCK): the queries of the blocks before this one, which outfmt
    /// 7's last line counts with this call's (0 outside the block search).
    x_queries_before: usize,
    /// psiblast's and deltablast's rounds (`psi_round::run_queries`): by the format's place in the
    /// outputs, the rounds that the format's lines apart of the queries before formatted more
    /// (or fewer) than the run's counts (`psi_round::RoundLine`; BLAST XML numbers its
    /// `Iteration`s on from its own, `x_queries_before_of`). Empty where every format's counts
    /// are the run's.
    x_queries_apart: &'a [isize],
    /// The framing states of the run's outfmt 13 to 16 formats that its report calls hand on (the
    /// count of reports, the start of the document, the held report of a `-subject` or psiblast
    /// run; `blast_xml2::Xml2Carries`, by the format's place in the outputs), with the kept
    /// `Search`es of the held database report (`held_report::HeldCarries`): psiblast's rounds
    /// (`psi_round`) and, EXPERIMENT (LOSAT_X_BPQBLOCK), the blocks of the block search; `None`
    /// for a call that writes the run's whole document.
    xml2_carries: Option<&'a crate::algorithm::blastp::held_report::HeldCarries>,
    /// Whether this call is the run's last report call, so that without the epilog the run stops
    /// after it (`blast_xml::BlastpXml::stops`). Not a block of the block search before the last
    /// (LOSAT_X_BPQBLOCK), a chunk's search (which reports nothing) or a psiblast round (whose
    /// XML document the rounds end, `psi_round::write_round_epilogs`).
    last_call: bool,
    /// psiblast's round of a FASTA query (`psi_round`): the round's number and previous
    /// inclusion set for its reports, and where its outcome goes; `None` outside the rounds.
    psi_round: Option<&'a crate::algorithm::psiblast::rounds::PsiRoundIo>,
    /// The PSSM files and read messages of the queries up to a psiblast PSSM's stop
    /// (`psiblast::pssm::PssmStop`), for the search again of those queries
    /// (`search_after_formatter`): the call takes them for its own (`psiblast_pssms` makes none),
    /// so the PSSMs' reads look their taxids up after each query's report as NCBI's did
    /// (`ListedTitles::pssm_load_texts`) and their messages come where a run that does not stop
    /// writes them. `None` (or empty) elsewhere.
    stopped_pssms:
        Option<&'a std::sync::Mutex<Option<crate::algorithm::psiblast::pssm::PssmFiles>>>,
    /// Under `-parse_deflines` against a database, the scopes of the call's queries
    /// (`query_batch::QueryScopes`, numbered from the call's first), whose ids the reported
    /// subjects must not have (`ListedTitles::refuse_ids_of_queries`); `None` elsewhere.
    query_scopes: Option<crate::blastinput::query_batch::QueryScopesFrom<'a>>,
    /// All searched queries of the run (`psi_round` calls, which search one query per call while
    /// a deltablast batch's scope holds every query of its batch); `None` when `query_records`
    /// holds the call's queries from `query_scopes.first()`.
    all_searched_queries: Option<&'a [FastaRecord]>,
    /// EXPERIMENT (LOSAT_X_BPQBLOCK): a call of one block of the block search, the run's queries
    /// (`XRunQueries`), of which the call's are those from `query_scopes.first()`; `None` for
    /// every other call.
    x_run_queries: Option<XRunQueries<'a>>,
    /// The run's query batches, whose searched queries the call's are from
    /// `BlastpRanges::searched_base`: the batch whose result makes a held XML2 and JSON report
    /// (`held_report_maker`, `refuse_dropped_hits`); `None` for a call that reports nothing.
    run_batches: Option<&'a crate::blastinput::query_batch::QueryBatches>,
    /// psiblast's round of a query (`psi_round`), a call of its own one record: the query records
    /// of the run and the query's batch among them, of which NCBI's scope holds the batch's (the
    /// records that `-query_loc` skips before the query included; in outfmt 5 those before too)
    /// at the round's prefetch and its reports (`report_prep::ReportPrep::scope_records`; the
    /// PSSM's query of `-in_pssm`, `ReportPrep::batch_scope`); `None` elsewhere: the call's
    /// batches are its input records.
    scope_records: Option<ScopeRecords<'a>>,
    /// `-export_search_strategy`: the batch whose request the run writes right after this call's
    /// batches are reported (`NextRequest`), set by the caller.
    strategy_next: Option<NextRequest<'a>>,
    /// `-export_search_strategy`: the call's requests (`CallRequests`), set by
    /// `run_resolved_in_pool` for its own call.
    call_requests: Option<&'a CallRequests<'a>>,
    /// EXPERIMENT (LOSAT_X_BPQBLOCK): whether the call may search its preliminary stage in blocks
    /// of whole batches (`x_prelim_block_plan`): the search of all queries of
    /// `search_after_formatter` only, not a block of the block search (whose plan was made for all
    /// queries), a query chunk, a block of the preliminary stage, a psiblast round or the batches
    /// before a failing one.
    x_plan_blocks: bool,
    /// deltablast `-show_domain_hits`: the domain search's final hit list and gapped K of each
    /// query of a domain section's call (`delta_hooks::DomainReports`), which the call's RPS step
    /// takes in place of a search of its own (`prelim_run::run_preliminary`; NCBI formats the
    /// domain search's results, `CDeltaBlast::GetDomainResults`). `None` for every other call.
    domain_results: Option<DomainResults<'a>>,
    /// The `-subject` records with hits in the run's calls so far (`db_subject::RecordHits`), to
    /// which each call adds its own after LOSAT's refusal of the records that NCBI's scope takes
    /// for one (`prefetch_call`): NCBI's scope keeps them from batch to batch. The run's one,
    /// which all of its calls share (the search of all queries, the batches before a failing
    /// one, a block of the block search, psiblast's and deltablast's rounds); `None`: the call's
    /// own (a call of the preliminary stage only, which reports nothing). It also holds the
    /// run's archive listing of its `-subject` records (`RunRecords::listing`).
    record_hits: Option<&'a RunRecords>,
    /// The prefetch of a call of deltablast's round 1 (`DeltaResult`): its batch's count and its
    /// subjects among the run's; `None` for every other call, whose batches are its own.
    delta_result: Option<DeltaResult<'a>>,
    /// deltablast's round 1 of a batch of several queries: the subjects of the batch's other
    /// calls that NCBI's one prefetch of the batch loads with this call's
    /// (`db_subject::CallReads::batch_pass`, `psi_round`'s `batch_pass`); the batch's first
    /// call's only, empty for every other call.
    batch_pass: &'a [crate::report::db_subject::PassSubject],
    /// deltablast's one round, its queries' ids local: NCBI's one prefetch of the batch makes the
    /// handle of each Seq-align id that it resolves, in their `CSeq_id::CompareOrdered` order
    /// (`db_subject::CallReads::pass_made`); false elsewhere.
    pass_made: bool,
    /// deltablast's round 1 of a batch of several queries, and its domain sections of one round:
    /// what the batch's other calls give its one prefetch ([`BatchOthers`]); none elsewhere.
    batch_others: BatchOthers,
    /// EXPERIMENT (LOSAT_X_BPQBLOCK): a block's search through its redo that runs beside the block
    /// before's final stage and reports on outputs that are dropped (`x_block_overlap`): an
    /// error ends it unwritten (`preliminary_search_error`, `reports_then_batch_error`, a split
    /// batch's chunk), before any write of the run's search strategy export or read of the run's
    /// state (the block's search runs again on the run's outputs after the block before); false
    /// elsewhere.
    x_staged: bool,
}

/// What the other calls of a deltablast batch of several queries give the batch's one prefetch of
/// its round-1 results, or of its domain results with one round (`DomainPrefetch::Batch`), where
/// LOSAT holds a call for each query (`psi_round`'s `batch_pass`, `shared_prefetch`), so
/// that every call of the batch takes NCBI's one answer (`shared::BatchPrefetch` of
/// `report_prep`). The batch's count of Seq-aligns, which `PRE_FETCH_SEQS_LIMIT` counts, is
/// `DeltaResult::batch_seq_aligns` (`BlastpReports::batch_seq_aligns`), the one count of a
/// `-db` and a `-subject` batch. The warning of the batch's failed prefetch, also where a load
/// throws because a file of the taxonomy database does not open, is the call's titles'
/// (`shared::PrefetchWarning`, which `shared_prefetch` sets by
/// `shared::BatchPrefetch::warns_among` of each later call, with its finds: `call_share`).
#[derive(Clone, Copy, Debug, Default)]
pub(super) struct BatchOthers {
    /// Whether a subject of theirs throws on its id at the prefetch, one that no query of the
    /// batch's scope takes (`shared::BatchPrefetch::prefetch_fails_in`, `call_share`): the reports
    /// of every call of the batch then load what it did not
    /// (`shared::BatchPrefetch::loads_one_by_one`). A load that throws on the taxonomy database
    /// changes no call's loads (it writes no text; each call's own `shared::BatchPrefetch` leaves
    /// it out too).
    pub(super) prefetch_fails: bool,
}

impl BatchOthers {
    /// What the other calls of such a batch give each call's prefetch, of whether each call's own
    /// subjects fail it (`own`, 1:1 with the calls): a failure of another call's subject
    /// (`psi_round`'s `shared_prefetch`).
    pub(super) fn of_calls(own: &[bool]) -> Vec<BatchOthers> {
        let failing = own.iter().filter(|&&fails| fails).count();
        own.iter()
            .map(|&fails| BatchOthers {
                prefetch_fails: failing > usize::from(fails),
            })
            .collect()
    }
}

// NCBI reference (598d8ae6): c++/src/objmgr/data_source.cpp:1439-1471
/// The queries whose Bioseqs the call's `-subject` archive writes in the places of the records
/// that NCBI's scope finds as them (line RG-XT item X7-6c, `SubjectFinds::archived` of the run's
/// finds, `ResolvedBlastpArgs::subject_finds`): their numbers are the run's input records', which
/// `resolve_subject_finds` judged, held by a round's call in the run's records
/// (`BlastpReports::scope_records`, psiblast's rounds of one query) and by every other call in its
/// input records from `BlastpRanges::x_ordinal_base` on (the call of a run's first batch holds its
/// found queries: a find past the first batch is refused). None without a find.
fn archive_found<'a>(
    args: &'a ResolvedBlastpArgs,
    reports: &BlastpReports<'a>,
    ranges: &BlastpRanges<'a>,
) -> super::archive::FoundQueries<'a> {
    let Some(finds) = args.subject_finds.as_deref() else {
        return super::archive::FoundQueries::default();
    };
    let (records, first) = match reports.scope_records {
        Some(scope) => (scope.records, 0),
        None => (ranges.input_records, ranges.x_ordinal_base),
    };
    super::archive::FoundQueries {
        archived: finds.archived(),
        records: super::archive::FoundRecords::From(records, first),
    }
}

// No NCBI counterpart: NCBI's archive writer looks the records up in its scope at each archive;
// LOSAT lists them once for the run (`db_subject::archive_listed`).
/// What a run keeps of its `-subject` records across its calls (`BlastpReports::record_hits`):
/// the records with hits of its calls so far, one set for each format, and the archive's listing
/// of its records (`db_subject::archive_listed`), made once by the run after its records are read
/// and before its search, where a format writes the archive (`ArchiveListing::of_run`), which its
/// calls' refusals and archives read (line DBID s7dl heap fix: one producer per run, none at the
/// search's peak), and whether its calls' reads of the records can be refused at all.
#[derive(Default)]
struct RunRecords {
    hits: std::sync::Mutex<crate::report::db_subject::FormatRecordHits>,
    listing: crate::report::db_subject::ArchiveListing,
    /// Whether a call's reads of the run's records can be refused
    /// (`db_subject::reads_refusable`): where not (no record finds another, the archive lists
    /// each as itself), the calls neither record their reads (`report_prep::FormatReads`) nor
    /// keep them (`hits`), and deltablast's batch makes no ids of the run's records
    /// (`DeltaResult::run_believed`), whose refusals would find nothing (line DBID s7dl, the
    /// Owner's P4 kind K2 of 2026-12-06: no cost per call or record where nothing can be found).
    /// Made once for the run, with `listing`; blastp's block plan asks it too
    /// (`x_query_block_plan`: where a record finds another, no blocks).
    refusable: bool,
    /// The run's first reports of the sequences that its scope finds as queries
    /// (`query_bioseq::FirstReports`), which each call's walk reads and adds to
    /// (`resolve_seen_queries`): psiblast's and deltablast's rounds search one query a call, and
    /// deltablast's `-show_domain_hits` sections, of the same scope, add their domain database's
    /// sequences (by Seq-align id, apart from the `-db` sequences of the same ordinals).
    first_reports: std::sync::Mutex<crate::report::query_bioseq::FirstReports>,
}

impl RunRecords {
    /// The records of a run of the `-subject` records `subjects` (none for `-db`), the query
    /// records `queries` (`db_subject::ArchiveQueries`) and the outputs `outputs`.
    fn of_run(
        subjects: &[FastaRecord],
        queries: crate::report::db_subject::ArchiveQueries<'_>,
        outputs: &ReportOutputs<'_>,
    ) -> Self {
        let believed = subjects.iter().map(FastaRecord::believed);
        let listing = crate::report::db_subject::ArchiveListing::of_run(
            believed.clone(),
            outputs.writes_archive(),
            queries,
        );
        RunRecords {
            hits: std::sync::Mutex::default(),
            refusable: crate::report::db_subject::reads_refusable(believed, &listing),
            listing,
            first_reports: std::sync::Mutex::default(),
        }
    }

    /// The query records whose handles the archive's lookups of the run's records know
    /// (`of_run`'s `queries`), of a run of `app` that reads `query_records` in the batches
    /// `batches`: blastp's first archive looks the records up with the handles of the input records
    /// of its first batch (`QueryBatches::input_span`), and that lookup fixes every later archive's
    /// listing (`db_subject::ArchiveQueries::FirstBatch`). Not known (`Unknown`, as before line RG-KB
    /// item 12i-d3): a run that searches no batch (`batches.starts` empty), whose stop in its first
    /// batch leaves where NCBI's reading of that batch ended unknown, and the other programs' runs
    /// (psiblast's and deltablast's lookups come in other loops).
    fn archive_queries<'q>(
        app: BlastpApp,
        query_records: &'q [FastaRecord],
        batches: &crate::blastinput::query_batch::QueryBatches,
    ) -> crate::report::db_subject::ArchiveQueries<'q> {
        match app {
            BlastpApp::Blastp if !batches.starts.is_empty() => {
                query_records.get(batches.input_span(0)).map_or(
                    crate::report::db_subject::ArchiveQueries::Unknown,
                    crate::report::db_subject::ArchiveQueries::FirstBatch,
                )
            }
            BlastpApp::Blastp
            | BlastpApp::Psiblast
            | BlastpApp::Rpsblast
            | BlastpApp::Deltablast => crate::report::db_subject::ArchiveQueries::Unknown,
        }
    }
}

impl BlastpReports<'_> {
    /// The call's first queries that IDENTITY's reset warns (`identity_warned` in the call's
    /// numbers).
    fn identity_warned_in_call(&self) -> usize {
        self.identity_warned.saturating_sub(self.x_queries_before)
    }

    /// `x_queries_before` of the format at `format`, with its rounds apart (`x_queries_apart`).
    fn x_queries_before_of(&self, format: usize) -> usize {
        let apart = self.x_queries_apart.get(format).copied().unwrap_or(0);
        self.x_queries_before.saturating_add_signed(apart)
    }

    /// The run's searched queries of the batch that the call's queries `span` (numbered from the
    /// call's first, the run's searched query `searched_base`) are of: a round call's
    /// (`scope_records`: psiblast's round of a query, deltablast's call of a query of its batch)
    /// from the run's batches, else the call's own (a call holds its batches whole).
    fn run_batch(
        &self,
        searched_base: usize,
        span: std::ops::Range<usize>,
    ) -> std::ops::Range<usize> {
        match (self.scope_records, self.run_batches) {
            (Some(_), Some(batches)) => batches.searched_span(searched_base + span.start),
            _ => searched_base + span.start..searched_base + span.end,
        }
    }
}

impl<'a> BlastpReports<'a> {
    /// The archive's listing of the call's `-subject` records, where the run made it
    /// (`RunRecords::listing`): the run's, whose records are the call's, but for a later result
    /// of deltablast's round 1 other than its batch's last, whose one record lists itself
    /// (`DeltaResult`); `None` for a call without the run's records.
    fn archive_listing(&self) -> Option<&'a crate::report::db_subject::ArchiveListing> {
        match (self.record_hits, self.delta_result) {
            (_, Some(result)) if result.first_subject > 0 && !result.last => {
                Some(crate::report::db_subject::ArchiveListing::own())
            }
            (run, _) => run.map(|run| &run.listing),
        }
    }

    /// The archive's listing of a call's `archive_believed` records: the run's
    /// (`archive_listing`), or the call's own, made once in `own`, where the run has none (a call
    /// that reports nothing, whose lookups know no query handles: `ArchiveQueries::Unknown`).
    fn archive_listing_or_own<'l>(
        &self,
        own: &'l std::cell::OnceCell<crate::report::db_subject::ArchiveListing>,
        archive_believed: &[Option<&crate::blastinput::fasta_reader::believed::BelievedIds>],
    ) -> &'l crate::report::db_subject::ArchiveListing
    where
        'a: 'l,
    {
        self.archive_listing().unwrap_or_else(|| {
            own.get_or_init(|| {
                crate::report::db_subject::archive_listed(
                    archive_believed,
                    crate::report::db_subject::ArchiveQueries::Unknown,
                )
            })
        })
    }

    // NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:291
    /// Whether NCBI makes the report held at the call's end after its loop drops the call's batch
    /// from the scope (`ResetScopeHistory`; the first later result that does not join the
    /// report, or the epilog, makes it): where the call's batches are its own (no
    /// `scope_records`), or its query is in its batch's last report (`ScopeRecords::dropped`, the
    /// batch's trailing joined run). The one rule of the documents' query records
    /// (`blast_xml2::queries_dropped`, `report_write::xml2_call_queries`) and of the walk that
    /// makes the report's bytes (`CallReads::dropped`), both where the loop of queries resets the
    /// scope (`fasta_queries`).
    fn made_after_drop(&self, ranges: &BlastpRanges<'_>) -> bool {
        self.scope_records.is_none_or(|scope| {
            scope
                .dropped
                .is_some_and(|run| run.contains(ranges.searched_base))
        })
    }

    /// Whether the call's queries are FASTA queries, which NCBI's loop of queries adds to the
    /// scope and drops from it after their batch (`ResetScopeHistory`): the run's own queries
    /// (`args`), and a psiblast or deltablast round's query as its run gives it
    /// (`PsiRoundIo::fasta_query`: a round's `args` carry the PSSM it searches); not psiblast's
    /// PSSM query of `-in_pssm` or `-in_msa`, which the rounds' epilog makes in the last round's
    /// scope. The one answer of the document's query records (`report_write::xml2_call_queries`)
    /// and of the walk that makes the held report's bytes (`CallReads::dropped`).
    fn fasta_queries(&self, args: &ResolvedBlastpArgs) -> bool {
        self.psi_round
            .map_or(args.psi_search.is_none(), |io| io.fasta_query)
    }

    /// Whether the call notes its loads in the run's record on its database
    /// (`report_prep::record_answer_loads`), for the walks and prefetch stops of the calls after
    /// it: psiblast's and deltablast's calls (a round of a query's batch), and EXPERIMENT
    /// (LOSAT_X_BPQBLOCK) the calls of the block search (`x_run_queries`), whose record takes the
    /// call's walk as it is, so that the next block's walks start from what the search of all
    /// queries' walk holds there (`report_prep::record_loads`). The search of all queries
    /// walks every batch in its one call and notes nothing.
    fn notes_loads(&self) -> bool {
        self.psi_round.is_some() || self.x_run_queries.is_some()
    }

    /// The reports of a call of the preliminary stage only (`PrelimOnly`): none (the call of the
    /// whole query or of all queries writes them, and the archive). `x_prolog`: an error of the
    /// call's search is written after the outfmt 0 prolog (`preliminary_search_error`).
    fn prelim_only(x_prolog: bool) -> Self {
        Self {
            reader_warnings: &[],
            identity_warned: 0,
            epilog: false,
            x_prolog,
            x_queries_before: 0,
            x_queries_apart: &[],
            xml2_carries: None,
            last_call: false,
            psi_round: None,
            stopped_pssms: None,
            query_scopes: None,
            all_searched_queries: None,
            x_run_queries: None,
            run_batches: None,
            scope_records: None,
            strategy_next: None,
            call_requests: None,
            x_plan_blocks: false,
            domain_results: None,
            record_hits: None,
            delta_result: None,
            batch_pass: &[],
            pass_made: false,
            batch_others: BatchOthers::default(),
            x_staged: false,
        }
    }

    /// Whether the call records its reads of the `-subject` records for LOSAT's refusals
    /// (`report_prep::FormatReads`): those of a run whose reads can be refused
    /// (`RunRecords::refusable`), and those of a call without the run's records (which checks
    /// its own).
    fn records_reads(&self) -> bool {
        self.record_hits.is_none_or(|run| run.refusable)
    }

    /// The Seq-aligns that NCBI's prefetch counts for a batch of the call whose own count is
    /// `own` (`report_prep::report_values`): those of deltablast's whole batch for a call of its
    /// round 1 (`DeltaResult::batch_seq_aligns`) and for a domain section of one round
    /// (`DomainPrefetch::Batch`), else the batch's own.
    fn batch_seq_aligns(&self, own: impl FnOnce() -> usize) -> usize {
        match (
            self.delta_result,
            self.domain_results.map(|domain| domain.prefetch),
        ) {
            (Some(result), _) => result.batch_seq_aligns,
            (None, Some(DomainPrefetch::Batch(seq_aligns))) => seq_aligns,
            _ => own(),
        }
    }

    // NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:732-737
    // NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:764-766
    /// The `PRE_FETCH_SEQS_LIMIT` of the call's prefetch, of the run's `limit`
    /// (`report_prep::refuse_prefetch_environment`): 0 for a domain section with rounds, whose
    /// results NCBI formats with no prefetch (`DomainPrefetch::None`), as a prefetch at the limit 0
    /// loads nothing (`s_PreFetchSeqs`, the one reader of the limit), else `limit`.
    fn prefetch_limit(&self, limit: Option<i32>) -> Option<i32> {
        if self.results_prefetched() {
            limit
        } else {
            Some(0)
        }
    }

    // NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:404-417,490-491
    /// Whether NCBI prefetches the call's results: not a domain section with rounds
    /// (`DomainPrefetch::None`), which NCBI formats before the batch's round 1 is prefetched, and
    /// whose call reads no `PRE_FETCH_SEQS_LIMIT` then (`report_prep::refuse_prefetch_environment`):
    /// a value that NCBI cannot convert fails round 1's prefetch, after the sections
    /// (`psi_round::phase_error`).
    fn results_prefetched(&self) -> bool {
        !matches!(
            self.domain_results.map(|domain| domain.prefetch),
            Some(DomainPrefetch::None)
        )
    }

    // NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:405-417,490-491
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2376-2399
    /// Whether NCBI never makes the XML2 or JSON report that holds the call's result: a domain
    /// section with rounds (`DomainPrefetch::None`) in its batch's trailing joined run
    /// (`DomainResults::batch_last`), where the read of `PRE_FETCH_SEQS_LIMIT` at the batch's
    /// round 1 prefetch, which comes next, ends the run (`psi_round::phase_error`). Its scope
    /// then never asks the domain database's loader for the section's subjects.
    fn held_report_unmade(&self) -> bool {
        self.domain_results
            .is_some_and(|domain| domain.prefetch == DomainPrefetch::None && domain.batch_last)
            && crate::blastinput::app::prefetch_seqs_limit().is_err()
    }

    /// The database whose walk loads the call's `Hit`s of its held reports
    /// (`held_report::HeldOf`): the domain database's for a deltablast domain section
    /// (`domain_results`), else `-db`'s. Every call makes its held reports where NCBI makes them
    /// (`blast_xml::BlastpXml::made`), and a call whose documents the run's other calls continue
    /// hands its kept `Search`es and held `Hit`s on (`held_report::HeldCarries`).
    pub(super) fn held_of(&self) -> crate::algorithm::blastp::held_report::HeldOf {
        if self.domain_results.is_some() {
            crate::algorithm::blastp::held_report::HeldOf::Domain
        } else {
            crate::algorithm::blastp::held_report::HeldOf::Db
        }
    }
}

/// The environment that NCBI's blastp reads around its search that LOSAT rejects:
/// `BL2SEQ_LEGACY` in a search of subject records (`fasta_subjects`). The values that NCBI
/// converts in each query batch stop its first batch: `CHUNK_SIZE` and `OVERLAP_CHUNK_SIZE` in its
/// query splitter (`read_query_batches`; not `OVERLAP_CHUNK_SIZE` in RPSBLAST, whose queries it
/// never splits) and `PRE_FETCH_SEQS_LIMIT` in its prefetch (`run_call`). Other batch
/// sizes change a blastp report only through the query batches (`read_query_batches`; the redo of
/// a query reads the heaps of its batch, `kappa_query_batches`) and the query split
/// (`search_split_query_batches`).
fn check_blastp_environment(app: BlastpApp, fasta_subjects: bool) -> Result<()> {
    crate::blastinput::app::check_search_environment(app.name(), fasta_subjects)
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/prelim_stage.cpp:145-188
// NCBI reference (598d8ae6): c++/src/algo/blast/api/prelim_stage.cpp:219-283
// NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:215-219
// NCBI searches every query batch on its own (RP-4). A blastp query's preliminary hit list
// does not depend on the other queries of its batch, so the batches that NCBI does not
// split are the search of all queries above; the queries of a batch that NCBI splits
// (`blastp/protein_query_split.rs`) take the merged hit lists of the batch's query chunks,
// each searched as a query set of its parts. NCBI gives a chunk the options' search spaces of
// its batch's contexts (`SplitQuery_SetEffectiveSearchSpace`: one context per query, 0 for a
// query whose Karlin-Altschul block failed on the whole query; `option_space_of_query`,
// `BlastpRanges::split_search_spaces`), which the chunk's setup reads by the context's index in
// the chunk (a part of another query than the batch's query of that index, in general), and
// the chunk's own length adjustments; a context given 0 gets the space of its own part. With
// Spouge's FSC the preliminary cutoffs and E-values do not read them; psiblast's `-sum_stats
// true` links with them, and without the Gumbel block (`OLD_FSC`) the cutoffs read them. A
// chunk whose contexts all fail the Karlin-Altschul setup finds nothing, as NCBI ignores its
// error. EXPERIMENT (LOSAT_X_BPLKPAHEAD): in the block search the last chunk searched here has the
// block's last table, whose search starts the next block's build (`x_ahead`,
// `XAheadBlock::x_last_table`).
//
// NCBI reference (598d8ae6): c++/src/algo/blast/api/prelim_stage.cpp:219-221
// NCBI reference (598d8ae6): c++/src/algo/blast/api/split_query_aux_priv.cpp:173-181
#[allow(clippy::too_many_arguments)]
fn search_split_query_batches(
    args: &ResolvedBlastpArgs,
    query_records: &[FastaRecord],
    input_records: &[FastaRecord],
    subject_source: BlastpSubjectSource<'_>,
    subject_label: &str,
    outputs: &mut ReportOutputs<'_>,
    blastp_parallel_pool: &crate::utils::threading::SearchPool<'_>,
    query_lengths: &[usize],
    option_space_of_query: &dyn Fn(usize) -> Result<i64>,
    query_input: &seq_range::QueryInput,
    query_batch_skipped: &[bool],
    preliminary_hit_lists: &mut [Option<BlastpHitList>],
    x_compact_hit_lists: &mut [Option<BlastpHitList<XPrelimHsp>>],
    reports: &BlastpReports<'_>,
    x_ahead: &x_lookup_ahead::XAheadBlock<'_>,
) -> Result<()> {
    use crate::algorithm::blastp::protein_query_split::{
        split_protein_batch, ChunkStep, SplitBatchSteps,
    };
    // The call's search strategy requests, which a failed chunk's error follows; none in a block's
    // search beside the block before's final stage (`BlastpReports::x_staged`).
    let (x_prolog, call) = (
        reports.x_prolog,
        reports.call_requests.filter(|_| !reports.x_staged),
    );
    if !split_steps::splits_batches(args) {
        return Ok(());
    }
    let sizes = protein_query_split_sizes(10000)?;
    let batch_size = args.query_batch_size()?;
    let subjects_in_hand = split_steps::subjects_in_hand(subject_source);
    // The batches count whole records (`seq_range::QueryInput::batches`); a batch is
    // split by the lengths of its searched queries (their intervals with `-query_loc`). A batch of
    // invalid queries only is not searched (local_blast.cpp:177-180, cited at
    // `split_steps::call_steps`), so it is not split either.
    let batches: Vec<_> = query_input
        .batches(batch_size)
        .into_iter()
        .map(|batch| batch.searched)
        .filter(|searched| !searched.is_empty() && !query_batch_skipped[searched.start])
        .map(|range| {
            let chunks = split_protein_batch(&query_lengths[range.clone()], sizes);
            (range, chunks)
        })
        .collect();
    // EXPERIMENT (LOSAT_X_BPLKPAHEAD): the last chunk of the last split batch (its batch's index).
    let last_split = batches
        .iter()
        .rposition(|(_, chunks)| chunks.as_ref().is_some_and(|chunks| !chunks.is_empty()));
    for (index, (range, chunks)) in batches.into_iter().enumerate() {
        let Some(chunks) = chunks else {
            // A later round that the round driver split (`psi_round::run_queries`, the same
            // lengths and sizes) has no PSSM words to search: its chunks must run here.
            anyhow::ensure!(
                args.psi_search
                    .as_deref()
                    .is_none_or(|psi| psi.split_setup.is_none()),
                "internal error of LOSAT's {}: a later round set up as split has no query chunk",
                args.program_name()
            );
            continue;
        };
        // NCBI's stops in the search of the batch come in its order (`SplitBatchSteps`), in the
        // batch's form (`split_steps::batch_failure`): a chunk without a query before any chunk is
        // set up, then chunk by chunk a chunk that NCBI would split again, and D13's gaps of a
        // negative CHUNK_SIZE above a negative OVERLAP_CHUNK_SIZE at the first chunk with a valid
        // context whose search reads subjects in hand. The call's search above has met the setup's
        // failures and the reads (`split_steps::call_steps` puts them where a split batch meets
        // them first), so the steps have none: a chunk's validity is read only where D13 decides.
        let stop = |refusal: anyhow::Error| split_steps::batch_failure(args, range.start, refusal);
        let mut steps =
            SplitBatchSteps::new(args.program_name(), &chunks, sizes, None, Ok(()), &stop)?;
        let mut merged: Vec<Option<BlastpHitList>> = (0..range.len()).map(|_| None).collect();
        // The options' search spaces of the batch's contexts (one per query), which every chunk
        // reads by its own context index (`SplitQuery_SetEffectiveSearchSpace`, cited at
        // `stats::setup::preliminary_option_space`): computed once for the batch, 0 for a query
        // whose Karlin-Altschul block failed on the whole query (unless `-searchsp` gives it).
        let batch_option_spaces: Vec<i64> = range
            .clone()
            .map(option_space_of_query)
            .collect::<Result<_>>()?;
        for (chunk_index, chunk) in chunks.iter().enumerate() {
            let parts = split_steps::chunk_parts(
                args,
                (query_records, input_records),
                query_input,
                range.start,
                chunk,
            );
            let valid =
                !steps.gap_step_pending(subjects_in_hand) || split_steps::chunk_valid(args, &parts);
            if steps.before_read(chunk, valid)? == ChunkStep::Skip {
                continue;
            }
            steps.before_search(subjects_in_hand)?;
            let mut chunk_lists = Vec::new();
            let part_input = seq_range::QueryInput::whole(&parts);
            // NCBI reference (598d8ae6): c++/src/algo/blast/api/split_query_aux_priv.cpp:191-196
            // A chunk is set up without the PSSM: a split later round's chunks are searched as
            // round 1's, with the round's options (its composition-based statistics mode and
            // search spaces).
            let mut chunk_args = args.clone();
            chunk_args.psi_search = None;
            let searched = run_resolved_in_pool(
                chunk_args,
                &parts,
                subject_source,
                "",
                subject_label,
                outputs,
                blastp_parallel_pool,
                Some(PrelimOnly::Chunk(&mut chunk_lists)),
                &BlastpRanges {
                    input_records: &parts,
                    query_input: &part_input,
                    subject_placements: &seq_range::Placements::default(),
                    subject_kept: seq_range::KeptSearched::none(),
                    x_ordinal_base: 0,
                    shared_batch: None,
                    searched_base: 0,
                    split_search_spaces: Some(&batch_option_spaces),
                },
                // A chunk's search ends after its preliminary stage, before any report.
                // EXPERIMENT (LOSAT_X_BPQBLOCK): a chunk of a block after the first follows the
                // first block's outfmt 0 prolog (`preliminary_search_error`).
                &BlastpReports {
                    x_staged: reports.x_staged,
                    ..BlastpReports::prelim_only(x_prolog)
                },
                if Some(index) == last_split && chunk_index + 1 == chunks.len() {
                    x_ahead.x_last_table()
                } else {
                    x_lookup_ahead::XAheadBlock::none()
                },
            );
            // A chunk's search that fails is its batch's (`preliminary_search_error`): the
            // requests of the call's batches up to it come before the error (NCBI searched the
            // batches before it, one at a time, and wrote their requests). No NCBI error reaches
            // here today: a chunk reads the database only for a valid context of its parts, whose
            // query is valid in the call, so the call's own search above has read the same
            // database and made the same checks first (`first_oid_read_fails`, the reads,
            // `OLD_FSC`'s average length; RG K4b review M1b, probe K/k4b/agent6/m1b: an all-X query
            // longer than a chunk, a query whose second chunk is all X, an empty database and one
            // without its sequence file, 28 cases equal to NCBI). Such an error would write no
            // reader messages of its batch, and the reports of the batches before it would be
            // missing. A stop of the chunk's own search that is a batch's
            // (`ErrorAfterBatchReports`, naming the chunk's call's first query) is the batch's:
            // NCBI searches the chunk in the batch's search, after the reports of the batches
            // before.
            if let Err(error) = searched {
                if error.is::<crate::blastinput::app::ErrorAfterBatchReports>() {
                    let refusal = crate::blastinput::app::ErrorAfterBatchReports::held(error);
                    return Err(split_steps::batch_failure(args, range.start, refusal));
                }
                if let Some(call) = call {
                    call.end_at(range.end)?;
                    write_request_posts(args, &mut *outputs.diagnostics)?;
                }
                return Err(error);
            }
            let chunk_parts: Vec<super::query_split::BlastpChunkPart> = chunk
                .queries
                .iter()
                .zip(&chunk.context_offsets)
                .map(|(part, &offset)| super::query_split::BlastpChunkPart {
                    batch_query: part.query,
                    q_idx: (range.start + part.query) as u32,
                    offset,
                    query_length: query_lengths[range.start + part.query],
                })
                .collect();
            // NCBI reference (598d8ae6): c++/src/algo/blast/api/split_query_cxx.cpp:174-178
            super::query_split::merge_query_chunk(
                &mut merged,
                chunk_lists,
                &chunk_parts,
                sizes.overlap as u32 as i32,
            );
        }
        for (local, list) in merged.into_iter().enumerate() {
            // The chunks' list replaces the compact one too.
            let q_idx = range.start + local;
            x_compact_hit_lists[q_idx] = None;
            preliminary_hit_lists[q_idx] = list;
        }
    }
    Ok(())
}

// EXPERIMENT (LOSAT_X_BPLKPAHEAD): the next query block's query frames, lookup table and contexts
// built during the block before it (`x_query_blocks.rs` block search).
pub(super) mod x_lookup_ahead;
// EXPERIMENT (LOSAT_X_BPQBLOCK): a block's final stage, prefetch and reports beside the next
// block's search through its redo (`search_after_formatter`'s block loop).
mod x_block_overlap;
// EXPERIMENT (LOSAT_X_BPQBLOCK): the search of all queries after a block that LOSAT refuses.
pub(super) mod x_hand_over;

// `-lcase_masking`: the word scan of a `-subject` with lower-case letters over its scan ranges.
pub(crate) mod x_soft_subject;
// BLASTP's sequences for the query-anchored reports (outfmt 1 to 4).
mod anchored;

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_filter.c:1381-1382
/// The query frames of a search: each record encoded with the search's SEG parameters
/// (`encode_protein_query_frame_with_seg`; `encode_protein_query_frame_soft_masked` with
/// `-soft_masking true`; `encode_protein_query_frame_lcase` with `-lcase_masking`).
/// `run_call` encodes its queries with it, and so
/// does the build of the next block's lookup ahead of that block (LOSAT_X_BPLKPAHEAD,
/// `x_lookup_ahead.rs`).
fn blastp_query_frames(
    args: &ResolvedBlastpArgs,
    query_records: &[FastaRecord],
) -> Vec<Vec<QueryFrame>> {
    blastp_query_frames_marked(args, query_records, false)
}

/// `blastp_query_frames`; with `marked` and LOSAT_TIMING the encoding and the SEG go to the
/// common line (`encode_protein_query_frame_with_seg_timed`). Only the search's own call marks.
fn blastp_query_frames_marked(
    args: &ResolvedBlastpArgs,
    query_records: &[FastaRecord],
    marked: bool,
) -> Vec<Vec<QueryFrame>> {
    let seg_params = args.seg.params();
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_setup.c:621-624
    query_records
        .iter()
        .map(|record| {
            vec![if args.lcase_masking {
                encode_protein_query_frame_lcase(
                    record.seq(),
                    seg_params.as_ref(),
                    args.soft_masking,
                    marked,
                )
            } else if args.soft_masking {
                encode_protein_query_frame_soft_masked(record.seq(), seg_params.as_ref(), marked)
            } else if marked {
                encode_protein_query_frame_with_seg_timed(record.seq(), seg_params.as_ref())
            } else {
                encode_protein_query_frame_with_seg(record.seq(), seg_params.as_ref())
            }]
        })
        .collect()
}

// No NCBI counterpart: reads the LOSAT_X_BPLK16 switch once; it does not change any value NCBI
// computes.
/// EXPERIMENT (LOSAT_X_BPLK16): strict set (on unless `0`). Exact blastp's block tables hold 16-bit hits in 8-byte cells where the lookup query is at most 65,535
/// letters (`BlastAaLookupTable<BackboneCell16>`, lookup/backbone.rs), halving the overflow array
/// and the cells; the hits are the same in the same order.
fn x_bplk16() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| crate::utils::xswitch::on("LOSAT_X_BPLK16"))
}

// No NCBI counterpart: chooses LOSAT's table (LOSAT_X_BPLK16); it does not change any value NCBI
// computes.
/// EXPERIMENT (LOSAT_X_BPLK16): whether a table of `args`' search may have 16-bit hits: a search
/// with a window (the fused two-hit loop scans it; the offset-pair scan of a search without one
/// reads the 32-bit table) that is not a query chunk of a split batch (`x_chunk`).
fn x_bplk16_for(args: &ResolvedBlastpArgs, x_chunk: bool) -> bool {
    args.window_size > 0 && !x_chunk
}

// No NCBI counterpart: LOSAT_X_BPLK16's table in the runtime lookup; it does not change any value
// NCBI computes.
/// EXPERIMENT (LOSAT_X_BPLK16): the runtime lookup of a table built with the switch on, counted for
/// `LOSAT_X_REACH` (taken: the table has 16-bit hits).
fn x_bp_runtime_lookup(built: XBpLookup) -> BlastpRuntimeLookup {
    crate::utils::xreach::x_reach!("LOSAT_X_BPLK16", matches!(built, XBpLookup::Narrow(_)));
    match built {
        XBpLookup::Wide(table) => BlastpRuntimeLookup::Aa(table),
        XBpLookup::Narrow(table) => BlastpRuntimeLookup::Aa16(table),
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:237,245
/// The lookup table of exact blastp (`AaLookupTable`) and the query contexts of `query_frames`, as
/// `call_lookup` (`blast_engine/call_setup.rs`) builds them, of the search's word size (3, 2:
/// blastp-short and `-word_size 2`, item SC3, or 4, item SC8b). The threshold takes the x86-64
/// conversion: `INT_MIN` for a threshold beyond `Int4` (every word). The table is filled in place,
/// without the reference builder's chains (lookup/x_lut_direct.rs); a table of 4-letter words by
/// the joint builder on `pool`'s threads (`x_bp_build_wide_lookup`). The build of the next block's table ahead of that block
/// (LOSAT_X_BPLKPAHEAD, `x_lookup_ahead.rs`, `blastp_aa_lookup_ahead`) takes the same threshold and
/// query frames and gives the same table; the Karlin parameters it is passed are not used.
fn blastp_aa_lookup(
    args: &ResolvedBlastpArgs,
    query_frames: &[Vec<QueryFrame>],
    words: TableWords<'_>,
    x_chunk: bool,
    pool: &crate::utils::threading::SearchPool<'_>,
) -> (BlastpRuntimeLookup, Vec<QueryContext>) {
    // `-word_size 4` (item SC8b): the joint builder of 32-bit indices on the pool's threads.
    if let Some((lookup, contexts)) = crate::algorithm::tblastx::lookup::x_bp_build_wide_lookup(
        query_frames,
        words,
        crate::core::blast_util::ncbi_int4_from_double(args.threshold),
        args.scoring.matrix,
        args.word_size,
        pool,
    ) {
        return (BlastpRuntimeLookup::Aa(lookup), contexts);
    }
    // EXPERIMENT (LOSAT_X_BPLK16): the table of 16-bit hits where the switch is on.
    if x_bplk16() {
        let (built, contexts) = x_bp_build_ncbi_lookup_as(
            query_frames,
            words,
            crate::core::blast_util::ncbi_int4_from_double(args.threshold),
            false,
            x_bplk16_for(args, x_chunk),
            args.scoring.matrix,
            args.word_size,
        );
        return (x_bp_runtime_lookup(built), contexts);
    }
    // Another matrix than BLOSUM62, or `-word_size 2` (item SC3): the same table of the matrix's
    // words of that size (`x_bp_build_ncbi_lookup` builds BLOSUM62's words of 3).
    if args.scoring.matrix != ScoringMatrix::Blosum62
        || args.word_size != crate::algorithm::tblastx::lookup::LOOKUP_WORD_LENGTH
    {
        return match x_bp_build_ncbi_lookup_as(
            query_frames,
            words,
            crate::core::blast_util::ncbi_int4_from_double(args.threshold),
            false,
            false,
            args.scoring.matrix,
            args.word_size,
        ) {
            (XBpLookup::Wide(lookup), contexts) => (BlastpRuntimeLookup::Aa(lookup), contexts),
            (XBpLookup::Narrow(_), _) => unreachable!("a build without `narrow` has Int4 hits"),
        };
    }
    let (lookup, contexts) = x_bp_build_ncbi_lookup(
        query_frames,
        words,
        crate::core::blast_util::ncbi_int4_from_double(args.threshold),
        false,
    );
    (BlastpRuntimeLookup::Aa(lookup), contexts)
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:245
/// EXPERIMENT (LOSAT_X_BPLKPAHEAD): `blastp_aa_lookup`'s table and contexts (the same arguments),
/// built on the vectors and with the neighbour lists that `spares` keeps
/// (`XAaSpares::x_build_ahead`, where `XAaSpares::x_applies`); `None` where no table was made (the
/// block then builds its own).
fn blastp_aa_lookup_ahead(
    args: &ResolvedBlastpArgs,
    query_frames: &[Vec<QueryFrame>],
    words: TableWords<'_>,
    spares: &crate::algorithm::tblastx::lookup::XAaSpares,
) -> Option<(BlastpRuntimeLookup, Vec<QueryContext>)> {
    // `-word_size 4` (item SC8b): no table ahead; the block builds its own on the pool's threads
    // (`blastp_aa_lookup`).
    if !crate::algorithm::tblastx::lookup::x_pair_lut::x_direct_covers(args.word_size) {
        return None;
    }
    // EXPERIMENT (LOSAT_X_BPLK16): the table of 16-bit hits where the switch is on (a block of the
    // block loop is never a query chunk).
    if x_bplk16() {
        let threshold = crate::core::blast_util::ncbi_int4_from_double(args.threshold);
        if x_bplk16_for(args, false) {
            let (built, contexts) = spares.x_build_ahead16(
                query_frames,
                words,
                threshold,
                false,
                args.scoring.matrix,
                args.word_size,
            )?;
            return Some((x_bp_runtime_lookup(built), contexts));
        }
        let (lookup, contexts) = spares.x_build_ahead(
            query_frames,
            words,
            threshold,
            &lookup_protein_params_ungapped(args.scoring.matrix),
            false,
            args.scoring.matrix,
            args.word_size,
        )?;
        return Some((x_bp_runtime_lookup(XBpLookup::Wide(lookup)), contexts));
    }
    let (lookup, contexts) = spares.x_build_ahead(
        query_frames,
        words,
        crate::core::blast_util::ncbi_int4_from_double(args.threshold),
        &lookup_protein_params_ungapped(args.scoring.matrix),
        false,
        args.scoring.matrix,
        args.word_size,
    )?;
    Some((BlastpRuntimeLookup::Aa(lookup), contexts))
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:245
/// EXPERIMENT (LOSAT_X_BPLKREUSE): `blastp_aa_lookup`'s table and contexts (the same arguments),
/// built on the vectors of the block before that `spare` keeps
/// (`XAaSpares::x_build_on_block_spare`); a table of 4-letter words (item SC8b) is
/// `blastp_aa_lookup`'s, on `pool`'s threads.
fn blastp_aa_lookup_on_block_spare(
    args: &ResolvedBlastpArgs,
    query_frames: &[Vec<QueryFrame>],
    words: TableWords<'_>,
    spare: &crate::algorithm::tblastx::lookup::XAaSpares,
    x_chunk: bool,
    pool: &crate::utils::threading::SearchPool<'_>,
) -> (BlastpRuntimeLookup, Vec<QueryContext>) {
    if !crate::algorithm::tblastx::lookup::x_pair_lut::x_direct_covers(args.word_size) {
        return blastp_aa_lookup(args, query_frames, words, x_chunk, pool);
    }
    // EXPERIMENT (LOSAT_X_BPLK16): the table of 16-bit hits where the switch is on.
    if x_bplk16() {
        let threshold = crate::core::blast_util::ncbi_int4_from_double(args.threshold);
        if x_bplk16_for(args, x_chunk) {
            let (built, contexts) = spare.x_build_on_block_spare16(
                query_frames,
                words,
                threshold,
                false,
                args.scoring.matrix,
                args.word_size,
            );
            return (x_bp_runtime_lookup(built), contexts);
        }
        let (lookup, contexts) = spare.x_build_on_block_spare(
            query_frames,
            words,
            threshold,
            &lookup_protein_params_ungapped(args.scoring.matrix),
            false,
            args.scoring.matrix,
            args.word_size,
        );
        return (x_bp_runtime_lookup(XBpLookup::Wide(lookup)), contexts);
    }
    let (lookup, contexts) = spare.x_build_on_block_spare(
        query_frames,
        words,
        crate::core::blast_util::ncbi_int4_from_double(args.threshold),
        &lookup_protein_params_ungapped(args.scoring.matrix),
        false,
        args.scoring.matrix,
        args.word_size,
    );
    (BlastpRuntimeLookup::Aa(lookup), contexts)
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:1349-1354
/// The compressed lookup table of blastp-fast (`CompressedAaLookupTable`) and the query contexts of
/// `query_frames`, as `call_lookup` (`blast_engine/call_setup.rs`) builds them: `query_batches` and
/// `query_lengths` are the search's (its batches of the whole input, its records' lengths), and
/// `x_for` says which build of a block search this is (the spare vectors it takes,
/// `x_query_blocks::XLookupFor`; a query chunk's NCBI tables are its one table). `x_appends` is
/// the most appends of the build where the block search counted them
/// (`x_query_blocks::x_block_appends`), else 0.
#[allow(clippy::too_many_arguments)]
fn blastp_compressed_lookup(
    args: &ResolvedBlastpArgs,
    query_frames: &[Vec<QueryFrame>],
    query_batches: &[seq_range::RangedBatch],
    query_lengths: &[usize],
    blastp_parallel_pool: &crate::utils::threading::SearchPool<'_>,
    x_for: super::x_query_blocks::XLookupFor,
    x_appends: usize,
) -> Result<(BlastpRuntimeLookup, Vec<QueryContext>)> {
    // Another matrix than BLOSUM62: `blastp_matrix_compressed_lookup`.
    if args.scoring.matrix != ScoringMatrix::Blosum62 {
        return blastp_matrix_compressed_lookup(
            args,
            query_frames,
            query_batches,
            query_lengths,
            blastp_parallel_pool,
            x_for,
            x_appends,
        );
    }
    let query_chunk = x_for == super::x_query_blocks::XLookupFor::QueryChunk;
    // EXPERIMENT (LOSAT_X_BPQBLOCK): the contexts' Karlin blocks on the search's pool
    // (`x_query_blocks::x_bp_lookup_query`); without the switch
    // `prepare_blosum62_lookup_query_for_word_size`. EXPERIMENT (LOSAT_X_BPLKPFLAT): they
    // can be left to the build below and set after it (`x_query_blocks::XLookupFlat`); a
    // query chunk takes no spare table vectors.
    let (x_flat, query, mut locations, mut contexts) =
        super::x_query_blocks::XLookupFlat::lookup_query(
            query_frames,
            args.word_size,
            ScoringMatrix::Blosum62,
            blastp_parallel_pool,
            x_for,
        );
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:1292
    // One table for the query batches that have tables of NCBI's (`call_table_segments`, which
    // keeps their lookup segments only). With LOSAT_X_BPQBLOCK the queries are a block of whole
    // batches, and `query_batches` are the block's batches of the whole input.
    call_table_segments(
        args,
        query_batches,
        query_lengths,
        &contexts,
        &mut locations,
        query_chunk,
    )?;
    // EXPERIMENT (LOSAT_X_BPCLUT; BPCLUT is a strict-set switch): the same table built
    // flat, each cell's hits in one slice in NCBI's scan order (lookup/x_clut_direct.rs), by
    // the search's pool when it has more than one thread (lookup/x_clut_par.rs); without the
    // switch `try_build_blosum62_compressed_lookup`.
    let lookup = x_bp_build_compressed_lookup(
        args.word_size,
        crate::core::blast_util::ncbi_int4_from_double(100.0 * args.threshold),
        &query,
        &locations,
        blastp_parallel_pool,
        x_flat.build_args(x_appends),
    )
    .context("failed to build NCBI compressed amino-acid lookup table")??;
    let lookup = match lookup {
        XCompressedLookup::Reference(lookup) => {
            // The flat build declined (a backbone past its stripes): the reference builder ran.
            if x_bpclut_on() {
                crate::utils::xreach::x_reach!("LOSAT_X_BPCLUT", false);
            }
            BlastpRuntimeLookup::Compressed(lookup)
        }
        XCompressedLookup::Flat(lookup) => {
            crate::utils::xreach::x_reach!("LOSAT_X_BPCLUT", true);
            BlastpRuntimeLookup::CompressedFlat(lookup)
        }
    };
    x_flat.finish(&mut contexts);
    Ok((lookup, contexts))
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:1303-1310
/// [`blastp_compressed_lookup`] of a matrix other than BLOSUM62 (items SC2b, SC2d-2): the contexts
/// with the Karlin blocks of the matrix's scores (`XLookupFlat::lookup_query`:
/// `prepare_matrix_lookup_query_for_word_size`, on the search's pool where it has more than one
/// thread), the lookup segments of NCBI's tables of the query batches (`call_table_segments`) and the compressed
/// table of the matrix's words (`x_bp_build_compressed_lookup_of`: the flat table, by the search's
/// pool where it has more than one thread, on the spare vectors of `x_for` as BLOSUM62's; the
/// reference one where the flat builders decline or with `LOSAT_X_BPCLUT=0`). `x_appends` goes to the build as BLOSUM62's (only BLOSUM62's serial builder
/// reserves it, `x_build_flat_in_pool`).
#[inline(never)]
fn blastp_matrix_compressed_lookup(
    args: &ResolvedBlastpArgs,
    query_frames: &[Vec<QueryFrame>],
    query_batches: &[seq_range::RangedBatch],
    query_lengths: &[usize],
    blastp_parallel_pool: &crate::utils::threading::SearchPool<'_>,
    x_for: super::x_query_blocks::XLookupFor,
    x_appends: usize,
) -> Result<(BlastpRuntimeLookup, Vec<QueryContext>)> {
    let query_chunk = x_for == super::x_query_blocks::XLookupFor::QueryChunk;
    let (x_flat, query, mut locations, mut contexts) =
        super::x_query_blocks::XLookupFlat::lookup_query(
            query_frames,
            args.word_size,
            args.scoring.matrix,
            blastp_parallel_pool,
            x_for,
        );
    call_table_segments(
        args,
        query_batches,
        query_lengths,
        &contexts,
        &mut locations,
        query_chunk,
    )?;
    let lookup = x_bp_build_compressed_lookup_of(
        args.scoring.matrix,
        args.word_size,
        crate::core::blast_util::ncbi_int4_from_double(100.0 * args.threshold),
        &query,
        &locations,
        blastp_parallel_pool,
        x_flat.build_args(x_appends),
    )
    .ok_or_else(|| {
        anyhow::anyhow!(
            "-word_size {} (the compressed lookup table) is not supported by LOSAT's BLASTP",
            args.word_size
        )
    })??;
    let lookup = match lookup {
        XCompressedLookup::Reference(lookup) => {
            // The flat builders declined: the reference builder ran.
            if x_bpclut_on() {
                crate::utils::xreach::x_reach!("LOSAT_X_BPCLUT", false);
            }
            BlastpRuntimeLookup::Compressed(lookup)
        }
        XCompressedLookup::Flat(lookup) => {
            crate::utils::xreach::x_reach!("LOSAT_X_BPCLUT", true);
            BlastpRuntimeLookup::CompressedFlat(lookup)
        }
    };
    x_flat.finish(&mut contexts);
    Ok((lookup, contexts))
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_stat.c:2771-2803 (cited at
// `x_context_karlin` in lookup/backbone.rs)
/// The contexts of a call that scans with another table than its own, as each table's builder
/// prepares them (`prepare_matrix_lookup_query_for_word_size` of the search's matrix and word size;
/// their Karlin blocks on the pool's threads), and an empty table: rpsblast's (its letters and
/// `kbp_std`, the composition with the matrix, and validity: the search scans with the database's
/// prebuilt table), and EXPERIMENT (LOSAT_X_BPQBLOCK) those of the search of all queries whose
/// preliminary stage runs in blocks (`run_call`'s `x_blocks`), each of which builds its own (unit
/// test `x_blocks_contexts_are_the_builders_contexts`).
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_stat.c:2746-2748
fn x_blocks_contexts(
    args: &ResolvedBlastpArgs,
    query_frames: &[Vec<QueryFrame>],
    pool: &crate::utils::threading::SearchPool<'_>,
) -> Result<(BlastpRuntimeLookup, Vec<QueryContext>)> {
    let (_, _, contexts) =
        crate::algorithm::tblastx::lookup::prepare_matrix_lookup_query_for_word_size(
            query_frames,
            args.word_size,
            false,
            args.scoring.matrix,
            Some(pool),
        );
    pool.stop().check()?;
    Ok((empty_aa_lookup(args.word_size), contexts))
}

// No NCBI counterpart: a table that no scan reads; it changes no value NCBI computes.
/// An empty table of exact blastp's words of `word_size`, for a call that scans with another
/// table: rpsblast's of the database, or each block's of the preliminary stage in blocks
/// (`x_blocks_contexts`).
fn empty_aa_lookup(word_size: usize) -> BlastpRuntimeLookup {
    BlastpRuntimeLookup::Aa(crate::algorithm::tblastx::lookup::BlastAaLookupTable {
        backbone: Vec::new().into(),
        overflow: Vec::new().into(),
        pv: vec![0; crate::algorithm::tblastx::lookup::x_pv_words(0, 0)],
        frame_bases: Vec::new(),
        num_contexts: 0,
        query_length: 0,
        word_length: word_size as i32,
        alphabet_size: crate::core::blast_util::BLASTAA_SIZE as i32,
        charsize: 5,
        mask: 0,
        longest_chain: 0,
        threshold: 0,
        row_max: Vec::new(),
    })
}

// No NCBI counterpart: memory only (which vectors a later build may take).
/// Whether a later block's build may take the vectors of exact blastp's `table`: those of the
/// direct builders' word sizes (2 and 3); the joint builder of a table of 4-letter words (item
/// SC8b, `blastp_aa_lookup`) takes none, so those are freed with the table.
fn x_bp_aa_vectors_reused(table: &crate::algorithm::tblastx::lookup::BlastAaLookupTable) -> bool {
    crate::algorithm::tblastx::lookup::x_pair_lut::x_direct_covers(table.word_length as usize)
}

// No NCBI counterpart: memory only; it changes no value NCBI computes.
/// EXPERIMENT (LOSAT_X_BPLKDROP): a strict-set switch, on unless it is `0`. The search's lookup
/// table after its preliminary stage, which nothing reads any more: kept (`Some`) only where the
/// search gives its vectors to a spare at its end that a later block's build may take
/// (`x_query_blocks::x_bp_lookup_spare` / `x_bp_aa_spares` / `x_bp_aa_block_spare` and
/// `XAheadBlock::x_table_taken_later`), or with the switch off; otherwise dropped here, before the
/// redo, instead of at the search's end. Item SC2d: first, where the next block's flat table is built
/// ahead, the table's vectors go to that build, which goes on beside the rest of this block's search
/// (`XAheadBlock::after_prelim`; `None`).
fn x_lookup_after_prelim(
    lookup: BlastpRuntimeLookup,
    pool: &crate::utils::threading::SearchPool<'_>,
    ahead: &x_lookup_ahead::XAheadBlock<'_>,
) -> Option<BlastpRuntimeLookup> {
    let lookup = ahead.after_prelim(lookup)?;
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    if !*ON.get_or_init(|| crate::utils::xswitch::on("LOSAT_X_BPLKDROP")) {
        return Some(lookup);
    }
    let taken_later = ahead.x_table_taken_later()
        && match &lookup {
            BlastpRuntimeLookup::CompressedFlat(_) => {
                super::x_query_blocks::x_bp_lookup_spare(pool).is_some()
            }
            BlastpRuntimeLookup::Aa(table) if !x_bp_aa_vectors_reused(table) => false,
            BlastpRuntimeLookup::Aa(_) | BlastpRuntimeLookup::Aa16(_) => {
                super::x_query_blocks::x_bp_aa_spares(pool).is_some()
                    || super::x_query_blocks::x_bp_aa_block_spare(pool).is_some()
            }
            BlastpRuntimeLookup::Compressed(_) => false,
        };
    crate::utils::xreach::x_reach!("LOSAT_X_BPLKDROP", !taken_later);
    if taken_later {
        return Some(lookup);
    }
    // A table of 4-letter words (item SC8b; its vectors are not reused) gives its mapped
    // backbone and overflow to the next block's build (`x_wide_give_back`); its other vectors are
    // freed here. Freed here too, they were mapped and faulted anew by every build (BLASTP
    // `-word_size 4`, 300 yeast proteins x the yeast proteins at 8 threads, 13 builds: 306k
    // faults with the pools given to at BLASTX's drop only, 141k with this drop too, dev 163k;
    // wall 0.997 of dev's with the builds' scratch freed on the builds' own threads, as now, and
    // 1.010-1.021 with a thread of its own for those frees, which took a CPU from a worker; max
    // RSS 115 MB, dev 134-139 MB; ws node 1, n = 5-7, 2026-12-07).
    if let BlastpRuntimeLookup::Aa(mut table) = lookup {
        crate::algorithm::tblastx::lookup::x_wide_give_back(&mut table);
    }
    None
}

/// A call of the preliminary stage only, which writes no report and hands its hit lists to its
/// caller: a query chunk of a split batch (`search_split_query_batches`), whose lists leave as
/// lists of full HSPs, or (EXPERIMENT LOSAT_X_BPQBLOCK) a block of whole batches of the search of
/// all queries (`x_prelim_block_plan`), whose lists leave compact, numbered from the block's first
/// query.
enum PrelimOnly<'a> {
    Chunk(&'a mut Vec<Option<BlastpHitList>>),
    /// deltablast's domain search (`delta_hooks`): the RPS engine's whole search is its
    /// preliminary stage, so the lists, per-query gapped K and moved effective lengths
    /// (`rps_hooks::RpsSearched::moved_lengths`) it hands over are the search's final
    /// ones.
    Domain {
        lists: &'a mut Vec<Option<BlastpHitList>>,
        gapped_k: &'a mut Vec<f64>,
        moved_lengths: &'a mut Vec<(usize, crate::stats::setup::ContextEffLengths)>,
    },
    /// The block's lists, and what the call of all queries made once for all its blocks: its
    /// subjects, encoded, with `-lcase_masking` their scan ranges (`x_soft_subject`), and the
    /// block's query frames (SEG made once); `first_query`: the index among the call's queries of
    /// the block's first (the block counts its queries from it; the diagnostics name the call's).
    Block {
        lists: &'a mut Vec<Option<BlastpHitList<XPrelimHsp>>>,
        subjects: &'a [EncodedProtein],
        soft_subjects: Option<&'a [Vec<(i32, i32)>]>,
        frames: &'a [Vec<QueryFrame>],
        first_query: usize,
    },
}

impl PrelimOnly<'_> {
    /// Whether the call is a query chunk's (its table is of one chunk: no 16-bit hits, no spare
    /// vectors, `XLookupFor::QueryChunk`; its batch is searched).
    fn is_chunk(&self) -> bool {
        matches!(self, PrelimOnly::Chunk(_))
    }

    /// Hands the call's hit lists to its caller where its preliminary stage ends (`run_call`).
    fn hand_off(
        self,
        mut preliminary_hit_lists: Vec<Option<BlastpHitList>>,
        mut x_compact_hit_lists: Vec<Option<BlastpHitList<XPrelimHsp>>>,
        rps_gapped_k: Option<Vec<f64>>,
        rps_moved_lengths: Vec<(usize, crate::stats::setup::ContextEffLengths)>,
    ) {
        match self {
            PrelimOnly::Domain {
                lists,
                gapped_k,
                moved_lengths,
            } => {
                *lists = preliminary_hit_lists;
                *gapped_k = rps_gapped_k.unwrap_or_default();
                *moved_lengths = rps_moved_lengths;
            }
            PrelimOnly::Chunk(chunk_lists) => {
                // A chunk's lists leave as `BlastpHitList`s of full HSPs, so the chunk merge
                // (`query_split.rs`) reads what it reads from a search without chunks.
                x_finish_compact_lists(&mut preliminary_hit_lists, &mut x_compact_hit_lists);
                *chunk_lists = preliminary_hit_lists;
            }
            // EXPERIMENT (LOSAT_X_BPQBLOCK): a block's lists leave compact, to the search of all
            // queries, which moves them to their queries (`x_blocks`); the block's table and
            // scratch are freed when `run_call` returns right after this.
            PrelimOnly::Block { lists, .. } => *lists = x_compact_hit_lists,
        }
    }
}

/// A call of the batches of `query_records` (`run_call`), and, with `-export_search_strategy`, the
/// search strategy's requests of its batches, released where the call ends (`CallRequests`): one
/// place for every way the call ends. A call of the preliminary stage only (`prelim`) has none.
#[allow(clippy::too_many_arguments)]
fn run_resolved_in_pool(
    args: ResolvedBlastpArgs,
    query_records: &[FastaRecord],
    subject_source: BlastpSubjectSource<'_>,
    query_label: &str,
    subject_label: &str,
    outputs: &mut ReportOutputs<'_>,
    blastp_parallel_pool: &crate::utils::threading::SearchPool<'_>,
    prelim: Option<PrelimOnly<'_>>,
    ranges: &BlastpRanges<'_>,
    reports: &BlastpReports<'_>,
    x_ahead: x_lookup_ahead::XAheadBlock<'_>,
) -> Result<()> {
    let call = match (args.strategy.clone(), prelim.is_none()) {
        (Some(strategy), true) => CallRequests::of_call(
            strategy,
            &args,
            query_records,
            subject_source,
            ranges,
            reports.strategy_next,
        ),
        _ => None,
    };
    let reports = BlastpReports {
        call_requests: call.as_ref(),
        ..*reports
    };
    // A negative `-window_size` (a search strategy's; the command line takes none): NCBI's one
    // diagonal table passes from each subject to the next, so the call searches the subjects one
    // after the other on one thread, in NCBI's one-thread order, at any `-num_threads`; every
    // stage of `run_call`, a query chunk's and a block's calls included, takes this pool. A window of 0 or
    // more keeps the caller's.
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_extend.c:162-172
    let x_neg_window_pool = call_window_pool(&args, blastp_parallel_pool.stop());
    let blastp_parallel_pool = x_neg_window_pool.as_ref().unwrap_or(blastp_parallel_pool);
    let result = run_call(
        args,
        query_records,
        subject_source,
        query_label,
        subject_label,
        outputs,
        blastp_parallel_pool,
        prelim,
        ranges,
        &reports,
        x_ahead,
    );
    match &call {
        Some(call) => call.release(&result).and(result),
        None => result,
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_extend.c:162-172
/// The pool of a call whose `-window_size` is negative (`run_resolved_in_pool`): one thread, in
/// NCBI's one-thread order; `None`: the caller's. `stop` is the caller's pool's.
fn call_window_pool<'a>(
    args: &ResolvedBlastpArgs,
    stop: crate::utils::stop::Stop<'a>,
) -> Option<crate::utils::threading::SearchPool<'a>> {
    (args.window_size < 0).then(|| crate::utils::threading::SearchPool::x_serial(stop))
}

/// An ungapped search's failure before the search of its first query batch
/// (`ungapped_setup_failure`).
enum UngappedSetupFailure<'a> {
    /// The error of this batch at its score block (`common::unknown_matrix::batch_error`), after the
    /// reports of the batches before (`reports_then_batch_error`).
    Matrix(&'a seq_range::RangedBatch, anyhow::Error),
    /// LOSAT's refusal of the first searched batch (after the reports of the batches before).
    Refusal(anyhow::Error),
}

/// An ungapped search takes any `-matrix` name (a gapped one stops at NCBI's matrix error with
/// the options): the first query batch that `batch_error` fails, for a name that NCBI's tables do
/// not have. Where it fails none, no batch is searched (`call_setup::call_lookup`).
///
/// NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_gapalign.h:53-54
/// NCBI searches a longer subject in overlapping parts and merges the parts' HSP lists
/// (`Blast_HSPListsMerge`, blast_engine.c:578-584); an ungapped search does not port the merge
/// (BLASTX refuses the same subject, `blastx::database::too_long`). The refusal belongs to the
/// first batch with a valid context, as the reader's errors do.
fn ungapped_setup_failure<'a>(
    call_in: &call_setup::CallSetup<'_, '_>,
    query_batches: &'a [seq_range::RangedBatch],
    query_frames: &[Vec<QueryFrame>],
    query_valid: &[bool],
    subject_source: BlastpSubjectSource<'_>,
) -> Option<UngappedSetupFailure<'a>> {
    use crate::algorithm::common::unknown_matrix::batch_error;
    let args = call_in.args;
    if args.unknown_matrix {
        let matrix = args.named_matrix();
        let searched = query_batches
            .iter()
            .filter(|batch| !batch.searched.is_empty());
        for batch in searched {
            let queries = batch.searched.clone();
            let error = batch_error(
                matrix,
                |scores| {
                    Ok(query_frames[queries.clone()]
                        .iter()
                        .flatten()
                        .any(|frame| scores.is_valid_context(&frame.aa_seq, frame.aa_len)))
                },
                set_up_messages(
                    &call_in.query_records[queries.clone()],
                    call_in.reports.query_scopes,
                    queries.start,
                ),
            );
            if let Some(error) = error {
                return Some(UngappedSetupFailure::Matrix(batch, error));
            }
        }
    }
    // An ungapped search over a subject longer than NCBI's part length: LOSAT's refusal
    // (hard-masked databases split and merge long subjects via `db_masked::hard_chunks`; PHI-BLAST
    // searches NCBI's parts, `phi_hooks::long_subject_prelim`).
    if args.ungapped
        && !args
            .db_mask_resolved
            .as_ref()
            .is_some_and(|mask| mask.is_hard())
        && query_valid.iter().any(|valid| *valid)
    {
        if let Some((what, length)) = subject_source.longest_split() {
            return Some(UngappedSetupFailure::Refusal(too_long_subject_refusal(
                &what, length,
            )));
        }
    }
    None
}

/// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_results.cpp:82-89
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_setup.c:123-125
/// The statistics of each query: what the XML reports print and what the observer receives.
/// A PSSM's search (psiblast's later rounds, `-in_pssm`) reads the PSSM's gapped block there,
/// as its E-values and the pairwise report's `Gapped` line do (`PsiSearch::gapped_karlin`).
fn query_xml_stats(
    args: &ResolvedBlastpArgs,
    gapped_params: KarlinParams,
    contexts: &[QueryContext],
    query_valid: &[bool],
    search_spaces: &[SearchSpace],
    exact_search_spaces: &[Option<i64>],
    rps_gapped_k: Option<&[f64]>,
    queries: usize,
) -> Vec<crate::report::blast_xml::XmlStats> {
    let gapped = args
        .psi_search
        .as_deref()
        .map_or(gapped_params, |psi| psi.gapped_karlin(&gapped_params));
    (0..queries)
        .map(|q_idx| {
            if !query_valid[q_idx] {
                return crate::report::blast_xml::XmlStats::NONE;
            }
            // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_results.cpp:97-103
            // An ungapped search has no `kbp_gap`: the XML statistics are the query's own
            // `kbp_std` (probe 1: kappa 0.12756, lambda 0.314758 of query 1).
            let block = call_setup::context_block(args, &gapped, &contexts[q_idx]);
            // NCBI reference (598d8ae6): c++/src/algo/blast/format/data4xmlformat.cpp:236-251
            // A gapped block that the ancillary data does not keep (a PSSM file's,
            // `stats::tables::ancillary_kept`): the XML takes the query's ungapped block.
            let block = if args.psi_search.is_some()
                && !crate::stats::tables::ancillary_kept(gapped.lambda)
            {
                &contexts[q_idx].karlin_params
            } else {
                block
            };
            crate::report::blast_xml::XmlStats {
                hsp_len: search_spaces[q_idx].length_adjustment as i32,
                eff_space: exact_search_spaces[q_idx]
                    .unwrap_or(search_spaces[q_idx].effective_space.round() as i64),
                // rpsblast: the footer's K, 1.2 times the profile's of the batch's first query
                // (`rps_hooks::rps_search`); the block's for every other.
                kappa: rps_gapped_k.map_or(block.k, |k| k[q_idx]),
                lambda: block.lambda,
                entropy: block.h,
            }
        })
        .collect()
}

/// Whether a call writes the posts of its reads as it makes them (the warning of its search's
/// reads of the reported subjects' headers, its prefetch's posts) instead of with its batch's
/// first report: deltablast's calls, whose round driver wrote the batch's reader messages before
/// the batch's domain search (`psi_round::run_queries`), so that no message of the batch comes
/// after them.
fn posts_as_made(args: &ResolvedBlastpArgs) -> bool {
    args.delta.is_some() || args.domain_formatter.is_some()
}

/// Writes a call's prefetch posts (its titles', then its prefetch's) where the call writes the
/// posts of its reads as it makes them (`posts_as_made`); `prefetch_call` calls it after LOSAT's
/// refusals of the call.
///
/// NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:364-365,490-491
/// deltablast's prefetch of the batch comes before its reports: its posts are written here,
/// after LOSAT's refusals of the call so a refused batch does not post its own prefetch
/// diagnostics before stopping; the others' go with their batch's first report. The archive
/// saves them as it saves the titles' posts: deltablast writes the archive alone (its command
/// line writes one format; the library does not run it), whose batches prefetch only where a run
/// of the archive alone does (`archive_prefetches`); elsewhere the posts here are the lines of the
/// scope's alias id lists, which NCBI writes to standard error itself and no archive saves
/// (`Posts::cerr`). A call whose results NCBI does not prefetch (`results_prefetched`: a domain
/// section with rounds) asks the scope in its report, after the query's warnings: its posts stay
/// for `query_warnings::query_posts`.
fn write_posts_as_made(
    args: &ResolvedBlastpArgs,
    results_prefetched: bool,
    prefetched: &mut report_prep::ReportedPrefetch,
    diagnostics: &mut dyn Write,
) -> Result<()> {
    // A `-subject` set's results hold none (`Sparse`: taking from it would hold a piece each).
    if posts_as_made(args) && !(prefetched.title_posts.is_empty() && prefetched.posts.is_empty()) {
        let title_posts = std::mem::take(&mut prefetched.title_posts);
        let prefetch_posts = match results_prefetched {
            true => std::mem::take(&mut prefetched.posts),
            false => Vec::new(),
        };
        for (_, posts) in title_posts.into_iter().chain(prefetch_posts) {
            posts.write(&mut *diagnostics, args.archive.as_ref())?;
        }
    }
    Ok(())
}

// Whether every format of a call has failed alone, at this call or an earlier one: the call
// writes no report and does not prefetch (`prefetch_call`); the run ends after it
// (`ReportOutputs::end_if_all_failed`: psiblast's rounds, `psi_round::run_queries`, and the
// batches of `search_after_formatter`), where each format's run alone ended with its refusal (line
// RG item X7-2h, review RV2H-1 A3). The one predicate of every program.
pub(crate) use crate::api::local_blast::formats_all_failed;

/// Whether a live XML2 or JSON report (outfmt 13 to 16) is among the call's formats
/// `requested_formats`, and whether a live report of another format is: a format that failed alone
/// (`FormatRefusal::refused` of its output in `outputs`, 1:1) writes nothing, so it is not beside
/// the others (line RG item X7-2h, review RV2H-1 A3).
fn live_reports(
    requested_formats: &[BlastpReport],
    outputs: &[crate::api::local_blast::FormatOutput<'_>],
) -> (bool, bool) {
    let (mut xml2, mut others) = (false, false);
    for (format, output) in requested_formats.iter().zip(outputs) {
        match format {
            _ if output.refusal.refused() => {}
            BlastpReport::Xml2(_) => xml2 = true,
            _ => others = true,
        }
    }
    (xml2, others)
}

/// The searched queries that a call's walk of NCBI's scope (`query_bioseq::SeenRun`) reads, by
/// their number in the run (`query_scopes`, whose first is the call's `first`): `record(query)`
/// of each, and the queries that the call has (`SeenRun::known`, ending `usize::MAX` where they
/// reach the run's last). The call's `query_records` from `first`; the run's every searched query
/// in psiblast's rounds (`all_searched_queries`) and, EXPERIMENT (LOSAT_X_BPQBLOCK), in a block
/// of the block search (`XRunQueries`), whose walks then read the queries of the blocks before
/// as the search of all queries does. `held_end`: the end of the queries that NCBI's scope holds
/// at a round's report, past which a round's call reads no record (`usize::MAX`: no such end); a
/// block's calls read the later queries' records too, as the search of all queries reads its
/// call's. `source`: the PSSM query's Bioseq, whose descriptors the reports read (`-in_pssm`,
/// `PsiSearch::query_source`).
fn seen_queries<'a: 'r, 'r>(
    reports: &BlastpReports<'a>,
    query_records: &'r [FastaRecord],
    (first, held_end): (usize, usize),
    source: Option<&'r crate::report::query_bioseq::QuerySource>,
) -> (
    impl Fn(usize) -> Option<crate::report::query_bioseq::QueryRecordRef<'r>> + 'r,
    std::ops::Range<usize>,
) {
    let rounds = reports.all_searched_queries;
    let run = rounds.or(reports.x_run_queries.map(|run| run.searched));
    let read_end = rounds.map_or(usize::MAX, |_| held_end);
    // In a block call `known` stays the run's 0..MAX rather than ending at the block's last
    // query: outfmt 5's span is 0..MAX (`QueryScopesFrom::span_of`), so a `known` that ended
    // earlier would refuse finds that the search of all queries (`=0`) writes (P2). A later
    // block's query is kept out of a batch's scope by each batch's `held` filter (`query < end`),
    // as in `=0`, and its find keeps LOSAT's refusal but where it is the sequence's own record
    // (decision XT-X7-2c-6).
    let known = match run {
        Some(_) => 0..usize::MAX,
        None if reports.last_call => first..usize::MAX,
        None => first..first + query_records.len(),
    };
    let record = move |query: usize| {
        let found = match run {
            Some(run) => run.get(query).filter(|_| query < read_end)?,
            None => query_records.get(query.checked_sub(first)?)?,
        };
        Some(crate::report::query_bioseq::QueryRecordRef::of(found).with_source(source))
    };
    (record, known)
}

// NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:509-532
/// The found queries' finds that the reports of a call read (`finding`, `prefetch_call`), where
/// the call's queries are dropped from NCBI's scope before its XML2 and JSON reports (`dropped`,
/// `report_write::xml2_query_dropped`) and which of its formats are live (`live_reports`: a live
/// XML2 or JSON report, and a live report of another format). An XML2 or JSON report made after
/// NCBI dropped the call's query from its scope finds no query for a subject: its `Hit` and rows
/// show the database's sequence (`blast_xml::SubjectNameCache::hit` of no query; probes
/// `m.*.p2*.f13`-`f16` of line RG item X7-2c, NCBI BLAST+ 2.17.0), so the call reads no find.
/// The rows are the call's record sets', which the formats of one scope's notes share (outfmt 5
/// of a call that keeps the run's scope apart reads a set of its own,
/// `report_prep::format_record_sets`), and BLAST XML (outfmt 5) writes the found query's: LOSAT
/// makes no set of the database's letters for XML2 and JSON beside them, and refuses such a call
/// with another live format. BLAST XML is the one other format that shares such a call, a
/// psiblast library call's (`api::run::search_groups` gives psiblast's outfmt 5 and 13 to 16 one
/// search apart from the others, `BlastpApp::list_cut`); the command line writes one format per
/// call, and deltablast has no library call (review 30 of line RG item X7-2c, E3). A format that
/// failed alone before reads no rows, so both must still be live (line RG item X7-2h, review
/// RV2H-1 A3). The finds of a `-subject` search (`CallFinds::listed` is `None`) stay as they are.
/// `app`: the program's name in the refusal.
fn finding_after_drop<'f, 't>(
    finds: Option<report_prep::CallFinds<'f, 't>>,
    dropped: bool,
    (xml2_live, others_live): (bool, bool),
    app: &str,
) -> Result<Option<report_prep::CallFinds<'f, 't>>> {
    let of_database = finds.is_some_and(|finds| finds.listed().is_some());
    if !of_database || !dropped || !xml2_live {
        return Ok(finds);
    }
    if others_live {
        anyhow::bail!(
            "-outfmt 13 to 16 with another format, where NCBI BLAST+'s scope finds a query for a \
             reported database sequence: the XML2 and JSON reports of {app}'s FASTA queries \
             against a database show that sequence's letters, which NCBI BLAST+ makes after it \
             drops the query from its scope, where the other reports show the query's; this is \
             not supported by LOSAT's {app}"
        );
    }
    Ok(None)
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:836-866
// NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:296-310
// NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:293-381
/// Resolves database subjects whose Seq-align id matches a `-parse_deflines` query Bioseq in the
/// same scope, refusing formats where NCBI's scope reads letters of the query Bioseq as a subject.
/// `can_show`: the call's own-id finds can be written (no `-query_loc` range); `load_texts`: a
/// load of a sequence with a taxid writes the taxonomy database's texts
/// (`BlastpDatabase::loads_write_texts`; `SeenRun::load_texts`).
/// Each format of the call is judged as its command line alone (`query_bioseq::per_format`, line
/// RG item X7-2h): `refusals`, 1:1 with `requested_formats`, fail the call or the format alone;
/// where every format has then failed alone, the call ends (`FormatsAllFailed`). `prefetch_limit`
/// is the call's limit, as its prefetch reads it (`prefetch_call`'s, read once for the call): the
/// run's, or 0 for a domain section with rounds (`BlastpReports::prefetch_limit`).
fn resolve_seen_queries<R: crate::report::query_bioseq::FormatRefusals + ?Sized>(
    (listed_titles, database): (
        Option<&mut database::ListedTitles<'_>>,
        Option<&database::BlastpDatabase>,
    ),
    hit_lists: &[Option<BlastpHitList>],
    query_records: &[FastaRecord],
    args: &ResolvedBlastpArgs,
    (requested_formats, refusals): (&[BlastpReport], &mut R),
    (batch_scopes, prefetch_limit): (report_prep::BatchScopes<'_>, Option<i32>),
    (can_show, load_texts): (bool, bool),
) -> Result<()> {
    let reports = batch_scopes.reports;
    let query_batches = batch_scopes.query_batches;
    let psi_reads = BlastpReport::psi_reads(args, reports.psi_round);
    // The formats as their writers read the subjects' Bioseqs (`BlastpReport::read_plans`:
    // PHI-BLAST's archive is its round's outfmt 0 report).
    let (Some(titles), Some(scopes), true) = (
        listed_titles,
        reports.query_scopes,
        BlastpReport::resolve_subjects(
            &BlastpReport::read_plans(requested_formats, args),
            args.app,
            args.archive_after_prefetch(),
            (psi_reads, prefetch_limit),
        ),
    ) else {
        return Ok(());
    };
    let all_queries = reports.all_searched_queries;
    // The run's first reports of the sequences that the scope finds as queries
    // (`query_bioseq::FirstReports`): each call's titles start from the calls' before and give
    // theirs back after the walks (psiblast's and deltablast's rounds search one query a call).
    if let Some(run) = reports.record_hits {
        titles.with_first_reports(
            run.first_reports
                .lock()
                .unwrap_or_else(std::sync::PoisonError::into_inner)
                .clone(),
        );
    }
    // `-in_pssm`: the scope's one query is the PSSM's, whose Bioseq's descriptors the
    // reports read (`PsiSearch::query_source`).
    let source = batch_scopes
        .in_pssm()
        .and_then(|psi| psi.query_source.as_deref());
    // The holders of a call of psiblast's or deltablast's rounds (`all_queries`, one query a call):
    // the run's queries up to the end of the call's batch, which NCBI's scope holds at its report,
    // as `held` gives a batch's below. psiblast's batches hold one query, and so do deltablast's
    // with `-num_iterations` above 1 (`deltablast_app.cpp:236-240`); deltablast's other runs
    // (`-num_iterations` 1, and 0 until convergence) read batches of `BATCH_SIZE` queries
    // (`ResolvedBlastpArgs::query_batch_size`), all of which its scope holds at each query's report
    // (row `db.dl.pd.clash.before.6i`, probe d3 of decision KB-84-2011-B1). Not a later batch's
    // record, which NCBI reads after (probes p1 and d1: at the first query NCBI writes
    // `gb|KCW91004.1|` where a walk of every query takes the second's `.2`).
    let held_end = scopes.run().batch_span_of(scopes.first()).end;
    let (record, known) = seen_queries(reports, query_records, (scopes.first(), held_end), source);
    // The call's writers (of the psiblast or deltablast round `reports.psi_round`): whether they
    // show NCBI's bytes for a subject that the scope finds as a query of its batch by its
    // `-parse_deflines` id (`FoundWriters::shows_shown`, which holds the programs' rules,
    // `WrittenFinds`), and, for a subject found by its display id
    // alone, whether the pairwise report's description line writes that query's title (line RG
    // item X7-3, `FoundWriters::describes_found`, which the check reads). That title is the
    // record's under `-query_loc` too (`FastaRecord::cut` keeps it), as NCBI's scope holds the
    // whole record: `can_show` refuses only the own-id finds, as BLASTN's `ranged`
    // (review B1 of X7-3 PR-B, F1).
    let writers = BlastpReport::found_writers(args, requested_formats, reports.psi_round);
    // The records that the `-query_loc` range skips in the scope of a span, whose titles the
    // description lines write for a display id that finds them (line RG item X7-3 b-6b).
    let skipped = |first: usize| batch_scopes.skipped_records(first.checked_sub(scopes.first()));
    // A query of another batch that outfmt 5's scope finds, with the reported sequence's letters
    // (`SeenRun::other_batches`).
    let other_record = |item: usize| batch_scopes.run_record(item);
    let other_letters = |ordinal: u32| {
        database.and_then(|database| {
            crate::report::query_bioseq::found_letters(database.seqdb(), ordinal)
        })
    };
    // A domain section's `Hit`, whose scope asks `-db`'s loader after the domain database's.
    let scope_next = (reports.domain_results).and_then(|results| results.scope_next);
    let section_throws = |subject: &crate::report::db_subject::ParsedSubject, ordinal: u32| {
        database.zip(scope_next).is_some_and(|(domain, (main, _))| {
            database::ListedTitles::section_load_throws(
                (domain, main),
                (subject, ordinal),
                "DELTABLAST",
            )
        })
    };
    // NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:252-256
    // deltablast's domain database of `-show_domain_hits`, whose loader the scope asks before
    // `-db`'s, asked as `refuse_dropped_hits` asks it; its lookups are opened at the first ask.
    let side = args.delta.as_deref().and_then(DeltaRun::scope_domain);
    let side_lookups = std::cell::OnceCell::new();
    let domain_answers = |subject: &crate::report::db_subject::ParsedSubject| {
        side.as_deref().is_some_and(|side| {
            side_lookups
                .get_or_init(|| {
                    crate::report::query_bioseq::ScopeLookups::of(side.database().seqdb())
                })
                .database(crate::report::query_bioseq::DOMAIN_DATABASE_SEQUENCE)
                .answers(subject)
        })
    };
    let other_batches = crate::report::query_bioseq::OtherBatches {
        record: &other_record,
        letters: &other_letters,
        load_throws: &section_throws,
        domain: &domain_answers,
    };
    // The walk of the formats `writers` (all of the call's, or one alone, `per_format`). A walk
    // after the first reads the batches again from the call's first: the scopes' queries too
    // (`FoundShown::walk_again`), not as far as an earlier walk read them.
    let mut walked = false;
    let walk = |writers: &crate::report::query_bioseq::FoundWriters<'_>,
                _: crate::report::query_bioseq::FormatWalk|
     -> Result<()> {
        if std::mem::replace(&mut walked, true) {
            titles.walk_again();
        }
        let run = crate::report::query_bioseq::SeenRun {
            // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2039-2057
            can_show,
            known: known.clone(),
            record: &record,
            skipped: &skipped,
            protein: true,
            writers: Some(writers),
            shown: Default::default(),
            taxdb: false,
            // Nothing loads a found sequence: neither the reports nor a next or saved PSSM, which
            // reads the found query's letters (line RG-XT item X7-2d, `PssmReads::after_reads`).
            loads_found: false,
            load_texts,
            // `-parse_deflines` ids only: the generated ids are `report_prep`'s.
            found: crate::report::query_bioseq::NOT_COMPARED,
            other_batches: Some(other_batches),
        };
        // A call of the run's queries (not psiblast's rounds) reports its batches one by one: the
        // holders of a batch's reported sequence are the queries up to the batch's last, which
        // NCBI's scope holds at its prefetch (in outfmt 5, whose scope the formatter keeps, the
        // batches' before too), as tblastn's, tblastx's and blastn's batches give them. A later
        // batch's query is not one: NCBI's prefetch loads the sequence, its kept scope then also
        // takes it for that query, and NCBI searches the later query as the sequence (its title and
        // letters), which stops with an exception from `CSeqVector_CI` (exit 3) where the query is
        // longer than the sequence, in BLASTP, BLASTN and TBLASTX alike (rows
        // `db.pd.q1c.bp/bn/tx.clash.before.b1.5`, where only BLASTP's query is the longer; review 30
        // of line RG item X7-2c, E1); LOSAT keeps its refusal (decision XT-X7-2c-6), but where that
        // load throws, which puts nothing into the scope (`query_bioseq::check`).
        let mut checked = 0;
        if all_queries.is_none() {
            for batch in query_batches {
                let end = scopes.first() + batch.searched.end;
                let held = |query: usize| record(query).filter(|_| query < end);
                let batch_run = crate::report::query_bioseq::SeenRun {
                    known: run.known.clone(),
                    record: &held,
                    shown: run.shown.clone(),
                    ..run
                };
                titles.refuse_ids_of_queries(
                    hit_lists,
                    batch.searched.clone(),
                    scopes,
                    &batch_run,
                )?;
                checked = checked.max(batch.searched.end);
            }
        }
        titles.refuse_ids_of_queries(hit_lists, checked..hit_lists.len(), scopes, &run)
    };
    // Where every format has now failed alone, the call ends here
    // (`query_bioseq::ended_if_all_failed`), by the refusal's exit, as each format's run alone
    // did: before the call's prefetch and reports, and without the search strategy requests that
    // a call that ends well releases (`CallRequests::release`; line RG item X7-2h PR 1, K2 of the
    // audit of the `-subject` finds checks).
    let judged = crate::report::query_bioseq::per_format(&writers, &mut *refusals, walk);
    if let Some(run) = reports.record_hits {
        *run.first_reports
            .lock()
            .unwrap_or_else(std::sync::PoisonError::into_inner) = titles.first_reports().clone();
    }
    crate::report::query_bioseq::ended_if_all_failed(judged, &*refusals)
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:836-866
/// The check of line RG item X7 (`report::query_bioseq::check` with `Named::Record`) of the
/// `-subject` records that NCBI's scope finds as a query with other contents (`finds`,
/// `ResolvedBlastpArgs::subject_finds`, line RG-XT item X7-6), at each pair of the final hit
/// lists `hit_lists` of the call's queries `query_records` whose subject (by subject index, its
/// ordinal) is one of them, with its record `records_parsed`: as `resolve_seen_queries` checks a
/// database's subjects (the scope of the run, `QueryScopeSpan::Run`; the holders of a batch's
/// pairs are the records read up to the batch's last, those that `-query_loc` skips too,
/// `batch_scopes`), with nothing loaded
/// (`SeenRun::loads_found`, `load_texts`) and the found letters read by the rows
/// (`NOT_COMPARED`). The finds, numbered by the run's searched queries, with the run's searched
/// query of the call's first (`FoundShown::numbered_from`); `None` without the run's scopes. Each
/// format of the call is judged as its command line alone (`query_bioseq::per_format`, line RG
/// item X7-2h): `refusals`, 1:1 with `requested_formats`, fail the call or the format alone.
/// `described` gives the subjects whose description lines each pairwise format of the call writes
/// for a query (`report_prep::described_subjects`), asked only for a query that reports one of the
/// finds: `None` where that is not known before the reports.
#[cold]
#[inline(never)]
#[allow(clippy::too_many_arguments)]
fn check_subject_finds(
    finds: &crate::blastinput::query_batch::SubjectFinds,
    records_parsed: &[Option<Arc<crate::report::db_subject::ParsedSubject>>],
    (hit_lists, batch_scopes): (&[Option<BlastpHitList>], report_prep::BatchScopes<'_>),
    query_records: &[FastaRecord],
    args: &ResolvedBlastpArgs,
    requested_formats: &[BlastpReport],
    refusals: &mut [crate::api::local_blast::FormatOutput<'_>],
    can_show: bool,
    described: &dyn Fn(usize) -> Result<Option<Vec<Vec<u32>>>>,
) -> Result<Option<(crate::report::query_bioseq::FoundShown, usize)>> {
    let reports = batch_scopes.reports;
    let Some(scopes) = reports.query_scopes else {
        return Ok(None);
    };
    let all_queries = reports.all_searched_queries;
    let source = args
        .psi_search
        .as_deref()
        .and_then(|psi| psi.query_source.as_deref());
    let (record, known) =
        seen_queries(reports, query_records, (scopes.first(), usize::MAX), source);
    // As `resolve_seen_queries`'s: the call's writers, which `found_writers` gives the `-subject`
    // archive (`FoundWriter::SubjectArchive`).
    let writers = BlastpReport::found_writers(args, requested_formats, reports.psi_round);
    let mut seen = crate::report::query_bioseq::FoundShown::default();
    // What the run's scope found for a record's display id in the calls before
    // (`FirstReports`), as `resolve_seen_queries` carries it (psiblast's and deltablast's rounds
    // search one query a call).
    if let Some(run) = reports.record_hits {
        seen.with_first_reports(
            run.first_reports
                .lock()
                .unwrap_or_else(std::sync::PoisonError::into_inner)
                .clone(),
        );
    }
    // The walk of the formats `writers` (all of the call's, or one alone, `per_format`), which
    // share the notes `seen`.
    let walk = |writers: &crate::report::query_bioseq::FoundWriters<'_>,
                _: crate::report::query_bioseq::FormatWalk|
     -> Result<()> {
        let run = crate::report::query_bioseq::SeenRun {
            // psiblast's and deltablast's next or saved PSSM reads the letters of the query that
            // the scope finds for a `-subject` record, as NCBI's (line RG-XT item X7-2d, probe
            // msb3_6; `psi_round::SubjectKeys::letters` through `ReportPrep::found_queries`).
            can_show,
            known: known.clone(),
            record: &record,
            skipped: &crate::report::query_bioseq::no_skipped,
            protein: true,
            writers: Some(writers),
            shown: Default::default(),
            taxdb: false,
            loads_found: false,
            load_texts: false,
            found: crate::report::query_bioseq::NOT_COMPARED,
            other_batches: None,
        };
        let mut check = |queries: std::ops::Range<usize>,
                         run: &crate::report::query_bioseq::SeenRun<'_, '_>|
         -> Result<()> {
            for query in queries {
                let Some(Some(hit_list)) = hit_lists.get(query) else {
                    continue;
                };
                let count = hit_list.hsplist_count.min(hit_list.hsplist_array.len());
                let mut lines = None;
                for hsp_list in &hit_list.hsplist_array[..count] {
                    let index = hsp_list.oid;
                    let (Some(named), Some(Some(subject))) =
                        (finds.named(index), records_parsed.get(index as usize))
                    else {
                        continue;
                    };
                    let lines = match &lines {
                        Some(lines) => lines,
                        None => lines.insert(described(query)?),
                    };
                    seen.line_written(lines.as_deref().and_then(|formats| {
                        let written = |lines: &Vec<u32>| lines.contains(&index);
                        let all = formats.iter().all(written);
                        (all || !formats.iter().any(written)).then_some(all)
                    }));
                    crate::report::query_bioseq::check(
                        &mut seen,
                        subject,
                        crate::report::query_bioseq::Named::Record(named),
                        (scopes.first() + query, index),
                        &crate::report::query_bioseq::ReportedHsps {
                            num_ident: 1,
                            ranges: &Vec::<std::ops::Range<usize>>::new,
                            minus: false,
                        },
                        &crate::blastinput::query_batch::BatchQueries::Shown(scopes.run()),
                        run,
                        args.program_name(),
                    )?;
                }
            }
            Ok(())
        };
        // The holders of a batch's pairs are the records that NCBI's reader has added to the run's
        // scope by the batch's end: the queries up to the batch's last, as `resolve_seen_queries`
        // gives them, and the records that the `-query_loc` range skips among them.
        let mut check_batch = |queries: std::ops::Range<usize>, end: usize, batch| -> Result<()> {
            let skipped = |_: usize| batch_scopes.run_skipped_records(batch);
            let end = end.min(skipped(0).covers);
            let held = |query: usize| record(query).filter(|_| query < end);
            let batch_run = crate::report::query_bioseq::SeenRun {
                known: run.known.clone(),
                record: &held,
                skipped: &skipped,
                shown: run.shown.clone(),
                ..run
            };
            check(queries, &batch_run)
        };
        let mut checked = 0;
        if all_queries.is_none() {
            for batch in batch_scopes.query_batches {
                let end = scopes.first() + batch.searched.end;
                check_batch(batch.searched.clone(), end, Some(batch))?;
                checked = checked.max(batch.searched.end);
            }
        }
        check_batch(checked..hit_lists.len(), usize::MAX, None)
    };
    // Where every format has now failed alone, the call ends here
    // (`query_bioseq::ended_if_all_failed`), by the refusal's exit, as each format's run alone
    // did: before the call's prefetch and reports, and without the search strategy requests that
    // a call that ends well releases (`CallRequests::release`; line RG item X7-2h PR 1, audit of
    // the `-subject` finds checks).
    let judged = crate::report::query_bioseq::per_format(&writers, &mut *refusals, walk);
    if let Some(run) = reports.record_hits {
        *run.first_reports
            .lock()
            .unwrap_or_else(std::sync::PoisonError::into_inner) = seen.first_reports().clone();
    }
    crate::report::query_bioseq::ended_if_all_failed(judged, &*refusals)?;
    Ok(Some((seen, scopes.first())))
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:433, 497-498
/// The records that the pairwise reports write for the `-subject` records (`records_parsed`, by
/// subject index) of the final hit lists `hit_lists` whose description line writes the title of
/// the query that the scope finds by the record's display id alone (`seen`,
/// `FoundFrom::described_query`; `pairwise::described_record`), by (the call's query, subject
/// index), ascending, as `database::ListedTitles::described_records` gives a database's (line
/// RG-XT item X7-6). Empty where no description line writes one.
#[cold]
#[inline(never)]
fn subject_described(
    seen: crate::report::query_bioseq::FoundFrom<'_>,
    records_parsed: &[Option<Arc<crate::report::db_subject::ParsedSubject>>],
    hit_lists: &[Option<BlastpHitList>],
) -> Vec<crate::report::pairwise::FoundRecord> {
    let mut records = Vec::new();
    for (query, hit_list) in hit_lists.iter().enumerate() {
        let Some(hit_list) = hit_list else {
            continue;
        };
        let count = hit_list.hsplist_count.min(hit_list.hsplist_array.len());
        for hsp_list in &hit_list.hsplist_array[..count] {
            let Some(index) = hsp_list.hsps.first().map(|hsp| hsp.s_idx) else {
                continue;
            };
            if seen.of(query, index).is_some() {
                continue;
            }
            let (Some(bioseq), Some(Some(subject))) = (
                seen.described_query(query, index),
                records_parsed.get(index as usize),
            ) else {
                continue;
            };
            records.push((
                (query as u32, index),
                Arc::new(crate::report::pairwise::described_record(subject, bioseq)),
            ));
        }
    }
    records.sort_unstable_by_key(|&(pair, _)| pair);
    records.dedup_by_key(|&mut (pair, _)| pair);
    records
}

/// A call of `query_records` against `subject_source`: its search and NCBI's reads of its
/// results' Seq-align ids (`search_call`), its prefetch and its checks before any report
/// (`prefetch_call`), then its reports (`report_call`), one after the other. deltablast's round 1
/// runs each phase for every query of its batch before the next phase (`psi_round`'s
/// `search_delta_batch`), as NCBI's `CDeltaBlast::Run` searches the whole batch before its
/// reports.
#[allow(clippy::too_many_arguments)]
fn run_call(
    args: ResolvedBlastpArgs,
    query_records: &[FastaRecord],
    subject_source: BlastpSubjectSource<'_>,
    _query_label: &str,
    subject_label: &str,
    outputs: &mut ReportOutputs<'_>,
    blastp_parallel_pool: &crate::utils::threading::SearchPool<'_>,
    prelim: Option<PrelimOnly<'_>>,
    ranges: &BlastpRanges<'_>,
    reports: &BlastpReports<'_>,
    x_ahead: x_lookup_ahead::XAheadBlock<'_>,
) -> Result<()> {
    let Some(redone) = search_head(
        args,
        query_records,
        subject_source,
        subject_label,
        outputs,
        blastp_parallel_pool,
        prelim,
        ranges,
        reports,
        x_ahead,
    )?
    else {
        return Ok(());
    };
    call_tail(
        redone,
        query_records,
        subject_source,
        subject_label,
        outputs,
        blastp_parallel_pool,
        ranges,
        reports,
    )
}

/// A call's steps after its search through the redo (`search_head`'s `redone`): its final stage
/// (`search_final`), its prefetch (`prefetch_call`) and its reports (`report_call`).
#[allow(clippy::too_many_arguments)]
fn call_tail<'a>(
    redone: RedoneCall<'a>,
    query_records: &'a [FastaRecord],
    subject_source: BlastpSubjectSource<'a>,
    subject_label: &str,
    outputs: &mut ReportOutputs<'_>,
    blastp_parallel_pool: &crate::utils::threading::SearchPool<'a>,
    ranges: &BlastpRanges<'_>,
    reports: &BlastpReports<'_>,
) -> Result<()> {
    // A block's tail starts after the block loop's other steps (`x_block_overlap`).
    blastp_parallel_pool.stop().check()?;
    let searched = search_final(
        redone,
        query_records,
        subject_source.database(),
        outputs,
        reports,
    )?;
    let Some((searched, prefetched)) = prefetch_call(
        searched,
        query_records,
        subject_source,
        subject_label,
        outputs,
        blastp_parallel_pool,
        ranges,
        reports,
    )?
    else {
        return Ok(());
    };
    report_call(
        searched,
        prefetched,
        query_records,
        subject_source,
        outputs,
        blastp_parallel_pool,
        ranges,
        reports,
    )
}

/// What a call's prefetch and reports read of its search (`search_call`): each field is
/// `search_call`'s value of the same name, owned, so that the round driver can hold the calls of
/// a deltablast batch between their phases (`psi_round`'s `search_delta_batch`). The titles of
/// a database's reported subjects and their reads' record are held without their borrows
/// (`database::HeldTitles`, `database::CallTitles::into_held`). What is the search's, equal for
/// every result of it, is held once (`CallShared`); the result's own is its hit lists and the
/// state of its subjects' titles and reads.
struct SearchedCall<'a> {
    shared: Arc<CallShared<'a>>,
    /// The result's subject in the shared subject set and titles (deltablast's round 1 of a
    /// `-subject` set, `psi_round::subject_results`: the subject's index there, and 0 in the hit
    /// lists); `None` for a call of the whole set.
    subject: Option<usize>,
    x_meta: Option<&'a x_subject_meta::XSubjectMeta>,
    // Boxed: only a call of a database or PHI-BLAST holds them, and a result of a split `-subject`
    // set (`psi_round::subject_results`) holds none.
    phi_call: Option<Box<phi_hooks::PhiCall>>,
    hit_lists: HitLists,
    listed_subjects: Option<Box<database::ListedSubjects>>,
    titles: Option<Box<database::HeldTitles>>,
    utf8: crate::algorithm::common::database::CallUtf8,
    /// The `-subject` finds of a result of a set that has some (`psi_round::subject_results`),
    /// which are its record's alone; `None`: those of `shared.args`.
    own_finds: Option<Arc<crate::blastinput::query_batch::SubjectFinds>>,
}

/// A result's hit lists, by query. A result of a split `-subject` set whose lists are empty
/// (`psi_round::subject_results`) holds the search's one empty set (`CallShared::empty_hits`), not
/// a copy of its own: such a result is held for each query and record of a set, hits or not.
enum HitLists {
    Empty(Arc<[Option<BlastpHitList>]>),
    Own(Vec<Option<BlastpHitList>>),
}

impl std::ops::Deref for HitLists {
    type Target = [Option<BlastpHitList>];

    fn deref(&self) -> &Self::Target {
        match self {
            Self::Empty(lists) => lists,
            Self::Own(lists) => lists,
        }
    }
}

impl HitLists {
    /// The lists as the search's empty set where they are `empty`'s (by their sizes, with no
    /// HSP list and `BlastpHitList::new`'s other values), else as they are.
    fn of(lists: Vec<Option<BlastpHitList>>, empty: Option<&Arc<[Option<BlastpHitList>]>>) -> Self {
        match empty {
            Some(empty)
                if lists.len() == empty.len()
                    && lists.iter().zip(empty.iter()).all(|(list, empty)| {
                        match (list, empty) {
                            (None, None) => true,
                            (Some(list), Some(empty)) => list.is_new_of(empty.hsplist_max),
                            _ => false,
                        }
                    }) =>
            {
                Self::Empty(empty.clone())
            }
            _ => Self::Own(lists),
        }
    }

    fn into_vec(self) -> Vec<Option<BlastpHitList>> {
        match self {
            Self::Empty(lists) => lists.to_vec(),
            Self::Own(lists) => lists,
        }
    }

    fn make_mut(&mut self) -> &mut Vec<Option<BlastpHitList>> {
        if let Self::Empty(lists) = self {
            *self = Self::Own(lists.to_vec());
        }
        match self {
            Self::Own(lists) => lists,
            Self::Empty(_) => unreachable!("made its own above"),
        }
    }
}

/// What every result of one search (`search_call`) has the same: `SearchedCall`'s fields of the
/// same name. Shared, not copied, by the results that deltablast's round 1 splits a `-subject`
/// set's search into (`psi_round::subject_results`), one for each query and subject.
struct CallShared<'a> {
    args: ResolvedBlastpArgs,
    requested_formats: Vec<BlastpReport>,
    query_ids: Vec<Arc<[u8]>>,
    query_titles: Vec<Arc<[u8]>>,
    query_lengths: Vec<usize>,
    query_frames: std::borrow::Cow<'a, [Vec<QueryFrame>]>,
    subject_set: &'a [EncodedProtein],
    gapped_params: KarlinParams,
    gapped_gumbel: Option<BlastGumbelBlk>,
    contexts: Vec<QueryContext>,
    query_batches: Vec<seq_range::RangedBatch>,
    query_valid: Vec<bool>,
    query_batch_skipped: Vec<bool>,
    total_db_len: i64,
    rps_units: Option<&'a crate::algorithm::rps_search::volumes::RpsUnits>,
    search_spaces: Vec<SearchSpace>,
    exact_search_spaces: Vec<Option<i64>>,
    rps_gapped_k: Option<Vec<f64>>,
    rps_multi_volume: bool,
    rps_unlisted: Vec<usize>,
    timing: Option<Arc<BlastpTiming>>,
    timing_enabled: bool,
    kappa_range_counters_enabled: bool,
    t_total: Option<Instant>,
    t_search: Option<Instant>,
    final_traceback_start: Option<Instant>,
    /// The contexts that the reports read (`psi_round::report_contexts`): made by the first of
    /// the search's results that asks, owned only where they differ from `contexts`.
    report_contexts: std::sync::OnceLock<Option<Vec<QueryContext>>>,
    /// The labels of the reports (`report_prep::report_labels`) of the search's results, each made
    /// once for each number of the records that the reports show (the only thing of the set that
    /// they read): the first result of a split `-subject` set shows the whole set, every other
    /// one record (`CallShared::labels_of`).
    report_labels: std::sync::Mutex<Vec<(usize, Arc<report_prep::ReportLabels>)>>,
    /// The empty hit lists of a split `-subject` set's results (`HitLists`); `None` for a call
    /// that is not one.
    empty_hits: Option<Arc<[Option<BlastpHitList>]>>,
}

impl<'a> std::ops::Deref for SearchedCall<'a> {
    type Target = CallShared<'a>;

    fn deref(&self) -> &CallShared<'a> {
        &self.shared
    }
}

impl CallShared<'_> {
    /// The contexts that the reports of the search's results read (`psi_round::report_contexts`),
    /// of the search's query records: one copy for all its results.
    fn report_contexts(&self, query_records: &[FastaRecord]) -> &[QueryContext] {
        self.report_contexts
            .get_or_init(|| {
                match psi_round::report_contexts(&self.args, &self.contexts, query_records) {
                    std::borrow::Cow::Owned(contexts) => Some(contexts),
                    std::borrow::Cow::Borrowed(_) => None,
                }
            })
            .as_deref()
            .unwrap_or(&self.contexts)
    }

    /// The labels of the reports of a result that shows `records` records, made by `make` for the
    /// first result that shows that many.
    fn labels_of(
        &self,
        records: usize,
        make: impl FnOnce() -> report_prep::ReportLabels,
    ) -> Arc<report_prep::ReportLabels> {
        let mut made =
            (self.report_labels.lock()).unwrap_or_else(std::sync::PoisonError::into_inner);
        if let Some((_, labels)) = made.iter().find(|(count, _)| *count == records) {
            return labels.clone();
        }
        let labels = Arc::new(make());
        made.push((records, labels.clone()));
        labels
    }

    /// The subjects of a call of this search: the set, or the result's one (`subject`).
    fn subjects_of(&self, subject: Option<usize>) -> &[EncodedProtein] {
        match subject {
            Some(at) => &self.subject_set[at..at + 1],
            None => self.subject_set,
        }
    }
}

/// What the formats of one record set of a call after its first read where the first set's
/// formats read the call's own (line RG item X7-2h, lead answer L14, design 2.4;
/// `report_prep::ReportedPrefetch::record_sets`): the subjects' places with the set's holders'
/// records (`ListedTitles::show_holders`), the final lists, engine counts and PHI-BLAST's
/// occurrence lists recounted on the set's holders' letters (`report_prep::HeldLetters`), the
/// rows made before the reports, and the tabular subject ids. Made only for a call whose throw
/// answers give two record sets or more, from the call's state before the first set's holders go
/// in (`SetWrites::before`); the formats keep their order (`report_call`).
struct SetWrites {
    /// The subjects' places (`ListedTitles::parsed`), then with the set's holders' records.
    parsed: Vec<Option<Arc<crate::report::db_subject::ParsedSubject>>>,
    /// The records whose description lines write a found query's title, with the places
    /// before any set's holders go in (`ListedTitles::described_records`, which reads no holder's
    /// place of the set), for the recount.
    described: Vec<crate::report::pairwise::FoundRecord>,
    hit_lists: Vec<Option<BlastpHitList>>,
    engine_counts: super::seqalign::EngineCounts,
    /// PHI-BLAST's occurrence lists, which `phi_hooks::PhiCall::push_set` keeps after the recount.
    occurrences: Option<Vec<Vec<Option<BlastpHitList>>>>,
    held: report_prep::HeldLetters,
    pairwise_hits: Option<Arc<Vec<PairwiseHit>>>,
    subject_ids: Vec<crate::algorithm::common::tabular::SubjectId>,
    subject_accessions: Vec<Option<[Arc<[u8]>; 2]>>,
}

impl SetWrites {
    /// A later set's start: the call's places `titles`, lists `hit_lists`, engine counts and
    /// PHI-BLAST's occurrence lists before the first set's holders' records and recount, and the
    /// records whose description lines write a found query's title in the set's scope `scope`
    /// (`report_prep::format_record_sets`), but those of the set's holders `shown`.
    fn before(
        titles: Option<&database::ListedTitles<'_>>,
        (hit_lists, engine_counts): (&[Option<BlastpHitList>], &super::seqalign::EngineCounts),
        phi: Option<&phi_hooks::PhiCall>,
        (shown, scope): (
            &[(usize, crate::report::shown_bioseq::ShownBioseq)],
            QueryScopeSpan,
        ),
    ) -> Self {
        Self {
            parsed: titles.map_or_else(Vec::new, |titles| titles.parsed.clone()),
            described: titles.map_or_else(Vec::new, |titles| {
                titles.described_records(scope, hit_lists, shown)
            }),
            hit_lists: hit_lists.to_vec(),
            engine_counts: engine_counts.clone(),
            occurrences: phi.map(phi_hooks::PhiCall::occurrences_before),
            held: report_prep::HeldLetters::default(),
            pairwise_hits: None,
            subject_ids: Vec::new(),
            subject_accessions: Vec::new(),
        }
    }

    /// The tabular subject ids of the later sets `sets` (`ListedTitles::tabular_subject_ids`, read
    /// in each set's places, with the holders' records that the set's reports of some query
    /// batches only write, of the answers `readers` by set: line DBID hlb 2c), where a format of
    /// the set (`in_set(set, format)`, the first later set being set 1) of the call's
    /// `format_plans` is tabular, as the first set's.
    fn tabular_ids(
        sets: &mut [Self],
        (prefetched, readers): (&report_prep::ReportedPrefetch, &[usize]),
        titles: &mut database::ListedTitles<'_>,
        format_plans: &[BlastpReport],
        in_set: impl Fn(usize, usize) -> bool,
    ) -> Result<()> {
        for ((later, set), &reader) in sets.iter_mut().enumerate().zip(readers) {
            let mut formats = format_plans
                .iter()
                .enumerate()
                .filter(|&(format, _)| in_set(later + 1, format))
                .map(|(_, outfmt)| outfmt);
            if !formats.clone().any(|outfmt| outfmt.is_tabular()) {
                continue;
            }
            let reads = formats.any(|outfmt| outfmt.is_tabular() && outfmt.reads_subjects());
            std::mem::swap(&mut titles.parsed, &mut set.parsed);
            let (_, scoped) = prefetched.records_of(reader);
            let ids = titles.tabular_subject_ids(&set.hit_lists, reads, scoped);
            std::mem::swap(&mut titles.parsed, &mut set.parsed);
            (set.subject_ids, set.subject_accessions) = ids?;
        }
        Ok(())
    }
}

/// The fields of `report_write::ReportView` that differ by record set (`SetWrites`, line RG item
/// X7-2h, lead answer L14): each format's writers read its own record set there (its answer's,
/// or outfmt 5's of the run's scope, `report_prep::format_record_sets`).
#[derive(Clone, Copy)]
struct SetView<'a> {
    listed_titles: &'a Option<database::ListedTitles<'a>>,
    listed_parsed: &'a [Option<Arc<crate::report::db_subject::ParsedSubject>>],
    subject_ids: &'a [crate::algorithm::common::tabular::SubjectId],
    subject_accessions: &'a [Option<[Arc<[u8]>; 2]>],
    hit_lists: &'a [Option<BlastpHitList>],
    engine_counts: &'a super::seqalign::EngineCounts,
    held: &'a report_prep::HeldLetters,
    pairwise_hits: &'a Option<Arc<Vec<PairwiseHit>>>,
}

impl<'a> SetView<'a> {
    /// The set that `view` reads (the call's first).
    fn of(view: &report_write::ReportView<'a>) -> Self {
        Self {
            listed_titles: view.listed_titles,
            listed_parsed: view.listed_parsed,
            subject_ids: view.subject_ids,
            subject_accessions: view.subject_accessions,
            hit_lists: view.hit_lists,
            engine_counts: view.engine_counts,
            held: view.held,
            pairwise_hits: view.pairwise_hits,
        }
    }

    /// `view` reads this set from here on.
    fn enter(self, view: &mut report_write::ReportView<'a>) {
        view.listed_titles = self.listed_titles;
        view.listed_parsed = self.listed_parsed;
        view.subject_ids = self.subject_ids;
        view.subject_accessions = self.subject_accessions;
        view.hit_lists = self.hit_lists;
        view.engine_counts = self.engine_counts;
        view.held = self.held;
        view.pairwise_hits = self.pairwise_hits;
    }
}

/// What the reports of each format of a call read of it, by the format's throw answer and record
/// set (`report_call`).
struct FormatReads<'a> {
    answers: &'a crate::report::db_subject::FormatAnswers,
    walks: &'a report_prep::Walks,
    answer_records: &'a report_prep::AnswerRecords,
    call_records: report_prep::RecordsOf<'a>,
    /// The record sets, the call's own first, and each format's.
    sets: Vec<SetView<'a>>,
    set_of_format: &'a [usize],
    /// The set that the view reads.
    entered_set: usize,
    phi: Option<&'a phi_hooks::PhiCall>,
}

impl<'a> FormatReads<'a> {
    /// `view` reads what the format `format_index` does from here on: the walk of its own throw
    /// answer (`report_prep::ReportedPrefetch::walks`, line RG item X7-2h, lead answer L14), with
    /// the records of its reports of some query batches (its answer's, which those of its set
    /// equal: `ReportedPrefetch::record_sets`, whose reader a set of outfmt 5 apart keeps,
    /// `report_prep::format_record_sets`; line DBID hlb 2c), which the tables' taxonomy reads with
    /// that walk (`ListedTitles::tabular_taxonomy`), and its record set, given back (`SetWrites`,
    /// design 2.4; outfmt 5's own in a call that keeps the run's scope apart), in the order of the
    /// formats.
    fn enter(&mut self, view: &mut report_write::ReportView<'a>, format_index: usize) -> usize {
        let answer = self.answers.answer_of(format_index);
        view.hit_loads = self.walks.of_answer(answer);
        view.rank_reads = self.answer_records.reads_of(answer);
        view.scoped_records = report_prep::ReportedPrefetch::records_in(
            self.answer_records,
            self.call_records,
            answer,
        )
        .1;
        let set = self.set_of_format[format_index];
        if set != self.entered_set {
            self.sets[set].enter(view);
            if let Some(phi) = self.phi {
                phi.enter_set(set);
            }
            self.entered_set = set;
        }
        set
    }
}

/// The recount of each later record set (`SetWrites`, of the answers `readers` and the scopes
/// `scopes`, by set) as `prefetch_call` makes the first set's: the set's holders' records in its
/// places, its lists and engine counts (and PHI-BLAST's occurrence lists) recounted on their
/// letters (`report_prep::HeldLetters::recounted`, with the found queries of the set's scope,
/// `found_in`), and the rows made before the reports (`rows_before`) made again where the set's
/// holders or found queries show some.
#[allow(clippy::type_complexity)]
fn recount_later_sets<'f, F>(
    sets: &mut [SetWrites],
    (prefetched, readers, scopes): (&report_prep::ReportedPrefetch, &[usize], &[QueryScopeSpan]),
    found_in: impl Fn(QueryScopeSpan) -> Option<F>,
    (database, next, own_ordinals): (
        Option<&database::BlastpDatabase>,
        Option<&database::BlastpDatabase>,
        &[u32],
    ),
    phi_call: &mut Option<phi_hooks::PhiCall>,
    (query_records, args, shown_subjects): (&[FastaRecord], &ResolvedBlastpArgs, ShownSubjects<'_>),
    (rows_before, ranges, report_contexts, subjects, x_rows_pool): (
        &Option<Arc<Vec<PairwiseHit>>>,
        &BlastpRanges<'_>,
        &[QueryContext],
        &[EncodedProtein],
        Option<&crate::utils::threading::SearchPool<'_>>,
    ),
) -> Result<()>
where
    F: Fn(usize, usize) -> Option<report_prep::FoundAt<'f>>,
{
    for ((set, &reader), &scope) in sets.iter_mut().zip(readers).zip(scopes) {
        let (shown, scoped) = prefetched.records_of(reader);
        let found = found_in(scope);
        database::ListedTitles::show_holders(&mut set.parsed, shown);
        let walk = prefetched.walks.of_answer(reader);
        let scope_reports = |scope: u32| walk.scope_reports(scope);
        if let (Some(phi), Some(lists)) = (phi_call.as_mut(), set.occurrences.as_mut()) {
            phi.swap_occurrences(lists);
        }
        let held = report_prep::HeldLetters::recounted(
            (
                shown,
                (scoped, &scope_reports),
                found.as_ref(),
                std::mem::take(&mut set.described),
            ),
            &ranges.query_input.placements,
            (database, prefetched.domain.as_ref(), next, own_ordinals),
            (&mut set.hit_lists, &mut set.engine_counts),
            phi_call.as_mut(),
            (query_records, args, shown_subjects),
        );
        let rows = held.and_then(|held| {
            set.held = held;
            let row_inputs = RowBuildInputs::of(
                &set.held,
                (ranges, report_contexts, subjects),
                (query_records, args, phi_call.as_ref()),
                shown_subjects,
                x_rows_pool,
            );
            Ok(match rows_before {
                Some(_) if !set.held.is_empty() => Some(Arc::new(match phi_call.as_ref() {
                    Some(phi) => {
                        let rows_of_lists = |lists: &[Option<BlastpHitList>], first: usize| {
                            row_inputs.build(lists, first, &set.engine_counts)
                        };
                        phi.library_rows(&rows_of_lists, None)?.0
                    }
                    None => row_inputs.rows(
                        &set.hit_lists,
                        0..set.hit_lists.len(),
                        &set.engine_counts,
                    )?,
                })),
                rows => rows.clone(),
            })
        });
        if let (Some(phi), Some(lists)) = (phi_call.as_mut(), set.occurrences.as_mut()) {
            phi.swap_occurrences(lists);
        }
        set.pairwise_hits = rows?;
    }
    if let Some(phi) = phi_call.as_mut() {
        for set in sets.iter_mut() {
            phi.push_set(set.occurrences.take().unwrap_or_default());
        }
    }
    Ok(())
}

/// What a call's reports read of its prefetch (`prefetch_call`), owned as `SearchedCall` is: each
/// field is `prefetch_call`'s value of the same name; `report_contexts` is the contexts of a psiblast
/// later round's reports where they are not the search's (`psi_round::report_contexts`), and `held`
/// the letters of the holders whose records the reports write for subjects
/// (`report_prep::HeldLetters`, line DBID hr-2), and `uncut` the lists before the formatters' cut
/// that the archive reads beside formats that cut them (`report_prep::UncutLists`,
/// LOSAT_X_PSIARCH).
struct CallPrefetch<'a> {
    engine_counts: super::seqalign::EngineCounts,
    // `uncut`, `held`, `psi_found_before`, `psiblast_pssms`, `subject_start_exception` and
    // `subject_seen` are boxed or sparse: a result of a `-subject` set holds none of them (480,000
    // of this record at 20 queries and 24,000 records), but a `subject_seen` box where the result
    // itself has a find.
    uncut: Option<Box<report_prep::UncutLists>>,
    held: report_prep::Sparse<report_prep::HeldLetters>,
    psi_found_before: Option<Box<psi_round::FoundBefore>>,
    psiblast_pssms: Option<Box<crate::algorithm::psiblast::pssm::PssmFiles>>,
    /// The labels of the reports, which the results of a search that has several share
    /// (`CallShared::report_labels`).
    labels: Arc<report_prep::ReportLabels>,
    pairwise_hits: Option<Arc<Vec<PairwiseHit>>>,
    /// The queries' counts of the hits found (psiblast's and rpsblast's calls, `None` for the
    /// others): all 0 for the most results of a `-subject` set, held as their number.
    psiblast_hits_found: Option<report_prep::Blanks<usize>>,
    output_format_start: Option<Instant>,
    query_warning_lines: report_prep::Blanks<Vec<u8>>,
    results_written: bool,
    prefetched: report_prep::ReportedPrefetch,
    subject_start_exception: Option<Box<empty_alignments::SubjectStartException>>,
    /// The queries whose Bioseqs NCBI's scope finds for the `-subject` records, with the run's
    /// searched query of the call's first (`check_subject_finds`, line RG-XT item X7-6); `None`
    /// where the call's notes show none (`FoundShown::kept_from`).
    subject_seen: Option<Box<(crate::report::query_bioseq::FoundShown, usize)>>,
    subject_ids: std::borrow::Cow<'a, [crate::algorithm::common::tabular::SubjectId]>,
    /// `sacc` and `saccver` of a `-subject` set's records with parsed Seq-ids, by subject index:
    /// the set's table's slice (`FastaSubjects::parsed_ids`); empty without them. A database's
    /// are `CallExtras::subject_accessions`.
    set_accessions: &'a [Option<[Arc<[u8]>; 2]>],
    /// The record set of each format of the call (0: the call's own fields above; its throw
    /// answer's, `report_prep::ReportedPrefetch::record_sets`, or outfmt 5's of the run's scope,
    /// `report_prep::format_record_sets`), and the writes of the sets after the first
    /// (`SetWrites`; none with one set).
    set_of_format: report_prep::Blanks<usize>,
    /// What is empty for most calls (`CallExtras`).
    extras: report_prep::Sparse<CallExtras>,
}

/// The lists of a call's prefetch that are empty or absent for most calls (a `-subject` set's
/// among them), held only where one is not (`report_prep::Sparse`): fields of `CallPrefetch`.
#[derive(Default)]
struct CallExtras {
    /// The queries' messages for the caller's observer (`report_prep::query_warning_lines`).
    observed_messages: crate::report::query_warnings::KeptMessages,
    /// The call's pairs that `-subject_loc`'s remap keeps at the searched coordinates
    /// (`BlastpRanges::subject_kept`).
    subject_kept: seq_range::KeptSearched,
    kept: Option<Vec<Vec<u8>>>,
    phi_messages: Option<Vec<Vec<String>>>,
    phi_result_warnings: Option<Vec<Vec<u8>>>,
    /// `sacc` and `saccver` of the database sequences with parsed Seq-ids, by rank (empty
    /// without them: the others' are their `sseqid`).
    subject_accessions: Vec<Option<[Arc<[u8]>; 2]>>,
    set_writes: Vec<SetWrites>,
}

impl report_prep::Resting for CallExtras {
    fn is_resting(&self) -> bool {
        let CallExtras {
            observed_messages,
            subject_kept,
            kept,
            phi_messages,
            phi_result_warnings,
            subject_accessions,
            set_writes,
        } = self;
        observed_messages.is_empty()
            && subject_kept.is_empty()
            && kept.is_none()
            && phi_messages.is_none()
            && phi_result_warnings.is_none()
            && subject_accessions.is_empty()
            && set_writes.is_empty()
    }

    fn resting() -> &'static Self {
        static RESTING: std::sync::LazyLock<CallExtras> =
            std::sync::LazyLock::new(Default::default);
        &RESTING
    }
}

/// The search of a call (`run_call`) through its preliminary stage and its redo, with what its final
/// stage reads (`RedoneCall`); `None` for a call of the preliminary stage only (`PrelimOnly`), which
/// hands its lists over. The final stage (`search_final`) follows it: the two are apart so that a
/// caller may hold the redone call between them.
#[allow(clippy::too_many_arguments)]
fn search_head<'a>(
    args: ResolvedBlastpArgs,
    query_records: &'a [FastaRecord],
    subject_source: BlastpSubjectSource<'a>,
    subject_label: &str,
    outputs: &mut ReportOutputs<'_>,
    blastp_parallel_pool: &crate::utils::threading::SearchPool<'a>,
    prelim: Option<PrelimOnly<'a>>,
    ranges: &BlastpRanges<'_>,
    reports: &BlastpReports<'_>,
    mut x_ahead: x_lookup_ahead::XAheadBlock<'_>,
) -> Result<Option<RedoneCall<'a>>> {
    // Every search of the engine comes here: each batch, each round, and each query block and query
    // chunk of a preliminary stage.
    let stop = blastp_parallel_pool.stop();
    stop.check()?;
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1633-1681
    let database = subject_source.database();
    // A query chunk's search (`PrelimOnly::Chunk`).
    let query_chunk = prelim.as_ref().is_some_and(PrelimOnly::is_chunk);
    // EXPERIMENT (LOSAT_X_BPQBLOCK): a block of the preliminary stage of the search of all queries
    // (`PrelimOnly::Block`): the call's subjects, their scan ranges and the block's query frames,
    // from that call.
    let x_block_inputs = match &prelim {
        Some(PrelimOnly::Block {
            subjects,
            soft_subjects,
            frames,
            ..
        }) => Some((*subjects, *frames, *soft_subjects)),
        _ => None,
    };
    // Diagnostic (LOSAT_DEBUG_BLASTP_TRACE_HSP): the index among the call's queries of this call's
    // first query, which the preliminary stage's trace (`BlastpPrelimKernel::gapped_subject` in
    // `blast_engine/prelim_kernel.rs`) adds to its query index: a block of the preliminary stage
    // (`PrelimOnly::Block`) counts its queries from its first, and the trace names the queries of
    // the search of all queries, as its redo's does. No NCBI counterpart.
    let x_trace_query_base = match &prelim {
        Some(PrelimOnly::Block { first_query, .. }) => *first_query as u32,
        _ => 0,
    };
    let timing_enabled = blastp_timing_env_enabled();
    let kappa_range_counters_enabled = blastp_kappa_range_counters_env_enabled();
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1633-1705
    reset_blastp_kappa_range_counters(kappa_range_counters_enabled);
    let t_total = blastp_timing_start(timing_enabled);
    let timing = if timing_enabled {
        Some(Arc::new(BlastpTiming::new()))
    } else {
        None
    };
    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:3205-3222
    //
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1744-1748
    #[cfg(all(
        feature = "parallel",
        any(not(target_arch = "wasm32"), feature = "wasm-threads")
    ))]
    let blastp_num_threads = blastp_parallel_pool.threads();
    let (requested_formats, needs) = call_setup::requested_reports(&args, outputs)?;

    let call_setup::BlastpQueryMeta {
        query_ids,
        query_titles,
        query_lengths,
    } = call_setup::query_meta(query_records);
    let call_in = call_setup::CallSetup {
        args: &args,
        query_records,
        subject_source,
        prelim: &prelim,
        query_chunk,
        x_block_inputs,
        blastp_parallel_pool,
        ranges,
        reports,
    };

    let query_encoding_start = blastp_timing_start(timing_enabled);
    // EXPERIMENT (LOSAT_X_BPLKPAHEAD): a block's query frames, lookup table and contexts built ahead
    // of it, during the block before it (`blast_engine/x_lookup_ahead.rs`); else encoded by
    // `query_frames_of` and built by `call_lookup` (`blast_engine/call_setup.rs`).
    let mut x_prebuilt = x_ahead.take_prebuilt(query_records);
    let query_frames_held = call_setup::query_frames_of(&call_in, &mut x_prebuilt);
    let query_frames: &[Vec<QueryFrame>] = &query_frames_held;
    if let Some(timing) = timing.as_ref() {
        BlastpTiming::record_duration(&timing.query_encoding_ns, query_encoding_start);
    }

    let subject_encoding_start = blastp_timing_start(timing_enabled);
    let call_setup::BlastpCallSubjects { subjects, x_meta } = call_setup::call_subjects(&call_in)?;
    if let Some(timing) = timing.as_ref() {
        BlastpTiming::record_duration(&timing.subject_encoding_ns, subject_encoding_start);
    }
    // Diagnostic (LOSAT_TIMING): the same interval for the common line (utils/xtiming.rs): the
    // subjects' encoding. No NCBI counterpart.
    crate::utils::xtiming::add(crate::utils::xtiming::Phase::Encode, subject_encoding_start);

    let lookup_start = blastp_timing_start(timing_enabled);
    let call_setup::BlastpScoring {
        ideal_ungapped_lambda,
        gapped_params,
        x_drop_gapped,
        x_drop_gapped_final,
    } = call_setup::call_scoring(&args)?;
    let call_setup::BlastpCallLookup {
        query_batches,
        x_blocks,
        lookup,
        contexts,
        context_lookup_bounds,
        concatenated_query,
        x_context_table,
        scans,
        query_valid,
        query_batch_skipped,
    } = call_setup::call_lookup(
        &call_in,
        query_frames,
        &query_lengths,
        &mut x_prebuilt,
        &x_ahead,
    )?;
    if let Some(timing) = timing.as_ref() {
        BlastpTiming::record_duration(&timing.lookup_ns, lookup_start);
    }
    stop.check()?;
    // Diagnostic (LOSAT_TIMING): the same interval for the common line (utils/xtiming.rs): the
    // lookup table and the query contexts. No NCBI counterpart.
    crate::utils::xtiming::add(crate::utils::xtiming::Phase::BuildLookup, lookup_start);
    // Diagnostic (LOSAT_TIMING): the search, from here to the end of the final traceback, for the
    // common line (utils/xtiming.rs); a query chunk's search (`search_split_query_batches`)
    // marks its own. No NCBI counterpart.
    let t_search = crate::utils::xtiming::clock();

    // The setup of the first searched batch fails: its error follows the outfmt 0 prolog and the
    // reports of the batches before it (`preliminary_search_error`).
    let setup_error =
        |outputs: &mut ReportOutputs<'_>, first_batch: bool, database_name: &[u8], text: &str| {
            preliminary_search_error(
                &args,
                query_records,
                subject_source,
                subject_label,
                outputs,
                blastp_parallel_pool,
                ranges,
                reports,
                &query_batches,
                &query_batch_skipped,
                first_batch,
                database_name,
                text.as_bytes(),
            )
        };
    // An ungapped search's failures before the search of its first query batch
    // (`ungapped_setup_failure`): the error of a batch whose `-matrix` NCBI's tables do not have,
    // and LOSAT's refusal of a subject over NCBI's part length.
    let failure = ungapped_setup_failure(
        &call_in,
        &query_batches,
        query_frames,
        &query_valid,
        subject_source,
    );
    if let Some(failure) = failure {
        return Err(match failure {
            UngappedSetupFailure::Matrix(batch, error) if batch.searched.start > 0 => {
                reports_then_batch_error(
                    &args,
                    query_records,
                    subject_source,
                    subject_label,
                    outputs,
                    blastp_parallel_pool,
                    ranges,
                    reports,
                    batch,
                    error,
                )
            }
            UngappedSetupFailure::Matrix(_, error) => first_batch_error(
                &args,
                subject_source,
                subject_label,
                outputs,
                reports,
                &query_batches,
                error,
            ),
            // The refusal of the first searched batch, after the reports of the batches before,
            // of invalid queries only, which NCBI writes before it searches that batch
            // (`split_steps::batch_failure`, line RG item bp-SF1).
            UngappedSetupFailure::Refusal(error) => split_steps::batch_failure(
                &args,
                split_steps::first_searched_query(&query_batches, &query_batch_skipped),
                error,
            ),
        });
    }

    // The setup of the first searched batch before the call's search, in NCBI's order
    // (`split_steps::first_batch_setup`: a split batch's steps, PHI-BLAST's, the read of OID 0, the
    // checks).
    let first_error = |name: &[u8], text: &str| setup_error(outputs, query_chunk, name, text);
    let (reads, extent) = split_steps::first_batch_setup(
        &call_in,
        (subject_source, subjects),
        (query_frames, &contexts),
        split_steps::CallBatches(&query_batches, &query_batch_skipped, &query_lengths),
        first_error,
    )?;
    let call_setup::BlastpDbExtent {
        total_db_len,
        sorts_results,
        gapped_gumbel,
        num_subjects,
        eff_db_length,
        cutoff_subject_length,
        rps_units,
        ..
    } = extent;
    // psiblast `-phi_pattern` (item PS8a): each query's PHI-BLAST setup (`phi_hooks::phi_call`),
    // whose errors follow the reports of the queries before (`phi_setup_error`).
    let mut phi_call = start_phi_call(
        &call_in,
        query_frames,
        subject_source,
        subject_label,
        outputs,
        &query_batches,
        &query_batch_skipped,
        eff_db_length,
        i64::from(num_subjects),
    )?;
    let call_statistics = call_setup::CallStatistics {
        args: &args,
        database,
        ranges,
        contexts: &contexts,
        gapped_params: &gapped_params,
        gapped_gumbel: &gapped_gumbel,
        total_db_len,
        num_subjects,
        eff_db_length,
        cutoff_subject_length,
    };
    let call_setup::BlastpSearchSpaces {
        search_spaces,
        exact_search_spaces,
        per_subject,
        option_space_of,
        preliminary_option_spaces,
        preliminary_spaces,
    } = call_setup::call_search_spaces(&call_statistics, &query_batches)?;
    let (preliminary_search_spaces, preliminary_exact_spaces) = match &preliminary_spaces {
        Some((spaces, exact)) => (spaces, exact),
        None => (&search_spaces, &exact_search_spaces),
    };
    let call_setup::BlastpCallCutoffs {
        hit_cutoff_scores,
        word_cutoff_scores,
        sum_stats,
        hit_cutoff_score_min,
        prelim_hitlist_size,
        prelim_evalue,
    } = call_setup::prelim_cutoffs(&call_statistics, preliminary_exact_spaces)?;
    // The statistics of each subject (`per_subject`), which `prelim_run::run_preliminary_with` reads.
    let subject_parameters = call_setup::subject_parameters(
        &call_statistics,
        &preliminary_option_spaces,
        preliminary_search_spaces,
        preliminary_exact_spaces,
    );
    let call_setup::BlastpPrelimSinks {
        mut prelim_filter,
        subject_space_overflow,
        mut x_prelim_freed,
        mut redone_matches,
        mut preliminary_hit_lists,
        x_expanded_at_start,
        x_pooled_at_start,
        mut x_compact_hit_lists,
    } = call_setup::prelim_sinks(
        &args,
        x_blocks.as_deref(),
        prelim_hitlist_size,
        query_ids.len(),
    );

    // The scan's sizes (`call_setup::scan_shape`; the owner of the scan ranges it makes).
    let mut x_owned_soft_subjects: Option<Vec<Vec<(i32, i32)>>> = None;
    let call_setup::BlastpScanShape {
        x_dropoff_per_context,
        window,
        word_size,
        x_ungap_sent,
        offset_array_size,
        diag_array_size,
        diag_mask,
        total_query_span,
        x_soft_subjects,
        neg_batch_layout,
    } = call_setup::scan_shape(
        &call_in,
        &lookup,
        &contexts,
        &concatenated_query,
        (x_blocks.as_deref(), scans),
        &mut x_owned_soft_subjects,
    )?;

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1409-1498
    // The kernel takes the subject from its caller: a record of the encoded FASTA set,
    // or a sequence of a database block (`BlastpSubjectRef`); `s_idx` is the subject's
    // index in the set, or its ordinal id in the database.
    // The kernel runs no rayon work: with `-db` the window of `database/x_db_window.rs` makes the
    // workers wait for the one that runs it (header: why the waits end).
    let batch_values = BlastpPrelimValues {
        word_cutoff_scores: &word_cutoff_scores,
        hit_cutoff_scores: &hit_cutoff_scores,
        search_spaces: preliminary_search_spaces,
        prelim_evalue,
        sum_stats: sum_stats.as_ref(),
    };
    // The kernel of one subject (`prelim_kernel::BlastpPrelimKernel::search_subject`: its scan,
    // ungapped extensions and gapped half) with what it reads of the call; the preliminary stage
    // calls it with the subject's preliminary statistics `values` (`prelim_run::
    // run_preliminary_with`), alone or inside the masked kernels (`db_masked.rs`).
    let tree_without_end = std::sync::atomic::AtomicBool::new(false);
    // Whether this run records its switches' sides (`LOSAT_X_REACH`): read once here, so that the
    // kernel's marks of each subject test a value (`BlastpPrelimKernel::x_reach_recording`).
    let x_reach_recording = crate::utils::xreach::recording();
    let kernel = prelim_kernel::BlastpPrelimKernel {
        args: &args,
        query_ids: &query_ids,
        contexts: &contexts,
        context_lookup_bounds,
        concatenated_query: &concatenated_query,
        lookup: &lookup,
        x_context_table: &x_context_table,
        x_dropoff_per_context: &x_dropoff_per_context,
        window,
        word_size,
        x_ungap_sent: &x_ungap_sent,
        x_reach_recording,
        diag_mask,
        total_query_span,
        x_soft_subjects,
        x_drop_gapped,
        gapped_params: &gapped_params,
        gapped_gumbel: &gapped_gumbel,
        x_trace_query_base,
        timing_enabled,
        timing: &timing,
        tree_without_end: &tree_without_end,
        neg_batch_layout: &neg_batch_layout,
    };
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1409-1498
    // The preliminary stage (`blast_engine/prelim_run.rs`): the choice of the pool and the call's
    // branch, into the hit lists and the culling writer; RPS-BLAST's gapped K and its volumes'
    // merge are read below.
    // `-db_soft_mask` and `-db_hard_mask` (`db_masked.rs`): a database search with either searches
    // its sequences with the masked kernels below, chosen once here; with `-db_hard_mask` they
    // start the sequences that NCBI's one-thread search reaches below their start on a new table
    // (`ResolvedMask::hard_starts`, the walk that `check_losat_limits` ran).
    let db_masking =
        db_masked::BlastpDbMasking::of(database, &args, &query_batches, &contexts, query_chunk);
    let prelim_stage = prelim_run::PrelimRun {
        args: &args,
        query_records,
        subject_source,
        subject_label,
        blastp_parallel_pool,
        ranges,
        reports,
        query_batches: &query_batches,
        query_batch_skipped: &query_batch_skipped,
        query_chunk,
        reads,
        rps_recount_identities: args.rps_search.is_some()
            && outputs
                .formats
                .iter()
                .all(|format| rps_counts_again(args.app, format.outfmt)),
        database,
        subjects,
        x_soft_subjects,
        query_frames,
        x_blocks: &x_blocks,
        x_block_call: x_block_inputs.is_some(),
        lookup: &lookup,
        contexts: &contexts,
        phi: phi_call.as_ref(),
        gapped_params: &gapped_params,
        gapped_gumbel: &gapped_gumbel,
        exact_search_spaces: &exact_search_spaces,
        preliminary_exact_spaces,
        preliminary_search_spaces,
        preliminary_option_spaces: &preliminary_option_spaces,
        per_subject,
        num_subjects,
        cutoff_subject_length,
        rps_units,
        prelim_hitlist_size,
        prelim_evalue,
        subject_space_overflow: &subject_space_overflow,
        db_masking: db_masking.as_ref(),
        window,
        diag_mask,
        offset_array_size,
        diag_array_size,
        total_query_span,
        timing_enabled,
        timing: &timing,
        #[cfg(all(
            feature = "parallel",
            any(not(target_arch = "wasm32"), feature = "wasm-threads")
        ))]
        blastp_num_threads,
    };
    let prelim_run::PrelimOutcome {
        rps_gapped_k,
        rps_moved_lengths,
        rps_multi_volume,
        rps_unlisted,
    } = (match db_masking.as_ref() {
        // The table holds no word (`CallTableWords::is_empty`): the subjects are read and their
        // statistics made, for their errors, and none is scanned.
        None if !scans => prelim_run::run_preliminary_with(
            &prelim_stage,
            &|scratch: &mut BlastpSubjectScratch,
              s_idx: usize,
              subject: BlastpSubjectRef<'_>,
              subject_result: &mut BlastpSubjectResult,
              _: &BlastpPrelimValues<'_>| {
                prelim_kernel::pass_subject(scratch, s_idx, subject, subject_result, window)
            },
            &batch_values,
            &subject_parameters,
            &mut preliminary_hit_lists,
            &mut x_compact_hit_lists,
            &mut prelim_filter,
            outputs,
        ),
        None => prelim_run::run_preliminary_with(
            &prelim_stage,
            &|scratch: &mut BlastpSubjectScratch,
              s_idx: usize,
              subject: BlastpSubjectRef<'_>,
              subject_result: &mut BlastpSubjectResult,
              values: &BlastpPrelimValues<'_>| {
                kernel.search_subject(scratch, s_idx, subject, subject_result, values)
            },
            &batch_values,
            &subject_parameters,
            &mut preliminary_hit_lists,
            &mut x_compact_hit_lists,
            &mut prelim_filter,
            outputs,
        ),
        Some(masking) => prelim_run::run_preliminary_with(
            &prelim_stage,
            &|scratch: &mut BlastpSubjectScratch,
              s_idx: usize,
              subject: BlastpSubjectRef<'_>,
              subject_result: &mut BlastpSubjectResult,
              values: &BlastpPrelimValues<'_>| {
                masking.search_subject(&kernel, scratch, s_idx, subject, subject_result, values)
            },
            &batch_values,
            &subject_parameters,
            &mut preliminary_hit_lists,
            &mut x_compact_hit_lists,
            &mut prelim_filter,
            outputs,
        ),
    })
    // A stopped or failed scan leaves its arrays of initial hits in the process's pool.
    .inspect_err(|_| x_ih_pool::release())?;
    if tree_without_end.load(std::sync::atomic::Ordering::Relaxed) {
        anyhow::bail!("BLASTP: an interval tree insertion of a whole subject never ends");
    }
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:844,901
    // NCBI extends on the query block itself (`query->sequence`). The scan's two copies of it (3
    // bytes per letter) end with the scan, before the query chunks' searches and the redo.
    drop((concatenated_query, x_ungap_sent));

    // `-culling_limit`: `s_BlastHSPCullingFinal` makes the hit lists of the queries from the
    // trees (hspfilter_culling.c:516-581; `culling.rs`), where the collector's lists were
    // updated as the subjects came; `-best_hit_*`: `s_BlastHSPBestHitFinal` from the best hit
    // lists (hspfilter_besthit.c:194-231; `besthit.rs`). A query chunk's lists leave below as the
    // collector's do.
    if let Some(filter) = prelim_filter.take() {
        filter.finish(&mut x_compact_hit_lists);
    }
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/prelim_stage.cpp:268-271
    // A query chunk's preliminary stage ends here, before its stream is closed: its hit
    // lists merge into the batch's (`search_split_query_batches`).
    if let Some(prelim) = prelim {
        prelim.hand_off(
            preliminary_hit_lists,
            x_compact_hit_lists,
            rps_gapped_k,
            rps_moved_lengths,
        );
        // EXPERIMENT (LOSAT_X_BPLKPAHEAD), item SC2d: the last query chunk of its block's split batch
        // (`XAheadBlock::x_last_table`): no scan of the block runs any more; the pool's arrays of
        // initial hits are freed and the chunk's flat table's vectors go to the next block's build,
        // as a block's own do below. Another chunk's table is freed here.
        if x_ahead.x_starts_next() {
            x_ih_pool::release();
        }
        drop(x_ahead.after_prelim(lookup));
        crate::utils::xtiming::add(crate::utils::xtiming::Phase::Search, t_search);
        return Ok(None);
    }
    // Diagnostic (LOSAT_TIMING): the search stops here and goes on after the chunks' searches.
    crate::utils::xtiming::add(crate::utils::xtiming::Phase::Search, t_search);
    // The reports print the effective lengths that the RPS traceback's set-up computed last (the
    // requests' spaces are their own, `rps_request_spaces`). The subjects' statistics borrow the
    // spaces.
    drop(subject_parameters);
    let (mut search_spaces, mut exact_search_spaces) = (search_spaces, exact_search_spaces);
    for (query, lengths) in rps_moved_lengths {
        search_spaces[query] = SearchSpace {
            effective_space: lengths.eff_searchsp as f64,
            length_adjustment: i64::from(lengths.length_adjustment),
        };
        exact_search_spaces[query] = Some(lengths.eff_searchsp);
    }
    // The search strategy's requests carry each batch's `EffectiveSearchSpace` option, the
    // archive's (`FirstContext::context0_space`), now that the call's set-up has computed them.
    if let Some(call) = reports.call_requests {
        set_call_searched(
            call,
            &args,
            (rps_units, phi_call.as_ref()),
            &contexts,
            &gapped_params,
            (&query_valid, &query_batch_skipped),
            (&exact_search_spaces, &search_spaces),
        )?;
    }
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/prelim_stage.cpp:219-283
    // NCBI frees each table before it builds the next. Where a searched batch of the call is split,
    // its chunks build their own tables now (`search_split_query_batches`) and the call's scan is
    // over, so the call's table goes first (it holds no word of that batch, `CallTableWords`).
    // EXPERIMENT (LOSAT_X_BPLKPAHEAD): blastp-fast's last table of the call is then its last chunk's,
    // whose search starts the next block's build and gives it its table's vectors
    // (`XAheadBlock::x_last_table`).
    let lookup = (!CallTableWords::of(&args, &query_batches, &query_lengths, false)
        .is_ok_and(|words| words.splits()))
    .then_some(lookup);
    search_split_query_batches(
        &args,
        query_records,
        ranges.input_records,
        subject_source,
        subject_label,
        outputs,
        blastp_parallel_pool,
        &query_lengths,
        &|query| Ok(option_space_of(&contexts[query])?),
        ranges.query_input,
        &query_batch_skipped,
        &mut preliminary_hit_lists,
        &mut x_compact_hit_lists,
        reports,
        &x_ahead,
    )
    // As after the call's own scan, above.
    .inspect_err(|_| x_ih_pool::release())?;
    prelim_run::close_stream(&args, &mut preliminary_hit_lists, &mut x_compact_hit_lists);
    let t_search = crate::utils::xtiming::clock();
    prelim_run::sort_preliminary_lists(
        &args,
        &mut preliminary_hit_lists,
        &mut x_compact_hit_lists,
        timing.as_deref(),
    );

    // A database: the sequences of the preliminary hit lists are read now, by ordinal id,
    // and stand for the subject set in the redo; the hit lists name them by their rank
    // among the listed ordinal ids from here on (`database::ListedSubjects`). Their
    // definition lines are read after the redo (`ListedSubjects::read_titles`).
    // The listed subjects have no copy of their residues (`ListedSubjects::x_list`); the redo
    // reads each match's subject from the database.
    let listed_subjects = match database {
        Some(database) => Some(database::ListedSubjects::x_list(
            database,
            &mut preliminary_hit_lists,
            &mut x_compact_hit_lists,
            !args.ungapped,
        )?),
        None => None,
    };
    // The subject set of a `-subject` search, which the reports read after the redo.
    let subject_set = subjects;
    let subjects = match (listed_subjects.as_ref(), database) {
        // `-db_hard_mask`: the redo and the traceback read the subjects with `X` over their masks.
        (Some(listed), Some(database)) => listed.redo_subjects(
            database,
            SearchMask::of(args.db_mask_resolved.as_ref())
                .filter(|mask| mask.hard())
                .map(|mask| mask.algo_id),
        ),
        _ => super::x_redo_subjects::XRedoSubjects::Encoded(subject_set),
    };
    // The redo reads lists of full HSPs. With more than one thread its parallel paths read the
    // lists of all queries, so all are expanded here (but for the windows of the redo below); the
    // one-thread loop (`redo_run::one_thread_redo`) expands each query's list when it reaches it.
    #[cfg(all(
        feature = "parallel",
        any(not(target_arch = "wasm32"), feature = "wasm-threads")
    ))]
    let x_compact_expand_all = blastp_num_threads > 1;
    #[cfg(any(
        not(feature = "parallel"),
        all(target_arch = "wasm32", not(feature = "wasm-threads"))
    ))]
    let x_compact_expand_all = false;
    // Where the redo in windows (LOSAT_X_BPREDOPAR) may run,
    // its windows expand the compact lists as they reach them (`x_redo_par.rs`); where it does not
    // run, every list is expanded in `redo_run::plan_redo_and_expand_lists` before the other paths.
    #[cfg(all(
        feature = "parallel",
        any(not(target_arch = "wasm32"), feature = "wasm-threads")
    ))]
    let x_win_expand = x_compact_expand_all && super::x_redo_par::x_bp_redo_par();
    #[cfg(any(
        not(feature = "parallel"),
        all(target_arch = "wasm32", not(feature = "wasm-threads"))
    ))]
    let x_win_expand = false;
    // `-comp_based_stats 0` without `-use_sw_tback`: the ordinary traceback below reads the
    // compact lists as they are. With `-use_sw_tback` (item X4-c0; psiblast round 1: line PS-SW),
    // NCBI runs the Smith-Waterman redo without composition adjustment in batch OID order
    // (`sw_c0`, `ResolvedBlastpArgs::sw_redo_in_oid_order`). psiblast `-in_pssm` / rounds 2+
    // redo their lists in that order in `pssm_hooks::pssm_traceback`.
    let sw_c0_redo = args.sw_redo_in_oid_order() && args.psi_search.is_none();
    let ordinary_traceback = (args.comp_based_stats.mode
        == BlastpCompositionMode::NoCompositionBasedStats
        && !sw_c0_redo)
        || args.psi_search.is_some()
        || args.rps_search.is_some();
    if x_compact_expand_all && !x_win_expand && !ordinary_traceback && !sw_c0_redo {
        x_finish_compact_lists(&mut preliminary_hit_lists, &mut x_compact_hit_lists);
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_kappa.c:3329-3334
    // EXPERIMENT (LOSAT_X_BPIHPOOL): no subject scan runs any more; the pool's arrays of initial
    // hits are freed, as the subject loop's scratches freed theirs (item SC2d: before the next
    // block's build goes on below).
    x_ih_pool::release();
    // EXPERIMENT (LOSAT_X_BPLKDROP): nothing reads the lookup table after the preliminary stage;
    // it is dropped here unless a later block's build may take its vectors (at the end below).
    // Item SC2d: a flat table's vectors go to the next block's build here (where a searched batch is
    // split, the call's table went before the chunks and the last chunk's goes to that build).
    let lookup =
        lookup.and_then(|lookup| x_lookup_after_prelim(lookup, blastp_parallel_pool, &x_ahead));
    let kappa_redo_start = blastp_timing_start(timing_enabled);
    let fetch_notes = database::FetchNotes::new(
        listed_subjects.as_ref(),
        database,
        args.sw_redo_in_oid_order(),
        redo_run::SwErrorText::of(&args),
    );
    // The final hit lists where a path other than the composition-based redo below makes them
    // (`traceback::NonRedoTraceback`: psiblast `-phi_pattern`, rpsblast, psiblast `-in_pssm` /
    // rounds 2+, `-ungapped`, `-comp_based_stats 0`); they replace the redo's after it.
    let ordinary_hit_lists = traceback::NonRedoTraceback {
        phi: phi_call.as_mut(),
        args: &args,
        ordinary_traceback,
        sw_c0_redo,
        contexts: &contexts,
        total_query_span,
        subjects,
        gapped_params: &gapped_params,
        gapped_gumbel: gapped_gumbel.as_ref(),
        exact_search_spaces: &exact_search_spaces,
        search_spaces: &search_spaces,
        prelim_cutoffs: (cutoff_subject_length, prelim_evalue),
        x_drop_final: x_drop_gapped_final,
        sorts_results,
        query_batches: &query_batches,
        query_batch_skipped: &query_batch_skipped,
        listed_subjects: listed_subjects.as_ref(),
        fetch_notes: &fetch_notes,
        pool: blastp_parallel_pool,
    }
    .final_lists(&mut preliminary_hit_lists, &mut x_compact_hit_lists)?;
    stop.check()?;
    // The parameters of each query's redo (`redo_run::RedoParamsBuilder`), which the redo's paths
    // below read.
    let redo_params = redo_run::RedoParamsBuilder {
        args: &args,
        contexts: &contexts,
        gapped_params: &gapped_params,
        hit_cutoff_score_min,
        ideal_ungapped_lambda,
        x_drop_gapped_final,
        initial_matrix_info: std::sync::OnceLock::new(),
    };
    let build_redo_align_params = |q_idx: usize| redo_params.build(q_idx);

    // Each query's batch (`redo_run::kappa_query_batches`): the heaps that its redo's early
    // termination test reads.
    let kappa_query_batches = redo_run::kappa_query_batches(query_ids.len(), &query_batches);
    let evalue_adjust_contexts = redo_run::evalue_adjust_contexts(
        &args,
        &contexts,
        &search_spaces,
        &kappa_query_batches,
        &query_ids,
    )?;
    // What the redo's plan and its paths read (`redo_run::RedoInputs`).
    let redo = redo_run::RedoInputs {
        args: &args,
        blastp_parallel_pool,
        needs,
        subjects,
        contexts: &contexts,
        search_spaces: &search_spaces,
        gapped_params: &gapped_params,
        gapped_gumbel: &gapped_gumbel,
        kappa_query_batches: &kappa_query_batches,
        evalue_adjust_contexts: &evalue_adjust_contexts,
        build_redo_align_params: &build_redo_align_params,
        fetch_excluded: listed_subjects
            .as_ref()
            .map_or(&[][..], |listed| listed.fetch_excluded.as_slice()),
        fetch_notes: &fetch_notes,
        listed_ordinals: listed_subjects
            .as_ref()
            .map(|listed| listed.ordinals.as_slice()),
        x_win_expand,
        ordinary_traceback,
        sw_c0_redo,
        #[cfg(all(
            feature = "parallel",
            any(not(target_arch = "wasm32"), feature = "wasm-threads")
        ))]
        blastp_num_threads,
        #[cfg(all(
            feature = "parallel",
            any(not(target_arch = "wasm32"), feature = "wasm-threads")
        ))]
        timing_enabled,
    };
    // The plan chooses the redo's path (`redo_run::RedoPath`), expands the compact lists that
    // the path reads expanded, and redoes the matches (`redo_run::run_redo`).
    redo_run::run_redo(
        &redo,
        &mut preliminary_hit_lists,
        &mut x_compact_hit_lists,
        &mut redone_matches,
        &mut x_prelim_freed,
    )?;
    // Before the heaps of the redo are read.
    stop.check()?;

    if timing_enabled {
        crate::report::ostream::diag_line!("[TIMING] x_bppfree: freed_lists={x_prelim_freed}");
        crate::report::ostream::diag_line!(
            "[TIMING] x_bppcompact: expanded_lists={}",
            x_expanded_lists() - x_expanded_at_start
        );
        crate::report::ostream::diag_line!(
            "[TIMING] x_bpihpool: pooled={}",
            x_ih_pool::x_pooled() - x_pooled_at_start
        );
    }
    fetch_notes.after(&redone_matches, &ordinary_hit_lists, &kappa_query_batches)?;
    let mut hit_lists =
        fill_results_from_compo_heaps(args.traceback_hitlist_size(), &mut redone_matches);
    if let Some(ordinary_hit_lists) = ordinary_hit_lists {
        hit_lists = ordinary_hit_lists;
    }
    if let Some(timing) = timing.as_ref() {
        BlastpTiming::record_call(
            &timing.kappa_redo_ns,
            &timing.kappa_redo_calls,
            kappa_redo_start,
        );
    }

    // Nothing reads the lookup table after the search: it is freed here, before the call's final
    // stage, prefetch and reports (a call that the round driver holds keeps none, `SearchedCall`). EXPERIMENT
    // (LOSAT_X_BPLKPFLAT): the flat table's vectors kept for the next block's build
    // (`x_query_blocks::x_bp_lookup_spare`) instead of being freed. EXPERIMENT
    // (LOSAT_X_BPLKPAHEAD): exact blastp's, for the build of a later block's table ahead of it
    // (`x_query_blocks::x_bp_aa_spares`); EXPERIMENT (LOSAT_X_BPLKREUSE): or for the next block's
    // own build (`x_query_blocks::x_bp_aa_block_spare`). EXPERIMENT (LOSAT_X_BPLKDROP): `None` when
    // the table was dropped before the redo.
    match lookup {
        Some(BlastpRuntimeLookup::CompressedFlat(table)) => {
            if let Some(spare) = super::x_query_blocks::x_bp_lookup_spare(blastp_parallel_pool) {
                // Not lent (`XDeadHits`): the next block's build starts after this search.
                let dead = super::x_query_blocks::x_bp_segments(blastp_parallel_pool)
                    .map(|segments| &segments.dead);
                spare.give(table, dead);
            }
        }
        Some(BlastpRuntimeLookup::Aa(table)) if x_bp_aa_vectors_reused(&table) => {
            if let Some(spares) = super::x_query_blocks::x_bp_aa_spares(blastp_parallel_pool)
                .or_else(|| super::x_query_blocks::x_bp_aa_block_spare(blastp_parallel_pool))
            {
                spares.give(table);
            }
        }
        // EXPERIMENT (LOSAT_X_BPLK16): the vectors of a table of 16-bit hits, for the next block's
        // build of that width.
        Some(BlastpRuntimeLookup::Aa16(table)) => {
            if let Some(spares) = super::x_query_blocks::x_bp_aa_spares(blastp_parallel_pool)
                .or_else(|| super::x_query_blocks::x_bp_aa_block_spare(blastp_parallel_pool))
            {
                spares.give16(table);
            }
        }
        Some(BlastpRuntimeLookup::Aa(_) | BlastpRuntimeLookup::Compressed(_)) | None => {}
    }
    // The search-space closure borrows the call's values, which the redone call takes.
    drop(option_space_of);
    Ok(Some(RedoneCall {
        call: SearchedCall {
            shared: Arc::new(CallShared {
                args,
                requested_formats,
                query_ids,
                query_titles,
                query_lengths,
                query_frames: query_frames_held,
                subject_set,
                gapped_params,
                gapped_gumbel,
                contexts,
                query_batches,
                query_valid,
                query_batch_skipped,
                total_db_len,
                rps_units,
                search_spaces,
                exact_search_spaces,
                rps_gapped_k,
                rps_multi_volume,
                rps_unlisted,
                timing,
                timing_enabled,
                kappa_range_counters_enabled,
                t_total,
                t_search,
                final_traceback_start: None,
                report_contexts: std::sync::OnceLock::new(),
                report_labels: Default::default(),
                empty_hits: None,
            }),
            subject: None,
            x_meta,
            phi_call: phi_call.map(Box::new),
            hit_lists: HitLists::Own(hit_lists),
            listed_subjects: listed_subjects.map(Box::new),
            titles: None,
            utf8: Default::default(),
            own_finds: None,
        },
        prelim_hitlist_size,
        sorts_results,
    }))
}

/// A call's search through its redo (`search_head`): the call as its prefetch and reports read it
/// (`SearchedCall`) but for the titles of its reported subjects and their reads' record, which its
/// final stage reads (`search_final`), and what that stage reads besides.
struct RedoneCall<'a> {
    call: SearchedCall<'a>,
    prelim_hitlist_size: usize,
    sorts_results: bool,
}

/// The final stage of a call's search (`search_head`'s redone call, `redone`) up to NCBI's reads of
/// its results' Seq-align ids (the titles of a database's reported subjects,
/// `database::CallTitles::titles`), with what its prefetch and reports read (`SearchedCall`).
fn search_final<'a>(
    redone: RedoneCall<'a>,
    query_records: &'a [FastaRecord],
    database: Option<&database::BlastpDatabase>,
    outputs: &mut ReportOutputs<'_>,
    reports: &BlastpReports<'_>,
) -> Result<SearchedCall<'a>> {
    let RedoneCall {
        call: mut searched,
        prelim_hitlist_size,
        sorts_results,
    } = redone;
    let SearchedCall {
        ref shared,
        ref phi_call,
        ref mut hit_lists,
        ref mut listed_subjects,
        ..
    } = searched;
    let CallShared {
        args,
        requested_formats,
        query_batches,
        timing_enabled,
        ..
    } = &**shared;
    let timing_enabled = *timing_enabled;
    let final_traceback_start = blastp_timing_start(timing_enabled);
    // Unboxed for this stage (a result of a split `-subject` set holds none).
    let mut listed = listed_subjects.take().map(|boxed| *boxed);
    let hit_lists = hit_lists.make_mut();
    traceback::finish_hit_lists(args, hit_lists, prelim_hitlist_size, sorts_results);
    // NCBI's Seq-aligns of the hit lists (`LocalBlastResults2SeqAlign` below): none for a subject
    // that the seqid list keeps without a definition line (line DBID item lineless; `-ungapped`:
    // also under a negative list). psiblast's lists are cut to the preliminary size here; the
    // formatter's cut to `-max_target_seqs` below takes the Seq-aligns: no place for it there.
    if let (Some(listed), Some(database)) = (listed.as_ref(), database) {
        listed.drop_unaligned(database, hit_lists, !args.ungapped);
    }
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/traceback_stage.cpp:267-275
    // A database: the definition lines of the final hit lists are read first, where NCBI
    // reads the Seq-ids of its Seq-aligns (`database::ListedSubjects::read_titles`), before
    // the HSPs of score 0 are dropped.
    // EXPERIMENT (LOSAT_X_BPLISTEDLEAN): the titles of the reported subjects only, and the
    // letters from the stored residues (`database/x_listed_lean.rs`).
    let x_listed_lean = database::x_bp_listed_lean();
    report_prep::read_shown_residues(
        args,
        reports,
        query_records,
        database,
        requested_formats,
        outputs,
        &mut listed,
        hit_lists,
        phi_call.as_deref(),
        x_listed_lean,
    )?;
    let reads = database::CallTitles::new(database, query_batches);
    let mut listed_titles = reads.titles(listed.as_ref(), hit_lists, x_listed_lean)?;
    let domain_side = args.delta.as_deref().and_then(DeltaRun::scope_domain);
    if let (Some(titles), Some(side)) = (listed_titles.as_mut(), domain_side.as_deref()) {
        titles.note_domain_loads(side.database());
    }
    if let (true, Some(titles)) = (timing_enabled, &listed_titles) {
        titles.x_print_shown();
    }
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/deltablast.cpp:152-172
    // NCBI's search reads the Seq-align ids of its results (above), and posts its warning of a
    // UTF8String header there: where the call's reader messages came before it
    // (`posts_as_made`, deltablast's calls), the warning is written here, before the
    // search of the batch's next query, round 1's PSSM files and the batch's prefetch; elsewhere
    // with the reader messages of the batch, before its first query's report (`report_call`).
    // Its prefetch's posts are written as made too (below), saved by the archive where a run of
    // the archive alone prefetches too (`ResolvedBlastpArgs::archive_prefetches`, multi-round
    // deltablast's at `INT_MAX`); elsewhere a read here whose warning an earlier call's prefetch
    // posted posts it for the archive alone (`CallUtf8::post`).
    if posts_as_made(args) {
        let archive_prefetches =
            args.archive_prefetches(crate::algorithm::common::database::prefetch_seqs_limit());
        if let Some((_, posts)) =
            reads.header_read(args.formatter_app().ncbi_name(), archive_prefetches)
        {
            posts.write(&mut *outputs.diagnostics, args.archive.as_ref())?;
        }
    }
    let titles = listed_titles.map(database::ListedTitles::held);
    let utf8 = reads.into_held();
    *listed_subjects = listed.map(Box::new);
    searched.titles = titles.map(Box::new);
    searched.utf8 = utf8;
    Arc::get_mut(&mut searched.shared)
        .expect("a call's state is held by its search alone until its final stage ends")
        .final_traceback_start = final_traceback_start;
    Ok(searched)
}

/// The search of a call (`run_call`) up to NCBI's reads of its results' Seq-align ids (the titles
/// of a database's reported subjects, `database::CallTitles::titles`), with what its prefetch and
/// reports read (`SearchedCall`): its search through the redo (`search_head`), then its final stage
/// (`search_final`); `None` for a call of the preliminary stage only (`PrelimOnly`), which hands its
/// lists over.
#[allow(clippy::too_many_arguments)]
fn search_call<'a>(
    args: ResolvedBlastpArgs,
    query_records: &'a [FastaRecord],
    subject_source: BlastpSubjectSource<'a>,
    subject_label: &str,
    outputs: &mut ReportOutputs<'_>,
    blastp_parallel_pool: &crate::utils::threading::SearchPool<'a>,
    prelim: Option<PrelimOnly<'a>>,
    ranges: &BlastpRanges<'_>,
    reports: &BlastpReports<'_>,
    x_ahead: x_lookup_ahead::XAheadBlock<'_>,
) -> Result<Option<SearchedCall<'a>>> {
    let Some(redone) = search_head(
        args,
        query_records,
        subject_source,
        subject_label,
        outputs,
        blastp_parallel_pool,
        prelim,
        ranges,
        reports,
        x_ahead,
    )?
    else {
        return Ok(None);
    };
    search_final(
        redone,
        query_records,
        subject_source.database(),
        outputs,
        reports,
    )
    .map(Some)
}

// NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:364,489-490
// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:673-678
// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:768-788
/// What a later call of a deltablast batch whose one prefetch LOSAT holds as a call for each query
/// (`psi_round`'s `batch_pass` of the round-1 calls, and its domain sections of one round) gives
/// that prefetch, asked with the finds of that prefetch (`resolve_seen_queries`,
/// `report_prep::note_generated_ids`, on the values that `prefetch_call` gives them; `xml`: whether
/// a format of the run is XML). NCBI prefetches the batch's results before any report of the batch
/// (deltablast_app.cpp:364-368), while its scope holds every query of the batch: so these finds
/// are made also for a `-show_domain_hits` domain section whose every live report is an XML2 or
/// JSON report, which its own `prefetch_call` writes after NCBI's scope dropped the queries and
/// makes without them. The query Bioseqs they note are given back after
/// (`ListedTitles::restore_seen`), so that the call's own steps run as before. Returns:
/// - whether the call's subjects fail the batch's prefetch, so that the batch's writer writes the
///   warning (`ListedTitles::prefetch_warns`, `shared::BatchPrefetch::warns_among`): of the
///   subjects that the call's own prefetch reaches, not one that a query of the batch's scope
///   takes (NCBI's one scope finds it; line DBID item dlzpdb, fix round 9: rows btd.dl.fa,
///   btd.dl.fb, btd.dl.mfa, btd.dl.mfb, where the writer had written the warning of a subject
///   that only another call reported, found as a query); asked only with `warning` (false for
///   the batch's first call, whose own prefetch decides its warning, `psi_round`'s
///   `shared_prefetch`);
/// - whether a subject of the call whose lookup throws on its id fails the batch's prefetch, after
///   which every call's reports load one by one (`ListedTitles::prefetch_fails`, by the same
///   finds: not one that the batch's scope finds as a query; `BlastpReports::batch_others`; line
///   DBID dlz-thr-f0, where such a subject found as a query had made the other calls' reports load
///   one by one);
/// - with `pass` (`skip`: the ordinal ids taken by a call before, which it takes), the subjects of
///   the call's results (`db_subject::CallReads::batch_pass`) that its own prefetch would load from
///   `-db` (`ListedTitles::pass_subjects`): not those that the scope finds as a query
///   (`ListedTitles::found_keys`) or that the domain database serves
///   (`ListedTitles::domain_served`, the walk of the `ListedTitles::domain_shown` that
///   `report_prep::call_domain_records` asks, without its asks of the run's `LoaderAnswers`, which
///   that call records once).
///
/// Where the call's reported subjects cannot fail the prefetch (no lookup throws on an id and no
/// load throws: `ListedTitles::prefetch_may_warn`), its warning and failure are false without being
/// asked, and a call without `pass` makes no finds.
/// The finds read the run's formats (`formats`) as the call's own steps do: a format that fails
/// alone is left out of the walks that note the finds (`query_bioseq::HeldRefusals`, whose held
/// errors the call's own step makes again); where a format fails the call, the call's own step
/// refuses the same before any report: no subject of the call is taken, and its warning is asked
/// with no find noted. LOSAT's refusal where an earlier ask of a subject's handle shows another
/// sequence (`ListedTitles::joined_ask`) is the call's report's alone.
fn call_share(
    searched: &mut SearchedCall<'_>,
    query_records: &[FastaRecord],
    (database, xml): (&database::BlastpDatabase, bool),
    (ranges, reports): (&BlastpRanges<'_>, &BlastpReports<'_>),
    formats: &[crate::api::local_blast::FormatOutput<'_>],
    (pass, warning): (Option<&mut std::collections::HashSet<u32>>, bool),
) -> Result<(bool, bool, Vec<crate::report::db_subject::PassSubject>)> {
    let Some(listed) = searched.listed_subjects.as_ref() else {
        return Ok((false, false, Vec::new()));
    };
    let Some(held) = searched.titles.take() else {
        return Ok((false, false, Vec::new()));
    };
    let mut titles = held.listed(listed, database);
    // Whether the call's reported subjects can fail the batch's prefetch at all
    // (`ListedTitles::prefetch_may_warn`, before the finds: the selection only leaves some out).
    // Where they cannot, the warning is not asked, and a call that takes no subject (`pass` is
    // `None`) gives nothing: its finds decide nothing and are not made.
    let may_warn = titles.prefetch_may_warn(database, &searched.hit_lists, &searched.query_batches);
    if pass.is_none() && !may_warn {
        searched.titles = Some(Box::new(titles.held()));
        return Ok((false, false, Vec::new()));
    }
    let seen = titles.seen_state();
    let hit_lists = &searched.hit_lists;
    let args = &searched.args;
    let batch_scopes = report_prep::BatchScopes {
        args,
        reports,
        ranges,
        query_batches: &searched.query_batches,
        xml,
    };
    // The call's limit, as its own `prefetch_call` reads it (`BlastpReports::prefetch_limit` of
    // the run's).
    let prefetch_limit =
        reports.prefetch_limit(crate::algorithm::common::database::prefetch_seqs_limit());
    // The refusals of the run's formats as the call's own step reads them (`prefetch_call`): a
    // format that fails the call leaves no subject taken; one that fails alone is left out.
    let mut refusals = crate::report::query_bioseq::HeldRefusals::of(formats);
    let noted = resolve_seen_queries(
        (Some(&mut titles), Some(database)),
        hit_lists,
        query_records,
        args,
        (&searched.requested_formats, &mut refusals),
        (batch_scopes, prefetch_limit),
        (
            ranges.query_input.range_length.is_none(),
            database.loads_write_texts(),
        ),
    )
    .is_ok();
    if noted {
        report_prep::note_generated_ids(Some(&mut titles), hit_lists, batch_scopes);
    } else {
        titles.restore_seen(seen.clone());
    }
    let subjects = match pass.filter(|_| noted) {
        Some(skip) => (|| -> Result<Vec<crate::report::db_subject::PassSubject>> {
            let found = titles.found_keys(hit_lists, &[]);
            let (records, ordinals) = match args.delta.as_deref().and_then(DeltaRun::scope_domain) {
                Some(side) => {
                    titles.domain_served(hit_lists, (&[], &[]), (side.database(), database))?
                }
                None => Default::default(),
            };
            let domain = |rank: usize| {
                records
                    .binary_search_by_key(&rank, |&(shown, _)| shown)
                    .is_ok()
                    || ordinals
                        .binary_search_by_key(&rank, |&(shown, _)| shown)
                        .is_ok()
            };
            Ok(titles.pass_subjects(hit_lists, (&found, &domain), skip))
        })()
        .unwrap_or_default(),
        None => Vec::new(),
    };
    let warns = if may_warn && warning {
        titles.prefetch_warns(database, hit_lists, batch_scopes)
    } else {
        Ok(false)
    };
    // A lookup that throws on its id is one of `may_warn`'s causes: none where it is false.
    let fails = may_warn
        && searched.query_batches.iter().any(|batch| {
            hit_lists
                .get(batch.searched.clone())
                .is_some_and(|lists| titles.prefetch_fails(lists, batch.searched.clone()))
        });
    titles.restore_seen(seen);
    searched.titles = Some(Box::new(titles.held()));
    Ok((warns?, fails, subjects))
}

/// The record sets of a call's formats (`CallPrefetch::set_of_format`), by `prefetch_call`: those
/// of its throw answers (line RG item X7-2h, lead answer L14, design 2.4,
/// `ReportedPrefetch::record_sets`), and by format: outfmt 5 of a call that keeps the run's scope
/// apart from one batch's (`apart`) reads the run's finds (`FoundFrom::in_scope`), so its rows,
/// their letters and recounted counts are a set of their own, in that scope (decision
/// KB-65-PERFMT, review rv2011b H1; `report_prep::format_record_sets`); every other format reads
/// its answer's set. Gives each format's set, and each set's reader (the walk whose records it
/// holds) and scope.
fn call_record_sets(
    prefetched: &report_prep::ReportedPrefetch,
    (format_plans, outputs): (&[BlastpReport], &ReportOutputs<'_>),
    apart: bool,
) -> (Vec<usize>, Vec<usize>, Vec<QueryScopeSpan>) {
    let (set_of_answer, mut set_readers) = prefetched.record_sets(|answer| {
        outputs.formats.iter().enumerate().any(|(format, output)| {
            prefetched.answers.answer_of(format) == answer && !output.refusal.refused()
        })
    });
    let (set_of_format, set_scopes) =
        report_prep::format_record_sets(
            (&set_of_answer, &mut set_readers),
            format_plans.iter().zip(&outputs.formats).enumerate().map(
                |(format, (outfmt, output))| {
                    let scope = match apart && !output.refusal.refused() {
                        true => QueryScopeSpan::of(false, matches!(outfmt, BlastpReport::Xml)),
                        false => QueryScopeSpan::Batch,
                    };
                    (prefetched.answers.answer_of(format), scope)
                },
            ),
        );
    (set_of_format, set_readers, set_scopes)
}

/// A call's prefetch (`run_call`): NCBI's `BlastFormatter_PreFetchSequenceData` before its
/// reports (its read of `PRE_FETCH_SEQS_LIMIT`, the prefetch of the reported subjects), the
/// values that the reports read, and LOSAT's checks of what the reports would write differently,
/// before any of them writes (`CallPrefetch`). Where the call's reader messages came before it
/// (`posts_as_made`), the posts of the prefetch are written here. `None` where every format of
/// the call has failed alone, by its checks or before: the call writes no report
/// (`formats_all_failed`).
#[allow(clippy::too_many_arguments)]
fn prefetch_call<'a>(
    searched: SearchedCall<'a>,
    query_records: &[FastaRecord],
    subject_source: BlastpSubjectSource<'a>,
    subject_label: &str,
    outputs: &mut ReportOutputs<'_>,
    blastp_parallel_pool: &crate::utils::threading::SearchPool<'_>,
    ranges: &BlastpRanges<'_>,
    reports: &BlastpReports<'_>,
) -> Result<Option<(SearchedCall<'a>, CallPrefetch<'a>)>> {
    let database = subject_source.database();
    let subject_records = subject_source.fasta_records();
    // The pairs whose Seq-aligns `-subject_loc`'s remap keeps at the searched coordinates, which
    // every report of the call reads from its ranges (line WUX item D-59-3).
    let subject_kept = subject_kept_of(query_records, subject_records, ranges);
    let ranges = &BlastpRanges {
        subject_kept: &subject_kept,
        ..*ranges
    };
    let SearchedCall {
        shared,
        subject,
        x_meta,
        phi_call,
        hit_lists,
        listed_subjects,
        titles,
        utf8,
        own_finds,
    } = searched;
    let mut hit_lists = hit_lists.into_vec();
    let mut phi_call = phi_call.map(|phi| *phi);
    let listed_subjects = listed_subjects.map(|listed| *listed);
    let titles = titles.map(|held| *held);
    let CallShared {
        args,
        requested_formats,
        query_lengths,
        query_frames,
        gapped_params,
        contexts,
        query_batches,
        query_valid,
        query_batch_skipped,
        total_db_len,
        rps_multi_volume,
        rps_unlisted,
        timing,
        timing_enabled,
        t_search,
        final_traceback_start,
        ..
    } = &*shared;
    let subject_finds = own_finds.as_deref().or(args.subject_finds.as_deref());
    let (gapped_params, total_db_len, rps_multi_volume) =
        (*gapped_params, *total_db_len, *rps_multi_volume);
    let (timing_enabled, t_search, final_traceback_start) =
        (*timing_enabled, *t_search, *final_traceback_start);
    let subjects: &[EncodedProtein] = match listed_subjects.as_ref() {
        Some(listed) => &listed.encoded,
        None => shared.subjects_of(subject),
    };
    let mut listed_titles = match (titles, listed_subjects.as_ref(), database) {
        (Some(held), Some(listed), Some(database)) => Some(held.listed(listed, database)),
        _ => None,
    };
    let reads = database::CallTitles::held_again(database, query_batches, utf8);
    let (list_cut, keeps_uncut) = report_prep::search_cut_of(args.app, &outputs.formats);
    // What the steps from here to the labels of the reports read (`report_prep::ReportSetup`).
    let setup = report_prep::ReportSetup {
        args,
        reports,
        ranges,
        query_records,
        query_batches,
        database,
        requested_formats,
        list_cut,
        keeps_uncut,
        contexts,
        gapped_params: &gapped_params,
        subject_source,
        subject_label,
        total_db_len,
        unlisted: rps_unlisted,
        phi: phi_call.as_ref(),
    };
    let first_batch_hits = query_batches.first().is_some_and(|batch| {
        blastp_seq_aligns(&hit_lists[batch.searched.clone()], !args.ungapped) > 0
    });
    // Whether NCBI searches the call's first batch (not one of invalid queries only).
    let first_batch_searched = split_steps::searched_batches(query_batches, query_batch_skipped)
        .next()
        .is_some_and(|(_, searched)| searched);
    let prefetch_limit = reports.prefetch_limit(report_prep::refuse_prefetch_environment(
        &setup,
        outputs,
        reads.utf8(),
        (first_batch_hits, first_batch_searched),
    )?);
    let batch_scopes = report_prep::BatchScopes {
        args,
        reports,
        ranges,
        query_batches,
        xml: crate::blastinput::query_batch::outfmts_have_xml(
            outputs.formats.iter().map(|format| format.outfmt),
        ),
    };
    // NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:509-532
    // Whether the call's live XML2 and JSON reports are made after NCBI dropped the call's queries
    // from its scope (`report_write::xml2_query_dropped`).
    let (xml2_live, others_live) = live_reports(requested_formats, &outputs.formats);
    let dropped = xml2_live
        && report_write::xml2_query_dropped(
            args,
            database.is_some(),
            report_write::xml2_call_queries(args, reports, ranges),
        );
    // NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:371-375
    // A `-show_domain_hits` domain section (`args.domain_formatter`) whose every report is such
    // an XML2 or JSON report shows no query of its batch for a domain database sequence: NCBI's
    // scope has dropped them, and writes the sequence's own record (probes `qv1.mv2.dv1`,
    // `qunv.mv1.dunv`, `qv1.mv1.dunv` of review 32 of line RG item X7-2c, R32b-1). Its sequences
    // take the one after-drop rule of the main calls (`refuse_dropped_hits`, below: the domain
    // database's sequences that LOSAT cannot write; one whose Seq-align id a query of the batch
    // whose result makes the report has writes that query's record there,
    // `held_report::MadeRecord::of_found`), not the check of the batch's scope
    // (`resolve_seen_queries`), which would note or refuse finds of queries that NCBI's scope no
    // longer holds (the section is rpsblast's call, whose own and weak finds
    // `BlastpReport::written_finds` lets the reports write since line RG item X7-3); a main call's
    // check notes its finds, which the call then leaves (`finding`). Before the drop NCBI's scope
    // holds the queries, and the check runs as in any call.
    if !(dropped && !others_live && args.domain_formatter.is_some()) {
        resolve_seen_queries(
            (listed_titles.as_mut(), database),
            &hit_lists,
            query_records,
            args,
            (requested_formats, &mut outputs.formats[..]),
            (batch_scopes, prefetch_limit),
            (
                ranges.query_input.range_length.is_none(),
                database.is_some_and(database::BlastpDatabase::loads_write_texts),
            ),
        )?;
    }
    report_prep::note_generated_ids(listed_titles.as_mut(), &hit_lists, batch_scopes);
    // The reports are made from the Seq-aligns of the final hit lists, in the order and with
    // the HSPs that BlastHitList2SeqAlign_OMF gives them.
    database::ListedTitles::seqalign_order(listed_titles.as_mut(), &mut hit_lists);
    // The letters and titles that the reports read (`shown_of`), borrowed from the listed
    // titles' `shown` alone: the holders' records go in their `parsed` after the checks
    // (`ListedTitles::show_holders`).
    let listed_shown = match listed_titles {
        Some(database::ListedTitles { ref shown, .. }) => Some(shown),
        None => None,
    };
    // A subject set's records, which `shown_of` gives where there are no listed titles.
    let (subject_records, subject_titles, shown_subjects) =
        report_prep::shown_of(listed_shown, subjects, subject_source);
    // The records of a subject set whose ids `-parse_deflines` read, by subject index, whose hits
    // the reports join (`db_subject::rank_joins_in_hit`) and the refusals before them too; the
    // formatter's cut of psiblast's lists counts them so (`report_prep::records_joined_cut`).
    let records_parsed = set_parsed(subject_source, args, listed_titles.is_some());
    let report_prep::ReportValues {
        prefetch_format,
        batches_prefetch,
        prefetch_taxids,
        prefetch_only,
        psiblast_prefetched,
        traceback_titles,
        batch_ranges,
        batch_prefetch,
        other_batches,
        pssm_reads,
        mut psiblast_pssms,
        pssm_making,
        psi_found_before,
        psiblast_hits_found,
        mut record_reads,
        mut engine_counts,
        mut uncut,
    } = report_prep::report_values(
        &setup,
        &listed_subjects,
        &listed_titles,
        shown_subjects,
        &mut hit_lists,
        prefetch_limit,
        records_parsed,
    )?;

    let labels = shared.labels_of(subject_records.len(), || {
        report_prep::report_labels(&setup, subject_records)
    });

    // The requested output formats; only the reporting depends on the format, the search above
    // does not.
    let format_plans: &[BlastpReport] = requested_formats;
    // Final hits in record coordinates (`shift_hsp_to_records`) and PHI-BLAST per-occurrence split.
    shift_and_split_hit_lists(
        &mut hit_lists,
        ranges,
        phi_call.as_mut(),
        database.is_none(),
        query_records,
        args,
        shown_subjects,
        subjects,
    );
    // The warning lines of each query, the checks of the reported subjects and each batch's
    // prefetch of them, and the refusals of what LOSAT does not report as NCBI does, before any
    // format is written (`report_prep`), of the formats as their writers read the subjects
    // (`BlastpReport::read_plans`).
    let read_plans = BlastpReport::read_plans(format_plans, args);
    // The reads of the `-subject` records by the reports of each query, after PHI-BLAST's split.
    if let Some(reads) = record_reads.as_mut() {
        reads.add_run_reads(
            (&hit_lists, phi_call.as_ref(), &engine_counts),
            (records_parsed, psi_found_before.as_ref()),
            &batch_prefetch,
            reports.delta_result,
        );
    }
    // The lists before the cut, which the archive reads in the same coordinates. A PHI-BLAST
    // search keeps none (`BlastpArgs::archive_joins`), so the copy is shifted without the split
    // by pattern occurrence (`PhiCall::split_occurrences`). The holders' recount below is not
    // made of them: it replaces the shown counts only, and the Seq-aligns read the engine's
    // counts, which the recount of `report_values` kept first (`EngineCounts::keep`).
    if let Some(uncut) = uncut.as_mut() {
        shift_and_split_hit_lists(
            &mut uncut.hit_lists,
            ranges,
            None,
            database.is_none(),
            query_records,
            args,
            shown_subjects,
            subjects,
        );
    }
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hspstream.c:271-327
    // The rendered rows of the HSPs of the queries `window` (`PairwiseHit`, in the order of the
    // lists): each row is read from the searched letters, so its hit moves back from the records
    // by the intervals' starts, and the row then prints record coordinates and lengths
    // (`shift_to_records`). Every report that shows the alignment takes its rows from here. The
    // rows' errors are LOSAT's internal invariants (`build_pairwise_hits`: an HSP whose alignment
    // cannot be rendered), so making them while the reports are written changes no run's output,
    // as BLASTN's (`blastn::blast_engine::run`).
    let x_rows_pool = crate::report::x_pairwise_par::pool(blastp_parallel_pool);
    // psiblast's later rounds: the reports read the record's letters
    // (`psi_round::report_contexts`).
    let report_contexts = shared.report_contexts(query_records);
    let no_holders = report_prep::HeldLetters::default();
    let row_inputs = RowBuildInputs::of(
        &no_holders,
        (ranges, report_contexts, subjects),
        (query_records, args, phi_call.as_ref()),
        shown_subjects,
        x_rows_pool,
    );
    let rows_of_lists = |lists: &[Option<BlastpHitList>], first: usize| {
        row_inputs.build(lists, first, &engine_counts)
    };
    let rows_of =
        |window: std::ops::Range<usize>| row_inputs.rows(&hit_lists, window, &engine_counts);
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1411-1585
    // NCBI makes and prints the alignments of one query's result set at a time: the reports
    // make the rows of a window of queries and drop them before the next window's
    // (`query_rows`: outfmt 0 and the tabular fields that show the alignment,
    // `TabularNeeds::rows`, as BLASTN's and TBLASTX's outfmt 0; BLAST XML one query's). The rows of every query are
    // made once, before any format is written, only where a consumer reads them all: the
    // caller's hit records, and a format observer of outfmt 0, whose HSP numbers count over the
    // whole report.
    let rows_up_front = outputs.hits.is_some()
        || (outputs.observer.is_some()
            && format_plans
                .iter()
                .any(|report| matches!(report, BlastpReport::Pairwise(_))));
    // PHI-BLAST's rows by occurrence (`PhiCall::library_rows`), and the result of each.
    let mut phi_occurrences = None;
    let pairwise_hits = match phi_call.as_ref().filter(|_| rows_up_front) {
        Some(phi) => {
            let (rows, occurrences) = phi.library_rows(
                &rows_of_lists,
                Some((query_lengths, ranges, outputs.observer.as_deref_mut())),
            )?;
            phi_occurrences = Some(occurrences);
            Some(rows)
        }
        None if rows_up_front => Some(rows_of(0..hit_lists.len())?),
        None => None,
    };

    if let Some(timing) = timing.as_ref() {
        BlastpTiming::record_call(
            &timing.final_traceback_ns,
            &timing.final_traceback_calls,
            final_traceback_start,
        );
    }
    crate::utils::xtiming::add(crate::utils::xtiming::Phase::Search, t_search);

    let pairwise_hits = pairwise_hits.map(std::sync::Arc::new);
    report_database_subjects(listed_titles.as_ref(), database, outputs)?;

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1553-1554
    let output_format_start = blastp_timing_start(timing_enabled);
    // NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:429-467
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1450-1452
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/local_blast.cpp:197-201,221
    // The warnings of each query are written before the query's report, once, with the
    // first format (`QueryWarnings`): the reader's messages of the query's batch (before
    // its first query, `read_query_batches`), then the query's own: the O characters read
    // as X, and the message of its set-up (a query without letters) or of its
    // Karlin-Altschul parameters (an invalid query with letters).
    let filtered_empty = database.is_some_and(|database| database.filtered_empty());
    // The `-subject` records that NCBI's scope finds as a query with other contents (line RG-XT
    // item X7-6, `ResolvedBlastpArgs::subject_finds`): the check of each reported pair
    // (`check_subject_finds`), whose finds the reports read as a database search's.
    // Which of them have a description line, by format: PHI-BLAST's lists are of its pattern's
    // occurrences, not of the queries, and are not told.
    let described_lines = |query: usize| -> Result<Option<Vec<Vec<u32>>>> {
        if args.phi.is_some() {
            return Ok(None);
        }
        let views = format_plans.iter().filter_map(|report| match report {
            BlastpReport::Pairwise(view) => Some(*view),
            _ => None,
        });
        let lines = views.map(|view| {
            report_prep::described_in(
                view,
                args,
                &pairwise_hits,
                &rows_of,
                records_parsed,
                &psi_found_before,
            )(query)
        });
        lines.collect::<Result<_>>().map(Some)
    };
    let subject_seen = match subject_finds {
        Some(finds) => check_subject_finds(
            finds,
            records_parsed,
            (&hit_lists, batch_scopes),
            query_records,
            args,
            requested_formats,
            &mut outputs.formats[..],
            ranges.query_input.range_length.is_none(),
            &described_lines,
        )?,
        None => None,
    };
    let subject_found = subject_seen
        .as_ref()
        .map_or_else(Default::default, |(seen, first)| seen.numbered_from(*first));
    // Whether the scope finds a query's Bioseq for some reported subject (`FoundFrom::any`), which
    // the refusals and the readers of the found subjects ask first (`ReportPrep::finds_queries`).
    let finds_queries = match &subject_seen {
        Some((seen, _)) => !seen.is_empty(),
        None => listed_titles
            .as_ref()
            .is_some_and(|titles| titles.seen().any()),
    };
    // A call whose formats all failed alone, here or at an earlier call, writes no report: none
    // of their runs alone reaches this prefetch, whose loads could fail the call (line RG item
    // X7-2h, review RV2H-1 A3). The round's outcome above is made without its next PSSM, which
    // the walk of the loads would answer: psiblast's rounds end after this call.
    if formats_all_failed(&outputs.formats) {
        return Ok(None);
    }
    let prep = report_prep::ReportPrep {
        args,
        outputs,
        reports,
        ranges,
        query_records,
        query_valid,
        query_batch_skipped,
        query_batches,
        database,
        listed_titles: &listed_titles,
        finds_queries,
        subject_seen: subject_found,
        subject_records,
        records_parsed,
        subject_titles,
        format_plans: &read_plans,
        hit_lists: &hit_lists,
        pairwise_hits: &pairwise_hits,
        engine_counts: &engine_counts,
        psi_found_before: &psi_found_before,
        psiblast_hits_found: &psiblast_hits_found,
        filtered_empty,
        rps_multi_volume,
        prefetch_format,
        batches_prefetch,
        prefetch_taxids,
        prefetch_only,
        psiblast_prefetched: &psiblast_prefetched,
        traceback_titles: &traceback_titles,
        batch_ranges: &batch_ranges,
        batch_prefetch: &batch_prefetch,
        other_batches: other_batches.as_deref(),
        pssm_reads: &pssm_reads,
        pssm_making: &pssm_making,
        contexts,
        gapped_params: &gapped_params,
        phi: phi_call.as_ref(),
    };
    let (mut query_warning_lines, kept, results_written, observed_messages) =
        report_prep::query_warning_lines(&prep);
    // PHI-BLAST's reports (`report_write::write_phi_report`) with each query's messages.
    let phi_messages = phi_call
        .as_ref()
        .map(|call| report_prep::phi_query_messages(&prep, call.no_statistics.as_deref()));
    let phi_result_warnings = phi_messages
        .as_deref()
        .map(|messages| report_prep::phi_result_warnings(&prep, messages));
    // The formats that the refusals of the call fail alone (line RG item X7-2h): those of a
    // throw answer's subjects (`report_prep::prefetch_reported_subjects`) and those below, which
    // fail alone once the prep leaves the call's outputs (below).
    let mut refusals = crate::report::query_bioseq::HeldRefusals::of(&outputs.formats);
    // deltablast's walk of `-db` that makes the report a domain section's arrival made before this
    // prefetch, which a failure of this prefetch after it, or the refusal of an unreportable
    // subject below, carries to that section (`ErrorAfterBatchReports::with_made_first_walk`).
    let mut made_first_walk = None;
    let mut prefetched = report_prep::prefetch_reported_subjects(
        &prep,
        &mut query_warning_lines,
        &mut psiblast_pssms,
        &mut refusals,
        &mut made_first_walk,
    )
    .map_err(|error| {
        crate::blastinput::app::ErrorAfterBatchReports::with_made_first_walk(
            crate::blastinput::app::ErrorAfterBatchReports::after_reads(error, reads.utf8()),
            made_first_walk.take(),
        )
    })?;
    // An ungapped HSP of length 0 at the first letter of a `-subject`'s searched part ends the call
    // with NCBI's exception in the search of its query's batch (`empty_alignments`).
    let subject_start_exception = empty_alignments::subject_start_exception(
        &hit_lists,
        ranges.subject_placements,
        (query_records, subject_records),
        database.is_none(),
    );
    // NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:284-288
    // A batch that these refusals fail (a sequence found by a generated id, line RG item X7; a
    // sequence that a dropped query's report cannot show, `refuse_dropped_hits`) is refused at its
    // reports, after NCBI's prefetch of it: its prefetch's posts go with the failure
    // (`ErrorAfterBatchReports::prefetch_posts`, line RG item X7-1r).
    // The refusals of the call's XML2 and JSON reports made after NCBI dropped the call's queries
    // (`refuse_dropped_loads`, then `refuse_dropped_hits`), made once where such a report is live:
    // the walks of the formats give them to those reports' writers (`report_prep::
    // refuse_unreportable`), after their other refusals, so each format refuses as its command
    // line alone does (line RG item X7-2h, review RV2H-1 A3).
    let (xml2_live, _) = live_reports(requested_formats, &outputs.formats);
    let dropped_refusal = match xml2_live {
        true => refuse_dropped(&prep, &prefetched.dropped_loads, dropped).err(),
        false => None,
    };
    report_prep::refuse_unreportable(
        &prep,
        &rows_of,
        &prefetched,
        (&mut refusals, dropped_refusal),
    )
    .map_err(|error| {
        // The batch's title posts before its prefetch's, as written before its report.
        let mut posts = std::mem::take(&mut prefetched.title_posts);
        posts.append(&mut prefetched.posts);
        crate::blastinput::app::ErrorAfterBatchReports::with_made_first_walk(
            crate::blastinput::app::ErrorAfterBatchReports::after_prefetch(error, &mut posts),
            prefetched.made_first_walk(),
        )
    })?;
    let refused_alone = refusals.into_alone();
    crate::report::query_bioseq::apply_alone(&mut outputs.formats, refused_alone)?;
    // deltablast's prefetch posts, after LOSAT's refusals of the call (`write_posts_as_made`).
    write_posts_as_made(
        args,
        reports.results_prefetched(),
        &mut prefetched,
        &mut *outputs.diagnostics,
    )?;
    // The batch whose search throws `subject_start_exception`. A batch after the call's first
    // follows the reports of the batches before it (`reports_then_batch_error`); the call's first
    // follows the formats' prologs (`ReportView::prolog_only`), then its reader messages and its
    // search strategy request (below).
    let subject_start_batch = subject_start_exception.as_ref().map(|thrown| {
        query_batches
            .iter()
            .find(|batch| batch.searched.contains(&thrown.query))
            .expect("every query is in a batch")
    });
    if let (Some(thrown), Some(batch)) = (&subject_start_exception, subject_start_batch) {
        if batch.searched.start > 0 {
            return Err(reports_then_batch_error(
                args,
                query_records,
                subject_source,
                subject_label,
                outputs,
                blastp_parallel_pool,
                ranges,
                reports,
                batch,
                crate::cli::NativeError::exception(&thrown.exception).into(),
            ));
        }
    }
    // The record sets of the call's formats (`call_record_sets`): the first set's records go in
    // the call's places, lists and counts below; each later set's (`SetWrites`) in its own copy of
    // them, from their state before the first set's go in. None with one set.
    let apart = listed_titles
        .as_ref()
        .is_some_and(database::ListedTitles::keeps_scopes_apart);
    let (set_of_format, set_readers, set_scopes) =
        call_record_sets(&prefetched, (format_plans, &*outputs), apart);
    let mut set_writes: Vec<SetWrites> = set_readers[1..]
        .iter()
        .zip(&set_scopes[1..])
        .map(|(&reader, &scope)| {
            SetWrites::before(
                listed_titles.as_ref(),
                (&hit_lists, &engine_counts),
                phi_call.as_ref(),
                (prefetched.records_of(reader).0, scope),
            )
        })
        .collect();
    // The holders' records that the reports write for subjects (`ReportedPrefetch::shown_records`)
    // in their places, before any writer reads them.
    if let Some(database::ListedTitles { ref mut parsed, .. }) = listed_titles {
        database::ListedTitles::show_holders(parsed, &prefetched.shown_records);
    }
    // Their letters and lengths, which every row and count reads (`report_prep::HeldLetters`),
    // counted with the rows' matrix (`ResolvedBlastpArgs::shown_matrix`, as the call's recount),
    // in the call's lists and PHI-BLAST's occurrence lists; the rows made before
    // (`pairwise_hits`) again where they show such a subject.
    // And the found queries' letters, which the reports read where the scope of a query finds
    // its Bioseq for a subject (line RG item X7-2b, `ListedTitles::found_at`).
    // With whether that Bioseq is the call's query itself, whose query-anchored section has it on
    // both rows; asked only where the scope finds some (`finds_queries`; `finding_after_drop`).
    // A `-subject` record's by its subject index (line RG-XT item X7-6, `check_subject_finds`),
    // with its Seq-align id as a database subject's (`alignment_id`):
    // the finds that the models asked before the reports (`report_prep::CallFinds`).
    let subject_finds = (subject_found, records_parsed);
    let finds = finding_after_drop(
        report_prep::CallFinds::of(listed_titles.as_ref(), subject_finds, finds_queries),
        dropped,
        live_reports(requested_formats, &outputs.formats),
        args.program_name(),
    )?;
    // Those of each record set's scope (`set_scopes`, `CallFinds::found_at_in`): the call's
    // above for one batch's, the run's notes for outfmt 5's set of a call that keeps them apart,
    // asked only where that scope finds some.
    let found_in = |scope: QueryScopeSpan| {
        let finds = match (scope, listed_titles.as_ref()) {
            (QueryScopeSpan::Run, Some(titles)) => report_prep::CallFinds::of(
                Some(titles),
                subject_finds,
                titles.seen().in_scope(scope).any(),
            ),
            _ => finds,
        };
        let found_at = move |query: usize, rank: usize| finds?.found_at_in(scope, query, rank);
        finds.is_some().then_some(found_at)
    };
    let found_of_batch = found_in(QueryScopeSpan::Batch);
    let found = found_of_batch.as_ref();
    // And the subjects' records whose description lines write a found query's title (line RG item
    // X7-3, `ListedTitles::described_records`; the `-subject` records', `subject_described`).
    let described = match listed_titles.as_ref() {
        Some(titles) => {
            titles.described_records(QueryScopeSpan::Batch, &hit_lists, &prefetched.shown_records)
        }
        None if subject_seen.is_some() => {
            subject_described(subject_found, records_parsed, &hit_lists)
        }
        None => Vec::new(),
    };
    // And the holders' records that only some batches' reports write (`scoped_records`, DBID hlb).
    let scope_reports = |scope: u32| {
        prefetched
            .walks
            .of_answer(set_readers[0])
            .scope_reports(scope)
    };
    let next = reports
        .domain_results
        .and_then(|results| results.scope_next)
        .map(|(main, _)| main);
    let own_ordinals = listed_titles
        .as_ref()
        .map_or(&[][..], database::ListedTitles::ordinals);
    let held = report_prep::HeldLetters::recounted(
        (
            &prefetched.shown_records,
            (&prefetched.scoped_records, &scope_reports),
            found,
            described,
        ),
        &ranges.query_input.placements,
        (database, prefetched.domain.as_ref(), next, own_ordinals),
        (&mut hit_lists, &mut engine_counts),
        phi_call.as_mut(),
        (query_records, args, shown_subjects),
    )?;
    let row_inputs = RowBuildInputs::of(
        &held,
        (ranges, report_contexts, subjects),
        (query_records, args, phi_call.as_ref()),
        shown_subjects,
        x_rows_pool,
    );
    let rows_before = match set_writes.is_empty() {
        true => None,
        false => pairwise_hits.clone(),
    };
    let pairwise_hits = match pairwise_hits {
        Some(_) if !held.is_empty() => Some(std::sync::Arc::new(match phi_call.as_ref() {
            Some(phi) => {
                let rows_of_lists = |lists: &[Option<BlastpHitList>], first: usize| {
                    row_inputs.build(lists, first, &engine_counts)
                };
                phi.library_rows(&rows_of_lists, None)?.0
            }
            None => row_inputs.rows(&hit_lists, 0..hit_lists.len(), &engine_counts)?,
        })),
        rows => rows,
    };
    if !set_writes.is_empty() {
        recount_later_sets(
            &mut set_writes,
            (&prefetched, &set_readers[1..], &set_scopes[1..]),
            found_in,
            (database, next, own_ordinals),
            &mut phi_call,
            (query_records, args, shown_subjects),
            (&rows_before, ranges, report_contexts, subjects, x_rows_pool),
        )?;
    }
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1411
    // The caller receives the final result that the formatters of one batch's scope print
    // (outfmt 0's; in a call that keeps the run's scope apart, outfmt 5 alone prints the run's
    // finds from a record set of its own, `report_prep::format_record_sets`; review rv2011b L2):
    // the rows of a subject that that scope finds as a query read that query's letters (`held`),
    // and its id and length are the query's (`FormatObserver::found_subjects`).
    if let (Some(hits_sink), Some(pairwise_hits)) = (outputs.hits.as_mut(), pairwise_hits.as_ref())
    {
        let parsed = listed_titles
            .as_ref()
            .map_or(records_parsed, |titles| titles.parsed.as_slice());
        // With the lower case of outfmt 0's rows.
        let row_masks = report_write::RowMasks {
            args,
            ranges,
            query_records,
            query_frames,
            database,
            names: report_write::subject_names(
                (listed_subjects.as_ref(), database, parsed),
                &[],
                (shown_subjects, subject_records),
            ),
            shown_subjects,
        };
        hits_sink(row_masks.library_rows(pairwise_hits, phi_call.is_some())?);
        if let (Some(found), Some(observer)) = (found, outputs.observer.as_deref_mut()) {
            let subjects = crate::api::local_blast::FoundSubject::of_hits(pairwise_hits, |q, s| {
                found(q, s).map(|(bioseq, _, _)| bioseq)
            });
            if !subjects.is_empty() {
                observer.found_subjects(subjects);
            }
        }
        if let Some(observer) = outputs.observer.as_deref_mut() {
            let hits = (&pairwise_hits[..], phi_occurrences.as_deref());
            post_subject_scores(
                observer,
                hits,
                (query_lengths, ranges, reports),
                (args.sort, parsed),
            );
        }
    }
    // The subject IDs of the tabular formats, checked for the subjects with rows before any
    // format is written (`tabular_subject_ids`). EXPERIMENT (LOSAT_X_BPQBLOCK): the block
    // search's IDs made once for all blocks (`x_subject_meta`).
    // `sacc` and `saccver` of the database sequences with parsed Seq-ids, by rank (empty
    // without them: the others' are their `sseqid`).
    let mut subject_accessions: Vec<Option<[Arc<[u8]>; 2]>> = Vec::new();
    let mut set_accessions: &'a [Option<[Arc<[u8]>; 2]>] = &[];
    // LOSAT's refusals of these records in outfmt 0 to 4, and those of the records that NCBI's
    // scope takes for one where it looks them up one by one (`db_subject::refuse_weak_batches`),
    // each such format's (`FormatRefusal`): of each query batch whose prefetch is off, by the
    // format's own run's answer (`report_prep::FormatReads::format`: the call's `batch_prefetch`,
    // which counts the batch's Seq-aligns as `report_values` does, psiblast's before the cut, or
    // that of a later format whose prefetch reads otherwise), of the records that the batch reads
    // one by one, against those that the scope holds from the run's earlier batches (the earlier
    // calls' of the format, `BlastpReports::record_hits`, one set for each format, to which the
    // call adds the format's own, `db_subject::FormatRecordHits`, and those of the call's earlier
    // batches): each batch's `ReportValues::record_reads`, which a batch whose prefetch is on loads
    // before the formatter's cut and one whose prefetch is off reads for its reports and then for
    // its PSSM, whatever the format (each format's reports as they read the records,
    // `report_prep::format_report_reading`; `db_subject::refuse_weak_reads`: the PSSM's reads are
    // refused in every format's run, also one whose reports look nothing up, such as outfmt 8, and
    // in the archive's where the PSSM reaches a file, `RecordReads::pssm_reads`). A
    // refusal comes before any byte of the call, in a run of one call the whole run's: the block
    // search, whose later blocks would refuse after the bytes of the earlier ones, does not run
    // with such records (`x_query_block_plan`, `db_subject::records_find_each_other`). A call of
    // deltablast's round 1 is one result of its batch (`DeltaResult`), whose records are the run's,
    // by the run's indices (`RecordReads::numbered_from`), made once for the batch's calls
    // (`DeltaResult::run_believed`); the run's earlier results are read before it. The batch's
    // archive is written after the prefetch of all of its results: its lookups are checked at the
    // batch's last result's call, over the run's records, after the loads of all of them
    // (`DeltaResult::last`; line DBID s7dl review 5, B1); an earlier result's call checks the
    // archive's listing against its own records (a later result's call has one), only for the
    // PSSM's reads after it (line DBID item s7wk-dl, review 1 B1: the run's records in every
    // call cost O(n^2)).
    if !records_parsed.is_empty() {
        // The call's reads (`ReportValues::record_reads`) with the ids of the records that they
        // refuse by and the run's records for its archive (`weak`): none where the run's reads
        // cannot be refused (`RunRecords::refusable`), whose calls check outfmt 0 to 4's
        // refusals of the records alone (and whose deltablast batch makes no ids of the run's
        // records, `DeltaResult::run_believed`).
        let own_believed: Vec<_>;
        let reads_by = match (record_reads.as_deref(), reports.delta_result) {
            (None, _) => None,
            (Some(reads), Some(result)) => Some((reads, result.run_believed, result.first_subject)),
            (Some(reads), None) => {
                own_believed = subject_records.iter().map(FastaRecord::believed).collect();
                Some((reads, own_believed.as_slice(), 0))
            }
        };
        let weak = reads_by.map(|(reads, believed, first_subject)| {
            let call_believed = &believed[first_subject..first_subject + subject_records.len()];
            // The batch's archive is written after the call (`DeltaResult::last`): at its last
            // result, over the run's records, whose loads by all of the batch's results come
            // before it.
            let (archive_believed, archive_written) = match reports.delta_result {
                Some(result) if result.last => (believed, true),
                Some(_) => (call_believed, false),
                None => (call_believed, true),
            };
            (reads, believed, archive_believed, archive_written)
        });
        // The call's own archive listing, where the run has none (`archive_listing_or_own`).
        let own_listing = std::cell::OnceCell::new();
        let own_hits = std::sync::Mutex::default();
        let mut held = weak.is_some().then(|| {
            reports
                .record_hits
                .map_or(&own_hits, |run| &run.hits)
                .lock()
                .unwrap_or_else(std::sync::PoisonError::into_inner)
        });
        for (index, (format, outfmt)) in outputs.formats.iter_mut().zip(format_plans).enumerate() {
            if matches!(outfmt, BlastpReport::Pairwise(_)) {
                format
                    .refusal
                    .check(crate::report::db_subject::check_pairwise_records(
                        records_parsed,
                        true,
                        args.program_name(),
                    ))?;
            }
            let (Some((record_reads, believed, archive_believed, archive_written)), Some(held)) =
                (weak, held.as_mut())
            else {
                continue;
            };
            // The format's own batches and reads (`report_prep::FormatReads`), and how its
            // reports read the records (`report_prep::format_report_reading` of its read plan):
            // the first format's (`None`), or a later format's own.
            let (batches, reads) = record_reads.format(index, &batch_prefetch);
            let reading =
                (index > 0).then(|| report_prep::format_report_reading(read_plans[index], args));
            // The format's lookups as its writer reads the records (its read plan, `read_plans`,
            // `BlastpReport::read_outfmt`): PHI-BLAST's archive is its round's outfmt 0 report,
            // which looks the records up as outfmt 0's does, one by one where the archive's
            // batch does not prefetch (`PRE_FETCH_SEQS_LIMIT` unset or below 2147483647,
            // `report_prep::prefetch_format`), and lists none (line DBID-HLB item hlb-b3, probe
            // s7_xy_11: an archive's lookups refused nothing there).
            let read_outfmt = read_plans[index].read_outfmt(format.outfmt);
            let lookups = crate::report::db_subject::RecordLookups::of(
                crate::api::local_blast::report_format_of(&*read_outfmt),
                match outfmt {
                    BlastpReport::CustomTabular(spec) => Some(*spec),
                    _ => None,
                },
                crate::blastinput::app::Program::Blastp,
            );
            // A batch's reads in its reports' order (`SeqAlignReads`), each format's as its reports
            // read them (`RecordReads::format_loads`): a pairwise report's in the order of the
            // model of the `-db` reports' loads (`report_prep::pairwise_read_order`), sorted where
            // it sorts its hits, the others' in the Seq-aligns'.
            let archive = lookups == Some(crate::report::db_subject::RecordLookups::Archive);
            // A PSSM search's archive with `-subject` is NCBI's engine error, which lists no
            // record and ends the run: nothing of the call is checked.
            if !(archive && report_write::psi_archive_fails(args, reports, database.is_some())) {
                format
                    .refusal
                    .check(crate::report::db_subject::refuse_weak_reads(
                        if archive { archive_believed } else { believed },
                        lookups,
                        if archive {
                            reports.archive_listing_or_own(&own_listing, archive_believed)
                        } else {
                            crate::report::db_subject::ArchiveListing::own()
                        },
                        archive_written,
                        held.format(index),
                        batches.report_batches().map(|(batch, one_by_one)| {
                            (
                                one_by_one,
                                Ok(crate::report::db_subject::SeqAlignReads::of_report(
                                    reads.format_loads(batch.clone(), reading),
                                )),
                                reads.pssm_reads(batch, archive),
                            )
                        }),
                        args.program_name(),
                    ))?;
            }
            // The format's run holds what its batches read (`db_subject::FormatRecordHits`): the
            // archive's, the loads before the run's first archive, which its later reads follow
            // (`db_subject::refuse_archive_reads`; a deltablast batch's PSSM reads come after the
            // batch's archive).
            let queries = 0..hit_lists.len();
            let loads = reads.format_loads(queries.clone(), reading);
            if archive {
                held.format(index).add(loads);
            } else {
                held.format(index)
                    .add(loads.chain(reads.pssm_reads(queries, false)));
            }
        }
    }
    // deltablast's `-show_domain_hits`: the domain sequences without parsed Seq-ids that NCBI's
    // scope shows for subjects without them (`ListedTitles::show_ordinals`), in their places of
    // the titles that every writer reads, before any reads them.
    if let (Some(titles), Some(domain)) = (listed_titles.as_mut(), prefetched.domain.as_ref()) {
        if !domain.ordinals().is_empty() {
            titles.show_ordinals(domain.ordinals());
        }
    }
    // The formats of each record set (all of them with one set).
    let in_set = |set: usize, format: usize| set_of_format[format] == set;
    let first_set_plans = || {
        format_plans
            .iter()
            .enumerate()
            .filter(|&(format, _)| in_set(0, format))
            .map(|(_, outfmt)| outfmt)
    };
    let subject_ids: std::borrow::Cow<'_, [crate::algorithm::common::tabular::SubjectId]> =
        if first_set_plans().any(|outfmt| outfmt.is_tabular()) {
            match (listed_titles.as_ref(), x_meta) {
                // The records' ids are one table for all the set's results too (`parsed_ids_of`).
                (None, _) if !records_parsed.is_empty() => {
                    let set = subject_source
                        .fasta()
                        .expect("a call with parsed records has a subject set");
                    let ids =
                        parsed_ids_of(set, args.show_gis, records_parsed, args.program_name())?;
                    set_accessions = ids.accessions;
                    ids.ids.into()
                }
                (Some(titles), _) => {
                    let (ids, accessions) = titles.tabular_subject_ids(
                        &hit_lists,
                        first_set_plans()
                            .any(|outfmt| outfmt.is_tabular() && outfmt.reads_subjects()),
                        &prefetched.scoped_records,
                    )?;
                    subject_accessions = accessions;
                    ids.into()
                }
                // EXPERIMENT (LOSAT_X_BPQBLOCK): the block search's ids made once for all
                // blocks (`x_subject_meta`), `tabular_subject_ids` of the same records.
                (None, Some(meta)) => meta.shown().into(),
                // The set's ids are one table for all its results and queries (`CodedOnce`).
                (None, None) => match subject_source.fasta() {
                    Some(set) => set.tabular_ids(tabular_subject_ids).into(),
                    None => Vec::new().into(),
                },
            }
        } else {
            Vec::new().into()
        };
    if let Some(titles) = listed_titles.as_mut() {
        SetWrites::tabular_ids(
            &mut set_writes,
            (&prefetched, &set_readers[1..]),
            titles,
            format_plans,
            in_set,
        )?;
    }
    let titles = listed_titles.map(database::ListedTitles::held);
    let utf8 = reads.into_held();
    let hit_lists = HitLists::of(hit_lists, shared.empty_hits.as_ref());
    let searched = SearchedCall {
        shared,
        subject,
        x_meta,
        phi_call: phi_call.map(Box::new),
        hit_lists,
        listed_subjects: listed_subjects.map(Box::new),
        titles: titles.map(Box::new),
        utf8,
        own_finds,
    };
    let prefetched = CallPrefetch {
        engine_counts,
        uncut: uncut.map(Box::new),
        held: report_prep::Sparse::of(held),
        psi_found_before: psi_found_before.map(Box::new),
        psiblast_pssms: psiblast_pssms.map(Box::new),
        labels,
        pairwise_hits,
        psiblast_hits_found: psiblast_hits_found.map(report_prep::Blanks::of),
        output_format_start,
        query_warning_lines: report_prep::Blanks::of(query_warning_lines),
        results_written,
        prefetched,
        subject_start_exception: subject_start_exception.map(Box::new),
        subject_seen: subject_seen.and_then(|(seen, first)| seen.kept_from(first)),
        subject_ids,
        set_accessions,
        set_of_format: report_prep::Blanks::of(set_of_format),
        extras: report_prep::Sparse::of(CallExtras {
            observed_messages,
            subject_kept,
            kept,
            phi_messages,
            phi_result_warnings,
            subject_accessions,
            set_writes,
        }),
    };
    Ok(Some((searched, prefetched)))
}

/// The library's records name a database's sequences through this event.
///
/// No NCBI counterpart: it is LOSAT's own event to its library's observer.
fn report_database_subjects(
    titles: Option<&database::ListedTitles<'_>>,
    database: Option<&database::BlastpDatabase>,
    outputs: &mut ReportOutputs<'_>,
) -> Result<()> {
    if let (Some(titles), Some(database), true, Some(observer)) = (
        titles,
        database,
        outputs.hits.is_some(),
        outputs.observer.as_deref_mut(),
    ) {
        observer.database_subjects(
            titles.library_subjects(database)?,
            database.seqdb().is_restricted(),
        );
    }
    Ok(())
}

/// The caller's values of each subject of the call's final hits (`FormatObserver::subject_scores`),
/// when it wants them: a table per query of `hits.0`, as the reports print them, or in psiblast's
/// PHI-BLAST round a table per pattern occurrence, `hits.1` holding the result of each HSP (its
/// reported query and pattern occurrence, `report::phi_round`). `queries`: the queries' searched lengths, their placements and scopes,
/// which give the length of each query's `Length=` line; `table`: the report's sort and the
/// subjects with parsed Seq-ids.
fn post_subject_scores(
    observer: &mut (dyn FormatObserver + Send),
    hits: (
        &[PairwiseHit],
        Option<&[crate::api::local_blast::PhiOccurrence]>,
    ),
    queries: (&[usize], &BlastpRanges<'_>, &BlastpReports<'_>),
    table: (
        crate::report::hit_sort::ReportSort,
        &[Option<Arc<crate::report::db_subject::ParsedSubject>>],
    ),
) {
    use crate::report::subject_scores::{RowReads, SubjectScores, TableReport};
    if !observer.wants_subject_scores() {
        return;
    }
    let ((pairwise_hits, occurrences), (query_lengths, ranges, reports)) = (hits, queries);
    let placements = &ranges.query_input.placements;
    let records: Vec<usize> = query_lengths
        .iter()
        .enumerate()
        .map(|(q_idx, &length)| placements.length(q_idx, length))
        .collect();
    let lengths = crate::blastinput::query_batch::shown_lengths(reports.query_scopes, &records);
    let report = TableReport {
        sort: table.0,
        tblastx: false,
        reads: RowReads::All,
        parsed: table.1,
    };
    let length = |q_idx: usize| lengths[q_idx];
    observer.subject_scores(match occurrences {
        Some(occurrences) => {
            SubjectScores::of_occurrences(pairwise_hits, occurrences, &report, length)
        }
        None => SubjectScores::of_hits(pairwise_hits, &report, length),
    });
}

/// The pairs of the call's queries (`query_records`, by the hits' query index) and `-subject`'s
/// records whose Seq-aligns `-subject_loc`'s remap keeps at the searched coordinates
/// (`serial::seqalign::subject_remap_kept_pairs`, line WUX item D-59-3), for their shifts: empty
/// for a database search and without a subject interval that starts past its record's first
/// letter (the cold paths ask the rule of the pair they flag at any start, D-59-11).
fn subject_kept_of(
    query_records: &[FastaRecord],
    subject_records: &[FastaRecord],
    ranges: &BlastpRanges<'_>,
) -> seq_range::KeptSearched {
    crate::report::serial::seqalign::subject_remap_kept_pairs(
        query_records,
        subject_records,
        ranges.subject_placements,
    )
}

/// A call's reports (`run_call`), from what its search and its prefetch made (`SearchedCall`,
/// `CallPrefetch`): each requested format, then the PSSM files of psiblast's one round.
#[allow(clippy::too_many_arguments)]
fn report_call(
    searched: SearchedCall<'_>,
    prefetched: CallPrefetch<'_>,
    query_records: &[FastaRecord],
    subject_source: BlastpSubjectSource<'_>,
    outputs: &mut ReportOutputs<'_>,
    blastp_parallel_pool: &crate::utils::threading::SearchPool<'_>,
    ranges: &BlastpRanges<'_>,
    reports: &BlastpReports<'_>,
) -> Result<()> {
    let later_search = outputs.later_search();
    let database = subject_source.database();
    let SearchedCall {
        shared,
        subject,
        phi_call,
        hit_lists,
        listed_subjects,
        titles,
        utf8,
        ..
    } = searched;
    let phi_call = phi_call.map(|phi| *phi);
    let listed_subjects = listed_subjects.map(|listed| *listed);
    let titles = titles.map(|held| *held);
    let CallShared {
        args,
        requested_formats,
        query_ids,
        query_titles,
        query_lengths,
        query_frames,
        gapped_params,
        contexts,
        query_batches,
        query_valid,
        query_batch_skipped,
        gapped_gumbel,
        rps_units,
        search_spaces,
        exact_search_spaces,
        rps_gapped_k,
        rps_multi_volume,
        timing,
        kappa_range_counters_enabled,
        t_total,
        ..
    } = &*shared;
    let (gapped_params, gapped_gumbel, rps_units) = (*gapped_params, *gapped_gumbel, *rps_units);
    let (rps_multi_volume, kappa_range_counters_enabled, t_total) =
        (*rps_multi_volume, *kappa_range_counters_enabled, *t_total);
    let CallPrefetch {
        engine_counts,
        uncut,
        held,
        psi_found_before,
        psiblast_pssms,
        labels,
        pairwise_hits,
        psiblast_hits_found,
        output_format_start,
        query_warning_lines,
        results_written,
        mut prefetched,
        subject_start_exception,
        subject_seen,
        subject_ids,
        set_accessions,
        set_of_format,
        extras,
    } = prefetched;
    let psiblast_hits_found = psiblast_hits_found.map(report_prep::Blanks::into_vec);
    let CallExtras {
        observed_messages,
        subject_kept,
        kept,
        phi_messages,
        phi_result_warnings,
        subject_accessions,
        mut set_writes,
    } = extras.into_value();
    let subject_accessions: &[Option<[Arc<[u8]>; 2]>] = match set_accessions.is_empty() {
        true => &subject_accessions,
        false => set_accessions,
    };
    // The warning lines are written below, which add the lines of a later record set's.
    let mut query_warning_lines = query_warning_lines.into_vec();
    let set_of_format = set_of_format.into_vec();
    let (uncut, psi_found_before, mut psiblast_pssms) = (
        uncut.map(|boxed| *boxed),
        psi_found_before.map(|boxed| *boxed),
        psiblast_pssms.map(|boxed| *boxed),
    );
    let (subject_start_exception, subject_seen) = (
        subject_start_exception.map(|boxed| *boxed),
        subject_seen.map(|boxed| *boxed),
    );
    let ranges = &BlastpRanges {
        subject_kept: &subject_kept,
        ..*ranges
    };
    let query_frames: &[Vec<QueryFrame>] = query_frames;
    let subjects: &[EncodedProtein] = match listed_subjects.as_ref() {
        Some(listed) => &listed.encoded,
        None => shared.subjects_of(subject),
    };
    // The listed titles of each record set after the first (`SetWrites`): the call's, with the
    // set's places.
    let set_titles: Vec<Option<database::ListedTitles<'_>>> = set_writes
        .iter_mut()
        .map(
            |set| match (titles.as_ref(), listed_subjects.as_ref(), database) {
                (Some(held), Some(listed), Some(database)) => Some(
                    held.with_parsed(std::mem::take(&mut set.parsed))
                        .listed(listed, database),
                ),
                _ => None,
            },
        )
        .collect();
    let listed_titles = match (titles, listed_subjects.as_ref(), database) {
        (Some(held), Some(listed), Some(database)) => Some(held.listed(listed, database)),
        _ => None,
    };
    let reads = database::CallTitles::held_again(database, query_batches, utf8);
    let (subject_records, subject_titles, shown_subjects) = report_prep::shown_of(
        listed_titles.as_ref().map(|titles| &titles.shown),
        subjects,
        subject_source,
    );
    let report_contexts: &[QueryContext] = shared.report_contexts(query_records);
    let x_rows_pool = crate::report::x_pairwise_par::pool(blastp_parallel_pool);
    let filtered_empty = database.is_some_and(|database| database.filtered_empty());
    let no_alignment_set = no_alignment_sets(query_batch_skipped, rps_multi_volume);
    let format_plans: &[BlastpReport] = requested_formats;
    let row_inputs = RowBuildInputs::of(
        &held,
        (ranges, report_contexts, subjects),
        (query_records, args, phi_call.as_ref()),
        shown_subjects,
        x_rows_pool,
    );
    // PHI-BLAST's occurrence lists, with the call's engine counts (`EngineCounts::of_call`).
    let rows_of_lists = |lists: &[Option<BlastpHitList>], first: usize| {
        row_inputs.build(lists, first, &engine_counts)
    };
    let rows_of =
        |window: std::ops::Range<usize>| row_inputs.rows(&hit_lists, window, &engine_counts);
    let phi_reports = report_write::PhiPairwise::of(
        phi_call.as_ref(),
        &rows_of_lists,
        (phi_messages.as_deref(), phi_result_warnings.as_deref()),
    );
    // The same of each record set after the first (`SetWrites`), with its letters, lists and
    // counts.
    let set_row_inputs: Vec<RowBuildInputs<'_>> = set_writes
        .iter()
        .map(|set| {
            RowBuildInputs::of(
                &set.held,
                (ranges, report_contexts, subjects),
                (query_records, args, phi_call.as_ref()),
                shown_subjects,
                x_rows_pool,
            )
        })
        .collect();
    let set_rows_of_lists: Vec<_> = set_writes
        .iter()
        .zip(&set_row_inputs)
        .map(|(set, inputs)| {
            move |lists: &[Option<BlastpHitList>], first: usize| {
                inputs.build(lists, first, &set.engine_counts)
            }
        })
        .collect();
    let set_rows_of: Vec<_> = set_writes
        .iter()
        .zip(&set_row_inputs)
        .map(|(set, inputs)| {
            move |window: std::ops::Range<usize>| {
                inputs.rows(&set.hit_lists, window, &set.engine_counts)
            }
        })
        .collect();
    let set_phi_reports: Vec<_> = set_rows_of_lists
        .iter()
        .map(|rows_of_lists| {
            report_write::PhiPairwise::of(
                phi_call.as_ref(),
                rows_of_lists,
                (phi_messages.as_deref(), phi_result_warnings.as_deref()),
            )
        })
        .collect();
    // The `stitle` text of the custom tabular reports by subject: the stored titles of a
    // database (the first definition line's of a sequence with parsed Seq-ids); none for the
    // records of a subject set, which have no BLAST definition line (`N/A`).
    // EXPERIMENT (LOSAT_X_BPLISTEDLEAN): the titles that outfmt 0 borrows too.
    let subject_stitles: std::borrow::Cow<'_, [Arc<[u8]>]> = match listed_titles.as_ref() {
        Some(titles)
            if format_plans
                .iter()
                .any(|outfmt| matches!(outfmt, BlastpReport::CustomTabular(_))) =>
        {
            match &titles.shown {
                database::ListedShown::Lean(titles) => std::borrow::Cow::Borrowed(&titles[..]),
                database::ListedShown::Records(_) => titles.stitles().into(),
            }
        }
        _ => Vec::new().into(),
    };
    // `-db_soft_mask` and `-db_hard_mask`: the `Masked using:` lines of each name.
    let pairwise_database =
        database.map(|database| database.pairwise_database_masked(args.db_mask_resolved.as_ref()));
    // The reported database sequences with parsed Seq-ids by rank (empty without them).
    let records_parsed = set_parsed(subject_source, args, listed_titles.is_some());
    let listed_parsed: &[Option<Arc<crate::report::db_subject::ParsedSubject>>] = listed_titles
        .as_ref()
        .map_or(records_parsed, |titles| &titles.parsed);
    // The sources from which NCBI makes the empty stored titles of the others, by rank (empty
    // without them; `report::pairwise::stored_source`).
    let listed_sources: &[crate::report::defline::SourceTaxname] = listed_titles
        .as_ref()
        .map_or(&[][..], |titles| &titles.sources);
    // Each requested format prints the same final result without searching again.
    let mut output_result: Result<()> = Ok(());
    // The statistics of each query: what the XML reports print and what the observer receives
    // (`query_xml_stats`).
    let query_stats = || {
        query_xml_stats(
            args,
            gapped_params,
            contexts,
            query_valid,
            search_spaces,
            exact_search_spaces,
            rps_gapped_k.as_deref(),
            query_records.len(),
        )
    };
    // Where the run's XML formats fail for the matrix name (`blastp_xml_failing_query`).
    let scopes = reports.query_scopes.map(|scopes| scopes.run());
    let xml_matrix_failure = blastp_xml_failing_query(args, outputs, database.is_some(), scopes);
    // The archive lists the records as the run does (`BlastpReports::archive_listing`), or as
    // the call does where the run has no listing (whose outputs say whether one writes it).
    let own_listing;
    let subject_listing = match reports.archive_listing() {
        Some(listing) => listing,
        None => {
            own_listing = crate::report::db_subject::ArchiveListing::of_run(
                subject_records.iter().map(FastaRecord::believed),
                database.is_none() && outputs.writes_archive(),
                crate::report::db_subject::ArchiveQueries::Unknown,
            );
            &own_listing
        }
    };
    if let Some(observer) = outputs.observer.as_deref_mut() {
        for (q_idx, stats) in query_stats().into_iter().enumerate() {
            observer.query_stats(q_idx, stats);
        }
        // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_results.cpp:257-293
        // The messages of each query's result: none where the search of the call's first batch
        // throws (`subject_start_exception`), which has no result.
        if subject_start_exception.is_none() {
            report_prep::hand_over_messages(
                (query_records.len(), &observed_messages),
                phi_messages.as_deref(),
                observer,
            );
        }
    }
    let rps_request_spaces = rps_request_spaces(
        query_batches.iter().map(|batch| batch.searched.start),
        rps_units,
        args,
        contexts,
        &gapped_params,
    )?;
    let first_contexts = FirstContexts {
        contexts,
        query_valid,
        searchsp: args.searchsp,
        exact_search_spaces,
        search_spaces,
        request_spaces: rps_request_spaces.as_deref(),
        rps_gapped_k: rps_gapped_k.as_deref(),
        gapped_params,
        ungapped: args.ungapped,
    };
    let first_context = |first: usize| first_contexts.first_context(first);
    // The queries of the call's batches, as the archive and the search strategy take them.
    let batch_spans = || -> Vec<std::ops::Range<usize>> {
        query_batches
            .iter()
            .map(|batch| batch.searched.clone())
            .collect()
    };
    // (`masks` and `spans` are each format's; the records' listing is `subject_listing`.)
    let call_batches = super::archive::CallBatches {
        queries: query_records,
        query_placements: &ranges.query_input.placements,
        subjects: subject_source.fasta(),
        subject_listing,
        found: archive_found(args, reports, ranges),
        masks: &[],
        lcase_masking: args.lcase_masking,
        unsearched: query_batch_skipped,
        spans: &[],
    };
    // The batch whose search throws `subject_start_exception` (a batch after the call's first
    // already returned in `prefetch_call`; the call's first stops here after the prologs).
    let subject_start_batch = subject_start_exception.as_ref().map(|thrown| {
        query_batches
            .iter()
            .find(|batch| batch.searched.contains(&thrown.query))
            .expect("every query is in a batch")
    });
    // The search strategy's requests of the call's batches (`-export_search_strategy`): NCBI has
    // written every one of them before it formats them, so they are written here (`CallRequests`;
    // a matrix name that the XML formats do not know stops them after the batch whose formatting
    // fails where that ends the run, `search_after_formatter`), or up to the batch whose search throws
    // `subject_start_exception`.
    if let Some(call) = reports.call_requests {
        call.end_at(subject_start_batch.map_or(query_records.len(), |batch| batch.searched.end))?;
    }
    // The posts of those requests, for the queries' (`query_posts` below).
    let request_posts = (reports.call_requests)
        .filter(|_| subject_start_batch.is_none())
        .map_or_else(Vec::new, CallRequests::take_posts);
    // Every structured format of the call is XML2 or JSON: none writes the report that a
    // `-subject` document holds back (`blast_xml::write_blastp_xml`).
    let xml_only_xml2 = !format_plans.contains(&BlastpReport::Xml);
    // The lists that this call writes out (`ReportedLists`), taken before the formats' reads
    // borrow the rest of the prefetch.
    let (mut title_posts, other_posts, search_posts, call_posts) = {
        let lists: &mut report_prep::ReportedLists = &mut prefetched.lists;
        (
            std::mem::take(&mut lists.title_posts),
            std::mem::take(&mut lists.other_posts),
            std::mem::take(&mut lists.search_posts),
            std::mem::take(&mut lists.posts),
        )
    };
    // What the reports of the loop over the formats read of the call (`report_write`).
    let mut report_view = report_write::ReportView {
        args,
        reports,
        ranges,
        query_records,
        query_frames,
        query_ids,
        query_titles,
        query_lengths,
        query_valid,
        query_batch_skipped,
        contexts,
        report_contexts,
        gapped_params,
        gapped_gumbel,
        search_spaces,
        exact_search_spaces,
        database,
        listed_subjects: &listed_subjects,
        listed_titles: &listed_titles,
        subject_seen: subject_seen
            .as_ref()
            .map_or_else(Default::default, |(seen, first)| seen.numbered_from(*first)),
        listed_parsed,
        listed_sources,
        pairwise_database: &pairwise_database,
        shown_database: &labels.shown_database,
        subject_input_label: &labels.subject_input_label,
        shown_num_sequences: labels.shown_num_sequences,
        shown_total_letters: labels.shown_total_letters,
        subjects,
        subject_records,
        subject_titles,
        shown_subjects,
        subject_ids: &subject_ids,
        subject_accessions,
        subject_stitles: &subject_stitles,
        hit_lists: &hit_lists,
        hit_loads: prefetched
            .walks
            .of_answer(crate::report::db_subject::FormatAnswers::FIRST),
        rank_reads: prefetched
            .answer_records
            .reads_of(crate::report::db_subject::FormatAnswers::FIRST),
        made_records: &prefetched.made_records,
        held_reads: prefetched.held_reads,
        engine_counts: &engine_counts,
        uncut: uncut.as_ref(),
        held: &held,
        scoped_records: &prefetched.scoped_records,
        pairwise_hits: &pairwise_hits,
        psiblast_hits_found: &psiblast_hits_found,
        psi_found_before: &psi_found_before,
        rps_gapped_k,
        no_alignment_set: &no_alignment_set,
        context: &labels.context,
        call_batches: &call_batches,
        filtered_empty,
        rps_multi_volume,
        xml_matrix_failure,
        xml_only_xml2,
        x_rows_pool,
        blastp_parallel_pool,
        prolog_only: subject_start_exception.is_some(),
    };
    // What each record set's formats read (`SetView`): the call's own of the first set (above),
    // each later set's own (`SetWrites`).
    let sets: Vec<SetView<'_>> = std::iter::once(SetView::of(&report_view))
        .chain(set_writes.iter().zip(&set_titles).map(|(set, titles)| {
            SetView {
                listed_titles: titles,
                listed_parsed: titles
                    .as_ref()
                    .map_or(records_parsed, |titles| &titles.parsed),
                subject_ids: &set.subject_ids,
                subject_accessions: &set.subject_accessions,
                hit_lists: &set.hit_lists,
                engine_counts: &set.engine_counts,
                held: &set.held,
                pairwise_hits: &set.pairwise_hits,
            }
        }))
        .collect();
    let mut format_reads = FormatReads {
        answers: &prefetched.answers,
        walks: &prefetched.walks,
        answer_records: &prefetched.answer_records,
        call_records: (&prefetched.shown_records, &prefetched.scoped_records),
        sets,
        set_of_format: &set_of_format,
        entered_set: 0,
        phi: phi_call.as_ref(),
    };
    // The rows of a range of queries, of each record set.
    let rows_of_set = |set: usize| -> &RowsOf<'_> {
        match set.checked_sub(1) {
            None => &rows_of,
            Some(later) => &set_rows_of[later],
        }
    };
    // The formats mute the archive's handle in turn; their end, or an error that returns before
    // it, drops the posts held for the archive that it did not reach (`SearchFormats`).
    let search_formats = args
        .archive
        .as_ref()
        .map(crate::report::archive::ArchiveHandle::formats);
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1540
    // LOSAT's refusal of the titles that a pairwise report shows comes before the format's first
    // byte (`check_shown_in_pairwise`): of the formats that come first it is made here, so that the
    // first written format (`ReportOutputs::lead`), whose run the diagnostics hold, is known
    // before its PSSM messages, their place and its posts are chosen; of the others in the loop.
    let mut lead_checked = None;
    while let Some(lead) = outputs.lead() {
        let Some(&BlastpReport::Pairwise(pairwise)) = format_plans.get(lead) else {
            break;
        };
        let set = format_reads.enter(&mut report_view, lead);
        let checked = check_shown_in_pairwise(&report_view, pairwise, rows_of_set(set));
        if outputs.formats[lead].refusal.check(checked)? {
            lead_checked = Some(lead);
            break;
        }
    }
    // The warnings are written once, with the first format (`QueryWarnings`).
    // NCBI makes each query's PSSM after the query's report and writes its file then
    // (`psiblast_pssms`): the warnings of its reads and the posts of the file's write
    // (`PssmFiles::take_read_warnings`) come before the next query's warnings, and the last
    // query's after its report, before the epilog (psiblast_app.cpp:304-308, 319-321 and 562,
    // `PrintEpilog`; review 2 of line DBID pssmread, H4), where the first written format's writer
    // puts them (`QueryWarnings::after_last_query`, `BlastpReport::writes_after_last_query`; the
    // others have no epilog, or psiblast refuses them: after the reports).
    let mut pssm_posts_after = crate::report::diag_log::Posts::new();
    // Those posts at the start of each query's posts, before the reader's messages of its batch
    // (`query_posts` below).
    let mut pssm_posts_before: Vec<crate::report::diag_log::Posts> = Vec::new();
    let lead_plan = outputs.lead().and_then(|lead| format_plans.get(lead));
    // The format whose messages these are, where the caller has receivers (`add_pssm_messages`).
    let mut pssm_lead = None;
    if let Some(files) = psiblast_pssms.as_mut() {
        pssm_lead = prefetched.lead_pssm_messages(outputs, files);
        let queries = query_warning_lines.len();
        for (query, posts) in files.take_read_warnings() {
            let before = if query + 1 < queries {
                query + 1
            } else if lead_plan.is_some_and(|outfmt| outfmt.writes_after_last_query()) {
                query_warning_lines.resize(queries + 1, Vec::new());
                queries
            } else {
                pssm_posts_after.append(&posts);
                continue;
            };
            if pssm_posts_before.len() <= before {
                pssm_posts_before.resize(before + 1, crate::report::diag_log::Posts::new());
            }
            pssm_posts_before[before].append(&posts);
        }
    }
    // The posts before each query's report: NCBI's posts of the bytes replaced in the search
    // strategy request of each of the call's batches follow the reader's messages of the batch
    // (after psiblast's warnings of the PSSM reads of the query before), in its first query
    // (`query_warnings::query_posts`). Those of the batch whose search throws follow its reader
    // messages after the formats' prologs (below).
    // The batch prefetch posts of the other answer of `s_PreFetchSeqs`, which only a later
    // format whose batches prefetch by it writes (`LaterLines::Own`'s `by_other`), after the
    // title posts.
    for (answer, batches) in other_posts {
        title_posts.extend(batches.iter().map(|(first, own)| {
            let mut posts = crate::report::diag_log::Posts::new();
            posts.other_answer(answer, own);
            (*first, posts)
        }));
    }
    let mut query_posts = crate::report::query_warnings::query_posts(
        query_warning_lines,
        (request_posts.into_iter()).chain(search_posts).collect(),
        // NCBI's posts of the titles that the batches' Seq-aligns read: the archive's too.
        title_posts,
        call_posts,
        prefetched.archive_prefetches,
        // (A domain section of a run of rounds writes its query's warnings before the posts of its
        // reads, and as the call's one format: an archive saves them.)
        |query| match reports.results_prefetched() {
            true => reports.reader_warnings.get(query).map_or(0, Vec::len),
            false => usize::MAX,
        },
        // The query's result warnings where its lines hold them: the kept text
        // (`report_prep::query_warning_lines`).
        |query| match (results_written, kept.as_deref()) {
            (true, Some(kept)) => kept.get(query).map_or(0, Vec::len),
            _ => 0,
        },
        // The query's result warnings kept for the formats after the first.
        kept.as_deref().unwrap_or_default(),
        reads.header_read(
            args.formatter_app().ncbi_name(),
            prefetched.archive_prefetches,
        ),
        // The search's first request of the database's OIDs, in the call's first searched batch
        // (NCBI does not search a batch of invalid queries only; none where the call searches
        // no batch): NCBI's lines of the alias files' id lists where it builds the OID list there
        // (none after). rpsblast's search asks no OIDs (`ReportedPrefetch::search_posts` instead).
        database
            .filter(|database| database.rps_units().is_none())
            .and_then(|database| {
                crate::algorithm::common::database::first_search_start(
                    database.seqdb(),
                    split_steps::searched_batches(query_batches, query_batch_skipped),
                )
            }),
    );
    for (query, mut posts) in pssm_posts_before.into_iter().enumerate() {
        if let Some(after) = query_posts.get_mut(query).filter(|_| !posts.is_empty()) {
            posts.append(after);
            *after = posts;
        }
    }
    // The throw answer of a format whose batches prefetch by the other answer.
    let by_other_of = |format: usize| {
        let answer = prefetched.answers.answer_of(format);
        (prefetched.answers.answers()[answer].by_other).then_some(answer)
    };
    let lead_posts = outputs.lead_posts(&query_posts, by_other_of);
    let observer = &mut outputs.observer;
    let mut warning_lines: Option<&[crate::report::diag_log::Posts]> = Some(&lead_posts);
    for (format_index, (format, &outfmt)) in outputs
        .formats
        .iter_mut()
        .zip(format_plans.iter())
        .enumerate()
    {
        // A format that failed alone writes nothing more; the next takes the warnings.
        if format.refusal.refused() {
            continue;
        }
        let set = format_reads.enter(&mut report_view, format_index);
        let rows_of = rows_of_set(set);
        let phi_reports = match set.checked_sub(1) {
            None => phi_reports,
            Some(later) => set_phi_reports[later],
        };
        // NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:360-362,492-496
        // deltablast's round 1 writes one archive for the whole query batch in
        // `psi_round::search_delta_batch`, not one per query or subject call
        // (`report_write::delta_batch_archive`); with one round, `-show_domain_hits` skips domain
        // results for `-outfmt 11` (`section_in_archive`).
        if outfmt == BlastpReport::Archive
            && (args.domain_formatter.is_some() || report_write::delta_batch_archive(args, reports))
        {
            continue;
        }
        // NCBI makes the titles of the subjects that the pairwise report shows, those with hits
        // (blast_format.cpp:1540); LOSAT rejects the titles that it does not write as NCBI
        // (`check_shown_subject_titles`), before the report's first byte and before the format
        // takes the warnings that the formats share, so that a format that fails alone
        // (`FormatRefusal::check`) leaves them to the next. The shown subjects are those of the
        // final lists (the rows' subjects).
        if let BlastpReport::Pairwise(pairwise) = outfmt {
            if lead_checked.take_if(|lead| *lead == format_index).is_none() {
                let checked = check_shown_in_pairwise(&report_view, pairwise, rows_of);
                if !format.refusal.check(checked)? {
                    continue;
                }
            }
        }
        // The warnings that a format other than the archive writes are not the archive's
        // messages (a call with several formats, `run_local`), except the posts of its queries
        // that the first format writes and a run of the archive alone writes too, which the
        // archive saves where it reaches each query (`ArchiveHandle::at_query`).
        if let Some(handle) = args.archive.as_ref() {
            handle.set_format(
                format_index,
                outfmt == BlastpReport::Archive || args.section_in_archive(),
            );
        }
        let mut probe = observer
            .as_deref_mut()
            .map(|observer| FormatProbe::new(observer, format_index));
        // The caller's receiver of the side files of outfmt 13 and 14, if it gives one.
        let side_sink = format.sink.side_files().cloned();
        // The taxonomy database's messages of XML2 and JSON, and of the organism report's
        // lookups, go to the format's standard error at every format (`stderr`: the diagnostics,
        // or a later format's receiver, or nowhere where the caller gives none), and the archive
        // saves the warnings of its batches' queries; so do the Seq-annots' posts of the bytes that
        // NCBI's stream replaces (`seqalign::write_query_to`). What each format's reports write to
        // standard error also goes to the caller's receiver of the format
        // (`ReportOutputs::later_warnings`, `local_blast::later_receivers`).
        // The first format's writer also writes the texts of the subjects that the reports
        // read one by one (`ReportedPrefetch::subject_reads`).
        let first_lines = warning_lines.take();
        let receivers = format.later_receivers(
            &mut outputs.later_warnings,
            format_index,
            later_search,
            first_lines.is_some(),
        );
        // On while the first format writes the search's posts before a query's report, which
        // its receiver's copy leaves out (`LaterReceivers::stderr`).
        let shared_posts = std::cell::Cell::new(false);
        let received = receivers.received();
        // A later format whose batches prefetch by the other answer of NCBI's `s_PreFetchSeqs`
        // writes its throw answer's reads' texts (`ReportedPrefetch::other_posts`), not the
        // first's.
        let by_other = by_other_of(format_index);
        let (mut stderr, later_lines, diagnostics) = receivers.stderr(
            &mut *outputs.diagnostics,
            (outfmt == BlastpReport::Archive, by_other),
            &shared_posts,
            args.archive.as_ref(),
        );
        let mut warnings = (first_lines.is_some()
            || received
            || !prefetched.title_decodes.is_empty()
            || crate::report::query_warnings::report_posts(
                format.report_format(),
                args.html.is_some(),
            )
            || matches!(
                outfmt,
                BlastpReport::CustomTabular(spec)
                    if spec.kind == crate::report::tabular::TabularKind::TaxReport
            ))
        .then(|| {
            let warnings = crate::report::query_warnings::QueryWarnings::of_posts(
                first_lines.unwrap_or(&[]),
                args.archive.as_ref(),
                &mut stderr,
            )
            .with_later_lines(&query_posts, later_lines)
            .with_shared_posts(&shared_posts)
            .for_report(format_index)
            .with_html_posts(
                outputs
                    .html_posts
                    .as_deref_mut()
                    .map(|posts| posts as &mut dyn std::io::Write)
                    .or(diagnostics),
            )
            .with_title_decodes(Some(&prefetched.title_decodes));
            let of = (first_lines.is_some(), by_other);
            let warnings = warnings.with_reads_of_first(prefetched.subject_reads.queries(), of);
            match of {
                (true, None) => warnings.with_held_arrivals(&prefetched.held_arrivals),
                _ => warnings,
            }
        });
        let format_result = write_format_report(
            &report_view,
            outfmt,
            phi_reports,
            format,
            (&mut warnings, &mut probe, &side_sink),
            (&first_context, &batch_spans, &query_stats, &rows_of),
            format_index,
        );
        // An error of the format's report fails the call, or this format alone (`FormatRefusal`):
        // the formats after it are written then.
        if let Err(error) = format.refusal.check(format_result) {
            output_result = Err(error);
            break;
        }
        // The archive after a first format that stopped alone has the posts of every query.
        if let (true, Some(warnings)) = (format.refusal.refused(), warnings.as_mut()) {
            warnings.hold_unreached()?;
        }
        // The archive that failed alone ended its own run here (`ArchiveHandle::end_run`).
        if let (BlastpReport::Archive, true, Some(handle)) =
            (outfmt, format.refusal.refused(), args.archive.as_ref())
        {
            handle.end_run();
        }
    }
    // A call whose formats have all failed alone, here or before, ends here, as each format's run
    // alone ended with its refusal (`ReportOutputs::end_if_all_failed`; line RG item X7-2h,
    // review RV2H-1 A3): none of the call's later writes is made (the reader messages and
    // request posts of a batch whose search throws, the PSSM saves and files, the search strategy
    // request of the batch after the call, `CallRequests::release`).
    if output_result.is_ok() {
        output_result = outputs.end_if_all_failed();
    }
    if let Some(formats) = search_formats {
        formats.end();
    }
    if let Some(timing) = timing.as_ref() {
        BlastpTiming::record_call(
            &timing.output_format_ns,
            &timing.output_format_calls,
            output_format_start,
        );
    }
    // Diagnostic (LOSAT_TIMING): the same interval for the common line (utils/xtiming.rs): the
    // formatting and writing of every report, after the search. No NCBI counterpart.
    crate::utils::xtiming::add(crate::utils::xtiming::Phase::Output, output_format_start);
    // NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:257-276
    // NCBI read the batch (its reader messages) and wrote its search strategy request (NCBI's
    // posts of the bytes replaced in it, `write_request_posts`) before the search that throws.
    if let (Some(thrown), Some(batch)) = (subject_start_exception, subject_start_batch) {
        output_result = output_result
            .and_then(|()| {
                if let Some(messages) = reports.reader_warnings.get(batch.searched.start) {
                    outputs.diagnostics.write_all(messages)?;
                }
                write_request_posts(args, &mut *outputs.diagnostics)
            })
            .and(Err(
                crate::cli::NativeError::exception(&thrown.exception).into()
            ));
    }
    // NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:319-321
    // NCBI saves each query's PSSM file after its report, before the next query's search, where
    // the posts that follow the report save it (`PssmFiles`: the saves among the posts); with the
    // last query's PSSM save where no format writes an epilog (`pssm_posts_after`). A load that
    // ends the run (NCBI's exception at a report, or at a held report's arrival or the epilog,
    // `HitLoads::run_ended`) leaves the files of the queries that the run passed, the only ones
    // saved (`psiblast_pssms`), as the rounds write each query's file at once
    // (`psi_round::write_round_pssm`); any other error ends the run before the last query's save.
    let ended_by_load = output_result.as_ref().is_err_and(|error| {
        prefetched.walks.iter().any(|walk| walk.run_ended())
            && error.is::<crate::cli::NativeError>()
    });
    if output_result.is_ok() || ended_by_load {
        if psiblast_pssms.is_some() {
            prefetched.add_pssm_messages(outputs, pssm_lead);
        }
        pssm_posts_after.write(&mut *outputs.diagnostics, args.archive.as_ref())?;
    }
    output_result?;
    // A save that failed where NCBI's run goes on ends the run here, after its reports and posts
    // (`PssmFiles::end`: `BLAST failed to write output`, exit status 6); the exception of a load
    // that ends the run comes in its place, as a PSSM's stop does (`PssmFiles::stopped`).
    if let Some(files) = psiblast_pssms.as_ref() {
        files.end()?;
    }

    if let Some(timing) = timing.as_ref() {
        print_blastp_timing(timing, t_total);
    }
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1633-1705
    if kappa_range_counters_enabled {
        print_blastp_kappa_range_counters();
    }

    Ok(())
}

/// NCBI's error of a query batch whose score block posts `errors` for each query, the matrix of an
/// RPS database's `.aux` (`rps_hooks::rps_search`, `RpsVolumeError::ScoreBlock`: rpsblast's batch and
/// deltablast's domain search): the errors of each query, then the messages of its reader, as NCBI's
/// `TSearchMessages::ToString` writes them: the O warning of a protein query and `Sequence contains no data` of a record without letters (`query_messages`), or the
/// failure of a query's read past its earlier record (`scopes`' repeat of the record's place in
/// the call: `start` is that of `records`' first).
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/api/setup_factory.cpp:158-182 (cited at
/// `blastx::query_setup::score_block_message`)
fn score_block_message(
    errors: &[Vec<u8>],
    records: &[FastaRecord],
    scopes: Option<crate::blastinput::query_batch::QueryScopesFrom<'_>>,
    start: usize,
) -> Vec<u8> {
    crate::algorithm::common::unknown_matrix::score_block_message_of(
        errors,
        set_up_messages(records, scopes, start),
    )
}

/// The messages that each query of the batch `records` has from its set-up, beside the error of
/// the batch's score block (`score_block_message`).
fn set_up_messages<'a>(
    records: &'a [FastaRecord],
    scopes: Option<crate::blastinput::query_batch::QueryScopesFrom<'a>>,
    start: usize,
) -> impl Iterator<Item = Vec<String>> + 'a {
    use crate::report::query_warnings::{messages_of, QueryRead};
    records.iter().enumerate().map(move |(query, record)| {
        messages_of(
            record.seq(),
            QueryRead::Protein,
            scopes.and_then(|scopes| scopes.repeat(start + query)),
            true,
            None,
            false,
        )
    })
}

// NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_gapalign.h:53-54
/// The refusal of an ungapped search of a subject longer than `MAX_DBSEQ_LEN` (`what` names it):
/// NCBI searches it in overlapping parts and merges their HSP lists (`Blast_HSPListsMerge`,
/// blast_engine.c:578-584), which `-ungapped` does not port (BLASTX refuses the same subject,
/// `blastx::database::too_long`).
fn too_long_subject_refusal(what: &str, length: usize) -> anyhow::Error {
    anyhow::anyhow!(
        "{what} has {length} residues; a subject longer than {} residues, which NCBI BLAST+ searches in overlapping parts, is not supported by LOSAT's BLASTP",
        crate::core::subject_split::MAX_DBSEQ_LEN
    )
}

/// Dispatches a single requested BLASTP/PSIBLAST/RPSBLAST report format (`run_call`).
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:690-874
#[allow(clippy::type_complexity)]
fn write_format_report(
    report_view: &report_write::ReportView<'_>,
    outfmt: BlastpReport,
    phi_reports: Option<report_write::PhiPairwise<'_>>,
    format: &mut crate::api::local_blast::FormatOutput<'_>,
    (warnings, probe, side_sink): (
        &mut Option<crate::report::query_warnings::QueryWarnings<'_>>,
        &mut Option<crate::api::local_blast::FormatProbe<'_>>,
        &Option<crate::report::blast_xml2::SideFileSink>,
    ),
    (first_context, batch_spans, query_stats, rows_of): (
        &impl Fn(usize) -> super::archive::FirstContext,
        &impl Fn() -> Vec<std::ops::Range<usize>>,
        &impl Fn() -> Vec<crate::report::blast_xml::XmlStats>,
        &impl Fn(std::ops::Range<usize>) -> Result<Vec<PairwiseHit>>,
    ),
    format_index: usize,
) -> Result<()> {
    match outfmt {
        _ if report_view.prolog_only => empty_alignments::write_exception_prolog(
            report_view,
            outfmt,
            format,
            warnings,
            probe,
            rows_of,
        ),
        // psiblast `-phi_pattern` (item PS8a): PHI-BLAST's reports.
        _ if phi_reports.is_some() => report_write::write_phi_report(
            report_view,
            (outfmt, format_index),
            phi_reports.expect("a PHI-BLAST call"),
            format,
            (warnings, probe, side_sink),
            query_stats,
            rows_of,
        ),
        BlastpReport::Seqalign(serial) => {
            report_write::write_seqalign(report_view, serial, format, warnings)
        }
        BlastpReport::Archive => {
            report_write::write_archive(report_view, format, warnings, first_context, batch_spans)
        }
        BlastpReport::Xml | BlastpReport::Xml2(_) => report_write::write_xml(
            report_view,
            (outfmt, format_index),
            format,
            warnings,
            side_sink,
            query_stats,
            rows_of,
        ),
        BlastpReport::Pairwise(view) => {
            report_write::write_pairwise(report_view, view, format, warnings, probe, rows_of, None)
        }
        BlastpReport::CustomTabular(spec) => report_write::write_custom_tabular(
            report_view,
            spec,
            format,
            warnings,
            probe,
            rows_of,
            None,
        ),
        BlastpReport::Text(
            outfmt @ (OutputFormat::Tabular | OutputFormat::TabularWithComments),
        ) => report_write::write_text(report_view, outfmt, format, warnings, probe),
        // Outfmt 0 is `BlastpReport::Pairwise` (`requested_formats`).
        BlastpReport::Text(OutputFormat::Pairwise) => Err(anyhow::anyhow!(
            "LOSAT internal error: outfmt 0 as a BLASTP tabular report"
        )),
    }
}

/// Starts PHI-BLAST's call (`phi_hooks::phi_call`), routing any setup error through
/// `phi_setup_error`.
#[allow(clippy::too_many_arguments)]
fn start_phi_call(
    call_in: &call_setup::CallSetup<'_, '_>,
    query_frames: &[Vec<QueryFrame>],
    subject_source: BlastpSubjectSource<'_>,
    subject_label: &str,
    outputs: &mut ReportOutputs<'_>,
    query_batches: &[seq_range::RangedBatch],
    query_batch_skipped: &[bool],
    db_length: i64,
    db_num_seqs: i64,
) -> Result<Option<phi_hooks::PhiCall>> {
    phi_hooks::phi_call(
        call_in.args,
        query_frames,
        query_batches,
        db_length,
        db_num_seqs,
        |query, text| {
            phi_setup_error(
                call_in.args,
                call_in.query_records,
                subject_source,
                subject_label,
                outputs,
                call_in.blastp_parallel_pool,
                call_in.ranges,
                call_in.reports,
                query_batches,
                query_batch_skipped,
                query,
                text,
            )
        },
    )
}

/// Shifts final hit coordinates into record coordinates (`shift_hsp_to_records`) and, for
/// PHI-BLAST, splits each query's final hit list by pattern occurrence (`PHIBlast_HSPResultsSplit`)
/// and remaps any `-subject` HSP whose Seq-align runs past the searched subject's length
/// (`s_RemapToSubjectLoc`).
// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:973-986
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1970-1973
// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_seqalign.cpp:1630-1639
#[allow(clippy::too_many_arguments)]
fn shift_and_split_hit_lists(
    hit_lists: &mut [Option<BlastpHitList>],
    ranges: &BlastpRanges<'_>,
    phi_call: Option<&mut phi_hooks::PhiCall>,
    is_subject_input: bool,
    query_records: &[FastaRecord],
    args: &ResolvedBlastpArgs,
    shown_subjects: ShownSubjects<'_>,
    subjects: &[EncodedProtein],
) {
    let shift = |lists: &mut [Option<BlastpHitList>]| {
        for hit_list in lists.iter_mut().flatten() {
            for hsp_list in &mut hit_list.hsplist_array {
                for hsp in &mut hsp_list.hsps {
                    shift_hsp_to_records(hsp, ranges);
                }
            }
        }
    };
    if let Some(phi) = phi_call {
        phi.split_occurrences(hit_lists);
        if is_subject_input {
            phi.remap_subject_past_end(query_records, args, shown_subjects, subjects);
        }
        for occ_lists in phi.occurrences_mut().0 {
            shift(occ_lists);
        }
    }
    shift(hit_lists);
}

/// Shared inputs for rendering pairwise alignment rows (`PairwiseHit`) from final hit lists: the
/// one producer of the rows of a call's phases (`prefetch_call`'s refusals and up-front rows,
/// `report_call`'s reports), each of which builds it from the call's state. The letters of the
/// holders whose records the reports write for subjects (`held`, line DBID hr-2) are known after
/// the reports' checks, which also recount those subjects' HSPs: the rows read the counts
/// (`engine_counts`) as each phase passes them.
struct RowBuildInputs<'a> {
    held: &'a report_prep::HeldLetters,
    ranges: &'a BlastpRanges<'a>,
    report_contexts: &'a [QueryContext],
    subjects: &'a [EncodedProtein],
    matrix: ScoringMatrix,
    is_phi: bool,
    shown_queries: ShownQueries<'a>,
    shown_subjects: ShownSubjects<'a>,
    x_rows_pool: Option<&'a crate::utils::threading::SearchPool<'a>>,
}

impl<'a> RowBuildInputs<'a> {
    /// The inputs of the rows with the holders' letters `held` (none before the reports' checks),
    /// the call's ranges, report contexts and subjects' letters, the queries `query_records` of the
    /// run `args` and of its PHI-BLAST call `phi` (`ShownQueries::of`), and the rows' matrix
    /// (`ResolvedBlastpArgs::shown_matrix`): each phase's (`prefetch_call` before and after the
    /// holders' recount, `report_call`).
    fn of(
        held: &'a report_prep::HeldLetters,
        (ranges, report_contexts, subjects): (
            &'a BlastpRanges<'a>,
            &'a [QueryContext],
            &'a [EncodedProtein],
        ),
        (query_records, args, phi): (
            &'a [FastaRecord],
            &'a ResolvedBlastpArgs,
            Option<&'a phi_hooks::PhiCall>,
        ),
        shown_subjects: ShownSubjects<'a>,
        x_rows_pool: Option<&'a crate::utils::threading::SearchPool<'a>>,
    ) -> Self {
        Self {
            held,
            ranges,
            report_contexts,
            subjects,
            matrix: args.shown_matrix(),
            is_phi: phi.is_some(),
            shown_queries: ShownQueries::of(query_records, args, phi),
            shown_subjects,
            x_rows_pool,
        }
    }

    /// The rows of the queries `window` of `hit_lists` (`build`), the window cut to the lists.
    fn rows(
        &self,
        hit_lists: &[Option<BlastpHitList>],
        window: std::ops::Range<usize>,
        engine_counts: &super::seqalign::EngineCounts,
    ) -> Result<Vec<PairwiseHit>> {
        let end = window.end.min(hit_lists.len());
        let first = window.start.min(end);
        self.build(&hit_lists[first..end], first, engine_counts)
    }

    /// Where the letters that the row of `hit` reads for its subject lie in the subject's record
    /// (`report_prep::HeldLetters::placement`): none for a found query's or a holder's Bioseq,
    /// read whole at the record coordinates.
    fn subject_placement(&self, hit: &Hit) -> Option<seq_range::RecordPlacement> {
        self.held.placement(
            hit.q_idx as usize,
            hit.s_idx as usize,
            self.ranges.subject_placements,
        )
    }

    /// The shift between the record coordinates of `hit` and the letters that its row reads for
    /// its subject: where the row reads the subject's own searched letters (`placement`, its
    /// `subject_placement`), the shift that `shift_hsp_to_records` gave the hit
    /// (`Placements::remap_offset`: 0 for a pair that `-subject_loc`'s remap keeps at the searched
    /// coordinates, line WUX item D-59-3); else 0. The rows made before the found queries are
    /// held (`no_holders`, `prefetch_call`) read a kept pair's own letters at its searched
    /// coordinates, which lie before the interval's start.
    fn subject_shift(&self, hit: &Hit, placement: Option<seq_range::RecordPlacement>) -> usize {
        placement.map_or(0, |_| {
            self.ranges.subject_placements.remap_offset(
                self.ranges.subject_kept,
                hit.q_idx as usize,
                hit.s_idx as usize,
            )
        })
    }

    /// Renders pairwise alignment rows (`PairwiseHit`) for `lists` starting at query `first`,
    /// shifting coordinates back to the letters that the rows read (the searched letters; a found
    /// query's or a holder's Bioseq at the record coordinates, `subject_placement`) for alignment
    /// rendering and back to record coordinates afterwards, with the length of the subject's
    /// record or of the Bioseq read (`engine_counts`: the Seq-aligns' counts that the recounts
    /// replaced).
    fn build(
        &self,
        lists: &[Option<BlastpHitList>],
        first: usize,
        engine_counts: &super::seqalign::EngineCounts,
    ) -> Result<Vec<PairwiseHit>> {
        let mut hits = collect_hits_and_methods_from_hit_lists(lists, first, engine_counts);
        for (hit, _, _, _) in hits.iter_mut() {
            let q_shift = self
                .ranges
                .query_input
                .placements
                .offset(hit.q_idx as usize);
            let s_shift = self.subject_shift(hit, self.subject_placement(hit));
            hit.q_start -= q_shift;
            hit.q_end -= q_shift;
            hit.s_start -= s_shift;
            hit.s_end -= s_shift;
        }
        // No NCBI counterpart: a library call's caller can ask to stop while the rows are made.
        let signal = crate::utils::stop::current();
        let stop = crate::utils::stop::Stop::of(&signal);
        let threads = self.x_rows_pool.map_or(1, |pool| pool.threads());
        let look_rows = crate::utils::stop::LOOK_ROWS * threads;
        let mut rows = stop.owned_parts(hits, look_rows, |hits| {
            #[cfg(test)]
            stop.note("rows");
            build_pairwise_hits(
                hits,
                self.report_contexts,
                (self.subjects, self.held),
                self.matrix,
                true,
                self.is_phi,
                self.shown_queries,
                self.shown_subjects,
                self.x_rows_pool,
            )
        })?;
        for row in rows.iter_mut() {
            let placement = self.subject_placement(&row.hit);
            let s_shift = self.subject_shift(&row.hit, placement);
            shift_to_records(&mut row.hit, self.ranges, s_shift);
            // The length of the subject's record, also where `-subject_loc` searches part of
            // it; a found query's or a holder's own (the row's).
            if let Some(placement) = placement {
                row.subject_length = row.subject_length.map(|_| placement.length);
            }
        }
        Ok(rows)
    }
}

#[cfg(test)]
#[path = "blast_engine_tests.rs"]
mod tests;
