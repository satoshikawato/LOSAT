//! The preliminary search of one blastn subject, as `SubjectPasses::search_subject` calls
//! it for the preliminary stage (`prelim_subject`): the subject's lowercase masks or database masks
//! (`-db_soft_mask`, `-db_hard_mask`) and the set-up of its chunks, then the chunk loop (`collect_subject_prelim`):
//! the subject in chunks of at most `MAX_DBSEQ_LEN` letters that overlap by `DBSEQ_CHUNK_OVERLAP`
//! (`SubjectSplitState::next_chunk`), each chunk searched (`prelim_chunk_hits`: its scan and
//! ungapped extensions, by `two_stage_scan::scan_two_stage_lookup` or `na_scan::scan_na_lookup`
//! unless a strips dispatch of `x_pair_seed.rs` takes the chunk, then its HSP list,
//! `prelim_hsp_list.rs`) on this thread, or, with a pool of two threads or more, in batches of
//! jobs, runs of consecutive chunks of at most `MAX_DBSEQ_LEN` letters (a batch of one job, or
//! LOSAT_X_BNFEWSUBJ's serial chunks, on this thread; else the batch's jobs on the pool, a scratch
//! per worker, each job's chunks in order), and each chunk's list merged into the subject's in
//! chunk order (`merge_prelim_hit_lists`; the pool's lists of a worker's subject on a one-hit
//! diagonal hash after the subject's hand-over, by any thread, `diag_spec.rs`), then the subject best-hit filter; then the subject's
//! list reaped by the preliminary e-value or, under matrix-only scoring, by raw score
//! (`reap_prelim`), and, in an ungapped search, finished (`finish_ungapped_prelim`).
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:478-599 (the chunk loop of
//! `s_BlastSearchEngineOneContext`, :422-602)
//! NCBI searches a subject's chunks one after another (its threads take whole subjects); the pool's
//! chunk batches and their jobs are LOSAT's, and their lists are merged in chunk order as that loop
//! merges them.
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:870-900 (the e-values and the
//! reap of the subject's list at the end of `s_BlastSearchEngineCore`) and :1480-1542 (the finish
//! of an ungapped search's list in `BLAST_PreliminarySearchEngine`).
//!
//! This module is a child of `run` for the items it keeps private (the types `SubjectChunk`,
//! `SubjectSplitState`, `SubjectScratch`, `PrelimHit`, `QueryContext`, `QueryContextIndex`,
//! `DiagStruct`, `BlastnTiming`, `BlastnSubjectRef` and `SubjectCtx`; `advance_diag_table_offset`,
//! `diag_hash_insert_window`, `merge_prelim_hit_lists`, `prelim_subject_best_hit`,
//! `build_subject_seq_ranges_from_masks`, `read_db_soft_ranges`, `ungapped_subject_stage`, the
//! e-value helpers, `database` and the child modules of the scans and of the HSP list). Its
//! functions are the statements of `search_subject`'s preliminary side (the subject's set-up, the
//! reap and the `-ungapped` finish), of what was its closure `collect_prelim_hits_for_chunk` and of
//! the chunk loop, in their order. What they read of a batch is `PrelimBatch` and, with the batch's
//! lookup tables, `ScanBatch` (the batch's, or `special_subject`'s copies with the statistics of
//! each subject); what `search_subject` read of the call is `SubjectCtx`; what is the
//! same for every chunk of a subject is `PrelimSubject`, built once per subject. `PrelimBatch`,
//! `ScanBatch` and `PrelimSubject` are `Sync`, for the chunks on the pool.

#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
use rayon::prelude::*;

#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
use super::{
    diag_spec::{HandOver, OrdinalCheck},
    drop_contained_prelim_hits,
    query_batches::{BatchHandOver, BatchLengths, BatchSet},
    x_few_subj, MAX_DBSEQ_LEN,
};
use crate::algorithm::blastn::x_ungap_count::{self, SeedBound, SeedThresholds};

use super::database::{StageBlock, StageLetters, StageWindow};
use super::diag_spec::KeptChunk;
use super::query_batches::{BatchChunks, BatchExtensions, TableBatches};
use super::{
    advance_diag_table_offset, build_subject_seq_ranges_from_masks,
    calculate_blastn_context_statistics, database, diag_hash_insert_window, merge_prelim_hit_lists,
    na_scan, next_subject_chunk, prelim_hsp_list, prelim_subject_best_hit, read_db_seq_ranges,
    two_stage_scan, ungapped_subject_stage, x_diag_lv, x_hits_full, x_pair_seed, x_qgroup_par,
    BlastnSubjectRef, BlastnTiming, ContextKarlin, DiagStruct, GapAlignScratch, HspListSplit,
    PrelimHit, PrelimReap, QueryContext, QueryContextIndex, SubjectChunk, SubjectChunkStatus,
    SubjectCtx, SubjectPacked, SubjectScratch, SubjectSplitState, UngappedHit, COMPRESSION_RATIO,
    DBSEQ_CHUNK_OVERLAP,
};
use crate::algorithm::blastn::alignment::gapped::BlastnaMatrix;
use crate::algorithm::blastn::alignment::x_greedy_prelim::{XPrelimChunkCopy, XPrelimSubject};
use crate::algorithm::blastn::coordination::{collect_lowercase_masks, LookupTables};
use crate::algorithm::blastn::lookup::{NaLookupTable, PvDirectLookup, TwoStageLookup};
use crate::algorithm::blastn::x_subject_store::x_stored_letters;
use crate::blastinput::db_mask::ResolvedMask;
use crate::blastinput::fasta_reader::FastaRecord;
use crate::core::blast_encoding::encode_iupac_to_blastna_into;
use crate::utils::threading::SearchPool;

/// What the preliminary search of a subject reads of its batch, in groups below. Built once per
/// batch by `search_query_batch`, before `search_subject`, with the names there; with the
/// statistics of each subject also once per subject, by `SubjectPasses::special_subject`: a copy
/// with the subject's own cutoffs and search spaces (every field derived from the statistics must
/// be set in that copy, and in its `ScanBatch`). Every field is a shared reference or a `Copy`
/// value, so the struct is `Sync` for the chunks on the pool.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:422-432
/// (`s_BlastSearchEngineOneContext`'s parameters)
/// The parallel shape and the diagnostics have no NCBI counterpart.
pub(super) struct PrelimBatch<'a> {
    /// The query block: the context of a query offset, the length of the concatenated query (every
    /// query, both strands), whether the diagonals are kept in an array or a hash
    /// (`BatchShape::diag_array`), the concatenated query with and without its sentinels, each
    /// context's letters, and each query's length (the subject best-hit filter).
    pub(super) query_context_index: &'a QueryContextIndex,
    /// The NCBI batches whose queries the lookup table holds (`query_batches.rs`).
    pub(super) query_batches: &'a TableBatches,
    pub(super) query_concat_length: usize,
    pub(super) diag_array: bool,
    pub(super) encoded_query_concat_blastna: &'a [u8],
    pub(super) encoded_query_concat_blastna_with_sentinels: &'a [u8],
    pub(super) encoded_queries_blastna: &'a [&'a [u8]],
    pub(super) query_lengths: &'a [usize],
    /// The queries and their contexts, each context's effective search space, cutoff, hit-saving
    /// cutoff, X-dropoff and reduced cutoff of the preliminary stage (`batch_setup::batch_cutoffs`:
    /// the setup's; the stage's own where the statistics' total is 0 or less; the subject's own in
    /// `special_subject`'s copy), and the LOSAT_TIMING counters (`None` when timing is off).
    pub(super) queries: &'a [FastaRecord],
    pub(super) query_contexts: &'a [QueryContext],
    pub(super) query_eff_searchsp: &'a [i64],
    pub(super) cutoff_scores: &'a [i32],
    pub(super) hit_saving_cutoff_scores: &'a [i32],
    pub(super) x_dropoff_scores: &'a [i32],
    pub(super) reduced_cutoff_scores: &'a [i32],
    pub(super) timing_ref: Option<&'a BlastnTiming>,
    /// The word finder: the word size, the scan step, the off-diagonal range, the window (0: one
    /// hit), the size at which a batch of offset pairs goes to the steps of the pairs, whether a
    /// table whose width is the word size is the direct one, the small-query table's compressed
    /// query (empty for the other tables) and whether its aligned one-byte form applies, and the
    /// minimum ungapped score that the debug window's lines print.
    pub(super) effective_word_size: usize,
    pub(super) scan_step: usize,
    pub(super) scan_range: usize,
    pub(super) window_size: usize,
    /// The window when it is below 0 (an imported search strategy's), else 0: the batch's word
    /// finder is then `neg_window.rs`'s.
    pub(super) neg_window: i32,
    pub(super) offset_array_size: usize,
    pub(super) use_direct_lookup: bool,
    pub(super) small_na_compressed_query: &'a [u8],
    pub(super) small_na_aligned_one_byte: bool,
    pub(super) min_ungapped_score: i32,
    /// The diagonal array's length and mask (NCBI's `diag_array_length`, `diag_mask`).
    pub(super) diag_array_length: usize,
    pub(super) diag_mask: usize,
    /// The scoring and the gapped aligner: the score matrix, the score table of the approximate
    /// extension, the reward and penalty, the gap costs, the aligner (dynamic programming or
    /// greedy) and its X-dropoff, and the interval tree's diagonal separation.
    pub(super) score_matrix: &'a BlastnaMatrix,
    pub(super) nucl_score_table: &'a [i32; 256],
    pub(super) reward: i32,
    pub(super) penalty: i32,
    /// NCBI's matrix-only scoring (`TaskConfig::matrix_only`): every ungapped extension is the
    /// exact one, and the preliminary lists are reaped by raw score (`PrelimReap`).
    pub(super) matrix_only: bool,
    pub(super) gap_open: i32,
    pub(super) gap_extend: i32,
    pub(super) use_dp: bool,
    pub(super) x_drop_gapped: i32,
    pub(super) min_diag_separation: i32,
    /// The initial hits that the word finder saved in the chunks of the batch (NCBI's
    /// `good_init_extends`; they size the next batch): of a subject set's chunks as each is searched
    /// (`chunk_hsp_list`), of a database's after its scan, which counts them by block
    /// (`ScanEnd::counted`), but for what the hand-over in ordinal order takes back or counts again
    /// (`diag_spec::take_back`).
    pub(super) extensions: &'a BatchExtensions,
    /// The parallel shape: whether the pool has two threads or more, whether it searches the
    /// subjects in parallel (the preliminary stage of a search on one table takes them in order all
    /// the same, `ScanBatch::one_table`), its threads and the pool, the query group tasks
    /// (LOSAT_X_QGROUPPAR), the look-ahead's window (`None` when the helpers do not run) and the
    /// rule of LOSAT_X_GREEDYSPEC (kept as its `x_reach!` key), and the strips of LOSAT_X_BNFEWSUBJ and
    /// their kind (read by the pool's chunk batches only, so a build without the parallel feature
    /// has neither).
    pub(super) requested_parallel: bool,
    pub(super) use_parallel: bool,
    pub(super) num_threads: usize,
    pub(super) parallel_pool: &'a SearchPool<'a>,
    pub(super) x_qgroup_batch: bool,
    /// EXPERIMENT (LOSAT_X_BNUNITS): the idle threads of the pool and the tokens out
    /// (`utils::threading::XIdle`; `None` without a pool of two threads or more): each subject's
    /// search and each chunk task count their thread busy, each helper job its thread helping.
    pub(super) x_idle: Option<&'a crate::utils::threading::XIdle>,
    /// EXPERIMENT (LOSAT_X_BNUNITS, stage D1): the batch's registry (`x_bnunits::XUnits`, which
    /// holds `x_idle`; `None` with it): with it, the chunks of a subject that go to the pool are
    /// claimed in order and merged as they come (`x_claim_subject_chunks`), and (stage D2a) the
    /// look-ahead helpers of a chunk's loops are units with the registry's scratches
    /// (`x_bnunits::x_ahead_loop`).
    pub(super) x_units: Option<&'a super::x_bnunits::XUnits>,
    pub(super) x_ahead_window: Option<usize>,
    pub(super) x_greedy_spec: bool,
    #[cfg(all(
        feature = "parallel",
        any(not(target_arch = "wasm32"), feature = "wasm-threads")
    ))]
    pub(super) x_strips: bool,
    #[cfg(all(
        feature = "parallel",
        any(not(target_arch = "wasm32"), feature = "wasm-threads")
    ))]
    pub(super) x_kind: x_few_subj::Kind,
    /// The subject best-hit filter (`-subject_besthit`).
    pub(super) subject_besthit: bool,
    /// The subject's masks: its lowercase masks (`-lcase_masking`); with `-db_soft_mask` or
    /// `-db_hard_mask`, the database and the masking (the algorithm whose masks a database
    /// sequence's search reads, and the kind), and the first error of those reads by ordinal id
    /// (the batch returns it after the preliminary stage). The same cell holds the chunk-merge
    /// refusals (`record_batch_chunk_merge_error`) and the out-of-memory report of a full list of
    /// initial hits (`record_full_hit_list`): of all of them the first by ordinal id, then by chunk
    /// (`ErrorAt`, `record_first_error`).
    pub(super) lcase_masking: bool,
    pub(super) db_mask: Option<(&'a database::BlastnDatabase, &'a ResolvedMask)>,
    /// The database's ordinal-to-OID map (`None` for a prepared `-subject` set, where the subject
    /// index is already its sequence number), used to name a sequence by OID in chunk-merge
    /// refusals (`record_batch_chunk_merge_error`).
    pub(super) db_oids: Option<crate::seqdb::OidMap<'a>>,
    pub(super) db_mask_error: &'a ErrorCell,
    /// The name in LOSAT's refusals of the batch's search: the running application's
    /// (`BlastnArgs::app`), not BLASTN's where it runs another program's strategy.
    pub(super) program: &'static str,
    /// The seeds of the MegaBLAST database index that the batch is searched with (`None`
    /// without one, and for a batch split into query chunks: each chunk has its own), which
    /// replace the scan of every chunk (`mb_index_seeds::index_chunk_hits`).
    pub(super) mb_index: Option<&'a super::mb_index_seeds::IndexSeeds<'a>>,
    /// The subject's list after its chunks (the reap, the `-ungapped` finish): the concatenated
    /// query's letters without its masks (NCBI's `sequence_nomask`, as
    /// `encoded_query_concat_blastna` is laid out), the Karlin blocks by context, whether an
    /// e-value is rounded down from its score, the reap (by the e-value threshold, or by raw
    /// score under matrix-only scoring) and the minimum percent identity.
    pub(super) encoded_query_concat_nomask: &'a [u8],
    pub(super) search_karlin_ref: &'a [ContextKarlin],
    pub(super) round_down_evalue_score: bool,
    pub(super) prelim_reap: PrelimReap,
    pub(super) percent_identity: f64,
    /// The diagnostics: BLEMIR_DEBUG, LOSAT_DEBUG_BLASTN, the trace lines (`blastn_trace`), the
    /// verbose lines and the debug window.
    pub(super) debug_mode: bool,
    pub(super) blastn_debug: bool,
    pub(super) blastn_trace_enabled: bool,
    pub(super) verbose: bool,
    pub(super) debug_window: Option<(usize, usize, usize, usize)>,
}

/// What the word finder of every chunk of a batch reads (the scan, the steps of its offset pairs
/// and the ungapped extension; `two_stage_scan.rs`, `pair_extend.rs`, `na_scan.rs`), with the
/// batch's lookup tables and `PrelimBatch` for the rest of the chunk's search: the values of
/// `PrelimBatch` that the word finder reads, one load from the pointer that each chunk's word
/// finder takes, and what follows from them for every chunk (the diagonal table's form and sizes,
/// the word lengths, the level bound's constants). Built once per batch by the preliminary pass
/// (`SubjectPasses::prelim_pass`, in `prelim_into`; with the statistics of each subject also once
/// per subject, `special_subject`'s copy pointing at its `PrelimBatch` copy with the subject's
/// cutoff, X-dropoff and reduced cutoff), which holds the tables (the traceback drops
/// them, `x_lut_drop.rs`; `ScanBatch::new`); shared references and `Copy` values only (`Sync`, for
/// the subjects and the chunks on the pool). Each chunk's inputs are a reference to it and the
/// chunk's own values (its letters, length, ranges, masks, diagonal offset and ids).
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:493-498 (the word finder of a
/// chunk takes pointers to the search's shared structs: the query, its contexts, the lookup table,
/// the matrix and the word parameters)
/// and c++/src/algo/blast/core/na_ungapped.c:1597-1608 (`BlastNaWordFinder`'s parameters, read
/// through those pointers where they are used). The level bound, the diagnostics and the timing
/// counters have no NCBI counterpart.
pub(super) struct ScanBatch<'a> {
    /// The rest of the batch's values (the gapped stage, the merges, the parallel shape).
    pub(super) batch: &'a PrelimBatch<'a>,
    /// The batch's lookup tables: the two-stage table, or the direct table or the na table.
    pub(super) two_stage_lookup_ref: Option<&'a TwoStageLookup>,
    pub(super) pv_direct_lookup_ref: Option<&'a PvDirectLookup>,
    pub(super) na_lookup_ref: Option<&'a NaLookupTable>,
    /// The query block (`PrelimBatch`'s): the context of a query offset, the contexts, the
    /// concatenated query with and without its sentinels (the scans read the concatenated query,
    /// as NCBI's), each context's cutoff, X-dropoff and reduced cutoff, the score matrix and the
    /// score table of the approximate extension.
    pub(super) query_context_index: &'a QueryContextIndex,
    /// The NCBI batches whose queries the lookup table holds (`query_batches.rs`).
    pub(super) query_batches: &'a TableBatches,
    pub(super) query_contexts: &'a [QueryContext],
    pub(super) encoded_query_concat_blastna: &'a [u8],
    pub(super) encoded_query_concat_blastna_with_sentinels: &'a [u8],
    pub(super) cutoff_scores: &'a [i32],
    pub(super) x_dropoff_scores: &'a [i32],
    pub(super) reduced_cutoff_scores: &'a [i32],
    pub(super) score_matrix: &'a BlastnaMatrix,
    pub(super) nucl_score_table: &'a [i32; 256],
    /// Whether the ungapped extension is the exact one (`s_NuclUngappedExtendExact`) rather than
    /// the approximate one with its exact recomputation: under matrix-only scoring or for a word
    /// shorter than 11 letters. One value of the batch, read by every word finder.
    ///
    /// NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:740-742 (the same at
    /// 910-912)
    pub(super) exact_ungapped: bool,
    /// LOSAT_X_BNSEEDBOUND (`x_ungap_count::SeedBound`): the bound of the seeds of a table that is
    /// not two-stage (the key is the whole word, `safe_k` letters) under the exact extension,
    /// built once from the matrix (`ScanBatch::seed_bound_of`) and read through a reference, so that
    /// the copy of these values for a subject with statistics of its own (`special_subject`) leaves its
    /// table where it is; `None` with the switch off, with a two-stage table, with the
    /// approximate extension, and with the trace lines or the debug window, which print each
    /// extension's score (the debug counters count a rejected seed as a failed extension).
    pub(super) seed_bound: Option<&'a SeedBound>,
    /// LOSAT_X_BNFLANKS: the thresholds of all contexts at once (`SeedBound::batch_thresholds` of
    /// `x_dropoff_scores` and `cutoff_scores`, those of the subject in `special_subject`'s copy);
    /// `None` with the switch off, without a bound and where the bound can reject no seed.
    pub(super) seed_batch: Option<SeedThresholds>,
    /// The words: the word size capped at 31 letters (`safe_k`, the na tables' word), the word and
    /// lookup word lengths (the two-stage table's, else `safe_k`), the scan step, the off-diagonal
    /// range, the window and whether it is a two-hit search, the size at which a batch of offset
    /// pairs goes to the steps of the pairs, whether a table whose width is the word size is the
    /// direct one, the small-query table's compressed query (empty for the other tables) and
    /// whether its aligned one-byte form applies, and the level bound's constants of the seeds
    /// (LOSAT_X_DIAGLV, `x_diag_lv.rs`).
    pub(super) safe_k: usize,
    pub(super) word_length: usize,
    pub(super) lut_word_length: usize,
    pub(super) scan_step: usize,
    pub(super) scan_range: usize,
    pub(super) window_size: usize,
    /// `PrelimBatch::neg_window`.
    pub(super) neg_window: i32,
    /// The word finders that replace the scan of a chunk (`prelim_chunk_hits`), `None` for a
    /// batch with neither.
    pub(super) special_finders: Option<SpecialFinders<'a>>,
    pub(super) two_hits: bool,
    pub(super) offset_array_size: usize,
    pub(super) use_direct_lookup: bool,
    pub(super) small_na_compressed_query: &'a [u8],
    pub(super) small_na_aligned_one_byte: bool,
    pub(super) x_lv_seeds: x_diag_lv::LvSeeds,
    /// The diagonal table: whether it is the array (a query block of at most 8000 letters) or the
    /// hash; the array's length and mask (`PrelimBatch`'s), the same for the steps of the pairs
    /// (0 with the hash) and the array's size (0 with the hash); the hash's insert window of the
    /// two-stage table's word (0 with the array) and the window as the offset's step.
    pub(super) use_array_indexing: bool,
    pub(super) diag_table_length: usize,
    pub(super) diag_table_mask: isize,
    pub(super) diag_array_length: isize,
    pub(super) diag_mask: isize,
    pub(super) diag_array_size: usize,
    pub(super) diag_hash_window: i32,
    /// `diag_hash_window` for the insert of a single word in two-hit mode, where NCBI has raised a
    /// negative Delta to 0 (`pair_extend::extend_pairs_in`).
    pub(super) single_word_window: i32,
    pub(super) diag_window: i32,
    /// Whether a chunk's scan ranges can step back (`PrelimBatch::ranges_can_step_back`).
    pub(super) ranges_can_step_back: bool,
    /// Whether the search follows one diagonal table through its sequences and their chunks, in
    /// order, whatever the number of threads: two hits on the diagonal hash, with ranges that can
    /// step back. What the scan finds after a step back depends on the cells that every earlier
    /// chunk of the search left, and a worker's table has only those of its own. The diagonal
    /// array and the one-hit hash need no order (`diag_spec.rs`). The seed stage
    /// of a discontiguous table takes the threads that are idle (LOSAT_X_BNUNITS; with `=0` only
    /// where the database has one sequence, `PrelimBatch::use_parallel`); a contiguous table has none
    /// with two hits, so its scan stays on one thread. The traceback, which scans nothing, is as
    /// parallel as in any other search.
    pub(super) one_table: bool,
    /// The diagnostics: BLEMIR_DEBUG, LOSAT_DEBUG_BLASTN and either of them (the debug counters),
    /// the trace lines, the debug window, any of these (`diagnostics`), the minimum ungapped score
    /// that the debug window's lines print, and the LOSAT_TIMING counters (`None` when timing is
    /// off).
    pub(super) debug_mode: bool,
    pub(super) blastn_debug: bool,
    pub(super) debug_enabled: bool,
    pub(super) blastn_trace_enabled: bool,
    pub(super) debug_window: Option<(usize, usize, usize, usize)>,
    pub(super) diagnostics: bool,
    pub(super) min_ungapped_score: i32,
    pub(super) timing_ref: Option<&'a BlastnTiming>,
    pub(super) timing_enabled: bool,
    /// Whether the run records the sides of its switches (`xreach::recording`), read once here:
    /// the marks that every chunk of a database passes test this value.
    pub(super) x_reach_recording: bool,
    /// Whether the chunks that read the diagonal hash are counted (LOSAT_X_STATS, `xstats::on`),
    /// read once here: one test for every chunk.
    pub(super) x_count_chunks: bool,
    /// LOSAT_X_MBHITPF (`x_mb_hit_prefetch`) and LOSAT_X_BNSCANTILE (`x_bn_scan_tile_on`), read
    /// once here.
    pub(super) x_hit_prefetch: bool,
    pub(super) x_scan_tile: bool,
}

/// The word finders of a batch that replace the scan of a chunk (`prelim_chunk_hits`): the
/// MegaBLAST database index's and that of a window below 0. A batch has them as one value
/// (`ScanBatch::special_finders`), so that the chunks of a batch with neither test one value, as
/// they tested the index alone.
#[derive(Clone, Copy)]
pub(super) struct SpecialFinders<'a> {
    /// The index's seeds (`PrelimBatch::mb_index`).
    pub(super) index: Option<&'a super::mb_index_seeds::IndexSeeds<'a>>,
    /// A window below 0 (`PrelimBatch::neg_window`): the word finder of `neg_window.rs`.
    pub(super) neg_window: bool,
}

impl PrelimBatch<'_> {
    /// Whether the scan ranges of a chunk of the search can step back (a range that starts before
    /// the end of one scanned earlier), decided once for the search. Only a database's stored
    /// masks read as soft ranges (`-db_soft_mask`) can, where a sequence has them out of order
    /// (`ResolvedMask::soft_ranges_go_back`): their complement keeps the order they are stored in
    /// (`subject_split::complement_masks`). Every other chunk's ranges ascend:
    /// - masks in the order of their start, also touching, overlapping or nested ones, have a
    ///   complement whose ranges with letters ascend, also when they are cut for the chunks of a
    ///   long subject (`subject_split::masks_in_start_order`);
    /// - an unmasked chunk has one range, itself (`SubjectSplitState::next_chunk`);
    /// - so has a chunk of `-db_hard_mask` (`next_hard_chunk`; a database whose masks are out of
    ///   order is refused with it, and the diagonal offset moves on after each chunk);
    /// - the lower-case masks of `-subject` are collected in one pass over the searched letters
    ///   (`collect_lowercase_masks`, after `-subject_loc` took its interval), so they are apart and
    ///   in order, and `build_subject_seq_ranges_from_masks` starts each range at the last letter
    ///   of the mask before it, past the last position scanned in the range before.
    ///
    /// After a step back, what NCBI's scan finds depends on the dead cells that every earlier chunk
    /// of the search left on the diagonal hash's chains, so the answer is the search's, not a
    /// chunk's. With two hits no hand-over checks it: `ScanBatch::one_table`.
    pub(super) fn ranges_can_step_back(&self) -> bool {
        self.db_mask
            .is_some_and(|(_, mask)| mask.soft_ranges_go_back())
    }

    /// The e-value of `hit` in the preliminary stage: of its score, with the Karlin block and the
    /// effective search space of its context. The one formula of the reap of the subject's list and
    /// of an ungapped search's finish, which computes it again only for a score that the
    /// re-evaluation changed (`ungapped_subject_stage`).
    ///
    /// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:885-888 and 1521-1526
    #[inline]
    pub(super) fn evalue_of(&self, hit: &PrelimHit) -> f64 {
        let context_idx = hit.context_idx as usize;
        let eff_searchsp = self
            .query_eff_searchsp
            .get(context_idx)
            .copied()
            .unwrap_or(0);
        calculate_blastn_context_statistics(
            hit.prelim_score,
            &self.search_karlin_ref[context_idx].gapped,
            eff_searchsp,
            self.round_down_evalue_score,
        )
        .1
    }
}

impl<'a> ScanBatch<'a> {
    /// NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:740-742
    /// `ScanBatch::exact_ungapped` of `batch` with a word of `word_length` letters.
    fn exact_ungapped_of(batch: &PrelimBatch<'_>, word_length: usize) -> bool {
        batch.matrix_only || word_length < 11
    }

    /// No NCBI counterpart: `ScanBatch::seed_bound` of `batch` with its lookup tables `tables`, for
    /// the caller of `new` to hold.
    pub(super) fn seed_bound_of(
        batch: &PrelimBatch<'_>,
        tables: &LookupTables,
    ) -> Option<SeedBound> {
        let safe_k = batch.effective_word_size.min(31);
        if tables.two_stage_lookup.is_none()
            && Self::exact_ungapped_of(batch, safe_k)
            && !batch.blastn_trace_enabled
            && batch.debug_window.is_none()
            && x_ungap_count::seed_bound_on()
        {
            SeedBound::new(safe_k, batch.score_matrix)
        } else {
            None
        }
    }

    /// No NCBI counterpart: `ScanBatch::seed_batch` of the contexts' X-drops and cutoffs.
    pub(super) fn seed_batch_of(
        seed_bound: Option<&SeedBound>,
        x_dropoffs: &[i32],
        cutoffs: &[i32],
    ) -> Option<SeedThresholds> {
        seed_bound
            .filter(|_| x_ungap_count::seed_flanks_on())
            .and_then(|bound| bound.batch_thresholds(x_dropoffs, cutoffs))
    }

    /// The word finder's values of `batch` with its lookup tables `tables` and its bound of the
    /// seeds (`seed_bound_of`).
    pub(super) fn new(
        batch: &'a PrelimBatch<'a>,
        tables: &'a LookupTables,
        seed_bound: Option<&'a SeedBound>,
    ) -> Self {
        // NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_nalookup.h:131-156
        let two_stage_lookup_ref = tables.two_stage_lookup.as_ref();
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_parameters.c:166-233
        let use_array_indexing = batch.diag_array;
        let (diag_table_length, diag_table_mask) =
            (batch.diag_array_length, batch.diag_mask as isize);
        // A table of several NCBI batches is made for batches of the largest size: their diagonals
        // go to hashes and their offsets do not fit the small-query table; the seeds of a MegaBLAST
        // database index are those of one batch's queries.
        assert!(
            batch.query_batches.len() == 1
                || !(use_array_indexing
                    || !batch.small_na_compressed_query.is_empty()
                    || batch.mb_index.is_some())
        );
        let safe_k = batch.effective_word_size.min(31);
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:1625-1637
        let (word_length, lut_word_length) = two_stage_lookup_ref
            .map_or((safe_k, safe_k), |table| {
                (table.word_length(), table.lut_word_length())
            });
        let window_size = batch.window_size;
        let two_hits = window_size > 0;
        let ranges_can_step_back = batch.ranges_can_step_back();
        let debug_enabled = batch.debug_mode || batch.blastn_debug;
        let exact_ungapped = Self::exact_ungapped_of(batch, word_length);
        ScanBatch {
            batch,
            two_stage_lookup_ref,
            pv_direct_lookup_ref: tables.pv_direct_lookup.as_ref(),
            na_lookup_ref: tables.na_lookup.as_ref(),
            query_context_index: batch.query_context_index,
            query_batches: batch.query_batches,
            query_contexts: batch.query_contexts,
            encoded_query_concat_blastna: batch.encoded_query_concat_blastna,
            encoded_query_concat_blastna_with_sentinels: batch
                .encoded_query_concat_blastna_with_sentinels,
            cutoff_scores: batch.cutoff_scores,
            x_dropoff_scores: batch.x_dropoff_scores,
            reduced_cutoff_scores: batch.reduced_cutoff_scores,
            score_matrix: batch.score_matrix,
            nucl_score_table: batch.nucl_score_table,
            exact_ungapped,
            seed_bound,
            seed_batch: Self::seed_batch_of(
                seed_bound,
                batch.x_dropoff_scores,
                batch.cutoff_scores,
            ),
            safe_k,
            word_length,
            lut_word_length,
            scan_step: batch.scan_step,
            scan_range: batch.scan_range,
            window_size,
            neg_window: batch.neg_window,
            special_finders: (batch.mb_index.is_some() || batch.neg_window != 0).then_some(
                SpecialFinders {
                    index: batch.mb_index,
                    neg_window: batch.neg_window != 0,
                },
            ),
            two_hits,
            offset_array_size: batch.offset_array_size,
            use_direct_lookup: batch.use_direct_lookup,
            small_na_compressed_query: batch.small_na_compressed_query,
            small_na_aligned_one_byte: batch.small_na_aligned_one_byte,
            // EXPERIMENT (LOSAT_X_DIAGLV, `x_diag_lv.rs`): the level bound's constants of the
            // seeds (`s_end` adds the word length).
            x_lv_seeds: x_diag_lv::LvSeeds::new(two_hits, word_length, window_size),
            use_array_indexing,
            diag_table_length,
            diag_table_mask,
            // NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:663-664
            diag_array_length: if use_array_indexing {
                diag_table_length as isize
            } else {
                0
            },
            diag_mask: if use_array_indexing {
                diag_table_mask
            } else {
                0
            },
            diag_array_size: if use_array_indexing {
                diag_table_length
            } else {
                0
            },
            // NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:825-826, 939-941
            diag_hash_window: if use_array_indexing {
                0
            } else {
                diag_hash_insert_window(window_size, batch.scan_range, word_length)
            },
            // NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:858, 939-941
            single_word_window: diag_hash_insert_window(window_size, batch.scan_range, word_length)
                .max(window_size as i32 + 1),
            // NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:668
            diag_window: window_size as i32,
            ranges_can_step_back,
            one_table: ranges_can_step_back && two_hits && !use_array_indexing,
            debug_mode: batch.debug_mode,
            blastn_debug: batch.blastn_debug,
            debug_enabled,
            blastn_trace_enabled: batch.blastn_trace_enabled,
            debug_window: batch.debug_window,
            diagnostics: debug_enabled
                || batch.blastn_trace_enabled
                || batch.debug_window.is_some(),
            min_ungapped_score: batch.min_ungapped_score,
            timing_ref: batch.timing_ref,
            timing_enabled: batch.timing_ref.is_some(),
            x_reach_recording: crate::utils::xreach::recording(),
            x_count_chunks: crate::utils::xstats::on(),
            x_hit_prefetch: super::x_mb_hit_prefetch(),
            x_scan_tile: super::x_bn_scan_tile_on(),
        }
    }
}

/// What the preliminary search of a subject's chunks reads that is the same for every chunk of the
/// subject, in groups below. Built once per subject by `prelim_subject`, with the names there
/// (references and `Copy` values only, `Sync` as `PrelimBatch`); its borrows end with the call.
/// What it reads of the batch comes from `ScanBatch` and `PrelimBatch` (or their copies).
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:425,461-469,476
/// (`s_BlastSearchEngineOneContext`: the subject, its chunks' overlap and the backup of the subject
/// that its chunks are cut from)
/// The trace id and the one-byte letters have no NCBI counterpart.
#[derive(Clone, Copy)]
pub(super) struct PrelimSubject<'a> {
    /// The subject: its index in the batch, its trace id (made only for the debug and trace lines),
    /// the block that lends it (`None` for a subject set's), its packed letters from their byte
    /// `packed_from` on (all of them, `packed_from` 0, for a subject in memory; for a deferred
    /// database sequence the bytes held now, `database::StageWindow`), its greedy aligner's calls
    /// (`XPrelimSubject`), whether it has lowercase masks, and the overlap of its chunks.
    pub(super) s_idx: usize,
    pub(super) s_id: &'a str,
    pub(super) block: Option<&'a StageBlock<'a>>,
    pub(super) s_seq_packed_full: &'a [u8],
    pub(super) packed_from: usize,
    pub(super) x_prelim_subject: &'a XPrelimSubject,
    pub(super) subject_masked: bool,
    pub(super) dbseq_chunk_overlap: usize,
    /// A database sequence of a search with a MegaBLAST database index and `-db_hard_mask`: the
    /// index's seeds placed into its hard chunks (`mb_index_seeds::HardSeeds`).
    pub(super) hard_index: Option<&'a super::mb_index_seeds::HardSeeds>,
    /// No NCBI counterpart (scheduling only, EXPERIMENT LOSAT_X_BNUNITS): the pool's threads claim
    /// the subject's chunks (`x_claim_subject_chunks`), so that they have work of their own while one
    /// of them is searched, also where this thread searches the batch's subjects itself.
    pub(super) x_claimed: bool,
}

/// No NCBI counterpart (scheduling only, EXPERIMENT LOSAT_X_BNUNITS): the helpers of the seed
/// stage of a chunk of subject `s_id` over the batch's idle count (a search on a pool), none
/// taken yet; the tests' split of the subject (`x_bnunits::test_split`) holds them (the stage
/// takes no token at the chunk's start).
pub(super) fn chunk_helpers<'a>(
    x_idle: Option<&'a crate::utils::threading::XIdle>,
    s_id: &str,
) -> Option<crate::utils::threading::XHelpers<'a>> {
    #[cfg(test)]
    if super::x_bnunits::test_split(s_id).is_some() {
        return x_idle.map(crate::utils::threading::XHelpers::held);
    }
    #[cfg(not(test))]
    let _ = s_id;
    x_idle.map(crate::utils::threading::XHelpers::new)
}

/// No NCBI counterpart (scheduling only, EXPERIMENT LOSAT_X_BNUNITS): whether a chunk asks for
/// its seed stage at all, before the stage's own tests: with the batch's idle count (`pool`: the
/// switch on and a pool of two threads or more) every chunk; without it (`=0`, or one thread)
/// only a chunk that one subject's owner searches by itself (`use_parallel` false and
/// `reuse_prelim_hits`: not a chunk task of the pool), the gate before the switch.
fn x_stage_gate(pool: bool, use_parallel: bool, reuse_prelim_hits: bool) -> bool {
    pool || (!use_parallel && reuse_prelim_hits)
}

/// No NCBI counterpart (scheduling only, EXPERIMENT LOSAT_X_BNUNITS): whether the seed stage of a
/// chunk gets its inputs: `x_stage_gate` on the batch's idle count, then the stage's own tests
/// (`wants`: `x_pair_seed::wants` or `x_pair_seed::wants_na`, which record their switches' sides;
/// a discontiguous table's stage is not asked here and decides in `disc::run`). Without the idle count the stage that
/// runs has every other thread of the pool to help (`chunk_helpers` `None`) and the scan no split
/// hook: the scans and stages before the switch. The switch's sides are recorded where the stage
/// decides (`x_count_stage`, and `disc::run` without a pool), not here.
fn x_stage_wanted(
    x_idle: Option<&crate::utils::threading::XIdle>,
    use_parallel: bool,
    reuse_prelim_hits: bool,
    wants: impl FnOnce() -> bool,
) -> bool {
    x_stage_gate(x_idle.is_some(), use_parallel, reuse_prelim_hits) && wants()
}

/// No NCBI counterpart (scheduling only, EXPERIMENT LOSAT_X_BNUNITS): counts where the stage of a
/// chunk of subject `s_id` ran (`stage`) and records the switch's own side, once per chunk
/// (`x_bnunits::count_chunk`), where the chunk is in a stage's scope on a pool: `helpers` are the
/// chunk's helpers (`chunk_helpers`) where its stage ran from the start, and after the scan on the
/// chunk's thread alone (the reference scan, or a discontiguous table's stage) only those that asked for idle threads and found none (`XHelpers::wanted`, set by
/// `XHelpers::top_up`, which every stage in its scope on a pool calls before it runs or sends the
/// chunk back: `x_pair_seed::has_helpers`). `None`: no idle count, or a chunk out of every
/// stage's scope.
fn x_count_stage(
    helpers: Option<&crate::utils::threading::XHelpers<'_>>,
    s_id: &str,
    stage: super::x_bnunits::ChunkStage,
) {
    if helpers.is_some() {
        super::x_bnunits::count_chunk(s_id, stage);
    }
}

impl<'a> PrelimSubject<'a> {
    /// Where the initial hits saved in the subject's chunks are counted
    /// (`PrelimBatch::extensions`): with the block that lends it, else with the batch.
    fn extensions<'b>(&'b self, batch: &'b PrelimBatch<'_>) -> &'b BatchExtensions {
        self.block
            .map_or(batch.extensions, |block| block.extensions)
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:243-250
    /// The packed letters from the first of `chunk` on, as NCBI hands them to its readers. A debug
    /// build cuts them to what the readers reach (`SubjectChunk::packed_range`), so that a read
    /// past it fails there: a deferred sequence holds no more.
    #[inline(always)]
    pub(super) fn chunk_packed(&self, chunk: &SubjectChunk) -> &'a [u8] {
        let packed = &self.s_seq_packed_full[chunk.offset / COMPRESSION_RATIO - self.packed_from..];
        if cfg!(debug_assertions) {
            let held = self.packed_from + self.s_seq_packed_full.len();
            let (from, to) = chunk.packed_range(held);
            return &packed[..to - from];
        }
        packed
    }
}

/// The search of one chunk of a subject (one turn of the chunk loop): the chunk's ranges and packed
/// letters, the debug counters, the diagonal table (array or hash) set up for the chunk, then the
/// word finder: for a two-stage table the strips dispatch of PAIRPAR (`x_pair_seed::run`) or the
/// scan (`two_stage_scan::scan_two_stage_lookup`), for the other tables the dispatch of
/// LOSAT_X_PAIRPARNA (`x_pair_seed::run_na`) or the scan (`na_scan::scan_na_lookup`). A chunk
/// without an initial hit ends there with an empty list, after its diagonal table's offset moved
/// on (NCBI's `continue` after the word finder, below). Otherwise the chunk's HSP list, of an
/// ungapped search from its initial hits (`prelim_hsp_list::ungapped_hsp_list`), else from the
/// initial hits sorted (`prelim_hsp_list::sort_ungapped_hits_for_gapped`) by the gapped loop with
/// its interval tree, purge and sort (`prelim_hsp_list::gapped_hsp_list`); and the diagonal
/// table's offset moved on. The list is in the subject's coordinates. `reuse_prelim_hits` is set for the owner's serial calls (not a chunk
/// of a batch on the pool); the scratches are the subject's, or the pool worker's.
///
/// The word finder of a batch with an index, or with a window below 0 (`PrelimBatch::neg_window`),
/// replaces the scan (`ScanBatch::special_finders`).
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:487-500,522-527,555,560-563
/// (one turn of the chunk loop of `s_BlastSearchEngineOneContext`)
pub(super) fn prelim_chunk_hits<const UNGAPPED: bool>(
    scan: &ScanBatch<'_>,
    subject: &PrelimSubject<'_>,
    chunk: &SubjectChunk,
    soft_ranges: &[(i32, i32)],
    gap_scratch: &mut GapAlignScratch,
    subject_scratch: &mut SubjectScratch,
    reuse_prelim_hits: bool,
) -> Vec<PrelimHit> {
    // What every chunk of the batch reads is `scan`'s (its word finder) and `scan.batch`'s (the
    // rest), read where it is used; what the chunk's subject gives is `subject`'s.
    let batch = scan.batch;
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1006-1012
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:1727-1734
    // A batch searched with a MegaBLAST database index has the indexed word finder, which scans
    // a sequence of a database volume without an index as without the index.
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:1597-1695
    // A window below 0 has the word finder of `neg_window.rs`, after the index's.
    if let Some(special) = scan.special_finders {
        if let Some(index) = special.index {
            if index.is_indexed(subject.s_idx as u32) {
                // No stage to help here: the chunk's offers close before its search.
                drop(chunk_helpers(batch.x_idle, subject.s_id));
                return super::mb_index_seeds::index_chunk_hits::<UNGAPPED>(
                    scan,
                    index,
                    subject,
                    chunk,
                    gap_scratch,
                    subject_scratch,
                    reuse_prelim_hits,
                );
            }
        }
        if special.neg_window {
            // (searched on one thread: no registry, so no offers to close)
            return super::neg_window::neg_chunk_hits::<UNGAPPED>(
                scan,
                subject,
                chunk,
                soft_ranges,
                gap_scratch,
                subject_scratch,
                reuse_prelim_hits,
            );
        }
    }
    let &PrelimSubject { s_idx, s_id, .. } = subject;
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:488-491
    let hits = &mut subject_scratch.hits;
    hits.clear();
    subject_scratch.prelim_hits.clear();

    let s_len = chunk.length;
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:264-307
    let seq_ranges_scratch = &mut subject_scratch.seq_ranges_scratch;
    let subject_seq_ranges = chunk.seq_ranges.as_slice(
        soft_ranges,
        seq_ranges_scratch,
        chunk.offset as i32,
        s_len as i32,
    );
    let subject_masked = chunk.masked;

    let s_seq_packed = subject.chunk_packed(chunk);

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_nascan.c:193-207
    // (`scan.debug_enabled`: BLEMIR_DEBUG or LOSAT_DEBUG_BLASTN.)

    // Debug counters for this subject (only updated when debug_enabled)
    let mut dbg_total_s_positions = 0usize;
    let dbg_ambiguous_skipped = 0usize;
    let dbg_no_lookup_match = 0usize;
    let mut dbg_seeds_found = 0usize;
    let mut dbg_ungapped_low = 0usize;
    let dbg_two_hit_failed = 0usize;
    let mut dbg_gapped_attempted = 0usize;
    let mut dbg_window_seeds = 0usize;

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_nascan.c:147-259

    // NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_stat.h:866-869 (query blastna, subject ncbi2na)
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_setup_cxx.cpp:836-847 (subject blastna + ncbi2na)
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:2949-3016 (packed subject for score-only DP)
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_traceback.c:503-507 (traceback uses uncompressed subject)
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_util.c:806-833 (GetReverseNuclSequence uses ncbi4na/blastna)
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_encoding.c:85-93 (IUPACNA_TO_BLASTNA)
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:148-349 (packed ncbi2na used for ungapped extension)
    // The interval tree of the gapped stage is set up there, for a chunk with initial hits only
    // (`prelim_hsp_list::gapped_hsp_list`, as `BLAST_GetGappedScore` makes its tree after its
    // return for an empty list, blast_gapalign.c:3706-3707,3826-3831).

    // NCBI architecture: Collect all ungapped hits first, then process in score-descending order
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:3824
    // Asserts that `init_hitlist` is sorted by score (`Blast_InitHitListIsSortedByScore`).
    // This is critical for correct containment checking: high-score HSPs must be processed first
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:488-491
    let ungapped_hits = &mut subject_scratch.ungapped_hits;
    ungapped_hits.clear();

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_extend.c:52-64
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1002-1003
    // One diagonal table for the whole query block (every query and both
    // strands): `query->length` is the last context's offset plus its
    // length, `query_concat_length` here, and the diagonals use offsets in
    // the concatenated query (`scan.diag_table_length`, `scan.diag_table_mask`).
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_parameters.c:166-233
    // (`scan.use_array_indexing`, set once per batch, `ScanBatch::new`.)
    let use_array_indexing = scan.use_array_indexing;

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:786-833
    // BLASTN scans subject plus strand only; query contexts cover both strands.
    for _subject_strand in [false] {
        // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_setup_cxx.cpp:836-847
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:148-349 (packed subject used by ungapped extension)
        let search_seq_packed: &[u8] = s_seq_packed;

        // NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:668
        let diag_offset = if use_array_indexing {
            subject_scratch.diag_table_offset as isize
        } else {
            subject_scratch.diag_hashes.first.offset as isize
        };
        let diag_array_size = scan.diag_array_size;

        // NCBI BLAST does NOT use a separate mask array for diagonal suppression
        // NCBI only uses last_hit in hit_level_array (checked at line 753)
        // This mask_array/mask_hash was LOSAT-specific and caused excessive filtering
        // REMOVED to match NCBI BLAST behavior

        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_extend.c:84-105
        // NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_extend.h:77-80, c++/src/algo/blast/core/na_ungapped.c:660-666
        // Two-hit tracking: DiagStruct array for tracking last_hit and flag per diagonal
        // hit_level_array[diag] contains {last_hit, flag} (equivalent to NCBI's DiagStruct)
        // hit_len_array[diag] contains hit length (0 = no hit, >0 = hit length)
        // For single query: use Vec for O(1) access, otherwise use HashMap
        let hit_level_array = &mut subject_scratch.hit_level_array;
        let hit_len_array = &mut subject_scratch.hit_len_array;
        let diag_hashes = &mut subject_scratch.diag_hashes;
        // EXPERIMENT (LOSAT_X_DIAGLV, `x_diag_lv.rs`): the two retrieves of the
        // diagonal hash in the scans called below (`two_stage_scan::scan_two_stage_lookup`,
        // through `pair_extend::extend_offset_pairs`, for a two-stage table,
        // `na_scan::scan_na_lookup` for the other tables) skip the walk of
        // a bucket whose cells all lie below the level bound, unless diagnostics print what
        // they read (the walk is what they print). It has no rule of its own, so it is not
        // recorded (`LOSAT_X_REACH`): the diagonal array (`use_array_indexing`, NCBI's other
        // structure) has no chain to walk. With LOSAT_X_STATS the chunks that read the diagonal
        // hash are counted, with the bounds or without (`x_diag_lv::print_summary`).
        let x_lv_ref = diag_hashes.first.x_lv_on() && !scan.diagnostics;
        if scan.x_count_chunks && !use_array_indexing {
            x_diag_lv::x_count_chunk(x_lv_ref);
        }
        if use_array_indexing {
            // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_extend.c:145-149
            if hit_level_array.len() != diag_array_size {
                let had_entries = !hit_level_array.is_empty();
                let diag_default = DiagStruct::default();
                hit_level_array.resize(diag_array_size, diag_default);
                if had_entries {
                    hit_level_array.fill(diag_default);
                }
            }
            if scan.window_size > 0 {
                if hit_len_array.len() != diag_array_size {
                    let had_entries = !hit_len_array.is_empty();
                    hit_len_array.resize(diag_array_size, 0);
                    if had_entries {
                        hit_len_array.fill(0);
                    }
                }
            } else if !hit_len_array.is_empty() {
                hit_len_array.clear();
            }
        } else {
            // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_extend.c:159-182
            // Hash-based diagonals persist across chunks; only clear on offset overflow.
            hit_level_array.clear();
            hit_len_array.clear();
        }

        // No NCBI counterpart: the second scan of a sequence passes a chunk whose decisions are
        // known, as one shorter than a word (`diag_spec.rs`; one test per chunk otherwise).
        if (s_len < batch.effective_word_size && !scans_past(subject_seq_ranges, s_len))
            || diag_hashes.skips_scan()
        {
            // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_extend.c:159-176
            advance_diag_table_offset(
                &mut subject_scratch.diag_table_offset,
                scan.diag_window,
                s_len,
                use_array_indexing,
                hit_level_array,
                hit_len_array,
                &mut diag_hashes.first,
            );
            diag_hashes.advance_rest(s_len);
            return Vec::new();
        }

        // TWO-STAGE LOOKUP: Use separate rolling k-mer for lut_word_length
        if let Some(two_stage) = scan.two_stage_lookup_ref {
            // NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:1673-1684
            // Dispatch point of PAIRPAR: `x_pair_seed::run` does what
            // `two_stage_scan::scan_two_stage_lookup` does (scan, word extension, diagonal
            // table, ungapped extension; in the scopes of `x_pair_seed.rs` and, for a
            // discontiguous table, `x_pair_seed_disc.rs`) with the subject scan in strips
            // and the pairs folded by this thread in the scan order; `continue` ends the
            // one-iteration strand loop. Otherwise `two_stage_scan::scan_two_stage_lookup`
            // runs. `x_pair_seed::wants` asks `run`'s tests of a contiguous table first, so a
            // chunk that `run` would send back at once builds no inputs and makes no call.
            // EXPERIMENT (LOSAT_X_BNUNITS): on a pool the stage runs with the claimants of its
            // subject and the idle threads it finds at the chunk's start (`x_helpers`); with none
            // the reference scan below takes the chunk with the split hook, and the stage the rest
            // from where a thread came (`run` again, from that point); a discontiguous table's `run`
            // does both parts itself, the first on this thread alone (LOSAT_X_BNDCONE), and is asked
            // for every chunk. With `=0` or at one thread, for a contiguous table
            // the gate before the switch (`x_stage_wanted`). The second scan of a sequence, which
            // looks at few hits, asks for no stage (`diag_spec.rs`).
            let x_helpers = chunk_helpers(batch.x_idle, s_id);
            let x_wanted = !diag_hashes.is_verify()
                && (two_stage.disc().is_some()
                    || x_stage_wanted(batch.x_idle, batch.use_parallel, reuse_prelim_hits, || {
                        x_pair_seed::wants(
                            use_array_indexing,
                            scan.window_size,
                            scan.scan_range,
                            !scan.small_na_compressed_query.is_empty(),
                            scan.diagnostics,
                            scan.x_reach_recording,
                        )
                    }));
            let x_inputs = if x_wanted {
                Some(x_pair_seed::Inputs {
                    two_stage,
                    search_seq_packed,
                    s_len,
                    subject_seq_ranges,
                    subject_masked,
                    scan_step: scan.scan_step,
                    query_context_index: scan.query_context_index,
                    query_contexts: scan.query_contexts,
                    query_batches: scan.query_batches,
                    encoded_query_concat_blastna: scan.encoded_query_concat_blastna,
                    encoded_query_concat_blastna_with_sentinels: scan
                        .encoded_query_concat_blastna_with_sentinels,
                    cutoff_scores: scan.cutoff_scores,
                    x_dropoff_scores: scan.x_dropoff_scores,
                    reduced_cutoff_scores: scan.reduced_cutoff_scores,
                    score_matrix: scan.score_matrix,
                    nucl_score_table: scan.nucl_score_table,
                    exact_ungapped: scan.exact_ungapped,
                    diag_offset,
                    diag_hash_window: diag_hash_insert_window(
                        scan.window_size,
                        scan.scan_range,
                        two_stage.word_length(),
                    ),
                    use_array_indexing,
                    window_size: scan.window_size,
                    scan_range: scan.scan_range,
                    small_na_word: !scan.small_na_compressed_query.is_empty(),
                    diagnostics: scan.diagnostics,
                    helpers: x_helpers.as_ref(),
                    one_subject_owner: !batch.use_parallel && reuse_prelim_hits,
                    s_id,
                    ranges_can_step_back: scan.ranges_can_step_back,
                    timing: scan.timing_ref,
                    from: super::x_bnunits::ScanPoint::START,
                })
            } else {
                None
            };
            if let Some(x) = &x_inputs {
                let ran = x_pair_seed::run(
                    x,
                    diag_hashes.stage(),
                    x_pair_seed::DiagArray {
                        levels: &mut *hit_level_array,
                        lens: &mut *hit_len_array,
                        length: scan.diag_table_length as isize,
                        mask: scan.diag_table_mask,
                        size: diag_array_size,
                    },
                    ungapped_hits,
                    x_pair_seed::FoldScratch {
                        own: &mut subject_scratch.x_pair_fold,
                        pool: batch.x_units.map(|units| &units.folds),
                    },
                    &mut subject_scratch.x_dc_latest,
                );
                if let Some(stage) = ran {
                    x_count_stage(x_helpers.as_ref(), s_id, stage);
                    #[cfg(test)]
                    if stage != super::x_bnunits::ChunkStage::Start {
                        let split = stage == super::x_bnunits::ChunkStage::Split;
                        super::x_bnunits::test_record(s_id, "two_stage", split, ungapped_hits);
                    }
                    continue;
                }
            }
            // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:493-498
            // The reference scan of this chunk and the steps of the offset pairs it collects
            // (`two_stage_scan::scan_two_stage_lookup`), with what they read and write, built once per
            // chunk; with the split hook (out of line, `scan_two_stage_split`) when the stage found
            // no idle thread and the scan has more than one strip (`XHelpers::splittable`); a chunk
            // that no stage wants takes no claimant's offer (`XHelpers::close_unless_wanted`).
            if let Some(helpers) = &x_helpers {
                helpers.close_unless_wanted();
            }
            let x_wanting = x_helpers.as_ref().filter(|helpers| helpers.wanted());
            let x_split = x_wanting.filter(|helpers| helpers.splittable());
            let x_stop = two_stage_scan::scan_two_stage_with(
                &two_stage_scan::TwoStageScanInputs {
                    scan,
                    two_stage,
                    search_seq_packed,
                    s_len,
                    subject_seq_ranges,
                    subject_masked,
                    chunk,
                    diag_offset,
                    x_lv_ref,
                    s_idx,
                    s_id,
                },
                &mut two_stage_scan::TwoStageScanState {
                    ungapped_hits: &mut *ungapped_hits,
                    hit_level_array: &mut *hit_level_array,
                    hit_len_array: &mut *hit_len_array,
                    diag_hash: &mut diag_hashes.first,
                    more_hashes: &mut diag_hashes.rest,
                    searched: diag_hashes.searched,
                    offset_pairs: &mut subject_scratch.offset_pairs,
                    dbg_total_s_positions: &mut dbg_total_s_positions,
                    dbg_seeds_found: &mut dbg_seeds_found,
                    dbg_window_seeds: &mut dbg_window_seeds,
                    dbg_ungapped_low: &mut dbg_ungapped_low,
                    dbg_gapped_attempted: &mut dbg_gapped_attempted,
                },
                x_split.map(|helpers| super::x_bnunits::Split::new(helpers, s_id)),
            );
            // EXPERIMENT (LOSAT_X_BNUNITS): the scan stopped where a thread became idle; the
            // stage takes the rest of the chunk from there, on the table and hits the scan left.
            if let Some(from) = x_stop {
                let x = x_pair_seed::Inputs {
                    from,
                    ..x_inputs.expect("BNUNITS: a split chunk has its stage's inputs")
                };
                let ran = x_pair_seed::run(
                    &x,
                    diag_hashes.stage(),
                    x_pair_seed::DiagArray {
                        levels: &mut *hit_level_array,
                        lens: &mut *hit_len_array,
                        length: scan.diag_table_length as isize,
                        mask: scan.diag_table_mask,
                        size: diag_array_size,
                    },
                    ungapped_hits,
                    x_pair_seed::FoldScratch {
                        own: &mut subject_scratch.x_pair_fold,
                        pool: batch.x_units.map(|units| &units.folds),
                    },
                    &mut subject_scratch.x_dc_latest,
                );
                assert!(
                    ran.is_some(),
                    "BNUNITS: the stage of a split chunk did not run"
                );
            }
            x_count_stage(
                x_wanting,
                s_id,
                if x_stop.is_some() {
                    super::x_bnunits::ChunkStage::Split
                } else {
                    super::x_bnunits::ChunkStage::Alone
                },
            );
            #[cfg(test)]
            super::x_bnunits::test_record(s_id, "two_stage", x_stop.is_some(), ungapped_hits);
        }
        if scan.two_stage_lookup_ref.is_none() {
            // Original lookup method (for non-two-stage lookup)
            // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_nascan.c:193-207
            // Dispatch point of LOSAT_X_PAIRPARNA: `x_pair_seed::run_na` does what
            // `na_scan::scan_na_lookup` does (scan, diagonal hash, ungapped extension;
            // one-hit diagonal-hash scope only) with the subject scan in strips on the pool
            // threads and the pairs folded in the scan order; `continue` ends the
            // one-iteration strand loop. Otherwise `na_scan::scan_na_lookup` runs.
            // `x_pair_seed::wants_na` asks `run_na`'s tests first, so a chunk that `run_na`
            // would send back at once builds no inputs and makes no call. EXPERIMENT
            // (LOSAT_X_BNUNITS): the helpers, the gate and the split as for a two-stage table
            // above.
            let x_helpers = chunk_helpers(batch.x_idle, s_id);
            let x_wanted = !diag_hashes.is_verify()
                && x_stage_wanted(batch.x_idle, batch.use_parallel, reuse_prelim_hits, || {
                    x_pair_seed::wants_na(
                        use_array_indexing,
                        scan.window_size,
                        scan.scan_range,
                        scan.diagnostics,
                        scan.x_reach_recording,
                    )
                });
            let x_inputs = if x_wanted {
                Some(x_pair_seed::NaInputs {
                    pv_direct_lookup: scan.pv_direct_lookup_ref,
                    na_lookup: scan.na_lookup_ref,
                    use_direct_lookup: scan.use_direct_lookup,
                    word_length: scan.safe_k,
                    search_seq_packed,
                    s_len,
                    subject_seq_ranges,
                    subject_masked,
                    scan_step: scan.scan_step,
                    query_context_index: scan.query_context_index,
                    query_contexts: scan.query_contexts,
                    query_batches: scan.query_batches,
                    encoded_query_concat_blastna: scan.encoded_query_concat_blastna,
                    cutoff_scores: scan.cutoff_scores,
                    x_dropoff_scores: scan.x_dropoff_scores,
                    reduced_cutoff_scores: scan.reduced_cutoff_scores,
                    score_matrix: scan.score_matrix,
                    nucl_score_table: scan.nucl_score_table,
                    exact_ungapped: scan.exact_ungapped,
                    seed_bound: scan.seed_bound,
                    seed_batch: scan.seed_batch,
                    diag_offset,
                    diag_hash_window: diag_hash_insert_window(
                        scan.window_size,
                        scan.scan_range,
                        scan.safe_k,
                    ),
                    use_array_indexing,
                    window_size: scan.window_size,
                    scan_range: scan.scan_range,
                    diagnostics: scan.diagnostics,
                    helpers: x_helpers.as_ref(),
                    timing: scan.timing_ref,
                    from: super::x_bnunits::ScanPoint::START,
                })
            } else {
                None
            };
            if let Some(x) = &x_inputs {
                if x_pair_seed::run_na(
                    x,
                    diag_hashes.stage(),
                    ungapped_hits,
                    x_pair_seed::FoldScratch {
                        own: &mut subject_scratch.x_pair_fold,
                        pool: batch.x_units.map(|units| &units.folds),
                    },
                ) {
                    x_count_stage(
                        x_helpers.as_ref(),
                        s_id,
                        super::x_bnunits::ChunkStage::Start,
                    );
                    continue;
                }
            }
            // NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:1673-1684
            // The reference scan of this chunk and the steps of the seeds it finds
            // (`na_scan::scan_na_lookup`), with what they read and write, built once per
            // chunk; with the split hook when the stage found no idle thread; a chunk that no
            // stage wants takes no claimant's offer (`XHelpers::close_unless_wanted`).
            if let Some(helpers) = &x_helpers {
                helpers.close_unless_wanted();
            }
            let x_wanting = x_helpers.as_ref().filter(|helpers| helpers.wanted());
            let x_split = x_wanting.filter(|helpers| helpers.splittable());
            let x_stop = na_scan::scan_na_with(
                &na_scan::NaScanInputs {
                    scan,
                    search_seq_packed,
                    s_len,
                    subject_seq_ranges,
                    subject_masked,
                    chunk,
                    diag_offset,
                    x_lv_ref,
                    s_idx,
                    s_id,
                },
                &mut na_scan::NaScanState {
                    ungapped_hits: &mut *ungapped_hits,
                    hit_level_array: &mut *hit_level_array,
                    hit_len_array: &mut *hit_len_array,
                    diag_hash: &mut diag_hashes.first,
                    more_hashes: &mut diag_hashes.rest,
                    searched: diag_hashes.searched,
                    scan_pause_ns: 0,
                    dbg_total_s_positions: &mut dbg_total_s_positions,
                    dbg_seeds_found: &mut dbg_seeds_found,
                    dbg_window_seeds: &mut dbg_window_seeds,
                    dbg_ungapped_low: &mut dbg_ungapped_low,
                    dbg_gapped_attempted: &mut dbg_gapped_attempted,
                },
                x_split.map(|helpers| super::x_bnunits::Split::new(helpers, s_id)),
            );
            // EXPERIMENT (LOSAT_X_BNUNITS): the rest of a split chunk, as above.
            if let Some(from) = x_stop {
                let x = x_pair_seed::NaInputs {
                    from,
                    ..x_inputs.expect("BNUNITS: a split chunk has its stage's inputs")
                };
                let ran = x_pair_seed::run_na(
                    &x,
                    diag_hashes.stage(),
                    ungapped_hits,
                    x_pair_seed::FoldScratch {
                        own: &mut subject_scratch.x_pair_fold,
                        pool: batch.x_units.map(|units| &units.folds),
                    },
                );
                assert!(ran, "BNUNITS: the stage of a split chunk did not run");
            }
            x_count_stage(
                x_wanting,
                s_id,
                if x_stop.is_some() {
                    super::x_bnunits::ChunkStage::Split
                } else {
                    super::x_bnunits::ChunkStage::Alone
                },
            );
            #[cfg(test)]
            super::x_bnunits::test_record(s_id, "na", x_stop.is_some(), ungapped_hits);
        } // end of if/else for two-stage vs original lookup
    } // end of strand loop

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:493-500,560-563
    // The chunk's HSP list from its initial hits (`chunk_hsp_list`), whose count sizes the next
    // batch; then the diagonal table's offset moves on after the chunk, also after a chunk
    // without an initial hit (`Blast_ExtendWordExit` runs inside the word finder, before
    // NCBI's `continue`).
    // No NCBI counterpart: the second scan of a sequence keeps no hit (`diag_spec.rs`).
    let chunk_prelim_hits = if subject_scratch.diag_hashes.is_verify() {
        subject_scratch.ungapped_hits.clear();
        Vec::new()
    } else {
        chunk_hsp_list::<UNGAPPED>(
            batch,
            subject,
            chunk,
            s_seq_packed,
            gap_scratch,
            subject_scratch,
            reuse_prelim_hits,
            true,
        )
    };
    // Suppress unused variable warnings when not in debug mode
    let _ = (
        dbg_total_s_positions,
        dbg_ambiguous_skipped,
        dbg_no_lookup_match,
        dbg_seeds_found,
        dbg_ungapped_low,
        dbg_two_hit_failed,
        dbg_gapped_attempted,
        dbg_window_seeds,
    );
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_extend.c:159-176
    advance_diag_table_offset(
        &mut subject_scratch.diag_table_offset,
        scan.diag_window,
        s_len,
        use_array_indexing,
        &mut subject_scratch.hit_level_array,
        &mut subject_scratch.hit_len_array,
        &mut subject_scratch.diag_hashes.first,
    );
    subject_scratch.diag_hashes.advance_rest(s_len);
    chunk_prelim_hits
}

/// The HSP list of a chunk from the initial hits that its word finder saved
/// (`subject_scratch.ungapped_hits`), counted where `counted` (NCBI's `good_init_extends`, which
/// sizes the next batch): with the block of a database's sequence, which a scan that stops before it
/// drops (`ScanEnd`), or with the batch's for a subject set. A chunk without an initial hit ends
/// with an empty list, as NCBI's chunk loop goes on to the next chunk after its word finder: the
/// saved hits counted are none, and nothing else runs for the chunk: no sort, no gapped stage and
/// its interval tree, no HSP list, and no merge into the subject's list or best-hit filter
/// (`collect_subject_prelim` skips both for an empty list, as NCBI's `continue` does). The empty
/// list returned is the scratch's own buffer when the owner reuses it (`collect_subject_prelim`
/// puts it back), as the gapped stage's empty list was.
/// LOSAT's `-verbose` line of the gapped stage (no NCBI counterpart) is still written for the
/// chunk, with no extension. An ungapped (`-ungapped`) search makes the chunk's HSP list from its
/// initial hits (`prelim_hsp_list::ungapped_hsp_list`); a gapped one sorts them
/// (`prelim_hsp_list::sort_ungapped_hits_for_gapped`) for the gapped loop with its interval tree,
/// purge and sort (`prelim_hsp_list::gapped_hsp_list`).
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:493-500,522-527,555,560-563
#[allow(clippy::too_many_arguments)]
#[inline(always)]
pub(super) fn chunk_hsp_list<const UNGAPPED: bool>(
    batch: &PrelimBatch<'_>,
    subject: &PrelimSubject<'_>,
    chunk: &SubjectChunk,
    s_seq_packed: &[u8],
    gap_scratch: &mut GapAlignScratch,
    subject_scratch: &mut SubjectScratch,
    reuse_prelim_hits: bool,
    counted: bool,
) -> Vec<PrelimHit> {
    let &PrelimSubject {
        s_idx,
        s_id,
        x_prelim_subject,
        ..
    } = subject;
    let s_len = chunk.length;
    let ungapped_hits = &mut subject_scratch.ungapped_hits;
    let prelim_hits = &mut subject_scratch.prelim_hits;
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:1686-1689
    if ungapped_hits.is_empty() {
        if !UNGAPPED && batch.verbose {
            prelim_hsp_list::verbose_gapped_line(std::time::Duration::ZERO, 0, 0, 0);
        }
        return if reuse_prelim_hits {
            std::mem::take(prelim_hits)
        } else {
            Vec::new()
        };
    }
    // No NCBI counterpart: a full list (`X_HITS_MAX`) ends the search with LOSAT's out-of-memory
    // report (`record_full_hit_list`), before the sort numbers its hits or groups them by query;
    // the chunk goes on as one without initial hits.
    if x_hits_full(ungapped_hits) {
        record_full_hit_list(ungapped_hits, batch.db_mask_error, s_idx, chunk.offset);
        return if reuse_prelim_hits {
            std::mem::take(prelim_hits)
        } else {
            Vec::new()
        };
    }
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:1688-1689
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_diagnostics.c:106-112
    if counted {
        subject.extensions(batch).add_chunk(
            ungapped_hits,
            batch.query_batches,
            &mut subject_scratch.diag_hashes,
        );
    }
    if UNGAPPED {
        return prelim_hsp_list::ungapped_hsp_list(ungapped_hits, batch.query_contexts, chunk);
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:1688-1692
    // The initial hits sorted by score for the gapped loop, or grouped by query for its
    // query group tasks (LOSAT_X_QGROUPPAR)
    // (`prelim_hsp_list::sort_ungapped_hits_for_gapped`).
    let x_per_query = if !batch.x_qgroup_batch {
        prelim_hsp_list::PerQuery::No
    } else if reuse_prelim_hits && !batch.use_parallel && !subject.x_claimed {
        prelim_hsp_list::PerQuery::FromStart
    } else if x_qgroup_par::any() {
        prelim_hsp_list::PerQuery::WhenIdle
    } else {
        prelim_hsp_list::PerQuery::No
    };
    // EXPERIMENT (LOSAT_X_BNQGANY): the chunk tasks' stages are its own.
    if x_per_query == prelim_hsp_list::PerQuery::WhenIdle
        && (!reuse_prelim_hits || subject.x_claimed)
    {
        crate::utils::xreach::x_reach!("LOSAT_X_BNQGANY", true);
    }
    let (x_census, x_order, x_asks, total_ungapped) =
        prelim_hsp_list::sort_ungapped_hits_for_gapped(
            ungapped_hits,
            batch.query_contexts,
            x_per_query,
            batch.x_ahead_window.filter(|_| reuse_prelim_hits),
            batch.queries,
        );
    // No NCBI counterpart: the clock of the gapped stage, read only by LOSAT_TIMING's
    // `gapped_ns` and the `-verbose` line (`prelim_hsp_list::gapped_hsp_list`), so it is read
    // only when one of them is on (NCBI's engine reads no clock; the scan's clock is kept the same
    // way, `two_stage_scan::scan_two_stage_lookup`).
    let gapped_start_time =
        (batch.timing_ref.is_some() || batch.verbose).then(std::time::Instant::now);

    // The values the gapped preliminary loop of this chunk
    // (`prelim_hsp_list::gapped_score_list`) and one hit's extension
    // (`prelim_hsp_list::x_prelim_extend`) read, for the query group tasks and the
    // look-ahead helpers on the pool as for this thread.
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:3664-3674
    // No NCBI counterpart: the look-ahead's schedule (scheduling only).
    // No NCBI counterpart: the greedy aligner's view of this chunk's bytes and its copy of the
    // chunk, made on its first fenced call (`XPrelimChunkCopy`), dropped with the chunk's gapped
    // stage: with LOSAT_X_BNMAPPED a buffer of `X_BYTES`, given back to it then.
    let x_chunk_copy = XPrelimChunkCopy::new(
        s_seq_packed,
        super::x_bn_mapped().then_some(&crate::utils::x_mapped::X_BYTES),
    );
    let gapped = prelim_hsp_list::GappedPrelim {
        batch,
        s_idx,
        s_id,
        x_prelim_subject,
        chunk,
        x_chunk_copy: &x_chunk_copy,
        s_seq_packed,
        s_len,
        reuse_prelim_hits,
        total_ungapped,
        batch_calls: (batch.timing_ref.is_some() && batch.query_batches.len() > 1)
            .then(Default::default),
    };
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:522-526,545,555
    // The chunk's gapped HSP list (`prelim_hsp_list::gapped_hsp_list`): the gapped loop per
    // query on the pool (LOSAT_X_QGROUPPAR) or over the chunk's list on this thread with
    // the subject's scratch, then the purge, the sort and the chunk's offset.
    let hits = prelim_hsp_list::gapped_hsp_list(
        &gapped,
        &prelim_hsp_list::GappedDrive {
            x_census: &x_census,
            x_order: &x_order,
            x_asks,
            x_piece: prelim_hsp_list::x_gapped_piece(batch),
            gapped_start_time,
        },
        ungapped_hits,
        prelim_hsp_list::GappedListState {
            interval_tree: &mut subject_scratch.x_tree,
            gap_scratch,
            greedy_align_scratch: &mut subject_scratch.greedy_align_scratch,
            x_may_have_helpers: true,
            prelim_hits,
        },
        &mut subject_scratch.diag_hashes.first,
    );
    if let Some(calls) = &gapped.batch_calls {
        subject_scratch.diag_hashes.note_gapped(calls);
    }
    hits
}

/// Whether a job of the pool's chunk batches that holds `letters` letters takes `chunk` as well:
/// a job is a run of consecutive chunks of a subject of at most `MAX_DBSEQ_LEN` letters in all
/// (at least one chunk), searched in order with one scratch (`collect_subject_prelim`). The job
/// size is NCBI's chunk length: every chunk of an unmasked or soft-masked subject but its last
/// has `MAX_DBSEQ_LEN` letters, so each is a job of its own, as before; the short chunks of a
/// hard-masked subject (one per hard range, series NP, M4a-2b) go together, so that a subject of
/// a few thousand letters is one job on its owner's scratch instead of a batch on the pool,
/// whose fresh scratches per task cost more than the chunks (review F4 of M4a-2b: 78 % of the
/// instructions of a 4-thread run of 4,000 hard-masked subjects of 1,500 letters went to
/// `SubjectScratch::new`). No NCBI counterpart (NCBI's threads take whole subjects).
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
fn job_takes(letters: usize, chunk: &SubjectChunk) -> bool {
    letters + chunk.length <= MAX_DBSEQ_LEN
}

/// The next batch of a subject's chunks for the pool (`collect_subject_prelim`, `HARD`
/// instance) and its partition into jobs: up to `max_jobs` jobs (`job_takes`), from `kept` (the
/// chunk that would have started one more job of the batch before) and then the chunks that
/// `next_chunk` cuts (`None`: the subject's chunks are done), into `chunks` in order, with the end
/// of each job in `chunks` into `job_ends` (both replaced). The chunk that would start job
/// `max_jobs + 1` goes to `kept` for the next batch. Returns whether `next_chunk` ended (no batch
/// follows). A batch of one job is searched serially on the subject's scratch, its jobs on the
/// pool otherwise ([`batch_jobs`]).
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
fn next_chunk_batch(
    chunks: &mut Vec<SubjectChunk>,
    job_ends: &mut Vec<usize>,
    kept: &mut Option<SubjectChunk>,
    max_jobs: usize,
    mut next_chunk: impl FnMut() -> Option<SubjectChunk>,
) -> bool {
    chunks.clear();
    job_ends.clear();
    let mut job_letters = 0usize;
    loop {
        let Some(chunk) = kept.take().or_else(&mut next_chunk) else {
            if !chunks.is_empty() {
                job_ends.push(chunks.len());
            }
            return true;
        };
        if chunks.is_empty() || !job_takes(job_letters, &chunk) {
            if !chunks.is_empty() {
                job_ends.push(chunks.len());
            }
            if job_ends.len() == max_jobs {
                *kept = Some(chunk);
                return false;
            }
            job_letters = 0;
        }
        job_letters += chunk.length;
        chunks.push(chunk);
    }
}

/// The jobs of a batch of `next_chunk_batch`: `chunks` cut at `job_ends`, in order.
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
fn batch_jobs<'a>(chunks: &'a [SubjectChunk], job_ends: &[usize]) -> Vec<&'a [SubjectChunk]> {
    let mut start = 0;
    job_ends
        .iter()
        .map(|&end| {
            let job = &chunks[start..end];
            start = end;
            job
        })
        .collect()
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:1526
// PD-LOSAT-NCBI-DEFECTS 1.21 / 1.122 (rule 3): records the earliest subject (by ordinal id,
// matching `read_db_seq_ranges` and preserving OID order, then by the offset of the chunk,
// `ErrorAt`) whose subject-chunk merge produces an undefined scaled score (outside `Int4`) or
// zero length sum, naming the sequence by its OID (`oid_of(ordinal)`).
#[cold]
#[inline(never)]
fn record_chunk_merge_error(
    error_cell: &ErrorCell,
    s_idx: usize,
    chunk_offset: usize,
    oid_of: impl FnOnce(u32) -> u32,
    program: &str,
) {
    let ordinal = s_idx as u32;
    let oid = oid_of(ordinal);
    let error = crate::algorithm::common::hard_chunk_scan::chunk_merge_undefined_refusal(
        oid, None, program,
    );
    record_first_error(error_cell, (ordinal, chunk_offset), error);
}

/// No NCBI counterpart: where the batch's search met an error: the subject's ordinal id and the
/// offset of the chunk whose list was full or whose merge was refused (0 for a failed read of the
/// subject's masks, which ends the subject before its chunks, `read_db_seq_ranges`).
pub(super) type ErrorAt = (u32, usize);

/// No NCBI counterpart: the batch's error cell (`PrelimBatch::db_mask_error`): the error of the
/// smallest `ErrorAt` recorded (`record_first_error`), which the batch returns after the
/// preliminary stage.
pub(super) type ErrorCell = std::sync::Mutex<Option<(ErrorAt, anyhow::Error)>>;

/// No NCBI counterpart: keeps `error`, met at `at`, in the batch's error cell
/// (`PrelimBatch::db_mask_error`) unless it holds one met at a smaller `ErrorAt` (an earlier
/// subject by ordinal id, or an earlier chunk of the same subject), so that the error reported is
/// the first the one-thread search meets whatever order the threads take. The one-thread loop stops
/// a subject at its first refused merge, while the threads search a batch of its chunks before they
/// merge them, so the out-of-memory report of a later chunk can come first; by subject alone the
/// report of such a subject would change with the thread count. No two different errors have one
/// `ErrorAt`: a full list's chunk is not merged (its list is empty), a failed read ends the subject
/// before its chunks, and a subject's chunks start at increasing offsets, but for hard ranges that
/// start in one byte of packed letters (`next_hard_chunk`), where every chunk but the last holds
/// fewer than 4 letters, less than a word, so it has no hits and no error.
pub(super) fn record_first_error(error_cell: &ErrorCell, at: ErrorAt, error: anyhow::Error) {
    let mut first = error_cell.lock().expect("the error cell is not poisoned");
    if first.as_ref().is_none_or(|(smallest, _)| at < *smallest) {
        *first = Some((at, error));
    }
}

/// No NCBI counterpart: drops the error of the batch's error cell where its sequence is not before
/// the ordinal id `end`, at which the database's scan stopped (`ScanEnd::stopped_at`). The cell keeps
/// the first error by ordinal id, so none of a sequence before `end` is lost.
pub(super) fn drop_errors_from(error_cell: &ErrorCell, end: u32) {
    let mut first = error_cell.lock().expect("the error cell is not poisoned");
    if first
        .as_ref()
        .is_some_and(|((ordinal, _), _)| *ordinal >= end)
    {
        *first = None;
    }
}

/// No NCBI counterpart: a chunk whose list of initial hits is full (`X_HITS_MAX`, LOSAT's bound
/// of a list): records LOSAT's out-of-memory report (`NativeError::out_of_memory`, exit status 4)
/// for subject `s_idx` and its chunk at `chunk_offset` in the batch's error cell
/// (`record_first_error`), which the batch returns after the preliminary stage, and frees the
/// list.
#[cold]
#[inline(never)]
fn record_full_hit_list(
    hits: &mut Vec<UngappedHit>,
    error_cell: &ErrorCell,
    s_idx: usize,
    chunk_offset: usize,
) {
    *hits = Vec::new();
    record_first_error(
        error_cell,
        (s_idx as u32, chunk_offset),
        crate::cli::NativeError::out_of_memory().into(),
    );
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:578-585
// Wraps `record_chunk_merge_error` with the batch's `OidMap` (or identity for `-subject`).
#[cold]
#[inline(never)]
fn record_batch_chunk_merge_error(batch: &PrelimBatch<'_>, s_idx: usize, chunk_offset: usize) {
    record_chunk_merge_error(
        batch.db_mask_error,
        s_idx,
        chunk_offset,
        |ordinal| {
            batch
                .db_oids
                .map_or(ordinal, |oids| oids.oid(ordinal).get())
        },
        batch.program,
    );
}

/// EXPERIMENT (LOSAT_X_BNUNITS, stage D1): the chunk batch of `collect_subject_prelim` that
/// goes to the pool (`chunks`, with `job_ends` for a hard-masked subject's, `kept` and whether the
/// subject's chunks ended, `done`).
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
struct ClaimedBatch<'b> {
    chunks: &'b mut Vec<SubjectChunk>,
    job_ends: &'b mut Vec<usize>,
    kept: &'b mut Option<SubjectChunk>,
    done: bool,
}

/// No NCBI counterpart (scheduling only, EXPERIMENT LOSAT_X_BNUNITS, stage D1): the rest of a
/// hard-masked subject's chunks after a batch of `next_chunk_batch` (`chunks`, `job_ends`,
/// `kept`), appended as one batch without a bound on its jobs. The jobs are the batches': a batch
/// ends only where the kept chunk would start a new job (`job_takes`), so where the batches end
/// moves no job's end.
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
fn x_cut_rest_jobs(
    chunks: &mut Vec<SubjectChunk>,
    job_ends: &mut Vec<usize>,
    kept: &mut Option<SubjectChunk>,
    next_chunk: impl FnMut() -> Option<SubjectChunk>,
) {
    let (mut more, mut more_ends) = (Vec::new(), Vec::new());
    next_chunk_batch(&mut more, &mut more_ends, kept, usize::MAX, next_chunk);
    let base = chunks.len();
    chunks.extend(more);
    job_ends.extend(more_ends.into_iter().map(|end| base + end));
}

/// No NCBI counterpart (scheduling only, EXPERIMENT LOSAT_X_BNUNITS, stage D1): the rest of a
/// subject's search on the pool from the first batch that goes there (`batch`): the subject's
/// chunks after it, cut as the batches cut them (`next_subject_chunk`; a hard-masked subject's
/// jobs by `next_chunk_batch`, whose jobs do not depend on where a batch ends), then every job
/// claimed in order by this thread and the pool's (`x_bnunits::x_claim_chunks`), each chunk
/// searched as its claimant's own (`search_job`, `reuse_prelim_hits`: its list leaves
/// with it), with a scratch per claimant (`chunk_scratches`), and each list merged into `combined`
/// in chunk order as the batches merge theirs (`ChunkMerge`, whose state is the subject's own
/// scratches: the subject's own thread claims with a claimant's), or kept for the subject's
/// hand-over and the merge after it. Only the first chunk is searched on the one-thread table, where that is
/// known; every later one is checked at its merge. Returns `false` when the subject ends at a merge
/// (`ChunkMerge::chunk`: a refused merge, a failed read of a deferred sequence).
///
/// The merge waits for no lock: the merge state is taken with a flag that no thread waits for
/// (`XChunkClaims::store`), and a merge of a worker's subject only keeps what the chunk's search
/// found.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:478-500,565,578-593
/// (the chunk loop of `s_BlastSearchEngineOneContext`: the same chunks and lists, merged in the
/// same order)
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
#[allow(clippy::too_many_arguments)]
fn x_claim_subject_chunks<const UNGAPPED: bool, const HARD: bool, const DEFERRED: bool>(
    scan: &ScanBatch<'_>,
    subject: &PrelimSubject<'_>,
    deferred: Option<&StageBlock<'_>>,
    split_state: &mut SubjectSplitState,
    gap_scratch: &mut GapAlignScratch,
    subject_scratch: &mut SubjectScratch,
    batch_of: ClaimedBatch<'_>,
    combined: &mut Vec<PrelimHit>,
    units: &super::x_bnunits::XUnits,
) -> bool {
    let batch = scan.batch;
    let &PrelimSubject {
        subject_masked,
        dbseq_chunk_overlap,
        ..
    } = subject;
    let ClaimedBatch {
        chunks,
        job_ends,
        kept,
        done,
    } = batch_of;
    if !done {
        let next_chunk = || loop {
            match next_subject_chunk::<HARD>(
                split_state,
                &mut subject_scratch.db_hard_split,
                subject_masked,
                dbseq_chunk_overlap,
            ) {
                SubjectChunkStatus::Done => return None,
                SubjectChunkStatus::NoRange => continue,
                SubjectChunkStatus::Ok(chunk) => return Some(chunk),
            }
        };
        if HARD {
            x_cut_rest_jobs(chunks, job_ends, kept, next_chunk);
        } else {
            chunks.extend(std::iter::from_fn(next_chunk));
        }
    }
    if !HARD {
        job_ends.clear();
        job_ends.extend(1..=chunks.len());
    }
    // the subject's jobs from this batch to its last chunk, as one stage (LOSAT_WASI_THREADS_DEBUG)
    crate::utils::threading::report_stage("blastn", "subject_chunks", job_ends.len(), true);
    let (chunks, job_ends) = (&*chunks, &*job_ends);
    let soft_ranges = split_state.soft_ranges.as_slice();
    let subject = &PrelimSubject {
        x_claimed: true,
        ..*subject
    };
    let merge = ChunkMerge::new(
        scan,
        subject,
        deferred,
        combined,
        gap_scratch,
        subject_scratch,
    );
    let start = merge.start();
    let searched = merge.searched();
    let new_state = || {
        (
            chunk_scratches(scan, subject, searched),
            deferred_window::<DEFERRED>(deferred),
        )
    };
    let search = |(scratches, window): &mut ((GapAlignScratch, SubjectScratch), _), i: usize| {
        // Empty after a failed read, at which the merge ends the subject (`ChunkMerge::chunk`).
        let mut found = (Vec::new(), BatchHandOver::One(HandOver::Nothing));
        if DEFERRED && deferred.is_some_and(StageBlock::x_failed) {
            return found;
        }
        let known = start.as_ref().filter(|_| i == 0);
        if let Some(start) = known {
            scratches.1.diag_hashes.begin_exact(start);
        }
        search_job::<UNGAPPED, HARD, DEFERRED>(
            scan,
            subject,
            soft_ranges,
            std::slice::from_ref(&chunks[i]),
            scratches,
            window,
            true,
            |scratch, hits| {
                // The chunk's initial hits (32 bytes each, millions on a chunk of 5 Mb) leave with
                // it: a claimant keeps its scratch until the subject's last claim, also while it
                // helps other chunks.
                scratch.ungapped_hits = Vec::new();
                found = (hits, scratch.diag_hashes.hand_over(known.is_some()));
            },
        );
        found
    };
    let (merge, every) = super::x_bnunits::x_claim_chunks(
        units,
        job_ends,
        batch.num_threads,
        &new_state,
        &search,
        merge,
        &|merge: &mut ChunkMerge<'_>, i: usize, found| {
            merge.found::<UNGAPPED, DEFERRED>(subject, soft_ranges, &chunks[i], found)
        },
    );
    if every {
        merge.end();
    }
    every
}

/// The preliminary search of one subject's chunks and the merge of their lists: the chunks that
/// `split_state` cuts (`SubjectSplitState::next_chunk`, skipping a chunk without a range), each
/// searched by `prelim_chunk_hits` with the subject's scratches on this thread, or, with a pool of
/// two threads or more (`requested_parallel`; not where the search follows one table,
/// `ScanBatch::one_table`), taken in batches of up to twice the pool's threads jobs (`job_takes`:
/// runs of consecutive chunks of at most `MAX_DBSEQ_LEN` letters in all; `next_chunk_batch` for a
/// hard-masked subject's): a batch of one job, or the serial chunks of LOSAT_X_BNFEWSUBJ, on this
/// thread; else the batch's jobs on the pool, a scratch per worker, each job's chunks in order, their lists collected in
/// chunk order. Each chunk's list is merged into the subject's (`merge_prelim_hit_lists`, with the
/// chunk's offset and overlap), then the subject best-hit filter (`-subject_besthit`). Returns the
/// subject's list. On a one-hit diagonal hash the merge of a batch also makes each chunk's decisions
/// those of the one-thread table (`diag_spec.rs`). A worker's table does not have that table's
/// history: there the lists of the pool's batches are not merged, the list returned is empty, and
/// what the chunks' searches found stays in the table for the subject's hand-over
/// (`DiagHashTable::apart`), after which any thread merges it (`merge_settled`). Where a chunk does not
/// pass the check, the hand-over calls this function with the chunks and the history: then it settles
/// them (`settle_kept_chunks`) and returns an empty list too.
/// `HARD`: the chunks come from the subject's hard ranges (a database sequence of a search with
/// `-db_hard_mask`, `HardSplitState` in the worker's scratch; series NP, M4a-2b decision H1), else
/// from `split_state` (`next_subject_chunk`); an instance of its own, so the other subjects' loops
/// test nothing.
/// `DEFERRED`: the subject is the deferred sequence of the block `deferred` (LOSAT_X_BNREAD): before
/// a chunk whose letters the bytes at hand do not hold, they are read (`StageWindow::refill`), and a
/// failed read ends the subject with no hits and no later chunk; the error is the block's, which
/// the loop that searched the block returns in ordinal order (or `database::search_again`). An
/// instance of its own too: a subject in memory has all its letters in `subject`, tests nothing and
/// cannot fail (`deferred`: `None`).
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:478-483,578-593
/// (the chunk loop of `s_BlastSearchEngineOneContext`)
/// The chunk batches on the pool have no NCBI counterpart (NCBI's threads take whole subjects).
pub(super) fn collect_subject_prelim<
    const UNGAPPED: bool,
    const HARD: bool,
    const DEFERRED: bool,
>(
    scan: &ScanBatch<'_>,
    subject: &PrelimSubject<'_>,
    deferred: Option<&StageBlock<'_>>,
    split_state: &mut SubjectSplitState,
    gap_scratch: &mut GapAlignScratch,
    subject_scratch: &mut SubjectScratch,
) -> Vec<PrelimHit> {
    let batch = scan.batch;
    let &PrelimBatch {
        requested_parallel, ..
    } = batch;
    let &PrelimSubject {
        subject_masked,
        dbseq_chunk_overlap,
        ..
    } = subject;
    let mut combined_prelim_hits: Vec<PrelimHit> = Vec::new();
    // The bytes at hand of a deferred sequence: none yet, so its first chunk's are read.
    let mut window = deferred_window::<DEFERRED>(deferred);
    let mut held = HeldLetters::none(subject);
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/prelim_stage.cpp:82-88
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:478-536
    // A single subject can contain independent chunks. Pool availability
    // is separate from the outer subject traversal's number of jobs.
    // No NCBI counterpart: the second scan of a sequence follows one table through its chunks, on
    // this thread (`diag_spec.rs`).
    if requested_parallel && !scan.one_table && !subject_scratch.diag_hashes.is_verify() {
        #[cfg(all(
            feature = "parallel",
            any(not(target_arch = "wasm32"), feature = "wasm-threads")
        ))]
        {
            // No NCBI counterpart: at a worker's subject's hand-over its chunks are settled, not
            // searched.
            let apart = std::mem::take(&mut subject_scratch.diag_hashes.lead_mut().apart);
            if !apart.is_empty() {
                settle_kept_chunks::<UNGAPPED, HARD, DEFERRED>(
                    scan,
                    subject,
                    deferred,
                    split_state,
                    gap_scratch,
                    subject_scratch,
                    apart,
                );
                return Vec::new();
            }
            // What only the pool's chunk batches read (a build without the parallel feature
            // has none of them).
            let &PrelimBatch {
                num_threads,
                use_parallel,
                x_strips,
                x_kind,
                ..
            } = batch;
            // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:478-536
            // A batch holds up to `max_in_flight` jobs. The chunks of an unmasked or soft-masked
            // subject are jobs of one chunk each (`job_takes`: every chunk but the last has
            // `MAX_DBSEQ_LEN` letters), so its instance takes `max_in_flight` chunks as they
            // come; a hard-masked subject's (`HARD`) are partitioned by `next_chunk_batch`.
            let max_in_flight = num_threads.max(1) * 2;
            let mut chunk_batch = std::mem::take(&mut subject_scratch.chunk_batch);
            chunk_batch.reserve(max_in_flight);
            let mut job_ends: Vec<usize> = Vec::new();
            let mut kept: Option<SubjectChunk> = None;
            let mut done = false;
            loop {
                let jobs = if HARD {
                    done = next_chunk_batch(
                        &mut chunk_batch,
                        &mut job_ends,
                        &mut kept,
                        max_in_flight,
                        || loop {
                            match next_subject_chunk::<HARD>(
                                split_state,
                                &mut subject_scratch.db_hard_split,
                                subject_masked,
                                dbseq_chunk_overlap,
                            ) {
                                SubjectChunkStatus::Done => return None,
                                SubjectChunkStatus::NoRange => continue,
                                SubjectChunkStatus::Ok(chunk) => return Some(chunk),
                            }
                        },
                    );
                    job_ends.len()
                } else {
                    chunk_batch.clear();
                    while chunk_batch.len() < max_in_flight && !done {
                        match next_subject_chunk::<HARD>(
                            split_state,
                            &mut subject_scratch.db_hard_split,
                            subject_masked,
                            dbseq_chunk_overlap,
                        ) {
                            SubjectChunkStatus::Done => done = true,
                            SubjectChunkStatus::NoRange => continue,
                            SubjectChunkStatus::Ok(chunk) => chunk_batch.push(chunk),
                        }
                    }
                    chunk_batch.len()
                };
                if chunk_batch.is_empty() {
                    break;
                }

                // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:264-268
                // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:478-500
                // EXPERIMENT (LOSAT_X_BNFEWSUBJ): a batch whose longest chunk is a large
                // part of its letters (`x_few_subj::serial_chunks`), which this subject's
                // owner searches by itself, searches its chunks in order as one-chunk
                // batches do (strips for each chunk), with the one-thread loop's
                // statements below.
                let x_serial_chunks = !use_parallel
                    && x_strips
                    && x_few_subj::serial_chunks(
                        chunk_batch.iter().map(|chunk| chunk.length),
                        num_threads,
                        x_kind,
                    );
                if !use_parallel && x_strips && chunk_batch.len() > 1 {
                    crate::utils::xreach::x_reach!("LOSAT_X_BNFEWSUBJ", x_serial_chunks);
                }
                // EXPERIMENT (LOSAT_X_BNUNITS, stage D1): a batch of more than one job with the
                // batch's registry goes, with the subject's chunks after it, to the ordered claim,
                // which reports the stage with the subject's whole job count
                // (`x_claim_subject_chunks`).
                let x_units = batch.x_units.filter(|_| jobs > 1 && !x_serial_chunks);
                if x_units.is_none() {
                    crate::utils::threading::report_stage(
                        "blastn",
                        "subject_chunks",
                        jobs,
                        jobs > 1 && !x_serial_chunks,
                    );
                }
                let soft_ranges = split_state.soft_ranges.as_slice();
                // (A last batch of one job after batches whose lists are kept apart is kept too.)
                let kept_apart = !subject_scratch.diag_hashes.lead().apart.is_empty();
                if (jobs == 1 && !kept_apart) || x_serial_chunks {
                    for chunk in chunk_batch.iter() {
                        if DEFERRED && !held.has_chunk(chunk) {
                            match StageWindow::refill(&mut window, chunk) {
                                Some(letters) => held = HeldLetters::new(subject, letters),
                                None => return Vec::new(),
                            }
                        }
                        let subject = if DEFERRED { &held.subject } else { subject };
                        let hits = prelim_chunk_hits::<UNGAPPED>(
                            scan,
                            subject,
                            chunk,
                            soft_ranges,
                            gap_scratch,
                            subject_scratch,
                            true,
                        );
                        let combined = &mut combined_prelim_hits;
                        match merge_chunk_hits::<UNGAPPED>(
                            batch,
                            subject.s_idx,
                            (chunk.offset, chunk.overlap),
                            combined,
                            hits,
                        ) {
                            // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:488-491
                            Some(hits) => subject_scratch.prelim_hits = hits,
                            None => return Vec::new(),
                        }
                    }
                } else if let Some(units) = x_units {
                    // EXPERIMENT (LOSAT_X_BNUNITS, stage D1): this batch and the subject's
                    // chunks after it, claimed in order by this thread and the pool's, each list
                    // merged as it comes in chunk order (`x_claim_subject_chunks`): the switch's
                    // side, on a pool of 2+ threads for a subject of more than one job.
                    crate::utils::xreach::x_reach!("LOSAT_X_BNUNITS", true);
                    if !x_claim_subject_chunks::<UNGAPPED, HARD, DEFERRED>(
                        scan,
                        subject,
                        deferred,
                        split_state,
                        gap_scratch,
                        subject_scratch,
                        ClaimedBatch {
                            chunks: &mut chunk_batch,
                            job_ends: &mut job_ends,
                            kept: &mut kept,
                            done,
                        },
                        &mut combined_prelim_hits,
                        units,
                    ) {
                        return Vec::new();
                    }
                    break;
                } else {
                    let mut merge = ChunkMerge::new(
                        scan,
                        subject,
                        deferred,
                        &mut combined_prelim_hits,
                        gap_scratch,
                        subject_scratch,
                    );
                    let (batch_start, searched) = (merge.start(), merge.searched());
                    let new_scratches = || chunk_scratches(scan, subject, searched);
                    let begin_known = |scratch: &mut SubjectScratch| {
                        batch_start
                            .as_ref()
                            .map(|start| scratch.diag_hashes.begin_exact(start))
                            .is_some()
                    };
                    let mut chunk_results: Vec<(Vec<PrelimHit>, BatchHandOver)> =
                        Vec::with_capacity(chunk_batch.len());
                    if HARD {
                        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:478-500
                        // Each job's chunks one after another with one scratch, as the subject's
                        // own loop searches them.
                        let mut job_results: Vec<Vec<(Vec<PrelimHit>, BatchHandOver)>> =
                            Vec::with_capacity(jobs);
                        batch_jobs(&chunk_batch, &job_ends)
                            .par_iter()
                            .enumerate()
                            .map_init(new_scratches, |state, (job_index, job)| {
                                let mut known = job_index == 0 && begin_known(&mut state.1);
                                let mut lists = Vec::with_capacity(job.len());
                                search_job::<UNGAPPED, HARD, DEFERRED>(
                                    scan,
                                    subject,
                                    soft_ranges,
                                    job,
                                    state,
                                    &mut deferred_window::<DEFERRED>(deferred),
                                    false,
                                    |scratch, hits| {
                                        let known = std::mem::take(&mut known);
                                        lists.push((hits, scratch.diag_hashes.hand_over(known)));
                                    },
                                );
                                lists
                            })
                            .collect_into_vec(&mut job_results);
                        chunk_results.extend(job_results.into_iter().flatten());
                    } else {
                        chunk_batch
                            .par_iter()
                            .enumerate()
                            .map_init(new_scratches, |state, (index, chunk)| {
                                let known = index == 0 && begin_known(&mut state.1);
                                // Empty after a failed read.
                                let mut found = (Vec::new(), BatchHandOver::One(HandOver::Nothing));
                                search_job::<UNGAPPED, HARD, DEFERRED>(
                                    scan,
                                    subject,
                                    soft_ranges,
                                    std::slice::from_ref(chunk),
                                    state,
                                    &mut deferred_window::<DEFERRED>(deferred),
                                    false,
                                    |scratch, hits| {
                                        found = (hits, scratch.diag_hashes.hand_over(known));
                                    },
                                );
                                found
                            })
                            .collect_into_vec(&mut chunk_results);
                    }
                    // Every job of the batch has ended. A failed read of a chunk's bytes, or a
                    // refused merge, ends the subject before a later batch.
                    for (chunk, found) in chunk_batch.iter().zip(chunk_results) {
                        if !merge.found::<UNGAPPED, DEFERRED>(subject, soft_ranges, chunk, found) {
                            return Vec::new();
                        }
                    }
                    merge.end();
                }

                if done {
                    break;
                }
            }
            // The buffer goes back to the scratch for the next subject, so that a database's
            // sequences take no heap for it; a hard-masked subject's can hold a chunk per range.
            if !HARD {
                chunk_batch.clear();
                subject_scratch.chunk_batch = chunk_batch;
            }
        }
        #[cfg(any(
            not(feature = "parallel"),
            all(target_arch = "wasm32", not(feature = "wasm-threads"))
        ))]
        {
            unreachable!("use_parallel is false when parallel threads are disabled");
        }
    } else {
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:478-536
        loop {
            match next_subject_chunk::<HARD>(
                split_state,
                &mut subject_scratch.db_hard_split,
                subject_masked,
                dbseq_chunk_overlap,
            ) {
                SubjectChunkStatus::Done => break,
                SubjectChunkStatus::NoRange => continue,
                SubjectChunkStatus::Ok(chunk) => {
                    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:264-268
                    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:478-500
                    crate::utils::threading::report_stage("blastn", "subject_chunks", 1, false);
                    let soft_ranges = split_state.soft_ranges.as_slice();
                    if DEFERRED && !held.has_chunk(&chunk) {
                        match StageWindow::refill(&mut window, &chunk) {
                            Some(letters) => held = HeldLetters::new(subject, letters),
                            None => return Vec::new(),
                        }
                    }
                    let subject = if DEFERRED { &held.subject } else { subject };
                    let hits = prelim_chunk_hits::<UNGAPPED>(
                        scan,
                        subject,
                        &chunk,
                        soft_ranges,
                        gap_scratch,
                        subject_scratch,
                        true,
                    );
                    let combined = &mut combined_prelim_hits;
                    match merge_chunk_hits::<UNGAPPED>(
                        batch,
                        subject.s_idx,
                        (chunk.offset, chunk.overlap),
                        combined,
                        hits,
                    ) {
                        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:488-491
                        Some(hits) => subject_scratch.prelim_hits = hits,
                        None => return Vec::new(),
                    }
                }
            }
        }
    }
    combined_prelim_hits
}

/// A worker's long subject at its hand-over, where a chunk does not pass the check
/// (`OrdinalCheck::search_apart`): `collect_subject_prelim`, whose parameters these are, on the
/// one-thread table, with `apart`, what the search of the subject's chunks found, in chunk order. The
/// same chunks are cut again, and one whose decisions are not the table's is searched again
/// (`ChunkMerge::chunk`). The chunks stay apart, each with its one-thread list, in the table; after a
/// failed read there is none.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:478-483
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
#[inline(never)]
fn settle_kept_chunks<const UNGAPPED: bool, const HARD: bool, const DEFERRED: bool>(
    scan: &ScanBatch<'_>,
    subject: &PrelimSubject<'_>,
    deferred: Option<&StageBlock<'_>>,
    split_state: &mut SubjectSplitState,
    gap_scratch: &mut GapAlignScratch,
    subject_scratch: &mut SubjectScratch,
    apart: Vec<KeptChunk>,
) {
    let mut chunks = Vec::with_capacity(apart.len());
    loop {
        match next_subject_chunk::<HARD>(
            split_state,
            &mut subject_scratch.db_hard_split,
            subject.subject_masked,
            subject.dbseq_chunk_overlap,
        ) {
            SubjectChunkStatus::Done => break,
            SubjectChunkStatus::NoRange => continue,
            SubjectChunkStatus::Ok(chunk) => chunks.push(chunk),
        }
    }
    assert_eq!(chunks.len(), apart.len(), "every chunk was searched");
    let soft_ranges = split_state.soft_ranges.as_slice();
    let mut merged = Vec::new();
    let mut merge = ChunkMerge::new(
        scan,
        subject,
        deferred,
        &mut merged,
        gap_scratch,
        subject_scratch,
    );
    merge.keeps = true;
    let (alone, batches) = (merge.searched().first(), scan.batch.query_batches.len());
    for (chunk, mut kept) in chunks.iter().zip(apart) {
        let found = std::mem::replace(&mut kept.found, HandOver::Nothing);
        let found = BatchHandOver::of_alone(found, alone, batches);
        if !merge.chunk::<UNGAPPED, DEFERRED>(subject, soft_ranges, chunk, kept, found) {
            break;
        }
    }
    merge.end();
}

/// Merges `hits`, the list of the chunk at `offset` that overlaps the chunk before it by `overlap`
/// letters, into the subject's list so far (`combined`), each NCBI batch's HSPs apart
/// (`TableBatches::merge_apart`), then runs the subject best-hit filter (`-subject_besthit`). An empty
/// list is neither merged nor followed by the filter (the merge of an empty list returns at once, and
/// the filter of an unchanged list removes nothing). Returns the emptied list; `None` after a refused
/// merge, which it records and which ends the subject.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:500,565,578-593
#[inline(always)]
fn merge_chunk_hits<const UNGAPPED: bool>(
    batch: &PrelimBatch<'_>,
    s_idx: usize,
    (offset, overlap): (usize, usize),
    combined: &mut Vec<PrelimHit>,
    hits: Vec<PrelimHit>,
) -> Option<Vec<PrelimHit>> {
    if hits.is_empty() {
        return Some(hits);
    }
    let split = HspListSplit::Subject { offset };
    let merged = (batch.query_batches).merge_apart(combined, hits, |combined, hits| {
        merge_prelim_hit_lists(combined, hits, split, overlap, !UNGAPPED)
    });
    let Ok(hits) = merged else {
        record_batch_chunk_merge_error(batch, s_idx, offset);
        return None;
    };
    if batch.subject_besthit {
        prelim_subject_best_hit(combined, batch.query_lengths);
    }
    Some(hits)
}

/// The list of a worker's long subject whose chunks `chunks` are settled at its hand-over
/// (`diag_spec.rs`): for each NCBI batch its lists merged in chunk order, each list's memory freed as it
/// is merged. Empty after a refused merge. It reads nothing of another subject, so any thread can run
/// it.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:500,565,578-593
pub(super) fn merge_settled<const UNGAPPED: bool>(
    batch: &PrelimBatch<'_>,
    s_idx: usize,
    chunks: BatchChunks,
) -> Vec<PrelimHit> {
    let mut found = Vec::new();
    for chunks in chunks {
        let mut combined = Vec::new();
        for chunk in chunks {
            let KeptChunk {
                offset,
                overlap,
                mut hits,
                merge_order,
                ..
            } = chunk;
            if hits.is_empty() {
                continue;
            }
            // (An empty `combined` takes the list as it is, without the swaps.)
            if !merge_order.is_empty() && !combined.is_empty() {
                let in_order = merge_order.iter().map(|&at| hits[at as usize].clone());
                hits = in_order.collect();
            }
            // (The HSPs are one batch's: nothing to take apart.)
            let split = HspListSplit::Subject { offset };
            if merge_prelim_hit_lists(&mut combined, hits, split, overlap, !UNGAPPED).is_err() {
                record_batch_chunk_merge_error(batch, s_idx, offset);
                return Vec::new();
            }
            if batch.subject_besthit {
                prelim_subject_best_hit(&mut combined, batch.query_lengths);
            }
        }
        if found.is_empty() {
            found = combined;
        } else {
            found.append(&mut combined);
        }
    }
    found
}

/// One job of a batch on the pool (`collect_subject_prelim`, whose parameters these are): the chunks
/// `job` in order with one scratch, which is given to `keep` after each chunk with the chunk's list.
/// `window`: a deferred sequence's bytes at hand (`deferred_window`); its failed read ends the job.
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
#[inline(always)]
fn search_job<const UNGAPPED: bool, const HARD: bool, const DEFERRED: bool>(
    scan: &ScanBatch<'_>,
    subject: &PrelimSubject<'_>,
    soft_ranges: &[(i32, i32)],
    job: &[SubjectChunk],
    state: &mut (GapAlignScratch, SubjectScratch),
    window: &mut Option<StageWindow<'_>>,
    reuse_prelim_hits: bool,
    mut keep: impl FnMut(&mut SubjectScratch, Vec<PrelimHit>),
) {
    let (gap_scratch, subject_scratch) = state;
    let mut held = HeldLetters::none(subject);
    for chunk in job {
        if DEFERRED && !held.has_chunk(chunk) {
            match StageWindow::refill(window, chunk) {
                Some(letters) => held = HeldLetters::new(subject, letters),
                None => break,
            }
        }
        let subject = if DEFERRED { &held.subject } else { subject };
        let hits = prelim_chunk_hits::<UNGAPPED>(
            scan,
            subject,
            chunk,
            soft_ranges,
            gap_scratch,
            subject_scratch,
            reuse_prelim_hits,
        );
        keep(&mut *subject_scratch, hits);
    }
}

/// The bytes at hand of the deferred sequence of `block`, none yet (`None` for a subject in memory).
#[inline(always)]
fn deferred_window<'s, const DEFERRED: bool>(
    block: Option<&'s StageBlock<'s>>,
) -> Option<StageWindow<'s>> {
    if DEFERRED {
        block.map(StageBlock::x_window)
    } else {
        None
    }
}

#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
/// The scratches of a thread that searches chunks of a subject on the pool. Its one-hit diagonal hash
/// is searched without the history of the one-thread table (`begin_spec`), and the merge in chunk
/// order makes each chunk's decisions that table's (`ChunkMerge`, `diag_spec.rs`). The diagonal array
/// and two-hit tables give the same hits whatever came before (`diag_spec.rs`); the two-hit searches
/// where they would not have no parallel chunks (`ScanBatch::one_table`). `searched`: the subject's
/// `BatchHashes::searched`; a batch that is searched again alone (`query_batches.rs`) is so on every
/// thread.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:991-1041
fn chunk_scratches(
    scan: &ScanBatch<'_>,
    subject: &PrelimSubject<'_>,
    searched: BatchSet,
) -> (GapAlignScratch, SubjectScratch) {
    let batch = scan.batch;
    let mut subject_scratch = SubjectScratch::new(
        batch.offset_array_size,
        batch.window_size,
        batch.query_batches.len(),
    );
    subject_scratch.diag_hashes.searched = searched;
    if unordered_hash(scan, subject) {
        subject_scratch.diag_hashes.begin_spec();
    }
    (GapAlignScratch::new(), subject_scratch)
}

#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
/// Whether what a chunk of `subject` finds can depend on the chunks before it through the diagonal
/// table: a one-hit diagonal hash (`diag_spec.rs`), but where a MegaBLAST database index has the
/// subject, whose word finder does not read the table.
fn unordered_hash(scan: &ScanBatch<'_>, subject: &PrelimSubject<'_>) -> bool {
    let index = scan.special_finders.and_then(|special| special.index);
    scan.window_size == 0
        && !scan.use_array_indexing
        && !index.is_some_and(|index| index.is_indexed(subject.s_idx as u32))
}

#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
/// The merge in chunk order of the lists of a subject's chunks that the pool searched
/// (`collect_subject_prelim`'s batches, `x_claim_subject_chunks`, where whichever thread holds
/// the merge runs it), or their check alone (`settle_kept_chunks`): the subject's list so far and the subject's own
/// scratches, which no search of a chunk uses meanwhile.
struct ChunkMerge<'m> {
    scan: &'m ScanBatch<'m>,
    deferred: Option<&'m StageBlock<'m>>,
    combined: &'m mut Vec<PrelimHit>,
    gap_scratch: &'m mut GapAlignScratch,
    subject_scratch: &'m mut SubjectScratch,
    /// The one-thread table after the chunks so far, as chain lengths; none on a worker's table, and
    /// where no chunk depends on the ones before it (`unordered_hash`).
    check: Option<OrdinalCheck>,
    /// Whether the chunks' lists are kept apart for the subject's hand-over
    /// (`DiagHashTable::keep_apart`): the subject's own table does not have the history either; or
    /// for the merge after it (`settle_kept_chunks`).
    keeps: bool,
    /// The bytes of a deferred sequence's chunks that are searched again here: one read serves the
    /// short chunks that follow each other.
    window: Option<StageWindow<'m>>,
}

#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
impl<'m> ChunkMerge<'m> {
    fn new(
        scan: &'m ScanBatch<'m>,
        subject: &PrelimSubject<'_>,
        deferred: Option<&'m StageBlock<'m>>,
        combined: &'m mut Vec<PrelimHit>,
        gap_scratch: &'m mut GapAlignScratch,
        subject_scratch: &'m mut SubjectScratch,
    ) -> Self {
        let unordered_hash = unordered_hash(scan, subject);
        let keeps = unordered_hash && subject_scratch.diag_hashes.lead().is_spec();
        let check = (unordered_hash && !keeps)
            .then(|| OrdinalCheck::of_hashes(&subject_scratch.diag_hashes));
        ChunkMerge {
            scan,
            deferred,
            combined,
            gap_scratch,
            subject_scratch,
            check,
            keeps,
            window: None,
        }
    }

    /// The one-thread table before the first chunk, where it is known: that chunk is searched on it
    /// (`diag_spec.rs`), by the thread that takes it (`BatchHashes::begin_exact`).
    fn start(&self) -> Option<BatchLengths> {
        (self.check.as_ref()).map(|_| BatchLengths::of_hashes(&self.subject_scratch.diag_hashes))
    }

    /// The NCBI batches that this search of the subject searches.
    fn searched(&self) -> BatchSet {
        self.subject_scratch.diag_hashes.searched
    }

    /// `chunk` of what the pool's search of `chunk` found: its list and what it handed over for each
    /// NCBI batch. Where the chunks stay apart on a worker's table, each batch's HSPs and record go to
    /// its own (`BatchHashes::keep_apart`), in a search with the subject best-hit filter without what
    /// the filter is sure to remove (`drop_contained_prelim_hits`).
    fn found<const UNGAPPED: bool, const DEFERRED: bool>(
        &mut self,
        subject: &PrelimSubject<'_>,
        soft_ranges: &[(i32, i32)],
        chunk: &SubjectChunk,
        (hits, found): (Vec<PrelimHit>, BatchHandOver),
    ) -> bool {
        let kept = KeptChunk::of(chunk, hits);
        if !self.keeps {
            return self.chunk::<UNGAPPED, DEFERRED>(subject, soft_ranges, chunk, kept, found);
        }
        if DEFERRED && self.failed() {
            return false;
        }
        let batch = self.scan.batch;
        let hashes = &mut self.subject_scratch.diag_hashes;
        hashes.keep_apart(batch.query_batches, kept, found, |mut kept| {
            if batch.subject_besthit {
                kept.merge_order =
                    drop_contained_prelim_hits(&mut kept.hits, kept.offset, kept.overlap);
            }
            kept
        });
        true
    }

    /// Whether a read of the deferred sequence failed: the chunks kept apart go (the block's error is
    /// what the subject hands over).
    fn failed(&mut self) -> bool {
        let failed = self.deferred.is_some_and(StageBlock::x_failed);
        if failed {
            self.subject_scratch.diag_hashes.drop_apart();
        }
        failed
    }

    /// Merges what the search of `chunk`, the next one in chunk order, found: its list `kept`, or on a
    /// one-hit diagonal hash, for each NCBI batch whose decisions are not the one-thread table's
    /// (`found`), that of its search again (`OrdinalCheck::accepts_batches`, `search_batches_again`).
    /// Where the chunks stay apart (`keeps`, in the settling of the one batch searched) it is kept
    /// instead. `false` ends the subject: after a refused merge (recorded,
    /// `record_batch_chunk_merge_error`) or a failed read of a deferred sequence's bytes (the block's
    /// error).
    ///
    /// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:500,565,578-593
    fn chunk<const UNGAPPED: bool, const DEFERRED: bool>(
        &mut self,
        subject: &PrelimSubject<'_>,
        soft_ranges: &[(i32, i32)],
        chunk: &SubjectChunk,
        mut kept: KeptChunk,
        found: BatchHandOver,
    ) -> bool {
        if DEFERRED && self.failed() {
            return false;
        }
        let batch = self.scan.batch;
        if let Some(check) = self.check.as_mut() {
            if let Err(refused) = check.accepts_batches(found) {
                let held;
                let held = if DEFERRED {
                    if self.window.is_none() {
                        self.window = deferred_window::<DEFERRED>(self.deferred);
                    }
                    match StageWindow::refill(&mut self.window, chunk) {
                        Some(letters) => {
                            held = HeldLetters::new(subject, letters);
                            &held.subject
                        }
                        None => {
                            self.subject_scratch.diag_hashes.drop_apart();
                            return false;
                        }
                    }
                } else {
                    subject
                };
                let (scan, gap_scratch) = (self.scan, &mut *self.gap_scratch);
                let Ok(changed) = check.search_batches_again(
                    refused,
                    batch,
                    subject.extensions(batch),
                    &mut *self.subject_scratch,
                    |scratch| {
                        Ok::<_, std::convert::Infallible>(prelim_chunk_hits::<UNGAPPED>(
                            scan,
                            held,
                            chunk,
                            soft_ranges,
                            gap_scratch,
                            scratch,
                            false,
                        ))
                    },
                    &mut kept.hits,
                );
                if changed {
                    // (A list searched again at the hand-over stays whole: its merge comes next, and
                    // the other sequences wait for the hand-over.)
                    kept.merge_order = Vec::new();
                }
            }
        }
        if self.keeps {
            self.subject_scratch.diag_hashes.lead_mut().keep_apart(kept);
            return true;
        }
        let place = (kept.offset, kept.overlap);
        merge_chunk_hits::<UNGAPPED>(batch, subject.s_idx, place, self.combined, kept.hits)
            .is_some()
    }

    /// After the last chunk: the next batch and the next subject go on from the one-thread table
    /// (nothing to do where `check` is none).
    fn end(self) {
        if let Some(check) = self.check {
            check.begin_batches_again(&mut self.subject_scratch.diag_hashes);
        }
    }
}

/// A deferred subject with the bytes at hand (`StageWindow`), and the letters they hold.
struct HeldLetters<'a> {
    subject: PrelimSubject<'a>,
    /// The first letter held.
    from: usize,
    /// A chunk that ends below this letter is held: `SubjectChunk::packed_range` ends at the held
    /// bytes' end or before it.
    end: usize,
}

impl<'a> HeldLetters<'a> {
    /// `subject` with no letter held.
    #[inline(always)]
    fn none(subject: &PrelimSubject<'a>) -> Self {
        HeldLetters {
            subject: *subject,
            from: 0,
            end: 0,
        }
    }

    /// `subject` with the bytes `letters`.
    fn new(subject: &PrelimSubject<'a>, letters: StageLetters<'a>) -> Self {
        let end = letters.from + letters.packed.len();
        HeldLetters {
            from: letters.from * COMPRESSION_RATIO,
            end: match end == letters.stored {
                true => usize::MAX,
                false => end * COMPRESSION_RATIO,
            },
            subject: PrelimSubject {
                s_seq_packed_full: letters.packed,
                packed_from: letters.from,
                ..*subject
            },
        }
    }

    /// Whether the letters that the search of `chunk` reads are held. True after every refill for
    /// the chunk.
    #[inline(always)]
    fn has_chunk(&self, chunk: &SubjectChunk) -> bool {
        chunk.offset + chunk.length < self.end && self.from <= chunk.offset
    }
}

/// `collect_subject_prelim` of the deferred sequence of `block`. Out of line and cold (a sequence of
/// more than 5,000,003 letters), so that `prelim_subject` has the calls for a subject in memory
/// only.
#[cold]
#[inline(never)]
fn collect_deferred_prelim<const UNGAPPED: bool>(
    scan: &ScanBatch<'_>,
    subject: &PrelimSubject<'_>,
    block: &StageBlock<'_>,
    hard: bool,
    split_state: &mut SubjectSplitState,
    gap_scratch: &mut GapAlignScratch,
    subject_scratch: &mut SubjectScratch,
) -> Vec<PrelimHit> {
    let collect = if hard {
        collect_subject_prelim::<UNGAPPED, true, true>
    } else {
        collect_subject_prelim::<UNGAPPED, false, true>
    };
    collect(
        scan,
        subject,
        Some(block),
        split_state,
        gap_scratch,
        subject_scratch,
    )
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1354,1429-1432
// NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:1677
/// The shortest subject that the preliminary stage searches (the traceback skips the shorter
/// ones too). NCBI skips only an empty subject (`min_subj_seq_length` is 1); one shorter than a
/// word has no word to scan (`BlastNaWordFinder`'s scan range ends below its start), so a
/// non-negative window's scan can skip it, but (`any_length`):
/// - a sequence of a search with a database mask can have a range that ends past its letters,
///   inside its last packed byte, and holds a word ([`scans_past`]);
/// - the seeds of a MegaBLAST database index (`indexed`) can run past the end of a short sequence
///   into the next one of the index's local id, so an indexed search searches it;
/// - with a negative window (`neg_window < 0`), `BlastNaWordFinder` still calls
///   `Blast_ExtendWordExit` with the subject length, moving the carried diagonal table's offset by
///   subject length plus window, which blocks later subjects' words, so any non-empty subject must
///   reach `collect_subject_prelim` -> `neg_chunk_hits` (which exits on a short chunk while
///   honoring masks and `-use_index`);
/// - with `-db_soft_mask` the scan ranges of a later sequence may step back (masks stored out of
///   order), and then the same move of the offset decides which cells of earlier sequences an
///   insert into the diagonal hash takes over (na_ungapped.c:418), and with them which cells
///   that scan still finds, so the short sequence goes to `prelim_chunk_hits`, which moves the
///   offset on. Where no range steps back, every cell of an earlier sequence is dead with or
///   without that move: with one hit it changes nothing until the offset empties the table,
///   and with two hits and a window of at least the word only which of the dead cells an insert
///   takes over.
pub(super) fn shortest_subject(effective_word_size: usize, any_length: bool) -> usize {
    if any_length {
        1
    } else {
        effective_word_size
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:1647-1674
/// Whether one of the soft ranges `ranges` of a chunk of `s_len` letters ends past them: the scan
/// is bounded by the range alone, so a chunk shorter than a word can have a word to scan. (A hard
/// range is its chunk, and `-lcase_masking` gives ranges inside the subject.)
#[cold]
pub(super) fn scans_past(ranges: &[(i32, i32)], s_len: usize) -> bool {
    ranges.iter().any(|&(_, right)| right > s_len as i32)
}

/// The preliminary search of one subject, `search_subject`'s preliminary stage (`scan`: the batch's
/// values and lookup tables, which the preliminary pass passes): the subject's lowercase masks
/// (`-lcase_masking`) and the soft ranges between them, or a database sequence's soft ranges from
/// its stored masks (`-db_soft_mask`, `read_db_soft_ranges`: a read error ends the sequence's
/// search); the early return of a subject shorter than a word; its packed letters and their copy
/// one per byte for the greedy aligner, and the split state of its chunks; the debug line of its
/// cutoffs; then its chunks searched and their lists merged (`collect_subject_prelim`), the soft
/// ranges' buffer given back to the scratch, and the subject's list reaped by the preliminary
/// e-value or by raw score (`reap_prelim`) and, in an ungapped search, finished
/// (`finish_ungapped_prelim`). Returns the list that the preliminary stage gives to the collector
/// (empty after an early return). `subject_ctx` is what `search_subject` read of the call after
/// its early return without a valid context.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1469-1475,1480-1482,1541-1542
/// (one subject of the loop of `BLAST_PreliminarySearchEngine`)
/// `s_BlastSearchEngineCore` (:701-918) searches the subject's chunks
/// (`s_BlastSearchEngineOneContext`), then sets the e-values of the subject's list and reaps it
/// (:870-900).
/// (Always inline: `search_subject` is its one caller and runs once per sequence.)
#[inline(always)]
pub(super) fn prelim_subject<const UNGAPPED: bool>(
    scan: &ScanBatch<'_>,
    subject_ctx: &SubjectCtx<'_>,
    subject: BlastnSubjectRef<'_>,
    gap_scratch: &mut GapAlignScratch,
    subject_scratch: &mut SubjectScratch,
) -> Vec<PrelimHit> {
    let batch = scan.batch;
    let &PrelimBatch {
        effective_word_size,
        use_dp,
        lcase_masking,
        db_mask,
        db_mask_error,
        blastn_debug,
        cutoff_scores,
        ..
    } = batch;
    let &SubjectCtx {
        s_idx,
        s_id,
        s_len_full,
    } = subject_ctx;

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:1647-1667
    // NCBI reference (598d8ae6): c++/src/objtools/readers/fasta.cpp:856-874
    // NCBI reference (598d8ae6): c++/src/objtools/readers/fasta.cpp:1079-1089
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_setup_cxx.cpp:812-826
    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:2550-2556
    // The lowercase masks of the subjects are those of the FASTA records of
    // `-subject`; a database sequence has none.
    let subject_masks = match (subject.letters, subject.store) {
        (Some(letters), _) if lcase_masking => collect_lowercase_masks(letters),
        (None, Some(store)) if lcase_masking => store.lowercase().to_vec(),
        _ => Vec::new(),
    };
    // Unmasked, every chunk carries its range inline (`SeqRanges::Inline`) and no one reads
    // the soft ranges, so none are made (NCBI points them at `full_range`).
    let mut subject_masked = !subject_masks.is_empty();
    let mut soft_ranges = if subject_masked {
        build_subject_seq_ranges_from_masks(subject_masks.as_slice(), s_len_full)
    } else {
        Vec::new()
    };
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/seqsrc_seqdb.cpp:399-405 (cited at
    // `SubjectScratch::db_masks`)
    // With `-db_soft_mask` or `-db_hard_mask` every database sequence is a masked subject
    // (its mask type is set whether or not it has masks; decision D3 of M4a-2): the
    // complement of its stored masks (`BlastnDatabase::seq_ranges_into`), read by the
    // preliminary stage only (the traceback scans nothing), is its soft ranges or, with
    // `-db_hard_mask`, its hard ranges (series NP, M4a-2b decision H1).
    // The read is out of line (`read_db_seq_ranges`, cold): a search without the options
    // pays one test of `db_mask` per sequence and keeps its registers.
    let db_masked = db_mask.is_some();
    if let (true, Some((database, mask))) = (db_masked, db_mask) {
        match read_db_seq_ranges(
            database,
            mask,
            subject.block,
            s_idx,
            s_len_full,
            subject_scratch,
            db_mask_error,
        ) {
            Some(ranges) => {
                soft_ranges = ranges;
                subject_masked = true;
            }
            None => return Vec::new(),
        }
    }

    if s_len_full
        < shortest_subject(
            effective_word_size,
            db_masked
                || scan.neg_window < 0
                || batch
                    .mb_index
                    .is_some_and(|index| index.is_indexed(s_idx as u32)),
        )
    {
        if db_masked {
            subject_scratch.db_soft_ranges = soft_ranges;
            subject_scratch.db_hard_split.end();
        }
        return Vec::new();
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:4019-4025
    // No NCBI counterpart: this subject's packed sequence widened to one base per byte for
    // the preliminary greedy alignment instead: a window around each call's ungapped hit, and
    // the whole chunk once a call reads past its window (made then, shared by every call of
    // that chunk, `chunk_hsp_list`). Off unless the search uses the greedy aligner.
    let x_prelim_subject = XPrelimSubject::new(!use_dp);

    let dbseq_chunk_overlap = DBSEQ_CHUNK_OVERLAP;
    let mut split_state = SubjectSplitState::new(s_len_full, soft_ranges);

    // BLASTN debug: Log cutoff scores for this query-subject pair (once: not where the
    // chunks of a subject searched before are settled, `settle_kept_chunks`)
    if blastn_debug && subject_scratch.diag_hashes.lead().apart.is_empty() {
        subject_ctx.debug_cutoffs(cutoff_scores);
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:478-483,593-599
    // The subject's chunks searched and their lists merged (`collect_subject_prelim`), with what
    // the search of its chunks reads of the subject, built once per subject (what it reads of the
    // batch is `scan`'s, or `special_subject`'s copy's). A database sequence of a search with
    // `-db_hard_mask` takes its chunks from its hard ranges (`HardSplitState`, in the worker's
    // scratch; series NP, M4a-2b decision H1) in an instance of its own, so the chunk loops of
    // every other subject are the base's and the subject pays one test of the mask's kind (`HARD`).
    let hard = db_mask.is_some_and(|(_, mask)| mask.is_hard());
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:1727-1734 (cited at
    // `IndexSeeds::is_indexed`)
    // The seeds of a sequence of an index volume with `-db_hard_mask`, placed into its hard
    // chunks before they are searched (the Owner's answer C to Q-HARDIDX).
    let hard_index = match batch.mb_index {
        Some(index) if hard && index.is_indexed(s_idx as u32) => Some(index.hard_seeds(
            s_idx as u32,
            s_len_full,
            &subject_scratch.db_hard_split.ranges,
            dbseq_chunk_overlap,
        )),
        _ => None,
    };
    let (s_seq_packed_full, deferred): (&[u8], _) = match subject.packed {
        SubjectPacked::InBlock(packed) => (packed, None),
        SubjectPacked::Deferred(block) => (&[], Some(block)),
    };
    let prelim_subject = PrelimSubject {
        s_idx,
        s_id,
        block: subject.block,
        // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_setup_cxx.cpp:836-847
        // The packed letters of the subject set's record (`PreparedSubjects::packed`) or the
        // stored data of the database sequence (`BlastnSubjectRef::packed`), which each chunk
        // takes where it is searched (`chunk_packed`); a deferred sequence's are read there.
        s_seq_packed_full,
        packed_from: 0,
        x_claimed: false,
        x_prelim_subject: &x_prelim_subject,
        subject_masked,
        dbseq_chunk_overlap,
        hard_index: hard_index.as_ref(),
    };
    let mut combined_prelim_hits = if let Some(block) = deferred {
        collect_deferred_prelim::<UNGAPPED>(
            scan,
            &prelim_subject,
            block,
            hard,
            &mut split_state,
            gap_scratch,
            subject_scratch,
        )
    } else if hard {
        collect_subject_prelim::<UNGAPPED, true, false>(
            scan,
            &prelim_subject,
            None,
            &mut split_state,
            gap_scratch,
            subject_scratch,
        )
    } else {
        collect_subject_prelim::<UNGAPPED, false, false>(
            scan,
            &prelim_subject,
            None,
            &mut split_state,
            gap_scratch,
            subject_scratch,
        )
    };
    // The ranges' buffers go back to the scratch for the next database sequence.
    if db_masked {
        subject_scratch.db_soft_ranges = std::mem::take(&mut split_state.soft_ranges);
        subject_scratch.db_hard_split.end();
    }

    finish_prelim::<UNGAPPED>(batch, subject, &mut combined_prelim_hits);
    combined_prelim_hits
}

/// The end of a subject's preliminary search, after its chunks are merged: the reap of its list and, in
/// an ungapped search, the finish (`finish_ungapped_prelim`).
#[inline(always)]
pub(super) fn finish_prelim<const UNGAPPED: bool>(
    batch: &PrelimBatch<'_>,
    subject: BlastnSubjectRef<'_>,
    combined_prelim_hits: &mut Vec<PrelimHit>,
) {
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:885-900
    // The core reaps the list of every search, gapped or not. An ungapped list's scores are still
    // those of the ungapped extensions here: an HSP that is over the e-value threshold with that
    // score is gone before the re-evaluation, which can raise the score: the extension read an
    // ambiguity letter of the subject as one of its bases, or it ran over an HSP already found and
    // scores less than its best stretch, that HSP (more often with `-off_diagonal_range`, which
    // saves extensions below the word cutoff too).
    reap_prelim(batch, combined_prelim_hits);
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1480-1541
    // An ungapped (`-ungapped`) search finishes each subject's HSP list here, in the
    // preliminary stage: the traceback only keeps what this leaves.
    if UNGAPPED && !combined_prelim_hits.is_empty() {
        finish_ungapped_prelim(batch, subject, combined_prelim_hits);
    }
}

/// The reap of a subject's list, gapped or ungapped, after its chunks are merged: each HSP's e-value
/// from its preliminary score, kept in the HSP, and the HSPs over the e-value threshold (under
/// matrix-only scoring: below the raw cutoff, `PrelimReap`) dropped, in place and in order.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:885-888,897-899
/// (`s_BlastSearchEngineCore`) and :654,662-664 (`s_Blast_HSPListReapByPrelimEvalue`, :642-674)
pub(super) fn reap_prelim(batch: &PrelimBatch<'_>, combined_prelim_hits: &mut Vec<PrelimHit>) {
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:885-899
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:642-671
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_parameters.c:868,933
    // This reap happens after preliminary gapped (or ungapped) scoring and before the
    // traceback (or the ungapped re-evaluation), so low preliminary scores cannot survive
    // solely because a later stage finds a high-scoring alignment.
    batch
        .prelim_reap
        .reap(combined_prelim_hits, |prelim| batch.evalue_of(prelim));
}

/// The finish of an ungapped (`-ungapped`) search's subject list in the preliminary stage (the
/// traceback only keeps what it leaves): each HSP re-evaluated on the subject's letters in BLASTNA (a
/// subject set's record, unpacked where the HSPs lie; a database sequence has none here, and the
/// preliminary search's caller finishes its list, `x_ungapped_database_stage`) with the identity
/// test, the score sort, and the e-values with the reap (`ungapped_subject_stage`).
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1492-1497,1521-1526,1534-1536
/// (`BLAST_PreliminarySearchEngine`)
/// The tab that indents line 1535 is written as spaces.
pub(super) fn finish_ungapped_prelim(
    batch: &PrelimBatch<'_>,
    subject: BlastnSubjectRef<'_>,
    combined_prelim_hits: &mut Vec<PrelimHit>,
) {
    let &PrelimBatch {
        encoded_query_concat_blastna,
        encoded_query_concat_nomask,
        score_matrix,
        percent_identity,
        prelim_reap,
        cutoff_scores,
        parallel_pool,
        ..
    } = batch;
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:2645-2668
    // The subject again, unpacked (BLASTNA). A database sequence has none here: the preliminary
    // search's caller unpacks it, for the sequences that keep an HSP, and finishes the list itself
    // (`x_ungapped_database_stage`, lazily as NCBI does).
    let store = subject.store.map(x_stored_letters);
    if store.is_none() && subject.letters.is_none() {
        return;
    }
    let read = |from: usize, to: usize, out: &mut [u8]| match (&store, subject.letters) {
        (Some(store), _) => store.blastna_into(from, to, out),
        (None, Some(letters)) => {
            encode_iupac_to_blastna_into(&letters[from..to], out);
            Ok(())
        }
        (None, None) => unreachable!("a subject without letters returned above"),
    };
    // (`percent_identity` and the cutoffs are the values the traceback
    // (`traceback_subject::traceback_subject`) reads too; the query coverage is reaped by the
    // collector's caller.)
    ungapped_subject_stage(
        combined_prelim_hits,
        subject.length,
        &read,
        parallel_pool,
        encoded_query_concat_blastna,
        encoded_query_concat_nomask,
        score_matrix,
        cutoff_scores,
        percent_identity,
        |prelim| batch.evalue_of(prelim),
        prelim_reap,
    )
    .expect("a subject set's letters are in memory: no read of them fails");
}

#[cfg(test)]
#[path = "prelim_subject_tests.rs"]
mod tests;
