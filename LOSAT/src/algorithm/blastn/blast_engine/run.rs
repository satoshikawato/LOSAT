//! Main BLASTN run function
//!
//! This module contains the main `run()` function that coordinates the BLASTN
//! search process.

use crate::api::local_blast::{FormatOutput, FormatProbe, OutputSink, ReportOutputs};
use crate::common::{evalue_comp, GapEditOp};
use crate::utils::glibc_fma_libm::GlibcLibm;
use crate::wording::{ENGINE_ERROR, QUERY_OPTIONS_ERROR};
use anyhow::Result;
use std::borrow::Cow;
use std::sync::Arc;

use crate::config::NuclScoringSpec;
use crate::core::blast_encoding::{
    encode_iupac_to_blastna, encode_iupac_to_blastna_into, COMPRESSION_RATIO,
};

// Import from parent blastn module (super::super:: because we're in blast_engine/)
use super::super::alignment::{
    blast_get_offsets_for_gapped_alignment,
    blast_get_start_for_gapped_alignment_nucl,
    build_blastna_matrix,
    // NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_gapalign.h:69-80 (BlastGapAlignStruct)
    extend_gapped_heuristic_with_scratch,
    // NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_gapalign.h:69-80 (BlastGapAlignStruct)
    extend_gapped_heuristic_with_traceback_with_scratch,
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:2762-2936 (BLAST_GreedyGappedAlignment)
    // (the score-only call goes through `x_greedy_prelim`, on the one-byte copy of the chunk)
    greedy_gapped_alignment_with_traceback,
    stats_from_edit_ops,
    // NCBI's `query` of a context and `adjusted_subject` of a traceback (c++/src/algo/blast/core/blast_traceback.c:385-389,
    // 466-469)
    AdjustedSubject,
    ContextQuery,
    GapAlignScratch,
    GreedyAlignScratch,
};
// No NCBI counterpart: dispatch of the preliminary greedy alignment
// (NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:4019-4025, BLAST_GreedyGappedAlignment with compressed_subject).
use super::super::alignment::x_fence;
use super::super::alignment::x_greedy_prelim;
use super::super::archive;
use super::super::args::{BlastnArgs, QueryStrand};
use super::super::blast_extend::DiagStruct;
use super::super::coordination::{
    chunk_query_masks, configure_task, prepare_sequence_data, query_masks, reverse_mask_intervals,
    subject_metadata_from_records, x_archive_dust, LookupTables, MaskError, QueryLetters,
    SequenceData, SubjectMetadata,
};
use super::super::disc_lookup::{choose_disc_scan_subject, disc_word_scan_subject};
use super::super::extension::{
    build_compressed_query, build_nucl_score_table, extend_hit_ungapped_approx_ncbi,
    extend_hit_ungapped_exact_ncbi, type_of_word, SmallNaWord, UngappedData,
};
use super::super::filtering::{
    blast_hsp_test_identity_and_length, purge_hsps_with_common_endpoints,
    purge_hsps_with_common_endpoints_ex, reevaluate_hsp_with_ambiguities_gapped, subject_best_hit,
};
use super::super::hsp::{
    adjust_blastn_offsets, get_prelim_hitlist_size, sort_hsplist_by_evalue, sort_hsps_by_score,
    trim_by_max_hsps, update_best_evalue, BlastnHitList, BlastnHsp, BlastnHspList,
    BlastnOutputFormat, HitList, HitListEntry,
};
use super::super::interval_tree::{BlastIntervalTree, TreeHsp};
use super::super::lookup::{
    build_unmasked_ranges, encode_reverse_complement_blastna_into, DiscTemplates,
};
use super::super::lookup::{x_dc_csr, x_mb_lut_keep};
use super::super::pairwise::{pairwise_hits, pairwise_windows, DisplayMasks, Rows as PairwiseRows};
use super::super::query_split::{
    masked_before_part, restrict_masks, restrict_masks_with_letter_before, split_query_batch,
    splits, ChunkQuery, ChunkStep, QueryChunk, ReadFails, SplitBatchSteps, SplitSizes,
};
use super::super::repeat_filter::MasksOutside;
use super::super::scoring::{check_losat_limits, check_scoring_options, ContextKarlin};
use super::super::seqalign::write_blastn_seqalign;
use super::super::tracing as blastn_trace;
use super::super::ungapped;
use crate::blastinput::app::{self as app, Program};
use crate::core::blast_hits::reap_by_query_coverage;
use crate::report::record::QueryNames;
// EXPERIMENT (LOSAT_X_BNSTORE): the subjects' letters read from the records or from packed subjects.
use super::super::x_subject_store::{
    x_blastna_into_pool, x_bnstore, x_pack_records, x_read_subject_stores, PackedRecords,
    SubjectLetters,
};
use crate::blastinput::earlier_records::{EarlierRecords, Keep};
use crate::blastinput::fasta_reader::{
    read_queries, read_subjects, FastaInputSource, FastaRecord, QueryEnd, QueryRecords,
    ReaderConfig,
};
use crate::blastinput::input_files::{open_input, write_empty_subject_warnings_by_length};
use crate::blastinput::packed_records::{PackedSide, PackedSides};
use crate::blastinput::query_batch::{
    BatchCount, LoopBatchSizes, QueryReading, ScopeQueries, ScopeRefusal, NO_DATA_MESSAGE,
};
use crate::blastinput::seq_range::{
    cut_queries, cut_subjects, parse_optional_range, subjects_read, Placements, QueryInput,
    RangeRole, SequenceRange,
};
use crate::report::diag_log::Posts;
use crate::report::pairwise::{
    write_blastn_pairwise_prolog, write_blastn_pairwise_report, BlastnIntro, BlastnPairwiseQuery,
    BlastnPairwiseReport, PairwiseConfig, PairwiseDatabase, PairwiseHit,
};
use crate::report::query_warnings::{query_warning, QueryReads};
use crate::report::subject_titles::SubjectTitles;
use crate::sequence::packed_subject::PackedNucleotide;
use crate::stats::KarlinParams;
use crate::utils::dust::MaskedInterval;

// NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:1673-1676
// EXPERIMENT (PAIRPAR, graduated on 2026-10-22: no variable): the one-hit seed stage of one subject
// chunk scanned in strips by the pool threads and folded in scan order by the owner (a child
// module, so that it uses the private types and kernels of this file without changing them).
#[path = "x_pair_seed.rs"]
mod x_pair_seed;

// EXPERIMENT (LOSAT_X_BNFEWSUBJ): a `-subject` search whose longest 5 Mb unit is a large part of
// its letters searches its subjects, and a batch of chunks the same way its chunks, one at a time
// on the whole pool, so that the seed stage scans each chunk in strips (`x_pair_seed`).
#[path = "x_few_subj.rs"]
mod x_few_subj;

// NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:1673-1684
// EXPERIMENT (LOSAT_X_BNUNITS): the walk of a chunk's scan ranges in segments, with a hook that may
// stop it before a segment and start a later walk there (`ScanHook`: `()`, the reference walk, or
// `Split` where a thread became idle).
#[path = "x_bnunits.rs"]
mod x_bnunits;

// The steps of a hand-over in item order (`x_in_order::InOrder`). A build without threads calls one of
// them.
#[cfg_attr(
    not(all(
        feature = "parallel",
        any(not(target_arch = "wasm32"), feature = "wasm-threads")
    )),
    allow(dead_code)
)]
#[path = "x_in_order.rs"]
mod x_in_order;

// EXPERIMENT (LOSAT_X_BNSTREAM): the subjects of a subject set searched by the pool threads in
// OID order with a bounded window of results handed over in OID order (by the owner with
// LOSAT_X_BNHANDANY=0, else by one of the threads, at first the one that calls the pass,
// `x_bnstream::Window::hands_over`).
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
#[path = "x_bnstream.rs"]
mod x_bnstream;

// LOSAT_X_BNLUTDROP (graduated 2026-10-27): a query batch's lookup tables dropped when its preliminary stage
// ends, before its traceback, as NCBI's traceback stage drops its table.
#[path = "x_lut_drop.rs"]
mod x_lut_drop;

// EXPERIMENT (LOSAT_X_BNQPACK): the query records read before the search held packed in a store,
// each batch's letters made again when the loop takes it and dropped once the batch has encoded
// them, where no report reads them.
#[path = "x_query_drop.rs"]
mod x_query_drop;

// NCBI reference (598d8ae6): c++/src/app/blast/blastn_app.cpp:310-318
// EXPERIMENT (LOSAT_X_RPTSTREAM): the reports of each query batch written when the batch loop of
// `run_in_pool` takes the batch, and the epilogs after the loop (a child module, so that it reads
// the private types of this file).
#[path = "x_rpt_stream.rs"]
mod x_rpt_stream;

// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:2472-2476
// The search of an NCBI BLAST database (`-db`): its reading and its drivers of the
// per-subject kernel of this file (a child module, so that it uses the kernel's private
// types).
#[path = "database.rs"]
mod database;
pub(crate) use database::HeldBlastn;

// No NCBI counterpart: NCBI runs one format in a process.
#[path = "other_answer.rs"]
mod other_answer;
// `-use_index true`: NCBI's loader of the MegaBLAST database index, its error lines and its
// warning, the index that the search uses, and LOSAT's refusals of the indexed searches it does
// not run (line RG item D5b).
#[path = "mb_index.rs"]
mod mb_index;
#[cfg(losat_fuzz)]
pub(crate) use mb_index::exercise_tests::load_index;
// The index files that the loader reads, which `-logfile` must not name (`report::log_inputs`,
// line WQA D26).
pub(crate) use mb_index::{index_volume_names, old_style_names, volume_super_header};
// The search of a query batch with a MegaBLAST database index (`-use_index true`): the index's
// seeds and the indexed word finder (line RG item D5b-2).
#[path = "mb_index_seeds.rs"]
mod mb_index_seeds;

// NCBI reference (598d8ae6): c++/src/algo/blast/core/hspfilter_culling.c (whole file)
// BLASTN `-culling_limit`: the culling writer of the preliminary stage and the culling pipe of
// the traceback (a child module, so that it uses the kernel's private types).
#[path = "culling.rs"]
mod culling;

// NCBI reference (598d8ae6): c++/src/algo/blast/core/hspfilter_besthit.c (whole file)
// BLASTN `-best_hit_overhang` and `-best_hit_score_edge`: the best hit writer of the
// preliminary stage and the best hit pipe of the traceback (a child module, so that it uses the
// kernel's private types).
#[path = "besthit.rs"]
mod besthit;

// NCBI reference (598d8ae6): c++/src/app/blast/blastn_app.cpp:277-300
// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_setup_cxx.cpp:500-603 (the query buffer
// of a batch) and c++/src/algo/blast/core/blast_stat.c:2754-2784 (the ungapped Karlin block of
// each context).
// EXPERIMENT (LOSAT_X_QPREPPAR): both steps of `search_query_batch` as ordered parallel maps on
// the batch's search pool (a child module, so that it reads the private serial function and the
// sentinel of this file).
#[path = "x_query_prep_par.rs"]
mod x_query_prep_par;

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:3850 and
// c++/src/algo/blast/core/blast_traceback.c:375 (the two loops over one subject's HSPs).
// EXPERIMENT (LOSAT_X_QGROUPPAR): both loops of one subject run per query on the batch's search
// pool (a child module, beside the other modules of `search_query_batch`).
#[path = "x_qgroup_par.rs"]
mod x_qgroup_par;

// No NCBI counterpart (scheduling only): whether another thread of the pool has nothing to do,
// asked by the gapped preliminary loop while it runs on its owner thread.
#[path = "x_ask.rs"]
mod x_ask;

// NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:1052-1174 (`s_BlastNaExtend`),
// :1486-1593 (`s_BlastSmallNaExtend`), :631-775 (`s_BlastnDiagTableExtendInitialHit`) and :799-944
// (`s_BlastnDiagHashExtendInitialHit`).
// Steps of one offset pair of a chunk's scan: the word extension of a two-stage table's hit and
// the off-diagonal search of a single word in two-hit mode (a child module, so that it uses the
// private types of this file).
#[path = "pair_extend.rs"]
mod pair_extend;

// NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:1673-1684 (the loop of
// `BlastNaWordFinder`) with `s_BlastNaExtendDirect` (:963-1030) and the scanners of
// c++/src/algo/blast/core/blast_nascan.c.
// The scan of a chunk with a table that is not two-stage and the steps of each seed it finds
// (a child module, so that it uses the private types of this file).
#[path = "na_scan.rs"]
mod na_scan;

// NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:1673-1684 (the loop of
// `BlastNaWordFinder`) with a megablast scanner of c++/src/algo/blast/core/blast_nascan.c
// (`s_MBChooseScanSubject`, :2602) and `s_BlastNaExtend` (na_ungapped.c:1052-1174).
// The scan of a chunk with a two-stage table, which collects the offset pairs and hands each
// batch to the steps of the pairs (a child module, so that it uses the private types of this
// file).
#[path = "two_stage_scan.rs"]
mod two_stage_scan;

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_extend.c:42-65,90-106,109-185 (the
// diagonal table and its exit), c++/src/algo/blast/core/na_ungapped.c:631-775 and :799-944 (the
// diagonal array's and the hash's initial-hit steps) and :1597-1695 (`BlastNaWordFinder`).
// The word finder of a window below 0 (an imported search strategy's `WindowSize`): the one-hit
// steps with a diagonal table that starts at the window and carries its state from one chunk to
// the next (a child module, so that it uses the private types of this file).
#[path = "neg_window.rs"]
mod neg_window;

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:701-918
// (`s_BlastSearchEngineCore`, whose :870-900 set the e-values of the subject's list and reap it),
// :422-602 (`s_BlastSearchEngineOneContext`: the chunk loop, :478-593, and one chunk's word finder
// and HSP list, :487-563) and :1480-1542 (the finish of an ungapped search's list in
// `BLAST_PreliminarySearchEngine`).
// The preliminary search of one subject: its set-up, the chunk loop with its merge, the search of
// one chunk, then the reap by e-value or the `-ungapped` finish (a child module, so that it uses
// the private types of this file).
#[path = "prelim_subject.rs"]
mod prelim_subject;

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:503-578 (the chunk loop of
// `s_BlastSearchEngineOneContext` after the word finder),
// c++/src/algo/blast/core/blast_gapalign.c:3664-4114 (`BLAST_GetGappedScore`; :3850 is the loop
// on the initial hits) and :4719-4775 (`BLAST_GetUngappedHSPList`).
// The preliminary HSP list of one subject chunk from its initial hits: the gapped search's loop,
// its dispatch and the purge and sort after it, or the ungapped search's list (a child module, so
// that it uses the private types of this file).
#[path = "prelim_hsp_list.rs"]
mod prelim_hsp_list;

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_traceback.c:635-692 (the purges, the
// re-evaluation, the score sort and the final interval tree at the end of
// `Blast_TracebackFromHSPList`) and :199-253 (`s_HSPListPostTracebackUpdate`).
// The last two steps of the traceback of one subject (a child module, so that it uses the
// private types of this file).
#[path = "traceback_finish.rs"]
mod traceback_finish;

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_traceback.c:1521-1713 (one subject of
// the loop of `BLAST_ComputeTraceback_MT`: the subject it fetches, :1526-1528,1556-1573, the
// traceback of its lists, :1632-1708, and the search without a traceback, :1691-1696).
// The traceback of one subject: its letters, then the traceback of its kept HSPs or that of an
// ungapped search (a child module, so that it uses the private types of this file).
#[path = "traceback_subject.rs"]
mod traceback_subject;
use traceback_subject::TracedLetters;

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1409-1427 (the loop of
// `BLAST_PreliminarySearchEngine` on the subjects) and c++/src/algo/blast/core/blast_traceback.c:1521
// (the loop of `BLAST_ComputeTraceback_MT` on the subjects' batches).
// The search of one subject by stage, the passes over a batch's subjects (a subject set's in subject
// order, a database's by blocks), the preliminary pass and the traceback pass (a child module, so that
// it uses the private types of this file).
#[path = "subject_passes.rs"]
mod subject_passes;

// NCBI reference (598d8ae6): c++/src/algo/blast/api/prelim_stage.cpp:82-88 (the thread count of a
// preliminary search).
// The batch's clocks, thread request, task configuration and speculative traceback rules (a child
// module, so that it uses the private types of this file).
#[path = "batch_schedule.rs"]
mod batch_schedule;

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_traceback.c:375-605 (the loop of
// `Blast_TracebackFromHSPList`, from the start of one HSP's traceback to its insertion in the tree).
// Where the traceback of one HSP starts, its traceback call, the speculative batch of the
// traceback loop, and the alignment of one HSP in the loop and the HSP it makes (a child module,
// so that it uses the private types of this file).
#[path = "traceback_hsp.rs"]
mod traceback_hsp;

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_traceback.c:259-723
// (`Blast_TracebackFromHSPList`; :365-375,611 are the sort assertion, the interval tree and the
// loop on the HSPs).
// The traceback of one subject's kept HSPs and its loop over one list of them (a child module,
// so that it uses the private types of this file).
#[path = "traceback_list.rs"]
mod traceback_list;

// NCBI reference (598d8ae6): c++/src/app/blast/blastn_app.cpp:277-279
// EXPERIMENT (LOSAT_X_QSTREAM): the records of each query batch read from the query file when the
// batch loop of `run_in_pool` needs them, after a first reading that keeps only each record's
// length (a child module, so that it reads the private types of this file).
#[path = "x_query_stream.rs"]
mod x_query_stream;

// NCBI reference (598d8ae6): c++/src/app/blast/blastn_app.cpp:277-279 (the batch reading that
// LOSAT_X_QSTREAM's first reading precedes).
// That first reading cut into parts at record starts and read by the search's threads (a child
// module, beside `x_query_stream`, which calls it).
#[path = "x_query_scan_par.rs"]
mod x_query_scan_par;

// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_setup_cxx.cpp:152-273,484-658 (the query
// block), c++/src/algo/blast/core/blast_nalookup.c:1227-1368 (the lookup table) and
// c++/src/algo/blast/core/blast_parameters.c:279-419,830-994 (the cutoffs).
// The query block, the lookup table and the cutoffs of a query batch (a child module, so that it
// uses the private types of this file).
#[path = "batch_setup.rs"]
mod batch_setup;

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_nalookup.c:45-185 (the lookup table) and
// c++/src/algo/blast/core/blast_parameters.c:166-233,455-482 (the diagonal container and the
// gapped X-dropoffs).
// What a query batch's search decides once from its queries (its tests use the private types of
// this file).
#[path = "batch_shape.rs"]
mod batch_shape;
use batch_shape::BatchShape;

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_setup.c:455-532
// (`BlastSetup_ScoreBlkInit`), :887-999 (`BLAST_GapAlignSetUp`) and :699-850
// (`BLAST_CalcEffLengths`).
// The Karlin-Altschul blocks, the checks of the set-up and the effective search spaces of a query
// batch's contexts (a child module, so that it uses the private types of this file).
#[path = "context_statistics.rs"]
mod context_statistics;

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1334-1607 (the set-up of
// `BLAST_PreliminarySearchEngine`), c++/src/algo/blast/core/blast_parameters.c:158-277,422-490
// (the X-dropoffs) and c++/src/algo/blast/api/prelim_stage.cpp:141-203 (the threads).
// The values of a query batch's subject search and the schedule of its subjects (a child module,
// so that it uses the private types and modules of this file).
#[path = "subject_env.rs"]
mod subject_env;

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:708-755 (the XML, XML2 and SAM
// branches of `CBlastFormat::x_PrintStructuredReport`); the refusals of the query-anchored reports have
// no NCBI counterpart.
// Parts of `post_process_hits_and_write`, the refusals of outfmt 1 to 4, the SAM writer and the
// structured documents (outfmt 5, 13 to 16), and the subjects' names that the Seq-align, archive and
// SAM writers take (a child module, so that it uses the private types of this file).
#[path = "report_write.rs"]
mod report_write;

/// EXPERIMENT (LOSAT_X_QPREPPAR): the summary line `main` prints at exit. No NCBI
/// counterpart: it prints counters and changes no value NCBI computes.
pub fn x_query_prep_par_print_summary() {
    x_query_prep_par::print_summary();
}

/// EXPERIMENT (LOSAT_X_QGROUPPAR, LOSAT_X_STATS): the summary lines `main` prints at exit.
/// No NCBI counterpart: it prints counters and changes no value NCBI computes.
pub fn x_qgroup_par_print_summary() {
    x_qgroup_par::print_summary();
}

/// EXPERIMENT (LOSAT_X_DIAGLV, LOSAT_X_STATS): the summary line `main` prints at exit. No NCBI
/// counterpart: it prints counters and changes no value NCBI computes.
pub fn x_diag_lv_print_summary() {
    x_diag_lv::print_summary();
}

/// EXPERIMENT (LOSAT_X_BNTBRANGELOG): the summary line `main` prints at exit. No NCBI
/// counterpart: it prints counters and changes no value NCBI computes.
pub fn x_tb_range_print_summary() {
    database::x_tb_range_print_summary();
}

/// EXPERIMENT (LOSAT_X_BNUNITS, LOSAT_X_STATS): the summary line `main` prints at exit. No NCBI
/// counterpart: it prints counters and changes no value NCBI computes.
pub fn x_bnunits_print_summary() {
    x_bnunits::print_summary();
}

/// LOSAT_X_STATS: the summary line of the second scans of `diag_spec.rs`, which `main` prints at exit.
/// No NCBI counterpart: it prints counters and changes no value NCBI computes.
pub fn x_diag_spec_print_summary() {
    diag_spec::print_summary();
}

/// EXPERIMENT (LOSAT_X_BNSORTINPLACE, LOSAT_X_STATS): the summary line `main` prints at exit. No
/// NCBI counterpart: it prints counters and changes no value NCBI computes.
pub fn x_bn_sort_print_summary() {
    if crate::utils::xstats::on() {
        let sorts = X_SORTS_IN_PLACE.load(std::sync::atomic::Ordering::Relaxed);
        if sorts > 0 {
            crate::report::ostream::diag_line!(
                "[X_STATS] BNSORTINPLACE sorts={} hits={}",
                sorts,
                X_HITS_SORTED_IN_PLACE.load(std::sync::atomic::Ordering::Relaxed)
            );
        }
    }
}

/// EXPERIMENT (LOSAT_X_BNREAD, LOSAT_X_STATS): the summary line `main` prints at exit. No NCBI
/// counterpart: it prints counters and changes no value NCBI computes.
pub fn x_bn_read_print_summary() {
    database::x_bn_read_print_summary();
}

/// LOSAT_X_BNLUTDROP (graduated 2026-10-27): the summary line `main` prints at exit (LOSAT_TIMING). No NCBI
/// counterpart: it prints counters and changes no value NCBI computes.
pub fn x_lut_drop_print_summary() {
    x_lut_drop::print_summary();
}

/// EXPERIMENT (LOSAT_X_BNQPACK): the summary line `main` prints at exit (LOSAT_TIMING). No NCBI
/// counterpart: it prints counters and changes no value NCBI computes.
pub fn x_query_drop_print_summary() {
    x_query_drop::print_summary();
}

// NCBI reference (598d8ae6): c++/include/algo/blast/core/ncbi_math.h:160-161
const NCBIMATH_LN2: f64 = std::f64::consts::LN_2; // the same f64 as NCBI's literal

// NCBI reference (598d8ae6): c++/include/algo/blast/core/gapinfo.h:43-61
fn format_gap_edit_ops_for_trace(ops: &[GapEditOp]) -> String {
    let mut out = String::from("[");
    for (idx, op) in ops.iter().enumerate() {
        if idx > 0 {
            out.push(',');
        }
        match *op {
            GapEditOp::Sub(n) => {
                out.push('S');
                out.push_str(&n.to_string());
            }
            GapEditOp::Del(n) => {
                out.push('D');
                out.push_str(&n.to_string());
            }
            GapEditOp::Ins(n) => {
                out.push('I');
                out.push_str(&n.to_string());
            }
        }
    }
    out.push(']');
    out
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:1887-1890
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:1923-1928
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_stat.c:4157-4171
fn calculate_blastn_context_statistics(
    raw_score: i32,
    params: &crate::stats::KarlinParams,
    eff_searchsp: i64,
    round_down_evalue_score: bool,
) -> (f64, f64) {
    let log_k = params.k.glibc_ln();
    let bit_score = (params.lambda * (raw_score as f64) - log_k) / NCBIMATH_LN2;
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:1864-1870
    let evalue_score = if round_down_evalue_score {
        raw_score & !1
    } else {
        raw_score
    };
    let e_value = crate::stats::karlin::evalue_from_raw_score_with_log_k(
        evalue_score,
        params,
        log_k,
        eff_searchsp as f64,
    );
    (bit_score, e_value)
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:662-664
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:1996-1998
// The HSP survives unless `evalue > cutoff`, the same comparison as C (a NaN
// e-value survives, and a NaN `-evalue`, which NCBI's option check lets pass, keeps every HSP).
#[allow(clippy::neg_cmp_op_on_partial_ord)]
fn hsp_survives_evalue_reap(evalue: f64, cutoff: f64) -> bool {
    !(evalue > cutoff)
}

/// The reap of a subject's preliminary HSP list after its e-values are computed (and kept in the
/// HSPs), chosen once for the batch: by the e-value threshold, or, under matrix-only scoring, by
/// the raw score.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:891-899 (the same at
/// 1527-1535 for an ungapped search's finish)
#[derive(Clone, Copy, Debug, PartialEq)]
pub(super) enum PrelimReap {
    /// `s_Blast_HSPListReapByPrelimEvalue`: an HSP whose e-value is above the threshold
    /// (`hit_params->prelim_evalue`, the e-value option) is dropped (`hsp_survives_evalue_reap`).
    Evalue(f64),
    /// `Blast_HSPListReapByRawScore`: an HSP whose raw score is below the hit-saving option's
    /// cutoff score (`-min_raw_gapped_score`, 0 when not given) is dropped.
    RawScore(i32),
}

impl PrelimReap {
    /// The reap of a search: by raw score under matrix-only scoring, else by e-value.
    ///
    /// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:2087-2097
    /// (`Blast_HSPListReapByRawScore`)
    /// `min_raw_gapped_score` is `TaskConfig::min_raw_gapped_score` (the option above 0): a cutoff
    /// of 0 or less keeps every HSP, whose scores are positive.
    pub(super) fn new(
        matrix_only: bool,
        min_raw_gapped_score: Option<i32>,
        evalue_threshold: f64,
    ) -> Self {
        if matrix_only {
            PrelimReap::RawScore(min_raw_gapped_score.unwrap_or(0))
        } else {
            PrelimReap::Evalue(evalue_threshold)
        }
    }

    /// Each HSP's e-value (`evalue_of`) kept in it, and the HSPs that the reap drops removed, in
    /// place and in order. The choice is made outside the loop over the HSPs.
    #[inline]
    fn reap(self, hits: &mut Vec<PrelimHit>, evalue_of: impl Fn(&PrelimHit) -> f64) {
        match self {
            PrelimReap::Evalue(threshold) => hits.retain_mut(|hit| {
                hit.prelim_evalue = evalue_of(hit);
                hsp_survives_evalue_reap(hit.prelim_evalue, threshold)
            }),
            PrelimReap::RawScore(cutoff) => hits.retain_mut(|hit| {
                hit.prelim_evalue = evalue_of(hit);
                hit.prelim_score >= cutoff
            }),
        }
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:4155-4160
const MAX_SUBJECT_OFFSET: i32 = 90000;
const MAX_TOTAL_GAPS: i32 = 3000;

// NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_gapalign.h:54
// NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_hits.h:192
// The constants of NCBI's chunks and the chunks of hard ranges have one owner,
// `core::subject_split`, which the refusals of `-db_hard_mask` read too.
use crate::core::subject_split::{HardSplitState, DBSEQ_CHUNK_OVERLAP, MAX_DBSEQ_LEN};
// NCBI reference (598d8ae6): c++/include/algo/blast/core/lookup_wrap.h:119
const OFFSET_ARRAY_SIZE: usize = 4096;

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_encoding.c:120-121
const NUCL_SENTINEL: u8 = 0x0F;

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:1534-1539
const OVERLAP_DIAG_CLOSE: i32 = 10;

// NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_extend.h:50-54
const DIAGHASH_NUM_BUCKETS: usize = 512;
const DIAGHASH_CHAIN_LENGTH: usize = 256;

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:122-143
struct SubjectSplitState {
    full_right: i32,
    hard_ranges: [(i32, i32); 1],
    soft_ranges: Vec<(i32, i32)>,
    hm_index: usize,
    sm_index: usize,
    offset: i32,
    next: i32,
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:264-276
#[derive(Clone)]
enum SeqRanges {
    Inline { range: (i32, i32) },
    SoftRangesFull,
    SoftRangesSlice { start_idx: usize, count: usize },
}

impl SeqRanges {
    /// The chunk's ranges: the one range, the subject's soft ranges, or a cut of them
    /// (`cut_soft_ranges`). The first two are what every chunk of an unmasked subject reads, so
    /// they are taken where the chunk is searched; the cut stays a call.
    #[inline(always)]
    fn as_slice<'a>(
        &'a self,
        soft_ranges: &'a [(i32, i32)],
        scratch: &'a mut Vec<(i32, i32)>,
        chunk_offset: i32,
        chunk_length: i32,
    ) -> &'a [(i32, i32)] {
        match self {
            SeqRanges::Inline { range } => std::slice::from_ref(range),
            SeqRanges::SoftRangesFull => soft_ranges,
            SeqRanges::SoftRangesSlice { start_idx, count } => Self::cut_soft_ranges(
                soft_ranges,
                scratch,
                *start_idx,
                *count,
                chunk_offset,
                chunk_length,
            ),
        }
    }

    /// The soft ranges `start_idx..start_idx + count` of the subject in the chunk's coordinates,
    /// clipped to the chunk, in `scratch`.
    ///
    /// NCBI clips the right end of the last range only. An inverted stored mask (start after end)
    /// can put another one across the chunk's end; a search that would scan a word there is refused
    /// (`blastinput::db_mask::first_past_scan`). Each is cut to the letters of the bytes that the
    /// chunk's readers hold (`SubjectChunk::packed_range`), which their unchecked reads rely on: it
    /// takes no word from a search that is not refused, and in the subject's last chunk nothing, as
    /// its ranges end inside the last stored byte (`core::subject_split::clip_to_packed`).
    #[inline(never)]
    fn cut_soft_ranges<'a>(
        soft_ranges: &[(i32, i32)],
        scratch: &'a mut Vec<(i32, i32)>,
        start_idx: usize,
        count: usize,
        chunk_offset: i32,
        chunk_length: i32,
    ) -> &'a [(i32, i32)] {
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:184-198
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:298-308
        let start = start_idx;
        scratch.clear();
        if scratch.capacity() < count {
            scratch.reserve(count.saturating_sub(scratch.capacity()));
        }
        let end_idx = start.saturating_add(count);
        let held = (chunk_length / COMPRESSION_RATIO as i32 + 1) * COMPRESSION_RATIO as i32;
        for &(left, right) in soft_ranges[start..end_idx].iter() {
            scratch.push((left - chunk_offset, (right - chunk_offset).min(held)));
        }
        if let Some(first) = scratch.first_mut() {
            if first.0 < 0 {
                first.0 = 0;
            }
        }
        if let Some(last) = scratch.last_mut() {
            if last.1 > chunk_length {
                last.1 = chunk_length;
            }
        }
        scratch.as_slice()
    }
}

#[derive(Clone)]
struct SubjectChunk {
    offset: usize,
    length: usize,
    seq_ranges: SeqRanges,
    masked: bool,
    overlap: usize,
}

impl SubjectChunk {
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:243-250
    /// The packed letters that the search of this chunk reads, cut from its subject's packed
    /// letters (4 letters per byte, the count in the last byte): from the byte of the
    /// chunk's first letter (`offset`, a multiple of 4) through the byte that holds letter
    /// `offset + length`, or to the subject's stored end where that comes first. NCBI hands the
    /// chunk to its readers as the subject's packed sequence from the chunk's first byte, with the
    /// chunk's length as the subject's length; the cut is what its readers reach from there. The
    /// `+ 1` byte is the one that holds letter `offset + length`, the first after the chunk: the
    /// right extension of a small-NA word ending there reads it and takes 0 of its letters
    /// (`SmallNaWord::extend_aligned_one_byte`, extension.rs), the scans' whole rounds read it where
    /// it is there (bounded by the slice's length, its letters shifted out: `x_whole_rounds`). For
    /// the subject's last chunk the byte is the stored last byte, so the cut is the whole tail.
    ///
    /// A soft range ends past its chunk only for stored `-db_soft_mask` masks (those of
    /// `-lcase_masking` end inside the letters). In a subject's last chunk, its only one too, it can
    /// end past the sequence, inside its last stored byte (`core::subject_split::clip_to_packed`),
    /// and in a chunk before that no further than this cut (`SeqRanges::cut_soft_ranges`). A hard
    /// range is its chunk.
    ///
    /// Returned as the stored bytes `[start, end)` of the subject (`stored`: its number of stored
    /// bytes, or the end of those held). A debug build cuts every chunk's letters to it
    /// (`PrelimSubject::chunk_packed`), which proves the bound for the reads of a deferred database
    /// sequence, which end there (`database::StageWindow::refill`).
    #[inline(always)]
    fn packed_range(&self, stored: usize) -> (usize, usize) {
        let start = self.offset / COMPRESSION_RATIO;
        let end = ((self.offset + self.length) / COMPRESSION_RATIO + 1).min(stored);
        (start, end)
    }
}

enum SubjectChunkStatus {
    Done,
    NoRange,
    Ok(SubjectChunk),
}

impl SubjectSplitState {
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:146-184
    fn new(subject_len: usize, soft_ranges: Vec<(i32, i32)>) -> Self {
        let full_right = subject_len as i32;
        Self {
            full_right,
            // One range, as NCBI's `&(backup->full_range)`: an array, not a vector per subject.
            hard_ranges: [(0, full_right)],
            soft_ranges,
            hm_index: 0,
            sm_index: 0,
            offset: 0,
            next: 0,
        }
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:221-310 (the arithmetic of
    // `core::subject_split::HardSplitState::next_chunk` on `&full_range`, kept here for the default
    // path's code: one function for both cost the chunk loop 14 instructions per subject, review 2
    // S1 of M4a-2b)
    fn next_chunk(&mut self, subject_masked: bool, chunk_overlap: usize) -> SubjectChunkStatus {
        if self.next >= self.full_right {
            return SubjectChunkStatus::Done;
        }

        let residual = (self.next as usize) % COMPRESSION_RATIO;
        self.offset = self.next - residual as i32;
        let offset = self.offset;

        let hard_right = self
            .hard_ranges
            .get(self.hm_index)
            .map(|r| r.1)
            .unwrap_or(self.full_right);

        let length = if offset + (MAX_DBSEQ_LEN as i32) < hard_right {
            self.next = offset + MAX_DBSEQ_LEN as i32 - chunk_overlap as i32;
            MAX_DBSEQ_LEN
        } else {
            let len = (hard_right - offset).max(0) as usize;
            self.hm_index = self.hm_index.saturating_add(1);
            self.next = if self.hm_index < self.hard_ranges.len() {
                self.hard_ranges[self.hm_index].0
            } else {
                self.full_right
            };
            len
        };

        let no_chunking = offset == 0 && residual == 0 && self.next == self.full_right;
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:264-276
        let seq_ranges = if no_chunking {
            if subject_masked {
                SeqRanges::SoftRangesFull
            } else {
                SeqRanges::Inline {
                    range: (0, length as i32),
                }
            }
        } else if !subject_masked {
            SeqRanges::Inline {
                range: (residual as i32, length as i32),
            }
        } else {
            debug_assert_eq!(residual, 0);
            // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:279-291
            let start = offset;
            let end = offset + length as i32;
            let mut i = self.sm_index;
            while i < self.soft_ranges.len() && self.soft_ranges[i].1 < start {
                i += 1;
            }
            let start_idx = i;
            while i < self.soft_ranges.len() && self.soft_ranges[i].0 < end {
                i += 1;
            }
            let count = i - start_idx;
            self.sm_index = i.saturating_sub(1);
            if count == 0 {
                return SubjectChunkStatus::NoRange;
            }
            SeqRanges::SoftRangesSlice { start_idx, count }
        };

        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:579-584
        let range_start = if self.hm_index < self.hard_ranges.len() {
            self.hard_ranges[self.hm_index].0
        } else {
            self.full_right
        };
        let overlap = if offset == range_start {
            0
        } else {
            chunk_overlap
        };

        SubjectChunkStatus::Ok(SubjectChunk {
            offset: offset as usize,
            length,
            seq_ranges,
            masked: subject_masked,
            overlap,
        })
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:264-276 (cited at
// `SubjectSplitState::next_chunk`): the "no chunking" branch takes the soft ranges, the full
// range of a hard-masked subject (blast_engine.c:162-164); else `[residual, length)`.
/// `SubjectSplitState::next_chunk` of a subject with hard ranges (`-db_hard_mask`, series NP,
/// M4a-2b decision H1): the next chunk that the worker's `db_hard_split` cuts (NCBI's arithmetic,
/// `core::subject_split::HardSplitState::next_chunk`, which the refusals of `HardMaskShape` read
/// too), scanned from its residual (`SeqRanges::Inline`), of `right - offset` letters: 0 for a
/// hard range of no letters (a mask at 0, masks that touch), whose `Blast_ExtendWordExit` still
/// moves the diagonal offset on by the window (`collect_prelim_hits_for_chunk`). NCBI's "no
/// chunking" branch scans the full range instead, which is the chunk's `[0, length)` but for a
/// chunk from the start that a mask running to the end follows: LOSAT scans that chunk alone
/// (series NP, M4a-2c: the approved NCBI defect of `blastinput::db_mask::TAIL_MASK_SEARCHED_WORD`;
/// below that word `HardMaskShape::TailMask` refuses the sequence before the search). After the
/// last hard range NCBI reads the overlap one `SSeqRange` past the list (another sequence's mask
/// end, or unset memory; SURVEY §7.3 of M4a-2): LOSAT takes `dbseq_chunk_overlap` there, as the
/// unmasked search does for every sequence over `MAX_DBSEQ_LEN` letters (`(&full_range)[1]`); it
/// decides a merge across a mask only in the shape `HardMaskShape::ShortLastMask` refuses
/// (decision H5), while the final chunk of a last range over `MAX_DBSEQ_LEN` letters merges with
/// the chunk before it in the same range (decision B-d). Cold and out of line: the other
/// subjects' chunk loops never call it.
#[cold]
#[inline(never)]
fn next_hard_chunk(hard: &mut HardSplitState, chunk_overlap: usize) -> SubjectChunkStatus {
    match hard.next_chunk(chunk_overlap) {
        None => SubjectChunkStatus::Done,
        Some(chunk) => SubjectChunkStatus::Ok(SubjectChunk {
            offset: chunk.offset,
            length: chunk.letters(),
            seq_ranges: SeqRanges::Inline {
                range: (chunk.residual as i32, chunk.length),
            },
            masked: true,
            overlap: chunk.overlap,
        }),
    }
}
/// The next chunk of a subject: of its hard ranges (`HARD`: a database sequence of a search with
/// `-db_hard_mask`, whose ranges the worker's `db_hard_split` holds), else of its
/// `SubjectSplitState`. `HARD` is a constant of the chunk loop's instance
/// (`prelim_subject::collect_subject_prelim`), so the loops of the other subjects test nothing.
#[inline(always)]
fn next_subject_chunk<const HARD: bool>(
    split: &mut SubjectSplitState,
    hard: &mut HardSplitState,
    subject_masked: bool,
    chunk_overlap: usize,
) -> SubjectChunkStatus {
    if HARD {
        next_hard_chunk(hard, chunk_overlap)
    } else {
        split.next_chunk(subject_masked, chunk_overlap)
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:4163-4191
#[inline]
fn adjust_subject_range(
    subject_offset: &mut i32,
    subject_length: &mut i32,
    query_offset: i32,
    query_length: i32,
) -> i32 {
    let mut start_shift: i32 = 0;
    if *subject_length < MAX_SUBJECT_OFFSET {
        return start_shift;
    }

    let s_offset = *subject_offset;
    let max_extension_left = query_offset + MAX_TOTAL_GAPS;
    let max_extension_right = query_length - query_offset + MAX_TOTAL_GAPS;

    if s_offset <= max_extension_left {
        start_shift = 0;
    } else {
        start_shift = s_offset - max_extension_left;
        *subject_offset = max_extension_left;
    }

    let adjusted_end = std::cmp::min(*subject_length, s_offset + max_extension_right);
    *subject_length = adjusted_end - start_shift;
    start_shift
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_extend.c:159-182
// (Always inline: it runs once per chunk, so once per sequence of a database of short ones.)
#[inline(always)]
fn advance_diag_table_offset(
    diag_table_offset: &mut i32,
    diag_window: i32,
    subject_len: usize,
    use_array_indexing: bool,
    hit_level_array: &mut [DiagStruct],
    hit_len_array: &mut [u8],
    diag_hash: &mut DiagHashTable,
) {
    if use_array_indexing {
        if *diag_table_offset >= i32::MAX / 4 {
            *diag_table_offset = diag_window;
            let init_diag = DiagStruct {
                last_hit: -diag_window,
                flag: 0,
            };
            hit_level_array.fill(init_diag);
            if !hit_len_array.is_empty() {
                hit_len_array.fill(0);
            }
        } else {
            *diag_table_offset = diag_table_offset.saturating_add(subject_len as i32 + diag_window);
        }
    } else {
        // No NCBI counterpart: a chunk searched without the one-thread history hands over what
        // its check needs (`diag_spec.rs`); one test on every other table.
        diag_hash.spec_chunk_end(subject_len);
        if diag_hash.offset >= i32::MAX / 4 {
            // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_extend.c:174-179
            diag_hash.occupancy = 1;
            diag_hash.offset = diag_hash.window;
            diag_hash.backbone.fill(0);
            // EXPERIMENT (LOSAT_X_DIAGLV, `x_diag_lv.rs`): every chain is empty now. No NCBI
            // counterpart (empty while the switch is off).
            diag_hash.max_level.fill(i32::MIN);
            // EXPERIMENT (LOSAT_X_DIAGLV2, `x_diag_lv.rs`): no bucket has an insert now. No NCBI
            // counterpart (empty while the switch is off).
            diag_hash.x_last.fill(x_diag_lv::LvLast::EMPTY);
            #[cfg(debug_assertions)]
            {
                diag_hash.x_last_fresh = true;
            }
        } else {
            // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_extend.c:180-181
            diag_hash.offset = diag_hash
                .offset
                .saturating_add(subject_len as i32 + diag_hash.window);
        }
    }
}

// NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_extend.h:62-71
#[derive(Clone, Copy, Default)]
struct DiagHashCell {
    diag: i32,
    level: i32,
    hit_saved: bool,
    hit_len: i32,
    next: u32,
}

// NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_extend.h:97-106
struct DiagHashTable {
    num_buckets: usize,
    occupancy: u32,
    capacity: u32,
    backbone: Vec<u32>,
    chain: Vec<DiagHashCell>,
    offset: i32,
    window: i32,
    // EXPERIMENT (LOSAT_X_DIAGLV, `x_diag_lv.rs`): per bucket, an upper bound of the levels of
    // its cells (the largest level `insert` wrote since the table was made or cleared;
    // `i32::MIN` for none). Empty while the switch is off. No NCBI counterpart.
    max_level: Vec<i32>,
    // EXPERIMENT (LOSAT_X_DIAGLV2, `x_diag_lv.rs`): per bucket, the latest insert and an upper
    // bound of the levels of the bucket's other cells. Empty unless the switch and
    // LOSAT_X_DIAGLV are on and the table takes two hits. No NCBI counterpart. The folds of a
    // dc-megablast strips stage read it (`retrieve_below::<true>`) and keep it (`insert_memo`,
    // `insert_inl` with `MEMO`), so it stays the memo of the cells from stage to stage; the inserts of
    // the reference fold (`insert_of`) do not keep it, and the next stage makes it again
    // (`x_lv2_begin`).
    x_last: Vec<x_diag_lv::LvLast>,
    // LOSAT_X_DIAGLV2: whether the reference fold took a discontiguous chunk with this table since
    // `x_last` was the memo of the cells (`two_stage_scan`, one store per chunk).
    x_memo_left: bool,
    // Debug builds only (LOSAT_X_DIAGLV2): whether `x_last` is the memo of the cells (set by
    // `new`, the clear and `x_lv2_reset`, ended by an insert that does not keep a memo the table
    // has); the memo's reads and upkeep assert it.
    #[cfg(debug_assertions)]
    x_last_fresh: bool,
    // No NCBI counterpart: the state of a chunk searched without the one-thread table's history
    // (`diag_spec.rs`): its chains in the order their cells were made, and what the check in
    // ordinal order needs of the chunk. `None` for every other search (NCBI's table).
    spec: Option<Box<diag_spec::Spec>>,
    // No NCBI counterpart: what the pool found in the chunks of a long sequence, not merged yet
    // (`diag_spec.rs`): on a worker's table from their search to the sequence's hand-over, and on the
    // hand-over's table until they are settled. Empty at every other time.
    apart: Vec<diag_spec::KeptChunk>,
}

impl DiagHashTable {
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_extend.c:122-134
    fn new(window: i32) -> Self {
        let capacity = DIAGHASH_CHAIN_LENGTH as u32;
        // EXPERIMENT (LOSAT_X_DIAGLV): the level bounds when the switch is on.
        let max_level = x_diag_lv::new_levels();
        Self {
            num_buckets: DIAGHASH_NUM_BUCKETS,
            occupancy: 1,
            capacity,
            backbone: vec![0; DIAGHASH_NUM_BUCKETS],
            chain: vec![DiagHashCell::default(); capacity as usize],
            offset: window,
            window,
            max_level,
            // EXPERIMENT (LOSAT_X_DIAGLV2): the memo when the switch is on.
            x_last: x_diag_lv::new_last(window),
            x_memo_left: false,
            #[cfg(debug_assertions)]
            x_last_fresh: true,
            spec: None,
            apart: Vec::new(),
        }
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:361-381
    fn retrieve(&self, diag: i32) -> Option<(i32, i32, bool)> {
        let bucket =
            ((diag as u32).wrapping_mul(0x9E370001) % DIAGHASH_NUM_BUCKETS as u32) as usize;
        let mut index = self.backbone[bucket];
        while index != 0 {
            let cell = &self.chain[index as usize];
            if cell.diag == diag {
                return Some((cell.level, cell.hit_len, cell.hit_saved));
            }
            index = cell.next;
        }
        None
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:342-449
    // The insert of a dc-megablast strips stage with the memo of LOSAT_X_DIAGLV2 (`x_last`,
    // valid from the stage's `x_lv2_begin`): the statements of `insert_plain` and the memo's
    // upkeep (`insert_inl` with `MEMO`).
    fn insert_memo(
        &mut self,
        diag: i32,
        level: i32,
        hit_len: i32,
        hit_saved: bool,
        s_off: i32,
        window_size: i32,
    ) -> bool {
        self.insert_inl::<true, true>(diag, level, hit_len, hit_saved, s_off, window_size)
    }

    /// NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:396-449
    /// (`s_BlastDiagHashInsert`, cited above `insert_memo`).
    /// `insert_history` on any table: a seed loop or a one-hit strips fold calls it on one searched
    /// without the one-thread history (`diag_spec.rs`).
    #[inline(never)]
    pub(super) fn insert_plain(
        &mut self,
        diag: i32,
        level: i32,
        hit_len: i32,
        hit_saved: bool,
        s_off: i32,
        window_size: i32,
    ) -> bool {
        self.insert_inl::<false, false>(diag, level, hit_len, hit_saved, s_off, window_size)
    }

    /// `insert_memo` without the memo of LOSAT_X_DIAGLV2 (the code before that switch), on a table
    /// that has the one-thread history (`is_spec` is false): the reference fold of a two-stage table
    /// (`pair_extend::extend_offset_pairs`; `insert_of`), which never reads the memo (it lives in the
    /// strips stages of dc-megablast only, made again at a stage's start after such a fold:
    /// `x_diag_lv.rs`), the one-hit strips folds (`x_pair_seed.rs` `fold`, `x_pair_seed_na.rs`
    /// `fold_na`), and the strips fold of dc-megablast in its instance with LOSAT_X_FOLDLEAN off on a
    /// table without the memo.
    #[inline(never)]
    fn insert_history(
        &mut self,
        diag: i32,
        level: i32,
        hit_len: i32,
        hit_saved: bool,
        s_off: i32,
        window_size: i32,
    ) -> bool {
        self.insert_inl::<false, true>(diag, level, hit_len, hit_saved, s_off, window_size)
    }

    /// `insert_plain`, or with `HISTORY` `insert_history`: a scan asks once for all its hits.
    #[inline(always)]
    fn insert_of<const HISTORY: bool>(
        &mut self,
        diag: i32,
        level: i32,
        hit_len: i32,
        hit_saved: bool,
        s_off: i32,
        window_size: i32,
    ) -> bool {
        if HISTORY {
            self.insert_history(diag, level, hit_len, hit_saved, s_off, window_size)
        } else {
            self.insert_plain(diag, level, hit_len, hit_saved, s_off, window_size)
        }
    }

    /// NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:396-449
    /// (`s_BlastDiagHashInsert`, cited above `insert_memo`).
    /// The body of `insert_memo` (`MEMO`), `insert_plain` and `insert_history`, inlined into its
    /// caller; the strips fold of dc-megablast inlines it with LOSAT_X_FOLDLEAN
    /// (`x_pair_seed_disc.rs` `fold_two_hit`), and the reference fold of the tables that are not
    /// two-stage always (`na_scan::word_hits`).
    /// The same statements. Without `MEMO` the memo (LOSAT_X_DIAGLV2) is not kept. `HISTORY`: the
    /// table has the one-thread history (`is_spec` is false), so nothing asks for it.
    #[inline(always)]
    pub(super) fn insert_inl<const MEMO: bool, const HISTORY: bool>(
        &mut self,
        diag: i32,
        level: i32,
        hit_len: i32,
        hit_saved: bool,
        s_off: i32,
        window_size: i32,
    ) -> bool {
        let bucket =
            ((diag as u32).wrapping_mul(0x9E370001) % DIAGHASH_NUM_BUCKETS as u32) as usize;
        // (Debug builds: the memo's upkeep needs the memo of the cells; an insert that does not
        // keep a memo the table has ends it until the next stage's `x_lv2_begin`.)
        #[cfg(debug_assertions)]
        {
            if MEMO {
                assert!(
                    self.x_last.is_empty() || self.x_last_fresh,
                    "LOSAT_X_DIAGLV2: an insert keeps a stale memo (no x_lv2_reset since an insert without it)"
                );
            } else if !self.x_last.is_empty() {
                self.x_last_fresh = false;
            }
        }
        // EXPERIMENT (LOSAT_X_DIAGLV, `x_diag_lv.rs`): this insert writes `level` into one cell
        // of this bucket (the match, a take-over or the append below). No NCBI counterpart;
        // with the switch off `max_level` is empty and this is one length test.
        if let Some(max_level) = self.max_level.get_mut(bucket) {
            if *max_level < level {
                *max_level = level;
            }
            // EXPERIMENT (LOSAT_X_DIAGLV2, `x_diag_lv.rs`): this insert is the bucket's latest.
            // No NCBI counterpart; with the switch off `x_last` is empty and this is one length
            // test (none without `MEMO`: the reference fold's `insert_of`).
            if MEMO {
                if let Some(last) = self.x_last.get_mut(bucket) {
                    last.note(diag, level, hit_len, hit_saved);
                }
            }
        }
        // No NCBI counterpart: a chunk searched without the one-thread history makes its cells at
        // the chains' tails (`diag_spec.rs`); with `spec` off this is one test (none with
        // `HISTORY`).
        debug_assert!(!HISTORY || self.spec.is_none());
        if !HISTORY && self.spec.is_some() {
            return self.insert_first(bucket, diag, level, hit_len, hit_saved, s_off, window_size)
                || self.insert_spec(bucket, diag, level, hit_len, hit_saved, s_off, window_size);
        }
        let mut index = self.backbone[bucket];
        while index != 0 {
            let cell = &mut self.chain[index as usize];
            if cell.diag == diag {
                cell.level = level;
                cell.hit_len = hit_len;
                cell.hit_saved = hit_saved;
                return true;
            }
            if s_off - cell.level > window_size {
                cell.diag = diag;
                cell.level = level;
                cell.hit_len = hit_len;
                cell.hit_saved = hit_saved;
                return true;
            }
            index = cell.next;
        }

        if self.occupancy == self.capacity {
            self.capacity = self.capacity.saturating_mul(2);
            self.chain
                .resize(self.capacity as usize, DiagHashCell::default());
        }

        let cell_index = self.occupancy;
        let cell = &mut self.chain[cell_index as usize];
        cell.diag = diag;
        cell.level = level;
        cell.hit_len = hit_len;
        cell.hit_saved = hit_saved;
        cell.next = self.backbone[bucket];
        self.backbone[bucket] = cell_index;
        self.occupancy = self.occupancy.saturating_add(1);
        true
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:833-839
// EXPERIMENT (LOSAT_X_DIAGLV): a fold's retrieve skips the walk of
// a bucket whose cells all lie below the level that could change a decision of the seed (a
// child module, so that it uses the private table of this file).
#[path = "x_diag_lv.rs"]
mod x_diag_lv;

// No NCBI counterpart: the one-hit diagonal hash of a chunk searched without the one-thread
// table's history, and the check in ordinal order that gives NCBI's one-thread decisions (a child
// module, so that it uses the private table of this file).
#[path = "diag_spec.rs"]
mod diag_spec;

#[inline(always)]
fn diag_hash_insert_window(window_size: usize, scan_range: usize, word_length: usize) -> i32 {
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:825-858, 939-941
    // The clamp at line 858 is inside the two-hit off-diagonal block. In BLASTN
    // one-hit mode (window_size == 0) that block is skipped, so the insert sees
    // the original negative Delta.
    let window = window_size as i32;
    let delta = (scan_range as i32).min(window - word_length as i32);
    window + delta + 1
}

// NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_def.h:135-150
#[derive(Clone, Copy)]
struct OffsetPair {
    q_off: usize,
    s_off: usize,
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:630-637
    // Each seed must carry the current subject range boundary used by the
    // original NCBI extension call.
    s_range: usize,
}

// NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_util.h:51-55
#[inline(always)]
fn packed_base_at(packed: &[u8], pos: usize) -> u8 {
    let byte = packed[pos / COMPRESSION_RATIO];
    let shift = 2 * (3 - (pos % COMPRESSION_RATIO));
    (byte >> shift) & 0x03
}

/// No NCBI counterpart (bounds checks only): the `N` bytes of `packed` from `i` read as one
/// big-endian number (`s[0] << 24 | s[1] << 16 | s[2] << 8 | s[3]` of the scans for `N` = 4,
/// `s[0] << 16 | s[1] << 8 | s[2]` for 3), or `None` when they pass its end: one test of the
/// length where indexing each byte tested it `N` times.
#[inline(always)]
fn x_be_bytes<const N: usize>(packed: &[u8], i: usize) -> Option<u32> {
    let b = packed.get(i..)?.first_chunk::<N>()?;
    Some(b.iter().fold(0u32, |v, &x| (v << 8) | x as u32))
}

/// `x_be_bytes` at an index that the scans keep as `i32` (`None` below 0).
#[inline(always)]
fn x_be_bytes_from<const N: usize>(packed: &[u8], i: i32) -> Option<u32> {
    x_be_bytes::<N>(packed, usize::try_from(i).ok()?)
}

/// No NCBI counterpart (bounds checks only): one round of a scan's loop body, the positions it
/// takes until its reads are aligned as at its start again (`steps` positions, `bytes` bytes on),
/// and the end of its reads (they end before byte `reads_end` of its first byte).
#[derive(Clone, Copy)]
struct XRound {
    steps: usize,
    bytes: usize,
    reads_end: usize,
}

/// No NCBI counterpart (bounds checks only): the number of whole rounds (`XRound`) a scan at
/// position `pos` (`step` letters apart, the last position at most `end`) with its round's
/// first byte at `byte` runs with every read inside `packed_len` bytes. Those rounds read with
/// `x_be4` and test neither the range nor the length per position, as NCBI's loop bodies (whose
/// subject has a sentinel byte); the scan's own loop, with its tests, takes the positions before
/// the first round and after the last, so every position gets the same word in the same order.
#[inline(always)]
fn x_whole_rounds(
    round: XRound,
    step: usize,
    pos: usize,
    end: usize,
    byte: usize,
    packed_len: usize,
) -> usize {
    let by_pos = end
        .checked_sub(pos + (round.steps - 1) * step)
        .map_or(0, |d| d / (round.steps * step) + 1);
    let by_len = packed_len
        .checked_sub(byte + round.reads_end)
        .map_or(0, |d| d / round.bytes + 1);
    by_pos.min(by_len)
}

/// No NCBI counterpart (bounds checks only): `s[i] << 24 | s[i + 1] << 16 | s[i + 2] << 8 |
/// s[i + 3]` of the scans, with no test of the length (`s[i] << 16 | s[i + 1] << 8 | s[i + 2]` is
/// this `>> 8`).
///
/// # Safety
/// `i + 4 <= packed.len()` (`x_whole_rounds`).
#[inline(always)]
unsafe fn x_be4(packed: &[u8], i: usize) -> u32 {
    debug_assert!(i + 4 <= packed.len());
    // SAFETY: the caller's: the 4 bytes from `i` are in `packed`.
    u32::from_be_bytes(unsafe { packed.as_ptr().add(i).cast::<[u8; 4]>().read_unaligned() })
}

/// No NCBI counterpart (bounds checks only): `packed[i]` with no test of the length.
///
/// # Safety
/// `i < packed.len()` (`x_whole_rounds`).
#[inline(always)]
unsafe fn x_byte(packed: &[u8], i: usize) -> u32 {
    debug_assert!(i < packed.len());
    // SAFETY: the caller's.
    u32::from(unsafe { *packed.get_unchecked(i) })
}

#[inline]
fn packed_kmer_at(packed: &[u8], start: usize, k: usize) -> u64 {
    let mut kmer = 0u64;
    for i in 0..k {
        let code = packed_base_at(packed, start + i) as u64;
        kmer = (kmer << 2) | code;
    }
    kmer
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:459-487
#[inline(always)]
fn packed_kmer_at_seed_mask(packed: &[u8], start: usize, lut_word_length: usize) -> u64 {
    if lut_word_length == 0 {
        return 0;
    }

    let shift = 2i32 * (16i32 - (start % COMPRESSION_RATIO) as i32 - lut_word_length as i32);
    if !(0..=24).contains(&shift) {
        return packed_kmer_at(packed, start, lut_word_length);
    }

    let byte_idx = start / COMPRESSION_RATIO;
    let shift_u = shift as u32;

    match shift {
        8 | 10 | 12 | 14 => {
            if byte_idx + 3 <= packed.len() {
                let s0 = packed[byte_idx] as u32;
                let s1 = packed[byte_idx + 1] as u32;
                let s2 = packed[byte_idx + 2] as u32;
                (((s0 << 24) | (s1 << 16) | (s2 << 8)) >> shift_u) as u64
            } else {
                packed_kmer_at(packed, start, lut_word_length)
            }
        }
        16 | 18 | 20 | 22 => {
            if byte_idx + 2 <= packed.len() {
                let s0 = packed[byte_idx] as u32;
                let s1 = packed[byte_idx + 1] as u32;
                (((s0 << 24) | (s1 << 16)) >> shift_u) as u64
            } else {
                packed_kmer_at(packed, start, lut_word_length)
            }
        }
        24 => {
            if byte_idx < packed.len() {
                packed[byte_idx] as u64
            } else {
                packed_kmer_at(packed, start, lut_word_length)
            }
        }
        _ => {
            if byte_idx + 4 <= packed.len() {
                let s0 = packed[byte_idx] as u32;
                let s1 = packed[byte_idx + 1] as u32;
                let s2 = packed[byte_idx + 2] as u32;
                let s3 = packed[byte_idx + 3] as u32;
                (((s0 << 24) | (s1 << 16) | (s2 << 8) | s3) >> shift_u) as u64
            } else {
                packed_kmer_at(packed, start, lut_word_length)
            }
        }
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_nascan.c:1482-1623
fn scan_subject_kmers_range_mb_any<F>(
    packed: &[u8],
    subject_len: usize,
    lut_word_length: usize,
    scan_step: usize,
    subject_masked: bool,
    start: usize,
    end: usize,
    on_kmer: &mut F,
) where
    F: FnMut(usize, u64) -> bool,
{
    // (as `scan_subject_kmers_range`: a masked subject's range can end past its length)
    if (!subject_masked && subject_len < lut_word_length) || !(9..=12).contains(&lut_word_length) {
        return;
    }

    let packed_len = packed.len();
    if packed_len == 0 {
        return;
    }

    let mask = (1u64 << (2 * lut_word_length)) - 1;

    if scan_step.is_multiple_of(COMPRESSION_RATIO) && !subject_masked && packed_len >= 3 {
        let shift = 2 * (12 - lut_word_length);
        let step_bytes = scan_step / COMPRESSION_RATIO;
        let mut byte_idx = start / COMPRESSION_RATIO;
        let max_byte_idx = packed_len.saturating_sub(3);
        let end_byte_idx = (end / COMPRESSION_RATIO).min(max_byte_idx);
        // The rounds (`x_whole_rounds`): one word per round, its read aligned as the first.
        let round = XRound {
            steps: 1,
            bytes: step_bytes,
            reads_end: 4,
        };
        let first = byte_idx * COMPRESSION_RATIO;
        let end_pos = end_byte_idx * COMPRESSION_RATIO;
        // (the three bytes are the four-byte read `>> 8`: one shift)
        let shift4 = shift + 8;
        if byte_idx <= end_byte_idx {
            for _ in 0..x_whole_rounds(round, scan_step, first, end_pos, byte_idx, packed_len) {
                // SAFETY: `x_whole_rounds`: this round's read ends before `byte_idx + 4`.
                let idx = unsafe { x_be4(packed, byte_idx) };
                if !on_kmer(
                    byte_idx * COMPRESSION_RATIO,
                    ((idx >> shift4) as u64) & mask,
                ) {
                    return;
                }
                byte_idx += step_bytes;
            }
        }
        while byte_idx <= end_byte_idx {
            let Some(idx) = x_be_bytes::<3>(packed, byte_idx) else {
                break;
            };
            let kmer = ((idx >> shift) as u64) & mask;
            if !on_kmer(byte_idx * COMPRESSION_RATIO, kmer) {
                return;
            }
            byte_idx = byte_idx.saturating_add(step_bytes);
        }
        let mut pos = byte_idx * COMPRESSION_RATIO;
        while pos <= end {
            let kmer = packed_kmer_at(packed, pos, lut_word_length);
            if !on_kmer(pos, kmer) {
                return;
            }
            pos = pos.saturating_add(scan_step);
        }
        return;
    }

    if lut_word_length > 9 {
        if packed_len >= 4 {
            let max_byte_idx = packed_len.saturating_sub(4);
            let max_fast_pos = max_byte_idx * COMPRESSION_RATIO + (COMPRESSION_RATIO - 1);
            let fast_end = end.min(max_fast_pos);
            let mut pos = start;
            // The words up to `fast_end`, counted once: each word's read at its byte, at most
            // `max_byte_idx` there, with no test of the length (as `x_whole_rounds`).
            if pos <= fast_end {
                for _ in 0..(fast_end - pos) / scan_step + 1 {
                    let shift = 2 * (16 - ((pos % COMPRESSION_RATIO) + lut_word_length));
                    // SAFETY: `pos <= fast_end`, so `pos / 4 <= max_byte_idx = packed_len - 4`.
                    let idx = unsafe { x_be4(packed, pos / COMPRESSION_RATIO) };
                    if !on_kmer(pos, ((idx >> shift) as u64) & mask) {
                        return;
                    }
                    pos += scan_step;
                }
            }
            while pos <= end {
                let kmer = packed_kmer_at(packed, pos, lut_word_length);
                if !on_kmer(pos, kmer) {
                    return;
                }
                pos = pos.saturating_add(scan_step);
            }
            return;
        }
    } else if packed_len >= 3 {
        let max_byte_idx = packed_len.saturating_sub(3);
        let max_fast_pos = max_byte_idx * COMPRESSION_RATIO + (COMPRESSION_RATIO - 1);
        let fast_end = end.min(max_fast_pos);
        let mut pos = start;
        // The words up to `fast_end`, counted once: each word's three bytes at its byte, at most
        // `max_byte_idx` there, with no test of the length (as `x_whole_rounds`).
        if pos <= fast_end {
            for _ in 0..(fast_end - pos) / scan_step + 1 {
                let byte_idx = pos / COMPRESSION_RATIO;
                let shift = 2 * (12 - ((pos % COMPRESSION_RATIO) + lut_word_length));
                // SAFETY: `pos <= fast_end`, so `byte_idx + 2 <= max_byte_idx + 2 = packed_len - 1`.
                let idx = unsafe {
                    (x_byte(packed, byte_idx) << 16)
                        | (x_byte(packed, byte_idx + 1) << 8)
                        | x_byte(packed, byte_idx + 2)
                };
                if !on_kmer(pos, ((idx >> shift) as u64) & mask) {
                    return;
                }
                pos += scan_step;
            }
        }
        while pos <= end {
            let kmer = packed_kmer_at(packed, pos, lut_word_length);
            if !on_kmer(pos, kmer) {
                return;
            }
            pos = pos.saturating_add(scan_step);
        }
        return;
    }

    let mut pos = start;
    while pos <= end {
        let kmer = packed_kmer_at(packed, pos, lut_word_length);
        if !on_kmer(pos, kmer) {
            return;
        }
        pos = pos.saturating_add(scan_step);
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_nascan.c:1639-1701
#[inline(always)]
fn scan_subject_kmers_range_mb_9_1<F>(
    packed: &[u8],
    subject_len: usize,
    scan_step: usize,
    start: usize,
    end: usize,
    on_kmer: &mut F,
) where
    F: FnMut(usize, u64) -> bool,
{
    const LUT_WORD_LENGTH: usize = 9;
    debug_assert_eq!(scan_step, 1);
    if subject_len < LUT_WORD_LENGTH || start > end || start + LUT_WORD_LENGTH > subject_len {
        return;
    }

    let packed_len = packed.len();
    if packed_len < 3 {
        let mut pos = start;
        while pos <= end {
            let kmer = packed_kmer_at(packed, pos, LUT_WORD_LENGTH);
            if !on_kmer(pos, kmer) {
                return;
            }
            pos = pos.saturating_add(scan_step);
        }
        return;
    }

    let mask = (1u64 << (2 * LUT_WORD_LENGTH)) - 1;
    let mut pos = start;
    let mut byte_idx = pos / COMPRESSION_RATIO;
    let mut state = pos % COMPRESSION_RATIO;
    let mut init_index: u32 = 0;
    let mut init_valid = false;
    let mut rounds_done = false;

    while pos <= end {
        if !rounds_done && !init_valid && state == 0 {
            // The rounds (`x_whole_rounds`): NCBI's loop body, the four words of one byte.
            rounds_done = true;
            let round = XRound {
                steps: 4,
                bytes: 1,
                reads_end: 4,
            };
            for _ in 0..x_whole_rounds(round, scan_step, pos, end, byte_idx, packed_len) {
                // SAFETY: `x_whole_rounds`: this round's reads end before `byte_idx + 4`.
                let w = unsafe { x_be4(packed, byte_idx) } >> 8;
                for (k, shift) in [6u32, 4, 2, 0].into_iter().enumerate() {
                    if !on_kmer(pos + k, ((w >> shift) as u64) & mask) {
                        return;
                    }
                }
                pos += 4;
                byte_idx += 1;
            }
            continue;
        }
        if !init_valid {
            let Some(v) = x_be_bytes::<3>(packed, byte_idx) else {
                break;
            };
            init_index = v;
            init_valid = true;
        }

        match state {
            0 => {
                let index = ((init_index >> 6) as u64) & mask;
                if !on_kmer(pos, index) {
                    return;
                }
                pos = pos.saturating_add(scan_step);
                state = 1;
            }
            1 => {
                let index = ((init_index >> 4) as u64) & mask;
                if !on_kmer(pos, index) {
                    return;
                }
                pos = pos.saturating_add(scan_step);
                state = 2;
            }
            2 => {
                let index = ((init_index >> 2) as u64) & mask;
                if !on_kmer(pos, index) {
                    return;
                }
                pos = pos.saturating_add(scan_step);
                state = 3;
            }
            _ => {
                let index = (init_index as u64) & mask;
                if !on_kmer(pos, index) {
                    return;
                }
                pos = pos.saturating_add(scan_step);
                state = 0;
                byte_idx = byte_idx.saturating_add(1);
                init_valid = false;
            }
        }
    }

    while pos <= end {
        let kmer = packed_kmer_at(packed, pos, LUT_WORD_LENGTH);
        if !on_kmer(pos, kmer) {
            return;
        }
        pos = pos.saturating_add(scan_step);
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_nascan.c:1715-1755
#[inline(always)]
fn scan_subject_kmers_range_mb_9_2<F>(
    packed: &[u8],
    subject_len: usize,
    scan_step: usize,
    start: usize,
    end: usize,
    on_kmer: &mut F,
) where
    F: FnMut(usize, u64) -> bool,
{
    const LUT_WORD_LENGTH: usize = 9;
    debug_assert_eq!(scan_step, 2);
    if subject_len < LUT_WORD_LENGTH || start > end || start + LUT_WORD_LENGTH > subject_len {
        return;
    }

    let packed_len = packed.len();
    if packed_len < 3 {
        let mut pos = start;
        while pos <= end {
            let kmer = packed_kmer_at(packed, pos, LUT_WORD_LENGTH);
            if !on_kmer(pos, kmer) {
                return;
            }
            pos = pos.saturating_add(scan_step);
        }
        return;
    }

    let mask = (1u64 << (2 * LUT_WORD_LENGTH)) - 1;
    let mut pos = start;
    let mut byte_idx = pos / COMPRESSION_RATIO;
    let mut use_shift2 = pos % COMPRESSION_RATIO == 2;
    let mut init_index: u32 = 0;
    let mut init_valid = false;
    let mut rounds_done = false;

    while pos <= end {
        if !rounds_done && !init_valid && !use_shift2 {
            // The rounds (`x_whole_rounds`): NCBI's loop body, the two words of one byte.
            rounds_done = true;
            let round = XRound {
                steps: 2,
                bytes: 1,
                reads_end: 4,
            };
            for _ in 0..x_whole_rounds(round, scan_step, pos, end, byte_idx, packed_len) {
                // SAFETY: `x_whole_rounds`: this round's reads end before `byte_idx + 4`.
                let w = unsafe { x_be4(packed, byte_idx) } >> 8;
                if !on_kmer(pos, ((w >> 6) as u64) & mask) {
                    return;
                }
                if !on_kmer(pos + scan_step, ((w >> 2) as u64) & mask) {
                    return;
                }
                pos += 2 * scan_step;
                byte_idx += 1;
            }
            continue;
        }
        if !init_valid {
            let Some(v) = x_be_bytes::<3>(packed, byte_idx) else {
                break;
            };
            init_index = v;
            init_valid = true;
        }

        if !use_shift2 {
            let index = ((init_index >> 6) as u64) & mask;
            if !on_kmer(pos, index) {
                return;
            }
            pos = pos.saturating_add(scan_step);
            use_shift2 = true;
        } else {
            let index = ((init_index >> 2) as u64) & mask;
            if !on_kmer(pos, index) {
                return;
            }
            pos = pos.saturating_add(scan_step);
            byte_idx = byte_idx.saturating_add(1);
            init_valid = false;
            use_shift2 = false;
        }
    }

    while pos <= end {
        let kmer = packed_kmer_at(packed, pos, LUT_WORD_LENGTH);
        if !on_kmer(pos, kmer) {
            return;
        }
        pos = pos.saturating_add(scan_step);
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_nascan.c:1768-1832
#[inline(always)]
fn scan_subject_kmers_range_mb_10_1<F>(
    packed: &[u8],
    subject_len: usize,
    scan_step: usize,
    start: usize,
    end: usize,
    on_kmer: &mut F,
) where
    F: FnMut(usize, u64) -> bool,
{
    const LUT_WORD_LENGTH: usize = 10;
    debug_assert_eq!(scan_step, 1);
    if subject_len < LUT_WORD_LENGTH || start > end || start + LUT_WORD_LENGTH > subject_len {
        return;
    }

    let packed_len = packed.len();
    if packed_len < 4 {
        let mut pos = start;
        while pos <= end {
            let kmer = packed_kmer_at(packed, pos, LUT_WORD_LENGTH);
            if !on_kmer(pos, kmer) {
                return;
            }
            pos = pos.saturating_add(scan_step);
        }
        return;
    }

    let mask = (1u64 << (2 * LUT_WORD_LENGTH)) - 1;
    let mut pos = start;
    let mut byte_idx = pos / COMPRESSION_RATIO;
    let mut state = pos % COMPRESSION_RATIO;
    let mut init_index: u32 = 0;
    let mut init_valid = false;
    let mut rounds_done = false;

    while pos <= end {
        if !rounds_done && !init_valid && state == 0 {
            // The rounds (`x_whole_rounds`): NCBI's loop body, the four words of one byte (the
            // fourth with the next byte shifted in).
            rounds_done = true;
            let round = XRound {
                steps: 4,
                bytes: 1,
                reads_end: 4,
            };
            for _ in 0..x_whole_rounds(round, scan_step, pos, end, byte_idx, packed_len) {
                // SAFETY: `x_whole_rounds`: this round's reads end before `byte_idx + 4`.
                let w = unsafe { x_be4(packed, byte_idx) };
                for (k, shift) in [12u32, 10, 8, 6].into_iter().enumerate() {
                    if !on_kmer(pos + k, ((w >> shift) as u64) & mask) {
                        return;
                    }
                }
                pos += 4;
                byte_idx += 1;
            }
            continue;
        }
        if !init_valid {
            let Some(v) = x_be_bytes::<3>(packed, byte_idx) else {
                break;
            };
            init_index = v;
            init_valid = true;
        }

        match state {
            0 => {
                let index = ((init_index >> 4) as u64) & mask;
                if !on_kmer(pos, index) {
                    return;
                }
                pos = pos.saturating_add(scan_step);
                state = 1;
            }
            1 => {
                let index = ((init_index >> 2) as u64) & mask;
                if !on_kmer(pos, index) {
                    return;
                }
                pos = pos.saturating_add(scan_step);
                state = 2;
            }
            2 => {
                let index = (init_index as u64) & mask;
                if !on_kmer(pos, index) {
                    return;
                }
                pos = pos.saturating_add(scan_step);
                state = 3;
            }
            _ => {
                let Some(s3) = x_be_bytes::<1>(packed, byte_idx + 3) else {
                    break;
                };
                init_index = (init_index << 8) | s3;
                let index = ((init_index >> 6) as u64) & mask;
                if !on_kmer(pos, index) {
                    return;
                }
                pos = pos.saturating_add(scan_step);
                state = 0;
                byte_idx = byte_idx.saturating_add(1);
                init_valid = false;
            }
        }
    }

    while pos <= end {
        let kmer = packed_kmer_at(packed, pos, LUT_WORD_LENGTH);
        if !on_kmer(pos, kmer) {
            return;
        }
        pos = pos.saturating_add(scan_step);
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_nascan.c:1845-1884
#[inline(always)]
fn scan_subject_kmers_range_mb_10_2<F>(
    packed: &[u8],
    subject_len: usize,
    scan_step: usize,
    start: usize,
    end: usize,
    on_kmer: &mut F,
) where
    F: FnMut(usize, u64) -> bool,
{
    const LUT_WORD_LENGTH: usize = 10;
    debug_assert_eq!(scan_step, 2);
    if subject_len < LUT_WORD_LENGTH || start > end || start + LUT_WORD_LENGTH > subject_len {
        return;
    }

    let packed_len = packed.len();
    if packed_len < 3 {
        let mut pos = start;
        while pos <= end {
            let kmer = packed_kmer_at(packed, pos, LUT_WORD_LENGTH);
            if !on_kmer(pos, kmer) {
                return;
            }
            pos = pos.saturating_add(scan_step);
        }
        return;
    }

    let mask = (1u64 << (2 * LUT_WORD_LENGTH)) - 1;
    let mut pos = start;
    let mut byte_idx = pos / COMPRESSION_RATIO;
    let mut use_shift0 = pos % COMPRESSION_RATIO == 2;
    let mut init_index: u32 = 0;
    let mut init_valid = false;
    let mut rounds_done = false;

    while pos <= end {
        if !rounds_done && !init_valid && !use_shift0 {
            // The rounds (`x_whole_rounds`): NCBI's loop body, the two words of one byte.
            rounds_done = true;
            let round = XRound {
                steps: 2,
                bytes: 1,
                reads_end: 4,
            };
            for _ in 0..x_whole_rounds(round, scan_step, pos, end, byte_idx, packed_len) {
                // SAFETY: `x_whole_rounds`: this round's reads end before `byte_idx + 4`.
                let w = unsafe { x_be4(packed, byte_idx) } >> 8;
                if !on_kmer(pos, ((w >> 4) as u64) & mask) {
                    return;
                }
                if !on_kmer(pos + scan_step, (w as u64) & mask) {
                    return;
                }
                pos += 2 * scan_step;
                byte_idx += 1;
            }
            continue;
        }
        if !init_valid {
            let Some(v) = x_be_bytes::<3>(packed, byte_idx) else {
                break;
            };
            init_index = v;
            init_valid = true;
        }

        if !use_shift0 {
            let index = ((init_index >> 4) as u64) & mask;
            if !on_kmer(pos, index) {
                return;
            }
            pos = pos.saturating_add(scan_step);
            use_shift0 = true;
        } else {
            let index = (init_index as u64) & mask;
            if !on_kmer(pos, index) {
                return;
            }
            pos = pos.saturating_add(scan_step);
            byte_idx = byte_idx.saturating_add(1);
            init_valid = false;
            use_shift0 = false;
        }
    }

    while pos <= end {
        let kmer = packed_kmer_at(packed, pos, LUT_WORD_LENGTH);
        if !on_kmer(pos, kmer) {
            return;
        }
        pos = pos.saturating_add(scan_step);
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_nascan.c:1898-1964
#[inline(always)]
fn scan_subject_kmers_range_mb_10_3<F>(
    packed: &[u8],
    subject_len: usize,
    scan_step: usize,
    start: usize,
    end: usize,
    on_kmer: &mut F,
) where
    F: FnMut(usize, u64) -> bool,
{
    const LUT_WORD_LENGTH: usize = 10;
    debug_assert_eq!(scan_step, 3);
    if subject_len < LUT_WORD_LENGTH || start > end || start + LUT_WORD_LENGTH > subject_len {
        return;
    }

    let packed_len = packed.len();
    if packed_len < 5 {
        let mut pos = start;
        while pos <= end {
            let kmer = packed_kmer_at(packed, pos, LUT_WORD_LENGTH);
            if !on_kmer(pos, kmer) {
                return;
            }
            pos = pos.saturating_add(scan_step);
        }
        return;
    }

    let mask = (1u64 << (2 * LUT_WORD_LENGTH)) - 1;
    let packed_len_i32 = packed_len as i32;
    let mut pos = start;
    let mut byte_idx = (pos / COMPRESSION_RATIO) as i32;
    let mut state = 0u8;
    let mut init_index: u32 = 0;
    let mut use_fast = true;

    match pos % COMPRESSION_RATIO {
        1 => {
            if byte_idx + 1 >= packed_len_i32 {
                use_fast = false;
            } else {
                init_index = ((packed[byte_idx as usize] as u32) << 8)
                    | (packed[(byte_idx + 1) as usize] as u32);
                byte_idx -= 2;
                state = 3;
            }
        }
        2 => {
            if byte_idx + 2 >= packed_len_i32 {
                use_fast = false;
            } else {
                init_index = ((packed[byte_idx as usize] as u32) << 16)
                    | ((packed[(byte_idx + 1) as usize] as u32) << 8)
                    | (packed[(byte_idx + 2) as usize] as u32);
                byte_idx -= 1;
                state = 2;
            }
        }
        3 => {
            if byte_idx + 2 >= packed_len_i32 {
                use_fast = false;
            } else {
                init_index = ((packed[byte_idx as usize] as u32) << 16)
                    | ((packed[(byte_idx + 1) as usize] as u32) << 8)
                    | (packed[(byte_idx + 2) as usize] as u32);
                state = 1;
            }
        }
        _ => {
            state = 0;
        }
    }

    if !use_fast {
        let mut pos = start;
        while pos <= end {
            let kmer = packed_kmer_at(packed, pos, LUT_WORD_LENGTH);
            if !on_kmer(pos, kmer) {
                return;
            }
            pos = pos.saturating_add(scan_step);
        }
        return;
    }

    let mut rounds_done = false;
    while pos <= end {
        if !rounds_done && state == 0 {
            // The rounds (`x_whole_rounds`): NCBI's loop body, four words over three bytes, the
            // accumulator shifting in the fourth and the fifth byte.
            rounds_done = true;
            if let Ok(mut b) = usize::try_from(byte_idx) {
                let round = XRound {
                    steps: 4,
                    bytes: 3,
                    reads_end: 5,
                };
                for _ in 0..x_whole_rounds(round, scan_step, pos, end, b, packed_len) {
                    // SAFETY: `x_whole_rounds`: this round's reads end before `b + 5`.
                    let (w, s4) = unsafe { (x_be4(packed, b), x_byte(packed, b + 4)) };
                    let w5 = (w << 8) | s4;
                    for (k, word) in [w >> 12, w >> 6, w, w5 >> 2].into_iter().enumerate() {
                        if !on_kmer(pos + k * scan_step, (word as u64) & mask) {
                            return;
                        }
                    }
                    init_index = w5;
                    pos += 4 * scan_step;
                    b += 3;
                }
                byte_idx = b as i32;
                continue;
            }
        }
        match state {
            0 => {
                let Some(v) = x_be_bytes_from::<3>(packed, byte_idx) else {
                    break;
                };
                init_index = v;
                let index = ((init_index >> 4) as u64) & mask;
                if !on_kmer(pos, index) {
                    return;
                }
                pos = pos.saturating_add(scan_step);
                state = 1;
            }
            1 => {
                let Some(b) = x_be_bytes_from::<1>(packed, byte_idx + 3) else {
                    break;
                };
                init_index = (init_index << 8) | b;
                let index = ((init_index >> 6) as u64) & mask;
                if !on_kmer(pos, index) {
                    return;
                }
                pos = pos.saturating_add(scan_step);
                state = 2;
            }
            2 => {
                let index = (init_index as u64) & mask;
                if !on_kmer(pos, index) {
                    return;
                }
                pos = pos.saturating_add(scan_step);
                state = 3;
            }
            _ => {
                let Some(b) = x_be_bytes_from::<1>(packed, byte_idx + 4) else {
                    break;
                };
                init_index = (init_index << 8) | b;
                let index = ((init_index >> 2) as u64) & mask;
                if !on_kmer(pos, index) {
                    return;
                }
                pos = pos.saturating_add(scan_step);
                byte_idx += 3;
                state = 0;
            }
        }
    }

    while pos <= end {
        let kmer = packed_kmer_at(packed, pos, LUT_WORD_LENGTH);
        if !on_kmer(pos, kmer) {
            return;
        }
        pos = pos.saturating_add(scan_step);
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_nascan.c:1978-2041
#[inline(always)]
fn scan_subject_kmers_range_mb_11_1mod4<F>(
    packed: &[u8],
    subject_len: usize,
    scan_step: usize,
    start: usize,
    end: usize,
    on_kmer: &mut F,
) where
    F: FnMut(usize, u64) -> bool,
{
    const LUT_WORD_LENGTH: usize = 11;
    debug_assert_eq!(scan_step % COMPRESSION_RATIO, 1);
    if subject_len < LUT_WORD_LENGTH || start > end || start + LUT_WORD_LENGTH > subject_len {
        return;
    }

    let packed_len = packed.len();
    if packed_len < 4 {
        let mut pos = start;
        while pos <= end {
            let kmer = packed_kmer_at(packed, pos, LUT_WORD_LENGTH);
            if !on_kmer(pos, kmer) {
                return;
            }
            pos = pos.saturating_add(scan_step);
        }
        return;
    }

    let mask = (1u64 << (2 * LUT_WORD_LENGTH)) - 1;
    let scan_step_byte = scan_step / COMPRESSION_RATIO;
    let mut pos = start;
    let mut byte_idx = pos / COMPRESSION_RATIO;
    let mut state = pos % COMPRESSION_RATIO;
    let mut rounds_done = false;

    while pos <= end {
        if !rounds_done && state == 0 {
            // The rounds (`x_whole_rounds`): NCBI's loop body, one word at each of the four
            // places of a byte.
            rounds_done = true;
            let sb = scan_step_byte;
            let round = XRound {
                steps: 4,
                bytes: 4 * sb + 1,
                reads_end: 3 * sb + 4,
            };
            for _ in 0..x_whole_rounds(round, scan_step, pos, end, byte_idx, packed_len) {
                // SAFETY: `x_whole_rounds`: this round's reads end before `byte_idx + 3 sb + 4`.
                let words = unsafe {
                    [
                        x_be4(packed, byte_idx) >> 10,
                        x_be4(packed, byte_idx + sb) >> 8,
                        x_be4(packed, byte_idx + 2 * sb) >> 6,
                        x_be4(packed, byte_idx + 3 * sb) >> 4,
                    ]
                };
                for (k, word) in words.into_iter().enumerate() {
                    if !on_kmer(pos + k * scan_step, (word as u64) & mask) {
                        return;
                    }
                }
                pos += 4 * scan_step;
                byte_idx += 4 * sb + 1;
            }
            continue;
        }
        match state {
            0 => {
                let Some(idx) = x_be_bytes::<3>(packed, byte_idx) else {
                    break;
                };
                let index = ((idx >> 2) as u64) & mask;
                if !on_kmer(pos, index) {
                    return;
                }
                pos = pos.saturating_add(scan_step);
                byte_idx = byte_idx.saturating_add(scan_step_byte);
                state = 1;
            }
            1 => {
                let Some(idx) = x_be_bytes::<3>(packed, byte_idx) else {
                    break;
                };
                let index = (idx as u64) & mask;
                if !on_kmer(pos, index) {
                    return;
                }
                pos = pos.saturating_add(scan_step);
                byte_idx = byte_idx.saturating_add(scan_step_byte);
                state = 2;
            }
            2 => {
                let Some(idx) = x_be_bytes::<4>(packed, byte_idx) else {
                    break;
                };
                let index = ((idx >> 6) as u64) & mask;
                if !on_kmer(pos, index) {
                    return;
                }
                pos = pos.saturating_add(scan_step);
                byte_idx = byte_idx.saturating_add(scan_step_byte);
                state = 3;
            }
            _ => {
                let Some(idx) = x_be_bytes::<4>(packed, byte_idx) else {
                    break;
                };
                let index = ((idx >> 4) as u64) & mask;
                if !on_kmer(pos, index) {
                    return;
                }
                pos = pos.saturating_add(scan_step);
                byte_idx = byte_idx.saturating_add(scan_step_byte + 1);
                state = 0;
            }
        }
    }

    while pos <= end {
        let kmer = packed_kmer_at(packed, pos, LUT_WORD_LENGTH);
        if !on_kmer(pos, kmer) {
            return;
        }
        pos = pos.saturating_add(scan_step);
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_nascan.c:2055-2107
#[inline(always)]
fn scan_subject_kmers_range_mb_11_2mod4<F>(
    packed: &[u8],
    subject_len: usize,
    scan_step: usize,
    start: usize,
    end: usize,
    on_kmer: &mut F,
) where
    F: FnMut(usize, u64) -> bool,
{
    const LUT_WORD_LENGTH: usize = 11;
    debug_assert_eq!(scan_step % COMPRESSION_RATIO, 2);
    if subject_len < LUT_WORD_LENGTH || start > end || start + LUT_WORD_LENGTH > subject_len {
        return;
    }

    let packed_len = packed.len();
    if packed_len < 4 {
        let mut pos = start;
        while pos <= end {
            let kmer = packed_kmer_at(packed, pos, LUT_WORD_LENGTH);
            if !on_kmer(pos, kmer) {
                return;
            }
            pos = pos.saturating_add(scan_step);
        }
        return;
    }

    let mask = (1u64 << (2 * LUT_WORD_LENGTH)) - 1;
    let scan_step_byte = scan_step / COMPRESSION_RATIO;
    let (top_shift, bottom_shift) = if start.is_multiple_of(2) {
        (2u32, 6u32)
    } else {
        (0u32, 4u32)
    };
    let mut pos = start;
    let mut byte_idx = pos / COMPRESSION_RATIO;
    let mut use_bottom = pos % COMPRESSION_RATIO >= 2;
    let mut rounds_done = false;

    while pos <= end {
        if !use_bottom {
            if !rounds_done {
                // The rounds (`x_whole_rounds`): NCBI's loop body, a top read, then a bottom
                // read.
                rounds_done = true;
                let sb = scan_step_byte;
                let round = XRound {
                    steps: 2,
                    bytes: 2 * sb + 1,
                    reads_end: sb + 4,
                };
                // (the top read's three bytes are the four-byte read `>> 8`: one shift)
                let top_shift4 = top_shift + 8;
                for _ in 0..x_whole_rounds(round, scan_step, pos, end, byte_idx, packed_len) {
                    // SAFETY: `x_whole_rounds`: this round's reads end before `byte_idx + sb + 4`.
                    let (top, bottom) =
                        unsafe { (x_be4(packed, byte_idx), x_be4(packed, byte_idx + sb)) };
                    if !on_kmer(pos, ((top >> top_shift4) as u64) & mask) {
                        return;
                    }
                    if !on_kmer(pos + scan_step, ((bottom >> bottom_shift) as u64) & mask) {
                        return;
                    }
                    pos += 2 * scan_step;
                    byte_idx += 2 * sb + 1;
                }
                continue;
            }
            let Some(idx) = x_be_bytes::<3>(packed, byte_idx) else {
                break;
            };
            let index = ((idx >> top_shift) as u64) & mask;
            if !on_kmer(pos, index) {
                return;
            }
            pos = pos.saturating_add(scan_step);
            byte_idx = byte_idx.saturating_add(scan_step_byte);
            use_bottom = true;
        } else {
            let Some(idx) = x_be_bytes::<4>(packed, byte_idx) else {
                break;
            };
            let index = ((idx >> bottom_shift) as u64) & mask;
            if !on_kmer(pos, index) {
                return;
            }
            pos = pos.saturating_add(scan_step);
            byte_idx = byte_idx.saturating_add(scan_step_byte + 1);
            use_bottom = false;
        }
    }

    while pos <= end {
        let kmer = packed_kmer_at(packed, pos, LUT_WORD_LENGTH);
        if !on_kmer(pos, kmer) {
            return;
        }
        pos = pos.saturating_add(scan_step);
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_nascan.c:2120-2188
#[inline(always)]
fn scan_subject_kmers_range_mb_11_3mod4<F>(
    packed: &[u8],
    subject_len: usize,
    scan_step: usize,
    start: usize,
    end: usize,
    on_kmer: &mut F,
) where
    F: FnMut(usize, u64) -> bool,
{
    const LUT_WORD_LENGTH: usize = 11;
    debug_assert_eq!(scan_step % COMPRESSION_RATIO, 3);
    if subject_len < LUT_WORD_LENGTH || start > end || start + LUT_WORD_LENGTH > subject_len {
        return;
    }

    let packed_len = packed.len();
    if packed_len < 5 {
        let mut pos = start;
        while pos <= end {
            let kmer = packed_kmer_at(packed, pos, LUT_WORD_LENGTH);
            if !on_kmer(pos, kmer) {
                return;
            }
            pos = pos.saturating_add(scan_step);
        }
        return;
    }

    let mask = (1u64 << (2 * LUT_WORD_LENGTH)) - 1;
    let scan_step_byte = scan_step / COMPRESSION_RATIO;
    let mut pos = start;
    let mut byte_idx = (pos / COMPRESSION_RATIO) as i32;
    let mut state: u8 = match pos % COMPRESSION_RATIO {
        1 => {
            byte_idx -= 2;
            3
        }
        2 => {
            byte_idx -= 1;
            2
        }
        3 => 1,
        _ => 0,
    };

    let mut rounds_done = false;
    while pos <= end {
        if !rounds_done && state == 0 {
            // The rounds (`x_whole_rounds`): NCBI's loop body, one word at each of the four
            // places of a byte.
            rounds_done = true;
            if let Ok(mut b) = usize::try_from(byte_idx) {
                let sb = scan_step_byte;
                let round = XRound {
                    steps: 4,
                    bytes: 4 * sb + 3,
                    reads_end: 3 * sb + 6,
                };
                for _ in 0..x_whole_rounds(round, scan_step, pos, end, b, packed_len) {
                    // SAFETY: `x_whole_rounds`: this round's reads end before `b + 3 sb + 6`.
                    let words = unsafe {
                        [
                            x_be4(packed, b) >> 10,
                            x_be4(packed, b + sb) >> 4,
                            x_be4(packed, b + 2 * sb + 1) >> 6,
                            x_be4(packed, b + 3 * sb + 2) >> 8,
                        ]
                    };
                    for (k, word) in words.into_iter().enumerate() {
                        if !on_kmer(pos + k * scan_step, (word as u64) & mask) {
                            return;
                        }
                    }
                    pos += 4 * scan_step;
                    b += 4 * sb + 3;
                }
                byte_idx = b as i32;
                continue;
            }
        }
        match state {
            0 => {
                let Some(v) = x_be_bytes_from::<3>(packed, byte_idx) else {
                    break;
                };
                let idx = v;
                let index = ((idx >> 2) as u64) & mask;
                if !on_kmer(pos, index) {
                    return;
                }
                pos = pos.saturating_add(scan_step);
                byte_idx += scan_step_byte as i32;
                state = 1;
            }
            1 => {
                let Some(idx) = x_be_bytes_from::<4>(packed, byte_idx) else {
                    break;
                };
                let index = ((idx >> 4) as u64) & mask;
                if !on_kmer(pos, index) {
                    return;
                }
                pos = pos.saturating_add(scan_step);
                byte_idx += scan_step_byte as i32;
                state = 2;
            }
            2 => {
                let Some(idx) = x_be_bytes_from::<4>(packed, byte_idx + 1) else {
                    break;
                };
                let index = ((idx >> 6) as u64) & mask;
                if !on_kmer(pos, index) {
                    return;
                }
                pos = pos.saturating_add(scan_step);
                byte_idx += scan_step_byte as i32;
                state = 3;
            }
            _ => {
                let Some(idx) = x_be_bytes_from::<3>(packed, byte_idx + 2) else {
                    break;
                };
                let index = (idx as u64) & mask;
                if !on_kmer(pos, index) {
                    return;
                }
                pos = pos.saturating_add(scan_step);
                byte_idx += (scan_step_byte + 3) as i32;
                state = 0;
            }
        }
    }

    while pos <= end {
        let kmer = packed_kmer_at(packed, pos, LUT_WORD_LENGTH);
        if !on_kmer(pos, kmer) {
            return;
        }
        pos = pos.saturating_add(scan_step);
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:1635-1676
#[derive(Clone, Copy)]
enum MbScanSubjectKind {
    Any,
    Scan9_1,
    Scan9_2,
    Scan10_1,
    Scan10_2,
    Scan10_3,
    Scan11_1Mod4,
    Scan11_2Mod4,
    Scan11_3Mod4,
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_nascan.c:2602-2677
#[inline(always)]
fn choose_mb_scan_subject_kind(lut_word_length: usize, scan_step: usize) -> MbScanSubjectKind {
    match lut_word_length {
        9 => {
            if scan_step == 1 {
                MbScanSubjectKind::Scan9_1
            } else if scan_step == 2 {
                MbScanSubjectKind::Scan9_2
            } else {
                MbScanSubjectKind::Any
            }
        }
        10 => {
            if scan_step == 1 {
                MbScanSubjectKind::Scan10_1
            } else if scan_step == 2 {
                MbScanSubjectKind::Scan10_2
            } else if scan_step == 3 {
                MbScanSubjectKind::Scan10_3
            } else {
                MbScanSubjectKind::Any
            }
        }
        11 => match scan_step % COMPRESSION_RATIO {
            0 => MbScanSubjectKind::Any,
            1 => MbScanSubjectKind::Scan11_1Mod4,
            2 => MbScanSubjectKind::Scan11_2Mod4,
            _ => MbScanSubjectKind::Scan11_3Mod4,
        },
        12 => MbScanSubjectKind::Any,
        _ => MbScanSubjectKind::Any,
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_nascan.c:2602-2677
// NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:1651-1667
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_nascan.c:2994-3006
#[inline(always)]
fn select_mb_scan_kind(
    lut_word_length: usize,
    scan_step: usize,
    subject_masked: bool,
) -> Option<MbScanSubjectKind> {
    let base = if (9..=12).contains(&lut_word_length) {
        Some(choose_mb_scan_subject_kind(lut_word_length, scan_step))
    } else {
        None
    };
    if subject_masked {
        base.map(|_| MbScanSubjectKind::Any)
    } else {
        base
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:56-66
// NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:88-91
// NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:119-123
#[inline(always)]
fn mask_lookup_index(index: u64, lut_word_length: usize) -> u64 {
    let mask = (1u64 << (2 * lut_word_length)) - 1;
    index & mask
}

fn scan_subject_kmers_range<F>(
    packed: &[u8],
    subject_len: usize,
    lut_word_length: usize,
    scan_step: usize,
    subject_masked: bool,
    start: usize,
    end: usize,
    on_kmer: &mut F,
) where
    F: FnMut(usize, u64) -> bool,
{
    // (a masked subject's range can end in the last packed byte's letters past its length; its
    // caller gives ranges inside the packed letters)
    if lut_word_length == 0 || start > end {
        return;
    }
    if !subject_masked && start + lut_word_length > subject_len {
        return;
    }
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_nascan.c:165-176
    debug_assert!(scan_step > 0);

    if lut_word_length <= 8 {
        let mask = (1u64 << (2 * lut_word_length)) - 1;
        let packed_len = packed.len();
        if packed_len == 0 {
            return;
        }
        if lut_word_length > 5 {
            // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_nascan.c:172-209
            if scan_step.is_multiple_of(COMPRESSION_RATIO)
                && !subject_masked
                && start.is_multiple_of(COMPRESSION_RATIO)
                && packed_len >= 2
            {
                let shift = 2 * (8 - lut_word_length);
                let step_bytes = scan_step / COMPRESSION_RATIO;
                let mut byte_idx = start / COMPRESSION_RATIO;
                let max_byte_idx = packed_len.saturating_sub(2);
                let end_byte_idx = (end / COMPRESSION_RATIO).min(max_byte_idx);
                while byte_idx <= end_byte_idx {
                    let idx = ((packed[byte_idx] as u16) << 8) | packed[byte_idx + 1] as u16;
                    let kmer = ((idx >> shift) as u64) & mask;
                    if !on_kmer(byte_idx * COMPRESSION_RATIO, kmer) {
                        return;
                    }
                    byte_idx += step_bytes;
                }
                let mut pos = byte_idx * COMPRESSION_RATIO;
                while pos <= end {
                    let kmer = packed_kmer_at(packed, pos, lut_word_length);
                    if !on_kmer(pos, kmer) {
                        return;
                    }
                    pos = pos.saturating_add(scan_step);
                }
                return;
            }

            // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_nascan.c:210-240
            if packed_len >= 3 {
                let max_byte_idx = packed_len.saturating_sub(3);
                let max_fast_pos = max_byte_idx * COMPRESSION_RATIO + (COMPRESSION_RATIO - 1);
                let fast_end = end.min(max_fast_pos);
                let mut pos = start;
                while pos <= fast_end {
                    let byte_idx = pos / COMPRESSION_RATIO;
                    let shift = 2 * (12 - ((pos % COMPRESSION_RATIO) + lut_word_length));
                    let idx = ((packed[byte_idx] as u32) << 16)
                        | ((packed[byte_idx + 1] as u32) << 8)
                        | (packed[byte_idx + 2] as u32);
                    let kmer = ((idx >> shift) as u64) & mask;
                    if !on_kmer(pos, kmer) {
                        return;
                    }
                    pos = pos.saturating_add(scan_step);
                }
                while pos <= end {
                    let kmer = packed_kmer_at(packed, pos, lut_word_length);
                    if !on_kmer(pos, kmer) {
                        return;
                    }
                    pos = pos.saturating_add(scan_step);
                }
                return;
            }
        } else {
            // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_nascan.c:245-260
            if packed_len >= 2 {
                let max_byte_idx = packed_len.saturating_sub(2);
                let max_fast_pos = max_byte_idx * COMPRESSION_RATIO + (COMPRESSION_RATIO - 1);
                let fast_end = end.min(max_fast_pos);
                let mut pos = start;
                while pos <= fast_end {
                    let byte_idx = pos / COMPRESSION_RATIO;
                    let shift = 2 * (8 - ((pos % COMPRESSION_RATIO) + lut_word_length));
                    let idx = ((packed[byte_idx] as u16) << 8) | packed[byte_idx + 1] as u16;
                    let kmer = ((idx >> shift) as u64) & mask;
                    if !on_kmer(pos, kmer) {
                        return;
                    }
                    pos = pos.saturating_add(scan_step);
                }
                while pos <= end {
                    let kmer = packed_kmer_at(packed, pos, lut_word_length);
                    if !on_kmer(pos, kmer) {
                        return;
                    }
                    pos = pos.saturating_add(scan_step);
                }
                return;
            }
        }
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_nascan.c:1598-1605
    // Fallback: advance by scan_step and recompute the k-mer at each position.
    let mut pos = start;
    while pos <= end {
        let kmer = packed_kmer_at(packed, pos, lut_word_length);
        if !on_kmer(pos, kmer) {
            return;
        }
        pos = pos.saturating_add(scan_step);
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/masksubj.inl:43-58
#[inline(always)]
fn determine_scanning_offsets(
    seq_ranges: &[(i32, i32)],
    word_length: i32,
    lut_word_length: i32,
    range: &mut [i32; 3],
) -> bool {
    while range[1] > range[2] {
        range[0] += 1;
        if range[0] >= seq_ranges.len() as i32 {
            return false;
        }
        let (left, right) = seq_ranges[range[0] as usize];
        range[1] = left + word_length - lut_word_length;
        range[2] = right - lut_word_length;
    }
    true
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:1647-1674
/// The scan range a subject's scan starts from (`seq_ranges` not empty): the whole subject when
/// it is unmasked, else its first range; `determine_scanning_offsets` moves on to the next.
#[inline(always)]
fn first_scan_range(
    seq_ranges: &[(i32, i32)],
    subject_len: usize,
    word_length: usize,
    lut_word_length: usize,
    subject_masked: bool,
) -> [i32; 3] {
    if subject_masked {
        let (left, right) = seq_ranges[0];
        [
            0,
            left + word_length as i32 - lut_word_length as i32,
            right - lut_word_length as i32,
        ]
    } else {
        [0, 0, subject_len as i32 - lut_word_length as i32]
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:1673-1676
#[inline(always)]
fn scan_subject_kmers_with_offsets<G>(
    seq_ranges: &[(i32, i32)],
    word_length: usize,
    lut_word_length: usize,
    mut scan_range: [i32; 3],
    mut scan_fn: G,
) where
    G: FnMut(usize, usize),
{
    while determine_scanning_offsets(
        seq_ranges,
        word_length as i32,
        lut_word_length as i32,
        &mut scan_range,
    ) {
        let start = scan_range[1];
        let end = scan_range[2];
        if start >= 0 && end >= 0 {
            scan_fn(start as usize, end as usize);
        }
        scan_range[1] = scan_range[2] + 1;
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:1647-1674
/// Scans a subject's ranges for the words of a lookup table of width `lut_word_length`; calls
/// `on_kmer(s_off, s_range, kmer)` for every word in NCBI's order, `s_range` the end of the word's
/// scan range plus `lut_word_length`. EXPERIMENT (LOSAT_X_BNUNITS): the ranges are walked with
/// `hook` (`x_bnunits::x_scan_segments`; `()`: NCBI's walk, one call of the range's kernel per
/// range).
fn scan_subject_kmers_with_ranges<F, H: x_bnunits::ScanHook>(
    packed: &[u8],
    subject_len: usize,
    word_length: usize,
    lut_word_length: usize,
    scan_step: usize,
    seq_ranges: &[(i32, i32)],
    subject_masked: bool,
    mb_scan_kind: Option<MbScanSubjectKind>,
    mut hook: H,
    mut on_kmer: F,
) -> H::Out
where
    F: FnMut(usize, usize, u64),
{
    if seq_ranges.is_empty() {
        return H::out(None);
    }

    let scan_range = first_scan_range(
        seq_ranges,
        subject_len,
        word_length,
        lut_word_length,
        subject_masked,
    );

    let hook = &mut hook;
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:1635-1676
    let stop = match mb_scan_kind {
        Some(MbScanSubjectKind::Any) => x_bnunits::x_scan_segments(
            seq_ranges,
            word_length,
            lut_word_length,
            scan_range,
            scan_step,
            hook,
            |start, end, range_end| {
                let s_range = range_end.saturating_add(lut_word_length);
                scan_subject_kmers_range_mb_any(
                    packed,
                    subject_len,
                    lut_word_length,
                    scan_step,
                    subject_masked,
                    start,
                    end,
                    &mut |kmer_start, kmer| {
                        on_kmer(kmer_start, s_range, kmer);
                        true
                    },
                );
            },
        ),
        Some(MbScanSubjectKind::Scan9_1) => x_bnunits::x_scan_segments(
            seq_ranges,
            word_length,
            lut_word_length,
            scan_range,
            scan_step,
            hook,
            |start, end, range_end| {
                let s_range = range_end.saturating_add(lut_word_length);
                scan_subject_kmers_range_mb_9_1(
                    packed,
                    subject_len,
                    scan_step,
                    start,
                    end,
                    &mut |kmer_start, kmer| {
                        on_kmer(kmer_start, s_range, kmer);
                        true
                    },
                );
            },
        ),
        Some(MbScanSubjectKind::Scan9_2) => x_bnunits::x_scan_segments(
            seq_ranges,
            word_length,
            lut_word_length,
            scan_range,
            scan_step,
            hook,
            |start, end, range_end| {
                let s_range = range_end.saturating_add(lut_word_length);
                scan_subject_kmers_range_mb_9_2(
                    packed,
                    subject_len,
                    scan_step,
                    start,
                    end,
                    &mut |kmer_start, kmer| {
                        on_kmer(kmer_start, s_range, kmer);
                        true
                    },
                );
            },
        ),
        Some(MbScanSubjectKind::Scan10_1) => x_bnunits::x_scan_segments(
            seq_ranges,
            word_length,
            lut_word_length,
            scan_range,
            scan_step,
            hook,
            |start, end, range_end| {
                let s_range = range_end.saturating_add(lut_word_length);
                scan_subject_kmers_range_mb_10_1(
                    packed,
                    subject_len,
                    scan_step,
                    start,
                    end,
                    &mut |kmer_start, kmer| {
                        on_kmer(kmer_start, s_range, kmer);
                        true
                    },
                );
            },
        ),
        Some(MbScanSubjectKind::Scan10_2) => x_bnunits::x_scan_segments(
            seq_ranges,
            word_length,
            lut_word_length,
            scan_range,
            scan_step,
            hook,
            |start, end, range_end| {
                let s_range = range_end.saturating_add(lut_word_length);
                scan_subject_kmers_range_mb_10_2(
                    packed,
                    subject_len,
                    scan_step,
                    start,
                    end,
                    &mut |kmer_start, kmer| {
                        on_kmer(kmer_start, s_range, kmer);
                        true
                    },
                );
            },
        ),
        Some(MbScanSubjectKind::Scan10_3) => x_bnunits::x_scan_segments(
            seq_ranges,
            word_length,
            lut_word_length,
            scan_range,
            scan_step,
            hook,
            |start, end, range_end| {
                let s_range = range_end.saturating_add(lut_word_length);
                scan_subject_kmers_range_mb_10_3(
                    packed,
                    subject_len,
                    scan_step,
                    start,
                    end,
                    &mut |kmer_start, kmer| {
                        on_kmer(kmer_start, s_range, kmer);
                        true
                    },
                );
            },
        ),
        Some(MbScanSubjectKind::Scan11_1Mod4) => x_bnunits::x_scan_segments(
            seq_ranges,
            word_length,
            lut_word_length,
            scan_range,
            scan_step,
            hook,
            |start, end, range_end| {
                let s_range = range_end.saturating_add(lut_word_length);
                scan_subject_kmers_range_mb_11_1mod4(
                    packed,
                    subject_len,
                    scan_step,
                    start,
                    end,
                    &mut |kmer_start, kmer| {
                        on_kmer(kmer_start, s_range, kmer);
                        true
                    },
                );
            },
        ),
        Some(MbScanSubjectKind::Scan11_2Mod4) => x_bnunits::x_scan_segments(
            seq_ranges,
            word_length,
            lut_word_length,
            scan_range,
            scan_step,
            hook,
            |start, end, range_end| {
                let s_range = range_end.saturating_add(lut_word_length);
                scan_subject_kmers_range_mb_11_2mod4(
                    packed,
                    subject_len,
                    scan_step,
                    start,
                    end,
                    &mut |kmer_start, kmer| {
                        on_kmer(kmer_start, s_range, kmer);
                        true
                    },
                );
            },
        ),
        Some(MbScanSubjectKind::Scan11_3Mod4) => x_bnunits::x_scan_segments(
            seq_ranges,
            word_length,
            lut_word_length,
            scan_range,
            scan_step,
            hook,
            |start, end, range_end| {
                let s_range = range_end.saturating_add(lut_word_length);
                scan_subject_kmers_range_mb_11_3mod4(
                    packed,
                    subject_len,
                    scan_step,
                    start,
                    end,
                    &mut |kmer_start, kmer| {
                        on_kmer(kmer_start, s_range, kmer);
                        true
                    },
                );
            },
        ),
        None => x_bnunits::x_scan_segments(
            seq_ranges,
            word_length,
            lut_word_length,
            scan_range,
            scan_step,
            hook,
            |start, end, range_end| {
                let s_range = range_end.saturating_add(lut_word_length);
                scan_subject_kmers_range(
                    packed,
                    subject_len,
                    lut_word_length,
                    scan_step,
                    subject_masked,
                    start,
                    end,
                    &mut |kmer_start, kmer| {
                        on_kmer(kmer_start, s_range, kmer);
                        true
                    },
                );
            },
        ),
    };
    H::out(stop)
}

/// Scans a subject for the discontiguous words of a discontiguous megablast table, with
/// the template length as both the word length and the lookup word length; calls
/// `on_word(s_off, s_range, index, index2)` for every word in NCBI's order. EXPERIMENT
/// (LOSAT_X_BNUNITS): the ranges are walked with `hook` (`x_bnunits::x_scan_segments`, step 1;
/// `()`: NCBI's walk).
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:1624-1634
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:1647-1684
fn scan_subject_disc_words_with_ranges<F, H: x_bnunits::ScanHook>(
    packed: &[u8],
    subject_len: usize,
    disc: &DiscTemplates,
    seq_ranges: &[(i32, i32)],
    subject_masked: bool,
    mut hook: H,
    mut on_word: F,
) -> H::Out
where
    F: FnMut(usize, usize, u64, Option<u64>),
{
    if seq_ranges.is_empty() {
        return H::out(None);
    }
    let template_length = disc.template_length;
    let scan_range = first_scan_range(
        seq_ranges,
        subject_len,
        template_length,
        template_length,
        subject_masked,
    );
    let kind = choose_disc_scan_subject(disc.template_type, disc.two_templates);
    let stop = x_bnunits::x_scan_segments(
        seq_ranges,
        template_length,
        template_length,
        scan_range,
        1,
        &mut hook,
        |start, end, range_end| {
            let s_range = range_end.saturating_add(template_length);
            disc_word_scan_subject(
                kind,
                packed,
                disc.template_type,
                disc.second_template_type,
                template_length as i32,
                [start as i32, end as i32],
                &mut |s_off, index, index2| {
                    on_word(s_off as usize, s_range, index as u64, index2.map(u64::from))
                },
            );
        },
    );
    H::out(stop)
}

/// Structure to hold ungapped hit data for batch processing
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c - init_hsp_array is sorted by score descending
/// before gapped extension
///
/// NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_extend.h:142-155
/// NCBI's `BlastInitHSP` (the seed offsets, `offsets.qs_offsets`) with its `BlastUngappedData`
/// (`q_start`, `s_start`, `length`, `score`), in 32 bytes: the values of the sort by score
/// (`score_compare_ungapped_hits`, NCBI's `score_compare_match`) held as its two keys, so that
/// the sort compares two integers (`x_sort_ungapped_hits`). `q_start` is kept in the concatenated
/// query, as NCBI's is when the hits are sorted; the hit's query, frame and context offset are its
/// context's (`contexts[context_idx]`, the batch's `query_contexts`, which `saved` reads), and
/// its ends are its starts plus its `length`. The offsets are 32-bit, as NCBI's: those in the
/// query are within one context (whose start, `query_context_offset`, is an `i32`), those in the
/// subject within one chunk of at most `MAX_DBSEQ_LEN` letters. A subject's hits hold 32 bytes
/// per hit (44 with the context's values and the ends held, 72 with 64-bit offsets: pyani's
/// fragments of one genome x another, about a million hits per chunk, 69 MiB each).
#[derive(Clone, Copy)]
struct UngappedHit {
    /// NCBI's `score` (descending) above its `s_start`: `!x_ord(score) << 32 | s_start`.
    k1: u64,
    /// NCBI's `length` (descending) above its `q_start` in the concatenated query:
    /// `!x_ord(length) << 32 | x_ord(q_start)`.
    k2: u64,
    /// No NCBI counterpart: the hit's place in its list, set just before the list is sorted
    /// (`x_number_hits`), so that hits with the same keys keep the order in which they were
    /// saved, as NCBI's stable sort keeps them.
    ordinal: u32,
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:3908-3913
    context_idx: u32,
    // NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_def.h:135-150
    // Initial word hit offsets (seed) stored in init_hsp->offsets.qs_offsets.
    seed_q_off: u32,
    seed_s_off: u32,
}

/// No NCBI counterpart: an `Int4` as a `u32` in the same order (its sign bit flipped), the form
/// of the signed values in `UngappedHit`'s keys.
#[inline(always)]
const fn x_ord(v: i32) -> u32 {
    (v as u32) ^ 0x8000_0000
}

/// No NCBI counterpart: the `Int4` of `x_ord`'s `u32`.
#[inline(always)]
const fn x_unord(v: u32) -> i32 {
    (v ^ 0x8000_0000) as i32
}

impl UngappedHit {
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:752-756 (the same at
    // 923-927)
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:2384-2392
    /// The initial hit that NCBI saves for the word hit at `q_off` (an offset in the concatenated
    /// query) and `s_off` of context `context_idx` (`ctx`, which is `contexts[context_idx]` of
    /// the batch's `query_contexts`), with the ungapped extension `ungapped` (offsets in the
    /// concatenated query), and whose offsets `s_AdjustInitialHSPOffsets` makes context-relative.
    /// NCBI's extensions run on the
    /// concatenated query (na_ungapped.c:164-206 and 284-310), so a saved hit can start left of
    /// its context: where the exact walk passes two sentinels (half of `INT4_MIN` each,
    /// blast_stat.c:1124-1127) and its `Int4` sum wraps above 0 (a raw X-drop of 2^30 or more,
    /// such as the `INT_MIN` of `-xdrop_ungap 1e10`, does not stop the walk at the first one),
    /// or where the approximate walk, which reads the sentinel as bases, keeps a hit below the
    /// cutoff (`off_found`). Its `q_start` is then a negative `Int4` (the `ASSERT` above is not
    /// compiled into NCBI's release), and `qs` here is that value. The hit's start in the
    /// concatenated query, which the sort compares, is the context's offset plus that `Int4`.
    #[inline(always)]
    fn saved(
        context_idx: u32,
        ctx: &QueryContext,
        q_off: usize,
        s_off: usize,
        ungapped: &UngappedData,
    ) -> Self {
        let qs = ungapped.q_start as i32 - ctx.query_offset;
        let q_concat = ctx.query_offset + qs;
        let length = ungapped.length as i32;
        UngappedHit {
            k1: (u64::from(!x_ord(ungapped.score)) << 32) | u64::from(ungapped.s_start as u32),
            k2: (u64::from(!x_ord(length)) << 32) | u64::from(x_ord(q_concat)),
            ordinal: 0,
            context_idx,
            // NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_def.h:142-145
            // The word hit lies in its context, so its offset is not negative.
            seed_q_off: (q_off - ctx.query_offset as usize) as u32,
            seed_s_off: s_off as u32,
        }
    }

    // NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_extend.h:142-147
    /// NCBI's `ungapped_data->score`.
    #[inline(always)]
    fn score(&self) -> i32 {
        x_unord(!((self.k1 >> 32) as u32))
    }

    /// NCBI's `ungapped_data->s_start` (subject start in search_seq coordinates; never
    /// negative: the left walks stop at the subject's first base).
    #[inline(always)]
    fn ss(&self) -> u32 {
        self.k1 as u32
    }

    /// NCBI's `ungapped_data->length`.
    #[inline(always)]
    fn length(&self) -> i32 {
        x_unord(!((self.k2 >> 32) as u32))
    }

    /// The subject end (exclusive): `s_start + length`.
    #[inline(always)]
    fn se(&self) -> u32 {
        self.ss().wrapping_add(self.length() as u32)
    }

    /// NCBI's `ungapped_data->q_start` in the concatenated query, before
    /// `s_AdjustInitialHSPOffsets` (what the sort compares).
    #[inline(always)]
    fn q_concat(&self) -> i32 {
        x_unord(self.k2 as u32)
    }

    /// The hit's context in the batch's `contexts` (those that `saved` read).
    #[inline(always)]
    fn context<'c>(&self, contexts: &'c [QueryContext]) -> &'c QueryContext {
        &contexts[self.context_idx as usize]
    }

    /// The hit's query (its context's).
    #[inline(always)]
    fn query_idx(&self, contexts: &[QueryContext]) -> u32 {
        self.context(contexts).query_idx
    }

    /// The start of the hit's context in the concatenated query.
    #[inline(always)]
    fn query_context_offset(&self, contexts: &[QueryContext]) -> i32 {
        self.context(contexts).query_offset
    }

    /// NCBI's context-relative `Int4` `q_start` (`saved`): negative for a hit that starts left
    /// of its context.
    #[inline(always)]
    fn qs(&self, contexts: &[QueryContext]) -> i32 {
        self.q_concat() - self.query_context_offset(contexts)
    }

    /// The context-relative query end (exclusive): `q_start + length`.
    #[inline(always)]
    fn qe(&self, contexts: &[QueryContext]) -> i32 {
        self.qs(contexts) + self.length()
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:4012-4017
    /// The seed of the greedy alignment, in NCBI's `Int4` (its `Uint4` fields hold these
    /// values, which `BLAST_GreedyGappedAlignment` takes as `Int4`): the middle of the hit.
    /// The query offset is negative where more of the hit lies left of its context than in it.
    #[inline(always)]
    fn greedy_seed(&self, contexts: &[QueryContext]) -> (i32, i32) {
        let half = self.length() / 2;
        (self.qs(contexts) + half, self.ss() as i32 + half)
    }
}

// No NCBI counterpart: only where LOSAT keeps its buffers (no value changes).
/// EXPERIMENT (LOSAT_X_BNMAPPED, a switch of the strict set, `utils/xswitch.rs`: on unless it is
/// `0`): the large per-subject buffers of BLASTN (the
/// blocks and sequences read from a database and their BLASTNA letters, `database.rs`; megablast's
/// one-byte copy of a chunk on its first fenced greedy call, `alignment/x_greedy_prelim.rs`
/// `XPrelimChunkCopy`, made in `prelim_subject.rs`; the ungapped hits of a subject as the seed stages
/// push them, `x_push_ungapped`, and as the merge of the folded strips puts them together,
/// `x_pair_seed_part.rs`; the scratch of their stable sort by score (LOSAT_X_BNSORTINPLACE at `0`),
/// but not in the per-query groups of `LOSAT_X_QGROUPPAR`; and the destinations of their grouping by
/// query, `x_qgroup_par::group_in_place`) are kept in buffers that glibc maps from 1 MiB on, so that
/// they are returned when they are dropped instead of staying in the arena of the worker thread that
/// freed them; the database's buffers and the chunk copies (when the chunk's gapped stage ends) and
/// the sort's scratch go to shared pools (`utils::x_mapped::X_BYTES`, `X_SORT`) when they are done, so
/// that the next thread that needs one takes it with its pages resident. A worker of the preliminary stage
/// reads its blocks below 1 MiB into one buffer that it keeps from one block to the next, only its
/// bytes past those of the last block zeroed (`database.rs` `x_read_block`; a block of 1 MiB or
/// more, one long sequence, and one job's bytes of a longer one, `StageWindow`, take a buffer of
/// the pool). The hits are not pooled:
/// a thread keeps its scratch, and with it its hit buffer, from one subject to the next (as NCBI
/// keeps its `init_hitlist`), so idle hit buffers in a pool only added to what was in use (Sakai x
/// EDL933 `-subject` blastn at 4 threads, max RSS 298-327 MiB with a pool of 64 MiB, 245-264
/// without, 238-261 with the switch off).
fn x_bn_mapped() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| crate::utils::xswitch::on("LOSAT_X_BNMAPPED"))
}

/// No NCBI counterpart (where LOSAT keeps its bytes; NCBI lends its mapping of the volume):
/// EXPERIMENT (LOSAT_X_BNREAD, in the strict set: on unless it is `0`) the preliminary stage of a
/// `-db` search reads a long sequence's bytes where its jobs need them: its block holds its length
/// only (`database::x_read_block`), and each loop over its chunks, a pool job's or the sequence's
/// own, reads one job's bytes at a time (1,250,001) into one buffer (`database::StageWindow`). So a
/// thread that searches such a sequence holds one job's bytes of it, instead of the whole sequence.
/// (Of a sequence whose stored bytes alone fit one job's, the block leaves out the ambiguity data.)
/// The traceback decodes a long sequence from the file in pieces (`database::x_read_listed`).
/// At `0` every block and sequence is read whole, as before, and no chunk reads.
fn x_bn_read() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| crate::utils::xswitch::on("LOSAT_X_BNREAD"))
}

/// No NCBI counterpart: EXPERIMENT (LOSAT_X_MBHITPF, in the strict set: on unless it is `0`) the
/// first extension of a hit reads the query at a place the hit's cell chose, a cache miss for a
/// query of megabases; the loop over the offset pairs prefetches the line of the hit `X_HIT_AHEAD`
/// places on. It changes no value. It has no rule of its own: it acts wherever that loop runs
/// (`two_stage_scan`'s pair loop of `search_query_batch`), so it is not recorded (`LOSAT_X_REACH`).
fn x_mb_hit_prefetch() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| crate::utils::xswitch::on("LOSAT_X_MBHITPF"))
}
const X_HIT_AHEAD: usize = 16;

/// No NCBI counterpart: EXPERIMENT (LOSAT_X_BNPVONCE, in the strict set: on unless it is `0`) the
/// scan of a table laid out as packed CSR tests each word once, in the head's presence bits, when
/// those fit the second-level cache (4^11 cells or fewer); a larger head keeps the small presence
/// vector in front. The words it keeps are the words with hits either way (the presence vector
/// only skips words without hits). It changes no value. The serial scan asks it only while
/// `LOSAT_X_BNSCANTILE` is `0` (`x_bn_scan_tile`); the strip scan of `x_pair_seed` always.
fn x_bn_pv_once(head: &x_dc_csr::XPacked<'_>) -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    let on = *ON.get_or_init(|| crate::utils::xswitch::on("LOSAT_X_BNPVONCE"));
    let once = on && head.x_bits_bytes() <= X_PV_ONCE_MAX_BITS;
    crate::utils::xreach::x_reach!("LOSAT_X_BNPVONCE", once);
    once
}
const X_PV_ONCE_MAX_BITS: usize = 1 << 20;

/// No NCBI counterpart: EXPERIMENT (LOSAT_X_BNEXTFIRST, in the strict set: on unless it is `0`)
/// `pair_extend::extend_offset_pairs` looks up a hit's context later than at the hit's start: where
/// the table's lookup width is below the word size, after the hit is extended to its word, and where
/// it is the word size, before the ungapped extension, as NCBI does (na_ungapped.c:728-733,897-903),
/// so a hit that is dropped earlier costs no lookup. The strips' scan (`x_pair_seed::seed_of_pair_in`)
/// does the first of the two. The words and every value are the same.
pub(super) fn x_bn_ext_first() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| crate::utils::xswitch::on("LOSAT_X_BNEXTFIRST"))
}

/// No NCBI counterpart: EXPERIMENT (LOSAT_X_BNSCANTILE, in the strict set: on unless it is `0`)
/// the scan of a contiguous table laid out as packed CSR (the serial one, `two_stage_scan`, and the
/// strips' of PAIRPAR, `x_pair_seed::scan_strip_tiled`) tests each word
/// in the head's bits with one branch per tile of words (`two_stage_scan::x_scan_tiled`): the word's
/// bit is shifted into the tile's mask, so the reads of the bits of the words that follow (a random
/// read of a 4 MiB head for 4^12 cells) go on while it is out. The words, their order, runs and
/// every value are the same. `packed`: the table's head is packed (`x_reach!` marks the packed
/// heads' scans, own side, and the serial scans of other heads and of tables with chains, reference
/// side, when the run records, `ScanBatch::x_reach_recording`: a test for every chunk, no call; the
/// strips' scan of a packed head asks `x_bn_scan_tile_on` and marks the own side itself).
#[inline]
fn x_bn_scan_tile(scan: &prelim_subject::ScanBatch<'_>, packed: bool) -> bool {
    let on = scan.x_scan_tile;
    if on && scan.x_reach_recording {
        crate::utils::xreach::x_reach!("LOSAT_X_BNSCANTILE", packed);
    }
    on && packed
}

/// The switch of `x_bn_scan_tile`, which a batch reads once (`ScanBatch::x_scan_tile`).
fn x_bn_scan_tile_on() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| crate::utils::xswitch::on("LOSAT_X_BNSCANTILE"))
}

/// No NCBI counterpart: EXPERIMENT (LOSAT_X_BNTBRANGE) the traceback of a database search decodes
/// a sequence of at least `x_tb_range_min` bases that is not damaged (its ambiguity runs' offsets
/// do not decrease and its ambiguity data are not shorter than their count) in the ranges of its
/// HSPs only, as NCBI's partial fetch does (`database::traceback_listed`).
pub(super) fn x_bn_tb_range() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| crate::utils::xswitch::on("LOSAT_X_BNTBRANGE"))
}

/// No NCBI counterpart: the shortest sequence that LOSAT_X_BNTBRANGE decodes in ranges, 1 Mi
/// bases (below it the whole BLASTNA is small); `LOSAT_X_BNTBRANGEMIN=<bases>` sets it (0 = every
/// sequence, for the tests: the fixtures' sequences are short).
pub(super) fn x_tb_range_min() -> usize {
    static MIN: std::sync::OnceLock<usize> = std::sync::OnceLock::new();
    *MIN.get_or_init(|| {
        std::env::var("LOSAT_X_BNTBRANGEMIN")
            .ok()
            .and_then(|v| v.trim().parse::<usize>().ok())
            .unwrap_or(crate::utils::x_mapped::X_MAPPED_FROM)
    })
}

/// No NCBI counterpart: records for `LOSAT_X_REACH` whether a buffer of `bytes` takes
/// LOSAT_X_BNMAPPED's own path (mapped, and pooled where it has a pool) or stays as `Vec` keeps
/// it (below 1 MiB, or not glibc).
pub(super) fn x_bn_mapped_reach(bytes: usize) {
    crate::utils::xreach::x_reach!(
        "LOSAT_X_BNMAPPED",
        crate::utils::x_mapped::x_is_mapped(bytes)
    );
}

/// No NCBI counterpart: EXPERIMENT (LOSAT_X_BNMAPPED) the pool of the scratch of the hits' sort
/// by score (`x_mapped::x_sort_by_mapped`) where that sort is the stable one (LOSAT_X_BNSORTINPLACE
/// at `0`; the in-place sort takes no scratch), whose idle buffers may hold `x_sort_idle_bytes`.
/// Without it each sort maps its scratch again and touches every page of it (Sakai x EDL933
/// `-subject` blastn, where the hits of one chunk are sorted at a time: x1.009-1.027 of the time
/// with the switch off). The idle buffers are freed when a query batch's preliminary stage ends
/// (`x_clear_idle` next to `x_lut_drop::after_prelim`); two searches of one process at once share
/// the pool, so one's clear may free the other's idle buffer (time only).
static X_SORT: crate::utils::x_mapped::XPool<UngappedHit> =
    crate::utils::x_mapped::XPool::new(x_sort_idle_bytes);

/// No NCBI counterpart: the built-in bound of `x_sort_idle_bytes`, in MiB: one scratch of the
/// largest hit lists measured (Sakai x EDL933 `-subject` blastn sorts 10 lists of 1.0-11.4 MiB;
/// with 8 each of the 5 above 9 MiB is mapped again, x1.009 of the time).
const X_SORT_IDLE_MIB: usize = 16;

/// No NCBI counterpart: the idle bound of `X_SORT` (`LOSAT_X_SORTIDLE` MiB, a tuning variable,
/// 0 to 65,536; built-in `X_SORT_IDLE_MIB`).
fn x_sort_idle_bytes() -> usize {
    static IDLE: std::sync::OnceLock<usize> = std::sync::OnceLock::new();
    *IDLE.get_or_init(|| crate::utils::x_mapped::x_idle_bytes("LOSAT_X_SORTIDLE", X_SORT_IDLE_MIB))
}

/// No NCBI counterpart: LOSAT's bound of a list of initial hits (a chunk's, and a partition's of
/// LOSAT_X_PAIRPARFOLD): a list holds fewer than `X_HITS_MAX` hits, so that their places
/// (`x_number_hits`) and their counts and places by query (`x_qgroup_par::Census::of`,
/// `x_qgroup_par::group_in_place`) are `u32`s. A list that reaches it is full (`x_hits_full`):
/// it takes no more hits (`x_push_ungapped`; the merge of a partitioned stage,
/// `x_pair_seed::part`), and its chunk ends the search with LOSAT's out-of-memory report, exit
/// status 4 (`prelim_subject::chunk_hsp_list`). Its capacity never passes the bound
/// (`x_reserve_ungapped`), so the check costs nothing per hit: it runs where a push finds the
/// capacity reached. NCBI counts a chunk's hits in an `Int4`.
const X_HITS_MAX: usize = u32::MAX as usize;

/// The bound of the lists of initial hits (`X_HITS_MAX`).
#[cfg(not(test))]
#[inline(always)]
fn x_hits_max() -> usize {
    X_HITS_MAX
}

// The bound of the lists of initial hits of this thread in unit tests: `X_HITS_MAX` unless a
// test sets a smaller one (a full list without 2^32 hits).
#[cfg(test)]
std::thread_local! {
    static X_HITS_MAX_TEST: std::cell::Cell<usize> = const { std::cell::Cell::new(X_HITS_MAX) };
}

#[cfg(test)]
fn x_hits_max() -> usize {
    X_HITS_MAX_TEST.with(std::cell::Cell::get)
}

/// Sets this thread's bound of the lists of initial hits (`X_HITS_MAX_TEST`) until it is dropped.
#[cfg(test)]
struct XHitsMaxGuard;

#[cfg(test)]
impl XHitsMaxGuard {
    fn set(max: usize) -> Self {
        X_HITS_MAX_TEST.with(|bound| bound.set(max));
        XHitsMaxGuard
    }
}

#[cfg(test)]
impl Drop for XHitsMaxGuard {
    fn drop(&mut self) {
        X_HITS_MAX_TEST.with(|bound| bound.set(X_HITS_MAX));
    }
}

/// No NCBI counterpart: whether a list of initial hits is full (`X_HITS_MAX`).
#[inline(always)]
fn x_hits_full(hits: &[UngappedHit]) -> bool {
    hits.len() >= x_hits_max()
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_extend.c:336-355
/// `hits.push(hit)`, growing as `Vec` does; with LOSAT_X_BNMAPPED with the capacity of
/// `x_mapped::x_reserve_mapped`. A full list (`X_HITS_MAX`) takes no more hits.
#[inline(always)]
fn x_push_ungapped(hits: &mut Vec<UngappedHit>, hit: UngappedHit) {
    if hits.len() == hits.capacity() && !x_grow_ungapped(hits) {
        return;
    }
    hits.push(hit);
}

/// The growth of a list of initial hits whose capacity is reached (`x_reserve_ungapped`, mapped
/// with LOSAT_X_BNMAPPED), or `false`, having grown nothing, where the list is full
/// (`X_HITS_MAX`).
#[cold]
#[inline(never)]
fn x_grow_ungapped(hits: &mut Vec<UngappedHit>) -> bool {
    if x_hits_full(hits) {
        return false;
    }
    x_reserve_ungapped(hits, 1, x_bn_mapped());
    true
}

/// No NCBI counterpart: room for `additional` more hits in a list of initial hits, which the
/// caller has checked fit (`hits.len() + additional <= X_HITS_MAX`): `Vec::reserve`, or with
/// `mapped` (LOSAT_X_BNMAPPED: the seed stages' pushes, `x_grow_ungapped`, and the merge of the
/// folded strips, `x_pair_seed_part.rs`)
/// `x_mapped::x_reserve_mapped`, whose doubling is cut at the bound, so that the list's capacity
/// never passes it (a push at the bound then reaches `x_grow_ungapped`).
fn x_reserve_ungapped(hits: &mut Vec<UngappedHit>, additional: usize, mapped: bool) {
    let max = x_hits_max();
    let need = hits.len().saturating_add(additional);
    debug_assert!(need <= max, "the caller checked that the hits fit");
    if hits.capacity() >= need {
        return;
    }
    // The capacity of `reserve` and `x_reserve_mapped`: twice the capacity, or `need` if more
    // (Vec's first capacity, 4 hits, and a mapped buffer's least length, `x_mapped_capacity`,
    // are far below the bound).
    if need.max(hits.capacity().saturating_mul(2)) <= max {
        if mapped {
            crate::utils::x_mapped::x_reserve_mapped(hits, additional);
        } else {
            hits.reserve(additional);
        }
    } else {
        hits.reserve_exact(max - hits.len());
    }
    debug_assert!(
        hits.capacity() <= max,
        "the capacity stays within the bound"
    );
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_extend.c:271-300
// NCBI's `ungapped_data->q_start` is an offset in the concatenated query (the
// scan and the ungapped extension run on the whole query block, and the sort
// comes before `s_AdjustInitialHSPOffsets`), so hits of different contexts
// never tie on it; the hit keeps that `Int4` (`UngappedHit::q_concat`: its
// context's offset plus its context-relative start, which is negative for a
// hit that starts left of its context).
// NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:206-207
fn score_compare_ungapped_hits(a: &UngappedHit, b: &UngappedHit) -> std::cmp::Ordering {
    let a_len = a.length();
    let b_len = b.length();
    let a_q_start = a.q_concat();
    let b_q_start = b.q_concat();

    b.score()
        .cmp(&a.score())
        .then_with(|| a.ss().cmp(&b.ss()))
        .then_with(|| b_len.cmp(&a_len))
        .then_with(|| a_q_start.cmp(&b_q_start))
        .then_with(|| b_len.cmp(&a_len))
}

/// No NCBI counterpart: EXPERIMENT (LOSAT_X_BNSORTINPLACE, in the strict set: on unless it is
/// `0`) a list of initial hits is sorted by score in place (`x_sort_ungapped_hits`), with no
/// scratch: on the hits' keys and then their places in the list, which `x_number_hits` sets in
/// the order in which they were saved. Two hits never have the same keys and place, so the
/// order is the only one of that total order, the order of NCBI's stable sort with
/// `score_compare_ungapped_hits` (whose values the keys hold, in its order). With `0` the stable
/// sort of the same hits runs, its scratch from `X_SORT` with LOSAT_X_BNMAPPED (`sort_by`'s for
/// the query groups of LOSAT_X_QGROUPPAR).
fn x_bn_sort_in_place() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| crate::utils::xswitch::on("LOSAT_X_BNSORTINPLACE"))
}

// No NCBI counterpart: counters of the summary line (`x_bn_sort_print_summary`, LOSAT_X_STATS):
// the lists sorted in place and their hits, counted only where LOSAT_X_STATS is set
// (`xstats::on`); they change no value NCBI computes.
static X_SORTS_IN_PLACE: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);
static X_HITS_SORTED_IN_PLACE: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);

/// No NCBI counterpart: sets each hit's `ordinal` to its place in `hits`, the order in which the
/// seed stage saved them, before the in-place sort (`x_sort_ungapped_hits`). A list holds fewer
/// than `X_HITS_MAX` hits (a full one ends the search before it is sorted,
/// `prelim_subject::chunk_hsp_list`), so each place is a `u32`.
fn x_number_hits(hits: &mut [UngappedHit]) {
    debug_assert!(
        !x_hits_full(hits),
        "a full list ends the search before its sort"
    );
    for (ordinal, hit) in hits.iter_mut().enumerate() {
        hit.ordinal = ordinal as u32;
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_extend.c:306-310
/// NCBI's sort of the initial hits by score (`Blast_InitHitListSortByScore`, glibc 2.39's stable
/// qsort with `score_compare_match`): `in_place` (LOSAT_X_BNSORTINPLACE, `x_bn_sort_in_place`, read
/// once by the caller) sorts in place on `(k1, k2, ordinal)`, the hits numbered by `x_number_hits`
/// first; else the stable sort with `score_compare_ungapped_hits`, its scratch a mapped buffer of
/// `mapped` (`x_mapped::x_sort_by_mapped`) or `sort_by`'s. The order is the same.
fn x_sort_ungapped_hits(
    hits: &mut [UngappedHit],
    in_place: bool,
    mapped: Option<&crate::utils::x_mapped::XPool<UngappedHit>>,
) {
    if in_place {
        if crate::utils::xstats::on() {
            X_SORTS_IN_PLACE.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
            X_HITS_SORTED_IN_PLACE
                .fetch_add(hits.len() as u64, std::sync::atomic::Ordering::Relaxed);
        }
        hits.sort_unstable_by_key(|hit| (hit.k1, hit.k2, hit.ordinal));
    } else if let Some(pool) = mapped {
        crate::utils::x_mapped::x_sort_by_mapped(hits, score_compare_ungapped_hits, pool);
    } else {
        hits.sort_by(score_compare_ungapped_hits);
    }
}

/// The sort by score of a chunk's whole list of initial hits (a gapped search outside the query
/// groups of LOSAT_X_QGROUPPAR, and an `-ungapped` one): numbered and sorted in place, or with
/// LOSAT_X_BNSORTINPLACE at `0` the stable sort, whose scratch with LOSAT_X_BNMAPPED is a mapped
/// buffer of `X_SORT`. Records for `LOSAT_X_REACH` whether the list is mapped (LOSAT_X_BNMAPPED's
/// own path, `x_push_ungapped`; the scratch of `0`'s sort is as long).
fn x_sort_chunk_hits(hits: &mut [UngappedHit]) {
    if x_bn_sort_in_place() {
        x_number_hits(hits);
    }
    x_sort_numbered_chunk_hits(hits);
}

/// `x_sort_chunk_hits` of hits that `x_number_hits` has numbered where the sort in place needs it.
fn x_sort_numbered_chunk_hits(hits: &mut [UngappedHit]) {
    let in_place = x_bn_sort_in_place();
    let mapped = x_bn_mapped();
    if mapped {
        x_bn_mapped_reach(
            hits.len()
                .saturating_mul(std::mem::size_of::<UngappedHit>()),
        );
    }
    x_sort_ungapped_hits(hits, in_place, mapped.then_some(&X_SORT));
}

/// Preliminary gapped HSP data for greedy traceback.
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:4012-4031
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:4058-4077
// NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_hits.h:96-101
#[derive(Clone, Debug)]
struct PrelimHit {
    context_idx: u32,
    query_idx: u32,
    query_frame: i32,
    query_context_offset: i32,
    /// NCBI's `Int4` `query.offset` and `query.end` of the HSP in its context. They lie outside
    /// the context (`prelim_qs < 0`, or `prelim_qe` past the context's length) for an HSP from a
    /// hit that passes an end of its context (`UngappedHit::saved`): an `-ungapped` HSP
    /// (`prelim_hsp_list::ungapped_hsp_list`) or a greedy alignment from a seed outside the
    /// context (`prelim_hsp_list::x_prelim_extend`).
    prelim_qs: i32,
    prelim_qe: i32,
    prelim_ss: usize,
    prelim_se: usize,
    prelim_score: i32,
    /// NCBI's `Int4` `query.gapped_start` (outside the context where the greedy alignment's
    /// estimate of its start lies outside it) and `subject.gapped_start`.
    seed_qs: i32,
    seed_ss: usize,
    /// The e-value of the preliminary stage (set before its reap); a merge of two HSPs keeps
    /// the first one's (`s_BlastMergeTwoHSPs` does not change `evalue`).
    prelim_evalue: f64,
}

// No NCBI counterpart: the sizes of the hit records that each subject's lists hold (NCBI's
// `BlastInitHSP` + `BlastUngappedData`, `BlastHSP`; `PrelimHit`'s on 64-bit targets, where its
// `usize` fields are 8 bytes).
const _: () = assert!(std::mem::size_of::<UngappedHit>() == 32);
#[cfg(target_pointer_width = "64")]
const _: () = assert!(std::mem::size_of::<PrelimHit>() == 64);

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:1330-1353
fn score_compare_prelim_hits(a: &PrelimHit, b: &PrelimHit) -> std::cmp::Ordering {
    b.prelim_score
        .cmp(&a.prelim_score)
        .then_with(|| a.prelim_ss.cmp(&b.prelim_ss))
        .then_with(|| b.prelim_se.cmp(&a.prelim_se))
        .then_with(|| a.prelim_qs.cmp(&b.prelim_qs))
        .then_with(|| b.prelim_qe.cmp(&a.prelim_qe))
}

type PrelimHitCompare = fn(&PrelimHit, &PrelimHit) -> std::cmp::Ordering;

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:2286-2320
fn query_offset_compare_prelim_hits(a: &PrelimHit, b: &PrelimHit) -> std::cmp::Ordering {
    a.context_idx
        .cmp(&b.context_idx)
        .then_with(|| a.prelim_qs.cmp(&b.prelim_qs))
        .then_with(|| a.prelim_ss.cmp(&b.prelim_ss))
        .then_with(|| b.prelim_score.cmp(&a.prelim_score))
        .then_with(|| b.prelim_qe.cmp(&a.prelim_qe))
        .then_with(|| b.prelim_se.cmp(&a.prelim_se))
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:2351-2386
fn query_end_compare_prelim_hits(a: &PrelimHit, b: &PrelimHit) -> std::cmp::Ordering {
    a.context_idx
        .cmp(&b.context_idx)
        .then_with(|| a.prelim_qe.cmp(&b.prelim_qe))
        .then_with(|| a.prelim_se.cmp(&b.prelim_se))
        .then_with(|| b.prelim_score.cmp(&a.prelim_score))
        .then_with(|| b.prelim_qs.cmp(&a.prelim_qs))
        .then_with(|| b.prelim_ss.cmp(&a.prelim_ss))
}

fn qsort_prelim_hits_by(hsps: &mut [PrelimHit], compare: PrelimHitCompare) {
    if hsps.len() <= 1 {
        return;
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:1379-1381
    // Keep the NCBI comparator fields and call timing while using the same
    // stable Rust sort on every target.
    hsps.sort_by(compare);
}

fn sort_prelim_hits_by_score(hsps: &mut [PrelimHit]) {
    if hsps.len() <= 1 {
        return;
    }

    let sorted = hsps
        .windows(2)
        .all(|pair| score_compare_prelim_hits(&pair[0], &pair[1]) != std::cmp::Ordering::Greater);
    if sorted {
        return;
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:555
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:1374-1382
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_traceback.c:358-365
    // Preliminary HSPs drive traceback interval-tree insertion order. The
    // target-neutral stable sort preserves incoming order for comparator ties.
    qsort_prelim_hits_by(hsps, score_compare_prelim_hits);
}

fn purge_prelim_hits_with_common_endpoints(mut hsps: Vec<PrelimHit>) -> Vec<PrelimHit> {
    if hsps.len() <= 1 {
        return hsps;
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:540-557
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:2455-2535
    // Preliminary BLASTN HSPs run with `purge` enabled, so common-start/common-end
    // duplicates are deleted, not trimmed. The full traceback stage still uses
    // the later trim (`purge` disabled) then delete (`purge` enabled) passes over final HSPs with edit scripts.
    qsort_prelim_hits_by(&mut hsps, query_offset_compare_prelim_hits);
    // In place: `dedup_by` drops an HSP that matches the last one kept, as the copy into a
    // second vector did.
    hsps.dedup_by(|hsp, prev| {
        prev.context_idx == hsp.context_idx
            && prev.prelim_qs == hsp.prelim_qs
            && prev.prelim_ss == hsp.prelim_ss
    });
    let mut kept = hsps;

    if kept.len() <= 1 {
        return kept;
    }

    qsort_prelim_hits_by(&mut kept, query_end_compare_prelim_hits);
    kept.dedup_by(|hsp, prev| {
        prev.context_idx == hsp.context_idx
            && prev.prelim_qe == hsp.prelim_qe
            && prev.prelim_se == hsp.prelim_se
    });

    kept
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:1464-1537
// BLASTN subject frame is always +1; subject offsets fit in NCBI's `Int4`.
impl crate::core::blast_hits::ChunkMergeHsp for PrelimHit {
    fn merge_context(&self) -> i32 {
        self.context_idx as i32
    }
    fn merge_subject_frame(&self) -> i32 {
        1
    }
    fn merge_q_start(&self) -> i32 {
        self.prelim_qs
    }
    fn merge_q_end(&self) -> i32 {
        self.prelim_qe
    }
    fn merge_s_start(&self) -> crate::core::subject_pos::SubjectPos {
        self.prelim_ss as crate::core::subject_pos::SubjectPos
    }
    fn merge_s_end(&self) -> crate::core::subject_pos::SubjectPos {
        self.prelim_se as crate::core::subject_pos::SubjectPos
    }
    fn merge_score(&self) -> i32 {
        self.prelim_score
    }
    fn merge_q_gapped_start(&self) -> i32 {
        self.seed_qs
    }
    fn merge_s_gapped_start(&self) -> crate::core::subject_pos::SubjectPos {
        self.seed_ss as crate::core::subject_pos::SubjectPos
    }
    fn set_merge_bounds(
        &mut self,
        q_start: i32,
        q_end: i32,
        s_start: crate::core::subject_pos::SubjectPos,
        s_end: crate::core::subject_pos::SubjectPos,
    ) {
        self.prelim_qs = q_start;
        self.prelim_qe = q_end;
        self.prelim_ss = s_start as usize;
        self.prelim_se = s_end as usize;
    }
    fn set_merge_gapped_start(
        &mut self,
        q_gapped_start: i32,
        s_gapped_start: crate::core::subject_pos::SubjectPos,
    ) {
        self.seed_qs = q_gapped_start;
        self.seed_ss = s_gapped_start as usize;
    }
    fn set_merge_score(&mut self, score: i32) {
        self.prelim_score = score;
    }
}

/// NCBI's preliminary subject-best-hit filter (`-subject_besthit`) over the combined HSP
/// list of a subject, applied after each chunk is merged, before traceback: the list holds the
/// HSPs of every query, each with the length of its own context.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:586-591
fn prelim_subject_best_hit(combined: &mut Vec<PrelimHit>, query_lengths: &[usize]) {
    crate::core::blast_hits::subject_besthit(combined, true, |hit| {
        crate::core::blast_hits::BestHitExtent {
            context: i64::from(hit.context_idx),
            query_frame: hit.query_frame,
            offset: i64::from(hit.prelim_qs),
            end: i64::from(hit.prelim_qe),
            query_length: query_lengths[hit.query_idx as usize] as i64,
        }
    });
}

/// Cuts `hits`, the HSPs of the subject chunk at `offset`, down before they wait for their merge:
/// drops each HSP that the best-hit filter after that merge (`prelim_subject_best_hit`) removes
/// whatever the chunks before it hold. That is an HSP B after a better HSP A (no tie) of its
/// context whose query range holds B's, where neither starts in the overlap with the chunk before.
///
/// Exact: the merge changes neither and puts A before B. If A is kept when its turn comes, it
/// removes B; what removed A before that turn has A's range within its own widened one, so B's too,
/// and removed B in the same turn. So B is gone before its own turn and removes nothing. Here no
/// range is widened: an HSP within a widened range is not always within that of what removes the
/// better one. The filter's widened ranges start at 0 or later, so a B that starts below 0 stays.
///
/// The merge's swaps (`strip_to_front`) move HSPs outside the overlap too, which decides the order
/// of ties. Returns the order of the HSPs that are left after the swaps of the whole list, empty
/// where that is their order in `hits`.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:2537-2580,2890-2945
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
fn drop_contained_prelim_hits(
    hits: &mut Vec<PrelimHit>,
    offset: usize,
    chunk_overlap_size: usize,
) -> Vec<u32> {
    let in_strip = |hsp: &PrelimHit| starts_in_overlap(hsp, offset, chunk_overlap_size);
    // The query ranges so far that no other one holds: context and start, to end and place in
    // `hits`. Within a context the ends ascend with the starts.
    let mut ranges = std::collections::BTreeMap::<(u32, i32), (i32, usize)>::new();
    let mut dropped = vec![false; hits.len()];
    for (index, hsp) in hits.iter().enumerate() {
        if in_strip(hsp) {
            continue;
        }
        let (context, end) = (hsp.context_idx, hsp.prelim_qe);
        let start = (context, hsp.prelim_qs);
        let before = ranges.range((context, i32::MIN)..=start).next_back();
        if let Some((_, &(_, better))) = before.filter(|(_, (widest, _))| *widest >= end) {
            dropped[index] =
                hsp.prelim_qs >= 0 && score_compare_prelim_hits(&hits[better], hsp).is_lt();
            continue;
        }
        while let Some((&held, _)) = (ranges.range(start..).next())
            .filter(|(held, (held_end, _))| held.0 == context && *held_end <= end)
        {
            ranges.remove(&held);
        }
        ranges.insert(start, (end, index));
    }
    if !dropped.contains(&true) {
        return Vec::new();
    }

    // (NCBI counts a list's HSPs in an `Int4`.)
    let mut order: Vec<u32> = (0..hits.len() as u32).collect();
    strip_to_front(&mut order, |&index| in_strip(&hits[index as usize]));
    order.retain(|&index| !dropped[index as usize]);
    let mut left = 0;
    let places: Vec<u32> = (dropped.iter())
        .map(|&dropped| {
            let place = left;
            left += u32::from(!dropped);
            place
        })
        .collect();
    for index in &mut order {
        *index = places[*index as usize];
    }
    let mut marks = dropped.iter();
    hits.retain(|_| marks.next() == Some(&false));
    if order.is_sorted() {
        return Vec::new();
    }
    order.shrink_to_fit();
    order
}

/// Whether an HSP of the subject chunk at `offset` starts in its overlap with the chunk before it,
/// so that the merge of the two lists compares it with that one's.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:2901-2910
fn starts_in_overlap(hsp: &PrelimHit, offset: usize, chunk_overlap_size: usize) -> bool {
    hsp.prelim_ss < offset.saturating_add(chunk_overlap_size)
}

/// Puts the HSPs of a list that are `in_strip` first, in their order, with swaps that reorder the
/// others. Returns how many they are.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:2890-2945
fn strip_to_front<T>(list: &mut [T], in_strip: impl Fn(&T) -> bool) -> usize {
    let mut hspcnt = 0;
    for index in 0..list.len() {
        if in_strip(&list[index]) {
            list.swap(hspcnt, index);
            hspcnt += 1;
        }
    }
    hspcnt
}

/// Where the second of two preliminary HSP lists continues the first: the start of a subject
/// chunk, or the offsets of a query chunk's contexts (plus and minus strand; `Blast_HSPListsMerge`
/// takes a negative `contexts_per_query` for the subject).
#[derive(Clone, Copy)]
enum HspListSplit {
    Subject { offset: usize },
    Query { offsets: [i32; 2] },
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:2857-2862
// `hsp_num_max` is `INT4_MAX` for BLASTN (`BlastHspNumMax`), so every HSP is kept.
fn merge_prelim_hit_lists(
    combined: &mut Vec<PrelimHit>,
    mut incoming: Vec<PrelimHit>,
    split: HspListSplit,
    chunk_overlap_size: usize,
    allow_gap: bool,
) -> std::result::Result<Vec<PrelimHit>, crate::core::blast_hits::ChunkMergeUndefined> {
    if incoming.is_empty() {
        return Ok(incoming);
    }
    if combined.is_empty() {
        combined.append(&mut incoming);
        return Ok(incoming);
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:2890-2945
    // The swaps put the HSPs of the overlap strip first, in order, and reorder the others;
    // the stable sort by score below keeps that order for equal HSPs.
    let overlap = chunk_overlap_size as i64;
    let in_strip = |hsp: &PrelimHit, combined_side: bool| match split {
        HspListSplit::Subject { offset } => {
            if combined_side {
                hsp.prelim_se > offset
            } else {
                starts_in_overlap(hsp, offset, chunk_overlap_size)
            }
        }
        HspListSplit::Query { offsets } => {
            let split_offset = offsets[(hsp.context_idx % 2) as usize] as i64;
            if split_offset < 0 {
                return false;
            }
            let ends_after = hsp.prelim_qe as i64 > split_offset;
            let starts_before = (hsp.prelim_qs as i64) < split_offset + overlap;
            if (hsp.query_frame >= 0) == combined_side {
                ends_after
            } else {
                starts_before
            }
        }
    };
    let hspcnt1 = strip_to_front(combined, |hsp| in_strip(hsp, true));
    let hspcnt2 = strip_to_front(&mut incoming, |hsp| in_strip(hsp, false));

    if hspcnt1 > 0 && hspcnt2 > 0 {
        let mut deleted = vec![false; incoming.len()];
        for index1 in 0..hspcnt1 {
            let hsp1_context = combined[index1].context_idx;
            for index2 in 0..hspcnt2 {
                if deleted[index2] || incoming[index2].context_idx != hsp1_context {
                    continue;
                }
                // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:2982-2990
                // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:1465-1477
                // `hsp1` may already have been expanded by an earlier merge in this
                // inner loop, so recompute its diagonals every iteration.
                // NCBI's `Int4` query offsets (`PrelimHit::prelim_qs`, `prelim_qe`).
                let end_diag = |hsp: &PrelimHit| hsp.prelim_qe as i64 - hsp.prelim_se as i64;
                let start_diag = |hsp: &PrelimHit| hsp.prelim_qs as i64 - hsp.prelim_ss as i64;
                let hsp1_first = matches!(split, HspListSplit::Subject { .. })
                    || combined[index1].query_frame >= 0;
                let (end, start) = if hsp1_first {
                    (end_diag(&combined[index1]), start_diag(&incoming[index2]))
                } else {
                    (end_diag(&incoming[index2]), start_diag(&combined[index1]))
                };
                // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:2991-2995
                if (end - start).abs() < OVERLAP_DIAG_CLOSE as i64
                    && crate::core::blast_hits::merge_two_chunk_hsps(
                        &mut combined[index1],
                        &incoming[index2],
                        allow_gap,
                    )?
                {
                    deleted[index2] = true;
                }
            }
        }

        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:3000-3001
        let mut delete_idx = 0usize;
        incoming.retain(|_| {
            let keep = !deleted[delete_idx];
            delete_idx += 1;
            keep
        });
    }

    Ok(combine_prelim_hits_by_score(combined, incoming))
}

/// NCBI's `s_BlastHSPListsCombineByScore` when every HSP is kept (`hsp_num_max` is
/// `INT4_MAX`): the HSPs of the second list follow those of the first, then the list is sorted
/// by score, also when the merge left nothing of the second list: its swaps and the scores
/// it raised have changed the order of the first.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:2757-2766
fn combine_prelim_hits_by_score(
    combined: &mut Vec<PrelimHit>,
    mut incoming: Vec<PrelimHit>,
) -> Vec<PrelimHit> {
    combined.append(&mut incoming);
    sort_prelim_hits_by_score(combined);
    incoming
}

/// NCBI's `Blast_HSPListAppend`: an empty second list changes nothing.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:2809-2855
fn append_prelim_hit_list(
    combined: &mut Vec<PrelimHit>,
    mut incoming: Vec<PrelimHit>,
) -> Vec<PrelimHit> {
    if incoming.is_empty() {
        return incoming;
    }
    if combined.is_empty() {
        combined.append(&mut incoming);
        return incoming;
    }
    combine_prelim_hits_by_score(combined, incoming)
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:1414-1435
fn evalue_compare_prelim_hits(a: &PrelimHit, b: &PrelimHit) -> std::cmp::Ordering {
    evalue_comp(a.prelim_evalue, b.prelim_evalue).then_with(|| score_compare_prelim_hits(a, b))
}

/// A subject's preliminary HSPs of one query: NCBI's `BlastHSPList` in the HSP stream of the
/// preliminary stage, kept in the query's hit list of `prelim_hitlist_size` subjects.
struct PrelimHspList {
    oid: u32,
    hsps: Vec<PrelimHit>,
    best_evalue: f64,
}

impl HitListEntry for PrelimHspList {
    fn oid(&self) -> u32 {
        self.oid
    }

    fn hsp_count(&self) -> usize {
        self.hsps.len()
    }

    fn best_evalue(&self) -> f64 {
        self.best_evalue
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:1740-1748
    fn update_best_evalue(&mut self) {
        self.best_evalue =
            crate::common::best_evalue(self.hsps.iter().map(|hsp| hsp.prelim_evalue));
    }

    fn first_score(&self) -> Option<i32> {
        self.hsps.first().map(|hsp| hsp.prelim_score)
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:1442-1455
    fn sort_by_evalue(&mut self) {
        let sorted = self.hsps.windows(2).all(|pair| {
            evalue_compare_prelim_hits(&pair[0], &pair[1]) != std::cmp::Ordering::Greater
        });
        if !sorted {
            qsort_prelim_hits_by(&mut self.hsps, evalue_compare_prelim_hits);
        }
    }
}

/// The hit lists of the preliminary stage, one per query.
type PrelimHitLists = Vec<Option<HitList<PrelimHspList>>>;

/// NCBI's HSP collector of the preliminary stage: each subject's HSPs (in subject order) are
/// split into one list per query, in their order, and saved in the query's hit list, which
/// holds at most `prelim_hitlist_size` subjects (`Blast_HitListUpdate` drops the list with
/// the worst preliminary e-value).
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/hspfilter_collector.c:105-153
#[cfg(test)]
fn collect_prelim_hit_lists(
    subject_hits: Vec<Vec<PrelimHit>>,
    num_queries: usize,
    prelim_hitlist_size: usize,
) -> PrelimHitLists {
    let mut collector = PrelimHitCollector::new(num_queries, prelim_hitlist_size);
    for (oid, hits) in subject_hits.into_iter().enumerate() {
        collector.add(oid, hits);
    }
    collector.hit_lists
}

/// EXPERIMENT (LOSAT_X_BNSTREAM, a strict-set switch: on unless it is `0`)
/// : with two or more threads, the subjects of a
/// query batch are claimed by the threads in OID order and their results go to the hit lists in
/// OID order while the threads search the next subjects (`x_bnstream::search_in_order`); a
/// thread claims a subject only while it is fewer than `X_BNSTREAM_SUBJECTS_PER_THREAD`
/// subjects per thread past the last one handed over, so that the HSPs of that window are held
/// at a time instead of those of every subject. The hit lists are the same.
// No NCBI counterpart: reads the switch once; it does not change any value NCBI computes.
fn x_bnstream() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| crate::utils::xswitch::on("LOSAT_X_BNSTREAM"))
}

/// No NCBI counterpart: the subjects per thread of the window of `LOSAT_X_BNSTREAM`.
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
const X_BNSTREAM_SUBJECTS_PER_THREAD: usize = 64;

/// EXPERIMENT (LOSAT_X_BNHITGROUP, a strict-set switch: on unless it is `0`): a subject's HSPs
/// go to lists kept by the collector and only the queries of those HSPs are visited, instead of a
/// new list per query of the batch, each visited: that cost a 24-byte cell and a visit per query
/// for every subject with an HSP, on the thread that takes the subjects in OID order (reads 1e6 x
/// 16S, 33,000 queries per batch x 28,036 subjects: 53 % of the cycles at 8 threads). The final
/// hit lists likewise (`update_hitlists_with_subject_hits`, `x_update_grouped`): a subject's
/// final HSPs in one list of every query made a count and a list per query of the batch, each
/// visited, on the thread that adds the subjects (the same reads at 16 threads: 36,577 listed
/// subjects, est. 41 % of the wall from a profile). The hit lists are the same. Both split a
/// subject's hits by query with the batch's `XQuerySlots`.
// No NCBI counterpart: reads the switch once; it does not change any value NCBI computes. NCBI's
// preliminary collector visits every query of the batch per subject (hspfilter_collector.c:105-153);
// AGENTS.md rule 9 allows less work. NCBI's traceback puts a subject's final lists into the hit
// lists one list at a time, a list per query of the subject (blast_traceback.c:1632-1708), as
// the grouped form of the final hit lists does.
fn x_bnhitgroup() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| crate::utils::xswitch::on("LOSAT_X_BNHITGROUP"))
}

/// EXPERIMENT (LOSAT_X_BNHITGROUP): a batch's scratch that splits a subject's hits by query
/// (`split`), so that only the queries of those hits are visited: the collector's
/// (`PrelimHitCollector::x_add_grouped`) and the final hit lists' (`x_update_grouped`), kept for
/// the subjects of one batch.
struct XQuerySlots<T> {
    /// One empty list per query of the batch from the first subject with hits (a slot gives its
    /// list away, so each subject starts it empty).
    slots: Vec<Vec<T>>,
    /// The hits of each query in the subject being split (0 between calls).
    counts: Vec<usize>,
    /// The queries of the subject being split, in the order of their first hit (empty between
    /// calls).
    touched: Vec<u32>,
}

impl<T> Default for XQuerySlots<T> {
    fn default() -> Self {
        Self {
            slots: Vec::new(),
            counts: Vec::new(),
            touched: Vec::new(),
        }
    }
}

impl<T> XQuerySlots<T> {
    /// A subject's `hits` split by their query (`query_of`): `each(query, hits)` once for each
    /// query of the hits below `num_queries`, in the order of the query's first hit, with the
    /// query's hits in their order in a list made at their count; the hits of a query past the
    /// batch are dropped. The cost follows the hits (h) and their queries (t), O(h + t), not
    /// the batch's queries. A query's list does not depend on the order the queries are visited
    /// in, so the callers' lists are those of a list per query of the batch, visited in order.
    // No NCBI counterpart: the queries' lists are made at their sizes, so that no hit is copied as
    // a list grows (a slot gives its list away, so each subject starts it empty).
    #[inline]
    fn split(
        &mut self,
        num_queries: usize,
        hits: Vec<T>,
        query_of: impl Fn(&T) -> u32,
        mut each: impl FnMut(usize, Vec<T>),
    ) {
        if self.slots.len() < num_queries {
            self.slots.resize_with(num_queries, Vec::new);
            self.counts.resize(num_queries, 0);
        }
        let (slots, counts) = (
            &mut self.slots[..num_queries],
            &mut self.counts[..num_queries],
        );
        let touched = &mut self.touched;
        for hit in &hits {
            if let Some(count) = counts.get_mut(query_of(hit) as usize) {
                *count += 1;
            }
        }
        // One test per hit, whether its query's list has room: it has none only at the query's
        // first hit (the slot has no buffer then, and one of the query's count after it).
        let mut hits = hits.into_iter();
        while let Some(query) = hits.as_slice().first().map(&query_of) {
            let Some(slot) = slots.get_mut(query as usize) else {
                hits.next();
                continue;
            };
            if slot.len() < slot.capacity() {
                if let Some(hit) = hits.next() {
                    slot.push(hit);
                }
            } else {
                let mut list = Vec::with_capacity(std::mem::take(&mut counts[query as usize]));
                if let Some(hit) = hits.next() {
                    list.push(hit);
                }
                *slot = list;
                touched.push(query);
            }
        }
        // The subject's emptied list is freed before the lists go to the hit lists.
        drop(hits);
        for &query in touched.iter() {
            each(query as usize, std::mem::take(&mut slots[query as usize]));
        }
        touched.clear();
    }
}

/// The preliminary hit lists of a batch filled one subject at a time, in OID order
/// (`collect_prelim_hit_lists`), so that only the HSP lists the hit lists keep stay in memory
/// instead of those of every subject.
struct PrelimHitCollector {
    hit_lists: PrelimHitLists,
    prelim_hitlist_size: usize,
    /// LOSAT_X_BNHITGROUP: the batch's lists of a subject's HSPs by query.
    x_slots: XQuerySlots<PrelimHit>,
}

impl PrelimHitCollector {
    fn new(num_queries: usize, prelim_hitlist_size: usize) -> Self {
        let mut hit_lists: PrelimHitLists = Vec::with_capacity(num_queries);
        hit_lists.resize_with(num_queries, || None);
        Self {
            hit_lists,
            prelim_hitlist_size,
            x_slots: XQuerySlots::default(),
        }
    }

    /// The HSPs of subject `oid`; the subjects must come in OID order.
    fn add(&mut self, oid: usize, hits: Vec<PrelimHit>) {
        if hits.is_empty() {
            return;
        }
        if x_bnhitgroup() {
            self.x_add_grouped(oid, hits);
        } else {
            self.add_per_query(oid, hits);
        }
    }

    /// `LOSAT_X_BNHITGROUP=0`: a list per query of the batch, as NCBI's `hsp_list_array`.
    fn add_per_query(&mut self, oid: usize, hits: Vec<PrelimHit>) {
        let mut per_query: Vec<Vec<PrelimHit>> = vec![Vec::new(); self.hit_lists.len()];
        for hit in hits {
            per_query[hit.query_idx as usize].push(hit);
        }
        for (query, hsps) in per_query.into_iter().enumerate() {
            if !hsps.is_empty() {
                Self::update(
                    &mut self.hit_lists[query],
                    self.prelim_hitlist_size,
                    oid,
                    hsps,
                );
            }
        }
    }

    /// EXPERIMENT (LOSAT_X_BNHITGROUP): the same lists, made in the collector's slots
    /// (`XQuerySlots::split`): only the queries of the subject's HSPs are visited. A query's hit
    /// list does not read another's, so that the queries may come in the order of their first
    /// HSPs; the HSPs of a query keep their order. A slot gives its list away, so each subject's
    /// list is a new one, made at its count (`add_per_query`'s grow by push).
    fn x_add_grouped(&mut self, oid: usize, hits: Vec<PrelimHit>) {
        let Self {
            hit_lists,
            prelim_hitlist_size,
            x_slots,
        } = self;
        x_slots.split(
            hit_lists.len(),
            hits,
            |hit| hit.query_idx,
            |query, hsps| Self::update(&mut hit_lists[query], *prelim_hitlist_size, oid, hsps),
        );
    }

    /// A query's HSPs of subject `oid` into the query's hit list.
    fn update(
        hit_list: &mut Option<HitList<PrelimHspList>>,
        prelim_hitlist_size: usize,
        oid: usize,
        hsps: Vec<PrelimHit>,
    ) {
        hit_list
            .get_or_insert_with(|| HitList::new(prelim_hitlist_size))
            .update(PrelimHspList {
                oid: oid as u32,
                hsps,
                best_evalue: 0.0,
            });
    }
}

/// The preliminary HSPs that the traceback reads: the subjects of a subject set with a kept HSP,
/// ascending, each with the kept lists of the queries, a query after another. NCBI's `BlastHSPStreamClose` sorts the kept lists by
/// subject, and the traceback reads each subject's lists (`BlastHSPStreamBatchRead`); the
/// traceback of one query's list does not depend on the lists of the other queries.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hspstream.c:196-203
fn prelim_hits_by_subject(
    hit_lists: PrelimHitLists,
    num_subjects: usize,
) -> Vec<(u32, Vec<PrelimHit>)> {
    // No NCBI counterpart: each subject's list is made at its size, so that it is not copied as it
    // grows (with one subject, every kept HSP of the batch was copied again at each doubling).
    let mut sizes = vec![0usize; num_subjects];
    for list in hit_lists
        .iter()
        .flatten()
        .flat_map(|hit_list| &hit_list.hsplist_array)
    {
        sizes[list.oid as usize] += list.hsps.len();
    }
    let mut by_subject: Vec<Vec<PrelimHit>> = sizes.into_iter().map(Vec::with_capacity).collect();
    for hit_list in hit_lists.into_iter().flatten() {
        for list in hit_list.hsplist_array {
            by_subject[list.oid as usize].extend(list.hsps);
        }
    }
    // (NCBI's stream holds lists of kept HSPs only: a subject without one is not in it)
    (0u32..)
        .zip(by_subject)
        .filter(|(_, kept)| !kept.is_empty())
        .collect()
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hspstream.c:196-203
/// `prelim_hits_by_subject` for a database: the ordinal ids of the kept lists, ascending,
/// each with its kept HSPs in the same order (the lists of the queries, a query after
/// another), so that the traceback reads only these sequences
/// (`database::traceback_listed`).
fn listed_prelim_hits(hit_lists: PrelimHitLists) -> Vec<(u32, Vec<PrelimHit>)> {
    let mut by_subject: std::collections::BTreeMap<u32, Vec<PrelimHit>> =
        std::collections::BTreeMap::new();
    for hit_list in hit_lists.into_iter().flatten() {
        for list in hit_list.hsplist_array {
            by_subject.entry(list.oid).or_default().extend(list.hsps);
        }
    }
    by_subject.into_iter().collect()
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:488-491
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_extend.c:84-105
struct SubjectScratch {
    // NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_hits.h:125-148
    hits: Vec<BlastnHsp>,
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:4012-4077
    prelim_hits: Vec<PrelimHit>,
    ungapped_hits: Vec<UngappedHit>,
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:356-357
    greedy_align_scratch: GreedyAlignScratch,
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_traceback.c:509-512
    // No NCBI counterpart: the scratch of the speculative traceback batches, one pair per thread
    // of the pool, kept with the rest of this scratch so that each subject's traceback reuses it
    // instead of making it again. Reuse only.
    x_spec_scratch: Vec<(GapAlignScratch, GreedyAlignScratch)>,
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:184-198
    seq_ranges_scratch: Vec<(i32, i32)>,
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/seqsrc_seqdb.cpp:318-321,399-405
    // The buffers of a database search with `-db_soft_mask` or `-db_hard_mask` (decision D4 of
    // M4a-2): the masks of the block of the database sequence being searched (read once for all
    // the block's sequences, review 1 F3 of M4a-2a), its soft ranges (the complement of its masks;
    // with `-db_hard_mask` its one full range, NCBI's `&(backup->full_range)`) and its hard ranges
    // (the complement, `-db_hard_mask` only, with the state of its chunks: `HardSplitState`, whose
    // ranges are empty outside a hard-masked sequence's preliminary search; M4a-2b), kept from one
    // sequence to the next as NCBI keeps one `TSequenceRanges` per thread. Empty, and never
    // touched, without the options.
    db_masks: crate::seqdb::MaskBlock,
    db_soft_ranges: Vec<(i32, i32)>,
    db_hard_split: HardSplitState,
    // No NCBI counterpart (NCBI's threads take whole subjects): the buffer of the batches of a
    // subject's chunks that a pool of two threads or more takes (`collect_subject_prelim`), kept from
    // one subject to the next. Reuse only.
    #[cfg(all(
        feature = "parallel",
        any(not(target_arch = "wasm32"), feature = "wasm-threads")
    ))]
    chunk_batch: Vec<SubjectChunk>,
    // NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_extend.h:77-95
    hit_level_array: Vec<DiagStruct>,
    hit_len_array: Vec<u8>,
    // NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_extend.h:97-106
    diag_hash: DiagHashTable,
    // EXPERIMENT (LOSAT_X_PAIRPARFOLD, `x_pair_seed_part.rs`): the allocations of the partition
    // tables and buffers of the partitioned fold of the strips paths. A partitioned stage on the
    // chains copies `diag_hash` into the partition tables, so no table content carries over from
    // one stage to the next; with LOSAT_X_DCLATEST the stages on the maps copy no table, and the
    // partitions' maps (`PartState::latest`) carry their entries from stage to stage, dead at the
    // next stage's start (`DiagLatest::begin`).
    // Empty with the switch off or a batch's `x_pair_seed::PartPool`. No NCBI counterpart.
    x_pair_fold: x_pair_seed::PartScratch,
    // EXPERIMENT (LOSAT_X_DCLATEST, `x_dc_latest.rs`): this thread's map of the latest inserts, for
    // the stages it folds alone; its entries are carried as the partitions' maps carry theirs.
    // No NCBI counterpart.
    x_dc_latest: x_pair_seed::DiagLatest,
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_extend.c:159-176
    diag_table_offset: i32,
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_extend.c:109-157
    // The diagonal table of a window below 0 (`neg_window.rs`), made by the first chunk that
    // needs it and kept from chunk to chunk. `None` for every other search.
    neg: Option<neg_window::NegTable>,
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/lookup_wrap.c:255-288
    offset_pairs: Vec<OffsetPair>,
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_itree.c:146-170
    // The interval tree of the subject's preliminary gapped stage and of its traceback, kept with
    // this scratch and given each subject's ranges with `reset_with_bounds` (the same state as a
    // new tree) instead of being made again for every subject. Reuse only.
    x_tree: BlastIntervalTree,
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:488-491
impl SubjectScratch {
    fn new(offset_array_size: usize, window_size: usize) -> Self {
        Self {
            hits: Vec::new(),
            // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:4012-4077
            prelim_hits: Vec::new(),
            ungapped_hits: Vec::new(),
            // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:356-357
            greedy_align_scratch: GreedyAlignScratch::new(),
            x_spec_scratch: Vec::new(),
            // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:184-198
            seq_ranges_scratch: Vec::new(),
            db_masks: crate::seqdb::MaskBlock::default(),
            db_soft_ranges: Vec::new(),
            db_hard_split: HardSplitState::default(),
            #[cfg(all(
                feature = "parallel",
                any(not(target_arch = "wasm32"), feature = "wasm-threads")
            ))]
            chunk_batch: Vec::new(),
            hit_level_array: Vec::new(),
            hit_len_array: Vec::new(),
            diag_hash: DiagHashTable::new(window_size as i32),
            // No NCBI counterpart: empty until a partitioned stage runs (LOSAT_X_PAIRPARFOLD).
            x_pair_fold: x_pair_seed::PartScratch::default(),
            x_dc_latest: x_pair_seed::DiagLatest::default(),
            diag_table_offset: window_size as i32,
            neg: None,
            // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:991-1041
            // NCBI reference (598d8ae6): c++/src/algo/blast/core/lookup_wrap.c:255-288
            offset_pairs: vec![
                OffsetPair {
                    q_off: 0,
                    s_off: 0,
                    s_range: 0,
                };
                offset_array_size
            ],
            // No NCBI counterpart: every user sets the subject's ranges first (`reset_with_bounds`).
            x_tree: BlastIntervalTree::new(0, 1, 0, 1),
        }
    }
}

#[derive(Clone)]
struct QueryContext {
    query_idx: u32,
    frame: i32,
    query_offset: i32,
    /// The context's letter count. The letters are held once, in BLASTNA, in the query buffer.
    len: usize,
    masks: Vec<MaskedInterval>,
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:2424-2429
/// NCBI's query of context `ctx` (`query_tmp`, `ContextQuery`) in the concatenated query
/// `concat`, NCBI's `query->sequence` without its first sentinel (`encoded_query_concat_blastna`
/// or the same letters without masks).
#[inline(always)]
fn context_query<'a>(concat: &'a [u8], ctx: &QueryContext) -> ContextQuery<'a> {
    ContextQuery {
        buf: concat,
        start: ctx.query_offset.max(0) as usize,
        len: ctx.len as i32,
    }
}

/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_traceback.c:503-512
/// The result of the traceback call of NCBI, of the dynamic-programming kind or the greedy
/// kind, computed before the ordered loop reaches the HSP.
///
/// No NCBI counterpart: a traceback computed ahead of the ordered
/// loop, by the dynamic-programming kernel or by the greedy one.
#[derive(PartialEq)]
enum XSpecTraceback<D, G> {
    Dp(D),
    Greedy(G),
    /// The call met a fence (`x_fence`), so it has no value. The ordered loop marks the sequence
    /// when it takes this one; for an HSP that it finds contained it does not, as NCBI makes no
    /// call then and meets no fence.
    Fenced,
}

/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:356-357
/// The working memory of one gapped alignment call (the `gap_align` of NCBI, and the greedy aligner's
/// auxiliary memory), borrowed from the caller or from a helper.
///
/// No NCBI counterpart: the scratch memory one gapped alignment may use.
struct XAheadScratch<'a> {
    gap: &'a mut GapAlignScratch,
    greedy: &'a mut GreedyAlignScratch,
}

#[path = "x_ctx_o1.rs"]
mod x_ctx_o1;

struct QueryContextIndex {
    offsets: Vec<usize>,
    min_length: usize,
    max_length: usize,
    // Direct mapping from query offset to context index for fast lookup.
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_query_info.c:219-243 (BSearchContextInfo)
    direct_map: Vec<u32>,
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_query_info.c:219-243
    // NCBI finds the context of a query offset by this binary search over the `query_offset` of the
    // contexts. `direct_map` is a table of its answer for every offset. The runs below hold the same
    // answer as intervals: for an offset inside the sequence of context `c` it is `c`, else 0.
    // No NCBI counterpart: what `direct_map` holds, as the list of
    // its non-zero runs `(start, end, context)` sorted by `start`, plus the
    // length it would have. Four bytes per query base become a few words.
    x_ranges: Vec<(usize, usize, u32)>,
    x_total_len: usize,
    // LOSAT_X_CTXO1 (graduated 2026-10-27, always on): what `direct_map` holds, in constant time
    // from the layout of the contexts (`x_ctx_o1.rs`). When it is built it answers the offsets the table covers, the runs
    // only those of its crowded blocks, and the table is not built.
    x_o1: Option<x_ctx_o1::CtxO1>,
}

impl QueryContextIndex {
    fn new(contexts: &[QueryContext], one_strand: bool) -> Self {
        let offsets: Vec<usize> = contexts
            .iter()
            .map(|ctx| ctx.query_offset.max(0) as usize)
            .collect();
        // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_setup_cxx.cpp:229-243
        // With one strand searched `min_length` is 0, so `bsearch_context_info` searches all
        // contexts (the bounds of the other case assume every context has a length).
        let min_length = if one_strand {
            0
        } else {
            contexts
                .iter()
                .map(|ctx| ctx.len)
                .filter(|&len| len > 0)
                .min()
                .unwrap_or(0)
        };
        let max_length = contexts.iter().map(|ctx| ctx.len).max().unwrap_or(0);
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_query_info.c:219-243 (BSearchContextInfo)
        let total_len = contexts
            .iter()
            .map(|ctx| ctx.query_offset.max(0) as usize + ctx.len)
            .max()
            .unwrap_or(0);
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_query_info.c:225-227,235-241
        // Builds the runs (start, end, context) from the same context offsets and lengths the table is
        // filled from. If two sequences would overlap, the table's "later context wins" rule would not be
        // a list of disjoint runs, so the runs are dropped and the table is used.
        // No NCBI counterpart: the runs the loop below would fill.
        // Later contexts overwrite earlier ones in `direct_map`, so the list
        // only stands in for it when no two runs overlap; context 0 needs no
        // run because the map starts out as zeros.
        // `x_mode` 1: the runs answer and the table is not built; 0: the table answers (overlapping
        // runs).
        let mut x_mode = 1u8;
        // LOSAT_X_CTXO1 (graduated 2026-10-27, always on): the constant-time form, where the layout
        // allows it (`build` answers `None` otherwise: a rule of the layout and not a switch). It
        // takes the place of the runs (kept only for the offsets of its crowded blocks) and of the
        // table.
        let x_o1 = x_ctx_o1::CtxO1::build(contexts, total_len);
        // the runs answer what the form leaves (offsets in a crowded block of `x_ctx_o1.rs`)
        let x_o1_alone = x_o1.as_ref().is_some_and(|o1| !o1.needs_runs());
        let mut x_ranges: Vec<(usize, usize, u32)> = Vec::new();
        if x_mode != 0 && !x_o1_alone {
            for (idx, ctx) in contexts.iter().enumerate() {
                let start = ctx.query_offset.max(0) as usize;
                let end = start.saturating_add(ctx.len);
                if start < end && end <= total_len && idx != 0 {
                    x_ranges.push((start, end, idx as u32));
                }
            }
            let mut all: Vec<(usize, usize)> = contexts
                .iter()
                .map(|ctx| {
                    let start = ctx.query_offset.max(0) as usize;
                    (start, start.saturating_add(ctx.len))
                })
                .filter(|&(start, end)| start < end && end <= total_len)
                .collect();
            all.sort_unstable();
            if all.windows(2).any(|w| w[0].1 > w[1].0) {
                x_mode = 0;
                x_ranges.clear();
            }
            x_ranges.sort_unstable();
        }
        let mut direct_map = Vec::new();
        if x_mode != 1 {
            direct_map = vec![0u32; total_len];
            for (idx, ctx) in contexts.iter().enumerate() {
                let start = ctx.query_offset.max(0) as usize;
                let end = start.saturating_add(ctx.len);
                if start < end && end <= direct_map.len() {
                    direct_map[start..end].fill(idx as u32);
                }
            }
        }
        Self {
            offsets,
            min_length,
            max_length,
            direct_map,
            x_ranges,
            x_total_len: if x_mode == 0 || x_o1_alone {
                0
            } else {
                total_len
            },
            x_o1,
        }
    }

    /// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_query_info.c:235-242
    /// The context of offset `n` from the runs: the last run that starts at or before `n`, if `n` is
    /// inside it. This is the value the table holds at `n`.
    ///
    /// `direct_map[n]` for `n < x_total_len`, from the runs.
    #[inline]
    fn x_direct(&self, n: usize) -> usize {
        // the last run that starts at or before `n`
        let after = self.x_ranges.partition_point(|&(start, _, _)| start <= n);
        if after == 0 {
            return 0;
        }
        let (_, end, context) = self.x_ranges[after - 1];
        if n < end {
            context as usize
        } else {
            0
        }
    }

    /// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_query_info.c:219
    /// The context of query offset `n`. LOSAT_X_CTXO1 (graduated 2026-10-27): the constant-time form answers
    /// here, inlined into the seed loops; any other form is the out-of-line `x_context_for_offset_ref`.
    #[inline(always)]
    fn context_for_offset(&self, n: usize) -> usize {
        if let Some(o1) = &self.x_o1 {
            if let Some(context) = o1.get(n) {
                return context;
            }
        }
        self.x_context_for_offset_ref(n)
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_query_info.c:219-243 (BSearchContextInfo)
    // The forms besides the constant-time one (LOSAT_X_CTXO1), out of line as `context_for_offset` was.
    #[inline(never)]
    fn x_context_for_offset_ref(&self, n: usize) -> usize {
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_query_info.c:219-243
        // The code after this block (the table, then `bsearch_context_info`) ports `BSearchContextInfo`.
        // With the runs the same context is found without the table.
        if n < self.x_total_len {
            return self.x_direct(n);
        }
        if n < self.direct_map.len() {
            return self.direct_map[n] as usize;
        }
        bsearch_context_info(n, self)
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_query_info.c:219-242
fn bsearch_context_info(n: usize, index: &QueryContextIndex) -> usize {
    let size = index.offsets.len();
    if size == 0 {
        return 0;
    }
    let mut b = 0usize;
    let mut e = size;
    if index.min_length > 0 && index.max_length > 0 {
        b = (n / (index.max_length + 1)).min(size - 1);
        e = (n / (index.min_length + 1) + 1).min(size);
    }
    while b + 1 < e {
        let m = (b + e) / 2;
        if index.offsets[m] > n {
            e = m;
        } else {
            b = m;
        }
    }
    b
}

/// The query length that picks the diagonal container (hash above 8000 letters, array
/// otherwise): NCBI's `query_offset + query_length` of the LAST context. With `-strand plus`
/// the last context is the empty minus context of the last query, one past the end of the plus
/// context, so this is the searched block's length + 1; when the last context has letters it
/// is the searched block's length (`query_concat_length`).
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_parameters.c:225-229
fn diag_container_query_length(query_contexts: &[QueryContext]) -> usize {
    query_contexts
        .last()
        .map_or(0, |last| last.query_offset.max(0) as usize + last.len)
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_setup_cxx.cpp:500-603
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_encoding.c:120-121
/// The query buffer with its sentinels (`query_concat_length + 2` bytes), every context
/// written straight into it in BLASTNA: for query `q` with context offsets
/// `context_offsets[2 * q]` (plus) and `context_offsets[2 * q + 1]` (minus), the plus
/// context is the BLASTNA code of the letters and the minus context that of their reverse
/// complement. The searched block (`query_concat_length` bytes) is `[1..n + 1]` of it
/// (LOSAT's memory: no second copy of the block, no IUPAC copy of either strand). The buffer is
/// `with_sentinels`, the one that the batch loop keeps (`x_query_sentinels`).
fn fill_query_blastna_buffer<L: QueryLetters + ?Sized>(
    query_letters: &L,
    context_offsets: &[i32],
    query_concat_length: usize,
    with_sentinels: &mut Vec<u8>,
) {
    debug_assert_eq!(2 * query_letters.count(), context_offsets.len());

    x_query_sentinels(with_sentinels, query_concat_length + 2);

    for (q, offsets) in context_offsets.chunks_exact(2).enumerate() {
        query_letters.read(q, |letters| {
            let length = letters.len();
            // A context that is empty or does not end inside the block stays sentinels.
            // (Twin: `place` and the two encoder calls below are copied in x_query_prep_par.rs
            // (LOSAT_X_QPREPPAR) and, with the strand switches, in
            // `fill_strand_query_blastna_buffer`; change them there too.)
            let place = |offset: i32| -> Option<std::ops::Range<usize>> {
                let start = offset.max(0) as usize;
                let end = start.saturating_add(length);
                (start < end && end <= query_concat_length).then(|| start + 1..end + 1)
            };
            if let Some(range) = place(offsets[0]) {
                encode_iupac_to_blastna_into(letters, &mut with_sentinels[range]);
            }
            if let Some(range) = place(offsets[1]) {
                encode_reverse_complement_blastna_into(letters, &mut with_sentinels[range]);
            }
        });
    }
}

/// `fill_query_blastna_buffer` into a buffer of its own (the tests).
#[cfg(test)]
fn build_query_blastna_buffer<L: QueryLetters + ?Sized>(
    query_letters: &L,
    context_offsets: &[i32],
    query_concat_length: usize,
) -> Vec<u8> {
    let mut with_sentinels = Vec::new();
    fill_query_blastna_buffer(
        query_letters,
        context_offsets,
        query_concat_length,
        &mut with_sentinels,
    );
    with_sentinels
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_setup_cxx.cpp:500-603
/// `buffer` as `length` sentinels: the query buffer of a batch before its contexts are written.
/// NCBI allocates the buffer of each batch; LOSAT's batch loop keeps one buffer from batch to
/// batch and each batch writes all of it again (LOSAT's memory). A buffer freed by each batch
/// leaves a hole of its size under the blocks allocated after it, and glibc raises its mmap
/// threshold to the size of the freed buffer: the next batch's buffer, a few KiB larger, did not
/// fit the hole once small blocks had split it, was mapped on its own, and the 8.5 MiB hole stayed
/// resident (31,168 cDNAs x 3 Mb, dc-megablast `-db`, 1 thread: +9.5 MiB in half the runs, set off
/// by the length of the output file's name). The kept buffer has the capacity of
/// `x_mapped_capacity`, so from 1 MiB glibc maps it and its free leaves the threshold as it is.
/// A batch writes all of its bytes again while the kept buffer is long enough and no longer than
/// the larger of the batch's own capacity and that of 1 MiB (glibc's 32 MiB ceiling and a page;
/// 1 MiB elsewhere), and otherwise takes a new block: a batch below 1 MiB writes the mapped
/// buffer of a longer batch again, while a batch shorter than one past the ceiling does not keep
/// that batch's buffer. So the kept pages beyond a batch's length are at most 32 MiB, and pages
/// fault once, when a batch first reaches them. (Taking a new block for each batch below 1 MiB
/// mapped the buffer again for each longer batch after it: the cDNAs above, 16 threads: 18 maps of
/// 32 MiB instead of 1, +40,000 minor faults, +5 % wall.) Bytes past the batch's length are not
/// read.
fn x_query_sentinels(buffer: &mut Vec<u8>, length: usize) {
    use crate::utils::x_mapped::{x_mapped_capacity, X_MAPPED_FROM};
    let capacity = x_mapped_capacity(length, 1);
    if buffer.capacity() < length
        || buffer.capacity() > capacity.max(x_mapped_capacity(X_MAPPED_FROM, 1))
    {
        // The old contents are not kept: the old block is freed first, then a new one, not a copy.
        drop(std::mem::take(buffer));
        *buffer = Vec::with_capacity(capacity);
    } else {
        buffer.clear();
    }
    buffer.resize(length, NUCL_SENTINEL);
}

/// `-soft_masking false`: writes the masks of the contexts into the searched BLASTNA copy of the
/// query (the buffer with its sentinels) and returns the copy without them, or `None` without
/// masks. Identities are counted on the returned letters, everything else reads the buffer,
/// where a masked letter is an N like one of the input: its word is not in the lookup table, the
/// extensions and the Karlin blocks read N, and the small table's compressed query reads it as
/// a base (`build_compressed_query`).
///
/// A context's own list of masks is cleared: of the lookup tables that keep `masked_locations`
/// for `s_TypeOfWord`, only the small one does so without `mask_at_hash`, and the seed loops take
/// that table's checks from `small_na_word`. `query_context_masks` (the lookup table's words)
/// stays.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_filter.c:1369-1405
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_nalookup.c:407-411,1269-1272
#[cold]
#[inline(never)]
fn mask_query_letters(
    buffer: &mut [u8],
    contexts: &mut [QueryContext],
    context_masks: &[Vec<MaskedInterval>],
) -> Option<Vec<u8>> {
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_filter.c:38
    const BLASTNA_N: u8 = 14;
    if context_masks.iter().all(Vec::is_empty) {
        return None;
    }
    let nomask = buffer.to_vec();
    for (ctx, masks) in contexts.iter_mut().zip(context_masks) {
        let first = ctx.query_offset.max(0) as usize + 1;
        for mask in masks {
            buffer[first + mask.start..first + mask.end].fill(BLASTNA_N);
        }
        ctx.masks.clear();
    }
    Some(nomask)
}

/// The query buffer of a search of one strand (`-strand plus` or `minus`): as
/// `fill_query_blastna_buffer`, but a context is written only when its length is above 0,
/// with its own length (the strand that is not searched has a context of length 0 and takes no
/// room, so it must not be written over the next query).
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_setup_cxx.cpp:71-81
fn fill_strand_query_blastna_buffer<L: QueryLetters + ?Sized>(
    query_letters: &L,
    context_offsets: &[i32],
    query_concat_length: usize,
    strand: QueryStrand,
    with_sentinels: &mut Vec<u8>,
) {
    debug_assert_eq!(2 * query_letters.count(), context_offsets.len());
    let (plus_on, minus_on) = strand.searched();

    x_query_sentinels(with_sentinels, query_concat_length + 2);

    for (q, offsets) in context_offsets.chunks_exact(2).enumerate() {
        query_letters.read(q, |letters| {
            let place = |offset: i32, length: usize| -> Option<std::ops::Range<usize>> {
                let start = offset.max(0) as usize;
                let end = start.saturating_add(length);
                (start < end && end <= query_concat_length).then(|| start + 1..end + 1)
            };
            if plus_on {
                if let Some(range) = place(offsets[0], letters.len()) {
                    encode_iupac_to_blastna_into(letters, &mut with_sentinels[range]);
                }
            }
            if minus_on {
                if let Some(range) = place(offsets[1], letters.len()) {
                    encode_reverse_complement_blastna_into(letters, &mut with_sentinels[range]);
                }
            }
        });
    }
}

/// `fill_strand_query_blastna_buffer` into a buffer of its own (the tests).
#[cfg(test)]
fn build_strand_query_blastna_buffer<L: QueryLetters + ?Sized>(
    query_letters: &L,
    context_offsets: &[i32],
    query_concat_length: usize,
    strand: QueryStrand,
) -> Vec<u8> {
    let mut with_sentinels = Vec::new();
    fill_strand_query_blastna_buffer(
        query_letters,
        context_offsets,
        query_concat_length,
        strand,
        &mut with_sentinels,
    );
    with_sentinels
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/lookup_util.c:190-203
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_nalookup.c:402-406
fn compute_lookup_query_stats(
    contexts: &[QueryContext],
    context_masks: &[Vec<MaskedInterval>],
) -> (usize, usize) {
    debug_assert_eq!(contexts.len(), context_masks.len());
    let mut approx_entries = 0i64;
    let mut max_q_off = 0usize;

    // NCBI computes the lookup segments (BLAST_ComplementMaskLocations, which skips the
    // contexts marked invalid) before its ungapped blocks mark contexts invalid
    // (blast_setup.c:633-653), so every context of a query with letters counts.
    for (ctx, masks) in contexts.iter().zip(context_masks.iter()) {
        if ctx.len == 0 {
            continue;
        }
        let ctx_offset = ctx.query_offset.max(0) as usize;
        let ranges = build_unmasked_ranges(ctx.len, masks);
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_filter.c:1081-1115
        // A context masked from its first letter to its last gets the range
        // (end_offset + 1, end_offset): one entry less, and its end in `max_off`.
        if ranges.is_empty() {
            approx_entries -= 1;
            max_q_off = max_q_off.max(ctx_offset + ctx.len - 1);
            continue;
        }
        for (start, end) in ranges {
            // NCBI reference (598d8ae6): c++/src/algo/blast/core/lookup_util.c:190-203
            // NCBI's `right` is inclusive (the last unmasked letter), LOSAT's `end` is not.
            approx_entries += (end - start) as i64 - 1;
            max_q_off = max_q_off.max(ctx_offset + end - 1);
        }
    }

    // A negative estimate (every context masked) selects the smallest table, as 0 does.
    (approx_entries.max(0) as usize, max_q_off)
}

// NCBI reference (598d8ae6): c++/src/algo/blast/unit_tests/api/ntscan_unit_test.cpp:739-777
// NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:1647-1674
// The ranges of a soft-masked subject (bl2seq `-lcase_masking`) come from the inclusive
// (from, to) pairs of its lowercase masks.
// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_setup_cxx.cpp:700-707
// The pairs are stored from `_data[1]`, but `get_data` returns `_data`, which
// `SetupSubjects_OMF` passes as `size + 1` ranges.
// NCBI reference (598d8ae6): c++/include/objtools/blast/seqdb_reader/seqdb.hpp:280-282
// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_setup_cxx.cpp:819-826
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_util.c:211-213
// So range k is {`to` of mask k-1, `from` of mask k}: it starts at the last lowercase
// letter of the previous mask (a word may start there) and ends before the next mask.
fn build_subject_seq_ranges_from_masks(
    masks: &[MaskedInterval],
    subject_len: usize,
) -> Vec<(i32, i32)> {
    let mut ranges = Vec::with_capacity(masks.len() + 1);
    let mut left = 0i32;
    for mask in masks.iter().filter(|mask| mask.start < subject_len) {
        ranges.push((left, mask.start as i32));
        left = (mask.end.min(subject_len) - 1) as i32;
    }
    ranges.push((left, subject_len as i32));
    ranges
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:2049-2067
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_traceback.c:877-892
// NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_hits.h:153-166
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:493-555
struct BlastnTiming {
    scan_ns: std::sync::atomic::AtomicU64,
    scan_calls: std::sync::atomic::AtomicU64,
    ungapped_ns: std::sync::atomic::AtomicU64,
    ungapped_calls: std::sync::atomic::AtomicU64,
    gapped_ns: std::sync::atomic::AtomicU64,
    gapped_calls: std::sync::atomic::AtomicU64,
    traceback_ns: std::sync::atomic::AtomicU64,
    traceback_calls: std::sync::atomic::AtomicU64,
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_traceback.c:358-613
    traceback_sort_prelim_ns: std::sync::atomic::AtomicU64,
    traceback_tree_precheck_ns: std::sync::atomic::AtomicU64,
    traceback_start_offsets_ns: std::sync::atomic::AtomicU64,
    traceback_alignment_ns: std::sync::atomic::AtomicU64,
    traceback_alignment_dp_ns: std::sync::atomic::AtomicU64,
    traceback_alignment_greedy_ns: std::sync::atomic::AtomicU64,
    traceback_hsp_build_ns: std::sync::atomic::AtomicU64,
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_traceback.c:633-692
    purge_common_endpoint_pass1_ns: std::sync::atomic::AtomicU64,
    reevaluate_ambiguities_ns: std::sync::atomic::AtomicU64,
    identity_length_test_ns: std::sync::atomic::AtomicU64,
    purge_common_endpoint_pass2_ns: std::sync::atomic::AtomicU64,
    traceback_score_resort_ns: std::sync::atomic::AtomicU64,
    traceback_final_tree_contains_ns: std::sync::atomic::AtomicU64,
    traceback_final_tree_add_ns: std::sync::atomic::AtomicU64,
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_traceback.c:836-892
    traceback_postprocess_ns: std::sync::atomic::AtomicU64,
    traceback_prelim_hsps: std::sync::atomic::AtomicU64,
    traceback_tree_precheck_skipped_hsps: std::sync::atomic::AtomicU64,
    traceback_full_traceback_hsps: std::sync::atomic::AtomicU64,
    traceback_deleted_evalue_cutoff_hsps: std::sync::atomic::AtomicU64,
    traceback_deleted_reevaluation_hsps: std::sync::atomic::AtomicU64,
    traceback_deleted_identity_length_hsps: std::sync::atomic::AtomicU64,
    traceback_removed_endpoint_pass1_hsps: std::sync::atomic::AtomicU64,
    traceback_removed_endpoint_pass2_hsps: std::sync::atomic::AtomicU64,
    traceback_removed_final_tree_hsps: std::sync::atomic::AtomicU64,
    traceback_edit_script_lengths: std::sync::Mutex<Vec<u32>>,
    traceback_alignment_lengths: std::sync::Mutex<Vec<u32>>,
    format_ns: std::sync::atomic::AtomicU64,
    format_calls: std::sync::atomic::AtomicU64,
}

impl BlastnTiming {
    fn new() -> Self {
        Self {
            scan_ns: std::sync::atomic::AtomicU64::new(0),
            scan_calls: std::sync::atomic::AtomicU64::new(0),
            ungapped_ns: std::sync::atomic::AtomicU64::new(0),
            ungapped_calls: std::sync::atomic::AtomicU64::new(0),
            gapped_ns: std::sync::atomic::AtomicU64::new(0),
            gapped_calls: std::sync::atomic::AtomicU64::new(0),
            traceback_ns: std::sync::atomic::AtomicU64::new(0),
            traceback_calls: std::sync::atomic::AtomicU64::new(0),
            traceback_sort_prelim_ns: std::sync::atomic::AtomicU64::new(0),
            traceback_tree_precheck_ns: std::sync::atomic::AtomicU64::new(0),
            traceback_start_offsets_ns: std::sync::atomic::AtomicU64::new(0),
            traceback_alignment_ns: std::sync::atomic::AtomicU64::new(0),
            traceback_alignment_dp_ns: std::sync::atomic::AtomicU64::new(0),
            traceback_alignment_greedy_ns: std::sync::atomic::AtomicU64::new(0),
            traceback_hsp_build_ns: std::sync::atomic::AtomicU64::new(0),
            purge_common_endpoint_pass1_ns: std::sync::atomic::AtomicU64::new(0),
            reevaluate_ambiguities_ns: std::sync::atomic::AtomicU64::new(0),
            identity_length_test_ns: std::sync::atomic::AtomicU64::new(0),
            purge_common_endpoint_pass2_ns: std::sync::atomic::AtomicU64::new(0),
            traceback_score_resort_ns: std::sync::atomic::AtomicU64::new(0),
            traceback_final_tree_contains_ns: std::sync::atomic::AtomicU64::new(0),
            traceback_final_tree_add_ns: std::sync::atomic::AtomicU64::new(0),
            traceback_postprocess_ns: std::sync::atomic::AtomicU64::new(0),
            traceback_prelim_hsps: std::sync::atomic::AtomicU64::new(0),
            traceback_tree_precheck_skipped_hsps: std::sync::atomic::AtomicU64::new(0),
            traceback_full_traceback_hsps: std::sync::atomic::AtomicU64::new(0),
            traceback_deleted_evalue_cutoff_hsps: std::sync::atomic::AtomicU64::new(0),
            traceback_deleted_reevaluation_hsps: std::sync::atomic::AtomicU64::new(0),
            traceback_deleted_identity_length_hsps: std::sync::atomic::AtomicU64::new(0),
            traceback_removed_endpoint_pass1_hsps: std::sync::atomic::AtomicU64::new(0),
            traceback_removed_endpoint_pass2_hsps: std::sync::atomic::AtomicU64::new(0),
            traceback_removed_final_tree_hsps: std::sync::atomic::AtomicU64::new(0),
            traceback_edit_script_lengths: std::sync::Mutex::new(Vec::new()),
            traceback_alignment_lengths: std::sync::Mutex::new(Vec::new()),
            format_ns: std::sync::atomic::AtomicU64::new(0),
            format_calls: std::sync::atomic::AtomicU64::new(0),
        }
    }

    fn record_duration(counter: &std::sync::atomic::AtomicU64, start: std::time::Instant) {
        counter.fetch_add(
            start.elapsed().as_nanos() as u64,
            std::sync::atomic::Ordering::Relaxed,
        );
    }

    fn record_ns(counter: &std::sync::atomic::AtomicU64, elapsed_ns: u64) {
        counter.fetch_add(elapsed_ns, std::sync::atomic::Ordering::Relaxed);
    }

    fn record_count(counter: &std::sync::atomic::AtomicU64, count: u64) {
        counter.fetch_add(count, std::sync::atomic::Ordering::Relaxed);
    }

    fn record_traceback_lengths(&self, edit_script_lengths: Vec<u32>, alignment_lengths: Vec<u32>) {
        if !edit_script_lengths.is_empty() {
            if let Ok(mut samples) = self.traceback_edit_script_lengths.lock() {
                samples.extend(edit_script_lengths);
            }
        }
        if !alignment_lengths.is_empty() {
            if let Ok(mut samples) = self.traceback_alignment_lengths.lock() {
                samples.extend(alignment_lengths);
            }
        }
    }
}

fn timing_seconds(counter: &std::sync::atomic::AtomicU64) -> f64 {
    counter.load(std::sync::atomic::Ordering::Relaxed) as f64 / 1e9
}

fn timing_count(counter: &std::sync::atomic::AtomicU64) -> u64 {
    counter.load(std::sync::atomic::Ordering::Relaxed)
}

fn timing_length_stats(samples: &std::sync::Mutex<Vec<u32>>) -> (usize, u32, f64) {
    let Ok(samples) = samples.lock() else {
        return (0, 0, 0.0);
    };
    if samples.is_empty() {
        return (0, 0, 0.0);
    }
    let mut sorted = samples.clone();
    sorted.sort_unstable();
    let count = sorted.len();
    let max = sorted[count - 1];
    let median = if count % 2 == 0 {
        let upper = sorted[count / 2] as f64;
        let lower = sorted[(count / 2) - 1] as f64;
        (lower + upper) / 2.0
    } else {
        sorted[count / 2] as f64
    };
    (count, max, median)
}

// No NCBI counterpart: LOSAT_TIMING lines of one query batch (diagnostics only). The batch
// returns them as text, which `run_in_pool` writes to standard error when it takes the batch.
fn blastn_timing_text(
    timing: &BlastnTiming,
    t_search_start: Option<std::time::Instant>,
    t_total: Option<std::time::Instant>,
) -> String {
    use std::fmt::Write as _;
    let mut text = String::new();
    // One line of the block, as `eprintln!` wrote it before.
    macro_rules! timing_line {
        ($($arg:tt)*) => {{
            let _ = writeln!(text, $($arg)*);
        }};
    }
    let scan_s = timing_seconds(&timing.scan_ns);
    let scan_n = timing_count(&timing.scan_calls);
    let ungapped_s = timing_seconds(&timing.ungapped_ns);
    let ungapped_n = timing_count(&timing.ungapped_calls);
    let gapped_s = timing_seconds(&timing.gapped_ns);
    let gapped_n = timing_count(&timing.gapped_calls);
    let traceback_s = timing_seconds(&timing.traceback_ns);
    let traceback_n = timing_count(&timing.traceback_calls);
    let format_s = timing_seconds(&timing.format_ns);
    let format_n = timing_count(&timing.format_calls);

    timing_line!("[TIMING] scan_lookup: {:.3}s (calls={})", scan_s, scan_n);
    timing_line!(
        "[TIMING] ungapped_extend: {:.3}s (calls={})",
        ungapped_s,
        ungapped_n
    );
    timing_line!(
        "[TIMING] gapped_extend: {:.3}s (calls={})",
        gapped_s,
        gapped_n
    );
    timing_line!(
        "[TIMING] traceback_prune: {:.3}s (calls={})",
        traceback_s,
        traceback_n
    );
    timing_line!(
        "[TIMING] traceback_sort_prelim: {:.3}s",
        timing_seconds(&timing.traceback_sort_prelim_ns)
    );
    timing_line!(
        "[TIMING] traceback_tree_precheck: {:.3}s",
        timing_seconds(&timing.traceback_tree_precheck_ns)
    );
    timing_line!(
        "[TIMING] traceback_start_offsets: {:.3}s",
        timing_seconds(&timing.traceback_start_offsets_ns)
    );
    timing_line!(
        "[TIMING] traceback_alignment: {:.3}s (dp={:.3}s greedy={:.3}s)",
        timing_seconds(&timing.traceback_alignment_ns),
        timing_seconds(&timing.traceback_alignment_dp_ns),
        timing_seconds(&timing.traceback_alignment_greedy_ns)
    );
    timing_line!(
        "[TIMING] traceback_hsp_build: {:.3}s",
        timing_seconds(&timing.traceback_hsp_build_ns)
    );
    timing_line!(
        "[TIMING] purge_common_endpoint_pass1: {:.3}s",
        timing_seconds(&timing.purge_common_endpoint_pass1_ns)
    );
    timing_line!(
        "[TIMING] reevaluate_ambiguities: {:.3}s",
        timing_seconds(&timing.reevaluate_ambiguities_ns)
    );
    timing_line!(
        "[TIMING] identity_length_test: {:.3}s",
        timing_seconds(&timing.identity_length_test_ns)
    );
    timing_line!(
        "[TIMING] purge_common_endpoint_pass2: {:.3}s",
        timing_seconds(&timing.purge_common_endpoint_pass2_ns)
    );
    timing_line!(
        "[TIMING] traceback_score_resort: {:.3}s",
        timing_seconds(&timing.traceback_score_resort_ns)
    );
    timing_line!(
        "[TIMING] traceback_final_tree_contains: {:.3}s",
        timing_seconds(&timing.traceback_final_tree_contains_ns)
    );
    timing_line!(
        "[TIMING] traceback_final_tree_add: {:.3}s",
        timing_seconds(&timing.traceback_final_tree_add_ns)
    );
    timing_line!(
        "[TIMING] traceback_postprocess: {:.3}s",
        timing_seconds(&timing.traceback_postprocess_ns)
    );
    timing_line!(
        "[TIMING] traceback_counts: prelim={} tree_skipped={} full_traceback={} deleted_evalue_cutoff={} deleted_reevaluation={} deleted_identity_length={} endpoint_pass1_removed={} endpoint_pass2_removed={} final_tree_removed={}",
        timing_count(&timing.traceback_prelim_hsps),
        timing_count(&timing.traceback_tree_precheck_skipped_hsps),
        timing_count(&timing.traceback_full_traceback_hsps),
        timing_count(&timing.traceback_deleted_evalue_cutoff_hsps),
        timing_count(&timing.traceback_deleted_reevaluation_hsps),
        timing_count(&timing.traceback_deleted_identity_length_hsps),
        timing_count(&timing.traceback_removed_endpoint_pass1_hsps),
        timing_count(&timing.traceback_removed_endpoint_pass2_hsps),
        timing_count(&timing.traceback_removed_final_tree_hsps)
    );
    let (edit_count, edit_max, edit_median) =
        timing_length_stats(&timing.traceback_edit_script_lengths);
    let (aln_count, aln_max, aln_median) = timing_length_stats(&timing.traceback_alignment_lengths);
    timing_line!(
        "[TIMING] traceback_lengths: edit_script_samples={} edit_script_max={} edit_script_median={:.1} alignment_samples={} alignment_max={} alignment_median={:.1}",
        edit_count, edit_max, edit_median, aln_count, aln_max, aln_median
    );
    timing_line!(
        "[TIMING] format_output: {:.3}s (calls={})",
        format_s,
        format_n
    );
    if let Some(t_search_start) = t_search_start {
        let search_total = t_search_start.elapsed();
        // Diagnostic (LOSAT_TIMING): the same interval feeds the common line (utils/xtiming.rs):
        // one query batch's search, from after its lookup table to its end (the batches' sum
        // over all threads). No NCBI counterpart.
        crate::utils::xtiming::add_duration(crate::utils::xtiming::Phase::Search, search_total);
        timing_line!("[TIMING] search_total: {:.3}s", search_total.as_secs_f64());
    }
    if let Some(t_total) = t_total {
        timing_line!("[TIMING] total: {:.3}s", t_total.elapsed().as_secs_f64());
    }
    text
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hspstream.c:591-611
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_traceback.c:1632-1708
/// A subject's final HSPs (`SubjectPasses::search_subject`'s traceback). NCBI's traceback reads
/// the subject's HSP lists alone, at most one per query (`BlastHSPStreamBatchRead`), and puts
/// each list that keeps an HSP into its query's hit list, one list at a time
/// (`Blast_HSPResultsInsertHSPList`).
#[derive(Debug)]
enum SubjectHits {
    /// The HSPs of every query in one list, in any order.
    Mixed(Vec<BlastnHsp>),
    /// No NCBI counterpart (LOSAT_X_QGROUPPAR's traceback): the lists of its queries, one query
    /// each, in query order, each sorted by score (`sort_hsps_by_score`). These are the lists that
    /// `update_hitlists_with_subject_hits` makes of the subject's list sorted by score: that sort
    /// is stable and those lists are sorted by the same comparison, so splitting the joined, sorted
    /// list by query gives each query's list back unchanged. No HSP is moved to make them.
    ByQuery(Vec<Vec<BlastnHsp>>),
}

impl SubjectHits {
    fn len(&self) -> usize {
        match self {
            SubjectHits::Mixed(hits) => hits.len(),
            SubjectHits::ByQuery(lists) => lists.iter().map(Vec::len).sum(),
        }
    }

    fn is_empty(&self) -> bool {
        self.len() == 0
    }

    /// No NCBI counterpart (memory placement only): each list keeps only its length. A list
    /// leaves the traceback with its preliminary count as its capacity, and the purges, the final
    /// tree and the e-value reap drop HSPs from it; a list kept past its subject holds its count.
    /// A shrinking `realloc` (glibc shrinks the block in place; another allocator may copy the
    /// kept HSPs).
    fn fit(&mut self) {
        match self {
            SubjectHits::Mixed(hits) => hits.shrink_to_fit(),
            SubjectHits::ByQuery(lists) => lists.iter_mut().for_each(Vec::shrink_to_fit),
        }
    }
}

/// A subject's final HSPs into the batch's final hit lists, a list per query of its HSPs;
/// `scratch` is the batch's (`XQuerySlots`), the same for each subject of the batch.
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:3554-3569
fn update_hitlists_with_subject_hits(
    hit_lists: &mut [Option<BlastnHitList>],
    hits: SubjectHits,
    prelim_hitlist_size: usize,
    scratch: &mut XQuerySlots<BlastnHsp>,
) {
    let hits = match hits {
        SubjectHits::Mixed(hits) => hits,
        SubjectHits::ByQuery(lists) => {
            for mut hsps in lists {
                let Some(first) = hsps.first() else {
                    continue;
                };
                let (q_idx, oid) = (first.q_idx as usize, first.s_idx);
                debug_assert!(hsps.iter().all(|hsp| hsp.q_idx as usize == q_idx));
                if q_idx >= hit_lists.len() {
                    continue;
                }
                // The kept list holds its exact count (the final tree and the e-value reap drop
                // HSPs from the preliminary count the list was given).
                hsps.shrink_to_fit();
                sort_hsps_by_score(&mut hsps);
                let hsp_list = BlastnHspList {
                    oid,
                    query_index: q_idx as u32,
                    hsps,
                    best_evalue: i32::MAX as f64,
                };
                hit_lists[q_idx]
                    .get_or_insert_with(|| BlastnHitList::new(prelim_hitlist_size))
                    .update(hsp_list);
            }
            return;
        }
    };
    if hits.is_empty() {
        return;
    }
    if x_bnhitgroup() {
        x_update_grouped(hit_lists, hits, prelim_hitlist_size, scratch);
    } else {
        update_per_query(hit_lists, hits, prelim_hitlist_size);
    }
}

/// `LOSAT_X_BNHITGROUP=0`: LOSAT's former split of the subject's joined list, a list per query
/// of the batch, each visited, modelled on NCBI's preliminary collector (`hsp_list_array`).
// NCBI reference (598d8ae6): c++/src/algo/blast/core/hspfilter_collector.c:105-153
fn update_per_query(
    hit_lists: &mut [Option<BlastnHitList>],
    hits: Vec<BlastnHsp>,
    prelim_hitlist_size: usize,
) {
    // Each query's HSPs get a vector of their exact count (LOSAT's memory: a vector grown by
    // `push` holds four HSPs from the first one, and most subjects give a query one HSP).
    let mut counts = vec![0usize; hit_lists.len()];
    for hit in &hits {
        if let Some(count) = counts.get_mut(hit.q_idx as usize) {
            *count += 1;
        }
    }
    let mut per_query: Vec<Vec<BlastnHsp>> = counts.into_iter().map(Vec::with_capacity).collect();
    for hit in hits {
        let q_idx = hit.q_idx as usize;
        if q_idx < per_query.len() {
            per_query[q_idx].push(hit);
        }
    }

    for (q_idx, hsps) in per_query.into_iter().enumerate() {
        if !hsps.is_empty() {
            update_query_hit_list(&mut hit_lists[q_idx], q_idx, hsps, prelim_hitlist_size);
        }
    }
}

/// EXPERIMENT (LOSAT_X_BNHITGROUP): the lists of `update_per_query`, made for the queries of the
/// subject's HSPs alone by the batch's `scratch` (`XQuerySlots::split`, the collector's form):
/// a count per query, its exact reservation, the HSPs in their order, and the queries in the
/// order of their first HSP. The cost follows the subject's HSPs (h) and queries (t), O(h + t),
/// instead of the batch's queries. Each query's list holds the same HSPs in the same order with
/// the same capacity. The queries are visited in another order than `update_per_query`'s, which
/// changes no list: a query's hit list takes that query's HSP lists alone (`HitList::update`).
// No NCBI counterpart for the split: NCBI's traceback has the subject's lists one per query
// already and puts them into the hit lists one list at a time, a list per query of the subject
// (blast_traceback.c:1632-1708, above), as this does.
fn x_update_grouped(
    hit_lists: &mut [Option<BlastnHitList>],
    hits: Vec<BlastnHsp>,
    prelim_hitlist_size: usize,
    scratch: &mut XQuerySlots<BlastnHsp>,
) {
    scratch.split(
        hit_lists.len(),
        hits,
        |hit| hit.q_idx,
        |q_idx, hsps| {
            update_query_hit_list(&mut hit_lists[q_idx], q_idx, hsps, prelim_hitlist_size)
        },
    );
}

/// One query's HSPs of a subject, sorted by score, into the query's hit list.
fn update_query_hit_list(
    hit_list: &mut Option<BlastnHitList>,
    q_idx: usize,
    mut hsps: Vec<BlastnHsp>,
    prelim_hitlist_size: usize,
) {
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:555
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:1374-1382
    sort_hsps_by_score(&mut hsps);

    let oid = hsps[0].s_idx;
    let hsp_list = BlastnHspList {
        oid,
        query_index: q_idx as u32,
        hsps,
        best_evalue: i32::MAX as f64,
    };

    hit_list
        .get_or_insert_with(|| BlastnHitList::new(prelim_hitlist_size))
        .update(hsp_list);
}

/// The SAM document that a report call adds its queries to (outfmt 17): the stream's, which
/// the last call writes, or the document of a call of its own (the off path), which the call
/// writes at its end. NCBI writes the document when its formatter is destroyed.
struct SamTarget<'a> {
    document: &'a mut crate::report::sam::SamDocument,
    /// Whether the call writes the document after adding its queries.
    finish: bool,
}

/// What the pairwise report, the hit records and the query warnings need besides the
/// final hit list.
#[derive(Clone)]
struct BlastnReportInputs<'a> {
    /// The pairwise report's name of the subjects (`ShownSubjects::pairwise_name`).
    pairwise_subject_title: &'a [u8],
    queries: &'a [FastaRecord],
    /// The pairs of `queries` and `-subject`'s records whose Seq-aligns `-subject_loc`'s remap
    /// keeps at the searched coordinates (`serial::seqalign::subject_remap_kept_pairs`, line WUX
    /// item D-59-3), which the reports' coordinates read (`Placements::remap_offset`).
    subject_kept: crate::blastinput::seq_range::KeptSearched,
    /// Under `-parse_deflines`, the scopes of the call's queries, which say how the XML family
    /// formats show each result (`BatchResults::query_scopes`); `None` otherwise.
    query_scopes: Option<crate::blastinput::query_batch::QueryScopesFrom<'a>>,
    /// The records whose letters the rows read (`queries`, and with `-query_loc` their input
    /// records, whole).
    query_records: crate::algorithm::blastn::pairwise::QueryRecords<'a>,
    /// The texts of the subjects that each query's report reads one by one (its batch's
    /// prefetch off), by query, which the first format's writer places where it reads them
    /// (`QueryWarnings::subject_read`).
    query_reads: &'a [crate::report::query_warnings::QueryReads],
    /// The subject records and their letters (theirs, or their packed subjects': with
    /// LOSAT_X_BNSTORE a subject set's, with `-db` the reported sequences' stored data).
    subjects: SubjectLetters<'a>,
    /// Where the searched letters lie in the records (`-query_loc`, `-subject_loc`).
    ranges: &'a ReportRanges<'a>,
    /// The record that the archive lists in each subject record's place (the run's
    /// `db_subject::archive_listed`, `ReportSubjects::listing`).
    subject_listing: &'a crate::report::db_subject::ArchiveListing,
    /// The queries whose Bioseqs the archive writes in the places of the `-subject` records that
    /// NCBI's scope finds as them (`ReportSubjects::found`).
    found: crate::report::archive::requests::FoundQueries<'a>,
    /// Per query, plus strand: DUST and, with `-lcase_masking`, the input lowercase.
    query_masks: &'a [Vec<MaskedInterval>],
    /// The masks from which outfmt 11 writes each query's `LCaseMask`: the DUST-only masks of
    /// every query, or with `-window_masker_db` the WindowMasker masks; with `LOSAT_X_ARCHDUST`
    /// the search's masks where they give the same (`archive::DustMasks`); none without outfmt 11.
    archive_dust: archive::DustMasks<'a>,
    /// With `-filtering_db`, the repeat hits of every query that its batch's set-up found
    /// (outfmt 11's `LCaseMask`, `BatchResults::repeat_hits`); empty without outfmt 11 or without
    /// the option.
    archive_repeats: &'a [Vec<(usize, usize)>],
    lcase_masking: bool,
    /// Per query context (the plus strand of query `q` is context `2 * q`).
    query_eff_searchsp: &'a [i64],
    /// The first valid context of a query, as its offset in the query's two contexts: 1 for
    /// `-strand minus`, else 0 (`context 2 * q + first_context`).
    first_context: usize,
    megablast: bool,
    /// The search used a MegaBLAST database index (`BlastnIntro::indexed_megablast`).
    indexed_megablast: bool,
    /// Matrix-only scoring (reward 0 and penalty 0, `TaskConfig::matrix_only`): the outfmt 0
    /// report shows raw scores only (`BlastnIntro`).
    matrix_only: bool,
    reward: i32,
    penalty: i32,
    gap_open: i32,
    gap_extend: i32,
    /// The task is megablast or blastn (`BlastnPairwiseReport::zero_gap_extension_formula`).
    zero_gap_extension_formula: bool,
    /// The two-hit window of the task, printed in the epilog when not 0 (below 0 too: an
    /// imported search strategy's window).
    window_size: i32,
    /// An ungapped (`-ungapped`) search: one Karlin block, no gap costs in the reports, and the
    /// hit list of the end of the traceback is the preliminary one (`finish_query_hit_list`).
    ungapped: bool,
    /// Per query context (the plus strand of query `q` is context `2 * q`); `None` for
    /// the contexts of an invalid query (not searched by NCBI) and of the strand that
    /// `-strand` does not search.
    context_karlin: &'a [Option<ContextKarlin>],
    /// The numbers of descriptions and alignments of the pairwise report
    /// (`BlastnArgs::report_counts`).
    num_descriptions: usize,
    num_alignments: usize,
    // NCBI reference (598d8ae6): c++/src/app/blast/blastn_app.cpp:251-253
    /// `-line_length`, `-sorthits` and `-sorthsps` of the pairwise report
    /// (`BlastnArgs::formatting`).
    formatting: crate::blastinput::report_counts::FormattingArgs,
    db_num_seqs: i32,
    /// NCBI's `Int8` (`SubjectMetadata::db_len_total`).
    db_len_total: i64,
    /// The `Database:` lines of a database search's outfmt 0 report.
    database: Option<&'a PairwiseDatabase>,
    /// The tabular subject ids of a database search's reported sequences, by rank
    /// (`database::ReportedSubjects::tabular_subject_ids`); `None` for a subject set.
    database_subject_ids: Option<&'a [crate::algorithm::common::tabular::SubjectId]>,
    /// The ordinal ID of each reported sequence of a database search, by rank
    /// (`database::ReportedSubjects::ordinals`); `None` for a subject set.
    database_ordinals: Option<&'a [u32]>,
    /// The opened database of a database search, which the XML2 and JSON formats read the taxids
    /// of the reported sequences from and whose OIDs name the sequences without parsed Seq-ids
    /// (`oid_map`); `None` for a subject set.
    database_reader: Option<&'a database::BlastnDatabase>,
    /// The algorithm of a database search with `-db_soft_mask` or `-db_hard_mask`
    /// (`ResolvedMask::id`), whose masks outfmt 0 shows in lowercase (`database::BlastnDatabase::display_masks`); `None` otherwise.
    database_mask: Option<i32>,
    /// The reported sequences with parsed Seq-ids of a database search, by rank
    /// (`database::ReportedSubjects::parsed`; empty without them): their ids and titles come from
    /// their definition lines. Of a subject set, the records whose ids `-parse_deflines` read, by
    /// subject index (`db_subject::parsed_records`).
    database_parsed: &'a [Option<Arc<crate::report::db_subject::ParsedSubject>>],
    /// What the XML2 and JSON reports of a database search do at each subject's `Hit`, by rank
    /// (`database::ReportedSubjects::loads`; every subject loaded for a subject set).
    database_loads: &'a crate::report::db_subject::HitLoads,
    /// The query Bioseqs that NCBI's scope finds for the reported sequences of a database search
    /// (`report::query_bioseq`), by the report's query and the ordinal id.
    database_seen: crate::report::query_bioseq::FoundFrom<'a>,
    /// The sources from which NCBI makes the empty stored titles of the other reported sequences
    /// of a database search, by rank (`database::ReportedSubjects::sources`; empty without them
    /// and for a subject set).
    database_sources: &'a [crate::report::defline::SourceTaxname],
    /// Whether NCBI's epilog (`PrintEpilog`: the outfmt 0 footer, outfmt 7's last line)
    /// follows the reports; an error in a later batch skips it.
    epilog: bool,
    /// Whether the run stops after this call without the epilog: the reports of the batches
    /// before a failed batch (`write_before_failed_batch`); a streamed batch's call, which a later
    /// call follows, does not stop it (`x_rpt_stream::Written::continues`).
    stops: bool,
    /// `-show_gis` (the labels of the query-anchored sections, outfmt 1 to 4).
    show_gis: bool,
    /// The `-html` links of the outfmt 0 to 4 reports (`blastinput::app::html_links`); None
    /// without `-html` or any of those formats.
    html: Option<Arc<crate::report::html_ids::HtmlLinks>>,
    /// `-html` (`BlastnArgs::html`, NCBI's `m_IsHTML`): the HTML form of the outfmt 0 to 4 and
    /// 18 reports (the organism report takes no links).
    is_html: bool,
    /// The queries whose reports earlier calls wrote, which outfmt 7's epilog counts too
    /// (NCBI's `m_QueriesFormatted`): with LOSAT_X_RPTSTREAM the last call writes only the
    /// epilogs, after the reports of every batch (`x_rpt_stream`); 0 otherwise.
    queries_before: usize,
    /// EXPERIMENT (LOSAT_X_RPTSTREAM): the report values of a subject set's subjects, made once
    /// for the reports of all batches (`x_rpt_stream::SubjectCache`); `None`: made here.
    subject_cache: Option<&'a x_rpt_stream::SubjectCache>,
    /// EXPERIMENT (LOSAT_X_RPTSTREAM): what the stream's calls of a BLAST XML, XML2 or JSON
    /// document (outfmt 5, 13 to 16) hand on (`x_rpt_stream::XmlCarry`, `Written::xml`);
    /// `None`: the call writes the whole document.
    xml_carry: Option<&'a std::sync::Mutex<x_rpt_stream::XmlCarry>>,
    /// EXPERIMENT (LOSAT_X_PAIRWISEPAR): the pool that formats the outfmt 0 rows and text
    /// (`report::x_pairwise_par`); `None`: the serial writer.
    x_pairwise_pool: Option<&'a crate::utils::threading::SearchPool<'a>>,
    /// EXPERIMENT (LOSAT_X_BNTABPAR): the pool that formats the tabular rows
    /// (`algorithm::blastn::x_tab_par`); `None`: the serial writer.
    x_tab_pool: Option<&'a crate::utils::threading::SearchPool<'a>>,
    /// `-out`: the base of the side files of outfmt 13 and 14 and of the names their master
    /// file lists.
    out: Option<&'a std::path::Path>,
    /// The e-value threshold of the search (BLAST XML's `Parameters_expect`).
    expect: f64,
    /// The DUST options as NCBI's filter string prints them (BLAST XML's `Parameters_filter`);
    /// `None`: no DUST.
    dust: Option<(i32, i32, i32)>,
    /// The database of `-filtering_db` (the filter string's `R -d <name>;`).
    repeat_filter: Option<&'a std::ffi::OsStr>,
    /// The WindowMasker option (the filter string's `W -d <name>;` or `W -t <taxid>;`).
    window_masker: Option<crate::report::blast_xml::filter::WindowMasker<'a>>,
    /// `-soft_masking` (the filter string's `m;`).
    soft_masking: bool,
    /// The database length behind the effective lengths (`-dbsize`, or the total of the
    /// subjects), for the length adjustment that BLAST XML's `Statistics_hsp-len` shows.
    eff_db_length: i64,
    /// The run's BLAST archive (outfmt 11), and the queries of each batch of this call
    /// (`BatchResults::batches`).
    archive: Option<&'a crate::report::archive::ArchiveHandle>,
    batch_spans: &'a [std::ops::Range<usize>],
    /// Whether both strands of each query are searched (`-strand both`).
    both_strands: bool,
    minus_strand: bool,
    /// Whether `taxdb.bti` is on NCBI's search path, for the custom tabular reports
    /// (`ShownSubjects::tabular_taxdb_found`).
    tabular_taxdb_found: bool,
    /// The running application (`BlastnArgs::app`), the prefix of the formatter's warnings.
    app: crate::blastinput::app::Program,
    /// The taxonomy database of a `-subject` search's organism report (`BlastnArgs::subject_taxdb`).
    subject_taxdb: Option<&'a crate::algorithm::common::database::SubjectTaxdb>,
}

impl BlastnReportInputs<'_> {
    /// The number of sequences the reports print: the database's own (with a taxid list, the
    /// whole database's: `SeqDb::printed_num_seqs`), or the subject set's; NCBI's `Int8`
    /// (`PairwiseDatabase::num_sequences`).
    fn shown_num_seqs(&self) -> i64 {
        self.database
            .map_or(i64::from(self.db_num_seqs), |database| {
                database.num_sequences
            })
    }

    /// The total length the reports print (as `shown_num_seqs`), NCBI's `Int8`
    /// (`PairwiseDatabase::total_letters`).
    fn shown_total_letters(&self) -> i64 {
        self.database
            .map_or(self.db_len_total, |database| database.total_letters)
    }
}

// The values of the description table of each subject of `hits`, the report's rows, for the
// caller (`FormatObserver::subject_scores`).
#[cold]
#[inline(never)]
fn blastn_subject_scores(
    report: &BlastnReportInputs<'_>,
    hits: &[crate::report::PairwiseHit],
) -> Vec<crate::report::subject_scores::SubjectScores> {
    use crate::report::subject_scores::{RowReads, SubjectScores, TableReport};
    // The `Length=` of each query, as `blastn_pairwise_report` shows it.
    let placements = &report.ranges.queries.placements;
    let records: Vec<usize> = report
        .queries
        .iter()
        .enumerate()
        .map(|(q_idx, query)| placements.length(q_idx, query.seq().len()))
        .collect();
    let lengths = crate::blastinput::query_batch::shown_lengths(report.query_scopes, &records);
    SubjectScores::of_hits(
        hits,
        &TableReport {
            sort: report.formatting.report_sort(),
            tblastx: false,
            reads: if report.ungapped {
                RowReads::All
            } else {
                RowReads::DenseSegs
            },
            parsed: report.database_parsed,
        },
        |q_idx| lengths[q_idx],
    )
}

/// The per-query and run-level data of the pairwise report.
// Kept out of line: this runs only for outfmt 0 or hit records, and inlining it into the
// shared post-processing makes every BLASTN run compile it in Wasm hosts.
#[inline(never)]
fn blastn_pairwise_report(
    report: &BlastnReportInputs<'_>,
    unsearched: Vec<bool>,
    query_titles: &[Cow<'_, [u8]>],
    subject_title: &[u8],
) -> Result<(Vec<BlastnPairwiseQuery>, BlastnPairwiseReport)> {
    let context_karlin = report.context_karlin;
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_results.cpp:82-104
    // The first valid context of a query is its minus context with `-strand minus`.
    let first_context = report.first_context;
    let mut queries: Vec<BlastnPairwiseQuery> = report
        .queries
        .iter()
        .enumerate()
        .map(|(q_idx, query)| BlastnPairwiseQuery {
            query_name: query_titles[q_idx].to_vec(),
            // NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:742-744
            // The length of the query's record, also where `-query_loc` searches part of it.
            query_length: report
                .ranges
                .queries
                .placements
                .length(q_idx, query.seq().len()),
            karlin: context_karlin[2 * q_idx + first_context]
                .map(|blocks| (blocks.ungapped, blocks.gapped)),
            // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_results.cpp:82-104
            // An invalid query has no valid context, and its search space stays 0.
            effective_search_space: if context_karlin[2 * q_idx + first_context].is_some() {
                report.query_eff_searchsp[2 * q_idx + first_context]
            } else {
                0
            },
        })
        .collect();
    // A query read past its earlier record shows the earlier record's length, whose Bioseq NCBI's
    // scope finds for the id (`RepeatQuery::first_length`, line RG-KB item 7d).
    let call_queries = queries.len();
    for (q_idx, repeat) in
        crate::blastinput::query_batch::call_repeats(report.query_scopes, call_queries)
    {
        queries[q_idx].query_length = repeat.first_length;
    }
    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:2910-2928
    // The defaults are 500 descriptions and 250 alignments (format_flags.cpp:219,221).
    let (num_descriptions, num_alignments) = (report.num_descriptions, report.num_alignments);
    let pairwise_report = BlastnPairwiseReport {
        intro: BlastnIntro {
            megablast: report.megablast,
            indexed_megablast: report.indexed_megablast,
            matrix_only: report.matrix_only,
        },
        database_name: subject_title.to_vec(),
        database_num_sequences: report.shown_num_seqs(),
        database_total_letters: report.shown_total_letters(),
        database: report.database.cloned(),
        reward: report.reward,
        penalty: report.penalty,
        gap_open: report.gap_open,
        gap_extend: report.gap_extend,
        zero_gap_extension_formula: report.zero_gap_extension_formula,
        window_size: report.window_size,
        gapped: !report.ungapped,
        num_descriptions,
        num_alignments,
        unsearched,
        epilog: report.epilog,
        parsed_subjects: report.database_parsed.to_vec(),
        subject_sources: report.database_sources.to_vec(),
        subject_oids: report.database_ordinals.zip(report.database_reader).map(
            |(ordinals, reader)| {
                ordinals
                    .iter()
                    .map(|&o| reader.oid_map().oid(o).get())
                    .collect::<Arc<[u32]>>()
            },
        ),
        ancillary: None,
    };
    Ok((queries, pairwise_report))
}

/// The queries of the call's batches as the archive takes them (`archive::for_each_batch`).
fn call_batches<'a>(
    report: &'a BlastnReportInputs<'a>,
    query_lengths: &'a [usize],
    unsearched: &'a [bool],
) -> archive::CallBatches<'a> {
    archive::CallBatches {
        queries: report.queries,
        query_lengths,
        query_placements: &report.ranges.queries.placements,
        subject_records: report.database.is_none().then(|| {
            report
                .ranges
                .subjects
                .records
                .unwrap_or_else(|| report.subjects.records())
        }),
        subject_listing: report.subject_listing,
        found: report.found,
        query_masks: report.query_masks,
        dust_masks: report.archive_dust,
        repeat_hits: report.archive_repeats,
        unsearched,
        lcase_masking: report.lcase_masking,
        window_masker: report.window_masker.is_some(),
        both_strands: report.both_strands,
        minus_strand: report.minus_strand,
        spans: report.batch_spans,
        gapped: !report.ungapped,
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_options_local_priv.hpp:1718-1725
/// The batch's context 0 as the `EffectiveSearchSpace` option of the archive and the search
/// strategy reads it (`archive::RequestLength::space`), for a batch whose first query is `first`
/// (an index of `query_eff_searchsp`'s and `context_karlin`'s queries, two contexts each) and of
/// `query_length` letters: the search space of its context 0, the option
/// `SplitQuery_SetEffectiveSearchSpace` sets, and that context's query length. Context 0 is the
/// plus strand (`-strand minus` leaves it invalid: no Karlin block, length 0). The archive's
/// (`archive_first_context`) and the search strategy's (`run_in_pool`,
/// `StrategyExport::note_searched`).
fn context0_searched(
    query_eff_searchsp: &[i64],
    context_karlin: &[Option<ContextKarlin>],
    query_length: usize,
    first: usize,
) -> crate::report::archive::SearchedContext0 {
    crate::report::archive::SearchedContext0 {
        space: query_eff_searchsp[2 * first],
        query_length: if context_karlin[2 * first].is_some() {
            query_length as i64
        } else {
            0
        },
    }
}

/// The values of the first query of a batch (`first`, an index of the call) that the archive
/// takes (`archive::FirstContext`): the blocks and search statistics of its first valid
/// context (`CBlastAncillaryData`, blast_results.cpp:72-115; the plus strand's, or the minus
/// strand's with `-strand minus`), and the search space of its context 0 (the option
/// `SplitQuery_SetEffectiveSearchSpace` sets).
fn archive_first_context(
    report: &BlastnReportInputs<'_>,
    query_lengths: &[usize],
    first: usize,
) -> Result<archive::FirstContext> {
    let context0 = context0_searched(
        report.query_eff_searchsp,
        report.context_karlin,
        query_lengths[first],
        first,
    );
    let Some(blocks) = report.context_karlin[2 * first + report.first_context] else {
        return Ok(archive::FirstContext {
            karlin: None,
            search_space: 0,
            length_adjustment: 0,
            context0_space: context0.space,
            context0_length: context0.query_length,
        });
    };
    let search_space = report.query_eff_searchsp[2 * first + report.first_context];
    // `stats::setup::length_adjustment`: the setup's (`calc_eff_lengths`) for this context.
    let length_adjustment = i64::from(crate::stats::setup::length_adjustment(
        query_lengths[first] as i64,
        report.eff_db_length,
        report.db_num_seqs,
        &blocks.gapped,
    ));
    Ok(archive::FirstContext {
        karlin: Some(blocks),
        search_space,
        length_adjustment,
        context0_space: context0.space,
        context0_length: context0.query_length,
    })
}

/// The `Statistics` of each query of a BLAST XML report (outfmt 5): those of its first valid
/// context, which NCBI's `CBlastAncillaryData` reads, from the gapped Karlin-Altschul block
/// (blastxml_format.cpp:628-650, data4xmlformat.cpp:236-298): the length adjustment, which the
/// search keeps no field for, from `context_lengths` with the search's own inputs, and the
/// effective search space the search kept. A query without a valid context has `XmlStats::NONE`.
fn blastn_xml_stats(
    report: &BlastnReportInputs<'_>,
    query_lengths: &[usize],
) -> Result<Vec<crate::report::blast_xml::XmlStats>> {
    (0..report.queries.len())
        .map(|q_idx| {
            let Some(blocks) = report.context_karlin[2 * q_idx + report.first_context] else {
                return Ok(crate::report::blast_xml::XmlStats::NONE);
            };
            let eff_space = report.query_eff_searchsp[2 * q_idx + report.first_context];
            // `stats::setup::length_adjustment`: the setup's (`calc_eff_lengths`) for this
            // context.
            let length_adjustment = i64::from(crate::stats::setup::length_adjustment(
                query_lengths[q_idx] as i64,
                report.eff_db_length,
                report.db_num_seqs,
                &blocks.gapped,
            ));
            Ok(crate::report::blast_xml::XmlStats {
                hsp_len: length_adjustment as i32,
                eff_space,
                kappa: blocks.gapped.k,
                lambda: blocks.gapped.lambda,
                entropy: blocks.gapped.h,
            })
        })
        .collect()
}

/// Moves the reported coordinates of every HSP from the searched letters to the records:
/// by the start of the query's interval (`RemapToQueryLoc`) and of the subject's interval
/// (`s_RemapToSubjectLoc`), on both strands. Without ranges nothing moves.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_seqalign.cpp:1520-1534
/// NCBI reference (598d8ae6): c++/src/objmgr/util/seq_align_util.cpp:71-78
/// A subject interval has the strand both, so its mapping is the shift by its start.
///
/// An HSP that NCBI keeps outside its query context with a Seq-align query start below 0
/// (`BlastnHsp::seqalign_query_start`) moves by the `-query_loc` start for an ungapped Dense-diag
/// (`ungapped = true`), and keeps a negative start for a gapped Dense-seg (`ungapped = false`).
/// Coordinates below 0 after the shift stay clamped at 0 in `hsp.q_start`/`hsp.q_end`; report
/// formatters read the exact signed start via `BlastnHsp::record_query_start`.
fn shift_to_records(
    hit_lists: &mut [Option<BlastnHitList>],
    ranges: &ReportRanges<'_>,
    subject_kept: &crate::blastinput::seq_range::KeptSearched,
    ungapped: bool,
) {
    let (queries, subjects) = (&ranges.queries.placements, ranges.subjects.placements);
    if !queries.ranged() && !subjects.ranged() {
        return;
    }
    for hit_list in hit_lists.iter_mut().flatten() {
        for hsp_list in &mut hit_list.hsplist_array {
            for hsp in &mut hsp_list.hsps {
                let q_shift = queries.offset(hsp.q_idx as usize);
                let s_shift =
                    subjects.remap_offset(subject_kept, hsp.q_idx as usize, hsp.s_idx as usize);
                if hsp.seqalign_query_start() < 0 {
                    let start = hsp.record_query_start(q_shift, ungapped);
                    let length =
                        i64::from(hsp.internal_q_end_0) - i64::from(hsp.internal_q_offset_0);
                    hsp.q_start = (start + 1).max(0) as usize;
                    hsp.q_end = (start + length).max(0) as usize;
                } else {
                    hsp.q_start += q_shift;
                    hsp.q_end += q_shift;
                }
                hsp.s_start += s_shift;
                hsp.s_end += s_shift;
            }
        }
    }
}

/// The subject ID of the tabular formats (`sseqid`, `sacc`, `saccver`) of every subject, by
/// subject index (`report::defline::tabular_subject_id`: the title's first word, or the
/// local ID, and for `lcl|Subject_...` the first word of `GenerateDefline`); `None` where
/// `GenerateDefline` throws (`common::tabular::SubjectId`) (a `Subject_` first word and a title in no encoding that
/// `CUtf8::GuessEncoding` recognises), whose rows NCBI writes with its catch's values
/// (`report::tabular::SubjectLookup::Failed`) or stops at (`report::tabular::row_stop_end`).
///
/// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:828-841
fn tabular_subject_ids(
    subjects: &[FastaRecord],
) -> Vec<crate::algorithm::common::tabular::SubjectId> {
    subjects
        .iter()
        .map(|subject| {
            // A nucleotide record's ids are never refused (`FastaRecord::subject_tabular_id`).
            subject
                .subject_tabular_id(false)
                .ok()
                .flatten()
                .map(Arc::from)
        })
        .collect()
}

/// How the end of the run at a row of subject `s_idx` where NCBI has no result
/// (`report::tabular::RowStop`, the default fields' rows) names it
/// (`report::tabular::StoppedSubject`): a database sequence and the load that throws
/// (`report::tabular::failed_database_subject`), or a `-subject` record's title
/// (`report::tabular::failed_record_title`).
#[cold]
fn stopped_subject(
    report: &BlastnReportInputs<'_>,
    s_idx: usize,
) -> crate::report::tabular::StoppedSubject {
    match report.database_ordinals.zip(report.database_reader) {
        Some((ordinals, reader)) => crate::report::tabular::StoppedSubject::database(
            reader.oid_map().oid(ordinals[s_idx]),
            report.database_loads.thrown(s_idx),
            report.database_parsed.get(s_idx).and_then(Option::as_deref),
            false,
        ),
        None => crate::report::tabular::StoppedSubject::record(
            s_idx,
            report.subjects.records()[s_idx].shown_id(),
        ),
    }
}

/// The end of the traceback for the final hit list of one query (`hit_list`, of a query of
/// `query_len` letters, the length of each of its contexts): the HSP lists cut to
/// `max_hsps_per_subject`, their HSPs below `query_cov_hsp_perc` percent of the query
/// removed (`-qcov_hsp_perc`; a list left empty is removed) and their subject best hits
/// (`-subject_besthit`), the lists sorted by e-value and cut to `hitlist_size`, and the HSPs
/// of each list sorted for the Seq-aligns (`post_process_hits_and_write`; a database search
/// does it after each query batch's traceback, `run_in_pool`). `sorts_results`: whether NCBI's
/// traceback sorts the lists by e-value (`DbStatistics::sorts_results`), which `run_in_pool`
/// reads once for the batch, not for each query (read at the formatter, `ShownSubjects::new`).
fn finish_query_hit_list(
    hit_list: &mut BlastnHitList,
    query_len: usize,
    hitlist_size: usize,
    max_hsps_per_subject: usize,
    query_cov_hsp_perc: f64,
    subject_besthit: bool,
    culling_limit: i32,
    best_hit: Option<crate::core::hspfilter_besthit::BestHitParams>,
    ungapped: bool,
    sorts_results: bool,
) {
    // A database whose `BlastSeqSrcGetTotLen` is not positive keeps the traceback's order, which
    // the post-traceback steps below then read: the traceback saved the final lists in the order
    // of their ordinal ids into a hit list of `hitlist_size` (`update_hitlists_with_subject_hits`,
    // `Blast_HSPResultsInsertHSPList`), the order of NCBI's one thread.
    // NCBI's culling pipe is the first thing the traceback does with the consolidated results
    // (`-culling_limit`; the mask level of 101, the default, is no step).
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_traceback.c:1721-1723,1763-1766
    if culling_limit > 0 {
        culling::cull_traceback(
            hit_list,
            query_len,
            culling_limit,
            get_prelim_hitlist_size(hitlist_size, false, !ungapped),
        );
    }
    // NCBI's best hit pipe is there in its place (`-best_hit_overhang`, `-best_hit_score_edge`;
    // the two exclude `-culling_limit`).
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/setup_factory.cpp:377-385
    if let Some(params) = best_hit {
        besthit::best_hit_traceback(
            hit_list,
            query_len,
            params,
            get_prelim_hitlist_size(hitlist_size, false, !ungapped),
        );
    }
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_traceback.c:836-867
    for hsp_list in &mut hit_list.hsplist_array {
        if max_hsps_per_subject > 0 {
            trim_by_max_hsps(hsp_list, max_hsps_per_subject);
        }
        // Both contexts of a query have its length, and the offsets are those of the HSP's
        // own context.
        if query_cov_hsp_perc > 0.0
            && reap_by_query_coverage(&mut hsp_list.hsps, query_cov_hsp_perc, |hsp| {
                (
                    i64::from(hsp.internal_q_offset_0),
                    i64::from(hsp.internal_q_end_0),
                    query_len as i64,
                )
            })
        {
            update_best_evalue(hsp_list);
        }
        // NCBI calls Blast_HSPListSubjectBestHit on a list the coverage left empty after
        // freeing it (blast_traceback.c:853-861); LOSAT reads it as the empty list it was.
        if subject_besthit {
            subject_best_hit(&mut hsp_list.hsps, query_len);
        }
    }
    if query_cov_hsp_perc > 0.0 {
        hit_list
            .hsplist_array
            .retain(|hsp_list| !hsp_list.hsps.is_empty());
        hit_list.hsplist_count = hit_list.hsplist_array.len();
    }
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:3383-3400
    if sorts_results {
        hit_list.sort_by_evalue();
    }
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_traceback.c:877-892
    hit_list.prune_by_size(hitlist_size);
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_seqalign.cpp:1571-1577
    // Every format shows the HSPs of a subject in this order. It is the score order,
    // except where the two strands of a query have different gapped blocks.
    for hsp_list in &mut hit_list.hsplist_array {
        sort_hsplist_by_evalue(hsp_list);
    }
}

/// The HSPs of score 0 dropped from the finished hit list `hit_list`, and the HSP lists
/// left without HSPs (`post_process_hits_and_write`).
fn drop_hsps_of_score_zero(hit_list: &mut BlastnHitList) {
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_seqalign.cpp:672-674
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_seqalign.cpp:1485-1490
    // An HSP of score 0 (the traceback reads the ambiguity codes that the preliminary
    // search read as random bases) has no Seq-align, so no format shows it, and a
    // subject without other HSPs has no alignments.
    for hsp_list in &mut hit_list.hsplist_array {
        hsp_list
            .hsps
            .retain(|hsp| crate::core::blast_hits::has_seqalign(hsp.raw_score));
    }
    hit_list
        .hsplist_array
        .retain(|hsp_list| !hsp_list.hsps.is_empty());
    hit_list.hsplist_count = hit_list.hsplist_array.len();
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_traceback.c:836-867
/// Finishes the hit lists `hit_lists` of a call over `-subject`'s records (`finish_query_hit_list`
/// of each query, of the lengths `query_lengths`, then `drop_hsps_of_score_zero`): the final lists
/// in the reports' order, which every reader of the call's lists reads (`write_reports_untimed`:
/// the batches' prefetch counts their Seq-aligns, and the refusal of the records that NCBI's scope
/// finds one for the other reads them in that order, `db_subject::SeqAlignReads`; then the
/// writers). A database search has finished the hit lists of each query batch after its traceback
/// (`run_in_pool`: NCBI reads the definition lines of the batch's final hit lists between the two
/// steps).
fn finish_record_hit_lists(
    hit_lists: &mut [Option<BlastnHitList>],
    query_lengths: &[usize],
    args: &BlastnArgs,
) {
    for (q_idx, hit_list) in hit_lists.iter_mut().enumerate() {
        let Some(hit_list) = hit_list else {
            continue;
        };
        finish_query_hit_list(
            hit_list,
            query_lengths.get(q_idx).copied().unwrap_or_default(),
            args.report_counts.hitlist_size,
            args.max_hsps_per_subject.unwrap_or(0),
            args.qcov_hsp_perc.unwrap_or(0.0),
            args.subject_besthit,
            args.culling_limit_value(),
            args.best_hit(),
            args.ungapped,
            // A FASTA subject set (NCBI's `dbscan` source totals its records): a set without
            // letters finds no hit.
            true,
        );
        drop_hsps_of_score_zero(hit_list);
    }
}

fn post_process_hits_and_write(
    mut hit_lists: Vec<Option<BlastnHitList>>,
    query_lengths: &[usize],
    outputs: &mut ReportOutputs<'_>,
    verbose: bool,
    query_ids: &[&[u8]],
    output_formats: &[BlastnOutputFormat],
    query_titles: &[Cow<'_, [u8]>],
    subject_title: &[u8],
    timing: Option<&BlastnTiming>,
    report: &BlastnReportInputs<'_>,
    unsearched: &[bool],
    query_warnings: &[Posts],
    mut sam: Vec<Option<SamTarget<'_>>>,
) -> Result<()> {
    // The HSPs of the lists, counted for the messages of `verbose` alone.
    let total_hits = |hit_lists: &[Option<BlastnHitList>]| -> usize {
        hit_lists
            .iter()
            .flatten()
            .flat_map(|list| &list.hsplist_array)
            .map(|list| list.hsps.len())
            .sum()
    };
    // NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_hits.h:183-187
    if verbose {
        crate::report::ostream::diag_line!(
            "[INFO] Received {} raw hits total, starting post-processing...",
            total_hits(&hit_lists)
        );
    }
    let chain_start = std::time::Instant::now();

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_traceback.c:877-893
    if let Some(timing) = timing {
        let post_elapsed = chain_start.elapsed();
        let post_elapsed_ns = post_elapsed.as_nanos() as u64;
        BlastnTiming::record_ns(&timing.traceback_ns, post_elapsed_ns);
        BlastnTiming::record_ns(&timing.traceback_postprocess_ns, post_elapsed_ns);
        timing
            .traceback_calls
            .fetch_add(1, std::sync::atomic::Ordering::Relaxed);
        if verbose {
            crate::report::ostream::diag_line!(
                "[INFO] Post-processing done in {:.2}s, {} hits after filtering, writing output...",
                post_elapsed.as_secs_f64(),
                total_hits(&hit_lists)
            );
        }
    } else if verbose {
        crate::report::ostream::diag_line!(
            "[INFO] Post-processing done in {:.2}s, {} hits after filtering, writing output...",
            chain_start.elapsed().as_secs_f64(),
            total_hits(&hit_lists)
        );
    }
    let write_start = std::time::Instant::now();

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:3077-3106
    // NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:429-467
    // Each requested format prints the same final result without searching again.
    // `unsearched` marks the queries of the batches without a valid context, which NCBI
    // does not search (outfmt 0 and 7 show them without results).
    // Rendered hits are needed by outfmt 0 and by the caller's hit records; both get the
    // same final hit list, built once.
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_seqalign.cpp:1630-1637
    // The reports print record coordinates: the HSPs move by the start of the query's and
    // the subject's interval (`shift_to_records`); their internal offsets stay those of
    // the searched letters, from which the shown rows are read.
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_seqalign.cpp:1619-1636
    // For `-subject`, `left_of_query_refusal` stopped batches with a Seq-align query start below
    // 0; for `-db`, class N HSPs reach the reports and each formatter handles them as NCBI does.
    shift_to_records(
        &mut hit_lists,
        report.ranges,
        &report.subject_kept,
        report.ungapped,
    );
    let wants_rows =
        outputs.hits.is_some() || output_formats.iter().any(|format| format.is_pairwise());
    // EXPERIMENT (LOSAT_X_RPTSTREAM): the same masks, made once for every batch.
    let subject_masks = (wants_rows && report.lcase_masking).then(|| {
        // The records as read with `-subject_loc` (never packed), else the searched ones.
        let subject_records = match report.ranges.subjects.records {
            Some(records) => SubjectLetters::new(records, None),
            None => report.subjects,
        };
        match report
            .subject_cache
            .and_then(|cache| cache.masks.as_deref())
        {
            Some(masks) => std::borrow::Cow::Borrowed(masks),
            None => std::borrow::Cow::Owned(
                (0..subject_records.records().len())
                    .map(|index| subject_records.lowercase_masks(index))
                    .collect::<Vec<_>>(),
            ),
        }
    });
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1580-1585
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/local_db_adapter.cpp:154-157
    // The stored masks of the reported sequences of a masked database search, by rank, of which
    // the displayed rows show those that meet an HSP in lowercase, by NCBI's Seq-id as every
    // program's database search shows them (`db_mask_search::DbRowMasks`; HSP ranges in the
    // searched letters, the subject's plus strand).
    let database_masks = match (
        wants_rows,
        report.database_mask,
        report.database_reader,
        report.database_ordinals,
    ) {
        (true, Some(algo_id), Some(reader), Some(ordinals)) => {
            use crate::algorithm::common::db_mask_search as db_mask;
            let mut masks = crate::seqdb::MaskBlock::default();
            let stored = ordinals
                .iter()
                .map(|&ordinal| reader.display_masks(ordinal, algo_id, &mut masks))
                .collect::<Result<Vec<_>>>()?;
            let hsps = hit_lists
                .iter()
                .flatten()
                .flat_map(|hit_list| &hit_list.hsplist_array)
                .flat_map(|hsp_list| &hsp_list.hsps)
                .map(|hsp| {
                    let range = (hsp.internal_s_offset_0, hsp.internal_s_end_0);
                    (hsp.q_idx, hsp.s_idx, range)
                });
            Some(db_mask::DbRowMasks::new(stored, hsps, |rank| {
                db_mask::subject_id_keys(
                    report
                        .database_parsed
                        .get(rank as usize)
                        .and_then(Option::as_deref),
                    reader.oid_map().oid(ordinals[rank as usize]),
                )
            }))
        }
        _ => None,
    };
    // The shown masks of every query and subject, made once for every window of queries.
    let rows = wants_rows.then(|| {
        PairwiseRows::new(
            report.query_records,
            report.subjects,
            &DisplayMasks {
                query: report.query_masks,
                query_offsets: &report.ranges.queries.placements,
                subject: subject_masks.as_deref(),
                database: database_masks.as_ref(),
            },
            report_write::subject_names_of(report),
            report.ungapped,
        )
        .with_found(report.database_seen, report.database_ordinals)
    });
    // The rendered hits of the queries `queries`, under `-html` with their rows' masks in
    // `html_masks` (`pairwise_hits`).
    let rows_of = |queries: std::ops::Range<usize>,
                   html_masks: Option<&mut Vec<crate::report::query_anchored::HspMasks>>|
     -> Result<Vec<PairwiseHit>> {
        let rows = rows
            .as_ref()
            .expect("the rows' inputs are made for outfmt 0");
        let mut hits = pairwise_hits(
            &hit_lists[queries],
            rows,
            report.x_pairwise_pool,
            html_masks,
        )?;
        // NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:2479
        // The length of the subject's record, also where `-subject_loc` searches part
        // of it; of a record that the scope finds as a query, that query's (its row's,
        // `pairwise::Rows::found_at`; line WUX item D-59-1, 2026-12-18).
        let placements = report.ranges.subjects.placements;
        if placements.ranged() {
            for hit in &mut hits {
                let (q_idx, s_idx) = (hit.hit.q_idx as usize, hit.hit.s_idx);
                if let Some(placement) = rows.subject_placement(q_idx, s_idx, placements) {
                    hit.subject_length = hit.subject_length.map(|_| placement.length);
                }
            }
        }
        Ok(hits)
    };
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1411-1585
    // NCBI makes and prints the alignments of one query's result set at a time; outfmt 0 makes
    // the rows of a window of queries, writes them and drops them before the next window's
    // (`pairwise::pairwise_windows`, line DBID, ID4f). The rows' errors are LOSAT's internal
    // invariants (`pairwise_hits`), so making them while the report is written changes no
    // run's output. The caller's hit records and a format observer (whose HSP numbers count
    // over the whole report) read every query's rows: those are made once, before any format
    // is written.
    // Under `-html` the rows' masks of those hits (`HtmlRowMasks`, the spans of outfmt 0).
    let mut html_masks = report.html.is_some().then(Vec::new);
    let pairwise_hits = if outputs.hits.is_some()
        || (outputs.observer.is_some() && output_formats.iter().any(|format| format.is_pairwise()))
    {
        Some(Arc::new(rows_of(0..hit_lists.len(), html_masks.as_mut())?))
    } else {
        None
    };
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1411
    // The caller receives the final result that the formatters of one batch's scope print
    // (outfmt 0's; in a call that keeps the run's scope apart, outfmt 5 alone prints the run's
    // finds, `FoundShown::keeps_scopes_apart`; review rv2011b L2): a subject that that scope finds
    // as a query has that query's id and length (`FormatObserver::found_subjects`).
    if let (Some(hits_sink), Some(hits)) = (outputs.hits.as_mut(), pairwise_hits.as_ref()) {
        hits_sink(Arc::clone(hits));
        if let (true, Some(rows), Some(observer)) = (
            report.database_seen.any(),
            rows.as_ref(),
            outputs.observer.as_deref_mut(),
        ) {
            let subjects = crate::api::local_blast::FoundSubject::of_hits(hits, |q, s| {
                rows.found_at(q, s as u32).map(|(bioseq, _)| bioseq)
            });
            if !subjects.is_empty() {
                observer.found_subjects(subjects);
            }
        }
        if let Some(observer) = outputs.observer.as_deref_mut() {
            if observer.wants_subject_scores() {
                observer.subject_scores(blastn_subject_scores(report, hits));
            }
        }
    }
    // Built before any format is written, so that a report that cannot be made fails the
    // run without output.
    let pairwise_data = if output_formats.iter().any(|format| format.is_pairwise()) {
        Some(blastn_pairwise_report(
            report,
            unsearched.to_vec(),
            query_titles,
            report.pairwise_subject_title,
        )?)
    } else {
        None
    };
    // EXPERIMENT (LOSAT_X_RPTSTREAM): a subject set's ids made once for every batch where LOSAT
    // refuses none of them (`x_rpt_stream::SubjectCache`), so they are the ids made here.
    let tabular = output_formats.iter().any(|format| format.is_tabular());
    let subject_ids: std::borrow::Cow<'_, [crate::algorithm::common::tabular::SubjectId]> =
        if tabular {
            match (
                report.database_subject_ids,
                report.subject_cache.and_then(|cache| cache.ids.as_deref()),
            ) {
                (Some(ids), _) => std::borrow::Cow::Borrowed(ids),
                (None, Some(ids)) => std::borrow::Cow::Borrowed(ids),
                (None, None) => {
                    std::borrow::Cow::Owned(tabular_subject_ids(report.subjects.records()))
                }
            }
        } else {
            std::borrow::Cow::Owned(Vec::new())
        };
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:497-498
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:2273
    // The outfmt 0 descriptions and headings are made from the subjects' title bytes
    // (`report::defline::generate_defline`), by subject index.
    let subject_titles = SubjectTitles::Records(report.subjects.records());
    // The records that the pairwise report and the query-anchored formats (outfmt 0 to 4) write
    // in the places of the reported sequences whose Bioseq NCBI's scope finds as a query (line
    // RG item X7-3, `report_write::found_records`).
    let found_list = if output_formats.iter().any(|format| format.is_pairwise()) {
        report_write::found_records(report, &hit_lists)
    } else {
        Vec::new()
    };
    let found_records = crate::report::pairwise::FoundRecords::new(&found_list);
    // The pairwise formats (outfmt 0 to 4) refuse before any format of the call is written, each
    // format alone (`FormatRefusal`): it fails the call, or that format alone.
    report_write::refuse_pairwise_reports(
        output_formats,
        &mut outputs.formats,
        report,
        &hit_lists,
        pairwise_hits.as_deref().map(Vec::as_slice),
        subject_titles,
        // The check reads the hits' segments only, not the rows' masks of `-html`'s spans.
        &|queries| rows_of(queries, None),
        (rows.as_ref(), found_records),
    )?;
    // What each format's reports write to standard error also goes to the caller's receiver of
    // the format (`ReportOutputs::later_warnings`, `local_blast::later_receivers`).
    let later_search = outputs.later_search();
    let by_other = other_answer::by_other(output_formats);
    let lead_posts = outputs.lead_posts(query_warnings, |format| by_other[format]);
    let observer = &mut outputs.observer;
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_results.cpp:82-89
    // The statistics of each query for the observer, the values of the XML reports: `q_idx` is
    // that of the hit lists (a caller with an observer gets one report of all queries,
    // `x_rpt_stream`).
    if let Some(observer) = observer.as_deref_mut() {
        let stats = blastn_xml_stats(report, query_lengths)?;
        for (q_idx, stats) in stats.into_iter().enumerate() {
            observer.query_stats(q_idx, stats);
        }
    }
    // The warnings are written once, with the first format (`QueryWarnings`).
    let mut warning_lines = Some(&*lead_posts);
    // Every structured format of the call is XML2 or JSON: none writes the report that a
    // `-subject` document holds back (`blast_xml::write_blastn_xml`).
    let xml_only_xml2 = output_formats
        .iter()
        .filter(|format| format.is_structured_xml())
        .all(|format| format.xml2_kind().is_some());
    // The formats mute the archive's handle in turn; their end, or an error that returns before
    // it, drops the posts held for the archive that it did not reach (`SearchFormats`).
    let search_formats = report
        .archive
        .map(crate::report::archive::ArchiveHandle::formats);
    for (format_index, (format, &output_format)) in
        outputs.formats.iter_mut().zip(output_formats).enumerate()
    {
        // A format that failed alone writes nothing more; the next takes the warnings.
        if format.refusal.refused() {
            continue;
        }
        // The warnings that a format other than the archive writes are not the archive's
        // messages (a search with several formats, `run_local`), except the posts of its queries
        // that the first format writes and a run of the archive alone writes too, which the
        // archive saves where it reaches each query (`ArchiveHandle::at_query`).
        if let Some(handle) = report.archive {
            handle.set_format(format_index, output_format == BlastnOutputFormat::Archive);
        }
        let mut probe = observer
            .as_deref_mut()
            .map(|observer| FormatProbe::new(observer, format_index));
        // The taxonomy database's messages of XML2 and JSON go to the format's standard error
        // (`stderr`: the diagnostics, or a later format's receiver, or nowhere where the caller
        // gives none) at every format.
        // So do those of the formatters of a tabular field list that shows a taxonomy name
        // (`x_CheckTaxDB`, `algorithm::blastn::tabular`), and the Seq-annots' posts of the bytes
        // that NCBI's stream replaces (`seqalign::write_query_to`).
        // NCBI reference (598d8ae6): blast_format.cpp:1450-1452 (at `QueryWarnings::with_later`).
        let receivers = format.later_receivers(
            &mut outputs.later_warnings,
            format_index,
            later_search,
            warning_lines.is_some(),
        );
        // On while the first format writes the search's posts before a query's report, which
        // its receiver's copy leaves out (`LaterReceivers::stderr`).
        let shared_posts = std::cell::Cell::new(false);
        let received = receivers.received();
        let (mut stderr, later_lines, diagnostics) = receivers.stderr(
            &mut *outputs.diagnostics,
            (
                output_format == BlastnOutputFormat::Archive,
                by_other[format_index],
            ),
            &shared_posts,
            report.archive,
        );
        // NCBI's posts of each read of a subject's definition line by a table's rows or the
        // pairwise report (`BlastnDatabase::title_decodes`), made where the database has a title that
        // posts; each reader asks whether its read posts (`TabularWriter::title_posts`,
        // `QueryWarnings::title_read`).
        let title_decodes = match report.database_reader.zip(report.database_ordinals) {
            Some((database, ordinals)) => database.title_decodes(ordinals),
            None => Default::default(),
        };
        let mut format_warnings = (warning_lines.is_some()
            || received
            || !title_decodes.is_empty()
            || crate::report::query_warnings::report_posts(
                format.report_format(),
                report.html.is_some(),
            )
            || output_format
                .tabular_spec()
                .is_some_and(|spec| spec.looks_up_every_taxid()))
        .then(|| {
            let first = warning_lines.take();
            let warnings = crate::report::query_warnings::QueryWarnings::of_posts(
                first.unwrap_or(&[]),
                report.archive,
                &mut stderr,
            )
            .with_later_lines(query_warnings, later_lines)
            .with_shared_posts(&shared_posts)
            .for_report(format_index)
            .with_html_posts(
                outputs
                    .html_posts
                    .as_deref_mut()
                    .map(|posts| posts as &mut dyn std::io::Write)
                    .or(diagnostics),
            )
            .with_title_decodes(Some(&title_decodes));
            let of = (first.is_some(), by_other[format_index]);
            warnings.with_reads_of_first(report.query_reads, of)
        });
        // The caller's receiver of the side files of outfmt 13 and 14, if it gives one.
        let side_sink = format.sink.side_files().cloned();
        // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:68-93
        // The format's report, whose error goes to its refusal (below).
        let written = (|| -> anyhow::Result<()> {
            let mut writer = crate::cli::NcbiOstream::sink(&mut format.sink)?;
            if let BlastnOutputFormat::Pairwise(view) = output_format {
                let (queries, pairwise_report) = pairwise_data
                    .as_ref()
                    .expect("the pairwise report data is built for outfmt 0");
                // NCBI reference (598d8ae6): c++/src/app/blast/blastn_app.cpp:251-253
                let config = PairwiseConfig {
                    program: "blastn".to_string(),
                    show_frame: false,
                    line_length: report.formatting.line_length(),
                    // `-sorthits` for every view, `-sorthsps` for outfmt 0 only (NCBI's warning for the
                    // others, `PairwiseView::report_sort`).
                    sort: view.report_sort(report.formatting.report_sort()),
                    view,
                    html: report.html.as_ref().map(|links| {
                        crate::report::html_ids::HtmlReport::new(
                            links,
                            report
                                .database_ordinals
                                .zip(report.database_reader)
                                .into_iter()
                                .flat_map(|(ordinals, reader)| {
                                    ordinals.iter().map(move |&o| reader.oid_map().oid(o))
                                }),
                        )
                    }),
                    ..PairwiseConfig::default()
                };
                // The sequences of the query-anchored sections of outfmt 1 to 4 (line RG T3b).
                let anchored =
                    (view != crate::report::pairwise::PairwiseView::Pairwise).then(|| {
                        crate::algorithm::blastn::anchored::AnchoredSequences {
                            queries: report.queries,
                            query_records: report.query_records,
                            subjects: report.subjects,
                            subject_placements: report.ranges.subjects.placements,
                            names: report_write::subject_names_of(report),
                            show_gis: report.show_gis,
                            rows: rows
                                .as_ref()
                                .expect("the rows' inputs are made for outfmt 0 to 4"),
                            found: found_records,
                            hit_lists: &hit_lists,
                        }
                    });
                let mut write = |hits: &[PairwiseHit],
                                 masks: Option<&[crate::report::query_anchored::HspMasks]>,
                                 range: std::ops::Range<usize>| {
                    write_blastn_pairwise_report(
                        hits,
                        &mut writer,
                        &config,
                        queries,
                        range,
                        subject_titles,
                        pairwise_report,
                        probe.as_mut(),
                        format_warnings.as_mut(),
                        report.x_pairwise_pool,
                        anchored.as_ref().map(|sequences| {
                            sequences as &dyn crate::report::query_anchored::ReportSequences
                        }),
                        masks,
                        report.database_loads,
                        found_records,
                    )
                    // A subject whose load throws may end the run there
                    // (`x_pairwise_par::alignment_end`).
                    .map_err(crate::cli::NativeError::of_writer)
                };
                match pairwise_hits.as_deref() {
                    Some(hits) => write(hits, html_masks.as_deref(), 0..queries.len())?,
                    None => {
                        // The windows of the parallel writer (`x_pairwise_par`).
                        let windows = pairwise_windows(
                            &hit_lists,
                            queries.len(),
                            report.x_pairwise_pool,
                            config.line_length,
                        );
                        if windows.is_empty() {
                            // No query: the prolog and the epilog alone.
                            write(&[], None, 0..0)?;
                        }
                        for range in windows {
                            let lists =
                                range.start.min(hit_lists.len())..range.end.min(hit_lists.len());
                            let mut masks = report.html.is_some().then(Vec::new);
                            let hits = rows_of(lists, masks.as_mut())?;
                            write(&hits, masks.as_deref(), range)?;
                        }
                    }
                }
            } else if let BlastnOutputFormat::Seqalign(serial) = output_format {
                // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:690-698
                // The Seq-annot of each query with alignments (`seqalign`).
                let subjects = report_write::subject_names_of(report);
                write_blastn_seqalign(
                    serial,
                    !report.ungapped,
                    &hit_lists,
                    &QueryNames {
                        records: report.queries,
                        searched_lengths: query_lengths,
                        placements: &report.ranges.queries.placements,
                    },
                    subjects,
                    (report.ranges.subjects.placements, &report.subject_kept),
                    &mut writer,
                    format_warnings
                        .as_mut()
                        .expect("a Seq-annot writes its posts to the diagnostics"),
                    report.app.ncbi_name(),
                )?;
            } else if output_format == BlastnOutputFormat::Archive {
                // The BLAST archive (outfmt 11): one document per query batch of the call.
                let handle = report
                    .archive
                    .expect("a BLAST archive request has its handle");
                let subjects = report_write::subject_names_of(report);
                let call = archive::ArchiveCall {
                    handle,
                    batches: call_batches(report, query_lengths, unsearched),
                    subjects,
                    subject_placements: report.ranges.subjects.placements,
                    subject_kept: &report.subject_kept,
                    hit_lists: &hit_lists,
                };
                archive::write_blastn_archives(
                    &call,
                    format_warnings
                        .as_mut()
                        .expect("the BLAST archive writes its posts to the diagnostics"),
                    &|first| archive_first_context(report, query_lengths, first),
                    &mut writer,
                )?;
            } else if let BlastnOutputFormat::Sam(_) = output_format {
                report_write::write_sam(
                    &mut sam[format_index],
                    report,
                    &hit_lists,
                    query_lengths,
                    format_warnings.as_mut(),
                    &mut writer,
                )?;
            } else if output_format.is_structured_xml() {
                report_write::write_structured_xml(
                    report_write::XmlDocument {
                        kind: output_format.xml2_kind(),
                        only_xml2: xml_only_xml2,
                        side_sink: side_sink.as_ref(),
                    },
                    report,
                    &hit_lists,
                    query_lengths,
                    unsearched,
                    subject_title,
                    &mut writer,
                    format_warnings.as_mut(),
                )?;
            } else if let Some(spec) = output_format.tabular_spec().or_else(|| {
                // A run whose reported sequences the scope finds as queries writes the default
                // 6 and 7 with the shared writer too, which takes such a row's values from the
                // query's Bioseq (`TabularSubjects::values_for`).
                report.database_seen.any().then(|| {
                    crate::report::tabular::TabularSpec::std(
                        output_format == BlastnOutputFormat::TabularWithComments,
                    )
                })
            }) {
                // The tabular reports with a field list or a delimiter, and outfmt 10 and 20
                // (`algorithm::blastn::tabular`); never the default 6 and 7 below.
                write_custom_tabular(
                    spec,
                    report,
                    &hit_lists,
                    query_ids,
                    query_titles,
                    query_lengths,
                    subject_title,
                    &subject_ids,
                    unsearched,
                    &mut writer,
                    format_warnings.as_mut(),
                    probe.as_mut(),
                )?;
            } else {
                let left_of_record = (report.database_reader.is_some()
                    && crate::algorithm::blastn::left_of_query::any_left_of_record(
                        &hit_lists,
                        &report.ranges.queries.placements,
                        report.ungapped,
                    ))
                .then_some((&report.ranges.queries.placements, report.ungapped));
                if let Some(stop) = crate::algorithm::blastn::x_tab_par::write_output(
                    report.x_tab_pool,
                    &hit_lists,
                    &mut writer,
                    query_ids,
                    &subject_ids,
                    report.database_loads,
                    output_format,
                    query_titles,
                    subject_title,
                    unsearched,
                    report
                        .epilog
                        .then_some(report.queries_before + hit_lists.len()),
                    probe.as_mut(),
                    format_warnings.as_mut(),
                    left_of_record,
                )
                .map_err(crate::cli::NativeError::of_writer)?
                {
                    // A row where NCBI has no result ends the run after the bytes before its stop.
                    return Err(crate::report::tabular::row_stop_end(
                        &mut writer,
                        &[],
                        stop,
                        stopped_subject(report, stop.subject),
                        report.app.name(),
                        || {
                            if let Some(warnings) = format_warnings.as_mut() {
                                warnings.end_run();
                            }
                        },
                    ));
                }
            }
            std::io::Write::flush(&mut writer)?;
            Ok(())
        })();
        // An error of the format's report fails the call, or this format alone (`FormatRefusal`):
        // the formats after it are written then.
        format.refusal.check(written)?;
        // The archive after a first format that stopped alone has the posts of every query.
        if let (true, Some(warnings)) = (format.refusal.refused(), format_warnings.as_mut()) {
            warnings.hold_unreached()?;
        }
    }
    if let Some(formats) = search_formats {
        formats.end();
    }
    // Without an output format the warnings are written all at once.
    if let Some(before) = warning_lines {
        for query_warnings in before {
            query_warnings.write(&mut *outputs.diagnostics, report.archive)?;
        }
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:770-782
    if let Some(timing) = timing {
        let write_elapsed = write_start.elapsed();
        timing.format_ns.fetch_add(
            write_elapsed.as_nanos() as u64,
            std::sync::atomic::Ordering::Relaxed,
        );
        timing
            .format_calls
            .fetch_add(1, std::sync::atomic::Ordering::Relaxed);
        if verbose {
            crate::report::ostream::diag_line!(
                "[INFO] Output written in {:.2}s",
                write_elapsed.as_secs_f64()
            );
        }
    } else if verbose {
        crate::report::ostream::diag_line!(
            "[INFO] Output written in {:.2}s",
            write_start.elapsed().as_secs_f64()
        );
    }
    Ok(())
}

/// The custom tabular report of the queries of `hit_lists` (`algorithm::blastn::tabular`): the
/// subjects' values as the report shows them (a database's stored lengths and, where a field
/// shows them, its taxids), outfmt 20's header line with the run's first report and outfmt 7's
/// last line with the epilog. Kept out of line: only a field list reaches it.
///
/// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:837-846
/// `slen` is the length of the subject's Bioseq: the whole record with `-subject_loc`, as the
/// outfmt 0 `Length=` line.
#[inline(never)]
#[allow(clippy::too_many_arguments)]
fn write_custom_tabular(
    spec: &crate::report::tabular::TabularSpec,
    report: &BlastnReportInputs<'_>,
    hit_lists: &[Option<BlastnHitList>],
    query_ids: &[&[u8]],
    query_titles: &[Cow<'_, [u8]>],
    query_lengths: &[usize],
    subject_title: &[u8],
    subject_ids: &[crate::algorithm::common::tabular::SubjectId],
    unsearched: &[bool],
    writer: &mut crate::cli::NcbiOstream<'_>,
    warnings: Option<&mut crate::report::query_warnings::QueryWarnings<'_>>,
    probe: Option<&mut FormatProbe<'_>>,
) -> Result<()> {
    use super::super::tabular::BlastnTabular;
    use crate::algorithm::common::tabular::TabularSubjects;
    let needs = spec.needs();
    let record_length = |s_idx: usize| {
        report
            .ranges
            .subjects
            .placements
            .length(s_idx, report.subjects.len(s_idx))
    };
    let (lengths, taxonomy) = match (report.database_ordinals, report.database_reader) {
        (Some(ordinals), Some(database)) => (
            if spec.has(crate::report::tabular::TabularField::SubjectLength) {
                database.tabular_lengths(ordinals, report.database_parsed)?
            } else {
                Vec::new()
            },
            if needs.taxonomy {
                database.tabular_taxonomy(
                    ordinals,
                    report.database_parsed,
                    hit_lists,
                    report.database_loads,
                )?
            } else {
                Vec::new()
            },
        ),
        _ => (Vec::new(), Vec::new()),
    };
    // A `-subject` search's organism report looks names up in the run's database.
    let names = match report.database_reader {
        Some(database) => database.tabular_names(spec, &taxonomy)?,
        None => report
            .subject_taxdb
            .map(|taxdb| taxdb.report_names(Some(report.app.ncbi_name()))),
    };
    let subjects = match (report.database_ordinals, report.database_reader) {
        (Some(ordinals), Some(reader)) => TabularSubjects::Database {
            ids: subject_ids,
            ordinals,
            oids: reader.oid_map(),
            records: report.subjects.records(),
            parsed: report.database_parsed,
            sources: report.database_sources,
            lengths: &lengths,
            taxonomy: &taxonomy,
            loads: report.database_loads,
            seen: report.database_seen,
        },
        _ => TabularSubjects::Records {
            ids: subject_ids,
            length: &record_length,
            parsed: report.database_parsed,
            records: report.subjects.records(),
            // The `-subject` records that the scope finds as a query (line RG-XT item X7-6),
            // numbered by subject index; none in an ordinary run.
            seen: report.database_seen,
        },
    };
    // Outfmt 18, the organism report: the `Query=` block shows the query record's length, also
    // with `-query_loc` (as outfmt 0's, `QueryNames`), and of a query read past its earlier record
    // the earlier record's (`RepeatQuery::first_length`, line RG-KB item 7d).
    if spec.kind == crate::report::tabular::TabularKind::TaxReport {
        let queries: Vec<crate::report::tax_report::TaxQuery<'_>> = hit_lists
            .iter()
            .enumerate()
            .map(|(q_idx, hit_list)| crate::report::tax_report::TaxQuery {
                title: query_titles
                    .get(q_idx)
                    .map_or(&b""[..], |title| title.as_ref()),
                length: report
                    .query_scopes
                    .and_then(|scopes| scopes.repeat(q_idx))
                    .map_or_else(
                        || {
                            let length = query_lengths.get(q_idx).copied().unwrap_or_default();
                            report.ranges.queries.placements.length(q_idx, length)
                        },
                        |repeat| repeat.first_length,
                    ),
                // A query of a batch that NCBI did not search has no Seq-align-set.
                hsps: (!unsearched.get(q_idx).copied().unwrap_or(false)).then(|| {
                    hit_list
                        .iter()
                        .flat_map(|hit_list| &hit_list.hsplist_array)
                        .flat_map(|hsp_list| &hsp_list.hsps)
                        .map(|hsp| crate::report::tax_report::TaxHsp {
                            subject: hsp.s_idx as usize,
                            evalue: hsp.e_value,
                            bit_score: hsp.bit_score,
                        })
                        .collect()
                }),
            })
            .collect();
        return crate::algorithm::common::tabular::write_tax_report(
            &subjects,
            report.subjects.records(),
            false,
            names.as_ref(),
            report.app.name(),
            report.app.ncbi_name(),
            &queries,
            writer,
            warnings,
            report.is_html,
        );
    }
    // The lengths that the rows show: `query_lengths` itself in a batch without a query whose ids
    // repeat an earlier record of another length.
    let shown_lengths =
        crate::blastinput::query_batch::shown_lengths(report.query_scopes, query_lengths);
    let tab = BlastnTabular {
        spec,
        queries: report.queries,
        query_records: report.query_records,
        query_ids,
        query_titles,
        searched_lengths: query_lengths,
        range_length: report.ranges.queries.range_length,
        shown_lengths: &shown_lengths,
        ungapped: report.ungapped,
        database: subject_title,
        subjects,
        letters: report.subjects,
        unsearched,
        epilog: report
            .epilog
            .then_some(report.queries_before + hit_lists.len()),
        taxdb_found: report.tabular_taxdb_found,
        app: report.app,
        names: names.as_ref(),
    };
    super::super::x_tab_par::write_tabular(
        report.x_tab_pool,
        &tab,
        hit_lists,
        writer,
        warnings,
        probe,
    )
}

/// `settings` are the NCBI application settings that LOSAT reproduces
/// (`ncbi_environment::ApplicationSettings`): the data loaders decide whether
/// the readers of the subjects and the queries try a first line as a Seq-id
/// (`ReaderConfig`).
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_scope_src.cpp:67-72
pub fn run(
    mut args: BlastnArgs,
    settings: crate::blastinput::ncbi_environment::ApplicationSettings,
) -> Result<()> {
    // A `-subject` record that the scope finds as a query with other contents is resolved after
    // the batch's reads (`run_in_pool`, `query_batch::SubjectFinds`; line RG-XT item X7-6).
    args.id_scope = args
        .parse_deflines
        .then(|| std::sync::Arc::new(crate::seqid::id_scope::IdScope::new()));
    // The command line's progress bar (`BlastnArgs::progress_bar`; no NCBI counterpart). The
    // library API and the web entries come through `run_local` and leave it off.
    args.progress_bar = true;
    // An `-import_search_strategy` was imported by the caller (`import::apply`), before the run.
    // NCBI reference (598d8ae6): c++/src/app/blast/blastn_app.cpp:128-133
    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:3624-3627
    // `ArchiveFormatRequested` parses `-outfmt` (blast_args.cpp:2745-2748) before the
    // option handlers run; a format that NCBI runs and LOSAT does not write is rejected
    // there too (`output_formats_of`). `GetExportSearchStrategyStream` comes first: it creates
    // the search strategy file (`strategy::open_strategy_file`), which an error after it
    // leaves empty, and with it, or with an imported strategy, a value that does not parse is
    // left to the formatting handler (`app::early_format_choice`).
    let strategy_file = crate::report::archive::strategy::open_strategy_file(
        args.export_search_strategy.as_deref(),
        args.app().name(),
    )?;
    let outfmt_bytes = crate::utils::os_bytes::os_str_bytes(&args.outfmt).into_owned();
    let choice = app::early_format_choice(
        &outfmt_bytes,
        strategy_file.is_some() || args.import.is_some(),
    )?;
    let output_formats = output_formats_of(&choice, args.out.as_deref())?;
    // The BLAST archive (outfmt 11): its request, before anything is read or written.
    let archive_requested = output_formats.contains(&BlastnOutputFormat::Archive);
    // The error archives follow the `-outfmt` text (`writes_error_archive`).
    // The run's options handle, which its archive and its search strategy share.
    let options = crate::report::archive::OptionsHandle::default();
    args.archive = archive::handle_for(
        &args,
        args.dust_filtering.as_deref(),
        archive_requested,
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
    // LOSAT's thread capability is checked before any input or output, as before.
    crate::utils::threading::validate_threads(args.num_threads)?;
    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:3631-3636
    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blastn_args.cpp:63-70
    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:2553-2557
    // The first handler opens and reads the subjects (an empty subject set fails there),
    // before the query and the output are opened and the options are checked. Files are
    // opened when a handler asks for them, and each once: a named pipe gives its bytes to
    // one reader only.
    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:2558-2562
    // NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.hpp:172-176
    // The handler of the database arguments raises it, before the query and the output
    // are opened (`CStdCmdLineArgs` comes after it).
    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:2472-2476
    // With `-db` the handler of the database arguments keeps the name and reads the list: the
    // database is opened after every option handler has run (`search_cli`). With `-subject` it
    // reads the subjects here, before the query and the output are opened.
    let archive = args.archive.clone();
    let mut stderr = crate::cli::CliStderr::process();
    let mut archive_tee;
    let diagnostics: &mut (dyn std::io::Write + Send) = match &archive {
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
    let list = match args.database_name() {
        Some(_) => {
            match args.db_filter.resolve(
                &settings,
                args.app().ncbi_name(),
                &mut crate::report::archive::RunDiagnostics::new(
                    &mut *diagnostics,
                    archive.as_ref(),
                ),
            ) {
                Ok(list) => list,
                Err(error) => {
                    write_run_error_archive(&args, archive.as_ref(), &error);
                    return Err(error);
                }
            }
        }
        None => None,
    };
    let cli_subjects = if args.db.is_some() {
        None
    } else {
        match read_cli_subjects(
            &args,
            &settings,
            &mut *diagnostics,
            crate::api::input::RecordFiles::new(archive.is_some(), args.strategy.is_some()),
        ) {
            Ok(read) => Some(read),
            Err(error) => {
                // NCBI reads the `-subject` file inside `Run`, after the diagnostics handler
                // that saves the messages is set: an error archive follows the error.
                write_run_error_archive(&args, archive.as_ref(), &error);
                return Err(error);
            }
        }
    };
    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:3456-3481
    // NCBI reference (598d8ae6): c++/src/corelib/ncbiargs.cpp:777-781
    // The output file is created here, before the options are checked, so a run that
    // stops at a check leaves an empty file; `-` is standard output.
    // NCBI opens the query file inside `Run` too (`CStdCmdLineArgs` in its handler of the
    // arguments does not): its error is saved and an error archive follows.
    let query_file = match early_query.map_or_else(
        || crate::blastinput::input_files::open_input(&args.query, "query", args.app().name()),
        Ok,
    ) {
        Ok(file) => file,
        Err(error) => {
            write_run_error_archive(&args, archive.as_ref(), &error);
            return Err(error);
        }
    };
    // The output file is opened once, as NCBI's stream (a named pipe gives one reader one
    // end of file).
    let out_file = early_out.map_or_else(|| open_out_file(&args), Ok)?;
    let outfmt = crate::utils::os_bytes::os_str_bytes(&args.outfmt).into_owned();
    // NCBI's posts of the stream carry the running application's prefix (`SetDiagPostPrefix`),
    // also where it runs another program's strategy.
    let mut report = crate::cli::ReportStream::of_cli(
        out_file,
        args.app().ncbi_name(),
        &outfmt,
        args.strategy.as_ref(),
    );
    let strategy = args.strategy.clone();
    let result = {
        let mut outputs =
            ReportOutputs::single(&outfmt, OutputSink::Report(&mut report), &mut *diagnostics);
        search_cli(
            args,
            list,
            query_file,
            cli_subjects.as_ref().map(|read| {
                (
                    read.subjects(),
                    SubjectRanges {
                        placements: &read.placements,
                        records: read.records.as_deref(),
                    },
                )
            }),
            &mut outputs,
            output_formats,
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
    let result = report.finish(result);
    // NCBI writes an error archive after the archives of the batches before when the
    // application stops with one of its own errors, and when the run ends with messages that
    // no archive carried (`PrintErrorArchive` after its `CATCH_ALL`, whatever the status:
    // blastn_app.cpp:329-332).
    if let Some(handle) = &archive {
        match &result {
            Err(error) => {
                if let Some(lines) = archive::error_lines(error, false) {
                    let _ = crate::report::archive::write_error_archive_after_post(
                        handle,
                        error,
                        &lines,
                        &mut report,
                    );
                } else if let Some(lines) = crate::report::archive::silent_end_lines(handle, error)
                {
                    // NCBI reference (598d8ae6): c++/src/app/blast/blastn_app.cpp:329-332
                    // A run that `CATCH_ALL` ended without a post (`cli::NativeError::silent_end`,
                    // such as a database header record's `CEofException`): write the error archive
                    // of the messages saved before it.
                    let _ =
                        crate::report::archive::write_error_archive(handle, &lines, &mut report);
                }
            }
            Ok(()) => {
                if handle.has_messages() {
                    let _ = crate::report::archive::write_error_archive(handle, &[], &mut report);
                }
            }
        }
    }
    // The run's end: a failed write of the report that the run went on after (SAM's records,
    // outfmt 11's 802.4 post, a write NCBI makes unchecked) ends it with exit status 6
    // (`ReportStream::end`; Owner decision RGCUT-1, 2026-12-04, Q-RGCUT=A).
    report.end(result)
}

/// The subjects of `-subject` as the handler of the database arguments reads them (`run`):
/// the searched records (their intervals with `-subject_loc`), where their letters lie in
/// the records, and the records as read (with `-subject_loc`).
/// The error archive of a run that stopped in `Run` with `error` before its search wrote
/// anything, when NCBI writes one (`PrintErrorArchive`): into `-out`, or nothing when that
/// cannot be opened (NCBI's call swallows that).
fn write_run_error_archive(
    args: &BlastnArgs,
    archive: Option<&crate::report::archive::ArchiveHandle>,
    error: &anyhow::Error,
) {
    crate::report::archive::write_run_error_archive(
        archive,
        error,
        args.out.as_deref(),
        args.app().ncbi_name(),
        &args.outfmt,
    );
}

/// The `-out` file, created (`-`: standard output).
fn open_out_file(args: &BlastnArgs) -> Result<Option<std::fs::File>> {
    args.out
        .as_deref()
        .filter(|path| path.as_os_str() != "-")
        .map(crate::cli::create_out_file)
        .transpose()
}

struct CliSubjects {
    subjects: Vec<FastaRecord>,
    placements: Placements,
    records: Option<Vec<FastaRecord>>,
    /// EXPERIMENT (LOSAT_X_BNSTORE): the letters of `subjects`, packed (`x_read_subject_stores`;
    /// the records keep none).
    stores: Option<Vec<PackedNucleotide>>,
}

impl CliSubjects {
    /// The searched subjects.
    fn subjects(&self) -> Subjects<'_> {
        Subjects::Records(SubjectLetters::new(&self.subjects, self.stores.as_deref()))
    }
}

/// Reads the subjects of `-subject` where NCBI's handler of the database arguments reads
/// them (`run`; NCBI references there), with NCBI's error when `-subject` is missing (a
/// search without `-db`).
fn read_cli_subjects(
    args: &BlastnArgs,
    settings: &crate::blastinput::ncbi_environment::ApplicationSettings,
    diagnostics: &mut (dyn std::io::Write + Send),
    files: crate::api::input::RecordFiles,
) -> Result<CliSubjects> {
    // An imported strategy's subject Bioseqs (`import::apply`) stand for `-subject`.
    let imported = args.import.as_ref().and_then(|run| run.subjects.as_ref());
    let subject_path = match (imported, args.subject.as_deref()) {
        (Some(_), _) => None,
        (None, Some(path)) => Some(path),
        (None, None) => {
            // See docs/product_decisions/PD-LOSAT-CLI-NONSEARCH-DIFFERENCES.md exception 12.
            return Err(crate::cli::NativeError {
                exit: 1,
                message: format!(
                    "{QUERY_OPTIONS_ERROR} Either a BLAST database or subject sequence(s) must be specified\n{}\n",
                    crate::wording::USER_MANUAL_FOOTER
                )
                .into(),
            }
            .into());
        }
    };
    let subject_file = match (imported, subject_path) {
        (Some(text), _) => {
            crate::report::archive::read::import::ImportRun::input_of("subject", text)?
        }
        (None, Some(path)) => open_input(path, "subject", args.app().name())?,
        (None, None) => unreachable!("an error above"),
    };
    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:2537-2545
    // The subject range is read after the subject file is opened, before it is read.
    let subject_range = parse_optional_range(args.subject_loc.as_deref(), RangeRole::Subject)?;
    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_input_aux.cpp:242-246
    // NCBI reads the records one at a time, writes each one's messages as it reads it, and
    // checks each one's range after reading it: a range that starts past the end of a
    // record stops the reading there (`read_subjects`).
    let mut subject_source = FastaInputSource::from_file(
        subject_file,
        ReaderConfig::subject(args.app().name(), false, settings.data_loaders)
            .with_record_files(files)
            .with_parse_deflines(args.parse_deflines),
    );
    subject_source.set_id_scope(args.id_scope.clone());
    // EXPERIMENT (LOSAT_X_BNSTORE): without a subject range, each record's letters are packed as
    // soon as it has been read, and the records keep none (`x_read_subject_stores`).
    // Diagnostic (LOSAT_TIMING): the subject FASTA for the common line (utils/xtiming.rs); with
    // LOSAT_X_BNSTORE the packing of each record is in this interval too. No NCBI counterpart.
    let t_read_fasta = crate::utils::xtiming::clock();
    let (read_subjects, stores) = {
        let mut warn = |message: &[u8]| std::io::Write::write_all(&mut *diagnostics, message);
        // The archive writes the subjects' letters from the records, not from a packed store.
        if x_bnstore() && subject_range.is_none() && !files.keeps_deflines() {
            x_read_subject_stores(&mut subject_source, &mut warn)?
        } else {
            (
                read_subjects(&mut subject_source, subject_range.as_ref(), &mut warn)?,
                None,
            )
        }
    };
    crate::utils::xtiming::add(crate::utils::xtiming::Phase::ReadFasta, t_read_fasta);
    if x_bnstore() {
        crate::utils::xreach::x_reach!("LOSAT_X_BNSTORE", stores.is_some());
    }
    drop(subject_source);
    // NCBI reads records without residues (and intervals without letters) without a message
    // and reports them when it sets up the search (`search`).
    let ranged_subjects = cut_subjects(&read_subjects, subject_range.as_ref())?;
    let (subjects, subject_placements, full_subjects) = match ranged_subjects {
        Some((cut, placements)) => (cut, placements, Some(read_subjects)),
        None => (read_subjects, Placements::default(), None),
    };
    check_subjects_not_empty(&subjects)?;
    Ok(CliSubjects {
        subjects,
        placements: subject_placements,
        records: full_subjects,
        stores,
    })
}

/// What `search_cli` and `run_local_database` do after the processing of the options and before
/// the query: the opening of the database of `-db` (`list`: its taxid or seqid list, `None` for a
/// search without `-db`; `held`: the run's database, `BlastnDatabase::open_held`, which an
/// earlier search of the call opened, or the opening made for the mixer's size,
/// `HeldBlastn::total_length`, which the search takes, its error here too), and the two
/// questions that its reports ask of it.
fn open_search_database(
    args: &mut BlastnArgs,
    list: Option<&crate::seqdb::DbList>,
    output_formats: &[BlastnOutputFormat],
    settings: &crate::blastinput::ncbi_environment::ApplicationSettings,
    outputs: &mut ReportOutputs<'_>,
    held: &mut HeldBlastn,
) -> Result<Option<database::BlastnDatabase>> {
    // NCBI reference (598d8ae6): c++/src/app/blast/blastn_app.cpp:191-197
    // NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:213-219
    // The database of `-db` is opened here: after the option handlers (the query file is
    // open and the output file exists) and before the test for an empty query.
    let database = match args.database_name() {
        Some(name) => {
            let keeps_scope = crate::report::db_subject::FormatThrow::first_keeps_scope(
                outputs.formats.first().map(|format| format.outfmt),
            );
            // NCBI reference (598d8ae6): c++/src/app/blast/blastn_app.cpp:276-298
            // NCBI reference (598d8ae6): c++/src/algo/blast/api/uniform_search.cpp:242-296
            // One opening per run (a library call: `held`), which every search of the run reads
            // as NCBI's batches read the run's one `CSeqDB` (`BlastnDatabase::open_held`).
            let database = database::BlastnDatabase::open_held(
                held,
                &name,
                args.first_query_ordinal,
                settings,
                list,
                args.db_mask.option().as_ref(),
                &mut *outputs.diagnostics,
                args.archive.as_ref(),
                args.app(),
            )?
            // The search of the repeats of `-filtering_db` (`hits_only`) has no formatter.
            .reading_tax_names(
                !args.hits_only
                    && crate::algorithm::common::database::TaxNameReads::NONE
                        .of_formats(outputs.formats.iter().map(|format| format.outfmt)),
            )
            .showing_gis(args.show_gis)
            .keeping_scope(
                keeps_scope,
                crate::report::db_subject::FormatThrow::record_keeps_scope(
                    outputs.formats.iter().map(|format| format.outfmt),
                ),
            );
            // NCBI reference (598d8ae6): c++/src/app/blast/blastn_app.cpp:96-173
            // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbimpl.cpp:339-344,699-707
            // The database reader of a search whose `CLocalBlast` is never given threads (the
            // search of the repeats of `-filtering_db`, `BlastnArgs::db_reader_one_thread`) runs
            // one thread, whatever threads LOSAT's workers get.
            let word_size =
                crate::algorithm::blastn::coordination::determine_effective_word_size(args);
            let database = database.with_mt_mode(
                if args.db_reader_one_thread {
                    1
                } else {
                    args.num_threads
                },
                args.mt_mode,
                word_size,
                Some(args.query.as_path()),
            );
            crate::algorithm::common::database::note_archive_database_filter(
                args.archive.as_ref(),
                args.strategy.as_ref(),
                &args.db_filter,
                database.list_gis(),
                database.list_taxids(),
                database.db.request_numbers(),
                false,
                args.searchsp.is_some_and(|space| space != 0),
                args.dbsize.is_some_and(|size| size > 0),
                args.app().name(),
            )?;
            Some(database)
        }
        None => None,
    };
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:126-133
    // A tabular field list that looks every taxid up (the plural names of the taxonomy database,
    // the organism report) asks whether `taxdb.bti` is on the search path: the plural names'
    // formatters warn without it (`algorithm::blastn::tabular`). A `-db` search asks its
    // database, a `-subject` search the search path of NCBI's databases (`subject_taxonomy`).
    match database.as_ref() {
        Some(database) => {
            if output_formats
                .iter()
                .filter_map(|format| format.tabular_spec())
                .any(|spec| spec.looks_up_every_taxid())
            {
                args.tabular_taxdb = Some(database.taxdb_found());
            }
        }
        None => subject_taxonomy(
            args,
            Some(&crate::algorithm::common::database::TaxdbSetting::of(
                settings,
            )),
            output_formats,
        ),
    }
    // LOSAT's refusal of a database name for the Seq-annot formats, before the search
    // (`report::serial::seqalign::check_database`).
    if let Some(database) = database.as_ref() {
        for serial in output_formats.iter().filter_map(|format| format.serial()) {
            crate::report::serial::seqalign::check_database(serial, database.name(), args.app())?;
        }
    }
    Ok(database)
}

/// What the reports `output_formats` of a `-subject` search ask of the taxonomy database,
/// through `setting` (`common::database::subject_taxonomy`): asked by the command line
/// (`open_search_database`) and by a search of records (`run_local_formats`) at the same point,
/// after the options are processed.
fn subject_taxonomy(
    args: &mut BlastnArgs,
    setting: Option<&crate::algorithm::common::database::TaxdbSetting>,
    output_formats: &[BlastnOutputFormat],
) {
    let taxonomy = crate::algorithm::common::database::subject_taxonomy(
        setting,
        output_formats
            .iter()
            .filter_map(|format| format.tabular_spec()),
    );
    args.subject_taxdb = taxonomy.taxdb;
    args.tabular_taxdb = taxonomy.found;
}

/// The part of `run` after the output is opened: NCBI's filtering handler (`-dust`,
/// `-window_masker_db`), the
/// processing of the options, the opening of the database of `-db`, `Query is Empty!`, the
/// formatter (`make_formatter`), the reading of the queries and the search. `list` is the taxid or
/// seqid list of `-db`, read before the output is opened; `subjects` are those of `-subject`
/// (`None` with `-db`).
fn search_cli(
    mut args: BlastnArgs,
    list: Option<crate::seqdb::DbList>,
    query_file: crate::blastinput::input_files::InputFile,
    subjects: Option<(Subjects<'_>, SubjectRanges<'_>)>,
    outputs: &mut ReportOutputs<'_>,
    output_formats: Vec<BlastnOutputFormat>,
    settings: crate::blastinput::ncbi_environment::ApplicationSettings,
) -> Result<()> {
    args.resolve_dust()?;
    args.window_masker_registry = Some(settings.window_masker_registry.clone());
    args.resolve_window_masker()?;
    args.resolve_repeat_filter(&settings);
    let query_range = parse_query_range(&args)?;
    process_options(&mut args, outputs)?;
    // The command line's run opens its database once (its own `HeldBlastn`).
    let database = open_search_database(
        &mut args,
        list.as_ref(),
        &output_formats,
        &settings,
        outputs,
        &mut HeldBlastn::default(),
    )?;
    // NCBI reference (598d8ae6): c++/src/app/blast/blastn_app.cpp:201-214
    // NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:856-860
    // The query's data loaders are those of the subjects (`SDataLoaderConfig`; the BLAST
    // database of a database search is added only to the loaders' databases). The position
    // is taken on the opened file, before it is read (`stream_is_empty`). When the subjects
    // were read from standard input too, `cin` has reached its end (a failed stream), so
    // NCBI gets no position for the query either, and its reader is at its end: no query
    // batch is read.
    let shared_standard_input =
        args.query.as_os_str() == "-" && args.subject_path().as_os_str() == "-";
    // EXPERIMENT (LOSAT_X_QSTREAM): what its rule reads (`x_query_stream::Rule`): the largest query
    // batch.
    let x_rule = x_query_stream::Rule {
        batch_letters: x_query_batch_letters(&args),
    };
    // EXPERIMENT (LOSAT_X_QSTREAM): whether the query file is read a second time, batch by batch
    // (a second handle on it, at the position its reader starts from), where the reports may be
    // written batch by batch (LOSAT_X_RPTSTREAM, unless it keeps them after the loop for a reason
    // known before the reading).
    let x_reports_streamed = !args.parse_deflines
        && x_rpt_stream::refused_before_reading(x_rpt_stream::switch_on(), &args, outputs)
            .is_none();
    let mut x_opening = x_query_stream::Opening::new(
        &args.query,
        &query_file,
        shared_standard_input,
        x_reports_streamed,
        x_rule,
    );
    let query_config = ReaderConfig::query(args.app().name(), false, settings.data_loaders)
        .with_record_files(crate::api::input::RecordFiles::new(
            args.archive.is_some(),
            args.strategy.is_some(),
        ))
        .with_parse_deflines(args.parse_deflines)
        .with_strand(&args.strand);
    let mut query_source = FastaInputSource::from_file(query_file, query_config);
    if subjects.is_some() {
        query_source.set_id_scope(args.id_scope.clone());
    }
    if !shared_standard_input && query_source.stream_is_empty() {
        outputs.diagnostics.write_all(
            format!("Warning: [{}] Query is Empty!\n", args.app().ncbi_name()).as_bytes(),
        )?;
        // NCBI returns from `Run` here, before its `PrintErrorArchive`: the message is not an
        // archive's.
        if let Some(handle) = &args.archive {
            handle.take_messages();
        }
        return Ok(());
    }
    // A database has no subject ranges (`-subject_loc` excludes `-db`).
    let no_placements = Placements::default();
    let (subjects, subject_ranges) = match (subjects, database.as_ref()) {
        (Some((subjects, ranges)), _) => (subjects, ranges),
        (None, Some(database)) => (
            Subjects::Database(database),
            SubjectRanges {
                placements: &no_placements,
                records: None,
            },
        ),
        (None, None) => unreachable!("`run` reads the subjects of a search without -db"),
    };
    // NCBI reference (598d8ae6): c++/src/app/blast/blastn_app.cpp:220-279
    // NCBI makes its formatter after `Query is Empty!` and before it reads the first batch of
    // queries (`make_formatter`): a search that ends there has read no query record.
    let formatter = make_formatter(&mut args, subjects, outputs)?;
    // EXPERIMENT (LOSAT_X_BNQPACK): whether the records read before the search move into a store
    // that the batch loop takes them out of (`x_query_drop::Rule`), decided before the reading so
    // that their letters are packed as they are read, and after the formatter, whose reads of the
    // database tell whether it has parsed Seq-ids (`BlastnDatabase::read_at_formatter`).
    let x_store_rule = x_query_drop::Rule {
        formats: &output_formats,
        query_range: query_range.is_some(),
        hit_records: outputs.hits.is_some(),
        strategy: args.strategy.is_some(),
        // A `-subject` record read under `-parse_deflines` can be found as a query too: its finds
        // are resolved before each batch's search (`resolve_subject_finds`; line RG-XT item X7-6),
        // and the batch keeps the letters of the queries found alone
        // (`SubjectFindRun::kept_letters`).
        found_queries: database
            .as_ref()
            .is_some_and(database::BlastnDatabase::parsed_seqids),
    }
    .acts();
    let x_store_acts = !x_opening.acts() && x_query_drop::on() && x_store_rule;
    // Line RG-KB item 7d: under -parse_deflines, the query file to read again where a
    // LOSAT_X_BNQPACK store no longer holds the earlier record of a repeated id
    // (`x_query_drop::Store::read_again`).
    let x_again = if x_store_acts {
        x_opening.again_for_repeats(query_config, args.id_scope.as_ref())
    } else {
        None
    };
    // Line RG-KB item 7d: under -parse_deflines with -subject, NCBI's scope holds every query
    // record of the run (`QueryScopeSpan::Run`), so a later record's repeat reads any of them. A
    // query input that cannot be read again (standard input, a pipe) keeps the parts/packed store
    // on and keeps only the records that a later record repeats (`repeated_earlier_in_parts` /
    // `query_batch::repeated_earlier`, below) so runs without repeated ids stay on `BNQPARTS`
    // without extra unpacking or record copies.
    let x_keeps_repeated =
        x_store_acts && x_again.is_none() && args.parse_deflines && database.is_none();
    // NCBI reference (598d8ae6): c++/src/app/blast/blastn_app.cpp:258-279
    // NCBI writes its prolog before it reads the first batch of queries: the records are read
    // after it (`search_after_formatter`, `CliQueries::read`).
    search_after_formatter(
        args,
        formatter,
        QueryInputs::Cli(Box::new(CliQueries {
            opening: x_opening,
            source: query_source,
            config: query_config,
            store_acts: x_store_acts,
            again: x_again,
            keeps_repeated: x_keeps_repeated,
        })),
        Ranges {
            query: query_range,
            subjects: subject_ranges,
        },
        subjects,
        outputs,
        output_formats,
        None,
    )
}

/// The command line's query input as `search_cli` leaves it to the search, which reads it after
/// the prolog (`search_after_formatter`), as NCBI reads its first batch of queries after
/// `PrintProlog`: the reader made of the file after its `IsIStreamEmpty`, its configuration, and
/// what `search_cli` decided of the reading after the formatter: EXPERIMENT (LOSAT_X_QSTREAM)
/// whether the batches read the file (`opening`), EXPERIMENT (LOSAT_X_BNQPACK) whether the records
/// move into a store (`store_acts`), and line RG-KB item 7d's file read again for the earlier
/// records of repeated ids (`again`) or the store's keeping of them (`keeps_repeated`).
struct CliQueries {
    opening: x_query_stream::Opening,
    source: FastaInputSource<crate::blastinput::input_files::InputFile>,
    config: ReaderConfig,
    store_acts: bool,
    again: Option<x_query_stream::QueryFileAgain>,
    keeps_repeated: bool,
}

/// The queries of `search_after_formatter`: the command line's input, read there after the
/// prolog (`CliQueries::read`), or the records that `search`'s callers read before, with how
/// their reading ended.
enum QueryInputs<'q> {
    Cli(Box<CliQueries>),
    Read(SearchQueries<'q>, QueryReading),
}

/// The queries that `CliQueries::read` read, held for the search (`queries`).
struct ReadQueries {
    records: Vec<FastaRecord>,
    /// EXPERIMENT (LOSAT_X_QSTREAM): the store, acting or not, held to the end of the search for
    /// its summary line (`x_query_stream::Store`'s `Drop`, with LOSAT_X_STATS).
    stream: x_query_stream::Store,
    /// EXPERIMENT (LOSAT_X_BNQPACK): the store that the batch loop takes the records out of.
    taken: Option<x_query_drop::Store<'static>>,
}

impl ReadQueries {
    /// The queries of the search: streamed, taken out of their store, or the records.
    fn queries(&self) -> SearchQueries<'_> {
        if self.stream.acts() {
            SearchQueries::Streamed(&self.stream)
        } else if let Some(taken) = &self.taken {
            SearchQueries::Taken(taken)
        } else {
            SearchQueries::Records(&self.records)
        }
    }
}

impl CliQueries {
    /// Reads the queries (`range`, `-query_loc`; `threads`, `-num_threads`), after the prolog
    /// (`search_after_formatter`).
    fn read(
        self,
        range: Option<&SequenceRange>,
        threads: usize,
    ) -> Result<(ReadQueries, QueryReading)> {
        let CliQueries {
            opening: mut x_opening,
            source: mut query_source,
            config: query_config,
            store_acts: x_store_acts,
            again: x_again,
            keeps_repeated: x_keeps_repeated,
        } = self;
        // NCBI reference (598d8ae6): c++/src/app/blast/blastn_app.cpp:277-279
        // The records are read here, and their messages are written batch by batch
        // (`run_in_pool`). What ends the reading (the end of the input, an `eEOF`, a reader
        // error or LOSAT's rejection of a Seq-id line) comes in the batch that NCBI reads it in,
        // after the reports of the batches before (`run_in_pool`).
        // Diagnostic (LOSAT_TIMING): the query FASTA for the common line (utils/xtiming.rs). No
        // NCBI counterpart.
        let t_read_fasta = crate::utils::xtiming::clock();
        // EXPERIMENT (LOSAT_X_QSTREAM): with the switch acting this keeps the open query source
        // for one-pass batch-by-batch reading (or scans parts in parallel for files >= MIN_BYTES
        // at 2+ threads; `x_query_stream`).
        let mut x_packed = Vec::new();
        // EXPERIMENT (LOSAT_X_BNQPARTS): the parts of the store, and whether they were read in
        // parts.
        let mut x_parts = None;
        let mut x_parts_read_in_parts = false;
        let (records, end, x_store) = if x_opening.acts() {
            let (store, end) =
                x_query_stream::Store::read(x_opening, query_source, query_config, range, threads)?;
            (Vec::new(), end, store)
        } else if x_store_acts && x_query_drop::parts_on() {
            // EXPERIMENT (LOSAT_X_BNQPARTS): the records read into the parts of the store, on
            // the search's threads where the file can be cut into parts (each part read to its
            // end: the reading ended at the end), else by the search's reader.
            let (parts, end) = match x_opening.store_parts(query_config, threads) {
                Some(parts) => {
                    x_parts_read_in_parts = true;
                    (parts, QueryEnd::Input)
                }
                None => x_query_drop::read_parts(&mut query_source, query_config.id_prefix),
            };
            drop(query_source);
            x_parts = Some(parts);
            (Vec::new(), end, x_query_stream::Store::off(x_opening))
        } else if x_store_acts {
            let (QueryRecords { records, end }, packed) =
                crate::blastinput::fasta_reader::x_read_queries_packed(&mut query_source);
            drop(query_source);
            x_packed = packed;
            (records, end, x_query_stream::Store::off(x_opening))
        } else {
            let QueryRecords { records, end } = read_queries(&mut query_source);
            drop(query_source);
            (records, end, x_query_stream::Store::off(x_opening))
        };
        crate::utils::xtiming::add(crate::utils::xtiming::Phase::ReadFasta, t_read_fasta);
        let reading = match end {
            QueryEnd::Input => QueryReading::End,
            QueryEnd::EofError => QueryReading::BlankLines,
            QueryEnd::Error { error, warnings } => QueryReading::Error { error, warnings },
        };
        // EXPERIMENT (LOSAT_X_BNQPACK): where no report reads the queries' letters, the records
        // read before the search move into a store that the batch loop takes them out of, so a
        // batch can drop its letters once it has encoded them (`x_query_drop.rs`). The reach of
        // the switch is recorded here, after the reading, for the searches that reach it.
        if !x_store.acts() && x_query_drop::on() {
            crate::utils::xreach::x_reach!("LOSAT_X_BNQPACK", x_store_acts);
        }
        // Line RG-KB item 7d: the earlier records of repeated ids that the store's later batches
        // read: read again from a regular query file, else kept as the loop takes them (none in a
        // run without repeated ids).
        let x_earlier = match x_again {
            Some(again) => Some(EarlierRecords::read_again(Box::new(
                move |wanted: &[usize]| again.records(wanted),
            ))),
            None if x_keeps_repeated && x_store_acts => {
                let listed = match &x_parts {
                    Some(parts) => x_query_drop::repeated_earlier_in_parts(parts),
                    None => crate::blastinput::query_batch::repeated_earlier(&records, "BLASTN"),
                };
                Some(EarlierRecords::held(Keep::Listed(listed)))
            }
            None => None,
        };
        let (records, taken) = if x_store.acts() {
            (records, None)
        } else if let Some(parts) = x_parts {
            let store = x_query_drop::Store::from_parts(
                parts,
                query_config.id_prefix,
                x_parts_read_in_parts,
            );
            (records, Some(store.with_earlier(x_earlier)))
        } else if x_store_acts {
            let store = x_query_drop::Store::new(records, x_packed);
            (Vec::new(), Some(store.with_earlier(x_earlier)))
        } else {
            (records, None)
        };
        Ok((
            ReadQueries {
                records,
                stream: x_store,
                taken,
            },
            reading,
        ))
    }
}

/// The query range, read by NCBI's query options handler: after the filtering handler
/// (`-dust`), before the formatting handler and the check of the options.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blastn_args.cpp:100-102
/// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:1995-1999
/// An imported strategy's query range stands for `-query_loc`'s (`import::apply`).
fn parse_query_range(args: &BlastnArgs) -> Result<Option<SequenceRange>> {
    match args.import.as_ref().and_then(|import| import.query_range) {
        Some(range) => Ok(Some(range)),
        None => parse_optional_range(args.query_loc.as_deref(), RangeRole::Query),
    }
}

/// The ranges of a search: the query range as given, and the subjects' ranges.
struct Ranges<'a> {
    query: Option<SequenceRange>,
    subjects: SubjectRanges<'a>,
}

/// Where each subject's searched letters lie in its record, and the records as read
/// (with `-subject_loc`; the report shows their lowercase letters).
#[derive(Clone, Copy)]
struct SubjectRanges<'a> {
    placements: &'a Placements,
    records: Option<&'a [FastaRecord]>,
}

/// The ranges as the report uses them: the query input and the subjects' ranges.
struct ReportRanges<'a> {
    queries: &'a QueryInput,
    subjects: SubjectRanges<'a>,
}

/// NCBI's error for a subject file without records, raised when it reads the subjects
/// (the first option handler, `run`).
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/api/objmgr_query_data.cpp:375-380
/// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.hpp:225-227
pub(crate) fn check_subjects_not_empty<R>(subjects: &[R]) -> Result<()> {
    if subjects.is_empty() {
        return Err(crate::blastinput::app::engine_error(
            "Empty CBlastQueryVector",
        ));
    }
    Ok(())
}

/// The report of the CLI's `-outfmt`, read as NCBI reads it before its option handlers run
/// (`run`; `blastinput/app.rs` `app::early_format_choice`, `report_format`). A format that
/// NCBI itself rejects later has no report: the run stops at NCBI's error, the formatting
/// handler's in `process_options` (AIRR rearrangement, FASTA) or the XInclude formats' in
/// `search` (13 and 14 to standard output). Nor has a value that does not parse where the argv
/// names a search strategy file (`strategy`): the formatting handler reads it again
/// (`process_options`) and fails there, after the query options.
fn cli_output_formats(
    outfmt: impl AsRef<[u8]>,
    out: Option<&std::path::Path>,
    strategy: bool,
) -> Result<Vec<BlastnOutputFormat>> {
    output_formats_of(&app::early_format_choice(outfmt, strategy)?, out)
}

/// The report of the choice `choice` that `app::early_format_choice` read (`cli_output_formats`):
/// none for one that NCBI itself rejects later, nor for one it left to the formatting handler.
fn output_formats_of(
    choice: &app::EarlyFormat,
    out: Option<&std::path::Path>,
) -> Result<Vec<BlastnOutputFormat>> {
    let Some(choice) = choice.parsed() else {
        return Ok(Vec::new());
    };
    app::report_format(choice, Program::Blastn, out)?
        .map(|format| BlastnOutputFormat::of(format, choice))
        .into_iter()
        .collect()
}

/// The requested output formats of `run_local`, each read as the CLI reads its single
/// `-outfmt` (`cli_output_formats`; `strategy`: the argv names a search strategy file): NCBI's
/// parse and LOSAT's refusals, before `-out` is opened. A format without a report
/// (`app::report_format`: one that NCBI rejects later) is left out, as on the command line: NCBI's
/// formatting handler rejects it after `-out` is opened (`process_options`), or `search` (the
/// XInclude formats without a file). `out`: the file of `api::run_to_file`, or the `-out` of the
/// caller's receiver of the side files of a format (`FormatOutput::side_out`).
fn parse_output_formats<'a, O: AsRef<[u8]>>(
    formats: impl IntoIterator<Item = (O, Option<&'a std::path::Path>)>,
    strategy: bool,
) -> Result<Vec<BlastnOutputFormat>> {
    let mut output_formats = Vec::new();
    for (outfmt, out) in formats {
        output_formats.extend(cli_output_formats(outfmt, out, strategy)?);
    }
    Ok(output_formats)
}

/// NCBI's processing of the options after the query and the output are opened
/// (`SetOptions`): the formatting handler (its errors for the formats of other programs,
/// then its few-matches warning), and the check of the options.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:2874-2886
/// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:2975-2977
/// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:3636
/// The hit list size is the -max_target_seqs value, or 500 when it is omitted.
fn process_options(args: &mut BlastnArgs, outputs: &mut ReportOutputs<'_>) -> Result<()> {
    // The formatting handler comes after the query options handler (blastn_args.cpp:100-105).
    let mut outfmts = Vec::with_capacity(outputs.formats.len());
    for format in &outputs.formats {
        let choice = app::parse_formatting_string(format.outfmt)?;
        app::formatting_handler_check_of_run(&choice, args.app(), Program::Blastn)?;
        outfmts.push(choice.number);
    }
    args.html_links = app::html_links(
        args.html,
        crate::report::archive::options::RequestKind::from(args.app()),
        crate::report::archive::options::RequestKind::Blastn,
        args.database_name().as_deref(),
        &outfmts,
    )?;
    // The hit list size and the counts of the pairwise report, with the formatting
    // handler's warnings (`ExtractAlgorithmOptions`), once for the run: those of the first
    // format, and the archive saves those of the archive alone (`HandlerLines`).
    let (counts, lines) = crate::algorithm::blastn::scoring::report_counts_of(args, &outfmts)?;
    args.report_counts = counts;
    crate::report::archive::read::import::ImportRun::write_handler_lines(
        args.import.as_ref(),
        &lines,
        &mut *outputs.diagnostics,
        args.archive.as_ref(),
    )?;
    // The index arguments' error and the warnings for the options that an imported strategy
    // replaces come after the formatting handler's (`ImportRun::after_database`).
    crate::report::archive::read::import::ImportRun::after_database(
        args.import.as_ref(),
        &mut *outputs.diagnostics,
    )?;
    check_scoring_options(args)
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:429-467
// NCBI formats one result set without searching again; several requested formats
// are several CBlastFormat printers over the same result set.
/// Runs one BLASTN search over already parsed records and writes every requested
/// output format from the same result (the shared entry of the CLI, web ABI v1 and
/// v2).
///
/// Each requested `-outfmt` is parsed as on the command line, before the search starts.
/// No BLASTN search option depends on the output formats it supports (6 and 7). The
/// `-query` and `-subject` values of `args` are used only as display names. The hit
/// records (`ReportOutputs::hits`) are not produced yet.
///
/// The BLAST archive (outfmt 11) writes each record's DefLine as the reader kept it
/// (`ReaderConfig::with_defline(true)`). Records without a kept defline get `>` and their
/// title, which differs from NCBI for a defline with extra spaces or control bytes.
pub fn run_local(
    args: BlastnArgs,
    query_records: &[FastaRecord],
    query_end: &crate::api::QueryEnd,
    subject_records: &[FastaRecord],
    outputs: &mut ReportOutputs<'_>,
) -> Result<()> {
    run_local_letters(
        args,
        query_records,
        query_end,
        subject_records,
        None,
        outputs,
    )
}

/// `run_local` of records whose letters are in `packed` (`blastinput::packed_records`: the
/// `sequence` of every record is then empty), or in the records (`None`).
pub(crate) fn run_local_letters(
    mut args: BlastnArgs,
    query_records: &[FastaRecord],
    query_end: &crate::api::QueryEnd,
    subject_records: &[FastaRecord],
    packed: Option<PackedSides<'_>>,
    outputs: &mut ReportOutputs<'_>,
) -> Result<()> {
    // The warnings of an imported strategy, as the command line's import posts them before its run.
    crate::report::archive::read::import::ImportRun::post_warnings(
        args.import.as_ref(),
        &mut *outputs.diagnostics,
    )?;
    // NCBI's options factory checks the task first (`TaskParser::check`); the command line's
    // parser has checked it, a caller of `run_local` has not.
    crate::algorithm::blastn::args::BLASTN_TASK.check(&mut args.task)?;
    // The BLAST archive (outfmt 11) among the formats: its request and a diagnostics stream
    // that saves the messages.
    let archive_requested = outputs.formats.iter().any(|format| {
        app::parse_formatting_string(format.outfmt)
            .is_ok_and(|choice| choice.number == app::output_format::ARCHIVE_FORMAT)
    });
    // The archive shares the options handle of the run's search strategy (LOSAT Web's
    // `-export_search_strategy`, `web_adapter::give_strategy`), as on the command line (`run`).
    if archive_requested && args.db.is_none() {
        QueryStrand::parse(&args.strand)?;
        args.archive = archive::handle_for(
            &args,
            args.dust_filtering.as_deref(),
            true,
            &crate::report::archive::strategy::options_of(args.strategy.as_ref()),
        )
        .map(|handle| outputs.with_archive_outfmt(handle));
    }
    let archive = args.archive.clone();
    let strategy = args.strategy.clone();
    let no_query = query_records.is_empty() && query_end.is_input();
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
                packed,
                outputs,
            )
        },
    )
}

fn run_local_formats(
    mut args: BlastnArgs,
    query_records: &[FastaRecord],
    query_end: &crate::api::QueryEnd,
    subject_records: &[FastaRecord],
    packed: Option<PackedSides<'_>>,
    outputs: &mut ReportOutputs<'_>,
) -> Result<()> {
    // `run_local` searches subject records (the library, `api::run`; the WebAssembly adapter,
    // `web/adapter`; ABI v1, which refuses `-db` earlier: `parse_blastn_args` in `web_api.rs`);
    // a `-db` search runs through `run_local_database` (or the command line's `run`).
    if args.db.is_some() {
        anyhow::bail!(crate::api::local_blast::RUN_LOCAL_DB_REFUSAL);
    }
    // The counts file of `-window_masker_db` is read through the caller's counts source
    // (`BlastnArgs::window_masker_counts`: `api::run` gives `FileCounts`; `web/adapter` gives
    // its registered counts files); a caller of `run_local` that sets none has no counts
    // source; ABI v1 refuses `-window_masker_db` earlier (`parse_blastn_args` in `web_api.rs`).
    if args.window_masker_db.is_some() && args.window_masker_counts.is_none() {
        anyhow::bail!(
            "-window_masker_db (a WindowMasker counts file) needs its counts source set before calling run_local (BlastnArgs::window_masker_counts)"
        );
    }
    // The counts file of `-window_masker_taxid` (non-zero) is looked up through the caller's
    // registry (`BlastnArgs::window_masker_registry`, from the run's settings) and counts
    // source (`BlastnArgs::window_masker_counts`: `api::run` gives `FileCounts`; `web/adapter`
    // gives its registered counts files); a caller of `run_local` that omits either cannot
    // resolve the taxid; ABI v1 refuses `-window_masker_taxid` earlier (`parse_blastn_args` in
    // `web_api.rs`).
    if args.window_masker_taxid.is_some_and(|taxid| taxid != 0)
        && (args.window_masker_registry.is_none() || args.window_masker_counts.is_none())
    {
        anyhow::bail!(
            "-window_masker_taxid (a directory of WindowMasker counts files) needs its registry and counts source set before calling run_local (BlastnArgs::window_masker_registry, BlastnArgs::window_masker_counts)"
        );
    }
    // The database of `-filtering_db` is looked up with the caller's settings (the library gives
    // them, `api::run`; the WebAssembly adapter, `web_adapter::resolve_blastn_repeat_filter`);
    // a caller of `run_local` that has not resolved it (`BlastnArgs::resolve_repeat_filter`) has
    // no repeat search; ABI v1 refuses the option earlier (`parse_blastn_args` in `web_api.rs`).
    if args.filtering_db.is_some() && args.repeat_filter.is_none() {
        anyhow::bail!(
            "-filtering_db (a BLAST database of repeats) needs its repeat filter resolved with the run's settings (BlastnArgs::resolve_repeat_filter)"
        );
    }
    // The command line has checked `-strand` when it read it (NCBI's argument reader); a caller of
    // `run_local` has not.
    QueryStrand::parse(&args.strand)?;
    let output_formats = parse_output_formats(
        outputs
            .formats
            .iter()
            .map(|format| (format.outfmt, format.side_out(args.out.as_deref()))),
        args.export_search_strategy.is_some(),
    )?;
    // The thread count is checked before the inputs are read, as on the command line (`run`).
    crate::utils::threading::validate_threads(args.num_threads)?;
    // The subject range and its record checks come where NCBI reads the subjects (`run`):
    // the messages of each record read, up to a record whose range starts past its end.
    let subject_range = parse_optional_range(args.subject_loc.as_deref(), RangeRole::Subject)?;
    // Packed subjects are searched as they are, but a range cuts records with their letters, and
    // the archive and the search strategy write every subject record (`read_cli_subjects`).
    let mut packed_subjects = packed.and_then(|packed| packed.subject);
    let unpacked_subjects = packed_subjects
        .take_if(|_| subject_range.is_some() || args.archive.is_some() || args.strategy.is_some())
        .map(|side| side.unpacked_subjects(subject_records));
    let subject_records = unpacked_subjects.as_deref().unwrap_or(subject_records);
    for record in &subject_records[..subjects_read(subject_records, subject_range.as_ref())] {
        outputs.diagnostics.write_all(&record.warnings)?;
    }
    let ranged_subjects = cut_subjects(subject_records, subject_range.as_ref())?;
    let (searched_subjects, subject_placements) = match &ranged_subjects {
        Some((records, placements)) => (records.as_slice(), placements.clone()),
        None => (subject_records, Placements::default()),
    };
    check_subjects_not_empty(searched_subjects)?;
    // `-out` (`run_to_file`) is made where the command line opens it (`run`).
    outputs.open_out()?;
    args.resolve_dust()?;
    args.resolve_window_masker()?;
    let query_range = parse_query_range(&args)?;
    process_options(&mut args, outputs)?;
    // The taxonomy database of the reports, where the command line asks (`open_search_database`).
    let setting = args.taxdb_setting.take();
    subject_taxonomy(&mut args, setting.as_ref(), &output_formats);
    let queries = LocalQueries {
        records: query_records,
        packed: packed.and_then(|packed| packed.query),
    };
    let queries = queries.for_search(&args, query_range.as_ref(), outputs, &output_formats, false);
    search(
        args,
        queries.as_search_queries(),
        query_end.reading(),
        Ranges {
            query: query_range,
            subjects: SubjectRanges {
                placements: &subject_placements,
                records: ranged_subjects.is_some().then_some(subject_records),
            },
        },
        Subjects::Records(SubjectLetters::new(
            searched_subjects,
            packed_subjects.map(|side| side.letters),
        )),
        outputs,
        output_formats,
        None,
    )
}

// NCBI reference (598d8ae6): c++/src/app/blast/blastn_app.cpp:191-197
// NCBI reference (598d8ae6): c++/src/app/blast/blastn_app.cpp:327-332
/// Runs one BLASTN search of the records `query_records`, whose letters are in `packed`
/// (`blastinput::packed_records`: the `sequence` of every record is then empty) or in the records
/// (`None`), against the database of `args` and writes every requested output format from the same
/// result (the library API's entry; the command line's is `run`). `settings` are the NCBI
/// application settings, which find the database. The steps are `run`'s and `search_cli`'s, in
/// their order; what differs is what they read: the records are read already, and the outputs are
/// the caller's. An archive (outfmt 11) ends as the command line's does: an error archive follows
/// a failure and messages that no archive carried.
/// Outfmt 5 and the formats whose scope holds one query batch are searched apart where a later
/// batch reads a record that meets an earlier batch's (`ReportOutputs::search_spans_apart`).
/// The searches of one run (a library call or a run of LOSAT Web) share their
/// database (`held`, `api::held`): every search of the run reads the database that its first
/// opened, or that the mixer's size opened (`HeldBlastn::total_length`).
pub(crate) fn run_local_database(
    args: BlastnArgs,
    query_records: &[FastaRecord],
    packed: Option<PackedSide<'_>>,
    query_end: &crate::api::QueryEnd,
    settings: crate::blastinput::ncbi_environment::ApplicationSettings,
    held: &mut HeldBlastn,
    outputs: &mut ReportOutputs<'_>,
) -> Result<()> {
    let queries = LocalQueries {
        records: query_records,
        packed,
    };
    // Outfmt 5 and the formats of one batch's scope read the queries apart where a later batch
    // meets an earlier batch's query (line RG-XT item X7-2h V1). Every search reads the call's
    // database (`held`), which the mixer's first size opened or the first search opens.
    let held = std::cell::RefCell::new(held);
    outputs.search_spans_apart(
        (args, settings),
        |(args, settings)| {
            crate::blastinput::query_batch::BatchCount::later_batch_meets_earlier(
                "BLASTN",
                args.parse_deflines,
                query_records,
                crate::report::archive::read::import::ImportRun::query_range_of(
                    args.import.as_ref(),
                    args.query_loc.as_deref(),
                ),
                || {
                    let name = args.database_name().unwrap_or_default();
                    QueryBatchSizes::of_database(args, &name, settings, &mut held.borrow_mut())
                },
            )
        },
        |(args, _)| {
            crate::report::archive::strategy::StrategyExport::later_search(&mut args.strategy)
        },
        |(args, settings), outputs| {
            search_formats_database(
                args,
                queries,
                query_end,
                settings,
                &mut held.borrow_mut(),
                outputs,
            )
        },
    )
}

/// `run_local_database` of the formats of one search, which reads the call's database (`held`,
/// `open_search_database`).
fn search_formats_database(
    mut args: BlastnArgs,
    queries: LocalQueries<'_>,
    query_end: &crate::api::QueryEnd,
    settings: crate::blastinput::ncbi_environment::ApplicationSettings,
    held: &mut HeldBlastn,
    outputs: &mut ReportOutputs<'_>,
) -> Result<()> {
    // The warnings of an imported strategy, as the command line's import posts them before its run.
    crate::report::archive::read::import::ImportRun::post_warnings(
        args.import.as_ref(),
        &mut *outputs.diagnostics,
    )?;
    // NCBI's options factory checks the task first (`TaskParser::check`); the command line's
    // parser has checked it, a caller of `run_local` has not.
    crate::algorithm::blastn::args::BLASTN_TASK.check(&mut args.task)?;
    // The command line has checked `-strand` when it read it (NCBI's argument reader); a caller of
    // `run_local` has not.
    QueryStrand::parse(&args.strand)?;
    let output_formats = parse_output_formats(
        outputs
            .formats
            .iter()
            .map(|format| (format.outfmt, format.side_out(args.out.as_deref()))),
        args.export_search_strategy.is_some() || args.import.is_some(),
    )?;
    // The archive shares the options handle of the run's search strategy (LOSAT Web's
    // `-export_search_strategy`, `web_adapter::give_strategy`), as on the command line (`run`).
    args.archive = archive::handle_for(
        &args,
        args.dust_filtering.as_deref(),
        output_formats.contains(&BlastnOutputFormat::Archive),
        &crate::report::archive::strategy::options_of(args.strategy.as_ref()),
    )
    .map(|handle| outputs.with_archive_outfmt(handle));
    crate::utils::threading::validate_threads(args.num_threads)?;
    let archive = args.archive.clone();
    let strategy = args.strategy.clone();
    let no_query = queries.records.is_empty() && query_end.is_input();
    outputs.run_records(
        args,
        strategy.as_ref(),
        archive.as_ref(),
        no_query,
        |args, outputs| {
            search_database(
                args,
                queries,
                query_end,
                output_formats,
                settings,
                outputs,
                None,
                &mut *held,
            )
        },
    )
}

/// The repeat search of blastn's `-filtering_db` (`repeat_filter`): `args` (the search's options,
/// `RepeatFilter::search_args`) over `query_records` against the filter's database, in `pool`, the
/// pool of the search whose queries it masks, without a report: the hit lists, as the search hands
/// them to a library caller (`ReportOutputs::hits`). Its messages are dropped, as NCBI reads only
/// the alignments of its search of the repeats, and nothing that only a formatter reads is read
/// (`BlastnArgs::hits_only`: NCBI's search of the repeats has no formatter). An exception of NCBI's
/// search is `RepeatError::Posted`, its message: an error of the database reader where the
/// database is opened or in the search, and the stop of a batch that the search's set-up finds
/// without a valid query (`BLAST engine error: `, `CBlastException` eSetup).
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/api/repeats_filter_cxx.cpp:374-399
pub(crate) fn repeat_search_hits(
    args: BlastnArgs,
    query_records: &[FastaRecord],
    filter: &super::super::repeat_filter::RepeatFilter,
    pool: &crate::utils::threading::SearchPool<'_>,
) -> std::result::Result<Vec<Arc<Vec<PairwiseHit>>>, super::super::repeat_filter::RepeatError> {
    use super::super::repeat_filter::RepeatError;
    // The search's `CSeqDB`, without a list, meets the errors of the alias files' counts where it
    // opens the database (`common::database::restrict_database`). The first repeat search takes the
    // opening made before the threads started, its error too (`RepeatFilter::open_before_threads`);
    // the search reads the opening checked here. It closes at the end of this search, as with
    // NCBI's `CLocalBlast` of each batch: the search's scan needs its files' places.
    let name = crate::utils::os_bytes::os_str_bytes(filter.database());
    let opened = filter.take_opening().unwrap_or_else(|| {
        crate::algorithm::common::database::open_search_database(
            &name,
            crate::seqdb::SeqType::Nucleotide,
            filter.settings(),
        )
    });
    let mut held = HeldBlastn::default();
    let failed = match opened {
        Ok(database) => match database.check_alias_values() {
            Ok(()) => {
                held.hand_opening(crate::seqdb::db_argument_name_bytes(&name), Ok(database));
                None
            }
            Err(error) => Some(error),
        },
        Err(error) => Some(error),
    };
    if let Some(error) = failed {
        // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_setup_cxx.cpp:632-639
        // The set-up of each query posts the exception's `GetMsg()`.
        match (error.ncbi_exception(), error.ncbi_message()) {
            (Some(exception), _) => return Err(RepeatError::Posted(exception.get_msg().to_vec())),
            (None, Some(text)) => return Err(RepeatError::Posted(text)),
            (None, None) => {}
        }
    }
    // The search writes a tabular report, which nothing reads (as the library's batches do,
    // `api::batches`): the hits come from the hit lists.
    let mut diagnostics: Vec<u8> = Vec::new();
    let mut report = std::io::sink();
    let mut collected: Vec<Arc<Vec<PairwiseHit>>> = Vec::new();
    let result = {
        let mut on_hits = |hits| collected.push(hits);
        let mut outputs = ReportOutputs {
            other_outfmts: &[],
            html_posts: None,
            formats: vec![crate::api::local_blast::FormatOutput {
                outfmt: b"6",
                refusal: crate::api::local_blast::FormatRefusal::FailsCall,
                sink: crate::api::local_blast::OutputSink::Writer(&mut report),
            }],
            diagnostics: &mut diagnostics,
            later_warnings: None,
            hits: Some(&mut on_hits),
            observer: None,
        };
        parse_output_formats(std::iter::once(("6", None)), false).and_then(|output_formats| {
            search_database(
                args,
                // The records of a batch, which hold their letters.
                LocalQueries {
                    records: query_records,
                    packed: None,
                },
                // The repeat search's queries are the batch's records, read whole.
                &crate::api::QueryEnd::Input,
                output_formats,
                filter.settings().clone(),
                &mut outputs,
                Some(pool),
                &mut held,
            )
        })
    };
    result.map_err(|error| match error.downcast::<crate::cli::NativeError>() {
        // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_setup_cxx.cpp:632-639,650-651
        // The search's set-up that finds no valid query stops with its messages, which the
        // command line writes after its prefix (`ENGINE_ERROR`, NCBI's `BLAST engine error:`).
        // An exception of the database reader in the search (`DATABASE_ERROR`, NCBI's `BLAST
        // Database error:`, which the command line writes with its `GetMsg()`), such as a
        // traceback that cannot read a subject's ambiguity data, leaves the search to the
        // set-up of each query, which posts its `GetMsg()`.
        Ok(native) => {
            let posted = |prefix: &str, exit: i32| {
                native
                    .message
                    .strip_prefix(prefix.as_bytes())
                    .and_then(|text| text.strip_prefix(b" "))
                    .and_then(|text| text.strip_suffix(b"\n"))
                    .filter(|_| native.exit == exit)
                    .map(<[u8]>::to_vec)
            };
            match posted(ENGINE_ERROR, 3).or_else(|| posted(crate::wording::DATABASE_ERROR, 2)) {
                Some(text) => RepeatError::Posted(text),
                None => RepeatError::Search(native.into()),
            }
        }
        Err(error) => RepeatError::Search(error),
    })?;
    Ok(collected)
}

/// `run_local_database` from the taxid or seqid list on, in the pool `within` when one is given
/// (`repeat_search_hits`), reading the database of the run `held` (`open_search_database`), to
/// which it gives the database back after the search (`HeldDatabase::search_opened`).
#[allow(clippy::too_many_arguments)]
fn search_database(
    mut args: BlastnArgs,
    queries: LocalQueries<'_>,
    query_end: &crate::api::QueryEnd,
    output_formats: Vec<BlastnOutputFormat>,
    settings: crate::blastinput::ncbi_environment::ApplicationSettings,
    outputs: &mut ReportOutputs<'_>,
    within: Option<&crate::utils::threading::SearchPool<'_>>,
    held: &mut HeldBlastn,
) -> Result<()> {
    // The handler of the database arguments reads the list before the other handlers (`run`).
    let list = held.list(
        args.database_name().as_deref(),
        &mut *outputs.diagnostics,
        args.archive.as_ref(),
        |writes| {
            args.db_filter
                .resolve(&settings, args.app().ncbi_name(), writes)
        },
    )?;
    // `-out` (`run_to_file`) is made where the command line opens it (`run`).
    outputs.open_out()?;
    args.resolve_dust()?;
    args.window_masker_registry = Some(settings.window_masker_registry.clone());
    args.resolve_window_masker()?;
    args.resolve_repeat_filter(&settings);
    let query_range = parse_query_range(&args)?;
    process_options(&mut args, outputs)?;
    let database = open_search_database(
        &mut args,
        list.as_ref(),
        &output_formats,
        &settings,
        outputs,
        &mut *held,
    )?
    .ok_or_else(app::missing_subject_error)?;
    let queries = queries.for_search(&args, query_range.as_ref(), outputs, &output_formats, true);
    let no_placements = Placements::default();
    held.search_opened(database, |database| {
        search(
            args,
            queries.as_search_queries(),
            query_end.reading(),
            Ranges {
                query: query_range,
                subjects: SubjectRanges {
                    placements: &no_placements,
                    records: None,
                },
            },
            Subjects::Database(database),
            outputs,
            output_formats,
            within,
        )
    })
}

/// The query records of a library call: they hold their letters, or `packed` does
/// (`blastinput::packed_records`: the `sequence` of every record is then empty).
#[derive(Clone, Copy)]
struct LocalQueries<'a> {
    records: &'a [FastaRecord],
    packed: Option<PackedSide<'a>>,
}

impl<'a> LocalQueries<'a> {
    // No NCBI counterpart: the form of the records in memory.
    /// The queries as the search of `formats` holds them. Packed records are unpacked batch by
    /// batch (`x_query_drop::Store::of_set`), the batches with their letters where a report reads
    /// them after the search (`x_query_drop::Rule`), and all of them here where the search reads
    /// the records of the run at once: to cut them to `query_range`, and with a caller's ids in
    /// outfmt 5 against a database, which finds a query of any batch for a sequence and reads the
    /// ids of the batches before by the reader's numbers where the loop takes the batches one by
    /// one (`check_batch_found_queries`).
    fn for_search(
        self,
        args: &BlastnArgs,
        query_range: Option<&SequenceRange>,
        outputs: &ReportOutputs<'_>,
        formats: &[BlastnOutputFormat],
        database: bool,
    ) -> HeldQueries<'a> {
        let Some(side) = self.packed else {
            return HeldQueries::Records(self.records);
        };
        let run_ids = database && formats.contains(&BlastnOutputFormat::Xml);
        if query_range.is_some() || (run_ids && side.has_pushed()) {
            return HeldQueries::Unpacked(side.unpacked_queries(self.records));
        }
        let drops_letters = x_query_drop::Rule {
            formats,
            query_range: false,
            hit_records: outputs.hits.is_some(),
            strategy: args.strategy.is_some(),
            // Whether the database has parsed Seq-ids is read later (`make_formatter`).
            found_queries: database,
        }
        .acts();
        let store = x_query_drop::Store::of_set(self.records, side, !drops_letters);
        HeldQueries::Packed(Box::new(store))
    }
}

/// The query records of a library call as its search holds them (`LocalQueries::for_search`).
enum HeldQueries<'a> {
    /// The caller's records, which hold their letters.
    Records(&'a [FastaRecord]),
    /// The caller's packed records with their letters.
    Unpacked(Vec<FastaRecord>),
    /// The store that the batch loop takes the caller's packed records out of.
    Packed(Box<x_query_drop::Store<'a>>),
}

impl HeldQueries<'_> {
    fn as_search_queries(&self) -> SearchQueries<'_> {
        match self {
            HeldQueries::Records(records) => SearchQueries::Records(records),
            HeldQueries::Unpacked(records) => SearchQueries::Records(records),
            HeldQueries::Packed(store) => SearchQueries::Taken(store),
        }
    }
}

/// The queries of a search: records read before it, or EXPERIMENT (LOSAT_X_QSTREAM) a query file
/// whose batches read their records when the batch loop needs them (`x_query_stream`).
#[derive(Clone, Copy)]
enum SearchQueries<'a> {
    Records(&'a [FastaRecord]),
    Streamed(&'a x_query_stream::Store),
    /// EXPERIMENT (LOSAT_X_BNQPACK): records read before the search that the batch loop takes out
    /// of their store (`x_query_drop.rs`).
    Taken(&'a x_query_drop::Store<'a>),
}

/// The search of the records handed in by a caller of `run_local`, `run_local_formats` and
/// `run_local_database` (`queries`, read before): NCBI's `Query is Empty!` for records without a
/// record, then the formatter (`make_formatter`) and the search (`search_after_formatter`). The
/// command line makes its formatter and writes its prolog before it reads its queries
/// (`search_cli`, `CliQueries::read`).
#[allow(clippy::too_many_arguments)]
fn search(
    mut args: BlastnArgs,
    queries: SearchQueries<'_>,
    reading: QueryReading,
    ranges: Ranges<'_>,
    subjects: Subjects<'_>,
    outputs: &mut ReportOutputs<'_>,
    output_formats: Vec<BlastnOutputFormat>,
    within: Option<&crate::utils::threading::SearchPool<'_>>,
) -> Result<()> {
    // NCBI reads the subjects before the queries (`run`); the records are those of NCBI's
    // reader (`fasta_reader`; `run_local`'s callers read them so). The CLI has already
    // reported an empty query file (`search_cli`); the records of the other callers get NCBI's
    // warning for an input without records.
    if no_records(queries) && matches!(reading, QueryReading::Records) {
        outputs.diagnostics.write_all(
            format!("Warning: [{}] Query is Empty!\n", args.app().ncbi_name()).as_bytes(),
        )?;
        return Ok(());
    }
    let formatter = make_formatter(&mut args, subjects, outputs)?;
    search_after_formatter(
        args,
        formatter,
        QueryInputs::Read(queries, reading),
        ranges,
        subjects,
        outputs,
        output_formats,
        within,
    )
}

/// The records of `queries` that the search reads here: EXPERIMENT (LOSAT_X_QSTREAM) a streamed
/// search has none (its reading is never `Records`), and its query input comes from the lengths of
/// the first reading; EXPERIMENT (LOSAT_X_BNQPACK) a taken one has its records in its store, with
/// its query input.
fn search_records(queries: SearchQueries<'_>) -> &[FastaRecord] {
    match queries {
        SearchQueries::Records(records) => records,
        SearchQueries::Streamed(_) | SearchQueries::Taken(_) => &[],
    }
}

/// Whether `queries`, read before the search, has no record; a stream is read by the search.
fn no_records(queries: SearchQueries<'_>) -> bool {
    match queries {
        SearchQueries::Records(records) => records.is_empty(),
        SearchQueries::Taken(store) => store.lengths().is_empty(),
        SearchQueries::Streamed(_) => false,
    }
}

/// What the formatter leaves the search (`make_formatter`).
struct Formatter {
    /// The batch size of another running application (`app_query_batch_size`).
    app_batch_size: Option<u32>,
    /// The database's MegaBLAST index that `-use_index true` asks for
    /// (`mb_index::megablast_index`), checked with LOSAT's other limits (`search_after_formatter`).
    megablast_index: mb_index::MegablastIndex,
}

// NCBI reference (598d8ae6): c++/src/app/blast/blastn_app.cpp:220-258
/// The steps of a search from `Query is Empty!` to the point where NCBI reads its first batch of
/// queries: the batch size of another running application, the MegaBLAST index, NCBI's formatter
/// (`CBlastFormat`: the database masking and each name opened again, the `-db` list's sums, the
/// empty subjects' warnings), the check of the XInclude formats and the reads of the database
/// there (`BlastnDatabase::read_at_formatter`). None reads the queries: the command line reads
/// them after its prolog (`search_after_formatter`), as NCBI does; `search`'s callers read theirs
/// before.
fn make_formatter(
    args: &mut BlastnArgs,
    subjects: Subjects<'_>,
    outputs: &mut ReportOutputs<'_>,
) -> Result<Formatter> {
    // Another running application (TBLASTX's, running a BLASTN strategy) reads its batch size
    // here, after `Query is Empty!` and before anything of its formatter (`app_query_batch_size`).
    let app_batch_size = app_query_batch_size(args)?;
    // The database's MegaBLAST index that `-use_index true` asks for, after `Query is Empty!`
    // and before the formatter (`mb_index::megablast_index`); LOSAT's refusal of an index comes
    // with its other limits (`search_after_formatter`).
    let megablast_index = match subjects {
        Subjects::Database(database) => {
            mb_index::megablast_index(args, database, outputs.diagnostics)?
        }
        Subjects::Records(_) => mb_index::MegablastIndex::NotUsed,
    };
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:140-153 (cited at
    // `algorithm::common::database::open_names_at_formatter`)
    // The formatter resolves the database masking (`-db_soft_mask`, `-db_hard_mask`): its warning
    // (one diagnostic, which the archive saves as one message), then it opens each name of the
    // database again (its lines, its error: line D35-E1 step 3b), then the mask's details in each
    // (their database error), before its other work; the archive and the search strategy write
    // the result's program options.
    if let Subjects::Database(database) = subjects {
        let option = args.db_mask.option();
        args.db_mask_resolved = database.open_at_formatter(
            option.as_ref(),
            args.app().ncbi_name(),
            args.archive.as_ref(),
            args.strategy.as_ref(),
            &mut *outputs.diagnostics,
        )?;
        // LOSAT's refusal of the `-db` list's sums that the report formats 0 to 4 print, which
        // NCBI computes where its formatter opens each name (`GetBlastDbInfo`): right after that
        // opening (line D35-E1 step 3b; before it, at the open, an empty query ended at this
        // refusal in place of `Query is Empty!`). Formats that have all failed alone at it end
        // the call here, before the search, as each one's run alone ended with its refusal
        // (`ReportOutputs::end_if_all_failed`; line RG item X7-2h PR 1, docs check FC2H-7 3).
        crate::algorithm::common::database::check_formats_report_sums(
            || database.pairwise_database(),
            outputs
                .formats
                .iter_mut()
                .map(|format| (format.outfmt, &mut format.refusal)),
            args.app().name(),
        )?;
        outputs.end_if_all_failed()?;
    }
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:129-136
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_setup_cxx.cpp:773-789
    // The formatter, made after `Query is Empty!` and before the outfmt 0 prolog, sets up
    // the subjects: a subject without letters (a record without residues, or an interval
    // that starts just past its record's end) gets its warning, stays in the database
    // statistics with no letters, and never hits. (A database is not set up so.)
    if let Subjects::Records(subject_set) = subjects {
        write_empty_subject_warnings_by_length(
            subject_set.records(),
            |index| subject_set.len(index),
            args.app().ncbi_name(),
            outputs.diagnostics,
        )?;
    }
    // NCBI reference (598d8ae6): c++/src/app/blast/blastn_app.cpp:255-258
    // The XInclude formats written to standard output fail after the formatter is made (a
    // format 13 or 14 to a file takes the file name as the base of its side files).
    outputs.xinclude_check(args.out.as_deref())?;
    // Where NCBI makes the formatter, LOSAT reads the first headers of the database
    // (`BlastnDatabase::read_at_formatter`): a search that ended before reads none (line D35-E1).
    if let Subjects::Database(database) = subjects {
        database.read_at_formatter()?;
    }
    Ok(Formatter {
        app_batch_size,
        megablast_index,
    })
}

/// The search after its formatter (`formatter`, `make_formatter`), of the queries `inputs`: LOSAT's
/// limits and the checks that need no query, the prolog and the batch sizes (`write_run_prolog`),
/// then the reading of the command line's queries (`CliQueries::read`), as NCBI reads its first
/// batch of queries after its prolog and its batch sizes, and the search.
#[allow(clippy::too_many_arguments)]
fn search_after_formatter(
    mut args: BlastnArgs,
    formatter: Formatter,
    mut inputs: QueryInputs<'_>,
    ranges: Ranges<'_>,
    subjects: Subjects<'_>,
    outputs: &mut ReportOutputs<'_>,
    output_formats: Vec<BlastnOutputFormat>,
    within: Option<&crate::utils::threading::SearchPool<'_>>,
) -> Result<()> {
    let Formatter {
        app_batch_size,
        megablast_index,
    } = formatter;
    // NCBI's x_CleanAndCompress reads past the end of some titles of punctuation (NCBI
    // crashes when it writes the title of such a subject with hits); LOSAT stops at the end
    // of the title (`report/defline.rs`, approved exception 2 of PD-LOSAT-NCBI-DEFECTS).
    // LOSAT's limits come where NCBI starts the search, after its checks and its
    // `Query is Empty!` success.
    check_losat_limits(&args)?;
    args.megablast_index_loaded = megablast_index.check(args.app().name())?;
    if args.megablast_index_loaded.is_some() {
        mb_index::note_index_use(args.archive.as_ref(), args.strategy.as_ref())?;
    }
    if let (Subjects::Database(database), Some(mask)) = (subjects, args.db_mask_resolved.as_ref()) {
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:1625-1633
        // The words that the scan reads: the discontiguous template's, else the word size.
        let template_length = super::super::coordination::determine_template(&args).1;
        let (scanned_word, lead) = if template_length > 0 {
            (usize::from(template_length), 0)
        } else {
            let word = super::super::coordination::determine_effective_word_size(&args);
            let narrowest = super::super::coordination::narrowest_lookup_word(word);
            (word, word - narrowest)
        };
        let scan = crate::blastinput::db_mask::HardScan::Nucleotide {
            scanned_word,
            lead,
            ungapped: args.ungapped,
            window: super::super::coordination::determine_window_size(&args),
        };
        database.check_mask_limits(mask, scan, args.megablast_index_loaded.as_deref())?;
    }
    app::check_search_environment(
        args.app().name(),
        !matches!(subjects, Subjects::Database(_)),
    )?;
    // The variables' error stops the run after the outfmt 0 prolog (`write_run_prolog`).
    let batching = query_batching_from_environment(
        super::super::coordination::task_uses_megablast_chunks(&args.task),
        app_batch_size,
    )
    .map(|(mut batching, overlap_error)| {
        // NCBI reference (598d8ae6): c++/src/app/blast/blastn_app.cpp:263-264
        // The caller's records are one batch (`BlastnArgs::one_query_batch`): a size that the
        // records do not reach, fixed as `BATCH_SIZE` fixes it.
        if args.one_query_batch {
            batching.fixed = Some(i32::MAX as u32);
            batching.batch_size = i32::MAX as u32;
        }
        (batching, overlap_error)
    });
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:129-138
    // The report and the query batches (`GetDbTotalLength`) take the total through an
    // `int`, which LOSAT does not reproduce beyond its range. (A database's total is the
    // `Int8` of `GetBlastDbInfo`, blast_format.cpp:140-154.)
    if let Subjects::Records(subject_set) = subjects {
        let subject_letters: usize = (0..subject_set.records().len())
            .map(|index| subject_set.len(index))
            .sum();
        if subject_letters > i32::MAX as usize {
            anyhow::bail!(
                "the subjects have {subject_letters} letters; NCBI BLAST+ reports a total of 2^31 letters or more through a 32-bit int, which is not supported by LOSAT's {}",
                args.app().name()
            );
        }
    }
    // NCBI reference (598d8ae6): c++/src/app/blast/blastn_app.cpp:258-261
    // What the run writes before its query batches ends here.
    if let Some(observer) = outputs.observer.as_deref_mut() {
        observer.queries_begin();
    }
    let prepared = match subjects {
        Subjects::Records(subject_set) => PreparedSubjects::prepare(subject_set),
        Subjects::Database(_) => None,
    };
    let prolog = match (subjects, prepared.as_ref()) {
        (Subjects::Records(_), Some(prepared)) => Some(SubjectSource::Prepared(prepared)),
        // A subject set without a record (a library caller's: the command line refuses it,
        // `check_subjects_not_empty`) has no prolog and no search (below).
        (Subjects::Records(_), None) => None,
        // A database without sequences fails in the first searched batch
        // (`search_query_batch`, in `context_statistics`).
        (Subjects::Database(database), _) => Some(SubjectSource::Database(database)),
    }
    .map(|source| write_run_prolog(&args, source, outputs, &output_formats, batching))
    .transpose()?;
    // NCBI reference (598d8ae6): c++/src/app/blast/blastn_app.cpp:277-279
    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_input.cpp:135-143
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/objmgr_query_data.cpp:375-380
    // A batch size of 0 (`CHUNK_SIZE` 1000 without `BATCH_SIZE`: the mixer's maximum is 0; or
    // `BATCH_SIZE=0` under another running application) reads no record: NCBI's loop asks the
    // reader whether it is at its end (`End()`, a peek), and the first batch, read up to a size of
    // 0, has no query. A reader with input fails that batch after the prolog (outfmt 0) without a
    // query read; a reader at its end reads no batch (`run_in_pool`: the report of no query).
    if let Some(prolog) = prolog.as_ref().filter(|prolog| prolog.sizes.current() == 0) {
        let at_end = match &mut inputs {
            QueryInputs::Cli(cli) => cli.source.end(),
            QueryInputs::Read(queries, reading) => {
                no_records(*queries) && matches!(reading, QueryReading::End)
            }
        };
        if !at_end {
            write_pairwise_prologs(outputs, &output_formats, prolog.intro, &prolog.shown, false)?;
            return Err(crate::blastinput::app::engine_error(
                "Empty CBlastQueryVector",
            ));
        }
    }
    // NCBI reference (598d8ae6): c++/src/app/blast/blastn_app.cpp:277-279
    // The command line's queries are read here, after the prolog and the batch sizes; `search`'s
    // callers read theirs before.
    let cli_queries;
    let (queries, reading) = match inputs {
        QueryInputs::Read(queries, reading) => (queries, reading),
        QueryInputs::Cli(cli) => {
            let (read, reading) = CliQueries::read(*cli, ranges.query.as_ref(), args.num_threads)?;
            cli_queries = read;
            (cli_queries.queries(), reading)
        }
    };
    let query_records = search_records(queries);
    // The query range applies to every query record as NCBI's batch reader reads it
    // (`cut_queries`): a record is searched cut, and one whose interval starts just past
    // its end is a query without data (`run_in_pool`).
    let ranged_queries = ranges
        .query
        .as_ref()
        .filter(|_| matches!(queries, SearchQueries::Records(_)))
        .map(|range| cut_queries(query_records, range));
    let input_records = query_records;
    let (query_records, query_input) = match (ranged_queries, queries) {
        (Some(ranged), _) => (
            std::borrow::Cow::Owned(ranged.records),
            std::borrow::Cow::Owned(ranged.input),
        ),
        (None, SearchQueries::Records(_)) => (
            std::borrow::Cow::Borrowed(query_records),
            std::borrow::Cow::Owned(QueryInput::whole(query_records)),
        ),
        (None, SearchQueries::Streamed(store)) => (
            std::borrow::Cow::Borrowed(query_records),
            std::borrow::Cow::Borrowed(store.query_input()),
        ),
        (None, SearchQueries::Taken(store)) => (
            std::borrow::Cow::Borrowed(query_records),
            std::borrow::Cow::Borrowed(store.query_input()),
        ),
    };
    let queries = match queries {
        SearchQueries::Records(_) => x_query_stream::Queries::Records {
            input: input_records,
            searched: &query_records,
        },
        SearchQueries::Streamed(store) => x_query_stream::Queries::Streamed(store),
        SearchQueries::Taken(store) => x_query_stream::Queries::Taken(store),
    };
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/prelim_stage.cpp:145-188
    // The repeat search of `-filtering_db` runs in the pool of the search whose queries it masks
    // (`repeat_search_hits`); every other search has its own.
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_extend.c:162-185
    // A window below 0 (an imported search strategy's) keeps the diagonal table's state from
    // one word finder call to the next, so NCBI's result with several threads depends on which
    // thread takes which subject; the search gives NCBI's one-thread result at any thread
    // count (PD-LOSAT-NCBI-DEFECTS approved exception 34, Owner 2026-11-24 「Q-F2-28=A」): one
    // thread, the subjects in NCBI's order on one table.
    let requested = if super::super::coordination::determine_window_size(&args) < 0 {
        1
    } else {
        args.num_threads
    };
    // The database of `-filtering_db` opens here, where the threads of the search are about to
    // start, and the table holds the larger of its room and the room of the search's own database,
    // whose files are never open with its own in the first query batch, or lie below the room where
    // an earlier search of a held database opened them (`RepeatFilter::open_before_threads`); its
    // first repeat search takes the opening. A run without a search (no prolog, below) opens none.
    if let (Some(filter), Some(_)) = (args.repeat_filter.as_deref(), prolog.as_ref()) {
        let mask = args.db_mask.option();
        let mask = mask.as_ref().map(|mask| mask.algorithm.choice());
        filter.open_before_threads(match subjects {
            Subjects::Database(database) => Some((&database.db, mask)),
            Subjects::Records(_) => None,
        });
    }
    let run = |pool: &crate::utils::threading::SearchPool<'_>| match prolog {
        Some(prolog) => {
            if let SubjectSource::Prepared(prepared) = prolog.source {
                prepared.pack_letters(pool);
            }
            run_in_pool(
                args,
                queries,
                reading,
                &query_input,
                prolog,
                ranges.subjects,
                outputs,
                output_formats,
                pool,
            )
        }
        // EXPERIMENT (LOSAT_X_QSTREAM): the records are read again for their warnings.
        None => queries.write_input_warnings(outputs.diagnostics),
    };
    let x_result = match within {
        Some(pool) => run(pool),
        None => crate::utils::threading::with_search_pool(requested, "blastn", run),
    };
    // No NCBI counterpart: the PAIRPAR counters with LOSAT_TIMING; nothing without it.
    x_pair_seed::summary();
    x_result
}

/// What the prolog leaves the search (`write_run_prolog`): the subjects as the batches search them
/// (`source`) and as the reports show them (`shown`), the outfmt 0 report's introduction
/// (`intro`), the query batching of NCBI's variables with the error of an overlap that the
/// first batch meets (`query_batching_from_environment`), and the loop's batch sizes (`sizes`,
/// whose first size the batching holds).
struct RunProlog<'s> {
    source: SubjectSource<'s>,
    shown: ShownSubjects,
    intro: BlastnIntro,
    batching: (QueryBatching, Result<()>),
    sizes: LoopBatchSizes,
}

// NCBI reference (598d8ae6): c++/src/app/blast/blastn_app.cpp:258-276
/// Writes the outfmt 0 to 4 prolog and outfmt 20's line of the field names of every sink
/// (`write_pairwise_prologs`) before any query is read: NCBI writes its prolog before it reads the
/// first query batch, and its stream throws at the prolog's first flush when the write fails
/// (blast_format.cpp:118-119), before any query is read or searched. The mixer's `CHUNK_SIZE` and
/// then `BATCH_SIZE` are read after it, before the first batch: a value that NCBI cannot convert
/// stops the run with its exception (`batching`'s error, `query_batching_from_environment`). The
/// loop's batch sizes follow, before any query is read: a size of 0 ends the run there
/// (`search_after_formatter`).
fn write_run_prolog<'s>(
    args: &BlastnArgs,
    source: SubjectSource<'s>,
    outputs: &mut ReportOutputs<'_>,
    output_formats: &[BlastnOutputFormat],
    batching: Result<(QueryBatching, Result<()>)>,
) -> Result<RunProlog<'s>> {
    // The subjects as the reports show them, and the stored titles of the database
    // sequences that the final hit lists of the batches name (`database::read_titles`).
    let shown = ShownSubjects::new(args, source);
    let intro = blastn_intro(args);
    crate::report::query_warnings::unsaved(args.archive.as_ref(), || {
        write_pairwise_prologs(outputs, output_formats, intro, &shown, true)
    })?;
    let (mut batching, overlap_error) = match batching {
        Ok(batching) => batching,
        Err(error) => {
            write_pairwise_prologs(outputs, output_formats, intro, &shown, false)?;
            return Err(error);
        }
    };
    // NCBI reference (598d8ae6): c++/src/app/blast/blastn_app.cpp:261-275
    // The loop's batch sizes: BLASTN's application's mixer starts from the database's total, the
    // `Int8` of its index files (`GetDbTotalLength` sums `m_DbInfo`, `GetBlastDbInfo`: the whole
    // database's, also with a list); another running application's size is fixed.
    let sizes = batching.sizes(|| {
        shown.database.as_ref().map_or_else(
            || source.metadata().db_len_total,
            |database| database.total_letters,
        )
    });
    batching.batch_size = sizes.current();
    Ok(RunProlog {
        source,
        shown,
        intro,
        batching: (batching, overlap_error),
        sizes,
    })
}

/// `error` as an error of a query batch's search that comes after the reports of the batches before
/// (`blastinput::app::ErrorAfterBatchReports`, the one type of every program's batch loop), which the
/// batch loop of `run_in_pool` writes before the error (`fail_batch!`; for the first batch, the
/// prologs that come with the reports). Its errors: of a batch after the first that do not depend on
/// the batch's queries (the Karlin-Altschul error of the scoring options, the average subject length,
/// in `context_statistics`), which the first batch with a valid query meets after the reports of the
/// batches before, whose queries were all invalid; those that do (a search space overflow, the
/// ungapped word cutoff of a long query), after the reports of batches with hits; and the stops of NCBI's search of the batch that
/// LOSAT refuses where NCBI meets them (the query chunks of a split batch, `search_query_chunks`; a
/// header that the fetch under a negative seqid list cannot read, `database::fetch_refusal`), after
/// the reports that NCBI's batch loop has printed (line RG item X-short-bat-2). The one place that
/// makes the type in BLASTN.
fn after_batch_reports(error: anyhow::Error) -> anyhow::Error {
    crate::blastinput::app::ErrorAfterBatchReports::new(error).into()
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_dbindex.cpp:891-900
/// The seeds of the MegaBLAST database index (`mb_index_seeds::IndexSeeds`) of a batch of a
/// database search with an index: of the batch's concatenated query `query`, its contexts and
/// their validity, with the search's word size and two-hit window and, with `-db_hard_mask`, the
/// algorithm of its masks, as search number `search` of the index (`index_pre_search`); `None`
/// for other subjects or without an index. The one producer of a
/// batch's index seeds: the search's (`index_search`) and those of the index's `PreSearch` after an
/// old-style index volume did not load (`index_pre_search`).
fn batch_index_seeds<'a>(
    args: &'a BlastnArgs,
    subjects: SubjectSource<'a>,
    query: &'a [u8],
    query_contexts: &[QueryContext],
    context_valid: &[bool],
    word_size: usize,
    search: u32,
) -> Option<mb_index_seeds::IndexSeeds<'a>> {
    let (SubjectSource::Database(database), Some(index)) =
        (subjects, args.megablast_index_loaded.as_deref())
    else {
        return None;
    };
    let hard_mask = args
        .db_mask_resolved
        .as_ref()
        .filter(|mask| mask.kind == crate::blastinput::db_mask::MaskKind::Hard)
        .map(|mask| (database, mask.id));
    Some(mb_index_seeds::IndexSeeds::new(
        index,
        database.oid_map(),
        query,
        query_contexts,
        context_valid,
        crate::dbindex::search::SearchOptions {
            word_size: word_size as u64,
            two_hits: crate::algorithm::blastn::coordination::determine_window_size(args) as u64,
        },
        hard_mask,
        search,
        database.db.num_seqs(),
    ))
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_dbindex.cpp:1036-1066
/// NCBI's `PreSearch` of the MegaBLAST database index for a batch or a query chunk of a database
/// search, which `context_statistics::context_statistics` places: with an old-style
/// index whose volume does not load (`LoadedIndex::load_failure`), the seeds of the batch
/// (`batch_index_seeds`) read and search the volumes before it, then the run ends
/// (`IndexSeeds::pre_search`); otherwise only its number, which the search's own seeds take
/// (`batch_index_seeds`; 0 without an index).
fn index_pre_search(
    args: &BlastnArgs,
    subjects: SubjectSource<'_>,
    query: &[u8],
    query_contexts: &[QueryContext],
    context_valid: &[bool],
    word_size: usize,
) -> anyhow::Result<u32> {
    let Some(index) = args.megablast_index_loaded.as_deref() else {
        return Ok(0);
    };
    let search = index.next_search();
    if index.load_failure.is_none() {
        return Ok(search);
    }
    batch_index_seeds(
        args,
        subjects,
        query,
        query_contexts,
        context_valid,
        word_size,
        search,
    )
    .map_or(Ok(()), |index| index.pre_search(args.app().name()))?;
    Ok(search)
}

// NCBI reference (598d8ae6): c++/src/app/blast/blastn_app.cpp:295-312
/// A database error of a query batch's search (`database::search_blocks`,
/// `database::traceback_listed`) as NCBI reports it: a sequence file that the preliminary
/// search cannot read is NCBI's `BLAST engine error` (`database::PreliminaryReadError`,
/// local_blast.cpp:240-251), one that the traceback cannot read its `BLAST Database
/// error`. NCBI raises it in the batch's search, after the outfmt 0 prolog and the reports
/// of the batches before (`after_batch_reports`; for the first batch, the prolog of a
/// file sink is written here, the others were written before the search). LOSAT's
/// refusals are errors of their own.
fn database_search_error(
    error: anyhow::Error,
    first_batch: bool,
    outputs: BatchOutputs<'_, '_>,
    intro: BlastnIntro,
    shown: &ShownSubjects,
) -> anyhow::Error {
    let error = crate::algorithm::common::database::batch_read_error(error);
    if !error.is::<crate::cli::NativeError>() {
        return error;
    }
    if !first_batch {
        return after_batch_reports(error);
    }
    let (outputs, output_formats) = outputs.expect(FIRST_BATCH_OUTPUTS);
    match write_pairwise_prologs(outputs, output_formats, intro, shown, false) {
        Ok(()) => error,
        Err(write_error) => write_error,
    }
}

/// NCBI's query batch sizes of a search of BLASTN's options, one batch at a time, as `run_in_pool`
/// takes them: for a caller that hands over one batch at a time (`api::run_batches`,
/// `BlastnArgs::one_query_batch`).
///
/// NCBI reference (598d8ae6): c++/src/app/blast/blastn_app.cpp:261-270
pub(crate) struct QueryBatchSizes;

impl QueryBatchSizes {
    /// The sizes of a search of subject records of `lengths` letters.
    pub(crate) fn of_subjects(
        args: &BlastnArgs,
        lengths: impl Iterator<Item = usize>,
    ) -> Result<LoopBatchSizes> {
        let total_length =
            crate::blastinput::seq_range::subject_letters(args.subject_loc.as_deref(), lengths)?;
        Self::of_total_length(args, || total_length)
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:338-345
    /// The sizes of a search of the database `name`. A database's total is the `Int8` of its index
    /// files (`GetDbTotalLength` sums `m_DbInfo`, `GetBlastDbInfo`: the whole database's, also with
    /// a list, as `run_in_pool` reads it: `shared::names_total_length`). A database that does not
    /// open has no total here: the search fails there with NCBI's error.
    ///
    /// The total is read from the call's database `held` (`HeldBlastn::total_length`; none for
    /// fixed sizes, which read none): the database that a search of the call opened, else an
    /// opening made for it, which the call's first search takes (`open_search_database`), so a
    /// call opens its database once, and each name of its `-db` list once (the records of the
    /// names, read as the search reads them, with their masks where it has a database mask). The
    /// total is the one its search's reports read (`shared::names_total_length`).
    pub(crate) fn of_database(
        args: &BlastnArgs,
        name: &[u8],
        settings: &crate::blastinput::ncbi_environment::ApplicationSettings,
        held: &mut HeldBlastn,
    ) -> Result<LoopBatchSizes> {
        Self::of_total_length(args, || {
            held.total_length(name, settings, args.db_mask.option().is_some())
        })
    }

    /// The sizes over a database or subjects of `total_length()` letters (read only for the
    /// mixer, `QueryBatching::sizes`).
    fn of_total_length(
        args: &BlastnArgs,
        total_length: impl FnOnce() -> i64,
    ) -> Result<LoopBatchSizes> {
        let (batching, _) = query_batching_from_environment(
            super::super::coordination::task_uses_megablast_chunks(&args.task),
            app_query_batch_size(args)?,
        )?;
        Ok(batching.sizes(total_length))
    }
}

/// The batch size of the running application where it is not BLASTN's (TBLASTX's, running a
/// BLASTN strategy): `BATCH_SIZE`, else its own size (`Program::fixed_query_batch_size`), which
/// its arguments read before the formatter is made (`CBlastInput`'s), where a `BATCH_SIZE` that
/// NCBI cannot convert stops the run (`app::query_batch_size`). `None` for BLASTN's application,
/// which reads its sizes after the prolog (`query_batching_from_environment`).
///
/// NCBI reference (598d8ae6): c++/src/app/blast/tblastx_app.cpp:136-137
fn app_query_batch_size(args: &BlastnArgs) -> Result<Option<u32>> {
    args.app()
        .fixed_query_batch_size()
        .map(app::query_batch_size)
        .transpose()
}

/// NCBI's query batch rule and query chunk sizes, as a query batch of the search uses them.
#[derive(Clone, Copy, Debug)]
struct QueryBatching {
    /// The fixed size of the batches (`TSeqPos`): `BATCH_SIZE` under BLASTN's application (where
    /// a size of 0 is none), or another running application's (`app_query_batch_size`, where 0
    /// is a size); `None` where BLASTN's application's `CBatchSizeMixer` sizes them (`sizes`).
    fixed: Option<u32>,
    /// The size of the current batch (`TSeqPos`): the loop's (`LoopBatchSizes::current`).
    batch_size: u32,
    split: SplitSizes,
}

impl QueryBatching {
    /// The loop's sizes over a database of `total_length()` letters (read only for the mixer).
    fn sizes(&self, total_length: impl FnOnce() -> i64) -> LoopBatchSizes {
        match self.fixed {
            Some(size) => LoopBatchSizes::Fixed(size),
            None => {
                LoopBatchSizes::of_blastn_app(0, self.split.mixer_max_batch_size(), total_length())
            }
        }
    }
}

/// Reads the environment variables that set NCBI's query batches and chunks, in NCBI's
/// order. Under BLASTN's application (`app_batch_size` `None`): `CHUNK_SIZE` (the
/// `CBatchSizeMixer` maximum), `BATCH_SIZE`, then `OVERLAP_CHUNK_SIZE` (the query splitter of the
/// first batch). Under another running application, whose batch size (`app_batch_size`) it read
/// before its formatter: `CHUNK_SIZE` and `OVERLAP_CHUNK_SIZE`, both read first by the query
/// splitter of the first batch.
///
/// NCBI reference (598d8ae6): c++/src/app/blast/blastn_app.cpp:261-262
/// NCBI reference (598d8ae6): c++/src/algo/blast/api/split_query_cxx.cpp:55-59
/// Under BLASTN's application, a `CHUNK_SIZE` or `BATCH_SIZE` that `NStr::StringToInt` cannot
/// convert is the `Err`: its `CStringException` (`app::environment_int`), which stops NCBI after
/// the outfmt 0 prolog and before the first batch is read (`write_run_prolog`).
/// `OVERLAP_CHUNK_SIZE` (and under another application `CHUNK_SIZE` too) is read by the query
/// splitter of each batch, after the batch is read: one that it cannot convert is the second value,
/// its exception, which stops the first batch there (`run_in_pool`); no batch is split with it, so
/// the sizes count it as unset. The batch sizes alone (`QueryBatchSizes`) do not depend on it. A
/// negative `CHUNK_SIZE` is a `size_t` near 2^64; LOSAT rejects it where it splits a query batch
/// (`search_query_chunks`), and otherwise searches as NCBI.
fn query_batching_from_environment(
    megablast: bool,
    app_batch_size: Option<u32>,
) -> Result<(QueryBatching, Result<()>)> {
    use crate::blastinput::app::read_query_split_variable;
    let (chunk_size, chunk_error) = match (app_batch_size, read_query_split_variable("CHUNK_SIZE"))
    {
        (_, Ok(chunk_size)) => (chunk_size, Ok(())),
        (None, Err(error)) => return Err(error),
        (Some(_), Err(error)) => (None, Err(error)),
    };
    let fixed = match app_batch_size {
        Some(size) => Some(size),
        None => {
            let size = crate::blastinput::query_batch::get_query_batch_size(
                std::env::var_os("BATCH_SIZE").as_deref(),
            )
            .map_err(|e| crate::cli::NativeError::exception(&e))?;
            (size != 0).then_some(size as u32)
        }
    };
    let (overlap, overlap_error) = match read_query_split_variable("OVERLAP_CHUNK_SIZE") {
        Ok(overlap) => (overlap, Ok(())),
        Err(error) => (None, Err(error)),
    };
    let split = SplitSizes::new(megablast, chunk_size, overlap);
    Ok((
        QueryBatching {
            fixed,
            batch_size: fixed.unwrap_or(0),
            split,
        },
        chunk_error.and(overlap_error),
    ))
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/prelim_stage.cpp:145-188
/// The subjects of a search, read and encoded once for all query batches, as NCBI's
/// `CLocalDbAdapter` of the subject set serves every batch. Only the packed (ncbi2na)
/// letters that the preliminary stage reads are kept for every subject; the traceback
/// makes the blastna letters of a subject with preliminary HSPs from its record.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_setup_cxx.cpp:836-847
struct PreparedSubjects<'a> {
    records: &'a [FastaRecord],
    /// EXPERIMENT (LOSAT_X_BNSTORE): the letters of the records, packed (the records keep
    /// none); the preliminary stage reads their packed bytes.
    stores: Option<&'a [PackedNucleotide]>,
    metadata: SubjectMetadata,
    /// The packed letters of each record, made at the start of the search
    /// (`pack_letters`); empty when `stores` holds them.
    packed: std::sync::OnceLock<PackedRecords>,
}

impl<'a> PreparedSubjects<'a> {
    /// The subject set `subject_set` prepared once for the run's query batches: its metadata,
    /// which the prolog shows (`write_run_prolog`). `pack_letters` packs its letters for the
    /// search. `None` for a set without records, whose run writes no more.
    fn prepare(subject_set: SubjectLetters<'a>) -> Option<Self> {
        let subject_records = subject_set.records();
        let metadata =
            subject_metadata_from_records(subject_records, |index| subject_set.len(index));
        if metadata.db_num_seqs == 0 {
            return None;
        }
        Some(PreparedSubjects {
            records: subject_records,
            stores: subject_set.stores(),
            packed: std::sync::OnceLock::new(),
            metadata,
        })
    }

    /// Packs the letters of each record, unless they are stored packed, on the threads of the
    /// run's search pool `pool` (EXPERIMENT, LOSAT_X_BNPACKPAR; `x_pack_records`): once for the
    /// run, before its first query batch (`search_after_formatter`).
    fn pack_letters(&self, pool: &crate::utils::threading::SearchPool<'_>) {
        // Diagnostic (LOSAT_TIMING): the subjects' packing for the common line
        // (utils/xtiming.rs). No NCBI counterpart.
        let t_encode = crate::utils::xtiming::clock();
        self.packed.get_or_init(|| match self.stores {
            // The packed subjects hold the packed letters (LOSAT_X_BNSTORE).
            Some(_) => PackedRecords::default(),
            None => x_pack_records(self.records, pool),
        });
        crate::utils::xtiming::add(crate::utils::xtiming::Phase::Encode, t_encode);
    }

    /// The packed letters that `pack_letters` made.
    fn packed(&self) -> &PackedRecords {
        self.packed
            .get()
            .expect("pack_letters ran before the batches")
    }

    /// The records and their letters.
    fn letters(&self) -> SubjectLetters<'a> {
        SubjectLetters::new(self.records, self.stores)
    }

    /// Subject `index` as the per-subject kernel reads it.
    fn subject(&self, index: usize) -> BlastnSubjectRef<'_> {
        match self.stores {
            Some(stores) => BlastnSubjectRef::packed_record(&stores[index]),
            None => BlastnSubjectRef::record(&self.records[index], self.packed().get(index)),
        }
    }
}

/// The subjects of a search as its caller gives them.
#[derive(Clone, Copy)]
enum Subjects<'a> {
    /// A FASTA subject set (`-subject`, or the records of `run_local`): the searched
    /// records (their intervals with `-subject_loc`), and their letters (with
    /// LOSAT_X_BNSTORE, packed).
    Records(SubjectLetters<'a>),
    /// An NCBI BLAST database (`-db`).
    Database(&'a database::BlastnDatabase),
}

/// The steps of NCBI's preliminary stage that finish the HSP list of one subject of an ungapped
/// (`-ungapped`) search (`Blast_HSPListReevaluateUngapped`, the e-values, the reap by the
/// preliminary e-value and by query coverage): the HSPs are re-evaluated with the ambiguity
/// codes of the subject, the ones below the
/// word cutoff of their context or the `-perc_identity` are deleted, the list is sorted by
/// score again, and the ones above the e-value are deleted. The e-value is `evalue_of` the HSP,
/// which depends on its context and score only: an HSP that comes out of the re-evaluation with
/// the score it had keeps the one that the reap before this finish gave it
/// (`prelim_subject::reap_prelim`), where NCBI computes every one again. The reap by the
/// query coverage (`-qcov_hsp_perc`) follows it, where the subject's HSPs are given to the
/// collector (`ungapped_reap_query_coverage`).
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:2609-2737
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:2694-2697
/// The HSP is read in the concatenated query (`query_concat`) from NCBI's start, `query_start` plus
/// `hsp->query.offset`, which lies outside the context for an HSP whose ungapped hit passes an end
/// of it (a negative `PrelimHit::prelim_qs`, or a `prelim_qe` past the context's length); the
/// context's letters are the same bytes. Where the re-evaluation keeps a piece outside the
/// context, NCBI's HSP keeps those offsets, and so does LOSAT's through the later stages, which may
/// drop it; a report that reaches it is refused (`post_process_hits_and_write`).
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:2708-2716
/// The identities are counted in the concatenated letters without masks (`query_concat_nomask`,
/// NCBI's `sequence_nomask`) from the same start (`&query[q_off]`, c++/src/algo/blast/core/blast_hits.c:764).
///
/// No NCBI counterpart for the units (NCBI unpacks the whole subject and walks the list on one
/// thread): an HSP reads the letters of its own range alone, from `prelim_ss` on and cut at the
/// subject's end, so the work is cut by place on the subject, of `subject_length` letters. A unit is
/// the HSPs that start in one stretch of `MAX_DBSEQ_LEN` letters (the length of the chunks they were
/// found in); it has `letters` write the subject's BLASTNA letters from its first HSP's start to its
/// last HSP's end (`letters(from, to, out)`), and nothing else of the subject is unpacked. The HSPs of
/// one unit (every subject of at most that length) are done here, on the list; the units of a longer
/// subject run on the threads of `pool` (`ungapped_units`), and what they keep stays in the list's
/// order. Each HSP is decided by itself, so the list is that of the walk over the whole subject. The
/// error returned is the one of the first unit, by place, whose letters could not be read; the HSPs
/// are then to be dropped. This function holds no lock while it waits for its units. Its caller may
/// hold that of the pass's hand-over (`x_bnstream.rs`) meanwhile: no unit takes that lock, nor does
/// another job of the pool that the waiting thread may run.
#[allow(clippy::too_many_arguments)]
fn ungapped_subject_stage<E: Send>(
    hits: &mut Vec<PrelimHit>,
    subject_length: usize,
    letters: &(impl Fn(usize, usize, &mut [u8]) -> std::result::Result<(), E> + Sync),
    pool: &crate::utils::threading::SearchPool<'_>,
    query_concat: &[u8],
    query_concat_nomask: &[u8],
    score_matrix: &[i32; 256],
    word_cutoffs: &[i32],
    percent_identity: f64,
    evalue_of: impl Fn(&PrelimHit) -> f64 + Sync,
    reap: PrelimReap,
) -> std::result::Result<(), E> {
    // Re-evaluates `hit` on `s_blastna`, the subject's letters from letter `first` on, up to the
    // HSP's end or the subject's. Returns whether the HSP stays.
    let reevaluate = |hit: &mut PrelimHit, s_blastna: &[u8], first: usize| -> bool {
        let context_idx = hit.context_idx as usize;
        let context_start = hit.query_context_offset as isize;
        let Some(reevaluated) = ungapped::reevaluate_with_ambiguities_ungapped(
            query_concat,
            s_blastna,
            (context_start + hit.prelim_qs as isize) as usize,
            hit.prelim_ss - first,
            (hit.prelim_qe - hit.prelim_qs) as usize,
            word_cutoffs[context_idx],
            score_matrix,
        ) else {
            return false;
        };
        let rescored = reevaluated.score != hit.prelim_score;
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:453-456
        // A kept piece before the context (the part there reaches the cutoff and the context's
        // letters score no more; the sentinel before the context starts the sum over,
        // blast_stat.c:1122-1127) has negative offsets (remaining-gaps X1b-o, 2026-11-17).
        hit.prelim_score = reevaluated.score;
        hit.prelim_qs = (reevaluated.q_offset as isize - context_start) as i32;
        hit.prelim_qe = (reevaluated.q_end as isize - context_start) as i32;
        hit.prelim_ss = first + reevaluated.s_offset;
        hit.prelim_se = first + reevaluated.s_end;
        let align_length = (hit.prelim_qe - hit.prelim_qs) as usize;
        let identities = ungapped::count_identities_ungapped(
            query_concat_nomask,
            s_blastna,
            reevaluated.q_offset,
            reevaluated.s_offset,
            align_length,
        );
        // `Blast_HSPTest` (cited above); NCBI's `min_hit_length` is always 0
        // (`core::blast_hits::hsp_test`).
        let deleted = crate::core::blast_hits::hsp_test(
            identities as i64,
            align_length as i64,
            percent_identity,
            0,
        );
        if rescored && !deleted {
            hit.prelim_evalue = evalue_of(hit);
        }
        debug_assert!(
            deleted || hit.prelim_evalue.to_bits() == evalue_of(hit).to_bits(),
            "an HSP with the score it had keeps the e-value of that score"
        );
        !deleted
    };
    // Writes the letters that `reevaluate` reads for the HSPs of `span` into `buffer`; returns the
    // place of the first.
    let unpack = |span: LetterSpan, buffer: &mut Vec<u8>| {
        let (from, to) = (span.from, span.to.max(span.from));
        x_letters_room(buffer, to - from);
        letters(from, to, buffer).map(|()| from)
    };
    let unit_of = |hit: &PrelimHit| hit.prelim_ss / MAX_DBSEQ_LEN;
    let one_unit = subject_length <= MAX_DBSEQ_LEN || {
        let mut units = hits.iter().map(unit_of);
        let first = units.next();
        units.all(|unit| Some(unit) == first)
    };
    if one_unit {
        let mut span = LetterSpan::new(subject_length);
        hits.iter().for_each(|hit| span.add(hit));
        let mut buffer = Vec::new();
        let first = unpack(span, &mut buffer)?;
        hits.retain_mut(|hit| reevaluate(hit, &buffer, first));
        database::x_done_bytes(buffer);
    } else {
        let mut stays = vec![false; hits.len()];
        let mut units: Vec<(LetterSpan, Vec<(&mut PrelimHit, &mut bool)>)> = Vec::new();
        for (hit, stays) in hits.iter_mut().zip(&mut stays) {
            let unit = unit_of(hit);
            if units.len() <= unit {
                units.resize_with(unit + 1, || (LetterSpan::new(subject_length), Vec::new()));
            }
            units[unit].0.add(hit);
            units[unit].1.push((hit, stays));
        }
        units.retain(|(_, unit)| !unit.is_empty());
        ungapped_units(units, pool, &|(span, unit), buffer| {
            let first = unpack(span, buffer)?;
            for (hit, stays) in unit {
                *stays = reevaluate(hit, buffer, first);
            }
            Ok(())
        })?;
        let mut stays = stays.into_iter();
        hits.retain(|_| stays.next() == Some(true));
    }
    sort_prelim_hits_by_score(hits);
    reap.reap(hits, |hit| hit.prelim_evalue);
    Ok(())
}

/// The letters `[from, to)` of a subject that the re-evaluation of some of its HSPs reads
/// (`ungapped_subject_stage`).
#[derive(Clone, Copy)]
struct LetterSpan {
    from: usize,
    to: usize,
    /// The subject's length, which no HSP is read past.
    length: usize,
}

impl LetterSpan {
    /// The span of no HSP.
    fn new(length: usize) -> Self {
        Self {
            from: length,
            to: 0,
            length,
        }
    }

    /// Widens the span by what `hit` reads, cut at the subject's end as
    /// `ungapped::reevaluate_with_ambiguities_ungapped` cuts it.
    fn add(&mut self, hit: &PrelimHit) {
        let end = hit.prelim_ss + (hit.prelim_qe - hit.prelim_qs) as usize;
        self.from = self.from.min(hit.prelim_ss);
        self.to = self.to.max(end.min(self.length));
    }
}

/// No NCBI counterpart (scheduling only): `run` on each of `units` with a buffer for its letters:
/// each a job of its own on the threads of `pool`, with a buffer of its own that goes back to the
/// pool of buffers when it ends (so a thread holds one at a time), or, without threads, one after
/// another with one buffer. The error is the first one in the order of `units`.
fn ungapped_units<U: Send, E: Send>(
    units: Vec<U>,
    pool: &crate::utils::threading::SearchPool<'_>,
    run: &(impl Fn(U, &mut Vec<u8>) -> std::result::Result<(), E> + Sync),
) -> std::result::Result<(), E> {
    #[cfg(all(
        feature = "parallel",
        any(not(target_arch = "wasm32"), feature = "wasm-threads")
    ))]
    if pool.enabled() {
        use rayon::prelude::*;
        let done: Vec<std::result::Result<(), E>> = pool.install(|| {
            (units.into_par_iter().with_max_len(1))
                .map(|unit| {
                    let mut buffer = Vec::new();
                    let done = run(unit, &mut buffer);
                    database::x_done_bytes(buffer);
                    done
                })
                .collect()
        });
        return done.into_iter().collect();
    }
    let _ = pool;
    let mut buffer = Vec::new();
    let done = (units.into_iter()).try_for_each(|unit| run(unit, &mut buffer));
    database::x_done_bytes(buffer);
    done
}

/// No NCBI counterpart (only where the bytes are kept): makes `buffer` `length` bytes long, for a
/// writer of all of them (what it held stays in it). With LOSAT_X_BNMAPPED one of 1 MiB or more
/// comes from `utils::x_mapped::X_BYTES` (`database::x_done_bytes` gives it back).
fn x_letters_room(buffer: &mut Vec<u8>, length: usize) {
    if buffer.capacity() < length && x_bn_mapped() {
        let pool = &crate::utils::x_mapped::X_BYTES;
        pool.give(buffer);
        buffer.clear();
        pool.reserve(buffer, length);
    }
    buffer.resize(length, 0);
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_seqalign.cpp:1542-1547
// NCBI reference (598d8ae6): c++/src/objects/seq/seq_align_mapper_base.cpp:1288-1294, 2901-2904
/// LOSAT's refusal (`hsp_left_of_query`) of the first query of a batch whose final hit list keeps
/// an HSP that NCBI keeps outside its query context (`BlastnHsp::internal_q_offset_0`) with a
/// Seq-align query start below 0 in the query's record (`BlastnHsp::starts_left_of_record`: a
/// plus-strand HSP left of its context, a minus-strand one right of it, that the `-query_loc`
/// interval's start does not move to 0 or past it); `hit_lists`, `lengths`, `offsets` (the
/// intervals' starts, `Placements::offset`) and `records` (the searched records) are the
/// batch's, by query of the batch. A list that holds such an HSP is copied and made final as the
/// reports get it: a subject set's as `post_process_hits_and_write` finishes it, a database's
/// (finished after the traceback) without its HSPs of score 0; no list is copied in a search
/// without one (an ungapped X-drop of `INT_MIN`, `-xdrop_ungap 1e10`, gives them, remaining-gaps
/// X1b-o).
///
/// NCBI moves the query row of each Seq-align by the interval's start (`RemapToQueryLoc`,
/// blast_seqalign.cpp:1634 and 1641, before the subject's mapping): an ungapped search's
/// Dense-diag whatever its start, a gapped search's Dense-seg only at its starts at 0 or past it.
/// Of a subject set NCBI then maps each Seq-align of the batch to the subject's location in the
/// search (`s_RemapToSubjectLoc`, blast_seqalign.cpp:1630-1636): the query row of such an HSP maps
/// to nothing, which throws `CAnnotMapperException` (exit status 255) at
/// seq_align_mapper_base.cpp:1292 or 2902 (both seen with `-ungapped`, by task; a gapped HSP's
/// Dense-seg not reached).
/// Its start at 0 or past it is shown (`algorithm::blastn::pairwise::context_letters`;
/// remaining-gaps X1b-p).
fn left_of_query_refusal(
    args: &BlastnArgs,
    hit_lists: &[Option<BlastnHitList>],
    lengths: &[usize],
    offsets: &[usize],
    records: &[FastaRecord],
) -> Option<anyhow::Error> {
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_seqalign.cpp:1609-1628
    // An ungapped search's HSPs are Dense-diags (`x_UngappedHSPToDenseDiag`).
    let dense_diag = args.ungapped;
    let keeps_one = |hit_list: &BlastnHitList, offset: usize| {
        hit_list
            .hsplist_array
            .iter()
            .flat_map(|hsp_list| &hsp_list.hsps)
            .any(|hsp| hsp.starts_left_of_record(offset, dense_diag))
    };
    let q_idx = hit_lists.iter().enumerate().position(|(q_idx, hit_list)| {
        let offset = offsets.get(q_idx).copied().unwrap_or(0);
        let Some(hit_list) = hit_list
            .as_ref()
            .filter(|hit_list| keeps_one(hit_list, offset))
        else {
            return false;
        };
        let mut finished = hit_list.clone();
        finish_query_hit_list(
            &mut finished,
            lengths[q_idx],
            args.report_counts.hitlist_size,
            args.max_hsps_per_subject.unwrap_or(0),
            args.qcov_hsp_perc.unwrap_or(0.0),
            args.subject_besthit,
            args.culling_limit_value(),
            args.best_hit(),
            args.ungapped,
            true,
        );
        drop_hsps_of_score_zero(&mut finished);
        keeps_one(&finished, offset)
    })?;
    let id = records.get(q_idx).map_or(&[][..], FastaRecord::shown_id);
    Some(hsp_left_of_query(id, args.app().name()))
}

/// LOSAT's refusal of the query `query_id` in a `-subject` search whose final hit list keeps an
/// HSP with a Seq-align query start below 0 (`left_of_query_refusal`): NCBI stops with an
/// exception when mapping the alignment to the subject (`s_RemapToSubjectLoc`, exit status 255),
/// after what it wrote before (`fail_batch!` in `run_in_pool`). Database searches (`-db`) do not
/// remap subjects and handle class N HSPs in each report formatter (`left_of_query.rs`). `app` is
/// the running application (`Program::name`: BLASTN, or TBLASTX where it runs a BLASTN strategy).
#[cold]
#[inline(never)]
fn hsp_left_of_query(query_id: &[u8], app: &str) -> anyhow::Error {
    anyhow::anyhow!(
        "{app}: query {}: an HSP that NCBI BLAST+ keeps outside its query context (from an ungapped extension past an end of the context, such as with -xdrop_ungap 1e10) starts before the query's first letter, where NCBI BLAST+ stops with an exception when it maps the alignment to the subject (exit status 255); LOSAT refuses it after what NCBI BLAST+ writes before",
        String::from_utf8_lossy(query_id)
    )
}

/// The last step of the preliminary stage's finish of a subject's HSP list in an ungapped
/// (`-ungapped`) search: the HSPs below `-qcov_hsp_perc` percent of their query are deleted
/// (`Blast_HSPListReapByQueryCoverage`). It does not depend on the subject, so the collector's
/// caller makes it, where the subject's HSPs are given over.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1482-1541
fn ungapped_reap_query_coverage(
    hits: &mut Vec<PrelimHit>,
    query_cov_hsp_perc: f64,
    context_length: impl Fn(usize) -> usize,
) {
    reap_by_query_coverage(hits, query_cov_hsp_perc, |hit| {
        (
            hit.prelim_qs as i64,
            hit.prelim_qe as i64,
            context_length(hit.context_idx as usize) as i64,
        )
    });
}

/// LOSAT's refusal of a word cutoff whose arithmetic NCBI does in a way that overflows (memory
/// "no NCBI UB / overflow"): a context of 2^30 letters or more, or a search space beyond `Int8`.
/// The word cutoff of an ungapped search and of matrix-only scoring (`batch_setup::batch_cutoffs`).
/// `program` names the running application (`BlastnArgs::app`).
fn ungapped_cutoff_limit_error(limit: ungapped::CutoffLimit, program: &str) -> anyhow::Error {
    let what = match limit {
        ungapped::CutoffLimit::QueryLength => {
            "a query of 2^30 letters or more, whose doubled length overflows NCBI BLAST+'s 32-bit int in the ungapped word cutoff"
        }
        ungapped::CutoffLimit::SearchSpace => {
            "an average subject length whose ungapped word cutoff search space overflows NCBI BLAST+'s 64-bit int"
        }
    };
    anyhow::anyhow!(
        "{what} is not supported by LOSAT's {program} with -ungapped or with reward 0 and penalty 0 (matrix-only scoring)"
    )
}

/// What the query batches search (`search_query_batch`): the prepared subject set, or the
/// database, which is read in blocks for each batch (`database::search_blocks`).
#[derive(Clone, Copy)]
enum SubjectSource<'a> {
    Prepared(&'a PreparedSubjects<'a>),
    Database(&'a database::BlastnDatabase),
}

impl<'a> SubjectSource<'a> {
    /// The number of sequences and the total length (the real ones, also with `-dbsize`): a
    /// database's, as read at the formatter (`BlastnDatabase::metadata`).
    fn metadata(self) -> SubjectMetadata {
        match self {
            SubjectSource::Prepared(prepared) => prepared.metadata.clone(),
            SubjectSource::Database(database) => database.metadata(),
        }
    }

    // No NCBI counterpart: the schedules (`subjects_parallel`, the progress bar); it changes no
    // value NCBI computes.
    /// The number of subjects the search reads: the records, or the database's included
    /// sequences (`SeqDb::num_seqs`; the statistics' number, `metadata`, can be another).
    pub(super) fn num_subjects(self) -> usize {
        match self {
            SubjectSource::Prepared(prepared) => prepared.metadata.db_num_seqs as usize,
            SubjectSource::Database(database) => database.num_subjects(),
        }
    }

    /// The prepared subject set; none for a database.
    fn prepared(self) -> Option<&'a PreparedSubjects<'a>> {
        match self {
            SubjectSource::Prepared(prepared) => Some(prepared),
            SubjectSource::Database(_) => None,
        }
    }

    /// The database's ordinal-to-OID map (`SeqDb::oid_map`); `None` for a prepared `-subject` set.
    fn oid_map(self) -> Option<crate::seqdb::OidMap<'a>> {
        match self {
            SubjectSource::Database(database) => Some(database.oid_map()),
            SubjectSource::Prepared(_) => None,
        }
    }

    /// The OID of subject ordinal `ordinal`: the database's OID for `-db`, or `ordinal` itself
    /// for a prepared `-subject` set.
    fn subject_oid(self, ordinal: u32) -> u32 {
        match self {
            SubjectSource::Database(database) => database.oid_map().oid(ordinal).get(),
            SubjectSource::Prepared(_) => ordinal,
        }
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:129-153
/// What the reports show of the subjects (NCBI's `m_DbInfo` and `m_DbName`): the name of
/// outfmt 7's `# Database:` line and of the outfmt 0 `Database:` lines of a subject set
/// (`User specified sequence set (Input: PATH)`; the `-db` value for a database), the
/// counts, and for a database the lines of `GetBlastDbInfo` (`PairwiseDatabase`).
struct ShownSubjects {
    /// The name of the tabular and the other reports: `User specified sequence set (Input:
    /// PATH)` for a subject set (an imported strategy's subjects: an empty PATH), the `-db`
    /// value for a database.
    name: Vec<u8>,
    /// The pairwise report's name (`report::pairwise::subject_set_definition`; the `-db` value
    /// for a database): an empty input tag (an imported strategy's subjects) names no input
    /// (`I.blastn.sub.alone`).
    pairwise_name: Vec<u8>,
    /// The statistics' number of sequences, NCBI's `Int4` (`SubjectMetadata::db_num_seqs`).
    num_seqs: i32,
    /// The statistics' total length, NCBI's `Int8` (`SubjectMetadata::db_len_total`).
    total_letters: i64,
    database: Option<PairwiseDatabase>,
    /// Whether `taxdb.bti` is on NCBI's search path, for the custom tabular reports
    /// (`BlastnArgs::tabular_taxdb`; not found where it was not asked).
    tabular_taxdb_found: bool,
    /// The running application (`BlastnArgs::app`), the prefix of the formatter's warnings.
    app: crate::blastinput::app::Program,
    /// The run's `-html` data for the outfmt 0 to 4 prolog (`BlastnArgs::html_links`,
    /// `write_blastn_pairwise_prolog`); `None`: the plain prolog.
    html_links: Option<std::sync::Arc<crate::report::html_ids::HtmlLinks>>,
}

impl ShownSubjects {
    fn new(args: &BlastnArgs, source: SubjectSource<'_>) -> Self {
        let metadata = source.metadata();
        match source {
            SubjectSource::Prepared(_) => ShownSubjects {
                name: crate::report::pairwise::subject_set_name(args.subject_path()),
                pairwise_name: crate::report::pairwise::subject_set_definition(args.subject_path()),
                num_seqs: metadata.db_num_seqs,
                total_letters: metadata.db_len_total,
                database: None,
                tabular_taxdb_found: args.tabular_taxdb.unwrap_or(false),
                app: args.app(),
                html_links: args.html_links.clone(),
            },
            SubjectSource::Database(database) => ShownSubjects {
                name: database.name().to_vec(),
                pairwise_name: database.name().to_vec(),
                num_seqs: metadata.db_num_seqs,
                total_letters: metadata.db_len_total,
                database: Some(database.pairwise_database_masked(args.db_mask_resolved.as_ref())),
                tabular_taxdb_found: args.tabular_taxdb.unwrap_or(false),
                app: args.app(),
                html_links: args.html_links.clone(),
            },
        }
    }
}

/// One subject as the per-subject kernel (`SubjectPasses::search_subject`)
/// reads it: a record of a subject set, or a sequence of a database.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_setup_cxx.cpp:836-847
#[derive(Clone, Copy)]
struct BlastnSubjectRef<'a> {
    /// The number of bases.
    length: usize,
    /// The packed ncbi2na letters that the preliminary stage scans (four bases per byte,
    /// the count of the last byte's bases in its two low bits): the subject set's
    /// (`encode_subject_ncbi2na_packed`) or the database's stored data (`SubjectPacked`).
    packed: SubjectPacked<'a>,
    /// The letters of a subject set's record: its lowercase masks (`-lcase_masking`) and
    /// the traceback's BLASTNA letters come from them. `None` for a database sequence.
    letters: Option<&'a [u8]>,
    /// The BLASTNA letters of a database sequence in the traceback
    /// (`database::traceback_listed`), without sentinel bytes; `None` otherwise.
    blastna: Option<TracedLetters<'a>>,
    /// EXPERIMENT (LOSAT_X_BNSTORE): the packed subject of a subject set's record that keeps
    /// no letters: its lowercase masks and the traceback's BLASTNA letters come from it.
    store: Option<&'a PackedNucleotide>,
    /// EXPERIMENT (LOSAT_X_BNTBRANGE): with `blastna` decoded in ranges only, set when a
    /// traceback alignment met a fence (`alignment::x_fence`): the traceback stops, and
    /// `database::traceback_listed` traces the sequence again on the ranges of all that the
    /// alignments of its HSPs can read. `None` otherwise.
    x_fenced: Option<&'a std::sync::atomic::AtomicBool>,
    /// EXPERIMENT (LOSAT_X_BNTBRANGE): `x_fenced` again where a fence that stops the
    /// re-evaluation's extension over identical letters counts too
    /// (`filtering::purge_endpoints::reevaluate_hsp_with_ambiguities_gapped`). `None` where it does
    /// not: on the ranges of NCBI's own partial fetch, whose fence stops NCBI's extension too
    /// (NCBI keeps that result), and without ranges.
    x_walk_fenced: Option<&'a std::sync::atomic::AtomicBool>,
    /// EXPERIMENT (LOSAT_X_BNTBRANGE): the ranges of NCBI's own partial fetch where the sequence of
    /// several query lists is traced again on wider ones: an HSP that the re-evaluation's extension
    /// carries over an end of one of them sets `x_walk_fenced` too
    /// (`alignment::x_fence::x_walk_crosses`). Empty otherwise.
    x_walk_ends: &'a [(usize, usize)],
    /// The block of the preliminary stage that a database sequence was read in
    /// (`database::block_subject`), whose masks a search with `-db_soft_mask` reads once for all
    /// its sequences (`database::BlastnDatabase::seq_ranges_into`) and whose data an `-ungapped`
    /// search re-evaluates the sequence's HSPs on (`database::BlastnDatabase::with_blastna`).
    /// `None` otherwise.
    block: Option<&'a database::StageBlock<'a>>,
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/seqsrc_seqdb.cpp:323-328
// NCBI reference (598d8ae6): c++/src/algo/blast/api/seqsrc_seqdb.cpp:375
// NCBI's search lends a database sequence's bytes in its mapping of the volume; LOSAT reads a
// long sequence's bytes where they are needed.
/// No NCBI counterpart (where LOSAT keeps its bytes): where the stored bytes of a subject
/// (`BlastnSubjectRef::packed`) are. Small (it is copied with each subject): a slice, or the
/// block that holds a deferred sequence, which owns where its bytes come from
/// (`database::StageWindow`).
#[derive(Clone, Copy)]
enum SubjectPacked<'a> {
    /// All stored bytes are in memory: a subject set's record, a stored subject, or a database
    /// sequence that its block of the preliminary stage holds whole.
    InBlock(&'a [u8]),
    /// The last sequence of a block of the preliminary stage whose stored bytes pass one job's
    /// (`database::StageBlock::deferred`): they stay in the file.
    Deferred(&'a database::StageBlock<'a>),
}

// The whole reads of `x_db_cut::x_one_thread_error`, built where it is, and of the tests; the
// search takes a deferred sequence's bytes chunk by chunk (`database::StageWindow`).
#[cfg(any(
    test,
    all(
        feature = "parallel",
        any(not(target_arch = "wasm32"), feature = "wasm-threads")
    )
))]
impl<'a> SubjectPacked<'a> {
    /// The number of stored bytes (`length / 4 + 1`).
    fn stored_len(&self) -> usize {
        match self {
            SubjectPacked::InBlock(packed) => packed.len(),
            SubjectPacked::Deferred(block) => block.deferred().stored,
        }
    }

    /// The stored bytes `[from, to)` (`from < to <= stored_len()`): in memory, or a deferred
    /// sequence's in `window` (its own; `None` before its first bytes), read there where it does not
    /// hold them (`database::StageWindow::x_held`). `None` when that read fails: its error is the
    /// block's, which the loop that searched the block returns.
    fn bytes<'s>(
        &self,
        from: usize,
        to: usize,
        window: &'s mut Option<database::StageWindow<'a>>,
    ) -> Option<&'s [u8]>
    where
        'a: 's,
    {
        match *self {
            SubjectPacked::InBlock(packed) => Some(&packed[from..to]),
            SubjectPacked::Deferred(block) => {
                let window = window.get_or_insert_with(|| block.x_window());
                let held = window.x_held(from, to)?;
                Some(&held.packed[from - held.from..to - held.from])
            }
        }
    }

    /// All stored bytes (`bytes(0, stored_len())`): a deferred sequence's whole stored bytes are
    /// read into `window` (cold: a sequence of more than 5,000,003 letters). `None` when that read
    /// fails.
    fn whole<'s>(&self, window: &'s mut Option<database::StageWindow<'a>>) -> Option<&'s [u8]>
    where
        'a: 's,
    {
        self.bytes(0, self.stored_len(), window)
    }
}

impl<'a> BlastnSubjectRef<'a> {
    /// The record `record` of a subject set, with its packed letters `packed`.
    fn record(record: &'a FastaRecord, packed: &'a [u8]) -> Self {
        BlastnSubjectRef {
            length: record.seq().len(),
            packed: SubjectPacked::InBlock(packed),
            letters: Some(record.seq()),
            blastna: None,
            store: None,
            x_fenced: None,
            x_walk_fenced: None,
            x_walk_ends: &[],
            block: None,
        }
    }

    /// EXPERIMENT (LOSAT_X_BNSTORE): a record of a subject set held as the packed subject
    /// `store`; the preliminary stage scans its own packed bytes.
    fn packed_record(store: &'a PackedNucleotide) -> Self {
        BlastnSubjectRef {
            length: store.len(),
            packed: SubjectPacked::InBlock(store.packed()),
            letters: None,
            blastna: None,
            store: Some(store),
            x_fenced: None,
            x_walk_fenced: None,
            x_walk_ends: &[],
            block: None,
        }
    }
}

/// What both stages of `search_subject` read of one call: the subject's index, trace id and
/// length. Built once per call, after its early return without a valid context, for
/// `prelim_subject::prelim_subject` or `traceback_subject::traceback_subject`; the batch's values
/// (the queries, their contexts, the effective search spaces, the cutoffs, the LOSAT_TIMING
/// counters) are read from the stage's batch (`PrelimBatch`, `TraceBatch`), built once per batch,
/// or with the statistics of each subject from `SubjectPasses::special_subject`'s copy of it.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1412-1413,1446
/// (`BLAST_PreliminarySearchEngine`'s loop on the subjects)
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_traceback.c:1521
/// (`BLAST_ComputeTraceback_MT`'s loop on the subjects' batches)
/// The trace id has no NCBI counterpart.
struct SubjectCtx<'a> {
    s_idx: usize,
    s_id: &'a str,
    s_len_full: usize,
}

impl SubjectCtx<'_> {
    /// LOSAT_DEBUG_BLASTN: the subject's cutoffs (the batch's `cutoff_scores`), printed by each
    /// stage of `search_subject` before it searches the subject (`prelim_subject::prelim_subject`,
    /// `traceback_subject::traceback_subject`). No NCBI counterpart (a LOSAT diagnostic line).
    fn debug_cutoffs(&self, cutoff_scores: &[i32]) {
        crate::report::ostream::diag_line!(
            "[BLASTN_DEBUG] Subject {} (len={}): cutoff_scores={:?}",
            self.s_id,
            self.s_len_full,
            cutoff_scores
        );
    }
}

/// The results of one query batch, with the values of its query contexts that the reports
/// use.
struct QueryBatch {
    hit_lists: Vec<Option<BlastnHitList>>,
    good_init_extends: u64,
    searched: bool,
    query_masks: Vec<Vec<MaskedInterval>>,
    context_karlin: Vec<Option<ContextKarlin>>,
    query_eff_searchsp: Vec<i64>,
    /// The preliminary hit lists of a query chunk, one per query part
    /// (`BatchStage::ChunkPrelim`).
    chunk_prelim_lists: PrelimHitLists,
    /// The batch's `LOSAT_TIMING` lines (`blastn_timing_text`; empty without it), which
    /// `run_in_pool` writes to standard error when it takes the batch, where the search wrote
    /// them before.
    timing: String,
    /// The first of the batch's fetches with `check_oid_exclusion` (the traceback's, or the
    /// ungapped re-evaluation's) that read a header with a UTF8String where a VisibleString is
    /// expected: NCBI's warning comes there, before its Seq-aligns' reads (`read_titles`).
    fetched_utf8: Option<crate::seqdb::SeqLocation>,
}

/// Whether a `BatchStage::Search` call runs only the batch's set-up (`refused_batch_setup_error`),
/// and if so whether NCBI splits the refused batch (`Split`: skip whole-batch subject checks and
/// sequence-file reads so the chunk loop checks them in NCBI's order; `Whole`: run them as for a
/// non-split batch).
#[derive(Clone, Copy, PartialEq, Eq)]
enum SetupOnly {
    No,
    Whole,
    Split,
}

/// Which of NCBI's stages `search_query_batch` runs for its queries.
#[derive(Clone, Copy)]
enum BatchStage<'a> {
    /// The preliminary search and the traceback of a query batch (`CLocalBlast::Run`). A
    /// batch that NCBI splits has its preliminary search run in query chunks
    /// (`search_query_chunks`), which need where each query's searched letters start in
    /// its record (`-query_loc`).
    ///
    /// `query_masks` are the masks of the batch's queries when the loop has made them
    /// (`-window_masker_db`, whose errors stop the batch before its search); `None`: made here.
    /// `lower_case_before`: whether the letter before each query's interval is lower case, which
    /// the chunks restrict too (empty without a range, without `-lcase_masking` and with
    /// `-window_masker_db`). `masks_outside`: with `-filtering_db`, the masks next to each query's
    /// interval that the batch's masks joined (`repeat_filter::MasksOutside`; empty without them).
    ///
    /// `last`: the batch loop reads no batch after this one (`batches_follow`), so the loop's
    /// keep of LOSAT_X_MBLUTKEEP frees its table after the batch's preliminary stage
    /// (`x_lut_drop::after_prelim`), and its `qs` (LOSAT_X_CSRQSKEEP) once the batch's tables are
    /// built (`BatchStage::x_last_tables`).
    ///
    /// `setup_only`: the set-up of the batch alone, up to its checks of the subjects
    /// (`context_statistics`), which ends with `SetUpOnly` where they pass: the set-up of a batch
    /// that LOSAT refuses (`query_batch::refused_batch_error`; line WQA D10 round 5, 2026-11-20).
    Search {
        query_offsets: &'a [usize],
        query_masks: Option<&'a [Vec<MaskedInterval>]>,
        lower_case_before: &'a [bool],
        masks_outside: &'a [MasksOutside],
        last: bool,
        setup_only: SetupOnly,
        /// By query of the batch, those whose ids repeat an earlier record's, which NCBI's set-up
        /// reads in that record (`query_batch::RepeatQuery`, line RG-KB item 7d): empty in every
        /// other batch.
        repeats: &'a [Option<crate::blastinput::query_batch::RepeatQuery>],
    },
    /// The preliminary search of one query chunk of a split batch
    /// (`SplitQuery_CreateChunkData`), with the masks of its query parts and the search
    /// spaces of the batch's contexts.
    ///
    /// EXPERIMENT (LOSAT_X_CSRQSKEEP) `x_last`: the last chunk of the batch loop's last batch, after
    /// whose tables no build follows (`BatchStage::x_last_tables`), so the loop's keep frees the
    /// `qs` it holds once they are built and takes none back when they drop
    /// (`x_mb_lut_keep::Keep::close_qs`).
    ChunkPrelim {
        query_masks: &'a [Vec<MaskedInterval>],
        batch_eff_searchsp: &'a [i64],
        x_last: bool,
        setup_only: bool,
    },
}

impl BatchStage<'_> {
    /// Whether the batch loop builds no lookup table after this call's (EXPERIMENT
    /// LOSAT_X_MBLUTKEEP, LOSAT_X_CSRQSKEEP; no NCBI counterpart, memory only): the loop's last
    /// batch (`Search`'s `last`; a split one builds none of its own, after its chunks') or the last
    /// chunk of a split last batch (`ChunkPrelim`'s `x_last`). The one test of it for the loop's
    /// keep: it closes the keep to `qs` once these tables are built and frees its table after the
    /// last batch's preliminary stage, and before it the megablast table's prefault round advises
    /// nothing on a fresh table the keep may give a later build (`LookupInputs`'s `x_kept_later`).
    fn x_last_tables(self) -> bool {
        matches!(
            self,
            BatchStage::Search { last: true, .. } | BatchStage::ChunkPrelim { x_last: true, .. }
        )
    }
}

/// The end of a batch's or chunk's set-up alone (`setup_only`) whose checks pass: `0` is whether
/// any context was valid. Never shown: the refusal of the batch takes its place.
#[derive(Debug, PartialEq, Eq)]
struct SetUpOnly(bool);

impl std::fmt::Display for SetUpOnly {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str("the set-up of the batch passes")
    }
}

impl std::error::Error for SetUpOnly {}

/// Whether `run_in_pool`'s batch loop reads a batch from input record `input_start` of
/// `records`: records are left, or what ends the reading after them (`reading`: blank lines or
/// an error, `QueryReading::reads_past_records`) has not come yet (`reading_ended`).
///
/// NCBI reference (598d8ae6): c++/src/app/blast/blastn_app.cpp:277
fn batches_follow(
    input_start: usize,
    records: usize,
    reading: &QueryReading,
    reading_ended: bool,
) -> bool {
    input_start < records || (reading.reads_past_records() && !reading_ended)
}

/// One batch of `run_in_pool`'s loop, whether read live in one pass (`x_query_stream::Mode::Live`)
/// or cut from a pre-known `QueryInput`.
struct LoopBatch<'a> {
    input_end: usize,
    start: usize,
    end: usize,
    records: x_query_stream::BatchRecords<'a>,
    input_lengths: std::borrow::Cow<'a, [usize]>,
    /// Whether the `-query_loc` range skips each of the batch's input records
    /// (`QueryInput::skipped`): the reader's flags with `Mode::Live`, else `query_input`'s.
    skipped: std::borrow::Cow<'a, [bool]>,
    searched_lengths: std::borrow::Cow<'a, [usize]>,
    offsets: std::borrow::Cow<'a, [usize]>,
    ordinals: std::borrow::Cow<'a, [usize]>,
    /// With `Mode::Live`, the batch's own placements (empty without `-query_loc`); `None` when
    /// `query_input.placements` holds the run's placements.
    live_placements: Option<Placements>,
    error: Option<(crate::blastinput::fasta_reader::ReadError, Vec<u8>)>,
    last: bool,
}

/// Reads or slices the next batch for `run_in_pool`'s batch loop.
#[allow(clippy::too_many_arguments)]
fn next_loop_batch<'a>(
    queries: x_query_stream::Queries<'a>,
    query_input: &'a QueryInput,
    lengths: &'a [usize],
    query_offsets: &'a [usize],
    batch_count: &mut Option<BatchCount>,
    reading: &mut QueryReading,
    reading_ended: &mut bool,
    input_start: usize,
    batch_size: u32,
    parallel_pool: &crate::utils::threading::SearchPool<'_>,
) -> Result<LoopBatch<'a>> {
    if queries.is_live() {
        let live = queries.next_live_batch(batch_size);
        let offsets = if live.placements.ranged() {
            live.placements.0.iter().map(|p| p.offset).collect()
        } else {
            vec![0; live.searched_lengths.len()]
        };
        return Ok(LoopBatch {
            input_end: live.input_end,
            start: live.searched_start,
            end: live.searched_end,
            records: x_query_stream::BatchRecords::Live {
                input: live.input,
                cut: live.cut,
            },
            input_lengths: std::borrow::Cow::Owned(live.input_lengths),
            skipped: std::borrow::Cow::Owned(live.skipped),
            searched_lengths: std::borrow::Cow::Owned(live.searched_lengths),
            offsets: std::borrow::Cow::Owned(offsets),
            ordinals: std::borrow::Cow::Owned(live.ordinals),
            live_placements: Some(live.placements),
            error: live.error,
            last: live.last,
        });
    }
    let (input_end, reached_size) = BatchCount::next_batch(
        batch_count.as_mut(),
        &|record| queries.believed(record),
        &query_input.input_lengths,
        &query_input.skipped,
        input_start,
        batch_size,
    );
    let std::ops::Range { start, end } = query_input.searched_in(input_start..input_end);
    let reading_ends_here = input_end == query_input.input_lengths.len()
        && !reached_size
        && reading.reads_past_records();
    let records = queries.batch_in(input_start..input_end, start..end, parallel_pool)?;
    let error = if reading_ends_here {
        *reading_ended = true;
        match std::mem::replace(reading, QueryReading::End) {
            QueryReading::Error { error, warnings } => Some((error, warnings)),
            _ => None,
        }
    } else {
        None
    };
    let last = !batches_follow(
        input_end,
        query_input.input_lengths.len(),
        reading,
        *reading_ended,
    );
    Ok(LoopBatch {
        input_end,
        start,
        end,
        records,
        input_lengths: std::borrow::Cow::Borrowed(
            &query_input.input_lengths[input_start..input_end],
        ),
        skipped: std::borrow::Cow::Borrowed(&query_input.skipped[input_start..input_end]),
        searched_lengths: std::borrow::Cow::Borrowed(&lengths[start..end]),
        offsets: std::borrow::Cow::Borrowed(&query_offsets[start..end]),
        ordinals: if query_input.ordinals.len() >= end {
            std::borrow::Cow::Borrowed(&query_input.ordinals[start..end])
        } else {
            std::borrow::Cow::Owned((start..end).collect())
        },
        live_placements: None,
        error,
        last,
    })
}

/// Under `-parse_deflines`, the scopes of the run's query batches (`QueryScopes`) of a call that
/// writes the formats `formats`, with what NCBI's set-up of a refused batch reads (`-query_loc`,
/// `-strand minus`, the filtering of the letters: `ScopeRefusal`).
fn blastn_query_scopes(
    args: &BlastnArgs,
    queries: &x_query_stream::Queries<'_>,
    subject_records: bool,
    formats: &[BlastnOutputFormat],
) -> Option<crate::blastinput::query_batch::QueryScopes> {
    let xml = formats.contains(&BlastnOutputFormat::Xml);
    let query_range = parse_optional_range(args.query_loc.as_deref(), RangeRole::Query)
        .ok()
        .flatten();
    crate::blastinput::query_batch::QueryScopes::of_search(
        args.parse_deflines,
        subject_records,
        xml,
        "BLASTN",
    )
    .map(|scopes| scopes.named(args.app().name()))
    .map(|scopes| match queries {
        x_query_stream::Queries::Records { input, .. } if xml && !subject_records => {
            scopes.with_whole_run_of(input)
        }
        _ => scopes,
    })
    .map(|scopes| {
        scopes
            .with_batch_scope(args.batch_scope.clone())
            .after_calls(args.first_query_ordinal > 0)
            .with_query_range(query_range)
            .with_strand(QueryStrand::from_option(&args.strand))
            .with_query_masks(args.query_masks())
            // Beside outfmt 5, the other formats of a database search keep one batch's scope;
            // outfmt 5 finds a later batch's query (`QueryScopes::with_batch_starts`), and the
            // description lines look a display id up in their batch's scope alone
            // (`QueryScopes::with_batch_keys`).
            .with_batch_starts(!subject_records)
            .with_batch_keys(
                !subject_records
                    && formats
                        .iter()
                        .any(|format| matches!(format, BlastnOutputFormat::Pairwise(_))),
            )
    })
}

/// The refusal of a batch (`refusal`, taken) that comes before its `-export_search_strategy`
/// request (`request`), which NCBI writes with the earlier record's letters for the repeated id (no
/// request of the batch is written then): every refusal but one that keeps the batch's repeats
/// (`ScopeRefusal::keeps_repeats`: NCBI's set-up of the batch then fails, line RG-KB item 7d),
/// whose request is written with them as NCBI's scope finds them before that failure.
/// (Round 4 of line WQA D10 refused after the search, and wrote the batch's request.)
fn early_refusal(refusal: &mut Option<anyhow::Error>, request: bool) -> Option<anyhow::Error> {
    refusal.take_if(|refusal| request && !ScopeRefusal::keeps_repeats(refusal))
}

/// The batch of the input records `input` (`batch`, from `queries`; its searched queries
/// `searched`, the loop's; `skipped`, whether the `-query_loc` range skips each of them: the
/// batch's own slice of the skip flags, `LoopBatch::skipped`, the same set as
/// `QueryInput::skipped` holds for that batch) added to the run's scopes of
/// the queries under `-parse_deflines` (`QueryScopes::add_batch`; `scopes`): LOSAT's refusal of the
/// batch (`query_batch::ScopeRefusal`), and by query of the batch those whose ids repeat an
/// earlier record's in a batch that NCBI searches (`query_batch::RepeatQuery`, line RG-KB item
/// 7d), whose records `batch` then holds as NCBI's set-up holds them
/// (`x_query_stream::Queries::repeat_views`, whose refusal is the batch's where it cannot make
/// them). Empty where no query of the batch is one, as in every other run: nothing is copied.
/// With `-export_search_strategy` (`request`), a refused batch that keeps its repeats
/// (`query_batch::ScopeRefusal::repeats`: NCBI's set-up of the batch then fails) holds them as
/// NCBI's scope finds them too, for the batch's request written before that failure; the refusal
/// is returned with no repeats (the batch is not searched).
fn add_batch_to_scopes<'a>(
    scopes: Option<&mut crate::blastinput::query_batch::QueryScopes>,
    queries: x_query_stream::Queries<'a>,
    batch: &mut x_query_stream::BatchRecords<'a>,
    kept: &mut x_query_stream::Kept,
    (query_input, skipped): (&QueryInput, &[bool]),
    (input, searched): (std::ops::Range<usize>, std::ops::Range<usize>),
    request: bool,
) -> (
    Option<anyhow::Error>,
    Vec<Option<crate::blastinput::query_batch::RepeatQuery>>,
) {
    use crate::blastinput::query_batch::QueryScopes;
    let Some(scopes) = scopes else {
        return (None, Vec::new());
    };
    if let Err(refusal) = scopes.add_batch(batch.input(), skipped, searched.start) {
        let kept_repeats = ScopeRefusal::of(&refusal)
            .and_then(ScopeRefusal::repeats)
            .filter(|_| request);
        if let Some(kept_repeats) = kept_repeats {
            let mut repeats = vec![None; searched.len()];
            for &(query, repeat) in kept_repeats {
                repeats[query - searched.start] = Some(repeat);
            }
            if let Err(error) = queries.repeat_views(
                batch,
                &repeats,
                kept,
                query_input,
                input.start,
                searched.start,
            ) {
                return (Some(error), Vec::new());
            }
        }
        return (Some(refusal), Vec::new());
    }
    // (Two searches of the run's repeats, none in a run without repeated ids: no work by query.)
    if QueryScopes::repeats_in(Some(&*scopes), searched.clone()).is_empty() {
        return (None, Vec::new());
    }
    let repeats: Vec<_> = searched
        .clone()
        .map(|query| QueryScopes::repeat(Some(&*scopes), query))
        .collect();
    if scopes.views_applied() {
        return (None, repeats);
    }
    match queries.repeat_views(
        batch,
        &repeats,
        kept,
        query_input,
        input.start,
        searched.start,
    ) {
        Ok(()) => (None, repeats),
        Err(refusal) => (Some(refusal), Vec::new()),
    }
}

/// The posts of the search start of a batch searched by `run_in_pool` (`searched`): the search's
/// first request of the database's OIDs, NCBI's lines of the alias files' id lists where it builds
/// the OID list there (the run's first batch NCBI searches, `QueryBatch::searched`, a failed one
/// where its search made the request, `request_search_oids`; none after;
/// `common::database::batch_search_start`). None for a prepared subject set.
fn batch_search_start(source: SubjectSource<'_>, searched: &Result<QueryBatch>) -> Posts {
    match source {
        SubjectSource::Database(database) => {
            use crate::algorithm::common::database::{batch_search_start, failed_search_posts};
            match searched {
                Ok(batch) => batch_search_start(&database.db, batch.searched),
                Err(_) => failed_search_posts(&database.db),
            }
        }
        SubjectSource::Prepared(_) => Posts::new(),
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1409-1426
/// The search's first request of the database's OIDs (`GetNextOIDChunk`), after the batch's
/// set-up, where the search reads its first subject: NCBI builds its OID list there
/// (`SeqDb::set_up_search_oid_list`), so a batch that fails from there on has the lines of the
/// alias files' id lists before its error (`batch_search_start`), and one whose set-up fails
/// has none (NCBI 2.17.0, probe `bn.nsh` of line DBID dlz-alias-sl: the average subject length).
/// Nothing for a prepared subject set. Out of line: a call per batch, and no code of it in the
/// very large functions that search a batch.
#[inline(never)]
fn request_search_oids(subjects: SubjectSource<'_>) {
    if let SubjectSource::Database(database) = subjects {
        database.db.set_up_search_oid_list();
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/split_query_cxx.cpp:145-171
/// Whether the search of a chunk of a negative CHUNK_SIZE (`search_query_batch_inner`) would read
/// its first subject: a subject in hand and a sequence file that can be read. The search's first
/// request of OIDs (`request_search_oids`) is made then, before LOSAT's refusal
/// (`query_split::negative_split_refusal`, decision D13 of PD-LOSAT-NCBI-DEFECTS). Out of line, as
/// that request.
#[cold]
#[inline(never)]
fn negative_split_reads(subjects: SubjectSource<'_>) -> bool {
    let reads = subjects.num_subjects() > 0
        && match subjects {
            SubjectSource::Database(database) => database.sequence_file_read_error().is_none(),
            SubjectSource::Prepared(_) => true,
        };
    if reads {
        request_search_oids(subjects);
    }
    reads
}

/// Reported `(query, oid, ranges, false)` entries of `batch_hit_lists` (starting at `start`) for
/// `common::database::refuse_reported_ids_of_queries`.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/api/local_blast.cpp:283-293
fn batch_reported_subjects(
    batch_hit_lists: &[Option<BlastnHitList>],
    start: usize,
) -> impl Iterator<
    Item = (
        usize,
        u32,
        impl Fn() -> Vec<std::ops::Range<usize>> + '_,
        bool,
    ),
> + '_ {
    batch_hit_lists
        .iter()
        .enumerate()
        .flat_map(move |(query, hit_list)| {
            hit_list.iter().flat_map(move |hit_list| {
                let count = hit_list.hsplist_count.min(hit_list.hsplist_array.len());
                hit_list.hsplist_array[..count].iter().map(move |hsp_list| {
                    let ranges = move || {
                        hsp_list
                            .hsps
                            .iter()
                            .map(|hsp| {
                                hsp.s_start.min(hsp.s_end).saturating_sub(1)
                                    ..hsp.s_start.max(hsp.s_end)
                            })
                            .collect()
                    };
                    (start + query, hsp_list.oid, ranges, false)
                })
            })
        })
}

/// Checks the reported database sequences of one query batch against the queries in NCBI's scope
/// (`common::database::refuse_reported_ids_of_queries`), noting found queries' Bioseqs in
/// `query_bioseqs` where the run writes them and returning any refusal held until after the
/// batch's prefetch (`BatchQueries::held`). Each format of the call is judged as its command line
/// alone (`query_bioseq::per_format`, line RG item X7-2h): `refusals`, 1:1 with `output_formats`,
/// fail the call or the format alone.
#[allow(clippy::too_many_arguments)]
fn check_batch_found_queries(
    database: &database::BlastnDatabase,
    titles: &database::DatabaseTitles,
    batch_hit_lists: &[Option<BlastnHitList>],
    (output_formats, refusals): (&[BlastnOutputFormat], &mut [FormatOutput<'_>]),
    hits_collected: bool,
    parsed: crate::algorithm::common::database::ParsedShown,
    (queries, run_skipped): (&x_query_stream::Queries<'_>, Option<&[bool]>),
    batch_records: &x_query_stream::BatchRecords<'_>,
    (batch_lengths, batch_input_lengths, batch_skipped): (&[usize], &[usize], &[bool]),
    (start, input, ranged, xml): (usize, std::ops::Range<usize>, bool, bool),
    query_scopes: Option<&crate::blastinput::query_batch::QueryScopes>,
    (batch_scope, scope_first, earlier): (
        &dyn Fn(usize) -> crate::seqid::relation::QueryIndex,
        usize,
        &crate::report::query_bioseq::EarlierQueries,
    ),
    query_bioseqs: &mut crate::report::query_bioseq::FoundShown,
    program: &str,
) -> Result<Option<anyhow::Error>> {
    let searched = batch_records.searched();
    // The found queries' letters where a report or the caller's hit records
    // (`hits_collected`, whose rows read them) read them, none else (the one rule of the kept
    // letters, `BlastnOutputFormat::reads_letters`; X7-2b P4-2): their Bioseqs then hold none
    // (`FoundBioseq::letters`), also where the records keep theirs (`-query_loc`,
    // `LOSAT_X_BNQPACK=0`).
    let found_letters = hits_collected
        || output_formats
            .iter()
            .any(|format| format.reads_letters(true));
    fn query_ref(
        record: &FastaRecord,
        length: usize,
        found_letters: bool,
    ) -> crate::report::query_bioseq::QueryRecordRef<'_> {
        crate::report::query_bioseq::QueryRecordRef {
            length,
            letters: if found_letters { record.seq() } else { &[] },
            ..crate::report::query_bioseq::QueryRecordRef::of(record)
        }
    }
    // The scope's span of the batch (`QueryScopes::span_of`). Where it starts before the batch
    // (the scope of the whole run: outfmt 5 against a database, with the input records held),
    // the searched queries of the run up to the batch's, so that a later batch finds an earlier
    // batch's query, as NCBI's scope keeps the queries of the batches before, and not a later
    // batch's (tblastx's form; `FoundShown` reads a span's holders as far as `record` gives
    // them).
    let span = query_scopes.map(|scopes| scopes.span_of(start));
    let run_searched = match queries {
        x_query_stream::Queries::Records { searched: run, .. }
            if span.as_ref().is_some_and(|span| span.start < start) =>
        {
            run.get(..start + searched.len())
        }
        _ => None,
    };
    let record = |query: usize| {
        if let Some(run) = run_searched {
            let record = run.get(query)?;
            record.believed()?;
            return Some(query_ref(record, record.seq().len(), found_letters));
        }
        // `batch_records.batch_queries()` drops `record.sequence` under `LOSAT_X_BNQPACK`,
        // so read the query length from `batch_lengths` (set before the search); its
        // letters are kept where a report reads them (`x_query_drop::Rule::found_queries`).
        // The check notes no own id under `-query_loc` (`SeenRun::shows`), whose searched
        // records are cut.
        let q_idx = query.checked_sub(start)?;
        let record = searched.get(q_idx)?;
        record.believed()?;
        Some(query_ref(record, *batch_lengths.get(q_idx)?, found_letters))
    };
    let writers = found_writers(output_formats, false);
    // How the found query's record compares with the sequence (`compare_found`): the
    // batch's input records, whole under `-query_loc` too (its searched records are cut),
    // as NCBI's reader adds the whole record to its scope and searches its range
    // (`blast_fasta_input.cpp:395, 458-460`). Their lengths are the input lengths read
    // before the search: a run whose reports read no query letter drops the records'
    // letters after the encoding (`x_query_drop`, `reads_query_letters`), and keeps them
    // where a report reads the found query's letters (the fields of the letters; SAM's
    // `SQ` with a database with parsed Seq-ids, `Rule::found_queries`).
    // A query of the batches before, which outfmt 5's scope finds, is one of the run's input
    // records; where the loop no longer holds them (it reads the records batch by batch), one
    // that it kept (`EarlierQueries`).
    let input_records = batch_records.input();
    let found = |subject: &crate::report::db_subject::ParsedSubject,
                 ordinal: u32,
                 ranges: &[std::ops::Range<usize>],
                 need_letters: bool| {
        let before = || match queries {
            x_query_stream::Queries::Records { input: run, .. } if xml => {
                let run = &run[..input.start];
                let index = crate::report::query_bioseq::found_index(subject, run)?;
                Some((&run[index], run[index].seq().len()))
            }
            _ => earlier.found(subject),
        };
        let found = crate::report::query_bioseq::found_index(subject, input_records)
            .map(|index| (&input_records[index], batch_input_lengths[index]))
            .or_else(before);
        let Some((record, length)) = found else {
            return Default::default();
        };
        if !need_letters {
            return crate::report::query_bioseq::compare_found_length(
                length,
                crate::report::query_bioseq::found_length(&database.db, ordinal),
                ranges,
            );
        }
        crate::report::query_bioseq::compare_found(
            &record.sequence,
            length,
            &database.db,
            ordinal,
            ranges,
        )
    };
    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_fasta_input.cpp:395
    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_fasta_input.cpp:450-453
    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_input.cpp:153-155
    // The batch's input records that the `-query_loc` range skips (`QueryInput::skipped`, by
    // record of the batch), numbered in the run's input, each with the number of the batch's
    // searched queries before it: NCBI's reader adds them to the batch's scope in the input's
    // order before it throws for their range, which the batch's loop passes over, and a
    // description line's lookup by a display id finds them (line RG item X7-3 b-6b,
    // `SeenRun::skipped`). The check asks the span of the batch's first searched query alone;
    // none where the range skips no record of the run (`run_skipped`, `span_skipped`).
    let skipped = |first: usize| {
        batch_skipped_records(
            (first, start, ranged),
            None,
            (run_skipped, batch_skipped),
            (input.clone(), input_records, batch_input_lengths),
            searched.len(),
            &|record, length| query_ref(record, length, found_letters),
        )
    };
    // The batch's searched queries in the scope's span; the run's up to the batch's where
    // `record` reads them (`run_searched`).
    let known = match span {
        Some(span) if span.end != usize::MAX => start..start + searched.len(),
        Some(span) if run_searched.is_some() => span.start..usize::MAX,
        _ => start..usize::MAX,
    };
    // Without `-parse_deflines`, the generated ids of the batch's input records, in outfmt
    // 5 those of the whole run (of a stream of records by their numbers, `Query_N`), of
    // which the scope at the batch's prefetch holds those up to the batch's last record.
    let generated = || batch_scope(usize::MAX);
    let later = (xml && !matches!(queries, x_query_stream::Queries::Records { .. }))
        .then(|| 1..queries.total_input_records().map_or(usize::MAX, |n| n + 1));
    // The record of each number of that scope, whose Bioseq the reports write for a
    // sequence that it finds (line RG item X7-2b, `GeneratedQueries::with_records`):
    // whole under `-query_loc`, its length the input length, its letters where kept (as
    // `found`). The batch's input records hold the numbers from `scope_first` (the batch's
    // first input record of the run where the records are read batch by batch: the scope kept
    // of the batches read, `xml_scope`, or `EarlierQueries::scope_with`); those of the batches
    // before, which the run no longer holds there, are the records that the loop kept where the
    // database may hold their ids (`earlier`, line RG item X7-2c, decision XT-X7-2c-3); a record
    // not kept gives none, so that LOSAT refuses such a find (its reports cannot write that
    // query) instead of writing another query's record.
    let (scope_records, scope_lengths, scope_first): (&[FastaRecord], Option<&[usize]>, usize) =
        match queries {
            x_query_stream::Queries::Records { input, .. } if xml => (&input[..], None, 0),
            _ => (input_records, Some(batch_input_lengths), scope_first),
        };
    let found_record = |item: usize| {
        let (record, length) = match item.checked_sub(scope_first) {
            Some(at) => {
                let record = scope_records.get(at)?;
                let length = match scope_lengths {
                    Some(lengths) => *lengths.get(at)?,
                    None => record.seq().len(),
                };
                (record, length)
            }
            None => earlier.record(item)?,
        };
        Some(query_ref(record, length, found_letters))
    };
    let batch_queries = crate::blastinput::query_batch::BatchQueries::of(
        query_scopes,
        &generated,
        later,
        input.clone(),
    )
    .with_records(&found_record, false);
    // A query of another batch that outfmt 5's scope finds (the same numbers: the run's input
    // records), with the reported sequence's letters (`SeenRun::other_batches`).
    let other_letters =
        |ordinal: u32| crate::report::query_bioseq::found_letters(&database.db, ordinal);
    let other_batches = crate::report::query_bioseq::OtherBatches {
        record: &found_record,
        letters: &other_letters,
        load_throws: &|_, _| false,
        domain: &crate::report::query_bioseq::no_domain,
    };
    // The walk of the formats `writers` (all of the call's, or one alone, `per_format`).
    let walk = |writers: &crate::report::query_bioseq::FoundWriters<'_>,
                _: crate::report::query_bioseq::FormatWalk|
     -> Result<()> {
        let run = crate::report::query_bioseq::SeenRun {
            can_show: !ranged,
            known: known.clone(),
            record: &record,
            skipped: &skipped,
            protein: false,
            writers: Some(writers),
            shown: Default::default(),
            taxdb: database.taxdb_found(),
            // The walk leaves a found sequence out (`CallReads::found`).
            loads_found: false,
            load_texts: database.loads_write_texts(),
            found: &found,
            other_batches: Some(other_batches),
        };
        crate::algorithm::common::database::refuse_reported_ids_of_queries(
            titles,
            batch_reported_subjects(batch_hit_lists, start),
            database.oid_map(),
            &batch_queries,
            parsed,
            query_bioseqs,
            &run,
            program,
        )
    };
    // A refusal of the call (`FailsCall`) is held as the union's was; a format that fails alone
    // (`FailsAlone`) is dropped at once. A call whose formats have then all failed alone at a
    // `-parse_deflines` check ends here, before the batch's prefetch (`BatchQueries::held`).
    let checked = crate::report::query_bioseq::per_format(&writers, &mut *refusals, walk);
    batch_queries.held(checked, &*refusals)
}

/// The `-subject` records of a run under `-parse_deflines` as the reports show them
/// (`db_subject::parsed_records`), by subject index: made once, where a read met a record that
/// NCBI's scope finds as a query with other contents (line RG-XT item X7-6).
type ParsedSubjectRecords = Vec<Option<Arc<crate::report::db_subject::ParsedSubject>>>;

// NCBI reference (598d8ae6): c++/src/objmgr/data_source.cpp:1439-1471
/// The `-subject` records (`records`, their reports' parsed records made once in `parsed`) that
/// NCBI's scope finds as a query of the run read so far with other contents
/// (`query_batch::SubjectFinds::resolve`, against the batch's scope at its first searched query
/// `start`), for the run's reports. The scope's numbers are the run's input records, skipped ones
/// too (review R-b of #1991, FINDING 3): the batch's `input` records from `input_start`, and the
/// run's records before them where the search read them before it (`x_query_stream::Queries`),
/// or where the loop took them out of a store, those that it kept (`earlier`, `kept_before`: a
/// record that it read as one without ids is not one of a find).
/// Called only where the reads give it something to judge (`IdScope::resolves`); a refusal stops the run at the
/// batch, as the read's refusal of such a record did (line RG-XT item X7-6).
#[cold]
#[inline(never)]
fn resolve_subject_finds<'r>(
    scope: &crate::seqid::id_scope::IdScope,
    scopes: &crate::blastinput::query_batch::QueryScopes,
    start: usize,
    (records, show_gis, parsed): (
        &[FastaRecord],
        bool,
        &std::cell::OnceCell<ParsedSubjectRecords>,
    ),
    (input, input_start, queries): (&'r [FastaRecord], usize, x_query_stream::Queries<'r>),
    earlier: KeptBefore<'r>,
    (output_formats, refusals): (&[BlastnOutputFormat], &mut [FormatOutput<'_>]),
    program: &str,
) -> Result<crate::blastinput::query_batch::SubjectFinds> {
    let record = |item: usize| {
        let record = match (item.checked_sub(input_start), queries) {
            (Some(at), _) => input.get(at)?,
            (None, x_query_stream::Queries::Records { input: run, .. }) => run.get(item)?,
            (None, x_query_stream::Queries::Taken(_)) => match earlier.get(item)? {
                Before::Record(record) => record,
                Before::Unrelated => return None,
            },
            (None, _) => return None,
        };
        Some(crate::report::query_bioseq::QueryRecordRef::of(record))
    };
    let parsed = parsed.get_or_init(|| {
        crate::report::db_subject::parsed_records(
            records
                .iter()
                .map(|record| (record.believed(), record.title.as_slice())),
            show_gis,
        )
    });
    // Each format of the call resolves the finds as its command line alone (line RG item X7-2h,
    // `query_bioseq::per_format`): the finds of the formats that pass, a format that fails alone
    // dropped (`FailsAlone`) or the call's refusal (`FailsCall`). Where every format has now
    // failed alone, the call ends here (`query_bioseq::ended_if_all_failed`), by the refusal's
    // exit, as each format's run alone did: before the batch's request and search (line RG item
    // X7-2h PR 1, audit of the `-subject` finds checks).
    let walk = |writers: &crate::report::query_bioseq::FoundWriters<'_>,
                _: crate::report::query_bioseq::FormatWalk| {
        crate::blastinput::query_batch::SubjectFinds::resolve(
            scope,
            scopes.of_query(start),
            (scopes.read_items(), &|a, b| scopes.judged_together(a, b)),
            parsed.iter().enumerate().filter_map(|(index, subject)| {
                Some((u32::try_from(index).ok()?, subject.as_deref()?))
            }),
            &record,
            writers,
            program,
        )
        .map_err(|refused| refused.error)
    };
    let writers = found_writers(output_formats, true);
    let judged = crate::report::query_bioseq::per_format(&writers, &mut *refusals, walk);
    crate::report::query_bioseq::ended_if_all_failed(judged, &*refusals)
}

// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_input.cpp:144-155
/// The input records that the `-query_loc` range (`ranged`) skips in the scope of the span whose
/// first searched query is `first`, asked at the batch of the `searched` queries from `start`
/// (`(input, records, lengths)`: its input records' numbers in the run, the records and their
/// lengths; `(run_skipped, batch_skipped)`: the flags of the run's records and of the batch's):
/// `SeenRun::skipped` of a database's check and of the `-subject` records'
/// (`query_bioseq::span_skipped`). A span that starts before the batch (the scope of the whole
/// run) gives those of the run's batches so far where the caller holds the run's input records
/// (`run`), else none (`SpanSkipped::default`).
fn batch_skipped_records<'r>(
    (first, start, ranged): (usize, usize, bool),
    run: Option<&'r [FastaRecord]>,
    (run_skipped, batch_skipped): (Option<&[bool]>, &[bool]),
    (input, records, lengths): (std::ops::Range<usize>, &'r [FastaRecord], &[usize]),
    searched: usize,
    record: &dyn Fn(&'r FastaRecord, usize) -> crate::report::query_bioseq::QueryRecordRef<'r>,
) -> crate::report::query_bioseq::SpanSkipped<'r> {
    if !ranged {
        return crate::report::query_bioseq::no_skipped(first);
    }
    let record = |(found, length): (&'r FastaRecord, usize)| record(found, length);
    let run = run
        .and_then(|run| run.get(..input.end))
        .zip(run_skipped.and_then(|skipped| skipped.get(..input.end)))
        .filter(|_| first < start);
    if let Some((run, skipped)) = run {
        let read = skipped.iter().zip(run).enumerate();
        return crate::report::query_bioseq::span_skipped(
            run_skipped,
            Some(read.map(|(number, (&skip, found))| (number, skip, (found, found.seq().len())))),
            start - first + searched,
            record,
        );
    }
    let batch = (first == start).then(|| {
        input
            .zip(batch_skipped)
            .zip(records.iter().zip(lengths))
            .map(|((number, &skip), (found, &length))| (number, skip, (found, length)))
    });
    crate::report::query_bioseq::span_skipped(run_skipped, batch, searched, record)
}

/// Checks the reported pairs of one query batch (its queries from `start`) and the `-subject`
/// records that NCBI's scope finds as a query with other contents (`finds`, their parsed records
/// `parsed`; line RG-XT item X7-6), noting the found queries' Bioseqs in `query_bioseqs` where the
/// run's reports write them (`report::query_bioseq::check` with `Named::Record`), as the check of
/// a database's reported sequences (`check_batch_found_queries`) does. The batch's hit lists are
/// not finished yet (`post_process_hits_and_write`): the check sees every pair that the reports
/// may write, and a pair that they leave out writes nothing of its note. Each format of the call is
/// judged as its command line alone (`query_bioseq::per_format`, line RG item X7-2h): `refusals`,
/// 1:1 with `output_formats`, fail the call or the format alone.
#[cold]
#[inline(never)]
#[allow(clippy::too_many_arguments)]
fn check_batch_subject_finds(
    (finds, parsed): (
        &crate::blastinput::query_batch::SubjectFinds,
        &[Option<Arc<crate::report::db_subject::ParsedSubject>>],
    ),
    batch_hit_lists: &[Option<BlastnHitList>],
    (output_formats, refusals): (&[BlastnOutputFormat], &mut [FormatOutput<'_>]),
    hits_collected: bool,
    (queries, earlier, run_skipped): (
        &x_query_stream::Queries<'_>,
        KeptBefore<'_>,
        Option<&[bool]>,
    ),
    batch_records: &x_query_stream::BatchRecords<'_>,
    (batch_lengths, batch_input_lengths, batch_skipped): (&[usize], &[usize], &[bool]),
    (start, input, ranged): (usize, std::ops::Range<usize>, bool),
    scopes: &crate::blastinput::query_batch::QueryScopes,
    query_bioseqs: &mut crate::report::query_bioseq::FoundShown,
    program: &str,
) -> Result<()> {
    let searched = batch_records.searched();
    // The found queries' letters where a report or the caller's hit records read them, none
    // else (as `check_batch_found_queries`).
    let found_letters = hits_collected
        || output_formats
            .iter()
            .any(|format| format.reads_letters(true));
    fn query_ref(
        record: &FastaRecord,
        length: usize,
        found_letters: bool,
    ) -> crate::report::query_bioseq::QueryRecordRef<'_> {
        crate::report::query_bioseq::QueryRecordRef {
            length,
            letters: if found_letters { record.seq() } else { &[] },
            ..crate::report::query_bioseq::QueryRecordRef::of(record)
        }
    }
    // The scope's span of the batch, the run's (`QueryScopeSpan::Run`): the run's searched
    // queries up to the batch's where the run holds them, else the batch's (as
    // `check_batch_found_queries`). Where the loop takes the batches out of a store, those of
    // the batches before are the records that it kept (`earlier`: every one of them, or those
    // that a run with a find keeps, the others read as records without ids,
    // `TakenFindRecords`), their lengths the store's (their letters are dropped, but those of
    // the queries found where a report reads them, `SubjectFindRun::kept_letters`).
    let span = scopes.span_of(start);
    let run_searched = match queries {
        x_query_stream::Queries::Records { searched: run, .. } if span.start < start => {
            run.get(..start + searched.len())
        }
        _ => None,
    };
    let taken_before = match (queries, earlier) {
        (x_query_stream::Queries::Taken(_), KeptBefore::Nothing) => None,
        (x_query_stream::Queries::Taken(store), _) if span.start < start => {
            Some((earlier, store.lengths()))
        }
        _ => None,
    };
    let record = |query: usize| {
        if let Some(run) = run_searched {
            let record = run.get(query)?;
            record.believed()?;
            return Some(query_ref(record, record.seq().len(), found_letters));
        }
        if let Some((earlier, lengths)) = taken_before {
            match earlier.get(query) {
                Some(Before::Record(record)) => {
                    record.believed()?;
                    return Some(query_ref(record, *lengths.get(query)?, found_letters));
                }
                Some(Before::Unrelated) => {
                    return Some(crate::report::query_bioseq::QueryRecordRef {
                        believed: None,
                        local_id: "",
                        title: &[],
                        length: *lengths.get(query)?,
                        letters: &[],
                        source: None,
                    });
                }
                None => {}
            }
        }
        let q_idx = query.checked_sub(start)?;
        let record = searched.get(q_idx)?;
        record.believed()?;
        Some(query_ref(record, *batch_lengths.get(q_idx)?, found_letters))
    };
    // The records that the `-query_loc` range skips in the run's scope by the batch's end, as
    // `check_batch_found_queries` gives a batch's.
    let run_input = match queries {
        x_query_stream::Queries::Records { input, .. } => Some(*input),
        _ => None,
    };
    let skipped = |first: usize| {
        batch_skipped_records(
            (first, start, ranged),
            run_input,
            (run_skipped, batch_skipped),
            (input.clone(), batch_records.input(), batch_input_lengths),
            searched.len(),
            &|record, length| query_ref(record, length, found_letters),
        )
    };
    let writers = found_writers(output_formats, true);
    let known = match span {
        span if span.end != usize::MAX => start..start + searched.len(),
        span if run_searched.is_some() || taken_before.is_some() => span.start..usize::MAX,
        _ => start..usize::MAX,
    };
    let batch_queries = crate::blastinput::query_batch::BatchQueries::Shown(scopes);
    let hsps = crate::report::query_bioseq::ReportedHsps {
        num_ident: 1,
        ranges: &Vec::new,
        minus: false,
    };
    // The walk of the formats `writers` (all of the call's, or one alone, `per_format`).
    let walk = |writers: &crate::report::query_bioseq::FoundWriters<'_>,
                _: crate::report::query_bioseq::FormatWalk|
     -> Result<()> {
        let run = crate::report::query_bioseq::SeenRun {
            can_show: !ranged,
            known: known.clone(),
            record: &record,
            skipped: &skipped,
            protein: false,
            writers: Some(writers),
            shown: Default::default(),
            taxdb: false,
            loads_found: false,
            load_texts: false,
            found: crate::report::query_bioseq::NOT_COMPARED,
            other_batches: None,
        };
        check_subject_find_pairs(
            (finds, parsed),
            batch_hit_lists,
            start,
            (&batch_queries, &hsps, &run),
            query_bioseqs,
            program,
        )
    };
    // Where every format has now failed alone, the call ends here
    // (`query_bioseq::ended_if_all_failed`), by the refusal's exit, as each format's run alone
    // did: before the batch's reports (line RG item X7-2h PR 1, audit of the `-subject` finds
    // checks).
    let judged = crate::report::query_bioseq::per_format(&writers, &mut *refusals, walk);
    crate::report::query_bioseq::ended_if_all_failed(judged, &*refusals)
}

/// The walk of `check_batch_subject_finds` over the batch's reported pairs with a `-subject`
/// record found (`finds`), for the formats of `run` (`report::query_bioseq::check`).
fn check_subject_find_pairs(
    (finds, parsed): (
        &crate::blastinput::query_batch::SubjectFinds,
        &[Option<Arc<crate::report::db_subject::ParsedSubject>>],
    ),
    batch_hit_lists: &[Option<BlastnHitList>],
    start: usize,
    (batch_queries, hsps, run): (
        &crate::blastinput::query_batch::BatchQueries<'_>,
        &crate::report::query_bioseq::ReportedHsps<'_>,
        &crate::report::query_bioseq::SeenRun<'_, '_>,
    ),
    query_bioseqs: &mut crate::report::query_bioseq::FoundShown,
    program: &str,
) -> Result<()> {
    for (q_idx, hit_list) in batch_hit_lists.iter().enumerate() {
        let Some(hit_list) = hit_list else {
            continue;
        };
        let count = hit_list.hsplist_count.min(hit_list.hsplist_array.len());
        for hsp_list in &hit_list.hsplist_array[..count] {
            let Some(s_idx) = hsp_list.hsps.first().map(|hsp| hsp.s_idx) else {
                continue;
            };
            let (Some(named), Some(Some(subject))) =
                (finds.named(s_idx), parsed.get(s_idx as usize))
            else {
                continue;
            };
            crate::report::query_bioseq::check(
                query_bioseqs,
                subject,
                crate::report::query_bioseq::Named::Record(named),
                (start + q_idx, s_idx),
                hsps,
                batch_queries,
                run,
                program,
            )?;
        }
    }
    Ok(())
}

/// The `-subject` records of a run that NCBI's scope finds as a query with other contents (line
/// RG-XT item X7-6), for `run_in_pool`: their reports' parsed records (`parsed`, made once where a
/// read met one) and the finds of the batch being searched (`finds`; none else), with the
/// positions in the batch of the queries found whose letters it keeps (`kept_letters`), and what
/// the loop keeps of the batches that it takes out of a store for the later batches' finds
/// (`taken`).
#[derive(Default)]
struct SubjectFindRun {
    parsed: std::cell::OnceCell<ParsedSubjectRecords>,
    finds: crate::blastinput::query_batch::SubjectFinds,
    kept_letters: Vec<usize>,
    taken: TakenFindRecords,
}

/// Of the batches that the loop takes out of a store (`x_query_stream::Queries::Taken`) in a run
/// with `-subject` records that the scope finds as queries (`SubjectFindRun`), what a later
/// batch's finds read once their batch is gone, where no writer after the batches keeps them all
/// (`kept_before`): the records whose ids the scope finds a `-subject` record for
/// (`IdScope::collision` not `None`: the queries found, which are the first batch's, and the
/// query that the refusal of a find of several queries or of none numbered names,
/// `SubjectFinds::resolve`), and the input records without Seq-ids, where the reading of the
/// span holders of a later batch's check stops (`query_bioseq::FoundShown`). A lookup of a
/// record's keys finds no other query (the scope's relation of a record and a `-subject` record
/// is the one that the finds come from), so the others are read as records without ids
/// (`Before::Unrelated`): the run keeps no other record, as a run without a find (review RR3-b
/// of #1991, N1).
#[derive(Default)]
struct TakenFindRecords {
    /// By input record, ascending.
    related: Vec<(usize, FastaRecord)>,
    /// The input records without Seq-ids (`FastaRecord::believed`), ascending.
    unbelieved: Vec<usize>,
    /// The input records of the batches noted: the next batch's first.
    end: usize,
}

impl TakenFindRecords {
    /// Notes the records of a batch taken (`records`, from input record `input_start`) as it
    /// leaves the loop, by the run's scope `scope`.
    fn note(
        &mut self,
        records: &[FastaRecord],
        input_start: usize,
        scope: &crate::seqid::id_scope::IdScope,
    ) {
        for (at, record) in records.iter().enumerate() {
            let Some(believed) = record.believed() else {
                self.unbelieved.push(input_start + at);
                continue;
            };
            if !matches!(
                scope.collision(&believed.ids, "query"),
                crate::seqid::id_scope::Collision::None
            ) {
                self.related.push((input_start + at, record.clone()));
            }
        }
        self.end = input_start + records.len();
    }
}

/// The records of the batches before a batch that the loop kept for its `-subject` finds
/// (`kept_before`).
#[derive(Clone, Copy)]
enum KeptBefore<'r> {
    /// Every one of them, where a writer after the batches keeps them (`x_query_stream::Kept`,
    /// whose searched records are the input records where the batches are taken out of a store:
    /// `x_query_drop::Rule` leaves out `-query_loc`).
    Every(&'r [FastaRecord]),
    /// What a run with finds keeps of them (`TakenFindRecords`).
    Related(&'r TakenFindRecords),
    /// None (the run's first batch; a run that reads its records before the search reads them
    /// there, `x_query_stream::Queries::Records`).
    Nothing,
}

/// An input record of the batches before as `KeptBefore` gives it.
#[derive(Clone, Copy)]
enum Before<'r> {
    Record(&'r FastaRecord),
    /// A record whose ids the scope finds no `-subject` record for: read as one without ids.
    Unrelated,
}

impl<'r> KeptBefore<'r> {
    /// The input record `item` of the batches before: `None` past them and for a record without
    /// Seq-ids.
    fn get(self, item: usize) -> Option<Before<'r>> {
        match self {
            KeptBefore::Every(records) => records.get(item).map(Before::Record),
            KeptBefore::Related(taken) => {
                if item >= taken.end || taken.unbelieved.binary_search(&item).is_ok() {
                    return None;
                }
                Some(
                    match taken.related.binary_search_by_key(&item, |&(at, _)| at) {
                        Ok(at) => Before::Record(&taken.related[at].1),
                        Err(_) => Before::Unrelated,
                    },
                )
            }
            KeptBefore::Nothing => None,
        }
    }
}

/// The records of the batches before the batch from input record `start` that the loop kept: every
/// one of them (`kept`), or what a run with finds keeps of them (`taken`); none else.
fn kept_before<'r>(
    kept: &'r x_query_stream::Kept,
    taken: &'r TakenFindRecords,
    start: usize,
) -> KeptBefore<'r> {
    if start == 0 {
        KeptBefore::Nothing
    } else if kept.searched.len() == start {
        KeptBefore::Every(&kept.searched)
    } else if taken.end == start {
        KeptBefore::Related(taken)
    } else {
        KeptBefore::Nothing
    }
}

impl SubjectFindRun {
    /// Resolves the finds of the batch from its first searched query `start` once its queries are
    /// in the scope (`resolve_subject_finds`), where the reads give it something to judge of the
    /// `-subject` records `source` (`IdScope::resolves`). A
    /// refusal stops the run where the read's refusal of such a record did. The records of the
    /// batches before are those that the loop kept (`kept_before`: `kept`, or `taken`).
    #[inline]
    fn resolve<'r>(
        &mut self,
        (source, query_scopes, args): (
            SubjectSource<'_>,
            Option<&crate::blastinput::query_batch::QueryScopes>,
            &BlastnArgs,
        ),
        start: usize,
        batch: (&'r [FastaRecord], usize, x_query_stream::Queries<'r>),
        kept: &'r x_query_stream::Kept,
        (output_formats, refusals): (&[BlastnOutputFormat], &mut [FormatOutput<'_>]),
    ) -> Result<()> {
        if let (SubjectSource::Prepared(prepared), Some(scopes), Some(scope)) = (
            source,
            query_scopes,
            args.id_scope.as_deref().filter(|scope| scope.resolves()),
        ) {
            let (input, input_start, _) = batch;
            self.finds = resolve_subject_finds(
                scope,
                scopes,
                start,
                (prepared.records, args.show_gis, &self.parsed),
                batch,
                kept_before(kept, &self.taken, input_start),
                (output_formats, &mut *refusals),
                args.app().name(),
            )?;
            // The found queries of the batch whose letters a report reads in a record's place
            // (SAM's `SQ`, `reads_letters(true)`), each once; none where no report reads them.
            // The formats that pass decide (line RG item X7-2h): a format that failed alone keeps
            // no letters.
            self.kept_letters.clear();
            if (output_formats.iter().zip(refusals.iter()))
                .any(|(format, output)| !output.refusal.refused() && format.reads_letters(true))
            {
                self.kept_letters.extend(
                    (self.finds.queries().iter())
                        .filter_map(|query| query.checked_sub(input_start))
                        .filter(|&at| at < input.len()),
                );
                self.kept_letters.sort_unstable();
                self.kept_letters.dedup();
            }
        }
        Ok(())
    }

    /// The queries whose Bioseqs the `-subject` archive of a report call writes in the places of
    /// the records found (line RG-XT item X7-6c): the finds of the batch resolved last
    /// (`SubjectFinds::archived`; their queries are of the run's first batch, which every batch's
    /// archive lists) and the records that hold those queries, as `resolve_subject_finds` reads
    /// them: the records read before the search (`queries`), else what the loop kept of the
    /// batches before the call's (`kept_before` of `kept` and `taken`, from the call's first
    /// input record), else the call's own input records (`call`, which then hold the run's first
    /// batch). None in an ordinary run.
    fn archive_found<'r>(
        &'r self,
        queries: x_query_stream::Queries<'r>,
        call: x_query_stream::ReportQueries<'r>,
        kept: &'r x_query_stream::Kept,
    ) -> crate::report::archive::requests::FoundQueries<'r> {
        use crate::report::archive::requests::{FoundQueries, FoundRecords};
        let archived = self.finds.archived();
        if archived.is_empty() {
            return FoundQueries::default();
        }
        let records = match (queries, kept_before(kept, &self.taken, call.first)) {
            (x_query_stream::Queries::Records { input, .. }, _) => FoundRecords::From(input, 0),
            (_, KeptBefore::Every(records)) => FoundRecords::From(records, 0),
            (_, KeptBefore::Related(taken)) => FoundRecords::Kept(&taken.related),
            // Without `-query_loc` the searched records are the input records (`Kept::keep`).
            (_, KeptBefore::Nothing) if call.input.is_empty() => {
                FoundRecords::From(call.searched, call.first)
            }
            (_, KeptBefore::Nothing) => FoundRecords::From(call.input, call.first),
        };
        FoundQueries { archived, records }
    }

    /// The positions in the batch of the queries found, whose letters the batch keeps for the
    /// reports (`x_query_drop::BatchQueries::Held`); none in a run without a find.
    fn kept_letters(&self) -> &[usize] {
        &self.kept_letters
    }

    /// Notes what a later batch's finds read of the batch taken out of a store (`records`, from
    /// input record `input_start`) as it leaves the loop, where no writer after the batches keeps
    /// it (`TakenFindRecords`): from the first batch on where a read met a record found as a query
    /// (`parsed`, made at the first batch's `resolve`); nothing else, and nothing where the run
    /// reads its records before the search (`queries`, which a later batch reads there).
    fn note_taken(
        &mut self,
        records: &[FastaRecord],
        input_start: usize,
        (queries, scope): (
            &x_query_stream::Queries<'_>,
            Option<&crate::seqid::id_scope::IdScope>,
        ),
    ) {
        if let (Some(_), x_query_stream::Queries::Taken(_), Some(scope)) =
            (self.parsed.get(), queries, scope)
        {
            let related = self.taken.related.len();
            self.taken.note(records, input_start, scope);
            x_query_drop::note_kept_for_finds(&self.taken.related[related..]);
        }
    }

    /// Checks the reported pairs of the batch (its hit lists, records and searched lengths) and the
    /// records found (`check_batch_subject_finds`, with the formats and whether the caller
    /// collects the hit records), where the batch has a find.
    #[inline]
    fn check(
        &self,
        (batch_hit_lists, batch_records, batch_lengths): (
            &[Option<BlastnHitList>],
            &x_query_stream::BatchRecords<'_>,
            (&[usize], &[usize], &[bool]),
        ),
        (output_formats, refusals, hits_collected): (
            &[BlastnOutputFormat],
            &mut [FormatOutput<'_>],
            bool,
        ),
        (queries, kept, run_skipped): (
            &x_query_stream::Queries<'_>,
            &x_query_stream::Kept,
            Option<&[bool]>,
        ),
        (start, input, ranged): (usize, std::ops::Range<usize>, bool),
        query_scopes: Option<&crate::blastinput::query_batch::QueryScopes>,
        query_bioseqs: &mut crate::report::query_bioseq::FoundShown,
        program: &str,
    ) -> Result<()> {
        match (query_scopes, self.parsed.get()) {
            (Some(scopes), Some(parsed)) if !self.finds.finds().is_empty() => {
                check_batch_subject_finds(
                    (&self.finds, parsed),
                    batch_hit_lists,
                    (output_formats, refusals),
                    hits_collected,
                    (queries, kept_before(kept, &self.taken, start), run_skipped),
                    batch_records,
                    batch_lengths,
                    (start, input, ranged),
                    scopes,
                    query_bioseqs,
                    program,
                )
            }
            _ => Ok(()),
        }
    }
}

/// The database of a batch whose reported sequences LOSAT checks for the id of a query of the
/// scope (line RG item X7; `check_batch_found_queries`): without `-parse_deflines`, only for a
/// batch that reports a sequence with parsed Seq-ids (`reports_parsed`). The repeat search of
/// `-filtering_db` (`hits_only`) gives only the query's masked ranges and looks no subject Seq-id
/// up in the id indexes (line WQA D41). `has_scopes`: the run has the scopes of its queries
/// (`-parse_deflines`).
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/api/repeats_filter_cxx.cpp:374-399
fn found_check_database<'a>(
    source: SubjectSource<'a>,
    args: &BlastnArgs,
    has_scopes: bool,
    titles: &database::DatabaseTitles,
    batch_hit_lists: &[Option<BlastnHitList>],
) -> Option<&'a database::BlastnDatabase> {
    match source {
        SubjectSource::Database(database)
            if !args.hits_only
                && (has_scopes
                    || crate::algorithm::common::database::reports_parsed(
                        titles,
                        batch_hit_lists.iter().flatten().flat_map(|hit_list| {
                            let count = hit_list.hsplist_count.min(hit_list.hsplist_array.len());
                            hit_list.hsplist_array[..count].iter().map(|list| list.oid)
                        }),
                    )) =>
        {
            Some(database)
        }
        _ => None,
    }
}

/// The scope of a batch (`run_in_pool`'s `batch_scope` up to the batch's last input record,
/// `input_end`) as the loads of its titles ask it, where the run's scopes do not hold it
/// (`ScopeQueries::of_scopes`): in outfmt 5 (`xml`) the batches before are not
/// copied. They are in the scope that the loop keeps of the batches read (`xml_scope`, the
/// batch's among them); else the run's index `grown` holds the records read before the search, or
/// those that the loop keeps of the batches before (`earlier`), beside the batch's (`batch`).
fn loads_scope<'a>(
    (queries, xml_scope): (
        &x_query_stream::Queries<'_>,
        Option<&'a crate::seqid::relation::QueryIndex>,
    ),
    (xml, input_end): (bool, usize),
    (batch, earlier): (&[FastaRecord], &crate::report::query_bioseq::EarlierQueries),
    grown: &'a crate::blastinput::query_batch::GrownScope,
) -> crate::blastinput::query_batch::ScopeQueries<'a> {
    match (queries, xml_scope) {
        (x_query_stream::Queries::Records { input, .. }, _) if xml => {
            ScopeQueries::of_run(grown.of(&input[..input_end.min(input.len())]))
        }
        (_, Some(kept)) => ScopeQueries::of_run(kept),
        _ => grown
            .of_batch(false, batch, 0..batch.len())
            .and(xml.then(|| grown.of(earlier.records()))),
    }
}

/// Adds each query's result warnings of a batch to its posts (`posts`, those of the batch's
/// queries), and hands each query's messages to the caller's observer
/// (`FormatObserver::search_messages`), whichever formats the call writes. `context_karlin`,
/// `records`, `lengths`, `ordinals` and `repeats` are the batch's, `searched` tells whether NCBI
/// searched it, and `start` is its first query among the searched queries of the run.
fn warn_batch_queries(
    args: &BlastnArgs,
    (context_karlin, searched, source): (&[Option<ContextKarlin>], bool, SubjectSource<'_>),
    (records, lengths, ordinals): (&[FastaRecord], &[usize], &[usize]),
    (repeats, start): (
        &[Option<crate::blastinput::query_batch::RepeatQuery>],
        usize,
    ),
    outputs: &mut ReportOutputs<'_>,
    posts: &mut [Posts],
) {
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1450-1452
    // The warning of an invalid query comes with its report (`PrintOneResultSet`),
    // before its preamble (`QueryWarnings`): a query without letters has the message of
    // its set-up (`SetupQueries_OMF`, in `run_in_pool`), any other invalid query that of its
    // Karlin-Altschul parameters.
    // A structured format (outfmt 8, 12) writes no result warnings
    // (`ReportFormat::writes_query_warnings`); the warnings go with the first written format
    // where it writes them, and are also kept for the later formats that write them, each to
    // the caller's receiver of its own, where the caller takes them (`Posts::later`,
    // `ReportOutputs::later_warnings`).
    let result_warnings = outputs.first_writes_query_warnings();
    let keeps_later = outputs.keeps_later_query_warnings();
    if !result_warnings && !keeps_later && outputs.observer.is_none() {
        return;
    }
    let filtered_empty = match source {
        SubjectSource::Database(database) => database.filtered_empty(),
        _ => false,
    };
    // The query's first valid context (`-strand minus`: its minus context).
    let first_context = QueryStrand::from_option(&args.strand).first_context();
    for (index, karlin) in context_karlin
        .iter()
        .skip(first_context)
        .step_by(2)
        .enumerate()
    {
        let mut messages = Vec::new();
        if karlin.is_none() {
            messages.push(crate::report::query_warnings::invalid_query_message(
                repeats.get(index).copied().flatten(),
                lengths[index] == 0,
            ));
        }
        if searched && filtered_empty {
            messages.push(crate::report::query_warnings::EMPTY_DATABASE_MESSAGE.to_string());
        }
        // The query's index among the searched queries of the run, as `query_stats`'.
        if let Some(observer) = outputs.observer.as_deref_mut() {
            observer.search_messages(
                start + index,
                crate::report::query_warnings::search_messages(&messages),
            );
        }
        if messages.is_empty() || !(result_warnings || keeps_later) {
            continue;
        }
        let text = query_warning(
            args.app().ncbi_name(),
            args.first_query_ordinal + ordinals[index],
            &records[index],
            &messages,
        );
        posts[index].query_result_lines(&text, result_warnings, keeps_later);
    }
}

/// Searches the queries in NCBI's query batches and writes the results of all of them.
///
/// NCBI reference (598d8ae6): c++/src/app/blast/blastn_app.cpp:261-300
/// `GetQueryBatchSize` is the `BATCH_SIZE` value (0 when it is not set) and the chunk size
/// that of `CHUNK_SIZE` or the task (`query_batching_from_environment`).
#[allow(clippy::too_many_arguments)]
fn run_in_pool(
    args: BlastnArgs,
    queries: x_query_stream::Queries<'_>,
    reading: QueryReading,
    query_input: &QueryInput,
    prolog: RunProlog<'_>,
    subject_ranges: SubjectRanges<'_>,
    outputs: &mut ReportOutputs<'_>,
    output_formats: Vec<BlastnOutputFormat>,
    parallel_pool: &crate::utils::threading::SearchPool<'_>,
) -> Result<()> {
    // The prolog and the batch sizes were made before the queries were read (`write_run_prolog`).
    let RunProlog {
        source,
        shown,
        intro: _,
        batching: (mut batching, mut overlap_error),
        mut sizes,
    } = prolog;
    let subject_metadata = source.metadata();
    // The archive's listing of the `-subject` records, made once before the search
    // (`db_subject::archive_listed`); the run's refusal of the archive raises its refusal.
    let listing = match source {
        SubjectSource::Prepared(prepared) => crate::report::db_subject::ArchiveListing::of_run(
            prepared.records.iter().map(FastaRecord::believed),
            outputs.writes_archive(),
            crate::report::db_subject::ArchiveQueries::Unknown,
        ),
        SubjectSource::Database(_) => crate::report::db_subject::ArchiveListing::default(),
    };
    let mut titles = database::DatabaseTitles::new();
    // What the reports show of the reported database sequences (`database::parsed_shown`), made
    // once for the run: its batches and reports take it (`ReportSubjects::parsed`).
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/repeats_filter_cxx.cpp:374-399
    // The search of the repeats of `-filtering_db` (`hits_only`) has no formatter: its reports
    // read no reported subject's Bioseq and no title besides the Seq-aligns', so none of LOSAT's
    // refusals of what the formatters read applies (line WQA D41).
    let parsed_shown = if args.hits_only {
        crate::algorithm::common::database::ParsedShown::default()
    } else {
        database::parsed_shown(&output_formats)
    };
    // What the run reads of the subjects' titles after a batch's Seq-aligns
    // (`BlastnDatabase::batch_titles`): the search of the repeats loads none.
    let title_reads = if args.hits_only {
        crate::algorithm::common::database::TitleReads::SeqAligns
    } else {
        parsed_shown.titles
    };
    // Under `-parse_deflines`, the scopes of the batches' queries (`QueryScopes`), added as the
    // loop cuts the batches.
    // With outfmt 5 against a database, every query's ids from the start (`with_whole_run_of`):
    // outfmt 5 reads the queries' letters, which keeps the records read before the search
    // (`x_query_drop::Rule`), and `-parse_deflines` reads no query as a stream.
    let subject_records = matches!(source, SubjectSource::Prepared(_));
    let xml = output_formats.contains(&BlastnOutputFormat::Xml);
    let mut query_scopes = blastn_query_scopes(&args, &queries, subject_records, &output_formats);
    // The query Bioseqs that NCBI's scope finds for reported sequences (`report::query_bioseq`),
    // noted at each batch's refusal of a sequence with the id of a query of its scope (below).
    let mut query_bioseqs = crate::report::query_bioseq::FoundShown::default();
    // The run's subjects as each report takes them (`ReportSubjects`), with the queries found
    // (`SubjectFindRun::archive_found`; none for a call that writes no batch).
    macro_rules! report_subjects {
        ($found:expr) => {
            ReportSubjects {
                source,
                shown: &shown,
                parsed: parsed_shown,
                titles: &titles,
                seen: &query_bioseqs,
                listing: &listing,
                found: $found,
            }
        };
    }
    // NCBI reference (598d8ae6): c++/src/app/blast/blastn_app.cpp:277-280
    // A reader at the end of its input reads no batch (its `End()` is true): the report of no
    // query, the prolog and the epilog (an empty pipe, or `-query -` after `-subject -`), at any
    // batch size (a size of 0 with input ended the run before, `search_after_formatter`).
    if queries.is_empty_input(matches!(reading, QueryReading::End)) {
        return write_batch_reports(
            &args,
            x_query_stream::ReportQueries::default(),
            report_subjects!(Default::default()),
            &ReportRanges {
                queries: query_input,
                subjects: subject_ranges,
            },
            outputs,
            &output_formats,
            BatchResults {
                hit_lists: Vec::new(),
                warnings: &[],
                reads: &[],
                lengths: &[],
                unsearched: &[],
                query_masks: &[],
                repeat_hits: &[],
                context_karlin: &[],
                query_eff_searchsp: &[],
                batches: &[],
                query_scopes: None,
            },
            true,
            None,
        );
    }

    // The lengths of the searched queries (their intervals with `-query_loc`; with
    // LOSAT_X_QSTREAM in `Mode::Parts`, from the first reading's lengths; empty in `Mode::Live`,
    // where each batch supplies its own lengths as it is read).
    let lengths: Vec<usize> = queries.searched_lengths();
    let report_ranges = ReportRanges {
        queries: query_input,
        subjects: subject_ranges,
    };
    let query_offsets: Vec<usize> = (0..lengths.len())
        .map(|index| query_input.placements.offset(index))
        .collect();
    // EXPERIMENT (LOSAT_X_RPTSTREAM): whether the loop writes each batch's reports when it takes
    // the batch (`x_rpt_stream.rs`); the summary lines come when it is dropped, at the end.
    let mut stream = x_rpt_stream::Stream::start(
        &args,
        outputs,
        &output_formats,
        source,
        subject_ranges,
        query_input,
        batching,
        queries.is_live(),
    );
    // EXPERIMENT (LOSAT_X_MBLUTKEEP): the megablast table this loop keeps between its batches
    // (`lookup::x_mb_lut_keep`), whose table is freed after the last batch's preliminary stage.
    let x_lut_keep = x_mb_lut_keep::Keep::for_loop();
    // No NCBI counterpart (memory placement only; NCBI allocates the buffer of each batch,
    // `x_query_sentinels`): the query buffer this loop keeps between its batches, freed when the
    // loop ends.
    let mut query_keep: Vec<u8> = Vec::new();
    // Where the report stream acts, each batch's lists and per-query buffers are written and
    // dropped in the loop without accumulating into run-wide vectors.
    let hold_cap = if stream.acting() { 0 } else { lengths.len() };
    let mut hit_lists: Vec<Option<BlastnHitList>> = Vec::with_capacity(hold_cap);
    let mut batch_spans: Vec<std::ops::Range<usize>> = Vec::new();
    let mut unsearched = Vec::with_capacity(hold_cap);
    let mut query_masks = Vec::with_capacity(hold_cap);
    // With `-filtering_db` and the BLAST archive, the repeat hits of each query that its batch's
    // set-up found (`repeat_batch_masks`), which the archive's masks join
    // (`BatchResults::repeat_hits`).
    let keeps_repeat_hits =
        args.repeat_filter.is_some() && output_formats.contains(&BlastnOutputFormat::Archive);
    let mut repeat_hits: Vec<Vec<(usize, usize)>> = Vec::new();
    let mut context_karlin = Vec::with_capacity(2 * hold_cap);
    // The warnings written before each query's report (`QueryWarnings`), held across batches only
    // when the reports are written after the loop.
    let mut warnings: Vec<Posts> = vec![Posts::new(); hold_cap];
    // The texts of the subjects that each query's report reads one by one, by query, where the
    // first format places them (`BlastnReportInputs::query_reads`), held across batches only when
    // the reports are written after the loop.
    let mut query_reads: Vec<QueryReads> = vec![Vec::new(); hold_cap];
    // Where the report stream acts, the batch's warnings, reads and unsearched marks by the
    // batch's query (`BatchResults`): buffers of the loop, emptied after each batch's reports,
    // that keep their allocations (for the most queries of a batch) for the next batch. No NCBI
    // counterpart (buffers of LOSAT's batch loop).
    let mut streamed_warnings: Vec<Posts> = Vec::new();
    let mut streamed_reads: Vec<QueryReads> = Vec::new();
    let mut streamed_unsearched: Vec<bool> = Vec::new();
    // The handle of the BLAST archive, which saves each whole post of `warnings` as one message
    // (`Posts::write`).
    let archive = args.archive.clone();
    let archive = archive.as_ref();
    // The search strategy's requests of the batches (`-export_search_strategy`), with every
    // `-subject` record.
    let requests = args.strategy.as_ref().map(|_| {
        archive::requests(
            match source {
                SubjectSource::Prepared(prepared) => {
                    Some(subject_ranges.records.unwrap_or(prepared.records))
                }
                SubjectSource::Database(_) => None,
            },
            args.lcase_masking,
        )
    });
    let mut query_eff_searchsp = Vec::with_capacity(2 * hold_cap);
    // EXPERIMENT (LOSAT_X_QSTREAM, LOSAT_X_BNQPACK): the searched records of the batches taken,
    // kept where a writer reads them after their batch: the reports after the loop and the
    // error paths that write the reports of the batches before (LOSAT_X_RPTSTREAM not acting).
    // Without the switches the records read before the search are those.
    let keep = queries.per_batch() && !stream.acting();
    let mut kept = x_query_stream::Kept::default();
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2310-2313
    // (cited at `common::database::stop_lookup_unsure`) Outfmt 5 keeps the queries of the batches
    // before in NCBI's scope: where the loop does not hold the input records (not
    // `x_query_stream::Queries::Records`), the scope of the batches read (`QueryIndex`, numbered
    // in the order read, `QueryIndex::extend`), kept where a prefetch of the run can stop
    // (`BlastnDatabase::prefetch_can_stop`, as BLASTX's `BatchScopes`).
    let keeps_xml_scope = xml && !matches!(queries, x_query_stream::Queries::Records { .. });
    let mut xml_scope: Option<crate::seqid::relation::QueryIndex> = None;
    let grown = crate::blastinput::query_batch::GrownScope::default();
    // The records of the batches before that such a run against a database keeps for a later
    // batch's reports, where the database may hold their ids, whether or not it keeps
    // `xml_scope` (`query_bioseq::EarlierQueries`, line RG item X7-2c, decision XT-X7-2c-3), and
    // the lookup of the database that decides it (its files with the accession table,
    // `EarlierQueries::database_lookup`), opened at the end of the run's first batch that another
    // follows and asked there once whether it may hold a generated id (`EarlierLookup`).
    let mut earlier = crate::report::query_bioseq::EarlierQueries::default();
    let earlier_lookup = std::cell::OnceCell::new();
    // A batch is read from the input records (`input_start..input_end`); its searched
    // queries are `start..end` (all of them without `-query_loc`). A batch size counts the
    // whole records, and a record whose range starts past its end is skipped
    // (`next_ranged_batch`).
    let mut reading = reading;
    // Whether what ended the reading after the records (`reading`) has come.
    let mut reading_ended = false;
    let mut input_start = 0;
    // NCBI's reader's count of the records into the batches (`BatchCount`).
    let mut batch_count = BatchCount::of(query_scopes.as_ref());
    // Where a query's report of a batch whose prefetch is off ends the run at a subject whose
    // load throws, no report and no batch's prefetch after it loads anything
    // (`database::QueryFetches`).
    let run_loads = crate::report::db_subject::RunLoads::new(database::after_throw(
        &output_formats,
        outputs.other_outfmts,
        args.html_links.is_some(),
    ));
    let other_answers =
        other_answer::OtherAnswerRuns::new(&output_formats, args.html_links.is_some());
    // The `-subject` records that NCBI's scope finds as a query with other contents (line RG-XT
    // item X7-6): resolved at each batch once a read met one (`SubjectFindRun`), none else.
    let mut subject_finds = SubjectFindRun::default();
    // NCBI reference (598d8ae6): c++/src/app/blast/blastn_app.cpp:277-279
    // The reader is at the end of its input after the last record, unless an `eEOF` or an
    // error ends the reading there; that comes in the batch being read when the records
    // run out before the batch reaches its size, and otherwise in a batch of its own.
    while if queries.is_live() {
        queries.live_has_more()
    } else {
        batches_follow(
            input_start,
            query_input.input_lengths.len(),
            &reading,
            reading_ended,
        )
    } {
        // NCBI reference (598d8ae6): c++/src/app/blast/blastn_app.cpp:277-279
        // `CFastaReader` writes its messages about a batch's queries (their lines and
        // titles) when it reads them, after the report of the batch before: before the
        // report of the batch's first query (`QueryWarnings`). Skipped records are read too.
        // EXPERIMENT (LOSAT_X_QSTREAM): the batch's records, read now from the query file when
        // the switch acts (`Mode::Live` in one pass, or `Mode::Parts` from the first reading's
        // parts).
        let LoopBatch {
            input_end,
            start,
            end,
            records: mut batch_records,
            input_lengths: batch_input_lengths,
            skipped: batch_skipped,
            searched_lengths: batch_lengths,
            offsets: batch_offsets,
            ordinals: batch_ordinals,
            live_placements,
            error: batch_read_error,
            last,
        } = next_loop_batch(
            queries,
            query_input,
            &lengths,
            &query_offsets,
            &mut batch_count,
            &mut reading,
            &mut reading_ended,
            input_start,
            batching.batch_size,
            parallel_pool,
        )?;
        let ranged = live_placements
            .as_ref()
            .map_or(query_input.placements.ranged(), Placements::ranged);
        let first_placement = match &live_placements {
            Some(placements) => placements.get(0),
            None => query_input.placements.get(start),
        };
        let (batch_placements, batch_placements_first) = match &live_placements {
            Some(placements) => (placements, 0),
            None => (&query_input.placements, start),
        };
        if input_start == 0 && queries.is_live() {
            stream.note_first_batch(last, &args, &output_formats, source, subject_ranges);
        }
        if let (true, SubjectSource::Database(database)) = (keeps_xml_scope, source) {
            if database.prefetch_can_stop() {
                let kept = xml_scope.get_or_insert_with(Default::default);
                kept.extend(&crate::blastinput::query_batch::index_of_shown_records(
                    batch_records.input(),
                ));
                kept.settle();
            }
        }
        let mut batch_title_warnings = Posts::of_lines(
            batch_records
                .input()
                .iter()
                .flat_map(|record| record.warnings.iter().copied())
                .collect(),
        );
        // The reports of the batches before a batch at which the run stops (for the first batch,
        // the prologs that come with them), before the batch's messages and its error (`$ends`).
        macro_rules! write_reports_before {
            () => {
                write_reports_before!(SamAtStop::Written, None)
            };
            ($sam:expr, $ends:expr) => {{
                // EXPERIMENT (LOSAT_X_CSRQSKEEP): the loop builds no table after this, so its keep
                // frees the `qs` it holds before the reports are written (`Keep::close_qs`;
                // nothing with the switch off). No NCBI counterpart (memory only).
                if let Some(keep) = &x_lut_keep {
                    keep.close_qs();
                }
                // EXPERIMENT (LOSAT_X_RPTSTREAM): the reports of the batches before were
                // written when the loop took them.
                let before = |outputs: &mut ReportOutputs<'_>| {
                    let call = queries.before(&kept, start);
                    write_before_failed_batch(
                        &args,
                        call,
                        report_subjects!(subject_finds.archive_found(queries, call, &kept)),
                        &report_ranges,
                        outputs,
                        &output_formats,
                        $sam,
                        BatchResults {
                            hit_lists,
                            warnings: &warnings[..start],
                            reads: &query_reads[..start],
                            lengths: &lengths[..start],
                            unsearched: &unsearched,
                            query_masks: &query_masks,
                            repeat_hits: &repeat_hits,
                            context_karlin: &context_karlin,
                            query_eff_searchsp: &query_eff_searchsp,
                            batches: &batch_spans,
                            query_scopes: query_scopes.as_ref(),
                        },
                    )
                };
                let stop = (start, $ends);
                write_reports_before_stop(&mut stream, stop, outputs, &output_formats, before)?;
            }};
        }
        // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_input.cpp:145-152
        // An `eEOF` ends the batch with the records read so far. A reader error (or LOSAT's
        // rejection of a Seq-id line) stops the run while the batch is read: after the
        // reports of the batches before (without the epilog) and the messages of the
        // batch's records, which are neither searched nor reported.
        if let Some((error, error_warnings)) = batch_read_error {
            write_reports_before!();
            batch_title_warnings.write(&mut *outputs.diagnostics, archive)?;
            outputs.diagnostics.write_all(&error_warnings)?;
            return Err(error.into_app_error());
        }
        // NCBI reference (598d8ae6): c++/src/algo/blast/api/objmgr_query_data.cpp:375-380
        // A batch of skipped records only (with `-query_loc`), or a batch that an `eEOF`
        // ends before its first record, fails after the reports of the batches before,
        // without the epilog.
        if start == end {
            write_reports_before!();
            batch_title_warnings.write(&mut *outputs.diagnostics, archive)?;
            return Err(crate::blastinput::app::engine_error(
                "Empty CBlastQueryVector",
            ));
        }
        // LOSAT's refusal of two queries of the batch's scope with one id, in the one form of every
        // program (`query_batch::refused_batch_error`; line WQA D10 round 5, 2026-11-20): before
        // the batch's `-export_search_strategy` request (`early_refusal`), else after the batch's
        // checks before its set-up, which gives NCBI's error of the subjects first, before the
        // search. The batch's repeats (line RG-KB item 7d): `add_batch_to_scopes`.
        let (mut scope_refusal, repeats) = add_batch_to_scopes(
            query_scopes.as_mut(),
            queries,
            &mut batch_records,
            &mut kept,
            (query_input, &batch_skipped),
            (input_start..input_end, start..end),
            args.strategy.is_some(),
        );
        // `-subject` records that NCBI's scope finds as a query of the run with other contents
        // (line RG-XT item X7-6): a refusal stops the run where the read's refusal of such a
        // record did (`batch_read_error` above), with no SAM bytes (`SamAtStop::Unwritten`).
        if let Err(refusal) = subject_finds.resolve(
            (source, query_scopes.as_ref(), &args),
            start,
            (batch_records.input(), input_start, queries),
            &kept,
            (&output_formats, &mut outputs.formats[..]),
        ) {
            stream.drop_sam();
            write_reports_before!(SamAtStop::Unwritten, Some(&refusal));
            batch_title_warnings.write(&mut *outputs.diagnostics, archive)?;
            return Err(refusal);
        }
        if let Some(refusal) = early_refusal(&mut scope_refusal, args.strategy.is_some()) {
            write_reports_before!();
            batch_title_warnings.write(&mut *outputs.diagnostics, archive)?;
            return Err(refusal);
        }
        // NCBI reference (598d8ae6): c++/src/app/blast/blastn_app.cpp:280-282
        // The batch's search strategy request (`-export_search_strategy`): once its query factory
        // is made, before its set-up (the masks of `-window_masker_db` first) and search, so every
        // error of the batch from here on follows it (the file is apart from the reports). Its
        // `EffectiveSearchSpace` option is the one the batch before left (`note_searched` below).
        // NCBI's posts of the bytes it replaces follow the reader's messages of the batch, before
        // anything of its set-up, search and reports (`batch_title_warnings`).
        if let (Some(strategy), Some(requests)) = (args.strategy.as_ref(), requests.as_ref()) {
            requests.write(strategy, start, batch_records.searched(), first_placement)?;
            batch_title_warnings.append(&strategy.take_all_posts());
        }
        // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_aux_priv.hpp:104-106
        // The query splitter of the batch reads `CHUNK_SIZE` (converted already by the mixer of
        // BLASTN's application; another application's first reading) and `OVERLAP_CHUNK_SIZE`
        // before the batch's queries are set up (their masks below): a value that NCBI cannot
        // convert stops the first batch here, after its reader's messages
        // (`query_batching_from_environment`).
        if input_start == 0 {
            if let Err(error) = std::mem::replace(&mut overlap_error, Ok(())) {
                write_reports_before!();
                batch_title_warnings.write(&mut *outputs.diagnostics, archive)?;
                return Err(error);
            }
        }
        // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_setup_cxx.cpp:518-530
        // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_aux_priv.cpp:149-152
        // With `-window_masker_db` the masks come first in each query's set-up: a counts
        // file NCBI cannot read, or a bad index of its hash table, fails every query of the
        // batch (`window_masker::batch_error`), also those without letters. The preliminary
        // search sets up the whole batch (`BlastSetupPreliminarySearchEx`, called by
        // `CBlastPrelimSearch::x_Init`) before it splits the batch into chunks, so a split
        // batch fails the same way; its chunks then make their own masks in the search, and
        // an error there (the whole queries' masks were made) is LOSAT's rejection
        // (`window_masker::rejection`). The masks made here are those the search uses.
        let mut window_masker_masks = None;
        // The masks' failure of the batch as NCBI reports it: the messages of its queries' set-ups
        // and the error.
        let mut mask_failure: Option<(Posts, crate::cli::NativeError)> = None;
        if let Some(window_masker) = &args.window_masker {
            // The batch's query source loads the registry of `-window_masker_taxid` before it
            // makes the masks, after the reader's messages of the batch: its posts go with them
            // (`WindowMasker::load_posts`), before every later message of the batch; once for a
            // batch whose masks are made, once for each query when they fail (`batch_error`).
            // The run's first load is that of its first batch: the library's call of a later
            // batch (`api::run_batches`, `first_query_ordinal`) has the loads of those before.
            let first_load = input_start == 0 && args.first_query_ordinal == 0;
            let searched = batch_records.searched();
            let masks = match window_masker.build_error() {
                Some(error) => Err(error.clone()),
                None => window_masker.batch_masks(
                    searched.iter().map(|record| record.seq()),
                    QueryStrand::from_option(&args.strand) == QueryStrand::Minus,
                ),
            };
            match masks {
                Ok(masks) => {
                    batch_title_warnings.append(window_masker.load_posts(first_load));
                    window_masker_masks = Some(masks);
                }
                Err(error) => match window_masker.batch_error(&error, searched.len(), first_load) {
                    Some(failure) => mask_failure = Some(failure),
                    None => return Err(window_masker_rejection(&args, &error)),
                },
            }
        }
        // With `-filtering_db` the batch's masks are made here too (`repeat_batch_masks`), where
        // NCBI sets the batch's queries up; the masks next to each query's `-query_loc` interval
        // that they join go on to the chunks of a split batch (`BatchStage::Search`'s
        // `masks_outside`).
        let mut masks_outside: Vec<MasksOutside> = Vec::new();
        // The batch's repeat hits, kept for the BLAST archive (`BatchResults::repeat_hits`).
        let mut batch_repeat_hits: Vec<Vec<(usize, usize)>> = Vec::new();
        if let Some(filter) = &args.repeat_filter {
            let ranged = (args.lcase_masking && ranged).then(|| {
                (0..end - start)
                    .map(|index| {
                        let input = batch_ordinals[index] - input_start;
                        (&batch_records.input()[input], batch_offsets[index])
                    })
                    .collect()
            });
            let searched = batch_records.searched();
            match repeat_batch_masks(&args, filter, searched, ranged, parallel_pool)? {
                Ok((masks, outside, hits)) => {
                    window_masker_masks = Some(masks);
                    masks_outside = outside;
                    if keeps_repeat_hits {
                        batch_repeat_hits = hits;
                    }
                }
                Err(failure) => mask_failure = Some((Posts::new(), failure)),
            }
        }
        if let Some((masker_warnings, failure)) = mask_failure {
            write_reports_before!();
            batch_title_warnings.write(&mut *outputs.diagnostics, archive)?;
            masker_warnings.write(&mut *outputs.diagnostics, archive)?;
            return Err(failure.into());
        }
        // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_setup_cxx.cpp:632-652
        // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_aux.cpp:1013-1025
        // A query without letters (`Sequence contains no data`, blast_setup.hpp:190-198) has
        // no valid context, and the strands of every other BLASTN query are valid when the
        // queries are set up: a batch of such queries only stops NCBI with one message per
        // query (`GetMessage` puts the severity first), after the reports of the batches
        // before (`CATCH_ALL`: `BLAST engine error: `, exit 3).
        if batch_records
            .searched()
            .iter()
            .all(|record| record.seq().is_empty())
        {
            write_reports_before!();
            batch_title_warnings.write(&mut *outputs.diagnostics, archive)?;
            return Err(crate::report::query_warnings::each_query_error(
                NO_DATA_MESSAGE.as_bytes(),
                end - start,
            )
            .into());
        }
        let count = end - start;
        if stream.acting() {
            streamed_warnings.resize(count, Posts::new());
            streamed_reads.resize(count, Vec::new());
        }
        macro_rules! batch_warnings_slice {
            () => {
                if stream.acting() {
                    &mut streamed_warnings[..]
                } else {
                    &mut warnings[start..end]
                }
            };
        }
        macro_rules! write_refusal_warnings {
            () => {{
                if stream.acting() {
                    streamed_warnings[0].write(&mut *outputs.diagnostics, archive)?;
                } else {
                    for query_warnings in &warnings[..=start] {
                        query_warnings.write(&mut *outputs.diagnostics, archive)?;
                    }
                }
            }};
        }
        // NCBI reference (598d8ae6): c++/src/app/blast/blastn_app.cpp:279-297
        // The batch's search follows: where what NCBI wrote before the batch's messages is written
        // (for the first batch the prologs, unless one comes with the first report,
        // `prolog_with_report`; for a later batch the reports of the batches before, written as
        // the loop takes each batch, `x_rpt_stream`), what NCBI wrote before the search is made
        // now, the batch's messages and its search strategy request with them
        // (`ostream::before_wait`). Else they come before the batch's first report, after what
        // comes before them.
        let written_before = match input_start {
            0 => !output_formats
                .iter()
                .any(|&format| prolog_with_report(format)),
            _ => stream.acting(),
        };
        if written_before {
            // The batch's posts are written where the run waits; a later batch's may first
            // write the start of a `-subject` XML2 or JSON document (`posts_before_wait`).
            stream.posts_before_wait(
                input_start == 0,
                outputs,
                &output_formats,
                &batch_title_warnings,
                archive,
            )?;
        } else {
            batch_warnings_slice!()[0].append(&batch_title_warnings);
        }
        // NCBI restricts the lower-case runs of each whole record to the chunks of a split
        // batch, and of the letters outside a `-query_loc` interval the one before it reaches
        // them (`query_split::restrict_masks_with_letter_before`); WindowMasker replaces the
        // runs. The input records keep that letter.
        let lower_case_before: Vec<bool> =
            if args.lcase_masking && args.window_masker.is_none() && ranged {
                (0..count)
                    .map(|index| {
                        let record = &batch_records.input()[batch_ordinals[index] - input_start];
                        batch_offsets[index]
                            .checked_sub(1)
                            .is_some_and(|letter| record.seq()[letter].is_ascii_lowercase())
                    })
                    .collect()
            } else {
                Vec::new()
            };
        // NCBI fails a batch where it reads a header file that it cannot read (`read_titles`)
        // or where its prefetch looks up a Seq-align id whose lookup fails on a file
        // (`database::batch_prefetch`), after the prologs, the reports of the batches before
        // (without the epilog) and the batch's reader messages: `error` is NCBI's.
        macro_rules! fail_batch {
            ($error:expr) => {{
                write_reports_before!();
                batch_warnings_slice!()[0].write(&mut *outputs.diagnostics, archive)?;
                return Err($error);
            }};
        }
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_extend.c:52-57
        // LOSAT's refusal of a diagonal table that NCBI never sizes (`check_batch_window`): in
        // the batch whose concatenated query is too long, after the reports of the batches
        // before (in both paths of LOSAT_X_RPTSTREAM) and the batch's reader messages.
        if let Err(error) = check_batch_window(&args, batch_records.batch_queries(&[]).records()) {
            fail_batch!(error);
        }
        // The batch of LOSAT's refusal (`scope_refusal` above, without a request): NCBI's error of
        // the set-up of its records that are first in the scope (`BatchStage::Search::setup_only`,
        // which ends before the search), or the refusal (line WQA D10 round 5, 2026-11-20).
        // BLASTN's formats have no failure of a matrix name (`QueryScopes::with_xml_matrix_failure`):
        // every refusal stops its batch.
        if let Some(refusal) = scope_refusal.take() {
            let mut setup_ran = false;
            if let Err(error) =
                crate::blastinput::query_batch::refused_batch_error(refusal, false, |first| {
                    setup_ran = true;
                    refused_batch_setup_error(
                        &args,
                        batch_records.searched(),
                        (start..end)
                            .filter(|&query| first[query_input.ordinal(query) - input_start]),
                        start,
                        &query_offsets,
                        window_masker_masks.as_deref(),
                        &lower_case_before,
                        &masks_outside,
                        source,
                        &subject_metadata,
                        Some((&mut *outputs, &output_formats[..])),
                        parallel_pool,
                        batching,
                        input_start == 0,
                        &mut batch_warnings_slice!()[0],
                        &mut query_keep,
                    )
                    .into()
                })
            {
                // The first batch's set-up wrote the prologs before its error
                // (`database_search_error`); a `SetupQueries_OMF` error before set-up has not.
                if input_start == 0 && setup_ran && error.is::<crate::cli::NativeError>() {
                    batch_warnings_slice!()[0].write(&mut *outputs.diagnostics, archive)?;
                    return Err(error);
                }
                fail_batch!(error);
            }
        }
        // The posts of the batch's search, kept apart until the search start's come before them.
        let mut search_posts = Posts::new();
        // The batch's search, on the whole pool. EXPERIMENT (LOSAT_X_MBLUTKEEP): the loop keeps
        // its megablast table from batch to batch.
        // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:929
        // The instance of the batch search is chosen here, once for the batch.
        let searched = if args.ungapped {
            search_query_batch::<true>(
                &args,
                batch_records.batch_queries(subject_finds.kept_letters()),
                source,
                &subject_metadata,
                Some((&mut *outputs, &output_formats)),
                parallel_pool,
                batching,
                input_start == 0,
                BatchStage::Search {
                    query_offsets: &batch_offsets,
                    query_masks: window_masker_masks.as_deref(),
                    lower_case_before: &lower_case_before,
                    masks_outside: &masks_outside,
                    last,
                    setup_only: SetupOnly::No,
                    repeats: &repeats,
                },
                &mut search_posts,
                x_lut_keep.as_ref(),
                &mut query_keep,
            )
        } else {
            search_query_batch::<false>(
                &args,
                batch_records.batch_queries(subject_finds.kept_letters()),
                source,
                &subject_metadata,
                Some((&mut *outputs, &output_formats)),
                parallel_pool,
                batching,
                input_start == 0,
                BatchStage::Search {
                    query_offsets: &batch_offsets,
                    query_masks: window_masker_masks.as_deref(),
                    lower_case_before: &lower_case_before,
                    masks_outside: &masks_outside,
                    last,
                    setup_only: SetupOnly::No,
                    repeats: &repeats,
                },
                &mut search_posts,
                x_lut_keep.as_ref(),
                &mut query_keep,
            )
        };
        // After the wait, before the posts of the batch's search: the search start's posts.
        let search_start = batch_search_start(source, &searched);
        if written_before {
            search_start.write(&mut *outputs.diagnostics, archive)?;
        } else {
            batch_warnings_slice!()[0].append(&search_start);
        }
        batch_warnings_slice!()[0].append(&search_posts);
        let batch = match searched {
            Ok(batch) => batch,
            Err(error) => {
                match error.downcast::<crate::blastinput::app::ErrorAfterBatchReports>() {
                    // NCBI reference (598d8ae6): c++/src/app/blast/blastn_app.cpp:295-318
                    // The reports of the batches before are written (for the first batch, the
                    // prologs that come with them), then the batch's title warnings (it was read
                    // before its search) and the error, which skips `PrintEpilog` (the outfmt 0
                    // footer and outfmt 7's last line): `after_batch_reports`.
                    Ok(failure) => fail_batch!(failure.error),
                    // The warnings of the batches read so far, in NCBI's order (the outfmt 0
                    // prolog of a Karlin-Altschul error of the first batch is written).
                    // EXPERIMENT (LOSAT_X_RPTSTREAM): those of the batches before were written
                    // with their reports, which a refusal of LOSAT's in a later batch follows (the
                    // traceback's of ambiguity data that it cannot decode, `x_rpt_stream`); the off
                    // path writes no report here.
                    Err(error) => {
                        write_refusal_warnings!();
                        return Err(error);
                    }
                }
            }
        };
        // The batch's set-up has written its `EffectiveSearchSpace` option, which the next batch's
        // search strategy request holds.
        if let Some(strategy) = args.strategy.as_ref() {
            strategy.note_searched(
                start..end,
                batch.searched.then(|| {
                    context0_searched(
                        &batch.query_eff_searchsp,
                        &batch.context_karlin,
                        batch_lengths[0],
                        0,
                    )
                }),
            )?;
        }
        // The batch's LOSAT_TIMING block, where its search wrote it before.
        if !batch.timing.is_empty() {
            crate::report::ostream::diagnostic_post(batch.timing.as_bytes());
        }
        let mut batch_hit_lists = batch.hit_lists;
        // NCBI reference (598d8ae6): c++/src/algo/blast/api/traceback_stage.cpp:264-275
        // A database: the batch's hit lists are finished now (`finish_query_hit_list`, the
        // end of NCBI's traceback), and the definition lines of the sequences they name are
        // read in NCBI's order where NCBI makes the batch's Seq-aligns
        // (`database::read_titles`), before the HSPs of score 0 are dropped. A header file
        // that NCBI cannot read fails this batch, after the reports of the batches before
        // and the messages of this batch's reading.
        // The taxonomy database's messages of each query's own fetches, where the batch's
        // prefetch is off (below), by query of the batch.
        let mut query_fetches: Vec<Vec<u8>> = Vec::new();
        // The posts of the batch's prefetch loads or LOSAT's refusal of them (`batch_titles`),
        // which follow its Seq-aligns' posts where the prefetch does not stop (`prefetch_posts`).
        let mut title_loads = Ok(crate::report::diag_log::Posts::default());
        // The batch's first read of a UTF8String header (`batch_titles`).
        let mut utf8_read = None;
        // NCBI's scope of the batch's queries, the one producer for the check of line RG item
        // X7, the batch's titles, whose subjects that it finds no load reads
        // (`BlastnDatabase::batch_titles`), and the prefetch (`shared::PrefetchQueries`; review 1 of
        // X7-1, S1): the batch's input records (those that `-query_loc` drops included, each with
        // its `Query_N` of the run, `FastaRecord::local_id`), in outfmt 5, whose scope the
        // formatter keeps, the records
        // read before them too, up to the record `xml_end` (the prefetch: the batch's last; the
        // reports: every record of the run, so that a later batch's query, which NCBI's kept
        // scope searches as the sequence, is found; or the scope kept of the batches read,
        // `xml_scope`, where the records are read batch by batch; or where it is not kept, the
        // records of the batches before that the database may hold and the batch's,
        // `EarlierQueries::scope_with`, line RG item X7-2c, decision XT-X7-2c-3). Where the
        // records are read batch by batch, the scope numbers them by their input records of the
        // run.
        let batch_scope = |xml_end: usize| match (&queries, &xml_scope) {
            (x_query_stream::Queries::Records { input, .. }, _) if xml => {
                crate::blastinput::query_batch::index_of_shown_records(
                    &input[..xml_end.min(input.len())],
                )
            }
            (_, Some(kept)) => kept.clone(),
            _ if keeps_xml_scope => earlier.scope_with(input_start, batch_records.input()),
            _ => crate::blastinput::query_batch::index_of_shown_records(batch_records.input()),
        };
        if let SubjectSource::Database(database) = source {
            let hitlist_size = args.report_counts.hitlist_size;
            let sorts_results = database.sorts_results();
            for (q_idx, hit_list) in batch_hit_lists.iter_mut().enumerate() {
                if let Some(hit_list) = hit_list {
                    finish_query_hit_list(
                        hit_list,
                        batch_lengths[q_idx],
                        hitlist_size,
                        args.max_hsps_per_subject.unwrap_or(0),
                        args.qcov_hsp_perc.unwrap_or(0.0),
                        args.subject_besthit,
                        args.culling_limit_value(),
                        args.best_hit(),
                        args.ungapped,
                        sorts_results,
                    );
                }
            }
            let read = (&mut titles, &mut batch_warnings_slice!()[0]);
            match database.batch_titles(
                batch.fetched_utf8,
                &mut batch_hit_lists,
                read,
                &mut title_loads,
                title_reads,
                args.hits_only,
                &crate::algorithm::common::database::LoadScope::new(args.parse_deflines, &|| {
                    ScopeQueries::of_scopes(query_scopes.as_ref(), start, || {
                        loads_scope(
                            (&queries, xml_scope.as_ref()),
                            (xml, input_end),
                            (batch_records.input(), &earlier),
                            &grown,
                        )
                    })
                }),
            ) {
                Ok(read) => utf8_read = read,
                Err(error) => {
                    let error =
                        match error.downcast::<crate::blastinput::app::ErrorAfterBatchReports>() {
                            Ok(failure) => failure.error,
                            // LOSAT's refusal: the warnings of the batches read so far, as for the
                            // other errors of a batch (below).
                            // EXPERIMENT (LOSAT_X_RPTSTREAM): those of the batches before were
                            // written with their reports, which the refusal follows (`x_rpt_stream`);
                            // the off path writes no report here.
                            Err(error) => {
                                write_refusal_warnings!();
                                return Err(error);
                            }
                        };
                    fail_batch!(error);
                }
            }
        }
        // An HSP left of its query (`left_of_query_refusal`): of a subject set NCBI's search of the
        // batch throws, after the prologs, the reports of the batches before and the batch's reader
        // messages. For a database search NCBI does not remap subjects and each report formatter
        // handles class N HSPs directly after the batch's prefetch.
        if !matches!(source, SubjectSource::Database(_)) {
            if let Some(error) = left_of_query_refusal(
                &args,
                &batch_hit_lists,
                &batch_lengths,
                &batch_offsets,
                batch_records.searched(),
            ) {
                fail_batch!(error);
            }
        }
        // NCBI reference (598d8ae6): c++/src/app/blast/blastn_app.cpp:304-309
        // The prefetch before the batch's reports reads `PRE_FETCH_SEQS_LIMIT`, after the batch's
        // search (a database's titles are read in its traceback, above): a value that NCBI cannot
        // convert stops the first batch here, after its reader's messages and before its query
        // warnings (`app::check_prefetch_environment`).
        if let Err(error) = crate::blastinput::app::check_prefetch_environment(
            outputs.only_archive() || args.hits_only,
        ) {
            fail_batch!(error);
        }
        // LOSAT's refusal of a reported sequence with the id of a query of its scope (line RG
        // item X7: a `-parse_deflines` id, or a generated one), after NCBI's own errors of the
        // batch (the prefetch environment's above): the warnings of the batches read so far, as
        // for a refusal of a title (above). A generated id's refusal is held (`found_refusal`)
        // until after the batch's prefetch (`BatchQueries::held`).
        let mut found_refusal = None;
        let found_check = found_check_database(
            source,
            &args,
            query_scopes.is_some(),
            &titles,
            &batch_hit_lists,
        );
        if let Some(database) = found_check {
            match check_batch_found_queries(
                database,
                &titles,
                &batch_hit_lists,
                (&output_formats, &mut outputs.formats[..]),
                outputs.hits.is_some(),
                parsed_shown,
                (&queries, queries.run_skipped(query_input)),
                &batch_records,
                (&batch_lengths, &batch_input_lengths, &batch_skipped),
                (start, input_start..input_end, ranged, xml),
                query_scopes.as_ref(),
                // The scope of a batch read batch by batch numbers the batch's records from its
                // first.
                (
                    &batch_scope,
                    if keeps_xml_scope { input_start } else { 0 },
                    &earlier,
                ),
                &mut query_bioseqs,
                args.app().name(),
            ) {
                Ok(held) => found_refusal = held,
                Err(error) => {
                    // EXPERIMENT (LOSAT_X_RPTSTREAM): those of the batches before were written
                    // with their reports.
                    write_refusal_warnings!();
                    return Err(error);
                }
            }
        }
        // The reported pairs of the batch's queries and the `-subject` records that the scope finds
        // as a query with other contents (line RG-XT item X7-6), checked as a database's above.
        let hits_collected = outputs.hits.is_some();
        if let Err(error) = subject_finds.check(
            (
                &batch_hit_lists,
                &batch_records,
                (&batch_lengths, &batch_input_lengths, &batch_skipped),
            ),
            (&output_formats, &mut outputs.formats[..], hits_collected),
            (&queries, &kept, queries.run_skipped(query_input)),
            (start, input_start..input_end, ranged),
            query_scopes.as_ref(),
            &mut query_bioseqs,
            args.app().name(),
        ) {
            write_refusal_warnings!();
            return Err(error);
        }
        if let SubjectSource::Database(database) = source {
            for hit_list in batch_hit_lists.iter_mut().flatten() {
                drop_hsps_of_score_zero(hit_list);
            }
            // NCBI reference (598d8ae6): c++/src/app/blast/blastn_app.cpp:304-312
            // Before the reports of a batch NCBI fetches every subject that the batch reports
            // (those with Seq-aligns: the HSPs of score 0 are dropped), and with `taxdb.bti`
            // on the search path the taxonomy database writes its messages there
            // (`BlastnDatabase::prefetch_messages`: the texts of opening it at the run's first
            // lookup, a volume's lookup of a taxid once per run): after the reader's messages
            // of the batch and before the warnings of its first query, which are added below.
            // They go with the warnings, where the first format is outfmt 0, 5, 6, 7 or 17, or
            // with `PRE_FETCH_SEQS_LIMIT=2147483647` 8, 9 or 12, which write the reader's messages
            // only (`BlastnOutputFormat::prefetches_subjects`), so every writer of the batch's
            // reports writes them there (the reports after the loop, LOSAT_X_RPTSTREAM's
            // batch writes, the error paths that write the reports of the batches before).
            // Without `taxdb.bti` nothing is read. A refusal (a taxonomy database or a taxid
            // that LOSAT cannot read as NCBI does) or an error of the taxonomy database is
            // written as the titles' refusals above: with LOSAT_X_RPTSTREAM after the reports of
            // the batches before (`x_rpt_stream`).
            // Where the prefetch fails at a subject with parsed Seq-ids, NCBI writes its warning
            // after those messages (`BlastnDatabase::batch_prefetch`), with or without
            // `taxdb.bti`.
            let taxdb_found = database.taxdb_found();
            let first_rows = database::format_rows(output_formats.first());
            // NCBI's scope at the batch's prefetch (`shared::PrefetchQueries`), made only where it
            // stops (both forms of the prefetch below): `batch_scope` up to the batch's last
            // record (outfmt 5 keeps the records read before the search, or `xml_scope` where
            // the records are read batch by batch, as `query_scopes` above). A subject that it
            // finds as a query (`query_bioseqs`, by the run's searched query) is neither looked up
            // nor loaded there.
            let scope = || batch_scope(input_end);
            // NCBI reference (598d8ae6): c++/src/algo/blast/api/repeats_filter_cxx.cpp:374-399
            // The search of the repeats of `-filtering_db` (`hits_only`) has no formatter and no
            // prefetch of its subjects: it looks no subject up by its Seq-id (line WQA D41).
            let prefetch = if run_loads.ended() || args.hits_only {
                None
            } else if output_formats
                .first()
                .is_some_and(|format| format.prefetches_subjects())
                && (taxdb_found || database.parsed_seqids())
            {
                // A custom tabular report with a plural name looks every taxid of its rows up,
                // taxid 0 too, and the XML2 and JSON `Hit`s each taxid that is not 0, which the
                // prefetch does not: the rows of a batch with hits may open the taxonomy database
                // before a later batch's prefetch (`shared::RowLookups`).
                let rows = if taxdb_found {
                    crate::algorithm::common::database::RowLookups::of_first_format(
                        outputs
                            .formats
                            .first()
                            .and_then(crate::api::local_blast::FormatOutput::report_format),
                        matches!(
                            output_formats.first(),
                            Some(BlastnOutputFormat::CustomTabular(spec)) if spec.looks_up_every_taxid()
                        ),
                    )
                } else {
                    crate::algorithm::common::database::RowLookups::None
                };
                // A query's own fetches where the batch's prefetch is off: the texts of the
                // subjects its report reads, kept by subject where the first format writes them
                // where it reads each (`ReportFormat::places_subject_reads`), else returned for the
                // query's warnings; the pairwise report (outfmt 0 to 4) reads those that it shows
                // as its writer reads them (`database::pairwise_reading`).
                let first_report = outputs
                    .formats
                    .first()
                    .and_then(crate::api::local_blast::FormatOutput::report_format);
                let fetches = database::QueryFetches::of(
                    (database, &titles),
                    (&run_loads, query_bioseqs.numbered_from(0)),
                    first_report,
                    (
                        rows,
                        database::pairwise_reading(
                            &output_formats,
                            args.formatting.report_sort(),
                            args.report_counts,
                        ),
                    ),
                    (!args.ungapped, batch_placements),
                );
                let seq_aligns_of = |hit_lists: &[Option<BlastnHitList>]| -> usize {
                    database::seq_aligns_of(hit_lists, !args.ungapped)
                };
                let seq_aligns = seq_aligns_of(&batch_hit_lists);
                // Where `PRE_FETCH_SEQS_LIMIT` turns the batch's prefetch off
                // (`shared::prefetch_off`), each query's report fetches the subjects it shows,
                // after the query's own warnings (`query_fetches`, added after them below), where
                // the first format reads their Bioseqs (`TabularSpec::subject_fetch`; BLASTN's
                // formatter does not fetch for the identities, so every row reads them or none
                // does). NCBI looks the taxonomy up only where it fetches a subject: in such a
                // report, or in the prefetch of a batch with Seq-aligns (one without them loads
                // no id, below). Where the report stream acts (`x_rpt_stream`), a
                // later batch's refusal comes after the reports of the batches before, as the
                // stream's other refusals of a batch's reported subjects; without it every
                // report is written after the loop, so the refusal comes before any report.
                // The reports load the batch's subjects one by one where its prefetch is off or
                // fails at a subject whose lookup throws on the id (the one answer,
                // `shared::BatchPrefetch::loads_one_by_one`): after such a prefetch, its posts, then
                // the texts of the reads of the loads that it did not make (review 1 of line DBID
                // pf7, H1).
                let format = database::prefetch_format(&output_formats);
                // The batch's queries are the run's from `start` (its finds,
                // `PrefetchQueries::finding` below).
                let read = database::batches_prefetch(
                    format,
                    (&batch_hit_lists, Some(&titles)),
                    (0, query_bioseqs.numbered_from(start)),
                    &[],
                    !args.ungapped,
                )
                // Numbered by the batch's first query in the run, as the walk names it
                // (`database::walk`; RG-D pf-batch D3).
                .report_read(0, start);
                let prefetch_queries = crate::algorithm::common::database::PrefetchQueries::new(
                    start, read.batch, &scope,
                )
                .where_reports_unchanged_by_load_throws(database::reports_unchanged_by_load_throws(
                    &output_formats,
                ))
                .finding(query_bioseqs.numbered_from(0), start..end);
                // NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:768-772
                // A batch without Seq-aligns prefetches no sequence.
                let prefetch =
                    if crate::algorithm::common::database::prefetch_off(format, seq_aligns)
                        || seq_aligns == 0
                    {
                        Ok(Posts::new())
                    } else {
                        // Outfmt 5 first: whether NCBI's XML stream cut a report of the batches
                        // before (`shared::XmlCuts`), asked only where the batch's prefetch stops, by
                        // the record of their loads (`LoadedBefore`: a cut report loads nothing) and
                        // the texts that the cut reports left (`shared::XmlReportsBefore`), where the
                        // loop holds the batches before. Where the report stream acts
                        // (`x_rpt_stream`) it holds none of them: their reports were written, which
                        // left their texts in the run's ledger (`ReadLoad::left_out` at a cut, as
                        // BLASTX's batches), and their loads are in the run's record, without those
                        // of a cut report (`BlastnDatabase::note_written`), so nothing is modelled.
                        // The record that the report shows (`query_batch::xml_shown_of`).
                        let shown_scopes = query_scopes.as_ref().map(|s| s.numbered_from(0));
                        let xml_cut = |query: usize| {
                            crate::algorithm::common::database::XmlCuts::record_cut(
                                queries.before(&kept, start).searched,
                                shown_scopes,
                                query,
                            )
                        };
                        // The posts before each query's report: those of the prefetch of the
                        // batch it begins (`warnings`, the batches before this one).
                        let prefetched = |query: usize| warnings.get(query);
                        let xml_cuts = crate::algorithm::common::database::XmlCuts::of(
                            matches!(output_formats.first(), Some(BlastnOutputFormat::Xml))
                                && !stream.acting(),
                            &xml_cut,
                        );
                        let xml_before = xml_cuts.reports_before(&query_reads, &prefetched);
                        database.batch_prefetch(
                            (&titles, &run_loads),
                            database::LoadedBefore {
                                hits: &hit_lists,
                                spans: &batch_spans,
                                format: database::prefetch_format(&output_formats),
                                limit: crate::algorithm::common::database::prefetch_seqs_limit(),
                                rows: first_rows,
                                cuts: xml_cuts,
                            },
                            &batch_hit_lists,
                            !args.ungapped,
                            &prefetch_queries.after_xml_reports(xml_before.as_ref()),
                        )
                    };
                let prefetch = prefetch.and_then(|posts| {
                    if !read.one_by_one {
                        // Not a subject that the batch's scope finds as a query, which the
                        // prefetch left out and whose row looks nothing up.
                        fetches.rows_open(&batch_hit_lists, |hsp_list| {
                            !prefetch_queries.finds(hsp_list.oid)
                        })?;
                    } else if taxdb_found || database.db.scope_utf8_seen() {
                        // Else the reports' fetches look nothing up nor post a warning.
                        let reads_slice: &mut [QueryReads] = if stream.acting() {
                            &mut streamed_reads
                        } else {
                            &mut query_reads[start..end]
                        };
                        query_fetches = fetches.batch(
                            &batch_hit_lists,
                            start,
                            batch_placements_first,
                            (
                                first_rows != crate::report::tabular::SubjectFetch::Never,
                                read.prefetch_fails,
                            ),
                            reads_slice,
                        )?;
                    }
                    Ok(posts)
                });
                // A refusal where NCBI crashes in the batch's loads fails the batch
                // (`shared::batch_loads_error`).
                Some(prefetch.map_err(|error| {
                    crate::algorithm::common::database::batch_loads_error(start, error)
                }))
            } else {
                None
            };
            let prefetch_error = match prefetch {
                // A stop of the prefetch comes before every load that posts, and LOSAT's refusal
                // where NCBI crashes at a load takes the batch's posts as a stop does
                // (`common::database::TitlePosts`): the batch's posts are its Seq-aligns'.
                Some(Err(error)) if error.is::<app::ErrorAfterBatchReports>() => {
                    let failure = error
                        .downcast::<app::ErrorAfterBatchReports>()
                        .expect("the error was checked to be an ErrorAfterBatchReports");
                    fail_batch!(failure.error);
                }
                prefetch => prefetch_posts(&mut batch_warnings_slice!()[0], title_loads, prefetch),
            };
            if let Some(error) = prefetch_error {
                write_refusal_warnings!();
                return Err(error);
            }
            // The held refusal of a sequence found by a generated id (above), after the prefetch's
            // error or refusal and its posts: after the reports of the batches before and the
            // batch's messages, where NCBI formats the batch (review 2 of line RG item X7-1, S4).
            if let Some(error) = found_refusal {
                fail_batch!(error);
            }
            // The later formats that prefetch by the other answer (the report stream takes none).
            if !args.hits_only {
                let read = other_answer::AnswerBatch {
                    args: &args,
                    database,
                    titles: &titles,
                    utf8: utf8_read.as_ref(),
                    span: start..end,
                    hit_lists: &batch_hit_lists,
                    held: (&hit_lists, &batch_spans),
                    placements: (batch_placements, batch_placements_first),
                    scope: &scope,
                    seen: query_bioseqs.numbered_from(0),
                };
                let warnings = batch_warnings_slice!();
                if let Err(error) =
                    other_answers.read_batch(&read, &output_formats, &mut outputs.formats, warnings)
                {
                    fail_batch!(error);
                }
            }
            // EXPERIMENT (LOSAT_X_RPTSTREAM): the loop writes the batch's reports below and drops
            // its lists, so a later batch's stop does not find them among those it holds (the
            // prefetches' `before`): the run's record of what NCBI's data loader loaded for the
            // batch, which its writers note after the walk of its loads, whose order it takes
            // (`BlastnDatabase::before_batch`, `note_written`; nothing for a database that cannot
            // stop; line DBID ord-hold).
            if stream.acting() {
                // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml_format.cpp:372-375
                // (cited at `report::query_warnings::ReadCursor::cut`: an `Iteration` that NCBI's
                // XML stream cuts before its first `Hit` makes none of its loads) Outfmt 5 first:
                // the batch's reports that the stream cuts, by the record that each shows
                // (`query_batch::xml_shown_of`, the labels of the batch's own queries).
                let shown_scopes = query_scopes.as_ref().map(|s| s.numbered_from(start));
                let batch_cut = |query: usize| {
                    let shown = crate::blastinput::query_batch::xml_shown_of(shown_scopes, query);
                    batch_records.searched().get(shown).is_some_and(|record| {
                        crate::report::blast_xml::names::iteration_cut_before_hits(
                            record.local_id.as_bytes(),
                            record.warning_id(),
                            record.believed(),
                            record.seq_loc_believed(),
                            &record.title,
                            false,
                            None,
                        )
                    })
                };
                database.before_batch(
                    start,
                    first_rows,
                    (
                        matches!(output_formats.first(), Some(BlastnOutputFormat::Xml)),
                        batch_hit_lists.len(),
                        &batch_cut,
                    ),
                );
            }
            // NCBI reference (598d8ae6): c++/src/app/blast/blastn_app.cpp:277
            // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2295-2314
            database.reset_scope();
        }
        {
            let bw = batch_warnings_slice!();
            warn_batch_queries(
                &args,
                (&batch.context_karlin, batch.searched, source),
                (batch_records.searched(), &batch_lengths, &batch_ordinals),
                (&repeats, start),
                outputs,
                bw,
            );
            // The texts of the first format's fetches one by one are its own, as its result
            // warnings (`Posts::first_format`).
            for (index, messages) in query_fetches.into_iter().enumerate() {
                bw[index].first_format_lines(&messages);
            }
        }
        // NCBI's `Int4` count of the batch's successful initial extensions.
        sizes.searched(batch.good_init_extends as u32 as i32);
        batching.batch_size = sizes.current();
        // NCBI reference (598d8ae6): c++/src/app/blast/blastn_app.cpp:299-300
        // For a caller that sizes the batches itself (`QueryBatchSizes`).
        if let Some(observer) = outputs.observer.as_deref_mut() {
            observer.batch_extensions(batch.good_init_extends as u32 as i32);
        }
        // EXPERIMENT (LOSAT_X_RPTSTREAM): the batch's reports, written now, after the mixer
        // has its gie, as NCBI's loop prints a batch's result sets (`x_rpt_stream.rs`). The
        // batch's lists and per-query values stay numbered from 0 and are handed directly to
        // `write_reports` without shifting or appending into run-wide buffers.
        if stream.acting() {
            // A live batch's placements and ordinals are its own: they move into its input.
            let batch_input = match live_placements {
                Some(placements) => QueryInput {
                    placements,
                    ordinals: batch_ordinals.into_owned(),
                    input_lengths: Vec::new(),
                    skipped: Vec::new(),
                    range_length: query_input.range_length,
                },
                None => x_rpt_stream::batch_input(query_input, start..end),
            };
            let batch_ranges = ReportRanges {
                queries: &batch_input,
                subjects: subject_ranges,
            };
            // EXPERIMENT (LOSAT_X_PAIRWISEPAR): the pool formats the batch's outfmt 0 report while
            // it is idle (between the loop's searches).
            let x_pool = Some(parallel_pool);
            streamed_unsearched.clear();
            streamed_unsearched.resize(count, !batch.searched);
            stream.write(outputs, count, false, |outputs, written| {
                let call = batch_records.report_queries(input_start);
                write_reports(
                    &args,
                    call,
                    report_subjects!(subject_finds.archive_found(queries, call, &kept)),
                    &batch_ranges,
                    outputs,
                    &output_formats,
                    BatchResults {
                        hit_lists: batch_hit_lists,
                        warnings: &streamed_warnings,
                        reads: &streamed_reads,
                        lengths: &batch_lengths,
                        unsearched: &streamed_unsearched,
                        query_masks: &batch.query_masks,
                        repeat_hits: &batch_repeat_hits,
                        context_karlin: &batch.context_karlin,
                        query_eff_searchsp: &batch.query_eff_searchsp,
                        batches: &[],
                        // How the XML family shows each result under `-parse_deflines` and its
                        // repeats, numbered from the batch's first query (`Written::queries`).
                        query_scopes: query_scopes.as_ref(),
                    },
                    false,
                    written,
                    x_pool,
                )
            })?;
            // Formats that have all failed alone, in this batch's reports or before, end the call
            // here: no later batch is read, searched or prefetched, as each one's run alone ended
            // with its refusal (`ReportOutputs::end_if_all_failed`; line RG item X7-2h, review
            // RV2H-1 A3).
            outputs.end_if_all_failed()?;
        } else {
            // The batch numbers its queries from 0.
            let first = start as u32;
            hit_lists.extend(batch_hit_lists.into_iter().map(|list| {
                list.map(|mut list| {
                    for hsp_list in &mut list.hsplist_array {
                        hsp_list.query_index += first;
                        for hsp in &mut hsp_list.hsps {
                            hsp.q_idx += first;
                        }
                    }
                    list
                })
            }));
            batch_spans.push(start..end);
            unsearched.extend(std::iter::repeat_n(!batch.searched, count));
            query_masks.extend(batch.query_masks);
            repeat_hits.extend(batch_repeat_hits);
            context_karlin.extend(batch.context_karlin);
            query_eff_searchsp.extend(batch.query_eff_searchsp);
        }
        // The batch's per-query buffers of the stream are emptied (their allocations stay).
        streamed_warnings.clear();
        streamed_reads.clear();
        // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2310-2313
        // Where outfmt 5 reads the records batch by batch against a database (`keeps_xml_scope`),
        // the records of a batch that another follows whose ids the database may hold, for the
        // later batches' reports of a sequence that the scope finds as one of them
        // (`query_bioseq::EarlierQueries`; a lookup per id only where the database may hold a
        // generated id, asked once for the run; none in a run of one batch).
        if let (true, SubjectSource::Database(database), false) = (keeps_xml_scope, source, last) {
            let lookup = earlier_lookup.get_or_init(|| {
                crate::report::query_bioseq::EarlierQueries::database_lookup(&database.db)
            });
            earlier.keep_batch(
                input_start,
                batch_records.input(),
                &batch_input_lengths,
                lookup,
            );
        }
        // EXPERIMENT (LOSAT_X_QSTREAM, LOSAT_X_BNQPACK): the batch's records are kept for a later
        // writer (moved when the loop took them out of their store), or dropped, but what a later
        // batch's `-subject` finds read of them (`SubjectFindRun::note_taken`).
        if keep {
            queries.note_kept(kept.keep(batch_records, query_input.placements.ranged()));
        } else {
            subject_finds.note_taken(
                batch_records.input(),
                input_start,
                (&queries, args.id_scope.as_deref()),
            );
            drop(batch_records);
        }
        queries.done(input_end);
        input_start = input_end;
    }
    // EXPERIMENT (LOSAT_X_MBLUTKEEP): the loop's kept table is freed with the loop.
    drop(x_lut_keep);
    // So is its query buffer (the reports below do not read it).
    drop(query_keep);

    let reports = |outputs: &mut ReportOutputs<'_>| {
        write_batch_reports(
            &args,
            queries.all(&kept),
            report_subjects!(subject_finds.archive_found(queries, queries.all(&kept), &kept)),
            &report_ranges,
            outputs,
            &output_formats,
            BatchResults {
                hit_lists,
                warnings: &warnings,
                reads: &query_reads,
                lengths: &lengths,
                unsearched: &unsearched,
                query_masks: &query_masks,
                repeat_hits: &repeat_hits,
                context_karlin: &context_karlin,
                query_eff_searchsp: &query_eff_searchsp,
                batches: &batch_spans,
                query_scopes: query_scopes.as_ref(),
            },
            true,
            Some(parallel_pool),
        )
    };
    if !stream.acting() {
        return reports(outputs);
    }
    // EXPERIMENT (LOSAT_X_RPTSTREAM): every batch's reports are written; the epilogs remain
    // (NCBI's `PrintEpilog` after its loop), written by the report code for no query, with
    // the queries of every batch counted (outfmt 7's last line).
    stream.write(outputs, 0, true, |outputs, written| {
        write_reports(
            &args,
            x_query_stream::ReportQueries::default(),
            report_subjects!(Default::default()),
            &report_ranges,
            outputs,
            &output_formats,
            BatchResults {
                hit_lists: Vec::new(),
                warnings: &[],
                reads: &[],
                lengths: &[],
                unsearched: &[],
                query_masks: &[],
                repeat_hits: &[],
                context_karlin: &[],
                query_eff_searchsp: &[],
                batches: &[],
                query_scopes: None,
            },
            true,
            written,
            None,
        )
    })?;
    Ok(())
}

/// The batch's posts (`warnings`, after those of its Seq-aligns' titles) where its prefetch
/// (`prefetch`, `None` where it is off) does not stop: the posts of its loads (`loads`,
/// `BlastnDatabase::batch_titles`), then the prefetch's own, which follows the first format: they
/// are the first format's (`Posts::first_format`). Returned: LOSAT's refusal of those loads
/// (asked before the prefetch, which came first there), else the prefetch's error. A part of
/// `run_in_pool`, whose length the function size limit caps.
///
/// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:755-772
fn prefetch_posts(
    warnings: &mut crate::report::diag_log::Posts,
    loads: Result<crate::report::diag_log::Posts>,
    prefetch: Option<Result<crate::report::diag_log::Posts>>,
) -> Option<anyhow::Error> {
    match loads {
        Ok(loads) => warnings.append(&loads),
        Err(refusal) => return Some(refusal),
    }
    match prefetch? {
        Ok(posts) => {
            warnings.first_format(&posts);
            None
        }
        Err(error) => Some(error),
    }
}

// No NCBI counterpart (when LOSAT reads the records only): it changes no value NCBI computes.
/// EXPERIMENT (LOSAT_X_QSTREAM): the letters of the largest query batch of a search of `args`, as
/// `run_in_pool` reads its batches (`query_batching_from_environment`): the fixed size when there
/// is one (`BATCH_SIZE`, or another running application's, a `TSeqPos`), else the
/// `CBatchSizeMixer` maximum (`CHUNK_SIZE`, or the task's chunk size, less 1000: 999,000 letters
/// for blastn, 4,999,000 for megablast and dc-megablast; as the loop's `TSeqPos`, so a maximum
/// below 0 is a batch of about 4.29e9 letters); 0 when the variables cannot be read (the search
/// stops at them before its first batch).
fn x_query_batch_letters(args: &BlastnArgs) -> u64 {
    let batching = app_query_batch_size(args).and_then(|app_batch_size| {
        query_batching_from_environment(
            super::super::coordination::task_uses_megablast_chunks(&args.task),
            app_batch_size,
        )
    });
    match batching {
        Ok((batching, _)) => match batching.fixed {
            Some(size) => u64::from(size),
            None => u64::from(batching.split.mixer_max_batch_size() as u32),
        },
        Err(_) => 0,
    }
}

// No NCBI counterpart: LOSAT's verbose, debug and trace output (it changes no value NCBI computes).
/// EXPERIMENT (LOSAT_X_RPTSTREAM): whether a search writes verbose, debug or trace output while its
/// batches are searched (`-verbose`, `BLEMIR_DEBUG`, `LOSAT_DEBUG_BLASTN`,
/// `LOSAT_DEBUG_COORDS[_START]`, the blastn trace, the thread diagnostics). The switch then keeps
/// the reports written after the loop, where that output comes before them.
fn x_debug_output(args: &BlastnArgs) -> bool {
    args.verbose
        || crate::utils::xdiag::var_os("BLEMIR_DEBUG").is_some()
        || [
            "LOSAT_DEBUG_BLASTN",
            "LOSAT_DEBUG_COORDS",
            "LOSAT_DEBUG_COORDS_START",
        ]
        .iter()
        .any(|name| std::env::var_os(name).is_some())
        || blastn_trace::enabled()
        || crate::utils::threading::diagnostics_enabled()
}

/// Whether the prolog of `format` comes with its reports (or, for a run that stops before any
/// report, from `write_pairwise_prologs`) and not before the search: the start of the XML2 and
/// JSON documents of outfmt 16 and 15. NCBI writes that start before the search too
/// (`PrintProlog`), where it waits in its stream's buffer until the first report is flushed, and
/// LOSAT refuses a report (a title that NCBI crashes on, `names::Refusal`) where NCBI makes it
/// (remaining-gaps DECISIONS D-SO-6), so that a refused first report writes nothing: the start
/// is written with the first report (`blast_xml::StartFirst`), or by the path of an NCBI error
/// that stops the run before one. The outfmt 0 to 4 prolog and outfmt 20's line of the field
/// names (after the taxonomy database's warning of its formatter,
/// `tabular::write_tabular_prolog_warning`) come before the search for every sink
/// (`write_pairwise_prologs`; a library `File` sink is kept for the run,
/// `api::local_blast::KeptFile`): LOSAT's refusals of a query batch or of the custom tabular report
/// come after them, after NCBI's bytes before that point.
fn prolog_with_report(output_format: BlastnOutputFormat) -> bool {
    matches!(output_format, BlastnOutputFormat::Xml2(_))
}

/// What the outfmt 0 report of the search introduces (`BlastnIntro`, with its NCBI reference):
/// megablast's reference, and matrix-only scoring from the option values of reward and penalty
/// (NCBI's `m_DisableKAStats`, set for every task of the BLASTN application).
fn blastn_intro(args: &BlastnArgs) -> BlastnIntro {
    let (reward, penalty, _, _) = super::super::coordination::determine_scoring_params(args);
    BlastnIntro {
        megablast: args.pairwise_megablast_reference(),
        indexed_megablast: args.megablast_index_loaded.is_some(),
        matrix_only: super::super::coordination::matrix_only_scoring(reward, penalty),
    }
}

/// Writes and flushes the outfmt 0 to 4 prolog and outfmt 20's line of the field names of every
/// sink before the search (`before_search`) or, for a run that stops before any report, the
/// prologs that come with the first report (`prolog_with_report`: outfmt 15 and 16). A format that
/// failed alone before (the `-db` list's sums) has none, as its run alone ended there.
fn write_pairwise_prologs(
    outputs: &mut ReportOutputs<'_>,
    output_formats: &[BlastnOutputFormat],
    intro: BlastnIntro,
    shown: &ShownSubjects,
    before_search: bool,
) -> Result<()> {
    let (first, later_search) = (outputs.lead(), outputs.later_search());
    let formats = outputs.formats.iter_mut().zip(output_formats);
    for (index, (format, &output_format)) in formats.enumerate() {
        if format.refusal.refused() {
            continue;
        }
        // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:348-357
        // Outfmt 20: the warning of its formatter, then the line of the field names, flushed.
        if let (Some(spec), true) = (output_format.tabular_spec(), before_search) {
            super::super::tabular::write_tabular_prolog_warning(
                spec,
                shown.tabular_taxdb_found,
                shown.app,
                &mut crate::api::local_blast::run_part_stderr(
                    (&mut outputs.later_warnings, index, later_search),
                    Some(index) == first,
                    &mut *outputs.diagnostics,
                ),
            )?;
            crate::report::tabular::write_field_names(
                spec,
                crate::blastinput::app::Program::Blastn,
                &mut format.sink,
            )?;
        }
        let writes_prolog = match output_format {
            BlastnOutputFormat::Pairwise(_) => before_search,
            _ => !before_search && prolog_with_report(output_format),
        };
        if writes_prolog {
            let posts = crate::report::query_warnings::html_posts_sink(
                outputs.html_posts.as_deref_mut(),
                &mut *outputs.diagnostics,
            );
            write_format_prolog(format, output_format, intro, shown, posts)?;
        }
    }
    Ok(())
}

/// Writes and flushes the prolog of one sink, for the formats that have one here (outfmt 0, 15, 16;
/// outfmt 20's is `write_pairwise_prologs`'); `diagnostics` takes the posts of a `-html` prolog's
/// references (`query_warnings::html_posts_sink`).
fn write_format_prolog(
    format: &mut FormatOutput<'_>,
    output_format: BlastnOutputFormat,
    intro: BlastnIntro,
    shown: &ShownSubjects,
    diagnostics: &mut dyn std::io::Write,
) -> Result<()> {
    if output_format.is_pairwise() {
        let mut writer = crate::cli::NcbiOstream::sink(&mut format.sink)?;
        write_blastn_pairwise_prolog(
            &mut writer,
            crate::wording::REPORT_VERSION,
            intro,
            &shown.pairwise_name,
            // Printed for a subject set only (a database prints `database`).
            i64::from(shown.num_seqs),
            shown.total_letters,
            shown.database.as_ref(),
            shown
                .html_links
                .as_deref()
                .map(|links| (links, diagnostics)),
        )?;
        std::io::Write::flush(&mut writer)?;
    } else if let Some(kind) = output_format.xml2_kind() {
        let mut writer = format.sink.open()?;
        writer.write_all(&crate::report::blast_xml2::framing::prolog_bytes(kind))?;
        writer.flush()?;
    }
    Ok(())
}

/// The results of the query batches searched so far, indexed by query (two contexts per
/// query).
struct BatchResults<'a> {
    hit_lists: Vec<Option<BlastnHitList>>,
    /// The warnings written before each query's report (`QueryWarnings`).
    warnings: &'a [Posts],
    /// The texts of the subjects that each query's report reads one by one
    /// (`BlastnReportInputs::query_reads`).
    reads: &'a [crate::report::query_warnings::QueryReads],
    lengths: &'a [usize],
    unsearched: &'a [bool],
    query_masks: &'a [Vec<MaskedInterval>],
    /// With `-filtering_db` and the BLAST archive, each query's repeat hits that its batch's
    /// set-up found (`repeat_batch_masks`; 0-based, inclusive, in the searched letters), which
    /// the archive's masks join (`archive::CallBatches::repeat_hits`); empty otherwise.
    repeat_hits: &'a [Vec<(usize, usize)>],
    context_karlin: &'a [Option<ContextKarlin>],
    query_eff_searchsp: &'a [i64],
    /// The searched queries of each query batch of the call, in order, for the reports of
    /// every batch written at once (the BLAST archive writes one document per batch, and each
    /// batch's prefetch counts its own Seq-aligns, `common::database::BatchPrefetch`); empty
    /// when the call is one batch.
    batches: &'a [std::ops::Range<usize>],
    /// Under `-parse_deflines`, the run's scopes of the queries (numbered from the run's first),
    /// how NCBI's XML family formats show each query's result (`QueryScopesFrom::xml_show`) and
    /// which queries NCBI's set-up read in their earlier records (`QueryScopesFrom::repeat`:
    /// their warnings and outfmt 0's `Length=`); `None` for the reports without queries.
    query_scopes: Option<&'a crate::blastinput::query_batch::QueryScopes>,
}

/// The reports of the batches before a batch at which the run stops (`write_reports_before!` of
/// `run_in_pool`), before the batch's messages and its error. In the first batch nothing was
/// streamed: the call of the off path (`before`) writes the prologs that come with the reports
/// (XML2's; outfmt 20's line of the field names came before the search, `write_pairwise_prologs`).
/// Later, the start of a `-subject` XML2 or JSON document that no call has written yet
/// (`blast_xml::StartFirst`), as the off path's call writes it. Formats that have all failed alone
/// in those reports (or their prologs) end the call there, without the batch's messages and error,
/// as each one's run alone ended with its refusal (`ReportOutputs::end_if_all_failed`; line RG
/// item X7-2h, review RV2H-1 A3); but where they did at the batch's own check (its error `ends`
/// is `FormatsAllFailed`), whose messages each one's run alone wrote
/// (`ReportOutputs::end_if_all_failed_before`; line RG item X7-2h PR 1, audit of the `-subject`
/// finds checks).
fn write_reports_before_stop<'o>(
    stream: &mut x_rpt_stream::Stream,
    (start, ends): (usize, Option<&anyhow::Error>),
    outputs: &mut ReportOutputs<'o>,
    output_formats: &[BlastnOutputFormat],
    before: impl FnOnce(&mut ReportOutputs<'o>) -> Result<()>,
) -> Result<()> {
    if stream.acting() && start > 0 {
        stream.finish_sam(outputs)?;
        stream.start_xml2_at_stop(outputs, output_formats)?;
    } else {
        before(outputs)?;
    }
    outputs.end_if_all_failed_before(ends)
}

/// Writes what NCBI has written when a query batch fails, before its error: the reports of
/// the batches before (`before`, the queries searched so far; without the epilog; the SAM
/// documents as `sam` says), or, for the first batch, the outfmt 0 prolog of the sinks that write
/// it with the reports (the others wrote it before the search, `write_pairwise_prologs`).
#[allow(clippy::too_many_arguments)]
fn write_before_failed_batch(
    args: &BlastnArgs,
    before: x_query_stream::ReportQueries<'_>,
    subjects: ReportSubjects<'_>,
    ranges: &ReportRanges<'_>,
    outputs: &mut ReportOutputs<'_>,
    output_formats: &[BlastnOutputFormat],
    sam: SamAtStop,
    results: BatchResults<'_>,
) -> Result<()> {
    if before.searched.is_empty() {
        write_pairwise_prologs(
            outputs,
            output_formats,
            blastn_intro(args),
            subjects.shown,
            false,
        )
    } else {
        write_reports(
            args,
            before,
            subjects,
            ranges,
            outputs,
            output_formats,
            results,
            false,
            x_rpt_stream::Written {
                sam_unwritten: sam == SamAtStop::Unwritten,
                ..x_rpt_stream::Written::default()
            },
            None,
        )
    }
}

/// What the reports written before a batch at which the run stops (`write_before_failed_batch`,
/// `x_rpt_stream::Stream::finish_sam`) do with the run's SAM documents (outfmt 17), whose records
/// NCBI holds until the end of the run.
#[derive(Clone, Copy, PartialEq, Eq)]
enum SamAtStop {
    /// Written: an NCBI error destroys the formatter, which writes the records of the batches
    /// before (`blastn_app.cpp:186-327`).
    Written,
    /// Not written (no SAM bytes): the run stops at a batch's refusal of a `-subject` find
    /// (`resolve_subject_finds`; line RG-XT item X7-6), such as a query of a later batch that
    /// NCBI's scope finds for a `-subject` record. Where NCBI goes on, its document names every
    /// query of the run in its header; where it exits 3 (`CSeqVector_CI`), it writes the records
    /// of the batches before: no bytes are a prefix of both. (A refusal at the first batch
    /// writes no SAM bytes either way.)
    Unwritten,
}

/// The subjects as the reports read them: what the batches searched, how the reports show
/// it, and for a database the stored titles of the sequences that the final hit lists
/// name (`database::read_titles`; empty for a subject set).
#[derive(Clone, Copy)]
struct ReportSubjects<'a> {
    source: SubjectSource<'a>,
    shown: &'a ShownSubjects,
    /// What the reports show of the reported database sequences, the run's
    /// (`database::parsed_shown`, made once in `run_in_pool`).
    parsed: crate::algorithm::common::database::ParsedShown,
    titles: &'a database::DatabaseTitles,
    /// The query Bioseqs that NCBI's scope finds for reported sequences, by the run's searched
    /// query (`report::query_bioseq`).
    seen: &'a crate::report::query_bioseq::FoundShown,
    /// The archive's listing of the run's `-subject` records (`db_subject::archive_listed`), made
    /// once in `run_in_pool` before the search; each its own for a database.
    listing: &'a crate::report::db_subject::ArchiveListing,
    /// The queries whose Bioseqs the call's `-subject` archive writes in the places of the records
    /// that NCBI's scope finds as them (`SubjectFindRun::archive_found`, line RG-XT item X7-6c);
    /// none in an ordinary run and for a call that writes no batch.
    found: crate::report::archive::requests::FoundQueries<'a>,
}

/// Writes the reports of `query_records` (the queries of the batches searched), with
/// NCBI's epilog (`PrintEpilog`) when `epilog`; `x_pool` as `write_reports`'.
#[allow(clippy::too_many_arguments)]
fn write_batch_reports(
    args: &BlastnArgs,
    query_records: x_query_stream::ReportQueries<'_>,
    subjects: ReportSubjects<'_>,
    ranges: &ReportRanges<'_>,
    outputs: &mut ReportOutputs<'_>,
    output_formats: &[BlastnOutputFormat],
    results: BatchResults<'_>,
    epilog: bool,
    x_pool: Option<&crate::utils::threading::SearchPool<'_>>,
) -> Result<()> {
    write_reports(
        args,
        query_records,
        subjects,
        ranges,
        outputs,
        output_formats,
        results,
        epilog,
        x_rpt_stream::Written::default(),
        x_pool,
    )
}

/// `write_batch_reports` with what earlier calls wrote (`written`: nothing, except for
/// LOSAT_X_RPTSTREAM's calls, `x_rpt_stream`).
///
/// EXPERIMENT (LOSAT_X_PAIRWISEPAR): `x_pool` is the search's pool, whose threads are idle between
/// the loop's searches; `None` keeps the serial writer.
#[allow(clippy::too_many_arguments)]
fn write_reports(
    args: &BlastnArgs,
    query_records: x_query_stream::ReportQueries<'_>,
    subjects: ReportSubjects<'_>,
    ranges: &ReportRanges<'_>,
    outputs: &mut ReportOutputs<'_>,
    output_formats: &[BlastnOutputFormat],
    results: BatchResults<'_>,
    epilog: bool,
    written: x_rpt_stream::Written<'_>,
    x_pool: Option<&crate::utils::threading::SearchPool<'_>>,
) -> Result<()> {
    // Diagnostic (LOSAT_TIMING): the report for the common line (utils/xtiming.rs); the time of
    // every call adds up. With streaming (`x_rpt_stream`) the calls come between the query
    // batches, while other batches are searched: that part is inside `search` too. No NCBI
    // counterpart.
    let t_output = crate::utils::xtiming::clock();
    let result = write_reports_untimed(
        args,
        query_records,
        subjects,
        ranges,
        outputs,
        output_formats,
        results,
        epilog,
        written,
        x_pool,
    );
    crate::utils::xtiming::add(crate::utils::xtiming::Phase::Output, t_output);
    result
}

#[allow(clippy::too_many_arguments)]
fn write_reports_untimed(
    args: &BlastnArgs,
    queries: x_query_stream::ReportQueries<'_>,
    subjects: ReportSubjects<'_>,
    ranges: &ReportRanges<'_>,
    outputs: &mut ReportOutputs<'_>,
    output_formats: &[BlastnOutputFormat],
    results: BatchResults<'_>,
    epilog: bool,
    mut written: x_rpt_stream::Written<'_>,
    x_pool: Option<&crate::utils::threading::SearchPool<'_>>,
) -> Result<()> {
    let query_records = queries.searched;
    let megablast = args.structured_megablast_reference();
    let config = configure_task(args);
    let mut hit_lists = results.hit_lists;
    // `-subject`'s lists are finished before anything reads them (`finish_record_hit_lists`).
    if matches!(subjects.source, SubjectSource::Prepared(_)) {
        finish_record_hit_lists(&mut hit_lists, results.lengths, args);
    }
    // The SAM documents (outfmt 17), one per SAM format: the stream's, which only its last call
    // writes (the stream acts for one format), else documents of this call's own, which it
    // writes at its end (the off path's single call, and the calls that write the document of
    // the batches before an NCBI error).
    let mut own_sams: Vec<Option<crate::report::sam::SamDocument>> = Vec::new();
    let mut sam_targets: Vec<Option<SamTarget<'_>>> = Vec::new();
    // No SAM format: no target is made (the vectors stay empty and are never indexed).
    let has_sam = output_formats
        .iter()
        .any(|format| format.sam_spec().is_some());
    match written.sam.take() {
        Some(document) => sam_targets.push(Some(SamTarget {
            document,
            finish: epilog,
        })),
        None if !has_sam => {}
        None => {
            own_sams.extend(output_formats.iter().map(|format| {
                format
                    .sam_spec()
                    .map(|spec| x_rpt_stream::sam_document(args, spec))
            }));
            // `Written::sam_unwritten`: the documents take the records and are not written.
            sam_targets.extend(own_sams.iter_mut().map(|document| {
                document.as_mut().map(|document| SamTarget {
                    document,
                    finish: !written.sam_unwritten,
                })
            }));
        }
    }
    // A database: the reported sequences, named by rank from here on, with their stored
    // titles, and their stored data where a report shows letters (outfmt 0, the hit records,
    // BLAST XML, the XML2 and JSON formats and the tabular fields of the alignment rows, such
    // as `sseq`; `database::reported_subjects`).
    let reported = match subjects.source {
        SubjectSource::Prepared(_) => None,
        SubjectSource::Database(database) => {
            let letters = outputs.hits.is_some()
                || output_formats.iter().any(|format| format.is_pairwise())
                || output_formats
                    .iter()
                    .any(|format| format.is_structured_xml())
                || output_formats
                    .iter()
                    .filter_map(|format| format.tabular_spec())
                    .any(|spec| spec.needs().rows);
            // `results.batches`: the batches of this call, or one, whose prefetch decides the
            // subjects that only the prefetch reads.
            Some(database::reported_subjects(
                database,
                subjects.titles,
                &mut hit_lists,
                letters,
                (
                    subjects.parsed,
                    database::loads_format(output_formats),
                    &found_writers(output_formats, false),
                ),
                (
                    database::after_throw(
                        output_formats,
                        outputs.other_outfmts,
                        args.html_links.is_some(),
                    ),
                    database::pairwise_reading(
                        output_formats,
                        args.formatting.report_sort(),
                        args.report_counts,
                    ),
                ),
                &ranges.queries.placements,
                results.batches,
                written.queries,
                !args.ungapped,
                subjects.seen.numbered_from(written.queries),
                x_pool,
            )?)
        }
    };
    // The library's records name a database's sequences through this event.
    if let (Some(reported), SubjectSource::Database(database), true, Some(observer)) = (
        &reported,
        subjects.source,
        outputs.hits.is_some(),
        outputs.observer.as_deref_mut(),
    ) {
        observer.database_subjects(
            reported.library_subjects(database)?,
            database.db.is_restricted(),
        );
    }
    let database_subject_ids = match (&reported, subjects.source) {
        (Some(reported), SubjectSource::Database(database))
            if output_formats.iter().any(|format| format.is_tabular()) =>
        {
            Some(
                reported.tabular_subject_ids(
                    database,
                    output_formats
                        .iter()
                        .any(|format| format.tabular_reads_subject()),
                )?,
            )
        }
        _ => None,
    };
    let subject_letters = match (&reported, subjects.source) {
        (Some(reported), _) => SubjectLetters::new(&reported.records, reported.stores.as_deref())
            .with_held(&reported.held),
        (None, SubjectSource::Prepared(prepared)) => prepared.letters(),
        (None, SubjectSource::Database(_)) => SubjectLetters::new(&[], None),
    };
    // The archive's `LCaseMask` holds the DUST intervals of every query, valid or not, whether
    // or not its batch was searched; with `-window_masker_db` those of WindowMasker (empty for a
    // query of a batch whose masks failed: its batch writes no archive).
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/objmgr_query_data.cpp:456-459
    // (`ExtractUserSpecifiedMasks`, which the archive's request reads, remote_blast.cpp:1358-1359:
    // the query vector's masks after `x_CalculateMasks`, both frames of every interval.)
    // EXPERIMENT (LOSAT_X_ARCHDUST): the masks that the search made (`BatchResults::query_masks`)
    // where they give the archive the same `LCaseMask` (`archive::search_masks_serve`), and DUST
    // made again here only for the other queries (`archive::dust_again`); with `=0` (the previous
    // code, below) DUST is made again for every query.
    let writes_archive = output_formats.contains(&BlastnOutputFormat::Archive);
    let x_search_masks = writes_archive && x_archive_dust();
    let x_dust_again = if x_search_masks {
        let serial = crate::utils::threading::SearchPool::x_serial();
        let again = archive::dust_again(
            args,
            query_records,
            &ranges.queries.placements,
            x_pool.unwrap_or(&serial),
        );
        super::super::coordination::x_archive_dust_count(query_records.len(), again.len());
        again
    } else {
        Vec::new()
    };
    let archive_dust = if writes_archive && !x_search_masks {
        match &args.window_masker {
            Some(window_masker) => {
                let minus = QueryStrand::from_option(&args.strand) == QueryStrand::Minus;
                query_records
                    .iter()
                    .map(|record| window_masker.masks(record.seq(), minus).unwrap_or_default())
                    .collect()
            }
            None => {
                let serial = crate::utils::threading::SearchPool::x_serial();
                super::super::coordination::apply_dust_masking(
                    args,
                    query_records,
                    x_pool.unwrap_or(&serial),
                )
            }
        }
    } else {
        Vec::new()
    };
    let records_parsed = if args.parse_deflines && reported.is_none() {
        crate::report::db_subject::parsed_records(
            subject_letters
                .records()
                .iter()
                .map(|record| (record.believed(), record.title.as_slice())),
            args.show_gis,
        )
    } else {
        Vec::new()
    };
    // LOSAT's refusals of these records in outfmt 0 to 4, and those of the records that NCBI's
    // scope takes for one where it looks them up one by one (`db_subject::refuse_weak_batches`),
    // each such format's (`FormatRefusal`): of each query batch of this call whose prefetch is
    // off (`database::batches_prefetch`, the batches `results.batches`), of the records with hits
    // in that batch, against those of the run's earlier batches (a stream's earlier calls',
    // `Written::record_hits`). A stream's batch is refused before its reports, after those of the
    // batches before (`x_rpt_stream`), as the stream's other refusals.
    if !records_parsed.is_empty() {
        let believed: Vec<_> = subject_letters
            .records()
            .iter()
            .map(|record| record.believed())
            .collect();
        let batches_of = |format| {
            database::batches_prefetch(
                format,
                (&hit_lists, None),
                (written.queries, Default::default()),
                results.batches,
                !args.ungapped,
            )
        };
        let prefetch = batches_of(database::prefetch_format(output_formats));
        // Each format's batches as its own command line's run prefetches them, a later format's
        // where it answers otherwise than the first (`common::database::FormatBatches`; review 3 of the
        // s7dl merge, S1: an archive after outfmt 6).
        let format_batches = crate::algorithm::common::database::FormatBatches::of(
            &output_formats
                .iter()
                .map(|format| format.prefetch_format())
                .collect::<Vec<_>>(),
            prefetch.limit(),
            batches_of,
        );
        // The subjects of the batch's Seq-aligns in the reports' order (the lists are final,
        // `finish_record_hit_lists`), as the batches' prefetch counts them
        // (`database::seq_align_lists`).
        let batch_records = |batch: std::ops::Range<usize>| {
            database::seq_align_lists(&hit_lists[batch])
                .flat_map(|hsp_list| hsp_list.hsps.iter().map(|hsp| hsp.s_idx as usize))
        };
        let mut own_hits = crate::report::db_subject::RecordHits::default();
        let earlier = written.record_hits.take().unwrap_or(&mut own_hits);
        for (index, (format, output_format)) in
            outputs.formats.iter_mut().zip(output_formats).enumerate()
        {
            if output_format.is_pairwise() {
                format
                    .refusal
                    .check(crate::report::db_subject::check_pairwise_records(
                        &records_parsed,
                        false,
                        args.app().name(),
                    ))?;
            }
            if let Some(lookups) = crate::report::db_subject::RecordLookups::of(
                format.report_format(),
                output_format.tabular_spec(),
                crate::blastinput::app::Program::Blastn,
            ) {
                // A batch's reads in its reports' order (`SeqAlignReads::of_batch`): a pairwise
                // report that sorts its hits, in the sorted order of the model of the `-db`
                // reports' loads (`database::pairwise_read_order`), the others in the
                // Seq-aligns' (`batch_records`).
                let reading = database::pairwise_reading(
                    std::slice::from_ref(output_format),
                    args.formatting.report_sort(),
                    args.report_counts,
                );
                format
                    .refusal
                    .check(crate::report::db_subject::refuse_weak_batches(
                        &believed,
                        lookups,
                        subjects.listing,
                        &mut *earlier,
                        format_batches
                            .format(index, &prefetch)
                            .report_batches()
                            .map(|(batch, one_by_one)| {
                                (
                                    one_by_one,
                                    crate::report::db_subject::SeqAlignReads::of_batch(
                                        reading,
                                        one_by_one,
                                        batch.clone(),
                                        batch_records(batch),
                                        |query, reading| {
                                            Ok(database::pairwise_read_order(
                                                std::slice::from_ref(&hit_lists[query]),
                                                // The placements of the call's
                                                // queries, as the writer's (its own
                                                // batch's where the stream writes it).
                                                |_| ranges.queries.placements.offset(query),
                                                args.ungapped,
                                                reading,
                                                |subject| {
                                                    records_parsed
                                                        .get(subject as usize)
                                                        .and_then(Option::as_deref)
                                                },
                                            ))
                                        },
                                    ),
                                )
                            }),
                        args.app().name(),
                    ))?;
            }
        }
        earlier.add(batch_records(0..hit_lists.len()));
    }
    // The texts of the reads, made before the hit lists named the subjects by rank
    // (`database::reported_subjects`), by rank as the writers name them.
    let query_reads = match &reported {
        Some(reported) => {
            crate::report::query_warnings::reads_by_rank(results.reads, &reported.ordinals)
        }
        None => results.reads.to_vec(),
    };
    // The kept repeat hits are those of the reported queries, one for each (the archive reads
    // them by query index and would take a missing one for a query without hits).
    debug_assert!(
        results.repeat_hits.is_empty() || results.repeat_hits.len() == query_records.len(),
        "repeat hits for {} of {} queries",
        results.repeat_hits.len(),
        query_records.len()
    );
    // A subject set's subjects are all loaded (`database_loads`).
    let every_loaded = crate::report::db_subject::HitLoads::default();
    let report_inputs = BlastnReportInputs {
        pairwise_subject_title: &subjects.shown.pairwise_name,
        query_reads: &query_reads,
        queries: query_records,
        subject_kept: crate::report::serial::seqalign::subject_remap_kept_pairs(
            query_records,
            ranges.subjects.records.unwrap_or_default(),
            ranges.subjects.placements,
        ),
        query_records: crate::algorithm::blastn::pairwise::QueryRecords::new(
            query_records,
            ranges.queries,
            queries.input,
            queries.first,
        ),
        subjects: subject_letters,
        ranges,
        subject_listing: subjects.listing,
        found: subjects.found,
        query_masks: results.query_masks,
        archive_dust: if x_search_masks {
            archive::DustMasks {
                masks: results.query_masks,
                again: &x_dust_again,
            }
        } else {
            archive::DustMasks {
                masks: &archive_dust,
                again: &[],
            }
        },
        // With `-filtering_db` the query vector's masks of a query with repeat hits are its masks
        // combined with the hits (`repeat_filter::RepeatFilter::add_masks`): those that the
        // batch's set-up found.
        archive_repeats: results.repeat_hits,
        lcase_masking: args.lcase_masking,
        database_mask: args.db_mask_resolved.as_ref().map(|mask| mask.id),
        query_eff_searchsp: results.query_eff_searchsp,
        first_context: QueryStrand::from_option(&args.strand).first_context(),
        megablast,
        indexed_megablast: args.megablast_index_loaded.is_some(),
        matrix_only: config.matrix_only,
        reward: config.reward,
        penalty: config.penalty,
        gap_open: config.gap_open,
        gap_extend: config.gap_extend,
        // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2272
        zero_gap_extension_formula: matches!(args.task.as_str(), "megablast" | "blastn"),
        window_size: config.window_size,
        ungapped: args.ungapped,
        context_karlin: results.context_karlin,
        num_descriptions: args.report_counts.num_descriptions,
        num_alignments: args.report_counts.num_alignments,
        formatting: args.formatting,
        db_num_seqs: subjects.shown.num_seqs,
        db_len_total: subjects.shown.total_letters,
        database: subjects.shown.database.as_ref(),
        database_subject_ids: database_subject_ids.as_deref(),
        database_ordinals: reported
            .as_ref()
            .map(|reported| reported.ordinals.as_slice()),
        database_reader: match subjects.source {
            SubjectSource::Database(database) => Some(database),
            SubjectSource::Prepared(_) => None,
        },
        database_parsed: reported
            .as_ref()
            .map_or(records_parsed.as_slice(), |reported| {
                reported.parsed.as_slice()
            }),
        database_sources: reported
            .as_ref()
            .map_or(&[][..], |reported| reported.sources.as_slice()),
        database_loads: reported
            .as_ref()
            .map_or(&every_loaded, |reported| &reported.loads),
        database_seen: subjects.seen.numbered_from(written.queries),
        epilog,
        stops: !epilog && !written.continues,
        show_gis: args.show_gis,
        html: args.html_links.clone(),
        is_html: args.html,
        queries_before: written.queries,
        subject_cache: written.subjects,
        xml_carry: written.xml,
        x_pairwise_pool: x_pool.and_then(crate::report::x_pairwise_par::pool),
        x_tab_pool: x_pool.and_then(crate::algorithm::blastn::x_tab_par::pool),
        out: args.out.as_deref(),
        expect: super::super::coordination::determine_evalue(args),
        dust: args.dust.params().map(|(level, window, linker)| {
            (level as i32, window as u32 as i32, linker as u32 as i32)
        }),
        repeat_filter: args.filtering_db.as_deref(),
        window_masker: args
            .window_masker
            .as_deref()
            .map(super::super::window_masker::WindowMasker::filter_option),
        soft_masking: args.soft_masking(),
        eff_db_length: if args.db_length() > 0 {
            args.db_length()
        } else {
            subjects.shown.total_letters
        },
        archive: args.archive.as_ref(),
        batch_spans: results.batches,
        query_scopes: results
            .query_scopes
            .map(|scopes| scopes.numbered_from(written.queries)),
        both_strands: args.strand == "both",
        minus_strand: QueryStrand::from_option(&args.strand) == QueryStrand::Minus,
        tabular_taxdb_found: subjects.shown.tabular_taxdb_found,
        app: subjects.shown.app,
        subject_taxdb: args.subject_taxdb.as_ref(),
    };
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:482-496
    // The query ID of the tabular formats is the title's first word, or the local ID
    // (`FastaRecord::shown_id`).
    let query_ids: Vec<&[u8]> = query_records.iter().map(FastaRecord::shown_id).collect();
    let query_titles: Vec<Cow<'_, [u8]>> =
        query_records.iter().map(FastaRecord::query_line).collect();
    // `User specified sequence set (Input: PATH)` for a subject set, the `-db` value for a
    // database (`ShownSubjects`).
    let subject_title = &subjects.shown.name;
    post_process_hits_and_write(
        hit_lists,
        results.lengths,
        outputs,
        args.verbose,
        &query_ids,
        output_formats,
        &query_titles,
        subject_title,
        None,
        &report_inputs,
        results.unsearched,
        results.warnings,
        sam_targets,
    )
}

/// The outputs that a query batch's search writes to: the prologs that come with the first
/// report (outfmt 15 and 16's, `prolog_with_report`) before an error of the first batch, and
/// nothing otherwise.
/// `run_in_pool` gives them to the batches it searches (a split batch to its query chunks).
type BatchOutputs<'o, 'r> = Option<(&'o mut ReportOutputs<'r>, &'o [BlastnOutputFormat])>;

/// Why a search of the first query batch has its outputs (`BatchOutputs`).
const FIRST_BATCH_OUTPUTS: &str =
    "run_in_pool searches the first query batch itself, with the outputs";

/// `outputs` again, for one call.
fn reborrow_outputs<'o, 'r>(outputs: &'o mut BatchOutputs<'_, 'r>) -> BatchOutputs<'o, 'r> {
    outputs
        .as_mut()
        .map(|(outputs, formats)| (&mut **outputs, &**formats))
}

/// The length adjustment and the effective search space of a valid query context of `query_len`
/// letters against a database of `db_len` letters in `db_num_seqs` sequences
/// (`BLAST_CalcEffLengths`), with the context's gapped Karlin-Altschul block. The search space
/// is the context's `eff_searchsp` when no `-searchsp` replaces it. The reports compute the
/// length adjustment again, which the search does not keep. An overflow of the space is LOSAT's
/// refusal in the name `program` (the running application's, `BlastnArgs::app`).
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_setup.c:821-846
fn context_lengths(
    query_len: i64,
    db_len: i64,
    db_num_seqs: i32,
    gapped: &KarlinParams,
    program: &str,
) -> Result<(i64, i64)> {
    let lengths =
        crate::stats::setup::calc_eff_lengths(query_len, db_len, db_num_seqs, gapped, 0, program)?;
    Ok((i64::from(lengths.length_adjustment), lengths.eff_searchsp))
}

/// LOSAT's rejection of an error of the masks of `-window_masker_db` or `-window_masker_taxid`
/// that the batch loop does not report as NCBI does (`window_masker::rejection`).
fn window_masker_rejection(
    args: &BlastnArgs,
    error: &crate::utils::winmask::WinMaskError,
) -> anyhow::Error {
    super::super::window_masker::rejection(
        args.window_masker
            .as_deref()
            .map_or(b"".as_slice(), |masker| masker.name.as_slice()),
        error,
        args.app().name(),
    )
}

/// The masks of a query batch with `-filtering_db` (`coordination::query_masks`: DUST's, the
/// lower case and the hits of `filter`'s repeat search of the `searched` letters), and with
/// `-query_loc` and `-lcase_masking` (`ranged`: each query's record and the start of its
/// interval) the lower case next to the intervals that they join (`repeat_filter::MasksOutside`),
/// and the repeat hits of each query (`RepeatFilter::add_masks`), which the batch's BLAST archive
/// reads (`BatchResults::repeat_hits`).
/// NCBI makes them in the set-up of the batch's queries: an error of the repeat search that it
/// reports fails each query of the batch (`Ok(Err(..))`, `repeat_filter::batch_error`).
#[allow(clippy::type_complexity)]
fn repeat_batch_masks(
    args: &BlastnArgs,
    filter: &super::super::repeat_filter::RepeatFilter,
    searched: &[FastaRecord],
    ranged: Option<Vec<(&FastaRecord, usize)>>,
    pool: &crate::utils::threading::SearchPool<'_>,
) -> Result<
    std::result::Result<
        (
            Vec<Vec<MaskedInterval>>,
            Vec<MasksOutside>,
            Vec<Vec<(usize, usize)>>,
        ),
        crate::cli::NativeError,
    >,
> {
    let mut outside: Vec<MasksOutside> = ranged
        .unwrap_or_default()
        .iter()
        .zip(searched)
        .map(|(&(record, offset), part)| {
            MasksOutside::lower_case(record.seq(), offset, part.seq().len())
        })
        .collect();
    match super::super::coordination::query_masks(args, searched, &mut outside, pool) {
        Ok((masks, hits)) => Ok(Ok((masks, outside, hits))),
        Err(MaskError::Repeats(error)) => {
            match super::super::repeat_filter::batch_error(&error, searched.len()) {
                Some(failure) => Ok(Err(failure)),
                None => Err(super::super::repeat_filter::rejection(
                    filter,
                    error,
                    args.app().name(),
                )),
            }
        }
        Err(error) => Err(mask_rejection(args, error)),
    }
}

/// LOSAT's rejection of an error of the masks (`coordination::MaskError`) that the batch loop does
/// not report as NCBI does: WindowMasker's (`window_masker_rejection`) and the repeat search's
/// (`repeat_filter::rejection`).
fn mask_rejection(args: &BlastnArgs, error: MaskError) -> anyhow::Error {
    match error {
        MaskError::WindowMasker(error) => window_masker_rejection(args, &error),
        MaskError::Repeats(error) => match args.repeat_filter.as_deref() {
            Some(filter) => {
                super::super::repeat_filter::rejection(filter, error, args.app().name())
            }
            None => anyhow::anyhow!("a repeat search without -filtering_db"),
        },
    }
}

/// `blastinput::app::check_diag_table_window` for a query batch (DI-6, `-window_size`), before
/// `search_query_batch`, whose code a check inside would change (its inlining; the default
/// search's code must stay the same). The concatenated length is that of the batch's contexts
/// (`search_query_batch`): each searched strand of a query with letters takes its letters and
/// a sentinel, and the searched block leaves out the last sentinel.
#[inline(never)]
fn check_batch_window(args: &BlastnArgs, records: &[FastaRecord]) -> Result<()> {
    let window = super::super::coordination::determine_window_size(args);
    let (plus_on, minus_on) = QueryStrand::from_option(&args.strand).searched();
    let strands = usize::from(plus_on) + usize::from(minus_on);
    let rooms: usize = records
        .iter()
        .map(|record| record.sequence.len())
        .filter(|&length| length > 0)
        .map(|length| strands * (length + 1))
        .sum();
    crate::blastinput::app::check_diag_table_window(
        i32::try_from(rooms.saturating_sub(1)).unwrap_or(i32::MAX),
        window,
        args.app().name(),
    )
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/seqsrc_seqdb.cpp:318-321 (cited at
// `SubjectScratch::db_masks`)
/// The ranges of database sequence `s_idx` (length `s_len_full`) of a search with `-db_soft_mask`
/// or `-db_hard_mask` (the masking `mask`): the complement of its stored masks, read with the masks
/// of its block (`BlastnDatabase::seq_ranges_into`) into the worker's buffer, as its soft ranges
/// (`-db_soft_mask`), or as its hard ranges in the worker's `db_hard_split`
/// (`HardSplitState::start`) with no soft ranges (`-db_hard_mask`, blast_engine.c:162-176: NCBI's
/// are the full range, which only its "no chunking" branch reads and LOSAT's hard chunks never do,
/// `next_hard_chunk`); the caller gives the soft ranges' buffer back after the sequence's chunks
/// and ends the hard ones (`HardSplitState::end`). A read error goes to `error_cell` at the
/// sequence's ordinal id and offset 0 (`prelim_subject::record_first_error`: the first, which the
/// batch returns after the preliminary stage), and `None` ends the sequence's search. A sequence
/// after the one at which the check before the search stopped (`ResolvedMask::unread`) is not
/// searched, as its masks were not checked: the cell gets the read error of that one's masks at its
/// ordinal id, so the run ends as NCBI's, which reads the masks in the order of the ids. Out of
/// line and cold: the per-sequence path of a search without the options only tests them.
#[cold]
#[inline(never)]
fn read_db_seq_ranges(
    database: &database::BlastnDatabase,
    mask: &crate::blastinput::db_mask::ResolvedMask,
    block: Option<&database::StageBlock<'_>>,
    s_idx: usize,
    s_len_full: usize,
    subject_scratch: &mut SubjectScratch,
    error_cell: &prelim_subject::ErrorCell,
) -> Option<Vec<(i32, i32)>> {
    if let Some(&unread) = mask.unread.get().filter(|&&unread| s_idx as u32 > unread) {
        let (at, error) = match database.sequence_masks(
            unread,
            mask.id,
            &mut subject_scratch.db_masks,
            crate::algorithm::common::database::search_read_error_of,
        ) {
            Err(error) => (unread, error),
            // Its length did not read (its own search reports that first), or the file changed.
            Ok(_) => (
                s_idx as u32,
                anyhow::anyhow!(
                    "LOSAT did not search the database sequence of ordinal id {s_idx}: the masks \
                     or the length of the one of ordinal id {unread} could not be read before the \
                     search"
                ),
            ),
        };
        prelim_subject::record_first_error(error_cell, (at, 0), error);
        return None;
    }
    let hard = mask.is_hard();
    let mut ranges = std::mem::take(if hard {
        &mut subject_scratch.db_hard_split.ranges
    } else {
        &mut subject_scratch.db_soft_ranges
    });
    let read = match block {
        Some(block) => database.seq_ranges_into(
            block.range,
            s_idx as u32,
            mask.id,
            mask.kind,
            s_len_full,
            &mut subject_scratch.db_masks,
            &mut ranges,
        ),
        None => Err(anyhow::anyhow!(
            "LOSAT internal error: database sequence {s_idx} was searched without its block"
        )),
    };
    if let Err(error) = read {
        prelim_subject::record_first_error(error_cell, (s_idx as u32, 0), error);
        if hard {
            ranges.clear();
            subject_scratch.db_hard_split.ranges = ranges;
        } else {
            subject_scratch.db_soft_ranges = ranges;
        }
        return None;
    }
    if !hard {
        return Some(ranges);
    }
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:162-164
    // Every hard chunk carries its range inline, so the full range is not written.
    let mut none = std::mem::take(&mut subject_scratch.db_soft_ranges);
    none.clear();
    subject_scratch
        .db_hard_split
        .start(s_len_full, ranges, true);
    Some(none)
}

/// Appends the chunk's `-window_masker_taxid` registry load posts (`WindowMasker::load_posts`),
/// restricts the batch's masks to the query parts of one chunk (`chunk_parts`, each mapped to its
/// index in `query_masks`, `query_offsets`, `lower_case_before` and `masks_outside`), computes
/// `parts_outside` for `-filtering_db`, and delegates to `chunk_query_masks`. Shared by
/// `search_query_chunks` and `refused_batch_setup_error` so both paths apply identical chunk
/// registry loads and masking.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_objmgr_tools.cpp:216-224
/// NCBI reference (598d8ae6): c++/src/algo/blast/api/winmask_filter.cpp:411-422
/// NCBI reference (598d8ae6): c++/src/algo/blast/api/split_query_cxx.cpp:876-880
/// NCBI reference (598d8ae6): c++/src/algo/blast/api/dust_filter.cpp:171-180
/// NCBI reference (598d8ae6): c++/src/algo/blast/api/repeats_filter_cxx.cpp:236-306
#[allow(clippy::too_many_arguments)]
fn chunk_part_masks<'a>(
    args: &BlastnArgs,
    parts: &[FastaRecord],
    chunk_parts: impl IntoIterator<Item = (&'a ChunkQuery, usize)>,
    query_masks: &[Vec<MaskedInterval>],
    query_offsets: &[usize],
    lower_case_before: &[bool],
    masks_outside: &[MasksOutside],
    parallel_pool: &crate::utils::threading::SearchPool<'_>,
    posts: &mut Posts,
) -> Result<Vec<Vec<MaskedInterval>>> {
    // The chunk's query source loads the registry of `-window_masker_taxid` before it
    // makes the masks (`WindowMasker::load_posts`): after the posts of the batch's set-up and
    // of the chunks before, and before every error of the chunk's search.
    if let Some(window_masker) = &args.window_masker {
        posts.append(window_masker.load_posts(false));
    }
    if parts.is_empty() {
        return Ok(Vec::new());
    }
    let mut restricted: Vec<Vec<MaskedInterval>> = Vec::with_capacity(parts.len());
    // With `-filtering_db` the masks that the chunk keeps before a part's letters join the part's
    // masks when it combines the part's repeat hits with them (`query_split::masked_before_part`).
    let mut parts_outside: Vec<MasksOutside> = if args.repeat_filter.is_some() {
        Vec::with_capacity(parts.len())
    } else {
        Vec::new()
    };
    for (part, slot) in chunk_parts {
        // A query whose letter before its `-query_loc` interval is masked in the batch's masks
        // restricts that letter too: a lower-case letter (`lower_case_before`), or with
        // `-filtering_db` one that the batch's repeat masks joined (`masks_outside`, bit 0).
        let (masks, offset) = (&query_masks[slot], query_offsets[slot]);
        let letter_before = lower_case_before.get(slot) == Some(&true)
            || masks_outside
                .get(slot)
                .is_some_and(|outside| outside.before & 1 != 0);
        restricted.push(if letter_before {
            restrict_masks_with_letter_before(masks, part, offset)
        } else {
            restrict_masks(masks, part, offset)
        });
        if args.repeat_filter.is_some() {
            let before = masks_outside.get(slot).map_or(0, |outside| outside.before);
            parts_outside.push(MasksOutside::before_part(masked_before_part(
                masks, before, part, offset,
            )));
        }
    }
    chunk_query_masks(args, parts, restricted, &mut parts_outside, parallel_pool)
        .map_err(|error| mask_rejection(args, error))
}

/// NCBI's error of the set-up of the records of a refused batch that are first in their scope
/// (`first_in_scope`, of the batch's searched records `batch`, numbered from `start` in the run),
/// which ends before the search (`setup_only`), or `None` where the set-up succeeds, no chosen
/// record has a valid context, or a split batch stops at an empty chunk (`CQuerySplitter::Split`):
/// the refusal then comes (`query_batch::refused_batch_error`; line WQA D10 round 5, 2026-11-20).
/// `subject_metadata`: the run's numbers of the subjects (`search_query_batch`).
#[allow(clippy::too_many_arguments)]
fn refused_batch_setup_error(
    args: &BlastnArgs,
    batch: &[FastaRecord],
    first_in_scope: impl Iterator<Item = usize>,
    start: usize,
    query_offsets: &[usize],
    window_masker_masks: Option<&[Vec<MaskedInterval>]>,
    lower_case_before: &[bool],
    masks_outside: &[MasksOutside],
    subjects: SubjectSource<'_>,
    subject_metadata: &SubjectMetadata,
    mut outputs: BatchOutputs<'_, '_>,
    parallel_pool: &crate::utils::threading::SearchPool<'_>,
    batching: QueryBatching,
    first_batch: bool,
    posts: &mut Posts,
    query_keep: &mut Vec<u8>,
) -> Option<anyhow::Error> {
    let chosen: Vec<usize> = first_in_scope.collect();
    let records: Vec<FastaRecord> = chosen
        .iter()
        .map(|&query| batch[query - start].clone())
        .collect();
    let offsets: Vec<usize> = chosen.iter().map(|&query| query_offsets[query]).collect();
    // Compute the batch's masks for the chosen records once so both the batch validity check and
    // (when split) each chunk's restricted masks share them (`window_masker_masks` holds
    // WindowMasker or `-filtering_db` masks; otherwise DUST and `-lcase_masking`).
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_setup_cxx.cpp:518-530
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/dust_filter.cpp:92-128
    let chosen_masks: Vec<Vec<MaskedInterval>> = match window_masker_masks {
        Some(masks) => chosen
            .iter()
            .map(|&query| masks[query - start].clone())
            .collect(),
        None => match query_masks(args, records.as_slice(), &mut [], parallel_pool) {
            Ok((masks, _)) => masks,
            Err(error) => return Some(mask_rejection(args, error)),
        },
    };
    let letter_before: Vec<bool> = if lower_case_before.is_empty() {
        Vec::new()
    } else {
        chosen
            .iter()
            .map(|&query| lower_case_before[query - start])
            .collect()
    };
    let outside: Vec<MasksOutside> = if masks_outside.is_empty() {
        Vec::new()
    } else {
        chosen
            .iter()
            .map(|&query| masks_outside[query - start])
            .collect()
    };
    let batch_lengths: Vec<usize> = batch.iter().map(|record| record.seq().len()).collect();
    let chunks = (!args.ungapped)
        .then(|| {
            split_query_batch(
                &batch_lengths,
                batching.split,
                QueryStrand::from_option(&args.strand),
            )
        })
        .flatten();
    let stage = BatchStage::Search {
        query_offsets: &offsets,
        query_masks: Some(&chosen_masks),
        lower_case_before: &letter_before,
        masks_outside: &outside,
        last: true,
        setup_only: if chunks.is_some() {
            SetupOnly::Split
        } else {
            SetupOnly::Whole
        },
        repeats: &[],
    };
    let queries = x_query_drop::BatchQueries::Shared(&records);
    let set_up = if args.ungapped {
        search_query_batch::<true>(
            args,
            queries,
            subjects,
            subject_metadata,
            reborrow_outputs(&mut outputs),
            parallel_pool,
            batching,
            first_batch,
            stage,
            posts,
            None,
            query_keep,
        )
    } else {
        search_query_batch::<false>(
            args,
            queries,
            subjects,
            subject_metadata,
            reborrow_outputs(&mut outputs),
            parallel_pool,
            batching,
            first_batch,
            stage,
            posts,
            None,
            query_keep,
        )
    };
    let any_valid_context = match set_up {
        Ok(_) => unreachable!("setup_only always ends with SetUpOnly or an error"),
        Err(error) => match error.downcast::<SetUpOnly>() {
            Ok(SetUpOnly(valid)) => valid,
            Err(error) => return Some(crate::blastinput::app::ErrorAfterBatchReports::held(error)),
        },
    };
    let chunks = chunks?;
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/prelim_stage.cpp:232-236
    // Enter the chunk loop only when the chosen records have a valid context, matching the normal
    // split path (`search_query_batch_inner`).
    if !any_valid_context {
        return None;
    }
    let read_fails = context_statistics::split_read_fails(subjects);
    let setup_checks = context_statistics::gap_align_setup_checks(args, subjects, false);
    let steps = SplitBatchSteps::new(
        args.app().name(),
        &chunks,
        batching.split,
        read_fails,
        setup_checks,
        &after_batch_reports,
    )
    .ok()?;
    let mut steps = steps.without_resplit_stop();
    let mut chosen_slot: Vec<Option<usize>> = vec![None; batch.len()];
    for (slot, &query) in chosen.iter().enumerate() {
        chosen_slot[query - start] = Some(slot);
    }
    for chunk in &chunks {
        let mut parts: Vec<FastaRecord> = Vec::new();
        let mut chunk_parts: Vec<(&ChunkQuery, usize)> = Vec::new();
        for part in &chunk.queries {
            if let Some(slot) = chosen_slot[part.query] {
                parts.push(batch[part.query].cut(part.from, part.to));
                chunk_parts.push((part, slot));
            }
        }
        let part_masks = match chunk_part_masks(
            args,
            &parts,
            chunk_parts,
            &chosen_masks,
            &offsets,
            &letter_before,
            &outside,
            parallel_pool,
            posts,
        ) {
            Ok(masks) => masks,
            Err(error) => return Some(error),
        };
        let zero_spaces = vec![0i64; 2 * parts.len()];
        let set_up = search_query_batch_inner::<false>(
            args,
            x_query_drop::BatchQueries::Shared(&parts),
            subjects,
            subject_metadata,
            reborrow_outputs(&mut outputs),
            parallel_pool,
            batching,
            first_batch,
            BatchStage::ChunkPrelim {
                query_masks: &part_masks,
                batch_eff_searchsp: &zero_spaces,
                x_last: true,
                setup_only: true,
            },
            posts,
            None,
            query_keep,
            Some((chunk, &mut steps)),
        );
        if let Err(error) = set_up {
            match error.downcast::<SetUpOnly>() {
                Ok(SetUpOnly(true)) => return None,
                Ok(SetUpOnly(false)) => continue,
                Err(error) => {
                    return Some(crate::blastinput::app::ErrorAfterBatchReports::held(error));
                }
            }
        }
    }
    None
}

/// Applies `SplitBatchSteps` (`before_read` and `before_search`) to one BLASTN query chunk after
/// its Karlin-Altschul validity is known, matching NCBI's preliminary-stage order: OID 0 read
/// (`ReadFails::Setup`) before chunk validity, skipping invalid chunks, batch setup checks once at
/// the first valid chunk, sequence-file read (`ReadFails::Search`), and D13 negative-pair gaps
/// with subjects in hand. Out of line and cold so non-split searches execute no chunk logic.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/api/prelim_stage.cpp:233-290
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_setup.c:925-993
#[cold]
#[inline(never)]
#[allow(clippy::too_many_arguments)]
fn run_chunk_split_steps(
    chunk: &QueryChunk,
    steps: &mut SplitBatchSteps<'_>,
    any_valid_context: bool,
    setup_only: bool,
    subjects: SubjectSource<'_>,
    first_batch: bool,
    outputs: BatchOutputs<'_, '_>,
    intro: BlastnIntro,
    shown: &ShownSubjects,
) -> Result<bool> {
    match steps.before_read(chunk, any_valid_context) {
        Ok(ChunkStep::Skip) => {
            if setup_only {
                return Err(SetUpOnly(false).into());
            }
            Ok(false)
        }
        Ok(ChunkStep::End) => {
            // The search's first read of a sequence fails after its request of OIDs; the
            // setup's read of OID 0's length before it.
            if context_statistics::split_read_fails(subjects) == Some(ReadFails::Search) {
                request_search_oids(subjects);
            }
            let error = context_statistics::split_read_error(subjects)
                .expect("ChunkStep::End is returned only when a database read fails");
            Err(database_search_error(
                error,
                first_batch,
                outputs,
                intro,
                shown,
            ))
        }
        Ok(ChunkStep::Read) => {
            if setup_only {
                return Err(SetUpOnly(true).into());
            }
            request_search_oids(subjects);
            steps.before_search(subjects.num_subjects() > 0)?;
            Ok(true)
        }
        Err(error) => Err(context_statistics::setup_failure(
            error,
            first_batch,
            setup_only,
            outputs,
            intro,
            shown,
        )),
    }
}

/// Searches one query batch against the subjects, with the query block, lookup table and
/// diagonal table of the batch, as NCBI's `CLocalBlast` does for each batch that
/// `run_in_pool` reads. `x_keep`: the batch loop's keep of LOSAT_X_MBLUTKEEP, which the batch's
/// megablast table is built on and goes back to (`lookup::x_mb_lut_keep`). `posts`: what NCBI has
/// posted for the batch so far (the batch loop's warnings before its first query), to which the
/// search adds what NCBI posts while it searches it (the masks of a split batch's chunks,
/// `search_query_chunks`), also when the search then fails. `subject_metadata`: the subjects'
/// numbers (`SubjectSource::metadata`), which `run_in_pool` reads once for the run and hands to
/// every batch and chunk as the plain value that the batch's sequence data takes
/// (`prepare_sequence_data`).
#[allow(clippy::too_many_arguments)]
fn search_query_batch<const UNGAPPED: bool>(
    args: &BlastnArgs,
    query_records: x_query_drop::BatchQueries<'_>,
    subjects: SubjectSource<'_>,
    subject_metadata: &SubjectMetadata,
    outputs: BatchOutputs<'_, '_>,
    parallel_pool: &crate::utils::threading::SearchPool<'_>,
    batching: QueryBatching,
    first_batch: bool,
    stage: BatchStage<'_>,
    posts: &mut Posts,
    x_keep: Option<&Arc<x_mb_lut_keep::Keep>>,
    query_keep: &mut Vec<u8>,
) -> Result<QueryBatch> {
    search_query_batch_inner::<UNGAPPED>(
        args,
        query_records,
        subjects,
        subject_metadata,
        outputs,
        parallel_pool,
        batching,
        first_batch,
        stage,
        posts,
        x_keep,
        query_keep,
        None,
    )
}

#[allow(clippy::too_many_arguments)]
fn search_query_batch_inner<const UNGAPPED: bool>(
    args: &BlastnArgs,
    mut query_records: x_query_drop::BatchQueries<'_>,
    subjects: SubjectSource<'_>,
    subject_metadata: &SubjectMetadata,
    mut outputs: BatchOutputs<'_, '_>,
    parallel_pool: &crate::utils::threading::SearchPool<'_>,
    batching: QueryBatching,
    first_batch: bool,
    stage: BatchStage<'_>,
    posts: &mut Posts,
    x_keep: Option<&Arc<x_mb_lut_keep::Keep>>,
    query_keep: &mut Vec<u8>,
    split_steps: Option<(&QueryChunk, &mut SplitBatchSteps<'_>)>,
) -> Result<QueryBatch> {
    // NCBI reference (598d8ae6): c++/include/algo/blast/blastinput/blast_args.hpp:1290-1297
    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:3205-3222
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/prelim_stage.cpp:145-188
    let num_threads = parallel_pool.threads();

    // The batch's schedule (`batch_schedule::batch_schedule`): the `LOSAT_TIMING` clocks, the thread request,
    // the task's configuration and the speculative traceback's rules.
    let batch_schedule::BatchSchedule {
        timing_enabled,
        t_total,
        timing,
        requested_parallel,
        mut config,
        x_greedy_spec,
        speculative_traceback,
        x_ahead_window,
    } = batch_schedule::batch_schedule(args, num_threads);
    // Read sequences
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_setup_cxx.cpp:485-651
    // The search reads the query records of its caller (`prepare_sequence_data`).
    let queries = query_records.records();
    // The records' letters for the readers below (`x_query_drop::Letters`).
    let letters = query_records.letters();
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_nalookup.c:1312-1325
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_setup_cxx.cpp:836-847
    // Keep one fetched subject record per oid so metadata, lookup filtering,
    // and search reuse the same subject material instead of reparsing FASTA.
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1401-1427
    let subject_records: Option<&[FastaRecord]> =
        subjects.prepared().map(|prepared| prepared.records);

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1409-1475
    //
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:478-500
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/prelim_stage.cpp:145-188
    // The subjects as tasks of the pool; `use_parallel` after LOSAT_X_BNFEWSUBJ's rule
    // (`subject_env::subject_schedule`).
    let subjects_parallel = requested_parallel && subjects.num_subjects() > 1;

    // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_setup_cxx.cpp:836-847
    // The packed letters of each record for the lookup build, which reads them only for
    // `limit_lookup` (not a BLASTN option, always off); `None` with LOSAT_X_BNSTORE.
    let subject_packed_cache_ref = subjects
        .prepared()
        .filter(|prepared| prepared.stores.is_none())
        .map(PreparedSubjects::packed);

    // Prepare sequence data (including DUST masking)
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1401-1405
    // Diagnostic (LOSAT_TIMING): the batch's DUST for the common line (utils/xtiming.rs); a
    // chunk takes the batch's masks. No NCBI counterpart.
    let t_seg = crate::utils::xtiming::clock();
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_setup_cxx.cpp:445-446
    // The batch loop made the masks of `-window_masker_db` when it set the batch up (the
    // errors stop the batch there); the search takes them.
    let masks = match stage {
        BatchStage::Search {
            query_masks: Some(masks),
            ..
        } => masks.to_vec(),
        BatchStage::Search { .. } => query_masks(args, &letters, &mut [], parallel_pool)
            .map(|(masks, _)| masks)
            .map_err(|error| mask_rejection(args, error))?,
        BatchStage::ChunkPrelim { query_masks, .. } => query_masks.to_vec(),
    };
    crate::utils::xtiming::add(crate::utils::xtiming::Phase::Seg, t_seg);
    let seq_data = prepare_sequence_data(queries, masks, subject_metadata.clone());

    // The subjects as the reports show them (the outfmt 0 prolog of an error below).
    let shown = ShownSubjects::new(args, subjects);

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:2589-2593
    let query_lengths = Arc::new(
        (0..letters.count())
            .map(|index| letters.length(index))
            .collect::<Vec<usize>>(),
    );

    let mut query_block = batch_setup::query_block(args, &letters, &seq_data);
    // The buffer is the one the caller keeps from batch to batch (`x_query_sentinels`).
    let encoded_query_buffer: &mut Vec<u8> = query_keep;
    let nomask_buffer = batch_setup::encode_query_block(
        args,
        &letters,
        parallel_pool,
        &mut query_block,
        encoded_query_buffer,
    );
    let batch_setup::QueryBlock {
        query_contexts,
        query_context_masks,
        query_concat_length,
        diag_container_query_length,
        query_context_offsets,
        query_context_index,
        ..
    } = query_block;
    let encoded_query_concat_blastna_with_sentinels: &[u8] = encoded_query_buffer;
    let encoded_query_concat_blastna: &[u8] = &encoded_query_buffer[1..query_concat_length + 1];
    let encoded_queries_blastna: Vec<&[u8]> = query_contexts
        .iter()
        .map(|ctx| {
            let start = ctx.query_offset.max(0) as usize;
            // The offset of an empty context can be past the block.
            if ctx.len == 0 {
                &[][..]
            } else {
                &encoded_query_concat_blastna[start..start + ctx.len]
            }
        })
        .collect();
    // The letters identities are counted on (NCBI's `sequence_nomask`); without masks written,
    // the searched contexts themselves.
    let nomask_contexts: Option<Vec<&[u8]>> = nomask_buffer.as_ref().map(|buffer| {
        encoded_queries_blastna
            .iter()
            .zip(&query_contexts)
            .map(|(searched, ctx)| {
                let start = ctx.query_offset.max(0) as usize + 1;
                // The offset of an empty context can be past the block.
                if searched.is_empty() {
                    &[][..]
                } else {
                    &buffer[start..start + searched.len()]
                }
            })
            .collect()
    });
    let encoded_queries_nomask: &[&[u8]] = nomask_contexts
        .as_deref()
        .unwrap_or(&encoded_queries_blastna);
    // The same letters concatenated as `encoded_query_concat_blastna` is (NCBI's
    // `sequence_nomask`, blast_filter.c:1382), which an `-ungapped` HSP's identities are counted
    // in: an HSP that NCBI keeps outside its context reads the letters outside it.
    let encoded_query_concat_nomask: &[u8] = nomask_buffer
        .as_deref()
        .map_or(encoded_query_concat_blastna, |buffer| {
            &buffer[1..query_concat_length + 1]
        });

    // The Karlin-Altschul blocks, alpha/beta and the gap-cost table check score with the engine
    // pair (`TaskConfig::score_reward`: 1/-3 under matrix-only scoring).
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_setup.c:89-96
    let scoring_spec = NuclScoringSpec {
        reward: config.score_reward,
        penalty: config.score_penalty,
        gap_open: config.gap_open,
        gap_extend: config.gap_extend,
    };
    // EXPERIMENT (LOSAT_X_QPREPPAR): with the switch on and a search pool of two or more threads
    // the contexts' blocks are computed by the pool, in context order; the blocks are the same
    // (`x_query_prep_par.rs`).
    let context_ungapped =
        x_query_prep_par::ungapped_blocks(&encoded_queries_blastna, &scoring_spec, parallel_pool);
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1002-1003
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_extend.c:52-61
    // `query->length` is the whole query block (both strands and the sentinel, the
    // offsets of the word finder), not one strand: a table sized from one strand made the
    // diagonals of the two strands share entries and lost HSPs (S07+ independent audit).
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_extend.c:133-142
    // The two-hit window of the task or of `-window_size` (`configure_task`; a window whose sum
    // with the query would pass 2^30 is refused before this search, `check_batch_window`).
    // The sum is NCBI's `Int4` one, without its wrap (the check refuses the sums over 2^30; a
    // window below 0 only shortens it, down to the table of one cell).
    // A window below 0 (`neg_window`, an imported search strategy's) is searched by the word
    // finder of `neg_window.rs`; the unsigned window of the other word finders is then 0.
    let window = config.window_size;
    let neg_window = window.min(0);
    let window_size = usize::try_from(window).unwrap_or(0);
    let diag_array_length = {
        let target = query_concat_length as i64 + i64::from(window);
        let mut diag_array_length = 1usize;
        while (diag_array_length as i64) < target {
            diag_array_length <<= 1;
        }
        diag_array_length
    };
    let diag_mask = diag_array_length - 1;

    let intro = blastn_intro(args);
    // Whether NCBI searches the batch chunk by chunk when it has a valid context (a gapped
    // search, `search_query_chunks`): each chunk's set-up then checks the subjects
    // (`ContextInputs::split`).
    let split = match stage {
        BatchStage::Search {
            setup_only: SetupOnly::Split,
            ..
        } => true,
        BatchStage::Search {
            setup_only: SetupOnly::Whole,
            ..
        } => false,
        BatchStage::Search {
            setup_only: SetupOnly::No,
            ..
        } => {
            !UNGAPPED
                && splits(
                    batching.split,
                    (0..letters.count())
                        .map(|index| letters.length(index))
                        .sum(),
                )
        }
        BatchStage::ChunkPrelim { .. } => false,
    };
    // The Karlin-Altschul blocks of the batch's contexts, the MegaBLAST index's `PreSearch`, the
    // checks of the set-up and the effective search spaces
    // (`context_statistics::context_statistics`).
    let context_statistics::ContextStatistics {
        context_karlin,
        round_down_evalue_score,
        context_valid,
        any_valid_context,
        search_karlin,
        query_eff_searchsp,
        index_search_number,
    } = context_statistics::context_statistics::<UNGAPPED>(
        &context_statistics::ContextInputs {
            args,
            context_ungapped: &context_ungapped,
            scoring_spec,
            query_contexts: &query_contexts,
            query_lengths: &query_lengths,
            query: encoded_query_concat_blastna,
            word_size: config.effective_word_size,
            batching,
            first_batch,
            stage,
            split,
            subjects,
            seq_data: &seq_data,
            intro,
            shown: &shown,
        },
        reborrow_outputs(&mut outputs),
    )?;
    // The batch's shape (`batch_shape::BatchShape`): its lookup table, which the configuration
    // takes, its diagonal container and its gapped X-dropoffs.
    let (approx_table_entries, max_q_off) =
        compute_lookup_query_stats(&query_contexts, &query_context_masks);
    let shape = BatchShape::of(&batch_shape::ShapeInputs {
        config: &config,
        table_stats: (approx_table_entries, max_q_off),
        diag_container_query_length,
        context_karlin: &context_karlin,
    });
    shape.lookup.apply(&mut config);

    if args.verbose {
        crate::report::ostream::diag_line!(
            "[INFO] Adaptive lookup: approx_entries={}, max_q_off={}, lut_word_length={}, two_stage={}, scan_step={}",
            approx_table_entries,
            max_q_off,
            config.lut_word_length,
            config.use_two_stage,
            config.scan_step
        );
    }
    // The word extension of NCBI's small-query lookup table reads a compressed query in
    // which ambiguity codes are bases (`build_compressed_query`); the other tables compare
    // the query letters themselves.
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_nalookup.c:237-240
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:1806-1819
    let small_na_compressed_query =
        if config.small_na_lookup && config.effective_word_size > config.lut_word_length {
            build_compressed_query(encoded_query_concat_blastna)
        } else {
            Vec::new()
        };
    let small_na_aligned_one_byte = config.lut_word_length.is_multiple_of(COMPRESSION_RATIO)
        && config.scan_step.is_multiple_of(COMPRESSION_RATIO)
        && config.effective_word_size - config.lut_word_length <= 4;

    if let BatchStage::ChunkPrelim { setup_only, .. } = stage {
        let (chunk, steps) =
            split_steps.expect("BatchStage::ChunkPrelim always carries SplitBatchSteps");
        if !run_chunk_split_steps(
            chunk,
            steps,
            any_valid_context,
            setup_only,
            subjects,
            first_batch,
            reborrow_outputs(&mut outputs),
            intro,
            &shown,
        )? {
            if let (true, Some(keep)) = (stage.x_last_tables(), x_keep) {
                keep.close_qs();
            }
            return Ok(QueryBatch {
                hit_lists: Vec::new(),
                chunk_prelim_lists: Vec::new(),
                good_init_extends: 0,
                searched: false,
                query_masks: Vec::new(),
                context_karlin: Vec::new(),
                query_eff_searchsp: Vec::new(),
                timing: String::new(),
                fetched_utf8: None,
            });
        }
    } else if matches!(
        stage,
        BatchStage::Search {
            setup_only: SetupOnly::Whole | SetupOnly::Split,
            ..
        }
    ) {
        // The search's first read of the database after the set-up (`prelim_pass`): a sequence
        // file that cannot be opened fails the batch there (line WQA D10 round 6, review 4 M2).
        if let (true, SubjectSource::Database(database)) = (any_valid_context && !split, subjects) {
            if let Some(error) = database.sequence_file_read_error() {
                return Err(database_search_error(
                    error,
                    first_batch,
                    reborrow_outputs(&mut outputs),
                    intro,
                    &shown,
                ));
            }
        }
        return Err(SetUpOnly(any_valid_context).into());
    }
    // The preliminary stage's option spaces and its own spaces where they differ from the setup's
    // (`batch_setup::batch_spaces`).
    let batch_setup::BatchSpaces {
        per_subject,
        option_spaces,
        prelim_eff_searchsp,
    } = batch_setup::batch_spaces(&batch_setup::SpaceInputs {
        args,
        stage,
        subjects,
        query_contexts: &query_contexts,
        context_valid: &context_valid,
        search_karlin: &search_karlin,
        query_eff_searchsp: &query_eff_searchsp,
    })
    .map_err(|error| {
        context_statistics::setup_failure(
            error,
            first_batch,
            false,
            reborrow_outputs(&mut outputs),
            intro,
            &shown,
        )
    })?;
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/split_query_cxx.cpp:145-171
    // The wrapped ranges of a negative CHUNK_SIZE above a negative OVERLAP_CHUNK_SIZE that leave no
    // chunk without a query (`search_query_chunks` stops those first) leave gaps between the
    // chunks, which NCBI searches on with the hits in the gaps lost: refused (decision D13 of
    // PD-LOSAT-NCBI-DEFECTS) where the search of the first chunk with a valid context would read
    // the subjects, after the chunk's set-up above (its errors, OID 0's read among them, come
    // first), after the reports of the batches before (`after_batch_reports`), as TBLASTN's and
    // BLASTP's (`SplitBatchSteps::before_search`). Without a subject in hand nothing is lost, and
    // a sequence file that cannot be read fails the search at its first read
    // (`SubjectPasses::prelim_pass`): NCBI's report or error stays.
    if let BatchStage::ChunkPrelim { .. } = stage {
        if batching.split.negative_chunk_size()
            && any_valid_context
            && negative_split_reads(subjects)
        {
            return Err(after_batch_reports(anyhow::Error::msg(
                crate::algorithm::blastn::query_split::negative_split_refusal(args.app().name()),
            )));
        }
    }

    // NCBI searches a batch of at least two query chunks chunk by chunk in its preliminary
    // stage, after it has set up the whole batch (the errors and warnings above are the
    // batch's), and runs the traceback on the batch. A batch without a valid context is not
    // searched.
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/prelim_stage.cpp:232-236
    let split_prelim_lists = match stage {
        // NCBI reference (598d8ae6): c++/src/algo/blast/api/split_query_cxx.cpp:60-61
        BatchStage::Search {
            query_offsets,
            lower_case_before,
            masks_outside,
            last,
            ..
        } if any_valid_context && !UNGAPPED => search_query_chunks(
            args,
            &letters,
            &seq_data.query_masks,
            query_offsets,
            lower_case_before,
            masks_outside,
            option_spaces.as_ref().unwrap_or(&query_eff_searchsp),
            &query_context_offsets,
            subjects,
            subject_metadata,
            reborrow_outputs(&mut outputs),
            parallel_pool,
            batching,
            first_batch,
            intro,
            &shown,
            posts,
            (x_keep, last),
        )?,
        _ => None,
    };
    // A soft range that starts before its sequence is searched where this batch's (or query
    // chunk's) lookup word is short enough; the refusal comes after the reports of the batches
    // before (`after_batch_reports`).
    if any_valid_context && split_prelim_lists.is_none() {
        if let Some(mask) = args.db_mask_resolved.as_ref() {
            mask.check_batch_scan(
                config.effective_word_size,
                config.lut_word_length,
                args.app().name(),
            )
            .map_err(after_batch_reports)?;
        }
    }
    // EXPERIMENT (LOSAT_X_BNQPACK): the encoding and the query chunks were the last readers of the
    // batch's letters; records held by the caller alone drop them here, before the lookup tables
    // are built (`x_query_drop.rs`). The search reads only the records' count from here on.
    let SequenceData {
        queries: _,
        query_masks,
        db_len_total,
        db_num_seqs,
    } = seq_data;
    query_records.after_encoding();
    let seq_data = SequenceData {
        queries: query_records.records(),
        query_masks,
        db_len_total,
        db_num_seqs,
    };

    // Whether the batch is searched with a MegaBLAST database index (`index_seeds` below; only a
    // database search keeps one, `mb_index::MegablastIndex::check`), and whether the index leaves
    // database volumes to the scan (a mixed search).
    let index_search = args.megablast_index_loaded.is_some() && split_prelim_lists.is_none();
    let index_mixed = args
        .megablast_index_loaded
        .as_deref()
        .is_some_and(crate::dbindex::search::LoadedIndex::mixed);
    // Build lookup tables
    let (lookup_tables, scan_step, offset_array_size) =
        batch_setup::batch_lookup_tables(&batch_setup::LookupInputs {
            config: &config,
            args,
            encoded_queries: &encoded_queries_blastna,
            query_context_masks: &query_context_masks,
            query_context_offsets: &query_context_offsets,
            subject_records,
            subject_packed_cache: subject_packed_cache_ref,
            approx_table_entries,
            x_keep,
            x_kept_later: x_keep.is_some() && !stage.x_last_tables(),
            subjects,
            // NCBI reference (598d8ae6): c++/src/algo/blast/core/lookup_wrap.c:110-163
            // NCBI reference (598d8ae6): c++/src/algo/blast/api/setup_factory.cpp:460-462
            // A search with a MegaBLAST database index has no lookup table, except a mixed
            // one (`eMixedMBLookupTable`: the table without an index). (NCBI also builds the
            // table for an old-style index found after the new style left a database volume
            // without an index, `partial`, and never reads it: every OID is the index's.)
            split: split_prelim_lists.is_some() || (index_search && !index_mixed),
        });
    // EXPERIMENT (LOSAT_X_CSRQSKEEP): the loop builds no table after these
    // (`BatchStage::x_last_tables`), so its keep frees the `qs` it still holds (these tables are
    // chains, which take none) before their scan, and takes none back from here on: a last CSR took
    // the kept `qs` and frees its `qs` when its tables drop, as before the switch. No NCBI
    // counterpart (memory only).
    if let (true, Some(keep)) = (stage.x_last_tables(), x_keep) {
        keep.close_qs();
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_traceback.c:654 (cutoff_score_min computed per subject)
    // Cutoff scores are computed per subject in the main loop; no global map needed.

    if args.verbose {
        crate::report::ostream::diag_line!("Searching...");
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:478-501
    let t_search_start = if timing_enabled {
        Some(std::time::Instant::now())
    } else {
        None
    };
    // The values of the batch's subject search (`subject_env::subject_search_env`).
    let subject_env::SubjectSearchEnv {
        progress_bar,
        hitlist_size,
        prelim_hitlist_size,
        debug_mode,
        blastn_debug,
        blastn_trace_enabled,
        verbose,
        debug_window,
        lcase_masking,
        effective_word_size,
        min_ungapped_score,
        use_dp,
        use_direct_lookup,
        reward,
        penalty,
        gap_open,
        gap_extend,
        x_drop_gapped,
        x_drop_final,
        scan_range,
        min_diag_separation,
        // Read only by the chunk strips of `prelim_subject::collect_subject_prelim`, which a build
        // without the parallel feature (or serial Wasm) does not have.
        #[cfg_attr(
            not(all(
                feature = "parallel",
                any(not(target_arch = "wasm32"), feature = "wasm-threads")
            )),
            expect(
                unused_variables,
                reason = "read only by the chunk strips, built with the parallel feature outside serial Wasm"
            )
        )]
        x_strips,
        #[cfg_attr(
            not(all(
                feature = "parallel",
                any(not(target_arch = "wasm32"), feature = "wasm-threads")
            )),
            expect(
                unused_variables,
                reason = "read only by the chunk strips, built with the parallel feature outside serial Wasm"
            )
        )]
        x_kind,
        use_parallel,
        evalue_threshold,
        subject_besthit,
        x_qgroup_batch,
        percent_identity,
        score_matrix,
        nucl_score_table,
        x_dropoff_init,
    } = subject_env::subject_search_env::<UNGAPPED>(&subject_env::SubjectEnvInputs {
        args,
        config: &config,
        subjects,
        subjects_parallel,
        parallel_pool,
        num_threads,
        two_stage_lookup_ref: lookup_tables.two_stage_lookup.as_ref(),
        diag_array: shape.diag_array,
        window_size,
        small_na_compressed_query: &small_na_compressed_query,
        x_drops: shape.x_drops,
        search_karlin: &search_karlin,
    })?;

    // The queries and their contexts for `PrelimBatch` and `TraceBatch` (the lookup tables are
    // the preliminary pass's, `SubjectPasses::prelim_pass`)
    let queries_ref = &seq_data.queries;
    let query_contexts_ref = &query_contexts;
    let query_eff_searchsp_ref = &query_eff_searchsp;

    // NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_hits.h:153-166
    let search_karlin_ref = &search_karlin;
    // The cutoffs of every context of the batch, those of the preliminary stage's own spaces where
    // they differ (`prelim_eff_searchsp`), and the statistics of one subject
    // (`batch_setup::batch_cutoff_set`, `batch_setup::subject_statistics`).
    let cutoff_inputs = batch_setup::CutoffInputs {
        subjects,
        db_len_total: seq_data.db_len_total,
        db_num_seqs: seq_data.db_num_seqs,
        query_contexts: &query_contexts,
        context_valid: &context_valid,
        query_eff_searchsp: &query_eff_searchsp,
        search_karlin: search_karlin_ref,
        x_dropoff_init: &x_dropoff_init,
        min_raw_gapped_score: config.min_raw_gapped_score,
        matrix_only: config.matrix_only,
        evalue_threshold,
        subject_length: None,
        program: args.app().name(),
    };
    let batch_setup::BatchCutoffSet {
        batch: x_batch_cutoffs,
        prelim: x_prelim_cutoffs_owned,
    } = batch_setup::batch_cutoff_set::<UNGAPPED>(&cutoff_inputs, prelim_eff_searchsp.as_deref())
        .map_err(|error| {
        context_statistics::setup_failure(
            error,
            first_batch,
            false,
            reborrow_outputs(&mut outputs),
            intro,
            &shown,
        )
    })?;
    let prelim_eff_searchsp_ref: &Vec<i64> =
        prelim_eff_searchsp.as_ref().unwrap_or(&query_eff_searchsp);
    let x_prelim_cutoffs = x_prelim_cutoffs_owned.as_ref().unwrap_or(&x_batch_cutoffs);
    let traceback_option_spaces = vec![args.options_searchsp(); query_contexts.len()];
    let subject_space_overflow = crate::stats::setup::SubjectSpaceOverflow::default();
    let subject_statistics =
        batch_setup::subject_statistics::<UNGAPPED>(cutoff_inputs, args.db_length());
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:478-536
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/local_blast.cpp:301-310
    // The initial hits that the word finder saved in every subject chunk of the batch; they
    // size the next batch.
    let good_init_extends = std::sync::atomic::AtomicU64::new(0);
    // EXPERIMENT (LOSAT_X_BNUNITS): the batch's registry (`x_bnunits::XUnits`) and the idle
    // count it holds (`utils::threading::XIdle`), for a search on a pool of two threads or more;
    // none with `=0` (`x_bnunits::on`). The registry is attached to the batch's pool, so that the
    // passes over the subjects find it (`x_db_stream`). Scheduling only; no NCBI counterpart.
    let x_units =
        (parallel_pool.enabled() && x_bnunits::on()).then(|| x_bnunits::XUnits::new(num_threads));
    let x_units_pool = x_units
        .as_ref()
        .map(|units| parallel_pool.x_with_ext(units));
    let parallel_pool = x_units_pool.as_ref().unwrap_or(parallel_pool);
    let x_idle = x_units.as_ref().map(x_bnunits::XUnits::idle);
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/seqsrc_seqdb.cpp:318-321 (cited at
    // `SubjectScratch::db_masks`)
    // A database search with `-db_soft_mask` or `-db_hard_mask` (the formatter's `ResolvedMask`):
    // the database, the masking whose masks every database sequence's preliminary search reads
    // (`BlastnDatabase::seq_ranges_into`), and the first error of those reads by
    // ordinal id, which the batch returns after the preliminary stage (`search_subject` returns
    // nothing).
    let db_mask: Option<(
        &database::BlastnDatabase,
        &crate::blastinput::db_mask::ResolvedMask,
    )> = match (subjects, args.db_mask_resolved.as_ref()) {
        (SubjectSource::Database(database), Some(mask)) => Some((database, mask)),
        _ => None,
    };
    // The algorithm of `-db_hard_mask`, whose masked letters the traceback and the ungapped
    // re-evaluation read as 'B' (`database::mask_hard_letters`; decision H2).
    let db_hard_mask: Option<i32> = db_mask
        .filter(|(_, mask)| mask.is_hard())
        .map(|(_, mask)| mask.id);
    let db_mask_error: prelim_subject::ErrorCell = std::sync::Mutex::new(None);
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/prelim_stage.cpp:302-306
    // The seeds of the MegaBLAST database index for the batch's query (`mb_index_seeds`), the
    // index volumes that the preliminary stage reaches searched here, one after another on the
    // whole pool (`IndexSeeds::search_volumes`); a batch split into query chunks has none (each
    // chunk searched its own above). An old-style index volume that does not load ended the run
    // at the batch's `PreSearch` (`index_pre_search`).
    let mut index_seeds = if index_search {
        batch_index_seeds(
            args,
            subjects,
            encoded_query_concat_blastna,
            &query_contexts,
            &context_valid,
            effective_word_size,
            index_search_number,
        )
    } else {
        None
    };
    if let Some(index) = &mut index_seeds {
        index.search_volumes(parallel_pool);
    }
    // What the preliminary search of a subject reads of the batch
    // (`prelim_subject::PrelimBatch`), built once: the preliminary stage's cutoffs and
    // spaces (the setup's, or its own where they differ, `prelim_eff_searchsp`). With the
    // statistics of each subject, `SubjectPasses::special_subject` copies it with the subject's.
    let prelim_batch = prelim_subject::PrelimBatch {
        query_context_index: &query_context_index,
        query_concat_length,
        diag_array: shape.diag_array,
        encoded_query_concat_blastna,
        encoded_query_concat_blastna_with_sentinels,
        encoded_queries_blastna: &encoded_queries_blastna,
        query_lengths: &query_lengths,
        queries: queries_ref,
        query_contexts: query_contexts_ref,
        query_eff_searchsp: prelim_eff_searchsp_ref,
        cutoff_scores: &x_prelim_cutoffs.0,
        hit_saving_cutoff_scores: &x_prelim_cutoffs.1,
        x_dropoff_scores: &x_prelim_cutoffs.2,
        reduced_cutoff_scores: &x_prelim_cutoffs.3,
        timing_ref: timing.as_deref(),
        effective_word_size,
        scan_step,
        scan_range,
        window_size,
        neg_window,
        offset_array_size,
        use_direct_lookup,
        small_na_compressed_query: &small_na_compressed_query,
        small_na_aligned_one_byte,
        min_ungapped_score,
        diag_array_length,
        diag_mask,
        score_matrix: &score_matrix,
        nucl_score_table: &nucl_score_table,
        reward,
        penalty,
        gap_open,
        gap_extend,
        use_dp,
        x_drop_gapped,
        min_diag_separation,
        good_init_extends: &good_init_extends,
        requested_parallel,
        use_parallel,
        num_threads,
        parallel_pool,
        x_qgroup_batch,
        x_idle,
        x_units: x_units.as_ref(),
        x_ahead_window,
        x_greedy_spec,
        #[cfg(all(
            feature = "parallel",
            any(not(target_arch = "wasm32"), feature = "wasm-threads")
        ))]
        x_strips,
        #[cfg(all(
            feature = "parallel",
            any(not(target_arch = "wasm32"), feature = "wasm-threads")
        ))]
        x_kind,
        subject_besthit,
        lcase_masking,
        db_mask,
        db_oids: subjects.oid_map(),
        db_mask_error: &db_mask_error,
        program: args.app().name(),
        mb_index: index_seeds.as_ref(),
        encoded_query_concat_nomask,
        search_karlin_ref,
        round_down_evalue_score,
        prelim_reap: PrelimReap::new(
            config.matrix_only,
            config.min_raw_gapped_score,
            evalue_threshold,
        ),
        percent_identity,
        matrix_only: config.matrix_only,
        debug_mode,
        blastn_debug,
        blastn_trace_enabled,
        verbose,
        debug_window,
    };
    // What the traceback of a subject reads of the batch (`traceback_subject::TraceBatch`), built
    // once: the setup's cutoffs and spaces, or, in an ungapped search, which has no traceback, its
    // preliminary stage's (blast_traceback.c:1526, `perform_traceback`). With the statistics of
    // each subject, `SubjectPasses::special_subject` copies it with the subject's.
    let (trace_cutoffs, trace_eff_searchsp) = if UNGAPPED {
        (x_prelim_cutoffs, prelim_eff_searchsp_ref)
    } else {
        (&x_batch_cutoffs, query_eff_searchsp_ref)
    };
    let trace_batch = traceback_subject::TraceBatch {
        // A batch split into query chunks traces what its chunks' indexed searches kept. (With
        // an index of only some volumes this is 1 for every subject: the traceback sees only
        // subjects with kept HSPs, and a scanned subject shorter than a word has none, but with a
        // database mask.)
        shortest_subject: prelim_subject::shortest_subject(
            effective_word_size,
            args.megablast_index_loaded.is_some() || args.db_mask_resolved.is_some(),
        ),
        encoded_queries_blastna: &encoded_queries_blastna,
        encoded_queries_nomask,
        encoded_query_concat_blastna,
        encoded_query_concat_nomask,
        query_lengths: &query_lengths,
        query_concat_length,
        search_karlin_ref,
        round_down_evalue_score,
        query_contexts: query_contexts_ref,
        query_eff_searchsp: trace_eff_searchsp,
        cutoff_scores: &trace_cutoffs.0,
        hit_saving_cutoff_scores: &trace_cutoffs.1,
        timing_ref: timing.as_deref(),
        score_matrix: &score_matrix,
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
        x_idle,
        x_units: x_units.as_ref(),
        progress_bar: &progress_bar,
        debug_mode,
        blastn_debug,
        blastn_trace_enabled,
    };
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1434-1443 and
    // c++/src/algo/blast/core/blast_traceback.c:1598-1628 (the statistics of each subject,
    // `subject_statistics`): with the statistics of each subject (`per_subject`, whose option
    // spaces both stages have), a database's subjects read their own; `SubjectPasses` then takes
    // the subject's call apart.
    let special_statistics =
        option_spaces
            .as_deref()
            .filter(|_| per_subject)
            .map(|option_spaces| subject_passes::SpecialStatistics {
                option_spaces,
                traceback_option_spaces: &traceback_option_spaces,
                subject_statistics: &subject_statistics,
                subject_space_overflow: &subject_space_overflow,
            });
    // The batch's first fetch that read a UTF8String header (`SubjectPasses::fetched_utf8`).
    let fetched_utf8 = crate::seqdb::Utf8Reads::default();
    // The passes over the batch's subjects (`subject_passes::SubjectPasses`), built once.
    let passes = subject_passes::SubjectPasses {
        args,
        subjects,
        prelim_batch: &prelim_batch,
        trace_batch: &trace_batch,
        any_valid_context,
        special: special_statistics.as_ref(),
        prelim_hitlist_size,
        hitlist_size,
        db_hard_mask,
        fetched_utf8: &fetched_utf8,
    };

    // The batch's results, read after its subjects are searched.
    let batch_result = |hit_lists: Vec<Option<BlastnHitList>>,
                        chunk_prelim_lists: PrelimHitLists| QueryBatch {
        hit_lists,
        chunk_prelim_lists,
        good_init_extends: good_init_extends.load(std::sync::atomic::Ordering::Relaxed),
        searched: any_valid_context,
        query_masks: seq_data.query_masks.clone(),
        context_karlin: context_karlin.clone(),
        query_eff_searchsp: query_eff_searchsp.clone(),
        timing: String::new(),
        fetched_utf8: fetched_utf8.first().map(|note| note.at),
    };
    // The preliminary pass over the subjects (`SubjectPasses::prelim_pass`); its error is the database's
    // read error as it is, reported before the masks' read errors below.
    let prelim_lists = passes
        .prelim_pass::<UNGAPPED>(split_prelim_lists, &lookup_tables)
        .map_err(|error| {
            database_search_error(
                error,
                first_batch,
                reborrow_outputs(&mut outputs),
                intro,
                &shown,
            )
        })?;
    // The first error of the database masks' reads, the chunks' merges and full lists
    // (`db_mask_error`, `prelim_subject::record_first_error`), as the preliminary stage's read
    // errors are reported (`database_search_error`).
    let db_mask_error = db_mask_error
        .lock()
        .expect("the error cell is not poisoned")
        .take();
    if let Some((_, error)) = db_mask_error {
        return Err(database_search_error(
            error,
            first_batch,
            reborrow_outputs(&mut outputs),
            intro,
            &shown,
        ));
    }
    // An index volume that did not read or search is LOSAT's refusal, after the preliminary
    // stage's read errors.
    if let Some(index_seeds) = &index_seeds {
        index_seeds.check(args.app().name())?;
    }
    // An overflow of a subject's search space (`subject_statistics`) is LOSAT's refusal, after the
    // preliminary stage's read errors (the searched blocks' above, the masks' here).
    subject_space_overflow.check().map_err(|overflow| {
        context_statistics::setup_failure(
            overflow.into(),
            first_batch,
            false,
            reborrow_outputs(&mut outputs),
            intro,
            &shown,
        )
    })?;
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/local_blast.cpp:229-256
    // The index's exception ends the run after the sequences before it (`IndexSeeds::failure`).
    if let Some(failure) = index_seeds.as_ref().and_then(|index| index.failure()) {
        let error = crate::algorithm::common::database::PreliminaryReadError(failure.what().into());
        return Err(database_search_error(
            error.into(),
            first_batch,
            reborrow_outputs(&mut outputs),
            intro,
            &shown,
        ));
    }
    if let BatchStage::ChunkPrelim { .. } = stage {
        return Ok(batch_result(Vec::new(), prelim_lists));
    }
    // LOSAT_X_BNLUTDROP (graduated 2026-10-27, always on): the traceback reads the kept HSPs only,
    // so the tables are dropped here (NCBI's traceback stage, traceback_stage.cpp:208-211)
    // (`x_lut_drop.rs`).
    // The keep of LOSAT_X_MBLUTKEEP frees its table too when no later batch builds one on it.
    x_lut_drop::after_prelim(
        lookup_tables,
        x_keep.filter(|_| stage.x_last_tables()).map(|keep| &**keep),
    );
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:111-114,1605
    // NCBI frees the initial (ungapped) hit list at the end of its preliminary search. No NCBI
    // counterpart (memory placement only): the idle scratch of the ungapped hits' sort (`X_SORT`)
    // serves the preliminary stage only, so it is freed here and the traceback runs without its
    // touched pages (Sakai x EDL933 `-subject` blastn: 11.4 MiB); the next batch's first sort maps
    // one again.
    X_SORT.x_clear_idle();
    // The traceback pass over the subjects (`SubjectPasses::traceback_pass`).
    let traced = passes.traceback_pass::<UNGAPPED>(prelim_lists);
    // NCBI reference (598d8ae6): c++/src/app/blast/blastn_app.cpp:277-279
    // No NCBI counterpart: NCBI writes nothing to its standard error while it searches a batch.
    // The bar moves only in the traceback pass; its end clears it
    // (`subject_env::batch_progress_bar`) whether the pass ends or fails, before anything else is
    // written (the batch's report, or the prologs of a database error), so nothing of it stays on
    // the terminal.
    if let Some(bar) = progress_bar.as_ref() {
        bar.finish_using_style();
    }
    let hit_lists = traced.map_err(|error| {
        database_search_error(
            error,
            first_batch,
            reborrow_outputs(&mut outputs),
            intro,
            &shown,
        )
    })?;
    subject_space_overflow.check().map_err(|overflow| {
        context_statistics::setup_failure(
            overflow.into(),
            first_batch,
            false,
            reborrow_outputs(&mut outputs),
            intro,
            &shown,
        )
    })?;
    let mut batch = batch_result(hit_lists, Vec::new());
    if let Some(timing) = timing.as_ref() {
        batch.timing = blastn_timing_text(timing.as_ref(), t_search_start, t_total);
    }
    Ok(batch)
}

/// NCBI's preliminary search of a split query batch: each query chunk is searched as a batch
/// of its query parts (`BatchStage::ChunkPrelim`), and its preliminary hit lists are mapped
/// onto the batch's contexts and merged with those of the chunks before it
/// (`merge_query_chunk`). The merged hit lists of the batch's queries; `None` when NCBI does
/// not split the batch.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/api/prelim_stage.cpp:237-289
/// A chunk has its own query block, masks, Karlin-Altschul blocks, lookup table and
/// diagnostics (a split batch gives the next batch size 0 initial hits), and NCBI drops its
/// warnings. A chunk without a valid context finds nothing, as NCBI ignores its error. Chunk
/// stops, setup checks, read errors and unmet traceback checks follow the shared `SplitBatchSteps`
/// state machine (with BLASTN skipping the re-split stop under approved exception 1 of
/// PD-LOSAT-NCBI-DEFECTS). `x_keep`: the batch loop's keep (LOSAT_X_MBLUTKEEP) and whether the
/// batch is the loop's last (`BatchStage::Search`'s `last`; LOSAT_X_CSRQSKEEP, the chunks'
/// `x_last`).
#[allow(clippy::too_many_arguments)]
fn search_query_chunks(
    args: &BlastnArgs,
    queries: &x_query_drop::Letters<'_>,
    query_masks: &[Vec<MaskedInterval>],
    query_offsets: &[usize],
    lower_case_before: &[bool],
    masks_outside: &[MasksOutside],
    batch_eff_searchsp: &[i64],
    context_offsets: &[i32],
    subjects: SubjectSource<'_>,
    subject_metadata: &SubjectMetadata,
    mut outputs: BatchOutputs<'_, '_>,
    parallel_pool: &crate::utils::threading::SearchPool<'_>,
    batching: QueryBatching,
    first_batch: bool,
    intro: BlastnIntro,
    shown: &ShownSubjects,
    posts: &mut Posts,
    (x_keep, last_batch): (Option<&Arc<x_mb_lut_keep::Keep>>, bool),
) -> Result<Option<PrelimHitLists>> {
    let lengths: Vec<usize> = (0..queries.count())
        .map(|index| queries.length(index))
        .collect();
    let Some(chunks) = split_query_batch(
        &lengths,
        batching.split,
        QueryStrand::from_option(&args.strand),
    ) else {
        return Ok(None);
    };
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/prelim_stage.cpp:232-290
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/split_query_cxx.cpp:234-249,876-880
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/split_query_aux_priv.cpp:190-201
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_aux_priv.cpp:206-208
    // `SplitBatchSteps` owns the empty-chunk stop, OID 0 read, per-chunk setup checks, read
    // failures, D13 negative-pair gap refusal, and post-loop traceback setup checks; BLASTN
    // disables the re-split stop (approved exception 1 of PD-LOSAT-NCBI-DEFECTS).
    let program = args.app().name();
    let read_fails = context_statistics::split_search_read_fails(
        args,
        subjects,
        batching.split.negative_chunk_size(),
    );
    let setup_checks = context_statistics::gap_align_setup_checks(args, subjects, false);
    let mut steps = SplitBatchSteps::new(
        program,
        &chunks,
        batching.split,
        read_fails,
        setup_checks,
        &after_batch_reports,
    )?
    .without_resplit_stop();
    let mut merged: PrelimHitLists = Vec::with_capacity(queries.count());
    merged.resize_with(queries.count(), || None);
    // No NCBI counterpart (memory placement only, `x_query_sentinels`): the chunks' query buffer,
    // kept from chunk to chunk (the batch's own buffer is in use until its traceback).
    let mut query_keep: Vec<u8> = Vec::new();
    for (index, chunk) in chunks.iter().enumerate() {
        let parts: Vec<FastaRecord> = chunk
            .queries
            .iter()
            .map(|part| queries.cut(part.query, part.from, part.to))
            .collect();
        let part_masks = chunk_part_masks(
            args,
            &parts,
            chunk.queries.iter().map(|part| (part, part.query)),
            query_masks,
            query_offsets,
            lower_case_before,
            masks_outside,
            parallel_pool,
            posts,
        )?;
        let batch = search_query_batch_inner::<false>(
            args,
            x_query_drop::BatchQueries::Shared(&parts),
            subjects,
            subject_metadata,
            reborrow_outputs(&mut outputs),
            parallel_pool,
            batching,
            first_batch,
            BatchStage::ChunkPrelim {
                query_masks: &part_masks,
                batch_eff_searchsp,
                x_last: last_batch && index + 1 == chunks.len(),
                setup_only: false,
            },
            &mut *posts,
            x_keep,
            &mut query_keep,
            Some((chunk, &mut steps)),
        )?;
        // NCBI reference (598d8ae6): c++/src/algo/blast/api/split_query_cxx.cpp:174-178
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hspstream.c:519-522
        merge_query_chunk(
            &mut merged,
            batch.chunk_prelim_lists,
            chunk,
            context_offsets,
            batching.split.overlap as u32 as i32,
            |ordinal| subjects.subject_oid(ordinal),
            program,
        )?;
    }
    // A batch with a valid context whose chunks have none (for instance valid letters only in a
    // negative-pair gap, or masks covering every chunk) meets `BLAST_GapAlignSetUp` first in the
    // set-up of its traceback, after the chunks (`SplitBatchSteps::unmet_checks`).
    if let Some(unmet) = steps.unmet_checks() {
        return Err(context_statistics::traceback_setup_error(
            unmet,
            first_batch,
            outputs,
            intro,
            shown,
        ));
    }
    Ok(Some(merged))
}

/// NCBI's `BlastHSPStreamMerge` of a query chunk: the HSPs of each query part's hit list
/// move to the part's contexts in the batch, and the list merges with the query's hit list of
/// the chunks before (`merge_prelim_hit_list`).
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hspstream.c:476-522
/// The overlap is 100 and gaps are allowed (`CSplitQueryBlk` of a gapped search). `program`
/// names the running application in LOSAT's refusal (`BlastnArgs::app`).
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hspstream.c:527-534
fn merge_query_chunk(
    merged: &mut PrelimHitLists,
    chunk_lists: PrelimHitLists,
    chunk: &QueryChunk,
    context_offsets: &[i32],
    chunk_overlap_size: i32,
    oid_of: impl Fn(u32) -> u32,
    program: &str,
) -> Result<()> {
    for (local_query, hit_list) in chunk_lists.into_iter().enumerate() {
        let Some(mut hit_list) = hit_list else {
            continue;
        };
        let part = &chunk.queries[local_query];
        for list in &mut hit_list.hsplist_array {
            for hsp in &mut list.hsps {
                let local_context = hsp.context_idx as usize;
                // The chunk's HSPs are in the contexts that it searches.
                let context = chunk.contexts[local_context].ok_or_else(|| {
                    anyhow::anyhow!(
                        "internal error: an HSP of a query chunk is in a context that is not searched"
                    )
                })?;
                // The offsets are the starts of the parts (`query_split::context_offsets`). NCBI
                // adds them unchecked: an HSP that NCBI keeps outside its chunk's context (an
                // ungapped walk past two sentinels with `-xdrop_ungap 1e10`, the megablast greedy
                // alignment from it) keeps its place relative to the part, inside or outside the
                // query's context. The sums lie within the query block, far inside an Int4.
                let offset = chunk.context_offsets[local_context];
                let shift = |value: i32| {
                    value.checked_add(offset).ok_or_else(|| {
                        anyhow::anyhow!(
                            "internal error: an HSP offset of a query chunk leaves the 32-bit range"
                        )
                    })
                };
                hsp.prelim_qs = shift(hsp.prelim_qs)?;
                hsp.prelim_qe = shift(hsp.prelim_qe)?;
                hsp.seed_qs = shift(hsp.seed_qs)?;
                hsp.context_idx = context as u32;
                hsp.query_idx = part.query as u32;
                hsp.query_frame = if context % 2 == 0 { 1 } else { -1 };
                hsp.query_context_offset = context_offsets[context];
            }
        }
        // A context that the chunk does not have (a strand that is not searched) keeps -1.
        let split_point = |strand: usize| {
            let position = 2 * local_query + strand;
            if chunk.contexts[position].is_some() {
                chunk.context_offsets[position]
            } else {
                -1
            }
        };
        let split_points = [split_point(0), split_point(1)];
        merge_prelim_hit_list(
            hit_list,
            &mut merged[part.query],
            split_points,
            chunk_overlap_size,
            &oid_of,
            program,
        )?;
    }
    for hit_list in merged.iter_mut().flatten() {
        for list in &mut hit_list.hsplist_array {
            sort_prelim_hits_by_score(&mut list.hsps);
        }
    }
    Ok(())
}

/// NCBI's `Blast_HitListMerge`: a query chunk's hit list of a query merges with the query's
/// hit list of the chunks before into a new hit list of the same size, subject by subject in
/// subject order (`Blast_HitListUpdate` keeps the best `prelim_hitlist_size` subjects by
/// their preliminary e-values). The HSP lists of a subject in both merge with
/// `Blast_HSPListsMerge` when a split point is positive, else `Blast_HSPListAppend`. A merge
/// that NCBI does not define is LOSAT's refusal in the name `program`.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:2132-2217
fn merge_prelim_hit_list(
    mut hitlist1: HitList<PrelimHspList>,
    combined: &mut Option<HitList<PrelimHspList>>,
    split_offsets: [i32; 2],
    chunk_overlap_size: i32,
    oid_of: impl Fn(u32) -> u32,
    program: &str,
) -> Result<()> {
    let Some(mut hitlist2) = combined.take() else {
        *combined = Some(hitlist1);
        return Ok(());
    };
    let mut new_hitlist = HitList::new(hitlist1.hsplist_max);
    // The subjects of a hit list are distinct, so the sort order is total.
    hitlist1.hsplist_array.sort_by_key(|list| list.oid);
    hitlist2.hsplist_array.sort_by_key(|list| list.oid);
    let query_is_split = split_offsets.iter().any(|&offset| offset > 0);
    let mut lists1 = std::mem::take(&mut hitlist1.hsplist_array)
        .into_iter()
        .peekable();
    let mut lists2 = std::mem::take(&mut hitlist2.hsplist_array)
        .into_iter()
        .peekable();
    while let (Some(list1), Some(list2)) = (lists1.peek(), lists2.peek()) {
        if list1.oid < list2.oid {
            new_hitlist.update(lists1.next().unwrap());
        } else if list1.oid > list2.oid {
            new_hitlist.update(lists2.next().unwrap());
        } else {
            let list1 = lists1.next().unwrap();
            let mut list2 = lists2.next().unwrap();
            if query_is_split {
                merge_prelim_hit_lists(
                    &mut list2.hsps,
                    list1.hsps,
                    HspListSplit::Query {
                        offsets: split_offsets,
                    },
                    chunk_overlap_size as usize,
                    true,
                )
                .map_err(|_| {
                    crate::algorithm::common::hard_chunk_scan::chunk_merge_undefined_refusal(
                        oid_of(list2.oid),
                        None,
                        program,
                    )
                })?;
            } else {
                append_prelim_hit_list(&mut list2.hsps, list1.hsps);
            }
            new_hitlist.update(list2);
        }
    }
    for list in lists1.chain(lists2) {
        new_hitlist.update(list);
    }
    *combined = Some(new_hitlist);
    Ok(())
}

#[cfg(test)]
#[path = "run_tests.rs"]
mod tests;

/// The run's reports as line RG item X7 sorts them (`report::query_bioseq::FoundWriters`);
/// `subject_records`: a `-subject` run, whose archive is the `-subject` archive
/// (`FoundWriter::SubjectArchive`, line RG-XT item X7-6).
fn found_writers(
    output_formats: &[BlastnOutputFormat],
    subject_records: bool,
) -> crate::report::query_bioseq::FoundWriters<'static> {
    crate::report::query_bioseq::FoundWriters {
        program: crate::blastinput::app::Program::Blastn,
        writers: output_formats
            .iter()
            .map(|format| match format {
                BlastnOutputFormat::Archive if subject_records => {
                    crate::report::query_bioseq::FoundWriter::SubjectArchive
                }
                format => format.found_writer(),
            })
            .collect(),
        search_reads: crate::report::query_bioseq::SearchReads::None,
        finds: crate::report::query_bioseq::WrittenFinds::All,
        alone: false,
        split: false,
    }
}
