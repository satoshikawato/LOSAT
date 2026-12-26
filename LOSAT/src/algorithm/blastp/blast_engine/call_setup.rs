//! The setup of a BLASTP call before its search (`run_call`, from its requested formats to the
//! shape of its scan): the reports that the call's formats ask for (`requested_reports`), the
//! queries' IDs, titles and lengths (`query_meta`), the query frames (`query_frames_of`), the
//! encoded subjects and their titles (`call_subjects`), the scoring values and X-drops
//! (`call_scoring`), the query batches, the lookup table and the query contexts (`call_lookup`),
//! the database's extent (`db_extent`), the search spaces (`call_search_spaces`), the cutoffs
//! (`prelim_cutoffs`), the statistics of each subject (`subject_parameters`), the hit lists
//! (`prelim_sinks`) and the scan's sizes (`scan_shape`). Each function is the statements of
//! `run_call` at its place, in their order; `run_call` calls them once each, in that order, with
//! its clocks and refusals between them, and its `?` passes their errors on.
//!
//! NCBI sets a search up in one function, the query data first, then the score block and the
//! lookup table:
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_aux_priv.cpp:132-136
//!
//! This module is a child of `blast_engine` for the private items of that file it reads
//! (`BlastpReport`, `BlastpRanges`, `BlastpReports`, `PrelimOnly`, `BlastpRuntimeLookup`,
//! `BlastpContextLookupBounds`, the format kinds' functions, the query frames' and subjects'
//! encoders, the lookup builders, `x_prelim_block_plan`, `BlastpPrelimCutoffs`,
//! `BlastpSubjectParameters`, the cutoffs', search spaces' and scan's functions) and its sibling
//! modules `database`, `psi_round`, `pssm_hooks`, `rps_hooks`, `x_ih_pool`,
//! `x_lookup_ahead`, `x_soft_subject` and `x_subject_meta`.

use std::borrow::Cow;
use std::ops::Range;
use std::sync::Arc;

use anyhow::{Context, Result};

use super::database::BlastpDatabase;
use super::x_lookup_ahead::{XAheadBlock, XAheadLookup};
use super::x_subject_meta::XSubjectMeta;
// `compute_blosum62_ideal_karlin_params` is `blast_engine`'s import (from `stats`), which only this
// module reads.
use super::{
    blastp_aa_lookup, blastp_aa_lookup_on_block_spare, blastp_compressed_lookup,
    blastp_concatenated_query_length, blastp_context_lookup_bounds, blastp_is_archive,
    blastp_is_xml, blastp_offset_array_size, blastp_prelim_cutoffs, blastp_prelim_cutoffs_of,
    blastp_prelim_evalue, blastp_preliminary_cutoff_subject_length, blastp_query_anchored_view,
    blastp_query_frames_marked, blastp_seqalign_format, blastp_text_format,
    blastp_x_dropoff_init_for_context, blastp_xml2_kind, build_blastp_concatenated_query,
    build_redone_match_heaps, compute_blosum62_ideal_karlin_params, compute_diag_table_shape,
    database, prepare_blastp_subjects_preserving_order, psi_round, pssm_hooks, rps_hooks,
    split_option_space, x_blocks_contexts, x_ih_pool, x_lookup_ahead, x_prelim_block_plan,
    x_soft_subject, BlastpContextLookupBounds, BlastpPrelimCutoffs, BlastpRanges, BlastpReport,
    BlastpReports, BlastpRuntimeLookup, BlastpSubjectParameters, BlastpSumStats, CallTableWords,
    PrelimFilter, PrelimOnly,
};
use crate::algorithm::blastp::args::{
    BlastpCompositionMode, BlastpLookupTableType, ResolvedBlastpArgs,
};
use crate::algorithm::blastp::encoding::EncodedProtein;
use crate::algorithm::blastp::hsp::{BlastCompoHeap, BlastpHitList};
use crate::algorithm::blastp::x_prelim_compact::{x_expanded_lists, XPrelimHsp};
use crate::algorithm::blastp::{tabular, x_query_blocks, x_seed_fused, x_ungapped_sent};
use crate::algorithm::tblastx::lookup::compressed::x_clut_direct::x_bpclut_on;
use crate::algorithm::tblastx::lookup::QueryContext;
use crate::algorithm::tblastx::translation::QueryFrame;
use crate::api::local_blast::ReportOutputs;
use crate::blastinput::fasta_reader::FastaRecord;
use crate::blastinput::seq_range::RangedBatch;
use crate::config::ScoringMatrix;
use crate::report::record::ReportNeeds;
use crate::report::OutputFormat;
use crate::stats::search_space::SearchSpace;
use crate::stats::setup::SearchSpaceOverflow;
use crate::stats::{
    lookup_protein_gumbel_params, lookup_protein_params, lookup_protein_params_ungapped,
    BlastGumbelBlk, KarlinParams,
};
use crate::utils::threading::SearchPool;

/// What `query_frames_of`, `call_subjects` and `call_lookup` read of `search_call`: each field is
/// `search_call`'s value of the same name, by reference where it is not `Copy` (`subject_records`
/// are those of a FASTA subject set, none for a database; `x_block_inputs` are a query block's
/// subjects, query frames and subject scan ranges, LOSAT_X_BPQBLOCK). `'a` is the lifetime of
/// what the query frames and the subjects borrow, which the search hands on (`SearchedCall`); `'s`
/// that of what the search reads only (`args`, `prelim`, `ranges`, `reports`), whose borrow ends
/// with the last call.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/api/prelim_stage.cpp:132-134
pub(super) struct CallSetup<'s, 'a> {
    pub(super) args: &'s ResolvedBlastpArgs,
    pub(super) query_records: &'a [FastaRecord],
    pub(super) subject_records: &'a [FastaRecord],
    pub(super) prelim: &'s Option<PrelimOnly<'a>>,
    pub(super) query_chunk: bool,
    #[allow(clippy::type_complexity)]
    pub(super) x_block_inputs: Option<(
        &'a [EncodedProtein],
        &'a [Vec<QueryFrame>],
        Option<&'a [Vec<(i32, i32)>]>,
    )>,
    pub(super) blastp_parallel_pool: &'s SearchPool<'a>,
    #[cfg(all(
        feature = "parallel",
        any(not(target_arch = "wasm32"), feature = "wasm-threads")
    ))]
    pub(super) blastp_num_threads: usize,
    pub(super) ranges: &'s BlastpRanges<'s>,
    pub(super) reports: &'s BlastpReports<'s>,
}

/// The reports that the call's output formats ask for, in the formats' order (`BlastpReport`:
/// each `-outfmt` parsed as the single CLI `-outfmt` is; the query-anchored outfmt 1 to 4 are
/// BLASTP's only), and what they need beyond outfmt 0, 6 and 7 (`ReportNeeds`).
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:2795-2798
pub(super) fn requested_reports(
    args: &ResolvedBlastpArgs,
    outputs: &ReportOutputs<'_>,
) -> Result<(Vec<BlastpReport>, ReportNeeds)> {
    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:2800-2803
    // Each requested output format is parsed exactly as the single CLI `-outfmt` was.
    let requested_formats = outputs
        .formats
        .iter()
        .map(|format| -> Result<BlastpReport> {
            // The tabular reports with a field list or a delimiter, and outfmt 10 and 20.
            if let Some(spec) = tabular::custom_tabular_spec(format.outfmt, args.app) {
                return Ok(BlastpReport::CustomTabular(spec));
            }
            if let Some(serial) = blastp_seqalign_format(format.outfmt) {
                return Ok(BlastpReport::Seqalign(serial));
            }
            if blastp_is_xml(format.outfmt) {
                return Ok(BlastpReport::Xml);
            }
            if blastp_is_archive(format.outfmt) {
                // NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:409-418
                // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1432-1472
                // With `-num_iterations` other than 1, deltablast formats `-show_domain_hits`
                // through `PrintOneResultSet` even for `-outfmt 11`, where `eArchiveFormat`
                // falls through to pairwise formatting (without prolog or epilog).
                if args
                    .domain_formatter
                    .as_deref()
                    .is_some_and(|formatter| !formatter.skip_archive)
                {
                    return Ok(BlastpReport::Pairwise(
                        crate::report::pairwise::PairwiseView::Pairwise,
                    ));
                }
                return Ok(BlastpReport::Archive);
            }
            if let Some(kind) = blastp_xml2_kind(format.outfmt) {
                return Ok(BlastpReport::Xml2(kind));
            }
            // The query-anchored outfmt 1 to 4: BLASTP's (`Program::writes`), rpsblast's (item
            // PS15a-2) and psiblast's (item PS15b-2, each round's section).
            if let Some(view) = blastp_query_anchored_view(format.outfmt) {
                return Ok(BlastpReport::Pairwise(view));
            }
            // Outfmt 0, and outfmt 6 and 7 of the `std` fields and a tab (`custom_tabular_spec`
            // is `None`), their number as NCBI reads it (`blastp_text_format`); the words after
            // outfmt 0's number (the library's value as given) are dropped, as NCBI drops them
            // (`parse_formatting_string`).
            let outfmt = blastp_text_format(format.outfmt).map_err(anyhow::Error::msg)?;
            Ok(match outfmt {
                OutputFormat::Pairwise => {
                    BlastpReport::Pairwise(crate::report::pairwise::PairwiseView::Pairwise)
                }
                _ => BlastpReport::Text(outfmt),
            })
        })
        .collect::<Result<Vec<_>>>()?;
    // What the requested formats need beyond outfmt 0, 6 and 7, decided once for the search
    // (`ReportNeeds`): the engine's positives of the composition-adjusted matches
    // (`engine_positives`). The engine's counts of the HSPs that the pyrrolysine recount
    // changes are kept for every format (`EngineCounts`: the Seq-aligns', which outfmt 0 reads
    // back with `-sorthits` and `-sorthsps`).
    let needs = crate::report::record::ReportNeeds {
        // The archive's Seq-aligns are those of outfmt 8.
        seqalign: requested_formats
            .iter()
            .any(|report| matches!(report, BlastpReport::Seqalign(_) | BlastpReport::Archive)),
    };
    Ok((requested_formats, needs))
}

/// The IDs, titles and lengths of the call's queries by query index, as the reports write them
/// (`query_meta`).
///
/// No NCBI counterpart: NCBI's formatter reads each query's ID, title and length from the
/// query's Bioseq where it writes them; LOSAT makes them once for the call.
pub(super) struct BlastpQueryMeta {
    pub(super) query_ids: Vec<Arc<[u8]>>,
    pub(super) query_titles: Vec<Arc<[u8]>>,
    pub(super) query_lengths: Vec<usize>,
}

/// The IDs, titles and lengths of `query_records` (`BlastpQueryMeta`): the titles and lengths that
/// NCBI writes in each query's preamble, and the query IDs of the tabular formats.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1492-1495
pub(super) fn query_meta(query_records: &[FastaRecord]) -> BlastpQueryMeta {
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:474-504
    // (`s_ReplaceLocalId`)
    // The query ID of the tabular formats is the title's first word, or the local ID
    // (`FastaRecord::shown_id`); the reports write the titles' bytes.
    let query_ids: Vec<Arc<[u8]>> = query_records
        .iter()
        .map(|record| Arc::from(record.shown_id()))
        .collect();
    let query_titles: Vec<Arc<[u8]>> = query_records
        .iter()
        .map(|record| Arc::from(record.query_line().as_ref()))
        .collect();
    let query_lengths: Vec<usize> = query_records
        .iter()
        .map(|record| record.seq().len())
        .collect();
    BlastpQueryMeta {
        query_ids,
        query_titles,
        query_lengths,
    }
}

/// The call's query frames (encoded, with SEG where it applies), owned where the call makes them
/// (so that a call held between its search and its reports keeps them, `SearchedCall`): a query
/// block's from the search of all queries (LOSAT_X_BPQBLOCK, borrowed), those built ahead of the
/// block (LOSAT_X_BPLKPAHEAD, taken from `x_prebuilt`), psiblast's later rounds' (`psi_round`), or
/// the queries' own.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_aux_priv.cpp:149-152
///
/// NCBI masks the queries (SEG) later, when it makes the score block.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/api/setup_factory.cpp:158
pub(super) fn query_frames_of<'a>(
    setup: &CallSetup<'_, 'a>,
    x_prebuilt: &mut Option<XAheadLookup>,
) -> Cow<'a, [Vec<QueryFrame>]> {
    let CallSetup {
        args,
        query_records,
        x_block_inputs,
        ..
    } = *setup;
    match (x_block_inputs, x_prebuilt.as_mut()) {
        // EXPERIMENT (LOSAT_X_BPQBLOCK): a block of the preliminary stage takes its frames from the
        // search of all queries (its records, encoded with the same parameters).
        (Some((_, frames, _)), _) => Cow::Borrowed(frames),
        (None, Some(prebuilt)) => Cow::Owned(prebuilt.take_query_frames()),
        // psiblast's later rounds: the query as the rounds before left it
        // (`psi_round::RoundQuery`).
        (None, None) if psi_round::searched_other_letters(args) => {
            Cow::Owned(psi_round::round_query_frames(args))
        }
        // Diagnostic (LOSAT_TIMING): this call's encoding and SEG go to the common line
        // (utils/xtiming.rs); frames built ahead (LOSAT_X_BPLKPAHEAD) are not marked. No NCBI
        // counterpart.
        (None, None) => Cow::Owned(blastp_query_frames_marked(args, query_records, true)),
    }
}

/// The call's encoded subjects by subject index, the block search's subject IDs and titles
/// (`x_meta`, LOSAT_X_BPQBLOCK) and the subjects' titles as the reports write them
/// (`call_subjects`).
///
/// NCBI reference (598d8ae6): c++/include/algo/blast/api/setup_factory.hpp:337-338
pub(super) struct BlastpCallSubjects<'a> {
    pub(super) subjects: Cow<'a, [EncodedProtein]>,
    pub(super) x_meta: Option<&'a XSubjectMeta>,
    pub(super) subject_titles: std::borrow::Cow<'a, [Arc<[u8]>]>,
}

/// The subjects of a FASTA subject set encoded once, owned where the call encodes them (none for a
/// database, whose sequences are read in blocks; the block search's encoded once for all blocks,
/// LOSAT_X_BPQBLOCK, borrowed), the block search's subject IDs and titles, and the subjects'
/// titles (none for a call of the preliminary stage only).
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/api/seqsrc_query_factory.cpp:101-102
pub(super) fn call_subjects<'a>(setup: &CallSetup<'_, 'a>) -> Result<BlastpCallSubjects<'a>> {
    let CallSetup {
        args,
        subject_records,
        prelim,
        x_block_inputs,
        blastp_parallel_pool,
        #[cfg(all(
            feature = "parallel",
            any(not(target_arch = "wasm32"), feature = "wasm-threads")
        ))]
        blastp_num_threads,
        ..
    } = *setup;
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1411-1426
    // EXPERIMENT (LOSAT_X_BPQBLOCK): the block search encodes the subjects once
    // (`x_query_blocks::XBlockSubjects`), and so does the search of all queries whose preliminary
    // stage runs in blocks (`PrelimOnly::Block`); the same values.
    let subjects: Cow<'a, [EncodedProtein]> = if let Some(encoded) = x_block_inputs
        .map(|(subjects, _, _)| subjects)
        .or_else(|| x_query_blocks::x_block_subjects(blastp_parallel_pool, subject_records))
    {
        Cow::Borrowed(encoded)
    } else {
        #[cfg(all(
            feature = "parallel",
            any(not(target_arch = "wasm32"), feature = "wasm-threads")
        ))]
        let prepared_subjects = prepare_blastp_subjects_preserving_order(
            subject_records,
            args.num_threads,
            blastp_num_threads,
            blastp_parallel_pool,
        )?;
        #[cfg(any(
            not(feature = "parallel"),
            all(target_arch = "wasm32", not(feature = "wasm-threads"))
        ))]
        let prepared_subjects =
            prepare_blastp_subjects_preserving_order(subject_records, args.num_threads)?;
        Cow::Owned(
            prepared_subjects
                .into_iter()
                .map(|prepared_subject| prepared_subject.encoded)
                .collect(),
        )
    };
    // The subjects' titles by subject index, as the reports write them. EXPERIMENT
    // (LOSAT_X_BPQBLOCK): the block search's titles and tabular IDs, made once for all blocks
    // (`blast_engine/x_subject_meta.rs`); the same values, borrowed.
    let x_meta = x_query_blocks::x_block_subject_meta(blastp_parallel_pool, subject_records);
    let subject_titles: std::borrow::Cow<'_, [Arc<[u8]>]> = match x_meta {
        // A call of the preliminary stage only (`PrelimOnly`) writes no report.
        _ if prelim.is_some() => std::borrow::Cow::Owned(Vec::new()),
        Some(meta) => std::borrow::Cow::Borrowed(meta.titles()),
        None => std::borrow::Cow::Owned(
            subject_records
                .iter()
                .map(|record| Arc::from(record.title()))
                .collect(),
        ),
    };
    Ok(BlastpCallSubjects {
        subjects,
        x_meta,
        subject_titles,
    })
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_setup.c:766-769
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:1833-1839
/// The one owner of the Karlin block of the search's statistics for a context (decision D3 of
/// task O4b): the call's shared gapped block (`shared`: the matrix's gap costs row) in a gapped
/// search, and in an ungapped one the context's own `kbp_std` (`QueryContext::karlin_params`, with
/// the matrix's ungapped alpha and beta, `call_lookup`). The effective lengths, the cutoffs and
/// the XML statistics of the call read it here; the preliminary E-values, the bit scores and the
/// footer of an ungapped search (`prelim_kernel::ungapped_subject`, `traceback::UngappedFinish`,
/// the report's `ungapped_karlin`) read `ctx.karlin_params` themselves, which is the same block.
///
/// The selection is made once for a call by the caller of a per-subject or per-context loop:
/// `block_of` takes it as a constant, so the loops of a gapped search read `shared` as they did
/// before `-ungapped` (`subject_parameters`, `blastp_prelim_cutoffs`).
pub(super) fn context_block<'b>(
    args: &ResolvedBlastpArgs,
    shared: &'b KarlinParams,
    ctx: &'b QueryContext,
) -> &'b KarlinParams {
    if args.ungapped {
        block_of::<true>(shared, ctx)
    } else {
        block_of::<false>(shared, ctx)
    }
}

/// `context_block` for a search whose mode is known at compile time (`UNGAPPED` is
/// `args.ungapped`): the block that a loop of one mode reads, without a test of the mode.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:1833-1839 (cited at
/// `context_block`)
#[inline(always)]
pub(super) fn block_of<'b, const UNGAPPED: bool>(
    shared: &'b KarlinParams,
    ctx: &'b QueryContext,
) -> &'b KarlinParams {
    if UNGAPPED {
        &ctx.karlin_params
    } else {
        shared
    }
}

/// The call's ideal ungapped Lambda (the redo's), its matrix's gapped Karlin-Altschul parameters
/// and its gapped X-drops in raw score, preliminary and final (`call_scoring`).
///
/// NCBI reference (598d8ae6): c++/include/algo/blast/api/setup_factory.hpp:324-325
pub(super) struct BlastpScoring {
    pub(super) ideal_ungapped_lambda: f64,
    pub(super) gapped_params: KarlinParams,
    pub(super) x_drop_gapped: i32,
    pub(super) x_drop_gapped_final: i32,
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_setup.c:517-527
/// The matrix's gapped Karlin block for the gap costs of `args`, or none for an ungapped search:
/// NCBI makes no `kbp_gap` for it and does not read its gap costs, which therefore need not be in
/// the matrix's table (`lookup_protein_params` stops for costs outside it). The owner for the
/// search (`call_scoring`) and for the reports of a run without a query batch
/// (`write_reports_without_queries`).
pub(super) fn gapped_block(args: &ResolvedBlastpArgs) -> Option<KarlinParams> {
    (!args.ungapped).then(|| lookup_protein_params(&args.scoring))
}

/// The call's `BlastpScoring` of `args`, with the refusal of an X-drop that NCBI's gapped kernels
/// cannot size before the search.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_parameters.c:422-424
pub(super) fn call_scoring(args: &ResolvedBlastpArgs) -> Result<BlastpScoring> {
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_stat.c:2832-2852
    // BLOSUM62's block is computed once per process; another matrix's is the one its lookup
    // table's query preparation computes (`ideal_karlin_params_of`). The redo reads its λ only.
    let ideal_ungapped_lambda = if args.scoring.matrix == ScoringMatrix::Blosum62 {
        compute_blosum62_ideal_karlin_params()
            .map_err(anyhow::Error::msg)
            .context("failed to calculate NCBI blastp kbp_ideal parameters")?
            .lambda
    } else {
        crate::algorithm::tblastx::lookup::ideal_karlin_params_of(args.scoring.matrix).lambda
    };
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:1833-1839
    // An ungapped search has no gapped Karlin block (`-gapopen` and `-gapextend` are ignored,
    // blast_setup.c:517-527), and so no gapped X-drops: its statistics are those of each
    // context's own block (`context_block`).
    let Some(gapped_params) = gapped_block(args) else {
        return Ok(BlastpScoring {
            ideal_ungapped_lambda,
            gapped_params: KarlinParams::default(),
            x_drop_gapped: 0,
            x_drop_gapped_final: 0,
        });
    };
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_parameters.c:457-463
    // The X-drops in bits are `-xdrop_gap` and `-xdrop_gap_final` or BLASTP's defaults
    // (`ResolvedBlastpArgs`), converted as the protein programs convert them (`core::x_drop`); the
    // contexts of a batch share the matrix's gapped Lambda, the smallest one. An X-drop that NCBI's
    // gapped kernels cannot size is refused before the search.
    let x_drop_bits = (args.x_drop_gapped_bits, args.x_drop_final_bits);
    let (x_drop_gapped, x_drop_gapped_final) =
        crate::core::x_drop::gapped_x_dropoffs(x_drop_bits.0, x_drop_bits.1, gapped_params.lambda);
    // The final X-drop reaches the unscaled `ALIGN_EX` only at mode 0: the ordinary traceback, or
    // the Smith-Waterman redo at scale 1 (`sw_c0`), after IDENTITY's reset too. A PSSM
    // search converts its X-drops with the PSSM's Lambda and checks them there
    // (`pssm_hooks::pssm_prelim`).
    if !args.ungapped && args.psi_search.is_none() {
        crate::core::x_drop::check_gapped_x_dropoffs(
            args.program_name(),
            x_drop_bits,
            (x_drop_gapped, x_drop_gapped_final),
            (args.scoring.gap_open, args.scoring.gap_extend),
            args.comp_based_stats.mode == BlastpCompositionMode::NoCompositionBasedStats
                || args.rps_search.is_some(),
        )?;
    }
    Ok(BlastpScoring {
        ideal_ungapped_lambda,
        gapped_params,
        x_drop_gapped,
        x_drop_gapped_final,
    })
}

/// The call's query batches and its plan of query blocks (LOSAT_X_BPQBLOCK), its lookup table and
/// query contexts, the contexts' length bounds, the concatenated query, the context of each query
/// offset, which queries are valid and which batches are not searched (`call_lookup`).
///
/// NCBI reference (598d8ae6): c++/include/algo/blast/api/setup_factory.hpp:327-329
pub(super) struct BlastpCallLookup {
    pub(super) query_batches: Vec<RangedBatch>,
    pub(super) x_blocks: Option<Vec<Range<usize>>>,
    pub(super) tiles: Option<Vec<Range<usize>>>,
    pub(super) lookup: BlastpRuntimeLookup,
    pub(super) contexts: Vec<QueryContext>,
    pub(super) context_lookup_bounds: BlastpContextLookupBounds,
    pub(super) concatenated_query: Vec<u8>,
    pub(super) x_context_table: x_seed_fused::XContextTable,
    pub(super) query_valid: Vec<bool>,
    pub(super) query_batch_skipped: Vec<bool>,
}

/// The call's `BlastpCallLookup`: its query batches and block plan, then its lookup table and
/// contexts (rpsblast's contexts for the database's table, psiblast's PSSM table, a block plan's
/// contexts, the table of `-lookup_table_type`, or one built ahead of the block,
/// LOSAT_X_BPLKPAHEAD, taken from `x_prebuilt`), after which the build of the next block's table
/// starts (`x_ahead`), then the bounds, the concatenated query and the context table, and the
/// queries' validity.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/lookup_wrap.c:47-53
pub(super) fn call_lookup(
    database_search: bool,
    setup: &CallSetup<'_, '_>,
    query_frames: &[Vec<QueryFrame>],
    query_lengths: &[usize],
    x_prebuilt: &mut Option<XAheadLookup>,
    x_ahead: &XAheadBlock<'_>,
) -> Result<BlastpCallLookup> {
    let CallSetup {
        args,
        query_records,
        prelim,
        query_chunk,
        blastp_parallel_pool,
        ranges,
        reports,
        ..
    } = *setup;
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/deltablast.cpp:195-215
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/split_query_aux_priv.cpp:86-93
    // deltablast's domain search (`PrelimOnly::Domain`) searches the queries of its call as one
    // batch: `CLocalBlast` of the deltablast batch's query factory, which no reader cuts and
    // RPS-BLAST never splits.
    let batch_size = match prelim {
        Some(PrelimOnly::Domain { .. }) => u32::MAX,
        _ => args.query_batch_size()?,
    };
    // The batches count whole records (`seq_range::QueryInput::batches`); the batches
    // here are those that NCBI searches (`read_query_batches`).
    let query_batches = ranges.query_input.batches(batch_size);
    // EXPERIMENT (LOSAT_X_BPQBLOCK): the preliminary stage of the search of all queries in blocks of
    // whole batches, each block a call of its own with its own lookup table (`PrelimOnly::Block`,
    // `x_prelim_block_plan`); `None`: one table for all queries. Planned only by the search of all
    // queries (`BlastpReports::x_plan_blocks`).
    let x_blocks = if prelim.is_none()
        && reports.x_plan_blocks
        && args.phi.is_none()
        && x_prebuilt.is_none()
    {
        x_prelim_block_plan(
            args,
            query_records,
            ranges.query_input,
            batch_size,
            blastp_parallel_pool,
        )
    } else {
        None
    };
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_stat.c:2746-2748
    // Exact blastp (`AaLookupTable`) builds no compressed table: LOSAT_X_BPCLUT does not act.
    if matches!(args.lookup_table_type, BlastpLookupTableType::AaLookupTable) && x_bpclut_on() {
        crate::utils::xreach::x_reach!("LOSAT_X_BPCLUT", false);
    }
    // Opt-in experiment. Keep the block's contexts but avoid building an extra full table.
    // The decision is made before any lookup is built. Other paths are left in place.
    #[cfg(all(feature = "parallel", not(target_arch = "wasm32")))]
    let tiles = if database_search
        && prelim.is_none()
        && x_blocks.is_none()
        && !query_chunk
        && x_prebuilt.is_none()
        && !x_lookup_ahead::x_bp_lkp_ahead()
    {
        super::database::x_db_keep::tiles::plan(args, &query_batches, query_lengths)
    } else {
        if std::env::var_os("LOSAT_SEED_MODE").is_some()
            && std::env::var_os("LOSAT_TILE_STATS").is_some()
        {
            eprintln!("[FALLBACK] reason=database_or_plan_or_lookahead q={} database={} chunk={} blocks={} ahead={}",
                query_lengths.len(),database_search,query_chunk,x_blocks.is_some(),x_lookup_ahead::x_bp_lkp_ahead());
        }
        None
    };
    #[cfg(not(all(feature = "parallel", not(target_arch = "wasm32"))))]
    let tiles: Option<Vec<Range<usize>>> = {
        let _ = database_search;
        None
    };
    let (lookup, mut contexts) = match args.lookup_table_type {
        // rpsblast: the queries' contexts; the search scans with the database's prebuilt table
        // (`rps_hooks::rps_contexts`).
        _ if args.rps_search.is_some() => rps_hooks::rps_contexts(args, query_frames),
        // psiblast `-in_pssm`: the lookup table of the PSSM (`pssm_hooks::pssm_lookup`).
        _ if args.psi_search.is_some() => pssm_hooks::pssm_lookup(args, query_frames),
        // psiblast `-phi_pattern`: the contexts, no word table (`phi_hooks::phi_lookup`).
        _ if args.phi.is_some() => super::phi_hooks::phi_lookup(args, query_frames),
        // EXPERIMENT (LOSAT_X_BPQBLOCK): the preliminary stage in blocks (`x_blocks`): each block
        // builds its own table; this call has the contexts of all queries (`x_blocks_contexts`).
        _ if x_blocks.is_some() || tiles.is_some() => {
            x_blocks_contexts(args, query_frames, blastp_parallel_pool)
        }
        // `blastp_aa_lookup`. EXPERIMENT (LOSAT_X_BPLKPAHEAD): or the table and contexts built
        // ahead of this block by the same call on the block search's spare vectors
        // (`blast_engine/x_lookup_ahead.rs`). EXPERIMENT (LOSAT_X_BPLKREUSE): or, where nothing is
        // built ahead, built here on the vectors of the block before
        // (`x_query_blocks::x_bp_aa_block_spare`).
        // The table holds the words of the queries of the batches that NCBI does not split
        // (`CallTableWords`).
        BlastpLookupTableType::AaLookupTable => match x_prebuilt.take() {
            Some(prebuilt) => x_lookup_ahead::x_use_prebuilt(prebuilt),
            None => {
                // An unreadable CHUNK_SIZE or OVERLAP_CHUNK_SIZE: the table of every query, and
                // the error where the search meets it (`split_steps::first_batch_setup`).
                let words = CallTableWords::of(args, &query_batches, query_lengths, query_chunk)
                    .unwrap_or_default();
                match x_query_blocks::x_bp_aa_block_spare(blastp_parallel_pool) {
                    Some(spare) => blastp_aa_lookup_on_block_spare(
                        args,
                        query_frames,
                        words.words(),
                        spare,
                        query_chunk,
                        blastp_parallel_pool,
                    ),
                    None => blastp_aa_lookup(
                        args,
                        query_frames,
                        words.words(),
                        query_chunk,
                        blastp_parallel_pool,
                    ),
                }
            }
        },
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:1349-1354
        // `blastp_compressed_lookup`. EXPERIMENT (LOSAT_X_BPLKPAHEAD): or the table and contexts built
        // ahead of this block by the same calls (`blast_engine/x_lookup_ahead.rs`).
        BlastpLookupTableType::CompressedAaLookupTable => match x_prebuilt.take() {
            Some(prebuilt) => x_lookup_ahead::x_use_prebuilt(prebuilt),
            None => blastp_compressed_lookup(
                args,
                query_frames,
                &query_batches,
                query_lengths,
                blastp_parallel_pool,
                if query_chunk {
                    x_query_blocks::XLookupFor::QueryChunk
                } else {
                    x_query_blocks::XLookupFor::Search
                },
                if query_chunk {
                    0
                } else {
                    x_query_blocks::x_block_appends(blastp_parallel_pool, query_records)
                },
            )?,
        },
    };
    // EXPERIMENT (LOSAT_X_BPLKPAHEAD): this block's table is ready; the build of the next block's
    // starts now, on the pool, beside this block's search (`blast_engine/x_lookup_ahead.rs`). Where a
    // searched batch is split, blastp-fast's starts at the block's last table, its last chunk's
    // (`XAheadBlock::x_last_table`).
    if x_ahead.x_starts_at_own_table(
        CallTableWords::of(args, &query_batches, query_lengths, query_chunk)
            .is_ok_and(|words| words.splits()),
    ) {
        x_ahead.lookup_ready(&lookup);
    }
    let context_lookup_bounds = blastp_context_lookup_bounds(&contexts);
    // EXPERIMENT (LOSAT_X_BPQBLOCK): with the preliminary stage in blocks (`x_blocks`) this call
    // scans no subject (each block's call makes its own query and table), so it makes neither
    // the concatenated query nor the context table (both empty).
    let x_scans = x_blocks.is_none() && tiles.is_none();
    let concatenated_query = if x_scans {
        build_blastp_concatenated_query(&contexts)
    } else {
        Vec::new()
    };
    // The context of every query offset, for the candidates of the fused seed loop (the binary
    // search gives the same index).
    // No NCBI counterpart: a table of BSearchContextInfo's results; it does not change any value
    // NCBI computes.
    let x_context_table = {
        let frame_bases: Vec<i32> = if x_scans {
            contexts.iter().map(|ctx| ctx.frame_base).collect()
        } else {
            Vec::new()
        };
        x_seed_fused::XContextTable::new(&frame_bases, concatenated_query.len())
    };
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/local_blast.cpp:177-180
    // A query whose Karlin-Altschul parameters cannot be computed is invalid
    // (`is_valid`); a query batch (`GetQueryBatchSize`) of invalid queries only is not
    // searched, and its reports show -1 parameters.
    //
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_setup_cxx.cpp:632-640
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_stat.c:2771-2772
    // A query without letters (`Sequence contains no data`, blast_setup.hpp:190-198) is
    // invalidated when the queries are set up, before its Karlin-Altschul parameters would
    // be computed: it is never searched and has no message of its own about them.
    for context in &mut contexts {
        if context.aa_len == 0 {
            context.is_valid = false;
        }
    }
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_stat.c:3128-3130
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_setup.c:814-819
    // An ungapped search's effective lengths use each context's own block (`context_block`) with
    // the matrix's ungapped alpha and beta, the first row of its table (the contexts' blocks hold
    // their lambda, K and H only).
    if args.ungapped {
        let ungapped = lookup_protein_params_ungapped(args.scoring.matrix);
        for context in &mut contexts {
            context.karlin_params.alpha = ungapped.alpha;
            context.karlin_params.beta = ungapped.beta;
        }
    }
    let mut query_valid = vec![true; query_records.len()];
    for context in &contexts {
        if !context.is_valid {
            query_valid[context.q_idx as usize] = false;
        }
    }
    let mut query_batch_skipped = vec![false; query_records.len()];
    for batch in &query_batches {
        let range = batch.searched.clone();
        let skipped = query_valid[range.clone()].iter().all(|valid| !valid);
        for flag in &mut query_batch_skipped[range] {
            *flag = skipped;
        }
    }
    Ok(BlastpCallLookup {
        tiles,
        query_batches,
        x_blocks,
        lookup,
        contexts,
        context_lookup_bounds,
        concatenated_query,
        x_context_table,
        query_valid,
        query_batch_skipped,
    })
}

/// The database's extent (`db_extent`): its total length, whether the traceback sorts the
/// results, the gapped Gumbel block (none with `-old_fsc`), the number of subjects, the length of
/// the effective lengths and the shortest subject length of the cutoffs (`min_subject_length`).
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_setup.c:904-906
pub(super) struct BlastpDbExtent<'a> {
    /// NCBI's `Int8` (`BlastpDatabase::total_letters`, or the sum of the subject set's records).
    pub(super) total_db_len: i64,
    pub(super) sorts_results: bool,
    pub(super) gapped_gumbel: Option<BlastGumbelBlk>,
    pub(super) num_subjects: i32,
    pub(super) eff_db_length: i64,
    pub(super) cutoff_subject_length: i32,
    /// The setup's own total and number of sequences, which its average divides
    /// (`BLAST_GapAlignSetUp`): `total_db_len` and `num_subjects`, or an RPS search's first unit's
    /// without `x_AdjustDbSize`'s `DbSeqNum`.
    pub(super) setup_numbers: (i64, i32),
    /// rpsblast: the search units of the database (`rps_hooks::with_units`, line RG D1a-4), whose
    /// first unit's numbers these are (`rps_hooks::RpsSetup`) and whose search reads each unit's.
    pub(super) rps_units: Option<&'a crate::algorithm::rps_search::volumes::RpsUnits>,
}

/// The call's `BlastpDbExtent` (`database` none: the FASTA subject set `subjects`); `run_call`
/// checks the setup's count and average subject length after it (`setup_fails`; the average's
/// error writes NCBI's prolog first).
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_setup.c:888-889
pub(super) fn db_extent<'a>(
    args: &ResolvedBlastpArgs,
    database: Option<&'a BlastpDatabase>,
    subjects: &[EncodedProtein],
) -> Result<BlastpDbExtent<'a>> {
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_setup.c:766-769
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/seqsrc_seqdb.cpp:182-187
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/seqsrc_multiseq.cpp:175-181
    // The total length of a database is the one of its index files, not a sum over
    // sequences read; NCBI's `Int8` on every target (an alias file's `LENGTH` is not bounded by
    // the letters LOSAT holds). A subject set's lengths are in memory (at most `isize::MAX`).
    let total_db_len = match database {
        None => subjects
            .iter()
            .map(|subject| subject.aa_len as i64)
            .sum::<i64>(),
        Some(database) => database.total_letters(),
    };
    // rpsblast: the search units of the database (`rps_hooks::with_units`, line RG D1a-4), whose
    // first unit's numbers the set-up reads in place of the database's (`rps_hooks::RpsSetup`).
    let rps_units = database
        .filter(|_| args.rps_search.is_some())
        .and_then(BlastpDatabase::rps_units);
    let rps_setup = rps_units.map(rps_hooks::RpsSetup::of);
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_setup.c:914-921
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_setup.c:913-923
    // `-dbsize` (any value but 0) replaces the total length in the Gumbel block. A database's
    // length is the setup's total before its fallback to the length of OID 0
    // (`DbStatistics::gumbel_db_length`): 0 for a `LENGTH` of 0, negative for one of 2^63 or
    // more, where every Spouge e-value is negative (written 0; line RG D1a-3).
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_traceback.c:1768-1772 (cited at
    // `DbStatistics::sorts_results`): whether the traceback sorts the results at its end. A
    // FASTA subject set that finds hits has letters.
    // (RPS-BLAST's traceback sorts before its filters whatever the length, blast_traceback.c:1306,
    // in the RPS engine, `rps_search::traceback`; after them it follows this gate too, one volume
    // with the `-db` name's length: `RpsUnit::sorts_results`.)
    let sorts_results = database.is_none_or(|database| database.statistics().sorts_results());
    let gumbel_db_length = if let Some(rps) = &rps_setup {
        rps.gumbel_db_length
    } else if args.dbsize != 0 {
        args.dbsize
    } else {
        database.map_or(total_db_len, |database| {
            database.statistics().gumbel_db_length
        })
    };
    let gapped_gumbel = if args.has_gumbel() {
        Some(
            lookup_protein_gumbel_params(&args.scoring, gumbel_db_length)
                .context("missing NCBI gumbel parameters for supported blastp scoring")?,
        )
    } else {
        None
    };
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/seqsrc_seqdb.cpp:163-168
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_setup.c:925-938 (`BLAST_GapAlignSetUp`)
    // A subject set of no letters at all (every record empty) is not a database search to
    // NCBI: it counts one sequence, whatever the number of records (visible only with
    // `-dbsize`, the effective search space of the XML statistics and the outfmt 0 footer).
    // NCBI's `Int4`: negative for an alias file's negative `NSEQ` or one of 2^31 or more.
    let num_subjects: i32 = match database {
        None if total_db_len == 0 => 1,
        None => i32::try_from(subjects.len().max(1)).unwrap_or(i32::MAX),
        Some(database) => rps_setup.map_or_else(
            || database.statistics_num_sequences(),
            |rps| rps.eff_num_seqs,
        ),
    };
    // The setup's own total and count, which its average divides (`BLAST_GapAlignSetUp`; an RPS
    // search's first unit's, without `x_AdjustDbSize`'s `DbSeqNum`).
    let (setup_total, setup_count) = rps_setup.map_or((total_db_len, num_subjects), |rps| {
        (rps.setup_total, rps.setup_count)
    });
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_setup.c:716-721
    // `-dbsize` above 0 replaces the total length behind the effective lengths.
    let eff_db_length: i64 = if let Some(rps) = &rps_setup {
        rps.eff_db_length
    } else if args.dbsize > 0 {
        args.dbsize
    } else {
        total_db_len
    };
    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbimpl.cpp:128-136
    // A database answers `BLAST_SEQSRC_MINLENGTH` (10) for its shortest sequence (an
    // index file stores none, and the alias key `MIN_SEQ_LENGTH` is rejected by the
    // reader), whatever its sequences are, unless a list made NCBI scan its totals (then
    // the scanned shortest length, line DI-8); a FASTA subject set answers its real minimum,
    // raised to 10.
    // NCBI's `min_subject_length` (c++/src/algo/blast/core/blast_setup.c:969-976, cited at its check in `run_call`),
    // which the hit-saving parameters read: the shortest length with the Gumbel block, else
    // (`-searchsp`, `OLD_FSC`) the statistics' average, which only psiblast's `-sum_stats true`
    // reads (its cutoff, `sum_stats_hit_cutoffs`; the cutoffs without the block read the search
    // space).
    let cutoff_subject_length = match (database, gapped_gumbel.is_some()) {
        // `setup_subject_length` without the block: the average as NCBI's `Int4` (0 where it is
        // 0 or the count is 0, which `setup_fails` refuses for a search: `check_setup_count`).
        (_, false) => {
            crate::stats::setup::setup_subject_length(setup_total, setup_count, None).unwrap_or(0)
        }
        (None, true) => blastp_preliminary_cutoff_subject_length(subjects),
        (Some(database), true) => {
            rps_setup.map_or_else(|| database.cutoff_subject_length(), |rps| rps.min_length)
        }
    };
    Ok(BlastpDbExtent {
        total_db_len,
        sorts_results,
        gapped_gumbel,
        num_subjects,
        eff_db_length,
        cutoff_subject_length,
        setup_numbers: (setup_total, setup_count),
        rps_units,
    })
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/local_blast.cpp:177-180
// (`CBlastPrelimSearch::CheckInternalData`, api/prelim_stage.cpp:322-327, is
// `BlastScoreBlkCheck`, core/blast_stat.c:853-877: 1 where no context has a Karlin block, so a
// batch without a valid query never reaches `BLAST_GapAlignSetUp`, core/blast_setup.c:969-975,
// whose average divides by the count.)
/// Whether LOSAT refuses a setup that divides by 0 sequences (`check_setup_count`): without the
/// Gumbel block (`!has_gumbel`: `-searchsp`, `OLD_FSC`, an ungapped search) NCBI's shortest subject
/// length is the statistics' average (blast_setup.c:975, cited at `setup_fails`), whose division
/// by a count of 0 crashes (SIGFPE, DECISIONS 14 of line RG; the one test of every program,
/// `common::database::setup_count_refused`). `setup_numbers` are the setup's total and count of the
/// search (`BlastpDbExtent::setup_numbers`): a database's statistics' numbers, whose count is 0
/// where they read 0 sequences of a positive total, or an RPS search's first unit's, which is the
/// one unit that can count 0 (`RpsUnit::check_setup_count`: a unit of one volume with an alias
/// file's `NSEQ 0`; the bare volumes of several count their profiles), so this one test is every
/// unit's (review D of line RG D1a-4, N2). Where the total is not positive NCBI counts 1
/// (blast_setup.c:929-937, cited at `SeqDb::statistics_total_length`): a database whose statistics
/// count 0 of no letters has no OID 0 to read, NCBI's failed read, which `run_call` reports before
/// this test (`SeqDb::first_oid_read_fails`); a FASTA subject set counts at least 1 (`db_extent`),
/// so only a database search reaches 0 (review E of D1a-4, N2). The one test of the refusal:
/// `check_setup_count` makes it in the call, after the reports of the batches before the call's
/// first searched batch, where NCBI crashes (`split_steps::first_batch_setup`, line RG item
/// bp-SF1), and the block search (`x_query_block_plan`) leaves a search it would refuse to the call
/// of all queries, the one place of the refusal (review D of D1a-4, SF1).
pub(super) fn setup_count_refused(args: &ResolvedBlastpArgs, setup_numbers: (i64, i32)) -> bool {
    let (setup_total, setup_count) = setup_numbers;
    crate::algorithm::common::database::setup_count_refused(
        setup_total,
        setup_count,
        args.has_gumbel(),
    )
}

/// LOSAT's refusal of `setup_count_refused`. `setup_fails` makes it only where a query of the call
/// is valid: a call of invalid queries only is reported as NCBI reports such a batch (exit 0;
/// review C of line RG D1a-4, MF1: probes e1 and e6). A call is NCBI's query batches of the run
/// (blastp and rpsblast; blastp's block search runs a block of them as a call only where this
/// test passes) or one query's round (psiblast, which searches one query per batch). blastp's,
/// psiblast's and rpsblast's call of every program's refusal (`common::database::check_setup_count`;
/// rpstblastn: `RpsUnit::check_setup_count` per unit in its batches, the same gate).
fn check_setup_count(args: &ResolvedBlastpArgs, setup_numbers: (i64, i32)) -> Result<()> {
    let (setup_total, setup_count) = setup_numbers;
    crate::algorithm::common::database::check_setup_count(
        setup_total,
        setup_count,
        args.has_gumbel(),
        args.program_name(),
    )
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_setup.c:969-980
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_setup.c:982-987 (cited at
// `RpsUnit::setup_error`)
/// NCBI's engine error of the setup of the call's first searched batch, where it fails:
/// `stats::setup::SUBJECT_LENGTH_TOO_SHORT` (`setup_subject_length` of the extent's setup
/// numbers), or rpsblast's error of a unit (`RpsUnits::setup_error`, one owner with rpstblastn's:
/// that length, then the hit-saving parameters of `-sum_stats true`, `RpsSearch::sum_stats`; the
/// first unit's numbers are the set-up's), after LOSAT's refusal of its division by a count of 0
/// (`check_setup_count`): all only where a query of the call is valid (`any_valid`), as NCBI meets
/// them in a batch (`CLocalBlast::Run`, cited at `setup_count_refused`). The checks read the
/// subjects alone.
pub(super) fn setup_fails(
    args: &ResolvedBlastpArgs,
    extent: &BlastpDbExtent<'_>,
    any_valid: bool,
) -> Result<Option<&'static str>> {
    if !any_valid {
        return Ok(None);
    }
    let (setup_total, setup_count) = extent.setup_numbers;
    check_setup_count(args, extent.setup_numbers)?;
    let gumbel = args.has_gumbel();
    Ok(match extent.rps_units {
        Some(units) => units.setup_error(
            gumbel,
            args.rps_search.as_ref().is_some_and(|rps| rps.sum_stats),
            true,
        ),
        None => crate::stats::setup::setup_subject_length(
            setup_total,
            setup_count,
            gumbel.then_some((extent.cutoff_subject_length, false)),
        )
        .is_none()
        .then_some(crate::stats::setup::SUBJECT_LENGTH_TOO_SHORT),
    })
}

/// What `call_search_spaces`, `prelim_cutoffs` and `subject_parameters` read of `run_call`: each
/// field is `run_call`'s value of the same name; the arguments, the contexts and the two Karlin
/// blocks by reference, as `run_call`'s closures read them.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_setup.c:894-895
#[derive(Clone, Copy)]
pub(super) struct CallStatistics<'s> {
    pub(super) args: &'s ResolvedBlastpArgs,
    pub(super) database: Option<&'s BlastpDatabase>,
    pub(super) ranges: &'s BlastpRanges<'s>,
    pub(super) contexts: &'s [QueryContext],
    pub(super) gapped_params: &'s KarlinParams,
    pub(super) gapped_gumbel: &'s Option<BlastGumbelBlk>,
    pub(super) total_db_len: i64,
    pub(super) num_subjects: i32,
    pub(super) eff_db_length: i64,
    pub(super) cutoff_subject_length: i32,
}

/// The call's search spaces (`call_search_spaces`): the setup's of each context and their exact
/// values, whether the preliminary stage computes the statistics of each subject, the option
/// space of a context (which a query chunk's search reads again), the preliminary stage's option
/// spaces where it reads them, and its own spaces where they differ from the setup's.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_setup.c:699-700
pub(super) struct BlastpSearchSpaces<F> {
    pub(super) search_spaces: Vec<SearchSpace>,
    pub(super) exact_search_spaces: Vec<Option<i64>>,
    pub(super) per_subject: bool,
    pub(super) option_space_of: F,
    pub(super) preliminary_option_spaces: Option<Vec<i64>>,
    pub(super) preliminary_spaces: Option<(Vec<SearchSpace>, Vec<Option<i64>>)>,
}

/// The call's `BlastpSearchSpaces`: the setup's spaces, then the database's statistics, the
/// options' spaces and the preliminary stage's own spaces. A space that overflows NCBI's `Int8`
/// (`SearchSpaceOverflow`) is LOSAT's refusal of the first of the call's query batches
/// (`query_batches`) whose setup computes it (`overflow_failure`).
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_setup.c:946-947
pub(super) fn call_search_spaces<'s>(
    statistics: &CallStatistics<'s>,
    query_batches: &[RangedBatch],
) -> Result<BlastpSearchSpaces<impl Fn(&QueryContext) -> Result<i64, SearchSpaceOverflow> + 's>> {
    let CallStatistics {
        args,
        database,
        ranges,
        contexts,
        gapped_params,
        total_db_len,
        num_subjects,
        eff_db_length,
        ..
    } = *statistics;
    // The effective search space of a database or a FASTA subject set is computed in NCBI's
    // `Int8` (`blastp_database_search_space`, the one owner `stats::setup::calc_eff_lengths`).
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_parameters.c:942-944
    // Without the Gumbel block (`!has_gumbel`: `-searchsp`, `OLD_FSC` or an ungapped search) the
    // hit cutoffs read each context's search space, which the exact computation hands them
    // (`exact_search_spaces`; `blastp_cutoff_score_max`).
    let options_searchsp = args.searchsp.unwrap_or(0);
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/prelim_stage.cpp:219-220 (cited at
    // `stats::setup::preliminary_option_space`): the preliminary stage's setup reads the options'
    // search spaces of the statistics before their fallback to OID 0, which differ from the
    // setup's own only for a total length that is not positive, and which the statistics of each
    // subject read too (`DbStatistics::per_subject`, blast_engine.c:1434-1443).
    let statistics = database.map(|database| database.statistics());
    // RPS-BLAST's engine has no loop over subjects (blast_engine.c:1384-1393).
    let per_subject = args.rps_search.is_none() && statistics.is_some_and(|s| s.per_subject());
    let (option_total, option_count) = statistics
        .map_or((total_db_len, num_subjects), |statistics| {
            (statistics.gumbel_db_length, statistics.request_count)
        });
    // The option space of a context of this search's queries (`preliminary_option_space`): 0 for
    // a context that is not valid (its Karlin-Altschul block failed on the query, or it has no
    // letters) unless `-searchsp` gives it.
    let option_space_of = move |ctx: &QueryContext| {
        crate::stats::setup::preliminary_option_space(
            if ctx.is_valid { ctx.aa_len as i64 } else { 0 },
            option_total,
            option_count,
            args.dbsize,
            options_searchsp,
            false,
            context_block(args, gapped_params, ctx),
            args.program_name(),
        )
    };
    // The option spaces of the call's own contexts where the preliminary stage reads them (a
    // query chunk's search reads its batch's, `BlastpRanges::split_search_spaces`).
    let options_read: Option<&dyn Fn(&QueryContext) -> Result<i64, SearchSpaceOverflow>> =
        if (option_total <= 0 && statistics.is_some() || per_subject)
            && ranges.split_search_spaces.is_none()
        {
            Some(&option_space_of)
        } else {
            None
        };
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_setup.c:729-732
    // When every subject is empty, NCBI leaves each query's effective search space and
    // length adjustment at 0 (the outfmt 0 footers print 0).
    let setup_space =
        |context_index: usize, ctx: &QueryContext| -> Result<(SearchSpace, Option<i64>)> {
            // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_setup.c:676-697
            // A query chunk's search takes its batch's search spaces as options
            // (`search_split_query_batches`), by the context's index in the chunk, unless the
            // user's `-searchsp` is set (`SplitQuery_SetEffectiveSearchSpace` leaves it).
            let given_searchsp = match ranges.split_search_spaces {
                Some(batch) => split_option_space(batch, context_index, options_searchsp),
                None => options_searchsp,
            };
            // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_setup.c:729-732
            // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_setup.c:752-761
            // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_setup.c:1112-1115
            // PHI-BLAST (psiblast `-phi_pattern`): the setup's own branch gives each context the
            // database length less the count times its length adjustment, which is the pattern's
            // minimum match length in a batch's first context and 0 in the others; no product of
            // lengths, so no space of a PHI search overflows `Int8` (NCBI 2.17.0 reports a query of
            // 4,970 letters over a length of 2^55, review M4 of line RG item bp-SF1). The pattern's
            // search reads the same value (`phi_search::stats::search_space`).
            if let Some(Ok(pattern)) = args.phi.as_deref() {
                if eff_db_length == 0 && given_searchsp == 0 {
                    let space = SearchSpace {
                        effective_space: 0.0,
                        length_adjustment: 0,
                    };
                    return Ok((space, None));
                }
                let first_of_batch = query_batches
                    .binary_search_by_key(&(ctx.q_idx as usize), |batch| batch.searched.start)
                    .is_ok();
                let length_adjustment = if first_of_batch {
                    pattern.min_match_length
                } else {
                    0
                };
                let space = crate::algorithm::phi_search::stats::search_space(
                    eff_db_length,
                    i64::from(num_subjects),
                    length_adjustment,
                );
                let space_of = SearchSpace {
                    effective_space: space as f64,
                    length_adjustment,
                };
                return Ok((space_of, Some(space)));
            }
            // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_setup.c:778-848
            // NCBI computes nothing for a context that is not valid (its Karlin-Altschul block
            // failed on the query, or it has no letters): its space stays the options' (the
            // `-searchsp` given, else 0) and its length adjustment is 0, for every database
            // length. The same setup serves BLASTP, PSI-BLAST, DELTABLAST and RPSBLAST.
            if !ctx.is_valid {
                let space = SearchSpace {
                    effective_space: given_searchsp as f64,
                    length_adjustment: 0,
                };
                // No exact value where the length of 0 returned before the contexts.
                let exact = (given_searchsp != 0 || eff_db_length != 0).then_some(given_searchsp);
                return Ok((space, exact));
            }
            if given_searchsp != 0 {
                // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_setup.c:826-846
                // The given space is the context's: only its length adjustment is computed.
                let length_adjustment = if ctx.aa_len > 0 {
                    i64::from(crate::stats::setup::length_adjustment(
                        ctx.aa_len as i64,
                        eff_db_length,
                        num_subjects,
                        context_block(args, gapped_params, ctx),
                    ))
                } else {
                    0
                };
                let space = SearchSpace {
                    effective_space: given_searchsp as f64,
                    length_adjustment,
                };
                return Ok((space, Some(given_searchsp)));
            }
            if eff_db_length == 0 {
                let space = SearchSpace {
                    effective_space: 0.0,
                    length_adjustment: 0,
                };
                return Ok((space, None));
            }
            let (space, exact) = database::blastp_database_search_space(
                ctx.aa_len,
                eff_db_length,
                num_subjects,
                context_block(args, gapped_params, ctx),
                args.program_name(),
            )?;
            Ok((space, Some(exact)))
        };
    let mut search_spaces: Vec<SearchSpace> = Vec::with_capacity(contexts.len());
    let mut exact_search_spaces: Vec<Option<i64>> = Vec::with_capacity(contexts.len());
    for (context_index, ctx) in contexts.iter().enumerate() {
        let (space, exact) = match setup_space(context_index, ctx) {
            Ok(space) => space,
            Err(overflow) => {
                return Err(overflow_failure(
                    args,
                    query_batches,
                    &contexts[..context_index],
                    options_read,
                    (ctx, overflow),
                ));
            }
        };
        search_spaces.push(space);
        exact_search_spaces.push(exact);
    }
    // A query chunk's search reads the whole batch's option spaces by its own context index
    // (`BlastpRanges::split_search_spaces`, made by `search_split_query_batches`), as its setup's
    // spaces above do.
    let preliminary_option_spaces: Option<Vec<i64>> =
        if option_total <= 0 && statistics.is_some() || per_subject {
            Some(match ranges.split_search_spaces {
                Some(batch) => (0..contexts.len())
                    .map(|ctx_idx| split_option_space(batch, ctx_idx, options_searchsp))
                    .collect(),
                None => {
                    let mut spaces = Vec::with_capacity(contexts.len());
                    for ctx in contexts {
                        match option_space_of(ctx) {
                            Ok(space) => spaces.push(space),
                            Err(overflow) => {
                                // The setup's spaces of every context fit: the first
                                // overflowing option space is the first failure.
                                return Err(overflow_failure(
                                    args,
                                    query_batches,
                                    &[],
                                    None,
                                    (ctx, overflow.into()),
                                ));
                            }
                        }
                    }
                    spaces
                }
            })
        } else {
            None
        };
    // The preliminary stage's own spaces where they differ from the setup's (a total length that
    // is not positive): the setup's computation with the option spaces.
    let preliminary_spaces: Option<(Vec<SearchSpace>, Vec<Option<i64>>)> =
        match &preliminary_option_spaces {
            // `BLAST_CalcEffLengths` returns before the contexts for a length of 0 without an
            // option space (blast_setup.c:729-732): the setup's spaces stay.
            Some(option_spaces)
                if option_total <= 0
                    && statistics.is_some()
                    && (eff_db_length != 0 || option_spaces.iter().any(|&space| space != 0)) =>
            {
                let mut spaces = search_spaces.clone();
                let mut exact = exact_search_spaces.clone();
                for (ctx_idx, ctx) in contexts.iter().enumerate() {
                    if !ctx.is_valid || ctx.aa_len == 0 {
                        continue;
                    }
                    let lengths = crate::stats::setup::calc_eff_lengths(
                        ctx.aa_len as i64,
                        eff_db_length,
                        num_subjects,
                        context_block(args, gapped_params, ctx),
                        option_spaces[ctx_idx],
                        args.program_name(),
                    )?;
                    spaces[ctx_idx] = SearchSpace {
                        effective_space: lengths.eff_searchsp as f64,
                        length_adjustment: i64::from(lengths.length_adjustment),
                    };
                    exact[ctx_idx] = Some(lengths.eff_searchsp);
                }
                Some((spaces, exact))
            }
            _ => None,
        };
    Ok(BlastpSearchSpaces {
        search_spaces,
        exact_search_spaces,
        per_subject,
        option_space_of,
        preliminary_option_spaces,
        preliminary_spaces,
    })
}

// NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:257-276
// NCBI reference (598d8ae6): c++/src/algo/blast/api/split_query_aux_priv.cpp:178-180
/// LOSAT's refusal of a search space that overflows NCBI's `Int8` (`SearchSpaceOverflow`, the
/// error of `failed`'s context; NCBI's arithmetic wraps, probe p5_big of line RG D1a-3) as the
/// failure of NCBI's query batch whose setup computes it (`split_steps::batch_failure`): NCBI's
/// batch loop has printed the reports of the batches before, whose queries may have hits (line
/// RG item bp-SF1, NCBI 2.17.0 probes of a query batch before one of 4,970 letters over an alias
/// file's `LENGTH` of 2^55). Each batch computes the option spaces of its contexts
/// (`option_space_of`, where the preliminary stage reads them) before its setup's spaces, so the
/// batch is the first that holds a context of `before` (the contexts before `failed`, whose setup
/// spaces fit) with an overflowing option space, or else `failed`'s. On this error path only.
#[cold]
pub(super) fn overflow_failure(
    args: &ResolvedBlastpArgs,
    query_batches: &[RangedBatch],
    before: &[QueryContext],
    option_space_of: Option<&dyn Fn(&QueryContext) -> Result<i64, SearchSpaceOverflow>>,
    failed: (&QueryContext, anyhow::Error),
) -> anyhow::Error {
    let (ctx, error) = option_space_of
        .and_then(|option_space_of| {
            before.iter().find_map(|ctx| {
                option_space_of(ctx)
                    .err()
                    .map(|overflow| (ctx, anyhow::Error::from(overflow)))
            })
        })
        .unwrap_or(failed);
    let query = ctx.q_idx as usize;
    match query_batches
        .iter()
        .find(|batch| batch.searched.contains(&query))
    {
        Some(batch) => super::split_steps::batch_failure(args, batch.searched.start, error),
        None => error,
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/seqsrc_seqdb.cpp:203-209
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1372-1374
/// `BlastSeqSrcGetAvgSeqLen` of the call's subjects, the subject length of the word cutoffs of an
/// ungapped search (`blastp_prelim_cutoffs`): a database's (`SeqDb::average_length`), a FASTA
/// subject set's total over its records (the multi-sequence source's average).
fn average_subject_length(statistics: &CallStatistics<'_>) -> i32 {
    match statistics.database {
        Some(database) => database.statistics().average,
        None => (statistics.total_db_len / i64::from(statistics.num_subjects.max(1))) as i32,
    }
}

/// The preliminary stage's cutoffs (`prelim_cutoffs`): `BlastpPrelimCutoffs`' fields, the smallest
/// hit-saving cutoff of the valid contexts, the size of the hit lists and the preliminary e-value.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_parameters.c:734-738
pub(super) struct BlastpCallCutoffs {
    pub(super) hit_cutoff_scores: Vec<i32>,
    pub(super) word_cutoff_scores: Vec<i32>,
    pub(super) sum_stats: Option<BlastpSumStats>,
    pub(super) hit_cutoff_score_min: i32,
    pub(super) prelim_hitlist_size: usize,
    pub(super) prelim_evalue: f64,
}

/// The call's `BlastpCallCutoffs` with the preliminary stage's exact search spaces.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_setup.c:982-983
pub(super) fn prelim_cutoffs(
    statistics: &CallStatistics<'_>,
    preliminary_exact_spaces: &[Option<i64>],
) -> Result<BlastpCallCutoffs> {
    let CallStatistics {
        args,
        contexts,
        gapped_params,
        gapped_gumbel,
        cutoff_subject_length,
        ..
    } = *statistics;
    // The setup's cutoffs; psiblast's `-sum_stats true` lowers the cutoff of the HSPs a search
    // keeps (`cutoff_score`) to the sum statistics' cutoff where that is smaller, and the
    // preliminary stage links the HSPs of each subject (`BlastpSumStats`). Only an ungapped
    // search's word cutoffs read the sequence source's average subject length.
    let word_subject_length = if args.ungapped {
        average_subject_length(statistics)
    } else {
        cutoff_subject_length
    };
    let BlastpPrelimCutoffs {
        hit_cutoff_scores,
        word_cutoff_scores,
        sum_stats,
    } = blastp_prelim_cutoffs(
        args,
        contexts,
        cutoff_subject_length,
        word_subject_length,
        args.comp_based_stats.mode,
        preliminary_exact_spaces,
        gapped_params,
        gapped_gumbel.as_ref(),
    );
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_parameters.c:979-990
    // `hit_params->cutoff_score_min`, which the redo reads with sum statistics.
    let hit_cutoff_score_min = contexts
        .iter()
        .zip(&hit_cutoff_scores)
        .filter(|(ctx, _)| ctx.is_valid)
        .map(|(_, &cutoff)| cutoff)
        .min()
        .unwrap_or(i32::MAX);

    // Computed without NCBI's `int` overflow (`blastn/hsp.rs` `get_prelim_hitlist_size`).
    let prelim_hitlist_size = crate::algorithm::blastn::hsp::get_prelim_hitlist_size(
        args.max_target_seqs,
        args.comp_based_stats.is_enabled(),
        !args.ungapped,
    );
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_setup.c:1001-1017
    //
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_parameters.c:926-940
    // `params->prelim_evalue` is `evalue` without a Gumbel block (blast_parameters.c:931-935).
    let prelim_evalue = if gapped_gumbel.is_some() {
        blastp_prelim_evalue(args.evalue, args.comp_based_stats.mode)
    } else {
        args.evalue
    };
    Ok(BlastpCallCutoffs {
        hit_cutoff_scores,
        word_cutoff_scores,
        sum_stats,
        hit_cutoff_score_min,
        prelim_hitlist_size,
        prelim_evalue,
    })
}

/// The statistics of one subject at its length (`BlastpSubjectParameters`), from the preliminary
/// stage's option spaces and spaces: `run_call`'s `process_own_subject` calls it once per subject
/// with letters (`per_subject`) and notes its error, an overflow of NCBI's `Int8` search space.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_setup.c:1001-1002
pub(super) fn subject_parameters<'s>(
    statistics: &CallStatistics<'s>,
    preliminary_option_spaces: &'s Option<Vec<i64>>,
    preliminary_search_spaces: &'s [SearchSpace],
    preliminary_exact_spaces: &'s [Option<i64>],
) -> impl Fn(usize) -> Result<BlastpSubjectParameters, SearchSpaceOverflow> + 's {
    // `CallStatistics` holds references and numbers only: the closure keeps its own copy.
    let statistics_of_call = *statistics;
    let args = statistics_of_call.args;
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_setup.c:1015-1025
    // The statistics of one subject (`per_subject`): each context's effective lengths
    // (`stats::setup::subject_eff_lengths`) and, through the setup's own `blastp_prelim_cutoffs`,
    // the hit-saving cutoffs of `BlastHitSavingParametersUpdate` with the subject's length and a
    // composition-based statistics of 0 (no stretch of the
    // e-value: `params->prelim_evalue` is `evalue`, blast_parameters.c:868, 937-938), and the
    // word cutoffs of `BlastInitialWordParametersUpdate` (gapped: the gap trigger, at most the
    // hit-saving cutoff before the sum statistics lower it, `cutoff_score_max`; the X-drops keep
    // their initial values, `x_dropoff_init` is not 0). With psiblast's `-sum_stats true` the
    // subject's sum statistics (`BlastpSumStats` at the subject's length, blast_parameters.c:949-976)
    // lower its hit-saving cutoffs, and the preliminary linking reads the subject's small-gap
    // cutoff (`BlastLinkHSPParametersUpdate`, blast_parameters.c:625-646) and search spaces. The
    // traceback reads the setup's values (blast_traceback.c:1598-1650: it updates its own copy of
    // the query information, which the traceback of a list does not read, and its hit-saving
    // cutoffs, which only the complexity adjustment reads, and links with the traceback's
    // parameters, which no word parameters update).
    // The mode is decided here, once for a subject, outside the loops over the contexts: the
    // instance of a gapped search reads the call's gapped block for every context and the word
    // cutoff's gapped rule, as it did before `-ungapped` (`context_block`, `block_of`).
    move |subject_length: usize| -> Result<
        BlastpSubjectParameters,
        crate::stats::setup::SearchSpaceOverflow,
    > {
        let option_spaces = preliminary_option_spaces
            .as_deref()
            .expect("the statistics of each subject have their preliminary option spaces");
        if args.ungapped {
            one_subject::<true>(
                statistics_of_call,
                option_spaces,
                preliminary_search_spaces,
                preliminary_exact_spaces,
                subject_length,
            )
        } else {
            one_subject::<false>(
                statistics_of_call,
                option_spaces,
                preliminary_search_spaces,
                preliminary_exact_spaces,
                subject_length,
            )
        }
    }
}

/// The statistics of one subject (`subject_parameters`) of a search whose mode is `UNGAPPED`
/// (`args.ungapped`): each valid context's effective lengths with the context's block
/// (`block_of`), then the cutoffs (`blastp_prelim_cutoffs_of`).
#[inline(always)]
fn one_subject<const UNGAPPED: bool>(
    statistics: CallStatistics<'_>,
    option_spaces: &[i64],
    preliminary_search_spaces: &[SearchSpace],
    preliminary_exact_spaces: &[Option<i64>],
    subject_length: usize,
) -> Result<BlastpSubjectParameters, SearchSpaceOverflow> {
    let CallStatistics {
        args,
        contexts,
        gapped_params,
        gapped_gumbel,
        num_subjects,
        ..
    } = statistics;
    let mut search_spaces = preliminary_search_spaces.to_vec();
    let mut exact_spaces = preliminary_exact_spaces.to_vec();
    for (ctx_idx, ctx) in contexts.iter().enumerate() {
        if !ctx.is_valid || ctx.aa_len == 0 {
            continue;
        }
        let lengths = crate::stats::setup::subject_eff_lengths(
            ctx.aa_len as i64,
            subject_length as i64,
            num_subjects,
            args.dbsize,
            option_spaces[ctx_idx],
            false,
            block_of::<UNGAPPED>(gapped_params, ctx),
            args.program_name(),
        )?;
        search_spaces[ctx_idx] = SearchSpace {
            effective_space: lengths.eff_searchsp as f64,
            length_adjustment: i64::from(lengths.length_adjustment),
        };
        exact_spaces[ctx_idx] = Some(lengths.eff_searchsp);
    }
    Ok(BlastpSubjectParameters {
        search_spaces,
        cutoffs: blastp_prelim_cutoffs_of::<UNGAPPED>(
            args,
            contexts,
            subject_length as i32,
            subject_length as i32,
            BlastpCompositionMode::NoCompositionBasedStats,
            &exact_spaces,
            gapped_params,
            gapped_gumbel.as_ref(),
        ),
    })
}

/// What the call's preliminary stage and redo write (`prelim_sinks`): the writer of a filtering
/// option (`-culling_limit`, `-best_hit_*`), the first
/// overflow of a subject's search space, the count of lists freed by the redo, the redo's heaps,
/// the preliminary hit lists (full and compact) and the diagnostic counters at their start.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/api/setup_factory.cpp:286-287
pub(super) struct BlastpPrelimSinks {
    pub(super) prelim_filter: Option<PrelimFilter>,
    pub(super) subject_space_overflow: crate::stats::setup::SubjectSpaceOverflow,
    pub(super) x_prelim_freed: usize,
    pub(super) redone_matches: Vec<BlastCompoHeap>,
    pub(super) preliminary_hit_lists: Vec<Option<BlastpHitList>>,
    pub(super) x_expanded_at_start: u64,
    pub(super) x_pooled_at_start: u64,
    pub(super) x_compact_hit_lists: Vec<Option<BlastpHitList<XPrelimHsp>>>,
}

/// The call's `BlastpPrelimSinks` for its `query_count` queries (a filtering option's writer only
/// where the preliminary stage does not run in blocks, `x_blocks`, LOSAT_X_BPQBLOCK).
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/api/setup_factory.cpp:291-293
pub(super) fn prelim_sinks(
    args: &ResolvedBlastpArgs,
    x_blocks: Option<&[Range<usize>]>,
    prelim_hitlist_size: usize,
    query_count: usize,
) -> BlastpPrelimSinks {
    // `-culling_limit` and `-best_hit_*`: NCBI's culling writer or best hit writer takes the place
    // of the collector (`CreateHspWriter`, setup_factory.cpp:305-342). The choice is made once for
    // this call: the whole search, a block of query batches, or one chunk of a split query, each
    // with its own writer.
    // EXPERIMENT (LOSAT_X_BPQBLOCK): with the preliminary stage in blocks (`x_blocks`) each block's
    // call has its own writer, as NCBI's batch.
    let prelim_filter = x_blocks
        .is_none()
        .then(|| PrelimFilter::of_options(args, prelim_hitlist_size))
        .flatten();
    // The first overflow of a subject's search space (`subject_parameters`), noted by the kernel.
    let subject_space_overflow = crate::stats::setup::SubjectSpaceOverflow::default();
    // `x_prelim_free.rs`.
    let x_prelim_freed = 0usize;
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_kappa.c:3074-3077
    // The heaps hold psiblast's larger hit lists (`traceback_hitlist_size`).
    let redone_matches = build_redone_match_heaps(query_count, || args.redone_match_heap());
    let preliminary_hit_lists: Vec<Option<BlastpHitList>> =
        std::iter::repeat_with(|| None).take(query_count).collect();
    // The preliminary hit lists with the compact element (`x_prelim_compact.rs`), the lists the
    // subject scan keeps until the redo.
    let x_expanded_at_start = x_expanded_lists();
    let x_pooled_at_start = x_ih_pool::x_pooled();
    let x_compact_hit_lists: Vec<Option<BlastpHitList<XPrelimHsp>>> =
        std::iter::repeat_with(|| None).take(query_count).collect();
    BlastpPrelimSinks {
        prelim_filter,
        subject_space_overflow,
        x_prelim_freed,
        redone_matches,
        preliminary_hit_lists,
        x_expanded_at_start,
        x_pooled_at_start,
        x_compact_hit_lists,
    }
}

/// The shape of the call's scan (`scan_shape`): the X-drop of each context's ungapped extensions,
/// the window, the word size, the query of the inlined two-hit extension (LOSAT_X_BPUNGAPSENT),
/// the offset array's and the diagonal table's sizes, the interval tree's query span, and the
/// subjects' scan ranges of `-lcase_masking`.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_extend.c:110-112
pub(super) struct BlastpScanShape<'a> {
    pub(super) x_dropoff_per_context: Vec<i32>,
    pub(super) window: i32,
    pub(super) word_size: i32,
    pub(super) x_ungap_sent: Option<x_ungapped_sent::XSentQuery>,
    pub(super) offset_array_size: i32,
    pub(super) diag_array_size: i32,
    pub(super) diag_mask: i32,
    pub(super) total_query_span: i32,
    pub(super) x_soft_subjects: Option<&'a [Vec<(i32, i32)>]>,
    pub(super) neg_batch_layout: Vec<(i32, i32)>,
}

// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_input.cpp:138-170
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1002-1004
// The concatenated query of a batch runs from its first context to the end of its last one (a
// sentinel between each two); its table's ring is the power of two just at least that length
// plus the window.
/// NCBI's query batches of a call (`query_batches`, by query) as places in the call's
/// concatenated query (`contexts`, in query order): each batch's first offset and its
/// concatenated length, for the batches that have a context. A query chunk's search is one
/// batch of all its contexts, as is a call whose batches have none.
pub(super) fn query_batch_layout(
    query_batches: &[RangedBatch],
    contexts: &[QueryContext],
    query_chunk: bool,
) -> Vec<(i32, i32)> {
    let end_of = |context: &QueryContext| context.frame_base + context.aa_len as i32;
    let whole = || {
        let start = contexts.first().map_or(0, |context| context.frame_base);
        vec![(start, contexts.last().map_or(start, end_of) - start)]
    };
    if query_chunk {
        return whole();
    }
    let first = |q_idx: usize| contexts.partition_point(|context| (context.q_idx as usize) < q_idx);
    let layout: Vec<(i32, i32)> = query_batches
        .iter()
        .filter_map(|batch| {
            let (from, to) = (first(batch.searched.start), first(batch.searched.end));
            (from < to).then(|| {
                let start = contexts[from].frame_base;
                (start, end_of(&contexts[to - 1]) - start)
            })
        })
        .collect();
    if layout.is_empty() {
        whole()
    } else {
        layout
    }
}

/// The call's `BlastpScanShape`, with the refusal of a window that the diagonal table cannot hold;
/// the scan ranges that this call makes are written to `x_owned_soft_subjects` and borrowed.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_parameters.c:159-160
pub(super) fn scan_shape<'a>(
    setup: &CallSetup<'_, 'a>,
    lookup: &BlastpRuntimeLookup,
    contexts: &[QueryContext],
    concatenated_query: &[u8],
    x_blocks: Option<&[Range<usize>]>,
    x_owned_soft_subjects: &'a mut Option<Vec<Vec<(i32, i32)>>>,
) -> Result<BlastpScanShape<'a>> {
    let CallSetup {
        args,
        subject_records,
        x_block_inputs,
        query_chunk,
        ranges,
        ..
    } = *setup;
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_parameters.c:195-221
    //
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_setup.c:318-323,417-420
    //
    // Default blastp uses the score-block ungapped Karlin blocks (`sbp->kbp`
    // / `sbp->kbp_std`), not per-query lookup composition estimates.
    let x_dropoff_per_context: Vec<i32> = contexts
        .iter()
        .map(|ctx| blastp_x_dropoff_init_for_context(ctx, args.x_drop_ungapped_bits))
        .collect();
    let window = args.window_size;
    let word_size = lookup.word_length();
    // EXPERIMENT (LOSAT_X_BPUNGAPSENT): this block made ready for the inlined two-hit extension of
    // the fused loop (`x_ungapped_sent.rs`); None when the switch is off or a check fails. Another
    // matrix than BLOSUM62 scores with its own byte table (`XSentQuery::new_of`, item SC2c).
    // EXPERIMENT (LOSAT_X_BPQBLOCK): none where the preliminary stage runs in blocks (`x_blocks`):
    // each block's call makes its own.
    let x_ungap_sent = if x_blocks.is_some() {
        None
    } else if args.scoring.matrix == ScoringMatrix::Blosum62 {
        x_ungapped_sent::XSentQuery::new(
            concatenated_query,
            &x_dropoff_per_context,
            word_size,
            args.word_size,
        )
    } else {
        x_ungapped_sent::XSentQuery::new_of(
            args.scoring.matrix,
            concatenated_query,
            &x_dropoff_per_context,
            word_size,
            args.word_size,
        )
    };
    if x_ungap_sent.is_none() && x_blocks.is_none() && x_ungapped_sent::on() {
        crate::utils::xreach::x_reach!("LOSAT_X_BPUNGAPSENT", false);
    }
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_extend.c:36-66,162-172
    // NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:216,257
    // A negative `-window_size` (a search strategy's): each NCBI query batch has its own diagonal
    // table (`BLAST_DiagTable`) that carries state from one subject to the next. Where the
    // preliminary stage did not split the call into one block per batch (`x_blocks` None, e.g.
    // ungapped search, sum-stats, a batch without a searched query, or batches before a failing
    // later batch), record each searched batch's `(start, length)` in `concatenated_query` so
    // `search_subject_in_neg` runs one carried ring per batch via `QueryBatchTables`.
    let mut neg_batch_layout: Vec<(i32, i32)> = Vec::new();
    if window < 0 && x_blocks.is_none() && x_block_inputs.is_none() && !query_chunk {
        let query_batches = ranges.query_input.batches(args.query_batch_size()?);
        let layout = query_batch_layout(&query_batches, contexts, false);
        if layout.len() > 1 {
            for &(_, length) in &layout {
                crate::blastinput::app::check_diag_table_window(length, window, "BLASTP")?;
            }
            neg_batch_layout = layout;
        }
    }
    let offset_array_size = blastp_offset_array_size(lookup.longest_chain());
    let query_length = blastp_concatenated_query_length(contexts);
    crate::blastinput::app::check_diag_table_window(query_length, window, "BLASTP")?;
    let (diag_array_size, diag_mask) = compute_diag_table_shape(query_length, window);
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_traceback.c:369-373
    let total_query_span = query_length + 1;
    // `-lcase_masking`: the scan ranges of each subject of a FASTA set (`-db` subjects have no
    // case; `database` masks are other options). Empty for a subject without lower case.
    // EXPERIMENT (LOSAT_X_BPQBLOCK): made once by the search of all queries for its blocks of the
    // preliminary stage, which take them (`PrelimOnly::Block`).
    let x_soft_subjects: Option<&[Vec<(i32, i32)>]> = match x_block_inputs {
        Some((_, _, soft_subjects)) => soft_subjects,
        None => {
            *x_owned_soft_subjects = args
                .lcase_masking
                .then(|| x_soft_subject::x_subject_scan_ranges(subject_records));
            x_owned_soft_subjects.as_deref()
        }
    };
    Ok(BlastpScanShape {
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
    })
}
