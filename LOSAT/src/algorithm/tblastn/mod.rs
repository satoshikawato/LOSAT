//! TBLASTN CLI, genetic-code, and internal seed-search boundary.
mod args;
// tblastn -in_pssm (PSI-TBLASTN, line PS item PS7): the PSSM query and its refusals.
mod in_pssm;
// The score source of the stages: the matrix or a PSSM query (`TbnScore`).
mod score;
mod tblastn_app;
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:804-844:
// Per-frame preliminary search driver (`s_BlastSearchEngineOneContext`).
pub(crate) mod search_seed;
// EXPERIMENT (LOSAT_X_TBNSCANBYTE): the lookup scan on presence bytes, a block of indexes at once
// (blastx's direct loop takes it too, LOSAT_X_BXSCANBYTE).
// Tests of the branch-free scan, which lives in `tblastx/x_aascan_bf.rs` (they use tblastn's query
// encoder).
#[cfg(test)]
mod x_scan_bf_tests;
// Readers of NCBI's frozen trace files for the unit tests of the stages. No NCBI counterpart: test
// plumbing.
#[cfg(test)]
mod trace_tests;
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_util.c:1072,1084-1086:
// Translates compressed subject nucleotide frames via `BLAST_TranslateCompressedSequence`.
// The subject frames read from tables.
mod x_subject_translate;
// EXPERIMENT (LOSAT_X_TBNSTORE): the subjects held packed, their letters made when read.
mod x_subject_store;
// The stages over the `-db` stream (`common/x_db_stream.rs`).
mod x_db_stream;
// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:200-234:
// Two-hit amino-acid word finder (`s_BlastAaWordFinder_TwoHit`) populating the initial hit list.
mod search_init;
// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:516-552: the two-hit tests of every hit.
// Too far and overlap without a branch.
mod x_tbn_hitbf;
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:522-552,555:
mod search_gapped;
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_setup.c:729-735,770-847:
// translated db_length /= 3 before per-context length adjustment and search space.
mod stage_d_stats;
// NCBI reference (598d8ae6): c++/src/algo/blast/core/link_hsps.c:1602-1810;
// blast_engine.c:870-906: link the preliminary list and reap by prelim E-value.
mod stage_d_linking;
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_kappa.c:2352-2390,2418-2479 constructs redo inputs
// from the initial score block, extension options and hit-saving parameters.
mod stage_d_kappa_params;
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_kappa.c:1896-1957 redoes translated-subject alignments.
mod kappa;
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_kappa.c:3602-3641
// The redo of one match, X-drop (`Blast_RedoOneMatch`) or Smith-Waterman (`-use_sw_tback`,
// `Blast_RedoOneMatchSmithWaterman`), chosen once per batch.
mod match_redo;
// NCBI reference (598d8ae6): c++/src/algo/blast/composition_adjustment/compo_heap.c:252-275,330-391,439-466:
// Kappa result records enter the NCBI comparator heap and pop in its order.
mod kappa_heap;
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_kappa.c:2494-2515 and c++/src/algo/blast/core/blast_hits.c:3243-3297,3420-3437:
// popped lists enter Blast_HitListUpdate, then results are reversed.
mod stage_d_results;
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:870-905;
// blast_traceback.c:1481-1499,1763-1776: preliminary lists enter Kappa,
// then local results pass through the post-traceback pipes.
mod stage_d_pipeline;
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbimpl.cpp:333-344: each search thread takes the
// next chunk of subjects when it is free.
// Graduated 2026-10-22 (was LOSAT_X_TBNOIDNEXT): the chunks of subjects are handed to threads
// when they are free.
#[cfg(feature = "parallel")]
mod x_oid_flow;
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1411-1458:
// PrintOneResultSet dispatches the retained search result to its output format.
mod stage_e_report;
// Reporting of `-in_pssm -window_size 0` alignments whose traceback started on their frame's
// trailing NULLB sentinel (`search_gapped::x_traceback_start_in_frame`).
mod nullb_report;
// The sequences of the query-anchored reports (outfmt 1 to 4).
mod anchored;
// TBLASTN's BLAST XML (outfmt 5), once per run, from the final hit lists.
mod blast_xml;
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:770-834 (`CBlastTabularInfo`): the tabular
// reports with a field list or a delimiter and outfmt 10 and 20, once per run, from the final hit
// lists (`report::tabular`).
mod tabular;
// NCBI reference (598d8ae6): c++/src/app/blast/tblastn_app.cpp:295 (`WriteArchive`): TBLASTN's BLAST archive (outfmt 11),
// one Blast4-archive per query batch.
pub(crate) mod archive;
// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_seqalign.cpp:1549-1649 (BlastHitList2SeqAlign_OMF): the
// Seq-aligns of each query's final hit list (outfmt 8, 12).
mod seqalign;
// NCBI reference (598d8ae6): c++/src/app/blast/tblastn_app.cpp:188-194 and c++/src/algo/blast/api/seqsrc_seqdb.cpp: the search of a BLAST
// nucleotide database (`-db`): its sequences, numbers and titles.
mod database;
// Web ABI v1's TBLASTN (`web_api::run_pair`): the CLI's parser and run over the call's bytes.
#[cfg(any(losat_web_abi_v1, test))]
pub(crate) mod web;
pub use args::{check_options, TblastnArgs};
pub(crate) use database::HeldTblastn;
pub use tblastn_app::run_local;
pub(crate) use tblastn_app::run_local_database;
// The summary line `main` prints at exit (`LOSAT_X_TBNUNITXLATE`).
// No NCBI counterpart: it prints counters and changes no value NCBI computes.
pub use x_subject_translate::print_summary as x_subject_translate_print_summary;
// EXPERIMENT (LOSAT_X_TBNSTORE): the summary line `main` prints at exit. No NCBI counterpart: it
// prints counters and changes no value NCBI computes.
pub use x_subject_store::print_summary as x_subject_store_print_summary;
// The summary line of the branch-free scan that `main` prints at exit. No NCBI counterpart: it
// prints counters and changes no value NCBI computes.
pub use crate::algorithm::tblastx::x_aascan_bf::print_summary as x_scan_bf_print_summary;
// EXPERIMENT (LOSAT_X_TBNSCANBYTE): the summary line `main` prints at exit. No NCBI counterpart: it
// prints counters and changes no value NCBI computes.
pub use crate::algorithm::tblastx::x_scan_byte::print_summary as x_scan_byte_print_summary;
// LOSAT_X_TBNLUTLEAN: the summary line `main` prints at exit (the tables TBLASTN built lean or with
// chains). No NCBI counterpart: it prints counters and changes no value NCBI computes.
pub use crate::algorithm::tblastx::lookup::x_tbn_lut_print_summary as x_lut_lean_print_summary;
// The summary line of the linking lookup that `main` prints at exit. No NCBI counterpart: it
// prints counters and changes no value NCBI computes.
pub use stage_d_linking::x_link_ctx_print_summary;
pub use stage_d_linking::x_link_window_print_summary;

#[cfg(test)]
pub(crate) mod mapped_row_range_tests;
