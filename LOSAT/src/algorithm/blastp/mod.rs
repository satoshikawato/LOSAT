//! BLASTP algorithm module
//!
//! This module implements BLASTP (protein vs protein search) in pure Rust,
//! using NCBI BLAST as the behavioral reference.

mod alignment;
pub(crate) mod archive;
pub mod args;
pub mod blast_engine;
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_setup.c:382-385:
// BLASTP and TBLASTN both encode an untranslated protein query in NCBISTDAA.
pub(crate) mod encoding;
// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:217-228
// `s_BlastAaWordFinder_TwoHit` runs the protein two-hit word finder and extension.
// The same protein two-hit extension primitive is used by BLASTP and TBLASTN.
pub(crate) mod extension;
// The ungapped X-drop walks of aa_ungapped.c:804-883 with a byte score table, same results.
pub(crate) mod x_ungapped_fast;
// EXPERIMENT (LOSAT_X_BPUNGAPSENT): blastp's two-hit extension inlined into the candidate closure
// of the fused loops of every lookup table and word size and of the scans of ranges, walks stopped
// by the sentinels, same results.
pub(crate) mod x_ungapped_sent;
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:3936-3953:
// `BlastGetStartForGappedAlignment` selects the seed point and `s_BlastProtGappedAlignment`
// runs the protein gapped alignment.
// BLASTP and TBLASTN use the same protein gapped-score path.
mod blast_xml;
pub(crate) mod gapalign;
// The held database reports of the runs whose reports several calls write (psiblast's and
// deltablast's rounds, deltablast's domain sections), made from the kept results where NCBI makes
// them.
mod held_report;
// The walk a failed `-db` call made, carried by its error to the domain sections (`blastinput::app`).
pub(crate) use held_report::MadeFirstWalk;
pub(crate) mod hsp;
mod query_split;
// NCBI reference (598d8ae6): c++/src/algo/blast/api/split_query_cxx.cpp:145-171 (`CQuerySplitter`): the protein query batch's
// chunks, used by BLASTP, TBLASTN and PSI-BLAST (moved from `common`, SW6 item 2).
pub mod protein_query_split;
mod seqalign;
// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp: the tabular reports with a field list or a
// delimiter, and outfmt 10 and 20, through the shared writer (`report::tabular`).
mod tabular;
// EXPERIMENT (LOSAT_X_BPQBLOCK): the queries searched in blocks of whole query batches.
mod x_query_blocks;
// Redone HSP lists without spare room.
mod x_redo_fit;
// EXPERIMENT (LOSAT_X_BPREDOPAR): the composition-based redo with jobs
// of up to four matches on the pool, replayed in stream order. Built where the parallel redo paths
// are. psiblast's PSSM redo (`pssm_search::redo1::windows`) runs its windows' jobs with its
// `x_lpt_order` and `x_compute_window_lpt`.
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
mod x_redo_par;
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
pub(crate) use x_redo_par::{x_compute_window_lpt, x_lpt_order};
// The redo of a `-db` search reads each match's subject from the database.
pub(crate) mod x_redo_subjects;
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_kappa.c:102-3691
mod kappa;
// The subject scan and the two-hit test in one loop.
pub(crate) mod x_seed_fused;
// The same loop for the compressed lookup table of blastp-fast.
mod x_seed_fused_compressed;
// With LOSAT_X_BPCLUT: the same loop on the flat compressed table.
mod x_seed_fused_clut;
// Preliminary hit lists without spare room, each freed after its query's redo.
mod x_prelim_free;
// Preliminary hit lists with a 64-byte element until the redo.
pub(crate) mod x_prelim_compact;

/// EXPERIMENT (LOSAT_X_BPHITBF): the `[X_STATS] BPHITBF` line at exit.
// No NCBI counterpart: it prints a counter and changes no value NCBI computes.
pub fn x_bp_hit_bf_print_summary() {
    x_seed_fused::x_bp_hit_bf_print_summary();
}

/// The `[X_STATS] BPFLAT` line at exit: the subjects each loop on the flat compressed table scanned.
// No NCBI counterpart: it prints counters and changes no value NCBI computes.
pub fn x_bp_flat_print_summary() {
    x_seed_fused_clut::x_bp_flat_print_summary();
}

/// EXPERIMENT (LOSAT_X_BPLKPAHEAD): the `[X_STATS] BPLKPAHEAD` line at exit.
// No NCBI counterpart: it prints counters and changes no value NCBI computes.
pub fn x_bp_lkp_ahead_print_summary() {
    blast_engine::x_lookup_ahead::x_bp_lkp_ahead_print_summary();
}

pub use args::BlastpArgs;
pub use blast_engine::run;
// EXPERIMENT (LOSAT_X_BPGAP): the summary line `main` prints at exit.
// No NCBI counterpart: it prints counters and changes no value NCBI computes.
pub use gapalign::x_restricted_gap_print_summary;
