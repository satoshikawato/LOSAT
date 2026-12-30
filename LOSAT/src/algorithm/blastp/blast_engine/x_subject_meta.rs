//! EXPERIMENT (LOSAT_X_BPQBLOCK): the subjects' tabular IDs of the blastp block search
//! (`x_query_blocks.rs`) made once for all blocks.
//!
//! Without them the output stage of every block's search (`run_resolved_in_pool`) makes every
//! subject's tabular ID (`tabular_subject_ids`: `report::defline::tabular_subject_id`, which for a
//! `Subject_` first word generates NCBI's definition line), and drops them at the end of the block,
//! on the block's thread while the pool's other threads wait: in the human x yeast blastp-fast job
//! at 16 threads (workstation, `LOSAT_X_BPQBLOCK=50000`), 0.16 s of 6.9 s and part of the 0.13 s of
//! drops at the blocks' ends (perf-mb-20261014 `logs/split2_report.md`). The titles need no such
//! store: the reports read them in the records (`report::subject_titles::SubjectTitles`).
//!
//! The block search's subjects (`x_query_blocks::XBlockSubjects::new`, made once per search) hold
//! an `XSubjectMeta`: the shown IDs (each subject's `tabular_subject_id`, `None` where NCBI's
//! `GenerateDefline` would throw), which the rows' writers (and their stops where NCBI has no
//! result, `report::tabular::row_stop_end`) read over the block's hit lists as they read
//! `tabular_subject_ids`'.
//!
//! Why the reports do not change: `tabular_subject_id(local_id, title, true)` is a function of the
//! subject record only (its local ID and title bytes), and the stored values are those of the same
//! records (`x_query_blocks::x_block_subject_meta` checks the slice's address and count), so every
//! block reads the values it would make. No floating-point operation is involved. In the block
//! search no subject's ID fails: the block search is taken only when none does
//! (`x_query_block_plan`).
//!
//! Where it acts: only the `-subject` block search, for blastp and blastp-fast (both lookup
//! tables). The search of all queries (no `LOSAT_X_BPQBLOCK`, or a search the block plan refuses)
//! attaches no block subjects to its pool, so it makes its IDs as before. With `-db` the search has
//! no subject records (the database's definition lines are read per block,
//! `database::ListedTitles`), so nothing is made. `LOSAT_X_BPSUBJRUN` (the preliminary loop in runs
//! of subjects) and `LOSAT_X_BPLKPFLAT` (the lookup tables, #221) read and write none of these
//! values.
//!
//! Memory: the IDs of the subject set live for the whole block search, alongside the search's peak,
//! and are freed when the block search ends.
//!
//! NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:218-227
//! NCBI makes a subject's ID from its Bioseq each time a row is written; the ID depends on the
//! record only, so one value per subject serves every block. Reuse only.

use crate::blastinput::fasta_reader::FastaRecord;

/// EXPERIMENT (LOSAT_X_BPQBLOCK): the subjects' shown tabular IDs, by subject index,
/// made once for all blocks of a block search.
pub(crate) struct XSubjectMeta {
    /// The IDs as `tabular_subject_ids` shows them: `tabular_subject_id(local_id, title, true)` of
    /// each subject, `None` where `GenerateDefline` throws.
    shown: Vec<crate::algorithm::common::tabular::SubjectId>,
}

impl XSubjectMeta {
    // No NCBI counterpart: values NCBI makes per row, made once (module comment above).
    /// The values of `records`. The block plan (`x_query_block_plan`) has already computed each ID
    /// once; this second pass (about 1-2 ms for 6,600 subjects) is kept so that the plan's hunks
    /// stay unchanged.
    pub(crate) fn new(records: &[FastaRecord]) -> Self {
        let shown = super::tabular_subject_ids(records);
        Self { shown }
    }

    // No NCBI counterpart: chooses LOSAT's path; it does not change any value NCBI computes.
    /// The values of the block search's subject `records` when there are records (a `-db` search
    /// has none), else `None`.
    pub(crate) fn x_for_block_search(records: &[FastaRecord]) -> Option<Self> {
        (!records.is_empty()).then(|| Self::new(records))
    }

    /// The shown IDs, as `tabular_subject_ids` returns them.
    pub(crate) fn shown(&self) -> &[crate::algorithm::common::tabular::SubjectId] {
        &self.shown
    }
}

#[cfg(test)]
#[path = "x_subject_meta_tests.rs"]
mod tests;
