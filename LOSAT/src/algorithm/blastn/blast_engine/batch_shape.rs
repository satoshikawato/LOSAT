//! The shape of a query batch's search: four of the decisions that NCBI makes once for a batch
//! from its queries, before it reads a subject. They are the lookup table (its kind and width, and
//! with them a two-stage or direct table and the scan step: `coordination::LookupShape`), the word
//! finder's diagonal container (an array, or a hash above 8000 letters), whether the preliminary
//! search runs in query chunks, and the gapped X-dropoff pair. The ungapped X-dropoff of each context is not in it (`subject_env`'s `x_dropoff_init`):
//! two batches of equal shape can differ in those.
//! `search_query_batch` makes the value once (`BatchShape::of`), after the batch's Karlin-Altschul
//! blocks, and reads the table, the container and the X-dropoffs from it.
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_nalookup.c:45-185
//! (`BlastChooseNaLookupTable`); c++/src/algo/blast/core/blast_parameters.c:166-233 (the
//! diagonal container) and :455-482 (the gapped X-dropoffs);
//! c++/src/algo/blast/api/split_query_aux_priv.cpp:111-139 and
//! c++/src/algo/blast/api/prelim_stage.cpp:232-236 (the query chunks).
//!
//! This module is a child of `run` for the types it keeps private (`BatchStage`, `SetupOnly`).

use super::{BatchStage, SetupOnly};
use crate::algorithm::blastn::coordination::{LookupShape, TaskConfig};
use crate::algorithm::blastn::query_split::{splits, SplitSizes};
use crate::algorithm::blastn::scoring::{gap_x_dropoffs, ContextKarlin};
use crate::core::blast_util::ncbi_int4_from_double;

/// Four of NCBI's decisions for a query batch's search (the module's doc). Public as the type of
/// `FormatObserver::batch_shape`'s argument; its fields are the crate's.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct BatchShape {
    pub(crate) lookup: LookupShape,
    /// The word finder keeps the diagonals in an array (else in a hash).
    pub(crate) diag_array: bool,
    /// The preliminary search runs in query chunks (`search_query_chunks`).
    pub(crate) split: bool,
    /// The gapped and the final X-dropoffs, raw scores.
    pub(crate) x_drops: (i32, i32),
}

/// What `BatchShape::of` reads.
pub(super) struct ShapeInputs<'a> {
    pub(super) config: &'a TaskConfig,
    /// The batch's table entries and its last unmasked offset (`compute_lookup_query_stats`).
    pub(super) table_stats: (usize, usize),
    /// `diag_container_query_length` of the batch's contexts.
    pub(super) diag_container_query_length: usize,
    /// `searched_in_chunks` of the batch.
    pub(super) split: bool,
    /// The Karlin-Altschul blocks of the batch's contexts (`context_statistics`).
    pub(super) context_karlin: &'a [Option<ContextKarlin>],
}

impl BatchShape {
    /// The shape of the batch that `inputs` describe.
    pub(super) fn of(inputs: &ShapeInputs<'_>) -> Self {
        let config = inputs.config;
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_nalookup.c:46-48
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_nalookup.c:62-67
        let lookup = LookupShape::of(
            config.effective_word_size,
            inputs.table_stats.0,
            inputs.table_stats.1,
            config.mb_template_length > 0,
        );
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_parameters.c:455-463
        //
        // Under matrix-only scoring the options' values are raw scores, and the final X-drop is
        // not raised to the preliminary one.
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_parameters.c:472-482
        // The assignment converts the double option as a C cast (`ncbi_int4_from_double`).
        let x_drops = if config.matrix_only {
            (
                ncbi_int4_from_double(config.x_drop_gapped),
                ncbi_int4_from_double(config.x_drop_final),
            )
        } else {
            gap_x_dropoffs(
                inputs.context_karlin,
                config.x_drop_gapped,
                config.x_drop_final,
            )
        };
        Self {
            lookup,
            // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_parameters.c:166-233
            diag_array: inputs.diag_container_query_length <= 8000,
            split: inputs.split,
            x_drops,
        }
    }
}

/// Whether NCBI searches the batch chunk by chunk when it has a valid context (a gapped search,
/// `search_query_chunks`), for a batch of `stage` whose queries have `letters` letters under the
/// chunk sizes `sizes`: each chunk's set-up then checks the subjects (`ContextInputs::split`). A
/// call that runs only the set-up has been told; a query chunk is not split again.
pub(super) fn searched_in_chunks<const UNGAPPED: bool>(
    stage: BatchStage<'_>,
    sizes: SplitSizes,
    letters: impl FnOnce() -> usize,
) -> bool {
    match stage {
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
        } => !UNGAPPED && splits(sizes, letters()),
        BatchStage::ChunkPrelim { .. } => false,
    }
}

#[cfg(test)]
#[path = "batch_shape_tests.rs"]
mod tests;
