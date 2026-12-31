//! The shape of a query batch's search: three of the decisions that NCBI makes once for a batch
//! from its queries, before it reads a subject. They are the lookup table (its kind and width, and
//! with them a two-stage or direct table and the scan step: `coordination::LookupShape`), the word
//! finder's diagonal container (an array, or a hash above 8000 letters) and the gapped X-dropoff
//! pair. The ungapped X-dropoff of each context is not in it (`subject_env`'s `x_dropoff_init`):
//! two batches of equal shape can differ in those.
//! `search_query_batch` makes the value once (`BatchShape::of`), after the batch's Karlin-Altschul
//! blocks, and reads each of these from it.
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_nalookup.c:45-185
//! (`BlastChooseNaLookupTable`); c++/src/algo/blast/core/blast_parameters.c:166-233 (the
//! diagonal container) and :455-482 (the gapped X-dropoffs).

use crate::algorithm::blastn::coordination::{LookupShape, TaskConfig};
use crate::algorithm::blastn::scoring::{gap_x_dropoffs, ContextKarlin};
use crate::core::blast_util::ncbi_int4_from_double;

/// Three of NCBI's decisions for a query batch's search (the module's doc).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) struct BatchShape {
    pub(super) lookup: LookupShape,
    /// The word finder keeps the diagonals in an array (else in a hash).
    pub(super) diag_array: bool,
    /// The gapped and the final X-dropoffs, raw scores.
    pub(super) x_drops: (i32, i32),
}

/// What `BatchShape::of` reads.
pub(super) struct ShapeInputs<'a> {
    pub(super) config: &'a TaskConfig,
    /// The batch's table entries and its last unmasked offset (`compute_lookup_query_stats`).
    pub(super) table_stats: (usize, usize),
    /// `diag_container_query_length` of the batch's contexts.
    pub(super) diag_container_query_length: usize,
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
            x_drops,
        }
    }
}

#[cfg(test)]
#[path = "batch_shape_tests.rs"]
mod tests;
