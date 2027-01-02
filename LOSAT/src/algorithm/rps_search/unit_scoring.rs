//! The values of a search unit's scoring that every query of the unit reads, kept from volume to
//! volume while the volumes name one scoring and made again where the next one names another:
//! NCBI makes them at each volume's set-up, whose `CreateRpsStructures` writes the matrix and the
//! gap costs of the volume's `.aux` into the options before the score block is made.
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/api/setup_factory.cpp:72-84
//! NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_aux_priv.cpp:158-164

use anyhow::Result;

use crate::algorithm::pssm_search::in_pssm::query_ungapped_block;
use crate::config::{ProteinScoringSpec, ScoringMatrix};
use crate::core::psi::{KarlinBlk, PsiScoreBlk};
use crate::stats::{lookup_protein_params, KarlinParams};
use crate::utils::stop::Stop;

/// The scoring of the unit being searched and what is made of it alone.
pub(crate) struct UnitScoring {
    pub(crate) spec: ProteinScoringSpec,
    /// `kbp_gap_std`: the table's values of the matrix and the gap costs.
    pub(crate) gapped: KarlinParams,
    /// The score block of the redo's matrix information (`redo::redo_score_block`), with
    /// composition-based statistics.
    pub(crate) sbp: Option<PsiScoreBlk>,
}

impl UnitScoring {
    /// The values of `spec`; `cbs`: the search has composition-based statistics.
    pub(crate) fn of(spec: ProteinScoringSpec, cbs: bool) -> Result<Self> {
        let gapped = lookup_protein_params(&spec);
        let sbp = cbs
            .then(|| {
                super::redo::redo_score_block(
                    spec.matrix,
                    KarlinBlk {
                        lambda: gapped.lambda,
                        k: gapped.k,
                        h: gapped.h,
                    },
                )
            })
            .transpose()?;
        Ok(Self { spec, gapped, sbp })
    }

    /// The values of the next unit's scoring `spec`: these where it is theirs, else made again.
    /// Returns whether they were made again.
    pub(crate) fn take(&mut self, spec: ProteinScoringSpec) -> Result<bool> {
        if self.spec == spec {
            return Ok(false);
        }
        *self = Self::of(spec, self.sbp.is_some())?;
        Ok(true)
    }
}

/// The ungapped blocks of rpsblast's queries with the matrix of the unit being searched.
pub(crate) struct QueryBlocks {
    /// Each query's `kbp_std`, `None` where NCBI's calculation fails and leaves the query invalid.
    pub(crate) queries: Vec<Option<KarlinParams>>,
    /// The block of the first valid query of each query's batch, which the redo's score block copy
    /// holds (`kbp_psi[0]`).
    pub(crate) batches: Vec<KarlinParams>,
}

impl QueryBlocks {
    /// `queries` with the block of their batches, which `batch_firsts` names by the first query of
    /// each query's batch.
    pub(crate) fn new(queries: Vec<Option<KarlinParams>>, batch_firsts: &[usize]) -> Self {
        let mut batches = Vec::with_capacity(queries.len());
        for same in batch_firsts.chunk_by(|a, b| a == b) {
            let blocks = &queries[batches.len()..][..same.len()];
            let first_valid = blocks.iter().flatten().next().copied().unwrap_or_default();
            batches.resize(batches.len() + same.len(), first_valid);
        }
        Self { queries, batches }
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_stat.c:2778-2786
    /// The blocks of the queries' letters `letters` (as the search's set-up reads them, without
    /// sentinels; `None`: an invalid query, which every matrix leaves invalid) with `matrix`. Once
    /// the search's caller asked to `stop`, the queries left have none: a `check` comes after.
    pub(crate) fn of_matrix<'a>(
        matrix: ScoringMatrix,
        letters: impl Iterator<Item = Option<&'a [u8]>>,
        batch_firsts: &[usize],
        stop: Stop<'_>,
    ) -> Self {
        let block = |letters: Option<&[u8]>| {
            let block = query_ungapped_block(matrix, letters?)?;
            Some(KarlinParams {
                lambda: block.lambda,
                k: block.k,
                h: block.h,
                ..KarlinParams::default()
            })
        };
        let queries = letters.map(|letters| {
            stop.unit(
                || None,
                || {
                    #[cfg(test)]
                    stop.note("rps volume statistics");
                    block(letters)
                },
            )
        });
        Self::new(queries.collect(), batch_firsts)
    }
}

#[cfg(test)]
#[path = "unit_scoring_tests.rs"]
mod tests;
