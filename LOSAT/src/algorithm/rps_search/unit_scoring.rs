//! The values of a search unit's scoring that every query of the unit reads, kept from volume to
//! volume while the volumes name one scoring and made again where the next one names another:
//! NCBI makes them at each volume's set-up, whose `CreateRpsStructures` writes the matrix and the
//! gap costs of the volume's `.aux` into the options before the score block is made.
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/api/setup_factory.cpp:72-84
//! NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_aux_priv.cpp:158-164

use std::ops::Range;

use anyhow::Result;

use crate::algorithm::pssm_search::in_pssm::query_ungapped_block;
use crate::config::{ProteinScoringSpec, ScoringMatrix};
use crate::core::psi::{KarlinBlk, PsiScoreBlk};
use crate::stats::{lookup_protein_params, KarlinParams};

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
    /// `queries` with the block of their batches (`batches`, ranges of queries).
    pub(crate) fn new(queries: Vec<Option<KarlinParams>>, batches: &[Range<usize>]) -> Self {
        let mut first_valid = vec![KarlinParams::default(); queries.len()];
        for batch in batches {
            if let Some(&block) = queries[batch.clone()].iter().flatten().next() {
                first_valid[batch.clone()].fill(block);
            }
        }
        Self {
            queries,
            batches: first_valid,
        }
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_stat.c:2778-2786
    /// The blocks of the queries' letters `letters` (as the search's set-up reads them, without
    /// sentinels; `None`: an invalid query, which every matrix leaves invalid) with `matrix`.
    pub(crate) fn of_matrix<'a>(
        matrix: ScoringMatrix,
        letters: impl Iterator<Item = Option<&'a [u8]>>,
        batches: &[Range<usize>],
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
        Self::new(letters.map(block).collect(), batches)
    }
}

#[cfg(test)]
#[path = "unit_scoring_tests.rs"]
mod tests;
