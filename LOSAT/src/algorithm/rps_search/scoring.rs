//! The scoring of a profile database: the matrix and the gap costs that its `.aux` names, which
//! NCBI writes into the options at each volume's set-up (`CreateRpsStructures`), so that every
//! statistic, cutoff, X-drop, redo and rescale value of the search is that matrix's.
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/api/setup_factory.cpp:72-84

use anyhow::{bail, Result};

use crate::algorithm::common::unknown_matrix::UNKNOWN_MATRIX;
use crate::blastinput::ncbi_environment::MatrixSearch;
use crate::config::{ProteinScoringSpec, ScoringMatrix};
use crate::seqdb::rps::RpsAux;
use crate::stats::protein_options::{
    karlin_blk_gapped_load_from_tables, unsupported_gap_costs_messages,
    unsupported_matrix_messages, TableStatus,
};

/// A volume's matrix and gap costs (`RpsScoring::of`). The default: those of the options before a
/// volume's set-up writes its own.
#[derive(Clone, Debug, PartialEq)]
pub(crate) struct RpsScoring {
    /// The matrix name as the `.aux` stores it (the reports print it so).
    pub(crate) name: String,
    pub(crate) spec: ProteinScoringSpec,
}

impl Default for RpsScoring {
    fn default() -> Self {
        Self {
            name: "BLOSUM62".to_string(),
            spec: ProteinScoringSpec::default(),
        }
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/rpsblast_local.cpp:373-405
// NCBI reference (598d8ae6): c++/src/algo/blast/api/setup_factory.cpp:72-84
/// The scorings that a run reads of its database before the set-up of its volumes
/// (`RpsScoring::of_database`), `None` where an `.aux` names none that LOSAT searches (the set-up
/// of that volume meets its error). Each volume is searched with its own (`UnitScoring`).
pub(crate) struct DatabaseScorings {
    /// The first volume's in the order of the search: the run's search values, whose Karlin blocks
    /// the reports print (`thread_results[0]`).
    pub(crate) first: Option<RpsScoring>,
    /// The last volume's, which the search of a query batch leaves in NCBI's options: the matrix
    /// and gap costs that the reports and the requests show (`RpsSearch::shown`).
    pub(crate) last: Option<RpsScoring>,
}

/// The errors that NCBI's score block posts for each query of a batch, sorted and without
/// repeats (`TSearchMessages::RemoveDuplicates`).
pub(crate) type ScoreBlockErrors = Vec<Vec<u8>>;

impl RpsScoring {
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_stat.c:1599-1680
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_stat.c:3527-3570
    // NCBI reference (598d8ae6): c++/src/util/tables/raw_scoremat.c:157-161
    /// The scoring that `aux` names, or NCBI's errors of its score block: the matrix first (an
    /// unknown name, whatever the costs), then the costs. A longer name that begins as IDENTITY
    /// loads that matrix and has no statistics table. `Err`: LOSAT's refusals (a matrix file that
    /// `search` finds for an unknown name; IDENTITY).
    pub(crate) fn of(
        aux: &RpsAux,
        search: &MatrixSearch,
        program: &'static str,
    ) -> Result<std::result::Result<Self, ScoreBlockErrors>> {
        Self::named(&aux.matrix, (aux.gap_open, aux.gap_extend), search, program)
    }

    fn named(
        name: &[u8],
        (gap_open, gap_extend): (i32, i32),
        search: &MatrixSearch,
        program: &'static str,
    ) -> Result<std::result::Result<Self, ScoreBlockErrors>> {
        // Whatever its costs: NCBI's set-up turns the composition-based statistics off with it.
        if name.eq_ignore_ascii_case(b"IDENTITY") {
            bail!(
                "a profile database of the matrix {} is not supported by LOSAT's {program}",
                String::from_utf8_lossy(name)
            );
        }
        match karlin_blk_gapped_load_from_tables(gap_open, gap_extend, name, false) {
            Ok(_) => {}
            Err(TableStatus::UnknownGapCosts) => {
                // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_setup.c:381-387
                // (The score block's name is upper-cased.)
                return Ok(Err(unsupported_gap_costs_messages(
                    &name.to_ascii_uppercase(),
                    gap_open,
                    gap_extend,
                )));
            }
            Err(TableStatus::UnknownMatrix) => {
                if name
                    .get(..8)
                    .is_some_and(|start| start.eq_ignore_ascii_case(b"IDENTITY"))
                {
                    return Ok(Err(unsupported_matrix_messages(&name.to_ascii_uppercase())));
                }
                if let Some(file) = search.file(name).map_err(anyhow::Error::msg)? {
                    bail!(
                        "the profile database's .aux names the matrix {}, which is not in NCBI BLAST+'s tables, and NCBI BLAST+ reads it from the file {} (its search then fails); this is not supported by LOSAT's {program}",
                        String::from_utf8_lossy(name),
                        String::from_utf8_lossy(&crate::utils::os_bytes::path_bytes(&file))
                    );
                }
                return Ok(Err(vec![UNKNOWN_MATRIX.to_vec()]));
            }
        }
        let name = String::from_utf8_lossy(name).into_owned();
        let matrix = name.parse::<ScoringMatrix>().map_err(anyhow::Error::msg)?;
        Ok(Ok(Self {
            name,
            spec: ProteinScoringSpec {
                matrix,
                gap_open,
                gap_extend,
            },
        }))
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/api/rps_aux.cpp:518-526
    /// The scorings of the first and the last volume searched of the profile database `db`, before
    /// their set-up (`of_head`); an only volume's is read once.
    pub(crate) fn of_database(db: &crate::seqdb::SeqDb, program: &'static str) -> DatabaseScorings {
        let volumes = super::volumes::RpsVolumeSet::of(db);
        let read = |volume: &crate::seqdb::Volume| {
            Self::of_head(&crate::seqdb::rps::read_aux_head(volume.base())?, program)
        };
        let first = read(volumes.first());
        let last = if volumes.order.len() > 1 {
            read(volumes.last())
        } else {
            first.clone()
        };
        DatabaseScorings { first, last }
    }

    /// LOSAT's refusal of the volume at `position` of the `volumes` searched, which is set up with
    /// this scoring, where the run read another before the set-up (`of_database`, which finds none
    /// in an `.aux` that is not a regular file) or the file has changed since: the run's search
    /// would be another matrix's than the `first` volume's, or its reports would show another than
    /// the `last` one's (whose name they print as the `.aux` stores it).
    pub(crate) fn check_read_before(
        &self,
        (position, volumes): (usize, usize),
        first: &ProteinScoringSpec,
        last: &RpsScoring,
        program: &str,
    ) -> Result<()> {
        if (position == 0 && self.spec != *first) || (position + 1 == volumes && self != last) {
            bail!(
                "a profile database whose .aux is not a regular file with the matrix name and the gap costs in its first {} bytes, or changes during the run, is not supported by LOSAT's {program}",
                crate::seqdb::rps::AUX_HEAD_BYTES,
            );
        }
        Ok(())
    }

    /// The scoring that the first bytes `head` of an `.aux` name, for the run's options before
    /// its volumes are set up; `None` where they name none that LOSAT searches (the set-up of the
    /// volume meets that error).
    pub(crate) fn of_head(head: &[u8], program: &'static str) -> Option<Self> {
        let (name, gap_open, gap_extend) = crate::seqdb::rps::parse_aux_head(head)?;
        Self::named(
            &name,
            (gap_open, gap_extend),
            &MatrixSearch::default(),
            program,
        )
        .ok()?
        .ok()
    }
}

#[cfg(test)]
#[path = "scoring_tests.rs"]
mod tests;
