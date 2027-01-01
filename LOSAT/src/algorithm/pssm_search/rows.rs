//! The rows of a position-specific score matrix, as the PSSM kernels read them: one row of
//! `BLASTAA_SIZE` scores for each query position.
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/api/psiblast_aux_priv.cpp:129-144
//! NCBI's `psi_matrix->pssm->data[position][residue]` (`Int4**`): the kernels index it by the
//! absolute query position and the subject residue (NCBIstdaa).

use crate::core::blast_util::BLASTAA_SIZE;

/// The source of the score rows of a PSSM search: the query's PSSM (psiblast `-in_pssm`), and
/// later the rows of other PSSM searches (tblastn `-in_pssm`, the profiles of RPS-BLAST).
pub(crate) trait PssmRows: Sync {
    /// Whether the scores can be any `Int4`, so that a walk along a diagonal needs its sums checked
    /// (`ungapped::Sum`): the rows of a profile database's `.rps` file, which a search reads where
    /// it needs them and nothing checks before.
    const ANY_SCORE: bool = false;
    /// The scores of query position `pos` against each residue.
    fn row(&self, pos: usize) -> &[i32; BLASTAA_SIZE];
    /// The number of the query's rows (the query length).
    fn len(&self) -> usize;
    /// The number of rows of NCBI's matrix where it ends after them, so that a read past them is
    /// undefined: a query's PSSM (`QueryPssm`), whose `data` has one row per column of the PSSM
    /// and no sentinel row. The gapped start's window of a one-hit HSP of negative length can
    /// read past `len()` (`gapalign::pssm_gapped_start`, which refuses a window past these
    /// rows). `None` (the default) for the other rows: RPS-BLAST's profiles, whose searches never
    /// run that check (their preliminary stage calls the unchecked
    /// `gapalign::pssm_get_start_for_gapped_alignment`, `rps_search::prelim`), and whose rows go
    /// on past each profile's last one in the matrix of every profile.
    #[inline(always)]
    fn matrix_rows(&self) -> Option<usize> {
        None
    }
    /// Called by the extension to the right (`pssm_extend_right`) when it scored every position
    /// up to its bound without stopping: `end` is the query position after the last one scored,
    /// `letter` the subject's letter after it (`None` at the subject's end). Where NCBI's bound
    /// lies past this one (RPS-BLAST's concatenated length above its rows, `rps_search::RpsRows`)
    /// and the subject has a letter left, NCBI scores one more row: its score for `letter`, which
    /// the extension adds as NCBI's loop does. `None` (every other PSSM, whose bound is its rows)
    /// ends the extension there.
    #[inline(always)]
    fn past_end(&self, _end: i32, _letter: Option<u8>) -> Option<i32> {
        None
    }
    /// Called after the extension scored the row of `past_end` and went on: `end` is the query
    /// position after it, `subject_left` whether the subject has letters after it (NCBI's loop
    /// then reads past `past_end`'s row too).
    #[inline(always)]
    fn past_end_continues(&self, _end: i32, _subject_left: bool) {}
    /// Whether the gapped alignment reports the letters it reads in `row`, a row this PSSM gave
    /// (`letters_read`): rpstblastn's row after the rows without composition-based statistics,
    /// which NCBI's alignment reads cell by cell and whose letters can lie past the `.rps` file's
    /// last page (`rps_search::profile::MappedRows`). `false` for every other PSSM.
    #[inline(always)]
    fn reads_by_letter(&self, _row: &[i32; BLASTAA_SIZE]) -> bool {
        false
    }
    /// The letters (columns) that the alignment read in `row`, a row of `reads_by_letter`.
    #[inline(always)]
    fn letters_read(&self, _row: &[i32; BLASTAA_SIZE], _letters: impl Iterator<Item = u8>) {}
}

/// The PSSM of a query: `rows[position][residue]`, as NCBI's `psi_matrix->pssm->data`, one row
/// per column of the PSSM. The query's positions are the first `len()` rows; the rows after them
/// (`past`, 0 but for `QueryPssm::of_range`) are NCBI's too and are read only where NCBI reads
/// past the query: the gapped start's window of a one-hit HSP of negative length, and the
/// alignment from a start it puts past the query.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct QueryPssm {
    pub(crate) rows: Vec<[i32; BLASTAA_SIZE]>,
    past: usize,
}

impl QueryPssm {
    /// The PSSM whose rows are the query's positions.
    pub(crate) fn new(rows: Vec<[i32; BLASTAA_SIZE]>) -> Self {
        Self { rows, past: 0 }
    }

    /// The PSSM of a record whose query is its first `query_len` positions' offsets: psiblast's
    /// and deltablast's rounds 2 and later with `-query_loc`, where the query stays round 1's
    /// range while the PSSM is the whole record's, one row per letter of the record
    /// (NCBI's `PsiBlastSetupScoreBlock` builds its score matrix with one column per letter of
    /// the record, psiblast_aux_priv.cpp:130-144), and the range's offset q reads the record's
    /// row q (`pssm_search::PsiSearch::from_engine`). Every row is kept, as NCBI's matrix holds
    /// it.
    ///
    /// NCBI reference (598d8ae6): c++/src/algo/blast/api/psiblast_aux_priv.cpp:130-144
    pub(crate) fn of_range(rows: Vec<[i32; BLASTAA_SIZE]>, query_len: usize) -> Self {
        assert!(query_len <= rows.len(), "a range longer than its PSSM");
        let past = rows.len() - query_len;
        Self { rows, past }
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_stat.c:805-814
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_psi_priv.c:65-85
impl PssmRows for QueryPssm {
    #[inline(always)]
    fn matrix_rows(&self) -> Option<usize> {
        Some(self.rows.len())
    }

    #[inline(always)]
    fn row(&self, pos: usize) -> &[i32; BLASTAA_SIZE] {
        &self.rows[pos]
    }

    #[inline(always)]
    fn len(&self) -> usize {
        self.rows.len() - self.past
    }
}
