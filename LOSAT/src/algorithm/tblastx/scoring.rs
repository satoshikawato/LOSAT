//! The substitution scores of one TBLASTX search: BLOSUM62, or the matrix that `-matrix` names.
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_setup.c:383-387
//!
//! The search reads its matrix through [`TbxScore`], chosen once before the search
//! (`blast_engine::run_impl::run_in_pool`). BLOSUM62's instance ([`Blosum62Score`], no data)
//! reads `blosum62_score`'s scores from their rows at a static address
//! (`BLOSUM62_NCBISTDAA_ROWS`) and takes the paths built on BLOSUM62's scores (the batch table
//! of TBXLUT, the table walks of TBXUNGAP with the sentinel walks of TBXUNGAPSENT, the AVX2
//! reevaluation). The other matrices' instance ([`MatrixScore`]) reads the rows of the matrix
//! (`protein_score_rows`): PAIRLUT builds its group tables with the matrix's scores and the
//! units of PAIRPAR run wherever `decide` takes the batch, the reference frame loop builds NCBI's
//! table with them (`build_ncbi_lookup_for_profile`), and both two-hit extensions take the table
//! walks of TBXUNGAP with a byte table of the matrix ([`TbxScore::table_two_hit`]).
//!
//! The other instance also runs every search of a word length other than 3 (`-word_size` 2 or
//! 4, NCBI's 2..=4; BLOSUM62 too): it holds the word length ([`TbxScore::word`]), which BLOSUM62's
//! instance fixes at 3. Its two-hit extensions take the table walks and the sentinel walks with
//! the word loop over that length (`two_hit_in2`, `two_hit_in4`, `two_hit_sent_in::<W>` and
//! `two_hit_sent_walks::<W>` for `W` in 2..=4, the matrix's byte table), and the reference two-hit extension, whose loop over the
//! word reads the length, for the calls those do not cover. The unit path takes every word length:
//! the group tables of 2- and 3-letter words come from the 16-bit direct builder
//! (`x_pair_lut::x_direct_covers`), those of 4-letter words from the joint builder of 32-bit
//! indices (`x_pair_lut_wide.rs`); its units take the sentinel walks of 2- and 3-letter words
//! ([`TbxScore::sent_two_hit_of`]) and the table walks at 4 letters.

use super::extension::{
    extend_hit_two_hit_sent, extend_hit_two_hit_sent_refused, extend_hit_two_hit_with,
    matrix_walk_table, two_hit_in, two_hit_in2, two_hit_in4, two_hit_sent_in, two_hit_sent_walks,
    x_blosum62_sent_keys, x_sent_x_drop, InBatch, MatrixWalkTable, TwoHit, XSentFrame,
};
use crate::algorithm::common::x_key_walk::KeyTable;
use crate::config::ScoringMatrix;
use crate::utils::matrix::{protein_score, protein_score_rows, ScoreRows, BLOSUM62_NCBISTDAA_ROWS};

/// The scores of a search's matrix, `matrix[a][b]` of NCBI's score block.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:846-849
pub(crate) trait TbxScore: Copy + Send + Sync {
    /// `true` for BLOSUM62's instance: the search keeps the paths built on BLOSUM62's scores.
    const BLOSUM62: bool;

    /// The score of the NCBISTDAA letters `a` (query) and `b` (subject).
    fn score(self, a: u8, b: u8) -> i32;

    /// The matrix.
    fn matrix(self) -> ScoringMatrix;

    /// The word length of the search's lookup table (`-word_size`): 3 for BLOSUM62's instance.
    ///
    /// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:237
    #[inline(always)]
    fn word(self) -> usize {
        3
    }

    /// Whether the matrix's extensions may take the walks that the sentinels stop
    /// (LOSAT_X_TBXUNGAPSENT): its byte table exists and stops at a sentinel.
    fn x_sent_walks(self) -> bool {
        false
    }

    /// `extend_hit_two_hit_with(self, &q_full[1..q_full.len() - 1], qb, &s[1..s.len() - 1], ..,
    /// false)`, `s` the buffer of `s_full` and the subject offsets with its base (`XSentFrame`), with
    /// the walks the sentinels stop.
    ///
    /// SAFETY: `self.x_sent_walks()`, `q_full` is a context buffer `sent_contexts` accepted and
    /// `s_full` has a frame buffer `sent_subject` accepted and a base that `s_right_off` is not
    /// below; the word at `q_right_off` and `s_right_off` less the base lies in the letters
    /// (`extend_hit_two_hit_fitting`).
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:1089-1158 `s_BlastAaExtendTwoHit`.
    #[inline(always)]
    unsafe fn sent_two_hit(
        self,
        q_full: &[u8],
        qb: InBatch<'_>,
        s_full: XSentFrame<'_>,
        s_left_off: usize,
        s_right_off: usize,
        q_right_off: usize,
        x_drop: i32,
    ) -> TwoHit {
        self.x_sent_refused(
            q_full,
            qb,
            s_full.full,
            s_full.base,
            s_left_off,
            s_right_off,
            q_right_off,
            x_drop,
        )
    }

    /// The keys of the matrix's table for the sentinel walks; `None` without one (BLOSUM62: with
    /// LOSAT_X_TBXUNGAPSENT off). Only the units `x_unit_sent` accepts take them (`x_unit_keys`).
    fn x_sent_keys(self) -> Option<&'static KeyTable> {
        None
    }

    /// The calls the sentinel walks do not take (an X-drop outside 1..=127; `sent_two_hit` also
    /// refuses a word past the letters, which a lookup hit's is not), by `extend_hit_two_hit_with`,
    /// out of the callers' code. The frame comes as its two parts, `s_buf` and `s_base` (`XSentFrame`):
    /// as one argument it is passed in memory, which the callers wrote for every hit they extend.
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:1089-1158 `s_BlastAaExtendTwoHit`.
    #[cold]
    #[inline(never)]
    fn x_sent_refused(
        self,
        q_full: &[u8],
        qb: InBatch<'_>,
        s_buf: &[u8],
        s_base: usize,
        s_left_off: usize,
        s_right_off: usize,
        q_right_off: usize,
        x_drop: i32,
    ) -> TwoHit {
        XSentFrame {
            full: s_buf,
            base: s_base,
        }
        .on_letters(s_left_off, s_right_off, |s_seq, s_left_off, s_right_off| {
            extend_hit_two_hit_with(
                self,
                &q_full[1..q_full.len() - 1],
                qb,
                s_seq,
                s_left_off,
                s_right_off,
                q_right_off,
                x_drop,
                false,
            )
        })
    }

    /// `sent_two_hit` for a search of `W`-letter words on the keys `keys`, both chosen by the caller
    /// instead of at every call: the unit path's extensions (`x_hit`, the batched `resolve`), whose
    /// units hold the keys and take the instance of the search's word length (the dispatches of
    /// x_tbx_hitbf.rs, such as `scan_unit_or_bf`, once per unit). BLOSUM62's instance has 3-letter
    /// words only.
    ///
    /// SAFETY: those of `sent_two_hit`, `self.word() == W`, and `keys` is `self.x_sent_keys()`.
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:1089-1158 `s_BlastAaExtendTwoHit` (`word_size` W).
    #[inline(always)]
    unsafe fn sent_two_hit_of<const W: usize>(
        self,
        keys: &KeyTable,
        q_full: &[u8],
        qb: InBatch<'_>,
        s_full: XSentFrame<'_>,
        s_left_off: usize,
        s_right_off: usize,
        q_right_off: usize,
        x_drop: i32,
    ) -> TwoHit {
        // The dispatches in `x_tbx_hitbf.rs` choose W from `word()` and check it (a release
        // assert in the arm of SENT = 3).
        debug_assert_eq!(W, self.word());
        let tab = keys.as_ptr();
        if x_sent_x_drop(x_drop) {
            // SAFETY: the caller's; the X-drop is tested.
            unsafe {
                match W {
                    2 => {
                        return two_hit_sent_walks::<2>(
                            tab,
                            q_full,
                            s_full,
                            s_left_off,
                            s_right_off,
                            q_right_off,
                            x_drop,
                        )
                    }
                    3 => {
                        return two_hit_sent_walks::<3>(
                            tab,
                            q_full,
                            s_full,
                            s_left_off,
                            s_right_off,
                            q_right_off,
                            x_drop,
                        )
                    }
                    4 => {
                        return two_hit_sent_walks::<4>(
                            tab,
                            q_full,
                            s_full,
                            s_left_off,
                            s_right_off,
                            q_right_off,
                            x_drop,
                        )
                    }
                    // An instance the caller never runs.
                    _ => {}
                }
            }
        }
        self.x_sent_refused(
            q_full,
            qb,
            s_full.full,
            s_full.base,
            s_left_off,
            s_right_off,
            q_right_off,
            x_drop,
        )
    }

    /// `extend_hit_two_hit_reference(self, ..)` (debug output off) from the table walks of
    /// TBXUNGAP with the matrix's byte table, or `None` when the reference has to run. BLOSUM62's
    /// instance takes `extend_hit_two_hit_with` instead.
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:1089-1158 `s_BlastAaExtendTwoHit`.
    #[inline(always)]
    fn table_two_hit(
        self,
        _q_seq: &[u8],
        _s_seq: &[u8],
        _s_left_off: usize,
        _s_right_off: usize,
        _q_right_off: usize,
        _x_drop: i32,
    ) -> Option<TwoHit> {
        None
    }
}

/// BLOSUM62, `blosum62_score` read from its rows at their static address (NCBI's
/// `matrix[a][b]`, two loads; `BLOSUM62_NCBISTDAA_ROWS`).
#[derive(Clone, Copy, Debug, Default)]
pub(crate) struct Blosum62Score;

impl TbxScore for Blosum62Score {
    const BLOSUM62: bool = true;

    #[inline(always)]
    fn score(self, a: u8, b: u8) -> i32 {
        BLOSUM62_NCBISTDAA_ROWS.score(a, b)
    }

    #[inline(always)]
    fn matrix(self) -> ScoringMatrix {
        ScoringMatrix::Blosum62
    }

    #[inline(always)]
    fn x_sent_walks(self) -> bool {
        true
    }

    fn x_sent_keys(self) -> Option<&'static KeyTable> {
        x_blosum62_sent_keys()
    }

    #[inline(always)]
    fn x_sent_refused(
        self,
        q_full: &[u8],
        qb: InBatch<'_>,
        s_buf: &[u8],
        s_base: usize,
        s_left_off: usize,
        s_right_off: usize,
        q_right_off: usize,
        x_drop: i32,
    ) -> TwoHit {
        extend_hit_two_hit_sent_refused(
            q_full,
            qb,
            s_buf,
            s_base,
            s_left_off,
            s_right_off,
            q_right_off,
            x_drop,
        )
    }

    #[inline(always)]
    unsafe fn sent_two_hit(
        self,
        q_full: &[u8],
        qb: InBatch<'_>,
        s_full: XSentFrame<'_>,
        s_left_off: usize,
        s_right_off: usize,
        q_right_off: usize,
        x_drop: i32,
    ) -> TwoHit {
        // SAFETY: the caller's.
        unsafe {
            extend_hit_two_hit_sent(
                q_full,
                qb,
                s_full,
                s_left_off,
                s_right_off,
                q_right_off,
                x_drop,
            )
        }
    }
}

/// A matrix other than BLOSUM62, or any matrix with a word length other than 3: the matrix's
/// scores of every two bytes as NCBI fills its score block (`protein_score`, read from
/// `protein_score_rows`), its word length and the byte table of its two-hit walks.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_stat.c:1559-1592
#[derive(Clone, Copy)]
pub(crate) struct MatrixScore {
    matrix: ScoringMatrix,
    /// `-word_size` (`TbxScore::word`).
    word: usize,
    /// The matrix's rows (`protein_score_rows`, a table of the process).
    rows: &'static ScoreRows,
    /// The byte table of the two-hit walks (`TbxScore::table_two_hit`), a static of the matrix;
    /// `None` if a score does not fit it.
    walk: Option<&'static MatrixWalkTable>,
}

impl MatrixScore {
    /// The scores of `matrix` for a search of 3-letter words.
    #[cfg(test)]
    pub(crate) fn new(matrix: ScoringMatrix) -> Self {
        Self::with_word(matrix, 3)
    }

    /// The scores of `matrix` for a search of `word`-letter words (`-word_size`).
    pub(crate) fn with_word(matrix: ScoringMatrix, word: usize) -> Self {
        let rows = protein_score_rows(matrix);
        let walk = matrix_walk_table(matrix, |a, b| rows.score(a, b));
        Self {
            matrix,
            word,
            rows,
            walk,
        }
    }
}

impl TbxScore for MatrixScore {
    const BLOSUM62: bool = false;

    // `protein_score` of every two bytes (`protein_score_rows`).
    #[inline(always)]
    fn score(self, a: u8, b: u8) -> i32 {
        self.rows.score(a, b)
    }

    fn matrix(self) -> ScoringMatrix {
        self.matrix
    }

    #[inline(always)]
    fn word(self) -> usize {
        self.word
    }

    // The walks take words of 2..=4 letters (`sent_two_hit`).
    #[inline(always)]
    fn x_sent_walks(self) -> bool {
        (2..=4).contains(&self.word) && self.walk.is_some_and(MatrixWalkTable::x_sentinels_stop)
    }

    #[inline(always)]
    unsafe fn sent_two_hit(
        self,
        q_full: &[u8],
        qb: InBatch<'_>,
        s_full: XSentFrame<'_>,
        s_left_off: usize,
        s_right_off: usize,
        q_right_off: usize,
        x_drop: i32,
    ) -> TwoHit {
        // SAFETY: the caller's; `x_sent_walks` holds, so the table exists and stops at a sentinel
        // (and the word has 2..=4 letters).
        let walks = unsafe {
            let t = self.walk.unwrap_unchecked();
            // The walks with the word loop over `self.word` letters (`TbxScore::word`), as in
            // `table_two_hit`.
            match self.word {
                3 => two_hit_sent_in::<3>(
                    t,
                    q_full,
                    s_full,
                    s_left_off,
                    s_right_off,
                    q_right_off,
                    x_drop,
                ),
                2 => two_hit_sent_in::<2>(
                    t,
                    q_full,
                    s_full,
                    s_left_off,
                    s_right_off,
                    q_right_off,
                    x_drop,
                ),
                4 => two_hit_sent_in::<4>(
                    t,
                    q_full,
                    s_full,
                    s_left_off,
                    s_right_off,
                    q_right_off,
                    x_drop,
                ),
                _ => None,
            }
        };
        match walks {
            Some(r) => r,
            None => self.x_sent_refused(
                q_full,
                qb,
                s_full.full,
                s_full.base,
                s_left_off,
                s_right_off,
                q_right_off,
                x_drop,
            ),
        }
    }

    fn x_sent_keys(self) -> Option<&'static KeyTable> {
        self.walk.map(MatrixWalkTable::x_keys)
    }

    #[inline(always)]
    fn table_two_hit(
        self,
        q_seq: &[u8],
        s_seq: &[u8],
        s_left_off: usize,
        s_right_off: usize,
        q_right_off: usize,
        x_drop: i32,
    ) -> Option<TwoHit> {
        // The walks with the word loop over `self.word` letters (`TbxScore::word`); another word
        // length takes the reference.
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:1104-1108 (`word_size`, the lookup
        // table's word length)
        let t = self.walk?;
        match self.word {
            3 => two_hit_in(
                t,
                q_seq,
                s_seq,
                s_left_off,
                s_right_off,
                q_right_off,
                x_drop,
            ),
            2 => two_hit_in2(
                t,
                q_seq,
                s_seq,
                s_left_off,
                s_right_off,
                q_right_off,
                x_drop,
            ),
            4 => two_hit_in4(
                t,
                q_seq,
                s_seq,
                s_left_off,
                s_right_off,
                q_right_off,
                x_drop,
            ),
            _ => None,
        }
    }
}

/// A matrix other than BLOSUM62 in the reports' identities and positives
/// (`report::set_displayed_identities`, `report::engine_counts`, `report::PairwiseRows`), read
/// from `protein_score`. The reports pass BLOSUM62 as [`Blosum62Score`].
impl TbxScore for ScoringMatrix {
    const BLOSUM62: bool = false;

    fn score(self, a: u8, b: u8) -> i32 {
        protein_score(self, a, b)
    }

    fn matrix(self) -> ScoringMatrix {
        self
    }
}

#[cfg(test)]
#[path = "scoring_tests.rs"]
mod tests;
