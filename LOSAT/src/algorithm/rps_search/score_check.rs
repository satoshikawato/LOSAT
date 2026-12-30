//! LOSAT's refusal of a profile whose scores can leave the 32 bits of the gapped alignments' sums
//! (NCBI's `Int4`, whose overflow is undefined behavior in C). `makeprofiledb` writes no such
//! profile from ordinary input; a scoremat or a database made by hand can hold one.
//!
//! A search asks it of a profile before the first gapped alignment on its rows
//! (`RpsPrelim::gapped_score`), so a run reads the rows of the profiles that it aligns and no
//! others. The ungapped extensions before that point add their scores without overflow whatever
//! they are (`pssm_search::ungapped::WalkScore`): one whose score leaves 32 bits is a hit of its
//! profile, which this check then refuses. A profile that no query aligns is searched.

use std::sync::atomic::{AtomicU64, Ordering};

use anyhow::{bail, Result};

use crate::core::blast_util::BLASTAA_SIZE;

/// The lowest score whose sums stay in 32 bits: the start of a gapped extension adds up 11 scores
/// before it compares the sum (`HSP_MAX_WINDOW`), and the extension adds one to a cell of half of
/// `INT4_MIN`.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:3405-3416
const LOWEST_SCORE: i32 = i32::MIN / 11;

/// The profiles of a volume whose scores a search of the run has checked, a bit each: the
/// volume's set-up keeps them from query batch to query batch (`RpsVolumeSetup`), so a run reads a
/// profile's rows for the check once.
#[derive(Debug)]
pub(crate) struct CheckedProfiles(Box<[AtomicU64]>);

/// Two set-ups are the same whatever their searches have checked since.
impl PartialEq for CheckedProfiles {
    fn eq(&self, other: &Self) -> bool {
        self.0.len() == other.0.len()
    }
}

impl CheckedProfiles {
    /// No profile of `num_profiles` checked.
    pub(crate) fn new(num_profiles: usize) -> Self {
        Self(
            (0..num_profiles.div_ceil(64))
                .map(|_| AtomicU64::new(0))
                .collect(),
        )
    }

    // (Relaxed: a bit stands for nothing but the check itself, which a thread that does not see it
    // yet makes again with the same result.)
    fn contains(&self, profile: usize) -> bool {
        self.0
            .get(profile / 64)
            .is_some_and(|bits| bits.load(Ordering::Relaxed) >> (profile % 64) & 1 != 0)
    }

    fn insert(&self, profile: usize) {
        if let Some(bits) = self.0.get(profile / 64) {
            bits.fetch_or(1 << (profile % 64), Ordering::Relaxed);
        }
    }
}

/// The check of the scores of a volume's profiles.
#[derive(Clone, Copy)]
pub(crate) struct ScoreCheck<'a> {
    /// `None` for a volume that the set-up has not checked: every question reads the rows.
    pub(crate) checked: Option<&'a CheckedProfiles>,
    /// The columns of the `.rps` file (the letters that a search reads).
    pub(crate) alphabet: usize,
    /// The program of LOSAT's refusals.
    pub(crate) program: &'static str,
}

impl ScoreCheck<'_> {
    /// The refusal of the profile `profile`, whose rows in `rows` are those of `offsets` (with its
    /// sentinel row), if its scores can leave 32 bits.
    #[inline]
    pub(crate) fn profile(
        &self,
        profile: usize,
        rows: &[[i32; BLASTAA_SIZE]],
        offsets: &[i32],
    ) -> Result<()> {
        if self
            .checked
            .is_some_and(|checked| checked.contains(profile))
        {
            return Ok(());
        }
        self.rows(
            profile,
            &rows[offsets[profile] as usize..offsets[profile + 1] as usize],
        )?;
        if let Some(checked) = self.checked {
            checked.insert(profile);
        }
        Ok(())
    }

    /// The refusal of the profile `profile` whose alignments read `rows`, if their scores can leave
    /// 32 bits: an alignment uses each row at most once, so none scores more than the sum of the
    /// rows' best scores above 0.
    ///
    /// NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_gapalign.h
    /// (`BlastGapAlignStruct::score` is an `Int4`)
    #[cold]
    #[inline(never)]
    pub(crate) fn rows(&self, profile: usize, rows: &[[i32; BLASTAA_SIZE]]) -> Result<()> {
        let (mut bound, mut lowest) = (0i64, 0i32);
        for row in rows {
            let mut best = 0i32;
            for &score in &row[..self.alphabet] {
                best = best.max(score);
                lowest = lowest.min(score);
            }
            bound += i64::from(best);
        }
        if bound > i64::from(i32::MAX) {
            bail!(
                "a profile database whose profile {profile} can score {bound} (above 2147483647, where NCBI BLAST+'s 32-bit scores overflow) is not supported by LOSAT's {}",
                self.program
            );
        }
        if lowest < LOWEST_SCORE {
            bail!(
                "a profile database with a score of {lowest} (below {LOWEST_SCORE}, where NCBI BLAST+'s 32-bit scores can overflow) is not supported by LOSAT's {}",
                self.program
            );
        }
        Ok(())
    }
}

#[cfg(test)]
#[path = "score_check_tests.rs"]
mod tests;
