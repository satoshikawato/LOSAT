//! The ungapped Karlin-Altschul block of a blastn query context, from its composition.
//!
//! NCBI computes one block per context. The scores of a query of A, C, G, T and N are a match and a
//! mismatch, with the probabilities 1/4 and 3/4 whatever its letters, up to the rounding of their
//! sums, so the contexts of a search share few score profiles (31,168 cDNAs, 62,336 contexts: at most 20).
//! The block is a function of the profile alone: each thread keeps the blocks of the last profiles
//! it computed, with NCBI's operations, and a context with one of them takes the same bits
//! (`Blocks`).

use crate::stats::{
    compute_karlin_params_ungapped, score_freq_profile_from_probabilities, KarlinParams,
    ScoreFreqProfile,
};
use std::cell::RefCell;

use super::alignment::build_blastna_matrix;
use super::alignment::gapped::BlastnaMatrix;

const BLASTNA_SIZE: usize = 16;
const BLASTNA_N: usize = 14;
const BLASTNA_GAP: usize = 15;

/// The profiles a thread keeps for one reward and penalty; the oldest one makes room for a new one.
/// Queries with ambiguity codes can have a profile each.
const KEPT_PROFILES: usize = 32;

/// The ungapped Karlin-Altschul block of a blastn query context in BLASTNA; `None` when NCBI cannot
/// compute it and marks the query invalid.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_stat.c:2778-2792
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_stat.c:2004-2013
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_setup.c:346-350
/// The residues are counted in BLASTNA without `N` and the gap, normalized, and paired
/// with the standard composition (A, C, G, T at 0.25; `Blast_ResFreqStdComp`) through the
/// BLASTNA matrix (`BlastScoreFreqCalc`, blast_stat.c:2151-2205). The minus strand of a
/// query (its reverse complement) has the same residues in another order, so its block
/// can differ in the last bits; the search computes one per strand (`scoring.rs`). A
/// query of `N` only has no counted residue, so every score probability is 0 and the
/// calculation fails.
pub(crate) fn query_ungapped_karlin_blastna(
    blastna: &[u8],
    reward: i32,
    penalty: i32,
) -> Option<KarlinParams> {
    thread_local! {
        static BLOCKS: RefCell<Option<Blocks>> = const { RefCell::new(None) };
    }
    BLOCKS.with_borrow_mut(|kept| {
        if kept
            .as_ref()
            .is_none_or(|blocks| blocks.scores != (reward, penalty))
        {
            *kept = Some(Blocks::new(reward, penalty));
        }
        kept.as_mut()?.of_context(blastna)
    })
}

/// `query_ungapped_karlin_blastna` of IUPAC letters (the tests).
#[cfg(test)]
pub(crate) fn query_ungapped_karlin(
    query: &[u8],
    reward: i32,
    penalty: i32,
) -> Option<KarlinParams> {
    query_ungapped_karlin_blastna(
        &crate::core::blast_encoding::encode_iupac_to_blastna(&query.to_ascii_uppercase()),
        reward,
        penalty,
    )
}

/// The blocks of one reward and penalty that a thread has computed, by score profile.
struct Blocks {
    scores: (i32, i32),
    matrix: BlastnaMatrix,
    kept: Vec<(ProfileKey, Option<KarlinParams>)>,
    /// The entry that the next new profile replaces once `kept` is full.
    oldest: usize,
}

impl Blocks {
    fn new(reward: i32, penalty: i32) -> Self {
        Self {
            scores: (reward, penalty),
            matrix: build_blastna_matrix(reward, penalty),
            kept: Vec::new(),
            oldest: 0,
        }
    }

    fn of_context(&mut self, blastna: &[u8]) -> Option<KarlinParams> {
        let profile = self.profile(blastna)?;
        if let Some((_, block)) = self.kept.iter().find(|(key, _)| key.is_of(&profile)) {
            return *block;
        }
        let block = compute_karlin_params_ungapped(&profile).ok();
        let entry = (ProfileKey::of(&profile), block);
        if self.kept.len() < KEPT_PROFILES {
            self.kept.push(entry);
        } else {
            self.kept[self.oldest] = entry;
            self.oldest = (self.oldest + 1) % KEPT_PROFILES;
        }
        block
    }

    /// The score profile of a context, `None` without a counted residue.
    fn profile(&self, blastna: &[u8]) -> Option<ScoreFreqProfile> {
        let mut counts = letter_counts(blastna);
        counts[BLASTNA_N] = 0.0;
        counts[BLASTNA_GAP] = 0.0;
        let sum: f64 = counts.iter().sum();
        if sum == 0.0 {
            return None;
        }
        // At most 16 residues x 4 bases: a fixed array in place of a vector grown for each query.
        let mut probabilities = [(0i32, 0f64); 64];
        let mut num_probabilities = 0usize;
        for (residue, &count) in counts.iter().enumerate() {
            if count == 0.0 {
                continue;
            }
            for base in 0..4 {
                probabilities[num_probabilities] = (
                    self.matrix[residue * BLASTNA_SIZE + base],
                    count / sum * 0.25,
                );
                num_probabilities += 1;
            }
        }
        let (reward, penalty) = self.scores;
        Some(score_freq_profile_from_probabilities(
            penalty.min(reward),
            reward.max(penalty),
            &probabilities[..num_probabilities],
        ))
    }
}

/// What `compute_karlin_params_ungapped` reads of a profile, bit for bit: the scores with a
/// probability, from which its lowest and highest score follow, and the average score.
struct ProfileKey {
    probabilities: Vec<(i32, u64)>,
    score_avg: u64,
}

impl ProfileKey {
    fn of(profile: &ScoreFreqProfile) -> Self {
        Self {
            probabilities: Self::probabilities(profile).collect(),
            score_avg: profile.score_avg().to_bits(),
        }
    }

    fn is_of(&self, profile: &ScoreFreqProfile) -> bool {
        self.score_avg == profile.score_avg().to_bits()
            && self
                .probabilities
                .iter()
                .copied()
                .eq(Self::probabilities(profile))
    }

    fn probabilities(profile: &ScoreFreqProfile) -> impl Iterator<Item = (i32, u64)> + '_ {
        (profile.obs_min()..=profile.obs_max())
            .map(|score| (score, profile.get_prob(score).to_bits()))
            .filter(|&(_, bits)| bits != 0)
    }
}

/// How often each BLASTNA code (the low four bits of a letter) occurs.
fn letter_counts(blastna: &[u8]) -> [f64; BLASTNA_SIZE] {
    /// A count within a block fits a byte, so the compiler can compare and count bytes in vectors.
    const BLOCK: usize = 224;
    // The code is a constant of each loop: a code in a variable is compared as 32 bits, slower
    // than counting the letters one by one.
    fn of_code<const CODE: u8>(block: &[u8; BLOCK]) -> u8 {
        block.iter().map(|&b| u8::from(b & 0x0f == CODE)).sum()
    }
    fn add<const N: usize>(counts: &mut [u64], found: [u8; N]) -> usize {
        let mut total = 0;
        for (count, found) in counts.iter_mut().zip(found) {
            *count += u64::from(found);
            total += usize::from(found);
        }
        total
    }
    let mut counts = [0u64; BLASTNA_SIZE];
    let (bases, others) = counts.split_at_mut(4);
    let (blocks, rest) = blastna.as_chunks::<BLOCK>();
    for b in blocks {
        let found = [
            of_code::<0>(b),
            of_code::<1>(b),
            of_code::<2>(b),
            of_code::<3>(b),
        ];
        // Most blocks hold the four bases only.
        if add(bases, found) < BLOCK {
            let found = [
                of_code::<4>(b),
                of_code::<5>(b),
                of_code::<6>(b),
                of_code::<7>(b),
                of_code::<8>(b),
                of_code::<9>(b),
                of_code::<10>(b),
                of_code::<11>(b),
                of_code::<12>(b),
                of_code::<13>(b),
                of_code::<14>(b),
                of_code::<15>(b),
            ];
            add(others, found);
        }
    }
    for &b in rest {
        counts[usize::from(b & 0x0f)] += 1;
    }
    counts.map(|count| count as f64)
}

#[cfg(test)]
#[path = "query_karlin_tests.rs"]
mod tests;
