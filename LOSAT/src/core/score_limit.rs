//! The largest alignment score that LOSAT writes.
//!
//! NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_hits.h:127
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_gapalign.c:2868-2874,3014,4715
//! An HSP's score is NCBI's `Int4`, and NCBI adds the scores of an alignment's two halves in it: a
//! sum past 2^31 - 1 wraps, so that NCBI loses the alignment (a score below 0) or, past 2^32,
//! writes another score. LOSAT forms these sums in 64 bits and holds a score that `Int4` cannot
//! hold as `Int4`'s largest value ([`alignment_score`]), which every comparison of two scores then
//! treats as the best. The search ends with [`score_limit_error`] where a list of HSPs keeps one
//! ([`past_limit`]); so it does for the score 2^31 - 1 itself, which the mark takes.

/// The mark of a score past the limit.
const LIMIT: i32 = i32::MAX;

/// The score of an alignment, or the mark where `Int4` cannot hold it.
#[inline(always)]
pub(crate) fn alignment_score(exact: i64) -> i32 {
    exact.clamp(i64::from(i32::MIN), i64::from(LIMIT)) as i32
}

/// Whether `score` is the mark.
#[inline(always)]
pub(crate) fn past_limit(score: i32) -> bool {
    score == LIMIT
}

/// The error of a nucleotide search with an alignment past the limit.
#[cold]
#[inline(never)]
pub(crate) fn score_limit_error() -> anyhow::Error {
    crate::blastinput::app::engine_error(
        "The score of an alignment is 2147483647 or more, which is too large. Use a smaller \
         -reward, and make -penalty, -gapopen and -gapextend smaller in proportion.",
    )
}

#[cfg(test)]
#[path = "score_limit_tests.rs"]
mod tests;
