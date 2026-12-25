//! No NCBI counterpart: the NCBI query batches whose queries one lookup table holds, and what the
//! search keeps apart for each of them.
//!
//! NCBI searches a query batch with one concatenated query, one lookup table and one diagonal hash
//! (blast_engine.c:991-1041, blast_extend.c:122-134). Two of a batch's results depend on what else
//! is in the same search:
//! - the diagonal hash: an insert takes over the first stale cell of its bucket, whatever the
//!   cell's diagonal (na_ungapped.c:407-425), so every diagonal of a bucket can change the
//!   decisions on the others. Each batch therefore has a hash of its own (`BatchHashes`), carried
//!   over the chunks as NCBI carries its one (blast_extend.c:159-182);
//! - the ungapped extensions: their loops are bounded by the ends of the concatenated query, not of
//!   the context (na_ungapped.c:163-204, 286, 315-316), and the approximate one reads the letters
//!   across a sentinel. Each batch therefore extends in its own letters (`BatchQuery`).
//!
//! The pairs of one table keep the offsets in the whole concatenated query, also in the diagonals: a
//! batch that starts at `b` has every diagonal moved by `-b`. The bucket of a diagonal is its product
//! with an odd constant modulo 512 (na_ungapped.c:368, 404), so equal buckets stay equal and
//! different ones different, and the chains hold the same cells in the same order: every decision is
//! that of the batch's own offsets.
//!
//! A search of one batch runs the same steps with nothing chosen per pair: `PairTables` is fixed for
//! one batch or for several at compile time (`SEVERAL`), by one test per call of a fold.

use super::super::super::extension::{
    extend_hit_ungapped_approx_ncbi, extend_hit_ungapped_exact_ncbi, UngappedData,
};
use super::diag_spec::{ChunkEnd, OrdinalCheck};
use super::{DiagHashTable, QueryContext};
use crate::algorithm::blastn::alignment::gapped::BlastnaMatrix;
use std::ops::Range;

/// The batches of one lookup table, in the order of their queries.
pub(super) struct QueryBatches {
    /// Each batch's letters in the concatenated query without its first sentinel: from its first
    /// context's first letter to its last context's last one.
    ///
    /// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_setup_cxx.cpp:654
    /// (`BlastSeqBlkSetSequence` with `buflen - 2`: neither sentinel is in `query->length`) and
    /// c++/src/algo/blast/core/blast_util.c:147-161 (`sequence` is the buffer after the first one)
    letters: Vec<Range<usize>>,
    /// The batch of each context.
    of_context: Vec<u32>,
}

impl QueryBatches {
    /// The batches that end before the contexts `context_ends` (each above the one before, the last
    /// one the number of contexts) in a concatenated query of `query_length` letters.
    pub(super) fn new(
        contexts: &[QueryContext],
        context_ends: &[usize],
        query_length: usize,
    ) -> Self {
        let mut letters = Vec::with_capacity(context_ends.len());
        let mut of_context = Vec::with_capacity(contexts.len());
        let mut start = 0;
        for (batch, &context_end) in context_ends.iter().enumerate() {
            // One sentinel lies between two contexts, so also between two batches.
            let (end, next) = match contexts.get(context_end) {
                Some(next) => (next.query_offset as usize - 1, next.query_offset as usize),
                None => (query_length, query_length),
            };
            letters.push(start..end);
            of_context.resize(context_end, batch as u32);
            start = next;
        }
        assert_eq!(of_context.len(), contexts.len());
        Self {
            letters,
            of_context,
        }
    }

    /// The one batch of a search's lookup table (`contexts` are all of its contexts).
    pub(super) fn of_search(contexts: &[QueryContext], query_length: usize) -> Self {
        #[cfg(test)]
        if EACH_QUERY_A_BATCH.with(std::cell::Cell::get) {
            let ends: Vec<usize> = (1..=contexts.len())
                .filter(|&c| {
                    contexts
                        .get(c)
                        .is_none_or(|next| next.query_idx != contexts[c - 1].query_idx)
                })
                .collect();
            return Self::new(contexts, &ends, query_length);
        }
        Self::new(contexts, &[contexts.len()], query_length)
    }

    pub(super) fn len(&self) -> usize {
        self.letters.len()
    }
}

#[cfg(test)]
thread_local! {
    /// The searches of this thread take each query as an NCBI batch of its own.
    static EACH_QUERY_A_BATCH: std::cell::Cell<bool> = const { std::cell::Cell::new(false) };
}

/// The letters the ungapped extensions of a batch's hits may read: NCBI's `query->sequence` of the
/// batch, and where it starts in the table's concatenated query.
#[derive(Clone, Copy)]
pub(super) struct BatchQuery<'a> {
    letters: &'a [u8],
    start: usize,
}

impl BatchQuery<'_> {
    /// `s_NuclUngappedExtendExact` from `q_off`, an offset in the table's concatenated query (as is
    /// the start returned).
    ///
    /// NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:148-258
    #[allow(clippy::too_many_arguments)]
    #[inline(always)]
    pub(super) fn extend_exact(
        &self,
        subject: &[u8],
        q_off: usize,
        s_off: usize,
        s_len: usize,
        x_dropoff: i32,
        matrix: &BlastnaMatrix,
    ) -> UngappedData {
        let mut hit = extend_hit_ungapped_exact_ncbi(
            self.letters,
            subject,
            q_off - self.start,
            s_off,
            s_len,
            x_dropoff,
            matrix,
        );
        hit.q_start += self.start;
        hit
    }

    /// `s_NuclUngappedExtend`, with the offsets of `extend_exact`.
    ///
    /// NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:261-349
    #[allow(clippy::too_many_arguments)]
    #[inline(always)]
    pub(super) fn extend_approx(
        &self,
        subject: &[u8],
        q_off: usize,
        s_off: usize,
        s_match_end: usize,
        s_len: usize,
        x_dropoff: i32,
        score_table: &[i32; 256],
        reduced_cutoff: i32,
        matrix: &BlastnaMatrix,
    ) -> UngappedData {
        let mut hit = extend_hit_ungapped_approx_ncbi(
            self.letters,
            subject,
            q_off - self.start,
            s_off,
            s_match_end,
            s_len,
            x_dropoff,
            score_table,
            reduced_cutoff,
            matrix,
        );
        hit.q_start += self.start;
        hit
    }
}

/// The diagonal tables (`T`, one per batch) and the letters that a fold's pairs go to. `SEVERAL` is
/// `false` for a table of one batch, whose fold then chooses nothing per pair.
pub(super) struct PairTables<'s, T, const SEVERAL: bool> {
    first: &'s mut T,
    rest: &'s mut [T],
    batches: &'s QueryBatches,
    query: &'s [u8],
}

impl<'s, T, const SEVERAL: bool> PairTables<'s, T, SEVERAL> {
    #[inline(always)]
    pub(super) fn new(tables: &'s mut [T], batches: &'s QueryBatches, query: &'s [u8]) -> Self {
        assert!(tables.len() == batches.len() && SEVERAL == (tables.len() > 1));
        let (first, rest) = tables.split_first_mut().expect("a table for each batch");
        Self {
            first,
            rest,
            batches,
            query,
        }
    }

    /// The diagonal table of the batch of `context`.
    #[inline(always)]
    pub(super) fn table(&mut self, context: usize) -> &mut T {
        if SEVERAL {
            let batch = self.batches.of_context[context] as usize;
            if batch > 0 {
                return &mut self.rest[batch - 1];
            }
        }
        &mut *self.first
    }

    /// The letters of the batch of `context`.
    #[inline(always)]
    pub(super) fn query(&self, context: usize) -> BatchQuery<'s> {
        if SEVERAL {
            let letters = &self.batches.letters[self.batches.of_context[context] as usize];
            BatchQuery {
                letters: &self.query[letters.clone()],
                start: letters.start,
            }
        } else {
            BatchQuery {
                letters: self.query,
                start: 0,
            }
        }
    }
}

/// A thread's diagonal hashes, one per batch of the lookup table. Every hash sees the same chunks, so
/// all have one offset. What a chunk counts once for the whole table (its scan, its saved hits, its
/// gapped extensions) is noted on the first.
///
/// NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_extend.h:97-106
pub(super) struct BatchHashes {
    pub(super) tables: Vec<DiagHashTable>,
}

impl BatchHashes {
    pub(super) fn new(window: i32, batches: usize) -> Self {
        Self {
            tables: (0..batches).map(|_| DiagHashTable::new(window)).collect(),
        }
    }

    pub(super) fn first(&mut self) -> &mut DiagHashTable {
        &mut self.tables[0]
    }

    /// `DiagHashTable::begin_spec` for every batch.
    pub(super) fn begin_spec(&mut self) {
        self.tables.iter_mut().for_each(DiagHashTable::begin_spec);
    }

    /// `DiagHashTable::is_spec` (the hashes of a thread are searched one way).
    #[cfg(all(
        feature = "parallel",
        any(not(target_arch = "wasm32"), feature = "wasm-threads")
    ))]
    pub(super) fn is_spec(&self) -> bool {
        self.tables[0].is_spec()
    }

    /// `DiagHashTable::take_spec_chunks`, of the one batch.
    pub(super) fn take_spec_chunks(&mut self) -> Vec<ChunkEnd> {
        only(&mut self.tables).take_spec_chunks()
    }

    /// `DiagHashTable::append_spec_chunks`, of the one batch.
    #[cfg(all(
        feature = "parallel",
        any(not(target_arch = "wasm32"), feature = "wasm-threads")
    ))]
    pub(super) fn append_spec_chunks(&mut self, chunks: Vec<ChunkEnd>) {
        only(&mut self.tables).append_spec_chunks(chunks);
    }
}

/// The checks in ordinal order of the chunks searched without the one-thread history
/// (`OrdinalCheck`), one per batch of the lookup table: a batch's decisions depend on its own hash
/// only. A sequence is handed over for one batch so far.
pub(super) struct OrdinalChecks {
    checks: Vec<OrdinalCheck>,
}

impl OrdinalChecks {
    /// `OrdinalCheck::new` for every batch.
    pub(super) fn new(window: i32, batches: usize) -> Self {
        Self {
            checks: (0..batches).map(|_| OrdinalCheck::new(window)).collect(),
        }
    }

    /// `OrdinalCheck::of_table` for every batch.
    #[cfg(all(
        feature = "parallel",
        any(not(target_arch = "wasm32"), feature = "wasm-threads")
    ))]
    pub(super) fn of_tables(hashes: &BatchHashes) -> Self {
        Self {
            checks: hashes.tables.iter().map(OrdinalCheck::of_table).collect(),
        }
    }

    /// `OrdinalCheck::check`, of the one batch.
    pub(super) fn check(&mut self, chunks: &[ChunkEnd]) -> bool {
        only(&mut self.checks).check(chunks)
    }

    /// `OrdinalCheck::begin_again` for every batch: a sequence is searched again for all of them.
    pub(super) fn begin_again(&self, hashes: &mut BatchHashes) {
        for (check, table) in self.checks.iter().zip(&mut hashes.tables) {
            check.begin_again(table);
        }
    }

    /// `OrdinalCheck::searched_again` for every batch.
    pub(super) fn searched_again(&mut self, hashes: &BatchHashes) {
        for (check, table) in self.checks.iter_mut().zip(&hashes.tables) {
            check.searched_again(table);
        }
    }
}

/// The one batch's item: the hand-over of a parallel stage takes the chunks of one batch.
fn only<T>(items: &mut [T]) -> &mut T {
    match items {
        [item] => item,
        _ => unreachable!("the hand-over in ordinal order takes a table of one batch"),
    }
}

#[cfg(test)]
#[path = "query_batches_tests.rs"]
mod tests;
