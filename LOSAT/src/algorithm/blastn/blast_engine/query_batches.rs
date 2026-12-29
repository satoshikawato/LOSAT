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
//! with an odd constant modulo 512 (na_ungapped.c:368, 403), so equal buckets stay equal and
//! different ones different, and the chains hold the same cells in the same order: every decision is
//! that of the batch's own offsets.
//!
//! A search of one batch runs the same steps with nothing chosen per pair: `PairTables` is fixed for
//! one batch or for several at compile time (`SEVERAL`), by one test per call of a fold.

use super::super::super::extension::{
    extend_hit_ungapped_approx_ncbi, extend_hit_ungapped_exact_ncbi, UngappedData,
};
use super::{advance_diag_hash_offset, DiagHashTable, QueryContext, UngappedHit};
use crate::algorithm::blastn::alignment::gapped::BlastnaMatrix;
use crate::algorithm::blastn::x_ungap_count::{extend_counted_seed, SeedBound};
use crate::algorithm::common::database::PASS_BATCHES;
use std::ops::Range;
use std::sync::atomic::{AtomicU64, Ordering};

/// The batches of one lookup table, in the order of their queries.
pub(super) struct TableBatches {
    /// Each batch's letters in the concatenated query without its first sentinel: from its first
    /// context's first letter to its last context's last one.
    ///
    /// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_setup_cxx.cpp:654
    /// (`BlastSeqBlkSetSequence`: the length has neither sentinel) and
    /// c++/src/algo/blast/core/blast_util.c:147-161 (`sequence` is the buffer after the first one)
    letters: Vec<Range<usize>>,
    /// The batch of each context.
    of_context: Vec<u32>,
}

impl TableBatches {
    /// The batches that end before the contexts `context_ends` (each above the one before, the last
    /// one the number of contexts) in a concatenated query of `query_length` letters.
    pub(super) fn new(
        contexts: &[QueryContext],
        context_ends: &[usize],
        query_length: usize,
    ) -> Self {
        assert!((1..=PASS_BATCHES).contains(&context_ends.len()));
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

/// The letters the ungapped extensions of a batch's hits may read: NCBI's query sequence of the
/// batch, and where it starts in the table's concatenated query.
#[derive(Clone, Copy)]
pub(super) struct BatchQuery<'a> {
    letters: &'a [u8],
    start: usize,
}

impl<'a> BatchQuery<'a> {
    /// The letters of the batch of `context` in `query`, the table's concatenated query; with one
    /// batch (`SEVERAL` false) all of them.
    #[inline(always)]
    pub(super) fn of<const SEVERAL: bool>(
        batches: &TableBatches,
        query: &'a [u8],
        context: usize,
    ) -> Self {
        if SEVERAL {
            let letters = &batches.letters[batches.of_context[context] as usize];
            Self {
                letters: &query[letters.clone()],
                start: letters.start,
            }
        } else {
            Self {
                letters: query,
                start: 0,
            }
        }
    }

    /// `SeedBound::rejects` for a seed at `q_off`, an offset in the table's concatenated query.
    #[allow(clippy::too_many_arguments)]
    #[inline(always)]
    pub(super) fn rejects(
        &self,
        bound: &SeedBound,
        subject: &[u8],
        q_off: usize,
        s_off: usize,
        s_len: usize,
        x_dropoff: i32,
        cutoff: i32,
    ) -> bool {
        bound.rejects(
            self.letters,
            subject,
            q_off - self.start,
            s_off,
            s_len,
            x_dropoff,
            cutoff,
        )
    }

    /// `extend_exact` of a seed (`x_ungap_count::extend_counted_seed`).
    #[allow(clippy::too_many_arguments)]
    #[inline(always)]
    pub(super) fn extend_counted_seed(
        &self,
        subject: &[u8],
        q_off: usize,
        s_off: usize,
        s_len: usize,
        x_dropoff: i32,
        matrix: &BlastnaMatrix,
        seed: Option<&SeedBound>,
    ) -> UngappedData {
        let mut hit = extend_counted_seed(
            self.letters,
            subject,
            q_off - self.start,
            s_off,
            s_len,
            x_dropoff,
            matrix,
            seed,
        );
        hit.q_start += self.start;
        hit
    }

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

/// The diagonal tables (`T`, one per batch) that a fold's pairs go to. `SEVERAL` is `false` for a
/// table of one batch, whose fold then chooses nothing per pair.
pub(super) struct PairTables<'s, T, const SEVERAL: bool> {
    first: &'s mut T,
    rest: &'s mut [T],
    batches: &'s TableBatches,
}

impl<'s, T, const SEVERAL: bool> PairTables<'s, T, SEVERAL> {
    /// Of a slice of the tables.
    pub(super) fn of(tables: &'s mut [T], batches: &'s TableBatches) -> Self {
        let (first, rest) = tables.split_first_mut().expect("a table for each batch");
        Self::new(first, rest, batches)
    }

    #[inline(always)]
    pub(super) fn new(first: &'s mut T, rest: &'s mut [T], batches: &'s TableBatches) -> Self {
        debug_assert!(rest.len() + 1 == batches.len() && SEVERAL != rest.is_empty());
        Self {
            first,
            rest,
            batches,
        }
    }

    /// The first batch's table, which has what a chunk notes once for all batches.
    #[inline(always)]
    pub(super) fn first(&mut self) -> &mut T {
        &mut *self.first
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
}

/// A thread's diagonal hashes, one per batch of the lookup table. Every hash sees the same chunks, so
/// all have one offset. A chunk's scan and its gapped extensions, which are of the whole table, are
/// noted on the first; its ungapped extensions and saved hits on the hash of their batch.
///
/// NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_extend.h:97-106
pub(super) struct BatchHashes {
    pub(super) first: DiagHashTable,
    pub(super) rest: Vec<DiagHashTable>,
}

impl BatchHashes {
    pub(super) fn new(window: i32, batches: usize) -> Self {
        Self {
            first: DiagHashTable::new(window),
            rest: (1..batches).map(|_| DiagHashTable::new(window)).collect(),
        }
    }

    /// The hash of a table of one batch. The hand-over in ordinal order (`diag_spec.rs`) takes the
    /// chunks of one batch so far.
    #[inline(always)]
    pub(super) fn only(&mut self) -> &mut DiagHashTable {
        assert!(self.rest.is_empty(), "the hand-over takes one batch");
        &mut self.first
    }

    /// The end of a chunk of `subject_len` letters for the batches after the first
    /// (`advance_diag_table_offset`).
    #[inline(always)]
    pub(super) fn advance_rest(&mut self, subject_len: usize) {
        for table in &mut self.rest {
            advance_diag_hash_offset(table, subject_len);
        }
    }

    /// `DiagHashTable::begin_first` for every batch, on tables that are all searched one way.
    pub(super) fn begin_first(&mut self) -> bool {
        let first = self.first.begin_first();
        for table in &mut self.rest {
            let same = table.begin_first();
            debug_assert_eq!(same, first);
        }
        first
    }
}

/// The initial hits that the word finder saved, per batch of the lookup table: NCBI's
/// `good_init_extends` of each, which sizes the batch after it.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/na_ungapped.c:1686-1689
pub(super) struct BatchExtensions([AtomicU64; PASS_BATCHES]);

impl BatchExtensions {
    pub(super) fn new() -> Self {
        Self([const { AtomicU64::new(0) }; PASS_BATCHES])
    }

    /// The count of batch `batch`.
    #[inline(always)]
    pub(super) fn of(&self, batch: usize) -> &AtomicU64 {
        &self.0[batch]
    }

    /// Adds what a block's scan counted (`ScanEnd::counted`).
    pub(super) fn add(&self, counted: &[u64; PASS_BATCHES]) {
        for (count, &more) in self.0.iter().zip(counted) {
            count.fetch_add(more, Ordering::Relaxed);
        }
    }

    pub(super) fn counts(&self) -> [u64; PASS_BATCHES] {
        std::array::from_fn(|batch| self.0[batch].load(Ordering::Relaxed))
    }

    /// Counts the initial hits `hits` that a chunk saved, each for the batch of its context, here
    /// and on the batch's hash (`DiagHashTable::note_saved`: a table searched without the one-thread
    /// history keeps what the chunk adds, which a search of the sequence again takes back).
    #[inline(always)]
    pub(super) fn add_chunk(
        &self,
        hits: &[UngappedHit],
        batches: &TableBatches,
        hashes: &mut BatchHashes,
    ) {
        if hashes.rest.is_empty() {
            hashes.first.note_saved(hits.len());
            self.of(0).fetch_add(hits.len() as u64, Ordering::Relaxed);
        } else {
            self.add_chunk_of_several(hits, batches, hashes);
        }
    }

    #[inline(never)]
    fn add_chunk_of_several(
        &self,
        hits: &[UngappedHit],
        batches: &TableBatches,
        hashes: &mut BatchHashes,
    ) {
        let mut saved = [0usize; PASS_BATCHES];
        for hit in hits {
            saved[batches.of_context[hit.context_idx as usize] as usize] += 1;
        }
        let tables = std::iter::once(&mut hashes.first).chain(&mut hashes.rest);
        for ((table, count), saved) in tables.zip(&self.0).zip(saved) {
            table.note_saved(saved);
            count.fetch_add(saved as u64, Ordering::Relaxed);
        }
    }
}

#[cfg(test)]
#[path = "query_batches_tests.rs"]
mod tests;
