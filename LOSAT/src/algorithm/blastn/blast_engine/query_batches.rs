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
//!
//! The hand-over in ordinal order (`diag_spec.rs`) is one check per batch: a batch's decisions depend
//! on its own hash only. The batches' records of a sequence travel together (`BatchHandOver`): the
//! sequence waits when it may for every batch. A batch that does not pass is searched again alone
//! (`BatchSet`): the pairs of the others are skipped, so their hashes, counts and HSPs stay. Its new
//! HSPs replace its old ones (`TableBatches::replace`).
//!
//! The chunks of a worker's long sequence, which wait for the hand-over, are each batch's own: its list
//! of the chunk and its record wait in its hash (`BatchHashes::keep_apart`), so the hand-over settles
//! them (`OrdinalCheck::settle_batches`) and any thread merges them (`prelim_subject::merge_settled`) as
//! in the batch's own search.
//!
//! A chunk's list and a subject's hold the HSPs of all batches. Each batch's HSPs are in the order of its
//! own search there, on which later steps depend (a filter keeps the first of two HSPs that tie);
//! the order between two batches is any, and nothing reads it:
//! - the sorts of a chunk's list are stable, and the purge of common ends drops an HSP for one of the same
//!   context, next to it in a sort by context first;
//! - the merge of a chunk's list into the subject's is no such step: it swaps the HSPs of the chunks'
//!   overlap to the front, which moves the others (blast_hits.c:2890-2945), and one of any batch there, or
//!   any HSP in the later chunk, would turn the ties of all. It runs for each batch apart
//!   (`TableBatches::merge_apart`), on the lists that its own search merges. So the HSPs that a batch
//!   had before it was searched again reach no other batch either;
//! - the best-hit filter compares the HSPs of a query, the reaps and the finish of an ungapped list judge
//!   each HSP alone (its sort is stable), and the collector (`PrelimHitCollector`) and the culling and
//!   best-hit writers split the list by query before a hit list or a limit reads it.

use super::super::super::extension::{
    extend_hit_ungapped_approx_ncbi, extend_hit_ungapped_exact_ncbi, UngappedData,
};
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
use super::diag_spec::ChainLengths;
use super::diag_spec::{self, Apart, HandOver, KeptChunk, OrdinalCheck, Packed};
use super::prelim_subject::PrelimBatch;
use super::{
    advance_diag_hash_offset, DiagHashTable, PrelimHit, QueryContext, SubjectScratch, UngappedHit,
};
use crate::algorithm::blastn::x_ungap_count::{
    extend_counted_seed, Flanks, SeedBound, SeedReach, SeedThresholds,
};
use crate::algorithm::common::database::PASS_BATCHES;
use std::ops::Range;
use std::sync::atomic::{AtomicU64, Ordering};
#[cfg(test)]
use std::sync::Arc;

/// The batches of one lookup table, in the order of their queries.
pub(super) struct TableBatches {
    /// Each batch's letters in the concatenated query without its first sentinel: from its first
    /// context's first letter to its last context's last one.
    ///
    /// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_setup_cxx.cpp:654
    /// (`BlastSeqBlkSetSequence`: the length has neither sentinel) and
    /// c++/src/algo/blast/core/blast_util.c:147-161 (`sequence` is the buffer after the first one)
    letters: Vec<Range<usize>>,
    /// The batch of each context; empty with one batch, which nothing looks up.
    of_context: Vec<u32>,
    /// The test that asked for a batch per query: what the hand-over did.
    #[cfg(test)]
    noted: Option<Arc<tests::Noted>>,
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
        assert_eq!(context_ends.last(), Some(&contexts.len()));
        let mut of_context = Vec::new();
        let mut start = 0;
        for (batch, &context_end) in context_ends.iter().enumerate() {
            // One sentinel lies between two contexts, so also between two batches.
            let (end, next) = match contexts.get(context_end) {
                Some(next) => (next.query_offset as usize - 1, next.query_offset as usize),
                None => (query_length, query_length),
            };
            letters.push(start..end);
            if context_ends.len() > 1 {
                of_context.resize(context_end, batch as u32);
            }
            start = next;
        }
        Self {
            letters,
            of_context,
            #[cfg(test)]
            noted: None,
        }
    }

    /// The one batch of a search's lookup table (`contexts` are all of its contexts).
    pub(super) fn of_search(contexts: &[QueryContext], query_length: usize) -> Self {
        #[cfg(test)]
        if let Some(noted) = EACH_QUERY_A_BATCH.with(|split| split.borrow().clone()) {
            let ends: Vec<usize> = (1..=contexts.len())
                .filter(|&c| {
                    contexts
                        .get(c)
                        .is_none_or(|next| next.query_idx != contexts[c - 1].query_idx)
                })
                .collect();
            return Self {
                noted: Some(noted),
                ..Self::new(contexts, &ends, query_length)
            };
        }
        Self::new(contexts, &[contexts.len()], query_length)
    }

    pub(super) fn len(&self) -> usize {
        self.letters.len()
    }

    /// Where each batch's letters end in the concatenated query; `u32::MAX` where there is no batch.
    pub(super) fn letter_ends(&self) -> [u32; PASS_BATCHES] {
        std::array::from_fn(|batch| {
            (self.letters.get(batch)).map_or(u32::MAX, |letters| letters.end as u32)
        })
    }

    /// The batch of `context` in a table of several.
    #[inline(always)]
    pub(super) fn of(&self, context: usize) -> usize {
        self.of_context[context] as usize
    }

    /// The batch of `hit`.
    fn of_hit(&self, hit: &PrelimHit) -> usize {
        self.of(hit.context_idx as usize)
    }

    /// `again`, the HSPs that a search of `batch` alone gives, in place of the batch's in `hits`, a
    /// chunk's or a subject's list (module doc, on the order).
    fn replace(&self, hits: &mut Vec<PrelimHit>, batch: usize, again: Vec<PrelimHit>) {
        if self.len() == 1 {
            *hits = again;
            return;
        }
        debug_assert!(again.iter().all(|hit| self.of_hit(hit) == batch));
        hits.retain(|hit| self.of_hit(hit) != batch);
        hits.extend(again);
    }

    /// `merge` of a chunk's list `hits` into the subject's list so far, `combined`, for each batch
    /// apart (module doc, on the order). A batch without an HSP in the chunk merges nothing, as in its
    /// own search. Returns the emptied list, or the first error, after which `combined` is of no use.
    #[inline(always)]
    pub(super) fn merge_apart<E>(
        &self,
        combined: &mut Vec<PrelimHit>,
        hits: Vec<PrelimHit>,
        mut merge: impl FnMut(&mut Vec<PrelimHit>, Vec<PrelimHit>) -> Result<Vec<PrelimHit>, E>,
    ) -> Result<Vec<PrelimHit>, E> {
        // (The first list of a subject is moved, not merged.)
        if combined.is_empty() || self.len() == 1 {
            return merge(combined, hits);
        }
        self.merge_several(combined, hits, &mut merge)
    }

    #[inline(never)]
    fn merge_several<E>(
        &self,
        combined: &mut Vec<PrelimHit>,
        mut hits: Vec<PrelimHit>,
        merge: &mut impl FnMut(&mut Vec<PrelimHit>, Vec<PrelimHit>) -> Result<Vec<PrelimHit>, E>,
    ) -> Result<Vec<PrelimHit>, E> {
        for (mut own, more) in self
            .take_apart(combined)
            .into_iter()
            .zip(self.take_apart(&mut hits))
        {
            if !more.is_empty() {
                merge(&mut own, more)?;
            }
            combined.append(&mut own);
        }
        Ok(hits)
    }

    /// Empties `hits` into a list for each batch, in their order.
    fn take_apart(&self, hits: &mut Vec<PrelimHit>) -> [Vec<PrelimHit>; PASS_BATCHES] {
        let mut counts = [0; PASS_BATCHES];
        for hit in &*hits {
            counts[self.of_hit(hit)] += 1;
        }
        let mut lists = counts.map(Vec::with_capacity);
        for hit in hits.drain(..) {
            lists[self.of_hit(&hit)].push(hit);
        }
        lists
    }
}

/// Batches of a lookup table, a bit each.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) struct BatchSet(u32);

const _: () = assert!(PASS_BATCHES <= u32::BITS as usize);

impl BatchSet {
    pub(super) const ALL: Self = Self(u32::MAX);

    fn one(batch: usize) -> Self {
        Self(1 << batch)
    }

    #[inline(always)]
    pub(super) fn has(self, batch: usize) -> bool {
        self.0 >> batch & 1 != 0
    }

    #[inline(always)]
    pub(super) fn first(self) -> usize {
        self.0.trailing_zeros() as usize
    }
}

#[cfg(test)]
thread_local! {
    /// The searches of this thread take each query as an NCBI batch of its own and note here what
    /// their hand-overs do (`TableBatches::of_search` runs on the caller's thread, before the pool).
    static EACH_QUERY_A_BATCH: std::cell::RefCell<Option<Arc<tests::Noted>>> =
        const { std::cell::RefCell::new(None) };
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
            let letters = &batches.letters[batches.of(context)];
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

    /// `SeedBound::batch_rejects` for a seed at `q_off`, an offset in the table's concatenated query.
    #[inline(always)]
    pub(super) fn batch_rejects(
        &self,
        bound: &SeedBound,
        thresholds: SeedThresholds,
        q_off: usize,
        flanks: Option<Flanks>,
    ) -> (bool, SeedReach) {
        bound.batch_rejects(thresholds, self.letters, q_off - self.start, flanks)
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
        matrix: &[i32; 256],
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
        matrix: &[i32; 256],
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
        matrix: &[i32; 256],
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
    /// The batches searched now; not read with one batch.
    searched: BatchSet,
}

impl<'s, T, const SEVERAL: bool> PairTables<'s, T, SEVERAL> {
    /// Of a slice of the tables.
    pub(super) fn of(tables: &'s mut [T], batches: &'s TableBatches, searched: BatchSet) -> Self {
        let (first, rest) = tables.split_first_mut().expect("a table for each batch");
        Self::new(first, rest, batches, searched)
    }

    #[inline(always)]
    pub(super) fn new(
        first: &'s mut T,
        rest: &'s mut [T],
        batches: &'s TableBatches,
        searched: BatchSet,
    ) -> Self {
        debug_assert!(rest.len() + 1 == batches.len() && SEVERAL != rest.is_empty());
        Self {
            first,
            rest,
            batches,
            searched,
        }
    }

    /// The table of the first batch searched now: all of them are searched one way (with the
    /// one-thread history, without it, or one alone in its second scan, `diag_spec.rs`).
    #[inline(always)]
    pub(super) fn lead(&mut self) -> &mut T {
        if SEVERAL {
            of_batch(&mut *self.first, &mut *self.rest, self.searched.first())
        } else {
            &mut *self.first
        }
    }

    /// The diagonal table of the batch of `context`; `None` when that batch is not searched now.
    #[inline(always)]
    pub(super) fn table(&mut self, context: usize) -> Option<&mut T> {
        if SEVERAL {
            let batch = self.batches.of(context);
            if !self.searched.has(batch) {
                return None;
            }
            return Some(of_batch(&mut *self.first, &mut *self.rest, batch));
        }
        Some(&mut *self.first)
    }
}

/// Batch `batch`'s of `first` and `rest`.
#[inline(always)]
pub(super) fn of_batch<'t, T>(first: &'t mut T, rest: &'t mut [T], batch: usize) -> &'t mut T {
    if batch > 0 {
        &mut rest[batch - 1]
    } else {
        first
    }
}

/// A thread's diagonal hashes, one per batch of the lookup table. Every hash sees the same chunks, so
/// all have one offset. A chunk's scan is noted on the hash of every batch searched, its extensions
/// and saved hits on the hash of their batch.
///
/// NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_extend.h:97-106
pub(super) struct BatchHashes {
    pub(super) first: DiagHashTable,
    pub(super) rest: Vec<DiagHashTable>,
    /// The batches searched now. With one batch it always has that one: `ALL`, or the batch alone in a
    /// search again (`begin_alone`).
    pub(super) searched: BatchSet,
    /// Whether the one batch searched is in its second scan (`diag_spec.rs`).
    second_scan: bool,
}

impl BatchHashes {
    pub(super) fn new(window: i32, batches: usize) -> Self {
        Self {
            first: DiagHashTable::new(window),
            rest: (1..batches).map(|_| DiagHashTable::new(window)).collect(),
            searched: BatchSet::ALL,
            second_scan: false,
        }
    }

    /// The hashes for a chunk's seed stage (`x_pair_seed.rs`).
    #[inline(always)]
    pub(super) fn stage(&mut self) -> StageHashes<'_> {
        StageHashes {
            first: &mut self.first,
            rest: &mut self.rest,
            searched: self.searched,
        }
    }

    fn table(&mut self, batch: usize) -> &mut DiagHashTable {
        of_batch(&mut self.first, &mut self.rest, batch)
    }

    fn tables(&mut self) -> impl Iterator<Item = &mut DiagHashTable> {
        std::iter::once(&mut self.first).chain(&mut self.rest)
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

    /// `DiagHashTable::begin_spec` for every batch.
    pub(super) fn begin_spec(&mut self) {
        for table in self.tables() {
            table.begin_spec();
        }
    }

    /// `DiagHashTable::begin_exact` for every batch.
    #[cfg(all(
        feature = "parallel",
        any(not(target_arch = "wasm32"), feature = "wasm-threads")
    ))]
    pub(super) fn begin_exact(&mut self, lengths: &BatchLengths) {
        for (table, lengths) in self.tables().zip(&lengths.0) {
            table.begin_exact(lengths);
        }
    }

    /// `DiagHashTable::is_verify` of the batch searched.
    #[inline(always)]
    pub(super) fn is_verify(&self) -> bool {
        self.second_scan
    }

    /// `DiagHashTable::skips_scan` of the batch searched.
    #[inline(always)]
    pub(super) fn skips_scan(&self) -> bool {
        self.second_scan && self.lead().skips_scan()
    }

    /// `DiagHashTable::hand_over` for every batch.
    pub(super) fn hand_over(&mut self, known: bool) -> BatchHandOver {
        if self.rest.is_empty() {
            return BatchHandOver::One(self.first.hand_over(known));
        }
        let found: Box<[HandOver]> = self.tables().map(|table| table.hand_over(known)).collect();
        if found.iter().all(|found| matches!(found, HandOver::Nothing)) {
            return BatchHandOver::One(HandOver::Nothing);
        }
        BatchHandOver::Several(found)
    }

    /// `DiagHashTable::hand_over_kept` for every batch: the sequence waits when its chunks pass with
    /// any lengths in all of them.
    #[inline]
    pub(super) fn hand_over_kept(&mut self, known: bool, kept: bool) -> Option<BatchHandOver> {
        if self.rest.is_empty() {
            return (self.first.hand_over_kept(known, kept)).map(BatchHandOver::One);
        }
        if known || self.tables().any(|table| !table.can_wait()) {
            return Some(self.hand_over(known));
        }
        for table in self.tables() {
            table.hand_over_kept(known, kept);
        }
        kept.then_some(BatchHandOver::One(HandOver::Later))
    }

    /// `DiagHashTable::end_of_block` for every batch: each keeps the same chunks.
    #[cfg_attr(
        not(all(
            feature = "parallel",
            any(not(target_arch = "wasm32"), feature = "wasm-threads")
        )),
        allow(dead_code)
    )]
    pub(super) fn end_of_block(&mut self) -> Option<BatchHandOver> {
        if self.rest.is_empty() {
            return self.first.end_of_block().map(BatchHandOver::One);
        }
        (self.tables().map(DiagHashTable::end_of_block))
            .collect::<Option<_>>()
            .map(BatchHandOver::Several)
    }

    /// The hash of the first batch searched now (`PairTables::lead`).
    #[inline(always)]
    pub(super) fn lead(&self) -> &DiagHashTable {
        match self.searched.first() {
            0 => &self.first,
            batch => &self.rest[batch - 1],
        }
    }

    /// `lead`, to change it.
    #[inline(always)]
    pub(super) fn lead_mut(&mut self) -> &mut DiagHashTable {
        self.table(self.searched.first())
    }

    /// `DiagHashTable::keep_apart` of the next chunk of a worker's long sequence for every batch: each
    /// with its HSPs of `chunk` and what it handed over, `found`, as `of_batch` leaves them.
    #[cfg(all(
        feature = "parallel",
        any(not(target_arch = "wasm32"), feature = "wasm-threads")
    ))]
    pub(super) fn keep_apart(
        &mut self,
        batches: &TableBatches,
        mut chunk: KeptChunk,
        found: BatchHandOver,
        of_batch: impl Fn(KeptChunk) -> KeptChunk,
    ) {
        let found = match found {
            BatchHandOver::One(found) if self.rest.is_empty() => {
                chunk.found = found;
                self.first.keep_apart(of_batch(chunk));
                return;
            }
            // (Nothing, for every batch.)
            BatchHandOver::One(_) => self.tables().map(|_| HandOver::Nothing).collect(),
            BatchHandOver::Several(found) => found,
        };
        let lists = batches.take_apart(&mut chunk.hits);
        for ((table, found), hits) in self.tables().zip(found.into_vec()).zip(lists) {
            table.keep_apart(of_batch(KeptChunk {
                hits,
                found,
                merge_order: Vec::new(),
                ..chunk
            }));
        }
    }

    /// Drops what `keep_apart` kept.
    #[cfg(all(
        feature = "parallel",
        any(not(target_arch = "wasm32"), feature = "wasm-threads")
    ))]
    pub(super) fn drop_apart(&mut self) {
        for table in self.tables() {
            table.apart = Vec::new();
        }
    }

    /// Batch `batch` is the one searched, on its table as it is; the others' tables take its offset
    /// (`BatchHashes`), which is all that is read of them.
    fn begin_alone(&mut self, batch: usize) {
        let table = self.table(batch);
        let (offset, second_scan) = (table.offset, table.is_verify());
        for table in self.tables() {
            table.offset = offset;
        }
        self.searched = BatchSet::one(batch);
        self.second_scan = second_scan;
    }

    /// A chunk's scan (`DiagHashTable::note_scan`), for every batch searched.
    pub(super) fn note_scan(
        first: &mut DiagHashTable,
        rest: &mut [DiagHashTable],
        searched: BatchSet,
    ) {
        for (batch, table) in std::iter::once(first).chain(rest).enumerate() {
            if searched.has(batch) {
                table.note_scan();
            }
        }
    }

    /// A chunk's gapped extensions of each batch (`DiagHashTable::note_gapped`).
    pub(super) fn note_gapped(&mut self, calls: &[AtomicU64; PASS_BATCHES]) {
        for (table, calls) in self.tables().zip(calls) {
            table.note_gapped(calls.load(Ordering::Relaxed));
        }
    }
}

/// The diagonal hashes that a chunk's seed stage folds into (`x_pair_seed.rs`): the hash of a table
/// of one batch, or those of several (`BatchHashes`).
pub(super) struct StageHashes<'s> {
    first: &'s mut DiagHashTable,
    rest: &'s mut [DiagHashTable],
    searched: BatchSet,
}

impl StageHashes<'_> {
    pub(super) fn several(&self) -> bool {
        !self.rest.is_empty()
    }

    pub(super) fn reborrow(&mut self) -> StageHashes<'_> {
        StageHashes {
            first: &mut *self.first,
            rest: &mut *self.rest,
            searched: self.searched,
        }
    }

    /// The batches searched now, in their order (the one of a table of one batch).
    pub(super) fn searched(&self) -> impl Iterator<Item = usize> {
        let searched = self.searched;
        (0..=self.rest.len()).filter(move |&batch| searched.has(batch))
    }

    pub(super) fn table(&mut self, batch: usize) -> &mut DiagHashTable {
        of_batch(&mut *self.first, &mut *self.rest, batch)
    }

    /// The hash of the first batch searched now: all of them are searched one way
    /// (`PairTables::lead`).
    pub(super) fn lead(&mut self) -> &mut DiagHashTable {
        let batch = if self.several() {
            self.searched.first()
        } else {
            0
        };
        self.table(batch)
    }

    /// `BatchHashes::note_scan`.
    pub(super) fn note_scan(&mut self) {
        BatchHashes::note_scan(&mut *self.first, &mut *self.rest, self.searched);
    }
}

#[cfg(test)]
impl TableBatches {
    /// A table of one batch, for tests whose stages ask it nothing else.
    pub(super) fn one() -> &'static Self {
        static ONE: std::sync::LazyLock<TableBatches> =
            std::sync::LazyLock::new(|| TableBatches::new(&[], &[0], 0));
        &ONE
    }
}

#[cfg(all(
    test,
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
impl<'s> StageHashes<'s> {
    /// The hash of a table of one batch.
    pub(super) fn one(first: &'s mut DiagHashTable) -> Self {
        Self {
            first,
            rest: &mut [],
            searched: BatchSet::ALL,
        }
    }

    /// The hashes of a table of several batches, of which `searched` are.
    pub(super) fn of_searched(hashes: &'s mut [DiagHashTable], searched: &[usize]) -> Self {
        let (first, rest) = hashes.split_first_mut().expect("a hash");
        let searched = (searched.iter()).fold(0, |set, &batch| set | BatchSet::one(batch).0);
        Self {
            first,
            rest,
            searched: BatchSet(searched),
        }
    }
}

/// The chain lengths of each batch's one-thread table between two chunks.
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
pub(super) struct BatchLengths(Vec<ChainLengths>);

#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
impl BatchLengths {
    /// `ChainLengths::of_table` for each hash.
    pub(super) fn of_hashes(hashes: &BatchHashes) -> Self {
        let tables = std::iter::once(&hashes.first).chain(&hashes.rest);
        Self(tables.map(ChainLengths::of_table).collect())
    }
}

/// What the search of a sequence, or of a chunk of a long subject, hands over for each batch of the
/// lookup table, in their order.
#[derive(Debug)]
pub(super) enum BatchHandOver {
    /// Of a table of one batch; or `Nothing` or `Later`, for every batch.
    One(HandOver),
    Several(Box<[HandOver]>),
}

impl super::database::XWaitingBytes for BatchHandOver {
    fn x_waiting_bytes(&self) -> usize {
        match self {
            Self::One(found) => found.x_waiting_bytes(),
            Self::Several(found) => found
                .iter()
                .map(HandOver::x_waiting_bytes)
                .fold(std::mem::size_of_val(&**found), usize::saturating_add),
        }
    }
}

impl BatchHandOver {
    /// Whether it is a long sequence's chunks (`HandOver::Apart`), for every batch.
    pub(super) fn is_apart(&self) -> bool {
        match self {
            Self::One(found) => matches!(found, HandOver::Apart(_)),
            Self::Several(found) => matches!(found[0], HandOver::Apart(_)),
        }
    }

    /// Each batch's chunks of a long sequence (`is_apart`); else what it is.
    pub(super) fn into_apart(self) -> Result<Vec<Apart>, Self> {
        if !self.is_apart() {
            return Err(self);
        }
        let found = match self {
            Self::One(found) => vec![found],
            Self::Several(found) => found.into_vec(),
        };
        let apart = |found| match found {
            HandOver::Apart(apart) => *apart,
            _ => unreachable!("every batch keeps the chunks of a long sequence"),
        };
        Ok(found.into_iter().map(apart).collect())
    }

    /// What `batch`, the one of `batches` that is searched, handed over.
    #[cfg(all(
        feature = "parallel",
        any(not(target_arch = "wasm32"), feature = "wasm-threads")
    ))]
    pub(super) fn of_alone(found: HandOver, batch: usize, batches: usize) -> Self {
        if batches == 1 {
            return Self::One(found);
        }
        let mut all: Box<[HandOver]> = (0..batches).map(|_| HandOver::Nothing).collect();
        all[batch] = found;
        Self::Several(all)
    }
}

/// The chunks of a long sequence, settled, of each batch of the lookup table in their order.
pub(super) type BatchChunks = Vec<Vec<KeptChunk>>;

/// The batches of a sequence whose check does not pass, with what each handed over.
pub(super) struct Refused(Vec<(usize, Packed)>);

/// A scratch that has a thread's diagonal hashes.
pub(super) trait HasHashes {
    fn hashes(&mut self) -> &mut BatchHashes;
}

impl HasHashes for SubjectScratch {
    fn hashes(&mut self) -> &mut BatchHashes {
        &mut self.diag_hashes
    }
}

/// `search` of a sequence, or of a chunk of a long subject, for batch `batch` alone
/// (`BatchHashes::begin_alone`).
fn search_alone<S: HasHashes, R>(
    state: &mut S,
    batch: usize,
    search: impl FnOnce(&mut S) -> R,
) -> R {
    let searched = state.hashes().searched;
    state.hashes().begin_alone(batch);
    let found = search(state);
    state.hashes().searched = searched;
    state.hashes().second_scan = false;
    found
}

/// The checks of all batches of a lookup table: the first one's, with the others' (`more`).
impl OrdinalCheck {
    /// `OrdinalCheck::new` for each of `batches`.
    pub(super) fn of_batches(window: i32, batches: usize) -> Self {
        let mut check = Self::new(window);
        check.more = (1..batches).map(|_| Self::new(window)).collect();
        check
    }

    /// `OrdinalCheck::of_table` for each hash.
    #[cfg(all(
        feature = "parallel",
        any(not(target_arch = "wasm32"), feature = "wasm-threads")
    ))]
    pub(super) fn of_hashes(hashes: &BatchHashes) -> Self {
        let mut check = Self::of_table(&hashes.first);
        check.more = hashes.rest.iter().map(Self::of_table).collect();
        check
    }

    /// `accepts` for each batch.
    pub(super) fn accepts_batches(&mut self, found: BatchHandOver) -> Result<(), Refused> {
        let found = match found {
            BatchHandOver::One(found) => {
                debug_assert!(
                    self.more.is_empty() || matches!(found, HandOver::Nothing | HandOver::Later)
                );
                return (self.accepts(found)).map_err(|found| Refused(vec![(0, found)]));
            }
            BatchHandOver::Several(found) => found,
        };
        debug_assert_eq!(found.len(), self.more.len() + 1);
        let mut refused = Vec::new();
        for (batch, found) in found.into_vec().into_iter().enumerate() {
            if let Err(found) = self.batch(batch).accepts(found) {
                refused.push((batch, found));
            }
        }
        if refused.is_empty() {
            Ok(())
        } else {
            Err(Refused(refused))
        }
    }

    fn batch(&mut self, batch: usize) -> &mut Self {
        if batch > 0 {
            &mut self.more[batch - 1]
        } else {
            self
        }
    }

    /// `search_again` for each batch of `refused`, alone among the batches searched. `hits`, what the
    /// first search found, gets the HSPs of each that is searched again. The counts taken back go out
    /// of `extensions` and of LOSAT_TIMING's. Returns whether `hits` changed.
    pub(super) fn search_batches_again<S: HasHashes, E>(
        &mut self,
        refused: Refused,
        batch: &PrelimBatch<'_>,
        extensions: &BatchExtensions,
        state: &mut S,
        mut search: impl FnMut(&mut S) -> Result<Vec<PrelimHit>, E>,
        hits: &mut Vec<PrelimHit>,
    ) -> Result<bool, E> {
        let batches = batch.query_batches;
        let mut changed = false;
        for (alone, found) in refused.0 {
            let again = self.batch(alone).search_again(
                found,
                state,
                |state| state.hashes().table(alone),
                |counts| diag_spec::take_back(counts, extensions.of(alone), batch.timing_ref),
                |state| search_alone(state, alone, &mut search),
            )?;
            #[cfg(test)]
            if let Some(noted) = &batches.noted {
                noted.settled(batches, alone, hits, again.as_deref());
            }
            if let Some(again) = again {
                batches.replace(hits, alone, again);
                changed = true;
            }
        }
        Ok(changed)
    }

    /// `passes_apart` of each batch's chunks of a long sequence, `apart`: the batches that have a chunk
    /// which does not pass.
    pub(super) fn pass_batches(&mut self, apart: &mut [Apart]) -> Vec<usize> {
        (apart.iter_mut().enumerate())
            .filter_map(|(batch, apart)| (!self.batch(batch).passes_apart(apart)).then_some(batch))
            .collect()
    }

    /// `search_apart` for each batch of `refused` (`pass_batches`), alone among the batches searched.
    pub(super) fn settle_batches<S: HasHashes, E>(
        &mut self,
        apart: &mut [Apart],
        refused: Vec<usize>,
        state: &mut S,
        mut search: impl FnMut(&mut S) -> Result<(), E>,
    ) -> Result<(), E> {
        for alone in refused {
            self.batch(alone).search_apart(
                &mut apart[alone],
                state,
                |state| state.hashes().table(alone),
                |state| search_alone(state, alone, &mut search),
            )?;
        }
        Ok(())
    }

    /// `begin_again` for each batch.
    #[cfg(all(
        feature = "parallel",
        any(not(target_arch = "wasm32"), feature = "wasm-threads")
    ))]
    pub(super) fn begin_batches_again(&self, hashes: &mut BatchHashes) {
        self.begin_again(&mut hashes.first);
        for (check, table) in self.more.iter().zip(&mut hashes.rest) {
            check.begin_again(table);
        }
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
            saved[batches.of(hit.context_idx as usize)] += 1;
        }
        for ((table, count), saved) in hashes.tables().zip(&self.0).zip(saved) {
            table.note_saved(saved);
            count.fetch_add(saved as u64, Ordering::Relaxed);
        }
    }
}

#[cfg(test)]
#[path = "query_batches_tests.rs"]
mod tests;
