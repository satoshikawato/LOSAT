//! EXPERIMENT (LOSAT_X_BNDBSTREAM): the parallel preliminary stage of
//! a `-db` search without rounds. The pool threads claim the blocks once each in ordinal order,
//! and each block's results go to the hit lists in that order while the threads go on with the
//! next blocks (`x_bnstream::search_in_order`, the driver of the `-subject` path's
//! LOSAT_X_BNSTREAM; with `LOSAT_X_BNHANDANY=0` one of the threads, the owner, hands them over,
//! and by default one of the threads, at first the one that calls the pass, below). A
//! thread claims a block only while it is fewer than `X_BNDBSTREAM_BLOCKS_PER_THREAD` x threads
//! blocks past the last one handed over, so that at most that many blocks' results wait to be
//! handed over. A thread that waits (for room in the window, or the one that hands over for the next
//! block) runs the pool's pending jobs first
//! (`search_in_order`'s `assist`): the chunks of a long sequence that a search hands out (a nested
//! parallel stage) are searched by the waiting threads too, as the idle workers of the rounds'
//! `par_iter` search them.
//! With LOSAT_X_BNHANDANY (`x_bnstream.rs`, on unless it is `0`) no thread is the owner: one of
//! the threads hands over the results of the block at the start of the window and of the blocks
//! after it that are there, in the same order (the thread that did so last, at first the one that
//! calls the pass, or another one where it finds the window full, or half a window is claimed and the
//! window does not reach the last block); a thread with no block left leaves instead of waiting for the others'
//! results, but the one that holds the hand-over.
//!
//! EXPERIMENT (LOSAT_X_BNDBWIDE, a switch of the strict set: on unless it is `0`): the window is
//! `X_BNDBWIDE_BLOCKS_PER_THREAD` x threads blocks, and it narrows to
//! `X_BNDBSTREAM_BLOCKS_PER_THREAD` x threads while more than
//! `X_BNDBWIDE_WAITING_BYTES_PER_THREAD` x threads bytes of results wait to be handed over
//! (`WaitingBound`). A window of 2 blocks per thread was shorter than the blocks themselves: on
//! core_nt at 16 threads its 32 blocks were about 24 ms of the wall clock, against 54 ms for a block
//! at p99, or for the owner's own search of one. The threads waited for room 3,344 s of 10,860 s,
//! evenly over the run (`dropin-survey-20261029/BIGDB/STATE.md`, 2026-10-31). The bytes keep the
//! bound on memory: the results that wait are at most the larger of the old window's and those
//! bytes, plus the blocks in flight. They act behind a stall on a database of many hits: 1,600
//! mutated Sakai copies in 1 kb contigs with slow stretches, draft200 at 16 threads, 25.6 s and 114
//! MiB of max RSS with them, 24.7 s and 133 MiB without (`dropin-survey-20261029/BIGDB/s3/dense/`).
//!
//! Without the switch, `search_blocks_of` searches rounds of `BLOCKS_PER_THREAD` x threads blocks
//! (`search_rounds`) and merges a round's results when the whole round is searched, so the
//! preliminary HSP lists of every sequence of the round are in memory together. A database of at
//! most `BLOCKS_PER_THREAD` x threads blocks is one round: blocks hold at most 1 MiB, with or
//! without LOSAT_X_BNDBCUT, so every database below 8 x threads MiB of sequence bytes is (128 MiB
//! at 16 threads). Megablast of 100 16S queries against the 28,036 16S rRNA genes on the
//! workstation (one round from 2 threads on): at 16 threads the round held 69 MiB of preliminary
//! HSP lists at the peak of the live allocations (the lookup table is 16 MiB), and the arenas kept
//! the freed space to the end of the run (v4-B session 10, probe of the allocations by thread and
//! region, `v4-B/results/b14probe`); max RSS with outfmt 8, 33 MiB at one thread, 117-120 MiB at
//! 16 threads in rounds and 81-82 MiB with the window, against NCBI `-db`'s 108 MiB
//! (`v4-B/results/b14ab/mem.tsv`).
//!
//! Why the reports do not change (`search_blocks`'s comment holds for the order of the merges):
//!
//! - every block is claimed once, in ordinal order, and searched once, with the blocks cut as
//!   before (`block_bytes`), so every sequence is searched once;
//! - the blocks' results are handed over in ordinal order (by the owner, or with
//!   LOSAT_X_BNHANDANY by the thread that holds the hand-over), and a block's results in the
//!   order of its sequences (blast_engine.c:1553-1554), so the hit lists receive the one-thread
//!   order's updates. No floating-point operation changes order;
//! - a thread makes one scratch (`new_scratch`, `ScratchUse::Worker`) when it claims its first
//!   block and keeps it for the blocks it claims after, in increasing order, so what its scratch
//!   searched before a sequence changes from one execution to the next (as with the rounds'
//!   `map_init`). The one-hit diagonal hash carries the chains of earlier sequences into a
//!   sequence's decisions: a worker searches without them, and the merge checks each sequence
//!   against NCBI's one-thread table in ordinal order and searches it again on that table when
//!   its decisions differ (`diag_spec.rs`; `OrdinalOwner::hand_over` in `subject_passes.rs`);
//! - a block that fails stops the hand-over: the first error in ordinal order is returned after
//!   the results of every block before it are merged (as a round returns the first error of the
//!   round after merging the blocks before it), and blocks that are not claimed yet are not
//!   searched. The caller maps the error as before (`x_one_thread_error` when the blocks are cut);
//! - the count of good initial extensions (the next query batch's size) adds up over the blocks
//!   handed over, each once, as in the rounds: the hand-over adds none of a block after a sequence
//!   of negative length, at which NCBI's scan ends (`ScanEnd`); what a sequence searched again at the
//!   hand-over saved is taken back and counted again (`diag_spec::take_back`); a failed search ends
//!   the run.
//!
//! The window's width and the bytes decide only when a block is claimed, so they change none of
//! the above.
//!
//! Memory: at most the window's blocks of results wait to be handed over, and each thread holds one
//! block and one scratch (the rounds make a scratch per `map_init` run, a few hundred per thread
//! in the case above). The blocks are listed `X_SEGMENT_BLOCKS` at a time, one `BlockRange` (24
//! bytes on 64-bit targets) each, at most 1.5 MiB however many blocks the database has (a damaged
//! index makes blocks of one sequence); the threads end a segment together before the next is
//! listed.
//!
//! No NCBI counterpart for the window itself: NCBI's search threads take chunks of ordinal ids
//! from one iterator and write each sequence's HSP list to the HSP stream when it is done
//! (blast_engine.c:1409, 1553-1554, cited above `search_blocks`); the hand-over in ordinal order
//! keeps the order of its one-thread loop.
//!
//! `LOSAT_X_BNDBSTREAM` is a switch of the strict set: on unless it is `0`.
//! It acts for every BLASTN task with `-db` at more than
//! one thread; at one thread the blocks are searched one after another, as without it.

use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};
use std::sync::OnceLock;

use anyhow::Result;

use crate::seqdb::{BlockRange, SeqDb};
use crate::utils::threading::SearchPool;

use super::super::x_bnstream::{search_in_order_bounded, WaitingBound};
use super::super::x_in_order::{Finish, InOrder};
use super::{
    search_kept, BlastnDatabase, BlastnSubjectRef, BlockCut, KeptBlock, KeptResult, ScanEnd,
    ScratchUse, XWaitingBytes, XWorker, BLOCK_BYTES,
};

/// No NCBI counterpart (scheduling only): whether LOSAT_X_BNDBSTREAM is on (a strict-set switch:
/// on unless it is `0`).
pub(super) fn x_bn_db_stream() -> bool {
    static ON: OnceLock<bool> = OnceLock::new();
    *ON.get_or_init(|| crate::utils::xswitch::on("LOSAT_X_BNDBSTREAM"))
}

/// No NCBI counterpart (scheduling only): whether LOSAT_X_BNDBWIDE is on (a strict-set switch:
/// on unless it is `0`).
fn x_bn_db_wide() -> bool {
    static ON: OnceLock<bool> = OnceLock::new();
    *ON.get_or_init(|| crate::utils::xswitch::on("LOSAT_X_BNDBWIDE"))
}

// No NCBI counterpart (scheduling only): the window; it changes no value NCBI computes.
/// Blocks per thread of the window that bytes of waiting results cannot narrow: a thread finds a
/// block to claim while the oldest one is still searched.
const X_BNDBSTREAM_BLOCKS_PER_THREAD: usize = 2;

// No NCBI counterpart (scheduling only): as the window.
/// Blocks per thread of the window with LOSAT_X_BNDBWIDE. Measured on core_nt (575,156 blocks,
/// 10.7 ms at the median, 54 ms at p99): 32 blocks are about 24 ms of the wall clock at 16 threads,
/// less than one slow block; 256 are about 190 ms (module documentation).
const X_BNDBWIDE_BLOCKS_PER_THREAD: usize = 16;

// No NCBI counterpart (scheduling only): as the window.
/// Blocks per thread of the window with LOSAT_X_BNDBWIDE: as many bytes of the sequence file as
/// `X_BNDBWIDE_BLOCKS_PER_THREAD` blocks of `BLOCK_BYTES`, so that smaller blocks
/// (LOSAT_X_BNDBSMALL) do not bring back a window shorter than a slow block. `Window::new` holds
/// it to the list's length.
fn x_wide_blocks_per_thread(block_bytes: u64) -> usize {
    let blocks = (BLOCK_BYTES / block_bytes.max(1)).max(1);
    X_BNDBWIDE_BLOCKS_PER_THREAD.saturating_mul(usize::try_from(blocks).unwrap_or(usize::MAX))
}

// No NCBI counterpart (scheduling only): as the window.
/// Bytes of waiting results per thread above which LOSAT_X_BNDBWIDE's window narrows to
/// `X_BNDBSTREAM_BLOCKS_PER_THREAD`.
const X_BNDBWIDE_WAITING_BYTES_PER_THREAD: usize = 1 << 20;

/// No NCBI counterpart (scheduling only): the heap bytes of a block's kept results.
fn kept_bytes<R: XWaitingBytes>(kept: &Vec<(u32, R)>) -> usize {
    kept.iter()
        .map(|(_, result)| result.x_waiting_bytes())
        .sum::<usize>()
        .saturating_add(kept.x_waiting_bytes())
}

// No NCBI counterpart (scheduling only): as the window.
/// Blocks listed at a time.
const X_SEGMENT_BLOCKS: usize = 1 << 16;

// No NCBI counterpart (scheduling only): `SeqDb::next_block`'s blocks, which follow each other in
// ordinal order (the rounds list them alike).
/// Up to `max` blocks of `cut` of `db` from ordinal id `first_ordinal` on, in
/// ordinal order. With LOSAT_X_BNDBSMALL they are listed by `SeqDb::x_next_blocks` (the same
/// blocks), which reads the index in runs: the list is made on one thread while the others wait,
/// and smaller blocks make it longer.
fn blocks_of(db: &SeqDb, first_ordinal: u32, cut: BlockCut, max: usize) -> Vec<BlockRange> {
    if super::x_db_cut::x_bn_db_small() {
        return cut.cut_list(db.x_next_blocks(first_ordinal, cut.bytes, max));
    }
    let mut blocks = Vec::new();
    let mut next_ordinal = first_ordinal;
    while blocks.len() < max {
        let Some(range) = cut.next_block(db, next_ordinal) else {
            break;
        };
        blocks.push(range);
        next_ordinal = range.end_ordinal();
    }
    blocks
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1409-1413,1553-1554
/// The window over the whole database: its blocks of `cut`, `segment` blocks
/// after `segment` blocks (`X_SEGMENT_BLOCKS`), through `search_window`; the first error in
/// ordinal order is returned after the blocks before it are merged.
fn stream_blocks<T, R, I, K, M>(
    database: &BlastnDatabase,
    pool: &SearchPool<'_>,
    cut: BlockCut,
    segment: usize,
    new_scratch: &I,
    search: &K,
    merge: &mut M,
) -> Result<ScanEnd>
where
    R: Send + KeptResult<T>,
    I: Fn(ScratchUse) -> T + Sync + Send,
    K: Fn(&mut T, u32, BlastnSubjectRef<'_>) -> Option<R> + Sync + Send,
    M: InOrder<u32, R>,
{
    let mut end = ScanEnd::default();
    let mut next_ordinal = 0u32;
    loop {
        let blocks = blocks_of(&database.db, next_ordinal, cut, segment.max(1));
        let Some(last) = blocks.last() else {
            return Ok(end);
        };
        next_ordinal = last.end_ordinal();
        // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbimpl.cpp:339-344,699-707
        let segment_end = search_window(
            database,
            pool,
            &blocks,
            cut.bytes,
            new_scratch,
            search,
            merge,
        )?;
        if end.extend(segment_end) {
            return Ok(end);
        }
    }
}

/// The preliminary stage of `search_blocks_of` at more than one thread with LOSAT_X_BNDBSTREAM:
/// the blocks of `cut` searched by the threads of `pool` and their results passed
/// to `merge` in ordinal order (module documentation).
pub(super) fn x_search_blocks_stream<T, R, I, K, M>(
    database: &BlastnDatabase,
    pool: &SearchPool<'_>,
    cut: BlockCut,
    new_scratch: &I,
    search: &K,
    merge: &mut M,
) -> Result<ScanEnd>
where
    R: Send + KeptResult<T>,
    I: Fn(ScratchUse) -> T + Sync + Send,
    K: Fn(&mut T, u32, BlastnSubjectRef<'_>) -> Option<R> + Sync + Send,
    M: InOrder<u32, R>,
{
    stream_blocks(
        database,
        pool,
        cut,
        X_SEGMENT_BLOCKS,
        new_scratch,
        search,
        merge,
    )
}

// No NCBI counterpart (scheduling only): the window (module documentation).
/// The window over `blocks` of `database`: claimed by the threads of `pool` in order, and each
/// block's results handed to `merge` in ordinal order (module documentation); the first error in
/// ordinal order is returned after the blocks before it are merged. Returns what `search_blocks`
/// returns.
fn search_window<T, R, I, K, M>(
    database: &BlastnDatabase,
    pool: &SearchPool<'_>,
    blocks: &[BlockRange],
    block_bytes: u64,
    new_scratch: &I,
    search: &K,
    merge: &mut M,
) -> Result<ScanEnd>
where
    R: Send + KeptResult<T>,
    I: Fn(ScratchUse) -> T + Sync + Send,
    K: Fn(&mut T, u32, BlastnSubjectRef<'_>) -> Option<R> + Sync + Send,
    M: InOrder<u32, R>,
{
    let stop = AtomicBool::new(false);
    let waiting_bytes = AtomicUsize::new(0);
    let search_claimed = |worker: &mut XWorker<T>, i: usize| -> Result<KeptBlock<R>> {
        if stop.load(Ordering::Relaxed) {
            return Ok(KeptBlock {
                results: Vec::new(),
                end: ScanEnd::default(),
                has_finish: false,
            });
        }
        let kept = search_kept(database, blocks[i], worker, search)?;
        waiting_bytes.fetch_add(kept_bytes(&kept.results), Ordering::Relaxed);
        Ok(kept)
    };
    let threads = pool.threads().max(1);
    let floor = threads.saturating_mul(X_BNDBSTREAM_BLOCKS_PER_THREAD);
    let wide = x_bn_db_wide();
    let window = if wide {
        threads.saturating_mul(x_wide_blocks_per_thread(block_bytes))
    } else {
        floor
    };
    let bound = wide.then_some(WaitingBound {
        floor,
        waiting_bytes: &waiting_bytes,
        max_bytes: threads.saturating_mul(X_BNDBWIDE_WAITING_BYTES_PER_THREAD),
    });
    if wide {
        // A list of `floor` blocks or fewer behaves as without the switch.
        crate::utils::xreach::x_reach!("LOSAT_X_BNDBWIDE", blocks.len() > floor);
    }
    let mut steps = BlockSteps {
        window: Some((&stop, &waiting_bytes)),
        ..BlockSteps::new(merge)
    };
    pool.install(|| {
        search_in_order_bounded(
            blocks.len(),
            window,
            true,
            bound,
            // EXPERIMENT (LOSAT_X_BNUNITS, stage D1): the batch's registry, attached to its pool
            pool.x_ext::<super::super::x_bnunits::XUnits>(),
            &|| XWorker::new(new_scratch(ScratchUse::Worker)),
            &search_claimed,
            &mut steps,
        )
    });
    let end = steps.end()?;
    // Every block was handed over: a count that does not return to 0 would pin the window at its
    // floor, or lift the bound, without changing a report.
    debug_assert_eq!(waiting_bytes.load(Ordering::Relaxed), 0);
    Ok(end)
}

/// No NCBI counterpart (scheduling only): the hand-over of the blocks in ordinal order, each one's
/// sequences through `merge`: the first error in ordinal order, or the end of the scan at a negative
/// length, drops what comes after it.
pub(super) struct BlockSteps<'m, M> {
    merge: &'m mut M,
    /// Of the window: whether the blocks not claimed yet are not searched, and the bytes that wait.
    window: Option<(&'m AtomicBool, &'m AtomicUsize)>,
    /// A block that ends the scan is settled: nothing after it is.
    ended: bool,
    first_error: Option<anyhow::Error>,
    end: ScanEnd,
}

/// A block that is settled: its sequences, each with whether it has a finish, and the bytes it counted
/// when it was searched, which leave the count when it is saved.
pub(super) struct SettledBlock<U> {
    results: Vec<(u32, U, bool)>,
    end: Result<ScanEnd>,
    bytes: usize,
}

impl<'m, M> BlockSteps<'m, M> {
    pub(super) fn new(merge: &'m mut M) -> Self {
        Self {
            merge,
            window: None,
            ended: false,
            first_error: None,
            end: ScanEnd::default(),
        }
    }

    /// What `search_blocks` returns of the blocks handed over.
    pub(super) fn end(self) -> Result<ScanEnd> {
        self.first_error.map_or(Ok(self.end), Err)
    }

    /// The results of the next block and its end, none after the end of the scan; and its bytes.
    fn next<R: XWaitingBytes>(
        &mut self,
        found: Result<KeptBlock<R>>,
    ) -> (Vec<(u32, R)>, Result<ScanEnd>, usize) {
        let (results, end, bytes) = match found {
            Ok(kept) => {
                let bytes = self.window.map_or(0, |_| kept_bytes(&kept.results));
                (kept.results, Ok(kept.end), bytes)
            }
            Err(error) => (Vec::new(), Err(error), 0),
        };
        if self.ended {
            return (Vec::new(), Ok(ScanEnd::default()), bytes);
        }
        // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbimpl.cpp:339-344,699-707
        self.ended = end.as_ref().map_or(true, |end| end.stopped_at.is_some());
        if let (true, Some((stop, _))) = (self.ended, self.window) {
            // The blocks not claimed yet are not searched; those claimed are dropped.
            stop.store(true, Ordering::Relaxed);
        }
        (results, end, bytes)
    }

    /// The block of `bytes` is saved.
    fn saved(&mut self, end: Result<ScanEnd>, bytes: usize) {
        if let Some((_, waiting_bytes)) = self.window {
            waiting_bytes.fetch_sub(bytes, Ordering::SeqCst);
        }
        match end {
            // (A block after the end of the scan is dropped: the end stays.)
            Ok(_) if self.end.stopped_at.is_some() => {}
            Ok(end) => {
                self.end.extend(end);
            }
            Err(error) => self.first_error = Some(error),
        }
    }
}

impl<R, M> InOrder<usize, Result<KeptBlock<R>>> for BlockSteps<'_, M>
where
    R: Send + XWaitingBytes,
    M: InOrder<u32, R>,
{
    type Settled = SettledBlock<M::Settled>;
    type Finish = BlockFinish<M::Finish>;

    fn finisher(&self) -> Self::Finish {
        BlockFinish(self.merge.finisher())
    }

    fn hand_over(&mut self, _: usize, found: Result<KeptBlock<R>>) {
        let (results, end, bytes) = self.next(found);
        for (ordinal, result) in results {
            self.merge.hand_over(ordinal, result);
        }
        self.saved(end, bytes);
    }

    fn settle_next(&mut self, _: usize, found: Result<KeptBlock<R>>) -> (Self::Settled, bool) {
        let (results, end, bytes) = self.next(found);
        let results: Vec<_> = (results.into_iter())
            .map(|(ordinal, result)| {
                let (settled, open) = self.merge.settle_next(ordinal, result);
                (ordinal, settled, open)
            })
            .collect();
        let open = results.iter().any(|(_, _, open)| *open);
        let settled = SettledBlock {
            results,
            end,
            bytes,
        };
        (settled, open)
    }

    fn save(&mut self, _: usize, settled: Self::Settled) {
        for (ordinal, settled, _) in settled.results {
            self.merge.save(ordinal, settled);
        }
        self.saved(settled.end, settled.bytes);
    }
}

/// The finish of the sequences of a block that have one.
pub(super) struct BlockFinish<F>(F);

impl<R, U, F: Finish<u32, R, U>> Finish<usize, Result<KeptBlock<R>>, SettledBlock<U>>
    for BlockFinish<F>
{
    fn has_finish(&self, found: &Result<KeptBlock<R>>) -> bool {
        found.as_ref().is_ok_and(|kept| kept.has_finish)
    }

    fn finish(&self, _: usize, settled: &mut SettledBlock<U>) {
        for (ordinal, result, open) in &mut settled.results {
            if *open {
                self.0.finish(*ordinal, result);
            }
        }
    }
}

#[cfg(test)]
#[path = "x_db_stream_tests.rs"]
mod tests;
