//! EXPERIMENT (LOSAT_X_BPDBKEEP): the parallel stage of `x_db_keep.rs`, in builds with threads: one
//! search scratch and one block buffer per worker of the pool, the blocks taken in a window.
//!
//! The workers take the blocks in ordinal order, in units: as many blocks as fit the bytes of one
//! block, or fewer towards the end, at least one (`XUnits`; the blocks and the one-thread order's
//! diagonal offset of the first sequence, under one lock). Most units of a whole database are one
//! block. A list (`-seqidlist`, `-taxids`) ends a block at every sequence that it leaves out, so
//! that a block of scattered sequences is one sequence: taken one by one, 100,000 of them cost the
//! 8 threads 45,000 context switches. In the rest of this header, and in the names of the window, a
//! block is a unit. The workers put each block's results into
//! a window of slots (`XWindowSize`); the worker that ends the oldest block not yet merged merges
//! it and every later block already ended, in ordinal order. A worker takes block j only once the
//! blocks before j - W are merged (W, the window), and otherwise waits, so the results held for the
//! merge stay within W blocks, without the end of a round of `search_blocks_of` where every worker
//! waits for the round's last block and the merge.
//!
//! Why the reports do not change: each block is searched as a task of `search_blocks_of` searches
//! it, from `prepare_independent_subject` at the one-thread order's diagonal offset of its first
//! sequence (the next blocks of its unit go on from there, as the one-thread loop does), with a
//! scratch that may have searched an earlier block (as a task's scratch does for
//! its next block); the blocks, their reads and checks are those of `search_blocks_of`, and the
//! results of the blocks go to the hit lists in ordinal order, as the merge of its rounds puts
//! them. A search that fails returns the first error in ordinal order, the error of the rounds of
//! `search_blocks_of` (each round's merge stops at its first error, and the rounds before had
//! none): the merge stops at the first block that failed, after every block before it, and no
//! block is taken after it (blocks already taken end unmerged). No floating-point operation
//! changes order.
//!
//! Why the waits end: a worker waits only while the oldest block not merged is taken and not ended
//! (W is at least 1, and the bytes narrow it to at least 1), so another worker is searching it; that search waits for nothing a waiting worker
//! holds and runs no rayon work (the kernel `process_subject` and the block's read are sequential),
//! so no waiting task can sit below it on its thread, and its worker merges it. A worker that panics stops the search and
//! wakes the others (`XStopOnPanic`); the scope then raises the panic.
//!
//! EXPERIMENT (LOSAT_X_BPDBWIDE, a switch of the strict set: on unless it is `0`): the window is
//! `X_BPDBWIDE_BLOCKS_PER_THREAD` x workers blocks, and a worker takes a block past
//! `blocks_per_thread` x workers only while at most `X_BPDBWIDE_WAITING_BYTES_PER_THREAD` x workers
//! bytes of results wait for the merge (`XWindow::full`). A window of `blocks_per_thread` per worker
//! was shorter than the blocks at the start of a pass, where a database sorted longest first keeps
//! its slow blocks (UniRef50, blastp-fast, 100 queries, 8 threads: 64 blocks are about 38 ms of the
//! wall clock, a block of the first tenth takes 39 ms at p99 and up to 1.2 s): the workers ran out
//! of room behind them. The width and the bytes decide only when a block is taken, not what it
//! finds or the order of the merge, so they change none of the reports. The oldest block not merged
//! is always within `blocks_per_thread` x workers, so the waits end as above.

use std::sync::{Condvar, Mutex, MutexGuard, PoisonError};

use anyhow::Result;

use crate::algorithm::common::database::ScanEnd;
use crate::seqdb::{BlockLister, BlockRange, SeqDb};
use crate::utils::stop::Stop;
use crate::utils::threading::SearchPool;

use super::super::super::hsp::BlastpHspList;
use super::super::super::x_prelim_compact::XPrelimHsp;
use super::x_db_cut::{x_sequence_bytes, X_BLOCKS_PER_THREAD};
use super::x_db_keep::x_read_search_block_into;
use super::{
    block_subject, diag_offset_over, BlastpDatabase, BlastpSubjectRef, BlastpSubjectResult,
    BlastpSubjectScratch, PrelimSink,
};

// No NCBI counterpart (scheduling only): the window; it changes no value NCBI computes.
/// Blocks per worker of the window with LOSAT_X_BPDBWIDE. Measured on UniRef50 with blastp-fast at
/// 16 threads, 100 queries: 8 per worker waited 130 of 840 thread-seconds, 32 waited 44, 64 waited
/// 15, 128 waited 3 and took the same time as 64 with more memory.
const X_BPDBWIDE_BLOCKS_PER_THREAD: usize = 64;

// No NCBI counterpart (scheduling only): as the window.
/// Bytes of waiting results per worker above which LOSAT_X_BPDBWIDE's window narrows to
/// `blocks_per_thread` per worker.
const X_BPDBWIDE_WAITING_BYTES_PER_THREAD: usize = 1 << 20;

// No NCBI counterpart (scheduling only): as the window.
/// The window of `x_search_window`: past `width` blocks after the oldest not merged no block is
/// taken, and past `floor` none while more than `max_waiting_bytes` of results wait.
#[derive(Clone, Copy, Debug)]
pub(super) struct XWindowSize {
    pub(super) floor: usize,
    pub(super) width: usize,
    pub(super) max_waiting_bytes: usize,
}

impl XWindowSize {
    /// The window of `workers` workers: `blocks_per_thread` per worker, or with LOSAT_X_BPDBWIDE
    /// (`wide`) the wider one that narrows to it.
    fn of(workers: usize, blocks_per_thread: usize, wide: bool) -> Self {
        let floor = workers.saturating_mul(blocks_per_thread).max(1);
        Self {
            floor,
            width: if wide {
                workers
                    .saturating_mul(X_BPDBWIDE_BLOCKS_PER_THREAD)
                    .max(floor)
            } else {
                floor
            },
            max_waiting_bytes: if wide {
                workers.saturating_mul(X_BPDBWIDE_WAITING_BYTES_PER_THREAD)
            } else {
                usize::MAX
            },
        }
    }
}

// No NCBI counterpart (scheduling only): reads the LOSAT_X_BPDBWIDE switch once.
/// Whether LOSAT_X_BPDBWIDE is on (a switch of the strict set).
pub(super) fn x_bp_db_wide() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| crate::utils::xswitch::on("LOSAT_X_BPDBWIDE"))
}

// No NCBI counterpart: where LOSAT keeps its scratch and its block bytes (NCBI's
// `BlastCoreAuxStruct` per thread, cited at `BlastpSubjectScratch`).
/// A worker's search scratch and block buffer.
struct XKit {
    scratch: BlastpSubjectScratch,
    bytes: Vec<u8>,
}

// No NCBI counterpart (scheduling only): which blocks a worker takes at a time.
/// Where the taking of the blocks stands.
pub(super) struct XUnits {
    /// The ordinal id after the last block taken, and the one-thread order's diagonal offset of
    /// the first sequence from there.
    next_ordinal: u32,
    diag_offset: i32,
    blocks: BlockLister,
    /// The block from `next_ordinal` on, when the last unit had no room for it.
    ahead: Option<BlockRange>,
    /// The bytes of the sequences from `next_ordinal` on (`x_sequence_bytes`), and the units that
    /// they make at least where their blocks are small enough (`X_BLOCKS_PER_THREAD` per worker).
    left: u64,
    parts: u64,
}

impl XUnits {
    /// The units of `workers` workers for a database of `sequence_bytes` (`x_sequence_bytes`).
    pub(super) fn new(window: i32, sequence_bytes: u64, workers: usize) -> Self {
        Self {
            next_ordinal: 0,
            diag_offset: window,
            blocks: BlockLister::new(),
            ahead: None,
            left: sequence_bytes,
            parts: X_BLOCKS_PER_THREAD.saturating_mul(workers.max(1) as u64),
        }
    }

    /// Takes the next blocks (of at most `block_bytes`) into `unit`, as many as fit `block_bytes` of
    /// letters and sentinel bytes together, at least one; empty when no block is left. A unit is also
    /// at most one of `parts` of the bytes left: the sequences of a short list are a unit each, and
    /// the units of a long one get smaller towards its end, where the workers so end together. A block
    /// whose index entries cannot be read is the last of its unit: its read meets the same error.
    /// Returns the diagonal offset of its first sequence.
    pub(super) fn take(
        &mut self,
        db: &SeqDb,
        window: i32,
        block_bytes: u64,
        unit: &mut Vec<BlockRange>,
    ) -> i32 {
        unit.clear();
        let first_diag_offset = self.diag_offset;
        let mut room = block_bytes.min(self.left / self.parts);
        loop {
            let next = self.ahead.take();
            let Some(range) = next.or_else(|| self.blocks.next(db, self.next_ordinal, block_bytes))
            else {
                break;
            };
            let offsets = self.blocks.offsets(db, range);
            let bytes = match offsets.as_deref() {
                Ok([first, .., last]) => u64::from(last.saturating_sub(*first)),
                _ => u64::MAX,
            };
            if bytes > room && !unit.is_empty() {
                self.ahead = Some(range);
                break;
            }
            if let Ok(offsets) = &offsets {
                self.diag_offset = diag_offset_over(offsets, self.diag_offset, window);
            }
            self.next_ordinal = range.end_ordinal();
            unit.push(range);
            self.left = self.left.saturating_sub(bytes);
            room = room.saturating_sub(bytes);
            if room == 0 {
                break;
            }
        }
        first_diag_offset
    }
}

// No NCBI counterpart: what a worker hands to the merge.
/// The results of a unit: those of its sequences with HSP lists and its scan, up to the block that
/// failed.
#[derive(Default)]
struct XFound {
    results: Vec<BlastpSubjectResult>,
    end: ScanEnd,
    error: Option<anyhow::Error>,
}

/// The tasks of `search_blocks_of` for the blocks of `unit` with the worker's `kit`: each block read
/// into the kit's buffer (given back to it), its sequences searched, the first from the diagonal
/// offset `first_diag_offset`. Ends at a block that fails or where the scan stops. A unit in which
/// the caller asked to `stop` ends there; `search_blocks` drops the results.
fn x_search_unit<K>(
    db: &SeqDb,
    program: &str,
    unit: &[BlockRange],
    first_diag_offset: i32,
    kit: &mut XKit,
    process_subject: &K,
    stop: Stop<'_>,
) -> XFound
where
    K: Fn(&mut BlastpSubjectScratch, usize, BlastpSubjectRef<'_>, &mut BlastpSubjectResult) + Sync,
{
    kit.scratch.prepare_independent_subject(first_diag_offset);
    let mut found = XFound::default();
    let mut subject_result = BlastpSubjectResult::new(0);
    for &range in unit {
        let block = match x_read_search_block_into(db, range, &mut kit.bytes, program) {
            Ok(block) => block,
            Err(error) => {
                found.error = Some(error);
                break;
            }
        };
        // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbimpl.cpp:339-344,699-707
        let (read, stopped) = (block.len(), block.stopped_at_negative());
        for i in 0..block.len() {
            // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1580-1583
            if stop.asked() {
                return found;
            }
            let s_idx = range.first_ordinal as usize + i;
            process_subject(
                &mut kit.scratch,
                s_idx,
                block_subject(&block, i),
                &mut subject_result,
            );
            if !subject_result.x_compact_hsp_lists.is_empty() {
                found.results.push(std::mem::replace(
                    &mut subject_result,
                    BlastpSubjectResult::new(0),
                ));
            }
        }
        block.x_into_kept(&mut kit.bytes);
        let counted = std::mem::take(&mut kit.scratch.counted);
        if found
            .end
            .extend(ScanEnd::of_block(range, read, stopped, counted))
        {
            break;
        }
    }
    found
}

/// No NCBI counterpart (scheduling only): the heap bytes of a block's results while they wait.
fn x_kept_bytes(found: &XFound) -> usize {
    use std::mem::size_of;
    let results = &found.results;
    results
        .iter()
        .map(|result| {
            let lists = &result.x_compact_hsp_lists;
            lists
                .iter()
                .map(|(_, list)| list.hsps.capacity() * size_of::<XPrelimHsp>())
                .sum::<usize>()
                + lists.capacity() * size_of::<(usize, BlastpHspList<XPrelimHsp>)>()
        })
        .sum::<usize>()
        + results.capacity() * size_of::<BlastpSubjectResult>()
}

// No NCBI counterpart: the state of the window's scheduling and merge; it changes no value NCBI
// computes.
/// The window of `x_search_window`, under its lock.
struct XWindow<'a, P> {
    units: XUnits,
    /// The blocks taken (the index of the next block to take).
    taken: usize,
    /// The blocks merged (the index of the next block to merge). The slot of this block is empty:
    /// the worker that ends it merges it.
    merged: usize,
    /// The results of the blocks taken and not merged and their heap bytes, block j in slot j mod
    /// the window.
    slots: Vec<Option<(XFound, usize)>>,
    /// The blocks within this many of the oldest not merged are taken whatever the bytes.
    floor: usize,
    /// The heap bytes of the results in `slots`, and the most of them above which only the blocks
    /// within `floor` are taken.
    waiting_bytes: usize,
    max_waiting_bytes: usize,
    sink: &'a mut P,
    /// The scan of the blocks merged.
    end: ScanEnd,
    /// The first error in ordinal order, once the merge has reached it.
    error: Option<anyhow::Error>,
    /// The search stopped: an error merged, the scan's stop merged (`end`), a worker panicked, or
    /// the caller asked to.
    stopped: bool,
}

impl<P> XWindow<'_, P> {
    /// Whether the next block must wait: past the window, or past `floor` with too many bytes
    /// waiting (the module header).
    fn full(&self) -> bool {
        let past = self.taken - self.merged;
        past >= self.slots.len()
            || (past >= self.floor && self.waiting_bytes > self.max_waiting_bytes)
    }
}

/// The window and its condition: blocks merged, or the search stopped.
struct XShared<'a, P> {
    window: Mutex<XWindow<'a, P>>,
    merged: Condvar,
}

impl<'a, P> XShared<'a, P> {
    fn lock(&self) -> MutexGuard<'_, XWindow<'a, P>> {
        self.window.lock().unwrap_or_else(PoisonError::into_inner)
    }
}

/// Stops the search and wakes the waiting workers when the worker that holds it panics, so that
/// the scope can end and raise the panic.
struct XStopOnPanic<'s, 'a, P>(&'s XShared<'a, P>);

impl<P> Drop for XStopOnPanic<'_, '_, P> {
    fn drop(&mut self) {
        if std::thread::panicking() {
            self.0.lock().stopped = true;
            self.0.merged.notify_all();
        }
    }
}

/// A worker of `x_search_window`: takes the next block once the window has room for it, searches
/// it with the worker's kit (made for its first block), and puts its results into its slot,
/// merging them and the later blocks already ended when it is the oldest block not merged. Ends
/// when no block is left or the search stopped, which a worker also does for the caller (`stop`).
#[allow(clippy::too_many_arguments)]
fn x_window_worker<S, K, P>(
    db: &SeqDb,
    program: &str,
    window: i32,
    block_bytes: u64,
    shared: &XShared<'_, P>,
    new_scratch: &S,
    process_subject: &K,
    stop: Stop<'_>,
) where
    S: Fn() -> BlastpSubjectScratch,
    K: Fn(&mut BlastpSubjectScratch, usize, BlastpSubjectRef<'_>, &mut BlastpSubjectResult) + Sync,
    P: PrelimSink,
{
    let _stop_on_panic = XStopOnPanic(shared);
    let mut kit: Option<XKit> = None;
    let mut unit = Vec::new();
    let mut state = shared.lock();
    loop {
        if state.stopped {
            return;
        }
        let width = state.slots.len();
        if state.full() {
            state = shared
                .merged
                .wait(state)
                .unwrap_or_else(PoisonError::into_inner);
            continue;
        }
        if stop.asked() {
            state.stopped = true;
            shared.merged.notify_all();
            return;
        }
        let first_diag_offset = state.units.take(db, window, block_bytes, &mut unit);
        if unit.is_empty() {
            return;
        }
        let index = state.taken;
        state.taken += 1;
        drop(state);
        let kit = kit.get_or_insert_with(|| XKit {
            scratch: new_scratch(),
            bytes: Vec::new(),
        });
        let found = x_search_unit(
            db,
            program,
            &unit,
            first_diag_offset,
            kit,
            process_subject,
            stop,
        );
        let bytes = x_kept_bytes(&found);
        state = shared.lock();
        if state.stopped {
            return;
        }
        state.waiting_bytes += bytes;
        state.slots[index % width] = Some((found, bytes));
        if index != state.merged {
            continue;
        }
        // The subjects without HSP lists change no hit list, so the order of the updates is
        // the one-thread order.
        let merge = &mut *state;
        while let Some((found, bytes)) = merge.slots[merge.merged % width].take() {
            merge.merged += 1;
            merge.waiting_bytes -= bytes;
            for mut subject_result in found.results {
                merge.sink.add(&mut subject_result);
            }
            // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbimpl.cpp:339-344,699-707
            if merge.end.extend(found.end) {
                merge.stopped = true;
                break;
            }
            if found.error.is_some() {
                merge.error = found.error;
                merge.stopped = true;
                break;
            }
        }
        shared.merged.notify_all();
    }
}

// No NCBI counterpart: scheduling of the preliminary loop (NCBI's loop is cited above
// `search_blocks`); it changes no value NCBI computes.
/// The parallel stage of `x_db_keep::x_search_blocks_kept`: the blocks of at most `block_bytes`
/// searched by one task per worker, in the window `size` (module header).
#[allow(clippy::too_many_arguments)]
pub(super) fn x_search_window<S, K, P>(
    database: &BlastpDatabase,
    pool: &SearchPool<'_>,
    window: i32,
    block_bytes: u64,
    size: XWindowSize,
    new_scratch: &S,
    process_subject: &K,
    sink: &mut P,
) -> Result<ScanEnd>
where
    S: Fn() -> BlastpSubjectScratch + Sync,
    K: Fn(&mut BlastpSubjectScratch, usize, BlastpSubjectRef<'_>, &mut BlastpSubjectResult) + Sync,
    P: PrelimSink + Send,
{
    let db = &database.db;
    let program = database.program;
    let workers = pool.threads().max(1);
    let stop = pool.stop();
    #[cfg(test)]
    stop.note("database window");
    let shared = XShared {
        window: Mutex::new(XWindow {
            units: XUnits::new(window, x_sequence_bytes(database), workers),
            taken: 0,
            merged: 0,
            slots: std::iter::repeat_with(|| None).take(size.width).collect(),
            floor: size.floor,
            waiting_bytes: 0,
            max_waiting_bytes: size.max_waiting_bytes,
            sink,
            end: ScanEnd::default(),
            error: None,
            stopped: false,
        }),
        merged: Condvar::new(),
    };
    {
        let shared = &shared;
        pool.install(|| {
            rayon::scope(|scope| {
                for _ in 0..workers {
                    scope.spawn(move |_| {
                        x_window_worker(
                            db,
                            program,
                            window,
                            block_bytes,
                            shared,
                            new_scratch,
                            process_subject,
                            stop,
                        );
                    });
                }
            });
        });
    }
    let state = shared
        .window
        .into_inner()
        .unwrap_or_else(PoisonError::into_inner);
    if let Some(error) = state.error {
        return Err(error);
    }
    if !state.stopped {
        debug_assert_eq!(state.merged, state.taken, "every block taken is merged");
        debug_assert_eq!(
            state.waiting_bytes, 0,
            "every block merged gave back its bytes"
        );
    }
    Ok(state.end)
}

// No NCBI counterpart: scheduling of the preliminary loop (NCBI's loop is cited above
// `search_blocks`); it changes no value NCBI computes.
/// `x_search_window` with the window of `blocks_per_thread` blocks per worker, or
/// LOSAT_X_BPDBWIDE's (`XWindowSize::of`).
#[allow(clippy::too_many_arguments)]
pub(super) fn x_search_blocks_windowed<S, K, P>(
    database: &BlastpDatabase,
    pool: &SearchPool<'_>,
    window: i32,
    block_bytes: u64,
    blocks_per_thread: usize,
    new_scratch: &S,
    process_subject: &K,
    sink: &mut P,
) -> Result<ScanEnd>
where
    S: Fn() -> BlastpSubjectScratch + Sync,
    K: Fn(&mut BlastpSubjectScratch, usize, BlastpSubjectRef<'_>, &mut BlastpSubjectResult) + Sync,
    P: PrelimSink + Send,
{
    let wide = x_bp_db_wide();
    let size = XWindowSize::of(pool.threads().max(1), blocks_per_thread, wide);
    if wide {
        // A database of `floor` blocks or fewer behaves as without the switch.
        crate::utils::xreach::x_reach!(
            "LOSAT_X_BPDBWIDE",
            x_sequence_bytes(database) / block_bytes.max(1) > size.floor as u64
        );
    }
    x_search_window(
        database,
        pool,
        window,
        block_bytes,
        size,
        new_scratch,
        process_subject,
        sink,
    )
}

#[cfg(test)]
#[path = "x_db_window_tests.rs"]
mod tests;
