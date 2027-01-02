//! The database path of BLASTN (`-db NAME`; tasks megablast, blastn, dc-megablast and
//! blastn-short): the search of an NCBI BLAST nucleotide database read in blocks through
//! `crate::seqdb`, as NCBI BLAST+ 2.17.0 `blastn -db NAME -num_threads 1` searches it
//! (PD-LOSAT-DATABASE-SEARCH, stage DB-4).
//!
//! What differs from the search of a FASTA subject set (`-subject`):
//!
//! - the set-level numbers come from the index files (`BlastnDatabase::metadata`): the
//!   number of sequences and the total length (an `Int8`, not the `int` of the subject
//!   set's report);
//! - the preliminary stage reads the stored 2-bit data in blocks and searches them in the
//!   order of their ordinal ids (`search_blocks`); a sequence's preliminary HSPs go into
//!   the preliminary hit lists as soon as its block is handed over (LOSAT_X_BNDBSTREAM; without
//!   it, when its block's round is searched), so nothing but the hit lists is kept for the
//!   whole database;
//! - the traceback reads again, by ordinal id, the sequences of the preliminary hit lists
//!   (`traceback_listed`), with their ambiguity codes (BLASTNA);
//! - the definition lines of the final hit lists are read after each query batch's
//!   traceback (`read_titles`), and the reports show the database
//!   (`BlastnDatabase::pairwise_database`, `name`) and the stored titles and letters of the
//!   reported sequences only (`reported_subjects`).
//!
//! The per-subject kernel, the hit lists and the report writers are those of the
//! `-subject` path (`subject_passes.rs`, a child of `run.rs`); the opening of the database, the reader's errors and the
//! rules for the stored titles are shared with BLASTP (`algorithm::common::database`).

use std::cell::RefCell;
use std::collections::hash_map::Entry;
use std::collections::{BTreeMap, HashMap};
use std::sync::Arc;

use anyhow::{Context, Result};
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
use rayon::prelude::*;

use crate::algorithm::blastn::coordination::SubjectMetadata;
use crate::algorithm::blastn::hsp::{BlastnHitList, BlastnHspList, BlastnOutputFormat};
pub(super) use crate::algorithm::common::database::PreliminaryReadError;
use crate::algorithm::common::database::{
    self as shared, titled_parsed, ParsedShown, ReportedHeader, ScanEnd,
};
use crate::algorithm::common::held_database::{HeldDatabase, SearchDatabase};
use crate::blastinput::db_mask::{DbMaskOption, ResolvedMask};
use crate::blastinput::fasta_reader::FastaRecord;
use crate::blastinput::ncbi_environment::ApplicationSettings;
use crate::ncbi_exception::NcbiException;
use crate::report::db_subject::{HitLoads, ParsedSubject};
use crate::report::pairwise::PairwiseDatabase;
use crate::report::tabular::{PrintedIds, SubjectFetch};
use crate::seqdb::{
    BasePieces, BlockMasks, BlockRange, MaskBlock, NucleotideAmbiguity, SeqDb, SeqDbError, SeqType,
    SequenceBlock, XListedLetters,
};
use crate::sequence::packed_subject::PackedNucleotide;
use crate::utils::threading::SearchPool;

use super::traceback_subject::TracedLetters;
use super::x_in_order::InOrder;
use super::{BlastnSubjectRef, SubjectPacked};

/// Bytes of the sequence file that one block of the preliminary stage holds at most
/// (`SeqDb::next_block`; a longer sequence is a block of its own). No NCBI counterpart:
/// NCBI maps the volume files and hands its threads chunks of ordinal ids
/// (seqdbimpl.cpp:328-350). The size does not change which sequences are searched or
/// their order.
const BLOCK_BYTES: u64 = 1 << 20;

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1411-1426
/// The blocks that the preliminary stage reads: which sequences, in blocks of which size. The one
/// place where the stage's blocks end.
#[derive(Clone, Copy)]
struct BlockCut {
    /// The bytes of a block at most (`SeqDb::next_block`).
    bytes: u64,
    /// The ordinal id at which NCBI's search ends with an exception
    /// (`mb_index_seeds::IndexSeeds::end`): it searches no sequence from there on, so none is read
    /// here and none of their read errors is the search's. `u32::MAX` without one.
    end: u32,
}

impl BlockCut {
    /// Every sequence, in blocks of at most `bytes`.
    #[cfg(test)]
    const fn all(bytes: u64) -> Self {
        let end = u32::MAX;
        BlockCut { bytes, end }
    }

    /// The block of `db` that starts at the ordinal id `first_ordinal`; `None` at the end.
    fn next_block(self, db: &SeqDb, first_ordinal: u32) -> Option<BlockRange> {
        db.next_block(first_ordinal, self.bytes)?.before(self.end)
    }

    /// `blocks`, a list of `SeqDb::next_block`'s blocks in ordinal order, cut at `end` as
    /// `next_block` cuts them.
    #[cfg(all(
        feature = "parallel",
        any(not(target_arch = "wasm32"), feature = "wasm-threads")
    ))]
    fn cut_list(self, mut blocks: Vec<BlockRange>) -> Vec<BlockRange> {
        while let Some(last) = blocks.pop() {
            if let Some(last) = last.before(self.end) {
                blocks.push(last);
                break;
            }
        }
        blocks
    }
}

/// Blocks that one parallel round of the preliminary stage reads and searches per
/// thread before their results are merged in ordinal order. No NCBI counterpart (as
/// `BLOCK_BYTES`).
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
const BLOCKS_PER_THREAD: usize = 8;

// EXPERIMENT (LOSAT_X_BNDBCUT): the blocks of the preliminary stage cut
// by the database size and the thread count (a child module, so that it uses the private
// driver of this file).
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
#[path = "x_db_cut.rs"]
mod x_db_cut;

// EXPERIMENT (LOSAT_X_BNDBSTREAM): the parallel preliminary stage without rounds, the blocks'
// results handed to the hit lists in ordinal order while the threads search the next blocks (a
// child module, so that it uses the private block reader of this file).
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
#[path = "x_db_stream.rs"]
mod x_db_stream;

/// No NCBI counterpart (scheduling only): the heap bytes of a result of the preliminary stage
/// while it waits to be handed over in `x_db_stream.rs`'s window.
#[cfg_attr(
    not(all(
        feature = "parallel",
        any(not(target_arch = "wasm32"), feature = "wasm-threads")
    )),
    allow(dead_code)
)]
pub(super) trait XWaitingBytes {
    fn x_waiting_bytes(&self) -> usize;
}

/// No NCBI counterpart (where LOSAT keeps a result until the hand-over): what the preliminary
/// stage of a database search keeps of a sequence searched on a scratch `T`.
pub(super) trait KeptResult<T>: XWaitingBytes + Sized {
    /// What a worker's scratch still holds for the hand-over in ordinal order after the last
    /// sequence of a block, if anything: it is handed over after that sequence's result, under the
    /// block's last ordinal id.
    #[cfg_attr(
        not(all(
            feature = "parallel",
            any(not(target_arch = "wasm32"), feature = "wasm-threads")
        )),
        allow(dead_code)
    )]
    fn end_of_block(scratch: &mut T) -> Option<Self>;

    /// Whether it has work that needs no order, which any thread can do after the hand-over settled
    /// it (`x_in_order::InOrder`).
    #[cfg_attr(
        not(all(
            feature = "parallel",
            any(not(target_arch = "wasm32"), feature = "wasm-threads")
        )),
        allow(dead_code)
    )]
    fn has_finish(&self) -> bool {
        false
    }
}

#[cfg(test)]
impl<T> KeptResult<T> for u32 {
    fn end_of_block(_: &mut T) -> Option<Self> {
        None
    }
}

#[cfg(test)]
impl<T> KeptResult<T> for u64 {
    fn end_of_block(_: &mut T) -> Option<Self> {
        None
    }
}

impl<T> XWaitingBytes for Vec<T> {
    fn x_waiting_bytes(&self) -> usize {
        self.capacity().saturating_mul(std::mem::size_of::<T>())
    }
}

#[cfg(test)]
impl XWaitingBytes for u32 {
    fn x_waiting_bytes(&self) -> usize {
        0
    }
}

#[cfg(test)]
impl XWaitingBytes for u64 {
    fn x_waiting_bytes(&self) -> usize {
        0
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_encoding.c:75-78
/// The IUPAC letter of a BLASTNA code.
#[cfg(test)]
const BLASTNA_TO_IUPACNA: [u8; 16] = *b"ACGTRYMKWSBDHVN-";

// NCBI reference (598d8ae6): c++/src/algo/blast/api/seqsrc_seqdb.cpp:375,388-391
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1376-1378
// NCBI's preliminary stage reads each sequence in place in the mapped volume (`GetFileDataPtr`,
// seqdbvol.cpp:1817, cited above `block_subject`), and each search thread allocates its search
// structures once. LOSAT reads a block with one positioned read (`seqdb::file`, no mapping, so
// that native builds and WebAssembly share the reader): each worker keeps one buffer for its
// blocks, read again for each block. It is allocated once per worker and grows only for a larger
// block, and only its bytes past the last block's length are zeroed.
/// `SeqDb::read_block` (the preliminary stage's blocks), as the stage reads them
/// (`SeqDb::x_read_nucleotide_stage_block`, `StageBlock`): with LOSAT_X_BNREAD (`x_bn_read`) the
/// stored bytes of a long sequence (more than `JOB_BYTES`) stay in the file, where its chunks read
/// theirs (`StageWindow`); at `0` the block is read whole. With
/// LOSAT_X_BNMAPPED, into the worker's block buffer `kept` (below 1 MiB the worker's own buffer,
/// kept from one block to the next; a block of 1 MiB or more, one long sequence or at one
/// thread a block of exactly 1 MiB, in a buffer of `utils::x_mapped::X_BYTES`); `x_done_kept_block`
/// gives the buffer back. Out of line, as the read of a block was before: inlined into the
/// one-thread loop (`search_blocks_of`), its call of `Volume::read_block_in` with arguments on the
/// stack made the loop pass the stack argument of every subject's `search_subject` call with pushes
/// (+3 instructions per subject on syn megablast).
#[inline(never)]
fn x_read_block<'db>(
    db: &'db SeqDb,
    range: BlockRange,
    kept: &mut Vec<u8>,
    extensions: &'db std::sync::atomic::AtomicU64,
) -> Result<StageBlock<'db>, SeqDbError> {
    let kept = super::x_bn_mapped().then_some(kept);
    // The switch is read only for a block with a longer sequence.
    let whole = Some((JOB_BYTES, super::x_bn_read as fn() -> bool));
    let read = db.x_read_nucleotide_stage_block(range, whole, kept)?;
    Ok(StageBlock {
        db,
        range,
        read,
        extensions,
        error: std::sync::Mutex::new(None),
    })
}

/// The end of a block of the preliminary stage: with LOSAT_X_BNMAPPED, gives the buffer of a
/// block of `x_read_block` back for the worker's next block (`SequenceBlock::x_into_kept`: into
/// `kept` below 1 MiB, else to `utils::x_mapped::X_BYTES`), and returns the block's error: the
/// first read of its deferred sequence's bytes that failed (`StageBlock::record`), which the
/// loop that searched the block (or `search_again`) returns right after its sequences
/// (`search_read_error`), where the whole read of the block returns its error, so that it keeps its
/// place in ordinal order.
fn x_done_kept_block(block: StageBlock<'_>, kept: &mut Vec<u8>) -> Result<(), SeqDbError> {
    let error = block.error.into_inner().unwrap_or_else(|e| e.into_inner());
    if super::x_bn_mapped() {
        block.read.x_into_kept(kept);
    }
    error.map_or(Ok(()), |(_, error)| Err(error))
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:221-310
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:243-250
// A subject's chunks are `MAX_DBSEQ_LEN` letters long (`s_GetNextSubjectChunk`); a chunk is read
// from its first byte and its letters' bounds are the chunk's.
/// The stored bytes that the search of a full chunk reads: its `MAX_DBSEQ_LEN` letters
/// (`MAX_DBSEQ_LEN / 4` bytes) and the byte after them, which the chunk's scans and extensions read
/// (`SubjectChunk::packed_range`). A block of several sequences (each shorter than the block's cut)
/// and a sequence whose stored bytes and ambiguity data are no more than these (none of more than
/// 5,000,003 letters) are read whole, in one read (`x_read_block`); the bytes of a longer sequence
/// are read this many at a time (`StageWindow`).
const JOB_BYTES: u64 = (crate::core::subject_split::MAX_DBSEQ_LEN / 4 + 1) as u64;

/// No NCBI counterpart (where LOSAT keeps its bytes; NCBI lends its mapping of the volume,
/// `seqdb::XStageBlock`): a block of the preliminary stage (`x_read_block`) as its sequences lend it
/// (`BlastnSubjectRef::block`): its sequences, which that stage reads again after the scan for the
/// letters of an `-ungapped` search's re-evaluation (`BlastnDatabase::with_blastna`), and for a
/// deferred last sequence (`BlastnSubjectRef::packed`, `SubjectPacked::Deferred`) what its reads
/// need: the database, the block's volume, and the first of their errors.
pub(super) struct StageBlock<'db> {
    db: &'db SeqDb,
    /// The sequences of the block, whose masks are read once for all of them
    /// (`BlastnDatabase::stored_masks`).
    pub(super) range: BlockRange,
    /// The stored data of those sequences (held here, not behind a second reference: every sequence
    /// of every database search reads its place through it).
    read: crate::seqdb::XStageBlock,
    /// The initial hits that the word finder saved in the chunks of those sequences
    /// (`prelim_subject::chunk_hsp_list`), which the block's scan hands over with its results
    /// (`ScanEnd::counted`): NCBI's count holds none of a block that its scan never read. The block
    /// of a sequence searched again (`search_again`) counts into the batch's own.
    /// A reference: a counter inside the block costs an ungapped search 2 to 4 instructions per
    /// sequence.
    pub(super) extensions: &'db std::sync::atomic::AtomicU64,
    /// The first failed read of the deferred sequence's bytes, by its offset in the sequence file
    /// (the lowest offset wins, as in the one-thread order of the reads).
    error: std::sync::Mutex<Option<(u64, SeqDbError)>>,
}

impl StageBlock<'_> {
    /// The number of sequences.
    fn len(&self) -> usize {
        self.read.len()
    }

    /// `SequenceBlock::stopped_at_negative`.
    fn stopped_at_negative(&self) -> bool {
        self.read.stopped_at_negative()
    }

    /// The deferred sequence (`seqdb::XDeferred`).
    pub(super) fn deferred(&self) -> crate::seqdb::XDeferred {
        self.read.deferred().expect("a deferred sequence")
    }

    /// Whether a read of the deferred sequence's bytes failed (`record`): asked after a batch of
    /// chunks on the pool, and with the claims before a chunk's search and at each merge.
    #[cfg(any(
        test,
        all(
            feature = "parallel",
            any(not(target_arch = "wasm32"), feature = "wasm-threads")
        )
    ))]
    pub(super) fn x_failed(&self) -> bool {
        self.error
            .lock()
            .unwrap_or_else(|e| e.into_inner())
            .is_some()
    }

    /// Keeps `error`, the failed read at byte `at` of the sequence file, unless one at a lower
    /// byte is kept.
    #[cold]
    fn record(&self, at: u64, error: SeqDbError) {
        let mut kept = self.error.lock().unwrap_or_else(|e| e.into_inner());
        if kept.as_ref().is_none_or(|(first, _)| at < *first) {
            *kept = Some((at, error));
        }
    }

    /// A window on the deferred sequence's stored bytes, with none at hand yet.
    pub(super) fn x_window(&self) -> StageWindow<'_> {
        StageWindow {
            block: self,
            bytes: Vec::new(),
            from: 0,
            to: 0,
        }
    }
}

/// No NCBI counterpart: bytes at hand of a deferred sequence (`StageWindow::x_held`).
pub(super) struct StageLetters<'s> {
    /// The stored bytes from `from` on.
    pub(super) packed: &'s [u8],
    pub(super) from: usize,
    /// The number of the sequence's stored bytes.
    pub(super) stored: usize,
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:478-483
// NCBI reference (598d8ae6): c++/src/algo/blast/api/seqsrc_seqdb.cpp:323-328,375 (cited at
// `seqdb::XStageBlock`)
/// No NCBI counterpart (NCBI lends a sequence's bytes in its mapping of the volume): the one reader
/// of the bytes of a deferred sequence, for a loop over its chunks
/// (`prelim_subject::collect_subject_prelim`): one job's bytes (`JOB_BYTES`) at hand at a time, in a
/// buffer of `utils::x_mapped::X_BYTES` that goes back when the loop is done, so that the next loop
/// takes it with its pages resident. It has room for one job's bytes, but only those read are
/// touched: the last chunk of a sequence, a job of its own with threads, is often short (a tenth of
/// a job for a genome of 5.5 million letters).
pub(super) struct StageWindow<'s> {
    block: &'s StageBlock<'s>,
    /// Empty until the first read; then as long as the longest read, with room for `JOB_BYTES`.
    bytes: Vec<u8>,
    /// The sequence's stored bytes `[from, to)` are at the start of `bytes`.
    from: usize,
    to: usize,
}

impl StageWindow<'_> {
    /// The bytes at hand with those that the search of `chunk` reads (`SubjectChunk::packed_range`),
    /// read where they are not. `None` when their read fails (the block's error,
    /// `StageBlock::record`). `window`: a deferred sequence's.
    #[cold]
    #[inline(never)]
    pub(super) fn refill<'s>(
        window: &'s mut Option<Self>,
        chunk: &super::SubjectChunk,
    ) -> Option<StageLetters<'s>> {
        let window = window.as_mut().expect("a deferred sequence's window");
        let (from, to) = chunk.packed_range(window.block.deferred().stored);
        window.x_held(from, to)
    }

    /// The bytes at hand that hold the stored bytes `[from, to)` (`from < to`, `to` <= their
    /// number). Where they do not, they are read first with the bytes after them, up to one job's
    /// from `from` or the stored end, so that the short chunks of a hard-masked sequence that follow
    /// are slices of one read; a full chunk is one job's bytes already. Where that longer read
    /// fails, the bytes `[from, to)` are read alone: a page that no chunk needs fails nothing. `None`
    /// when their own read fails, its error kept as the block's (`StageBlock::record`).
    pub(super) fn x_held(&mut self, from: usize, to: usize) -> Option<StageLetters<'_>> {
        let stored = self.block.deferred().stored;
        debug_assert!(from < to && to <= stored);
        if from < self.from || self.to < to {
            let job_end = to.max(stored.min(from + JOB_BYTES as usize));
            let mut read = self.x_read(from, job_end);
            if read.is_err() && job_end > to {
                read = self.x_read(from, to);
            }
            if let Err((at, error)) = read {
                self.block.record(at, error);
                return None;
            }
        }
        Some(StageLetters {
            packed: &self.bytes[..self.to - self.from],
            from: self.from,
            stored,
        })
    }

    /// Reads the stored bytes `[from, to)` from the file in one read
    /// (`SeqDb::x_read_nucleotide_job`). After a failed read (its byte in the sequence file and its
    /// error) no bytes are at hand.
    fn x_read(&mut self, from: usize, to: usize) -> Result<(), (u64, SeqDbError)> {
        let len = to - from;
        (self.from, self.to) = (0, 0);
        if self.bytes.len() < len {
            self.x_give_back();
            self.bytes = crate::utils::x_mapped::X_BYTES.x_filled_room(
                len,
                len.max(JOB_BYTES as usize),
                0u8,
            );
            x_count_buffer(true);
        }
        x_count_read();
        let StageBlock { db, range, .. } = self.block;
        let at = self.block.deferred().start + from as u64;
        db.x_read_nucleotide_job(range, at, &mut self.bytes[..len])
            .map_err(|error| (at, error))?;
        (self.from, self.to) = (from, to);
        Ok(())
    }

    /// Gives the buffer, if there is one, back to `utils::x_mapped::X_BYTES`.
    fn x_give_back(&mut self) {
        let mut bytes = std::mem::take(&mut self.bytes);
        if !bytes.is_empty() {
            crate::utils::x_mapped::X_BYTES.give(&mut bytes);
            x_count_buffer(false);
        }
    }
}

impl Drop for StageWindow<'_> {
    fn drop(&mut self) {
        self.x_give_back();
    }
}

// No NCBI counterpart: counters of the summary line (`x_bn_read_print_summary`, LOSAT_X_STATS):
// the reads of deferred sequences' bytes (`StageWindow::x_read`, LOSAT_X_BNREAD), and the windows
// with a buffer at once (one a worker, as a chunk's search runs no other chunk's job while it
// waits, and one more for a subject whose merge searches a chunk again) with their high, counted
// only where LOSAT_X_STATS is set (`xstats::on`); they change no value NCBI computes.
static X_CHUNK_READS: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);
static X_CHUNK_BUFS_LIVE: std::sync::atomic::AtomicUsize = std::sync::atomic::AtomicUsize::new(0);
static X_CHUNK_BUFS_HIGH: std::sync::atomic::AtomicUsize = std::sync::atomic::AtomicUsize::new(0);

/// No NCBI counterpart (LOSAT_X_STATS): counts a read of `StageWindow::x_read`.
fn x_count_read() {
    if crate::utils::xstats::on() {
        X_CHUNK_READS.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
    }
}

/// No NCBI counterpart (LOSAT_X_STATS): counts a buffer that a `StageWindow` took (`taken`) or gave
/// back.
fn x_count_buffer(taken: bool) {
    use std::sync::atomic::Ordering::Relaxed;
    if !crate::utils::xstats::on() {
        return;
    }
    if taken {
        let live = X_CHUNK_BUFS_LIVE.fetch_add(1, Relaxed) + 1;
        X_CHUNK_BUFS_HIGH.fetch_max(live, Relaxed);
    } else {
        X_CHUNK_BUFS_LIVE.fetch_sub(1, Relaxed);
    }
}

/// No NCBI counterpart: the summary line `main` prints at exit with LOSAT_X_STATS when a deferred
/// sequence's bytes were read (LOSAT_X_BNREAD): `reads=` those reads (not that of its last byte with
/// its block), `bufs_high=` the most buffers of one job's bytes in use at once.
pub(super) fn x_bn_read_print_summary() {
    use std::sync::atomic::Ordering::Relaxed;
    if crate::utils::xstats::on() {
        let reads = X_CHUNK_READS.load(Relaxed);
        if reads > 0 {
            crate::report::ostream::diag_line!(
                "[X_STATS] BNREAD reads={} bufs_high={}",
                reads,
                X_CHUNK_BUFS_HIGH.load(Relaxed)
            );
        }
    }
}

/// No NCBI counterpart (where LOSAT keeps its bytes): a worker of the parallel preliminary stage
/// (the rounds' `map_init`, `x_db_stream.rs`'s window), its search scratch and its block buffer
/// (`x_read_block`), both kept from one block to the next.
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
struct XWorker<T> {
    scratch: T,
    bytes: Vec<u8>,
}

#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
impl<T> XWorker<T> {
    fn new(scratch: T) -> Self {
        Self {
            scratch,
            bytes: Vec::new(),
        }
    }
}

/// No NCBI counterpart (who searches with a scratch): the scratches of the preliminary stage of a
/// database search (`search_blocks`'s `new_scratch`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum ScratchUse {
    /// The one-thread loop: every sequence in the order of its ordinal id, on one scratch.
    Ordinal,
    /// A worker of the parallel stage: runs of sequences in ordinal order, from first sequences
    /// that change from one execution to the next; its results are handed over in ordinal order.
    Worker,
}

/// No NCBI counterpart: `search`, the kernel of `search_blocks`, as it is. A closure takes an
/// attribute (`#[inline(always)]`) only as an argument of a call.
#[inline(always)]
pub(super) fn block_kernel<T, R, K>(search: K) -> K
where
    K: Fn(&mut T, u32, BlastnSubjectRef<'_>) -> Option<R>,
{
    search
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1407-1426
/// Sequence `ordinal` read again, as a block of its own, and given to `search` as the preliminary
/// stage gave it (`block_subject`): the hand-over in ordinal order searches a sequence again on
/// the one-thread diagonal table, or a chunk of a long one, when a worker's search of it made other
/// decisions, and the finish of a long one reads its letters (`diag_spec.rs`). `bytes` is the block buffer of the one who searches again, and `extensions`
/// counts the initial hits that this search saves (`StageBlock::extensions`).
pub(super) fn search_again<T>(
    database: &BlastnDatabase,
    ordinal: u32,
    bytes: &mut Vec<u8>,
    extensions: &std::sync::atomic::AtomicU64,
    search: impl FnOnce(BlastnSubjectRef<'_>) -> T,
) -> Result<T> {
    let read_error = |error| search_read_error(error, database.program);
    let range = (database.db)
        .x_block_range(ordinal, ordinal.saturating_add(1))
        .ok_or_else(|| {
            anyhow::anyhow!("LOSAT internal error: sequence {ordinal} is not in the database")
        })?;
    let block = x_read_block(&database.db, range, bytes, extensions).map_err(read_error)?;
    let found = search(block_subject(&block, 0).map_err(read_error)?);
    // A failed read of a long sequence's bytes by `search` is the block's error.
    x_done_kept_block(block, bytes).map_err(read_error)?;
    Ok(found)
}

/// `SeqDb::read_nucleotide_search_sequence`, mapped with LOSAT_X_BNMAPPED.
fn x_read_sequence(db: &SeqDb, ordinal: u32) -> Result<SequenceBlock, SeqDbError> {
    if super::x_bn_mapped() {
        db.x_read_nucleotide_search_sequence_mapped(ordinal)
    } else {
        db.read_nucleotide_search_sequence(ordinal)
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1540-1592
// NCBI's traceback fetch lends the stored bytes in its mapping of the file.
/// The database sequence `ordinal` as the traceback decodes it (`SeqDb::x_read_listed_letters`):
/// with LOSAT_X_BNREAD the packed bytes of a sequence of at least `x_tb_range_min` bases stay in
/// the file; else, and in WebAssembly (whose reads cost more), the sequence is read whole as
/// `x_read_sequence` reads it.
fn x_read_listed(db: &SeqDb, ordinal: u32) -> Result<XListedLetters<'_>, SeqDbError> {
    let min_bases = (!cfg!(target_arch = "wasm32")).then(|| {
        let min = super::x_tb_range_min() as u64;
        (min, super::x_bn_read as fn() -> bool)
    });
    db.x_read_listed_letters(ordinal, min_bases, super::x_bn_mapped())
}

/// With LOSAT_X_BNMAPPED, gives a sequence that `x_read_listed` read whole back to
/// `utils::x_mapped::X_BYTES`.
fn x_done_listed(stored: XListedLetters<'_>) {
    if super::x_bn_mapped() {
        if let Some(block) = stored.x_into_whole() {
            block.x_recycle();
        }
    }
}

/// With LOSAT_X_BNMAPPED, gives letters of `x_blastna_whole` or of the `-ungapped` re-evaluation
/// (`run::x_letters_room`) back to `utils::x_mapped::X_BYTES`.
pub(super) fn x_done_bytes(mut bytes: Vec<u8>) {
    if super::x_bn_mapped() {
        super::x_bn_mapped_reach(bytes.len());
        crate::utils::x_mapped::X_BYTES.give(&mut bytes);
    }
}

/// A reader error outside the preliminary search as the command line reports it
/// (`algorithm::common::database::database_error`), LOSAT's refusals naming `program`
/// (`BlastnDatabase::program`).
fn database_error(error: SeqDbError, program: &str) -> anyhow::Error {
    shared::database_error(error, program)
}

/// A reader error while the preliminary search reads the sequences
/// (`algorithm::common::database::search_read_error`), LOSAT's refusals naming `program`
/// (`BlastnDatabase::program`).
fn search_read_error(error: SeqDbError, program: &str) -> anyhow::Error {
    shared::search_read_error(error, program)
}

/// The opening of a search's database made before the search (`shared::open_for_total`), its
/// error too, which the search takes (`BlastnDatabase::open_restricted`).
pub(super) use shared::OpenedDatabase;

/// The database of a `-db` search: the opened database, its name as NCBI keeps it
/// (`BlastnArgs::database_name`: the `-db` value without white space at its ends) and its
/// numbers as the search uses them.
pub(crate) struct BlastnDatabase {
    pub(crate) db: SeqDb,
    name: Vec<u8>,
    /// The taxonomy database of this run, opened at the first name asked for (outfmt 15 and 16,
    /// and the batches' prefetch of outfmt 0, 5, 6, 7 and 17).
    taxdb: shared::TaxdbRun,
    /// The batch whose reports the loop writes next (LOSAT_X_RPTSTREAM, `before_batch`; empty
    /// without it, where the loop records nothing), for `reported_subjects`.
    written_batch: std::sync::Mutex<WrittenBatch>,
    /// The reads where NCBI makes its formatter (`shared::FormatterReads`, `read_at_formatter`):
    /// whether the database has parsed Seq-ids, whose subjects NCBI's prefetch can fail at
    /// (`batch_prefetch`), and the numbers the statistics read (`SeqDb::statistics`: a total
    /// that is not positive reads the length of OID 0 there, the one read of it, line RG T8n).
    formatter_reads: shared::FormatterReads,
    /// The name in LOSAT's refusals: the running application's (`Program::name`), BLASTN's or
    /// that of the application that runs a BLASTN strategy (`BlastnArgs::app`).
    program: &'static str,
    /// Requested `-num_threads` of this search (used to refuse `amb > next` traceback reads at
    /// 2+ threads where NCBI BLAST+ aborts).
    mt_threads: usize,
    /// The subjects traced on the slices of NCBI's partial fetch whose ambiguity data the
    /// rebuild of the whole sequence reads past (`traceback_listed`), for the reports' reads of
    /// them (`reported_subjects`); empty on an undamaged database.
    pub(super) overruns: Overruns,
}

/// The BLASTN database of a call (line LIB-SESSION `Held`, `api::held::HeldDatabases`): opened
/// by the call's first search and read by each later one (`BlastnDatabase::open_held`), and the
/// total length that the mixer of BLASTN's application reads for its first batch size
/// (`QueryBatchSizes::of_database`), read once per call.
pub(crate) type HeldBlastn = HeldDatabase<BlastnDatabase>;

impl SearchDatabase for BlastnDatabase {
    const SEQTYPE: SeqType = SeqType::Nucleotide;

    fn db(&self) -> &SeqDb {
        &self.db
    }

    fn db_mut(&mut self) -> &mut SeqDb {
        &mut self.db
    }

    fn db_name(&self) -> &[u8] {
        &self.name
    }

    fn taxdb_mut(&mut self) -> &mut shared::TaxdbRun {
        &mut self.taxdb
    }

    /// `program` is the opening's; `written_batch` (the batch the loop writes next), `overruns`
    /// (the subjects that the search traced past their ambiguity data, which its reports read) and
    /// `mt_threads` (each search's `with_mt_mode`) are made again.
    fn begin_own_fields(&mut self) {
        let Self {
            db: _,
            name: _,
            taxdb: _,
            formatter_reads: _,
            program: _,
            written_batch,
            mt_threads,
            overruns,
        } = self;
        *written_batch = Default::default();
        *mt_threads = 1;
        *overruns = Default::default();
    }
}

/// The sequences of `BlastnDatabase::overruns`, by ordinal id: where NCBI's rebuild reads past
/// their ambiguity data (`seqdb::AmbiguityReach`) and the error of such a read.
#[derive(Debug, Default)]
pub(super) struct Overruns {
    /// Whether `traced` holds one (read before its lock).
    any: std::sync::atomic::AtomicBool,
    traced: std::sync::Mutex<HashMap<u32, Overrun>>,
}

/// A sequence of `Overruns`: its length, where NCBI's rebuild reads past its ambiguity data, and
/// the error of such a read.
#[derive(Clone, Debug)]
struct Overrun {
    length: usize,
    reach: crate::seqdb::AmbiguityReach,
    error: Arc<SeqDbError>,
}

impl Overruns {
    fn insert(&self, ordinal: u32, overrun: Overrun) {
        self.traced
            .lock()
            .unwrap_or_else(std::sync::PoisonError::into_inner)
            .insert(ordinal, overrun);
        self.any.store(true, std::sync::atomic::Ordering::Release);
    }

    /// The overrun of sequence `ordinal`, or `None`.
    fn get(&self, ordinal: u32) -> Option<Overrun> {
        if !self.any.load(std::sync::atomic::Ordering::Acquire) {
            return None;
        }
        self.traced
            .lock()
            .unwrap_or_else(std::sync::PoisonError::into_inner)
            .get(&ordinal)
            .cloned()
    }
}

/// The query batch whose reports the loop writes next (LOSAT_X_RPTSTREAM, which writes each batch's
/// reports before the next batch; `BlastnDatabase::before_batch`).
#[derive(Debug, Default)]
struct WrittenBatch {
    /// The run's record of its loads (`shared::TaxdbRun::loaded`) before the batch, from which the
    /// walk of the batch's loads starts (`reported_subjects`' `hit_loads`).
    before: crate::report::db_subject::LoadsBefore,
    /// The batch's first query in the call, its number in the record, and the rows of its first
    /// format that read the subjects, which the record notes after that walk
    /// (`BlastnDatabase::note_written`, which takes it); `None` once noted.
    note: Option<(usize, SubjectFetch)>,
    /// Where outfmt 5 is the first format: whether NCBI's XML stream cuts the report of each
    /// query of the batch before its first `Hit` (`shared::XmlCuts`), taken with `note`; `None`
    /// for any other first format.
    cuts: Option<Vec<bool>>,
}

/// The length and the ambiguity runs of the database sequences that one report call wrote
/// letters of (`BlastnDatabase::sam_letters`), by ordinal id.
#[derive(Default)]
pub(super) struct SamLetterCache(RefCell<HashMap<u32, NucleotideAmbiguity>>);

/// The letters of a database sequence in BLASTNA as an ungapped (`-ungapped`) search re-evaluates
/// the sequence's HSPs on them (`BlastnDatabase::with_blastna`): decoded a range at a time, by any
/// thread, with the masked letters of `-db_hard_mask`.
pub(super) struct ReevaluationLetters<'a> {
    stored: crate::seqdb::XStoredLetters<'a>,
    /// The sequence's stored masks with `-db_hard_mask`, else none.
    hard_masks: &'a [(u32, u32)],
    /// `BlastnDatabase::program`.
    program: &'static str,
}

impl ReevaluationLetters<'_> {
    /// The number of letters of the sequence.
    pub(super) fn length(&self) -> usize {
        self.stored.length()
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1619-1707
    /// The letters `[from, to)` of NCBI's fetch of the whole sequence into `letters`, every byte
    /// written (`XStoredLetters::blastna_into`, then `mask_hard_letters`). A read error is the
    /// preliminary search's.
    pub(super) fn read(&self, from: usize, to: usize, letters: &mut [u8]) -> Result<()> {
        self.stored
            .blastna_into(from, to, letters)
            .map_err(|error| search_read_error(error, self.program))?;
        mask_hard_letters(letters, self.hard_masks, &[(from, to)], |at| at - from);
        Ok(())
    }
}

impl BlastnDatabase {
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:2645-2668
    // (`Blast_HSPListReevaluateUngapped`)
    /// Calls `use_letters` with the letters of database sequence `ordinal` in BLASTNA
    /// (`ReevaluationLetters`): the subject that an ungapped (`-ungapped`) search re-evaluates its
    /// HSPs on in the preliminary stage (NCBI gets the sequence again, unpacked, for a sequence
    /// whose HSP list is not empty), with `-db_hard_mask` (the algorithm `hard_mask`) its masked
    /// letters 'B' (`mask_hard_letters`; NCBI's fetch in BLASTNA applies the masks). NCBI's second
    /// fetch reads the mapped volume again and unpacks all of it. The letters here are decoded in the
    /// ranges that `use_letters` asks for, from the block that the sequence was searched in
    /// (`block`), which holds the stored bytes and the ambiguity data of every sequence but a long
    /// last one (`XStageBlock::x_holding`), and that one's from the files, as `x_read_listed` reads
    /// it. The ambiguity runs are decoded once, here, and the masks come from `masks`, which holds
    /// those of the block since the search of the sequence (`seq_ranges_into`). A read error is the
    /// preliminary search's; damaged ambiguity data are found here, whatever the ranges, a failed
    /// read of a long sequence's bytes where a range needs them.
    pub(super) fn with_blastna<T>(
        &self,
        block: &StageBlock<'_>,
        ordinal: u32,
        hard_mask: Option<i32>,
        masks: &mut MaskBlock,
        use_letters: impl FnOnce(&ReevaluationLetters<'_>) -> Result<T>,
    ) -> Result<T> {
        let i = (ordinal - block.range.first_ordinal) as usize;
        let read_error = |error| search_read_error(error, self.program);
        let mut listed = None;
        let stored = match block.read.x_holding(i) {
            Some(sequences) => sequences.x_stored_letters(i),
            None => {
                let read = x_read_listed(&self.db, ordinal).map_err(read_error)?;
                listed.insert(read).x_stored_letters()
            }
        }
        .map_err(read_error)?;
        let hard_masks = match hard_mask {
            Some(algo_id) => self.stored_masks(
                block.range,
                ordinal,
                algo_id,
                masks,
                shared::search_read_error_of,
            )?,
            None => &[],
        };
        let result = use_letters(&ReevaluationLetters {
            stored,
            hard_masks,
            program: self.program,
        });
        if let Some(listed) = listed {
            x_done_listed(listed);
        }
        result
    }

    // NCBI reference (598d8ae6): c++/src/objtools/format/sam_formatter.cpp:185
    /// The OIDs of the database's ordinal ids, which name the reported sequences without
    /// parsed Seq-ids (`gnl|BL_ORD_ID|n`).
    pub(super) fn oid_map(&self) -> crate::seqdb::OidMap<'_> {
        self.db.oid_map()
    }

    /// The length in bases of each of the database sequences `ordinals` (outfmt 17: the
    /// Bioseq's length for `@SQ` and the clips of a record), from the index and the last byte
    /// of each sequence's packed bases; no letters are read.
    pub(super) fn sam_lengths(&self, ordinals: &[u32]) -> Result<Vec<usize>> {
        ordinals
            .iter()
            .map(|&ordinal| {
                self.db
                    .nucleotide_length(ordinal)
                    .map_err(|error| database_error(error, self.program))
            })
            .collect()
    }

    /// The tabular `slen` of the reported sequences `ordinals` by rank: the length of the Bioseq
    /// whose record the rank's row writes (`parsed[rank]`, the holder's where the record writers
    /// write another sequence's record for it, `report::shown_bioseq`), else of the sequence.
    pub(super) fn tabular_lengths(
        &self,
        ordinals: &[u32],
        parsed: &[Option<Arc<ParsedSubject>>],
    ) -> Result<Vec<usize>> {
        let read = |rank: usize, ordinal: u32| {
            parsed
                .get(rank)
                .and_then(Option::as_deref)
                .and_then(ParsedSubject::database_sequence)
                .map_or(ordinal, |sequence| sequence.ordinal())
        };
        ordinals
            .iter()
            .enumerate()
            .map(|(rank, &ordinal)| {
                self.db
                    .nucleotide_length(read(rank, ordinal))
                    .map_err(|error| database_error(error, self.program))
            })
            .collect()
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:844-851
    /// The taxonomy of the tabular fields (`staxid`, `staxids`;
    /// `report::tabular::TabularTaxonomy::of_deflines`) of the reported sequences `ordinals`, by
    /// rank: from the definition lines of a sequence with parsed Seq-ids (`parsed[rank]`), else
    /// from its stored ones (`SeqDb::defline_set`, which keeps whether a line has a `taxid`), for
    /// the ranks that `hit_lists` name and that a report loads (`loads`); the others are left
    /// empty: NCBI reads no definition line of a subject whose load throws (its rows keep the
    /// taxonomy of the rows before) nor of one that no report reaches, and looks none of their
    /// taxids up (review 1 of line DBID pfoff-2, H1 and M1), nor of one that the scope of each
    /// report finds as a query, whose rows are the query's (`HitLoads::loaded`). A header that does not decode is
    /// refused before the report.
    pub(super) fn tabular_taxonomy(
        &self,
        ordinals: &[u32],
        parsed: &[Option<Arc<ParsedSubject>>],
        hit_lists: &[Option<BlastnHitList>],
        loads: &HitLoads,
    ) -> Result<Vec<crate::report::tabular::TabularTaxonomy>> {
        use crate::report::tabular::TabularTaxonomy;
        let mut taxonomy = vec![TabularTaxonomy::default(); ordinals.len()];
        let mut read = vec![false; ordinals.len()];
        for hsp_list in hit_lists
            .iter()
            .flatten()
            .flat_map(|hit_list| &hit_list.hsplist_array)
        {
            let Some(rank) = hsp_list.hsps.first().map(|hsp| hsp.s_idx as usize) else {
                continue;
            };
            if rank >= ordinals.len()
                || !loads.loaded(rank)
                || std::mem::replace(&mut read[rank], true)
            {
                continue;
            }
            taxonomy[rank] = match parsed.get(rank).and_then(Option::as_deref) {
                Some(subject) => TabularTaxonomy::of_deflines(subject.deflines()),
                None => {
                    let set = self
                        .db
                        .defline_set(ordinals[rank])
                        .map_err(|error| database_error(error, self.program))?;
                    TabularTaxonomy::of_deflines(&set.deflines)
                }
            };
        }
        Ok(taxonomy)
    }

    /// The names of the taxonomy database that the rows of `spec` look up for the subjects
    /// `taxonomy` (`shared::tabular_names`).
    pub(super) fn tabular_names(
        &self,
        spec: &crate::report::tabular::TabularSpec,
        taxonomy: &[crate::report::tabular::TabularTaxonomy],
    ) -> Result<Option<crate::report::tabular::TabularNames>> {
        shared::tabular_names(&self.db, &self.taxdb, spec, taxonomy, self.program)
    }

    // NCBI reference (598d8ae6): c++/src/objtools/format/sam_formatter.cpp:222-234
    /// The IUPAC letters `[from, to)` of database sequence `ordinal` (outfmt 17 with `SQ`):
    /// only the bytes of the range are read, and the sequence's length and ambiguity runs are
    /// read once per call and kept in `cache` (NCBI's `CSeqVector` also keeps them).
    pub(super) fn sam_letters(
        &self,
        cache: &SamLetterCache,
        ordinal: u32,
        from: usize,
        to: usize,
    ) -> Result<Vec<u8>> {
        let mut entries = cache.0.borrow_mut();
        let ambiguity = match entries.entry(ordinal) {
            Entry::Occupied(entry) => entry.into_mut(),
            Entry::Vacant(entry) => entry.insert(
                self.db
                    .nucleotide_ambiguity(ordinal, crate::seqdb::RebuildDna::Na8)
                    .map_err(|error| database_error(error, self.program))?,
            ),
        };
        self.db
            .loader_iupac_range_with(ordinal, from, to, ambiguity)
            .map_err(|error| database_error(error, self.program))
    }

    /// `-show_gis` for the subjects of the reports (`ParsedSubject::showing_gis`).
    pub(super) fn showing_gis(mut self, show_gis: bool) -> Self {
        self.db.set_reports_show_gis(show_gis);
        self
    }

    /// Whether the search looks its subjects' names up (`shared::TaxdbRun::set_reads_tax_names`).
    pub(super) fn reading_tax_names(mut self, reads_tax_names: bool) -> Self {
        self.taxdb
            .set_reads_tax_names(&mut self.db, reads_tax_names);
        self
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:3205-3222
    // NCBI reference (598d8ae6): c++/src/app/blast/blastn_app.cpp:96-173
    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbimpl.cpp:339-344,699-707
    /// Configures multithreaded DB-split scan stop and records the requested thread count (capped
    /// at the host CPU count as in NCBI's `CMTArgs::x_ExtractAlgorithmOptions`).
    pub(super) fn with_mt_mode(
        mut self,
        num_threads: usize,
        mt_mode: Option<u8>,
        word_size: usize,
        query_file: Option<&std::path::Path>,
    ) -> Self {
        self.mt_threads = shared::ncbi_effective_threads(num_threads);
        let (max_db, min_q) = if word_size < 10 {
            (150_000_000, 1_500_000)
        } else {
            (6_000_000_000, 10_000_000)
        };
        let stop = shared::ncbi_mt_splits_db(
            num_threads,
            mt_mode,
            self.db.total_length(),
            query_file,
            max_db,
            min_q,
        );
        self.db.set_mt_stop_at_negative(stop);
        self
    }

    /// Whether NCBI's formatter keeps its scope across query batches (`SeqDb::set_formatter_keeps_scope`: BLAST XML, outfmt 5).
    pub(super) fn keeping_scope(mut self, keeps: bool, record_keeps: Option<bool>) -> Self {
        self.db.set_formatter_keeps_scope(keeps);
        self.taxdb.set_record_keeps_scope([record_keeps]);
        self.taxdb.set_single_round_scope(true);
        self
    }

    /// Mirrors `CBlastFormat::ResetScopeHistory` at the end of a query batch
    /// (`shared::TaxdbRun::reset_scope`).
    pub(super) fn reset_scope(&self) {
        self.taxdb.reset_scope();
    }

    /// `model`, the reads of one query batch, in the state of the run alone of another answer's
    /// formats (`shared::TaxdbRun::as_answer_run`), whose lookups `reset_scope` resets too.
    pub(super) fn as_answer_run<T>(&self, answer: usize, model: impl FnOnce() -> T) -> T {
        self.taxdb.as_answer_run(&self.db, answer, model)
    }

    // NCBI reference (598d8ae6): c++/src/app/blast/blastn_app.cpp:191-197
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/seqsrc_seqdb.cpp:182-187
    /// Opens the database of `-db name` (`algorithm::common::database::open_database`) with the
    /// command line's errors. The total length is NCBI's `Int8`, which the engine holds as such
    /// (`SubjectMetadata::db_len_total`) on every target. The tests' opening: a search opens its
    /// database with its list (`open_restricted`), BLASTN's mixer for its first size
    /// (`shared::open_for_total`). The formatter's opening of each name and its reads are made too
    /// (`open_at_formatter`, `read_at_formatter`), as a search makes them before it searches.
    #[cfg(any(test, losat_fuzz))]
    pub(super) fn open(name: impl AsRef<[u8]>, settings: &ApplicationSettings) -> Result<Self> {
        let database = Self::open_restricted(
            name.as_ref(),
            settings,
            None,
            None,
            &mut crate::report::archive::RunDiagnostics::new(&mut std::io::sink(), None),
            crate::blastinput::app::Program::Blastn,
            None,
        )?;
        database.open_at_formatter(None, "blastn", None, None, &mut std::io::sink())?;
        database.read_at_formatter()?;
        Ok(database)
    }

    /// `open` with the database restricted to the taxid or seqid list `list` of the command
    /// line (`shared::restrict_database`, whose warnings go to `diagnostics`), and the id of the
    /// database mask `mask` checked as NCBI checks it there (`DbMaskOption::validate_at_open`),
    /// for the running application `app` (`BlastnArgs::app`: NCBI's lower-case name is the prefix
    /// of the run's posts and the upper-case one LOSAT's refusals', neither BLASTN's where the run
    /// is another program's strategy). `opened` is the database's opening before the search
    /// (`shared::open_for_total`), which it takes in place of its own, its error too: one opening
    /// per search (`shared::open_database_or`). No header is read: the search reads the first
    /// headers where NCBI makes its formatter (`read_at_formatter`).
    pub(super) fn open_restricted(
        name: impl AsRef<[u8]>,
        settings: &ApplicationSettings,
        list: Option<&crate::seqdb::DbList>,
        mask: Option<&DbMaskOption>,
        diagnostics: &mut crate::report::archive::RunDiagnostics<'_>,
        app: crate::blastinput::app::Program,
        opened: Option<OpenedDatabase>,
    ) -> Result<Self> {
        let name = name.as_ref();
        let db = shared::open_restricted(
            &shared::SearchOpening {
                name,
                seqtype: Self::SEQTYPE,
                settings,
                list,
                mask,
                profiles: crate::seqdb::SearchProfiles::None,
                program: app.name(),
                app: app.ncbi_name(),
            },
            opened,
            diagnostics,
        )?;
        Ok(Self {
            db,
            name: name.to_vec(),
            taxdb: shared::TaxdbRun::running(app.ncbi_name()),
            written_batch: Default::default(),
            formatter_reads: shared::FormatterReads::of(settings),
            program: app.name(),
            mt_threads: 1,
            overruns: Default::default(),
        })
    }

    /// The database of the search in `held` (line LIB-SESSION `Held`, [`HeldDatabase::open`]): the
    /// one opened by an earlier search of the call, as a fresh opening, else `open_restricted`
    /// (of the opening made before the search, for the mixer's size or a check, where there is
    /// one), kept in `held` for the later searches. `stream` and `archive` take the opening's
    /// writes; `first_query_ordinal` is the run's place of the search's first query.
    #[allow(clippy::too_many_arguments)]
    pub(super) fn open_held(
        held: &mut HeldBlastn,
        name: &[u8],
        first_query_ordinal: usize,
        settings: &ApplicationSettings,
        list: Option<&crate::seqdb::DbList>,
        mask: Option<&DbMaskOption>,
        stream: &mut dyn std::io::Write,
        archive: Option<&crate::report::archive::ArchiveHandle>,
        app: crate::blastinput::app::Program,
    ) -> Result<Self> {
        held.open(
            name,
            first_query_ordinal,
            stream,
            archive,
            |diagnostics, opened| {
                Self::open_restricted(name, settings, list, mask, diagnostics, app, opened)
            },
        )
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_dbindex.cpp:643-651
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_dbindex.cpp:664-668
    /// The volumes that NCBI's loader of a new-style MegaBLAST index finds for the `-db` value
    /// `indexname` (`EnumerateDbVolumes`: `FindVolumePaths` of `vols` with `true`, on the database opened
    /// again by that name, as given, on the search path of this one), each with its number of
    /// sequences (`GetNumOIDs` of the `CSeqDB` of the volume, the volume's in this database). Where that
    /// name does not open (a `-db` value with white space other than spaces at its ends, which
    /// the search trims and the loader keeps), the database reader's exception, or `None` where
    /// LOSAT does not know its place or the name opens other volumes than this database's.
    pub(super) fn index_volumes(
        &self,
        indexname: &[u8],
    ) -> Result<Vec<(Vec<u8>, u32)>, Option<NcbiException>> {
        let path = self.db.search_path().ok_or(None)?;
        let (paths, _) =
            crate::seqdb::SeqDb::volume_and_alias_paths(indexname, SeqType::Nucleotide, path)
                .map_err(|error| {
                    if let Some(exception) = error.ncbi_exception() {
                        return Some(exception.clone());
                    }
                    let text = error.ncbi_message()?;
                    let site = error.throw_site()?;
                    Some(NcbiException::new(site, text))
                })?;
        paths
            .into_iter()
            .map(|vol_name| {
                let volume = self
                    .db
                    .volumes()
                    .iter()
                    .find(|volume| {
                        volume.base() == &*crate::utils::os_bytes::path_of_bytes(&vol_name)
                    })
                    .ok_or(None)?;
                Ok((vol_name, volume.num_oids()))
            })
            .collect()
    }

    /// The number of OIDs of the database's volumes ([`SeqDb::num_oids`]).
    pub(super) fn num_oids(&self) -> u32 {
        self.db.num_oids()
    }

    // No NCBI counterpart: `CIndexedDb_Old` never compares its index with the database
    // (PD-LOSAT-NCBI-DEFECTS #2679).
    /// The volumes of the database `name`, in that database's order, each with its number of
    /// sequences and its first OID in this database (`None` for a volume that is not in this one);
    /// `None` where `name` opens no database, or one of which this database holds no volume. A volume
    /// that is not in this one and whose index file does not open counts as one that never ends.
    pub(super) fn volumes_of_name(&self, name: &[u8]) -> Option<Vec<super::mb_index::Run>> {
        use super::mb_index::Run;
        let path = self.db.search_path()?;
        let (paths, _) =
            crate::seqdb::SeqDb::volume_and_alias_paths(name, SeqType::Nucleotide, path).ok()?;
        let held: Vec<_> = paths
            .iter()
            .map(|vol_name| {
                let vol_name = crate::utils::os_bytes::path_of_bytes(vol_name);
                let mut volumes = self.db.volumes().iter().zip(self.db.volume_ranges());
                volumes.find(|(volume, _)| volume.base() == &*vol_name)
            })
            .collect();
        if held.iter().all(Option::is_none) {
            return None;
        }
        let runs = held.into_iter().zip(&paths).map(|(held, vol_name)| {
            if let Some((_, oids)) = held {
                return Run {
                    start: Some(oids.first()),
                    len: oids.len(),
                };
            }
            let vol_name = crate::utils::os_bytes::path_of_bytes(vol_name);
            let volume = crate::seqdb::Volume::open(&vol_name, SeqType::Nucleotide);
            Run {
                start: None,
                len: volume.map_or(u32::MAX, |volume| volume.num_oids()),
            }
        });
        Some(runs.collect())
    }

    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbcommon.cpp:453-462
    /// `SeqDB_ResolveDbPath` of `file` on this database's search path: the path of the first
    /// directory that holds the regular file `file` (an absolute `file` as it is), `None` for
    /// NCBI's empty string. The path is the bytes of NCBI's `std::string`.
    pub(super) fn resolve_db_path(&self, file: &[u8]) -> Option<Vec<u8>> {
        match self.db.search_path() {
            Some(search) => search.resolve_file(file),
            None => Some(file.to_vec())
                .filter(|_| crate::utils::os_bytes::path_of_bytes(file).is_file()),
        }
    }

    /// The reads of the database where NCBI makes its formatter (`shared::FormatterReads::read`:
    /// the check of its Seq-ids; a database with parsed Seq-ids is read, line DBID ID2b): once,
    /// right after the search's check of the XInclude formats.
    pub(super) fn read_at_formatter(&self) -> Result<()> {
        self.formatter_reads.read(&self.db, self.program)
    }

    /// Whether NCBI's prefetch of a batch can fail at a subject (a database with parsed
    /// Seq-ids, `batch_prefetch`), as read at the formatter (`read_at_formatter`).
    pub(super) fn parsed_seqids(&self) -> bool {
        self.formatter_reads.parsed_seqids()
    }

    /// Whether a batch's prefetch can stop at a lookup that fails on a file with NCBI's exception
    /// (`shared::TaxdbRun::prefetch_can_stop`, decided once for the run): a database with parsed
    /// Seq-ids whose lookups can fail so. The gate of the outfmt 5 scope of the batches before
    /// (BLASTX's: `blastx::native::BatchScopes`).
    pub(super) fn prefetch_can_stop(&self) -> bool {
        self.parsed_seqids() && self.taxdb.prefetch_can_stop(&self.db)
    }

    /// The Blast-def-line taxid of each reported sequence by rank (`ordinals`: the ordinal id of
    /// each rank, `ReportedSubjects::ordinals`; `parsed`: the sequences with parsed Seq-ids,
    /// `ReportedSubjects::parsed`) and what the taxonomy database says about it, for the XML2
    /// and JSON formats (`algorithm::common::database::read_reported_taxonomy`); the sequences
    /// of `hit_lists` with HSPs are the reported ones, of which those that the reports load
    /// (`loads`, `ReportedSubjects::loads`: the reads of a subject whose `Hit` throws, and of one
    /// shown only after it, are never made; review 1 of line DBID pfoff-1, H1). The texts of the
    /// loads are the batches' prefetches' or reads' (`QueryFetches`), modelled before this call.
    #[allow(clippy::type_complexity)]
    pub(super) fn read_taxids(
        &self,
        ordinals: &[u32],
        parsed: &[Option<Arc<ParsedSubject>>],
        hit_lists: &[Option<BlastnHitList>],
        loads: &HitLoads,
    ) -> Result<(
        Vec<i32>,
        Vec<crate::report::blast_xml::HitTaxonomy>,
        Vec<Vec<crate::report::blast_xml::HitTaxonomy>>,
        shared::TaxdbNotes,
    )> {
        let reported: std::collections::BTreeSet<usize> = hit_lists
            .iter()
            .flatten()
            .flat_map(|hit_list| &hit_list.hsplist_array)
            .filter_map(|hsp_list| hsp_list.hsps.first())
            .map(|hsp| hsp.s_idx as usize)
            .filter(|&rank| loads.loaded(rank))
            .collect();
        shared::read_reported_taxonomy(
            &self.db,
            &self.taxdb,
            ordinals,
            &reported,
            parsed,
            (self.program, true),
        )
    }

    /// Whether `taxdb.bti` is on the search path, asked once for the run
    /// (`shared::TaxdbRun::found`): the batches' prefetch reads the taxonomy database only then
    /// (`prefetch_messages`).
    pub(super) fn taxdb_found(&self) -> bool {
        self.taxdb.found(&self.db)
    }

    /// NCBI's messages about the taxonomy database when the query batch whose final hit lists
    /// are `hit_lists` (after their HSPs of score 0 were dropped, still naming the sequences by
    /// ordinal id) prefetches the subjects it reports (`shared::prefetch_messages`): the
    /// sequences with HSPs in them that the reports load (`loads`, by ordinal id), the ones
    /// `read_taxids` reads, with the definition lines of those with parsed Seq-ids from `titles`
    /// (`read_titles`). Empty, and nothing read, without `taxdb.bti` on the search path. A
    /// taxonomy database that LOSAT cannot read as NCBI does, and a header whose taxid does not
    /// decode, are refused.
    pub(super) fn prefetch_messages(
        &self,
        titles: &DatabaseTitles,
        hit_lists: &[Option<BlastnHitList>],
        loads: &HitLoads,
    ) -> Result<Vec<u8>> {
        let subjects = hit_lists
            .iter()
            .flatten()
            .flat_map(|hit_list| {
                let count = hit_list.hsplist_count.min(hit_list.hsplist_array.len());
                &hit_list.hsplist_array[..count]
            })
            .filter(|hsp_list| !hsp_list.hsps.is_empty())
            // A subject that the batch's scope finds as a query loads nothing
            // (`HitLoads::found_in` the reports of `hit_lists`).
            .filter(|hsp_list| {
                let oid = hsp_list.oid as usize;
                loads.reached(oid) && !loads.found_in(0..hit_lists.len(), oid)
            })
            .map(|hsp_list| {
                let parsed = match titles.get(&hsp_list.oid) {
                    Some(ReportedHeader::Parsed(subject)) => Some(&**subject),
                    _ => None,
                };
                (hsp_list.oid, parsed)
            });
        shared::prefetch_messages(&self.db, &self.taxdb, subjects, self.program)
    }

    /// [`Self::prefetch_messages`] by subject (`shared::subject_read_texts`; `loads`: as there): the text of the
    /// first read of each subject that writes one, with its ordinal id, where a query's report
    /// reads its subjects one by one: in the order of the hit lists, or, for the pairwise report
    /// (`pairwise`: how it reads them), those that it shows in the order that it reads them
    /// (`pairwise_read_order`, `PairwiseReads::subjects`).
    #[allow(clippy::too_many_arguments)]
    pub(super) fn subject_read_texts(
        &self,
        titles: &DatabaseTitles,
        hit_lists: &[Option<BlastnHitList>],
        rows: shared::RowLookups,
        pairwise: Option<crate::report::pairwise::PairwiseReading>,
        placements: &crate::blastinput::seq_range::Placements,
        first_query: usize,
        ungapped: bool,
        loads: &HitLoads,
        joins_copies: bool,
    ) -> Result<crate::report::query_warnings::QueryReads> {
        let parsed = |oid: u32| match titles.get(&oid) {
            Some(ReportedHeader::Parsed(subject)) => Some(&**subject),
            _ => None,
        };
        let ordinals: Vec<u32> = match pairwise {
            Some(reading) => pairwise_read_order(
                hit_lists,
                |query| placements.offset(first_query + query),
                ungapped,
                reading,
                |oid| titled_parsed(titles, oid as usize),
            )
            .subjects()
            .into_iter()
            .filter(|&oid| loads.reached(oid))
            .map(|oid| oid as u32)
            .collect(),
            None => shared::one_by_one_query_reads(
                hit_lists
                    .iter()
                    .flat_map(shown_lists)
                    .filter(|hsp_list| !hsp_list.hsps.is_empty())
                    .map(|hsp_list| hsp_list.oid as usize),
                |oid| titled_parsed(titles, oid),
                loads.merged(),
                joins_copies,
                false,
            )
            .into_iter()
            .map(|oid| oid as u32)
            .collect(),
        };
        let subjects = ordinals.into_iter().map(|oid| (oid, oid, parsed(oid)));
        // The reports of `loads` are those of `hit_lists` (`report_loads`: one).
        let found = |oid: u32| loads.found_in(0..hit_lists.len(), oid as usize);
        shared::subject_read_texts(
            &self.db,
            &self.taxdb,
            subjects,
            (rows, &found),
            self.program,
        )
    }

    // NCBI reference (598d8ae6): c++/src/objects/seqalign/Seq_align.cpp:307-308
    // A gapped search makes a Seq-align of each HSP; an ungapped one makes one Seq-align of a
    // subject's HSPs, a Dense-diag each (`shared::subject_seq_aligns`), whose strand is its
    // first one's: the subject's first HSP (probe of line DBID pfwarn, `R/pfwarn` W4). BLASTN's
    // Seq-aligns are on the subject's plus strand.
    /// NCBI's prefetch of the query batch whose final hit lists are `hit_lists` on standard error
    /// (`shared::batch_prefetch`): the taxonomy texts of [`BlastnDatabase::prefetch_messages`],
    /// then the warning where the prefetch fails, at a subject whose lookup fails or one without
    /// a Bioseq that a Seq-align on the query's minus strand flips (`gapped`: each HSP is a
    /// Seq-align, else a subject's first HSP decides).
    /// `before`: the batches of the call before it that the loop still holds (none where it wrote
    /// and dropped them, LOSAT_X_RPTSTREAM, which records each batch instead: `note_written`), as
    /// NCBI's data loader loaded them (`LoadedBefore`), read only where the batch stops; the outfmt
    /// 5 reports before the batch are the queries' (`shared::PrefetchQueries::after_xml_reports`).
    /// What the prefetch gives for each Seq-align id is the run's one walk's (`run`,
    /// `RunLoads::prefetched`).
    pub(super) fn batch_prefetch(
        &self,
        (titles, run): (&DatabaseTitles, &crate::report::db_subject::RunLoads),
        before: LoadedBefore<'_>,
        hit_lists: &[Option<BlastnHitList>],
        gapped: bool,
        queries: &shared::PrefetchQueries<'_>,
    ) -> Result<crate::report::diag_log::Posts> {
        let subjects: Vec<shared::PrefetchSubject<'_>> =
            Self::prefetch_subjects(titles, hit_lists, gapped, SubjectFetch::Every).collect();
        let loads = shared::walk_prefetch(&self.taxdb, run, &subjects, queries);
        shared::batch_prefetch(
            &self.db,
            &self.taxdb,
            Self::loaded_subjects(titles, before, gapped, queries.found()),
            loads,
            self.program,
            queries,
        )
    }

    /// Sets the batch whose reports the loop writes next ([`WrittenBatch`]; LOSAT_X_RPTSTREAM, which
    /// writes each batch's reports and drops its lists before the next batch, so that
    /// `batch_prefetch`'s `before` no longer holds them): the run's record before it, from which
    /// the walk of its loads starts (`reported_subjects`), and the batch to note after that walk
    /// (`note_written`). `start`: the batch's first query in the call, its number in the record
    /// (`shared::TaxdbRun::note_loaded`, as `reported_subjects` and `QueryFetches::batch` number
    /// the batches); `rows`: the rows of its first format that read the subjects. `cuts`:
    /// `(xml_first, count, cut)`, where outfmt 5 is the first format (`xml_first`) the batch's
    /// `count` reports that NCBI's XML stream cuts before their hits (`cut(query)`, by query of
    /// the batch), which load nothing (`shared::XmlCuts`); they are kept for the note, which
    /// follows the walk, as BLASTX's batches are recorded
    /// (`blastx::database::ReportedSubjects::note_loaded`).
    pub(super) fn before_batch(
        &self,
        start: usize,
        rows: SubjectFetch,
        cuts: (bool, usize, &dyn Fn(usize) -> bool),
    ) {
        if self.parsed_seqids() {
            let (xml_first, count, cut) = cuts;
            *self.written_batch.lock().expect("the written batch") = WrittenBatch {
                before: self
                    .taxdb
                    .loads_before(crate::report::db_subject::FormatAnswers::FIRST, Some(start)),
                note: Some((start, rows)),
                cuts: xml_first.then(|| (0..count).map(cut).collect()),
            };
        }
    }

    /// The run's record of the sequences that NCBI's BLAST database data loader loaded for the
    /// batch that `before_batch` set (`shared::TaxdbRun::note_loaded`; `loaded_subjects` of its
    /// final hit lists `hit_lists` alone), for a later batch's stop, after the walk of the batch's
    /// loads (`reported_subjects`' `hit_loads`: its prefetch's pass, then its reports' loads,
    /// where it is off or fails), with the walk's loads that NCBI's places answered with another
    /// sequence than the lookup's (`held`, `HitLoads::held_loads`), which the record takes instead
    /// of those subjects' own (review 2 of line DBID hr2b, M-2, finding A), and whose `m_Ids`
    /// (`walk`, dropped here: no report reads it) tells which of the batch's sequences registered
    /// a handle last (`WalkIds`; line DBID ord-hold): one note for a batch whose prefetch
    /// is on and one whose reports load one by one. Nothing where no batch is set (the loop's
    /// single call without the stream, the epilogs). Where outfmt 5 is the first format, the
    /// batch's reports that NCBI's XML stream cuts before their hits load nothing
    /// (`before_batch`'s `cuts`, `shared::XmlCuts`). `seen`: the query Bioseqs that the scopes
    /// find for the reported subjects, in the numbering of `hit_lists` (a found subject was not
    /// loaded).
    fn note_written(
        &self,
        titles: &DatabaseTitles,
        hit_lists: &[Option<BlastnHitList>],
        (held, walk): (
            &[&crate::report::db_subject::HeldLoad],
            Option<crate::report::db_subject::WalkIds>,
        ),
        (gapped, format, seen): (
            bool,
            shared::PrefetchFormat,
            crate::report::query_bioseq::FoundFrom<'_>,
        ),
    ) {
        let (note, cuts) = {
            let mut written = self.written_batch.lock().expect("the written batch");
            (written.note.take(), written.cuts.take())
        };
        let Some((start, rows)) = note else {
            return;
        };
        let cut = |query: usize| {
            cuts.as_ref()
                .is_some_and(|cuts| cuts.get(query).copied().unwrap_or(false))
        };
        let cuts = shared::XmlCuts::of(cuts.is_some(), &cut);
        let batch = [0..hit_lists.len()];
        self.taxdb.note_loaded_with(
            crate::report::db_subject::FormatAnswers::FIRST,
            start,
            || {
                Self::loaded_subjects(
                    titles,
                    LoadedBefore {
                        hits: hit_lists,
                        spans: &batch,
                        format,
                        limit: shared::prefetch_seqs_limit(),
                        rows,
                        cuts,
                    },
                    gapped,
                    seen,
                )
                .map(|(_, subject)| subject)
            },
            (held, walk),
        );
    }

    /// The sequences that NCBI's BLAST database data loader loaded for the batches `before`, each
    /// with its batch's number (`shared::LoadedBefore::subjects`: the subjects of each batch's
    /// Seq-aligns where its prefetch is on, else those that the rows of the reports NCBI writes
    /// read, `shared::BatchLoads::reported_rows`; review 3 of line DBID loadord, H2; review 6, H2),
    /// leaving out any sequence that its batch's scope finds as a query (`seen`, in the numbering
    /// of `before`'s hits, `FoundFrom::in_batch`: step 0 of line RG item X7-2a-2).
    fn loaded_subjects<'s>(
        titles: &'s DatabaseTitles,
        before: LoadedBefore<'s>,
        gapped: bool,
        seen: crate::report::query_bioseq::FoundFrom<'s>,
    ) -> impl Iterator<Item = (usize, shared::PrefetchSubject<'s>)> + 's {
        before.subjects(
            |hit_lists, span| hit_lists.get(span),
            move |_, hit_lists| seq_aligns_of(hit_lists, gapped),
            // BLASTN's prefetched set is its reported set.
            move |span, hit_lists, loads| {
                let finds = seen.in_batch(span);
                Self::prefetch_subjects(titles, hit_lists, gapped, loads.reported_rows())
                    .filter(move |subject| !finds(subject.ordinal))
            },
        )
    }

    /// The sequences that the prefetch of the query batch whose final hit lists are `hit_lists`
    /// reads (`batch_prefetch`), or, as its reports read them where the prefetch is off, those
    /// whose rows read them (`rows`, by each HSP's `num_ident`; BLASTN's formatter does not fetch
    /// for the identities, so its rows read every subject or none).
    fn prefetch_subjects<'s>(
        titles: &'s DatabaseTitles,
        hit_lists: &'s [Option<BlastnHitList>],
        gapped: bool,
        rows: SubjectFetch,
    ) -> impl Iterator<Item = shared::PrefetchSubject<'s>> + 's {
        hit_lists
            .iter()
            .flatten()
            .flat_map(|hit_list| {
                let count = hit_list.hsplist_count.min(hit_list.hsplist_array.len());
                &hit_list.hsplist_array[..count]
            })
            .filter(move |hsp_list| hsp_list.hsps.iter().any(|hsp| rows.reads(hsp.num_ident)))
            .map(move |hsp_list| {
                let parsed = match titles.get(&hsp_list.oid) {
                    Some(ReportedHeader::Parsed(subject)) => Some(&**subject),
                    _ => None,
                };
                let flipped = if gapped {
                    hsp_list.hsps.iter().any(|hsp| hsp.query_frame < 0)
                } else {
                    hsp_list.hsps[0].query_frame < 0
                };
                shared::PrefetchSubject {
                    ordinal: hsp_list.oid,
                    parsed,
                    flipped,
                    load: None,
                }
            })
    }

    /// The `-db` value as NCBI keeps it (outfmt 7's `# Database:` line).
    pub(super) fn name(&self) -> &[u8] {
        &self.name
    }

    /// Whether a list kept no sequence of the database (`SeqDb::filtered_empty`).
    pub(super) fn filtered_empty(&self) -> bool {
        self.db.filtered_empty()
    }

    /// Whether the first query batch with a valid context fails with NCBI's `Database memory map
    /// file error` (`SeqDb::first_oid_read_fails`: no OID, and statistics that read OID 0).
    pub(super) fn first_oid_read_fails(&self) -> bool {
        self.db.first_oid_read_fails()
    }

    /// The error of the preliminary search's first read of the sequences after a batch's set-up
    /// checks, where a sequence file cannot be opened (`shared::sequence_file_read_error`).
    pub(super) fn sequence_file_read_error(&self) -> Option<anyhow::Error> {
        shared::sequence_file_read_error(&self.db, self.program)
    }

    /// `BlastSeqSrcGetAvgSeqLen` (`SeqDb::average_length`).
    pub(super) fn average_length(&self) -> i32 {
        self.db.average_length()
    }

    /// The numbers the statistics read, with NCBI's types (`SeqDb::statistics`), as read at the
    /// formatter (`read_at_formatter`).
    pub(super) fn statistics(&self) -> crate::seqdb::DbStatistics {
        self.formatter_reads.statistics()
    }

    /// The taxids of the search's list (`SeqDb::list_taxids`).
    pub(super) fn list_taxids(&self) -> &[i32] {
        self.db.list_taxids()
    }

    /// The GIs of the search's list (`SeqDb::list_gis`).
    pub(super) fn list_gis(&self) -> &[i64] {
        self.db.list_gis()
    }

    /// The number of sequences the search reads: the included ones (`SeqDb::num_seqs`), which
    /// the schedules count; the statistics' number (`metadata`) can be another.
    pub(super) fn num_subjects(&self) -> usize {
        self.db.num_seqs() as usize
    }

    /// Whether NCBI's traceback sorts the results by e-value at its end
    /// (`DbStatistics::sorts_results`).
    pub(super) fn sorts_results(&self) -> bool {
        self.statistics().sorts_results()
    }

    /// The number of sequences and the total length that the statistics read
    /// (`SeqDb::statistics`): the real numbers, also with `-dbsize`; as read at the formatter
    /// (`statistics`), their one owner.
    pub(super) fn metadata(&self) -> SubjectMetadata {
        // BLASTN has no Gumbel block: the setup of a batch with a valid context divides by the
        // statistics' number of sequences, a count of 0 LOSAT's refusal there
        // (`context_statistics`, `shared::check_setup_count`).
        // The setup's total is not negative (`DbStatistics::setup_total`).
        let statistics = self.statistics();
        SubjectMetadata {
            db_len_total: statistics.setup_total,
            db_num_seqs: statistics.setup_count,
        }
    }

    /// What the `Database:` lines of the pairwise report show
    /// (`algorithm::common::database::pairwise_database`).
    pub(super) fn pairwise_database(&self) -> PairwiseDatabase {
        shared::pairwise_database(&self.db)
    }

    /// `pairwise_database` of a search masked with `mask` (`None`: not masked): each name's
    /// algorithm, which the `Masked using:` lines show (`shared::pairwise_database_masked`).
    pub(super) fn pairwise_database_masked(&self, mask: Option<&ResolvedMask>) -> PairwiseDatabase {
        shared::pairwise_database_masked(&self.db, mask.map(|mask| mask.shown.as_slice()))
    }

    /// The formatter's opening of each name of the database, with the database masking `option`
    /// (`shared::open_names_at_formatter`; line D35-E1 step 3b): its warnings and lines go to
    /// `diagnostics` (as messages of the archive `archive`), and the masking's program options to
    /// `archive` and `strategy`. Every search of the database makes it, masked or not, before it
    /// asks for the names' records (`pairwise_database`).
    pub(super) fn open_at_formatter(
        &self,
        option: Option<&crate::blastinput::db_mask::DbMaskOption>,
        app: &str,
        archive: Option<&crate::report::archive::ArchiveHandle>,
        strategy: Option<&crate::report::archive::strategy::StrategyExport>,
        diagnostics: &mut dyn std::io::Write,
    ) -> Result<Option<crate::blastinput::db_mask::ResolvedMask>> {
        shared::open_names_at_formatter(
            &self.db,
            &self.name,
            option,
            self.program,
            app,
            archive,
            strategy,
            diagnostics,
        )
    }

    /// LOSAT's refusals of the search masked with `mask` (`ResolvedMask::check_losat_limits`),
    /// whose scan is `scan`. The soft ranges of the sequences that the MegaBLAST index `index`
    /// covers are not scanned (`LoadedIndex::covers`).
    pub(super) fn check_mask_limits(
        &self,
        mask: &ResolvedMask,
        scan: crate::blastinput::db_mask::HardScan,
        index: Option<&crate::dbindex::search::LoadedIndex>,
    ) -> Result<()> {
        mask.check_losat_limits_where(&self.db, self.program, scan, &|oid| {
            index.is_none_or(|index| !index.covers(oid))
        })
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_util.c:197-218 and
    // c++/include/objtools/blast/seqdb_reader/seqdb.hpp:286-306 (cited at
    // `core::subject_split::complement_masks`): the complement of the masks in the order they
    // are stored, nothing sorted or merged (decision D3 of M4a-2).
    /// The ranges (`seq_ranges`) of database sequence `ordinal` of length `length`, read in the
    /// block `block` of the preliminary stage (`block_subject`), in a search with `-db_soft_mask`
    /// or `-db_hard_mask` (the algorithm `algo_id`): the complement of its masks, which `masks`
    /// reads with the masks of the whole block (`SeqDb::read_mask_block`, once for all its
    /// sequences), into `ranges`, which it replaces. They are the subject's soft ranges (`kind`
    /// soft) or, with `-db_hard_mask`, its hard ranges (blast_engine.c:165-176). The soft ranges
    /// are clamped to the letters of the sequence's packed bytes
    /// (`core::subject_split::clip_to_packed`): a range that NCBI scans ends there (the search of
    /// a sequence whose scan reads past them is refused before it starts,
    /// `blastinput::db_mask::first_past_scan`) and finds no other match before the sequence
    /// (`core::subject_split::ScanReach::Before`), so the clamp changes no hit, and the scan's
    /// sums of the ends cannot wrap.
    #[allow(clippy::too_many_arguments)]
    pub(super) fn seq_ranges_into(
        &self,
        block: BlockRange,
        ordinal: u32,
        algo_id: i32,
        kind: crate::blastinput::db_mask::MaskKind,
        length: usize,
        masks: &mut MaskBlock,
        ranges: &mut Vec<(i32, i32)>,
    ) -> Result<()> {
        let stored =
            self.stored_masks(block, ordinal, algo_id, masks, shared::search_read_error_of)?;
        crate::core::subject_split::complement_masks(stored, length, ranges);
        if kind == crate::blastinput::db_mask::MaskKind::Soft {
            for range in ranges.iter_mut() {
                *range = crate::core::subject_split::clip_to_packed(*range, length);
            }
        }
        Ok(())
    }

    /// The stored masks of the database sequences `ordinals` for the algorithm `algo_id`, read
    /// in blocks of at most `MASK_BLOCK_SEQS` sequences (`stored_masks`), each sequence's given to
    /// `each` with its ordinal id: the masked letters of a MegaBLAST index volume's search with
    /// `-db_hard_mask` (`mb_index_seeds::IndexSeeds::volume_masks`). A sequence whose masks do not
    /// read is left out; its own search reads them again and reports the error.
    pub(super) fn masks_of(
        &self,
        ordinals: std::ops::Range<u32>,
        algo_id: i32,
        mut each: impl FnMut(u32, &[(u32, u32)]),
    ) {
        let mut masks = MaskBlock::default();
        let mut ordinal = ordinals.start;
        while ordinal < ordinals.end {
            let end = ordinals.end.min(ordinal.saturating_add(MASK_BLOCK_SEQS));
            let Some(block) = self.db.x_block_range(ordinal, end) else {
                break;
            };
            if block.is_empty() {
                break;
            }
            for at in ordinal..ordinal + block.len() {
                if let Ok(stored) =
                    self.stored_masks(block, at, algo_id, &mut masks, shared::search_read_error_of)
                {
                    each(at, stored);
                }
            }
            ordinal += block.len();
        }
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/api/seqinfosrc_seqdb.cpp:121-133
    /// The stored masks of database sequence `ordinal` for the algorithm `algo_id`, in the order
    /// they are stored (`[start, end)`), which the reports of a masked search show in lowercase
    /// where they meet an HSP (read by `db_mask_search::DbRowMasks`, which wraps
    /// `shown_db_subject_masks`); `masks` is the reports' block buffer.
    pub(super) fn display_masks(
        &self,
        ordinal: u32,
        algo_id: i32,
        masks: &mut MaskBlock,
    ) -> Result<Vec<(u32, u32)>> {
        let Some(block) = self.db.x_block_range(ordinal, ordinal.saturating_add(1)) else {
            anyhow::bail!(
                "LOSAT internal error: the reported sequence {ordinal} is not in the database"
            );
        };
        Ok(self
            .stored_masks(block, ordinal, algo_id, masks, shared::database_error_of)?
            .to_vec())
    }

    /// The stored masks of database sequence `ordinal` for the algorithm `algo_id`, read alone
    /// (a block of one sequence in `masks`), with the reader's errors as `error` reports them
    /// (`stored_masks`): those of the letters of the traceback's fetch in a hard-masked search, and
    /// those of the sequence at which the check before the search stopped (`read_db_seq_ranges`).
    pub(super) fn sequence_masks<'m>(
        &self,
        ordinal: u32,
        algo_id: i32,
        masks: &'m mut MaskBlock,
        error: fn(&SeqDbError, &str) -> anyhow::Error,
    ) -> Result<&'m [(u32, u32)]> {
        let Some(block) = self.db.x_block_range(ordinal, ordinal.saturating_add(1)) else {
            anyhow::bail!("LOSAT internal error: sequence {ordinal} is not in the database");
        };
        self.stored_masks(block, ordinal, algo_id, masks, error)
    }

    /// The stored masks of database sequence `ordinal` of the block `block` for the algorithm
    /// `algo_id` (`SeqDb::read_mask_block`, `MaskBlock::ranges`), with the reader's errors as
    /// `error` reports them: the preliminary search's (`shared::search_read_error_of`, as its
    /// reads of the sequences: NCBI reads the masks in the search's `GetSequence`), the reports'
    /// (`shared::database_error_of`). A volume without the algorithm is a refusal that the search
    /// made before it started (`SeqDb::check_search_masks`).
    fn stored_masks<'m>(
        &self,
        block: BlockRange,
        ordinal: u32,
        algo_id: i32,
        masks: &'m mut MaskBlock,
        error: fn(&SeqDbError, &str) -> anyhow::Error,
    ) -> Result<&'m [(u32, u32)]> {
        self.db.read_mask_block(block, algo_id, masks);
        match masks.ranges(block.first + (ordinal - block.first_ordinal)) {
            Ok(BlockMasks::Ranges(stored)) => Ok(stored),
            Ok(BlockMasks::NoMaskData) => Ok(&[]),
            Ok(BlockMasks::AlgorithmNotInVolume) => Err(anyhow::anyhow!(
                "LOSAT internal error: the volume of sequence {ordinal} has no mask algorithm {algo_id}"
            )),
            Err(read) => Err(error(read.error(), self.program)),
        }
    }
}

/// The sequences of one read of masks in `BlastnDatabase::masks_of` (its blobs are held at once).
const MASK_BLOCK_SEQS: u32 = 1 << 16;

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1518-1538
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1665-1673
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:590-606
/// BLASTNA 'B' (NCBI4na 14 mapped to BLASTNA).
const HARD_MASK_BLASTNA: u8 = 10;

/// With `-db_hard_mask`, NCBI's fetch of a sequence in BLASTNA (the traceback's, the ungapped
/// re-evaluation's) writes the mask letter NCBI4na 14 over every masked position after the
/// ambiguities, before the BLASTNA mapping: the letters are 'B' (BLASTNA 10) there (series NP,
/// M4a-2b decision H2). `masks` are the sequence's stored masks (`[start, end)`, sorted and
/// disjoint: `HardMaskShape::of_scan` (`blastinput::db_mask`) refuses the others, whose result
/// NCBI's scan of sorted masks decides); `ranges` are the decoded parts (`[from, to)`: the whole
/// sequence, or the slices of the partial decode), and only their letters are masked, as NCBI masks
/// each slice. The letter of base `at` is at `place(at)`, those of a range together.
fn mask_hard_letters(
    blastna: &mut [u8],
    masks: &[(u32, u32)],
    ranges: &[(usize, usize)],
    place: impl Fn(usize) -> usize,
) {
    for &(begin, end) in ranges {
        // The masks are sorted and disjoint, so their ends ascend: from the first that ends after
        // `begin` on.
        let first = masks.partition_point(|mask| mask.1 as usize <= begin);
        for mask in &masks[first..] {
            if mask.0 as usize >= end {
                break;
            }
            let from = (mask.0 as usize).max(begin);
            let to = (mask.1 as usize).min(end);
            if from < to {
                let at = place(from);
                blastna[at..at + (to - from)].fill(HARD_MASK_BLASTNA);
            }
        }
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1401-1405
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1805-1838
// The preliminary stage searches the stored 2-bit data as makeblastdb wrote it (its
// ambiguous bases already replaced by makeblastdb's random bases), in the layout of the
// subject set's packed letters (four bases per byte from the high bits down, the count of
// the last byte's bases in its two low bits; `encode_subject_ncbi2na_packed`).
/// Sequence `i` of `block` as the preliminary stage reads it: its length and its stored 2-bit data,
/// and the block, whose masks a search with `-db_soft_mask` reads once for all its sequences
/// (`BlastnDatabase::seq_ranges_into`) and whose data an `-ungapped` search re-evaluates a
/// sequence's HSPs on (`BlastnDatabase::with_blastna`). The block is lent, not copied: every
/// sequence of every database search carries it, and a copy of its range's 24 bytes into each
/// sequence's reference cost megablast's default path 0.3 % of its instructions (ws, SILVA,
/// ad-M4a-5).
/// A read error is returned as the reader gives it; the caller reports it (`search_read_error`,
/// in the running application's name), so that this function stays small. `inline(always)`: the search's
/// loop calls it for every sequence of every database search, and since
/// `x_db_cut::x_one_thread_error` calls it too, the compiler no longer inlines it by itself.
#[inline(always)]
fn block_subject<'a>(
    block: &'a StageBlock<'a>,
    i: usize,
) -> std::result::Result<BlastnSubjectRef<'a>, SeqDbError> {
    let (packed, length) = if block.read.is_deferred(i) {
        (SubjectPacked::Deferred(block), block.read.deferred_len()?)
    } else {
        let (packed, length) = block.read.nucleotide_packed_len(i)?;
        (SubjectPacked::InBlock(packed), length)
    };
    Ok(BlastnSubjectRef {
        length,
        packed,
        letters: None,
        blastna: None,
        store: None,
        x_fenced: None,
        x_walk_fenced: None,
        x_walk_ends: &[],
        block: Some(block),
    })
}

/// Reads the block `range` into the buffer `bytes` (`x_read_block`) and searches its sequences in
/// order with `scratch`: the results that `search` keeps go to `found` with their ordinal ids.
/// Returns whether the block stopped at a negative length and its count of initial hits; the first
/// read error ends the block.
/// The one loop over a block's sequences, for one thread, the rounds and the window
/// (`x_db_stream.rs`). `found` is a `dyn` so that the three share one instance of this function and
/// `search` has one call site, where the compiler inlines it: with an instance for each it was a
/// call per sequence in some builds (25 instructions). `found` runs only for a sequence with a
/// result.
fn search_block<T, R>(
    database: &BlastnDatabase,
    range: BlockRange,
    bytes: &mut Vec<u8>,
    scratch: &mut T,
    search: &impl Fn(&mut T, u32, BlastnSubjectRef<'_>) -> Option<R>,
    found: &mut dyn FnMut(u32, R),
) -> Result<ScanEnd> {
    let read_error = |error| search_read_error(error, database.program);
    let extensions = std::sync::atomic::AtomicU64::new(0);
    let block = x_read_block(&database.db, range, bytes, &extensions).map_err(read_error)?;
    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbimpl.cpp:339-344,699-707
    let stopped = block.stopped_at_negative();
    // EXPERIMENT (LOSAT_X_BNUNITS): scheduling only; no NCBI counterpart.
    let of_many = crate::utils::threading::XItemOfMany::here();
    of_many.set(block.len() > 1);
    for i in 0..block.len() {
        let ordinal = block.range.first_ordinal + i as u32;
        let subject = block_subject(&block, i).map_err(read_error)?;
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1425-1432
        if subject.length == 0 {
            continue;
        }
        if let Some(result) = search(scratch, ordinal, subject) {
            found(ordinal, result);
        }
    }
    let end = ScanEnd::of_block(
        range,
        block.len(),
        stopped,
        extensions.load(std::sync::atomic::Ordering::Relaxed),
    );
    x_done_kept_block(block, bytes).map_err(read_error)?;
    Ok(end)
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1407-1426
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1553-1554
/// The preliminary stage of a database search: every sequence, in the order of its
/// ordinal id, through `search` (the per-subject kernel), and what it keeps of a sequence
/// (`Some`) through `merge` in that order (NCBI's loop with one thread; `merge` puts the
/// sequence's preliminary HSPs into the preliminary hit lists).
///
/// Without `parallel`: the blocks in order, one scratch (`new_scratch` with
/// `ScratchUse::Ordinal`) for the whole database, as the one-thread loop of the `-subject` path.
///
/// With `parallel`: rounds of blocks. The blocks of a round are read and searched in
/// parallel with a scratch per worker (`map_init`, `new_scratch` with `ScratchUse::Worker`:
/// what it searched before a sequence changes from one execution to the next, so the merge
/// makes each sequence's decisions those of the one-thread loop, `diag_spec.rs`; not with two
/// hits where stored soft masks are out of order), as the
/// parallel `-subject` path searches its subjects. The round's results are merged
/// in ordinal order and its blocks dropped before the next round is read: a worker holds
/// one block at a time, so the sequence memory is bounded by the threads and the block
/// size, not by the database. A block that cannot be read does not stop the other blocks
/// of its round; the round's first error in ordinal order is returned, the error of the
/// one-thread order (the blocks are cut alike).
///
/// EXPERIMENT (LOSAT_X_BNDBCUT): with more than one thread the blocks are cut by the
/// database size and the thread count, and a failed search returns the one-thread order's
/// error (`x_db_cut.rs`, exactness argument in its header).
///
/// EXPERIMENT (LOSAT_X_BNDBSTREAM): with more than one thread there are no rounds: the
/// threads claim the blocks in ordinal order and one of them hands the results over in that
/// order while the others search the next blocks, at most a window of blocks ahead
/// (`x_db_stream.rs`, exactness argument in its header).
///
/// The sequences before the ordinal id `end` are searched (`BlockCut::end`).
///
/// Returns where a negative length stopped the scan, and the initial hits of the blocks up to there
/// (`ScanEnd`). With `parallel` the threads can have searched later blocks by then: nothing of them
/// reaches `merge` or the count, and what `search` noted elsewhere of a sequence from that ordinal
/// id on is the caller's to drop (`SubjectPasses::prelim_into`).
#[allow(clippy::too_many_arguments)]
pub(super) fn search_blocks<T, R, I, K, M>(
    database: &BlastnDatabase,
    end: u32,
    pool: &SearchPool<'_>,
    parallel: bool,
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
    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbimpl.cpp:324-373,684-710
    // A list that includes no OID leaves no block, but NCBI's multithreaded DB-split scan still
    // reads the raw OIDs of the iteration range (`SeqDb::mt_check_scan_without_blocks`).
    database
        .db
        .mt_check_scan_without_blocks()
        .map_err(|error| search_read_error(error, database.program))?;
    #[cfg(all(
        feature = "parallel",
        any(not(target_arch = "wasm32"), feature = "wasm-threads")
    ))]
    let blocks_per_thread = BLOCKS_PER_THREAD;
    #[cfg(any(
        not(feature = "parallel"),
        all(target_arch = "wasm32", not(feature = "wasm-threads"))
    ))]
    let blocks_per_thread = 1;
    // EXPERIMENT (LOSAT_X_BNDBCUT): `x_db_cut.rs`.
    #[cfg(all(
        feature = "parallel",
        any(not(target_arch = "wasm32"), feature = "wasm-threads")
    ))]
    if x_db_cut::x_bn_db_cut() {
        return x_db_cut::x_search_blocks_cut(
            database,
            end,
            pool,
            parallel,
            blocks_per_thread,
            new_scratch,
            search,
            merge,
        );
    }
    search_blocks_of(
        database,
        pool,
        parallel,
        BlockCut {
            bytes: BLOCK_BYTES,
            end,
        },
        blocks_per_thread,
        new_scratch,
        search,
        merge,
    )
}

/// No NCBI counterpart (where LOSAT keeps a result until the hand-over): `KeptResult::end_of_block`
/// after the sequences of the block `range`, at the end of what the block keeps, with the block's
/// last ordinal id (a block that stopped at a negative length is the last one handed over).
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
#[inline]
fn keep_end_of_block<T, R: KeptResult<T>>(
    kept: &mut Vec<(u32, R)>,
    scratch: &mut T,
    range: &BlockRange,
) {
    if let Some(result) = R::end_of_block(scratch) {
        kept.push((range.end_ordinal().saturating_sub(1), result));
    }
}

/// No NCBI counterpart: what a worker of the parallel stage keeps of a block until its hand-over.
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
struct KeptBlock<R> {
    results: Vec<(u32, R)>,
    end: ScanEnd,
    /// Whether one of them has a finish (`KeptResult::has_finish`).
    has_finish: bool,
}

/// Block `range` searched by `worker` (`search_block`), and what it keeps.
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
fn search_kept<T, R: KeptResult<T>>(
    database: &BlastnDatabase,
    range: BlockRange,
    worker: &mut XWorker<T>,
    search: &impl Fn(&mut T, u32, BlastnSubjectRef<'_>) -> Option<R>,
) -> Result<KeptBlock<R>> {
    let XWorker { scratch, bytes } = worker;
    let mut results = Vec::new();
    let end = search_block(
        database,
        range,
        bytes,
        scratch,
        search,
        &mut |ordinal, result| {
            results.push((ordinal, result));
        },
    )?;
    keep_end_of_block(&mut results, scratch, &range);
    let has_finish = results.iter().any(|(_, result)| result.has_finish());
    Ok(KeptBlock {
        results,
        end,
        has_finish,
    })
}

// No NCBI counterpart (scheduling only): the rounds of LOSAT's parallel stage; the merges in
// ordinal order are NCBI's one-thread order (blast_engine.c:1553-1554, cited above
// `search_blocks`).
/// The rounds of `search_blocks_of` with `parallel` (without LOSAT_X_BNDBSTREAM):
/// `blocks_per_thread` blocks of `cut` per thread
/// searched with a scratch per worker (`map_init`), and the round's results merged in ordinal
/// order when the whole round is searched. Its refusals name `database`'s program
/// (`BlastnDatabase::program`).
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
fn search_rounds<T, R, I, K, M>(
    database: &BlastnDatabase,
    pool: &SearchPool<'_>,
    cut: BlockCut,
    blocks_per_thread: usize,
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
    let db = &database.db;
    let round_blocks = pool.threads().saturating_mul(blocks_per_thread).max(1);
    let mut end = ScanEnd::default();
    let mut next_ordinal = 0u32;
    loop {
        let mut round: Vec<BlockRange> = Vec::with_capacity(round_blocks);
        while round.len() < round_blocks {
            let Some(range) = cut.next_block(db, next_ordinal) else {
                break;
            };
            round.push(range);
            next_ordinal = range.end_ordinal();
        }
        if round.is_empty() {
            break;
        }
        let found: Vec<Result<KeptBlock<R>>> = pool.install(|| {
            round
                .par_iter()
                .map_init(
                    || XWorker::new(new_scratch(ScratchUse::Worker)),
                    |worker, &range| search_kept(database, range, worker, search),
                )
                .collect()
        });
        // The sequences that keep nothing change no hit list, so the order of the
        // merges is the one-thread order.
        let mut blocks = x_db_stream::BlockSteps::new(merge);
        pool.install(|| super::x_bnstream::hand_over_all(found, &mut blocks));
        // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbimpl.cpp:339-344,699-707
        if end.extend(blocks.end()?) {
            return Ok(end);
        }
    }
    Ok(end)
}

/// `search_blocks` with the blocks of `cut` and rounds of `blocks_per_thread`
/// blocks per thread (with LOSAT_X_BNDBSTREAM, the window of `x_db_stream.rs` instead of
/// rounds). Returns what `search_blocks` returns.
#[allow(clippy::too_many_arguments)]
fn search_blocks_of<T, R, I, K, M>(
    database: &BlastnDatabase,
    pool: &SearchPool<'_>,
    parallel: bool,
    cut: BlockCut,
    blocks_per_thread: usize,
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
    let db = &database.db;
    #[cfg(all(
        feature = "parallel",
        any(not(target_arch = "wasm32"), feature = "wasm-threads")
    ))]
    if parallel {
        // EXPERIMENT (LOSAT_X_BNDBSTREAM): `x_db_stream.rs`.
        if x_db_stream::x_bn_db_stream() {
            crate::utils::xreach::x_reach!("LOSAT_X_BNDBSTREAM", true);
            return x_db_stream::x_search_blocks_stream(
                database,
                pool,
                cut,
                new_scratch,
                search,
                merge,
            );
        }
        return search_rounds(
            database,
            pool,
            cut,
            blocks_per_thread,
            new_scratch,
            search,
            merge,
        );
    }
    // One thread: the blocks are searched one after another (the reference path).
    #[cfg(all(
        feature = "parallel",
        any(not(target_arch = "wasm32"), feature = "wasm-threads")
    ))]
    if x_db_stream::x_bn_db_stream() {
        crate::utils::xreach::x_reach!("LOSAT_X_BNDBSTREAM", false);
        // No driver (one thread, or a database of one sequence): this thread hands each block
        // over itself, with no owner and no other thread. Only a run that records reads the
        // switch here.
        if crate::utils::xreach::recording() && super::x_bnstream::x_bn_hand_any() {
            crate::utils::xreach::x_reach!("LOSAT_X_BNHANDANY", false);
        }
    }
    #[cfg(any(
        not(feature = "parallel"),
        all(target_arch = "wasm32", not(feature = "wasm-threads"))
    ))]
    let _ = (pool, parallel, blocks_per_thread);

    let mut scratch = new_scratch(ScratchUse::Ordinal);
    // The block buffer, kept from one block to the next (`x_read_block`).
    let mut bytes = Vec::new();
    let mut end = ScanEnd::default();
    let mut next_ordinal = 0u32;
    while let Some(range) = cut.next_block(db, next_ordinal) {
        let mut keep = |ordinal: u32, result: R| merge.hand_over(ordinal, result);
        let block_end = search_block(database, range, &mut bytes, &mut scratch, search, &mut keep)?;
        if end.extend(block_end) {
            break;
        }
        next_ordinal = range.end_ordinal();
    }
    Ok(end)
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hspstream.c:196-203
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_traceback.c:819-828
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_traceback.c:1567-1573
// NCBI reference (598d8ae6): c++/src/algo/blast/api/local_blast.cpp:283-293
// The sequence comes in BLASTNA with its ambiguity codes, in ranges around its HSPs as NCBI's
// partial fetch or whole; which, and where NCBI's fetch gives other rows than the whole
// sequence, is in the documentation below.
// The traceback is outside the handler of the reader's errors of the preliminary search
// (local_blast.cpp:240-251), so a sequence that cannot be read there is the application's
// `BLAST Database error` (`database_error`).
/// The traceback of a database search: the sequences of `listed` (their ordinal ids,
/// ascending, with what the preliminary stage kept of each) read again one at a time in
/// the worker that searches them (the stored 2-bit data and the BLASTNA letters with the
/// ambiguity codes, `XListedLetters::x_blastna_whole` or `x_blastna_ranges`, dropped after the
/// sequence), and
/// what `traceback` returns of each, in the order of `listed`; what was kept of a sequence is
/// dropped when it is traced, while the results of all stay. With `parallel` the
/// sequences are searched in parallel, and each takes a scratch that no worker holds (or makes
/// one when none is idle) and gives it back when its traceback ends: the stage makes at most one
/// scratch per worker (a worker that waits for other threads inside a sequence's traceback runs no
/// other job of the pool, `utils/xitems.rs`, so it holds one sequence at a time). Before,
/// `map_init` made one per rayon task, and rayon cuts a list
/// into about twice as many tasks as threads and cuts a task again each time a thread steals
/// from it (megablast, 100 queries against 16S rRNA `-db`, 16 threads: 22,032 scratches for
/// 49,137 listed sequences, each with its offset pairs, about 100 KiB filled with zeros, and
/// the speculative and look-ahead alignment scratches its first traceback makes, one per
/// thread). A sequence's result does not depend on what its scratch traced before, as with the
/// tasks of `map_init`, which also traced runs of sequences that change from one execution to
/// the next.
///
/// With `-db_hard_mask` (the algorithm `hard_mask`) the masked letters of each decoded part are
/// 'B' (`mask_hard_letters`; NCBI's fetch with `check_oid_exclusion` applies the masks,
/// seqsrc_seqdb.cpp:324-353), the masks read with the sequence (`BlastnDatabase::sequence_masks`).
///
/// A damaged sequence is one whose slices' letters can differ from the whole sequence's: its
/// ambiguity runs' offsets decrease (`seqdb::na8_runs_descend`) or its ambiguity data are shorter
/// than their count (`reach`); makeblastdb writes neither. Where NCBI fetches parts of a sequence
/// (`partial`: `gapped`, a search with a traceback, whose fetch alone NCBI makes in parts, and
/// `SeqDb::supports_partial_fetching`), a damaged sequence is decoded in the ranges of its kept
/// HSPs (`x_partial_ranges`) with fences, and its lists (`lists`: NCBI's batch of the sequence,
/// one list per query, in the order NCBI traces them) are traced on them in turn until one meets
/// a fence: that list and every later one are traced on the whole sequence, as NCBI's traceback
/// does. With ambiguity data shorter than their count, slices that end past the data fail to
/// decode before any list is traced (`x_nucleotide_blastna_ranges`, the search ends with that
/// error); otherwise the search ends with the error of NCBI's read past them (`overrun_error`)
/// where a list meets a fence, and where none does the reports' reads of the subject are checked
/// (`BlastnDatabase::overruns`). Each list gives its own result. Without
/// `partial` a damaged sequence is decoded whole, or with ambiguity data shorter than their count
/// the search ends with that error.
///
/// EXPERIMENT (LOSAT_X_BNTBRANGE): a sequence of at least `x_tb_range_min` bases that is not
/// damaged, `partial` or not, is decoded in the ranges of its kept HSPs only (`spans`: `[from,
/// to)` on the sequence; `x_partial_ranges`), with fences (without `partial` the ranges hold the
/// whole fetch's letters), its runs decoded once (`XListedLetters::x_blastna_ranges`) into a buffer
/// that holds of the sequence only those ranges and what the alignments of its kept HSPs can read
/// (`BasePieces`; `reads`: `[from, to)` for the sequence's length); when a traceback alignment
/// meets a fence, the sequence is decoded again in the ranges of those reads (through
/// `x_partial_ranges` too) and traced again once from `kept`. Those alignments meet no fence
/// (`traceback_hsp::x_trace_read_span`). Only the re-evaluation's extension of an HSP over identical
/// letters can leave the second ranges; the sequence is then decoded whole and traced from `kept`
/// once more, which LOSAT_X_BNTBRANGELOG counts. With `partial` and more than one list, NCBI keeps
/// what the lists before the first fenced one gave on its partial fetch, whose fence can have
/// stopped such an extension. So there an extension over an end of the first ranges on the second
/// ones (`BlastnSubjectRef::x_walk_ends`), or one that a fence of the second stops, has the lists
/// traced in turn as those of a damaged sequence are, in NCBI's order: on the first ranges until
/// one meets a fence, that one and the later ones on the whole sequence (counted likewise).
/// A fence that stops that extension counts on the second ranges, and on the first ones without
/// `partial` (NCBI then has the whole sequence). With `partial` NCBI's own fetch has the same fence
/// as the first ranges and NCBI's extension stops there without a new fetch, so there it does not
/// count (`BlastnSubjectRef::x_walk_fenced`), nor on the slices of a damaged sequence.
/// The slices have the whole sequence's letters, so the alignments that meet no fence are those of
/// the whole sequence, and unless an extension passed an end of the first ranges it is the same
/// whether the lists are traced at once or in turn. A shorter sequence, or with
/// `=0` every sequence that is not damaged, is decoded whole.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_traceback.c:1518-1521
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hspstream.c:91-96,599-603
/// The parallel iterator gives each thread runs of neighbours in listed (ordinal id) order, as
/// NCBI's guided OpenMP schedule over its batches, which are in that order, does. A thread without
/// one takes any sequence of another's run that is not begun (`with_max_len(1)`): without that, rayon
/// stops to cut at runs of a few sequences, and the thread with the run of the largest ones (the
/// chromosomes, listed first) traced them one after another while the others waited. Handing out the
/// heaviest first instead traces the largest sequences at the same time, whole decodes included:
/// more memory, no time saved (measured 2026-12-26).
#[allow(clippy::too_many_arguments)]
pub(super) fn traceback_listed<T, P, R, I, K, S, G, L>(
    database: &BlastnDatabase,
    gapped: bool,
    hard_mask: Option<i32>,
    pool: &SearchPool<'_>,
    parallel: bool,
    listed: Vec<(u32, P)>,
    new_scratch: &I,
    traceback: &K,
    spans: &S,
    reads: &G,
    lists: &L,
) -> Result<Vec<R>>
where
    T: Send,
    P: Send + Sync,
    R: Send + std::fmt::Debug,
    I: Fn() -> T + Sync + Send,
    K: Fn(&mut T, u32, BlastnSubjectRef<'_>, &P) -> Option<R> + Sync + Send,
    S: Fn(&P) -> Vec<(usize, usize)> + Sync + Send,
    G: Fn(&P, usize) -> Vec<(usize, usize)> + Sync + Send,
    L: Fn(&P) -> Vec<P> + Sync + Send,
{
    let db = &database.db;
    let (program, mt_threads) = (database.program, database.mt_threads);
    let read_error = |error| database_error(error, program);
    let x_ranged = super::x_bn_tb_range();
    let x_min = super::x_tb_range_min();
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/seqsrc_seqdb.cpp:318-353
    // The masks are read before the letters, and outside the handler of the preliminary
    // search's read errors, as the letters are.
    let hard_masks = |ordinal: u32, algo_id: i32| -> Result<Vec<(u32, u32)>> {
        let mut masks = MaskBlock::default();
        Ok(database
            .sequence_masks(ordinal, algo_id, &mut masks, shared::database_error_of)?
            .to_vec())
    };
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_traceback.c:1538,1559-1565
    // NCBI fetches in parts for the traceback alone: an ungapped search (`-ungapped`, no
    // traceback) re-evaluates its HSPs on the whole sequence. NCBI reads whether it does for
    // each batch of the traceback, gapped or not, so only where a sequence is traced (its error:
    // a longest length past NCBI's mapping of an index file).
    let partial =
        !listed.is_empty() && db.supports_partial_fetching().map_err(read_error)? && gapped;
    let one = |scratch: &mut T, &(ordinal, ref kept): &(u32, P)| -> Result<Option<Traced<R>>> {
        let masks = match hard_mask {
            Some(algo_id) => Some(hard_masks(ordinal, algo_id)?),
            None => None,
        };
        let stored = x_read_listed(db, ordinal).map_err(read_error)?;
        let length = stored.block().nucleotide_len(0).map_err(read_error)?;
        let fetch_error =
            |error| shared::traceback_read_error(&error, db.oid(ordinal), mt_threads, program);
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_traceback.c:1640-1688
        // The ranges of NCBI's partial fetch for `spans` (one for each HSP of `kept`) and their
        // letters (with fences), in the pieces of the sequence that hold them and what the
        // alignments of `kept` can read (`reads`), so that a kernel sees the bytes of a buffer of
        // the whole length. Where NCBI fetches whole (`partial` false; EXPERIMENT
        // LOSAT_X_BNTBRANGE) the ranges keep the whole sequence's letters. `whole_runs`: the runs
        // of the whole sequence where they do not descend and no read passes their data
        // (EXPERIMENT LOSAT_X_BNTBRANGE: decoded once), else `None`.
        let slices = |spans: Vec<(usize, usize)>,
                      whole_runs: Option<&[crate::seqdb::AmbiguityRun]>|
         -> Result<(Vec<(usize, usize)>, Vec<u8>, BasePieces)> {
            let (ranges, held) = shared::x_partial_ranges_held(spans, reads(kept, length), length);
            let pieces = BasePieces::new(held, length);
            let mut blastna = stored
                .x_blastna_ranges(&ranges, &pieces, partial, whole_runs)
                .map_err(fetch_error)?;
            if let Some(masks) = &masks {
                mask_hard_letters(&mut blastna, masks, &ranges, |at| pieces.place(at));
            }
            Ok((ranges, blastna, pieces))
        };
        // The traceback of `list` on the letters of the partial fetch, or `None` when an
        // alignment met a fence: NCBI then fetches the whole sequence and traces again. With
        // `walk` `None` also when a fence stopped the re-evaluation's extension, or when the
        // extension passed an end of the ranges `walk`.
        let on_slices = |scratch: &mut T,
                         blastna: &[u8],
                         pieces: &BasePieces,
                         list: &P,
                         walk: Option<&[(usize, usize)]>| {
            let fenced = std::sync::atomic::AtomicBool::new(false);
            let letters = TracedLetters::in_pieces(length, blastna, pieces);
            let mut subject = x_listed_subject(letters, Some(&fenced));
            if let Some(ends) = walk {
                subject.x_walk_fenced = Some(&fenced);
                subject.x_walk_ends = ends;
            }
            let result = traceback(scratch, ordinal, subject, list);
            (!fenced.into_inner()).then_some(result)
        };
        let (_, runs, reach) = stored
            .block()
            .nucleotide_stored_reach(0)
            .map_err(fetch_error)?;
        // A fetch of the whole sequence whose ambiguity data NCBI's rebuild reads past.
        let overrun = || Err(fetch_error(stored.block().overrun_error(0)));
        // A slice of NCBI's partial fetch has the whole sequence's letters unless the runs'
        // offsets decrease (`na8_runs_descend`) or its ambiguity data is read past (`reach`).
        let damaged = crate::seqdb::na8_runs_descend(&runs) || reach.is_some();
        // EXPERIMENT (LOSAT_X_BNTBRANGE): a sequence of at least `x_min` bases whose slices are the
        // whole sequence's.
        let x_in_ranges = x_ranged && !damaged && length >= x_min;
        if x_ranged && !damaged {
            crate::utils::xreach::x_reach!("LOSAT_X_BNTBRANGE", x_in_ranges);
        }
        // Whether the lists are traced in turn, on the slices of NCBI's partial fetch first.
        let mut in_turn = partial && damaged;
        if x_in_ranges {
            let (ranges, blastna, pieces) = slices(spans(kept), Some(&runs))?;
            // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:617-638
            // With `partial` NCBI's extension stops at the same fence, and its result stands.
            let walk: Option<&[(usize, usize)]> = if partial { None } else { Some(&[]) };
            let mut traced = on_slices(scratch, &blastna, &pieces, kept, walk);
            drop(blastna);
            // No NCBI counterpart (NCBI fetches the whole sequence again after a fence,
            // blast_traceback.c:1640-1688): the ranges of every letter that the alignments of
            // `kept` can read have the whole sequence's letters, so the alignments are those of the
            // whole sequence and meet no fence. The re-evaluation's extension over identical
            // letters can leave the ranges; it gives what it gives on the whole sequence unless a
            // fence stops it, and then the sequence is traced again below.
            let mut again = None;
            let mut held = [pieces.bases(), 0];
            if traced.is_none() {
                // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_traceback.c:1640-1688
                // NCBI keeps the lists that it traced on its partial fetch before the first fenced
                // one, where the fence of `ranges` silently stopped an extension. So with
                // several lists an extension over an end of `ranges` does not stand, whichever list
                // it is of, and the lists are traced in turn below. With one list NCBI traces all
                // of it on the whole sequence.
                in_turn = partial && lists(kept).len() > 1;
                let ends: &[(usize, usize)] = if in_turn { &ranges } else { &[] };
                let (second, blastna, pieces) = slices(reads(kept, length), Some(&runs))?;
                traced = on_slices(scratch, &blastna, &pieces, kept, Some(ends));
                held[1] = pieces.bases();
                again = Some(second);
            }
            if x_tb_range_log() {
                x_tb_range_count(length, &ranges, again.as_deref(), held, traced.is_none());
            }
            if let Some(result) = traced {
                x_done_listed(stored);
                return Ok(result.map(Traced::One));
            }
        }
        // The traceback's lists are traced on the slices in turn only where the slices may not be
        // the whole sequence's (`damaged`), or where an extension of one of several lists passed an
        // end of NCBI's slices (above). Elsewhere the results are those of the whole sequence.
        // A damaged sequence: NCBI's slices read ambiguity data that its rebuild of the
        // whole sequence reads past up to their own end (`reach`), so the slices are traced where
        // they end before the reach (`slices` fails where they do not,
        // `x_nucleotide_blastna_ranges`), and the reports' reads of the subject are checked in
        // turn (`BlastnDatabase::overruns`).
        if in_turn {
            // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_traceback.c:1640-1688
            // NCBI's batch of the sequence, its lists in turn: on the slices until a list meets a
            // fence; NCBI then fetches the whole sequence once, for that list and the later ones.
            let (_, mut blastna, pieces) = slices(spans(kept), (!damaged).then_some(&runs[..]))?;
            let mut whole = false;
            let mut traced = Vec::new();
            for list in lists(kept) {
                if !whole {
                    if let Some(result) = on_slices(scratch, &blastna, &pieces, &list, None) {
                        traced.extend(result);
                        continue;
                    }
                    if reach.is_some() {
                        return overrun();
                    }
                    // The slices are dropped before the whole sequence is decoded.
                    drop(std::mem::take(&mut blastna));
                    blastna = x_blastna_whole(&stored, length, &runs, masks.as_deref())
                        .map_err(fetch_error)?;
                    whole = true;
                }
                let subject = x_listed_subject(x_whole_letters(length, &blastna), None);
                traced.extend(traceback(scratch, ordinal, subject, &list));
            }
            if whole {
                x_done_bytes(blastna);
            } else {
                drop(blastna);
            }
            if let Some(reach) = reach {
                let error = Arc::new(stored.block().overrun_error(0));
                let overrun = Overrun {
                    length,
                    reach,
                    error,
                };
                database.overruns.insert(ordinal, overrun);
            }
            x_done_listed(stored);
            return Ok(Some(Traced::Lists(traced)));
        }
        if reach.is_some() {
            return overrun();
        }
        let blastna =
            x_blastna_whole(&stored, length, &runs, masks.as_deref()).map_err(fetch_error)?;
        let subject = x_listed_subject(x_whole_letters(length, &blastna), None);
        let result = traceback(scratch, ordinal, subject, kept);
        x_done_bytes(blastna);
        x_done_listed(stored);
        Ok(result.map(Traced::One))
    };
    #[cfg(all(
        feature = "parallel",
        any(not(target_arch = "wasm32"), feature = "wasm-threads")
    ))]
    if parallel {
        // No NCBI counterpart (scheduling only): the scratches that no worker holds.
        let scratches: std::sync::Mutex<Vec<T>> = std::sync::Mutex::new(Vec::new());
        let idle = || {
            scratches
                .lock()
                .unwrap_or_else(std::sync::PoisonError::into_inner)
        };
        let found: Vec<Result<Option<Traced<R>>>> = pool.install(|| {
            listed
                .into_par_iter()
                .with_max_len(1)
                .map(|entry| {
                    // The lock is released before a new scratch is made.
                    let held = idle().pop();
                    let mut scratch = held.unwrap_or_else(new_scratch);
                    let result = one(&mut scratch, &entry);
                    idle().push(scratch);
                    result
                })
                .collect()
        });
        return put_in_order(found);
    }
    #[cfg(any(
        not(feature = "parallel"),
        all(target_arch = "wasm32", not(feature = "wasm-threads"))
    ))]
    let _ = (pool, parallel);

    let mut scratch = new_scratch();
    let mut results = Vec::new();
    for entry in listed {
        Traced::put(one(&mut scratch, &entry)?, &mut results);
    }
    Ok(results)
}

/// What `traceback_listed` traced of a listed sequence: the result of its kept HSPs, or of each
/// of its lists where they are traced in turn (`traceback_listed`: a damaged sequence, or one of
/// several lists whose extension passed an end of NCBI's partial fetch).
enum Traced<R> {
    One(R),
    Lists(Vec<R>),
}

impl<R> Traced<R> {
    fn put(traced: Option<Self>, results: &mut Vec<R>) {
        match traced {
            Some(Traced::One(result)) => results.push(result),
            Some(Traced::Lists(lists)) => results.extend(lists),
            None => {}
        }
    }
}

/// No NCBI counterpart (scheduling only): what a parallel traceback traced of the listed
/// sequences, each in its place in `listed` (every sequence traced, also after one failed), as
/// the serial loop gives it: the results in listed order, or the first error in listed order.
#[cfg_attr(
    not(all(
        feature = "parallel",
        any(not(target_arch = "wasm32"), feature = "wasm-threads")
    )),
    allow(dead_code)
)]
fn put_in_order<R>(found: impl IntoIterator<Item = Result<Option<Traced<R>>>>) -> Result<Vec<R>> {
    let found = found.into_iter();
    let mut results = Vec::with_capacity(found.size_hint().0);
    for traced in found {
        Traced::put(traced?, &mut results);
    }
    Ok(results)
}

/// The letters of a listed sequence of `length` bases decoded whole: `blastna` without its sentinel
/// bytes, which the kernels do not take.
fn x_whole_letters(length: usize, blastna: &[u8]) -> TracedLetters<'_> {
    TracedLetters::whole(&blastna[1..=length])
}

/// The traceback's subject of a listed sequence, its BLASTNA `letters` decoded whole or in slices
/// (`fenced`: the flag that an alignment on slices sets when it meets a fence). The re-evaluation's
/// extension sets no flag.
fn x_listed_subject<'a>(
    letters: TracedLetters<'a>,
    fenced: Option<&'a std::sync::atomic::AtomicBool>,
) -> BlastnSubjectRef<'a> {
    BlastnSubjectRef {
        length: letters.len(),
        // The traceback reads the BLASTNA letters only (a read of packed bytes would panic).
        packed: SubjectPacked::InBlock(&[]),
        letters: None,
        blastna: Some(letters),
        store: None,
        x_fenced: fenced,
        x_walk_fenced: None,
        x_walk_ends: &[],
        block: None,
    }
}

/// The BLASTNA letters of the whole sequence of `stored` (its `length` and `runs`:
/// `SequenceBlock::nucleotide_stored`), with the sentinel bytes. `hard_masks`: the masks of a
/// search with `-db_hard_mask` (`mask_hard_letters`).
fn x_blastna_whole(
    stored: &XListedLetters<'_>,
    length: usize,
    runs: &[crate::seqdb::AmbiguityRun],
    hard_masks: Option<&[(u32, u32)]>,
) -> Result<Vec<u8>, SeqDbError> {
    let mut blastna = stored.x_blastna_whole(super::x_bn_mapped(), length, runs)?;
    if let Some(masks) = hard_masks {
        mask_hard_letters(&mut blastna, masks, &[(0, length)], |at| 1 + at);
    }
    Ok(blastna)
}

/// EXPERIMENT (LOSAT_X_BNTBRANGE): sequences decoded in ranges, those traced again after a fence,
/// the bases of the first, those of their ranges and those that their buffers held, the same three
/// of the second on their second ranges, and the sequences whose second trace did not stand: its
/// extension met a fence, or passed an end of the first ranges where NCBI traces several lists in
/// turn. Those are traced once more, all at once on the whole sequence or list by list, on the
/// first ranges until one meets a fence, that one and the later ones on the whole sequence
/// (`x_tb_range_print_summary`). Counted only where LOSAT_X_BNTBRANGELOG is `1`
/// (`x_tb_range_log`).
static X_TB_RANGE_COUNTS: [std::sync::atomic::AtomicU64; 9] =
    [const { std::sync::atomic::AtomicU64::new(0) }; 9];

/// No NCBI counterpart: whether LOSAT_X_BNTBRANGELOG is `1` (read once): only then are the
/// sequences of LOSAT_X_BNTBRANGE counted and their line printed.
fn x_tb_range_log() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("LOSAT_X_BNTBRANGELOG").is_some_and(|v| v == "1"))
}

/// Counts a sequence of `length` bases traced on `ranges`, after a fence on `again` (`held`: the
/// bases that the buffer of each held), and where that trace did not stand on the whole sequence
/// (`whole`; with several lists perhaps only the later ones).
fn x_tb_range_count(
    length: usize,
    ranges: &[(usize, usize)],
    again: Option<&[(usize, usize)]>,
    held: [usize; 2],
    whole: bool,
) {
    use std::sync::atomic::Ordering::Relaxed;
    let bases = |ranges: &[(usize, usize)]| -> u64 {
        ranges.iter().map(|range| (range.1 - range.0) as u64).sum()
    };
    let counts = [
        1,
        u64::from(again.is_some()),
        length as u64,
        bases(ranges),
        held[0] as u64,
        again.map_or(0, |_| length as u64),
        again.map_or(0, bases),
        held[1] as u64,
        u64::from(whole),
    ];
    for (total, count) in X_TB_RANGE_COUNTS.iter().zip(counts) {
        total.fetch_add(count, Relaxed);
    }
}

/// EXPERIMENT (LOSAT_X_BNTBRANGELOG=1): one stderr line with the counts of LOSAT_X_BNTBRANGE.
pub(super) fn x_tb_range_print_summary() {
    use std::sync::atomic::Ordering::Relaxed;
    if !x_tb_range_log() {
        return;
    }
    let [ranged, again, bases, in_ranges, held, again_bases, again_in_ranges, again_held, whole] =
        X_TB_RANGE_COUNTS.each_ref().map(|c| c.load(Relaxed));
    crate::report::ostream::diag_line!(
        "[X_BNTBRANGE] sequences in ranges {ranged}, traced again {again}, bases {bases}, in ranges {in_ranges}, held {held}, bases traced again {again_bases}, in retrace ranges {again_in_ranges}, held again {again_held}, traced again whole {whole}"
    );
}

/// The headers of the database sequences that the final hit lists of the query batches searched
/// so far name, by ordinal id (`read_titles`): the stored title, or the definition lines of a
/// sequence with parsed Seq-ids.
pub(super) type DatabaseTitles = BTreeMap<u32, ReportedHeader>;

/// NCBI's fetches with `check_oid_exclusion` of a query batch's search of `database`
/// (`shared::FetchExcluded`; `None` where they exclude nothing): the traceback's of the
/// subjects of the preliminary hit lists (`SubjectPasses::traceback_pass`), or in an
/// `-ungapped` search the re-evaluation's of each subject with HSPs, before the preliminary
/// hit lists (`SubjectPasses::prelim_pass`).
pub(super) fn fetch_excluded(database: &BlastnDatabase) -> Option<shared::FetchExcluded<'_>> {
    shared::FetchExcluded::of(&database.db)
}

/// The error of a search whose fetch with `check_oid_exclusion` cannot read the header of a
/// subject, where NCBI's search of the batch fails: the traceback's
/// (`shared::FetchExcluded::refusal`), or with `preliminary` that of an `-ungapped` search's
/// re-evaluation, in the preliminary stage (`shared::FetchExcluded::preliminary_refusal`). It
/// comes after the reports of the batches before, which NCBI's batch loop has printed
/// (`super::after_batch_reports`; for the first batch, the prologs), as TBLASTN's and TBLASTX's
/// (line RG item X-short-bat-2), naming the running application (`BlastnDatabase::program`).
pub(super) fn fetch_refusal(
    database: &BlastnDatabase,
    failed: (u32, crate::seqdb::SeqDbError),
    preliminary: bool,
) -> anyhow::Error {
    let error = if preliminary {
        shared::FetchExcluded::preliminary_refusal(failed, database.program)
    } else {
        shared::FetchExcluded::refusal(failed, database.program)
    };
    super::after_batch_reports(error)
}

impl BlastnDatabase {
    /// NCBI's posts of each read of a reported subject's definition line by a formatter
    /// (`shared::title_decodes`), by rank (the key of BLASTN's report writers, which
    /// `reported_subjects` gives the hit lists), of the reported subjects, whose ordinal ids
    /// `ordinals` lists by rank (`ReportedSubjects::ordinals`).
    pub(super) fn title_decodes(
        &self,
        ordinals: &[u32],
    ) -> crate::report::query_warnings::TitleDecodes {
        shared::title_decodes(&self.db, ordinals, self.program)
    }

    /// Whether a load of a sequence with a positive taxid can write a text or throw in this run
    /// (`shared::TaxdbRun::loads_write_texts`).
    pub(super) fn loads_write_texts(&self) -> bool {
        self.taxdb.loads_write_texts(&self.db)
    }

    /// The titles of the sequences that the final hit lists `hit_lists` of a query batch name,
    /// read where NCBI makes the batch's Seq-aligns ([`read_titles`], into the titles of `reads`),
    /// after those of no Seq-align leave the lists ([`drop_unaligned`]) and after the batch's
    /// fetches (`fetched`: the first that read a UTF8String header). NCBI's warning of the batch's
    /// first read of such a header goes to the posts of `reads` (the batch's reader messages and
    /// request posts, before its prefetch), also where the read fails after it
    /// (`shared::Utf8Read::of_read`), then NCBI's posts of the titles that its Seq-aligns read
    /// (`shared::batch_title_parts`, or those before a failed read,
    /// `blastinput::app::ErrorAfterBatchReports::title_posts`); into `loads`: where its prefetch
    /// loads the subjects (`title_reads`: `shared::TitleReads::Prefetched`), the posts of those
    /// loads, or LOSAT's refusal of them, which follow those posts where the prefetch does not stop
    /// (`shared::TitlePosts`). `batch_scope`: the batch's queries, which NCBI's scope finds before
    /// it loads a subject with their id. Returned: that first read of such a header, which the run
    /// alone of every format makes before the batch's loads (`shared::Utf8Read::reach`), whether this
    /// call posted its warning or not. The error is `read_titles`'.
    pub(super) fn batch_titles(
        &self,
        fetched: Option<crate::seqdb::SeqLocation>,
        hit_lists: &mut [Option<BlastnHitList>],
        (titles, posts): (&mut DatabaseTitles, &mut crate::report::diag_log::Posts),
        loads: &mut Result<crate::report::diag_log::Posts>,
        title_reads: shared::TitleReads,
        hits_only: bool,
        batch_scope: &shared::LoadScope<'_>,
    ) -> Result<Option<shared::Utf8Read>> {
        let aligned = drop_unaligned(self, hit_lists);
        let earlier = shared::EarlierUtf8::of_batch(0, fetched, aligned);
        let mut subjects = shared::BatchSubjects::default();
        let read = read_titles(self, hit_lists, earlier, (titles, &mut subjects), hits_only);
        let first = shared::Utf8Read::of_read(&read, Option::as_ref);
        let warning =
            shared::Utf8Read::post_of(first, &self.db, self.taxdb.prefix("blastn").as_deref());
        if let Some(warning) = &warning {
            posts.append(warning);
        }
        // Whether the batch posted it on the diagnostics (not for the archive alone).
        let utf8_posted = warning
            .as_ref()
            .is_some_and(crate::report::diag_log::Posts::has_text);
        // NCBI's posts of the titles that the batch's Seq-aligns read, in `read_titles`' order.
        let aligned = hit_lists.iter().flatten().flat_map(|hit_list| {
            let count = hit_list.hsplist_count.min(hit_list.hsplist_array.len());
            hit_list.hsplist_array[..count]
                .iter()
                .map(|hsp_list| hsp_list.oid)
        });
        let first = match read {
            Ok(first) => first,
            Err(error) => {
                // A read that NCBI cannot make ends the batch's Seq-aligns: the posts of the reads
                // before it come before its error.
                let error = crate::blastinput::app::ErrorAfterBatchReports::after_seq_aligns(
                    error, aligned,
                );
                if let Some(failure) =
                    error.downcast_ref::<crate::blastinput::app::ErrorAfterBatchReports>()
                {
                    posts.append(&failure.title_posts(&self.db, utf8_posted, self.program)?);
                }
                return Err(error);
            }
        };
        // Asked before the batch's prefetch: the run's record as it is.
        let parts = shared::batch_title_parts(
            &self.db,
            aligned,
            utf8_posted,
            Some(shared::PrefetchLookups::now(&self.taxdb)),
            (
                title_reads,
                subjects.listed(),
                shared::ParsedOf {
                    named: batch_scope.named,
                    of: &|ordinal| batch_scope.load_of(titled_parsed(titles, ordinal as usize)),
                },
            ),
            self.program,
        )?;
        posts.append(&parts.seq_aligns);
        *loads = parts.loads;
        Ok(first)
    }
}

/// The final hit lists `hit_lists` of a query batch without the sequences that NCBI makes no
/// Seq-align of (`shared::SeqAligned`): after their cut to the hit list size, before
/// `read_titles`. The first of its reads that took a UTF8String for a VisibleString is returned
/// (`shared::SeqAligned::first_utf8`).
pub(super) fn drop_unaligned(
    database: &BlastnDatabase,
    hit_lists: &mut [Option<BlastnHitList>],
) -> Option<crate::seqdb::SeqLocation> {
    // Every blastn search fetches its subjects with `check_oid_exclusion`: the gapped traceback,
    // or the ungapped re-evaluation of a nucleotide subject (`fetch_excluded`).
    let mut aligned = shared::SeqAligned::of(&database.db, true)?;
    let ordinal = |list: &BlastnHspList| Some(list.oid);
    for hit_list in hit_lists.iter_mut().flatten() {
        hit_list.hsplist_array.truncate(hit_list.hsplist_count);
    }
    aligned.read_in_file_order(
        hit_lists
            .iter()
            .flatten()
            .map(|hit_list| hit_list.hsplist_array.as_slice()),
        ordinal,
    );
    for hit_list in hit_lists.iter_mut().flatten() {
        aligned.retain(&mut hit_list.hsplist_array, ordinal);
        hit_list.hsplist_count = hit_list.hsplist_array.len();
    }
    aligned.first_utf8()
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/traceback_stage.cpp:264-275
// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_seqalign.cpp:1569-1582
// NCBI first reads a header file (and opens it, c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:127-133) when the traceback's
// results become Seq-aligns: after the batch's traceback, for the final hit lists only
// (after their sort by e-value and their cut to the hit list size, before the HSPs of
// score 0 are dropped), query by query and in the order of each hit list. A header file
// that is missing or cannot be read fails the batch there (`BLAST Database error`, exit
// status 2, blast_app_util.hpp:185-203, outside the search stage's handler of
// local_blast.cpp:240-251), after the outfmt 0 prolog and the reports of the batches
// before; a batch without hits reads no header. A title read in an earlier batch is not
// read again: the header file stays open, and the title is the same.
/// Reads the definition lines of the sequences that the final hit lists `hit_lists` of a
/// query batch name, in NCBI's order, into `titles` (`common::database::read_header`), and lists
/// the batch's `subjects` with a Seq-align, each once (`shared::BatchSubjects`, for its prefetch;
/// a subject whose HSPs all have score 0 is read here and has none). A reader
/// error of NCBI's own is an `ErrorAfterBatchReports` (it fails the batch); LOSAT's refusals are errors
/// of their own. The batch's first read of a record with a UTF8String where a VisibleString is
/// expected, its fetches' and Seq-aligns' (`earlier`) or these, is returned
/// (`shared::HeaderReader::first_utf8`): NCBI posts its warning there.
pub(super) fn read_titles(
    database: &BlastnDatabase,
    hit_lists: &[Option<BlastnHitList>],
    earlier: shared::EarlierUtf8,
    (titles, subjects): (&mut DatabaseTitles, &mut shared::BatchSubjects),
    hits_only: bool,
) -> Result<Option<shared::Utf8Read>> {
    let headers = shared::HeaderReader::new(&database.db, database.taxdb.unrecorded_calls());
    headers.note_earlier(earlier);
    for (query, hit_list) in hit_lists.iter().enumerate() {
        let Some(hit_list) = hit_list else {
            continue;
        };
        let count = hit_list.hsplist_count.min(hit_list.hsplist_array.len());
        for hsp_list in &hit_list.hsplist_array[..count] {
            let aligned = || {
                let mut hsps = hsp_list.hsps.iter();
                hsps.any(|hsp| crate::core::blast_hits::has_seqalign(hsp.raw_score))
            };
            if !subjects.unlisted_read(hsp_list.oid, aligned) || titles.contains_key(&hsp_list.oid)
            {
                continue;
            }
            // The search of the repeats of `-filtering_db` (`hits_only`) has no data loader: its
            // titles are read without the lookup of their Seq-ids (no id index is opened).
            let title = if hits_only {
                shared::read_header_without_lookup(&headers, hsp_list.oid, query, database.program)
            } else {
                shared::read_header(&headers, hsp_list.oid, query, database.program)
            }?;
            titles.insert(hsp_list.oid, title);
        }
    }
    Ok(headers.first_utf8())
}

/// What the reports `output_formats` show of a reported sequence with parsed Seq-ids
/// (`reported_subjects`); outfmt 13 to 16 and the tabular reports of taxonomy fields write its
/// taxids; the batches of the reports' loads (`loads_format`) prefetch the subjects. It reads
/// `PRE_FETCH_SEQS_LIMIT` once (`shared::prefetch_seqs_limit`); the run makes it once and hands it
/// to its batches (`ReportSubjects::parsed`; review 3 of line RG-KB item 9b-2, R3-L2).
pub(super) fn parsed_shown(output_formats: &[BlastnOutputFormat]) -> ParsedShown {
    let pairwise = output_formats.iter().any(|format| format.is_pairwise());
    let limit = shared::prefetch_seqs_limit();
    let prefetch = loads_format(output_formats);
    ParsedShown {
        holder_tables: shared::HolderTables::of(
            crate::blastinput::app::Program::Blastn,
            output_formats
                .iter()
                .filter(|format| format.is_tabular())
                .map(|format| format.tabular_spec()),
        ),
        tabular: output_formats
            .iter()
            .any(|format| format.tabular_reads_subject()),
        pairwise,
        structured: output_formats
            .iter()
            .any(|format| format.is_structured_xml()),
        joined: shared::JoinedHits {
            by_previous: pairwise,
            by_first: output_formats.iter().any(|format| {
                format.is_structured_xml()
                    || format.tabular_spec().is_some_and(|spec| {
                        spec.needs()
                            .joins_subjects(crate::blastinput::app::Program::Blastn)
                    })
            }),
        },
        sam: output_formats
            .iter()
            .any(|format| matches!(format, BlastnOutputFormat::Sam(_))),
        taxonomy: output_formats.iter().any(|format| {
            format.xml2_kind().is_some()
                || format
                    .tabular_spec()
                    .is_some_and(|spec| spec.needs().taxonomy)
        }),
        words: output_formats
            .iter()
            .filter(|format| format.is_tabular())
            .fold(PrintedIds::default(), |words, format| {
                words.or(PrintedIds::of(format.tabular_spec()))
            }),
        // `prefetch` is that of the reports' loads (`loads_format`).
        prefetched: !output_formats.is_empty()
            && shared::prefetches_subjects_at(Some(prefetch), limit)
            && !shared::prefetch_always_off_at(prefetch, limit),
        titles: shared::TitleReads::of_outfmts(
            crate::report::archive::options::RequestKind::Blastn,
            output_formats.iter().map(|format| {
                (
                    format.report_format() as i32,
                    shared::rows_load_subject(
                        format.tabular_spec(),
                        crate::blastinput::app::Program::Blastn,
                    ),
                )
            }),
            limit,
        ),
        scopes_apart: shared::FormatBatches::scopes_apart(
            output_formats.iter().map(|format| format.prefetch_format()),
            limit,
        ),
    }
}

/// The first of the formats `output_formats` of a run as NCBI's prefetch of each query batch asks
/// it (`shared::PrefetchFormat`, the one owner of whether a batch prefetches); a run writes at
/// least one format, outfmt 0 stands for none.
pub(super) fn prefetch_format(output_formats: &[BlastnOutputFormat]) -> shared::PrefetchFormat {
    output_formats.first().map_or(
        shared::PrefetchFormat::of(crate::blastinput::app::output_format::PAIRWISE, false),
        |format| format.prefetch_format(),
    )
}

/// The format of `output_formats` whose prefetch the walk of the reports' loads takes
/// (`reported_subjects`, `parsed_shown`): the first that reads the subjects
/// (`shared::FormatBatches::loads_index`: not outfmt 8, 9, 11 or 12, which NCBI writes without the
/// prefetch), as `prefetch_format` gives it.
pub(super) fn loads_format(output_formats: &[BlastnOutputFormat]) -> shared::PrefetchFormat {
    let formats = output_formats.iter().map(|format| format.prefetch_format());
    prefetch_format(&output_formats[shared::FormatBatches::loads_index(formats)..])
}

/// The Seq-aligns of the results `hit_lists` that NCBI's prefetch counts against
/// `PRE_FETCH_SEQS_LIMIT` (`shared::prefetch_off`): one for each HSP of a `gapped` search, one
/// for each subject of an ungapped one (`shared::subject_seq_aligns`).
/// The query batches of a call before a batch's prefetch that the loop holds
/// (`shared::LoadedBefore`, read by `BlastnDatabase::loaded_subjects`): their final hit lists by
/// query (`hits`), the queries of each batch (`spans`; those past `hits` are not held), the
/// `PRE_FETCH_SEQS_LIMIT` read where it is made (`limit`, `shared::prefetch_seqs_limit`), and which
/// rows of the first format read a subject where a batch's prefetch is off (`rows`).
pub(super) type LoadedBefore<'a> = shared::LoadedBefore<'a, Option<BlastnHitList>>;

pub(super) fn seq_aligns_of(hit_lists: &[Option<BlastnHitList>], gapped: bool) -> usize {
    seq_align_lists(hit_lists)
        .map(|hsp_list| shared::subject_seq_aligns(hsp_list.hsps.len(), gapped))
        .sum()
}

/// The HSP lists of the final hit lists `hit_lists` (by query) that make Seq-aligns, in the
/// reports' order: the one walk of them for the count of the batches' prefetch (`seq_aligns_of`)
/// and the reads of the `-subject` records in NCBI's order (`db_subject::SeqAlignReads`,
/// `run::write_reports_untimed`).
pub(super) fn seq_align_lists(
    hit_lists: &[Option<BlastnHitList>],
) -> impl Iterator<Item = &BlastnHspList> {
    hit_lists.iter().flat_map(shown_lists)
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:728-753 (cited at
// `common::database::prefetch_may_be_off`: `s_PreFetchSeqs` counts the Seq-aligns of one batch's
// results against `PRE_FETCH_SEQS_LIMIT`)
/// Whether the batch of each query of `hit_lists` (final hit lists by query) prefetches
/// (`shared::BatchPrefetch::of`): `batches` are the queries of each batch, numbered from `first`
/// (the query of `hit_lists[0]`), `seq_aligns_of` counts a batch's Seq-aligns (`gapped`), and a
/// batch's prefetch fails where one of its subjects' lookup throws on the id (`titles`; `None`
/// for `-subject`'s records, whose lookups never throw, `ParsedSubject::of_record`) and the
/// batch's scope does not find it as a query (`seen`, numbered as `hit_lists`: the query of
/// `hit_lists[r]` is its query `r`; `shared::BatchPrefetch::prefetch_fails_in`). The one
/// producer of the prefetch that the reports' loads read (`hit_loads`; `reported_subjects`; the
/// run loop's reads of a batch, one batch with `batches` empty) and of the batches of the
/// refusal of the records that NCBI's scope finds one for the other (`run::write_reports`).
pub(super) fn batches_prefetch(
    format: shared::PrefetchFormat,
    (hit_lists, titles): (&[Option<BlastnHitList>], Option<&DatabaseTitles>),
    (first, seen): (usize, crate::report::query_bioseq::FoundFrom<'_>),
    batches: &[std::ops::Range<usize>],
    gapped: bool,
) -> shared::BatchPrefetch {
    shared::BatchPrefetch::of(
        format,
        hit_lists.len(),
        first,
        batches,
        |span| seq_aligns_of(&hit_lists[span], gapped),
        |span: std::ops::Range<usize>| {
            shared::BatchPrefetch::prefetch_fails_in(
                hit_lists[span.clone()]
                    .iter()
                    .flatten()
                    .flat_map(|hit_list| hit_list.hsplist_array.iter())
                    .filter(|hsp_list| !hsp_list.hsps.is_empty())
                    .map(|hsp_list| {
                        (
                            hsp_list.oid,
                            titles.and_then(|titles| titled_parsed(titles, hsp_list.oid as usize)),
                        )
                    }),
                std::convert::identity,
                &shared::PrefetchQueries::of_finds(seen, span),
            )
        },
    )
}

/// The database sequences that the reports show, by rank (`reported_subjects`).
pub(super) struct ReportedSubjects {
    /// The ordinal id of each rank, ascending.
    pub(super) ordinals: Vec<u32>,
    /// The record of each rank: the id `gnl|BL_ORD_ID|n` and the stored title (a sequence with
    /// parsed Seq-ids: the title of its first definition line), without letters.
    pub(super) records: Vec<FastaRecord>,
    /// When the reports show letters, the stored data of each rank (`reported_store`): its
    /// 2-bit data and ambiguity runs, from which a report makes the letters of the ranges it
    /// shows (`SubjectLetters`), not the letters of the whole sequence.
    pub(super) stores: Option<Vec<PackedNucleotide>>,
    /// The ranks, ascending, whose record and letters are those of another sequence that the
    /// writers write for them (`shared::ShownHolders`, line DBID hr-2): `stores` holds that
    /// sequence's letters.
    pub(super) held: Vec<u32>,
    /// The sequences with parsed Seq-ids by rank (empty when none is reported): their ids and
    /// titles come from their definition lines (`report::db_subject`).
    pub(super) parsed: Vec<Option<Arc<ParsedSubject>>>,
    /// The names of the sources from which NCBI makes the empty stored titles of the others, by
    /// rank (`shared::StoredTitle::source`; empty when none has one).
    pub(super) sources: Vec<crate::report::defline::SourceTaxname>,
    /// What the XML2 and JSON reports do at each subject's `Hit`, by rank (`hit_loads`, the one
    /// answer: a `Hit` whose lookup throws, a subject that no report loads), which the refusals,
    /// the names and the taxonomy reads take.
    pub(super) loads: HitLoads,
}

/// The hit lists of `hit_list` that the reports show (its first `hsplist_count`).
fn shown_lists(hit_list: &Option<BlastnHitList>) -> &[BlastnHspList] {
    hit_list.as_ref().map_or(&[][..], |hit_list| {
        &hit_list.hsplist_array[..hit_list.hsplist_count.min(hit_list.hsplist_array.len())]
    })
}

/// The most identities of an HSP of `hsp_list` (the Seq-align's `num_ident`), which tells whether
/// a row of `nident` alone reads its subject (`SubjectFetch::WithIdentities`).
fn most_identities(hsp_list: &BlastnHspList) -> usize {
    hsp_list
        .hsps
        .iter()
        .map(|hsp| hsp.num_ident)
        .max()
        .unwrap_or(0)
}

/// What a pairwise report (outfmt 0 to 4) of the hit lists `hit_lists` reads, by the key that
/// `hit_lists` names the subjects by (`QueryGroup::read_order` of the HSPs as the writer reads
/// them, `reading`; `parsed` gives the subject with parsed Seq-ids of a key, which joins the hit
/// before as NCBI joins it before the sort and in the reread after it,
/// `db_subject::read_joins`). The rows that the writer reads are these HSPs
/// (`pairwise::Rows::list`: shifted to the records of a ranged query by `query_offset`, with the
/// run's `ungapped` flag deciding whether a negative Seq-align start is lifted by `-query_loc` or
/// stays class N with an unsigned `TSeqPos` range; the rows name the subjects by rank, in the order
/// of the ordinal ids).
pub(super) fn pairwise_read_order<'p>(
    hit_lists: &[Option<BlastnHitList>],
    query_offset: impl Fn(usize) -> usize,
    ungapped: bool,
    reading: crate::report::pairwise::PairwiseReading,
    parsed: impl Fn(u32) -> Option<&'p ParsedSubject>,
) -> crate::report::db_subject::PairwiseReads {
    crate::report::x_pairwise_par::QueryGroup::read_order(
        pairwise_hsps(hit_lists, query_offset),
        |&(hsp, offset)| {
            crate::algorithm::blastn::left_of_query::blastn_hsp_scores(hsp, offset, ungapped)
        },
        crate::report::db_subject::read_joins(&parsed),
        crate::report::x_pairwise_par::SortReread::BY_SUBJECTS,
        reading,
        false,
        None,
    )
}

/// The HSPs of the hit lists `hit_lists` that a pairwise report reads, in the order of its rows,
/// each with the key of its subject and the `-query_loc` offset of its query (`query_offset`):
/// those of `pairwise_read_order`.
fn pairwise_hsps(
    hit_lists: &[Option<BlastnHitList>],
    query_offset: impl Fn(usize) -> usize,
) -> impl Iterator<Item = (u32, (&crate::algorithm::blastn::hsp::BlastnHsp, usize))> {
    hit_lists
        .iter()
        .enumerate()
        .flat_map(move |(query, hit_list)| {
            let offset = query_offset(query);
            shown_lists(hit_list)
                .iter()
                .filter(|hsp_list| !hsp_list.hsps.is_empty())
                .flat_map(move |hsp_list| {
                    hsp_list
                        .hsps
                        .iter()
                        .map(move |hsp| (hsp_list.oid, (hsp, offset)))
                })
        })
}

/// The subjects of the query report of `hit_list` for `HitLoads::of_call` where the run's formats
/// are pairwise (`pairwise`: how its report reads them, with `after` a pairwise one): the
/// report's reads (`pairwise_read_order`, with `query_offset` and `ungapped` matching the
/// writer). `None` otherwise (the HSP lists' order).
fn pairwise_keys<'p>(
    hit_list: &Option<BlastnHitList>,
    query_offset: usize,
    ungapped: bool,
    after: crate::report::db_subject::FormatThrow,
    pairwise: Option<crate::report::pairwise::PairwiseReading>,
    parsed: impl Fn(u32) -> Option<&'p ParsedSubject>,
) -> Option<crate::report::db_subject::ReportKeys> {
    let reading = pairwise.filter(|_| after.run().is_some_and(|run| run.after.is_pairwise()))?;
    Some(crate::report::db_subject::ReportKeys::Pairwise(
        pairwise_read_order(
            std::slice::from_ref(hit_list),
            |_| query_offset,
            ungapped,
            reading,
            parsed,
        ),
    ))
}

/// The subjects of the reports of `hit_lists` (report `r` of the call's query `first + r`) whose
/// Seq-align id the scope of the query's batch finds as a query (`seen`,
/// `FoundFrom::hides_ordinal`), by report and ordinal id: the walk leaves them out of its loads
/// (`CallReads::found`). Empty where no reported subject is found (one test).
fn found_keys(
    seen: crate::report::query_bioseq::FoundFrom<'_>,
    hit_lists: &[Option<BlastnHitList>],
    first: usize,
) -> std::collections::HashSet<(usize, usize)> {
    let mut found = std::collections::HashSet::new();
    if !seen.any() {
        return found;
    }
    for (report, hit_list) in hit_lists.iter().enumerate() {
        for hsp_list in hit_list.iter().flat_map(|list| &list.hsplist_array) {
            if seen.hides_ordinal([first + report], hsp_list.oid) {
                found.insert((report, hsp_list.oid as usize));
            }
        }
    }
    found
}

/// What the reports of `hit_lists` load where their batch's reports load one by one
/// (`RunLoads::loads` of those reports alone, by ordinal id, after the reports before them in the
/// run, `run`): the subjects of its reads one by one (`DatabaseTitles`' texts of a batch whose
/// prefetch is off or fails, `prefetch_fails`: after the failed prefetch, which may have loaded
/// the batch's other subjects, `ReportRead::prefetch_fails`), not one whose load throws, nor one
/// that no report reaches after it. `pairwise`: how a pairwise report reads them
/// (`pairwise_keys`, with `placements` from `first_query` and `ungapped`); `before`: the loads of
/// the run's record and of the calls before
/// (`RunLoads::loads`), whose last report is of the batch that `before` names
/// (`TaxdbRun::loads_before`), in whose scope these reports read; `seen`: the call's found
/// subjects, which the walk leaves out (`found_keys`). The lines of a holder that no report names
/// are read from `db` (`shared::holder_lines`).
fn report_loads(
    (run, db, seen): (
        &crate::report::db_subject::RunLoads,
        &SeqDb,
        crate::report::query_bioseq::FoundFrom<'_>,
    ),
    titles: &DatabaseTitles,
    (hit_lists, prefetch_fails): (&[Option<BlastnHitList>], bool),
    (pairwise, before): (
        Option<crate::report::pairwise::PairwiseReading>,
        crate::report::db_subject::LoadsBefore,
    ),
    placements: &crate::blastinput::seq_range::Placements,
    first_query: usize,
    ungapped: bool,
) -> HitLoads {
    let read = crate::report::db_subject::ReportRead {
        one_by_one: true,
        batch: before.batch(),
        prefetch_fails,
    };
    run.loads(
        (
            before,
            found_keys(seen, hit_lists, first_query),
            &|holder| shared::holder_lines(db, holder),
        ),
        hit_lists.iter().enumerate().map(|(query, hit_list)| {
            let parsed = |oid: u32| titled_parsed(titles, oid as usize);
            let keys = pairwise_keys(
                hit_list,
                placements.offset(first_query + query),
                ungapped,
                run.answer(),
                pairwise,
                parsed,
            )
            .unwrap_or_else(|| {
                crate::report::db_subject::ReportKeys::Entries(
                    shown_lists(hit_list)
                        .iter()
                        .map(|hsp_list| {
                            (!hsp_list.hsps.is_empty()).then_some(hsp_list.oid as usize)
                        })
                        .collect(),
                )
            });
            (read, keys)
        }),
        |ordinal| titled_parsed(titles, ordinal),
        |report, list| most_identities(&shown_lists(&hit_lists[report])[list]),
    )
}

/// The fetches of the query batches of a run whose first format reads the subjects one by one
/// where `PRE_FETCH_SEQS_LIMIT` turns a batch's prefetch off (`shared::prefetch_off`), and the
/// open of the taxonomy database by the rows of a batch (`rows_open`).
pub(super) struct QueryFetches<'a> {
    pub(super) database: &'a BlastnDatabase,
    pub(super) titles: &'a DatabaseTitles,
    /// The run's record of the loads after a throw (`report_loads`).
    pub(super) run: &'a crate::report::db_subject::RunLoads,
    /// The run's found subjects in the call's numbering (`report_loads`, `found_keys`).
    pub(super) seen: crate::report::query_bioseq::FoundFrom<'a>,
    /// Whether the first format writes the texts where it reads each subject
    /// (`ReportFormat::places_subject_reads`), else with the query's warnings.
    pub(super) places: bool,
    /// Which rows of the first format look a taxid up themselves (`shared::RowLookups`: a table
    /// with a plural name, `TabularSpec::looks_up_every_taxid`, or the XML2 and JSON `Hit`s), with
    /// `taxdb.bti` found.
    pub(super) rows: shared::RowLookups,
    /// How the run's pairwise reports read the subjects (`pairwise_reading`), for the loads.
    pub(super) pairwise: Option<crate::report::pairwise::PairwiseReading>,
    /// Whether the first format is a pairwise one, which places the texts in the order of its
    /// reads (`places`).
    pub(super) pairwise_first: bool,
    /// Whether the first format joins adjacent copies of the same record into one `Hit`
    /// (`Xml`, `Xml2`, `Json`, `Xml2S`, `JsonS`), reading only the first of the run.
    pub(super) joins_copies: bool,
    /// Whether each HSP is a Seq-align (`seq_aligns_of`) and the search is gapped (`!ungapped`).
    pub(super) gapped: bool,
    /// The `-query_loc` offsets of the run's queries (for `pairwise_read_order`).
    pub(super) placements: &'a crate::blastinput::seq_range::Placements,
}

impl<'a> QueryFetches<'a> {
    /// The fetches whose places and joins are those of the format `report`.
    pub(super) fn of(
        (database, titles): (&'a BlastnDatabase, &'a DatabaseTitles),
        (run, seen): (
            &'a crate::report::db_subject::RunLoads,
            crate::report::query_bioseq::FoundFrom<'a>,
        ),
        report: Option<crate::blastinput::app::ReportFormat>,
        (rows, pairwise): (
            shared::RowLookups,
            Option<crate::report::pairwise::PairwiseReading>,
        ),
        (gapped, placements): (bool, &'a crate::blastinput::seq_range::Placements),
    ) -> Self {
        use crate::blastinput::app::ReportFormat;
        QueryFetches {
            database,
            titles,
            run,
            seen,
            places: report.is_some_and(ReportFormat::places_subject_reads),
            rows,
            pairwise,
            pairwise_first: report
                .and_then(crate::report::pairwise::PairwiseView::of)
                .is_some(),
            joins_copies: report.is_some_and(ReportFormat::joins_adjacent_copies),
            gapped,
            placements,
        }
    }

    /// The open of the taxonomy database by the rows of `hit_lists` that look a taxid up
    /// (`rows`, `shared::RowLookups::open_after_prefetch`): rows of a subject that the reports load
    /// (`loaded`: `HitLoads::loaded` of a query's report that loads one by one; where the batch's
    /// prefetch loads them, every subject but those that the batch's scope finds as a query,
    /// `shared::PrefetchQueries::finds`). A row whose load throws keeps the names of the rows
    /// before and looks nothing up (review 1 of line DBID pfoff-2, H1); the row of a subject that
    /// the scope finds as a query is the query's, which has no taxid and looks nothing up (step 0
    /// of line RG item X7-2a-2).
    pub(super) fn rows_open(
        &self,
        hit_lists: &[Option<BlastnHitList>],
        loaded: impl Fn(&BlastnHspList) -> bool,
    ) -> Result<()> {
        let subjects = hit_lists
            .iter()
            .flatten()
            .flat_map(|hit_list| &hit_list.hsplist_array)
            .filter(|hsp_list| loaded(hsp_list))
            .map(|hsp_list| {
                let parsed = match self.titles.get(&hsp_list.oid) {
                    Some(ReportedHeader::Parsed(subject)) => Some(&**subject),
                    _ => None,
                };
                (hsp_list.oid, parsed)
            });
        self.rows.open_after_prefetch(
            &self.database.db,
            &self.database.taxdb,
            subjects,
            self.database.program,
        )
    }

    /// The fetches of each query of the batch whose final hit lists are `batch` (the query of
    /// `batch[0]` is the run's `first`; `placements` and `query_reads` are numbered from 0 within
    /// the batch, or from `placements_first` when `placements` is the whole run's) where its
    /// reports load one by one, its prefetch off or failed (`prefetch_fails`, after its posts):
    /// each query's report loads the subjects that it shows (`report_loads`, after the reports
    /// before it in the run), where the first format reads them (`fetches`), with the taxonomy
    /// texts of each first read placed by subject in `query_reads` (`places`) or returned for the
    /// query's warnings; then its rows may open the taxonomy database (`rows_open`).
    pub(super) fn batch(
        &self,
        batch: &[Option<BlastnHitList>],
        first: usize,
        placements_first: usize,
        (fetches, prefetch_fails): (bool, bool),
        query_reads: &mut [crate::report::query_warnings::QueryReads],
    ) -> Result<Vec<Vec<u8>>> {
        batch
            .iter()
            .enumerate()
            .map(|(index, hit_list)| {
                let shown = std::slice::from_ref(hit_list);
                // The batch is recorded after its texts here (`BlastnDatabase::note_written`).
                let before = self
                    .database
                    .taxdb
                    .loads_before(crate::report::db_subject::FormatAnswers::FIRST, Some(first));
                let loads = report_loads(
                    (self.run, &self.database.db, self.seen),
                    self.titles,
                    (shown, prefetch_fails),
                    (self.pairwise, before),
                    self.placements,
                    placements_first + index,
                    !self.gapped,
                );
                let mut messages = Vec::new();
                if fetches && seq_aligns_of(shown, self.gapped) > 0 {
                    if self.places {
                        query_reads[index] = self.database.subject_read_texts(
                            self.titles,
                            shown,
                            self.rows,
                            self.pairwise.filter(|_| self.pairwise_first),
                            self.placements,
                            placements_first + index,
                            !self.gapped,
                            &loads,
                            self.joins_copies,
                        )?;
                    } else {
                        messages = self
                            .database
                            .prefetch_messages(self.titles, shown, &loads)?;
                    }
                }
                self.rows_open(shown, |hsp_list| {
                    !hsp_list.hsps.is_empty() && loads.loaded(hsp_list.oid as usize)
                })?;
                Ok(messages)
            })
            .collect()
    }
}

/// Which rows of `format` read the subjects' Bioseqs where a batch's prefetch is off
/// (`TabularSpec::subject_fetch`; every row of a format that is not a field list): what the
/// reports of such a batch load (`shared::batch_loads`).
pub(super) fn format_rows(format: Option<&BlastnOutputFormat>) -> SubjectFetch {
    match format {
        Some(BlastnOutputFormat::CustomTabular(spec)) => {
            spec.subject_fetch(crate::blastinput::app::Program::Blastn)
        }
        _ => SubjectFetch::Every,
    }
}

/// What the formats `output_formats` do after a subject whose lookup throws where its batch's
/// prefetch is off (`FormatThrow::of_formats`, for `hit_loads` and the run's `RunLoads`), with the
/// call's refusal over the `-outfmt` values of its other searches, `others`
/// (`FormatThrow::of_search`, `ReportOutputs::other_outfmts`); `html`: the run has `-html` links
/// (`BlastnArgs::html_links`, which the writers' `PairwiseConfig::html` gets too).
pub(super) fn after_throw(
    output_formats: &[BlastnOutputFormat],
    others: &[&str],
    html: bool,
) -> crate::report::db_subject::FormatThrow {
    crate::report::db_subject::FormatThrow::of_formats(
        output_formats
            .iter()
            .map(|format| format.format_throw(html)),
    )
    .of_search(
        others,
        crate::blastinput::app::Program::Blastn,
        crate::report::archive::options::RequestKind::Blastn,
        html,
    )
}

/// How the pairwise reports of the run's formats `output_formats` read each query's subjects
/// (`QueryGroup::read_order`): as the first pairwise format's view reads them
/// (`PairwiseView::reading` of `-sorthits` and `-sorthsps` `sort` and the run's numbers
/// `counts`; the formats of a run whose loads they make share one view's order,
/// `FormatThrow::and`), with the sort of a later one that reads another
/// (`PairwiseReading::with_later`); `None` without one.
pub(super) fn pairwise_reading(
    output_formats: &[BlastnOutputFormat],
    sort: crate::report::hit_sort::ReportSort,
    counts: crate::blastinput::report_counts::ReportCounts,
) -> Option<crate::report::pairwise::PairwiseReading> {
    output_formats
        .iter()
        .filter_map(|format| match format {
            BlastnOutputFormat::Pairwise(view) => Some(view.reading(sort, counts.shown())),
            _ => None,
        })
        .reduce(crate::report::pairwise::PairwiseReading::with_later)
}

/// Whether every format of `output_formats` writes the same where every load of a subject with a
/// positive taxid throws (`BlastnOutputFormat::unchanged_by_load_throws`, for the batch's
/// prefetch, `shared::PrefetchQueries::where_reports_unchanged_by_load_throws`).
pub(super) fn reports_unchanged_by_load_throws(output_formats: &[BlastnOutputFormat]) -> bool {
    output_formats
        .iter()
        .all(BlastnOutputFormat::unchanged_by_load_throws)
}

/// What the reports of `hit_lists` (final hit lists by query, in the order of the reports; the
/// subjects named by `key`, an ordinal id or a rank) do at each subject's `Hit` (`HitLoads::of_call`,
/// the one answer): `prefetch` tells by query whether its batch loads one by one
/// (`BatchPrefetch::report_read`), `parsed` gives the subject with parsed Seq-ids of a
/// key; the `Hit`s are those that `blast_xml::write_blastn_xml` makes, or the pairwise reports'
/// reads (`pairwise`: how they read them, `pairwise_keys`), after the loads `before`
/// (`HitLoads::of_noted`, with the walk's `m_Ids` for the record of the stream's batch,
/// `BlastnDatabase::note_written`). A subject that the scope of the reporting query's batch finds
/// as a query (`seen`, `FoundFrom::hides_ordinal`) is loaded by none of them
/// (`CallReads::found`); the lines of a holder that no report names are read from `db`
/// (`shared::holder_lines`).
#[allow(clippy::too_many_arguments)]
pub(super) fn hit_loads<'p>(
    hit_lists: &[Option<BlastnHitList>],
    prefetch: &shared::BatchPrefetch,
    (after, pairwise): (
        crate::report::db_subject::FormatThrow,
        Option<crate::report::pairwise::PairwiseReading>,
    ),
    placements: &crate::blastinput::seq_range::Placements,
    ungapped: bool,
    (before, db): (crate::report::db_subject::LoadsBefore, &SeqDb),
    parsed: impl Fn(usize) -> Option<&'p ParsedSubject>,
    seen: crate::report::query_bioseq::FoundFrom<'_>,
) -> (HitLoads, Option<crate::report::db_subject::WalkIds>) {
    let lists = |query: usize| {
        hit_lists[query]
            .as_ref()
            .map_or(&[][..], |hit_list| hit_list.hsplist_array.as_slice())
    };
    let call = crate::report::db_subject::CallReads {
        found: found_keys(seen, hit_lists, 0),
        ..Default::default()
    };
    HitLoads::of_noted(
        before,
        after,
        (0..hit_lists.len()).map(|query| {
            // A batch that prefetches loads every subject, in any order.
            let read = prefetch.report_read(query, 0);
            let one_by_one = read.one_by_one;
            let keys = pairwise_keys(
                &hit_lists[query],
                placements.offset(query),
                ungapped,
                after,
                pairwise.filter(|_| one_by_one),
                |oid| parsed(oid as usize),
            )
            .unwrap_or_else(|| {
                crate::report::db_subject::ReportKeys::Entries(
                    lists(query)
                        .iter()
                        .map(|hsp_list| hsp_list.hsps.first().map(|hsp| hsp.s_idx as usize))
                        .collect(),
                )
            });
            (read, keys)
        }),
        &parsed,
        |query, list| most_identities(&lists(query)[list]),
        (&call, &|holder| shared::holder_lines(db, holder)),
    )
}

/// What NCBI's run reads of each reported subject of the final hit lists `hit_lists` (named by
/// rank; `ordinals`, their ordinal ids, by which the walk `loads` answers), whose batches
/// prefetch as `prefetch` (`shared::RunReads::reads`, for `reported_subjects`, which asks it
/// where a subject may be read by no load): `batches`, the queries of each batch numbered from
/// the call's first query `first` (none where the call is one batch,
/// `run::BatchResults::batches`), which the reads take numbered from the call's first hit list,
/// as the batches' prefetch does (`shared::call_batches`).
#[cold]
#[inline(never)]
fn run_reads(
    loads: &HitLoads,
    prefetch: &shared::BatchPrefetch,
    (batches, first): (&[std::ops::Range<usize>], usize),
    hit_lists: &[Option<BlastnHitList>],
    ordinals: &[u32],
) -> Option<Vec<shared::RankReads>> {
    let spans: Vec<std::ops::Range<usize>> = shared::call_batches(first, hit_lists.len(), batches)
        .map(|(_, span)| span)
        .collect();
    let reports = || {
        (hit_lists.iter().enumerate())
            .filter_map(|(query, hit_list)| Some((query, hit_list.as_ref()?)))
            .flat_map(|(query, hit_list)| {
                (hit_list.hsplist_array.iter())
                    .filter(|hsp_list| !hsp_list.hsps.is_empty())
                    .map(move |hsp_list| (query, hsp_list.oid as usize))
            })
    };
    let key = |rank: usize| ordinals[rank] as usize;
    shared::RunReads::new(loads, prefetch, &spans, key, ordinals.len()).reads(reports)
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1406-1414
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_encoding.c:80-83
// The formatter reads a database sequence from its Bioseq: the stored 2-bit data, or with
// ambiguity codes their NCBI4na values (`x_GetAmbigSeq`'s letters before their mapping to
// BLASTNA). LOSAT keeps the stored 2-bit data and ambiguity runs (`reported_store`), and a
// report writes `NCBI4NA_TO_IUPACNA` of each letter of the ranges it shows (the letters of
// `SequenceBlock::nucleotide_iupac` there). Upper case: a database has no lowercase letters.
/// The reported database sequences of `hit_lists` (the final hit lists of all query
/// batches, after their HSPs of score 0 were dropped): the hit lists name them by rank
/// from here on (the rank grows with the ordinal id, so every comparison that breaks a tie
/// by the ordinal id gives the same order), and their records are made for the reports
/// from `titles`, with their stored data when `letters` (outfmt 0, the hit records and the
/// formats with letters read them; `reported_store`). A reported sequence whose stored title LOSAT
/// does not report as NCBI does is LOSAT's refusal, and so is one with parsed Seq-ids that the
/// reports `shown` do not write as NCBI (`common::database::check_reported_parsed`, and with
/// `shown.joined` `check_joined_hits`; `first_query`: the index of the query of `hit_lists[0]`;
/// `batches`: the queries of each batch, numbered from `first_query`, whose prefetch, where only
/// the prefetch reads a subject, is `batches_prefetch`'s, with the Seq-aligns of a `gapped`
/// search or not; `after`: what the formats do after a subject whose lookup throws
/// (`after_throw`), for the one answer of the reports' loads, `hit_loads`, which the refusals
/// take, with how the pairwise reports read them, `pairwise`, `pairwise_reading`, after the loads
/// of the batches before that the run recorded, `BlastnDatabase::before_batch`, and of the
/// calls before, `shared::TaxdbRun::unrecorded_calls`; the stream's batch is recorded after this
/// walk of its loads, `BlastnDatabase::note_written`; over several batches formats of different
/// scopes refuse what may differ, `FormatThrow::over_batches`, `shared::refuse_found_apart`). The
/// records are made on `pool`
/// (`x_reported_records`). `writers`: the reports as line RG item X7 sorts them
/// (`shared::ShownHolders`).
#[allow(clippy::too_many_arguments)]
pub(super) fn reported_subjects(
    database: &BlastnDatabase,
    titles: &DatabaseTitles,
    hit_lists: &mut [Option<BlastnHitList>],
    letters: bool,
    (shown, format, writers): (
        ParsedShown,
        shared::PrefetchFormat,
        &crate::report::query_bioseq::FoundWriters<'_>,
    ),
    (after, pairwise): (
        crate::report::db_subject::FormatThrow,
        Option<crate::report::pairwise::PairwiseReading>,
    ),
    placements: &crate::blastinput::seq_range::Placements,
    batches: &[std::ops::Range<usize>],
    first_query: usize,
    gapped: bool,
    seen: crate::report::query_bioseq::FoundFrom<'_>,
    pool: Option<&SearchPool<'_>>,
) -> Result<ReportedSubjects> {
    let mut ordinals: Vec<u32> = hit_lists
        .iter()
        .flatten()
        .flat_map(|hit_list| hit_list.hsplist_array.iter())
        .filter(|hsp_list| !hsp_list.hsps.is_empty())
        .map(|hsp_list| hsp_list.oid)
        .collect();
    ordinals.sort_unstable();
    ordinals.dedup();
    // What the batches read of each subject (`prefetch`: a batch whose Seq-aligns outnumber a
    // positive `PRE_FETCH_SEQS_LIMIT` reads nothing of them before its reports, which read
    // them one by one; `shared::BatchReads::shown`); where the prefetch fails, the batch writes
    // NCBI's warning (`BlastnDatabase::batch_prefetch`).
    let prefetch = batches_prefetch(
        format,
        (hit_lists, Some(titles)),
        (first_query, seen),
        batches,
        gapped,
    );
    let reads = prefetch.reads(
        hit_lists
            .iter()
            .enumerate()
            .filter_map(|(query, hit_list)| Some((query, hit_list.as_ref()?)))
            .flat_map(|(query, hit_list)| {
                hit_list
                    .hsplist_array
                    .iter()
                    .filter(|hsp_list| !hsp_list.hsps.is_empty())
                    .map(move |hsp_list| (query, hsp_list.oid))
            }),
    );
    // Whether a report reads the aligned strings, which read the subjects' bases through NCBI's
    // data loader (`shared::LoadedParts`).
    let strings = writers.reads_aligned_rows();
    check_overruns_read(database, hit_lists, &prefetch, strings)?;
    // What the reports do at each subject's `Hit`, by ordinal id (renamed to ranks below).
    let recorded = database
        .written_batch
        .lock()
        .expect("the written batch")
        .before
        .clone()
        .with_calls_before(database.taxdb.unrecorded_calls());
    // Outfmt 5 keeps one scope over the call's batches, another format one for each (a call of both
    // holds every batch: `x_rpt_stream` streams one format alone).
    let after = after.over_batches(batches.len() > 1, shown.scopes_apart);
    let (loads, walk) = hit_loads(
        hit_lists,
        &prefetch,
        (after, pairwise),
        placements,
        !gapped,
        (recorded, &database.db),
        |ordinal| titled_parsed(titles, ordinal),
        seen,
    );
    let reported = (hit_lists.iter().enumerate())
        .filter_map(|(query, hit_list)| Some((query, hit_list.as_ref()?)))
        .flat_map(|(query, hit_list)| {
            (hit_list.hsplist_array.iter())
                .filter(|hsp_list| !hsp_list.hsps.is_empty())
                .map(move |hsp_list| (query, hsp_list.oid))
        });
    shared::refuse_found_apart(
        &database.db,
        reported,
        &loads,
        |ordinal| titled_parsed(titles, ordinal),
        database.program,
    )?;
    // The stream's batch is noted after this walk of its loads, which tells their order and the
    // loads that NCBI's places answered with another sequence; the walk's `m_Ids` goes with the
    // note.
    database.note_written(
        titles,
        hit_lists,
        (&loads.held_loads(0..hit_lists.len()), walk),
        (gapped, format, seen),
    );
    // How the scopes of the queries that report each subject find a query for it (by ordinal id;
    // `FoundFrom::scope_finds`).
    let seen_all: std::collections::HashMap<u32, crate::report::query_bioseq::ScopeFinds> =
        if seen.any() {
            ordinals
                .iter()
                .map(|&ordinal| {
                    let finds = seen.scope_finds(
                        hit_lists
                            .iter()
                            .enumerate()
                            .filter_map(|(query, hit_list)| {
                                hit_list
                                    .as_ref()?
                                    .hsplist_array
                                    .iter()
                                    .any(|hsp_list| {
                                        !hsp_list.hsps.is_empty() && hsp_list.oid == ordinal
                                    })
                                    .then_some(query)
                            }),
                        ordinal,
                    );
                    (ordinal, finds)
                })
                .collect()
        } else {
            std::collections::HashMap::new()
        };
    let rank = |ordinal: u32| -> u32 {
        ordinals
            .binary_search(&ordinal)
            .expect("every reported subject was listed") as u32
    };
    for hit_list in hit_lists.iter_mut().flatten() {
        for hsp_list in &mut hit_list.hsplist_array {
            if hsp_list.hsps.is_empty() {
                continue;
            }
            hsp_list.oid = rank(hsp_list.oid);
            for hsp in &mut hsp_list.hsps {
                hsp.s_idx = rank(hsp.s_idx);
            }
        }
    }
    // What NCBI's run reads of each rank (`shared::RunReads`, the one form of the programs' checks
    // of their reported subjects; line RG-XT item X7-2h-U12, U10G's KNOWN 1 in BLASTN, row
    // `db.runend.bn.src.0`), made before the records, which are checked on the pool, where a
    // subject may be read by no load: every subject is loaded otherwise.
    let rank_reads = loads
        .leaves_unread()
        .then(|| {
            run_reads(
                &loads,
                &prefetch,
                (batches, first_query),
                hit_lists,
                &ordinals,
            )
        })
        .flatten();
    let read_of = |rank: u32| {
        rank_reads
            .as_ref()
            .map_or(shared::RankReads::Loaded, |reads| reads[rank as usize])
    };
    // Before the next batch's Seq-aligns, where the call's reports are one batch's (the report
    // stream's): the loads of the last batch, which `batch_titles` took before this walk. Formats
    // that read nothing of a subject load none that no batch's prefetch reads.
    shared::narrow_title_loads(
        &database.db,
        |ordinal| titled_parsed(titles, ordinal as usize),
        |ordinal| match (&rank_reads, ordinals.binary_search(&ordinal)) {
            (_, Ok(_)) if !reads.shown(shown, ordinal).resolves_subject() => {
                shared::RankReads::SeqAligns
            }
            (Some(reads), Ok(rank)) => reads[rank],
            _ => shared::RankReads::Loaded,
        },
    );
    // Whether `taxdb.bti` is on the search path, looked up at the first sequence with parsed
    // Seq-ids that outfmt 0 shows.
    let taxdb_found = std::sync::OnceLock::new();
    let db = &database.db;
    // The lookups that the batches' loads meet (`shared::PrefetchLookups`): the checks follow
    // the batches' prefetches, each subject's those before the prefetch of its batch.
    let lookups = shared::PrefetchLookups::after_prefetch(&database.taxdb);
    // The holders whose records the writers write for subjects (`shared::ShownHolders`); the rows
    // read a shorter holder's letters to its end (`pairwise::context_rows_into`).
    let holders = shared::ShownHolders::new(
        db,
        (crate::blastinput::app::Program::Blastn, Some(writers)),
        database.program,
        lookups,
    );
    // The parts of the subjects, by rank, that the reports read of their holders.
    let holder_parts = std::sync::OnceLock::<Vec<shared::LoadedParts>>::new();
    let record = |&ordinal: &u32| -> Result<Reported> {
        let header = titles
            .get(&ordinal)
            .with_context(|| format!("database sequence {} has no title read", db.oid(ordinal)))?;
        let (title, subject, source, read) = match header {
            ReportedHeader::Stored(stored) => {
                // As NCBI's run reads the subject (`StoredTitle::check_reported`, TBLASTN's).
                let read = || read_of(rank(ordinal));
                stored.check_reported(db, ordinal, (shown, read), database.program)?;
                (stored.title.clone(), None, stored.source.clone(), ordinal)
            }
            ReportedHeader::Parsed(subject) => {
                let taxdb = shown.pairwise && *taxdb_found.get_or_init(|| db.taxdb_found());
                // As NCBI's run reads the subject (`shared::RankReads`, as TBLASTN's): nothing of
                // one that no batch the run reaches reports, and of one that only its batch's
                // Seq-aligns read, the title they read alone.
                let run_shown = read_of(rank(ordinal)).shown(reads.shown(shown, ordinal));
                let finds = seen_all.get(&ordinal).copied().unwrap_or_default();
                let (load, seen_by_scope) = loads.load_seen(ordinal as usize, finds.every);
                let shown_bioseq = holders.shown(
                    loads.merged(),
                    ordinal as usize,
                    (ordinal, subject),
                    (shown.holder_tables, finds),
                    seen,
                )?;
                let written = crate::report::shown_bioseq::Written::of(
                    shown_bioseq.as_ref(),
                    (ordinal, subject),
                    || load,
                );
                if let Some(shown) = run_shown {
                    shared::check_reported_parsed(
                        db,
                        written.record,
                        shown,
                        written.load,
                        false,
                        taxdb,
                        (
                            written.ordinal,
                            lookups,
                            loads.prefetched_batches(ordinal as usize),
                        ),
                        written.seen_by_scope(seen_by_scope),
                        database.program,
                    )?;
                }
                (
                    written.record.first_title().to_vec(),
                    Some(Arc::clone(written.record)),
                    Default::default(),
                    written.ordinal,
                )
            }
        };
        // The reports read the subject's parts of a holder (`shared::LoadedParts`), whose reads
        // are gathered by rank at the first holder.
        if read != ordinal {
            let parts = holder_parts.get_or_init(|| {
                let mut parts = vec![shared::LoadedParts::default(); ordinals.len()];
                for (rank, read) in x_shown_parts(hit_lists, &prefetch, strings) {
                    parts[rank as usize].merge(read);
                }
                parts
            });
            shared::check_holder_read(db, read, &parts[rank(ordinal) as usize])
                .map_err(|error| database_error(error, database.program))?;
        }
        let store = if letters {
            Some(reported_store(db, read, database.program)?)
        } else {
            None
        };
        let record = FastaRecord {
            // A taxid list's ordinal ids are its included OIDs in order; NCBI prints the OID
            // (line DI-8).
            local_id: db.oid(ordinal).fasta_id(),
            title,
            sequence: Vec::new(),
            warnings: Vec::new(),
            source: Default::default(),
        };
        Ok((record, store, subject, source))
    };
    let made = x_reported_records(&ordinals, pool, &record)?;
    let mut records = Vec::with_capacity(ordinals.len());
    let mut stores = letters.then(|| Vec::with_capacity(ordinals.len()));
    let mut parsed: Vec<Option<Arc<ParsedSubject>>> = Vec::new();
    let mut sources: Vec<crate::report::defline::SourceTaxname> = Vec::new();
    let mut held = Vec::new();
    for (rank, (record, store, subject, source)) in made.into_iter().enumerate() {
        if subject
            .as_deref()
            .and_then(ParsedSubject::database_sequence)
            .is_some_and(|sequence| sequence.ordinal() != ordinals[rank])
        {
            held.push(rank as u32);
        }
        records.push(record);
        if let (Some(stores), Some(store)) = (stores.as_mut(), store) {
            stores.push(store);
        }
        if let Some(subject) = subject {
            if parsed.is_empty() {
                parsed = vec![None; ordinals.len()];
            }
            parsed[rank] = Some(subject);
        }
        shared::keep_source(&mut sources, rank, ordinals.len(), source);
    }
    if shown.joined.any() && !parsed.is_empty() {
        for (query, hit_list) in hit_lists.iter().enumerate() {
            let Some(hit_list) = hit_list else {
                continue;
            };
            let ranks = hit_list
                .hsplist_array
                .iter()
                .filter(|hsp_list| !hsp_list.hsps.is_empty())
                .map(|hsp_list| hsp_list.oid as usize);
            shared::check_joined_hits(
                first_query + query,
                (&loads, query, shown.joined),
                ranks,
                |rank| {
                    Some(shared::ListedRecord {
                        ordinal: ordinals[rank],
                        own: titled_parsed(titles, ordinals[rank] as usize)?,
                        written: parsed[rank].as_deref()?,
                    })
                },
                (pairwise, |reading| {
                    Ok(pairwise_read_order(
                        std::slice::from_ref(&hit_lists[query]),
                        |_| placements.offset(first_query + query),
                        !gapped,
                        reading,
                        |rank| parsed.get(rank as usize).and_then(Option::as_deref),
                    ))
                }),
                (db.oid_map(), database.program),
            )?;
        }
    }
    let loads = loads.renamed(|ordinal| {
        let ordinal = u32::try_from(ordinal).ok()?;
        ordinals.binary_search(&ordinal).ok()
    });
    Ok(ReportedSubjects {
        ordinals,
        records,
        stores,
        held,
        parsed,
        sources,
        loads,
    })
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:716-772
// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_aux.cpp:1110-1153
// NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/cached_sequence.cpp:119-150
/// The reports' reads of the subjects traced on slices whose ambiguity data NCBI's rebuild of the
/// whole sequence reads past (`BlastnDatabase::overruns`): a batch that prefetches
/// (`BatchPrefetch::prefetches`), and the reports that read the aligned strings (`strings`), read
/// each subject's parts (`x_shown_parts`) through NCBI's data loader, whose slices up to the one
/// that holds the last base read (`seqdb::loader_end`) read the data up to their end; a read past
/// them (`AmbiguityReach::reads_past`) is the error of the read (`database_error`).
fn check_overruns_read(
    database: &BlastnDatabase,
    hit_lists: &[Option<BlastnHitList>],
    prefetch: &shared::BatchPrefetch,
    strings: bool,
) -> Result<()> {
    if !database
        .overruns
        .any
        .load(std::sync::atomic::Ordering::Acquire)
    {
        return Ok(());
    }
    for (oid, parts) in x_shown_parts(hit_lists, prefetch, strings) {
        let Some(overrun) = database.overruns.get(oid) else {
            continue;
        };
        let to = parts.to(overrun.length);
        if overrun
            .reach
            .reads_past(crate::seqdb::loader_end(overrun.length, to))
        {
            return Err(shared::database_error_of(&overrun.error, database.program));
        }
    }
    Ok(())
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:677-687
// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:946-956
/// The subjects whose bases the reports read through NCBI's data loader (`check_overruns_read`,
/// and `shared::check_holder_read` of their holders), as `hit_lists` names them, with the parts
/// that each of their lists reads (`shared::LoadedParts`): of the queries whose batch prefetches
/// (`BatchPrefetch::prefetches`), each HSP's subject range, flipped on the query's minus strand
/// (whose Seq-align has the query row on the minus strand and the subject row on the plus
/// strand), and, where a report reads the aligned strings (`strings`), of every query, the range
/// with, on the minus strand, its mirrored bases (the reports reverse a minus-strand Seq-align's
/// rows, so the subject row is on the minus strand).
fn x_shown_parts<'h>(
    hit_lists: &'h [Option<BlastnHitList>],
    prefetch: &'h shared::BatchPrefetch,
    strings: bool,
) -> impl Iterator<Item = (u32, shared::LoadedParts)> + 'h {
    hit_lists
        .iter()
        .enumerate()
        .filter(move |&(query, _)| strings || prefetch.prefetches(query))
        .filter_map(|(query, hit_list)| Some((prefetch.prefetches(query), hit_list.as_ref()?)))
        .flat_map(move |(prefetches, hit_list)| {
            hit_list
                .hsplist_array
                .iter()
                .filter(|hsp_list| !hsp_list.hsps.is_empty())
                .map(move |hsp_list| {
                    let mut parts = shared::LoadedParts::default();
                    for hsp in &hsp_list.hsps {
                        let minus = hsp.query_frame < 0;
                        parts.add(
                            (hsp.internal_s_offset_0, hsp.internal_s_end_0),
                            prefetches.then_some(minus),
                            strings.then_some(minus),
                        );
                    }
                    (hsp_list.oid, parts)
                })
        })
}

// No NCBI counterpart: NCBI's formatter reads the Bioseq of its scope (the references above
// `reported_subjects`); this is the form in which LOSAT holds a reported sequence's data.
/// The stored data of database sequence `ordinal` that a report reads its letters from: its
/// 2-bit data and ambiguity runs (`PackedNucleotide::from_stored`, whose letters are those of
/// `SequenceBlock::nucleotide_iupac`), with the errors of `nucleotide_iupac` in the same order
/// (`SequenceBlock::nucleotide_stored`). The store is the read's buffer cut to the 2-bit data, a
/// quarter of a byte per letter, as `common::database::x_read_nucleotide_store` keeps it: with
/// LOSAT_X_BNMAPPED a buffer of 1 MiB or more is mapped and leaves at the store's drop (it is not
/// given back to `x_mapped::X_BYTES`), and no copy is made in the heap. Where NCBI's data loader
/// gives other letters than the whole sequence's (`PackedNucleotide::loader`: a sequence of more
/// than one slice whose runs' offsets decrease, only a damaged database), the store is the
/// loader's. LOSAT's refusals of a read name `program` (`BlastnDatabase::program`).
fn reported_store(db: &SeqDb, ordinal: u32, program: &str) -> Result<PackedNucleotide> {
    let read_error = |error| database_error(error, program);
    let block = x_read_sequence(db, ordinal).map_err(read_error)?;
    // A sequence whose ambiguity data NCBI's rebuild of the whole sequence reads past is reported
    // only where its traceback and its reports read slices before the reach
    // (`check_overruns_read`); the loader's slices are rebuilt from every entry the data hold.
    let (length, runs, _) = block.nucleotide_stored_reach(0).map_err(read_error)?;
    let packed = block.x_into_nucleotide_packed();
    if crate::utils::x_mapped::x_is_mapped(packed.capacity()) {
        crate::utils::x_mapped::X_BYTES.x_disown(&packed);
    }
    let store = PackedNucleotide::x_from_stored_buffer(packed, length, &runs);
    Ok(store.loader(&runs).unwrap_or(store))
}

/// A reported sequence's record, its stored data (`reported_store`, when the reports show
/// letters) and its parsed Seq-ids (`reported_subjects`).
type Reported = (
    FastaRecord,
    Option<PackedNucleotide>,
    Option<Arc<ParsedSubject>>,
    crate::report::defline::SourceTaxname,
);

// No NCBI counterpart: NCBI's formatters read the sequence of each alignment when they write it.
/// The sequences of a report that one read at a time cost more than a task of the pool.
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
const X_REPORTED_RECORDS_MIN: usize = 64;

/// `record` of each of `ordinals`, in their order, on `pool` while the search's threads wait
/// between the query batches (each batch's report reads its own reported sequences with
/// LOSAT_X_RPTSTREAM); the error of the first one in that order that has one.
fn x_reported_records(
    ordinals: &[u32],
    pool: Option<&SearchPool<'_>>,
    record: &(dyn Fn(&u32) -> Result<Reported> + Sync),
) -> Result<Vec<Reported>> {
    #[cfg(all(
        feature = "parallel",
        any(not(target_arch = "wasm32"), feature = "wasm-threads")
    ))]
    if let Some(pool) = pool.filter(|pool| pool.enabled()) {
        use rayon::prelude::*;
        let made: Vec<_> = pool.install(|| {
            ordinals
                .par_iter()
                .with_min_len(X_REPORTED_RECORDS_MIN)
                .map(record)
                .collect()
        });
        return collect_exact(made.into_iter(), ordinals.len());
    }
    let _ = pool;
    collect_exact(ordinals.iter().map(record), ordinals.len())
}

/// The records of `made` (`len` of them, one for each reported sequence) in one allocation of
/// their number, or the first error: a collect into `Result<Vec<_>>` grows its vector by doubling
/// (its iterator's size hint has no lower bound) and leaves each smaller copy behind in the heap
/// (line DBID ord-hold D-13: 6.8 MB of records for 20,000 subjects went there in four copies).
fn collect_exact(
    made: impl Iterator<Item = Result<Reported>>,
    len: usize,
) -> Result<Vec<Reported>> {
    let mut records = Vec::with_capacity(len);
    for record in made {
        records.push(record?);
    }
    Ok(records)
}

impl ReportedSubjects {
    /// The subject id of the tabular formats (`sseqid`, `sacc`, `saccver`) of every
    /// reported sequence, by rank (`algorithm::common::database::tabular_subject_ids`). A
    /// sequence whose id LOSAT cannot write as NCBI is an error before any format is
    /// written where a tabular report `reads` the subject, else its id is empty; `None` where the
    /// lookup fails (`common::tabular::SubjectId`). The subjects are those of `database`.
    pub(super) fn tabular_subject_ids(
        &self,
        database: &BlastnDatabase,
        reads: bool,
    ) -> Result<Vec<crate::algorithm::common::tabular::SubjectId>> {
        shared::tabular_subject_ids(
            &self.records,
            &self.ordinals,
            database.oid_map(),
            &self.parsed,
            &self.sources,
            false,
            reads,
            database.program,
        )
    }

    /// The reported sequences as the library's records name them (`shared::library_subjects`).
    pub(super) fn library_subjects(
        &self,
        database: &BlastnDatabase,
    ) -> Result<Vec<crate::api::local_blast::ReportedSubject>> {
        shared::library_subjects(
            &database.db,
            &self.records,
            &self.ordinals,
            &self.parsed,
            &self.sources,
            database.program,
        )
    }
}

#[cfg(test)]
#[path = "database_tests.rs"]
mod tests;

#[cfg(test)]
#[path = "database_stage_read_tests.rs"]
mod stage_read_tests;
