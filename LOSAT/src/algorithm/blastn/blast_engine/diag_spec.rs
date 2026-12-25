//! No NCBI counterpart: the one-hit diagonal hash of a chunk searched without the history of
//! NCBI's one-thread table, and the check in ordinal order that gives that table's decisions.
//!
//! NCBI's one-thread search keeps one diagonal hash for every chunk of every subject, in ordinal
//! order (blast_extend.c:174-182: the offset moves on by the chunk's length and the window, and
//! the table is emptied only when the offset reaches a quarter of the largest 4-byte integer). A
//! thread of a parallel search does not know what that table holds when its chunk starts. What
//! follows shows what it does hold that can change a decision, how a thread searches a chunk
//! without knowing it, and how the hand-over in ordinal order turns that search into the
//! one-thread one (or finds that it cannot, and the chunk is searched again on the one-thread
//! table, `begin_exact`).
//!
//! One-hit decisions (window 0; na_ungapped.c:798-944, LOSAT's folds `na_scan.rs`,
//! `pair_extend.rs`, `x_pair_seed.rs`, `x_pair_seed_na.rs`, which take the same steps). A hit on
//! diagonal `d` at `s_off_pos` (offset included) reads the cell of `d` (na_ungapped.c:833-836:
//! the first cell of `d` in the chain of its bucket, `DiagHashTable::retrieve`) and is rejected
//! when `s_off_pos < level` (na_ungapped.c:839). A hit that is not rejected is masked (no insert,
//! na_ungapped.c:886-891), or inserts a level, a length and a flag (na_ungapped.c:939-941) that
//! depend on the hit and the sequences only (the word's mask test and the ungapped extension read
//! no table). The insert's window is `1 - word_length` (`diag_hash_insert_window`, below 0), and
//! the level it writes is at least `s_off_pos` (the word's end, or the end of the ungapped
//! extension that holds the word). So the table decides only which hits are rejected: the hits a
//! chunk's scan hands to the table, their order and what each one writes do not depend on it.
//! Every one-hit path above reads the table only through that rejection (the bound of
//! LOSAT_X_DIAGLV, `x_diag_lv.rs`, skips a walk whose cells could not reject the hit, so it gives
//! the same rejection).
//!
//! 1. Buckets are independent: a hit reads and writes only the bucket of its diagonal (one hit
//!    reads no other diagonal: na_ungapped.c:849-878 run only with two hits). So a bucket's
//!    decisions in a chunk depend only on that bucket's chain at the chunk's start and on the
//!    chunk's hits of that bucket.
//! 2. The cells left by earlier chunks are dead: a level written in an earlier chunk is at most
//!    that chunk's offset plus its length, and the offset has moved on by that length and the
//!    window since, so every hit of this chunk has `s_off_pos` at least that level. Such a cell
//!    rejects no hit (as no cell: `last_hit` 0 rejects none either), and every insert of the chunk
//!    finds it stale (`s_off - level >= 0 > 1 - word_length`; run.rs `insert_inl`,
//!    na_ungapped.c:418-420). So at a chunk's start only the number of cells of each bucket's chain
//!    matters (`ChainLengths`), not what they hold.
//! 3. The dead cells stay behind the chunk's cells: an insert writes the first cell of its
//!    diagonal or the first stale cell (na_ungapped.c:407-425, run.rs `insert_inl`), and makes a
//!    new cell at the head only when there is none (na_ungapped.c:437-447). A dead cell is always
//!    writable, so an insert that reaches the dead cells writes the first of them, and makes a cell
//!    only when none is left. With `L` dead cells in a bucket, the chunk's `k`-th cell that is made
//!    (a walk that finds no writable cell among the chunk's cells) takes the `k`-th dead cell while
//!    `k <= L`, and goes to the head after: the chain is the cells made after the `L`-th, newest
//!    first, then the first `L` cells made, in the order they were made, then the dead cells left.
//! 4. The levels of one diagonal's cells never increase along a chain, whatever the order of the
//!    cells: an insert of `d` writes the first writable cell, every cell of `d` is writable, so it
//!    writes a cell before every other cell of `d`, with a level at least its `s_off_pos`, which is
//!    at least the level of the first cell of `d` (the hit was not rejected). A cell of `d` is made
//!    only when there is none. So the cell of `d` that a hit reads holds the largest level of the
//!    cells of `d`: what a hit reads depends on the cells' contents, not on their order.
//!
//! The search without the history (`begin_spec`): the chains start empty and a cell that is made
//! goes to the TAIL (`insert_spec`), so each chain is in the order its cells were made (rank 1 at
//! the head). This is the one-thread chain of item 3 for any `L` at least the cells made. Per
//! bucket it counts the cells made (`made`) and `reach`: the largest rank of the last writable
//! cell of an insert that had two writable cells or more (in the runs of 5 that count).
//!
//! The check (`ChainLengths::take`), per bucket with `L` dead cells in the one-thread table:
//! - `reach <= L`: the one-thread search writes the same cells and makes cells at the same
//!   inserts. By induction over the bucket's inserts, both chains hold the same cells by rank, in
//!   the orders of item 3 (one-thread) and of the ranks (here). An insert with no writable cell
//!   makes a cell in both. One with one writable cell writes it in both. One with two or more has
//!   its last at rank at most `reach <= L`, so all of them are among the first `L` ranks, which the
//!   one-thread chain holds in rank order after the newer cells, none of which is writable: it
//!   writes the one of least rank, as here. The contents being equal, every hit reads the same
//!   level (item 4) and gets the same decision. The one-thread chain then has `max(L, made)` cells.
//! - `reach > L`: the bucket's logged hits and inserts are replayed on the one-thread chain (item
//!   3 with `L` dead cells, `replay`). If every hit gets the decision it got here, the chunk's
//!   decisions in this bucket are the one-thread ones (the inserts are the same, as said above),
//!   and the one-thread chain has the replay's length. If one does not, the chunk's decisions are
//!   not the one-thread ones (`Flip`): it is searched again on the one-thread table
//!   (`begin_exact`: `L` dead cells per bucket, NCBI's form), and that table gives the lengths
//!   after it (`ChainLengths::take_table`).
//!
//! 5. A bucket's hits fall into runs: a run ends before a hit at least a word's length past every
//!    level written in the bucket. A word starts less than its length before its scan position, so
//!    when the scan does not step back every later hit is past those levels too, and every cell of
//!    the bucket is dead for the rest of the chunk, as at the chunk's start (item 2). So each run
//!    starts from a chain of dead cells: `n` here (the cells made so far, in the order of their
//!    ranks) and `max(L, n)` in the one-thread table, and the check above holds for the run with
//!    `max(L, n)` for `L`: the `n` dead cells here are the first `n` of its chain by rank. A run whose
//!    reach is at most its `n` passes for every `L`: it is neither counted in `reach` nor kept in the
//!    log. A run that counts makes cells past its `n`, so a bucket has at most as many of them as it
//!    makes cells, usually its first ones; the replay starts each from `max(L, n)` dead cells, `L`
//!    being the length after the run before. A later hit below a closed run's levels (a scan that
//!    steps back, over soft masks stored out of order) breaks the argument: the bucket then has
//!    the largest reach and no operations, so the chunk is searched again.
//!
//! The log is bounded per job, a job being what a worker hands over together: a database sequence
//! or a subject with all its chunks, or a task of a long subject's chunk batch (one chunk, or the
//! hard ranges that a job of `batch_jobs` holds). `LOG_OPERATIONS` is the most operations that the
//! job's chunks and the open chunk hold. A run may be handed over without its operations, and
//! `bare` is the largest reach of such runs of a bucket: the check passes them when `bare <= L`
//! (each of them passes, and the runs that have operations are replayed), and else has nothing to
//! replay, and the chunk is searched again as one whose decisions differ. Two kinds of run that
//! count leave their operations out:
//! - a run that finds the log full;
//! - a run whose reach is at most the cells that an earlier chunk of the job made in the bucket
//!   (`floor`): `L` is at least that at the chunk's start, unless the table was emptied or that chunk
//!   was searched again in between (then `bare <= L` can fail, and the chunk is searched again).
//!   So the later chunks of a long sequence add operations only where a bucket's reach grows.
//!
//! Repeats need these bounds: every pair of copies gives hits that the table rejects, which save
//! nothing, on many diagonals of a bucket at one place of the subject. Interspersed repeats are runs
//! of their own; one long tandem array is one run.
//!
//! The memory it takes, beside the chains: an operation is 20 bytes and a bucket's record 24. A
//! worker's open log is at most `LOG_OPERATIONS` operations, at most twice that in its vectors'
//! capacities (2.5 MiB), and it keeps `KEPT_CAPACITY` operations for each bucket (0.6 MiB). A job
//! hands over at most `LOG_OPERATIONS` operations (1.25 MiB) and, for each of its chunks or hard
//! ranges, a record for each bucket that its hits touched (at most 512, 12 KiB; the records are not
//! part of the bound: a chunk of 5,000,000 letters adds 12 KiB at most, and hard ranges so short
//! and so dense in hits that each touches every bucket add 12 KiB each). What waits for the
//! hand-over is then, at worst:
//! - a database: within the bound that the waiting blocks have (`x_waiting_bytes` counts it);
//! - a subject set: 1.25 MiB and the records for each of the 64 subjects per thread that can wait
//!   (`X_BNSTREAM_SUBJECTS_PER_THREAD`): 81 MiB per thread when subjects of one chunk all fill
//!   their logs while the first of them is still searched;
//! - a long subject: 1.25 MiB and the records for each job of a batch (two per thread).
//!
//! Buckets the chunk does not touch keep their length. When the one-thread offset reaches a
//! quarter of the largest 4-byte integer at a chunk's end the table is emptied
//! (blast_extend.c:174-179, run.rs `advance_diag_table_offset`): every length is 0 again
//! (`ChainLengths::end_chunk`, which follows the one-thread offset from the chunks' lengths in
//! ordinal order).
//!
//! A search again repeats what the first search did besides its hits: the counters are taken back
//! (`take_back`), LOSAT_TIMING's times keep both searches (both took their time), and the lines of
//! the trace, of `-verbose` and of LOSAT_DEBUG_BLASTN are written by both. An error that the first
//! search recorded in the batch (a full hit list, a refused chunk merge, a sequence that a fetch
//! excluded) stays recorded.
//!
//! Where it is used: the sequences of a database and the subjects of a subject set that the pool's
//! workers search (`subject_passes.rs`, `OrdinalOwner`), and the chunk batches of a long subject
//! (`prelim_subject.rs`, `collect_subject_prelim`); a worker's long sequence hands its chunk
//! batches' chunks over with its own (`append_spec_chunks`). The strips folds that share a chunk's
//! pairs by bucket (`x_pair_seed_part.rs`) never see a table without the history: they run only for
//! a subject's owner outside the pool's tasks (`one_subject_owner`), whose table has it. A window
//! below 0 has its own table (`neg_window.rs`) and is always searched on one thread (`run.rs`
//! `search`), so that table has the one-thread history.
//!
//! Two-hit tables (a window above 0: dc-megablast, and any contiguous word with `-window_size`)
//! do not use this when the scan ranges of the chunk ascend: which stale cell an insert writes then
//! changes no saved hit. A word is found by a lookup word that can be shorter: call the letters it
//! is longer by its lead. It starts at most its lead before its scan position, so a word scanned
//! after another one starts at most a lead before the other's scan position. An insert takes a cell
//! when the cell's level is before the insert's scan position by more than the window, one letter
//! and a slack, the smaller of the scan range and the window less a word's length
//! (na_ungapped.c:823, 418, 939-941):
//! - A window of a word's length or more: the slack is not negative, so a stale cell's level is
//!   more than a window and a letter before the insert, and before the start of every later word
//!   by more than that less a lead. Read by the later word it is as no cell: its level is not
//!   after the word's start, so it does not reject the word; the word's end is more than a window
//!   after its level, so the word is out of its window; and it is too old for a neighbouring
//!   diagonal. So every stale cell is dead for the rest of the chunk.
//! - A window below a word's length: no neighbouring diagonal is read, every word that is not
//!   rejected is out of the window of its cell, and only a word followed by a second one (twice
//!   its letters match) is extended (`s_TypeOfWord`). A cell that rejects such a word has its
//!   level at the end of the second word or after, or it was left by a word of the same run of
//!   matches whose extension stayed below the cutoff. The first is not stale for an insert whose
//!   scan position is at most a lead after the rejected word's start; without the second the word
//!   is extended to the same segment, below the cutoff again: one more extension, no hit.
//!
//! A cell of an earlier chunk that is not stale at the chunk's start decides as no cell too: its
//! level is at most the offset less the window.
//!
//! The exception is a database whose soft masks (`-db_soft_mask`) are stored out of order: a
//! chunk's scan ranges are the complement of its masks in their stored order and can step back
//! (`x_pair_seed_disc.rs` `latest_ranges_ascend`). After such a step a cell that was stale can
//! reject a word, and which cells are left depends on the chains' lengths, as with one hit. A
//! two-hit search of such a chunk by a pool's worker can therefore still differ from the
//! one-thread one; nothing here checks it. (With one hit no step above needs ascending ranges.)

use super::{DiagHashTable, DIAGHASH_NUM_BUCKETS};

/// The bucket of a diagonal (na_ungapped.c:368, 403; run.rs `retrieve`, `insert_inl`).
#[inline(always)]
pub(super) fn bucket_of(diag: i32) -> usize {
    ((diag as u32).wrapping_mul(0x9E370001) % DIAGHASH_NUM_BUCKETS as u32) as usize
}

/// A dead cell of the one-thread table (`begin_exact`): no hit has this diagonal (a diagonal is a
/// subject offset minus a query offset), and its level is stale for every insert of a chunk
/// (offsets stay below `i32::MAX / 4` plus a chunk's length and window).
const DEAD_DIAG: i32 = i32::MIN;
const DEAD_LEVEL: i32 = i32::MIN / 2;

/// One table operation of a chunk searched without the history, in the order of the search.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum Op {
    /// A hit read diagonal `diag` at `s_off_pos`; `rejected`: the table rejected it.
    Hit {
        diag: i32,
        s_off_pos: i32,
        rejected: bool,
    },
    /// An insert of `level` on `diag` by a hit at `s_off` with the insert's window.
    Insert {
        diag: i32,
        level: i32,
        s_off: i32,
        window_size: i32,
    },
    /// The start of a run whose bucket had made `cells` cells, all dead (module doc, item 5).
    Run { cells: u32 },
}

/// A bucket of a table searched without the history.
#[derive(Clone, Debug)]
struct SpecBucket {
    /// The last cell of its chain (0: none), the cells the chunk made, its reach over the runs that
    /// count, and over those of them whose operations are not handed over (`u32::MAX`: the scan
    /// stepped back into a closed run).
    tail: u32,
    made: u32,
    reach: u32,
    bare: u32,
    /// The open run: the cells made before it, its reach, and whether an operation of it is not
    /// in the log (the log was full).
    run_made: u32,
    run_reach: u32,
    run_unlogged: bool,
    /// The largest level written in the chunk, and at the end of the last closed run.
    max_level: i32,
    closed_level: i32,
    /// Whether the chunk touched it.
    seen: bool,
    /// The operations of the runs that are kept (the first `kept`) and of the open run.
    kept: usize,
    ops: Vec<Op>,
}

impl SpecBucket {
    fn new() -> Self {
        Self {
            tail: 0,
            made: 0,
            reach: 0,
            bare: 0,
            run_made: 0,
            run_reach: 0,
            run_unlogged: false,
            max_level: i32::MIN,
            closed_level: i32::MIN,
            seen: false,
            kept: 0,
            ops: Vec::new(),
        }
    }

    /// Drops the operations after the first `len`, and returns how many.
    fn truncate(&mut self, len: usize) -> usize {
        let dropped = self.ops.len() - len;
        self.ops.truncate(len);
        if self.ops.capacity() > KEPT_CAPACITY {
            self.ops.shrink_to(KEPT_CAPACITY.max(2 * len));
        }
        dropped
    }

    /// A hit below a closed run's levels: the bucket passes no check (module doc, item 5). Returns
    /// how many operations left the log.
    fn stepped_back(&mut self) -> usize {
        self.reach = u32::MAX;
        self.bare = u32::MAX;
        self.kept = 0;
        self.truncate(0)
    }

    /// The end of the open run. It counts when its reach is above the cells it started with, and
    /// its operations are then kept when they are all in the log and its reach is above `floor`,
    /// the cells that an earlier chunk of the job made in the bucket. Returns how many operations
    /// left the log.
    fn close_run(&mut self, floor: u32) -> usize {
        let counts = self.run_reach > self.run_made;
        if counts {
            self.reach = self.reach.max(self.run_reach);
        }
        let dropped = if counts && !self.run_unlogged && self.run_reach > floor {
            self.kept = self.ops.len();
            0
        } else {
            if counts {
                self.bare = self.bare.max(self.run_reach);
            }
            self.truncate(self.kept)
        };
        self.run_made = self.made;
        self.run_reach = 0;
        self.run_unlogged = false;
        self.closed_level = self.max_level;
        dropped
    }
}

/// The operations a job's log holds at most (module doc): 1.25 MiB. It sizes the form and changes
/// no result: a run that does not fit is checked without its operations. In ref_prok_rep_genomes
/// searched with 200 draft contigs, 149,291 chunks had operations, 17,372,939 in all (116 per
/// chunk), and only 512 of the chunks had a bucket (1,743 buckets) whose reach was above its
/// one-thread length, the only case that reads the log.
pub(super) const LOG_OPERATIONS: usize = 1 << 16;

/// The capacity a bucket's log keeps when its operations are dropped.
const KEPT_CAPACITY: usize = 64;

/// The state of a table searched without the history (`DiagHashTable::spec`).
pub(super) struct Spec {
    buckets: Vec<SpecBucket>,
    /// The buckets the chunk touched.
    touched: Vec<u16>,
    /// The operations in the buckets' logs, and those of the job's chunks before (at most
    /// `LOG_OPERATIONS` together).
    logged: usize,
    waiting: usize,
    /// The most cells that one of the job's chunks before made in each bucket.
    floor: Vec<u32>,
    /// The word's length (`1 - window_size` of the inserts, module doc).
    word: i32,
    /// What the chunk added to the search's counters, which a search again would count a second
    /// time.
    counts: ChunkCounts,
    /// What each chunk searched since the last `take_spec_chunks` hands over, in the order of the
    /// search.
    chunks: Vec<ChunkEnd>,
}

impl Spec {
    fn new() -> Self {
        Self {
            buckets: vec![SpecBucket::new(); DIAGHASH_NUM_BUCKETS],
            touched: Vec::new(),
            logged: 0,
            waiting: 0,
            floor: vec![0; DIAGHASH_NUM_BUCKETS],
            word: 0,
            counts: ChunkCounts::default(),
            chunks: Vec::new(),
        }
    }

    #[inline(always)]
    fn see(&mut self, bucket: usize) {
        if !self.buckets[bucket].seen {
            self.buckets[bucket].seen = true;
            self.touched.push(bucket as u16);
        }
    }

    /// Logs an operation of the bucket's open run, or notes that the log is full.
    #[inline(always)]
    fn log(&mut self, bucket: usize, op: Op) {
        let b = &mut self.buckets[bucket];
        if b.run_unlogged || b.bare == u32::MAX {
            return;
        }
        // A run's first operation comes after its start.
        let starts = b.ops.len() == b.kept;
        if self.waiting + self.logged + usize::from(starts) < LOG_OPERATIONS {
            if starts {
                b.ops.push(Op::Run { cells: b.run_made });
                self.logged += 1;
            }
            b.ops.push(op);
            self.logged += 1;
        } else {
            b.run_unlogged = true;
            self.logged -= b.truncate(b.kept);
        }
    }

    /// A hit of the bucket at `s_off_pos`: ends the open run when it is past every level by a
    /// word's length (module doc, item 5).
    #[inline(always)]
    fn at_hit(&mut self, bucket: usize, s_off_pos: i32) {
        self.see(bucket);
        let b = &mut self.buckets[bucket];
        if s_off_pos < b.closed_level {
            self.logged -= b.stepped_back();
        } else if b.max_level > b.closed_level && s_off_pos >= b.max_level.saturating_add(self.word)
        {
            self.logged -= b.close_run(self.floor[bucket]);
        }
    }

    /// A chunk of the job, searched here or by another table's task, after the job's others.
    fn push_chunk(&mut self, chunk: ChunkEnd) {
        self.waiting += chunk.history.ops.len();
        for b in &chunk.history.buckets {
            let floor = &mut self.floor[b.bucket as usize];
            *floor = (*floor).max(b.made);
        }
        self.chunks.push(chunk);
    }
}

/// What a bucket's search without the history hands over: the cells it made, its reach, the
/// largest reach of its runs without operations (`bare`, module doc; 0: none), and the range of the
/// others' operations in `ChunkHistory::ops`.
#[derive(Clone, Debug, PartialEq, Eq)]
pub(super) struct BucketHistory {
    pub(super) bucket: u16,
    pub(super) made: u32,
    pub(super) reach: u32,
    bare: u32,
    ops_start: u32,
    ops_end: u32,
}

/// What a chunk searched without the history hands over for the check in ordinal order: every
/// bucket it touched (in bucket order), and the operations of the runs that are kept (module doc),
/// grouped by bucket, each bucket's in the order of the search.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub(super) struct ChunkHistory {
    pub(super) buckets: Vec<BucketHistory>,
    ops: Vec<Op>,
}

/// What a chunk added to the search's counters: its ungapped extensions (one per insert in a
/// one-hit search, module doc), its scans and its gapped extensions (LOSAT_TIMING's counts), and
/// the initial hits it saved (`good_init_extends`, which sizes the next query batch).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub(super) struct ChunkCounts {
    pub(super) extended: u64,
    pub(super) saved: u64,
    pub(super) scans: u64,
    pub(super) gapped: u64,
}

/// A chunk searched without the history, in the order of the search: its length (which moves the
/// one-thread offset, `ChainLengths::end_chunk`), what its check needs (empty for a chunk
/// shorter than a word, which no hit reaches), and what it added to the search's counters.
#[derive(Clone, Debug, PartialEq, Eq)]
pub(super) struct ChunkEnd {
    pub(super) len: usize,
    pub(super) history: ChunkHistory,
    pub(super) counts: ChunkCounts,
}

/// The heap bytes it holds.
impl super::database::XWaitingBytes for ChunkEnd {
    fn x_waiting_bytes(&self) -> usize {
        self.history
            .buckets
            .capacity()
            .saturating_mul(std::mem::size_of::<BucketHistory>())
            .saturating_add(
                self.history
                    .ops
                    .capacity()
                    .saturating_mul(std::mem::size_of::<Op>()),
            )
    }
}

/// The check found a decision of the chunk that the one-thread table does not make, or cannot
/// tell without a bucket's log: the chunk is searched again on that table
/// (`DiagHashTable::begin_exact`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) struct Flip;

/// The chain length of each bucket of NCBI's one-thread table between two chunks, and the
/// one-thread offset that decides when that table is emptied.
#[derive(Clone, Debug)]
pub(super) struct ChainLengths {
    len: Vec<u32>,
    offset: i32,
    window: i32,
}

impl ChainLengths {
    /// The lengths of a new table (blast_extend.c:122-134: no cell, the offset at the window).
    pub(super) fn new(window: i32) -> Self {
        Self {
            len: vec![0; DIAGHASH_NUM_BUCKETS],
            offset: window,
            window,
        }
    }

    #[cfg(test)]
    pub(super) fn chain_len(&self, bucket: usize) -> u32 {
        self.len[bucket]
    }

    /// The lengths and the offset of a table searched in ordinal order (NCBI's one-thread table
    /// between two chunks).
    #[cfg(any(
        test,
        all(
            feature = "parallel",
            any(not(target_arch = "wasm32"), feature = "wasm-threads")
        )
    ))]
    pub(super) fn of_table(table: &DiagHashTable) -> Self {
        let mut lengths = Self {
            len: vec![0; DIAGHASH_NUM_BUCKETS],
            offset: table.offset,
            window: table.window,
        };
        lengths.take_table(table);
        lengths
    }

    /// The check of the chunks of a sequence (or of a run of chunks) in ordinal order, each then
    /// ended with its length: `Err(i)` when chunk `i`'s decisions are not the one-thread ones,
    /// with the lengths and the offset at that chunk's start.
    pub(super) fn check(&mut self, chunks: &[ChunkEnd]) -> Result<(), usize> {
        for (i, chunk) in chunks.iter().enumerate() {
            self.take(&chunk.history).map_err(|Flip| i)?;
            self.end_chunk(chunk.len);
        }
        Ok(())
    }

    /// The check of a chunk searched without the history (the module doc): `Ok` when its decisions
    /// are the one-thread table's, with the lengths after it; `Flip` (lengths unchanged) when not,
    /// or when a bucket needs operations that it does not hand over.
    /// The caller then ends the chunk (`end_chunk`) with its length.
    pub(super) fn take(&mut self, history: &ChunkHistory) -> Result<(), Flip> {
        let mut after = Vec::with_capacity(history.buckets.len());
        for b in &history.buckets {
            let dead = self.len[b.bucket as usize];
            let len = if b.reach <= dead {
                dead.max(b.made)
            } else if b.bare > dead {
                return Err(Flip);
            } else {
                replay(dead, &history.ops[b.ops_start as usize..b.ops_end as usize])?.max(b.made)
            };
            after.push(len);
        }
        for (b, len) in history.buckets.iter().zip(after) {
            self.len[b.bucket as usize] = len;
        }
        Ok(())
    }

    /// The lengths after a chunk searched on the one-thread table (`begin_exact`): its chains'.
    pub(super) fn take_table(&mut self, table: &DiagHashTable) {
        for (bucket, len) in self.len.iter_mut().enumerate() {
            let mut n = 0;
            let mut index = table.backbone[bucket];
            while index != 0 {
                n += 1;
                index = table.chain[index as usize].next;
            }
            *len = n;
        }
    }

    /// The end of a chunk of `subject_len` letters in ordinal order, searched or not (also one
    /// shorter than a word): the one-thread offset moves on, or the table is emptied
    /// (blast_extend.c:174-182, run.rs `advance_diag_table_offset`).
    pub(super) fn end_chunk(&mut self, subject_len: usize) {
        if self.offset >= i32::MAX / 4 {
            self.offset = self.window;
            self.len.fill(0);
        } else {
            self.offset = self.offset.saturating_add(subject_len as i32 + self.window);
        }
    }
}

/// The owner of a hand-over in ordinal order (a parallel stage whose workers search sequences on
/// tables without the history, `begin_spec`): NCBI's one-thread chain lengths before the next
/// sequence, and the check of each sequence's chunks against them.
pub(super) struct OrdinalCheck {
    lengths: ChainLengths,
    /// The lengths before a sequence of more than one chunk (a chunk after the first that flips
    /// finds them moved on).
    before: ChainLengths,
}

impl OrdinalCheck {
    /// The check of a stage whose one-thread table is new (blast_extend.c:122-134).
    pub(super) fn new(window: i32) -> Self {
        Self {
            lengths: ChainLengths::new(window),
            before: ChainLengths::new(window),
        }
    }

    /// The check of the chunks that follow what `table`, NCBI's one-thread table, has searched (a
    /// long subject's chunk batch).
    #[cfg(all(
        feature = "parallel",
        any(not(target_arch = "wasm32"), feature = "wasm-threads")
    ))]
    pub(super) fn of_table(table: &DiagHashTable) -> Self {
        let lengths = ChainLengths::of_table(table);
        Self {
            before: lengths.clone(),
            lengths,
        }
    }

    /// The check of a sequence's chunks in the order of its search (`DiagHashTable::
    /// take_spec_chunks`; none for a sequence searched on another table): `true` when their
    /// decisions are the one-thread table's, and the lengths move past them; `false` when not, and
    /// the sequence is searched again from its start on the table that `begin_again` prepares,
    /// whose lengths after it `searched_again` takes.
    pub(super) fn check(&mut self, chunks: &[ChunkEnd]) -> bool {
        // A chunk that flips leaves the lengths as they were at its start (`ChainLengths::take`),
        // so only a sequence of more than one chunk needs the lengths before it.
        if chunks.len() > 1 {
            self.before.len.copy_from_slice(&self.lengths.len);
            self.before.offset = self.lengths.offset;
        }
        match self.lengths.check(chunks) {
            Ok(()) => true,
            Err(0) => false,
            Err(_) => {
                self.lengths.len.copy_from_slice(&self.before.len);
                self.lengths.offset = self.before.offset;
                false
            }
        }
    }

    /// The one-thread table at the start of the sequence that `check` refused (module doc, items
    /// 2-3), for its search again.
    pub(super) fn begin_again(&self, table: &mut DiagHashTable) {
        table.begin_exact(&self.lengths);
    }

    /// The lengths and the offset after the sequence searched again on `table` (`begin_again`).
    pub(super) fn searched_again(&mut self, table: &DiagHashTable) {
        self.lengths.take_table(table);
        self.lengths.offset = table.offset;
    }
}

/// What `chunks` added to the search's counters.
pub(super) fn chunk_counts(chunks: &[ChunkEnd]) -> ChunkCounts {
    chunks
        .iter()
        .fold(ChunkCounts::default(), |sum, chunk| ChunkCounts {
            extended: sum.extended + chunk.counts.extended,
            saved: sum.saved + chunk.counts.saved,
            scans: sum.scans + chunk.counts.scans,
            gapped: sum.gapped + chunk.counts.gapped,
        })
}

/// Takes back what `chunks`, which are searched again, added to the batch's counters: the search
/// again counts its own. (LOSAT_TIMING's times keep both searches: both took their time.)
pub(super) fn take_back(chunks: &[ChunkEnd], batch: &super::prelim_subject::PrelimBatch<'_>) {
    use std::sync::atomic::Ordering::Relaxed;
    let counts = chunk_counts(chunks);
    batch.good_init_extends.fetch_sub(counts.saved, Relaxed);
    if let Some(timing) = batch.timing_ref {
        timing.ungapped_calls.fetch_sub(counts.extended, Relaxed);
        timing.scan_calls.fetch_sub(counts.scans, Relaxed);
        timing.gapped_calls.fetch_sub(counts.gapped, Relaxed);
    }
}

/// A bucket's kept runs on its one-thread chain of `dead` dead cells (module doc, items 3 and 5):
/// the chain's length after them, or `Flip` at the first hit whose decision differs from the logged
/// one.
fn replay(dead: u32, ops: &[Op]) -> Result<u32, Flip> {
    // The chain from its head: (diagonal, level).
    let mut chain: Vec<(i32, i32)> = vec![(DEAD_DIAG, DEAD_LEVEL); dead as usize];
    for op in ops {
        match *op {
            Op::Run { cells } => {
                let len = chain.len().max(cells as usize);
                chain.clear();
                chain.resize(len, (DEAD_DIAG, DEAD_LEVEL));
            }
            Op::Hit {
                diag,
                s_off_pos,
                rejected,
            } => {
                let last_hit = chain.iter().find(|c| c.0 == diag).map_or(0, |c| c.1);
                if (s_off_pos < last_hit) != rejected {
                    return Err(Flip);
                }
            }
            Op::Insert {
                diag,
                level,
                s_off,
                window_size,
            } => {
                let writable = chain.iter_mut().find(|c| {
                    c.0 == diag || i64::from(s_off) - i64::from(c.1) > i64::from(window_size)
                });
                match writable {
                    Some(cell) => *cell = (diag, level),
                    None => chain.insert(0, (diag, level)),
                }
            }
        }
    }
    Ok(chain.len() as u32)
}

impl DiagHashTable {
    /// The start of a chunk searched without the history: empty chains, cells made at the tails,
    /// the chunk's operations logged (`note_hit`, `insert_spec`) until `end_spec`.
    pub(super) fn begin_spec(&mut self) {
        if self.spec.is_none() {
            self.backbone.fill(0);
            self.occupancy = 1;
            self.spec = Some(Box::new(Spec::new()));
        }
        // (`end_spec` emptied what the previous chunk touched.)
        debug_assert!(self.backbone.iter().all(|&head| head == 0));
    }

    /// The start of a chunk searched on the one-thread table: `lengths` dead cells per bucket
    /// (module doc, items 2-3), NCBI's form; no log.
    pub(super) fn begin_exact(&mut self, lengths: &ChainLengths) {
        self.spec = None;
        self.offset = lengths.offset;
        self.backbone.fill(0);
        self.occupancy = 1;
        for (bucket, &n) in lengths.len.iter().enumerate() {
            for _ in 0..n {
                if self.occupancy == self.capacity {
                    self.capacity = self.capacity.saturating_mul(2);
                    self.chain
                        .resize(self.capacity as usize, super::DiagHashCell::default());
                }
                let cell_index = self.occupancy;
                let cell = &mut self.chain[cell_index as usize];
                cell.diag = DEAD_DIAG;
                cell.level = DEAD_LEVEL;
                cell.hit_len = 0;
                cell.hit_saved = false;
                cell.next = self.backbone[bucket];
                self.backbone[bucket] = cell_index;
                self.occupancy += 1;
            }
        }
    }

    /// The end of a chunk searched without the history: what the check needs (`ChunkHistory`);
    /// the chains it touched are empty again.
    pub(super) fn end_spec(&mut self) -> ChunkHistory {
        let spec = self
            .spec
            .as_deref_mut()
            .expect("end_spec on a table that is not searched without the history");
        spec.touched.sort_unstable();
        for &bucket in &spec.touched {
            let bucket = bucket as usize;
            spec.logged -= spec.buckets[bucket].close_run(spec.floor[bucket]);
        }
        let mut history = ChunkHistory {
            buckets: Vec::with_capacity(spec.touched.len()),
            ops: Vec::with_capacity(spec.logged),
        };
        for &bucket in &spec.touched {
            let b = &mut spec.buckets[bucket as usize];
            let start = history.ops.len();
            history.ops.extend_from_slice(&b.ops);
            history.buckets.push(BucketHistory {
                bucket,
                made: b.made,
                reach: b.reach,
                bare: b.bare,
                ops_start: start as u32,
                ops_end: history.ops.len() as u32,
            });
            b.truncate(0);
            *b = SpecBucket {
                ops: std::mem::take(&mut b.ops),
                ..SpecBucket::new()
            };
            self.backbone[bucket as usize] = 0;
        }
        debug_assert_eq!(history.ops.len(), spec.logged);
        spec.logged = 0;
        spec.touched.clear();
        self.occupancy = 1;
        history
    }

    /// The end of a chunk of `subject_len` letters on a table searched without the history
    /// (`advance_diag_table_offset`, before the offset moves): its `ChunkEnd` is kept for
    /// `take_spec_chunks`. Nothing on any other table.
    #[inline]
    pub(super) fn spec_chunk_end(&mut self, subject_len: usize) {
        if self.spec.is_some() {
            let history = self.end_spec();
            if let Some(spec) = self.spec.as_deref_mut() {
                let chunk = ChunkEnd {
                    len: subject_len,
                    history,
                    counts: std::mem::take(&mut spec.counts),
                };
                spec.push_chunk(chunk);
            }
        }
    }

    /// The chunks of a job searched without the history (those since the last call, in the order
    /// of the search; none on any other table). The next chunk begins another job.
    pub(super) fn take_spec_chunks(&mut self) -> Vec<ChunkEnd> {
        let chunks = self.take_range_chunks();
        self.end_spec_job();
        chunks
    }

    /// The chunks since the last call, as `take_spec_chunks`, of a job that goes on: its log's
    /// bound counts them until `end_spec_job`.
    pub(super) fn take_range_chunks(&mut self) -> Vec<ChunkEnd> {
        self.spec
            .as_deref_mut()
            .map(|spec| std::mem::take(&mut spec.chunks))
            .unwrap_or_default()
    }

    /// The end of a job on a table searched without the history: the next chunk's log starts
    /// empty. Nothing on any other table.
    pub(super) fn end_spec_job(&mut self) {
        if let Some(spec) = self.spec.as_deref_mut() {
            spec.waiting = 0;
            spec.floor.fill(0);
        }
    }

    /// Whether the table is searched without the history (`begin_spec`).
    #[cfg(all(
        feature = "parallel",
        any(not(target_arch = "wasm32"), feature = "wasm-threads")
    ))]
    pub(super) fn is_spec(&self) -> bool {
        self.spec.is_some()
    }

    /// The chunks that other tables searched without the history right after this one's last
    /// chunk, in the order of the search: they are handed over with its own
    /// (`take_spec_chunks`), within the one log that the job has: a bucket whose operations the
    /// job's earlier chunks make unlikely to be read (`floor`), or that do not fit, hands over none
    /// (module doc). This table's offset stays: without the history no decision depends on it
    /// (every level and every hit of a chunk has the same offset).
    #[cfg(all(
        feature = "parallel",
        any(not(target_arch = "wasm32"), feature = "wasm-threads")
    ))]
    pub(super) fn append_spec_chunks(&mut self, chunks: Vec<ChunkEnd>) {
        if let Some(spec) = self.spec.as_deref_mut() {
            for mut chunk in chunks {
                let ChunkHistory { buckets, ops } = &mut chunk.history;
                let mut kept = Vec::new();
                for b in buckets.iter_mut() {
                    let own = &ops[b.ops_start as usize..b.ops_end as usize];
                    b.ops_start = kept.len() as u32;
                    if b.reach > spec.floor[b.bucket as usize]
                        && spec.waiting + kept.len() + own.len() <= LOG_OPERATIONS
                    {
                        kept.extend_from_slice(own);
                    } else if !own.is_empty() {
                        b.bare = b.reach;
                    }
                    b.ops_end = kept.len() as u32;
                }
                kept.shrink_to_fit();
                *ops = kept;
                spec.push_chunk(chunk);
            }
        }
    }

    /// The end of a chunk that never reads the table and is never searched again (one that a
    /// megablast index covers, `mb_index_seeds.rs`), on a table searched without the history: what
    /// it noted (`note_saved`, `note_gapped`) belongs to no `ChunkEnd`. Nothing on any other table.
    #[inline]
    pub(super) fn drop_counts(&mut self) {
        if let Some(spec) = self.spec.as_deref_mut() {
            spec.counts = ChunkCounts::default();
        }
    }

    /// A chunk's scan (LOSAT_TIMING's count), on a table searched without the history; nothing on
    /// any other table.
    #[inline]
    pub(super) fn note_scan(&mut self) {
        if let Some(spec) = self.spec.as_deref_mut() {
            spec.counts.scans += 1;
        }
    }

    /// A chunk's gapped extensions (LOSAT_TIMING's count), on a table searched without the
    /// history; nothing on any other table.
    #[inline]
    pub(super) fn note_gapped(&mut self, calls: u64) {
        if let Some(spec) = self.spec.as_deref_mut() {
            spec.counts.gapped += calls;
        }
    }

    /// The initial hits a chunk saved (`chunk_hsp_list`, what it adds to `good_init_extends`), on a
    /// table searched without the history; nothing on any other table.
    #[inline]
    pub(super) fn note_saved(&mut self, saved: usize) {
        if let Some(spec) = self.spec.as_deref_mut() {
            spec.counts.saved += saved as u64;
        }
    }

    /// A hit's decision on a table searched without the history, logged for the check (`last_hit`
    /// as the hit read it, 0 for no cell). No operation on any other table.
    #[inline(always)]
    pub(super) fn note_hit(&mut self, diag: i32, s_off_pos: i32, last_hit: i32) {
        if let Some(spec) = self.spec.as_deref_mut() {
            let bucket = bucket_of(diag);
            spec.at_hit(bucket, s_off_pos);
            spec.log(
                bucket,
                Op::Hit {
                    diag,
                    s_off_pos,
                    rejected: s_off_pos < last_hit,
                },
            );
        }
    }

    /// `insert_inl`'s statements on a table searched without the history: the same cell is written
    /// (the first writable one), a cell is made at the chain's tail instead of its head, and the
    /// insert is logged with the bucket's reach and cells made (module doc).
    #[allow(clippy::too_many_arguments)]
    #[inline(never)]
    pub(super) fn insert_spec(
        &mut self,
        bucket: usize,
        diag: i32,
        level: i32,
        hit_len: i32,
        hit_saved: bool,
        s_off: i32,
        window_size: i32,
    ) -> bool {
        let spec = self
            .spec
            .as_deref_mut()
            .expect("insert_spec on a table that is not searched without the history");
        spec.see(bucket);
        spec.counts.extended += 1;
        spec.word = 1 - window_size;
        spec.log(
            bucket,
            Op::Insert {
                diag,
                level,
                s_off,
                window_size,
            },
        );
        let b = &mut spec.buckets[bucket];
        b.max_level = b.max_level.max(level);
        let mut index = self.backbone[bucket];
        let mut rank = 0u32;
        let mut first = 0u32;
        let mut last_rank = 0u32;
        while index != 0 {
            rank += 1;
            let cell = &self.chain[index as usize];
            if cell.diag == diag || s_off - cell.level > window_size {
                if first == 0 {
                    first = index;
                } else {
                    last_rank = rank;
                }
            }
            index = cell.next;
        }
        if first != 0 {
            let b = &mut spec.buckets[bucket];
            b.run_reach = b.run_reach.max(last_rank);
            let cell = &mut self.chain[first as usize];
            cell.diag = diag;
            cell.level = level;
            cell.hit_len = hit_len;
            cell.hit_saved = hit_saved;
            return true;
        }
        if self.occupancy == self.capacity {
            self.capacity = self.capacity.saturating_mul(2);
            self.chain
                .resize(self.capacity as usize, super::DiagHashCell::default());
        }
        let cell_index = self.occupancy;
        let cell = &mut self.chain[cell_index as usize];
        cell.diag = diag;
        cell.level = level;
        cell.hit_len = hit_len;
        cell.hit_saved = hit_saved;
        cell.next = 0;
        let b = &mut spec.buckets[bucket];
        let tail = b.tail;
        if tail == 0 {
            self.backbone[bucket] = cell_index;
        } else {
            self.chain[tail as usize].next = cell_index;
        }
        b.tail = cell_index;
        b.made += 1;
        self.occupancy = self.occupancy.saturating_add(1);
        true
    }
}

#[cfg(test)]
#[path = "diag_spec_tests.rs"]
mod tests;
