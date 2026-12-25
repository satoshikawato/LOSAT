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
//! One-hit decisions (window 0; na_ungapped.c:798-948, LOSAT's folds `na_scan.rs`,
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
//! cell of an insert that had two writable cells or more.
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
//! Buckets the chunk does not touch keep their length. When the one-thread offset reaches a
//! quarter of the largest 4-byte integer at a chunk's end the table is emptied
//! (blast_extend.c:174-179, run.rs `advance_diag_table_offset`): every length is 0 again
//! (`ChainLengths::end_chunk`, which follows the one-thread offset from the chunks' lengths in
//! ordinal order).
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
//! Two-hit tables (dc-megablast) do not use this: with nondecreasing `s_off` and a window of 40,
//! every stale cell is dead for the rest of the chunk, so which one an insert writes changes no
//! decision; an old cell less than 41 letters before the chunk's start is not stale but decides as
//! no cell.

use super::prelim_hsp_list::BatchExtensions;
use super::{DiagHashTable, QueryContext, UngappedHit, DIAGHASH_NUM_BUCKETS};

/// The bucket of a diagonal (na_ungapped.c:368, 404; run.rs `retrieve`, `insert_inl`).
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
}

/// The state of a table searched without the history (`DiagHashTable::spec`).
pub(super) struct Spec {
    /// Per bucket: the last cell of its chain (0: none), the cells the chunk made, its reach, and
    /// whether the chunk touched it.
    tail: Vec<u32>,
    made: Vec<u32>,
    reach: Vec<u32>,
    seen: Vec<bool>,
    /// The buckets the chunk touched, and its operations with their buckets.
    touched: Vec<u16>,
    ops: Vec<(u16, Op)>,
    /// What the chunk added to the search's counters, which a search again would count a second
    /// time.
    counts: ChunkCounts,
    saved: Vec<(u32, u64)>,
    /// What each chunk searched since the last `take_spec_chunks` hands over, in the order of the
    /// search.
    chunks: Vec<ChunkEnd>,
}

impl Spec {
    fn new() -> Self {
        Self {
            tail: vec![0; DIAGHASH_NUM_BUCKETS],
            made: vec![0; DIAGHASH_NUM_BUCKETS],
            reach: vec![0; DIAGHASH_NUM_BUCKETS],
            seen: vec![false; DIAGHASH_NUM_BUCKETS],
            touched: Vec::new(),
            ops: Vec::new(),
            counts: ChunkCounts::default(),
            saved: Vec::new(),
            chunks: Vec::new(),
        }
    }

    #[inline(always)]
    fn see(&mut self, bucket: usize) {
        if !self.seen[bucket] {
            self.seen[bucket] = true;
            self.touched.push(bucket as u16);
        }
    }
}

/// What a bucket's search without the history hands over: the cells it made, its reach, and the
/// range of its operations in `ChunkHistory::ops` (empty when its reach is 0).
#[derive(Clone, Debug, PartialEq, Eq)]
pub(super) struct BucketHistory {
    pub(super) bucket: u16,
    pub(super) made: u32,
    pub(super) reach: u32,
    ops_start: u32,
    ops_end: u32,
}

/// What a chunk searched without the history hands over for the check in ordinal order: every
/// bucket it touched (in bucket order), and the operations of the buckets whose reach is above 0,
/// grouped by bucket, each bucket's in the order of the search.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub(super) struct ChunkHistory {
    pub(super) buckets: Vec<BucketHistory>,
    ops: Vec<Op>,
}

/// What a chunk added to the search's counters: its ungapped extensions (one per insert in a
/// one-hit search, module doc), its scans and its gapped extensions (LOSAT_TIMING's counts).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub(super) struct ChunkCounts {
    pub(super) extended: u64,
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
    /// The initial hits it saved, as the runs of one query that it added to the batch's counts
    /// (`BatchExtensions::query_runs`).
    pub(super) saved: Vec<(u32, u64)>,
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
            .saturating_add(
                self.saved
                    .capacity()
                    .saturating_mul(std::mem::size_of::<(u32, u64)>()),
            )
    }
}

/// The check found a decision of the chunk that the one-thread table does not make: the chunk is
/// searched again on that table (`DiagHashTable::begin_exact`).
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
    /// are the one-thread table's, with the lengths after it; `Flip` (lengths unchanged) when not.
    /// The caller then ends the chunk (`end_chunk`) with its length.
    pub(super) fn take(&mut self, history: &ChunkHistory) -> Result<(), Flip> {
        let mut after = Vec::with_capacity(history.buckets.len());
        for b in &history.buckets {
            let dead = self.len[b.bucket as usize];
            let len = if b.reach <= dead {
                dead.max(b.made)
            } else {
                replay(dead, &history.ops[b.ops_start as usize..b.ops_end as usize])?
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
            scans: sum.scans + chunk.counts.scans,
            gapped: sum.gapped + chunk.counts.gapped,
        })
}

/// Takes back what `chunks`, which are searched again, added to the batch's counters: the search
/// again counts its own. (LOSAT_TIMING's times keep both searches: both took their time.)
pub(super) fn take_back(chunks: &[ChunkEnd], batch: &super::prelim_subject::PrelimBatch<'_>) {
    use std::sync::atomic::Ordering::Relaxed;
    let counts = chunk_counts(chunks);
    for chunk in chunks {
        batch.extensions.take_back(&chunk.saved);
    }
    if let Some(timing) = batch.timing_ref {
        timing.ungapped_calls.fetch_sub(counts.extended, Relaxed);
        timing.scan_calls.fetch_sub(counts.scans, Relaxed);
        timing.gapped_calls.fetch_sub(counts.gapped, Relaxed);
    }
}

/// A bucket's operations on its one-thread chain of `dead` dead cells (module doc, item 3): the
/// chain's length after them, or `Flip` at the first hit whose decision differs from the logged
/// one.
fn replay(dead: u32, ops: &[Op]) -> Result<u32, Flip> {
    // The chain from its head: (diagonal, level).
    let mut chain: Vec<(i32, i32)> = vec![(DEAD_DIAG, DEAD_LEVEL); dead as usize];
    for op in ops {
        match *op {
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
        let reach = &spec.reach;
        spec.ops.retain(|&(bucket, _)| reach[bucket as usize] > 0);
        // A stable sort: each bucket's operations stay in the order of the search.
        spec.ops.sort_by_key(|&(bucket, _)| bucket);
        spec.touched.sort_unstable();
        let mut history = ChunkHistory {
            buckets: Vec::with_capacity(spec.touched.len()),
            ops: Vec::with_capacity(spec.ops.len()),
        };
        let mut at = 0;
        for &bucket in &spec.touched {
            let b = bucket as usize;
            let start = at;
            while at < spec.ops.len() && spec.ops[at].0 == bucket {
                history.ops.push(spec.ops[at].1);
                at += 1;
            }
            history.buckets.push(BucketHistory {
                bucket,
                made: spec.made[b],
                reach: spec.reach[b],
                ops_start: start as u32,
                ops_end: at as u32,
            });
            spec.tail[b] = 0;
            spec.made[b] = 0;
            spec.reach[b] = 0;
            spec.seen[b] = false;
            self.backbone[b] = 0;
        }
        debug_assert_eq!(at, spec.ops.len());
        spec.touched.clear();
        spec.ops.clear();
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
                    saved: std::mem::take(&mut spec.saved),
                };
                spec.chunks.push(chunk);
            }
        }
    }

    /// The chunks searched without the history since the last call, in the order of the search
    /// (none on any other table).
    pub(super) fn take_spec_chunks(&mut self) -> Vec<ChunkEnd> {
        self.spec
            .as_deref_mut()
            .map(|spec| std::mem::take(&mut spec.chunks))
            .unwrap_or_default()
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
    /// (`take_spec_chunks`). This table's offset stays: without the history no decision depends
    /// on it (every level and every hit of a chunk has the same offset).
    #[cfg(all(
        feature = "parallel",
        any(not(target_arch = "wasm32"), feature = "wasm-threads")
    ))]
    pub(super) fn append_spec_chunks(&mut self, chunks: Vec<ChunkEnd>) {
        if let Some(spec) = self.spec.as_deref_mut() {
            spec.chunks.extend(chunks);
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

    /// The initial hits a chunk saved (`chunk_hsp_list`, what it adds to the batch's
    /// `extensions`), on a table searched without the history; nothing on any other table.
    #[inline]
    pub(super) fn note_saved(&mut self, hits: &[UngappedHit], query_contexts: &[QueryContext]) {
        if let Some(spec) = self.spec.as_deref_mut() {
            BatchExtensions::query_runs(hits, query_contexts, |query, run| {
                spec.saved.push((query, run));
            });
        }
    }

    /// A hit's decision on a table searched without the history, logged for the check (`last_hit`
    /// as the hit read it, 0 for no cell). No operation on any other table.
    #[inline(always)]
    pub(super) fn note_hit(&mut self, diag: i32, s_off_pos: i32, last_hit: i32) {
        if let Some(spec) = self.spec.as_deref_mut() {
            let bucket = bucket_of(diag);
            spec.see(bucket);
            spec.ops.push((
                bucket as u16,
                Op::Hit {
                    diag,
                    s_off_pos,
                    rejected: s_off_pos < last_hit,
                },
            ));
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
        spec.ops.push((
            bucket as u16,
            Op::Insert {
                diag,
                level,
                s_off,
                window_size,
            },
        ));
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
            if spec.reach[bucket] < last_rank {
                spec.reach[bucket] = last_rank;
            }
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
        let tail = spec.tail[bucket];
        if tail == 0 {
            self.backbone[bucket] = cell_index;
        } else {
            self.chain[tail as usize].next = cell_index;
        }
        spec.tail[bucket] = cell_index;
        spec.made[bucket] += 1;
        self.occupancy = self.occupancy.saturating_add(1);
        true
    }
}

#[cfg(test)]
#[path = "diag_spec_tests.rs"]
mod tests;
