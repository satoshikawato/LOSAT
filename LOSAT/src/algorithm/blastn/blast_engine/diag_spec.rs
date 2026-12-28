//! No NCBI counterpart: the one-hit diagonal hash of a chunk searched without the history of
//! NCBI's one-thread table, and the check in ordinal order that gives that table's decisions.
//!
//! NCBI's one-thread search keeps one diagonal hash for every chunk of every subject, in ordinal
//! order (blast_extend.c:174-182: the offset moves on by the chunk's length and the window, and
//! the table is emptied only when the offset reaches a quarter of the largest 4-byte integer). A
//! thread of a parallel search does not know what that table holds when its chunk starts. What
//! follows shows what it does hold that can change a decision, how a thread searches a chunk
//! without knowing it, and how the hand-over in ordinal order proves that the decisions are the
//! one-thread ones, or searches the sequence again on the one-thread table (`begin_exact`).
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
//! The check (`ChainLengths::take`): with `L` dead cells in the one-thread table, a bucket whose
//! `reach <= L` has the one-thread decisions. By induction over the bucket's inserts, both chains
//! hold the same cells by rank, in the orders of item 3 (one-thread) and of the ranks (here). An
//! insert with no writable cell makes a cell in both. One with one writable cell writes it in
//! both. One with two or more has its last at rank at most `reach <= L`, so all of them are among
//! the first `L` ranks, which the one-thread chain holds in rank order after the newer cells, none
//! of which is writable: it writes the one of least rank, as here. The contents being equal, every
//! hit reads the same level (item 4) and gets the same decision. The one-thread chain then has
//! `max(L, made)` cells.
//!
//! 5. A bucket's hits fall into runs: a run ends before a hit at least a word's length past every
//!    level written in the bucket. A word starts less than its length before its scan position, so
//!    when the scan does not step back every later hit is past those levels too, and every cell of
//!    the bucket is dead for the rest of the chunk, as at the chunk's start (item 2). So each run
//!    starts from a chain of dead cells: `n` here (the cells made so far, in the order of their
//!    ranks) and `max(L, n)` in the one-thread table, and the check above holds for the run with
//!    `max(L, n)` for `L`: the `n` dead cells here are the first `n` of its chain by rank. A run whose
//!    reach is at most its `n` passes for every `L` and is not counted in `reach`. A later hit below
//!    a closed run's levels (a scan that steps back, over soft masks stored out of order) breaks
//!    the argument: the bucket then has the largest reach, which no length passes. (That test alone
//!    makes a run's end right; the word's length only keeps a scan that does not step back from
//!    failing it.)
//!
//!    Only the hits that are rejected or insert are looked at. A rejected hit is below a level of
//!    its bucket, so it ends no run, and an insert of this chunk wrote that level: it needs only
//!    the test against the closed runs (`at_rejected_hit`). A hit that is not rejected and is
//!    masked needs nothing: it writes no cell and is not saved, whether the one-thread table
//!    rejects it or not, and a run that it could have ended goes on to the next insert, which ends
//!    it when it is past the same levels, and else belongs to it. An insert has both tests
//!    (`at_insert`).
//!
//! The second scan (`begin_verify`), for a sequence with a bucket whose `reach > L`: such a
//! bucket's decisions may still be the one-thread ones, and only its hits can tell. The hand-over
//! runs the sequence's search once more on a table that knows the one-thread lengths and what the
//! first search handed over. It scans only the chunks that have such buckets, and of their hits
//! only those of these buckets are looked at: every other hit is rejected (`decided`), before its
//! word is extended where the word is longer than the lookup word (`pairs_in_question`: the
//! extension moves both offsets by the same letters, so the word is on the lookup hit's diagonal).
//! Each of these buckets has two chains from the chunk's start: the one of the first search, and
//! the one-thread chain in the form of item 3 (`OneThreadChain`). Both are followed insert by
//! insert, and each hit's two decisions are compared. The hits and what each writes depend on no
//! table, and buckets are independent (item 1), so when all the decisions are equal the first
//! search made the one-thread decisions in these buckets, and `reach <= L` shows it for the others:
//! what the first search found stands, and the followed chains give their buckets' lengths. At the
//! first difference the second scan leaves out every later hit, and the sequence is searched again
//! on the one-thread table (`begin_exact`: `L` dead cells per bucket, NCBI's form), which gives the
//! lengths after it.
//! The second scan saves no hit and runs no gapped stage. It exists because a sequence searched
//! again runs every ungapped and gapped extension again, on the one thread that hands over, while
//! most buckets with a large reach (repeats on many diagonals) turn out to decide alike.
//!
//! The first sequence of a pass is searched on the one-thread table itself (`begin_first`): that
//! table is new there, so its history is known, and nothing is checked. Without this it would be
//! the sequence most often searched twice, as every length is 0 and any reach is too large. For the
//! same reason the first chunk of a long subject's chunk batch is searched on the history of the
//! subject's own table, when that table has it. Both hand over the lengths after them
//! (`HandOver::After`).
//!
//! A worker's long sequence is checked at the merge of its first chunk batch already, when every
//! sequence before it has been handed over by then (`HandedOver`, `take_over`): the merge goes on
//! from the one-thread table, as for a subject whose own table has the history, and a chunk that
//! does not pass is searched again alone. Whether that happens depends on the threads' timing; the
//! decisions are the one-thread ones either way.
//!
//! The memory it takes, beside the chains (`Packed`): a sequence with a hit hands over one block of
//! 40 bytes, 8 bytes for each of its chunks (a hard range is one) and at most 4 for each bucket that
//! a chunk's hits touched (at most 512; the buckets with one cell and no reach share 4 for up to 16
//! of them; 12 for a bucket with thousands of cells or a scan that stepped back, `BucketWords`: 2
//! KiB per chunk, 6 KiB when every bucket is such a one); nothing per hit. Its entry in the block's
//! list of results is 56 bytes (32 without the hand-over). A chunk without a hit passes with any
//! length and only moves the offset, so of the sequences without a hit only the chunks' lengths are
//! kept, 4 bytes each, with the next record of the same worker's block or, after the last one, with
//! the block (`Searched::before`, `end_of_block`). The blocks of a database count all of it within
//! their bound (`x_waiting_bytes`).
//!
//! Buckets the chunk does not touch keep their length. When the one-thread offset reaches a
//! quarter of the largest 4-byte integer at a chunk's end the table is emptied
//! (blast_extend.c:174-179, run.rs `advance_diag_table_offset`): every length is 0 again
//! (`ChainLengths::end_chunk`, which follows the one-thread offset from the chunks' lengths in
//! ordinal order).
//!
//! A second scan and a search again repeat what the first search did besides its hits:
//! LOSAT_TIMING's counters and the count of saved hits are taken back (`take_back`), LOSAT_TIMING's
//! times keep every search (each took its time), and the lines of the trace, of `-verbose` and of
//! LOSAT_DEBUG_BLASTN are written by each that reaches them. An error that the first search
//! recorded in the batch (a full hit list, a refused chunk merge, a sequence that a fetch excluded)
//! stays recorded.
//!
//! Where it is used: the sequences of a database and the subjects of a subject set that the pool's
//! workers search (`subject_passes.rs`, `OrdinalOwner`), and the chunk batches of a long subject
//! (`prelim_subject.rs`, `collect_subject_prelim`); a worker's long sequence hands its chunk
//! batches' chunks over with its own (`append_spec_chunks`) when it did not take the history over
//! (`take_over`). A second scan and a search again run
//! on the thread that hands over, chunk after chunk. The strips folds that share a chunk's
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

use super::{DiagHashTable, OffsetPair, DIAGHASH_NUM_BUCKETS};
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::{Arc, Mutex, MutexGuard, PoisonError};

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

/// A bucket of a table searched without the history.
#[derive(Clone, Copy, Debug)]
struct SpecBucket {
    /// The last cell of its chain (0: none), the cells the chunk made, and its reach over the runs
    /// that count (`u32::MAX`: the scan stepped back into a closed run).
    tail: u32,
    made: u32,
    reach: u32,
    /// The cells made before the open run.
    run_made: u32,
    /// The largest level written in the chunk (`i32::MAX` before the chunk's first insert, which so
    /// is past no level), and at the end of the last closed run.
    max_level: i32,
    closed_level: i32,
}

impl SpecBucket {
    const NEW: Self = Self {
        tail: 0,
        made: 0,
        reach: 0,
        run_made: 0,
        max_level: i32::MAX,
        closed_level: i32::MIN,
    };

    /// The last writable cell of an insert, of rank `rank` (0 for an insert with one writable cell),
    /// in the open run, which counts when it is above the cells the run started with.
    #[inline]
    fn reaches(&mut self, rank: u32) {
        if rank > self.run_made {
            self.reach = self.reach.max(rank);
        }
    }
}

/// The state of a table searched without the history (`DiagHashTable::spec`).
pub(super) struct Spec {
    buckets: Vec<SpecBucket>,
    /// The buckets the chunk touched.
    touched: Vec<u16>,
    /// The largest `closed_level` of the buckets: no hit at it or after is below a closed run.
    closed_level: i32,
    /// What the chunk added to the search's counters, which a search again would count a second
    /// time.
    counts: ChunkCounts,
    /// What was searched since the last hand-over.
    found: Searched,
    /// The second scan of a sequence (module doc); none for a first search.
    verify: Option<Box<Verify>>,
}

impl Spec {
    fn new() -> Self {
        Self {
            buckets: vec![SpecBucket::NEW; DIAGHASH_NUM_BUCKETS],
            touched: Vec::new(),
            closed_level: i32::MIN,
            counts: ChunkCounts::default(),
            found: Searched::default(),
            verify: None,
        }
    }

    /// A hit at `s_off_pos` that the search rejected: below the levels of a closed run of its
    /// bucket no length passes (module doc, item 5). The scan does not step back in general, so
    /// this is one test per rejected hit.
    #[inline(always)]
    fn at_rejected_hit(&mut self, diag: i32, s_off_pos: i32) {
        if s_off_pos < self.closed_level {
            let b = &mut self.buckets[bucket_of(diag)];
            if s_off_pos < b.closed_level {
                b.reach = u32::MAX;
            }
        }
    }

    /// The insert of a hit of the bucket at `s_off_pos`, before it writes `level`: when the hit is
    /// past every level of the bucket by a word's length (`word`), the open run ends (module doc,
    /// item 5). Whether it ended: then every cell of the bucket is writable. An insert that ends no
    /// run changes nothing here (`goes_on`).
    #[inline(always)]
    fn ends_run(&mut self, bucket: usize, s_off_pos: i32, level: i32, word: i32) -> bool {
        let b = &mut self.buckets[bucket];
        let past = s_off_pos - word >= b.max_level;
        if past {
            b.run_made = b.made;
            b.closed_level = b.max_level;
            self.closed_level = self.closed_level.max(b.max_level);
            // (The level written is at least `s_off_pos`: module doc, the one-hit decisions.)
            debug_assert!(level >= b.max_level);
            b.max_level = level;
        }
        past
    }

    /// An insert that ends no run, before it writes `level`: the bucket is touched, or its open run
    /// goes on.
    #[inline(always)]
    fn goes_on(&mut self, bucket: usize, s_off_pos: i32, level: i32) {
        let b = &mut self.buckets[bucket];
        if b.max_level == i32::MAX {
            b.max_level = level;
            self.touched.push(bucket as u16);
            return;
        }
        if s_off_pos < b.closed_level {
            b.reach = u32::MAX;
        }
        b.max_level = b.max_level.max(level);
    }
}

/// A bucket's one-thread chain in the second scan of a chunk (module doc, item 3): the cells made
/// after the `dead`-th (`head`, the newest last), then the first `dead` cells made (`taken`, in the
/// order they were made), then the dead cells left, which are not kept.
#[derive(Clone, Debug, Default)]
struct OneThreadChain {
    /// Whether the bucket is followed: its reach is above its length.
    followed: bool,
    dead: usize,
    /// Cells as (diagonal, level).
    head: Vec<(i32, i32)>,
    taken: Vec<(i32, i32)>,
}

impl OneThreadChain {
    /// NCBI's retrieve (na_ungapped.c:361-381): the level of the first cell of `diag`, 0 for none.
    fn level(&self, diag: i32) -> i32 {
        let mut cells = self.head.iter().rev().chain(&self.taken);
        cells.find(|cell| cell.0 == diag).map_or(0, |cell| cell.1)
    }

    /// NCBI's insert (na_ungapped.c:396-449; run.rs `insert_inl`): the first writable cell, a dead
    /// one after the others, or a new one at the head.
    fn insert(&mut self, diag: i32, level: i32, s_off: i32, window_size: i32) {
        let mut cells = self.head.iter_mut().rev().chain(&mut self.taken);
        if let Some(cell) = cells.find(|cell| cell.0 == diag || s_off - cell.1 > window_size) {
            *cell = (diag, level);
        } else if self.taken.len() < self.dead {
            self.taken.push((diag, level));
        } else {
            self.head.push((diag, level));
        }
    }
}

/// The second scan of a sequence (module doc): the one-thread lengths at the start of the chunk
/// that comes next, what the first search handed over, and the followed buckets of that chunk.
struct Verify {
    lengths: ChainLengths,
    first: Box<Searched>,
    /// The chunk that comes next, in `first`.
    next: usize,
    chains: Vec<OneThreadChain>,
    /// The followed buckets, and whether each bucket is one whose hits are looked at (none once a
    /// decision was refused).
    followed: Vec<u16>,
    looked_at: [bool; DIAGHASH_NUM_BUCKETS],
    /// The buffer of `pairs_in_question`, kept between the batches of pairs.
    asked: Vec<OffsetPair>,
    /// A decision was not the one-thread one.
    refused: bool,
    /// What the second scan added to the search's counters.
    counts: ChunkCounts,
}

impl Verify {
    fn new(lengths: ChainLengths, first: Box<Searched>) -> Self {
        let mut verify = Self {
            lengths,
            first,
            next: 0,
            chains: vec![OneThreadChain::default(); DIAGHASH_NUM_BUCKETS],
            followed: Vec::new(),
            looked_at: [false; DIAGHASH_NUM_BUCKETS],
            asked: Vec::new(),
            refused: false,
            counts: ChunkCounts::default(),
        };
        verify.begin_chunk();
        verify
    }

    /// The buckets to follow in the chunk that comes next.
    fn begin_chunk(&mut self) {
        for bucket in self.followed.drain(..) {
            let chain = &mut self.chains[bucket as usize];
            chain.followed = false;
            self.looked_at[bucket as usize] = false;
            chain.head.clear();
            chain.taken.clear();
        }
        if self.refused {
            return;
        }
        for b in self.first.buckets_of(self.next) {
            let dead = self.lengths.len[b.bucket as usize];
            if b.reach > dead {
                let chain = &mut self.chains[b.bucket as usize];
                chain.followed = true;
                self.looked_at[b.bucket as usize] = true;
                chain.dead = dead as usize;
                self.followed.push(b.bucket);
            }
        }
    }

    /// The end of a chunk of `subject_len` letters, scanned or not: the lengths after it. A chunk
    /// that the first search did not hand over refuses the sequence.
    fn end_chunk(&mut self, subject_len: usize) {
        match self.first.chunks.get(self.next) {
            Some(chunk) if chunk.len as usize == subject_len => {
                for b in self.first.buckets_of(self.next) {
                    let (chain, len) = (
                        &self.chains[b.bucket as usize],
                        &mut self.lengths.len[b.bucket as usize],
                    );
                    *len = if chain.followed {
                        *len + chain.head.len() as u32
                    } else {
                        (*len).max(b.made)
                    };
                }
            }
            _ => self.refused = true,
        }
        self.lengths.end_chunk(subject_len);
        self.next += 1;
        self.begin_chunk();
    }

    /// Whether the hits of `diag`'s bucket are looked at.
    fn follows(&self, diag: i32) -> bool {
        self.looked_at[bucket_of(diag)]
    }

    /// `DiagHashTable::decided` in the second scan.
    fn decided(&mut self, diag: i32, s_off_pos: i32, level: i32) -> i32 {
        if !self.follows(diag) {
            return i32::MAX;
        }
        let one_thread = self.chains[bucket_of(diag)].level(diag);
        if (s_off_pos < level) != (s_off_pos < one_thread) {
            self.refused = true;
            self.looked_at = [false; DIAGHASH_NUM_BUCKETS];
            return i32::MAX;
        }
        level
    }
}

/// What a bucket's search without the history hands over: the cells it made and its reach.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) struct BucketHistory {
    pub(super) bucket: u16,
    pub(super) made: u32,
    pub(super) reach: u32,
}

/// The `BucketHistory` of the buckets each chunk touched, chunk after chunk, in words while they
/// wait for the hand-over. The buckets with one cell made and no reach (most of them: they pass
/// with any length) share a word for each `GROUP` neighbours that has one: the buckets as bits in
/// the low `GROUP` bits, the group's number after them, and `ONES` for the reach. Every other
/// bucket has a word of its own: the bucket in the low `BUCKET_BITS`, the cells made in the next
/// `MADE_BITS`, the reach in the rest. A bucket whose cells or reach need more has `WIDE` for its
/// reach, and two words follow, its cells made and its reach.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
struct BucketWords(Vec<u32>);

const BUCKET_BITS: u32 = DIAGHASH_NUM_BUCKETS.trailing_zeros();
const _: () = assert!(DIAGHASH_NUM_BUCKETS.is_power_of_two() && BUCKET_BITS + MADE_BITS < 32);
const MADE_BITS: u32 = 12;
/// The two largest reaches a word has room for.
const WIDE: u32 = u32::MAX >> (BUCKET_BITS + MADE_BITS);
const ONES: u32 = WIDE - 1;
/// The buckets of a group and the groups.
const GROUP: usize = u16::BITS as usize;
const GROUPS: usize = DIAGHASH_NUM_BUCKETS / GROUP;
const _: () = assert!(DIAGHASH_NUM_BUCKETS % GROUP == 0 && GROUPS <= u32::BITS as usize);
const _: () = assert!(GROUPS << GROUP <= 1 << (BUCKET_BITS + MADE_BITS));

/// What a word of `BucketWords` (with the two that can follow it) says.
enum Buckets {
    /// Bucket `i` of `group` has one cell made and no reach for each bit `i` of `bits`.
    Ones { group: usize, bits: u16 },
    /// One bucket.
    One(BucketHistory),
}

/// The set bits of `bits`, from the lowest.
#[inline(always)]
fn bits_of(mut bits: u32) -> impl Iterator<Item = usize> {
    std::iter::from_fn(move || {
        let i = bits.trailing_zeros();
        bits &= bits.wrapping_sub(1);
        (i < u32::BITS).then_some(i as usize)
    })
}

/// The buckets of a chunk with one cell made and no reach, on their way to `BucketWords`.
struct OnesOfChunk {
    bits: [u16; GROUPS],
    /// The groups that have one.
    groups: u32,
}

impl OnesOfChunk {
    const NONE: Self = Self {
        bits: [0; GROUPS],
        groups: 0,
    };

    #[inline(always)]
    fn add(&mut self, bucket: u16) {
        let group = bucket as usize / GROUP;
        self.bits[group] |= 1 << (bucket as usize % GROUP);
        self.groups |= 1 << group;
    }
}

impl BucketWords {
    #[inline]
    fn push_ones(&mut self, ones: &OnesOfChunk) {
        for group in bits_of(ones.groups) {
            let word = u32::from(ones.bits[group]) | ((group as u32) << GROUP);
            self.0.push(word | (ONES << (BUCKET_BITS + MADE_BITS)));
        }
    }

    #[inline]
    fn push(&mut self, b: BucketHistory) {
        let word = |made: u32, reach: u32| {
            u32::from(b.bucket) | (made << BUCKET_BITS) | (reach << (BUCKET_BITS + MADE_BITS))
        };
        if b.made >> MADE_BITS == 0 && b.reach < ONES {
            self.0.push(word(b.made, b.reach));
        } else {
            self.0.extend([word(0, WIDE), b.made, b.reach]);
        }
    }

    /// What the words from `start` to `end`, which are ends of pushes, say.
    #[inline]
    fn between(&self, start: usize, end: usize) -> impl Iterator<Item = Buckets> + '_ {
        let mut words = self.0[start..end].iter().copied();
        std::iter::from_fn(move || {
            let word = words.next()?;
            let bucket = (word % DIAGHASH_NUM_BUCKETS as u32) as u16;
            let reach = word >> (BUCKET_BITS + MADE_BITS);
            let (made, reach) = if reach == WIDE {
                (words.next()?, words.next()?)
            } else if reach == ONES {
                return Some(Buckets::Ones {
                    group: (word >> GROUP) as usize % GROUPS,
                    bits: word as u16,
                });
            } else {
                ((word >> BUCKET_BITS) & ((1 << MADE_BITS) - 1), reach)
            };
            Some(Buckets::One(BucketHistory {
                bucket,
                made,
                reach,
            }))
        })
    }
}

/// What chunks added to the search's counters: its ungapped extensions, its scans and its gapped
/// extensions (LOSAT_TIMING's counts, noted where they are counted), and the initial hits it saved
/// (`good_init_extends`, which sizes the next query batch).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub(super) struct ChunkCounts {
    pub(super) extended: u64,
    pub(super) saved: u64,
    pub(super) scans: u64,
    pub(super) gapped: u64,
}

impl std::ops::AddAssign for ChunkCounts {
    fn add_assign(&mut self, other: Self) {
        self.extended += other.extended;
        self.saved += other.saved;
        self.scans += other.scans;
        self.gapped += other.gapped;
    }
}

/// The end of a chunk searched without the history: its length, which moves the one-thread offset
/// (`ChainLengths::end_chunk`; a subject's length is a 4-byte integer), and where its buckets'
/// words end in `Searched::buckets` (none for a chunk that no hit reaches).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) struct ChunkEnd {
    len: u32,
    buckets_end: u32,
}

/// What the chunks of a sequence searched without the history hand over for the check in ordinal
/// order (module doc, on the memory it takes).
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub(super) struct Searched {
    /// The lengths of the chunks before the sequence whose sequences had no hit and were not handed
    /// over, in the order of the search.
    before: Vec<u32>,
    /// The sequence's chunks, in the order of the search.
    chunks: Vec<ChunkEnd>,
    /// The buckets each chunk touched, chunk after chunk.
    buckets: BucketWords,
    /// What the sequence's chunks added to the search's counters.
    counts: ChunkCounts,
}

impl Searched {
    /// The buckets that the sequence's chunk `i` touched; none for a chunk it does not have.
    fn buckets_of(&self, i: usize) -> impl Iterator<Item = BucketHistory> + '_ {
        self.words_of(i).flat_map(|buckets| {
            let (ones, one) = match buckets {
                Buckets::Ones { group, bits } => ((group, bits), None),
                Buckets::One(b) => ((0, 0), Some(b)),
            };
            let ones = bits_of(ones.1.into()).map(move |i| BucketHistory {
                bucket: (ones.0 * GROUP + i) as u16,
                made: 1,
                reach: 0,
            });
            ones.chain(one)
        })
    }

    /// `buckets_of`, the buckets with one cell made and no reach by groups.
    #[inline]
    fn words_of(&self, i: usize) -> impl Iterator<Item = Buckets> + '_ {
        let end = |chunk: Option<&ChunkEnd>| chunk.map_or(0, |chunk| chunk.buckets_end as usize);
        let start = end(i.checked_sub(1).and_then(|before| self.chunks.get(before)));
        self.buckets
            .between(start, end(self.chunks.get(i)).max(start))
    }

    /// The end of a chunk of `len` letters whose buckets were put at the end of `buckets`; its
    /// `counts` are taken.
    #[inline]
    fn end_chunk(&mut self, len: u32, counts: &mut ChunkCounts) {
        self.chunks.push(ChunkEnd {
            len,
            buckets_end: self.buckets.0.len() as u32,
        });
        if self.buckets.0.is_empty() {
            // No hit so far: nothing but scans.
            debug_assert_eq!((counts.extended, counts.saved, counts.gapped), (0, 0, 0));
            self.counts.scans += std::mem::take(&mut counts.scans);
        } else {
            self.counts += std::mem::take(counts);
        }
    }

    /// The end of a sequence without a hit: its chunks pass with any lengths and are never searched
    /// again, so their lengths alone wait for the next hand-over.
    #[inline]
    fn end_quiet_sequence(&mut self) {
        debug_assert!(self.buckets.0.is_empty());
        for chunk in &self.chunks {
            self.before.push(chunk.len);
        }
        self.chunks.clear();
        self.counts.scans = 0;
    }

    /// Whether nothing waits for a hand-over.
    fn is_empty(&self) -> bool {
        self.before.is_empty() && self.chunks.is_empty()
    }

    /// All of it, to hand over; one chunk without a hit takes no heap. The buffers stay for the next
    /// sequence.
    fn hand_over(&mut self) -> HandOver {
        if self.is_empty() {
            return HandOver::Nothing;
        }
        if let ([], [chunk], []) = (&self.before[..], &self.chunks[..], &self.buckets.0[..]) {
            let (len, scans) = (chunk.len, self.counts.scans as u32);
            self.chunks.clear();
            self.counts = ChunkCounts::default();
            return HandOver::Quiet { len, scans };
        }
        let packed = Packed::of(self);
        self.clear();
        HandOver::Searched(packed)
    }

    /// Nothing searched; the buffers keep the room of a usual sequence (a chunk's buckets are at
    /// most `DIAGHASH_NUM_BUCKETS`).
    fn clear(&mut self) {
        self.before.clear();
        self.before.shrink_to(DIAGHASH_NUM_BUCKETS);
        self.chunks.clear();
        self.chunks.shrink_to(DIAGHASH_NUM_BUCKETS);
        self.buckets.0.clear();
        self.buckets.0.shrink_to(DIAGHASH_NUM_BUCKETS);
        self.counts = ChunkCounts::default();
    }

    /// What another table searched right after this one's last chunk.
    #[cfg(all(
        feature = "parallel",
        any(not(target_arch = "wasm32"), feature = "wasm-threads")
    ))]
    fn append(&mut self, found: HandOver) {
        match found {
            HandOver::Quiet { len, scans } => {
                let scans = u64::from(scans);
                self.end_chunk(
                    len,
                    &mut ChunkCounts {
                        scans,
                        ..ChunkCounts::default()
                    },
                );
            }
            HandOver::Searched(other) => {
                let mut found = Searched::default();
                other.unpack(&mut found);
                let other = found;
                debug_assert!(other.before.is_empty(), "a chunk's table keeps no sequence");
                let base = self.buckets.0.len() as u32;
                self.chunks
                    .extend(other.chunks.iter().map(|chunk| ChunkEnd {
                        buckets_end: base + chunk.buckets_end,
                        ..*chunk
                    }));
                self.buckets.0.extend(other.buckets.0);
                self.counts += other.counts;
            }
            HandOver::Nothing | HandOver::After(_) => {}
        }
    }
}

/// A `Searched` while it waits for the hand-over: one heap block of its words. First the numbers
/// of `before` and `chunks` and the counts (`HEAD` words), then `before`, `chunks` (two words each)
/// and, to the end, `buckets`.
#[derive(Clone, Debug, PartialEq, Eq)]
pub(super) struct Packed(Box<[u32]>);

impl Packed {
    const HEAD: usize = 10;

    fn of(found: &Searched) -> Self {
        let Searched {
            before,
            chunks,
            buckets,
            counts,
        } = found;
        let words = Self::HEAD + before.len() + 2 * chunks.len() + buckets.0.len();
        let mut packed = Vec::with_capacity(words);
        packed.extend([before.len() as u32, chunks.len() as u32]);
        for count in [counts.extended, counts.saved, counts.scans, counts.gapped] {
            packed.extend([count as u32, (count >> 32) as u32]);
        }
        packed.extend_from_slice(before);
        for chunk in chunks {
            packed.extend([chunk.len, chunk.buckets_end]);
        }
        packed.extend_from_slice(&buckets.0);
        debug_assert_eq!(packed.len(), words);
        Self(packed.into_boxed_slice())
    }

    /// The `Searched` it was made of, in the buffers of `found`.
    fn unpack(&self, found: &mut Searched) {
        found.clear();
        let (head, words) = self.0.split_at(Self::HEAD);
        let count = |i: usize| u64::from(head[i]) | (u64::from(head[i + 1]) << 32);
        found.counts = ChunkCounts {
            extended: count(2),
            saved: count(4),
            scans: count(6),
            gapped: count(8),
        };
        let (before, words) = words.split_at(head[0] as usize);
        let (chunks, buckets) = words.split_at(2 * head[1] as usize);
        found.before.extend_from_slice(before);
        let ends = chunks.chunks_exact(2);
        found.chunks.extend(ends.map(|chunk| ChunkEnd {
            len: chunk[0],
            buckets_end: chunk[1],
        }));
        found.buckets.0.extend_from_slice(buckets);
    }

    #[cfg(test)]
    pub(super) fn unpacked(&self) -> Searched {
        let mut found = Searched::default();
        self.unpack(&mut found);
        found
    }
}

/// What the search of a sequence, or of a chunk of a long subject, hands over in ordinal order.
#[derive(Debug)]
pub(super) enum HandOver {
    /// Nothing to do: a table that needs no check, or a sequence without a chunk.
    Nothing,
    /// One chunk of `len` letters searched without the history that no hit reached, scanned `scans`
    /// times (0 or 1): it passes.
    Quiet {
        len: u32,
        #[cfg_attr(
            not(all(
                feature = "parallel",
                any(not(target_arch = "wasm32"), feature = "wasm-threads")
            )),
            allow(dead_code)
        )]
        scans: u32,
    },
    /// Searched without the history: its chunks, to check.
    Searched(Packed),
    /// Searched or merged on the one-thread table (`begin_first`, `OrdinalCheck::begin_again`,
    /// `take_over`): the lengths after it.
    After(Box<ChainLengths>),
}

/// The heap bytes it holds.
impl super::database::XWaitingBytes for HandOver {
    fn x_waiting_bytes(&self) -> usize {
        match self {
            Self::Nothing | Self::Quiet { .. } => 0,
            Self::Searched(found) => std::mem::size_of_val(&*found.0),
            Self::After(lengths) => std::mem::size_of::<ChainLengths>()
                .saturating_add(std::mem::size_of_val(lengths.len.as_slice())),
        }
    }
}

/// The chain length of each bucket of NCBI's one-thread table between two chunks, and the
/// one-thread offset that decides when that table is emptied.
#[derive(Clone, Debug)]
pub(super) struct ChainLengths {
    len: Vec<u32>,
    /// Buckets whose length is known to be above 0, by groups as in `BucketWords`: one that is
    /// missing here only costs a look at `len`.
    some: [u16; GROUPS],
    offset: i32,
    window: i32,
}

impl ChainLengths {
    /// The lengths of a new table (blast_extend.c:122-134: no cell, the offset at the window).
    pub(super) fn new(window: i32) -> Self {
        Self {
            len: vec![0; DIAGHASH_NUM_BUCKETS],
            some: [0; GROUPS],
            offset: window,
            window,
        }
    }

    /// `other`'s lengths and offset, in this one's buffer.
    fn set_to(&mut self, other: &Self) {
        self.len.copy_from_slice(&other.len);
        self.some = other.some;
        self.offset = other.offset;
    }

    #[cfg(test)]
    pub(super) fn chain_len(&self, bucket: usize) -> u32 {
        self.len[bucket]
    }

    /// The lengths and the offset of a table searched in ordinal order (NCBI's one-thread table
    /// between two chunks).
    pub(super) fn of_table(table: &DiagHashTable) -> Self {
        let mut lengths = Self {
            len: vec![0; DIAGHASH_NUM_BUCKETS],
            some: [0; GROUPS],
            offset: table.offset,
            window: table.window,
        };
        lengths.take_table(table);
        lengths
    }

    /// The check of chunk `i` of `found`, searched without the history (module doc): `true` when
    /// every bucket's reach is at most its length, with the lengths after it; `false` (lengths
    /// unchanged) when not. The caller then ends the chunk (`end_chunk`) with its length.
    fn take(&mut self, found: &Searched, i: usize) -> bool {
        let passes = |b: Buckets| match b {
            Buckets::Ones { .. } => true,
            Buckets::One(b) => b.reach <= self.len[b.bucket as usize],
        };
        if !found.words_of(i).all(passes) {
            return false;
        }
        for b in found.words_of(i) {
            match b {
                Buckets::Ones { group, bits } => {
                    for i in bits_of(u32::from(bits & !self.some[group])) {
                        let len = &mut self.len[group * GROUP + i];
                        *len = (*len).max(1);
                    }
                    self.some[group] |= bits;
                }
                Buckets::One(b) => {
                    let len = &mut self.len[b.bucket as usize];
                    *len = (*len).max(b.made);
                }
            }
        }
        true
    }

    /// The lengths after a chunk searched on the one-thread table (`begin_exact`): its chains'.
    pub(super) fn take_table(&mut self, table: &DiagHashTable) {
        self.some = [0; GROUPS];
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
            self.some = [0; GROUPS];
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
    /// The buffers of the sequence that `accepts` looks at.
    found: Searched,
}

impl OrdinalCheck {
    /// The check of a stage whose one-thread table is new (blast_extend.c:122-134).
    pub(super) fn new(window: i32) -> Self {
        Self {
            lengths: ChainLengths::new(window),
            before: ChainLengths::new(window),
            found: Searched::default(),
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
            found: Searched::default(),
        }
    }

    /// What a search handed over, in ordinal order: `Ok` when nothing more is to do, with the
    /// lengths after it: it was searched on the one-thread table, or every bucket of its chunks
    /// passes. Else what it handed over, with the lengths at its start, for `search_again`.
    pub(super) fn accepts(&mut self, found: HandOver) -> Result<(), Box<Searched>> {
        let packed = match found {
            HandOver::Nothing => return Ok(()),
            HandOver::Quiet { len, .. } => {
                self.lengths.end_chunk(len as usize);
                return Ok(());
            }
            HandOver::After(lengths) => {
                self.lengths = *lengths;
                return Ok(());
            }
            HandOver::Searched(packed) => packed,
        };
        let mut found = std::mem::take(&mut self.found);
        packed.unpack(&mut found);
        for &len in &found.before {
            self.lengths.end_chunk(len as usize);
        }
        // A chunk that does not pass leaves the lengths as they were at its start, so only a
        // sequence of more than one chunk needs the lengths before it.
        if found.chunks.len() > 1 {
            self.before.set_to(&self.lengths);
        }
        for (i, chunk) in found.chunks.iter().enumerate() {
            if !self.lengths.take(&found, i) {
                if i > 0 {
                    self.lengths.set_to(&self.before);
                }
                return Err(Box::new(found));
            }
            self.lengths.end_chunk(chunk.len as usize);
        }
        found.clear();
        self.found = found;
        Ok(())
    }

    /// The second scan of the sequence of `found`, which did not pass (`accepts`), by `search` on the
    /// table that `table` gives of `state` (module doc): `None` when every decision was the
    /// one-thread one. Else what `search` gives on the one-thread table at the sequence's start.
    /// Either way the lengths move past the sequence. `take_back` takes the counts of what does not
    /// stand out of the search's counters: the second scan's, and the first search's when the
    /// sequence is searched again. An error of `search` is returned at once.
    pub(super) fn search_again<S, R, E>(
        &mut self,
        found: Box<Searched>,
        state: &mut S,
        table: impl Fn(&mut S) -> &mut DiagHashTable,
        take_back: impl Fn(ChunkCounts),
        mut search: impl FnMut(&mut S) -> Result<R, E>,
    ) -> Result<Option<R>, E> {
        let first_search = found.counts;
        table(state).begin_verify(self.lengths.clone(), found);
        let scanned = search(state);
        let (after, second_scan) = table(state).end_verify();
        take_back(second_scan);
        scanned?;
        if let Some(after) = after {
            self.lengths = after;
            return Ok(None);
        }
        take_back(first_search);
        self.begin_again(table(state));
        let found = search(state)?;
        self.lengths.take_table(table(state));
        self.lengths.offset = table(state).offset;
        Ok(Some(found))
    }

    /// The one-thread table (module doc, items 2-3) at the start of what comes next.
    pub(super) fn begin_again(&self, table: &mut DiagHashTable) {
        table.begin_exact(&self.lengths);
    }
}

/// Takes `counts`, of a search whose results do not stand, out of the batch's counters.
/// (LOSAT_TIMING's times keep every search: each took its time.)
pub(super) fn take_back(counts: ChunkCounts, batch: &super::prelim_subject::PrelimBatch<'_>) {
    use std::sync::atomic::Ordering::Relaxed;
    batch.good_init_extends.fetch_sub(counts.saved, Relaxed);
    if let Some(timing) = batch.timing_ref {
        timing.ungapped_calls.fetch_sub(counts.extended, Relaxed);
        timing.scan_calls.fetch_sub(counts.scans, Relaxed);
        timing.gapped_calls.fetch_sub(counts.gapped, Relaxed);
    }
}

/// What the hand-over in ordinal order shares with the workers whose sequences it checks: the
/// check, with the one-thread lengths after every sequence handed over so far, and where that is.
/// A worker's table has it (`DiagHashTable::begin_worker`), so that the merge of a long sequence
/// goes on from the one-thread table when that sequence is the next one (`take_over`).
pub(super) struct HandedOver {
    check: Mutex<OrdinalCheck>,
    /// Every sequence before this ordinal has been handed over.
    next: AtomicUsize,
}

impl HandedOver {
    /// Before the first sequence of a pass (`OrdinalCheck::new`).
    pub(super) fn new(window: i32) -> Self {
        Self {
            check: Mutex::new(OrdinalCheck::new(window)),
            next: AtomicUsize::new(0),
        }
    }

    /// The check, for the hand-over of a sequence or for the worker that searches the next one
    /// (never both at once: `take_over`).
    pub(super) fn check(&self) -> MutexGuard<'_, OrdinalCheck> {
        self.check.lock().unwrap_or_else(PoisonError::into_inner)
    }

    /// Sequence `ordinal` has been handed over, and with it every sequence before it: the hand-overs
    /// come in ordinal order, and a sequence that hands nothing over leaves the one-thread table as it
    /// is (one without letters, or left out by the database index) or has no hit, and its lengths come
    /// with the next record (`Searched::before`). Not called for a sequence that could not be read
    /// again, nor for any after it.
    pub(super) fn done(&self, ordinal: usize) {
        self.next.store(ordinal + 1, Ordering::Release);
    }
}

impl DiagHashTable {
    /// The table of a worker whose sequences `handed_over` checks: searched without the history
    /// (`begin_spec`).
    pub(super) fn begin_worker(&mut self, handed_over: &Arc<HandedOver>) {
        self.handed_over = Some(Arc::clone(handed_over));
        self.begin_spec();
    }

    /// A worker's long sequence `ordinal` goes on from the one-thread table when it can: every
    /// sequence before it has been handed over, and no chunk of it (nor of a sequence before it in
    /// its block) waits in this table. Then this table is the one-thread table at the sequence's
    /// start, and the check of the chunks that follow is returned: the merge of a chunk batch checks
    /// each chunk at once, so one that does not pass is searched again alone, not the whole sequence
    /// at its hand-over. The lengths stay those before this sequence for as long as its search
    /// takes: the next hand-over can only be its own.
    #[cfg(all(
        feature = "parallel",
        any(not(target_arch = "wasm32"), feature = "wasm-threads")
    ))]
    pub(super) fn take_over(&mut self, ordinal: usize) -> Option<OrdinalCheck> {
        let handed_over = self.handed_over.as_ref()?;
        let spec = self.spec.as_deref()?;
        if spec.verify.is_some()
            || !spec.found.is_empty()
            || handed_over.next.load(Ordering::Acquire) != ordinal
        {
            return None;
        }
        let lengths = handed_over.check().lengths.clone();
        self.begin_exact(&lengths);
        Some(OrdinalCheck {
            before: lengths.clone(),
            lengths,
            found: Searched::default(),
        })
    }

    /// The start of a chunk searched without the history: empty chains, cells made at the tails
    /// (`insert_spec`), each bucket's reach kept until `end_spec`.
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
    /// (module doc, items 2-3), NCBI's form.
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

    /// The start of the first sequence of a pass on a table searched without the history: the
    /// one-thread table, which is new (module doc). Returns whether it is one; any other table
    /// stays as it is.
    #[inline(never)]
    pub(super) fn begin_first(&mut self) -> bool {
        let first = self.spec.is_some();
        if first {
            self.begin_exact(&ChainLengths::new(self.window));
        }
        first
    }

    /// The start of the second scan (module doc) of the sequence that handed over `first`, with
    /// the one-thread `lengths` at its start.
    fn begin_verify(&mut self, lengths: ChainLengths, first: Box<Searched>) {
        self.spec = None;
        self.begin_spec();
        // The offset decides nothing here, but the levels must not overflow.
        self.offset = lengths.offset;
        if let Some(spec) = self.spec.as_deref_mut() {
            spec.verify = Some(Box::new(Verify::new(lengths, first)));
        }
    }

    /// The end of the second scan: the one-thread lengths after the sequence when each of its
    /// chunks was followed and every decision was the one-thread one, and what the scan added to
    /// the search's counters. The table needs a `begin_exact` or `begin_spec` before its next use.
    fn end_verify(&mut self) -> (Option<ChainLengths>, ChunkCounts) {
        let verify = self
            .spec
            .take()
            .and_then(|spec| spec.verify)
            .expect("end_verify on a table without a second scan");
        let accepted = !verify.refused && verify.next == verify.first.chunks.len();
        (accepted.then_some(verify.lengths), verify.counts)
    }

    /// Whether the table is in the second scan of a sequence (module doc): no hit is kept.
    #[inline]
    pub(super) fn is_verify(&self) -> bool {
        self.spec.as_ref().is_some_and(|spec| spec.verify.is_some())
    }

    /// Whether the second scan has nothing to look at in the chunk that comes next. One test on
    /// any other table.
    #[inline]
    pub(super) fn skips_scan(&self) -> bool {
        self.spec
            .as_ref()
            .and_then(|spec| spec.verify.as_ref())
            .is_some_and(|verify| verify.followed.is_empty())
    }

    /// In the second scan, the lookup hits of `pairs` whose buckets are looked at, in order: the
    /// first ones of a buffer, and how many they are; `None` on any other table, which takes them
    /// all. `keep_buffer` takes the buffer back. (A hash table's diagonals are not masked, and the
    /// word extension keeps them.)
    #[inline]
    pub(super) fn pairs_in_question(
        &mut self,
        pairs: &[OffsetPair],
    ) -> Option<(Vec<OffsetPair>, usize)> {
        let verify = self.spec.as_mut()?.verify.as_mut()?;
        let mut asked = std::mem::take(&mut verify.asked);
        if let (true, Some(&any)) = (asked.len() < pairs.len(), pairs.first()) {
            asked.resize(pairs.len(), any);
        }
        // Each pair is written and the count moves on for those looked at: no branch, which on
        // repeats would go either way.
        let mut n = 0;
        for pair in pairs {
            asked[n] = *pair;
            n += usize::from(verify.follows((pair.s_off as isize - pair.q_off as isize) as i32));
        }
        Some((asked, n))
    }

    /// The buffer of `pairs_in_question` again, for the next batch of pairs.
    #[inline]
    pub(super) fn keep_buffer(&mut self, asked: Vec<OffsetPair>) {
        if let Some(verify) = self.spec.as_mut().and_then(|spec| spec.verify.as_mut()) {
            verify.asked = asked;
        }
    }

    /// The end of the hits of a chunk searched without the history: what the check needs of each
    /// bucket it touched is put at the end of `Searched::buckets`, and their chains are empty again.
    #[inline(never)]
    fn end_spec(&mut self) {
        let spec = self
            .spec
            .as_deref_mut()
            .expect("end_spec on a table that is not searched without the history");
        let mut ones = OnesOfChunk::NONE;
        for bucket in spec.touched.drain(..) {
            let b = &mut spec.buckets[bucket as usize];
            let (made, reach) = (b.made, b.reach);
            *b = SpecBucket::NEW;
            self.backbone[bucket as usize] = 0;
            if (made, reach) == (1, 0) {
                ones.add(bucket);
            } else {
                spec.found.buckets.push(BucketHistory {
                    bucket,
                    made,
                    reach,
                });
            }
        }
        spec.found.buckets.push_ones(&ones);
        spec.closed_level = i32::MIN;
        self.occupancy = 1;
    }

    /// The end of a chunk of `subject_len` letters on a table searched without the history
    /// (`advance_diag_table_offset`, before the offset moves): what it hands over is kept for the
    /// next hand-over, or the second scan goes on to its next chunk. One test on any other table.
    #[inline(always)]
    pub(super) fn spec_chunk_end(&mut self, subject_len: usize) {
        if self.spec.is_some() {
            self.end_spec_chunk(subject_len);
        }
    }

    /// `spec_chunk_end` on a table searched without the history.
    #[inline(never)]
    fn end_spec_chunk(&mut self, subject_len: usize) {
        if self.spec.as_ref().is_some_and(|s| !s.touched.is_empty()) {
            self.end_spec();
        }
        let Some(spec) = self.spec.as_deref_mut() else {
            return;
        };
        if let Some(verify) = spec.verify.as_deref_mut() {
            // (The first search's record stands: `Verify::first`.)
            spec.found.buckets.0.clear();
            verify.counts += std::mem::take(&mut spec.counts);
            verify.end_chunk(subject_len);
        } else {
            spec.found.end_chunk(subject_len as u32, &mut spec.counts);
        }
    }

    /// What was searched since the last hand-over: the lengths after it when it was searched on the
    /// one-thread table (`known`, or a worker's table that took it over, `take_over`), and the table
    /// goes on without the history; else its chunks (none on a table with the history).
    #[inline(never)]
    pub(super) fn hand_over(&mut self, known: bool) -> HandOver {
        if known || (self.handed_over.is_some() && self.spec.is_none()) {
            let after = ChainLengths::of_table(self);
            self.begin_spec();
            return HandOver::After(Box::new(after));
        }
        self.spec
            .as_deref_mut()
            .map_or(HandOver::Nothing, |spec| spec.found.hand_over())
    }

    /// `hand_over` of a database's sequence on a worker's table, `kept` when it has preliminary
    /// HSPs: `None` for one with neither those nor a hit, whose chunks' lengths wait for the next
    /// hand-over (at the latest `end_of_block`).
    #[inline]
    pub(super) fn hand_over_kept(&mut self, known: bool, kept: bool) -> Option<HandOver> {
        if !kept && !known {
            if let Some(spec) = self.spec.as_deref_mut() {
                if spec.found.buckets.0.is_empty() {
                    spec.found.end_quiet_sequence();
                    return None;
                }
            }
        }
        Some(self.hand_over(known))
    }

    /// Whether the table is a worker's (`begin_worker`), which hands its sequences over for the
    /// check. Any other table that searches sequences in ordinal order has the history.
    #[inline(always)]
    pub(super) fn is_worker(&self) -> bool {
        self.handed_over.is_some()
    }

    /// The end of a worker's block of sequences: the lengths of the chunks after its last hand-over
    /// (`Searched::before`), if any.
    #[cfg_attr(
        not(all(
            feature = "parallel",
            any(not(target_arch = "wasm32"), feature = "wasm-threads")
        )),
        allow(dead_code)
    )]
    pub(super) fn end_of_block(&mut self) -> Option<HandOver> {
        let found = &mut self.spec.as_deref_mut()?.found;
        (!found.is_empty()).then(|| found.hand_over())
    }

    /// Whether the table is searched without the history (`begin_spec`).
    pub(super) fn is_spec(&self) -> bool {
        self.spec.is_some()
    }

    /// What another table searched without the history right after this one's last chunk: its
    /// chunks are handed over with this table's own (`hand_over`). This table's offset stays:
    /// without the history no decision depends on it (every level and every hit of a chunk has the
    /// same offset). Nothing on a table with the history.
    #[cfg(all(
        feature = "parallel",
        any(not(target_arch = "wasm32"), feature = "wasm-threads")
    ))]
    pub(super) fn append_spec_chunks(&mut self, found: HandOver) {
        if let Some(spec) = self.spec.as_deref_mut() {
            spec.found.append(found);
        }
    }

    /// The end of a chunk that never reads the table and is never searched again (one that a
    /// megablast index covers, `mb_index_seeds.rs`), on a table searched without the history: what
    /// it noted (`note_saved`, `note_gapped`) belongs to no chunk of `Searched`. Nothing on any
    /// other table.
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

    /// An ungapped extension (LOSAT_TIMING's count, whose block it is called from), on a table
    /// searched without the history; nothing on any other table. (Not every insert follows one: a
    /// seed that LOSAT_X_BNSEEDBOUND rejects is inserted without its extension.)
    #[inline]
    pub(super) fn note_extended(&mut self) {
        if let Some(spec) = self.spec.as_deref_mut() {
            spec.counts.extended += 1;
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

    /// The level that decides a hit on `diag` at `s_off_pos`, which read `level` (0 for no cell): the
    /// hit is rejected when `s_off_pos` is before it. On a table searched without the history a
    /// rejected hit is noted for the check (`at_rejected_hit`); in the second scan (module doc) the
    /// largest level rejects the hits that are not looked at. `level` itself on any other table,
    /// after one test.
    ///
    /// `HISTORY`: the table has the history (`is_spec` is false), which the caller asked once for all
    /// its hits: no test.
    #[inline(always)]
    pub(super) fn decided<const HISTORY: bool>(
        &mut self,
        diag: i32,
        s_off_pos: i32,
        level: i32,
    ) -> i32 {
        if HISTORY {
            debug_assert!(self.spec.is_none());
            return level;
        }
        if let Some(spec) = self.spec.as_deref_mut() {
            if let Some(verify) = spec.verify.as_deref_mut() {
                return verify.decided(diag, s_off_pos, level);
            }
            if s_off_pos < level {
                spec.at_rejected_hit(diag, s_off_pos);
            }
        }
        level
    }

    /// The insert on a table searched without the history when it ends the bucket's open run (most
    /// inserts of short words do, after the bucket's first): every cell of the bucket is writable
    /// and the last one's rank does not count (module doc, item 5), so the first is written without
    /// a walk. `false`, with nothing done, for any other insert and in the second scan, which
    /// `insert_spec` makes.
    #[allow(clippy::too_many_arguments)]
    #[inline(always)]
    pub(super) fn insert_past_run(
        &mut self,
        bucket: usize,
        diag: i32,
        level: i32,
        hit_len: i32,
        hit_saved: bool,
        s_off: i32,
        window_size: i32,
    ) -> bool {
        let Some(spec) = self.spec.as_deref_mut() else {
            return false;
        };
        if spec.verify.is_some() || !spec.ends_run(bucket, s_off, level, 1 - window_size) {
            return false;
        }
        let cell = &mut self.chain[self.backbone[bucket] as usize];
        cell.diag = diag;
        cell.level = level;
        cell.hit_len = hit_len;
        cell.hit_saved = hit_saved;
        true
    }

    /// `insert_inl`'s statements on a table searched without the history: the same cell is written
    /// (the first writable one), a cell is made at the chain's tail instead of its head, and the
    /// bucket's reach and cells made are kept (module doc). The second scan inserts into the
    /// bucket's one-thread chain too. `s_off` is the inserting hit's `s_off_pos`, the one its
    /// decision was made with (na_ungapped.c:839, 939-941).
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
        let all_writable = spec.ends_run(bucket, s_off, level, 1 - window_size);
        if !all_writable {
            spec.goes_on(bucket, s_off, level);
        }
        if let Some(verify) = spec.verify.as_deref_mut() {
            verify.chains[bucket].insert(diag, level, s_off, window_size);
        }
        let mut index = self.backbone[bucket];
        let mut rank = 0u32;
        let mut first = 0u32;
        let mut last_rank = 0u32;
        if all_writable {
            // The first cell is the one to write, and the last one's rank is the number of cells
            // the run starts with, which does not count (module doc, item 5): no walk.
            first = index;
            index = 0;
        }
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
            b.reaches(last_rank);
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
