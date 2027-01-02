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
//!    that chunk's offset plus its length (a one-hit search refuses to scan a soft range that ends
//!    past the sequence, `core/subject_split.rs` `ScanData`), and the offset has moved on by that
//!    length and the window since, so every hit of this chunk has `s_off_pos` at least that level.
//!    Such a cell rejects no hit (as no cell: `last_hit` 0 rejects none either), and every insert of
//!    the chunk finds it stale (`s_off - level >= 0 > 1 - word_length`; run.rs `insert_inl`,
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
//!    So `L` 0 and `L` 1 give the same chain once a cell is made: the first cell made, behind every
//!    later one. An empty chain and one dead cell are one history, and `ChainLengths` may hold
//!    either number for it.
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
//! cell of an insert that had two writable cells or more (in the runs of 5 that count). A bucket
//! that makes one cell has reach 0, and after it the one-thread chain has `max(L, 1)` cells, which
//! is the history it had (item 3). So this is kept, and handed over, from a bucket's second cell on
//! (`SpecBucket`): most buckets have one, and their inserts (`insert_first`) keep only the cell.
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
//!    failing it.) While a bucket has one cell no run of it is closed: a run that goes on is as
//!    right as one that ends, and the reach of an insert with two writable cells is 2 at least, so
//!    it is above the cells made before either way.
//!
//!    Only the hits that are rejected or insert are looked at. A rejected hit is below a level of
//!    its bucket, so it ends no run, and an insert of this chunk wrote that level: it needs only
//!    the test against the closed runs (`at_rejected_hit`). A hit that is not rejected and is
//!    masked needs nothing: it writes no cell and is not saved, whether the one-thread table
//!    rejects it or not, and a run that it could have ended goes on to the next insert, which ends
//!    it when it is past the same levels, and else belongs to it. An insert has both tests
//!    (`at_insert`). The levels that count are those of the cells there are when a run ends: a level
//!    that a later one wrote over is read by no hit, in no chain.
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
//! A worker's long sequence, whose chunks the pool searches, is not merged by the worker (but the
//! first of the pass, whose history is known, and one that a MegaBLAST database index covers, whose
//! word finder reads no table: the worker merges these as their chunks come): each chunk's list and
//! what its search hands over stay apart (`DiagHashTable::apart`, `HandOver::Apart`). The hand-over
//! checks the chunks in order (`OrdinalCheck::passes_apart`). From the first one that does not pass on
//! it puts the history into its table and goes on there (`search_apart`), as a subject whose own table
//! has the history does: a chunk that does not pass is scanned a second time, and searched again where
//! that refuses it, alone. So the threads' timing decides nothing here. The chunks' lists are then the
//! one-thread ones, and what follows reads this sequence only: any thread merges them in chunk order,
//! filters, reaps and, with `-ungapped`, finishes the list while the hand-over goes on with the next
//! sequences (`x_in_order::InOrder`; `prelim_subject::merge_settled`), and the list is saved in ordinal
//! order.
//!
//! A lookup table of several NCBI batches has a hash for each, so all of this holds for each batch
//! apart; `query_batches.rs` hands their records over together and searches again the batches that do
//! not pass.
//!
//! Most sequences pass with any lengths: every reach of their chunks is 0. Such a sequence is never
//! searched again, so its hand-over can wait, but where its chunks are apart: its chunks' words stay
//! with the worker, and come with the next record of the same worker's block or, after the last one,
//! with the block (`hand_over_kept`, `HandOver::Later`, `end_of_block`).
//!
//! The memory it takes, beside the chains (`ChunkWords`): 4 bytes for a chunk (a hard range is a
//! chunk); when it made two cells or more in some buckets, 4 bytes more and 4 for each of them (12
//! for one with thousands of cells or a scan that stepped back); nothing per hit. A record is one
//! heap block with 36 bytes more (`Packed`). A sequence's entry in the block's list of results is
//! 56 bytes (32 without the hand-over). A long sequence's chunks keep their lists, before the
//! sequence's reap, and 64 bytes each. The blocks of a database count all of it within their
//! bound (`x_waiting_bytes`).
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
//! workers search (`subject_passes.rs`, `OrdinalOwner`), and the chunks of a long subject that the
//! pool searches (`prelim_subject.rs`, `ChunkMerge`). A second scan and a search again run on the
//! thread that hands over or merges, chunk after chunk. A window below 0 has its own table
//! (`neg_window.rs`) and is always searched on one thread (`run.rs` `search`), so that table has the
//! one-thread history.
//!
//! The one-hit seed stages in strips (`x_pair_seed.rs`, `x_pair_seed_na.rs`; LOSAT_X_BNUNITS) take
//! such a chunk too, from its start or from where its scan stopped. Their folds take the steps of
//! the scan's (`decided`, `insert_plain`), so a stage that one thread folds changes the table as the
//! scan does. A stage split by bucket (`x_pair_seed_part.rs`) gives each partition the table and its
//! state at the stage's start (`x_begin_part`), and a partition folds the hits of its buckets in the
//! order of the scan. By item 1 a bucket's chain, its bit in `Spec::several` and its `SpecBucket`
//! are then those of the scan. `Spec::closed_level` only spares a rejected hit the look at its
//! bucket: the largest one of the partition's own buckets does that too, as the bucket's own level
//! decides. The end of the stage puts the partitions' bits and buckets together, takes the largest
//! `closed_level` and adds the counts (`x_end_part`), so the chunk hands over the scan's words. The
//! chains do not come back: a stage is the last of its chunk's scan, and the chunk's end, which is
//! the next to use the table, only empties them. The second scan runs no stage: it looks at few hits.
//!
//! Two-hit tables (a window above 0: dc-megablast, and any contiguous word with `-window_size`)
//! do not use this when the scan ranges of the chunk ascend: which stale cell an insert writes then
//! changes no saved hit. A word is found by a lookup word that can be shorter: call the letters it
//! is longer by its lead. It starts at most its lead before its scan position, so a word scanned
//! after another one starts at most a lead before the other's scan position. An insert takes a cell
//! when the cell's level is before the insert's scan position by more than the window, one letter
//! and a slack, the smaller of the scan range and the window less a word's length
//! (na_ungapped.c:823, 418, 939-941; a single word's slack is 0 at least, :858, and what holds
//! below for a slack below 0 holds for 0 too, which takes fewer cells):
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
//! level is at most the offset less the window, plus the letters that a soft range ends past its
//! sequence, which are fewer than a word and at most the window (`core/subject_split.rs`
//! `ScanData`). So it rejects no word, every later word is out of its window, and it is too old
//! for a neighbouring diagonal.
//!
//! The exception is a database whose soft masks (`-db_soft_mask`) are stored out of order: a
//! chunk's scan ranges are the complement of its masks in their stored order and can step back
//! (`PrelimBatch::ranges_can_step_back`). After such a step a cell that was stale can
//! reject a word, and which cells are left depends on the chains' lengths, as with one hit.
//! Nothing here checks a two-hit table, so such a search has no workers: its preliminary stage
//! searches the sequences and their chunks in order on the one-thread table
//! (`ScanBatch::one_table`). Where the pool's threads run the seed stage of a chunk (idle
//! ones, LOSAT_X_BNUNITS), its partitions start from that table's chains and give them back
//! (`x_pair_seed_part.rs`). (With one hit no step above needs ascending ranges.)
//!
//! The diagonal array (queries of at most 8,000 letters) needs no order, also when the scan steps
//! back. It has one cell for a diagonal, which every insert of the diagonal writes, so no insert
//! depends on what another diagonal's cell holds. And a cell of an earlier chunk decides as no cell
//! at every position of this one, not only at the first: its level is at most the offset less the
//! window, plus fewer letters than a word and at most the window (above), and no position of this
//! chunk is below the offset. What the chunk's own inserts left is the same on every thread.

use super::database::XWaitingBytes;
use super::{DiagHashTable, OffsetPair, PrelimHit, DIAGHASH_NUM_BUCKETS};
use std::sync::atomic::{AtomicU64, Ordering};

/// The counters of the summary line `print_summary` (LOSAT_X_STATS): the sequences and chunks that a
/// hand-over or a merge scanned a second time, those of them that it searched again, and the letters
/// of these.
static X_SECOND_SCANS: AtomicU64 = AtomicU64::new(0);
static X_SEARCHED_AGAIN: AtomicU64 = AtomicU64::new(0);
static X_LETTERS_AGAIN: AtomicU64 = AtomicU64::new(0);

/// The summary line `main` prints at exit under LOSAT_X_STATS, when a second scan ran.
pub(super) fn print_summary() {
    let scans = X_SECOND_SCANS.load(Ordering::Relaxed);
    if crate::utils::xstats::on() && scans > 0 {
        crate::report::ostream::diag_line!(
            "[X_STATS] DIAGSPEC second_scans={} again={} letters={}",
            scans,
            X_SEARCHED_AGAIN.load(Ordering::Relaxed),
            X_LETTERS_AGAIN.load(Ordering::Relaxed)
        );
    }
}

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

/// A bucket of a table searched without the history whose chain has two cells or more
/// (`Spec::several`). A bucket with one has no state: whatever its length in the one-thread table,
/// its cell is the first of the chain there too, so its decisions are the one-thread ones.
#[derive(Clone, Copy, Debug, Default)]
struct SpecBucket {
    /// The last cell of its chain, the cells the chunk made, and its reach over the runs that count
    /// (`u32::MAX`: the scan stepped back into a closed run).
    tail: u32,
    made: u32,
    reach: u32,
    /// The cells made before the open run.
    run_made: u32,
    /// The largest level written since the chain had one cell, that cell's level included, and at
    /// the end of the last closed run.
    max_level: i32,
    closed_level: i32,
}

impl SpecBucket {
    /// The bucket whose chain is cell `cell`, of `level`, when it gets a second one: no run of it
    /// was closed.
    fn of_one(cell: u32, level: i32) -> Self {
        Self {
            tail: cell,
            made: 1,
            reach: 0,
            run_made: 0,
            max_level: level,
            closed_level: i32::MIN,
        }
    }

    /// The last writable cell of an insert, of rank `rank` (0 for an insert with one writable cell),
    /// in the open run, which counts when it is above the cells the run started with.
    #[inline]
    fn note_rank(&mut self, rank: u32) {
        if rank > self.run_made {
            self.reach = self.reach.max(rank);
        }
    }
}

/// The state of a table searched without the history (`DiagHashTable::spec`).
pub(super) struct Spec {
    /// The buckets of the chunk whose chain has two cells or more, a bit each (not kept up in the
    /// second scan, which hands nothing over).
    several: [u64; LANES],
    /// The state of each bucket of `several` (what another bucket has here is of an earlier chunk).
    buckets: Vec<SpecBucket>,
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
            several: [0; LANES],
            buckets: vec![SpecBucket::default(); DIAGHASH_NUM_BUCKETS],
            closed_level: i32::MIN,
            counts: ChunkCounts::default(),
            found: Searched::default(),
            verify: None,
        }
    }

    /// A hit at `s_off_pos` that the search rejected: below the levels of a closed run of its
    /// bucket no length passes (module doc, item 5). The scan does not step back in general, so
    /// this is one test per rejected hit. (A bucket with one cell closed no run: what it has here is
    /// not read.)
    #[inline(always)]
    fn at_rejected_hit(&mut self, diag: i32, s_off_pos: i32) {
        if s_off_pos < self.closed_level {
            let b = &mut self.buckets[bucket_of(diag)];
            if s_off_pos < b.closed_level {
                b.reach = u32::MAX;
            }
        }
    }

    /// The insert of a hit at `s_off_pos` into a bucket with two cells or more, before it writes
    /// `level`: when the hit is past every level of the bucket by a word's length (`word`), the open
    /// run ends (module doc, item 5). Whether it ended: then every cell of the bucket is writable.
    fn at_insert(&mut self, bucket: usize, s_off_pos: i32, level: i32, word: i32) -> bool {
        let b = &mut self.buckets[bucket];
        if s_off_pos - word >= b.max_level {
            b.run_made = b.made;
            b.closed_level = b.max_level;
            self.closed_level = self.closed_level.max(b.max_level);
            // (The level written is at least `s_off_pos`: module doc, the one-hit decisions.)
            debug_assert!(level >= b.max_level);
            b.max_level = level;
            return true;
        }
        if s_off_pos < b.closed_level {
            b.reach = u32::MAX;
        }
        b.max_level = b.max_level.max(level);
        false
    }

    /// The end of a chunk of `len` letters in a first search: what the check needs of the buckets
    /// with two cells or more is put at the end of `Searched::words` (`ChunkWords`). (The caller
    /// empties the chains.)
    #[inline]
    fn end_chunk(&mut self, len: u32) {
        debug_assert!(
            len < HISTORIES,
            "a subject's length is a signed 4-byte integer"
        );
        self.found.counts += std::mem::take(&mut self.counts);
        if self.several == [0; LANES] {
            self.found.words.push(len);
        } else {
            self.keep_histories(len);
        }
    }

    /// `end_chunk` with a bucket with two cells or more.
    fn keep_histories(&mut self, len: u32) {
        let words = &mut self.found.words;
        let start = words.len();
        words.extend([len | HISTORIES, 0]);
        for (lane, several) in self.several.iter_mut().enumerate() {
            let mut left = std::mem::take(several);
            while left != 0 {
                let bucket = lane * u64::BITS as usize + left.trailing_zeros() as usize;
                left &= left - 1;
                let SpecBucket { made, reach, .. } = self.buckets[bucket];
                self.found.asks |= reach != 0;
                let bucket = bucket as u16;
                push_history(
                    words,
                    BucketHistory {
                        bucket,
                        made,
                        reach,
                    },
                );
            }
        }
        words[start + 1] = (words.len() - start - 2) as u32;
        self.closed_level = i32::MIN;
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
    first: Packed,
    /// Where the chunk that comes next starts in `first`'s chunks.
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
    fn new(lengths: ChainLengths, first: Packed) -> Self {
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
        let chunk = next_chunk(&mut &self.first.chunks()[self.next..]);
        for b in chunk.iter().flat_map(ChunkWords::histories) {
            let dead = self.lengths.of(b.bucket);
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
        let chunks = self.first.chunks();
        let mut left = &chunks[self.next..];
        match next_chunk(&mut left) {
            Some(chunk) if chunk.len as usize == subject_len => {
                for b in chunk.histories() {
                    let chain = &self.chains[b.bucket as usize];
                    let len = self.lengths.of(b.bucket);
                    self.lengths.len[b.bucket as usize] = if chain.followed {
                        len + chain.head.len() as u32
                    } else {
                        len.max(b.made)
                    };
                }
                self.next = chunks.len() - left.len();
            }
            _ => self.refused = true,
        }
        self.lengths.end_chunk(subject_len);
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

/// What the search without the history hands over of a bucket with two cells or more: the cells it
/// made and its reach.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) struct BucketHistory {
    pub(super) bucket: u16,
    pub(super) made: u32,
    pub(super) reach: u32,
}

/// The groups of 64 buckets (`Spec::several`).
const LANES: usize = DIAGHASH_NUM_BUCKETS / u64::BITS as usize;
const _: () = assert!(DIAGHASH_NUM_BUCKETS.is_power_of_two() && LANES > 0);

/// What a chunk searched without the history hands over, in the words it waits in. First the chunk's
/// length, which moves the one-thread offset (`ChainLengths::end_chunk`); a subject's length is a
/// signed 4-byte integer, so the word's highest bit is free. A chunk that made two cells or more in
/// some buckets has `HISTORIES` set in it, and after it the number of the words of `others`, and
/// `others`, the `BucketHistory` of each of these buckets. Any other chunk has the one word: it
/// passes with any lengths and leaves them as they are.
///
/// A history is one word: the bucket in the low `BUCKET_BITS`, the cells made in the next
/// `MADE_BITS`, the reach in the rest. One whose cells or reach need more has `WIDE` for its reach,
/// and two words follow, its cells made and its reach.
struct ChunkWords<'a> {
    len: u32,
    others: &'a [u32],
}

const HISTORIES: u32 = 1 << 31;
const BUCKET_BITS: u32 = DIAGHASH_NUM_BUCKETS.trailing_zeros();
const MADE_BITS: u32 = 11;
/// The largest reach a word has room for.
const WIDE: u32 = u32::MAX >> (BUCKET_BITS + MADE_BITS);

/// The chunk at the start of `words`, which then start at the next one; `None` at their end.
#[inline]
fn next_chunk<'a>(words: &mut &'a [u32]) -> Option<ChunkWords<'a>> {
    let (&len, rest) = words.split_first()?;
    if len < HISTORIES {
        *words = rest;
        return Some(ChunkWords { len, others: &[] });
    }
    let (&size, rest) = rest.split_first()?;
    let (others, rest) = rest.split_at(size as usize);
    *words = rest;
    Some(ChunkWords {
        len: len % HISTORIES,
        others,
    })
}

impl ChunkWords<'_> {
    /// The buckets with two cells or more.
    #[inline]
    fn histories(&self) -> impl Iterator<Item = BucketHistory> + '_ {
        let mut words = self.others.iter().copied();
        std::iter::from_fn(move || {
            let word = words.next()?;
            let reach = word >> (BUCKET_BITS + MADE_BITS);
            let (made, reach) = if reach == WIDE {
                (words.next()?, words.next()?)
            } else {
                ((word >> BUCKET_BITS) % (1 << MADE_BITS), reach)
            };
            Some(BucketHistory {
                bucket: (word % DIAGHASH_NUM_BUCKETS as u32) as u16,
                made,
                reach,
            })
        })
    }
}

/// `b` at the end of the `others` that `words` end with (`ChunkWords`).
fn push_history(words: &mut Vec<u32>, b: BucketHistory) {
    let word = |made: u32, reach: u32| {
        u32::from(b.bucket) | (made << BUCKET_BITS) | (reach << (BUCKET_BITS + MADE_BITS))
    };
    if b.made >> MADE_BITS == 0 && b.reach < WIDE {
        words.push(word(b.made, b.reach));
    } else {
        words.extend([word(0, WIDE), b.made, b.reach]);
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

/// What the chunks of a sequence searched without the history hand over for the check in ordinal
/// order (module doc, on the memory it takes).
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub(super) struct Searched {
    /// The chunks (`ChunkWords`) searched since the last hand-over, in the order of the search:
    /// first, up to `start`, those of sequences that pass with any lengths, then the sequence's.
    words: Vec<u32>,
    start: usize,
    /// Whether the sequence needs the check: a reach of its chunks is not 0.
    asks: bool,
    /// What the sequence's chunks added to the search's counters.
    counts: ChunkCounts,
}

impl Searched {
    /// The end of a sequence whose chunks pass with any lengths: it is never searched again, and its
    /// chunks wait for the next hand-over.
    #[inline]
    fn end_passing_sequence(&mut self) {
        debug_assert!(!self.asks);
        self.start = self.words.len();
        self.counts = ChunkCounts::default();
    }

    /// Whether nothing waits for a hand-over.
    fn is_empty(&self) -> bool {
        self.words.is_empty()
    }

    /// All of it, to hand over; one chunk without a hit takes no heap. The buffer stays for the next
    /// sequence, with the room of a usual one.
    fn hand_over(&mut self) -> HandOver {
        if self.is_empty() {
            return HandOver::Nothing;
        }
        let scans = self.counts.scans;
        let only_scans = ChunkCounts {
            scans,
            ..ChunkCounts::default()
        };
        let found = match self.words[..] {
            [len] if self.counts == only_scans => HandOver::Quiet { len },
            _ => HandOver::Searched(Packed::of(self)),
        };
        self.words.clear();
        self.words.shrink_to(DIAGHASH_NUM_BUCKETS);
        self.start = 0;
        self.asks = false;
        self.counts = ChunkCounts::default();
        found
    }
}

/// A `Searched` while it waits for the hand-over: one heap block. First its `start` and its counts
/// (`HEAD` words), then its words.
#[derive(Clone, Debug, PartialEq, Eq)]
pub(super) struct Packed(Box<[u32]>);

impl Packed {
    const HEAD: usize = 9;

    fn of(found: &Searched) -> Self {
        let counts = &found.counts;
        let mut packed = Vec::with_capacity(Self::HEAD + found.words.len());
        let halves = |count: u64| [count as u32, (count >> 32) as u32];
        let [e, f] = halves(counts.extended);
        let [s, t] = halves(counts.saved);
        let [c, d] = halves(counts.scans);
        let [g, h] = halves(counts.gapped);
        packed.extend_from_slice(&[found.start as u32, e, f, s, t, c, d, g, h]);
        packed.extend_from_slice(&found.words);
        Self(packed.into_boxed_slice())
    }

    /// `Searched::counts`.
    pub(super) fn counts(&self) -> ChunkCounts {
        let count = |i: usize| u64::from(self.0[i]) | (u64::from(self.0[i + 1]) << 32);
        ChunkCounts {
            extended: count(1),
            saved: count(3),
            scans: count(5),
            gapped: count(7),
        }
    }

    /// The chunks of the sequences before the sequence, which pass with any lengths, and its own.
    #[inline]
    fn parts(&self) -> (&[u32], &[u32]) {
        self.0[Self::HEAD..].split_at(self.0[0] as usize)
    }

    fn chunks(&self) -> &[u32] {
        self.parts().1
    }

    /// The letters of the sequence's chunks.
    fn letters(&self) -> u64 {
        let mut chunks = self.chunks();
        std::iter::from_fn(|| next_chunk(&mut chunks))
            .map(|chunk| u64::from(chunk.len))
            .sum()
    }
}

/// What the search of a sequence, or of a chunk of a long subject, hands over in ordinal order.
#[derive(Debug)]
pub(super) enum HandOver {
    /// Nothing to do: a table that needs no check, or a sequence without a chunk.
    Nothing,
    /// The sequence passes with any lengths, and its chunks come with a later record of the same
    /// worker's block (`DiagHashTable::hand_over_kept`): it is not handed over yet.
    Later,
    /// One chunk of `len` letters searched without the history that passes with any lengths and
    /// added nothing to the counters but its scan.
    Quiet { len: u32 },
    /// Searched without the history: its chunks, to check.
    Searched(Packed),
    /// A long sequence whose chunks the pool searched without the history: its chunks, to check
    /// (`OrdinalCheck::passes_apart`) and then to merge.
    Apart(Box<Apart>),
    /// Searched or merged on the one-thread table (`begin_first`): the lengths after it.
    After(Box<ChainLengths>),
}

/// A chunk of a worker's long sequence before the merge: what the merge reads of it, its list, and what
/// its search handed over until it is settled.
#[derive(Debug)]
pub(super) struct KeptChunk {
    pub(super) offset: usize,
    pub(super) overlap: usize,
    pub(super) hits: Vec<PrelimHit>,
    /// Where the list is cut down (`drop_contained_prelim_hits`), its order for a merge with the
    /// chunks before it, empty for that of `hits`.
    pub(super) merge_order: Vec<u32>,
    pub(super) found: HandOver,
}

#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
impl KeptChunk {
    /// `chunk` with its whole list `hits`; what its search handed over is still to come.
    pub(super) fn of(chunk: &super::SubjectChunk, hits: Vec<PrelimHit>) -> Self {
        KeptChunk {
            offset: chunk.offset,
            overlap: chunk.overlap,
            hits,
            merge_order: Vec::new(),
            found: HandOver::Nothing,
        }
    }
}

/// A worker's long sequence before its merge (`HandOver::Apart`).
#[derive(Debug)]
pub(super) struct Apart {
    /// The chunks (`ChunkWords`) of the sequences before it that wait in the worker's table
    /// (`HandOver::Later`).
    before: Vec<u32>,
    /// Its own chunks, in order.
    pub(super) chunks: Vec<KeptChunk>,
}

/// The heap bytes it holds.
impl XWaitingBytes for HandOver {
    fn x_waiting_bytes(&self) -> usize {
        match self {
            Self::Nothing | Self::Later | Self::Quiet { .. } => 0,
            Self::Searched(found) => std::mem::size_of_val(&*found.0),
            Self::Apart(apart) => {
                let of = |chunk: &KeptChunk| {
                    (chunk.hits.x_waiting_bytes())
                        .saturating_add(chunk.merge_order.x_waiting_bytes())
                        .saturating_add(chunk.found.x_waiting_bytes())
                };
                std::mem::size_of::<Apart>()
                    .saturating_add(apart.before.x_waiting_bytes())
                    .saturating_add(apart.chunks.x_waiting_bytes())
                    .saturating_add(apart.chunks.iter().map(of).sum())
            }
            Self::After(lengths) => std::mem::size_of::<ChainLengths>()
                .saturating_add(std::mem::size_of_val(lengths.len.as_slice())),
        }
    }
}

/// The chain length of each bucket of NCBI's one-thread table between two chunks, and the
/// one-thread offset that decides when that table is emptied.
#[derive(Clone, Debug)]
pub(super) struct ChainLengths {
    /// The length of each bucket; 0 may stand for 1, which is the same history (module doc, item 3).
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

    /// `other`'s lengths and offset, in this one's buffer.
    fn set_to(&mut self, other: &Self) {
        self.len.copy_from_slice(&other.len);
        self.offset = other.offset;
    }

    /// The length of `bucket`.
    #[inline]
    fn of(&self, bucket: u16) -> u32 {
        self.len[usize::from(bucket)]
    }

    /// The lengths and the offset of a table searched in ordinal order (NCBI's one-thread table
    /// between two chunks).
    pub(super) fn of_table(table: &DiagHashTable) -> Self {
        let mut lengths = Self {
            len: vec![0; DIAGHASH_NUM_BUCKETS],
            offset: table.offset,
            window: table.window,
        };
        lengths.take_table(table);
        lengths
    }

    /// The check of `chunk`, searched without the history (module doc): `true` when every bucket's
    /// reach is at most its length, with the lengths after it; `false` (lengths unchanged) when not.
    /// The caller then ends the chunk (`end_chunk`) with its length.
    #[inline]
    fn take(&mut self, chunk: &ChunkWords<'_>) -> bool {
        let passes = chunk.histories().all(|b| b.reach <= self.of(b.bucket));
        if passes {
            self.after(chunk);
        }
        passes
    }

    /// The lengths after `chunk`, which passes (`take`).
    #[inline]
    fn after(&mut self, chunk: &ChunkWords<'_>) {
        for b in chunk.histories() {
            let len = &mut self.len[usize::from(b.bucket)];
            debug_assert!(b.reach <= *len);
            *len = (*len).max(b.made);
        }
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
    /// The checks of the NCBI batches after the first one of the lookup table (`query_batches.rs`),
    /// which the functions here leave alone.
    pub(super) more: Vec<OrdinalCheck>,
}

impl OrdinalCheck {
    /// The check of a stage whose one-thread table is new (blast_extend.c:122-134).
    pub(super) fn new(window: i32) -> Self {
        Self {
            lengths: ChainLengths::new(window),
            before: ChainLengths::new(window),
            more: Vec::new(),
        }
    }

    /// The check of the chunks that follow what `table`, NCBI's one-thread table, has searched (the
    /// merge of a long subject's chunks).
    #[cfg(all(
        feature = "parallel",
        any(not(target_arch = "wasm32"), feature = "wasm-threads")
    ))]
    pub(super) fn of_table(table: &DiagHashTable) -> Self {
        let lengths = ChainLengths::of_table(table);
        Self {
            before: lengths.clone(),
            lengths,
            more: Vec::new(),
        }
    }

    /// What a search handed over, in ordinal order: `Ok` when nothing more is to do, with the
    /// lengths after it: it was searched on the one-thread table, or every bucket of its chunks
    /// passes. Else what it handed over, with the lengths at its start, for `search_again`.
    pub(super) fn accepts(&mut self, found: HandOver) -> Result<(), Packed> {
        let found = match found {
            HandOver::Nothing | HandOver::Later => return Ok(()),
            HandOver::Quiet { len } => {
                self.lengths.end_chunk(len as usize);
                return Ok(());
            }
            HandOver::After(lengths) => {
                self.lengths = *lengths;
                return Ok(());
            }
            HandOver::Searched(found) => found,
            HandOver::Apart(_) => unreachable!("a long sequence is settled by `passes_apart`"),
        };
        let (before, mut chunks) = found.parts();
        self.pass(before);
        let mut first = true;
        while let Some(chunk) = next_chunk(&mut chunks) {
            // A chunk that does not pass leaves the lengths as they were at its start, so only a
            // sequence of more than one chunk needs the lengths before it.
            if first && !chunks.is_empty() {
                self.before.set_to(&self.lengths);
            }
            if !self.lengths.take(&chunk) {
                if !first {
                    self.lengths.set_to(&self.before);
                }
                return Err(found);
            }
            self.lengths.end_chunk(chunk.len as usize);
            first = false;
        }
        Ok(())
    }

    /// The lengths after `chunks` (`ChunkWords`), which pass with any lengths.
    fn pass(&mut self, mut chunks: &[u32]) {
        while let Some(chunk) = next_chunk(&mut chunks) {
            self.lengths.after(&chunk);
            self.lengths.end_chunk(chunk.len as usize);
        }
    }

    /// The check of the long sequence `apart` in chunk order: `true` when every chunk passes, with the
    /// lengths after the sequence. Else the lengths are those at the start of the first chunk that does
    /// not, and `search_apart` goes on from there. The chunks that pass are settled: they hand nothing
    /// over any more.
    pub(super) fn passes_apart(&mut self, apart: &mut Apart) -> bool {
        self.pass(&std::mem::take(&mut apart.before));
        apart.chunks.iter_mut().all(|chunk| {
            let found = std::mem::replace(&mut chunk.found, HandOver::Nothing);
            match self.accepts(found) {
                Ok(()) => true,
                Err(found) => {
                    chunk.found = HandOver::Searched(found);
                    false
                }
            }
        })
    }

    /// The chunks of the long sequence `apart` from the first one that does not pass on
    /// (`passes_apart`): `search`, its search, on the one-thread table at that chunk's start (the table
    /// that `table` gives of `state`), which holds the chunks (`DiagHashTable::apart`). In place of
    /// searching them it settles them in order and leaves the one-thread table after them, whose
    /// lengths are taken. After an error, and after a failed read, whose error the sequence's block
    /// keeps, `apart` has no chunk (where its masks cannot be read again it has them as they were, and
    /// the batch fails).
    pub(super) fn search_apart<S, E>(
        &mut self,
        apart: &mut Apart,
        state: &mut S,
        table: impl Fn(&mut S) -> &mut DiagHashTable,
        search: impl FnOnce(&mut S) -> Result<(), E>,
    ) -> Result<(), E> {
        self.begin_again(table(state));
        table(state).apart = std::mem::take(&mut apart.chunks);
        let searched = search(state);
        let table = table(state);
        let chunks = std::mem::take(&mut table.apart);
        self.lengths.take_table(table);
        self.lengths.offset = table.offset;
        searched?;
        apart.chunks = chunks;
        Ok(())
    }

    /// The second scan of the sequence or chunk of `found`, which did not pass (`accepts`), by
    /// `search` on the table that `table` gives of `state` (module doc): `None` when every decision
    /// was the one-thread one. Else what `search` gives on the one-thread table at the sequence's start.
    /// Either way the lengths move past the sequence. `take_back` takes the counts of what does not
    /// stand out of the search's counters: the second scan's, and the first search's when the
    /// sequence is searched again. An error of `search` is returned at once.
    pub(super) fn search_again<S, R, E>(
        &mut self,
        found: Packed,
        state: &mut S,
        table: impl Fn(&mut S) -> &mut DiagHashTable,
        take_back: impl Fn(ChunkCounts),
        mut search: impl FnMut(&mut S) -> Result<R, E>,
    ) -> Result<Option<R>, E> {
        let first_search = found.counts();
        let letters = found.letters();
        X_SECOND_SCANS.fetch_add(1, Ordering::Relaxed);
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
        X_SEARCHED_AGAIN.fetch_add(1, Ordering::Relaxed);
        X_LETTERS_AGAIN.fetch_add(letters, Ordering::Relaxed);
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

/// Takes `counts`, of a search whose results do not stand, out of `good_init_extends` (of the NCBI
/// batch whose hash noted them, `query_batches::BatchExtensions`), where the search counted its
/// saved hits or where that count is added in the end, and out of the batch's LOSAT_TIMING counters
/// `timing`. (LOSAT_TIMING's times keep every search: each took its time.) A count that is added
/// later leaves `good_init_extends` below 0 until then: atomic arithmetic wraps.
pub(super) fn take_back(
    counts: ChunkCounts,
    good_init_extends: &std::sync::atomic::AtomicU64,
    timing: Option<&super::BlastnTiming>,
) {
    use std::sync::atomic::Ordering::Relaxed;
    good_init_extends.fetch_sub(counts.saved, Relaxed);
    if let Some(timing) = timing {
        timing.ungapped_calls.fetch_sub(counts.extended, Relaxed);
        timing.scan_calls.fetch_sub(counts.scans, Relaxed);
        timing.gapped_calls.fetch_sub(counts.gapped, Relaxed);
    }
}

impl DiagHashTable {
    /// Keeps what the pool found in the next chunk of a long sequence for the sequence's hand-over
    /// (`hand_over`), on the table of the worker that searches the sequence; or the chunk settled, on
    /// the table of the hand-over (`OrdinalCheck::search_apart`). The list keeps no spare
    /// room: it waits.
    #[cfg(all(
        feature = "parallel",
        any(not(target_arch = "wasm32"), feature = "wasm-threads")
    ))]
    pub(super) fn keep_apart(&mut self, mut chunk: KeptChunk) {
        chunk.hits.shrink_to_fit();
        self.apart.push(chunk);
    }

    /// The start of a chunk searched without the history: empty chains, cells made at the tails
    /// (`insert_spec`), each bucket's reach kept until the chunk's end
    /// (`Spec::end_chunk`).
    pub(super) fn begin_spec(&mut self) {
        if self.spec.is_none() {
            self.backbone.fill(0);
            self.occupancy = 1;
            self.spec = Some(Box::new(Spec::new()));
        }
        // (The end of the previous chunk emptied its chains.)
        debug_assert!(self.backbone.iter().all(|&head| head == 0));
        debug_assert!((self.spec.as_ref()).is_some_and(|spec| spec.several == [0; LANES]));
    }

    /// The start of a chunk searched on the one-thread table: `lengths` dead cells per bucket
    /// (module doc, items 2-3), NCBI's form.
    pub(super) fn begin_exact(&mut self, lengths: &ChainLengths) {
        self.spec = None;
        self.offset = lengths.offset;
        self.backbone.fill(0);
        self.occupancy = 1;
        for bucket in 0..DIAGHASH_NUM_BUCKETS {
            for _ in 0..lengths.of(bucket as u16) {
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
    fn begin_verify(&mut self, lengths: ChainLengths, first: Packed) {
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
        let accepted = !verify.refused && verify.next == verify.first.chunks().len();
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
        let Some(spec) = self.spec.as_deref_mut() else {
            return;
        };
        if let Some(verify) = spec.verify.as_deref_mut() {
            // (The first search's record stands: `Verify::first`.)
            verify.counts += std::mem::take(&mut spec.counts);
            verify.end_chunk(subject_len);
        } else {
            spec.end_chunk(subject_len as u32);
        }
        if self.occupancy > 1 {
            self.backbone.fill(0);
            self.occupancy = 1;
        }
    }

    /// What was searched since the last hand-over: the lengths after it when it was searched on the
    /// one-thread table (`known`), and the table goes on without the history; else its chunks (none
    /// on a table with the history), with the lists of a long sequence's.
    #[inline(never)]
    pub(super) fn hand_over(&mut self, known: bool) -> HandOver {
        if known {
            let after = ChainLengths::of_table(self);
            self.begin_spec();
            return HandOver::After(Box::new(after));
        }
        let Some(spec) = self.spec.as_deref_mut() else {
            return HandOver::Nothing;
        };
        if self.apart.is_empty() {
            return spec.found.hand_over();
        }
        let Searched {
            mut words, start, ..
        } = std::mem::take(&mut spec.found);
        debug_assert_eq!(start, words.len(), "its own chunks are apart");
        words.shrink_to_fit();
        HandOver::Apart(Box::new(Apart {
            before: words,
            chunks: std::mem::take(&mut self.apart),
        }))
    }

    /// `hand_over` of a database's sequence on a worker's table, `kept` when it has preliminary
    /// HSPs. One whose chunks pass with any lengths waits for the next hand-over (at the latest
    /// `end_of_block`): `HandOver::Later` when it is kept, `None` when there is nothing to keep. A long
    /// one whose chunks are apart never waits: its list is made after it.
    #[inline]
    pub(super) fn hand_over_kept(&mut self, known: bool, kept: bool) -> Option<HandOver> {
        if !known && self.apart.is_empty() {
            if let Some(spec) = self.spec.as_deref_mut() {
                if !spec.found.asks {
                    spec.found.end_passing_sequence();
                    return kept.then_some(HandOver::Later);
                }
            }
        }
        Some(self.hand_over(known))
    }

    /// Whether the sequence just searched without the history may wait for a later hand-over
    /// (`hand_over_kept`).
    pub(super) fn can_wait(&self) -> bool {
        self.apart.is_empty() && self.spec.as_deref().is_some_and(|spec| !spec.found.asks)
    }

    /// The end of a worker's block of sequences: the chunks after its last hand-over, if any.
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

    /// Whether the table is searched without the history (`begin_spec`): between two sequences, a
    /// worker's table, which hands them over for the check. Any other table that searches sequences
    /// in ordinal order has the history.
    #[inline(always)]
    pub(super) fn is_spec(&self) -> bool {
        self.spec.is_some()
    }

    /// A partition's table at the start of a one-hit seed stage in strips on `stage`, whose cells it
    /// has: the state of a table searched without the history too, with no counts of its own; none
    /// where `stage` has the history (module doc, "Where it is used").
    pub(super) fn x_begin_part(&mut self, stage: &DiagHashTable) {
        let Some(from) = stage.spec.as_deref() else {
            self.spec = None;
            return;
        };
        debug_assert!(from.verify.is_none(), "a seed stage in the second scan");
        let spec = self.spec.get_or_insert_with(|| Box::new(Spec::new()));
        spec.several = from.several;
        if from.several != [0; LANES] {
            spec.buckets.copy_from_slice(&from.buckets);
        }
        spec.closed_level = from.closed_level;
        spec.counts = ChunkCounts::default();
    }

    /// The end of a one-hit seed stage in strips on a table searched without the history: takes
    /// over what the partition `part` (`x_begin_part`) keeps for the check of its buckets (`owns`).
    /// The chains stay those of the stage's start, for the chunk's end to empty: no insert may
    /// follow.
    pub(super) fn x_end_part(&mut self, part: &DiagHashTable, owns: impl Fn(usize) -> bool) {
        let (Some(spec), Some(found)) = (self.spec.as_deref_mut(), part.spec.as_deref()) else {
            debug_assert!(false, "a partition or its stage has the history");
            return;
        };
        for (lane, &several) in found.several.iter().enumerate() {
            let mut left = several;
            while left != 0 {
                let bucket = lane * u64::BITS as usize + left.trailing_zeros() as usize;
                if owns(bucket) {
                    spec.several[lane] |= left & left.wrapping_neg();
                    spec.buckets[bucket] = found.buckets[bucket];
                }
                left &= left - 1;
            }
        }
        spec.closed_level = spec.closed_level.max(found.closed_level);
        spec.counts += found.counts;
    }

    /// Tests: `x_begin_part`, with the counts so far.
    #[cfg(all(
        test,
        feature = "parallel",
        any(not(target_arch = "wasm32"), feature = "wasm-threads")
    ))]
    pub(super) fn test_copy_spec(&mut self, from: &DiagHashTable) {
        self.x_begin_part(from);
        if let (Some(spec), Some(from)) = (self.spec.as_deref_mut(), from.spec.as_deref()) {
            spec.counts = from.counts;
        }
    }

    /// Tests: of the chunk so far, on a table searched without the history, the buckets with two
    /// cells or more, and of these the ones with a closed run, with a reach a length can pass, and
    /// with the one no length passes.
    #[cfg(all(
        test,
        feature = "parallel",
        any(not(target_arch = "wasm32"), feature = "wasm-threads")
    ))]
    pub(super) fn test_buckets(&self) -> [usize; 4] {
        let spec = self.spec.as_deref().expect("a table without the history");
        let mut found = [0; 4];
        for (bucket, b) in spec.buckets.iter().enumerate() {
            if spec.several[bucket / 64] >> (bucket % 64) & 1 != 0 {
                found[0] += 1;
                found[1] += usize::from(b.run_made > 0);
                found[2] += usize::from(b.reach > 0 && b.reach < u32::MAX);
                found[3] += usize::from(b.reach == u32::MAX);
            }
        }
        found
    }

    /// Tests: the end of a chunk of `subject_len` letters on a table searched without the history,
    /// and what it hands over: its words, its ungapped extensions and its scans.
    #[cfg(all(
        test,
        feature = "parallel",
        any(not(target_arch = "wasm32"), feature = "wasm-threads")
    ))]
    pub(super) fn test_end_chunk(&mut self, subject_len: usize) -> (Vec<u32>, u64, u64) {
        self.end_spec_chunk(subject_len);
        let spec = self
            .spec
            .as_deref_mut()
            .expect("a table without the history");
        assert_eq!((spec.several, spec.closed_level), ([0; LANES], i32::MIN));
        let found = std::mem::take(&mut spec.found);
        (found.words, found.counts.extended, found.counts.scans)
    }

    /// The end of a chunk that never reads the table and is never searched again (one that a
    /// megablast index covers, `mb_index_seeds.rs`), on a table searched without the history: what
    /// it noted (`note_gapped`) belongs to no chunk of `Searched`. Nothing on any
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
    /// largest level rejects the hits that are not looked at. `level` itself on any other table.
    ///
    /// The caller asked before its hits: `HISTORY`, that the table has the history (`is_spec` is
    /// false: no test), once for a chunk or a batch of pairs, and `verify`, whether it is in the second
    /// scan (`is_verify`), for the batch or for a subject word (`na_scan::word_hits`).
    #[inline(always)]
    pub(super) fn decided<const HISTORY: bool>(
        &mut self,
        verify: bool,
        diag: i32,
        s_off_pos: i32,
        level: i32,
    ) -> i32 {
        if HISTORY {
            debug_assert!(self.spec.is_none());
            return level;
        }
        debug_assert_eq!(verify, self.is_verify());
        if verify {
            return self.decided_again(diag, s_off_pos, level);
        }
        if s_off_pos < level {
            if let Some(spec) = self.spec.as_deref_mut() {
                spec.at_rejected_hit(diag, s_off_pos);
            }
        }
        level
    }

    /// `decided` in the second scan.
    #[cold]
    #[inline(never)]
    fn decided_again(&mut self, diag: i32, s_off_pos: i32, level: i32) -> i32 {
        let verify = (self.spec.as_deref_mut()).and_then(|spec| spec.verify.as_deref_mut());
        verify.map_or(level, |verify| verify.decided(diag, s_off_pos, level))
    }

    /// The insert on a table searched without the history into a bucket with no cell, or with one
    /// that is writable, as most are: nothing is to be kept for the check (`SpecBucket`). `false`,
    /// with nothing done, for any other insert, for one that finds the chains' buffer full and in
    /// the second scan, which `insert_spec` makes.
    #[allow(clippy::too_many_arguments)]
    #[inline(always)]
    pub(super) fn insert_first(
        &mut self,
        bucket: usize,
        diag: i32,
        level: i32,
        hit_len: i32,
        hit_saved: bool,
        s_off: i32,
        window_size: i32,
    ) -> bool {
        if self.is_verify() {
            return false;
        }
        let head = self.backbone[bucket];
        let index = if head != 0 { head } else { self.occupancy };
        let Some(cell) = self.chain.get_mut(index as usize) else {
            return false;
        };
        if head == 0 {
            cell.next = 0;
            self.backbone[bucket] = index;
            self.occupancy += 1;
        } else if cell.next != 0 || (cell.diag != diag && s_off - cell.level <= window_size) {
            return false;
        }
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
        if let Some(verify) = spec.verify.as_deref_mut() {
            verify.chains[bucket].insert(diag, level, s_off, window_size);
        }
        let mut index = self.backbone[bucket];
        let mut rank = 0u32;
        let mut first = 0u32;
        let mut last_rank = 0u32;
        let several = index != 0 && self.chain[index as usize].next != 0;
        if several && spec.at_insert(bucket, s_off, level, 1 - window_size) {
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
            // (0 in a bucket with one cell.)
            if last_rank != 0 {
                spec.buckets[bucket].note_rank(last_rank);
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
        let head = self.backbone[bucket];
        if head == 0 {
            self.backbone[bucket] = cell_index;
        } else {
            let b = &mut spec.buckets[bucket];
            if !several {
                spec.several[bucket / u64::BITS as usize] |= 1 << (bucket % u64::BITS as usize);
                *b = SpecBucket::of_one(head, self.chain[head as usize].level);
                b.max_level = b.max_level.max(level);
            }
            self.chain[b.tail as usize].next = cell_index;
            b.tail = cell_index;
            b.made += 1;
        }
        self.occupancy = self.occupancy.saturating_add(1);
        true
    }
}

#[cfg(test)]
#[path = "diag_spec_tests.rs"]
mod tests;
