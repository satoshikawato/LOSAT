//! No NCBI counterpart: the one-hit diagonal hash of a chunk searched without the history of
//! NCBI's one-thread table, and the check in ordinal order that gives that table's decisions.
//!
//! NCBI's one-thread search keeps one diagonal hash for every chunk of every subject, in ordinal
//! order (blast_extend.c:174-182: the offset moves on by the chunk's length and the window, and
//! the table is emptied only when the offset reaches a quarter of the largest 4-byte integer). A
//! thread of a parallel search does not know what that table holds when its chunk starts. What
//! follows shows what it does hold that can change a decision, how a thread searches a chunk
//! without knowing it, and how the hand-over in ordinal order proves that the hits it saved are the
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
//!    the test against the closed runs (`asks_rejected`). A hit that is not rejected and is masked
//!    needs nothing: it writes no cell and is not saved, whether the one-thread table rejects it or
//!    not, and a run that it could have ended goes on to the next insert, which ends it when it is
//!    past the same levels, and else belongs to it. An insert has both tests (`ends_run`,
//!    `insert_spec`). The levels that count are those of the cells there are when a run ends: a
//!    level that a later one wrote over is read by no hit, in no chain.
//!
//! The replay (`OneThreadChain::replay`), for a bucket whose `reach > L`: its decisions may still be
//! the one-thread ones, and most often are (repeats on many diagonals); where they are not, the
//! hits that differ most often save nothing (a second word of a repeat too short to be saved). The
//! first search notes what can tell (`Note`), and the hand-over follows the one-thread chain through
//! the notes in the form of item 3, without a scan: it decides each noted hit as that chain does,
//! and inserts what the hit writes. The hits and what each writes depend on no table, so where the
//! same hits are saved the first search stands: only the bucket's length and LOSAT_TIMING's count of
//! extensions are the one-thread chain's (`Extensions`). When a saved hit is among the differences the
//! sequence is searched again.
//!
//! What is noted of a run (item 5) starts at its first question: the first insert with two writable
//! cells of the run or more, the last of them of a rank above `sure`, a number of cells that the
//! one-thread chain has at the run's start whatever `L` is. Up to there every insert has one
//! writable cell of the run, or its last one within `sure`, so by the check above both chains hold
//! the same cells by rank, those that the run wrote (the first `used`), and every hit has had one
//! decision. So the notes start with a copy of these cells (`CELL`, `start_notes`), which the
//! replay makes in the order of their ranks: that gives the chain of item 3 for the one-thread
//! table's length, as the cells of a rank up to it take the dead ones and the others go to the
//! head. What wrote them, which levels they had before and which hits they rejected decide nothing
//! more, and nothing is noted of it: a run without a question costs its inserts no note. From the
//! question on every insert is noted (`note_insert`), itself the first, and a rejected hit that the
//! one-thread chain may not reject (`note_rejected`): the first search finds out what that hit
//! would write, as for one that is not rejected (its word's mask, its extension), and writes it
//! into the note alone. A masked hit is not noted: it writes nothing in any chain.
//!
//! Which rejected hits are noted: those that a level below `stale_below` rejects. That is the
//! largest, over the run from its question on, of
//! - `s_off_pos + word - 1` of the inserts and of the noted rejected hits: every hit that the
//!   one-thread chain can have inserted. A cell that one of them found stale had a level below it;
//! - `level + 1` of an insert before `lost`, that is, before a level of the run that the one-thread
//!   chain may have where this chain has it no more: one of a cell that an insert of another diagonal
//!   took, or one that a noted rejected hit would have written. The one-thread chain may reject such an
//!   insert.
//!
//! Every other rejected hit is rejected in the one-thread chain too. Say first that an insert on
//! the hit's diagonal is noted, and the last one, here, wrote level `m`. It is the largest of that
//! diagonal (item 4), so the level `l` read here is at most `m`, and `m >= l >= stale_below`. If
//! the one-thread chain rejected that insert, it had a larger level of the diagonal than the
//! insert's `s_off_pos`, which this chain had lost or never had: the insert was before `lost`, and
//! `stale_below` is above `m`. So it inserted, and had `m`. None of its later inserts found that
//! cell stale, as `m >= stale_below`, and one on the same diagonal leaves a level of `m` at least
//! (item 4). So it still has `m` or more, which rejects the hit. Without a noted insert on the
//! diagonal, the cell that the hit reads here is as it was at the question, where the one-thread
//! chain had it too: with `m` for the largest level that both chains had of the diagonal then, the
//! same holds. (The order of the scan is not used.)
//!
//! A run ends (item 5) past the levels of the noted rejected hits as well (`max_level`), so the
//! one-thread chain too has only dead cells then, and each run is a question of its own: the cells
//! it writes are the first ranks here (`used`), as a dead cell is always writable, and the dead
//! ones after them decide nothing. With `r` the largest rank of the last writable one of these
//! cells at an insert that has two or more, the check above gives a run with `r` at most the
//! one-thread chain's length at its start the one-thread decisions, and that chain `max(length,
//! used)` cells after it. So a run without a question, whose `r` is at most `sure`, needs no notes,
//! only its `used`. The largest `used` of the runs without notes is in the next `RUN` (`before`).
//! (A run that wrote one cell, as most do, changes neither `before` nor `sure`: every chain has a
//! cell by then, item 3.)
//! `sure` starts at the cells that an earlier chunk of the stretch (below) made in the bucket, the most
//! that one of them did (`Spec::had`), and grows
//! - to the `used` of each run without notes, and
//! - to the `used` of a run that needs its notes, at its question.
//!
//! The one-thread chain has those `had` cells at the chunk's start. An insert makes a cell when none is
//! writable, and the cells of its own diagonal are stale for it, as its hit is not rejected (item 4): so
//! a writable cell is a stale one. While the scan does not step back a stale cell stays so until it is
//! written. So how many cells of the chunk are not stale at an insert depends on the inserts before it,
//! not on which stale cell each of them wrote, and the chunk writes its `k`-th cell, a new one or the
//! `k`-th dead one, at the same insert in each chain: after the same inserts the one-thread chain has
//! `max(L, made)` cells. So a bucket whose reach is at most `had` passes by its length, and needs no
//! note: none is taken in the chunk, no rejected hit is extended for it, and nothing of what the notes
//! may cost is spent. (A note left out only at the chunk's end would have cost all this.) It fails in two
//! cases: the one-thread chain decided a hit of an earlier chunk otherwise (the chunk stands when that
//! hit is not saved), or the table was emptied since (`ChainLengths::end_chunk`). Then the length is
//! below the reach, or below the `had` that the notes have (`RUN`), and the chunk is one without notes:
//! the second scan tells. A job knows of no cell at its start, as another thread searches what comes
//! before it, and the partitions of a split stage get the `had` of its chunk. (The counts of a
//! sequence before would serve too, but for the worker they are another thread's.)
//!
//! The runs after one with notes may meet a one-thread chain shorter than this one: a run of them with
//! `r` above `sure` keeps its notes although it does not count in `reach`. No notes are handed over
//! of a bucket whose reach is at most `had` (0 in a stretch's first chunk), and none of a chunk whose scan stepped back into a closed run (the
//! largest reach): its sequence is searched again.
//!
//! What the notes may cost is bounded by what is there without them (`spend`):
//! - their bytes, over the chunks of a stretch, by a quarter of the letters of its chunks so far, as
//!   their packed sequence has, and once by the table's fixed arrays, the heads of its chains and the
//!   states of its buckets (`FIXED_BYTES`; `Spec::room`). A stretch is the chunks of one sequence that a
//!   table searches one after another (`spec_stretch_begin`): the sequence, or, where the pool's threads
//!   search its chunks, a job of them. What a chunk leaves of the room the next ones have;
//! - the letters that the extensions of a chunk's noted rejected hits walk by the chunk's letters and
//!   those that its own extensions walked, as a search again scans the one and walks the other
//!   (`Spec::walk`). A noted insert walks nothing more.
//!
//! The notes wait for the hand-over of their sequence, which hard masks can cut into very many short
//! chunks, so a chunk has no fixed part of its own. The jobs of a sequence are known before its search
//! (`prelim_subject.rs`, `job_takes`: at most `MAX_DBSEQ_LEN` letters, and two that follow each other
//! have more), so which chunks drop their notes does not depend on which thread takes a job, nor when
//! (only a stage split among idle threads can drop more, below); and the jobs that wait for the merge of
//! an earlier one are bounded as the merged ones are. The fixed part is a small share of the quarter of
//! a job of that many letters, so the notes of a sequence hold little more than a quarter of a byte for
//! each of its letters and the fixed part once.
//!
//! An extension counts as the letters of the segment that it found, on both sides of that bound. It
//! also reads letters past the segment's ends until its score has dropped by the X-drop; the chunk's
//! own do so too, and neither side counts them. So this is a bound on the letters of segments, not a
//! strict one on the time: the notes can take longer than a search again where the noted hits read
//! more past their segments than the chunk's own do, as with a very large `-xdrop_ungap`.
//!
//! When a chunk would pass one of the two, as it does in tandem repeats of a short unit and where many
//! copies of repeats meet in a short chunk, it drops all its notes and takes no more, and no rejected
//! hit is extended for them (`drop_notes`). Its buckets keep their reach, which needs no notes: the check
//! passes the chunk by the lengths, or the second scan tells. So the results never depend on when a
//! chunk drops its notes.
//!
//! The second scan (`begin_verify`), for a sequence with a chunk that lacks the notes it needs: the
//! hand-over runs the sequence's search once more on a table that knows the one-thread lengths and what
//! the first search handed over (`Verify`). The chunks that pass or have their notes are settled as
//! above, without a scan. Of a chunk without notes only the hits of the buckets whose reach is above
//! their length are looked at: every other one is left out before its word is extended
//! (`pairs_in_question`: the extension moves both offsets by the same letters, so the word is on the
//! lookup hit's diagonal) or its diagonal is read (`follows`). Each of these buckets has two chains from
//! the chunk's start, the one of the first search and the one-thread chain (`OneThreadChain`), and what
//! the replay does with a note is done with the hit itself: where the two decide alike each chain takes
//! the insert; where they do not, the hit's extension tells whether it is saved. If it is not, the
//! chain that does not reject it takes the insert, and the scan goes on; if it is, the sequence is
//! searched again. The second scan saves no hit, runs no gapped stage and keeps no note: it costs the
//! scan of these chunks and the extensions of these buckets, on the one thread that hands over.
//!
//! A search again is on the one-thread table (`begin_exact`: `L` dead cells per bucket, NCBI's form),
//! which gives the lengths after it. It repeats every ungapped and gapped extension of the sequence,
//! on the one thread that hands over. It is left for the two cases that LOSAT_X_STATS counts: a saved
//! hit that differs (`saved_differs`), where the hits of the first search are not the one-thread ones,
//! and a scan that stepped back (`stepped_back`).
//!
//! The first sequence of a pass is searched on the one-thread table itself (`begin_first`): that
//! table is new there, so its history is known, and nothing is checked. Without this it would be
//! the sequence most often searched twice, as every length is 0 and any reach is too large. For the
//! same reason the first chunk of a long subject's chunk batch is searched on the history of the
//! subject's own table, when that table has it. Both hand over the lengths after them
//! (`HandOver::After`).
//!
//! A worker's long sequence is checked at the merge of its first chunk batch already (of its
//! first chunk where the chunks are claimed one by one, LOSAT_X_BNUNITS), when every
//! sequence before it has been handed over by then (`HandedOver`, `take_over`): the merge goes on
//! from the one-thread table, as for a subject whose own table has the history, and a chunk that
//! does not pass is searched again alone. Whether that happens depends on the threads' timing; the
//! hits are the one-thread ones either way.
//!
//! Most sequences pass with any lengths: every reach of their chunks is 0. Such a sequence is never
//! searched again, so its hand-over can wait: its chunks' words stay with the worker, and come with
//! the next record of the same worker's block or, after the last one, with the block
//! (`hand_over_kept`, `HandOver::Later`, `end_of_block`). Until then the ordinal does not count as
//! handed over (`HandedOver::done`).
//!
//! The memory it takes, beside the chains (`ChunkWords`): 4 bytes for a chunk (a hard range is a
//! chunk); when it made two cells or more in some buckets, 4 bytes more and 4 for each of them (12
//! for one with thousands of cells or a scan that stepped back), and for a bucket with a reach 4
//! bytes, 4 for the word's length, and 16 for each run that needs its notes, for each cell it wrote
//! before its question (at most its inserts there) and for each hit noted after: the hits that
//! insert, and at most the rejected ones (and 16 for the runs after the last of them). The notes of
//! a stretch of chunks are at most a quarter of a byte for each of its letters, as the packed chunks
//! are, and `FIXED_BYTES` once ("The replay"). While a chunk is searched they are in buffers of their
//! buckets, which can have as much room again as they grow, and which its end gives back. A record is
//! one heap block with 36 bytes more (`Packed`). A sequence's
//! entry in the block's list of results is 56 bytes (32 without the hand-over). The blocks of a
//! database count all of it within their bound (`x_waiting_bytes`).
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
//! (`take_over`). A replay, a second scan and a search again run on the thread that hands over. A window below 0 has
//! its own table (`neg_window.rs`) and is always searched on one thread (`run.rs` `search`), so that
//! table has the one-thread history.
//!
//! The one-hit seed stages in strips (`x_pair_seed.rs`, `x_pair_seed_na.rs`; LOSAT_X_BNUNITS) take
//! such a chunk too, from its start or from where its scan stopped. Their folds take the steps of
//! the scan's (`asks_rejected`, `insert_plain`), so a stage that one thread folds changes the table
//! as the scan does. A stage split by bucket (`x_pair_seed_part.rs`) gives each partition the table
//! and its state and notes at the stage's start (`x_begin_part`), and a partition folds the hits of
//! its buckets in the order of the scan. By item 1 a bucket's chain, its bit in `Spec::several`,
//! its `SpecBucket` and its notes are then those of the scan. Each partition may spend an equal share
//! of what the stage's start left for notes, and the letters that its own extensions walk; when one
//! has spent it, the chunk drops its notes at the stage's end, so a split chunk can drop notes that
//! the scan would keep. `Spec::closed_level` and
//! `Spec::stale_below` only spare a rejected hit the look at its bucket: the largest ones of the
//! partition's own buckets do that too, as the bucket's own levels decide. The end of the stage
//! puts the partitions' bits, buckets and notes together, takes the largest of these two levels and
//! adds the counts (`x_end_part`), so the chunk hands over the scan's words. The chains do not come
//! back: a stage is the last of its chunk's scan, and the chunk's end, which is the next to use the
//! table, only empties them.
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
//! reject a word, and which cells are left depends on the chains' lengths, as with one hit. A
//! two-hit search of such a chunk by a pool's worker can therefore still differ from the
//! one-thread one; nothing here checks it. (With one hit no step above needs ascending ranges.)

use super::{DiagCells, DiagHashCell, DiagHashTable, OffsetPair, DIAGHASH_NUM_BUCKETS};
use crate::algorithm::blastn::extension::UngappedData;
use std::sync::atomic::{AtomicU64, AtomicUsize, Ordering};
use std::sync::{Arc, Mutex, MutexGuard, PoisonError};

/// The counters of the summary line `print_summary` (LOSAT_X_STATS): the rejected hits that the
/// first searches asked to note (each took an ungapped extension, unless LOSAT_X_BNSEEDBOUND rejects its
/// seed; the one at which a chunk drops its notes counts too), the bytes of all notes handed over, the
/// chunks that stand by their notes, those of them that stand though a decision differs, the chunks
/// that do not stand (a saved hit differs, the scan stepped back), the chunks without the notes that
/// the hand-over needs (dropped for their cost, or the one-thread chain has fewer cells than an earlier
/// chunk made), the second scans of sequences and chunks for these, and the sequences and chunks that
/// were searched again.
static X_NOTED: AtomicU64 = AtomicU64::new(0);
static X_NOTE_BYTES: AtomicU64 = AtomicU64::new(0);
static X_REPLAYED: AtomicU64 = AtomicU64::new(0);
static X_REPAIRED: AtomicU64 = AtomicU64::new(0);
static X_SAVED_DIFFERS: AtomicU64 = AtomicU64::new(0);
static X_STEPPED_BACK: AtomicU64 = AtomicU64::new(0);
static X_DROPPED: AtomicU64 = AtomicU64::new(0);
static X_SECOND_SCANS: AtomicU64 = AtomicU64::new(0);
static X_SEARCHED_AGAIN: AtomicU64 = AtomicU64::new(0);

/// The summary line `main` prints at exit under LOSAT_X_STATS, when notes were replayed.
pub(super) fn print_summary() {
    let replayed = X_REPLAYED.load(Ordering::Relaxed);
    let dropped = X_DROPPED.load(Ordering::Relaxed);
    if crate::utils::xstats::on() && replayed + dropped > 0 {
        crate::report::ostream::diag_line!(
            "[X_STATS] DIAGSPEC noted={} note_bytes={} replayed={} repaired={} saved_differs={} \
             stepped_back={} dropped={} second_scans={} again={}",
            X_NOTED.load(Ordering::Relaxed),
            X_NOTE_BYTES.load(Ordering::Relaxed),
            replayed,
            X_REPAIRED.load(Ordering::Relaxed),
            X_SAVED_DIFFERS.load(Ordering::Relaxed),
            X_STEPPED_BACK.load(Ordering::Relaxed),
            dropped,
            X_SECOND_SCANS.load(Ordering::Relaxed),
            X_SEARCHED_AGAIN.load(Ordering::Relaxed)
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
const DEAD_CELL: DiagHashCell = DiagHashCell {
    diag: DEAD_DIAG,
    level: DEAD_LEVEL,
    hit_len: 0,
    hit_saved: false,
};

/// A bucket of a table searched without the history whose chain has two cells or more
/// (`Spec::several`). A bucket with one has no state: whatever its length in the one-thread table,
/// its cell is the first of the chain there too, so its decisions are the one-thread ones.
#[derive(Clone, Copy, Debug, Default)]
struct SpecBucket {
    /// The cells the chunk made, and its reach over the runs that count (`u32::MAX`: the scan
    /// stepped back into a closed run).
    made: u32,
    reach: u32,
    /// The cells made before the open run.
    run_made: u32,
    /// The largest level that a hit of the bucket wrote, or a noted rejected one would have, since
    /// the chain had one cell, that cell's level included, and the same at the end of the last closed
    /// run.
    max_level: i32,
    closed_level: i32,
    /// Whether the open run needs its notes: they are at the end of the bucket's (`Spec::notes`) then.
    needs_notes: bool,
    /// The cells that the open run wrote (the first ones), and the most that a run without notes did
    /// since the last one with notes.
    used: u32,
    before: u32,
    /// The one-thread chain has at least so many cells at the open run's start, whatever its history
    /// before the stretch (`Spec::had`; `u32::MAX`: the chunk notes nothing more, `note_nothing`).
    sure: u32,
    /// Of an open run that needs its notes (else `i32::MIN`), from its first noted insert on: a hit that
    /// a level below `stale_below` rejects is noted, and an insert below `lost` is one that the
    /// one-thread chain may reject (module doc, "The replay").
    stale_below: i32,
    lost: i32,
}

/// The words of a note (module doc, "The replay"): a hit's diagonal, its `s_off_pos`, the level it
/// writes when it is not rejected, and what it is (`REJECTED`, `SAVED`, `EXTENDED`, of the first
/// search's hit). `RUN` starts a run: its first word is the most cells that a run without notes wrote
/// since the one before it (`SpecBucket::before`), its second one the cells that the notes take the
/// one-thread chain to have at the chunk's start (`Spec::had`; 0 in the `RUN` that ends the notes). `CELL` is a cell that the run had made before its first
/// noted insert, with its diagonal and its level: these follow the `RUN`, in the order of their ranks.
type Note = [u32; 4];
const RUN: u32 = 1;
const CELL: u32 = 16;
/// The bytes of `n` notes.
const fn bytes_of(n: usize) -> usize {
    n * std::mem::size_of::<Note>()
}
/// The bytes that a table takes for its buckets whatever its hits are: the notes of a stretch of chunks
/// may take as many, and a quarter of one for each of its letters (module doc, "The replay").
const FIXED_BYTES: usize =
    DiagCells::HEADS_BYTES + DIAGHASH_NUM_BUCKETS * std::mem::size_of::<SpecBucket>();
/// The first search rejected the hit (else it inserted).
const REJECTED: u32 = 2;
/// The hit's extension reaches the cutoff: a hit that is not rejected is saved.
const SAVED: u32 = 4;
/// The hit's extension runs when it is not rejected (LOSAT_TIMING's count; known in a run with it).
const EXTENDED: u32 = 8;

/// What a hit does when no cell rejects it (and its word is not masked): the level it writes, whether
/// it is saved, and whether its ungapped extension runs (a seed that LOSAT_X_BNSEEDBOUND rejects has
/// none).
#[derive(Clone, Copy, Debug)]
pub(super) struct HitWrites {
    pub(super) level: i32,
    pub(super) saved: bool,
    pub(super) extended: bool,
}

impl HitWrites {
    /// What a hit with the ungapped extension `extension` (`None`: a seed that a bound rejected) and its
    /// context's `cutoff` writes at the chunk's `offset`; `word_end` is the end of its word
    /// (na_ungapped.c:923-941, one hit).
    pub(super) fn of(
        word_end: usize,
        extension: Option<&UngappedData>,
        cutoff: i32,
        offset: isize,
    ) -> Self {
        let saved = extension.filter(|ungapped| ungapped.score >= cutoff);
        let s_end = saved.map_or(word_end, |ungapped| ungapped.s_start + ungapped.length);
        Self {
            level: (s_end + offset as usize) as i32,
            saved: saved.is_some(),
            extended: extension.is_some(),
        }
    }

    /// The last word of its note.
    fn kind(self) -> u32 {
        SAVED * u32::from(self.saved) + EXTENDED * u32::from(self.extended)
    }
}

impl SpecBucket {
    /// The bucket whose chain is one cell, of `one` for its level, when it gets a second one, of `level`:
    /// no run of it was closed. `had`: the cells that the stretch's earlier chunks made there
    /// (`Spec::had`).
    fn of_two(one: i32, level: i32, had: u32) -> Self {
        Self {
            made: 2,
            reach: 0,
            run_made: 0,
            max_level: one.max(level),
            closed_level: i32::MIN,
            needs_notes: false,
            used: 2,
            before: 0,
            sure: had,
            stale_below: i32::MIN,
            lost: i32::MIN,
        }
    }

    /// Whether the rank of the last writable one of the open run's cells, which is at most `used`, can
    /// matter: to `reach`, where the run counts when it is above the cells it started with, or to
    /// `needs_notes_at`.
    #[inline(always)]
    fn asks_rank(&self) -> bool {
        self.used > self.run_made.max(self.reach) || self.needs_notes_at(self.used)
    }

    /// Whether an insert in the open run that has two writable cells of the run or more, the last of rank
    /// `rank`, is the first that shows that the run needs its notes: the one-thread chain does not have
    /// so many cells for sure.
    #[inline(always)]
    fn needs_notes_at(&self, rank: u32) -> bool {
        rank > self.sure && !self.needs_notes
    }

    /// The end of the open run, at the insert of `level` past its levels, which starts the next one.
    #[inline(always)]
    fn end_run(&mut self, level: i32) {
        // (The level written is at least the insert's `s_off_pos`: module doc, the one-hit decisions.)
        debug_assert!(level >= self.max_level);
        // A run that wrote one cell, as most do, leaves the rest as it is: it asked nothing and made no
        // cell, and `before` and `sure` need no 1 (a chain has a cell once its bucket has one).
        if self.used != 1 {
            self.end_notes();
            self.run_made = self.made;
            self.used = 1;
        }
        debug_assert!(!self.needs_notes && self.run_made == self.made);
        self.closed_level = self.max_level;
        self.max_level = level;
    }

    /// The chunk keeps no notes any more: no run of the bucket asks for them (`needs_notes_at`).
    fn note_nothing(&mut self) {
        self.needs_notes = false;
        self.stale_below = i32::MIN;
        self.lost = i32::MIN;
        self.sure = u32::MAX;
    }

    /// The end of the open run's notes, at its end: a run without them leaves the cells it wrote.
    #[inline(always)]
    fn end_notes(&mut self) {
        if self.needs_notes {
            self.needs_notes = false;
            self.stale_below = i32::MIN;
            self.lost = i32::MIN;
        } else {
            self.before = self.before.max(self.used);
            self.sure = self.sure.max(self.used);
        }
    }
}

/// The buckets whose bit is set in `several` (`Spec::several`), from the first one on.
#[inline(always)]
fn buckets_in(several: [u64; LANES]) -> impl Iterator<Item = usize> {
    several
        .into_iter()
        .enumerate()
        .flat_map(|(lane, mut left)| {
            std::iter::from_fn(move || {
                let bit = (left != 0).then(|| left.trailing_zeros() as usize)?;
                left &= left - 1;
                Some(lane * u64::BITS as usize + bit)
            })
        })
}

/// The state of a table searched without the history (`DiagHashTable::spec`).
pub(super) struct Spec {
    /// The buckets of the chunk whose chain has two cells or more, a bit each.
    several: [u64; LANES],
    /// The state of each bucket of `several` (what another bucket has here is of an earlier chunk).
    buckets: Vec<SpecBucket>,
    /// The notes of each bucket: none where no run needs them, else the word's length, then the
    /// `Note`s of the runs that do. Empty, without room, between two chunks.
    notes: Vec<Vec<u32>>,
    /// The bytes that the chunk's notes may still take (module doc, "The replay"); `None` when it keeps
    /// none any more, and between two chunks.
    room: Option<usize>,
    /// The bytes that the notes of the stretch's chunks before this one left of the room of all chunks
    /// so far, this one's included.
    stretch_room: usize,
    /// The most cells that a chunk of the stretch before this one made in each bucket (0 for one cell):
    /// the one-thread chain has as many at this chunk's start (module doc, "The replay"). `any_had`:
    /// one of them is not 0.
    had: Vec<u32>,
    any_had: bool,
    /// The letters that the extensions of rejected hits may still walk for the notes: the chunk's
    /// length, and those that its own extensions walk (`note_walked`).
    walk: u64,
    /// The largest `closed_level` and `stale_below` of the buckets: a rejected hit at the one or
    /// after, whose level is at the other or after, needs no look at its bucket.
    closed_level: i32,
    stale_below: i32,
    /// Whether the extension of the last hit that no cell rejected ran (`note_extended`; its insert is
    /// next).
    extended: bool,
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
            notes: vec![Vec::new(); DIAGHASH_NUM_BUCKETS],
            room: None,
            stretch_room: FIXED_BYTES,
            had: vec![0; DIAGHASH_NUM_BUCKETS],
            any_had: false,
            walk: 0,
            closed_level: i32::MIN,
            stale_below: i32::MIN,
            extended: false,
            counts: ChunkCounts::default(),
            found: Searched::default(),
            verify: None,
        }
    }

    /// A hit at `s_off_pos` that `level` rejected: below the levels of a closed run of its bucket no
    /// length passes (module doc, item 5), and whether it is to be noted (module doc, "The replay":
    /// the one-thread chain may lack that level). Few hits are either, so this is two tests per
    /// rejected hit.
    #[inline(always)]
    fn asks_rejected(&mut self, diag: i32, s_off_pos: i32, level: i32) -> bool {
        (s_off_pos < self.closed_level || level < self.stale_below)
            && self.look_at_rejected_hit(diag, s_off_pos, level)
    }

    /// `asks_rejected` with its bucket. (One with one cell closed no run and needs no notes: what it
    /// has here is of an earlier chunk.) In the second scan: whether the one-thread chain does not
    /// reject the hit (`Verify`).
    #[inline(never)]
    fn look_at_rejected_hit(&mut self, diag: i32, s_off_pos: i32, level: i32) -> bool {
        let bucket = bucket_of(diag);
        if let Some(verify) = self.verify.as_deref() {
            return verify.looked_at[bucket] && s_off_pos >= verify.chains[bucket].level(diag);
        }
        if self.several[bucket / u64::BITS as usize] >> (bucket % u64::BITS as usize) & 1 == 0 {
            return false;
        }
        if s_off_pos < self.buckets[bucket].closed_level {
            self.step_back(bucket);
        }
        level < self.buckets[bucket].stale_below
    }

    /// A hit of `bucket` lies in a closed run of it: no length passes. The sequence is searched again
    /// whatever its notes say, so there are none any more.
    #[cold]
    fn step_back(&mut self, bucket: usize) {
        self.buckets[bucket].reach = u32::MAX;
        if self.room.is_some() {
            self.drop_notes();
        }
    }

    /// Takes `bytes` of notes, and the `walked` letters of an extension for them, from what the chunk may
    /// spend; `false` when one of the two is spent: then the chunk has no notes any more (module doc,
    /// "The replay").
    #[inline(always)]
    fn spend(&mut self, bytes: usize, walked: usize) -> bool {
        let walk = self.walk.checked_sub(walked as u64);
        let room = self.room.and_then(|room| room.checked_sub(bytes));
        let (Some(walk), Some(room)) = (walk, room) else {
            self.drop_notes();
            return false;
        };
        (self.walk, self.room) = (walk, Some(room));
        true
    }

    /// The chunk gives its notes back and takes no more; its buckets keep their reach.
    #[cold]
    #[inline(never)]
    fn drop_notes(&mut self) {
        self.room = None;
        self.stale_below = i32::MIN;
        for bucket in buckets_in(self.several) {
            self.buckets[bucket].note_nothing();
            self.notes[bucket] = Vec::new();
        }
    }

    /// The note of a rejected hit that `asks_rejected` asked for, which `writes` that when it is not
    /// rejected: from here on the one-thread chain may have its cell. `walked`: the letters of its
    /// extension.
    fn note_rejected(
        &mut self,
        diag: i32,
        s_off_pos: i32,
        word: i32,
        writes: HitWrites,
        walked: usize,
    ) {
        if let Some(verify) = self.verify.as_deref_mut() {
            if verify.stands(writes, 1) {
                verify.chains[bucket_of(diag)].insert(diag, writes.level, s_off_pos, 1 - word);
            }
            return;
        }
        if crate::utils::xstats::on() {
            X_NOTED.fetch_add(1, Ordering::Relaxed);
        }
        if !self.spend(bytes_of(1), walked) {
            return;
        }
        let bucket = bucket_of(diag);
        let b = &mut self.buckets[bucket];
        b.stale_below = b.stale_below.max(s_off_pos + word - 1);
        b.lost = b.lost.max(writes.level);
        b.max_level = b.max_level.max(writes.level);
        self.stale_below = self.stale_below.max(b.stale_below);
        let kind = REJECTED | writes.kind();
        self.notes[bucket].extend([diag as u32, s_off_pos as u32, writes.level as u32, kind]);
    }

    /// The second cell of a bucket, of `level`, whose chain is one cell of `one` for its level: its state
    /// starts, without a note.
    fn begin_bucket(&mut self, bucket: usize, one: i32, level: i32) {
        self.several[bucket / u64::BITS as usize] |= 1 << (bucket % u64::BITS as usize);
        self.buckets[bucket] = SpecBucket::of_two(one, level, self.had[bucket]);
        if self.room.is_none() {
            self.buckets[bucket].note_nothing();
        }
    }

    /// The insert of `level` by a hit at `s_off_pos` into a bucket with two cells or more: when the hit
    /// is past every level of the bucket by a word's length (`word`), the open run ends (module doc,
    /// item 5). Whether it ended: then every cell of the bucket is writable.
    #[inline(always)]
    fn ends_run(&mut self, bucket: usize, s_off_pos: i32, level: i32, word: i32) -> bool {
        let b = &mut self.buckets[bucket];
        let ends = s_off_pos - word >= b.max_level;
        if ends {
            b.end_run(level);
            self.closed_level = self.closed_level.max(b.closed_level);
        }
        ends
    }

    /// The open run of `bucket` needs its notes from the insert that comes next: they start with the
    /// cells that the run wrote, `cells`' first ones (module doc, "The replay").
    fn start_notes(&mut self, bucket: usize, word: i32, cells: &DiagCells) {
        // The `RUN` and the cells; with a bucket's first ones the word's length, and the `RUN` that may
        // end them (`keep_histories`).
        let first = if self.notes[bucket].is_empty() {
            std::mem::size_of::<u32>() + bytes_of(1)
        } else {
            0
        };
        if !self.spend(first + bytes_of(self.buckets[bucket].used as usize + 1), 0) {
            return;
        }
        let b = &mut self.buckets[bucket];
        let notes = &mut self.notes[bucket];
        if notes.is_empty() {
            notes.push(word as u32);
        }
        notes.extend([b.before, self.had[bucket], 0, RUN]);
        notes.extend((0..b.used as usize).flat_map(|at| {
            let cell = cells.cell(bucket, at);
            [cell.diag as u32, 0, cell.level as u32, CELL]
        }));
        b.needs_notes = true;
        b.before = 0;
        b.sure = b.sure.max(b.used);
    }

    /// The note of an insert in an open run that needs its notes, before it writes.
    fn note_insert(
        &mut self,
        bucket: usize,
        diag: i32,
        s_off_pos: i32,
        writes: HitWrites,
        word: i32,
    ) {
        if !self.spend(bytes_of(1), 0) {
            return;
        }
        let b = &mut self.buckets[bucket];
        if s_off_pos < b.lost {
            b.stale_below = b.stale_below.max(writes.level + 1);
        }
        // (NCBI's test of a stale cell, `s_off - level > 1 - word`, na_ungapped.c:418.)
        b.stale_below = b.stale_below.max(s_off_pos + word - 1);
        self.stale_below = self.stale_below.max(b.stale_below);
        let level = writes.level as u32;
        self.notes[bucket].extend([diag as u32, s_off_pos as u32, level, writes.kind()]);
    }

    /// The state and the notes of `from`'s buckets of `several` that `owns`; the notes leave `from`.
    fn take_buckets(&mut self, from: &mut Spec, owns: impl Fn(usize) -> bool) {
        for bucket in buckets_in(from.several).filter(|&bucket| owns(bucket)) {
            self.several[bucket / u64::BITS as usize] |= 1 << (bucket % u64::BITS as usize);
            self.buckets[bucket] = from.buckets[bucket];
            self.notes[bucket] = std::mem::take(&mut from.notes[bucket]);
        }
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
        self.room = None;
    }

    /// `end_chunk` with a bucket with two cells or more.
    fn keep_histories(&mut self, len: u32) {
        let words = &mut self.found.words;
        let start = words.len();
        words.extend([len | HISTORIES, 0]);
        let mut note_bytes = 0;
        for bucket in buckets_in(std::mem::take(&mut self.several)) {
            let b = &mut self.buckets[bucket];
            let mut notes = std::mem::take(&mut self.notes[bucket]);
            let &mut SpecBucket { made, reach, .. } = b;
            self.found.asks |= reach != 0;
            // (Only runs that do not count in the reach have notes then. One of the sequence's chunks
            // passes by its length: module doc, "The replay".)
            let had = self.had[bucket];
            self.had[bucket] = made.max(had);
            if reach <= had {
                notes.clear();
            } else if self.room.is_some() {
                debug_assert!(!notes.is_empty(), "a run that counts has a question");
                b.end_notes();
                // (A length of 1 is one of 0.)
                if b.before > 1 {
                    notes.extend([b.before, 0, 0, RUN]);
                }
                note_bytes += std::mem::size_of_val(notes.as_slice());
            }
            push_history(
                words,
                BucketHistory {
                    bucket: bucket as u16,
                    made,
                    reach,
                    notes: &notes,
                },
            );
        }
        self.any_had = true;
        words[start + 1] = (words.len() - start - 2) as u32;
        // (What is handed over is at most what `spend` counted, which is at most the room.)
        self.stretch_room = self.stretch_room.saturating_sub(note_bytes);
        if crate::utils::xstats::on() {
            X_NOTE_BYTES.fetch_add(note_bytes as u64, Ordering::Relaxed);
        }
        self.closed_level = i32::MIN;
        self.stale_below = i32::MIN;
    }
}

/// Why a chunk does not stand yet (`ChainLengths::take`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Fails {
    /// A hit that is saved differs, or the scan stepped back: the sequence is searched again.
    Differs,
    /// A bucket whose reach is above its length has no notes for it: the second scan tells.
    NoNotes,
}

/// What the check finds of a chunk that stands (`ChainLengths::take`): the ungapped extensions that the
/// one-thread search makes beyond the first search's (below 0: fewer), of which none saves a hit.
type Extensions = i64;

/// A bucket's one-thread chain in the replay of a run (module doc, item 3): the cells made
/// after the `dead`-th (`head`, the newest last), then the first `dead` cells made (`taken`, in the
/// order they were made), then the dead cells left, which are not kept.
#[derive(Clone, Debug, Default)]
struct OneThreadChain {
    dead: usize,
    /// Cells as (diagonal, level).
    head: Vec<(i32, i32)>,
    taken: Vec<(i32, i32)>,
}

impl OneThreadChain {
    /// The start of a run on `dead` dead cells.
    fn begin(&mut self, dead: u32) {
        self.dead = dead as usize;
        self.head.clear();
        self.taken.clear();
    }

    /// The cells of the chain, the dead ones included.
    fn len(&self) -> u32 {
        (self.dead + self.head.len()) as u32
    }

    /// The replay of `b`'s notes on a bucket of `len` cells (module doc, "The replay"): the bucket's
    /// length after the chunk and what `Extensions` counts, with whether a decision was another one than
    /// the first search's.
    fn replay(
        &mut self,
        b: &BucketHistory<'_>,
        len: u32,
    ) -> Result<(u32, Extensions, bool), Fails> {
        // (None where the chunk dropped its notes, or an earlier one of the stretch made `b.reach`
        // cells.)
        let (&word, notes) = b.notes.split_first().ok_or(Fails::NoNotes)?;
        let window_size = 1 - word as i32;
        let (mut added, mut differs) = (0, false);
        self.begin(len);
        for &[diag, s_off, level, kind] in
            notes.as_chunks::<{ std::mem::size_of::<Note>() / 4 }>().0
        {
            if kind == RUN {
                let (before, had) = (diag, s_off);
                if len < had {
                    // (The notes leave out questions that a chain of `had` cells answers.)
                    return Err(Fails::NoNotes);
                }
                self.begin(self.len().max(before));
                continue;
            }
            let (diag, s_off) = (diag as i32, s_off as i32);
            if kind == CELL {
                self.make(diag, level as i32);
                continue;
            }
            let rejected = s_off < self.level(diag);
            if rejected != (kind & REJECTED != 0) {
                if kind & SAVED != 0 {
                    X_SAVED_DIFFERS.fetch_add(1, Ordering::Relaxed);
                    return Err(Fails::Differs);
                }
                differs = true;
                if kind & EXTENDED != 0 {
                    added += if rejected { -1 } else { 1 };
                }
            }
            if !rejected {
                self.insert(diag, level as i32, s_off, window_size);
            }
        }
        Ok((self.len(), added, differs))
    }

    /// NCBI's retrieve (na_ungapped.c:361-381): the level of the first cell of `diag`, 0 for none.
    fn level(&self, diag: i32) -> i32 {
        let mut cells = self.head.iter().rev().chain(&self.taken);
        cells.find(|cell| cell.0 == diag).map_or(0, |cell| cell.1)
    }

    /// NCBI's insert (na_ungapped.c:396-449; run.rs `insert_inl`): the first writable cell, or one that
    /// is made.
    fn insert(&mut self, diag: i32, level: i32, s_off: i32, window_size: i32) {
        let mut cells = self.head.iter_mut().rev().chain(&mut self.taken);
        if let Some(cell) = cells.find(|cell| cell.0 == diag || s_off - cell.1 > window_size) {
            *cell = (diag, level);
        } else {
            self.make(diag, level);
        }
    }

    /// A cell that is made: a dead one while there is one, or a new one at the head.
    fn make(&mut self, diag: i32, level: i32) {
        if self.taken.len() < self.dead {
            self.taken.push((diag, level));
        } else {
            self.head.push((diag, level));
        }
    }
}

/// The second scan of a sequence (module doc): what the first search handed over, and the followed
/// buckets of the chunk that comes next, with their one-thread chains. The table's own chains of
/// these buckets are the first search's.
struct Verify {
    first: Packed,
    /// Where the chunk that comes next starts in `first`'s chunks, and where the first one does that
    /// has no notes: those before it stand.
    next: usize,
    from: usize,
    /// The one-thread lengths at the start of the chunk that comes next, or of the one at `from`.
    lengths: ChainLengths,
    chains: Vec<OneThreadChain>,
    /// The followed buckets, and whether each bucket is one whose hits are looked at (none once a
    /// decision was refused).
    followed: Vec<u16>,
    looked_at: [bool; DIAGHASH_NUM_BUCKETS],
    /// The buffer of `pairs_in_question`, kept between the batches of pairs.
    asked: Vec<OffsetPair>,
    /// A hit that is saved differs, or a chunk is not the first search's.
    refused: bool,
    /// `OrdinalCheck::accepts`' number for the chunks so far.
    added: Extensions,
    /// What the second scan added to the search's counters.
    counts: ChunkCounts,
}

impl Verify {
    fn new(lengths: ChainLengths, asks: AsksSecondScan, first: Packed) -> Self {
        let mut verify = Self {
            first,
            next: 0,
            from: asks.from,
            lengths,
            chains: vec![OneThreadChain::default(); DIAGHASH_NUM_BUCKETS],
            followed: Vec::new(),
            looked_at: [false; DIAGHASH_NUM_BUCKETS],
            asked: Vec::new(),
            refused: false,
            added: asks.added,
            counts: ChunkCounts::default(),
        };
        verify.begin_chunk();
        verify
    }

    /// The check of the chunk that comes next (`ChainLengths::take`): without the notes it needs, the
    /// buckets whose reach is above their length are followed.
    fn begin_chunk(&mut self) {
        for bucket in self.followed.drain(..) {
            self.looked_at[usize::from(bucket)] = false;
        }
        if self.refused || self.next < self.from {
            return;
        }
        let Some(chunk) = next_chunk(&mut &self.first.chunks()[self.next..]) else {
            return;
        };
        match self.lengths.take(&chunk) {
            Ok(added) => self.added += added,
            Err(Fails::Differs) => self.refused = true,
            Err(Fails::NoNotes) => {
                X_DROPPED.fetch_add(1, Ordering::Relaxed);
                for b in chunk.histories() {
                    let len = self.lengths.of(b.bucket);
                    if b.reach > len {
                        self.chains[usize::from(b.bucket)].begin(len);
                        self.looked_at[usize::from(b.bucket)] = true;
                        self.followed.push(b.bucket);
                    }
                }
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
                if !self.followed.is_empty() {
                    for b in chunk.histories() {
                        let len = &mut self.lengths.len[usize::from(b.bucket)];
                        *len = if b.reach > *len {
                            self.chains[usize::from(b.bucket)].len()
                        } else {
                            b.made.max(*len)
                        };
                    }
                }
                if self.next >= self.from {
                    self.lengths.end_chunk(subject_len);
                }
                self.next = chunks.len() - left.len();
            }
            _ => self.refused = true,
        }
        self.begin_chunk();
    }

    /// Whether the first search stands with a hit that one of the two chains rejects and the other does
    /// not, where it `writes`: when it is not saved. The one-thread search makes `more` extensions for
    /// it. Else the sequence is searched again, and no later hit is looked at.
    fn stands(&mut self, writes: HitWrites, more: Extensions) -> bool {
        if writes.saved {
            X_SAVED_DIFFERS.fetch_add(1, Ordering::Relaxed);
            self.refused = true;
            self.looked_at = [false; DIAGHASH_NUM_BUCKETS];
        } else if writes.extended {
            self.added += more;
        }
        !writes.saved
    }

    /// The insert of a hit that the first search's chain did not reject, into the one-thread chain when
    /// that does not either.
    fn insert(&mut self, bucket: usize, diag: i32, s_off: i32, window: i32, writes: HitWrites) {
        if s_off < self.chains[bucket].level(diag) {
            self.stands(writes, -1);
        } else {
            self.chains[bucket].insert(diag, writes.level, s_off, window);
        }
    }
}

/// What the search without the history hands over of a bucket with two cells or more: the cells it
/// made, its reach, and its notes (`Spec::notes`; none with a reach of 0 or `u32::MAX`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) struct BucketHistory<'a> {
    pub(super) bucket: u16,
    pub(super) made: u32,
    pub(super) reach: u32,
    pub(super) notes: &'a [u32],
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
/// and two words follow, its cells made and its reach. A reach that is not 0 is followed by the
/// number of the words of its notes, and these.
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

impl<'a> ChunkWords<'a> {
    /// The buckets with two cells or more.
    #[inline]
    fn histories(&self) -> impl Iterator<Item = BucketHistory<'a>> + 'a {
        let mut words = self.others;
        std::iter::from_fn(move || {
            let mut next = || {
                let (&word, rest) = words.split_first()?;
                words = rest;
                Some(word)
            };
            let word = next()?;
            let reach = word >> (BUCKET_BITS + MADE_BITS);
            let (made, reach) = if reach == WIDE {
                (next()?, next()?)
            } else {
                ((word >> BUCKET_BITS) % (1 << MADE_BITS), reach)
            };
            let size = if reach == 0 { 0 } else { next()? };
            let (notes, rest) = words.split_at(size as usize);
            words = rest;
            Some(BucketHistory {
                bucket: (word % DIAGHASH_NUM_BUCKETS as u32) as u16,
                made,
                reach,
                notes,
            })
        })
    }
}

/// `b` at the end of the `others` that `words` end with (`ChunkWords`).
fn push_history(words: &mut Vec<u32>, b: BucketHistory<'_>) {
    let word = |made: u32, reach: u32| {
        u32::from(b.bucket) | (made << BUCKET_BITS) | (reach << (BUCKET_BITS + MADE_BITS))
    };
    if b.made >> MADE_BITS == 0 && b.reach < WIDE {
        words.push(word(b.made, b.reach));
    } else {
        words.extend([word(0, WIDE), b.made, b.reach]);
    }
    if b.reach != 0 {
        words.push(b.notes.len() as u32);
        words.extend_from_slice(b.notes);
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
            [len] if self.counts == only_scans => HandOver::Quiet {
                len,
                scans: scans as u32,
            },
            _ => HandOver::Searched(Packed::of(self)),
        };
        self.words.clear();
        self.words.shrink_to(DIAGHASH_NUM_BUCKETS);
        self.start = 0;
        self.asks = false;
        self.counts = ChunkCounts::default();
        found
    }

    /// What another table searched right after this one's last chunk.
    #[cfg(all(
        feature = "parallel",
        any(not(target_arch = "wasm32"), feature = "wasm-threads")
    ))]
    fn append(&mut self, found: HandOver) {
        match found {
            HandOver::Quiet { len, scans } => {
                self.words.push(len);
                self.counts.scans += u64::from(scans);
            }
            HandOver::Searched(other) => {
                debug_assert!(
                    other.parts().0.is_empty(),
                    "a chunk's table keeps no sequence"
                );
                self.words.extend_from_slice(other.chunks());
                // (Whether a reach is not 0 is not asked: a long sequence is one record.)
                self.asks = true;
                self.counts += other.counts();
            }
            HandOver::Nothing | HandOver::Later | HandOver::After(_) => {}
        }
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
    fn counts(&self) -> ChunkCounts {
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
    /// added nothing to the counters but `scans` scans (0 or 1).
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
            Self::Nothing | Self::Later | Self::Quiet { .. } => 0,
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

    /// The check of `chunk`, searched without the history (module doc): what it adds to the count of
    /// extensions, with the lengths after it, when every bucket's reach is at most its length or the
    /// replay of its notes finds the hits it saved to be the one-thread ones; else (lengths
    /// unchanged) why not. The caller then ends the chunk (`end_chunk`) with its length.
    #[inline]
    fn take(&mut self, chunk: &ChunkWords<'_>) -> Result<Extensions, Fails> {
        if chunk.histories().all(|b| b.reach <= self.of(b.bucket)) {
            self.after(chunk);
            return Ok(0);
        }
        self.replay(chunk)
    }

    /// `take` with a bucket whose reach is above its length.
    #[inline(never)]
    fn replay(&mut self, chunk: &ChunkWords<'_>) -> Result<Extensions, Fails> {
        if chunk.histories().any(|b| b.reach == u32::MAX) {
            X_STEPPED_BACK.fetch_add(1, Ordering::Relaxed);
            return Err(Fails::Differs);
        }
        let mut chain = OneThreadChain::default();
        let mut after = Vec::new();
        let (mut added, mut differs) = (0, false);
        for b in chunk.histories() {
            let len = self.of(b.bucket);
            if b.reach <= len {
                after.push((b.bucket, len.max(b.made)));
                continue;
            }
            let (len, more, other) = chain.replay(&b, len)?;
            after.push((b.bucket, len));
            added += more;
            differs |= other;
        }
        for (bucket, len) in after {
            self.len[usize::from(bucket)] = len;
        }
        X_REPLAYED.fetch_add(1, Ordering::Relaxed);
        X_REPAIRED.fetch_add(u64::from(differs), Ordering::Relaxed);
        Ok(added)
    }

    /// The lengths after `chunk`, whose reaches are at most its buckets' lengths (`take`).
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
            *len = table.cells.len(bucket) as u32;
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

/// A sequence that does not pass yet (`OrdinalCheck::accepts`): what it handed over, and for a chunk
/// without the notes it needs what the second scan goes on from (else the sequence is searched again).
pub(super) struct Unsettled {
    found: Packed,
    second_scan: Option<AsksSecondScan>,
}

/// Where the chunk without its notes starts in the sequence's chunks, and the number of
/// `OrdinalCheck::accepts` for those before it.
struct AsksSecondScan {
    from: usize,
    added: Extensions,
}

/// The owner of a hand-over in ordinal order (a parallel stage whose workers search sequences on
/// tables without the history, `begin_spec`): NCBI's one-thread chain lengths before the next
/// sequence, and the check of each sequence's chunks against them.
pub(super) struct OrdinalCheck {
    lengths: ChainLengths,
    /// The lengths before a sequence of more than one chunk, or one that does not pass (a chunk after
    /// the first finds them moved on).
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

    /// What a search handed over, in ordinal order: `Ok` when what it found stands, with the lengths
    /// after it: it was searched on the one-thread table, or every chunk of it passes (`take`); the
    /// caller adds the number to the search's count of extensions (`add_extensions`). Else what it
    /// handed over, for `search_again`, with the lengths at the start of the chunk that does not pass.
    pub(super) fn accepts(&mut self, found: HandOver) -> Result<Extensions, Unsettled> {
        let found = match found {
            HandOver::Nothing | HandOver::Later => return Ok(0),
            HandOver::Quiet { len, .. } => {
                self.lengths.end_chunk(len as usize);
                return Ok(0);
            }
            HandOver::After(lengths) => {
                self.lengths = *lengths;
                return Ok(0);
            }
            HandOver::Searched(found) => found,
        };
        let (mut before, mut chunks) = found.parts();
        while let Some(chunk) = next_chunk(&mut before) {
            self.lengths.after(&chunk);
            self.lengths.end_chunk(chunk.len as usize);
        }
        let (mut from, mut added) = (0, 0);
        while let Some(chunk) = next_chunk(&mut chunks) {
            let next = found.chunks().len() - chunks.len();
            // A chunk that does not pass leaves the lengths as they were at its start, so those before a
            // sequence of one chunk are kept only then.
            if from == 0 && !chunks.is_empty() {
                self.before.set_to(&self.lengths);
            }
            match self.lengths.take(&chunk) {
                Ok(more) => added += more,
                Err(fails) => {
                    if from == 0 {
                        self.before.set_to(&self.lengths);
                    }
                    let second_scan =
                        matches!(fails, Fails::NoNotes).then_some(AsksSecondScan { from, added });
                    return Err(Unsettled { found, second_scan });
                }
            }
            self.lengths.end_chunk(chunk.len as usize);
            from = next;
        }
        Ok(added)
    }

    /// The sequence of `unsettled`, which did not pass (`accepts`): the second scan by `search`, on the
    /// table that `table` gives of `state`, where a chunk has no notes (module doc); `None` when what the
    /// first search found stands. Else what `search` gives on the one-thread table at the sequence's
    /// start. Either way the lengths move past the sequence. `take_back` takes the counts of what does
    /// not stand out of the search's counters: the second scan's, and the first search's when the
    /// sequence is searched again. An error of `search` is returned at once.
    pub(super) fn search_again<S, R, E>(
        &mut self,
        unsettled: Unsettled,
        state: &mut S,
        table: impl Fn(&mut S) -> &mut DiagHashTable,
        take_back: impl Fn(ChunkCounts),
        mut search: impl FnMut(&mut S) -> Result<R, E>,
    ) -> Result<Option<R>, E> {
        let first_search = unsettled.found.counts();
        if let Some(asks) = unsettled.second_scan {
            X_SECOND_SCANS.fetch_add(1, Ordering::Relaxed);
            table(state).begin_verify(Verify::new(self.lengths.clone(), asks, unsettled.found));
            let scanned = search(state);
            let (after, second_scan) = table(state).end_verify();
            take_back(second_scan);
            scanned?;
            if let Some(after) = after {
                self.lengths = after;
                return Ok(None);
            }
        }
        self.lengths.set_to(&self.before);
        take_back(first_search);
        X_SEARCHED_AGAIN.fetch_add(1, Ordering::Relaxed);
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

/// Takes `counts`, of a search whose results do not stand, out of `good_init_extends`, where the
/// search counted its saved hits or where that count is added in the end, and out of the batch's
/// LOSAT_TIMING counters. (LOSAT_TIMING's times keep every search: each took its time.) A count that
/// is added later leaves `good_init_extends` below 0 until then: atomic arithmetic wraps.
pub(super) fn take_back(
    counts: ChunkCounts,
    good_init_extends: &std::sync::atomic::AtomicU64,
    batch: &super::prelim_subject::PrelimBatch<'_>,
) {
    use std::sync::atomic::Ordering::Relaxed;
    good_init_extends.fetch_sub(counts.saved, Relaxed);
    if let Some(timing) = batch.timing_ref {
        timing.ungapped_calls.fetch_sub(counts.extended, Relaxed);
        timing.scan_calls.fetch_sub(counts.scans, Relaxed);
        timing.gapped_calls.fetch_sub(counts.gapped, Relaxed);
    }
}

/// Puts the ungapped extensions of a search that stands (`OrdinalCheck::accepts`) in LOSAT_TIMING's
/// count: those of the one-thread search.
pub(super) fn add_extensions(added: Extensions, batch: &super::prelim_subject::PrelimBatch<'_>) {
    if let Some(timing) = batch.timing_ref {
        // (A number below 0 is taken off: atomic arithmetic wraps.)
        timing
            .ungapped_calls
            .fetch_add(added as u64, Ordering::Relaxed);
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
    /// is (one without letters or left out by the database index, or one shorter than a word that is
    /// not searched) or comes with a later record of its block (`Searched::start`), at the latest
    /// under the block's last ordinal. Not called for
    /// `HandOver::Later`, for a sequence that could not be read again, nor for any after it.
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
        })
    }

    /// The start of a chunk searched without the history: empty chains, cells made at the tails
    /// (`insert_spec`), each bucket's reach kept until the chunk's end
    /// (`Spec::end_chunk`).
    pub(super) fn begin_spec(&mut self) {
        if self.spec.is_none() {
            self.cells.clear();
            self.spec = Some(Box::new(Spec::new()));
        }
        // (The end of the previous chunk emptied its chains.)
        debug_assert!(self.cells.is_empty());
        debug_assert!((self.spec.as_ref()).is_some_and(|spec| spec.several == [0; LANES]));
    }

    /// The start of a stretch on a table searched without the history: of the chunks of a sequence that
    /// it searches one after another, whose notes share their room (module doc, "The replay"). Nothing
    /// on any other table.
    #[inline]
    pub(super) fn spec_stretch_begin(&mut self) {
        if let Some(spec) = self.spec.as_deref_mut() {
            spec.stretch_room = FIXED_BYTES;
            if std::mem::take(&mut spec.any_had) {
                spec.had.fill(0);
            }
        }
    }

    /// The start of a chunk of `len` letters, on a table searched without the history: what its notes
    /// may cost (`Spec::room`, `Spec::walk`). Nothing on any other table.
    #[inline]
    pub(super) fn spec_chunk_begin(&mut self, len: usize) {
        if let Some(spec) = self.spec.as_deref_mut() {
            spec.stretch_room += len / 4;
            spec.room = Some(spec.stretch_room);
            spec.walk = len as u64;
        }
    }

    /// The start of the second scan `verify` of a sequence (module doc).
    fn begin_verify(&mut self, verify: Verify) {
        self.spec = None;
        self.begin_spec();
        // The offset decides nothing here, but the levels must not overflow.
        self.offset = verify.lengths.offset;
        if let Some(spec) = self.spec.as_deref_mut() {
            spec.verify = Some(Box::new(verify));
        }
        self.follow_chunk();
    }

    /// The buckets that the second scan follows in the chunk that comes next: their chains start with
    /// two dead cells, which the first search's chain would take first (module doc, item 3), and no
    /// level of theirs is past the largest one. So every hit of theirs that is rejected or inserts
    /// comes to where few of a first search do (`asks_rejected`, and through `insert_first` the test of
    /// a closed run in `insert_spec`): a first search has no test for the second scan.
    fn follow_chunk(&mut self) {
        let Some(spec) = self.spec.as_deref_mut() else {
            return;
        };
        let Some(verify) = spec.verify.as_deref() else {
            return;
        };
        spec.closed_level = i32::MAX;
        for &bucket in &verify.followed {
            let bucket = usize::from(bucket);
            self.cells.fill(bucket, 2, DEAD_CELL);
            spec.buckets[bucket].max_level = i32::MAX;
            spec.buckets[bucket].closed_level = i32::MAX;
        }
    }

    /// The end of the second scan: the one-thread lengths after the sequence when each of its chunks came
    /// and the same hits are saved, and what to take out of the search's counters for it. The table needs
    /// a `begin_exact` or `begin_spec` before its next use.
    fn end_verify(&mut self) -> (Option<ChainLengths>, ChunkCounts) {
        let verify = self
            .spec
            .take()
            .and_then(|spec| spec.verify)
            .expect("end_verify on a table without a second scan");
        let mut counts = verify.counts;
        if verify.refused || verify.next != verify.first.chunks().len() {
            return (None, counts);
        }
        // (The number of `OrdinalCheck::accepts` is added: atomic arithmetic wraps.)
        counts.extended = counts.extended.wrapping_sub(verify.added as u64);
        (Some(verify.lengths), counts)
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

    /// Whether the second scan looks at the hits of `diag`.
    #[inline]
    pub(super) fn follows(&self, diag: i32) -> bool {
        self.spec
            .as_ref()
            .and_then(|spec| spec.verify.as_ref())
            .is_some_and(|verify| verify.looked_at[bucket_of(diag)])
    }

    /// In the second scan, the lookup hits of `pairs` that it looks at, in order: the first ones of a
    /// buffer, and how many they are; `None` on any other table, which takes them all. `keep_buffer`
    /// takes the buffer back. (A hash table's diagonals are not masked, and the word extension keeps
    /// them.)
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
            let diag = (pair.s_off as isize - pair.q_off as isize) as i32;
            n += usize::from(verify.looked_at[bucket_of(diag)]);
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

    /// The start of a chunk searched on the one-thread table: `lengths` dead cells per bucket
    /// (module doc, items 2-3), NCBI's form.
    pub(super) fn begin_exact(&mut self, lengths: &ChainLengths) {
        self.spec = None;
        self.offset = lengths.offset;
        self.cells.clear();
        for (bucket, &len) in lengths.len.iter().enumerate() {
            if len > 0 {
                self.cells.fill(bucket, len as usize, DEAD_CELL);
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
            self.cells.clear();
            self.follow_chunk();
            return;
        }
        spec.end_chunk(subject_len as u32);
        self.cells.clear();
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
    /// HSPs. One whose chunks pass with any lengths waits for the next hand-over (at the latest
    /// `end_of_block`): `HandOver::Later` when it is kept, `None` when there is nothing to keep.
    #[inline]
    pub(super) fn hand_over_kept(&mut self, known: bool, kept: bool) -> Option<HandOver> {
        if !known {
            if let Some(spec) = self.spec.as_deref_mut() {
                if !spec.found.asks {
                    spec.found.end_passing_sequence();
                    return kept.then_some(HandOver::Later);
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

    /// The table of partition `part` of `parts` at the start of a one-hit seed stage in strips on
    /// `stage`, the cells of whose buckets it has: the state of a table searched without the history too,
    /// with no counts of its own; none where `stage` has the history (module doc, "Where it is used").
    /// `stage` keeps none of the partition's notes until `x_end_part`.
    pub(super) fn x_begin_part(&mut self, stage: &mut DiagHashTable, part: usize, parts: usize) {
        let Some(from) = stage.spec.as_deref_mut() else {
            self.spec = None;
            return;
        };
        let spec = self.spec.get_or_insert_with(|| Box::new(Spec::new()));
        spec.several = [0; LANES];
        spec.take_buckets(from, |bucket| bucket % parts == part);
        spec.room = from.room.map(|room| room / parts);
        spec.walk = from.walk / parts as u64;
        spec.had.copy_from_slice(&from.had);
        spec.closed_level = from.closed_level;
        spec.stale_below = from.stale_below;
        spec.counts = ChunkCounts::default();
    }

    /// The end of a one-hit seed stage in strips on a table searched without the history: takes
    /// over what the partition `part` (`x_begin_part`) keeps for the check of its buckets. A partition
    /// that dropped its notes drops the chunk's. The chains stay those of the stage's start, for the
    /// chunk's end to empty: no insert may follow.
    pub(super) fn x_end_part(&mut self, part: &mut DiagHashTable) {
        let (Some(spec), Some(found)) = (self.spec.as_deref_mut(), part.spec.as_deref_mut()) else {
            debug_assert!(false, "a partition or its stage has the history");
            return;
        };
        spec.take_buckets(found, |_| true);
        if spec.room.is_none() || found.room.is_none() {
            spec.drop_notes();
        }
        spec.closed_level = spec.closed_level.max(found.closed_level);
        spec.stale_below = spec.stale_below.max(found.stale_below);
        spec.counts += found.counts;
    }

    /// Tests: `x_begin_part`, with the counts so far.
    #[cfg(all(
        test,
        feature = "parallel",
        any(not(target_arch = "wasm32"), feature = "wasm-threads")
    ))]
    pub(super) fn test_copy_spec(&mut self, from: &DiagHashTable) {
        self.spec = from.spec.as_deref().map(|from| {
            Box::new(Spec {
                several: from.several,
                buckets: from.buckets.clone(),
                notes: from.notes.clone(),
                room: from.room,
                stretch_room: from.stretch_room,
                had: from.had.clone(),
                any_had: from.any_had,
                walk: from.walk,
                closed_level: from.closed_level,
                stale_below: from.stale_below,
                extended: from.extended,
                counts: from.counts,
                found: Searched::default(),
                verify: None,
            })
        });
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

    /// Tests: the letters that the extensions of rejected hits may still walk (`Spec::walk`), on a table
    /// searched without the history.
    #[cfg(all(
        test,
        feature = "parallel",
        any(not(target_arch = "wasm32"), feature = "wasm-threads")
    ))]
    pub(super) fn test_walk(&self) -> u64 {
        self.spec
            .as_deref()
            .expect("a table without the history")
            .walk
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
        assert_eq!(spec.several, [0; LANES]);
        assert_eq!([spec.closed_level, spec.stale_below], [i32::MIN; 2]);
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

    /// Whether the ungapped extension of a hit that no cell rejects ran (LOSAT_TIMING's count, whose
    /// blocks it is called from), on a table searched without the history; nothing on any other
    /// table. (A seed that LOSAT_X_BNSEEDBOUND rejects is inserted without its extension.)
    #[inline]
    pub(super) fn note_extended(&mut self, extended: bool) {
        if let Some(spec) = self.spec.as_deref_mut() {
            spec.counts.extended += u64::from(extended);
            spec.extended = extended;
        }
    }

    /// The `walked` letters of the ungapped extension of a hit that no cell rejects, on a table searched
    /// without the history (the extensions of rejected hits may walk as many for the notes,
    /// `Spec::walk`); nothing on any other table.
    #[inline(always)]
    pub(super) fn note_walked(&mut self, walked: usize) {
        if let Some(spec) = self.spec.as_deref_mut() {
            spec.walk += walked as u64;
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

    /// A hit on `diag` at `s_off_pos` that `level`, the one it read, rejects, on a table searched
    /// without the history (a scan asks once, for a chunk or a batch of pairs, whether its table is
    /// one: `is_spec`): whether the check needs to know what the hit writes when it is not rejected.
    /// The caller then finds that out and notes it (`note_rejected`), unless the word is masked: such a
    /// hit writes nothing in any chain.
    #[inline(always)]
    pub(super) fn asks_rejected(&mut self, diag: i32, s_off_pos: i32, level: i32) -> bool {
        debug_assert!(s_off_pos < level);
        (self.spec.as_deref_mut()).is_some_and(|spec| spec.asks_rejected(diag, s_off_pos, level))
    }

    /// The note of a rejected hit that `asks_rejected` asked for, whose extension has `walked`
    /// letters (0: none ran); `window_size` as an insert's.
    #[inline(never)]
    pub(super) fn note_rejected(
        &mut self,
        diag: i32,
        s_off_pos: i32,
        writes: HitWrites,
        walked: usize,
        window_size: i32,
    ) {
        if let Some(spec) = self.spec.as_deref_mut() {
            spec.note_rejected(diag, s_off_pos, 1 - window_size, writes, walked);
        }
    }

    /// The insert on a table searched without the history that writes the first cell of its bucket for
    /// sure, as most do: the bucket has no cell (but room for one), or one that is writable (nothing is
    /// to be kept for the check then, `SpecBucket`), or the insert ends a run. `false`, with nothing
    /// done, for any other insert, which `insert_spec` makes: this one calls nothing.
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
        let cell = DiagHashCell {
            diag,
            level,
            hit_len,
            hit_saved,
        };
        match self.cells.len(bucket) {
            0 => return self.cells.push_in_room(bucket, cell),
            1 => {
                let one = self.cells.cell(bucket, 0);
                if one.diag != diag && s_off - one.level <= window_size {
                    return false;
                }
                self.cells.set(bucket, 0, cell);
            }
            _ => {
                let ends = (self.spec.as_deref_mut())
                    .is_some_and(|spec| spec.ends_run(bucket, s_off, level, 1 - window_size));
                if !ends {
                    return false;
                }
                // The first cell is the one to write, and the last one's rank is the number of cells
                // the run starts with, which does not count (module doc, item 5): no walk.
                self.cells.set(bucket, 0, cell);
            }
        }
        true
    }

    /// An insert that `insert_first` does not make, on a table searched without the history:
    /// `insert_inl`'s statements. The same cell is written (the first writable one), a cell is made at
    /// the chain's tail instead of its head, and the bucket's reach, cells made and notes are kept
    /// (module doc). `s_off` is the inserting hit's `s_off_pos`, the one its decision was made with
    /// (na_ungapped.c:839, 939-941). Its arguments are `insert_plain`'s, which so ends in a jump to it.
    #[inline(never)]
    pub(super) fn insert_spec(
        &mut self,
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
        let bucket = bucket_of(diag);
        let cell = DiagHashCell {
            diag,
            level,
            hit_len,
            hit_saved,
        };
        let len = self.cells.len(bucket);
        if len < 2 {
            if len == 1 {
                spec.begin_bucket(bucket, self.cells.cell(bucket, 0).level, level);
            }
            self.cells.push(bucket, cell);
            return true;
        }
        if s_off < spec.buckets[bucket].closed_level {
            if spec.verify.is_some() {
                return self.insert_again(bucket, cell, s_off, window_size);
            }
            spec.step_back(bucket);
        }
        debug_assert!(len == spec.buckets[bucket].made as usize);
        let b = &mut spec.buckets[bucket];
        b.max_level = b.max_level.max(level);
        let stale_below = s_off - window_size;
        let first = self.cells.writable::<false>(bucket, diag, stale_below);
        if let Some((first, _)) = first.filter(|_| b.asks_rank()) {
            let used = b.used as usize;
            // (The first one is found again where no other cell is writable.)
            let last = self.cells.writable::<true>(bucket, diag, stale_below);
            let mut last = last.map(|(at, _)| at);
            if last.is_some_and(|last| last >= used) {
                // A dead cell after the run's.
                last = (first..used).rev().find(|&at| {
                    let cell = self.cells.cell(bucket, at);
                    cell.diag == diag || cell.level < stale_below
                });
            }
            if let Some(last) = last.filter(|&last| last != first) {
                let rank = last as u32 + 1;
                if rank > b.run_made {
                    b.reach = b.reach.max(rank);
                }
                if b.needs_notes_at(rank) {
                    spec.start_notes(bucket, 1 - window_size, &self.cells);
                }
            }
        }
        if spec.buckets[bucket].needs_notes {
            let extended = spec.extended;
            let writes = HitWrites {
                level,
                saved: hit_saved,
                extended,
            };
            spec.note_insert(bucket, diag, s_off, writes, 1 - window_size);
        }
        let b = &mut spec.buckets[bucket];
        if let Some((first, old)) = first {
            b.used = b.used.max(first as u32 + 1);
            if b.needs_notes && old.diag != diag {
                b.lost = b.lost.max(old.level);
            }
            self.cells.set(bucket, first, cell);
        } else {
            // (No cell is writable: the run wrote them all, or the scan stepped back.)
            debug_assert!(b.used == b.made || b.reach == u32::MAX);
            b.made += 1;
            b.used = b.made;
            self.cells.push(bucket, cell);
        }
        true
    }

    /// `insert_spec` in the second scan: into the first search's chain and the one-thread chain.
    #[cold]
    #[inline(never)]
    fn insert_again(
        &mut self,
        bucket: usize,
        cell: DiagHashCell,
        s_off: i32,
        window_size: i32,
    ) -> bool {
        if let Some(spec) = self.spec.as_deref_mut() {
            let writes = HitWrites {
                level: cell.level,
                saved: cell.hit_saved,
                extended: spec.extended,
            };
            if let Some(verify) = spec.verify.as_deref_mut() {
                verify.insert(bucket, cell.diag, s_off, window_size, writes);
            }
        }
        match (self.cells).writable::<false>(bucket, cell.diag, s_off - window_size) {
            Some((at, _)) => self.cells.set(bucket, at, cell),
            None => self.cells.push(bucket, cell),
        }
        true
    }
}

#[cfg(test)]
#[path = "diag_spec_tests.rs"]
mod tests;
