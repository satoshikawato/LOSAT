//! In-build closing of BLASTP compressed lookup-table blocks (case 3a of line RG item X-bxmem-r).
//!
//! Instead of pre-counting every query offset's neighbours in a separate pass
//! (`CompressedWordCount`), `x_bp_build_compressed_block` closes each block at an NCBI batch
//! boundary inside the 4-byte-per-append record fill (`x_clut_direct.rs`), stopping a batch as
//! soon as its words pass the remaining room (`k_most` plus the largest batch seen so far, minus
//! `block_words`, where `k_most` is four hits per backbone cell: dev's bound). The words are those
//! of all waves: Wave 0's records, or with waves each offset's words of all waves, counted without
//! writing them (`x_offset_words`), in the batches whose words decide whether a later batch fits
//! (`x_pass1_close_block`).
//!
//! Exact algebraic identity: for `block_words` (sum of accepted batches before batch `b`),
//! `max_batch` (largest batch seen so far), and `w` (words of batch `b`), the new sum stays
//! within `k_most` plus the new maximum batch size if and only if either:
//!   - `block_words` is at most `k_most` (batch `b` always fits regardless of its size), OR
//!   - `block_words` exceeds `k_most` and `w` is at most the remaining room (`k_most` plus
//!     `max_batch` minus `block_words`), which is strictly below `max_batch`, so `max_batch`
//!     never increases and the remaining room is bounded before batch `b` begins.
//!
//! When batch `b` overflows its room, the block closes deterministically before batch `b`
//! (identical at any thread count) and hands the already-recorded appends plus un-enumerated suffix
//! segments of batch `b` (`XBlockCarry`) to the next block so no offset is enumerated twice.
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:1168-1175, :1182-1242
//! NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_aalookup.h:189,221-231

use super::*;
use std::sync::atomic::{AtomicBool, AtomicUsize};

// No NCBI counterpart. Specialize only the five-letter BLASTP block builder.
#[inline]
fn x_clut5_mode() -> u8 {
    static MODE: std::sync::OnceLock<u8> = std::sync::OnceLock::new();
    *MODE.get_or_init(|| match std::env::var("LOSAT_X_CLUT5").as_deref() {
        Ok("loop") => 1,
        Ok("1") => 2,
        _ => 0,
    })
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:919-929,1019-1053,1075-1121
#[inline]
fn x_block_word(words: &XWords<'_>, word: &[u8], sink: &mut impl XSink) {
    let mode = x_clut5_mode();
    if mode != 0 && words.word_length == 5 && words.alphabet == 15 {
        if let (Some(pairs), Ok(five)) = (&words.pairs, <&[u8; 5]>::try_from(word)) {
            return x_five(words, pairs, five, sink, mode == 2);
        }
    }
    words.for_each_word(word, sink);
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:969-998,1019-1053,1075-1121
// Expand the three outer calls of neighbors_paired in their original order.
// The remaining pair uses the existing sorted row. Its best score is the sum
// of its two maxima. Any pair except (0,0) scores at most max((1,0),(0,1)),
// so a strict miss there leaves (0,0) alone, ties included in the normal path.
#[inline(never)]
fn x_five(
    words: &XWords<'_>,
    pairs: &XPairTable,
    word: &[u8; 5],
    sink: &mut impl XSink,
    single: bool,
) {
    let mut own = 0i32;
    for &c in word {
        let code = words.compress_table[c as usize] as usize;
        if code >= 15 {
            return;
        }
        own += words.matrix[c as usize][code];
    }
    let t = words.threshold;
    if t == 0 || own < t {
        let (index, skip) = compute_compressed_index(5, word, 15, words.scaled_compress_table);
        if skip == 0 {
            sink.one(index as u32);
        }
    }
    if t == 0 {
        return;
    }
    let [a, b, c, d, e] = word.map(usize::from);
    let row = pairs.row(d, e);
    let score = &words.info.matrix_sorted;
    let code = &words.info.matrix_sorted_char;
    let (sa, sb, sc) = (&score[a], &score[b], &score[c]);
    let (ca, cb, cc) = (&code[a], &code[b], &code[c]);
    let high = score[d][0] + score[e][0];
    let second = (score[d][1] + score[e][0]).max(score[d][0] + score[e][1]);
    let direct = (u32::from(code[d][0]) + 15 * u32::from(code[e][0])) * 3375;
    for i in 0..15 {
        let bound_a = sa[i] + sb[0] + sc[0] + high;
        if bound_a < t {
            break;
        }
        let x = u32::from(ca[i]);
        for j in 0..15 {
            let ab = sa[i] + sb[j];
            if ab + sc[0] + high < t {
                break;
            }
            let xy = x + 15 * u32::from(cb[j]);
            for k in 0..15 {
                let abc = ab + sc[k];
                if abc + high < t {
                    break;
                }
                let partial = xy + 225 * u32::from(cc[k]);
                let key = t.saturating_sub(abc);
                if single && key > second {
                    sink.one(partial + direct);
                } else {
                    row.emit(key, partial, 3375, sink);
                }
            }
        }
    }
}

// No NCBI counterpart: one worker record of the batch that closed a block in Pass 1, carried
// whole to the next block so that its entries stay where they were written (none is copied, split
// or moved). Its runs tile the record in order; each is one slot of the next block's batch 0.
pub(crate) struct XCarriedRecord<const BLOCK: usize = X_RECORD_BLOCK> {
    targets: XRecord<BLOCK>,
    per_offset: Vec<(i32, u32)>,
    word_starts: Vec<XWordStart>,
    runs: Vec<XCarriedRun>,
}

// No NCBI counterpart: a test's view of a record's entries: the address and length of each block.
#[cfg(test)]
fn x_spans<const BLOCK: usize>(record: &XRecord<BLOCK>) -> Vec<(usize, usize)> {
    record
        .blocks()
        .map(|block| (block.as_ptr() as usize, block.len()))
        .collect()
}

// No NCBI counterpart: a test's view, on the thread that builds the blocks, of where the records of
// an overflowing capped batch were written when it carries them (`x_record_capped_batch`, `.0`)
// and where the next block's batch 0 reads them (`x_pass1_close_block`, `.1`), as `x_spans` of
// each, so that a test can pin that a carry moves no entry.
#[cfg(test)]
type XCarrySpans = (Vec<Vec<(usize, usize)>>, Vec<Vec<(usize, usize)>>);

#[cfg(test)]
thread_local! {
    static X_CARRY_SPANS: std::cell::RefCell<XCarrySpans> =
        const { std::cell::RefCell::new((Vec::new(), Vec::new())) };
}

// No NCBI counterpart: one run of an `XCarriedRecord` (a prefix of a part of the closing batch),
// as ranges of the record's appends, `(query_offset, appends)` and word starts.
struct XCarriedRun {
    targets: std::ops::Range<usize>,
    offsets: std::ops::Range<usize>,
    starts: std::ops::Range<usize>,
}

// No NCBI counterpart: one ordered element of an `XBlockCarry` (either run `run` of carried record
// `record`, the already-recorded appends of a prefix of a part, or un-enumerated `(left, right)`
// query segments strictly between two recorded prefixes). Keeping `Recorded` and `Segments` in
// monotonic offset order guarantees that splitting `Segments` into parallel runs can never
// interleave across a `Recorded` run.
enum XCarryItem {
    Recorded { record: usize, run: usize },
    Segments(Vec<(i32, i32)>),
}

// No NCBI counterpart: carried records and un-enumerated suffix segments for batch 0 of the next
// block after an in-build block cut.
pub(crate) struct XBlockCarry<const BLOCK: usize = X_RECORD_BLOCK> {
    records: Vec<XCarriedRecord<BLOCK>>,
    items: Vec<XCarryItem>,
}

impl<const BLOCK: usize> XBlockCarry<BLOCK> {
    // No NCBI counterpart: shifts carried query offsets when advancing the window's query slice.
    pub(crate) fn rebase(&mut self, shift: i32) {
        for record in &mut self.records {
            for (off, _) in &mut record.per_offset {
                *off -= shift;
            }
            for start in &mut record.word_starts {
                start.offset -= shift;
            }
        }
        for item in &mut self.items {
            if let XCarryItem::Segments(segments) = item {
                for (left, right) in segments {
                    *left -= shift;
                    *right -= shift;
                }
            }
        }
    }

    #[cfg(test)]
    pub(crate) fn recorded_appends(&self) -> usize {
        self.records.iter().map(|record| record.targets.len()).sum()
    }

    // No NCBI counterpart: a test's view of where the carried entries lie (the address and
    // length of every block of every carried record), to pin that the next block reads them where
    // they were written.
    #[cfg(test)]
    pub(crate) fn record_blocks(&self) -> Vec<Vec<(usize, usize)>> {
        self.records
            .iter()
            .map(|record| x_spans(&record.targets))
            .collect()
    }

    // No NCBI counterpart: a test's view of the order of the carried runs: for each carried record,
    // the places of its runs among the carry's items (the order of the next block's slots).
    #[cfg(test)]
    pub(crate) fn record_run_places(&self) -> Vec<Vec<usize>> {
        let mut places = vec![Vec::new(); self.records.len()];
        for (at, item) in self.items.iter().enumerate() {
            if let XCarryItem::Recorded { record, .. } = item {
                places[*record].push(at);
            }
        }
        places
    }
}

// No NCBI counterpart: outcome of `x_bp_build_compressed_block`.
pub(crate) struct XBlockBuildResult {
    pub(crate) table: XCompressedLookup,
    pub(crate) accepted_batches: usize,
    pub(crate) max_batch_words: usize,
    pub(crate) carry: Option<XBlockCarry>,
    pub(crate) pairs: Option<Arc<XPairTable>>,
}

// No NCBI counterpart: Pass-1 state produced by `x_bp_compressed_block_pass1` (during the
// preceding block's preliminary scan) and consumed by `x_bp_compressed_block_finish` (after the
// preceding block's preliminary scan returns its table vectors to `XFlatSpare`).
pub(crate) struct XCompressedBlockPass1 {
    matrix: ScoringMatrix,
    word_size: usize,
    scaled_threshold: i32,
    header: XHeader,
    wave_letters: usize,
    waves: usize,
    max_appends: usize,
    parts: usize,
    on: bool,
    batch_locs: Vec<Vec<(i32, i32)>>,
    res: XWave0BlockResult<X_RECORD_BLOCK>,
    pairs: Option<Arc<XPairTable>>,
}

impl XCompressedBlockPass1 {
    // No NCBI counterpart: read-only access to the Pass 1 append count for main-thread buffer
    // sizing before Phase 2 (`x_lookup_ahead.rs`).
    #[cfg(all(
        feature = "parallel",
        any(not(target_arch = "wasm32"), feature = "wasm-threads")
    ))]
    pub(crate) fn total_appends(&self) -> usize {
        self.res.total_appends
    }
}

// No NCBI counterpart: counts the cells `XWords` gives, without writing them (the walk that the
// unit tests compare `x_offset_words` with).
#[cfg(test)]
struct XCountSink(usize);

#[cfg(test)]
impl XSink for XCountSink {
    #[inline(always)]
    fn one(&mut self, _index: u32) {
        self.0 += 1;
    }

    #[inline(always)]
    fn many(&mut self, _partial: u32, last: &[u32]) {
        self.0 += last.len();
    }

    #[inline(always)]
    fn many_coded(&mut self, _partial: u32, _scale: u32, codes: &[u8]) {
        self.0 += codes.len();
    }
}

// No NCBI counterpart: a test's sum of the words `x_offset_words` counted on its thread (one part
// runs Pass 1 on the calling thread), so that a test can pin which batches Pass 1 counts.
#[cfg(test)]
thread_local! {
    static X_OFFSET_WORDS_COUNTED: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
}

// No NCBI counterpart: the words of the offset at `start` in all waves (its own cell and its
// neighbours over every last letter, `XWords::words_from`), counted without writing them.
#[inline]
fn x_offset_words(
    words: &XWords<'_>,
    start: &XWordStart,
    word: &[u8],
    scratch: &mut XWordsScratch,
) -> usize {
    let count = words.words_from(start, word, scratch);
    #[cfg(test)]
    X_OFFSET_WORDS_COUNTED.with(|counted| counted.set(counted.get() + count));
    count
}

// No NCBI counterpart: the cut of a block with waves (word sizes 6 and 7): `k_most`. Dev's bound
// (`x_word_blocks`): four hits per cell of the whole backbone plus the largest batch, on all
// waves' words, so Pass 1 counts all waves' words of the batches whose words decide whether a
// later batch fits (`x_offset_words`, `x_pass1_close_block`; none in a window of one batch).
fn x_waved_cut(header: &XHeader, k_most_override: Option<usize>) -> usize {
    k_most_override.unwrap_or(COMPRESSED_HITS_PER_BACKBONE_CELL * (header.backbone_size - 1))
}

// No NCBI counterpart: groups `locations` (sorted, disjoint within queries) by `batch_ends`.
fn x_split_locations_by_batch(
    locations: &[(i32, i32)],
    batch_ends: &[i32],
) -> Vec<Vec<(i32, i32)>> {
    let mut per_batch: Vec<Vec<(i32, i32)>> = vec![Vec::new(); batch_ends.len()];
    let mut batch = 0usize;
    for &(left, right) in locations {
        while batch + 1 < batch_ends.len() && left >= batch_ends[batch] {
            batch += 1;
        }
        per_batch[batch].push((left, right));
    }
    per_batch
}

// No NCBI counterpart: number of runs per batch in a multi-batch window.
fn x_batch_run_pieces(parts: usize) -> usize {
    if parts <= 1 {
        1
    } else {
        x_bucket_pieces(parts)
    }
}

// No NCBI counterpart: worker pool that preserves accumulated `XWorkerRecord`s across Case A
// batches so one `XRecord` per worker serves every accepted batch of the block.
// No NCBI counterpart: memory only; it changes no value NCBI computes. A new worker record of Pass 1,
// whose first block is, in this order, a kept first block of an earlier block's records
// (`seg_pool`, `XSegmentPool`; its pages were returned when it was read), taken with no system
// call, or a new one. `seg_pool` is locked only for the pop: a new block's map and advice wait for
// the process's `mmap_lock` (behind the page return of the give, `x_no_huge_pages`), and no other
// worker's take waits with them.
fn x_new_worker_record<const BLOCK: usize>(
    seg_pool: &Mutex<Vec<XFirst>>,
    first_cap: usize,
) -> XWorkerRecord<BLOCK> {
    let kept = x_lock(seg_pool).pop();
    let targets = kept.map_or_else(|| XRecord::new(first_cap), XRecord::from_first);
    XWorkerRecord {
        targets,
        per_offset: Vec::new(),
        runs: Vec::new(),
        stop: false,
    }
}

struct XAccumWorkerSlot<'a, const BLOCK: usize> {
    worker: Option<XWorkerRecord<BLOCK>>,
    pool: &'a Mutex<Vec<XWorkerRecord<BLOCK>>>,
    segments: &'a Mutex<Vec<XFirst>>,
}

impl<'a, const BLOCK: usize> XAccumWorkerSlot<'a, BLOCK> {
    fn new(
        pool: &'a Mutex<Vec<XWorkerRecord<BLOCK>>>,
        segments: &'a Mutex<Vec<XFirst>>,
        first_cap: usize,
    ) -> Self {
        let worker = x_lock(pool)
            .pop()
            .unwrap_or_else(|| x_new_worker_record(segments, first_cap));
        Self {
            worker: Some(worker),
            pool,
            segments,
        }
    }

    fn record_mut(&mut self) -> &mut XWorkerRecord<BLOCK> {
        self.worker.as_mut().expect("worker present until drop")
    }
}

impl<const BLOCK: usize> Drop for XAccumWorkerSlot<'_, BLOCK> {
    fn drop(&mut self) {
        if std::thread::panicking() {
            return;
        }
        if let Some(worker) = self.worker.take() {
            if worker.runs.is_empty() && !worker.stop {
                let first = worker.targets.into_first();
                if first.0.capacity() != 0 {
                    x_lock(self.segments).push(first);
                }
            } else {
                x_lock(self.pool).push(worker);
            }
        }
    }
}

// No NCBI counterpart: what `x_record_uncapped_runs` returns.
struct XUncappedRuns {
    /// The batch's records (its Wave 0 appends, or its only wave's).
    appends: usize,
    /// With `count`, the words of all waves of the starts counted (all of them, or those counted
    /// up to the count reaching `settle`, so then at least `settle`); else `appends`.
    words: usize,
    /// Whether the records passed `max_appends` (the batch stopped part-way).
    stopped: bool,
    /// Each run's word starts, in the order of the runs.
    starts: Vec<Vec<XWordStart>>,
    /// The runs whose starts were not all counted: the run's slot and its first start not counted
    /// (the count stops at a prefix of each run's starts).
    uncounted: Vec<(usize, usize)>,
}

// No NCBI counterpart: records one uncapped batch (Batch 0 or Case A `block_words <= k_most`)
// into `worker_pool`, assigning global run slots `run_slots[i]`, and with `count` counts each
// recorded offset's words of all waves (`x_offset_words`) until the words counted reach `settle`
// (0: none), where the cut no longer depends on the rest (`x_pass1_close_block`); recording goes
// on. One rule for every input: each part counts while the shared `settled` is unset, so which
// part counted which offsets changes only the words counted past `settle`, never a decision.
#[allow(clippy::too_many_arguments)]
fn x_record_uncapped_runs<const BLOCK: usize, const CHUNK: usize, const WAVED: bool>(
    words: &XWords<'_>,
    word_size: usize,
    query: &[u8],
    runs: &[Vec<(i32, i32)>],
    run_slots: &[usize],
    wave_letters: &std::ops::Range<u32>,
    count: bool,
    settle: usize,
    wave_buckets: usize,
    prior_appends: usize,
    max_appends: usize,
    parts: usize,
    passes: XBucketPasses<'_>,
    first_cap: usize,
    worker_pool: &Mutex<Vec<XWorkerRecord<BLOCK>>>,
    seg_pool: &Mutex<Vec<XFirst>>,
    dead: Option<&XDeadHits>,
) -> XUncappedRuns {
    let run_count = runs.len();
    if run_count == 0 {
        return XUncappedRuns {
            appends: 0,
            words: 0,
            stopped: false,
            starts: Vec::new(),
            uncounted: Vec::new(),
        };
    }
    let appended = AtomicUsize::new(prior_appends);
    let stopped = AtomicBool::new(false);
    let batch_added = AtomicUsize::new(0);
    let batch_counted = AtomicUsize::new(0);
    // The words counted by every part, and whether they reached `settle` (once set, a part's later
    // loads see it set: its starts counted are a prefix of its run's).
    let counted_all = AtomicUsize::new(0);
    let settled = AtomicBool::new(settle == 0);
    let run_starts = passes.run(
        run_count,
        false,
        || XAccumWorkerSlot::<BLOCK>::new(worker_pool, seg_pool, first_cap),
        |slot, idx| {
            let worker = slot.record_mut();
            let before_run = worker.targets.len();
            let mut local_starts = Vec::new();
            let mut counted = 0usize;
            let mut counted_starts = 0usize;
            let mut scratch = XWordsScratch::default();
            let mut state = XRunAppendState::<BLOCK, CHUNK>::new(
                worker,
                prior_appends,
                max_appends,
                parts,
                &appended,
                &stopped,
                dead,
            );
            for &segment in &runs[idx] {
                let complete = x_for_each_offset(word_size, query, &[segment], |offset, word| {
                    if WAVED {
                        let Some(start) = words.word_start(word, offset) else {
                            return true;
                        };
                        // A refused start's room stops the run, as a refused record's
                        // (`XRunAppendState::refuse`; item X-wasmcell of line RG-X).
                        if !x_try_push(&mut local_starts, start) {
                            return state.refuse();
                        }
                        if count && !settled.load(Ordering::Relaxed) {
                            let n = x_offset_words(words, &start, word, &mut scratch);
                            counted += n;
                            counted_starts += 1;
                            if counted_all.fetch_add(n, Ordering::Relaxed) + n >= settle {
                                settled.store(true, Ordering::Relaxed);
                            }
                        }
                        state.record_offset(offset, |targets| {
                            words.for_each_word_from(&start, word, wave_letters, targets);
                        })
                    } else {
                        state.record_offset(offset, |targets| x_block_word(words, word, targets))
                    }
                });
                if !complete {
                    break;
                }
            }
            let added = state.worker.targets.len() - before_run;
            batch_added.fetch_add(added, Ordering::Relaxed);
            batch_counted.fetch_add(counted, Ordering::Relaxed);
            state.finish(run_slots[idx], wave_buckets);
            (local_starts, counted_starts)
        },
    );
    let appends = batch_added.into_inner();
    let mut starts = Vec::with_capacity(run_count);
    let mut uncounted = Vec::new();
    for (&slot, (run, counted_starts)) in run_slots.iter().zip(run_starts) {
        if count && counted_starts < run.len() {
            uncounted.push((slot, counted_starts));
        }
        starts.push(run);
    }
    XUncappedRuns {
        appends,
        words: if count {
            batch_counted.into_inner()
        } else {
            appends
        },
        stopped: stopped.load(Ordering::Relaxed),
        starts,
        uncounted,
    }
}

// No NCBI counterpart: the words of all waves (`x_offset_words`) of the word starts that
// `x_record_uncapped_runs` left uncounted (`uncounted`: a run slot of `word_starts` and its first
// start not counted).
fn x_uncounted_words(
    words: &XWords<'_>,
    word_size: usize,
    query: &[u8],
    word_starts: &[Vec<XWordStart>],
    uncounted: &[(usize, usize)],
) -> usize {
    let mut scratch = XWordsScratch::default();
    uncounted
        .iter()
        .flat_map(|&(slot, first)| &word_starts[slot][first..])
        .map(|start| {
            let off = start.offset as usize;
            x_offset_words(words, start, &query[off..off + word_size], &mut scratch)
        })
        .sum()
}

// No NCBI counterpart: gives the items of an ordered `XBlockCarry` their slots, strictly
// preserving monotonic offset order across `0..total_slots`: each carried run one slot, each
// un-enumerated item its slotted runs. Returns the carried records, the slot of each of their runs
// (per record, in the record's order), the slotted un-enumerated runs and the number of slots;
// `XRefused` where the allocator refuses the room of an item's runs (`x_offset_parts`).
#[allow(clippy::type_complexity)]
fn x_merge_carry_and_runs<const BLOCK: usize>(
    word_size: usize,
    carry: XBlockCarry<BLOCK>,
    pieces: usize,
) -> Result<
    (
        Vec<XCarriedRecord<BLOCK>>,
        Vec<Vec<usize>>,
        Vec<(usize, Vec<(i32, i32)>)>,
        usize,
    ),
    XRefused,
> {
    let total_rem_offsets: usize = carry
        .items
        .iter()
        .map(|item| match item {
            XCarryItem::Recorded { .. } => 0,
            XCarryItem::Segments(segs) => segs
                .iter()
                .map(|&(l, r)| (r - l - word_size as i32 + 2).max(0) as usize)
                .sum(),
        })
        .sum();
    let mut run_slots: Vec<Vec<usize>> = carry
        .records
        .iter()
        .map(|record| vec![usize::MAX; record.runs.len()])
        .collect();
    let mut slotted_runs = Vec::new();
    let mut slot = 0usize;
    for item in carry.items {
        match item {
            XCarryItem::Recorded { record, run } => {
                run_slots[record][run] = slot;
                slot += 1;
            }
            XCarryItem::Segments(segs) => {
                if segs.is_empty() {
                    continue;
                }
                let sub_runs: Vec<Vec<(i32, i32)>> = if pieces <= 1 {
                    vec![segs]
                } else {
                    let seg_offsets: usize = segs
                        .iter()
                        .map(|&(l, r)| (r - l - word_size as i32 + 2).max(0) as usize)
                        .sum();
                    let sub_pieces = if total_rem_offsets == 0 {
                        1
                    } else {
                        ((pieces * seg_offsets).div_ceil(total_rem_offsets)).max(1)
                    };
                    x_offset_parts(word_size, &segs, sub_pieces)?
                        .into_iter()
                        .filter(|run| !run.is_empty())
                        .collect()
                };
                for run in sub_runs {
                    slotted_runs.push((slot, run));
                    slot += 1;
                }
            }
        }
    }
    debug_assert!(
        run_slots.iter().flatten().all(|&slot| slot != usize::MAX),
        "every carried run is an item"
    );
    Ok((carry.records, run_slots, slotted_runs, slot))
}

// No NCBI counterpart: per-run metadata recorded during a Case B capped batch so that on overflow
// each run is carried as a range of its worker's record (`XCarriedRun`) without re-enumeration.
struct XCutRun {
    part: usize,
    targets_start: usize,
    offsets_start: usize,
    starts_start: usize,
    unenumerated: Vec<(i32, i32)>,
    cursors: Option<Vec<u32>>,
}

struct XCutWorker<const BLOCK: usize> {
    record: XWorkerRecord<BLOCK>,
    word_starts: Vec<XWordStart>,
    runs: Vec<XCutRun>,
}

// No NCBI counterpart: a capped batch's worker. Its record is its own (a kept first block, else a
// new one), never one holding earlier batches' runs, so that the record holds only this batch's
// runs and an overflowing batch is carried as whole records (`x_record_capped_batch`).
struct XCutCollector<'a, const BLOCK: usize> {
    worker: Option<XCutWorker<BLOCK>>,
    out: &'a Mutex<Vec<XCutWorker<BLOCK>>>,
    seg_pool: &'a Mutex<Vec<XFirst>>,
}

impl<'a, const BLOCK: usize> XCutCollector<'a, BLOCK> {
    fn new(
        out: &'a Mutex<Vec<XCutWorker<BLOCK>>>,
        seg_pool: &'a Mutex<Vec<XFirst>>,
        first_cap: usize,
    ) -> Self {
        Self {
            worker: Some(XCutWorker {
                record: x_new_worker_record(seg_pool, first_cap),
                word_starts: Vec::new(),
                runs: Vec::new(),
            }),
            out,
            seg_pool,
        }
    }

    fn worker_mut(&mut self) -> &mut XCutWorker<BLOCK> {
        self.worker.as_mut().expect("worker present until drop")
    }
}

// No NCBI counterpart: a worker's first block goes back to `seg_pool` when it claimed no run.
fn x_keep_first<const BLOCK: usize>(targets: XRecord<BLOCK>, seg_pool: &mut Vec<XFirst>) {
    let first = targets.into_first();
    if first.0.capacity() != 0 {
        seg_pool.push(first);
    }
}

impl<const BLOCK: usize> Drop for XCutCollector<'_, BLOCK> {
    fn drop(&mut self) {
        if std::thread::panicking() {
            return;
        }
        if let Some(worker) = self.worker.take() {
            if !worker.runs.is_empty() {
                x_lock(self.out).push(worker);
            } else {
                x_keep_first(worker.record.targets, &mut x_lock(self.seg_pool));
            }
        }
    }
}

// No NCBI counterpart: outcome of recording a Case B capped batch (`block_appends > k_most`).
enum XCappedBatch<const BLOCK: usize> {
    Fits {
        word_starts: Vec<Vec<XWordStart>>,
        /// The batch's records (wave 0's appends where the build has waves).
        appends: usize,
        /// The batch's words, all waves' (`x_offset_words`).
        words: usize,
    },
    Overflow(XBlockCarry<BLOCK>),
    /// The allocator refused a worker's record, or its offsets' or word starts' room (item
    /// X-wasmcell of line RG-X): the build ends out of memory (`XFlatStop::OutOfMemory`).
    Refused,
}

// No NCBI counterpart: a test's number of collectors that claim a capped batch's parts in turn on
// the calling thread (0: the pool claims them), so that a test can give the records of a carry
// interleaved runs, which one thread claiming every part in order never does.
#[cfg(test)]
thread_local! {
    static X_CUT_TURNS: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
}

#[cfg(test)]
fn x_cut_turns() -> usize {
    X_CUT_TURNS.with(std::cell::Cell::get)
}

#[cfg(not(test))]
#[inline]
fn x_cut_turns() -> usize {
    0
}

// No NCBI counterpart: records one batch under exact word budget `room` (Case B: `block_words >
// k_most`) directly into the block's reused `worker_pool`, stopping as soon as its words (its
// records, or with waves its offsets' words of all waves, `x_offset_words`) pass `room` or
// `max_appends - block_appends`. The words are at least the records, so a batch that fits the
// second also fits the record cap; one whose words pass it closes the block before it (a cut
// within dev's bound). Each worker records into a record of its own (`XCutCollector`): on fit,
// the records with their runs join `worker_pool`; on overflow, they are carried whole into
// `XBlockCarry` (each run a range of its record), so no recorded entry is copied or moved.
#[allow(clippy::too_many_arguments)]
fn x_record_capped_batch<const BLOCK: usize, const WAVED: bool>(
    words: &XWords<'_>,
    word_size: usize,
    query: &[u8],
    batch_cuts: &[Vec<(i32, i32)>],
    wave_letters: &std::ops::Range<u32>,
    wave_buckets: usize,
    slot_base: usize,
    block_appends: usize,
    room: usize,
    max_appends: usize,
    parts: usize,
    passes: XBucketPasses<'_>,
    worker_pool: &Mutex<Vec<XWorkerRecord<BLOCK>>>,
    seg_pool: &Mutex<Vec<XFirst>>,
    dead: Option<&XDeadHits>,
) -> XCappedBatch<BLOCK> {
    let run_count = batch_cuts.len();
    let budget = room.min(max_appends.saturating_sub(block_appends));
    let cut_chunk = if parts > 1 {
        (budget / (parts * 4)).clamp(4096, 1 << 16)
    } else {
        1
    };
    let batch_appended = AtomicUsize::new(0);
    // The batch's words: its records, or with waves its offsets' words of all waves
    // (`x_offset_words`).
    let batch_words = AtomicUsize::new(0);
    let stopped = AtomicBool::new(false);
    let claimed: Vec<AtomicBool> = (0..run_count).map(|_| AtomicBool::new(false)).collect();
    let workers_out: Mutex<Vec<XCutWorker<BLOCK>>> = Mutex::new(Vec::new());
    let first_cap = x_mapped_record_entries();

    let init = || XCutCollector::<BLOCK>::new(&workers_out, seg_pool, first_cap);
    let claim = |collector: &mut XCutCollector<'_, BLOCK>, part: usize| {
        // An empty part (a batch whose segments are all shorter than a word) still records its
        // zero-length run, so that every slot `slot_base..slot_base + run_count` has a run.
        if stopped.load(Ordering::Relaxed) {
            return;
        }
        claimed[part].store(true, Ordering::Relaxed);
        let worker = collector.worker_mut();
        let mark = worker.record.targets.mark();
        let targets_start = worker.record.targets.len();
        let offsets_start = worker.record.per_offset.len();
        let starts_start = worker.word_starts.len();
        let mut run_appends = 0usize;
        let mut reported = 0usize;
        let mut stop_at: Option<(usize, i32)> = None;
        let mut scratch = XWordsScratch::default();

        for (seg_idx, &segment) in batch_cuts[part].iter().enumerate() {
            let complete = x_for_each_offset(word_size, query, &[segment], |offset, word| {
                // One check per offset of the allocator's refusal, before its appends, as
                // `XRunAppendState::record_offset`'s: a record refused its room (when made, or at
                // an earlier offset, whose appends it wrote over its own entries) makes no more;
                // the run stops, the others at their next report, and the batch is `Refused`.
                if worker.record.targets.refused {
                    return false;
                }
                let before = worker.record.targets.len();
                let mut counted = 0;
                if WAVED {
                    let Some(start) = words.word_start(word, offset) else {
                        return true;
                    };
                    if !x_try_push(&mut worker.word_starts, start) {
                        worker.record.targets.refused = true;
                        return false;
                    }
                    words.for_each_word_from(
                        &start,
                        word,
                        wave_letters,
                        &mut worker.record.targets,
                    );
                    counted = x_offset_words(words, &start, word, &mut scratch);
                } else {
                    x_block_word(words, word, &mut worker.record.targets);
                }
                let appends = worker.record.targets.len() - before;
                worker.record.targets.pay(dead);
                if appends != 0
                    && !x_try_push(&mut worker.record.per_offset, (offset, appends as u32))
                {
                    worker.record.targets.refused = true;
                }
                run_appends += if WAVED { counted } else { appends };
                if run_appends > budget {
                    stop_at = Some((seg_idx, offset));
                    return false;
                }
                if parts > 1 && run_appends - reported >= cut_chunk {
                    let more = run_appends - std::mem::replace(&mut reported, run_appends);
                    if batch_appended.fetch_add(more, Ordering::Relaxed) + more > budget
                        || stopped.load(Ordering::Relaxed)
                    {
                        stop_at = Some((seg_idx, offset));
                        return false;
                    }
                }
                true
            });
            if !complete {
                break;
            }
        }

        // A refusal (at the run's last offset too) stops every part (`XCappedBatch::Refused`).
        if worker.record.targets.refused {
            stopped.store(true, Ordering::Relaxed);
        }
        let mut unenumerated = Vec::new();
        if let Some((seg_idx, last_offset)) = stop_at {
            stopped.store(true, Ordering::Relaxed);
            let (_, seg_right) = batch_cuts[part][seg_idx];
            let next_off = last_offset + 1;
            if i64::from(next_off) + word_size as i64 - 1 <= i64::from(seg_right) {
                unenumerated.push((next_off, seg_right));
            }
            unenumerated.extend_from_slice(&batch_cuts[part][seg_idx + 1..]);
        } else if parts > 1 && run_appends > reported {
            let more = run_appends - reported;
            if batch_appended.fetch_add(more, Ordering::Relaxed) + more > budget {
                stopped.store(true, Ordering::Relaxed);
            }
        }
        batch_words.fetch_add(run_appends, Ordering::Relaxed);

        let cursors = if !stopped.load(Ordering::Relaxed) {
            Some(x_bucket_starts(
                worker.record.targets.blocks_from(mark),
                wave_buckets,
            ))
        } else {
            None
        };
        worker.runs.push(XCutRun {
            part,
            targets_start,
            offsets_start,
            starts_start,
            unenumerated,
            cursors,
        });
    };
    let turns = x_cut_turns();
    if turns > 1 {
        // A test's interleaved claims (`x_cut_turns`): the collectors take the parts in turn here.
        let _ = passes.run(0, false, || (), |(), _| ());
        let mut collectors: Vec<_> = (0..turns).map(|_| init()).collect();
        for part in 0..run_count {
            claim(&mut collectors[part % turns], part);
        }
    } else {
        let _ = passes.run(run_count, false, init, claim);
    }

    let cut_workers = x_into_inner(workers_out);
    if cut_workers.iter().any(|w| w.record.targets.refused) {
        return XCappedBatch::Refused;
    }
    let batch_total: usize = cut_workers.iter().map(|w| w.record.targets.len()).sum();
    let words_total = batch_words.into_inner();
    let fits = !stopped.load(Ordering::Relaxed) && words_total <= budget;
    if fits {
        let mut run_word_starts = if WAVED {
            vec![Vec::new(); run_count]
        } else {
            Vec::new()
        };
        let mut pool = x_lock(worker_pool);
        for mut w in cut_workers {
            let mut claimed_runs = Vec::with_capacity(w.runs.len());
            let mut next_offsets_end = w.record.per_offset.len();
            let mut next_starts_end = w.word_starts.len();
            for run in w.runs.into_iter().rev() {
                let offsets_end = next_offsets_end;
                next_offsets_end = run.offsets_start;
                if WAVED {
                    // The run's starts move out of the worker's (the first run's take them all);
                    // where the allocator refuses their room, the batch is `Refused`.
                    let starts = if run.starts_start == 0 {
                        std::mem::take(&mut w.word_starts)
                    } else {
                        let mut tail = Vec::new();
                        let len = w.word_starts.len() - run.starts_start;
                        if x_try_reserve_exact(&mut tail, len).is_err() {
                            return XCappedBatch::Refused;
                        }
                        tail.extend(w.word_starts.drain(run.starts_start..));
                        tail
                    };
                    debug_assert_eq!(run.starts_start + starts.len(), next_starts_end);
                    next_starts_end = run.starts_start;
                    run_word_starts[run.part] = starts;
                }
                let cursors = run.cursors.expect("completed run has cursors");
                claimed_runs.push(XClaimedRun {
                    part: slot_base + run.part,
                    offsets_start: run.offsets_start,
                    offsets_end,
                    cursors,
                });
            }
            claimed_runs.reverse();
            debug_assert!(
                w.record.runs.is_empty(),
                "a capped batch's record is its own"
            );
            w.record.runs = claimed_runs;
            pool.push(w.record);
        }
        return XCappedBatch::Fits {
            word_starts: run_word_starts,
            appends: batch_total,
            words: words_total,
        };
    }

    // Overflow: each worker's record is carried whole, its runs as ranges of it (in the record's
    // order); a run with no offset (no append and no word start) is not carried.
    let mut unenumerated: Vec<Vec<(i32, i32)>> = vec![Vec::new(); run_count];
    for (part, was_claimed) in claimed.iter().enumerate() {
        if !was_claimed.load(Ordering::Relaxed) {
            unenumerated[part].extend_from_slice(&batch_cuts[part]);
        }
    }
    let mut carried_at: Vec<Option<(usize, usize)>> = vec![None; run_count];
    let mut records: Vec<XCarriedRecord<BLOCK>> = Vec::new();
    let mut segs = x_lock(seg_pool);
    for w in cut_workers {
        debug_assert!(
            w.record.runs.is_empty() && !w.record.stop,
            "a capped batch's record is its own"
        );
        let ends: Vec<(usize, usize, usize)> = w
            .runs
            .iter()
            .skip(1)
            .map(|next| (next.targets_start, next.offsets_start, next.starts_start))
            .chain(std::iter::once((
                w.record.targets.len(),
                w.record.per_offset.len(),
                w.word_starts.len(),
            )))
            .collect();
        let mut runs = Vec::new();
        for (run, (targets_end, offsets_end, starts_end)) in w.runs.into_iter().zip(ends) {
            unenumerated[run.part].extend(run.unenumerated);
            if offsets_end > run.offsets_start || starts_end > run.starts_start {
                carried_at[run.part] = Some((records.len(), runs.len()));
                runs.push(XCarriedRun {
                    targets: run.targets_start..targets_end,
                    offsets: run.offsets_start..offsets_end,
                    starts: run.starts_start..starts_end,
                });
            } else {
                debug_assert_eq!(targets_end, run.targets_start, "appends without offsets");
            }
        }
        if runs.is_empty() {
            x_keep_first(w.record.targets, &mut segs);
        } else {
            #[cfg(test)]
            X_CARRY_SPANS.with(|spans| spans.borrow_mut().0.push(x_spans(&w.record.targets)));
            records.push(XCarriedRecord {
                targets: w.record.targets,
                per_offset: w.record.per_offset,
                word_starts: w.word_starts,
                runs,
            });
        }
    }
    drop(segs);
    let mut items: Vec<XCarryItem> = Vec::new();
    for (at, segs) in carried_at.into_iter().zip(unenumerated) {
        if let Some((record, run)) = at {
            items.push(XCarryItem::Recorded { record, run });
        }
        if !segs.is_empty() {
            if let Some(XCarryItem::Segments(prev)) = items.last_mut() {
                prev.extend(segs);
            } else {
                items.push(XCarryItem::Segments(segs));
            }
        }
    }
    XCappedBatch::Overflow(XBlockCarry { records, items })
}

// No NCBI counterpart: Pass-1 batch loop shared by single-wave and multi-wave block builds.
// Records Wave 0 (or the sole wave) batch by batch until the window finishes or a batch's words
// (all waves': its records, or with waves its offsets' words of all waves) exceed its room
// `k_most + max_batch_words - block_words`.
struct XWave0BlockResult<const BLOCK: usize> {
    workers: Vec<XWorkerRecord<BLOCK>>,
    word_starts: Vec<Vec<XWordStart>>,
    run_count: usize,
    total_appends: usize,
    /// Per accepted batch, the end of its run slots and its records (Wave 0's appends), from which
    /// `x_finish_block_waves` takes each batch's words of all waves.
    batch_runs: Vec<(usize, usize)>,
    accepted_batches: usize,
    max_batch_words: usize,
    /// The batch whose count stopped once the cut was settled (`x_record_uncapped_runs`; at most
    /// one per block, since every batch after it is Case B): its starts not counted (run slot,
    /// first start) and its words counted (`settled_words`), from which `x_finish_block_waves`
    /// takes its words of all waves where the later waves pass `max_appends`.
    uncounted: Vec<(usize, usize)>,
    settled_words: usize,
    carry: Option<XBlockCarry<BLOCK>>,
    /// Why Pass 1 ended without a block (`None`: it closed one): its appends passed `max_appends`
    /// (`TooLarge`), or the allocator refused a worker's record or a run's room (`OutOfMemory`,
    /// item X-wasmcell of line RG-X).
    stop: Option<XFlatStop>,
    unused_segments: Vec<XFirst>,
}

impl<const BLOCK: usize> XWave0BlockResult<BLOCK> {
    // No NCBI counterpart: the block Pass 1 stopped (`stop`), with what the stop reports.
    fn stopped(
        stop: XFlatStop,
        total_appends: usize,
        accepted_batches: usize,
        max_batch_words: usize,
    ) -> Self {
        Self {
            workers: Vec::new(),
            word_starts: Vec::new(),
            run_count: 0,
            total_appends,
            batch_runs: Vec::new(),
            accepted_batches,
            max_batch_words,
            uncounted: Vec::new(),
            settled_words: 0,
            carry: None,
            stop: Some(stop),
            unused_segments: Vec::new(),
        }
    }
}

// No NCBI counterpart: a LOSAT_X_STATS line; it changes no value NCBI computes.
/// With `LOSAT_X_STATS`, the `[X_STATS] BPCLUTBLOCK` line of a block that Pass 1 closed: its Case B
/// batches that fit (`capped_fits`, m; each records into worker records of its own, so the block
/// makes at most `parts x (1 + m)` worker records besides those it carries out), the worker records
/// carried in from the block before (`carried_in`), the worker records its partition reads
/// (`records`, the carried-in ones included; so the block made `records - carried_in + carried`),
/// their entries (`entries`, the largest record's `max_entries`) and the records it carries to the
/// next block (`carried`).
fn x_block_stats<const BLOCK: usize>(
    capped_fits: usize,
    carried_in: usize,
    workers: &[XWorkerRecord<BLOCK>],
    carried: usize,
) {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    if *ON.get_or_init(|| std::env::var_os("LOSAT_X_STATS").is_some()) {
        let entries: usize = workers.iter().map(|w| w.targets.len()).sum();
        let max_entries = workers.iter().map(|w| w.targets.len()).max().unwrap_or(0);
        // The partition's items (line RG-X 85): its runs and the largest run's entries.
        let run_entries = |w: &XWorkerRecord<BLOCK>| {
            w.runs
                .iter()
                .map(|run| {
                    w.per_offset[run.offsets_start..run.offsets_end]
                        .iter()
                        .map(|&(_, appends)| appends as usize)
                        .sum::<usize>()
                })
                .collect::<Vec<_>>()
        };
        let runs: usize = workers.iter().map(|w| w.runs.len()).sum();
        let max_run = workers.iter().flat_map(run_entries).max().unwrap_or(0);
        crate::report::ostream::diag_line!(
            "[X_STATS] BPCLUTBLOCK capped_fits={capped_fits} carried_in={carried_in} records={} \
             entries={entries} max_entries={max_entries} carried={carried} runs={runs} \
             max_run={max_run}",
            workers.len()
        );
    }
}

// No NCBI counterpart: scheduling only. What Pass 1's passes (`x_pass1_close_block`, in its gang)
// hand on to the close of a block that they did not stop.
struct XPass1Closed<const BLOCK: usize> {
    block_appends: usize,
    total_runs: usize,
    batch_runs: Vec<(usize, usize)>,
    accepted_batches: usize,
    max_batch_words: usize,
    uncounted: Vec<(usize, usize)>,
    settled_words: usize,
    carry_out: Option<XBlockCarry<BLOCK>>,
    capped_fits: usize,
}

#[allow(clippy::too_many_arguments)]
fn x_pass1_close_block<const BLOCK: usize, const CHUNK: usize, const WAVED: bool>(
    words: &XWords<'_>,
    word_size: usize,
    query: &[u8],
    batch_locs: &[Vec<(i32, i32)>],
    wave_letters: &std::ops::Range<u32>,
    wave_buckets: usize,
    k_most: usize,
    prev_max_batch_words: usize,
    carry_in: Option<XBlockCarry<BLOCK>>,
    max_appends: usize,
    parts: usize,
    mut extra: Option<&dyn XExtraTasks>,
    segments: Option<&XSegmentPool>,
) -> XWave0BlockResult<BLOCK> {
    // A batch's words decide only whether a later batch of the window fits: batch 0 and a Case A
    // batch are accepted whatever their words, an empty batch with none, and `x_finish_block_waves`
    // takes the largest batch from the finished waves. So with waves batch 0 and Case A count all
    // waves' words only before the window's last non-empty batch (in a window of one batch,
    // never); Case B counts them in any batch, since its words decide whether it fits. Where the
    // later waves pass `max_appends` in `x_finish_block_waves` (`TooLarge`: the reference
    // builder's table) finish counts that last batch's words itself, so the largest batch is that
    // of all waves there too. Where wave 0 alone passes it (`too_large` below) a batch stops
    // part-way, as before.
    //
    // And batch 0 and Case A count only until the cut is settled (`settle`,
    // `x_record_uncapped_runs`). Let M = max_batch_words and B = block_words before the batch (batch
    // 0: B = 0, its carried words counted first), w its words, s = max(M, k_most + 1 - B). If
    // w < s the count never stops (w exact). Else it stops at some w' with s <= w' <= w: B + w' >
    // k_most, so every later batch is Case B, as with w; its room k_most + max(M, w') - (B + w') - S
    // = k_most - B - S (S = later accepted batches) is the room with w, since max(M, w) = w and
    // max(M, w') = w'; an accepted Case-B batch has at most that room < s <= w' words, so the
    // running largest batch is w' here and w with the full count. The success path takes every
    // accepted batch's words from the finished waves (`x_finish_block_waves`), which restores w;
    // the two TooLarge paths count the rest (`x_uncounted_words`: batch 0's below, `uncounted` in
    // finish; Case A's `overflow_max` follows no batch that stopped). Which part stopped where
    // changes only w', never a decision: the cut is the same at every thread count.
    let decides = batch_locs
        .iter()
        .rposition(|locs| !locs.is_empty())
        .unwrap_or(0);
    let counts = |batch: usize| WAVED && batch < decides;
    let first_cap = x_mapped_record_entries();
    let run_pieces = x_batch_run_pieces(parts);
    let seg_pool: Mutex<Vec<XFirst>> =
        Mutex::new(segments.map(XSegmentPool::take_all).unwrap_or_default());
    let worker_pool: Mutex<Vec<XWorkerRecord<BLOCK>>> = Mutex::new(Vec::new());
    let mut extra_workers: Vec<XWorkerRecord<BLOCK>> = Vec::new();
    let mut all_word_starts: Vec<Vec<XWordStart>> = Vec::new();

    // One gang (`XGang`) around all of Pass 1 (line RG item X 3a, hs 16 t): its helpers serve each
    // of its passes, batch 0's (with the contexts' Karlin blocks) and every later batch's, as dev's
    // one appends pass kept its helpers through the search beside it; a thread that takes a seat
    // inside a job of that search is held, once that job can go on, for the wait for one pass and
    // that pass at most (`XGang::serve`; line RG item X 3a-nits). It closes before the records are
    // paid.
    let closed = XBucketPasses::with_gang(parts, |passes| {
        // Batch 0 (always accepted into this block).
        let b0_pieces = if parts > 1 { x_bucket_pieces(parts) } else { 1 };
        let b0_settle = prev_max_batch_words.max(k_most.saturating_add(1));
        // The allocator refused the room of a carried run's word starts (item X-wasmcell of line
        // RG-X): the block ends out of memory once batch 0 is recorded.
        let mut carried_refused = false;
        let (b0_appends, b0_words, b0_runs, b0_stopped, b0_uncounted) = if let Some(carry) =
            carry_in
        {
            let Ok((records, run_slots, slotted_runs, total_slots)) =
                x_merge_carry_and_runs(word_size, carry, b0_pieces)
            else {
                // The allocator refused the room of an un-enumerated item's runs: out of memory.
                return Err(XWave0BlockResult::stopped(
                    XFlatStop::OutOfMemory,
                    0,
                    1,
                    prev_max_batch_words,
                ));
            };
            if WAVED {
                all_word_starts.resize_with(total_slots, Vec::new);
            }
            // Each carried run's cursors over its range of its record (`XRecord::blocks_range`).
            let flat: Vec<(usize, usize)> = records
                .iter()
                .enumerate()
                .flat_map(|(r, record)| (0..record.runs.len()).map(move |j| (r, j)))
                .collect();
            let cursors_of = |i: usize| {
                let (r, j) = flat[i];
                let range = &records[r].runs[j].targets;
                x_bucket_starts(
                    records[r].targets.blocks_range(range.start, range.end),
                    wave_buckets,
                )
            };
            let mut run_cursors: Vec<Vec<u32>> = if flat.len() > 1 && parts > 1 {
                passes.run(flat.len(), false, || (), |(), i| cursors_of(i))
            } else {
                (0..flat.len()).map(cursors_of).collect()
            };
            run_cursors.reverse();
            // The carried words: every carried entry, or where batch 0 counts, the words of all
            // waves of each carried record's starts (one count over the carried starts; its runs
            // tile it).
            let carried_appends: usize = records.iter().map(|record| record.targets.len()).sum();
            let carried_words = if counts(0) {
                let mut scratch = XWordsScratch::default();
                records
                    .iter()
                    .flat_map(|record| &record.word_starts)
                    .map(|start| {
                        let off = start.offset as usize;
                        x_offset_words(words, start, &query[off..off + word_size], &mut scratch)
                    })
                    .sum()
            } else {
                carried_appends
            };
            for (record, slots) in records.into_iter().zip(run_slots) {
                debug_assert_eq!(
                    (
                        record.runs.first().map_or(0, |run| run.targets.start),
                        record.runs.last().map_or(0, |run| run.targets.end),
                        record.runs.last().map_or(0, |run| run.starts.end),
                    ),
                    (0, record.targets.len(), record.word_starts.len()),
                    "a carried record's runs tile its entries and starts"
                );
                let mut claimed = Vec::with_capacity(record.runs.len());
                for (run, slot) in record.runs.iter().zip(slots) {
                    let cursors = run_cursors.pop().expect("one cursor list per carried run");
                    let starts = &record.word_starts[run.starts.clone()];
                    if WAVED {
                        let mut copied = Vec::new();
                        if x_try_reserve_exact(&mut copied, starts.len()).is_ok() {
                            copied.extend_from_slice(starts);
                        } else {
                            carried_refused = true;
                        }
                        all_word_starts[slot] = copied;
                    }
                    claimed.push(XClaimedRun {
                        part: slot,
                        offsets_start: run.offsets.start,
                        offsets_end: run.offsets.end,
                        cursors,
                    });
                }
                #[cfg(test)]
                X_CARRY_SPANS.with(|spans| spans.borrow_mut().1.push(x_spans(&record.targets)));
                extra_workers.push(XWorkerRecord {
                    targets: record.targets,
                    per_offset: record.per_offset,
                    runs: claimed,
                    stop: false,
                });
            }
            let new_slots: Vec<usize> = slotted_runs.iter().map(|&(slot, _)| slot).collect();
            let new_runs: Vec<Vec<(i32, i32)>> =
                slotted_runs.into_iter().map(|(_, segs)| segs).collect();
            let recorded = x_record_uncapped_runs::<BLOCK, CHUNK, WAVED>(
                words,
                word_size,
                query,
                &new_runs,
                &new_slots,
                wave_letters,
                counts(0),
                // 0 where the carried words settle the cut alone.
                b0_settle.saturating_sub(carried_words),
                wave_buckets,
                carried_appends,
                max_appends,
                parts,
                passes.with_extra(extra.take()),
                first_cap,
                &worker_pool,
                &seg_pool,
                segments.map(|pool| &pool.dead),
            );
            if WAVED {
                for (slot, starts) in new_slots.into_iter().zip(recorded.starts) {
                    all_word_starts[slot] = starts;
                }
            }
            (
                carried_appends + recorded.appends,
                carried_words + recorded.words,
                total_slots,
                recorded.stopped,
                recorded.uncounted,
            )
        } else if batch_locs[0].is_empty() {
            // Run any extra Karlin tasks on the pool even when batch 0 is split or all-masked.
            if let Some(extra_tasks) = extra.take() {
                let _ = passes
                    .with_extra(Some(extra_tasks))
                    .run(0, false, || (), |_, _| ());
            }
            (0, 0, 0, false, Vec::new())
        } else {
            let b0_cuts = if parts > 1 {
                let Ok(cuts) = x_offset_parts(word_size, &batch_locs[0], b0_pieces) else {
                    // The allocator refused the room of batch 0's runs: out of memory.
                    return Err(XWave0BlockResult::stopped(
                        XFlatStop::OutOfMemory,
                        0,
                        1,
                        prev_max_batch_words,
                    ));
                };
                cuts
            } else {
                vec![batch_locs[0].clone()]
            };
            let b0_slots: Vec<usize> = (0..b0_cuts.len()).collect();
            let recorded = x_record_uncapped_runs::<BLOCK, CHUNK, WAVED>(
                words,
                word_size,
                query,
                &b0_cuts,
                &b0_slots,
                wave_letters,
                counts(0),
                b0_settle,
                wave_buckets,
                0,
                max_appends,
                parts,
                passes.with_extra(extra.take()),
                first_cap,
                &worker_pool,
                &seg_pool,
                segments.map(|pool| &pool.dead),
            );
            if WAVED {
                all_word_starts = recorded.starts;
            }
            (
                recorded.appends,
                recorded.words,
                b0_cuts.len(),
                recorded.stopped,
                recorded.uncounted,
            )
        };

        if carried_refused || b0_stopped || b0_appends > max_appends {
            // A refused worker's record stops its run (`XRunAppendState::refuse`): out of memory.
            let stop = if carried_refused {
                XFlatStop::OutOfMemory
            } else {
                x_workers_stop(&x_lock(&worker_pool))
            };
            // The largest batch takes the words of all waves of every recorded start, those the
            // count left once the cut was settled too.
            let b0_words = b0_words
                + x_uncounted_words(words, word_size, query, &all_word_starts, &b0_uncounted);
            return Err(XWave0BlockResult::stopped(
                stop,
                b0_appends,
                1,
                prev_max_batch_words.max(b0_words),
            ));
        }

        let mut block_appends = b0_appends;
        let mut block_words = b0_words;
        let mut max_batch_words = prev_max_batch_words.max(b0_words);
        let (mut uncounted, mut settled_words) = (b0_uncounted, b0_words);
        let mut total_runs = b0_runs;
        let mut batch_runs = vec![(b0_runs, b0_appends)];
        let mut accepted_batches = 1usize;
        let mut carry_out: Option<XBlockCarry<BLOCK>> = None;
        let mut overflow_max = false;
        let mut refused = false;
        let mut capped_fits = 0usize;

        if batch_locs.len() > 1 {
            for (batch, locs) in batch_locs.iter().enumerate().skip(1) {
                if locs.is_empty() {
                    accepted_batches += 1;
                    batch_runs.push((total_runs, 0));
                    continue;
                }
                let cuts = if parts > 1 {
                    let Ok(cuts) = x_offset_parts(word_size, locs, run_pieces) else {
                        // The allocator refused the room of the batch's runs: out of memory.
                        refused = true;
                        break;
                    };
                    cuts
                } else {
                    vec![locs.clone()]
                };
                if block_words <= k_most {
                    // Case A: prior words stay within `k_most`, so this batch fits regardless of
                    // size.
                    let slots: Vec<usize> = (total_runs..total_runs + cuts.len()).collect();
                    let recorded = x_record_uncapped_runs::<BLOCK, CHUNK, WAVED>(
                        words,
                        word_size,
                        query,
                        &cuts,
                        &slots,
                        wave_letters,
                        counts(batch),
                        max_batch_words.max(k_most + 1 - block_words),
                        wave_buckets,
                        block_appends,
                        max_appends,
                        parts,
                        passes,
                        first_cap,
                        &worker_pool,
                        &seg_pool,
                        segments.map(|pool| &pool.dead),
                    );
                    if recorded.stopped || block_appends + recorded.appends > max_appends {
                        block_appends += recorded.appends;
                        overflow_max = true;
                        break;
                    }
                    if WAVED {
                        all_word_starts.extend(recorded.starts);
                    }
                    if !recorded.uncounted.is_empty() {
                        debug_assert!(uncounted.is_empty(), "one batch of a block stops its count");
                        uncounted = recorded.uncounted;
                        settled_words = recorded.words;
                    }
                    block_appends += recorded.appends;
                    block_words += recorded.words;
                    max_batch_words = max_batch_words.max(recorded.words);
                    total_runs += cuts.len();
                    batch_runs.push((total_runs, recorded.appends));
                    accepted_batches += 1;
                } else {
                    // Case B: prior words exceed `k_most`; this batch fits only within remaining
                    // `room`.
                    let room = k_most
                        .saturating_add(max_batch_words)
                        .saturating_sub(block_words);
                    match x_record_capped_batch::<BLOCK, WAVED>(
                        words,
                        word_size,
                        query,
                        &cuts,
                        wave_letters,
                        wave_buckets,
                        total_runs,
                        block_appends,
                        room,
                        max_appends,
                        parts,
                        passes,
                        &worker_pool,
                        &seg_pool,
                        segments.map(|pool| &pool.dead),
                    ) {
                        XCappedBatch::Fits {
                            word_starts,
                            appends,
                            words: batch_words,
                        } => {
                            capped_fits += 1;
                            if WAVED {
                                all_word_starts.extend(word_starts);
                            }
                            block_appends += appends;
                            block_words += batch_words;
                            total_runs += cuts.len();
                            batch_runs.push((total_runs, appends));
                            accepted_batches += 1;
                        }
                        XCappedBatch::Overflow(carry) => {
                            carry_out = Some(carry);
                            break;
                        }
                        XCappedBatch::Refused => {
                            refused = true;
                            break;
                        }
                    }
                }
            }
        }

        if overflow_max || refused {
            // A refused worker's record (a Case A batch's, `XRunAppendState::refuse`, or a Case B
            // batch's, `XCappedBatch::Refused`) or a refused room of a batch's runs
            // (`x_offset_parts`): out of memory, before `TooLarge`.
            let stop = if refused {
                XFlatStop::OutOfMemory
            } else {
                x_workers_stop(&x_lock(&worker_pool))
            };
            // A Case A batch follows no batch whose count stopped (that one leaves `block_words`
            // above `k_most`), so every accepted batch's words were counted in full (a refusal ends
            // the build: its words decide nothing).
            debug_assert!(
                refused || uncounted.is_empty(),
                "Case A after a settled count"
            );
            return Err(XWave0BlockResult::stopped(
                stop,
                block_appends,
                accepted_batches,
                max_batch_words,
            ));
        }

        Ok(XPass1Closed {
            block_appends,
            total_runs,
            batch_runs,
            accepted_batches,
            max_batch_words,
            uncounted,
            settled_words,
            carry_out,
            capped_fits,
        })
    });
    let XPass1Closed {
        block_appends,
        total_runs,
        batch_runs,
        accepted_batches,
        max_batch_words,
        uncounted,
        settled_words,
        carry_out,
        capped_fits,
    } = match closed {
        Ok(closed) => closed,
        Err(stopped) => return stopped,
    };

    let mut workers = x_into_inner(worker_pool);
    let carried_in = extra_workers.len();
    workers.extend(extra_workers);
    x_block_stats(
        capped_fits,
        carried_in,
        &workers,
        carry_out.as_ref().map_or(0, |carry| carry.records.len()),
    );
    // Each record pays for the fresh pages it wrote since its last payment (`XRecord::pay`: fewer
    // than `X_PAY_ENTRIES` entries), while the hits are still lent (`XDeadHits`).
    for worker in &mut workers {
        worker.targets.pay_rest(segments.map(|pool| &pool.dead));
    }
    let unused_segments = x_into_inner(seg_pool);
    XWave0BlockResult {
        workers,
        word_starts: all_word_starts,
        run_count: total_runs,
        total_appends: block_appends,
        batch_runs,
        accepted_batches,
        max_batch_words,
        uncounted,
        settled_words,
        carry: carry_out,
        stop: None,
        unused_segments,
    }
}

// No NCBI counterpart: memory placement only (`XHitsDebt`); it changes no value NCBI computes.
/// Returns the pages of the kept record buffers that Pass 1 left untaken (`unused`: no record of
/// this block wrote them) before the partition, and credits their resident extents to its hits
/// `debt`: each page returned here is one the partition need not return from what it reads. Each
/// buffer is left with extent 0.
fn x_return_untaken(unused: &mut [XFirst], debt: Option<&XHitsDebt>) {
    for (segment, extent) in unused {
        let _ = XHitsDebt::claim(debt, *extent * std::mem::size_of::<u32>());
        let _ = x_release_pages(segment, 0, usize::MAX);
        *extent = 0;
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:1168-1175, :1182-1242
// Single-wave Pass 2 + Pass 3 finishing a completed `XWave0BlockResult`.
#[allow(clippy::too_many_arguments)]
fn x_finish_block_one_wave<S: CompressedScores, const BLOCK: usize>(
    header: &XHeader,
    res: XWave0BlockResult<BLOCK>,
    fill: XRecordFill<'_>,
    parts: usize,
    mut starts: Vec<u32>,
    mut hits: Vec<i32>,
    mut pv: Vec<u32>,
) -> (Option<XFlatBuild>, usize, usize, Option<XBlockCarry<BLOCK>>) {
    let backbone_size = header.backbone_size;
    let buckets = backbone_size.div_ceil(1 << X_BUCKET_SHIFT);
    if let Some(stop) = res.stop {
        x_buckets_give_back(fill.pooled, starts, hits, pv);
        return (
            Some(stop.x_built()),
            res.accepted_batches,
            res.max_batch_words,
            res.carry,
        );
    }

    let total = res.total_appends;
    let keep_segments = parts > 1 && fill.segments.is_some();
    let mut unused_segments = if keep_segments {
        res.unused_segments
    } else {
        drop(res.unused_segments);
        Vec::new()
    };
    x_return_untaken(&mut unused_segments, fill.hits_debt);

    let empty_record_pool: XRecordPool<BLOCK> = Mutex::new(Vec::new());
    let fill_pool: XFillScratchPool = Mutex::new(Vec::new());
    let keep_first_max = if parts == 1 || keep_segments {
        usize::MAX
    } else {
        0
    };
    // `hits` is empty with room for `total` (`x_room_on`): the partition writes each slot once.
    assert!(
        hits.is_empty() && hits.capacity() >= total,
        "one-wave hits: no room for the partition"
    );
    let (filled, firsts) = {
        // Phase 2 runs one-latch passes, not a gang (line RG item X 3a, hs 16 t). It runs beside
        // the search of the block before, whose jobs wait in rayon scopes (a subject run, a redo);
        // a thread waiting there may take a helper's task of this build. A gang then kept the
        // helpers of its first pass until it closed, so such a thread held the search's frames (its
        // POST) across every pass of Phase 2; a one-latch pass's helpers leave once its items run
        // out, so it is held one pass at most (a gang's helper now, once that job can go on, for
        // the wait for one pass and that pass at most: `XGang::serve`, which Pass 1 keeps,
        // `x_pass1_close_block`; line RG item X 3a-nits).
        let passes = XBucketPasses::latched(parts, None);
        let (bucket_starts, largest, firsts) = x_buckets_partition_wave::<BLOCK, false>(
            res.workers,
            res.run_count,
            buckets,
            XSlotsOut(hits.spare_capacity_mut().as_mut_ptr().cast::<i32>()),
            keep_first_max,
            parts,
            passes,
            &empty_record_pool,
            fill.hits_debt,
        );
        // The buckets' ranges tile `0..total` (prefix sums of the counted entries).
        debug_assert_eq!(bucket_starts[buckets] as usize, total);
        // SAFETY: the partition wrote every slot in `0..total` (one per recorded entry, at its
        // bucket's cursor), and `total <= hits.capacity()` (asserted above).
        unsafe { hits.set_len(total) };
        let stats = x_buckets_fill_wave::<true>(
            backbone_size,
            0,
            &bucket_starts,
            largest,
            &mut starts[..backbone_size],
            &mut hits[..],
            &mut pv[..],
            parts,
            passes,
            true,
            &firsts,
            &fill_pool,
            keep_segments,
        );
        (stats, firsts)
    };
    if keep_segments {
        let exact_cap = x_mapped_record_entries();
        unused_segments.extend(
            x_into_inner(fill_pool)
                .into_iter()
                .map(|(part, _, _)| part)
                .chain(x_into_inner(firsts))
                .filter(|(s, _)| s.capacity() == exact_cap),
        );
        if let Some(pool) = fill.segments {
            pool.keep_records(unused_segments);
        }
    } else {
        drop(firsts);
    }
    // The allocator refused a part's fill scratch (`x_buckets_fill_wave`): out of memory.
    let Ok((nonempty_count, longest_chain)) = filled else {
        x_buckets_give_back(fill.pooled, starts, hits, pv);
        return (
            Some(XFlatBuild::OutOfMemory),
            res.accepted_batches,
            res.max_batch_words,
            res.carry,
        );
    };
    starts[backbone_size] = total as u32;
    let mut pv_array_bts = PV_ARRAY_BTS;
    if (nonempty_count as f64) <= 0.01 * (backbone_size as f64) {
        pv_array_bts += ilog2(backbone_size / (8 * X_TARGET_PV_BYTES));
    }
    x_pv_at_shift(&mut pv, backbone_size, pv_array_bts);

    (
        Some(XFlatBuild::Table(XFlatCompressedLookup {
            word_length: header.word_length as i32,
            compressed_alphabet_size: header.alphabet as i32,
            reciprocal_alphabet_size: header.reciprocal_alphabet_size,
            longest_chain,
            pv,
            pv_array_bts: pv_array_bts as i32,
            scaled_compress_table_u8: build_scaled_compress_table_u8(&header.scaled_compress_table),
            starts,
            hits,
        })),
        res.accepted_batches,
        res.max_batch_words,
        res.carry,
    )
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:1168-1175, :1182-1242
// Single-wave in-build block closing (word size 5).
#[cfg(test)]
#[allow(clippy::too_many_arguments)]
fn x_buckets_block_one_wave<S: CompressedScores, const BLOCK: usize, const CHUNK: usize>(
    header: &XHeader,
    words: &XWords<'_>,
    word_size: usize,
    query: &[u8],
    batch_locs: &[Vec<(i32, i32)>],
    prev_max_batch_words: usize,
    carry_in: Option<XBlockCarry<BLOCK>>,
    fill: XRecordFill<'_>,
    parts: usize,
    k_most_override: Option<usize>,
    max_appends: usize,
    starts: Vec<u32>,
    kept_hits: Vec<i32>,
    kept_pv: Vec<u32>,
) -> (Option<XFlatBuild>, usize, usize, Option<XBlockCarry<BLOCK>>) {
    let backbone_size = header.backbone_size;
    let buckets = backbone_size.div_ceil(1 << X_BUCKET_SHIFT);
    let k_most = k_most_override.unwrap_or(COMPRESSED_HITS_PER_BACKBONE_CELL * (backbone_size - 1));
    let res = x_pass1_close_block::<BLOCK, CHUNK, false>(
        words,
        word_size,
        query,
        batch_locs,
        &(0..header.alphabet as u32),
        buckets,
        k_most,
        prev_max_batch_words,
        carry_in,
        max_appends,
        parts,
        fill.extra,
        fill.segments,
    );
    let pv = x_zeroed_on(kept_pv, (backbone_size >> PV_ARRAY_BTS) + 1);
    let hits_slack = fill.pooled || fill.spare.is_some();
    let hits = if res.stop.is_some() {
        Ok(kept_hits)
    } else {
        x_room_on(kept_hits, res.total_appends, hits_slack)
    };
    let (Ok(pv), Ok(hits)) = (pv, hits) else {
        return (
            Some(XFlatBuild::OutOfMemory),
            res.accepted_batches,
            res.max_batch_words,
            res.carry,
        );
    };
    x_finish_block_one_wave::<S, BLOCK>(header, res, fill, parts, starts, hits, pv)
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:1168-1175, :1182-1242
// Waved Pass 2 + Pass 3 + waves `1..waves` finishing a completed Wave-0 `XWave0BlockResult`.
#[allow(clippy::too_many_arguments)]
fn x_finish_block_waves<const BLOCK: usize, const CHUNK: usize>(
    header: &XHeader,
    words: &XWords<'_>,
    word_size: usize,
    query: &[u8],
    res: XWave0BlockResult<BLOCK>,
    fill: XRecordFill<'_>,
    parts: usize,
    max_appends: usize,
    wave_letters: usize,
    waves: usize,
    mut starts: Vec<u32>,
    kept_hits: Vec<i32>,
    kept_pv: Vec<u32>,
) -> (Option<XFlatBuild>, usize, usize, Option<XBlockCarry<BLOCK>>) {
    let backbone_size = header.backbone_size;
    let wave0 = x_bucket_wave(0, wave_letters, header);
    if let Some(stop) = res.stop {
        x_buckets_give_back(fill.pooled, starts, kept_hits, kept_pv);
        return (
            Some(stop.x_built()),
            res.accepted_batches,
            res.max_batch_words,
            res.carry,
        );
    }

    let wave0_total = res.total_appends;
    let run_count = res.run_count;
    let accepted_batches = res.accepted_batches;
    let batch_runs = res.batch_runs;
    let mut max_batch_words = res.max_batch_words;
    // The appends of waves `1..waves` per run slot: with `batch_runs`, each accepted batch's words
    // of all waves (Pass 1 counts them only where they decide whether a later batch fits,
    // `x_pass1_close_block`).
    let later_runs: Vec<AtomicUsize> = (0..run_count).map(|_| AtomicUsize::new(0)).collect();
    let carry_out = res.carry;
    let first_cap = x_mapped_record_entries();
    let record_pool: XRecordPool<BLOCK> = Mutex::new(
        res.unused_segments
            .into_iter()
            .map(|seg| (XRecord::from_first(seg), Vec::new()))
            .collect(),
    );
    let fill_pool: XFillScratchPool = Mutex::new(Vec::new());
    let empty_firsts: Mutex<Vec<XFirst>> = Mutex::new(Vec::new());
    let appended = AtomicUsize::new(wave0_total);
    let stopped = AtomicBool::new(false);

    let mut hits = if kept_hits.capacity() != 0 && kept_hits.capacity() >= wave0_total {
        if fill.spare.is_some() {
            X_LKPFLAT_RECYCLED_HITS.fetch_add(1, Ordering::Relaxed);
        }
        let mut reused = kept_hits;
        reused.clear();
        reused
    } else {
        drop(kept_hits);
        match x_try_with_capacity(wave0_total.max(x_mapped_entries::<i32>())) {
            Ok(hits) => hits,
            Err(XRefused) => {
                x_buckets_give_back(fill.pooled, starts, Vec::<i32>::new(), kept_pv);
                return (
                    Some(XFlatBuild::OutOfMemory),
                    accepted_batches,
                    max_batch_words,
                    carry_out,
                );
            }
        }
    };

    let mut word_starts = Some(res.word_starts);
    let mut first_wave = Some((wave0, res.workers, wave0_total));
    let mut hits_base = 0usize;
    let mut nonempty_count = 0usize;
    let mut longest_chain = 0i32;

    let mut run_waves = |passes: XBucketPasses<'_>| -> Result<(), XFlatStop> {
        for wave_index in 0..waves {
            let is_last = wave_index + 1 == waves;
            let (wave, workers, wave_total) = match first_wave.take() {
                Some(first) => first,
                None => {
                    let wave = x_bucket_wave(wave_index, wave_letters, header);
                    let prior = hits_base;
                    let workers_out: XWorkerOut<BLOCK> = Mutex::new(Vec::new());
                    let starts_ref = word_starts
                        .as_deref()
                        .expect("word_starts live until last wave");
                    let _ = passes.run(
                        run_count,
                        false,
                        || XWorkerCollector::new(&record_pool, &workers_out, first_cap, 0),
                        |collector, part| {
                            let before = collector.record_mut().targets.len();
                            let mut state = XRunAppendState::<BLOCK, CHUNK>::new(
                                collector.record_mut(),
                                prior,
                                max_appends,
                                parts,
                                &appended,
                                &stopped,
                                None,
                            );
                            for start in &starts_ref[part] {
                                let off = start.offset as usize;
                                let word = &query[off..off + word_size];
                                if !state.record_offset(start.offset, |targets| {
                                    words.for_each_word_from(start, word, &wave.letters, targets);
                                }) {
                                    break;
                                }
                            }
                            later_runs[part]
                                .fetch_add(state.worker.targets.len() - before, Ordering::Relaxed);
                            state.finish(part, wave.buckets);
                        },
                    );
                    let workers = x_into_inner(workers_out);
                    let wave_total: usize = workers.iter().map(|w| w.targets.len()).sum();
                    // `word_starts` outlives a stop: the `TooLarge` return counts from them. A
                    // refused worker's record stops its run: out of memory (`x_workers_stop`).
                    if workers.iter().any(|w| w.stop) || prior + wave_total > max_appends {
                        return Err(x_workers_stop(&workers));
                    }
                    if is_last {
                        drop(word_starts.take());
                        drop(std::mem::take(&mut *x_lock(&record_pool)));
                    }
                    x_try_reserve_exact(&mut hits, wave_total)?;
                    (wave, workers, wave_total)
                }
            };
            if is_last {
                drop(word_starts.take());
                drop(std::mem::take(&mut *x_lock(&record_pool)));
            }
            let out = XSlotsOut(hits.spare_capacity_mut().as_mut_ptr().cast::<i32>());
            let keep_last_segments = is_last
                && parts > 1
                && fill.segments.is_some()
                && (hits_base + wave_total).saturating_mul(std::mem::size_of::<u32>())
                    <= X_MAPPED_BYTES;
            let (bucket_starts, largest, firsts) = if is_last {
                x_buckets_partition_wave::<BLOCK, false>(
                    workers,
                    run_count,
                    wave.buckets,
                    out,
                    if keep_last_segments {
                        x_pool_keep_max_entries(parts)
                    } else {
                        0
                    },
                    parts,
                    passes,
                    &record_pool,
                    None,
                )
            } else {
                x_buckets_partition_wave::<BLOCK, true>(
                    workers,
                    run_count,
                    wave.buckets,
                    out,
                    0,
                    parts,
                    passes,
                    &record_pool,
                    None,
                )
            };
            if keep_last_segments {
                if let Some(pool) = fill.segments {
                    pool.keep_records(x_into_inner(firsts));
                }
            } else {
                drop(firsts);
            }
            // SAFETY: Pass 2 wrote every slot in `hits_base..hits_base + wave_total`.
            unsafe { hits.set_len(hits_base + wave_total) };
            let (wave_nonempty, wave_longest) = x_buckets_fill_wave::<false>(
                wave.cells.len(),
                hits_base,
                &bucket_starts,
                largest,
                &mut starts[wave.cells.start..wave.cells.end],
                &mut hits[hits_base..hits_base + wave_total],
                &mut [],
                parts,
                passes,
                is_last,
                &empty_firsts,
                &fill_pool,
                !is_last,
            )?;
            nonempty_count += wave_nonempty;
            longest_chain = longest_chain.max(wave_longest);
            hits_base += wave_total;
        }
        Ok(())
    };

    // One-latch passes, not a gang, as in `x_finish_block_one_wave`: a thread that takes a helper's
    // task inside a wait of the search beside this build is held one pass at most.
    let waved = run_waves(XBucketPasses::latched(parts, None));
    drop(record_pool);
    drop(fill_pool);
    if let Err(XFlatStop::OutOfMemory) = waved {
        drop(word_starts);
        x_buckets_give_back(fill.pooled, starts, hits, kept_pv);
        return (
            Some(XFlatBuild::OutOfMemory),
            accepted_batches,
            max_batch_words,
            carry_out,
        );
    }
    if waved.is_err() {
        // The later waves passed `max_appends` before they finished, so `later_runs` is short. Pass 1
        // counted the words of all waves of every accepted batch but the window's last non-empty
        // one (`x_pass1_close_block`), the batch of the last run slot (no run slot is an empty
        // batch): count that batch's here, so the largest batch is that of all waves, as below.
        // Only this path counts; a batch Pass 1 counted (Case B) gives the same words again. It
        // also counts the starts that the count left in the batch whose count stopped once the cut
        // was settled (`uncounted`; the words counted before are `settled_words`).
        if let Some(run_starts) = word_starts.as_deref() {
            max_batch_words = max_batch_words.max(
                res.settled_words
                    + x_uncounted_words(words, word_size, query, run_starts, &res.uncounted),
            );
        }
        let mut slot = 0usize;
        let mut last = None;
        for &(runs_end, _) in &batch_runs {
            if runs_end > slot {
                last = Some(slot..runs_end);
            }
            slot = runs_end;
        }
        if let (Some(slots), Some(run_starts)) = (last, word_starts.as_deref()) {
            let mut scratch = XWordsScratch::default();
            let all: usize = run_starts[slots]
                .iter()
                .flatten()
                .map(|start| {
                    let off = start.offset as usize;
                    let word = &query[off..off + word_size];
                    x_offset_words(words, start, word, &mut scratch)
                })
                .sum();
            max_batch_words = max_batch_words.max(all);
        }
        drop(word_starts);
        return (
            Some(XFlatBuild::TooLarge),
            accepted_batches,
            max_batch_words,
            carry_out,
        );
    }
    drop(word_starts);
    let mut slot = 0usize;
    for (runs_end, records) in batch_runs {
        let later: usize = later_runs[slot..runs_end]
            .iter()
            .map(|later| later.load(Ordering::Relaxed))
            .sum();
        max_batch_words = max_batch_words.max(records + later);
        slot = runs_end;
    }
    starts[backbone_size] = hits_base as u32;
    let mut pv_array_bts = PV_ARRAY_BTS;
    if (nonempty_count as f64) <= 0.01 * (backbone_size as f64) {
        pv_array_bts += ilog2(backbone_size / (8 * X_TARGET_PV_BYTES));
    }
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:1213-1222 (`finalize`)
    let Ok(pv) = x_set_pv_from_starts(kept_pv, &starts, backbone_size, pv_array_bts) else {
        x_buckets_give_back(fill.pooled, starts, hits, Vec::new());
        return (
            Some(XFlatBuild::OutOfMemory),
            accepted_batches,
            max_batch_words,
            carry_out,
        );
    };
    (
        Some(XFlatBuild::Table(XFlatCompressedLookup {
            word_length: header.word_length as i32,
            compressed_alphabet_size: header.alphabet as i32,
            reciprocal_alphabet_size: header.reciprocal_alphabet_size,
            longest_chain,
            pv,
            pv_array_bts: pv_array_bts as i32,
            scaled_compress_table_u8: build_scaled_compress_table_u8(&header.scaled_compress_table),
            starts,
            hits,
        })),
        accepted_batches,
        max_batch_words,
        carry_out,
    )
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:1168-1175, :1182-1242
// Waved in-build block closing (word sizes 6 and 7): closes on all waves' words (`x_waved_cut`,
// counted where they decide whether a later batch fits), then runs waves `1..waves` only on the
// accepted batches' `word_starts`.
#[cfg(test)]
#[allow(clippy::too_many_arguments)]
fn x_buckets_block_waves<const BLOCK: usize, const CHUNK: usize>(
    header: &XHeader,
    words: &XWords<'_>,
    word_size: usize,
    query: &[u8],
    batch_locs: &[Vec<(i32, i32)>],
    prev_max_batch_words: usize,
    carry_in: Option<XBlockCarry<BLOCK>>,
    fill: XRecordFill<'_>,
    parts: usize,
    k_most_override: Option<usize>,
    max_appends: usize,
    wave_letters: usize,
    waves: usize,
    starts: Vec<u32>,
    kept_hits: Vec<i32>,
    kept_pv: Vec<u32>,
) -> (Option<XFlatBuild>, usize, usize, Option<XBlockCarry<BLOCK>>) {
    let wave0 = x_bucket_wave(0, wave_letters, header);
    let k_most = x_waved_cut(header, k_most_override);
    let res = x_pass1_close_block::<BLOCK, CHUNK, true>(
        words,
        word_size,
        query,
        batch_locs,
        &wave0.letters,
        wave0.buckets,
        k_most,
        prev_max_batch_words,
        carry_in,
        max_appends,
        parts,
        fill.extra,
        fill.segments,
    );
    x_finish_block_waves::<BLOCK, CHUNK>(
        header,
        words,
        word_size,
        query,
        res,
        fill,
        parts,
        max_appends,
        wave_letters,
        waves,
        starts,
        kept_hits,
        kept_pv,
    )
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:1168-1175, :1182-1242
/// In-build block builder for `scores` (`Blosum62Compressed` or `ScoringMatrix`).
#[cfg(test)]
#[allow(clippy::too_many_arguments)]
fn x_buckets_block_with<S: CompressedScores, const BLOCK: usize, const CHUNK: usize>(
    scores: S,
    word_size: usize,
    scaled_threshold: i32,
    query: &[u8],
    batch_locs: &[Vec<(i32, i32)>],
    prev_max_batch_words: usize,
    carry_in: Option<XBlockCarry<BLOCK>>,
    fill: XRecordFill<'_>,
    k_most_override: Option<usize>,
    max_appends: Option<usize>,
) -> Option<(XFlatBuild, usize, usize, Option<XBlockCarry<BLOCK>>)> {
    let header = XHeader::new(word_size)?;
    let backbone_size = header.backbone_size;
    let matrix = scores.score_matrix(header.alphabet)?;
    let info = CompressedNeighborInfo::new(&matrix, header.alphabet);
    let words = XWords::new(&header, scaled_threshold, &matrix, &info);
    let max_appends = max_appends.unwrap_or_else(|| x_max_appends(backbone_size));
    let kept = if let Some(spare) = fill.spare {
        let (starts, hits, pv) = spare.take(fill.segments.map(|pool| &pool.dead));
        X_LKPFLAT_RECYCLED.fetch_add(
            u64::from(starts.capacity() > backbone_size),
            Ordering::Relaxed,
        );
        XFlatTableVectors { starts, hits, pv }
    } else {
        XFlatTableVectors::default()
    };
    let Ok(starts) = x_sized_on::<S, _>(kept.starts, backbone_size + 1, false) else {
        return Some((XFlatBuild::OutOfMemory, 0, prev_max_batch_words, None));
    };
    let parts = fill.parts.max(1);
    let wave_letters = x_wave_letters(&header, X_WAVE_CELLS);
    let waves = header.alphabet.div_ceil(wave_letters);
    let (built, accepted, max_batch, carry) = if waves == 1 {
        x_buckets_block_one_wave::<S, BLOCK, CHUNK>(
            &header,
            &words,
            word_size,
            query,
            batch_locs,
            prev_max_batch_words,
            carry_in,
            fill,
            parts,
            k_most_override,
            max_appends,
            starts,
            kept.hits,
            kept.pv,
        )
    } else {
        x_buckets_block_waves::<BLOCK, CHUNK>(
            &header,
            &words,
            word_size,
            query,
            batch_locs,
            prev_max_batch_words,
            carry_in,
            fill,
            parts,
            k_most_override,
            max_appends,
            wave_letters,
            waves,
            starts,
            kept.hits,
            kept.pv,
        )
    };
    Some((built?, accepted, max_batch, carry))
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:1168-1175
/// Phase 1 of building one compressed lookup-table block: runs the 4 B record Pass 1 (closing
/// at an NCBI batch boundary with zero pre-count) without touching `XFlatSpare`, so it can
/// overlap with the preceding block's preliminary scan while holding only 4 B per append.
#[allow(clippy::too_many_arguments)]
pub(crate) fn x_bp_compressed_block_pass1(
    matrix: ScoringMatrix,
    word_size: usize,
    scaled_threshold: i32,
    query: &[u8],
    locations: &[(i32, i32)],
    batch_ends: &[i32],
    prev_max_batch_words: usize,
    carry: Option<XBlockCarry>,
    pool: &SearchPool<'_>,
    x_flat_args: XFlatArgs<'_>,
) -> Option<XCompressedBlockPass1> {
    if batch_ends.is_empty() || !x_bucket_packs(query.len()) {
        return None;
    }
    let header = XHeader::new(word_size)?;
    let backbone_size = header.backbone_size;
    let batch_locs = x_split_locations_by_batch(locations, batch_ends);
    let in_pool = x_pool_builds(pool);
    let on = in_pool && x_flat_args.mode != XLkpFlat::Off;
    let parts = if in_pool { pool.threads() } else { 1 };
    let extra = x_flat_args.extra.filter(|_| on);
    let segments = x_flat_args.segments.filter(|_| on);
    let max_appends = x_max_appends(backbone_size);
    let wave_letters = x_wave_letters(&header, X_WAVE_CELLS);
    let waves = header.alphabet.div_ceil(wave_letters);
    let run = || -> Option<(XWave0BlockResult<X_RECORD_BLOCK>, Option<Arc<XPairTable>>)> {
        let scores = if matrix == ScoringMatrix::Blosum62 {
            Blosum62Compressed.score_matrix(header.alphabet)?
        } else {
            matrix.score_matrix(header.alphabet)?
        };
        let info = CompressedNeighborInfo::new(&scores, header.alphabet);
        let words = XWords::new(&header, scaled_threshold, &scores, &info);
        let pairs = words.pairs.clone();
        // No NCBI counterpart. Separate from wall-time measurements.
        if x_clut5_mode() != 0 && std::env::var_os("LOSAT_TIMING").is_some() {
            eprintln!(
                "[CLUT5] mode={} active={} size={} alphabet={} waves={}",
                x_clut5_mode(),
                word_size == 5 && header.alphabet == 15 && pairs.is_some() && waves == 1,
                word_size,
                header.alphabet,
                waves
            );
        }
        let res = if waves == 1 {
            let buckets = backbone_size.div_ceil(1 << X_BUCKET_SHIFT);
            let k_most = COMPRESSED_HITS_PER_BACKBONE_CELL * (backbone_size - 1);
            x_pass1_close_block::<X_RECORD_BLOCK, X_COUNT_CHUNK, false>(
                &words,
                word_size,
                query,
                &batch_locs,
                &(0..header.alphabet as u32),
                buckets,
                k_most,
                prev_max_batch_words,
                carry,
                max_appends,
                parts,
                extra,
                segments,
            )
        } else {
            let wave0 = x_bucket_wave(0, wave_letters, &header);
            let k_most = x_waved_cut(&header, None);
            x_pass1_close_block::<X_RECORD_BLOCK, X_COUNT_CHUNK, true>(
                &words,
                word_size,
                query,
                &batch_locs,
                &wave0.letters,
                wave0.buckets,
                k_most,
                prev_max_batch_words,
                carry,
                max_appends,
                parts,
                extra,
                segments,
            )
        };
        Some((res, pairs))
    };
    let (res, pairs) = if in_pool {
        pool.install(run)?
    } else {
        crate::utils::xreach::x_reach!("LOSAT_X_BPFFILL", true);
        run()?
    };
    Some(XCompressedBlockPass1 {
        matrix,
        word_size,
        scaled_threshold,
        header,
        wave_letters,
        waves,
        max_appends,
        parts,
        on,
        batch_locs,
        res,
        pairs,
    })
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:1182-1242
/// Phase 2 of building one compressed lookup-table block: takes `XFlatSpare` (now holding the
/// preceding block's recycled table vectors after its preliminary scan ends) and completes Pass 2,
/// Pass 3, and any remaining waves for `pass1`.
pub(crate) fn x_bp_compressed_block_finish(
    pass1: XCompressedBlockPass1,
    query: &[u8],
    pool: &SearchPool<'_>,
    x_flat_args: XFlatArgs<'_>,
) -> Option<Result<XBlockBuildResult, NativeError>> {
    let XCompressedBlockPass1 {
        matrix,
        word_size,
        scaled_threshold,
        header,
        wave_letters,
        waves,
        max_appends,
        parts,
        on,
        batch_locs,
        res,
        pairs,
    } = pass1;
    let backbone_size = header.backbone_size;
    let in_pool = x_pool_builds(pool);
    let fill = XRecordFill {
        parts,
        extra: None,
        spare: x_flat_args.spare.filter(|_| on),
        segments: x_flat_args.segments.filter(|_| on),
        ..XRecordFill::default()
    };
    // Pass 1 has ended: the lend of the spare's hits (`XDeadHits`) ends as they are taken.
    let (kept, resident) = if let Some(spare) = fill.spare {
        let ((starts, hits, pv), resident) = spare.take_lent(fill.segments.map(|pool| &pool.dead));
        X_LKPFLAT_RECYCLED.fetch_add(
            u64::from(starts.capacity() > backbone_size),
            Ordering::Relaxed,
        );
        (
            XFlatTableVectors { starts, hits, pv },
            resident / std::mem::size_of::<i32>(),
        )
    } else {
        (XFlatTableVectors::default(), 0)
    };
    // The resident pages of the hits that the first partition does not write (past its appends:
    // an earlier, larger table's, or those of this block's later waves) are returned now, so that
    // they are not held beside this block's records (`XDeadHits`: the rule).
    let first_total = res.total_appends;
    let _ = x_release_pages(&kept.hits, first_total, resident);
    let resident = resident.min(first_total);
    let mut debt = 0;
    // Size `starts`, `pv`, and single-wave `hits` on the caller's thread before `pool.install` so
    // allocations below `X_MAPPED_BYTES` stay on the main thread's heap instead of entering Rayon
    // worker glibc arenas.
    let starts = if waves == 1 && matrix == ScoringMatrix::Blosum62 {
        x_sized_on::<Blosum62Compressed, _>(kept.starts, backbone_size + 1, false)
    } else {
        x_sized_on::<ScoringMatrix, _>(kept.starts, backbone_size + 1, false)
    };
    let (hits, pv) = if waves == 1 && res.stop.is_none() {
        let total = res.total_appends;
        // Whether `x_room_on` keeps the taken hits, decided before it may free them (line RG item
        // X 3a-nits): a new buffer can be mapped where they were.
        let kept_hits = x_room_keeps(&kept.hits, total);
        if fill.spare.is_some() && kept.hits.capacity() != 0 && kept_hits {
            X_LKPFLAT_RECYCLED_HITS.fetch_add(1, Ordering::Relaxed);
        }
        let hits = x_room_on(kept.hits, total, fill.pooled || fill.spare.is_some());
        if hits.is_ok() {
            // The partition owes one returned page per hits page it must fault: those past the
            // resident ones, all of them where `x_room_on` gave another buffer or nothing was
            // lent (the block search's first block). Such a build still keeps an account (line
            // RG item X 3a-nits): it returns as many bytes of record pages as its records hold,
            // which leaves up to about a page per record resident (`XHitsDebt`).
            let resident = if kept_hits { resident } else { 0 };
            debt = (total - resident) * std::mem::size_of::<i32>();
        }
        let pv = x_zeroed_on(kept.pv, (backbone_size >> PV_ARRAY_BTS) + 1);
        (hits, pv)
    } else {
        (Ok(kept.hits), Ok(kept.pv))
    };
    // Item X-wasmcell of line RG-X: a vector the allocator refuses ends the build out of memory
    // (`NativeError::out_of_memory`), as `x_bp_build_compressed_lookup`'s.
    let (Ok(starts), Ok(hits), Ok(pv)) = (starts, hits, pv) else {
        return Some(Err(NativeError::out_of_memory()));
    };
    // A waved build writes its hits over several partitions, the earlier ones keeping the records
    // they read (`x_read_record_end::<_, true>`): its partitions keep no account and return every page
    // they read. A one-wave build keeps one whether or not hits were lent (above).
    let hits_debt = XHitsDebt::new(debt);
    let fill = XRecordFill {
        hits_debt: (waves == 1).then_some(&hits_debt),
        ..fill
    };
    let run = || -> Option<(XFlatBuild, usize, usize, Option<XBlockCarry>)> {
        let (built, accepted, max_batch, carry) = if waves == 1 {
            if matrix == ScoringMatrix::Blosum62 {
                x_finish_block_one_wave::<Blosum62Compressed, X_RECORD_BLOCK>(
                    &header, res, fill, parts, starts, hits, pv,
                )
            } else {
                x_finish_block_one_wave::<ScoringMatrix, X_RECORD_BLOCK>(
                    &header, res, fill, parts, starts, hits, pv,
                )
            }
        } else {
            let scores = if matrix == ScoringMatrix::Blosum62 {
                Blosum62Compressed.score_matrix(header.alphabet)?
            } else {
                matrix.score_matrix(header.alphabet)?
            };
            let info = CompressedNeighborInfo::new(&scores, header.alphabet);
            let words = XWords::new(&header, scaled_threshold, &scores, &info);
            x_finish_block_waves::<X_RECORD_BLOCK, X_COUNT_CHUNK>(
                &header,
                &words,
                word_size,
                query,
                res,
                fill,
                parts,
                max_appends,
                wave_letters,
                waves,
                starts,
                hits,
                pv,
            )
        };
        Some((built?, accepted, max_batch, carry))
    };
    let (built, accepted_batches, max_batch_words, carry_out) =
        if in_pool { pool.install(run)? } else { run()? };
    let table = match built {
        XFlatBuild::Table(table) => {
            if on {
                X_LKPFLAT_TABLES.fetch_add(1, Ordering::Relaxed);
            }
            XCompressedLookup::Flat(table)
        }
        XFlatBuild::TooLarge => {
            let accepted_locs: Vec<(i32, i32)> = batch_locs[..accepted_batches]
                .iter()
                .flat_map(|locs| locs.iter().copied())
                .collect();
            let reference = if matrix == ScoringMatrix::Blosum62 {
                try_build_blosum62_compressed_lookup(
                    word_size,
                    scaled_threshold,
                    query,
                    &accepted_locs,
                )?
            } else {
                try_build_compressed_lookup(
                    matrix,
                    word_size,
                    scaled_threshold,
                    query,
                    &accepted_locs,
                )?
            };
            match reference {
                Ok(reference) => XCompressedLookup::Reference(reference),
                Err(error) => return Some(Err(error)),
            }
        }
        XFlatBuild::OutOfMemory => return Some(Err(NativeError::out_of_memory())),
    };
    Some(Ok(XBlockBuildResult {
        table,
        accepted_batches,
        max_batch_words,
        carry: carry_out,
        pairs,
    }))
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_aalookup.c:1352-1354
/// Builds one compressed lookup-table block of a letter-window (`batch_ends.len() >= 1`), closing
/// at an NCBI batch boundary inside the 4 B record fill with zero pre-count and carrying over any
/// already-recorded appends past the cut (`XBlockCarry`) for the next block.
#[allow(clippy::too_many_arguments)]
pub(crate) fn x_bp_build_compressed_block(
    matrix: ScoringMatrix,
    word_size: usize,
    scaled_threshold: i32,
    query: &[u8],
    locations: &[(i32, i32)],
    batch_ends: &[i32],
    prev_max_batch_words: usize,
    carry: Option<XBlockCarry>,
    pool: &SearchPool<'_>,
    x_flat_args: XFlatArgs<'_>,
) -> Option<Result<XBlockBuildResult, NativeError>> {
    if (batch_ends.len() <= 1 && carry.is_none()) || !x_bucket_packs(query.len()) {
        let built = if matrix == ScoringMatrix::Blosum62 {
            x_bp_build_compressed_lookup(
                word_size,
                scaled_threshold,
                query,
                locations,
                pool,
                x_flat_args,
            )?
        } else {
            x_bp_build_compressed_lookup_of(
                matrix,
                word_size,
                scaled_threshold,
                query,
                locations,
                pool,
                x_flat_args,
            )?
        };
        let table = match built {
            Ok(table) => table,
            Err(error) => return Some(Err(error)),
        };
        // The table's hits: the words of all waves of the window's batches, all in this one block.
        // With one batch they are that batch's words, so `max_batch_words` stays the largest batch
        // seen so far. A window of 2^22 letters or more (past `x_bucket_packs`) with 2+ batches
        // makes it the window's words, above its largest batch by the other batches' words.
        let hits_len = match &table {
            XCompressedLookup::Flat(flat) => flat.hits.len(),
            XCompressedLookup::Reference(_) => 0,
        };
        return Some(Ok(XBlockBuildResult {
            table,
            accepted_batches: batch_ends.len().max(1),
            max_batch_words: prev_max_batch_words.max(hits_len),
            carry: None,
            pairs: None,
        }));
    }

    let pass1 = x_bp_compressed_block_pass1(
        matrix,
        word_size,
        scaled_threshold,
        query,
        locations,
        batch_ends,
        prev_max_batch_words,
        carry,
        pool,
        x_flat_args,
    )?;
    x_bp_compressed_block_finish(pass1, query, pool, x_flat_args)
}

#[cfg(test)]
#[path = "x_clut_block_tests.rs"]
mod tests;
