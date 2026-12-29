//! The preliminary search of a database sequence in a BLASTP search with `-db_soft_mask` or
//! `-db_hard_mask` (series NP, M4b): `run_call` chooses these kernels once per call, in place of
//! the kernel that `prelim_run::run_preliminary_with` calls, so that a search without the options
//! keeps its kernel (`prelim_kernel.rs`).
//!
//! - A sequence without masks of the algorithm is searched as in a search without the options
//!   (with `-db_hard_mask` on NCBI's tables of the call's query batches, at NCBI's one-thread
//!   offset with entries that no sequence wrote, where its hits meet such entries in NCBI's
//!   one-thread search: `algorithm::common::hard_chunk_walk::NcbiWalk`,
//!   `algorithm::common::query_batch_tables::QueryBatchTables`).
//! - `-db_soft_mask`: the complement of the sequence's masks is its scan ranges; the extensions
//!   read every letter (`BlastpPrelimKernel::search_subject_in` with the ranges, the scan of
//!   `-lcase_masking`'s subjects).
//! - `-db_hard_mask`: each range between the masks is searched as a sequence of its own (a hard
//!   chunk: its scan, extensions, gapped stage and purge, or with `-ungapped` its ungapped hits),
//!   its HSPs moved by the chunk's offset and merged; then the E-values of the whole sequence and
//!   the reap by the preliminary E-value (`BlastpPrelimKernel::subject_lists`, or
//!   `BlastpPrelimKernel::ungapped_lists`). Every chunk is walked, whatever its length (masks may
//!   overlap or nest, or be out of the order of their start; series NP, M4b-3b): a chunk shorter
//!   than the word gives the two-hit search its one word (`common::hard_chunk_scan::OneWord`),
//!   whose seeds go through the chunk's gapped stage or are its ungapped HSPs, and the one-hit
//!   search nothing, and the diagonal offset moves by each chunk's length plus the window. A
//!   sequence whose hits can meet entries that the scans of its own chunks did not write (a new
//!   table, a walk back) is searched on NCBI's tables of the call's query batches
//!   (`DiagonalWalk::apart`), so that each batch's hits read what NCBI's search of that batch
//!   reads (PD-LOSAT-NCBI-DEFECTS exception 29 keeps the rows NCBI's one-thread rows for every
//!   batching).
//!
//! The masks come from `SeqDb::read_mask_block`, a window of sequences at a time
//! (`algorithm::common::db_mask_search::SubjectMasks`); the first read error by ordinal id ends
//! the preliminary stage as a read error of the sequences does (`prelim_run.rs`), and so do
//! LOSAT's refusals of a sequence whose short chunk's HSPs NCBI's interval tree splits without
//! end or whose one-hit ungapped merge divides by zero (`common::hard_chunk_scan::
//! short_chunk_tree_refusal`, `chunk_merge_undefined_refusal`).

use std::sync::Mutex;

use super::call_setup::query_batch_layout;
use super::prelim_kernel::BlastpPrelimKernel;
use super::{
    blastp_context_idx_for_query_offset_with_bounds, blastp_save_init_hsp,
    preliminary_score_compare, x_soft_subject, BlastpPrelimValues, BlastpSubjectRef,
    BlastpSubjectResult, BlastpSubjectScratch, InitHSP,
};
use crate::algorithm::blastp::gapalign::BlastpPreliminaryHsp;
use crate::algorithm::common::database::search_read_error_of;
use crate::algorithm::common::db_mask_search::{SearchMask, SubjectMasks, SubjectPlan};
use crate::algorithm::common::diag_entry::DiagRing;
use crate::algorithm::common::hard_chunk_scan::{
    chunk_merge_undefined_refusal, last_range_overlap_merge_refusal, short_chunk_tree_refusal,
    OneWord, OneWordSeed, WordContext,
};
use crate::algorithm::common::hard_chunk_walk::{
    ChunkWork, DiagonalWalk, HardStarts, NcbiStart, TableStart,
};
use crate::algorithm::common::query_batch_tables::QueryBatchTables;
use crate::algorithm::tblastx::lookup::QueryContext;
use crate::blastinput::seq_range::RangedBatch;
use crate::core::blast_hits::{merge_subject_chunk_hsps, ChunkMergeHsp};
use crate::core::subject_split::{HardChunk, MAX_DBSEQ_LEN};
use crate::seqdb::SeqDb;

impl ChunkMergeHsp for BlastpPreliminaryHsp {
    fn merge_context(&self) -> i32 {
        self.query_context
    }
    fn merge_subject_frame(&self) -> i32 {
        self.subject_frame
    }
    fn merge_q_start(&self) -> i32 {
        self.query_start
    }
    fn merge_q_end(&self) -> i32 {
        self.query_end
    }
    fn merge_s_start(&self) -> crate::core::subject_pos::SubjectPos {
        crate::core::subject_pos::SubjectPos::from(self.subject_start)
    }
    fn merge_s_end(&self) -> crate::core::subject_pos::SubjectPos {
        crate::core::subject_pos::SubjectPos::from(self.subject_end)
    }
    fn merge_score(&self) -> i32 {
        self.raw_score
    }
    fn merge_q_gapped_start(&self) -> i32 {
        self.gapped_query_start
    }
    fn merge_s_gapped_start(&self) -> crate::core::subject_pos::SubjectPos {
        crate::core::subject_pos::SubjectPos::from(self.gapped_subject_start)
    }
    fn set_merge_bounds(
        &mut self,
        q_start: i32,
        q_end: i32,
        s_start: crate::core::subject_pos::SubjectPos,
        s_end: crate::core::subject_pos::SubjectPos,
    ) {
        self.query_start = q_start;
        self.query_end = q_end;
        self.subject_start = crate::core::subject_pos::merged_bound_i32(s_start);
        self.subject_end = crate::core::subject_pos::merged_bound_i32(s_end);
    }
    fn set_merge_gapped_start(
        &mut self,
        q_gapped_start: i32,
        s_gapped_start: crate::core::subject_pos::SubjectPos,
    ) {
        self.gapped_query_start = q_gapped_start;
        self.gapped_subject_start = crate::core::subject_pos::merged_bound_i32(s_gapped_start);
    }
    fn set_merge_score(&mut self, score: i32) {
        self.raw_score = score;
    }
}

/// What a worker keeps for the masked kernels: the reader of the stored masks, the stored masks
/// of the sequence, its plan and its hard chunks, the letters of a hard chunk between two
/// sentinels (or of a short chunk's one word), the query offsets of that word's hits, the
/// HSPs of its chunks, and NCBI's tables of the call's query batches (made at the worker's first
/// sequence kept apart).
#[derive(Debug, Default)]
pub(super) struct BlastpMaskScratch {
    reader: SubjectMasks,
    stored: Vec<(u32, u32)>,
    plan: SubjectPlan,
    chunks: Vec<HardChunk>,
    letters: Vec<u8>,
    word_hits: Vec<i32>,
    hits: Vec<BlastpPreliminaryHsp>,
    tables: Option<QueryBatchTables>,
}

impl BlastpMaskScratch {
    /// NCBI's tables of the query batches `batches` with the window `window`, taken (the worker's,
    /// or new ones where it has none of these batches); [`BlastpMaskScratch::keep`] gives them
    /// back.
    fn take_tables(&mut self, batches: &[(i32, i32)], window: i32) -> QueryBatchTables {
        self.tables
            .take()
            .filter(|tables| tables.is_of(batches, window))
            .unwrap_or_else(|| QueryBatchTables::new(batches, window))
    }

    fn keep(&mut self, tables: QueryBatchTables) {
        self.tables = Some(tables);
    }
}

/// The database masking of a call's preliminary stage: the database, the resolved algorithm and
/// kind, with `-db_hard_mask` the sequences that the search starts on a new table
/// (`blastinput::db_mask::ResolvedMask::hard_starts`) and NCBI's query batches of the call (each
/// one's first offset in the concatenated query and its concatenated length: the tables of a
/// sequence kept apart), the program that the errors name, and the first read error of the masks
/// by ordinal id.
pub(super) struct BlastpDbMasking<'a> {
    db: &'a SeqDb,
    mask: SearchMask,
    starts: Option<&'a HardStarts>,
    batches: Vec<(i32, i32)>,
    program: &'static str,
    error: Mutex<Option<(u32, anyhow::Error)>>,
}

impl<'a> BlastpDbMasking<'a> {
    // NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:216, 257
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/prelim_stage.cpp:230-270
    // NCBI searches each query batch on its own (a query chunk of a split batch too, alone).
    /// The masking of a call that searches database `database` with `args` (`None`: neither
    /// option): `query_batches` and `contexts` are the call's (its NCBI query batches, by query, and
    /// the queries' places in the concatenated query), `query_chunk` a query chunk's search (one
    /// search of NCBI's of its own).
    pub(super) fn of(
        database: Option<&'a super::database::BlastpDatabase>,
        args: &'a super::ResolvedBlastpArgs,
        query_batches: &[RangedBatch],
        contexts: &[QueryContext],
        query_chunk: bool,
    ) -> Option<Self> {
        let (database, resolved) = database.zip(args.db_mask_resolved.as_ref())?;
        let mask = SearchMask::of(Some(resolved))?;
        let db = database.seqdb();
        Some(Self {
            db,
            mask,
            starts: mask
                .hard()
                .then(|| resolved.hard_starts(db, args.word_size as i32, args.window_size)),
            batches: if mask.hard() {
                query_batch_layout(query_batches, contexts, query_chunk)
            } else {
                Vec::new()
            },
            program: args.program_name(),
            error: Mutex::new(None),
        })
    }

    /// The first read error of the masks by ordinal id, taken (`None`: every read succeeded): with
    /// `end`, only of a sequence before that ordinal id (`ScanEnd::stopped_at`).
    pub(super) fn take_error(&self, end: Option<u32>) -> Option<anyhow::Error> {
        self.error
            .lock()
            .unwrap_or_else(std::sync::PoisonError::into_inner)
            .take()
            .filter(|(ordinal, _)| end.is_none_or(|end| *ordinal < end))
            .map(|(_, error)| error)
    }

    fn note_error(&self, ordinal: u32, error: anyhow::Error) {
        let mut first = self
            .error
            .lock()
            .unwrap_or_else(std::sync::PoisonError::into_inner);
        if first.as_ref().is_none_or(|(at, _)| ordinal < *at) {
            *first = Some((ordinal, error));
        }
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:162-176
    // The sequence's masks are its soft ranges or its hard ranges (`s_BackupSubject`).
    /// The kernel of database sequence `s_idx` (its ordinal id) with the statistics `values` (the
    /// setup's, or the sequence's own: `prelim_run::run_preliminary_with`): `kernel`'s search
    /// without masks, over the soft ranges, or over the hard chunks.
    pub(super) fn search_subject(
        &self,
        kernel: &BlastpPrelimKernel<'_>,
        scratch: &mut BlastpSubjectScratch,
        s_idx: usize,
        subject: BlastpSubjectRef<'_>,
        subject_result: &mut BlastpSubjectResult,
        values: &BlastpPrelimValues<'_>,
    ) {
        if subject.aa_len == 0 {
            kernel.search_subject(scratch, s_idx, subject, subject_result, values);
            return;
        }
        let mut masked = scratch.db_mask.take().unwrap_or_default();
        let ordinal = s_idx as u32;
        match masked.reader.of(
            self.db,
            ordinal,
            self.mask.algo_id,
            search_read_error_of,
            self.program,
        ) {
            Ok(stored) => {
                masked.stored.clear();
                masked.stored.extend_from_slice(stored);
            }
            Err(error) => {
                subject_result.reset(s_idx);
                self.note_error(ordinal, error);
                scratch.db_mask = Some(masked);
                return;
            }
        }
        let ncbi = self.starts.and_then(|starts| starts.of(ordinal));
        if masked.stored.is_empty() && !(self.mask.hard() && subject.aa_len > MAX_DBSEQ_LEN) {
            match ncbi {
                Some(start) => {
                    let mut tables = masked.take_tables(&self.batches, kernel.window);
                    plain_apart(
                        kernel,
                        scratch,
                        &mut tables,
                        s_idx,
                        subject,
                        subject_result,
                        values,
                        start,
                    );
                    masked.keep(tables);
                }
                None => kernel.search_subject(scratch, s_idx, subject, subject_result, values),
            }
        } else if !self.mask.hard() {
            let BlastpMaskScratch { stored, plan, .. } = &mut *masked;
            let ranges = plan.soft(stored, subject.aa_len);
            kernel.search_subject_in_any(
                scratch,
                s_idx,
                subject,
                subject_result,
                values,
                Some(ranges),
                false,
            );
        } else {
            let refused = hard_chunks(
                kernel,
                scratch,
                &mut masked,
                &self.batches,
                s_idx,
                ncbi,
                subject,
                subject_result,
                values,
            );
            if let Err(refused) = refused {
                subject_result.reset(s_idx);
                let oid = self.db.oid(ordinal);
                self.note_error(
                    ordinal,
                    match refused {
                        ShortChunkRefusal::Tree(length) => {
                            short_chunk_tree_refusal(oid, self.program, length)
                        }
                        ShortChunkRefusal::LastRangeOverlap => {
                            last_range_overlap_merge_refusal(oid, self.program)
                        }
                        ShortChunkRefusal::UndefinedMerge => {
                            chunk_merge_undefined_refusal(oid, None, self.program)
                        }
                    },
                );
            }
        }
        scratch.db_mask = Some(masked);
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_extend.c:40-66, 87-107
/// A sequence without masks of the algorithm in a `-db_hard_mask` search that starts on a new table
/// at NCBI's one-thread offset `start` (`common::hard_chunk_walk::TableStart::New`: an offset that
/// the walks before it took within reach of the entries that no sequence wrote), searched as in a
/// search without the options on `tables`, NCBI's tables of the call's query batches made so (by
/// the reference scan of its whole range, which reads them; `DiagonalWalk::apart`). The worker's
/// table is not touched: the next sequence that it searches starts as after the sequence before
/// this one.
#[cold]
#[inline(never)]
#[allow(clippy::too_many_arguments)]
fn plain_apart(
    kernel: &BlastpPrelimKernel<'_>,
    scratch: &mut BlastpSubjectScratch,
    tables: &mut QueryBatchTables,
    s_idx: usize,
    subject: BlastpSubjectRef<'_>,
    subject_result: &mut BlastpSubjectResult,
    values: &BlastpPrelimValues<'_>,
    start: NcbiStart,
) {
    let Ok(()) = TableStart::New(start).apply(tables, kernel.window);
    let whole = [(0, subject.aa_len as i32)];
    kernel.search_subject_in(
        scratch,
        s_idx,
        subject,
        subject_result,
        values,
        Some(&whole),
        false,
        Some(tables),
    );
}

/// Why the search of a hard-masked sequence stops during its chunk loop (the caller's refusal):
/// NCBI's insertion of one of a short chunk's HSPs into its interval tree never ends, alignments
/// from an earlier hard range meet the final chunk across NCBI's out-of-bounds overlap read, or an
/// ungapped one-hit merge across a chunk overlap divides by zero.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum ShortChunkRefusal {
    Tree(i32),
    LastRangeOverlap,
    UndefinedMerge,
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:476-591
// Each hard chunk is searched alone: its scan, its gapped stage, the purge of the HSPs with common
// endpoints and the sort by score; its HSPs move by the chunk's offset
// (`Blast_HSPListAdjustOffsets`) and join the sequence's list (`Blast_HSPListsMerge`,
// `core::blast_hits::merge_subject_chunk_hsps`) using the chunk's overlap (0 where the chunk
// starts at the left of the range at `hm_index`, else `DBSEQ_CHUNK_OVERLAP` = 100; after the last
// hard range NCBI reads past its list and LOSAT takes 100, as for unmasked long subjects). With
// `-subject_besthit` the filter then runs on the merged list after every chunk with HSPs
// (blast_engine.c:586-591, blast_hits.c:2537-2606).
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:869-899
// After the chunks, the E-values of the sequence's HSPs with its whole length and the reap by
// the preliminary E-value.
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:560-562,1482-1541
// An ungapped search (`-ungapped`) makes each chunk's list of its ungapped hits sorted by score
// (`BLAST_GetUngappedHSPList`) and merges it in ungapped mode; after the chunks, the HSPs
// of a negative length go, then the E-values with the whole length and the reaps
// (`BlastpPrelimKernel::ungapped_lists`).
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:476-500
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_extend.c:162-173
// Every chunk goes through the word finder, whose exit moves the diagonal offset by the chunk's
// length (negative between overlapping masks) plus the window, or clears the table where the
// offset has reached INT4_MAX / 4, after any chunk (inside a sequence too). On a new table at
// NCBI's one-thread offset the clear falls after the same chunk as NCBI's; elsewhere the offsets
// are NCBI's plus the moves before (and a worker's start), so a clear can fall a sequence or more
// earlier than NCBI's, never inside a sequence (`DiagonalWalk::start` clears first), where it
// changes no row.
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:493-562
// A chunk shorter than the word goes through the same stages: the seeds of its one word are its
// ungapped hits, which an ungapped search makes its HSPs, moved by the chunk's offset and merged
// as any chunk's.
/// The hard chunks of a sequence (`masked.stored`, or unmasked > `MAX_DBSEQ_LEN`), searched one by
/// one into the HSPs of the sequence via NCBI's `Blast_HSPListsMerge`, and its HSP lists per query
/// in `subject_result`; `Err` where a short chunk's HSPs cause NCBI's interval tree to split
/// without end or an ungapped one-hit chunk merge divides by zero (`short_chunk_tree_refusal`,
/// `chunk_merge_undefined_refusal`). Every chunk is walked in order
/// (`common::hard_chunk_walk::DiagonalWalk`): on NCBI's tables of the call's query batches
/// (`batches`, `common::query_batch_tables::QueryBatchTables`, by the reference scan) where its
/// hits can meet entries that its chunks' own scans did not write (`DiagonalWalk::apart`), else on
/// the worker's table with the diagonal offset moved so that no entry of another sequence reaches
/// its hits or theirs (`DiagonalWalk::start`, `DiagonalWalk::after`; PD-LOSAT-NCBI-DEFECTS
/// exception 29). The sequences that LOSAT refuses before the search never come here
/// (`HardMaskShape::Inverted`, `PastEnd`, `TailMaskWithLaterMasks`, `WordPastEnd`,
/// `LastRangeOverlap`). A search with a negative window (a search strategy's) walks the chunks on
/// NCBI's one-thread table instead ([`neg_window_chunks`]).
#[allow(clippy::too_many_arguments)]
fn hard_chunks(
    kernel: &BlastpPrelimKernel<'_>,
    scratch: &mut BlastpSubjectScratch,
    masked: &mut BlastpMaskScratch,
    batches: &[(i32, i32)],
    s_idx: usize,
    ncbi: Option<NcbiStart>,
    subject: BlastpSubjectRef<'_>,
    subject_result: &mut BlastpSubjectResult,
    values: &BlastpPrelimValues<'_>,
) -> Result<(), ShortChunkRefusal> {
    subject_result.reset(s_idx);
    masked.plan.start_hard(&masked.stored, subject.aa_len);
    masked.plan.hard_chunks(&mut masked.chunks);
    masked.hits.clear();
    let residues = &subject.aa_seq[1..=subject.aa_len];
    let (word, window) = (kernel.word_size, kernel.window);
    if window < 0 {
        neg_window_chunks(
            kernel,
            scratch,
            masked,
            s_idx,
            residues,
            subject_result,
            values,
        )?;
    } else {
        // The search's walk reads only what each chunk's scan reads and whether it went back: a
        // one word that covers the sentinel is taken to store entries (its lookup finds no hit
        // where the query holds no residue 0, `DiagonalWalk::new`), so `reference` is exact or
        // more, and its margins too (a larger margin moves the offset further past entries that no
        // hit reaches).
        let apart = DiagonalWalk::apart(word, window, subject.aa_len, &masked.chunks, ncbi);
        let (mut walk, start) = DiagonalWalk::start(
            word,
            window,
            subject.aa_len,
            &masked.chunks,
            apart,
            scratch.diag_offset,
        );
        let mut tables = apart.map(|_| masked.take_tables(batches, window));
        let Ok(()) = match tables.as_mut() {
            Some(tables) => start.apply(tables, window),
            None => start.apply(scratch, window),
        };
        let result = hard_chunk_loop(
            kernel,
            scratch,
            masked,
            tables.as_mut(),
            &mut walk,
            s_idx,
            residues,
            subject_result,
            values,
        );
        match tables {
            Some(tables) => masked.keep(tables),
            None => {
                let Ok(()) = walk.after(scratch.diag_offset).apply(scratch, window);
            }
        }
        result?;
    }
    if kernel.args.ungapped {
        kernel.ungapped_lists(
            scratch,
            s_idx,
            subject.aa_len,
            values,
            &mut masked.hits,
            subject_result,
        );
    } else {
        kernel.subject_lists(
            scratch,
            s_idx,
            subject.aa_len,
            values,
            &mut masked.hits,
            subject_result,
        );
    }
    Ok(())
}

/// The chunks of [`hard_chunks`] (`masked.chunks`, the sequence's letters `residues`) in walk
/// order (`walk`), each searched on `tables` where the sequence is kept apart, else on the
/// scratch's table, into `masked.hits`.
#[allow(clippy::too_many_arguments)]
fn hard_chunk_loop(
    kernel: &BlastpPrelimKernel<'_>,
    scratch: &mut BlastpSubjectScratch,
    masked: &mut BlastpMaskScratch,
    mut tables: Option<&mut QueryBatchTables>,
    walk: &mut DiagonalWalk,
    s_idx: usize,
    residues: &[u8],
    subject_result: &mut BlastpSubjectResult,
    values: &BlastpPrelimValues<'_>,
) -> Result<(), ShortChunkRefusal> {
    let window = kernel.window;
    let mut range_ends = RangeEndTrack::default();
    for index in 0..masked.chunks.len() {
        let chunk = masked.chunks[index];
        range_ends.advance(chunk.range);
        // The exit of this chunk's word finder clears the table (`finish_chunk`).
        let offset = tables
            .as_deref()
            .map_or(scratch.diag_offset, |tables| tables.offset);
        let clears = offset >= i32::MAX / 4;
        let searched = match walk.chunk(chunk.offset, chunk.length) {
            ChunkWork::Words { reference } => {
                // The chunk's letters between two sentinels, as a sequence of the database block.
                let letters = chunk.letters();
                masked.letters.clear();
                masked.letters.push(0);
                masked
                    .letters
                    .extend_from_slice(&residues[chunk.offset..chunk.offset + letters]);
                masked.letters.push(0);
                let chunk_subject = BlastpSubjectRef {
                    aa_seq: &masked.letters,
                    aa_len: letters,
                };
                let whole = [(0, chunk.length)];
                kernel.search_subject_in(
                    scratch,
                    s_idx,
                    chunk_subject,
                    subject_result,
                    values,
                    reference.then_some(&whole[..]),
                    true,
                    tables.as_deref_mut(),
                );
                true
            }
            ChunkWork::OneWord => {
                let seeds = one_word(
                    kernel,
                    scratch,
                    masked,
                    tables.as_deref_mut(),
                    residues,
                    chunk,
                    values,
                );
                finish_chunk(scratch, tables.as_deref_mut(), chunk.length, window);
                if seeds.is_empty() {
                    scratch.init_hsps = seeds;
                    false
                } else if kernel.args.ungapped {
                    kernel.one_word_hsps(scratch, s_idx, subject_result, values, seeds);
                    true
                } else if kernel.one_word_gapped(
                    scratch,
                    s_idx,
                    subject_result,
                    values,
                    seeds,
                    &masked.letters,
                    chunk.length,
                ) {
                    true
                } else {
                    return Err(ShortChunkRefusal::Tree(chunk.length));
                }
            }
            ChunkWork::Nothing => {
                finish_chunk(scratch, tables.as_deref_mut(), chunk.length, window);
                false
            }
        };
        if clears {
            walk.clear();
        }
        if searched {
            join_chunk_hits(kernel, scratch, masked, chunk, &mut range_ends)?;
        }
    }
    Ok(())
}

/// Tracks the maximum `subject_end` of HSPs from earlier hard ranges vs the current hard range, so
/// a final-chunk merge (`overlap_past_list`) with an earlier range (e.g., from a short `OneWord`
/// chunk) is refused while merges within a >5M final range keep `DBSEQ_CHUNK_OVERLAP`.
#[derive(Default)]
struct RangeEndTrack {
    earlier_range_end: Option<i32>,
    cur_range_end: Option<i32>,
    cur_range: usize,
}

impl RangeEndTrack {
    fn advance(&mut self, range: usize) {
        if range != self.cur_range {
            if let Some(end) = self.cur_range_end.take() {
                self.earlier_range_end = Some(self.earlier_range_end.map_or(end, |p| p.max(end)));
            }
            self.cur_range = range;
        }
    }

    fn record(&mut self, end: i32) {
        self.cur_range_end = Some(self.cur_range_end.map_or(end, |prev| prev.max(end)));
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:578-591
/// Shift the chunk's HSPs in place by `chunk.offset`, refuse if an earlier hard range's HSP meets
/// this final chunk across NCBI's out-of-bounds overlap read (`overlap_past_list`), merge into
/// `masked.hits` (`Blast_HSPListsMerge`) reusing `scratch.preliminary_hsp_list`, then apply
/// `-subject_besthit` if enabled.
fn join_chunk_hits(
    kernel: &BlastpPrelimKernel<'_>,
    scratch: &mut BlastpSubjectScratch,
    masked: &mut BlastpMaskScratch,
    chunk: HardChunk,
    range_ends: &mut RangeEndTrack,
) -> Result<(), ShortChunkRefusal> {
    if scratch.preliminary_hsp_list.is_empty() {
        return Ok(());
    }
    let offset = chunk.offset as i32;
    let mut chunk_max_end: Option<i32> = None;
    for hsp in &mut scratch.preliminary_hsp_list {
        hsp.subject_start += offset;
        hsp.subject_end += offset;
        hsp.gapped_subject_start += offset;
        chunk_max_end = Some(chunk_max_end.map_or(hsp.subject_end, |m| m.max(hsp.subject_end)));
    }
    if chunk.overlap_past_list
        && !masked.hits.is_empty()
        && range_ends.earlier_range_end.is_some_and(|end| end > offset)
    {
        scratch.preliminary_hsp_list.clear();
        return Err(ShortChunkRefusal::LastRangeOverlap);
    }
    if let Some(end) = chunk_max_end {
        range_ends.record(end);
    }
    let merged = merge_subject_chunk_hsps(
        &mut masked.hits,
        &mut scratch.preliminary_hsp_list,
        crate::core::subject_pos::ChunkOrigin::from_index(chunk.offset),
        chunk.overlap as i32,
        i32::MAX as usize,
        !kernel.args.ungapped,
        preliminary_score_compare,
    );
    if merged.is_err() {
        scratch.preliminary_hsp_list.clear();
        return Err(ShortChunkRefusal::UndefinedMerge);
    }
    if kernel.args.subject_besthit {
        kernel.subject_besthit(&mut masked.hits);
    }
    Ok(())
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:476-500
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_extend.c:162-173
// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:762-766, 807
// A window of 0 or less runs the one-hit word finder, whose scan of a chunk shorter than the word
// reads nothing; every chunk's exit moves the diagonal offset by the chunk's length (0, or negative
// between overlapping masks) plus the window. With a negative window the table keeps its state from
// chunk to chunk and from sequence to sequence.
/// The chunks of [`hard_chunks`] (`masked.chunks`, the sequence's letters `residues`) in a search
/// with a negative window (a search strategy's; the command line takes none), into
/// `masked.hits`: on NCBI's one-thread table of that search (`BlastpSubjectScratch::neg_offset`,
/// whose sequences run on one thread in NCBI's order), a chunk that holds a word searched over its
/// own letters by [`BlastpPrelimKernel::search_subject_in_neg`], a shorter one only moving the
/// offset ([`BlastpPrelimKernel::neg_window_exit_of`]). No table of its own and no move of the
/// offset apart: the table's state is NCBI's.
fn neg_window_chunks(
    kernel: &BlastpPrelimKernel<'_>,
    scratch: &mut BlastpSubjectScratch,
    masked: &mut BlastpMaskScratch,
    s_idx: usize,
    residues: &[u8],
    subject_result: &mut BlastpSubjectResult,
    values: &BlastpPrelimValues<'_>,
) -> Result<(), ShortChunkRefusal> {
    let mut range_ends = RangeEndTrack::default();
    for index in 0..masked.chunks.len() {
        let chunk = masked.chunks[index];
        range_ends.advance(chunk.range);
        if chunk.length < kernel.word_size {
            kernel.neg_window_exit_of(scratch, i64::from(chunk.length));
            continue;
        }
        // The chunk's letters between two sentinels, as a sequence of the database block.
        let letters = chunk.letters();
        masked.letters.clear();
        masked.letters.push(0);
        masked
            .letters
            .extend_from_slice(&residues[chunk.offset..chunk.offset + letters]);
        masked.letters.push(0);
        let chunk_subject = BlastpSubjectRef {
            aa_seq: &masked.letters,
            aa_len: letters,
        };
        kernel.search_subject_in_neg(
            scratch,
            s_idx,
            chunk_subject,
            subject_result,
            values,
            None,
            true,
        );
        join_chunk_hits(kernel, scratch, masked, chunk, &mut range_ends)?;
    }
    Ok(())
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_extend.c:162-173
/// `Blast_ExtendWordExit` after a chunk of `length` letters on the table that the sequence is
/// searched on: `tables`, or the scratch's.
fn finish_chunk(
    scratch: &mut BlastpSubjectScratch,
    tables: Option<&mut QueryBatchTables>,
    length: i32,
    window: i32,
) {
    match tables {
        Some(tables) => tables.finish_chunk(length, window),
        None => scratch.finish_chunk(length, window),
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:495-505
// The two-hit scan of a chunk shorter than the word reads the one word at the chunk's offset, from
// the sequence's stored letters (the preliminary stage's fetch is not masked).
/// The one word of a hard chunk `chunk` shorter than the word in a two-hit search
/// (`common::hard_chunk_scan::OneWord`): the stored letters from the chunk's offset (`residues`,
/// the
/// sequence's; the sentinel after the last letter, zeros past it, which only a word whose hits
/// change nothing reads: `HardMaskShape::WordPastEnd`), their lookup hits by the reference scan of
/// one word, and NCBI's two-hit test of each on the table that the sequence is searched on
/// (`tables`, or the scratch's) with the contexts' X-drops and cutoffs. Returns the seeds that it saved (the scratch's list of initial hits, taken;
/// the caller gives it back), with the chunk's subject offsets; `masked.letters` keeps the word's
/// letters and the sentinel after them, the subject of the chunk's gapped stage.
#[allow(clippy::too_many_arguments)]
fn one_word(
    kernel: &BlastpPrelimKernel<'_>,
    scratch: &mut BlastpSubjectScratch,
    masked: &mut BlastpMaskScratch,
    tables: Option<&mut QueryBatchTables>,
    residues: &[u8],
    chunk: HardChunk,
    values: &BlastpPrelimValues<'_>,
) -> Vec<InitHSP> {
    let word = usize::try_from(kernel.word_size).unwrap_or(0);
    let stored = &residues[chunk.offset..(chunk.offset + word).min(residues.len())];
    masked.letters.clear();
    masked.letters.extend_from_slice(stored);
    // The word and the sentinel after it, as the scan reads a subject.
    masked.letters.resize(word + 1, 0);
    let hits = &mut masked.word_hits;
    hits.clear();
    x_soft_subject::x_for_each_hit(
        kernel.lookup,
        &masked.letters,
        word,
        &[(0, kernel.word_size)],
        &mut scratch.offset_pairs,
        true,
        &mut |pair, _| hits.push(pair.q_off as i32),
    );
    let test = OneWord {
        query: kernel.concatenated_query.as_slice(),
        letters: &masked.letters[..word],
        length: chunk.length,
        word: kernel.word_size,
        window: kernel.window,
        scores: crate::utils::matrix::protein_score_rows(kernel.args.scoring.matrix),
    };
    let context = |q: i32| {
        let (index, start) = kernel.x_context_table.get_with_start(q).unwrap_or_else(|| {
            let index = blastp_context_idx_for_query_offset_with_bounds(
                kernel.contexts.as_slice(),
                kernel.context_lookup_bounds,
                q,
            );
            (index, kernel.contexts[index].frame_base)
        });
        WordContext {
            start,
            x_drop: kernel.x_dropoff_per_context[index],
            cutoff: values.word_cutoff_scores[index],
        }
    };
    let mut seeds = std::mem::take(&mut scratch.init_hsps);
    seeds.clear();
    let save = |q: i32, seed: OneWordSeed| {
        blastp_save_init_hsp(
            &mut seeds,
            seed.q_start,
            seed.s_start,
            q,
            0,
            seed.length,
            seed.score,
        )
    };
    match tables {
        Some(tables) => {
            let offset = tables.offset;
            test.test_on(tables, &masked.word_hits, offset, context, save);
        }
        None => test.test_on(
            &mut DiagRing {
                entries: &mut scratch.diag_array,
                mask: kernel.diag_mask,
            },
            &masked.word_hits,
            scratch.diag_offset,
            context,
            save,
        ),
    }
    seeds
}
