//! The subject passes of one blastn query batch (`SubjectPasses`): the search of one subject by stage
//! (`search_subject`, which was the closure `process_subject` of `search_query_batch`), the pass over a
//! subject set's subjects in subject order (`search_subjects`, serial, on the pool, or with
//! `LOSAT_X_BNSTREAM`), the preliminary pass (`prelim_pass`: a subject set or a database, into the HSP
//! collector or, with `-culling_limit` or `-best_hit_*`, NCBI's culling or best hit writer, with the `-ungapped` finish of each
//! subject's list) and the traceback pass (`traceback_pass`).
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1409-1427 (the loop of
//! `BLAST_PreliminarySearchEngine` on the subjects)
//! and c++/src/algo/blast/core/blast_traceback.c:1521-1523 (the loop of `BLAST_ComputeTraceback_MT`
//! on the subjects' batches)
//!
//! This module is a child of `run` for the types it keeps private (`SubjectSource`,
//! `PreparedSubjects`, `PrelimHit`, `SubjectHits`, `SubjectScratch`, `SubjectCtx`, the hit-list
//! helpers, `database`). Its methods are the statements that `search_query_batch` held between the
//! batch's set-up and its result, in their order; what they read of the batch is `SubjectPasses`,
//! `PrelimBatch` and `TraceBatch`, made once per batch (per subject: `special_subject`'s copies).

use super::batch_setup::BatchCutoffs;
use super::prelim_subject::{self, drop_errors_from, PrelimBatch, ScanBatch};
use super::traceback_subject::{self, TraceBatch};
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
use super::X_BNSTREAM_SUBJECTS_PER_THREAD;
use super::{
    besthit, culling, database, diag_spec, hit_list_bars::HitListBars, listed_prelim_hits,
    ungapped_reap_query_coverage, ungapped_subject_stage, update_hitlists_with_subject_hits,
    x_bnstream, x_in_order, BlastnArgs, BlastnHitList, BlastnSubjectRef, FastaRecord,
    GapAlignScratch, LookupTables, PrelimHit, PrelimHitCollector, PrelimHitLists, SubjectCtx,
    SubjectHits, SubjectScratch, SubjectSource, XQuerySlots,
};
use crate::algorithm::blastn::coordination::subject_trace_id;
use anyhow::Result;

// NCBI reference (598d8ae6): c++/include/algo/blast/blastinput/blast_args.hpp:1290-1298
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
use rayon::prelude::*;

/// The scratch of one worker: the gapped aligner's and the subject search's.
type SubjectState = (GapAlignScratch, SubjectScratch);

/// No NCBI counterpart (where LOSAT keeps a result until the hand-over): what the preliminary stage
/// of a database search keeps of a sequence until its hand-over in ordinal order: its preliminary
/// HSPs and, searched on a diagonal hash without the one-thread history (`diag_spec.rs`), what the
/// check of its chunks needs.
struct DbSequence {
    hits: Vec<PrelimHit>,
    chunks: diag_spec::HandOver,
}

impl DbSequence {
    /// The HSPs of a sequence searched on a table that hands nothing over (every one that is not
    /// searched without the history, `begin_spec`: the one-thread table, a two-hit table, the
    /// diagonal array); nothing when it has none.
    #[inline(always)]
    fn of_ordinal(hits: Vec<PrelimHit>) -> Option<Self> {
        (!hits.is_empty()).then_some(Self {
            hits,
            chunks: diag_spec::HandOver::Nothing,
        })
    }

    /// The HSPs of a sequence searched on a worker's table (`begin_spec`) and what its search on
    /// `scratch` hands over (`known`: `begin_first` gave its table); nothing when it has no HSP and
    /// its chunks pass with any lengths, as it then changes no hit list and its chunks come with a
    /// later record (`DiagHashTable::hand_over_kept`; a long one whose chunks are apart always gives
    /// one).
    #[inline(never)]
    fn of_worker(hits: Vec<PrelimHit>, scratch: &mut SubjectScratch, known: bool) -> Option<Self> {
        let chunks = scratch.diag_hash.hand_over_kept(known, !hits.is_empty())?;
        Some(Self { hits, chunks })
    }
}

impl database::KeptResult<SubjectState> for DbSequence {
    /// The chunks of the block's last sequences that wait for a record.
    fn end_of_block((_, scratch): &mut SubjectState) -> Option<Self> {
        let chunks = scratch.diag_hash.end_of_block()?;
        Some(Self {
            hits: Vec::new(),
            chunks,
        })
    }

    fn has_finish(&self) -> bool {
        HasFinish::has_finish(self)
    }
}

impl database::XWaitingBytes for DbSequence {
    fn x_waiting_bytes(&self) -> usize {
        self.hits
            .x_waiting_bytes()
            .saturating_add(self.chunks.x_waiting_bytes())
    }
}

/// No NCBI counterpart (the hand-over of a parallel stage): the owner's side of a hand-over in
/// ordinal order (a database's sequences, a subject set's subjects), which makes the decisions of
/// every sequence a worker searched without the one-thread history those of NCBI's one-thread
/// diagonal hash (blast_engine.c:1407-1426: one table for every sequence in ordinal order;
/// `diag_spec.rs`).
struct OrdinalOwner {
    /// The check of each sequence, with the one-thread lengths after those handed over so far.
    check: diag_spec::OrdinalCheck,
    /// The scratch a sequence, or a chunk of a long one, is searched again on, made at the first one.
    state: Option<SubjectState>,
    /// Its block buffer (a database's sequences are read again).
    bytes: Vec<u8>,
    /// A sequence could not be read again: the search fails.
    failed: bool,
}

/// No NCBI counterpart: the error of a pass that the one-thread order meets first: of those that the
/// threads note, the one of the smallest ordinal id stays (`note_first`).
type FirstError = std::sync::Mutex<Option<(u32, anyhow::Error)>>;

/// Notes `error` of sequence `ordinal` (`FirstError`).
fn note_first(first: &FirstError, ordinal: u32, error: anyhow::Error) {
    let mut first = first.lock().expect("the error cell is not poisoned");
    if (first.as_ref()).is_none_or(|(smallest, _)| ordinal < *smallest) {
        *first = Some((ordinal, error));
    }
}

/// The error noted (`FirstError`), after the pass.
fn first_of(first: FirstError) -> Option<(u32, anyhow::Error)> {
    first.into_inner().expect("the error cell is not poisoned")
}

/// No NCBI counterpart: a sequence's or a subject's list at the hand-over in ordinal order, when its
/// decisions are the one-thread ones.
enum Settled<L> {
    List(L),
    /// A long one's chunks, which any thread merges and finishes (`ListFinish`).
    Apart(Vec<diag_spec::KeptChunk>),
}

/// No NCBI counterpart (scheduling only): the steps of the hand-over in ordinal order of the results of
/// the preliminary stage (`x_in_order::InOrder`): `settle` makes a result's decisions the one-thread
/// ones, `finish` gives the list of a long one's chunks, `save` passes a list on. A build without threads
/// has no long one whose chunks stay apart, and never finishes one.
#[cfg_attr(
    not(all(
        feature = "parallel",
        any(not(target_arch = "wasm32"), feature = "wasm-threads")
    )),
    allow(dead_code)
)]
struct ListSteps<S, F, V> {
    settle: S,
    finish: F,
    save: V,
}

impl<I, R, L, S, F, V> x_in_order::InOrder<I, R> for ListSteps<S, F, V>
where
    I: Copy,
    R: HasFinish,
    L: Default + Send,
    S: FnMut(I, R) -> Settled<L> + Send,
    F: Fn(I, Vec<diag_spec::KeptChunk>) -> L + Copy + Send + Sync,
    V: FnMut(I, L) + Send,
{
    type Settled = Settled<L>;
    type Finish = ListFinish<F>;

    fn finisher(&self) -> Self::Finish {
        ListFinish(self.finish)
    }

    #[inline]
    fn hand_over(&mut self, i: I, found: R) {
        let settled = (self.settle)(i, found);
        self.save(i, settled);
    }

    fn settle_next(&mut self, i: I, found: R) -> (Self::Settled, bool) {
        match (self.settle)(i, found) {
            Settled::Apart(chunks) if chunks.iter().all(|chunk| chunk.hits.is_empty()) => {
                (Settled::List(L::default()), false)
            }
            settled => {
                let open = matches!(settled, Settled::Apart(_));
                (settled, open)
            }
        }
    }

    #[inline]
    fn save(&mut self, i: I, settled: Self::Settled) {
        match settled {
            Settled::List(list) => (self.save)(i, list),
            Settled::Apart(_) => unreachable!("a long one is saved after its finish"),
        }
    }
}

/// Whether a result's list is made after the hand-over settled it (`Settled::Apart`).
#[cfg_attr(
    not(all(
        feature = "parallel",
        any(not(target_arch = "wasm32"), feature = "wasm-threads")
    )),
    allow(dead_code)
)]
trait HasFinish {
    fn has_finish(&self) -> bool;
}

impl HasFinish for DbSequence {
    fn has_finish(&self) -> bool {
        matches!(self.chunks, diag_spec::HandOver::Apart(_))
    }
}

/// A subject of a subject set.
impl<L> HasFinish for (L, diag_spec::HandOver) {
    fn has_finish(&self) -> bool {
        matches!(self.1, diag_spec::HandOver::Apart(_))
    }
}

/// The finish of `ListSteps`.
struct ListFinish<F>(F);

impl<I, R, L, F> x_in_order::Finish<I, R, Settled<L>> for ListFinish<F>
where
    R: HasFinish,
    F: Fn(I, Vec<diag_spec::KeptChunk>) -> L + Send + Sync,
{
    fn has_finish(&self, found: &R) -> bool {
        found.has_finish()
    }

    fn finish(&self, i: I, settled: &mut Settled<L>) {
        if let Settled::Apart(chunks) = settled {
            let chunks = std::mem::take(chunks);
            *settled = Settled::List((self.0)(i, chunks));
        }
    }
}

impl OrdinalOwner {
    fn new(window: i32) -> Self {
        Self {
            check: diag_spec::OrdinalCheck::new(window),
            state: None,
            bytes: Vec::new(),
            failed: false,
        }
    }

    /// The hand-over of a sequence whose search handed over `chunks`: a list of `None` when what it
    /// found stands (`HandOver::Later`, `OrdinalCheck::accepts`, or the second scan of
    /// `OrdinalCheck::search_again`); else what `search` gives on the one-thread table at the
    /// sequence's start. Of a long one its chunks, each with its one-thread list: `search` runs only
    /// where one of them does not pass, and searches only those (`OrdinalCheck::passes_apart`,
    /// `search_apart`). `search` gets the owner's scratch and block buffer; its error is
    /// returned.
    fn search_again<R>(
        &mut self,
        chunks: diag_spec::HandOver,
        batch: &PrelimBatch<'_>,
        new_state: impl FnOnce() -> SubjectState,
        mut search: impl FnMut(&mut SubjectState, &mut Vec<u8>) -> Result<R>,
    ) -> Result<Settled<Option<R>>> {
        fn table(state: &mut SubjectState) -> &mut super::DiagHashTable {
            &mut state.1.diag_hash
        }
        if let diag_spec::HandOver::Apart(mut apart) = chunks {
            if !self.check.passes_apart(&mut apart) {
                let state = self.state.get_or_insert_with(new_state);
                // (Its list stays empty: the chunks are in the table.)
                let search = |state: &mut SubjectState| search(state, &mut self.bytes).map(drop);
                (self.check).search_apart(&mut apart, state, table, search)?;
            }
            return Ok(Settled::Apart(apart.chunks));
        }
        let again = match self.check.accepts(chunks) {
            Ok(()) => Ok(None),
            Err(found) => self.check.search_again(
                found,
                self.state.get_or_insert_with(new_state),
                table,
                |counts| diag_spec::take_back(counts, batch.good_init_extends, batch),
                |state| search(state, &mut self.bytes),
            ),
        };
        again.map(Settled::List)
    }

    /// The preliminary HSPs of database sequence `ordinal` at its hand-over: those of its search,
    /// or those of its search again, or a long one's chunks (`search_again`; `search`, the stage's
    /// kernel). What is searched again is read again (`database::search_again`; of a long one that is
    /// its length, its last byte, its stored masks and the letters of the chunks that are searched
    /// again; with LOSAT_X_BNREAD=0 the whole sequence). Every sequence handed over is one that NCBI's scan reads, so what is
    /// counted again goes to the batch's count, to which the count of the sequence's block is added
    /// after the scan (`ScanEnd::counted`). An error of that read goes to `unread`.
    #[allow(clippy::too_many_arguments)]
    fn hand_over<F>(
        &mut self,
        ordinal: u32,
        found: DbSequence,
        database: &database::BlastnDatabase,
        batch: &PrelimBatch<'_>,
        unread: &FirstError,
        new_state: impl FnOnce() -> SubjectState,
        mut search: F,
    ) -> Settled<Vec<PrelimHit>>
    where
        F: FnMut(&mut SubjectState, u32, BlastnSubjectRef<'_>) -> Option<Vec<PrelimHit>>,
    {
        if self.failed {
            // After a read error the search fails: what follows reports nothing.
            return Settled::List(found.hits);
        }
        let again = self.search_again(found.chunks, batch, new_state, |state, bytes| {
            let extensions = batch.good_init_extends;
            database::search_again(database, ordinal, bytes, extensions, |subject| {
                search(state, ordinal, subject)
            })
        });
        match again {
            Ok(Settled::List(None)) => Settled::List(found.hits),
            Ok(Settled::List(Some(hits))) => Settled::List(hits.unwrap_or_default()),
            Ok(Settled::Apart(chunks)) => Settled::Apart(chunks),
            Err(read_error) => {
                self.failed = true;
                note_first(unread, ordinal, read_error);
                Settled::List(found.hits)
            }
        }
    }
}

/// The statistics of one subject (`search_query_batch`'s `subject_statistics`): each context's
/// cutoffs and effective search space for the subject's length with the given option spaces.
pub(super) type SubjectStatisticsFn<'a> =
    dyn Fn(usize, &[i64]) -> Result<(BatchCutoffs, Vec<i64>)> + Sync + 'a;

/// What a database's subjects read with the statistics of each subject (`DbStatistics::per_subject`):
/// their option spaces and the function of a subject's statistics. Built once per batch by
/// `search_query_batch`. The preliminary stage's own spaces and cutoffs where they are not the
/// setup's (a statistics' total of 0 or less) are the batch's (`PrelimBatch`), not these.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1434-1443 and
/// c++/src/algo/blast/core/blast_traceback.c:1598-1628 (cited at `stats::setup::subject_eff_lengths`):
/// once per subject, the preliminary stage reads the subject's own cutoffs and spaces, the
/// traceback the subject's hit-saving cutoffs and the setup's spaces.
pub(super) struct SpecialStatistics<'a> {
    /// The preliminary stage's option spaces.
    pub(super) option_spaces: &'a [i64],
    /// The traceback's own option spaces (`-searchsp`, which the memento gives it back).
    pub(super) traceback_option_spaces: &'a [i64],
    pub(super) subject_statistics: &'a SubjectStatisticsFn<'a>,
    /// The first overflow of a subject's search space by the subjects' order, which the batch returns
    /// after its passes.
    pub(super) subject_space_overflow: &'a crate::stats::setup::SubjectSpaceOverflow,
}

/// What the finish of a database sequence's HSP list in an `-ungapped` search reads besides the
/// batch (`SubjectPasses::x_ungapped_database_stage`), made once per preliminary pass by
/// `prelim_into`: the database, the fetch's exclusion of the sequences that the negative seqid list
/// keeps without a line, and the first error of the pass's fetches.
struct UngappedStage<'a> {
    database: &'a database::BlastnDatabase,
    excluded: Option<crate::algorithm::common::database::FetchExcluded<'a>>,
    /// The first error of unpacking a database sequence (`BlastnDatabase::with_blastna`) or of
    /// its fetch (`database::fetch_refusal`): the one of the smallest ordinal stays.
    error: FirstError,
}

/// What the passes over a batch's subjects read of the batch, built once by `search_query_batch`
/// (shared references and `Copy` values, so the struct is `Sync`: the passes run on the pool).
///
/// NCBI's preliminary stage keeps, for each query, the preliminary HSPs of at most
/// `prelim_hitlist_size` subjects (a split batch merges those of its query chunks), and
/// its traceback reads only those.
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1675-1681,1782-1786
/// A database has its own drivers of the two passes (`database::search_blocks`,
/// `database::traceback_listed`), with a scratch per worker made as the subject set's
/// parallel pass makes them.
pub(super) struct SubjectPasses<'a> {
    pub(super) args: &'a BlastnArgs,
    /// The subject set or the database.
    pub(super) subjects: SubjectSource<'a>,
    /// The values the preliminary and the traceback stage read (`search_subject` dispatches): the
    /// queries, their contexts, effective search spaces and cutoffs, and the LOSAT_TIMING counters
    /// among them.
    pub(super) prelim_batch: &'a PrelimBatch<'a>,
    pub(super) trace_batch: &'a TraceBatch<'a>,
    pub(super) any_valid_context: bool,
    /// The statistics of each subject of a database (`None` on the default path, whose subjects
    /// read the batches' cutoffs and spaces); `special_subject` searches with copies of the
    /// stage's batch that hold the subject's own.
    pub(super) special: Option<&'a SpecialStatistics<'a>>,
    /// The sizes of the preliminary and of the final hit lists.
    pub(super) prelim_hitlist_size: usize,
    pub(super) hitlist_size: usize,
    /// The algorithm of `-db_hard_mask`, whose masked letters the traceback and the ungapped
    /// re-evaluation of a database sequence read as 'B' (`database::mask_hard_letters`; decision H2).
    pub(super) db_hard_mask: Option<i32>,
    /// The batch's first fetch with `check_oid_exclusion` that read a header with a UTF8String
    /// where a VisibleString is expected (`QueryBatch::fetched_utf8`; the batch's one note, which
    /// `special_subject`'s copies share).
    pub(super) fetched_utf8: &'a crate::seqdb::Utf8Reads,
}

impl SubjectPasses<'_> {
    /// The records of a subject set (none for a database). Their count is the number of subjects that
    /// `search_subjects` searches in the preliminary pass (the traceback pass takes those with a kept HSP,
    /// `listed_prelim_hits`); their titles name the subjects in LOSAT's debug and trace lines (a database's sequences are "unknown" there).
    ///
    /// No NCBI counterpart: an accessor of LOSAT's subject set; NCBI reads each subject through a
    /// `BlastSeqSrc` (the loop of `BLAST_PreliminarySearchEngine` cited at the head of this module).
    fn subject_records(&self) -> &[FastaRecord] {
        self.subjects
            .prepared()
            .map_or(&[], |prepared| prepared.records)
    }

    /// One subject for one stage: the preliminary search (`prelim_source` is `None`: the subject's
    /// preliminary HSPs, `scan` the pass's values and tables) or the traceback of the HSPs the
    /// preliminary stage kept (`Some`: the subject's final HSPs). `state` is the worker's scratch;
    /// the cutoffs and spaces are the stage's batch's (`scan.batch`, `trace_batch`). Nothing is
    /// searched without a valid context.
    ///
    /// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1469-1470 (the subject's
    /// preliminary search) and c++/src/algo/blast/core/blast_traceback.c:1521,1632-1633 (its traceback)
    fn search_subject<const UNGAPPED: bool>(
        &self,
        s_idx: usize,
        subject: BlastnSubjectRef<'_>,
        state: &mut SubjectState,
        scan: Option<&ScanBatch<'_>>,
        prelim_source: Option<&Vec<PrelimHit>>,
    ) -> (Option<SubjectHits>, Vec<PrelimHit>) {
        let Self {
            any_valid_context,
            prelim_batch,
            trace_batch,
            ..
        } = *self;
        let (blastn_debug, blastn_trace_enabled) =
            (prelim_batch.blastn_debug, prelim_batch.blastn_trace_enabled);
        let (gap_scratch, subject_scratch) = state;
        // EXPERIMENT (LOSAT_X_BNUNITS): the subject's search, the level-1 item of every driver
        // (both arms of LOSAT_X_BNSTREAM, LOSAT_X_BNDBSTREAM and LOSAT_X_BNHANDANY, and the
        // serial loop), counts its thread busy. Scheduling only; no NCBI counterpart.
        let _x_busy = prelim_batch
            .x_idle
            .map(crate::utils::threading::XIdle::busy);
        // NCBI reference (598d8ae6): c++/src/algo/blast/api/local_blast.cpp:177-180
        // With no valid context, NCBI does not search.
        if !any_valid_context {
            return (None, Vec::new());
        }

        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:488-491
        let s_len_full = subject.length;
        // NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_hits.h:153-166
        // Made only for the debug and trace lines, which alone read it; in the lib tests also
        // for the tests' splits of LOSAT_X_BNUNITS, which find their subject by it
        // (`x_bnunits::test_split`).
        let s_id_trace = if blastn_debug || blastn_trace_enabled || cfg!(test) {
            self.subject_records().get(s_idx).map_or_else(
                || "unknown".to_string(),
                |record| subject_trace_id(record.title()),
            )
        } else {
            String::new()
        };
        let s_id = s_id_trace.as_str();

        // What both stages read of this call (`SubjectCtx`; the batch's values are the stage's
        // batch's: the batch's own, or `special_subject`'s copy).
        let subject_ctx = SubjectCtx {
            s_idx,
            s_id,
            s_len_full,
        };
        if let Some(kept) = prelim_source {
            // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_traceback.c:1521,1632-1633
            // The traceback of the HSPs that the preliminary stage kept
            // (`traceback_subject::traceback_subject`), on the subject's letters whole or in the
            // ranges of the HSPs (`traceback_subject::trace_record`).
            let trace = |subject: BlastnSubjectRef<'_>| {
                let mut subject_hits: Option<SubjectHits> = None;
                traceback_subject::traceback_subject::<UNGAPPED>(
                    trace_batch,
                    &subject_ctx,
                    subject,
                    kept,
                    gap_scratch,
                    subject_scratch,
                    &mut subject_hits,
                );
                subject_hits
            };
            let subject_hits = traceback_subject::trace_record::<UNGAPPED, _>(
                subject,
                kept,
                trace_batch.query_contexts,
                trace_batch.parallel_pool,
                trace,
            );
            (subject_hits, Vec::new())
        } else {
            // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1469-1470
            // The preliminary search of the subject (`prelim_subject::prelim_subject`).
            // The preliminary stage gives the subject's HSPs to the collector (`search_subjects`).
            (
                None,
                prelim_subject::prelim_subject::<UNGAPPED>(
                    scan.expect("the preliminary stage's calls pass the pass's values"),
                    &subject_ctx,
                    subject,
                    gap_scratch,
                    subject_scratch,
                ),
            )
        }
    }

    /// `search_subject` with the statistics of each subject (`special`): the subject's own cutoffs
    /// and spaces of the preliminary stage's option spaces, or, in the traceback, the subject's own
    /// cutoffs of the traceback's option spaces with the setup's spaces (the traceback batch's) for its
    /// e-values. The stage's batch is copied with them (`PrelimBatch` and the pass's `ScanBatch`, or
    /// `TraceBatch`), so the default path's batches keep the batch's values. The preliminary stage of
    /// an `-ungapped` search (`ungapped`) finishes the subject's list with the same copy
    /// (`x_ungapped_database_stage`), so the subject's own statistics are made once, here. An
    /// overflow of the subject's search space is noted (`subject_space_overflow`, LOSAT's refusal
    /// after the pass) and the subject has no HSPs. The callers call it apart
    /// (`stats::setup::apart`), so that the default path keeps its code.
    ///
    /// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1434-1443 and
    /// c++/src/algo/blast/core/blast_traceback.c:1598-1628 (cited at `stats::setup::subject_eff_lengths`)
    fn special_subject<const UNGAPPED: bool>(
        &self,
        s_idx: usize,
        subject: BlastnSubjectRef<'_>,
        state: &mut SubjectState,
        scan: Option<&ScanBatch<'_>>,
        prelim_source: Option<&Vec<PrelimHit>>,
        special: &SpecialStatistics<'_>,
        ungapped: Option<&UngappedStage<'_>>,
    ) -> (Option<SubjectHits>, Vec<PrelimHit>) {
        if !self.any_valid_context {
            return (None, Vec::new());
        }
        // An ungapped search has no traceback: the values of its preliminary stage stay
        // (blast_traceback.c:1526, `perform_traceback`).
        let traceback = prelim_source.is_some() && !UNGAPPED;
        let spaces = if traceback {
            special.traceback_option_spaces
        } else {
            special.option_spaces
        };
        let (cutoffs, subject_spaces) = match (special.subject_statistics)(subject.length, spaces) {
            Ok(statistics) => statistics,
            Err(error) => {
                if let Ok(overflow) = error.downcast::<crate::stats::setup::SearchSpaceOverflow>() {
                    special.subject_space_overflow.note(s_idx, overflow);
                }
                return (None, Vec::new());
            }
        };
        if prelim_source.is_some() {
            let trace_batch = TraceBatch {
                query_eff_searchsp: if traceback {
                    self.trace_batch.query_eff_searchsp
                } else {
                    &subject_spaces
                },
                cutoff_scores: &cutoffs.0,
                hit_saving_cutoff_scores: &cutoffs.1,
                ..*self.trace_batch
            };
            SubjectPasses {
                trace_batch: &trace_batch,
                ..*self
            }
            .search_subject::<UNGAPPED>(s_idx, subject, state, scan, prelim_source)
        } else {
            let prelim_batch = self.prelim_batch_of(&cutoffs, &subject_spaces);
            let scan = scan.map(|scan| ScanBatch {
                batch: &prelim_batch,
                cutoff_scores: &cutoffs.0,
                x_dropoff_scores: &cutoffs.2,
                reduced_cutoff_scores: &cutoffs.3,
                seed_batch: ScanBatch::seed_batch_of(scan.seed_bound, &cutoffs.2, &cutoffs.0),
                ..*scan
            });
            let passes = SubjectPasses {
                prelim_batch: &prelim_batch,
                ..*self
            };
            let mut found =
                passes.search_subject::<UNGAPPED>(s_idx, subject, state, scan.as_ref(), None);
            if let Some(stage) = ungapped {
                passes.x_ungapped_database_stage(
                    stage,
                    s_idx as u32,
                    subject,
                    &mut state.1.db_masks,
                    &mut found.1,
                );
            }
            found
        }
    }

    /// The batch's `PrelimBatch` with a subject's own cutoffs and spaces.
    fn prelim_batch_of<'b>(
        &'b self,
        cutoffs: &'b BatchCutoffs,
        subject_spaces: &'b [i64],
    ) -> PrelimBatch<'b> {
        PrelimBatch {
            query_eff_searchsp: subject_spaces,
            cutoff_scores: &cutoffs.0,
            hit_saving_cutoff_scores: &cutoffs.1,
            x_dropoff_scores: &cutoffs.2,
            reduced_cutoff_scores: &cutoffs.3,
            ..*self.prelim_batch
        }
    }

    /// The list of the long database sequence `ordinal` from its settled `chunks`: merged
    /// (`prelim_subject::merge_settled`), reaped and, in an `-ungapped` search (`ungapped`), finished,
    /// with the statistics of its search (`special_subject`'s where a sequence has its own). The
    /// sequence is read again where that reads more than the chunks' lists: its length, and for an
    /// `-ungapped` search its letters. An error of that read is returned.
    ///
    /// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:885-900,1480-1541
    fn finish_database_sequence<const UNGAPPED: bool>(
        &self,
        database: &database::BlastnDatabase,
        ungapped: Option<&UngappedStage<'_>>,
        ordinal: u32,
        chunks: Vec<diag_spec::KeptChunk>,
    ) -> Result<Vec<PrelimHit>> {
        let batch = self.prelim_batch;
        let mut hits = prelim_subject::merge_settled::<UNGAPPED>(batch, ordinal as usize, chunks);
        if hits.is_empty() {
            return Ok(hits);
        }
        if self.special.is_none() && ungapped.is_none() {
            prelim_subject::reap_prelim(batch, &mut hits);
            return Ok(hits);
        }
        let mut bytes = Vec::new();
        let extensions = batch.good_init_extends;
        database::search_again(database, ordinal, &mut bytes, extensions, |subject| {
            let mut finish = |passes: &SubjectPasses<'_>| {
                prelim_subject::finish_prelim::<UNGAPPED>(passes.prelim_batch, subject, &mut hits);
                if let Some(stage) = ungapped {
                    let masks = &mut crate::seqdb::MaskBlock::default();
                    passes.x_ungapped_database_stage(stage, ordinal, subject, masks, &mut hits);
                }
            };
            match self.special {
                None => finish(self),
                Some(special) => {
                    match (special.subject_statistics)(subject.length, special.option_spaces) {
                        Ok((cutoffs, spaces)) => finish(&SubjectPasses {
                            prelim_batch: &self.prelim_batch_of(&cutoffs, &spaces),
                            ..*self
                        }),
                        // (The search of the sequence noted it, and found nothing.)
                        Err(_) => hits.clear(),
                    }
                }
            }
        })?;
        Ok(hits)
    }

    /// One pass over the subjects in subject order: the preliminary stage gives each subject's
    /// preliminary HSPs (`kept` is `None`), or none where `bars` reject every one; the
    /// traceback saves the final HSPs of the kept preliminary HSPs in the final hit lists of
    /// `hitlist_size` subjects (`Blast_HSPResultsInsertHSPList`).
    /// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1409-1427
    /// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_traceback.c:1700-1707
    /// The traceback visits the subjects with a kept HSP alone (`kept`, by OID), as the database's
    /// does (`database::traceback_listed`) and as NCBI's reads the lists of its stream.
    /// Each subject's results go to `sink` in OID order, which fills the hit lists as NCBI's
    /// `Blast_HitListUpdate` does, one HSP list at a time. One thread hands each subject over as
    /// soon as it is searched, so only the HSPs the hit lists keep stay in memory. Two or more
    /// threads search all subjects of the batch and then hand them over, or, with
    /// `LOSAT_X_BNSTREAM`, hand each subject over in OID order while they search the next ones
    /// (with `LOSAT_X_BNHANDANY`, one of the threads hands over the results that are there; only
    /// that one waits for the others' last results); the hand-over searches a subject, or a chunk of
    /// a long one, again on the one-thread diagonal table when a worker's search of it made other
    /// decisions (`OrdinalOwner::search_again`), and any thread then merges the chunks of a long one
    /// (`ListSteps`).
    fn search_subjects<const UNGAPPED: bool>(
        &self,
        kept: Option<&[(u32, Vec<PrelimHit>)]>,
        scan: Option<&ScanBatch<'_>>,
        bars: Option<&HitListBars>,
        sink: &mut (dyn FnMut(usize, Option<SubjectHits>, Vec<PrelimHit>) + Send),
    ) {
        let use_parallel = self.prelim_batch.use_parallel;
        let new_state = || self.new_scratch();
        // The pass's items: every subject, or in the traceback those with a kept HSP.
        let num_items = kept.map_or_else(|| self.subject_records().len(), <[_]>::len);
        let subject_of = |item: usize| kept.map_or(item, |kept| kept[item].0 as usize);
        let mut sink = |item: usize, hits: Option<SubjectHits>, prelim: Vec<PrelimHit>| {
            sink(subject_of(item), hits, prelim);
        };
        let search_one = |state: &mut SubjectState, item: usize| {
            let s_idx = subject_of(item);
            self.search_subject::<UNGAPPED>(
                s_idx,
                self.subjects
                    .prepared()
                    .expect("the subjects of a subject set")
                    .subject(s_idx),
                state,
                scan,
                kept.map(|kept| &kept[item].1),
            )
        };
        if use_parallel {
            #[cfg(all(
                feature = "parallel",
                any(not(target_arch = "wasm32"), feature = "wasm-threads")
            ))]
            {
                // A worker of the parallel preliminary stage searches its subjects on a one-hit diagonal
                // hash without the history of the one-thread table, and the hand-over in subject order
                // makes each subject's decisions that table's (`OrdinalOwner::search_again`,
                // `diag_spec.rs`); the one-thread loop keeps its table from one subject to the next, as
                // NCBI's does. The diagonal array (queries of at most 8,000 letters), two-hit tables
                // (`diag_spec.rs`: a subject's scan ranges ascend) and the traceback pass (no scan)
                // give the same hits whatever came before.
                let unordered_hash =
                    scan.is_some_and(|scan| scan.window_size == 0 && !scan.use_array_indexing);
                let mut owner = OrdinalOwner::new(self.prelim_batch.window_size as i32);
                let new_worker_state = || {
                    let mut state = self.new_scratch();
                    if unordered_hash {
                        state.1.diag_hash.begin_spec();
                    }
                    state
                };
                // A worker's subject with what its search hands over (no chunks on a table with the
                // history). The first item of a scan pass is its first subject, which is searched on the
                // one-thread table, which is new (the traceback pass has no scan and no such table).
                let search_worker = |state: &mut SubjectState, item: usize| {
                    let known = item == 0 && state.1.diag_hash.begin_first();
                    let mut found = search_one(state, item);
                    if let Some(bars) = bars {
                        bars.drop_rejected(&mut found.1);
                    }
                    (found, state.1.diag_hash.hand_over(known))
                };
                // The hand-over in subject order: a subject whose chunks make other decisions than
                // the one-thread table's is searched again on that table; a long one's chunks are
                // then merged by any thread.
                let settle = |item: usize,
                              (found, chunks): (
                    (Option<SubjectHits>, Vec<PrelimHit>),
                    diag_spec::HandOver,
                )| {
                    let settled = owner
                        .search_again(
                            chunks,
                            self.prelim_batch,
                            || self.new_scratch(),
                            |state, _| Ok(search_one(state, item)),
                        )
                        .expect("the search of a subject in memory reports no error");
                    match settled {
                        Settled::List(again) => Settled::List(again.unwrap_or(found)),
                        Settled::Apart(chunks) => Settled::Apart(chunks),
                    }
                };
                let finish = |item: usize, chunks: Vec<diag_spec::KeptChunk>| {
                    let (batch, s_idx) = (self.prelim_batch, subject_of(item));
                    let mut prelim =
                        prelim_subject::merge_settled::<UNGAPPED>(batch, s_idx, chunks);
                    let prepared = self.subjects.prepared();
                    let subject = prepared.expect("a subject set").subject(s_idx);
                    if !prelim.is_empty() {
                        prelim_subject::finish_prelim::<UNGAPPED>(batch, subject, &mut prelim);
                    }
                    (None, prelim)
                };
                let save = |item: usize, (hits, prelim)| sink(item, hits, prelim);
                let mut hand_over = ListSteps {
                    settle,
                    finish,
                    save,
                };
                if x_bnstream() {
                    crate::utils::xreach::x_reach!("LOSAT_X_BNSTREAM", true);
                    let threads = self.prelim_batch.parallel_pool.threads().max(1);
                    let window = threads * X_BNSTREAM_SUBJECTS_PER_THREAD;
                    self.prelim_batch.parallel_pool.install(|| {
                        // `assist` false: the `LOSAT_X_BNHANDANY=0` loop's owner and helpers run
                        // pending jobs only with the batch's registry (EXPERIMENT
                        // LOSAT_X_BNUNITS, stage D1); with LOSAT_X_BNHANDANY every thread that
                        // waits runs pending jobs, as on the `-db` path, and with the registry
                        // also before it claims a subject while a subject's chunk claims are
                        // open (`x_bnunits::XUnits::claims_open`).
                        x_bnstream::search_in_order(
                            num_items,
                            window,
                            false,
                            self.prelim_batch.x_units,
                            &new_worker_state,
                            &search_worker,
                            &mut hand_over,
                        )
                    });
                } else {
                    let results: Vec<_> = self.prelim_batch.parallel_pool.install(|| {
                        (0..num_items)
                            .into_par_iter()
                            .map_init(new_worker_state, search_worker)
                            .collect()
                    });
                    (self.prelim_batch.parallel_pool)
                        .install(|| x_bnstream::hand_over_all(results, &mut hand_over));
                }
            }
            #[cfg(any(
                not(feature = "parallel"),
                all(target_arch = "wasm32", not(feature = "wasm-threads"))
            ))]
            {
                let _ = bars;
                unreachable!("use_parallel is false when parallel threads are disabled");
            }
        } else {
            if x_bnstream() {
                crate::utils::xreach::x_reach!("LOSAT_X_BNSTREAM", false);
                // No driver (one thread, one subject, or LOSAT_X_BNFEWSUBJ's serial subjects):
                // this thread hands each subject over itself, with no owner and no other thread.
                // Only a run that records reads the switch here.
                #[cfg(all(
                    feature = "parallel",
                    any(not(target_arch = "wasm32"), feature = "wasm-threads")
                ))]
                if crate::utils::xreach::recording() && x_bnstream::x_bn_hand_any() {
                    crate::utils::xreach::x_reach!("LOSAT_X_BNHANDANY", false);
                }
            }
            let mut state = new_state();
            for item in 0..num_items {
                let (hits, prelim) = search_one(&mut state, item);
                sink(item, hits, prelim);
            }
        }
    }

    /// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:991-1041
    fn new_scratch(&self) -> SubjectState {
        (
            GapAlignScratch::new(),
            SubjectScratch::new(
                self.prelim_batch.offset_array_size,
                self.prelim_batch.window_size,
            ),
        )
    }

    /// An ungapped (`-ungapped`) search only (the other instance never calls it): the reap of a subject's
    /// HSP list by the query coverage, made as the HSPs are given to the collector (it takes nothing of
    /// the subject), the last step of the finish that NCBI's preliminary stage makes of an ungapped list.
    ///
    /// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1538
    fn x_ungapped_query_coverage(&self, hits: &mut Vec<PrelimHit>) {
        ungapped_reap_query_coverage(
            hits,
            self.args.qcov_hsp_perc.unwrap_or(0.0),
            |context_idx| self.prelim_batch.query_contexts[context_idx].len,
        );
    }

    /// The finish of a database sequence's HSP list in an `-ungapped` search (the other instance never
    /// calls it), when its HSP list is not empty only: a sequence that the fetch excludes
    /// (`stage.excluded`) loses its HSPs unread; any other is unpacked (BLASTNA), where its HSPs lie
    /// (`ungapped_subject_stage`, whose units of a long one run on the pool), from the block that
    /// it was searched in, or from the files where the block holds a part of it only
    /// (`subject.block`, `BlastnDatabase::with_blastna`; `masks` holds the masks of that block), and
    /// its HSPs are re-evaluated there with the word cutoffs and spaces it was searched with
    /// (`self.prelim_batch`: the batch's, or `special_subject`'s copy with the subject's own). A read
    /// error, or a header that the fetch cannot read (`database::fetch_refusal`), goes to
    /// `stage.error` (the one of the smallest ordinal stays) and the sequence has no HSPs.
    ///
    /// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1480,1490-1493
    /// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:2651-2665
    fn x_ungapped_database_stage(
        &self,
        stage: &UngappedStage<'_>,
        ordinal: u32,
        subject: BlastnSubjectRef<'_>,
        masks: &mut crate::seqdb::MaskBlock,
        hits: &mut Vec<PrelimHit>,
    ) {
        // The preliminary stage's word cutoffs and spaces (`Blast_HSPListReevaluateUngapped` and the
        // e-values of an ungapped search, blast_engine.c:1492-1497).
        let batch = self.prelim_batch;
        let &PrelimBatch {
            encoded_query_concat_blastna,
            encoded_query_concat_nomask,
            score_matrix,
            prelim_reap,
            percent_identity,
            cutoff_scores,
            parallel_pool,
            ..
        } = batch;
        if hits.is_empty() {
            return;
        }
        let excluded = match stage.excluded.as_ref() {
            Some(excluded) => excluded
                .excludes(ordinal)
                .map_err(|error| database::fetch_refusal(stage.database, (ordinal, error), true)),
            None => Ok(false),
        };
        let finished = excluded.and_then(|excluded| {
            if excluded {
                hits.clear();
                return Ok(());
            }
            let Some(block) = subject.block else {
                anyhow::bail!(
                    "LOSAT internal error: database sequence {ordinal} was searched without its block"
                );
            };
            stage
                .database
                .with_blastna(block, ordinal, self.db_hard_mask, masks, |letters| {
                    ungapped_subject_stage(
                        hits,
                        letters.length(),
                        &|from, to, out: &mut [u8]| letters.read(from, to, out),
                        parallel_pool,
                        encoded_query_concat_blastna,
                        encoded_query_concat_nomask,
                        score_matrix,
                        cutoff_scores,
                        percent_identity,
                        |prelim| batch.evalue_of(prelim),
                        prelim_reap,
                    )?;
                    self.x_ungapped_query_coverage(hits);
                    Ok(())
                })
        });
        if let Err(error) = finished {
            hits.clear();
            note_first(&stage.error, ordinal, error);
        }
    }

    /// The preliminary pass of the batch: the lists of `split_prelim_lists` (a split batch's query chunks
    /// searched before), else the HSPs of every subject, in the order of their ordinal ids, into the
    /// preliminary hit lists of `prelim_hitlist_size` subjects per query; with several threads, a
    /// subject whose every HSP the full hit lists will reject is dropped before (`HitListBars`). With `-culling_limit` NCBI's
    /// culling writer takes the place of the HSP collector, with `-best_hit_*` its best hit writer. A database's read error is returned as it is
    /// (the caller reports it with `database_search_error`). With a valid context it first makes the
    /// search's first request of OIDs (`request_search_oids`), also for a split batch, whose chunks
    /// made it.
    ///
    /// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1674-1679 (the preliminary search
    /// of a batch in `Blast_RunPreliminarySearchWithInterrupt`, into the batch's HSP stream)
    /// NCBI reference (598d8ae6): c++/src/algo/blast/api/setup_factory.cpp:351-357 (the stream's writer
    /// without a filtering option: the HSP collector, `PrelimHitCollector` here; `-culling_limit` chooses
    /// the culling writer in the body below, and `-best_hit_overhang` / `-best_hit_score_edge` the best
    /// hit writer)
    pub(super) fn prelim_pass<const UNGAPPED: bool>(
        &self,
        split_prelim_lists: Option<PrelimHitLists>,
        lookup_tables: &LookupTables,
    ) -> Result<PrelimHitLists> {
        if self.any_valid_context {
            super::request_search_oids(self.subjects);
        }
        if let Some(lists) = split_prelim_lists {
            return Ok(lists);
        }
        // `-culling_limit`: NCBI's culling writer takes the place of the HSP collector
        // (`BlastHSPWriter` of `CreateHspWriter`), for a batch and for a query chunk alike
        // (a chunk's queries are its parts, so the lengths are the chunk's). Chosen once;
        // the default `else` arm below is unchanged.
        // NCBI reference (598d8ae6): c++/src/algo/blast/api/setup_factory.cpp:318-342
        if self.args.culling_limit_value() > 0 {
            let mut writer = culling::PrelimCulling::new(
                self.prelim_batch.query_lengths,
                self.prelim_hitlist_size,
                self.args.culling_limit_value(),
            );
            self.prelim_into::<UNGAPPED, _>(lookup_tables, None, &mut |oid, prelim| {
                writer.add(oid, prelim)
            })?;
            Ok(writer.finish())
        } else if let Some(params) = self.args.best_hit() {
            // `-best_hit_overhang` / `-best_hit_score_edge`: NCBI's best hit writer, in the same
            // place, with the overhang of the preliminary stage (0).
            // NCBI reference (598d8ae6): c++/src/algo/blast/api/setup_factory.cpp:305-329
            let mut writer = besthit::PrelimBestHit::new(
                self.prelim_batch.query_lengths,
                self.prelim_hitlist_size,
                params,
            );
            self.prelim_into::<UNGAPPED, _>(lookup_tables, None, &mut |oid, prelim| {
                writer.add(oid, prelim)
            })?;
            Ok(writer.finish())
        } else {
            let num_queries = self.prelim_batch.queries.len();
            let bars = self
                .prelim_batch
                .use_parallel
                .then(|| HitListBars::new(num_queries));
            let mut collector =
                PrelimHitCollector::new(num_queries, self.prelim_hitlist_size, bars.as_ref());
            self.prelim_into::<UNGAPPED, _>(lookup_tables, bars.as_ref(), &mut |oid, prelim| {
                collector.add(oid, prelim)
            })?;
            Ok(collector.hit_lists)
        }
    }

    /// The preliminary search of every subject, each subject's HSPs (with `-ungapped`, finished) given to
    /// `sink` in the order of the subjects' ids: a subject set's by `search_subjects`, a database's by
    /// `database::search_blocks` (one instance of it for each sink, each `UNGAPPED` and each kernel: the
    /// batch's statistics, or the statistics of each subject apart, `special_subject`, chosen once per
    /// call). The subject set's and the database's drivers are the same for the HSP collector and the
    /// culling writer. A subject whose every HSP `bars` reject does not come to `sink`, but for the two
    /// cases in the header of `hit_list_bars.rs`.
    ///
    /// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1409-1413 (the loop on the subjects,
    /// which `search_subjects` and `database::search_blocks` replace)
    fn prelim_into<const UNGAPPED: bool, M: FnMut(usize, Vec<PrelimHit>) + Send>(
        &self,
        lookup_tables: &LookupTables,
        bars: Option<&HitListBars>,
        sink: &mut M,
    ) -> Result<()> {
        // What the preliminary search of every subject and chunk of the batch reads besides
        // `PrelimBatch`: its lookup tables (`ScanBatch`) and the bound of its seeds, built once for
        // the pass.
        let seed_bound = ScanBatch::seed_bound_of(self.prelim_batch, lookup_tables);
        let scan = ScanBatch::new(self.prelim_batch, lookup_tables, seed_bound.as_ref());
        match self.subjects {
            SubjectSource::Prepared(_) => {
                self.search_subjects::<UNGAPPED>(
                    None,
                    Some(&scan),
                    bars,
                    &mut |oid, _, mut prelim| {
                        if UNGAPPED {
                            self.x_ungapped_query_coverage(&mut prelim);
                        }
                        sink(oid, prelim)
                    },
                );
                Ok(())
            }
            SubjectSource::Database(database) => {
                // The subjects come one at a time in the order of their ordinal ids
                // (`database::search_blocks`), as the subject set's come in OID order.
                // NCBI reference (598d8ae6): c++/src/algo/blast/api/local_blast.cpp:177-180
                // With no valid context NCBI does not search, and reads no sequence.
                if !self.any_valid_context {
                    return Ok(());
                }
                let parallel_pool = self.prelim_batch.parallel_pool;
                // (the sequences one after another on this thread's table: `ScanBatch::one_table`)
                let use_parallel = self.prelim_batch.use_parallel && !scan.one_table;
                // A worker of the parallel stage searches its sequences on a one-hit diagonal
                // hash without the history of the one-thread table, and the hand-over in ordinal
                // order makes each sequence's decisions that table's (`OrdinalOwner::hand_over`,
                // `diag_spec.rs`); the one-thread loop keeps its table from one sequence to the
                // next, as NCBI's does. The diagonal array (queries of at most 8,000 letters) and
                // two-hit tables give the same hits whatever came before (`diag_spec.rs`); the
                // two-hit searches where they would not have no workers (`ScanBatch::one_table`).
                let unordered_hash = scan.window_size == 0 && !scan.use_array_indexing;
                let mut owner = OrdinalOwner::new(self.prelim_batch.window_size as i32);
                // The first sequence that the hand-over or a finish could not read again.
                let unread = FirstError::default();
                let new_scratch = |used: database::ScratchUse| {
                    let mut state = self.new_scratch();
                    if unordered_hash && used == database::ScratchUse::Worker {
                        state.1.diag_hash.begin_spec();
                    }
                    state
                };
                // The first sequence is searched on the one-thread table, which is new
                // (`diag_spec.rs`), unless the database index leaves it out: no search of it runs.
                let is_first = |ordinal: u32| {
                    ordinal == 0
                        && self
                            .prelim_batch
                            .mb_index
                            .is_none_or(|index| index.has_seeds(ordinal))
                };
                // An ungapped search finishes each sequence's HSP list after its search, on the
                // passes it was searched with (`x_ungapped_database_stage`, the default kernel's
                // or `special_subject`'s).
                let ungapped = UNGAPPED.then(|| UngappedStage {
                    database,
                    excluded: database::fetch_excluded(database),
                    error: std::sync::Mutex::new(None),
                });
                // NCBI's search ends where the MegaBLAST database index throws, and searches no
                // sequence from there on (`IndexSeeds::failure`).
                let end = self
                    .prelim_batch
                    .mb_index
                    .map_or(u32::MAX, |index| index.end());
                // The database's blocks with the kernel `$search` (a subject's search, given
                // its ordinal, its sequence and the worker's scratch), written into the blocks'
                // callback, so that the callback captures what the kernel reads and no closure
                // of it (one load less per subject).
                // The hand-over searches a sequence again with the same kernel
                // (`OrdinalOwner::hand_over`).
                macro_rules! database_prelim_blocks {
                    (|$ordinal:ident, $subject:ident, $state:ident| $search:expr) => {
                        database::search_blocks(
                            database,
                            end,
                            parallel_pool,
                            use_parallel,
                            &new_scratch,
                            &database::block_kernel(
                                // (Always inline: it runs once per sequence.)
                                #[inline(always)]
                                |$state: &mut SubjectState,
                                 $ordinal: u32,
                                 $subject: BlastnSubjectRef<'_>| {
                                    // A table with the history (a one-thread search's), a two-hit
                                    // one and the diagonal array hand nothing over: this test is
                                    // all their search pays here for the hand-over's checks.
                                    if !$state.1.diag_hash.is_spec() {
                                        let (_, mut prelim_hits) = $search;
                                        if let Some(bars) = bars {
                                            bars.drop_rejected(&mut prelim_hits);
                                        }
                                        return DbSequence::of_ordinal(prelim_hits);
                                    }
                                    let known =
                                        is_first($ordinal) && $state.1.diag_hash.begin_first();
                                    let (_, mut prelim_hits) = $search;
                                    if let Some(bars) = bars {
                                        bars.drop_rejected(&mut prelim_hits);
                                    }
                                    DbSequence::of_worker(prelim_hits, &mut $state.1, known)
                                },
                            ),
                            &mut ListSteps {
                                settle: |ordinal: u32, found: DbSequence| {
                                    owner.hand_over(
                                        ordinal,
                                        found,
                                        database,
                                        self.prelim_batch,
                                        &unread,
                                        || self.new_scratch(),
                                        |$state: &mut SubjectState,
                                         $ordinal: u32,
                                         $subject: BlastnSubjectRef<'_>| {
                                            let (_, prelim_hits) = $search;
                                            Some(prelim_hits)
                                        },
                                    )
                                },
                                finish: |ordinal: u32, chunks| {
                                    let stage = ungapped.as_ref();
                                    (self.finish_database_sequence::<UNGAPPED>(
                                        database, stage, ordinal, chunks,
                                    ))
                                    .unwrap_or_else(|error| {
                                        note_first(&unread, ordinal, error);
                                        Vec::new()
                                    })
                                },
                                save: |ordinal: u32, hits: Vec<PrelimHit>| {
                                    if !hits.is_empty() {
                                        sink(ordinal as usize, hits);
                                    }
                                },
                            },
                        )
                    };
                }
                // The kernel, chosen once per call: the batch's statistics, the same with the
                // finish of each list of an ungapped search, or the statistics of each subject
                // apart (`special_subject`, which finishes on its copy of the batch). With a
                // MegaBLAST database index, one kernel that searches only the sequences with
                // seeds and chooses among those for each.
                let searched = match (self.prelim_batch.mb_index, self.special, ungapped.as_ref()) {
                    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1420-1423
                    // NCBI neither reads nor searches a sequence that has no seeds in the index.
                    (Some(index), special, stage) => {
                        database_prelim_blocks!(|ordinal, subject, state| {
                            if !index.has_seeds(ordinal) {
                                return None;
                            }
                            match (special, stage) {
                                (None, None) => self.search_subject::<UNGAPPED>(
                                    ordinal as usize,
                                    subject,
                                    state,
                                    Some(&scan),
                                    None,
                                ),
                                (None, Some(stage)) => {
                                    let mut found = self.search_subject::<UNGAPPED>(
                                        ordinal as usize,
                                        subject,
                                        state,
                                        Some(&scan),
                                        None,
                                    );
                                    self.x_ungapped_database_stage(
                                        stage,
                                        ordinal,
                                        subject,
                                        &mut state.1.db_masks,
                                        &mut found.1,
                                    );
                                    found
                                }
                                (Some(special), stage) => crate::stats::setup::apart(|| {
                                    self.special_subject::<UNGAPPED>(
                                        ordinal as usize,
                                        subject,
                                        state,
                                        Some(&scan),
                                        None,
                                        special,
                                        stage,
                                    )
                                }),
                            }
                        })
                    }
                    (None, None, None) => {
                        database_prelim_blocks!(|ordinal, subject, state| self
                            .search_subject::<UNGAPPED>(
                                ordinal as usize,
                                subject,
                                state,
                                Some(&scan),
                                None
                            ))
                    }
                    (None, None, Some(stage)) => {
                        database_prelim_blocks!(|ordinal, subject, state| {
                            let mut found = self.search_subject::<UNGAPPED>(
                                ordinal as usize,
                                subject,
                                state,
                                Some(&scan),
                                None,
                            );
                            self.x_ungapped_database_stage(
                                stage,
                                ordinal,
                                subject,
                                &mut state.1.db_masks,
                                &mut found.1,
                            );
                            found
                        })
                    }
                    (None, Some(special), stage) => {
                        database_prelim_blocks!(|ordinal, subject, state| {
                            crate::stats::setup::apart(|| {
                                self.special_subject::<UNGAPPED>(
                                    ordinal as usize,
                                    subject,
                                    state,
                                    Some(&scan),
                                    None,
                                    special,
                                    stage,
                                )
                            })
                        })
                    }
                };
                // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbimpl.cpp:339-344,699-707
                // Where a negative length stopped the scan, only LOSAT's threads searched the
                // sequences from `end` on (`ScanEnd`): nothing that their search noted counts, not
                // a hit (`ScanEnd::counted`), a refusal, an error or a read.
                let scanned = searched?;
                // (after the blocks' errors)
                if let Some((_, error)) = first_of(unread) {
                    return Err(error);
                }
                let end = scanned.stopped_at;
                self.prelim_batch
                    .good_init_extends
                    .fetch_add(scanned.counted, std::sync::atomic::Ordering::Relaxed);
                if let Some(end) = end {
                    drop_errors_from(self.prelim_batch.db_mask_error, end);
                    if let Some(index) = self.prelim_batch.mb_index {
                        index.stopped_at(end);
                    }
                    if let Some(special) = self.special {
                        special.subject_space_overflow.drop_from(end);
                    }
                }
                let Some(stage) = ungapped else {
                    return Ok(());
                };
                // The re-evaluation's fetches read every sequence with HSPs, in the order of
                // the subject loop: the first that took a UTF8String for a VisibleString
                // (`FetchExcluded::excludes`) is the batch's first read of one.
                if let Some(at) = stage
                    .excluded
                    .as_ref()
                    .and_then(|excluded| excluded.take_utf8(end))
                {
                    self.fetched_utf8.note(0, at);
                }
                // An ungapped search's first error of unpacking a sequence, after the
                // blocks' own.
                match first_of(stage.error) {
                    Some((ordinal, error)) if end.is_none_or(|end| ordinal < end) => Err(error),
                    _ => Ok(()),
                }
            }
        }
    }

    /// The traceback pass of the batch: the final HSPs of the HSPs the preliminary pass kept
    /// (`prelim_lists`), in the final hit lists of `hitlist_size` subjects per query. A database's read
    /// error is returned as it is (the caller reports it with `database_search_error`).
    ///
    /// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_traceback.c:1700-1707
    pub(super) fn traceback_pass<const UNGAPPED: bool>(
        &self,
        prelim_lists: PrelimHitLists,
    ) -> Result<Vec<Option<BlastnHitList>>> {
        // EXPERIMENT (LOSAT_X_BNUNITS): the seed stages have ended, so their scratches are freed
        // here, as the subject scratches are at the end of the preliminary pass (memory placement
        // only; no NCBI counterpart).
        if let Some(units) = self.prelim_batch.x_units {
            units.folds.clear();
        }
        let (queries_ref, hitlist_size) = (self.prelim_batch.queries, self.hitlist_size);
        match self.subjects {
            SubjectSource::Prepared(_) => {
                let kept = listed_prelim_hits(prelim_lists);
                let mut hit_lists: Vec<Option<BlastnHitList>> =
                    Vec::with_capacity(queries_ref.len());
                hit_lists.resize_with(queries_ref.len(), || None);
                let mut scratch = XQuerySlots::default();
                self.search_subjects::<UNGAPPED>(Some(&kept), None, None, &mut |_, hits, _| {
                    if let Some(hits) = hits {
                        update_hitlists_with_subject_hits(
                            &mut hit_lists,
                            hits,
                            hitlist_size,
                            &mut scratch,
                        );
                    }
                });
                Ok(hit_lists)
            }
            SubjectSource::Database(database) => {
                let (parallel_pool, use_parallel) = (
                    self.prelim_batch.parallel_pool,
                    self.prelim_batch.use_parallel,
                );
                let new_scratch = || self.new_scratch();
                let mut listed = listed_prelim_hits(prelim_lists);
                // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_traceback.c:1567-1577
                // The gapped traceback's fetch excludes a listed sequence that the negative
                // seqid list keeps without a line (`database::fetch_excluded`): the lists of
                // every query on it leave before the final hit lists (an `-ungapped` search
                // fetches nothing here; its re-evaluation excluded them, `prelim_pass`).
                if !UNGAPPED {
                    if let Some(excluded) = database::fetch_excluded(database) {
                        let fetched = excluded
                            .retain(&mut listed, |(ordinal, _)| Some(*ordinal))
                            .map_err(|failed| database::fetch_refusal(database, failed, false))?;
                        // The traceback fetches every listed sequence (its first read of a
                        // UTF8String header: `FetchedUtf8::traceback_first`).
                        if let Some(ordinal) =
                            crate::algorithm::common::database::FetchedUtf8::traceback_first(
                                &fetched,
                            )
                        {
                            excluded.note_fetched(self.fetched_utf8, ordinal);
                        }
                    }
                }
                let found = database::traceback_listed(
                    database,
                    !UNGAPPED,
                    self.db_hard_mask,
                    parallel_pool,
                    use_parallel,
                    listed,
                    &new_scratch,
                    &|state: &mut SubjectState,
                      ordinal: u32,
                      subject: BlastnSubjectRef<'_>,
                      kept: &Vec<PrelimHit>| {
                        // One test per listed subject (a subject with HSPs): the batch's statistics
                        // (`TraceBatch`), or the statistics of each subject apart (`special_subject`).
                        let (mut subject_hits, _) = match self.special {
                            None => self.search_subject::<UNGAPPED>(
                                ordinal as usize,
                                subject,
                                state,
                                None,
                                Some(kept),
                            ),
                            Some(special) => crate::stats::setup::apart(|| {
                                self.special_subject::<UNGAPPED>(
                                    ordinal as usize,
                                    subject,
                                    state,
                                    None,
                                    Some(kept),
                                    special,
                                    None,
                                )
                            }),
                        };
                        // Every listed sequence's lists are kept until the last one is traced
                        // (`found` below), so each keeps only its length (`SubjectHits::fit`). A
                        // subject set's lists go to the hit lists at once (`search_subjects` above),
                        // whose copies and `update_hitlists_with_subject_hits` hold their counts.
                        if let Some(hits) = subject_hits.as_mut() {
                            hits.fit();
                        }
                        subject_hits
                    },
                    &|kept: &Vec<PrelimHit>| {
                        kept.iter()
                            .map(|hit| (hit.prelim_ss, hit.prelim_se))
                            .collect()
                    },
                    // EXPERIMENT (LOSAT_X_BNTBRANGE): what the alignment of each kept HSP can
                    // read: what the buffer of a sequence decoded in ranges holds, and the ranges of
                    // the second trace of one whose first trace met a fence.
                    &|kept: &Vec<PrelimHit>, length: usize| {
                        let contexts = self.trace_batch.query_contexts;
                        traceback_subject::x_read_spans(kept, contexts, length).collect()
                    },
                    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_traceback.c:1640-1688
                    // NCBI's batch of a sequence: one list per query, traced from the last
                    // query to the first, each in the order kept.
                    &|kept: &Vec<PrelimHit>| {
                        let mut by_query: std::collections::BTreeMap<u32, Vec<PrelimHit>> =
                            std::collections::BTreeMap::new();
                        for hit in kept {
                            by_query.entry(hit.query_idx).or_default().push(hit.clone());
                        }
                        by_query.into_values().rev().collect()
                    },
                )?;
                // The final HSPs of the listed sequences in the order of their ordinal ids, as
                // the subject set's traceback saves those of its subjects
                // (`Blast_HSPResultsInsertHSPList`, `search_subjects`).
                let mut hit_lists: Vec<Option<BlastnHitList>> =
                    Vec::with_capacity(queries_ref.len());
                hit_lists.resize_with(queries_ref.len(), || None);
                let mut scratch = XQuerySlots::default();
                for hits in found {
                    update_hitlists_with_subject_hits(
                        &mut hit_lists,
                        hits,
                        hitlist_size,
                        &mut scratch,
                    );
                }
                Ok(hit_lists)
            }
        }
    }
}

#[cfg(all(
    test,
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
#[path = "subject_passes_tests.rs"]
mod tests;
