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
use super::calculate_blastn_context_statistics;
use super::prelim_subject::{self, drop_errors_from, PrelimBatch, ScanBatch};
use super::traceback_subject::{self, TraceBatch};
#[cfg(all(
    feature = "parallel",
    any(not(target_arch = "wasm32"), feature = "wasm-threads")
))]
use super::X_BNSTREAM_SUBJECTS_PER_THREAD;
use super::{
    besthit, culling, database, diag_spec, listed_prelim_hits, prelim_hits_by_subject,
    ungapped_reap_query_coverage, ungapped_subject_stage, update_hitlists_with_subject_hits,
    x_bnstream, x_few_subj, BlastnArgs, BlastnHitList, BlastnSubjectRef, FastaRecord,
    GapAlignScratch, LookupTables, PrelimHit, PrelimHitCollector, PrelimHitLists, SubjectCtx,
    SubjectHits, SubjectScratch, SubjectSource, XQuerySlots,
};
use crate::algorithm::blastn::coordination::subject_trace_id;
use crate::algorithm::blastn::x_ungap_count::SeedBound;
use crate::algorithm::common::database::ScanEnd;
use anyhow::Result;
use std::sync::Arc;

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
    /// The HSPs of a sequence searched on a table that hands nothing over (every one that is not a
    /// `begin_worker` table: the one-thread table, a two-hit table, the diagonal array); nothing
    /// when it has none.
    #[inline(always)]
    fn of_ordinal(hits: Vec<PrelimHit>) -> Option<Self> {
        (!hits.is_empty()).then_some(Self {
            hits,
            chunks: diag_spec::HandOver::Nothing,
        })
    }

    /// The HSPs of a sequence searched on a worker's table (`begin_worker`) and what its search on
    /// `scratch` hands over (`known`: `begin_first` gave its table); nothing when it has no HSP and
    /// its chunks pass with any lengths, as it then changes no hit list and its chunks come with a
    /// later record (`DiagHashTable::hand_over_kept`).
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
    /// The check of each sequence, shared with the workers' tables (`DiagHashTable::take_over`).
    handed_over: Arc<diag_spec::HandedOver>,
    /// The scratch a sequence is searched again on, made at the first one.
    state: Option<SubjectState>,
    /// Its block buffer (a database's sequences are read again).
    bytes: Vec<u8>,
    /// The first sequence that could not be read again.
    error: Option<anyhow::Error>,
}

impl OrdinalOwner {
    fn new(window: i32) -> Self {
        Self {
            handed_over: Arc::new(diag_spec::HandedOver::new(window)),
            state: None,
            bytes: Vec::new(),
            error: None,
        }
    }

    /// The hand-over of sequence `ordinal`, whose search handed over `chunks`: `None` when what it
    /// found stands (`HandOver::Later`, `OrdinalCheck::accepts`, or the second scan of
    /// `OrdinalCheck::search_again`); else what `search` gives on the one-thread table at the
    /// sequence's start. `search` gets the owner's scratch and block buffer; its error is returned.
    fn search_again<R>(
        &mut self,
        ordinal: usize,
        chunks: diag_spec::HandOver,
        batch: &PrelimBatch<'_>,
        new_state: impl FnOnce() -> SubjectState,
        mut search: impl FnMut(&mut SubjectState, &mut Vec<u8>) -> Result<R>,
    ) -> Result<Option<R>> {
        if matches!(chunks, diag_spec::HandOver::Later) {
            return Ok(None);
        }
        let mut check = self.handed_over.check();
        let again = match check.accepts(chunks) {
            Ok(()) => None,
            Err(found) => check.search_again(
                found,
                self.state.get_or_insert_with(new_state),
                |state| &mut state.1.diag_hash,
                |counts| diag_spec::take_back(counts, batch.good_init_extends, batch),
                |state| search(state, &mut self.bytes),
            )?,
        };
        drop(check);
        self.handed_over.done(ordinal);
        Ok(again)
    }

    /// The preliminary HSPs of database sequence `ordinal` at its hand-over: those of its search,
    /// or those of its search again (`search_again`; `search`, the stage's kernel) on the sequence
    /// read again (`database::search_again`). Every sequence handed over is one that NCBI's scan
    /// reads, so what is counted again goes to the batch's count, to which the count of the
    /// sequence's block is added after the scan (`ScanEnd::counted`).
    fn hand_over<F>(
        &mut self,
        ordinal: u32,
        found: DbSequence,
        database: &database::BlastnDatabase,
        batch: &PrelimBatch<'_>,
        new_state: impl FnOnce() -> SubjectState,
        mut search: F,
    ) -> Vec<PrelimHit>
    where
        F: FnMut(&mut SubjectState, u32, BlastnSubjectRef<'_>) -> Option<Vec<PrelimHit>>,
    {
        if self.error.is_some() {
            // After a read error the search fails: what follows reports nothing.
            return found.hits;
        }
        let again = self.search_again(
            ordinal as usize,
            found.chunks,
            batch,
            new_state,
            |state, bytes| {
                let extensions = batch.good_init_extends;
                database::search_again(database, ordinal, bytes, extensions, |subject| {
                    search(state, ordinal, subject)
                })
            },
        );
        match again {
            Ok(None) => found.hits,
            Ok(Some(hits)) => hits.unwrap_or_default(),
            Err(read_error) => {
                self.error = Some(read_error);
                found.hits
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
    error: std::sync::Mutex<Option<(u32, anyhow::Error)>>,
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
    /// EXPERIMENT (LOSAT_X_BNFEWSUBJ): the subjects that the preliminary pass searches alone
    /// (ascending ordinal ids, `x_few_subj.rs`), each a segment of its own between those of the
    /// pool's tasks, and the query group tasks of their search (`alone_batch`). Empty where
    /// the batch's subjects are one segment: the ordinary search.
    pub(super) x_alone: &'a [usize],
    pub(super) x_qgroup_alone: bool,
}

/// No NCBI counterpart (scheduling only): what every segment of a database's preliminary pass
/// (`x_few_subj::segments`) shares: the database, the batch's lookup tables and the bound of its
/// seeds, and where the search ends (`BlockCut::end`).
struct DatabasePass<'a> {
    database: &'a database::BlastnDatabase,
    lookup_tables: &'a LookupTables,
    seed_bound: Option<&'a SeedBound>,
    ungapped: Option<&'a UngappedStage<'a>>,
    end: u32,
}

impl SubjectPasses<'_> {
    // No NCBI counterpart: the shape of the search (scheduling); it changes no value NCBI computes.
    /// The batch as the search of a subject alone reads it (LOSAT_X_BNFEWSUBJ, `x_alone`): that
    /// of a one-subject search, whose owner has the whole pool.
    fn alone_batch(&self) -> PrelimBatch<'_> {
        PrelimBatch {
            use_parallel: false,
            x_qgroup_batch: self.x_qgroup_alone,
            ..*self.prelim_batch
        }
    }

    /// The records of a subject set (none for a database). Their count is the number of subjects that
    /// `search_subjects` searches and the number of lists into which the subject set's traceback pass
    /// groups the kept HSPs (`prelim_hits_by_subject`); their titles name the subjects in LOSAT's debug
    /// and trace lines (a database's sequences are "unknown" there).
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
        // NCBI reference (598d8ae6): c++/src/algo/blast/api/local_blast.cpp:177-180
        // With no valid context, NCBI does not search.
        if !any_valid_context {
            return (None, Vec::new());
        }

        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:488-491
        let s_len_full = subject.length;
        // NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_hits.h:153-166
        // Made only for the debug and trace lines, which alone read it.
        let s_id_trace = if blastn_debug || blastn_trace_enabled {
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
            // (`traceback_subject::traceback_subject`).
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
            let prelim_batch = PrelimBatch {
                query_eff_searchsp: &subject_spaces,
                cutoff_scores: &cutoffs.0,
                hit_saving_cutoff_scores: &cutoffs.1,
                x_dropoff_scores: &cutoffs.2,
                reduced_cutoff_scores: &cutoffs.3,
                ..*self.prelim_batch
            };
            let scan = scan.map(|scan| ScanBatch {
                batch: &prelim_batch,
                cutoff_scores: &cutoffs.0,
                x_dropoff_scores: &cutoffs.2,
                reduced_cutoff_scores: &cutoffs.3,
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

    /// One pass over the subjects in subject order: the preliminary stage gives each subject's
    /// preliminary HSPs (`kept` is `None`), the traceback saves the final HSPs of the kept
    /// preliminary HSPs in the final hit lists of `hitlist_size` subjects
    /// (`Blast_HSPResultsInsertHSPList`).
    /// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1409-1427
    /// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_traceback.c:1700-1707
    /// Each subject's results go to `sink` in OID order, which fills the hit lists as NCBI's
    /// `Blast_HitListUpdate` does, one HSP list at a time. One thread hands each subject over as
    /// soon as it is searched, so only the HSPs the hit lists keep stay in memory. Two or more
    /// threads search all subjects of the batch and then hand them over, or, with
    /// `LOSAT_X_BNSTREAM`, hand each subject over in OID order while they search the next ones;
    /// the hand-over searches a subject again on the one-thread diagonal table when a worker's
    /// search of it made other decisions (`OrdinalOwner::search_again`). Of a preliminary pass
    /// with subjects that are searched alone (`x_alone`) these are the segments between them.
    fn search_subjects<const UNGAPPED: bool>(
        &self,
        kept: Option<&[Vec<PrelimHit>]>,
        scan: Option<&ScanBatch<'_>>,
        sink: &mut (dyn FnMut(usize, Option<SubjectHits>, Vec<PrelimHit>) + Send),
    ) {
        let use_parallel = self.prelim_batch.use_parallel;
        let new_state = || self.new_scratch();
        let search_one = |passes: &SubjectPasses<'_>,
                          scan: Option<&ScanBatch<'_>>,
                          state: &mut SubjectState,
                          s_idx: usize| {
            passes.search_subject::<UNGAPPED>(
                s_idx,
                self.subjects
                    .prepared()
                    .expect("the subjects of a subject set")
                    .subject(s_idx),
                state,
                scan,
                kept.map(|kept| &kept[s_idx]),
            )
        };
        let num_subjects = self.subject_records().len();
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
                let handed_over = Arc::clone(&owner.handed_over);
                let new_worker_state = || {
                    let mut state = self.new_scratch();
                    if unordered_hash {
                        state.1.diag_hash.begin_worker(&handed_over);
                    }
                    state
                };
                // The hand-over in subject order: a subject whose chunks make other decisions than
                // the one-thread table's is searched again on that table.
                let mut hand_over = |s_idx: usize,
                                     (found, chunks): (
                    (Option<SubjectHits>, Vec<PrelimHit>),
                    diag_spec::HandOver,
                )| {
                    let (hits, prelim) = owner
                        .search_again(
                            s_idx,
                            chunks,
                            self.prelim_batch,
                            || self.new_scratch(),
                            |state, _| Ok(search_one(self, scan, state, s_idx)),
                        )
                        .expect("the search of a subject in memory reports no error")
                        .unwrap_or(found);
                    sink(s_idx, hits, prelim);
                };
                // EXPERIMENT (LOSAT_X_BNFEWSUBJ): the subjects searched alone, on this thread with
                // the whole pool for each, and the segments of tasks between them. (The traceback
                // pass has no scan: its subjects are tasks.)
                let alone_batch = self.alone_batch();
                let alone_passes = SubjectPasses {
                    prelim_batch: &alone_batch,
                    ..*self
                };
                let alone_scan = scan.map(|scan| ScanBatch {
                    batch: &alone_batch,
                    ..*scan
                });
                let mut alone_state = None;
                let alone = if scan.is_some() { self.x_alone } else { &[] };
                for segment in x_few_subj::segments(alone, num_subjects) {
                    let (first, subjects) = (segment.first, segment.end - segment.first);
                    if segment.alone {
                        let state = alone_state.get_or_insert_with(new_worker_state);
                        let known = state.1.diag_hash.begin_first();
                        let found = search_one(&alone_passes, alone_scan.as_ref(), state, first);
                        hand_over(first, (found, state.1.diag_hash.hand_over(known)));
                        continue;
                    }
                    // A worker's subject with what its search hands over (no chunks on a table with
                    // the history). The segment's first subject is searched on the one-thread
                    // table, which is known there.
                    let search_worker = |state: &mut SubjectState, index: usize| {
                        let known = index == 0 && state.1.diag_hash.begin_first();
                        let found = search_one(self, scan, state, first + index);
                        (found, state.1.diag_hash.hand_over(known))
                    };
                    if x_bnstream() {
                        crate::utils::xreach::x_reach!("LOSAT_X_BNSTREAM", true);
                        let threads = self.prelim_batch.parallel_pool.threads().max(1);
                        let window = threads * X_BNSTREAM_SUBJECTS_PER_THREAD;
                        self.prelim_batch.parallel_pool.install(|| {
                            x_bnstream::search_in_order(
                                subjects,
                                window,
                                false,
                                &new_worker_state,
                                &search_worker,
                                &mut |index, found| hand_over(first + index, found),
                            )
                        });
                    } else {
                        let results: Vec<_> = self.prelim_batch.parallel_pool.install(|| {
                            (0..subjects)
                                .into_par_iter()
                                .map_init(new_worker_state, search_worker)
                                .collect()
                        });
                        for (index, found) in results.into_iter().enumerate() {
                            hand_over(first + index, found);
                        }
                    }
                }
            }
            #[cfg(any(
                not(feature = "parallel"),
                all(target_arch = "wasm32", not(feature = "wasm-threads"))
            ))]
            {
                unreachable!("use_parallel is false when parallel threads are disabled");
            }
        } else {
            if x_bnstream() {
                crate::utils::xreach::x_reach!("LOSAT_X_BNSTREAM", false);
            }
            let mut state = new_state();
            for s_idx in 0..num_subjects {
                let (hits, prelim) = search_one(self, scan, &mut state, s_idx);
                sink(s_idx, hits, prelim);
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
    /// (`stage.excluded`) loses its HSPs unread; any other is unpacked (BLASTNA) from the block that
    /// it was searched in, or from the files where the block holds a part of it only
    /// (`subject.block`, `BlastnDatabase::with_blastna`; `masks` holds the masks of that block), and
    /// re-evaluated there with the word cutoffs and spaces it was searched with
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
        let &PrelimBatch {
            encoded_query_concat_blastna,
            encoded_query_concat_nomask,
            score_matrix,
            search_karlin_ref,
            round_down_evalue_score,
            prelim_reap,
            percent_identity,
            query_eff_searchsp,
            cutoff_scores,
            ..
        } = self.prelim_batch;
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
                .with_blastna(block, ordinal, self.db_hard_mask, masks, |s_blastna| {
                    ungapped_subject_stage(
                        hits,
                        s_blastna,
                        encoded_query_concat_blastna,
                        encoded_query_concat_nomask,
                        score_matrix,
                        cutoff_scores,
                        percent_identity,
                        |prelim| {
                            let eff_searchsp = query_eff_searchsp
                                .get(prelim.context_idx as usize)
                                .copied()
                                .unwrap_or(0);
                            calculate_blastn_context_statistics(
                                prelim.prelim_score,
                                &search_karlin_ref[prelim.context_idx as usize].gapped,
                                eff_searchsp,
                                round_down_evalue_score,
                            )
                            .1
                        },
                        prelim_reap,
                    );
                    self.x_ungapped_query_coverage(hits);
                })
        });
        if let Err(error) = finished {
            hits.clear();
            let mut first = stage.error.lock().expect("the error cell is not poisoned");
            if first
                .as_ref()
                .is_none_or(|(smallest, _)| ordinal < *smallest)
            {
                *first = Some((ordinal, error));
            }
        }
    }

    /// The preliminary pass of the batch: the lists of `split_prelim_lists` (a split batch's query chunks
    /// searched before), else the HSPs of every subject, in the order of their ordinal ids, into the
    /// preliminary hit lists of `prelim_hitlist_size` subjects per query. With `-culling_limit` NCBI's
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
            self.prelim_into::<UNGAPPED, _>(lookup_tables, &mut |oid, prelim| {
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
            self.prelim_into::<UNGAPPED, _>(lookup_tables, &mut |oid, prelim| {
                writer.add(oid, prelim)
            })?;
            Ok(writer.finish())
        } else {
            let mut collector =
                PrelimHitCollector::new(self.prelim_batch.queries.len(), self.prelim_hitlist_size);
            self.prelim_into::<UNGAPPED, _>(lookup_tables, &mut |oid, prelim| {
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
    /// culling writer. A search with subjects that are searched alone (`x_alone`) runs its segments
    /// (`x_few_subj::segments`) one after the other, with one hand-over in ordinal order for all.
    ///
    /// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1409-1413 (the loop on the subjects,
    /// which `search_subjects` and `database::search_blocks` replace)
    fn prelim_into<const UNGAPPED: bool, M: FnMut(usize, Vec<PrelimHit>) + Send>(
        &self,
        lookup_tables: &LookupTables,
        sink: &mut M,
    ) -> Result<()> {
        // What the preliminary search of every subject and chunk of the batch reads besides
        // `PrelimBatch`: its lookup tables (`ScanBatch`) and the bound of its seeds, built once for
        // the pass.
        let seed_bound = ScanBatch::seed_bound_of(self.prelim_batch, lookup_tables);
        match self.subjects {
            SubjectSource::Prepared(_) => {
                let scan = ScanBatch::new(self.prelim_batch, lookup_tables, seed_bound.as_ref());
                self.search_subjects::<UNGAPPED>(None, Some(&scan), &mut |oid, _, mut prelim| {
                    if UNGAPPED {
                        self.x_ungapped_query_coverage(&mut prelim);
                    }
                    sink(oid, prelim)
                });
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
                let mut owner = OrdinalOwner::new(self.prelim_batch.window_size as i32);
                let pass = DatabasePass {
                    database,
                    lookup_tables,
                    seed_bound: seed_bound.as_ref(),
                    ungapped: ungapped.as_ref(),
                    end,
                };
                // EXPERIMENT (LOSAT_X_BNFEWSUBJ): the segments of the pass; the ordinary search is
                // one. Each ends, its hand-overs done, before the next starts.
                let subjects = database.num_subjects();
                let mut scanned = ScanEnd::default();
                for segment in x_few_subj::segments(self.x_alone, subjects) {
                    let segment_end = if segment.alone {
                        let alone_batch = self.alone_batch();
                        let passes = SubjectPasses {
                            prelim_batch: &alone_batch,
                            ..*self
                        };
                        passes.database_segment::<UNGAPPED, _>(&pass, segment, &mut owner, sink)
                    } else {
                        self.database_segment::<UNGAPPED, _>(&pass, segment, &mut owner, sink)
                    }?;
                    // A sequence the hand-over could not read again (`OrdinalOwner::hand_over`),
                    // after the blocks' errors.
                    if let Some(error) = owner.error.take() {
                        return Err(error);
                    }
                    if scanned.extend(segment_end) {
                        break;
                    }
                }
                // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbimpl.cpp:339-344,699-707
                // Where a negative length stopped the scan, only LOSAT's threads searched the
                // sequences from `end` on (`ScanEnd`): nothing that their search noted counts, not
                // a hit (`ScanEnd::counted`), a refusal, an error or a read.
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
                let first = stage
                    .error
                    .into_inner()
                    .expect("the error cell is not poisoned");
                match first {
                    Some((ordinal, error)) if end.is_none_or(|end| ordinal < end) => Err(error),
                    _ => Ok(()),
                }
            }
        }
    }

    /// One segment of the preliminary pass over a database's sequences (`prelim_into`), with
    /// `self` the passes of its batch: the batch's, or `alone_batch`'s for a sequence that is searched
    /// alone. Its results go to `owner`, which hands them on to `sink` in ordinal order. Returns
    /// what `database::search_blocks` returns.
    ///
    /// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1409-1413 (the loop on the subjects)
    fn database_segment<const UNGAPPED: bool, M: FnMut(usize, Vec<PrelimHit>) + Send>(
        &self,
        pass: &DatabasePass<'_>,
        segment: x_few_subj::Segment,
        owner: &mut OrdinalOwner,
        sink: &mut M,
    ) -> Result<ScanEnd> {
        let &DatabasePass {
            database,
            lookup_tables,
            seed_bound,
            ungapped,
            end,
        } = pass;
        let scan = ScanBatch::new(self.prelim_batch, lookup_tables, seed_bound);
        // The last segment ends where the search does.
        let span = database::BlockSpan {
            first: segment.first as u32,
            end: if segment.end < database.num_subjects() {
                end.min(segment.end as u32)
            } else {
                end
            },
            search_end: end,
        };
        let (parallel_pool, use_parallel) = (
            self.prelim_batch.parallel_pool,
            self.prelim_batch.use_parallel,
        );
        // A worker of the parallel stage searches its sequences on a one-hit diagonal
        // hash without the history of the one-thread table, and the hand-over in ordinal
        // order makes each sequence's decisions that table's (`OrdinalOwner::hand_over`,
        // `diag_spec.rs`); the one-thread loop keeps its table from one sequence to the
        // next, as NCBI's does. The diagonal array (queries of at most 8,000 letters) and
        // two-hit tables give the same hits whatever came before, two-hit tables except
        // where stored soft masks are out of order (`diag_spec.rs`). A sequence that is
        // searched alone has a worker's table too: it goes on from the segments before it, and
        // hands its history over to the ones after it.
        let unordered_hash = scan.window_size == 0 && !scan.use_array_indexing;
        let handed_over = Arc::clone(&owner.handed_over);
        let new_scratch = |used: database::ScratchUse| {
            let mut state = self.new_scratch();
            if unordered_hash && (used == database::ScratchUse::Worker || segment.alone) {
                state.1.diag_hash.begin_worker(&handed_over);
            }
            state
        };
        // The segment's first sequence is searched on the one-thread table, which is known
        // there (`DiagHashTable::begin_first`), unless the database index leaves it out: no search
        // of it runs.
        let is_first = |ordinal: u32| {
            ordinal == span.first
                && self
                    .prelim_batch
                    .mb_index
                    .is_none_or(|index| index.has_seeds(ordinal))
        };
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
                    span,
                    parallel_pool,
                    use_parallel,
                    &new_scratch,
                    &database::block_kernel(
                        // (Always inline: it runs once per sequence.)
                        #[inline(always)]
                        |$state: &mut SubjectState,
                         $ordinal: u32,
                         $subject: BlastnSubjectRef<'_>| {
                            // A table without `begin_worker` (a one-thread search's, a
                            // two-hit one, the diagonal array) hands nothing over: this
                            // test is all its search pays here.
                            if !$state.1.diag_hash.is_worker() {
                                let (_, prelim_hits) = $search;
                                return DbSequence::of_ordinal(prelim_hits);
                            }
                            let known = is_first($ordinal) && $state.1.diag_hash.begin_first();
                            let (_, prelim_hits) = $search;
                            DbSequence::of_worker(prelim_hits, &mut $state.1, known)
                        },
                    ),
                    &mut |ordinal: u32, found: DbSequence| {
                        let prelim_hits = owner.hand_over(
                            ordinal,
                            found,
                            database,
                            self.prelim_batch,
                            || self.new_scratch(),
                            |$state: &mut SubjectState,
                             $ordinal: u32,
                             $subject: BlastnSubjectRef<'_>| {
                                let (_, prelim_hits) = $search;
                                Some(prelim_hits)
                            },
                        );
                        if !prelim_hits.is_empty() {
                            sink(ordinal as usize, prelim_hits);
                        }
                    },
                )
            };
        }
        // The kernel, chosen once per call: the batch's statistics, the same with the
        // finish of each list of an ungapped search, or the statistics of each subject
        // apart (`special_subject`, which finishes on its copy of the batch). With a
        // MegaBLAST database index, one kernel that searches only the sequences with
        // seeds and chooses among those for each.
        match (self.prelim_batch.mb_index, self.special, ungapped) {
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
                database_prelim_blocks!(|ordinal, subject, state| self.search_subject::<UNGAPPED>(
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
        let (queries_ref, hitlist_size) = (self.prelim_batch.queries, self.hitlist_size);
        match self.subjects {
            SubjectSource::Prepared(_) => {
                let kept = prelim_hits_by_subject(prelim_lists, self.subject_records().len());
                let mut hit_lists: Vec<Option<BlastnHitList>> =
                    Vec::with_capacity(queries_ref.len());
                hit_lists.resize_with(queries_ref.len(), || None);
                let mut scratch = XQuerySlots::default();
                self.search_subjects::<UNGAPPED>(Some(&kept), None, &mut |_, hits, _| {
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
                // The listed sequences are tasks of the pool in every parallel search, also where the
                // preliminary stage searched sequences alone (LOSAT_X_BNFEWSUBJ,
                // `x_few_subj.rs`): the traceback reads no diagonal table and has no strips.
                let (parallel_pool, parallel) = (
                    self.prelim_batch.parallel_pool,
                    self.prelim_batch.requested_parallel,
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
                    parallel,
                    &listed,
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
