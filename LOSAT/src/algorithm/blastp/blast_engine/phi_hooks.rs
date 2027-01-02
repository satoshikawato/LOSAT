//! psiblast `-phi_pattern` (item PS8a): round 1 as a PHI-BLAST search in blastp's call
//! (`run_call`), with the stages of `algorithm::phi_search` where blastp's differ. The pattern
//! search takes the place of the word lookup and the ungapped stage: the queries' contexts without
//! a word table (`phi_lookup`), each query's setup (`phi_start`: the Karlin block of NCBI's table,
//! the occurrences, the search space and the cutoff), the preliminary stage over the subjects
//! (`phi_prelim`: every occurrence against every subject hit, kept by blastp's preliminary hit
//! lists), and the traceback of the kept lists once every subject is scanned (`phi_traceback`: the
//! e-values read the subjects' count of pattern hits). The final lists are blastp's; after
//! `finish_hit_lists` and `report_values`, `PhiCall::split_occurrences` splits them by query
//! occurrence (`PHIBlast_HSPResultsSplit`, `split_hit_list_by_occurrence`) using the typed
//! occurrence index (`PhiOccurrenceIndex`) carried on `BlastpHsp` without growing `BlastpHsp`
//! (168 B). Every function is out of line and cold: blastp's default path only tests
//! `ResolvedBlastpArgs::phi`.
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1775-1778

use anyhow::Result;
use std::cell::RefCell;
use std::collections::BTreeMap;
use std::sync::atomic::{AtomicI64, AtomicUsize, Ordering};
use std::sync::Mutex;

use super::{
    database, BlastpRuntimeLookup, BlastpSubjectRef, BlastpSubjectResult, BlastpSubjectScratch,
    PrelimCollector, PrelimFilter,
};
use crate::algorithm::blastp::args::ResolvedBlastpArgs;
use crate::algorithm::blastp::encoding::EncodedProtein;
use crate::algorithm::blastp::gapalign::BlastpPreliminaryHsp;
use crate::algorithm::blastp::hsp::{
    edit_script_ends, update_best_evalue, BlastpHitList, BlastpHsp, BlastpHspList,
    PhiOccurrenceIndex,
};
use crate::algorithm::blastp::x_prelim_compact::{PhiPrelimTag, XPrelimHsp};
use crate::algorithm::blastp::x_redo_subjects::XRedoSubjects;
use crate::algorithm::common::database::ScanEnd;
use crate::algorithm::phi_search::engine::{
    self, PhiHsp, PhiLink, PhiSearch, PhiSetup, PhiSetupError,
};
use crate::algorithm::phi_search::pattern::{PhiError, PhiPattern, WILDCARD_WARNING};
use crate::algorithm::phi_search::stats;
use crate::algorithm::pssm_search::gapalign::PssmGapScratch;
use crate::algorithm::pssm_search::lookup::build_pssm_lookup_in;
use crate::algorithm::pssm_search::rows::QueryPssm;
use crate::algorithm::tblastx::lookup::{
    build_lookup_segments_for_context, prepare_matrix_lookup_query_for_word_size, QueryContext,
};
use crate::algorithm::tblastx::translation::QueryFrame;
use crate::api::local_blast::PhiOccurrence;
use crate::blastinput::seq_range;
use crate::common::GapEditOp;
use crate::config::ScoringMatrix;
use crate::utils::stop::Stop;

thread_local! {
    static PHI_SCRATCH: RefCell<PssmGapScratch> = RefCell::new(PssmGapScratch::new());
}

/// The queries' contexts of a PHI-BLAST search (the letters that the search reads, as blastp's
/// query preparation makes them) and a word table without words: the pattern scan finds the seeds
/// (`phi_prelim`), and the table is what the call's other readers of the scan's shape take. Every
/// context is valid: PHI-BLAST's score block is the pattern table's (`s_PHIScoreBlkFill`), so
/// NCBI computes no context's Karlin-Altschul parameters from its letters, and a query that blastp
/// cannot score (all `X`) is searched; a context without letters is not valid
/// (`call_setup::call_lookup`).
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/lookup_wrap.c:121-130
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_setup.c:504-506
#[cold]
#[inline(never)]
pub(super) fn phi_lookup(
    args: &ResolvedBlastpArgs,
    query_frames: &[Vec<QueryFrame>],
) -> (BlastpRuntimeLookup, Vec<QueryContext>) {
    let (_, _, mut contexts) = prepare_matrix_lookup_query_for_word_size(
        query_frames,
        args.word_size,
        false,
        args.scoring.matrix,
        None,
    );
    for context in &mut contexts {
        context.is_valid = true;
    }
    let table = build_pssm_lookup_in(&QueryPssm::new(Vec::new()), 3, 0, &[]);
    (BlastpRuntimeLookup::Aa(table), contexts)
}

/// The Karlin block of NCBI's PHI-BLAST table for the search's matrix and gap costs
/// (`stats::phi_karlin`), or NCBI's message where the table has none: NCBI then writes the message
/// in the report of each query and searches nothing (`PhiCall::no_statistics`). The table's names
/// are compared with the matrix name as given (`strcmp`): `-matrix blosum62` has no entry (probe
/// `k.lpam.0`: `Matrix pam250 not allowed in PHI-BLAST`).
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_setup.c:165-308
#[cold]
#[inline(never)]
pub(super) fn phi_karlin(args: &ResolvedBlastpArgs) -> Result<stats::PhiKarlin, String> {
    stats::phi_karlin(
        &args.matrix_name,
        args.scoring.gap_open,
        args.scoring.gap_extend,
    )
}

/// The searches of the call's queries and what the preliminary stage gathers for the traceback.
pub(super) struct PhiCall {
    /// Each query's search, by query: `None` for a query without letters (its batch is searched
    /// as its query with letters, `PhiBatch`), and for every query where NCBI's table has no
    /// Karlin block (`no_statistics`). A query whose letters give blastp no Karlin block (all `X`)
    /// is searched: PHI-BLAST's score block is the table's (`s_PHIScoreBlkFill`).
    pub(super) searches: Vec<Option<PhiSearch>>,
    /// The call's query batches, each the result set of one report (`PhiBatch`).
    pub(super) batches: Vec<PhiBatch>,
    /// By query, the letters that the reports read for a query whose results NCBI reports under
    /// its batch's first query without letters (`PhiBatch::shows_gaps`): a gap character at each
    /// of its positions; `None` for the others (`ShownQueries::of`).
    pub(super) shown_gaps: Vec<Option<Box<[u8]>>>,
    /// The pattern hits of the scanned subjects (NCBI's `Int8` `lookup_hits`; the traceback reads
    /// them as an `Int4`, `num_patterns_db`).
    lookup_hits: AtomicI64,
    /// LOSAT's refusal of a subject's scan (`phi_search::scan`), the first by the subjects' order.
    refusal: Mutex<Option<(usize, String)>>,
    /// NCBI's message where its table has no Karlin block for the matrix and gap costs
    /// (`phi_karlin`): no query is searched (every `searches` entry is `None`), and each batch's
    /// report is the message, no hits and the footer of -1 values (`s_PHIScoreBlkFill` leaves the
    /// score block without Karlin blocks; NCBI's setup goes on, so the pattern's and the
    /// occurrences' errors still stop the run).
    pub(super) no_statistics: Option<String>,
    /// Per-query, per-occurrence final hit lists (`PHIBlast_HSPResultsSplit`), populated by
    /// `split_occurrences` after `shift_hsp_to_records`.
    occurrence_lists: Vec<Vec<Option<BlastpHitList>>>,
    /// The occurrence lists of the call's record sets after its first (line RG item X7-2h, lead
    /// answer L14: `blast_engine::SetWrites`), each recounted on its own set's holders' letters
    /// (`report_prep::HeldLetters::recounted`): empty with one set.
    set_lists: Vec<Vec<Vec<Option<BlastpHitList>>>>,
    /// The record set whose occurrence lists the reports read now (`enter_set`; 0: the call's
    /// first, `occurrence_lists`), as each format of the call reads its own throw answer's set.
    entered_set: AtomicUsize,
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_seqalign.cpp:1652-1712
// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_aux_priv.cpp:263-281
// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_aux_priv.cpp:303-360
/// A query batch of PHI-BLAST's call: the queries without letters that psiblast's reader puts
/// before the next query with letters, and that query (`read_psiblast_query_batches` with
/// CLocalBlast's rule). NCBI searches the batch as one query (a context without letters shares
/// the offset of the next, so the occurrences are the lettered query's own), puts every HSP in
/// context 0, and makes each occurrence's result with the batch's first query: its Seq-id, its
/// length and Bioseq for the rows (`PhiBlastResults2SeqAlign_OMF`), the statistics of its context
/// for the footer (`BuildBlastAncillaryData`), and result `i` carries the messages of the batch's
/// query `i` (`BlastBuildSearchResultSet`).
#[derive(Clone, Debug, PartialEq, Eq)]
pub(super) struct PhiBatch {
    /// The batch's queries; the first heads its report.
    pub(super) queries: std::ops::Range<usize>,
    /// The batch's query with letters (its last), whose search and hit lists the report shows.
    pub(super) searched: usize,
}

impl PhiBatch {
    /// The query that heads the batch's report.
    pub(super) fn first(&self) -> usize {
        self.queries.start
    }

    /// Whether the report shows the rows of `searched` with the letters of a first query without
    /// letters: a gap character at each position (`PhiCall::shown_gaps`).
    pub(super) fn shows_gaps(&self) -> bool {
        self.searched != self.queries.start
    }
}

/// The batches of the call's queries `query_batches` (call-local), each with its query with
/// letters (`PhiBatch`): the last query of the batch that has letters, or its last query.
fn phi_batches(
    query_batches: &[seq_range::RangedBatch],
    query_frames: &[Vec<QueryFrame>],
) -> Vec<PhiBatch> {
    query_batches
        .iter()
        .filter(|batch| !batch.searched.is_empty())
        .map(|batch| PhiBatch {
            queries: batch.searched.clone(),
            searched: batch
                .searched
                .clone()
                .rev()
                .find(|&query| query_frames[query][0].aa_len > 0)
                .unwrap_or(batch.searched.end - 1),
        })
        .collect()
}

impl PhiCall {
    /// The batch whose report query `q_idx` heads, `None` for a query that heads none.
    pub(super) fn batch_at(&self, q_idx: usize) -> Option<&PhiBatch> {
        let at = self
            .batches
            .binary_search_by_key(&q_idx, PhiBatch::first)
            .ok()?;
        Some(&self.batches[at])
    }

    /// The batch's search, `None` where nothing is searched (`no_statistics`).
    pub(super) fn search_of(&self, batch: &PhiBatch) -> Option<&PhiSearch> {
        self.searches.get(batch.searched).and_then(Option::as_ref)
    }

    /// The query of each result of the batch, whose Seq-id and title the result's report shows:
    /// the batch's first for each occurrence of its search (`PhiBlastResults2SeqAlign_OMF`), or,
    /// where nothing is searched (`no_statistics`), each query of the batch for a result of its own
    /// without a Seq-align set (NCBI BLAST+ 2.17.0 `PS/tmp/fix8a/ncbi5/er.first.p250.7`).
    pub(super) fn result_queries(&self, batch: &PhiBatch) -> Vec<usize> {
        match self.search_of(batch) {
            Some(search) => vec![batch.first(); search.occurrences.len()],
            None => batch.queries.clone().collect(),
        }
    }

    /// The footer of the batch's report (`x_PrintOneQueryFooter` of its first query's context).
    pub(super) fn footer(
        &self,
        batch: &PhiBatch,
    ) -> crate::report::pairwise::psiblast_round::phi_round::PhiFooter {
        use crate::report::pairwise::psiblast_round::phi_round::PhiFooter;
        if self.no_statistics.is_some() {
            PhiFooter::NoStatistics
        } else if batch.shows_gaps() {
            PhiFooter::NoLetters
        } else {
            PhiFooter::Searched
        }
    }

    /// The query whose messages each result of the batch carries (`BlastBuildSearchResultSet`
    /// gives result `i` the messages of the search's query `i`): the batch's query `i`, `None`
    /// for a result past the batch's last query (an occurrence after the first of a batch of one
    /// query carries none, NCBI BLAST+ 2.17.0 `PS/ps8b/fix1/ncbi/o2.5`).
    pub(super) fn message_queries(&self, batch: &PhiBatch) -> Vec<Option<usize>> {
        (0..self.result_queries(batch).len())
            .map(|result| Some(batch.queries.start + result).filter(|q| batch.queries.contains(q)))
            .collect()
    }

    /// The count of the call's results: each batch's (`result_queries`), one `Iteration` each in
    /// BLAST XML.
    pub(super) fn results(&self) -> usize {
        self.batches
            .iter()
            .map(|batch| self.result_queries(batch).len())
            .sum()
    }

    /// The messages that the batch's report writes before it (`PrintPhiResult` writes each
    /// result's warnings): those of the query of each result (`message_queries`), written as
    /// `per_query` holds them (`query_warnings::phi_result_warning`).
    pub(super) fn result_warnings(&self, batch: &PhiBatch, per_query: &[Vec<u8>]) -> Vec<u8> {
        self.message_queries(batch)
            .into_iter()
            .flatten()
            .flat_map(|q_idx| per_query[q_idx].iter().copied())
            .collect()
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:3572-3632
    /// Splits every searched query's final hit list into one hit list per pattern occurrence
    /// (`PHIBlast_HSPResultsSplit`), consuming each HSP's `PhiOccurrenceIndex` attached at
    /// `phi_traceback` (and resetting `subject_frame` to `0`).
    /// Called after `finish_hit_lists` and `report_values`, and before `remap_subject_past_end`
    /// and `shift_hsp_to_records`.
    #[cold]
    #[inline(never)]
    pub(super) fn split_occurrences(&mut self, hit_lists: &mut [Option<BlastpHitList>]) {
        self.occurrence_lists = (0..self.searches.len())
            .map(|q_idx| {
                let num_occurrences = self.searches[q_idx]
                    .as_ref()
                    .map_or(0, |search| search.occurrences.len());
                split_hit_list_by_occurrence(
                    hit_lists.get_mut(q_idx).and_then(Option::as_mut),
                    num_occurrences,
                    traced_occurrence,
                )
            })
            .collect();
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:3572-3632 (cited at
    // `split_occurrences`)
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_seqalign.cpp:1652-1712 (cited at
    // `PhiBatch`)
    /// The rows of the call's hit list that the library's records read (`ReportOutputs::hits`,
    /// item PS8b): each batch's occurrences' lists one after the other, as the reports write them
    /// (`report::phi_round`), each row of its searched query (`Hit::q_idx`), whose letters it
    /// reads. With `results` (the searched `query_lengths`, their ranges and the observer), also
    /// the result that reports each row, by its index (`FormatObserver::phi_occurrences`), for the
    /// tables' values (`SubjectScores::of_occurrences`): the query that the reports name for the
    /// result (`result_queries`: the batch's first), its length (`PhiOccurrence::query_length`:
    /// with `-query_loc` that of the range as given, `QueryInput::range_length`, else its
    /// `query_lengths`, as `write_tabular_rows` takes `qlen`), and the pattern occurrence
    /// (1-based); before them the observer receives the positions of each searched batch's
    /// occurrences, all of them, under the query that heads the batch's report
    /// (`FormatObserver::phi_pattern_positions`). One walk gives both, so that row `i` is reported
    /// by result `i`.
    #[cold]
    #[inline(never)]
    #[allow(clippy::type_complexity)]
    pub(super) fn library_rows(
        &self,
        rows_of_lists: &dyn Fn(
            &[Option<BlastpHitList>],
            usize,
        ) -> Result<Vec<crate::report::PairwiseHit>>,
        results: Option<(
            &[usize],
            &super::BlastpRanges<'_>,
            Option<&mut (dyn crate::api::local_blast::FormatObserver + Send + '_)>,
        )>,
    ) -> Result<(Vec<crate::report::PairwiseHit>, Vec<PhiOccurrence>)> {
        let (lengths, observer) = results
            .map(|(searched, ranges, observer)| {
                ((searched, ranges.query_input.range_length), observer)
            })
            .unzip();
        let (mut rows, mut occurrences, mut positions) = (Vec::new(), Vec::new(), Vec::new());
        for batch in self.batches.iter() {
            let Some(search) = self.search_of(batch) else {
                continue;
            };
            let result_queries = lengths.map(|_| self.result_queries(batch));
            if lengths.is_some() {
                // The positions that outfmt 0 writes (`report::phi_round`'s `PhiQueryInfo`).
                positions.push((
                    batch.first(),
                    search
                        .occurrences
                        .iter()
                        .map(|occurrence| 1 + u64::from(occurrence.offset as u32))
                        .collect(),
                ));
            }
            for (occurrence, list) in self.occurrence_lists(batch.searched).iter().enumerate() {
                if list.is_none() {
                    continue;
                }
                let part = rows_of_lists(std::slice::from_ref(list), batch.searched)?;
                debug_assert_eq!(part.len(), list_hsps(list), "one row per HSP (`first_hsp`)");
                if let (Some((searched, range_length)), Some(result_queries)) =
                    (lengths, result_queries.as_ref())
                {
                    let query = result_queries[occurrence];
                    let result = PhiOccurrence {
                        query: u32::try_from(query).unwrap_or(u32::MAX),
                        // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:880-887
                        query_length: range_length.unwrap_or(searched[query]),
                        number: u32::try_from(occurrence + 1).unwrap_or(u32::MAX),
                    };
                    occurrences.extend(std::iter::repeat_n(result, part.len()));
                }
                rows.extend(part);
            }
        }
        if let Some(observer) = observer.flatten() {
            for (query, positions) in positions {
                observer.phi_pattern_positions(query, positions);
            }
            observer.phi_occurrences(occurrences.clone());
        }
        Ok((rows, occurrences))
    }

    /// The pattern occurrences of query `q_idx` (0 for a query that is not searched).
    pub(super) fn occurrences(&self, q_idx: usize) -> usize {
        self.searches
            .get(q_idx)
            .and_then(Option::as_ref)
            .map_or(0, |search| search.occurrences.len())
    }

    /// The per-occurrence final hit lists of query `q_idx` (`split_occurrences`), of the record
    /// set that the reports read now (`enter_set`).
    pub(super) fn occurrence_lists(&self, q_idx: usize) -> &[Option<BlastpHitList>] {
        let lists = match self.entered_set.load(Ordering::Relaxed) {
            0 => &self.occurrence_lists,
            set => &self.set_lists[set - 1],
        };
        lists.get(q_idx).map_or(&[], Vec::as_slice)
    }

    /// A copy of the occurrence lists before the recount of the call's first record set, which
    /// a later set's recount starts from (`blast_engine::SetWrites`).
    pub(super) fn occurrences_before(&self) -> Vec<Vec<Option<BlastpHitList>>> {
        self.occurrence_lists.clone()
    }

    /// Puts `lists` in the place of the call's occurrence lists and those in `lists`: a later
    /// record set's recount and rows read its own there (`blast_engine::SetWrites`).
    pub(super) fn swap_occurrences(&mut self, lists: &mut Vec<Vec<Option<BlastpHitList>>>) {
        std::mem::swap(&mut self.occurrence_lists, lists);
    }

    /// Keeps `lists`, the occurrence lists of the call's next record set (sets 1, 2, ... in turn).
    pub(super) fn push_set(&mut self, lists: Vec<Vec<Option<BlastpHitList>>>) {
        self.set_lists.push(lists);
    }

    /// The reports read the occurrence lists of record set `set` (0: the call's first) from here
    /// on: each format's writers read its own throw answer's set (`report_call`).
    pub(super) fn enter_set(&self, set: usize) {
        self.entered_set.store(set, Ordering::Relaxed);
    }

    // NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:256-258
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2049-2056
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2122-2126
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2136-2198
    /// The results of query `query`'s report in the order that NCBI's formatter looks their
    /// subjects up, each result's hit list in its order (line DBID hlb 2c, review rv2c2 B2):
    /// PHI-BLAST's call `phi` hands the formatter one result per pattern occurrence
    /// (`occurrence_lists`, occurrence 1 first), whose tables it writes one after another, and
    /// whose outfmt 0 shows the description lines of each in turn, then the alignments of each in
    /// turn; another call's report is the one result of its hit list `hit_lists[query]`. Where a
    /// batch reads its subjects one by one, the first lookup of a subject decides its record for
    /// the rest of the batch, so the walk of the loads (`ListedTitles::hit_loads`) and the reads
    /// of a pairwise report (`report_prep::pairwise_read_order`) take this order.
    pub(super) fn lookup_results<'l>(
        phi: Option<&'l Self>,
        hit_lists: &'l [Option<BlastpHitList>],
        query: usize,
    ) -> &'l [Option<BlastpHitList>] {
        match phi {
            Some(phi) => phi.occurrence_lists(query),
            None => std::slice::from_ref(&hit_lists[query]),
        }
    }

    // NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:290-310
    /// The hit lists, by query, that the call's PSSMs are made from (the round's inclusion set and
    /// the next round's PSSM, `psi_round::round_outcome`) and whose included subjects they read
    /// by their Seq-align ids (`ListedTitles::pssm_reads`, `RecordReads::add_pssm_reads`): NCBI
    /// makes the next round's PSSM from the first result of the round's result set. PHI-BLAST's
    /// call `phi` (round 1) has one result per pattern occurrence: each query's hit list split by
    /// occurrence as its reports split it (`split_hit_list_by_occurrence`; the HSPs still carry
    /// their occurrences, `split_occurrences` comes after), its first part. Another call's are
    /// its hit lists `hit_lists`. The one producer of them, so that the PSSM and its reads take
    /// the same Seq-aligns.
    pub(super) fn pssm_input<'l>(
        phi: Option<&Self>,
        hit_lists: &'l [Option<BlastpHitList>],
    ) -> std::borrow::Cow<'l, [Option<BlastpHitList>]> {
        let Some(phi) = phi else {
            return std::borrow::Cow::Borrowed(hit_lists);
        };
        std::borrow::Cow::Owned(
            hit_lists
                .iter()
                .enumerate()
                .map(|(query, hit_list)| {
                    let mut list = hit_list.clone()?;
                    split_hit_list_by_occurrence(
                        Some(&mut list),
                        phi.occurrences(query),
                        traced_occurrence,
                    )
                    .into_iter()
                    .next()
                    .flatten()
                })
                .collect(),
        )
    }

    /// The index in the call's hit list that the library reads (`library_rows`) of the first HSP
    /// of occurrence `occurrence` (0-based) of the batch `batch`: the HSPs of the searched batches
    /// before it, then of its occurrences before. The reports of a batch or of an occurrence
    /// number their HSPs from there (`FormatProbe::from_hsp`).
    pub(super) fn first_hsp(
        &self,
        batch: &PhiBatch,
        occurrence: usize,
    ) -> crate::api::local_blast::HspIndex {
        let mut first = 0;
        for earlier in &self.batches {
            if self.search_of(earlier).is_none() {
                continue;
            }
            let lists = self.occurrence_lists(earlier.searched);
            if std::ptr::eq(earlier, batch) {
                return first + lists.iter().take(occurrence).map(list_hsps).sum::<usize>();
            }
            first += lists.iter().map(list_hsps).sum::<usize>();
        }
        first
    }

    /// Every query's occurrence lists, and the letters of the queries that a report shows with its
    /// batch's first query (`shown_gaps`, which `ShownQueries::of_shown` reads): the shift into the
    /// records' coordinates and the holders' recount (`report_prep::HeldLetters::recounted`), after
    /// `split_occurrences` and `remap_subject_past_end`.
    pub(super) fn occurrences_mut(
        &mut self,
    ) -> (&mut [Vec<Option<BlastpHitList>>], &[Option<Box<[u8]>>]) {
        (&mut self.occurrence_lists[..], &self.shown_gaps[..])
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_seqalign.cpp:1630-1639
    // NCBI reference (598d8ae6): c++/src/objects/seq/seq_align_mapper_base.cpp:1100-1233
    // NCBI reference (598d8ae6): c++/src/objects/seq/seq_align_mapper_base.cpp:3082-3097
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:811-849
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:1100-1122
    // NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnvec.cpp:361-373
    /// Remaps every `-subject` PHI-BLAST HSP whose Seq-align runs past the end of its searched
    /// subject sequence (`s_RemapToSubjectLoc` / `RemapAlignToLoc` / `CSeq_loc_Mapper_Base::Map`),
    /// except a pair that the remap keeps at the searched coordinates, at any interval start
    /// (`serial::seqalign::subject_remap_keeps` of the query's record and the subject's of
    /// `shown_subjects`, asked of such an HSP's pair only; line WUX items D-59-3, D-59-11), whose
    /// subject row the mapper does not convert.
    ///
    /// Runs after `split_occurrences` (so subject order keeps the original scores) and before
    /// `shift_hsp_to_records` (so coordinates are in searched-sequence space). A `-db` search never
    /// runs `s_RemapToSubjectLoc` (`CanReturnPartialSequence()` is false).
    #[cold]
    #[inline(never)]
    pub(super) fn remap_subject_past_end(
        &mut self,
        query_records: &[crate::blastinput::fasta_reader::FastaRecord],
        args: &ResolvedBlastpArgs,
        shown_subjects: super::ShownSubjects<'_>,
        encoded_subjects: &[EncodedProtein],
    ) {
        let queries = super::ShownQueries::of_shown(query_records, args, &self.shown_gaps);
        let matrix = args.scoring.matrix;
        let subject_records = shown_subjects.records();
        for occ_lists in &mut self.occurrence_lists {
            for hit_list in occ_lists.iter_mut().flatten() {
                let count = hit_list.hsplist_count.min(hit_list.hsplist_array.len());
                for hsp_list in &mut hit_list.hsplist_array[..count] {
                    for hsp in &mut hsp_list.hsps {
                        let subject_len = encoded_subjects[hsp.s_idx as usize].aa_len;
                        if hsp.seqalign_ends().1 > subject_len
                            && !crate::report::serial::seqalign::subject_remap_keeps(
                                query_records,
                                subject_records,
                                hsp.q_idx as usize,
                                hsp.s_idx as usize,
                            )
                        {
                            remap_hsp_subject_past_end(
                                hsp,
                                subject_len,
                                queries,
                                shown_subjects,
                                matrix,
                            );
                        }
                    }
                }
            }
        }
    }
}

/// The HSPs of an occurrence's hit list, one row each in the reports and in the call's hit list.
fn list_hsps(list: &Option<BlastpHitList>) -> usize {
    list.as_ref().map_or(0, |list| {
        list.hsplist_array
            .iter()
            .take(list.hsplist_count)
            .map(|hsp_list| hsp_list.hsps.len())
            .sum()
    })
}

/// How the call's PHI-BLAST setup ends.
pub(super) enum PhiStart {
    /// Every query is set up.
    Search(PhiCall),
    /// NCBI's error of a query's setup: the pattern's compilation (`query` 0, the first query that
    /// NCBI sets up) or the query's occurrences; NCBI's engine stops with it after the reports of
    /// the queries before (`BLAST engine error: `, then `batch_error`'s text).
    EngineError { query: usize, text: String },
}

/// psiblast `-phi_pattern`: the run's PHI-BLAST call (`phi_start` with the table's Karlin block,
/// `phi_karlin`), `None` without a pattern; NCBI's engine error of a query's setup is
/// `setup_error(query, text)` (`phi_setup_error` of `run_call`).
pub(super) fn phi_call(
    args: &ResolvedBlastpArgs,
    query_frames: &[Vec<QueryFrame>],
    query_batches: &[seq_range::RangedBatch],
    db_length: i64,
    db_num_seqs: i64,
    setup_error: impl FnOnce(usize, &str) -> anyhow::Error,
) -> Result<Option<PhiCall>> {
    if args.phi.is_none() {
        return Ok(None);
    }
    let karlin = phi_karlin(args);
    let batches = phi_batches(query_batches, query_frames);
    let start = phi_start(args, query_frames, batches, karlin, db_length, db_num_seqs)?;
    match start {
        PhiStart::Search(call) => Ok(Some(call)),
        PhiStart::EngineError { query, text } => Err(setup_error(query, &text)),
    }
}

// NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:507-532
/// What psiblast sets in the options handle that the search strategy's requests hold
/// (`report::archive::OptionsHandle::set_search_sets`): after each batch it resets the
/// composition-based statistics to their value before the batches, which PHI-BLAST's options never
/// set (psiblast's arguments do not set them for `phiblastp`), so the reset appends
/// `CompositionBasedStats 0` after the batch's `EffectiveSearchSpace`: the search strategy's
/// requests of the batches after the first hold both (NCBI BLAST+ 2.17.0 `st.multi`); the archives
/// of the later rounds, written within the batch, the space alone (`OptionsHandle::pass_search`).
#[cold]
#[inline(never)]
pub(super) fn note_handle_sets(handle: &crate::report::archive::OptionsHandle) -> Result<()> {
    use crate::report::archive::fields;
    use crate::report::archive::options::{Param, ParamValue};
    handle.set_search_sets(
        Vec::new(),
        Vec::new(),
        vec![Param::new(
            fields::COMPOSITION_BASED_STATS,
            ParamValue::Integer(0),
        )],
    )
}

/// The compiled pattern, or NCBI's error of its compilation in the setup of a batch of `queries`
/// queries (`batch_error`); LOSAT's refusal of a pattern is the plain error
/// (`validate_requested_blastp_support` has made it).
fn compiled_pattern(
    args: &ResolvedBlastpArgs,
    queries: usize,
) -> Result<std::result::Result<&std::sync::Arc<PhiPattern>, String>> {
    let phi = args.phi.as_deref();
    match phi.expect("the setup of a PHI-BLAST search") {
        Ok(pattern) => Ok(Ok(pattern)),
        Err(PhiError::Ncbi(message)) => Ok(Err(batch_error(&[message.as_bytes()], queries))),
        Err(PhiError::Refusal(message)) => anyhow::bail!("{message}"),
    }
}

/// What the pattern's scan of a query reads: its letters and its lookup segments.
fn pattern_letters(frame: &QueryFrame) -> (&[u8], Vec<(usize, usize)>) {
    let segments = build_lookup_segments_for_context(0, frame.aa_len, &frame.seg_masks)
        .into_iter()
        .map(|(left, right)| (left as usize, right as usize))
        .collect();
    (&frame.aa_seq[1..=frame.aa_len], segments)
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/setup_factory.cpp:223-257
/// The text of NCBI's error of the pattern, `messages`, in the setup of a batch of `queries`
/// queries, those without letters too: the messages have no query, so NCBI writes them for each.
fn batch_error(messages: &[&[u8]], queries: usize) -> String {
    let text = crate::report::query_warnings::each_query_text(messages, queries);
    String::from_utf8_lossy(&text).into_owned()
}

/// NCBI's text of the error of the occurrences of `pattern` in a query in the setup of its batch,
/// of `queries` queries (`batch_error`): the compiler's warning of the pattern comes before it;
/// LOSAT's refusal is the plain error.
fn occurrences_error(pattern: &PhiPattern, error: PhiSetupError, queries: usize) -> Result<String> {
    match error {
        PhiSetupError::Refusal(message) => anyhow::bail!("{message}"),
        error if pattern.many_wildcards => Ok(batch_error(
            &[WILDCARD_WARNING.as_bytes(), &error.message()],
            queries,
        )),
        error => Ok(batch_error(&[&error.message()], queries)),
    }
}

/// What NCBI does with a PHI-BLAST batch before the setup of its search (`first_batch`).
pub(super) enum PhiBatchStart {
    /// It stops with this error of the pattern or of the query's occurrences.
    Error(String),
    /// It searches nothing: the pattern table has no Karlin block (`phi_karlin`).
    NotSearched,
    /// It goes on to the search's setup and the reads of the database.
    Searched,
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/setup_factory.cpp:170-185
// NCBI reference (598d8ae6): c++/src/algo/blast/api/setup_factory.cpp:244
// NCBI reference (598d8ae6): c++/src/algo/blast/api/local_blast.cpp:177-180
/// How the call's first batch, of the queries `frames`, starts: NCBI finds the pattern in the
/// query, then leaves a batch without a Karlin block unsearched (`CheckInternalData`), and only
/// then sets up the search (`BLAST_GapAlignSetUp`) and reads the database. A later batch's errors
/// come after the first one's setup (`phi_start`).
#[cold]
#[inline(never)]
pub(super) fn first_batch(
    args: &ResolvedBlastpArgs,
    frames: &[Vec<QueryFrame>],
) -> Result<PhiBatchStart> {
    let pattern = match compiled_pattern(args, frames.len())? {
        Ok(pattern) => pattern,
        Err(text) => return Ok(PhiBatchStart::Error(text)),
    };
    // The batch's query with letters (`PhiBatch::searched`).
    if let Some(frame) = frames.iter().rev().map(|f| &f[0]).find(|f| f.aa_len > 0) {
        let (letters, segments) = pattern_letters(frame);
        let first_length = frames[0][0].aa_len;
        if let Err(error) = engine::occurrences(pattern, letters, &segments, first_length) {
            return Ok(PhiBatchStart::Error(occurrences_error(
                pattern,
                error,
                frames.len(),
            )?));
        }
    }
    Ok(match phi_karlin(args) {
        Ok(_) => PhiBatchStart::Searched,
        Err(_) => PhiBatchStart::NotSearched,
    })
}

/// The setup of each query of the call: NCBI's errors of the pattern (`PhiError::Ncbi`) and of
/// the occurrences of each batch's query with letters (`PhiSetupError`), LOSAT's refusals of the
/// query's scan, or the searches. A query without letters is not set up (its batch's query with
/// letters is, `PhiBatch`). `db_length` and `db_num_seqs` are the database's (`-dbsize` replaces
/// the length). The Karlin block of NCBI's table, or its message where there is none, is the
/// caller's (`phi_karlin`); without it the queries' occurrences are found for their errors alone.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_setup.c:1065-1118
/// NCBI reference (598d8ae6): c++/src/algo/blast/api/setup_factory.cpp:170-185
#[cold]
#[inline(never)]
pub(super) fn phi_start(
    args: &ResolvedBlastpArgs,
    query_frames: &[Vec<QueryFrame>],
    batches: Vec<PhiBatch>,
    karlin: Result<stats::PhiKarlin, String>,
    db_length: i64,
    db_num_seqs: i64,
) -> Result<PhiStart> {
    let first_queries = batches.first().map_or(1, |batch| batch.queries.len());
    let pattern = match compiled_pattern(args, first_queries)? {
        Ok(pattern) => pattern,
        Err(text) => return Ok(PhiStart::EngineError { query: 0, text }),
    };
    let rows = crate::utils::matrix::protein_score_rows(args.scoring.matrix);
    let score = |q: u8, s: u8| rows.score(q, s);
    let mut searches = Vec::with_capacity(query_frames.len());
    for (query, frames) in query_frames.iter().enumerate() {
        let frame = &frames[0];
        // A query without letters: its batch is its query with letters' search.
        if frame.aa_len == 0 {
            searches.push(None);
            continue;
        }
        let (letters, segments) = pattern_letters(frame);
        let batch = batches
            .iter()
            .find(|batch| batch.queries.contains(&query))
            .expect("every query is in a batch");
        let first_length = query_frames[batch.first()][0].aa_len;
        // Without NCBI's Karlin block the query is set up for its errors alone.
        let set_up = match &karlin {
            Ok(karlin) => engine::setup(&PhiSetup {
                pattern: std::sync::Arc::clone(pattern),
                query: letters,
                segments: &segments,
                first_length,
                score: &score,
                karlin: *karlin,
                db_length,
                db_num_seqs,
                evalue: args.evalue,
                gap_open: args.scoring.gap_open,
                gap_extend: args.scoring.gap_extend,
                x_drop_bits: args.x_drop_gapped_bits,
                x_drop_final_bits: args.x_drop_final_bits,
            })
            .map(Some),
            Err(_) => engine::occurrences(pattern, letters, &segments, first_length).map(|_| None),
        };
        match set_up {
            Ok(search) => searches.push(search),
            Err(error) => {
                let text = occurrences_error(pattern, error, batch.queries.len())?;
                return Ok(PhiStart::EngineError { query, text });
            }
        }
    }
    // psiblast's `-sum_stats true`: each batch's search links with its first query's context.
    if args.sum_stats {
        for batch in &batches {
            if let Some(Some(search)) = searches.get_mut(batch.searched) {
                search.link = Some(phi_link(
                    args,
                    search,
                    query_frames[batch.first()][0].aa_len,
                ));
            }
        }
    }
    let mut shown_gaps = vec![None; query_frames.len()];
    for batch in batches.iter().filter(|batch| batch.shows_gaps()) {
        shown_gaps[batch.searched] =
            Some(vec![b'-'; query_frames[batch.searched][0].aa_len].into_boxed_slice());
    }
    Ok(PhiStart::Search(PhiCall {
        searches,
        batches,
        shown_gaps,
        lookup_hits: AtomicI64::new(0),
        refusal: Mutex::new(None),
        no_statistics: karlin.err(),
        occurrence_lists: Vec::new(),
        set_lists: Vec::new(),
        entered_set: AtomicUsize::new(0),
    }))
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_parameters.c:625-646
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:870-873
/// psiblast's `-sum_stats true` for the search `search` of a batch whose first query has
/// `first_length` letters (`engine::PhiLink`): the preliminary stage's linking parameters with the
/// smallest cutoff of the initial words as the small-gap cutoff (`stats::word_cutoff`), the PHI
/// block's context of the batch's first query (`stats::link_context`: every PHI HSP is in context
/// 0), and `-evalue` as the preliminary e-value.
#[cold]
#[inline(never)]
fn phi_link(args: &ResolvedBlastpArgs, search: &PhiSearch, first_length: usize) -> PhiLink {
    PhiLink {
        params: crate::core::link_hsps::EvenGapLinkParams::preliminary(stats::word_cutoff(
            args.gap_trigger_bits,
            &search.karlin,
            search.cutoff,
        )),
        context: stats::link_context(
            &search.karlin,
            first_length,
            search.pattern.min_match_length,
            search.search_space,
        ),
        prelim_evalue: args.evalue,
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:476-593
/// The preliminary HSPs of the search `search` on one subject (`subject`: its `length` letters,
/// then its sentinel) as NCBI's preliminary stage leaves them for the hit lists, with the
/// subject's count of pattern hits (NCBI's `lookup_hits`): a subject of at most `MAX_DBSEQ_LEN`
/// letters searched whole (`PhiSearch::prelim`), a longer one in NCBI's overlapping parts
/// (`long_subject_prelim`); then psiblast's `-sum_stats true` (`PhiSearch::link_preliminary`).
/// The one producer of a subject's preliminary list; each HSP the hit lists keep carries what the
/// traceback reads of it besides its extent and score (`PhiPrelimTag`), so the traceback aligns
/// the kept HSPs without searching the subject again.
fn subject_prelim(
    search: &PhiSearch,
    subject: &[u8],
    length: usize,
    scratch: &mut PssmGapScratch,
) -> std::result::Result<(Vec<PhiHsp>, usize), PhiError> {
    let (mut hsps, hits) = if length > crate::core::subject_split::MAX_DBSEQ_LEN {
        long_subject_prelim(search, subject, length, scratch)?
    } else {
        search.prelim(subject, length, scratch)?
    };
    search.link_preliminary(&mut hsps, length);
    Ok((hsps, hits))
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:221-276
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:516-593
/// A subject longer than `MAX_DBSEQ_LEN` in NCBI's parts (`HardSplitState` of the full range: parts
/// of `MAX_DBSEQ_LEN` letters overlapping by `DBSEQ_CHUNK_OVERLAP`, the last to the end), each
/// searched as a subject of its own letters (`PhiSearch::prelim` on the subject from the part's
/// start: its pattern hits counted, a hit in an overlap once per part, and its alignments ending at
/// the part's ends), its HSPs moved by the part's start (`Blast_HSPListAdjustOffsets`) and merged
/// into the parts before by blastp's merge of a split subject (`merge_prelim_subject_chunks`,
/// `Blast_HSPListsMerge` with the part's overlap). An HSP merged with one of the next part keeps
/// its own occurrence and subject hit length (`pat_info`), and takes the other's pattern starts
/// and score where that scores higher (`s_BlastMergeTwoHSPs`), which the traceback aligns from.
#[cold]
#[inline(never)]
fn long_subject_prelim(
    search: &PhiSearch,
    subject: &[u8],
    length: usize,
    scratch: &mut PssmGapScratch,
) -> std::result::Result<(Vec<PhiHsp>, usize), PhiError> {
    use crate::core::subject_split::{HardSplitState, DBSEQ_CHUNK_OVERLAP};
    let mut split = HardSplitState::default();
    split.start(length, vec![(0, length as i32)], false);
    // Every part's HSPs, by the index that their preliminary view carries through the merge.
    let mut found: Vec<PhiHsp> = Vec::new();
    let mut combined: Vec<BlastpPreliminaryHsp> = Vec::new();
    let mut incoming: Vec<BlastpPreliminaryHsp> = Vec::new();
    let mut hits = 0;
    while let Some(part) = split.next_chunk(DBSEQ_CHUNK_OVERLAP) {
        let offset = part.offset as i32;
        let (hsps, part_hits) = search.prelim(&subject[part.offset..], part.letters(), scratch)?;
        hits += part_hits;
        if hsps.is_empty() {
            continue;
        }
        incoming.clear();
        for mut hsp in hsps {
            hsp.subject_start += offset;
            hsp.subject_end += offset;
            hsp.s_pattern_offset += offset;
            incoming.push(with_part_index(
                preliminary_of(&hsp, 0, 0, 0).hsp,
                found.len(),
            ));
            found.push(hsp);
        }
        super::prelim_kernel::merge_prelim_subject_chunks(
            &mut combined,
            &mut incoming,
            offset,
            part.overlap as i32,
            true,
        );
    }
    let hsps = combined
        .iter()
        .map(|merged| {
            let own = &found[part_index(merged)];
            phi_hsp_of(merged, 0.0, phi_tag_of(own))
        })
        .collect();
    Ok((hsps, hits))
}

/// The part HSP `hsp` with its index `index` in `long_subject_prelim`'s list of every part's HSPs,
/// carried through the merge of the parts in `query_frame` as `index + 1`: the merge
/// (`merge_prelim_subject_chunks`) compares `query_context` and `subject_frame`, never
/// `query_frame`, and keeps the first HSP's `query_frame` when it merges two.
fn with_part_index(mut hsp: BlastpPreliminaryHsp, index: usize) -> BlastpPreliminaryHsp {
    hsp.query_frame = index
        .checked_add(1)
        .and_then(|value| i32::try_from(value).ok())
        .expect("a PHI part HSP index in Int4 range");
    hsp
}

/// The index that `with_part_index` gave the merged part HSP `hsp`.
fn part_index(hsp: &BlastpPreliminaryHsp) -> usize {
    usize::try_from(hsp.query_frame)
        .ok()
        .and_then(|value| value.checked_sub(1))
        .expect("every PHI part HSP carries its index")
}

/// The PHI-BLAST values of `hsp` that its preliminary view carries to the traceback.
fn phi_tag_of(hsp: &PhiHsp) -> PhiPrelimTag {
    PhiPrelimTag {
        occurrence: hsp.occurrence,
        s_pattern_length: hsp.s_pattern_length,
        num: hsp.num,
    }
}

/// The `PhiHsp` that the preliminary HSP `hsp` with e-value `e_value` and PHI-BLAST values `tag`
/// stands for (the inverse of `preliminary_of` with `XPrelimHsp::with_phi_tag`): its extent and
/// score, its pattern starts (`gapped_query_start`, `gapped_subject_start`), no edit script.
fn phi_hsp_of(hsp: &BlastpPreliminaryHsp, e_value: f64, tag: PhiPrelimTag) -> PhiHsp {
    PhiHsp {
        occurrence: tag.occurrence,
        s_pattern_length: tag.s_pattern_length,
        q_pattern_offset: hsp.gapped_query_start,
        s_pattern_offset: hsp.gapped_subject_start,
        query_start: hsp.query_start,
        query_end: hsp.query_end,
        subject_start: hsp.subject_start,
        subject_end: hsp.subject_end,
        score: hsp.raw_score,
        evalue: e_value,
        bit_score: 0.0,
        num: tag.num,
        edit_script: Vec::new(),
    }
}

/// The preliminary HSP that the hit lists keep for a PHI HSP of query `q_idx` and subject
/// `s_idx`: its extent, score and preliminary e-value (0 unless `-sum_stats true` links the
/// subject's HSPs, `PhiSearch::link_preliminary`).
fn preliminary_of(hsp: &PhiHsp, q_idx: usize, s_idx: usize, query_length: usize) -> XPrelimHsp {
    XPrelimHsp {
        hsp: BlastpPreliminaryHsp {
            query_start: hsp.query_start,
            query_end: hsp.query_end,
            subject_start: hsp.subject_start,
            subject_end: hsp.subject_end,
            gapped_query_start: hsp.q_pattern_offset,
            gapped_subject_start: hsp.s_pattern_offset,
            raw_score: hsp.score,
            query_context: q_idx as i32,
            query_frame: 0,
            subject_frame: 0,
            query_length,
            q_idx: q_idx as u32,
            s_idx: s_idx as u32,
        },
        e_value: hsp.evalue,
    }
}

/// The preliminary stage of a PHI-BLAST search (`PHIBlastWordFinder` and `PHIGetGappedScore`):
/// each subject's pattern hits against every query occurrence (`PhiSearch::prelim`), the HSPs at
/// the cutoff or above kept by the preliminary hit lists (blastp's collector, or the writer of
/// `-culling_limit` / `-best_hit_*`), and the subject's hits counted for the traceback. A
/// database is read in blocks as blastp's (`database::search_blocks`), a subject set in turn.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1016-1046
#[cold]
#[inline(never)]
#[allow(clippy::too_many_arguments)]
pub(super) fn phi_prelim(
    phi: &PhiCall,
    contexts: &[QueryContext],
    window: i32,
    new_scratch: &(dyn Fn() -> BlastpSubjectScratch + Sync),
    database: Option<&database::BlastpDatabase>,
    subjects: &[EncodedProtein],
    pool: &crate::utils::threading::SearchPool<'_>,
    prelim_filter: Option<&mut PrelimFilter>,
    prelim_hitlist_size: usize,
    x_compact_hit_lists: &mut [Option<BlastpHitList<XPrelimHsp>>],
) -> Result<()> {
    // Without NCBI's Karlin block nothing is searched (`PhiCall::no_statistics`).
    if phi.searches.iter().all(Option::is_none) {
        return Ok(());
    }
    let process_subject = |scratch: &mut BlastpSubjectScratch,
                           s_idx: usize,
                           subject: BlastpSubjectRef<'_>,
                           subject_result: &mut BlastpSubjectResult| {
        let letters = &subject.aa_seq[1..];
        let mut counted = false;
        for (q_idx, search) in phi.searches.iter().enumerate() {
            // A query without letters: its batch's query with letters is searched (`PhiBatch`).
            let Some(search) = search else {
                continue;
            };
            let found = PHI_SCRATCH
                .with(|own| subject_prelim(search, letters, subject.aa_len, &mut own.borrow_mut()));
            let (hsps, hits) = match found {
                Ok(found) => found,
                Err(PhiError::Refusal(message)) | Err(PhiError::Ncbi(message)) => {
                    let mut refusal = phi.refusal.lock().unwrap_or_else(|e| e.into_inner());
                    if refusal.as_ref().is_none_or(|(noted, _)| s_idx < *noted) {
                        *refusal = Some((s_idx, message));
                    }
                    return;
                }
            };
            // The hits are the subject's, whatever the query: counted once per subject.
            if !counted {
                scratch.counted += hits as u64;
                counted = true;
            }
            if hsps.is_empty() {
                continue;
            }
            let query_length = contexts[q_idx].aa_len;
            let mut list = BlastpHspList {
                oid: s_idx as u32,
                query_index: q_idx as u32,
                hsps: hsps
                    .iter()
                    .map(|hsp| {
                        preliminary_of(hsp, q_idx, s_idx, query_length)
                            .with_phi_tag(phi_tag_of(hsp))
                    })
                    .collect(),
                best_evalue: 0.0,
            };
            // 0 without sum statistics; the linked sets' best (`BLAST_LinkHsps`) with them.
            update_best_evalue(&mut list);
            subject_result.x_compact_hsp_lists.push((q_idx, list));
        }
    };
    let stop = pool.stop();
    #[cfg(test)]
    stop.note("PHI");
    let searched = match (database, prelim_filter) {
        (Some(database), None) => database::search_blocks(
            database,
            pool,
            window,
            &new_scratch,
            &process_subject,
            &mut PrelimCollector {
                x_compact_hit_lists,
                prelim_hitlist_size,
            },
        ),
        (Some(database), Some(filter)) => database::search_blocks(
            database,
            pool,
            window,
            &new_scratch,
            &process_subject,
            filter,
        ),
        // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1409-1498
        (None, mut prelim_filter) => {
            let mut scratch = new_scratch();
            let mut subject_result = BlastpSubjectResult::new(0);
            for (s_idx, subject) in subjects.iter().enumerate() {
                if stop.asked() {
                    break;
                }
                process_subject(
                    &mut scratch,
                    s_idx,
                    BlastpSubjectRef::of(subject),
                    &mut subject_result,
                );
                if let Some(filter) = prelim_filter.as_deref_mut() {
                    filter.add(&mut subject_result);
                    continue;
                }
                for (q_idx, list) in subject_result.x_compact_hsp_lists.drain(..) {
                    x_compact_hit_lists[q_idx]
                        .get_or_insert_with(|| BlastpHitList::new(prelim_hitlist_size))
                        .update(list);
                }
            }
            Ok(ScanEnd {
                stopped_at: None,
                counted: scratch.counted,
            })
        }
    };
    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbimpl.cpp:339-344,699-707
    // The hits and a refusal of a sequence that NCBI's scan never read do not count (`ScanEnd`).
    let end = searched?;
    stop.check()?;
    phi.lookup_hits
        .fetch_add(end.counted as i64, Ordering::Relaxed);
    match phi.refusal.lock().unwrap_or_else(|e| e.into_inner()).take() {
        Some((s_idx, message)) if end.stopped_at.is_none_or(|end| s_idx < end as usize) => {
            anyhow::bail!("{message}");
        }
        _ => {}
    }
    Ok(())
}

/// The traceback of a PHI-BLAST search (`s_PHITracebackFromHSPList` of each kept list): the
/// subject's preliminary HSPs that survived in `list.hsps`, in their order, as the preliminary
/// stage left them (`phi_hsp_of` with their `PhiPrelimTag`), each traced with the final X-drop,
/// its e-value from the count of pattern hits of every scanned subject (`num_patterns_db`, NCBI's
/// `(Int4)` of its `Int8` sum), reaped by `-evalue`; the final HSPs with their counts
/// (`pssm_search::traceback0::final_hsp`), into the final hit lists as blastp's traceback inserts
/// them (`traceback::hit_lists_of_traced`). Each final HSP carries its `PhiOccurrenceIndex`
/// (`pat_info->index`, `Int4` range) for `PhiCall::split_occurrences`.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_traceback.c:780-815
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_traceback.c:1636-1641
#[cold]
#[inline(never)]
pub(super) fn phi_traceback(
    phi: &mut PhiCall,
    args: &ResolvedBlastpArgs,
    contexts: &[QueryContext],
    subjects: XRedoSubjects<'_>,
    compact_hit_lists: &mut [Option<BlastpHitList<XPrelimHsp>>],
    sorts_results: bool,
    stop: Stop<'_>,
) -> Result<Vec<Option<BlastpHitList>>> {
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1775-1778
    let num_patterns_db = phi.lookup_hits.load(Ordering::Relaxed) as i32;
    let mut traced: Vec<(usize, Option<BlastpHspList>)> = Vec::new();
    let mut scratch = PssmGapScratch::new();
    for (q_idx, hit_list) in compact_hit_lists.iter_mut().enumerate() {
        let Some(hit_list) = hit_list.take() else {
            continue;
        };
        let search = phi.searches[q_idx]
            .as_ref()
            .expect("the hit list of a searched query");
        let ctx = &contexts[q_idx];
        let query_nomask = super::query_nomask_sequence(ctx);
        let count = hit_list.hsplist_count;
        for list in hit_list.hsplist_array.into_iter().take(count) {
            if list.hsps.is_empty() {
                traced.push((q_idx, None));
                continue;
            }
            stop.check()?;
            // The subject's letters and the sentinel after them, read in place as the
            // preliminary stage reads them (no copy).
            let read = subjects.read(list.oid)?;
            let subject = subjects.residues_and_sentinel(list.oid, &read);
            let residues = read.residues();
            let hsps = list
                .hsps
                .iter()
                .map(|prelim| {
                    let tag = prelim
                        .phi_tag()
                        .expect("every PHI preliminary HSP carries its PhiPrelimTag");
                    phi_hsp_of(&prelim.hsp, prelim.e_value, tag)
                })
                .collect();
            let kept = search
                .traceback(
                    subject,
                    residues.len(),
                    hsps,
                    num_patterns_db,
                    args.evalue,
                    &mut scratch,
                )
                .map_err(|error| match error {
                    PhiError::Refusal(message) | PhiError::Ncbi(message) => {
                        anyhow::anyhow!("{message}")
                    }
                })?;
            if kept.is_empty() {
                traced.push((q_idx, None));
                continue;
            }
            let hsps = kept
                .into_iter()
                .map(|hsp| {
                    let mut preliminary =
                        preliminary_of(&hsp, q_idx, list.oid as usize, ctx.aa_len).hsp;
                    preliminary.query_end = hsp.query_end;
                    preliminary.subject_end = hsp.subject_end;
                    let mut final_hsp = phi_final_hsp(
                        &preliminary,
                        hsp.edit_script,
                        query_nomask,
                        residues,
                        args.scoring.matrix,
                    );
                    final_hsp.e_value = hsp.evalue;
                    final_hsp.bit_score = hsp.bit_score;
                    // The linked set's size of `-sum_stats true` (`sum_n`), kept from the
                    // preliminary stage: the PHI traceback does not link again.
                    final_hsp.num = hsp.num;
                    final_hsp.with_phi_occurrence(PhiOccurrenceIndex::new(hsp.occurrence))
                })
                .collect();
            let mut traced_list = BlastpHspList {
                oid: list.oid,
                query_index: list.query_index,
                hsps,
                best_evalue: 0.0,
            };
            update_best_evalue(&mut traced_list);
            traced.push((q_idx, Some(traced_list)));
        }
    }
    Ok(super::traceback::hit_lists_of_traced(
        traced,
        compact_hit_lists.len(),
        args.traceback_hitlist_size(),
        sorts_results,
    ))
}

/// The final HSP of a traced PHI-BLAST HSP (`pssm_search::traceback0::final_hsp`) on the letters
/// `query` and `subject`. The edit script of an HSP that the merge of a long subject's parts gave
/// the pattern starts of another occurrence (`long_subject_prelim`) may read past the last letter
/// of either (`BlastpHsp::seqalign_ends`): its counts then read the gap residue there and compare
/// the rows as NCBI's reports do (`padded_final_hsp`).
#[inline]
fn phi_final_hsp(
    preliminary: &BlastpPreliminaryHsp,
    edit_script: Vec<GapEditOp>,
    query: &[u8],
    subject: &[u8],
    matrix: ScoringMatrix,
) -> BlastpHsp {
    let (q_end, s_end) = edit_script_ends(
        preliminary.query_start as usize,
        preliminary.subject_start as usize,
        &edit_script,
    );
    let mut hsp = if q_end <= query.len() && s_end <= subject.len() {
        crate::algorithm::pssm_search::traceback0::final_hsp(
            preliminary,
            edit_script,
            query,
            subject,
            matrix,
        )
    } else {
        padded_final_hsp(
            preliminary,
            edit_script,
            query,
            subject,
            matrix,
            q_end,
            s_end,
        )
    };
    hsp.seqalign_ends_from_ops = (q_end, s_end) != (hsp.q_end, hsp.s_end);
    hsp
}

// NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnvec.cpp:282-300
// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:1006-1020
/// `phi_final_hsp` of an edit script that reads up to the 0-based ends `q_end` and `s_end`, past
/// the last letter of `query` or `subject`: the counts on the letters followed by gap residues
/// up to those ends, the gap character that NCBI's alignment vector shows there. NCBI's core
/// counts no identities for PHI-BLAST (`s_PHITracebackFromHSPList`); its reports compare the
/// rows, where a gap residue facing a gap of the other row (an insertion past the query's end, a
/// deletion past the subject's) is an identity and a positive, as the recount of the reports
/// counts it where it counts the HSP again (`recount_shown_identities` of a PHI-BLAST call).
#[cold]
#[inline(never)]
fn padded_final_hsp(
    preliminary: &BlastpPreliminaryHsp,
    edit_script: Vec<GapEditOp>,
    query: &[u8],
    subject: &[u8],
    matrix: ScoringMatrix,
    q_end: usize,
    s_end: usize,
) -> BlastpHsp {
    use crate::utils::matrix::ncbistdaa::GAP;
    // Only a sequence whose letters end before the edit script's is copied.
    fn padded(letters: &[u8], end: usize) -> std::borrow::Cow<'_, [u8]> {
        if end <= letters.len() {
            return std::borrow::Cow::Borrowed(letters);
        }
        let mut padded = Vec::with_capacity(end);
        padded.extend_from_slice(letters);
        padded.resize(end, GAP);
        std::borrow::Cow::Owned(padded)
    }
    let (query, subject) = (padded(query, q_end), padded(subject, s_end));
    let mut hsp = crate::algorithm::pssm_search::traceback0::final_hsp(
        preliminary,
        edit_script,
        &query,
        &subject,
        matrix,
    );
    // The internal gap columns whose other row shows a gap residue: identities and positives of
    // the rows. End gaps are rendered as spaces, not `-`, so they do not match a `-` gap residue
    // on the other row (`alnvec.cpp:361-373`).
    let ops = hsp.gap_info.as_deref().unwrap_or_default();
    let q_span = crate::report::serial::seqalign::row_end_gaps(
        ops,
        crate::report::serial::seqalign::AlignRow::Query,
    )
    .span(hsp.length);
    let s_span = crate::report::serial::seqalign::row_end_gaps(
        ops,
        crate::report::serial::seqalign::AlignRow::Subject,
    )
    .span(hsp.length);
    let (mut q, mut s, mut col) = (
        preliminary.query_start as usize,
        preliminary.subject_start as usize,
        0usize,
    );
    let mut facing_gaps = 0usize;
    for op in ops {
        let n = op.num() as usize;
        match *op {
            GapEditOp::Sub(_) => {
                q += n;
                s += n;
                col += n;
            }
            GapEditOp::Ins(_) => {
                for offset in 0..n {
                    let c = col + offset;
                    if c >= s_span.0 && c < s_span.1 && query[q + offset] == GAP {
                        facing_gaps += 1;
                    }
                }
                q += n;
                col += n;
            }
            GapEditOp::Del(_) => {
                for offset in 0..n {
                    let c = col + offset;
                    if c >= q_span.0 && c < q_span.1 && subject[s + offset] == GAP {
                        facing_gaps += 1;
                    }
                }
                s += n;
                col += n;
            }
        }
    }
    if facing_gaps > 0 {
        hsp.num_ident += facing_gaps;
        hsp.num_positives += facing_gaps;
        hsp.mismatch -= facing_gaps as i64;
        hsp.identity = (hsp.num_ident as f64 * 100.0) / hsp.length as f64;
    }
    hsp
}

// NCBI reference (598d8ae6): c++/src/objects/seq/seq_align_mapper_base.cpp:1100-1233
// NCBI reference (598d8ae6): c++/src/objects/seq/seq_align_mapper_base.cpp:3082-3097
// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:811-849
// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:1100-1122
// NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnvec.cpp:361-373
/// Truncates one `-subject` PHI-BLAST HSP whose edit script runs past `subject_len`:
/// - `Sub` subject positions `>= subject_len` become subject gaps (`Ins`, merged with adjacent
///   `Ins` as `CAlnMap::GetAlnChunks` merges consecutive gap segments on one row);
/// - trailing `Del` subject positions `>= subject_len` become trailing all-gap columns
///   (`starts = [-1, -1]` in NCBI's mapped Dense-seg, carried as `hsp.length - ops_len` and
///   rendered as spaces on both rows);
/// - scores are invalidated (`x_InvalidateScores`: `raw_score = -1`, `bit_score = -1.0`,
///   `e_value = -1.0`, `num = 1`, and `qcovhsp` reads the Seq-align query span via `hsp.q_end`);
/// - identities, positives, gaps, gap openings and mismatches are recounted on the remapped rows
///   with end gaps on both rows read as spaces (`b' '`).
#[cold]
#[inline(never)]
fn remap_hsp_subject_past_end(
    hsp: &mut BlastpHsp,
    subject_len: usize,
    queries: super::ShownQueries<'_>,
    shown_subjects: super::ShownSubjects<'_>,
    matrix: ScoringMatrix,
) {
    let (seqalign_q_end, _) = hsp.seqalign_ends();
    let ops = hsp.gap_info.as_deref().unwrap_or_default();
    let mut remapped: Vec<GapEditOp> = Vec::with_capacity(ops.len() + 1);
    let mut s = hsp.s_start.saturating_sub(1);
    let mut both_gaps = 0usize;
    let push_ins = |out: &mut Vec<GapEditOp>, count: u32| {
        if let Some(GapEditOp::Ins(prev)) = out.last_mut() {
            *prev += count;
        } else {
            out.push(GapEditOp::Ins(count));
        }
    };
    for &op in ops {
        let n = op.num() as usize;
        match op {
            GapEditOp::Sub(count) => {
                if s + n <= subject_len {
                    remapped.push(GapEditOp::Sub(count));
                } else if s < subject_len {
                    let keep = subject_len - s;
                    remapped.push(GapEditOp::Sub(keep as u32));
                    push_ins(&mut remapped, (n - keep) as u32);
                } else {
                    push_ins(&mut remapped, count);
                }
                s += n;
            }
            GapEditOp::Ins(count) => push_ins(&mut remapped, count),
            GapEditOp::Del(count) => {
                if s + n <= subject_len {
                    remapped.push(GapEditOp::Del(count));
                } else if s < subject_len {
                    let keep = subject_len - s;
                    remapped.push(GapEditOp::Del(keep as u32));
                    both_gaps += n - keep;
                } else {
                    both_gaps += n;
                }
                s += n;
            }
        }
    }
    let ops_len: usize = remapped.iter().map(|op| op.num() as usize).sum();
    let q_span = crate::report::serial::seqalign::row_end_gaps(
        &remapped,
        crate::report::serial::seqalign::AlignRow::Query,
    )
    .span(ops_len);
    let s_span = crate::report::serial::seqalign::row_end_gaps(
        &remapped,
        crate::report::serial::seqalign::AlignRow::Subject,
    )
    .span(ops_len);
    let query = queries.letters(hsp.q_idx as usize);
    let subject = shown_subjects.letters(hsp.s_idx as usize);
    let compared = query
        .map(super::ShownLetters::case)
        .unwrap_or_default()
        .compared_letters();
    let (mut q_index, mut s_index) = (hsp.q_start.saturating_sub(1), hsp.s_start.saturating_sub(1));
    let (mut col, mut num_ident, mut num_positives, mut gaps, mut gapopen) = (0usize, 0, 0, 0, 0);
    for &op in &remapped {
        let n = op.num() as usize;
        let (in_query, in_subject) = match op {
            GapEditOp::Sub(_) => (true, true),
            GapEditOp::Del(_) => {
                gapopen += 1;
                gaps += n;
                (false, true)
            }
            GapEditOp::Ins(_) => {
                gapopen += 1;
                gaps += n;
                (true, false)
            }
        };
        for _ in 0..n {
            let q_ch = if in_query {
                let raw = query.and_then(|q| q.get(q_index)).unwrap_or(b'-');
                compared[usize::from(raw)]
            } else if col < q_span.0 || col >= q_span.1 {
                b' '
            } else {
                b'-'
            };
            let s_ch = if in_subject {
                subject
                    .and_then(|sub| sub.get(s_index))
                    .unwrap_or(b'-')
                    .to_ascii_uppercase()
            } else if col < s_span.0 || col >= s_span.1 {
                b' '
            } else {
                b'-'
            };
            if q_ch == s_ch {
                num_ident += 1;
                num_positives += 1;
            } else if crate::utils::matrix::protein_display_score(matrix, q_ch, s_ch) > 0 {
                num_positives += 1;
            }
            q_index += usize::from(in_query);
            s_index += usize::from(in_subject);
            col += 1;
        }
    }
    let total_length = ops_len + both_gaps;
    if both_gaps > 0 {
        // Both rows show the end character (space) on trailing all-gap columns: `b' ' == b' '`
        // counts as an identity and positive in NCBI's tabular and pairwise reports, while
        // `GetAlignLengths` excludes these columns as query end gaps (`within_query_range_for_score`).
        num_ident += both_gaps;
        num_positives += both_gaps;
        gaps += both_gaps;
        gapopen += 1;
    }
    hsp.gap_info = Some(remapped);
    hsp.q_end = seqalign_q_end;
    hsp.s_end = subject_len;
    hsp.seqalign_ends_from_ops = false;
    hsp.length = total_length;
    hsp.num_ident = num_ident;
    hsp.num_positives = num_positives;
    hsp.gapopen = gapopen;
    hsp.mismatch = total_length as i64 - (num_ident + gaps) as i64;
    hsp.identity = if total_length > 0 {
        (num_ident as f64 * 100.0) / total_length as f64
    } else {
        0.0
    };
    hsp.raw_score = -1;
    hsp.bit_score = -1.0;
    hsp.e_value = -1.0;
    hsp.num = 1;
}

/// The pattern occurrence of a traced PHI-BLAST HSP (`BlastpHsp::with_phi_occurrence`, taken off
/// it), by which `split_hit_list_by_occurrence` places it (`PhiCall::split_occurrences`,
/// `PhiCall::pssm_input`).
fn traced_occurrence(_oid: u32, hsp: &mut BlastpHsp) -> usize {
    hsp.take_phi_occurrence()
        .expect("every PHI HSP carries a PhiOccurrenceIndex from phi_traceback")
        .index()
}

/// Splits a query's final hit list into one hit list per pattern occurrence
/// (`PHIBlast_HSPResultsSplit`): each surviving HSP is placed in the hit list of its occurrence
/// (`occurrence_of(oid, hsp)`), preserving each subject's HSP order, and each non-empty
/// occurrence hit list is sorted by `s_EvalueCompareHSPLists` (best e-value 0, then top score,
/// then the higher subject first).
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:3572-3632
#[cold]
#[inline(never)]
pub(super) fn split_hit_list_by_occurrence(
    hit_list: Option<&mut BlastpHitList>,
    num_occurrences: usize,
    mut occurrence_of: impl FnMut(u32, &mut BlastpHsp) -> usize,
) -> Vec<Option<BlastpHitList>> {
    let mut parts: Vec<Option<BlastpHitList>> = vec![None; num_occurrences];
    let Some(hit_list) = hit_list else {
        return parts;
    };
    for list in hit_list
        .hsplist_array
        .iter_mut()
        .take(hit_list.hsplist_count)
    {
        let mut by_occ: BTreeMap<usize, Vec<BlastpHsp>> = BTreeMap::new();
        for hsp in &mut list.hsps {
            let occ = occurrence_of(list.oid, hsp);
            debug_assert!(
                occ < num_occurrences,
                "PHI occurrence {occ} out of range {num_occurrences}"
            );
            if occ < num_occurrences {
                by_occ.entry(occ).or_default().push(hsp.clone());
            }
        }
        for (occ, hsps) in by_occ {
            // NCBI's lists of the split keep the best e-value of a new list, 0
            // (`Blast_HSPListNew`), which the sort below reads: they sort by their first HSP's
            // score, then by subject.
            let part = parts[occ].get_or_insert_with(|| BlastpHitList::new(1));
            part.hsplist_array.push(BlastpHspList {
                oid: list.oid,
                query_index: list.query_index,
                hsps,
                best_evalue: 0.0,
            });
            part.hsplist_count += 1;
        }
    }
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:3626-3629
    for part in parts.iter_mut().flatten() {
        part.hsplist_max = part.hsplist_count;
        part.sort_by_evalue();
    }
    parts
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_setup.c:752-761
/// The batch's context 0 as the search strategy's `EffectiveSearchSpace` option reads it
/// (`CallRequests::set_searched`) for the batch whose first query is `first`: the pattern's search
/// space of its search (`PhiSearch::search_space`, the footers' value, `phi_footers`) and the first
/// query's length (0 for a context that is not valid, as `context0_searched` gives it); `None`
/// where nothing is searched (`no_statistics`).
pub(super) fn request_searched(
    phi: &PhiCall,
    contexts: &[QueryContext],
    query_valid: &[bool],
    first: usize,
) -> Option<crate::report::archive::SearchedContext0> {
    let search = phi.search_of(phi.batch_at(first)?)?;
    Some(crate::report::archive::SearchedContext0 {
        space: search.search_space,
        query_length: if query_valid[first] {
            contexts[first].aa_len as i64
        } else {
            0
        },
    })
}

/// PHI-BLAST's round 1 of psiblast's rounds (item PS8b): the context 0 of its one query batch as
/// the options handle keeps it after the search (`request_searched`), for the archives of the
/// later rounds (`RoundOutcome::phi_handle`); a query is valid where its context is
/// (`call_setup::call_lookup`'s rule).
#[cold]
#[inline(never)]
pub(super) fn round_handle(
    phi: &PhiCall,
    contexts: &[QueryContext],
) -> Option<crate::report::archive::SearchedContext0> {
    let mut query_valid = vec![true; phi.searches.len()];
    for context in contexts {
        if !context.is_valid {
            query_valid[context.q_idx as usize] = false;
        }
    }
    request_searched(phi, contexts, &query_valid, 0)
}

/// The footers of PHI-BLAST's outfmt 0 report: each searched query's ungapped and gapped Karlin
/// blocks are the pattern's (`s_PHIScoreBlkFill`: Lambda, K and H of the table, in both), its
/// search space the pattern's (`PhiSearch::search_space`, which the search strategy's requests
/// carry too, `CallRequests::set_searched`), and the Gumbel columns, where the report prints them
/// (no `-searchsp`), zeros (PHI-BLAST's Gumbel block is not filled). Which footer a batch's report
/// writes is `PhiCall::footer`'s (without the table's Karlin block, the -1 blocks of a query that
/// is not searched; a first query without letters has no Karlin block).
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_setup.c:504-506
/// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:445-478
pub(super) fn phi_footers(
    phi: &PhiCall,
    queries: &mut [crate::report::BlastpPairwiseQuery],
    report: &mut crate::report::BlastpPairwiseReport,
) {
    let karlin =
        |search: &PhiSearch, base: crate::stats::KarlinParams| crate::stats::KarlinParams {
            lambda: search.karlin.lambda,
            k: search.karlin.k,
            h: search.karlin.h,
            ..base
        };
    for (query, search) in queries.iter_mut().zip(&phi.searches) {
        if let Some(search) = search {
            query.ungapped_karlin = karlin(search, query.ungapped_karlin);
            query.effective_search_space = search.search_space;
        }
    }
    if let Some(search) = phi.searches.iter().flatten().next() {
        report.gapped_karlin = karlin(search, report.gapped_karlin);
    }
    report.gumbel = report.gumbel.map(|gumbel| crate::stats::BlastGumbelBlk {
        a: 0.0,
        alpha: 0.0,
        sigma: 0.0,
        a_un: 0.0,
        alpha_un: 0.0,
        ..gumbel
    });
}

#[cfg(test)]
#[path = "phi_hooks_tests.rs"]
mod tests;
