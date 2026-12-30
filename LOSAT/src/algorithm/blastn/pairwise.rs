//! The BLASTN pairwise report (outfmt 0): the displayed alignment of every HSP of the final
//! hit list, and the per-query statistics that the report prints.

use std::iter::repeat_n;

use crate::blastinput::fasta_reader::FastaRecord;
use anyhow::{ensure, Context, Result};

use crate::common::GapEditOp;
#[cfg(test)]
use crate::core::blast_encoding::encode_iupac_to_blastna;
use crate::report::pairwise::PairwiseHit;
use crate::report::query_anchored::{shown_residue, LocRow, MaskSeek};
use crate::report::row_letters::{shown_gap_columns, ColumnRuns, RowSide};
use crate::stats::{
    compute_karlin_params_ungapped, score_freq_profile_from_probabilities, KarlinParams,
};
use crate::utils::dust::MaskedInterval;

use super::alignment::build_blastna_matrix;
use super::hsp::{BlastnHitList, BlastnHsp, BlastnHspList};
use super::lookup::reverse_complement_in_place;
use super::x_subject_store::{hold_gap_character, SubjectLetters};

// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_seqalign.cpp:1520-1534
// NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnvec.cpp:108-124
// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_fasta_input.cpp:458-460
/// The letters of a query's record as NCBI's reports read them (the `CSeqVector` of the query's
/// Bioseq: the whole record, also where `-query_loc` searched an interval of it) and the record
/// position of the searched letters' first (the interval's start, by which `RemapToQueryLoc`
/// moves the query row of every Seq-align; 0 without `-query_loc`).
#[derive(Clone, Copy)]
pub(crate) struct QueryRecord<'a> {
    pub letters: &'a [u8],
    pub offset: usize,
}

/// The query records of a report call as its rows read them (`QueryRecord`): the searched records,
/// and with `-query_loc` the input records, whole, whose intervals they are.
#[derive(Clone, Copy)]
pub(crate) struct QueryRecords<'a> {
    /// The searched records (with `-query_loc`, the intervals' letters).
    searched: &'a [FastaRecord],
    /// Where each searched query lies in its record, and its input position.
    query_input: &'a crate::blastinput::seq_range::QueryInput,
    /// The input records from input position `first` on (read with `-query_loc` only).
    input: &'a [FastaRecord],
    first: usize,
}

impl<'a> QueryRecords<'a> {
    /// The records of the searched queries `searched` placed by `query_input`, of which `input`
    /// holds the input records from input position `first` on.
    pub(crate) fn new(
        searched: &'a [FastaRecord],
        query_input: &'a crate::blastinput::seq_range::QueryInput,
        input: &'a [FastaRecord],
        first: usize,
    ) -> Self {
        Self {
            searched,
            query_input,
            input,
            first,
        }
    }

    /// The searched records.
    pub(crate) fn searched(&self) -> &'a [FastaRecord] {
        self.searched
    }

    /// The record of searched query `q_idx` (`None` for a query the call does not hold).
    pub(crate) fn record(&self, q_idx: usize) -> Option<QueryRecord<'a>> {
        let searched = self.searched.get(q_idx)?;
        if !self.query_input.placements.ranged() {
            return Some(QueryRecord {
                letters: searched.seq(),
                offset: 0,
            });
        }
        let record = self
            .input
            .get(self.query_input.ordinal(q_idx).checked_sub(self.first)?)?;
        Some(QueryRecord {
            letters: record.seq(),
            offset: self.query_input.placements.offset(q_idx),
        })
    }
}

/// The regions that the report prints in lowercase.
pub(crate) struct DisplayMasks<'a> {
    /// Per query, on its plus strand of the searched letters: DUST and, with
    /// `-lcase_masking`, the input lowercase.
    pub query: &'a [Vec<MaskedInterval>],
    /// Where each query's searched letters lie in its record (`-query_loc`).
    pub query_offsets: &'a crate::blastinput::seq_range::Placements,
    /// Per subject, with `-lcase_masking`: the input lowercase of the subject's record.
    pub subject: Option<&'a [Vec<MaskedInterval>]>,
    /// Of a database search with `-db_soft_mask` or `-db_hard_mask`: the masks that its rows
    /// show, by NCBI's Seq-id (`db_mask_search::DbRowMasks` of the stored masks of the search's
    /// algorithm, `BlastnDatabase::display_masks`).
    pub database: Option<&'a crate::algorithm::common::db_mask_search::DbRowMasks>,
}

impl<'a> Rows<'a> {
    /// The rows' inputs of a report call of `queries` and `subjects`, its shown masks made
    /// once for every window of its queries (`pairwise_hits`).
    // Kept out of line: this runs only for outfmt 0 or hit records, and inlining it into the
    // shared post-processing makes every BLASTN run compile it in Wasm hosts.
    #[inline(never)]
    pub(crate) fn new(
        queries: QueryRecords<'a>,
        subjects: SubjectLetters<'a>,
        masks: &DisplayMasks<'a>,
        subject_names: crate::report::record::SubjectNames<'a>,
        ungapped: bool,
    ) -> Self {
        let query_masks: Vec<Vec<MaskedInterval>> = masks
            .query
            .iter()
            .zip(queries.searched())
            .enumerate()
            .map(|(q_idx, (query_masks, query))| {
                shown_query_masks(
                    query_masks,
                    query.seq().len(),
                    masks.query_offsets.offset(q_idx),
                )
            })
            .collect();
        // A subject set's lowercase is merged first; a database's masks are read where a row is
        // made.
        let subject_masks = match (masks.database, masks.subject) {
            (Some(database), _) => Some(SubjectMasks::Database(database)),
            (None, Some(subject)) => Some(SubjectMasks::Records(
                subject.iter().map(|masks| merged(masks)).collect(),
            )),
            (None, None) => None,
        };
        Rows {
            queries,
            subjects,
            query_masks,
            subject_masks,
            subject_names,
            ungapped,
            found: Default::default(),
        }
    }

    /// These rows' inputs, where the scope `seen` finds a query for a reported sequence of a
    /// database search (by the call's query and the ordinal ids `ordinals`, by rank; `None` for
    /// a subject set): its rows show that query's letters and `Length=` its length (line RG item
    /// X7-3, as the tables', `found_rows_into`).
    pub(crate) fn with_found(
        self,
        seen: crate::report::query_bioseq::FoundFrom<'a>,
        ordinals: Option<&'a [u32]>,
    ) -> Self {
        Self {
            // A subject set's records are numbered by subject index (`ordinals` `None`; line
            // RG-XT item X7-6).
            found: (seen, ordinals),
            ..self
        }
    }
}

/// Every HSP of the final hit lists `hit_lists` (those of all queries of `rows`, or of a window
/// of them), in the order of the tabular formats (queries, then the subjects and HSPs of each
/// query as ranked), with its displayed rows; under `-html` (`html_masks`) each HSP's rows' masks
/// are added to `html_masks` in the same order (`report::pairwise::HtmlRowMasks`).
// Kept out of line: this runs only for outfmt 0 or hit records, and inlining it into the
// shared post-processing makes every BLASTN run compile it in Wasm hosts.
#[inline(never)]
pub(crate) fn pairwise_hits(
    hit_lists: &[Option<BlastnHitList>],
    rows: &Rows<'_>,
    x_pool: Option<&crate::utils::threading::SearchPool<'_>>,
    mut html_masks: Option<&mut Vec<crate::report::query_anchored::HspMasks>>,
) -> Result<Vec<PairwiseHit>> {
    let hsp_lists = hit_lists
        .iter()
        .flatten()
        .flat_map(|hit_list| &hit_list.hsplist_array);
    // EXPERIMENT (LOSAT_X_PAIRWISEPAR): each subject's list of each query on the pool, the rows
    // collected in the list order (`report::x_pairwise_par`); the same function of each list.
    #[cfg(all(
        feature = "parallel",
        any(not(target_arch = "wasm32"), feature = "wasm-threads")
    ))]
    if let Some(pool) = x_pool {
        use rayon::prelude::*;
        let lists: Vec<&BlastnHspList> = hsp_lists.collect();
        let html = html_masks.is_some();
        type ListRows = (
            Vec<PairwiseHit>,
            Option<Vec<crate::report::query_anchored::HspMasks>>,
        );
        let stop = pool.stop();
        let rows_of_lists: Vec<Result<ListRows>> = pool.install(|| {
            lists
                .par_iter()
                .map_init(
                    crate::report::query_anchored::HspMasks::default,
                    |masks, hsp_list| {
                        stop.check()?;
                        #[cfg(test)]
                        stop.note("rows");
                        let mut hits = Vec::with_capacity(hsp_list.hsps.len());
                        let mut list_masks = html.then(Vec::new);
                        rows.list(hsp_list, &mut hits, masks, list_masks.as_mut())?;
                        Ok((hits, list_masks))
                    },
                )
                .collect()
        });
        let mut hits = Vec::with_capacity(lists.iter().map(|list| list.hsps.len()).sum());
        for list_rows in rows_of_lists {
            let (mut list_hits, list_masks) = list_rows?;
            hits.append(&mut list_hits);
            if let (Some(table), Some(mut list_masks)) = (html_masks.as_deref_mut(), list_masks) {
                table.append(&mut list_masks);
            }
        }
        return Ok(hits);
    }
    #[cfg(not(all(
        feature = "parallel",
        any(not(target_arch = "wasm32"), feature = "wasm-threads")
    )))]
    let _ = x_pool;
    let mut hits = Vec::new();
    let mut masks = crate::report::query_anchored::HspMasks::default();
    let signal = crate::utils::stop::current();
    let stop = crate::utils::stop::Stop::of(&signal);
    for hsp_list in hsp_lists {
        stop.check()?;
        #[cfg(test)]
        stop.note("rows");
        rows.list(hsp_list, &mut hits, &mut masks, html_masks.as_deref_mut())?;
    }
    Ok(hits)
}

/// The windows of the queries `0..num_queries` whose outfmt 0 rows are made and written
/// together (`x_pairwise_par::query_windows` of the estimates of their HSPs' lengths in a report
/// of `line_length` columns a line, the report's `PairwiseConfig::line_length`, before any row is
/// made, with the budget of `x_pool`, `x_pairwise_par::window_bytes`).
#[inline(never)]
pub(crate) fn pairwise_windows(
    hit_lists: &[Option<BlastnHitList>],
    num_queries: usize,
    x_pool: Option<&crate::utils::threading::SearchPool<'_>>,
    line_length: usize,
) -> Vec<std::ops::Range<usize>> {
    use crate::report::x_pairwise_par::{query_estimate_of, query_windows, window_bytes};
    let estimates: Vec<usize> = (0..num_queries)
        .map(|q_idx| {
            query_estimate_of(
                hit_lists
                    .get(q_idx)
                    .and_then(Option::as_ref)
                    .into_iter()
                    .flat_map(|hit_list| &hit_list.hsplist_array)
                    .flat_map(|hsp_list| &hsp_list.hsps)
                    .map(|hsp| hsp.length),
                line_length,
            )
        })
        .collect();
    query_windows(&estimates, window_bytes(x_pool))
}

/// The displayed rows of one HSP (the query on its plus strand, the subject reverse-complemented
/// with it for a minus-strand HSP, upper case, no masking) for BLAST XML, which recounts its
/// identities from them (`algorithm::blastn::blast_xml`). The same function of the HSP as the
/// outfmt 0 rows, without a `PairwiseHit`, written into two buffers that the caller reuses.
pub(crate) fn xml_rows_into(
    hsp: &BlastnHsp,
    queries: QueryRecords<'_>,
    subjects: SubjectLetters<'_>,
    query_row: &mut Vec<u8>,
    subject_row: &mut Vec<u8>,
) -> Result<()> {
    let query = queries
        .record(hsp.q_idx as usize)
        .context("BLASTN HSP of an unknown query")?;
    let s_idx = hsp.s_idx as usize;
    subjects
        .records()
        .get(s_idx)
        .context("BLASTN HSP of an unknown subject")?;
    displayed_rows_into(
        hsp,
        query,
        (subjects.len(s_idx), subjects.held(s_idx)),
        |from, to| subjects.upper_letters(s_idx, from, to),
        query_row,
        subject_row,
    )
}

// NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnvec.cpp:116-121 (cited at
// `blastp::blast_engine::report_prep::HeldLetters`: the rows read the Bioseq that the scope
// gives for the Seq-align id)
/// `xml_rows_into` of an HSP of a reported sequence whose Bioseq NCBI's scope finds as a query
/// (line RG item X7-2b, `report::shown_bioseq::FoundBioseq`): the subject's row shows that
/// query's letters `found` (upper case) in the sequence's place, to their end (then the gap
/// character, `context_rows_into`). The found Bioseq is whole: its letters are read at the
/// Seq-align's coordinates, which lie past the HSP's searched subject offsets by the shift that
/// `run::shift_to_records` made (`BlastnHsp::subject_record_shift`): the start of a `-subject_loc`
/// interval where the remap moves the pair (line WUX item D-59-1), 0 where it keeps it at the
/// searched coordinates (`Placements::remap_offset`, line WUX item D-59-3).
pub(crate) fn found_rows_into(
    hsp: &BlastnHsp,
    queries: QueryRecords<'_>,
    found: &[u8],
    query_row: &mut Vec<u8>,
    subject_row: &mut Vec<u8>,
) -> Result<()> {
    let query = queries
        .record(hsp.q_idx as usize)
        .context("BLASTN HSP of an unknown query")?;
    let found = found_subject(hsp, found);
    displayed_rows_into(
        hsp,
        query,
        (found.len(), true),
        |from, to| found.get(from..to).unwrap_or_default().to_vec(),
        query_row,
        subject_row,
    )
}

/// What the displayed rows of an HSP read besides the HSP (`pairwise_hits`).
pub(crate) struct Rows<'a> {
    queries: QueryRecords<'a>,
    subjects: SubjectLetters<'a>,
    /// Per query, the shown masks (`shown_query_masks`).
    query_masks: Vec<Vec<MaskedInterval>>,
    /// The subject masks that the rows show (`Rows::subject_masks`); `None` without them.
    subject_masks: Option<SubjectMasks<'a>>,
    /// The subjects' Seq-align ids, which `x_FillLocList` compares with the queries' (`list`).
    subject_names: crate::report::record::SubjectNames<'a>,
    /// Whether the search is ungapped (`-ungapped`, Dense-diag Seq-aligns).
    ungapped: bool,
    /// The query Bioseqs that NCBI's scope finds for the reported sequences and, of a database
    /// search, their ordinal ids by rank (`None`: a subject set's, by subject index; line RG-XT
    /// item X7-6) (`Rows::with_found`; the default finds none).
    found: (
        crate::report::query_bioseq::FoundFrom<'a>,
        Option<&'a [u32]>,
    ),
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_seqalign.cpp:1568-1601
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1046-1052 and 1247-1250
// A subject set's masks are those of each record; a database search's are NCBI's map by the
// first Seq-id of each sequence, which every row reads by its Seq-align id: two sequences of
// one Seq-id (`-db "a b"`) both show the masks of the later in the hit list (line DBID hr2dl,
// D-11), as BLASTP and BLASTX show them (`db_mask_search::DbRowMasks`, D-13).
/// The subject masks of a report's rows.
enum SubjectMasks<'a> {
    /// Of a subject set with `-lcase_masking`: each record's merged lowercase, by subject index,
    /// of which `subject_mask_regions` shows those that meet a list's HSPs.
    Records(Vec<Vec<MaskedInterval>>),
    /// Of a masked database search: the masks its rows show, in their order
    /// (`DisplayMasks::database`).
    Database(&'a crate::algorithm::common::db_mask_search::DbRowMasks),
}

impl Rows<'_> {
    /// The shown masks of query `q_idx` (`shown_query_masks`), the query's `TMaskedQueryRegions`
    /// in record positions (the query-anchored reports, `algorithm::blastn::anchored`).
    pub(crate) fn query_masks(&self, q_idx: usize) -> &[MaskedInterval] {
        self.query_masks.get(q_idx).map_or(&[], Vec::as_slice)
    }

    // NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnvec.cpp:116-121 (cited at
    // `found_rows_into`)
    /// Where the letters that the rows of the call's query `q_idx` read for the subject `s_idx`
    /// lie in the subject's record, as BLASTP's `HeldLetters::placement`. Its readers are the
    /// subject lengths of outfmt 0 and of the caller's hit records (the `-subject_loc` lengths in
    /// `run::post_process_hits_and_write`) and the query-anchored sections' subject letters
    /// (`anchored`); outfmt 0's rows read `found_at` and the HSP's shift (`found_rows_into`).
    /// None where the rows read the Bioseq that the scope finds (`found_at`), whole, at the
    /// Seq-align's coordinates (the record's where `-subject_loc`'s remap moves the pair, the
    /// searched where it keeps it, `Placements::remap_offset`, line WUX item D-59-3;
    /// `found_rows_into` reads them past the HSP's searched offsets by the shift that
    /// `run::shift_to_records` made), with that Bioseq's length; else the subject's `-subject_loc`
    /// placement (`placements`), by whose start the rows of its own searched letters move, with
    /// its record's length (line WUX item D-59-1).
    pub(crate) fn subject_placement(
        &self,
        q_idx: usize,
        s_idx: u32,
        placements: &crate::blastinput::seq_range::Placements,
    ) -> Option<crate::blastinput::seq_range::RecordPlacement> {
        match self.found_at(q_idx, s_idx) {
            Some(_) => None,
            None => placements.get(s_idx as usize),
        }
    }

    // NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnvec.cpp:116-121
    /// The query Bioseq that the scope of the call's query `q_idx` finds for the reported
    /// sequence `s_idx` (by rank of a database search, by subject index of a `-subject` set, line
    /// RG-XT item X7-6; `with_found`): the one Bioseq whose letters and length outfmt 0's rows
    /// (`pairwise_hits`), `subject_placement` and the query-anchored sections
    /// (`algorithm::blastn::anchored`) read in the sequence's place (line RG item X7-3), and the
    /// caller's found subjects name, with whether it is the query `q_idx`'s own
    /// (`report::query_bioseq::FoundFrom::of_with_own`): its query-anchored section has that one
    /// Bioseq on both rows, and NCBI BLAST+ may abort on it
    /// (`blast_engine::report_write::refuse_pairwise_reports`).
    pub(crate) fn found_at(
        &self,
        q_idx: usize,
        s_idx: u32,
    ) -> Option<(&crate::report::shown_bioseq::FoundBioseq, bool)> {
        let (seen, ordinals) = self.found;
        let ordinal = match ordinals {
            Some(ordinals) => *ordinals.get(s_idx as usize)?,
            None => s_idx,
        };
        seen.of_with_own(q_idx, ordinal)
    }

    /// The half-open subject mask ranges `[start, end)` that the rows of the HSPs `hsps` (one
    /// subject's list of a query) show, in NCBI's order and unmerged: of a subject set's record,
    /// those NCBI's `GetSubjectMasks` gives with them (`subject_mask_regions`); of a database
    /// sequence, those of its Seq-id (`SubjectMasks::Database`).
    fn subject_mask_ranges<'a>(
        &'a self,
        hsps: &'a [BlastnHsp],
    ) -> impl Iterator<Item = (usize, usize)> + 'a {
        let (records, database) = match (&self.subject_masks, hsps.first()) {
            (Some(SubjectMasks::Records(records)), Some(hsp)) => (
                Some(
                    subject_mask_regions(&records[hsp.s_idx as usize], hsps)
                        .map(|mask| (mask.start, mask.end)),
                ),
                None,
            ),
            (Some(SubjectMasks::Database(database)), Some(hsp)) => {
                let ranges = hsps
                    .iter()
                    .map(|hsp| (hsp.internal_s_offset_0, hsp.internal_s_end_0));
                (None, Some(database.shown(hsp.q_idx, hsp.s_idx, ranges)))
            }
            _ => (None, None),
        };
        records
            .into_iter()
            .flatten()
            .chain(database.into_iter().flatten())
    }

    /// The masks that the rows of the HSPs `hsps` (one subject's list of a query) show: of a
    /// subject set's record, those NCBI's `GetSubjectMasks` gives with them
    /// (`subject_mask_regions`); of a database sequence, those of its Seq-id
    /// (`SubjectMasks::Database`); in their order and unmerged: outfmt 0 and the query-anchored
    /// reports place each one on the first row that meets it (`query_anchored::fill_loc_list`).
    /// None without subject masks.
    pub(crate) fn subject_masks(&self, hsps: &[BlastnHsp]) -> Vec<MaskedInterval> {
        self.subject_mask_ranges(hsps)
            .map(|(start, end)| MaskedInterval::new(start, end))
            .collect()
    }

    /// The rows of every HSP of one subject's list, appended to `hits` in the list's order;
    /// `masks` holds the masks of each HSP's rows while they are made (kept from row to row), which
    /// go to `html_masks` under `-html` (`pairwise_hits`).
    fn list(
        &self,
        hsp_list: &BlastnHspList,
        hits: &mut Vec<PairwiseHit>,
        masks: &mut crate::report::query_anchored::HspMasks,
        mut html_masks: Option<&mut Vec<crate::report::query_anchored::HspMasks>>,
    ) -> Result<()> {
        let (queries, subjects) = (self.queries, self.subjects);
        let list_subject_masks = self
            .subject_masks
            .as_ref()
            .map(|_| subject_mask_seek(self.subject_mask_ranges(&hsp_list.hsps)));
        // Whether the rows' Seq-ids match (`seqid::relation::row_matches`, the query's record and
        // the subject's Seq-align id): `x_FillLocList` then places a mask that misses its own row
        // through the other (`set_query_row_masks`), asked only of a list with masks.
        let pair = hsp_list.hsps.first().is_some_and(|hsp| {
            let (q_idx, s_idx) = (hsp.q_idx as usize, hsp.s_idx as usize);
            (list_subject_masks.is_some()
                || self
                    .query_masks
                    .get(q_idx)
                    .is_some_and(|masks| !masks.is_empty()))
                && queries.searched().get(q_idx).is_some_and(|query| {
                    crate::seqid::relation::row_matches(
                        query.seq_id(),
                        self.subject_names.seq_id(s_idx),
                    )
                })
        });
        // The query Bioseq that the scope finds for the list's subject (`found_at`).
        let found = hsp_list
            .hsps
            .first()
            .and_then(|hsp| self.found_at(hsp.q_idx as usize, hsp.s_idx))
            .map(|(found, _)| found);
        for hsp in &hsp_list.hsps {
            let query = queries
                .record(hsp.q_idx as usize)
                .context("BLASTN HSP of an unknown query")?;
            let s_idx = hsp.s_idx as usize;
            let subject = subjects
                .records()
                .get(s_idx)
                .context("BLASTN HSP of an unknown subject")?;
            let subject_length = found.map_or_else(|| subjects.len(s_idx), |found| found.length());
            // NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1950-1982
            // NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnmerger.cpp:365-377
            // A BLASTN `-db` HSP whose Seq-align query start lies below 0 in record coordinates
            // throws in `x_PrepareRowData` (outfmt 0 skips it) and in `CAlnMixMerger::x_Merge`
            // (outfmt 1-4). Keep its exact record query start and length without building rows.
            if hsp.starts_left_of_record(query.offset, self.ungapped) {
                if let Some(table) = html_masks.as_deref_mut() {
                    table.push(crate::report::query_anchored::HspMasks::default());
                }
                let start = hsp.record_query_start(query.offset, self.ungapped) as i32;
                let query_len = (hsp.internal_q_end_0 - hsp.internal_q_offset_0) as u32;
                let gaps = hsp.gap_info.as_deref().map_or(0, |ops| {
                    ops.iter()
                        .filter(|op| !matches!(op, GapEditOp::Sub(_)))
                        .map(|op| op.num() as usize)
                        .sum()
                });
                let mut hit = hsp.clone().into_hit();
                hit.sort_query_offset = (start as u32) as usize;
                hit.sort_query_end = query_len as usize;
                hits.push(PairwiseHit {
                    hit,
                    query_seq: None,
                    subject_seq: None,
                    query_frame: None,
                    subject_frame: None,
                    positives: None,
                    gaps: Some(gaps),
                    subject_length: Some(subject_length),
                    subject_title: crate::blastinput::fasta_reader::hit_subject_title(
                        &subject.title,
                    ),
                    comp_adjust_method: None,
                    sum_n: None,
                    subject_stored_gaps: crate::report::row_letters::ColumnRuns::new(),
                    query_stored_gaps: crate::report::row_letters::ColumnRuns::new(),
                    query_case: Default::default(),
                    seqalign_num_ident: hsp.num_ident as i64,
                    edge: crate::report::pairwise::PairwiseEdge::QueryLeftOfRecord,
                });
                continue;
            }
            let (mut query_row, mut subject_row) = (Vec::new(), Vec::new());
            let past_end = match found {
                // The found query's letters in the sequence's place (line RG item X7-3).
                Some(found) => {
                    found_rows_into(
                        hsp,
                        queries,
                        found.letters(),
                        &mut query_row,
                        &mut subject_row,
                    )?;
                    PastEnd::of(hsp, query, found_subject(hsp, found.letters()).len())
                }
                None => {
                    displayed_rows_into(
                        hsp,
                        query,
                        (subject_length, subjects.held(s_idx)),
                        |from, to| subjects.upper_letters(s_idx, from, to),
                        &mut query_row,
                        &mut subject_row,
                    )?;
                    PastEnd::of(hsp, query, subject_length)
                }
            };
            // NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1794-1798
            // NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:2127-2140
            // The identities that outfmt 0 shows are those of the displayed rows (the stored
            // letters in upper case, before the masks' lower case), counted again (series NP,
            // M4a-2b decision H6): with `-db_hard_mask` the engine's `num_ident` counts a masked
            // letter ('B' in the traceback) as a mismatch. Elsewhere the two counts are equal.
            let displayed_ident = query_row
                .iter()
                .zip(&subject_row)
                .filter(|(query, subject)| query == subject)
                .count();
            // The masks of the rows (`x_FillLocList`), whose letters the rows hold in lower
            // case as outfmt 0 shows them (`x_OutputSeq`), and so the hit records of the library
            // API and the Web adapter; the lists are left to the next HSP
            // (`query_anchored::output_seq`).
            // A row's residues are the Seq-align's, whatever letters it shows: a `-` past the end
            // of a found query's letters (`found_rows_into`), of a shorter holder's or of the
            // query's record is one (`shown_rows_gaps`), and so is a `-` of the letters themselves
            // (a database subject's ambiguity run of NCBI4na 0, a library caller's record); its
            // range is the HSP's. Only a row that the builder read past its letters' end
            // (`PastEnd`) or whose letters in the HSP's range hold `-` (`query_row_gap_letters`,
            // `subject_row_gap_letters`) shows one, so only such a row is scanned for them; every
            // other row's `-` is a gap of the edit script.
            let gap_letters = (
                query_row_gap_letters(hsp, query),
                match found {
                    Some(found) => hold_gap_character(
                        found_subject(hsp, found.letters()),
                        hsp.internal_s_offset_0,
                        hsp.internal_s_end_0,
                    ),
                    None => subject_row_gap_letters(hsp, &subjects),
                },
            );
            let (query_stored, subject_stored) =
                shown_rows_gaps(hsp, &query_row, &subject_row, past_end, gap_letters);
            masks.clear();
            let query_loc = || loc_row(&query_row, &query_stored, (hsp.q_start, hsp.q_end));
            let subject_loc = || loc_row(&subject_row, &subject_stored, (hsp.s_start, hsp.s_end));
            set_query_row_masks(
                masks,
                query_loc(),
                &self.query_masks[hsp.q_idx as usize],
                pair.then(subject_loc),
            );
            if let Some(subject_masks) = &list_subject_masks {
                set_subject_row_masks(masks, subject_loc(), subject_masks, pair.then(query_loc));
            }
            masks.lower_row(0, &mut query_row);
            masks.lower_row(1, &mut subject_row);
            if let Some(table) = html_masks.as_deref_mut() {
                table.push(masks.copy_rows());
            }
            // NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:2601-2611
            // The gaps are the columns of the edit script's gap operations, not the gap
            // characters of the rows: a query letter past the query's end shows one too
            // (`context_letters`).
            let gaps = hsp.gap_info.as_deref().map_or(0, |ops| {
                ops.iter()
                    .filter(|op| !matches!(op, GapEditOp::Sub(_)))
                    .map(|op| op.num() as usize)
                    .sum()
            });
            let mut hit = hsp.clone().into_hit();
            // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:1006-1020
            // And the mismatches are the columns that the rows count neither identical nor gaps,
            // as the tables write them (`length - nident - gaps`): a found query's letters
            // (`found`) change both.
            hit.mismatch += hit.num_ident as i64 - displayed_ident as i64;
            hit.num_ident = displayed_ident;
            hits.push(PairwiseHit {
                hit,
                query_seq: Some(String::from_utf8(query_row).context("BLASTN query row")?),
                subject_seq: Some(String::from_utf8(subject_row).context("BLASTN subject row")?),
                query_frame: None,
                subject_frame: None,
                positives: None,
                gaps: Some(gaps),
                subject_length: Some(subject_length),
                subject_title: crate::blastinput::fasta_reader::hit_subject_title(&subject.title),
                comp_adjust_method: None,
                sum_n: None,
                // The rows' residue `-` serve the masks above only (`shown_rows_gaps`).
                subject_stored_gaps: crate::report::row_letters::ColumnRuns::new(),
                query_stored_gaps: crate::report::row_letters::ColumnRuns::new(),
                query_case: Default::default(),
                // The Seq-align's `num_ident` (`seqalign::query_records` writes the same
                // `hsp.num_ident`): the engine's count, which "Max ident" and the sorts read.
                seqalign_num_ident: hsp.num_ident as i64,
                edge: crate::report::pairwise::PairwiseEdge::Normal,
            });
        }
        Ok(())
    }
}

// The rows of one HSP as NCBI shows them: the query on its plus strand.
//
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1852-1858
// NCBI reference (598d8ae6): c++/include/algo/blast/core/gapinfo.h:43-61
// The HSP offsets and its edit script are those of the query context (the reverse
// complement of the query for a minus-strand HSP) against the plus-strand subject.
// Reversing the alignment of a minus-strand HSP reverse-complements both rows. The
// residues are the input letters in uppercase (NCBI's IUPAC sequence data); masking is
// applied afterwards. Only the aligned segments are read: the segment of the minus-strand
// context `[qs, qe)` is the reverse complement of query `[len - qe, len - qs)`, read in the
// query's record (`context_letters`). The subject has `subject_length` letters, and
// `subject_letters(from, to)` gives its letters `[from, to)` in uppercase; `held`: they are
// another sequence's, whose record the writers write for the subject (`context_rows_into`).
#[cfg(test)]
fn displayed_rows(
    hsp: &BlastnHsp,
    query: QueryRecord<'_>,
    subject: (usize, bool),
    subject_letters: impl FnOnce(usize, usize) -> Vec<u8>,
) -> Result<(Vec<u8>, Vec<u8>)> {
    let (mut query_row, mut subject_row) = (Vec::new(), Vec::new());
    displayed_rows_into(
        hsp,
        query,
        subject,
        subject_letters,
        &mut query_row,
        &mut subject_row,
    )?;
    Ok((query_row, subject_row))
}

/// `displayed_rows` into `query_row` and `subject_row` (cleared first; their capacity is kept),
/// reversed in place for a minus-strand HSP.
fn displayed_rows_into(
    hsp: &BlastnHsp,
    query: QueryRecord<'_>,
    subject: (usize, bool),
    subject_letters: impl FnOnce(usize, usize) -> Vec<u8>,
    query_row: &mut Vec<u8>,
    subject_row: &mut Vec<u8>,
) -> Result<()> {
    context_rows_into(hsp, query, subject, subject_letters, query_row, subject_row)?;
    if hsp.query_frame < 0 {
        reverse_complement_in_place(query_row);
        reverse_complement_in_place(subject_row);
    }
    Ok(())
}

/// The found query's letters that the rows of `hsp` read in the subject's place: those from the
/// subject record's shift on (`BlastnHsp::subject_record_shift`; `found_rows_into`).
fn found_subject<'a>(hsp: &BlastnHsp, found: &'a [u8]) -> &'a [u8] {
    found.get(hsp.subject_record_shift()..).unwrap_or_default()
}

/// Which of an HSP's two rows (`displayed_rows_into`) the builder read past the end of the letters
/// read for it, showing those positions as the gap character: the query's past its record's end
/// (`context_letters`), the subject's past a shorter holder's or a found query's end
/// (`row_letters::shown_subject_row`). Such a row's `-` can be a residue (`shown_rows_gaps`).
/// So can a `-` of the letters read for a row, which hold one only where a database subject's
/// ambiguity runs hold NCBI4na 0 or where a library caller's record has one
/// (`SubjectLetters::gap_letters`, `query_row_gap_letters`; the FASTA reader drops a `-`,
/// `fasta_reader::reader`'s `HyphenToIgnoreAndWarn`). Every `-` of another row is a gap of the
/// edit script. Only `Rows::list` reads it (outfmt 0's masks), from the HSP's ranges
/// (`PastEnd::of`): the row builders, which the tabular and XML reports share, compute nothing
/// for it.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub(crate) struct PastEnd {
    pub(crate) query: bool,
    pub(crate) subject: bool,
}

impl PastEnd {
    /// The rows of `hsp` that `displayed_rows_into` builds past their letters' end: the query's
    /// when its context reaches outside the record (`ContextSpan`'s `first` or `last`), the
    /// subject's when the HSP's range ends past the `subject_length` letters read for it (a held
    /// subject's, or a found query's `found_subject`), where `context_rows_into` fills the row
    /// with gap characters (`row_letters::shown_subject_row`).
    pub(crate) fn of(hsp: &BlastnHsp, query: QueryRecord<'_>, subject_length: usize) -> Self {
        let span = context_span(hsp, query);
        Self {
            query: span.first + span.last > 0,
            subject: hsp.internal_s_end_0 > subject_length,
        }
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnvec.cpp:279-300
// NCBI reference (598d8ae6): c++/include/objtools/alnmgr/alnvec.hpp:304-305
// NCBI reference (598d8ae6): c++/src/objmgr/seq_vector_ci.cpp:631-643, 720-728
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1852-1857
/// The query letters of an HSP's context offsets `[query.offset, query.end)`, in the context's
/// direction (the complement for a minus-strand HSP, still to be reversed with the rows), as the
/// reports read them through the Seq-align (`CAlnVec::GetWholeAlnSeqString` on the plus strand of
/// the query's record, after `Reverse` for a minus-strand HSP): context offset `c` lies at record
/// position `offset + c` on the plus strand and `offset + length - 1 - c` on the minus strand
/// (`QueryRecord::offset`, `RemapToQueryLoc`; `length` the context's), and a position past the
/// record's end is not read (`CSeqVector` stops at its size): its column shows the gap character.
/// Only an HSP that NCBI keeps outside its query context (remaining-gaps X1b-o) reaches past the
/// searched letters: with `-query_loc` it reads the record's letters outside the interval, and
/// past the record's end every column is a gap character (X1b-p). A position below 0 never
/// reaches the rows (`run::left_of_query_refusal`); it would be a gap character too.
fn context_letters(hsp: &BlastnHsp, query: QueryRecord<'_>) -> Vec<u8> {
    let ContextSpan {
        first,
        last,
        read: (read_from, read_to),
        minus,
    } = context_span(hsp, query);
    let (qs, qe) = (
        i64::from(hsp.internal_q_offset_0),
        i64::from(hsp.internal_q_end_0),
    );
    let mut context = Vec::with_capacity((qe - qs).max(0) as usize);
    context.resize(first, b'-');
    if read_from < read_to {
        let letters = &query.letters[read_from as usize..read_to as usize];
        if minus {
            let at = context.len();
            context.extend_from_slice(letters);
            reverse_complement_in_place(&mut context[at..]);
        } else {
            context.extend(letters.iter().map(u8::to_ascii_uppercase));
        }
    }
    context.resize(context.len() + last, b'-');
    context
}

/// Where the query letters of an HSP's context offsets lie in the query's record
/// (`context_letters`): the record positions read (`read`, `[from, to)`; empty when none is) and,
/// in the context's direction, the number of columns before them (`first`) and after them
/// (`last`) outside the record, which the row shows as the gap character (`PastEnd::of`).
struct ContextSpan {
    first: usize,
    last: usize,
    read: (i64, i64),
    minus: bool,
}

#[inline]
fn context_span(hsp: &BlastnHsp, query: QueryRecord<'_>) -> ContextSpan {
    let (qs, qe) = (
        i64::from(hsp.internal_q_offset_0),
        i64::from(hsp.internal_q_end_0),
    );
    let (shift, length) = (query.offset as i64, hsp.query_length as i64);
    let record_length = query.letters.len() as i64;
    let minus = hsp.query_frame < 0;
    // The record positions `[from, to)` of the context offsets `[qs, qe)` on the plus strand.
    let (from, to) = if minus {
        (shift + length - qe, shift + length - qs)
    } else {
        (shift + qs, shift + qe)
    };
    // The positions below 0 and those from the record's end on are not read; in the context's
    // direction the plus strand's low positions come first, the minus strand's high ones.
    let below = (to.min(0) - from).max(0) as usize;
    let past = (to - from.max(record_length)).max(0) as usize;
    let (first, last) = if minus { (past, below) } else { (below, past) };
    ContextSpan {
        first,
        last,
        read: (from.max(0), to.min(record_length)),
        minus,
    }
}

/// The two rows in the direction of the HSP's query context (cleared first; their capacity is
/// kept): a minus-strand HSP's rows are still to be reverse-complemented. `subject`: the number of
/// letters of the subject's letters, and whether they are another sequence's (`held`), which
/// alone may end before the HSP's range.
fn context_rows_into(
    hsp: &BlastnHsp,
    query: QueryRecord<'_>,
    (subject_length, held): (usize, bool),
    subject_letters: impl FnOnce(usize, usize) -> Vec<u8>,
    query_row: &mut Vec<u8>,
    subject_row: &mut Vec<u8>,
) -> Result<()> {
    query_row.clear();
    subject_row.clear();
    let (qs, qe) = (hsp.internal_q_offset_0, hsp.internal_q_end_0);
    let (ss, se) = (hsp.internal_s_offset_0, hsp.internal_s_end_0);
    // An HSP whose Seq-align has a query start below 0 in the record never reaches the rows
    // (`run::left_of_query_refusal`, `BlastnHsp::record_query_start`).
    ensure!(
        qs <= qe
            && query.offset as i64 + hsp.seqalign_query_start() >= 0
            && ss <= se
            && (se <= subject_length || held),
        "BLASTN HSP outside its sequences"
    );
    let context = context_letters(hsp, query);
    let ungapped = [GapEditOp::Sub((qe - qs) as u32)];
    let ops = hsp.gap_info.as_deref().unwrap_or(&ungapped);
    // A range past the letters' end is that of a subject whose record the writers take from a
    // shorter holder (`common::database::ShownHolders::shown`, line DBID hr-2), whose letters
    // the rows show to its end (`row_letters::shown_subject_row`: then gaps, and on the minus
    // strand a segment that reaches its end shows none).
    let subject = if se <= subject_length {
        subject_letters(ss, se)
    } else {
        let inside = ss.min(subject_length);
        crate::report::row_letters::shown_subject_row(
            &subject_letters(inside, subject_length),
            ss - inside,
            ops,
            hsp.query_frame < 0,
            b'-',
        )
    };
    // The rows live in a `PairwiseHit` while the reports are written: their exact size, not
    // what growing leaves (a third more on the alignments of the BLASTN hit records). A
    // reused buffer keeps its capacity.
    let columns = ops.iter().map(|op| op.num() as usize).sum();
    query_row.reserve_exact(columns);
    subject_row.reserve_exact(columns);
    // Offsets into the two segments.
    let (mut q, mut s) = (0, 0);
    for op in ops {
        let n = op.num() as usize;
        let (take_query, take_subject) = match op {
            GapEditOp::Sub(_) => (true, true),
            GapEditOp::Del(_) => (false, true),
            GapEditOp::Ins(_) => (true, false),
        };
        if take_query {
            query_row.extend_from_slice(
                context
                    .get(q..q + n)
                    .context("BLASTN edit script past the query")?,
            );
            q += n;
        } else {
            query_row.extend(repeat_n(b'-', n));
        }
        if take_subject {
            subject_row.extend_from_slice(
                subject
                    .get(s..s + n)
                    .context("BLASTN edit script past the subject")?,
            );
            s += n;
        } else {
            subject_row.extend(repeat_n(b'-', n));
        }
    }
    ensure!(
        q == context.len() && s == subject.len(),
        "BLASTN edit script does not span its HSP"
    );
    Ok(())
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_aux.cpp:878-892
// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_aux.cpp:825-842
// A mask that covers the whole query (its searched interval, `kTarget`) is not reported,
// so it is not shown. The masks of the search lie in the searched letters (`query_length`
// of them); `Map` moves them by the start of the query's interval (`offset`, 0 without
// `-query_loc`) into record coordinates, as the report's HSPs.
pub(crate) fn shown_query_masks(
    masks: &[MaskedInterval],
    query_length: usize,
    offset: usize,
) -> Vec<MaskedInterval> {
    merged(
        &masks
            .iter()
            .filter(|mask| !(mask.start == 0 && mask.end >= query_length))
            .map(|mask| MaskedInterval::new(mask.start + offset, mask.end + offset))
            .collect::<Vec<_>>(),
    )
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_seqalign.cpp:1588-1600
// NCBI reference (598d8ae6): c++/src/algo/blast/api/seqinfosrc_seqvec.cpp:109-125
// The subject masks shown with the HSPs of one subject of a subject set (`GetMasks` of its
// `CSeqVecSeqInfoSrc`; a database's are `db_mask_search::shown_subject_masks`, the same test):
// each mask `[start, end)` that holds a letter and meets the closed range `[offset, end]` of an
// HSP in the searched letters (the end is one past the HSP), in the order of `masks`, unmerged
// (the merged lowercase of a subject set's record is kept as it is), which outfmt 0 and the
// query-anchored reports place by `x_FillLocList` (`query_anchored::fill_row_loc_list`,
// `fill_loc_list`). With `-subject_loc` the record's coordinates and the searched letters'
// differ by the interval's start, so a region of the record is kept by where it would lie in
// the interval, and shown where it lies in the record.
fn subject_mask_regions<'m>(
    masks: &'m [MaskedInterval],
    hsps: &'m [BlastnHsp],
) -> impl Iterator<Item = MaskedInterval> + 'm {
    masks
        .iter()
        .filter(|mask| {
            mask.start < mask.end
                && hsps.iter().any(|hsp| {
                    mask.start <= hsp.internal_s_end_0 && hsp.internal_s_offset_0 < mask.end
                })
        })
        .cloned()
}

/// The masked positions as disjoint intervals in order (`shown_query_masks`, a subject set's
/// lowercase).
fn merged(masks: &[MaskedInterval]) -> Vec<MaskedInterval> {
    let mut sorted = masks.to_vec();
    sorted.sort_by_key(|mask| mask.start);
    let mut merged: Vec<MaskedInterval> = Vec::with_capacity(sorted.len());
    for mask in sorted {
        match merged.last_mut() {
            Some(last) if mask.start <= last.end => last.end = last.end.max(mask.end),
            _ => merged.push(mask),
        }
    }
    merged
}

/// Whether the letters that `displayed_rows_into` reads for the subject row of `hsp` from
/// `subjects` (`[internal_s_offset_0, internal_s_end_0)`, to the letters' end) hold `-`
/// themselves, a residue of the row (a database nucleotide's ambiguity run of NCBI4na 0, a
/// library caller's letter; `SubjectLetters::gap_letters`).
fn subject_row_gap_letters(hsp: &BlastnHsp, subjects: &SubjectLetters<'_>) -> bool {
    subjects.gap_letters(
        hsp.s_idx as usize,
        hsp.internal_s_offset_0,
        hsp.internal_s_end_0,
    )
}

/// `subject_row_gap_letters` for the query row: whether the record's letters that
/// `context_letters` reads for `hsp` hold `-` (a library caller's record can).
fn query_row_gap_letters(hsp: &BlastnHsp, query: QueryRecord<'_>) -> bool {
    let (from, to) = context_span(hsp, query).read;
    from < to && hold_gap_character(query.letters, from as usize, to as usize)
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_seqalign.cpp:198-248
/// The columns (in order) where the rows `query_row` and `subject_row` of `hsp` show a residue as
/// the gap character (`row_letters::shown_gap_columns`): a `-` in a segment of the HSP's
/// Dense-seg where the row has letters (`RowSide::letter_segments` of its edit script, the last
/// operation's columns first on the minus strand, where the rows are reversed). Such a `-` stands
/// where the letters read for the row are not: past their end, or, on the minus strand, in every
/// column of a segment that reaches past it (`row_letters::shown_subject_row`). The letters are a
/// found query's (`found_rows_into`), a shorter holder's (`row_letters::shown_subject_row`), or
/// the query record's for an HSP outside its context (`context_letters`). It also stands where
/// the letters of a row hold one (`gap_letters`, the query's row and the subject's, from
/// `query_row_gap_letters` and `subject_row_gap_letters`), which the Seq-align holds as a
/// residue. A row that the builder did not read past its letters' end (`past_end`),
/// and whose letters hold no `-`, shows none and is not scanned. The masks of the rows read them
/// (`loc_row`); the HSP's `PairwiseHit` does not keep them (`query_stored_gaps`,
/// `subject_stored_gaps`), as nothing reads them there.
fn shown_rows_gaps(
    hsp: &BlastnHsp,
    query_row: &[u8],
    subject_row: &[u8],
    past_end: PastEnd,
    gap_letters: (bool, bool),
) -> (ColumnRuns, ColumnRuns) {
    let ungapped = [GapEditOp::Sub(query_row.len() as u32)];
    let ops = hsp.gap_info.as_deref().unwrap_or(&ungapped);
    let reversed = hsp.query_frame < 0;
    let stored = |row: &[u8], side: RowSide, scanned: bool| {
        if scanned {
            shown_gap_columns(row, side.letter_segments(ops, reversed))
        } else {
            ColumnRuns::new()
        }
    };
    (
        stored(query_row, RowSide::Query, past_end.query || gap_letters.0),
        stored(
            subject_row,
            RowSide::Subject,
            past_end.subject || gap_letters.1,
        ),
    )
}

// NCBI reference (598d8ae6): c++/include/objtools/alnmgr/alnmap.hpp:665-686
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:4299-4326
/// The row `letters` of an HSP whose positions run from `ends.0` to `ends.1` (1-based, in the
/// row's order: the HSP's `q_start` and `q_end`, or `s_start` and `s_end`, down on the minus
/// strand), as `x_FillLocList` places masks on it (`query_anchored::LocRow::of_ends`). Its range
/// is the Seq-align's row's (`GetSeqStart`, `GetSeqStop`, from the Dense-seg's starts and
/// lengths) whatever letters the row shows, and a `-` at a column of `stored`
/// (`shown_rows_gaps`) is a residue (`query_anchored::shown_residue`): `x_FillLocList` places a
/// mask past the end of a found query's letters on the row's `-` (line RG-KB item dbsm).
fn loc_row<'a>(
    letters: &'a [u8],
    stored: &'a ColumnRuns,
    ends: (usize, usize),
) -> LocRow<'a, impl Fn(usize) -> bool + Copy + 'a> {
    LocRow::of_ends(letters, shown_residue(letters, stored), ends, 1)
}

/// Sets the query's row `own` of `masks` (`HspMasks::set_row`, `loc_row`) to the masks of `shown`
/// that meet it or the subject's row `subject` (given where the rows' Seq-ids match). The query's
/// `shown` are disjoint and in order (`merged`), so the masks that can meet a row's span are found
/// by binary search; those between the two rows' spans meet neither row and stay off the list
/// (`fill_row_loc_list`).
fn set_query_row_masks<O: Fn(usize) -> bool, R: Fn(usize) -> bool>(
    masks: &mut crate::report::query_anchored::HspMasks,
    own: LocRow<'_, O>,
    shown: &[MaskedInterval],
    subject: Option<LocRow<'_, R>>,
) {
    if shown.is_empty() {
        return;
    }
    let meeting = |(low, high): (u64, u64)| {
        shown.partition_point(|mask| mask.end <= low as usize)
            ..shown.partition_point(|mask| mask.start <= high as usize)
    };
    let mut candidates = meeting(own.seq_range);
    if let Some(subject) = &subject {
        let other = meeting(subject.seq_range);
        if candidates.is_empty() {
            candidates = other;
        } else if !other.is_empty() {
            candidates = candidates.start.min(other.start)..candidates.end.max(other.end);
        }
    }
    if candidates.is_empty() {
        return;
    }
    masks.set_row(
        0,
        0,
        own,
        subject,
        super::anchored::shown_masks(&shown[candidates]),
    );
}

/// The subject mask ranges `ranges` shown with the HSPs of one subject (`subject_mask_ranges`:
/// half-open `[start, end)`, in NCBI's order, not merged, each of one letter or more) arranged
/// for the scans of its rows (`MaskSeek`, inclusive positions): `set_subject_row_masks` then
/// reads only the masks that can meet a row, not the whole list for every HSP.
fn subject_mask_seek(ranges: impl Iterator<Item = (usize, usize)>) -> MaskSeek<usize> {
    MaskSeek::new(ranges.map(|(start, end)| (start, end - 1)))
}

/// Sets the subject's row `own` of `masks` (`HspMasks::set_row`, `loc_row`) to the masks of
/// `shown` (`subject_mask_seek`) that meet it or the query's row `query` (given where the rows'
/// Seq-ids match, which `x_FillLocList` tries first), in the order of the subject's list.
fn set_subject_row_masks<O: Fn(usize) -> bool, R: Fn(usize) -> bool>(
    masks: &mut crate::report::query_anchored::HspMasks,
    own: LocRow<'_, O>,
    shown: &MaskSeek<usize>,
    query: Option<LocRow<'_, R>>,
) {
    let (low, high) = own.seq_range;
    let also = query
        .as_ref()
        .map(|query| (query.seq_range.0 as usize, query.seq_range.1 as usize));
    masks.add_meeting(shown, low as usize, high as usize, also, |from, to| {
        (from as u32, to as u32, 0)
    });
    masks.set_row_met(1, 0, own, query);
}

/// The ungapped Karlin-Altschul block of a blastn query, from its composition; `None`
/// when NCBI cannot compute it and marks the query invalid.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_stat.c:2778-2792
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_stat.c:2004-2013
/// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_setup.c:346-350
/// The residues are counted in BLASTNA without `N` and the gap, normalized, and paired
/// with the standard composition (A, C, G, T at 0.25; `Blast_ResFreqStdComp`) through the
/// BLASTNA matrix (`BlastScoreFreqCalc`, blast_stat.c:2151-2205). The minus strand of a
/// query (its reverse complement) has the same residues in another order, so its block
/// can differ in the last bits; the search computes one per strand (`scoring.rs`). A
/// query of `N` only has no counted residue, so every score probability is 0 and the
/// calculation fails.
#[cfg(test)]
pub(crate) fn query_ungapped_karlin(
    query: &[u8],
    reward: i32,
    penalty: i32,
) -> Option<KarlinParams> {
    query_ungapped_karlin_blastna(
        &encode_iupac_to_blastna(&query.to_ascii_uppercase()),
        reward,
        penalty,
    )
}

/// `query_ungapped_karlin` of a context already in BLASTNA (the search holds its contexts
/// only in that encoding).
pub(crate) fn query_ungapped_karlin_blastna(
    blastna: &[u8],
    reward: i32,
    penalty: i32,
) -> Option<KarlinParams> {
    const BLASTNA_N: usize = 14;
    const BLASTNA_GAP: usize = 15;
    let mut counts = [0f64; 16];
    for &code in blastna {
        counts[(code & 0x0f) as usize] += 1.0;
    }
    counts[BLASTNA_N] = 0.0;
    counts[BLASTNA_GAP] = 0.0;
    let sum: f64 = counts.iter().sum();
    if sum == 0.0 {
        return None;
    }
    let matrix = build_blastna_matrix(reward, penalty);
    // At most 16 residues x 4 bases: a fixed array in place of a vector grown for each query.
    let mut probabilities = [(0i32, 0f64); 64];
    let mut num_probabilities = 0usize;
    for (residue, &count) in counts.iter().enumerate() {
        if count == 0.0 {
            continue;
        }
        for base in 0..4 {
            probabilities[num_probabilities] = (matrix[residue * 16 + base], count / sum * 0.25);
            num_probabilities += 1;
        }
    }
    let sfp = score_freq_profile_from_probabilities(
        penalty.min(reward),
        reward.max(penalty),
        &probabilities[..num_probabilities],
    );
    compute_karlin_params_ungapped(&sfp).ok()
}

#[cfg(test)]
#[path = "pairwise_tests.rs"]
mod tests;
