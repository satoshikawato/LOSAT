//! The values that NCBI's description table shows of each subject of a query (Max Score, Total
//! Score, Query Cover, E value, Per. Ident), for a caller that shows a table of its own (LOSAT
//! Web's, `api::local_blast::FormatObserver::subject_scores`) or reads them as values (the
//! library's `api::Outcome::subject_row`): the values of outfmt 0's
//! `-sorthits` table, made by the functions that write it (`pairwise::write_description_table`),
//! of every subject of the hit list, whatever `-num_descriptions` and `-outfmt` are. psiblast's
//! PHI-BLAST round has a table per pattern occurrence (`report::phi_round`): its values are those
//! of each occurrence's table, made by the same functions over the occurrence's HSPs.

use super::hit_sort::ReportSort;
use super::pairwise::{self, PairwiseHit, SortColumnValues, SortColumns};
use super::x_pairwise_par::QueryGroup;
use crate::api::local_blast::PhiOccurrence;

/// The values of one subject of a query in NCBI's description table.
#[derive(Clone, Debug, PartialEq)]
pub struct SubjectScores {
    /// The query, as `Hit::q_idx` of the final hit list counts; in psiblast's PHI-BLAST round,
    /// the query whose result holds the table (`PhiOccurrence::query`: the first query of the
    /// batch, which NCBI's reports name).
    pub q_idx: u32,
    /// The subject, as `Hit::s_idx` of the final hit list counts.
    pub s_idx: u32,
    /// psiblast's PHI-BLAST round: the pattern occurrence (1-based) whose table the row is in;
    /// `None` outside it.
    pub occurrence: Option<u32>,
    /// The row's values; `None` where the table's read of the subject's HSPs throws, so that
    /// NCBI has no row for it (`RowReads`).
    pub row: Option<TableRow>,
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:1518-1546
/// A subject's row in NCBI's description table (`x_GetScoreInfoForTable`; the library's
/// `Outcome::subject_row`): Max Score, Total Score, Query Cover, E value and Per. Ident.
#[derive(Clone, Copy, Debug, PartialEq)]
#[non_exhaustive]
pub struct TableRow {
    /// The highest bit score of the subject's HSPs (0 where none is above 0).
    pub max_score: f64,
    /// The sum of the bit scores of the subject's HSPs.
    pub total_score: f64,
    /// The part of the query that the subject's HSPs cover together, in percent of the length of
    /// the query record (the report's `Length=`, not a `-query_loc` range), rounded to a whole
    /// number; 99 where that is above 100, as NCBI's table writes it. `None` for a query of length
    /// 0 (psiblast's PHI-BLAST results under a record without letters, `SortColumnValues::of`),
    /// whose text is `N/A`.
    pub query_cover: Option<i64>,
    /// The E-value of the HSP of the highest bit score, the first of equals.
    pub e_value: f64,
    /// The identity of that HSP in percent, not rounded.
    pub percent_identity: f64,
}

/// The values of a `TableRow` as NCBI writes them (`TableRow::text`).
#[derive(Clone, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub struct TableRowText {
    /// Max Score, as the table writes a bit score (`GetScoreString`): below 10 with a space
    /// before it, as in outfmt 6.
    pub max_score: String,
    /// Total Score, as the table writes a total bit score.
    pub total_score: String,
    /// Query Cover: the whole number and `%`; `N/A` for a query of length 0, as outfmt 6's `qcovs`
    /// has it there without `-query_loc` (NCBI's table has no defined value).
    pub query_cover: String,
    /// E value, as the table writes an E-value.
    pub e_value: String,
    /// Per. Ident as NCBI's Web table writes it: two decimals and `%` (`-outfmt 0 -sorthits`
    /// writes it as Max Ident, rounded to a whole number).
    pub percent_identity: String,
}

impl TableRow {
    /// The row of the values given, in the order of the fields: for LOSAT's own bindings and
    /// tests, not a stable constructor (a later release may add fields to the row).
    #[doc(hidden)]
    pub fn from_parts(
        max_score: f64,
        total_score: f64,
        query_cover: Option<i64>,
        e_value: f64,
        percent_identity: f64,
    ) -> TableRow {
        TableRow {
            max_score,
            total_score,
            query_cover,
            e_value,
            percent_identity,
        }
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:1533-1541
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:947-954
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:1821
    /// The scores and the E-value as `GetScoreString` writes them, the cover as `N%` (`N/A`
    /// without one, `pairwise::query_cover_text`), and the identity as NCBI's Web table does
    /// (`NStr::DoubleToString`, two decimals, and `%`; `-outfmt 0 -sorthits` writes it as Max
    /// Ident, rounded to a whole number).
    pub fn text(&self) -> TableRowText {
        use super::outfmt6::{
            format_bitscore_ncbi, format_evalue_ncbi, format_total_bitscore_ncbi,
        };
        TableRowText {
            max_score: format_bitscore_ncbi(self.max_score),
            total_score: format_total_bitscore_ncbi(self.total_score),
            query_cover: pairwise::query_cover_text(self.query_cover),
            e_value: format_evalue_ncbi(self.e_value),
            percent_identity: format!("{:.2}%", self.percent_identity),
        }
    }
}

/// How the table reads the ranges of a program's HSPs (`x_InitDeflineTable`), and so which HSPs
/// throw there (`pairwise::table_reads_throw`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum RowReads {
    /// Every HSP of the program reads.
    All,
    /// BLASTN's gapped Dense-segs: one whose query row lies left of the record throws.
    DenseSegs,
    /// BLASTX's and TBLASTN's Std-segs (`remaps`: `-subject`, whose Seq-loc mapper rewrites
    /// empty rows): an empty row and one that starts with a gap throw.
    StdSegs { remaps: bool },
}

/// What a program's report knows of its rows beside them.
pub(crate) struct TableReport<'a> {
    /// `-sorthits` and `-sorthsps` of its outfmt 0: the order decides which of two HSPs of one bit
    /// score the row shows.
    pub(crate) sort: ReportSort,
    /// Whether the report is TBLASTX's (`SortColumns::tblastx`).
    pub(crate) tblastx: bool,
    pub(crate) reads: RowReads,
    /// The subjects with parsed Seq-ids by subject index: which subjects one row shows, those whose
    /// Seq-align ids match (`db_subject::rank_read_join`).
    pub(crate) parsed: &'a [Option<std::sync::Arc<super::db_subject::ParsedSubject>>],
}

impl SubjectScores {
    /// The values of each subject of the hit list `hits` (each query's HSPs one after the other,
    /// as the reports print them), in the order of the subjects' first HSPs. `query_length`: the
    /// length of a query's Bioseq by its index, that of the report's `Length=` line. A subject
    /// whose HSPs NCBI's table shows in the row of another (their Seq-align ids match and their HSPs
    /// follow each other as `report.sort` orders them) has that row's values; one whose HSPs are in
    /// more than one row has the first of them.
    pub(crate) fn of_hits(
        hits: &[PairwiseHit],
        report: &TableReport<'_>,
        query_length: impl Fn(usize) -> usize,
    ) -> Vec<SubjectScores> {
        let mut scores = Vec::new();
        for query in hits.chunk_by(|a, b| a.hit.q_idx == b.hit.q_idx) {
            let q_idx = query[0].hit.q_idx;
            push_table(&mut scores, query, (q_idx, None), report, &query_length);
        }
        scores
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2118-2128
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_seqalign.cpp:1652-1712
    // Each occurrence's result is made with the first query of the batch
    // (`PhiBlastResults2SeqAlign_OMF`): its Seq-id and its Bioseq's length.
    /// psiblast's PHI-BLAST round (`-phi_pattern`): the values of each subject of each pattern
    /// occurrence's table, as `of_hits` makes those of a query's: `hits` holds the occurrences'
    /// HSPs one after the other, and `occurrences` the result that reports each by its index
    /// (`FormatObserver::phi_occurrences`); a table per result (its query and occurrence), in the
    /// order of its subjects' first HSPs, with the result's query as `q_idx`, whose length
    /// (`query_length`) the table's Query Cover divides by.
    pub(crate) fn of_occurrences(
        hits: &[PairwiseHit],
        occurrences: &[PhiOccurrence],
        report: &TableReport<'_>,
        query_length: impl Fn(usize) -> usize,
    ) -> Vec<SubjectScores> {
        debug_assert_eq!(hits.len(), occurrences.len(), "one occurrence per HSP");
        let mut scores = Vec::new();
        let results = &occurrences[..hits.len().min(occurrences.len())];
        let mut start = 0;
        while start < results.len() {
            let key = (results[start].query, results[start].number);
            let end = start
                + results[start..]
                    .iter()
                    .take_while(|result| (result.query, result.number) == key)
                    .count();
            push_table(
                &mut scores,
                &hits[start..end],
                (key.0, Some(key.1)),
                report,
                &query_length,
            );
            start = end;
        }
        scores
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:1096-1104
// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:1743-1766
/// Appends the values of each subject of the table of `query` (the HSPs of one query, or of one
/// pattern occurrence's result), in the order of the subjects' first HSPs: the table of the
/// query `q_idx` (`SubjectScores::q_idx`), whose length the Query Cover divides by, and of the
/// pattern occurrence `occurrence`.
fn push_table(
    scores: &mut Vec<SubjectScores>,
    query: &[PairwiseHit],
    (q_idx, occurrence): (u32, Option<u32>),
    report: &TableReport<'_>,
    query_length: &impl Fn(usize) -> usize,
) {
    // NCBI's join asks the two Seq-align ids alone, and a row's values read none of the subjects'
    // records: matching ids are one row here also where outfmt 0 refuses the two
    // (`common::database::check_joined_hits`), whose names and letters it would have to write.
    let joins = |previous: u32, s_idx: u32| {
        super::db_subject::rank_read_join(report.parsed, previous as usize, s_idx as usize)
            != super::db_subject::ReadJoin::Apart
    };
    let indexed: Vec<_> = query.iter().enumerate().collect();
    let Some(group) = QueryGroup::sorted(
        &indexed,
        &[],
        joins,
        report.sort,
        (report.tblastx, crate::report::hit_sort::GivenScores::NONE),
    ) else {
        return;
    };
    let columns = SortColumns {
        query_length: query_length(q_idx as usize),
        tblastx: report.tblastx,
    };
    // NCBI's loop over the sorted Seq-aligns: a row ends where an id does not match the one before
    // it, also inside a hit, whose ids match in a chain that the sort can part.
    let mut hits_of: rustc_hash::FxHashMap<u32, Vec<&PairwiseHit>> = Default::default();
    let mut row_of = std::collections::HashMap::new();
    let (mut row, mut before) = (0, None);
    for (_, hit) in group.hsps() {
        let own = hit.hit.s_idx;
        if before.is_some_and(|before| before != own && !joins(before, own)) {
            row += 1;
        }
        before = Some(own);
        hits_of.entry(row).or_default().push(hit);
        // A subject whose HSPs are in more than one row has the first of them.
        row_of.entry(own).or_insert(row);
    }
    let rows: Vec<Option<TableRow>> = (0..=row)
        .map(|row| {
            let throws = pairwise::table_reads_throw(report.reads, row, &hits_of);
            (!throws).then(|| table_row(&hits_of[&row], columns))
        })
        .collect();
    let mut listed = std::collections::HashSet::new();
    for s_idx in query.iter().map(|hit| hit.hit.s_idx) {
        if listed.insert(s_idx) {
            scores.push(SubjectScores {
                q_idx,
                s_idx,
                occurrence,
                row: rows[row_of[&s_idx] as usize],
            });
        }
    }
}

/// The row of a subject's HSPs `hsps` in the table's order.
fn table_row(hsps: &[&PairwiseHit], columns: SortColumns) -> TableRow {
    let shown = pairwise::shown_hsp(hsps);
    let (max_score, e_value) = pairwise::table_scores(shown);
    let values = SortColumnValues::of(
        hsps,
        columns,
        (crate::report::hit_sort::GivenScores::NONE, None),
    );
    TableRow {
        max_score,
        total_score: pairwise::total_bits(hsps),
        query_cover: values.percent_coverage,
        e_value,
        percent_identity: values.percent_identity,
    }
}

#[cfg(test)]
#[path = "subject_scores_tests.rs"]
mod subject_scores_tests;
