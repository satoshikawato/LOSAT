//! The values that NCBI's description table shows of each subject of a query (Max Score, Total
//! Score, Query Cover, E value, Per. Ident), for a caller that shows a table of its own (LOSAT
//! Web's, `api::local_blast::FormatObserver::subject_scores`): the values of outfmt 0's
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
/// The values of one row of the table (`x_GetScoreInfoForTable`).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct TableRow {
    /// The highest bit score of the subject's HSPs (0 where none is above 0).
    pub max_score: f64,
    /// The sum of the bit scores of the subject's HSPs.
    pub total_score: f64,
    /// The part of the query that the subject's HSPs cover together, in percent; `None` for a
    /// query of length 0 (psiblast's PHI-BLAST results under a record without letters,
    /// `SortColumnValues::of`), whose text is `N/A`.
    pub query_cover: Option<i64>,
    /// The E-value of the HSP of the highest bit score, the first of equals.
    pub e_value: f64,
    /// The identity of that HSP in percent, not rounded.
    pub percent_identity: f64,
}

/// The values of a `TableRow` as NCBI writes them.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct TableRowText {
    pub max_score: String,
    pub total_score: String,
    pub query_cover: String,
    pub e_value: String,
    pub percent_identity: String,
}

impl TableRow {
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:1533-1541
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:947-954
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:1821
    /// The scores and the E-value as `GetScoreString` writes them, the cover as `N%` (`N/A`
    /// without one, `pairwise::query_cover_text`), and the identity as NCBI's Web table does
    /// (`NStr::DoubleToString`, two decimals, and `%`); BLAST+'s `-sorthits` text rounds the same
    /// number to a whole one.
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
    /// The subjects with parsed Seq-ids by subject index: which subjects one row shows
    /// (`db_subject::rank_search_joins`: before the sort and in the reread after it).
    pub(crate) parsed: &'a [Option<std::sync::Arc<super::db_subject::ParsedSubject>>],
}

impl SubjectScores {
    /// The values of each subject of the hit list `hits` (each query's HSPs one after the other,
    /// as the reports print them), in the order of the subjects' first HSPs. `query_length`: the
    /// length of a query's Bioseq by its index, that of the report's `Length=` line. A subject
    /// whose HSPs the report shows in the row of another (copies of one record that follow each
    /// other in the hit list, or that `-sorthits` puts next to each other) has that row's values.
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
    // The joins before the sort and in the reread after it, as the report's
    // (`QuerySections::joins`, `QuerySections::rejoins`).
    let (joins, rejoins) = super::db_subject::rank_search_joins(report.parsed);
    let indexed: Vec<_> = query.iter().enumerate().collect();
    let Some(group) = QueryGroup::sorted(
        &indexed,
        &[],
        (joins, rejoins),
        report.sort,
        (
            report.tblastx,
            crate::report::hit_sort::GivenScores::NONE,
            crate::report::x_pairwise_par::SortReread::BY_SUBJECTS,
        ),
    ) else {
        return;
    };
    let columns = SortColumns {
        query_length: query_length(q_idx as usize),
        tblastx: report.tblastx,
    };
    let rows: std::collections::HashMap<_, Option<TableRow>> = group
        .subject_hits
        .iter()
        .map(|(&shown, hsps)| {
            let throws = pairwise::table_reads_throw(report.reads, shown, &group.subject_hits);
            (shown, (!throws).then(|| table_row(hsps, columns)))
        })
        .collect();
    // The row of each subject: that of the first hit that shows its HSPs (the hit of a copy of its
    // record before it, also one that the sort puts right before it, `QueryGroup::sorted`).
    let mut shown_in = std::collections::HashMap::new();
    for (shown, hit) in group.hsps() {
        shown_in.entry(hit.hit.s_idx).or_insert(shown);
    }
    let mut listed = std::collections::HashSet::new();
    for s_idx in query.iter().map(|hit| hit.hit.s_idx) {
        if listed.insert(s_idx) {
            scores.push(SubjectScores {
                q_idx,
                s_idx,
                occurrence,
                row: rows[&shown_in[&s_idx]],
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
