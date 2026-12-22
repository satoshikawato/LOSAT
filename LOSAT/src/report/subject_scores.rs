//! The values that NCBI's description table shows of each subject of a query (Max Score, Total
//! Score, Query Cover, E value, Per. Ident), for a caller that shows a table of its own (LOSAT
//! Web's, `api::local_blast::FormatObserver::subject_scores`): the values of outfmt 0's
//! `-sorthits` table, made by the functions that write it (`pairwise::write_description_table`),
//! of every subject of the hit list, whatever `-num_descriptions` and `-outfmt` are. With them the
//! title of the subject's alignment heading, made by the functions that write the heading
//! (`pairwise::HeadingReads`), whatever `-num_alignments` is.

use super::hit_sort::ReportSort;
use super::pairwise::{self, PairwiseHit, SortColumnValues, SortColumns};
use super::x_pairwise_par::{shown_subjects, QueryGroup};

/// The values of one subject of a query in NCBI's description table.
#[derive(Clone, Debug, PartialEq)]
pub struct SubjectScores {
    /// The query, as `Hit::q_idx` of the final hit list counts.
    pub q_idx: u32,
    /// The subject, as `Hit::s_idx` of the final hit list counts.
    pub s_idx: u32,
    /// The title of the subject's alignment heading in outfmt 0: its definition lines without the
    /// `>`, unwrapped, a newline between two of them. Never empty: where NCBI writes no heading,
    /// or an empty one, the id of its line `Sequence with id <id> no longer exists in database`.
    pub title: Vec<u8>,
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
    /// The part of the query that the subject's HSPs cover together, in percent.
    pub query_cover: i64,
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
    /// The scores and the E-value as `GetScoreString` writes them, the cover as `N%`, and the
    /// identity as NCBI's Web table does (`NStr::DoubleToString`, two decimals, and `%`); BLAST+'s
    /// `-sorthits` text rounds the same number to a whole one.
    pub fn text(&self) -> TableRowText {
        use super::outfmt6::{
            format_bitscore_ncbi, format_evalue_ncbi, format_total_bitscore_ncbi,
        };
        TableRowText {
            max_score: format_bitscore_ncbi(self.max_score),
            total_score: format_total_bitscore_ncbi(self.total_score),
            query_cover: format!("{}%", self.query_cover),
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
    /// What the alignment headings read of the subjects; its parsed Seq-ids also say which
    /// subjects one row shows (`db_subject::rank_joins_in_hit`).
    pub(crate) headings: pairwise::HeadingReads<'a>,
}

impl SubjectScores {
    /// The values of each subject of the hit list `hits` (each query's HSPs one after the other,
    /// as the reports print them), in the order of the subjects' first HSPs. `query_length`: the
    /// length of a query's Bioseq by its index, that of the report's `Length=` line. A subject
    /// whose HSPs the report shows in the row of another (copies of one record) has that row's
    /// values and title.
    pub(crate) fn of_hits(
        hits: &[PairwiseHit],
        report: &TableReport<'_>,
        query_length: impl Fn(usize) -> usize,
    ) -> Vec<SubjectScores> {
        let joins = |previous: u32, s_idx: u32| {
            super::db_subject::rank_joins_in_hit(
                report.headings.parsed,
                previous as usize,
                s_idx as usize,
            )
        };
        let mut scores = Vec::new();
        for query in hits.chunk_by(|a, b| a.hit.q_idx == b.hit.q_idx) {
            let q_idx = query[0].hit.q_idx;
            let indexed: Vec<_> = query.iter().enumerate().collect();
            let Some(group) = QueryGroup::sorted(
                &indexed,
                report.headings.titles,
                joins,
                report.sort,
                (report.tblastx, &[]),
            ) else {
                continue;
            };
            let columns = SortColumns {
                query_length: query_length(q_idx as usize),
                tblastx: report.tblastx,
            };
            let rows: std::collections::HashMap<u32, (Vec<u8>, Option<TableRow>)> = group
                .subject_hits
                .iter()
                .map(|(&shown, hsps)| {
                    let throws =
                        pairwise::table_reads_throw(report.reads, shown, &group.subject_hits);
                    let title = report.headings.title(&group, q_idx as usize, shown);
                    (
                        shown,
                        (title, (!throws).then(|| table_row(hsps, columns))),
                    )
                })
                .collect();
            let s_idxs = || query.iter().map(|hit| hit.hit.s_idx);
            let mut listed = std::collections::HashSet::new();
            for (s_idx, shown) in s_idxs().zip(shown_subjects(s_idxs(), joins)) {
                if listed.insert(s_idx) {
                    let (title, row) = &rows[&shown];
                    scores.push(SubjectScores {
                        q_idx,
                        s_idx,
                        title: title.clone(),
                        row: *row,
                    });
                }
            }
        }
        scores
    }
}

/// The row of a subject's HSPs `hsps` in the table's order.
fn table_row(hsps: &[&PairwiseHit], columns: SortColumns) -> TableRow {
    let shown = pairwise::shown_hsp(hsps);
    let (max_score, e_value) = pairwise::table_scores(shown);
    let values = SortColumnValues::of(hsps, shown, columns);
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
