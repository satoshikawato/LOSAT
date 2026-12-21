use super::*;
use crate::common::Hit;
use crate::report::x_pairwise_par::{shown_subjects, QueryGroup};

/// An HSP of query `q_idx` and subject `s_idx` over the query's letters `query` (1-based, closed).
fn hsp(
    ids: (u32, u32),
    query: (usize, usize),
    bits: f64,
    e_value: f64,
    idents: usize,
) -> PairwiseHit {
    let length = query.1 + 1 - query.0;
    PairwiseHit::from(Hit {
        identity: 100.0 * idents as f64 / length as f64,
        length,
        mismatch: (length - idents) as i64,
        gapopen: 0,
        q_start: query.0,
        q_end: query.1,
        s_start: 1,
        s_end: length,
        e_value,
        bit_score: bits,
        num_ident: idents,
        query_frame: 1,
        query_length: 0,
        q_idx: ids.0,
        s_idx: ids.1,
        raw_score: 25,
        sort_query_offset: 0,
        sort_query_end: 0,
        sort_subject_offset: 0,
        sort_subject_end: 0,
        has_sort_offsets: false,
        gap_info: None,
        num_positives: idents,
    })
}

fn of_hits(hits: &[PairwiseHit], tblastx: bool) -> Vec<SubjectScores> {
    let report = TableReport {
        sort: ReportSort::default(),
        tblastx,
        reads: RowReads::All,
        parsed: &[],
    };
    SubjectScores::of_hits(hits, &report, |_| 200)
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:4261-4309
#[test]
fn each_subject_shows_its_best_hsp_and_what_its_hsps_cover_together() {
    let hits = [
        // The first HSP has the lower E-value; the second the higher bits, which the row shows.
        hsp((0, 7), (1, 100), 50.0, 1e-9, 90),
        hsp((0, 7), (51, 150), 60.5, 1e-7, 99),
        hsp((0, 3), (1, 20), 40.1, 0.5, 20),
        hsp((2, 7), (1, 200), 400.0, 0.0, 200),
    ];
    let scores = of_hits(&hits, false);
    let pairs: Vec<_> = scores.iter().map(|s| (s.q_idx, s.s_idx)).collect();
    assert_eq!(pairs, [(0, 7), (0, 3), (2, 7)]);
    let row = scores[0].row.expect("a row");
    assert_eq!((row.max_score, row.total_score), (60.5, 110.5));
    assert_eq!((row.query_cover, row.e_value), (75, 1e-7));
    let text = row.text();
    assert_eq!(
        (&*text.max_score, &*text.total_score, &*text.query_cover),
        ("60.5", "110", "75%")
    );
    assert_eq!(
        (&*text.e_value, &*text.percent_identity),
        ("1e-07", "99.00%")
    );
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:1462-1489
#[test]
fn a_tblastx_identity_is_over_nucleotides_as_blast_shows_it() {
    let scores = of_hits(&[hsp((0, 0), (1, 90), 60.5, 1e-7, 60)], true);
    let row = scores[0].row.expect("a row");
    assert_eq!(row.text().percent_identity, "22.22%");
}

/// The rows of a query are those of the report's own group (`QueryGroup::sorted`), whose HSPs the
/// `-sorthits` table reads: with subjects whose HSPs are apart, subjects shown in the row of the
/// one before, ties, and every `-sorthits` and `-sorthsps`.
#[test]
fn the_rows_are_those_of_the_reports_group() {
    let mut state = 1u32;
    let mut below = |n: u32| {
        state = state.wrapping_mul(1_103_515_245).wrapping_add(12_345);
        (state >> 16) % n
    };
    let joins = |before: u32, s_idx: u32| before / 3 == s_idx / 3 && s_idx != 4;
    let (mut joined, mut apart, mut moved) = (0, 0, 0);
    for case in 0..400 {
        let mut hits: Vec<PairwiseHit> = Vec::new();
        for _ in 0..1 + below(12) {
            let s_idx = below(9);
            for _ in 0..1 + below(3) {
                let from = 1 + below(100) as usize;
                let to = from + 19 + below(80) as usize;
                let bits = f64::from(below(6)) * 10.5;
                hits.push(hsp((0, s_idx), (from, to), bits, f64::from(below(3)), 15));
            }
        }
        let option = |value: u32| value.checked_sub(1).map(|value| value as u8);
        let report = TableReport {
            sort: ReportSort {
                hits: option(case % 6),
                hsps: option(case / 6 % 6),
            },
            tblastx: case % 7 == 0,
            reads: RowReads::All,
            parsed: &[],
        };
        let columns = SortColumns {
            query_length: 200,
            tblastx: report.tblastx,
        };
        let (subjects, rows) = query_rows(&hits, &report, joins, columns);

        let indexed: Vec<_> = hits.iter().enumerate().collect();
        let group = QueryGroup::sorted(&indexed, &[], joins, report.sort, (report.tblastx, &[]))
            .expect("the query has hits");
        let s_idxs: Vec<u32> = hits.iter().map(|hit| hit.hit.s_idx).collect();
        let shown = shown_subjects(s_idxs.iter().copied(), joins);
        let mut expected: Vec<(u32, Option<TableRow>)> = Vec::new();
        for (&s_idx, shown) in s_idxs.iter().zip(&shown) {
            if expected.iter().all(|&(listed, _)| listed != s_idx) {
                let row = table_row(&group.subject_hits[shown], columns, report.reads);
                expected.push((s_idx, row));
            }
        }
        let given: Vec<_> = subjects
            .iter()
            .map(|&(s_idx, row)| (s_idx, rows[row]))
            .collect();
        assert_eq!(given, expected, "case {case}: {:?}", report.sort);
        assert_eq!(rows.len(), group.subject_order.len(), "case {case}");

        joined += usize::from(rows.len() < subjects.len());
        apart += usize::from(s_idxs.chunk_by(|a, b| a == b).count() > subjects.len());
        let unsorted = TableReport {
            sort: ReportSort::default(),
            ..report
        };
        moved += usize::from(query_rows(&hits, &unsorted, joins, columns).1 != rows);
    }
    // The cases hold each kind.
    assert!(
        joined > 50 && apart > 50 && moved > 10,
        "{joined} {apart} {moved}"
    );
}
