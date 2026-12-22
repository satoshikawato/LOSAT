use super::*;
use crate::common::Hit;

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

fn of_hits(hits: &[PairwiseHit], tblastx: bool, reads: RowReads) -> Vec<SubjectScores> {
    let report = TableReport {
        sort: ReportSort::default(),
        tblastx,
        reads,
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
    let scores = of_hits(&hits, false, RowReads::All);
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
    let scores = of_hits(&[hsp((0, 0), (1, 90), 60.5, 1e-7, 60)], true, RowReads::All);
    let row = scores[0].row.expect("a row");
    assert_eq!(row.text().percent_identity, "22.22%");
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:2913-2921
/// A subject has no row where the table cannot read one of its HSPs, by the rule of the program's
/// Seq-aligns; the query's other subjects keep theirs.
#[test]
fn a_subject_with_an_hsp_that_the_table_cannot_read_has_no_row() {
    use super::pairwise::PairwiseEdge;
    let std_segs = RowReads::StdSegs { remaps: false };
    for (edge, reads) in [
        (PairwiseEdge::QueryLeftOfRecord, RowReads::DenseSegs),
        (PairwiseEdge::NullbStdSegLengths, std_segs),
        (PairwiseEdge::NullbEmptySubjectRow { left: false }, std_segs),
    ] {
        let mut hits = [
            hsp((0, 7), (1, 100), 60.5, 1e-9, 90),
            hsp((0, 7), (101, 150), 50.0, 1e-7, 49),
            hsp((0, 3), (1, 20), 40.1, 0.5, 20),
        ];
        hits[1].edge = edge;
        hits[1].hit.has_sort_offsets = true;
        hits[1].hit.sort_query_end = 50;
        let rows = |reads| {
            of_hits(&hits, false, reads)
                .iter()
                .map(|scores| (scores.s_idx, scores.row.is_some()))
                .collect::<Vec<_>>()
        };
        assert_eq!(rows(reads), [(7, false), (3, true)], "{edge:?}");
        assert_eq!(rows(RowReads::All), [(7, true), (3, true)], "{edge:?}");
    }
}

/// The subjects (`ParsedSubject::of_record`) of the `-subject` records `fasta`, read under
/// `-parse_deflines`, by subject index.
fn records_of(
    fasta: &[u8],
) -> Vec<Option<std::sync::Arc<crate::report::db_subject::ParsedSubject>>> {
    use crate::blastinput::fasta_reader::{read_all, FastaInputSource, ReaderConfig};
    let config = ReaderConfig::subject("BLASTP", true, false).with_parse_deflines(true);
    let mut source = FastaInputSource::from_bytes(fasta, config);
    read_all(&mut source, &mut |_| Ok(()))
        .unwrap()
        .iter()
        .map(|record| {
            let believed = record.believed().expect("parsed ids");
            let subject =
                crate::report::db_subject::ParsedSubject::of_record(believed, &record.title);
            Some(std::sync::Arc::new(subject))
        })
        .collect()
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml_format.cpp:478-487 (cited at
// `db_subject::joined_in_reports`)
/// Line DBID item s7v: two `-subject` records of one accession with and without a version
/// (`gb|AAA00001|` and `gb|AAA00001.1|`, as `x7s7/v_s1.fa`), whose hits follow each other, are
/// one hit of the reports that join following hits (`db_subject::rank_joins_in_hit`): NCBI BLAST+
/// 2.17.0's outfmt 0 of `v_s1.fa` lists one description row (row db.x7.s7.v.bp.f0), so the second
/// subject has the first's row, made of both subjects' HSPs. Without parsed ids each has its own.
#[test]
fn a_subject_of_a_weak_id_family_shown_in_the_one_before_has_its_row() {
    let parsed = records_of(b">gb|AAA00001| part A\nMKV\n>gb|AAA00001.1| part B\nMKV\n");
    assert_eq!(parsed.len(), 2);
    let report = TableReport {
        sort: ReportSort::default(),
        tblastx: false,
        reads: RowReads::All,
        parsed: &parsed,
    };
    let hits = [
        hsp((0, 0), (1, 150), 317.0, 9e-116, 150),
        hsp((0, 1), (151, 290), 293.0, 1e-106, 140),
    ];
    let scores = SubjectScores::of_hits(&hits, &report, |_| 290);
    let pairs: Vec<_> = scores.iter().map(|s| (s.q_idx, s.s_idx)).collect();
    assert_eq!(pairs, [(0, 0), (0, 1)]);
    let row = scores[0].row.expect("a row");
    assert_eq!(scores[1].row, Some(row));
    assert_eq!((row.max_score, row.total_score), (317.0, 610.0));
    assert_eq!((row.query_cover, row.e_value), (100, 9e-116));
    let alone = of_hits(&hits, false, RowReads::All);
    let maxima: Vec<_> = alone
        .iter()
        .map(|s| s.row.map(|row| row.max_score))
        .collect();
    assert_eq!(maxima, [Some(317.0), Some(293.0)]);
}
