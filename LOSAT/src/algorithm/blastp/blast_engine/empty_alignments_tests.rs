use super::*;
use crate::algorithm::blastp::hsp::{BlastpHsp, BlastpHspList};
use crate::blastinput::seq_range::RecordPlacement;
use crate::common::Hit;

/// An HSP of subject `s_idx` whose query range is `q` and subject range `s` (1-based, closed;
/// `(n + 1, n)` is the range of length 0 at offset `n`).
fn hsp(q: (usize, usize), s: (usize, usize), s_idx: u32) -> BlastpHsp {
    BlastpHsp::from_hit(hit(q, s, s_idx))
}

/// The hit of [`hsp`], of query 0.
fn hit(q: (usize, usize), s: (usize, usize), s_idx: u32) -> Hit {
    Hit {
        identity: 0.0,
        length: s.1 + 1 - s.0,
        mismatch: 0,
        gapopen: 0,
        q_start: q.0,
        q_end: q.1,
        s_start: s.0,
        s_end: s.1,
        e_value: 1.0,
        bit_score: 10.0,
        num_ident: 0,
        query_frame: 0,
        query_length: 100,
        q_idx: 0,
        s_idx,
        raw_score: 20,
        sort_query_offset: 0,
        sort_query_end: 0,
        sort_subject_offset: 0,
        sort_subject_end: 0,
        has_sort_offsets: false,
        gap_info: None,
        num_positives: 0,
    }
}

fn lists(hsps: Vec<BlastpHsp>) -> Vec<Option<BlastpHitList>> {
    let mut hit_list = BlastpHitList::new(10);
    let oid = hsps[0].s_idx;
    hit_list.update(BlastpHspList {
        oid,
        query_index: 0,
        hsps,
        best_evalue: 1.0,
    });
    vec![None, Some(hit_list)]
}

// NCBI's exception, from the official 2.17.0 binary (`-subject` with an HSP of length 0 at
// offset 0 of the subject): exit 255 and this text after `Error: `.
#[test]
fn a_length_zero_hsp_at_the_start_of_a_subject_throws_the_mappers_exception() {
    let root = crate::ncbi_exception::NCBI_BUILD_ROOT;
    let thrown = subject_start_exception(
        &lists(vec![hsp((5, 4), (1, 0), 0)]),
        (
            &Placements::default(),
            crate::blastinput::seq_range::KeptSearched::none(),
        ),
        true,
    )
    .expect("an HSP of length 0 at the first letter");
    // The second query's list shows it: NCBI throws in the search of that query's batch.
    assert_eq!(thrown.query, 1);
    let exception = thrown.exception;
    // LOSAT's words of NCBI's text (`crate::wording`, as `what` gives it).
    let ncbi = format!(
        "NCBI C++ Exception:\n    T0 \"{root}/src/objects/seq/seq_align_mapper_base.cpp\", line 1292: Error: (CAnnotMapperException::eBadAlignment) Mapped alignment contains gaps and can not be converted to dense-diag.\n"
    );
    assert_eq!(
        exception.what(),
        crate::wording::losat_bytes(ncbi.as_bytes()).into_owned()
    );
}

#[test]
fn only_a_shown_length_zero_hsp_at_the_first_letter_of_a_searched_subject_throws() {
    let none = Placements::default();
    let at = |hsps: Vec<BlastpHsp>, placements: &Placements, subject_set: bool| {
        subject_start_exception(
            &lists(hsps),
            (
                placements,
                crate::blastinput::seq_range::KeptSearched::none(),
            ),
            subject_set,
        )
        .is_some()
    };
    // Not at the second letter, not a letter of an ordinary HSP, not with a database.
    assert!(!at(vec![hsp((5, 4), (2, 1), 0)], &none, true));
    assert!(!at(vec![hsp((1, 10), (1, 10), 0)], &none, true));
    assert!(!at(vec![hsp((5, 4), (1, 0), 0)], &none, false));
    // The query's first letter does not matter by itself.
    assert!(!at(vec![hsp((1, 0), (2, 1), 0)], &none, true));
    assert!(at(vec![hsp((1, 0), (1, 0), 0)], &none, true));
    // `-subject_loc 24-189` of subject 0: record offset 23 is relative offset 0.
    let ranged = Placements(vec![RecordPlacement {
        offset: 23,
        length: 200,
    }]);
    assert!(at(vec![hsp((5, 4), (24, 23), 0)], &ranged, true));
    assert!(!at(vec![hsp((5, 4), (25, 24), 0)], &ranged, true));
    assert!(!at(vec![hsp((5, 4), (1, 0), 0)], &ranged, true));
}

// Line DBID hlb fix 3, review rv3 N-r3-2: the refusal before the reports asks the frees model of
// each query that shows an HSP of length 0 with the records that the query's report writes in its
// subjects' places (`found_records`, `report_prep::HeldLetters::found_section_records`; review rv2
// P-B1): a subject whose own record NCBI's scope finds no Bioseq for, but whose Bioseq the query's
// scope finds as the query (case (b)), is in the section only through that record, and its
// ungapped HSP of length 0 frees the merge's segment.
#[test]
fn the_refusal_of_a_freeing_merge_reads_each_querys_found_records() {
    use crate::report::db_subject::ParsedSubject;
    use crate::report::pairwise::FoundRecord;
    use crate::seqid::defline_set::{BlastDefline, DeflineSet};
    use crate::seqid::model::{ParsedSeqId, PdbSeqId, TextseqId};
    let record = |id: ParsedSeqId| {
        Arc::new(
            ParsedSubject::new(DeflineSet {
                deflines: vec![BlastDefline {
                    title: Some(b"t".to_vec()),
                    ids: vec![id],
                    ..BlastDefline::default()
                }],
                utf8: false,
            })
            .unwrap(),
        )
    };
    let genbank = |accession: &str| {
        record(ParsedSeqId::Genbank(TextseqId {
            accession: Some(accession.as_bytes().to_vec()),
            version: Some(1),
            ..TextseqId::default()
        }))
    };
    let unserved = record(ParsedSeqId::Pdb(PdbSeqId {
        mol: b"1AB1".to_vec(),
        chain: Some(321),
        rel: None,
        chain_id: None,
    }));
    assert!(unserved.scope_finds_none());
    let query = genbank("AB000002");
    let parsed = [Some(genbank("AB000001")), Some(unserved)];
    // Query 1 (the second): subject 0's HSP over query 1-30, subject 1's of length 0 at 7.
    let row = |s_idx: u32, q: (usize, usize), raw_score: i32| {
        PairwiseHit::from(Hit {
            q_idx: 1,
            raw_score,
            bit_score: f64::from(raw_score),
            e_value: 1.0 / f64::from(raw_score),
            ..hit(q, q, s_idx)
        })
    };
    let rows = [row(0, (1, 30), 300), row(1, (7, 6), 200)];
    let hit_lists = lists(vec![hsp((1, 30), (1, 30), 0), hsp((7, 6), (7, 6), 1)]);
    let titles: Vec<Arc<[u8]>> = (0..2).map(|_| Arc::from(&b"t"[..])).collect();
    let refuse = |found_records: &dyn Fn(usize) -> Vec<FoundRecord>| {
        refuse_merge_frees(
            PairwiseView::QueryAnchored {
                identity: true,
                anchored: true,
            },
            crate::report::hit_sort::ReportSort::default(),
            2,
            &hit_lists,
            Some(&rows[..]),
            &|_: Range<usize>| -> Result<Vec<PairwiseHit>> { unreachable!("the call's rows") },
            &titles,
            (&parsed, found_records),
            false,
        )
    };
    // Query 1's record in subject 1's place: the section holds its HSP of length 0.
    let found = |q_idx: usize| -> Vec<FoundRecord> {
        match q_idx {
            1 => vec![((1, 1), Arc::clone(&query))],
            _ => Vec::new(),
        }
    };
    let error = refuse(&found).expect_err("the merge frees");
    assert_eq!(error.to_string(), UNPORTED_ANCHORED_FREE);
    // Without it (the closure the models read before P-B1), the section skips subject 1.
    assert!(refuse(&|_| Vec::new()).is_ok());
}
