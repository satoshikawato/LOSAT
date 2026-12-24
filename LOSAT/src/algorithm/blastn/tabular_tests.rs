use super::*;

fn hsp(
    q: (usize, usize),
    s: (usize, usize),
    minus: bool,
    ops: Option<Vec<GapEditOp>>,
) -> BlastnHsp {
    BlastnHsp {
        identity: 0.0,
        length: 0,
        mismatch: 0,
        gapopen: 0,
        q_start: q.0,
        q_end: q.1,
        s_start: s.0,
        s_end: s.1,
        e_value: 0.0,
        bit_score: 0.0,
        num_ident: 0,
        query_frame: if minus { -1 } else { 1 },
        query_length: 1000,
        q_idx: 0,
        s_idx: 0,
        raw_score: 0,
        internal_q_offset_0: 0,
        internal_q_end_0: (q.1 - q.0 + 1) as i32,
        internal_s_offset_0: 0,
        internal_s_end_0: s.0.max(s.1) - s.0.min(s.1) + 1,
        internal_query_context_offset: 0,
        gap_info: ops,
        num_positives: 0,
    }
}

#[test]
fn query_positions_follow_the_columns() {
    // Query 11..=20 against subject 101..=111 with a query gap after 4 columns.
    let gapped = hsp(
        (11, 20),
        (101, 111),
        false,
        Some(vec![
            GapEditOp::Sub(4),
            GapEditOp::Del(1),
            GapEditOp::Sub(6),
        ]),
    );
    assert_eq!(query_position(&gapped, 100, 0, false), 10);
    assert_eq!(query_position(&gapped, 103, 0, false), 13);
    assert_eq!(query_position(&gapped, 104, 0, false), -1);
    assert_eq!(query_position(&gapped, 105, 0, false), 14);
    assert_eq!(query_position(&gapped, 110, 0, false), 19);
    // A minus-strand HSP: the query descends along the subject.
    let minus = hsp((11, 20), (110, 101), true, None);
    assert_eq!(query_position(&minus, 100, 0, true), 19);
    assert_eq!(query_position(&minus, 109, 0, true), 10);
}

#[test]
fn uniq_coverage_skips_subject_letters_covered_before() {
    // Two HSPs on disjoint subject ranges: both query ranges count.
    let a = hsp((1, 100), (1, 100), false, None);
    let b = hsp((201, 300), (201, 300), false, None);
    assert_eq!(uniq_seq_coverage(&[a.clone(), b], 0, true).unwrap(), 200);
    // The same subject letters 2^32 apart are not the same (a subject of 2^32 letters or more,
    // line RG-D2 item ls): both query ranges count.
    #[cfg(target_pointer_width = "64")]
    {
        let far = hsp((201, 300), (1 + (1 << 32), 100 + (1 << 32)), false, None);
        assert_eq!(uniq_seq_coverage(&[a.clone(), far], 0, true).unwrap(), 200);
    }
    // A repeat of the query on the same subject letters counts once.
    let repeat = hsp((401, 500), (1, 100), false, None);
    assert_eq!(
        uniq_seq_coverage(&[a.clone(), repeat], 0, true).unwrap(),
        100
    );
    // A partly covered HSP: only its uncovered subject part maps to query letters.
    let partial = hsp((501, 600), (51, 150), false, None);
    assert_eq!(uniq_seq_coverage(&[a, partial], 0, true).unwrap(), 100 + 50);
    assert_eq!(uniq_subject_coverage(&[], 100, 0, true), -1);
}
