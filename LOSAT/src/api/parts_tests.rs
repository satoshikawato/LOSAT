use super::*;
use crate::common::Hit;
use crate::report::query_warnings::MessageSeverity;

/// An HSP of the call's query 0 and its subject `s_idx`, known by its raw score.
fn hit(s_idx: u32, raw_score: i32) -> PairwiseHit {
    PairwiseHit::from(Hit {
        identity: 100.0,
        length: 3,
        mismatch: 0,
        gapopen: 0,
        q_start: 1,
        q_end: 3,
        s_start: 1,
        s_end: 3,
        e_value: 1e-10,
        bit_score: 50.0,
        num_ident: 3,
        query_frame: 1,
        query_length: 3,
        q_idx: 0,
        s_idx,
        raw_score,
        sort_query_offset: 0,
        sort_query_end: 0,
        sort_subject_offset: 0,
        sort_subject_end: 0,
        has_sort_offsets: false,
        gap_info: None,
        num_positives: 3,
    })
}

/// The values of subject `s_idx` in the description table, known by their maximal score.
fn scores(s_idx: u32, max_score: f64) -> SubjectScores {
    SubjectScores {
        q_idx: 0,
        s_idx,
        occurrence: None,
        row: Some(TableRow {
            max_score,
            total_score: max_score,
            query_cover: Some(100),
            e_value: 1e-10,
            percent_identity: 100.0,
        }),
    }
}

/// What a call's report tells of its query, known by the part's `number`.
fn report(parts: &mut Parts, number: i64) {
    parts.query_stats(
        0,
        XmlStats {
            hsp_len: 1,
            eff_space: number,
            kappa: 0.1,
            lambda: 0.2,
            entropy: 0.3,
        },
    );
    parts.search_messages(
        0,
        vec![SearchMessage {
            severity: MessageSeverity::Warning,
            text: format!("part {number}"),
        }],
    );
}

// deltablast's `-num_iterations 0` of two queries in a batch against two `-subject` records: round
// 1's four results begin before the first is reported, then each query has its round 2 against
// both records.
#[test]
fn the_records_come_by_query_round_and_subject() {
    let record = |title: &str| FastaRecord::new("id", title.as_bytes(), b"MKV");
    let (query, subject) = ([record("q0"), record("q1")], [record("s0"), record("s1")]);
    let mut parts = Parts::new(true);
    let first = [(0, 1, 0), (0, 1, 1), (1, 1, 0), (1, 1, 1)];
    for (number, &(query, round, subject)) in first.iter().enumerate() {
        parts.round_begin(query, round, subject);
        assert_eq!(parts.current(), number);
        parts.subject_scores(vec![scores(0, number as f64)]);
    }
    // The pair of the second result, whose record the reports name by another sequence: the lookup
    // is by the call's own numbers.
    parts.round_result(0, 1, 1);
    parts.found_subjects(vec![FoundSubject {
        pair: (0, 0),
        id: crate::api::Id::new(b"found"),
        length: 99,
    }]);
    for (number, &(query, round, subject)) in first.iter().enumerate() {
        parts.round_result(query, round, subject);
        assert_eq!(parts.current(), number);
        report(&mut parts, number as i64);
    }
    for (number, query) in [(4, 0), (5, 1)] {
        parts.round_begin(query, 2, 0);
        parts.subject_scores(vec![
            scores(0, number as f64),
            scores(1, number as f64 + 0.5),
        ]);
        report(&mut parts, number);
    }
    let lists = vec![
        Arc::new(vec![hit(0, 0), hit(0, 1)]),
        Arc::new(vec![hit(0, 10)]),
        Arc::new(vec![hit(0, 20)]),
        Arc::new(Vec::new()),
        Arc::new(vec![hit(1, 40), hit(0, 41)]),
        Arc::new(vec![hit(1, 50)]),
    ];
    let inputs = Inputs::new(&query, &subject);
    let (finished, rows) = parts
        .finish_with_rows(Program::Psiblast, inputs, lists, None, None, 7)
        .unwrap();
    let hsps: Vec<_> = (finished.hsps.iter())
        .map(|hsp| (hsp.raw_score, hsp.q_idx, hsp.round, hsp.s_idx, hsp.rank))
        .collect();
    assert_eq!(
        hsps,
        [
            (0, 0, 1, 0, 0),
            (1, 0, 1, 0, 1),
            (10, 0, 1, 1, 2),
            (40, 0, 2, 1, 0),
            (41, 0, 2, 0, 1),
            (20, 1, 1, 0, 0),
            (50, 1, 2, 1, 0),
        ]
    );
    let places: Vec<usize> = finished.hsps.iter().map(|hsp| hsp.index).collect();
    assert_eq!(places, (7..14).collect::<Vec<_>>());
    let subjects: Vec<_> = (finished.hsps.iter())
        .map(|hsp| (hsp.subject_id.to_str().unwrap(), hsp.subject_length))
        .collect();
    let (s0, s1) = (("s0", 3), ("s1", 3));
    assert_eq!(subjects, [s0, s0, ("found", 99), s1, s0, s0, s1]);
    assert_eq!(
        finished.lengths,
        [(0, 2), (1, 1), (4, 2), (2, 1), (3, 0), (5, 1)]
    );
    // The values of the first record's result stand for the round.
    let space = |stats: &Option<QueryStats>| stats.as_ref().unwrap().eff_space;
    let first: Vec<i64> = finished.query_stats.iter().map(space).collect();
    assert_eq!(first, [0, 2]);
    let rounds: Vec<Vec<i64>> = (finished.rounds.iter())
        .map(|rounds| rounds.stats.iter().map(space).collect())
        .collect();
    assert_eq!(rounds, [[0, 4], [2, 5]]);
    let messages: Vec<_> = (finished.query_messages.iter())
        .map(|message| (message.q_idx, message.round, message.text.as_str()))
        .collect();
    assert_eq!(
        messages,
        [
            (0, 1, "part 0"),
            (0, 2, "part 4"),
            (1, 1, "part 2"),
            (1, 2, "part 5")
        ]
    );
    let rows: Vec<(usize, f64)> = (rows.iter())
        .map(|row| (row.first, row.row.max_score))
        .collect();
    assert_eq!(
        rows,
        [
            (7, 0.0),
            (9, 1.0),
            (10, 4.5),
            (11, 4.0),
            (12, 2.0),
            (13, 5.5)
        ]
    );
}
