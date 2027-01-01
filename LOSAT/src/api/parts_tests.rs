use super::*;
use crate::report::query_warnings::MessageSeverity;
use crate::report::x_pairwise_par::tests::hit as identical_letters;

/// An HSP of the call's query 0 and its subject `s_idx`, known by its raw score.
fn hit(s_idx: u32, raw_score: i32) -> PairwiseHit {
    let mut row = identical_letters(0, s_idx, 3);
    row.hit.raw_score = raw_score;
    row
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

/// What the report of a result against the `-subject` record `subject` tells of its query, known
/// by the part's `number`: a later record's result has no messages (`PsiRoundIo::later_subject`).
fn report(parts: &mut Parts, number: i64, subject: usize) {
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
    let message = SearchMessage {
        severity: MessageSeverity::Warning,
        text: format!("part {number}"),
    };
    let messages = match subject {
        0 => vec![message],
        _ => Vec::new(),
    };
    parts.search_messages(0, messages);
}

// deltablast's `-num_iterations 0` of two queries in a batch against two `-subject` records: round
// 1's four results begin before the first is reported. deltablast gives later rounds to a batch's
// first query only: the second query's round 2 is made up, to test the order.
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
        report(&mut parts, number as i64, subject);
    }
    for (number, query) in [(4, 0), (5, 1)] {
        parts.round_begin(query, 2, 0);
        parts.subject_scores(vec![
            scores(0, number as f64),
            scores(1, number as f64 + 0.5),
        ]);
        report(&mut parts, number, 0);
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

#[test]
fn a_result_that_did_not_begin_is_an_error() {
    let mut parts = Parts::new(false);
    parts.round_begin(0, 1, 0);
    parts.round_result(1, 1, 0);
    let inputs = Inputs::new(&[], &[]);
    let finished = parts.finish_with_rows(Program::Psiblast, inputs, Vec::new(), None, None, 0);
    assert_eq!(
        finished.err().as_deref(),
        Some("the result (1, 1, 0) (query, round, subject) did not begin")
    );
}
