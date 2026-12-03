use super::*;

fn align(score: i32, q: (i32, i32), s: (i32, i32)) -> Align {
    Align {
        score,
        rule: EMatrixAdjustRule::CompoScaleOldMatrix,
        query_start: q.0,
        query_end: q.1,
        match_start: s.0,
        match_end: s.1,
        frame: 0,
        edit_script: Vec::new(),
    }
}

// `s_WithDistinctEnds`: a new alignment that shares an end with a better one is dropped; one
// that beats it replaces every alignment that shares an end and goes to the head.
#[test]
fn distinct_ends_keep_the_best_of_a_shared_end() {
    let mut list = vec![align(100, (0, 50), (0, 50)), align(80, (60, 90), (60, 90))];
    with_distinct_ends::<XDropRedo>(align(90, (0, 40), (0, 40)), &mut list, true);
    assert_eq!(list.len(), 2);
    with_distinct_ends::<XDropRedo>(align(120, (10, 90), (10, 90)), &mut list, true);
    assert_eq!(
        list.iter().map(|a| a.score).collect::<Vec<_>>(),
        vec![120, 100]
    );
    // With different adjustments a similar end (contained, same diagonal) counts.
    with_distinct_ends::<XDropRedo>(align(110, (5, 45), (5, 45)), &mut list, false);
    assert_eq!(list.len(), 2);
}

// `s_HitlistReapContained` keeps the first of two nested HSPs unless the later scores more.
#[test]
fn contained_hsps_are_reaped() {
    let mut redone = vec![
        Redone {
            align: align(100, (0, 50), (0, 50)),
            e_value: 0.0,
            num: 1,
        },
        Redone {
            align: align(90, (10, 40), (10, 40)),
            e_value: 0.0,
            num: 1,
        },
        Redone {
            align: align(80, (60, 70), (60, 70)),
            e_value: 0.0,
            num: 1,
        },
    ];
    reap_contained::<XDropRedo>(&mut redone);
    assert_eq!(
        redone.iter().map(|r| r.align.score).collect::<Vec<_>>(),
        vec![100, 80]
    );
}

// `s_preliminaryTestNearIdentical`: the subject span must reach min(query length, 50) and
// the score per aligned column the cutoff.
#[test]
fn the_preliminary_near_identical_test_is_ncbis() {
    let a = align(1000, (0, 60), (0, 60));
    assert!(preliminary_test_near_identical(100, &a, 16.0));
    assert!(!preliminary_test_near_identical(100, &a, 17.0));
    let short = align(1000, (0, 20), (0, 20));
    assert!(!preliminary_test_near_identical(100, &short, 1.0));
    assert!(preliminary_test_near_identical(20, &short, 1.0));
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_kappa.c:102-116
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_kappa.c:3687-3733
/// A significant list's scores are divided by the scaling factor and get bit scores; RPS-BLAST's
/// list that is not (every list under an `-evalue` of NaN) keeps the redo's scaled scores and the
/// bit score 0, as NCBI's rpsblast writes them (`0.0 bits (880)` where the significant score is
/// 28).
#[test]
fn a_raw_list_keeps_the_scaled_score_and_a_bit_score_of_0() {
    use super::Kept;
    assert_eq!(Kept::Normalized.score(880), 28);
    assert_eq!(Kept::Raw.score(880), 880);
    assert_eq!(Kept::Raw.bit_score(880, 0.267, -3.34), 0.0);
    let bits = Kept::Normalized.bit_score(28, 0.267 / 32.0, -3.34);
    assert_eq!(
        bits,
        (28.0 * (0.267 / 32.0) * 32.0 - -3.34) / std::f64::consts::LN_2
    );
    // psiblast's Smith-Waterman redo at `-comp_based_stats 0` runs at the scale 1
    // (`smith_waterman::RedoScale::UNADJUSTED`): the score is the redo's and the bit score is
    // unscaled.
    assert_eq!(Kept::Normalized.score_at(880, 32.0), 28);
    assert_eq!(Kept::Raw.score_at(880, 32.0), 880);
    assert_eq!(Kept::Raw.bit_score_at(880, 0.267, -3.34, 32.0), 0.0);
    assert_eq!(Kept::Normalized.score_at(28, 1.0), 28);
    assert_eq!(
        Kept::Normalized.bit_score_at(28, 0.267, -3.34, 1.0),
        (28.0 * 0.267 - -3.34) / std::f64::consts::LN_2
    );
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_kappa.c:3724-3733 (cited at
// `Kept::hand_back_counts`): a significant list's identities and positives are counted, a raw
// list's are `Blast_HSPInit`'s 0 and 0, which its Seq-aligns show, and it is marked uncounted for
// the reports' recount; no count is made for a raw list.
#[test]
fn a_raw_list_hands_back_no_counts() {
    use super::Kept;
    let mut hsp = BlastpHsp::from_hit(crate::common::Hit {
        identity: 0.0,
        length: 190,
        mismatch: 2,
        gapopen: 0,
        q_start: 1,
        q_end: 190,
        s_start: 1,
        s_end: 190,
        e_value: 1e-5,
        bit_score: 10.0,
        num_ident: 188,
        query_frame: 0,
        query_length: 190,
        q_idx: 0,
        s_idx: 0,
        raw_score: 20,
        sort_query_offset: 0,
        sort_query_end: 0,
        sort_subject_offset: 0,
        sort_subject_end: 0,
        has_sort_offsets: false,
        gap_info: None,
        num_positives: 190,
    });
    let mut normalized = hsp.clone();
    Kept::Normalized.hand_back_counts(&mut normalized, |hsp| {
        (hsp.num_ident - 1, hsp.num_positives - 1)
    });
    assert_eq!(
        (
            normalized.num_ident,
            normalized.num_positives,
            normalized.engine_uncounted
        ),
        (187, 189, false)
    );
    Kept::Raw.hand_back_counts(&mut hsp, |_| unreachable!("a raw list is not counted"));
    assert_eq!(
        (hsp.num_ident, hsp.num_positives, hsp.engine_uncounted),
        (0, 0, true)
    );
}
