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
        e_value_read: false,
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

// DECISIONS 63 S3: at `RedoScale::COMPO` (`SCALING_FACTOR`), the scaled helpers
// (`Kept::{score_at, bit_score_at}`, `RedoLink::new_with_scale`, `RedoRun::new_with_scale`)
// produce the exact same values as the default X-drop constructors and scorers.
#[test]
fn scaled_helpers_match_default_at_compo_scale() {
    use super::smith_waterman::RedoScale;
    use super::{Kept, RedoLink, RedoRun, SCALING_FACTOR};

    for kept in [Kept::Normalized, Kept::Raw] {
        for scaled in [-33, -16, 0, 15, 16, 17, 880, 1024] {
            assert_eq!(kept.score_at(scaled, SCALING_FACTOR), kept.score(scaled));
        }
        for score in [0, 1, 28, 320] {
            let lambda = 0.267 / SCALING_FACTOR;
            let log_k = -3.34;
            assert_eq!(
                kept.bit_score_at(score, lambda, log_k, SCALING_FACTOR)
                    .to_bits(),
                kept.bit_score(score, lambda, log_k).to_bits()
            );
        }
    }

    let link_ctx = LinkContext {
        lambda: 0.267,
        log_k: -3.1941832122778293,
        query_length: 120,
        length_adjustment: 14,
        eff_searchsp: 500_000,
    };
    for cutoff in [0, 1, 25, 47] {
        let default = RedoLink::new(cutoff, link_ctx);
        let scaled = RedoLink::new_with_scale(cutoff, link_ctx, RedoScale::COMPO);
        assert_eq!(scaled.cutoff_s, default.cutoff_s);
        assert_eq!(
            scaled.params.gap_prob.to_bits(),
            default.params.gap_prob.to_bits()
        );
        assert_eq!(
            scaled.params.gap_decay_rate.to_bits(),
            default.params.gap_decay_rate.to_bits()
        );
        assert_eq!(
            scaled.params.cutoff_small_gap,
            default.params.cutoff_small_gap
        );
        assert_eq!(scaled.params.cutoff_big_gap, default.params.cutoff_big_gap);
        assert_eq!(
            scaled.params.query_translated,
            default.params.query_translated
        );
        assert_eq!(
            scaled.params.subject_translated,
            default.params.subject_translated
        );
        assert_eq!(
            scaled.context.lambda.to_bits(),
            default.context.lambda.to_bits()
        );
        assert_eq!(
            scaled.context.log_k.to_bits(),
            default.context.log_k.to_bits()
        );
        assert_eq!(scaled.context.query_length, default.context.query_length);
        assert_eq!(
            scaled.context.length_adjustment,
            default.context.length_adjustment
        );
        assert_eq!(scaled.context.eff_searchsp, default.context.eff_searchsp);
    }

    let query = [
        ncbistdaa::M,
        ncbistdaa::A,
        ncbistdaa::U,
        ncbistdaa::W,
        ncbistdaa::C,
        ncbistdaa::X,
    ];
    let query_nomask = [
        ncbistdaa::M,
        ncbistdaa::A,
        ncbistdaa::U,
        ncbistdaa::W,
        ncbistdaa::C,
        ncbistdaa::K,
    ];
    let karlin = KarlinParams {
        lambda: 0.267 / SCALING_FACTOR,
        k: 0.041,
        h: 0.14,
        alpha: 1.9,
        beta: -30.0,
    };
    let log_k = 0.041f64.glibc_ln();
    let rows = vec![[1i32; crate::core::blast_util::BLASTAA_SIZE]; query.len()];
    let default_run = RedoRun::new(
        &query,
        &query_nomask,
        karlin,
        log_k,
        (11, 1),
        (25.0, 50),
        QueryPssm::new(rows.clone()),
        PssmGapScratch::new(),
    );
    let scaled_run = RedoRun::new_with_scale(
        &query,
        &query_nomask,
        karlin,
        log_k,
        (11, 1),
        (25.0, 50),
        QueryPssm::new(rows),
        PssmGapScratch::new(),
        RedoScale::COMPO,
    );
    assert_eq!(scaled_run.query, default_run.query);
    assert_eq!(scaled_run.query_nomask, default_run.query_nomask);
    assert_eq!(scaled_run.query_data.data(), default_run.query_data.data());
    assert_eq!(scaled_run.query_data.length, default_run.query_data.length);
    assert_eq!(scaled_run.query_words, default_run.query_words);
    assert_eq!(
        scaled_run.query_true_amino_acids,
        default_run.query_true_amino_acids
    );
    assert_eq!(
        scaled_run.karlin.lambda.to_bits(),
        default_run.karlin.lambda.to_bits()
    );
    assert_eq!(
        scaled_run.karlin.k.to_bits(),
        default_run.karlin.k.to_bits()
    );
    assert_eq!(scaled_run.log_k.to_bits(), default_run.log_k.to_bits());
    assert_eq!(scaled_run.gap_open, default_run.gap_open);
    assert_eq!(scaled_run.gap_extend, default_run.gap_extend);
    assert_eq!(scaled_run.x_dropoff, default_run.x_dropoff);
    assert_eq!(
        scaled_run.near_identical_cutoff.to_bits(),
        default_run.near_identical_cutoff.to_bits()
    );
    assert_eq!(scaled_run.bound_check, default_run.bound_check);
    assert_eq!(scaled_run.bound_exceeded, default_run.bound_exceeded);
}
