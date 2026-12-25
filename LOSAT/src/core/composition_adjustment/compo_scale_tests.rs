use super::*;

// `s_GetScoreRange` keeps 0 in the range and skips `COMPO_SCORE_MIN`.
#[test]
fn the_score_range_holds_zero_and_skips_the_minimum() {
    let mut row = [5; BLASTAA_SIZE];
    row[1] = COMPO_SCORE_MIN;
    row[3] = -7;
    // Not a true amino acid: not read.
    row[21] = -100;
    assert_eq!(score_range::<XDropRedo>(&[row]), (-7, 5));
    assert_eq!(score_range::<XDropRedo>(&[[2; BLASTAA_SIZE]]), (0, 2));
}

// `s_RoundScoreMatrix`: `Nint` rounds half away from zero; below `INT_MIN` is `INT_MIN`.
#[test]
fn scores_round_as_ncbis_nint() {
    assert_eq!(round_score::<XDropRedo>(2.5), 3);
    assert_eq!(round_score::<XDropRedo>(-2.5), -3);
    assert_eq!(round_score::<XDropRedo>(-2.49), -2);
    assert_eq!(
        round_score::<XDropRedo>(COMPO_SCORE_MIN as f64),
        COMPO_SCORE_MIN
    );
    assert_eq!(round_score::<XDropRedo>(-1.0e12), i32::MIN);
}

// `s_ScalePSSM` on one hand-checked row: ratio 0 gives `COMPO_SCORE_MIN`, X and O the
// average (capped at -1), U the C score, `*` the start matrix's.
#[test]
fn a_scaled_row_is_ncbis() {
    let mut ratios = [1.0; BLASTAA_SIZE];
    ratios[0] = 0.0;
    ratios[1] = std::f64::consts::E; // A: 1/lambda
    ratios[3] = std::f64::consts::E * std::f64::consts::E; // C: 2/lambda
    let mut start = [0; BLASTAA_SIZE];
    start[ncbistdaa::STOP as usize] = -77;
    let mut probs = [0.0; BLASTAA_SIZE];
    probs[1] = 0.5;
    probs[3] = 0.5;
    let mut matrix = [[0; BLASTAA_SIZE]];
    scale_pssm::<XDropRedo>(&mut matrix, &[ratios], &[start], &probs, 0.5);
    let row = matrix[0];
    assert_eq!(row[0], COMPO_SCORE_MIN);
    assert_eq!(row[1], 2);
    assert_eq!(row[3], 4);
    assert_eq!(row[ncbistdaa::U as usize], 4);
    // The average is 3 > -1: X and O are -1.
    assert_eq!(row[ncbistdaa::X as usize], -1);
    assert_eq!(row[ncbistdaa::O as usize], -1);
    assert_eq!(row[ncbistdaa::STOP as usize], -77);
    assert_eq!(row[5], 0);
}

#[test]
fn all_zero_ratios_are_those_at_most_epsilon() {
    assert!(freq_ratios_all_zeros(&[]));
    assert!(freq_ratios_all_zeros(&[[0.0001; BLASTAA_SIZE]]));
    let mut row = [0.0; BLASTAA_SIZE];
    row[7] = 0.00011;
    assert!(!freq_ratios_all_zeros(&[row]));
}
