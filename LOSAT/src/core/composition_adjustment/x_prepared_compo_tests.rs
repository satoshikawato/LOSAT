use super::*;
use crate::core::composition_adjustment::redo_alignment::redo_calc_lambda;

// NCBI reference (598d8ae6): c++/src/algo/blast/composition_adjustment/composition_adjustment.c:1414-1530
// No NCBI counterpart: deterministic inputs to compare the unchanged port with the prepared
// call. These are equivalence tests, not a replacement for the live NCBI whole-search gate.
fn composition(length: usize, mut seed: u64) -> BlastAminoAcidComposition {
    let sequence: Vec<_> = (0..length)
        .map(|_| {
            seed ^= seed << 13;
            seed ^= seed >> 7;
            seed ^= seed << 17;
            TRUE_CHAR_POSITIONS[seed as usize % COMPO_NUM_TRUE_AA] as u8
        })
        .collect();
    read_aa_composition(&sequence)
}

fn check_result(a: &Option<BlastAdjustScoresResult>, b: &Option<BlastAdjustScoresResult>) {
    match (a, b) {
        (None, None) => {}
        (Some(a), Some(b)) => {
            assert_eq!(a.matrix_adjust_rule, b.matrix_adjust_rule);
            assert_eq!(a.adjusted_matrix, b.adjusted_matrix);
            assert_eq!(
                a.pvalue_for_this_pair.map(f64::to_bits),
                b.pvalue_for_this_pair.map(f64::to_bits)
            );
            assert_eq!(a.lambda_ratio.to_bits(), b.lambda_ratio.to_bits());
        }
        _ => panic!("prepared result status differs"),
    }
}

fn check_workspace(a: &BlastCompositionWorkspace, b: &BlastCompositionWorkspace) {
    for (a, b) in a.mat_final.iter().zip(&b.mat_final) {
        assert!(bits_equal(a, b), "mat_final differs by bits");
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/composition_adjustment/composition_adjustment.c:1354-1408,1414-1530
#[test]
fn prepared_compo_matches_full_adjustment() {
    let mut prepared_calls = 0;
    for matrix in [
        ScoringMatrix::Blosum62,
        ScoringMatrix::Blosum45,
        ScoringMatrix::Pam30,
    ] {
        let info = build_matrix_info(matrix, 0.3176).unwrap();
        for mode in [
            BlastCompoAdjustMode::CompositionMatrixAdjust,
            BlastCompoAdjustMode::ForceFullMatrixAdjust,
        ] {
            let workspace = BlastCompositionWorkspace::new(matrix).unwrap();
            let mut builder = BatchBuilder::new(&info, &workspace);
            let mut problems = Vec::new();
            for i in 1..=9 {
                let qlen = 79 + 11 * i;
                let slen = 113 + 7 * i;
                let q = composition(qlen, i as u64 * 131 + 1);
                let s = composition(slen, i as u64 * 971 + 7);
                builder.push(&info, &q, qlen as i32, &s, slen as i32, mode, &workspace);
                problems.push((q, qlen as i32, s, slen as i32));
            }
            let mut batch = builder.solve();
            for (i, (q, qlen, s, slen)) in problems.iter().enumerate() {
                let prepared = batch.take(&info, q, *qlen, s, *slen, mode, &workspace);
                prepared_calls += usize::from(prepared.is_some());
                let mut reference_workspace = workspace.clone();
                let mut candidate_workspace = workspace.clone();
                // A pair p-value is deliberately computed after taking the prepared object.
                let test_index = (i % 2) as i32;
                let reference = blast_adjust_scores_prepared(
                    &info,
                    q,
                    *qlen,
                    s,
                    *slen,
                    mode,
                    test_index,
                    &mut reference_workspace,
                    redo_calc_lambda,
                    None,
                )
                .unwrap();
                let candidate = blast_adjust_scores_prepared(
                    &info,
                    q,
                    *qlen,
                    s,
                    *slen,
                    mode,
                    test_index,
                    &mut candidate_workspace,
                    redo_calc_lambda,
                    prepared,
                )
                .unwrap();
                check_result(&reference, &candidate);
                check_workspace(&reference_workspace, &candidate_workspace);
            }
        }
    }
    assert!(
        prepared_calls >= 27,
        "must execute the new path, including multi-lane batches"
    );
}

// NCBI reference (598d8ae6): c++/src/algo/blast/composition_adjustment/composition_adjustment.c:1354-1399,1487-1517
#[test]
fn prepared_compo_rejects_changed_inputs_before_consumption() {
    let info = build_matrix_info(ScoringMatrix::Blosum62, 0.3176).unwrap();
    let workspace = BlastCompositionWorkspace::new_blosum62();
    let q = composition(180, 117);
    let s = composition(211, 991);
    let mode = BlastCompoAdjustMode::ForceFullMatrixAdjust;
    let mut builder = BatchBuilder::new(&info, &workspace);
    builder.push(&info, &q, 180, &s, 211, mode, &workspace);
    let mut batch = builder.solve();
    assert_eq!(batch.entries.len(), 1);

    let mut changed_q = q.clone();
    changed_q.prob[1] = f64::from_bits(changed_q.prob[1].to_bits() + 1);
    assert!(batch
        .take(&info, &changed_q, 180, &s, 211, mode, &workspace)
        .is_none());
    changed_q = q.clone();
    changed_q.prob[0] = -0.0;
    assert_eq!(q.prob[0].to_bits(), 0);
    assert!(batch
        .take(&info, &changed_q, 180, &s, 211, mode, &workspace)
        .is_none());
    changed_q = q.clone();
    changed_q.num_true_amino_acids += 1;
    assert!(batch
        .take(&info, &changed_q, 180, &s, 211, mode, &workspace)
        .is_none());
    let mut changed_s = s.clone();
    changed_s.prob[27] = f64::NAN;
    assert!(batch
        .take(&info, &q, 180, &changed_s, 211, mode, &workspace)
        .is_none());
    changed_s = s.clone();
    changed_s.num_true_amino_acids += 1;
    assert!(batch
        .take(&info, &q, 180, &changed_s, 211, mode, &workspace)
        .is_none());
    assert!(batch
        .take(&info, &q, 181, &s, 211, mode, &workspace)
        .is_none());
    assert!(batch
        .take(&info, &q, 180, &s, 212, mode, &workspace)
        .is_none());
    assert!(batch
        .take(
            &info,
            &q,
            180,
            &s,
            211,
            BlastCompoAdjustMode::CompositionMatrixAdjust,
            &workspace
        )
        .is_none());
    let mut changed_info = info.clone();
    changed_info.position_based = true;
    assert!(batch
        .take(&changed_info, &q, 180, &s, 211, mode, &workspace)
        .is_none());
    changed_info = info.clone();
    changed_info.matrix = ScoringMatrix::Pam30;
    assert!(batch
        .take(&changed_info, &q, 180, &s, 211, mode, &workspace)
        .is_none());
    for field in 0..3 {
        let mut changed = workspace.clone();
        let value = match field {
            0 => &mut changed.mat_b[19][19],
            1 => &mut changed.first_standard_freq[19],
            _ => &mut changed.second_standard_freq[19],
        };
        *value = f64::from_bits(value.to_bits() + 1);
        assert!(batch
            .take(&info, &q, 180, &s, 211, mode, &changed)
            .is_none());
    }
    assert_eq!(
        batch.entries.iter().filter(|entry| entry.is_some()).count(),
        1
    );

    // Finalization inputs are deliberately not cached; even if they differ, use the caller's
    // current values and compare every cell against the unchanged path.
    changed_info = info.clone();
    changed_info.ungapped_lambda = 0.29;
    changed_info.start_matrix[1][E_STOP_CHAR] += 1;
    let prepared = batch.take(&changed_info, &q, 180, &s, 211, mode, &workspace);
    assert!(prepared.is_some());
    let mut a = workspace.clone();
    let mut b = workspace.clone();
    let reference = blast_adjust_scores_prepared(
        &changed_info,
        &q,
        180,
        &s,
        211,
        mode,
        1,
        &mut a,
        redo_calc_lambda,
        None,
    )
    .unwrap();
    let candidate = blast_adjust_scores_prepared(
        &changed_info,
        &q,
        180,
        &s,
        211,
        mode,
        1,
        &mut b,
        redo_calc_lambda,
        prepared,
    )
    .unwrap();
    check_result(&reference, &candidate);
    check_workspace(&a, &b);
    assert!(batch
        .take(&info, &q, 180, &s, 211, mode, &workspace)
        .is_none());
}

// NCBI reference (598d8ae6): c++/src/algo/blast/composition_adjustment/composition_adjustment.c:1439-1444,1487-1517
#[test]
fn prepared_compo_is_bounded_and_consumes_once() {
    let info = build_matrix_info(ScoringMatrix::Blosum62, 0.3176).unwrap();
    let workspace = BlastCompositionWorkspace::new_blosum62();
    let q = composition(100, 11);
    let s = composition(120, 21);
    let mode = BlastCompoAdjustMode::ForceFullMatrixAdjust;
    let mut builder = BatchBuilder::new(&info, &workspace);
    for _ in 0..MAX_ENTRIES + 3 {
        builder.push(&info, &q, 100, &s, 120, mode, &workspace);
    }
    assert_eq!(builder.pending.len(), MAX_ENTRIES);
    assert!(builder.pending.capacity() <= MAX_ENTRIES);
    assert!(accounted_bytes(MAX_ENTRIES) <= MAX_BYTES);
    let mut batch = builder.solve();
    for _ in 0..MAX_ENTRIES {
        assert!(batch
            .take(&info, &q, 100, &s, 120, mode, &workspace)
            .is_some());
    }
    assert!(batch
        .take(&info, &q, 100, &s, 120, mode, &workspace)
        .is_none());
    let mut builder = BatchBuilder::new(&info, &workspace);
    builder.push(
        &info,
        &BlastAminoAcidComposition::empty(),
        100,
        &s,
        120,
        mode,
        &workspace,
    );
    builder.push(
        &info,
        &q,
        100,
        &s,
        120,
        BlastCompoAdjustMode::CompositionBasedStats,
        &workspace,
    );
    builder.push(
        &info,
        &q,
        100,
        &s,
        120,
        BlastCompoAdjustMode::NoCompositionBasedStats,
        &workspace,
    );
    let mut position_info = info.clone();
    position_info.position_based = true;
    builder.push(&position_info, &q, 100, &s, 120, mode, &workspace);
    assert!(builder.pending.is_empty());

    // The production begin operation frees old ready entries before constructing its next group.
    let mut installed = BatchBuilder::new(&info, &workspace);
    installed.push(&info, &q, 100, &s, 120, mode, &workspace);
    installed.install();
    READY.with(|ready| assert_eq!(ready.borrow().as_ref().unwrap().entries.len(), 1));
    let replacement = BatchBuilder::begin(&info, &workspace);
    READY.with(|ready| assert!(ready.borrow().is_none()));
    assert!(replacement.pending.is_empty());
}

// NCBI reference (598d8ae6): c++/src/algo/blast/composition_adjustment/composition_adjustment.c:1401-1402,1501-1530
#[test]
fn prepared_compo_preserves_failed_newton_fallback() {
    let info = build_matrix_info(ScoringMatrix::Blosum62, 0.3176).unwrap();
    let workspace = BlastCompositionWorkspace::new_blosum62();
    let q = composition(141, 17);
    let s = composition(191, 29);
    let mode = BlastCompoAdjustMode::ForceFullMatrixAdjust;
    let mut builder = BatchBuilder::new(&info, &workspace);
    builder.push(&info, &q, 141, &s, 191, mode, &workspace);
    builder.push(&info, &q, 141, &s, 191, mode, &workspace);
    let mut batch = builder.solve();
    for test_index in [0, 1] {
        let mut prepared = batch
            .take(&info, &q, 141, &s, 191, mode, &workspace)
            .unwrap();
        // A deterministic failed-solver fixture exercises the stored nonzero-status branch;
        // convergence and successful x bits are independently checked in the first test.
        prepared.output.status = 1;
        prepared.output.x.fill(f64::NAN);
        let mut a = workspace.clone();
        let mut b = workspace.clone();
        a.mat_final[0][0] = 13.25;
        b.mat_final[0][0] = 13.25;
        let reference = blast_adjust_scores_prepared(
            &info,
            &q,
            141,
            &s,
            191,
            BlastCompoAdjustMode::CompositionBasedStats,
            test_index,
            &mut a,
            redo_calc_lambda,
            None,
        )
        .unwrap();
        let candidate = blast_adjust_scores_prepared(
            &info,
            &q,
            141,
            &s,
            191,
            mode,
            test_index,
            &mut b,
            redo_calc_lambda,
            Some(prepared),
        )
        .unwrap();
        check_result(&reference, &candidate);
        check_workspace(&a, &b);
        assert_eq!(b.mat_final[0][0].to_bits(), 13.25f64.to_bits());
        assert_eq!(
            candidate.unwrap().matrix_adjust_rule,
            EMatrixAdjustRule::CompoScaleOldMatrix
        );
    }
}
