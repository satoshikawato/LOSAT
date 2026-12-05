use super::*;

fn id(text: &str) -> SetKey {
    use crate::seqid::accguide::parse_flags::{ANY_LOCAL, PARTIAL_OK, RAW_TEXT};
    let ids = crate::seqid::parse::parse_ids(
        text.as_bytes(),
        PARTIAL_OK | ANY_LOCAL | RAW_TEXT,
        &mut |_| {},
    )
    .unwrap();
    SetKey::Id(ids.into_iter().next().unwrap().unwrap())
}

// Review 1 of line DBID pssmrows, M1: only a shown subject that a previous key can be one
// handle with is refused (blast_format.cpp:541-553, cited at `refuse_unsure_shown`).
#[test]
fn only_a_shown_unsure_subject_is_refused() {
    let found = FoundBefore {
        found: vec![true, false, false],
        unsure: [(2, (id("gb|ABC12.1|"), id("emb|ABC12.1|")))]
            .into_iter()
            .collect(),
    };
    found
        .refuse_unsure_shown([0, 1], BlastpApp::Psiblast)
        .unwrap();
    let error = found
        .refuse_unsure_shown([0, 2], BlastpApp::Psiblast)
        .unwrap_err()
        .to_string();
    assert!(error.contains("gb|ABC12.1| and emb|ABC12.1|"), "{error}");
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/psiblast_aux_priv.cpp:512-545 (cited at
// `seqalign_pssm_evalue`).
#[test]
fn the_pssm_reads_an_absent_evalue_as_10_and_any_negative_one_as_0() {
    // A NaN, which the lists carry for the E-value that the Seq-align lacks: 10.
    assert_eq!(seqalign_pssm_evalue(f64::NAN), 10.0);
    assert_eq!(seqalign_pssm_evalue(-1.0), 0.0);
    // A database of a negative size gives negative E-values, which are 0 in the Seq-align.
    assert_eq!(seqalign_pssm_evalue(-3.5), 0.0);
    assert_eq!(seqalign_pssm_evalue(-1.0e-200), 0.0);
    assert_eq!(seqalign_pssm_evalue(1.0e-200), 0.0);
    assert_eq!(seqalign_pssm_evalue(0.5), 0.5);
    assert_eq!(seqalign_pssm_evalue(1.0e9), 10.0);
    assert!(included(-3.5, 0.002));
    assert!(!included(f64::NAN, 0.002));
}

// NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:236-241,489-512
// NCBI reference (598d8ae6): c++/src/algo/blast/api/psiblast_iteration.cpp:58-97
/// The query of the batch's last report that a deltablast round-1 call is given at its prefetch
/// and at its report (`round_one_scope`; fix round 3 of line DBID item dlzpdb, B1): with one round
/// or a batch of one query, the batch's (`ScopeRecords::dropped`); with rounds
/// (`-num_iterations 0`) and several queries, the last query's round 1 where the first query's
/// round 1 has no alignments (cell `nz.3az4.f15`, where the prefetch named the first query before
/// this round), and no round-1 call where it has some (round 2 of the first query follows) or
/// before that is known (the first query's own calls).
#[test]
fn a_round_one_call_ends_the_batch_only_after_a_first_round_one_without_alignments() {
    let scope = |batch: &std::ops::Range<usize>, one_round: bool| super::super::ScopeRecords {
        records: &[],
        start: 10,
        end: 20,
        in_pssm: None,
        // As `run_queries` names it.
        dropped: Some(match one_round {
            true => batch.end - 1,
            false => batch.start,
        }),
    };
    let dropped = |batch: std::ops::Range<usize>, one_round, first_alignments| {
        let scope = round_one_scope(
            scope(&batch, one_round),
            &batch,
            one_round,
            first_alignments,
        );
        assert_eq!((scope.start, scope.end), (10, 20));
        scope.dropped
    };
    for first_alignments in [None, Some(false), Some(true)] {
        assert_eq!(dropped(4..7, true, first_alignments), Some(6));
        assert_eq!(dropped(4..5, false, first_alignments), Some(4));
        assert_eq!(dropped(4..5, true, first_alignments), Some(4));
    }
    assert_eq!(dropped(4..7, false, None), None);
    assert_eq!(dropped(4..7, false, Some(false)), Some(6));
    assert_eq!(dropped(4..7, false, Some(true)), None);
}
