use super::*;
use crate::algorithm::tblastx::lookup::prepare_matrix_lookup_query_for_word_size;
use crate::algorithm::tblastx::translation::QueryFrame;

const MATRICES: [ScoringMatrix; 8] = [
    ScoringMatrix::Blosum45,
    ScoringMatrix::Blosum50,
    ScoringMatrix::Blosum62,
    ScoringMatrix::Blosum80,
    ScoringMatrix::Blosum90,
    ScoringMatrix::Pam30,
    ScoringMatrix::Pam70,
    ScoringMatrix::Pam250,
];

fn frame(letters: &[u8]) -> QueryFrame {
    QueryFrame {
        frame: 0,
        aa_seq: [&[0], letters, &[0]].concat().into(),
        aa_seq_nomask: None,
        aa_len: letters.len(),
        orig_len: letters.len(),
        seg_masks: Vec::new(),
    }
}

fn values(block: &KarlinParams) -> (f64, f64, f64) {
    (block.lambda, block.k, block.h)
}

#[test]
fn the_values_are_made_again_only_for_another_scoring() {
    let b62 = ProteinScoringSpec::default();
    let b45 = ProteinScoringSpec {
        matrix: ScoringMatrix::Blosum45,
        gap_open: 14,
        gap_extend: 2,
    };
    let b62_9_2 = ProteinScoringSpec {
        gap_open: 9,
        gap_extend: 2,
        ..b62
    };
    for cbs in [false, true] {
        let mut scoring = UnitScoring::of(b62, cbs).unwrap();
        for (spec, again) in [
            (b62, false),
            (b45, true),
            (b45, false),
            (b62, true),
            (b62_9_2, true),
        ] {
            assert_eq!(scoring.take(spec).unwrap(), again);
            assert_eq!(scoring.spec, spec);
            assert_eq!(
                values(&scoring.gapped),
                values(&lookup_protein_params(&spec))
            );
            assert_eq!(scoring.sbp.is_some(), cbs);
        }
    }
}

/// The blocks of a later volume's matrix are those that the run's set-up makes of its own matrix
/// (`rps_hooks::rps_contexts`).
#[test]
fn the_blocks_of_a_matrix_are_the_set_ups() {
    let queries: Vec<Vec<u8>> = vec![
        (1..=22).chain(5..19).collect(),
        vec![21; 40],
        vec![10, 11, 11, 16, 7, 1, 19, 21, 21, 4, 5],
        vec![20; 30],
    ];
    let frames: Vec<Vec<QueryFrame>> = queries.iter().map(|q| vec![frame(q)]).collect();
    let batches = [0..1, 1..3, 3..4];
    for matrix in MATRICES {
        let (_, _, contexts) =
            prepare_matrix_lookup_query_for_word_size(&frames, 3, false, matrix, None);
        let blocks =
            QueryBlocks::of_matrix(matrix, queries.iter().map(|q| Some(q.as_slice())), &batches);
        for (ctx, block) in contexts.iter().zip(&blocks.queries) {
            assert_eq!(
                block.as_ref().map(values),
                ctx.is_valid.then(|| values(&ctx.karlin_params))
            );
        }
        assert!(blocks.queries[1].is_none());
        let block = |query: usize| values(&blocks.queries[query].unwrap());
        assert_eq!(
            blocks.batches.iter().map(values).collect::<Vec<_>>(),
            [block(0), block(2), block(2), block(3)]
        );
    }
}

/// A query is valid with every matrix or with none: a block fails only where the mean score is not
/// negative or no score is positive, and every letter alone has a negative mean in every table (so
/// every mixture has) and, but for the letters without a positive score in any table, a positive
/// score. The run's decision of the batches that it searches, made with the first volume's matrix,
/// is every volume's.
#[test]
fn the_validity_of_a_query_does_not_depend_on_the_matrix() {
    for letter in 0..28u8 {
        let query = [letter; 50];
        let valid = MATRICES.map(|matrix| query_ungapped_block(matrix, &query).is_some());
        assert!(valid.iter().all(|&v| v == valid[0]), "{letter}: {valid:?}");
    }
}
