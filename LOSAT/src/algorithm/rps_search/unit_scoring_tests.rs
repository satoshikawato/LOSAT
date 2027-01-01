use super::*;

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

/// Each query's batch has the block of the batch's first valid query.
#[test]
fn a_batch_has_the_block_of_its_first_valid_query() {
    let queries: [&[u8]; 4] = [&[10, 11, 16, 7], &[21; 40], &[1, 19, 4, 5], &[20; 30]];
    let blocks = QueryBlocks::of_matrix(
        ScoringMatrix::Blosum45,
        queries.iter().map(|&query| Some(query)),
        &[0, 1, 1, 3],
        Stop::NONE,
    );
    assert!(blocks.queries[1].is_none());
    let block = |query: usize| values(&blocks.queries[query].unwrap());
    assert_eq!(
        blocks.batches.iter().map(values).collect::<Vec<_>>(),
        [block(0), block(2), block(2), block(3)]
    );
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
