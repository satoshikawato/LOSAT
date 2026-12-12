use super::*;
use crate::algorithm::blastn::alignment::{
    build_blastna_matrix, extend_gapped_heuristic_with_scratch, GapAlignScratch,
};

#[test]
fn packed_score_bound_never_rejects_a_passing_alignment() {
    let matrix = build_blastna_matrix(1, -3);
    assert!(supports(&matrix));
    assert!(!supports(&build_blastna_matrix(2, -3)));
    let mut scratch = GapAlignScratch::new();
    let mut state = 0x1d2e_8073_abc5_bd99u64;
    let mut byte = || {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        state as u8
    };
    let mut rejections = 0;
    for round in 0..6000 {
        let mut query = [0u8; 128];
        let mut packed = [0u8; 32];
        for b in &mut packed {
            *b = byte();
        }
        for b in &mut query {
            *b = byte() & if round % 7 == 0 { 15 } else { 3 };
        }
        let k = if round % 3 == 0 {
            11 + byte() as usize % 30
        } else {
            11
        };
        let q = byte() as usize % (129 - k);
        let s = byte() as usize % (129 - k);
        for j in 0..k {
            query[q + j] = packed[(s + j) / 4] >> (2 * (3 - (s + j) % 4)) & 3;
        }
        // A gap or an ambiguity at different distances from the seed.
        if round % 4 == 0 && q + k + 4 <= query.len() {
            query[q + 11..q + k + 4].rotate_right(1);
        }
        let x = 7 + round % 10;
        let score = extend_gapped_heuristic_with_scratch(
            &query,
            &packed,
            128,
            q + 3,
            s + 3,
            1,
            1,
            -3,
            &matrix,
            5,
            2,
            x,
            &mut scratch,
            true,
        )
        .4;
        assert!(!below(&query, &packed, 128, q + 3, s + 3, x, score));
        if below(&query, &packed, 128, q + 3, s + 3, x, 17) {
            assert!(score < 17);
            rejections += 1;
        }
    }
    assert!(rejections > 100);
    // Neither a truncated anchor nor an out-of-range X-drop is certified.
    assert!(!below(&[0; 64], &[0; 16], 64, 1, 7, 12, 30));
    assert!(!below(&[0; 128], &[0; 32], 128, 60, 60, 17, 30));
}
