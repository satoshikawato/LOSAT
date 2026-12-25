// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:509-573
use super::*;

#[test]
fn word_index_pair_order_and_boundaries() {
    for window in [1, 3, 4, 10, 40] {
        for a in [0u16, 7, 100, 65530] {
            for b in 0..48 {
                for c in 0..48 {
                    let starts = [a, b, c];
                    let valid = starts.iter().any(|x| {
                        starts.iter().any(|y| (3..window).contains(&i32::from(x.abs_diff(*y))))
                    });
                    let mut cell = NONE;
                    let kept = starts.into_iter().any(|s| possible(&mut cell, s, window));
                    assert!(!valid || kept);
                }
            }
        }
    }
    for distance in 0..=41 {
        let mut cell = NONE;
        assert!(!possible(&mut cell, 100, 40));
        assert_eq!(possible(&mut cell, 100 - distance, 40), (3..40).contains(&distance));
    }
}
