use super::*;

// NCBI reference (598d8ae6): c++/src/algo/blast/core/aa_ungapped.c:513-552
#[test]
fn pssm_triplet_hit_matches_scalar_across_signed_boundaries() {
    let mut state = 123_456u32;
    for window in [4, 40, 100_000] {
        for offset in [0, window, (1 << 30) - 2 * window - 512] {
            assert!(XHitBf::fits(offset, 256, window, 3));
            for s in 0..256 {
                let here = s + offset;
                state = state.wrapping_mul(1_664_525).wrapping_add(1_013_904_223);
                for last in [
                    -(1 << 30),
                    (1 << 30) - 1,
                    state as i32,
                    -window,
                    here - window,
                    here - window + 1,
                    here - 3,
                    here - 2,
                    here,
                    here + 1,
                ] {
                    for flag in [0, 1] {
                        let mut old = DiagStruct::default();
                        old.set_last_hit(last);
                        old.set_flag(flag);
                        let mut new = old;
                        let expected = x_test_hit(&mut old, s, offset, window, 3);
                        assert_eq!(triplet_hit(&mut new, s, offset, window), expected);
                        assert_eq!(new, old);
                    }
                }
            }
        }
    }
}
