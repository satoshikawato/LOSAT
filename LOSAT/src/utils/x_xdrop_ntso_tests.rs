use crate::utils::xdrop_simd::{fits_8bit, Scores};

/// `holds` answers as the shared 8-bit kernels' `fits_8bit` with `gap_extend` 1 to 8, no negative
/// opening cost and a reward of at least 0, on both sides of every limit and at the ends of `i32`.
#[test]
fn holds_is_the_shared_range_test() {
    let ends = [i32::MIN, i32::MIN + 1, -1, i32::MAX - 63, i32::MAX];
    let mut held = 0usize;
    for gap_open in (0..=66).chain(ends) {
        for gap_extend in (0..=10).chain(ends) {
            for reward in [0, 1, 2, 3, 5, 10, 31, 61, 62, 63, 64]
                .into_iter()
                .chain(ends)
            {
                let near = 126i32
                    .wrapping_sub(gap_open)
                    .wrapping_sub(gap_extend)
                    .wrapping_sub(reward.wrapping_mul(2));
                let around = (-2..=2).map(|d| near.wrapping_add(d));
                for x_drop in [0, 1, 30, 62, 63, 64, 110, 126, 127]
                    .into_iter()
                    .chain(ends)
                    .chain(around)
                {
                    let cell = [reward];
                    let scores = Scores::Flat { data: &cell, n: 1 };
                    let want = (1..=8).contains(&gap_extend)
                        && gap_open >= 0
                        && reward >= 0
                        && fits_8bit(&scores, gap_open, gap_extend, x_drop).is_some();
                    held += usize::from(want);
                    assert_eq!(
                        super::holds(gap_open, gap_extend, x_drop, reward),
                        want,
                        "{gap_open} {gap_extend} {x_drop} {reward}"
                    );
                }
            }
        }
    }
    assert!(held > 1000);
}
