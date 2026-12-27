/// `holds` is the shared 8-bit kernels' cheap test (`fits_8bit`) with `gap_extend` 1 to 8 and no
/// negative opening cost, at every edge of the three values.
#[test]
fn holds_is_the_shared_range_test() {
    let edge = [
        i32::MIN,
        i32::MIN + 1,
        -1,
        i32::MAX - 63,
        i32::MAX - 1,
        i32::MAX,
    ];
    let costs = || (0..=130).chain(edge);
    for (gap_open, gap_extend) in costs().flat_map(|o| costs().map(move |e| (o, e))) {
        for x_drop in costs() {
            let goe = i64::from(gap_open) + i64::from(gap_extend);
            let want = (1..=8).contains(&gap_extend)
                && gap_open >= 0
                && i64::from(x_drop).max(goe) + goe < 127;
            assert_eq!(
                super::holds(gap_open, gap_extend, x_drop),
                want,
                "{gap_open} {gap_extend} {x_drop}"
            );
        }
    }
}
