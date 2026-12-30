use super::{alignment_score, past_limit};

#[test]
fn a_score_past_int4_is_the_mark_and_every_other_is_kept() {
    let limit = i64::from(i32::MAX);
    for exact in [0, 1, -1, limit - 1, i64::from(i32::MIN)] {
        assert_eq!(i64::from(alignment_score(exact)), exact);
        assert!(!past_limit(alignment_score(exact)));
    }
    // 2^32 + 5 wraps to 5.
    for exact in [limit, limit + 1, (1 << 32) + 5, i64::MAX] {
        assert!(past_limit(alignment_score(exact)));
    }
}
