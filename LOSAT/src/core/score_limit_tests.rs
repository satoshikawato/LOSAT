use super::{add_scores, alignment_score, int4_holds, past_limit, INT4_LETTERS};
use crate::core::subject_split::MAX_DBSEQ_LEN;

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

#[test]
fn a_sum_of_two_parts_past_int4_is_the_mark() {
    for (a, b) in [(0, 0), (5, 7), (i32::MAX - 1, 0), (1 << 30, (1 << 30) - 2)] {
        assert_eq!(add_scores(a, b), a + b);
        assert!(!past_limit(add_scores(a, b)));
    }
    for (a, b) in [
        (1 << 30, (1 << 30) - 1),
        (1 << 30, 1 << 30),
        (i32::MAX, 0),
        (i32::MAX, i32::MAX),
    ] {
        assert!(past_limit(add_scores(a, b)));
        assert!(past_limit(add_scores(b, a)));
    }
}

/// The largest reward of a search that asks nothing for a hit (`ScanBatch::int4_seeds`) is 429, and no
/// reward passes `Int4` in `INT4_LETTERS` letters.
#[test]
fn int4_holds_every_score_up_to_its_last_letter() {
    assert!(int4_holds(MAX_DBSEQ_LEN, 429) && !int4_holds(MAX_DBSEQ_LEN, 430));
    assert!(int4_holds(INT4_LETTERS, 32_767) && !int4_holds(INT4_LETTERS + 1, 32_767));
    assert!(int4_holds(i32::MAX as usize, 1) && !int4_holds(i32::MAX as usize + 1, 1));
}
