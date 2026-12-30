use super::{alignment_score, past_limit, score_limit_error};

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
fn the_error_ends_the_run_as_an_engine_error() {
    let error = score_limit_error();
    let native = error
        .downcast_ref::<crate::cli::NativeError>()
        .expect("an engine error");
    assert_eq!(native.exit, 3);
    let text = String::from_utf8_lossy(&native.message);
    assert!(text.starts_with("LOSAT engine error: The score of an alignment is 2147483647 or more"));
    assert!(text.contains("-reward") && text.ends_with(".\n"));
}
