use super::*;

// NCBI reference (598d8ae6): c++/include/algo/blast/core/ncbi_std.h:112
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:1739-1749
#[test]
fn the_best_evalue_is_ncbis_min_from_int4_max_so_a_nan_takes_its_place() {
    assert_eq!(best_evalue([]), 2147483647.0);
    assert_eq!(best_evalue([3.0, 1e-5, 2.0]), 1e-5);
    assert_eq!(best_evalue([0.5, 0.5]), 0.5);
    // NCBI's MIN keeps the best only when the e-value is above it: a NaN e-value becomes
    // the best, and the e-value after a NaN best replaces it (`<` from INT4_MAX, or `f64::min`,
    // kept INT4_MAX and 1e-5).
    assert!(best_evalue([f64::NAN]).is_nan());
    assert!(best_evalue([1e-5, f64::NAN]).is_nan());
    assert_eq!(best_evalue([f64::NAN, 1e-5]), 1e-5);
    assert_eq!(best_evalue([f64::NAN, 1e12]), 1e12);
    // NCBI's `MIN` macro (ncbi_std.h:112) takes its second argument only when the first is above
    // it, so for equal zeros the e-value's sign.
    for (best, evalue, min) in [
        (1.0, 2.0, 1.0),
        (2.0, 1.0, 1.0),
        (1.0, 1.0, 1.0),
        (0.0, -0.0, -0.0),
        (-0.0, 0.0, 0.0),
        (f64::INFINITY, 1e300, 1e300),
        (1e300, f64::INFINITY, 1e300),
    ] {
        assert_eq!(ncbi_min_evalue(best, evalue).to_bits(), f64::to_bits(min));
    }
    assert!(ncbi_min_evalue(1e-5, f64::NAN).is_nan());
    assert_eq!(ncbi_min_evalue(f64::NAN, 1e-5), 1e-5);
}

// NCBI reference (598d8ae6): c++/include/algo/blast/core/ncbi_std.h:117
// NCBI's `MAX` macro takes its first argument when it is at least the second: the first for
// equal zeros, the second when either is NaN.
#[test]
fn ncbis_max_takes_its_second_argument_for_a_nan() {
    for (a, b, max) in [
        (1.0, 2.0, 2.0),
        (2.0, 1.0, 2.0),
        (0.0, -0.0, 0.0),
        (-0.0, 0.0, -0.0),
        (f64::INFINITY, 1e300, f64::INFINITY),
    ] {
        assert_eq!(ncbi_max_evalue(a, b).to_bits(), f64::to_bits(max));
    }
    assert!(ncbi_max_evalue(0.0, f64::NAN).is_nan());
    assert_eq!(ncbi_max_evalue(f64::NAN, 0.0), 0.0);
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:1996
// NCBI reference (598d8ae6): c++/src/algo/blast/composition_adjustment/redo_alignment.c:1567
#[test]
fn the_reap_keeps_a_nan_and_the_early_termination_ends_one() {
    assert!(evalue_not_above(1.0, 1.0));
    assert!(!evalue_not_above(1.5, 1.0));
    assert!(evalue_not_above(f64::NAN, 1.0));
    assert!(evalue_not_above(1e300, f64::NAN));
    // The early termination goes on (does not end the match) only for `evalue <= limit`: a NaN
    // best e-value ends it, as INT4_MAX did only under a limit below it (an `-evalue` below
    // about 4.29e8, five times which is INT4_MAX).
    assert!(!evalue_not_at_most(5.0, 5.0));
    assert!(evalue_not_at_most(5.5, 5.0));
    assert!(evalue_not_at_most(f64::NAN, 5.0));
    assert!(evalue_not_at_most(f64::NAN, 5.0 * 1e10));
    assert!(!evalue_not_at_most(best_evalue([]), 5.0 * 1e9));
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_hits.c:1389-1404
// Two e-values below 1.0e-180 compare as equal, and so does a NaN on either side (the C
// comparison gives 0 for it): blastx's sorts of HSPs and of lists rely on that order.
#[test]
fn evalue_comp_is_equal_below_1e_180_and_for_a_nan() {
    use std::cmp::Ordering::{Equal, Greater, Less};
    for (a, b, order) in [
        (1e-5, 2.0, Less),
        (2.0, 1e-5, Greater),
        (0.5, 0.5, Equal),
        (1e-200, 1e-190, Equal),
        (0.0, 1e-181, Equal),
        (1e-200, 1e-180, Less),
        (f64::INFINITY, 1e300, Greater),
        (f64::NAN, 1e-5, Equal),
        (1e-5, f64::NAN, Equal),
        (f64::NAN, 1e-200, Equal),
        (f64::NAN, f64::NAN, Equal),
    ] {
        assert_eq!(evalue_comp(a, b), order, "{a} {b}");
    }
}
