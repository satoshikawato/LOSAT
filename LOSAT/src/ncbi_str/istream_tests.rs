use super::*;

/// Each read of `text` from its start by `extract`, as a stream reads until it fails or ends:
/// the values stored, the failed flag of each, and where the last read left the text.
fn reads<T>(
    text: &[u8],
    extract: impl Fn(&[u8], &mut usize) -> Option<(T, bool)>,
) -> (Vec<(T, bool)>, usize) {
    let (mut values, mut at) = (Vec::new(), 0);
    while let Some((value, failed)) = extract(text, &mut at) {
        values.push((value, failed));
        if failed || at == text.len() {
            break;
        }
    }
    (values, at)
}

#[test]
fn an_int_is_the_longest_prefix_of_a_sign_and_digits() {
    assert_eq!(
        reads(b" 7.5", extract_int),
        (vec![(7, false), (0, true)], 2)
    );
    assert_eq!(
        reads(b"\t-12 +3\n", extract_int),
        (vec![(-12, false), (3, false)], 8)
    );
    assert_eq!(
        reads(b"0x10", extract_int),
        (vec![(0, false), (0, true)], 1)
    );
    assert_eq!(reads(b"- 1", extract_int), (vec![(0, true)], 1));
    assert_eq!(reads(b"inf", extract_int), (vec![(0, true)], 0));
    assert_eq!(reads(b" \x0b\x0c\r", extract_int), (vec![], 4));
    assert_eq!(reads(b"", extract_int), (vec![], 0));
}

#[test]
fn an_int_outside_i32_stores_the_nearer_bound_and_fails() {
    for (text, value, failed) in [
        (&b"2147483647"[..], i32::MAX, false),
        (b"-2147483648", i32::MIN, false),
        (b"2147483648", i32::MAX, true),
        (b"-2147483649", i32::MIN, true),
        (b"99999999999999999999999", i32::MAX, true),
        (b"-99999999999999999999999", i32::MIN, true),
        (b"-0", 0, false),
    ] {
        assert_eq!(extract_int(text, &mut 0), Some((value, failed)), "{text:?}");
    }
}

#[test]
fn an_unsigned_int_is_negated_in_32_bits_and_fails_above_u32_max() {
    for (text, value, failed) in [
        (&b"4294967295"[..], u32::MAX, false),
        (b"-1", u32::MAX, false),
        (b"-4294967295", 1, false),
        (b"-0", 0, false),
        (b"4294967296", u32::MAX, true),
        (b"-4294967296", u32::MAX, true),
        (b"-18446744073709551615", u32::MAX, true),
        (b"+", 0, true),
    ] {
        assert_eq!(
            extract_uint(text, &mut 0),
            Some((value, failed)),
            "{text:?}"
        );
    }
    assert_eq!(
        reads(b"12 1.5", extract_uint),
        (vec![(12, false), (1, false), (0, true)], 4)
    );
}

/// One `>>` of a `double` of `text`: the value's bits, the failed flag, whether libc++ reads the
/// field otherwise, and where the read left the text.
fn double(text: &[u8]) -> (u64, bool, bool, usize) {
    let mut at = 0;
    let read = extract_double(text, &mut at).unwrap();
    (read.value.to_bits(), read.failed, read.libcxx_differs, at)
}

#[test]
fn a_double_is_the_longest_prefix_of_its_form() {
    let bits = |value: f64| value.to_bits();
    assert_eq!(
        double(b" 4.163980e-02x"),
        (bits(4.16398e-2), false, true, 13)
    );
    assert_eq!(double(b"190.5"), (bits(190.5), false, false, 5));
    assert_eq!(double(b"-.5e+1 2"), (bits(-5.0), false, false, 6));
    assert_eq!(double(b"5.e3"), (bits(5e3), false, false, 4));
    assert_eq!(double(b"1.2.3"), (bits(1.2), false, false, 3));
    assert_eq!(double(b"0x10"), (bits(0.0), false, true, 1));
    assert_eq!(double(b"7,5"), (bits(7.0), false, false, 1));
    assert_eq!(double(b"-0"), (bits(-0.0), false, false, 2));
    // No whole number: 0, and the stream fails; libc++ fails alike unless the letters name an
    // infinity or a NaN.
    assert_eq!(double(b"1e"), (bits(0.0), true, false, 2));
    assert_eq!(double(b"1e+x"), (bits(0.0), true, false, 3));
    assert_eq!(double(b".e5"), (bits(0.0), true, false, 1));
    assert_eq!(double(b"-x"), (bits(0.0), true, false, 1));
    assert_eq!(double(b"+inf"), (bits(0.0), true, true, 1));
    assert_eq!(double(b"NaN"), (bits(0.0), true, true, 0));
    assert_eq!(extract_double(b" \n", &mut 0), None);
}

#[test]
fn a_double_beyond_the_range_stores_the_largest_and_fails_and_one_below_goes_on() {
    let bits = |value: f64| value.to_bits();
    assert_eq!(double(b"1e400"), (bits(f64::MAX), true, true, 5));
    assert_eq!(double(b"-1e400"), (bits(-f64::MAX), true, true, 6));
    assert_eq!(double(b"1.6e308"), (bits(1.6e308), false, false, 7));
    assert_eq!(double(b"4e-320"), (bits(4e-320), false, true, 6));
    assert_eq!(double(b"1e-400"), (bits(0.0), false, true, 6));
    assert_eq!(double(b"0e-400"), (bits(0.0), false, false, 6));
}
