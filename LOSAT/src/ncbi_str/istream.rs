//! `>>` of a number from a C++ input stream (`std::istream`) in the C locale with the default
//! flags (decimal, white space skipped), by the rules of libstdc++, the C++ library of NCBI's
//! Linux builds (the C++ standard's `num_get` stages 1 to 3, the field converted by `strtoll`,
//! `strtoull` or glibc's `strtod`). Its readers: the `.aux` file of a profile database
//! (`seqdb::rps`, which reads libstdc++'s value on every platform) and the counts and percentages
//! of a windowmasker counts file (`utils::winmask`, which refuses a percentage that libc++, the
//! C++ library of NCBI's macOS builds, reads otherwise: [`Double::libcxx_differs`]).
//!
//! Each function reads one field of `text` at `*at`, which moves past the bytes that the read
//! takes, and returns `None` when the text ends at white space (nothing is stored, and the stream
//! has failed); else the value stored and whether the stream has failed. A stream that has failed,
//! or that has reached the end of the text, stores nothing more: its caller reads no further.
//!
//! * Each read first skips white space (`is_space`: the space, `\t`, `\n`, `\v`, `\f`, `\r`).
//! * A field is the longest prefix of the bytes that has the form of its kind, and the rest stays
//!   for the next read: `7.5` read as an integer is 7, and the next read starts at `.5`; `0x10`
//!   is 0 and leaves `x10`.

use super::is_space;

/// Skips the white space before a read at `*at`: false when the text ends there.
pub(crate) fn skip_space(text: &[u8], at: &mut usize) -> bool {
    while text.get(*at).copied().is_some_and(is_space) {
        *at += 1;
    }
    *at < text.len()
}

/// Stage 2 of an integer at `*at` (after the white space): an optional `+` or `-`, then decimal
/// digits; stops at any other byte. Whether the field has a `-`, and the magnitude of its digits
/// (`None` without a digit), which stays above `u32::MAX` once it passes it (both integer kinds
/// then fail alike).
fn integer_field(text: &[u8], at: &mut usize) -> (bool, Option<u64>) {
    let negative = text.get(*at) == Some(&b'-');
    if matches!(text.get(*at), Some(b'+' | b'-')) {
        *at += 1;
    }
    let mut magnitude = None;
    while let Some(&digit @ b'0'..=b'9') = text.get(*at) {
        let value = magnitude.unwrap_or(0u64) * 10 + u64::from(digit - b'0');
        magnitude = Some(value.min(u64::from(u32::MAX) + 1));
        *at += 1;
    }
    (negative, magnitude)
}

/// `>>` of an `int`. A field without a digit (a sign alone, `.5`, `inf`) stores 0 and fails the
/// stream; a value outside `i32` stores the nearer bound and fails it (`-2147483648` is read,
/// `-2147483649` is `i32::MIN` and fails). libc++ reads a decimal `int` field alike.
pub(crate) fn extract_int(text: &[u8], at: &mut usize) -> Option<(i32, bool)> {
    if !skip_space(text, at) {
        return None;
    }
    let (negative, magnitude) = integer_field(text, at);
    let Some(magnitude) = magnitude else {
        return Some((0, true));
    };
    // The magnitude is at most `u32::MAX + 1`, so its negation fits an `i64`.
    let value = if negative {
        -(magnitude as i64)
    } else {
        magnitude as i64
    };
    Some(match i32::try_from(value) {
        Ok(value) => (value, false),
        Err(_) if negative => (i32::MIN, true),
        Err(_) => (i32::MAX, true),
    })
}

/// `>>` of an `unsigned int`, as the table `tests/fixtures/winmask_uints/oascii_hash_line.tsv`
/// observed it (NCBI 2.17.0's C++ library, 3,038 lines, 4 fields each). A field without a digit
/// stores 0 and fails the stream. The digits give a magnitude: one above `u32::MAX` stores
/// `u32::MAX` and fails the stream, whatever the sign (`-4294967296`, and
/// `-18446744073709551615`, where `strtoull` alone would wrap in 64 bits, fail alike); one that
/// fits is stored as it is, or negated in 32 bits when the field has a `-` (`-1` is `u32::MAX`,
/// `-4294967295` is 1, `-0` is 0), and the stream has not failed.
pub(crate) fn extract_uint(text: &[u8], at: &mut usize) -> Option<(u32, bool)> {
    if !skip_space(text, at) {
        return None;
    }
    let (negative, magnitude) = integer_field(text, at);
    Some(match magnitude.map(u32::try_from) {
        None => (0, true),
        Some(Err(_)) => (u32::MAX, true),
        Some(Ok(magnitude)) if negative => (magnitude.wrapping_neg(), false),
        Some(Ok(magnitude)) => (magnitude, false),
    })
}

/// What one `>>` of a `double` ([`extract_double`]) stored.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Double {
    /// The value that libstdc++ stores.
    pub(crate) value: f64,
    /// Whether libstdc++'s stream has failed.
    pub(crate) failed: bool,
    /// Whether libc++ (NCBI's macOS builds) reads the field otherwise: a field whose letters after
    /// the sign start `inf` or `nan` (libc++ reads them as such); a number followed at once by a
    /// letter that libc++ takes into its field (`a` to `f`, `i`, `n`, `p`, `x`, either case:
    /// `0x10`, `5x`, `1e5e`; the field then does not convert whole and gives 0 there); and a
    /// number whose value is not a normal double or an exact zero (the libraries flag overflow
    /// and underflow differently). Where both fail with 0 (no digit, an exponent mark without
    /// digits), libc++ does not read otherwise.
    pub(crate) libcxx_differs: bool,
}

/// `>>` of a `double`. The field is an optional sign, digits with at most one `.` among them, then,
/// after one of the digits, an `e` or `E` with an optional sign and digits (no `.` after it). Its
/// text is converted whole (correctly rounded, as glibc's `strtod` converts it). A field that is
/// not a whole number (`1e`, `1e+`, `.`, `-`, or none at all: `inf`, `nan`, `x`) stores 0 and fails
/// the stream; a number beyond the range of `f64` stores `f64::MAX` with its sign and fails the
/// stream; one below it is 0 or the subnormal number, and the stream goes on.
pub(crate) fn extract_double(text: &[u8], at: &mut usize) -> Option<Double> {
    if !skip_space(text, at) {
        return None;
    }
    let begin = *at;
    if matches!(text.get(*at), Some(b'+' | b'-')) {
        *at += 1;
    }
    let named = text
        .get(*at..*at + 3)
        .is_some_and(|word| word.eq_ignore_ascii_case(b"inf") || word.eq_ignore_ascii_case(b"nan"));
    // Whether the digits before the exponent are all zeros, and whether the field has an
    // exponent mark.
    let (mut digit, mut zero, mut point, mut exponent) = (false, true, false, false);
    loop {
        match text.get(*at) {
            Some(&byte @ b'0'..=b'9') => {
                if !exponent {
                    zero &= byte == b'0';
                }
                digit = true;
            }
            Some(b'.') if !point && !exponent => point = true,
            Some(b'e' | b'E') if digit && !exponent => {
                exponent = true;
                if matches!(text.get(*at + 1), Some(b'+' | b'-')) {
                    *at += 1;
                }
            }
            _ => break,
        }
        *at += 1;
    }
    // The bytes taken are ASCII: digits, signs, `.`, `e` and `E`.
    let number = std::str::from_utf8(&text[begin..*at])
        .ok()
        .and_then(|number| number.parse::<f64>().ok());
    Some(match number {
        None => Double {
            value: 0.0,
            failed: true,
            libcxx_differs: named,
        },
        Some(value) if value.is_infinite() => Double {
            value: f64::MAX.copysign(value),
            failed: true,
            libcxx_differs: true,
        },
        Some(value) => Double {
            value,
            failed: false,
            libcxx_differs: text
                .get(*at)
                .is_some_and(|byte| b"abcdefinpxABCDEFINPX".contains(byte))
                || !(value.is_normal() || (value == 0.0 && zero)),
        },
    })
}

#[cfg(test)]
#[path = "istream_tests.rs"]
mod tests;
