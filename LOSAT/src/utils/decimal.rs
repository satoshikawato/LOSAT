//! The decimal digits of an integer appended to bytes, without `core::fmt`.

/// Appends `value` in decimal: its digits, after `-` where it is negative (the `%d` format of
/// `sprintf`, `NStr::NumericToString`, `operator<<`; `Display` writes the same bytes). The one
/// form of the Seq-id labels' numbers (`seqid::label`), `losat blastdbcmd`'s `%` fields and the
/// ISAM keys of makeblastdb (`writedb::isam`): `write!` into a `Vec` took about 450 instructions
/// a number through `core::fmt` and the `io::Write` adapter (line DT, DT1-14).
pub(crate) fn push_decimal(out: &mut Vec<u8>, value: i64) {
    let mut digits = [0u8; 21];
    out.extend_from_slice(decimal_digits(value.unsigned_abs(), value < 0, &mut digits));
}

/// The bytes of `push_decimal` held on the stack: the decimal digits of `magnitude`, after `-`
/// where `negative`, at the end of `digits` (an unsigned integer up to `u64::MAX` too: the numbers
/// of `report::ostream::insert_each`, which `core::fmt` had formatted at about 100 instructions
/// a number, remaining-gaps T8g). A LOSAT helper with no NCBI counterpart: it formats the bytes
/// that NCBI's `operator<<` of an integer inserts (`num_put`, no grouping, no padding).
#[inline]
pub(crate) fn decimal_digits(magnitude: u64, negative: bool, digits: &mut [u8; 21]) -> &[u8] {
    let mut n = magnitude;
    let mut at = digits.len();
    for slot in digits[1..].iter_mut().rev() {
        at -= 1;
        *slot = b'0' + (n % 10) as u8;
        n /= 10;
        if n == 0 {
            break;
        }
    }
    if negative {
        at -= 1;
        digits[at] = b'-';
    }
    &digits[at..]
}

#[cfg(test)]
#[path = "decimal_tests.rs"]
mod tests;
