//! The decimal digits of an integer appended to bytes, without `core::fmt`.

/// Appends `value` in decimal: its digits, after `-` where it is negative (the `%d` format of
/// `sprintf`, `NStr::NumericToString`, `operator<<`; `Display` writes the same bytes). The one
/// form of the Seq-id labels' numbers (`seqid::label`), `losat blastdbcmd`'s `%` fields and the
/// ISAM keys of makeblastdb (`writedb::isam`): `write!` into a `Vec` took about 450 instructions
/// a number through `core::fmt` and the `io::Write` adapter (line DT, DT1-14).
pub(crate) fn push_decimal(out: &mut Vec<u8>, value: i64) {
    push_decimal_right(out, value, 0);
}

/// Appends `value` right-aligned in a field of `width` bytes, spaces before its digits and sign
/// (`{:>width$}`; the `operator<<` of an integer in a field of `width` set by `setw`, one `sputn`
/// of NCBI's with the padding inside): `push_decimal` where `width` is 0 or the digits fill it. The one form of
/// the ASCII PSSM's numbers (`psiblast::pssm::write_ascii_pssm`), where `format!` cost a heap
/// string a number (line WQA, D48 P4).
#[inline]
pub(crate) fn push_decimal_right(out: &mut Vec<u8>, value: i64, width: usize) {
    let mut digits = [0u8; 21];
    let mut n = value.unsigned_abs();
    let mut at = digits.len();
    loop {
        at -= 1;
        digits[at] = b'0' + (n % 10) as u8;
        n /= 10;
        if n == 0 {
            break;
        }
    }
    if value < 0 {
        at -= 1;
        digits[at] = b'-';
    }
    let pad = width.saturating_sub(digits.len() - at);
    out.resize(out.len() + pad, b' ');
    out.extend_from_slice(&digits[at..]);
}

#[cfg(test)]
#[path = "decimal_tests.rs"]
mod tests;
