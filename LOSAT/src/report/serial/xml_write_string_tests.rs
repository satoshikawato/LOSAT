//! `XmlEncoder::write_string` copies a run of plain bytes at once (`plain_xml_prefix`). These
//! tests keep the loop that it replaced, one byte at a time, and compare the two on every
//! byte value at every position of short strings and on strings of plain runs and each kind
//! of other byte, in the four modes (`OBJECT`, `REPLACE`): the written bytes and every state
//! that the encoder holds afterwards.

use super::*;

/// `write_string` as it was before the runs: the loop over the bytes (the body that the
/// per-byte `match` of `write_string` still has).
fn reference_write_string<const OBJECT: bool, const REPLACE: bool>(
    encoder: &mut XmlEncoder<'_, OBJECT>,
    value: &[u8],
) {
    if OBJECT && encoder.pending_elem {
        encoder.open_element();
    }
    let mut bytes = value.iter();
    while let Some(&byte) = bytes.next() {
        match byte {
            b'&' => encoder.out.extend_from_slice(b"&amp;"),
            b'<' => encoder.out.extend_from_slice(b"&lt;"),
            b'>' => encoder.out.extend_from_slice(b"&gt;"),
            b'\'' => encoder.out.extend_from_slice(b"&apos;"),
            b'"' => encoder.out.extend_from_slice(b"&quot;"),
            0 => return,
            0x09 | 0x0a | 0x0d => {
                encoder.out.extend_from_slice(b"&#x");
                encoder
                    .out
                    .push(b"0123456789abcdef"[usize::from(byte & 0xf)]);
                encoder.out.push(b';');
            }
            0x01..=0x1f if REPLACE || !OBJECT => {
                encoder.replace(byte);
                encoder.out.push(b'#');
            }
            0x01..=0x1f => encoder.fail(SerialError::NonVisibleChar(byte)),
            0x80..=0xff if OBJECT => encoder.out.push(byte),
            0x80..=0xff => {
                let rest = bytes.as_slice();
                reference_encoded_tail(encoder, &value[value.len() - rest.len() - 1..]);
                return;
            }
            _ => encoder.out.push(byte),
        }
    }
}

/// `encoded_tail` with the loop above in place of `write_string`.
fn reference_encoded_tail<const OBJECT: bool>(
    encoder: &mut XmlEncoder<'_, OBJECT>,
    mut src: &[u8],
) {
    loop {
        match decode_to_ascii(src) {
            Ok((character, used)) => {
                reference_write_string::<OBJECT, true>(encoder, &[character]);
                src = &src[used..];
            }
            Err(error) => {
                encoder.throw(error);
                return;
            }
        }
        let ascii = src
            .iter()
            .position(|&byte| byte >= 0x80 || byte == 0)
            .unwrap_or(src.len());
        reference_write_string::<OBJECT, true>(encoder, &src[..ascii]);
        match src.get(ascii) {
            Some(&byte) if byte >= 0x80 => src = &src[ascii..],
            _ => return,
        }
    }
}

/// Everything that `write_string` can touch, as a value to compare.
#[derive(Debug, PartialEq)]
struct State {
    out: Vec<u8>,
    posts: Vec<XmlPost>,
    replaced: Vec<Replaced>,
    error: Option<SerialError>,
    thrown: Option<Box<XmlThrow>>,
    lines: (usize, u64),
    tags: (usize, bool, bool, bool, bool),
    open: (Vec<u8>, Vec<u8>, Vec<usize>),
    pending_elem: bool,
}

impl State {
    fn of<const OBJECT: bool>(encoder: &XmlEncoder<'_, OBJECT>) -> Self {
        Self {
            out: encoder.out.clone(),
            posts: encoder.posts.clone(),
            replaced: encoder.replaced.clone(),
            error: encoder.error,
            thrown: encoder.thrown.clone(),
            lines: (encoder.lines_to, encoder.lines),
            tags: (
                encoder.indent,
                encoder.end_tag,
                encoder.skip_indent,
                encoder.open_e,
                encoder.self_closed,
            ),
            open: (
                encoder.opened.clone(),
                encoder.names.clone(),
                encoder.marks.clone(),
            ),
            pending_elem: encoder.pending_elem,
        }
    }
}

/// An encoder inside `<S><S_m>` (the object mode: with `pending`, inside a list whose element
/// has not come yet, where the string opens `<S_m_E>`), after some text with ends of line so
/// that the line of a post is not the first.
fn start<const OBJECT: bool>(out: &mut Vec<u8>, pending: bool) -> XmlEncoder<'_, OBJECT> {
    let mut encoder = if OBJECT {
        XmlEncoder::new(out, Piece::NcbiObject, "NCBI-Blast4")
    } else {
        XmlEncoder::new(out, Piece::Fragment, "")
    };
    encoder.begin_sequence("S");
    encoder.member("m", 0);
    if OBJECT && pending {
        encoder.begin_list(false);
        encoder.element();
    }
    encoder
}

/// `value` written by the new and the reference `write_string` in one mode: the same state.
fn same<const OBJECT: bool, const REPLACE: bool>(value: &[u8], pending: bool) {
    let (mut new_out, mut old_out) = (Vec::new(), Vec::new());
    let mut new = start::<OBJECT>(&mut new_out, pending);
    let mut old = start::<OBJECT>(&mut old_out, pending);
    new.write_string::<REPLACE>(b"top\nline\n");
    reference_write_string::<OBJECT, REPLACE>(&mut old, b"top\nline\n");
    new.write_string::<REPLACE>(value);
    reference_write_string::<OBJECT, REPLACE>(&mut old, value);
    assert_eq!(
        State::of(&new),
        State::of(&old),
        "OBJECT={OBJECT} REPLACE={REPLACE} pending={pending} value={value:02x?}"
    );
}

/// `value` in every mode.
fn same_in_every_mode(value: &[u8]) {
    same::<false, false>(value, false);
    same::<false, true>(value, false);
    for pending in [false, true] {
        same::<true, false>(value, pending);
        same::<true, true>(value, pending);
    }
}

/// Every byte value at every position of a string of plain bytes of each length from 1 to 20
/// (the 8-byte steps of the run and its end by byte), followed by none or one of the tails:
/// a plain run, an escaped character, a control character, a UTF-8 character, a NUL.
#[test]
fn every_byte_at_every_position_is_written_as_the_loop_writes_it() {
    const TAILS: [&[u8]; 6] = [
        b"",
        b"ACGT-| 0123456789~",
        b"&<>'\"x",
        b"\x01\n\t\r\x1f",
        b"\xc3\xa9z\xc0\x80y",
        b"\0tail",
    ];
    for length in 1..=20usize {
        for position in 0..length {
            for byte in 0..=u8::MAX {
                for tail in TAILS {
                    let mut value = vec![b'A'; length];
                    value[position] = byte;
                    value.extend_from_slice(tail);
                    same_in_every_mode(&value);
                }
            }
        }
    }
}

/// 0x7f is written as it is, as NCBI's `WriteEscapedChar` does (its only test is `c < 0x20`).
#[test]
fn the_byte_0x7f_is_plain() {
    let mut out = Vec::new();
    let mut encoder = start::<false>(&mut out, false);
    encoder.write_string::<false>(b"12345678\x7f1234567\x7f");
    assert!(encoder.take_posts().is_empty());
    assert!(out.ends_with(b"12345678\x7f1234567\x7f"));
}

/// Strings of plain runs of 0 to 40 bytes and bytes of each other class, from a fixed seed.
#[test]
fn random_strings_are_written_as_the_loop_writes_them() {
    const OTHERS: [&[u8]; 17] = [
        b"&",
        b"<",
        b">",
        b"'",
        b"\"",
        b"\0",
        b"\t",
        b"\n",
        b"\r",
        b"\x01",
        b"\x1f",
        b"\x7f",
        b"\x80",
        b"\xff",
        b"\xc3\xa9",
        b"\xc0\x80",
        b"\xe2\x82\xac",
    ];
    let mut state = 0x9e37_79b9_7f4a_7c15_u64;
    let mut next = move |bound: u64| {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        (state >> 11) % bound
    };
    for _ in 0..20_000 {
        let mut value = Vec::new();
        for _ in 0..=next(6) {
            for _ in 0..next(41) {
                value.push(0x20 + next(0x60) as u8);
            }
            value.extend_from_slice(OTHERS[next(OTHERS.len() as u64) as usize]);
        }
        for _ in 0..next(41) {
            value.push(0x20 + next(0x60) as u8);
        }
        same_in_every_mode(&value);
    }
}
