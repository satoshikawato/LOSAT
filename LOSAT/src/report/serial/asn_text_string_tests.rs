//! The strings and the ends of line of the ASN.1 text stream against a model that takes NCBI's
//! steps byte by byte (NCBI reference (598d8ae6): c++/src/serial/objostrasn.cpp:413-467,
//! :546-561, c++/src/util/strbuffer.cpp:1084-1139, c++/include/util/strbuffer.inl:356-393):
//! `WriteString`'s loop tests the wrap (`PutEolAtWordEnd` past column 78) before each byte that
//! it writes, a `"` is doubled, a byte outside 0x20..0x7E is an error, `#` and a record of the
//! byte at its line, or (a UTF8String) the byte as it is, NUL left out; `PutEol` writes the
//! indentation after its end of line. The encoder puts runs of bytes and copies its ends of line
//! in blocks of fixed length; every byte must come out where NCBI's steps put it.

use super::asn_text::AsnTextEncoder;
use super::encoder::{Encoder, Replaced, SerialError, StreamPosition};

/// The mode of the string: `visible_str` (an error at a byte NCBI replaces), `visible_str_replacing`
/// (`#` and its record) or `utf8_str` (the byte as it is).
#[derive(Clone, Copy, Debug, PartialEq)]
enum Mode {
    Check,
    Replace,
    Allow,
}

/// The model's stream: the bytes, the line length, NCBI's line count and the records.
struct Model {
    out: Vec<u8>,
    line_length: usize,
    eols: u64,
    replaced: Vec<Replaced>,
    error: Option<SerialError>,
}

impl Model {
    fn put(&mut self, bytes: &[u8]) {
        self.out.extend_from_slice(bytes);
        self.line_length += bytes.len();
    }

    /// `PutEolAtWordEnd` with the limit 78, on a buffer that holds the whole document.
    fn put_eol_at_word_end(&mut self) {
        const LIMIT: usize = 78;
        let mut line_pos = self.line_length;
        let mut pos = self.out.len();
        let mut good_place = false;
        while pos > 0 && line_pos > 0 {
            pos -= 1;
            line_pos -= 1;
            let byte = self.out[pos];
            if line_pos <= LIMIT && (byte.is_ascii_whitespace() || byte == b'\x0b' || byte == b'\'')
            {
                good_place = true;
                break;
            } else if byte == b'\n' || byte == b'"' {
                break;
            }
        }
        if pos > 0 && self.out[pos - 1] == b'\n' {
            good_place = false;
        }
        if !good_place {
            if line_pos < LIMIT {
                pos += LIMIT - line_pos;
            }
            while pos > 0 && self.out[pos - 1] == b'"' {
                pos -= 1;
            }
            if pos == 0 {
                while pos < self.out.len() && self.out[pos] == b'"' {
                    pos += 1;
                }
            }
        }
        let count = self.out.len() - pos;
        self.out.insert(pos, b'\n');
        self.eols += 1;
        self.line_length = count;
    }

    /// `WriteString`'s loop, one byte at a time.
    fn string(&mut self, mode: Mode, value: &[u8]) {
        self.put(b"\"");
        for &byte in value {
            let visible = (0x20..=0x7e).contains(&byte);
            let byte = match mode {
                Mode::Allow if byte == 0 => continue,
                Mode::Allow => byte,
                _ if visible => byte,
                Mode::Replace => {
                    self.replaced.push(Replaced {
                        byte,
                        position: StreamPosition::Line(1 + self.eols),
                        with_string: true,
                        at: self.out.len(),
                    });
                    b'#'
                }
                Mode::Check => {
                    self.error.get_or_insert(SerialError::NonVisibleChar(byte));
                    continue;
                }
            };
            if self.line_length > 78 {
                self.put_eol_at_word_end();
            }
            self.put(&[byte]);
            if byte == b'"' {
                self.put(b"\"");
            }
        }
        self.put(b"\"");
    }
}

/// The encoder's bytes, records and error for `value` after a line of `start_column` bytes (an
/// enumerated name is written as it is), with the model's.
fn both(mode: Mode, start_column: usize, value: &[u8]) {
    let name = "x".repeat(start_column);
    let mut buf = Vec::new();
    let mut enc = AsnTextEncoder::new(&mut buf);
    enc.enumerated(&name, 0);
    match mode {
        Mode::Check => enc.visible_str(value),
        Mode::Replace => enc.visible_str_replacing(value),
        Mode::Allow => enc.utf8_str(value),
    }
    let (eols, error, replaced) = (enc.eols(), enc.error(), enc.take_replaced());
    let mut model = Model {
        out: name.clone().into_bytes(),
        line_length: start_column,
        eols: 0,
        replaced: Vec::new(),
        error: None,
    };
    model.string(mode, value);
    let at = |what: &str| format!("{what}: {mode:?} column {start_column} value {value:?}");
    assert_eq!(buf, model.out, "{}", at("bytes"));
    assert_eq!(eols, Some(model.eols), "{}", at("eols"));
    assert_eq!(error, model.error, "{}", at("error"));
    assert_eq!(replaced, model.replaced, "{}", at("replaced"));
}

/// Strings with each kind of byte at each place of a line: words, quotes (doubled, and in runs
/// that the wrap may not split), `'`, bytes the stream replaces, NUL, ends of line, tabs.
fn strings() -> Vec<Vec<u8>> {
    let mut strings: Vec<Vec<u8>> = vec![
        b"".to_vec(),
        b"a".to_vec(),
        b"\"".to_vec(),
        b"score".to_vec(),
        b"hsp_percent_coverage".to_vec(),
        "x".repeat(200).into_bytes(),
        "\"".repeat(90).into_bytes(),
        b"lcl|Query_1 a long defline with \"quotes\" and it's words, \xe9 a byte past ASCII, \
          and lower case letters that go on past the wrap of the line more than once: \
          the end of it"
            .to_vec(),
        (0u8..=255).collect(),
    ];
    // Each byte at or next to a bound of the rules at each place of two 8-byte words, which
    // `put_plain_run` tests at once (`all_plain`).
    for byte in [
        0x00, 0x01, b'\t', b'\n', 0x1f, b' ', b'!', b'"', b'#', b'\'', 0x7e, 0x7f, 0x80, 0x8a,
        0xa0, 0xa2, 0xff,
    ] {
        for place in 0..16 {
            let mut bytes = b"x".repeat(24);
            bytes[place] = byte;
            strings.push(bytes);
        }
    }
    // Deterministic pseudo-random strings over an alphabet weighted to the bytes with rules.
    let alphabet = b"aaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaa      \"\"''\t\n\0\x01\x7f\xe9\xff";
    let mut state = 0x2545_f491_4f6c_dd1du64;
    for length in [
        1usize, 2, 5, 17, 40, 77, 78, 79, 80, 81, 120, 157, 158, 159, 300,
    ] {
        for _ in 0..12 {
            let bytes = (0..length)
                .map(|_| {
                    state ^= state << 13;
                    state ^= state >> 7;
                    state ^= state << 17;
                    alphabet[(state % alphabet.len() as u64) as usize]
                })
                .collect();
            strings.push(bytes);
        }
    }
    strings
}

#[test]
fn strings_are_written_byte_for_byte_as_ncbis_loop_at_every_start_column() {
    for value in strings() {
        for start_column in 0..=100 {
            for mode in [Mode::Check, Mode::Replace, Mode::Allow] {
                both(mode, start_column, &value);
            }
        }
    }
}

/// `PutEol` writes the indentation of the level after its end of line, at every depth (past the
/// spaces that the encoder copies in one block, too): `,` before each element but the first, `}`
/// after the end of line of the level above.
#[test]
fn ends_of_line_carry_the_indentation_of_every_depth() {
    const DEPTH: usize = 45;
    let mut buf = Vec::new();
    let mut enc = AsnTextEncoder::new(&mut buf);
    enc.begin_document("D");
    for _ in 0..DEPTH {
        enc.begin_list(false);
        enc.element();
        enc.int(1);
        enc.element();
    }
    enc.int(2);
    for _ in 0..DEPTH {
        enc.end_list();
    }
    enc.end_document();
    let eols = enc.eols();
    let mut model = b"D ::= ".to_vec();
    for level in 1..=DEPTH {
        model.push(b'{');
        model.push(b'\n');
        model.extend(std::iter::repeat_n(b' ', 2 * level));
        model.extend_from_slice(b"1,\n");
        model.extend(std::iter::repeat_n(b' ', 2 * level));
    }
    model.push(b'2');
    for level in (0..DEPTH).rev() {
        model.push(b'\n');
        model.extend(std::iter::repeat_n(b' ', 2 * level));
        model.push(b'}');
    }
    model.push(b'\n');
    assert_eq!(
        String::from_utf8(buf).unwrap(),
        String::from_utf8(model).unwrap()
    );
    assert_eq!(eols, Some(3 * DEPTH as u64));
}
