//! The ASN.1 binary encoder (outfmt 9) primitives against the bytes that NCBI BLAST+ 2.17.0
//! writes (outfmt-20261019 S/DESIGN_OF3.md 4.3): the values below are taken from its samples
//! (`tests/fixtures/seqalign/*_fmt9.out`) or follow `objostrasnb.cpp` for a value the samples
//! do not hold (an integer of three or four bytes, a string of 128 bytes or more).

use super::asn_ber::AsnBinaryEncoder;
use super::encoder::{Encoder, ReplacedChar, SerialError, StreamPosition, Traced};

/// The bytes that `write` makes the encoder append.
fn bytes(write: impl FnOnce(&mut AsnBinaryEncoder<'_>)) -> Vec<u8> {
    let mut buf = Vec::new();
    let mut enc = AsnBinaryEncoder::new(&mut buf);
    write(&mut enc);
    assert_eq!(enc.error(), None);
    buf
}

/// `WriteNumberValue`: the shortest of one to four two's-complement bytes (230 does not fit
/// the signed byte, so `02 02 00 e6`; the score 329 is `02 02 01 49`).
#[test]
fn integers_use_the_shortest_signed_form() {
    for (value, expected) in [
        (0, &[0x02, 0x01, 0x00][..]),
        (1, &[0x02, 0x01, 0x01]),
        (127, &[0x02, 0x01, 0x7f]),
        (128, &[0x02, 0x02, 0x00, 0x80]),
        (230, &[0x02, 0x02, 0x00, 0xe6]),
        (329, &[0x02, 0x02, 0x01, 0x49]),
        (-1, &[0x02, 0x01, 0xff]),
        (-128, &[0x02, 0x01, 0x80]),
        (-129, &[0x02, 0x02, 0xff, 0x7f]),
        (32767, &[0x02, 0x02, 0x7f, 0xff]),
        (32768, &[0x02, 0x03, 0x00, 0x80, 0x00]),
        (-32769, &[0x02, 0x03, 0xff, 0x7f, 0xff]),
        (0x7f_ffff, &[0x02, 0x03, 0x7f, 0xff, 0xff]),
        (0x80_0000, &[0x02, 0x04, 0x00, 0x80, 0x00, 0x00]),
        (-0x80_0000, &[0x02, 0x03, 0x80, 0x00, 0x00]),
        (-0x80_0001, &[0x02, 0x04, 0xff, 0x7f, 0xff, 0xff]),
        (i32::MAX, &[0x02, 0x04, 0x7f, 0xff, 0xff, 0xff]),
        (i32::MIN, &[0x02, 0x04, 0x80, 0x00, 0x00, 0x00]),
    ] {
        assert_eq!(bytes(|enc| enc.int(value)), expected, "{value}");
    }
}

/// `WriteEnum`: tag 0x0a and the same number form (`diags` = 2, `partial` = 3, `minus` = 2).
#[test]
fn enumerated_values_use_tag_0a() {
    assert_eq!(
        bytes(|enc| enc.enumerated("partial", 3)),
        [0x0a, 0x01, 0x03]
    );
    assert_eq!(
        bytes(|enc| enc.enumerated("unknown", 0)),
        [0x0a, 0x01, 0x00]
    );
    assert_eq!(
        bytes(|enc| enc.enumerated("other", 255)),
        [0x0a, 0x02, 0x00, 0xff]
    );
}

/// `WriteBool`: `01 01 01` and `01 01 00`.
#[test]
fn booleans_are_one_byte() {
    assert_eq!(bytes(|enc| enc.boolean(true)), [0x01, 0x01, 0x01]);
    assert_eq!(bytes(|enc| enc.boolean(false)), [0x01, 0x01, 0x00]);
}

/// `WriteString` of a VisibleString: the short length up to 127 bytes, the long form from 128
/// (`0x80 + count`, then the count bytes big-endian).
#[test]
fn visible_strings_have_short_and_long_lengths() {
    assert_eq!(
        bytes(|enc| enc.visible_str(b"score")),
        [&[0x1a, 0x05][..], b"score"].concat()
    );
    assert_eq!(bytes(|enc| enc.visible_str(b"")), [0x1a, 0x00]);
    let string = vec![b'x'; 127];
    assert_eq!(
        bytes(|enc| enc.visible_str(&string)),
        [&[0x1a, 0x7f][..], &string].concat()
    );
    let string = vec![b'y'; 128];
    assert_eq!(
        bytes(|enc| enc.visible_str(&string)),
        [&[0x1a, 0x81, 0x80][..], &string].concat()
    );
    let string = vec![b'z'; 256];
    assert_eq!(
        bytes(|enc| enc.visible_str(&string)),
        [&[0x1a, 0x82, 0x01, 0x00][..], &string].concat()
    );
    let string = vec![b'z'; 70_000];
    assert_eq!(
        bytes(|enc| enc.visible_str(&string)),
        [&[0x1a, 0x83, 0x01, 0x11, 0x70][..], &string].concat()
    );
    // Above 0xffffff NCBI drops the leading zero bytes of the bytes of a `size_t`
    // (`WriteLongLength`): four bytes here.
    let string = vec![b'w'; 0x100_0000];
    let written = bytes(|enc| enc.visible_str(&string));
    assert_eq!(written[..6], [0x1a, 0x84, 0x01, 0, 0, 0]);
    assert_eq!(written.len(), 6 + string.len());
}

/// `WriteLongLength`: the fewest bytes that hold the length, at each boundary of 1 to 5 bytes
/// (NCBI BLAST+ 2.17.0 writes `84 01 00 00 25` for a 0x1000025-letter query's seq-data in a
/// binary archive, probe K/kb/i8 of line RG).
#[test]
fn long_lengths_take_the_fewest_bytes() {
    use crate::report::serial::asn_ber::write_length;
    let of = |length: usize| {
        let mut out = Vec::new();
        write_length(&mut out, length);
        out
    };
    assert_eq!(of(0x7f), [0x7f]);
    assert_eq!(of(0x80), [0x81, 0x80]);
    assert_eq!(of(0xff), [0x81, 0xff]);
    assert_eq!(of(0x100), [0x82, 0x01, 0x00]);
    assert_eq!(of(0xffff), [0x82, 0xff, 0xff]);
    assert_eq!(of(0x1_0000), [0x83, 0x01, 0x00, 0x00]);
    assert_eq!(of(0xff_ffff), [0x83, 0xff, 0xff, 0xff]);
    assert_eq!(of(0x100_0000), [0x84, 0x01, 0x00, 0x00, 0x00]);
    assert_eq!(of(0x100_0025), [0x84, 0x01, 0x00, 0x00, 0x25]);
    assert_eq!(of(0xffff_ffff), [0x84, 0xff, 0xff, 0xff, 0xff]);
    #[cfg(target_pointer_width = "64")]
    assert_eq!(of(0x1_0000_0000), [0x85, 0x01, 0x00, 0x00, 0x00, 0x00]);
}

/// A byte outside 0x20..0x7E is `#` and an error, as in the ASN.1 text encoder (through
/// `Traced` a record, no error).
#[test]
fn a_non_visible_byte_is_an_error() {
    let mut buf = Vec::new();
    let mut enc = AsnBinaryEncoder::new(&mut buf);
    enc.visible_str(b"a\tb");
    assert_eq!(enc.error(), Some(SerialError::NonVisibleChar(b'\t')));
    assert_eq!(buf, b"\x1a\x03a#b");
}

/// Through `Traced`, a byte outside 0x20..0x7E is `#` and a `ReplacedChar` at its offset in the
/// document (from the buffer's length before it; a flush before the end keeps the document),
/// with NCBI's stack trace: members and variants by name,
/// `.E` for a container element, nothing for named types and classes (`GetStackTraceASN`;
/// NCBI 2.17.0 convert2blastmask, probe RG K/k4/probe case c_bin_e: `Bad char [0xC3] in string
/// at byte 20` for the string's first byte at offset 20).
#[test]
fn with_frames_a_non_visible_byte_is_replaced_at_its_offset() {
    let mut sink = Vec::new();
    let mut buf = Vec::new();
    buf.extend_from_slice(b"before");
    let mut enc = Traced::new(AsnBinaryEncoder::new(&mut buf), 6);
    enc.begin_document("Seq-loc");
    enc.variant("Seq-loc", "packed-int", 5);
    enc.begin_named("Packed-seqint");
    enc.begin_list(false);
    for title in [&b"a"[..], b"b\tc"] {
        enc.element();
        enc.begin_sequence("Seq-interval");
        enc.member("from", 0);
        enc.int(0);
        enc.end_member();
        enc.flush_to(&mut sink, false).unwrap();
        enc.member("id", 3);
        enc.variant("Seq-id", "local", 0);
        enc.variant("Object-id", "str", 1);
        enc.visible_str(title);
        enc.end_variant();
        enc.end_variant();
        enc.end_member();
        enc.end_sequence();
    }
    enc.end_list();
    enc.end_named();
    enc.end_variant();
    enc.member("x", 0);
    enc.visible_str(b"\xff");
    enc.end_member();
    enc.end_document();
    assert_eq!(enc.error(), None);
    let replaced = enc.take_replaced_chars();
    enc.flush_to(&mut sink, true).unwrap();
    let sink = sink[6..].to_vec();
    let first = sink.iter().position(|&byte| byte == b'#').unwrap() as u64;
    let last = sink.iter().rposition(|&byte| byte == b'#').unwrap() as u64;
    assert_eq!(
        replaced,
        vec![
            ReplacedChar {
                trace: "Seq-loc.packed-int.E.id.local.str".to_string(),
                byte: b'\t',
                position: StreamPosition::Byte(first),
                string: std::sync::Arc::from(&b"b\tc"[..]),
                fixed: 0,
            },
            ReplacedChar {
                trace: "Seq-loc.x".to_string(),
                byte: 0xff,
                position: StreamPosition::Byte(last),
                string: std::sync::Arc::from(&b"\xff"[..]),
                fixed: 0,
            },
        ]
    );
    assert_eq!(
        replaced[0].message(),
        format!(
            "Seq-loc.packed-int.E.id.local.str\nBad char [0x9] in string at byte {first}\nb\tc"
        )
        .into_bytes()
    );
}

/// `WriteDouble2` of `data` with `DBL_DIG`: `09`, the length (digits + 1), the decimal form byte 0
/// and `DoubleToStringPosix` (zero is `09 02 00 30`; the sample's e-value is
/// `09 16 00 "2.60916226603389e-178"`; a whole number has no decimal point).
#[test]
fn reals_are_a_decimal_form_byte_and_posix_digits() {
    assert_eq!(bytes(|enc| enc.real(0.0)), [0x09, 0x02, 0x00, b'0']);
    assert_eq!(
        bytes(|enc| enc.real(2.60916226603389e-178)),
        [&[0x09, 0x16, 0x00][..], b"2.60916226603389e-178"].concat()
    );
    assert_eq!(
        bytes(|enc| enc.real(329.0)),
        [0x09, 0x04, 0x00, b'3', b'2', b'9']
    );
    assert_eq!(
        bytes(|enc| enc.real(0.5)),
        [&[0x09, 0x04, 0x00][..], b"0.5"].concat()
    );
}

/// A NaN or an infinity is its special content octet, as NCBI BLAST+ 2.17.0 writes it (probe
/// real of line RG-F3 PR 2: `09 01 40` for `PLUS-INFINITY`, `41` for `MINUS-INFINITY`, `42` for
/// `NOT-A-NUMBER`; the whole archives in `xml_archive_tests`); any NaN is `42`. The binary
/// reader reads each back (`asn_types::read_ber_tests`).
// NCBI reference (598d8ae6): c++/src/serial/objostrasnb.cpp:738-816
#[test]
fn a_non_finite_real_is_its_special_value() {
    for (value, special) in [
        (f64::INFINITY, 0x40),
        (f64::NEG_INFINITY, 0x41),
        (f64::NAN, 0x42),
        (-f64::NAN, 0x42),
        (crate::ncbi_str::NCBI_NAN, 0x42),
    ] {
        assert_eq!(bytes(|enc| enc.real(value)), [0x09, 0x01, special]);
    }
}

/// A UTF8String has a VisibleString's tag (`SERIAL_WRITE_UTF8STRING_TAG` false, its default)
/// and its bytes as they are, a control byte included (probe XB of line RG-F3 PR 2: NCBI's
/// `1a 03 c3 a9 01` of `"é\x01"`).
// NCBI reference (598d8ae6): c++/src/serial/objostrasnb.cpp:281-314
#[test]
fn a_utf8_string_has_the_visible_string_tag_and_its_bytes() {
    assert_eq!(
        bytes(|enc| enc.utf8_str("é\u{1}".as_bytes())),
        [0x1a, 0x03, 0xc3, 0xa9, 0x01]
    );
    assert_eq!(bytes(|enc| enc.utf8_str(b"")), [0x1a, 0x00]);
}

/// The structure calls: a SEQUENCE is `30 80 ... 00 00`, a SET OF `31 80`, and every member and
/// variant the explicit tag `a0|i 80 ... 00 00`, here the Score of the sample
/// `blastn-megablast_subject_fmt9.out` (`{ id str "score", value int 329 }`) in a Seq-align's
/// score SET OF (member 2).
#[test]
fn constructed_values_use_indefinite_lengths_and_explicit_tags() {
    let score = bytes(|enc| {
        enc.begin_document("Seq-align");
        enc.begin_sequence("Seq-align");
        enc.member("score", 2);
        enc.begin_list(true);
        enc.element();
        enc.begin_sequence("Score");
        enc.member("id", 0);
        enc.variant("Score_id", "str", 1);
        enc.visible_str(b"score");
        enc.end_variant();
        enc.end_member();
        enc.member("value", 1);
        enc.variant("Score_value", "int", 1);
        enc.int(329);
        enc.end_variant();
        enc.end_member();
        enc.end_sequence();
        enc.end_list();
        enc.end_member();
        enc.end_sequence();
        enc.end_document();
    });
    let expected: Vec<u8> = [
        &[0x30, 0x80, 0xa2, 0x80, 0x31, 0x80][..],
        &[0x30, 0x80, 0xa0, 0x80, 0xa1, 0x80, 0x1a, 0x05],
        b"score",
        &[
            0x00, 0x00, 0x00, 0x00, 0xa1, 0x80, 0xa1, 0x80, 0x02, 0x02, 0x01, 0x49,
        ],
        &[
            0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
        ],
    ]
    .concat();
    assert_eq!(score, expected);
}

/// Documents follow each other with nothing between them.
#[test]
fn documents_are_concatenated() {
    let mut buf = Vec::new();
    for _ in 0..2 {
        let mut enc = AsnBinaryEncoder::new(&mut buf);
        enc.begin_document("Seq-annot");
        enc.begin_sequence("Seq-annot");
        enc.end_sequence();
        enc.end_document();
    }
    assert_eq!(buf, [0x30, 0x80, 0x00, 0x00, 0x30, 0x80, 0x00, 0x00]);
}

/// `BeginBytes`: tag 0x04 and the length, then the bytes; `WriteStringStore`: the application
/// tag 0x41 (`ncbieaa`), the length and the bytes (objostrasnb.cpp:874-879, 1704-1708).
#[test]
fn octet_strings_and_string_stores_have_their_own_tags() {
    assert_eq!(
        bytes(|enc| enc.octets(&[0x04, 0x91, 0x31])),
        [0x04, 0x03, 0x04, 0x91, 0x31]
    );
    assert_eq!(bytes(|enc| enc.octets(&[])), [0x04, 0x00]);
    let long = vec![0xa5; 200];
    let mut expected = vec![0x04, 0x81, 200];
    expected.extend_from_slice(&long);
    assert_eq!(bytes(|enc| enc.octets(&long)), expected);
    assert_eq!(
        bytes(|enc| enc.string_store(b"MKV")),
        [0x41, 0x03, b'M', b'K', b'V']
    );
    // A VisibleString keeps its own tag.
    assert_eq!(
        bytes(|enc| enc.visible_str(b"MKV")),
        [0x1a, 0x03, b'M', b'K', b'V']
    );
}

/// `WriteInt8` of a BigInt with the fewest two's-complement bytes (objostrasnb.cpp:716-724,
/// `m_CStyleBigInt` false); the archive's `EffectiveSearchSpace` is one.
#[test]
fn big_integers_use_the_fewest_bytes() {
    for (value, expected) in [
        (0i64, &[0x02, 0x01, 0x00][..]),
        (127, &[0x02, 0x01, 0x7f]),
        (128, &[0x02, 0x02, 0x00, 0x80]),
        (438513, &[0x02, 0x03, 0x06, 0xb0, 0xf1]),
        (-1, &[0x02, 0x01, 0xff]),
        (-129, &[0x02, 0x02, 0xff, 0x7f]),
        (
            1_000_000_000_000,
            &[0x02, 0x06, 0x00, 0xe8, 0xd4, 0xa5, 0x10, 0x00][..],
        ),
    ] {
        assert_eq!(bytes(|enc| enc.big_int(value)), expected, "{value}");
    }
}
