//! NCBI's ASN.1 binary object stream (`CObjectOStreamAsnBinary`, outfmt 9) for the calls of
//! `Encoder`: BER with definite lengths for the primitive values, indefinite lengths for the
//! constructed ones, and an explicit context tag around every SEQUENCE member and CHOICE
//! variant.
//!
//! A document is the bytes of one top-level Seq-annot; documents follow each other with
//! nothing between them (`CObjectOStreamAsnBinary` has no separator, and `MSerial_AsnBinary`
//! writes no newline).
//!
//! NCBI reference (598d8ae6): c++/src/serial/objostrasnb.cpp:382-386, 418-431

// The first content octet of a REAL: the decimal form (`eDecimal`, the NR form is not selected,
// CXX-5248) and the special values.
use super::asn_ber_reader::{
    REAL_DECIMAL, REAL_MINUS_INFINITY, REAL_NOT_A_NUMBER, REAL_PLUS_INFINITY,
};
use super::encoder::{
    drop_front, Encoder, Replaced, ReplacedChar, SerialError, Stream, StreamPosition,
};
use super::real::double_to_string_posix;

/// `DBL_DIG`: the precision of `WriteDouble` (`WriteDouble2` of `data` with `DBL_DIG`).
const DBL_DIG: u32 = 15;

/// The identifier octets of the primitive types and of the constructed types that NCBI
/// writes (`CObjectStreamAsnBinaryDefs::ETagValue`, include/serial/impl/objstrasnb.hpp, with
/// `eConstructed` = 0x20 and `eContextSpecific` = 0x80).
const TAG_BOOLEAN: u8 = 0x01;
const TAG_INTEGER: u8 = 0x02;
const TAG_REAL: u8 = 0x09;
const TAG_ENUMERATED: u8 = 0x0a;
const TAG_OCTET_STRING: u8 = 0x04;
const TAG_VISIBLE_STRING: u8 = 0x1a;
const TAG_STRING_STORE: u8 = 0x41;
const TAG_SEQUENCE: u8 = 0x30;
const TAG_SET: u8 = 0x31;
const TAG_NULL: u8 = 0x05;
/// A constructed context-specific tag (`[i]`, i < 31): `0xa0 | i`.
const TAG_CONTEXT: u8 = 0xa0;
/// `eIndefiniteLengthByte`.
const INDEFINITE_LENGTH: u8 = 0x80;

/// `WriteLength`: one byte up to 127, else the long form: `0x80 + count` and the `count` bytes of
/// the length, big-endian, `count` the fewest that hold it (`WriteLongLength` counts 1, 2 or 3
/// up to 0xFFFFFF, and above that drops the leading zero bytes of the bytes of a `size_t`, so
/// 0x1000000 is `84 01 00 00 00`). The one writer of BER lengths: this encoder's and the database
/// header records' (`writedb::header`).
///
/// NCBI reference (598d8ae6): c++/src/serial/objostrasnb.cpp:393-424
pub(crate) fn write_length(out: &mut Vec<u8>, length: usize) {
    if length <= 127 {
        out.push(length as u8);
        return;
    }
    let bytes = (length as u64).to_be_bytes();
    let count = bytes.len() - (length as u64).leading_zeros() as usize / 8;
    out.push(0x80 + count as u8);
    out.extend_from_slice(&bytes[bytes.len() - count..]);
}

/// `WriteNumberValue` of an `Int4`: the length (1 to 4) and the two's-complement bytes, the
/// shortest of the ranges of one, two and three bytes, else four. The one writer of them: this
/// encoder's and the database header records' (`writedb::header`).
///
/// NCBI reference (598d8ae6): c++/src/serial/objostrasnb.cpp:533-554
pub(crate) fn write_int4_value(out: &mut Vec<u8>, value: i32) {
    let length = if (-0x80..=0x7f).contains(&value) {
        1
    } else if (-0x8000..=0x7fff).contains(&value) {
        2
    } else if (-0x80_0000..=0x7f_ffff).contains(&value) {
        3
    } else {
        4
    };
    out.push(length as u8);
    out.extend_from_slice(&value.to_be_bytes()[4 - length..]);
}

/// `WriteNumberValue` of an `Int8`: the length (1 to 8) and the fewest big-endian two's-complement
/// bytes of the value. The one writer of them: this encoder's and the database header records'
/// (`writedb::header`).
///
/// NCBI reference (598d8ae6): c++/src/serial/objostrasnb.cpp:556-597
pub(crate) fn write_int8_value(out: &mut Vec<u8>, value: i64) {
    let bytes = value.to_be_bytes();
    let mut start = 0;
    while start < 7
        && ((bytes[start] == 0x00 && bytes[start + 1] & 0x80 == 0)
            || (bytes[start] == 0xff && bytes[start + 1] & 0x80 != 0))
    {
        start += 1;
    }
    out.push((8 - start) as u8);
    out.extend_from_slice(&bytes[start..]);
}

/// The ASN.1 binary encoder, appending one document to `out`.
pub struct AsnBinaryEncoder<'b> {
    out: &'b mut Vec<u8>,
    /// The bytes at the front of `out` that `drop_held` dropped and keeps until it removes them
    /// (`drop_front`): the bytes held, and every offset in them, start after these.
    dropped: usize,
    error: Option<SerialError>,
    /// The bytes that `visible_str_replacing` replaced (`replace`).
    replaced: Vec<Replaced>,
}

impl<'b> AsnBinaryEncoder<'b> {
    /// An encoder that appends a document to `out`.
    pub fn new(out: &'b mut Vec<u8>) -> Self {
        Self {
            out,
            dropped: 0,
            error: None,
            replaced: Vec::new(),
        }
    }

    /// `ReplaceVisibleChar` of the byte `byte`, at its offset in the buffer (`Replaced`;
    /// `encoder::Traced` makes it the offset in the document); `write_string` then writes `#`.
    #[cold]
    #[inline(never)]
    fn replace(&mut self, byte: u8) {
        self.replaced.push(Replaced {
            byte,
            position: StreamPosition::Byte((self.out.len() - self.dropped) as u64),
            with_string: true,
            at: self.out.len() - self.dropped,
        });
    }

    /// The bytes of `WriteString` of a VisibleString: a byte outside 0x20..0x7E is written as
    /// `#`, the error `NonVisibleChar` without `REPLACE`, recorded at its offset with it
    /// (`replace`).
    ///
    /// NCBI reference (598d8ae6): c++/src/serial/objostrasnb.cpp:841-865
    #[inline(always)]
    fn write_string<const REPLACE: bool>(&mut self, value: &[u8]) {
        self.out.push(TAG_VISIBLE_STRING);
        self.length(value.len());
        for &byte in value {
            if !Stream::AsnBinary.replaces(byte) {
                self.out.push(byte);
            } else {
                if REPLACE {
                    self.replace(byte);
                } else if self.error.is_none() {
                    self.error = Some(SerialError::NonVisibleChar(byte));
                }
                self.out.push(b'#');
            }
        }
    }

    /// `WriteLength` (`write_length`).
    fn length(&mut self, length: usize) {
        write_length(self.out, length);
    }

    /// `WriteNumberValue` of an `Int4` (`write_int4_value`).
    fn number(&mut self, value: i32) {
        write_int4_value(self.out, value);
    }

    /// `BeginClassMember` / `BeginChoiceVariant`: the explicit context tag `[tag]` with an
    /// indefinite length.
    ///
    /// NCBI reference (598d8ae6): c++/src/serial/objostrasnb.cpp:1346-1375
    /// (the tags of Seq-annot's modules are below 31, so the identifier is one byte.)
    fn context_open(&mut self, tag: u8) {
        debug_assert!(tag < 31, "a one-byte context tag");
        self.out.push(TAG_CONTEXT | tag);
        self.out.push(INDEFINITE_LENGTH);
    }

    /// `WriteEndOfContent`: the two zero bytes that close an indefinite-length value.
    fn end_of_content(&mut self) {
        self.out.extend_from_slice(&[0, 0]);
    }
}

impl Encoder for AsnBinaryEncoder<'_> {
    const STREAM: Option<super::encoder::Stream> = Some(super::encoder::Stream::AsnBinary);

    /// `WriteFileHeader` writes nothing in the binary stream (the type name `Seq-annot ::=`
    /// belongs to the text stream).
    fn begin_document(&mut self, _type_name: &str) {}

    /// No separator follows a binary document (`SetAutoSeparator` is not set).
    fn end_document(&mut self) {}

    /// `BeginClass`: `30 80`.
    fn begin_sequence(&mut self, _type_name: &str) {
        self.out
            .extend_from_slice(&[TAG_SEQUENCE, INDEFINITE_LENGTH]);
    }

    /// `EndClass`: `00 00`.
    fn end_sequence(&mut self) {
        self.end_of_content();
    }

    fn member(&mut self, _name: &str, tag: u8) {
        self.context_open(tag);
    }

    fn end_member(&mut self) {
        self.end_of_content();
    }

    /// `BeginContainer`: `30 80` for a SEQUENCE OF, `31 80` for a SET OF
    /// (`MakeContainerTagByte`).
    fn begin_list(&mut self, set: bool) {
        self.out
            .extend_from_slice(&[if set { TAG_SET } else { TAG_SEQUENCE }, INDEFINITE_LENGTH]);
    }

    /// `BeginContainerElement` writes nothing: the element writes its own tag.
    fn element(&mut self) {}

    fn end_list(&mut self) {
        self.end_of_content();
    }

    fn variant(&mut self, _type_name: &str, _name: &str, tag: u8) {
        self.context_open(tag);
    }

    fn end_variant(&mut self) {
        self.end_of_content();
    }

    /// `WriteInt4`: INTEGER.
    fn int(&mut self, value: i32) {
        self.out.push(TAG_INTEGER);
        self.number(value);
    }

    /// `WriteInt8`: INTEGER (`write_int8_value`).
    fn big_int(&mut self, value: i64) {
        self.out.push(TAG_INTEGER);
        write_int8_value(self.out, value);
    }

    /// `WriteEnum`: ENUMERATED with the number of the value.
    fn enumerated(&mut self, _name: &str, value: i32) {
        self.out.push(TAG_ENUMERATED);
        self.number(value);
    }

    /// NCBI reference (598d8ae6): c++/src/serial/objostrasnb.cpp:1006-1017
    fn named_int(&mut self, _name: &str, value: i32) {
        self.out.push(TAG_INTEGER);
        self.number(value);
    }

    /// `WriteBool`: `01 01 01` or `01 01 00`.
    fn boolean(&mut self, value: bool) {
        self.out
            .extend_from_slice(&[TAG_BOOLEAN, 1, u8::from(value)]);
    }

    /// `WriteString` of a VisibleString: the tag, the length and the bytes. A byte outside
    /// 0x20..0x7E is replaced by NCBI (`eFNP_ReplaceAndWarn`, as in the text stream): here an
    /// error (`write_string`).
    fn visible_str(&mut self, value: &[u8]) {
        self.write_string::<false>(value);
    }

    /// `visible_str` that records each replaced byte (`replace`) instead of the error.
    fn visible_str_replacing(&mut self, value: &[u8]) {
        self.write_string::<true>(value);
    }

    /// An OCTET STRING: `04`, the length and the bytes.
    ///
    /// NCBI reference (598d8ae6): c++/src/serial/objostrasnb.cpp:1704-1708
    fn octets(&mut self, value: &[u8]) {
        self.out.push(TAG_OCTET_STRING);
        self.length(value.len());
        self.out.extend_from_slice(value);
    }

    /// NCBI reference (598d8ae6): c++/src/serial/objostrasnb.cpp:874-879
    fn string_store(&mut self, value: &[u8]) {
        self.out.push(TAG_STRING_STORE);
        self.length(value.len());
        self.out.extend_from_slice(value);
    }

    /// NCBI reference (598d8ae6): c++/src/serial/objostrasnb.cpp:433-437
    fn null(&mut self) {
        self.out.extend_from_slice(&[TAG_NULL, 0]);
    }

    /// `WriteString` of a UTF8String: the tag of its parameter `SERIAL_WRITE_UTF8STRING_TAG`,
    /// whose default (false, the one LOSAT writes) is a VisibleString's, the length and the
    /// bytes as they are (no byte is checked: only a VisibleString's are). NCBI BLAST+ 2.17.0's
    /// `psiblast -in_pssm d3a_c10_user -outfmt 11` with `ARCHIVE_FORMAT=bin` writes the
    /// `User-field` string `é\x01` as `1a 03 c3 a9 01` (probe XB of line RG-F3 PR 2, 2026-11-23).
    ///
    /// NCBI reference (598d8ae6): c++/src/serial/objostrasnb.cpp:281-314
    /// NCBI reference (598d8ae6): c++/src/serial/objostrasnb.cpp:831-873
    fn utf8_str(&mut self, value: &[u8]) {
        self.out.push(TAG_VISIBLE_STRING);
        self.length(value.len());
        self.out.extend_from_slice(value);
    }

    /// The member's tag and length were written (`member`); the bytes of the value follow as
    /// they were read (`CObjectOStreamAsnBinary::WriteClassMember` of a buffer of its format).
    // NCBI reference (598d8ae6): c++/src/serial/objostrasnb.cpp:1458-1500
    fn delayed(&mut self, bytes: &[u8]) {
        self.out.extend_from_slice(bytes);
    }

    fn unread_delayed(&mut self) {
        if self.error.is_none() {
            self.error = Some(SerialError::Unwritten(
                "a member read into a delay buffer of another format whose read LOSAT does not report \
                 as NCBI's or that posts a message other than a replaced character",
            ));
        }
    }

    /// The document's bytes stop where NCBI's exception leaves the stream, before the member
    /// (`encoder::Traced`): the encoder's error.
    fn delayed_read_failed(&mut self, _error: &crate::report::serial::encoder::DelayedReadError) {
        if self.error.is_none() {
            self.error = Some(SerialError::DelayedRead);
        }
    }

    fn delayed_posts(&mut self, posts: &[ReplacedChar]) {
        if let (None, Some(first)) = (&self.error, posts.first()) {
            self.error = Some(SerialError::NonVisibleChar(first.byte));
        }
    }

    fn buffered(&self) -> usize {
        self.out.len() - self.dropped
    }

    fn flush_to(&mut self, sink: &mut dyn std::io::Write, _all: bool) -> std::io::Result<()> {
        sink.write_all(&self.out[self.dropped..])?;
        self.out.clear();
        self.dropped = 0;
        Ok(())
    }

    /// `WriteDouble2` of `data` with `DBL_DIG`: `09`, the length, the decimal form byte 0 and the
    /// digits of `DoubleToStringPosix`; a NaN or an infinity is its one special content octet
    /// (`09 01 42`, `40`, `41`; NCBI's branch for a negative zero is compiled out, so it takes the
    /// decimal form). NCBI BLAST+ 2.17.0's `psiblast -in_pssm` of a binary PSSM with
    /// `PLUS-INFINITY` in its frequency ratios, or `MINUS-INFINITY` or `NOT-A-NUMBER` as its
    /// lambda, `-outfmt 11` with `ARCHIVE_FORMAT=bin` (probe real of line RG-F3 PR 2,
    /// 2026-11-23).
    ///
    /// NCBI reference (598d8ae6): c++/src/serial/objostrasnb.cpp:738-816
    fn real(&mut self, value: f64) {
        if !value.is_finite() {
            let special = if value.is_nan() {
                REAL_NOT_A_NUMBER
            } else if value > 0.0 {
                REAL_PLUS_INFINITY
            } else {
                REAL_MINUS_INFINITY
            };
            self.out.extend_from_slice(&[TAG_REAL, 1, special]);
            return;
        }
        let mut digits = Vec::with_capacity(24);
        double_to_string_posix(value, DBL_DIG, &mut digits);
        self.out.push(TAG_REAL);
        self.length(digits.len() + 1);
        self.out.push(REAL_DECIMAL);
        self.out.extend_from_slice(&digits);
    }

    /// The whole buffer (`flush_to` hands it all on, with what preceded the document).
    fn held(&self) -> &[u8] {
        &self.out[self.dropped..]
    }

    fn held_count(&self) -> usize {
        self.out.len() - self.dropped
    }

    fn drop_held(&mut self, count: usize) {
        drop_front(self.out, 0, &mut self.dropped, count);
    }

    /// As `AsnTextEncoder::null_element`.
    fn null_element(&mut self, _element_type: &str) {
        if self.error.is_none() {
            self.error = Some(SerialError::NullElement);
        }
    }

    /// `byte N`: the offset in the bytes held (`encoder::Traced` adds those handed on).
    fn position(&mut self) -> Option<StreamPosition> {
        Some(StreamPosition::Byte((self.out.len() - self.dropped) as u64))
    }

    fn error(&self) -> Option<SerialError> {
        self.error
    }

    fn take_replaced(&mut self) -> Vec<Replaced> {
        std::mem::take(&mut self.replaced)
    }
}
