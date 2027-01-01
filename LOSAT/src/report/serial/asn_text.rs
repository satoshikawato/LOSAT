//! NCBI's ASN.1 text object stream (`CObjectOStreamAsn`, outfmt 8; the Seq-align part of
//! outfmt 11) over its output buffer (`COStreamBuffer`), for the calls of `Encoder`.
//!
//! Each document is written by a new stream, so the indentation and the line length start
//! at 0 for every document.
//!
//! NCBI reference (598d8ae6): c++/src/serial/serialobject.cpp:816-827
//! NCBI reference (598d8ae6): c++/src/serial/objostrasn.cpp:64-72
//! The back limit keeps at least the last 80 bytes in the buffer when it is flushed; the
//! string wrap below looks back at most one line (79 columns), so it always finds the bytes
//! in the buffer. The encoder's `out` holds the document from its start, or under
//! `encoder::Traced` from where NCBI's buffer was last flushed (`Traced` hands on only what
//! NCBI wrote, `out_buffer::OutBuffer`, which keeps those 80 bytes): either way it holds every
//! byte that the wrap looks at.

use super::encoder::{
    drop_front, octets_part_end, Encoder, Replaced, ReplacedChar, SerialError, Stream,
    StreamPosition,
};
use super::real::write_asn_text_double;
use crate::utils::byte_search::{count_byte, find_last_byte};

/// The column after which a VisibleString is wrapped (`WrapAt` at 78 with `true`).
const STRING_WRAP: usize = 78;

/// The line length from which an OCTET STRING starts a new line (`WrapAt` at 78 with `false`).
const OCTET_WRAP: usize = 78;

/// The bytes of an OCTET STRING whose digits fill a line from its start.
const OCTETS_A_LINE: usize = OCTET_WRAP / 2;

/// The bytes that `hex_block` takes: those of a line and a few more, a multiple of 16.
const HEX_BLOCK: usize = 48;

/// The two hexadecimal digits of each byte of `bytes`. Loops over whole arrays, which the compiler
/// vectorizes (SSE2, NEON, simd128); over 16 bytes it unrolls them into single bytes instead.
#[inline(always)]
fn hex_block(bytes: &[u8; HEX_BLOCK]) -> [u8; 2 * HEX_BLOCK] {
    let digit = |nibble: u8| nibble + b'0' + u8::from(nibble > 9) * (b'A' - b'0' - 10);
    let (mut high, mut low) = ([0; HEX_BLOCK], [0; HEX_BLOCK]);
    for (high, &byte) in high.iter_mut().zip(bytes) {
        *high = digit(byte >> 4);
    }
    for (low, &byte) in low.iter_mut().zip(bytes) {
        *low = digit(byte & 0xf);
    }
    let mut digits = [0; 2 * HEX_BLOCK];
    for (pair, (high, low)) in digits.chunks_exact_mut(2).zip(high.into_iter().zip(low)) {
        pair[0] = high;
        pair[1] = low;
    }
    digits
}

/// The two hexadecimal digits of each byte value (`octet_digits`).
const HEX_PAIRS: [[u8; 2]; 256] = {
    const HEX: &[u8; 16] = b"0123456789ABCDEF";
    let mut pairs = [[0; 2]; 256];
    let mut byte = 0;
    while byte < 256 {
        pairs[byte] = [HEX[byte >> 4], HEX[byte & 0xf]];
        byte += 1;
    }
    pairs
};

/// The spaces of an indentation that `AsnTextEncoder::line_break` copies with its `,` and end of
/// line in one copy of a fixed length.
const LINE_BREAK_SPACES: usize = 62;

/// `,`, an end of line and `LINE_BREAK_SPACES` spaces (`AsnTextEncoder::line_break`).
const LINE_BREAK: [u8; 2 + LINE_BREAK_SPACES] = {
    let mut bytes = [b' '; 2 + LINE_BREAK_SPACES];
    bytes[0] = b',';
    bytes[1] = b'\n';
    bytes
};

/// The ASN.1 text encoder, appending one document to `out`.
pub struct AsnTextEncoder<'b> {
    out: &'b mut Vec<u8>,
    /// Where the document starts in `out`.
    origin: usize,
    /// Where the bytes held start in `out` (the start of NCBI's buffer, `m_Buffer`): `origin`,
    /// or after the bytes handed on that `drop_held` keeps until it removes them (`drop_front`).
    start: usize,
    /// `COStreamBuffer::m_IndentLevel`.
    indent: usize,
    /// `COStreamBuffer::m_LineLength`: the bytes written since the last end of line.
    line_length: usize,
    /// `CObjectOStreamAsn::m_BlockStart`.
    block_start: bool,
    error: Option<SerialError>,
    /// The bytes that `visible_str_replacing` replaced (`replace`).
    replaced: Vec<Replaced>,
    /// The ends of line that NCBI's line count counts (`Encoder::eols`): those of `eol`, the
    /// wraps and `put_eol_at_word_end`.
    eols: u64,
    /// The ends of line written as bytes of a delay buffer, of a UTF8String or of the separator
    /// after the document (`end_document`), which NCBI's line count does not count
    /// (`Encoder::raw_eols`).
    raw_eols: u64,
    /// The bytes of the document after which NCBI's write to a failed stream threw
    /// (`failed_after`); `usize::MAX` for a stream that writes.
    failed_after: usize,
}

impl<'b> AsnTextEncoder<'b> {
    /// An encoder that appends a document to `out`.
    pub fn new(out: &'b mut Vec<u8>) -> Self {
        let start = out.len();
        Self {
            out,
            origin: start,
            start,
            indent: 0,
            line_length: 0,
            block_start: false,
            error: None,
            replaced: Vec::new(),
            eols: 0,
            raw_eols: 0,
            failed_after: usize::MAX,
        }
    }

    /// An encoder of a document whose stream failed once NCBI's buffer held `held` bytes of it
    /// (`asn_types::write::failed_stream_text`): the bytes from there on are not NCBI's (the
    /// caller cuts them), and the string wrap that would come after inserts no end of line before
    /// them (`put_eol_at_word_end`'s `Reserve(1)` threw first).
    pub(crate) fn failed_after(out: &'b mut Vec<u8>, held: usize) -> Self {
        let mut enc = Self::new(out);
        enc.failed_after = held;
        enc
    }

    /// `ReplaceVisibleChar` of the byte `byte`, at the line before the byte's wrap (`Replaced`,
    /// `encoder::Traced`); `write_string` then writes `#` as it writes a byte.
    #[cold]
    #[inline(never)]
    fn replace(&mut self, byte: u8) {
        let line = self.line();
        self.replaced.push(Replaced {
            byte,
            position: StreamPosition::Line(line),
            with_string: true,
            at: self.out.len() - self.start,
        });
    }

    /// `m_Output.GetLine()`: 1 + the ends of line of the document that NCBI's stream counts
    /// (`eols`), whether held or handed on. `COStreamBuffer::m_Line` rises in `PutEol` and
    /// `PutEolAtWordEnd` only: the ends of line that `Write` copies from a delay buffer
    /// (`delayed`) and that `PutChar` writes in a UTF8String (`write_string`) are not counted
    /// (`raw_eols`).
    ///
    /// NCBI reference (598d8ae6): c++/include/util/strbuffer.inl:315-319, :366-379
    /// NCBI reference (598d8ae6): c++/src/util/strbuffer.cpp:1139, :1164-1182
    /// NCBI reference (598d8ae6): c++/src/serial/objostr.cpp:668-673
    fn line(&self) -> u64 {
        1 + self.eols
    }

    /// `COStreamBuffer::PutString` / `PutChar`: bytes without an end of line.
    fn put(&mut self, bytes: &[u8]) {
        self.out.extend_from_slice(bytes);
        self.line_length += bytes.len();
    }

    /// `COStreamBuffer::PutEol` with its flag true: an end of line and the indentation.
    ///
    /// NCBI reference (598d8ae6): c++/include/util/strbuffer.inl:356-379
    fn eol(&mut self) {
        self.line_break(false);
    }

    /// `,` (with `comma`) and `eol`: the bytes are copied from `LINE_BREAK` in one copy of a
    /// fixed length, then cut after the indentation (a copy of a length known at compile time is
    /// a few stores, where a copy of the indentation's length is a call); an indentation past
    /// the constant's spaces adds the rest.
    ///
    /// NCBI reference (598d8ae6): c++/include/util/strbuffer.inl:356-379
    /// NCBI reference (598d8ae6): c++/src/serial/objostrasn.cpp:554-561
    #[inline(always)]
    fn line_break(&mut self, comma: bool) {
        let len = self.out.len();
        let indent = self.indent;
        let lead = if comma {
            self.out.extend_from_slice(&LINE_BREAK);
            2
        } else {
            self.out.extend_from_slice(&LINE_BREAK[1..]);
            1
        };
        if indent <= LINE_BREAK_SPACES {
            self.out.truncate(len + lead + indent);
        } else {
            self.out.resize(len + lead + indent, b' ');
        }
        self.eols += 1;
        self.line_length = indent;
    }

    /// `CObjectOStreamAsn::StartBlock`.
    ///
    /// NCBI reference (598d8ae6): c++/src/serial/objostrasn.cpp:539-544
    /// (`IncIndentLevel`, whose `step` defaults to 2, include/util/strbuffer.hpp.)
    fn start_block(&mut self) {
        self.put(b"{");
        self.indent += 2;
        self.block_start = true;
    }

    /// `CObjectOStreamAsn::EndBlock`.
    ///
    /// NCBI reference (598d8ae6): c++/src/serial/objostrasn.cpp:546-552
    fn end_block(&mut self) {
        self.indent -= 2;
        self.eol();
        self.put(b"}");
        self.block_start = false;
    }

    /// `CObjectOStreamAsn::NextElement`.
    ///
    /// NCBI reference (598d8ae6): c++/src/serial/objostrasn.cpp:554-561
    fn next_element(&mut self) {
        let comma = !self.block_start;
        self.block_start = false;
        self.line_break(comma);
    }

    /// `COStreamBuffer::WrapAt` of `lineLength`, flag false: an end of line without indentation
    /// when the line holds `line_length` bytes or more.
    fn wrap_at_line_length(&mut self, line_length: usize) {
        if self.line_length >= line_length {
            self.out.push(b'\n');
            self.eols += 1;
            self.line_length = 0;
        }
    }

    // NCBI reference (598d8ae6): c++/src/serial/objostrasn.cpp:868-895
    // NCBI reference (598d8ae6): c++/include/util/strbuffer.inl:381-393
    /// The digits of an OCTET STRING's `bytes`, with their ends of line.
    ///
    /// Each byte's wrap test comes before its two digits: after a test the line holds
    /// `line_length` < `OCTET_WRAP` bytes, and the tests of the next bytes fail until the line
    /// reaches `OCTET_WRAP`, so the bytes up to there (`(OCTET_WRAP - line_length).div_ceil(2)`)
    /// are written at once: a whole line from the digits of a block of `HEX_BLOCK` bytes, which the
    /// compiler makes with vector instructions (a third of the instructions of the table); the
    /// bytes of a shorter line and the last ones from the table, 8 as one copy of their 16 digits
    /// (a copy of a length known at compile time is a few stores), the rest one by one.
    // Not inlined: in its caller the loop has fewer registers and takes 12 instructions more a line.
    #[inline(never)]
    fn octet_digits(&mut self, bytes: &[u8]) {
        let mut rest = bytes;
        while !rest.is_empty() {
            self.wrap_at_line_length(OCTET_WRAP);
            let count = rest.len().min((OCTET_WRAP - self.line_length).div_ceil(2));
            if let (OCTETS_A_LINE, Some(block)) = (count, rest.first_chunk()) {
                self.out
                    .extend_from_slice(&hex_block(block)[..2 * OCTETS_A_LINE]);
            } else {
                let mut groups = rest[..count].chunks_exact(8);
                for group in &mut groups {
                    let mut digits = [0; 16];
                    for (pair, &byte) in digits.chunks_exact_mut(2).zip(group) {
                        pair.copy_from_slice(&HEX_PAIRS[usize::from(byte)]);
                    }
                    self.out.extend_from_slice(&digits);
                }
                for &byte in groups.remainder() {
                    self.out.extend_from_slice(&HEX_PAIRS[usize::from(byte)]);
                }
            }
            self.line_length += 2 * count;
            rest = &rest[count..];
        }
    }

    /// `COStreamBuffer::PutEolAtWordEnd` of `lineLength`: inserts an end of line (without
    /// indentation) before the last white space or `'` of the current line at a column up to
    /// `line_length`, looking back no further than a `"` or an end of line; without one, at
    /// column `line_length`, moved back before any `"` that precedes it (a doubled `""` is
    /// not split). The bytes after the inserted end of line start the next line.
    ///
    /// NCBI reference (598d8ae6): c++/src/util/strbuffer.cpp:1084-1139
    /// `isspace` is that of the C locale; the bytes of the stream are visible characters,
    /// spaces and ends of line.
    // Inlined into both forms of `write_string`, as into its one caller before the replacing form.
    #[inline(always)]
    fn put_eol_at_word_end(&mut self, line_length: usize) {
        if self.out.len() - self.start >= self.failed_after {
            return;
        }
        let buffer = self.start;
        let mut line_pos = self.line_length;
        let mut pos = self.out.len();
        let mut good_place = false;
        while pos > buffer && line_pos > 0 {
            pos -= 1;
            line_pos -= 1;
            let byte = self.out[pos];
            if line_pos <= line_length
                && (matches!(byte, b' ' | b'\t' | b'\n' | b'\x0b' | b'\x0c' | b'\r')
                    || byte == b'\'')
            {
                good_place = true;
                break;
            } else if byte == b'\n' || byte == b'"' {
                break;
            }
        }
        if pos > buffer && self.out[pos - 1] == b'\n' {
            good_place = false;
        }
        if !good_place {
            if line_pos < line_length {
                pos += line_length - line_pos;
            }
            while pos > buffer && self.out[pos - 1] == b'"' {
                pos -= 1;
            }
            if pos == buffer {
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
}

impl Encoder for AsnTextEncoder<'_> {
    const STREAM: Option<super::encoder::Stream> = Some(super::encoder::Stream::AsnText);

    /// NCBI reference (598d8ae6): c++/src/serial/objostrasn.cpp:105-111
    /// (`WriteId` brackets a name with a space, `<` or `:`, objostrasn.cpp:489-504; a type
    /// name has none.)
    fn begin_document(&mut self, type_name: &str) {
        self.put(type_name.as_bytes());
        self.put(b" ::= ");
    }

    /// The separator `"\n"` that the auto separator writes after the object
    /// (`CObjectOStream::Write`, objostr.cpp:623-624), by `PutString`, which NCBI's line count
    /// does not count (`raw_eols`; `EndOfWrite` writes no end of line of its own).
    ///
    /// NCBI reference (598d8ae6): c++/src/serial/objostrasn.cpp:70-71, :941-945
    /// NCBI reference (598d8ae6): c++/src/serial/objostr.cpp:559-564
    /// NCBI reference (598d8ae6): c++/include/util/strbuffer.inl:329-338
    fn end_document(&mut self) {
        self.put(b"\n");
        self.raw_eols += 1;
    }

    /// NCBI reference (598d8ae6): c++/src/serial/objostrasn.cpp:669-672
    fn begin_sequence(&mut self, _type_name: &'static str) {
        self.start_block();
    }

    /// NCBI reference (598d8ae6): c++/src/serial/objostrasn.cpp:674-677
    fn end_sequence(&mut self) {
        self.end_block();
    }

    /// NCBI reference (598d8ae6): c++/src/serial/objostrasn.cpp:679-684
    /// NCBI reference (598d8ae6): c++/src/serial/objostrasn.cpp:646-667
    /// (The member names of the ASN.1 modules start with a lower-case letter.)
    fn member(&mut self, name: &'static str, _tag: u8) {
        self.next_element();
        self.put(name.as_bytes());
        self.put(b" ");
    }

    fn end_member(&mut self) {}

    /// NCBI reference (598d8ae6): c++/src/serial/objostrasn.cpp:563-566
    fn begin_list(&mut self, _set: bool) {
        self.start_block();
    }

    /// NCBI reference (598d8ae6): c++/src/serial/objostrasn.cpp:573-576
    fn element(&mut self) {
        self.next_element();
    }

    /// NCBI reference (598d8ae6): c++/src/serial/objostrasn.cpp:568-571
    fn end_list(&mut self) {
        self.end_block();
    }

    /// NCBI reference (598d8ae6): c++/src/serial/objostrasn.cpp:834-868
    /// The variant's name and a space, on the line of what precedes it.
    fn variant(&mut self, _type_name: &'static str, name: &'static str, _tag: u8) {
        self.block_start = false;
        self.put(name.as_bytes());
        self.put(b" ");
    }

    /// NCBI reference (598d8ae6): c++/src/serial/objostrasn.cpp:842-848
    fn end_variant(&mut self) {
        self.block_start = false;
    }

    /// NCBI reference (598d8ae6): c++/src/serial/objostrasn.cpp:155-158
    fn int(&mut self, value: i32) {
        let mut digits = itoa_i32(value);
        let text = digits.text();
        self.put(text);
    }

    /// `WriteInt8`: the decimal digits, as `WriteInt4`.
    fn big_int(&mut self, value: i64) {
        let mut digits = itoa_i64(value);
        let text = digits.text();
        self.put(text);
    }

    /// NCBI reference (598d8ae6): c++/src/serial/objostrasn.cpp:113-127
    fn enumerated(&mut self, name: &str, _value: i32) {
        self.put(name.as_bytes());
    }

    /// NCBI reference (598d8ae6): c++/src/serial/objostrasn.cpp:127-131
    fn named_int(&mut self, name: &str, _value: i32) {
        self.put(name.as_bytes());
    }

    /// NCBI reference (598d8ae6): c++/src/serial/objostrasn.cpp:140-146
    fn boolean(&mut self, value: bool) {
        self.put(if value { b"TRUE" } else { b"FALSE" });
    }

    /// NCBI reference (598d8ae6): c++/src/serial/objostrasn.cpp:413-444
    /// NCBI reference (598d8ae6): c++/include/util/strbuffer.inl:381-393
    /// A byte outside 0x20..0x7E (`GoodVisibleChar`, include/serial/impl/objistr.inl:456-459)
    /// is NCBI's replacement with an error message: here an error (`write_string`).
    fn visible_str(&mut self, value: &[u8]) {
        self.write_string::<CHECK>(value);
    }

    /// `visible_str` that writes NCBI's `#` for a byte outside 0x20..0x7E and records it
    /// (`replace`).
    fn visible_str_replacing(&mut self, value: &[u8]) {
        self.write_string::<REPLACE>(value);
    }

    /// `string_store` (`visible_str`) that writes NCBI's `#` (`visible_str_replacing`).
    fn string_store_replacing(&mut self, value: &[u8]) {
        self.write_string::<REPLACE>(value);
    }

    /// `WriteDouble2` of `data` with `DBL_DIG` (`real::write_asn_text_double`).
    fn real(&mut self, value: f64) {
        let before = self.out.len();
        write_asn_text_double(value, self.out);
        self.line_length += self.out.len() - before;
    }

    /// NCBI reference (598d8ae6): c++/src/serial/objostrasn.cpp:868-895
    /// NCBI reference (598d8ae6): c++/include/util/strbuffer.inl:381-393
    ///
    /// The bytes of the part are written by `octet_digits`. A part's first test of the line reads the
    /// column where the part before it ended (`line_length`).
    fn octets_part(&mut self, value: &[u8], at: usize) -> usize {
        if at == 0 {
            self.put(b"'");
        }
        let end = octets_part_end(value.len(), at);
        self.octet_digits(&value[at..end]);
        if end == value.len() {
            self.wrap_at_line_length(OCTET_WRAP);
            self.put(b"'H");
        }
        end
    }

    /// `WriteStringStore` writes the bytes as `WriteString` does.
    fn string_store(&mut self, value: &[u8]) {
        self.visible_str(value);
    }

    /// NCBI reference (598d8ae6): c++/src/serial/objostrasn.cpp:315-318
    fn null(&mut self) {
        self.put(b"NULL");
    }

    /// `WriteString` with `eFNP_Allow` (`write_string`).
    ///
    /// NCBI reference (598d8ae6): c++/src/serial/objostrasn.cpp:459-467
    fn utf8_str(&mut self, value: &[u8]) {
        self.write_string::<ALLOW>(value);
    }

    /// The member's name was written (`member`); the bytes follow as they were read, and the line
    /// length and the line count stay what they were (`COStreamBuffer::Write` counts no byte of
    /// the line and none of its ends of line: `raw_eols`).
    ///
    /// NCBI reference (598d8ae6): c++/src/serial/objostrasn.cpp:716-733
    /// NCBI reference (598d8ae6): c++/src/serial/objostr.cpp:668-673
    /// NCBI reference (598d8ae6): c++/src/util/strbuffer.cpp:1164-1182
    fn delayed(&mut self, text: &[u8]) {
        self.out.extend_from_slice(text);
        self.raw_eols += count_byte(text, b'\n') as u64;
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
        self.out.len() - self.start
    }

    /// Keeps the last end of line and the line after it: `put_eol_at_word_end` looks back to
    /// the start of the current line and to the byte before it (an end of line stops it, and
    /// an end of line right before a place stops it from adding a second), and the buffer
    /// start of NCBI's stream only matters when the line is the first one.
    fn flush_to(&mut self, sink: &mut dyn std::io::Write, all: bool) -> std::io::Result<()> {
        if all {
            sink.write_all(&self.out[self.start..])?;
            self.out.truncate(self.origin);
            self.start = self.origin;
            return Ok(());
        }
        let Some(last_eol) = find_last_byte(&self.out[self.start..], b'\n') else {
            return Ok(());
        };
        let keep_from = self.start + last_eol;
        if keep_from == self.start {
            return Ok(());
        }
        sink.write_all(&self.out[self.start..keep_from])?;
        self.drop_held(keep_from - self.start);
        Ok(())
    }

    fn held(&self) -> &[u8] {
        &self.out[self.start..]
    }

    fn held_count(&self) -> usize {
        self.out.len() - self.start
    }

    /// Each call writes at most one indented end of line (`eol`), at the indentation that it
    /// leaves: `end_block` lowers it before its end of line, and `start_block` raises it after
    /// the `{`, with none. (A wrap's end of line, in a string or octets, has no indentation; the
    /// model does not count spaces after it.)
    fn eol_indent(&self) -> Option<usize> {
        Some(self.indent)
    }

    fn eols(&self) -> Option<u64> {
        Some(self.eols)
    }

    fn raw_eols(&self) -> u64 {
        self.raw_eols
    }

    fn drop_held(&mut self, count: usize) {
        drop_front(self.out, self.origin, &mut self.start, count);
    }

    /// The document's bytes stop where NCBI's stream throws (`encoder::NullElement`): the
    /// encoder's error; what it writes after is not NCBI's (`encoder::Traced` writes nothing).
    fn null_element(&mut self, _element_type: &str) {
        if self.error.is_none() {
            self.error = Some(SerialError::NullElement);
        }
    }

    /// `line N` of the document (`line`).
    fn position(&mut self) -> Option<StreamPosition> {
        Some(StreamPosition::Line(self.line()))
    }

    fn error(&self) -> Option<SerialError> {
        self.error
    }

    fn take_replaced(&mut self) -> Vec<Replaced> {
        std::mem::take(&mut self.replaced)
    }
}

/// The line `line` (its bytes from the start of the line to where a VisibleString starts) and the
/// string `value` after it, as the encoder writes them (`write_string`, with the wraps of
/// `put_eol_at_word_end`, which may also break the line before the opening quote): for
/// `crate::wording::losat_output_bytes`, which writes an archive's message again in LOSAT's words.
/// `value` holds visible bytes only (it was read from such a string).
pub(crate) fn visible_string_line(line: &[u8], value: &[u8]) -> Vec<u8> {
    let mut out = Vec::with_capacity(line.len() + value.len() + 8);
    let mut enc = AsnTextEncoder::new(&mut out);
    // The end of the line before: the wrap looks back to it, as in the document.
    enc.out.push(b'\n');
    enc.eols += 1;
    enc.out.extend_from_slice(line);
    enc.line_length = line.len();
    enc.write_string::<CHECK>(value);
    debug_assert!(enc.error.is_none());
    out.split_off(1)
}

/// `write_string`'s handling of a byte that NCBI's stream replaces in a VisibleString: the error
/// `NonVisibleChar` (`visible_str`), `#` and its record (`visible_str_replacing`), or the byte
/// as it is (`utf8_str`, `eFNP_Allow`).
const CHECK: u8 = 0;
const REPLACE: u8 = 1;
const ALLOW: u8 = 2;

impl AsnTextEncoder<'_> {
    /// The loop of `WriteString` (cited at `visible_str`): with `CHECK` a byte outside
    /// 0x20..0x7E is the error `NonVisibleChar` and is not written, with `REPLACE` the byte is
    /// recorded at its line (before its wrap, `replace`) and `#` is written in its place, with
    /// `ALLOW` it is written as it is (a zero byte left out).
    ///
    /// The bytes written as they are (`plain`) go in runs: a plain byte takes its wrap test
    /// (`line_length > STRING_WRAP`), and the tests of the plain bytes after it fail while the
    /// line holds `STRING_WRAP` bytes or fewer before them, so the byte and those bytes are put
    /// at once (`put_plain_run`). A byte that is not plain takes NCBI's steps alone.
    #[inline(always)]
    fn write_string<const MODE: u8>(&mut self, value: &[u8]) {
        self.put(b"\"");
        let mut rest = value;
        while let Some((&byte, tail)) = rest.split_first() {
            if plain::<MODE>(byte) {
                if self.line_length > STRING_WRAP {
                    self.put_eol_at_word_end(STRING_WRAP);
                }
                let end = rest
                    .len()
                    .min(1 + STRING_WRAP.saturating_sub(self.line_length));
                let run = self.put_plain_run::<MODE>(&rest[..end]);
                rest = &rest[run..];
                continue;
            }
            rest = tail;
            let byte = if MODE == ALLOW {
                // A NUL byte is skipped (objostrasn.cpp:436-438); an end of line is written as it
                // is, by `PutChar`, which NCBI's line count does not count (`raw_eols`).
                if byte == 0 {
                    continue;
                }
                self.raw_eols += u64::from(byte == b'\n');
                byte
            } else if byte == b'"' {
                byte
            } else if MODE == REPLACE {
                self.replace(byte);
                b'#'
            } else {
                if self.error.is_none() {
                    self.error = Some(SerialError::NonVisibleChar(byte));
                }
                continue;
            };
            if self.line_length > STRING_WRAP {
                self.put_eol_at_word_end(STRING_WRAP);
            }
            self.put(&[byte]);
            if byte == b'"' {
                self.put(b"\"");
            }
        }
        self.put(b"\"");
    }
}

/// Whether `write_string` in the mode `MODE` writes `byte` as it is, as one byte, with no other
/// step than its wrap test: not a `"` (doubled), and in `ALLOW` neither a NUL (left out) nor an
/// end of line (counted, `raw_eols`), in the other modes a byte that the stream does not replace.
///
/// NCBI reference (598d8ae6): c++/src/serial/objostrasn.cpp:413-467
#[inline(always)]
const fn plain<const MODE: u8>(byte: u8) -> bool {
    byte != b'"'
        && if MODE == ALLOW {
            byte != 0 && byte != b'\n'
        } else {
            !Stream::AsnText.replaces(byte)
        }
}

impl AsnTextEncoder<'_> {
    /// Puts the plain bytes (`plain`) at the start of `bytes` and returns their count: 8 at a
    /// time while the next 8 are all plain (`all_plain`; a copy of a length known at compile time
    /// is a few stores, where a copy of the run's length is a call), then one by one.
    ///
    /// NCBI reference (598d8ae6): c++/src/serial/objostrasn.cpp:413-467
    #[inline(always)]
    fn put_plain_run<const MODE: u8>(&mut self, bytes: &[u8]) -> usize {
        let mut count = 0;
        while let Some(word) = bytes.get(count..).and_then(<[u8]>::first_chunk::<8>) {
            if !all_plain::<MODE>(u64::from_le_bytes(*word)) {
                break;
            }
            self.out.extend_from_slice(word);
            count += 8;
        }
        while let Some(&byte) = bytes.get(count) {
            if !plain::<MODE>(byte) {
                break;
            }
            self.out.push(byte);
            count += 1;
        }
        self.line_length += count;
        count
    }
}

/// Whether the 8 bytes of `word` are all plain (`plain`).
#[inline(always)]
const fn all_plain<const MODE: u8>(word: u64) -> bool {
    const LO: u64 = u64::from_ne_bytes([0x01; 8]);
    const HI: u64 = LO * 0x80;
    // The high bit of a lane that is zero (a lane above it may be set too, by a borrow; the
    // word is then refused anyway).
    const fn zero(word: u64) -> u64 {
        word.wrapping_sub(LO) & !word
    }
    let quote = zero(word ^ (LO * b'"' as u64));
    let refused = if MODE == ALLOW {
        zero(word) | zero(word ^ (LO * b'\n' as u64)) | quote
    } else {
        // Outside 0x20..=0x7E (`Stream::AsnText.replaces`): the high bit, a low part below 0x20
        // (a borrow) or 0x7F (a carry into the high bit).
        let low = word & !HI;
        word | low.wrapping_sub(LO * 0x20) | (low + LO) | quote
    };
    refused & HI == 0
}

/// Two-digit ASCII lookup table for base-10 integer formatting (`itoa_i32`, `itoa_i64`).
const DEC_DIGITS_PAIR: &[u8; 200] = b"\
0001020304050607080910111213141516171819\
2021222324252627282930313233343536373839\
4041424344454647484950515253545556575859\
6061626364656667686970717273747576777879\
8081828384858687888990919293949596979899";

/// The decimal digits of an `Int4` (`COStreamBuffer::PutInt4`, NStr's `IntToString`).
pub(crate) struct DecimalI32 {
    buffer: [u8; 11],
    start: u8,
}

impl DecimalI32 {
    #[inline(always)]
    pub(crate) fn text(&mut self) -> &[u8] {
        &self.buffer[usize::from(self.start)..]
    }
}

/// NCBI reference (598d8ae6): c++/src/util/strbuffer.cpp:951-975
/// `i32::MIN` is written as its digits. NCBI's `-n` overflows there and its build writes `-8`
/// (the archive's `WordThreshold` of a `-threshold` past `Int4`, NCBI BLAST+ 2.17.0); LOSAT does
/// not reproduce that overflow. Positions, lengths, counts and scores of BLAST do not reach it.
#[inline(never)]
pub(crate) fn itoa_i32(value: i32) -> DecimalI32 {
    let mut buffer = [0u8; 11];
    let mut pos = buffer.len();
    let mut n = value.unsigned_abs();
    while n >= 100 {
        let pair = ((n % 100) * 2) as usize;
        n /= 100;
        pos -= 2;
        buffer[pos] = DEC_DIGITS_PAIR[pair];
        buffer[pos + 1] = DEC_DIGITS_PAIR[pair + 1];
    }
    if n >= 10 {
        let pair = (n * 2) as usize;
        pos -= 2;
        buffer[pos] = DEC_DIGITS_PAIR[pair];
        buffer[pos + 1] = DEC_DIGITS_PAIR[pair + 1];
    } else {
        pos -= 1;
        buffer[pos] = b'0' + n as u8;
    }
    if value < 0 {
        pos -= 1;
        buffer[pos] = b'-';
    }
    DecimalI32 {
        buffer,
        start: pos as u8,
    }
}

/// The decimal digits of an `Int8`.
pub(crate) struct DecimalI64 {
    buffer: [u8; 20],
    start: u8,
}

impl DecimalI64 {
    #[inline(always)]
    pub(crate) fn text(&mut self) -> &[u8] {
        &self.buffer[usize::from(self.start)..]
    }
}

/// NCBI reference (598d8ae6): c++/src/util/strbuffer.cpp:951-975
/// `COStreamBuffer::PutInt8`, NStr's `Int8ToString` (two decimal digits per division).
#[inline(never)]
pub(crate) fn format_i64(value: i64, buffer: &mut [u8; 20]) -> &[u8] {
    let mut pos = buffer.len();
    let mut n = value.unsigned_abs();
    while n >= 100 {
        let pair = ((n % 100) * 2) as usize;
        n /= 100;
        pos -= 2;
        buffer[pos] = DEC_DIGITS_PAIR[pair];
        buffer[pos + 1] = DEC_DIGITS_PAIR[pair + 1];
    }
    if n >= 10 {
        let pair = (n * 2) as usize;
        pos -= 2;
        buffer[pos] = DEC_DIGITS_PAIR[pair];
        buffer[pos + 1] = DEC_DIGITS_PAIR[pair + 1];
    } else {
        pos -= 1;
        buffer[pos] = b'0' + n as u8;
    }
    if value < 0 {
        pos -= 1;
        buffer[pos] = b'-';
    }
    &buffer[pos..]
}

/// `COStreamBuffer::PutInt8`, NStr's `Int8ToString`.
pub(crate) fn itoa_i64(value: i64) -> DecimalI64 {
    let mut buffer = [0u8; 20];
    let len = format_i64(value, &mut buffer).len();
    DecimalI64 {
        buffer,
        start: (buffer.len() - len) as u8,
    }
}
