//! NCBI's JSON object stream (`CObjectOStreamJson`, outfmt 12) for the calls of `Encoder`.
//!
//! Each document is written by a new stream (`serialobject.cpp` `WriteObject`, see
//! `asn_text`), so the indentation starts at 0 for every document, and a document follows
//! the previous one without a separator.
//!
//! NCBI reference (598d8ae6): c++/src/serial/objostrjson.cpp:68-80
//! The members that BLAST sets are always written, DEFAULT ones too
//! (`m_EnforceWritingDefaults`), as the type writers do.

use super::asn_text::{itoa_i32, itoa_i64};
use super::encoder::{drop_front, Encoder, SerialError};
use super::real::write_json_double;

/// The JSON encoder, appending one document to `out`.
pub struct JsonEncoder<'b> {
    out: &'b mut Vec<u8>,
    /// The bytes at the front of `out` that `drop_held` dropped and keeps until it removes them
    /// (`drop_front`): the bytes held start after these, and every offset in `out` below
    /// (`start`, `drain_front`'s) counts from there.
    dropped: usize,
    /// `COStreamBuffer::m_IndentLevel`.
    indent: usize,
    /// `CObjectOStreamJson::m_BlockStart`.
    block_start: bool,
    /// A report written into the array of a 15 document: no wrapper object, the indentation
    /// one level in (`array_element`).
    array_element: bool,
    error: Option<SerialError>,
    /// The length of `out` before the document (`JsonThrow::at` and `JsonThrow::line` count from
    /// there).
    start: usize,
    /// The bytes of the document that `drain_front` dropped from the front of `out` after
    /// `start` (`JsonThrow::at` and `JsonThrow::line` count them).
    drained: usize,
    /// The ends of line of the document before its offset `fed_to` (`drain_front`'s caller's
    /// count, from which `JsonThrow::line` goes on; `fed_to` is `drained` or more).
    fed_to: usize,
    fed_lines: u64,
    /// The bytes that stand for the dropped ones where a throw rebuilds NCBI's object stack
    /// (`WrittenScan`): the document's head kept by `keep_stack_head`, and the offset of the
    /// document from which the bytes held follow it (the head's end, then each `drain_front`'s
    /// place); `None` before `keep_stack_head`, the stack then rebuilt from the bytes held.
    stack_head: Vec<u8>,
    stack_from: Option<usize>,
    /// The document's type (`begin_document`), the root of NCBI's object stack, which its throw
    /// names (`JsonThrow`, `WrittenScan`).
    root: String,
    /// NCBI's throw at a NaN or an infinity (`real`), after which the stream writes nothing.
    thrown: Option<Box<JsonThrow>>,
    /// An encoder that scans what it hands on (`scanning`): the scan of the document's bytes
    /// handed on so far (`flush_to`, `drop_held`), which its throw reads on from.
    scan: Option<Box<WrittenScan>>,
}

// NCBI reference (598d8ae6): c++/src/serial/objostrjson.cpp:210-217
// NCBI reference (598d8ae6): c++/src/serial/objostr.cpp:373-384
// NCBI reference (598d8ae6): c++/src/serial/objostr.cpp:522-555
/// NCBI's throw of its JSON stream at a NaN or an infinity (`WriteDouble2`'s `ThrowError` of
/// `fInvalidData`): the stream posts its failure (`SetFailFlags`: error 802.5, `Serial_OStream`)
/// and throws `CSerialException::eInvalidData`, which each frame it leaves names
/// (`CSerialException::AddFrameInfo`). The bytes written before it stay (`at`): the member's key
/// and its separator.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct JsonThrow {
    pub error: super::real::JsonDoubleError,
    /// The bytes of the document before the value (from the encoder's start).
    pub at: usize,
    /// `GetPosition()`: the stream's line (1 at its start and one more for each end of line).
    pub line: u64,
    /// `GetStackTrace()` (`encoder::object_stack_trace`).
    pub trace: String,
    /// `GetFrameName()` of each frame the exception leaves, from the root to the value.
    frames: Vec<String>,
}

impl JsonThrow {
    /// The error code of the post (`Serial_OStream`, include/serial/error_codes.hpp:46).
    pub const ERR_CODE: &'static str = "802.5";

    /// The post of the stream's failure: `Error: (802.5) [<prefix>] CObjectOStream: error at
    /// line <n>: <stack trace>: <message>` and an end of line.
    pub fn post(&self, prefix: Option<&str>) -> Vec<u8> {
        crate::ncbi_exception::error_post_line(
            Some(Self::ERR_CODE),
            prefix,
            format!(
                "CObjectOStream: error at line {}: {}: {}",
                self.line,
                self.trace,
                self.error.message()
            )
            .as_bytes(),
        )
    }

    /// The exception as it leaves the stream: thrown by `WriteDouble2` (its NaN or its infinity
    /// branch) with the position and the message, the frames' names added.
    pub fn exception(&self) -> crate::ncbi_exception::NcbiException {
        let mut exception = crate::ncbi_exception::NcbiException::new(
            crate::ncbi_exception::ThrowSite {
                file: "src/serial/objostrjson.cpp",
                line: self.error.throw_line(),
                kind: "CSerialException::eInvalidData",
                function: Some("ncbi::CObjectOStreamJson::WriteDouble2"),
            },
            format!("line {}: {}", self.line, self.error.message()),
        );
        exception.add_frame_infos(self.frames.iter().rev().cloned());
        exception
    }
}

/// A JSON value open where `WrittenScan` stands: an object (`named`: its last key opened a frame)
/// or an array.
enum Open {
    Object { named: bool },
    Array,
}

/// Where `WrittenScan` stands in a string.
#[derive(Clone, Copy)]
enum Quote {
    /// Outside every string.
    Out,
    /// Inside a string, after its escape `\` where `escaped`.
    In { escaped: bool },
    /// Right after a string's closing quote: the string is a key where the next byte is the name
    /// separator `:`.
    Closed,
}

/// NCBI's object stack where its JSON stream stands (`JsonThrow`), rebuilt from the bytes of the
/// document that the stream has written, fed in pieces split anywhere (`feed`), and the stream's
/// line there: the encoder keeps no stack while it writes (the documents without a throw pay
/// nothing for it), and its bytes name every frame of NCBI's stack. An object `{` is a SEQUENCE
/// or a CHOICE, whose last key is its member or variant frame (a member's frame closes before the
/// next member's key); the keys are written with `_` for each `-` (`write_key`), and an ASN.1
/// identifier has no `_`, so a key maps back to its name exactly. An array `[` is a container
/// frame, whose element frame opens at the end of line that starts each element (`next_element`)
/// and closes with the array. A string's bytes never hold an end of line, a quote or a bracket
/// unescaped (`write_encoded`). `wrapper_key`: the document's own object around the root
/// (`begin_document` outside a 15 document), whose one key is the root's type, no frame. What it
/// keeps is the frames open and the last string, not the bytes fed.
struct WrittenScan {
    stack: super::encoder::ObjectStack,
    open: Vec<Open>,
    wrapper_key: bool,
    quote: Quote,
    /// The bytes of the string being read, or just closed (a key's).
    string: Vec<u8>,
    /// The bytes fed (`JsonThrow::at`) and the ends of line among them.
    bytes: usize,
    lines: u64,
}

impl WrittenScan {
    fn new(wrapped: bool) -> Self {
        Self {
            stack: super::encoder::ObjectStack::default(),
            open: Vec::new(),
            wrapper_key: wrapped,
            quote: Quote::Out,
            string: Vec::new(),
            bytes: 0,
            lines: 0,
        }
    }

    /// The next bytes of the document, `written`, read on from where the bytes before them left
    /// the scan.
    #[cold]
    #[inline(never)]
    fn feed(&mut self, written: &[u8]) {
        self.bytes += written.len();
        self.lines += written.iter().filter(|&&byte| byte == b'\n').count() as u64;
        for &byte in written {
            match self.quote {
                Quote::In { escaped: true } => {
                    self.string.push(byte);
                    self.quote = Quote::In { escaped: false };
                    continue;
                }
                Quote::In { escaped: false } => {
                    match byte {
                        b'"' => self.quote = Quote::Closed,
                        b'\\' => {
                            self.string.push(byte);
                            self.quote = Quote::In { escaped: true };
                        }
                        _ => self.string.push(byte),
                    }
                    continue;
                }
                // A key is followed by the name separator `: `, a string value by `,`, an end of
                // line, `}` or `]`.
                Quote::Closed => {
                    self.quote = Quote::Out;
                    if byte == b':' {
                        self.key();
                        continue;
                    }
                }
                Quote::Out => {}
            }
            match byte {
                b'"' => {
                    self.string.clear();
                    self.quote = Quote::In { escaped: false };
                }
                b'{' => self.open.push(Open::Object { named: false }),
                b'}' => {
                    if let Some(Open::Object { named: true }) = self.open.pop() {
                        self.stack.pop();
                    }
                }
                b'[' => {
                    self.open.push(Open::Array);
                    self.stack.push_list();
                }
                b']' => {
                    self.open.pop();
                    self.stack.end_element();
                    self.stack.pop();
                }
                b'\n' => {
                    if matches!(self.open.last(), Some(Open::Array)) {
                        self.stack.element();
                    }
                }
                _ => {}
            }
        }
    }

    /// The string just closed is a key: the frame of its member or variant (`string`, each `_`
    /// a `-`) in place of the object's last.
    fn key(&mut self) {
        let Some(Open::Object { named }) = self.open.last_mut() else {
            return;
        };
        if std::mem::take(&mut self.wrapper_key) {
            return;
        }
        if *named {
            self.stack.pop();
        }
        let name: String = self
            .string
            .iter()
            .map(|&byte| if byte == b'_' { '-' } else { char::from(byte) })
            .collect();
        self.stack.push_named(&name);
        *named = true;
    }

    /// The throw `error` where the scan stands, in the document of type `root`.
    fn at_value(&mut self, root: &str, error: super::real::JsonDoubleError) -> JsonThrow {
        self.stack.set_root(root);
        JsonThrow {
            error,
            at: self.bytes,
            line: 1 + self.lines,
            trace: self.stack.stack_trace(),
            frames: self.stack.frame_names(false),
        }
    }
}

impl<'b> JsonEncoder<'b> {
    /// The error of a value that the JSON documents do not hold (`Encoder::null`, `utf8_str`,
    /// `delayed`).
    fn unwritten(&mut self, what: &'static str) {
        if self.error.is_none() {
            self.error = Some(SerialError::Unwritten(what));
        }
    }

    /// An encoder that appends a document to `out`.
    pub fn new(out: &'b mut Vec<u8>) -> Self {
        Self {
            indent: 0,
            block_start: false,
            array_element: false,
            error: None,
            start: out.len(),
            dropped: 0,
            drained: 0,
            fed_to: 0,
            fed_lines: 0,
            stack_head: Vec::new(),
            stack_from: None,
            root: String::new(),
            thrown: None,
            scan: None,
            out,
        }
    }

    /// An encoder that appends a document to `out` and scans the bytes that it hands on
    /// (`flush_to`, `drop_held`) for its throw at a NaN or an infinity (`WrittenScan`), which so
    /// needs no byte of the document kept: `report::serial::seqalign::json_throw`'s encoding,
    /// handed on as it is written. The other encoders scan nothing until they throw.
    pub(crate) fn scanning(out: &'b mut Vec<u8>) -> Self {
        let mut encoder = Self::new(out);
        encoder.scan = Some(Box::new(WrittenScan::new(true)));
        encoder
    }

    /// An encoder for one report of a 15 document (`CBlastOStreamJson`,
    /// blastxml2_format.cpp:816-831): `WriteFileHeader` is `IncIndentLevel` alone and `EndOfWrite`
    /// is `DecIndentLevel` and `PutEol`, so the report is the object `{` (members one level in)
    /// `\n  }` and an end of line, with no wrapper object around it.
    pub fn array_element(out: &'b mut Vec<u8>) -> Self {
        let mut encoder = Self::new(out);
        encoder.indent = 2;
        encoder.array_element = true;
        encoder
    }

    /// The throw of NCBI's stream at a NaN or an infinity, if any (`JsonThrow`; the error is then
    /// `SerialError::JsonDouble`).
    pub fn take_thrown(&mut self) -> Option<Box<JsonThrow>> {
        self.thrown.take()
    }

    /// The throw at a NaN or an infinity (`JsonThrow`) where the stream stands: NCBI's object
    /// stack there rebuilt from the document's bytes (`WrittenScan`), those handed on (`scanning`)
    /// and those held; for a report drained in parts (`keep_stack_head`, `drain_front`), from the
    /// head kept and the bytes held after the last drain's place, with the place and the line
    /// going on from the bytes drained.
    #[cold]
    #[inline(never)]
    fn throw(&mut self, error: super::real::JsonDoubleError) {
        let mut scan = self
            .scan
            .take()
            .unwrap_or_else(|| Box::new(WrittenScan::new(!self.array_element)));
        let held = &self.out[self.dropped + self.start..];
        let Some(from) = self.stack_from else {
            debug_assert_eq!(
                self.drained, 0,
                "only a document with a kept head is drained"
            );
            scan.feed(held);
            self.thrown = Some(Box::new(scan.at_value(&self.root, error)));
            return;
        };
        // A report drained in parts (`drain_front`; never a `scanning` encoder): the stack from
        // the head kept and the bytes held after the last drain's place, the place and the line
        // from the bytes drained and the ends of line that the caller's model counted.
        debug_assert!(self.drained + held.len() >= from && self.fed_to >= self.drained);
        scan.feed(&self.stack_head);
        scan.feed(&held[from - self.drained..]);
        let mut thrown = scan.at_value(&self.root, error);
        thrown.at = self.drained + held.len();
        thrown.line = 1
            + self.fed_lines
            + held[self.fed_to - self.drained..]
                .iter()
                .filter(|&&byte| byte == b'\n')
                .count() as u64;
        self.thrown = Some(Box::new(thrown));
    }

    /// The first `count` bytes held (`out` after `dropped`) handed on: those of the document
    /// scanned (`scanning`), and the document starting `count` bytes earlier in them.
    fn pass(&mut self, count: usize) {
        if let Some(scan) = self.scan.as_mut() {
            scan.feed(&self.out[self.dropped + self.start.min(count)..self.dropped + count]);
        }
        self.start = self.start.saturating_sub(count);
    }

    /// Keeps the bytes of the document so far as the head of NCBI's object stack for the bytes
    /// that `drain_front` drops later: called before the first element of the list between whose
    /// elements the document is drained (a report's `Hit`s), so that the head and the bytes held
    /// from the last drain's place give the stack that the whole document gives (an element's end
    /// of line, `,\n` or the first's `\n`, opens the same element frame, `ObjectStack::element`).
    pub fn keep_stack_head(&mut self) {
        debug_assert!(
            self.scan.is_none(),
            "a drained document is never a scanning one (its handed-on bytes are not scanned)"
        );
        let held = &self.out[self.dropped + self.start..];
        self.stack_head.clear();
        self.stack_head.extend_from_slice(held);
        self.stack_from = Some(self.drained + held.len());
    }

    /// Drops the first `count` bytes that the encoder holds of its document (`Encoder::held`): a
    /// report of outfmt 15 written in parts while it is made
    /// (`blast_xml2::framing::Xml2Document::report_part`) hands each part on and keeps the rest.
    /// Called between two elements of the list that `keep_stack_head` stood before (after a
    /// report's `Hit`), the place from which the bytes held continue the head's stack. The
    /// caller's model of NCBI's buffer (`out_buffer::PieceModel`, which reads every byte it is
    /// fed) was fed the first `fed` bytes held (`count` or more) and counts `fed_lines` ends of
    /// line in the document up to there: a throw's line goes on from it, so that no byte is read
    /// again here.
    pub fn drain_front(&mut self, count: usize, fed: usize, fed_lines: u64) {
        debug_assert!(count <= fed && fed <= self.written() - self.start);
        debug_assert!(
            count == 0 || self.stack_from.is_some(),
            "a drained document keeps its stack's head (keep_stack_head)"
        );
        if self.stack_from.is_some() {
            self.stack_from = Some(self.drained + self.written() - self.start);
        }
        (self.fed_to, self.fed_lines) = (self.drained + fed, fed_lines);
        let from = self.dropped + self.start;
        self.out.drain(from..from + count);
        self.drained += count;
    }

    /// The bytes of the document that the encoder holds, from the document's start (what
    /// `drain_front` drops and `keep_stack_head` keeps; `Encoder::held` holds the output's bytes
    /// before the document too, which `encoder::Traced` counts as foreign).
    pub fn document_held(&self) -> &[u8] {
        &self.out[self.dropped + self.start..]
    }

    /// The length of the output written so far (`XmlEncoder::written`), less the bytes that
    /// `drop_held` dropped.
    pub fn written(&self) -> usize {
        self.out.len() - self.dropped
    }

    /// `COStreamBuffer::PutEol` with its flag true (`asn_text::AsnTextEncoder::eol`).
    fn eol(&mut self) {
        self.out.push(b'\n');
        let indent = self.indent;
        self.out.resize(self.out.len() + indent, b' ');
    }

    /// NCBI reference (598d8ae6): c++/src/serial/objostrjson.cpp:811-818
    /// (`BeginValue` writes a skipped member's key, which only XML-like types have.)
    fn start_block(&mut self) {
        self.out.push(b'{');
        self.indent += 2;
        self.block_start = true;
    }

    /// NCBI reference (598d8ae6): c++/src/serial/objostrjson.cpp:820-827
    fn end_block(&mut self) {
        self.indent -= 2;
        self.eol();
        self.out.push(b'}');
        self.block_start = false;
    }

    /// NCBI reference (598d8ae6): c++/src/serial/objostrjson.cpp:829-838
    fn next_element(&mut self) {
        if self.block_start {
            self.block_start = false;
        } else {
            self.out.push(b',');
        }
        self.eol();
    }

    /// `x_WriteString`: the string in quotes, each byte through `WriteEncodedChar`, up to
    /// the first NUL byte (`*src`); a VisibleString is read as UTF-8 (`m_StringEncoding`),
    /// so a byte of 0x80 or more is copied.
    ///
    /// NCBI reference (598d8ae6): c++/src/serial/objostrjson.cpp:771-778
    /// NCBI reference (598d8ae6): c++/src/serial/objostrjson.cpp:756-769
    /// NCBI reference (598d8ae6): c++/src/serial/objostrjson.cpp:731-754
    /// (The table of upper-case hex digits, objostrjson.cpp:570.)
    fn write_string(&mut self, value: &[u8]) {
        self.out.push(b'"');
        self.write_encoded(value);
        self.out.push(b'"');
    }

    /// The bytes of `value` as `WriteEncodedChar` writes each, up to the first NUL byte (then
    /// `false`): the runs of bytes copied as they are go to `out` whole, the others escaped.
    fn write_encoded(&mut self, mut value: &[u8]) -> bool {
        const HEX: &[u8; 16] = b"0123456789ABCDEF";
        loop {
            let copied = value
                .iter()
                .position(|&byte| byte < 0x20 || byte == b'"' || byte == b'\\')
                .unwrap_or(value.len());
            self.out.extend_from_slice(&value[..copied]);
            let Some(&byte) = value.get(copied) else {
                return true;
            };
            match byte {
                0 => return false,
                b'"' => self.out.extend_from_slice(b"\\\""),
                b'\\' => self.out.extend_from_slice(b"\\\\"),
                byte => {
                    self.out.extend_from_slice(b"\\u00");
                    self.out.push(HEX[usize::from(byte >> 4)]);
                    self.out.push(HEX[usize::from(byte & 0xf)]);
                }
            }
            value = &value[copied + 1..];
        }
    }

    /// `WriteKey`: the key with every `-` replaced by `_` (`m_PreserveKeys` is false), written
    /// as a string (`x_WriteString`), then the name separator.
    ///
    /// NCBI reference (598d8ae6): c++/src/serial/objostrjson.cpp:780-788
    /// NCBI reference (598d8ae6): c++/src/serial/objostrjson.cpp:858-865
    fn write_key(&mut self, key: &str) {
        // `WrittenScan` maps the keys back to the names: an ASN.1 identifier (letters, digits
        // and hyphens) has no `_`.
        debug_assert!(
            key.bytes()
                .all(|byte| byte.is_ascii_alphanumeric() || byte == b'-'),
            "a JSON key that is not an ASN.1 identifier: {key:?}"
        );
        self.out.push(b'"');
        for (i, part) in key.as_bytes().split(|&byte| byte == b'-').enumerate() {
            if i > 0 {
                self.out.push(b'_');
            }
            if !self.write_encoded(part) {
                break;
            }
        }
        self.out.extend_from_slice(b"\": ");
    }
}

impl Encoder for JsonEncoder<'_> {
    const STREAM: Option<super::encoder::Stream> = Some(super::encoder::Stream::Json);

    /// `m_EnforceWritingDefaults` is set to `true` (the constructor, cited in the module).
    fn writes_defaults(&self) -> bool {
        true
    }

    /// The document so far (`Traced` follows NCBI's buffer over it).
    fn held(&self) -> &[u8] {
        &self.out[self.dropped..]
    }

    fn held_count(&self) -> usize {
        self.out.len() - self.dropped
    }

    /// Each end of line of a call is at the indentation that the call leaves: `end_block` and
    /// `end_list` lower it before their end of line, `start_block` and `begin_list` raise it
    /// before any (`variant`'s comes after its `{`), and `end_document`'s two are both at the
    /// lowered indentation.
    fn eol_indent(&self) -> Option<usize> {
        Some(self.indent)
    }

    fn drop_held(&mut self, count: usize) {
        self.pass(count);
        drop_front(self.out, 0, &mut self.dropped, count);
    }

    /// NCBI reference (598d8ae6): c++/src/serial/objostrjson.cpp:137-150
    fn begin_document(&mut self, type_name: &str) {
        self.root.clear();
        self.root.push_str(type_name);
        if self.array_element {
            return;
        }
        self.start_block();
        self.eol();
        self.write_key(type_name);
    }

    /// NCBI reference (598d8ae6): c++/src/serial/objostrjson.cpp:152-166
    fn end_document(&mut self) {
        if self.array_element {
            self.indent -= 2;
            self.eol();
            return;
        }
        self.end_block();
        self.eol();
    }

    /// NCBI reference (598d8ae6): c++/src/serial/objostrjson.cpp:473-479
    fn begin_sequence(&mut self, _type_name: &'static str) {
        self.start_block();
    }

    /// NCBI reference (598d8ae6): c++/src/serial/objostrjson.cpp:482-488
    fn end_sequence(&mut self) {
        self.end_block();
    }

    /// NCBI reference (598d8ae6): c++/src/serial/objostrjson.cpp:517-521
    /// NCBI reference (598d8ae6): c++/src/serial/objostrjson.cpp:715-719
    fn member(&mut self, name: &'static str, _tag: u8) {
        self.next_element();
        self.write_key(name);
    }

    fn end_member(&mut self) {}

    /// NCBI reference (598d8ae6): c++/src/serial/objostrjson.cpp:442-452
    /// NCBI reference (598d8ae6): c++/src/serial/objostrjson.cpp:840-847
    fn begin_list(&mut self, _set: bool) {
        self.out.push(b'[');
        self.indent += 2;
        self.block_start = true;
    }

    /// NCBI reference (598d8ae6): c++/src/serial/objostrjson.cpp:463-466
    fn element(&mut self) {
        self.next_element();
    }

    /// NCBI reference (598d8ae6): c++/src/serial/objostrjson.cpp:849-856
    fn end_list(&mut self) {
        self.indent -= 2;
        self.eol();
        self.out.push(b']');
        self.block_start = false;
    }

    /// A CHOICE is an object with one key, the variant's name.
    ///
    /// NCBI reference (598d8ae6): c++/src/serial/objostrjson.cpp:533-559
    fn variant(&mut self, _type_name: &'static str, name: &'static str, _tag: u8) {
        self.start_block();
        self.next_element();
        self.write_key(name);
    }

    /// NCBI reference (598d8ae6): c++/src/serial/objostrjson.cpp:541-547
    fn end_variant(&mut self) {
        self.end_block();
    }

    /// NCBI reference (598d8ae6): c++/src/serial/objostrjson.cpp:180-183
    fn int(&mut self, value: i32) {
        let mut digits = itoa_i32(value);
        self.out.extend_from_slice(digits.text());
    }

    /// `WriteInt8`: the decimal digits, as `WriteInt4`.
    fn big_int(&mut self, value: i64) {
        let mut digits = itoa_i64(value);
        self.out.extend_from_slice(digits.text());
    }

    /// An ENUMERATED value is its name as a string (not an INTEGER with named values).
    ///
    /// NCBI reference (598d8ae6): c++/src/serial/objostrjson.cpp:382-397
    fn enumerated(&mut self, name: &str, _value: i32) {
        self.write_string(name.as_bytes());
    }

    /// NCBI reference (598d8ae6): c++/src/serial/objostrjson.cpp:382-393
    fn named_int(&mut self, name: &str, _value: i32) {
        self.write_string(name.as_bytes());
    }

    /// NCBI reference (598d8ae6): c++/src/serial/objostrjson.cpp:168-171
    fn boolean(&mut self, value: bool) {
        self.out
            .extend_from_slice(if value { b"true" } else { b"false" });
    }

    /// NCBI reference (598d8ae6): c++/src/serial/objostrjson.cpp:232-236
    fn visible_str(&mut self, value: &[u8]) {
        self.write_string(value);
    }

    /// The JSON documents (outfmt 12, 13, 15) have no NULL, UTF8String or delayed member (the
    /// values of a PSSM file's members, `asn_types::write`).
    fn null(&mut self) {
        self.unwritten("a NULL value");
    }
    fn null_element(&mut self, _element_type: &str) {
        if self.error.is_none() {
            self.error = Some(SerialError::NullElement);
        }
    }
    fn utf8_str(&mut self, _value: &[u8]) {
        self.unwritten("a UTF8String");
    }
    /// The JSON stream copies no delay buffer (`data_format` is none): `asn_types::write`
    /// writes the member by its values.
    fn delayed(&mut self, _bytes: &[u8]) {
        unreachable!("no delay buffer is of the JSON stream's format")
    }
    fn unread_delayed(&mut self) {
        self.unwritten("a member read into a delay buffer");
    }

    /// The JSON documents (outfmt 12, 13, 15) have no OCTET STRING.
    fn octets_part(&mut self, value: &[u8], _at: usize) -> usize {
        if self.error.is_none() {
            self.error = Some(SerialError::OctetString);
        }
        value.len()
    }

    /// `WriteDouble2` of `data` with `DBL_DIG` (`real::write_json_double`), which raises an error
    /// for a NaN or an infinity: NCBI's throw there (`JsonThrow`), the first error of the document.
    fn real(&mut self, value: f64) {
        if let Err(error) = write_json_double(value, self.out) {
            if self.error.is_none() {
                self.error = Some(SerialError::JsonDouble(error));
                self.throw(error);
            }
        }
    }

    fn buffered(&self) -> usize {
        self.written()
    }

    /// The JSON stream never looks back at what it wrote: every byte is final, and all of them
    /// go (with what preceded the document in `out`).
    fn flush_to(&mut self, sink: &mut dyn std::io::Write, _all: bool) -> std::io::Result<()> {
        sink.write_all(&self.out[self.dropped..])?;
        self.pass(self.written());
        self.out.clear();
        self.dropped = 0;
        Ok(())
    }

    fn error(&self) -> Option<SerialError> {
        self.error
    }
}
