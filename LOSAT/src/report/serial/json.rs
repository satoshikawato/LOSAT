//! NCBI's JSON object stream (`CObjectOStreamJson`, outfmt 12) for the calls of `Encoder`.
//!
//! Each document is written by a new stream (`serialobject.cpp` `WriteObject`, see
//! `asn_text`), so the indentation starts at 0 for every document, and a document follows
//! the previous one without a separator.
//!
//! NCBI reference (598d8ae6): c++/src/serial/objostrjson.cpp:68-80
//! The members that BLAST sets are always written, DEFAULT ones too
//! (`m_EnforceWritingDefaults`), as the type writers do.

use super::asn_text::itoa_i32;
use super::encoder::{Encoder, SerialError};
use super::real::write_json_double;

/// The JSON encoder, appending one document to `out`.
pub struct JsonEncoder<'b> {
    out: &'b mut Vec<u8>,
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
    /// The document's type (`begin_document`), the root of NCBI's object stack, which its throw
    /// names (`JsonThrow`, `written_stack`).
    root: String,
    /// NCBI's throw at a NaN or an infinity (`real`), after which the stream writes nothing.
    thrown: Option<Box<JsonThrow>>,
    /// Bytes already dropped via `drop_held` (streamed `Traced` pass): when non-zero and no
    /// streaming scanner is attached, `throw` leaves `thrown` unset so the caller runs the
    /// streaming `json_throw` pass instead of scanning a truncated buffer.
    dropped: u64,
    /// Incremental stack/line/byte scanner enabled only by `JsonEncoder::scanning` (cold
    /// `json_throw` path) so throwing at a NaN/Inf in a deeply nested document uses O(depth)
    /// memory instead of buffering every byte from the start.
    scan: Option<Box<JsonStackScan>>,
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
    /// The exact 64-bit byte offset before the value (for streamed hand-on past 4 GiB on 32-bit targets).
    at_bytes: u64,
    /// `GetPosition()`: the stream's line (1 at its start and one more for each end of line).
    pub line: u64,
    /// `GetStackTrace()` (`encoder::object_stack_trace`).
    pub trace: String,
    /// `GetFrameName()` of each frame the exception leaves, from the root to the value.
    frames: Vec<String>,
}

impl JsonThrow {
    /// Exact 64-bit byte offset of the throw from the document's start.
    pub fn at_bytes(&self) -> u64 {
        self.at_bytes
    }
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
        let names: Vec<&str> = self.frames.iter().rev().map(String::as_str).collect();
        exception.add_frame_infos(&names);
        exception
    }
}

/// Incremental state machine rebuilding NCBI's object stack, line count, and byte offset from
/// JSON chunks (`JsonThrow`), identical across arbitrary chunk boundaries to scanning the whole
/// buffer at once.
enum ScanOpen {
    Object { named: bool },
    Array,
}

enum ScanState {
    Normal,
    InString { escaped: bool },
    AfterString,
}

struct JsonStackScan {
    stack: super::encoder::ObjectStack,
    open: Vec<ScanOpen>,
    wrapper_key: bool,
    state: ScanState,
    key: Vec<u8>,
    at: u64,
    line: u64,
}

impl JsonStackScan {
    fn new() -> Self {
        Self {
            stack: super::encoder::ObjectStack::default(),
            open: Vec::new(),
            wrapper_key: true,
            state: ScanState::Normal,
            key: Vec::new(),
            at: 0,
            line: 1,
        }
    }

    fn reset(&mut self, root: &str, wrapped: bool) {
        self.stack = super::encoder::ObjectStack::default();
        self.stack.set_root(root);
        self.open.clear();
        self.wrapper_key = wrapped;
        self.state = ScanState::Normal;
        self.key.clear();
        self.at = 0;
        self.line = 1;
    }

    #[cold]
    #[inline(never)]
    fn feed(&mut self, bytes: &[u8]) {
        self.at += bytes.len() as u64;
        for &byte in bytes {
            if byte == b'\n' {
                self.line += 1;
            }
            match self.state {
                ScanState::InString { escaped } => {
                    if escaped {
                        self.key.push(byte);
                        self.state = ScanState::InString { escaped: false };
                    } else if byte == b'\\' {
                        self.key.push(byte);
                        self.state = ScanState::InString { escaped: true };
                    } else if byte == b'"' {
                        self.state = ScanState::AfterString;
                    } else {
                        self.key.push(byte);
                    }
                    continue;
                }
                ScanState::AfterString => {
                    self.state = ScanState::Normal;
                    if byte == b':' {
                        if let Some(ScanOpen::Object { named }) = self.open.last_mut() {
                            if !std::mem::take(&mut self.wrapper_key) {
                                if *named {
                                    self.stack.pop();
                                }
                                let name: String = self
                                    .key
                                    .iter()
                                    .map(|&b| if b == b'_' { '-' } else { char::from(b) })
                                    .collect();
                                self.stack.push_named(&name);
                                *named = true;
                            }
                        }
                        self.key.clear();
                        continue;
                    }
                    self.key.clear();
                    // Fall through to process `byte` in Normal state.
                }
                ScanState::Normal => {}
            }
            match byte {
                b'"' => {
                    self.key.clear();
                    self.state = ScanState::InString { escaped: false };
                }
                b'{' => self.open.push(ScanOpen::Object { named: false }),
                b'}' => {
                    if let Some(ScanOpen::Object { named: true }) = self.open.pop() {
                        self.stack.pop();
                    }
                }
                b'[' => {
                    self.open.push(ScanOpen::Array);
                    self.stack.push_list();
                }
                b']' => {
                    self.open.pop();
                    self.stack.end_element();
                    self.stack.pop();
                }
                b'\n' => {
                    if matches!(self.open.last(), Some(ScanOpen::Array)) {
                        self.stack.element();
                    }
                }
                _ => {}
            }
        }
    }

    fn into_throw(self, error: super::real::JsonDoubleError) -> Box<JsonThrow> {
        Box::new(JsonThrow {
            error,
            at: self.at as usize,
            at_bytes: self.at,
            line: self.line,
            trace: self.stack.stack_trace(),
            frames: self.stack.frame_names(false),
        })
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
            root: String::new(),
            thrown: None,
            dropped: 0,
            scan: None,
            out,
        }
    }

    /// An encoder that incrementally tracks NCBI's object stack, line count, and byte offset
    /// across `flush_to` calls so a `JsonThrow` on a deeply nested document needs O(depth) memory.
    #[cold]
    #[inline(never)]
    pub(crate) fn scanning(out: &'b mut Vec<u8>) -> Self {
        let mut encoder = Self::new(out);
        encoder.scan = Some(Box::new(JsonStackScan::new()));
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
    /// stack there rebuilt from the document's bytes (`JsonStackScan`).
    #[cold]
    #[inline(never)]
    fn throw(&mut self, error: super::real::JsonDoubleError) {
        let held = &self.out[self.start..];
        if let Some(mut scan) = self.scan.take() {
            scan.feed(held);
            self.thrown = Some(scan.into_throw(error));
            return;
        }
        if self.dropped > 0 {
            return;
        }
        let mut scan = JsonStackScan::new();
        scan.reset(&self.root, !self.array_element);
        scan.feed(held);
        self.thrown = Some(scan.into_throw(error));
    }

    /// The length of the output written so far (`XmlEncoder::written`).
    pub fn written(&self) -> usize {
        self.out.len()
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
        // `written_stack` maps the keys back to the names: an ASN.1 identifier (letters, digits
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
        self.out
    }

    fn drop_held(&mut self, count: usize) {
        self.out.drain(..count);
        self.dropped += count as u64;
    }

    /// NCBI reference (598d8ae6): c++/src/serial/objostrjson.cpp:137-150
    fn begin_document(&mut self, type_name: &str) {
        self.root.clear();
        self.root.push_str(type_name);
        if let Some(scan) = self.scan.as_deref_mut() {
            scan.reset(type_name, !self.array_element);
        }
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
    fn begin_sequence(&mut self, _type_name: &str) {
        self.start_block();
    }

    /// NCBI reference (598d8ae6): c++/src/serial/objostrjson.cpp:482-488
    fn end_sequence(&mut self) {
        self.end_block();
    }

    /// NCBI reference (598d8ae6): c++/src/serial/objostrjson.cpp:517-521
    /// NCBI reference (598d8ae6): c++/src/serial/objostrjson.cpp:715-719
    fn member(&mut self, name: &str, _tag: u8) {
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
    fn variant(&mut self, _type_name: &str, name: &str, _tag: u8) {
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
        self.out.extend_from_slice(value.to_string().as_bytes());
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
    fn octets(&mut self, _value: &[u8]) {
        if self.error.is_none() {
            self.error = Some(SerialError::OctetString);
        }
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
        self.out.len()
    }

    /// The JSON stream never looks back at what it wrote: every byte is final, and all of them
    /// go (with what preceded the document in `out`).
    fn flush_to(&mut self, sink: &mut dyn std::io::Write, _all: bool) -> std::io::Result<()> {
        if let Some(scan) = self.scan.as_deref_mut() {
            scan.feed(&self.out[self.start..]);
            self.start = 0;
        }
        sink.write_all(self.out)?;
        self.out.clear();
        Ok(())
    }

    fn error(&self) -> Option<SerialError> {
        self.error
    }
}
