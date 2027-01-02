//! The output buffer of NCBI's object streams (`COStreamBuffer`) as `encoder::Traced` follows it:
//! which bytes of a document NCBI has written to its output stream when it posts a byte that it
//! replaced (`encoder::ReplacedChar`). NCBI's `cerr` is tied to `cout`, so with both in one file
//! (`2>&1`) each post follows exactly those bytes: `Traced` hands its sink the same bytes before
//! each post (`OutBuffer::written`).
//!
//! The buffer holds 4096 bytes at first. A call that puts `count` bytes (`Skip`, `Reserve`) and
//! does not fit first writes all the buffer but its last `back limit` bytes to the output
//! (`FlushBuffer` with `false`), then doubles the buffer until the call fits; a string of 1024
//! bytes or more goes through `Write`, which fills the buffer up and flushes it as often as it
//! needs without growing it; the end of a document writes everything (`EndOfWrite`). The back limit
//! is 80 for ASN.1 text (the string wrap inserts its end of line up to a line back), 1 for XML
//! (`BackChar` takes back the `>` of a tag) and 0 for ASN.1 binary.
//!
//! NCBI reference (598d8ae6): c++/src/util/strbuffer.cpp:46-52
//! NCBI reference (598d8ae6): c++/src/util/strbuffer.cpp:871-947
//! NCBI reference (598d8ae6): c++/include/util/strbuffer.inl:281-339
//! (`PutChar` is a `Skip` of 1; `PutEol` is a `Reserve` of 1 and the end of line, then `PutIndent`,
//! a `Skip` of the indentation; `PutInt4` and `PutInt8` are one `Skip` of the digits.)
//!
//! Each `Encoder` call of `Traced` gives the bytes that it wrote and what it wrote (`Piece`);
//! `OutBuffer::put` splits them into the buffer calls that NCBI's stream makes for them.

use crate::utils::byte_search::{
    count_byte, find, find_byte, find_first, find_two_bytes, leading_bytes,
};

/// NCBI's object streams whose buffer `Traced` follows.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Stream {
    /// `CObjectOStreamAsn`.
    AsnText,
    /// `CObjectOStreamAsnBinary`.
    AsnBinary,
    /// `CObjectOStreamXml`.
    Xml,
    /// `CObjectOStreamJson`.
    Json,
}

impl Stream {
    /// `COStreamBuffer::m_BackLimit` of the stream.
    ///
    /// NCBI reference (598d8ae6): c++/src/serial/objostrasn.cpp:64-69
    /// NCBI reference (598d8ae6): c++/src/serial/objostrxml.cpp:84-87
    /// (`CObjectOStreamAsnBinary` and `CObjectOStreamJson` set none: `m_BackLimit` is 0 in the
    /// `COStreamBuffer` constructor, util/strbuffer.cpp:783-796.)
    pub(crate) fn back_limit(self) -> usize {
        match self {
            Stream::AsnText => 80,
            Stream::Xml => 1,
            Stream::AsnBinary | Stream::Json => 0,
        }
    }

    /// Whether a call of `piece` on the stream may change the byte before its own bytes: XML's
    /// value attribute takes back the `>` before it (`OpenTagEndBack`), and ASN.1 text's string
    /// wrap (`asn_text`'s `put_eol_at_word_end`) moves its end of line back over the `"`s before
    /// its place, which can be the byte before the string's opening `"`. No other call of an
    /// encoder changes a byte that it did not write (`encoder::Traced`'s `start`).
    #[inline(always)]
    pub(super) const fn changes_byte_before(self, piece: Piece) -> bool {
        matches!(
            (self, piece),
            (Stream::AsnText, Piece::Str) | (Stream::Xml, Piece::Bool | Piece::Enum)
        )
    }

    /// Whether the stream writes `#` for the byte `byte` of a VisibleString and posts it
    /// (`ReplaceVisibleChar` with `eFNP_ReplaceAndWarn`, `encoder::ReplacedChar`): the one rule
    /// that the encoders (`write_string` of `asn_text` and `asn_ber`; `xml`'s match arms, which
    /// a test holds to it) read. Text and binary: a byte outside
    /// `' '..='~'` (`GoodVisibleChar`); XML: a control byte other than NUL, TAB, LF and CR
    /// (`BAD_CHAR`, with NCBI's signed `char`: no byte from 0x80 on).
    ///
    /// NCBI reference (598d8ae6): c++/include/serial/impl/objistr.inl:455-459
    /// NCBI reference (598d8ae6): c++/src/serial/objostrxml.cpp:548-550
    #[inline(always)]
    pub const fn replaces(self, byte: u8) -> bool {
        match self {
            Stream::AsnText | Stream::AsnBinary => !matches!(byte, 0x20..=0x7e),
            Stream::Xml => matches!(byte, 0x01..=0x08 | 0x0b | 0x0c | 0x0e..=0x1f),
            // The JSON stream escapes a control byte (`\u00XX`) and writes the others.
            Stream::Json => false,
        }
    }
}

/// What one `Encoder` call wrote, which decides NCBI's buffer calls for its bytes.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum Piece {
    /// `WriteFileHeader`.
    Header,
    /// Brackets, separators, member and variant names, tags, ends of line and indentation.
    Markup,
    /// `WriteInt4` / `WriteInt8`, after the markup that opens it.
    Number,
    /// `WriteDouble`.
    Real,
    /// `WriteBool` and `WriteNull`: `PutString` of `TRUE`, `FALSE` or `NULL`.
    Bool,
    /// `WriteEnum` (an ENUMERATED value or an INTEGER with named values).
    Enum,
    /// `WriteString` / `WriteStringStore`.
    Str,
    /// A part of an OCTET STRING (`Encoder::octets_part`): with `BeginBytes` in the first,
    /// `WriteBytes` of the part's bytes, with `EndBytes` in the last. The calls of the parts are
    /// those of the string written whole.
    Octets { first: bool, last: bool },
    /// The text of a delay buffer (`Encoder::delayed`), copied with
    /// `COStreamBuffer::Write` of a `CByteSourceReader`.
    Raw,
    /// `EndOfWrite` and the separator.
    End,
}

/// One write of NCBI's object-stream output buffer (`COStreamBuffer::FlushBuffer`) to its
/// underlying stream: `size` bytes written, leaving `leave` bytes in the buffer (`m_BackLimit`
/// for an interior partial flush, `0` for `EndOfWrite` and the ASN.1 text separator).
///
/// NCBI reference (598d8ae6): c++/src/util/strbuffer.cpp:880-898
/// NCBI reference (598d8ae6): c++/src/serial/objostr.cpp:1138-1148
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct BufferPiece {
    pub size: usize,
    pub leave: usize,
    /// When NCBI's `FlushBuffer` with `false` runs inside a constructed `CObjectOStream::ByteBlock`
    /// (`WriteBytes` or `EndBytes`), stack unwinding runs `~ByteBlock()` -> `Unended` ->
    /// `InGoodState` -> `SetFailFlags` while `CObjectOStreamAsn` and its object stack are still
    /// alive, posting `line N: <trace>: write fault` instead of `~CObjectOStream::Close`'s
    /// `byte P: stack is empty: write fault`.
    pub byte_block_trace: Option<String>,
    /// In a byte block, the ends of line of the document before it that NCBI's line count does
    /// not count (those of a delay buffer's or a string's bytes, `Encoder::raw_eols`): the
    /// post's line leaves them out (`ostream::write_fault_post`). 0 outside a byte block.
    pub raw_eols: u64,
}

impl BufferPiece {
    // NCBI reference (598d8ae6): c++/src/util/strbuffer.cpp:880-898
    /// Creates a `BufferPiece` outside any active `CObjectOStream::ByteBlock`.
    pub fn new(size: usize, leave: usize) -> Self {
        Self {
            size,
            leave,
            byte_block_trace: None,
            raw_eols: 0,
        }
    }
}

/// The receiver of a pass over an object that NCBI's stream writes (`ostream::ObjectPieces`): the
/// writes of NCBI's buffer of it (`piece`, each before its bytes), its bytes in order (`Write`),
/// and where NCBI's JSON stream threw at a NaN or an infinity, the end of the object (`cut`).
pub trait PassSink: std::io::Write {
    /// The object's next write of NCBI's buffer, given before its bytes.
    fn piece(&mut self, piece: &BufferPiece);
    // NCBI reference (598d8ae6): c++/src/serial/objostr.cpp:522-530
    /// After the pass: the object ends at `at`, where NCBI's JSON stream threw (its bytes are those
    /// before the value): a write that ends after it was not made, and no byte after it is the
    /// object's.
    fn cut(&mut self, at: u64);
}

/// What a `FailedWindow` keeps.
enum Keep<'f> {
    /// The first piece for which the function holds, given each piece's size in order.
    Failed(&'f mut dyn FnMut(usize) -> bool),
    /// Every byte.
    Whole,
    /// The bytes after the last piece that ends at or before the bound.
    Tail(u64),
}

/// What NCBI's `Close` writes again of an object whose write failed (`ostream::ObjectPieces`),
/// taken from its pieces and its bytes as they come (`PassSink`): the bytes of the first piece
/// for which `fails` holds and those that its write left in the buffer (`BufferPiece::leave`,
/// `new`), every byte of the object (`whole`), or the bytes that NCBI's buffer holds where its
/// JSON stream threw (`tail`). It keeps no other byte and no piece, so that a second encoding of
/// an object of any size passes through it with little memory.
pub struct FailedWindow<'f> {
    keep: Keep<'f>,
    /// The bytes of the object's pieces given so far.
    next: u64,
    /// The bytes kept, from the object's start: `(from, to, end)`, `end` the end of the piece that
    /// failed (`from` for `whole` and `tail`).
    kept: Option<(u64, u64, u64)>,
    /// The object's bytes written so far.
    written: u64,
    bytes: Vec<u8>,
}

impl<'f> FailedWindow<'f> {
    fn of(keep: Keep<'f>, kept: Option<(u64, u64, u64)>) -> Self {
        Self {
            keep,
            next: 0,
            kept,
            written: 0,
            bytes: Vec::new(),
        }
    }

    /// The window of the first piece for which `fails` holds.
    pub fn new(fails: &'f mut dyn FnMut(usize) -> bool) -> Self {
        Self::of(Keep::Failed(fails), None)
    }

    /// The window of every byte of the object.
    pub fn whole() -> Self {
        Self::of(Keep::Whole, Some((0, u64::MAX, 0)))
    }

    // NCBI reference (598d8ae6): c++/src/serial/objostr.cpp:522-530
    /// The window of the bytes before `at` that follow the last piece ending at or before it: what
    /// NCBI's buffer holds where its JSON stream threw at `at` (`ThrowError1`'s `DefaultFlush`).
    pub fn tail(at: u64) -> Self {
        Self::of(Keep::Tail(at), Some((0, at, 0)))
    }

    /// The bytes kept, or `None` where `fails` held for no piece.
    pub fn into_bytes(self) -> Option<Vec<u8>> {
        self.kept.map(|_| self.bytes)
    }
}

impl PassSink for FailedWindow<'_> {
    fn piece(&mut self, piece: &BufferPiece) {
        let from = self.next;
        let end = from + piece.size as u64;
        match &mut self.keep {
            Keep::Failed(fails) => {
                if self.kept.is_none() {
                    self.next = end;
                    if fails(piece.size) {
                        self.kept = Some((from, end + piece.leave as u64, end));
                    }
                }
            }
            Keep::Whole => {}
            Keep::Tail(at) => {
                self.next = end;
                if end <= *at {
                    // The bytes before the piece's end are no longer the tail's.
                    let drop = (end - from).min(self.bytes.len() as u64) as usize;
                    self.bytes.drain(..drop);
                    self.kept = Some((end, *at, end));
                }
            }
        }
    }

    fn cut(&mut self, at: u64) {
        match self.kept {
            Some((_, _, end)) if end > at => {
                self.kept = None;
                self.bytes.clear();
            }
            Some((from, to, end)) => {
                self.kept = Some((from, to.min(at), end));
                self.bytes
                    .truncate(to.min(at).saturating_sub(from) as usize);
            }
            None => {}
        }
    }
}

impl std::io::Write for FailedWindow<'_> {
    fn write(&mut self, buf: &[u8]) -> std::io::Result<usize> {
        let start = self.written;
        self.written += buf.len() as u64;
        if let Some((from, to, _)) = self.kept {
            let first = from.max(start).min(self.written);
            let last = to.min(self.written).max(first);
            self.bytes
                .extend_from_slice(&buf[(first - start) as usize..(last - start) as usize]);
        }
        Ok(buf.len())
    }

    fn flush(&mut self) -> std::io::Result<()> {
        Ok(())
    }
}

/// Every piece and byte of a pass, held (`PassSink`; for the tests): NCBI's pieces of an object
/// and its bytes, as `ostream::HeldPieces` takes them, and the most bytes that the pass held:
/// those of the pieces it gave and had not handed on yet, or those of one write.
#[cfg(test)]
#[derive(Default)]
pub(crate) struct HeldPass {
    pub(crate) pieces: Vec<BufferPiece>,
    pub(crate) bytes: Vec<u8>,
    pub(crate) most: usize,
    /// The bytes of the pieces given.
    given: usize,
}

#[cfg(test)]
impl PassSink for HeldPass {
    fn piece(&mut self, piece: &BufferPiece) {
        self.pieces.push(piece.clone());
        self.given += piece.size;
        self.most = self.most.max(self.given.saturating_sub(self.bytes.len()));
    }

    fn cut(&mut self, at: u64) {
        let mut end = 0;
        self.pieces.retain(|piece| {
            end += piece.size as u64;
            end <= at
        });
        self.given = self.pieces.iter().map(|piece| piece.size).sum();
        self.bytes.truncate(at as usize);
    }
}

#[cfg(test)]
impl std::io::Write for HeldPass {
    fn write(&mut self, buf: &[u8]) -> std::io::Result<usize> {
        self.most = self.most.max(buf.len());
        self.bytes.extend_from_slice(buf);
        Ok(buf.len())
    }

    fn flush(&mut self) -> std::io::Result<()> {
        Ok(())
    }
}

/// NCBI's buffer of one document (each document has a stream of its own,
/// `serialobject.cpp` `WriteObject`).
#[derive(Clone, Debug)]
pub(super) struct OutBuffer {
    stream: Stream,
    /// `m_BufferEnd` less `m_Buffer`.
    capacity: usize,
    /// `GetUsedSpace()`.
    used: usize,
    /// The bytes of the document written to the output (`m_BufferPos`).
    written: u64,
    /// Each write of the buffer to the output (the `write` of `m_Output` with `count` bytes of
    /// `m_Buffer`), in order, together with the bytes left behind in the buffer (`leave`): NCBI's
    /// insertions of the document into its output stream (`pieces`).
    pieces: Vec<BufferPiece>,
    /// Start index in `pieces` of pieces pushed inside a constructed `CObjectOStream::ByteBlock`
    /// during the most recent `put` call (`usize::MAX` when none).
    byte_block_from: usize,
    /// The stream's position at the first of them (`first_write`).
    first_write: Option<u64>,
}

impl OutBuffer {
    pub(super) fn new(stream: Stream) -> Self {
        Self {
            stream,
            capacity: 4096,
            used: 0,
            written: 0,
            pieces: Vec::new(),
            byte_block_from: usize::MAX,
            first_write: None,
        }
    }

    /// The writes of the buffer to its output so far (`FlushBuffer`, `EndOfWrite`), each one
    /// insertion of NCBI's into the output stream with the bytes left behind in the buffer.
    pub(super) fn pieces(&self) -> &[BufferPiece] {
        &self.pieces
    }

    // No NCBI counterpart: mutable slice access so `Traced::follow` can attach the live stack
    // trace to pieces flushed inside a constructed `CObjectOStream::ByteBlock`.
    pub(super) fn pieces_mut(&mut self) -> &mut [BufferPiece] {
        &mut self.pieces
    }

    // No NCBI counterpart: index of the first piece pushed inside a constructed `ByteBlock`
    // during the last `put` call (`usize::MAX` when none).
    pub(super) fn byte_block_from(&self) -> usize {
        self.byte_block_from
    }

    // NCBI reference (598d8ae6): c++/src/util/strbuffer.cpp:880-898
    /// Drops the first `count` pieces already written to the underlying stream, keeping
    /// `byte_block_from` aligned with the remaining slice so streaming documents use bounded
    /// memory.
    pub(super) fn drop_pieces(&mut self, count: usize) {
        if count == 0 {
            return;
        }
        self.pieces.drain(..count);
        if self.byte_block_from != usize::MAX {
            self.byte_block_from = self.byte_block_from.saturating_sub(count);
        }
    }

    /// `drop_pieces`, handing the pieces dropped on (a document written in parts,
    /// `PieceModel::take_pieces`).
    pub(super) fn take_pieces(&mut self, count: usize) -> Vec<BufferPiece> {
        let rest = self.pieces.split_off(count);
        if self.byte_block_from != usize::MAX {
            self.byte_block_from = self.byte_block_from.saturating_sub(count);
        }
        std::mem::replace(&mut self.pieces, rest)
    }

    /// The bytes of the document that NCBI has written to its output.
    pub(super) fn written(&self) -> u64 {
        self.written
    }

    /// `EndOfWrite`'s `FlushBuffer()`: the buffer is written whole.
    fn end_of_write(&mut self) {
        if self.used > 0 {
            self.note_first_write(self.used);
            self.pieces.push(BufferPiece::new(self.used, 0));
        }
        self.written += self.used as u64;
        self.used = 0;
    }

    /// Notes the stream's position at the buffer's first write to its output (`GetStreamPos` at
    /// that `FlushBuffer`: the bytes put into the buffer by then, `used`).
    fn note_first_write(&mut self, used: usize) {
        if self.first_write.is_none() {
            self.first_write = Some(self.written + used as u64);
        }
    }

    /// The stream's position at the buffer's first write to its output: where NCBI posts the
    /// write fault of a document written into a failed stream (`archive::writer`'s error archive).
    pub(super) fn first_write(&self) -> Option<u64> {
        self.first_write
    }

    /// `FlushBuffer` with `false`.
    fn flush_buffer(&mut self) {
        let leave = self.stream.back_limit();
        if self.used < leave {
            return;
        }
        let count = self.used - leave;
        if count > 0 {
            self.note_first_write(self.used);
            self.pieces.push(BufferPiece::new(count, leave));
        }
        self.written += count as u64;
        self.used = leave;
    }

    /// `Skip(count)`, or `Reserve(count)` and `count` bytes.
    fn skip(&mut self, count: usize) {
        if self.used + count > self.capacity {
            // `DoReserve`.
            self.flush_buffer();
            while self.capacity < self.used + count {
                self.capacity *= 2;
            }
        }
        self.used += count;
    }

    /// `count` calls of `Skip(1)` (`PutChar`).
    fn skip_ones(&mut self, mut count: usize) {
        while count > 0 {
            if self.used == self.capacity {
                self.skip(1);
                count -= 1;
                continue;
            }
            let room = (self.capacity - self.used).min(count);
            self.used += room;
            count -= room;
        }
    }

    /// `PutString` of a string and its `length`: `Skip` below 1024 bytes, `Write` from 1024.
    ///
    /// NCBI reference (598d8ae6): c++/src/util/strbuffer.cpp:1143-1161
    fn put_string(&mut self, length: usize) {
        if length < 1024 {
            self.skip(length);
        } else {
            self.write_bytes(length);
        }
    }

    /// `Write` of `length` bytes: the buffer filled up, and flushed where it is full and more bytes
    /// come, without growing it. The bytes of one `Write` counted in parts give the same writes.
    ///
    /// NCBI reference (598d8ae6): c++/src/util/strbuffer.cpp:1143-1161
    fn write_bytes(&mut self, mut length: usize) {
        while length > 0 {
            if self.capacity == self.used {
                self.flush_buffer();
            }
            let available = self.capacity - self.used;
            if available >= length {
                break;
            }
            self.used += available;
            length -= available;
        }
        self.used += length;
    }

    /// `Write` of a `CByteSourceReader`, `length` bytes: the buffer filled up and flushed whenever
    /// it is full, without growing it, and flushed once more when the bytes end exactly at its end
    /// (the reader's last `Read` finds no room first).
    ///
    /// NCBI reference (598d8ae6): c++/src/util/strbuffer.cpp:1164-1182
    /// (The reader of a delay buffer reads at most one of its chunks per call: the buffer fills
    /// and flushes at the same bytes.)
    fn write_reader(&mut self, mut length: usize) {
        loop {
            if self.used == self.capacity {
                self.flush_buffer();
            }
            let count = (self.capacity - self.used).min(length);
            if count == 0 {
                return;
            }
            self.used += count;
            length -= count;
        }
    }

    /// `BackChar`: the stream takes its last byte back (XML's `OpenTagEndBack`).
    fn back_char(&mut self) {
        self.used -= 1;
    }

    /// The buffer calls of one `Encoder` call that wrote `bytes` (`piece`). `posts` are the
    /// offsets in `bytes` at which NCBI posts a replaced byte (before the byte's `#`); `written`
    /// gets `written()` at each of them. The end of a document writes everything (the ASN.1
    /// text separator after it, objostrasn.cpp:941-945). `eol_indent` is the indentation after
    /// every end of line of the markup in `bytes` (`Encoder::eol_indent`), `None` to count it.
    ///
    /// A call whose bytes end before the end of the buffer's room makes no write: NCBI's buffer
    /// writes to its output only in `DoReserve` (a `Skip` or `Reserve` that does not fit), in a
    /// `PutChar` or `Write` at a full buffer, and in the reader's last `Read` when the bytes end
    /// exactly at the buffer's end (`write_reader`), and the calls of every piece of this model
    /// but those of `puts_its_bytes` put no more than the call's bytes at any point. Such a call
    /// adds its bytes, and its calls one by one (`put_calls`) would give the same buffer.
    ///
    /// NCBI reference (598d8ae6): c++/src/serial/objostr.cpp:559-564
    /// NCBI reference (598d8ae6): c++/src/util/strbuffer.cpp:871-947
    #[inline]
    pub(super) fn put(
        &mut self,
        piece: Piece,
        bytes: &[u8],
        eol_indent: Option<usize>,
        posts: &[usize],
        written: &mut Vec<u64>,
    ) {
        self.byte_block_from = usize::MAX;
        if !(posts.is_empty() && self.add_in_room(piece, bytes.len(), || bytes)) {
            self.put_calls(piece, bytes, eol_indent, posts, written);
        }
    }

    /// `put` of a call without posts whose `count` bytes end before the end of the buffer's room:
    /// adds them and says so. `put`'s first test, which `encoder::Traced` makes itself before it
    /// calls `put`: such a call writes no piece, so `byte_block_from` (read only after a `put`)
    /// stays. The room needs only the count; the bytes (`bytes`) are read under debug_assertions,
    /// for the guard (`check_room`).
    #[inline(always)]
    pub(super) fn add_in_room<'b>(
        &mut self,
        piece: Piece,
        count: usize,
        bytes: impl FnOnce() -> &'b [u8],
    ) -> bool {
        if self.used + count < self.capacity && Self::puts_its_bytes(self.stream, piece) {
            #[cfg(debug_assertions)]
            {
                let bytes = bytes();
                debug_assert_eq!(bytes.len(), count, "the count differs from the bytes");
                self.check_room(piece, bytes);
            }
            #[cfg(not(debug_assertions))]
            let _ = bytes;
            self.used += count;
            return true;
        }
        false
    }

    /// Whether the calls of `piece` on `stream` put exactly the bytes of the `Encoder` call: all
    /// but the end of a document (`EndOfWrite`), and on the XML stream the value attribute
    /// (`OpenTagEndBack` takes a byte back, which the bytes of the call may hold again) and the
    /// text of a delay buffer (of which the model counts only the leading tags).
    #[inline(always)]
    fn puts_its_bytes(stream: Stream, piece: Piece) -> bool {
        !matches!(
            (stream, piece),
            (_, Piece::End) | (Stream::Xml, Piece::Raw | Piece::Bool | Piece::Enum)
        )
    }

    /// The guard of `put`'s room check: the calls one by one on a copy of the buffer without its
    /// writes make no write, leave the capacity and put exactly the call's bytes.
    #[cfg(debug_assertions)]
    fn check_room(&self, piece: Piece, bytes: &[u8]) {
        let mut calls = OutBuffer {
            pieces: Vec::new(),
            ..*self
        };
        calls.put_calls(piece, bytes, None, &[], &mut Vec::new());
        assert!(
            calls.pieces.is_empty()
                && calls.written == self.written
                && calls.capacity == self.capacity
                && calls.used == self.used + bytes.len(),
            "{:?} {piece:?} of {} bytes at {} of {}: the calls give {} used, {} written, {} pieces",
            self.stream,
            bytes.len(),
            self.used,
            self.capacity,
            calls.used,
            calls.written,
            calls.pieces.len()
        );
    }

    /// `put`'s calls one by one.
    #[inline(never)]
    fn put_calls(
        &mut self,
        piece: Piece,
        bytes: &[u8],
        eol_indent: Option<usize>,
        posts: &[usize],
        written: &mut Vec<u64>,
    ) {
        if piece == Piece::End && self.stream == Stream::Json {
            // `EndBlock` and `PutEol`, then `EndOfWrite`'s `FlushBuffer()`.
            self.json_markup(bytes, eol_indent);
            if self.used > 0 {
                self.pieces.push(BufferPiece::new(self.used, 0));
            }
            self.written += self.used as u64;
            self.used = 0;
            return;
        }
        if piece == Piece::End && self.stream == Stream::AsnText {
            // NCBI reference (598d8ae6): c++/src/serial/objostrasn.cpp:941-945
            // `EndOfWrite`'s `FlushBuffer()` writes the document, then the auto-separator (`\n`,
            // objostrasn.cpp:70-71) is a write of its own.
            self.end_of_write();
            self.used = bytes.len();
            self.end_of_write();
            return;
        }
        if piece == Piece::End {
            let count = self.used + bytes.len();
            if count > 0 {
                self.note_first_write(count);
                self.pieces.push(BufferPiece::new(count, 0));
            }
            self.written += count as u64;
            self.used = 0;
            return;
        }
        // A call that wrote nothing (a value that the stream refused, `SerialError`) made no
        // buffer call.
        if bytes.is_empty() {
            return;
        }
        match self.stream {
            Stream::AsnText => self.asn_text(piece, bytes, eol_indent, posts, written),
            Stream::AsnBinary => self.asn_binary(piece, bytes, posts, written),
            Stream::Xml => self.xml(piece, bytes, posts, written),
            Stream::Json => self.json(piece, bytes, eol_indent),
        }
    }

    /// The calls of `CObjectOStreamJson` (objostrjson.cpp): `PutChar` of each bracket, comma,
    /// colon and space and of each byte of a key or string (`x_WriteString`, `WriteEncodedChar`),
    /// `PutString` of an escape and of a keyword value (a number, `true`, `false`,
    /// `WriteKeywordValue`), `PutEol` (`Reserve` of one byte) and the indentation (`Skip`).
    ///
    /// NCBI reference (598d8ae6): c++/src/serial/objostrjson.cpp:797-809
    /// (`x_WriteString`, `WriteEscapedChar` and `NameSeparator` are quoted at
    /// `json::JsonEncoder`.)
    fn json(&mut self, piece: Piece, bytes: &[u8], eol_indent: Option<usize>) {
        match piece {
            Piece::Header | Piece::Markup | Piece::End => self.json_markup(bytes, eol_indent),
            Piece::Str | Piece::Enum if bytes.first() == Some(&b'"') => {
                self.json_string(bytes);
            }
            Piece::Number | Piece::Real | Piece::Bool | Piece::Enum => self.put_string(bytes.len()),
            Piece::Str | Piece::Octets { .. } | Piece::Raw => self.skip_ones(bytes.len()),
        }
    }

    /// JSON markup: an end of line and its indentation (`eol_indent`, else counted), a key in
    /// quotes, and single bytes.
    fn json_markup(&mut self, bytes: &[u8], eol_indent: Option<usize>) {
        let mut i = 0;
        while i < bytes.len() {
            match bytes[i] {
                b'\n' => {
                    self.skip(1);
                    i += 1;
                    let indent = indentation(&bytes[i..], eol_indent);
                    self.skip(indent);
                    i += indent;
                }
                b'"' => i += self.json_string(&bytes[i..]),
                _ => {
                    self.skip(1);
                    i += 1;
                }
            }
        }
    }

    /// A string in quotes at the start of `bytes` (`x_WriteString`): its bytes written. Each
    /// byte other than a quote or an escape is a `PutChar` (a run of them `skip_ones`).
    fn json_string(&mut self, bytes: &[u8]) -> usize {
        self.skip(1);
        let mut i = 1;
        while i < bytes.len() {
            let run = find_two_bytes(&bytes[i..], b'"', b'\\').unwrap_or(bytes.len() - i);
            self.skip_ones(run);
            i += run;
            match bytes.get(i) {
                Some(b'"') => {
                    self.skip(1);
                    return i + 1;
                }
                Some(b'\\') if bytes.get(i + 1) == Some(&b'u') => {
                    // `PutString` of the escape's first four characters (`\u00`), then a
                    // `PutChar` for each of its two hex digits.
                    self.skip(4);
                    self.skip(1);
                    self.skip(1);
                    i += 6;
                }
                Some(_) => {
                    self.skip(2);
                    i += 2;
                }
                None => {}
            }
        }
        i
    }

    /// The calls of `CObjectOStreamAsn` (objostrasn.cpp).
    fn asn_text(
        &mut self,
        piece: Piece,
        bytes: &[u8],
        eol_indent: Option<usize>,
        posts: &[usize],
        written: &mut Vec<u64>,
    ) {
        match piece {
            // `WriteId` of the type name and `PutString` of `" ::= "` (objostrasn.cpp:105-111).
            Piece::Header => {
                let name = bytes.len().saturating_sub(5);
                self.skip(name);
                self.skip(bytes.len() - name);
            }
            Piece::Markup => self.asn_text_markup(bytes, eol_indent),
            // `PutInt4`, `PutInt8`, `PutString` of `"TRUE"`, `PutString` of `"NULL"`.
            Piece::Number | Piece::Bool => self.skip(bytes.len()),
            Piece::Raw => self.write_reader(bytes.len()),
            // `PutChar` of the lower-cased `name[0]` and `PutString` of `name` from its second byte
            // (objostrasn.cpp:113-127).
            Piece::Enum => {
                self.skip(1);
                self.skip(bytes.len() - 1);
            }
            Piece::Real => self.asn_text_real(bytes),
            // `WriteString` puts each byte with `PutChar`, after `WrapAt` at 78 with `true` (an end
            // of line inserted with `Reserve` of 1); a doubled `"` is a `PutChar` of its own
            // (objostrasn.cpp:413-444). Every call puts one byte, so the encoder's bytes before a
            // post count NCBI's calls before it.
            Piece::Str => self.ones_with_posts(bytes.len(), posts, written),
            // NCBI reference (598d8ae6): c++/src/serial/objostrasn.cpp:868-895
            // NCBI reference (598d8ae6): c++/include/serial/impl/objostr.inl:285-289
            // NCBI reference (598d8ae6): c++/src/serial/objostr.cpp:1128-1148
            // `BeginBytes` writes the opening single quote inside `ByteBlock`'s constructor (so a
            // flush there does not invoke `~ByteBlock`); `WriteBytes` (`WrapAt` at 78 with `false`
            // and two `PutChar`s per byte) and `EndBytes` (`WrapAt` and `PutString` of `"'H"`) run
            // inside the constructed `ByteBlock`.
            Piece::Octets { first, last } => {
                let opening = usize::from(first);
                let closing = if last { 2 } else { 0 };
                self.skip(opening);
                self.byte_block_from = self.pieces.len();
                self.skip_ones(bytes.len() - opening - closing);
                self.skip(closing);
            }
            Piece::End => {}
        }
    }

    /// The markup of ASN.1 text: `PutChar` of `,` `{` `}` and of the space after a name,
    /// `PutEol` (an end of line, then a `Skip` of the indentation), `PutString` of a member or
    /// variant name (`NextElement`, `StartBlock`, `EndBlock`, `WriteMemberId`,
    /// objostrasn.cpp:539-561, 646-667). The indentation is `eol_indent`, else counted.
    fn asn_text_markup(&mut self, bytes: &[u8], eol_indent: Option<usize>) {
        let mut i = 0;
        while i < bytes.len() {
            match bytes[i] {
                b'\n' => {
                    self.skip(1);
                    i += 1;
                    let indent = indentation(&bytes[i..], eol_indent);
                    self.skip(indent);
                    i += indent;
                }
                b',' | b'{' | b'}' | b' ' => {
                    self.skip(1);
                    i += 1;
                }
                _ => {
                    let name = bytes[i..]
                        .iter()
                        .take_while(|&&b| !matches!(b, b' ' | b'\n' | b',' | b'{' | b'}'))
                        .count();
                    self.skip(name);
                    i += name;
                }
            }
        }
    }

    /// `CObjectOStreamAsn::WriteDouble2` with `m_FastWriteDouble` (the default): `PutString`
    /// of `{ `, of the sign, of the digits and of `, 10, `, `PutInt4` of the exponent,
    /// `PutString` of `" }"`; zero, a NaN and an infinity are one `PutString`.
    ///
    /// NCBI reference (598d8ae6): c++/src/serial/objostrasn.cpp:198-222
    fn asn_text_real(&mut self, bytes: &[u8]) {
        if !bytes.starts_with(b"{ ") || bytes == b"{ 0, 10, 0 }" || bytes == b"{ -0, 10, 0 }" {
            self.skip(bytes.len());
            return;
        }
        self.skip(2);
        let mut i = 2;
        if bytes.get(i) == Some(&b'-') {
            self.skip(1);
            i += 1;
        }
        let digits = bytes[i..].iter().take_while(|&&b| b != b',').count();
        self.skip(digits);
        i += digits;
        self.skip(6);
        i += 6;
        let exponent = bytes[i..].iter().take_while(|&&b| b != b' ').count();
        self.skip(exponent);
        self.skip(2);
    }

    /// `count` calls of `PutChar`, with the posts after `posts[k]` of them.
    fn ones_with_posts(&mut self, count: usize, posts: &[usize], written: &mut Vec<u64>) {
        let mut done = 0;
        for &at in posts {
            self.skip_ones(at - done);
            done = at;
            written.push(self.written);
        }
        self.skip_ones(count - done);
    }

    /// The calls of `CObjectOStreamAsnBinary` (objostrasnb.cpp): each tag, length and number
    /// byte is a `WriteByte` (`PutChar`), the bytes of a string, an OCTET STRING and a REAL's
    /// digits one `WriteBytes` (`PutString`).
    ///
    /// NCBI reference (598d8ae6): c++/src/serial/objostrasnb.cpp:831-872
    /// NCBI reference (598d8ae6): c++/src/serial/objostrasnb.cpp:798-815
    /// (`WriteBytes` puts nothing for 0 bytes, objostrasnb.cpp:230-247.)
    fn asn_binary(&mut self, piece: Piece, bytes: &[u8], posts: &[usize], written: &mut Vec<u64>) {
        match piece {
            // More bytes of the `Write` that the first part began: a string of more than one part
            // is longer than 1024 bytes (`put_string`).
            Piece::Octets { first: false, .. } => self.write_bytes(bytes.len()),
            Piece::Str | Piece::Octets { .. } => {
                // The tag, the length (`0x8n` and n bytes in the long form), the bytes.
                let length_bytes = match bytes.get(1) {
                    Some(&first) if first >= 0x80 => 1 + usize::from(first & 0x7f),
                    _ => 1,
                };
                let head = (1 + length_bytes).min(bytes.len());
                self.skip_ones(head);
                let mut done = head;
                for &at in posts {
                    if at > done {
                        self.put_string(at - done);
                    }
                    written.push(self.written);
                    self.skip(1);
                    done = at + 1;
                }
                if bytes.len() > done {
                    self.put_string(bytes.len() - done);
                }
            }
            Piece::Real if bytes.len() > 3 => {
                self.skip_ones(3);
                self.put_string(bytes.len() - 3);
            }
            _ => self.skip_ones(bytes.len()),
        }
    }

    /// The calls of `CObjectOStreamXml` (objostrxml.cpp): the markup of tags first, then the
    /// value.
    fn xml(&mut self, piece: Piece, bytes: &[u8], posts: &[usize], written: &mut Vec<u64>) {
        if piece == Piece::Header {
            // At the start of the buffer: its calls do not reach the end of the buffer.
            self.skip(bytes.len());
            return;
        }
        let (mut i, after_name) = self.xml_markup(bytes);
        let rest = bytes.len() - i;
        match piece {
            Piece::Number | Piece::Real => {
                // `WriteDouble2` of an infinity: `PutChar` of a minus sign and `PutString` of
                // `"INF"` with a length of 3.
                if bytes[i..].starts_with(b"-INF") {
                    self.skip(1);
                    self.skip(3);
                } else if rest > 0 {
                    self.skip(rest);
                }
            }
            Piece::Str => {
                let mut posts = posts.iter().peekable();
                while i < bytes.len() {
                    while posts.next_if(|&&at| at <= i).is_some() {
                        written.push(self.written);
                    }
                    // The bytes up to the next entity or post: a `PutChar` each.
                    let to = posts.peek().map_or(bytes.len(), |&&at| at.min(bytes.len()));
                    let run = find_byte(&bytes[i..to], b'&').unwrap_or(to - i);
                    if run > 0 {
                        self.skip_ones(run);
                        i += run;
                    } else {
                        i += self.xml_char(&bytes[i..]);
                    }
                }
            }
            Piece::Octets { .. } => self.skip_ones(rest),
            Piece::Bool | Piece::Enum => {
                // `OpenTagEnd` put the `>` of the tag (here unless an earlier call put it), and
                // `OpenTagEndBack` takes it back (objostrxml.cpp:1029-1050).
                if after_name {
                    self.skip(1);
                }
                self.back_char();
                if piece == Piece::Bool {
                    // `PutString` of `" value=\"true\""`, `SelfCloseTagEnd` (`PutString` of
                    // `"/>"`).
                    self.skip(rest - 2);
                    self.skip(2);
                } else {
                    // `PutString` of `" value=\""`, the name, `PutChar` of a double quote, then
                    // `SelfCloseTagEnd` or, for an INTEGER with named values, `OpenTagEnd` and
                    // `PutInt4` (objostrxml.cpp:427-487).
                    self.skip(8);
                    let name = bytes[i + 8..].iter().take_while(|&&b| b != b'"').count();
                    self.skip(name);
                    self.skip(1);
                    i += 8 + name + 1;
                    if bytes[i..].starts_with(b"/>") {
                        self.skip(2);
                    } else {
                        self.skip(1);
                        if bytes.len() > i + 1 {
                            self.skip(bytes.len() - i - 1);
                        }
                    }
                }
            }
            Piece::Header | Piece::Markup | Piece::Raw | Piece::End => {}
        }
    }

    /// The tags at the start of `bytes`: `OpenTagStart` (`PutEol` with `false`, `PutIndent`,
    /// `PutChar` of a less-than sign) or `CloseTagStart` (`PutEol` with `false` and `PutIndent`
    /// after a closing tag, `PutString` of `"</"`), the name, `OpenTagEnd` / `CloseTagEnd`
    /// (`PutChar` of a greater-than sign). A name is put as `PrintTagName` puts it: the type's
    /// name, then for each member or variant `PutChar` of an underscore and `PutString` of `name`,
    /// for a list element `PutString` of `"_E"`. Returns where the tags end and whether the last
    /// tag's name ends there without its `>` (a `value` attribute follows).
    ///
    /// NCBI reference (598d8ae6): c++/src/serial/objostrxml.cpp:1089-1132
    /// (ASN.1 member names start with a lower-case letter, so a piece `E` is an element.)
    fn xml_markup(&mut self, bytes: &[u8]) -> (usize, bool) {
        let mut i = 0;
        while i < bytes.len() {
            match bytes[i] {
                b'\n' => {
                    self.skip(1);
                    i += 1;
                    let indent = leading_bytes(&bytes[i..], b' ');
                    self.skip(indent);
                    i += indent;
                }
                b'<' => {
                    if bytes.get(i + 1) == Some(&b'/') {
                        self.skip(2);
                        i += 2;
                    } else {
                        self.skip(1);
                        i += 1;
                    }
                    let name = bytes[i..]
                        .iter()
                        .take_while(|&&b| !matches!(b, b'>' | b' '))
                        .count();
                    for (k, part) in bytes[i..i + name].split(|&b| b == b'_').enumerate() {
                        match (k, part) {
                            (0, _) => self.skip(part.len()),
                            (_, b"E") => self.skip(2),
                            _ => {
                                self.skip(1);
                                self.skip(part.len());
                            }
                        }
                    }
                    i += name;
                    if bytes.get(i) == Some(&b'>') {
                        self.skip(1);
                        i += 1;
                    } else {
                        return (i, true);
                    }
                }
                _ => break,
            }
        }
        (i, false)
    }

    /// `WriteEscapedChar` of the byte at the start of `bytes` (`PutString` of an entity, for a
    /// control byte `PutString` of `"&#x"`, a `PutChar` per hex digit and `PutChar` of a semicolon,
    /// else `PutChar`); the bytes that it wrote.
    ///
    /// NCBI reference (598d8ae6): c++/src/serial/objostrxml.cpp:502-538
    fn xml_char(&mut self, bytes: &[u8]) -> usize {
        if bytes[0] != b'&' {
            self.skip(1);
            return 1;
        }
        let end = find_byte(bytes, b';').map_or(bytes.len(), |at| at + 1);
        if bytes.starts_with(b"&#x") {
            self.skip(3);
            self.skip_ones(end - 3);
        } else {
            self.skip(end);
        }
        end
    }
}

/// The indentation at the start of `bytes`, after an end of line of markup: `eol_indent`, which
/// the encoder handed (`Encoder::eol_indent`), else the spaces there counted. Under
/// debug_assertions the handed indentation is checked against the count.
#[inline(always)]
fn indentation(bytes: &[u8], eol_indent: Option<usize>) -> usize {
    match eol_indent {
        Some(indent) => {
            debug_assert_eq!(
                indent,
                leading_bytes(bytes, b' '),
                "the indentation handed differs from the spaces after the end of line"
            );
            indent
        }
        None => leading_bytes(bytes, b' '),
    }
}

/// NCBI's buffer of one document of its XML stream in its standard-XML mode or of its JSON stream
/// (`CObjectOStreamJson`): a report of outfmt 16 or 15, a side file of 14 or 13, or 12's and 15's
/// objects, followed from the document's bytes as they are made, part after part (`feed_xml`,
/// `feed_json`): the writes of the buffer to its output so far (`pieces`), each one insertion into
/// the stream's output, the bytes it has written (`written`), and for JSON the ends of line fed
/// (`lines`). A part ends between two calls of NCBI's stream (after an end tag's `>`, so that each
/// text of the next part follows its opening tag in that part; after a JSON `}` or `]`), and the
/// calls of a part are put one by one (`OutBuffer::xml_markup`, the tokens of
/// `feed_json`; `put` adds a call's bytes at once only where its calls one by one would make no
/// write, `check_room`), so a document fed in such parts gives the writes of the document fed
/// whole.
#[derive(Clone, Debug)]
pub(crate) struct PieceModel {
    buffer: OutBuffer,
    /// XML: the file header and the root's start tag are still to come, put as one call at the
    /// first feed (`xml_document`).
    root: bool,
    /// The ends of line fed.
    lines: u64,
}

impl PieceModel {
    /// The buffer of a whole document of the XML stream in its standard-XML mode (an outfmt 14
    /// side file, a report of 16): the declaration and the root's start tag with its attributes,
    /// at the start of the buffer, are one call, then the document as `xml_written_at` takes it.
    pub(crate) fn xml_document() -> Self {
        Self {
            root: true,
            ..Self::new(Stream::Xml)
        }
    }

    /// The buffer of a document of the JSON stream.
    pub(crate) fn json() -> Self {
        Self::new(Stream::Json)
    }

    fn new(stream: Stream) -> Self {
        Self {
            buffer: OutBuffer::new(stream),
            root: false,
            lines: 0,
        }
    }

    /// The XML document's next bytes `bytes` (see `xml_written_at`), with what the buffer had
    /// written at each offset of `posts` (ascending, in `bytes`) pushed to `written`.
    pub(crate) fn feed_xml(
        &mut self,
        mut bytes: &[u8],
        posts: &[usize],
        written: &mut Vec<u64>,
        is_string: impl Fn(&[u8]) -> bool,
    ) {
        debug_assert_eq!(self.buffer.stream, Stream::Xml);
        let mut skipped = 0;
        if std::mem::take(&mut self.root) {
            // The file header and the root's start tag (`WriteFileHeader`, the root's `OpenTag`
            // with its namespace attributes): well below the buffer's 4,096 bytes.
            skipped = find(bytes, b"<BlastOutput2")
                .and_then(|at| find_byte(&bytes[at..], b'>').map(|end| at + end + 1))
                .unwrap_or(0);
            self.buffer.skip(skipped);
            self.lines += count_byte(&bytes[..skipped], b'\n') as u64;
            bytes = &bytes[skipped..];
        }
        let first = posts.partition_point(|&at| at < skipped);
        written.resize(written.len() + first, self.buffer.written());
        let posts: Vec<usize> = posts[first..].iter().map(|&at| at - skipped).collect();
        xml_calls(
            &mut self.buffer,
            &mut self.lines,
            bytes,
            &posts,
            written,
            is_string,
            usize::MAX,
        );
    }

    /// The JSON document's next bytes `bytes`: an end of line and its indentation, strings in
    /// quotes (`json_string`), single bytes of markup, and a keyword value (a number, `true`,
    /// `false`) as one `PutString`.
    pub(crate) fn feed_json(&mut self, bytes: &[u8]) {
        debug_assert_eq!(self.buffer.stream, Stream::Json);
        let buffer = &mut self.buffer;
        // Counted here and added at the end, as `xml_calls` counts.
        let mut lines = 0;
        let mut i = 0;
        while i < bytes.len() {
            match bytes[i] {
                b'\n' => {
                    lines += 1;
                    buffer.skip(1);
                    i += 1;
                    let indent = leading_bytes(&bytes[i..], b' ');
                    buffer.skip(indent);
                    i += indent;
                }
                b'"' => i += buffer.json_string(&bytes[i..]),
                b'{' | b'}' | b'[' | b']' | b',' | b':' | b' ' => {
                    buffer.skip(1);
                    i += 1;
                }
                _ => {
                    let value =
                        find_first(&bytes[i..], |b| matches!(b, b',' | b'\n' | b']' | b'}'))
                            .unwrap_or(bytes.len() - i);
                    buffer.put_string(value);
                    i += value;
                }
            }
        }
        self.lines += lines;
    }

    /// The document's end (`EndOfWrite`): the buffer writes what it holds.
    pub(crate) fn end(&mut self) {
        self.buffer.end_of_write();
    }

    /// The writes of the buffer to its output so far, in order.
    pub(crate) fn pieces(&self) -> &[BufferPiece] {
        self.buffer.pieces()
    }

    /// The bytes of the document that the buffer has written to its output.
    pub(crate) fn written(&self) -> u64 {
        self.buffer.written()
    }

    /// The ends of line fed.
    pub(crate) fn lines(&self) -> u64 {
        self.lines
    }

    /// Takes the first `count` writes of the buffer (`pieces`), handed on: a document written in
    /// parts keeps only the writes of the part being made.
    pub(crate) fn take_pieces(&mut self, count: usize) -> Vec<BufferPiece> {
        self.buffer.take_pieces(count)
    }

    /// The writes of the buffer, all of them (`pieces`).
    pub(crate) fn into_pieces(self) -> Vec<BufferPiece> {
        self.buffer.pieces
    }
}

/// The bytes of `document`, a document of NCBI's XML stream in its standard-XML mode without a
/// file header (a `BlastOutput2` of outfmt 16), that NCBI's buffer had written to its output at
/// each offset of `posts` (ascending): the stream's calls taken back from the document's bytes
/// as `encoder::Traced` would give them, a run of tags as `Piece::Markup` and the text of an
/// element as `Piece::Str` where `is_string` says so of the element's tag, else as a number. The
/// XML writers of outfmt 16 make their reports without `Traced` (`report::blast_xml2::writer`),
/// and only a report with a replaced control character asks this.
pub(crate) fn xml_written_at(
    document: &[u8],
    posts: &[usize],
    is_string: impl Fn(&[u8]) -> bool,
) -> Vec<u64> {
    let mut pieces = PieceModel::new(Stream::Xml);
    let mut written = Vec::with_capacity(posts.len());
    xml_calls(
        &mut pieces.buffer,
        &mut pieces.lines,
        document,
        posts,
        &mut written,
        is_string,
        posts.len(),
    );
    written.resize(posts.len(), pieces.written());
    written
}

/// NCBI's writes of its buffer of the whole `document` of its XML stream in its standard-XML mode
/// (`PieceModel::xml_document`), each one insertion into the stream's output, the last
/// `EndOfWrite`'s.
pub(crate) fn xml_pieces(document: &[u8], is_string: impl Fn(&[u8]) -> bool) -> Vec<BufferPiece> {
    let mut pieces = PieceModel::xml_document();
    pieces.feed_xml(document, &[], &mut Vec::new(), is_string);
    pieces.end();
    pieces.into_pieces()
}

/// NCBI's writes of its buffer of the whole `document` of its JSON stream (`CObjectOStreamJson`:
/// an outfmt 13 side file, or 12's and 15's objects), taken back from the bytes
/// (`PieceModel::feed_json`); the last write is `EndOfWrite`'s.
pub(crate) fn json_pieces(document: &[u8]) -> Vec<BufferPiece> {
    let mut pieces = PieceModel::json();
    pieces.feed_json(document);
    pieces.end();
    pieces.into_pieces()
}

/// The calls of NCBI's XML stream for `document` (see `xml_written_at`), with what it had written
/// at each of `posts` in `written`, until `limit` of them are known. A part after the first
/// starts at markup (the part before ended after an end tag, `PieceModel`), so each text's
/// opening tag is in its part; `lines` counts its ends of line (every raw one is markup: the
/// stream writes a string's as `&#xa;`). A call without a post is put without any
/// (`OutBuffer::put`'s `posts`), and `written` grows only at a call with posts, so only such a
/// call checks `limit`.
fn xml_calls(
    buffer: &mut OutBuffer,
    lines: &mut u64,
    document: &[u8],
    posts: &[usize],
    written: &mut Vec<u64>,
    is_string: impl Fn(&[u8]) -> bool,
    limit: usize,
) {
    if written.len() >= limit {
        return;
    }
    let mut next_post = 0;
    // The offset of the next post, past the document once none is left.
    let mut post_at = posts.first().copied().unwrap_or(usize::MAX);
    let mut line_count = 0;
    let mut i = 0;
    // The name of the last opening tag.
    let mut tag: &[u8] = &[];
    while i < document.len() {
        let start = i;
        // The tags (ends of line with their indentation, opening and closing tags).
        loop {
            match document.get(i) {
                Some(b'\n') => {
                    line_count += 1;
                    i += 1;
                    i += leading_bytes(&document[i..], b' ');
                }
                Some(b'<') => {
                    let end =
                        find_byte(&document[i..], b'>').map_or(document.len(), |at| i + at + 1);
                    if document.get(i + 1) != Some(&b'/') {
                        tag = &document[i + 1..end.saturating_sub(1).max(i + 1)];
                    }
                    i = end;
                }
                _ => break,
            }
        }
        let text_end = find_byte(&document[i..], b'<').map_or(document.len(), |at| i + at);
        let piece = if text_end == i {
            Piece::Markup
        } else if is_string(tag) {
            Piece::Str
        } else {
            Piece::Number
        };
        let call_end = text_end.max(i + 1);
        if post_at < call_end {
            let mut here = Vec::new();
            while next_post < posts.len() && posts[next_post] < call_end {
                here.push(posts[next_post] - start);
                next_post += 1;
            }
            post_at = posts.get(next_post).copied().unwrap_or(usize::MAX);
            buffer.put(piece, &document[start..text_end], None, &here, written);
            if written.len() >= limit {
                break;
            }
        } else {
            buffer.put(piece, &document[start..text_end], None, &[], written);
        }
        i = text_end.max(i);
        if i == start {
            break;
        }
    }
    *lines += line_count;
}

#[cfg(test)]
#[path = "out_buffer_tests.rs"]
mod tests;
