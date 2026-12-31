use super::{OutBuffer, Piece, Stream};

/// An OCTET STRING of one part.
const OCTETS: Piece = Piece::Octets {
    first: true,
    last: true,
};

/// What NCBI had written at each post of `bytes` (one `piece`) after `before` bytes of the
/// same kind of call.
fn written_at(
    stream: Stream,
    before: &[(Piece, &[u8])],
    piece: Piece,
    bytes: &[u8],
    posts: &[usize],
) -> Vec<u64> {
    let mut buffer = OutBuffer::new(stream);
    for (piece, bytes) in before {
        buffer.put(*piece, bytes, None, &[], &mut Vec::new());
    }
    let mut written = Vec::new();
    buffer.put(piece, bytes, None, posts, &mut written);
    written
}

#[test]
fn a_full_buffer_keeps_its_back_limit() {
    // 4096 bytes of `PutChar` fill the buffer; the next one flushes it first: ASN.1 text
    // keeps 80 bytes, XML 1, binary none. A post before that byte comes before the flush.
    let chars = vec![b'a'; 4098];
    assert_eq!(
        written_at(Stream::AsnText, &[], Piece::Str, &chars, &[4096, 4097]),
        [0, 4016]
    );
    for (stream, written) in [(Stream::Xml, 4095), (Stream::AsnBinary, 4096)] {
        let mut buffer = OutBuffer::new(stream);
        buffer.put(OCTETS, &chars[..4097], None, &[], &mut Vec::new());
        assert_eq!(buffer.written(), written);
    }
    // The next flush comes when the buffer is full again.
    let chars = vec![b'a'; 8200];
    assert_eq!(
        written_at(Stream::AsnText, &[], Piece::Str, &chars, &[8112, 8113]),
        [4016, 8032]
    );
}

#[test]
fn a_call_that_does_not_fit_flushes_before_it() {
    // 4090 bytes, then a name of 10 bytes: the buffer is flushed before the name (4010 of
    // 4090 bytes written, 80 kept), not at 4096.
    let mut buffer = OutBuffer::new(Stream::AsnText);
    buffer.put(Piece::Str, &[b'a'; 4090], None, &[], &mut Vec::new());
    buffer.put(Piece::Number, b"1234567890", None, &[], &mut Vec::new());
    assert_eq!(buffer.written(), 4010);
    assert_eq!(buffer.used, 90);
}

#[test]
fn a_long_string_fills_the_buffer_up() {
    // ASN.1 binary: a run of 1100 bytes of a string after 3004 bytes goes through `Write`,
    // which fills the buffer (4096 written) without growing it; a run of 1000 bytes that
    // does not fit is one `Skip`, which flushes first.
    let mut string = vec![0x1a, 0x82, 0x05, 0xdc];
    string.extend(std::iter::repeat_n(b'L', 1500));
    string[4 + 1100] = b'#';
    let before: &[(Piece, &[u8])] = &[(Piece::Markup, &[0u8; 3000])];
    assert_eq!(
        written_at(Stream::AsnBinary, before, Piece::Str, &string, &[4 + 1100]),
        [4096]
    );
    string[4 + 1100] = b'L';
    string[4 + 1000] = b'#';
    let before: &[(Piece, &[u8])] = &[(Piece::Markup, &[0u8; 3500])];
    assert_eq!(
        written_at(Stream::AsnBinary, before, Piece::Str, &string, &[4 + 1000]),
        [3504]
    );
}

/// The buffer after a number of `before` digits (one `Skip` in ASN.1 text and XML) and the
/// calls of `piece`.
fn after(stream: Stream, before: usize, piece: Piece, bytes: &[u8]) -> OutBuffer {
    let mut buffer = OutBuffer::new(stream);
    buffer.put(
        Piece::Number,
        &vec![b'1'; before],
        None,
        &[],
        &mut Vec::new(),
    );
    buffer.put(piece, bytes, None, &[], &mut Vec::new());
    buffer
}

#[test]
fn asn_text_header_enum_and_real_are_split_as_ncbi_calls_them() {
    // `WriteFileHeader`: `WriteId` of the name (14 bytes fit at 4080) and `PutString` of `" ::= "`,
    // which flushes 4094 - 80 bytes; one call of 19 bytes would flush at 4080.
    let buffer = after(Stream::AsnText, 4080, Piece::Header, b"Blast4-archive ::= ");
    assert_eq!((buffer.written(), buffer.used), (4014, 85));
    // `WriteEnum`: `PutChar` of the first letter (the 4096th byte), then `PutString` of the
    // rest, which flushes.
    let buffer = after(Stream::AsnText, 4095, Piece::Enum, b"plus");
    assert_eq!((buffer.written(), buffer.used), (4016, 83));
    // `WriteDouble2`: `{ ` fits at 4090, the 9 digits flush 4092 - 80 bytes; then `, 10, `,
    // the exponent and ` }`.
    let buffer = after(Stream::AsnText, 4090, Piece::Real, b"{ 123456789, 10, -9 }");
    assert_eq!((buffer.written(), buffer.used), (4012, 99));
    // A negative mantissa puts its sign alone.
    let buffer = after(Stream::AsnText, 4093, Piece::Real, b"{ -12, 10, 3 }");
    assert_eq!((buffer.written(), buffer.used), (4016, 80 + 2 + 6 + 1 + 2));
    // Zero is one `PutString`, which flushes before it.
    let buffer = after(Stream::AsnText, 4090, Piece::Real, b"{ 0, 10, 0 }");
    assert_eq!((buffer.written(), buffer.used), (4010, 92));
}

#[test]
fn asn_text_octets_wrap_with_one_byte_calls() {
    // `BeginBytes` (`'`), two `PutChar`s per byte with the end of line of `WrapAt` at 78 with
    // `false` (`PutEol` with `false`: `Reserve` of 1, no indentation) between them, then
    // `PutString` of `"'H"`: the 97th of the one-byte calls flushes 4096 - 80 bytes.
    let mut octets = b"'".to_vec();
    octets.extend(b"AB".repeat(39));
    octets.push(b'\n');
    octets.extend(b"CD".repeat(10));
    octets.extend(b"'H");
    let buffer = after(Stream::AsnText, 4000, OCTETS, &octets);
    assert_eq!((buffer.written(), buffer.used), (4016, 80 + 4 + 2));
}

#[test]
fn a_text_post_after_a_wrap_of_its_string_counts_the_wrap() {
    // The string's wrap (`PutEolAtWordEnd`) inserted one end of line, `Reserve(1)`, before
    // the replaced byte: the post after 112 one-byte calls follows the flush at the 107th.
    let mut string = b"\"".to_vec();
    string.extend([b'a'; 90]);
    string.push(b'\n');
    string.extend([b'b'; 20]);
    string.extend(b"#\"");
    let before: &[(Piece, &[u8])] = &[(Piece::Markup, &[b'x'; 3990])];
    assert_eq!(
        written_at(Stream::AsnText, before, Piece::Str, &string, &[112]),
        [4016]
    );
    // Without the flush: the same string at the start of the buffer.
    assert_eq!(
        written_at(Stream::AsnText, &[], Piece::Str, &string, &[112]),
        [0]
    );
}

#[test]
fn an_xml_character_reference_is_a_put_string_and_one_byte_calls() {
    // `&#x9;`: `PutString` of `"&#x"` fits at 4092, `PutChar` of the digit 9 ends the buffer and
    // `PutChar` of a semicolon flushes 4095 bytes (XML keeps 1); one call of 5 bytes would flush at
    // 4092.
    let buffer = after(Stream::Xml, 4092, Piece::Str, b"&#x9;");
    assert_eq!((buffer.written(), buffer.used), (4095, 2));
    // An entity of a markup character is one `PutString`.
    let buffer = after(Stream::Xml, 4093, Piece::Str, b"&amp;");
    assert_eq!((buffer.written(), buffer.used), (4092, 6));
}

#[test]
fn a_call_larger_than_the_buffer_doubles_it() {
    // `DoReserve`: a `Skip` of 5000 bytes flushes and doubles the buffer to 8192; the next
    // call that does not fit flushes again and keeps that size.
    let mut buffer = after(Stream::AsnText, 100, Piece::Markup, &[b'n'; 5000]);
    assert_eq!(
        (buffer.written(), buffer.used, buffer.capacity),
        (20, 5080, 8192)
    );
    buffer.put(Piece::Markup, &[b'n'; 4000], None, &[], &mut Vec::new());
    assert_eq!(
        (buffer.written(), buffer.used, buffer.capacity),
        (5020, 4080, 8192)
    );
    // Two doublings for a call of more than twice the buffer.
    let buffer = after(Stream::AsnText, 0, Piece::Markup, &[b'n'; 9000]);
    assert_eq!(
        (buffer.written(), buffer.used, buffer.capacity),
        (0, 9000, 16384)
    );
}

#[test]
fn an_xml_value_attribute_takes_the_tag_end_back() {
    // `<T_b>` ends the buffer; `value` replaces its `>`: one byte of the buffer is given
    // back before the attribute.
    let mut buffer = OutBuffer::new(Stream::Xml);
    buffer.put(Piece::Markup, b"\n<T_b>", None, &[], &mut Vec::new());
    buffer.put(
        Piece::Bool,
        b" value=\"true\"/>",
        None,
        &[],
        &mut Vec::new(),
    );
    assert_eq!(buffer.used, 6 - 1 + 15);
    // An element whose tag opens in the same call.
    let mut buffer = OutBuffer::new(Stream::Xml);
    buffer.put(
        Piece::Enum,
        b"\n  <T_E value=\"plus\"/>",
        None,
        &[],
        &mut Vec::new(),
    );
    assert_eq!(buffer.used, 22);
}

/// Calls of every piece of each stream as its encoder writes them, a long one among them (a
/// string of 1024 bytes or more is a `Write`).
fn sample_calls(stream: Stream) -> Vec<(Piece, Vec<u8>)> {
    let long = vec![b'x'; 1500];
    match stream {
        Stream::AsnText => vec![
            (Piece::Header, b"Blast4-archive ::= ".to_vec()),
            (Piece::Markup, b",\n    query-id ".to_vec()),
            (Piece::Markup, b"{\n  subject ".to_vec()),
            (Piece::Number, b"12345".to_vec()),
            (Piece::Bool, b"TRUE".to_vec()),
            (Piece::Enum, b"plus".to_vec()),
            (Piece::Real, b"{ 123456789, 10, -9 }".to_vec()),
            (Piece::Real, b"{ -12, 10, 3 }".to_vec()),
            (Piece::Real, b"{ 0, 10, 0 }".to_vec()),
            (Piece::Str, b"\"a \"\"b\"\" c\"".to_vec()),
            (Piece::Str, [&b"\""[..], &long, b"\""].concat()),
            (OCTETS, b"'0A1B2C3D'H".to_vec()),
            (OCTETS, b"'0A'H".to_vec()),
            (Piece::Raw, b"{\n  id local str \"q\"\n}".to_vec()),
            (Piece::Raw, long.clone()),
        ],
        Stream::AsnBinary => vec![
            (Piece::Header, vec![0x30, 0x80]),
            (Piece::Markup, vec![0xa0, 0x80]),
            (Piece::Number, vec![0x02, 0x01, 0x05]),
            (Piece::Bool, vec![0x01, 0x01, 0xff]),
            (Piece::Enum, vec![0x0a, 0x01, 0x02]),
            (Piece::Real, vec![0x09, 0x04, 0x00, b'1', b'2', b'3']),
            (Piece::Str, vec![0x1a, 0x03, b'a', b'b', b'c']),
            (Piece::Str, [&[0x1a, 0x82, 0x05, 0xdc][..], &long].concat()),
            (OCTETS, [&[0x04, 0x81, 0x80][..], &[7; 128]].concat()),
            (Piece::Raw, long.clone()),
        ],
        Stream::Xml => vec![
            (
                Piece::Header,
                b"<?xml version=\"1.0\"?>\n<!DOCTYPE T>".to_vec(),
            ),
            (Piece::Markup, b"\n  <T_b>".to_vec()),
            (Piece::Markup, b"</T_b>\n</T>".to_vec()),
            (Piece::Number, b"\n    <T_n>12".to_vec()),
            (Piece::Real, b"-INF".to_vec()),
            (Piece::Real, b"\n<T_r>1.5e-3".to_vec()),
            (Piece::Str, b"\n<T_s>a&amp;b&#x1;c&lt;".to_vec()),
            (Piece::Str, [&b"<T_s>"[..], &long].concat()),
            (OCTETS, b"\n<T_o>0A1B".to_vec()),
        ],
        Stream::Json => vec![
            (Piece::Header, b"{\n".to_vec()),
            (Piece::Markup, b",\n  \"key\": ".to_vec()),
            (Piece::Markup, b"\n  }\n]".to_vec()),
            (Piece::Str, b"\"a\\\"b\\u0001c\\\\u\"".to_vec()),
            (Piece::Str, [b"\"".as_slice(), &long, b"\""].concat()),
            (Piece::Enum, b"\"plus\"".to_vec()),
            (Piece::Number, b"123".to_vec()),
            (Piece::Real, b"1.5e-3".to_vec()),
            (Piece::Bool, b"true".to_vec()),
            (Piece::Number, long.clone()),
        ],
    }
}

#[test]
fn a_call_in_the_room_puts_what_its_calls_put() {
    // `put` adds the bytes of a call that ends before the end of the room; its calls one by one
    // (`put_calls`) give the same buffer at every fill around that end and past it.
    for stream in [
        Stream::AsnText,
        Stream::AsnBinary,
        Stream::Xml,
        Stream::Json,
    ] {
        for (piece, bytes) in sample_calls(stream) {
            let edge = 4096usize.saturating_sub(bytes.len());
            let fills = (0..4)
                .chain(edge.saturating_sub(4)..edge + 4)
                .chain(4094..4100);
            for before in fills {
                let mut fast = after(stream, before, Piece::Number, b"");
                let mut calls = fast.clone();
                fast.put(piece, &bytes, None, &[], &mut Vec::new());
                calls.put_calls(piece, &bytes, None, &[], &mut Vec::new());
                assert_eq!(
                    (fast.pieces(), fast.used, fast.written, fast.capacity),
                    (calls.pieces(), calls.used, calls.written, calls.capacity),
                    "{stream:?} {piece:?} of {} bytes after {before}",
                    bytes.len()
                );
            }
        }
    }
}

/// A document like a report of outfmt 16 (`xml`) or 15 (JSON) with `hits` `Hit`s of growing
/// strings (past the buffer's 4,096 bytes and 1,024-byte strings), and the offsets after each
/// `Hit`, where a report written in parts ends a part.
fn report_like(xml: bool, hits: usize) -> (Vec<u8>, Vec<usize>, Vec<usize>) {
    let mut doc = Vec::new();
    let (mut ends, mut posts) = (Vec::new(), Vec::new());
    if xml {
        doc.extend_from_slice(
            b"<BlastOutput2>\n  <report>\n    <Report>\n      \
              <program>blastn</program>\n      <results>\n        <Results>\n          <search>\n            \
              <Search>\n              <hits>",
        );
    } else {
        doc.extend_from_slice(b"{\n  \"report\": {\n    \"program\": \"blastn\",\n    \"hits\": [");
    }
    for k in 0..hits {
        let seq: Vec<u8> = (0..(k * 37) % 1500).map(|i| b"ACGT&<"[i % 6]).collect();
        if xml {
            let seq = String::from_utf8(seq)
                .unwrap()
                .replace('&', "&amp;")
                .replace('<', "&lt;");
            let start = doc.len();
            doc.extend_from_slice(
                format!(
                    "\n                <Hit>\n                  <num>{}</num>\n                  \
                     <title>a&#x1;b {k}</title>\n                  <qseq>{seq}</qseq>\n                  \
                     <len>{}</len>\n                </Hit>",
                    k + 1,
                    seq.len()
                )
                .as_bytes(),
            );
            let title = start + doc[start..].windows(5).position(|w| w == b"&#x1;").unwrap();
            posts.push(title);
        } else {
            let seq = String::from_utf8(seq).unwrap();
            let sep = if k == 0 { "" } else { "," };
            doc.extend_from_slice(
                format!(
                    "{sep}\n      {{\n        \"num\": {},\n        \"title\": \"a\\u0001b \\\"{k}\\\"\",\n        \
                     \"qseq\": \"{seq}\",\n        \"len\": {}\n      }}",
                    k + 1,
                    seq.len()
                )
                .as_bytes(),
            );
        }
        ends.push(doc.len());
    }
    if xml {
        doc.extend_from_slice(
            b"\n              </hits>\n            </Search>\n          </search>\n        </Results>\n      \
              </results>\n    </Report>\n  </report>\n</BlastOutput2>\n",
        );
    } else {
        doc.extend_from_slice(b"\n    ]\n  }\n}\n");
    }
    (doc, ends, posts)
}

#[test]
fn a_document_fed_in_parts_after_its_hits_gives_the_writes_of_one_feed() {
    use super::{json_pieces, xml_pieces, xml_written_at, PieceModel};
    let is_string = |tag: &[u8]| matches!(tag, b"program" | b"title" | b"qseq");
    let (doc, ends, posts) = report_like(true, 60);
    let whole = xml_pieces(&doc, is_string);
    let whole_written = xml_written_at(&doc, &posts, is_string);
    assert!(whole.len() > 4, "{} writes", whole.len());
    let mut parts = PieceModel::xml_document();
    let (mut from, mut written) = (0, Vec::new());
    for end in ends.iter().copied().chain([doc.len()]) {
        let here: Vec<usize> = posts
            .iter()
            .filter(|&&at| (from..end).contains(&at))
            .map(|&at| at - from)
            .collect();
        parts.feed_xml(&doc[from..end], &here, &mut written, is_string);
        // A part ends at most a buffer's room after what the buffer wrote.
        assert!(parts.written() <= end as u64);
        from = end;
    }
    parts.end();
    assert_eq!(parts.pieces(), &whole[..]);
    assert_eq!(written, whole_written);

    let (doc, ends, _) = report_like(false, 60);
    let whole = json_pieces(&doc);
    assert!(whole.len() > 4, "{} writes", whole.len());
    let mut parts = PieceModel::json();
    let mut from = 0;
    for end in ends.iter().copied().chain([doc.len()]) {
        parts.feed_json(&doc[from..end]);
        from = end;
    }
    parts.end();
    assert_eq!(parts.pieces(), &whole[..]);
    let lines = doc.iter().filter(|&&b| b == b'\n').count() as u64;
    assert_eq!(parts.lines(), lines);
}

/// The numbers of the tests that draw their cases (xorshift64*, no crate).
struct Draw(u64);

impl Draw {
    /// A number below `n` (0 where `n` is 0).
    fn below(&mut self, n: usize) -> usize {
        self.0 ^= self.0 >> 12;
        self.0 ^= self.0 << 25;
        self.0 ^= self.0 >> 27;
        ((self.0.wrapping_mul(0x2545_f491_4f6c_dd1d) >> 32) as usize) % n.max(1)
    }
}

/// `bytes` in writes of drawn sizes.
fn write_drawn(sink: &mut dyn super::PassSink, mut bytes: &[u8], draw: &mut Draw) {
    while !bytes.is_empty() {
        let n = 1 + draw.below(bytes.len());
        std::io::Write::write_all(sink, &bytes[..n]).unwrap();
        bytes = &bytes[n..];
    }
}

/// A pass over `object` as `Traced::pass_to` makes it: steps of drawn sizes, each giving the
/// pieces made since the last, then their bytes (`flush_to` hands on no byte past their end);
/// then the bytes after the last piece (`flush_to` with `all`), and where NCBI's JSON stream
/// threw, the object's end (`cut`).
fn drawn_pass(
    sink: &mut dyn super::PassSink,
    pieces: &[super::BufferPiece],
    object: &[u8],
    cut: Option<u64>,
    draw: &mut Draw,
) {
    let (mut given, mut end, mut written) = (0, 0, 0);
    while given < pieces.len() {
        let step = 1 + draw.below(pieces.len() - given);
        for piece in &pieces[given..given + step] {
            sink.piece(piece);
            end += piece.size;
        }
        given += step;
        write_drawn(sink, &object[written..end], draw);
        written = end;
    }
    write_drawn(sink, &object[written..], draw);
    if let Some(at) = cut {
        sink.cut(at);
    }
}

// NCBI reference (598d8ae6): c++/src/serial/objostr.cpp:522-530
/// A `FailedWindow` keeps what NCBI's `Close` writes again, as the object held whole gave it
/// (`HeldPass`, the slices of `ostream::Core::resolve_object` and `seqalign::hand_on_thrown`), for
/// any pieces, bytes, writes of them and throw: the failed piece's bytes and those it left in the
/// buffer, every byte, or the bytes after the last piece before the throw; `fails` is asked of
/// each piece's size in order until it holds.
#[test]
fn a_failed_window_keeps_what_the_held_object_gave() {
    use super::{BufferPiece, FailedWindow, HeldPass};
    let mut draw = Draw(0x9e37_79b9_7f4a_7c15);
    for case in 0..4000 {
        let pieces: Vec<BufferPiece> = (0..draw.below(9))
            .map(|_| BufferPiece::new(draw.below(24), draw.below(6)))
            .collect();
        let len = pieces.iter().map(|piece| piece.size).sum::<usize>() + draw.below(12);
        let object: Vec<u8> = (0..len).map(|_| draw.below(256) as u8).collect();
        let cut = (draw.below(3) == 0).then(|| draw.below(len + 1) as u64);
        let mut held = HeldPass::default();
        drawn_pass(&mut held, &pieces, &object, cut, &mut draw);
        let sizes: Vec<usize> = pieces.iter().map(|piece| piece.size).collect();

        let failing = draw.below(pieces.len() + 1);
        let mut asked = Vec::new();
        let mut fails = |size: usize| {
            asked.push(size);
            asked.len() == failing + 1
        };
        let mut window = FailedWindow::new(&mut fails);
        drawn_pass(&mut window, &pieces, &object, cut, &mut draw);
        let kept = window.into_bytes();
        let mut from = 0;
        let mut want = None;
        for (k, piece) in held.pieces.iter().enumerate() {
            if k == failing {
                let from = from.min(held.bytes.len());
                let to = (from + piece.size + piece.leave).min(held.bytes.len());
                want = Some(held.bytes[from..to].to_vec());
                break;
            }
            from += piece.size;
        }
        assert_eq!(
            kept, want,
            "case {case}: {pieces:?} cut {cut:?} failing {failing}"
        );
        assert_eq!(asked, sizes[..sizes.len().min(failing + 1)], "case {case}");

        let mut window = FailedWindow::whole();
        drawn_pass(&mut window, &pieces, &object, cut, &mut draw);
        assert_eq!(window.into_bytes(), Some(held.bytes.clone()), "case {case}");

        let at = cut.unwrap_or(len as u64);
        let mut window = FailedWindow::tail(at);
        drawn_pass(&mut window, &pieces, &object, Some(at), &mut draw);
        let mut thrown = HeldPass::default();
        drawn_pass(&mut thrown, &pieces, &object, Some(at), &mut draw);
        let before: usize = thrown.pieces.iter().map(|piece| piece.size).sum();
        assert_eq!(
            window.into_bytes(),
            Some(thrown.bytes[before.min(thrown.bytes.len())..].to_vec()),
            "case {case}: {pieces:?} at {at}"
        );
    }
}

/// One `Encoder` call of `deep_document`.
enum Op {
    Header,
    Sequence,
    EndSequence,
    Member(&'static str),
    EndMember,
    List,
    Element,
    EndList,
    Variant(&'static str),
    EndVariant,
    Int(i32),
    Str(&'static [u8]),
    End,
}

impl Op {
    /// The call's piece, as `encoder::Traced` gives it.
    fn piece(&self) -> Piece {
        match self {
            Op::Header => Piece::Header,
            Op::End => Piece::End,
            Op::Int(_) => Piece::Number,
            Op::Str(_) => Piece::Str,
            _ => Piece::Markup,
        }
    }

    fn apply<E: crate::report::serial::encoder::Encoder>(&self, enc: &mut E) {
        match *self {
            Op::Header => enc.begin_document("Doc"),
            Op::Sequence => enc.begin_sequence("Doc"),
            Op::EndSequence => enc.end_sequence(),
            Op::Member(name) => enc.member(name, 0),
            Op::EndMember => enc.end_member(),
            Op::List => enc.begin_list(false),
            Op::Element => enc.element(),
            Op::EndList => enc.end_list(),
            Op::Variant(name) => enc.variant("Pick", name, 0),
            Op::EndVariant => enc.end_variant(),
            Op::Int(value) => enc.int(value),
            Op::Str(value) => enc.visible_str(value),
            Op::End => enc.end_document(),
        }
    }
}

/// A document `depth` SEQUENCEs deep, whose indentation passes the buffer's 4,096 bytes; every
/// 100 levels a string that wraps in ASN.1 text, a string that starts with spaces, a list and a
/// CHOICE.
fn deep_document(depth: usize) -> Vec<Op> {
    const WORDS: &[u8] =
        b"aaaa    bbbb  cccc dddd    eeee ffff gggg  hhhh iiii    jjjj kkkk llll mmmm  nnnn \
                           oooo pppp    qqqq rrrr ssss tttt  uuuu vvvv wwww    xxxx yyyy zzzz";
    let mut ops = vec![Op::Header, Op::Sequence];
    for level in 0..depth {
        ops.extend([Op::Member("sub"), Op::Sequence]);
        if level % 100 == 0 {
            ops.extend([
                Op::Member("title"),
                Op::Str(WORDS),
                Op::EndMember,
                Op::Member("note"),
                Op::Str(b"    starts with spaces"),
                Op::EndMember,
                Op::Member("items"),
                Op::List,
                Op::Element,
                Op::Int(level as i32),
                Op::Element,
                Op::Variant("pick"),
                Op::Int(1),
                Op::EndVariant,
                Op::EndList,
                Op::EndMember,
            ]);
        }
    }
    for _ in 0..depth {
        ops.extend([Op::EndSequence, Op::EndMember]);
    }
    ops.extend([Op::EndSequence, Op::End]);
    ops
}

#[test]
fn the_indentation_the_encoder_hands_gives_the_calls_of_the_counted_one() {
    use crate::report::serial::asn_text::AsnTextEncoder;
    use crate::report::serial::encoder::{Encoder, Traced};
    use crate::report::serial::json::JsonEncoder;

    // Each call's bytes as `Traced::follow` takes them (from the byte before them when the call
    // changed it: a string's wrap) and the indentation that the encoder hands after it; the
    // buffer fed them with that indentation and the buffer that counts the spaces make the same
    // calls after every call, and `Traced` makes them too.
    fn check<E: Encoder>(mut enc: E, traced: Traced<E>, stream: Stream) {
        let ops = deep_document(2100);
        let mut handed = OutBuffer::new(stream);
        let mut counted = OutBuffer::new(stream);
        let mut past_room = 0;
        for op in &ops {
            let before = enc.held().len();
            let last = enc.held().last().copied();
            op.apply(&mut enc);
            let held = enc.held();
            let start = if before > 0 && held.get(before - 1).copied() != last {
                before - 1
            } else {
                before
            };
            let (piece, bytes, eol_indent) = (op.piece(), &held[start..], enc.eol_indent());
            assert!(
                eol_indent.is_some(),
                "{stream:?}: the encoder hands no indentation"
            );
            if bytes.contains(&b'\n') && handed.used + bytes.len() >= handed.capacity {
                past_room += 1;
            }
            handed.put(piece, bytes, eol_indent, &[], &mut Vec::new());
            counted.put(piece, bytes, None, &[], &mut Vec::new());
            assert_eq!(
                (
                    handed.pieces(),
                    handed.used,
                    handed.written,
                    handed.capacity
                ),
                (
                    counted.pieces(),
                    counted.used,
                    counted.written,
                    counted.capacity
                ),
                "{stream:?} {piece:?} of {} bytes",
                bytes.len()
            );
        }
        assert!(
            past_room > 1000,
            "{stream:?}: {past_room} calls past the room"
        );
        let mut traced = traced;
        for op in &ops {
            op.apply(&mut traced);
        }
        assert_eq!(traced.held_len(), enc.held().len(), "{stream:?}");
        assert_eq!(traced.pieces(), counted.pieces(), "{stream:?}");
    }

    let (mut a, mut b) = (Vec::new(), Vec::new());
    check(
        AsnTextEncoder::new(&mut a),
        Traced::new(AsnTextEncoder::new(&mut b), 0),
        Stream::AsnText,
    );
    let (mut a, mut b) = (Vec::new(), Vec::new());
    check(
        JsonEncoder::new(&mut a),
        Traced::new(JsonEncoder::new(&mut b), 0),
        Stream::Json,
    );
}

#[test]
#[cfg(debug_assertions)]
#[should_panic(expected = "the indentation handed differs")]
fn a_handed_indentation_other_than_the_spaces_fails_the_guard() {
    // Past the room, so that the call's calls are made one by one.
    let mut buffer = after(Stream::AsnText, 4090, Piece::Number, b"");
    buffer.put(
        Piece::Markup,
        b",\n    name ",
        Some(2),
        &[],
        &mut Vec::new(),
    );
}

/// The parts of an OCTET STRING (`Encoder::octets_part`) make the writes of the string put whole,
/// with the same writes inside its byte block, at every fill of the buffer: ASN.1 text (`'`, the
/// digits, `'H`), binary (the tag, the length, the bytes) and XML (the open tag, the digits).
#[test]
fn the_parts_of_an_octet_string_make_the_writes_of_the_string() {
    const DIGITS: usize = 9000;
    let string = |head: &[u8], tail: &[u8]| [head, &[b'7'; DIGITS], tail].concat();
    for (stream, bytes) in [
        (Stream::AsnText, string(b"'", b"'H")),
        (
            Stream::AsnBinary,
            string(&[0x04, 0x82, (DIGITS >> 8) as u8, DIGITS as u8], b""),
        ),
        (Stream::Xml, string(b"\n    <NCBI2na>", b"")),
    ] {
        for cuts in [&[4100][..], &[1100, 1101, 5197, 8900]] {
            for fill in 0..=4096 {
                let whole = after(stream, fill, OCTETS, &bytes);
                let mut in_block = whole.byte_block_from()..whole.pieces().len();
                if in_block.is_empty() {
                    in_block = 0..0;
                }
                let mut parts = OutBuffer::new(stream);
                parts.put(Piece::Number, &vec![b'1'; fill], None, &[], &mut Vec::new());
                let mut parts_in_block = Vec::new();
                let mut from = 0;
                for &to in cuts.iter().chain([&bytes.len()]) {
                    let piece = Piece::Octets {
                        first: from == 0,
                        last: to == bytes.len(),
                    };
                    parts.put(piece, &bytes[from..to], None, &[], &mut Vec::new());
                    parts_in_block.extend(parts.byte_block_from()..parts.pieces().len());
                    from = to;
                }
                let case = format!("{stream:?} fill {fill} cuts {cuts:?}");
                assert_eq!(parts.pieces(), whole.pieces(), "{case}");
                assert_eq!(parts_in_block, in_block.collect::<Vec<_>>(), "{case}");
                assert_eq!(
                    (parts.used, parts.capacity, parts.written, parts.first_write),
                    (whole.used, whole.capacity, whole.written, whole.first_write),
                    "{case}"
                );
            }
        }
    }
}
