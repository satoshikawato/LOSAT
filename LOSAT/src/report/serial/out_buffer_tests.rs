use super::{OutBuffer, Piece, Stream};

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
        buffer.put(*piece, bytes, &[], &mut Vec::new());
    }
    let mut written = Vec::new();
    buffer.put(piece, bytes, posts, &mut written);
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
        buffer.put(Piece::Octets, &chars[..4097], &[], &mut Vec::new());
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
    buffer.put(Piece::Str, &[b'a'; 4090], &[], &mut Vec::new());
    buffer.put(Piece::Number, b"1234567890", &[], &mut Vec::new());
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
    buffer.put(Piece::Number, &vec![b'1'; before], &[], &mut Vec::new());
    buffer.put(piece, bytes, &[], &mut Vec::new());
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
    let buffer = after(Stream::AsnText, 4000, Piece::Octets, &octets);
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
    buffer.put(Piece::Markup, &[b'n'; 4000], &[], &mut Vec::new());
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
    buffer.put(Piece::Markup, b"\n<T_b>", &[], &mut Vec::new());
    buffer.put(Piece::Bool, b" value=\"true\"/>", &[], &mut Vec::new());
    assert_eq!(buffer.used, 6 - 1 + 15);
    // An element whose tag opens in the same call.
    let mut buffer = OutBuffer::new(Stream::Xml);
    buffer.put(
        Piece::Enum,
        b"\n  <T_E value=\"plus\"/>",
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
            (Piece::Octets, b"'0A1B2C3D'H".to_vec()),
            (Piece::Octets, b"'0A'H".to_vec()),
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
            (Piece::Octets, [&[0x04, 0x81, 0x80][..], &[7; 128]].concat()),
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
            (Piece::Octets, b"\n<T_o>0A1B".to_vec()),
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
                fast.put(piece, &bytes, &[], &mut Vec::new());
                calls.put_calls(piece, &bytes, &[], &mut Vec::new());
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
    use super::{json_pieces, xml_pieces, xml_written_at, ObjectPieces};
    let is_string = |tag: &[u8]| matches!(tag, b"program" | b"title" | b"qseq");
    let (doc, ends, posts) = report_like(true, 60);
    let whole = xml_pieces(&doc, is_string);
    let whole_written = xml_written_at(&doc, &posts, is_string);
    assert!(whole.len() > 4, "{} writes", whole.len());
    let mut parts = ObjectPieces::xml_document();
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
    let mut parts = ObjectPieces::json();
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
