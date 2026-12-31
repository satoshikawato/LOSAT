use super::{
    write_octets, Encoder, NullElement, Piece, Stream, StreamPosition, Traced, OCTETS_PART,
};
use crate::report::serial::asn_text::AsnTextEncoder;
use crate::report::serial::xml::XmlEncoder;

/// The frozen standard error of NCBI BLAST+ 2.17.0 psiblast for the rows of a NULL element of
/// `Seq-hist.replaces.ids` in `-outfmt 11` (line RG D3c-3c): the ASN.1 text and binary archive of
/// `tests/fixtures/pssm/d3b_hist_ids.asn.gz`, the XML archive of `d3c_r_hist_ids.asn.gz`.
const TEXT_ERR: &[u8] = include_bytes!(concat!(
    env!("CARGO_MANIFEST_DIR"),
    "/tests/fixtures/db_search/db.ptr.ps.o11.hist_ids.err"
));
const BINARY_ERR: &[u8] = include_bytes!(concat!(
    env!("CARGO_MANIFEST_DIR"),
    "/tests/fixtures/db_search/db.ptr.ps.o11.hist_ids.bin.err"
));
const XML_ERR: &[u8] = include_bytes!(concat!(
    env!("CARGO_MANIFEST_DIR"),
    "/tests/fixtures/db_search/db.ptr.ps.o11.r_hist_ids.xml.err"
));

/// The trace of the element and the frames up to its list (`Traced::stack_trace`,
/// `Traced::frame_names`), as the archive's writer leaves them at that element.
const TRACE: &str =
    "Blast4-archive.request.body.queue-search.queries.pssm.pssm.query.seq.inst.hist.replaces.ids";
const FRAMES: [&str; 13] = [
    "Blast4-archive",
    "request",
    "body",
    "queue-search",
    "queries",
    "pssm",
    "pssm",
    "query",
    "seq",
    "inst",
    "hist",
    "replaces",
    "ids",
];

fn null_element(stream: Stream, position: StreamPosition, extra: &[&str]) -> NullElement {
    let element_frames = match stream {
        // The ASN.1 streams' frames of the container and its element; NCBI's XML stream has
        // neither for an element of a named type (`Seq-id`).
        Stream::AsnText | Stream::AsnBinary => 2,
        Stream::Xml => 0,
        Stream::Json => unreachable!("the JSON stream writes no NULL element"),
    };
    NullElement {
        stream,
        element_frame: false,
        trace: format!("{TRACE}{}", if element_frames > 0 { ".E" } else { "" }),
        position,
        frames: FRAMES
            .iter()
            .chain(extra)
            .map(|frame| frame.to_string())
            .collect(),
    }
}

/// NCBI's text of what `cli::NativeError::thrown` reports (`post`, then `CATCH_ALL`'s
/// `Error: ` and `what()` and an end of line): the frozen bytes of NCBI, before LOSAT's words,
/// but for the post's line, which `post` writes in LOSAT's words ([`frozen_post_in_losat_words`]).
fn ncbi_report(thrown: &NullElement) -> Vec<u8> {
    let mut report = thrown.post(Some("psiblast"));
    report.extend_from_slice(b"Error: ");
    report.extend_from_slice(&thrown.exception().ncbi_what());
    report.push(b'\n');
    report
}

/// The frozen report with its first line, the post, in LOSAT's words (NCBI's text in LOSAT's
/// words, `crate::wording::losat_bytes`).
fn frozen_post_in_losat_words(frozen: &[u8]) -> Vec<u8> {
    let (post, rest) = frozen.split_at(frozen.iter().position(|&b| b == b'\n').unwrap() + 1);
    [&*crate::wording::losat_bytes(post), rest].concat()
}

// D3c-3c review R4: the place of the throw (`NullElement::site`: file, line and function of each
// stream), which LOSAT's words of the report leave out and the rows therefore do not compare.
#[test]
fn the_report_of_each_stream_is_ncbis_frozen_text() {
    let text = null_element(Stream::AsnText, StreamPosition::Line(28), &["[]", "[]"]);
    assert_eq!(
        String::from_utf8_lossy(&ncbi_report(&text)),
        String::from_utf8_lossy(&frozen_post_in_losat_words(TEXT_ERR))
    );
    let binary = null_element(Stream::AsnBinary, StreamPosition::Byte(216), &["[]", "[]"]);
    assert_eq!(
        String::from_utf8_lossy(&ncbi_report(&binary)),
        String::from_utf8_lossy(&frozen_post_in_losat_words(BINARY_ERR))
    );
    let xml = null_element(Stream::Xml, StreamPosition::Line(59), &[]);
    assert_eq!(
        String::from_utf8_lossy(&ncbi_report(&xml)),
        String::from_utf8_lossy(&frozen_post_in_losat_words(XML_ERR))
    );
}

// NCBI reference (598d8ae6): c++/src/serial/objostrxml.cpp:1255-1300
// The branch of an element that has its own frame (an anonymous element type) throws at the
// second site of the XML stream; the ASN.1 streams have one site whatever the element.
#[test]
fn an_element_frame_moves_only_the_xml_site() {
    let site = |stream: Stream, element_frame: bool| {
        let thrown = NullElement {
            element_frame,
            ..null_element(stream, StreamPosition::Line(1), &[])
        };
        let what = String::from_utf8(thrown.exception().ncbi_what()).unwrap();
        let place = what.split_once(".cpp\", ").unwrap().1;
        place.split_once(": Error").unwrap().0.to_string()
    };
    assert_eq!(site(Stream::Xml, false), "line 1272");
    assert_eq!(site(Stream::Xml, true), "line 1296");
    for element_frame in [false, true] {
        assert_eq!(site(Stream::AsnText, element_frame), "line 597");
        assert_eq!(site(Stream::AsnBinary, element_frame), "line 1244");
    }
}

/// `Traced` over `enc` writes a SEQUENCE `Doc` whose member `list` holds one element stated as
/// NULL of the type `element_type` (empty: an anonymous type), inside the named type `named` when
/// there is one, and gives NCBI's throw there.
fn thrown<E: Encoder>(
    mut enc: Traced<E>,
    named: Option<&'static str>,
    element_type: &str,
) -> NullElement {
    enc.begin_document("Doc");
    enc.begin_sequence("Doc");
    enc.member("list", 0);
    if let Some(named) = named {
        enc.begin_named(named);
    }
    enc.begin_list(false);
    enc.null_element(element_type);
    match *enc.take_thrown().expect("the stream throws at the element") {
        super::Thrown::NullElement(null) => null,
        thrown => panic!("not a NULL element: {thrown:?}"),
    }
}

// NCBI reference (598d8ae6): c++/src/serial/objostrxml.cpp:1186-1209
// NCBI reference (598d8ae6): c++/src/serial/objostrxml.cpp:1366-1376
// The frames that the exception names: NCBI's XML stream has a frame for an element of an
// anonymous type and for a named type, none for its containers; the ASN.1 streams the reverse.
#[test]
fn the_xml_frames_of_an_anonymous_element() {
    let mut buf = Vec::new();
    let xml = thrown(Traced::xml(XmlEncoder::archive(&mut buf), 0), None, "");
    assert_eq!(xml.stream, Stream::Xml);
    assert!(xml.element_frame);
    assert_eq!(xml.trace, "Doc.list.E");
    assert_eq!(xml.frames, ["Doc", "list", "[]"]);
    let what = String::from_utf8(xml.exception().ncbi_what()).unwrap();
    assert!(what.contains("objostrxml.cpp\", line 1296: "), "{what}");
    assert!(what.ends_with(" ( at Doc.list.[])\n"), "{what}");

    let mut buf = Vec::new();
    let named = thrown(
        Traced::xml(XmlEncoder::archive(&mut buf), 0),
        Some("Seq-descr"),
        "Seqdesc",
    );
    assert!(!named.element_frame);
    assert_eq!(named.trace, "Doc.list");
    assert_eq!(named.frames, ["Doc", "list", "Seq-descr"]);

    let mut buf = Vec::new();
    let text = thrown(
        Traced::new(AsnTextEncoder::new(&mut buf), 0),
        Some("Seq-descr"),
        "",
    );
    assert_eq!(text.stream, Stream::AsnText);
    assert!(text.element_frame);
    assert_eq!(text.trace, "Doc.list.E");
    assert_eq!(text.frames, ["Doc", "list", "[]", "[]"]);
}

/// Sink that records each `write` call's length and concatenated bytes.
#[derive(Default)]
struct RecordedWrites {
    bytes: Vec<u8>,
    writes: Vec<usize>,
}

impl std::io::Write for RecordedWrites {
    fn write(&mut self, buf: &[u8]) -> std::io::Result<usize> {
        self.bytes.extend_from_slice(buf);
        self.writes.push(buf.len());
        Ok(buf.len())
    }

    fn flush(&mut self) -> std::io::Result<()> {
        Ok(())
    }
}

// NCBI reference (598d8ae6): c++/src/util/strbuffer.cpp:880-898
// A streaming `Traced` (`posting`) drops `OutBuffer` pieces as `flush_to` hands them on, keeping
// piece storage bounded while emitting the exact write boundaries of NCBI's `COStreamBuffer`.
#[test]
fn streaming_traced_drops_handed_pieces_and_preserves_write_boundaries() {
    use crate::report::serial::asn_ber::AsnBinaryEncoder;
    use crate::report::serial::json::JsonEncoder;

    fn write_large<E: Encoder>(enc: &mut E, mut on_elem: impl FnMut(&mut E)) {
        enc.begin_document("Doc");
        enc.begin_sequence("Doc");
        enc.member("items", 0);
        enc.begin_list(false);
        for i in 0..400 {
            enc.element();
            enc.visible_str(format!("item-{i:04}-abcdefghijklmnopqrstuvwxyz0123456789").as_bytes());
            on_elem(enc);
        }
        enc.end_list();
        enc.end_member();
        enc.end_sequence();
        enc.end_document();
    }

    fn check<'a, E: Encoder>(
        mut make: impl FnMut(&'a mut Vec<u8>) -> Traced<E>,
        b1: &'a mut Vec<u8>,
        b2: &'a mut Vec<u8>,
        name: &str,
    ) {
        let mut whole = make(b1);
        let mut whole_bytes = Vec::new();
        write_large(&mut whole, |_| {});
        let want_sizes: Vec<usize> = whole.pieces().iter().map(|p| p.size).collect();
        assert!(want_sizes.len() > 4, "{name}: need multiple buffer pieces");
        whole.flush_to(&mut whole_bytes, true).unwrap();

        let mut streamed = make(b2).posting(|_| Ok(()));
        let mut rec = RecordedWrites::default();
        let mut max_pieces_after_flush = 0;
        let mut flushed_times = 0;
        write_large(&mut streamed, |enc| {
            if enc.buffered() >= 8192 {
                enc.flush_to(&mut rec, false).unwrap();
                max_pieces_after_flush = max_pieces_after_flush.max(enc.pieces().len());
                flushed_times += 1;
            }
        });
        streamed.flush_to(&mut rec, true).unwrap();

        assert!(flushed_times >= 2, "{name}: expected multiple spills");
        assert_eq!(max_pieces_after_flush, 0, "{name}: handed pieces leaked");
        assert!(
            streamed.pieces().is_empty(),
            "{name}: final pieces not dropped"
        );
        assert_eq!(rec.bytes, whole_bytes, "{name}: bytes differ");
        assert_eq!(rec.writes, want_sizes, "{name}: write boundaries differ");
    }

    let (mut t1, mut t2) = (Vec::new(), Vec::new());
    check(
        |b| Traced::new(AsnTextEncoder::new(b), 0),
        &mut t1,
        &mut t2,
        "asn_text",
    );

    let (mut bin1, mut bin2) = (Vec::new(), Vec::new());
    check(
        |b| Traced::new(AsnBinaryEncoder::new(b), 0),
        &mut bin1,
        &mut bin2,
        "asn_binary",
    );

    let (mut x1, mut x2) = (Vec::new(), Vec::new());
    check(
        |b| Traced::xml(XmlEncoder::archive(b), 0),
        &mut x1,
        &mut x2,
        "xml",
    );

    let (mut j1, mut j2) = (Vec::new(), Vec::new());
    check(
        |b| Traced::new(JsonEncoder::new(b), 0),
        &mut j1,
        &mut j2,
        "json",
    );
}

/// The ends of line that the ASN.1 text encoder and the XML object stream count as they write
/// are those of the bytes they hold after every call: those that NCBI's line count counts
/// (`Encoder::eols`: indented ends of line, the ends of line that a VisibleString's wrap inserts
/// at a word end and at the line length, an OCTET STRING's wraps, the XML document's last) and
/// the others (`raw_eols`: a UTF8String's own ends of line, which ASN.1 text writes as they are
/// and XML as `&#xa;`, a delay buffer's, and the separator that ASN.1 text writes after the
/// document). The JSON and binary streams, whose positions are not lines, count none.
#[test]
fn each_encoder_counts_the_ends_of_line_it_writes() {
    use crate::report::serial::asn_ber::AsnBinaryEncoder;
    use crate::report::serial::json::JsonEncoder;
    use crate::utils::byte_search::count_byte;

    fn counts<E: Encoder>(enc: &E, raw: u64, name: &str, step: &str) {
        assert_eq!(enc.raw_eols(), raw, "{name}: {step}: raw");
        assert_eq!(
            enc.eols().map(|eols| eols + enc.raw_eols()),
            Some(count_byte(enc.held(), b'\n') as u64),
            "{name}: {step}"
        );
    }

    // `utf8_raw`: the ends of line that the stream writes as they are for the UTF8String's 3;
    // `end_raw`: those of `end_document` that NCBI's line count does not count.
    fn write_doc<E: Encoder>(enc: &mut E, delayed: &[u8], utf8_raw: u64, end_raw: u64, name: &str) {
        let words: Vec<u8> = b"word ".iter().copied().cycle().take(400).collect();
        let unbroken = vec![b'x'; 300];
        let octets: Vec<u8> = (0..=255).collect();
        let mut raw = 0;
        enc.begin_document("Doc");
        counts(enc, raw, name, "begin_document");
        enc.begin_sequence("Doc");
        counts(enc, raw, name, "begin_sequence");
        enc.member("words", 0);
        enc.visible_str(&words);
        enc.end_member();
        counts(enc, raw, name, "a string wrapped at its word ends");
        enc.member("unbroken", 1);
        enc.visible_str(&unbroken);
        enc.end_member();
        counts(enc, raw, name, "a string wrapped at the line length");
        enc.member("utf8", 2);
        enc.utf8_str(b"one\ntwo\n\nthree");
        enc.end_member();
        raw += utf8_raw;
        counts(enc, raw, name, "a string with ends of line");
        enc.member("octets", 3);
        enc.octets(&octets);
        enc.end_member();
        counts(enc, raw, name, "octets");
        enc.member("delayed", 4);
        enc.delayed(delayed);
        enc.end_member();
        raw += count_byte(delayed, b'\n') as u64;
        counts(enc, raw, name, "a delay buffer");
        enc.member("list", 5);
        enc.begin_list(false);
        for i in 0..3 {
            enc.element();
            enc.int(i);
        }
        enc.end_list();
        enc.end_member();
        counts(enc, raw, name, "a list");
        enc.end_sequence();
        counts(enc, raw, name, "end_sequence");
        enc.end_document();
        raw += end_raw;
        counts(enc, raw, name, "end_document");
    }

    let mut text = Vec::new();
    write_doc(
        &mut AsnTextEncoder::new(&mut text),
        b"{\n    1,\n    2\n  }",
        3,
        1,
        "asn_text",
    );
    assert!(text.windows(8).any(|w| w == b"one\ntwo\n"));
    // About 18 ends of line of the structure, the UTF8String and the delay buffer; the wraps of
    // the 400- and 300-byte strings and the 512 hex digits add more than 10.
    assert!(count_byte(&text, b'\n') > 28, "asn_text: the values wrap");

    let mut xml = Vec::new();
    write_doc(
        &mut XmlEncoder::archive(&mut xml),
        b"\n    <x>1</x>\n    <x>2</x>\n  ",
        0,
        0,
        "xml",
    );
    assert!(xml.windows(11).any(|w| w == b"one&#xa;two"));

    let mut json = Vec::new();
    let mut enc = JsonEncoder::new(&mut json);
    enc.begin_document("Doc");
    enc.end_document();
    assert_eq!(enc.eols(), None, "json");
    let mut binary = Vec::new();
    let mut enc = AsnBinaryEncoder::new(&mut binary);
    enc.begin_document("Doc");
    enc.end_document();
    assert_eq!(enc.eols(), None, "asn_binary");
}

/// A replaced byte's line (the encoder's count, `Encoder::eols`) is the same whether the bytes
/// before it were handed on or are still held, and is 1 + the ends of line before its `#` in the
/// output that NCBI's line count counts, in ASN.1 text (where a string's wraps count and its own
/// ends of line, 2 in each `note`, do not) and in the XML object stream (which writes those as
/// `&#xa;`). Each `flush_to` of a debug build also checks the encoder's counts against the ends
/// of line that it hands on.
#[test]
fn replaced_bytes_keep_their_lines_across_hand_ons() {
    use crate::utils::byte_search::count_byte;

    fn write_posts<E: Encoder>(enc: &mut E, mut after: impl FnMut(&mut E)) {
        enc.begin_document("Doc");
        enc.begin_sequence("Doc");
        enc.member("items", 0);
        enc.begin_list(false);
        for i in 0..300 {
            enc.element();
            enc.begin_sequence("Item");
            enc.member("text", 0);
            enc.visible_str(format!("item {i:03} {}", "word ".repeat(i % 40)).as_bytes());
            enc.end_member();
            enc.member("note", 1);
            enc.utf8_str(format!("line one\nline {i}\n").as_bytes());
            enc.end_member();
            if i % 37 == 5 {
                enc.member("bad", 2);
                enc.visible_str(b"ab\x01cd");
                enc.end_member();
            }
            enc.end_sequence();
            after(enc);
        }
        enc.end_list();
        enc.end_member();
        enc.end_sequence();
        enc.end_document();
    }

    // `note_raw`: the ends of line of each `note` that the stream writes as they are.
    fn check<'a, E: Encoder>(
        make: impl Fn(&'a mut Vec<u8>) -> Traced<E>,
        b1: &'a mut Vec<u8>,
        b2: &'a mut Vec<u8>,
        note_raw: u64,
        name: &str,
    ) {
        let mut whole = make(b1);
        write_posts(&mut whole, |_| {});
        let want = whole.take_replaced_chars();
        let mut whole_bytes = Vec::new();
        whole.flush_to(&mut whole_bytes, true).unwrap();

        let mut streamed = make(b2);
        let mut bytes = Vec::new();
        let mut flushes = 0;
        write_posts(&mut streamed, |enc| {
            if enc.buffered() >= 4096 {
                enc.flush_to(&mut bytes, false).unwrap();
                flushes += 1;
            }
        });
        let got = streamed.take_replaced_chars();
        streamed.flush_to(&mut bytes, true).unwrap();

        assert!(flushes >= 4, "{name}: expected several hand-ons");
        assert_eq!(bytes, whole_bytes, "{name}: bytes differ");
        assert_eq!(got.len(), 8, "{name}: posts");
        assert_eq!(got, want, "{name}: posts differ");
        // The `#` of item `i` follows the `note`s of items 0..=i.
        let items = (0..300u64).filter(|i| i % 37 == 5);
        let lines: Vec<StreamPosition> = whole_bytes
            .windows(5)
            .enumerate()
            .filter(|&(_, five)| five == b"ab#cd")
            .zip(items)
            .map(|((at, _), i)| {
                let eols = count_byte(&whole_bytes[..at], b'\n') as u64;
                StreamPosition::Line(1 + eols - note_raw * (i + 1))
            })
            .collect();
        let posted: Vec<StreamPosition> = got.iter().map(|post| post.position).collect();
        assert_eq!(posted, lines, "{name}: lines of the `#`s");
    }

    let (mut t1, mut t2) = (Vec::new(), Vec::new());
    check(
        |b| Traced::new(AsnTextEncoder::new(b), 0),
        &mut t1,
        &mut t2,
        2,
        "asn_text",
    );
    let (mut x1, mut x2) = (Vec::new(), Vec::new());
    check(
        |b| Traced::xml(XmlEncoder::archive(b), 0),
        &mut x1,
        &mut x2,
        0,
        "xml",
    );
}

/// `drop_front` moves the start of the bytes held past those dropped and removes the bytes
/// dropped only once they are more than those held after them, in one move.
#[test]
fn drop_front_removes_the_bytes_dropped_once_they_outnumber_those_held() {
    use super::drop_front;

    let mut out = b"pre|0123456789".to_vec();
    let (origin, mut start) = (4, 4);
    drop_front(&mut out, origin, &mut start, 3);
    assert_eq!(
        (start, &out[start..]),
        (7, &b"3456789"[..]),
        "3 dropped, 7 held: kept"
    );
    drop_front(&mut out, origin, &mut start, 2);
    assert_eq!(
        (start, &out[start..]),
        (9, &b"56789"[..]),
        "5 dropped, 5 held: kept"
    );
    assert_eq!(out.len(), 14);
    drop_front(&mut out, origin, &mut start, 1);
    assert_eq!(
        (start, &out[..]),
        (4, &b"pre|6789"[..]),
        "6 dropped, 4 held: removed"
    );
    drop_front(&mut out, origin, &mut start, 4);
    assert_eq!((start, &out[..]), (4, &b"pre|"[..]), "all dropped: removed");
}

/// Each encoder drops the bytes handed on by an offset (`drop_front`; the binary encoder removes
/// them, `Encoder::drop_held`), by `drop_held` and by its own partial `flush_to` (after a drop that
/// kept the bytes dropped and after one that removed them): after drops of every size, those that
/// leave more bytes held than dropped and those that leave fewer, it holds what a removal from the
/// front of its buffer leaves (`held`, `held_count`, `buffered`), its document ends as the one
/// written with no drop, and the buffer keeps what preceded the document where the encoder holds
/// none of it (ASN.1 text, XML), or nothing (the binary and JSON streams hold and hand it on with
/// the document). A drop after every element of a `Traced` gives the bytes and the posts, with
/// their lines or offsets, of one hand-on at the end. Each with bytes before the document and with
/// none.
#[test]
fn encoders_drop_the_bytes_handed_on() {
    use crate::report::serial::asn_ber::AsnBinaryEncoder;
    use crate::report::serial::json::JsonEncoder;

    const BEFORE: &[u8] = b"bytes before the document\n";

    fn write_doc<E: Encoder>(enc: &mut E, mut after: impl FnMut(&mut E, usize)) {
        enc.begin_document("Doc");
        enc.begin_sequence("Doc");
        enc.member("items", 0);
        enc.begin_list(false);
        for i in 0..120 {
            enc.element();
            enc.begin_sequence("Item");
            enc.member("text", 0);
            enc.visible_str(format!("item {i:03} {}", "word ".repeat(i % 50)).as_bytes());
            enc.end_member();
            if i % 23 == 7 {
                enc.member("bad", 1);
                enc.visible_str(b"ab\x01cd");
                enc.end_member();
            }
            enc.end_sequence();
            after(enc, i);
        }
        enc.end_list();
        enc.end_member();
        enc.end_sequence();
        enc.end_document();
    }

    /// Drops of 1 to 3 bytes (fewer than held: kept), then all but 1 to 3 (removed), and after
    /// every third element (one of each) the encoder's own partial `flush_to` in place of a drop.
    fn drops<'a, E: Encoder>(
        make: impl Fn(&'a mut Vec<u8>) -> E,
        b1: &'a mut Vec<u8>,
        b2: &'a mut Vec<u8>,
        name: &str,
    ) {
        let mut whole_bytes = Vec::new();
        {
            let mut whole = make(b1);
            write_doc(&mut whole, |_, _| {});
            whole.flush_to(&mut whole_bytes, true).unwrap();
        }
        let mut bytes = Vec::new();
        {
            let mut enc = make(b2);
            write_doc(&mut enc, |enc, i| {
                let held = enc.held().to_vec();
                let at = bytes.len();
                if i % 3 == 2 {
                    enc.flush_to(&mut bytes, false).unwrap();
                } else {
                    let count = if i % 2 == 0 {
                        (1 + i % 3).min(held.len())
                    } else {
                        held.len().saturating_sub(1 + i % 3)
                    };
                    bytes.extend_from_slice(&held[..count]);
                    enc.drop_held(count);
                }
                let count = bytes.len() - at;
                assert_eq!(&bytes[at..], &held[..count], "{name}: element {i}");
                assert_eq!(enc.held(), &held[count..], "{name}: element {i}");
                assert_eq!(enc.buffered(), held.len() - count, "{name}: element {i}");
                assert_eq!(enc.held_count(), held.len() - count, "{name}: element {i}");
            });
            enc.flush_to(&mut bytes, true).unwrap();
        }
        assert_eq!(bytes, whole_bytes, "{name}: bytes differ");
    }

    fn traced<'a, E: Encoder>(
        make: impl Fn(&'a mut Vec<u8>) -> Traced<E>,
        b1: &'a mut Vec<u8>,
        b2: &'a mut Vec<u8>,
        name: &str,
        posts: usize,
    ) {
        let mut whole_bytes = Vec::new();
        let want = {
            let mut whole = make(b1);
            write_doc(&mut whole, |_, _| {});
            let want = whole.take_replaced_chars();
            whole.flush_to(&mut whole_bytes, true).unwrap();
            want
        };
        let mut bytes = Vec::new();
        let got = {
            let mut streamed = make(b2);
            write_doc(&mut streamed, |enc, _| {
                enc.flush_to(&mut bytes, false).unwrap()
            });
            let got = streamed.take_replaced_chars();
            streamed.flush_to(&mut bytes, true).unwrap();
            got
        };
        assert_eq!(bytes, whole_bytes, "{name}: bytes differ");
        assert_eq!(got.len(), posts, "{name}: posts");
        assert_eq!(got, want, "{name}: posts differ");
    }

    for before in [BEFORE, b""] {
        // The buffers after the document: what preceded it, where the encoder held none of it.
        let after = |a: &[u8], b: &[u8], kept: bool, name: &str| {
            assert_eq!(a, b, "{name}: the buffers after the document differ");
            assert_eq!(
                b,
                if kept { before } else { b"" },
                "{name}: the buffer after"
            );
        };
        let bufs = || (before.to_vec(), before.to_vec());
        let (mut a, mut b) = bufs();
        drops(AsnTextEncoder::new, &mut a, &mut b, "asn_text");
        after(&a, &b, true, "asn_text");
        let (mut a, mut b) = bufs();
        drops(AsnBinaryEncoder::new, &mut a, &mut b, "asn_binary");
        after(&a, &b, false, "asn_binary");
        let (mut a, mut b) = bufs();
        drops(JsonEncoder::new, &mut a, &mut b, "json");
        after(&a, &b, false, "json");
        let (mut a, mut b) = bufs();
        drops(XmlEncoder::archive, &mut a, &mut b, "xml");
        after(&a, &b, true, "xml");

        let base = before.len();
        let (mut a, mut b) = bufs();
        traced(
            |b| Traced::new(AsnTextEncoder::new(b), base),
            &mut a,
            &mut b,
            "asn_text",
            5,
        );
        after(&a, &b, true, "traced asn_text");
        let (mut a, mut b) = bufs();
        traced(
            |b| Traced::new(AsnBinaryEncoder::new(b), base),
            &mut a,
            &mut b,
            "asn_binary",
            5,
        );
        after(&a, &b, false, "traced asn_binary");
        let (mut a, mut b) = bufs();
        traced(
            |b| Traced::new(JsonEncoder::new(b), base),
            &mut a,
            &mut b,
            "json",
            0,
        );
        after(&a, &b, false, "traced json");
        let (mut a, mut b) = bufs();
        traced(
            |b| Traced::xml(XmlEncoder::archive(b), base),
            &mut a,
            &mut b,
            "xml",
            5,
        );
        after(&a, &b, true, "traced xml");
    }
}

// NCBI reference (598d8ae6): c++/include/util/strbuffer.inl:315-319, :366-379
// NCBI reference (598d8ae6): c++/src/util/strbuffer.cpp:1139, :1164-1182
// NCBI reference (598d8ae6): c++/src/serial/objostr.cpp:668-673
/// NCBI's line count (`COStreamBuffer::m_Line`) counts the ends of line that its stream writes
/// (`PutEol`, `PutEolAtWordEnd`), not those of a delay buffer's bytes (`Write`) or a UTF8String's
/// own (`PutChar`): a byte replaced after a delay buffer of `k` lines and a UTF8String with `m`
/// ends of line is posted at the line of the document without them, and so is a throw at a NULL
/// element after it (`Encoder::position`), whether the bytes before were handed on or are held.
/// ASN.1 text writes the UTF8String's ends of line as they are, the XML object stream as `&#xa;`.
#[test]
fn a_posts_line_leaves_out_the_ends_of_line_of_delay_buffers_and_strings() {
    use crate::utils::byte_search::count_byte;

    // The line of the `#`, the line of the throw at a NULL element (`throw`) or else the bytes.
    type Lines = (StreamPosition, Option<StreamPosition>, Vec<u8>);
    fn lines<E: Encoder>(
        mut enc: Traced<E>,
        delayed: &[u8],
        utf8: &[u8],
        named: Option<&'static str>,
        hand_on: bool,
        throw: bool,
    ) -> Lines {
        let mut bytes = Vec::new();
        enc.begin_document("Doc");
        enc.begin_sequence("Doc");
        // More than NCBI's buffer holds, so that a hand-on hands bytes on.
        enc.member("fill", 0);
        enc.visible_str("word ".repeat(2000).as_bytes());
        enc.end_member();
        enc.member("names", 1);
        enc.delayed(delayed);
        enc.end_member();
        enc.member("note", 2);
        enc.utf8_str(utf8);
        enc.end_member();
        if hand_on {
            enc.flush_to(&mut bytes, false).unwrap();
            assert!(!bytes.is_empty(), "bytes handed on");
        }
        enc.member("bad", 3);
        enc.visible_str(b"ab\x01cd");
        enc.end_member();
        let posts = enc.take_replaced_chars();
        assert_eq!(posts.len(), 1);
        enc.member("list", 4);
        if let Some(named) = named {
            enc.begin_named(named);
        }
        enc.begin_list(false);
        if throw {
            enc.null_element("");
            let thrown = match *enc.take_thrown().expect("the stream throws at the element") {
                super::Thrown::NullElement(null) => null.position,
                thrown => panic!("not a NULL element: {thrown:?}"),
            };
            return (posts[0].position, Some(thrown), bytes);
        }
        enc.end_list();
        if named.is_some() {
            enc.end_named();
        }
        enc.end_member();
        enc.end_sequence();
        enc.end_document();
        enc.flush_to(&mut bytes, true).unwrap();
        (posts[0].position, None, bytes)
    }

    // `run(delayed, utf8, hand_on, throw)`: `lines` of a new encoder.
    fn check(
        run: impl Fn(&[u8], &[u8], bool, bool) -> Lines,
        delayed: impl Fn(usize) -> Vec<u8>,
        name: &str,
    ) {
        // Without such ends of line, the line of the `#` in the output.
        let (bad, _, bytes) = run(&delayed(0), b"one", false, false);
        let at = bytes.windows(5).position(|five| five == b"ab#cd").unwrap();
        let line = 1 + count_byte(&bytes[..at], b'\n') as u64;
        assert_eq!(bad, StreamPosition::Line(line), "{name}");
        let (_, thrown, _) = run(&delayed(0), b"one", false, true);
        for k in [0, 1, 3] {
            for m in [0, 1, 2] {
                let utf8 = [&b"one"[..], &b"\n".repeat(m)].concat();
                for hand_on in [false, true] {
                    let case = format!("{name}: k {k}, m {m}, hand-on {hand_on}");
                    let got = run(&delayed(k), &utf8, hand_on, true);
                    assert_eq!((got.0, got.1), (bad, thrown), "{case}");
                }
            }
        }
    }

    check(
        |delayed, utf8, hand_on, throw| {
            let mut buf = Vec::new();
            let enc = Traced::new(AsnTextEncoder::new(&mut buf), 0);
            lines(enc, delayed, utf8, Some("Seq-descr"), hand_on, throw)
        },
        |k| format!("{{{} 1 }}", "\n    ".repeat(k)).into_bytes(),
        "asn_text",
    );
    check(
        |delayed, utf8, hand_on, throw| {
            let mut buf = Vec::new();
            let enc = Traced::xml(XmlEncoder::archive(&mut buf), 0);
            lines(enc, delayed, utf8, None, hand_on, throw)
        },
        |k| format!("{}<x>1</x>", "\n    ".repeat(k)).into_bytes(),
        "xml",
    );
}

/// The pieces that NCBI's buffer writes inside a byte block carry the ends of line before it that
/// its line count leaves out (`BufferPiece::raw_eols`, the encoder's `raw_eols`), for the line of
/// a write fault there (`ostream::write_fault_post`); the other pieces carry none.
#[test]
fn byte_block_pieces_carry_the_ends_of_line_that_the_line_count_leaves_out() {
    for k in [0usize, 1, 3] {
        let mut buf = Vec::new();
        let mut enc = Traced::new(AsnTextEncoder::new(&mut buf), 0);
        enc.begin_document("Doc");
        enc.begin_sequence("Doc");
        enc.member("names", 0);
        enc.delayed(format!("{{{} 1 }}", "\n    ".repeat(k)).as_bytes());
        enc.end_member();
        enc.member("note", 1);
        enc.utf8_str(b"one\ntwo");
        enc.end_member();
        enc.member("data", 2);
        enc.octets(&[0x5a; 20_000]);
        enc.end_member();
        enc.end_sequence();
        enc.end_document();
        let (block, other): (Vec<_>, Vec<_>) = enc
            .pieces()
            .iter()
            .partition(|piece| piece.byte_block_trace.is_some());
        assert!(!block.is_empty(), "k {k}: pieces inside the byte block");
        for piece in block {
            assert_eq!(piece.raw_eols, k as u64 + 1, "k {k}: {piece:?}");
        }
        assert!(other.iter().all(|piece| piece.raw_eols == 0), "k {k}");
    }
}

/// A long OCTET STRING written in parts (`write_octets`) through `Traced` gives the writes of
/// NCBI's buffer (`pieces`, with the traces and the ends of line of its byte block) and the bytes
/// of one call that writes the string whole; with its bytes handed on between its parts, the sink
/// gets the same insertions with the same posts between them, all of them or those before one that
/// it refuses, and the encoder holds little.
#[test]
fn an_octet_string_in_parts_is_the_string_in_one_call() {
    use crate::report::serial::asn_ber::AsnBinaryEncoder;
    use std::cell::RefCell;
    use std::io::{Error, ErrorKind, Result, Write};

    /// The bytes held from which the document's bytes are handed on.
    const HOLD: usize = 32 << 10;

    /// Takes each insertion until one goes past `room` bytes, which it refuses.
    struct Sink<'l> {
        log: &'l RefCell<Vec<String>>,
        bytes: Vec<u8>,
        room: usize,
    }
    impl Write for Sink<'_> {
        fn write(&mut self, buf: &[u8]) -> Result<usize> {
            if self.bytes.len() + buf.len() > self.room {
                return Err(Error::from(ErrorKind::BrokenPipe));
            }
            self.log.borrow_mut().push(format!("{} bytes", buf.len()));
            self.bytes.extend_from_slice(buf);
            Ok(buf.len())
        }
        fn flush(&mut self) -> Result<()> {
            Ok(())
        }
    }

    fn document<E: Encoder>(enc: &mut E, fill: usize, octets: impl FnOnce(&mut E)) {
        enc.begin_document("Doc");
        enc.begin_sequence("Doc");
        enc.member("fill", 0);
        enc.visible_str(&vec![b'x'; fill]);
        enc.end_member();
        enc.member("note", 1);
        enc.utf8_str(b"one\ntwo");
        enc.end_member();
        enc.member("posted", 2);
        enc.visible_str(b"a\x01b");
        enc.end_member();
        enc.member("data", 3);
        enc.begin_named("NCBI4na");
        octets(enc);
        enc.end_named();
        enc.end_member();
        enc.end_sequence();
        enc.end_document();
    }

    /// The string `data`, in one call (`whole`) or in parts with `hand_on` between them.
    fn octets<E: Encoder, P: FnMut(&super::ReplacedChar) -> Result<()>>(
        enc: &mut Traced<E, P>,
        data: &[u8],
        whole: bool,
        hand_on: &mut dyn FnMut(&mut Traced<E, P>),
    ) {
        if whole {
            let piece = Piece::Octets {
                first: true,
                last: true,
            };
            enc.call(piece, |inner| inner.octets(data));
        } else {
            write_octets(enc, data, hand_on);
        }
    }

    /// The document's bytes handed on as the archive's writer does: what a sink of `room` bytes
    /// takes, with the posts, its bytes, and the most bytes that the encoder held.
    fn handed<E: Encoder>(
        enc: Traced<E>,
        fill: usize,
        data: &[u8],
        whole: bool,
        room: usize,
    ) -> (Vec<String>, Vec<u8>, usize) {
        let log = RefCell::new(Vec::new());
        let mut enc = enc.posting(|replaced| {
            log.borrow_mut().push(format!("{replaced:?}"));
            Ok(())
        });
        let mut sink = Sink {
            log: &log,
            bytes: Vec::new(),
            room,
        };
        let (mut failed, mut most) = (false, 0);
        document(&mut enc, fill, |enc| {
            let mut hand_on = |enc: &mut Traced<E, _>| {
                most = most.max(enc.buffered());
                if enc.buffered() >= HOLD {
                    if failed {
                        enc.drop_final();
                    } else {
                        failed = enc.flush_to(&mut sink, false).is_err();
                    }
                }
            };
            octets(enc, data, whole, &mut hand_on);
            hand_on(enc);
        });
        if !failed {
            failed = enc.flush_to(&mut sink, true).is_err();
        }
        assert_eq!(failed, room < usize::MAX);
        let bytes = sink.bytes;
        drop(enc);
        (log.into_inner(), bytes, most)
    }

    let data: Vec<u8> = (0..4 * OCTETS_PART + 77)
        .map(|i| (i * 37 + 11) as u8)
        .collect();
    macro_rules! check {
        ($name:literal, $make:expr) => {
            // At 2936 and 2937 NCBI's buffer of the text is full where a part ends, or before the
            // last digit of one; at 4000 the binary string's last part does not fit it.
            for fill in (0..=4096).step_by(409).chain([2936, 2937, 4000]) {
                for length in [0, 1, OCTETS_PART, OCTETS_PART + 1, data.len()] {
                    let data = &data[..length];
                    let case = format!("{}: fill {fill}, length {length}", $name);
                    let [whole, parts] = [true, false].map(|whole| {
                        let mut buf = Vec::new();
                        let mut enc = $make(&mut buf);
                        document(&mut enc, fill, |enc| {
                            octets(enc, data, whole, &mut |_| {});
                        });
                        let pieces = enc.pieces().to_vec();
                        drop(enc);
                        (pieces, buf)
                    });
                    assert_eq!(parts.0, whole.0, "{case}");
                    assert!(parts.1 == whole.1, "{case}: the bytes differ");
                    let bytes = whole.1;
                    if length <= OCTETS_PART {
                        continue;
                    }
                    for room in [usize::MAX, bytes.len() - 60, bytes.len() / 2, fill + 5000] {
                        let [whole, parts] = [true, false]
                            .map(|whole| handed($make(&mut Vec::new()), fill, data, whole, room));
                        assert_eq!(parts.0, whole.0, "{case}, room {room}");
                        assert!(parts.1 == whole.1, "{case}, room {room}: the bytes differ");
                        assert!(bytes.starts_with(&parts.1), "{case}, room {room}");
                        let bound = HOLD + 3 * OCTETS_PART;
                        assert!(parts.2 <= bound, "{case}, room {room}: held {}", parts.2);
                    }
                }
            }
        };
    }
    check!("ASN.1 text", |buf| Traced::new(AsnTextEncoder::new(buf), 0));
    check!("ASN.1 binary", |buf| Traced::new(
        AsnBinaryEncoder::new(buf),
        0
    ));
    check!("XML", |buf| Traced::xml(XmlEncoder::archive(buf), 0));
}
