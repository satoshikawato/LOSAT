use super::{Encoder, NullElement, Stream, StreamPosition, Traced};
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
