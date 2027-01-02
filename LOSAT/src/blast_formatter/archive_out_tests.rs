//! Unit tests for `blast_formatter -outfmt 11` (`archive_out`).

use std::ffi::OsString;

use super::*;
use crate::report::archive::read::options::{BuiltOptions, EProgram, SeqRange, Setter};
use crate::report::serial::asn_types::table::named;

fn fixture_archive(name: &str) -> Vec<u8> {
    std::fs::read(format!(
        "{}/tests/blast_formatter/in/{name}",
        env!("CARGO_MANIFEST_DIR")
    ))
    .unwrap()
}

fn run_bytes(input: &[u8], words: &[&str]) -> (i32, Vec<u8>, String) {
    let mut line: Vec<OsString> = vec!["-archive".into(), "-".into()];
    line.extend(words.iter().map(OsString::from));
    let mut out = Vec::new();
    let mut err = Vec::new();
    let status = super::super::APP.run_with(&line, &mut &input[..], &mut out, &mut err);
    (status, out, String::from_utf8(err).unwrap())
}

fn empty_built(program: EProgram, setters: Vec<Setter>) -> BuiltOptions {
    BuiltOptions {
        program,
        setters,
        entrez_query: None,
        first_db_seq: None,
        final_db_seq: None,
        gi_list: None,
        negative_gi_list: None,
        taxid_list: None,
        negative_taxid_list: None,
        db_filtering_algorithm_id: None,
        db_filtering_algorithm_key: None,
        subject_masking_type: None,
        query_masks: None,
        query_range: SeqRange::EMPTY,
    }
}

#[test]
fn outfmt_11_reemits_subject_archive_and_is_idempotent() {
    let input = fixture_archive("bn.asn");
    let (status, out1, err1) = run_bytes(&input, &["-outfmt", "11"]);
    assert_eq!((status, err1.as_str()), (0, ""));
    let text1 = String::from_utf8(out1.clone()).unwrap();
    assert!(text1.starts_with("Blast4-archive ::= {\n"), "{text1}");
    assert!(
        text1.contains(&format!("ident \"{}\"", crate::wording::LOSAT_VERSION)),
        "{text1}"
    );
    assert!(text1.contains("program \"blastn\""), "{text1}");
    assert!(text1.contains("service \"megablast\""), "{text1}");
    // Feeding the emitted archive back into `blast_formatter -outfmt 11` yields identical bytes.
    let (status2, out2, err2) = run_bytes(&out1, &["-outfmt", "11"]);
    assert_eq!((status2, err2.as_str()), (0, ""));
    assert_eq!(out1, out2);
}

#[test]
fn outfmt_11_updates_hitlist_size_without_pruning_alignments() {
    let input = fixture_archive("bn.asn");
    let (status, out, err) = run_bytes(&input, &["-outfmt", "11", "-max_target_seqs", "1"]);
    assert_eq!(status, 0);
    assert!(err.contains("Examining 5 or more matches"), "{err}");
    let text = String::from_utf8(out).unwrap();
    assert!(
        text.contains("name \"HitlistSize\",\n          value integer 1"),
        "{text}"
    );
    assert!(text.contains("alignments {"), "{text}");
    assert!(text.contains("local str \"Subject_1\""), "{text}");

    let (status0, out0, err0) = run_bytes(&input, &["-outfmt", "11", "-num_alignments", "0"]);
    assert_eq!(status0, 0);
    assert!(err0.contains("Examining 5 or more matches"), "{err0}");
    let text0 = String::from_utf8(out0).unwrap();
    assert!(
        text0.contains("name \"HitlistSize\",\n          value integer 0"),
        "{text0}"
    );
    // Alignments are NOT pruned even with `-num_alignments 0`.
    assert!(text0.contains("local str \"Subject_1\""), "{text0}");
}

#[test]
fn outfmt_11_omits_messages_and_skips_error_archive() {
    let err_archive = fixture_archive("err.asn");
    let (status, out, err) = run_bytes(&err_archive, &["-outfmt", "11"]);
    assert_eq!((status, out.as_slice()), (0, &b""[..]));
    assert!(err.contains("gap existence and extension"), "{err}");

    let bn = String::from_utf8(fixture_archive("bn.asn")).unwrap();
    let with_msg = bn.replacen(
        "\n}\n",
        ",\n  messages {\n    {\n      code 1,\n      message \"Warning: sample note\"\n    }\n  }\n}\n",
        1,
    );
    let (status, out, err) = run_bytes(with_msg.as_bytes(), &["-outfmt", "11"]);
    assert_eq!(status, 0);
    assert_eq!(err, "Warning: sample note\n");
    let text = String::from_utf8(out).unwrap();
    assert!(!text.contains("messages {"), "{text}");
}

#[test]
fn taxid_and_negative_taxid_program_options_match_ncbi() {
    let mut built = empty_built(EProgram::Blastn, vec![]);
    built.taxid_list = Some(vec![9606, 562, 9606]);
    assert_eq!(
        build_program_options(&built, true, None),
        vec![Param::new(
            fields::TAXID_LIST,
            ParamValue::IntegerList(vec![562, 9606])
        )]
    );
    assert!(build_program_options(&built, false, None).is_empty());
    // The query range of `x_Process_Query` comes first, for a database or the subjects.
    let range = |start, end| {
        vec![
            Param::new(fields::REQUIRED_START, ParamValue::Integer(start)),
            Param::new(fields::REQUIRED_END, ParamValue::Integer(end)),
        ]
    };
    assert_eq!(
        build_program_options(&built, false, Some((10, 199))),
        range(10, 199)
    );
    let mut with_taxids = range(-1, 5);
    with_taxids.push(Param::new(
        fields::TAXID_LIST,
        ParamValue::IntegerList(vec![562, 9606]),
    ));
    assert_eq!(
        build_program_options(&built, true, Some((-1, 5))),
        with_taxids
    );

    let mut neg = empty_built(EProgram::Blastn, vec![]);
    neg.negative_taxid_list = Some(vec![9606]);
    assert_eq!(
        build_program_options(&neg, true, None),
        vec![Param::new(
            fields::NEGATIVE_TAXID_LIST,
            ParamValue::IntegerList(Vec::new())
        )]
    );
}

/// A `-subject` archive whose query is the location `location` (ASN.1 text of a Seq-loc).
fn located_subject_archive(location: &str) -> Vec<u8> {
    format!(
        r#"Blast4-archive ::= {{
  request {{
    ident "test",
    body queue-search {{
      program "blastn",
      service "megablast",
      queries seq-loc-list {{
        {location}
      }},
      subject sequences {{
        {{
          id {{
            local str "Subject_1"
          }},
          inst {{
            repr raw,
            mol dna,
            length 4,
            seq-data ncbi2na '00'H
          }}
        }}
      }},
      algorithm-options {{
        {{
          name "EvalueThreshold",
          value cutoff e-value {{ 1, 10, 1 }}
        }}
      }}
    }}
  }},
  results {{
    alignments {{
    }}
  }}
}}
"#
    )
    .into_bytes()
}

#[test]
fn seq_loc_query_that_no_place_holds_is_refused_in_outfmt_11() {
    // NCBI's scope asks its servers for an accession that the subjects do not hold.
    let (status, out, err) = run_bytes(
        &located_subject_archive("whole genbank { accession \"AB000011\", version 1 }"),
        &["-outfmt", "11"],
    );
    assert_eq!(
        (status, out.as_slice(), err),
        (
            1,
            &b""[..],
            format!("Error: {}\n", Refusal::SeqLocQuery.reason())
        )
    );
    // A local id that nothing holds: NCBI follows the null Bioseq handle.
    let (status, out, err) = run_bytes(
        &located_subject_archive("whole local str \"Query_1\""),
        &["-outfmt", "11"],
    );
    assert_eq!((status, out.as_slice()), (1, &b""[..]));
    assert!(
        err.contains("a query location of a local or SRA Seq-id"),
        "{err}"
    );
}

#[test]
fn seq_loc_query_of_a_subject_is_written_in_outfmt_11() {
    // An interval of the subject's local id: the subject Bioseq as the query (`IsLocalId`), and the
    // range of the first location, 2 of its 4 letters.
    let archive = located_subject_archive("int { from 1, to 2, id local str \"Subject_1\" }");
    let end = "{ 1, 10, 1 }\n        }\n      }";
    let range =
        "{ name \"RequiredStart\", value integer 1 }, { name \"RequiredEnd\", value integer 2 }";
    let archive = String::from_utf8(archive).unwrap();
    let archive = archive.replacen(end, &format!("{end}, program-options {{ {range} }}"), 1);
    let (status, out, err) = run_bytes(archive.as_bytes(), &["-outfmt", "11"]);
    assert_eq!((status, err.as_str()), (0, ""));
    let text = String::from_utf8(out).unwrap();
    assert!(
        text.contains("queries bioseq-set {\n        seq-set {\n          seq {\n            id {\n              local str \"Subject_1\""),
        "{text}"
    );
    assert!(
        text.contains("name \"RequiredStart\",\n          value integer 1\n        },\n        {\n          name \"RequiredEnd\",\n          value integer 2"),
        "{text}"
    );
    // Its whole length: no range.
    let (status, out, _) = run_bytes(
        &located_subject_archive("int { from 0, to 3, id local str \"Subject_1\" }"),
        &["-outfmt", "11"],
    );
    assert_eq!(status, 0);
    assert!(!String::from_utf8(out).unwrap().contains("RequiredStart"));
}

/// A Bioseq whose description holds a User-object nested `depth` deep (a field whose data is a
/// list of one field, at each level), read as ASN.1 text.
fn deep_bioseq(depth: usize) -> Value {
    use crate::report::serial::asn_input::Names;
    use crate::report::serial::asn_types::read::read_document;
    let mut text =
        String::from("Bioseq ::= { id { local str \"Q\" }, descr { user { type str \"t\", data { ");
    text.push_str(&"{ label str \"a\", data fields { ".repeat(depth));
    text.push_str("{ label str \"a\", data int 1 }");
    text.push_str(&" } }".repeat(depth));
    text.push_str(" } } }, inst { repr raw, mol aa, length 1 } }");
    let (value, posts) = read_document(text.as_bytes(), named::BIOSEQ, Names::TEST);
    assert!(posts.is_empty(), "{posts:?}");
    value.expect("a Bioseq")
}

/// The most lines that one step of the writer writes here: one call of the encoder, or the start
/// of a member or an element and what its value starts with (at most a Seq-id whole, whose XML of
/// a `local` id has 7 lines).
const STEP_LINES: usize = 8;

/// The archive `doc` written through `enc` with a `flush` that hands the encoder's final bytes on
/// to `out` once it holds `FLUSH_BYTES`, as `Spill` does: the most bytes that the encoder held at a
/// `flush` and at the end.
fn held_handing_on<E: Encoder>(mut enc: E, doc: &ArchiveDoc<'_>, out: &mut Vec<u8>) -> usize {
    let mut most = 0;
    {
        let mut flush = |enc: &mut E| {
            most = most.max(enc.buffered());
            if enc.buffered() >= FLUSH_BYTES {
                enc.flush_to(&mut *out, false)
                    .expect("a Vec takes the bytes");
            }
        };
        write_archive_document(&mut enc, &mut flush, &doc.request, &mut &doc.results, &[])
            .expect("written");
    }
    let most = most.max(enc.buffered());
    enc.flush_to(out, true).expect("a Vec takes the bytes");
    most
}

/// The archive of a blastp search with `bioseq` the query and the subject, and no Seq-align.
fn bioseq_archive(bioseq: Bioseq<'_>) -> ArchiveDoc<'_> {
    ArchiveDoc {
        request: RequestOut {
            program: "blastp",
            service: "plain",
            queries: EmitQueries::Bioseqs(vec![EmitBioseq::Read(bioseq)]),
            subject: EmitSubject::Sequences(vec![bioseq]),
            algorithm_options: &[],
            program_options: Vec::new(),
            step_number: None,
        },
        results: ResultsOut {
            alignments: Vec::new(),
            masks: Vec::new(),
            ka_blocks: [KaBlock::missing(false), KaBlock::missing(true)],
            search_space: 0,
            length_adjustment: 0,
        },
    }
}

/// The request's values as read (`write_read`: a query and a subject Bioseq here) are handed on
/// while they are written: a Bioseq whose description nests 600 deep (some MB of ASN.1 text and
/// XML, whose deepest lines have thousands of bytes of indentation) is written with the bytes of
/// the archive written whole, the encoder holding no more than `FLUSH_BYTES` and 2 + `STEP_LINES`
/// of its longest lines at any `flush`: O(depth), not O(depth^2). Before, each was written in one
/// step and held whole until the `flush` after it.
#[test]
fn the_request_s_values_are_handed_on_while_they_are_written() {
    let value = deep_bioseq(600);
    let doc = bioseq_archive(Bioseq::of(V::new(named::BIOSEQ, &value)));
    let check = |whole: &[u8], handed: &[u8], most: usize, format: &str, lines: bool| {
        assert!(handed == whole, "{format}: the bytes handed on differ");
        if lines {
            let longest = whole.split(|&byte| byte == b'\n').map(<[u8]>::len).max();
            let bound = FLUSH_BYTES + (2 + STEP_LINES) * (longest.unwrap_or(0) + 1);
            assert!(whole.len() > 20 * bound, "{format}: {} bytes", whole.len());
            assert!(most <= bound, "{format}: held {most} > {bound}");
        }
    };
    macro_rules! each_format {
        ($($format:literal, $lines:literal => $new:expr),*) => {$({
            let mut whole = Vec::new();
            let mut enc = $new(&mut whole);
            encode_archive(&mut enc, &doc, &mut |_| {});
            drop(enc);
            let (mut buf, mut handed) = (Vec::new(), Vec::new());
            let most = held_handing_on($new(&mut buf), &doc, &mut handed);
            check(&whole, &handed, most, $format, $lines);
        })*};
    }
    each_format!(
        "ASN.1 text", true => AsnTextEncoder::new,
        "ASN.1 binary", false => AsnBinaryEncoder::new,
        "XML", true => XmlEncoder::archive
    );
}

/// NCBI's pieces of the archive `doc` and its bytes from one encoding that holds them all: what a
/// pass over it (`archive_pass`) must give.
fn held_archive_pieces(
    encoding: ArchiveEncoding,
    doc: &ArchiveDoc<'_>,
) -> (Vec<crate::report::serial::encoder::BufferPiece>, Vec<u8>) {
    fn pieces<E: Encoder>(
        mut enc: Traced<E>,
        doc: &ArchiveDoc<'_>,
    ) -> Vec<crate::report::serial::encoder::BufferPiece> {
        encode_archive(&mut enc, doc, &mut |_| {});
        enc.pieces().to_vec()
    }
    let mut bytes = Vec::new();
    let pieces = match encoding {
        ArchiveEncoding::Text => pieces(Traced::new(AsnTextEncoder::new(&mut bytes), 0), doc),
        ArchiveEncoding::Binary => pieces(Traced::new(AsnBinaryEncoder::new(&mut bytes), 0), doc),
        ArchiveEncoding::Xml => pieces(Traced::xml(XmlEncoder::archive(&mut bytes), 0), doc),
        ArchiveEncoding::Nothing => Vec::new(),
    };
    (pieces, bytes)
}

// NCBI reference (598d8ae6): c++/src/util/strbuffer.cpp:880-898
/// Where the device's first write fails (a full disk), the rest of the archive is encoded with
/// as little memory as where it is handed on (`Spill`, `Encoder::drop_final`): with a Bioseq
/// whose description nests 600 deep, the encoder holds at most `FLUSH_BYTES` and 2 + `STEP_LINES`
/// of its longest lines. The second encoding that decides NCBI's end (`archive_pass`) gives
/// NCBI's pieces of the archive and its bytes as one encoding that holds them all gives them,
/// holding as little. Before, the encoder held every byte after the failed write, and the pass was
/// the encoding that holds them all, its bytes given in one write.
#[test]
fn a_failed_write_of_the_archive_holds_as_little_as_its_hand_on() {
    use crate::report::ostream::FailedDevice;
    use crate::report::serial::out_buffer::HeldPass;
    let value = deep_bioseq(600);
    let doc = bioseq_archive(Bioseq::of(V::new(named::BIOSEQ, &value)));
    for encoding in [
        ArchiveEncoding::Text,
        ArchiveEncoding::Binary,
        ArchiveEncoding::Xml,
    ] {
        let (pieces, whole) = held_archive_pieces(encoding, &doc);
        let mut pass = HeldPass::default();
        archive_pass(encoding, &doc, &mut pass).unwrap();
        assert!(pass.pieces == pieces, "{encoding:?}: the pieces differ");
        assert!(pass.bytes == whole, "{encoding:?}: the bytes differ");
        let mut buf = Vec::new();
        let written = match encoding {
            ArchiveEncoding::Text => write_traced_archive(
                AsnTextEncoder::new(&mut buf),
                &doc,
                &mut FailedDevice::default(),
            ),
            ArchiveEncoding::Binary => write_traced_archive(
                AsnBinaryEncoder::new(&mut buf),
                &doc,
                &mut FailedDevice::default(),
            ),
            _ => write_traced_archive(
                XmlEncoder::archive(&mut buf),
                &doc,
                &mut FailedDevice::default(),
            ),
        };
        assert!(written.is_err(), "{encoding:?}");
        if encoding != ArchiveEncoding::Binary {
            let longest = whole.split(|&byte| byte == b'\n').map(<[u8]>::len).max();
            let bound = FLUSH_BYTES + (2 + STEP_LINES) * (longest.unwrap_or(0) + 1);
            assert!(
                whole.len() > 20 * bound,
                "{encoding:?}: {} bytes",
                whole.len()
            );
            assert!(
                buf.len() <= bound,
                "{encoding:?}: held {} > {bound}",
                buf.len()
            );
            assert!(
                pass.most <= bound,
                "{encoding:?}: the pass held {} > {bound}",
                pass.most
            );
        }
    }
}

/// The `Seq-data` of a Bioseq read from an archive is handed on inside it (`asn_types::write`), as
/// its nests are: the encoder holds little at any `flush`, and the bytes are those of the archive
/// written whole.
#[test]
fn a_long_seq_data_is_handed_on_while_it_is_written() {
    use crate::report::serial::asn_input::Names;
    use crate::report::serial::asn_types::read::read_document;
    let digits = "1248F".repeat(200_000);
    let text = format!(
        "Bioseq ::= {{ id {{ local str \"Q\" }}, inst {{ repr raw, mol na, length 1000000, \
         seq-data ncbi4na '{digits}'H }} }}"
    );
    let (value, posts) = read_document(text.as_bytes(), named::BIOSEQ, Names::TEST);
    assert!(posts.is_empty(), "{posts:?}");
    let value = value.expect("a Bioseq");
    let doc = bioseq_archive(Bioseq::of(V::new(named::BIOSEQ, &value)));
    macro_rules! each_format {
        ($($format:literal => $new:expr),*) => {$({
            let mut whole = Vec::new();
            encode_archive(&mut $new(&mut whole), &doc, &mut |_| {});
            assert!(whole.len() >= 1_000_000, "{}", $format);
            let (mut buf, mut handed) = (Vec::new(), Vec::new());
            let most = held_handing_on($new(&mut buf), &doc, &mut handed);
            assert!(handed == whole, "{}: the bytes handed on differ", $format);
            assert!(most <= 100_000, "{}: held {most}", $format);
        })*};
    }
    each_format!(
        "ASN.1 text" => |buf| Traced::new(AsnTextEncoder::new(buf), 0),
        "ASN.1 binary" => |buf| Traced::new(AsnBinaryEncoder::new(buf), 0),
        "XML" => |buf| Traced::xml(XmlEncoder::archive(buf), 0)
    );
}
