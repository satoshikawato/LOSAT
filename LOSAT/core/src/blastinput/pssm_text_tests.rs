//! Tests of the ASN.1 text PSSM reader (`pssm_text.rs`) and of the writer it pairs with
//! (`report::serial::pssm`).

use super::*;
use crate::report::serial::pssm::{asn_text, PssmWithParameters, SeqEntry};

fn fixture(name: &str) -> std::path::PathBuf {
    std::path::Path::new(concat!(env!("CARGO_MANIFEST_DIR"), "/.."))
        .join("tests/fixtures")
        .join(name)
}

/// A gzip-compressed fixture, inflated.
fn gunzip(name: &str) -> Vec<u8> {
    use std::io::Read as _;
    let file = std::fs::File::open(fixture(name)).unwrap();
    let mut out = Vec::new();
    flate2::read::GzDecoder::new(file)
        .read_to_end(&mut out)
        .unwrap();
    out
}

/// Asserts that `written` is `expected`, naming the first line where they differ.
fn assert_same_text(written: &[u8], expected: &[u8], what: &str) {
    if written == expected {
        return;
    }
    let mut written_lines = written.split(|&byte| byte == b'\n');
    for (number, line) in expected.split(|&byte| byte == b'\n').enumerate() {
        let other = written_lines.next().unwrap_or_default();
        assert_eq!(
            String::from_utf8_lossy(other),
            String::from_utf8_lossy(line),
            "{what}: line {}",
            number + 1
        );
    }
    panic!(
        "{what}: {} bytes written, {} expected",
        written.len(),
        expected.len()
    );
}

fn real_of(text: &str) -> f64 {
    let document = format!(
        "PssmWithParameters ::= {{ pssm {{ numRows 1, numColumns 1, finalData {{ scores {{ 1 }}, lambda {text}, kappa {{ 0, 10, 0 }}, h {{ 0, 10, 0 }} }} }} }}"
    );
    read_pssm_with_parameters(document.as_bytes())
        .unwrap()
        .pssm
        .final_data
        .unwrap()
        .lambda
}

// NCBI reference (598d8ae6): c++/src/serial/objistrasn.cpp:801-857 (cited at `Reader::real`):
// `mantissa * pow(10.0, exp)` with glibc's `pow`, 0 as read, the clamps to DBL_MIN and DBL_MAX
// of the magnitude, the sign put back after them, and the word forms. The expected bits are the
// products computed with glibc 2.39's `pow` (Python's `math.pow`).
#[test]
fn reals_are_read_with_ncbis_arithmetic() {
    for (text, bits) in [
        // kappa of NCBI 2.17.0 `rnd.p`; the frequency ratio 1 of `pssm_freq_ratios.asn`.
        ("{ 459597639216676, 10, -16 }", 0x3fa7_8809_c5f3_6d45u64),
        ("{ 576481676635514, 10, -16 }", 0x3fad_840f_8594_1c3f),
        ("{ 267, 10, -3 }", 0x3fd1_1687_2b02_0c4a),
        ("{ 765945647632464, 10, -15 }", 0x3fe8_82a0_7263_0a05),
        // glibc's pow(10, 23) is the double above 10^23's nearest.
        ("{ 3, 10, 23 }", 0x44cf_c384_2bd1_f072),
        // More than 18 digits, which `StringToDoublePosix` adds up in x87 extended precision
        // (`third`; NCBI's corelib, swebok-improve-20261105/sw8/nfix/probe/x87).
        ("{ 1234567890123456789, 10, 0 }", 0x43b1_2210_f47d_e981),
        ("{ 12345678901234567890123, 10, 0 }", 0x4484_ea15_b273_b38a),
    ] {
        assert_eq!(real_of(text).to_bits(), bits, "{text}");
    }
    assert_eq!(real_of("{ -1, 10, 0 }"), -1.0);
    assert_eq!(real_of("{ 0, 10, 0 }").to_bits(), 0);
    assert_eq!(real_of("{ -0, 10, 0 }").to_bits(), (-0.0f64).to_bits());
    assert_eq!(real_of("{ 0, 10, 400 }").to_bits(), 0);
    assert_eq!(real_of("{ 1, 10, -400 }"), f64::MIN_POSITIVE);
    assert_eq!(real_of("{ -5, 10, -400 }"), -f64::MIN_POSITIVE);
    assert_eq!(real_of("{ 1, 10, 400 }"), f64::MAX);
    assert_eq!(real_of("{ -1, 10, 400 }"), -f64::MAX);
    assert_eq!(real_of("{ 3, 2, 4 }"), 48.0);
    assert_eq!(real_of("{ +7, 10, 1 }"), 70.0);
    assert_eq!(real_of("PLUS-INFINITY"), f64::INFINITY);
    assert_eq!(real_of("minus-infinity"), f64::NEG_INFINITY);
    // `HUGE_VAL/HUGE_VAL` of NCBI's x86-64 builds: the sign bit set (`ncbi_str::NCBI_NAN`;
    // PS16d review oracle O2 `a_nan` prints `-nan`), also for the word form `nan`.
    assert!(real_of("NOT-A-NUMBER").is_nan() && real_of("NOT-A-NUMBER").is_sign_negative());
    assert!(real_of("nan").is_nan() && real_of("nan").is_sign_negative());
    assert_eq!(real_of("0.5"), 0.5);
    assert_eq!(real_of("-2.5e3"), -2500.0);
    assert_eq!(real_of("00.25"), 0.25);
    // -3 + 2147483647 is in range: far above DBL_MAX, which the word form clamps
    // (`fDecimalPosixFinite`).
    assert_eq!(real_of("0.005e2147483647"), f64::MAX);
    assert_eq!(real_of("-0.005e2147483647"), -f64::MAX);
    // -3 - 2147483647 is not: NCBI's `int` overflows (undefined behaviour; NCBI's corelib wraps
    // it to 2147483647 and gives DBL_MAX). LOSAT's widened exponent, -2147483650, is below -614:
    // 0, which the word form makes DBL_MIN (the Owner's rule of 2026-10-10 for NCBI's signed
    // overflows; line SW, SW8).
    assert_eq!(real_of("0.005e-2147483647"), f64::MIN_POSITIVE);
    assert_eq!(real_of("-0.005e-2147483647"), -f64::MIN_POSITIVE);
    for bad in ["{ 1, 3, 0 }", "{ -, 10, 0 }", "{ 1, 10 }"] {
        let document = format!(
            "PssmWithParameters ::= {{ pssm {{ numRows 1, numColumns 1, finalData {{ scores {{ 1 }}, lambda {bad}, kappa {{ 0, 10, 0 }}, h {{ 0, 10, 0 }} }} }} }}"
        );
        assert!(
            read_pssm_with_parameters(document.as_bytes()).is_err(),
            "{bad}"
        );
    }
}

// NCBI reference (598d8ae6): c++/src/serial/objistrasn.cpp:845-846 (cited at `Reader::real`):
// `pow` of 10.0 as a `double` to `exp`, which the table of `libm_pow10` stands for.
#[test]
#[cfg(all(target_os = "linux", target_env = "gnu"))]
fn libm_pow10_is_glibcs_pow() {
    use crate::report::serial::asn_text_reader::libm_pow10;
    use crate::utils::glibc_fma_libm::GlibcLibm;

    for exp in -400..=400 {
        let pow = 10f64.glibc_pow(f64::from(exp));
        assert_eq!(libm_pow10(exp).to_bits(), pow.to_bits(), "10^{exp}");
    }
    assert_eq!(libm_pow10(i32::MIN), 0.0);
    assert_eq!(libm_pow10(i32::MAX), f64::INFINITY);
}

/// A PSSM of two rows and one column, with the members psiblast writes.
fn small_pssm(title: &[u8]) -> PssmWithParameters {
    use crate::report::serial::pssm::*;
    PssmWithParameters {
        pssm: Pssm {
            is_protein: Some(true),
            identifier: None,
            num_rows: 2,
            num_columns: 1,
            row_labels: None,
            by_row: Some(false),
            query: Some(SeqEntry::Seq(Box::new(PssmQuery {
                ids: vec![crate::seqid::ParsedSeqId::Local(ObjectId::Str(
                    b"Query_7".to_vec(),
                ))],
                descr: Some(vec![Seqdesc::Title(title.to_vec())]),
                inst: SeqInst::new(
                    ("raw", 2),
                    ("aa", 3),
                    Some(1),
                    Some(SeqData::Ncbistdaa(vec![12])),
                ),
                annot: None,
            }))),
            intermediate_data: Some(PssmIntermediateData {
                weighted_res_freqs_per_pos: Some(vec![0.0, 0.25]),
                freq_ratios: vec![0.0, 1.5],
                information_content: Some(vec![-1.0]),
                gapless_column_weights: Some(vec![0.0]),
                sigma: Some(vec![2.0]),
                interval_sizes: Some(vec![3]),
                num_matching_seqs: Some(vec![2]),
                ..PssmIntermediateData::default()
            }),
            final_data: Some(PssmFinalData {
                scores: vec![-32768, 5],
                lambda: 0.267,
                kappa: 0.041,
                h: 0.14,
                scaling_factor: None,
                lambda_ungapped: Some(-1.0),
                kappa_ungapped: Some(-1.0),
                h_ungapped: Some(-1.0),
                word_score_threshold: None,
            }),
        },
        params: Some(PssmParameters {
            pseudocount: Some(0),
            rpsdbparams: Some(FormatRpsDbParameters {
                matrix_name: b"BLOSUM62".to_vec(),
                gap_open: Some(11),
                gap_extend: Some(1),
            }),
            ..PssmParameters::default()
        }),
    }
}

const SMALL_PSSM: &str = r#"PssmWithParameters ::= {
  pssm {
    isProtein TRUE,
    numRows 2,
    numColumns 1,
    byRow FALSE,
    query seq {
      id {
        local str "Query_7"
      },
      descr {
        title "a ""quoted"" title"
      },
      inst {
        repr raw,
        mol aa,
        length 1,
        seq-data ncbistdaa '0C'H
      }
    },
    intermediateData {
      weightedResFreqsPerPos {
        { 0, 10, 0 },
        { 25, 10, -2 }
      },
      freqRatios {
        { 0, 10, 0 },
        { 15, 10, -1 }
      },
      informationContent {
        { -1, 10, 0 }
      },
      gaplessColumnWeights {
        { 0, 10, 0 }
      },
      sigma {
        { 2, 10, 0 }
      },
      intervalSizes {
        3
      },
      numMatchingSeqs {
        2
      }
    },
    finalData {
      scores {
        -32768,
        5
      },
      lambda { 267, 10, -3 },
      kappa { 41, 10, -3 },
      h { 14, 10, -2 },
      lambdaUngapped { -1, 10, 0 },
      kappaUngapped { -1, 10, 0 },
      hUngapped { -1, 10, 0 }
    }
  },
  params {
    pseudocount 0,
    rpsdbparams {
      matrixName "BLOSUM62",
      gapOpen 11,
      gapExtend 1
    }
  }
}
"#;

// NCBI reference (598d8ae6): c++/src/algo/blast/api/pssm_engine.cpp:632-778 (cited at
// `algorithm::psiblast::pssm::pssm_with_parameters`) and c++/src/objects/scoremat/scoremat.asn
// (the member order): the members that psiblast sets, in the module's order, the defaults that
// it sets written, and a quote of the title doubled.
#[test]
fn a_pssm_is_written_in_the_modules_order_and_read_back() {
    let value = small_pssm(b"a \"quoted\" title");
    let text = asn_text(&value).unwrap();
    assert_eq!(String::from_utf8(text.clone()).unwrap(), SMALL_PSSM);
    assert_eq!(read_pssm_with_parameters(&text).unwrap(), value);
}

// NCBI reference (598d8ae6): c++/src/serial/objistrasn.cpp:938-986, 1477-1538 and 207-274
// (cited at `Reader::string`, `Reader::octets` and `Reader::skip_white_space`): a string joins
// its lines, an OCTET STRING its hex digits across lines, and comments and white space between
// the values are skipped.
#[test]
fn strings_octets_and_comments_are_read_as_ncbi_reads_them() {
    let wrapped = SMALL_PSSM
        .replace(
            "title \"a \"\"quoted\"\" title\"",
            "title \"a \"\"quo\r\nted\"\" title\" -- a comment -- ",
        )
        .replace("'0C'H", "'0\nC'H")
        .replace("numRows 2,", "numRows 2, -- to the end of the line\n\t");
    let read = read_pssm_with_parameters(wrapped.as_bytes()).unwrap();
    assert_eq!(read, small_pssm(b"a \"quoted\" title"));
    // An odd number of hex digits: the last one is the high half of a byte.
    let odd = SMALL_PSSM.replace("'0C'H", "'0C1'H");
    let read = read_pssm_with_parameters(odd.as_bytes()).unwrap();
    let query = read.pssm.query.and_then(SeqEntry::into_seq).unwrap();
    assert_eq!(
        query.inst.seq_data,
        Some(crate::report::serial::pssm::SeqData::Ncbistdaa(vec![
            0x0C, 0x10
        ]))
    );
}

// The reader's errors are NCBI's `CSerialException` for the grammar (an unknown type, a bad value,
// a text cut short, members out of order). What NCBI reads and the PSSM search does not take is
// read as it is (a query Seq-entry set, Seq-data of another alphabet): NCBI's object manager takes
// it before NCBI reads it, and the search refuses it after (`in_pssm::psi_search_and_object`).
#[test]
fn errors_are_ncbis_classes_and_what_the_search_does_not_take_is_kept() {
    let serial = |text: &str| {
        matches!(
            read_pssm_with_parameters(text.as_bytes()),
            Err(PssmReadError::Ncbi(ReadError::Serial(_)))
        )
    };
    assert!(serial("Seq-entry ::= { }"));
    assert!(serial(&SMALL_PSSM.replace("byRow FALSE", "byRow MAYBE")));
    assert!(serial(&SMALL_PSSM[..SMALL_PSSM.len() / 2]));
    assert!(serial(&SMALL_PSSM.replace(
        "    numRows 2,\n    numColumns 1,",
        "    numColumns 1,\n    numRows 2,",
    )));
    // `set` read as a Bioseq-set: the Bioseq's members are not its members.
    assert!(serial(&SMALL_PSSM.replace("query seq {", "query set {")));
    let set = SMALL_PSSM.replace(
        &SMALL_PSSM[SMALL_PSSM.find("    query seq {").unwrap()
            ..SMALL_PSSM.find("    intermediateData").unwrap()],
        "    query set {\n      seq-set {\n      }\n    },\n",
    );
    match read_pssm_with_parameters(set.as_bytes())
        .unwrap()
        .pssm
        .query
    {
        Some(SeqEntry::Set(_)) => {}
        other => panic!("{other:?}"),
    }
    // An element of the query's `id` stated as `NULL` is refused (NCBI's object manager
    // dereferences it); one of its `descr` is kept (`Seqdesc::Empty`), and one of another list
    // is the reader's `Value::Null` (probe D3c-3b probe4, probe6, probe7).
    let null_id = SMALL_PSSM.replace(
        "        local str \"Query_7\"\n",
        "        local str \"Query_7\",\n        NULL\n",
    );
    match read_pssm_with_parameters(null_id.as_bytes()) {
        Err(PssmReadError::Refused(what)) => assert!(
            what.starts_with("an element of PssmWithParameters.pssm.query.seq.id stated as NULL"),
            "{what}"
        ),
        other => panic!("{other:?}"),
    }
    let null_descr = SMALL_PSSM.replace(
        "        title \"a \"\"quoted\"\" title\"\n",
        "        NULL,\n        title \"a\"\n",
    );
    let query = read_pssm_with_parameters(null_descr.as_bytes())
        .unwrap()
        .pssm
        .query
        .and_then(SeqEntry::into_seq)
        .unwrap();
    assert_eq!(
        query.descr,
        Some(vec![
            crate::report::serial::pssm::Seqdesc::Empty,
            crate::report::serial::pssm::Seqdesc::Title(b"a".to_vec())
        ])
    );
    let null_hist = SMALL_PSSM.replace(
        "        seq-data ncbistdaa '0C'H\n",
        "        seq-data ncbistdaa '0C'H,\n        hist {\n          replaces {\n            ids {\n              NULL\n            }\n          }\n        }\n",
    );
    assert!(read_pssm_with_parameters(null_hist.as_bytes())
        .unwrap()
        .pssm
        .query
        .and_then(SeqEntry::into_seq)
        .unwrap()
        .inst
        .hist
        .is_some());
    let ncbi8aa = SMALL_PSSM.replace("seq-data ncbistdaa", "seq-data ncbi8aa");
    let query = read_pssm_with_parameters(ncbi8aa.as_bytes())
        .unwrap()
        .pssm
        .query
        .and_then(SeqEntry::into_seq)
        .unwrap();
    assert!(matches!(
        query.inst.seq_data,
        Some(crate::report::serial::pssm::SeqData::Other(_))
    ));
}

// NCBI reference (598d8ae6): c++/src/objects/seq/seq.asn:346-358,400-405
// The nucleotide codings that makeprofiledb's database writer converts (row PS10d: IUPACna, a
// StringStore; NCBI2na and NCBI4na, OCTET STRINGs) are typed: read from ASN.1 text and from ASN.1
// binary, and written by the typed writer as the generic writer writes the value it read before
// (the same bytes in text and in binary).
#[test]
fn nucleotide_seq_data_is_typed_and_written_as_the_generic_writer_writes_it() {
    use crate::report::serial::asn_ber::AsnBinaryEncoder;
    use crate::report::serial::encoder::Encoder;
    use crate::report::serial::pssm::{write_value, SeqData};
    let binary = |value: &PssmWithParameters| {
        let mut out = Vec::new();
        let mut enc = AsnBinaryEncoder::new(&mut out);
        write_value(&mut enc, value, &mut |_| {});
        assert_eq!(enc.error(), None);
        drop(enc);
        out
    };
    fn data_of(value: &mut PssmWithParameters) -> &mut Option<SeqData> {
        &mut value
            .pssm
            .query
            .as_mut()
            .and_then(SeqEntry::seq_mut)
            .unwrap()
            .inst
            .seq_data
    }
    for (data, typed, generic) in [
        (
            "seq-data iupacna \"ACGTn\"",
            SeqData::Iupacna(b"ACGTn".to_vec()),
            Value::Str(b"ACGTn".to_vec()),
        ),
        (
            "seq-data ncbi2na '1B'H",
            SeqData::Ncbi2na(vec![0x1b]),
            Value::Octets(vec![0x1b]),
        ),
        (
            "seq-data ncbi4na '1248F0'H",
            SeqData::Ncbi4na(vec![0x12, 0x48, 0xf0]),
            Value::Octets(vec![0x12, 0x48, 0xf0]),
        ),
    ] {
        let text = SMALL_PSSM.replace("seq-data ncbistdaa '0C'H", data);
        let mut read = read_pssm_with_parameters(text.as_bytes()).unwrap();
        assert_eq!(data_of(&mut read).as_ref(), Some(&typed), "{data}");
        assert_eq!(asn_text(&read).unwrap(), text.as_bytes(), "{data}");
        let mut as_generic = read.clone();
        let (_, tag, _) = typed.variant();
        *data_of(&mut as_generic) = Some(SeqData::Other(Value::Choice(
            u16::from(tag),
            Box::new(generic),
        )));
        assert_eq!(asn_text(&as_generic).unwrap(), text.as_bytes(), "{data}");
        let ber = binary(&read);
        assert_eq!(ber, binary(&as_generic), "{data}");
        assert_eq!(read_pssm_binary(&ber).result.unwrap(), read, "{data}");
    }
}

// Every member NCBI's object keeps is kept and written back (psiblast `-in_pssm` with
// `-out_pssm` writes the object it read: NCBI 2.17.0 probes of PS5b and SURVEY_D3 c01-c19 of line
// RG series F; the generic writer, line RG item D3-2), and an empty `descr` is NCBI's error
// (`CSeq_descr::PostRead`, `asn_types::hooks`; NCBI: "Unrecognized format for PSSM").
#[test]
fn kept_members_are_written_back_and_an_empty_descr_is_an_error() {
    let round_trip = |text: &str| {
        let value = read_pssm_with_parameters(text.as_bytes()).unwrap();
        assert_eq!(String::from_utf8(asn_text(&value).unwrap()).unwrap(), text);
        value
    };
    round_trip(SMALL_PSSM);
    let edited = SMALL_PSSM
        .replace(
            "title \"a \"\"quoted\"\" title\"",
            "title \"a \"\"quoted\"\" title\",\n        comment \"a note\"",
        )
        .replace("length 1,", "length 1,\n        topology linear,")
        .replace(
            "      gapExtend 1\n    }\n  }",
            "      gapExtend 1\n    },\n    constraints {\n      nblocks 0,\n      blocks {\n      },\n      loops {\n      }\n    }\n  }",
        );
    let value = round_trip(&edited);
    let query = value.pssm.query.as_ref().and_then(SeqEntry::seq).unwrap();
    assert_eq!(query.titles(), [&b"a \"quoted\" title"[..]]);
    assert_eq!(query.inst.topology, Some(1));
    let annot = SMALL_PSSM.replace(
        "        seq-data ncbistdaa '0C'H\n      }\n",
        "        seq-data ncbistdaa '0C'H\n      },\n      annot {\n        {\n          data ftable {\n          }\n        }\n      }\n",
    );
    assert!(round_trip(&annot)
        .pssm
        .query
        .and_then(SeqEntry::into_seq)
        .unwrap()
        .annot
        .is_some());
    let molinfo = SMALL_PSSM.replace(
        "title \"a \"\"quoted\"\" title\"",
        "molinfo {\n          biomol peptide\n        },\n        title \"a \"\"quoted\"\" title\"",
    );
    assert!(round_trip(&molinfo)
        .pssm
        .query
        .and_then(SeqEntry::into_seq)
        .unwrap()
        .has_molinfo());
    let empty = SMALL_PSSM.replace("        title \"a \"\"quoted\"\" title\"\n", "");
    let error = read_pssm_with_parameters(empty.as_bytes()).unwrap_err();
    assert!(
        matches!(&error, PssmReadError::Ncbi(ReadError::Serial(e))
            if e.get_msg() == b"empty Seq-descr is not allowed"),
        "{error:?}"
    );
}

// NCBI's unit-test data c++/src/algo/blast/unit_tests/api/data/pssm_freq_ratios.asn (read by
// psiblast_unit_test.cpp:105): a query with a gi and a swissprot id and descriptors besides its
// title, frequency ratios of 26 rows, the parameters without gap costs.
#[test]
fn ncbis_pssm_with_frequency_ratios_is_read() {
    use crate::report::serial::pssm::SeqData;
    use crate::seqid::model::{ParsedSeqId, TextseqId};
    let value = read_pssm_with_parameters(&gunzip("pssm/pssm_freq_ratios.asn.gz")).unwrap();
    let pssm = &value.pssm;
    assert_eq!((pssm.num_rows, pssm.num_columns), (26, 232));
    assert_eq!((pssm.is_protein, pssm.by_row), (Some(true), Some(false)));
    let query = pssm.query.as_ref().and_then(SeqEntry::seq).unwrap();
    assert_eq!(
        query.ids,
        vec![
            ParsedSeqId::Gi(129295),
            ParsedSeqId::Swissprot(TextseqId {
                name: Some(b"OVALX_CHICK".to_vec()),
                accession: Some(b"P01013".to_vec()),
                release: None,
                version: None,
            }),
        ]
    );
    assert_eq!(query.titles(), [&b"Gene X protein (Ovalbumin-related)"[..]]);
    assert_eq!(query.inst.repr, ("raw", 2));
    assert_eq!(query.inst.mol, ("aa", 3));
    assert_eq!(query.inst.length, Some(232));
    let Some(SeqData::Ncbistdaa(letters)) = &query.inst.seq_data else {
        panic!("ncbistdaa expected");
    };
    assert_eq!(letters.len(), 232);
    assert_eq!(&letters[..4], &[0x0F, 0x09, 0x0A, 0x04]);
    assert_eq!(letters[231], 0x0E);
    let data = pssm.intermediate_data.as_ref().unwrap();
    assert_eq!(data.freq_ratios.len(), 232 * 26);
    assert_eq!(data.freq_ratios[0], 0.0);
    assert_eq!(data.freq_ratios[1].to_bits(), 0x3fad_840f_8594_1c3f);
    assert!(data.weighted_res_freqs_per_pos.is_none());
    assert!(pssm.final_data.is_none());
    let params = value.params.as_ref().unwrap();
    assert_eq!(params.pseudocount, Some(9));
    let rps = params.rpsdbparams.as_ref().unwrap();
    assert_eq!(rps.matrix_name, b"BLOSUM62");
    assert_eq!((rps.gap_open, rps.gap_extend), (None, None));
    assert!(pssm.identifier.is_none() && pssm.row_labels.is_none());
}

// NCBI's unit-test data c++/src/algo/blast/unit_tests/api/data/pssm_zero_fratios.asn (read by
// psiblast_unit_test.cpp:1183-1205): no query, no parameters, the defaults not written, all
// frequency ratios 0, and the final data. Every member is one the reader keeps, so writing the
// value gives NCBI's bytes back, up to the empty line that ends the file (after the object and
// its separator, which the reader does not read).
#[test]
fn ncbis_pssm_with_zero_frequency_ratios_reads_and_writes_back() {
    let text = gunzip("pssm/pssm_zero_fratios.asn.gz");
    let value = read_pssm_with_parameters(&text).unwrap();
    let pssm = &value.pssm;
    assert_eq!((pssm.num_rows, pssm.num_columns), (28, 232));
    assert_eq!((pssm.is_protein, pssm.by_row), (None, None));
    assert!(pssm.query.is_none() && value.params.is_none());
    let data = pssm.intermediate_data.as_ref().unwrap();
    assert_eq!(data.freq_ratios.len(), 232 * 28);
    assert!(data.freq_ratios.iter().all(|&ratio| ratio.to_bits() == 0));
    let final_data = pssm.final_data.as_ref().unwrap();
    assert_eq!(final_data.scores.len(), 232 * 28);
    assert_eq!(final_data.lambda, 0.0);
    assert_eq!(final_data.kappa.to_bits(), 0x3fa4_9d6e_3994_5758);
    assert_eq!(final_data.h, 0.0);
    assert!(text.ends_with(b"}\n\n"));
    assert_same_text(
        &asn_text(&value).unwrap(),
        &text[..text.len() - 1],
        "pssm_zero_fratios.asn",
    );
}

// NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:385-396 (cited at
// `report::serial::pssm`): psiblast's `-out_pssm` files from NCBI 2.17.0 (`db.ps.asn.*` rows of
// LOSAT/tests/db_search_manifest/psiblast.tsv, frozen when 64 KB or less), without the diagnostics of
// `-out_ascii_pssm` (`rnd`) and with them (`tkrnd`: the second query's), read and written again.
#[test]
fn psiblasts_pssm_files_read_and_write_back_byte_for_byte() {
    for name in ["db.ps.asn.rnd.6.asn", "db.ps.asn.tkrnd.6.asn"] {
        let text = std::fs::read(fixture("db_search").join(name)).unwrap();
        let value = read_pssm_with_parameters(&text).unwrap();
        assert_same_text(&asn_text(&value).unwrap(), &text, name);
        let data = value.pssm.intermediate_data.as_ref().unwrap();
        assert_eq!(
            data.information_content.is_some(),
            name.contains("tkrnd"),
            "{name}"
        );
    }
}

/// Reads every file of the directories in `PSSM_TEXT_DIRS` (separated by `:`) whose name ends in
/// `.asn`, `.smp` or `.pssm` and checks that writing it again gives its bytes (the PSSMs that NCBI
/// 2.17.0 psiblast wrote in step 1 of PS3 and the survey's profiles). Run by hand:
/// `PSSM_TEXT_DIRS=... cargo test --lib -- --ignored pssm_files_of_a_directory`.
#[test]
#[ignore = "reads the files of local directories (PSSM_TEXT_DIRS)"]
fn pssm_files_of_a_directory_read_and_write_back() {
    let dirs = std::env::var("PSSM_TEXT_DIRS").expect("PSSM_TEXT_DIRS");
    let mut paths = Vec::new();
    for dir in dirs.split(':') {
        let mut stack = vec![std::path::PathBuf::from(dir)];
        while let Some(dir) = stack.pop() {
            for entry in std::fs::read_dir(&dir).unwrap() {
                let path = entry.unwrap().path();
                if path.is_dir() {
                    stack.push(path);
                } else if path
                    .extension()
                    .is_some_and(|ext| ext == "asn" || ext == "smp" || ext == "pssm")
                    || path
                        .file_name()
                        .is_some_and(|name| name.to_string_lossy().contains(".asn."))
                {
                    paths.push(path);
                }
            }
        }
    }
    paths.sort();
    let mut failures = Vec::new();
    for path in &paths {
        let text = std::fs::read(path).unwrap();
        if !text.starts_with(b"PssmWithParameters") {
            continue;
        }
        match read_pssm_with_parameters(&text) {
            Ok(value) => {
                if asn_text(&value).unwrap() != text {
                    failures.push(format!("{}: written back differently", path.display()));
                }
            }
            Err(error) => failures.push(format!("{}: {error:?}", path.display())),
        }
        eprintln!("read {}", path.display());
    }
    assert!(failures.is_empty(), "{failures:#?}");
    assert!(!paths.is_empty());
}

/// Each post's text apart from where it was posted (`line N` in text, `byte N` in binary).
fn post_texts(posts: &[Post]) -> Vec<String> {
    posts
        .iter()
        .map(|post| match post {
            Post::BadChar(replaced) => {
                format!("BadChar({}, {:#x})", replaced.trace, replaced.byte)
            }
            other => format!("{other:?}"),
        })
        .collect()
}

/// `debug` (a value's `{:?}`) with each REAL in it written to 15 significant digits, the digits
/// that datatool writes of a REAL in ASN.1 binary (`DBL_DIG`).
fn reals_to_15_digits(debug: &str) -> String {
    let mut out = String::with_capacity(debug.len());
    let mut rest = debug;
    while let Some(start) = rest.find(|c: char| c.is_ascii_digit() || c == '-') {
        out.push_str(&rest[..start]);
        let token_end = rest[start..]
            .find(|c: char| !(c.is_ascii_alphanumeric() || matches!(c, '.' | '-' | '+')))
            .map_or(rest.len(), |end| start + end);
        let token = &rest[start..token_end];
        match token.parse::<f64>() {
            Ok(real) if token.contains(['.', 'e']) => out.push_str(&format!("{real:.14e}")),
            _ => out.push_str(token),
        }
        rest = &rest[token_end..];
    }
    out.push_str(rest);
    out
}

/// A fixture, inflated when its name ends with `.gz`.
fn bytes_of(name: &str) -> Vec<u8> {
    if name.ends_with(".gz") {
        gunzip(name)
    } else {
        std::fs::read(fixture(name)).unwrap()
    }
}

// Line RG D3c-3a: every PSSM file in ASN.1 text that has a binary twin (`ps9_<name>.asnb`, written
// by NCBI's datatool; `tests/fixtures/pssm/README.md` names each source) is read from its twin as
// from its text: the same PSSM, the same posts. NCBI's two readers make two differences. A REAL
// of the text, `{ mantissa, 10, exponent }`, is the mantissa times a power of ten
// (`asn_text_reader::real_of_parts`); one of the binary stream is its decimal text converted as
// strtod converts it (`NStr::StringToDoublePosix`, objistrasnb.cpp:641), and datatool writes 15
// significant digits: the two can be one unit in the last place apart (`tk_paja`:
// 0.012178206669185499 from the text, 0.0121782066691855 from the twin), so REALs are compared to
// those 15 digits here (the frozen rows `db.ps.inpssm.bin.*` hold NCBI's own results of the
// twins). And a StringStore is read by the text reader as a VisibleString (`#` and a post for a
// byte outside 0x20..0x7E), by the binary reader as its bytes (`bad_iupacaa`: the letter E9).
#[test]
fn every_binary_twin_reads_as_its_text() {
    let ps4 = |name: &str| format!("pssm/ps4_{name}.asn.gz");
    let ps7 = |name: &str| format!("pssm/ps7_{name}.asn.gz");
    let mut twins: Vec<(&str, String)> = [
        "tk_paja",
        "tkxbz_paja",
        "rnd26",
        "two",
        "rnd_scaled",
        "rnd_notprot",
        "rnd_noscores",
        "rnd_idO",
        "rnd_localidO",
        "rnd_noungap",
        "rnd_byrow",
        "rnd_gi",
        "rnd_ctrl",
        "tk_ratios",
        "tk_zr",
    ]
    .into_iter()
    .map(|name| (name, ps4(name)))
    .collect();
    twins.extend(
        ["ts1_tslice", "ts4_tslice", "tf1_hba", "idq", "one"]
            .into_iter()
            .map(|name| (name, ps7(name))),
    );
    twins.extend([
        ("rnd", "db_search/db.ps.asn.rnd.6.asn".to_string()),
        ("tkrnd", "db_search/db.ps.asn.tkrnd.6.asn".to_string()),
        (
            "rnd_ident_utf8",
            "pssm/ps5_rnd_ident_utf8.asn.gz".to_string(),
        ),
        ("rnd_kungneg", "pssm/ps5c_rnd_kungneg.asn.gz".to_string()),
        ("lower_iupacaa", "pssm/ps_lower_iupacaa.asn.gz".to_string()),
    ]);
    let gzipped = [
        "tk_paja",
        "tkxbz_paja",
        "tk_ratios",
        "tk_zr",
        "ts1_tslice",
        "ts4_tslice",
        "tf1_hba",
        "idq",
    ];
    let binary_of = |name: &str| {
        let gz = if gzipped.contains(&name) { ".gz" } else { "" };
        bytes_of(&format!("pssm/ps9_{name}.asnb{gz}"))
    };
    assert_eq!(twins.len(), 25);
    for (name, source) in &twins {
        let text = read_pssm(&bytes_of(source));
        let binary = read_pssm_binary(&binary_of(name));
        assert!(text.result.is_ok(), "{name}: {:?}", text.result);
        assert!(binary.result.is_ok(), "{name}: {:?}", binary.result);
        assert_eq!(
            reals_to_15_digits(&format!("{:?}", text.result)),
            reals_to_15_digits(&format!("{:?}", binary.result)),
            "{name}"
        );
        assert_eq!(post_texts(&text.posts), post_texts(&binary.posts), "{name}");
    }
    let text = read_pssm(&gunzip("pssm/ps_bad_iupacaa.asn.gz"));
    let binary = read_pssm_binary(&binary_of("bad_iupacaa"));
    assert_eq!(post_texts(&text.posts).len(), 1);
    assert!(binary.posts.is_empty(), "{:?}", binary.posts);
    let letters = |read: PssmRead| {
        let query = read.result.unwrap().pssm.query.and_then(SeqEntry::into_seq);
        match query.unwrap().inst.seq_data {
            Some(SeqData::Iupacaa(letters)) => letters,
            other => panic!("{other:?}"),
        }
    };
    let (text, binary) = (letters(text), letters(binary));
    let differ: Vec<(u8, u8)> = text
        .iter()
        .zip(&binary)
        .filter(|(a, b)| a != b)
        .map(|(&a, &b)| (a, b))
        .collect();
    assert_eq!((text.len(), differ), (binary.len(), vec![(b'#', 0xe9)]));
}

// Probe D3c-3b probe4 (`-out_pssm` of a descriptor stated as `NULL`) and probe6
// `f_dbxref_null.opssm` (psiblast 2.17.0, rc 255): the writer throws at the element of any list
// that holds the reader's empty reference, after the bytes before it; the post names the
// element's stack trace, the exception its frames.
#[test]
fn an_element_stated_as_null_is_where_the_writer_throws() {
    let annot = SMALL_PSSM.replace(
        "        seq-data ncbistdaa '0C'H\n      }\n",
        "        seq-data ncbistdaa '0C'H\n      },\n      annot {\n        {\n          data ftable {\n            {\n              data comment NULL,\n              location whole local str \"Query_7\",\n              dbxref {\n                NULL\n              }\n            }\n          }\n        }\n      }\n",
    );
    let descr = SMALL_PSSM.replace(
        "        title \"a \"\"quoted\"\" title\"\n",
        "        title \"a\",\n        NULL\n",
    );
    for (text, trace, frames) in [
        (
            annot,
            "PssmWithParameters.pssm.query.seq.annot.E.data.ftable.E.dbxref.E",
            "( at PssmWithParameters.pssm.query.seq.annot.[].[].data.ftable.[].[].dbxref.[].[])",
        ),
        (
            descr,
            "PssmWithParameters.pssm.query.seq.descr.E",
            "( at PssmWithParameters.pssm.query.seq.descr.[].[])",
        ),
    ] {
        let value = read_pssm_with_parameters(text.as_bytes()).unwrap();
        let written = crate::report::serial::pssm::asn_text_written(&value, None).unwrap();
        let thrown = written.thrown.expect("the writer throws");
        // NCBI's line is that of the last byte written: the line break before the element is
        // not written yet (probe4 t_dn1.opssm: line 11 after ten line breaks).
        let element = text.find("NULL\n").unwrap();
        let line = text[..element].matches('\n').count();
        // NCBI's text in LOSAT's words (`crate::wording::losat_text`).
        assert_eq!(
            String::from_utf8(thrown.post(Some("psiblast"))).unwrap(),
            crate::wording::losat_text(&format!("Error: (802.5) [psiblast] CObjectOStream: error at line {line}: {trace}: cannot write unassigned member NULL element while writing container \n"))
        );
        let what = String::from_utf8(thrown.exception().what()).unwrap();
        // `what()` ends with a line feed (`NcbiException::what`).
        assert!(what.ends_with(&format!("{frames}\n")), "{what}");
        assert!(text.as_bytes().starts_with(&written.bytes));
        let rest = &text[written.bytes.len()..];
        assert!(
            rest.trim_start_matches([',', ' ', '\n'])
                .starts_with("NULL"),
            "{rest}"
        );
    }
}
