//! Unit tests of the XML2 / JSON documents: the pieces of NCBI BLAST+ 2.17.0's outfmt 15 and 16
//! (probes `blastp_sub_invalidonly`, `blastp_sub_nohfirst`; `outfmt-20261019/S/probe5/out`) written
//! from records.

use super::*;
use crate::report::blast_xml::matrix::FormattingMatrix;
use crate::report::blast_xml::{
    QueryMask, ResultSet, StructuredXml, XmlHit, XmlHsp, XmlQuery, XmlRun, XmlStats,
    REFERENCE_GAPPED_BLAST,
};
use crate::report::serial::encoder::Encoder;
use crate::report::serial::json::JsonEncoder;
use crate::report::serial::xml::XmlEncoder;

/// Hands `report`, already made, to the document's framing (`report_with`).
fn put<F: SideFiles>(
    doc: &mut Xml2Document<F>,
    report: &[u8],
    out: &mut Vec<u8>,
) -> anyhow::Result<()> {
    report_with(doc, out, |_, made| {
        made.extend_from_slice(report);
        Ok(crate::report::blast_xml2::framing::MadeReport::default())
    })
}

/// A query's report made by `make` (given where it starts in `out`) as `Xml2Writer::query` hands
/// it to the framing: a `-subject` document holds it (`Xml2Document::report`); any other writes it
/// in parts while it is made (`ReportParts`), here in one, the last (a `CaughtException` of the
/// making fails it, `report_failed`; any other error is returned, nothing written).
fn report_with<F: SideFiles>(
    doc: &mut Xml2Document<F>,
    out: &mut Vec<u8>,
    make: impl FnOnce(usize, &mut Vec<u8>) -> anyhow::Result<framing::MadeReport>,
) -> anyhow::Result<()> {
    if doc.holds_back() {
        return doc.report(&mut Vec::new(), out, make);
    }
    doc.start_report_in_parts(out)?;
    let mut report = Vec::new();
    let made = match make(out.len(), &mut report) {
        Ok(made) => made,
        Err(error) => {
            return match error.downcast::<crate::report::blast_xml::CaughtException>() {
                Ok(caught) => doc.report_failed(caught.0),
                Err(error) => Err(error),
            }
        }
    };
    doc.begin_report_in_parts(out)?;
    let site = crate::report::ostream::Site::Xml2Report {
        json: !doc.kind().is_xml(),
    };
    let pieces = crate::report::ostream::report_pieces(site, &report);
    doc.report_part(&report, pieces, &[], made.posts, true, out)?;
    doc.end_report(out, made.ends_run)
}

const KA: &str = "Could not calculate ungapped Karlin-Altschul parameters due to an invalid query sequence or its translation. Please verify the query sequence(s) and/or filtering options";

/// `blastp_sub_invalidonly_fmt16.out`: one query of an unsearched batch, two `-subject` records.
const INVALID_ONLY_16: &str = r####"<?xml version="1.0" encoding="US-ASCII"?>
<BlastXML2
    xmlns="http://www.ncbi.nlm.nih.gov"
    xmlns:xs="http://www.w3.org/2001/XMLSchema-instance"
    xs:schemaLocation="http://www.ncbi.nlm.nih.gov http://www.ncbi.nlm.nih.gov/data_specs/schema_alt/NCBI_BlastOutput2.xsd"
>
<BlastOutput2>
  <report>
    <Report>
      <program>blastp</program>
      <version>BLASTP 2.17.0+</version>
      <reference>Stephen F. Altschul, Thomas L. Madden, Alejandro A. Sch&amp;auml;ffer, Jinghui Zhang, Zheng Zhang, Webb Miller, and David J. Lipman (1997), &quot;Gapped BLAST and PSI-BLAST: a new generation of protein database search programs&quot;, Nucleic Acids Res. 25:3389-3402.</reference>
      <search-target>
        <Target>
          <subjects>Subject_1</subjects>
          <subjects>Subject_2</subjects>
        </Target>
      </search-target>
      <params>
        <Parameters>
          <matrix>BLOSUM62</matrix>
          <expect>10</expect>
          <gap-open>11</gap-open>
          <gap-extend>1</gap-extend>
          <filter>F</filter>
          <cbs>2</cbs>
        </Parameters>
      </params>
      <results>
        <Results>
          <bl2seq>
            <Search>
              <query-id>Query_1</query-id>
              <query-title>inv all X</query-title>
              <query-len>30</query-len>
              <stat>
                <Statistics>
                  <hsp-len>0</hsp-len>
                  <eff-space>0</eff-space>
                  <kappa>-1</kappa>
                  <lambda>-1</lambda>
                  <entropy>-1</entropy>
                </Statistics>
              </stat>
              <message>Query_1 inv all X:  Query_1 inv all X: Could not calculate ungapped Karlin-Altschul parameters due to an invalid query sequence or its translation. Please verify the query sequence(s) and/or filtering options  No hits found &#xa;No hits found</message>
            </Search>
          </bl2seq>
        </Results>
      </results>
    </Report>
  </report>
</BlastOutput2>
</BlastXML2>
"####;

/// `blastp_sub_invalidonly_fmt15.out`.
const INVALID_ONLY_15: &str = r####"{
"BlastOutput2": [
{
    "report": {
      "program": "blastp",
      "version": "BLASTP 2.17.0+",
      "reference": "Stephen F. Altschul, Thomas L. Madden, Alejandro A. Sch&auml;ffer, Jinghui Zhang, Zheng Zhang, Webb Miller, and David J. Lipman (1997), \"Gapped BLAST and PSI-BLAST: a new generation of protein database search programs\", Nucleic Acids Res. 25:3389-3402.",
      "search_target": {
        "subjects": [
          "Subject_1",
          "Subject_2"
        ]
      },
      "params": {
        "matrix": "BLOSUM62",
        "expect": 10,
        "gap_open": 11,
        "gap_extend": 1,
        "filter": "F",
        "cbs": 2
      },
      "results": {
        "bl2seq": [
          {
            "query_id": "Query_1",
            "query_title": "inv all X",
            "query_len": 30,
            "stat": {
              "hsp_len": 0,
              "eff_space": 0,
              "kappa": -1,
              "lambda": -1,
              "entropy": -1
            },
            "message": "Query_1 inv all X:  Query_1 inv all X: Could not calculate ungapped Karlin-Altschul parameters due to an invalid query sequence or its translation. Please verify the query sequence(s) and/or filtering options  No hits found \u000ANo hits found"
          }
        ]
      }
    }
  }
]
}
"####;

fn run<'a>(matrix: Option<&'a FormattingMatrix>, db_name: &'static str) -> XmlRun<'a> {
    XmlRun {
        program: "blastp",
        app: "blastp",
        version: "BLASTP 2.17.0+",
        reference: REFERENCE_GAPPED_BLAST,
        db_name: db_name.as_bytes(),
        matrix: Some("BLOSUM62"),
        expect: 10.0,
        gap_open: 11,
        gap_extend: 1,
        reward_penalty: None,
        filter: b"F",
        pattern: None,
        db_num: 4,
        db_len: 5000,
        db_len_overflow: false,
        db_lines: &[],
        positives: matrix,
    }
}

fn params(target: Xml2Target) -> Xml2Run {
    Xml2Run {
        subject_names: None,
        target,
        gapped: true,
        cbs: 2,
        query_gencode: None,
        db_gencode: None,
        program_type: None,
        query_dropped: false,
    }
}

fn invalid_query(message: &[u8]) -> XmlQuery<'_> {
    XmlQuery {
        id: b"Query_1",
        title: b"inv all X",
        len: 30,
        stats: XmlStats::NONE,
        message: Some(message),
        result: ResultSet::Unsearched,
        masks: &[],
        joins_held: false,
        found: false,
    }
}

fn invalid_message() -> Vec<u8> {
    format!("Query_1 inv all X:  Query_1 inv all X: {KA}  No hits found").into_bytes()
}

fn document(kind: Xml2Kind, target: Xml2Target, finish: bool) -> String {
    let message = invalid_message();
    let run = run(None, "");
    let mut writer = Xml2Writer::new(kind, params(target));
    let mut out = Vec::new();
    writer
        .query(&run, &invalid_query(&message), &mut out, |_| {
            panic!("a query of an unsearched batch has no hits")
        })
        .unwrap();
    if finish {
        writer.finish(&mut out).unwrap();
    }
    String::from_utf8(out).unwrap()
}

#[test]
fn an_unsearched_query_is_the_sample_in_16_and_15() {
    // No `hits` member, ` \nNo hits found` after the message (`&#xa;` in XML, `\u000A` in JSON),
    // the `Subject_N` list without a wrapper (XML) or as an array (JSON), `bl2seq` for -subject.
    assert_eq!(
        document(Xml2Kind::Single16, Xml2Target::Subjects(2), true),
        INVALID_ONLY_16
    );
    assert_eq!(
        document(Xml2Kind::Single15, Xml2Target::Subjects(2), true),
        INVALID_ONLY_15
    );
}

#[test]
fn an_unsearched_query_lists_no_masks() {
    // NCBI makes the result of a batch it did not search without the search, so the masks the
    // query carries (an N-only query with a lower-case run) are not written; the document is
    // the one of a query without masks, in 16 and 15.
    let message = invalid_message();
    let masks = [QueryMask {
        from: 10,
        to: 19,
        frame: 0,
    }];
    for (kind, expected) in [
        (Xml2Kind::Single16, INVALID_ONLY_16),
        (Xml2Kind::Single15, INVALID_ONLY_15),
    ] {
        let run = run(None, "");
        let mut writer = Xml2Writer::new(kind, params(Xml2Target::Subjects(2)));
        let mut out = Vec::new();
        let query = XmlQuery {
            masks: &masks,
            ..invalid_query(&message)
        };
        writer
            .query(&run, &query, &mut out, |_| {
                panic!("a query of an unsearched batch has no hits")
            })
            .unwrap();
        writer.finish(&mut out).unwrap();
        assert_eq!(String::from_utf8(out).unwrap(), expected);
    }
}

#[test]
fn a_trimmed_result_has_no_hits_member_and_keeps_its_masks() {
    // Item 5NH (probes of agent 5NH-1, 2026-12-04, NCBI BLAST+ 2.17.0 blast_formatter
    // `-num_alignments 0` on in/mask_p.asn): `TrimSeqAlign` to a hitlist size of 0 resets the
    // alignment set of a result with alignments; its `Search` lists the query's masks, has no
    // `hits` member and ` \nNo hits found` after its message "No hits found".
    let masks = [QueryMask {
        from: 10,
        to: 19,
        frame: 0,
    }];
    for (kind, masking, message, hits) in [
        (
            Xml2Kind::Single16,
            ["<query-masking>", "<from>10</from>", "<to>19</to>"],
            "<message>No hits found &#xa;No hits found</message>",
            "<hits>",
        ),
        (
            Xml2Kind::Single15,
            ["\"query_masking\": [", "\"from\": 10,", "\"to\": 19"],
            "\"message\": \"No hits found \\u000ANo hits found\"",
            "\"hits\"",
        ),
    ] {
        let run = run(None, "");
        let mut writer = Xml2Writer::new(kind, params(Xml2Target::Subjects(1)));
        let mut out = Vec::new();
        let query = XmlQuery {
            message: Some(b"No hits found"),
            result: ResultSet::Trimmed,
            masks: &masks,
            ..invalid_query(b"")
        };
        writer
            .query(&run, &query, &mut out, |_| {
                panic!("a trimmed result has no hits")
            })
            .unwrap();
        writer.finish(&mut out).unwrap();
        let text = String::from_utf8(out).unwrap();
        assert!(masking.iter().all(|part| text.contains(part)), "{text}");
        assert!(text.contains(message), "{text}");
        assert!(!text.contains(hits), "{text}");
    }
    assert!(ResultSet::Trimmed.has_masks() && !ResultSet::Trimmed.has_alignment_set());
    assert_eq!(ResultSet::trimmed_to(0, true), ResultSet::Trimmed);
    assert_eq!(ResultSet::trimmed_to(0, false), ResultSet::Searched);
    assert_eq!(ResultSet::trimmed_to(1, true), ResultSet::Searched);
}

// Line PS, PS15b-2: an iterative search (`Xml2Run::iterative`, tblastn `-in_pssm`) holds its
// report until the epilog as a `-subject` search does, and a database search's results are its
// rounds (`iterations`: one round, `iter-num` 1, then the `Search`).
#[test]
fn an_iterative_database_report_is_held_and_lists_its_round() {
    let message = invalid_message();
    let run = run(None, "");
    for (kind, round) in [
        (
            Xml2Kind::Single16,
            "<iterations>\n            <Iteration>\n              <iter-num>1</iter-num>\n              <search>\n                <Search>",
        ),
        (
            Xml2Kind::Single15,
            "\"iterations\": [\n          {\n            \"iter_num\": 1,\n            \"search\": {",
        ),
    ] {
        let iterative = Xml2Run {
            program_type: Some(crate::report::record::ProgramType::PsiTblastn),
            ..params(Xml2Target::Database)
        };
        assert!(iterative.holds_back() && !params(Xml2Target::Database).holds_back());
        let mut writer = Xml2Writer::new(kind, iterative);
        let mut out = Vec::new();
        writer
            .query(&run, &invalid_query(&message), &mut out, |_| {
                panic!("a query of an unsearched batch has no hits")
            })
            .unwrap();
        assert_eq!(out, framing::prolog_bytes(kind), "{kind:?}");
        writer.finish(&mut out).unwrap();
        let text = String::from_utf8(out).unwrap();
        assert!(text.contains(round), "{kind:?}: {text}");
    }
}

// Line PS, PS15b-4: psiblast's rounds (each a report call of its own) join the held report of
// their query, each the `Iteration` after the ones before, as the writers of the calls hand the
// document on (`Xml2Carries`); the report is written at the epilog, once.
#[test]
fn the_rounds_of_an_iterative_report_are_its_iterations() {
    let message = invalid_message();
    let run = run(None, "");
    let iterative = Xml2Run {
        program_type: Some(crate::report::record::ProgramType::PsiBlast),
        ..params(Xml2Target::Database)
    };
    for (kind, numbers, report) in [
        (
            Xml2Kind::Single16,
            [
                "<iter-num>1</iter-num>",
                "<iter-num>2</iter-num>",
                "<iter-num>3</iter-num>",
            ],
            "<BlastOutput2>",
        ),
        (
            Xml2Kind::Single15,
            ["\"iter_num\": 1,", "\"iter_num\": 2,", "\"iter_num\": 3,"],
            "\"report\"",
        ),
    ] {
        let carries = Xml2Carries::default();
        let mut out = Vec::new();
        for round in 1..=3 {
            let mut writer = Xml2Writer::new(kind, iterative.clone());
            writer.document_mut().resume(carries.take(1));
            let query = XmlQuery {
                joins_held: round > 1,
                found: false,
                ..invalid_query(&message)
            };
            writer
                .query(&run, &query, &mut out, |_| {
                    panic!("a query of an unsearched batch has no hits")
                })
                .unwrap();
            // The writer's buffer of the reports that it makes has no room after a round: the
            // framing hands it back empty from the first, and a round that joins the held report
            // is made in the held report's own buffer (`join_search`).
            assert_eq!(writer.buffer_sizes().report, 0, "{kind:?} round {round}");
            carries.put(1, writer.document_mut().take_carry());
        }
        // Held: the prolog alone so far, written once.
        assert_eq!(out, framing::prolog_bytes(kind), "{kind:?}");
        // The format at another place of the run's outputs has a document of its own: none
        // of these reports.
        let mut other = Xml2Writer::new(kind, iterative.clone());
        other.document_mut().resume(carries.take(0));
        let (mut empty, mut expected) = (Vec::new(), Vec::new());
        other.finish(&mut empty).unwrap();
        Xml2Document::new(kind, true).epilog(&mut expected).unwrap();
        assert_eq!(empty, expected, "{kind:?}");
        let mut writer = Xml2Writer::new(kind, iterative.clone());
        writer.document_mut().resume(carries.take(1));
        writer.finish(&mut out).unwrap();
        let text = String::from_utf8(out).unwrap();
        assert_eq!(text.matches(report).count(), 1, "{kind:?}: {text}");
        let places: Vec<usize> = numbers
            .iter()
            .map(|number| text.find(number).expect(number))
            .collect();
        assert!(
            places.windows(2).all(|pair| pair[0] < pair[1]),
            "{kind:?}: {text}"
        );
    }
}

// Line PS, PS15b-4: psiblast's round driver starts the documents of a PSSM query's run before its
// search strategy request; the start is written once, and the rounds' calls write none of their own.
#[test]
fn a_document_started_before_the_first_call_is_not_started_again() {
    let message = invalid_message();
    let run = run(None, "");
    let iterative = Xml2Run {
        program_type: Some(crate::report::record::ProgramType::PsiBlast),
        ..params(Xml2Target::Database)
    };
    for kind in [Xml2Kind::Single15, Xml2Kind::Single16] {
        let carries = Xml2Carries::default();
        let mut out = Vec::new();
        carries.start(1, kind, &mut out);
        carries.start(1, kind, &mut out);
        assert_eq!(out, framing::prolog_bytes(kind), "{kind:?}");
        let start = out.len();
        let mut writer = Xml2Writer::new(kind, iterative.clone());
        writer.document_mut().resume(carries.take(1));
        writer
            .query(&run, &invalid_query(&message), &mut out, |_| {
                panic!("a query of an unsearched batch has no hits")
            })
            .unwrap();
        writer.finish(&mut out).unwrap();
        let prolog = String::from_utf8(framing::prolog_bytes(kind)).unwrap();
        let text = String::from_utf8(out[start..].to_vec()).unwrap();
        assert!(!text.contains(prolog.as_str()), "{kind:?}: {text}");
        // The format at another place of the run's outputs has a document of its own, not
        // started: its epilog writes the start.
        let mut other = Xml2Writer::new(kind, iterative.clone());
        other.document_mut().resume(carries.take(0));
        let (mut empty, mut expected) = (Vec::new(), Vec::new());
        other.finish(&mut empty).unwrap();
        Xml2Document::new(kind, true).epilog(&mut expected).unwrap();
        assert_eq!(empty, expected, "{kind:?}");
        assert!(empty.starts_with(&framing::prolog_bytes(kind)), "{kind:?}");
    }
}

// Line PS, PS15b-4: the reports whose queries NCBI's formatter dropped from its scope are
// psiblast's FASTA queries against a database alone.
#[test]
fn queries_are_dropped_for_the_fasta_queries_of_an_iterative_database_search() {
    assert!(queries_dropped(false, true, true, true));
    assert!(!queries_dropped(true, true, true, true), "-subject");
    assert!(
        !queries_dropped(false, true, false, true),
        "-in_pssm, -in_msa"
    );
    assert!(!queries_dropped(false, false, true, true), "blastp");
    assert!(
        !queries_dropped(false, true, true, false),
        "a deltablast query before its batch's last report"
    );
}

#[test]
fn a_subject_report_is_held_until_the_epilog() {
    // `-subject` keeps the last report back (blast_format.cpp:2363-2404): without the epilog
    // (a failed batch) the document ends before it.
    assert_eq!(
        document(Xml2Kind::Single16, Xml2Target::Subjects(2), false),
        INVALID_ONLY_16
            .split("\n<BlastOutput2>")
            .next()
            .unwrap()
            .to_string()
    );
    assert_eq!(
        document(Xml2Kind::Single15, Xml2Target::Subjects(2), false),
        "{\n\"BlastOutput2\": [\n"
    );
    // `-db` writes each report at once
    let db = document(Xml2Kind::Single16, Xml2Target::Database, false);
    assert!(db.ends_with("\n</BlastOutput2>\n"), "{db}");
}

#[test]
fn the_framing_joins_reports_and_ends_the_document() {
    // 16: the declaration and root start tag, the reports (each `\n<BlastOutput2>` ...
    // `</BlastOutput2>\n`, an empty line between two), the end tag.
    let mut doc = Xml2Document::new(Xml2Kind::Single16, false);
    let mut out = Vec::new();
    put(
        &mut doc,
        "\n<BlastOutput2>a</BlastOutput2>\n".as_bytes(),
        &mut out,
    )
    .unwrap();
    put(
        &mut doc,
        "\n<BlastOutput2>b</BlastOutput2>\n".as_bytes(),
        &mut out,
    )
    .unwrap();
    doc.epilog(&mut out).unwrap();
    assert_eq!(
        String::from_utf8(out).unwrap(),
        format!(
            "{}\n<BlastOutput2>a</BlastOutput2>\n\n<BlastOutput2>b</BlastOutput2>\n</BlastXML2>\n",
            framing::header16()
        )
    );
    // 15: `,\n` before the second report and later ones
    let mut doc = Xml2Document::new(Xml2Kind::Single15, false);
    let mut out = Vec::new();
    put(&mut doc, b"{\n  a\n}\n", &mut out).unwrap();
    put(&mut doc, b"{\n  b\n}\n", &mut out).unwrap();
    doc.epilog(&mut out).unwrap();
    assert_eq!(
        String::from_utf8(out).unwrap(),
        "{\n\"BlastOutput2\": [\n{\n  a\n}\n,\n{\n  b\n}\n]\n}\n"
    );
    // a run that formatted no query: the prolog and the epilog (an empty pipe)
    for (kind, expected) in [
        (
            Xml2Kind::Single16,
            format!("{}</BlastXML2>\n", framing::header16()),
        ),
        (
            Xml2Kind::Single15,
            "{\n\"BlastOutput2\": [\n]\n}\n".to_string(),
        ),
    ] {
        let mut out = Vec::new();
        Xml2Document::new(kind, false).epilog(&mut out).unwrap();
        assert_eq!(String::from_utf8(out).unwrap(), expected);
    }
    // the 16 header (xmlns attributes each on a line, `>` on its own line)
    assert!(framing::header16().starts_with(
        "<?xml version=\"1.0\" encoding=\"US-ASCII\"?>\n<BlastXML2\n    xmlns=\"http://www.ncbi.nlm.nih.gov\"\n"
    ));
    assert!(framing::header16().ends_with("NCBI_BlastOutput2.xsd\"\n>"));
}

#[test]
fn a_document_started_early_writes_its_start_once() {
    // BLASTX writes the document's start with its prolog, before the first batch: the first
    // report and the epilog add no second one, and a run that stops at its first batch leaves
    // the start alone.
    for kind in [Xml2Kind::Single16, Xml2Kind::Single15] {
        for delayed in [false, true] {
            let lazy = |early: bool| {
                let mut doc = Xml2Document::new(kind, delayed);
                let mut out = Vec::new();
                if early {
                    doc.start(&mut out);
                }
                let start = out.len();
                put(&mut doc, b"\n<BlastOutput2>a</BlastOutput2>\n", &mut out).unwrap();
                put(&mut doc, b"\n<BlastOutput2>b</BlastOutput2>\n", &mut out).unwrap();
                doc.epilog(&mut out).unwrap();
                (start, out)
            };
            let (start, early) = lazy(true);
            assert_eq!(start, framing::prolog_bytes(kind).len(), "{kind:?}");
            assert_eq!(early, lazy(false).1, "{kind:?} delayed {delayed}");
            // a second call changes nothing
            let mut doc = Xml2Document::new(kind, delayed);
            let mut out = Vec::new();
            doc.start(&mut out);
            doc.start(&mut out);
            assert_eq!(out, framing::prolog_bytes(kind), "{kind:?}");
        }
    }
}

#[test]
fn the_start_refuses_the_report_sums_before_its_first_byte() {
    // Line RG D1a-3: NCBI writes the XML2 and JSON documents' start before the search and sums the
    // database counts when it formats the first report, after its own errors of the search (probe
    // `fix3_d1a3/p2`): LOSAT refuses the counts it would print where NCBI's sums overflow in the
    // document's start, before any byte, and only for a call that writes reports.
    let mut overflow = run(None, "d");
    overflow.db_len_overflow = true;
    let mut int64_min = run(None, "d");
    int64_min.db_len = i64::MIN;
    for kind in [
        Xml2Kind::Single16,
        Xml2Kind::Single15,
        Xml2Kind::Files14,
        Xml2Kind::Files13,
    ] {
        let refused = |run: &XmlRun<'_>| {
            let mut writer = Xml2Writer::new(kind, params(Xml2Target::Database));
            let mut out = Vec::new();
            let refused = writer.start(Some(run), &mut out).is_err_and(|error| {
                error.is::<crate::algorithm::common::database::ReportSumRefusal>()
            });
            // A refusal writes nothing; otherwise the start is written.
            if refused {
                assert!(out.is_empty(), "{kind:?}");
            } else {
                assert_eq!(out, framing::prolog_bytes(kind), "{kind:?}");
            }
            refused
        };
        assert!(refused(&overflow), "{kind:?}");
        // NCBI's serial XML (outfmt 14 and 16) prints INT64_MIN as `-0`, its JSON the digits:
        // LOSAT writes the digits in every format (PD-LOSAT-NCBI-DEFECTS approved exception 17,
        // Int8 -2^63 written as digits).
        assert!(!refused(&int64_min), "{kind:?}");
        // A call that writes no report (a run without a query) prints no count.
        let mut writer = Xml2Writer::new(kind, params(Xml2Target::Database));
        let mut out = Vec::new();
        writer.start(None, &mut out).unwrap();
        assert_eq!(out, framing::prolog_bytes(kind), "{kind:?}");
        let mut writer = Xml2Writer::new(kind, params(Xml2Target::Database));
        let mut out = Vec::new();
        writer.start(Some(&run(None, "d")), &mut out).unwrap();
        assert_eq!(out, framing::prolog_bytes(kind), "{kind:?}");
    }
    let mut blast_xml = crate::report::blast_xml::BlastXmlWriter::new(0);
    let mut out = Vec::new();
    assert!(blast_xml.start(Some(&overflow), &mut out).is_err());
    assert!(crate::report::blast_xml::BlastXmlWriter::new(0)
        .start(Some(&int64_min), &mut Vec::new())
        .is_ok());
    let mut count = run(None, "d");
    count.db_num = i64::from(i32::MAX) + 1;
    assert!(blast_xml.start(Some(&count), &mut out).is_err());
    assert!(blast_xml.start(None, &mut out).is_ok());
    assert!(out.is_empty());
}

#[test]
fn a_report_is_made_after_the_bytes_written_before_it() {
    // NCBI writes outfmt 15's separator before it makes a report's data, which loads the
    // report's subjects (`Xml2Document::report`): `make` gets the place after the separator, and
    // the report written now follows it. For a `-subject` run the report written now is the one
    // held before.
    let made_after = |kind: Xml2Kind, delayed: bool| {
        let mut doc = Xml2Document::new(kind, delayed);
        let mut out = Vec::new();
        doc.start(&mut out);
        let mut befores = Vec::new();
        for n in 1..=3 {
            let mut start = 0;
            report_with(&mut doc, &mut out, |at, made| {
                start = at;
                made.extend_from_slice(format!("{{{n}}}\n").as_bytes());
                Ok(crate::report::blast_xml2::framing::MadeReport::default())
            })
            .unwrap();
            befores.push(String::from_utf8(out[..start].to_vec()).unwrap());
        }
        befores
    };
    let head = String::from_utf8(framing::HEAD15.to_vec()).unwrap();
    assert_eq!(
        made_after(Xml2Kind::Single15, false),
        [
            head.clone(),
            format!("{head}{{1}}\n,\n"),
            format!("{head}{{1}}\n,\n{{2}}\n,\n")
        ]
    );
    assert_eq!(
        made_after(Xml2Kind::Single15, true),
        [head.clone(), head.clone(), format!("{head}{{1}}\n,\n")]
    );
    let head = framing::header16();
    assert_eq!(
        made_after(Xml2Kind::Single16, false),
        [
            head.clone(),
            format!("{head}{{1}}\n"),
            format!("{head}{{1}}\n{{2}}\n")
        ]
    );
    // A report that fails leaves the count unchanged: once its bytes are cut, the next report is
    // framed as it would have been.
    let mut doc = Xml2Document::new(Xml2Kind::Single15, false);
    let mut out = Vec::new();
    put(&mut doc, b"{1}\n", &mut out).unwrap();
    let cut = out.len();
    let failed = report_with(&mut doc, &mut out, |_, made| {
        made.extend_from_slice(b"{partial");
        anyhow::bail!("a failed report")
    });
    assert!(failed.is_err());
    out.truncate(cut);
    put(&mut doc, b"{2}\n", &mut out).unwrap();
    assert_eq!(out, b"{\n\"BlastOutput2\": [\n{1}\n,\n{2}\n");
}

#[test]
fn a_delayed_document_writes_one_report_late_and_drops_the_last_on_a_failure() {
    let mut doc = Xml2Document::new(Xml2Kind::Single15, true);
    let mut out = Vec::new();
    put(&mut doc, b"{1}\n", &mut out).unwrap();
    assert_eq!(out, framing::HEAD15);
    put(&mut doc, b"{2}\n", &mut out).unwrap();
    assert_eq!(out, b"{\n\"BlastOutput2\": [\n{1}\n");
    // a failed batch: no epilog, `{2}` is never written
    let mut doc = Xml2Document::new(Xml2Kind::Single15, true);
    let mut out = Vec::new();
    put(&mut doc, b"{1}\n", &mut out).unwrap();
    put(&mut doc, b"{2}\n", &mut out).unwrap();
    put(&mut doc, b"{3}\n", &mut out).unwrap();
    assert_eq!(out, b"{\n\"BlastOutput2\": [\n{1}\n,\n{2}\n");
    // the epilog writes the held report
    doc.epilog(&mut out).unwrap();
    assert_eq!(out, b"{\n\"BlastOutput2\": [\n{1}\n,\n{2}\n,\n{3}\n]\n}\n");
}

/// The held report that the epilog writes goes into the output from its own buffer
/// (`framing::take_report`): where the output holds no more bytes than the report (the caller has
/// written what it held: nothing, or outfmt 15's separator, is there), the report's buffer becomes
/// the output's, those bytes moved in front of the report, and no second buffer of the report is
/// made; else the report is copied after the output's bytes. The bytes are the same.
#[test]
fn the_epilog_writes_the_held_report_from_its_own_buffer() {
    let report16: &[u8] = b"\n<BlastOutput2>b</BlastOutput2>\n";
    let (one, two): (&[u8], &[u8]) = (b"{1}\n", b"{2}\n");
    for (kind, reports, end) in [
        (
            Xml2Kind::Single16,
            vec![report16],
            [report16, framing::TAIL16].concat(),
        ),
        (
            Xml2Kind::Single15,
            vec![one, two],
            [&b",\n"[..], two, framing::TAIL15].concat(),
        ),
    ] {
        for written in [true, false] {
            let mut doc = Xml2Document::new(kind, true);
            let mut out = Vec::new();
            for report in &reports {
                put(&mut doc, report, &mut out).unwrap();
            }
            // The caller writes the output's bytes (and empties it, taking their posts and cuts,
            // which are at offsets of those bytes), or keeps them.
            if written {
                out.clear();
                let _ = doc.take_posts();
            }
            let before = out.clone();
            let held = doc.held_report().expect("a held report").report;
            // The buffer that a report is made in grows by doubling: room for what follows it.
            held.reserve(16);
            let buffer = held.as_ptr();
            doc.epilog(&mut out).unwrap();
            assert_eq!(out, [&before[..], &end[..]].concat(), "{kind:?} {written}");
            if written {
                assert_eq!(
                    out.as_ptr(),
                    buffer,
                    "{kind:?}: the report's buffer is the output"
                );
            }
        }
    }
}

#[test]
fn a_report_that_is_never_written_is_not_made_and_writes_the_one_held_before() {
    // The last query of a `-subject` run that stops (`StructuredXml::unwritten`): its report is
    // not made, the report held before it is written as the arriving report would write it, and
    // the document's start comes first when nothing was written yet.
    for kind in [Xml2Kind::Single15, Xml2Kind::Single16] {
        let (mut made, mut skipped) =
            (Xml2Document::new(kind, true), Xml2Document::new(kind, true));
        let (mut with_report, mut without) = (Vec::new(), Vec::new());
        for report in ["{1}\n", "{2}\n"] {
            put(&mut made, report.as_bytes(), &mut with_report).unwrap();
            put(&mut skipped, report.as_bytes(), &mut without).unwrap();
        }
        put(&mut made, b"{lost}\n", &mut with_report).unwrap();
        skipped.unwritten(&mut without, false).unwrap();
        assert_eq!(without, with_report, "{kind:?}");
        // a last result that joins the held report is not a report of its own: nothing more
        let mut joined = Vec::new();
        skipped.unwritten(&mut joined, true).unwrap();
        assert!(joined.is_empty(), "{kind:?}");
        // the run's only query: the start of the document alone
        let mut only = Vec::new();
        Xml2Document::new(kind, true)
            .unwritten(&mut only, false)
            .unwrap();
        assert_eq!(only, framing::prolog_bytes(kind), "{kind:?}");
    }
    // The writer of a `-subject` search holds its reports back; BLAST XML and `-db` do not.
    let subjects = Xml2Writer::new(Xml2Kind::Single16, params(Xml2Target::Subjects(1)));
    let database = Xml2Writer::new(Xml2Kind::Single16, params(Xml2Target::Database));
    assert!(subjects.holds_back() && !database.holds_back());
    assert!(!crate::report::blast_xml::BlastXmlWriter::new(0).holds_back());
    // The written reports of a call: all but the last only where the run stops and the document
    // holds it back.
    use crate::report::blast_xml::written_queries;
    assert_eq!(written_queries(3, true, true, 2), 2);
    assert_eq!(written_queries(3, false, true, 2), 3);
    assert_eq!(written_queries(3, true, false, 2), 3);
    assert_eq!(written_queries(0, true, true, 0), 0);
    // The held report starts at the first query whose results the last joins
    // (`query_batch::held_start_of`): none of them is written.
    assert_eq!(written_queries(3, true, true, 1), 1);
    assert_eq!(written_queries(3, true, true, 0), 0);
    assert_eq!(written_queries(3, false, true, 0), 3);
    assert_eq!(written_queries(3, true, false, 0), 3);
}

#[test]
fn a_run_written_by_several_documents_in_turn_has_the_bytes_of_one() {
    // The BLASTP block search writes a run's reports with a document per block, handing the
    // framing state (the count, the start, the held report of a `-subject` run) on.
    for kind in [Xml2Kind::Single16, Xml2Kind::Single15] {
        for delayed in [false, true] {
            let reports: Vec<Vec<u8>> = (1..=5)
                .map(|n| format!("\n<BlastOutput2>{n}</BlastOutput2>\n").into_bytes())
                .collect();
            let mut whole = Xml2Document::new(kind, delayed);
            let mut expected = Vec::new();
            for report in &reports {
                put(&mut whole, report, &mut expected).unwrap();
            }
            whole.epilog(&mut expected).unwrap();
            for blocks in [vec![1, 4], vec![2, 2, 1], vec![1, 1, 1, 1, 1]] {
                let mut out = Vec::new();
                let mut carry = Xml2Carry::default();
                let mut next = 0;
                for (index, size) in blocks.iter().enumerate() {
                    let mut doc = Xml2Document::new(kind, delayed);
                    doc.resume(carry);
                    for report in &reports[next..next + size] {
                        put(&mut doc, report, &mut out).unwrap();
                    }
                    next += size;
                    if index + 1 == blocks.len() {
                        doc.epilog(&mut out).unwrap();
                    }
                    carry = doc.take_carry();
                }
                assert_eq!(
                    out, expected,
                    "{kind:?} delayed {delayed} blocks {blocks:?}"
                );
            }
        }
    }
}

#[test]
fn a_writer_hands_the_sizes_of_its_buffers_on_and_writes_the_bytes_of_one() {
    // BLASTN's report stream writes a run with a writer per batch: the sizes of the writer's
    // buffers (its report buffer, its scratch and the call's output buffer) go to the next writer
    // (`BufferSizes`), which allocates them at once, so that the calls grow them once.
    let message = invalid_message();
    let run = run(None, "");
    for kind in [Xml2Kind::Single16, Xml2Kind::Single15] {
        let target = Xml2Target::Database;
        let mut first = Xml2Writer::new(kind, params(target));
        let mut out = first.take_out();
        first
            .query(&run, &invalid_query(&message), &mut out, |_| Ok(()))
            .unwrap();
        let written = out.clone();
        let capacity = out.capacity();
        first.keep_out(out);
        let sizes = first.buffer_sizes();
        assert!(sizes.report > 0 && sizes.out >= capacity, "{kind:?}");
        let carry = first.document_mut().take_carry();
        let mut second = Xml2Writer::new(kind, params(target));
        second.allocate(sizes);
        second.document_mut().resume(carry);
        let allocated = second.buffer_sizes();
        assert!(allocated.report >= sizes.report, "{kind:?}");
        let mut out = second.take_out();
        assert!(out.is_empty() && out.capacity() >= capacity, "{kind:?}");
        second.finish(&mut out).unwrap();
        // No report is made after the document's end: the report buffer is freed there.
        assert_eq!(second.buffer_sizes().report, 0, "{kind:?}");
        // The bytes of the one writer of the run.
        let mut whole = Xml2Writer::new(kind, params(target));
        let mut expected = Vec::new();
        whole
            .query(&run, &invalid_query(&message), &mut expected, |_| Ok(()))
            .unwrap();
        whole.finish(&mut expected).unwrap();
        assert_eq!([written, out].concat(), expected, "{kind:?}");
    }
}

#[test]
fn a_refused_held_report_is_refused_where_it_is_written_and_never_where_it_is_not() {
    // NCBI makes the held report of a `-subject` run where it writes it (the arrival of another
    // query's result, in the same report call or a later one, or the epilog), so a report that
    // LOSAT refuses is refused there, after the reports before it (remaining-gaps DECISIONS
    // D-SO-6, Owner-delegated 2026-11-27).
    let refusal = |text: &'static str| anyhow::anyhow!(text);
    for kind in [Xml2Kind::Single15, Xml2Kind::Single16] {
        // `{2}` arrives refused: the report held before it is written as at an arrival.
        let mut plain = Xml2Document::new(kind, true);
        let mut expected = Vec::new();
        put(&mut plain, b"{1}\n", &mut expected).unwrap();
        put(&mut plain, b"{2}\n", &mut expected).unwrap();
        let mut doc = Xml2Document::new(kind, true);
        let mut out = Vec::new();
        put(&mut doc, b"{1}\n", &mut out).unwrap();
        doc.hold_refused(&mut out, false, refusal("first")).unwrap();
        assert_eq!(out, expected, "{kind:?}");
        assert!(doc.held_refused(), "{kind:?}");
        // The refusal moves with the held report to the next call, and a result that joins the
        // refused report adds nothing (the first refusal stays).
        let mut next = Xml2Document::new(kind, true);
        next.resume(doc.take_carry());
        assert!(next.held_refused() && !doc.held_refused(), "{kind:?}");
        next.hold_refused(&mut out, true, refusal("second"))
            .unwrap();
        assert_eq!(out, expected, "{kind:?}");
        // The next report's arrival returns it before any byte; so does the arrival of another
        // refused report (the first refusal comes).
        for arrival in ["report", "refused"] {
            let mut doc = Xml2Document::new(kind, true);
            doc.resume(next_carry(kind, &refusal));
            let mut out = expected.clone();
            let error = match arrival {
                "report" => put(&mut doc, b"{3}\n", &mut out),
                _ => doc.hold_refused(&mut out, false, refusal("second")),
            }
            .unwrap_err();
            assert_eq!(error.to_string(), "first", "{kind:?} {arrival}");
            assert_eq!(out, expected, "{kind:?} {arrival}");
        }
        // So does the epilog, and so does a stop that writes the held report.
        for ends in ["epilog", "unwritten"] {
            let mut doc = Xml2Document::new(kind, true);
            let mut out = Vec::new();
            put(&mut doc, b"{1}\n", &mut out).unwrap();
            doc.hold_refused(&mut out, false, refusal("first")).unwrap();
            let written = out.clone();
            let error = match ends {
                "epilog" => doc.epilog(&mut out),
                _ => doc.unwritten(&mut out, false),
            }
            .unwrap_err();
            assert_eq!(error.to_string(), "first", "{kind:?} {ends}");
            assert_eq!(out, written, "{kind:?} {ends}");
        }
        // A refused first report writes nothing, not even the document's start (NCBI's start
        // waits in its stream's buffer, which the crash loses), wherever it is refused.
        for ends in ["report", "epilog", "unwritten"] {
            let mut doc = Xml2Document::new(kind, true);
            let mut out = Vec::new();
            doc.hold_refused(&mut out, false, refusal("first")).unwrap();
            assert!(out.is_empty(), "{kind:?}");
            let error = match ends {
                "report" => put(&mut doc, b"{2}\n", &mut out),
                "epilog" => doc.epilog(&mut out),
                _ => doc.unwritten(&mut out, false),
            }
            .unwrap_err();
            assert_eq!(error.to_string(), "first", "{kind:?} {ends}");
            assert!(out.is_empty(), "{kind:?} {ends}: {} bytes", out.len());
        }
        // Where the held report is never written (a last result that joins it, at a stop), its
        // refusal is dropped with it.
        let mut doc = Xml2Document::new(kind, true);
        let mut out = Vec::new();
        put(&mut doc, b"{1}\n", &mut out).unwrap();
        doc.hold_refused(&mut out, false, refusal("first")).unwrap();
        doc.unwritten(&mut out, true).unwrap();
        assert!(!doc.held_refused(), "{kind:?}");
        assert_eq!(out, expected, "{kind:?}");
    }
}

#[test]
fn a_db_report_is_refused_at_its_arrival_after_the_reports_before_it() {
    // NCBI makes each report of a `-db` run when its result arrives, so a report that LOSAT
    // refuses is refused there, after the reports before it (remaining-gaps DECISIONS D-SO-8,
    // Owner-delegated 2026-11-28): the bytes before it are those of the reports before it, and a
    // refused first report writes nothing.
    let refusal = |text: &'static str| anyhow::anyhow!(text);
    for kind in [Xml2Kind::Single15, Xml2Kind::Single16] {
        let mut plain = Xml2Document::new(kind, false);
        let mut expected = Vec::new();
        put(&mut plain, b"{1}\n", &mut expected).unwrap();
        let mut doc = Xml2Document::new(kind, false);
        let mut out = Vec::new();
        put(&mut doc, b"{1}\n", &mut out).unwrap();
        let error = doc
            .hold_refused(&mut out, false, refusal("first"))
            .unwrap_err();
        assert_eq!(error.to_string(), "first", "{kind:?}");
        assert_eq!(out, expected, "{kind:?}");
        let mut doc = Xml2Document::new(kind, false);
        let mut out = Vec::new();
        let error = doc
            .hold_refused(&mut out, true, refusal("first"))
            .unwrap_err();
        assert_eq!(error.to_string(), "first", "{kind:?}");
        assert!(out.is_empty(), "{kind:?}");
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:768-778
#[test]
fn a_refused_report_of_side_files_leaves_its_file_empty() {
    // NCBI opens a report's side file before it makes the report, and crashes there on a title
    // that LOSAT refuses: that file stays empty, the files before it are whole and the master
    // stays empty (no epilog). NCBI BLAST+ 2.17.0 with `-subject` and `-db` alike (remaining-gaps
    // DECISIONS D-SO-8): `o_1.xml` 3,083 bytes and `o_2.xml` empty for a refused second report,
    // `o_1.xml` empty for a refused first one.
    let refusal = |text: &'static str| anyhow::anyhow!(text);
    for kind in [Xml2Kind::Files14, Xml2Kind::Files13] {
        for delayed in [true, false] {
            for (first_refused, ends) in [
                (false, "epilog"),
                (false, "report"),
                (false, "unwritten"),
                (true, "epilog"),
                (true, "report"),
            ] {
                let what = format!("{kind:?} delayed {delayed} first {first_refused} {ends}");
                let files = MemoryFiles::default();
                let stored = files.files.clone();
                let mut doc = Xml2Document::with_files(kind, delayed, files);
                let mut out = Vec::new();
                if !first_refused {
                    put(&mut doc, b"{1}\n", &mut out).unwrap();
                }
                let refused = doc.hold_refused(&mut out, false, refusal("refused"));
                // A `-subject` run holds the refusal where NCBI makes the report.
                let error = if delayed {
                    refused.unwrap();
                    match ends {
                        "epilog" => doc.epilog(&mut out),
                        "report" => put(&mut doc, b"{3}\n", &mut out),
                        _ => doc.unwritten(&mut out, false),
                    }
                    .unwrap_err()
                } else {
                    refused.unwrap_err()
                };
                assert_eq!(error.to_string(), "refused", "{what}");
                assert!(out.is_empty(), "{what}: the master");
                let expected: Vec<(u32, Vec<u8>)> = if first_refused {
                    vec![(1, Vec::new())]
                } else {
                    vec![(1, b"{1}\n".to_vec()), (2, Vec::new())]
                };
                assert_eq!(*stored.borrow(), expected, "{what}");
            }
        }
        // A side file that cannot be opened fails first, as NCBI's open does.
        let files = MemoryFiles {
            fail_at: Some(1),
            ..MemoryFiles::default()
        };
        let mut doc = Xml2Document::with_files(kind, false, files);
        let error = doc
            .hold_refused(&mut Vec::new(), false, refusal("refused"))
            .unwrap_err();
        assert!(
            error.to_string().contains("Cannot open output file"),
            "{kind:?}: {error}"
        );
    }
}

#[test]
fn a_refusal_after_a_held_report_that_fails_is_held_where_ncbi_makes_it() {
    // The held report of a `-subject` run fails where it is written (`CaughtException`, which
    // NCBI's report function catches: the program posts it and goes on) at the arrival of a
    // result that LOSAT refuses: the refusal is held all the same, and comes where its report
    // would be written.
    use crate::ncbi_exception::{NcbiException, ThrowSite};
    let refusal = |text: &'static str| anyhow::anyhow!(text);
    for kind in [Xml2Kind::Single15, Xml2Kind::Single16] {
        let mut doc = Xml2Document::new(kind, true);
        let mut out = Vec::new();
        doc.report(&mut Vec::new(), &mut out, |_, _| {
            Err(
                crate::report::blast_xml::CaughtException(NcbiException::new(
                    ThrowSite {
                        file: "src/objects/seq/../seqalign/Dense_seg.cpp",
                        line: 197,
                        kind: "CSeqalignException::eInvalidAlignment",
                        function: None,
                    },
                    "CDense_seg::GetSeqStart(): Row is empty",
                ))
                .into(),
            )
        })
        .unwrap();
        let failed = doc.hold_refused(&mut out, false, refusal("refused"));
        assert!(
            failed
                .unwrap_err()
                .is::<crate::report::blast_xml::CaughtException>(),
            "{kind:?}"
        );
        assert!(doc.held_refused(), "{kind:?}");
        let written = out.clone();
        let error = doc.epilog(&mut out).unwrap_err();
        assert_eq!(error.to_string(), "refused", "{kind:?}");
        assert_eq!(out, written, "{kind:?}");
    }
}

/// The state of a run whose second report, refused ("first"), is held after the first.
fn next_carry(kind: Xml2Kind, refusal: &dyn Fn(&'static str) -> anyhow::Error) -> Xml2Carry {
    let mut doc = Xml2Document::new(kind, true);
    let mut out = Vec::new();
    put(&mut doc, b"{1}\n", &mut out).unwrap();
    doc.hold_refused(&mut out, false, refusal("first")).unwrap();
    doc.take_carry()
}

#[test]
fn a_start_not_written_comes_with_the_next_write_or_the_stop() {
    for kind in [Xml2Kind::Single15, Xml2Kind::Single16] {
        let prolog = framing::prolog_bytes(kind);
        // A call that holds its report gave its start back (`start_not_written`): the next call's
        // first report writes it, once.
        let mut doc = Xml2Document::new(kind, true);
        let mut held = Vec::new();
        doc.start(&mut held);
        assert_eq!(held, prolog, "{kind:?}");
        put(&mut doc, b"{1}\n", &mut held).unwrap();
        assert_eq!(held, prolog, "{kind:?}");
        doc.start_not_written();
        let mut next = Xml2Document::new(kind, true);
        next.resume(doc.take_carry());
        let mut out = Vec::new();
        put(&mut next, b"{2}\n", &mut out).unwrap();
        let mut plain = Xml2Document::new(kind, true);
        let mut expected = Vec::new();
        put(&mut plain, b"{1}\n", &mut expected).unwrap();
        put(&mut plain, b"{2}\n", &mut expected).unwrap();
        assert_eq!(out, expected, "{kind:?}");
        // A run that an error stops before any call wrote the start (`Xml2Carry::start_at_stop`):
        // NCBI's exit flushes it; nothing where it was written.
        let mut carry = Xml2Carry::default();
        let mut stopped = Vec::new();
        carry.start_at_stop(kind, &mut stopped);
        assert_eq!(stopped, prolog, "{kind:?}");
        carry.start_at_stop(kind, &mut stopped);
        assert_eq!(stopped, prolog, "{kind:?}");
        let mut written = Xml2Document::new(kind, true);
        written.start(&mut Vec::new());
        let mut carry = written.take_carry();
        let mut none = Vec::new();
        carry.start_at_stop(kind, &mut none);
        assert!(none.is_empty(), "{kind:?}");
    }
}

fn one_hsp(hits_title: &'static [u8], target: Xml2Target, taxid: i32, kind: Xml2Kind) -> String {
    one_hsp_named(
        hits_title,
        target,
        taxid,
        kind,
        crate::report::blast_xml::records::UNNAMED,
    )
}

fn one_hsp_named(
    hits_title: &'static [u8],
    target: Xml2Target,
    taxid: i32,
    kind: Xml2Kind,
    taxonomy: &crate::report::blast_xml::HitTaxonomy,
) -> String {
    one_hsp_framed(hits_title, target, taxid, kind, taxonomy, [false, false])
}

/// `one_hsp_named` of an HSP that sets the frames `framed` (`XmlHsp::framed`): query frame 2,
/// hit frame -1 where set.
fn one_hsp_framed(
    hits_title: &'static [u8],
    target: Xml2Target,
    taxid: i32,
    kind: Xml2Kind,
    taxonomy: &crate::report::blast_xml::HitTaxonomy,
    framed: [bool; 2],
) -> String {
    let hit = (hits_title, taxid, taxonomy);
    one_hsp_at(hit, target, kind, 20, 5, framed)
}

/// `one_hsp_framed`'s document (its hit: title, taxid, taxonomy) with the subject's length `len`
/// and its HSP from `hit_from` to `hit_from + 5`.
fn one_hsp_at(
    (hits_title, taxid, taxonomy): (&'static [u8], i32, &crate::report::blast_xml::HitTaxonomy),
    target: Xml2Target,
    kind: Xml2Kind,
    len: crate::core::subject_pos::SubjectPos,
    hit_from: crate::core::subject_pos::SubjectPos,
    framed: [bool; 2],
) -> String {
    let matrix = FormattingMatrix::new("BLOSUM62").unwrap();
    let run = run(
        Some(&matrix),
        if target == Xml2Target::Database {
            "db/sprot"
        } else {
            ""
        },
    );
    let mut writer = Xml2Writer::new(kind, params(target));
    let masks = [
        QueryMask {
            from: 1,
            to: 2,
            frame: 0,
        },
        QueryMask {
            from: 5,
            to: 6,
            frame: -1,
        },
    ];
    let query = XmlQuery {
        id: b"Query_1",
        title: b"",
        len: 12,
        stats: XmlStats::NONE,
        message: None,
        result: ResultSet::Searched,
        masks: &masks,
        joins_held: false,
        found: false,
    };
    let mut out = Vec::new();
    writer
        .query(&run, &query, &mut out, |sink| {
            sink.hit(
                &XmlHit {
                    id: b"gnl|BL_ORD_ID|3",
                    title: hits_title,
                    accession: b"3",
                    len,
                    taxid,
                    taxonomy,
                    descriptions: &[],
                    defline_thrown: false,
                    unloaded: false,
                    lookup_throws: None,
                },
                |hsps| {
                    hsps.hsp(&XmlHsp {
                        score: 21,
                        bit_score: 12.697412345,
                        evalue: 1.515236,
                        query_from: 3,
                        query_to: 8,
                        hit_from,
                        hit_to: hit_from + 5,
                        query_frame: if framed[0] { 2 } else { 0 },
                        hit_frame: if framed[1] { -1 } else { 0 },
                        framed,
                        qrow: b"WCNYFW",
                        srow: b"WENYCW",
                        ops: None,
                        query_first: 2,
                        query_step: 1,
                        blastn: false,
                        alignment_identities: 0,
                    })
                },
            )
        })
        .unwrap();
    writer.finish(&mut out).unwrap();
    String::from_utf8(out).unwrap()
}

// A hit's `len`, `hit-from` and `hit-to` of outfmt 13-16 are their values past 2^31 (NCBI's
// `Int4` members; line RG-D2 item ls widens a subject's positions and length for subjects of 2^31
// letters or more, Owner 2026-11-30 Q-LS-OUT=A): the document of a subject of 2^31, 2^32 - 1,
// 2^32 and 2^33 + 5 letters is the one of a short subject with those numbers' digits replaced
// (outfmt 16 and 15; 14 and 13 write the same `write_report` with the same encoders, each report
// into its own file).
#[test]
fn a_hit_past_int4_is_written_with_its_values() {
    let unnamed = crate::report::blast_xml::records::UNNAMED;
    let hit = (&b"t"[..], 0, unnamed);
    for (kind, len, from, to) in [
        (
            Xml2Kind::Single16,
            "<len>7654321<",
            ">1234560<",
            ">1234565<",
        ),
        (
            Xml2Kind::Single15,
            "\"len\": 7654321,",
            ": 1234560,",
            ": 1234565,",
        ),
    ] {
        let short = one_hsp_at(
            hit,
            Xml2Target::Database,
            kind,
            7_654_321,
            1_234_560,
            [false; 2],
        );
        for text in [len, from, to] {
            assert_eq!(short.matches(text).count(), 1, "{kind:?} {text}");
        }
        for value in [1 << 31, (1 << 32) - 1, 1 << 32, (1 << 33) + 5] {
            let hit_from = value - 6;
            let expected = short
                .replace(len, &len.replace("7654321", &value.to_string()))
                .replace(from, &from.replace("1234560", &hit_from.to_string()))
                .replace(to, &to.replace("1234565", &(hit_from + 5).to_string()));
            let long = one_hsp_at(hit, Xml2Target::Database, kind, value, hit_from, [false; 2]);
            assert_eq!(long, expected, "{kind:?} {value}");
        }
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:247-259
/// XML2 and JSON write the query's and the hit's frame only where the HSP sets it
/// (`XmlHsp::framed`): the query's of BLASTX, the hit's of TBLASTN, both of TBLASTX, neither of a
/// Dense-seg program's HSP.
#[test]
fn frames_are_written_only_where_the_hsp_sets_them() {
    for kind in [Xml2Kind::Single16, Xml2Kind::Single15] {
        let (query_frame, hit_frame) = match kind {
            Xml2Kind::Single16 => ("<query-frame>2</query-frame>", "<hit-frame>-1</hit-frame>"),
            _ => ("\"query_frame\": 2", "\"hit_frame\": -1"),
        };
        for framed in [[false, false], [true, false], [false, true], [true, true]] {
            let text = one_hsp_framed(
                b"",
                Xml2Target::Database,
                0,
                kind,
                crate::report::blast_xml::records::UNNAMED,
                framed,
            );
            assert_eq!(
                text.contains(query_frame),
                framed[0],
                "{kind:?} {framed:?}: {text}"
            );
            assert_eq!(
                text.contains(hit_frame),
                framed[1],
                "{kind:?} {framed:?}: {text}"
            );
            assert_eq!(
                text.contains("frame"),
                framed[0] || framed[1],
                "{kind:?} {framed:?}: {text}"
            );
        }
    }
}

// PD-LOSAT-NCBI-DEFECTS approved exception 17, Int8 -2^63 written as digits (review C of line RG
// D1a-4, SF1): XML2's
// `db-len` of exactly -2^63, NCBI's `-0` in its serial XML (outfmt 14, 16; probe q17b of review
// C), is written as its digits, as NCBI's JSON writes it (outfmt 13, 15).
#[test]
fn a_db_len_of_minus_two_to_the_63_is_written_as_its_digits() {
    let matrix = FormattingMatrix::new("BLOSUM62").unwrap();
    let mut run = run(Some(&matrix), "db/sprot");
    run.db_len = i64::MIN;
    for (kind, written) in [
        (Xml2Kind::Single16, "<db-len>-9223372036854775808</db-len>"),
        (Xml2Kind::Single15, "\"db_len\": -9223372036854775808"),
    ] {
        let mut writer = Xml2Writer::new(kind, params(Xml2Target::Database));
        let query = XmlQuery {
            id: b"Query_1",
            title: b"",
            len: 12,
            stats: XmlStats::NONE,
            message: None,
            result: ResultSet::Searched,
            masks: &[],
            joins_held: false,
            found: false,
        };
        let mut out = Vec::new();
        writer.query(&run, &query, &mut out, |_| Ok(())).unwrap();
        writer.finish(&mut out).unwrap();
        let text = String::from_utf8(out).unwrap();
        assert!(text.contains(written), "{kind:?}: {text}");
    }
}

#[test]
fn hit_descriptions_follow_the_database_and_subject_rules() {
    // -db: the accession (the ordinal id), the stored title (empty: `<title></title>`), the taxid
    // only when non-zero
    let db = one_hsp(b"", Xml2Target::Database, 0, Xml2Kind::Single16);
    assert!(db.contains(
        "<HitDescr>\n                      <id>gnl|BL_ORD_ID|3</id>\n                      <accession>3</accession>\n                      <title></title>\n                    </HitDescr>"
    ), "{db}");
    assert!(db.contains("<db>db/sprot</db>"), "{db}");
    assert!(
        db.contains("<db-num>4</db-num>\n                  <db-len>5000</db-len>"),
        "{db}"
    );
    assert!(
        !db.contains("<query-title>"),
        "an empty title has no member"
    );
    let tax = one_hsp(b"t", Xml2Target::Database, 9606, Xml2Kind::Single16);
    assert!(
        tax.contains("<title>t</title>\n                      <taxid>9606</taxid>"),
        "{tax}"
    );
    // -subject: a local id has no accession and no taxid; the Subject_N list; no db-num
    let sub = one_hsp(
        b"s1 title",
        Xml2Target::Subjects(1),
        9606,
        Xml2Kind::Single16,
    );
    assert!(sub.contains(
        "<HitDescr>\n                      <id>gnl|BL_ORD_ID|3</id>\n                      <title>s1 title</title>\n                    </HitDescr>"
    ), "{sub}");
    assert!(
        sub.contains("<Target>\n          <subjects>Subject_1</subjects>\n        </Target>"),
        "{sub}"
    );
    assert!(!sub.contains("db-num"), "{sub}");
    // the same in JSON
    let json = one_hsp(b"t", Xml2Target::Database, 9606, Xml2Kind::Single15);
    assert!(json.contains("\"accession\": \"3\",\n                  \"title\": \"t\",\n                  \"taxid\": 9606"), "{json}");
}

/// The outfmt 15 document of a query of 220 letters (`run`'s, BLOSUM62's positives) with the one
/// `Hit` `hit`, whose HSPs `hsps` writes, by the run's parameters `params`.
fn joined_hit_15(
    hit: &XmlHit<'_>,
    params: Xml2Run,
    hsps: impl FnOnce(&mut crate::report::blast_xml::writer::HspSink<'_>) -> anyhow::Result<()>,
) -> String {
    let matrix = FormattingMatrix::new("BLOSUM62").unwrap();
    let run = run(Some(&matrix), "db/sprot");
    let mut writer = Xml2Writer::new(Xml2Kind::Single15, params);
    let query = XmlQuery {
        id: b"Query_1",
        title: b"pdq",
        len: 220,
        stats: XmlStats::NONE,
        message: None,
        result: ResultSet::Searched,
        masks: &[],
        joins_held: false,
        found: false,
    };
    let mut out = Vec::new();
    writer
        .query(&run, &query, &mut out, |sink| sink.hit(hit, hsps))
        .unwrap();
    writer.finish(&mut out).unwrap();
    String::from_utf8(out).unwrap()
}

// Line WQA D63-presort-join (probe p15, NCBI BLAST+ 2.17.0, `fix-d63/pj/p12probe`, rows a and b
// of outfmt 15; blastxml2_format.cpp:131-153): each HSP's `try` reads the Bioseq of its own
// Seq-align's subject, so in a `Hit` that shows two Bioseqs (`pdb|1AB1|A` and the blank chain
// `pdb|1AB1|`) the HSPs of each are the `catch`'s by that subject's reads (`HspSink::subject`):
// row a, the `Hit` of the subject whose Bioseq the scope does not get (its `HitDescr` of the id
// alone, its length) with the caught HSP of that subject and the whole HSP of the joined subject
// that loads; row b, the `Hit` of the subject that loads with its whole HSP and the caught HSP of
// the joined subject whose load throws. `None` keeps the `Hit`'s state; a query that the scope
// does not get (`Xml2Run::query_dropped`) keeps every HSP the `catch`'s.
#[test]
fn a_joined_subjects_hsps_are_the_catch_s_by_its_own_reads_in_15() {
    use crate::report::blast_xml::records::UNNAMED;
    use crate::report::blast_xml::HitTaxonomy;
    use crate::report::db_subject::HitDescription;
    let six_letters = crate::report::blast_xml::tests::six_letters;
    let unknown = [HitDescription {
        id: b"pdb|1AB1|A".to_vec(),
        accession: Vec::new(),
        title: None,
        taxid: 0,
        taxonomy: HitTaxonomy::Unnamed,
    }];
    let unloaded = XmlHit {
        id: b"pdb|1AB1|A",
        title: b"Unknown",
        accession: b"Unknown",
        len: 220,
        taxid: 0,
        taxonomy: UNNAMED,
        descriptions: &unknown,
        defline_thrown: true,
        unloaded: true,
        lookup_throws: None,
    };
    let row_a = joined_hit_15(&unloaded, params(Xml2Target::Database), |hsps| {
        hsps.subject(None);
        assert!(!hsps.reads_alignment());
        hsps.hsp(&XmlHsp::unaligned(1190, 462.996, 3.87997e-173, 219))?;
        hsps.subject(Some(false));
        assert!(hsps.reads_alignment());
        hsps.hsp(&six_letters(1130, 439.884, 4.9088e-164))
    });
    let expected_a = concat!(
        "          \"hits\": [\n",
        "            {\n",
        "              \"num\": 1,\n",
        "              \"description\": [\n",
        "                {\n",
        "                  \"id\": \"pdb|1AB1|A\"\n",
        "                }\n",
        "              ],\n",
        "              \"len\": 220,\n",
        "              \"hsps\": [\n",
        "                {\n",
        "                  \"num\": 1,\n",
        "                  \"bit_score\": 462.996,\n",
        "                  \"score\": 1190,\n",
        "                  \"evalue\": 3.87997e-173,\n",
        "                  \"identity\": 219,\n",
        "                  \"query_from\": 0,\n",
        "                  \"query_to\": 0,\n",
        "                  \"hit_from\": 0,\n",
        "                  \"hit_to\": 0,\n",
        "                  \"qseq\": \"\",\n",
        "                  \"hseq\": \"\"\n",
        "                },\n",
        "                {\n",
        "                  \"num\": 2,\n",
        "                  \"bit_score\": 439.884,\n",
        "                  \"score\": 1130,\n",
        "                  \"evalue\": 4.9088e-164,\n",
        "                  \"identity\": 4,\n",
        "                  \"positive\": 4,\n",
        "                  \"query_from\": 1,\n",
        "                  \"query_to\": 6,\n",
        "                  \"hit_from\": 1,\n",
        "                  \"hit_to\": 6,\n",
        "                  \"align_len\": 6,\n",
        "                  \"gaps\": 0,\n",
        "                  \"qseq\": \"WCNYFW\",\n",
        "                  \"hseq\": \"WENYCW\",\n",
        "                  \"midline\": \"W NY W\"\n",
        "                }\n",
        "              ]\n",
        "            }\n",
        "          ]",
    );
    assert!(row_a.contains(expected_a), "{row_a}");
    // Row b: the `Hit` of the subject that loads; the joined subject's HSP is caught by its own
    // load, and the next subject's HSPs start from the `Hit`'s state again.
    let blank = [HitDescription {
        id: b"pdb|1AB1| ".to_vec(),
        accession: b"1AB1".to_vec(),
        title: Some(b"blank".to_vec()),
        taxid: 0,
        taxonomy: HitTaxonomy::Unnamed,
    }];
    let loaded = XmlHit {
        id: b"pdb|1AB1| ",
        title: b"blank",
        accession: b"1AB1",
        descriptions: &blank,
        defline_thrown: false,
        unloaded: false,
        ..unloaded
    };
    let row_b = joined_hit_15(&loaded, params(Xml2Target::Database), |hsps| {
        hsps.subject(None);
        assert!(hsps.reads_alignment());
        hsps.hsp(&six_letters(1190, 462.996, 3.87997e-173))?;
        hsps.subject(Some(true));
        assert!(!hsps.reads_alignment());
        hsps.hsp(&XmlHsp::unaligned(1130, 439.884, 4.9088e-164, 212))?;
        hsps.subject(None);
        assert!(hsps.reads_alignment());
        Ok(())
    });
    let expected_b = concat!(
        "          \"hits\": [\n",
        "            {\n",
        "              \"num\": 1,\n",
        "              \"description\": [\n",
        "                {\n",
        "                  \"id\": \"pdb|1AB1| \",\n",
        "                  \"accession\": \"1AB1\",\n",
        "                  \"title\": \"blank\"\n",
        "                }\n",
        "              ],\n",
        "              \"len\": 220,\n",
        "              \"hsps\": [\n",
        "                {\n",
        "                  \"num\": 1,\n",
        "                  \"bit_score\": 462.996,\n",
        "                  \"score\": 1190,\n",
        "                  \"evalue\": 3.87997e-173,\n",
        "                  \"identity\": 4,\n",
        "                  \"positive\": 4,\n",
        "                  \"query_from\": 1,\n",
        "                  \"query_to\": 6,\n",
        "                  \"hit_from\": 1,\n",
        "                  \"hit_to\": 6,\n",
        "                  \"align_len\": 6,\n",
        "                  \"gaps\": 0,\n",
        "                  \"qseq\": \"WCNYFW\",\n",
        "                  \"hseq\": \"WENYCW\",\n",
        "                  \"midline\": \"W NY W\"\n",
        "                },\n",
        "                {\n",
        "                  \"num\": 2,\n",
        "                  \"bit_score\": 439.884,\n",
        "                  \"score\": 1130,\n",
        "                  \"evalue\": 4.9088e-164,\n",
        "                  \"identity\": 212,\n",
        "                  \"query_from\": 0,\n",
        "                  \"query_to\": 0,\n",
        "                  \"hit_from\": 0,\n",
        "                  \"hit_to\": 0,\n",
        "                  \"qseq\": \"\",\n",
        "                  \"hseq\": \"\"\n",
        "                }\n",
        "              ]\n",
        "            }\n",
        "          ]",
    );
    assert!(row_b.contains(expected_b), "{row_b}");
    // A query that the scope does not get: the HSPs of every subject of the `Hit` are the
    // `catch`'s, whatever their subject's reads.
    let dropped = Xml2Run {
        query_dropped: true,
        ..params(Xml2Target::Database)
    };
    joined_hit_15(&loaded, dropped, |hsps| {
        assert!(!hsps.reads_alignment());
        hsps.subject(Some(false));
        assert!(!hsps.reads_alignment());
        hsps.subject(None);
        assert!(!hsps.reads_alignment());
        Ok(())
    });
}

#[test]
fn query_masking_lists_the_plus_regions_and_a_nucleotide_row_is_masked_in_lower_case() {
    let out = one_hsp(b"t", Xml2Target::Database, 0, Xml2Kind::Single16);
    // the region of a minus frame is not listed
    assert!(out.contains(
        "<query-masking>\n                <Range>\n                  <from>1</from>\n                  <to>2</to>\n                </Range>\n              </query-masking>"
    ), "{out}");
    assert!(!out.contains("<from>5</from>"), "{out}");
    // the Hsp has no strand and no frame for blastp; the query row has no mask in its range
    assert!(!out.contains("-strand") && !out.contains("-frame"), "{out}");
    assert!(out.contains("<qseq>WCNYFW</qseq>"), "{out}");
}

/// BLASTN's `Hsp` (OF5a part 2): `query-strand` Plus and a `hit-strand` from the order of the
/// subject's coordinates (a Minus HSP has `hit-from` above `hit-to`), no `positive`, no frame; the
/// regions of the query (frame 0) are applied to the nucleotide row in lower case, and the
/// scores come from `reward_penalty`.
fn blastn_document(kind: Xml2Kind, minus: bool) -> String {
    let mut run = run(None, "");
    run.program = "blastn";
    run.version = "BLASTN 2.17.0+";
    run.matrix = None;
    run.reward_penalty = Some((1, -2));
    run.gap_open = 0;
    run.gap_extend = 0;
    run.filter = b"L;m;";
    let mut writer = Xml2Writer::new(kind, params(Xml2Target::Subjects(2)));
    let masks = [QueryMask {
        from: 3,
        to: 4,
        frame: 0,
    }];
    let query = XmlQuery {
        id: b"Query_1",
        title: b"",
        len: 12,
        stats: XmlStats::NONE,
        message: None,
        result: ResultSet::Searched,
        masks: &masks,
        joins_held: false,
        found: false,
    };
    let (hit_from, hit_to) = if minus { (10, 5) } else { (5, 10) };
    let mut out = Vec::new();
    writer
        .query(&run, &query, &mut out, |sink| {
            sink.hit(
                &XmlHit {
                    id: b"Subject_1",
                    title: b"",
                    accession: b"",
                    len: 20,
                    taxid: 0,
                    taxonomy: crate::report::blast_xml::records::UNNAMED,
                    descriptions: &[],
                    defline_thrown: false,
                    unloaded: false,
                    lookup_throws: None,
                },
                |hsps| {
                    hsps.hsp(&XmlHsp {
                        score: 21,
                        bit_score: 12.7,
                        evalue: 1.5,
                        query_from: 3,
                        query_to: 8,
                        hit_from,
                        hit_to,
                        query_frame: 1,
                        hit_frame: if minus { -1 } else { 1 },
                        framed: [false, false],
                        qrow: b"ACGTAC",
                        srow: b"ACGTAC",
                        ops: None,
                        query_first: 2,
                        query_step: 1,
                        blastn: true,
                        alignment_identities: 0,
                    })
                },
            )
        })
        .unwrap();
    writer.finish(&mut out).unwrap();
    String::from_utf8(out).unwrap()
}

#[test]
fn a_blastn_hsp_has_strands_no_positive_and_a_masked_row() {
    for minus in [false, true] {
        let out = blastn_document(Xml2Kind::Single16, minus);
        assert!(out.contains("<query-strand>Plus</query-strand>"), "{out}");
        let strand = if minus { "Minus" } else { "Plus" };
        assert!(
            out.contains(&format!("<hit-strand>{strand}</hit-strand>")),
            "{out}"
        );
        assert!(!out.contains("<positive>"), "{out}");
        assert!(!out.contains("-frame"), "{out}");
        // the row starts at the 0-based query position 2; the region 3 to 4 (inclusive) masks its
        // second and third letters
        assert!(out.contains("<qseq>AcgTAC</qseq>"), "{out}");
        assert!(out.contains("<sc-match>1</sc-match>"), "{out}");
        assert!(out.contains("<sc-mismatch>-2</sc-mismatch>"), "{out}");
        assert!(out.contains("<gap-open>0</gap-open>"), "{out}");
        assert!(out.contains("<filter>L;m;</filter>"), "{out}");
        // an empty subject title and no accession for a `-subject` hit
        assert!(out.contains("<title></title>"), "{out}");
        assert!(!out.contains("<accession>"), "{out}");
        // no description: no query-title
        assert!(!out.contains("<query-title>"), "{out}");
    }
}

#[test]
fn the_json_report_is_an_array_element_and_the_xml_std_mode_has_its_own_tags() {
    // JsonEncoder::array_element: the object at one level, no wrapper, a final end of line
    let mut out = Vec::new();
    let mut enc = JsonEncoder::array_element(&mut out);
    enc.begin_document("BlastOutput2");
    enc.begin_sequence("BlastOutput2");
    enc.member("report", 0);
    enc.variant("Target", "db", 0);
    enc.visible_str(b"d\"b\n");
    enc.end_variant();
    enc.end_member();
    enc.end_sequence();
    enc.end_document();
    assert_eq!(
        String::from_utf8(out).unwrap(),
        "{\n    \"report\": {\n      \"db\": \"d\\\"b\\u000A\"\n    }\n  }\n"
    );
    // the 14 side file: declaration, the root with the namespace attributes, member tags by
    // name only, a CHOICE as its type tag then the variant, an LF as `&#xa;`
    let mut out = Vec::new();
    let mut enc = XmlEncoder::xml2_document(&mut out);
    enc.begin_document("BlastOutput2");
    enc.begin_sequence("BlastOutput2");
    enc.member("report", 0);
    enc.begin_sequence("Report");
    enc.member("search-target", 3);
    enc.variant("Target", "db", 0);
    enc.visible_str(b"a\nb");
    enc.end_variant();
    enc.end_member();
    enc.member("hits", 4);
    enc.begin_list(false);
    enc.end_list();
    enc.end_member();
    enc.end_sequence();
    enc.end_member();
    enc.end_sequence();
    enc.end_document();
    assert_eq!(
        String::from_utf8(out).unwrap(),
        format!(
            "<?xml version=\"1.0\" encoding=\"US-ASCII\"?>\n<BlastOutput2{}>\n  <report>\n    <Report>\n      <search-target>\n        <Target>\n          <db>a&#xa;b</db>\n        </Target>\n      </search-target>\n      <hits></hits>\n    </Report>\n  </report>\n</BlastOutput2>\n",
            crate::report::serial::xml::XML2_ROOT_ATTRIBUTES
        )
    );
}

#[test]
fn the_scientific_name_follows_the_taxid_and_an_unknown_taxid_leaves_the_id_alone() {
    use crate::report::blast_xml::HitTaxonomy;
    let named = HitTaxonomy::Named(b"Quote \"x\", y; z".to_vec());
    let xml = one_hsp_named(b"t", Xml2Target::Database, 9606, Xml2Kind::Single16, &named);
    assert!(
        xml.contains("<taxid>9606</taxid>\n                      <sciname>Quote &quot;x&quot;, y; z</sciname>\n                    </HitDescr>"),
        "{xml}"
    );
    let json = one_hsp_named(b"t", Xml2Target::Database, 9606, Xml2Kind::Single15, &named);
    assert!(
        json.contains("\"taxid\": 9606,\n                  \"sciname\": \"Quote \\\"x\\\", y; z\""),
        "{json}"
    );
    // an empty name is written
    let empty = HitTaxonomy::Named(Vec::new());
    let xml = one_hsp_named(b"t", Xml2Target::Database, 9606, Xml2Kind::Single16, &empty);
    assert!(xml.contains("<sciname></sciname>"), "{xml}");
    // not found: the description is the id alone, the hit keeps its length
    let missing = HitTaxonomy::NotFound(Vec::new());
    let xml = one_hsp_named(
        b"t",
        Xml2Target::Database,
        9606,
        Xml2Kind::Single16,
        &missing,
    );
    assert!(
        xml.contains("<HitDescr>\n                      <id>gnl|BL_ORD_ID|3</id>\n                    </HitDescr>"),
        "{xml}"
    );
    assert!(xml.contains("<len>20</len>"), "{xml}");
    // a name without a taxid is not written
    let xml = one_hsp_named(b"t", Xml2Target::Database, 0, Xml2Kind::Single16, &named);
    assert!(!xml.contains("sciname"), "{xml}");
}

// ---- Outfmt 13 and 14: the names of the files and the master file (OF5c) ----

/// Side files in memory: the files of a test, and `fail_at` the n-th one that cannot be opened.
#[derive(Default)]
struct MemoryFiles {
    names: Vec<u8>,
    files: std::rc::Rc<std::cell::RefCell<Vec<(u32, Vec<u8>)>>>,
    fail_at: Option<u32>,
}

struct Collector(u32, std::rc::Rc<std::cell::RefCell<Vec<(u32, Vec<u8>)>>>);

impl std::io::Write for Collector {
    fn write(&mut self, data: &[u8]) -> std::io::Result<usize> {
        let mut files = self.1.borrow_mut();
        let at = files.iter().position(|(n, _)| *n == self.0).unwrap();
        files[at].1.extend_from_slice(data);
        Ok(data.len())
    }

    fn flush(&mut self) -> std::io::Result<()> {
        Ok(())
    }
}

impl SideFiles for MemoryFiles {
    fn create(&mut self, n: u32) -> std::io::Result<Box<dyn std::io::Write + '_>> {
        if self.fail_at == Some(n) {
            return Err(std::io::Error::other("is a directory"));
        }
        self.files.borrow_mut().push((n, Vec::new()));
        Ok(Box::new(Collector(n, self.files.clone())))
    }

    fn listed(&self, n: u32) -> Vec<u8> {
        let mut name = self.names.clone();
        name.extend_from_slice(format!("_{n}.x").as_bytes());
        name
    }
}

/// The master files of NCBI BLAST+ 2.17.0 for two reports (probes `naming/upper14`, `naming/xml13`,
/// `blastp_sub_emptypipe_fmt1[34]`: `S/probe5/out`).
const MASTER14_HEAD_TEXT: &str = "<?xml version=\"1.0\"?>\n<BlastXML2\nxmlns=\"http://www.ncbi.nlm.nih.gov\"\nxmlns:xi=\"http://www.w3.org/2003/XInclude\"\nxmlns:xs=\"http://www.w3.org/2001/XMLSchema-instance\"\nxs:schemaLocation=\"http://www.ncbi.nlm.nih.gov http://www.ncbi.nlm.nih.gov/data_specs/schema_alt/NCBI_BlastOutput2.xsd\">\n";

#[test]
fn the_master_files_list_the_side_files_and_the_json_master_has_no_final_end_of_line() {
    for (kind, reports, expected) in [
        (
            Xml2Kind::Files14,
            2,
            format!("{MASTER14_HEAD_TEXT}\t<xi:include href=\"b_1.x\"/>\n\t<xi:include href=\"b_2.x\"/>\n</BlastXML2>\n"),
        ),
        (
            Xml2Kind::Files14,
            0,
            format!("{MASTER14_HEAD_TEXT}</BlastXML2>\n"),
        ),
        (
            Xml2Kind::Files13,
            2,
            "{\n\t\"BlastJSON\": [\n\t\t{\"File\": \"b_1.x\" },\n\t\t{\"File\": \"b_2.x\" }\n\t]\n}".to_string(),
        ),
        (
            Xml2Kind::Files13,
            1,
            "{\n\t\"BlastJSON\": [\n\t\t{\"File\": \"b_1.x\" }\n\t]\n}".to_string(),
        ),
        (
            Xml2Kind::Files13,
            0,
            "{\n\t\"BlastJSON\": [\n\t]\n}".to_string(),
        ),
    ] {
        let files = MemoryFiles {
            names: b"b".to_vec(),
            ..MemoryFiles::default()
        };
        let stored = files.files.clone();
        let mut document = Xml2Document::with_files(kind, false, files);
        let mut master = Vec::new();
        for n in 1..=reports {
            put(&mut document, format!("report {n}\n").as_bytes(), &mut master)
                .unwrap();
        }
        // the reports go to the files, nothing to the master until the epilog
        assert!(master.is_empty(), "{kind:?}");
        document.epilog(&mut master).unwrap();
        assert_eq!(String::from_utf8(master).unwrap(), expected, "{kind:?} {reports}");
        let stored = stored.borrow();
        assert_eq!(stored.len(), reports);
        for (index, (n, bytes)) in stored.iter().enumerate() {
            assert_eq!(*n as usize, index + 1);
            assert_eq!(bytes, format!("report {n}\n").as_bytes());
        }
    }
}

#[test]
fn the_files_of_a_subject_run_are_written_one_report_late_and_a_lost_report_has_no_file() {
    // `-subject` holds the last report back: a failed batch (no epilog) leaves one file and no
    // master (probes `blastp_sub_badbatch_fmt1[34]`); `-db` writes at once (`blastp_db_badbatch_*`).
    for (delayed, files_written) in [(true, 1), (false, 2)] {
        let files = MemoryFiles::default();
        let stored = files.files.clone();
        let mut document = Xml2Document::with_files(Xml2Kind::Files14, delayed, files);
        let mut master = Vec::new();
        put(&mut document, b"q1\n", &mut master).unwrap();
        put(&mut document, b"q2\n", &mut master).unwrap();
        assert!(master.is_empty());
        assert_eq!(stored.borrow().len(), files_written, "delayed {delayed}");
    }
}

// Line PS, PS15b-4: psiblast's held report of a query whose first `Hit` throws, followed by
// another query (NCBI BLAST+ 2.17.0, `PS/ps15b4/cases_mix` m.b.u12.off.it1.13 and .14, row
// db.ps15b4.m.b.u12.b1.it1.13: the held report's file stays empty, exit status 2).
#[test]
fn a_held_report_that_failed_ends_a_run_of_side_files_before_the_next_report_is_made() {
    use crate::ncbi_exception::{NcbiException, ThrowSite};
    // Any exception that the report function catches (`CaughtException`; here the one of
    // `a_failed_report_keeps_its_separator_and_fails_where_it_is_written`).
    let exception = || {
        NcbiException::new(
            ThrowSite {
                file: "src/objects/seq/../seqalign/Seq_align.cpp",
                line: 227,
                kind: "CSeqalignException::eInvalidAlignment",
                function: None,
            },
            "CSeq_align::GetSeqRange(): Row is empty",
        )
    };
    for kind in [Xml2Kind::Files13, Xml2Kind::Files14] {
        let files = MemoryFiles::default();
        let stored = files.files.clone();
        let mut document = Xml2Document::with_files(kind, true, files);
        let mut master = Vec::new();
        put(&mut document, b"q1\n", &mut master).unwrap();
        document
            .report(&mut Vec::new(), &mut master, |_, _| {
                Err(crate::report::blast_xml::CaughtException(exception()).into())
            })
            .unwrap();
        // The next query's report arrives: the held one is written (an empty file) and ends the
        // run; the arriving report, whose subjects the run never loads, is not made.
        let mut made = false;
        document
            .report(&mut Vec::new(), &mut master, |_, _| {
                made = true;
                anyhow::bail!("a report whose subjects the run does not load")
            })
            .unwrap();
        assert!(!made, "{kind:?}");
        assert!(document.take_posts().ends_run.is_some(), "{kind:?}");
        assert_eq!(
            *stored.borrow(),
            vec![(1, b"q1\n".to_vec()), (2, Vec::new())],
            "{kind:?}"
        );
        assert!(master.is_empty(), "{kind:?}");
    }
    // The stream forms catch the held report's exception and go on: the arriving report is made
    // and held.
    let mut document = Xml2Document::new(Xml2Kind::Single16, true);
    let mut out = Vec::new();
    document
        .report(&mut Vec::new(), &mut out, |_, _| {
            Err(crate::report::blast_xml::CaughtException(exception()).into())
        })
        .unwrap();
    let mut made = false;
    let failed = document.report(&mut Vec::new(), &mut out, |_, report| {
        made = true;
        report.extend_from_slice(b"q2\n");
        Ok(crate::report::blast_xml2::framing::MadeReport::default())
    });
    assert!(made);
    assert!(failed
        .unwrap_err()
        .is::<crate::report::blast_xml::CaughtException>());
}

#[test]
fn a_side_file_that_cannot_be_opened_is_ncbis_argument_error_and_earlier_files_stay() {
    // probes `naming/unwritable13`, `unwritable14`: `Command line argument error: Cannot open
    // output file`, exit status 1; the first file is written, the master stays empty.
    let files = MemoryFiles {
        fail_at: Some(2),
        ..MemoryFiles::default()
    };
    let stored = files.files.clone();
    let mut document = Xml2Document::with_files(Xml2Kind::Files13, false, files);
    let mut master = Vec::new();
    put(&mut document, b"q1\n", &mut master).unwrap();
    let error = put(&mut document, b"q2\n", &mut master).unwrap_err();
    let native = error.downcast::<crate::cli::NativeError>().unwrap();
    assert_eq!(native.exit, 1);
    assert_eq!(
        native.message,
        b"Command line argument error: Cannot open output file\n"
    );
    assert_eq!(stored.borrow().len(), 1);
    assert!(master.is_empty());
}

#[test]
fn no_files_means_no_side_file_for_a_caller_that_has_no_output_file() {
    let mut document = Xml2Document::for_run(Xml2Kind::Files14, false, None, None);
    let error = put(&mut document, b"q1\n", &mut Vec::new()).unwrap_err();
    assert!(error.downcast_ref::<crate::cli::NativeError>().is_some());
    // outfmt 15 and 16 have no side files, with or without a name
    for kind in [Xml2Kind::Single16, Xml2Kind::Single15] {
        let mut out = Vec::new();
        let mut document =
            Xml2Document::for_run(kind, false, Some(std::path::Path::new("o.out")), None);
        put(&mut document, b"x\n", &mut out).unwrap();
        document.epilog(&mut out).unwrap();
        assert!(String::from_utf8(out).unwrap().contains("x\n"));
    }
}

/// A receiver of side files (`report::run_files::FileReceiver`) that keeps them in memory, failing at a name.
#[derive(Default)]
struct Received {
    files: std::sync::Mutex<Vec<(Vec<u8>, Vec<u8>)>>,
    fail_at: Option<&'static [u8]>,
}

impl crate::report::run_files::FileReceiver for Received {
    fn receive(&self, name: &[u8], bytes: &[u8]) -> std::io::Result<()> {
        if self.fail_at == Some(name) {
            return Err(std::io::Error::other("full"));
        }
        self.files
            .lock()
            .unwrap()
            .push((name.to_vec(), bytes.to_vec()));
        Ok(())
    }
}

/// The caller's receiver (`SideFileSink`) gets each side file whole, named as `FsSideFiles` names
/// it for the sink's `-out`, and the master lists those names; it takes the place of the run's
/// `-out`, and outfmt 15 and 16 ignore it.
#[test]
fn a_receiver_gets_the_side_files_that_the_master_lists() {
    let received = std::sync::Arc::new(Received::default());
    let sink = super::SideFileSink::new("results", received.clone());
    for (kind, ext, master) in [
        (
            Xml2Kind::Files13,
            "json",
            "{\n\t\"BlastJSON\": [\n\t\t{\"File\": \"results_1.json\" },\n\t\t{\"File\": \"results_2.json\" }\n\t]\n}",
        ),
        (
            Xml2Kind::Files14,
            "xml",
            &*format!("{MASTER14_HEAD_TEXT}\t<xi:include href=\"results_1.xml\"/>\n\t<xi:include href=\"results_2.xml\"/>\n</BlastXML2>\n"),
        ),
    ] {
        received.files.lock().unwrap().clear();
        // The sink wins over a `-out` of the run: no file is written next to it.
        let mut document =
            Xml2Document::for_run(kind, false, Some(std::path::Path::new("/nonexistent/o.out")), Some(&sink));
        let mut out = Vec::new();
        put(&mut document, b"q1\n", &mut out).unwrap();
        put(&mut document, b"q2\n", &mut out).unwrap();
        assert!(out.is_empty());
        document.epilog(&mut out).unwrap();
        assert_eq!(String::from_utf8(out).unwrap(), master);
        assert_eq!(
            *received.files.lock().unwrap(),
            [
                (format!("results_1.{ext}").into_bytes(), b"q1\n".to_vec()),
                (format!("results_2.{ext}").into_bytes(), b"q2\n".to_vec()),
            ]
        );
    }
    // A `-out` with a directory and an extension names the side files as `FsSideFiles` does.
    received.files.lock().unwrap().clear();
    let named = super::SideFileSink::new("d/Y.Json", received.clone());
    let mut document = Xml2Document::for_run(Xml2Kind::Files13, false, None, Some(&named));
    let mut out = Vec::new();
    put(&mut document, b"q\n", &mut out).unwrap();
    document.epilog(&mut out).unwrap();
    assert_eq!(received.files.lock().unwrap()[0].0, b"d/Y_1.json");
    assert!(String::from_utf8(out)
        .unwrap()
        .contains("\"Y.Json_1.json\""));
    // Outfmt 15 and 16 have no side files.
    received.files.lock().unwrap().clear();
    for kind in [Xml2Kind::Single16, Xml2Kind::Single15] {
        let mut out = Vec::new();
        let mut document = Xml2Document::for_run(kind, false, None, Some(&sink));
        put(&mut document, b"x\n", &mut out).unwrap();
        document.epilog(&mut out).unwrap();
        assert!(String::from_utf8(out).unwrap().contains("x\n"));
    }
    assert!(received.files.lock().unwrap().is_empty());
}

/// A side file that the receiver refuses is the side-file write error of every program
/// (`side_file_write_error`): the files before it were received, the master stays empty.
#[test]
fn a_receiver_that_fails_is_the_side_file_write_error() {
    let received = std::sync::Arc::new(Received {
        fail_at: Some(b"r_2.json"),
        ..Received::default()
    });
    let sink = super::SideFileSink::new("r", received.clone());
    let mut document = Xml2Document::for_run(Xml2Kind::Files13, false, None, Some(&sink));
    let mut master = Vec::new();
    put(&mut document, b"q1\n", &mut master).unwrap();
    let error = put(&mut document, b"q2\n", &mut master).unwrap_err();
    let native = error.downcast_ref::<crate::cli::NativeError>().unwrap();
    assert_eq!(
        (native.exit, native.message.as_slice()),
        (6, b"BLAST failed to write output\n".as_slice())
    );
    assert_eq!(received.files.lock().unwrap().len(), 1);
    assert!(master.is_empty());
}

/// The eight naming probes of `S/probe5/out/naming` (DESIGN_OF5 1.7): the `-out` argument, the
/// format, the side file `FsSideFiles` writes and the name the master lists. The extension is
/// dropped only if it is `.xml` (14) or `.json` (13) in any case; the master always uses the XML
/// rule and drops the directory.
#[test]
fn file_names_follow_ncbis_base_name_rules() {
    let cases = [
        ("d/X.XML", Xml2Kind::Files14, "d/X_1.xml", "X_1.xml"),
        ("d/Y.Json", Xml2Kind::Files13, "d/Y_1.json", "Y.Json_1.json"),
        ("d/k.xml", Xml2Kind::Files13, "d/k.xml_1.json", "k_1.json"),
        (
            "d/m.a.json",
            Xml2Kind::Files13,
            "d/m.a_1.json",
            "m.a.json_1.json",
        ),
        (
            "d/j.json",
            Xml2Kind::Files14,
            "d/j.json_1.xml",
            "j.json_1.xml",
        ),
        ("d/z", Xml2Kind::Files14, "d/z_1.xml", "z_1.xml"),
        ("d/.xml", Xml2Kind::Files14, "d/_1.xml", "_1.xml"),
        ("rel.xml", Xml2Kind::Files14, "rel_1.xml", "rel_1.xml"),
        // more spellings: the file name's last dot, a dot in the directory, a trailing dot
        ("a.b/c", Xml2Kind::Files14, "a.b/c_1.xml", "c_1.xml"),
        ("a.b/c.XmL", Xml2Kind::Files14, "a.b/c_1.xml", "c_1.xml"),
        ("c.", Xml2Kind::Files13, "c._1.json", "c._1.json"),
        (
            "/abs/o.JSON",
            Xml2Kind::Files13,
            "/abs/o_1.json",
            "o.JSON_1.json",
        ),
    ];
    for (out, kind, side, listed) in cases {
        let files = FsSideFiles::new(std::path::Path::new(out), kind);
        assert_eq!(
            files.path(1),
            std::path::PathBuf::from(side),
            "{out} {kind:?}"
        );
        assert_eq!(
            String::from_utf8(files.listed(1)).unwrap(),
            listed,
            "{out} {kind:?}"
        );
    }
    assert_eq!(
        base_name(std::path::Path::new("d/m.a.json"), false, true),
        b"d/m.a"
    );
    assert_eq!(
        base_name(std::path::Path::new("d/m.a.json"), true, false),
        b"m.a.json"
    );
    assert_eq!(base_name(std::path::Path::new("x.xml"), true, false), b"x");
}

#[test]
fn side_files_on_the_file_system_are_truncated_and_numbered() {
    let dir = crate::utils::test_dir::temp_dir().join(format!(
        "losat_xml2_files_{}",
        crate::utils::test_dir::process_id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    // a stale file of an earlier run: a longer file is cut to the new report (`IOS_BASE::out`)
    std::fs::write(dir.join("o.out_1.xml"), "stale stale stale stale\n").unwrap();
    std::fs::write(dir.join("o.out_3.xml"), "stale\n").unwrap();
    let out = dir.join("o.out");
    let mut document = Xml2Document::for_run(Xml2Kind::Files14, false, Some(&out), None);
    let mut master = Vec::new();
    put(&mut document, b"one\n", &mut master).unwrap();
    put(&mut document, b"two\n", &mut master).unwrap();
    document.epilog(&mut master).unwrap();
    assert_eq!(std::fs::read(dir.join("o.out_1.xml")).unwrap(), b"one\n");
    assert_eq!(std::fs::read(dir.join("o.out_2.xml")).unwrap(), b"two\n");
    // the file of a number the run did not reach stays as it was (probe `stale14`)
    assert_eq!(std::fs::read(dir.join("o.out_3.xml")).unwrap(), b"stale\n");
    let master = String::from_utf8(master).unwrap();
    assert!(master.contains("href=\"o.out_1.xml\""), "{master}");
    assert!(master.contains("href=\"o.out_2.xml\""), "{master}");
    // a directory of the name of a side file: NCBI's error
    let blocked = dir.join("p.out");
    std::fs::create_dir_all(dir.join("p.out_2.xml")).unwrap();
    let mut document = Xml2Document::for_run(Xml2Kind::Files14, false, Some(&blocked), None);
    put(&mut document, b"one\n", &mut Vec::new()).unwrap();
    let error = put(&mut document, b"two\n", &mut Vec::new()).unwrap_err();
    assert!(error.downcast_ref::<crate::cli::NativeError>().is_some());
    assert_eq!(std::fs::read(dir.join("p.out_1.xml")).unwrap(), b"one\n");
    std::fs::remove_dir_all(&dir).unwrap();
}

/// A 16 document of one `-db` query with `hits` hits titled `hits_title` (the last one `last_title`)
/// and the message `message`, with the posts of its writer (`StructuredXml::take_posts`).
fn many_hits_16(
    hits: usize,
    hits_title: &[u8],
    last_title: &[u8],
    message: Option<&[u8]>,
) -> (Vec<u8>, Vec<crate::report::blast_xml::writer::DocumentPost>) {
    let matrix = FormattingMatrix::new("BLOSUM62").unwrap();
    let run = run(Some(&matrix), "db/sprot");
    let mut writer = Xml2Writer::new(Xml2Kind::Single16, params(Xml2Target::Database));
    let query = XmlQuery {
        id: b"Query_1",
        title: b"q1",
        len: 12,
        stats: XmlStats::NONE,
        message,
        result: ResultSet::Searched,
        masks: &[],
        joins_held: false,
        found: false,
    };
    let mut out = Vec::new();
    writer.start(None, &mut out).unwrap();
    let mut posts = writer.take_posts().posts;
    let base = out.len();
    writer
        .query(&run, &query, &mut out, |sink| {
            for n in 0..hits {
                let title = if n + 1 == hits {
                    last_title
                } else {
                    hits_title
                };
                sink.hit(
                    &XmlHit {
                        id: b"gnl|BL_ORD_ID|3",
                        title,
                        accession: b"3",
                        len: 20,
                        taxid: 0,
                        taxonomy: crate::report::blast_xml::records::UNNAMED,
                        descriptions: &[],
                        defline_thrown: false,
                        unloaded: false,
                        lookup_throws: None,
                    },
                    |hsps| {
                        hsps.hsp(&XmlHsp {
                            score: 21,
                            bit_score: 12.697412345,
                            evalue: 1.515236,
                            query_from: 3,
                            query_to: 8,
                            hit_from: 5,
                            hit_to: 10,
                            query_frame: 0,
                            hit_frame: 0,
                            framed: [false, false],
                            qrow: b"WCNYFW",
                            srow: b"WENYCW",
                            ops: None,
                            query_first: 2,
                            query_step: 1,
                            blastn: false,
                            alignment_identities: 0,
                        })
                    },
                )?;
            }
            Ok(())
        })
        .unwrap();
    posts.extend(writer.take_posts().posts);
    assert!(posts.iter().all(|post| post.at >= base));
    writer.finish(&mut out).unwrap();
    posts.extend(writer.take_posts().posts);
    (out, posts)
}

#[test]
fn every_text_of_a_report_that_is_no_string_element_is_a_number() {
    // `is_string_element` decides how NCBI's buffer writes an element's text
    // (`out_buffer::xml_written_at`): the elements it leaves out hold numbers only.
    let (out, _) = many_hits_16(2, b"s1 title", b"s1 title", Some(b"Query_1 m"));
    let text = String::from_utf8(out).unwrap();
    let mut checked = 0;
    for line in text.lines().chain(INVALID_ONLY_16.lines()) {
        let line = line.trim_start();
        let Some(rest) = line.strip_prefix('<') else {
            continue;
        };
        let Some((tag, rest)) = rest.split_once('>') else {
            continue;
        };
        let Some((value, _)) = rest.split_once("</") else {
            continue;
        };
        if !super::writer::is_string_element(tag.as_bytes()) {
            assert!(value.parse::<f64>().is_ok(), "{tag}: {value}");
            checked += 1;
        }
    }
    assert!(checked > 20, "{checked}");
}

#[test]
fn a_16_report_posts_its_control_characters_and_its_exception_as_ncbi_writes_them() {
    // A control character: `#`, the post after the bytes NCBI's buffer had written (the report's
    // start until 4 KiB of it fill the buffer; K4h probe t.c01: `...description.sciname` line 39).
    let (out, posts) = many_hits_16(1, b"\x01s1 a", b"\x01s1 a", None);
    assert_eq!(posts.len(), 1);
    // The report starts after the document's start (`PrintProlog`).
    let report_start = super::framing::header16().len();
    assert_eq!(posts[0].at, report_start);
    let post = String::from_utf8(posts[0].text.clone()).unwrap();
    assert!(
        post.starts_with("Error: (803.7) [blastp] BlastOutput2.report.results.search.hits.description.title\nBad char [0x1] in string at line "),
        "{post}"
    );
    assert!(String::from_utf8_lossy(&out).contains("<title>#s1 a</title>"));
    // The same character in a message after many hits: NCBI's buffer has written some of the
    // report by then (whole buffers less the byte it keeps back).
    let (out, posts) = many_hits_16(40, b"s1 title", b"s1 title", Some(b"\x01Query_1"));
    assert_eq!(posts.len(), 1);
    let written = posts[0].at - report_start;
    let message = out.windows(9).position(|w| w == b"<message>").unwrap();
    assert!(
        written > 4000 && report_start + written < message,
        "{written}"
    );
    // An exception: the report is cut at the failing byte, the post follows it, the document
    // goes on with its end.
    let (out, posts) = many_hits_16(3, b"s1 title", b"s1 a\xc3\xa9b", None);
    assert_eq!(posts.len(), 1);
    let cut = out.len() - b"</BlastXML2>\n".len();
    assert!(out[..cut].ends_with(b"<title>s1 a"));
    assert_eq!(posts[0].at, cut);
    let post = String::from_utf8(posts[0].text.clone()).unwrap();
    // NCBI's text in LOSAT's words (`crate::wording::losat_text`).
    let first = crate::wording::losat_text("Error: [blastp]  Frame type= eFrameNamed, Object type= BlastOutput2NCBI C++ Exception:\n    T0 \"/src/corelib/ncbistr.cpp\", line 6901: Error: (CStringException::eConvert) ncbi::CUtf8::SymbolToChar() - Failed to convert symbol to requested encoding (m_Pos = 0)\n");
    assert!(post.starts_with(&*first), "{post}");
    assert!(
        post.ends_with(&*crate::wording::losat_text(
            " Frame type= eFrameNamed, Object type= BlastOutput2 (m_Pos = 0)\n\n"
        )),
        "{post}"
    );
}

/// A report that raises an exception NCBI's report function catches (`CaughtException`, BLASTX's
/// HSPs of length 0): JSON counts it, so its separator stays (`,\n,\n` for a failed middle
/// report); a `-subject` run fails where it writes the held report (the next arrival or the
/// epilog, whose end still follows).
#[test]
fn a_failed_report_keeps_its_separator_and_fails_where_it_is_written() {
    use crate::ncbi_exception::{NcbiException, ThrowSite};
    let exception = || {
        NcbiException::new(
            ThrowSite {
                file: "src/objects/seq/../seqalign/Seq_align.cpp",
                line: 227,
                kind: "CSeqalignException::eInvalidAlignment",
                function: None,
            },
            "CSeq_align::GetSeqRange(): Row is empty",
        )
    };
    let fail = |doc: &mut Xml2Document, out: &mut Vec<u8>| {
        report_with(doc, out, |_, _| {
            Err(crate::report::blast_xml::CaughtException(exception()).into())
        })
    };
    let caught = |result: anyhow::Result<()>| {
        result
            .unwrap_err()
            .is::<crate::report::blast_xml::CaughtException>()
    };
    // `-db`: a, (failed), b.
    let mut doc = Xml2Document::new(Xml2Kind::Single15, false);
    let mut out = Vec::new();
    put(&mut doc, b"{\n  a\n}\n", &mut out).unwrap();
    assert!(caught(fail(&mut doc, &mut out)));
    put(&mut doc, b"{\n  b\n}\n", &mut out).unwrap();
    doc.epilog(&mut out).unwrap();
    assert_eq!(
        String::from_utf8(out).unwrap(),
        "{\n\"BlastOutput2\": [\n{\n  a\n}\n,\n,\n{\n  b\n}\n]\n}\n"
    );
    // `-subject`: (failed) held, then a arrives: the failure; a is written by the epilog.
    let mut doc = Xml2Document::new(Xml2Kind::Single15, true);
    let mut out = Vec::new();
    fail(&mut doc, &mut out).unwrap();
    assert!(caught(put(&mut doc, b"{\n  a\n}\n", &mut out)));
    doc.epilog(&mut out).unwrap();
    assert_eq!(
        String::from_utf8(out).unwrap(),
        "{\n\"BlastOutput2\": [\n,\n{\n  a\n}\n]\n}\n"
    );
    // `-subject`: the held failed report in the epilog: the failure returned after the
    // document's end, its post marked before the end (`DocumentPosts::caught_at`).
    let mut doc = Xml2Document::new(Xml2Kind::Single16, true);
    let mut out = Vec::new();
    fail(&mut doc, &mut out).unwrap();
    assert!(caught(doc.epilog(&mut out)));
    assert_eq!(doc.take_posts().caught_at, Some(framing::header16().len()));
    assert_eq!(
        String::from_utf8(out).unwrap(),
        format!("{}</BlastXML2>\n", framing::header16())
    );
    // outfmt 15: after the separator of the held report, before the end.
    let mut doc = Xml2Document::new(Xml2Kind::Single15, true);
    let mut out = Vec::new();
    put(&mut doc, b"{\n  a\n}\n", &mut out).unwrap();
    fail(&mut doc, &mut out).unwrap();
    assert!(caught(doc.epilog(&mut out)));
    let text = String::from_utf8(out).unwrap();
    let at = doc.take_posts().caught_at.unwrap();
    assert_eq!(
        (&text[..at], &text[at..]),
        ("{\n\"BlastOutput2\": [\n{\n  a\n}\n,\n", "]\n}\n")
    );
    // The post goes there; without the mark, after the report.
    let mut posts = crate::report::blast_xml::DocumentPosts {
        caught_at: Some(3),
        ..Default::default()
    };
    assert_eq!(posts.place_caught(b"E\n".to_vec()), None);
    assert_eq!(
        (posts.posts[0].at, &posts.posts[0].text[..]),
        (3, &b"E\n"[..])
    );
    assert_eq!(posts.place_caught(b"F\n".to_vec()), Some(b"F\n".to_vec()));
}

// Line PS, PS15b-2 fix 1 (S1): the run's program type is the one owner of an iterative search
// (`ProgramType::is_iterative`, NCBI's `IsIterativeSearch`): psiblast and PSI-TBLASTN.
#[test]
fn the_program_type_decides_an_iterative_search() {
    use crate::report::record::ProgramType;
    for (program_type, iterative) in [
        (None, false),
        (Some(ProgramType::PsiBlast), true),
        (Some(ProgramType::DeltaBlast), true),
        (Some(ProgramType::PsiTblastn), true),
        (Some(ProgramType::RpsBlast), false),
        (Some(ProgramType::RpsTblastn), false),
    ] {
        let run = Xml2Run {
            program_type,
            ..params(Xml2Target::Database)
        };
        assert_eq!(run.iterative(), iterative, "{program_type:?}");
        assert_eq!(run.holds_back(), iterative, "{program_type:?}");
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2376-2378
// NCBI reference (598d8ae6): c++/src/algo/blast/format/data4xml2format.cpp:95-110
/// Probes `sub.vpair` of line RG-KB item 7c (NCBI BLAST+ 2.17.0, `-parse_deflines`): the result of
/// a query whose Seq-id matches that of the held report's first (`XmlQuery::joins_held`) is the
/// report's next `Search`, shown with the first's id, title and length and with its own message;
/// a run that stops at it writes neither result (`unwritten`).
#[test]
fn a_joined_result_is_the_next_search_of_the_held_report() {
    let first = invalid_message();
    let second = b"second message".to_vec();
    let joined = XmlQuery {
        id: b"Query_2",
        title: b"other",
        len: 40,
        message: Some(&second),
        joins_held: true,
        found: false,
        ..invalid_query(&first)
    };
    let first_text = String::from_utf8(first.clone()).unwrap();
    for (kind, alone, open, close, comma) in [
        (
            Xml2Kind::Single16,
            INVALID_ONLY_16,
            "\n            <Search>",
            "</Search>",
            "",
        ),
        (
            Xml2Kind::Single15,
            INVALID_ONLY_15,
            "\n          {",
            "\n          }",
            ",",
        ),
    ] {
        let run = run(None, "");
        let mut writer = Xml2Writer::new(kind, params(Xml2Target::Subjects(2)));
        let mut out = Vec::new();
        writer
            .query(&run, &invalid_query(&first), &mut out, |_| Ok(()))
            .unwrap();
        writer.query(&run, &joined, &mut out, |_| Ok(())).unwrap();
        writer.finish(&mut out).unwrap();
        let start = alone.find(open).unwrap();
        let end = start + alone[start..].find(close).unwrap() + close.len();
        let next = alone[start..end].replace(&first_text, "second message");
        let expected = format!("{}{comma}{next}{}", &alone[..end], &alone[end..]);
        assert_eq!(String::from_utf8(out).unwrap(), expected, "{kind:?}");
        // The run stops at the joined result: the document's start alone.
        let mut writer = Xml2Writer::new(kind, params(Xml2Target::Subjects(2)));
        let mut out = Vec::new();
        writer
            .query(&run, &invalid_query(&first), &mut out, |_| Ok(()))
            .unwrap();
        writer.unwritten(&mut out, true).unwrap();
        assert_eq!(out, framing::prolog_bytes(kind), "{kind:?}");
    }
}

/// The document and the posts of a `-subject` run of outfmt `kind` whose results are `queries`
/// (the first held, those that join it after it). After each result the writer's buffer of the
/// reports that it makes has no room: the framing hands it back empty from the first report
/// (`Xml2Document::report`), and a result that joins the held report is made in the held report's
/// own buffer (`join_search`).
fn joined_document(
    kind: Xml2Kind,
    queries: &[XmlQuery<'_>],
) -> (Vec<u8>, Vec<crate::report::blast_xml::writer::DocumentPost>) {
    let run = run(None, "");
    let mut writer = Xml2Writer::new(kind, params(Xml2Target::Subjects(2)));
    let mut out = Vec::new();
    for query in queries {
        writer.query(&run, query, &mut out, |_| Ok(())).unwrap();
        assert_eq!(writer.buffer_sizes().report, 0, "{kind:?}");
    }
    let mut posts = writer.take_posts().posts;
    writer.finish(&mut out).unwrap();
    posts.extend(writer.take_posts().posts);
    (out, posts)
}

/// The numbers after `line ` in the text of a post (the stream's lines and the source's), and the
/// text without them.
fn post_lines(text: &[u8]) -> (String, Vec<usize>) {
    let (mut words, mut lines) = (String::new(), Vec::new());
    let mut rest = std::str::from_utf8(text).unwrap();
    while let Some(at) = rest.find("line ") {
        let after = at + "line ".len();
        words.push_str(&rest[..after]);
        rest = &rest[after..];
        let digits = rest.len() - rest.trim_start_matches(|c: char| c.is_ascii_digit()).len();
        if digits > 0 {
            lines.push(rest[..digits].parse().unwrap());
            rest = &rest[digits..];
        }
    }
    words.push_str(rest);
    (words, lines)
}

/// A result that joins the held report is made in the held report's own buffer, after its end, and
/// its `Search` moves to after the held report's last (`join_search`): the writer's report buffer
/// keeps no room for it (`joined_document` asserts that buffer only: the results have no `Hit`, so
/// the scratch is not used, and the output is the caller's), and the document is the held report
/// with each joined `Search` after the one before. A joined `Search` with a control character (16),
/// a byte that is no UTF-8 (16) or a NaN (15) gives the bytes, the cut where the stream threw and
/// the posts of the same `Search` held alone, one `Search` later: the stream's lines in its posts
/// count the held report's lines before it.
#[test]
fn a_joined_result_is_made_in_the_held_reports_buffer() {
    let first = invalid_message();
    let shape = |kind: Xml2Kind| match kind {
        Xml2Kind::Single16 => (INVALID_ONLY_16, "\n            <Search>", "</Search>", ""),
        _ => (INVALID_ONLY_15, "\n          {", "\n          }", ","),
    };
    for kind in [Xml2Kind::Single16, Xml2Kind::Single15] {
        let (alone, open, close, comma) = shape(kind);
        let start = alone.find(open).unwrap();
        let end = start + alone[start..].find(close).unwrap() + close.len();
        let joined = XmlQuery {
            joins_held: true,
            ..invalid_query(&first)
        };
        let (out, _) = joined_document(kind, &[invalid_query(&first), joined, joined]);
        let search = &alone[start..end];
        let expected = format!(
            "{}{comma}{search}{comma}{search}{}",
            &alone[..end],
            &alone[end..]
        );
        assert_eq!(String::from_utf8(out).unwrap(), expected, "{kind:?}");
    }
    let nan = XmlStats {
        kappa: f64::NAN,
        ..XmlStats::NONE
    };
    for (kind, message, stats, lined) in [
        (Xml2Kind::Single16, b"\x01m".to_vec(), XmlStats::NONE, true),
        (
            Xml2Kind::Single16,
            b"m\xffm".to_vec(),
            XmlStats::NONE,
            false,
        ),
        (Xml2Kind::Single15, first.clone(), nan, true),
    ] {
        let (alone, open, close, comma) = shape(kind);
        let start = alone.find(open).unwrap();
        let end = start + alone[start..].find(close).unwrap() + close.len();
        let result = XmlQuery {
            stats,
            message: Some(&message),
            ..invalid_query(&first)
        };
        let (held, held_posts) = joined_document(kind, &[result]);
        let joined = XmlQuery {
            joins_held: true,
            ..result
        };
        let (out, posts) = joined_document(kind, &[invalid_query(&first), joined]);
        let expected = [&alone.as_bytes()[..end], comma.as_bytes(), &held[start..]].concat();
        assert_eq!(out, expected, "{kind:?} {message:?}");
        // The held report's lines before the joined `Search`: those of the first `Search`.
        let shift = alone[start..end].matches('\n').count();
        assert!(!held_posts.is_empty(), "{kind:?} {message:?}");
        assert_eq!(posts.len(), held_posts.len(), "{kind:?} {message:?}");
        let mut shifted = 0;
        for (post, held_post) in posts.iter().zip(&held_posts) {
            let (words, lines) = post_lines(&post.text);
            let (held_words, held_lines) = post_lines(&held_post.text);
            assert_eq!(words, held_words, "{kind:?} {message:?}");
            assert_eq!(lines.len(), held_lines.len(), "{kind:?} {message:?}");
            for (&line, &held_line) in lines.iter().zip(&held_lines) {
                assert!(
                    line == held_line || line == held_line + shift,
                    "{kind:?} {message:?}: line {line}, held alone {held_line}"
                );
                shifted += usize::from(line != held_line);
            }
        }
        assert_eq!(shifted > 0, lined, "{kind:?} {message:?}");
    }
}

// Line PS, PS15b-4: PHI-BLAST's pattern as read is the `pattern` of `Parameters`, after `filter` in
// blastxml2.asn's order (NCBI BLAST+ 2.17.0 `psiblast -phi_pattern ploop.pat -outfmt 16 / 15`).
#[test]
fn a_phi_pattern_follows_the_filter_in_the_parameters() {
    let message = invalid_message();
    for (kind, filter, pattern) in [
        (
            Xml2Kind::Single16,
            "          <filter>F</filter>\n",
            "          <pattern>[AG]-x(4)-G-K-[ST]&lt;</pattern>\n",
        ),
        (
            Xml2Kind::Single15,
            "        \"filter\": \"F\",\n",
            "        \"pattern\": \"[AG]-x(4)-G-K-[ST]<\",\n",
        ),
    ] {
        let run = XmlRun {
            pattern: Some(b"[AG]-x(4)-G-K-[ST]<"),
            ..run(None, "")
        };
        let mut writer = Xml2Writer::new(kind, params(Xml2Target::Subjects(2)));
        let mut out = Vec::new();
        writer
            .query(&run, &invalid_query(&message), &mut out, |_| {
                panic!("a query of an unsearched batch has no hits")
            })
            .unwrap();
        writer.finish(&mut out).unwrap();
        let text = String::from_utf8(out).unwrap();
        let plain = match kind {
            Xml2Kind::Single16 => INVALID_ONLY_16,
            _ => INVALID_ONLY_15,
        };
        assert_eq!(
            text,
            plain.replacen(filter, &format!("{filter}{pattern}"), 1),
            "{kind:?}"
        );
    }
}

#[test]
fn a_held_database_report_posts_its_hits_where_it_is_made() {
    use crate::ncbi_exception::{NcbiException, ThrowSite};
    // NCBI makes a held report's `Hit`s where it makes the report (`Xml2Document::arrive`): each
    // `Hit`'s load text (the model's), the texts of opening at the first `Hit` that asks, the
    // messages of the `Hit`'s lookups (its writer's); nothing after the `Hit` whose load threw.
    let read = |subject: u32, text: &[u8]| crate::report::query_warnings::SubjectRead {
        subject,
        text: text.to_vec(),
        load: None,
    };
    let held = |asks: bool, text: &[u8]| HeldHitText {
        asks,
        text: text.to_vec(),
    };
    let arrival = |thrown: Option<usize>| HeldArrival {
        at: 0,
        reads: vec![read(0, b"r0\n"), read(2, b"r2\n")],
        opening: b"open\n".to_vec(),
        thrown,
    };
    let texts = |posts: &crate::report::blast_xml::DocumentPosts| -> Vec<Vec<u8>> {
        posts.posts.iter().map(|post| post.text.clone()).collect()
    };
    let mut doc = Xml2Document::new(Xml2Kind::Single15, true);
    let mut out = Vec::new();
    put(&mut doc, b"{1}\n", &mut out).unwrap();
    doc.hold_hits(vec![
        held(false, b"h0\n"),
        held(true, b"h1\n"),
        held(true, b"h2\n"),
    ]);
    doc.arrive(Some(&arrival(None)));
    // The writer's own arrival before it writes the held report posts nothing more.
    put(&mut doc, b"{2}\n", &mut out).unwrap();
    assert_eq!(out, b"{\n\"BlastOutput2\": [\n{1}\n");
    assert_eq!(
        texts(&doc.take_posts()),
        vec![b"r0\nh0\nopen\nh1\nr2\nh2\n".to_vec()]
    );
    // A `Hit` whose load throws ends the making after its load's text: a held report of outfmt 14
    // that fails there posts what its `Hit`s posted before the run's end.
    let files = MemoryFiles::default();
    let mut doc = Xml2Document::with_files(Xml2Kind::Files14, true, files);
    let mut master = Vec::new();
    put(&mut doc, b"q1\n", &mut master).unwrap();
    doc.hold_hits(vec![held(false, b"h0\n"), held(true, b"h1\n")]);
    doc.arrive(Some(&arrival(Some(1))));
    doc.fail_held(NcbiException::new(
        ThrowSite {
            file: "src/objtools/blast/seqdb_reader/seqdbimpl.cpp",
            line: 1,
            kind: "CSeqDBException::eArgErr",
            function: None,
        },
        "a lookup that throws",
    ));
    put(&mut doc, b"q2\n", &mut master).unwrap();
    let posts = doc.take_posts();
    assert!(posts.ends_run.is_some());
    assert_eq!(texts(&posts), vec![b"r0\nh0\n".to_vec()]);
}

// NCBI reference (598d8ae6): c++/src/serial/objostrjson.cpp:210-217
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:879-890
#[test]
fn a_json_report_of_a_nan_or_infinite_expect_is_cut_at_its_key_with_ncbis_two_posts() {
    // NCBI 2.17.0 `-outfmt 15 -evalue -nan` (line RG item X-evalue-nan; rows db.evnan.*.o15.*):
    // each report ends after `"expect": `, the next one follows its separator, the document ends,
    // and each report posts the stream's failure (802.5) and the exception that the report
    // function catches. +inf throws at the stream's other branch (line 216).
    let message = invalid_message();
    for (expect, words) in [(f64::NAN, "not a number"), (f64::INFINITY, "infinite")] {
        let run = XmlRun {
            expect,
            ..run(None, "")
        };
        let mut writer = Xml2Writer::new(Xml2Kind::Single15, params(Xml2Target::Database));
        let mut out = Vec::new();
        for _ in 0..2 {
            writer
                .query(&run, &invalid_query(&message), &mut out, |_| {
                    panic!("a query of an unsearched batch has no hits")
                })
                .unwrap();
        }
        writer.finish(&mut out).unwrap();
        let out = String::from_utf8(out).unwrap();
        let cut = "      \"params\": {\n        \"matrix\": \"BLOSUM62\",\n        \"expect\": ";
        assert!(out.ends_with(&format!("{cut}]\n}}\n")), "{out}");
        assert_eq!(out.matches(&format!("{cut},\n{{\n")).count(), 1, "{out}");
        let posts = writer.take_posts();
        assert!(posts.ends_run.is_none());
        let thrown: Vec<&crate::report::blast_xml::writer::DocumentPost> = posts
            .posts
            .iter()
            .filter(|post| post.text.windows(14).any(|w| w == b"invalid double"))
            .collect();
        let texts: Vec<String> = thrown
            .iter()
            .map(|post| String::from_utf8_lossy(&post.text).into_owned())
            .collect();
        assert_eq!(texts.len(), 4, "{texts:?}");
        // NCBI's text in LOSAT's words (`crate::wording::losat_text`).
        let stream = crate::wording::losat_text(&format!(
            "Error: (802.5) [blastp] CObjectOStream: error at line 11: \
             BlastOutput2.report.params.expect: invalid double: {words}\n"
        ))
        .into_owned();
        assert_eq!(texts[0], stream);
        assert_eq!(texts[2], stream);
        let caught = &texts[1];
        assert!(
            caught.starts_with(&format!("Error: [blastp] line 11: invalid double: {words}"))
                && caught.contains("( at BlastOutput2.report.params.expect)"),
            "{caught}"
        );
        assert_eq!(&texts[3], caught);
        // the posts follow the report's bytes: the first after the first report's cut
        let first_cut = out.find(&format!("{cut},")).unwrap() + cut.len();
        assert_eq!(thrown[0].at, first_cut);
        assert_eq!(thrown[1].at, first_cut);
    }
}

#[test]
fn the_json_streams_throw_names_its_frames_as_ncbis_object_stack() {
    // `GetStackTrace()` names members and elements (`.E`), `AddFrameInfo` the frames (`[]` for
    // a container and its element), the position is the stream's line.
    let mut out = b"before\n".to_vec();
    let mut enc = JsonEncoder::new(&mut out);
    enc.begin_document("Doc");
    enc.begin_sequence("Doc");
    enc.member("a-list", 0);
    enc.begin_list(false);
    enc.element();
    enc.begin_sequence("Item");
    enc.member("x", 0);
    enc.real(1.5);
    enc.end_member();
    enc.end_sequence();
    enc.element();
    enc.variant("Choice", "pick", 1);
    enc.real(f64::NEG_INFINITY);
    enc.real(f64::NAN);
    let thrown = enc.take_thrown().expect("the stream threw");
    assert_eq!(thrown.trace, "Doc.a-list.E.pick");
    assert_eq!(thrown.line, 8);
    // NCBI's text in LOSAT's words (`crate::wording::losat_text`).
    assert_eq!(
        String::from_utf8(thrown.post(Some("blastp"))).unwrap(),
        crate::wording::losat_text(
            "Error: (802.5) [blastp] CObjectOStream: error at line 8: Doc.a-list.E.pick: invalid \
             double: infinite\n"
        )
    );
    let exception = thrown.exception();
    assert_eq!(exception.get_msg(), b"line 8: invalid double: infinite");
    assert_eq!(
        exception.text(),
        b"line 8: invalid double: infinite ( at Doc.a-list.[].[].pick)"
    );
    assert!(String::from_utf8(exception.ncbi_what())
        .unwrap()
        .contains("objostrjson.cpp\", line 216: Error: (CSerialException::eInvalidData) ncbi::CObjectOStreamJson::WriteDouble2() - "));
    // the bytes before the value stay
    assert_eq!(&out[7 + thrown.at - 8..7 + thrown.at], b"\"pick\": ");
}

#[test]
fn the_json_streams_rebuilt_stack_holds_the_frames_open_at_the_value() {
    // The stack rebuilt from the bytes (`json::WrittenScan`): the members and the variant closed
    // before the value leave no frame, a string's quote, colon and brackets open none, and nested
    // containers give a container and an element frame each.
    let mut out = Vec::new();
    let mut enc = JsonEncoder::new(&mut out);
    enc.begin_document("Doc");
    enc.begin_sequence("Doc");
    enc.member("done-list", 0);
    enc.begin_list(false);
    enc.element();
    enc.visible_str(b"a\": [{x");
    enc.end_list();
    enc.end_member();
    enc.member("done-choice", 1);
    enc.variant("Choice", "inner", 0);
    enc.int(1);
    enc.end_variant();
    enc.end_member();
    enc.member("lists", 2);
    enc.begin_list(false);
    enc.element();
    enc.int(0);
    enc.element();
    enc.begin_list(false);
    enc.element();
    enc.begin_sequence("Item");
    enc.member("value", 0);
    enc.real(f64::INFINITY);
    let thrown = enc.take_thrown().expect("the stream threw");
    assert_eq!(thrown.trace, "Doc.lists.E.E.value");
    assert_eq!(thrown.line, 13);
    assert_eq!(
        thrown.exception().text(),
        b"line 13: invalid double: infinite ( at Doc.lists.[].[].[].[].value)"
    );
}

/// A value that `hits_document` writes in the last HSP of a `Hit` in place of the usual ones.
#[derive(Clone)]
enum HitValue {
    Qseq(Vec<u8>),
    BitScore(f64),
}

/// The calls of a report-like document of `hits` `Hit`s (two HSPs each, titles up to 1,500
/// bytes), with `special(hit)` in the last HSP of a `Hit`; `before_hits` before the first `Hit`'s
/// element, `between` after each `Hit` (where a report written in parts drains its encoder).
fn hits_document<E: Encoder>(
    enc: &mut E,
    hits: usize,
    special: impl Fn(usize) -> Option<HitValue>,
    before_hits: impl FnOnce(&mut E),
    mut between: impl FnMut(&mut E),
) {
    enc.begin_document("BlastOutput2");
    enc.begin_sequence("BlastOutput2");
    enc.member("report", 0);
    enc.begin_sequence("Report");
    enc.member("program", 0);
    enc.visible_str(b"blastp");
    enc.end_member();
    enc.member("hits", 1);
    enc.begin_list(false);
    before_hits(enc);
    for hit in 0..hits {
        enc.element();
        enc.begin_sequence("Hit");
        enc.member("num", 0);
        enc.int(hit as i32 + 1);
        enc.end_member();
        enc.member("title", 1);
        enc.visible_str(&vec![b'a' + (hit % 26) as u8; (hit * 397) % 1_500]);
        enc.end_member();
        enc.member("hsps", 2);
        enc.begin_list(false);
        for hsp in 0..2 {
            let special = special(hit).filter(|_| hsp == 1);
            enc.element();
            enc.begin_sequence("Hsp");
            enc.member("bit-score", 0);
            match special {
                Some(HitValue::BitScore(value)) => enc.real(value),
                _ => enc.real(10.5 + hit as f64),
            }
            enc.end_member();
            enc.member("qseq", 1);
            match &special {
                Some(HitValue::Qseq(value)) => enc.visible_str(value),
                _ => enc.visible_str(b"MKV-LL"),
            }
            enc.end_member();
            enc.end_sequence();
        }
        enc.end_list();
        enc.end_member();
        enc.end_sequence();
        between(enc);
    }
    enc.end_list();
    enc.end_member();
    enc.end_sequence();
    enc.end_member();
    enc.end_sequence();
    enc.end_document();
}

/// How many of the bytes an encoder holds a test drains after a `Hit` (all, half, none).
type DrainPart<'p> = Option<&'p dyn Fn(usize) -> usize>;

/// The bytes that a test drains of `held` into `handed` (`DrainPart`), with the bytes held that
/// the model of NCBI's buffer was fed (all) and the ends of line of the document up to there as
/// `out_buffer::PieceModel` counts them (`drain_front`); none once the stream failed (a report
/// written in parts ends at its throw).
fn drain_part(
    held: &[u8],
    failed: bool,
    part: DrainPart<'_>,
    handed: &mut Vec<u8>,
) -> Option<(usize, usize, u64)> {
    let part = part.filter(|_| !failed)?;
    let count = part(held.len());
    let fed_lines = handed
        .iter()
        .chain(held)
        .filter(|&&byte| byte == b'\n')
        .count() as u64;
    handed.extend_from_slice(&held[..count]);
    Some((count, held.len(), fed_lines))
}

/// The ways `drain_part` drains: all the bytes held, half of them, none.
fn drain_parts() -> [&'static dyn Fn(usize) -> usize; 3] {
    [&|held| held, &|held| held / 2, &|_| 0]
}

#[test]
fn an_xml_report_drained_between_its_hits_gives_the_offsets_lines_and_throw_of_one_held_whole() {
    use crate::report::serial::xml::{XmlPost, XmlThrow};
    // A control character in Hit 5 (a post with its line), bytes US-ASCII cannot write in Hit 9
    // (the throw): drained after each Hit, whole or in part, the encoder gives what it gives
    // holding the report whole, its offsets and lines from the report's start.
    let special = |hit: usize| match hit {
        5 => Some(HitValue::Qseq(b"MK\x01V".to_vec())),
        9 => Some(HitValue::Qseq(b"MK\xffV".to_vec())),
        _ => None,
    };
    let write = |part: DrainPart<'_>| -> (Vec<u8>, Vec<XmlPost>, Option<Box<XmlThrow>>) {
        let mut out = b"before".to_vec();
        let mut handed = Vec::new();
        let mut enc = XmlEncoder::xml2_report(&mut out);
        hits_document(
            &mut enc,
            14,
            special,
            |_| {},
            |enc| {
                if let Some((count, fed, fed_lines)) =
                    drain_part(enc.held(), enc.error().is_some(), part, &mut handed)
                {
                    enc.drain_front(count, fed, fed_lines);
                }
            },
        );
        let (posts, thrown) = (enc.take_posts(), enc.take_thrown());
        handed.extend_from_slice(&out[6..]);
        (handed, posts, thrown)
    };
    let whole = write(None);
    assert_eq!(whole.1.len(), 1, "one replaced control character");
    assert!(whole.1[0].at > 4_096, "the post comes after a drained part");
    assert!(whole
        .2
        .as_ref()
        .is_some_and(|thrown| thrown.at > whole.1[0].at));
    for part in drain_parts() {
        assert_eq!(write(Some(part)), whole);
    }
}

#[test]
fn a_json_report_drained_between_its_hits_gives_the_throw_of_one_held_whole() {
    // A NaN in the second HSP of Hit 0 (the head kept, nothing drained yet), Hit 8 or Hit 11 (of
    // 12, in the last part): drained after each Hit, whole or in part, the throw's offset, line,
    // stack trace and frames (rebuilt from the head kept before the first Hit and the bytes from
    // the last drain on) are those of the report held whole, for a report of 15
    // (`array_element`) and of a 13 side file (the wrapper object around the root).
    use crate::report::serial::json::JsonThrow;
    for nan_hit in [0, 8, 11] {
        let special = move |hit: usize| (hit == nan_hit).then_some(HitValue::BitScore(f64::NAN));
        for array_element in [true, false] {
            let write = |part: DrainPart<'_>| -> (Vec<u8>, Option<Box<JsonThrow>>) {
                let mut out = b"before".to_vec();
                let mut handed = Vec::new();
                let mut enc = if array_element {
                    JsonEncoder::array_element(&mut out)
                } else {
                    JsonEncoder::new(&mut out)
                };
                let keep_head = |enc: &mut JsonEncoder<'_>| {
                    if part.is_some() {
                        enc.keep_stack_head();
                    }
                };
                hits_document(&mut enc, 12, special, keep_head, |enc| {
                    if let Some((count, fed, fed_lines)) = drain_part(
                        enc.document_held(),
                        enc.error().is_some(),
                        part,
                        &mut handed,
                    ) {
                        enc.drain_front(count, fed, fed_lines);
                    }
                });
                let thrown = enc.take_thrown();
                handed.extend_from_slice(&out[6..]);
                (handed, thrown)
            };
            let whole = write(None);
            let thrown = whole.1.as_ref().expect("the stream threw");
            assert!(
                nan_hit == 0 || (thrown.at > 4_096 && thrown.line > 100),
                "{}",
                thrown.line
            );
            assert_eq!(thrown.trace, "BlastOutput2.report.hits.E.hsps.E.bit-score");
            for part in drain_parts() {
                assert_eq!(
                    write(Some(part)),
                    whole,
                    "array_element {array_element}, NaN in Hit {nan_hit}"
                );
            }
        }
    }
}

#[test]
fn a_report_framed_in_parts_gives_the_bytes_cuts_and_posts_of_the_report_framed_whole() {
    // A report of 16 and one of 15 made whole (`report_with`: its one part, the last) and
    // handed in parts of three of its buffer's writes each (`begin_report`, `report_part`,
    // `end_report`): the same output, the same insertions, region and flush, the same posts (one
    // at the report's start, two in a part, one at its end).
    use crate::report::blast_xml::writer::DocumentPost;
    use crate::report::ostream::{report_pieces, Site};
    for kind in [Xml2Kind::Single16, Xml2Kind::Single15] {
        let mut report = Vec::new();
        if kind == Xml2Kind::Single16 {
            let mut enc = XmlEncoder::xml2_report(&mut report);
            hits_document(&mut enc, 30, |_| None, |_| {}, |_| {});
        } else {
            let mut enc = JsonEncoder::array_element(&mut report);
            hits_document(&mut enc, 30, |_| None, |_| {}, |_| {});
        }
        let third = report.len() / 3;
        let posts: Vec<DocumentPost> = [0, third, third, report.len()]
            .into_iter()
            .enumerate()
            .map(|(n, at)| DocumentPost {
                at,
                text: format!("post {n}\n").into_bytes(),
                cerr: false,
            })
            .collect();
        let mut doc = Xml2Document::new(kind, false);
        let mut whole = Vec::new();
        doc.start(&mut whole);
        report_with(&mut doc, &mut whole, |_, made| {
            made.extend_from_slice(&report);
            Ok(framing::MadeReport {
                posts: posts.clone(),
                ends_run: None,
            })
        })
        .unwrap();
        let whole_posts = doc.take_posts();
        let site = Site::Xml2Report {
            json: kind == Xml2Kind::Single15,
        };
        let pieces = report_pieces(site, &report);
        assert!(pieces.len() > 6, "{kind:?}: {} pieces", pieces.len());
        let mut doc = Xml2Document::new(kind, false);
        let mut out = Vec::new();
        doc.start(&mut out);
        assert_eq!(doc.begin_report(&out), site);
        let (mut from, mut next_post) = (0, 0);
        let groups: Vec<_> = pieces.chunks(3).collect();
        for (n, group) in groups.iter().enumerate() {
            let to = from + group.iter().map(|piece| piece.size).sum::<usize>();
            let mut here = Vec::new();
            while let Some(post) = posts.get(next_post).filter(|post| post.at <= to) {
                here.push(DocumentPost {
                    at: post.at - from,
                    ..post.clone()
                });
                next_post += 1;
            }
            let last = n + 1 == groups.len();
            // The bytes NCBI's buffer kept after the group's writes, which the next group writes.
            let after = match group.last() {
                Some(piece) if !last => &report[to..to + piece.leave],
                _ => &[][..],
            };
            doc.report_part(
                &report[from..to],
                group.to_vec(),
                after,
                here,
                last,
                &mut out,
            )
            .expect("a part of a 16 or 15 report");
            from = to;
        }
        doc.end_report(&out, None).expect("a 16 or 15 report ends");
        let parts_posts = doc.take_posts();
        assert_eq!(out, whole, "{kind:?}");
        assert_eq!(parts_posts.posts, whole_posts.posts, "{kind:?}");
        assert_eq!(
            parts_posts.cuts.cut_list(),
            whole_posts.cuts.cut_list(),
            "{kind:?}"
        );
        // The report in one part keeps no record of NCBI's writes: where its write fails, they
        // are taken back from its bytes (`ostream::CutCursor::region_failed`: `report_pieces` of
        // the region). The report in parts records them, the same writes.
        assert!(whole_posts.cuts.recorded_objects().is_empty(), "{kind:?}");
        let region = parts_posts
            .cuts
            .cut_list()
            .iter()
            .find(|&&(_, cut)| cut == crate::report::ostream::Cut::Site(site))
            .map(|&(at, _)| at)
            .expect("the report's region");
        assert_eq!(
            parts_posts.cuts.recorded_objects(),
            [(region, &pieces[..], &[][..])],
            "{kind:?}"
        );
    }
}

/// A document of `kind` put together from its parts: the bytes, the posts at offsets of the
/// document, where NCBI's insertions end (`ostream::Cuts::ends`), the exceptions that end the
/// run (`DocumentPosts::ends_run`, of 14 and 13) and the failed writes of a side file that end it
/// (`DocumentPosts::failed`: exit status and text).
#[derive(Debug, Default, PartialEq)]
struct PartsDocument {
    bytes: Vec<u8>,
    posts: Vec<crate::report::blast_xml::writer::DocumentPost>,
    ends: Vec<usize>,
    ends_run: Vec<String>,
    failed: Vec<(i32, String)>,
}

impl PartsDocument {
    /// `bytes` after the document so far, with what the writer made in them (`made`).
    fn append(&mut self, bytes: &[u8], made: crate::report::blast_xml::DocumentPosts) {
        use crate::report::blast_xml::writer::DocumentPost;
        let base = self.bytes.len();
        self.posts
            .extend(made.posts.into_iter().map(|post| DocumentPost {
                at: base + post.at,
                ..post
            }));
        self.ends
            .extend(made.cuts.ends().into_iter().map(|end| base + end));
        self.ends_run.extend(
            made.ends_run
                .map(|ending| String::from_utf8_lossy(ending.exception.get_msg()).into_owned()),
        );
        self.failed.extend(made.failed.map(|error| {
            (
                error.exit,
                String::from_utf8_lossy(&error.message).into_owned(),
            )
        }));
        self.bytes.extend_from_slice(bytes);
    }
}

/// The bit score of the HSP of each `Hit` of `hits_report`.
const HIT_BIT_SCORE: f64 = 12.697412345;

/// The document of `kind` of one query with `hits` `Hit`s titled `title(n)`, its report handed on
/// after each `Hit` (`HitSink::drain`, `ReportParts::hand`) where `drain`, else written at its end
/// (`ReportParts::end`); and the number of parts handed on before the report's end. The side file
/// of 14 or 13 goes next to `out` (a library call's: `files::run_side_files`).
fn hits_report(
    kind: Xml2Kind,
    hits: usize,
    title: &dyn Fn(usize) -> &'static [u8],
    drain: bool,
    out: Option<&std::path::Path>,
) -> (PartsDocument, usize) {
    let files = super::files::run_side_files(kind, out, None);
    hits_report_to(kind, hits, &|n| (title(n), HIT_BIT_SCORE), drain, files)
}

/// `hits_report` with the n-th `Hit`'s title and bit score `hit(n)`, its side files `files`.
fn hits_report_to(
    kind: Xml2Kind,
    hits: usize,
    hit: &dyn Fn(usize) -> (&'static [u8], f64),
    drain: bool,
    files: framing::RunSideFiles,
) -> (PartsDocument, usize) {
    let matrix = FormattingMatrix::new("BLOSUM62").unwrap();
    let run = run(Some(&matrix), "db/sprot");
    let params = params(Xml2Target::Database);
    let delayed = params.holds_back();
    let mut writer =
        Xml2Writer::with_document(Xml2Document::with_files(kind, delayed, files), params);
    let query = XmlQuery {
        id: b"Query_1",
        title: b"q1",
        len: 12,
        stats: XmlStats::NONE,
        message: None,
        result: ResultSet::Searched,
        masks: &[],
        joins_held: false,
        found: false,
    };
    let mut document = PartsDocument::default();
    let mut out = Vec::new();
    writer.start(None, &mut out).unwrap();
    document.append(&out, writer.take_posts());
    out.clear();
    let mut parts = 0;
    writer
        .query(&run, &query, &mut out, |sink| {
            for n in 0..hits {
                sink.hit(
                    &XmlHit {
                        id: b"gnl|BL_ORD_ID|3",
                        title: hit(n).0,
                        accession: b"3",
                        len: 20,
                        taxid: 0,
                        taxonomy: crate::report::blast_xml::records::UNNAMED,
                        descriptions: &[],
                        defline_thrown: false,
                        unloaded: false,
                        lookup_throws: None,
                    },
                    |hsps| {
                        hsps.hsp(&XmlHsp {
                            score: 21,
                            bit_score: hit(n).1,
                            evalue: 1.515236,
                            query_from: 3,
                            query_to: 8,
                            hit_from: 5,
                            hit_to: 10,
                            query_frame: 0,
                            hit_frame: 0,
                            framed: [false, false],
                            qrow: b"WCNYFW",
                            srow: b"WENYCW",
                            ops: None,
                            query_first: 2,
                            query_step: 1,
                            blastn: false,
                            alignment_identities: 0,
                        })
                    },
                )?;
                if drain {
                    sink.drain(|part, made| {
                        document.append(part, made);
                        parts += 1;
                        Ok(())
                    })?;
                }
            }
            Ok(())
        })
        .unwrap();
    document.append(&out, writer.take_posts());
    out.clear();
    writer.finish(&mut out).unwrap();
    document.append(&out, writer.take_posts());
    (document, parts)
}

#[test]
fn a_report_handed_on_after_each_hit_gives_the_document_of_the_report_written_at_its_end() {
    // M-F3b S3: a report of 16 or 15 that the stream writes as it is made goes to the output in
    // parts, each what NCBI's object stream's buffer has written after a `Hit`; put together they
    // are the report written at its end: the same bytes, the same posts at the same bytes (a
    // control character's, in a later `Hit` at several places of the buffer; a throw's), the
    // same insertions.
    const PLAIN: &[u8] = b"s1 title";
    for kind in [Xml2Kind::Single16, Xml2Kind::Single15] {
        let cases: [(&str, usize, &dyn Fn(usize) -> &'static [u8]); 4] = [
            ("plain", 90, &|_| PLAIN),
            ("control character", 70, &|n| {
                if n == 60 {
                    b"\x01s1 a"
                } else {
                    PLAIN
                }
            }),
            ("control characters", 70, &|n| {
                if n % 7 == 3 {
                    b"s1 \x02title"
                } else {
                    PLAIN
                }
            }),
            ("throw", 70, &|n| {
                if n == 50 {
                    b"s1 a\xc3\xa9b"
                } else {
                    PLAIN
                }
            }),
        ];
        for (case, hits, title) in cases {
            let (whole, none) = hits_report(kind, hits, title, false, None);
            assert_eq!(none, 0);
            let (parts, handed) = hits_report(kind, hits, title, true, None);
            assert!(handed > 3, "{kind:?} {case}: {handed} parts");
            // NCBI's JSON stream escapes a control character (`\u0001`) without a post, and
            // writes a UTF-8 title as it is (it throws only at a NaN or an infinity): of 15, only
            // the XML stream's cases post.
            let posts = case != "plain" && kind == Xml2Kind::Single16;
            assert_eq!(!whole.posts.is_empty(), posts, "{kind:?} {case}");
            assert_eq!(
                String::from_utf8_lossy(&parts.bytes),
                String::from_utf8_lossy(&whole.bytes),
                "{kind:?} {case}"
            );
            assert_eq!(parts, whole, "{kind:?} {case}");
        }
    }
}

#[test]
fn a_report_handed_on_in_parts_of_any_size_gives_the_document_of_the_report_written_at_its_end() {
    // M-F3b: the bytes a report collects before it hands a part on (`REPORT_PART`, a buffer's
    // capacity) choose no path and change no byte: a part at each `Hit` after which NCBI's buffer
    // wrote, parts of less than one of its writes (the same parts: each part holds at least the
    // write's 4,096 bytes), of several writes, of `REPORT_PART` and of more than the report
    // (handed on whole at its end) give the report written at its end, its posts (control
    // characters in many `Hit`s) and its throw at the same bytes.
    use crate::report::blast_xml::writer::{with_report_part, REPORT_PART};
    const PLAIN: &[u8] = b"s1 title";
    let posts: &dyn Fn(usize) -> &'static [u8] = &|n| {
        if n % 7 == 3 {
            b"s1 \x02title"
        } else {
            PLAIN
        }
    };
    let throw: &dyn Fn(usize) -> &'static [u8] = &|n| {
        if n == 190 {
            b"s1 a\xc3\xa9b"
        } else {
            PLAIN
        }
    };
    for kind in [Xml2Kind::Single16, Xml2Kind::Single15] {
        for (case, title) in [("posts", posts), ("throw", throw)] {
            let (whole, none) = hits_report(kind, 200, title, false, None);
            assert_eq!(none, 0);
            let mut handed = Vec::new();
            for bytes in [0, 1_000, 20_000, REPORT_PART, 1 << 30] {
                let (parts, count) =
                    with_report_part(bytes, || hits_report(kind, 200, title, true, None));
                assert_eq!(parts, whole, "{kind:?} {case} {bytes}");
                handed.push(count);
            }
            // A part is the buffer's writes since the last one: below one write's bytes the
            // parts are those of a part at each `Hit`; above it, fewer as the size grows.
            assert!(
                handed[0] == handed[1]
                    && handed[1] > handed[2]
                    && handed[2] > handed[3]
                    && handed[3] > handed[4],
                "{kind:?} {case} {handed:?}"
            );
            assert_eq!(handed[4], 0, "{kind:?} {case}");
        }
    }
}

#[test]
fn a_side_file_written_after_each_hit_is_the_file_of_the_report_written_at_its_end() {
    // M-F3b S4: a report of 14 or 13 that is not held goes to its side file in parts while it is
    // made (`Xml2Document::begin_report_in_parts`, `ostream::SideFileWriter`), each what NCBI's
    // object stream's buffer has written after a `Hit`; the file is the report written at its end,
    // and the master file, the posts (at the output's place) and the exception that ends the run
    // (an XML title that US-ASCII cannot write) are the same.
    const PLAIN: &[u8] = b"s1 title";
    let dir = crate::utils::test_dir::temp_dir().join(format!(
        "losat_xml2_side_parts_{}",
        crate::utils::test_dir::process_id()
    ));
    for kind in [Xml2Kind::Files14, Xml2Kind::Files13] {
        let side = if kind == Xml2Kind::Files14 {
            "o.out_1.xml"
        } else {
            "o.out_1.json"
        };
        let cases: [(&str, usize, &dyn Fn(usize) -> &'static [u8]); 3] = [
            ("plain", 90, &|_| PLAIN),
            ("control characters", 70, &|n| {
                if n % 7 == 3 {
                    b"s1 \x02title"
                } else {
                    PLAIN
                }
            }),
            ("throw", 70, &|n| {
                if n == 50 {
                    b"s1 a\xc3\xa9b"
                } else {
                    PLAIN
                }
            }),
        ];
        for (case, hits, title) in cases {
            let file = |name: &str, drain: bool| {
                let at = dir.join(name);
                std::fs::create_dir_all(&at).unwrap();
                let (document, parts) =
                    hits_report(kind, hits, title, drain, Some(&at.join("o.out")));
                (document, parts, std::fs::read(at.join(side)).unwrap())
            };
            let (whole, none, whole_file) = file("whole", false);
            assert_eq!(none, 0);
            let (parts, handed, parts_file) = file("parts", true);
            assert!(handed > 3, "{kind:?} {case}: {handed} parts");
            assert!(whole_file.len() > 20_000, "{kind:?} {case}");
            // 14's stream posts at a control character; its throw is not caught in the report
            // function (blastxml2_format.cpp:768-777) and ends the run instead of a post.
            let xml = kind == Xml2Kind::Files14;
            assert_eq!(
                !whole.posts.is_empty(),
                xml && case == "control characters",
                "{kind:?} {case}"
            );
            assert_eq!(
                !whole.ends_run.is_empty(),
                xml && case == "throw",
                "{kind:?} {case}"
            );
            assert_eq!(
                String::from_utf8_lossy(&parts_file),
                String::from_utf8_lossy(&whole_file),
                "{kind:?} {case}"
            );
            assert_eq!(parts, whole, "{kind:?} {case}");
        }
    }
    std::fs::remove_dir_all(&dir).unwrap();
}

/// Side files that take each report whole (the default `SideFiles::open_parts`: a caller's
/// receiver's, a holding blastx run's): each report's bytes and where they were.
struct TakenWhole(std::rc::Rc<std::cell::RefCell<Vec<(usize, Vec<u8>)>>>);

impl SideFiles for TakenWhole {
    fn create(&mut self, _n: u32) -> std::io::Result<Box<dyn std::io::Write + '_>> {
        unreachable!("a report is handed whole (`write_file`)")
    }

    fn listed(&self, _n: u32) -> Vec<u8> {
        Vec::new()
    }

    fn write_file(&mut self, _n: u32, report: &[u8]) -> anyhow::Result<()> {
        self.0
            .borrow_mut()
            .push((report.as_ptr() as usize, report.to_vec()));
        Ok(())
    }
}

#[test]
fn side_files_that_take_a_report_whole_get_a_report_in_one_part_without_a_copy() {
    // M-F3b S4 review H1: a report of 14 written in one part (a search program's, a library
    // call's) goes to side files that take it whole as the part's own bytes, not a copy (base
    // handed the report made whole to `write_file`); one written in parts is kept and handed
    // whole once, at its last part.
    use crate::report::ostream::{report_pieces, Site};
    let mut report = Vec::new();
    hits_document(
        &mut XmlEncoder::xml2_report(&mut report),
        30,
        |_| None,
        |_| {},
        |_| {},
    );
    let pieces = report_pieces(Site::Xml2Report { json: false }, &report);
    assert!(pieces.len() > 3, "{} pieces", pieces.len());
    for group in [pieces.len(), 2] {
        let taken: std::rc::Rc<std::cell::RefCell<Vec<(usize, Vec<u8>)>>> = Default::default();
        let files = TakenWhole(std::rc::Rc::clone(&taken));
        let mut doc = Xml2Document::with_files(Xml2Kind::Files14, false, files);
        let mut out = Vec::new();
        doc.start_report_in_parts(&mut out).unwrap();
        doc.begin_report_in_parts(&out).unwrap();
        let groups: Vec<_> = pieces.chunks(group).collect();
        let mut from = 0;
        for (n, part) in groups.iter().enumerate() {
            let to = from + part.iter().map(|piece| piece.size).sum::<usize>();
            let last = n + 1 == groups.len();
            doc.report_part(
                &report[from..to],
                part.to_vec(),
                &[],
                Vec::new(),
                last,
                &mut out,
            )
            .unwrap();
            from = to;
        }
        doc.end_report(&out, None).unwrap();
        assert!(out.is_empty(), "{group}");
        let taken = taken.borrow();
        assert_eq!(taken.len(), 1, "{group}");
        assert!(taken[0].1 == report, "{group}");
        let as_made = taken[0].0 == report.as_ptr() as usize;
        assert_eq!(
            as_made,
            groups.len() == 1,
            "{group}: {} parts",
            groups.len()
        );
    }
}

/// The side files of `FsSideFiles` written as the command line's process writes them
/// (`ostream::SideFileWriter` with NCBI's pieces, the posts of `program`'s stream), or each to
/// `/dev/full` where `full`.
struct PieceFiles {
    files: super::files::FsSideFiles,
    full: bool,
    /// The run's search program (`ostream::RUN_PROGRAM`); `None` is blast_formatter's.
    program: Option<&'static str>,
}

impl SideFiles for PieceFiles {
    fn create(&mut self, n: u32) -> std::io::Result<Box<dyn std::io::Write + '_>> {
        self.files.create(n)
    }

    fn listed(&self, n: u32) -> Vec<u8> {
        self.files.listed(n)
    }

    fn open_parts(&mut self, n: u32) -> anyhow::Result<framing::SideFileParts> {
        let file = if self.full {
            std::fs::OpenOptions::new().write(true).open("/dev/full")?
        } else {
            std::fs::File::create(self.files.path(n))?
        };
        Ok(framing::SideFileParts::File(
            crate::report::ostream::SideFileWriter::new(
                file,
                crate::cli::NcbiStdio::File,
                true,
                self.program,
            ),
        ))
    }
}

/// The `Hit`s of the side-file tests: each titled `s1 title` with `HIT_BIT_SCORE` but where a
/// case changes it.
const SIDE_CASES: [(&str, &dyn Fn(usize) -> (&'static [u8], f64)); 4] = [
    ("plain", &|_| (b"s1 title", HIT_BIT_SCORE)),
    ("control characters", &|n| {
        let title: &'static [u8] = if n % 7 == 3 {
            b"s1 \x02title"
        } else {
            b"s1 title"
        };
        (title, HIT_BIT_SCORE)
    }),
    ("throw", &|n| {
        let title: &'static [u8] = if n == 50 {
            b"s1 a\xc3\xa9b"
        } else {
            b"s1 title"
        };
        (title, HIT_BIT_SCORE)
    }),
    ("not a number", &|n| {
        (b"s1 title", if n == 50 { f64::NAN } else { HIT_BIT_SCORE })
    }),
];

#[test]
fn a_side_file_written_in_ncbis_pieces_is_the_file_of_a_library_call() {
    // M-F3b S4 review L1: the command line's side file of a report of 14 or 13 (`SideFileWriter`
    // fed the pieces of `ReportParts`: NCBI's buffer writes to the device), written at the
    // report's end or handed on after each `Hit`, holds the bytes of a library call's file (one
    // write per part), with the same posts and ends: a control character's posts, 14's throw at a
    // title US-ASCII cannot write and 13's at a bit score that is not a number (NCBI's JSON
    // stream throws there, after the parts written before it), each ending the run.
    let dir = crate::utils::test_dir::temp_dir().join(format!(
        "losat_xml2_side_pieces_{}",
        crate::utils::test_dir::process_id()
    ));
    for kind in [Xml2Kind::Files14, Xml2Kind::Files13] {
        let xml = kind == Xml2Kind::Files14;
        for (case, hit) in SIDE_CASES {
            let mut runs = Vec::new();
            for (pieces, drain) in [(false, false), (false, true), (true, false), (true, true)] {
                let at = dir.join(format!("{kind:?}_{pieces}_{drain}"));
                std::fs::create_dir_all(&at).unwrap();
                let out = at.join("o.out");
                let fs = super::files::FsSideFiles::new(&out, kind);
                let path = fs.path(1);
                let files: framing::RunSideFiles = if pieces {
                    Box::new(PieceFiles {
                        files: fs,
                        full: false,
                        program: Some("BLASTP"),
                    })
                } else {
                    Box::new(fs)
                };
                let (document, handed) = hits_report_to(kind, 70, hit, drain, files);
                assert_eq!(
                    handed > 3,
                    drain,
                    "{kind:?} {case} {pieces} {drain}: {handed}"
                );
                runs.push((document, std::fs::read(path).unwrap()));
            }
            let (document, file) = &runs[0];
            assert!(file.len() > 20_000, "{kind:?} {case}: {}", file.len());
            // 13's throw is posted (802.5) before it ends the run; 14's ends it without a post.
            let thrown = (xml && case == "throw") || (!xml && case == "not a number");
            assert_eq!(!document.ends_run.is_empty(), thrown, "{kind:?} {case}");
            assert_eq!(
                document.posts.len(),
                match case {
                    "control characters" if xml => 10,
                    "not a number" if !xml => 1,
                    _ => 0,
                },
                "{kind:?} {case}"
            );
            assert!(document.failed.is_empty(), "{kind:?} {case}");
            for (n, run) in runs.iter().enumerate() {
                assert_eq!(
                    String::from_utf8_lossy(&run.1),
                    String::from_utf8_lossy(file),
                    "{kind:?} {case} run {n}"
                );
                assert_eq!(&run.0, document, "{kind:?} {case} run {n}");
            }
        }
    }
    std::fs::remove_dir_all(&dir).unwrap();
}

/// The side files of `FsSideFiles` written as the command line's process writes them, each to a
/// datagram socket whose other end (`received`) keeps every write to the device as one datagram
/// (Linux: a Unix datagram holds a whole device write of more than 8 KiB).
#[cfg(target_os = "linux")]
struct RecordedFiles {
    files: super::files::FsSideFiles,
    received: std::sync::Arc<std::sync::Mutex<Vec<std::os::unix::net::UnixDatagram>>>,
}

#[cfg(target_os = "linux")]
impl SideFiles for RecordedFiles {
    fn create(&mut self, n: u32) -> std::io::Result<Box<dyn std::io::Write + '_>> {
        self.files.create(n)
    }

    fn listed(&self, n: u32) -> Vec<u8> {
        self.files.listed(n)
    }

    fn open_parts(&mut self, _n: u32) -> anyhow::Result<framing::SideFileParts> {
        let (device, received) = std::os::unix::net::UnixDatagram::pair()?;
        self.received.lock().unwrap().push(received);
        let file = std::fs::File::from(std::os::fd::OwnedFd::from(device));
        Ok(framing::SideFileParts::File(
            crate::report::ostream::SideFileWriter::new(
                file,
                crate::cli::NcbiStdio::File,
                true,
                Some("BLASTP"),
            ),
        ))
    }
}

/// A device that keeps the size of each write (a gathered one as one).
#[cfg(target_os = "linux")]
#[derive(Clone, Default)]
struct WriteSizes(std::rc::Rc<std::cell::RefCell<Vec<usize>>>);

#[cfg(target_os = "linux")]
impl std::io::Write for WriteSizes {
    fn write(&mut self, buf: &[u8]) -> std::io::Result<usize> {
        self.0.borrow_mut().push(buf.len());
        Ok(buf.len())
    }

    fn write_vectored(&mut self, bufs: &[std::io::IoSlice<'_>]) -> std::io::Result<usize> {
        let n = bufs.iter().map(|buf| buf.len()).sum();
        self.0.borrow_mut().push(n);
        Ok(n)
    }

    fn flush(&mut self) -> std::io::Result<()> {
        Ok(())
    }
}

#[cfg(target_os = "linux")]
#[test]
fn a_side_file_written_in_parts_makes_the_device_writes_of_its_report_made_whole() {
    // M-F3b S4b review L3: the device writes of a report of 14 or 13 that the command line writes
    // in parts (`SideFileWriter` fed the pieces of `ReportParts`, at the report's end or after
    // each `Hit`) are those of the same report made whole (`FsSideFiles::write_file`'s pieces:
    // `xml_pieces`, `json_pieces`): the same sizes, in order.
    use crate::report::serial::out_buffer::{json_pieces, xml_pieces};
    for kind in [Xml2Kind::Files14, Xml2Kind::Files13] {
        for (case, hit) in &SIDE_CASES[..2] {
            for drain in [false, true] {
                let received = std::sync::Arc::default();
                let files = RecordedFiles {
                    files: super::files::FsSideFiles::new(std::path::Path::new("o.out"), kind),
                    received: std::sync::Arc::clone(&received),
                };
                let (document, _) = hits_report_to(kind, 70, *hit, drain, Box::new(files));
                assert!(document.failed.is_empty() && document.ends_run.is_empty());
                let received = std::mem::take(&mut *received.lock().unwrap());
                let [socket] = &received[..] else {
                    panic!("{kind:?} {case}: {} files", received.len());
                };
                socket.set_nonblocking(true).unwrap();
                let (mut report, mut sizes) = (Vec::new(), Vec::new());
                let mut buffer = vec![0; 1 << 20];
                while let Ok(n) = socket.recv(&mut buffer) {
                    if n == 0 {
                        break;
                    }
                    report.extend_from_slice(&buffer[..n]);
                    sizes.push(n);
                }
                assert!(sizes.len() > 2, "{kind:?} {case} {drain}: {sizes:?}");
                let pieces = if kind == Xml2Kind::Files14 {
                    xml_pieces(&report, super::writer::is_string_element)
                } else {
                    json_pieces(&report)
                };
                let device = WriteSizes::default();
                let mut writer = crate::report::ostream::SideFileWriter::new(
                    device.clone(),
                    crate::cli::NcbiStdio::File,
                    true,
                    None,
                );
                writer.part(&report, &pieces).unwrap();
                assert!(writer.finish().unwrap().is_none());
                assert_eq!(sizes, *device.0.borrow(), "{kind:?} {case} {drain}");
            }
        }
    }
}

#[test]
fn a_side_file_whose_write_fails_ends_the_run_after_the_posts_made_before_the_failing_write() {
    // M-F3b S4 review M1: a 14 side file on a full device fails at its first device write (NCBI's
    // buffer's, after 8 KiB): NCBI's report ends there with the posts its object stream made
    // before that write (a control character's), then 802.5's post and exit status 0; LOSAT's
    // run ends there as a failed write, exit status 6 (Owner decision RGCUT-1, 2026-12-04,
    // Q-RGCUT=A) (`DocumentPosts::failed`), whether the report was written at its end or handed
    // on after each `Hit` (the failing write in a later part); none after it.
    if !std::path::Path::new("/dev/full").exists() {
        return;
    }
    let dir = crate::utils::test_dir::temp_dir().join(format!(
        "losat_xml2_side_full_{}",
        crate::utils::test_dir::process_id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let kind = Xml2Kind::Files14;
    let hit = SIDE_CASES[1].1;
    let run = |full: bool, drain: bool| {
        let files = PieceFiles {
            files: super::files::FsSideFiles::new(&dir.join("o.out"), kind),
            full,
            program: Some("BLASTP"),
        };
        hits_report_to(kind, 70, hit, drain, Box::new(files))
    };
    let (written, _) = run(false, false);
    let (whole, none) = run(true, false);
    let (parts, handed) = run(true, true);
    assert_eq!((none, handed > 3), (0, true), "{handed}");
    assert_eq!(parts, whole);
    assert!(written.failed.is_empty());
    let [(exit, text)] = &whole.failed[..] else {
        panic!("one failed write: {:?}", whole.failed);
    };
    assert_eq!(*exit, 6);
    assert!(text.contains("write fault"), "{text}");
    assert!(text.ends_with("BLAST failed to write output\n"), "{text}");
    let kept = whole.posts.len();
    assert!(
        kept > 0 && kept < written.posts.len(),
        "{kept} of {}",
        written.posts.len()
    );
    assert_eq!(whole.posts[..], written.posts[..kept]);
    std::fs::remove_dir_all(&dir).unwrap();
}

/// A report of 14 with `hits` `Hit`s on `/dev/full` (`PieceFiles` of `program`), held (`-subject`)
/// or not, with a post at its start and one at its end: the document's posts and the master's
/// bytes the run's end added after the report.
fn report_on_a_full_device(
    delayed: bool,
    program: Option<&'static str>,
    hits: usize,
) -> (Vec<u8>, crate::report::blast_xml::DocumentPosts, Vec<u8>) {
    use crate::report::blast_xml::writer::DocumentPost;
    let mut report = Vec::new();
    let mut enc = XmlEncoder::xml2_report(&mut report);
    hits_document(&mut enc, hits, |_| None, |_| {}, |_| {});
    let posts: Vec<DocumentPost> = [(0, "start"), (report.len(), "end")]
        .into_iter()
        .map(|(at, text)| DocumentPost {
            at,
            text: format!("post at the {text}\n").into_bytes(),
            cerr: false,
        })
        .collect();
    let kind = Xml2Kind::Files14;
    let files = PieceFiles {
        files: super::files::FsSideFiles::new(std::path::Path::new("/dev/null/o.out"), kind),
        full: true,
        program,
    };
    let mut doc = Xml2Document::with_files(kind, delayed, files);
    let mut master = Vec::new();
    doc.start(&mut master);
    report_with(&mut doc, &mut master, |_, made| {
        made.extend_from_slice(&report);
        Ok(framing::MadeReport {
            posts,
            ends_run: None,
        })
    })
    .unwrap();
    let mut written = doc.take_posts();
    let before = master.len();
    if delayed {
        // The held report is written at the run's end.
        assert!(written.posts.is_empty() && written.failed.is_none());
        doc.epilog(&mut master).unwrap();
        written = doc.take_posts();
    }
    (report, written, master.split_off(before))
}

#[test]
fn a_held_side_file_posts_the_reports_posts_before_closes_chain_and_its_write_fault() {
    // M-F3b S4b review M1 (NCBI BLAST+ 2.17.0: `blastn -query xb_qn_c01first.fna -subject
    // xb_sn_clean.fna -outfmt 14`, the query title's control character, the side file on a full
    // device; F3/tmp/rms4b/probe/run4.sh): a held report (`-subject`) is written as one written in
    // parts. Shorter than NCBI's file buffer, it fails at `Close` alone: the report's posts
    // (803.7) come before `Close`'s chain, and the run goes on to the master file. Longer, it fails
    // at the write of a piece (802.5, NCBI's exit status 0; LOSAT's 6, Q-RGCUT=A): the posts made
    // before that piece stay, and the master file stays empty.
    if !std::path::Path::new("/dev/full").exists() {
        return;
    }
    let (report, written, master) = report_on_a_full_device(true, Some("BLASTP"), 2);
    assert!(report.len() < 8_190, "{}", report.len());
    let chain = crate::report::ostream::close_failure_posts("BLASTP", report.len()).concat();
    let texts: Vec<&[u8]> = written.posts.iter().map(|post| &post.text[..]).collect();
    assert_eq!(
        texts,
        [
            &b"post at the start\n"[..],
            b"post at the end\n",
            &chain[..]
        ]
    );
    assert!(written.failed.is_none() && written.ends_run.is_none());
    assert!(master.ends_with(b"</BlastXML2>\n"), "{master:?}");
    let (report, written, master) = report_on_a_full_device(true, Some("BLASTP"), 300);
    assert!(report.len() > 3 * 8_192, "{}", report.len());
    let texts: Vec<&[u8]> = written.posts.iter().map(|post| &post.text[..]).collect();
    assert_eq!(texts, [&b"post at the start\n"[..]]);
    let failed = written.failed.expect("the write fault ends the run");
    assert_eq!(failed.exit, 6);
    let message = String::from_utf8_lossy(&failed.message);
    assert!(
        message.contains("(802.5)")
            && message.contains("write fault")
            && message.ends_with("BLAST failed to write output\n"),
        "{message}"
    );
    assert!(master.is_empty(), "{master:?}");
}

#[test]
fn blast_formatters_failed_side_file_ends_the_run_after_the_posts_made_before_it() {
    // M-F3b S4b review L2: blast_formatter's side file (no stream of NCBI's posts its failure,
    // `side_file_write_error`) keeps the report's posts made before its failed write, whether a
    // piece's write fails (a long report) or `Close` alone does (a short one), held or not.
    if !std::path::Path::new("/dev/full").exists() {
        return;
    }
    let error = crate::cli::NativeError::write_failure();
    for delayed in [false, true] {
        for (hits, kept) in [(2, 2), (300, 1)] {
            let (_, written, master) = report_on_a_full_device(delayed, None, hits);
            let texts: Vec<&[u8]> = written.posts.iter().map(|post| &post.text[..]).collect();
            let posts: [&[u8]; 2] = [b"post at the start\n", b"post at the end\n"];
            assert_eq!(texts, posts[..kept], "delayed {delayed}, {hits} hits");
            let failed = written.failed.expect("the failed write ends the run");
            assert_eq!(
                (failed.exit, failed.message),
                (error.exit, error.message.clone())
            );
            assert!(written.ends_run.is_none() && master.is_empty());
        }
    }
}

#[test]
fn a_side_file_whose_close_alone_fails_posts_closes_chain_after_the_reports_posts() {
    // M-F3b S4 review M2: a 14 report shorter than NCBI's file buffer on a full device fails only
    // at `Close` (blastxml2_format.cpp:728-742, the object stream's end after the report's
    // serialization): its chain of posts (`ostream::close_failure_posts` at the report's end)
    // comes after the report's own posts (a control character's), the run goes on; drained or not.
    if !std::path::Path::new("/dev/full").exists() {
        return;
    }
    let dir = crate::utils::test_dir::temp_dir().join(format!(
        "losat_xml2_side_close_{}",
        crate::utils::test_dir::process_id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    let kind = Xml2Kind::Files14;
    let fs = || super::files::FsSideFiles::new(&dir.join("o.out"), kind);
    let run = |full: bool, drain: bool| {
        let files = PieceFiles {
            files: fs(),
            full,
            program: Some("BLASTP"),
        };
        hits_report_to(kind, 5, SIDE_CASES[1].1, drain, Box::new(files))
    };
    let (written, _) = run(false, false);
    let size = std::fs::metadata(fs().path(1)).unwrap().len() as usize;
    assert!(size < 8_192, "{size}");
    assert_eq!(written.posts.len(), 1);
    let (whole, _) = run(true, false);
    let (parts, handed) = run(true, true);
    assert!(handed > 0, "{handed}");
    assert_eq!(parts, whole);
    assert!(whole.failed.is_empty() && whole.ends_run.is_empty());
    let chain = crate::report::ostream::close_failure_posts("BLASTP", size).concat();
    let texts: Vec<&[u8]> = whole.posts.iter().map(|post| &post.text[..]).collect();
    assert_eq!(texts, [&written.posts[0].text[..], &chain[..]]);
    std::fs::remove_dir_all(&dir).unwrap();
}

/// The stack that the scanning encoder rebuilds from the bytes it hands on
/// (`JsonEncoder::scanning`, `json::WrittenScan`), each byte handed on by itself (so the bytes are
/// split at every place: inside a string, between an escape and its byte, between a key's quote
/// and its colon), is the one rebuilt from all the bytes at the throw: the same throw (its
/// position, line and frames), after bytes that precede the document.
#[test]
fn the_json_streams_stack_is_rebuilt_from_bytes_handed_on_one_at_a_time() {
    let steps: &[fn(&mut JsonEncoder<'_>)] = &[
        |enc| enc.begin_document("Doc"),
        |enc| enc.begin_sequence("Doc"),
        |enc| enc.member("done-list", 0),
        |enc| enc.begin_list(false),
        |enc| enc.element(),
        |enc| enc.visible_str(b"a\\\": [{x"),
        |enc| enc.end_list(),
        |enc| enc.end_member(),
        |enc| enc.member("done-choice", 1),
        |enc| enc.variant("Choice", "inner", 0),
        |enc| enc.int(1),
        |enc| enc.end_variant(),
        |enc| enc.end_member(),
        |enc| enc.member("lists", 2),
        |enc| enc.begin_list(false),
        |enc| enc.element(),
        |enc| enc.int(0),
        |enc| enc.element(),
        |enc| enc.begin_list(false),
        |enc| enc.element(),
        |enc| enc.begin_sequence("Item"),
        |enc| enc.member("value", 0),
        |enc| enc.real(f64::INFINITY),
    ];
    let mut whole = b"before\n".to_vec();
    let mut enc = JsonEncoder::new(&mut whole);
    for step in steps {
        step(&mut enc);
    }
    let want = enc.take_thrown().expect("the stream threw");
    assert_eq!(want.trace, "Doc.lists.E.E.value");
    let mut out = b"before\n".to_vec();
    let mut enc = JsonEncoder::scanning(&mut out);
    for step in steps {
        step(&mut enc);
        while !enc.held().is_empty() {
            enc.drop_held(1);
        }
    }
    assert_eq!(enc.take_thrown(), Some(want));
}
