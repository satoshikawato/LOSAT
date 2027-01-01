use super::*;
use crate::algorithm::blastn::hsp::{BlastnHsp, BlastnHspList};
use crate::blastinput::seq_range::QueryInput;
use crate::report::blast_xml::{BlastXmlWriter, FoundHits, REFERENCE_MEGABLAST};
use crate::report::blast_xml2::framing::{prolog_bytes, TAIL15, TAIL16};
use crate::report::blast_xml2::{Xml2Carry, Xml2Kind, Xml2Run, Xml2Target, Xml2Writer};

// The refusal of a title that NCBI BLAST+ 2.17.0 crashes on (`names::Refusal`) where NCBI makes the
// report that shows it (remaining-gaps DECISIONS D-SO-6): queries without hits against one subject,
// so that the reports show their titles alone, written by one report call (LOSAT_X_RPTSTREAM's off
// path), by a call for each query batch and the epilog's (the stream), or by one call that an error
// of NCBI's stops.

const LETTERS: &[u8] = b"ACGTTGCAACGTTGCAACGTTGCA";
/// The title that NCBI's `x_CleanAndCompress` reads past the end of: the one title LOSAT refuses.
const PUNCTUATION: &[u8] = b", ,";
const REFUSAL: &str = "not supported by LOSAT's BLASTN";

fn records(prefix: &str, titles: &[&[u8]]) -> Vec<FastaRecord> {
    titles
        .iter()
        .enumerate()
        .map(|(index, title)| FastaRecord::new(format!("{prefix}_{}", index + 1), title, LETTERS))
        .collect()
}

fn run() -> XmlRun<'static> {
    XmlRun {
        program: "blastn",
        app: "blastn",
        version: "BLASTN 2.17.0+",
        reference: REFERENCE_MEGABLAST,
        db_name: b"",
        matrix: None,
        expect: 10.0,
        gap_open: 0,
        gap_extend: 0,
        reward_penalty: Some((1, -2)),
        filter: b"L;m;",
        db_num: 0,
        db_len: 0,
        db_len_overflow: false,
        db_lines: &[],
        pattern: None,
        positives: None,
    }
}

/// How the report calls of a run take its queries.
#[derive(Clone, Copy, Debug)]
enum Calls<'c> {
    /// One call with the epilog (the reports after the batch loop).
    One,
    /// A call for each query batch of these sizes, then the epilog's call (`x_rpt_stream`).
    Batches(&'c [usize]),
    /// One call without the epilog: an error of NCBI's stops the run after these batches.
    Stops,
}

impl Calls<'_> {
    /// Each call's queries of `count`, whether it has the epilog and whether it stops the run.
    fn plan(self, count: usize) -> Vec<(std::ops::Range<usize>, bool, bool)> {
        match self {
            Calls::One => vec![(0..count, true, false)],
            Calls::Stops => vec![(0..count, false, true)],
            Calls::Batches(sizes) => {
                assert_eq!(sizes.iter().sum::<usize>(), count);
                let mut at = 0;
                let mut plan: Vec<_> = sizes
                    .iter()
                    .map(|&size| {
                        at += size;
                        (at - size..at, false, false)
                    })
                    .collect();
                plan.push((count..count, true, false));
                plan
            }
        }
    }
}

/// One report call of `queries` into `out`; `only_xml2`: the call's one structured format is an
/// XML2 or JSON document (`BlastnXml::only_xml2`), not BLAST XML.
fn call<W: StructuredXml>(
    document: &mut W,
    queries: &[FastaRecord],
    (epilog, stops): (bool, bool),
    out: &mut Vec<u8>,
    only_xml2: bool,
) -> Result<()> {
    let hit_lists: Vec<Option<BlastnHitList>> = queries.iter().map(|_| None).collect();
    let subjects = records("Subject", &[b"subject"]);
    let hits = (&subjects[..], Default::default(), &hit_lists[..]);
    call_with_hits(document, queries, hits, (epilog, stops), out, only_xml2)
}

/// `call` against the records `subjects`, of which the scope finds those of `found` as queries,
/// with the final hit lists `hit_lists` of the queries.
fn call_with_hits<W: StructuredXml>(
    document: &mut W,
    queries: &[FastaRecord],
    (subjects, found, hit_lists): (&[FastaRecord], FoundHits<'_>, &[Option<BlastnHitList>]),
    (epilog, stops): (bool, bool),
    out: &mut Vec<u8>,
    only_xml2: bool,
) -> Result<()> {
    let query_input = QueryInput::whole(queries);
    let lengths = vec![LETTERS.len(); queries.len()];
    let length = |_: usize| LETTERS.len();
    let xml = BlastnXml {
        app: crate::blastinput::app::Program::Blastn,
        run: run(),
        queries,
        query_records: crate::algorithm::blastn::pairwise::QueryRecords::new(
            queries,
            &query_input,
            queries,
            0,
        ),
        searched_lengths: &lengths,
        stats: vec![XmlStats::NONE; queries.len()],
        messages: vec![Vec::new(); queries.len()],
        masks: Vec::new(),
        searched: Vec::new(),
        subjects: XmlSubjects::Records {
            joins_ids: true,
            records: subjects,
            length: &length,
            protein: false,
            found,
        },
        taxdb_notes: Default::default(),
        letters: SubjectLetters::new(subjects, None),
        ungapped: false,
        epilog,
        stops,
        only_xml2,
        query_scopes: None,
    };
    let mut names = SubjectNameCache::new(&xml.subjects);
    write_blastn_xml(&xml, document, &mut names, hit_lists, out, None)
}

/// The `-subject` XML2 or JSON document (`kind`) of queries titled `titles`, written by `calls`
/// with the document's state handed from call to call (`Xml2Carry`): the output and the error.
fn xml2(kind: Xml2Kind, titles: &[&[u8]], calls: Calls<'_>) -> (Vec<u8>, Option<String>) {
    xml2_of(Xml2Target::Subjects(1), kind, titles, calls)
}

/// `xml2` of the search of `target` (`-subject` or `-db`).
fn xml2_of(
    target: Xml2Target,
    kind: Xml2Kind,
    titles: &[&[u8]],
    calls: Calls<'_>,
) -> (Vec<u8>, Option<String>) {
    let queries = records("Query", titles);
    let mut carry = Xml2Carry::default();
    let mut out = Vec::new();
    for (range, epilog, stops) in calls.plan(queries.len()) {
        let params = Xml2Run {
            target,
            subject_names: None,
            gapped: true,
            cbs: 0,
            query_gencode: None,
            db_gencode: None,
            program_type: None,
            query_dropped: false,
        };
        let mut document = Xml2Writer::for_run(kind, params, None, None);
        document.document_mut().resume(std::mem::take(&mut carry));
        let result = call(
            &mut document,
            &queries[range],
            (epilog, stops),
            &mut out,
            true,
        );
        carry = document.document_mut().take_carry();
        if let Err(error) = result {
            return (out, Some(error.to_string()));
        }
    }
    (out, None)
}

fn tail(kind: Xml2Kind) -> &'static [u8] {
    match kind {
        Xml2Kind::Single15 => TAIL15,
        _ => TAIL16,
    }
}

/// What an unrefused run of `titles` writes before its document's end: the reports that NCBI
/// writes before it makes a later report.
fn before_end(kind: Xml2Kind, titles: &[&[u8]]) -> Vec<u8> {
    let (mut bytes, error) = xml2(kind, titles, Calls::One);
    assert_eq!(error, None, "{titles:?}");
    assert!(bytes.ends_with(tail(kind)), "{kind:?}");
    bytes.truncate(bytes.len() - tail(kind).len());
    bytes
}

const KINDS: [Xml2Kind; 2] = [Xml2Kind::Single16, Xml2Kind::Single15];

#[test]
fn every_layout_of_report_calls_writes_the_document_of_one() {
    let titles: [&[u8]; 4] = [b"qa", b"qb", b"qc", b"qd"];
    for kind in KINDS {
        let (one, error) = xml2(kind, &titles, Calls::One);
        assert_eq!(error, None);
        assert!(one.starts_with(&prolog_bytes(kind)) && one.ends_with(tail(kind)));
        for sizes in [&[1, 1, 1, 1][..], &[2, 2], &[3, 1], &[1, 3], &[4]] {
            assert_eq!(
                xml2(kind, &titles, Calls::Batches(sizes)),
                (one.clone(), None),
                "{kind:?} {sizes:?}"
            );
        }
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2362-2403
// A `-subject` report is made when the result of another query arrives, or in the epilog
// (blast_format.cpp:2204-2230): the refusal of its title comes there, after the reports before
// it, in every layout of the calls.
#[test]
fn a_refused_report_comes_where_ncbi_makes_it_after_the_reports_before_it() {
    for kind in KINDS {
        // In the middle: qc's report is made when qd's result arrives.
        let titles: [&[u8]; 4] = [b"qa", b"qb", PUNCTUATION, b"qd"];
        let expected = before_end(kind, &[b"qa", b"qb"]);
        for calls in [
            Calls::One,
            Calls::Batches(&[1, 1, 1, 1]),
            Calls::Batches(&[2, 2]),
            Calls::Batches(&[3, 1]),
            Calls::Batches(&[1, 3]),
            Calls::Batches(&[2, 1, 1]),
        ] {
            let (bytes, error) = xml2(kind, &titles, calls);
            assert_eq!(bytes, expected, "{kind:?} {calls:?}");
            assert!(error.is_some_and(|error| error.contains(REFUSAL)));
        }
        // The last: made in the epilog.
        let titles: [&[u8]; 2] = [b"qa", PUNCTUATION];
        let expected = before_end(kind, &[b"qa"]);
        for calls in [Calls::One, Calls::Batches(&[1, 1]), Calls::Batches(&[2])] {
            let (bytes, error) = xml2(kind, &titles, calls);
            assert_eq!(bytes, expected, "{kind:?} {calls:?}");
            assert!(error.is_some_and(|error| error.contains(REFUSAL)));
        }
        // The first: NCBI's start waits in its buffer, which the crash loses, so nothing.
        for titles in [&[PUNCTUATION, b"qb"][..], &[PUNCTUATION]] {
            for calls in [Calls::One, Calls::Batches(&[1; 2][..titles.len()])] {
                let (bytes, error) = xml2(kind, titles, calls);
                assert!(
                    bytes.is_empty(),
                    "{kind:?} {calls:?}: {} bytes",
                    bytes.len()
                );
                assert!(error.is_some_and(|error| error.contains(REFUSAL)));
            }
        }
        // Two refused reports: the first one's refusal comes, where it is made.
        let titles: [&[u8]; 3] = [b"qa", PUNCTUATION, PUNCTUATION];
        let expected = before_end(kind, &[b"qa"]);
        for calls in [
            Calls::One,
            Calls::Batches(&[1, 1, 1]),
            Calls::Batches(&[2, 1]),
        ] {
            let (bytes, error) = xml2(kind, &titles, calls);
            assert_eq!(bytes, expected, "{kind:?} {calls:?}");
            assert!(error.is_some_and(|error| error.contains(REFUSAL)));
        }
    }
}

// NCBI reference (598d8ae6): c++/src/app/blast/blastn_app.cpp:318-327
// A run that an error of NCBI's stops never reaches the epilog: the report of its last query is
// never made, nor refused, and NCBI's exit flushes what it wrote (the start, from `PrintProlog`).
#[test]
fn a_run_that_an_error_stops_never_makes_its_last_report_nor_refuses_it() {
    for kind in KINDS {
        let (bytes, error) = xml2(kind, &[b"qa", PUNCTUATION], Calls::Stops);
        assert_eq!((bytes, error), (before_end(kind, &[b"qa"]), None));
        let (bytes, error) = xml2(kind, &[PUNCTUATION], Calls::Stops);
        assert_eq!((bytes, error), (prolog_bytes(kind), None), "{kind:?}");
        // A refused report before the last is made at the last one's arrival.
        let (bytes, error) = xml2(kind, &[PUNCTUATION, b"qb"], Calls::Stops);
        assert!(bytes.is_empty() && error.is_some_and(|error| error.contains(REFUSAL)));
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2403-2416
// A `-db` report is made when its query's result arrives: the refusal of its title comes there,
// after the reports before it, in every layout of the calls, and a refused first report writes
// nothing (remaining-gaps DECISIONS D-SO-8; NCBI BLAST+ 2.17.0 writes 3,192 bytes of outfmt 16 for
// `na` then `, ,` in one batch and in two: rows db.dxs.blastn.dtl1.16 and dtl.16).
#[test]
fn a_db_report_is_refused_where_ncbi_makes_it_after_the_reports_before_it() {
    let db = |kind, titles: &[&[u8]], calls| xml2_of(Xml2Target::Database, kind, titles, calls);
    let before_end_db = |kind, titles: &[&[u8]]| {
        let (mut bytes, error) = db(kind, titles, Calls::One);
        assert_eq!(error, None, "{titles:?}");
        assert!(bytes.ends_with(tail(kind)), "{kind:?}");
        bytes.truncate(bytes.len() - tail(kind).len());
        bytes
    };
    for kind in KINDS {
        let titles: [&[u8]; 4] = [b"qa", b"qb", PUNCTUATION, b"qd"];
        let expected = before_end_db(kind, &[b"qa", b"qb"]);
        for calls in [
            Calls::One,
            Calls::Stops,
            Calls::Batches(&[1, 1, 1, 1]),
            Calls::Batches(&[2, 2]),
            Calls::Batches(&[3, 1]),
            Calls::Batches(&[1, 3]),
            Calls::Batches(&[4]),
        ] {
            let (bytes, error) = db(kind, &titles, calls);
            assert_eq!(bytes, expected, "{kind:?} {calls:?}");
            assert!(error.is_some_and(|error| error.contains(REFUSAL)));
        }
        for titles in [&[PUNCTUATION, b"qb"][..], &[PUNCTUATION]] {
            for calls in [
                Calls::One,
                Calls::Stops,
                Calls::Batches(&[1; 2][..titles.len()]),
            ] {
                let (bytes, error) = db(kind, titles, calls);
                assert!(
                    bytes.is_empty(),
                    "{kind:?} {calls:?}: {} bytes",
                    bytes.len()
                );
                assert!(error.is_some_and(|error| error.contains(REFUSAL)));
            }
        }
    }
}

/// An output that a post's tie flushes (`tied`) or not, and its bytes.
struct Output {
    bytes: Vec<u8>,
    tied: bool,
}

impl std::io::Write for Output {
    fn write(&mut self, bytes: &[u8]) -> std::io::Result<usize> {
        self.bytes.extend_from_slice(bytes);
        Ok(bytes.len())
    }

    fn flush(&mut self) -> std::io::Result<()> {
        Ok(())
    }
}

impl crate::report::ostream::ReportWrite for Output {
    fn tied_to_posts(&self) -> bool {
        self.tied
    }
}

// NCBI reference (598d8ae6): c++/src/corelib/ncbidiag.cpp:6476-6493
// LOSAT's flush before a post on the diagnostics writes the waiting start only where the post's
// tie flushes NCBI's stream (standard output); NCBI's own flush, a write or a region writes it in
// any case (NCBI BLAST+ 2.17.0: a reader's warning before a refused first report leaves 275
// bytes of outfmt 16 on standard output and none in `-out`; remaining-gaps DECISIONS D-SO-8).
#[test]
fn a_post_writes_the_waiting_start_only_through_the_tie_of_standard_output() {
    use crate::report::ostream::ReportWrite;
    use std::io::Write;
    for tied in [true, false] {
        let mut output = Output {
            bytes: Vec::new(),
            tied,
        };
        let mut writer = StartFirst {
            inner: &mut output,
            start: b"start".to_vec(),
        };
        assert_eq!(writer.tied_to_posts(), tied);
        writer.flush().unwrap();
        let left = writer.start.clone();
        writer.ncbi_flush().unwrap();
        writer.write_all(b" report").unwrap();
        assert_eq!(
            (left, output.bytes),
            (
                if tied { Vec::new() } else { b"start".to_vec() },
                b"start report".to_vec()
            ),
            "tied {tied}"
        );
    }
}

/// A report call that only holds its report writes nothing, not even the start of the document:
/// the next call writes the start with the report (`StartFirst`, `start_not_written`).
#[test]
fn the_start_comes_with_the_first_written_report() {
    for kind in KINDS {
        let queries = records("Query", &[b"qa", b"qb"]);
        let params = || Xml2Run {
            target: Xml2Target::Subjects(1),
            subject_names: None,
            gapped: true,
            cbs: 0,
            query_gencode: None,
            db_gencode: None,
            program_type: None,
            query_dropped: false,
        };
        let mut out = Vec::new();
        let mut document = Xml2Writer::for_run(kind, params(), None, None);
        call(&mut document, &queries[..1], (false, false), &mut out, true).expect("qa's call");
        assert!(out.is_empty(), "{kind:?}: {} bytes", out.len());
        let carry = document.document_mut().take_carry();
        let mut document = Xml2Writer::for_run(kind, params(), None, None);
        document.document_mut().resume(carry);
        call(&mut document, &queries[1..], (false, false), &mut out, true).expect("qb's call");
        assert_eq!(out, before_end(kind, &[b"qa", b"qb"])[..out.len()]);
        assert!(out.starts_with(&prolog_bytes(kind)) && out.len() > prolog_bytes(kind).len());
    }
}

/// BLAST XML (outfmt 5) of queries titled `titles` written by `calls`: each call's writer numbers
/// its queries after those of the calls before (`BlastXmlWriter::new`).
fn xml5(titles: &[&[u8]], calls: Calls<'_>) -> (Vec<u8>, Option<String>) {
    let queries = records("Query", titles);
    let mut out = Vec::new();
    for (range, epilog, stops) in calls.plan(queries.len()) {
        let mut document = BlastXmlWriter::new(range.start);
        if let Err(error) = call(
            &mut document,
            &queries[range],
            (epilog, stops),
            &mut out,
            false,
        ) {
            return (out, Some(error.to_string()));
        }
    }
    (out, None)
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml_format.cpp:724-766
// BLAST XML writes each report at once: a call refuses its reports before its first byte, after the
// reports of the calls before (OWNER_DECISIONS 44 + D-SO-2/D-SO-6, Owner-delegated; the form of Q-X2c), without the document's end.
#[test]
fn blast_xml_refuses_a_batch_before_its_first_byte() {
    let (one, error) = xml5(&[b"qa"], Calls::One);
    assert_eq!(error, None);
    let end = b"\n</BlastOutput_iterations>\n</BlastOutput>\n\n";
    assert!(one.ends_with(end));
    let titles: [&[u8]; 2] = [b"qa", PUNCTUATION];
    let (bytes, error) = xml5(&titles, Calls::Batches(&[1, 1]));
    assert_eq!(bytes, one[..one.len() - end.len()]);
    assert!(error.is_some_and(|error| error.contains(REFUSAL)));
    for calls in [Calls::One, Calls::Batches(&[2])] {
        let (bytes, error) = xml5(&titles, calls);
        assert!(bytes.is_empty(), "{calls:?}");
        assert!(error.is_some_and(|error| error.contains(REFUSAL)));
    }
}

/// A list of one HSP over all the letters of subject `s_idx`.
fn whole_list(s_idx: u32) -> BlastnHspList {
    let length = LETTERS.len();
    BlastnHspList {
        oid: s_idx,
        query_index: 0,
        hsps: vec![BlastnHsp {
            identity: 100.0,
            length,
            mismatch: 0,
            gapopen: 0,
            q_start: 1,
            q_end: length,
            s_start: 1,
            s_end: length,
            e_value: 1e-9,
            bit_score: 45.0,
            num_ident: length,
            query_frame: 1,
            query_length: length,
            q_idx: 0,
            s_idx,
            raw_score: 24,
            internal_q_offset_0: 0,
            internal_q_end_0: length as i32,
            internal_s_offset_0: 0,
            internal_s_end_0: length,
            internal_query_context_offset: 0,
            gap_info: None,
            num_positives: 0,
        }],
        best_evalue: 1e-9,
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml_format.cpp:142-165
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:131-153
// Two subjects shown in one `Hit` (`pdb|1ABC|A` and `pdb|1ABC|`, whose ids match), of which the
// scope finds one as the query: each HSP is read by its own subject's id, in either order (NCBI
// 2.17.0's outputs are `tests/fixtures/outfmt16/pd_join_*`, read by `parse_deflines_subject.rs`).
#[test]
fn each_hsp_of_a_joined_hit_reads_its_own_subject() {
    use crate::blastinput::fasta_reader::believed::BelievedIds;
    use crate::blastinput::fasta_reader::RecordSource;
    use crate::report::query_bioseq::{FoundShown, QueryRecordRef};
    let queries = records("Query", &[b"query"]);
    let rows = |found_s_idx: u32| {
        // The subjects' own letters differ from the query's: in the first letter, in the last.
        let mut subjects = records("Subject", &[b"one", b"two"]);
        subjects[0].sequence[0] = b'T';
        subjects[1].sequence[LETTERS.len() - 1] = b'T';
        for (s_idx, subject) in (0u32..).zip(&mut subjects) {
            let id: &[u8] = if s_idx == found_s_idx {
                b"pdb|1ABC|A"
            } else {
                b"pdb|1ABC|"
            };
            let ids = crate::seqid::parse::parse_ids(id, 0, &mut |_| {}).unwrap();
            subject.source = Some(Box::new(RecordSource {
                believed: Some(std::sync::Arc::new(BelievedIds::new(
                    ids.into_iter().flatten().collect(),
                    crate::report::archive::bioseq::SeqLocStrand::Unknown,
                ))),
                ..Default::default()
            }));
        }
        let mut seen = FoundShown::default();
        let query = QueryRecordRef {
            believed: None,
            local_id: "Query_1",
            title: b"query",
            length: LETTERS.len(),
            letters: LETTERS,
            source: None,
        };
        assert!(seen.note_generated((0, found_s_idx), Some(query), false));
        let found = FoundHits {
            query_bioseqs: seen.numbered_from(0),
            protein: false,
        };
        let hit_lists = [Some(BlastnHitList {
            hsplist_count: 2,
            hsplist_max: 2,
            worst_evalue: 1e-9,
            low_score: 24,
            heapified: false,
            hsplist_array: vec![whole_list(0), whole_list(1)],
            hsplist_current: 2,
        })];
        let mut out = Vec::new();
        call_with_hits(
            &mut BlastXmlWriter::new(0),
            &queries,
            (&subjects, found, &hit_lists),
            (true, false),
            &mut out,
            false,
        )
        .unwrap();
        let text = String::from_utf8(out).unwrap();
        assert_eq!(text.matches("<Hit>").count(), 1, "{text}");
        text.split("<Hsp_hseq>")
            .skip(1)
            .map(|rest| rest.split('<').next().unwrap().as_bytes().to_vec())
            .collect::<Vec<_>>()
    };
    let one = [b"T", &LETTERS[1..]].concat();
    let two = [&LETTERS[..LETTERS.len() - 1], b"T"].concat();
    assert_eq!(rows(0), [LETTERS, &two[..]]);
    assert_eq!(rows(1), [&one[..], LETTERS]);
}

/// A query, a sequence that lacks one of its letters, on both strands, and the query row that NCBI
/// BLAST+ 2.17.0 writes for either (outfmt 15 and 16, `-task blastn`).
struct MaskedRow {
    options: &'static [&'static str],
    query: &'static str,
    plus: &'static str,
    minus: &'static str,
    ncbi: &'static str,
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:200-210
// The query row of a hit on the minus strand is masked over the reversed Dense-seg, as on the plus
// strand: a mask that starts at the letter opposite the subject's one-letter gap, a segment of its
// own, leaves that letter unmasked. With `-lcase_masking`, and with default options, whose DUST
// masks two regions one letter apart there.
#[test]
fn a_minus_strand_hit_masks_the_query_row_by_the_segments_of_its_columns() {
    use crate::api::{read_fasta, run, validate, Inputs, Program, Role};
    let cases = [
        MaskedRow {
            options: &["-dust", "no", "-lcase_masking"],
            query: "gggcatgggtgggggtgctggcccgtgatctggacctcctAcgtacagctcaTTGTACCG\
                    AGTGTAGAGAGGGGCTTGTCCTTCCAGATAGCGTTTCTGTTTCGGTGTAGGTGCTAATCG",
            plus: "GGGCATGGGTGGGGGTGCTGGCCCGTGATCTGGACCTCCTAGTACAGCTCATTGTACCGA\
                   GTGTAGAGAGGGGCTTGTCCTTCCAGATAGCGTTTCTGTTTCGGTGTAGGTGCTAATCG",
            minus: "CGATTAGCACCTACACCGAAACAGAAACGCTATCTGGAAGGACAAGCCCCTCTCTACACT\
                    CGGTACAATGAGCTGTACTAGGAGGTCCAGATCACGGGCCAGCACCCCCACCCATGCCC",
            ncbi: "gggcatgggtgggggtgctggcccgtgatctggacctcctACgtacagctcaTTGTACCG\
                   AGTGTAGAGAGGGGCTTGTCCTTCCAGATAGCGTTTCTGTTTCGGTGTAGGTGCTAATCG",
        },
        MaskedRow {
            options: &[],
            query: "AAATTTTGGTGAGCAAAAGGTTGAACGGTCGGTCGGTCGGTCGGTCGGGCTCCCAGAGAG\
                    AGAGAGAGAGAGAGAGACTTTTTTTTTTTTTTTTTTTTTTTGCATAGACTATCTAATTTG\
                    AGAAGGGCAGATGATTAAGG",
            plus: "AAATTTTGGTGAGCAAAAGGTTGAACGGTCGGTCGGTCGGTCGGTCGGGCTCCCAGAGAG\
                   AGAGAGAGAGAGAGAGACTTTTTTTTTTTTTTTTTTTTTTGCATAGACTATCTAATTTGA\
                   GAAGGGCAGATGATTAAGG",
            minus: "CCTTAATCATCTGCCCTTCTCAAATTAGATAGTCTATGCAAAAAAAAAAAAAAAAAAAAA\
                    AGTCTCTCTCTCTCTCTCTCTCTCTGGGAGCCCGACCGACCGACCGACCGACCGTTCAAC\
                    CTTTTGCTCACCAAAATTT",
            ncbi: "AAATTTTGGTGAGCAAAAGGTTGAAcggtcggtcggtcggtcggtcggGCTCCCagagag\
                   agagagagagagagagaCTttttttttttttttttttttttGCATAGACTATCTAATTTG\
                   AGAAGGGCAGATGATTAAGG",
        },
    ];
    let record = |role, letters: &str| {
        let fasta = format!(">id\n{letters}\n");
        read_fasta(Program::Blastn, role, fasta.as_bytes()).unwrap()
    };
    for case in &cases {
        let options = [&["-task", "blastn"][..], case.options].concat();
        let search = validate(Program::Blastn, &options).unwrap();
        let query = record(Role::Query, case.query);
        for (strand, letters) in [("plus", case.plus), ("minus", case.minus)] {
            let subject = record(Role::Subject, letters);
            for (format, before) in [("15", "\"qseq\": \""), ("16", "<qseq>")] {
                let mut report = Vec::new();
                run(
                    &search,
                    Inputs::new(&query, &subject),
                    &mut [(format, &mut report)],
                    &mut Vec::new(),
                )
                .unwrap();
                let report = String::from_utf8(report).unwrap();
                let row = report.split(before).nth(1).unwrap_or(&report);
                let row = row.split(['"', '<']).next();
                assert_eq!(
                    row,
                    Some(case.ncbi),
                    "{options:?}, {strand}, outfmt {format}"
                );
            }
        }
    }
}
