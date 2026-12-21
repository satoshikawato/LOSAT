use super::*;
use crate::blastinput::app::Program;
use crate::blastinput::fasta_reader::FastaRecord;
use crate::report::archive::options::OptionInputs;
use crate::report::archive::OptionsHandle;
use std::sync::{Arc, Mutex};

const PROTEIN: RequestPolicy = RequestPolicy {
    query_protein: true,
    subject_protein: true,
    lcase: None,
};

#[derive(Clone, Default)]
struct Sink(Arc<Mutex<Vec<u8>>>);

impl crate::report::archive::strategy::StrategySink for Sink {
    fn write_request(
        &mut self,
        bytes: &[u8],
        _pieces: &[crate::report::serial::encoder::BufferPiece],
        posts: &[(u64, Vec<u8>)],
        diagnostics: &mut dyn std::io::Write,
        archive: Option<&crate::report::archive::ArchiveHandle>,
    ) -> std::io::Result<()> {
        let _ = crate::report::ostream::emit_strategy_posts(posts, None, diagnostics, archive)?;
        self.0.lock().unwrap().extend_from_slice(bytes);
        Ok(())
    }

    fn write_partial(
        &mut self,
        bytes: &[u8],
        _pieces: &[crate::report::serial::encoder::BufferPiece],
        posts: &[(u64, Vec<u8>)],
        _end: crate::report::ostream::DocumentEnd,
        diagnostics: &mut dyn std::io::Write,
        archive: Option<&crate::report::archive::ArchiveHandle>,
    ) -> std::io::Result<()> {
        let _ = crate::report::ostream::emit_strategy_posts(posts, None, diagnostics, archive)?;
        self.0.lock().unwrap().extend_from_slice(bytes);
        Ok(())
    }
}

fn export() -> (StrategyExport, Sink) {
    let sink = Sink::default();
    let export = StrategyExport::new(
        Box::new(sink.clone()),
        &OptionInputs::new(Program::Blastp, "blastp"),
        None,
        OptionsHandle::default(),
    );
    (export, sink)
}

/// A title that ASN.1 text does not write as it is: the request holds `#` and the byte is
/// posted (NCBI 2.17.0, probe RG K/k4b/probe case blastp_strat: `Error: (803.7) [blastp]
/// Blast4-request.body.queue-search.queries.bioseq-set.seq-set.E.seq.descr.E.title`), one
/// error post that the run's archive saves as a message; a subject's title the same; a
/// request after the run's stop is not made and posts nothing.
#[test]
fn a_title_with_a_replaced_byte_is_written_with_a_post() {
    let good = [FastaRecord::new("Query_1", b"q", b"MKV")];
    let bad = [FastaRecord::new("Query_2", b"b\x7fta", b"MKV")];
    let requests = RunRequests::new::<FastaRecord>(PROTEIN, None);
    let (strategy, sink) = export();
    requests.write(&strategy, 0, &good, None).unwrap();
    strategy.note_searched(0..1, None).unwrap();
    // A request without a replaced byte: its mark alone, which shows nothing.
    let marks = strategy.take_posts(usize::MAX);
    assert_eq!(marks.len(), 1);
    assert!(!marks[0].1.has_text());
    let mut nothing = Vec::new();
    marks[0].1.write(&mut nothing, None).unwrap();
    assert!(nothing.is_empty());
    let handle = crate::report::archive::ArchiveHandle::new(
        crate::report::archive::ArchiveEncoding::Text,
        crate::report::archive::ArchiveRequest {
            program: "blastp",
            application: "blastp",
            service: "plain",
            algorithm: Vec::new(),
            database: None,
            subjects: None,
            step_number: None,
        },
        OptionsHandle::default(),
    );
    requests.write(&strategy, 1, &bad, None).unwrap();
    strategy.note_searched(1..2, None).unwrap();
    // The posts wait for the batch's start, by its first query.
    assert!(strategy.take_posts(1).is_empty());
    let taken = strategy.take_posts(2);
    assert_eq!(taken.len(), 1);
    assert_eq!(taken[0].0, 1);
    let mut diagnostics = Vec::new();
    taken[0].1.write(&mut diagnostics, Some(&handle)).unwrap();
    let text = String::from_utf8(sink.0.lock().unwrap().clone()).unwrap();
    assert!(text.contains("title \"b#ta\""), "{text}");
    let post = "Error: (803.7) [blastp] Blast4-request.body.queue-search.queries.bioseq-set.seq-set.E.seq.descr.E.title\nBad char [0x7F] in string at line 21\nb\x7fta\n";
    assert_eq!(String::from_utf8(diagnostics.clone()).unwrap(), post);
    assert_eq!(
        handle.take_messages(),
        vec![(
            crate::report::diag_log::ERROR,
            b"Error: (803.7) [blastp] Blast4-request.body.queue-search.queries.bioseq-set.seq-set.E.seq.descr.E.title Bad char [0x7F] in string at line 21 b ta".to_vec()
        )]
    );
    // After a stop no request is made.
    strategy.stop_after(2);
    let written = sink.0.lock().unwrap().len();
    requests.write(&strategy, 2, &bad, None).unwrap();
    assert_eq!(sink.0.lock().unwrap().len(), written);
    assert!(strategy.take_all_posts().is_empty());
    // A subject's title: posted with each request that holds it.
    let subjects = [FastaRecord::new("Subject_1", b"s\x7f", b"MKV")];
    let requests = RunRequests::new(PROTEIN, Some(&subjects[..]));
    let (strategy, sink) = export();
    requests.write(&strategy, 0, &good, None).unwrap();
    let mut diagnostics = Vec::new();
    strategy
        .take_all_posts()
        .write(&mut diagnostics, None)
        .unwrap();
    let text = String::from_utf8(sink.0.lock().unwrap().clone()).unwrap();
    assert!(text.contains("title \"s#\""), "{text}");
    let posted = String::from_utf8(diagnostics).unwrap();
    assert!(
        posted.starts_with(
            "Error: (803.7) [blastp] Blast4-request.body.queue-search.subject.sequences.E.descr.E.title\n"
        ),
        "{posted}"
    );
}

#[test]
fn the_lower_case_runs_take_the_frames_of_the_program() {
    let records = [
        FastaRecord::new("Query_1", b"a", b"acGTtt"),
        FastaRecord::new("Query_2", b"b", b"ACGT"),
    ];
    let frames = |lcase: LcaseFrames| -> Vec<(Frame, Vec<(i32, i32)>)> {
        lcase
            .masks(&records)
            .into_iter()
            .map(|mask| {
                assert_eq!(mask.id, "Query_1");
                (mask.frame, mask.intervals)
            })
            .collect()
    };
    assert_eq!(
        frames(LcaseFrames::NotSet),
        [(Frame::NotSet, vec![(0, 1), (4, 5)])]
    );
    assert_eq!(
        frames(LcaseFrames::PlusTwice),
        [(Frame::Plus1, vec![(0, 1), (0, 1), (4, 5), (4, 5)])]
    );
    assert_eq!(
        frames(LcaseFrames::PlusAndMinus),
        [
            (Frame::Plus1, vec![(0, 1)]),
            (Frame::Minus1, vec![(0, 1)]),
            (Frame::Plus1, vec![(4, 5)]),
            (Frame::Minus1, vec![(4, 5)]),
        ]
    );
}

/// A PSSM query's request holds the PSSM in place of the batch's queries, without a range or
/// `LCaseMask` parameters (`x_Process_Pssm`), whatever the policy and the records.
#[test]
fn a_pssm_query_replaces_the_queries_without_range_or_masks() {
    let pssm = crate::blastinput::pssm_text::read_pssm_with_parameters(
        &std::fs::read(concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/tests/fixtures/db_search/db.ps.asn.rnd.6.asn"
        ))
        .unwrap(),
    )
    .unwrap();
    let requests = RunRequests::new::<FastaRecord>(
        RequestPolicy {
            lcase: Some(LcaseFrames::NotSet),
            ..PROTEIN
        },
        None,
    )
    .with_pssm_query(Some(std::sync::Arc::new(pssm.clone())));
    let queries = [FastaRecord::new("Query_1", b"q", b"mkvMKV")];
    let cut = RecordPlacement {
        offset: 4,
        length: 10,
    };
    requests.with_batch(&queries, Some(cut), |request| {
        assert!(matches!(request.queries, RequestQueries::Pssm(held) if *held == pssm));
        assert_eq!(request.required, None);
        assert!(request.lcase_masks.is_empty());
    });
}

#[test]
fn a_cut_first_query_gives_the_required_interval() {
    let requests = RunRequests::new::<FastaRecord>(PROTEIN, None);
    let queries = [FastaRecord::new("Query_1", b"q", b"MKV")];
    let required = |placement| requests.with_batch(&queries, placement, |r| r.required);
    assert_eq!(required(None), None);
    let whole = RecordPlacement {
        offset: 0,
        length: 3,
    };
    assert_eq!(required(Some(whole)), None);
    let cut = RecordPlacement {
        offset: 4,
        length: 10,
    };
    // A range cut the record: its Bioseq holds the whole letters (`RecordSource::uncut`).
    let mut cut_query = FastaRecord::new("Query_1", b"q", b"MKV");
    let mut source = crate::blastinput::fasta_reader::RecordSource {
        cut_from: 4,
        uncut_length: 10,
        ..Default::default()
    };
    source.set_uncut(b"AAAAMKVAAA".to_vec());
    cut_query.source = Some(Box::new(source));
    let cut_queries = [cut_query];
    let cut_required = requests.with_batch(&cut_queries, Some(cut), |r| r.required);
    assert_eq!(cut_required, Some((4, 6)));
}

/// `with_found` keeps the found queries' Bioseqs of the records the scope finds (the query's own
/// molecule, no interval, also for BLASTX's nucleotide query of a `-parse_deflines` id that is not
/// local), by subject index, and a run with no find holds none (no allocation).
#[test]
fn the_found_queries_bioseqs_stand_by_subject_index() {
    let subjects = [
        FastaRecord::new("Subject_1", b"s0", b"MKV"),
        FastaRecord::new("Subject_2", b"s1", b"MKA"),
    ];
    let queries = [
        FastaRecord::new("Query_1", b"q0", b"MKT"),
        FastaRecord::new("Query_2", b"q1", b"MKG"),
    ];
    let none = RunRequests::new(PROTEIN, Some(&subjects[..]));
    none.with_batch(&queries[..1], None, |request| {
        assert!(request.found_subjects.is_empty());
    });
    let found = RunRequests::new(PROTEIN, Some(&subjects[..]))
        .with_found(&[(0, 1)], |item| queries.get(item));
    for batch in [&queries[..1], &queries[..2]] {
        found.with_batch(batch, None, |request| {
            let [(subject, bioseq)] = request.found_subjects else {
                panic!("{} found", request.found_subjects.len());
            };
            assert_eq!(
                (*subject, bioseq.title, bioseq.letters),
                (0, &b"q1"[..], &b"MKG"[..])
            );
            assert!(bioseq.seq_loc.is_none() && bioseq.protein);
            assert_eq!(request.subjects.len(), 2);
        });
    }
    // BLASTX's policy (a nucleotide query, protein subjects) and a `-parse_deflines` query whose
    // id is not local, whose own Bioseq has its searched interval as a Seq-loc: in the record's
    // place the found query's Bioseq is nucleotide (the query's molecule, not the subjects') and
    // has no Seq-loc.
    let blastx = RequestPolicy {
        query_protein: false,
        subject_protein: true,
        lcase: None,
    };
    let mut parsed = FastaRecord::new("Query_1", b"q gb", b"ACGTACGTA");
    parsed.source = Some(Box::new(crate::blastinput::fasta_reader::RecordSource {
        believed: Some(Arc::new(
            crate::blastinput::fasta_reader::believed::BelievedIds::new(
                crate::seqid::parse::parse_ids(b"gb|KCW91004.1|", 0, &mut |_| {})
                    .unwrap()
                    .into_iter()
                    .flatten()
                    .collect(),
                crate::report::archive::bioseq::SeqLocStrand::Unknown,
            ),
        )),
        ..Default::default()
    }));
    assert!(parsed.bioseq(false).seq_loc.is_some());
    let parsed = [parsed];
    RunRequests::new(blastx, Some(&subjects[..]))
        .with_found(&[(1, 0)], |item| parsed.get(item))
        .with_batch(&parsed[..], None, |request| {
            let [(subject, bioseq)] = request.found_subjects else {
                panic!("{} found", request.found_subjects.len());
            };
            assert_eq!((*subject, bioseq.title), (1, &b"q gb"[..]));
            assert!(bioseq.seq_loc.is_none(), "a Seq-loc");
            assert!(!bioseq.protein, "protein");
        });
}

#[test]
fn the_found_records_give_the_input_records_by_number() {
    let records = [
        FastaRecord::new("Query_3", b"q2", b"MKT"),
        FastaRecord::new("Query_4", b"q3", b"MKG"),
    ];
    fn title(record: Option<&FastaRecord>) -> Option<&[u8]> {
        record.map(|record| &record.title[..])
    }
    let from = FoundRecords::From(&records[..], 2);
    assert_eq!(title(from.get(1)), None);
    assert_eq!(title(from.get(2)), Some(&b"q2"[..]));
    assert_eq!(title(from.get(3)), Some(&b"q3"[..]));
    assert_eq!(title(from.get(4)), None);
    assert_eq!(title(FoundRecords::default().get(0)), None);
    let kept = [
        (1, FastaRecord::new("Query_2", b"q1", b"MKA")),
        (5, FastaRecord::new("Query_6", b"q5", b"MKV")),
    ];
    let kept = FoundRecords::Kept(&kept[..]);
    assert_eq!(title(kept.get(1)), Some(&b"q1"[..]));
    assert_eq!(title(kept.get(5)), Some(&b"q5"[..]));
    for item in [0, 2, 4, 6] {
        assert_eq!(title(kept.get(item)), None);
    }
}

/// The subjects of an imported strategy (`ArchiveRequest::subjects`) are written as the file has
/// them, whatever the records that the search reads hold (the `lcl|Subject_N` line of
/// `-parse_deflines`), except where the scope finds a query under the subject's id.
#[test]
fn an_imported_strategys_subjects_are_written_as_read() {
    use crate::report::serial::asn_input::Names;
    use crate::report::serial::asn_types::{read_document, table::named};
    let bioseq = |text: &str| {
        let (value, posts) = read_document(text.as_bytes(), named::BIOSEQ, Names::TEST);
        assert!(posts.is_empty(), "{posts:?}");
        value.unwrap()
    };
    let inst = "inst { repr raw, mol aa, length 3, topology linear, seq-data iupacaa \"MKV\" }";
    let own = vec![
        bioseq(&format!(
            "Bioseq ::= {{ id {{ local str \"Subject_1\" }}, {inst} }}"
        )),
        bioseq(&format!(
            "Bioseq ::= {{ id {{ local str \"Subject_2\" }}, descr {{ title \"own\" }}, {inst} }}"
        )),
    ];
    let mut inputs = OptionInputs::new(Program::Blastp, "blastp");
    inputs.imported_subjects = Some(Arc::new(own));
    let records = [
        FastaRecord::new("Subject_1", b"lcl|Subject_1 record", b"MKV"),
        FastaRecord::new("Subject_2", b"lcl|Subject_2 record", b"MKV"),
    ];
    let queries = [FastaRecord::new("Query_1", b"the query", b"MKT")];
    let subjects_of = |requests: RunRequests<'_>| {
        let sink = Sink::default();
        let options = OptionsHandle::default();
        let export = StrategyExport::new(Box::new(sink.clone()), &inputs, None, options);
        requests.write(&export, 0, &queries, None).unwrap();
        export.write_posts(&mut std::io::sink(), None).unwrap();
        let text = String::from_utf8(sink.0.lock().unwrap().clone()).unwrap();
        let (_, subjects) = text.split_once("subject sequences").expect("subjects");
        subjects.to_string()
    };
    let subjects = subjects_of(RunRequests::new(PROTEIN, Some(&records[..])));
    assert!(!subjects.contains("record"), "{subjects}");
    assert!(!subjects.contains("DefLine"), "{subjects}");
    assert_eq!(subjects.matches("title \"own\"").count(), 1, "{subjects}");
    assert_eq!(subjects.matches("topology linear").count(), 2, "{subjects}");
    assert_eq!(subjects.matches("iupacaa \"MKV\"").count(), 2, "{subjects}");
    let found = RunRequests::new(PROTEIN, Some(&records[..]))
        .with_found(&[(1, 0)], |item| queries.get(item));
    let subjects = subjects_of(found);
    assert!(subjects.contains("title \"the query\""), "{subjects}");
    assert!(!subjects.contains("title \"own\""), "{subjects}");
    assert_eq!(subjects.matches("topology linear").count(), 1, "{subjects}");
}
