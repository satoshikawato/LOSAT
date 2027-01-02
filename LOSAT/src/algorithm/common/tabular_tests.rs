use super::*;
use crate::blastinput::app::{FormatChoice, ReportFormat};
use crate::report::archive::options::RequestKind;
use crate::report::query_bioseq::{FoundShown, QueryRecordRef};
use crate::report::tabular::TabularSpec;

/// A subject's values with the definition lines `all_ids` and the failure `failed`.
fn values<'a>(all_ids: Vec<DeflineIds>, failed: Option<FailedValues<'a>>) -> SubjectValues<'a> {
    SubjectValues {
        id: Cow::Borrowed(b"gb|X1.1|"),
        accession: Cow::Borrowed(b"X1"),
        accession_version: Cow::Borrowed(b"X1.1"),
        gi: 0,
        all_ids,
        titles: None,
        length: 100,
        taxonomy: Cow::Owned(TabularTaxonomy::default()),
        failed,
        index: 0,
    }
}

fn line(lineless: bool) -> DeflineIds {
    DeflineIds {
        id: b"gb|X1.1|".to_vec(),
        gi: 0,
        accession: b"X1".to_vec(),
        lineless,
    }
}

#[test]
fn every_lookup_is_found_without_a_failure_or_a_lineless_line() {
    assert!(values(Vec::new(), None).finds_every_lookup());
    assert!(values(vec![line(false), line(false)], None).finds_every_lookup());
    // A definition line without a Seq-id stops a row at `sallacc`.
    assert!(!values(vec![line(false), line(true)], None).finds_every_lookup());
    // An id that fails (`SetSubjectId` throws).
    let failed = FailedValues {
        align_id: [Cow::Borrowed(b"Subject_1"), Cow::Borrowed(b"Subject_1")],
        subject_id: true,
        all_ids: false,
        thrown: None,
        empty_handle: false,
    };
    assert!(!values(vec![line(false)], Some(failed)).finds_every_lookup());
}

fn spec(fields: &str) -> TabularSpec {
    TabularSpec::of_app(
        ReportFormat::Tabular,
        &FormatChoice {
            number: 6,
            spec: fields.as_bytes().to_vec(),
            delimiter: Vec::new(),
        },
        RequestKind::Blastn,
    )
    .expect("valid custom spec")
}

// Line RG-XT item X7-6 (step 2): the rows of a `-subject` record whose Seq-align id NCBI's scope
// finds as a query show that query's Bioseq in that query's report (`seen_at` by the subject index
// as the ordinal, the call's queries numbered by `FoundShown::numbered_from`), as a database
// sequence's do by its ordinal id; another record, another query's report and a run without a find
// (the default) show the record's own.
#[test]
fn a_found_subject_record_shows_the_query_bioseq_and_the_others_their_own() {
    let records = [
        FastaRecord::new("Subject_1", b"s0 one", b"ACGT"),
        FastaRecord::new("Subject_2", b"s1 two", b"ACGTAC"),
    ];
    // Each record is found weakly, as a query of its accession with a version.
    let (s0, s1) = (&b"gb|AAQ00001|"[..], &b"gb|AAQ00002|"[..]);
    let ids: Vec<SubjectId> = vec![Some(Arc::from(s0)), Some(Arc::from(s1))];
    let length = |s_idx: usize| [4, 6][s_idx];
    let spec = spec("sseqid slen");
    let own = TabularSubjects::Records {
        ids: &ids,
        length: &length,
        parsed: &[],
        records: &records,
        seen: Default::default(),
    };
    assert!(own.seen_at(0, 1).is_none());
    let values = own.values_for(0, 1, &spec, "BLASTN").unwrap();
    assert_eq!((&values.id[..], values.length), (s1, 6));

    let parse = |text: &[u8]| -> Vec<crate::seqid::ParsedSeqId> {
        let ids = crate::seqid::parse::parse_ids(text, 0, &mut |_| {}).unwrap();
        ids.into_iter().flatten().collect()
    };
    let queries = [&b"gb|AAQ00002.1|"[..], b"lcl|qb", b"gb|AAQ00001.1|"].map(|text| {
        crate::blastinput::fasta_reader::believed::BelievedIds::new(
            parse(text),
            crate::report::archive::bioseq::SeqLocStrand::Unknown,
        )
    });
    let mut seen = FoundShown::default();
    for (query, ordinal, text) in [(0, 1, s1), (2, 0, s0)] {
        let reported = parse(text).remove(0);
        let keys = crate::seqid::relation::ReportedKeys::of(&reported, None);
        seen.note(
            query,
            ordinal,
            (&keys, &reported),
            0..usize::MAX,
            0..usize::MAX,
            |h| {
                queries.get(h).map(|believed| QueryRecordRef {
                    believed: Some(believed),
                    local_id: "",
                    title: b"query title",
                    length: 148,
                    letters: b"ACGT",
                    source: None,
                })
            },
            false,
        )
        .unwrap();
    }
    let found = TabularSubjects::Records {
        ids: &ids,
        length: &length,
        parsed: &[],
        records: &records,
        seen: seen.numbered_from(0),
    };
    let bioseq = seen.of(0, 1).expect("noted");
    assert!(std::ptr::eq(found.seen_at(0, 1).unwrap(), bioseq));
    let values = found.values_for(0, 1, &spec, "BLASTN").unwrap();
    assert_eq!(&values.id[..], &bioseq.tabular_ids()[0][..]);
    assert_eq!(&values.id[..], b"gb|AAQ00002.1|");
    assert_eq!(values.length, 148);
    // Another record, another query: the record's own.
    assert!(found.seen_at(0, 0).is_none());
    assert!(found.seen_at(1, 1).is_none());
    let values = found.values_for(0, 0, &spec, "BLASTN").unwrap();
    assert_eq!((&values.id[..], values.length), (s0, 4));
    let values = found.values_for(1, 1, &spec, "BLASTN").unwrap();
    assert_eq!((&values.id[..], values.length), (s1, 6));

    // A call whose first query is the run's third: its query 0 is the run's query 2.
    let later = TabularSubjects::Records {
        ids: &ids,
        length: &length,
        parsed: &[],
        records: &records,
        seen: seen.numbered_from(2),
    };
    assert!(std::ptr::eq(
        later.seen_at(0, 0).unwrap(),
        seen.of(2, 0).unwrap()
    ));
    assert!(later.seen_at(0, 1).is_none());
}
