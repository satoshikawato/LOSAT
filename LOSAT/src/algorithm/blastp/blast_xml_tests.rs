//! Unit tests of BLASTP's BLAST XML adapter: PHI-BLAST's results (`XmlResult`).

use super::*;

// Line PS, PS15b-4: the results of one query's pattern occurrences join the held report of the
// first (a `-subject` search writes them as one report, NCBI BLAST+ 2.17.0 `PS/ps15b4/ncbi_phi`
// `h1.tk2.sub.16`: two reports of three `Search`es); another query's starts its own. Without the
// run's scopes no result shows another's label.
#[test]
fn a_phi_result_joins_the_held_report_of_its_query() {
    let results = [
        XmlResult {
            query: 0,
            warned: 1,
            searched: 0,
        },
        XmlResult {
            query: 0,
            warned: 1,
            searched: 0,
        },
        XmlResult {
            query: 1,
            warned: 2,
            searched: 1,
        },
    ];
    let shows: Vec<_> = (0..results.len())
        .map(|index| result_show(None, &results, index))
        .collect();
    assert_eq!(
        shows.iter().map(|show| show.joins_held).collect::<Vec<_>>(),
        [false, true, false]
    );
    assert!(shows.iter().all(|show| show.label.is_none()));
}

// Line PS, PS15b-7 S3b1: a call's `Search` of a held database report kept for a later call
// (`MadeRecords::keep`: the names, length, HSPs and rows that the call writes for each `Hit`)
// writes, where that call makes the report, the bytes of the report that the call makes itself
// from its hit list; a kept `Search` is not kept again. Where the run's query is dropped when the
// report is made, a kept `Hit` keeps of each HSP only what NCBI's `catch` writes
// (`KeptHsps::Caught`). XML2 and JSON alike.
#[test]
fn a_search_kept_for_a_later_call_writes_the_bytes_of_the_call_s_own_report() {
    use super::super::held_report::tests::{held_writer, hsp, params_of, row, run};
    use crate::report::blast_xml::matrix::FormattingMatrix;
    use crate::report::blast_xml::{ResultSet, XmlTitles};
    use crate::report::blast_xml2::Xml2Kind;
    use crate::report::db_subject::{HeldKey, HitLoads, ParsedSubject};
    use std::sync::Arc;
    let set = crate::seqid::DeflineSet {
        deflines: vec![crate::seqid::BlastDefline {
            title: Some(b"t".to_vec()),
            ids: vec![crate::seqid::ParsedSeqId::Genbank(
                crate::seqid::model::TextseqId {
                    accession: Some(b"AAA00002".to_vec()),
                    version: Some(1),
                    ..Default::default()
                },
            )],
            ..Default::default()
        }],
        utf8: false,
    };
    let parsed = vec![Some(Arc::new(ParsedSubject::new(set).unwrap()))];
    let loads = HitLoads::of(
        crate::report::db_subject::LoadsBefore::none(),
        Some(crate::report::db_subject::RunThrow::every_row(
            crate::report::db_subject::AfterThrow::EndsReport,
        )),
        [(true, vec![Some(0)])],
        |rank: usize| parsed[rank].as_deref(),
        |_, _| 0,
    );
    let titles: Vec<Arc<[u8]>> = vec![Arc::from(&b"t"[..])];
    let subjects = XmlSubjects::Database {
        ordinals: &[7],
        oids: crate::seqdb::OidMap::unrestricted(),
        titles: XmlTitles::Shared(&titles),
        taxids: &[],
        taxonomy: &[],
        length: &|_| 120,
        parsed: &parsed,
        parsed_taxonomy: &[],
        loads: &loads,
        found: Default::default(),
    };
    let mut names = SubjectNameCache::new(&subjects);
    names.get(0, "BLASTP").unwrap();
    let list = BlastpHspList {
        oid: 7,
        query_index: 0,
        hsps: vec![hsp(0), hsp(0)],
        best_evalue: 1e-5,
    };
    let rows = [row(&hsp(0), "MKVLSAGIVG"), row(&hsp(0), "MKVLTAGIVG")];
    let records = MadeRecords {
        subjects: &subjects,
        names: &names,
        records: KeptRecords::default(),
        query_dropped: false,
    };
    let call = MadeSearch {
        query: XmlQuery {
            id: b"Query_1",
            title: b"q",
            len: 12,
            stats: XmlStats::NONE,
            message: Some(b"m"),
            result: ResultSet::Searched,
            masks: &[],
            joins_held: false,
            found: false,
        },
        hits: vec![MadeHit::Call {
            q_idx: 0,
            s_idx: 0,
            lists: std::slice::from_ref(&list),
            rows: &rows,
            dropped: None,
        }],
        of: HeldOf::Db,
        kept: None,
    };
    let matrix = FormattingMatrix::new("BLOSUM62").unwrap();
    let run = run(&matrix);
    let held_run = Arc::new(HeldRun::of(&run, None, (None, None)));
    let kept = records.keep(&call, &held_run, |_, _| Ok(None)).unwrap();
    // The kept `Hit` holds only the names that the held report's writer reads: its `HitDescr`
    // list, not outfmt 5's title (`HitNames::xml2_kept`); the bytes below are the call's own.
    let kept_names = kept.hits[0].names.names().unwrap();
    assert!(kept_names.title.is_empty() && kept_names.descriptions.len() == 1);
    assert!(matches!(
        &kept.hits[0].hsps,
        KeptHsps::Aligned { hsps, rows } if hsps.len() == 2 && rows.len() == 2
    ));
    let mut dropped = params_of(2, None);
    dropped.query_dropped = true;
    let dropped_run = Arc::new(HeldRun::of(&run, Some(dropped), (None, None)));
    let caught = records.keep(&call, &dropped_run, |_, _| Ok(None)).unwrap();
    assert!(matches!(&caught.hits[0].hsps, KeptHsps::Caught(hsps) if hsps.len() == 2));
    let made = HeldMade {
        at: 1,
        hits: vec![HeldKey::Key(0)],
        answers: vec![HitLoad::Loaded],
        thrown: None,
        exception: None,
    };
    for kind in [Xml2Kind::Single16, Xml2Kind::Single15] {
        let bytes = |search: &MadeSearch<'_>| {
            let mut document = held_writer(kind);
            let mut out = Vec::new();
            write_held_report(
                (&mut document, &run),
                (&records, std::slice::from_ref(search)),
                &[(HeldOf::Db, &made)],
                (None, None),
                &mut out,
                |_, _, _| Ok(()),
            )
            .unwrap();
            document.hold_hits(Vec::new());
            document.arrive(None);
            document.finish(&mut out).unwrap();
            out
        };
        let own = bytes(&call);
        assert!(String::from_utf8_lossy(&own).contains("MKVLTAGIVG"));
        assert_eq!(bytes(&MadeSearch::kept(&kept)), own);
    }
    assert!(records
        .keep(&MadeSearch::kept(&kept), &held_run, |_, _| Ok(None))
        .is_err());
}

// Line PS, PS15b-7 (NCBI BLAST+ 2.17.0 rows `db.ps15b4.r.msaq.it1.15`,
// `db.x72c.dl.dom_it0.own.f15`, `db.x72c.dl.r41_q1j.f15`): a call's own `Hit` of a held report
// that keeps its query, whose Seq-align id the scope of the call's query finds as a query (line RG
// item X7-2c), shows that query's record and length where NCBI makes the report, as the call's
// report that is not held does (`SubjectNameCache::held`, made before the first byte by
// `make_found`), also where a later call makes it (`MadeRecords::keep`); where the document drops
// the queries, the database sequence's names and length.
#[test]
fn a_held_report_s_hit_found_as_the_call_s_query_shows_that_query() {
    use super::super::held_report::tests::{held_writer, hsp, row, run};
    use crate::report::blast_xml::matrix::FormattingMatrix;
    use crate::report::blast_xml::subjects::FoundHits;
    use crate::report::blast_xml::{ResultSet, XmlTitles};
    use crate::report::blast_xml2::Xml2Kind;
    use crate::report::db_subject::{HeldKey, HitLoads, ParsedSubject};
    use crate::report::query_bioseq::{FoundShown, QueryRecordRef};
    use std::sync::Arc;
    let set = crate::seqid::DeflineSet {
        deflines: vec![crate::seqid::BlastDefline {
            title: Some(b"db title".to_vec()),
            ids: vec![crate::seqid::ParsedSeqId::Local(
                crate::seqid::model::ObjectId::Str(b"other".to_vec()),
            )],
            ..Default::default()
        }],
        utf8: false,
    };
    let parsed = vec![Some(Arc::new(ParsedSubject::new(set).unwrap()))];
    let loads = HitLoads::of(
        crate::report::db_subject::LoadsBefore::none(),
        None,
        [(true, vec![Some(0)])],
        |rank: usize| parsed[rank].as_deref(),
        |_, _| 0,
    );
    let mut seen = FoundShown::default();
    seen.note_generated(
        (0, 7),
        Some(QueryRecordRef {
            believed: None,
            local_id: "Query_1",
            title: b"qA title",
            length: 184,
            letters: b"HMF",
        }),
        true,
    );
    let titles: Vec<Arc<[u8]>> = vec![Arc::from(&b"db title"[..])];
    let subjects = XmlSubjects::Database {
        ordinals: &[7],
        oids: crate::seqdb::OidMap::unrestricted(),
        titles: XmlTitles::Shared(&titles),
        taxids: &[],
        taxonomy: &[],
        length: &|_| 120,
        parsed: &parsed,
        parsed_taxonomy: &[],
        loads: &loads,
        found: FoundHits {
            query_bioseqs: seen.numbered_from(0),
            protein: true,
        },
    };
    // The names that the call makes before the first byte (`write_documents`).
    let mut names = SubjectNameCache::new(&subjects);
    names.get(0, "BLASTP").unwrap();
    names.make_found(0, 0, "BLASTP").unwrap();
    let list = BlastpHspList {
        oid: 7,
        query_index: 0,
        hsps: vec![hsp(0)],
        best_evalue: 1e-5,
    };
    let rows = [row(&hsp(0), "MKVLSAGIVG")];
    let records = |query_dropped| MadeRecords {
        subjects: &subjects,
        names: &names,
        records: KeptRecords::default(),
        query_dropped,
    };
    let call = MadeSearch {
        query: XmlQuery {
            id: b"Query_2",
            title: b"q",
            len: 12,
            stats: XmlStats::NONE,
            message: None,
            result: ResultSet::Searched,
            masks: &[],
            joins_held: false,
            found: false,
        },
        hits: vec![MadeHit::Call {
            q_idx: 0,
            s_idx: 0,
            lists: std::slice::from_ref(&list),
            rows: &rows,
            dropped: None,
        }],
        of: HeldOf::Db,
        kept: None,
    };
    let kept_query = records(false);
    let hit = kept_query.hit(&call.hits[0], HeldRecord::Own).unwrap();
    assert_eq!((hit.title, hit.len), (&b"qA title"[..], 184));
    assert_eq!(
        &kept_query.names(&call.hits[0]).unwrap().title[..],
        b"qA title"
    );
    let dropped_query = records(true);
    let hit = dropped_query.hit(&call.hits[0], HeldRecord::Own).unwrap();
    assert_eq!((hit.title, hit.len), (&b"db title"[..], 120));
    // The bytes where the call makes the report, and where a later call makes the kept `Search`.
    let matrix = FormattingMatrix::new("BLOSUM62").unwrap();
    let run = run(&matrix);
    let held_run = Arc::new(HeldRun::of(&run, None, (None, None)));
    let kept = kept_query.keep(&call, &held_run, |_, _| Ok(None)).unwrap();
    assert_eq!(kept.hits[0].len, 184);
    let made = HeldMade {
        at: 1,
        hits: vec![HeldKey::Key(0)],
        answers: vec![HitLoad::Loaded],
        thrown: None,
        exception: None,
    };
    let bytes = |search: &MadeSearch<'_>| {
        let mut document = held_writer(Xml2Kind::Single15);
        let mut out = Vec::new();
        write_held_report(
            (&mut document, &run),
            (&kept_query, std::slice::from_ref(search)),
            &[(HeldOf::Db, &made)],
            (None, None),
            &mut out,
            |_, _, _| Ok(()),
        )
        .unwrap();
        document.hold_hits(Vec::new());
        document.arrive(None);
        document.finish(&mut out).unwrap();
        String::from_utf8(out).unwrap()
    };
    let own = bytes(&call);
    assert!(own.contains("\"title\": \"qA title\"") && own.contains("\"len\": 184"));
    assert!(!own.contains("db title"));
    assert_eq!(bytes(&MadeSearch::kept(&kept)), own);
}
