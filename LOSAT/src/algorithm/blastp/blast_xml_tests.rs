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
        KeptHsps::Aligned { lists, rows }
            if lists.len() == 1 && lists[0].hsps.len() == 2 && rows.len() == 2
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
        made_first: false,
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

// Line WQA, D63-presort-join (NCBI's rows `db.d63pj.psiblast2.*.msa.*`): the `Hit` of
// `pdb|1ABC|` shows the HSPs of `pdb|1ABC|A`, a record of its own whose lookup throws. NCBI's
// `try` of each HSP gets its own Seq-align's Bioseq: the first record's HSP is written whole and
// the joined one's as the `catch` writes it, in the call's own report and, the same bytes, in the
// one that a later call makes of the kept `Hit` (`KeptList::caught`). XML2 and JSON alike.
#[test]
fn a_kept_hit_keeps_each_joined_record_s_own_caught_state() {
    use super::super::held_report::tests::{held_writer, hsp, row, run};
    use crate::report::blast_xml::matrix::FormattingMatrix;
    use crate::report::blast_xml::{ResultSet, XmlTitles};
    use crate::report::blast_xml2::Xml2Kind;
    use crate::report::db_subject::{
        AfterThrow, FoundInstead, HeldKey, HitLoads, LoadsBefore, ParsedSubject, RunThrow,
    };
    use std::sync::Arc;
    let subject = |chain: Option<&str>| {
        let id = crate::seqid::ParsedSeqId::Pdb(crate::seqid::model::PdbSeqId {
            mol: b"1ABC".to_vec(),
            chain: chain.map(|chain| i32::from(chain.as_bytes()[0])),
            chain_id: chain.map(|chain| chain.as_bytes().to_vec()),
            ..Default::default()
        });
        ParsedSubject::new(crate::seqid::DeflineSet {
            deflines: vec![crate::seqid::BlastDefline {
                title: Some(b"t".to_vec()),
                ids: vec![id],
                ..Default::default()
            }],
            utf8: false,
        })
        .unwrap()
    };
    let throws = FoundInstead::ThrowsOnId(crate::ncbi_exception::NcbiException::new(
        crate::seqdb::isam::OBJECT_ID_GET_ID,
        "Invalid choice selection",
    ));
    let parsed = vec![
        Some(Arc::new(subject(None))),
        Some(Arc::new(subject(Some("A")).found_instead(Some(throws)))),
    ];
    let loads = HitLoads::of(
        LoadsBefore::none(),
        Some(RunThrow::every_row(AfterThrow::EndsReport)),
        [(true, vec![Some(0), Some(1)])],
        |rank: usize| parsed[rank].as_deref(),
        |_, _| 0,
    );
    let titles: Vec<Arc<[u8]>> = vec![Arc::from(&b"t"[..]), Arc::from(&b"t"[..])];
    let subjects = XmlSubjects::Database {
        ordinals: &[7, 8],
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
    let list = |s_idx: u32| BlastpHspList {
        oid: 7 + s_idx,
        query_index: 0,
        hsps: vec![BlastpHsp { s_idx, ..hsp(0) }],
        best_evalue: 1e-5,
    };
    let lists = [list(0), list(1)];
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
            message: None,
            result: ResultSet::Searched,
            masks: &[],
            joins_held: false,
            found: false,
        },
        hits: vec![MadeHit::Call {
            q_idx: 0,
            s_idx: 0,
            lists: &lists,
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
    let KeptHsps::Aligned {
        lists: kept_lists, ..
    } = &kept.hits[0].hsps
    else {
        panic!("the query stays in the scope");
    };
    let states: Vec<_> = kept_lists.iter().map(|list| list.caught).collect();
    assert_eq!(states, [None, Some(true)]);
    let made = HeldMade {
        at: 1,
        hits: vec![HeldKey::Key(0)],
        answers: vec![HitLoad::Loaded],
        thrown: None,
        exception: None,
        made_first: false,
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
        let text = String::from_utf8_lossy(&own);
        assert!(text.contains("MKVLSAGIVG") && !text.contains("MKVLTAGIVG"));
        assert_eq!(bytes(&MadeSearch::kept(&kept)), own);
    }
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
            source: None,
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
        made_first: false,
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

// Line PS, PS15b-7 (deltablast -show_domain_hits -num_iterations 0 with batches of several
// queries, NCBI BLAST+ 2.17.0 rows `db.dl15b6.hm.it0.b2.15` and `.16`): a later batch formats its
// domain sections before its round 1's prefetch; the first section makes the report of the `-db`
// `Hit`s held before it, which the first query's `-db` walk makes first, as it enters the batch
// (`HeldMade::made_first`), and which that section's writer reads as its `-db` walk's (`made_at`,
// `BlastpXml::db_walk`). The first query's round 1 follows the last section: its writer makes the
// report held before it, the last section's `Search` of the domain database, with no answer of
// its walk there (`own_made_at`), and its own report later with its walk's answers. Reading the
// made-first answers as its own fails the report's count of `-db` `Hit`s after output.
#[test]
fn a_db_call_s_writer_reads_no_report_that_its_walk_made_first_for_a_section() {
    use super::super::held_report::tests::{held_writer, run, search};
    use crate::report::blast_xml::matrix::FormattingMatrix;
    use crate::report::blast_xml2::Xml2Kind;
    use crate::report::db_subject::HeldKey;
    let made_of = |at: usize, hits: Vec<HeldKey>, made_first: bool| HeldMade {
        at,
        answers: vec![HitLoad::Loaded; hits.len()],
        hits,
        thrown: None,
        exception: None,
        made_first,
    };
    // The section's report of two `-db` `Hit`s held before it, made first; the call's own at its
    // epilog (after its one result).
    let made = [
        made_of(0, vec![HeldKey::Carried(0), HeldKey::Carried(1)], true),
        made_of(1, vec![HeldKey::Key(0)], false),
    ];
    assert_eq!(made_at(&made, 0), Some(&made[0]));
    assert_eq!(own_made_at(&made, 0), None);
    assert_eq!(own_made_at(&made, 1), Some(&made[1]));
    assert_eq!(own_made_at(&made, 2), None);
    // A report made at an arrival (one result, after the batch's prefetch: deltablast with one
    // round, or psiblast) is the call's own.
    let arrival = [made_of(0, vec![HeldKey::Carried(0)], false)];
    assert_eq!(own_made_at(&arrival, 0), Some(&arrival[0]));
    // The bytes of the last section's report where the call's arrival makes it.
    let none = made_of(0, Vec::new(), false);
    let domain = HeldSearch {
        of: HeldOf::Domain,
        ..search(false)
    };
    let matrix = FormattingMatrix::new("BLOSUM62").unwrap();
    let run = run(&matrix);
    for kind in [Xml2Kind::Single16, Xml2Kind::Single15] {
        let write = |own: &HeldMade| -> Result<Vec<u8>> {
            let mut document = held_writer(kind);
            let mut out = Vec::new();
            write_held_report(
                (&mut document, &run),
                (&KeptRecords::default(), std::slice::from_ref(&domain)),
                &[(HeldOf::Db, own)],
                (None, None),
                &mut out,
                |_, _, _| Ok(()),
            )?;
            Ok(out)
        };
        let written = write(own_made_at(&made, 0).unwrap_or(&none)).unwrap();
        assert!(!written.is_empty());
        let read_first = write(made_at(&made, 0).unwrap()).unwrap_err();
        assert!(format!("{read_first:#}").contains("keeps 0 Hits where NCBI makes 2"));
    }
}
