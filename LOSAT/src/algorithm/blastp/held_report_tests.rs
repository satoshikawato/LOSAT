use super::*;
use crate::common::Hit;
use crate::report::blast_xml::matrix::FormattingMatrix;
use crate::report::blast_xml::records::UNNAMED;
use crate::report::blast_xml::subjects::SubjectNames;
use crate::report::blast_xml::REFERENCE_GAPPED_BLAST;
use crate::report::blast_xml2::{Xml2Kind, Xml2Run, Xml2Target, Xml2Writer};
use crate::report::db_subject::{HeldKey, ShownBy, ShownInstead};

/// The run of a psiblast search of a database of the sequences H (0) and S (1).
pub(crate) fn run(matrix: &FormattingMatrix) -> XmlRun<'_> {
    XmlRun {
        program: "psiblast",
        app: "psiblast",
        version: "PSIBLAST 2.17.0+",
        reference: REFERENCE_GAPPED_BLAST,
        db_name: b"vHS",
        matrix: Some("BLOSUM62"),
        expect: 10.0,
        gap_open: 11,
        gap_extend: 1,
        reward_penalty: None,
        filter: b"F",
        pattern: None,
        db_num: 2,
        db_len: 200,
        db_len_overflow: false,
        db_lines: &[],
        positives: Some(matrix),
    }
}

fn writer(kind: Xml2Kind) -> Xml2Writer {
    writer_of(kind, None)
}

/// A writer of the test's run that holds each report until the next query's arrives
/// (`Xml2Document::holds_back`: an iterative search).
pub(crate) fn held_writer(kind: Xml2Kind) -> Xml2Writer {
    writer_of(kind, Some(crate::report::record::ProgramType::PsiBlast))
}

fn writer_of(
    kind: Xml2Kind,
    program_type: Option<crate::report::record::ProgramType>,
) -> Xml2Writer {
    Xml2Writer::new(kind, params_of(2, program_type))
}

/// The writer parameters of the test's run with composition-based statistics `cbs`.
fn params_of(cbs: i32, program_type: Option<crate::report::record::ProgramType>) -> Xml2Run {
    Xml2Run {
        subject_names: None,
        target: Xml2Target::Database,
        gapped: true,
        cbs,
        query_gencode: None,
        db_gencode: None,
        program_type,
        query_dropped: false,
    }
}

/// An HSP of 10 letters at the starts of the query and of subject `s_idx`.
pub(crate) fn hsp(s_idx: u32) -> BlastpHsp {
    BlastpHsp {
        num: 1,
        identity: 90.0,
        length: 10,
        mismatch: 1,
        gapopen: 0,
        q_start: 1,
        q_end: 10,
        s_start: 1,
        s_end: 10,
        gapped_q_start: 0,
        gapped_s_start: 0,
        e_value: 1e-5,
        bit_score: 25.0,
        num_ident: 9,
        query_context: 0,
        query_frame: 0,
        subject_frame: 0,
        query_length: 12,
        q_idx: 0,
        s_idx,
        raw_score: 50,
        gap_info: None,
        num_positives: 9,
        comp_adjustment_method: 2,
        seqalign_ends_from_ops: false,
        engine_uncounted: false,
    }
}

/// The rows of `hsp` with the subject's letters `subject`.
pub(crate) fn row(hsp: &BlastpHsp, subject: &str) -> PairwiseHit {
    let mut row = PairwiseHit::from(Hit {
        identity: hsp.identity,
        length: hsp.length,
        mismatch: hsp.mismatch,
        gapopen: 0,
        q_start: hsp.q_start,
        q_end: hsp.q_end,
        s_start: hsp.s_start,
        s_end: hsp.s_end,
        e_value: hsp.e_value,
        bit_score: hsp.bit_score,
        num_ident: hsp.num_ident,
        query_frame: 0,
        query_length: 12,
        q_idx: 0,
        s_idx: hsp.s_idx,
        raw_score: hsp.raw_score,
        sort_query_offset: 0,
        sort_query_end: 0,
        sort_subject_offset: 0,
        sort_subject_end: 0,
        has_sort_offsets: false,
        gap_info: None,
        num_positives: hsp.num_positives,
    });
    row.query_seq = Some("MKVLAAGIVG".to_string());
    row.subject_seq = Some(subject.to_string());
    row
}

/// The records of the test's run: the query, S's own record and rows, and H's (the holder of
/// S's Seq-align id) with H's letters in S's place.
struct Records {
    own: [PairwiseHit; 1],
    holder: [PairwiseHit; 1],
}

impl Records {
    fn new() -> Self {
        Records {
            own: [row(&hsp(1), "MKVLSAGIVG")],
            holder: [row(&hsp(1), "MKVLTAGIVG")],
        }
    }

    fn own_hit() -> XmlHit<'static> {
        XmlHit {
            id: b"ref|NP_100001.1|",
            title: b"stitle subject S",
            accession: b"NP_100001",
            len: 120,
            taxid: 0,
            taxonomy: UNNAMED,
            descriptions: &[],
            defline_thrown: false,
            unloaded: false,
            lookup_throws: None,
        }
    }

    fn holder_hit() -> XmlHit<'static> {
        XmlHit {
            id: b"gi|5301|ref|NP_100001.1|",
            title: b"htitle holder H",
            len: 110,
            ..Self::own_hit()
        }
    }
}

impl HeldRecords for Records {
    type Search = HeldSearch;
    type Hit = HeldSearchHit;

    fn search<'s>(&'s self, search: &'s HeldSearch) -> (XmlQuery<'s>, &'s [HeldSearchHit]) {
        (search.xml_query(), &search.hits)
    }

    fn record(
        &self,
        hit: &HeldSearchHit,
        answer: Option<HitLoad>,
        _: Option<HeldKey>,
    ) -> Result<HeldRecord> {
        hit.record(answer, |reason| {
            anyhow::anyhow!("database sequence {} {reason}", hit.ordinal)
        })
    }

    fn hit<'s>(
        &'s self,
        _: &'s HeldSearchHit,
        record: HeldRecord,
    ) -> Result<(XmlHit<'s>, &'s [PairwiseHit])> {
        Ok(match record {
            HeldRecord::Own => (Self::own_hit(), &self.own[..]),
            HeldRecord::Holder(holder, 0) if holder == DbSequence::of_unrestricted(0) => {
                (Self::holder_hit(), &self.holder[..])
            }
            HeldRecord::Holder(..) | HeldRecord::Found => {
                bail!("no other holder in the test's database")
            }
        })
    }

    fn hsps(&self, hit: &HeldSearchHit, each: impl FnMut(&BlastpHsp) -> Result<()>) -> Result<()> {
        hit.hsps.iter().try_for_each(each)
    }
}

/// The `Search` of round `joins` (the second where set) with S's `Hit` twice, as two rounds'
/// `Hit`s of one subject are kept.
fn search(joins: bool) -> HeldSearch {
    let matrix = FormattingMatrix::new("BLOSUM62").unwrap();
    let hit = || HeldSearchHit {
        subject: None,
        ordinal: 1,
        record: HeldRecord::Own,
        names: HitNames::Names(Box::new(own_names())),
        len: 120,
        rows: Records::new().own.to_vec(),
        hsps: vec![hsp(1)],
        text: None,
    };
    HeldSearch {
        id: b"Query_1".to_vec(),
        title: b"q2 T letters".to_vec(),
        len: 12,
        stats: XmlStats::NONE,
        message: None,
        masks: Vec::new(),
        result: ResultSet::Searched,
        joins,
        hits: vec![hit(), hit()],
        run: Arc::new(HeldRun::of(&run(&matrix), None, (None, None))),
        of: HeldOf::Db,
    }
}

/// S's own names, as the round that found its `Hit` wrote them (`Records::own_hit`).
fn own_names() -> SubjectNames {
    let hit = Records::own_hit();
    SubjectNames {
        id: hit.id.to_vec(),
        title: hit.title.to_vec(),
        accession: hit.accession.to_vec(),
        taxid: 0,
        taxonomy: UNNAMED.clone(),
        descriptions: Vec::new(),
        volume_taxids: Vec::new(),
        defline_thrown: false,
        unloaded: false,
        lookup_throws: None,
        given_length: None,
    }
}

/// The `Search` of query `query` without rounds (`search`).
fn query_search(query: usize) -> HeldSearch {
    HeldSearch {
        id: format!("Query_{}", query + 1).into_bytes(),
        ..search(false)
    }
}

/// The bytes of a round's document of the two `Hit`s `hits` (each with its rows), as the round
/// writes them (`blast_xml::write_hsp` for each HSP).
fn round_bytes(kind: Xml2Kind, hits: [(XmlHit<'_>, &[PairwiseHit]); 2]) -> Vec<u8> {
    let matrix = FormattingMatrix::new("BLOSUM62").unwrap();
    let run = run(&matrix);
    let mut document = writer(kind);
    let query = XmlQuery {
        id: b"Query_1",
        title: b"q2 T letters",
        len: 12,
        stats: XmlStats::NONE,
        message: None,
        result: ResultSet::of_batch(true),
        masks: &[],
        joins_held: false,
    };
    let mut out = Vec::new();
    document
        .query(&run, &query, &mut out, |sink| {
            for (hit, rows) in &hits {
                sink.hit(hit, |hsps| {
                    write_hsp(hsps, &hsp(1), rows.first(), (None, None))
                })?;
            }
            Ok(())
        })
        .unwrap();
    document.finish(&mut out).unwrap();
    out
}

/// The bytes of the held report `search` made with the answers `answers`.
fn held_bytes(kind: Xml2Kind, search: &HeldSearch, answers: Vec<HitLoad>) -> Result<Vec<u8>> {
    held_bytes_of(kind, &Records::new(), search, answers)
}

/// The bytes of the held report `search` made with the answers `answers`, as `records` reads it.
fn held_bytes_of<R: HeldRecords<Search = HeldSearch>>(
    kind: Xml2Kind,
    records: &R,
    search: &HeldSearch,
    answers: Vec<HitLoad>,
) -> Result<Vec<u8>> {
    held_bytes_thrown(kind, records, search, (answers, None))
}

/// `held_bytes_of` where the load of the `Hit` at `thrown` throws (`HeldMade::thrown`).
fn held_bytes_thrown<R: HeldRecords<Search = HeldSearch>>(
    kind: Xml2Kind,
    records: &R,
    search: &HeldSearch,
    (answers, thrown): (Vec<HitLoad>, Option<usize>),
) -> Result<Vec<u8>> {
    let matrix = FormattingMatrix::new("BLOSUM62").unwrap();
    let run = run(&matrix);
    let mut document = writer(kind);
    let made = HeldMade {
        at: 1,
        hits: (0..search.hits.len()).map(HeldKey::Carried).collect(),
        answers,
        thrown,
        exception: None,
    };
    let mut out = Vec::new();
    write_held_report(
        (&mut document, &run),
        (records, std::slice::from_ref(search)),
        Some((HeldOf::Db, &made)),
        (None, None),
        &mut out,
        |_, _, _| Ok(()),
    )?;
    document.finish(&mut out)?;
    Ok(out)
}

// Line PS, PS15b-7 U7: the held report written where NCBI makes it has the bytes of a round's
// document for equal answers: the subject's own record for its own load (`HitLoad::Loaded`) and
// for its own record placed before its lookup (`HitLoad::Placed`), the holder's record, length and
// letters for a load that gave a holder that LOSAT writes; XML2 and JSON alike.
#[test]
fn a_held_report_made_later_writes_the_bytes_of_a_rounds_report_for_equal_answers() {
    let records = Records::new();
    let holder = HitLoad::Shown(ShownInstead::new(
        Some(DbSequence::of_unrestricted(0)),
        ShownBy::Holder,
        0,
    ));
    for kind in [Xml2Kind::Single16, Xml2Kind::Single15] {
        let own = || (Records::own_hit(), &records.own[..]);
        let held = || (Records::holder_hit(), &records.holder[..]);
        let search = search(false);
        assert_eq!(
            held_bytes(kind, &search, vec![HitLoad::Loaded, HitLoad::Placed]).unwrap(),
            round_bytes(kind, [own(), own()])
        );
        assert_eq!(
            held_bytes(kind, &search, vec![HitLoad::Placed, holder]).unwrap(),
            round_bytes(kind, [own(), held()])
        );
        assert_ne!(
            round_bytes(kind, [own(), own()]),
            round_bytes(kind, [own(), held()])
        );
    }
}

// The writer refuses what a round's checks refuse: another sequence that LOSAT does not write (no
// line, or an order that it does not know), and a report whose answers do not cover its `Hit`s.
#[test]
fn a_held_report_refuses_a_hit_whose_record_it_does_not_write() {
    use crate::seqid::{BlastDefline, DeflineSet, ParsedSeqId};
    let id = ParsedSeqId::Other(crate::seqid::model::TextseqId {
        accession: Some(b"NP_100001".to_vec()),
        version: Some(1),
        ..Default::default()
    });
    let s = ParsedSubject::new(DeflineSet {
        deflines: vec![BlastDefline {
            ids: vec![id],
            ..BlastDefline::default()
        }],
        utf8: false,
    })
    .unwrap();
    let mut search = search(false);
    for hit in &mut search.hits {
        hit.subject = Some(std::sync::Arc::new(s.clone()));
    }
    // S's own load is written as itself.
    assert_eq!(
        HeldRecord::of(Some(&s), HitLoad::Loaded),
        Ok(HeldRecord::Own)
    );
    let unnamed = HitLoad::Shown(ShownInstead::unlined(
        Some(DbSequence::of_unrestricted(0)),
        ShownBy::Holder,
    ));
    let error = held_bytes(Xml2Kind::Single16, &search, vec![HitLoad::Loaded, unnamed]);
    assert!(error.is_err());
    let ordered = HitLoad::Shown(ShownInstead::new(None, ShownBy::Order, 0));
    assert_eq!(
        HeldRecord::of(None, ordered),
        Ok(HeldRecord::Own),
        "a Hit without parsed Seq-ids is always itself"
    );
    assert!(held_bytes(Xml2Kind::Single16, &search, vec![HitLoad::Loaded]).is_err());
    let matrix = FormattingMatrix::new("BLOSUM62").unwrap();
    let made = HeldMade {
        at: 1,
        hits: vec![HeldKey::Key(1); 3],
        answers: vec![HitLoad::Loaded; 3],
        thrown: None,
        exception: None,
    };
    let kept_fewer = write_held_report(
        (&mut writer(Xml2Kind::Single16), &run(&matrix)),
        (&Records::new(), &[search]),
        Some((HeldOf::Db, &made)),
        (None, None),
        &mut Vec::new(),
        |_, _, _| Ok(()),
    );
    assert!(kept_fewer.is_err());
}

/// Writes the held report `search`, kept until NCBI makes it at the arrival `at` with the
/// subject's own loads, as a call without rounds does (`blast_xml::make_kept`).
fn write_kept(
    document: &mut Xml2Writer,
    run: &XmlRun<'_>,
    (search, at): (&HeldSearch, usize),
    out: &mut Vec<u8>,
) -> Result<()> {
    let made = HeldMade {
        at,
        hits: (0..search.hits.len()).map(HeldKey::Carried).collect(),
        answers: vec![HitLoad::Loaded; search.hits.len()],
        thrown: None,
        exception: None,
    };
    write_held_report(
        (document, run),
        (&Records::new(), std::slice::from_ref(search)),
        Some((HeldOf::Db, &made)),
        (None, None),
        out,
        |_, _, _| Ok(()),
    )?;
    document.hold_hits(Vec::new());
    Ok(())
}

// Line PS, PS15b-7 S3a: a call without psiblast's rounds keeps each query's held report and
// writes it at the next query's arrival and at the epilog (`blast_xml::make_kept`,
// `StructuredXml::write_made`): the document of two queries has the bytes of the one whose writer
// held each report until the next query's report (`Xml2Document::report`); XML2 and JSON alike.
#[test]
fn a_held_report_written_at_the_arrival_has_the_bytes_of_the_report_held_until_it() {
    let matrix = FormattingMatrix::new("BLOSUM62").unwrap();
    let run = run(&matrix);
    let records = Records::new();
    let searches = [query_search(0), query_search(1)];
    for kind in [Xml2Kind::Single16, Xml2Kind::Single15] {
        // Each report held by the writer until the next query's is made.
        let mut held = held_writer(kind);
        let mut today = Vec::new();
        for search in &searches {
            held.arrive(None);
            let (query, hits) = records.search(search);
            held.query(&run, &query, &mut today, |sink| {
                for hit in hits {
                    sink.hit(&Records::own_hit(), |hsps| {
                        records.hsps(hit, |hsp| {
                            write_hsp(hsps, hsp, records.own.first(), (None, None))
                        })
                    })?;
                }
                Ok(())
            })
            .unwrap();
            held.hold_hits(Vec::new());
        }
        held.arrive(None);
        held.finish(&mut today).unwrap();
        // Each report kept and written where the next query arrives, the last at the epilog.
        let mut made = held_writer(kind);
        let mut out = Vec::new();
        for at in 0..searches.len() {
            if let Some(kept) = at.checked_sub(1) {
                write_kept(&mut made, &run, (&searches[kept], at), &mut out).unwrap();
            }
            made.arrive(None);
            made.write_made(&mut out).unwrap();
        }
        write_kept(&mut made, &run, (&searches[1], 2), &mut out).unwrap();
        made.arrive(None);
        made.finish(&mut out).unwrap();
        assert!(!today.is_empty());
        assert_eq!(
            String::from_utf8_lossy(&out),
            String::from_utf8_lossy(&today)
        );
    }
}

// Line PS, PS15b-7 S3b1: a kept `Search` (`KeptRecords`, the form that a call hands on to the one
// that makes its report) writes each `Hit` as the call that found it wrote it, where the answer at
// the made point gives that record: the bytes of the round's report; another record is LOSAT's
// error (the call that makes the report refuses such a load before, `check_held_in`). XML2 and
// JSON alike.
#[test]
fn a_kept_search_writes_its_hits_as_found_where_the_answer_gives_their_record() {
    let records = Records::new();
    let holder = HitLoad::Shown(ShownInstead::new(
        Some(DbSequence::of_unrestricted(0)),
        ShownBy::Holder,
        0,
    ));
    let search = search(false);
    for kind in [Xml2Kind::Single16, Xml2Kind::Single15] {
        let own = || (Records::own_hit(), &records.own[..]);
        assert_eq!(
            held_bytes_of(
                kind,
                &KeptRecords(&NoForms),
                &search,
                vec![HitLoad::Loaded, HitLoad::Placed]
            )
            .unwrap(),
            round_bytes(kind, [own(), own()])
        );
        let other = held_bytes_of(
            kind,
            &KeptRecords(&NoForms),
            &search,
            vec![HitLoad::Loaded, holder],
        );
        assert!(other
            .unwrap_err()
            .to_string()
            .contains("writes another record"));
    }
}

/// H's names (the holder of S's Seq-align id, `Records::holder_hit`).
fn holder_names() -> SubjectNames {
    let holder = Records::holder_hit();
    SubjectNames {
        id: holder.id.to_vec(),
        title: holder.title.to_vec(),
        ..own_names()
    }
}

/// The forms of the test's database (`MadeHolders`): H's record and length in S's place
/// (`Records::holder_hit`), the HSPs and rows as kept.
struct TestHolders;

impl MadeHolders for TestHolders {
    fn answers_query(&self, _: HeldKey) -> bool {
        false
    }

    fn form(
        &self,
        _: &HeldSearch,
        _: &HeldSearchHit,
        record: HeldRecord,
        _: HeldKey,
    ) -> Result<HeldForm> {
        if record != HeldRecord::Holder(DbSequence::of_unrestricted(0), 0) {
            bail!("no other holder in the test's database");
        }
        Ok(HeldForm {
            names: holder_names(),
            len: Records::holder_hit().len,
        })
    }
}

// Line PS, PS15b-7 S3b3b (U6): a kept `Hit` whose answer where the report is made gives another
// record than the call that found it wrote writes that record in the form that the holders make
// (`MadeHolders::form`: H's names and length in S's place, the HSPs and rows as kept); the made
// form's names go to the writer's take of the `Hit` (its lookups). XML2 and JSON alike.
#[test]
fn a_kept_hit_writes_the_record_that_its_answer_gives_where_the_report_is_made() {
    let records = Records::new();
    let holder = HitLoad::Shown(ShownInstead::new(
        Some(DbSequence::of_unrestricted(0)),
        ShownBy::Holder,
        0,
    ));
    let search = search(false);
    for kind in [Xml2Kind::Single16, Xml2Kind::Single15] {
        let own = (Records::own_hit(), &records.own[..]);
        let held = (Records::holder_hit(), &records.own[..]);
        let matrix = FormattingMatrix::new("BLOSUM62").unwrap();
        let run = run(&matrix);
        let mut document = writer(kind);
        let made = HeldMade {
            at: 1,
            hits: vec![HeldKey::Carried(0), HeldKey::Carried(1)],
            answers: vec![HitLoad::Loaded, holder],
            thrown: None,
            exception: None,
        };
        let mut out = Vec::new();
        let mut taken = Vec::new();
        write_held_report(
            (&mut document, &run),
            (&KeptRecords(&TestHolders), std::slice::from_ref(&search)),
            Some((HeldOf::Db, &made)),
            (None, None),
            &mut out,
            |_, written, form| {
                taken.push((written.id.to_vec(), form.map(|names| names.id.clone())));
                Ok(())
            },
        )
        .unwrap();
        document.finish(&mut out).unwrap();
        assert_eq!(out, round_bytes(kind, [own, held]));
        let holder_id = Records::holder_hit().id.to_vec();
        assert_eq!(
            taken,
            [
                (Records::own_hit().id.to_vec(), None),
                (holder_id.clone(), Some(holder_id))
            ]
        );
    }
}

// Line PS, PS15b-7 S3b3b (U7): a call's forms (`MadeForms`) give a `Hit` that the calls before
// handed on the names and length of the record that its walk gave it where the report is made
// (`MadeRecord`, by place and record), where the report's query is dropped (NCBI's `catch` writes
// the kept HSPs); a query that stays in the scope, another record or a call's own `Hit` is refused.
#[test]
fn a_call_s_forms_give_a_carried_hit_the_record_that_its_walk_made() {
    let holder = HeldRecord::Holder(DbSequence::of_unrestricted(0), 0);
    let made = [MadeRecord {
        place: 1,
        record: holder,
        names: holder_names(),
        len: 77,
    }];
    let forms = MadeForms(&made);
    let mut dropped = search(false);
    let mut params = params_of(1, None);
    params.query_dropped = true;
    let matrix = FormattingMatrix::new("BLOSUM62").unwrap();
    dropped.run = Arc::new(HeldRun::of(&run(&matrix), Some(params), (None, None)));
    let hit = &dropped.hits[1];
    let form = forms
        .form(&dropped, hit, holder, HeldKey::Carried(1))
        .unwrap();
    assert_eq!(
        (form.names.id, form.len),
        (Records::holder_hit().id.to_vec(), 77)
    );
    let refused = |search: &HeldSearch, record, key| {
        forms
            .form(search, hit, record, key)
            .err()
            .map(|error| error.to_string())
            .unwrap_or_default()
    };
    assert!(refused(&search(false), holder, HeldKey::Carried(1)).contains("stays in the scope"));
    assert!(refused(&dropped, HeldRecord::Own, HeldKey::Carried(1)).contains("internal error"));
    assert!(refused(&dropped, holder, HeldKey::Carried(0)).contains("internal error"));
    assert!(refused(&dropped, holder, HeldKey::Key(1)).contains("internal error"));
}

// Line PS, PS15b-7 (the arrival's scope finds a query): a carried `Hit` whose Seq-align id the
// scope of the query whose report arrives where the report is made finds as a generated query
// writes that query's record (`MadeRecord::of_found`: one `HitDescr` of the local id's content and
// the query's title, without accession; the query's length); a find of several queries is LOSAT's
// refusal. The call's forms answer the `Hit` at that place with the query
// (`MadeHolders::answers_query`, `KeptRecords::record`) and give it the query's names and length
// where the report's query is dropped; another place keeps its answer's record.
#[test]
fn a_carried_hit_that_the_arrival_s_scope_finds_writes_the_found_query_s_record() {
    let several = MadeRecord::of_found(1, None, b"lcl|Query_1".to_vec())
        .err()
        .unwrap_or_default();
    assert!(several.contains("several queries"));
    let query = crate::report::query_bioseq::QueryRecordRef {
        believed: None,
        local_id: "Query_1",
        title: b"query one",
        length: 5,
        letters: b"MKVLA",
    };
    let found = MadeRecord::of_found(1, Some(query), b"lcl|Query_1".to_vec()).unwrap();
    assert_eq!(
        (found.place, found.record, found.len),
        (1, HeldRecord::Found, 5)
    );
    assert_eq!(
        found.names.descriptions,
        [crate::report::db_subject::HitDescription {
            id: b"Query_1".to_vec(),
            accession: Vec::new(),
            title: Some(b"query one".to_vec()),
            taxid: 0,
            taxonomy: crate::report::blast_xml::records::HitTaxonomy::Unnamed,
        }]
    );
    assert!(found.names.accession.is_empty() && !found.names.defline_thrown);
    let made = [found];
    let forms = MadeForms(&made);
    assert!(forms.answers_query(HeldKey::Carried(1)));
    assert!(!forms.answers_query(HeldKey::Carried(0)));
    assert!(!forms.answers_query(HeldKey::Key(1)));
    let mut dropped = search(false);
    let mut params = params_of(1, None);
    params.query_dropped = true;
    let matrix = FormattingMatrix::new("BLOSUM62").unwrap();
    dropped.run = Arc::new(HeldRun::of(&run(&matrix), Some(params), (None, None)));
    let records = KeptRecords(&forms);
    let key = Some(HeldKey::Carried(1));
    let hit = &dropped.hits[1];
    let record = records.record(hit, Some(HitLoad::Unread), key).unwrap();
    assert_eq!(record, HeldRecord::Found);
    let form = records.form(&dropped, hit, record, key).unwrap().unwrap();
    assert_eq!((form.names.id, form.len), (b"Query_1".to_vec(), 5));
    let own = records
        .record(
            &dropped.hits[0],
            Some(HitLoad::Loaded),
            Some(HeldKey::Carried(0)),
        )
        .unwrap();
    assert_eq!(own, HeldRecord::Own);
}

// The run's carries hand each format's kept `Search`es to the next call (`HeldCarries`): a call
// takes those of its format, leaving none, and puts back what it keeps; another format's stay.
#[test]
fn the_carries_hand_each_format_s_kept_searches_to_the_next_call() {
    let carries = HeldCarries::default();
    assert!(carries.take_kept(1).is_empty());
    carries.put_kept(1, vec![search(false), search(true)]);
    carries.put_kept(0, vec![query_search(2)]);
    let taken = carries.take_kept(1);
    assert_eq!(
        taken.iter().map(|search| search.joins).collect::<Vec<_>>(),
        [false, true]
    );
    assert!(carries.take_kept(1).is_empty());
    assert_eq!(carries.take_kept(0)[0].id, b"Query_3");
}

// Line PS, PS15b-7 S3b2b: a `Search` that a call kept and handed on is made by a later call whose
// writer has other parameters, with the head of the call that kept it (`with_head_params`) and the
// texts of the lookups that the keeping call made (`HeldSearchHit::text`): the bytes and posts of
// the report that the keeping call's writer held until then; the making writer has its own
// parameters again after the make. XML2 and JSON alike.
#[test]
fn a_kept_search_made_by_a_later_call_has_the_head_and_texts_of_the_call_that_kept_it() {
    let psi = Some(crate::report::record::ProgramType::PsiBlast);
    let (keeping, making) = (params_of(1, psi), params_of(2, psi));
    let matrix = FormattingMatrix::new("BLOSUM62").unwrap();
    let run = run(&matrix);
    let records = Records::new();
    let text = |text: &[u8]| HeldHitText {
        asks: false,
        text: text.to_vec(),
    };
    let mut search = search(false);
    search.run = Arc::new(HeldRun::of(&run, Some(keeping.clone()), (None, None)));
    for (hit, words) in search.hits.iter_mut().zip([&b"t0\n"[..], b"t1\n"]) {
        hit.text = Some(text(words));
    }
    let made = HeldMade {
        at: 0,
        hits: (0..search.hits.len()).map(HeldKey::Carried).collect(),
        answers: vec![HitLoad::Loaded; search.hits.len()],
        thrown: None,
        exception: None,
    };
    for kind in [Xml2Kind::Single16, Xml2Kind::Single15] {
        // The keeping call's writer holds the report that it wrote until NCBI makes it.
        let mut held = Xml2Writer::new(kind, keeping.clone());
        let mut today = Vec::new();
        let (query, hits) = records.search(&search);
        held.query(&run, &query, &mut today, |sink| {
            for _ in hits {
                sink.hit(&Records::own_hit(), |hsps| {
                    write_hsp(hsps, &hsp(1), records.own.first(), (None, None))
                })?;
            }
            Ok(())
        })
        .unwrap();
        held.hold_hits(vec![text(b"t0\n"), text(b"t1\n")]);
        held.arrive(None);
        held.finish(&mut today).unwrap();
        // A later call's writer makes it from the kept `Search`.
        let made_by = |head: Option<&HeldRun>| {
            let mut document = Xml2Writer::new(kind, making.clone());
            let mut out = Vec::new();
            let mut texts = Vec::new();
            with_head_params(&mut document, head, |document| {
                write_held_report(
                    (document, &run),
                    (&KeptRecords(&NoForms), std::slice::from_ref(&search)),
                    Some((HeldOf::Db, &made)),
                    (None, None),
                    &mut out,
                    |hit, _, _| {
                        texts.extend(hit.text.clone());
                        Ok(())
                    },
                )
            })
            .unwrap();
            assert_eq!(document.run_params(), Some(&making));
            document.hold_hits(texts);
            document.arrive(None);
            document.finish(&mut out).unwrap();
            (out, format!("{:?}", document.take_posts()))
        };
        let (out, posts) = made_by(Some(&*search.run));
        assert!(!today.is_empty());
        assert_eq!(
            String::from_utf8_lossy(&out),
            String::from_utf8_lossy(&today)
        );
        assert_eq!(posts, format!("{:?}", held.take_posts()));
        // The making call's own head writes its own parameters.
        assert_ne!(made_by(None).0, today);
    }
}

// Line PS, PS15b-7 review r1 B1: a held report whose load of a later `Hit` throws where NCBI
// makes it fails there (`HeldMade::thrown`) and writes no `Hit`, so no `Hit` before the throw
// asks for the record of its answer: one kept as a holder's record whose answer places its own,
// and one kept with its own record whose answer gives a holder, write the records that their
// calls kept (before, both were LOSAT's internal error mid-output: no form of another record).
#[test]
fn a_held_report_that_fails_where_it_is_made_asks_no_record_of_its_hits() {
    let holder = DbSequence::of_unrestricted(0);
    let shown = HitLoad::Shown(ShownInstead::new(Some(holder), ShownBy::Holder, 0));
    let mut kept_holder = search(false);
    kept_holder.hits[0].record = HeldRecord::Holder(holder, 0);
    let cases = [(&kept_holder, HitLoad::Placed), (&search(false), shown)];
    for (search, answer) in cases {
        for kind in [Xml2Kind::Single16, Xml2Kind::Single15] {
            let records = KeptRecords(&MadeForms(&[]));
            let answers = vec![answer, HitLoad::Throws];
            assert!(held_bytes_thrown(kind, &records, search, (answers.clone(), Some(1))).is_ok());
            assert!(held_bytes_of(kind, &records, search, answers).is_err());
        }
    }
}

// A kept `Hit` that writes another record where NCBI makes its report than its call wrote posts
// the lookups of that record's names there, at the epilog as at a later query's arrival: a made
// form whose names have a taxid asks the taxonomy database (before, the epilog stopped there with
// LOSAT's internal error mid-output); a `Hit` that writes its call's record posts its call's text.
#[test]
fn a_made_form_with_a_taxid_posts_its_own_lookups_where_the_report_is_made() {
    let notes = crate::algorithm::common::database::TaxdbNotes::default();
    let mut printer = notes.printer();
    let call = HeldHitText {
        asks: false,
        text: b"the call's lookups\n".to_vec(),
    };
    let made = SubjectNames {
        taxid: 9606,
        ..own_names()
    };
    let written = XmlHit::of(&made, 100);
    let asks = Some(HeldHitText {
        asks: true,
        text: Vec::new(),
    });
    let made_posts = kept_hit_text(Some(&call), (&written, Some(&made)), (&mut printer, true));
    assert_eq!(made_posts.unwrap(), asks);
    let kept_posts = kept_hit_text(Some(&call), (&written, None), (&mut printer, true));
    assert_eq!(kept_posts.unwrap(), Some(call.clone()));
    let unposted = kept_hit_text(Some(&call), (&written, Some(&made)), (&mut printer, false));
    assert_eq!(unposted.unwrap(), None);
}
