use super::super::blast_xml::write_hsp;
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
pub(crate) fn params_of(
    cbs: i32,
    program_type: Option<crate::report::record::ProgramType>,
) -> Xml2Run {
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
        _: &HeldSearchHit,
        answer: Option<HitLoad>,
        _: Option<MadeKey>,
    ) -> Result<HeldRecord> {
        Ok(answer.map_or(HeldRecord::Own, HeldRecord::written))
    }

    fn hit<'s>(&'s self, _: &'s HeldSearchHit, record: HeldRecord) -> Result<XmlHit<'s>> {
        Ok(match record {
            HeldRecord::Own => Self::own_hit(),
            HeldRecord::Holder(holder, 0) if holder == DbSequence::of_unrestricted(0) => {
                Self::holder_hit()
            }
            HeldRecord::Holder(..) | HeldRecord::Found => {
                bail!("no other holder in the test's database")
            }
        })
    }

    fn write_hsps(
        &self,
        hit: &HeldSearchHit,
        record: HeldRecord,
        sink: &mut HspSink<'_>,
        flags: HspFlags,
    ) -> Result<()> {
        let KeptHsps::Aligned { lists, .. } = &hit.hsps else {
            bail!("the test's Hits keep their rows");
        };
        let rows = match record {
            HeldRecord::Own => &self.own,
            _ => &self.holder,
        };
        let mut rows = rows.iter();
        lists
            .iter()
            .try_for_each(|list| write_list(sink, (list.caught, &list.hsps), &mut rows, flags))
    }
}

/// The parameters of a run whose reports' query is dropped (`Xml2Run::query_dropped`).
fn dropped_params() -> Xml2Run {
    let mut params = params_of(2, None);
    params.query_dropped = true;
    params
}

/// `search(false)` kept by a run whose query is dropped where its report is made.
fn dropped_search() -> HeldSearch {
    let matrix = FormattingMatrix::new("BLOSUM62").unwrap();
    HeldSearch {
        run: Arc::new(HeldRun::of(
            &run(&matrix),
            Some(dropped_params()),
            (None, None),
        )),
        ..search(false)
    }
}

/// The `Search` of round `joins` (the second where set) with S's `Hit` twice, as two rounds'
/// `Hit`s of one subject are kept.
pub(crate) fn search(joins: bool) -> HeldSearch {
    let matrix = FormattingMatrix::new("BLOSUM62").unwrap();
    let hit = || HeldSearchHit {
        names: HitNames::Names(Box::new(own_names())),
        len: 120,
        hsps: KeptHsps::Aligned {
            lists: vec![KeptList {
                caught: None,
                hsps: vec![hsp(1)],
            }],
            rows: Records::new().own.to_vec(),
        },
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
        found: false,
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
        found: false,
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
    answers: (Vec<HitLoad>, Option<usize>),
) -> Result<Vec<u8>> {
    held_bytes_in(writer(kind), records, search, answers)
}

/// `held_bytes_thrown` through `document`.
fn held_bytes_in<R: HeldRecords<Search = HeldSearch>>(
    mut document: Xml2Writer,
    records: &R,
    search: &HeldSearch,
    (answers, thrown): (Vec<HitLoad>, Option<usize>),
) -> Result<Vec<u8>> {
    let matrix = FormattingMatrix::new("BLOSUM62").unwrap();
    let run = run(&matrix);
    let made = HeldMade {
        at: 1,
        hits: (0..search.hits.len()).map(HeldKey::Carried).collect(),
        answers,
        thrown,
        exception: None,
        made_first: false,
    };
    let mut out = Vec::new();
    write_held_report(
        (&mut document, &run),
        (records, std::slice::from_ref(search)),
        &[(HeldOf::Db, &made)],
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

// The writer refuses a report whose answers do not cover its `Hit`s (the checks of each answer's
// record are the walk's, `BlastpDatabase::check_held_in`); a report without answers (one made
// with no walk of its `Hit`s, as the epilog's in `report_write`) writes its `Hit`s as kept.
#[test]
fn a_held_report_refuses_answers_that_do_not_cover_its_hits() {
    let search = search(false);
    assert!(held_bytes(Xml2Kind::Single16, &search, vec![HitLoad::Loaded]).is_err());
    let records = Records::new();
    let own = || (Records::own_hit(), &records.own[..]);
    assert_eq!(
        held_bytes(Xml2Kind::Single16, &search, Vec::new()).unwrap(),
        round_bytes(Xml2Kind::Single16, [own(), own()])
    );
    let matrix = FormattingMatrix::new("BLOSUM62").unwrap();
    let made = HeldMade {
        at: 1,
        hits: vec![HeldKey::Key(1); 3],
        answers: vec![HitLoad::Loaded; 3],
        thrown: None,
        exception: None,
        made_first: false,
    };
    let kept_fewer = write_held_report(
        (&mut writer(Xml2Kind::Single16), &run(&matrix)),
        (&Records::new(), &[search]),
        &[(HeldOf::Db, &made)],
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
        made_first: false,
    };
    write_held_report(
        (document, run),
        (&Records::new(), std::slice::from_ref(search)),
        &[(HeldOf::Db, &made)],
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
                        records.write_hsps(hit, HeldRecord::Own, hsps, (None, None))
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
// that makes its report) writes each `Hit` as the call that found it wrote it where the walk there
// made no other record (`MadeRecord`): the bytes of the round's report, whatever the answer (the
// walk checks that it gives the kept record, `check_held_in`). XML2 and JSON alike.
#[test]
fn a_kept_search_writes_its_hits_as_found_where_the_walk_made_no_other_record() {
    let records = Records::new();
    let holder = HitLoad::Shown(ShownInstead::new(
        Some(DbSequence::of_unrestricted(0)),
        ShownBy::Holder,
        0,
    ));
    let search = search(false);
    for kind in [Xml2Kind::Single16, Xml2Kind::Single15] {
        let own = || (Records::own_hit(), &records.own[..]);
        for answers in [
            vec![HitLoad::Loaded, HitLoad::Placed],
            vec![HitLoad::Loaded, holder],
        ] {
            assert_eq!(
                held_bytes_of(kind, &KeptRecords::of(HeldOf::Db, &[]), &search, answers).unwrap(),
                round_bytes(kind, [own(), own()])
            );
        }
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

/// H's record and length that the walk gave S's `Hit` at place `place` where it made the report
/// (`MadeRecord`).
fn holder_made(place: usize) -> MadeRecord {
    MadeRecord {
        at: 0,
        hit: HeldKey::Carried(place),
        ordinal: 1,
        record: HeldRecord::Holder(DbSequence::of_unrestricted(0), 0),
        names: holder_names(),
        len: i32::try_from(Records::holder_hit().len).expect("a query's length"),
    }
}

// Line PS, PS15b-7 S3b3b (U6): a kept `Hit` to which the walk where the report is made gives
// another record than the call that found it wrote writes that record in its form (`MadeRecord`:
// H's names and length in S's place, the HSPs and rows as kept), where the report's query is
// dropped; the made form's names go to the writer's take of the `Hit` (its lookups). XML2 and
// JSON alike.
#[test]
fn a_kept_hit_writes_the_record_that_the_walk_made_where_the_report_is_made() {
    let records = Records::new();
    let search = dropped_search();
    let made_records = [holder_made(1)];
    for kind in [Xml2Kind::Single16, Xml2Kind::Single15] {
        let own = (Records::own_hit(), &records.own[..]);
        let held = (Records::holder_hit(), &records.own[..]);
        let matrix = FormattingMatrix::new("BLOSUM62").unwrap();
        let run = run(&matrix);
        let mut document = writer(kind);
        let made = HeldMade {
            at: 1,
            hits: vec![HeldKey::Carried(0), HeldKey::Carried(1)],
            answers: vec![HitLoad::Loaded, HitLoad::Loaded],
            thrown: None,
            exception: None,
            made_first: false,
        };
        let mut out = Vec::new();
        let mut taken = Vec::new();
        write_held_report(
            (&mut document, &run),
            (
                &KeptRecords::of(HeldOf::Db, &made_records),
                std::slice::from_ref(&search),
            ),
            &[(HeldOf::Db, &made)],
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

// Line PS, PS15b-7 (one found-query rule): a kept `Hit` whose own names were not read
// (`HitNames::Unread`: the scope where the report is made finds its Seq-align id as a query, so
// nothing of its database sequence is loaded) writes the record that the walk made there without
// reading them, with the bytes of a `Hit` that read its names and wrote that record; without that
// record the writer's guard of a `Hit` that no report loads stands. XML2 and JSON alike.
#[test]
fn a_hit_that_writes_a_made_record_reads_none_of_its_own_names() {
    let records = Records::new();
    let mut unread = dropped_search();
    unread.hits[1].names = HitNames::Unread;
    let answers = || vec![HitLoad::Loaded, HitLoad::Unread];
    for kind in [Xml2Kind::Single16, Xml2Kind::Single15] {
        let made = [holder_made(1)];
        let written = held_bytes_of(
            kind,
            &KeptRecords::of(HeldOf::Db, &made),
            &unread,
            answers(),
        )
        .unwrap();
        let read = held_bytes_of(
            kind,
            &KeptRecords::of(HeldOf::Db, &made),
            &dropped_search(),
            answers(),
        );
        assert_eq!(written, read.unwrap());
        let own = (Records::own_hit(), &records.own[..]);
        let held = (Records::holder_hit(), &records.own[..]);
        assert_eq!(written, round_bytes(kind, [own, held]));
        let guard =
            held_bytes_of(kind, &KeptRecords::of(HeldOf::Db, &[]), &unread, answers()).unwrap_err();
        assert!(format!("{guard:#}").contains("do not load"));
    }
}

// Line PS, PS15b-7 (deltablast -show_domain_hits): the held report that a domain section's call
// makes holds a `Search` of the domain database and one of `-db`; the writer answers each from the
// walk of its own database (`MadeKey`): the `-db` `Hit` whose own names were not read (the scope
// there finds its Seq-align id as a query) writes the record that `-db`'s walk made at its place,
// with the bytes of a `Hit` that read its names, and the domain `Hit` at the same place of the
// domain walk keeps its own. Without `-db`'s walk (the section's own walk alone), or with that
// record under the domain database, the writer's guard of a `Hit` that no report loads stands.
// XML2 and JSON alike.
#[test]
fn a_domain_section_s_report_answers_its_db_hits_from_the_db_walk() {
    let domain = || HeldSearch {
        of: HeldOf::Domain,
        ..dropped_search()
    };
    let unread = || {
        let mut search = dropped_search();
        search.hits[1].names = HitNames::Unread;
        search
    };
    let made_of = |answers: Vec<HitLoad>| HeldMade {
        at: 0,
        hits: vec![HeldKey::Carried(0), HeldKey::Carried(1)],
        answers,
        thrown: None,
        exception: None,
        made_first: false,
    };
    let domain_made = made_of(vec![HitLoad::Loaded, HitLoad::Loaded]);
    let db_made = made_of(vec![HitLoad::Loaded, HitLoad::Unread]);
    let both = [(HeldOf::Domain, &domain_made), (HeldOf::Db, &db_made)];
    let made = [holder_made(1)];
    let bytes = |kind: Xml2Kind,
                 records: KeptRecords<'_>,
                 db: HeldSearch,
                 walks: &[(HeldOf, &HeldMade)]|
     -> Result<Vec<u8>> {
        let matrix = FormattingMatrix::new("BLOSUM62").unwrap();
        let run = run(&matrix);
        let mut document = writer(kind);
        let mut out = Vec::new();
        write_held_report(
            (&mut document, &run),
            (&records, &[domain(), db][..]),
            walks,
            (None, None),
            &mut out,
            |_, _, _| Ok(()),
        )?;
        document.finish(&mut out)?;
        Ok(out)
    };
    let holder_title = Records::holder_hit().title;
    for kind in [Xml2Kind::Single16, Xml2Kind::Single15] {
        let db_records = KeptRecords::of(HeldOf::Db, &made);
        let written = bytes(kind, db_records, unread(), &both).unwrap();
        let read = bytes(kind, db_records, dropped_search(), &both).unwrap();
        assert_eq!(written, read);
        let holders = written
            .windows(holder_title.len())
            .filter(|window| *window == holder_title)
            .count();
        assert_eq!(holders, 1);
        let own_walk = bytes(kind, db_records, unread(), &both[..1]).unwrap_err();
        assert!(format!("{own_walk:#}").contains("do not load"));
        let domain_records = KeptRecords::of(HeldOf::Domain, &made);
        let elsewhere = bytes(kind, domain_records, unread(), &both).unwrap_err();
        assert!(format!("{elsewhere:#}").contains("do not load"));
    }
}

// Line PS, PS15b-7 S3b3b (U7): kept records (`KeptRecords`) give a `Hit` that the calls before
// handed on the names and length of the record that the call's walk gave it where the report is
// made (`MadeRecord`, by place), where the report's query is dropped (NCBI's `catch` writes the
// kept HSPs) and where it stays in the scope; a dropped query that the scope gives a database
// sequence is refused; another place, a call's own `Hit` and a `Hit` that no walk answered write
// as kept.
#[test]
fn kept_records_give_a_carried_hit_the_record_that_its_walk_made() {
    let made = [holder_made(1)];
    let records = KeptRecords::of(HeldOf::Db, &made);
    let dropped = dropped_search();
    let hit = &dropped.hits[1];
    let form = |search: &HeldSearch, key| records.form(search, hit, HeldRecord::Own, key);
    let made_form = form(&dropped, Some((HeldOf::Db, HeldKey::Carried(1))))
        .unwrap()
        .unwrap();
    assert_eq!(
        (made_form.names.id, made_form.len),
        (Records::holder_hit().id.to_vec(), 110)
    );
    let record = records.record(
        hit,
        Some(HitLoad::Loaded),
        Some((HeldOf::Db, HeldKey::Carried(1))),
    );
    assert_eq!(record.unwrap(), made[0].record);
    let kept = form(&search(false), Some((HeldOf::Db, HeldKey::Carried(1))))
        .unwrap()
        .unwrap();
    assert_eq!(
        (kept.names.id, kept.len),
        (Records::holder_hit().id.to_vec(), 110)
    );
    let found = HeldSearch {
        found: true,
        ..dropped_search()
    };
    let refused = form(&found, Some((HeldOf::Db, HeldKey::Carried(1))));
    assert!(refused
        .err()
        .unwrap()
        .to_string()
        .contains("shows as a database sequence"));
    for key in [
        Some((HeldOf::Db, HeldKey::Carried(0))),
        Some((HeldOf::Db, HeldKey::Key(1))),
        Some((HeldOf::Domain, HeldKey::Carried(1))),
        None,
    ] {
        assert!(form(&dropped, key).unwrap().is_none());
    }
}

// Line PS, PS15b-7 (the arrival's scope finds a query): a carried `Hit` whose Seq-align id the
// scope of the query whose report arrives where the report is made finds as a generated query
// writes that query's record (`MadeRecord::of_found`: one `HitDescr` of the local id's content and
// the query's title, without accession; the query's length); a find of several queries is LOSAT's
// refusal. The kept records answer the `Hit` at that place with the query (`KeptRecords::record`)
// and give it the query's names and length where the report's query is dropped; another place
// keeps its answer's record.
#[test]
fn a_carried_hit_that_the_arrival_s_scope_finds_writes_the_found_query_s_record() {
    let several = MadeRecord::of_found((0, HeldKey::Carried(1), 1), None, b"lcl|Query_1".to_vec())
        .err()
        .unwrap_or_default();
    assert!(several.contains("several queries"));
    let query = crate::report::query_bioseq::QueryRecordRef {
        believed: None,
        local_id: "Query_1",
        title: b"query one",
        length: 5,
        letters: b"MKVLA",
        source: None,
    };
    let found = MadeRecord::of_found(
        (0, HeldKey::Carried(1), 1),
        Some(query),
        b"lcl|Query_1".to_vec(),
    )
    .unwrap();
    assert_eq!(
        (found.hit, found.record, found.len),
        (HeldKey::Carried(1), HeldRecord::Found, 5)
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
    let dropped = dropped_search();
    let records = KeptRecords::of(HeldOf::Db, &made);
    let key = Some((HeldOf::Db, HeldKey::Carried(1)));
    let hit = &dropped.hits[1];
    let record = records.record(hit, Some(HitLoad::Unread), key).unwrap();
    assert_eq!(record, HeldRecord::Found);
    let form = records.form(&dropped, hit, record, key).unwrap().unwrap();
    assert_eq!((form.names.id, form.len), (b"Query_1".to_vec(), 5));
    let own = records
        .record(
            &dropped.hits[0],
            Some(HitLoad::Loaded),
            Some((HeldOf::Db, HeldKey::Carried(0))),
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

// Line PS (deltablast -show_domain_hits with rounds): the walk of a call goes to its failure where
// the rest of the call's prefetch fails (`WalkOnFailure` dropped); a prefetch that ends well
// forgets the guard and hands nothing on.
#[test]
fn a_call_hands_its_walk_on_only_where_it_fails() {
    let made = [HeldMade {
        at: 0,
        hits: Vec::new(),
        answers: Vec::new(),
        thrown: None,
        exception: None,
        made_first: true,
    }];
    let records = [holder_made(1)];
    let call = |fails: bool| {
        let mut carried = None;
        let on_failure = WalkOnFailure {
            made: &made,
            records: &records,
            carried: &mut carried,
        };
        if fails {
            drop(on_failure);
        } else {
            std::mem::forget(on_failure);
        }
        carried
    };
    let walk = call(true).expect("the failed call's walk");
    assert_eq!(walk.made, made);
    assert_eq!(walk.records.len(), 1);
    assert_eq!(walk.records[0].hit, HeldKey::Carried(1));
    assert!(call(false).is_none());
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
        made_first: false,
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
                    (
                        &KeptRecords::of(HeldOf::Db, &[]),
                        std::slice::from_ref(&search),
                    ),
                    &[(HeldOf::Db, &made)],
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

// Line PS, PS15b-7 review r1-A S1: a kept `Hit` of a report whose query is dropped where NCBI
// makes it keeps of each HSP only what NCBI's `catch` writes there (`KeptHsps::Caught`: the scores
// and the count of identities, not the HSP and its rows): the made report has the bytes of the
// one made from the HSPs with their rows; a report that would write the alignment of such a `Hit`
// is LOSAT's error. XML2 and JSON alike.
#[test]
fn a_kept_hit_of_a_dropped_query_keeps_only_what_the_made_report_writes() {
    let records = Records::new();
    let aligned = search(false);
    let mut caught = search(false);
    for hit in &mut caught.hits {
        hit.hsps = KeptHsps::of([(None, &[hsp(1)][..])].into_iter(), &records.own, true).unwrap();
    }
    let answers = || (vec![HitLoad::Loaded; 2], None);
    for kind in [Xml2Kind::Single16, Xml2Kind::Single15] {
        let dropped = |search: &HeldSearch| {
            let document = Xml2Writer::new(kind, dropped_params());
            held_bytes_in(
                document,
                &KeptRecords::of(HeldOf::Db, &[]),
                search,
                answers(),
            )
            .unwrap()
        };
        assert_eq!(dropped(&caught), dropped(&aligned));
        assert!(!dropped(&caught).is_empty());
        let rows = held_bytes_thrown(kind, &KeptRecords::of(HeldOf::Db, &[]), &caught, answers());
        assert!(rows.unwrap_err().to_string().contains("internal error"));
    }
    assert!(KeptHsps::of(
        [(None, &[hsp(1), hsp(1)][..])].into_iter(),
        &records.own,
        true
    )
    .is_err());
}

// Line PS, PS15b-7: a held report whose `Hit`'s load throws where NCBI makes it fails there
// (`HeldMade::thrown`) and writes no `Hit` (NCBI leaves it out with the exception's post), so no
// `Hit` asks for the record of its answer: a `Hit` whose answer gave a holder writes its own
// record, where the same report without the throw writes the holder's. A `Hit` whose Seq-align id
// the scope there finds as a query, which loads nothing (`HitNames::Unread`), writes that query's
// record (`MadeRecord`, by key) in the failed report too, as in the one that does not fail (before,
// it was LOSAT's internal error after the prolog: the writer read its own names). XML2 and JSON
// alike.
#[test]
fn a_held_report_that_fails_where_it_is_made_asks_no_answer_and_writes_its_found_records() {
    let records = Records::new();
    let holder = HitLoad::Shown(ShownInstead::new(
        Some(DbSequence::of_unrestricted(0)),
        ShownBy::Holder,
        0,
    ));
    let search = search(false);
    let found = [MadeRecord {
        record: HeldRecord::Found,
        ..holder_made(0)
    }];
    let mut unread = dropped_search();
    unread.hits[0].names = HitNames::Unread;
    for kind in [Xml2Kind::Single16, Xml2Kind::Single15] {
        let own = || (Records::own_hit(), &records.own[..]);
        let failed = held_bytes_thrown(
            kind,
            &records,
            &search,
            (vec![holder, HitLoad::Throws], Some(1)),
        );
        assert_eq!(failed.unwrap(), round_bytes(kind, [own(), own()]));
        let answered = held_bytes(kind, &search, vec![holder, HitLoad::Loaded]).unwrap();
        let held = (Records::holder_hit(), &records.holder[..]);
        assert_eq!(answered, round_bytes(kind, [held, own()]));
        let made = || (Records::holder_hit(), &records.own[..]);
        let answers = vec![HitLoad::Unread, HitLoad::Throws];
        let failed = held_bytes_thrown(
            kind,
            &KeptRecords::of(HeldOf::Db, &found),
            &unread,
            (answers, Some(1)),
        );
        assert_eq!(failed.unwrap(), round_bytes(kind, [made(), own()]));
        let answers = vec![HitLoad::Unread, HitLoad::Loaded];
        let written =
            held_bytes_of(kind, &KeptRecords::of(HeldOf::Db, &found), &unread, answers).unwrap();
        assert_eq!(written, round_bytes(kind, [made(), own()]));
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

// A kept `Hit` of a held XML2/JSON report (`HeldSearchHit`, one per `Hit` of a kept `Search`)
// keeps dev's size, 96 bytes at dev 7d76627c67: its `len` (`Hit_len`, `SubjectPos`) takes the
// padding after dev's `i32` (the other fields are 8-byte multiples, 88 bytes; dev's `i32` after
// them rounds to 96, as the `SubjectPos` here does). A made record's `len` (`MadeRecord`) stays
// dev's `i32`: it is the length of a query that the scope finds, which `MadeRecord::of_found`
// refuses at 2^31 letters, as a query's own length is an `i32` (`XmlQuery::len`).
#[cfg(target_pointer_width = "64")]
#[test]
fn a_held_search_hit_keeps_dev_size() {
    assert_eq!(std::mem::size_of::<HeldSearchHit>(), 96);
}
