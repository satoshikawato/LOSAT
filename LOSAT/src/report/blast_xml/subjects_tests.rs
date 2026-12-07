use super::*;

// Line DBID pfoff-1 (DECISIONS 62; review 1, M1) and pfoff-4: the `Hit` of a database sequence
// whose lookup throws where a batch's prefetch is off has the names of NCBI's outfmt 5 `catch`
// (the Seq-align id's FASTA form, `Unknown`) with the lookup's exception, by the one answer of the
// reports' loads (`HitLoads`), which each document's writer writes or raises
// (`XmlHit::lookup_throws`); a subject shown only after it gets no names (nothing of it is made or
// refused); the others are named as before.
#[test]
fn the_hit_of_a_subject_whose_lookup_throws_has_the_catch_names_and_the_exception() {
    use crate::report::db_subject::{FoundInstead, HitLoads, LookupFailure};
    let set = |accession: &str| crate::seqid::DeflineSet {
        deflines: vec![crate::seqid::BlastDefline {
            title: Some(b"t".to_vec()),
            ids: vec![crate::seqid::ParsedSeqId::Genbank(
                crate::seqid::model::TextseqId {
                    accession: Some(accession.as_bytes().to_vec()),
                    version: Some(1),
                    ..Default::default()
                },
            )],
            ..Default::default()
        }],
        utf8: false,
    };
    let failure = LookupFailure::ncbi(crate::seqdb::tax_files::NO_ACCESSION_INFO);
    let exception = failure.exception().unwrap();
    let thrown = ParsedSubject::new(set("AAA00001"))
        .unwrap()
        .found_instead(Some(FoundInstead::Failed(failure)));
    let found = |accession| Some(Arc::new(ParsedSubject::new(set(accession)).unwrap()));
    let parsed = vec![Some(Arc::new(thrown)), found("AAA00002"), found("AAA00003")];
    // One report read one by one: rank 1, then rank 0 (whose lookup throws), then rank 2.
    let loads = HitLoads::of(
        crate::report::db_subject::LoadsBefore::none(),
        Some(crate::report::db_subject::RunThrow::every_row(
            crate::report::db_subject::AfterThrow::EndsReport,
        )),
        [(true, vec![Some(1), Some(0), Some(2)])],
        |rank: usize| parsed[rank].as_deref(),
        |_, _| 0,
    );
    let titles: Vec<Arc<[u8]>> = vec![Arc::from(&b"t"[..]); 3];
    let subjects = XmlSubjects::Database {
        ordinals: &[0, 1, 2],
        oids: crate::seqdb::OidMap::unrestricted(),
        titles: XmlTitles::Shared(&titles),
        taxids: &[],
        taxonomy: &[],
        length: &|_| 10,
        parsed: &parsed,
        parsed_taxonomy: &[],
        loads: &loads,
        found: Default::default(),
    };
    // The names themselves do not decide the throw.
    assert!(subjects.names(0, "BLASTP").is_ok());
    let mut cache = SubjectNameCache::new(&subjects);
    // Made before the report (a refusal would be the error), the catch's names with the
    // exception, which the `Hit` carries.
    let held = cache.get(0, "BLASTP").unwrap().names().unwrap();
    assert_eq!(held.lookup_throws.as_ref(), Some(&exception));
    assert_eq!(held.id, b"gb|AAA00001.1|");
    assert_eq!(held.title, b"Unknown");
    assert_eq!(held.accession, b"Unknown");
    assert!(!held.defline_thrown);
    let hit = crate::report::blast_xml::XmlHit::of(held, 10);
    assert_eq!(hit.lookup_throws, Some(&exception));
    let named = cache.get(1, "BLASTP").unwrap().names().unwrap();
    assert!(named.lookup_throws.is_none());
    let unread = cache.get(2, "BLASTP").unwrap();
    assert!(matches!(unread, HitNames::Unread));
    assert!(unread.names().is_err());
    // A refusal of the names of a loaded subject passes through; nothing is made for one that
    // no report loads; a `Hit` that throws without parsed Seq-ids is LOSAT's internal error.
    let refused = || Err(anyhow::anyhow!("refused"));
    assert!(HitNames::of(&loads, 1, parsed[1].as_deref(), refused).is_err());
    assert!(matches!(
        HitNames::of(&loads, 2, parsed[2].as_deref(), refused),
        Ok(HitNames::Unread)
    ));
    assert!(HitNames::of(&loads, 0, None, refused).is_err());
    // Where the run writes another format, every subject is loaded and named.
    let every = HitLoads::of(
        crate::report::db_subject::LoadsBefore::none(),
        None,
        [(true, vec![Some(0), Some(2)])],
        |rank: usize| parsed[rank].as_deref(),
        |_, _| 0,
    );
    assert!(matches!(
        HitNames::of(&every, 0, parsed[0].as_deref(), || subjects.names(0, "BLASTP")),
        Ok(HitNames::Names(names)) if names.lookup_throws.is_none()
    ));
    // Line DBID pfoff-9: a `bioseq_load_throws` subject (`GetBioseqNoData` throws while
    // `GetSequenceLength` succeeds) becomes `unloaded: true` with `lookup_throws: None`, so
    // outfmt 5 writes `Hit_len` 0 + caught HSPs and XML2/JSON writes the `HitDescr` of the id
    // alone with the real length and caught HSPs without raising `CaughtException`.
    let pdb = |chain: i32| {
        crate::seqid::ParsedSeqId::Pdb(crate::seqid::model::PdbSeqId {
            mol: b"1AB1".to_vec(),
            chain: Some(chain),
            rel: None,
            chain_id: None,
        })
    };
    let dual = ParsedSubject::new(crate::seqid::DeflineSet {
        deflines: vec![crate::seqid::BlastDefline {
            title: Some(b"dual".to_vec()),
            ids: vec![pdb(321), pdb(65)],
            ..Default::default()
        }],
        utf8: false,
    })
    .unwrap();
    let dual_names = SubjectNames::of_thrown(&dual, dual.lookup_throws().unwrap());
    assert!(dual_names.unloaded);
    assert!(dual_names.lookup_throws.is_none());
    assert_eq!(dual_names.id, b"pdb|1AB1|A");
    assert_eq!(dual_names.title, b"Unknown");
    assert_eq!(dual_names.accession, b"Unknown");
    assert_eq!(dual_names.descriptions.len(), 1);
    assert_eq!(dual_names.descriptions[0].id, b"pdb|1AB1|A");

    // A database's names follow its batch's loads: none goes to a later call's cache, and none is
    // taken from an earlier one (line RG series D, item xml-stream, recovery round rgd42b).
    assert!(cache.into_made().0.is_empty());
    let records = [FastaRecord::new("Subject_1".to_string(), b"one", b"ACGT")];
    let set = XmlSubjects::Records {
        records: &records,
        length: &|_| 4,
        protein: false,
        found: Default::default(),
    };
    let mut made = SubjectNameCache::new(&set);
    made.get(0, "BLASTN").unwrap();
    let resumed = SubjectNameCache::resume(&subjects, made.into_made());
    assert!(resumed.names.iter().all(Option::is_none));
}

// Line RG series D, item xml-stream, recovery round rgd42b: the calls of BLASTN's report stream
// make each name of a subject set's record once, as the one call of a run does: a later call's
// cache starts with the names the calls before made (`resume`, `into_made`).
#[test]
fn a_subject_sets_names_go_to_the_cache_of_the_next_call_and_are_not_made_again() {
    let records = [
        FastaRecord::new("Subject_1".to_string(), b"one", b"ACGT"),
        FastaRecord::new("Subject_2".to_string(), b"two", b"ACGT"),
    ];
    let subjects = XmlSubjects::Records {
        records: &records,
        length: &|_| 4,
        protein: false,
        found: Default::default(),
    };
    let mut first = SubjectNameCache::new(&subjects);
    let made: *const SubjectNames = first.get(1, "BLASTN").unwrap().names().unwrap();
    let mut second = SubjectNameCache::resume(&subjects, first.into_made());
    assert!(second.names[0].is_none());
    let kept: *const SubjectNames = second.get(1, "BLASTN").unwrap().names().unwrap();
    assert_eq!(made, kept, "the names made by the call before");
    assert_eq!(
        second.get(1, "BLASTN").unwrap().names().unwrap().title,
        b"two"
    );
    let mut third = SubjectNameCache::resume(&subjects, second.into_made());
    assert!(third.names[0].is_none() && third.names[1].is_some());
    assert_eq!(
        third.get(0, "BLASTN").unwrap().names().unwrap().title,
        b"one"
    );
}

// Line DBID N3: following lists of joined subjects, or of one subject, make one `Hit`; a list
// without HSPs shows nothing and does not part them.
#[test]
fn lists_of_joined_subjects_make_one_hit() {
    let lists = [
        Some(4),
        Some(4),
        None,
        Some(9),
        Some(2),
        None,
        Some(3),
        Some(5),
    ];
    let joins = |previous: usize, s_idx: usize| matches!((previous, s_idx), (4, 9) | (3, 5));
    assert_eq!(hit_ranges(&lists, |list| *list, joins), [0..4, 4..5, 6..8]);
    assert_eq!(
        hit_ranges(&lists, |list| *list, |_, _| false),
        [0..2, 3..4, 4..5, 6..7, 7..8]
    );
    assert!(hit_ranges(&[None::<usize>], |list| *list, joins).is_empty());
}

// Line RG D1c-1c-b PR 2b (NCBI BLAST+ 2.17.0 probe `D/logs/d1c1cb/probe`, rows db.il.bp.x1.*.15):
// XML2 and JSON stop at the first definition line without a Seq-id, whose `GetHandle` of the null
// best id throws before its accession, title, taxid and taxonomy: the descriptions before it stay
// and the Seq-align id alone follows them (the `catch`), or the description of a taxid that the
// taxonomy database does not know before it ends them first. Outfmt 5's `Hit` is the `catch`'s
// (`defline_thrown`, `Hit_len` 0) only where a titled line without a Seq-id follows the first
// titled line.
#[test]
fn xml2_descriptions_stop_at_a_definition_line_without_a_seq_id() {
    use crate::seqid::{BlastDefline, DeflineSet, ParsedSeqId};
    let gb = |accession: &str| {
        vec![ParsedSeqId::Genbank(crate::seqid::model::TextseqId {
            accession: Some(accession.as_bytes().to_vec()),
            version: Some(1),
            ..Default::default()
        })]
    };
    let line = |ids: Vec<ParsedSeqId>, title: Option<&str>, taxid: i32| BlastDefline {
        title: title.map(|title| title.as_bytes().to_vec()),
        ids,
        taxid: Some(taxid),
        ..Default::default()
    };
    let subject = |third: Option<&str>| {
        ParsedSubject::new(DeflineSet {
            deflines: vec![
                line(gb("A00001"), Some("a"), 9606),
                line(gb("B00002"), Some("b"), 10090),
                line(vec![], third, 9606),
                line(gb("D00004"), Some("d"), 9606),
            ],
            utf8: false,
        })
        .unwrap()
    };
    let named = |name: &str| HitTaxonomy::Named(name.as_bytes().to_vec());
    let titled = subject(Some("c"));
    let names = SubjectNames::of_parsed(&titled, &[named("Homo sapiens"), named("Mus musculus")]);
    assert_eq!(names.descriptions.len(), 3);
    assert_eq!(names.descriptions[0].taxonomy, named("Homo sapiens"));
    assert_eq!(names.descriptions[1].taxonomy, named("Mus musculus"));
    let caught = &names.descriptions[2];
    assert_eq!(caught.id, titled.alignment_fasta());
    assert!(caught.accession.is_empty() && caught.title.is_none() && caught.taxid == 0);
    assert_eq!(caught.taxonomy, HitTaxonomy::Unnamed);
    assert!(names.defline_thrown);
    let missing = HitTaxonomy::NotFound(vec!["not found".to_owned()]);
    let names = SubjectNames::of_parsed(&titled, &[named("Homo sapiens"), missing.clone()]);
    assert_eq!(names.descriptions.len(), 2);
    assert_eq!(names.descriptions[1].id, titled.alignment_fasta());
    assert_eq!(names.descriptions[1].taxonomy, missing);
    let untitled = subject(None);
    let names = SubjectNames::of_parsed(&untitled, &[named("Homo sapiens"), named("Mus musculus")]);
    assert_eq!(names.descriptions.len(), 3, "untitled lineless line");
    assert!(!names.defline_thrown);
}

// Line RG item X7-2c: the `Hit` of a database sequence that the scope of the call's query finds
// as a query by a generated id has the query Bioseq's names (`Hit_id` and `Hit_accession` the
// local id, `Hit_def` the query's title, an empty protein title NCBI's generated one), one XML2
// `HitDescr` without an accession (a local best id) and the query's length as `Hit_len`
// (NCBI 2.17.0, `x72c/ncbi/bp.qid.f5`, `.f15`: `Query_1`, `anything sg6 letters`, 148); in the
// report of another query, and for the other sequences, the sequence's own.
#[test]
fn the_hit_of_a_found_query_has_the_query_bioseqs_names_and_length() {
    use crate::report::db_subject::{HitLoads, LoadsBefore};
    use crate::report::query_bioseq::{FoundShown, QueryRecordRef};
    let defline = crate::seqid::DeflineSet {
        deflines: vec![crate::seqid::BlastDefline {
            title: Some(b"db title".to_vec()),
            ids: vec![crate::seqid::ParsedSeqId::Local(
                crate::seqid::model::ObjectId::Str(b"Query_1".to_vec()),
            )],
            ..Default::default()
        }],
        utf8: false,
    };
    let parsed = vec![
        Some(Arc::new(ParsedSubject::new(defline.clone()).unwrap())),
        Some(Arc::new(ParsedSubject::new(defline).unwrap())),
    ];
    let loads = HitLoads::of(
        LoadsBefore::none(),
        None,
        [(true, vec![Some(0), Some(1)])],
        |rank: usize| parsed[rank].as_deref(),
        |_, _| 0,
    );
    let mut seen = FoundShown::default();
    let record = |local_id, title| QueryRecordRef {
        believed: None,
        local_id,
        title,
        length: 148,
        letters: b"HMF",
    };
    seen.note_generated(
        (0, 7),
        Some(record("Query_1", b"anything sg6 letters")),
        true,
    );
    seen.note_generated((1, 7), Some(record("Query_2", b"")), true);
    let titles: Vec<Arc<[u8]>> = vec![Arc::from(&b"db title"[..]); 2];
    let subjects = XmlSubjects::Database {
        ordinals: &[3, 7],
        oids: crate::seqdb::OidMap::unrestricted(),
        titles: XmlTitles::Shared(&titles),
        taxids: &[],
        taxonomy: &[],
        length: &|_| 200,
        parsed: &parsed,
        parsed_taxonomy: &[],
        loads: &loads,
        found: FoundHits {
            query_bioseqs: seen.numbered_from(0),
            protein: true,
        },
    };
    let mut cache = SubjectNameCache::new(&subjects);
    let (names, length) = cache.hit(Some(0), 1, "BLASTP").unwrap();
    assert_eq!(
        (
            &names.id[..],
            &names.accession[..],
            &names.title[..],
            length
        ),
        (
            &b"Query_1"[..],
            &b"Query_1"[..],
            &b"anything sg6 letters"[..],
            148
        )
    );
    assert_eq!(names.taxid, 0);
    assert_eq!(names.descriptions.len(), 1);
    let description = &names.descriptions[0];
    assert_eq!(
        (&description.id[..], &description.accession[..]),
        (&b"Query_1"[..], &b""[..])
    );
    assert_eq!(
        description.title.as_deref(),
        Some(&b"anything sg6 letters"[..])
    );
    // An empty protein title is NCBI's generated one.
    let (names, _) = cache.hit(Some(1), 1, "BLASTP").unwrap();
    assert_eq!(&names.id[..], b"Query_2");
    assert_eq!(&names.title[..], b"unnamed protein product");
    // The sequence that no scope finds, and a query whose scope finds none: the sequence's own.
    let (names, length) = cache.hit(Some(0), 0, "BLASTP").unwrap();
    assert_eq!((&names.title[..], length), (&b"db title"[..], 200));
    let (names, length) = cache.hit(Some(2), 1, "BLASTP").unwrap();
    assert_eq!((&names.title[..], length), (&b"db title"[..], 200));
    // A report made after NCBI dropped the queries from its scope (psiblast's and deltablast's
    // XML2 and JSON): no query is found, the Hit is the database's sequence.
    let (names, length) = cache.hit(None, 1, "BLASTP").unwrap();
    assert_eq!((&names.title[..], length), (&b"db title"[..], 200));
}

// The `Hit` of a query that NCBI's scope finds by its own `-parse_deflines` id or weakly (line RG
// item X7-2c): the query record's id, title and length where the scope finds the query for the
// sequence by the Seq-align id itself (`gb|AAQ00001.1|`: a best id that is no local one, so the
// `HitDescr` has an accession) or where NCBI's exact weak rule takes it (the unversioned
// `gb|AAQ00002|` of the database for the query `gb|AAQ00002.1|`: the frozen NCBI 2.17.0 row
// `db.x72c.ps.weak_unver.p1d.f5` shows the query's id, title and length with the accession
// without the version); the sequence that no query is found for, a query of another call and a
// report made after NCBI dropped the queries show the sequence's own.
#[test]
fn the_hit_of_a_query_found_by_its_own_or_a_weak_id_has_the_query_bioseqs_names() {
    use crate::report::db_subject::{HitLoads, LoadsBefore};
    use crate::report::query_bioseq::{FoundShown, QueryRecordRef};
    let believed = |text: &str| {
        crate::blastinput::fasta_reader::believed::BelievedIds::new(
            crate::seqid::parse::parse_ids(text.as_bytes(), 0, &mut |_| {})
                .unwrap()
                .into_iter()
                .flatten()
                .collect(),
            crate::report::archive::bioseq::SeqLocStrand::Unknown,
        )
    };
    let subject_of = |text: &str| {
        Some(Arc::new(
            ParsedSubject::new(crate::seqid::DeflineSet {
                deflines: vec![crate::seqid::BlastDefline {
                    title: Some(b"db title".to_vec()),
                    ids: believed(text).ids,
                    ..Default::default()
                }],
                utf8: false,
            })
            .unwrap(),
        ))
    };
    // The database's sequences: 0 `gb|AAQ00001.1|`, 1 `gb|AAQ00002|`, 2 `gb|AAQ00003.1|`.
    let parsed = vec![
        subject_of("gb|AAQ00001.1|"),
        subject_of("gb|AAQ00002|"),
        subject_of("gb|AAQ00003.1|"),
    ];
    let loads = HitLoads::of(
        LoadsBefore::none(),
        None,
        [(true, vec![Some(0), Some(1), Some(2)])],
        |rank: usize| parsed[rank].as_deref(),
        |_, _| 0,
    );
    let queries = [
        (believed("gb|AAQ00001.1|"), &b"query one"[..], 148),
        (believed("gb|AAQ00002.1|"), &b"query two"[..], 150),
    ];
    let record = |h: usize| {
        queries
            .get(h)
            .map(|(believed, title, length)| QueryRecordRef {
                believed: Some(believed),
                local_id: "",
                title,
                length: *length,
                letters: b"HMF",
            })
    };
    let mut seen = FoundShown::default();
    for (ordinal, text) in [(3u32, "gb|AAQ00001.1|"), (7, "gb|AAQ00002|")] {
        let reported = believed(text).ids.into_iter().next().unwrap();
        let keys = crate::seqid::relation::ReportedKeys::of(&reported, None);
        // The one query of each call (0 and 1) reports its sequence: query 0 sequence 3, query 1
        // sequence 7.
        let query = usize::from(ordinal == 7);
        seen.note(
            query,
            ordinal,
            (&keys, &reported),
            0..usize::MAX,
            0..usize::MAX,
            record,
            true,
        )
        .unwrap();
    }
    let titles: Vec<Arc<[u8]>> = vec![Arc::from(&b"db title"[..]); 3];
    let subjects = XmlSubjects::Database {
        ordinals: &[3, 7, 9],
        oids: crate::seqdb::OidMap::unrestricted(),
        titles: XmlTitles::Shared(&titles),
        taxids: &[],
        taxonomy: &[],
        length: &|_| 200,
        parsed: &parsed,
        parsed_taxonomy: &[],
        loads: &loads,
        found: FoundHits {
            query_bioseqs: seen.numbered_from(0),
            protein: true,
        },
    };
    let mut cache = SubjectNameCache::new(&subjects);
    // Found by the Seq-align id itself: the query's id, accession without the version, title and
    // length.
    let (names, length) = cache.hit(Some(0), 0, "BLASTP").unwrap();
    assert_eq!(
        (
            &names.id[..],
            &names.accession[..],
            &names.title[..],
            length
        ),
        (
            &b"gb|AAQ00001.1|"[..],
            &b"AAQ00001"[..],
            &b"query one"[..],
            148
        )
    );
    assert_eq!(names.descriptions.len(), 1);
    assert_eq!(&names.descriptions[0].id[..], b"gb|AAQ00001.1|");
    assert_eq!(&names.descriptions[0].accession[..], b"AAQ00001");
    assert_eq!(
        names.descriptions[0].title.as_deref(),
        Some(&b"query one"[..])
    );
    // Found weakly (the exact rule of the pair holds): the query's, not the database's, with the
    // accession without the version (row `db.x72c.ps.weak_unver.p1d.f5`: `Hit_accession`).
    let (names, length) = cache.hit(Some(1), 1, "BLASTP").unwrap();
    assert_eq!(
        (
            &names.id[..],
            &names.accession[..],
            &names.title[..],
            length
        ),
        (
            &b"gb|AAQ00002.1|"[..],
            &b"AAQ00002"[..],
            &b"query two"[..],
            150
        )
    );
    // A call's other query, and a sequence that no scope finds a query for, show the sequence's
    // own; so does a report made after the queries were dropped.
    for (query, s_idx) in [(Some(1), 0), (Some(0), 1), (Some(0), 2), (Some(2), 0)] {
        let (names, length) = cache.hit(query, s_idx, "BLASTP").unwrap();
        assert_eq!(
            (&names.title[..], length),
            (&b"db title"[..], 200),
            "{query:?} {s_idx}"
        );
    }
    let (names, length) = cache.hit(None, 0, "BLASTP").unwrap();
    assert_eq!((&names.title[..], length), (&b"db title"[..], 200));
}

// Line RG-XT item X7-6 (step 2): the `Hit` of a `-subject` record whose Seq-align id NCBI's scope
// finds as a query has the query Bioseq's names and length (`XmlSubjects::found` by the subject
// index as the ordinal, as a database sequence's by its ordinal id); another record, another
// query's report, a report made after NCBI dropped the queries and a search without a find (every
// caller today: the default) show the record's own.
#[test]
fn the_hit_of_a_found_subject_record_has_the_query_bioseqs_names() {
    use crate::report::query_bioseq::{FoundShown, QueryRecordRef};
    let records = [
        FastaRecord::new("Subject_1".to_string(), b"one", b"ACGT"),
        FastaRecord::new("Subject_2".to_string(), b"two", b"ACGTAC"),
    ];
    let length = |s_idx: usize| [4, 6][s_idx];
    let own = XmlSubjects::Records {
        records: &records,
        length: &length,
        protein: false,
        found: Default::default(),
    };
    assert!(own.found(0, 1).is_none());
    let mut own_cache = SubjectNameCache::new(&own);
    let own_names = |cache: &mut SubjectNameCache<'_, '_>, s_idx: usize| {
        let (names, length) = cache.hit(Some(0), s_idx, "BLASTN").unwrap();
        (names.id.clone(), names.title.clone(), length)
    };
    let (own_one, own_two) = (own_names(&mut own_cache, 0), own_names(&mut own_cache, 1));
    assert_eq!((&own_two.1[..], own_two.2), (&b"two"[..], 6));

    let mut seen = FoundShown::default();
    seen.note_generated(
        (0, 1),
        Some(QueryRecordRef {
            believed: None,
            local_id: "Query_1",
            title: b"query title",
            length: 148,
            letters: b"ACGT",
        }),
        false,
    );
    let found = XmlSubjects::Records {
        records: &records,
        length: &length,
        protein: false,
        found: FoundHits {
            query_bioseqs: seen.numbered_from(0),
            protein: false,
        },
    };
    assert!(std::ptr::eq(
        found.found(0, 1).unwrap(),
        seen.of(0, 1).unwrap()
    ));
    let mut cache = SubjectNameCache::new(&found);
    let (names, length) = cache.hit(Some(0), 1, "BLASTN").unwrap();
    assert_eq!(
        (&names.id[..], &names.title[..], length),
        (&b"Query_1"[..], &b"query title"[..], 148)
    );
    // Another record, another query, a report without the queries: the record's own.
    assert_eq!(own_names(&mut cache, 0), own_one);
    let (names, length) = cache.hit(Some(1), 1, "BLASTN").unwrap();
    assert_eq!(
        (&names.id, &names.title, length),
        (&own_two.0, &own_two.1, own_two.2)
    );
    let (names, length) = cache.hit(None, 1, "BLASTN").unwrap();
    assert_eq!(
        (&names.id, &names.title, length),
        (&own_two.0, &own_two.1, own_two.2)
    );
}
