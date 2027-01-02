use super::*;

// Line DBID pfoff-1 (DECISIONS 62; review 1, M1): the `Hit` of a database sequence whose load
// throws has the names of NCBI's outfmt 5 `catch` (the Seq-align id's FASTA form, `Unknown`) with
// the lookup's exception, which each document's writer writes or raises (`XmlHit::lookup_throws`);
// a loaded subject is named, and a refusal of its names passes through.
#[test]
fn the_hit_of_a_subject_whose_lookup_throws_has_the_catch_names_and_the_exception() {
    use crate::report::db_subject::{HitLoads, LookupFailure};
    let set = crate::seqid::DeflineSet {
        deflines: vec![crate::seqid::BlastDefline {
            title: Some(b"t".to_vec()),
            ids: vec![crate::seqid::ParsedSeqId::Genbank(
                crate::seqid::model::TextseqId {
                    accession: Some(b"AAA00001".to_vec()),
                    version: Some(1),
                    ..Default::default()
                },
            )],
            ..Default::default()
        }],
        utf8: false,
    };
    let parsed = vec![Some(Arc::new(ParsedSubject::new(set).unwrap()))];
    let failure = LookupFailure::ncbi(crate::seqdb::tax_files::NO_ACCESSION_INFO);
    let exception = failure.exception().unwrap();
    let held = SubjectNames::of_thrown(parsed[0].as_deref().unwrap(), exception.clone());
    assert_eq!(held.lookup_throws.as_ref(), Some(&exception));
    assert_eq!(held.id, b"gb|AAA00001.1|");
    assert_eq!(held.title, b"Unknown");
    assert_eq!(held.accession, b"Unknown");
    assert!(!held.defline_thrown);
    let hit = crate::report::blast_xml::XmlHit::of(&held, 10);
    assert_eq!(hit.lookup_throws, Some(&exception));
    let loads = HitLoads::default();
    let titles: Vec<Arc<[u8]>> = vec![Arc::from(&b"t"[..])];
    let subjects = XmlSubjects::Database {
        ordinals: &[0],
        oids: crate::seqdb::OidMap::unrestricted(),
        titles: SubjectTitles::Shared(&crate::report::subject_titles::SubjectTitle::texts(&titles)),
        taxids: &[],
        taxonomy: &[],
        length: &|_| 10,
        parsed: &parsed,
        parsed_taxonomy: &[],
        loads: &loads,
        found: Default::default(),
    };
    let mut cache = SubjectNameCache::new(&subjects);
    let named = cache.get(0, "BLASTP").unwrap().names().unwrap();
    assert!(named.lookup_throws.is_none());
    assert_eq!(named.title, b"t");
    let refused = || Err(anyhow::anyhow!("refused"));
    assert!(HitNames::of(&loads, 0, parsed[0].as_deref(), refused).is_err());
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
        joins_ids: true,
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
        joins_ids: true,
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

// Line DBID s7v review 1 B1 (NCBI BLAST+ 2.17.0, rows db.x7.s7.v.bp.t2.cov and .bp.t3.cov):
// a later subject joins the hit of the range's FIRST subject, not of the one before it, as
// `gb|X|` matches `gb|X.2|` and `gb|X.1|` while `gb|X.2|` and `gb|X.1|` do not match; an error of
// an item ends the ranges after those read before it.
#[test]
fn a_hit_takes_the_subjects_its_first_subject_joins() {
    // Subjects 0 = gb|X|, 1 = gb|X.2|, 2 = gb|X.1|, 3 = lcl|rnd.
    let joins = |first: usize, later: usize| matches!((first, later), (0, 1) | (0, 2));
    let lists = [Some(0), Some(1), None, Some(2), Some(3), Some(1)];
    assert_eq!(hit_ranges(&lists, |list| *list, joins), [0..4, 4..5, 5..6]);
    let ranges: Vec<_> = super::try_hit_ranges(
        &[Some(0), Some(1), Some(3), Some(9), Some(2)],
        |list| list.filter(|&s| s != 9).map(Some).ok_or("item 3"),
        |&first, &later| Ok(joins(first, later)),
    )
    .collect();
    assert_eq!(ranges, [Ok(0..2), Err("item 3")]);
}

// NCBI compares each id with the `Hit`'s first (`current_id`): 0 (`gb|X|`) matches 1 (`gb|X.1|`)
// and 2 (`gb|X.2|`), which do not match each other.
#[test]
fn a_list_joins_the_hit_whose_first_subject_it_matches() {
    let joins = |a: usize, b: usize| a != b && (a == 0 || b == 0);
    let of = |lists: &[usize]| hit_ranges(lists, |&list| Some(list), joins);
    assert_eq!(of(&[0, 1, 2]), [0..3]);
    assert_eq!(of(&[0, 1, 0, 2]), [0..4]);
    // The first is 1, which 2 does not match, though it matches the one before it.
    assert_eq!(of(&[1, 0, 2]), [0..2, 2..3]);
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
    let missing = HitTaxonomy::NotFound;
    let names = SubjectNames::of_parsed(&titled, &[named("Homo sapiens"), missing.clone()]);
    assert_eq!(names.descriptions.len(), 2);
    assert_eq!(names.descriptions[1].id, titled.alignment_fasta());
    assert_eq!(names.descriptions[1].taxonomy, missing);
    let untitled = subject(None);
    let names = SubjectNames::of_parsed(&untitled, &[named("Homo sapiens"), named("Mus musculus")]);
    assert_eq!(names.descriptions.len(), 3, "untitled lineless line");
    assert!(!names.defline_thrown);
}

// Line PS item PS15b-7 (probe p28, NCBI BLAST+ 2.17.0 with `-subject -parse_deflines`): the XML
// ids of a `-subject` record that holds an `lcl|Subject_` id among other ids put the generated
// title's first word in its place (`GetSeqIdList`), as the tabular formats do; the XML2 accession
// is of the best listed id (none where it is local: the one `HitDescr` has no accession) and the
// outfmt 5 `Hit_accession` of the record's own best id.
#[test]
fn a_subject_record_s_xml_ids_put_the_title_s_first_word_for_an_lcl_subject_id_among_others() {
    use crate::blastinput::fasta_reader::believed::BelievedIds;
    let names = |text: &str, title: &[u8]| {
        let believed = BelievedIds::new(
            crate::seqid::parse::parse_ids(text.as_bytes(), 0, &mut |_| {})
                .unwrap()
                .into_iter()
                .flatten()
                .collect(),
            crate::report::archive::bioseq::SeqLocStrand::Unknown,
        );
        SubjectNames::of_believed(&believed, title, true).unwrap()
    };
    let unaccessioned = |names: &SubjectNames| {
        names.descriptions.len() == 1
            && names.descriptions[0].accession.is_empty()
            && names.descriptions[0].id == names.id
    };
    let one = names("gi|123|lcl|Subject_1", b"myword rest of title");
    assert_eq!(one.id, b"gi|123|myword".to_vec());
    assert_eq!(one.accession, b"Subject_1".to_vec());
    assert!(unaccessioned(&one));
    let two = names("gnl|lcl|Subject_2", b"other words here");
    assert_eq!(two.id, b"other".to_vec());
    assert_eq!(two.accession, b"Subject_2".to_vec());
    assert!(unaccessioned(&two));
    let three = names("ref|NP_000001.1|lcl|Subject_3", b"w3 three");
    assert_eq!(three.id, b"ref|NP_000001.1|".to_vec());
    assert_eq!(three.accession, b"NP_000001".to_vec());
    assert_eq!(three.descriptions.len(), 1);
    assert_eq!(three.descriptions[0].accession, b"NP_000001".to_vec());
    let four = names("gi|124|lcl|Subject_4", b"");
    assert_eq!(four.id, b"gi|124|unnamed".to_vec());
    assert_eq!(four.title, b"unnamed protein product".to_vec());
    assert_eq!(four.accession, b"Subject_4".to_vec());
    assert!(unaccessioned(&four));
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
    let loads = crate::report::db_subject::HitLoads::default();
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
                source: None,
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
        titles: SubjectTitles::Shared(&crate::report::subject_titles::SubjectTitle::texts(&titles)),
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
// query's report, a report made after NCBI dropped the queries and a search without a find (the
// default) show the record's own.
#[test]
fn the_hit_of_a_found_subject_record_has_the_query_bioseqs_names() {
    use crate::report::query_bioseq::{FoundShown, QueryRecordRef};
    let records = [
        FastaRecord::new("Subject_1".to_string(), b"one", b"ACGT"),
        FastaRecord::new("Subject_2".to_string(), b"two", b"ACGTAC"),
    ];
    let length = |s_idx: usize| [4, 6][s_idx];
    let own = XmlSubjects::Records {
        joins_ids: true,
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

    // The Seq-align id of the second record finds query 0 weakly, by its accession.
    let parse = |text: &[u8]| -> Vec<crate::seqid::ParsedSeqId> {
        let ids = crate::seqid::parse::parse_ids(text, 0, &mut |_| {}).unwrap();
        ids.into_iter().flatten().collect()
    };
    let reported = parse(b"gb|AAQ00002|").remove(0);
    let query = crate::blastinput::fasta_reader::believed::BelievedIds::new(
        parse(b"gb|AAQ00002.1|"),
        crate::report::archive::bioseq::SeqLocStrand::Unknown,
    );
    let keys = crate::seqid::relation::ReportedKeys::of(&reported, None);
    let mut seen = FoundShown::default();
    seen.note(
        0,
        1,
        (&keys, &reported),
        0..1,
        0..1,
        |h| {
            (h == 0).then_some(QueryRecordRef {
                believed: Some(&query),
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
    let found = XmlSubjects::Records {
        joins_ids: true,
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
        (&b"gb|AAQ00002.1|"[..], &b"query title"[..], 148)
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

/// Two `-subject` records whose ids match are one `Hit` where the program joins them as NCBI BLAST+
/// 2.17.0 does (`joins_ids`), and two where it shows every hit as its own sequence.
#[test]
fn matching_subject_ids_join_only_where_the_program_joins_them() {
    use crate::blastinput::fasta_reader::{self, ReaderConfig};
    let mut input = fasta_reader::FastaInputSource::from_bytes(
        b">pdb|1ABC|A one\nACGTACGT\n>pdb|1ABC| two\nACGTACGA\n",
        ReaderConfig::subject("TBLASTX", false, false).with_parse_deflines(true),
    );
    let records = fasta_reader::read_subjects(&mut input, None, &mut |_| Ok(())).unwrap();
    for joins_ids in [true, false] {
        let set = XmlSubjects::Records {
            joins_ids,
            records: &records,
            length: &|_| 8,
            protein: false,
            found: Default::default(),
        };
        assert_eq!(set.joins(0, 1), joins_ids);
    }
}
