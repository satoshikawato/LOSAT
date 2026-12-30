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
    assert!(HitNames::of(&loads, 1, parsed[1].as_deref(), None, "BLASTP", refused).is_err());
    assert!(matches!(
        HitNames::of(&loads, 2, parsed[2].as_deref(), None, "BLASTP", refused),
        Ok(HitNames::Unread)
    ));
    assert!(HitNames::of(&loads, 0, None, None, "BLASTP", refused).is_err());
    // Where the run writes another format, every subject is loaded and named.
    let every = HitLoads::of(
        crate::report::db_subject::LoadsBefore::none(),
        None,
        [(true, vec![Some(0), Some(2)])],
        |rank: usize| parsed[rank].as_deref(),
        |_, _| 0,
    );
    assert!(matches!(
        HitNames::of(&every, 0, parsed[0].as_deref(), None, "BLASTP", || {
            subjects.names(0, "BLASTP")
        }),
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
    let dual_names =
        SubjectNames::of_thrown(&dual, dual.lookup_throws().unwrap(), None, "BLASTP").unwrap();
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

// Copies of one database record are one `Hit`; two sequences whose ids match are two, of a database
// and of `-subject` with `-parse_deflines` (NCBI: one, PD-LOSAT-NCBI-DEFECTS).
#[test]
fn copies_share_a_hit_and_two_sequences_whose_ids_match_do_not() {
    use crate::blastinput::fasta_reader::{FastaInputSource, ReaderConfig};
    use crate::report::db_subject::{joined_in_reports, subjects_of_test_db, HitLoads};
    let titles: Vec<Arc<[u8]>> = vec![Arc::from(&b"t"[..]); 4];
    let loads = HitLoads::default();
    for (db, second, one) in [("psort_ab", 3, true), ("psort_m2", 2, false)] {
        let parsed = subjects_of_test_db(db);
        let subjects = XmlSubjects::Database {
            ordinals: &[0, 1, 2, 3],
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
        assert_eq!(subjects.joins(0, second), one, "{db}");
        assert_eq!(subjects.joins(second, 0), one, "{db}");
    }
    let config = ReaderConfig::subject("BLASTP", true, false).with_parse_deflines(true);
    let fasta = b">gb|JHT00001| a\nKLMNPQ\n>gb|JHT00001.1| b\nKLMNPQ\n";
    let mut source = FastaInputSource::from_bytes(fasta, config);
    let records: Vec<FastaRecord> = (0..2)
        .map(|_| source.next_sequence(&mut |_| Ok(())).expect("a record"))
        .collect();
    let id = |at: usize| &records[at].believed().unwrap().best;
    assert!(joined_in_reports(id(0), id(1)));
    let subjects = XmlSubjects::Records {
        records: &records,
        length: &|_| 6,
        protein: true,
        found: Default::default(),
    };
    assert!(!subjects.joins(0, 1) && !subjects.joins(1, 0));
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

// Line PS, PS15b-7 (the arrival's scope finds a query): the names of a `Hit` that NCBI's scope
// answers with a query's Bioseq (`SubjectNames::of_found_query`): one `HitDescr` of the query's
// ids and title, with the accession of a best id that is not local and without one for a local
// best id; the `catch`'s names of the Seq-align id where `GenerateDefline` throws.
#[test]
fn a_found_query_s_names_have_one_hit_descr_with_the_accession_of_a_best_id_that_is_not_local() {
    use crate::blastinput::fasta_reader::believed::BelievedIds;
    let believed = |text: &str| {
        BelievedIds::new(
            crate::seqid::parse::parse_ids(text.as_bytes(), 0, &mut |_| {})
                .unwrap()
                .into_iter()
                .flatten()
                .collect(),
            crate::report::archive::bioseq::SeqLocStrand::Unknown,
        )
    };
    let query = |believed, title: &'static [u8]| crate::report::query_bioseq::QueryRecordRef {
        believed,
        local_id: "Query_1",
        title,
        length: 5,
        letters: b"MKVLA",
        source: None,
    };
    let accessioned = believed("ref|NP_000001.1|");
    let names = SubjectNames::of_found_query(
        query(Some(&accessioned), b"protein one"),
        true,
        b"ref|NP_000001.1|".to_vec(),
    )
    .unwrap();
    assert_eq!(names.descriptions.len(), 1);
    assert!(!names.accession.is_empty());
    assert_eq!(names.descriptions[0].accession, names.accession);
    assert_eq!(names.descriptions[0].id, names.id);
    let local = believed("lcl|myquery");
    let names = SubjectNames::of_found_query(
        query(Some(&local), b"protein one"),
        true,
        b"lcl|myquery".to_vec(),
    )
    .unwrap();
    assert_eq!(names.descriptions.len(), 1);
    // The `HitDescr` has no accession; the names' own one (the label of the best id, outfmt 5's
    // `Hit_accession`) is not written where a `HitDescr` is.
    assert!(names.descriptions[0].accession.is_empty());
    assert_eq!(names.accession, b"myquery");
    assert_eq!(names.descriptions[0].id, names.id);
    let names =
        SubjectNames::of_found_query(query(None, b"q9 a\x81b z"), true, b"lcl|Query_1".to_vec())
            .unwrap();
    assert!(names.defline_thrown);
    assert_eq!(names.descriptions.len(), 1);
    assert_eq!(names.descriptions[0].id, b"lcl|Query_1".to_vec());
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

// Line PS item PS15b-7 (review r2-A S-r2A-2): the names that a held XML2 or JSON report keeps
// until NCBI makes it (`HitNames::xml2_kept`) drop outfmt 5's `id`, `title` and `accession` where
// the writer writes the `HitDescr` list in their place (a subject with parsed Seq-ids), and keep
// them where it writes them (no list: a record shown as one without parsed Seq-ids); a `Hit` that
// no report loads keeps nothing.
#[test]
fn a_held_hit_keeps_only_the_names_that_xml2_and_json_write() {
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
        HitNames::Names(Box::new(
            SubjectNames::of_believed(&believed, title, true).unwrap(),
        ))
    };
    let listed = names("ref|NP_000001.1|lcl|Subject_3", b"w3 three").xml2_kept();
    let kept = listed.names().unwrap();
    assert!(kept.id.is_empty() && kept.title.is_empty() && kept.accession.is_empty());
    assert_eq!(kept.descriptions.len(), 1);
    assert_eq!(kept.descriptions[0].accession, b"NP_000001".to_vec());
    let record = SubjectNames::of_record(b"Subject_1", b"myword rest of title", true).unwrap();
    assert!(record.descriptions.is_empty());
    let (id, accession) = (record.id.clone(), record.accession.clone());
    let unlisted = HitNames::Names(Box::new(record)).xml2_kept();
    let kept = unlisted.names().unwrap();
    assert_eq!(kept.id, id);
    assert_eq!(kept.accession, accession);
    assert!(!kept.title.is_empty() && kept.descriptions.is_empty());
    assert!(matches!(HitNames::Unread.xml2_kept(), HitNames::Unread));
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
        source: None,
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
            source: None,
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

/// The protein database `name` of `tests/db_search/pdbchain` (`make_pdbchain.py`).
fn pdbchain(name: &str) -> crate::seqdb::SeqDb {
    let path = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/db_search/pdbchain")
        .join(name);
    crate::seqdb::SeqDb::open(path.to_str().unwrap(), crate::seqdb::SeqType::Protein).unwrap()
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:412-417
// NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:252-256
// Line PS item PS-FQB-O3, rows `db.fqb.o3.dl.dom.it1.15` and `db.fqb.o3.dl.doms.it1.15` (NCBI
// BLAST+ 2.17.0, deltablast `-show_domain_hits -db pdbdual`): in the report of the dropped query
// `pdb|1AB1|A`, the `Hit` of `pdbdual`'s dual record (OID 1, 220 long, whose load throws) is the
// catch form with `len` 220 with the domain database `pdbdualdom` and 200 with `pdbdualdoms`,
// whose dual record is cut to 200 letters: `sequence::GetLength` asks the domain loader first.
// The catch's names that `make_dropped` makes carry the length of the domain database's sequence
// that its lookup gives for the Seq-align id (`given_length`, which the `Hit` writes in place of
// the record's own, `XmlHit::of`); without a domain database, none (the record's own 220).
#[test]
fn a_dropped_querys_caught_hit_has_the_length_that_the_domain_database_gives() {
    use crate::report::db_subject::HitLoads;
    use crate::report::query_bioseq::DroppedQuery;
    let dual_db = pdbchain("pdbdual");
    let set = crate::algorithm::common::database::bioseq_lines(&dual_db, 1).unwrap();
    let parsed = vec![Some(Arc::new(ParsedSubject::new(set).unwrap()))];
    let loads = HitLoads::default();
    let titles: Vec<Arc<[u8]>> = vec![Arc::from(&b"dual"[..])];
    let subjects = XmlSubjects::Database {
        ordinals: &[1],
        oids: crate::seqdb::OidMap::unrestricted(),
        titles: XmlTitles::Shared(&titles),
        taxids: &[],
        taxonomy: &[],
        length: &|_| 220,
        parsed: &parsed,
        parsed_taxonomy: &[],
        loads: &loads,
        found: Default::default(),
    };
    let query_id = crate::seqid::parse::parse_ids(b"pdb|1AB1|A", 0, &mut |_| {})
        .unwrap()
        .into_iter()
        .flatten()
        .next()
        .unwrap();
    let query = DroppedQuery::new(&query_id, None, None);
    for (domain, given_length) in [
        (Some("pdbdualdom"), Some(220)),
        (Some("pdbdualdoms"), Some(200)),
        (None, None),
    ] {
        let domain_db = domain.map(pdbchain);
        let mut cache = SubjectNameCache::new(&subjects).with_caught_domain(domain_db.as_ref());
        cache.make_dropped(Some(&query), 0, "DELTABLAST").unwrap();
        let (names, length) = cache.held(None, Some(&query), 0).unwrap();
        let names = names.names().unwrap();
        assert!(names.unloaded, "{domain:?}");
        assert_eq!(names.id, b"pdb|1AB1|A", "{domain:?}");
        assert_eq!(names.given_length, given_length, "{domain:?}");
        assert_eq!(length, 220, "{domain:?}");
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:412-417
// NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:252-256
// Line PS item PS-FQB-O3, rows `db.fqb.o3.dl.domn.pf0.it1.15` and `.16` (NCBI BLAST+ 2.17.0,
// deltablast `-show_domain_hits -db pdbdual -rpsdb pdbdualdomn` with the prefetch off): the `Hit`
// of `pdbdual`'s dual record (OID 1, 220 long), whose own load throws, is the catch form with
// `len` 200, that of the domain database's sequence that its lookup gives for `pdb|1AB1|A`
// (`sequence::GetLength` asks the domain loader first, whether that loader keeps the sequence or
// not). The catch's names of such a `Hit` (`SubjectNames::of_thrown`, and those that the cache
// makes for a subject whose load throws, `HitNames::of`) carry the length of the domain
// database's sequence, which the `Hit` writes in place of the record's own (`XmlHit::of`): 220
// with `pdbdualdom`, 200 with `pdbdualdoms` (whose dual record is cut to 200 letters); without a
// domain database, none (the record's own 220).
#[test]
fn a_hit_whose_own_load_throws_has_the_length_that_the_domain_database_gives() {
    use crate::report::db_subject::{AfterThrow, HitLoad, HitLoads, LoadsBefore, RunThrow};
    let dual_db = pdbchain("pdbdual");
    let set = crate::algorithm::common::database::bioseq_lines(&dual_db, 1).unwrap();
    let parsed = vec![Some(Arc::new(ParsedSubject::new(set).unwrap()))];
    let dual = parsed[0].as_deref().unwrap();
    assert!(dual.bioseq_load_throws());
    // The report of outfmt 15 or 16 (`FormatThrow::of_outfmt`): the `Hit` throws, and the report
    // goes on.
    let loads = HitLoads::of(
        LoadsBefore::none(),
        Some(RunThrow {
            bioseq_after: AfterThrow::WritesHit,
            ..RunThrow::every_row(AfterThrow::EndsReport)
        }),
        [(true, vec![Some(0)])],
        |rank: usize| parsed[rank].as_deref(),
        |_, _| 0,
    );
    assert_eq!(loads.load(0), HitLoad::Throws);
    assert!(loads.thrown(0).is_some() && !loads.stops_report(0));
    let titles: Vec<Arc<[u8]>> = vec![Arc::from(&b"dual"[..])];
    let subjects = XmlSubjects::Database {
        ordinals: &[1],
        oids: crate::seqdb::OidMap::unrestricted(),
        titles: XmlTitles::Shared(&titles),
        taxids: &[],
        taxonomy: &[],
        length: &|_| 220,
        parsed: &parsed,
        parsed_taxonomy: &[],
        loads: &loads,
        found: Default::default(),
    };
    for (domain, given_length) in [
        (Some("pdbdualdom"), Some(220)),
        (Some("pdbdualdoms"), Some(200)),
        (None, None),
    ] {
        let domain_db = domain.map(pdbchain);
        let caught = domain_db.as_ref();
        // The names that the `catch` makes.
        let caught_length = crate::report::query_bioseq::CaughtLength::of(caught);
        let names = SubjectNames::of_thrown(
            dual,
            dual.lookup_throws().unwrap(),
            Some(&caught_length),
            "DELTABLAST",
        )
        .unwrap();
        assert!(
            names.unloaded && names.lookup_throws.is_none(),
            "{domain:?}"
        );
        assert_eq!(names.given_length, given_length, "{domain:?}");
        // The `Hit` that the report writes, by the cache's domain database.
        let mut cache = SubjectNameCache::new(&subjects).with_caught_domain(caught);
        let (names, length) = cache.hit(None, 0, "DELTABLAST").unwrap();
        assert!(
            names.unloaded && names.lookup_throws.is_none(),
            "{domain:?}"
        );
        assert_eq!(names.id, b"pdb|1AB1|A", "{domain:?}");
        assert_eq!(names.given_length, given_length, "{domain:?}");
        assert_eq!(length, 220, "{domain:?}");
        assert_eq!(
            crate::report::blast_xml::XmlHit::of(names, length).len as usize,
            given_length.unwrap_or(220),
            "{domain:?}"
        );
    }
}
