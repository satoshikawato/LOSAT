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
    assert_eq!(held.lookup_throws(), Some(&exception));
    assert_eq!(held.id, b"gb|AAA00001.1|");
    assert_eq!(held.title, b"Unknown");
    assert_eq!(held.accession, b"Unknown");
    assert!(!held.defline_thrown);
    let hit = crate::report::blast_xml::XmlHit::of(held, 10);
    assert_eq!(hit.lookup_throws, Some(&exception));
    let named = cache.get(1, "BLASTP").unwrap().names().unwrap();
    assert!(named.lookup_throws().is_none());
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
        Ok(HitNames::Names(names)) if names.lookup_throws().is_none()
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
    assert!(dual_names.lookup_throws().is_none());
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

// Line DBID seqrank-junk (probes s5/fmt q5 and x5): blast_formatter's outfmt 5 `Hit` makes its
// names with the run's settled rank before the report and reads the run's rank where it writes
// the `Hit` (`SubjectNames::read_at_hit`): the run's first read of an unreadable value fails
// there, the `Hit` is NCBI's `catch`'s (the Seq-align id, `Unknown`, `Unknown`, `Hit_len` 0) and
// the failure is posted; a later read gives the names. A subject whose ids rank no `gi` reads
// nothing, nor does a walk that throws at a line without a Seq-id before it ranks a `gi`.
#[test]
fn an_outfmt_5_hits_failed_rank_read_gives_the_catch_names_and_the_failure() {
    use crate::seqid::rank::{enter, GiRank, RankError, RunRank};
    use crate::seqid::{BlastDefline, DeflineSet, ParsedSeqId};
    let gb = |accession: &str| {
        ParsedSeqId::Genbank(crate::seqid::model::TextseqId {
            accession: Some(accession.as_bytes().to_vec()),
            version: Some(1),
            ..Default::default()
        })
    };
    let line = |ids: Vec<ParsedSeqId>, title: &str| BlastDefline {
        title: Some(title.as_bytes().to_vec()),
        ids,
        ..Default::default()
    };
    let loaded = |deflines: Vec<BlastDefline>| {
        let id = deflines
            .iter()
            .flat_map(|l| &l.ids)
            .next()
            .cloned()
            .unwrap();
        ParsedSubject::of_seq_align_id(
            DeflineSet {
                deflines,
                utf8: false,
            },
            Some(&id),
        )
        .unwrap()
    };
    let gi = ParsedSeqId::Gi(777);
    let ranked = loaded(vec![line(vec![gi.clone(), gb("A00001")], "a")]);
    // A run whose reads cannot fail (NCBI's default here) makes no `catch`'s names (review 2 S4).
    assert!(SubjectNames::of_parsed(&ranked, &[]).hit_read().is_none());
    let junk = crate::ncbi_str::string_to_int(b"junk", 0).unwrap_err();
    let prefer = GiRank::unreadable(
        "SEQ_ID_PREFER_ACCESSION_OVER_GI",
        "PreferAccessionOverGi",
        junk,
        GiRank::Default,
    );
    let GiRank::Unreadable(param) = prefer else {
        panic!("an unreadable rank");
    };
    let _run = enter(RunRank::new(prefer));
    let made = SubjectNames::of_parsed(&ranked, &[]);
    assert_eq!(made.id, b"gi|777|gb|A00001.1|");
    assert!(made.hit_read().is_some());
    let accession_only = SubjectNames::of_parsed(&loaded(vec![line(vec![gb("A00001")], "a")]), &[]);
    assert!(accession_only.hit_read().is_none());
    // The walk ranks the first line's `gi`, then throws at the line without a Seq-id: a read,
    // and the `catch`'s names either way.
    let ranked_then_thrown = loaded(vec![
        line(vec![gi.clone(), gb("A00001")], "a"),
        line(vec![], "b"),
    ]);
    assert!(ranked_then_thrown.xml_hit().0.is_none());
    assert!(SubjectNames::of_parsed(&ranked_then_thrown, &[])
        .hit_read()
        .is_some());
    // The walk throws at the line without a Seq-id before the line with the `gi`: no read.
    let thrown_first = loaded(vec![
        line(vec![gb("A00001")], "a"),
        line(vec![], "b"),
        line(vec![gi.clone()], "c"),
    ]);
    let (hit, printed) = thrown_first.xml_hit();
    assert!(hit.is_none());
    assert_eq!(printed, crate::seqid::rank::PrintedRank::none());
    let (caught, failed) = made.read_at_hit();
    assert_eq!(failed, Some(RankError(param)));
    assert_eq!(caught.id, ranked.alignment_fasta());
    assert_eq!(
        (&caught.title[..], &caught.accession[..]),
        (&b"Unknown"[..], &b"Unknown"[..])
    );
    assert!(caught.defline_thrown);
    let (names, failed) = made.read_at_hit();
    assert!(std::ptr::eq(names, &made) && failed.is_none());
}

// Line DBID item seqrank-junk, E5e (blastxml2_format.cpp:363-417): XML2's and JSON's `Hit` reads
// the run's rank where it makes the `HitDescr` of the first line that ranks a `gi`
// (`SubjectNames::xml2_read_at_hit`): the run's first read of an unreadable value fails there, the
// lines before it keep their `HitDescr`, the `catch`'s (the Seq-align id alone) follows, and the
// failure is posted; a later read gives every line's. A walk that throws at a line without a
// Seq-id before that line reads nothing.
#[test]
fn an_xml2_hits_failed_rank_read_keeps_the_earlier_descriptions_and_the_catchs() {
    use crate::seqid::rank::{enter, GiRank, RankError, RunRank};
    use crate::seqid::{BlastDefline, DeflineSet, ParsedSeqId};
    let gb = |accession: &str| {
        ParsedSeqId::Genbank(crate::seqid::model::TextseqId {
            accession: Some(accession.as_bytes().to_vec()),
            version: Some(1),
            ..Default::default()
        })
    };
    let line = |ids: Vec<ParsedSeqId>, title: &str| BlastDefline {
        title: Some(title.as_bytes().to_vec()),
        ids,
        ..Default::default()
    };
    let loaded = |deflines: Vec<BlastDefline>| {
        let id = deflines
            .iter()
            .flat_map(|l| &l.ids)
            .next()
            .cloned()
            .unwrap();
        ParsedSubject::of_seq_align_id(
            DeflineSet {
                deflines,
                utf8: false,
            },
            Some(&id),
        )
        .unwrap()
    };
    let subject = loaded(vec![
        line(vec![gb("A00001")], "a"),
        line(vec![ParsedSeqId::Gi(777), gb("A00002")], "b"),
    ]);
    assert!(SubjectNames::of_parsed(&subject, &[]).hit_read().is_none());
    let junk = crate::ncbi_str::string_to_int(b"junk", 0).unwrap_err();
    let prefer = GiRank::unreadable(
        "SEQ_ID_PREFER_ACCESSION_OVER_GI",
        "PreferAccessionOverGi",
        junk,
        GiRank::Default,
    );
    let GiRank::Unreadable(param) = prefer else {
        panic!("an unreadable rank");
    };
    let _run = enter(RunRank::new(prefer));
    let made = SubjectNames::of_parsed(&subject, &[]);
    assert_eq!(made.descriptions.len(), 2);
    assert_eq!(
        made.hit_read().and_then(|read| read.xml2).map(|at| at.0),
        Some(1)
    );
    let thrown_first = loaded(vec![
        line(vec![gb("A00001")], "a"),
        line(vec![], "b"),
        line(vec![ParsedSeqId::Gi(777)], "c"),
    ]);
    let thrown = SubjectNames::of_parsed(&thrown_first, &[]);
    assert!(thrown.hit_read().and_then(|read| read.xml2).is_none());
    let (unread, failed) = thrown.xml2_read_at_hit();
    assert!(failed.is_none() && std::ptr::eq(&*unread, &thrown));
    let (caught, failed) = made.xml2_read_at_hit();
    assert_eq!(failed, Some(RankError(param)));
    assert_eq!(caught.descriptions.len(), 2);
    assert_eq!(caught.descriptions[0].id, made.descriptions[0].id);
    assert_eq!(caught.descriptions[1].id, subject.alignment_fasta());
    assert!(caught.descriptions[1].accession.is_empty() && caught.descriptions[1].title.is_none());
    assert_eq!(caught.id, made.id);
    let (names, failed) = made.xml2_read_at_hit();
    assert!(failed.is_none() && std::ptr::eq(&*names, &made));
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

// Line DBID item seqrank-junk: a record shown as a Bioseq of its ids (a `-parse_deflines`
// record, a blast_formatter request's Bioseq) is made with the run's settled rank and read
// nothing; each document's writing of the `Hit` ranks its ids (`HitRead`), so the run's first
// read of an unreadable value fails there and gives the `catch`'s names (the Seq-align id), and a
// later read the names. A record whose ids hold no `gi` reads nothing.
#[test]
fn a_bioseq_record_s_hit_reads_the_run_s_rank_where_a_document_writes_it() {
    use crate::blastinput::fasta_reader::believed::BelievedIds;
    use crate::seqid::rank::{enter, GiRank, RunRank};
    // Read before the run: the reading of a record ranks its ids at input.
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
    let (gi, local) = (
        believed("gi|123|lcl|Subject_1"),
        believed("ref|NP_000001.1|lcl|Subject_3"),
    );
    // No `catch`'s names where no read of the run can fail (review 2 S4).
    assert!(
        SubjectNames::of_believed(&gi, b"myword rest of title", true)
            .unwrap()
            .hit_read()
            .is_none()
    );
    let junk = crate::ncbi_str::string_to_int(b"junk", 0).unwrap_err();
    let unreadable = GiRank::unreadable(
        "SEQ_ID_PREFER_ACCESSION_OVER_GI",
        "PreferAccessionOverGi",
        junk,
        GiRank::Default,
    );
    let _run = enter(RunRank::new(unreadable));
    let title = b"myword rest of title";
    let names = SubjectNames::of_believed(&gi, title, true).unwrap();
    assert_eq!(names.id, b"gi|123|myword".to_vec());
    assert_eq!(names.accession, b"Subject_1".to_vec());
    assert!(names.hit_read().is_some());
    assert!(SubjectNames::of_believed(&local, b"w3 three", true)
        .unwrap()
        .hit_read()
        .is_none());
    let (shown, failed) = names.read_at_hit();
    assert!(failed.is_some());
    let caught = ParsedSubject::of_record(&gi, title).alignment_fasta();
    assert_eq!(shown.id, caught);
    assert_eq!(shown.descriptions.len(), 1);
    assert_eq!(shown.descriptions[0].id, caught);
    let (shown, failed) = names.xml2_read_at_hit();
    assert!(failed.is_none());
    assert_eq!(shown.descriptions[0].id, b"gi|123|myword".to_vec());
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
