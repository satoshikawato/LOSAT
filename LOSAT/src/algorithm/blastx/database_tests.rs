use super::*;

fn fixture(name: &str) -> String {
    std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/seqdb/db")
        .join(name)
        .to_str()
        .expect("fixture path is UTF-8")
        .to_string()
}

fn open(name: &str) -> BlastxDatabase {
    BlastxDatabase::open(fixture(name), &ApplicationSettings::default())
        .unwrap_or_else(|error| panic!("{name}: {error:#}"))
}

// DECISIONS 3 Q8 of line DBID: NCBI's choice of the Seq-ids of a database with parsed
// Seq-ids depends on SEQ_ID_PREFER_ACCESSION_OVER_GI and SEQ_ID_AVOID_GI. The refusal comes where
// NCBI makes its formatter (`read_at_formatter`, line D35-E1): the opening reads no header.
#[test]
fn a_seq_id_variable_refuses_a_database_with_parsed_seqids_only() {
    assert!(open("prot_ids_v4").parsed_seqids());
    assert!(!open("prot_v4").parsed_seqids());
    let settings = ApplicationSettings {
        seq_id_rank_variable: Some("SEQ_ID_AVOID_GI"),
        ..ApplicationSettings::default()
    };
    let open_restricted = |name: &str| {
        BlastxDatabase::open_restricted(
            fixture(name).as_bytes(),
            &settings,
            None,
            None,
            &mut crate::report::archive::RunDiagnostics::new(&mut std::io::sink(), None),
            super::super::args::ProgramName::BLASTX,
        )
    };
    let database = open_restricted("prot_ids_v4")
        .expect("the opening of a database with parsed Seq-ids reads no header");
    let Err(error) = database.read_at_formatter() else {
        panic!("a database with parsed Seq-ids was read with SEQ_ID_AVOID_GI")
    };
    assert_eq!(
        format!("{error:#}"),
        "the environment variable SEQ_ID_AVOID_GI, which changes the Seq-ids that NCBI BLAST+ chooses for a database with parsed Seq-ids, is not supported by LOSAT's BLASTX"
    );
    let unparsed = open_restricted("prot_v4")
        .expect("a database without parsed Seq-ids opens with SEQ_ID_AVOID_GI");
    unparsed
        .read_at_formatter()
        .expect("a database without parsed Seq-ids is read with SEQ_ID_AVOID_GI");
    assert!(!unparsed.parsed_seqids());
}

#[test]
fn a_record_of_the_stored_letters_encodes_to_the_searched_bytes() {
    // A record of the stored letters encodes every residue byte 1..=27 back to itself but
    // O (26): the search reads a `-subject` O as X (`subjects::search_residue`), and a
    // database's stored O as it is (`read_encoded`).
    let bytes: Vec<u8> = (1..28).collect();
    let searched: Vec<u8> = bytes
        .iter()
        .map(|&residue| if residue == 26 { 21 } else { residue })
        .collect();
    let record = FastaRecord {
        internal_id: "gnl|BL_ORD_ID|0".into(),
        title: Vec::new(),
        sequence: bytes
            .iter()
            .map(|&residue| NCBISTDAA_TO_AMINOACID[usize::from(residue)])
            .collect(),
        lowercase_masks: Vec::new(),
        source: None,
        around: None,
        skipped: None,
    };
    let records = [record];
    assert_eq!(&*Subjects::Fasta(&records).encoded(0), &searched[..]);
}

/// The fixture database `name` of `tests/db_search`, with the taxonomy database variant
/// `taxdb` of `tests/seqdb/taxdb` (`None`: none) as `BLASTDB`, from the directory `cwd`.
fn open_with_taxdb(name: &str, taxdb: Option<&str>, cwd: &std::path::Path) -> BlastxDatabase {
    use crate::seqdb::alias::SearchPath;
    let tests = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests");
    let taxdb = taxdb.map(|variant| tests.join("seqdb/taxdb").join(variant));
    let search = SearchPath::new(cwd, taxdb.as_deref().map(std::path::Path::as_os_str), None);
    let path = tests.join("db_search").join(name);
    let db = SeqDb::open_in(path.to_str().unwrap().as_bytes(), SeqType::Protein, &search).unwrap();
    BlastxDatabase {
        formatter_reads: shared::FormatterReads::filled(false, db.statistics().unwrap()),
        db,
        name: name.as_bytes().to_vec(),
        taxdb: shared::TaxdbRun::default(),
        program: "BLASTX",
    }
}

/// The results of a query batch of one query whose hit lists name the sequences `lists` by
/// ordinal id, each with one HSP of the score given (0: no Seq-align in a gapped search).
fn one_query(lists: &[(usize, i32)]) -> Vec<BatchResults> {
    use super::super::preliminary::PreliminaryHsp;
    use super::super::results::{Hsp, HspList};
    let query = FastaRecord {
        internal_id: "Query_1".into(),
        title: Vec::new(),
        sequence: b"ACGTACGTACGTACGTACGTACGTACGTAC".to_vec(),
        lowercase_masks: Vec::new(),
        source: None,
        around: None,
        skipped: None,
    };
    let hsp = |score: i32| Hsp {
        hsp: PreliminaryHsp {
            context: 0,
            frame: 1,
            score,
            q_start: 0,
            q_end: 3,
            q_gapped_start: 0,
            s_start: 0,
            s_end: 1,
            s_gapped_start: 0,
        },
        num: 1,
        evalue: 1e-9,
        bit_score: 50.0,
        identity: 1,
        positive: 1,
        edit_script: Vec::new(),
        composition_method: 0,
        query_left_out: 0,
    };
    vec![BatchResults {
        query_ordinal: 0,
        in_report_order: false,
        queries: vec![lists
            .iter()
            .map(|&(oid, score)| HspList {
                query_index: 0,
                oid,
                hsps: vec![hsp(score)],
                best_evalue: 1e-9,
            })
            .collect()],
        prepared: super::super::query_setup::prepare_queries(
            &[query],
            &super::super::stage_c_tests::options(),
        )
        .unwrap(),
        parameters: Vec::new(),
        search_skipped: false,
        request_space: None,
        unlisted: Vec::new(),
        unlisted_subject_row_throws: false,
        shown: Vec::new(),
        gapped_k: None,
        fetched_utf8: None,
    }]
}

// Line RG D1a-4 (fix round 7, review F N2): the one owner of the formatter's cut of a query's
// lists, which every report that NCBI cuts reads (`BatchResults::shown_lists`) and the loads
// of `ReportedSubjects::for_batch`: `shown` (RPSTBLASTN's count over several volumes, which
// joins following lists of one Seq-align id) wins over the cut, the cut keeps at most the
// lists there are, and `usize::MAX` (every other search) keeps every list.
#[test]
fn the_cut_of_a_querys_lists_reads_shown_before_the_cut() {
    let mut batches = one_query(&[(0, 90), (1, 80), (2, 70), (3, 60)]);
    let batch = &mut batches[0];
    let oids = |lists: &[super::super::results::HspList]| {
        lists.iter().map(|list| list.oid).collect::<Vec<_>>()
    };
    assert_eq!(oids(batch.cut_lists(0, usize::MAX)), [0, 1, 2, 3]);
    assert_eq!(oids(batch.cut_lists(0, 2)), [0, 1]);
    assert_eq!(oids(batch.cut_lists(0, 9)), [0, 1, 2, 3]);
    assert!(batch.cut_lists(0, 0).is_empty());
    batch.shown = vec![3];
    assert_eq!(oids(batch.cut_lists(0, 2)), [0, 1, 2]);
    assert_eq!(oids(batch.cut_lists(0, usize::MAX)), [0, 1, 2]);
    batch.shown = vec![9];
    assert_eq!(oids(batch.cut_lists(0, 2)), [0, 1, 2, 3]);
}

/// The run's scopes `span` of the query batches `batches`, one query each, whose Seq-id
/// `-parse_deflines` reads.
fn scopes_of_queries(
    span: crate::blastinput::query_batch::QueryScopeSpan,
    batches: &[&str],
) -> crate::blastinput::query_batch::QueryScopes {
    use crate::blastinput::fasta_reader::{read_all, FastaInputSource, ReaderConfig};
    let mut scopes = crate::blastinput::query_batch::QueryScopes::new(span, "BLASTX");
    for (first, id) in batches.iter().enumerate() {
        let config = ReaderConfig::query("BLASTX", false, false).with_parse_deflines(true);
        let fasta = format!(">{id} q\n{}\n", "ACGT".repeat(15));
        let mut source = FastaInputSource::from_bytes(fasta.as_bytes(), config);
        let records = read_all(&mut source, &mut |_| Ok(())).unwrap();
        scopes.add_batch(&records, &[false], first).unwrap();
    }
    scopes
}

/// `ref|<accession>|` with its version, if any.
fn refseq(accession: &str, version: Option<i32>) -> crate::seqid::model::ParsedSeqId {
    crate::seqid::model::ParsedSeqId::Other(crate::seqid::model::TextseqId {
        accession: Some(accession.into()),
        version,
        ..Default::default()
    })
}

/// `BatchTitles::refuse_ids_of_queries` of the batch of the run's query `first`, which reports
/// `ref|XX_000001.1|` (ordinal id 0) and `past` (1; each with a tax id), whose formatter keeps
/// `cut` lists (`every_list`: its reports read all the same): whether nothing is refused, the
/// sequences that no report reads and those of them that NCBI does not load.
fn checked_past_cut(
    database: &BlastxDatabase,
    scopes: &crate::blastinput::query_batch::QueryScopes,
    (first, prefetched): (usize, bool),
    (cut, every_list): (usize, bool),
    past: crate::seqid::model::ParsedSeqId,
) -> (
    bool,
    std::collections::BTreeSet<usize>,
    std::collections::BTreeSet<u32>,
) {
    use crate::seqid::defline_set::{BlastDefline, DeflineSet};
    let subject = |id| {
        let line = BlastDefline {
            title: Some(b"t".to_vec()),
            ids: vec![id],
            taxid: Some(9606),
            ..BlastDefline::default()
        };
        let set = DeflineSet {
            deflines: vec![line],
            utf8: false,
        };
        Arc::new(ParsedSubject::new(set).unwrap())
    };
    let titles = BatchTitles {
        listed: (0..2)
            .map(|oid| (oid, Some(Arc::from(&b"t"[..]))))
            .collect(),
        parsed: [
            (0, subject(refseq("XX_000001", Some(1)))),
            (1, subject(past)),
        ]
        .into(),
        sources: BTreeMap::new(),
        subjects: vec![0, 1],
        utf8: None,
        held: Vec::new(),
    };
    let mut batches = one_query(&[(0, 90), (1, 80)]);
    let shown = titles.cut_to_shown(database, &mut batches, (cut, every_list));
    let mut finds = BatchFinds::of_batch(first, 1);
    let run = crate::report::query_bioseq::SeenRun {
        can_show: false,
        known: 0..usize::MAX,
        record: &|_| None,
        skipped: &crate::report::query_bioseq::no_skipped,
        protein: false,
        writers: None,
        shown: Default::default(),
        taxdb: false,
        found: crate::report::query_bioseq::NOT_COMPARED,
        other_batches: None,
    };
    let checked = titles.refuse_ids_of_queries(
        database,
        (&batches, true, (&shown, prefetched)),
        &crate::blastinput::query_batch::BatchQueries::Shown(scopes),
        &mut finds,
        &run,
        "BLASTX",
    );
    (checked.is_ok(), shown.past, finds.unread)
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:673-679
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:804-813
// A sequence with a query's id past the formatter's cut is read by the batch's prefetch alone,
// which leaves it out: no refusal of the find, and nothing of it is loaded (`BatchFinds::unread`).
// Within the cut, or where the reports read every list, the find is refused (`can_show` off).
#[test]
fn a_query_found_past_the_cut_is_not_refused() {
    use crate::blastinput::query_batch::QueryScopeSpan;
    let scopes = scopes_of_queries(QueryScopeSpan::Batch, &["ref|XX_000009.1|"]);
    let database = open_with_taxdb("x16_taxid", None, std::path::Path::new("."));
    let check = |cut, every_list| {
        checked_past_cut(
            &database,
            &scopes,
            (0, true),
            (cut, every_list),
            refseq("XX_000009", Some(1)),
        )
    };
    assert_eq!(check(1, false), (true, [1].into(), [1].into()));
    assert_eq!(check(1, true), (false, [].into(), [].into()));
    assert_eq!(check(usize::MAX, false), (false, [].into(), [].into()));
}

// NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:3288-3297
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2310-2313
// NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:984-1057
// In outfmt 5, whose scope NCBI keeps for the run, a sequence past the cut whose id only a later
// batch's query has: the scope does not hold that query at the batch's prefetch, which loads the
// sequence, and NCBI then searches the later query as that sequence (`Incompatible sequence
// codings`, exit status 3): refused where the batch has a prefetch. A later query that the id finds
// weakly is searched as itself. At the later batch, and at one after it, the scope finds the query.
#[test]
fn a_later_batchs_query_with_the_id_of_a_sequence_past_the_cut_is_refused() {
    use crate::blastinput::query_batch::QueryScopeSpan;
    let queries = ["ref|XX_000005.1|", "ref|XX_000009.1|", "ref|XX_000006.1|"];
    let scopes = scopes_of_queries(QueryScopeSpan::Run, &queries);
    let database = open_with_taxdb("x16_taxid", None, std::path::Path::new("."));
    let check = |first, prefetched, version| {
        checked_past_cut(
            &database,
            &scopes,
            (first, prefetched),
            (1, false),
            refseq("XX_000009", version),
        )
    };
    assert_eq!(check(0, true, Some(1)), (false, [1].into(), [].into()));
    assert_eq!(check(0, false, Some(1)), (true, [1].into(), [].into()));
    assert_eq!(check(0, true, None), (true, [1].into(), [].into()));
    assert_eq!(check(1, true, Some(1)), (true, [1].into(), [1].into()));
    assert_eq!(check(2, true, Some(1)), (true, [1].into(), [1].into()));
}

// NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:3288-3297
// A sequence past the cut whose load writes a text of a damaged taxonomy database: LOSAT's prefetch
// leaves the load out where the scope surely finds a query, which is not refused. A find by a weak
// key (an id without the version of the query's) is, where the load writes a text.
#[test]
fn a_damaged_taxonomy_database_refuses_only_an_unsure_find_past_the_cut() {
    use crate::blastinput::query_batch::QueryScopeSpan;
    let queries = ["ref|XX_000005.1|", "ref|XX_000009.1|"];
    let scopes = scopes_of_queries(QueryScopeSpan::Run, &queries);
    let cwd = std::path::Path::new(".");
    let damaged = open_with_taxdb("x16_taxid", Some("offset_last_past_end"), cwd);
    assert!(damaged.taxdb.loads_write_texts(&damaged.db));
    let check = |database: &BlastxDatabase, first, versioned: bool| {
        let past = refseq("XX_000009", versioned.then_some(1));
        checked_past_cut(database, &scopes, (first, true), (1, false), past)
    };
    assert_eq!(check(&damaged, 1, true), (true, [1].into(), [1].into()));
    assert!(!check(&damaged, 1, false).0);
    let without = open_with_taxdb("x16_taxid", None, cwd);
    assert_eq!(check(&without, 1, false), (true, [1].into(), [1].into()));
}

// NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_tree.cpp:1480-1487
// A sequence past the cut whose `pir` accession alone is a query's name: NCBI skips that lookup
// where its handles hold an unpacked accession of the same prefix, and then loads the sequence,
// whose other ids a later batch's lookups find. LOSAT does not know which, with or without a text
// of the load. An accession that does not pack is always looked up as a name.
#[test]
fn a_name_that_ncbi_may_not_look_up_past_the_cut_is_refused() {
    use crate::blastinput::query_batch::QueryScopeSpan;
    use crate::seqid::model::{ParsedSeqId, TextseqId};
    let database = open_with_taxdb("x16_taxid", None, std::path::Path::new("."));
    let check = |accession: &str| {
        let scopes = scopes_of_queries(
            QueryScopeSpan::Batch,
            &[format!("pir||{accession}").as_str()],
        );
        let past = ParsedSeqId::Pir(TextseqId {
            accession: Some(accession.into()),
            ..Default::default()
        });
        checked_past_cut(&database, &scopes, (0, true), (1, false), past)
    };
    assert!(!check("AB12").0);
    assert_eq!(check("PIRW1"), (true, [1].into(), [1].into()));
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:1743-1766
// Line DBID item s7sort, review 2 note a: BLASTX's model joins two `-subject` records whose
// Seq-align ids match (`db_subject::records_joined_in_hit`) in one hit, as NCBI and
// the writer do: the ids alone decide (`db_subject::read_joins`), whether copies or not.
#[test]
fn the_pairwise_reads_join_matching_subject_records_in_one_hit() {
    let parsed = crate::report::db_subject::records_joined_in_hit();
    let reading = crate::report::pairwise::PairwiseReading {
        sort: crate::report::hit_sort::ReportSort::default(),
        joining_sorts: [None; 2],
        shown: crate::report::db_subject::Shown {
            descriptions: 500,
            alignments: 250,
        },
    };
    let batches = one_query(&[(0, 90), (1, 80)]);
    let reads = pairwise_read_order(
        &batches[0].queries[0],
        30,
        true,
        |key| parsed[key as usize].as_deref(),
        reading,
    )
    .unwrap();
    assert_eq!(reads.hits, [vec![0, 1]]);
}

// DBID item T: a batch's prefetch looks up the sequences that its reports show (an HSP with a
// Seq-align), once per volume and taxid over the batches of a run, and opens the taxonomy
// database at the run's first lookup; nothing without `taxdb.bti`. `x16_taxid_99990` (two
// sequences of taxid 99990) with `offset_last_past_end` (the last entry, 99990, is past the
// end of `taxdb.btd`), `x16_taxid` (taxid 9606) with `bad_magic`.
#[test]
fn the_prefetch_looks_up_the_reported_sequences_once_per_run() {
    let cwd = crate::utils::test_dir::temp_dir().join(format!(
        "losat-blastx-db-prefetch-{}-{:?}",
        crate::utils::test_dir::process_id(),
        std::thread::current().id()
    ));
    std::fs::create_dir_all(&cwd).unwrap();
    let text = |database: &BlastxDatabase, lists: &[(usize, i32)]| -> String {
        let longest = database.x_check_stores().unwrap();
        let stream = super::super::x_db_stream::XStreamDb::new(&database.db, longest);
        let mut batches = one_query(lists);
        let titles = ReportedSubjects::read_titles(
            database,
            &batches,
            true,
            (false, Default::default()),
            Default::default(),
        )
        .unwrap();
        let reported = ReportedSubjects::for_batch(
            database,
            Subjects::Stream(super::super::x_db_stream::XStream {
                db: &stream,
                block: None,
            }),
            &mut batches,
            titles,
            true,
            false,
            false,
            false,
            false,
            false,
            crate::algorithm::common::database::JoinedHits::default(),
            false,
            crate::report::tabular::PrintedIds::default(),
            false,
            crate::report::db_subject::ReportRead {
                one_by_one: false,
                batch: Some(0),
                prefetch_fails: false,
            },
            ReportCut::uncut(),
            (crate::report::db_subject::FormatThrow::Unread, None),
            crate::algorithm::common::database::HolderTables::default(),
            (
                shared::PrefetchQueries::new(
                    0,
                    Some(0),
                    &crate::seqid::relation::QueryIndex::default,
                ),
                &Default::default(),
            ),
        )
        .unwrap();
        let scope = crate::seqid::relation::QueryIndex::default;
        let messages = reported.batch_prefetch(
            database,
            &batches,
            true,
            &shared::PrefetchQueries::new(0, Some(0), &scope),
        );
        String::from_utf8(messages.unwrap().text()).unwrap()
    };
    let database = open_with_taxdb("x16_taxid_99990", Some("offset_last_past_end"), &cwd);
    assert!(database.taxdb_found());
    // A sequence whose HSPs have no Seq-align is not fetched: the taxonomy database is not
    // opened.
    assert_eq!(text(&database, &[(0, 0)]), "");
    let offset = "Error: [blastx] Error: Offset error at end of taxdb file.\n";
    assert_eq!(text(&database, &[(0, 0), (1, 50)]), offset);
    // The same volume and taxid in a later batch.
    assert_eq!(text(&database, &[(0, 50), (1, 50)]), "");
    let database = open_with_taxdb("x16_taxid", Some("bad_magic"), &cwd);
    assert_eq!(
        text(&database, &[(1, 50), (0, 40)]),
        "Error: [blastx] Error: Tax database file has wrong magic number.\n"
    );
    let database = open_with_taxdb("x16_taxid", None, &cwd);
    assert!(!database.taxdb_found());
    assert_eq!(text(&database, &[(0, 50), (1, 40)]), "");
    std::fs::remove_dir_all(&cwd).unwrap();
}

// DBID P2: where `PRE_FETCH_SEQS_LIMIT` turns a batch's prefetch off, each query's report
// fetches the sequences it shows: the messages are kept by query ordinal (the writers write
// them after the query's warnings), once per volume and taxid over the run; a report whose
// fields read no subject fetches nothing. `x16_taxid_99990` with `offset_last_past_end`, as
// above; query 0 shows nothing (its HSP has no Seq-align), query 1 shows both sequences.
#[test]
fn with_the_prefetch_off_each_query_fetches_what_it_shows() {
    let cwd = crate::utils::test_dir::temp_dir().join(format!(
        "losat-blastx-db-prefetch-off-{}-{:?}",
        crate::utils::test_dir::process_id(),
        std::thread::current().id()
    ));
    std::fs::create_dir_all(&cwd).unwrap();
    // `identities`: the engine's identities of every HSP.
    let fetched = |rows: SubjectFetch, identities: usize| -> [Vec<u8>; 3] {
        let database = open_with_taxdb("x16_taxid_99990", Some("offset_last_past_end"), &cwd);
        let longest = database.x_check_stores().unwrap();
        let stream = super::super::x_db_stream::XStreamDb::new(&database.db, longest);
        let mut batches = one_query(&[(0, 0)]);
        let mut second = one_query(&[(1, 50), (0, 40)]);
        second[0].query_ordinal = 1;
        batches.append(&mut second);
        let titles = ReportedSubjects::read_titles(
            &database,
            &batches,
            true,
            (false, Default::default()),
            Default::default(),
        )
        .unwrap();
        let mut reported = ReportedSubjects::for_batch(
            &database,
            Subjects::Stream(super::super::x_db_stream::XStream {
                db: &stream,
                block: None,
            }),
            &mut batches,
            titles,
            true,
            false,
            false,
            false,
            false,
            false,
            crate::algorithm::common::database::JoinedHits::default(),
            false,
            crate::report::tabular::PrintedIds::default(),
            false,
            crate::report::db_subject::ReportRead {
                one_by_one: false,
                batch: Some(0),
                prefetch_fails: false,
            },
            ReportCut::uncut(),
            (crate::report::db_subject::FormatThrow::Unread, None),
            crate::algorithm::common::database::HolderTables::default(),
            (
                shared::PrefetchQueries::new(
                    0,
                    Some(0),
                    &crate::seqid::relation::QueryIndex::default,
                ),
                &Default::default(),
            ),
        )
        .unwrap();
        for hsp in batches
            .iter_mut()
            .flat_map(|batch| batch.queries.iter_mut().flatten())
            .flat_map(|list| list.hsps.iter_mut())
        {
            hsp.identity = identities;
        }
        reported
            .fetch_by_query(
                &database,
                &batches,
                true,
                (
                    rows,
                    crate::algorithm::common::database::PrefetchFormat::of(6, false),
                ),
                false,
                crate::algorithm::common::database::RowLookups::None,
                None,
                (usize::MAX, false, false, false),
            )
            .unwrap();
        [
            reported.query_fetches(0).to_vec(),
            reported.query_fetches(1).to_vec(),
            reported.take_query_fetches(),
        ]
    };
    let offset = b"Error: [blastx] Error: Offset error at end of taxdb file.\n".to_vec();
    let none = [Vec::new(), Vec::new(), Vec::new()];
    let second = [Vec::new(), offset.clone(), offset];
    assert_eq!(fetched(SubjectFetch::Every, 1), second);
    assert_eq!(fetched(SubjectFetch::Every, 0), second);
    assert_eq!(fetched(SubjectFetch::Never, 1), none);
    // L1: rows that read the subject only for its identities (`nident` alone) read none of
    // HSPs without identities.
    assert_eq!(fetched(SubjectFetch::WithIdentities, 1), second);
    assert_eq!(fetched(SubjectFetch::WithIdentities, 0), none);
    std::fs::remove_dir_all(&cwd).unwrap();
}

// RG-KB 9(b) review (PR #1637 small finding 3): in pairwise mode, a later subject's
// `StoredTitle::check_shown_source` refusal must stay deferred (here in `BatchTitles::held`) so it
// neither overtakes an earlier `check_reported_title` refusal nor overtakes a later damaged
// header record's `ErrorAfterBatchReports`.
#[test]
fn read_titles_does_not_let_shown_source_refusal_overtake_earlier_refusal_or_header_error() {
    use crate::seqdb::alias::SearchPath;
    let cwd = crate::utils::test_dir::temp_dir().join(format!(
        "losat-blastx-db-title-order-{}-{:?}",
        crate::utils::test_dir::process_id(),
        std::thread::current().id()
    ));
    std::fs::create_dir_all(&cwd).unwrap();
    let tests = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests");
    let bare_v4 = cwd.join("bare_v4");
    let bare_args = crate::writedb::makeblastdb::MakedbArgs {
        input: std::ffi::OsString::from("-"),
        input_type: "fasta".to_string(),
        dbtype: "prot".to_string(),
        title: Some(std::ffi::OsString::from("bare_v4")),
        out: Some(bare_v4.as_os_str().to_os_string()),
        blastdb_version: 4,
        max_file_sz: std::ffi::OsString::from("1GB"),
        metadata_output_prefix: None,
        oid_masks: None,
        logfile: None,
        parse_seqids: false,
        hash_index: false,
        taxid: Some(9606),
        taxid_map: None,
        mask_data: None,
        mask_id: None,
        mask_desc: None,
        gi_mask: false,
        gi_mask_name: None,
        randomize: false,
    };
    let now = crate::writedb::time::LocalTime {
        year: 2026,
        month: 11,
        day: 25,
        hour: 12,
        minute: 0,
        second: 0,
        unix_seconds: 1_795_575_600,
    };
    let (mut log, mut messages) = (Vec::new(), Vec::new());
    let mut fasta: &[u8] = b">\nMDIVWSTFSARIQFAQYVPP\n";
    let status = crate::writedb::makeblastdb::run_with(
        &bare_args,
        &ApplicationSettings::default(),
        Some(&now),
        crate::writedb::Platform::host(),
        &mut fasta,
        &mut log,
        &mut messages,
    );
    assert_eq!(status, 0, "{}", String::from_utf8_lossy(&messages));
    let taxdb = tests.join("seqdb/taxdb/btd_empty");
    let search = SearchPath::new(&cwd, Some(taxdb.as_os_str()), None);
    let spec = format!(
        "{} {}",
        tests.join("db_search/tchar/tc_dmg_p").to_str().unwrap(),
        bare_v4.to_str().unwrap(),
    );
    let db = SeqDb::open_in(spec.as_bytes(), SeqType::Protein, &search).unwrap();
    let database = BlastxDatabase {
        formatter_reads: shared::FormatterReads::filled(false, db.statistics().unwrap()),
        db,
        name: spec.into_bytes(),
        taxdb: shared::TaxdbRun::default(),
        program: "BLASTX",
    };
    let read = |lists: &[(usize, i32)]| {
        let batches = one_query(lists);
        ReportedSubjects::read_titles(
            &database,
            &batches,
            true,
            (true, shared::TitleReads::Reports),
            Default::default(),
        )
        // The first refusal held for the walk of the reports (`for_batch`), of a subject that a
        // load reads.
        .and_then(|titles| {
            let shown = shared::ParsedShown {
                pairwise: true,
                titles: shared::TitleReads::Reports,
                ..Default::default()
            };
            for (ordinal, title) in &titles.held {
                let read = || shared::RankReads::Loaded;
                title.check_reported(&database.db, *ordinal, (shown, read), database.program)?;
            }
            Ok(titles)
        })
    };
    // Multi-volume specs sort volumes by path, so locate bare_v4 (length 20) vs tc_dmg_p
    // (lengths 60, 60, 80: OID +0 has a 0xE9 title byte, OID +1 has a damaged header).
    assert_eq!(database.db.num_seqs(), 4);
    let bare_oid = (0..4usize)
        .find(|&oid| database.db.protein_length(oid as u32).unwrap() == 20)
        .expect("bare_v4 sequence");
    let dmg_base = if bare_oid == 0 { 1 } else { 0 };
    let bad_title_oid = dmg_base;
    let damaged_oid = dmg_base + 1;
    let err_source_only = read(&[(bare_oid, 90)]).err().expect("shown-source refusal");
    assert!(
        err_source_only
            .downcast_ref::<crate::blastinput::app::ErrorAfterBatchReports>()
            .is_none(),
        "expected shown-source refusal, got ErrorAfterBatchReports: {err_source_only:#}"
    );
    let err_title_first = read(&[(bad_title_oid, 90), (bare_oid, 80)])
        .err()
        .expect("bad-title refusal");
    assert!(
        format!("{err_title_first:#}")
            .contains("has a stored title with a byte outside ' ' to '~'"),
        "expected bad-title refusal first, got: {err_title_first:#}"
    );
    let err_damaged_after = read(&[(bare_oid, 90), (damaged_oid, 80)])
        .err()
        .expect("damaged-header ErrorAfterBatchReports");
    assert!(
        err_damaged_after
            .downcast_ref::<crate::blastinput::app::ErrorAfterBatchReports>()
            .is_some(),
        "expected damaged-header ErrorAfterBatchReports to win over shown-source refusal, got: {err_damaged_after:#}"
    );
    std::fs::remove_dir_all(&cwd).unwrap();
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:1743-1765
// Two sequences whose Seq-align ids match and that are no copies of one record are refused as one
// hit, but not where the scope finds a query for one of them: the reports write that query in its
// place, joined by the ids alone (rows `db.sortjoin.blastx.found.sp2.0` and `.pf1.found.1`:
// `psort_h2` holds `gb|JHT00001.1|` and `gb|JHT00001|`, the query is `gb|JHT00001.3|`). `psort_hs`
// also holds `gb|JHT00001.2|`: with the found one between, the three are one hit of the search's
// order whose first and last ids do not match, which is refused (no prefetch: `one_by_one`).
#[test]
fn a_subject_found_as_a_query_joins_the_hit_of_a_matching_one() {
    let scope = crate::seqid::relation::QueryIndex::default;
    let joined = |(db, lists): (&str, &[(usize, i32)]), finds: &BatchFinds| {
        let database = open(db);
        let longest = database.x_check_stores().unwrap();
        let stream = super::super::x_db_stream::XStreamDb::new(&database.db, longest);
        let mut batches = one_query(lists);
        let titles = ReportedSubjects::read_titles(
            &database,
            &batches,
            true,
            (false, Default::default()),
            Default::default(),
        )
        .unwrap();
        ReportedSubjects::for_batch(
            &database,
            Subjects::Stream(super::super::x_db_stream::XStream {
                db: &stream,
                block: None,
            }),
            &mut batches,
            titles,
            true,
            false,
            false,
            false,
            false,
            false,
            shared::JoinedHits {
                by_previous: true,
                by_first: true,
            },
            false,
            crate::report::tabular::PrintedIds::default(),
            false,
            crate::report::db_subject::ReportRead {
                one_by_one: true,
                batch: Some(0),
                prefetch_fails: false,
            },
            ReportCut::uncut(),
            (crate::report::db_subject::FormatThrow::Unread, None),
            shared::HolderTables::default(),
            (shared::PrefetchQueries::new(0, Some(0), &scope), finds),
        )
        .map(|reported| crate::report::db_subject::rank_joins_in_hit(reported.parsed(), 0, 1))
        .map_err(|error| format!("{error:#}"))
    };
    let mut finds = BatchFinds::of_batch(0, 1);
    finds.seen.note_generated((0, 1), None, false);
    let (two, three) = (
        "../../db_search/ids/psort_h2",
        "../../db_search/ids/psort_hs",
    );
    assert_eq!(joined((two, &[(1, 90), (0, 80)]), &finds), Ok(true));
    assert_eq!(joined((two, &[(0, 90), (1, 80)]), &finds), Ok(true));
    let refused = |hits, finds: &BatchFinds, pair: &str| {
        let error = joined(hits, finds).unwrap_err();
        assert!(
            error.contains(&format!("database sequences {pair} follow each other"))
                && error.contains("but are not copies of one record"),
            "{error}"
        );
    };
    let none = BatchFinds::of_batch(0, 1);
    refused((two, &[(1, 90), (0, 80)]), &none, "1 and 0");
    refused((three, &[(0, 90), (1, 80), (2, 70)]), &finds, "0 and 1");
    // In the order found, `.1`, `.2` the last matches neither neighbour: two hits of outfmt 0, but
    // the coverage of a table, by the hit's first, has the three in one.
    refused((three, &[(1, 90), (0, 80), (2, 70)]), &finds, "1 and 0");
}

// NCBI reference (598d8ae6): c++/src/app/blast/rpstblastn_app.cpp:215
// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:756-788
// A sequence past the cut (`zpApP`'s `ref|XP_000050.1|`) that also holds the Seq-id of the shown one
// (`pP`'s `ref|NP_100001.1|`): the batch's prefetch loads both, so the report's lookup of the shown
// Seq-id gives the other's record, in either order of the volumes. Not where a query of the batch
// has the id of the one past the cut, which the prefetch then does not load. The one past the cut
// itself, which no report writes, is given no other record, though its lookup gives one.
#[test]
fn a_sequence_past_the_cut_that_holds_the_id_of_the_shown_one_is_written_for_it() {
    // What outfmt 0's run gives its batches: its reading, and that it writes what a load gives.
    let reading = crate::report::pairwise::PairwiseReading {
        sort: crate::report::hit_sort::ReportSort::default(),
        joining_sorts: [None; 2],
        shown: crate::report::db_subject::Shown {
            descriptions: 1,
            alignments: 1,
        },
    };
    let throw = crate::report::db_subject::FormatThrow::of(
        crate::blastinput::app::ReportFormat::Pairwise,
        None,
        crate::blastinput::app::Program::Blastx,
        false,
    );
    let titles_of = |volumes: [&str; 2], (shown, past): (usize, usize), found: bool| {
        let name = volumes.map(|volume| fixture(&format!("../../db_search/multidb/{volume}")));
        let database =
            BlastxDatabase::open(name.join(" "), &ApplicationSettings::default()).unwrap();
        let longest = database.x_check_stores().unwrap();
        let stream = super::super::x_db_stream::XStreamDb::new(&database.db, longest);
        let scope = crate::seqid::relation::QueryIndex::default;
        let mut batches = one_query(&[(shown, 90), (past, 80)]);
        let titles = ReportedSubjects::read_titles(
            &database,
            &batches,
            true,
            (false, Default::default()),
            Default::default(),
        )
        .unwrap();
        let cut = titles.cut_to_shown(&database, &mut batches, (1, false));
        assert_eq!(cut.past, [past].into());
        let mut finds = BatchFinds::of_batch(0, 1);
        if found {
            finds.unread.insert(past as u32);
        }
        let reported = ReportedSubjects::for_batch(
            &database,
            Subjects::Stream(super::super::x_db_stream::XStream {
                db: &stream,
                block: None,
            }),
            &mut batches,
            titles,
            true,
            false,
            false,
            true,
            false,
            false,
            shared::JoinedHits::default(),
            false,
            crate::report::tabular::PrintedIds::default(),
            true,
            crate::report::db_subject::ReportRead {
                one_by_one: false,
                batch: Some(0),
                prefetch_fails: false,
            },
            cut,
            (throw, Some(reading)),
            shared::HolderTables::default(),
            (shared::PrefetchQueries::new(0, Some(0), &scope), &finds),
        )
        .unwrap();
        let rank = usize::from(shown > past);
        [rank, 1 - rank]
            .map(|rank| String::from_utf8(reported.records[rank].title.clone()).unwrap())
    };
    let shown_title = |volumes, ids, found| {
        let [shown, _] = titles_of(volumes, ids, found);
        shown
    };
    let (own, held) = ("ptitle 1 of the protein set", "p4 first line");
    assert_eq!(shown_title(["pP", "zpApP"], (1, 2), false), held);
    assert_eq!(shown_title(["zpApP", "pP"], (2, 0), false), held);
    assert_eq!(shown_title(["pP", "zpApP"], (1, 2), true), own);
    let [_, past] = titles_of(["pP", "zpApP"], (2, 1), false);
    assert_eq!(past, own);
}
