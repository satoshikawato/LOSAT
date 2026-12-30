use super::*;

// DECISIONS 3 Q8 of line DBID: NCBI's choice of the Seq-ids of a database with parsed
// Seq-ids depends on SEQ_ID_PREFER_ACCESSION_OVER_GI and SEQ_ID_AVOID_GI. The refusal comes where
// NCBI makes its formatter (`read_at_formatter`, line D35-E1): the opening reads no header.
#[test]
fn a_seq_id_variable_refuses_a_database_with_parsed_seqids_only() {
    let path = |name: &str| {
        std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
            .join(name)
            .to_str()
            .expect("fixture path is UTF-8")
            .to_string()
    };
    let open_restricted = |name: &str, settings: &ApplicationSettings| {
        TblastnDatabase::open_restricted(
            name.as_bytes(),
            settings,
            None,
            None,
            &mut crate::report::archive::RunDiagnostics::new(&mut std::io::sink(), None),
        )
    };
    let settings = ApplicationSettings {
        seq_id_rank_variable: Some("SEQ_ID_PREFER_ACCESSION_OVER_GI"),
        ..ApplicationSettings::default()
    };
    let parsed = path("tests/db_search/ids/nucl_v5");
    assert!(
        TblastnDatabase::open(&parsed, &ApplicationSettings::default())
            .expect("a database with parsed Seq-ids opens")
            .parsed_seqids()
    );
    let database = open_restricted(&parsed, &settings)
        .expect("the opening of a database with parsed Seq-ids reads no header");
    let Err(error) = database.read_at_formatter() else {
        panic!("a database with parsed Seq-ids was read with SEQ_ID_PREFER_ACCESSION_OVER_GI")
    };
    assert_eq!(
        format!("{error:#}"),
        "the environment variable SEQ_ID_PREFER_ACCESSION_OVER_GI, which changes the Seq-ids that NCBI BLAST+ chooses for a database with parsed Seq-ids, is not supported by LOSAT's TBLASTN"
    );
    let unparsed = open_restricted(&path("tests/seqdb/db/nucl_v4"), &settings)
        .expect("a database without parsed Seq-ids opens with SEQ_ID_PREFER_ACCESSION_OVER_GI");
    unparsed
        .read_at_formatter()
        .expect("a database without parsed Seq-ids is read with SEQ_ID_PREFER_ACCESSION_OVER_GI");
    assert!(!unparsed.parsed_seqids());
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_setup.c:925-938
// An alias file's `LENGTH 0` makes the statistics read the length of OID 0 from the volume's
// sequence file, which the search reads where NCBI makes its formatter (`read_at_formatter`, line
// D35-E1): the opening of a database whose sequence file is missing succeeds, and the reads at the
// formatter give the database error of that file; with the file, they hold its length and 1
// sequence.
#[test]
fn a_total_of_0_reads_oid_0_at_the_formatter_not_at_the_opening() {
    let fixtures = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/seqdb/db");
    let dir = crate::utils::test_dir::TempDir::unique("tblastn-total0");
    for ext in ["nin", "nhr", "nsq"] {
        std::fs::copy(
            fixtures.join(format!("nucl_v4.{ext}")),
            dir.join(format!("v.{ext}")),
        )
        .unwrap();
    }
    std::fs::write(dir.join("v0.nal"), b"TITLE v0\nDBLIST v\nLENGTH 0\n").unwrap();
    let opened = || {
        TblastnDatabase::open_restricted(
            dir.join("v0").to_str().unwrap().as_bytes(),
            &ApplicationSettings::default(),
            None,
            None,
            &mut crate::report::archive::RunDiagnostics::new(&mut std::io::sink(), None),
        )
    };
    let database = opened().expect("a database of LENGTH 0 opens");
    database
        .read_at_formatter()
        .expect("its reads at the formatter succeed");
    let first = database.db.nucleotide_length_i64(0).unwrap();
    assert_eq!(
        (database.numbers().total_length, database.numbers().num_seqs),
        (first, 1)
    );
    std::fs::remove_file(dir.join("v.nsq")).unwrap();
    let database = opened().expect("the opening reads no sequence file");
    let error = format!("{:#}", database.read_at_formatter().err().unwrap());
    assert!(error.contains("v.nsq"), "{error}");
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_setup.c:904-911
// An alias file's `LENGTH` of 2^32 letters or more over the 16 sequences of
// `tests/db_search/taxfilter/tfn` (`tests/db_search/dbcounts`) is NCBI's `Int8` on every
// target, wasm32's 32-bit `usize` included: the database opens with its whole total.
#[test]
fn totals_of_2_to_the_32_letters_or_more_are_held_whole() {
    for (name, total) in [
        ("l4295", 4_294_967_296_000_000_000),
        ("l4294", 4_294_967_295_999_999_999),
        ("avg2p32", 68_719_476_736),
    ] {
        assert!(total > i64::from(u32::MAX), "{name}");
        let path = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("tests/db_search/dbcounts")
            .join(name);
        let database =
            TblastnDatabase::open(path.to_str().unwrap(), &ApplicationSettings::default())
                .unwrap_or_else(|error| panic!("{name}: {error:#}"));
        let numbers = database.numbers();
        assert_eq!(
            (numbers.total_length, numbers.num_seqs),
            (total, 16),
            "{name}"
        );
    }
}

/// The fixture database `name` of `tests/db_search`, with the taxonomy database variant
/// `taxdb` of `tests/seqdb/taxdb` (`None`: none) as `BLASTDB`, from the directory `cwd`.
fn open_with_taxdb(name: &str, taxdb: Option<&str>, cwd: &std::path::Path) -> TblastnDatabase {
    use crate::seqdb::alias::SearchPath;
    let tests = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests");
    let taxdb = taxdb.map(|variant| tests.join("seqdb/taxdb").join(variant));
    let search = SearchPath::new(cwd, taxdb.as_deref().map(std::path::Path::as_os_str), None);
    let path = tests.join("db_search").join(name);
    let db = SeqDb::open_in(
        path.to_str().unwrap().as_bytes(),
        SeqType::Nucleotide,
        &search,
    )
    .unwrap();
    db.read_name_records(path.to_str().unwrap().as_bytes(), false)
        .unwrap();
    TblastnDatabase {
        formatter_reads: shared::FormatterReads::filled(true, db.statistics().unwrap()),
        db,
        name: name.as_bytes().to_vec(),
        taxdb: shared::TaxdbRun::default(),
    }
}

/// The final hit list of one query whose lists name the sequences `lists` by ordinal id, each
/// with one HSP of the score given (0: no Seq-align, `KappaResultHitList::drop_zero_score_hsps`).
fn hitlist(lists: &[(i32, i32)]) -> KappaResultHitList {
    let spans: Vec<_> = lists
        .iter()
        .map(|&(oid, score)| (oid, score, (0, 1)))
        .collect();
    hitlist_at(&spans)
}

/// `hitlist` with the HSP of each list on the residues `s_start..s_end` of frame 1 of its
/// subject.
fn hitlist_at(lists: &[(i32, i32, (i32, i32))]) -> KappaResultHitList {
    use super::super::search_gapped::GappedHsp;
    use super::super::stage_d_linking::{LinkedHsp, LinkedHspList};
    use super::super::stage_d_results::KappaResultList;
    let mut hitlist = KappaResultHitList::new(500).unwrap();
    for &(oid, score, (s_start, s_end)) in lists {
        let hsp = LinkedHsp {
            context: 0,
            hsp: GappedHsp {
                frame: 1,
                score,
                q_start: 0,
                q_end: 1,
                q_gapped_start: 0,
                s_start,
                s_end,
                s_gapped_start: s_start,
            },
            num: 1,
            evalue: 1e-9,
            source_index: 0,
        };
        let list = KappaResultList {
            oid,
            hsps: LinkedHspList {
                hsps: vec![hsp],
                best_evalue: 1e-9,
            },
            payloads: Vec::new(),
        };
        assert!(hitlist.update(list).unwrap().is_none());
    }
    hitlist
}

// DBID hr2c3 review 1 (S2): how far the HSPs of a rank reach, in a subject of any length: a
// plus frame's places are fixed, a minus frame's count from the subject's end
// (`stage_e_report::subject_endpoints`), so a holder of another length is checked at the
// subject's own length.
#[test]
fn the_reach_of_a_minus_frame_counts_from_the_subjects_end() {
    let mut plus = hitlist(&[(0, 50)]);
    let mut minus = hitlist(&[(1, 40)]);
    for (hitlist, frame) in [(&mut plus, 2), (&mut minus, -1)] {
        for list in hitlist.lists_mut() {
            let hsp = &mut list.hsps.hsps[0].hsp;
            hsp.frame = frame;
            hsp.s_start = 10;
            hsp.s_end = 20;
        }
    }
    let reaches = HeldReach::by_rank(&[plus, minus], 3);
    // Frame 2, residues 10-20: bases 32-61.
    assert_eq!(reaches[0].end(100).unwrap(), 61);
    assert_eq!(reaches[0].end(1000).unwrap(), 61);
    // Frame -1, residues 10-20 counted from the end: bases L-30 to L-59 (from 1), whose highest
    // is L-30.
    assert_eq!(reaches[1].end(100).unwrap(), 70);
    assert_eq!(reaches[1].end(1000).unwrap(), 970);
    // A rank without HSPs reaches nothing.
    assert_eq!(reaches[2].end(100).unwrap(), 0);
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:1743-1766
// Line DBID item s7sort, review 2 note a: TBLASTN's model joins two `-subject` records whose
// Seq-align ids match (`db_subject::records_joined_in_hit`) in one hit, as NCBI and
// the writer do: the ids alone decide (`db_subject::read_joins`), whether copies or not.
#[test]
fn the_pairwise_reads_join_matching_subject_records_in_one_hit() {
    use super::super::stage_d_results::KappaHspPayload;
    use crate::core::composition_adjustment::redo_alignment::EMatrixAdjustRule;
    let parsed = crate::report::db_subject::records_joined_in_hit();
    let pairwise = crate::report::pairwise::PairwiseReading {
        sort: crate::report::hit_sort::ReportSort::default(),
        joining_sorts: [None; 2],
        shown: crate::report::db_subject::Shown {
            descriptions: 500,
            alignments: 250,
        },
    };
    let mut hitlist = hitlist(&[(0, 50), (1, 40)]);
    for list in hitlist.lists_mut() {
        list.payloads = vec![KappaHspPayload {
            bit_score: 20.0,
            num_ident: 1,
            num_positives: 1,
            report_num_ident: 1,
            report_mismatches: 0,
            align_length: 1,
            mismatches: 0,
            gap_opens: 0,
            gap_letters: 0,
            edit_script: Vec::new(),
            matrix_adjust_rule: EMatrixAdjustRule::DontAdjustMatrix,
            query_left_out: 0,
            nullb: None,
        }];
    }
    let reads = pairwise_read_order(
        hitlist.lists(),
        |_| Ok(100),
        |key| parsed.get(key).and_then(Option::as_deref),
        pairwise,
    )
    .unwrap();
    assert_eq!(reads.hits, [vec![0, 1]]);
}

/// What the reports of these tests read (`reported_subjects`): no format, a gapped search.
fn reading() -> ReportReading<'static, 'static> {
    ReportReading {
        formats: RunPrefetch::at(&[], None).with(&[]),
        call: (&[], false),
        pairwise: None,
        gapped: true,
        seen: Default::default(),
    }
}

// PR #2201, review r21 F1: a subject whose HSPs all have score 0 is read and not listed for the
// batch's prefetch, unless a later query of the batch has a Seq-align of it.
#[test]
fn a_subject_with_score_0_alone_is_read_and_not_prefetched() {
    let cwd = crate::utils::test_dir::temp_dir().join(format!(
        "losat-tblastn-db-score0-{}-{:?}",
        crate::utils::test_dir::process_id(),
        std::thread::current().id()
    ));
    std::fs::create_dir_all(&cwd).unwrap();
    let database = open_with_taxdb("x16_ntaxid", None, &cwd);
    let mut hitlists = vec![
        hitlist(&[(1, 0), (0, 40)]),
        hitlist(&[(0, 40)]),
        hitlist(&[(1, 0)]),
    ];
    for expected in [&[0][..], &[0, 1]] {
        let mut titles = DatabaseTitles::new();
        let mut subjects = shared::BatchSubjects::default();
        let into = (&mut titles, &mut subjects);
        read_titles(&database, &hitlists, 0, Default::default(), into).unwrap();
        assert_eq!(titles.len(), 2);
        assert_eq!(subjects.listed(), expected);
        hitlists.push(hitlist(&[(1, 30)]));
    }
    drop(database);
    std::fs::remove_dir_all(&cwd).unwrap();
}

// Reports that read no letters get the lengths of the reported sequences and no store; the
// others get both, by rank.
#[test]
fn the_reported_sequences_are_read_only_for_reports_of_letters() {
    use super::super::x_subject_store::SubjectLetters;
    let cwd = crate::utils::test_dir::temp_dir().join(format!(
        "losat-tblastn-db-reported-{}-{:?}",
        crate::utils::test_dir::process_id(),
        std::thread::current().id()
    ));
    std::fs::create_dir_all(&cwd).unwrap();
    let database = open_with_taxdb("x16_ntaxid", None, &cwd);
    let stream = database.x_stream(1, None).unwrap();
    let of = |letters: bool| {
        let mut hitlists = vec![hitlist(&[(1, 50), (0, 40)])];
        let mut titles = DatabaseTitles::new();
        read_titles(
            &database,
            &hitlists,
            0,
            Default::default(),
            (&mut titles, &mut Default::default()),
        )
        .unwrap();
        reported_subjects(
            &database,
            &titles,
            &mut hitlists,
            (SubjectLetters::Stream(&stream), letters),
            reading(),
            &[],
            false,
        )
        .unwrap()
    };
    let whole = [
        stream.read_length(0).unwrap(),
        stream.read_length(1).unwrap(),
    ];
    let reported = of(false);
    assert_eq!(reported.lengths, whole);
    assert!(reported.stores.is_empty());
    // No holder of another length: the reports show the subjects' own lengths, and no recount
    // reads letters.
    assert!(!reported.placements.ranged());
    assert!(reported.recounted_letters().is_none());
    let letters = reported.letters();
    assert!(matches!(letters, SubjectLetters::Lengths(_)));
    assert_eq!(letters.count(), 2);
    assert_eq!(letters.length(1), whole[1]);
    let reported = of(true);
    assert_eq!(reported.lengths, whole);
    assert_eq!(reported.stores.len(), 2);
    assert_eq!(reported.stores[0].len(), whole[0]);
    assert_eq!(reported.stores[1].len(), whole[1]);
    let letters = reported.letters();
    assert!(matches!(letters, SubjectLetters::Packed(_)));
    assert_eq!(letters.length(1), whole[1]);
    std::fs::remove_dir_all(&cwd).unwrap();
}

// DBID item T: a batch's prefetch looks up the sequences that its reports show (an HSP with a
// Seq-align), once per volume and taxid over the batches of a run, and opens the taxonomy
// database at the run's first lookup; nothing without `taxdb.bti`. `x16_ntaxid_99990` (two
// sequences of taxid 99990) with `offset_last_past_end` (the last entry, 99990, is past the
// end of `taxdb.btd`), `x16_ntaxid` (taxid 9606) with `bad_magic`.
#[test]
fn the_prefetch_looks_up_the_reported_sequences_once_per_run() {
    use super::super::x_subject_store::SubjectLetters;
    let cwd = crate::utils::test_dir::temp_dir().join(format!(
        "losat-tblastn-db-prefetch-{}-{:?}",
        crate::utils::test_dir::process_id(),
        std::thread::current().id()
    ));
    std::fs::create_dir_all(&cwd).unwrap();
    // The reports of one batch of `queries` (the lists of each query), as the run makes them:
    // the titles, the reported sequences by rank, then the batch's prefetch.
    let text = |database: &TblastnDatabase, queries: &[&[(i32, i32)]]| -> String {
        let stream = database.x_stream(1, None).unwrap();
        let mut hitlists: Vec<KappaResultHitList> =
            queries.iter().map(|&lists| hitlist(lists)).collect();
        let mut titles = DatabaseTitles::new();
        read_titles(
            database,
            &hitlists,
            0,
            Default::default(),
            (&mut titles, &mut Default::default()),
        )
        .unwrap();
        let reported = reported_subjects(
            database,
            &titles,
            &mut hitlists,
            (SubjectLetters::Stream(&stream), true),
            reading(),
            &[],
            false,
        )
        .unwrap();
        let messages = database.prefetch_messages(&reported, (0, &hitlists), SubjectFetch::Every);
        String::from_utf8(messages.unwrap()).unwrap()
    };
    let database = open_with_taxdb("x16_ntaxid_99990", Some("offset_last_past_end"), &cwd);
    assert!(database.taxdb_found());
    // A sequence whose HSPs have no Seq-align is not fetched: the taxonomy database is not
    // opened.
    assert_eq!(text(&database, &[&[(0, 0)]]), "");
    let offset = "Error: [tblastn] Error: Offset error at end of taxdb file.\n";
    assert_eq!(text(&database, &[&[(0, 0)], &[(1, 50)]]), offset);
    // The same volume and taxid in a later batch.
    assert_eq!(text(&database, &[&[(0, 50), (1, 50)]]), "");
    let database = open_with_taxdb("x16_ntaxid", Some("bad_magic"), &cwd);
    assert_eq!(
        text(&database, &[&[(1, 50), (0, 40)]]),
        "Error: [tblastn] Error: Tax database file has wrong magic number.\n"
    );
    let database = open_with_taxdb("x16_ntaxid", None, &cwd);
    assert!(!database.taxdb_found());
    assert_eq!(text(&database, &[&[(0, 50), (1, 40)]]), "");
    std::fs::remove_dir_all(&cwd).unwrap();
}

// Review 1 of line DBID pfoff-9, L5: the sequences that a query hides are taken from the hit
// lists by ordinal id, before the lists are renamed to ranks (by ranks, the sequence of ordinal
// id 5, rank 0, was matched to no query, and the sequence of ordinal id 0 to the queries that
// report rank 0).
#[test]
fn the_sequences_a_query_hides_are_taken_by_ordinal_id_before_the_ranks() {
    let seen = seen_by_id(b"gb|AAQ00001.1|", 0, 5);
    // Query 0 reports the sequences of ordinal ids 5 and 9 (ranks 0 and 1).
    let mut hitlists = vec![hitlist(&[(5, 40), (9, 30)])];
    let hidden = rank_hit_lists(&mut hitlists, &[5, 9], seen.numbered_from(0)).unwrap();
    let every = crate::report::query_bioseq::ScopeFinds {
        every: true,
        generated: false,
    };
    assert_eq!(hidden, std::collections::HashMap::from([(5, every)]));
    let mut ranks: Vec<i32> = hitlists[0].lists().iter().map(|list| list.oid).collect();
    ranks.sort_unstable();
    assert_eq!(ranks, [0, 1]);
}

/// The finds of a run whose searched query `query`, alone in its batch, has the Seq-id `id`, that
/// of the reported database sequence of ordinal id `ordinal`.
fn seen_by_id(id: &[u8], query: usize, ordinal: u32) -> crate::report::query_bioseq::FoundShown {
    use crate::blastinput::fasta_reader::believed::BelievedIds;
    use crate::report::query_bioseq::{FoundShown, QueryRecordRef};
    let id = crate::seqid::parse::parse_ids(id, 0, &mut |_| {})
        .unwrap()
        .into_iter()
        .flatten()
        .collect::<Vec<_>>();
    let mut keys = Vec::new();
    for id in &id {
        crate::seqid::defline_set::scope_keys(id, &mut keys);
    }
    let believed = BelievedIds::new(id, crate::report::archive::bioseq::SeqLocStrand::Unknown);
    let record = |h: usize| {
        (h == query).then_some(QueryRecordRef {
            believed: Some(&believed),
            local_id: "",
            title: b"query",
            length: 10,
            letters: &[],
            source: None,
        })
    };
    let keys = crate::seqid::relation::ReportedKeys {
        own: keys,
        ..Default::default()
    };
    let batch = query..query + 1;
    let mut seen = FoundShown::default();
    seen.note(
        query,
        ordinal,
        (&keys, &believed.ids[0]),
        batch.clone(),
        batch,
        record,
        true,
    )
    .unwrap();
    seen
}

// The database sequence gnl|PIG|x001, whose lookup by its id throws, reported by two query
// batches of one call, of which one holds a query of that id (rows db.x73.tbn.thr*.b1.*): NCBI's
// scope answers that batch with the query, so its prefetch neither looks the id up nor fails, and
// its report throws nothing, whichever batch comes first; the other batch's prefetch fails and its
// report throws at the sequence.
#[test]
fn a_batch_that_finds_the_sequence_as_a_query_neither_fails_its_prefetch_nor_throws() {
    let database = open_with_taxdb("t5/npig1", None, &crate::utils::test_dir::temp_dir());
    let hitlists = [hitlist(&[(0, 50)]), hitlist(&[(0, 40)])];
    let mut titles = DatabaseTitles::new();
    let read = (&mut titles, &mut Default::default());
    read_titles(&database, &hitlists, 0, Default::default(), read).unwrap();
    let mut bytes = Vec::new();
    let formats = [crate::api::local_blast::FormatOutput {
        outfmt: b"0",
        refusal: crate::api::local_blast::FormatRefusal::FailsCall,
        sink: crate::api::local_blast::OutputSink::Writer(&mut bytes),
    }];
    let batches = [0..1, 1..2];
    let loads = |seen: crate::report::query_bioseq::FoundFrom<'_>| {
        let reading = ReportReading {
            formats: RunPrefetch::at(&formats, None).with(&formats),
            seen,
            ..reading()
        };
        let (prefetch, _, loads) =
            report_loads(&database, &titles, &hitlists, reading, &batches, false).unwrap();
        [0, 1].map(|query| {
            let read = prefetch.report_read(query, 0);
            (
                read.prefetch_fails,
                read.one_by_one,
                loads.thrown_in(query, 0).is_some(),
            )
        })
    };
    let (fails, writes) = ((true, true, true), (false, false, false));
    // The query of batch 0 has the id.
    let first = seen_by_id(b"gnl|PIG|x001", 0, 0);
    assert_eq!(loads(first.numbered_from(0)), [writes, fails]);
    // That of batch 1 has it.
    let second = seen_by_id(b"gnl|PIG|x001", 1, 0);
    assert_eq!(loads(second.numbered_from(0)), [fails, writes]);
    // The prefetch of the finding batch alone leaves the sequence out.
    let scope = crate::seqid::relation::QueryIndex::default;
    for (batch, found) in [(0..1, false), (1..2, true)] {
        let queries = prefetch_queries(None, &batch, &scope, second.numbered_from(0));
        assert_eq!(queries.finds(0), found, "{batch:?}");
    }
}

// NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:3288-3297 (cited at
// `ParsedSubject::hidden_by_query`)
// Line DBID hlb 2e-1 (review B2): the walk of the reports' loads leaves out the subject that the
// scope of the reporting query's batch finds as a query, in that query's report alone: the
// report's number is the query's, and the subject is named by its ordinal id.
#[test]
fn the_walk_leaves_out_a_found_subject_in_its_own_report_alone() {
    use crate::report::query_bioseq::FoundShown;
    // The three queries report the sequence of ordinal id 5; query 1's scope finds a query for
    // it, and for one of ordinal id 7, which no query reports. The list without a Seq-align
    // (sequence 6 of query 2) is no read of the report.
    let mut hitlists = vec![
        hitlist(&[(5, 40), (9, 30)]),
        hitlist(&[(9, 40), (5, 30)]),
        hitlist(&[(5, 40), (6, 30)]),
    ];
    let mut seen = FoundShown::default();
    seen.note_generated((1, 5), None, true);
    seen.note_generated((1, 7), None, true);
    seen.note_generated((2, 6), None, true);
    let empty = hitlists[2]
        .lists_mut()
        .iter_mut()
        .find(|list| list.oid == 6)
        .unwrap();
    empty.hsps.hsps.clear();
    assert_eq!(
        found_keys(seen.numbered_from(0), &hitlists),
        std::collections::HashSet::from([(1, 5)])
    );
    assert!(found_keys(FoundShown::default().numbered_from(0), &hitlists).is_empty());
}

/// A copy, in a directory of its own, of the one-sequence database `pf_big70k` of
/// `tests/fixtures/blastdbcheck/nonasc_xprog` (70000 bases; ambiguity runs stored at 66000 and
/// 1000, their offsets decreasing), whose ambiguity data count one entry more than they hold: NCBI's rebuild of a region reads past the data where every stored entry lies
/// before the region's end (`seqdb::AmbiguityReach`: a region that ends after base 66000). With
/// `longest`, the index gives that length for the longest sequence (below 5000, NCBI fetches
/// every sequence whole: `SeqDb::supports_partial_fetching`).
fn overrun_70k(tag: &str, longest: Option<u32>) -> std::path::PathBuf {
    let from = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("tests/fixtures/blastdbcheck/nonasc_xprog/pf_big70k");
    let dir = crate::utils::test_dir::temp_dir().join(format!(
        "losat-tblastn-overrun-{tag}-{}-{:?}",
        crate::utils::test_dir::process_id(),
        std::thread::current().id()
    ));
    std::fs::create_dir_all(&dir).unwrap();
    for ext in ["nhr", "nin", "nsq"] {
        std::fs::copy(
            from.join(format!("swap.{ext}")),
            dir.join(format!("swap.{ext}")),
        )
        .unwrap();
    }
    // `.nin` ends with the ambiguity offsets (one sequence: 2 words); the data start with their
    // count.
    let nin_path = dir.join("swap.nin");
    let mut nin = std::fs::read(&nin_path).unwrap();
    let amb = u32::from_be_bytes(nin[nin.len() - 8..][..4].try_into().unwrap()) as usize;
    let nsq_path = dir.join("swap.nsq");
    let mut nsq = std::fs::read(&nsq_path).unwrap();
    let count = u32::from_be_bytes(nsq[amb..amb + 4].try_into().unwrap());
    nsq[amb..amb + 4].copy_from_slice(&(count + 1).to_be_bytes());
    std::fs::write(&nsq_path, &nsq).unwrap();
    if let Some(longest) = longest {
        // The version-4 header: the version and the type, the title and the date (each a length
        // and its bytes), the number of sequences, the total length (8 bytes), the longest.
        let mut at = 8;
        for _ in 0..2 {
            let len = u32::from_be_bytes(nin[at..at + 4].try_into().unwrap()) as usize;
            at += 4 + len;
        }
        at += 12;
        assert_eq!(
            u32::from_be_bytes(nin[at..at + 4].try_into().unwrap()),
            70_000
        );
        nin[at..at + 4].copy_from_slice(&longest.to_be_bytes());
        std::fs::write(&nin_path, &nin).unwrap();
    }
    dir
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:804-832, 1565-1595
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_traceback.c:1640-1688
// RG-D2 pf DESIGN 5: on a database that NCBI fetches in parts, the traceback and the redo read
// an overrun subject's slices (`XStageSubjects::slices`) and fail only where the last one ends
// past the reach; a fence's fetch of the whole subject (`whole`) fails, and so does every read of
// the subject where NCBI fetches it whole (`held`), with the same error.
#[test]
fn the_stages_fail_an_overrun_subject_only_where_ncbi_reads_past_its_reach() {
    use super::super::x_db_stream::XStageSubjects;
    use super::super::x_subject_store::SubjectLetters;
    let dir = overrun_70k("stage", None);
    let database = TblastnDatabase::open(
        dir.join("swap").to_str().unwrap(),
        &ApplicationSettings::default(),
    )
    .unwrap();
    assert!(database.db.supports_partial_fetching().unwrap());
    let stream = database.x_stream(1, None).unwrap();
    let stage = XStageSubjects::new(SubjectLetters::Stream(&stream), [0, 0].into_iter());
    let held = stage.held(0).unwrap();
    assert_eq!(held.nt().len(), 70_000);
    drop(held);
    assert!(stage.damaged(0).unwrap());
    let whole = format!(
        "{:#}",
        stream.fetched(0, stream.traceback_fetch()).unwrap_err()
    );
    assert_eq!(whole, overrun_refusal(&dir));
    let sliced = stage
        .slices(0, |length| vec![(0, 2_000), (64_000, 66_000.min(length))])
        .unwrap();
    assert_eq!(sliced.map(|sliced| sliced.len()), Some(70_000));
    for ranges in [vec![(0, 66_001)], vec![(1_000, 2_000), (68_000, 70_000)]] {
        let Err(error) = stage.slices(0, |_| ranges.clone()) else {
            panic!("the slices {ranges:?} read past the reach")
        };
        assert_eq!(format!("{error:#}"), whole, "{ranges:?}");
    }
    assert_eq!(format!("{:#}", stage.whole(0).unwrap_err()), whole);
    drop(stage);
    drop(stream);
    drop(database);

    let whole_dir = overrun_70k("whole", Some(4_999));
    let database = TblastnDatabase::open(
        whole_dir.join("swap").to_str().unwrap(),
        &ApplicationSettings::default(),
    )
    .unwrap();
    assert!(!database.db.supports_partial_fetching().unwrap());
    let stream = database.x_stream(1, None).unwrap();
    let stage = XStageSubjects::new(SubjectLetters::Stream(&stream), [0].into_iter());
    let Err(error) = stage.held(0) else {
        panic!("a whole fetch reads past the reach")
    };
    assert_eq!(format!("{error:#}"), overrun_refusal(&whole_dir));
    assert!(!stage.damaged(0).unwrap());
    drop(stage);
    drop(stream);
    drop(database);
    std::fs::remove_dir_all(&dir).unwrap();
    std::fs::remove_dir_all(&whole_dir).unwrap();
}

/// The error of the traceback's fetch of the whole subject of `overrun_70k` in `dir` (the text of
/// every fetch of it before RG-D2 pf DESIGN 5): the volume's file as the database reader names it
/// (`ncbi_dir`: under `/private/var` on macOS).
fn overrun_refusal(dir: &std::path::Path) -> String {
    format!(
        "the ambiguity data of database sequence 0 cannot be read ({}: sequence 0: the ambiguity \
         data are shorter than their count); this database is not supported by LOSAT's TBLASTN",
        crate::utils::test_dir::ncbi_dir(dir)
            .join("swap.nsq")
            .display()
    )
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:716-772
// NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/cached_sequence.cpp:119-150
// RG-D2 pf DESIGN 5: the reports that read the aligned strings (the default table's identities
// included), and the formatter's prefetch (every format but 8, 9, 11 and 13), read a subject
// through NCBI's data loader in slices of 65536 bases up to the one that holds its last aligned
// base: an overrun subject fails only where that slice ends past the reach (bases 65536..70000
// here), with the traceback's error; reports that neither read the strings nor prefetch
// (`-outfmt 11`) do not read it, whatever letters the call asks for.
#[test]
fn the_reports_fail_an_overrun_subject_where_its_loader_slices_pass_the_reach() {
    use super::super::x_subject_store::SubjectLetters;
    let dir = overrun_70k("reports", None);
    let database = TblastnDatabase::open(
        dir.join("swap").to_str().unwrap(),
        &ApplicationSettings::default(),
    )
    .unwrap();
    let stream = database.x_stream(1, None).unwrap();
    // The traceback's read of the subject.
    stream.read(0).unwrap();
    // The reports of `outfmt` (none: the pairwise report, whose batch prefetches).
    let report = |span: (i32, i32), letters: bool, outfmt: Option<&str>| {
        let mut hitlists = vec![hitlist_at(&[(0, 50, span)])];
        let mut titles = DatabaseTitles::new();
        read_titles(
            &database,
            &hitlists,
            0,
            Default::default(),
            (&mut titles, &mut Default::default()),
        )
        .unwrap();
        let mut bytes = Vec::new();
        let formats: Vec<_> = match outfmt {
            Some(outfmt) => vec![crate::api::local_blast::FormatOutput {
                outfmt: outfmt.as_bytes(),
                refusal: crate::api::local_blast::FormatRefusal::FailsCall,
                sink: crate::api::local_blast::OutputSink::Writer(&mut bytes),
            }],
            None => Vec::new(),
        };
        reported_subjects(
            &database,
            &titles,
            &mut hitlists,
            (SubjectLetters::Stream(&stream), letters),
            ReportReading {
                formats: RunPrefetch::of(&formats).with(&formats),
                ..reading()
            },
            &[],
            false,
        )
        .map(|reported| reported.lengths)
    };
    // Frame 1: residues `s_start..s_end` are bases `3 * s_start + 1..=3 * s_end`; the last
    // base of the first slice is 65536.
    for span in [(100, 110), (21_800, 21_845)] {
        for (letters, outfmt) in [(true, None), (false, None), (true, Some("11"))] {
            let reported = report(span, letters, outfmt).unwrap();
            assert_eq!(reported, [70_000], "{span:?} {letters} {outfmt:?}");
        }
    }
    for span in [(21_800, 21_846), (22_100, 22_200), (300, 23_000)] {
        for (letters, outfmt) in [(true, None), (false, None), (false, Some("6"))] {
            let error = report(span, letters, outfmt).unwrap_err();
            let error = format!("{error:#}");
            assert_eq!(
                error,
                overrun_refusal(&dir),
                "{span:?} {letters} {outfmt:?}"
            );
        }
        for letters in [false, true] {
            let reported = report(span, letters, Some("11")).unwrap();
            assert_eq!(reported, [70_000], "{span:?} {letters}");
        }
    }
    drop(stream);
    drop(database);
    std::fs::remove_dir_all(&dir).unwrap();
}

// Review 1 of line RG item X7-1r, item 2: the batch of the held refusal of a sequence found by a
// generated id is prefetched on the model of the run cut after it (`held_batch`: the queries up to
// its end and the batches that end there; the sequence of ordinal id 0, which only the batch after
// reports, is not read, and the lists name the sequence of ordinal id 1 by its rank 0; a model
// that fails to read a sequence gives none), and only LOSAT's refusal of that prefetch is dropped
// (`loads_failure`): the batch writes no text then, and the held refusal follows the reports of
// the batches before. A refusal of another batch's prefetch is the run's, before any byte, and a
// load where NCBI crashes stops the loads of either batch (review 2 of line RG item X7-1r: an
// ordinal id other than its rank, and the model's `None`).
#[test]
fn the_held_batch_is_prefetched_on_the_run_cut_after_it() {
    use super::super::x_subject_store::SubjectLetters;
    use crate::seqdb::SeqDbError;
    let cwd = crate::utils::test_dir::temp_dir().join(format!(
        "losat-tblastn-db-held-{}-{:?}",
        crate::utils::test_dir::process_id(),
        std::thread::current().id()
    ));
    std::fs::create_dir_all(&cwd).unwrap();
    let database = open_with_taxdb("x16_ntaxid", None, &cwd);
    let stream = database.x_stream(1, None).unwrap();
    // Three batches of one query each; the second holds the refusal. The first two report the
    // sequence of ordinal id 1, the third that of ordinal id 0.
    let hitlists = vec![
        hitlist(&[(1, 50)]),
        hitlist(&[(1, 40)]),
        hitlist(&[(0, 30)]),
    ];
    let mut titles = DatabaseTitles::new();
    read_titles(
        &database,
        &hitlists,
        0,
        Default::default(),
        (&mut titles, &mut Default::default()),
    )
    .unwrap();
    let batches = [0..1, 1..2, 2..3];
    let letters = (SubjectLetters::Stream(&stream), reading());
    let cut = (&hitlists[..], &batches[..], Some(1..2), false);
    let held = held_batch(&database, &titles, cut, letters).expect("the cut run is read");
    assert_eq!(held.span, 1..2);
    assert_eq!(held.hitlists.len(), 2);
    assert_eq!(held.reported.lengths, [stream.read_length(1).unwrap()]);
    // Named by rank: the sequence of ordinal id 1 is rank 0.
    assert!(held
        .hitlists
        .iter()
        .flat_map(KappaResultHitList::lists)
        .all(|list| list.oid == 0));
    let (span, reported, hits, nullb, reports) = held.prefetched();
    assert_eq!(
        (span, hits.len(), nullb, reports),
        (&(1..2), 2, false, false)
    );
    assert!(std::ptr::eq(reported, &held.reported));
    // No held batch, no model.
    let none = (&hitlists[..], &batches[..], None, false);
    assert!(held_batch(&database, &titles, none, letters).is_none());
    // A batch past the run's hit lists has no model.
    let past = (&hitlists[..], &batches[..], Some(3..4), false);
    assert!(held_batch(&database, &titles, past, letters).is_none());
    // Nor a batch whose model fails to read a sequence (`reported_subjects`; here no title of
    // it is read).
    let untitled = (&hitlists[..], &batches[..], Some(1..2), false);
    assert!(held_batch(&database, &DatabaseTitles::new(), untitled, letters).is_none());
    let refusal = || {
        shared::taxdb_error_for_tests(SeqDbError::Unsupported {
            path: "taxdb.btd".into(),
            message: "the taxonomy record of taxid 9606 reaches past the mapped end".into(),
        })
    };
    let crash = || {
        shared::taxdb_error_for_tests(SeqDbError::TaxdbNullMap {
            path: "/d/taxdb.btd".into(),
            message: "the taxonomy record of taxid 9606 (bytes 0..9) reaches past the mapped end"
                .into(),
        })
    };
    assert!(loads_failure(Some(&held), 1..2, refusal())
        .unwrap()
        .is_none());
    for (run_held, span) in [(Some(&held), 0..1), (None, 1..2)] {
        let error = loads_failure(run_held, span, refusal()).unwrap_err();
        assert_eq!(format!("{error:#}"), format!("{:#}", refusal()));
    }
    for span in [0..1, 1..2] {
        let (stopped, error) = loads_failure(Some(&held), span.clone(), crash())
            .unwrap()
            .expect("the batch's loads stop");
        assert_eq!(stopped, span);
        assert_eq!(format!("{error:#}"), format!("{:#}", crash()));
    }
    std::fs::remove_dir_all(&cwd).unwrap();
}

// The run's prefetch answers each batch and the run at its own limit, which the run reads once
// (`RunPrefetch::off`, `RunPrefetch::prefetches_subjects`; review 5 of line RG-KB item 9b-2,
// R5a-N1), not at the environment's (unset here): a positive limit other than `INT_MAX` turns
// off the prefetch of a batch of more Seq-aligns, the limit 0 that of every batch, the pairwise
// report (no format) prefetches its subjects at any limit, and the Seq-aligns of outfmt 8 only at
// `INT_MAX`, every batch then.
#[test]
fn the_run_prefetch_answers_at_its_own_limit() {
    let unset = RunPrefetch::at(&[], None);
    assert!(!unset.off(0) && !unset.off(usize::MAX));
    let two = RunPrefetch::at(&[], Some(2));
    assert!(!two.off(2) && two.off(3));
    assert!(RunPrefetch::at(&[], Some(0)).off(0));
    assert!(!RunPrefetch::at(&[], Some(i32::MAX)).off(usize::MAX));
    for limit in [None, Some(0), Some(2), Some(i32::MAX)] {
        assert!(
            RunPrefetch::at(&[], limit).prefetches_subjects(),
            "{limit:?}"
        );
        let seq_aligns = RunPrefetch {
            format: shared::PrefetchFormat::of(8, false),
            ..RunPrefetch::at(&[], limit)
        };
        let int_max = limit == Some(i32::MAX);
        assert_eq!(seq_aligns.prefetches_subjects(), int_max, "{limit:?}");
        assert_eq!(seq_aligns.off(0), !int_max, "{limit:?}");
        assert_eq!(seq_aligns.off(usize::MAX), !int_max, "{limit:?}");
        // The walk of the reports' loads takes the prefetch of the format that reads the subjects.
        assert_eq!(seq_aligns.loads_run(3), limit.is_none() || int_max);
    }
    // The record of the batches before a batch's prefetch walks them at the run's limit too
    // (`RunPrefetch::loaded_before`; review 6, R6-N1): a batch of 3 Seq-aligns (of no query
    // here) is prefetched, which loads it whole, at the unset limit, and not at the limit 2.
    let walked = |prefetch: RunPrefetch| {
        prefetch
            .loaded_before((&[], &[0..0]), SubjectFetch::Every, shared::XmlCuts::NONE)
            .subjects(|hits, span| hits.get(span), |_, _| 3, |_, _, loads| [loads])
            .count()
    };
    assert_eq!((walked(unset), walked(two)), (1, 0));
}

// Line RG-XT unit U10 (review RV-L2RF1 F1's form, and the run's end at a report's load): the
// posts of the titles of the batches that NCBI's run reaches (`reached`, by the batch's first
// query: `tblastn_app::search`'s `batch_reached`, none after the failed batch or after the report
// whose load ended the run, `HitLoads::prefetches`), and LOSAT's held refusals only where the run
// reaches their batch: a batch's (`titled`) and the failed batch's (`failed_titled`). CLI cells
// pin the failed batch's after such a load (`tests/prefetch_stop_title_posts.rs`); none reaches
// a batch's there: with the prefetch off, LOSAT's refusal of a reported subject's title comes
// first (`shared::check_reported_title`, `shared::TitleReads::Reports`).
#[test]
fn title_posts_and_held_refusals_are_those_of_the_batches_the_run_reaches() {
    let reads = |titled: Vec<(usize, Result<shared::TitlePosts>)>| CallReads {
        database: None,
        excluded: None,
        notes: BTreeMap::new(),
        utf8: shared::CallUtf8::default(),
        titled: std::sync::Mutex::new(titled),
        failed_titled: std::sync::Mutex::new(Some((4, Err(anyhow::anyhow!("failed batch 4"))))),
        prefetch: RunPrefetch::at(&[], Some(2)),
        gapped: true,
        title_loads: Default::default(),
    };
    let posts = || {
        Ok(shared::TitlePosts {
            seq_aligns: Default::default(),
            loads: Ok(Default::default()),
        })
    };
    let firsts = |kept: Vec<(usize, crate::report::diag_log::Posts)>| {
        kept.into_iter().map(|(first, _)| first).collect::<Vec<_>>()
    };
    // The run ends at a report of the first batch: the batch of query 2, which holds a refusal,
    // and the failed batch of query 4 are not reached.
    let call = reads(vec![(0, posts()), (2, Err(anyhow::anyhow!("batch 2")))]);
    assert_eq!(
        firsts(call.take_title_posts(|first| first < 2).unwrap()),
        [0]
    );
    // It reaches the batch of query 2: its refusal, before the failed batch's.
    let call = reads(vec![(0, posts()), (2, Err(anyhow::anyhow!("batch 2")))]);
    let refusal = call.take_title_posts(|first| first < 4).unwrap_err();
    assert_eq!(refusal.to_string(), "batch 2");
    // It reaches the failed batch: its refusal; one that the run does not reach is kept.
    let call = reads(vec![(0, posts())]);
    assert_eq!(
        firsts(call.take_title_posts(|first| first < 4).unwrap()),
        [0]
    );
    let refusal = call.take_title_posts(|_| true).unwrap_err();
    assert_eq!(refusal.to_string(), "failed batch 4");
}

// Line RG-XT X7-2h unit U1b, with U10's held refusals: the posts of the titles that the failed
// batch's Seq-aligns read, and of its loads, are the failed batch's (`fail_titles`: written with
// its messages before its error, `write_failed`), not a reported batch's (`take_title_posts`);
// LOSAT's refusal of them is raised where the run reaches that batch. A batch whose prefetch
// stopped holds its own there already (`stop_titles`): `fail_titles` of a batch without an entry
// changes nothing, nor does that of a run without a failed batch (`None`).
#[test]
fn the_failed_batchs_title_posts_are_its_own_and_its_refusal_comes_where_the_run_reaches_it() {
    let reads = |titled: Vec<(usize, Result<shared::TitlePosts>)>| CallReads {
        database: None,
        excluded: None,
        notes: BTreeMap::new(),
        utf8: shared::CallUtf8::default(),
        titled: std::sync::Mutex::new(titled),
        failed_titled: std::sync::Mutex::new(None),
        prefetch: RunPrefetch::at(&[], Some(0)),
        gapped: true,
        title_loads: Default::default(),
    };
    let posts = || {
        Ok(shared::TitlePosts {
            seq_aligns: Default::default(),
            loads: Ok(Default::default()),
        })
    };
    let firsts = |kept: Vec<(usize, crate::report::diag_log::Posts)>| {
        kept.into_iter().map(|(first, _)| first).collect::<Vec<_>>()
    };
    let failed = |call: &CallReads<'_>| {
        (call.failed_titled.lock().unwrap().as_ref()).map(|(first, posts)| (*first, posts.is_ok()))
    };
    // The batch of query 2 failed after its Seq-aligns read their titles: its posts are its own.
    let call = reads(vec![(0, posts()), (2, posts()), (4, posts())]);
    call.fail_titles(Some(2));
    assert_eq!(failed(&call), Some((2, true)));
    assert_eq!(
        firsts(call.take_title_posts(|first| first <= 2).unwrap()),
        [0]
    );
    assert_eq!(failed(&call), Some((2, true)));
    // Its held refusal comes where the run reaches it, and not where a report's load ended the
    // run in a batch before it.
    let call = reads(vec![(0, posts()), (2, Err(anyhow::anyhow!("batch 2")))]);
    call.fail_titles(Some(2));
    let refusal = call.take_title_posts(|first| first <= 2).unwrap_err();
    assert_eq!(refusal.to_string(), "batch 2");
    let call = reads(vec![(0, posts()), (2, Err(anyhow::anyhow!("batch 2")))]);
    call.fail_titles(Some(2));
    assert_eq!(
        firsts(call.take_title_posts(|first| first < 2).unwrap()),
        [0]
    );
    // The batch whose prefetch stopped (`stop_titles` took its entry): nothing changes.
    let call = reads(vec![(0, posts())]);
    *call.failed_titled.lock().unwrap() = Some((2, Ok(Default::default())));
    call.fail_titles(Some(2));
    assert_eq!(failed(&call), Some((2, true)));
    assert_eq!(
        firsts(call.take_title_posts(|first| first <= 2).unwrap()),
        [0]
    );
    // A run without a failed batch: nothing changes, every batch's posts are reported ones.
    let call = reads(vec![(0, posts()), (2, posts())]);
    call.fail_titles(None);
    assert_eq!(failed(&call), None);
    assert_eq!(firsts(call.take_title_posts(|_| true).unwrap()), [0, 2]);
}
