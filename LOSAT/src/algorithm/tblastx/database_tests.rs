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
        TblastxDatabase::open_restricted(
            name.as_bytes(),
            settings,
            None,
            None,
            &mut crate::report::archive::RunDiagnostics::new(&mut std::io::sink(), None),
            crate::blastinput::app::Program::Tblastx,
            None,
        )
    };
    let settings = ApplicationSettings {
        seq_id_rank_variable: Some("SEQ_ID_PREFER_ACCESSION_OVER_GI"),
        ..ApplicationSettings::default()
    };
    let parsed = path("tests/db_search/ids/nucl_v5");
    assert!(
        TblastxDatabase::open(&parsed, &ApplicationSettings::default())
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
        "the environment variable SEQ_ID_PREFER_ACCESSION_OVER_GI, which changes the Seq-ids that NCBI BLAST+ chooses for a database with parsed Seq-ids, is not supported by LOSAT's TBLASTX"
    );
    let unparsed = open_restricted(&path("tests/seqdb/db/nucl_v4"), &settings)
        .expect("a database without parsed Seq-ids opens with SEQ_ID_PREFER_ACCESSION_OVER_GI");
    unparsed
        .read_at_formatter()
        .expect("a database without parsed Seq-ids is read with SEQ_ID_PREFER_ACCESSION_OVER_GI");
    assert!(!unparsed.parsed_seqids());
}

// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_setup.c:904-911
// An alias file's `LENGTH` of 2^32 letters or more over the 16 sequences of
// `tests/db_search/taxfilter/tfn` (`tests/db_search/dbcounts`, row db.cnt.avg2p32.tx) is
// NCBI's `Int8` on every target, wasm32's 32-bit `usize` included: the database opens with
// its whole total.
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
            TblastxDatabase::open(path.to_str().unwrap(), &ApplicationSettings::default())
                .unwrap_or_else(|error| panic!("{name}: {error:#}"));
        let numbers = database.numbers(None);
        assert_eq!(
            (numbers.total, numbers.count, numbers.link_total),
            (total, 16, total),
            "{name}"
        );
    }
}

/// The fixture database `name` of `tests/db_search`, with the taxonomy database variant
/// `taxdb` of `tests/seqdb/taxdb` (`None`: none) as `BLASTDB`, from the directory `cwd`.
fn open_with_taxdb(name: &str, taxdb: Option<&str>, cwd: &std::path::Path) -> TblastxDatabase {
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
    TblastxDatabase {
        formatter_reads: shared::FormatterReads::filled(
            db.has_parsed_seqids().unwrap(),
            db.statistics().unwrap(),
        ),
        db,
        name: name.as_bytes().to_vec(),
        taxdb: shared::TaxdbRun::default(),
        program: "TBLASTX",
    }
}

/// A reported hit of the batch's first query on the database sequence `ordinal`.
fn hit_on(ordinal: u32) -> TblastxHsp {
    TblastxHsp {
        hit: crate::common::Hit {
            identity: 100.0,
            length: 10,
            mismatch: 0,
            gapopen: 0,
            q_start: 1,
            q_end: 30,
            s_start: 1,
            s_end: 30,
            e_value: 1e-9,
            bit_score: 50.0,
            num_ident: 10,
            query_frame: 1,
            query_length: 0,
            q_idx: 0,
            s_idx: ordinal,
            raw_score: 100,
            sort_query_offset: 0,
            sort_query_end: 10,
            sort_subject_offset: 0,
            sort_subject_end: 10,
            has_sort_offsets: true,
            gap_info: None,
            num_positives: 10,
        },
        subject_frame: 1,
        num: 1,
    }
}

// DBID hr2c3 review 1 (S1): how far the HSPs of each rank reach on its bases, in one pass over
// the reported hits (subjects named by rank): the highest base of their places, on either strand.
#[test]
fn the_reach_of_each_rank_is_its_highest_base_in_one_pass() {
    let mut minus = hit_on(0);
    (minus.hit.s_start, minus.hit.s_end) = (40, 12);
    let reaches = held_reaches(&[minus, hit_on(0), hit_on(2)], 3);
    assert_eq!(reaches, [40, 0, 30]);
}

// DBID item T: a batch's prefetch looks up the sequences that its reported hits name, once
// per volume and taxid over the batches of a run, and opens the taxonomy database at the
// run's first lookup; nothing without `taxdb.bti`. `x16_ntaxid_99990` (two sequences of
// taxid 99990) with `offset_last_past_end` (the last entry, 99990, is past the end of
// `taxdb.btd`), `x16_ntaxid` (taxid 9606) with `bad_magic`.
#[test]
fn the_prefetch_looks_up_the_reported_sequences_once_per_run() {
    let cwd = crate::utils::test_dir::temp_dir().join(format!(
        "losat-tblastx-db-prefetch-{}-{:?}",
        crate::utils::test_dir::process_id(),
        std::thread::current().id()
    ));
    std::fs::create_dir_all(&cwd).unwrap();
    let text = |database: &TblastxDatabase, ordinals: &[u32]| -> String {
        let ordered: Vec<TblastxHsp> = ordinals.iter().map(|&ordinal| hit_on(ordinal)).collect();
        let mut titles = DatabaseTitles::new();
        read_titles(
            database,
            &ordered,
            0,
            Default::default(),
            (&mut titles, &mut Default::default()),
        )
        .unwrap();
        String::from_utf8(prefetch_messages(database, &ordered, &titles).unwrap()).unwrap()
    };
    let database = open_with_taxdb("x16_ntaxid_99990", Some("offset_last_past_end"), &cwd);
    assert!(database.taxdb_found());
    // A batch without reported hits fetches nothing: the taxonomy database is not opened.
    assert_eq!(text(&database, &[]), "");
    // Two hits on sequence 1 and one on sequence 0, all of taxid 99990: one lookup.
    let warned = crate::seqdb::taxdb::tests::short_btd_fixture("tblastx");
    assert_eq!(text(&database, &[1, 1, 0]), warned);
    // Once a run: nothing in a later batch.
    assert_eq!(text(&database, &[0, 1]), "");
    let database = open_with_taxdb("x16_ntaxid", Some("bad_magic"), &cwd);
    assert_eq!(
        text(&database, &[1, 0]),
        "Error: [tblastx] Error: Tax database file has wrong magic number.\n"
    );
    let database = open_with_taxdb("x16_ntaxid", None, &cwd);
    assert!(!database.taxdb_found());
    assert_eq!(text(&database, &[0, 1]), "");
    std::fs::remove_dir_all(&cwd).unwrap();
}

// Review 2 of line DBID pfoff-3, L5: TBLASTX's model of what one query's pairwise report reads
// (`pairwise_read_order` of the query's hits in report order) is the writer's group of the
// rows that `report::pairwise_hits` makes of those hits (`x_pairwise_par::writer_reads`), for
// every sort and count.
#[test]
fn the_pairwise_reads_are_those_of_the_writers_rows() {
    use crate::algorithm::tblastx::report::{pairwise_hits, seqalign_identities, SubjectLetters};
    use crate::blastinput::fasta_reader::FastaRecord;
    use crate::blastinput::seq_range::Placements;
    use crate::utils::genetic_code::GeneticCode;
    let hsp =
        |s_idx: u32, raw_score: i32, e_value: f64, offset: usize, num_ident: usize| TblastxHsp {
            hit: crate::common::Hit {
                identity: 0.0,
                length: 10,
                mismatch: 0,
                gapopen: 0,
                q_start: 1,
                q_end: 30,
                s_start: 1,
                s_end: 30,
                e_value,
                bit_score: raw_score as f64 / 2.0,
                num_ident,
                query_frame: 1,
                query_length: 0,
                q_idx: 0,
                s_idx,
                raw_score,
                sort_query_offset: offset,
                sort_query_end: offset + 10,
                sort_subject_offset: offset,
                sort_subject_end: offset + 10,
                has_sort_offsets: true,
                gap_info: None,
                num_positives: 0,
            },
            subject_frame: 1,
            num: 1,
        };
    let ordered = [
        hsp(0, 50, 1e-9, 4, 3),
        hsp(0, 30, 1e-6, 0, 9),
        hsp(1, 60, 1e-12, 2, 1),
        hsp(2, 20, 1e-3, 1, 8),
        hsp(2, 40, 1e-7, 6, 5),
    ];
    // Long enough for the residues of every HSP (offsets up to 16 residues).
    let letters = b"ATGGCTAAACTGGAAGGTCCATTTAGCCGAATGGCTAAACTGGAAGGTCCATTTAGCCGAATGGCT";
    let queries = [FastaRecord::new("q", b"q", letters)];
    let subjects: Vec<FastaRecord> = (0..3)
        .map(|_| FastaRecord::new("s", b"s", letters))
        .collect();
    let code = GeneticCode::from_id(1);
    let placements = Placements::default();
    let identities = seqalign_identities(&ordered);
    let rows = pairwise_hits(
        &ordered,
        Some(&identities),
        &queries,
        &subjects,
        SubjectLetters::Records(&subjects),
        Default::default(),
        &[super::super::blast_engine::TblastxQueryStats::default()],
        &code,
        &code,
        &placements,
        &[],
        (
            &placements,
            crate::blastinput::seq_range::KeptSearched::none(),
        ),
        Default::default,
        None,
    );
    let titles = DatabaseTitles::new();
    // Line DBID item s7sort, review 2 note a: subjects 0 and 1 as two `-subject` records whose
    // Seq-align ids match, which the writer joins in one hit (`db_subject::joins_in_hit`), and so
    // does the model; two hits where it joined copies of one record only.
    let parsed = crate::report::db_subject::records_joined_in_hit();
    let in_hit = crate::report::db_subject::rank_search_joins(&parsed);
    for hits in [None, Some(0), Some(1), Some(2), Some(3), Some(4)] {
        for hsps in [None, Some(0), Some(1), Some(2), Some(3), Some(4)] {
            for (descriptions, alignments) in [(0, 0), (1, 2), (2, 1), (500, 500)] {
                let reading = crate::report::pairwise::PairwiseReading {
                    sort: crate::report::hit_sort::ReportSort { hits, hsps },
                    joining_sorts: [None; 2],
                    shown: crate::report::db_subject::Shown {
                        descriptions,
                        alignments,
                    },
                };
                assert_eq!(
                    pairwise_read_order(
                        &ordered,
                        |ordinal| titled_parsed(&titles, ordinal),
                        reading
                    ),
                    crate::report::x_pairwise_par::writer_reads(
                        &rows,
                        (|_, _| false, |_, _| false),
                        reading,
                        true,
                        None
                    ),
                    "{reading:?}"
                );
                let joined = pairwise_read_order(
                    &ordered,
                    |ordinal| parsed.get(ordinal).and_then(Option::as_deref),
                    reading,
                );
                assert_eq!(
                    joined,
                    crate::report::x_pairwise_par::writer_reads(&rows, in_hit, reading, true, None),
                    "{reading:?}"
                );
                // One hit, its subjects in the order of its HSPs, in which the alignments load
                // their ids.
                // NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:3085-3097
                // 1's HSP has the best score and the best E-value: it is first by score
                // (`-sorthsps 1`, and `-sorthits 1`, whose comparison sorts the HSPs too, :1303)
                // and, of the HSPs of one query and subject start, by those starts (2 and 4,
                // whose ties the E-value decides, :1426, :1453); it has the lowest percent
                // identity (3).
                let hit = match (hits, hsps) {
                    (_, Some(1 | 2 | 4)) | (Some(1), None | Some(0)) => [1, 0],
                    _ => [0, 1],
                };
                assert!(joined.hits.iter().any(|s| s[..] == hit), "{reading:?}");
            }
        }
    }
}

// Line WPUB SORT22 (review 3 of #2167, B2 and S7): TBLASTX's walk gives one report per query of
// the call, a query without hits one without entries, so that the number by which the writer asks
// a query-anchored section's rows (`report::pairwise`'s `HitRows`: the call's query index)
// names that query's report, as BLASTP's, BLASTN's and TBLASTN's walks do. `ids/nsort_so` holds
// gb|JHT00001.1| (0) and the held gb|JHT00001| (1); the call's queries are [q0 without hits, q1,
// q2], each with hits on both, one batch each: q0's and q1's prefetch (0 and 2 Seq-aligns at
// limit 2), q2's reads one by one (3, as if a third were reported). The held sequence is a Bioseq
// of its own in q1's report, whose prefetch loaded the subjects, and the hit's in q2's (NCBI
// 2.17.0, `-db nsort_so` with `PRE_FETCH_SEQS_LIMIT=3`, outfmt 1 and `-out`: two Bioseqs where
// the batch was prefetched, one where it was read one by one). With the reports of the queries
// with hits alone ([q1, q2]), report 1 was q2's: q1's held sequence took the hit's row (0).
#[test]
fn a_query_without_hits_keeps_the_numbers_of_the_reports_after_it() {
    let cwd = crate::utils::test_dir::temp_dir().join(format!(
        "losat-tblastx-db-numbers-{}-{:?}",
        crate::utils::test_dir::process_id(),
        std::thread::current().id()
    ));
    std::fs::create_dir_all(&cwd).unwrap();
    let database = open_with_taxdb("ids/nsort_so", None, &cwd);
    let ordered: Vec<TblastxHsp> = [(1, 0), (1, 1), (2, 0), (2, 1)]
        .into_iter()
        .map(|(query, ordinal)| {
            let mut hsp = hit_on(ordinal);
            hsp.hit.q_idx = query;
            hsp
        })
        .collect();
    let mut titles = DatabaseTitles::new();
    let mut subjects = shared::BatchSubjects::default();
    let read = (&mut titles, &mut subjects);
    read_titles(&database, &ordered, 0, Default::default(), read).unwrap();
    let counts: [usize; 3] = [0, 2, 3];
    let prefetch = shared::BatchPrefetch::at(
        Some(2),
        shared::PrefetchFormat::of(1, false),
        counts.len(),
        0,
        &[0..1, 1..2, 2..3],
        (
            |span: std::ops::Range<usize>| counts[span].iter().sum(),
            |_| false,
        ),
    );
    let reading = crate::report::pairwise::PairwiseReading {
        sort: crate::report::hit_sort::ReportSort {
            hits: None,
            hsps: None,
        },
        joining_sorts: [None; 2],
        shown: crate::report::db_subject::Shown {
            descriptions: 500,
            alignments: 250,
        },
    };
    let (loads, _) = hit_loads(
        &database.db,
        &ordered,
        (&prefetch, Default::default()),
        (
            after_throw(["1"], &[], false),
            Some(reading),
            crate::report::db_subject::LoadsBefore::none(),
            (counts.len(), 0),
        ),
        &titles,
        &|hsp| hsp.hit.num_ident,
    );
    // The row that each report's loads note for the held sequence, its own where they note none.
    let row = |report| loads.anchored_row_in(report, 1).flatten().unwrap_or(1);
    assert_eq!([row(1), row(2)], [1, 0]);
    std::fs::remove_dir_all(&cwd).unwrap();
}

// The number of a report in the walk of the call's loads is its query in the call: of three
// queries, each a batch, the first has no hit, the second's report throws at `npig1`'s sequence,
// whose Seq-id's lookup throws, and the scope of the third's batch finds it as that query.
#[test]
fn the_number_of_a_report_is_its_query() {
    use crate::blastinput::fasta_reader::believed::BelievedIds;
    use crate::report::query_bioseq::{FoundShown, QueryRecordRef};
    let cwd = crate::utils::test_dir::temp_dir();
    let database = open_with_taxdb("t5/npig1", None, &cwd);
    let ordered: &[TblastxHsp] = &[1, 2].map(|query| {
        let mut hsp = hit_on(0);
        hsp.hit.q_idx = query;
        hsp
    });
    let mut titles = DatabaseTitles::new();
    let read = (&mut titles, &mut shared::BatchSubjects::default());
    read_titles(&database, ordered, 0, Default::default(), read).unwrap();
    let id = crate::seqid::parse::parse_ids(b"gnl|PIG|x001", 0, &mut |_| {})
        .unwrap()
        .into_iter()
        .flatten()
        .collect::<Vec<_>>();
    let mut own = Vec::new();
    for id in &id {
        crate::seqid::defline_set::scope_keys(id, &mut own);
    }
    let query = BelievedIds::new(id, crate::report::archive::bioseq::SeqLocStrand::Unknown);
    let record = |holder: usize| {
        (holder == 2).then_some(QueryRecordRef {
            believed: Some(&query),
            local_id: "",
            title: b"other query",
            length: 360,
            letters: &[],
            source: None,
        })
    };
    let keys = crate::seqid::relation::ReportedKeys {
        own,
        ..Default::default()
    };
    let mut found = FoundShown::default();
    found
        .note(2, 0, (&keys, &query.ids[0]), 2..3, 2..3, record, false)
        .unwrap();
    let seen = found.numbered_from(0);
    let prefetch = batches_prefetch(
        shared::PrefetchFormat::of(6, false),
        (ordered, &titles, seen),
        3,
        &[0..1, 1..2, 2..3],
    );
    let (loads, _) = hit_loads(
        &database.db,
        ordered,
        (&prefetch, seen),
        (
            after_throw(["6 qseqid slen"], &[], false),
            None,
            crate::report::db_subject::LoadsBefore::none(),
            (3, 0),
        ),
        &titles,
        &|hsp| hsp.hit.num_ident,
    );
    for query in 0..3 {
        let read = loads.prefetch_of_report(query).unwrap();
        assert_eq!(read.batch, Some(query));
    }
    assert!(loads.prefetch_of_report(3).is_none());
    assert!(loads.thrown_in(1, 0).is_some());
    assert!(loads.found(2, 0) && !loads.found(1, 0));
    assert!(loads.thrown_in(2, 0).is_none());
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:900-908
// The store of a subject whose record is a holder's says so, also at the subject's places
// (`ReportedStore::placed`): a table of `nident` alone does not count its letters where the
// engine's count is 0 (`tabular::write_tblastx_tabular`, `TabularSpec::keeps_engine_count`).
#[test]
fn the_store_of_a_holder_is_told_from_the_subjects_own() {
    use crate::algorithm::tblastx::report::SubjectLetters;
    let own = |letters: &[u8]| {
        let store = Arc::new(PackedNucleotide::from_subject_letters(letters).expect("letters"));
        ReportedStore {
            shown: Arc::clone(&store),
            engine: store,
            held: false,
        }
    };
    let subject = own(b"ACGTACGTACGT");
    let holder = own(b"TTTTTTTTTTTT").holding(&subject);
    assert!(Arc::ptr_eq(&holder.engine, &subject.engine));
    let placed = own(b"TTTTTTTT").placed(12).holding(&subject);
    let stores = [subject, holder, placed];
    let letters = SubjectLetters::Database {
        lengths: &[12, 12, 12],
        own_lengths: &[],
        stores: &stores,
        bioseqs: &[],
    };
    let held: Vec<bool> = (0..4).map(|s_idx| letters.reads_holder(s_idx)).collect();
    assert_eq!(held, [false, true, true, false]);
    assert!(!SubjectLetters::Records(&[]).reads_holder(0));
}
