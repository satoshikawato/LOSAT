use super::*;

// DECISIONS 3 Q8 of line DBID: NCBI's choice of the Seq-ids of a database with parsed
// Seq-ids depends on SEQ_ID_PREFER_ACCESSION_OVER_GI and SEQ_ID_AVOID_GI.
#[test]
fn a_seq_id_variable_refuses_a_database_with_parsed_seqids_only() {
    let path = |name: &str| {
        std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
            .join(name)
            .to_str()
            .expect("fixture path is UTF-8")
            .to_string()
    };
    let settings = ApplicationSettings {
        seq_id_rank_variable: Some("SEQ_ID_PREFER_ACCESSION_OVER_GI"),
        ..ApplicationSettings::default()
    };
    let parsed = path("tests/db_search/ids/nucl_v5");
    TblastnDatabase::open(&parsed, &ApplicationSettings::default())
        .expect("a database with parsed Seq-ids opens");
    let Err(error) = TblastnDatabase::open(&parsed, &settings) else {
        panic!("a database with parsed Seq-ids opened with SEQ_ID_PREFER_ACCESSION_OVER_GI")
    };
    assert_eq!(
        format!("{error:#}"),
        "the environment variable SEQ_ID_PREFER_ACCESSION_OVER_GI, which changes the Seq-ids that NCBI BLAST+ chooses for a database with parsed Seq-ids, is not supported by LOSAT's TBLASTN"
    );
    TblastnDatabase::open(path("tests/seqdb/db/nucl_v4"), &settings)
        .expect("a database without parsed Seq-ids opens with SEQ_ID_PREFER_ACCESSION_OVER_GI");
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
    let mut db = SeqDb::open_in(
        path.to_str().unwrap().as_bytes(),
        SeqType::Nucleotide,
        &search,
    )
    .unwrap();
    db.read_name_records(path.to_str().unwrap().as_bytes(), false)
        .unwrap();
    TblastnDatabase {
        statistics: db.statistics().unwrap(),
        db,
        name: name.as_bytes().to_vec(),
        taxdb: shared::TaxdbRun::default(),
        parsed_seqids: true,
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
        read_titles(&database, &hitlists, 0, Default::default(), &mut titles).unwrap();
        reported_subjects(
            &database,
            &titles,
            &mut hitlists,
            (SubjectLetters::Stream(&stream), letters),
            reading(),
            &[],
            false,
            &Default::default(),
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
        read_titles(database, &hitlists, 0, Default::default(), &mut titles).unwrap();
        let reported = reported_subjects(
            database,
            &titles,
            &mut hitlists,
            (SubjectLetters::Stream(&stream), true),
            reading(),
            &[],
            false,
            &Default::default(),
        )
        .unwrap();
        let messages = database.prefetch_messages(&reported, &hitlists, SubjectFetch::Every);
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
    use crate::blastinput::fasta_reader::believed::BelievedIds;
    use crate::report::query_bioseq::{FoundShown, QueryRecordRef};
    let id = crate::seqid::parse::parse_ids(b"gb|AAQ00001.1|", 0, &mut |_| {})
        .unwrap()
        .into_iter()
        .flatten()
        .collect::<Vec<_>>();
    let mut keys = Vec::new();
    for id in &id {
        crate::seqid::defline_set::scope_keys(id, &mut keys);
    }
    let query = BelievedIds::new(id, crate::report::archive::bioseq::SeqLocStrand::Unknown);
    let record = |h: usize| {
        (h == 0).then_some(QueryRecordRef {
            believed: Some(&query),
            local_id: "",
            title: b"query",
            length: 10,
            letters: &[],
        })
    };
    let mut seen = FoundShown::default();
    let keys = crate::seqid::relation::ReportedKeys {
        own: keys,
        ..Default::default()
    };
    seen.note(0, 5, (&keys, &query.ids[0]), 0..1, 0..1, record, true)
        .unwrap();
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
        read_titles(&database, &hitlists, 0, Default::default(), &mut titles).unwrap();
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
            &Default::default(),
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
    read_titles(&database, &hitlists, 0, Default::default(), &mut titles).unwrap();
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

// NCBI reference (598d8ae6): c++/src/app/blast/tblastn_app.cpp:294-303
// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:716-772
// Line RG-XT item X7-2h PR 2, TTW: `title_stop` checks each format on its own reading rather than
// the union's, so a `FailsAlone` outfmt 0 records its null-mapped stop without cutting the run for
// outfmt 11, and an all-`FailsCall` call defers to an earlier format's `reported_subjects` refusal
// (Q1) while cutting at outfmt 0 when outfmt 0 comes first.
#[test]
fn title_stop_judges_each_format_as_its_run_alone() {
    use super::super::x_subject_store::SubjectLetters;
    use crate::api::local_blast::{FormatOutput, FormatRefusal, OutputSink};
    let cwd = crate::utils::test_dir::temp_dir().join(format!(
        "losat-tblastn-db-title-stop-{}-{:?}",
        crate::utils::test_dir::process_id(),
        std::thread::current().id()
    ));
    std::fs::create_dir_all(&cwd).unwrap();
    let database = open_with_taxdb("tchar/tc_pst_n", Some("btd_empty"), &cwd);
    let stream = database.x_stream(1, None).unwrap();
    let hitlists = vec![hitlist(&[]), hitlist(&[(0, 50), (2, 40)])];
    let mut titles = DatabaseTitles::new();
    read_titles(&database, &hitlists, 0, Default::default(), &mut titles).unwrap();
    let spans = [0..1, 1..2];
    let context = ReportContext {
        limit: None,
        call: (&[], false),
        pairwise: Some(crate::report::pairwise::PairwiseReading {
            sort: Default::default(),
            shown: crate::report::db_subject::Shown {
                descriptions: 500,
                alignments: 250,
            },
        }),
        gapped: true,
        seen: Default::default(),
    };
    let make_formats = |specs: &[(&'static [u8], bool)]| -> Vec<FormatOutput<'static>> {
        specs
            .iter()
            .map(|&(outfmt, fails_alone)| FormatOutput {
                outfmt,
                refusal: if fails_alone {
                    FormatRefusal::FailsAlone
                } else {
                    FormatRefusal::FailsCall
                },
                sink: OutputSink::Stdout,
            })
            .collect()
    };
    let mut web = make_formats(&[(b"6", true), (b"7", true), (b"11", false), (b"0", true)]);
    let prefetch = RunPrefetch::at(&web, None);
    let stop = title_stop(
        (
            Some(&database),
            &titles,
            SubjectLetters::Stream(&stream),
            prefetch,
            context,
            false,
        ),
        &mut web,
        &hitlists,
        &spans,
        None,
    )
    .unwrap();
    assert!(stop.is_none(), "FailsAlone outfmt 0 does not cut the call");
    assert!(!web[0].refusal.refused() && !web[1].refusal.refused() && !web[2].refusal.refused());
    let err0 = web[3]
        .refusal
        .take_refused()
        .expect("outfmt 0 failed alone");
    assert!(
        err0.to_string()
            .contains("reaches past the mapped end of the file (0 bytes)"),
        "{err0:#}"
    );
    for specs in [
        [
            (b"6".as_slice(), false),
            (b"7", false),
            (b"11", false),
            (b"0", false),
        ],
        [
            (b"11".as_slice(), false),
            (b"6", false),
            (b"7", false),
            (b"0", false),
        ],
    ] {
        let mut formats = make_formats(&specs);
        let prefetch = RunPrefetch::at(&formats, None);
        let err = title_stop(
            (
                Some(&database),
                &titles,
                SubjectLetters::Stream(&stream),
                prefetch,
                context,
                false,
            ),
            &mut formats,
            &hitlists,
            &spans,
            None,
        )
        .expect_err("earlier FailsCall outfmt 6 fails with its own reported_subjects refusal (Q1)");
        assert!(
            err.to_string().contains("stored title with a byte outside"),
            "{err:#}"
        );
    }
    let mut zero_first =
        make_formats(&[(b"0", false), (b"6", false), (b"7", false), (b"11", false)]);
    let prefetch = RunPrefetch::at(&zero_first, None);
    let (stopped_span, err) = title_stop(
        (
            Some(&database),
            &titles,
            SubjectLetters::Stream(&stream),
            prefetch,
            context,
            false,
        ),
        &mut zero_first,
        &hitlists,
        &spans,
        None,
    )
    .unwrap()
    .expect("outfmt 0 first cuts and fails the batch");
    assert_eq!(stopped_span, 1..2);
    assert!(
        err.to_string()
            .contains("reaches past the mapped end of the file (0 bytes)"),
        "{err:#}"
    );
    drop(stream);
    drop(database);
    std::fs::remove_dir_all(&cwd).unwrap();
}

// NCBI reference (598d8ae6): c++/src/app/blast/tblastn_app.cpp:294-303
// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:716-772
// Line RG-XT item X7-2h PR 2, TTW: `held_batch` models the first staying format's prefetch alone
// (`ReportReading::first_live`), so `[8, 6]` keeps outfmt 8's `SeqAligns` title reading on OID 0's
// replaced title instead of refusing at outfmt 6's `Prefetched`, `[6, 0]` keeps outfmt 6's
// non-pairwise reading on OID 2's null-mapped source in `btd_empty`, and a leading format that
// already failed alone yields to the first staying format.
#[test]
fn held_batch_reads_the_first_staying_format_alone() {
    use super::super::x_subject_store::SubjectLetters;
    use crate::api::local_blast::{FormatOutput, FormatRefusal, OutputSink};
    let cwd = crate::utils::test_dir::temp_dir().join(format!(
        "losat-tblastn-db-held-live-{}-{:?}",
        crate::utils::test_dir::process_id(),
        std::thread::current().id()
    ));
    std::fs::create_dir_all(&cwd).unwrap();
    let database = open_with_taxdb("tchar/tc_pst_n", Some("btd_empty"), &cwd);
    let stream = database.x_stream(1, None).unwrap();
    let hitlists_replaced = vec![hitlist(&[]), hitlist(&[(0, 50), (1, 40)])];
    let hitlists_null = vec![hitlist(&[]), hitlist(&[(1, 50), (2, 40)])];
    let mut titles = DatabaseTitles::new();
    read_titles(
        &database,
        &hitlists_replaced,
        0,
        Default::default(),
        &mut titles,
    )
    .unwrap();
    read_titles(
        &database,
        &hitlists_null,
        0,
        Default::default(),
        &mut titles,
    )
    .unwrap();
    let spans = [0..1, 1..2];
    fn make_reading<'a>(formats: &'a [FormatOutput<'static>]) -> ReportReading<'a, 'static> {
        ReportReading {
            formats: RunPrefetch::at(formats, None).with(formats),
            call: (&[], false),
            pairwise: Some(crate::report::pairwise::PairwiseReading {
                sort: Default::default(),
                shown: crate::report::db_subject::Shown {
                    descriptions: 500,
                    alignments: 250,
                },
            }),
            gapped: true,
            seen: Default::default(),
        }
    }
    // 1. `[8, 6]` on OID 0 (replaced parsed title): outfmt 6 alone refuses at `Prefetched`, while
    // `[8, 6]` and `[6(Refused), 8]` read outfmt 8's `SeqAligns` alone and keep `Some(HeldBatch)`.
    let cut_replaced = (&hitlists_replaced[..], &spans[..], Some(1..2), false);
    let only_six = [FormatOutput {
        outfmt: b"6",
        refusal: FormatRefusal::FailsCall,
        sink: OutputSink::Stdout,
    }];
    assert!(
        held_batch(
            &database,
            &titles,
            cut_replaced.clone(),
            (SubjectLetters::Stream(&stream), make_reading(&only_six)),
        )
        .is_none(),
        "outfmt 6 alone refuses OID 0's replaced parsed title"
    );
    let eight_then_six = [
        FormatOutput {
            outfmt: b"8",
            refusal: FormatRefusal::FailsCall,
            sink: OutputSink::Stdout,
        },
        FormatOutput {
            outfmt: b"6",
            refusal: FormatRefusal::FailsAlone,
            sink: OutputSink::Stdout,
        },
    ];
    assert!(
        held_batch(
            &database,
            &titles,
            cut_replaced.clone(),
            (
                SubjectLetters::Stream(&stream),
                make_reading(&eight_then_six),
            ),
        )
        .is_some(),
        "[8, 6] reads first live outfmt 8 alone instead of union TitleNotes::whole"
    );
    let refused_six_then_eight = [
        FormatOutput {
            outfmt: b"6",
            refusal: FormatRefusal::Refused(anyhow::anyhow!("earlier failure")),
            sink: OutputSink::Stdout,
        },
        FormatOutput {
            outfmt: b"8",
            refusal: FormatRefusal::FailsCall,
            sink: OutputSink::Stdout,
        },
    ];
    assert!(
        held_batch(
            &database,
            &titles,
            cut_replaced,
            (
                SubjectLetters::Stream(&stream),
                make_reading(&refused_six_then_eight),
            ),
        )
        .is_some(),
        "staying outfmt 8 after refused outfmt 6 reads outfmt 8 alone"
    );
    // 2. `[6, 0]` on OID 2 (null-mapped source in `btd_empty`): outfmt 0 alone refuses pairwise
    // source, while `[6, 0]` and `[0(Refused), 6]` keep outfmt 6's held-batch prefetch model.
    let cut_null = (&hitlists_null[..], &spans[..], Some(1..2), false);
    let only_zero = [FormatOutput {
        outfmt: b"0",
        refusal: FormatRefusal::FailsCall,
        sink: OutputSink::Stdout,
    }];
    assert!(
        held_batch(
            &database,
            &titles,
            cut_null.clone(),
            (SubjectLetters::Stream(&stream), make_reading(&only_zero)),
        )
        .is_none(),
        "outfmt 0 alone refuses OID 2's null-mapped taxdb source"
    );
    let six_then_zero = [
        FormatOutput {
            outfmt: b"6",
            refusal: FormatRefusal::FailsCall,
            sink: OutputSink::Stdout,
        },
        FormatOutput {
            outfmt: b"0",
            refusal: FormatRefusal::FailsAlone,
            sink: OutputSink::Stdout,
        },
    ];
    assert!(
        held_batch(
            &database,
            &titles,
            cut_null.clone(),
            (
                SubjectLetters::Stream(&stream),
                make_reading(&six_then_zero),
            ),
        )
        .is_some(),
        "first live outfmt 6 keeps its held-batch prefetch model despite trailing outfmt 0"
    );
    let refused_zero_then_six = [
        FormatOutput {
            outfmt: b"0",
            refusal: FormatRefusal::Refused(anyhow::anyhow!("earlier failure")),
            sink: OutputSink::Stdout,
        },
        FormatOutput {
            outfmt: b"6",
            refusal: FormatRefusal::FailsCall,
            sink: OutputSink::Stdout,
        },
    ];
    assert!(
        held_batch(
            &database,
            &titles,
            cut_null,
            (
                SubjectLetters::Stream(&stream),
                make_reading(&refused_zero_then_six),
            ),
        )
        .is_some(),
        "staying outfmt 6 after refused outfmt 0 keeps its held-batch prefetch model"
    );
    drop(stream);
    drop(database);
    std::fs::remove_dir_all(&cwd).unwrap();
}
