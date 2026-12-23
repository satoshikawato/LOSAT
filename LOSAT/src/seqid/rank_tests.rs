//! Tests of `seqid::rank`'s two ranks of a `gi` id (`GiRank`).

use super::super::model::{ObjectId, ParsedSeqId, TextseqId};
#[cfg(feature = "parallel")]
use super::adopt;
use super::{
    best_rank_score, best_rank_score_with, enter, entered, fasta_aa_score, fasta_na_score,
    find_best, read, settled, text_score, text_score_with, GiRank, PrintedRank, RankError,
    RankSource, Ranked, RunRank, SubjectRank,
};

/// `score` in a run of its own that starts with the rank of a `gi` `rank`.
fn in_run(
    score: fn(&ParsedSeqId) -> Result<i32, RankError>,
) -> impl Fn(GiRank, &ParsedSeqId) -> Result<i32, RankError> {
    move |rank, id| {
        let _run = enter(RunRank::new(rank));
        score(id)
    }
}

/// `text_score` in a run of its own that starts with `rank`.
fn text_score_in(rank: GiRank, id: &ParsedSeqId) -> Result<i32, RankError> {
    in_run(text_score)(rank, id)
}

/// `best_rank_score` in a run of its own that starts with `rank`.
fn best_rank_score_in(rank: GiRank, id: &ParsedSeqId) -> Result<i32, RankError> {
    in_run(best_rank_score)(rank, id)
}

/// `fasta_aa_score` in a run of its own that starts with `rank`.
fn fasta_aa_score_in(rank: GiRank, id: &ParsedSeqId) -> Result<i32, RankError> {
    in_run(fasta_aa_score)(rank, id)
}

/// `fasta_na_score` in a run of its own that starts with `rank`.
fn fasta_na_score_in(rank: GiRank, id: &ParsedSeqId) -> Result<i32, RankError> {
    in_run(fasta_na_score)(rank, id)
}

fn embl(accession: &str, version: i32) -> ParsedSeqId {
    ParsedSeqId::Embl(TextseqId {
        name: None,
        accession: Some(accession.as_bytes().to_vec()),
        release: None,
        version: Some(version),
    })
}

// NCBI reference (598d8ae6): c++/src/objects/seqloc/Seq_id.cpp:3064, 3090, 3103, 3131
// NCBI reference (598d8ae6): c++/include/objects/seqloc/Seq_id.hpp:733
/// With `GiRank::Last` a `gi` scores ten times one more than `kMaxScore` in each rank (`AdjustScore` adds
/// nothing to a `gi`); every other id keeps its score.
#[test]
fn a_gi_is_last_in_every_rank_with_gi_rank_last() {
    let gi = ParsedSeqId::Gi(111);
    let ranks: [fn(GiRank, &ParsedSeqId) -> Result<i32, RankError>; 4] = [
        text_score_in,
        best_rank_score_in,
        fasta_aa_score_in,
        fasta_na_score_in,
    ];
    let defaults: Vec<i32> = ranks
        .iter()
        .map(|rank| rank(GiRank::Default, &gi).unwrap())
        .collect();
    assert_eq!(defaults, [700, 510, 1200, 1200]);
    for rank in ranks {
        assert_eq!(rank(GiRank::Last, &gi), Ok(1_000_000));
    }
    let accession = embl("CAA00001", 1);
    for rank in ranks {
        assert_eq!(
            rank(GiRank::Last, &accession),
            rank(GiRank::Default, &accession)
        );
    }
    assert_eq!(text_score_in(GiRank::Default, &accession), Ok(102));
}

/// The choice of `FindBestChoice` among `gi|111|emb|CAA00001.1|`: the `gi` by `BestRank` with
/// NCBI's default (the Seq-align id of a database sequence), the accession by each rank with
/// `GiRank::Last` (NCBI BLAST+ 2.17.0 with `SEQ_ID_PREFER_ACCESSION_OVER_GI=1`: outfmt 16's
/// `CAA00001.1` where the default writes `gi|111`).
#[test]
fn the_accession_is_chosen_over_the_gi_with_gi_rank_last() {
    let ids = [ParsedSeqId::Gi(111), embl("CAA00001", 1)];
    let best = |rank: GiRank| find_best(&ids, |id| best_rank_score_in(rank, id)).unwrap();
    assert_eq!(best(GiRank::Default), Some(&ids[0]));
    assert_eq!(best(GiRank::Last), Some(&ids[1]));
    let text = |rank: GiRank| find_best(&ids, |id| text_score_in(rank, id)).unwrap();
    assert_eq!(text(GiRank::Default), Some(&ids[1]));
    assert_eq!(text(GiRank::Last), Some(&ids[1]));
    // A list of only a `gi` still chooses it.
    assert_eq!(
        find_best(&ids[..1], |id| best_rank_score_in(GiRank::Last, id)),
        Ok(Some(&ids[0]))
    );
}

// NCBI reference (598d8ae6): c++/src/objects/seqloc/Seq_id.cpp:3064, 3090, 3103, 3131
/// Line DBID item seqrank-junk: with an unreadable value the first rank of a `gi` of a run fails
/// and no other id's rank does (NCBI reads the parameters in the `e_Gi` arm alone), so a choice
/// among ids without a `gi` is made and one with a `gi` fails at it, as NCBI 2.17.0 with
/// `SEQ_ID_AVOID_GI=junk` writes the entries before the first with a `gi` (`blastdbcmd
/// -entry_batch`). One value of the environment is one `UnreadableParam`.
#[test]
fn only_the_rank_of_a_gi_fails_with_an_unreadable_value() {
    let exception = crate::ncbi_str::string_to_int(b"junk", 0).unwrap_err();
    let rank = GiRank::unreadable(
        "SEQ_ID_AVOID_GI",
        "AvoidGi",
        exception.clone(),
        GiRank::Default,
    );
    assert_eq!(
        rank,
        GiRank::unreadable("SEQ_ID_AVOID_GI", "AvoidGi", exception, GiRank::Default)
    );
    let GiRank::Unreadable(param) = rank else {
        panic!("an unreadable rank");
    };
    let gi = ParsedSeqId::Gi(111);
    let accession = embl("CAA00001", 1);
    for score in [
        text_score_in,
        best_rank_score_in,
        fasta_aa_score_in,
        fasta_na_score_in,
    ] {
        assert_eq!(score(rank, &gi), Err(RankError(param)));
        assert_eq!(score(rank, &accession), score(GiRank::Default, &accession));
    }
    assert_eq!(
        find_best(std::slice::from_ref(&accession), |id| text_score_in(
            rank, id
        )),
        Ok(Some(&accession))
    );
    let ids = [accession, gi];
    assert_eq!(
        find_best(&ids, |id| text_score_in(rank, id)),
        Err(RankError(param))
    );
    // A rank read already does not fail.
    assert_eq!(text_score_with(Ranked::Last, &ids[1]), Ok(1_000_000));
    assert_eq!(
        RankError(param).post(),
        "Error reading the environment variable SEQ_ID_AVOID_GI as the boolean SeqId/AvoidGi"
    );
}

// NCBI reference (598d8ae6): c++/include/corelib/impl/ncbi_param_impl.hpp:448-463
// NCBI reference (598d8ae6): c++/src/objects/seqloc/Seq_id.cpp:3404-3407
/// NCBI fails the first read of an unreadable parameter only (`eState_Error`: not read again,
/// its default kept): the first rank of a `gi` of a run fails, the later ones rank with the next
/// parameter (`SEQ_ID_AVOID_GI`'s value, read then, whose own unreadable value fails the second
/// rank) or the default (NCBI 2.17.0 blast_formatter: after the caught failure of outfmt 0's
/// first description line, its other lines rank as unset). The clones of one run share its
/// reads; a new run starts again.
#[test]
fn an_unreadable_value_fails_the_first_rank_of_a_run_only() {
    let junk = || crate::ncbi_str::string_to_int(b"junk", 0).unwrap_err();
    let avoid = GiRank::unreadable("SEQ_ID_AVOID_GI", "AvoidGi", junk(), GiRank::Default);
    let gi = ParsedSeqId::Gi(111);
    for (then, after) in [
        (GiRank::Default, Ok(510)),
        (GiRank::Last, Ok(1_000_000)),
        (avoid, Ok(510)),
    ] {
        let prefer = GiRank::unreadable(
            "SEQ_ID_PREFER_ACCESSION_OVER_GI",
            "PreferAccessionOverGi",
            junk(),
            then,
        );
        let GiRank::Unreadable(param) = prefer else {
            panic!("an unreadable rank");
        };
        let run = RunRank::new(prefer);
        std::thread::scope(|scope| {
            scope.spawn(|| {
                let _run = enter(run.clone());
                assert_eq!(
                    best_rank_score(&ParsedSeqId::Local(ObjectId::Id(1))),
                    Ok(800)
                );
                assert_eq!(best_rank_score(&gi), Err(RankError(param)));
            });
        });
        let _run = enter(run.clone());
        if let GiRank::Unreadable(second) = then {
            assert_eq!(read(), Err(RankError(second)));
        }
        assert_eq!(best_rank_score(&gi), after);
        assert_eq!(best_rank_score(&gi), after);
        let _again = enter(RunRank::new(prefer));
        assert_eq!(best_rank_score(&gi), Err(RankError(param)));
        assert_eq!(best_rank_score_with(Ranked::Default, &gi), Ok(510));
    }
}

/// A search's load reads the run's rank once where a `gi` is among a subject's ids, so its first
/// read of an unreadable value fails there and the subject keeps the rank read after it; a
/// subject without a `gi` reads nothing and keeps the run's rank (`SubjectRank::Run`), so that a
/// later rank of a `gi` outside its ids still reads the run.
#[test]
fn a_search_subject_keeps_the_rank_read_at_its_load() {
    let junk = crate::ncbi_str::string_to_int(b"junk", 0).unwrap_err();
    let prefer = GiRank::unreadable(
        "SEQ_ID_PREFER_ACCESSION_OVER_GI",
        "PreferAccessionOverGi",
        junk,
        GiRank::Last,
    );
    let GiRank::Unreadable(param) = prefer else {
        panic!("an unreadable rank");
    };
    let (gi, local) = (ParsedSeqId::Gi(111), ParsedSeqId::Local(ObjectId::Id(1)));
    let _run = enter(RunRank::new(prefer));
    assert_eq!(SubjectRank::at_load([&local]), Ok(SubjectRank::Run));
    assert_eq!(SubjectRank::at_load([&local, &gi]), Err(RankError(param)));
    let loaded = SubjectRank::at_load([&gi]);
    assert_eq!(loaded, Ok(SubjectRank::Ranked(Ranked::Last)));
    assert_eq!(loaded.map(RankSource::read), Ok(Ok(Ranked::Last)));
    assert_eq!(SubjectRank::Run.read(), Ok(Ranked::Last));
}

/// blast_formatter makes a text with the settled rank, which reads nothing, and its printing reads
/// the run's rank where its ids hold a `gi`: the first such printing fails, every later one and
/// every printing of other ids does not, and the run's rank of an `RankError` carried by a
/// writer's error is the same failure.
#[test]
fn a_printing_reads_the_run_rank_and_a_settled_rank_reads_nothing() {
    let junk = crate::ncbi_str::string_to_int(b"junk", 0).unwrap_err();
    let prefer = GiRank::unreadable(
        "SEQ_ID_PREFER_ACCESSION_OVER_GI",
        "PreferAccessionOverGi",
        junk,
        GiRank::Last,
    );
    let GiRank::Unreadable(param) = prefer else {
        panic!("an unreadable rank");
    };
    let (gi, local) = (ParsedSeqId::Gi(111), ParsedSeqId::Local(ObjectId::Id(1)));
    let _run = enter(RunRank::new(prefer));
    assert_eq!(settled(), Ranked::Last);
    assert_eq!(settled(), Ranked::Last);
    assert_eq!(PrintedRank::of([&local]).read(), Ok(()));
    assert_eq!(PrintedRank::none().read(), Ok(()));
    let failed = PrintedRank::of([&local, &gi]).read_io().unwrap_err();
    assert_eq!(RankError::of_io_error(&failed), Some(&RankError(param)));
    assert_eq!(PrintedRank::of([&gi]).read(), Ok(()));
    assert_eq!(read(), Ok(Ranked::Last));
}

/// A text made with `SubjectRank::made_noting` reads nothing of the run, and its printing reads
/// the run's rank where the making ranked a `gi` (blast_formatter's `SubjectRank::Run`) alone
/// (line DBID seqrank-junk: blast_formatter's outfmt 0 description line).
#[test]
fn a_noted_making_reads_nothing_and_its_printing_reads_where_it_ranked_a_gi() {
    let junk = crate::ncbi_str::string_to_int(b"junk", 0).unwrap_err();
    let prefer = GiRank::unreadable(
        "SEQ_ID_PREFER_ACCESSION_OVER_GI",
        "PreferAccessionOverGi",
        junk,
        GiRank::Last,
    );
    let GiRank::Unreadable(param) = prefer else {
        panic!("an unreadable rank");
    };
    let (gi, local) = (ParsedSeqId::Gi(111), ParsedSeqId::Local(ObjectId::Id(1)));
    let _run = enter(RunRank::new(prefer));
    let printed_of = |rank: super::SubjectRank, ids: &[&ParsedSeqId]| {
        rank.made_noting(|rank| {
            super::find_best(ids.iter().copied(), |id| super::text_score_with(rank, id))
        })
        .1
    };
    assert_eq!(
        printed_of(super::SubjectRank::Run, &[&local]),
        PrintedRank::none()
    );
    assert_eq!(
        printed_of(super::SubjectRank::Run, &[&local, &gi]),
        PrintedRank::of([&gi])
    );
    assert_eq!(
        printed_of(super::SubjectRank::Ranked(Ranked::Default), &[&gi]),
        PrintedRank::none()
    );
    assert_eq!(read(), Err(RankError(param)));
    assert_eq!(read(), Ok(Ranked::Last));
}

/// A read of LOSAT's own of the query input (`read_ahead`, blastx's read before the search and
/// its read again for a repeated query) reads a copy of the run's rank as at its start: it fails
/// where the run's first read fails, before the run's read and after it, and leaves the run's
/// first read failing (line DBID item seqrank-junk, sre6 row db.sre.rpt.aj.16, whose read before
/// the search took the run's one failure).
#[test]
fn a_read_ahead_reads_a_copy_of_the_run_rank_at_its_start() {
    let junk = crate::ncbi_str::string_to_int(b"junk", 0).unwrap_err();
    let prefer = GiRank::unreadable(
        "SEQ_ID_PREFER_ACCESSION_OVER_GI",
        "PreferAccessionOverGi",
        junk,
        GiRank::Last,
    );
    let GiRank::Unreadable(param) = prefer else {
        panic!("an unreadable rank");
    };
    let _run = enter(RunRank::new(prefer));
    {
        let _ahead = enter(super::read_ahead());
        assert_eq!(read(), Err(RankError(param)));
        assert_eq!(read(), Ok(Ranked::Last));
    }
    assert_eq!(read(), Err(RankError(param)));
    {
        let _again = enter(super::read_ahead());
        assert_eq!(read(), Err(RankError(param)));
    }
    assert_eq!(read(), Ok(Ranked::Last));
    // A readable value reads the same in the copy.
    let _readable = enter(RunRank::new(GiRank::Last));
    let _ahead = enter(super::read_ahead());
    assert_eq!(read(), Ok(Ranked::Last));
}

/// The reads that the reading of the queries made ahead and that failed there wait for their batch
/// (`defer_query_reads`): a load of an earlier batch makes the run's first read and fails, as
/// NCBI's batch 1 load does where the first query with a `gi` is in batch 2 (review 3 B2, probe
/// p1); the batch that reads the query makes its read before its loads (`read_queries_before`); a
/// run that declares no batch makes them before any other read, and `failures_left` counts them
/// as made (line DBID item seqrank-batch-order).
#[test]
fn the_query_reads_made_ahead_wait_for_their_batch() {
    let junk = crate::ncbi_str::string_to_int(b"junk", 0).unwrap_err();
    let prefer = GiRank::unreadable(
        "SEQ_ID_PREFER_ACCESSION_OVER_GI",
        "PreferAccessionOverGi",
        junk,
        GiRank::Last,
    );
    let GiRank::Unreadable(param) = prefer else {
        panic!("an unreadable rank");
    };
    let gi = [ParsedSeqId::Gi(111)];
    // The first query with a `gi` is the second record, read by batch 2 (records 1..).
    {
        let _run = enter(RunRank::new(prefer));
        super::defer_query_reads(&[1]);
        assert_eq!(super::failures_left(), 0);
        super::read_queries_before(1);
        assert_eq!(SubjectRank::at_load(&gi), Err(RankError(param)));
        super::read_queries_before(usize::MAX);
        assert_eq!(read(), Ok(Ranked::Last));
    }
    // It is the first record: batch 1 reads it before its loads.
    {
        let _run = enter(RunRank::new(prefer));
        super::defer_query_reads(&[0]);
        super::read_queries_before(1);
        assert_eq!(
            SubjectRank::at_load(&gi),
            Ok(SubjectRank::Ranked(Ranked::Last))
        );
    }
    // No batch declared: the reads made ahead come first, as the reading's own did.
    {
        let _run = enter(RunRank::new(prefer));
        super::defer_query_reads(&[5]);
        assert_eq!(
            SubjectRank::at_load(&gi),
            Ok(SubjectRank::Ranked(Ranked::Last))
        );
    }
    {
        let _run = enter(RunRank::new(prefer));
        super::defer_query_reads(&[5]);
        assert_eq!(read(), Ok(Ranked::Last));
    }
    // The reading of the queries notes where its copy's reads failed.
    {
        let _run = enter(RunRank::new(prefer));
        let input = b">lcl|q1\nACDE\n>gi|999|ref|NP_1.1|\n\n".to_vec();
        let config = crate::blastinput::fasta_reader::ReaderConfig::query("BLASTP", true, false)
            .with_parse_deflines(true);
        let mut source =
            crate::blastinput::fasta_reader::FastaInputSource::from_bytes(&input, config);
        let read = crate::blastinput::fasta_reader::read_queries_ahead(&mut source);
        assert_eq!(read.records.len(), 1);
        assert_eq!(super::failures_left(), 0);
        super::read_queries_before(1);
        assert_eq!(SubjectRank::at_load(&gi), Err(RankError(param)));
    }
}

/// NCBI's default where no rank was installed (LOSAT Web, the unit tests).
#[test]
fn the_default_rank_is_ncbis_default() {
    assert_eq!(GiRank::default(), GiRank::Default);
}

// Line DBID item seqrank-env (fix round 1): the rank is a run's. A thread ranks with the rank it
// entered (a library call's) until the guard drops, which gives back the rank it had; without one
// it ranks with the command line's process's, else NCBI's default (the unit tests install none).
#[test]
fn a_thread_ranks_with_the_rank_it_entered_until_the_guard_drops() {
    std::thread::spawn(|| {
        assert_eq!(entered(), None);
        assert_eq!(read(), Ok(Ranked::Default));
        let gi = ParsedSeqId::Gi(111);
        {
            let _call = enter(RunRank::new(GiRank::Last));
            assert_eq!(read(), Ok(Ranked::Last));
            assert_eq!(best_rank_score(&gi), Ok(1_000_000));
            {
                let _inner = enter(RunRank::new(GiRank::Default));
                assert_eq!(entered(), Some(RunRank::new(GiRank::Default)));
                assert_eq!(best_rank_score(&gi), Ok(510));
            }
            assert_eq!(entered(), Some(RunRank::new(GiRank::Last)));
        }
        assert_eq!(entered(), None);
        assert_eq!(best_rank_score(&gi), Ok(510));
    })
    .join()
    .unwrap();
}

/// Two calls at once on two threads each rank with their own rank, and a worker of a call's pool
/// takes its call's (`adopt`, `utils::threading::with_search_pool`; a build with threads).
#[test]
fn two_calls_at_once_rank_with_their_own_ranks() {
    let both = std::sync::Barrier::new(2);
    std::thread::scope(|scope| {
        for (rank, read_as) in [
            (GiRank::Default, Ranked::Default),
            (GiRank::Last, Ranked::Last),
        ] {
            let both = &both;
            scope.spawn(move || {
                let _call = enter(RunRank::new(rank));
                both.wait();
                assert_eq!(read(), Ok(read_as));
                #[cfg(feature = "parallel")]
                {
                    let call = entered();
                    std::thread::spawn(move || {
                        assert_eq!(read(), Ok(Ranked::Default));
                        adopt(call);
                        assert_eq!(read(), Ok(read_as));
                    })
                    .join()
                    .unwrap();
                }
                both.wait();
                assert_eq!(read(), Ok(read_as));
            });
        }
    });
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_aux.cpp:1155-1170
/// The post of a failed rank at the start of the run's end (`cli::NativeError::rank`) splits from
/// `CATCH_ALL`'s report, for any program's name or none (blast_formatter's), as NCBI's handler
/// saves them, two messages (NCBI BLAST+ 2.17.0 -outfmt 11 of the rows db.sre.*.db.lcl.pj.11,
/// `LOSAT/tests/fixtures/db_search/db.sre.bp.db.lcl.pj.11.out`); a text without that post, or
/// with the post of another program's spelling, does not split.
#[test]
fn the_post_of_a_failed_rank_splits_from_the_report() {
    let junk = || crate::ncbi_str::string_to_int(b"junk", 0).unwrap_err();
    let GiRank::Unreadable(param) = GiRank::unreadable(
        "SEQ_ID_PREFER_ACCESSION_OVER_GI",
        "PreferAccessionOverGi",
        junk(),
        GiRank::Default,
    ) else {
        panic!("an unreadable rank");
    };
    let rank = RankError(param);
    // `CATCH_ALL`'s report of the conversion's exception.
    let caught = crate::cli::NativeError::exception(&junk()).message;
    for program in ["blastp", "BLASTN", "deltablast", ""] {
        let ended = crate::cli::NativeError::rank(program, &rank);
        let post = rank.post_line(program);
        let (split, report) = RankError::split_post(&ended.message);
        assert_eq!(split, Some(&post[..post.len() - 1]), "{program:?}");
        assert_eq!(report, &ended.message[post.len()..], "{program:?}");
        assert_eq!(report, &caught[..], "{program:?}");
    }
    let report = caught;
    assert_eq!(RankError::split_post(&report), (None, &report[..]));
    let upper = [
        b"Error: [BLASTP] ".as_slice(),
        rank.post().as_bytes(),
        b"\n".as_slice(),
        report.as_slice(),
    ]
    .concat();
    assert_eq!(RankError::split_post(&upper), (None, &upper[..]));
}
