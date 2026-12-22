//! Tests of `seqid::rank`'s two ranks of a `gi` id (`GiRank`).

use super::super::model::{ParsedSeqId, TextseqId};
#[cfg(feature = "parallel")]
use super::adopt;
use super::{
    adjust_score, base_best_rank_score, base_fasta_aa_score, base_fasta_na_score, base_text_score,
    best_rank_score, enter, entered, find_best, gi_rank, GiRank, RankError,
};

/// `text_score` with the rank of a `gi` `rank`.
fn text_score_in(rank: GiRank, id: &ParsedSeqId) -> Result<i32, RankError> {
    Ok(adjust_score(id, base_text_score(|| rank, id)?))
}

/// `best_rank_score` with the rank of a `gi` `rank`.
fn best_rank_score_in(rank: GiRank, id: &ParsedSeqId) -> Result<i32, RankError> {
    Ok(adjust_score(id, base_best_rank_score(|| rank, id)?))
}

/// `fasta_aa_score` with the rank of a `gi` `rank`.
fn fasta_aa_score_in(rank: GiRank, id: &ParsedSeqId) -> Result<i32, RankError> {
    Ok(adjust_score(id, base_fasta_aa_score(|| rank, id)?))
}

/// `fasta_na_score` with the rank of a `gi` `rank`.
fn fasta_na_score_in(rank: GiRank, id: &ParsedSeqId) -> Result<i32, RankError> {
    Ok(adjust_score(id, base_fasta_na_score(|| rank, id)?))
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
/// Line DBID item seqrank-junk: with an unreadable value every rank of a `gi` fails and no other
/// id's rank does (NCBI reads the parameters in the `e_Gi` arm alone), so a choice among ids
/// without a `gi` is made and one with a `gi` fails at it, as NCBI 2.17.0 with
/// `SEQ_ID_AVOID_GI=junk` writes the entries before the first with a `gi` (`blastdbcmd
/// -entry_batch`). One value of the environment is one `UnreadableParam`.
#[test]
fn only_the_rank_of_a_gi_fails_with_an_unreadable_value() {
    let exception = crate::ncbi_str::string_to_int(b"junk", 0).unwrap_err();
    let rank = GiRank::unreadable("SEQ_ID_AVOID_GI", "AvoidGi", exception.clone());
    assert_eq!(
        rank,
        GiRank::unreadable("SEQ_ID_AVOID_GI", "AvoidGi", exception)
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
        find_best(&[accession.clone()], |id| text_score_in(rank, id)),
        Ok(Some(&accession))
    );
    let ids = [accession, gi];
    assert_eq!(
        find_best(&ids, |id| text_score_in(rank, id)),
        Err(RankError(param))
    );
    assert_eq!(
        RankError(param).post(),
        "Error reading the environment variable SEQ_ID_AVOID_GI as the boolean SeqId/AvoidGi"
    );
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
        assert_eq!(gi_rank(), GiRank::Default);
        let gi = ParsedSeqId::Gi(111);
        {
            let _call = enter(GiRank::Last);
            assert_eq!(gi_rank(), GiRank::Last);
            assert_eq!(best_rank_score(&gi), Ok(1_000_000));
            {
                let _inner = enter(GiRank::Default);
                assert_eq!(entered(), Some(GiRank::Default));
                assert_eq!(best_rank_score(&gi), Ok(510));
            }
            assert_eq!(entered(), Some(GiRank::Last));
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
        for rank in [GiRank::Default, GiRank::Last] {
            let both = &both;
            scope.spawn(move || {
                let _call = enter(rank);
                both.wait();
                assert_eq!(gi_rank(), rank);
                #[cfg(feature = "parallel")]
                {
                    let call = entered();
                    std::thread::spawn(move || {
                        assert_eq!(gi_rank(), GiRank::Default);
                        adopt(call);
                        assert_eq!(gi_rank(), rank);
                    })
                    .join()
                    .unwrap();
                }
                both.wait();
                assert_eq!(gi_rank(), rank);
            });
        }
    });
}
