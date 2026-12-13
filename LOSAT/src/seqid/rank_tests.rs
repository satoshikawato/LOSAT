//! Tests of `seqid::rank`'s two ranks of a `gi` id (`GiRank`).

use super::super::model::{ParsedSeqId, TextseqId};
use super::{
    best_rank_score_in, fasta_aa_score_in, fasta_na_score_in, find_best, text_score_in, GiRank,
};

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
    let ranks: [fn(GiRank, &ParsedSeqId) -> i32; 4] = [
        text_score_in,
        best_rank_score_in,
        fasta_aa_score_in,
        fasta_na_score_in,
    ];
    let defaults: Vec<i32> = ranks
        .iter()
        .map(|rank| rank(GiRank::Default, &gi))
        .collect();
    assert_eq!(defaults, [700, 510, 1200, 1200]);
    for rank in ranks {
        assert_eq!(rank(GiRank::Last, &gi), 1_000_000);
    }
    let accession = embl("CAA00001", 1);
    for rank in ranks {
        assert_eq!(
            rank(GiRank::Last, &accession),
            rank(GiRank::Default, &accession)
        );
    }
    assert_eq!(text_score_in(GiRank::Default, &accession), 102);
}

/// The choice of `FindBestChoice` among `gi|111|emb|CAA00001.1|`: the `gi` by `BestRank` with
/// NCBI's default (the Seq-align id of a database sequence), the accession by each rank with
/// `GiRank::Last` (NCBI BLAST+ 2.17.0 with `SEQ_ID_PREFER_ACCESSION_OVER_GI=1`: outfmt 16's
/// `CAA00001.1` where the default writes `gi|111`).
#[test]
fn the_accession_is_chosen_over_the_gi_with_gi_rank_last() {
    let ids = [ParsedSeqId::Gi(111), embl("CAA00001", 1)];
    let best = |rank: GiRank| find_best(&ids, |id| best_rank_score_in(rank, id));
    assert_eq!(best(GiRank::Default), Some(&ids[0]));
    assert_eq!(best(GiRank::Last), Some(&ids[1]));
    let text = |rank: GiRank| find_best(&ids, |id| text_score_in(rank, id));
    assert_eq!(text(GiRank::Default), Some(&ids[1]));
    assert_eq!(text(GiRank::Last), Some(&ids[1]));
    // A list of only a `gi` still chooses it.
    assert_eq!(
        find_best(&ids[..1], |id| best_rank_score_in(GiRank::Last, id)),
        Some(&ids[0])
    );
}

/// NCBI's default where no rank was installed (LOSAT Web, the unit tests).
#[test]
fn the_default_rank_is_ncbis_default() {
    assert_eq!(GiRank::default(), GiRank::Default);
}
