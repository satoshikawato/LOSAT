//! The ranks by which NCBI chooses one Seq-id of a list (`FindBestChoice`): `Score` (also
//! `WorstRank`, the `TextScore`), which the formatters use for the id they show, and
//! `BestRank`, which picks the Seq-align id of a database sequence (`defline_set`).
//!
//! The rank of a `gi` id depends on two parameters of NCBI's, which the environment variables
//! `SEQ_ID_PREFER_ACCESSION_OVER_GI` and `SEQ_ID_AVOID_GI` set (Seq_id.cpp:3393-3413): when either
//! is true, a `gi` id is the worst of each rank here (`GiRank::Last`). NCBI reads them once, at
//! their first use, for the whole process. LOSAT's one reader is the application start of the
//! process (`blastinput::ncbi_environment::ApplicationStart::of_process`, the command line's and
//! the library's), which installs the rank for the process here (`install`); LOSAT Web, which
//! has no environment, installs none and keeps NCBI's default (`GiRank::Default`). (The registry
//! spellings of the two parameters are refused by `ncbi_environment`.)

use std::sync::OnceLock;

use super::model::ParsedSeqId;

// NCBI reference (598d8ae6): c++/src/objects/seqloc/Seq_id.cpp:3393-3413
// NCBI reference (598d8ae6): c++/include/objects/seqloc/Seq_id.hpp:733
/// Where a `gi` id stands in NCBI's ranks of Seq-ids (`CSeq_id::PreferAccessionOverGi`).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum GiRank {
    /// Both parameters false (NCBI's default): each rank gives a `gi` its own score.
    #[default]
    Default,
    /// `PreferAccessionOverGi` or `AvoidGi` true: a `gi` scores one more than `kMaxScore` in every rank,
    /// after every other id.
    Last,
}

/// The rank of the process (`install`), read where a rank is computed (`gi_rank`): NCBI's
/// parameters are process-wide and read once. A write-once cell, as the crate keeps the other
/// settings of a process's start (`ncbi_environment`'s `TERMINAL_STDERR`): every rank function
/// reads it, and passing the value through each of their callers would change about 180 call
/// sites without changing a result.
static GI_RANK: OnceLock<GiRank> = OnceLock::new();

/// Installs `rank` as the rank of this process. Only the application start of the process calls
/// it (`ApplicationStart::of_process`); the first call holds, as NCBI keeps the value its first
/// read of the parameters gave.
pub fn install(rank: GiRank) {
    let _ = GI_RANK.set(rank);
}

/// The installed rank, NCBI's default where none was installed (LOSAT Web, unit tests).
fn gi_rank() -> GiRank {
    GI_RANK.get().copied().unwrap_or_default()
}

// NCBI reference (598d8ae6): c++/include/objects/seqloc/Seq_id.hpp:733
/// One more than `kMaxScore`, the score of a `gi` in each rank with `GiRank::Last`.
const GI_LAST_SCORE: i32 = 99_999 + 1;

/// The base score `default` of a `gi` id in a rank, or `GI_LAST_SCORE` with `GiRank::Last`.
fn gi_score(rank: GiRank, default: i32) -> i32 {
    match rank {
        GiRank::Default => default,
        GiRank::Last => GI_LAST_SCORE,
    }
}

// NCBI reference (598d8ae6): c++/src/objects/seqloc/Seq_id.cpp:3039-3077
fn base_text_score(rank: GiRank, id: &ParsedSeqId) -> i32 {
    match id {
        ParsedSeqId::Other(_)
        | ParsedSeqId::Swissprot(_)
        | ParsedSeqId::Pir(_)
        | ParsedSeqId::Pdb(_)
        | ParsedSeqId::Genbank(_)
        | ParsedSeqId::Embl(_)
        | ParsedSeqId::Ddbj(_)
        | ParsedSeqId::Tpg(_)
        | ParsedSeqId::Tpe(_)
        | ParsedSeqId::Tpd(_) => 10,
        ParsedSeqId::Gpipe(_) | ParsedSeqId::NamedAnnotTrack(_) | ParsedSeqId::Prf(_) => 20,
        ParsedSeqId::Patent(_) => 50,
        ParsedSeqId::Local(_) => 50,
        ParsedSeqId::General(_) => 60,
        ParsedSeqId::Gi(_) => gi_score(rank, 70),
        ParsedSeqId::Giim(_) | ParsedSeqId::Gibbmt(_) | ParsedSeqId::Gibbsq(_) => 1000,
    }
}

// NCBI reference (598d8ae6): c++/src/objects/seqloc/Seq_id.cpp:3080-3093
fn base_best_rank_score(rank: GiRank, id: &ParsedSeqId) -> i32 {
    match id {
        ParsedSeqId::General(_) | ParsedSeqId::Local(_) => 80,
        ParsedSeqId::Gibbsq(_) | ParsedSeqId::Gibbmt(_) | ParsedSeqId::Giim(_) => 70,
        ParsedSeqId::NamedAnnotTrack(_) => 69,
        ParsedSeqId::Gpipe(_) => 68,
        ParsedSeqId::Patent(_) => 67,
        ParsedSeqId::Other(_) => 65,
        ParsedSeqId::Gi(_) => gi_score(rank, 51),
        _ => 60,
    }
}

// NCBI reference (598d8ae6): c++/src/objects/seqloc/Seq_id.cpp:3195-3221
/// `AdjustScore` without `fRequireAccessions` (the ranks below do not set it).
fn adjust_score(id: &ParsedSeqId, base_score: i32) -> i32 {
    let mut score = base_score * 10;
    if let ParsedSeqId::General(dbtag) = id {
        if dbtag.db == b"TRACE" {
            score += 5;
        }
    } else if let Some(text_id) = id.textseq() {
        if text_id.version.is_none() {
            score += 4;
        }
        if text_id.accession.is_none() {
            score += 3;
        }
        if text_id.name.is_none() {
            score += 2;
        }
    }
    score
}

// NCBI reference (598d8ae6): c++/include/objects/seqloc/Seq_id.hpp:753-779
/// `CSeq_id::Score` (= `WorstRank`, `TextScore`) with the process's rank of a `gi`
/// (`install`): lower is better.
pub fn text_score(id: &ParsedSeqId) -> i32 {
    text_score_in(gi_rank(), id)
}

/// `text_score` with the rank of a `gi` `rank`.
fn text_score_in(rank: GiRank, id: &ParsedSeqId) -> i32 {
    adjust_score(id, base_text_score(rank, id))
}

/// `CSeq_id::BestRank` (`BestRankScore`) with the process's rank of a `gi`: lower is better.
pub fn best_rank_score(id: &ParsedSeqId) -> i32 {
    best_rank_score_in(gi_rank(), id)
}

/// `best_rank_score` with the rank of a `gi` `rank`.
fn best_rank_score_in(rank: GiRank, id: &ParsedSeqId) -> i32 {
    adjust_score(id, base_best_rank_score(rank, id))
}

// NCBI reference (598d8ae6): c++/src/objects/seqloc/Seq_id.cpp:3126-3153
fn base_fasta_aa_score(rank: GiRank, id: &ParsedSeqId) -> i32 {
    match id {
        ParsedSeqId::Giim(_) => 255,
        ParsedSeqId::Local(_) => 230,
        ParsedSeqId::Gi(_) => gi_score(rank, 120),
        ParsedSeqId::General(dbtag) => {
            if [&b"TMSMART"[..], b"BankIt", b"NCBIFILE"].contains(&dbtag.db.as_slice()) {
                240
            } else {
                90
            }
        }
        ParsedSeqId::Patent(_) => 80,
        ParsedSeqId::Prf(_) => 70,
        ParsedSeqId::Pdb(_) => 50,
        ParsedSeqId::Gibbsq(_) => 42,
        ParsedSeqId::Gibbmt(_) => 41,
        ParsedSeqId::Genbank(_) => 40,
        ParsedSeqId::Pir(_) => 30,
        ParsedSeqId::Swissprot(_) => 20,
        ParsedSeqId::Other(_) => 15,
        _ => 60,
    }
}

// NCBI reference (598d8ae6): c++/src/objects/seqloc/Seq_id.cpp:3096-3124
fn base_fasta_na_score(rank: GiRank, id: &ParsedSeqId) -> i32 {
    match id {
        ParsedSeqId::Giim(_)
        | ParsedSeqId::Pir(_)
        | ParsedSeqId::Swissprot(_)
        | ParsedSeqId::Prf(_) => 255,
        ParsedSeqId::Local(_) => 230,
        ParsedSeqId::Gi(_) => gi_score(rank, 120),
        ParsedSeqId::General(dbtag) => {
            if [&b"TMSMART"[..], b"BankIt", b"NCBIFILE"].contains(&dbtag.db.as_slice()) {
                240
            } else {
                100
            }
        }
        ParsedSeqId::Patent(_) => 90,
        ParsedSeqId::Pdb(_) => 80,
        ParsedSeqId::Gibbsq(_) => 72,
        ParsedSeqId::Gibbmt(_) => 71,
        ParsedSeqId::Genbank(_) => 70,
        ParsedSeqId::Other(_) => 15,
        _ => 20,
    }
}

/// `CSeq_id::FastaAARank` (`FastaAAScore`) with the process's rank of a `gi`: the id
/// `CFastaOstream` writes first for a protein; lower is better.
pub fn fasta_aa_score(id: &ParsedSeqId) -> i32 {
    fasta_aa_score_in(gi_rank(), id)
}

/// `fasta_aa_score` with the rank of a `gi` `rank`.
fn fasta_aa_score_in(rank: GiRank, id: &ParsedSeqId) -> i32 {
    adjust_score(id, base_fasta_aa_score(rank, id))
}

/// `CSeq_id::FastaNARank` (`FastaNAScore`): the same for a nucleotide.
pub fn fasta_na_score(id: &ParsedSeqId) -> i32 {
    fasta_na_score_in(gi_rank(), id)
}

/// `fasta_na_score` with the rank of a `gi` `rank`.
fn fasta_na_score_in(rank: GiRank, id: &ParsedSeqId) -> i32 {
    adjust_score(id, base_fasta_na_score(rank, id))
}

// NCBI reference (598d8ae6): c++/include/corelib/ncbiutil.hpp:224-258
/// `FindBestChoice` of `ids` with `score`: the first id with the lowest score; `None` for no ids.
pub fn find_best<'a>(
    ids: impl IntoIterator<Item = &'a ParsedSeqId>,
    score: impl Fn(&ParsedSeqId) -> i32,
) -> Option<&'a ParsedSeqId> {
    let mut best = None;
    let mut best_score = i32::MAX;
    for id in ids {
        let value = score(id);
        if value < best_score {
            best = Some(id);
            best_score = value;
        }
    }
    best
}

#[cfg(test)]
#[path = "rank_tests.rs"]
mod tests;
