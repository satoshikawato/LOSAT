//! The ranks by which NCBI chooses one Seq-id of a list (`FindBestChoice`): `Score` (also
//! `WorstRank`, the `TextScore`), which the formatters use for the id they show, and
//! `BestRank`, which picks the Seq-align id of a database sequence (`defline_set`).
//!
//! The rank of a `gi` id depends on two parameters of NCBI's, which the environment variables
//! `SEQ_ID_PREFER_ACCESSION_OVER_GI` and `SEQ_ID_AVOID_GI` set (Seq_id.cpp:3393-3413): when either
//! is true, a `gi` id is the worst of each rank here (`GiRank::Last`). NCBI reads them once, at
//! their first use, for the whole process, which is one run. LOSAT's rank is a setting of a run:
//! the application start's (`blastinput::ncbi_environment::ApplicationSettings::gi_rank`), which
//! the command line's process installs for itself (`install`, `cli::main_entry`) and a library
//! call enters for the threads that run it (`enter`: `api::start::CallStart::enter`, the tools'
//! `ncbi_app::run_app` and makeblastdb's run; `utils::threading::with_search_pool` hands it to the
//! workers of the call's searches, `adopt`). Two calls in one process, one after the other or at
//! once on several threads, each rank with their own start's value. LOSAT Web, which has no
//! environment, ranks with NCBI's default (`GiRank::Default`). (The registry spellings of the two
//! parameters are refused by `ncbi_environment`.)

use std::cell::Cell;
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

/// The rank of the command line's process, its one run (`install`).
static PROCESS: OnceLock<GiRank> = OnceLock::new();

thread_local! {
    /// The rank of the library call whose code this thread runs (`enter`, `adopt`).
    static CURRENT: Cell<Option<GiRank>> = const { Cell::new(None) };
}

/// Installs `rank` as the rank of the command line's process, its one run (`cli::main_entry`,
/// after the start); the first call holds, as NCBI keeps the value of its first read.
pub fn install(rank: GiRank) {
    let _ = PROCESS.set(rank);
}

/// This thread runs a run of the rank `rank` (a library call's) until the guard is dropped,
/// which gives the thread back the rank it had.
pub fn enter(rank: GiRank) -> RankGuard {
    RankGuard {
        before: CURRENT.with(|current| current.replace(Some(rank))),
    }
}

/// The guard of `enter`.
#[must_use]
pub struct RankGuard {
    before: Option<GiRank>,
}

impl Drop for RankGuard {
    fn drop(&mut self) {
        CURRENT.with(|current| current.set(self.before));
    }
}

/// The rank of the library call that this thread runs (`None`: the command line's), to hand to
/// the threads that work for the same run (`adopt`).
pub fn entered() -> Option<GiRank> {
    CURRENT.with(Cell::get)
}

/// A thread made for one search of a run (a worker of its pool, `with_search_pool`) takes that
/// run's rank (`entered` on the thread that made it) for the rest of its life. A build without
/// threads makes no such thread.
#[cfg(feature = "parallel")]
pub fn adopt(rank: Option<GiRank>) {
    CURRENT.with(|current| current.set(rank));
}

/// The rank of the run whose code this thread runs: the library call's that it entered, else
/// the command line's process's, else NCBI's default (LOSAT Web, unit tests).
pub fn gi_rank() -> GiRank {
    entered()
        .or_else(|| PROCESS.get().copied())
        .unwrap_or_default()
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
/// `CSeq_id::Score` (= `WorstRank`, `TextScore`) with the run's rank of a `gi`
/// (`gi_rank`): lower is better.
pub fn text_score(id: &ParsedSeqId) -> i32 {
    text_score_in(gi_rank(), id)
}

/// `text_score` with the rank of a `gi` `rank`.
fn text_score_in(rank: GiRank, id: &ParsedSeqId) -> i32 {
    adjust_score(id, base_text_score(rank, id))
}

/// `CSeq_id::BestRank` (`BestRankScore`) with the run's rank of a `gi`: lower is better.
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

/// `CSeq_id::FastaAARank` (`FastaAAScore`) with the run's rank of a `gi`: the id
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
