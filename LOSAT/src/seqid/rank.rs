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
    /// The first of the two variables that NCBI reads holds a value that it cannot read as a
    /// boolean (`junk`, `99999999999`): NCBI throws where it first ranks a `gi`, so each rank of a
    /// `gi` fails here (`RankError`) and the ranks of other ids read no setting.
    Unreadable(&'static UnreadableParam),
}

/// The variable of an unreadable `GiRank` and the exception with which NCBI's read of it fails
/// (`NStr::StringToInt`'s, `ncbi_str::string_to_int`).
#[derive(Debug, PartialEq, Eq)]
pub struct UnreadableParam {
    /// The environment variable (`SEQ_ID_PREFER_ACCESSION_OVER_GI` or `SEQ_ID_AVOID_GI`).
    pub variable: &'static str,
    /// NCBI's name of its parameter (`PreferAccessionOverGi` or `AvoidGi`).
    pub param: &'static str,
    /// The exception of the conversion of the value.
    pub exception: crate::ncbi_exception::NcbiException,
}

/// The values of `GiRank::Unreadable` made so far, one per variable and exception: a run setting
/// is copied to every thread of its run (`enter`, `adopt`), so it holds a `'static` reference, and
/// a process keeps one copy of each distinct value that it met (bounded by the values of its
/// environment, not by its runs).
static UNREADABLE: std::sync::Mutex<Vec<&'static UnreadableParam>> =
    std::sync::Mutex::new(Vec::new());

impl GiRank {
    /// The rank of a run whose variable `variable` (NCBI's parameter `param`) holds a value whose
    /// conversion fails with `exception`.
    pub fn unreadable(
        variable: &'static str,
        param: &'static str,
        exception: crate::ncbi_exception::NcbiException,
    ) -> GiRank {
        let wanted = UnreadableParam {
            variable,
            param,
            exception,
        };
        let mut known = UNREADABLE
            .lock()
            .unwrap_or_else(std::sync::PoisonError::into_inner);
        if let Some(&param) = known.iter().find(|&&param| *param == wanted) {
            return GiRank::Unreadable(param);
        }
        let param: &'static UnreadableParam = Box::leak(Box::new(wanted));
        known.push(param);
        GiRank::Unreadable(param)
    }
}

// NCBI reference (598d8ae6): c++/include/corelib/impl/ncbi_param_impl.hpp:448-463
/// The failure of a rank of a `gi` in a run whose rank is `GiRank::Unreadable`: NCBI posts
/// `Error reading CParam value SeqId/<param>` and throws the conversion's exception, which ends
/// the program where its handler catches it (`post`, `exception`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct RankError(pub &'static UnreadableParam);

impl RankError {
    /// The text of NCBI's post, in LOSAT's words (no `Error: ` or program's name before it).
    pub fn post(&self) -> String {
        format!(
            "Error reading the environment variable {} as the boolean SeqId/{}",
            self.0.variable, self.0.param
        )
    }

    /// The exception that NCBI throws after the post.
    pub fn exception(&self) -> &'static crate::ncbi_exception::NcbiException {
        &self.0.exception
    }
}

impl std::fmt::Display for RankError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(&self.post())
    }
}

impl std::error::Error for RankError {}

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

/// The base score `default` of a `gi` id in a rank, or `GI_LAST_SCORE` with `GiRank::Last`: the
/// one place that reads the run's rank (`rank`, called for a `gi` only, as NCBI reads its
/// parameters in the `e_Gi` arm alone), so that the ranks of other ids read no setting.
fn gi_score(rank: impl FnOnce() -> GiRank, default: i32) -> Result<i32, RankError> {
    match rank() {
        GiRank::Default => Ok(default),
        GiRank::Last => Ok(GI_LAST_SCORE),
        GiRank::Unreadable(param) => Err(RankError(param)),
    }
}

// NCBI reference (598d8ae6): c++/src/objects/seqloc/Seq_id.cpp:3039-3077
fn base_text_score(rank: impl FnOnce() -> GiRank, id: &ParsedSeqId) -> Result<i32, RankError> {
    Ok(match id {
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
        ParsedSeqId::Gi(_) => gi_score(rank, 70)?,
        ParsedSeqId::Giim(_) | ParsedSeqId::Gibbmt(_) | ParsedSeqId::Gibbsq(_) => 1000,
    })
}

// NCBI reference (598d8ae6): c++/src/objects/seqloc/Seq_id.cpp:3080-3093
fn base_best_rank_score(rank: impl FnOnce() -> GiRank, id: &ParsedSeqId) -> Result<i32, RankError> {
    Ok(match id {
        ParsedSeqId::General(_) | ParsedSeqId::Local(_) => 80,
        ParsedSeqId::Gibbsq(_) | ParsedSeqId::Gibbmt(_) | ParsedSeqId::Giim(_) => 70,
        ParsedSeqId::NamedAnnotTrack(_) => 69,
        ParsedSeqId::Gpipe(_) => 68,
        ParsedSeqId::Patent(_) => 67,
        ParsedSeqId::Other(_) => 65,
        ParsedSeqId::Gi(_) => gi_score(rank, 51)?,
        _ => 60,
    })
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
pub fn text_score(id: &ParsedSeqId) -> Result<i32, RankError> {
    Ok(adjust_score(id, base_text_score(gi_rank, id)?))
}

/// `CSeq_id::BestRank` (`BestRankScore`) with the run's rank of a `gi`: lower is better.
pub fn best_rank_score(id: &ParsedSeqId) -> Result<i32, RankError> {
    Ok(adjust_score(id, base_best_rank_score(gi_rank, id)?))
}

// NCBI reference (598d8ae6): c++/src/objects/seqloc/Seq_id.cpp:3126-3153
fn base_fasta_aa_score(rank: impl FnOnce() -> GiRank, id: &ParsedSeqId) -> Result<i32, RankError> {
    Ok(match id {
        ParsedSeqId::Giim(_) => 255,
        ParsedSeqId::Local(_) => 230,
        ParsedSeqId::Gi(_) => gi_score(rank, 120)?,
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
    })
}

// NCBI reference (598d8ae6): c++/src/objects/seqloc/Seq_id.cpp:3096-3124
fn base_fasta_na_score(rank: impl FnOnce() -> GiRank, id: &ParsedSeqId) -> Result<i32, RankError> {
    Ok(match id {
        ParsedSeqId::Giim(_)
        | ParsedSeqId::Pir(_)
        | ParsedSeqId::Swissprot(_)
        | ParsedSeqId::Prf(_) => 255,
        ParsedSeqId::Local(_) => 230,
        ParsedSeqId::Gi(_) => gi_score(rank, 120)?,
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
    })
}

/// `CSeq_id::FastaAARank` (`FastaAAScore`) with the run's rank of a `gi`: the id
/// `CFastaOstream` writes first for a protein; lower is better.
pub fn fasta_aa_score(id: &ParsedSeqId) -> Result<i32, RankError> {
    Ok(adjust_score(id, base_fasta_aa_score(gi_rank, id)?))
}

/// `CSeq_id::FastaNARank` (`FastaNAScore`): the same for a nucleotide.
pub fn fasta_na_score(id: &ParsedSeqId) -> Result<i32, RankError> {
    Ok(adjust_score(id, base_fasta_na_score(gi_rank, id)?))
}

// NCBI reference (598d8ae6): c++/include/corelib/ncbiutil.hpp:224-258
/// `FindBestChoice` of `ids` with `score`: the first id with the lowest score; `None` for no ids;
/// `Err` at the first score that fails (a rank of a `gi` in a run whose rank is unreadable,
/// `RankError`), where NCBI's exception leaves the loop.
pub fn find_best<'a, E>(
    ids: impl IntoIterator<Item = &'a ParsedSeqId>,
    score: impl Fn(&ParsedSeqId) -> Result<i32, E>,
) -> Result<Option<&'a ParsedSeqId>, E> {
    let mut best = None;
    let mut best_score = i32::MAX;
    for id in ids {
        let value = score(id)?;
        if value < best_score {
            best = Some(id);
            best_score = value;
        }
    }
    Ok(best)
}

/// The ranks of the sites that do not carry a `RankError` to their program's end yet (line DBID
/// item seqrank-junk, migrated program by program): until the last site carries it, the start
/// refuses an unreadable value (`blastinput::ncbi_environment::gi_rank_of`), so these never meet
/// one; `grep unmigrated` lists the sites left.
pub mod unmigrated {
    use super::{ParsedSeqId, RankError};

    /// The value of a rank (or of a printing that ranks) at a site that does not carry the
    /// error yet.
    pub fn infallible<T>(result: Result<T, RankError>) -> T {
        result.expect("the start refuses an unreadable SEQ_ID_* value until every rank site carries the error")
    }

    /// `super::text_score` of a site that does not carry the error yet.
    pub fn text_score(id: &ParsedSeqId) -> i32 {
        infallible(super::text_score(id))
    }

    /// `super::best_rank_score` of a site that does not carry the error yet.
    pub fn best_rank_score(id: &ParsedSeqId) -> i32 {
        infallible(super::best_rank_score(id))
    }

    /// `super::fasta_aa_score` of a site that does not carry the error yet.
    pub fn fasta_aa_score(id: &ParsedSeqId) -> i32 {
        infallible(super::fasta_aa_score(id))
    }

    /// `super::fasta_na_score` of a site that does not carry the error yet.
    pub fn fasta_na_score(id: &ParsedSeqId) -> i32 {
        infallible(super::fasta_na_score(id))
    }

    /// `super::find_best` of an infallible score.
    pub fn find_best<'a>(
        ids: impl IntoIterator<Item = &'a ParsedSeqId>,
        score: impl Fn(&ParsedSeqId) -> i32,
    ) -> Option<&'a ParsedSeqId> {
        let Ok(best) = super::find_best::<std::convert::Infallible>(ids, |id| Ok(score(id)));
        best
    }
}

#[cfg(test)]
#[path = "rank_tests.rs"]
mod tests;
