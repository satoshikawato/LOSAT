//! The ranks by which NCBI chooses one Seq-id of a list (`FindBestChoice`): `Score` (also
//! `WorstRank`, the `TextScore`), which the formatters use for the id they show, and
//! `BestRank`, which picks the Seq-align id of a database sequence (`defline_set`).
//!
//! The rank of a `gi` id depends on two parameters of NCBI's, which the environment variables
//! `SEQ_ID_PREFER_ACCESSION_OVER_GI` and `SEQ_ID_AVOID_GI` set (Seq_id.cpp:3393-3413): when either
//! is true, a `gi` id is the worst of each rank here (`GiRank::Last`). NCBI reads them once, at
//! their first use, for the whole process, which is one run. LOSAT's rank is a setting of a run:
//! the application start's (`blastinput::ncbi_environment::ApplicationSettings::gi_rank`, a
//! `RunRank`), which the command line's process installs for itself (`install`,
//! `cli::main_entry`) and a library call enters for the threads that run it (`enter`:
//! `api::start::CallStart::enter`, the tools' `ncbi_app::run_app` and makeblastdb's run;
//! `utils::threading::with_search_pool` hands it to the workers of the call's searches, `adopt`).
//! Two calls in one process, one after the other or at once on several threads, each rank with
//! their own start's value. LOSAT Web, which has no environment, ranks with NCBI's default
//! (`GiRank::Default`). (The registry spellings of the two parameters are refused by
//! `ncbi_environment`.)
//!
//! A value that NCBI cannot read fails its first read only (`RunRank`): the run's first rank of a
//! `gi` fails (`RankError`), and every later one reads the next parameter or the default, as
//! NCBI's do (line DBID item seqrank-junk). A rank read already (`Ranked`) cannot fail; a site
//! that ranks takes its rank from a `RankSource`: the run's (`Run`) or one read already.

use std::cell::RefCell;
use std::convert::Infallible;
use std::sync::{Arc, Mutex, OnceLock};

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
    /// boolean (`junk`, `99999999999`): NCBI throws where it first ranks a `gi`, so the first
    /// rank of a `gi` of a run fails here (`RankError`, `RunRank`), its later ones rank with
    /// `UnreadableParam::then`, and the ranks of other ids read no setting.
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
    /// The rank of a `gi` that NCBI's reads after the failed one give: its parameter keeps its
    /// default (false) and is not read again (`eState_Error`), so `PreferAccessionOverGi` reads
    /// `AvoidGi` next (Seq_id.cpp:3404-3407): `GiRank::Default`, `GiRank::Last`, or the
    /// unreadable value of `SEQ_ID_AVOID_GI` after that of `SEQ_ID_PREFER_ACCESSION_OVER_GI`.
    pub then: GiRank,
}

/// The values of `GiRank::Unreadable` made so far, one per variable and exception: a run setting
/// is copied to every thread of its run (`enter`, `adopt`), so it holds a `'static` reference, and
/// a process keeps one copy of each distinct value that it met (bounded by the values of its
/// environment, not by its runs).
static UNREADABLE: std::sync::Mutex<Vec<&'static UnreadableParam>> =
    std::sync::Mutex::new(Vec::new());

impl GiRank {
    /// The rank of a run whose variable `variable` (NCBI's parameter `param`) holds a value whose
    /// conversion fails with `exception`, and whose reads after that failure give `then`.
    pub fn unreadable(
        variable: &'static str,
        param: &'static str,
        exception: crate::ncbi_exception::NcbiException,
        then: GiRank,
    ) -> GiRank {
        let wanted = UnreadableParam {
            variable,
            param,
            exception,
            then,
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
/// The failure of the first rank of a `gi` in a run whose rank is `GiRank::Unreadable`: NCBI
/// posts `Error reading CParam value SeqId/<param>` and throws the conversion's exception, which
/// ends the program where its handler catches it (`post`, `exception`), or which a formatter
/// catches, its run going on with the ranks of `UnreadableParam::then`.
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

    /// NCBI's post as the application `program` writes it (`Error: [<program>] ...`, its line feed;
    /// no prefix for an empty name, `ncbi_exception::program_prefix`). NCBI's applications are
    /// named in lower case (`blastp`, `rpstblastn`), whichever spelling the caller holds (LOSAT's
    /// refusals name the program in upper case): the one producer of the line
    /// (`cli::NativeError::rank`, the queries' reader, `blastinput::fasta_reader`).
    pub fn post_line(&self, program: &str) -> Vec<u8> {
        let program = program.to_ascii_lowercase();
        crate::ncbi_exception::error_post_line(
            None,
            crate::ncbi_exception::program_prefix(&program),
            self.post().as_bytes(),
        )
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_aux.cpp:1155-1170
    /// The post at the start of `message`, the text of `cli::NativeError::rank` (`post_line` of
    /// a parameter that this process met unreadable, for any program's name or none), without its
    /// line feed, and the rest (`CATCH_ALL`'s report of the exception); `None` and `message` when
    /// no such post starts it. NCBI's handler saves the post and the report as two messages
    /// (`CBlastAppDiagHandler::Post`, one per post), which the error archive of `-outfmt 11`
    /// holds (`report::archive::error_lines`).
    pub fn split_post(message: &[u8]) -> (Option<&[u8]>, &[u8]) {
        let Some(end) = message.iter().position(|&byte| byte == b'\n') else {
            return (None, message);
        };
        let line = &message[..=end];
        // The name between `Error: [` and `] ` (`ncbi_exception::program_prefix`), or none.
        let program = line
            .strip_prefix(b"Error: [")
            .and_then(|rest| {
                let close = rest.windows(2).position(|pair| pair == b"] ")?;
                std::str::from_utf8(&rest[..close]).ok()
            })
            .unwrap_or_default();
        let known = UNREADABLE
            .lock()
            .unwrap_or_else(std::sync::PoisonError::into_inner);
        if known
            .iter()
            .any(|&param| RankError(param).post_line(program) == line)
        {
            (Some(&message[..end]), &message[end + 1..])
        } else {
            (None, message)
        }
    }

    /// The exception that NCBI throws after the post.
    pub fn exception(&self) -> &'static crate::ncbi_exception::NcbiException {
        &self.0.exception
    }

    /// The error of a report's writer that carries this failure out of a printing that NCBI does
    /// not catch, after the bytes that the report wrote before it (`of_io_error`; the run ends
    /// with `cli::NativeError::rank`, `cli::NativeError::of_writer_exception`).
    pub fn into_io_error(self) -> std::io::Error {
        std::io::Error::other(self)
    }

    /// The failure that an error of a report's writer carries (`into_io_error`).
    pub fn of_io_error(error: &std::io::Error) -> Option<&RankError> {
        error.get_ref()?.downcast_ref()
    }
}

impl std::fmt::Display for RankError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(&self.post())
    }
}

impl std::error::Error for RankError {}

// NCBI reference (598d8ae6): c++/include/corelib/impl/ncbi_param_impl.hpp:448-463
/// The rank of a `gi` of one run (the command line's process, a library call, a tool's run): its
/// start's `GiRank`, and for an unreadable one the progress of NCBI's reads, which the threads of
/// the run share. NCBI marks a parameter whose read failed `eState_Error` and does not read it
/// again, so the run's first rank of a `gi` fails (`RankError`) and every later one ranks with
/// `UnreadableParam::then` (`read`). One per run: each start makes its own (`new`), so the next
/// library call, or LOSAT Web's next run, starts from its start's value again; the clones of one
/// run (its settings', its threads') share its reads.
#[derive(Clone, Debug, Default)]
pub struct RunRank {
    /// The start's value.
    setting: GiRank,
    /// The rank that the run's next read gives, and the reads of its reading of the queries that
    /// wait for their batch (`Progress`), shared by its clones: `Some` for an unreadable `setting`
    /// only, whose reads move it.
    now: Option<Arc<Mutex<Progress>>>,
}

// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_input.cpp:134-171
/// The progress of a run's reads of its rank of a `gi` (`RunRank::now`): the rank that its next
/// read gives, and the reads that its reading of the queries makes in NCBI's order but that LOSAT
/// made ahead. NCBI reads the queries batch by batch (`GetNextSeqBatch`), each batch before its
/// search and its loads of the database's subjects (`SubjectRank::at_load`); LOSAT reads them all
/// before the search with a copy of the run's rank (`read_ahead`; every such reading, BLASTN's
/// stores of the records too, is `fasta_reader::read_queries_ahead_into`), which notes where each
/// of its failed reads came (`defer_query_reads`). The run makes those reads
/// where its batch loop reaches their batch (`read_queries_before`), so that a load of an earlier
/// batch makes the run's first read where NCBI's does (line DBID item seqrank-batch-order, review
/// 3 B2). A read of another kind (`read`) and the counts of `failures_left` take every noted read
/// as made: a run that declares no batch reads in LOSAT's order (the queries' reads first).
#[derive(Debug)]
struct Progress {
    /// The rank that the run's next read gives.
    rank: GiRank,
    /// The reads of the reading of the queries not made yet, each the number of query records read
    /// before it, ascending (at most two: `failures_left`).
    deferred: Vec<usize>,
    /// Whether the run's batch loop has reached a batch (`read_queries_before`): its loads then make
    /// the reads of the batches after it in NCBI's order (`RunRank::read_at_load`).
    batched: bool,
}

impl Progress {
    /// One read of the rank: the first of an unreadable value fails and moves on to
    /// `UnreadableParam::then`.
    fn read(&mut self) -> Result<Ranked, RankError> {
        match self.rank {
            GiRank::Unreadable(param) => {
                self.rank = param.then;
                Err(RankError(param))
            }
            read => Ok(Ranked::of(read)),
        }
    }

    /// Makes the noted reads of the reading of the queries made before `bound` query records
    /// (`deferred`); their failures were posted by the reading that made them ahead.
    fn read_deferred_before(&mut self, bound: usize) {
        let made = self.deferred.partition_point(|&count| count < bound);
        self.deferred.drain(..made);
        for _ in 0..made {
            let _ = self.read();
        }
    }
}

impl RunRank {
    /// The rank of a run that starts with `setting`.
    pub fn new(setting: GiRank) -> Self {
        Self {
            setting,
            now: matches!(setting, GiRank::Unreadable(_)).then(|| {
                Arc::new(Mutex::new(Progress {
                    rank: setting,
                    deferred: Vec::new(),
                    batched: false,
                }))
            }),
        }
    }

    /// The start's value of the run (`new`).
    pub fn setting(&self) -> GiRank {
        self.setting
    }

    /// The rank of a `gi` that every read of the run gives once its reads have moved on: the
    /// start's value, or for an unreadable one `UnreadableParam::then` (`settled`). Moves nothing.
    fn settled(&self) -> Ranked {
        match self.setting {
            GiRank::Unreadable(param) => Ranked::of(param.then),
            setting => Ranked::of(setting),
        }
    }

    /// The run's progress (`Progress`), locked; `None` for a readable setting.
    fn progress(&self) -> Option<std::sync::MutexGuard<'_, Progress>> {
        self.now.as_ref().map(|now| {
            now.lock()
                .unwrap_or_else(std::sync::PoisonError::into_inner)
        })
    }

    /// One read of the run's rank of a `gi`: the first of an unreadable value fails and moves the
    /// run on to `UnreadableParam::then`; a read that succeeds gives the same for the rest of the
    /// run. The noted reads of its reading of the queries come first (`Progress`).
    pub(crate) fn read(&self) -> Result<Ranked, RankError> {
        let Some(mut now) = self.progress() else {
            return Ok(Ranked::of(self.setting));
        };
        now.read_deferred_before(usize::MAX);
        now.read()
    }

    /// `read` at a load of a database's subjects (`SubjectRank::at_load`): once the run's batch
    /// loop has reached a batch (`read_queries_before`), the noted reads of the later batches of
    /// its reading of the queries stay for their batches.
    fn read_at_load(&self) -> Result<Ranked, RankError> {
        let Some(mut now) = self.progress() else {
            return Ok(Ranked::of(self.setting));
        };
        if !now.batched {
            now.read_deferred_before(usize::MAX);
        }
        now.read()
    }

    /// Notes the reads that the reading of the queries made ahead (`Progress::deferred`): each
    /// the number of query records read before it.
    fn defer_query_reads(&self, counts: &[usize]) {
        if let Some(mut now) = self.progress() {
            now.deferred.extend_from_slice(counts);
            now.deferred.sort_unstable();
        }
    }

    /// The run's batch loop reads the batch that ends before query record `bound`
    /// (`usize::MAX`: the batch that reads the input's end): the noted reads of the reading of
    /// the queries before it are made.
    fn read_queries_before(&self, bound: usize) {
        if let Some(mut now) = self.progress() {
            now.batched = true;
            now.read_deferred_before(bound);
        }
    }

    /// How many of the run's next reads fail (`read`): none for a readable value; for an
    /// unreadable one, each read that fails moves the run on to `UnreadableParam::then`, which is
    /// the unreadable value of `SEQ_ID_AVOID_GI` where both variables are unreadable, so a run
    /// fails at most twice (once per variable). Moves nothing.
    /// The noted reads of the reading of the queries count as made (`Progress`).
    pub(crate) fn failures_left(&self) -> u8 {
        let Some(now) = self.progress() else {
            return 0;
        };
        let mut rank = now.rank;
        let mut left = 0u8;
        while let GiRank::Unreadable(param) = rank {
            left += 1;
            rank = param.then;
        }
        left.saturating_sub(u8::try_from(now.deferred.len()).unwrap_or(u8::MAX))
    }

    /// Whether a read of the run's rank can still fail (`read`, `failures_left`). Moves nothing.
    fn may_fail(&self) -> bool {
        self.failures_left() > 0
    }

    /// The run's rank as at its start (`new` of its setting), for a read of LOSAT's own that NCBI
    /// does not make (`read_ahead`): its reads move only the copy, never the run's.
    fn at_start(&self) -> Self {
        Self::new(self.setting)
    }
}

/// Two runs rank alike when their starts' values are equal (the reads that one of them made are
/// its progress, not its setting).
impl PartialEq for RunRank {
    fn eq(&self, other: &Self) -> bool {
        self.setting == other.setting
    }
}

impl Eq for RunRank {}

/// A rank of a `gi` that a read of a run's rank gave (`Run`): once a read succeeds, every later
/// read of the run gives the same, so a rank made with it cannot fail.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Ranked {
    /// NCBI's default: each rank gives a `gi` its own score.
    #[default]
    Default,
    /// A `gi` is the last of every rank (`GiRank::Last`).
    Last,
}

impl Ranked {
    /// The rank that a read of `rank` gives where it does not fail (`GiRank::Unreadable` is never
    /// read here: `RunRank::read` takes its `then` first).
    fn of(rank: GiRank) -> Self {
        match rank {
            GiRank::Last => Ranked::Last,
            GiRank::Default | GiRank::Unreadable(_) => Ranked::Default,
        }
    }

    /// The run's rank of this value (`RunRank::new`), for a run that ranks with a rank read
    /// already (`blastinput::fasta_reader::believed`).
    pub fn run(self) -> RunRank {
        RunRank::new(match self {
            Ranked::Default => GiRank::Default,
            Ranked::Last => GiRank::Last,
        })
    }
}

/// Where a site's rank of a `gi` comes from: the rank of the run whose code the thread runs
/// (`Run`), whose first read can fail, or a rank read already (`Ranked`), which cannot
/// (`Error = Infallible`). The ranks below read it for a `gi` alone, as NCBI reads its parameters
/// in the `e_Gi` arm alone.
pub trait RankSource: Copy {
    /// The failure of a read: `RankError` for the run's, `Infallible` for a rank read already.
    type Error;
    /// The rank of a `gi`.
    fn read(self) -> Result<Ranked, Self::Error>;
}

impl RankSource for Ranked {
    type Error = Infallible;
    fn read(self) -> Result<Ranked, Infallible> {
        Ok(self)
    }
}

/// The rank of the run whose code this thread runs (`read`).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Run;

impl RankSource for Run {
    type Error = RankError;
    fn read(self) -> Result<Ranked, RankError> {
        read()
    }
}

/// The rank of a `gi` among the ids of a reported database sequence
/// (`report::db_subject::ParsedSubject`): a rank read already where a search loaded it
/// (`Ranked`: NCBI's search ranks the ids at the load, `blast_seqinfosrc_aux.cpp:51-69`, so its
/// first read fails there, `at_load`), the run's where blast_formatter loads it by an archive's
/// id (`Run`: NCBI ranks the ids as it prints them, so a read fails where a format first ranks a
/// `gi`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SubjectRank {
    /// Read at the search's load.
    Ranked(Ranked),
    /// Read at each rank (`Run`).
    Run,
}

impl SubjectRank {
    /// The rank of the ids `ids` of a search's subject at its load: the run's rank read once
    /// (`read`) where a `gi` is among them, as the load's rank reads it for a `gi` alone
    /// (`gi_score`); a read that succeeds gives the same for the rest of the run
    /// (`RunRank::read`), so each later rank of these ids gives what its own read would. Where
    /// none is a `gi` nothing is read, and the run's rank stays for any rank that meets one.
    pub fn at_load<'a>(ids: impl IntoIterator<Item = &'a ParsedSeqId>) -> Result<Self, RankError> {
        Ok(if ids.into_iter().any(|id| id.gi().is_some()) {
            SubjectRank::Ranked(read_at_load()?)
        } else {
            SubjectRank::Run
        })
    }
}

impl SubjectRank {
    /// The rank with which a report makes a text of these ids before it prints it: the rank read
    /// at the load, else the run's settled rank (`settled`), whose printing reads the run's rank
    /// (`printed`). Reads nothing.
    pub fn made(self) -> Ranked {
        match self {
            SubjectRank::Ranked(rank) => rank,
            SubjectRank::Run => settled(),
        }
    }

    /// The read of the run's rank that the printing of a text of the ids `ids` made with `made`
    /// makes: none where the load read it (`SubjectRank::Ranked`), else `PrintedRank::of`.
    pub fn printed<'a>(self, ids: impl IntoIterator<Item = &'a ParsedSeqId>) -> PrintedRank {
        match self {
            SubjectRank::Ranked(_) => PrintedRank::none(),
            SubjectRank::Run => PrintedRank::of(ids),
        }
    }

    /// The text that `make` makes with `made` (a text whose making walks several id lists and
    /// stops where NCBI's does, `ParsedSubject::printed_description_line`) and the read of the
    /// run's rank that its printing makes: none where the load read it, else a read where the
    /// making ranked a `gi` (`Noting`), as `printed` of the ids that it ranked.
    pub fn made_noting<T>(self, make: impl FnOnce(Noting<'_>) -> T) -> (T, PrintedRank) {
        let read = std::cell::Cell::new(false);
        let text = make(Noting {
            rank: self.made(),
            read: &read,
        });
        let printed = match self {
            SubjectRank::Ranked(_) => PrintedRank::none(),
            SubjectRank::Run => PrintedRank { reads: read.get() },
        };
        (text, printed)
    }
}

/// A rank read already (`SubjectRank::made`) that notes whether a rank of a `gi` read it
/// (`SubjectRank::made_noting`): the making of a text with it reads nothing of the run.
#[derive(Clone, Copy)]
pub struct Noting<'a> {
    rank: Ranked,
    read: &'a std::cell::Cell<bool>,
}

impl RankSource for Noting<'_> {
    type Error = Infallible;
    fn read(self) -> Result<Ranked, Infallible> {
        self.read.set(true);
        Ok(self.rank)
    }
}

impl RankSource for SubjectRank {
    type Error = RankError;
    fn read(self) -> Result<Ranked, RankError> {
        match self {
            SubjectRank::Ranked(rank) => Ok(rank),
            SubjectRank::Run => read(),
        }
    }
}

/// The rank of the command line's process, its one run (`install`).
static PROCESS: OnceLock<RunRank> = OnceLock::new();

thread_local! {
    /// The rank of the library call whose code this thread runs (`enter`, `adopt`).
    static CURRENT: RefCell<Option<RunRank>> = const { RefCell::new(None) };
}

/// Installs `rank` as the rank of the command line's process, its one run (`cli::main_entry`,
/// after the start); the first call holds, as NCBI keeps the value of its first read.
pub fn install(rank: RunRank) {
    let _ = PROCESS.set(rank);
}

/// This thread runs a run of the rank `rank` (a library call's) until the guard is dropped,
/// which gives the thread back the rank it had.
pub fn enter(rank: RunRank) -> RankGuard {
    RankGuard {
        before: CURRENT.with(|current| current.replace(Some(rank))),
    }
}

/// The guard of `enter`.
#[must_use]
pub struct RankGuard {
    before: Option<RunRank>,
}

impl Drop for RankGuard {
    fn drop(&mut self) {
        let before = self.before.take();
        CURRENT.with(|current| current.replace(before));
    }
}

/// The rank of the library call that this thread runs (`None`: the command line's), to hand to
/// the threads that work for the same run (`adopt`). A build without threads makes no such
/// thread.
#[cfg(any(feature = "parallel", test))]
pub fn entered() -> Option<RunRank> {
    CURRENT.with(|current| current.borrow().clone())
}

/// The rank that a read of the query input of LOSAT's own reads, a read that NCBI does not make
/// (every query reader's, `ReaderRank::Copy`: the reading of the queries ahead of the search,
/// `fasta_reader::read_queries_ahead_into`; blastx's read of the query file before the search,
/// `blast_xml::prescan_queries`, and again for a repeated query,
/// `batch_views::reread_query_records`; blastn's read again of the earlier records of a repeated
/// query, `x_query_stream::QueryFileAgain::records`, line DBID seqrank-env review 3 B1; the
/// library's replay of its queries, `api::input::RankedInputs`): a copy of the run's rank as at
/// its start (`RunRank::at_start`), so the read sees the records that the run's read sees, and
/// the run's own read fails where NCBI's first read fails (a read ahead that took the run's one
/// failure left the search reading a query that NCBI's read skips: line DBID item seqrank-junk,
/// sre6 row db.sre.rpt.aj.16). The run's rank stands at its start where its read of the queries
/// starts: that read alone goes on after a failed read (`FastaReader::read_one_seq_inner`), and
/// any other failed read ends the run.
pub fn read_ahead() -> RunRank {
    CURRENT
        .with(|current| current.borrow().clone())
        .or_else(|| PROCESS.get().cloned())
        .unwrap_or_default()
        .at_start()
}

// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_input.cpp:134-219
/// The rank of a `gi` that a reader of the FASTA input reads (`blastinput::fasta_reader`'s
/// `FastaReader`), fixed where the reader is built, so that no reading of LOSAT's own reads the
/// run's rank (line DBID item seqrank-env, review 3 N3: blastn's read again of the queries, B1,
/// was such a reading). NCBI reads each input once, at its stage: the subjects while it processes
/// the arguments (`GetAllSeqs`), the queries batch by batch (`GetNextSeqBatch`); those readings
/// read the run's rank (`Run`). LOSAT reads the queries ahead of the search, again, or before the
/// search, readings that NCBI does not make: they read a copy of the run's rank (`Copy`). So a
/// query reader reads a copy (`copy`), taken where it is built, unless its reading is NCBI's
/// (`FastaInputSource::reading_run`: BLASTX's search stream and LOSAT Web's ABI v1 BLASTX queries,
/// BLASTN's live stream of LOSAT_X_QSTREAM); a subject reader reads the run's: a failed read of a
/// subject ends the run, and once a read of the run succeeds none fails, so a reading of the
/// subjects again moves nothing.
#[derive(Clone, Debug)]
pub(crate) enum ReaderRank {
    /// The run's (`read`): the rank of the run whose code the reading thread runs.
    Run,
    /// A copy of a run's rank as at its start (`read_ahead`), taken where the reader was built:
    /// its reads give the records and posts that the run's would and leave the run's rank as it
    /// is. A reading of the queries ahead of the search counts the copy's failures, which the run
    /// makes where its batch loop reaches them (`fasta_reader::read_queries_ahead_into`).
    Copy(RunRank),
}

impl ReaderRank {
    /// A copy (`Copy`) of the rank of the run whose code this thread runs (`read_ahead`).
    pub(crate) fn copy() -> Self {
        ReaderRank::Copy(read_ahead())
    }

    /// One read of the rank of a `gi` (`read`, `RunRank::read`).
    pub(crate) fn read(&self) -> Result<Ranked, RankError> {
        match self {
            ReaderRank::Run => read(),
            ReaderRank::Copy(rank) => rank.read(),
        }
    }
}

/// A thread made for one search of a run (a worker of its pool, `with_search_pool`) takes that
/// run's rank (`entered` on the thread that made it) for the rest of its life. A build without
/// threads makes no such thread.
#[cfg(feature = "parallel")]
pub fn adopt(rank: Option<RunRank>) {
    CURRENT.with(|current| current.replace(rank));
}

/// A read of the rank of a `gi` of the run whose code this thread runs: the library call's that
/// it entered, else the command line's process's, else NCBI's default (LOSAT Web, unit tests).
/// The first read of an unreadable value fails (`RunRank`).
pub fn read() -> Result<Ranked, RankError> {
    CURRENT.with(|current| match current.borrow().as_ref() {
        Some(rank) => rank.read(),
        None => PROCESS.get().map_or(Ok(Ranked::Default), RunRank::read),
    })
}

/// `read` at a load of a database's subjects (`SubjectRank::at_load`, `RunRank::read_at_load`).
fn read_at_load() -> Result<Ranked, RankError> {
    CURRENT.with(|current| match current.borrow().as_ref() {
        Some(rank) => rank.read_at_load(),
        None => PROCESS
            .get()
            .map_or(Ok(Ranked::Default), RunRank::read_at_load),
    })
}

/// The run whose code this thread runs (`read`), for a change of its progress; `None`: NCBI's
/// default, whose reads never fail.
fn with_run(change: impl FnOnce(&RunRank)) {
    CURRENT.with(|current| match current.borrow().as_ref() {
        Some(rank) => change(rank),
        None => {
            if let Some(rank) = PROCESS.get() {
                change(rank);
            }
        }
    });
}

// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_input.cpp:134-171
/// The reads of the rank of a `gi` that LOSAT's reading of the queries of the run whose code this
/// thread runs made ahead with a copy of its rank (`read_ahead`), and that failed there: each the
/// number of query records read before it (`fasta_reader::read_queries_ahead`, the library's
/// `api::input::RankedInputs::of`). The run makes them in NCBI's order: where its batch loop
/// reaches their batch (`read_queries_before`), else before its next read of another kind
/// (`Progress`).
pub(crate) fn defer_query_reads(counts: &[usize]) {
    if !counts.is_empty() {
        with_run(|rank| rank.defer_query_reads(counts));
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_input.cpp:134-171
/// The batch loop of the run whose code this thread runs reaches the query batch that ends before
/// query record `bound` (`usize::MAX`: the batch that reads the input's end), before that batch's
/// loads of the database's subjects: NCBI's reading of the batch's queries makes its reads of the
/// rank of a `gi` there (`defer_query_reads`), and the loads of later batches stay after them.
pub(crate) fn read_queries_before(bound: usize) {
    with_run(|rank| rank.read_queries_before(bound));
}

/// The rank of a `gi` of the run whose code this thread runs once its reads have moved on
/// (`RunRank::settled`): a rank read already that reads nothing, with which blast_formatter
/// makes a text before it prints it. NCBI's formatters rank as they print (blast_formatter's
/// Seq-ids come from the archive; its load ranks only the request's subject and query Bioseqs,
/// `report::archive::read::Bioseq::best_id_read`), so the run's first read otherwise
/// fails where the report first prints a text whose making ranks a `gi`: the printing reads the
/// run's rank there (`PrintedRank::read`), and a text made before it with this rank is the text
/// that NCBI makes after that read (its own rank, or for an unreadable value the rank that every
/// read after the failed one gives). A text that is never printed reads nothing.
pub fn settled() -> Ranked {
    CURRENT.with(|current| match current.borrow().as_ref() {
        Some(rank) => rank.settled(),
        None => PROCESS.get().map_or(Ranked::Default, RunRank::settled),
    })
}

/// Whether a read of the rank of a `gi` of the run whose code this thread runs can still fail
/// (`read`): a refusal made before a report follows the report's reads to the printing that
/// fails (`blast_formatter`'s `description_reads`, `common::database::LineReads`); a search's
/// report, which LOSAT does not walk, measures a line that reads it by both texts
/// (`LineReads::unwalked`). Moves nothing.
pub fn may_fail() -> bool {
    CURRENT.with(|current| match current.borrow().as_ref() {
        Some(rank) => rank.may_fail(),
        None => PROCESS.get().is_some_and(RunRank::may_fail),
    })
}

/// How many of the next reads of the rank of a `gi` of the run whose code this thread runs fail
/// (`read`, `RunRank::failures_left`): 0, 1, or 2 where both variables are unreadable. A report
/// made before it prints follows which of its printings fail (`report::tax_report`). Moves
/// nothing.
pub fn failures_left() -> u8 {
    CURRENT.with(|current| match current.borrow().as_ref() {
        Some(rank) => rank.failures_left(),
        None => PROCESS.get().map_or(0, RunRank::failures_left),
    })
}

/// Whether NCBI's printing of a text ranks a `gi` (its id list holds one, as each rank reads
/// the parameters for a `gi` alone, `gi_score`): the read that the printing makes of the run's
/// rank (`read`), whose text blast_formatter made before with the `settled` rank.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
#[must_use]
pub struct PrintedRank {
    reads: bool,
}

impl PrintedRank {
    /// The rank of the printing of a text made by ranking the ids `ids`.
    pub fn of<'a>(ids: impl IntoIterator<Item = &'a ParsedSeqId>) -> Self {
        PrintedRank {
            reads: ids.into_iter().any(|id| id.gi().is_some()),
        }
    }

    /// A printing that ranks no `gi` (a search's, whose ranks were read at its loads).
    pub fn none() -> Self {
        PrintedRank::default()
    }

    /// Whether the printing reads the run's rank (`read`). Reads nothing: a report made before
    /// its printing follows with it which of its printings makes the run's first read
    /// (`may_fail`; `report::tax_report::FirstRankRead`).
    pub fn reads(self) -> bool {
        self.reads
    }

    /// The read of the run's rank that the printing makes: `Err` where it is the run's first read
    /// of an unreadable value (`RunRank::read`).
    pub fn read(self) -> Result<(), RankError> {
        if self.reads {
            read()?;
        }
        Ok(())
    }

    /// `read` as the error of a report's writer (`RankError::into_io_error`).
    pub fn read_io(self) -> std::io::Result<()> {
        self.read().map_err(RankError::into_io_error)
    }
}

// NCBI reference (598d8ae6): c++/include/objects/seqloc/Seq_id.hpp:733
/// One more than `kMaxScore`, the score of a `gi` in each rank with `GiRank::Last`.
const GI_LAST_SCORE: i32 = 99_999 + 1;

/// The base score `default` of a `gi` id in a rank, or `GI_LAST_SCORE` with `Ranked::Last`: the
/// one place that reads a rank (`rank`, called for a `gi` only, as NCBI reads its parameters in
/// the `e_Gi` arm alone), so that the ranks of other ids read no setting.
fn gi_score<R: RankSource>(rank: R, default: i32) -> Result<i32, R::Error> {
    Ok(match rank.read()? {
        Ranked::Default => default,
        Ranked::Last => GI_LAST_SCORE,
    })
}

// NCBI reference (598d8ae6): c++/src/objects/seqloc/Seq_id.cpp:3039-3077
fn base_text_score<R: RankSource>(rank: R, id: &ParsedSeqId) -> Result<i32, R::Error> {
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
fn base_best_rank_score<R: RankSource>(rank: R, id: &ParsedSeqId) -> Result<i32, R::Error> {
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
/// (`read`): lower is better.
pub fn text_score(id: &ParsedSeqId) -> Result<i32, RankError> {
    text_score_with(Run, id)
}

/// `text_score` with the rank of `rank` (a rank read already cannot fail).
pub fn text_score_with<R: RankSource>(rank: R, id: &ParsedSeqId) -> Result<i32, R::Error> {
    Ok(adjust_score(id, base_text_score(rank, id)?))
}

/// `CSeq_id::BestRank` (`BestRankScore`) with the run's rank of a `gi`: lower is better.
pub fn best_rank_score(id: &ParsedSeqId) -> Result<i32, RankError> {
    best_rank_score_with(Run, id)
}

/// `best_rank_score` with the rank of `rank` (a rank read already cannot fail).
pub fn best_rank_score_with<R: RankSource>(rank: R, id: &ParsedSeqId) -> Result<i32, R::Error> {
    Ok(adjust_score(id, base_best_rank_score(rank, id)?))
}

// NCBI reference (598d8ae6): c++/src/objects/seqloc/Seq_id.cpp:3126-3153
fn base_fasta_aa_score<R: RankSource>(rank: R, id: &ParsedSeqId) -> Result<i32, R::Error> {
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
fn base_fasta_na_score<R: RankSource>(rank: R, id: &ParsedSeqId) -> Result<i32, R::Error> {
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
    fasta_aa_score_with(Run, id)
}

/// `fasta_aa_score` with the rank of `rank` (a rank read already cannot fail).
pub fn fasta_aa_score_with<R: RankSource>(rank: R, id: &ParsedSeqId) -> Result<i32, R::Error> {
    Ok(adjust_score(id, base_fasta_aa_score(rank, id)?))
}

/// `CSeq_id::FastaNARank` (`FastaNAScore`): the same for a nucleotide.
pub fn fasta_na_score(id: &ParsedSeqId) -> Result<i32, RankError> {
    fasta_na_score_with(Run, id)
}

/// `fasta_na_score` with the rank of `rank` (a rank read already cannot fail).
pub fn fasta_na_score_with<R: RankSource>(rank: R, id: &ParsedSeqId) -> Result<i32, R::Error> {
    Ok(adjust_score(id, base_fasta_na_score(rank, id)?))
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

#[cfg(test)]
#[path = "rank_tests.rs"]
mod tests;
