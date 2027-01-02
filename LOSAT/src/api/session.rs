//! A search session: one database opened once and searched by many calls ([`open_session`]; line
//! LIB-SESSION, PR B).
//!
//! NCBI has no such object: its application opens its database once per run and ends after the
//! run's query batches. A call of a session is a run of its own over the open database: it gives
//! what [`run()`](super::run()), [`run_collect`](super::run_collect),
//! [`run_to_file`](super::run_to_file) and [`run_batches`](super::run_batches) give for the same
//! search, database and queries, and runs their code over the session's start
//! (`start::Opening::Some`).
//!
//! # What the opening does
//!
//! The opening is one search of the program's own path without a query, which ends once the
//! database is open (`common::held_database::HeldDatabase::search_opened`). So it makes the
//! application start (the configuration files, the environment's settings), parses the argv, reads
//! the lists of the database arguments, checks the options in the command line's order, and opens
//! the database. It reads no query, makes no report and no PSSM file. An error of one of these
//! steps is the opening's, with the text that `run` gives for it. The opening refuses what every
//! call refuses and nothing else: what only some kinds of query or some formats refuse is left out
//! of its arguments (`search::leave_to_the_calls`), and each call checks every option for its own.
//!
//! # Where each message and file goes
//!
//! - The start's messages about the configuration files: in the opening's diagnostics (or the file
//!   of `-logfile`), once. A call loads no configuration and does not repeat them.
//! - The messages of the arguments and of the opening of the database (alias files, `-seqidlist`,
//!   the options' warnings): with every call, as `run` writes them
//!   (`DiagnosticWrites::write_again`), so the opening drops them. Only an opening that fails
//!   writes them, before its error, as `run`.
//! - `-logfile`: the opening and each call open the file and append to it, as each `run` does, and
//!   refuse a name that is also an input of theirs. A post of the opening that failed is the
//!   opening's error (`RunLog::end`), one of a call the call's.
//! - `-dryrun`: the opening ends after the start, the parse and the settings and opens no database;
//!   each call ends as `run`'s dry run.
//! - The PSSM files of psiblast and deltablast (`-out_pssm`, `-out_ascii_pssm`, `-save_each_pssm`):
//!   each call writes them and numbers them from its first round, as `run`.
//! - A run that NCBI ends without a word while it opens the database (`RunEnd::WithoutPost`) leaves
//!   the session without an open database: each call opens it again and ends as `run`.
//!
//! # A database that changes on disk
//!
//! A process of NCBI BLAST+ opens its database once and never looks at its files again, so NCBI
//! has no counterpart of this. Each call first asks the file system for every file that the open
//! database was made from, and for every place where its opening looked for one
//! (`utils::files_read`, which says how they are recorded and why that is all of them): alias
//! files, the volumes' files, the lookup files, the lists that options and alias files name, the
//! taxonomy database. Where one is another file, has other bytes, is gone or has appeared (a new
//! alias file, a database of the name earlier on the search path), the call closes the database
//! and opens it again: it gives the result or the error, and the opening's messages, that `run`
//! gives at that moment. This costs one `stat` for each file and place.
//!
//! What is compared is the platform's: on Unix the device, the inode, the size and the times of the
//! last change of the bytes and of the status, in the file system's resolution; on Windows the
//! creation time, the size and the time of the last write; on WASI the size and the time of the
//! last write, where the host gives one. Not seen are:
//!
//! - a file rewritten while a call runs, as `run` does not see it (the next call does; but a running
//!   call of rpsblast, rpstblastn or deltablast can read profile files that have changed);
//! - a file rewritten so that all of these stay the same: a write of the same size in the same
//!   tick of the file system's clock as the one before; on Windows and WASI also one that sets the
//!   old times again.
//!
//! # A call that fails
//!
//! An error, a stop of the caller's ([`Queries::stop`]) too, leaves the session usable, and the next
//! call reads the open database, but where
//!
//! - the call failed between the opening of the database and the search: a format that refuses the
//!   database (outfmt 8 of a database named `SRA`), a diagnostics writer that fails as the
//!   opening's messages are written again;
//! - the system refused to open or to read a file of the database (`utils::files_read`), whether or
//!   not that failed the call: what the database holds of the failure goes with it.
//!
//! The next call then opens the database again. So it does after a call that panics, which drops
//! the database that its search was reading (`HeldDatabase::open` took it out of its slot).
//!
//! The list of the database arguments (`-seqidlist`, `-taxids` and their siblings) and
//! `taxonomy4blast.sqlite3`, which gives the taxids below those given, are read once per opening
//! (`common::held_database::HeldDatabase::list`). So where the system refuses one of these files
//! and the file itself is as it was (no descriptor left), a call searches the open database with
//! the list of the opening, while `run` fails or warns at that moment.
//!
//! # What is fixed at the opening
//!
//! The settings of the configuration files and of the environment variables that the application's
//! start reads (`ApplicationSettings`), and the search path of the database: the working directory
//! and `BLASTDB` as they were at the opening (`files_read::search_environment`), on which a call
//! looks the names up again. A relative name of a database stays the one of the opening's working
//! directory. A relative directory in `BLASTDB` is not made absolute: its files follow the
//! process's working directory where they are asked for, so after a change of directory a call may
//! find them changed or gone. The variables that a search reads where it needs them (`BATCH_SIZE`,
//! `CHUNK_SIZE`, `OLD_FSC`) are read by each call, as by each `run`; of the `LOSAT_X_*` switches,
//! which change no output, some are, and others are read once in a process.

use std::fmt;
use std::io::{self, Write};
use std::panic::AssertUnwindSafe;
use std::path::Path;

use super::batches::{run_batches_written_in, Batches};
use super::error::Error;
use super::input::{InputRecords, Inputs, QueryEnd};
use super::local_blast::{FormatOutput, FormatRefusal, OutputSink, ReportOutputs};
use super::packed::PackedRecords;
use super::run::{
    run_collect_written_in, run_in, run_local, run_to_file_in, CountingWriter, Failed, Outcome,
};
use super::search::Search;
use super::start::{CallStart, HeldStart, Opening};
use crate::record::FastaRecord;
use crate::utils::stop::StopSignal;

/// The queries of one call of a [`Session`], which holds the database: the query side of
/// [`Inputs`].
#[derive(Debug, Clone, Copy)]
pub struct Queries<'a> {
    /// The inputs of the call; the session gives the name of its database ([`Queries::of`]).
    inputs: Inputs<'a>,
}

impl<'a> Queries<'a> {
    /// The query records `query`, as [`Inputs::database`] takes them.
    pub fn new(query: &'a [FastaRecord]) -> Self {
        Self {
            inputs: Inputs::database(query, ""),
        }
    }

    /// The query records `query` with packed letters ([`Inputs::packed_database`]; blastn).
    pub fn packed(query: &'a PackedRecords) -> Self {
        Self {
            inputs: Inputs::packed_database(query, ""),
        }
    }

    /// The query of the PSSM file `path` ([`Inputs::pssm_database`]; psiblast and tblastn).
    pub fn pssm(path: &'a Path) -> Self {
        Self {
            inputs: Inputs::pssm_database(path, ""),
        }
    }

    /// The query of the alignment file `path` ([`Inputs::msa_database`]; psiblast).
    pub fn msa(path: &'a Path) -> Self {
        Self {
            inputs: Inputs::msa_database(path, ""),
        }
    }

    /// The same queries, whose records end with `end` ([`Inputs::query_end`]).
    pub fn query_end(self, end: &'a QueryEnd) -> Self {
        Self {
            inputs: self.inputs.query_end(end),
        }
    }

    /// The same queries, searched with the PHI-BLAST pattern of the bytes `pattern`
    /// ([`Inputs::phi_pattern`]; psiblast).
    pub fn phi_pattern(self, pattern: &'a [u8]) -> Self {
        Self {
            inputs: self.inputs.phi_pattern(pattern),
        }
    }

    /// The same queries, whose results carry each subject's row of the description table where
    /// `ask` is true ([`Inputs::subject_rows`]).
    pub fn subject_rows(self, ask: bool) -> Self {
        Self {
            inputs: self.inputs.subject_rows(ask),
        }
    }

    /// The same queries, shown with the name `query_name` ([`Inputs::named`]).
    pub fn named(self, query_name: &'a str) -> Self {
        Self {
            inputs: Inputs {
                query_name,
                ..self.inputs
            },
        }
    }

    // NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_def.h:347-354
    /// The same queries, whose call ends with [`Error::Stopped`] once `signal` is set
    /// ([`Inputs::stop`]). The session can be used again, with a new signal.
    pub fn stop(self, signal: &'a StopSignal) -> Self {
        Self {
            inputs: self.inputs.stop(signal),
        }
    }

    /// The inputs of the call of a session of the database `database`.
    fn of(self, database: &'a str) -> Inputs<'a> {
        Inputs {
            subject_name: database,
            ..self.inputs
        }
    }
}

impl InputRecords {
    /// The query records for a call of a [`Session`], with the query's end and the ids and options
    /// of their reading, as [`InputRecords::database`] gives them for one database.
    pub fn queries(&self) -> Queries<'_> {
        Queries {
            inputs: self.database(""),
        }
    }
}

/// A database that is open for the searches of one [`Search`] ([`open_session`]). Each call
/// searches its [`Queries`] and gives what the function of its name gives for the same search,
/// database and queries: the same reports, records, statistics, error and diagnostics, but for the
/// start's messages about the configuration files, which the opening had. Dropping the session
/// closes the database.
///
/// A call that finds the database changed on disk since it was opened (rebuilt, moved away, a
/// volume or an alias file added, an id list edited) opens it again, so its result, or its error,
/// is that of a search made at that moment. A file rewritten while a call reads it is not seen
/// before the next call (but a running call of rpsblast, rpstblastn or deltablast can read profile
/// files that have changed). The opening opens `-db` alone: deltablast's domain database (`-rpsdb`)
/// is opened by the first call, which fails where it is missing. A call that fails leaves the
/// session usable; where the system refused to open or to read a file of the database, the next
/// call opens the database again.
///
/// A relative name of the database stays the one of the opening's working directory. A relative
/// directory in `BLASTDB` follows the working directory of the process, so after a change of
/// directory a call may not find its files.
///
/// The calls of a session run one at a time (`&mut self`), each with its own thread pool
/// (`-num_threads`). A session can move to another thread, and several sessions can search at the
/// same time.
pub struct Session {
    search: Search,
    /// The `-db` value.
    database: String,
    /// The start and the open database of the calls. `AssertUnwindSafe`: as `CallStart`'s, a call
    /// that panics drops the database that its search read, and the slot stays empty.
    held: AssertUnwindSafe<HeldStart>,
}

/// The search and the name of the database.
impl fmt::Debug for Session {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("Session")
            .field("search", &self.search)
            .field("database", &self.database)
            .finish_non_exhaustive()
    }
}

/// A session moves to another thread (`Session`'s doc).
const _: fn() = || {
    fn send<T: Send>() {}
    send::<Session>();
};

// NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:188-205
// NCBI's application opens its database (`InitializeSubject`) after its options and before it
// reads a query; an opening ends there.
/// Opens the BLAST database `database` (the command line's `-db`, found on the `BLASTDB` search
/// path) for the searches of `search`, which the calls of the returned [`Session`] make.
///
/// The opening runs what comes before the first query of a search: the application start, the
/// checks of the options and the opening of the database. An error there is this function's, with
/// the message that [`run()`](super::run()) gives; an option that only some queries or formats
/// refuse (psiblast's `-word_size 5`, which a PHI-BLAST pattern allows) fails in the calls that
/// refuse it. `diagnostics` receives the messages of the start about the configuration files, and
/// with an error what `run` writes before it; the messages of the options and of the database come
/// with each call, as `run` writes them. With `-dryrun` no database is opened, and each call is a
/// dry run.
pub fn open_session(
    search: &Search,
    database: &str,
    diagnostics: &mut (dyn Write + Send),
) -> Result<Session, Error> {
    let inputs = search.opening(database);
    let mut start = CallStart::new(search, inputs, &[], None, &mut *diagnostics)?;
    let mut log = start.take_log();
    if !start.dry_run() {
        let mut messages = CountingWriter::new();
        let mut report = io::sink();
        let opened = {
            let mut sink = log.sink(&mut messages, false);
            let mut outputs = ReportOutputs {
                other_outfmts: &[],
                html_posts: None,
                formats: vec![FormatOutput {
                    outfmt: b"0",
                    refusal: FormatRefusal::FailsCall,
                    sink: OutputSink::Writer(&mut report),
                }],
                diagnostics: &mut sink,
                later_warnings: None,
                hits: None,
                observer: None,
            };
            start.record_files();
            start.databases().set_only_opens(true);
            let opened = run_local(start.command(), inputs, &mut outputs, &mut start);
            start.databases().set_only_opens(false);
            opened
        };
        if let Err(error) = opened {
            let (messages, cerr) = messages.since(0);
            let _ = diagnostics.write_all(&log.route(messages, &cerr));
            return Err(log.failed(&error));
        }
    }
    log.end()?;
    Ok(Session {
        search: search.clone(),
        database: database.to_string(),
        held: AssertUnwindSafe(start.into_held().expect("the opening made its own start")),
    })
}

impl Session {
    /// The start of every call: the search, the name of the database and the held start that the
    /// call reads, whose database is closed where its files have changed (module doc).
    fn call(&mut self) -> (&Search, &str, Opening<'_>) {
        self.held.0.begin_call();
        (&self.search, &self.database, Some(&mut self.held.0))
    }

    /// Searches `queries` and writes the reports to the writers of `reports`, as
    /// [`run()`](super::run()).
    pub fn run(
        &mut self,
        queries: Queries<'_>,
        reports: &mut [(&str, &mut (dyn Write + Send))],
        diagnostics: &mut (dyn Write + Send),
    ) -> Result<(), Error> {
        let (search, database, opening) = self.call();
        run_in(search, queries.of(database), reports, diagnostics, opening)
    }

    /// Searches `queries` and gathers the reports of `formats` and the records, as
    /// [`run_collect`](super::run_collect).
    pub fn run_collect(
        &mut self,
        queries: Queries<'_>,
        formats: &[&str],
    ) -> Result<Outcome, Error> {
        self.run_collect_written(queries, formats)
            .map_err(Error::from)
    }

    /// [`Session::run_collect`], whose error carries what the call wrote before it, as
    /// [`run_collect_written`](super::run_collect_written).
    pub fn run_collect_written(
        &mut self,
        queries: Queries<'_>,
        formats: &[&str],
    ) -> Result<Outcome, Failed> {
        let (search, database, opening) = self.call();
        run_collect_written_in(search, queries.of(database), formats, opening)
    }

    /// Searches `queries` and writes the report of `outfmt` to the file `path`, as
    /// [`run_to_file`](super::run_to_file).
    pub fn run_to_file(
        &mut self,
        queries: Queries<'_>,
        outfmt: &str,
        path: &Path,
        diagnostics: &mut (dyn Write + Send),
    ) -> Result<(), Error> {
        let (search, database, opening) = self.call();
        run_to_file_in(
            search,
            queries.of(database),
            outfmt,
            path,
            diagnostics,
            opening,
        )
    }

    /// Searches `queries` one of NCBI's query batches at a time, as
    /// [`run_batches`](super::run_batches). The batches borrow the session until they are dropped;
    /// the next call starts anew, also where they were left before their end.
    pub fn batches<'a>(&'a mut self, queries: Queries<'a>) -> Result<Batches<'a>, Error> {
        self.batches_written(queries).map_err(Error::from)
    }

    /// [`Session::batches`], whose error carries what the call wrote before it, as
    /// [`run_batches_written`](super::run_batches_written).
    pub fn batches_written<'a>(&'a mut self, queries: Queries<'a>) -> Result<Batches<'a>, Failed> {
        let (search, database, opening) = self.call();
        run_batches_written_in(search, queries.of(database), opening)
    }
}

#[cfg(test)]
#[path = "session_tests.rs"]
mod tests;

#[cfg(test)]
#[path = "session_change_tests.rs"]
mod change_tests;

#[cfg(test)]
#[path = "profile_files_tests.rs"]
pub(super) mod profile_files_tests;
