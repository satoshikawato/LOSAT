//! The NCBI application start of a library call (line RG item E1w-2).
//!
//! NCBI's application starts before it reads its arguments: it opens the file of `-logfile`,
//! loads its configuration (`<program>.ini` or the file of `-conffile`, then `.ncbirc`) and,
//! after the arguments, ends a `-dryrun` (`ncbi_environment::ApplicationStart`, cited there).
//! The command line's entry runs one start per process (`cli::main_entry`); the library runs one
//! per search call, at its beginning (`CallStart::new`), so that a call refuses what the command
//! line refuses there (a registry entry or environment variable that LOSAT does not read),
//! whatever its inputs and options. A call over a held start (`Opening`) reads that one.

use std::ffi::OsStr;
use std::io::Write;
use std::sync::Arc;

use super::error::Error;
use super::held::HeldDatabases;
use super::input::Inputs;
use super::search::Search;
use crate::algorithm::blastp::blast_engine::DomainRun;
use crate::blastinput::ncbi_environment::{
    log_file, run_messages_follow_log, ApplicationSettings, ApplicationStart, DiagTarget, TextPlace,
};
use crate::cli::Commands;
use crate::ncbi_app::args::Reading;
use crate::report::log_inputs::Supplied;
use crate::report::run_files::RunFiles;
use crate::utils::files_read::{self, FilesRead};
use crate::utils::os_bytes::os_str_bytes;

/// A start whose `-logfile` file is open (`open`), before its configuration load (`load`).
pub(super) struct Opened {
    pub(super) start: ApplicationStart,
    pub(super) target: DiagTarget,
    /// The reading of the arguments that the `-logfile` check made (`RunFiles::log_target_for`),
    /// which the run's reader takes in place of a reading of its own (`ncbi_app::read`): the one
    /// reading of a run, on every caller's path (the command line's entry, `ncbi_app`, makeblastdb,
    /// the library, LOSAT Web). `None` where the check read none.
    pub(super) reading: Option<Reading>,
}

/// The application start of `program` with the arguments `words` (after the program's name: the
/// words that the run's reader reads, a library search's with its inputs' words,
/// `Search::words`), of this process (its environment and its registry files), up to the
/// configuration load: the file of `-logfile` is opened (appended to). `Err` with LOSAT's refusal
/// of the start, which refuses a `-logfile` naming a file that the run reads, of its words or of
/// the call's inputs `supplied` (`report::log_inputs`).
pub(super) fn open<S: AsRef<OsStr> + Clone>(
    program: &str,
    words: &[S],
    supplied: Supplied<'_>,
) -> Result<Opened, Error> {
    open_with(
        ApplicationStart::of_process(program, words),
        words,
        supplied,
        &RunFiles::Disk,
    )
}

/// `open` with the start `start` (made from the arguments `words`, the words of the run's reader),
/// whose file of `-logfile` goes to `files` (`RunFiles::log_target`).
fn open_with<S: AsRef<OsStr> + Clone>(
    start: ApplicationStart,
    words: &[S],
    supplied: Supplied<'_>,
    files: &RunFiles,
) -> Result<Opened, Error> {
    let (target, reading) = open_log_file(&start, words, supplied, files)?;
    Ok(Opened {
        start,
        target,
        reading,
    })
}

/// The target of the `-logfile` file of the run of `words` in `files`, with the reading of the
/// arguments that its check made (`RunFiles::log_target_for`), of a run that starts (`open_with`)
/// or of a call over the held start `start` (`CallStart::new`).
fn open_log_file<S: AsRef<OsStr> + Clone>(
    start: &ApplicationStart,
    words: &[S],
    supplied: Supplied<'_>,
    files: &RunFiles,
) -> Result<(DiagTarget, Option<Reading>), Error> {
    logged(start, |start| {
        files.log_target_for(words, supplied, start, log_file(words))
    })
}

/// The start `start` up to its configuration load, whose file of `-logfile` is the target that
/// `log` opens, with the reading of the arguments that its check made (`Opened::reading`; `Err`
/// with LOSAT's refusal of the name): makeblastdb's start of LOSAT Web's run and check of its
/// words (`api::tools::makeblastdb_call`).
pub(super) fn open_logged(
    start: ApplicationStart,
    log: impl FnOnce(&ApplicationStart) -> Result<(DiagTarget, Option<Reading>), String>,
) -> Result<Opened, Error> {
    let (target, reading) = logged(&start, log)?;
    Ok(Opened {
        start,
        target,
        reading,
    })
}

/// What `log` opens for the start `start`; `Err` with LOSAT's refusal of the `-logfile` name, in
/// the words of the start's program.
fn logged(
    start: &ApplicationStart,
    log: impl FnOnce(&ApplicationStart) -> Result<(DiagTarget, Option<Reading>), String>,
) -> Result<(DiagTarget, Option<Reading>), Error> {
    log(start).map_err(|reason| {
        let program = crate::cli::reader::tool(start.program()).map_or_else(
            || start.program().to_ascii_uppercase(),
            |tool| tool.refusal_name.to_string(),
        );
        Error::Search(crate::seqmasks_io::run::unsupported(&reason, &program).into())
    })
}

impl Opened {
    /// The configuration load (`ApplicationStart::write_config_load`): its messages go where the
    /// diagnostics go, the file of `-logfile` or `diagnostics`. A load that ends the program
    /// (exit status 2 or 255 on the command line) is an error whose message is what the command
    /// line writes for it without a `-logfile` (the file has its part, as there); `Err` with
    /// LOSAT's refusal too.
    pub(super) fn load(mut self, diagnostics: &mut dyn Write) -> Result<Started, Error> {
        self.write_load(diagnostics)?;
        Ok(Started {
            settings: self.start.settings(),
            start: self.start,
            target: self.target,
            reading: self.reading,
        })
    }

    /// `load`, which leaves the start and the target here.
    fn write_load(&mut self, diagnostics: &mut dyn Write) -> Result<(), Error> {
        let mut stderr = Vec::new();
        match self.start.write_config_load(&mut self.target, &mut stderr) {
            Ok(None) => {
                let _ = diagnostics.write_all(&stderr);
                Ok(())
            }
            Ok(Some(_status)) => {
                let mut text = Vec::new();
                let _ = self
                    .start
                    .write_config_load(&mut DiagTarget::Stderr, &mut text);
                Err(Error::written(text))
            }
            Err(reason) => Err(Error::Search(reason.into())),
        }
    }
}

/// What a library call's application start left.
pub(super) struct Started {
    /// The start, whose configuration is loaded.
    pub(super) start: ApplicationStart,
    /// The settings, or LOSAT's refusal of them (`ApplicationStart::settings`).
    pub(super) settings: Result<ApplicationSettings, String>,
    /// Where the diagnostics go: the file of `-logfile`, `cerr` (the call's diagnostics) or
    /// nowhere.
    pub(super) target: DiagTarget,
    /// The reading of the arguments that the start's `-logfile` check made (`Opened::reading`),
    /// which the call's reader takes (`Search::command`).
    pub(super) reading: Option<Reading>,
}

/// The whole start (`open`, then `Opened::load`).
pub(super) fn begin<S: AsRef<OsStr> + Clone>(
    program: &str,
    words: &[S],
    supplied: Supplied<'_>,
    diagnostics: &mut dyn Write,
) -> Result<Started, Error> {
    open(program, words, supplied)?.load(diagnostics)
}

// NCBI reference (598d8ae6): c++/src/corelib/ncbiapp.cpp:413-424 (cited at
// `ncbi_environment::ApplicationStart`: the configuration load)
// NCBI reference (598d8ae6): c++/src/algo/blast/api/local_db_adapter.cpp:125-148
// NCBI's application loads its configuration once and makes one adapter of its database, which
// every query batch's search reads.
/// What outlives a search call (line LIB-SESSION, PR B): the application start with its settings
/// and the databases that the searches opened. A call has its own (`CallHeld::Own`), or reads
/// that of an earlier start ([`Opening`]).
pub(super) struct HeldStart {
    /// The start, whose configuration is loaded: a later call's `-logfile` check reads it
    /// (`open_log_file`).
    start: ApplicationStart,
    /// The start's settings (`ApplicationStart::settings`), which LOSAT does not refuse.
    settings: ApplicationSettings,
    /// The databases (line LIB-SESSION `Held`, `api::held`): opened by the first search of a
    /// `-db` and read by the later ones (`run`'s groups and reruns, its formats' runs alone, the
    /// batches of `run_batches`), as the command line's run opens its database once for all its
    /// batches.
    databases: HeldDatabases,
    /// The files that `databases` were read from, in a session ([`CallStart::record_files`]);
    /// `None` for a call of its own, whose databases end with it.
    files: Option<Arc<FilesRead>>,
}

impl HeldStart {
    // No NCBI counterpart (`utils::files_read`).
    /// Before a session's call: closes the databases where a file that they were read from has
    /// changed on disk or is gone, a file is where the look-up of a name found none, or the system
    /// refused a file ([`FilesRead::changed`]), so that the call opens them again as a call of its
    /// own does. Every slot is emptied: the total for the mixer's size is read from the files too.
    /// Else the databases start a run ([`HeldDatabases::begin_run`]).
    pub(super) fn begin_call(&mut self) {
        match self.files.as_ref().filter(|files| files.changed()) {
            Some(files) => {
                files.forget();
                self.databases = Default::default();
            }
            None => self.databases.begin_run(),
        }
    }

    /// The names that the session's record holds ([`FilesRead::names`]).
    #[cfg(test)]
    pub(super) fn files_read(&self) -> [Vec<std::path::PathBuf>; 3] {
        self.files.as_ref().expect("a session's start").names()
    }
}

/// The guards of a thread that runs a call ([`CallStart::enter`]): the call's diagnostic stream,
/// and the record of the files that its session's database is read from.
pub(super) struct Entered {
    _diag: crate::ncbi_exception::MainDiagGuard,
    _files: files_read::FilesReadGuard,
}

/// What a search call starts from, which its entry gives to `CallStart::new`: `None`, a start of
/// its own, as the command line's run (the entries [`run`](super::run()), `run_to_file`,
/// `run_collect`, `run_batches`); `Some`, the held start of an earlier call of the same search,
/// whose configuration it does not load again and whose databases its searches read.
pub(super) type Opening<'a> = Option<&'a mut HeldStart>;

/// The held start that a call reads ([`Opening`]).
enum CallHeld<'a> {
    /// Its own, which ends with it.
    Own(Box<HeldStart>),
    /// That of an earlier start, which outlives it.
    Session(&'a mut HeldStart),
}

impl CallHeld<'_> {
    fn get(&self) -> &HeldStart {
        match self {
            CallHeld::Own(held) => held,
            CallHeld::Session(held) => held,
        }
    }

    fn get_mut(&mut self) -> &mut HeldStart {
        match self {
            CallHeld::Own(held) => held,
            CallHeld::Session(held) => held,
        }
    }
}

/// The start of one search call of the library, made at the call's beginning: its own application
/// start, or a held one that it reads ([`Opening`]), and what belongs to the call alone. The
/// searches of a call share it (two of `run`'s groups, the batches of `run_batches`).
pub(crate) struct CallStart<'a> {
    /// The application start, its settings and the databases. `AssertUnwindSafe`: a search takes
    /// its database out of its slot and gives it back after it
    /// (`common::held_database::HeldDatabase::open`, `give_back`), so a search that panics drops
    /// the database it read and the slot holds only one that no search was reading; a call only
    /// reads the start and its settings.
    held: std::panic::AssertUnwindSafe<CallHeld<'a>>,
    /// The `-logfile` target of a program whose run's messages go there
    /// (`run_messages_follow_log`: tblastx, rpsblast, rpstblastn), where it is not `cerr`: the file
    /// of `-logfile`, or nowhere. With `cerr` the call's diagnostics take the run's messages, as
    /// every other program's.
    log: Option<DiagTarget>,
    /// Whether the argv has `-dryrun`.
    dry_run: bool,
    /// The call's argv as the command line's parser read it with the call's kind of inputs
    /// (`Search::command`), once per call as the command line parses once per run: the call's
    /// steps take it from here (`CallStart::command`) instead of parsing the argv again.
    /// `AssertUnwindSafe` keeps `Batches`, which holds the start, unwind safe as it was before
    /// the start kept the parse: the only fields of `Commands` that are not are LOSAT Web's
    /// hooks (`BlastnArgs::window_masker_counts`, `BlastxArgs::rpstblastn`), which the parser
    /// skips, so a parse holds `None` there, and the start only reads its parse or clones it.
    command: std::panic::AssertUnwindSafe<Commands>,
    /// The diagnostic stream of NCBI's main thread of the call's run (`ncbi_exception::MainDiag`),
    /// which the call's code reads where it runs (`CallStart::enter`).
    diag: std::sync::Arc<crate::ncbi_exception::MainDiag>,
    /// Whether a post of the start (the configuration load's) to the file of `-logfile` failed
    /// (`DiagTarget::write_failed`), which the run's end reads (`RunLog::end`) where the run does
    /// not keep the target (`log`).
    start_log_failed: bool,
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_setup_cxx.cpp:1301-1381 (cited at
// `ncbi_environment::ApplicationSettings::matrix_file`: `BlastFindMatrixPath`)
// NCBI's score block looks the file of a `-matrix` that its tables do not have up itself, in the
// application's environment, registry and working directory: the command line looks it up with
// its settings (each program's run), a search of `-db` with the settings of its database entry,
// and a search of records of the library or of LOSAT Web with its run's, given here, the one
// place that gives them (line RG-XT web-matrix-search-path: LOSAT Web gave none, so its
// `-subject` search failed with NCBI's error of a name without a file where its `-db` search and
// the command line find the file and refuse the run).
/// Gives the search of records `command` the settings `settings` of its run's start by which it
/// looks up the file of a `-matrix` that NCBI's tables do not have (`MatrixSearch`, as
/// `ApplicationSettings::matrix_file`): `api::run`'s call (`CallStart`) and LOSAT Web's run
/// (`web/adapter`, with the settings of its start) give them, so that a `-subject` search finds the
/// file where its command line finds it. Only a search whose `-matrix` NCBI looks for as a file
/// gets them (BLASTP, TBLASTN and BLASTX ungapped, TBLASTX); a search of `-db` looks the file up
/// with its database entry's settings, which are the same.
pub fn give_subject_matrix_search(command: &mut Commands, settings: &ApplicationSettings) {
    use crate::algorithm::common::unknown_matrix::{ungapped_matrix, UngappedMatrix};
    let (matrix, ungapped, search) = match command {
        Commands::Blastp(args) => (&args.matrix, args.ungapped, &mut args.matrix_search),
        Commands::Blastx(args) => (&args.matrix, args.ungapped, &mut args.matrix_search),
        Commands::Tblastn(args) => (&args.matrix, args.ungapped, &mut args.matrix_search),
        Commands::Tblastx(args) => (&args.matrix, true, &mut args.matrix_search),
        Commands::Blastn(_)
        | Commands::Psiblast(_)
        | Commands::Rpsblast(_)
        | Commands::Deltablast(_)
        | Commands::Rpstblastn(_)
        | Commands::Makedb(_)
        | Commands::Rpsbproc(_) => return,
    };
    let is_file = |name| ungapped_matrix(os_str_bytes(name)) == UngappedMatrix::Unknown;
    if ungapped && matrix.as_deref().is_some_and(is_file) {
        *search = Some(settings.matrix_search.clone());
    }
}

impl<'a> CallStart<'a> {
    /// The calling thread runs this call until the guard is dropped: the call's posts read its
    /// own diagnostic stream (`ncbi_exception::main_diag_failbit`), not another call's, and a
    /// session's call records the files of the database that it reads (`utils::files_read`).
    pub(super) fn enter(&self) -> Entered {
        Entered {
            _diag: crate::ncbi_exception::MainDiag::enter(Some(self.diag.clone())),
            _files: files_read::enter(self.held.get().files.clone()),
        }
    }

    /// Records the files that the call's databases are read from from here on, for the session
    /// whose opening this call is ([`HeldStart::begin_call`]).
    pub(super) fn record_files(&mut self) {
        self.held.get_mut().files = Some(Default::default());
    }

    // NCBI reference (598d8ae6): c++/src/corelib/ncbidiag.cpp:6395-6398
    // NCBI keeps one diagnostic stream per thread; what LOSAT's workers post is its main thread's.
    /// `with_run_pool` for the searches of the call that `entered` runs (`CallStart::enter`): the
    /// pool's workers post to the stream of the thread that builds it (`with_search_pool`), so the
    /// call is entered before its pool is built.
    pub(super) fn with_pool<R>(
        entered: Entered,
        threads: usize,
        program: &str,
        work: impl FnOnce() -> R,
    ) -> R {
        let _run = entered;
        crate::utils::threading::with_run_pool(threads, program, work)
    }

    // NCBI reference (598d8ae6): c++/src/corelib/ncbiapp.cpp:705-707 (cited at
    // `cli::main_entry`: the BLAST programs keep the default `DryRun`, which returns 0 after the
    // arguments have passed their definitions)
    /// The start of a call of `search` with `inputs`, in the command line's order
    /// (`cli::main_entry`): the start, with its messages on `diagnostics`; the parse of the argv
    /// with the kind of the call's subject (`Search::command`: `-subject_loc` with a database fails
    /// here, dry run or not; it reads no record); then the settings that LOSAT refuses
    /// (`ApplicationStart::settings`), the call's error, as the command line refuses them after its
    /// parse (`start.settings()?`). `formats` are the `-outfmt` values of the call's reports, by
    /// which the refusal of a `-logfile` that names a file the run reads knows whether the search
    /// looks its subjects' names up (`Supplied::formats`; none for a call that writes no report).
    ///
    /// With a held start in `opening` (of `search`) the call makes no start: its configuration is
    /// loaded and its messages are written. The call's own part of a start stays, at its place:
    /// the file of `-logfile` is opened (appended to) after the check of its name against the
    /// call's inputs, then the argv is parsed.
    pub(super) fn new(
        search: &Search,
        inputs: Inputs<'_>,
        formats: &[&str],
        opening: Opening<'a>,
        diagnostics: &mut dyn Write,
    ) -> Result<CallStart<'a>, Error> {
        // The call is a run of its own: NCBI's application of it starts with a diagnostic stream
        // that no other run in the process fails or reads.
        let diag: std::sync::Arc<crate::ncbi_exception::MainDiag> = Default::default();
        // A session's call looks its database up on the search path of the session here too (the
        // check of the file of `-logfile` against the files that the run reads).
        let files = opening.as_ref().and_then(|held| held.files.clone());
        let _run = Entered {
            _diag: crate::ncbi_exception::MainDiag::enter(Some(diag.clone())),
            _files: files_read::enter(files),
        };
        let program = search.program().name();
        // The start reads the words that the call's reader reads (`Search::words`: the argv with
        // the inputs' words), so that the reader takes the reading of the start's `-logfile` check
        // (`Opened::reading`) and the call reads its arguments once, as the command line does.
        let words = search.words(&inputs);
        let supplied = Supplied {
            formats,
            ..inputs.supplied()
        };
        // The held start, or LOSAT's refusal of the start's settings, which the parse precedes.
        let (held, target, reading) = match opening {
            None => {
                let Started {
                    start,
                    settings,
                    target,
                    reading,
                } = begin(program, &words, supplied, diagnostics)?;
                let held = settings.map(|settings| {
                    CallHeld::Own(Box::new(HeldStart {
                        start,
                        settings,
                        databases: Default::default(),
                        files: None,
                    }))
                });
                (held, target, reading)
            }
            Some(held) => {
                let (target, reading) =
                    open_log_file(&held.start, &words, supplied, &RunFiles::Disk)?;
                (Ok(CallHeld::Session(held)), target, reading)
            }
        };
        let command = search.command(inputs, words, &target, reading)?;
        let held = held.map_err(|reason| Error::Search(reason.into()))?;
        Ok(CallStart {
            held: std::panic::AssertUnwindSafe(held),
            start_log_failed: target.write_failed(),
            log: run_messages_follow_log(program)
                .then_some(target)
                .filter(|target| !matches!(target, DiagTarget::Stderr)),
            dry_run: search.dry_run(),
            command: std::panic::AssertUnwindSafe(command),
            diag,
        })
    }

    // No NCBI counterpart: NCBI's application parses its arguments once per run (cited at
    // `cli::main_entry`); a library call's steps share the one parse of its start instead of
    // parsing the argv again (the parse is deterministic: the same argv and inputs give the
    // same arguments).
    /// The call's parsed argv (`Search::command` with the call's inputs, read at the call's
    /// start), for a step that reads it.
    pub(super) fn command_ref(&self) -> &Commands {
        &self.command.0
    }

    /// The call's parsed argv, for a step that takes its own (each group of `run`, each batch),
    /// with what its searches share of deltablast's domain search ([`give_domain_run`]).
    pub(super) fn command(&self) -> Commands {
        let mut command = self.command.0.clone();
        let held = self.held.get();
        give_domain_run(&mut command, &held.settings, &held.databases.domain);
        command
    }

    /// Whether the call is a dry run, which ends here: the start, the parse with the call's kind
    /// of subject and the settings have passed (`CallStart::new`). Neither the records nor
    /// `-outfmt` are read (NCBI reads them in `Run`).
    pub(super) fn dry_run(&self) -> bool {
        self.dry_run
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_fasta_input.cpp:345-347
    /// The application settings of the call's start. The records of a library call are read before
    /// its start, with NCBI's data loaders (`read_fasta`, `read_inputs`); settings that turn them
    /// off (`[BLAST] DATA_LOADERS`) read the same records: the loaders only make NCBI's reader take
    /// a record's first line as a Seq-id, which LOSAT's reader refuses
    /// (`fasta_reader::FastaReader::read_one_seq`), so a record that it read is read the same
    /// without them.
    pub(crate) fn settings(&self) -> ApplicationSettings {
        self.held.get().settings.clone()
    }

    // NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:193-277
    // NCBI's `Run` holds the database's adapter in a local variable, which goes at the
    // run's end, after its last batch; here a caller can hold the iterator of the batches longer.
    /// No search of the call follows: its own databases are closed. Those of a held start stay
    /// for the calls after it.
    pub(super) fn end_searches(&mut self) {
        if let CallHeld::Own(held) = &mut self.held.0 {
            held.databases = Default::default();
        }
    }

    /// What outlives the call that made its own start: the held start of the calls of a session
    /// (`api::open_session`), whose opening this call was. `None` for a call over a held start.
    pub(super) fn into_held(self) -> Option<HeldStart> {
        match self.held.0 {
            CallHeld::Own(held) => Some(*held),
            CallHeld::Session(_) => None,
        }
    }

    /// The call's databases, which every search of the call reads (`api::held`).
    pub(crate) fn databases(&mut self) -> &mut HeldDatabases {
        &mut self.held.get_mut().databases
    }

    /// The call's parsed argv (`command_ref`) with its databases (`databases`), for a reading of
    /// the command that reads the call's database (`batches::batch_sizes`).
    pub(super) fn command_and_databases(&mut self) -> (&Commands, &mut HeldDatabases) {
        (&self.command.0, &mut self.held.get_mut().databases)
    }

    /// Gives the search of records `command` the call's settings for the file of its `-matrix`
    /// ([`give_subject_matrix_search`]).
    pub(super) fn give_subject_matrix_search(&self, command: &mut Commands) {
        give_subject_matrix_search(command, &self.held.get().settings);
    }

    /// The `-logfile` target of the call's run messages (tblastx's, rpsblast's, rpstblastn's),
    /// which the caller holds for the run (`RunLog`).
    pub(super) fn take_log(&mut self) -> RunLog {
        RunLog {
            target: self.log.take(),
            start_failed: self.start_log_failed,
        }
    }

    /// Gives the search of records `command` the call's settings for the taxonomy database of
    /// its reports ([`give_subject_taxdb`]).
    pub(super) fn give_subject_taxdb(&self, command: &mut Commands) {
        give_subject_taxdb(command, &self.held.get().settings);
    }
}

// NCBI reference (598d8ae6): c++/src/app/blast/blastx_app.cpp:277-279
// NCBI reference (598d8ae6): c++/src/corelib/ncbiapp.cpp:1031-1044
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbtax.cpp:217-220
// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:126-133
// The formatters of the plural names (`x_CheckTaxDB`) and the organism report (outfmt 18) look
// the taxonomy database up themselves, through the search path of NCBI's databases that the
// application's environment and registry give: the command line's search of `-subject` records
// passes its settings (each program's `open_search_database`), and a search of records of the
// library or of LOSAT Web passes its run's here, the one place that gives them (line RG-XT X7-2h
// K9: LOSAT Web gave none, so its organism report of a `-subject` search looked no taxid up, and
// left out the taxid-0 block that NCBI writes where `taxdb.bti` has a name for taxid 0).
/// Gives the search of records `command` the application settings `settings` of its run's start
/// for the taxonomy database of its reports (`common::database::subject_taxonomy`, which reads
/// them only where a report looks every taxid up): `api::run`'s call (`CallStart`) and LOSAT
/// Web's run (`web/adapter`, with the settings of its start) give it, so that a `-subject` search
/// finds `taxdb.bti` where its command line finds it. A search of `-db` asks its database instead
/// and reads none of it. rpsblast and rpstblastn, which search no records, keep their arguments,
/// and so does deltablast, whose `-subject` search the library and LOSAT Web do not run.
pub fn give_subject_taxdb(command: &mut Commands, settings: &ApplicationSettings) {
    let setting = Some(crate::algorithm::common::database::TaxdbSetting::of(
        settings,
    ));
    match command {
        Commands::Blastp(args) => args.taxdb_setting = setting,
        Commands::Psiblast(args) => args.taxdb_setting = setting,
        Commands::Blastn(args) => args.taxdb_setting = setting,
        Commands::Tblastx(args) => args.taxdb_setting = setting,
        Commands::Tblastn(args) => args.taxdb_setting = setting,
        Commands::Blastx(args) => args.taxdb_setting = setting,
        Commands::Rpsblast(_)
        | Commands::Deltablast(_)
        | Commands::Rpstblastn(_)
        | Commands::Makedb(_)
        | Commands::Rpsbproc(_) => {}
    }
}

// NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:244-259
// NCBI reference (598d8ae6): c++/src/algo/blast/api/deltablast.cpp:195-215
// NCBI's application opens `-rpsdb` with its own settings, for its one run.
/// Gives deltablast's search `command`, of `-db` or of `-subject`, the domain search's state of its
/// run: `domain`, that of the run's databases (`HeldDatabases::domain`), with the settings
/// `settings` of the run's start, by which a search of records finds `-rpsdb`. The one place that
/// gives it; nothing for the other programs, which have no domain search. LOSAT Web runs no
/// deltablast, so its run gives none.
fn give_domain_run(command: &mut Commands, settings: &ApplicationSettings, domain: &DomainRun) {
    if let Commands::Deltablast(args) = command {
        args.domain_run = domain.with_settings(settings);
    }
}

/// The `-logfile` target of a run whose messages go there (`CallStart::take_log`: tblastx's,
/// rpsblast's, rpstblastn's), or none, and how the run's posts to the file of `-logfile` ended
/// (`RunLog::end`).
pub(super) struct RunLog {
    target: Option<DiagTarget>,
    /// Whether a post of the start to the file of `-logfile` failed, where the run does not keep
    /// the target (`CallStart::start_log_failed`).
    start_failed: bool,
}

impl RunLog {
    /// The writer of one search's messages. With `to_log` they go where the run's messages go
    /// (the `-logfile` target; `cerr` is `diagnostics`); without, to `diagnostics` alone: the
    /// messages of a later search of the call, which repeat the first's and which the command line
    /// writes once (`run`, `run_collect`), or messages gathered to be cut and then written with
    /// `RunLog::route` (`run_batches`). A failure goes to the target either way
    /// (`RunSink::failed`).
    pub(super) fn sink<'a>(
        &'a mut self,
        diagnostics: &'a mut (dyn Write + Send),
        to_log: bool,
    ) -> RunSink<'a> {
        RunSink {
            log: self,
            diagnostics,
            to_log,
        }
    }

    /// Where the messages of a sink with `to_log` end up (`RunSink::write`): the target's place
    /// (`DiagTarget::place`), or the caller's diagnostics without a target.
    pub(super) fn place(&self) -> TextPlace {
        self.target
            .as_ref()
            .map_or(TextPlace::StandardError, DiagTarget::place)
    }

    /// Writes `messages`, gathered from a search, where the run's messages go, and gives back what
    /// goes to the call's diagnostics: all of it without a target or for `cerr`, nothing for the
    /// file of `-logfile` or no output, but the texts that NCBI inserts into `cerr` itself
    /// (`cerr`, the ranges of `messages` that hold them, in order), which go to the call's
    /// diagnostics whatever the target, as `RunSink` sends them.
    pub(super) fn route(&mut self, messages: Vec<u8>, cerr: &[std::ops::Range<usize>]) -> Vec<u8> {
        match &mut self.target {
            Some(target) => {
                let mut rest = Vec::new();
                let mut at = 0;
                for range in cerr {
                    target.write_text(&messages[at..range.start], &mut rest);
                    rest.extend_from_slice(&messages[range.clone()]);
                    at = range.end;
                }
                target.write_text(&messages[at..], &mut rest);
                rest
            }
            None => messages,
        }
    }

    /// The error of a failed run (`Error::search`), posted (`RunLog::post`).
    pub(super) fn failed(&mut self, error: &anyhow::Error) -> Error {
        self.post(error);
        Error::search(error)
    }

    /// Writes the text of `error`, a `NativeError` of the run, to the `-logfile` file, where the
    /// command line writes it (its standard error is the file there); the caller's error keeps
    /// it. LOSAT's own refusals stay off the file, as on the command line (`cli::main_entry`).
    pub(super) fn post(&mut self, error: &anyhow::Error) {
        if let Some(native) = error.downcast_ref::<crate::cli::NativeError>() {
            self.post_text(&native.text());
        }
    }

    /// Writes `text`, the message of a `NativeError` of the run, to the `-logfile` file (on disk or
    /// in memory), when the run's messages go there (`RunLog::post`).
    fn post_text(&mut self, text: &[u8]) {
        if let Some(target) = &mut self.target {
            target.write_to_file(text);
        }
    }

    // NCBI reference (598d8ae6): c++/src/corelib/ncbidiag.cpp:6683-6697 (cited at
    // `ncbi_app::Diag::write_log_file`: the file's handler ignores what a write returns)
    /// The end of a run that ended without an error, after its posts to the file of `-logfile`:
    /// where one failed (`DiagTarget::write_failed`, the start's too), LOSAT's error of a failed
    /// write (`cli::NativeError::write_failure`: "BLAST failed to write output", exit status 6 on
    /// the command line, `cli::main_entry`), where NCBI's run ends with exit status 0: a failed
    /// run never ends without an error (line RG's RGCUT-1, Owner 2026-12-04 Q-RGCUT=A; line RG-T
    /// item W2i). A run that ends with an error keeps it.
    pub(super) fn end(&self) -> Result<(), Error> {
        if self.start_failed || self.target.as_ref().is_some_and(DiagTarget::write_failed) {
            return Err(Error::search(
                &crate::cli::NativeError::write_failure().into(),
            ));
        }
        Ok(())
    }
}

#[cfg(all(test, target_os = "linux"))]
impl RunLog {
    /// The log of a run whose start's post to the file of `-logfile` failed (`start_failed`; a
    /// malformed `.ncbirc`'s post to `/dev/full`), for the tests of the batches' end (Linux only:
    /// `/dev/full`).
    pub(super) fn start_failed_for_tests() -> RunLog {
        RunLog {
            target: None,
            start_failed: true,
        }
    }
}

/// The messages of one search of a call (`RunLog::sink`).
pub(super) struct RunSink<'a> {
    log: &'a mut RunLog,
    diagnostics: &'a mut (dyn Write + Send),
    to_log: bool,
}

impl RunSink<'_> {
    /// `RunLog::failed`.
    pub(super) fn failed(&mut self, error: &anyhow::Error) -> Error {
        self.log.failed(error)
    }

    /// Where the messages written to this sink end up (`RunSink::write`): where the run's messages
    /// go (`RunLog::place`) with `to_log`, else the caller's diagnostics.
    fn place(&self) -> TextPlace {
        match self.to_log {
            true => self.log.place(),
            false => TextPlace::StandardError,
        }
    }
}

impl Write for RunSink<'_> {
    /// A text that NCBI inserts into `cerr` itself (`ostream::writing_cerr`: the lines of an
    /// alias file's id list) goes to the caller's diagnostics whatever the target, as the command
    /// line writes it on the terminal's standard error, not in the file of `-logfile`
    /// (`ostream::terminal_cerr`).
    fn write(&mut self, buf: &[u8]) -> std::io::Result<usize> {
        match (&mut self.log.target, self.to_log) {
            (Some(target), true) if !crate::report::ostream::writing_cerr() => {
                target.write_text(buf, &mut *self.diagnostics);
                Ok(buf.len())
            }
            _ => self.diagnostics.write(buf),
        }
    }

    fn flush(&mut self) -> std::io::Result<()> {
        self.diagnostics.flush()
    }
}

/// Whose error a caller's run writes (`CallerSink::error`), which decides where the command line
/// writes it.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ErrorSource {
    /// NCBI's message (a `NativeError`'s), which NCBI writes where the run's messages go
    /// (`CallerSink::add`).
    Ncbi,
    /// LOSAT's own refusal (`Error: ` and the error, as `main` writes it), which NCBI has no
    /// message for.
    Losat,
}

/// The writer of the messages that a caller's run writes for `cerr` (`CallerStart::sink`): they go
/// where the run's messages go (`RunLog::sink`: the file of `-logfile` in TBLASTX,
/// RPSBLAST and RPSTBLASTN, else the caller's diagnostics), as they come. It also writes what the
/// caller's run adds to the command line's messages for its arguments (`CallerSink::add`), among
/// them the error of an output that the run could not write (`CallerSink::error`), and says where
/// each went.
pub struct CallerSink<'a>(RunSink<'a>);

impl CallerSink<'_> {
    /// Writes `text`, what the caller's run adds to the command line's messages for its arguments
    /// (LOSAT Web writes outfmt 0, 6 and 7 besides the argv's `-outfmt`, and gives what the command
    /// line writes for those formats), and gives back where that is: the caller's diagnostics, the
    /// standard error, also where the run's messages go to the file of `-logfile`, which keeps what
    /// the command line's file holds for the arguments (line WQA's sweep, D3 review r2,
    /// 2026-11-19: the file had the other formats' lines); nowhere where the run's messages go
    /// nowhere (`-logfile ""` and `-logfile /dev/null` in TBLASTX, RPSBLAST and RPSTBLASTN,
    /// `DiagTarget::Discard`), as the command line's run of any format writes them nowhere there
    /// (D3 review r3, 2026-11-19).
    pub fn add(&mut self, text: &[u8]) -> TextPlace {
        match self.0.place() {
            TextPlace::Nowhere => TextPlace::Nowhere,
            TextPlace::StandardError | TextPlace::LogFile => {
                let _ = self.0.diagnostics.write_all(text);
                TextPlace::StandardError
            }
        }
    }

    /// Writes `text`, the error of an output that the run could not write (one that the command
    /// line's run of the arguments does not write: that run's own error ends the caller's run), and
    /// gives back where that is: NCBI's message (`ErrorSource::Ncbi`) where the run's other added
    /// messages go (`CallerSink::add`), LOSAT's own refusal (`ErrorSource::Losat`) to the caller's
    /// diagnostics, the standard error, which the command line writes it to whatever `-logfile` is
    /// (`cli::main_entry`). The place is the writer's own, so it stays where the text is (line
    /// WQA's sweep, D7, 2026-11-20).
    pub fn error(&mut self, text: &[u8], source: ErrorSource) -> TextPlace {
        match source {
            ErrorSource::Ncbi => self.add(text),
            ErrorSource::Losat => {
                let _ = self.0.diagnostics.write_all(text);
                TextPlace::StandardError
            }
        }
    }
}

impl Write for CallerSink<'_> {
    fn write(&mut self, buf: &[u8]) -> std::io::Result<usize> {
        self.0.write(buf)
    }

    fn flush(&mut self) -> std::io::Result<()> {
        self.0.flush()
    }
}

/// The application start of a run that its caller makes (LOSAT Web's adapter, which runs the start
/// of every run, as the command line does: `web_adapter::start_run`), with the files of the run
/// going to the caller's `RunFiles`: what `begin_with` left.
pub struct CallerStart {
    /// The error that ends the run at the configuration load (NCBI's report when the program's
    /// `.ini` or the file of `-conffile` ends it, LOSAT's refusal of the load), as `begin`'s.
    ended: Option<String>,
    /// The settings, or LOSAT's refusal of them, which the caller reports after it parsed the
    /// arguments (`ApplicationStart::settings`).
    settings: Result<ApplicationSettings, String>,
    /// Whether the arguments have `-dryrun` (`preparse`).
    dry_run: bool,
    /// The version text that the run prints in place of the rest (`version`).
    version: Option<String>,
    /// The `-logfile` target when the run's messages go there (`run_messages_follow_log`).
    log: RunLog,
    /// The `-logfile` target otherwise.
    target: Option<DiagTarget>,
    /// The reading of the arguments that the start's `-logfile` check made (`Opened::reading`),
    /// which the run's reader takes (`take_reading`, `web_adapter::try_parse_cli`).
    reading: Option<Reading>,
}

/// The start `start`, made from the arguments `words` (after the program's name) by the caller,
/// up to its configuration load (`open`, `Opened::load`): the configuration's messages that go to
/// `cerr` are written to `diagnostics`, the file of `-logfile` goes to `files`. `Err` when the
/// start ends before its `-logfile` target is open (a `-logfile` naming a file of the run's
/// directory); a start that ends at the load is a `CallerStart` whose `ended` is the error, and
/// whose file of `-logfile` has its messages. A version word (`-version` or a full version) is
/// printed where the command line's entry prints it, after the `-logfile` target is open and
/// before the load, which the start then does not make (`CallerStart::version`; line WQA's D14,
/// 2026-11-20). `words` are those that the run's reader reads after `losat <program>`
/// (`web_adapter::try_parse_cli`), which takes the reading that the start's `-logfile` check made
/// of them (`CallerStart::take_reading`), so that the run reads its arguments once.
pub fn begin_with<S: AsRef<OsStr> + Clone>(
    start: ApplicationStart,
    words: &[S],
    files: &RunFiles,
    diagnostics: &mut dyn Write,
) -> Result<CallerStart, String> {
    use crate::blastinput::ncbi_environment::{preparse, Preparsed};
    // A run of its own (LOSAT Web's), whose diagnostic stream never fails: LOSAT Web refuses
    // `-in_pssm` (`ncbi_exception::main_diag_failbit`), and no call it runs reads another's.
    let follows = run_messages_follow_log(start.program());
    let program = start.program();
    let version = crate::cli::ncbi_version_request(
        [OsStr::new("losat"), OsStr::new(program)]
            .into_iter()
            .chain(words.iter().map(AsRef::as_ref)),
    );
    // LOSAT Web's errors are text (its JSON): the start's messages are made from text
    // (`ApplicationStart`'s messages), so `Display` replaces no byte of them: the one message that
    // can hold bytes that are not UTF-8, a `-conffile` name's, is made from a name that its host
    // gives as text.
    let mut opened =
        open_with(start, words, Supplied::default(), files).map_err(|error| error.to_string())?;
    // NCBI reference (598d8ae6): c++/src/corelib/ncbiapp.cpp:926-1001
    // NCBI's application reads and prints the versions before it loads the configuration.
    let ended = match version {
        Some(_) => None,
        None => opened
            .write_load(diagnostics)
            .err()
            .map(|error| error.to_string()),
    };
    let start_failed = opened.target.write_failed();
    let (target, other) = match follows {
        true => (Some(opened.target), None),
        false => (None, Some(opened.target)),
    };
    let log = RunLog {
        target,
        start_failed,
    };
    Ok(CallerStart {
        ended,
        settings: opened.start.settings(),
        dry_run: matches!(preparse(words), Preparsed::Words { dryrun: true, .. }),
        version,
        log,
        target: other,
        reading: opened.reading,
    })
}

impl CallerStart {
    /// The error that ended the start, which ends the run, before its arguments are parsed.
    pub fn ended(&self) -> Option<&str> {
        self.ended.as_deref()
    }

    /// The settings of the start, or LOSAT's refusal of them (the error of the run after its
    /// arguments are parsed).
    pub fn settings(&self) -> Result<&ApplicationSettings, &str> {
        self.settings.as_ref().map_err(String::as_str)
    }

    /// Whether the run is a dry run, which ends after its arguments and settings.
    pub fn dry_run(&self) -> bool {
        self.dry_run
    }

    /// The text that the run prints to the command line's standard output in place of everything
    /// after the start's opening, where the arguments have a version word (`-version`,
    /// `-version-full`, `-version-full-xml`, `-version-full-json`): NCBI's application prints it
    /// before the configuration load (which this start then did not make) and the arguments, exit
    /// status 0 (`cli::ncbi_version_request`, which the command line's entry prints).
    pub fn version(&self) -> Option<&str> {
        self.version.as_deref()
    }

    /// The writer of the messages that the run writes for `cerr`: they go where the run's
    /// messages go (`RunLog::sink`: the file of `-logfile` in TBLASTX, RPSBLAST and RPSTBLASTN,
    /// else `diagnostics`), as they come (`CallerSink`).
    pub fn sink<'a>(&'a mut self, diagnostics: &'a mut (dyn Write + Send)) -> CallerSink<'a> {
        CallerSink(self.log.sink(diagnostics, true))
    }

    /// Where the messages written to `sink` end up (`RunLog::place`): the file of `-logfile`, or
    /// nowhere, where the run's messages go to its target (TBLASTX's, RPSBLAST's, RPSTBLASTN's:
    /// `run_messages_follow_log`), else the caller's diagnostics. LOSAT Web tells its host where
    /// the run's messages go (line WQA's sweep, D7, 2026-11-20).
    pub fn messages_place(&self) -> TextPlace {
        self.log.place()
    }

    /// Writes `text`, the message of a `NativeError` that ended the run, to the `-logfile` file
    /// when the run's messages go there, where the command line writes it (`RunLog::post`).
    pub fn post(&mut self, text: &[u8]) {
        self.log.post_text(text);
    }

    /// The reading of the arguments that the start's `-logfile` check made, which the run's reader
    /// takes (`web_adapter::try_parse_cli`) in place of a reading of its own, once: `None` after
    /// that, and where the check read none.
    pub(crate) fn take_reading(&mut self) -> Option<Reading> {
        self.reading.take()
    }

    /// The run's `-logfile` target, where the posts of an argument error go
    /// (`web_adapter::try_parse_cli`), as the command line's go to its own: `cerr` without one.
    pub(crate) fn target(&self) -> &DiagTarget {
        match (&self.log.target, &self.target) {
            (Some(target), _) | (None, Some(target)) => target,
            (None, None) => &DiagTarget::Stderr,
        }
    }

    /// The end of a run that ended without an error, after its posts to the file of `-logfile`
    /// (`RunLog::end`): where one failed, LOSAT's error of a failed write, as the command line's
    /// (line RG-T item W2i).
    pub fn log_end(&self) -> Result<(), String> {
        self.log.end().map_err(|error| error.to_string())
    }

    /// Closes the file of `-logfile` at the end of the run, after its last message: an opening of
    /// the run's file in a `Receiver`'s table (`RunFiles::log_target`), which the run's files give
    /// their receiver when they end (`RunFiles::end`).
    pub fn finish(self) {
        drop((self.log, self.target));
    }
}

#[cfg(test)]
#[path = "start_tests.rs"]
mod start_tests;
