//! The engine items that LOSAT Web's adapter (`web/adapter`, ABI v2: `docs/web/abi_v2.md`)
//! names, and nothing else. No NCBI counterpart: this is the boundary between this crate and
//! the adapter crate.
//!
//! Hidden from the documentation and outside the compatibility promise of the version number,
//! as the hidden modules are; `api` is the public surface. An item here can move to `api` later,
//! one at a time.
//!
//! Rules:
//! - The adapter names the engine through `losat::api` (public items) and this module only.
//! - Each item is named on its own (no glob, no module), so a new item shows in the pull
//!   request's diff of this file, and every item here is one the adapter uses.
//! - The adapter is code outside the crate: a function here must be sound for every value a
//!   safe caller can pass (no out-of-range read or write behind `unsafe`, whatever the input).
//!   A function whose soundness needs a narrower input gets a wrapper that fixes it
//!   ([`try_parse_cli`]).
//!
//! `web/adapter/tests/engine_boundary.rs` checks the first two rules; the third is the review's.

use std::ffi::OsString;

// The command line's arguments (`cli.rs`): the option types of every program, how NCBI's reader
// and LOSAT's refusals end an argv (the text that the command line prints where its reader
// stopped at a help word, an argument error's report, a refusal), and the command line's own
// errors.
pub use crate::cli::{ArgvError, Cli, Commands, NativeError, WEB_V2_PROGRAMS};

// The values that NCBI's arguments allow, as LOSAT's argument tables give them (`ncbi_app::args`,
// made from each program's NCBI XML): the genetic codes that `describe` lists and the tasks whose
// defaults it resolves (the defaults and the choices come with `described_parameters`).
pub use crate::ncbi_app::args::{genetic_codes, string_values};

/// `cli::try_parse_with_printing_start` for the command line's own arguments (`Cli`): the argv read
/// as the command line reads it after its application start (NCBI's reader, LOSAT's refusals,
/// the program's options: `cli::reader`). A run of ABI v2 makes its own start (`start_run`), so the
/// toolkit's words that the start reads (`-logfile`, `-conffile`, `-dryrun`) are taken, as the
/// library API takes them, and the help words stop the reader as on the command line, `-xmlhelp`
/// included: the run prints their text (`ArgvError::Printed`; line WQA's D14, 2026-11-20). The
/// versions are printed by the start (`CallerStart::version`) and never reach the reader.
///
/// The posts of an argument error go to the `-logfile` target of the run's start `started`
/// (`CallerStart::target`: the file of `-logfile`, which the run hands over with
/// `CallerStart::finish`), and the error's report is what the command line writes to its standard
/// error then: NCBI's usage, its line that points to the error logs, the line of `=`. Without a
/// start (an argv read on its own: `None`) the posts are the report's, as without `-logfile`. The
/// reader takes the start's reading of the arguments, which its `-logfile` check made
/// (`CallerStart::take_reading`), so that a run reads them once, as on the command line.
///
/// Only `Cli`: the adapter parses nothing else, so the façade does not offer the parser for any
/// other type.
pub fn try_parse_cli<I, S>(argv: I, started: Option<&mut CallerStart>) -> Result<Cli, ArgvError>
where
    I: IntoIterator<Item = S>,
    S: Into<OsString>,
{
    match started {
        Some(started) => {
            let checked = started.take_reading();
            crate::cli::try_parse_with_printing_start(argv, started.target(), checked)
        }
        None => crate::cli::try_parse_with_printing_start(
            argv,
            &crate::blastinput::ncbi_environment::DiagTarget::Stderr,
            None,
        ),
    }
}

/// The message of an argv that the reader or LOSAT's refusals end (`try_parse_cli`), as LOSAT Web
/// gives it to the host (docs/web/abi_v2.md §4): an argument error's report as the command line
/// writes it to its standard error, ending with its line end; LOSAT's refusal as the library API
/// gives it (`api::Error::Argv`: without the command line's `Error: ` and newline); the text that
/// the command line prints where the reader stopped at a help word.
pub fn argv_message(error: &ArgvError) -> String {
    error.to_string()
}

/// Scans `words` (the command line after the program's name) using `program`'s NCBI argument
/// definitions (`ncbi_app::args::scan_argv`), calling `visit(canonical_name, value)` for each
/// recognized option before `--` (`None` for a flag, `Some(value)` for an option taking a value).
pub fn scan_program_argv(
    program: &str,
    words: &[&str],
    mut visit: impl FnMut(&'static str, Option<&str>),
) {
    crate::ncbi_app::args::scan_argv(program, words, |name, value| {
        visit(name, value.and_then(std::ffi::OsStr::to_str));
    });
}

/// The input file names that a `windowmasker` run with `words` opens for reading
/// (`windowmasker::read_files`): `(for_logfile, for_out)`.
pub fn windowmasker_read_files(words: &[&str]) -> (Vec<Vec<u8>>, Vec<Vec<u8>>) {
    crate::windowmasker::read_files(words)
}

/// The input file names that a `blast_formatter` run with `words` opens for reading, where its
/// `-logfile` names a file; none otherwise, and its archive is then read by the run alone
/// (`blast_formatter::read_files`): `(for_logfile, for_out)`.
pub fn blast_formatter_read_files(words: &[&str]) -> (Vec<Vec<u8>>, Vec<Vec<u8>>) {
    crate::blast_formatter::read_files(words)
}

/// The outfmt (13 or 14) and the `-out` file of a `blast_formatter` run with `words` that writes
/// outfmt 13 or 14 to a file (`blast_formatter::xinclude_output`); `None` for another run.
pub fn blast_formatter_xinclude(words: &[&str]) -> Option<(u32, String)> {
    let (number, out) = crate::blast_formatter::xinclude_output(words)?;
    Some((u32::try_from(number).ok()?, out.into_string().ok()?))
}

/// The base of the side files of outfmt `number` (13: `.json`, else `.xml`) of a run whose `-out`
/// is `out`, with its directory: the side files are `<base>_<n>.json` or `<base>_<n>.xml`
/// (`report::blast_xml2::base_name`, NCBI's `s_GetBaseName`). LOSAT Web names the master file of
/// its ZIP archive of 13 or 14 after it (web/adapter `run::master_name`).
pub fn side_file_base(out: &str, number: u32) -> String {
    let base =
        crate::report::blast_xml2::files::base_name(std::path::Path::new(out), number != 13, true);
    String::from_utf8_lossy(&base).into_owned()
}

pub use crate::report::log_inputs::SearchDatabases;

/// File names that `seqdb` checks or opens for the databases `databases` of a search of `program`
/// with `arguments` ([`SearchDatabases`]: `-db` and the strategy's database with the run's use,
/// BLASTN's `-filtering_db` and a strategy's repeat filter database with the reads of their
/// sequences alone, `DbUse::REPEATS`: the repeat search looks up no Seq-id nor name of its hits;
/// `report::log_inputs::db_use`), and the taxonomy files that the search looks for along the
/// search path (`seqdb::taxdb::lookup_files`: `taxdb.bti` for a search that loads the subjects of
/// a database or whose report looks every taxid up, the `taxdb.btd` beside it where it looks names
/// up, `seqdb::TaxonomyRead`, and `taxonomy4blast.sqlite3` for a taxonomy filter that is widened),
/// as the command line's refusal of `-logfile` reads them (lines WQA D19b, D26, D35). The answer is
/// for the `-outfmt` of `arguments`, as for the shown command: a run of LOSAT Web writes its
/// program's own formats (0, 6 and 7) beside it, so its engine looks for the name database at 8, 9,
/// 11 and 12 too. That is safe: its log goes to a stream of the run's, never into the run's
/// directory, where the engine would find it. The databases of an imported strategy are opened as
/// the type of its program's subjects (line RG-F item F2f).
pub fn search_database_read_files(
    program: crate::api::Program,
    arguments: &[&str],
    registry: &dyn RegistryFiles,
    databases: SearchDatabases<'_>,
) -> Vec<Vec<u8>> {
    let SearchDatabases {
        dbs,
        filtering_dbs,
        strategy,
    } = databases;
    let strategy_db = strategy.and_then(|reads| reads.database.as_deref());
    let strategy_filtering_db = strategy.and_then(|reads| reads.filtering_db.as_deref());
    let (mut db_use, lookups) = crate::report::log_inputs::db_use(program.name(), arguments);
    // LOSAT Web writes outfmt 13 and 14 as the files of `-out results`, which the command that it
    // shows carries (docs/web/abi_v2.md, stream 4): its search reaches its report as that
    // command's does, never NCBI's XInclude error of a run without a file `-out`.
    db_use.note_option("out", Some(std::ffi::OsStr::new("results")));
    if strategy.is_some() {
        db_use.note_option("import_search_strategy", None);
    }
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/repeats_filter_cxx.cpp:374-399
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_objmgr_tools.cpp:206-213
    // The repeat search runs CLocalBlast directly for mask coordinates without formatting hits or
    // looking up subject Seq-ids in ISAMs. It opens `-filtering_db` (and a strategy's repeat
    // filter database) with the reads of their sequences alone: the options that filter or mask a
    // database are `-db`'s (`log_inputs::NamedDatabase`), as the command line's search reads it
    // (`DbUse::opened_by`: it reaches the repeat search here).
    let filtering_use = crate::seqdb::DbUse::REPEATS.opened_by(db_use);
    let searches_db = !dbs.is_empty() || strategy_db.is_some();
    let filters_db = !filtering_dbs.is_empty() || strategy_filtering_db.is_some();
    let none = crate::seqdb::TaxonomyRead::None;
    let read_by = |reads: bool, db_use: crate::seqdb::DbUse| {
        if reads {
            db_use.database_taxonomy()
        } else {
            none
        }
    };
    let database = read_by(searches_db, db_use).max(read_by(filters_db, filtering_use));
    let db_use = lookups.noted(db_use, database);
    if !searches_db && !filters_db && !db_use.reads_taxonomy_files(none) {
        return Vec::new();
    }
    let blastdb = crate::blastinput::ncbi_environment::ApplicationStart::with_files(
        program.name(),
        arguments,
        &[],
        registry,
    )
    .settings()
    .ok()
    .and_then(|settings| settings.blastdb);
    let seqtype = match (strategy, program) {
        (Some(reads), _) => reads.database_type,
        (
            None,
            crate::api::Program::Blastp
            | crate::api::Program::Blastx
            | crate::api::Program::Psiblast
            | crate::api::Program::Deltablast
            | crate::api::Program::Rpsblast
            | crate::api::Program::Rpstblastn,
        ) => crate::seqdb::SeqType::Protein,
        (
            None,
            crate::api::Program::Blastn
            | crate::api::Program::Tblastn
            | crate::api::Program::Tblastx,
        ) => crate::seqdb::SeqType::Nucleotide,
    };
    let mut out = Vec::new();
    let log = crate::blastinput::ncbi_environment::log_file(arguments)
        .map(std::ffi::OsStr::as_encoded_bytes);
    let push_db = |out: &mut Vec<Vec<u8>>,
                   db: &str,
                   db_type: crate::seqdb::SeqType,
                   db_use: crate::seqdb::DbUse| {
        let trimmed = crate::seqdb::db_argument_name_bytes(db.as_bytes());
        out.extend(crate::seqdb::alias::database_lookup_files(
            trimmed,
            db_type,
            blastdb.as_deref(),
            db_use,
            log,
        ));
    };
    for db in dbs.iter().copied().chain(strategy_db) {
        push_db(&mut out, db, seqtype, db_use);
    }
    out.extend(crate::seqdb::taxdb::lookup_files(
        blastdb.as_deref(),
        db_use,
        database,
    ));
    for fdb in filtering_dbs.iter().copied().chain(strategy_filtering_db) {
        push_db(
            &mut out,
            fdb,
            crate::seqdb::SeqType::Nucleotide,
            filtering_use,
        );
    }
    out
}

// NCBI reference (598d8ae6): c++/src/corelib/ncbiapp.cpp:843-879
// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:606-628
/// What the strategy file `bytes` of the `-import_search_strategy` of a search of `program`
/// (NCBI's name) makes the run read (`report::archive::read::import::strategy_reads`, the command
/// line's reading before it opens `-logfile`), where the argv gives `-db` or `-subject`
/// (`override_subject`) or not: its database, the repeat filter's database, the window masker's
/// taxid and its MegaBLAST index. `None` for a program whose command line does not import
/// strategies (`import::imports_strategies`), where the `-logfile` of `arguments` (the words after
/// the program's name) names no file (`special_log_target`: none, `-`, empty, `/dev/null`), so
/// that a run without one reads nothing more, as on the command line
/// (`report::log_inputs::check_disk_logfile_with`), and for bytes that do not read as a strategy
/// (the run's import reports them).
pub fn strategy_reads(
    program: &str,
    arguments: &[&str],
    bytes: &[u8],
    override_subject: bool,
) -> Option<StrategyReads> {
    if crate::blastinput::ncbi_environment::special_log_target(log_file(arguments)).is_some() {
        return None;
    }
    crate::report::archive::read::import::strategy_reads(
        program,
        std::io::Cursor::new(bytes),
        override_subject,
    )
}

// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:3800-3837
/// Whether a search of `program` (NCBI's name) whose argv gives `-import_search_strategy` reads
/// the input that its option `name` names, where the argv gives `-db` or `-subject`
/// (`database_given`) or not: `report::archive::read::import::kept_input`, the arguments that the
/// import keeps of the command line, for a program whose command line imports strategies
/// (`import::imports_strategies`); every input where it does not (its parser refuses the
/// option).
pub fn strategy_run_reads(program: &str, name: &str, database_given: bool) -> bool {
    use crate::report::archive::read::import::{imports_strategies, kept_input};
    !imports_strategies(program) || kept_input(name, database_given)
}

pub use crate::report::archive::read::import::StrategyReads;

// The NCBI application start of a run (`api::start`, line RG item E1w-3a): the words that it reads
// before the arguments (`preparse`, NCBI's scan of `-logfile`), the registry files that the host
// registered (`RegistryFiles`), and where the run's files go (`RunFiles`: the file of `-logfile`).
// A search of records takes the start's settings for the taxonomy database of its reports
// (`give_subject_taxdb`, as `api::run`'s call takes its own; line RG-XT X7-2h K9).
pub use crate::api::start::{give_subject_taxdb, CallerSink, CallerStart, ErrorSource};
pub use crate::blastinput::ncbi_environment::{
    log_file, preparse, ApplicationSettings, Preparsed, RegistryFiles, TextPlace,
};
pub use crate::report::run_files::{FileReceiver, FileStream, RunFileOption, RunFiles};
/// The names of the command line's programs (`losat <program>`, and the names that run one without
/// its word): LOSAT Web's tool run tells a program that it does not run from a name that is none.
pub use crate::utils::entry_names::ENTRY_NAMES as PROGRAMS;

// The search strategy file of a run (`-export_search_strategy`, line RG item F1w): made through the
// run's files where the command line makes it, and given to each search of the run.
pub use crate::report::archive::strategy::StrategyFile;

/// What LOSAT Web reads of the arguments of a search that may write `-export_search_strategy`
/// (`search_files`): the name of the strategy file, the program's label in NCBI's messages, the
/// files that the search reads, `-query`, `-subject`, the PSSM inputs (`-in_pssm`, `-in_msa`),
/// psiblast's PHI-BLAST pattern file (`-phi_pattern`) and BLASTN's `-window_masker_db`, and what
/// the search reads from the run's working directory: the filters of the database of `-db`
/// (`filter`, `None` without `-db`) and BLASTN's `-filtering_db` (`repeats`). The files that the
/// run writes (`-logfile`, `-out_pssm`, `-out_ascii_pssm`) are files of its table, which the
/// strategy file shares as on the command line (line WQA D37).
struct SearchFiles<'a> {
    strategy: Option<&'a std::path::Path>,
    label: &'a str,
    query: &'a std::path::Path,
    subject: Option<&'a std::path::Path>,
    in_pssm: Option<&'a std::path::Path>,
    in_msa: Option<&'a std::path::Path>,
    phi_pattern: Option<&'a std::path::Path>,
    masker: Option<&'a std::ffi::OsStr>,
    filter: Option<&'a crate::blastinput::db_filter::DbFilterArgs>,
    repeats: Option<&'a std::ffi::OsStr>,
}

impl<'a> SearchFiles<'a> {
    fn new(
        label: &'static str,
        strategy: Option<&'a std::path::Path>,
        query: &'a std::path::Path,
        subject: Option<&'a std::path::Path>,
        filter: Option<&'a crate::blastinput::db_filter::DbFilterArgs>,
    ) -> Self {
        Self {
            strategy,
            label,
            query,
            subject,
            in_pssm: None,
            in_msa: None,
            phi_pattern: None,
            masker: None,
            filter,
            repeats: None,
        }
    }
}

/// `SearchFiles` of the arguments `command`: `None` for a program that writes no strategy file.
fn search_files(command: &Commands) -> Option<SearchFiles<'_>> {
    macro_rules! base_files {
        ($label:expr, $args:expr) => {
            SearchFiles::new(
                $label,
                $args.export_search_strategy.as_deref(),
                $args.query.as_path(),
                $args.subject.as_deref(),
                $args.db.is_some().then_some(&$args.db_filter),
            )
        };
    }
    match command {
        Commands::Blastp(args) => {
            let mut files = base_files!(args.app.name(), args);
            if let Some(pssm) = args.psiblast_pssm.as_ref() {
                files.in_pssm = pssm.in_pssm.as_deref();
                files.in_msa = pssm.in_msa.as_ref().map(|m| m.path.as_path());
                files.phi_pattern = pssm.phi_pattern.as_deref();
            }
            Some(files)
        }
        Commands::Psiblast(args) => {
            let mut files = base_files!("PSIBLAST", args);
            files.in_pssm = args.in_pssm.as_deref();
            files.in_msa = args.in_msa.as_deref();
            files.phi_pattern = args.phi_pattern.as_deref();
            Some(files)
        }
        Commands::Blastn(args) => {
            let mut files = base_files!("BLASTN", args);
            files.masker = args.window_masker_db.as_deref();
            files.repeats = args.filtering_db.as_deref();
            Some(files)
        }
        Commands::Tblastn(args) => Some(SearchFiles {
            in_pssm: args.in_pssm.as_deref(),
            ..base_files!("TBLASTN", args)
        }),
        Commands::Tblastx(args) => Some(base_files!("TBLASTX", args)),
        Commands::Blastx(args) => Some(base_files!("BLASTX", args)),
        _ => None,
    }
}

/// The `-export_search_strategy` file of the arguments `command` of a run whose files go to
/// `run_files` (LOSAT Web: `RunFiles::Receiver`), made where the command line makes it
/// (`strategy::open_strategy_file_in`, as the command line's `open_strategy_file`): after the
/// settings and a dry run's end, before `-outfmt` is read. `None` without the option. The error is
/// the command line's (NCBI's `File is not accessible` for a name that the command line cannot
/// open, also a name in a folder that the run's files do not have); the file is named as the
/// command line's file (`s.asn` for `./s.asn`). The files that the search reads, which the command
/// line's strategy file empties before the search reads them and LOSAT Web refuses under their
/// option, are its `-query`, `-subject`, the PSSM inputs (`-in_pssm`, `-in_msa`), psiblast's
/// `-phi_pattern` (the command line then reads no pattern: `PHI pattern not read`), BLASTN's
/// `-window_masker_db`, and the files of the run's working directory that the search reads (`-db`,
/// the lists of its filters, BLASTN's `-filtering_db`); any other file of the run's files and a
/// file that the search reads or checks, present or missing, is LOSAT Web's refusal of a file of
/// the run's directory (`RunFiles::strategy_target`, `StrategyTarget::Existing`). A file that the
/// run writes (`-logfile`, `-out_pssm`, `-out_ascii_pssm`) is one file with the strategy file of
/// its name, as on the command line (the run's table, `RunFiles::open_file`; line WQA D37).
pub fn open_strategy_file(
    command: &Commands,
    run_files: &RunFiles,
) -> anyhow::Result<Option<StrategyFile>> {
    use crate::report::run_files::RunFileName;
    let Some(files) = search_files(command) else {
        return Ok(None);
    };
    let mut others = vec![RunFileName {
        option: "query",
        name: files.query.as_os_str(),
    }];
    others.extend(files.subject.map(|subject| RunFileName {
        option: "subject",
        name: subject.as_os_str(),
    }));
    others.extend(files.in_pssm.map(|in_pssm| RunFileName {
        option: "in_pssm",
        name: in_pssm.as_os_str(),
    }));
    others.extend(files.in_msa.map(|in_msa| RunFileName {
        option: "in_msa",
        name: in_msa.as_os_str(),
    }));
    others.extend(files.phi_pattern.map(|pattern| RunFileName {
        option: "phi_pattern",
        name: pattern.as_os_str(),
    }));
    others.extend(files.masker.map(|masker| RunFileName {
        option: "window_masker_db",
        name: masker,
    }));
    // The files of the run's working directory that the search reads (docs/web/abi_v2.md §3), which
    // the host gives the engine there: with `-db` (line WQA D12a) the database and the lists of its
    // filters, with BLASTN's `-filtering_db` (line RG item D4) the database of repeats. The lists are
    // compared under their options; any other file of that directory that a relative name opens is
    // a database's (the taxonomy database's too): `-filtering_db`'s for a name that starts with its
    // value or in a run without `-db`, else `-db`'s.
    if files.filter.is_some() || files.repeats.is_some() {
        if let Some(filter) = files.filter {
            for (option, list) in [
                ("gilist", &filter.gilist),
                ("negative_gilist", &filter.negative_gilist),
                ("seqidlist", &filter.seqidlist),
                ("negative_seqidlist", &filter.negative_seqidlist),
                ("taxidlist", &filter.taxidlist),
                ("negative_taxidlist", &filter.negative_taxidlist),
                ("ipglist", &filter.ipglist),
                ("negative_ipglist", &filter.negative_ipglist),
            ] {
                others.extend(list.as_deref().map(|name| RunFileName {
                    option,
                    name: std::ffi::OsStr::new(name),
                }));
            }
        }
        let read_there = files
            .strategy
            .filter(|path| path.is_relative() && path.is_file());
        if let Some(path) = read_there {
            let repeats = files.filter.is_none()
                || files.repeats.is_some_and(|repeats| {
                    crate::utils::os_bytes::os_str_bytes(path.as_os_str())
                        .starts_with(&crate::utils::os_bytes::os_str_bytes(repeats))
                });
            others.push(RunFileName {
                option: if repeats { "filtering_db" } else { "db" },
                name: path.as_os_str(),
            });
        }
    }
    crate::report::archive::strategy::open_strategy_file_in(
        run_files,
        files.strategy,
        files.label,
        &others,
    )
}

/// Gives the search of `command` (a search of LOSAT Web's run of the argv, `run_local`) the export
/// of its requests into `file` (`open_strategy_file`), made as the command line's run makes it
/// (`StrategyExport::for_args`, the program's `StrategyArgs`), with the `HitlistSize` of the argv's
/// format numbered `outfmt`, none for a value that the early reading left to the formatting
/// handler (`early_format_choice`), as the command line's (the archive's request shares the
/// export's options handle, `run_local` and `run_database`).
pub fn give_strategy(command: &mut Commands, file: StrategyFile, outfmt: Option<i32>) {
    use crate::report::archive::strategy::{StrategyArgs, StrategyExport};
    let options = crate::report::archive::OptionsHandle::default();
    let export =
        |args: &dyn StrategyArgs| Some(StrategyExport::for_args(args, file, outfmt, &options));
    match command {
        Commands::Blastp(args) => args.strategy = export(&*args),
        Commands::Blastn(args) => args.strategy = export(&*args),
        Commands::Tblastn(args) => args.strategy = export(&*args),
        Commands::Tblastx(args) => args.strategy = export(&*args),
        Commands::Blastx(args) => args.strategy = export(&*args),
        _ => {}
    }
}

/// The `-export_search_strategy` name of the arguments `command`, if any: a run that writes the file
/// reads its records as the command line's reader then reads them (their deflines kept, LOSAT
/// Web's `store`).
pub fn export_search_strategy_of(command: &Commands) -> Option<&std::path::Path> {
    search_files(command)?.strategy
}

/// The NCBI application start of a run of `program` with the arguments `words` (after the
/// program's name), as the command line's (`cli::main_entry`) in an environment of the
/// `variables` alone, with the registry files of `files` (`ApplicationStart::with_files`) and the
/// file of `-logfile` going to `run_files` (`api::start::begin_with`): the messages that go to
/// `cerr` are written to `diagnostics`.
pub fn start_run(
    program: &str,
    words: &[&str],
    variables: &[(&str, &str)],
    files: &dyn RegistryFiles,
    run_files: &RunFiles,
    diagnostics: &mut dyn std::io::Write,
) -> Result<CallerStart, String> {
    let start = crate::blastinput::ncbi_environment::ApplicationStart::with_files(
        program, words, variables, files,
    );
    crate::api::start::begin_with(start, words, run_files, diagnostics)
}

/// Runs `windowmasker` with `words` (the command line after `losat windowmasker`) as the command
/// line runs it in its working directory, and its exit status (the tool runs of ABI v2,
/// `losat_web2_tool`; line NP WW3a, 2026-11-22): it opens its input files by name in the run's
/// working directory, which LOSAT Web's host gives the engine (docs/web/abi_v2.md §3), reads `input`
/// where the command line reads its standard input, writes its standard output to `out` and its
/// standard error to `err`, and gives the files that it writes (`-out FILE`, `-logfile FILE`) to
/// `run_files` (`RunFiles::Receiver`: each file as it is written when the receiver opens it,
/// `FileReceiver::open`, else whole when the run ends; one file per path, also where the run opens
/// it twice, `-out x -logfile x`, as the system shares it). The application start is the command
/// line's (its environment and its registry files: the run's `.ncbirc`, the file of `-conffile`),
/// and `-xmlhelp` prints NCBI's XML, as there.
pub fn run_windowmasker(
    words: &[&str],
    run_files: &RunFiles,
    input: &mut dyn std::io::Read,
    out: &mut dyn std::io::Write,
    err: &mut dyn std::io::Write,
) -> i32 {
    let words: Vec<OsString> = words.iter().map(OsString::from).collect();
    crate::windowmasker::APP.run_in(&words, run_files, input, out, err)
}

/// Runs `blast_formatter` with `words` (the command line after `blast_formatter`), its written
/// files going to `files`, `input` as its standard input, `out` as its standard output and `err`
/// as its standard error; the exit status (`blast_formatter::run_in`).
pub fn run_blast_formatter(
    words: &[&str],
    files: &RunFiles,
    input: &mut dyn std::io::Read,
    out: &mut dyn std::io::Write,
    err: &mut dyn std::io::Write,
) -> i32 {
    let words: Vec<OsString> = words.iter().map(OsString::from).collect();
    crate::blast_formatter::run_in(&words, files, input, out, err)
}

/// Runs a tool's `check_in` with a `FileReceiver` capturing `-logfile` bytes and carrying
/// `(read, out_read)` so self-referencing `-logfile`/`-out` names are refused.
fn check_tool_in(
    words: &[&str],
    read_files: fn(&[OsString]) -> (Vec<Vec<u8>>, Vec<Vec<u8>>),
    check_in: fn(&[OsString], &RunFiles, &mut dyn std::io::Write, &mut dyn std::io::Write) -> i32,
) -> Result<(), String> {
    use std::sync::{Arc, Mutex};
    struct Log {
        bytes: Mutex<Vec<u8>>,
        read: Vec<Vec<u8>>,
        out_read: Vec<Vec<u8>>,
    }
    impl FileReceiver for Log {
        fn receive(&self, _name: &[u8], bytes: &[u8]) -> std::io::Result<()> {
            self.bytes
                .lock()
                .unwrap_or_else(std::sync::PoisonError::into_inner)
                .extend_from_slice(bytes);
            Ok(())
        }

        fn read_files(&self) -> &[Vec<u8>] {
            &self.read
        }

        fn output_read_files(&self) -> &[Vec<u8>] {
            &self.out_read
        }
    }
    let words: Vec<OsString> = words.iter().map(OsString::from).collect();
    let (read, out_read) = read_files(&words);
    let log = Arc::new(Log {
        bytes: Mutex::new(Vec::new()),
        read,
        out_read,
    });
    let mut out = Vec::new();
    let mut err = Vec::new();
    let status = check_in(&words, &RunFiles::receiver(log.clone()), &mut out, &mut err);
    if status == 0 {
        return Ok(());
    }
    err.extend_from_slice(&out);
    err.extend_from_slice(
        &log.bytes
            .lock()
            .unwrap_or_else(std::sync::PoisonError::into_inner),
    );
    if err.last() == Some(&b'\n') {
        err.pop();
    }
    Err(String::from_utf8_lossy(&err).into_owned())
}

/// Checks `words` (the command line after `windowmasker`) as the command line reads them, up to
/// where `windowmasker` reads an input past its start (`windowmasker::CHECK`; line NP WW3a,
/// D-WW3-10, 2026-11-23; line NP WW4f): the masking up to its opening of `-out`, which opens `-in`
/// and reads its start; `-mk_counts` without an id list up to its opening of `-out`; `-convert` and
/// `-mk_counts` with an id list before they read the counts or the list. `Err` with what the
/// command line writes for the words that it refuses: its standard error, then the file of
/// `-logfile` where the argv has one, without the last line end.
pub fn check_windowmasker(words: &[&str]) -> Result<(), String> {
    check_tool_in(
        words,
        crate::windowmasker::read_files,
        |words, files, out, err| {
            crate::windowmasker::APP.check_in(crate::windowmasker::CHECK, words, files, out, err)
        },
    )
}

/// Checks `words` (the command line after `blast_formatter`) as the command line reads them before
/// `blast_formatter` opens `-archive` (`blast_formatter::check_in`). `Err` with what the command
/// line writes for the words that it refuses, without the last line end.
pub fn check_blast_formatter(words: &[&str]) -> Result<(), String> {
    check_tool_in(
        words,
        crate::blast_formatter::read_files,
        crate::blast_formatter::check_in,
    )
}

/// Runs `dustmasker` with `words` (the command line after `losat dustmasker`) as the command line runs
/// it in its working directory, and its exit status (the tool runs of ABI v2, `losat_web2_tool`;
/// line NP WW4c, 2026-11-28): as `run_windowmasker`, its input files are opened by name in the
/// run's working directory, `input` is its standard input, `out` and `err` its standard output and
/// error, and its files (`-out FILE`, `-logfile FILE`) go to `run_files` (`dustmasker::APP`).
pub fn run_dustmasker(
    words: &[&str],
    run_files: &RunFiles,
    input: &mut dyn std::io::Read,
    out: &mut dyn std::io::Write,
    err: &mut dyn std::io::Write,
) -> i32 {
    let words: Vec<OsString> = words.iter().map(OsString::from).collect();
    crate::dustmasker::APP.run_in(&words, run_files, input, out, err)
}

/// Checks `words` (the command line after `dustmasker`) as the command line reads them, up to
/// where `dustmasker` reads its input past the start: `-out` opened, the writer made, `-in` opened
/// (`dustmasker::CHECK`; line NP WW4c, WW4f). `Err` with what the command line
/// writes for the words that it refuses: its standard error, then the file of `-logfile`, without
/// the last line end.
pub fn check_dustmasker(words: &[&str]) -> Result<(), String> {
    check_tool_in(
        words,
        crate::dustmasker::read_files,
        |words, files, out, err| {
            crate::dustmasker::APP.check_in(crate::dustmasker::CHECK, words, files, out, err)
        },
    )
}

/// The input file names that a `dustmasker` run with `words` opens for reading
/// (`dustmasker::read_files`): `(for_logfile, for_out)`.
pub fn dustmasker_read_files(words: &[&str]) -> (Vec<Vec<u8>>, Vec<Vec<u8>>) {
    crate::dustmasker::read_files(words)
}

/// Runs `segmasker` with `words` (the command line after `losat segmasker`) as the command line runs
/// it in its working directory, and its exit status (the tool runs of ABI v2, `losat_web2_tool`;
/// line NP WW4c, 2026-11-28): as `run_windowmasker`, its input files are opened by name in the
/// run's working directory, `input` is its standard input, `out` and `err` its standard output and
/// error, and its files (`-out FILE`, `-logfile FILE`) go to `run_files` (`segmasker::APP`).
pub fn run_segmasker(
    words: &[&str],
    run_files: &RunFiles,
    input: &mut dyn std::io::Read,
    out: &mut dyn std::io::Write,
    err: &mut dyn std::io::Write,
) -> i32 {
    let words: Vec<OsString> = words.iter().map(OsString::from).collect();
    crate::segmasker::APP.run_in(&words, run_files, input, out, err)
}

/// Checks `words` (the command line after `segmasker`) as the command line reads them, up to
/// `segmasker`'s opening of `-out` (`segmasker::CHECK`; line NP WW4c, WW4f). `Err` with what the command line
/// writes for the words that it refuses: its standard error, then the file of `-logfile`, without
/// the last line end.
pub fn check_segmasker(words: &[&str]) -> Result<(), String> {
    check_tool_in(
        words,
        crate::segmasker::read_files,
        |words, files, out, err| {
            crate::segmasker::APP.check_in(crate::segmasker::CHECK, words, files, out, err)
        },
    )
}

/// The input file names that a `segmasker` run with `words` opens for reading
/// (`segmasker::read_files`): `(for_logfile, for_out)`.
pub fn segmasker_read_files(words: &[&str]) -> (Vec<Vec<u8>>, Vec<Vec<u8>>) {
    crate::segmasker::read_files(words)
}

/// Runs `convert2blastmask` with `words` (the command line after `losat convert2blastmask`) as the command line runs
/// it in its working directory, and its exit status (the tool runs of ABI v2, `losat_web2_tool`;
/// line NP WW4c, 2026-11-28): as `run_windowmasker`, its input files are opened by name in the
/// run's working directory, `input` is its standard input, `out` and `err` its standard output and
/// error, and its files (`-out FILE`, `-logfile FILE`) go to `run_files` (`convert2blastmask::APP`).
pub fn run_convert2blastmask(
    words: &[&str],
    run_files: &RunFiles,
    input: &mut dyn std::io::Read,
    out: &mut dyn std::io::Write,
    err: &mut dyn std::io::Write,
) -> i32 {
    let words: Vec<OsString> = words.iter().map(OsString::from).collect();
    crate::convert2blastmask::APP.run_in(&words, run_files, input, out, err)
}

/// Checks `words` (the command line after `convert2blastmask`) as the command line reads them, up
/// to `convert2blastmask`'s opening of `-out` (`convert2blastmask::CHECK`; line NP WW4c, WW4f). `Err` with what the command line
/// writes for the words that it refuses: its standard error, then the file of `-logfile`, without
/// the last line end.
pub fn check_convert2blastmask(words: &[&str]) -> Result<(), String> {
    check_tool_in(
        words,
        crate::convert2blastmask::read_files,
        |words, files, out, err| {
            crate::convert2blastmask::APP.check_in(
                crate::convert2blastmask::CHECK,
                words,
                files,
                out,
                err,
            )
        },
    )
}

/// The input file names that a `convert2blastmask` run with `words` opens for reading
/// (`convert2blastmask::read_files`): `(for_logfile, for_out)`.
pub fn convert2blastmask_read_files(words: &[&str]) -> (Vec<Vec<u8>>, Vec<Vec<u8>>) {
    crate::convert2blastmask::read_files(words)
}

/// Runs `blastdbcmd` with `words` (the command line after `losat blastdbcmd`) as the command line
/// runs it in its working directory, and its exit status (the tool runs of ABI v2,
/// `losat_web2_tool`; line WPUB item S14, 2026-12-21): as `run_windowmasker`, the files of its
/// database and its batch files are opened by name in the run's working directory, `input` is its
/// standard input, `out` and `err` its standard output and error, and its files (`-out FILE`,
/// `-logfile FILE`) go to `run_files` (`blastdbcmd::APP`).
pub fn run_blastdbcmd(
    words: &[&str],
    run_files: &RunFiles,
    input: &mut dyn std::io::Read,
    out: &mut dyn std::io::Write,
    err: &mut dyn std::io::Write,
) -> i32 {
    let words: Vec<OsString> = words.iter().map(OsString::from).collect();
    crate::blastdbcmd::APP.run_in(&words, run_files, input, out, err)
}

/// Checks `words` (the command line after `blastdbcmd`) as the command line reads them, up to
/// `blastdbcmd`'s opening of `-out`, before the database (`blastdbcmd::CHECK`). `Err` with what
/// the command line writes for the words that it refuses: its standard error, then the file of
/// `-logfile`, without the last line end.
pub fn check_blastdbcmd(words: &[&str]) -> Result<(), String> {
    check_tool_in(
        words,
        crate::blastdbcmd::read_files,
        |words, files, out, err| {
            crate::blastdbcmd::APP.check_in(crate::blastdbcmd::CHECK, words, files, out, err)
        },
    )
}

/// Which of the files that a `blastdbcmd` run with `words` makes it then reads
/// (`blastdbcmd::read_files`): `(for_logfile, for_out)`.
pub fn blastdbcmd_read_files(words: &[&str]) -> (Vec<Vec<u8>>, Vec<Vec<u8>>) {
    crate::blastdbcmd::read_files(words)
}

/// Runs `makeblastdb` with `words` (the command line after `losat makeblastdb`) as the command
/// line runs it in its working directory, and its exit status (the tool runs of ABI v2,
/// `losat_web2_tool`; line NP WW4b1, D-WW4b-1, 2026-11-27): it reads and writes its files by name
/// in the run's working directory as the command line does (the file system, which LOSAT Web's
/// host gives the engine for a tool run: docs/web/abi_v2.md §3), reads `input` where the command
/// line reads its standard input, writes its standard output to `out` and its standard error to
/// `err`, and its dates are those of the zone of `TZ` (`writedb::time::LocalTime::now`). The
/// application start is the command line's (its environment and its registry files: the run's
/// `.ncbirc`, `makeblastdb.ini`, the file of `-conffile`), and `-xmlhelp` prints NCBI's XML, as
/// there. The file of `-logfile` is the command line's where it is a file of the working
/// directory, and goes to `files` where it is a file elsewhere (`/tmp/mk.log`), on the run's
/// standard output for `/dev/stdout` and on its standard error for `/dev/stderr`, a line at a time
/// as there; `files` is a `Receiver` whose run writes its working directory
/// (`FileReceiver::writes_working_directory`; docs/web/abi_v2.md §4, line NP WW4b1 R2,
/// 2026-11-28).
pub fn run_makeblastdb(
    words: &[&str],
    files: &RunFiles,
    input: &mut dyn std::io::Read,
    out: &mut dyn std::io::Write,
    err: &mut dyn std::io::Write,
) -> i32 {
    crate::api::tools::makeblastdb_call(
        words,
        input,
        out,
        err,
        crate::api::tools::MakeblastdbCall::WebRun,
        files,
    )
    .status
}

/// Checks the words of a `makeblastdb` run as `run_makeblastdb` runs them, up to where the build
/// begins (`api::run_makeblastdb` before `Run`): the application start (which reads the registry
/// files of the run's working directory), NCBI's reader, LOSAT's refusals and settings, and
/// makeblastdb's checks of the environment and the registry (LOSAT Web's validation of a tool's
/// words, `losat_web2_validate`; line NP WW4b1, D-WW4b-3, 2026-11-27, as D-WW3-7). It opens no
/// file for writing: the file of `-logfile` is a file of the run's table (in memory) where the
/// run opens one, and where
/// the run's messages stay on its standard error (a name in a folder that the working directory
/// does not have, a folder) they stay there, as the run reads the name (`RunFiles::log_target`;
/// line NP WW4b1 R2, 2026-11-28). `Err` with what the command line writes for the words that it
/// refuses: its standard error, then its standard output and the file of `-logfile`, without the
/// last line end.
pub fn check_makeblastdb(words: &[&str]) -> Result<(), String> {
    /// The files of a checked makeblastdb run (`run_makeblastdb`'s), which writes none: what the
    /// check wrote to the file of `-logfile` (the run's table gives it when the run's files end).
    #[derive(Default)]
    struct WorkingDirectory(std::sync::Mutex<Vec<u8>>);
    impl FileReceiver for WorkingDirectory {
        fn receive(&self, _name: &[u8], bytes: &[u8]) -> std::io::Result<()> {
            self.0
                .lock()
                .unwrap_or_else(std::sync::PoisonError::into_inner)
                .extend_from_slice(bytes);
            Ok(())
        }

        fn writes_working_directory(&self) -> bool {
            true
        }
    }
    let mut out = Vec::new();
    let mut err = Vec::new();
    let log = std::sync::Arc::new(WorkingDirectory::default());
    let files = RunFiles::receiver(log.clone());
    let end = crate::api::tools::makeblastdb_call(
        words,
        &mut std::io::empty(),
        &mut out,
        &mut err,
        crate::api::tools::MakeblastdbCall::WebCheck,
        &files,
    );
    if end.status == 0 {
        return Ok(());
    }
    err.extend_from_slice(&out);
    err.extend_from_slice(
        &log.0
            .lock()
            .unwrap_or_else(std::sync::PoisonError::into_inner),
    );
    if err.last() == Some(&b'\n') {
        err.pop();
    }
    Err(String::from_utf8_lossy(&err).into_owned())
}

/// What a run of the tool `program` (`windowmasker`, `blast_formatter`, `makeblastdb`,
/// `dustmasker`, `segmasker`, `convert2blastmask` or `blastdbcmd`) with `words` (the command line
/// after the tool's name) prints in place of its run, on its standard output (`ncbi_app::prints`):
/// `"version"` or `"help"`; `None` for words that run or that the reader refuses, and for a program
/// that is not one of these tools. Read from the words alone: the start cannot see the run's files,
/// and a run whose configuration fails to load (a `-conffile` that it does not find or cannot read)
/// ends with that error before the reader, where this says `"help"`. LOSAT Web's *start* of a
/// tool's argv (`losat_web2_start`, docs/web/abi_v2.md §4; line WQA WSR-B2, 2026-12-01).
pub fn tool_prints(program: &str, words: &[&str]) -> Option<&'static str> {
    let tool: &crate::ncbi_app::Tool = match program {
        "windowmasker" => &crate::windowmasker::TOOL,
        "blast_formatter" => &crate::blast_formatter::TOOL,
        "makeblastdb" => crate::cli::reader::tool("makeblastdb")?,
        "dustmasker" => &crate::dustmasker::TOOL,
        "segmasker" => &crate::segmasker::TOOL,
        "convert2blastmask" => &crate::convert2blastmask::TOOL,
        "blastdbcmd" => &crate::blastdbcmd::TOOL,
        _ => return None,
    };
    let words: Vec<OsString> = words.iter().map(OsString::from).collect();
    crate::ncbi_app::prints(tool, &words)
}

// The checks of the options alone, without the inputs (the `validate` of ABI v2), and BLASTN's
// effective values of the options (the defaults that `describe` shows).
pub use crate::algorithm::blastn::coordination::{
    configure_task, determine_effective_word_size, determine_evalue, determine_scoring_params,
    determine_window_size,
};
pub use crate::algorithm::blastn::scoring::{check_losat_limits, check_scoring_options};
pub use crate::algorithm::blastn::BlastnArgs;

/// The counts of BLASTN's report (the hit list size and the pairwise format's numbers) of a run
/// that writes the output formats `outfmts`, as the run derives them before its checks of the
/// options (`process_options`: `blastn::scoring::report_counts_of`, from an imported search
/// strategy's `HitlistSize` where `args` has one), used by `web/adapter`'s `validate` for those
/// checks (`check_scoring_options`).
pub fn blastn_report_counts(
    args: &BlastnArgs,
    outfmts: &[i32],
) -> anyhow::Result<crate::blastinput::report_counts::ReportCounts> {
    crate::algorithm::blastn::scoring::report_counts_of(args, outfmts).map(|(counts, _)| counts)
}

// The databases of a run, which its searches (one per format group, and each run alone of a format
// or an archive) share: the first search opens the database of `-db`, and each later one reads it,
// as a library call's searches do. A run makes one (`Default`), of the argv whose database it holds.
pub use crate::api::held::HeldDatabases as RunDatabases;

/// Gives BLASTN's `-filtering_db` its repeat search with the run's `settings` (the lookup of the
/// database as of `-db`: the run's working directory and registry), as the command line does
/// before a search; nothing without the option (`BlastnArgs::resolve_repeat_filter`).
pub fn resolve_blastn_repeat_filter(args: &mut BlastnArgs, settings: &ApplicationSettings) {
    args.resolve_repeat_filter(settings);
}

/// One search of the records `query` against the database of `-db` of `command`, opened by name
/// with the run's application `settings`, as the command line opens it (LOSAT Web's host gives the
/// engine the run's working directory, line WQA D12a), or read from the run's `databases` where a
/// search before has opened it: the library's dispatch to the program
/// (`api::run::search_database`).
pub fn run_database(
    command: Commands,
    query: &[crate::api::FastaRecord],
    query_end: &crate::api::QueryEnd,
    settings: ApplicationSettings,
    databases: &mut RunDatabases,
    outputs: &mut ReportOutputs<'_>,
) -> anyhow::Result<()> {
    // The host's records hold their letters.
    crate::api::search_database(
        command, query, None, query_end, settings, databases, outputs,
    )
}

// A search of records takes the start's settings for the file of an unknown `-matrix`
// (`give_subject_matrix_search`, as `api::run`'s call takes its own; line RG-XT
// web-matrix-search-path).
pub use crate::api::start::give_subject_matrix_search;

pub use crate::algorithm::blastp::blast_engine::check_options as check_blastp_options;
pub use crate::algorithm::blastx::check_options as check_blastx_options;
pub use crate::algorithm::blastx::BlastxArgs;
pub use crate::algorithm::tblastn::check_options as check_tblastn_options;
pub use crate::algorithm::tblastx::blast_engine::check_options as check_tblastx_options;
pub use crate::utils::threading::validate_threads;

/// Routes a `psiblast` run's `-out_pssm` and `-out_ascii_pssm` writes through `run_files`
/// (`RunFiles::Receiver` in LOSAT Web). Nothing if `args` is not a `psiblast` search.
pub fn give_pssm_run_files(args: &mut crate::algorithm::blastp::BlastpArgs, run_files: RunFiles) {
    if let Some(pssm) = args.psiblast_pssm.as_mut() {
        pssm.run_files = run_files;
    }
}

/// Checks `outfmt` against the output formats that LOSAT's `psiblast` supports
/// (`PsiblastArgs::check_outfmt`).
pub fn check_psiblast_outfmt(outfmt: &str, strategy: bool) -> anyhow::Result<()> {
    crate::algorithm::psiblast::PsiblastArgs::check_outfmt(
        outfmt,
        None,
        strategy,
        crate::algorithm::blastp::args::BlastpApp::Psiblast,
    )
}

/// Refuses the names of `psiblast`'s PSSM files that LOSAT Web does not write, as the run does
/// before its search.
pub use crate::algorithm::psiblast::pssm::refuse_pssm_files as refuse_psiblast_pssm_files;

/// The searches of a run of the output formats `numbers` (in the caller's order) with the options
/// of `command`, each the positions in `numbers` of its formats in the order in which it writes
/// them, `lead` (LOSAT Web's argv format) first in its search: the library's grouping
/// (`api::run::search_groups`, by hit list size and by the cut of the hit lists), used by
/// `web/adapter` to group its formats into searches.
pub fn search_groups(command: &Commands, numbers: &[i32], lead: Option<usize>) -> Vec<Vec<usize>> {
    crate::api::search_groups(command, numbers, lead)
}

/// The counts (the hit list size and the pairwise format's numbers) that the command line derives
/// for the output format `outfmt` from the options of `command`, from an imported search
/// strategy's `HitlistSize` where it has one, as each program counts the format
/// (`api::report_counts_of`), used by `web/adapter` for the formatting handler's warnings of a
/// format.
pub fn report_counts_of(
    command: &Commands,
    outfmt: i32,
) -> crate::blastinput::report_counts::ReportCounts {
    crate::api::report_counts_of(command, outfmt)
}

// psiblast's archive that shares a search that makes a PSSM with other formats, through the one
// owner of a format's run alone in a call (`api::alone`): whether it joins the search (`joined_archives_of`),
// how it ended (`joined_ends`) and its run alone (`rerun_archives`), which `web/adapter` runs for
// LOSAT Web's archive as `api::run` does for a joined archive; and the command of the run alone of
// a format that a search cannot serve (`alone_command`, for `ReportOutputs::search_formats_alone`,
// which LOSAT Web's searches run as `api::run`'s).
pub use crate::api::alone::{alone_command, joined_archives_of, joined_ends, rerun_archives};

/// The error of a format's run alone whose command LOSAT Web's adapter could not make again (its
/// argv parsed again for that run, `alone_command`): the text `text`, as the engine's own errors of
/// a text come (`anyhow::Error::msg`), for the run alone's result and the format's refusal, whose
/// error type `web/adapter` does not name.
pub fn alone_command_error(text: String) -> anyhow::Error {
    anyhow::Error::msg(text)
}

// The searches of records in memory, each program's `run_local` (a `-db` search is `run_database`),
// the pool that the searches of one argv share, and the routing of their outputs
// (`api/local_blast.rs`).
pub use crate::api::local_blast::{
    common_lines, run_local_blastn, run_local_blastp, run_local_blastx, run_local_tblastn,
    run_local_tblastx, with_run_pool, AlonePosts, FormatObserver, FormatOutput, FormatRefusal,
    FoundSubject, HspIndex, LaterPosts, OutputSink, PhiOccurrence, ReportOutputs, ReportedSubject,
};
pub use crate::report::blast_xml2::SideFileSink;
pub use crate::report::subject_scores::{SubjectScores, TableRow};
pub use crate::report::PairwiseHit;

// LOSAT's words of NCBI's messages (`wording.rs`, PD-LOSAT-CLI-NONSEARCH-DIFFERENCES exception 12):
// the adapter's tests compare the engine's messages with NCBI's texts through it (AGENTS.md
// rule 8).
pub use crate::wording::{
    losat_bytes, losat_output_bytes, losat_text, LOSAT_VERSION, REPORT_VERSION, VERSION_LINE_SUFFIX,
};

// The output formats of the application layer (`blastinput/app.rs`, NCBI's CFormattingArgs):
// `-outfmt` parsed and checked as the command line does. `EngineProgram` is the program of
// these checks (the adapter has its own `Program`, and `api::Program` is another type).
pub use crate::blastinput::app::output_format::{ARCHIVE_FORMAT, SAM as SAM_FORMAT};
pub use crate::blastinput::app::Program as EngineProgram;
pub use crate::blastinput::app::{
    early_format_choice, engine_error, formatting_handler_check, missing_subject_error,
    parse_formatting_string, report_format, EarlyFormat,
};

// The hit list sizes of the formats (`blastinput/report_counts.rs`), the scoring matrices that
// `describe` lists, and the `-query_loc`/`-subject_loc` ranges (`blastinput/seq_range.rs`).
pub use crate::blastinput::report_counts::report_counts;
pub use crate::blastinput::seq_range::{
    parse_optional_range, record_interval, RangeRole, RecordInterval,
};
pub use crate::config::ScoringMatrix;
// The `-outfmt` field names and outfmt 7's names of them (`report::tabular`), which `describe`
// lists as the columns of a format with fields (line WUX's WUX-3 W1).
pub use crate::report::tabular::field_names;

// The FASTA reader (the port of CBlastFastaInputSource, `blastinput/fasta_reader`) that reads
// the registered inputs; its records are `api::FastaRecord`. The inputs of a run whose reading
// needs its options (`-parse_deflines`: the ids of the deflines, read in one scope of ids for the
// query and the subjects) are read together, by the reading of the library API's `read_inputs`.
// A query is read as the command line's query batches read it (`read_query_records`): the records
// before the reader's error, and the error, which the run meets in its batch. What the run writes
// of the records (`RecordFiles`: the BLAST archive, the search strategy) sets what its reader keeps.
// The archive that a run does not ask for is read with the run's reader, which keeps the deflines
// for it.
pub use crate::api::input::{
    parse_deflines_of, read_query_records, set_id_scope, RecordFiles, SearchReading,
};
// The ids of the reading of both inputs under `-parse_deflines` (`InputRecords::id_scope`), which a
// run of them keeps as the command line keeps its readers' (`set_id_scope`, line RG-XT item X7-6).
pub use crate::seqid::id_scope::IdScope;

/// The ids of the reading of `records` under `-parse_deflines` (`SearchReading`), which LOSAT
/// Web keeps with the handles of both inputs and gives their run (`set_id_scope`).
pub fn input_id_scope(records: &crate::api::InputRecords) -> Option<std::sync::Arc<IdScope>> {
    records.id_scope.clone()
}

/// The text of the error that ends the reading of a subject (`SearchReading::subject`), as a run's
/// error has it (`InputError::text`).
pub fn subject_error_text(error: &crate::api::input::InputError) -> Vec<u8> {
    error.text()
}

/// The text of the error `error` that ends the reading of a query, as a run's error has it (as
/// `subject_error_text`): with its line end where the command
/// line writes it as it is, without one where it is LOSAT's own refusal.
pub fn query_error_text(error: &crate::api::QueryError) -> Vec<u8> {
    crate::api::error::chain_bytes(&error.app_error())
}
pub use crate::blastinput::fasta_reader::{
    read_all, BytesReader, FastaInputSource, InputBytes, ParseErrorCode, ReadError, ReaderConfig,
    RecordSource, ToTheEnd,
};
// The reader's own counts for LOSAT Web's index scan (`web/adapter/src/scan/ncbi.rs`), which reads
// the inputs as the reader does without holding their letters: the letters of a `>?` gap line and
// the letter of their run (`gap_letter`), the refusal of a record longer than LOSAT reads, and the
// `-parse_deflines` molecule and letter rules (`defline_named_molecule`, `DataLineAlphabet`).
pub use crate::blastinput::fasta_reader::believed::defline_named_molecule;
pub use crate::blastinput::fasta_reader::reader::DataLineAlphabet;
pub use crate::blastinput::fasta_reader::{
    gap_letter, gap_line_letters, record_too_long, MAX_RECORD_LETTERS,
};

/// Every option of `program` that LOSAT's descriptions list, in the order of the usage line of the
/// command line's `-help`, as the library API's `describe` gives each (NCBI's argument tables,
/// line RG DECISIONS K4i-3-1): the rows of the adapter's `describe`, which leaves out the options
/// that the adapter sets itself. `api::describe` lists the same rows but those that the library
/// API sets.
pub fn described_parameters(program: crate::api::Program) -> Vec<crate::api::Parameter> {
    crate::api::described_parameters(program).collect()
}

// A search strategy file given as bytes (`-import_search_strategy`, `file_begin` kind 3): the
// engine's import over them (the strategy's program's arguments, `program_of`), the file that the
// parsed arguments name (`api::strategy`; the same path as the command line's and the library's
// `Search::read_strategy`). The arguments carry the warnings of the import, which the run writes
// first (`ImportRun::post_warnings`); an import that fails gives the warnings and the error apart,
// the command line's error archive of the argv's `-outfmt` and NCBI's message of the error
// (`ImportFailed`). `import_before_inputs` and `import_after_database` give what that run writes
// before it searches, for an error that the adapter meets outside it, and `after_lines` puts them
// in front of that error. `import_query_range` gives the range of the strategy's queries that the
// run searches, which the host shows before it.
pub use crate::api::error::after_lines;
pub use crate::api::strategy::{
    after_database as import_after_database, apply as import_strategy,
    before_inputs as import_before_inputs, import_name as strategy_file_name, program_of,
    query_range as import_query_range, Failed as ImportFailed,
};

// The WindowMasker unit counts of `-window_masker_db` that the adapter holds in memory under their
// names (`file_begin`): NCBI's check of the format and the counts readers on the bytes, and the
// source through which BLASTN opens them (`BlastnArgs::window_masker_counts`).
pub use crate::utils::winmask::{
    discover_stat_type_in, CountsSource, MaskerParams, StatFile, StatType, UnitCounts, WinMaskError,
};

// The decoders of compressed inputs (`blastinput/compressed.rs`): the name rule (`.gz`, `.bz2`,
// `.zst`, in any case), the compression with its sentence for data that is not that format, and
// the push form of the decoder that the command line's reader runs, which inflates a file the
// application gives in pieces (`inflate_begin`/`inflate_chunk`/`inflate_end` of ABI v2).
pub use crate::blastinput::compressed::compression_of_name;
pub use crate::blastinput::compressed::Compression;
pub use crate::blastinput::compressed::PushInflater;
