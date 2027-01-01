//! Single owner of the input files a run reads and the check that `-logfile` does not point to
//! one of them (line WQA D23, Owner decision `Q-D23=A` / WQA DECISIONS 49, 2026-11-24).
//!
//! No NCBI counterpart: NCBI BLAST+ 2.17.0 opens `-logfile` in append mode before loading its
//! configuration or reading its inputs, so naming an input file (such as `-query q.fa -logfile
//! q.fa` in `tblastx`) appends diagnostics into the input and can enter an endless read loop (5
//! min -> 10 GiB on NCBI 2.17.0 in probe `s2-query`), or corrupt `.ncbirc` on its second read
//! (`s2-ncbirc-self`). LOSAT refuses any `-logfile` that would open or create a file read by the
//! run before writing or creating it, using the same rule on the command line, in the library API,
//! and in LOSAT Web. The files a run reads include those that the strategy of
//! `-import_search_strategy` names (its database, the repeat filter's database, the window
//! masker's counts of its taxid and its MegaBLAST index: `import::StrategyReads`, line RG-F item
//! F2f), which NCBI reads after it has opened the file of `-logfile`; a library call's words name
//! its inputs as the command line does, those that it holds in memory too (`Supplied`).

use std::cell::LazyCell;
use std::ffi::{OsStr, OsString};
use std::io::Read;
use std::path::{Path, PathBuf};

use crate::algorithm::blastn::blast_engine::{
    index_volume_names, old_style_names, volume_super_header,
};
use crate::blastdb_aliastool::{aggregate_names, alias_mode, AliasMode, AliasOptions, AliasPlan};
use crate::blastinput::ncbi_environment::{
    log_file_name, log_path, ncbi_cwd, preparse, special_log_target, ApplicationStart, PathRules,
    Preparsed,
};
use crate::makeprofiledb::ProfileList;
use crate::ncbi_app::args::{
    program_reading, scan_argv_kinds, string_to_int8, Args, Kind, Reading,
};
use crate::ncbi_app::files;
use crate::report::archive::read::import::{
    imports_strategies, kept_input, strategy_reads, KeptDatabase, MbIndexRequest, StrategyReads,
};
use crate::report::run_files::OpenFiles;
use crate::seqdb::find::{find, Found};
use crate::seqdb::{DbUse, EntryReach, SearchPath, SeqDb, SeqType, TaxonomyRead};
use crate::utils::os_bytes::{os_str_bytes, path_of_bytes};
use crate::utils::same_file::{folder_identity, LogTarget};
use crate::writedb::alias_file;

/// Data files that `rpsbproc` reads from its `-d` directory (default `data`).
const RPSBPROC_DATA_FILES: &[&str] = &[
    "cddid.tbl",
    "cdtrack.txt",
    "family_superfamily_links",
    "cddannot.dat",
    "cddannot_generic.dat",
    "bitscore_specific.txt",
];

/// The input files and database names that a run of `program` with `words` reads.
#[derive(Debug)]
pub(crate) struct RunInputs {
    /// Direct file paths read by the run (command-line input files, list files, WindowMasker
    /// counts, registry files, and `rpsbproc` data files).
    pub(crate) files: Vec<PathBuf>,
    /// BLAST database arguments read by the run with the program's sequence types and
    /// [`RunInputs::db_use`] (`-db`, `-dblist`, `-seqid_db`, or `-in`/`-input` with `blastdb`
    /// format), passed verbatim to `SeqDb::read_paths`.
    pub(crate) databases: Vec<OsString>,
    /// The databases whose sequence type and use come from where the run finds their names
    /// ([`NamedDatabase`]).
    pub(crate) named_databases: Vec<NamedDatabase>,
    /// The MegaBLAST index that a BLASTN run's loader looks for (`None`: the run reads no index).
    pub(crate) mb_index: Option<MbIndexNames>,
    /// Explicit `-dbtype` (`prot` or `nucl`) for tools whose database type is not fixed by program.
    pub(crate) dbtype: Option<SeqType>,
    /// What the run can open of the files of its databases ([`db_use`]).
    pub(crate) db_use: DbUse,
    /// The file of `blastdbcmd -entry_batch`, which the check reads only where `-logfile` names a
    /// file that its ids decide (`seqdb::PendingRead::EntryBatch`, `seqdb::PendingRead::GiMiss`).
    entry_batch: Option<OsString>,
    /// The ids of `blastdbcmd -entry`, whose bare numbers the check looks up as GIs only where
    /// `-logfile` names a file of a string index (`seqdb::PendingRead::GiMiss`).
    entry: Option<OsString>,
    /// The alias file that `blastdb_aliastool` writes and then opens (`None`: it makes none).
    new_alias: Option<NewAlias>,
    /// The profiles of makeprofiledb's `-in` list (`None`: the run opens none, or reads the list
    /// once, [`ListFile::ReadOnce`], so that the check does not know its names).
    profiles: Option<ProfileList>,
    /// Output database paths (`(db_base, seqtype)`) whose files `DeleteBlastDb` (`makeblastdb`,
    /// `makeprofiledb`) looks for or reads: the directory's group alias file, the alias file,
    /// the index file and what an existing alias file names. makeblastdb's is the absolute name
    /// that its build makes of `-out`, makeprofiledb's the name as given.
    output_dbs: Vec<(Vec<u8>, SeqType)>,
    /// The walk of a directory for the databases in it that the run makes ([`DirWalk`]).
    pub(crate) walk: Option<DirWalk>,
    /// The reading of the run's arguments that the check made (`None` where the check read none:
    /// the run ends before its reader), which the run then opens (`ncbi_app::read`).
    pub(crate) reading: Option<Reading>,
}

/// The walk of a directory that `blastdbcmd -list DIR` and `blastdbcheck -dir DIR` make for the
/// databases in it (`seqdb::find::find`): the run reads the alias files
/// of `-remove_redundant_dbs` and each database that the walk finds, as [`DbUse::walked`] says,
/// the files that its `-logfile` creates before the walk among them.
#[derive(Debug, PartialEq, Eq)]
pub(crate) struct DirWalk {
    dir: Vec<u8>,
    /// The run's `-dbtype` (`guess`: both types).
    dbtype: String,
    recursive: bool,
    remove_redundant: bool,
    /// The file other than those of `-logfile` that the run creates before its walk: blastdbcmd's
    /// `-out`. The check's walk finds it for the run's walk (`Found::run_walk`), and leaves it out
    /// of its own decision (`Found::walk`).
    run_made: Option<PathBuf>,
}

/// A database that the run reads with a sequence type and a use of its own: BLASTN's
/// `-filtering_db` (nucleotide, the reads of its sequences alone, `DbUse::REPEATS`: its repeat
/// search looks up no Seq-id nor name of its hits, and the options filter `-db` alone),
/// `deltablast`'s `-rpsdb` (protein, RPS + CDD delta), the databases of an imported search
/// strategy (`import::StrategyReads`, the strategy's program's molecule) and those of
/// `blast_formatter`'s archive (each request's).
#[derive(Debug, PartialEq, Eq)]
pub(crate) struct NamedDatabase {
    pub(crate) name: OsString,
    /// The sequence types tried, in order (one: the molecule is known).
    pub(crate) seqtypes: &'static [SeqType],
    pub(crate) db_use: DbUse,
}

/// What a library call's words say of its inputs beyond the command line's: the words
/// (`api::Search::words`) name every input as the command line does (`-query`, `-subject`, `-db`,
/// `-in_pssm`, `-in_msa`, `-phi_pattern`, `-import_search_strategy`), and the call holds some of
/// them in memory, not in the files that the words name. The command line gives none
/// (`Supplied::default`).
#[derive(Clone, Copy, Debug, Default)]
pub(crate) struct Supplied<'a> {
    /// The options whose values name what the call holds in memory (`api::search::IN_MEMORY`), not
    /// a file that the run reads; empty for the command line.
    pub(crate) in_memory: &'static [&'static str],
    /// What the strategy of `Inputs::strategy` makes the run read (its import's
    /// `ImportRun::reads`), whose bytes the call holds in place of the file of
    /// `-import_search_strategy`.
    pub(crate) strategy: Option<&'a StrategyReads>,
    /// The `-outfmt` values of the call's reports, which its words do not hold; empty for the
    /// command line, and for a call that writes no report.
    pub(crate) formats: &'a [&'a str],
}

impl RunInputs {
    /// What the run's reading of its databases reads of NCBI's taxonomy name database, the most of
    /// each one's (`DbUse::database_taxonomy`): `databases` with the run's use, each named
    /// database with its own (`-filtering_db` and `deltablast`'s domain database read none, but the
    /// domain database of `-show_domain_hits` what the run's reads, `DbUse::opened_by`),
    /// and the databases that the run's walk of a directory finds with the walk's use
    /// (`DbUse::walked`: `blastdbcheck -dir` checks each as its `-db`); each one where its reading
    /// reaches a sequence, as `reached` says (line WQA D35, WQA DECISIONS 198): of `databases`,
    /// then `named_databases`, then the walk, whether the volumes found can yield a sequence
    /// (`seqdb::EntryReach::can_reach`) and whether the walk finds a database
    /// (`DirWalk::reads_any`); every one where the caller has read none of them (`None`), as
    /// before the databases are resolved: the answers differ from it only for `blastdbcmd`'s and
    /// `blastdbcheck`'s, whose runs read no `-outfmt` of a search ([`ReportLookups::noted`]).
    fn taxonomy_database(&self, reached: Option<&[bool]>) -> TaxonomyRead {
        self.databases
            .iter()
            .map(|_| self.db_use)
            .chain(self.named_databases.iter().map(|db| db.db_use))
            .chain(self.walk.iter().map(|_| self.db_use.walked()))
            .enumerate()
            .filter(|&(index, _)| reached.is_none_or(|reached| reached[index]))
            .map(|(_, db_use)| db_use.database_taxonomy())
            .fold(TaxonomyRead::None, TaxonomyRead::max)
    }

    fn new(db_use: DbUse) -> Self {
        Self {
            files: Vec::new(),
            databases: Vec::new(),
            named_databases: Vec::new(),
            mb_index: None,
            dbtype: None,
            db_use,
            entry_batch: None,
            entry: None,
            new_alias: None,
            profiles: None,
            output_dbs: Vec::new(),
            walk: None,
            reading: None,
        }
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:3624-3627
// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:2492-2504
// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:3814-3822
// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:2871-2887
// NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:209-210
/// Whether the search `program` with the arguments `args` stops at an error of its options before
/// it reads any database, list or query file that they name (line WQA D35, row D35-ARGSTOP): its
/// `-outfmt` is one that the early read of every search refuses
/// (`blastinput::app::early_format_choice`, before every option handler); with
/// `-import_search_strategy`, one that the formatting handler refuses, which
/// `SetOptionsForSavedStrategy` runs after the query and `-out` and before the database arguments
/// (`parse_formatting_string` and NCBI's checks of the running program,
/// `formatting_handler_check`, as `import::handlers_before_database` runs them: blastn, blastp,
/// blastx, tblastn, tblastx; review r1 M-2 of PR #2317); or its handler of the database arguments
/// reads `-no_taxid_expansion` where a given argument excludes it
/// (`DbFilterArgs::excluded_flag_read` with `-db`: `blastn -window_masker_taxid` with a taxid
/// list), before it reads the list. Each is the predicate that the run raises its error from. Such
/// a run reads its registry files, and with an import the strategy file and the queries that the
/// import opens before the database arguments ([`collect_stopped_inputs`]). A run's read set is
/// what it reads before its first stop: a `-logfile` that names any other file of its command line
/// is the run's log, which NCBI makes, or opens to append where the file is there. The error goes
/// into it where the program's run messages go there (`ncbi_environment::run_messages_follow_log`:
/// TBLASTX, RPSBLAST, RPSTBLASTN); the other searches write it on the standard error and leave the
/// log as it was.
fn options_stop(program: &str, args: &Args) -> bool {
    use crate::blastinput::app::{
        early_format_choice, formatting_handler_check, parse_formatting_string, Program,
    };
    use crate::blastinput::db_filter::DbFilterArgs;
    use crate::ncbi_app::args::NotConverted;
    type FilterOf = fn(&Args) -> Result<DbFilterArgs, NotConverted>;
    // The reader of the program's database filter options, which the check runs only where the
    // answer needs it (`-db` given and no format error); and the running program of an import
    // whose formatting handler comes before the database arguments: deltablast, psiblast,
    // rpsblast and rpstblastn refuse `-import_search_strategy` at LOSAT's reader (NCBI's
    // deltablast would run `SetOptions`' handlers, the database arguments first,
    // deltablast_app.cpp:209-210).
    let (filter_of, import_app): (Option<FilterOf>, Option<Program>) = match program {
        "blastn" => (Some(DbFilterArgs::from_args), Some(Program::Blastn)),
        "tblastn" => (Some(DbFilterArgs::from_args), Some(Program::Tblastn)),
        "tblastx" => (Some(DbFilterArgs::from_args), Some(Program::Tblastx)),
        "deltablast" => (Some(DbFilterArgs::from_args), None),
        "blastp" => (
            Some(DbFilterArgs::from_args_with_ipg),
            Some(Program::Blastp),
        ),
        "blastx" => (
            Some(DbFilterArgs::from_args_with_ipg),
            Some(Program::Blastx),
        ),
        "psiblast" => (Some(DbFilterArgs::from_args_with_ipg), None),
        "rpsblast" | "rpstblastn" => (None, None),
        _ => return false,
    };
    let outfmt = args
        .os_value("outfmt")
        .map_or(&[][..], OsStr::as_encoded_bytes);
    let format_stops = if args.given("import_search_strategy") {
        import_app.is_some_and(|app| {
            parse_formatting_string(outfmt)
                .and_then(|choice| formatting_handler_check(&choice, app))
                .is_err()
        })
    } else {
        early_format_choice(outfmt, args.given("export_search_strategy")).is_err()
    };
    format_stops
        || (args.given("db")
            && filter_of
                .is_some_and(|read| read(args).is_ok_and(|filter| filter.excluded_flag_read())))
}

// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:3810-3820
/// The files that a run stopping at its options ([`options_stop`]) has read besides its registry
/// files: with an import, the strategy file and the queries that the import opens before the
/// database arguments (`import::before_database`: the strategy's, else `-query`), as the run's
/// other reads record them (`import::kept_input`); without one, none.
fn collect_stopped_inputs(args: &Args, supplied: Supplied<'_>, inputs: &mut RunInputs) {
    if !args.given("import_search_strategy") {
        return;
    }
    for name in ["import_search_strategy", "query"] {
        if args.given(name) && !supplied.in_memory.contains(&name) {
            if let Some(value) = args.os_value(name) {
                push_non_stdin_file(&mut inputs.files, value);
            }
        }
    }
}

/// What the run of `program` with `words` can open of the files of its databases and of the
/// taxonomy files beside them: what the program opens ([`DbUse::of_program`]: a search, a tool
/// that reads the sequences in OID order, makeblastdb's copy, any other tool) and what its options
/// and flags ask for ([`DbUse::note_option`]), with its `-outfmt`, whose lookups in the taxonomy
/// name database the caller notes where they decide ([`ReportLookups::noted`]). The one reader of
/// the options, for the command line and for LOSAT Web.
pub(crate) fn db_use<'w, S: AsRef<OsStr>>(
    program: &'w str,
    words: &'w [S],
) -> (DbUse, ReportLookups<'w>) {
    let mut db_use = DbUse::of_program(program);
    let mut lookups = ReportLookups {
        program,
        outfmt: None,
    };
    let unread = unread_options(program, words);
    scan_argv_kinds(program, words, |name, kind, value| {
        if (value.is_some() || kind == Kind::Flag) && !unread.contains(&name) {
            db_use.note_option(name, value);
        }
        if let ("outfmt", Some(value)) = (name, value) {
            lookups.outfmt = Some(value);
        }
    });
    (db_use, lookups)
}

/// The `-outfmt` of a run of `program` ([`db_use`]), whose report may look its subjects' taxids
/// up in NCBI's taxonomy name database ([`note_outfmt`]). That decides what the run reads of the
/// database only where none of the run's databases reads its names already
/// (`DbUse::taxonomy_names`), so the format is read there alone ([`ReportLookups::noted`]; line
/// WQA D35: reading it for every run was most of the check's cost over dev's).
#[must_use = "a report may look taxonomy names up: give the run's use to `noted`"]
#[derive(Clone, Copy, Debug)]
pub(crate) struct ReportLookups<'w> {
    program: &'w str,
    outfmt: Option<&'w OsStr>,
}

impl ReportLookups<'_> {
    /// `db_use` with what the run's report reads of the taxonomy name database ([`note_outfmt`])
    /// where `database`, what the run's databases' reading reads of it (the greatest
    /// `DbUse::database_taxonomy` of their uses, as the caller gives it to
    /// `DbUse::taxonomy_names`), is less than the names, which no report adds to.
    pub(crate) fn noted(self, mut db_use: DbUse, database: TaxonomyRead) -> DbUse {
        if let (true, Some(value)) = (database < TaxonomyRead::Names, self.outfmt) {
            note_outfmt(&mut db_use, self.program, value);
        }
        db_use
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:582-606
/// Takes in what the `-outfmt` `value` of `program` reads of NCBI's taxonomy name database (line
/// WQA D35, WQA DECISIONS 190, the native open trace): a report that looks every taxid of its
/// subjects up, `-subject`'s too (a search's, `common::database::outfmts_need_subject_taxdb`;
/// blast_formatter's of a `-subject` object, `blast_formatter::outfmt_looks_up_every_taxid`): the
/// organism report reads the names ([`TaxonomyRead::Names`]); the plural names check that the
/// index is on the search path (`x_CheckTaxDB`) and look no name up for subjects without a taxid
/// ([`TaxonomyRead::Index`]). Whether a report of blast_formatter looks a database's subjects up is
/// `DbUse::note_option`'s, with what it reads of them.
fn note_outfmt(db_use: &mut DbUse, program: &str, value: &OsStr) {
    use crate::report::archive::options::RequestKind;
    let value = value.as_encoded_bytes();
    let every_taxid = if program == "blast_formatter" {
        crate::blast_formatter::outfmt_looks_up_every_taxid(value)
    } else {
        let kind = match program {
            "blastn" => RequestKind::Blastn,
            "blastp" => RequestKind::Blastp,
            "blastx" => RequestKind::Blastx,
            "tblastn" => RequestKind::Tblastn,
            "tblastx" => RequestKind::Tblastx,
            "psiblast" => RequestKind::Psiblast,
            "rpsblast" => RequestKind::Rpsblast,
            "rpstblastn" => RequestKind::Rpstblastn,
            "deltablast" => RequestKind::Deltablast,
            _ => return,
        };
        crate::algorithm::common::database::outfmts_need_subject_taxdb([value], kind)
    };
    if every_taxid {
        let organism = crate::blastinput::app::parse_formatting_string(value)
            .is_ok_and(|choice| choice.number == crate::blastinput::app::output_format::TAX_FORMAT);
        db_use.note_report_taxonomy(if organism {
            TaxonomyRead::Names
        } else {
            TaxonomyRead::Index
        });
    }
}

// NCBI reference (598d8ae6): c++/src/app/blastdb/blastdb_aliastool.cpp:461-464
// The alias file of `-dblist` or `-dblist_file` names `-gilist` alone; `-seqidlist` and
// `-taxidlist` restrict the database of `-db`, the last mode, which `-dblist`, `-dblist_file` and
// `-num_volumes` exclude: without `-db` no mode reads them.
/// The options of the run of `program` with `words` whose files it does not read, and which do
/// not change what it reads of its databases: blastdb_aliastool's `-seqidlist` and `-taxidlist`
/// without `-db`.
fn unread_options<S: AsRef<OsStr>>(program: &str, words: &[S]) -> &'static [&'static str] {
    if program != "blastdb_aliastool" {
        return &[];
    }
    let mut db_given = false;
    scan_argv_kinds(program, words, |name, _, value| {
        db_given |= name == "db" && value.is_some();
    });
    match db_given {
        true => &[],
        false => &["seqidlist", "taxidlist"],
    }
}

/// The names of the MegaBLAST index that NCBI's handler asks the loader for
/// (`BlastnArgs::megablast_index_name`, cited at `blast_engine::mb_index::megablast_index`).
#[derive(Debug)]
pub(crate) enum MbIndexNames {
    /// The `-index_name` values: the old-style index volumes of each (the loader looks for no
    /// new-style index then).
    OldStyle(Vec<OsString>),
    /// The `-db` (or strategy `MbIndexName`) values: the new-style index of each database volume
    /// (its super header, and the index volumes it names), then the old-style index volumes of the
    /// value, which the loader looks for when the new style fails.
    NewStyle(Vec<OsString>),
}

/// Checks whether `-logfile` `log_name` on `Disk` would open or create an input file read by the
/// run of `program` with `words`, `start`, what a library call holds in memory of its words'
/// inputs (`supplied`) and the run's files `files` (whose answer to the opening of an `fPreOpen` key
/// decides whether the reader accepts the command line: `collect_run_inputs`), returning
/// `Err(reason)` (without `is not supported` suffix, matching `RunFiles::log_target`) if refused.
/// Where it is not refused, the reading of the arguments that the check made (`RunInputs::reading`,
/// with the walk of the run's directory that it made: `Reading::with_walk`), which the run then
/// opens in place of a reading of its own (`ncbi_app::read`); `None` where the check read none.
///
/// Fast path: when `log_name` is `None` or a special target (`-`, `""`, `/dev/null`) and the
/// program opens no file of `-logfile` itself ([`log_as_written`], which scans `words` for the
/// three programs that can), returns `Ok(None)` without reading the arguments or touching the
/// filesystem.
pub(crate) fn check_disk_logfile_with<S: AsRef<OsStr>>(
    program: &str,
    words: &[S],
    supplied: Supplied<'_>,
    start: &ApplicationStart,
    files: &OpenFiles,
    log_name: Option<&OsStr>,
) -> Result<Option<Reading>, String> {
    let name = disk_log_name(log_name);
    let written = log_as_written(program, words);
    let written = written.as_deref();
    let Some(shown) = written.or(name) else {
        return Ok(None);
    };
    // Each file is read once for all the inputs that it is compared with (`LogTarget`).
    let candidates: Vec<LogTarget> = disk_log_candidates(name, written)
        .into_iter()
        .map(LogTarget::new)
        .collect();
    if candidates.is_empty() {
        return Ok(None);
    }
    let mut inputs = collect_run_inputs(program, words, supplied, start, files);
    let mut walked = None;
    if matches_any_input(program, &candidates, &inputs, start, &mut walked) {
        return Err(format!(
            "a -logfile file '{}' that is also an input file read by this run (appending \
             diagnostics to an input file corrupts it and can cause an endless read loop)",
            shown.display()
        ));
    }
    Ok(inputs
        .reading
        .take()
        .map(|reading| reading.with_walk(walked)))
}

/// The name of `-logfile` `log_name` whose file [`check_disk_logfile_with`] checks: `None` where
/// it is absent or a special target (`-`, `""`, `/dev/null`: `special_log_target`).
pub(crate) fn disk_log_name(log_name: Option<&OsStr>) -> Option<&OsStr> {
    log_name.filter(|_| special_log_target(log_name).is_none())
}

// NCBI reference (598d8ae6): c++/src/app/blastdb/makeblastdb.cpp:1199-1201
// NCBI reference (598d8ae6): c++/src/app/blastdb/makeprofiledb.cpp:490-491
// NCBI reference (598d8ae6): c++/src/app/blastdb/blastdbcheck.cpp:1388
// NCBI reference (598d8ae6): c++/src/corelib/ncbiargs.cpp:2229-2235
/// The name, as written, of the file that the run of `program` with `words` opens itself for
/// `-logfile`: the value that its argument reader gives the key (`OpenFiles::log_output`,
/// `Args::output_file`, `Args::output_device`). The application's scan
/// (`ncbi_environment::log_file`) can find another name or none (`-title -logfile -logfile X`,
/// `-logfile-file X`). `None` for the programs that open no log themselves, which the argument
/// tables cannot tell (every program has the key), and for a special name ([`disk_log_name`]).
fn log_as_written<S: AsRef<OsStr>>(program: &str, words: &[S]) -> Option<OsString> {
    if !matches!(program, "makeblastdb" | "makeprofiledb" | "blastdbcheck") {
        return None;
    }
    let words: Vec<&OsStr> = words.iter().map(AsRef::as_ref).collect();
    let Preparsed::Words { words: read, .. } = preparse(&words) else {
        return None;
    };
    let mut written = None;
    scan_argv_kinds(program, &read, |name, _, value| {
        if name == "logfile" {
            written = value;
        }
    });
    disk_log_name(written).map(OsStr::to_os_string)
}

/// The filesystem paths that a run's openings of `-logfile` on `Disk` would open or create for
/// writing:
/// - of `name`, the application's ([`disk_log_name`]): NCBI's `log_file_name` path (when its
///   checked directory exists and the path is not a directory, matching
///   `ncbi_environment::open_log_file`);
/// - of `written`, the program's own ([`log_as_written`]): the raw path.
fn disk_log_candidates(name: Option<&OsStr>, written: Option<&OsStr>) -> Vec<PathBuf> {
    let mut candidates = Vec::new();
    let cwd = ncbi_cwd();
    if let Some(file) = name.and_then(|name| {
        log_file_name(
            PathRules::HOST,
            name.as_encoded_bytes(),
            cwd.as_deref().map(OsStr::as_encoded_bytes),
        )
    }) {
        let dir_ok = file
            .directory
            .as_ref()
            .is_none_or(|dir| !dir.is_empty() && log_path(dir).is_dir());
        if dir_ok {
            let path = log_path(&file.path).to_path_buf();
            if !path.is_dir() {
                candidates.push(path);
            }
        }
    }
    if let Some(raw) = written.map(PathBuf::from) {
        let parent_ok = raw
            .parent()
            .is_none_or(|dir| dir.as_os_str().is_empty() || dir.is_dir());
        // An ordinary name is the application's file by a relative path: one file, compared once.
        // Not where the working directory's path does not lead to it (a folder above it that the
        // user may not search): the application's name opens nothing there, this one the file.
        let leads_here = |cwd: &&OsStr| {
            let folder = folder_identity(Path::new(cwd));
            folder.is_some() && folder == folder_identity(Path::new("."))
        };
        let full = cwd
            .as_deref()
            .filter(leads_here)
            .map_or_else(|| raw.clone(), |cwd| Path::new(cwd).join(&raw));
        if parent_ok && !raw.is_dir() && !candidates.contains(&full) {
            candidates.push(raw);
        }
    }
    candidates
}

// NCBI reference (598d8ae6): c++/src/corelib/ncbiapp.cpp:844-879 (`AppMain` opens `-logfile`)
// NCBI reference (598d8ae6): c++/src/corelib/ncbiapp.cpp:413-421 (`x_TryInit`'s `LoadConfig`,
// before `Init` reads the arguments)
/// Collects all direct input file paths and BLAST database names that `program` with `words`,
/// `supplied` and `start` reads. A configuration load that ends the run (a `-conffile` that is
/// not a file, a registry file that throws: `ApplicationStart::config_load_ends_run`) ends it
/// before the arguments are read, so only the registry inputs recorded by `start` apply (NCBI
/// 2.17.0: `blastp -query q.fa -conffile missing.ini
/// -logfile q.fa` appends NCBI's `Critical` line to q.fa, exit status 255). Version requests
/// (`-version`, `-version-full`, `-version-full-xml`, `-version-full-json`) exit before reading
/// command-line inputs, and so does a command line that the program's argument reader does not
/// accept (an argument error, such as an `fPreOpen` key whose file the run's files `files` do not
/// open, `-h`, `-help`: `ncbi_app::args::Reading::checked`) and `-dryrun`
/// of a program whose `DryRun` reads nothing (`ncbi_environment::dry_run_reads_inputs`), so only
/// the registry inputs recorded by `start` apply there too. A search that stops at an error of its
/// options before it reads what they name ([`options_stop`]) adds what it read before the stop
/// alone ([`collect_stopped_inputs`]).
pub(crate) fn collect_run_inputs<S: AsRef<OsStr>>(
    program: &str,
    words: &[S],
    supplied: Supplied<'_>,
    start: &ApplicationStart,
    files: &OpenFiles,
) -> RunInputs {
    let mut inputs = RunInputs::new(DbUse::of_program(program));
    for path in start.registry_inputs() {
        push_file(&mut inputs.files, path.clone());
    }
    if start.config_load_ends_run() {
        return inputs;
    }
    let word_refs: Vec<&OsStr> = words.iter().map(AsRef::as_ref).collect();
    let Preparsed::Words {
        words: read,
        dryrun,
        ..
    } = preparse(&word_refs)
    else {
        return inputs;
    };
    if dryrun && !crate::blastinput::ncbi_environment::dry_run_reads_inputs(program) {
        return inputs;
    }
    let Some(reading) = program_reading(program, &read, files) else {
        return inputs;
    };
    let checked = reading.checked(files);
    if let Some(args) = checked.filter(|args| options_stop(program, args)) {
        collect_stopped_inputs(args, supplied, &mut inputs);
    } else if let Some(args) = checked {
        // The run's use reads the options that the run reads (line WQA D35: a run that ends before
        // its reader looks for no taxonomy file).
        let (run_use, lookups) = db_use(program, words);
        inputs.db_use = run_use.of_call_formats(supplied.formats);
        match program {
            "windowmasker" => collect_windowmasker_inputs(words, &mut inputs),
            "makeblastdb" => collect_makeblastdb_inputs(words, &mut inputs),
            "rpsbproc" => collect_rpsbproc_inputs(words, &mut inputs),
            "makembindex" => collect_makembindex_inputs(words, &mut inputs),
            "dustmasker" | "segmasker" => collect_masker_inputs(program, words, &mut inputs),
            _ => collect_general_inputs(program, words, args, supplied, start, &mut inputs),
        }
        if program == "blastdb_aliastool" {
            inputs.new_alias = NewAlias::of(words, inputs.dbtype);
        }
        // `-dryrun` ends makeprofiledb after its `Init`, which reads the list and none of its
        // profiles.
        if program == "makeprofiledb" && !dryrun {
            let list = list_file_bytes(args.bytes("in").as_deref());
            inputs.profiles = list.ok().and_then(|list| ProfileList::of(args, &list));
        }
        if program == "blastdbcmd" {
            inputs.entry_batch = args.os_value("entry_batch").map(OsStr::to_os_string);
            inputs.entry = args.os_value("entry").map(OsStr::to_os_string);
        }
        let database = inputs.taxonomy_database(None);
        inputs.db_use = lookups.noted(inputs.db_use, database);
        for format in supplied.formats {
            let report = ReportLookups {
                program,
                outfmt: Some(OsStr::new(format)),
            };
            inputs.db_use = report.noted(inputs.db_use, database);
        }
    }
    inputs.reading = Some(reading);
    inputs
}

/// Collects input files for `windowmasker` (single owner shared by CLI D23 and LOSAT Web D19/D19b):
/// returns `(for_logfile, for_out, databases, databases_for_out)` where `for_out` is the subset
/// opened and read after opening `-out` (`-in` of `-mk_counts`, including entries read from
/// `-fa_list true`, and `-ustat` of masking) and `databases_for_out` is true when `-mk_counts`
/// without `-convert` reads its `-infmt blastdb` entries after opening `-out`.
pub(crate) fn windowmasker_read_parts<S: AsRef<OsStr>>(
    words: &[S],
) -> (Vec<PathBuf>, Vec<PathBuf>, Vec<OsString>, bool) {
    let mut mk_counts = false;
    let mut convert = false;
    let mut fa_list = false;
    let mut infmt_blastdb = false;
    let mut input: Option<OsString> = None;
    let mut ustat: Option<OsString> = None;
    let mut ids: Option<OsString> = None;
    let mut exclude_ids: Option<OsString> = None;
    scan_argv_kinds("windowmasker", words, |name, _, value| {
        match (name, value) {
            ("mk_counts", None) => mk_counts = true,
            ("convert", None) => convert = true,
            ("fa_list", Some(v)) => fa_list = parse_ncbi_bool(v),
            ("infmt", Some(v)) => infmt_blastdb = v == "blastdb",
            ("in", Some(v)) => input = Some(v.to_os_string()),
            ("ustat", Some(v)) => ustat = Some(v.to_os_string()),
            ("ids", Some(v)) => ids = Some(v.to_os_string()),
            ("exclude_ids", Some(v)) => exclude_ids = Some(v.to_os_string()),
            _ => {}
        }
    });
    let mut for_log = Vec::new();
    let mut for_out = Vec::new();
    let mut databases = Vec::new();
    let databases_for_out = mk_counts && !convert;
    if let Some(ref raw_in) = input {
        if mk_counts && !convert {
            if fa_list {
                push_non_stdin_file(&mut for_log, raw_in);
            }
            for entry in crate::windowmasker::counts::file_list(raw_in, fa_list) {
                let entry_os = crate::utils::os_bytes::os_string_from_bytes(entry);
                if infmt_blastdb {
                    push_db_list(&mut databases, &entry_os);
                } else {
                    push_non_stdin_file(&mut for_log, &entry_os);
                    push_non_stdin_file(&mut for_out, &entry_os);
                }
            }
        } else if infmt_blastdb && !convert {
            push_db_list(&mut databases, raw_in);
        } else {
            push_non_stdin_file(&mut for_log, raw_in);
        }
    }
    if !mk_counts && !convert {
        if let Some(ref u) = ustat {
            push_non_empty_file(&mut for_log, u);
            push_non_empty_file(&mut for_out, u);
        }
    }
    if !convert {
        for list in [ids.as_ref(), exclude_ids.as_ref()].into_iter().flatten() {
            push_non_empty_file(&mut for_log, list);
        }
    }
    (for_log, for_out, databases, databases_for_out)
}

fn collect_windowmasker_inputs<S: AsRef<OsStr>>(words: &[S], inputs: &mut RunInputs) {
    let (for_log, _for_out, databases, _databases_for_out) = windowmasker_read_parts(words);
    for path in for_log {
        push_file(&mut inputs.files, path);
    }
    for db in databases {
        if !inputs.databases.contains(&db) {
            inputs.databases.push(db);
        }
    }
}

/// Collects input files for `makeblastdb`: `-in` (quoted-space split or BLAST DB when
/// `-input_type blastdb`), `-taxid_map`, comma-separated `-mask_data`, and the output database
/// path whose alias files `delete_blast_db` and the post-build metadata open check.
fn collect_makeblastdb_inputs<S: AsRef<OsStr>>(words: &[S], inputs: &mut RunInputs) {
    let mut input_type_blastdb = false;
    let mut raw_in: Vec<OsString> = Vec::new();
    let mut out_val: Option<OsString> = None;
    scan_argv_kinds("makeblastdb", words, |name, _, value| {
        let Some(value) = value else {
            return;
        };
        match name {
            "input_type" => input_type_blastdb = value == "blastdb",
            "dbtype" => inputs.set_dbtype(value),
            "in" => raw_in.push(value.to_os_string()),
            "out" => out_val = Some(value.to_os_string()),
            "taxid_map" => push_non_stdin_file(&mut inputs.files, value),
            "mask_data" => {
                for part in split_os_byte(value, b',') {
                    let trimmed = trim_ascii_spaces(&part);
                    push_non_empty_file(&mut inputs.files, &trimmed);
                }
            }
            _ => {}
        }
    });
    let last_in = raw_in.last().cloned();
    for val in raw_in {
        if input_type_blastdb {
            inputs.add_db(&val);
        } else {
            for part in split_quoted_os(&val) {
                inputs.add_non_stdin(&part);
            }
        }
    }
    // NCBI reference (598d8ae6): c++/src/app/blastdb/makeblastdb.cpp:1146-1201
    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_writer/build_db.cpp:1102-1114,1133
    // NCBI reference (598d8ae6): c++/src/app/blastdb/makeblastdb.cpp:1296-1300
    // `makeblastdb` removes any existing database at `-out` (defaulting to `-in`) before writing,
    // and resolves the newly built database afterward for metadata, both under the absolute name
    // that `CBuildDatabase` makes of it (`m_OutputDbName`; LOSAT's build too,
    // `writedb::build_db::create_absolute_path`). Every directory of the search path joined with
    // an absolute name gives that name, so a relative `-out` is looked for in the current
    // directory only: a database of the same name under `BLASTDB` or the registry's directory is
    // not read (makeblastdb 2.17.0, probe of 2026-12-08, line WQA-LOG: `-out nr -logfile
    // $BLASTDB/nr.pin` appends the log to that file and ends with exit status 0). A name that
    // `CreateAbsolutePath` refuses (Windows: `C:db`) ends the build before its first file.
    if let Some(seqtype) = inputs.dbtype {
        let target = out_val.as_deref().or(last_in.as_deref()).map(os_str_bytes);
        if let Some(dbname) = target {
            let same_as_blastdb_in = input_type_blastdb
                && last_in
                    .as_deref()
                    .is_some_and(|in_val| os_str_bytes(in_val).as_ref() == dbname.as_ref());
            if !dbname.is_empty()
                && dbname.as_ref() != b"-"
                && !dbname.contains(&b' ')
                && !same_as_blastdb_in
            {
                if let Ok(name) = crate::writedb::build_db::create_absolute_path(&dbname) {
                    inputs.output_dbs.push((name, seqtype));
                }
            }
        }
    }
}

/// Collects input files for `rpsbproc`: `-i` (input archive/XML) and the CDD data files in `-d`
/// (default `data`).
fn collect_rpsbproc_inputs<S: AsRef<OsStr>>(words: &[S], inputs: &mut RunInputs) {
    let mut data_dir: Option<OsString> = None;
    scan_argv_kinds("rpsbproc", words, |name, _, value| {
        let Some(value) = value else {
            return;
        };
        match name {
            "i" => push_non_stdin_file(&mut inputs.files, value),
            "d" => data_dir = Some(value.to_os_string()),
            _ => {}
        }
    });
    let base = data_dir
        .filter(|d| !d.is_empty())
        .map(PathBuf::from)
        .unwrap_or_else(|| PathBuf::from("data"));
    for file in RPSBPROC_DATA_FILES {
        push_file(&mut inputs.files, base.join(file));
    }
}

/// Collects input files for `makembindex`: `-input` (file when `-iformat fasta` or
/// `-old_style_index`, else BLAST DB).
fn collect_makembindex_inputs<S: AsRef<OsStr>>(words: &[S], inputs: &mut RunInputs) {
    let mut iformat: Option<OsString> = None;
    let mut old_style = false;
    let mut raw_input: Vec<OsString> = Vec::new();
    scan_argv_kinds("makembindex", words, |name, _, value| match (name, value) {
        ("iformat", Some(v)) => iformat = Some(v.to_os_string()),
        ("old_style_index", Some(v)) => old_style = parse_ncbi_bool(v),
        ("old_style_index", None) => old_style = true,
        ("input", Some(v)) => raw_input.push(v.to_os_string()),
        _ => {}
    });
    let is_blastdb = match iformat.as_deref() {
        Some(v) => v == "blastdb",
        None => !old_style,
    };
    for val in raw_input {
        if is_blastdb {
            inputs.add_db(&val);
        } else {
            inputs.add_non_stdin(&val);
        }
    }
}

/// Collects input files for `dustmasker` and `segmasker`: `-in` (file or BLAST DB when
/// `-infmt blastdb`).
fn collect_masker_inputs<S: AsRef<OsStr>>(program: &str, words: &[S], inputs: &mut RunInputs) {
    let (for_log, _for_out, databases, _databases_for_out) = masker_read_parts(program, words);
    for path in for_log {
        push_file(&mut inputs.files, path);
    }
    for db in databases {
        if !inputs.databases.contains(&db) {
            inputs.databases.push(db);
        }
    }
}

// NCBI reference (598d8ae6): c++/src/app/dustmasker/dust_mask_app.cpp:276-317 (the output stream,
// then `x_GetReader`)
// NCBI reference (598d8ae6): c++/src/app/segmasker/segmasker.cpp:206-250 (`x_GetReader`, then the
// output stream)
/// Collects the input files of `dustmasker` and `segmasker` (one owner for the command line's
/// `-logfile` check, D23, and LOSAT Web's tool runs, line NP WW4c, 2026-11-28): `(for_logfile,
/// for_out, databases, databases_for_out)`. `-in` is a FASTA file (not the standard input `-`) or,
/// with `-infmt blastdb`, a database. dustmasker opens `-out` before it opens `-in`, so its input
/// is also read after `-out` opens (`for_out`, `databases_for_out`: a missing `-in` named as `-out`
/// is the file that the run made); segmasker opens `-in` first, where a missing input ends the run
/// before `-out` opens.
pub(crate) fn masker_read_parts<S: AsRef<OsStr>>(
    program: &str,
    words: &[S],
) -> (Vec<PathBuf>, Vec<PathBuf>, Vec<OsString>, bool) {
    let mut infmt_blastdb = false;
    let mut masker_inputs = Vec::new();
    scan_argv_kinds(program, words, |name, _, value| {
        let Some(value) = value else {
            return;
        };
        match name {
            "infmt" => infmt_blastdb = value == "blastdb",
            "in" => masker_inputs.push(value.to_os_string()),
            _ => {}
        }
    });
    let out_first = program == "dustmasker";
    let (mut for_log, mut for_out, mut databases) = (Vec::new(), Vec::new(), Vec::new());
    for val in masker_inputs {
        if infmt_blastdb {
            push_db_list(&mut databases, &val);
        } else {
            push_non_stdin_file(&mut for_log, &val);
            if out_first {
                push_non_stdin_file(&mut for_out, &val);
            }
        }
    }
    (for_log, for_out, databases, out_first)
}

/// The input file names of a tool's run in LOSAT Web (`FileReceiver::read_files` and
/// `output_read_files`), from the parts of `windowmasker_read_parts` or `masker_read_parts` of
/// `program` with `words`: `(for_logfile, for_out)`, each database given as the files that
/// reading it checks or opens for the run's use ([`db_use`], `seqdb::alias::database_files`, in
/// the search path of the run's `BLASTDB` setting), the command line's files of `-logfile`
/// ([`check_disk_logfile_with`]); in `for_out` too when `databases_for_out`, only the files whose
/// presence the database's resolution checks (`DatabaseFiles::looked_up`): a missing component,
/// GI-mask or alias LMDB file that `-out` makes is never read by the run's reading of the
/// sequences (line WQA D26). With a database, the taxonomy files that the run looks for along its
/// search path (`seqdb::taxdb::lookup_files`) are in both: each place is checked for presence
/// (line WQA D35).
pub(crate) fn tool_read_files<S: AsRef<OsStr> + Clone>(
    program: &str,
    seqtype: SeqType,
    words: &[S],
    (log_paths, out_paths, databases, databases_for_out): (
        Vec<PathBuf>,
        Vec<PathBuf>,
        Vec<OsString>,
        bool,
    ),
) -> (Vec<Vec<u8>>, Vec<Vec<u8>>) {
    let encode = |paths: Vec<PathBuf>| -> Vec<Vec<u8>> {
        paths
            .into_iter()
            .map(|p| p.into_os_string().into_encoded_bytes())
            .collect()
    };
    let mut for_log = encode(log_paths);
    let mut for_out = encode(out_paths);
    if !databases.is_empty() {
        let blastdb = run_blastdb(program, words);
        let (use_of_run, lookups) = db_use(program, words);
        let database = use_of_run.database_taxonomy();
        let use_of_run = lookups.noted(use_of_run, database);
        for db in databases {
            let files = crate::seqdb::alias::database_files(
                &crate::utils::os_bytes::os_str_bytes(&db),
                seqtype,
                blastdb.as_deref(),
                use_of_run,
            );
            for path in files.looked_up.into_iter().filter(|path| !path.is_empty()) {
                if databases_for_out {
                    for_out.push(path.clone());
                }
                for_log.push(path);
            }
            for_log.extend(files.found.into_iter().filter(|path| !path.is_empty()));
        }
        for path in crate::seqdb::taxdb::lookup_files(blastdb.as_deref(), use_of_run, database) {
            if databases_for_out {
                for_out.push(path.clone());
            }
            for_log.push(path);
        }
    }
    (for_log, for_out)
}

// No NCBI counterpart: LOSAT Web's run makes its files on the host, not in the run's directory
// (line WPUB item S14, 2026-12-21).
/// Which of the two files that the run of `program` with `words` makes it then reads:
/// `(for_logfile, for_out)`, the name of `-logfile` and the name of `-out` where it does, else
/// none (`FileReceiver::read_files` and `output_read_files`), for a program that opens `-out`
/// before its inputs (blastdbcmd). The command line's check of `-logfile` decides both
/// ([`matches_any_input`]); the registry files, read before `-out` is opened, count for `-logfile`
/// alone. A file that the walk of a directory would find ([`DirWalk::lists_one_of`]) counts too:
/// the command line's run lists the database that it is.
pub(crate) fn outputs_read_back<S: AsRef<OsStr> + Clone>(
    program: &str,
    words: &[S],
) -> (Vec<Vec<u8>>, Vec<Vec<u8>>) {
    let log = disk_log_name(crate::blastinput::ncbi_environment::log_file(words));
    let mut out = None;
    scan_argv_kinds(program, words, |name, _, value| {
        if name == "out" {
            out = value
                .filter(|value| !value.is_empty() && *value != "-")
                .map(OsStr::to_os_string);
        }
    });
    if log.is_none() && out.is_none() {
        return (Vec::new(), Vec::new());
    }
    let start = ApplicationStart::of_process(program, words);
    let mut inputs = collect_run_inputs(
        program,
        words,
        Supplied::default(),
        &start,
        &OpenFiles::disk(),
    );
    let read = |inputs: &RunInputs, name: &OsStr, paths: Vec<PathBuf>| -> Vec<Vec<u8>> {
        let candidates: Vec<LogTarget> = paths.iter().cloned().map(LogTarget::new).collect();
        let reads = !candidates.is_empty()
            && (matches_any_input(program, &candidates, inputs, &start, &mut None)
                || inputs
                    .walk
                    .as_ref()
                    .is_some_and(|walk| walk.lists_one_of(&paths)));
        reads
            .then(|| name.as_encoded_bytes().to_vec())
            .into_iter()
            .collect()
    };
    let for_log = log.map_or_else(Vec::new, |name| {
        read(&inputs, name, disk_log_candidates(Some(name), None))
    });
    let registry = start.registry_inputs();
    inputs.files.retain(|file| !registry.contains(file));
    let for_out = out.map_or_else(Vec::new, |name| {
        read(&inputs, &name, vec![PathBuf::from(&name)])
    });
    (for_log, for_out)
}

/// The `BLASTDB` setting of the run of `program` with `words` (its registry), along which its
/// databases are looked for.
fn run_blastdb<S: AsRef<OsStr> + Clone>(program: &str, words: &[S]) -> Option<Vec<u8>> {
    ApplicationStart::of_process(program, words)
        .settings()
        .ok()
        .and_then(|s| s.blastdb)
}

/// The files that reading each of `databases` (a name and its molecule) checks or opens for a
/// tool's run of `program` with `words` in LOSAT Web, for the use `use_of_run` (the run's
/// [`db_use`] with what the tool reads besides, `blast_formatter::ArchiveDatabases::use_of`;
/// `seqdb::alias::database_lookup_files`, in the search path of the run's `BLASTDB` setting), and
/// the taxonomy files that the run looks for along it where reading a database of its use does or
/// its report's `lookups` do (`seqdb::taxdb::lookup_files`, line WQA D35): the command line's files
/// of `-logfile` ([`check_disk_logfile_with`], `RunInputs::named_databases`).
pub(crate) fn tool_database_files<S: AsRef<OsStr> + Clone>(
    program: &str,
    words: &[S],
    databases: &[(Vec<u8>, SeqType)],
    use_of_run: DbUse,
    lookups: ReportLookups<'_>,
) -> Vec<Vec<u8>> {
    let database = if databases.is_empty() {
        TaxonomyRead::None
    } else {
        use_of_run.database_taxonomy()
    };
    let use_of_run = lookups.noted(use_of_run, database);
    if databases.is_empty() && !use_of_run.reads_taxonomy_files(TaxonomyRead::None) {
        return Vec::new();
    }
    let blastdb = run_blastdb(program, words);
    let log = crate::blastinput::ncbi_environment::log_file(words).map(OsStr::as_encoded_bytes);
    let mut files: Vec<Vec<u8>> = databases
        .iter()
        .flat_map(|(name, seqtype)| {
            crate::seqdb::alias::database_lookup_files(
                name,
                *seqtype,
                blastdb.as_deref(),
                use_of_run,
                log,
            )
        })
        .filter(|path| !path.is_empty())
        .collect();
    files.extend(crate::seqdb::taxdb::lookup_files(
        blastdb.as_deref(),
        use_of_run,
        database,
    ));
    files
}

/// Collects input files for search programs (`blastn`, `blastp`, `blastx`, `tblastn`, `tblastx`,
/// `psiblast`, `deltablast`, `rpsblast`, `rpstblastn`) and all remaining tools (`blastdbcmd`,
/// `blastdb_aliastool`, `blastdbcheck`, `convert2blastmask`, `makeprofiledb`, and any future
/// programs whose input files use `Kind::InputFile` or `-archive`), but the inputs that a library
/// call holds in memory (`supplied`). A run that imports a strategy
/// ([`StrategyRun`]) reads of the command line only what the import keeps, and also what the
/// strategy makes it read (`strategy_names`, the library call's `Supplied::strategy`).
fn collect_general_inputs<S: AsRef<OsStr>>(
    program: &str,
    words: &[S],
    args: &Args,
    supplied: Supplied<'_>,
    start: &ApplicationStart,
    inputs: &mut RunInputs,
) {
    let is_blastn = program == "blastn";
    let is_deltablast = program == "deltablast";
    let is_makeprofiledb = program == "makeprofiledb";
    let CommandLine {
        strategy: strategy_run,
        mb_index,
        template,
        db_given,
    } = CommandLine::of(program, words, supplied);
    let mut reads_formatter_rc = false;
    let mut mp_in: Option<OsString> = None;
    let mut mp_out: Option<OsString> = None;
    let mut kept_dbs: Vec<OsString> = Vec::new();
    // `blastdb_aliastool -seqid_db`: opened as `-seqid_dbtype` says, as both types without it
    // (`convert_seqid_file`), once the scan has read it.
    let mut seqid_dbs: Vec<OsString> = Vec::new();
    let mut seqid_dbtype: Option<SeqType> = None;
    let unread = unread_options(program, words);
    let mut visit = |name: &'static str, kind: Kind, value: Option<&OsStr>| {
        if supplied.in_memory.contains(&name) || unread.contains(&name) {
            return;
        }
        if name == "html" {
            reads_formatter_rc = true;
            return;
        }
        let Some(value) = value else {
            return;
        };
        if name == "conffile" || name == "logfile" {
            return;
        }
        if is_makeprofiledb && name == "out" {
            mp_out = Some(value.to_os_string());
            return;
        }
        if name == "outfmt" {
            if let Some(text) = value.to_str() {
                if text.trim_start().starts_with("18") {
                    reads_formatter_rc = true;
                }
            }
            return;
        }
        if let Some(run) = &strategy_run {
            if !kept_input(name, run.database_given) {
                return;
            }
            if name == "db" {
                // Opened as the type of the strategy's database (below, once the strategy is read).
                push_db_list(&mut kept_dbs, value);
                return;
            }
        }
        if kind == Kind::InputFile {
            if is_makeprofiledb && name == "in" {
                mp_in = Some(value.to_os_string());
            }
            push_non_stdin_file(&mut inputs.files, value);
            if name == "archive"
                && program == "blast_formatter"
                && !value.is_empty()
                && value != "-"
            {
                let archive = crate::blast_formatter::archive_databases(value);
                let archive_use = archive.use_of(inputs.db_use);
                for (db_name, seqtype) in archive.databases {
                    push_named_database(
                        &mut inputs.named_databases,
                        &crate::utils::os_bytes::os_string_from_bytes(db_name),
                        seqtype_slice(seqtype),
                        archive_use,
                    );
                }
            }
            return;
        }
        match name {
            "gilist" | "negative_gilist" | "ipglist" | "negative_ipglist" | "seqidlist"
            | "negative_seqidlist" | "taxidlist" | "negative_taxidlist" | "seqid_file_info"
            | "archive" => {
                inputs.add_file(value);
            }
            "window_masker_db" if is_blastn => {
                inputs.add_file(value);
            }
            "window_masker_taxid" if is_blastn => {
                if let Some(taxid) = value.to_str().and_then(|s| s.parse::<i32>().ok()) {
                    inputs.add_window_masker_taxid(taxid, start);
                }
            }
            "dbtype" => {
                inputs.set_dbtype(value);
            }
            // blastdb_aliastool's `-db` is read as its mode says ([`NewAlias`]).
            "db" if program == "blastdb_aliastool" => {}
            "db" | "dblist" => {
                inputs.add_db(value);
            }
            "seqid_db" => push_db_list(&mut seqid_dbs, value),
            "seqid_dbtype" => {
                seqid_dbtype = Some(if value.as_encoded_bytes().starts_with(b"p") {
                    SeqType::Protein
                } else {
                    SeqType::Nucleotide
                });
            }
            "rpsdb" if is_deltablast => {
                push_named_database(
                    &mut inputs.named_databases,
                    value,
                    &[SeqType::Protein],
                    DbUse::CDD_DELTA_SEARCH,
                );
            }
            "filtering_db" if is_blastn => {
                // NCBI reference (598d8ae6): c++/src/algo/blast/api/repeats_filter_cxx.cpp:374-399
                // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_objmgr_tools.cpp:206-213
                // The repeat search runs without formatting hits or looking up subject Seq-ids.
                push_named_database(
                    &mut inputs.named_databases,
                    value,
                    &[SeqType::Nucleotide],
                    DbUse::REPEATS,
                );
            }
            _ => {}
        }
    };
    scan_argv_kinds(program, words, &mut visit);
    // The defaults of the options that name a database (blastdbcmd's `-db` `nr`, deltablast's
    // `-rpsdb` `cdd_delta`), which the reader `args` gives the run where no given argument
    // excludes them.
    for (name, value) in args.defaults() {
        if (name == "db" && !db_given) || name == "rpsdb" {
            visit(name, Kind::Text, Some(value));
        }
    }
    inputs.walk = dir_walk(program, args);
    let seqid_db_types: &'static [SeqType] = match seqid_dbtype {
        Some(seqtype) => seqtype_slice(seqtype),
        None => &[SeqType::Protein, SeqType::Nucleotide],
    };
    for db in &seqid_dbs {
        push_named_database(
            &mut inputs.named_databases,
            db,
            seqid_db_types,
            inputs.db_use,
        );
    }
    if is_makeprofiledb {
        // NCBI reference (598d8ae6): c++/src/app/blastdb/makeprofiledb.cpp:515-518
        // NCBI reference (598d8ae6): c++/src/app/blastdb/makeprofiledb.cpp:689-715
        // NCBI reference (598d8ae6): c++/src/app/blastdb/makeprofiledb.cpp:1330-1331
        // `makeprofiledb` calls `DeleteBlastDb` on `-out` (defaulting to `-in`) as a protein DB,
        // with the name as given: a relative one is looked for along the whole search path
        // (makeblastdb's is made absolute first, above).
        if let Some(target) = mp_out.as_deref().or(mp_in.as_deref()) {
            let bytes = os_str_bytes(target);
            if !bytes.is_empty() {
                inputs
                    .output_dbs
                    .push((bytes.into_owned(), SeqType::Protein));
            }
        }
    }
    if let Some(run) = strategy_run {
        let reads = supplied.strategy.cloned().or_else(|| {
            run.path
                .and_then(|path| strategy_names(program, &path, run.database_given))
        });
        // The command line's `-db` is searched by the strategy's program, as the strategy's own
        // database is (`add_strategy`): its type is the strategy program's (the running program's
        // where the strategy does not read).
        for db in &kept_dbs {
            match &reads {
                Some(reads) => push_named_database(
                    &mut inputs.named_databases,
                    db,
                    seqtype_slice(reads.database_type),
                    inputs.db_use,
                ),
                None => inputs.add_db(db),
            }
        }
        if let Some(reads) = &reads {
            inputs.add_strategy(reads, start);
        }
        if reads.as_ref().is_none_or(|reads| reads.blastn_task) {
            let forced = reads.as_ref().and_then(|reads| reads.mb_index.clone());
            let template = reads.as_ref().is_some_and(|reads| reads.template);
            if let Some((name, old_style)) = run_index(mb_index, forced, template) {
                inputs.add_run_index(&name, old_style);
            }
        }
    } else if is_blastn && db_given {
        // Outside a strategy the run searches an index only with a database
        // (`BlastnArgs::megablast_index_name`).
        if let Some((name, old_style)) = run_index(mb_index, None, template) {
            inputs.add_run_index(&name, old_style);
        }
    }
    // The databases that the search opens inside it (`-filtering_db`, a strategy's repeat filter
    // database, deltablast's `-rpsdb`) as the run reads them: none of their files where it ends at
    // NCBI's XInclude error first, but the domain database that `-show_domain_hits` opens before
    // (`DbUse::opened_by`, of the run's use, which reads every option of the command line).
    let run_use = inputs.db_use;
    for db in &mut inputs.named_databases {
        db.db_use = db.db_use.opened_by(run_use);
    }
    if reads_formatter_rc {
        push_file(&mut inputs.files, PathBuf::from(".ncbirc"));
        if let Some(fmtcfg) = std::env::var_os("FMTCFG").filter(|v| !v.is_empty()) {
            push_file(&mut inputs.files, PathBuf::from(&fmtcfg));
            if let Some(ncbi) = std::env::var_os("NCBI").filter(|v| !v.is_empty()) {
                push_file(&mut inputs.files, PathBuf::from(ncbi).join(&fmtcfg));
            }
        }
    }
}

// NCBI reference (598d8ae6): c++/src/app/blastdb/blastdbcmd.cpp:1179-1199
// NCBI reference (598d8ae6): c++/src/app/blastdb/blastdbcheck.cpp:1035-1178
/// The walk that the run of `program` with the arguments `args` (which the reader accepted, so
/// `-list` came without `-db` and `-show_blastdb_search_path`, `-dir` without `-db`) makes
/// ([`DirWalk`]): `blastdbcmd -list DIR` (`""` walks the working directory) and `blastdbcheck
/// -dir DIR` (not empty).
fn dir_walk(program: &str, args: &Args) -> Option<DirWalk> {
    let (dir, made) = match program {
        // `-out` is opened before the walk, as NCBI's `Run` opens it first (`blastdbcmd::run_body`).
        "blastdbcmd" => (args.bytes("list")?, args.os_value("out")),
        "blastdbcheck" => (args.bytes("dir").filter(|dir| !dir.is_empty())?, None),
        _ => return None,
    };
    Some(DirWalk {
        dir: dir.into_owned(),
        dbtype: args.value("dbtype").unwrap_or("guess").to_owned(),
        recursive: args.given("recursive"),
        remove_redundant: args.given("remove_redundant_dbs"),
        run_made: made
            .filter(|name| !name.is_empty() && *name != "-")
            .map(PathBuf::from),
    })
}

impl DirWalk {
    /// Whether the walk finds a database of one of the files `created`, which the run makes before
    /// it.
    fn lists_one_of(&self, created: &[PathBuf]) -> bool {
        let found = find(&self.dir, &self.dbtype, self.recursive, created);
        found.walk(false, created).dbs.len() > found.walk(false, &[]).dbs.len()
    }

    /// Whether the walk reads a file that one of `candidates` (the files of `-logfile`) names:
    /// an alias file of `-remove_redundant_dbs`, or a file of a database that it finds, of the
    /// `dbtype` of the run, read as the run's use `db_use` walked ([`DbUse::walked`]) says, along
    /// `search_path` (made where a database is opened); and whether it finds a database that the
    /// run opens (`RunInputs::taxonomy_database`). The walk goes to `walked`, for the run
    /// (`Found::run_walk`).
    fn reads_any(
        &self,
        candidates: &[LogTarget],
        db_use: DbUse,
        search_path: &LazyCell<SearchPath, impl FnOnce() -> SearchPath>,
        walked: &mut Option<Found>,
    ) -> (bool, bool) {
        let created: Vec<PathBuf> = candidates
            .iter()
            .map(|candidate| candidate.path().to_path_buf())
            .chain(self.run_made.iter().cloned())
            .collect();
        let found = walked.insert(find(&self.dir, &self.dbtype, self.recursive, &created));
        // The walk's list is read where the run reads a file of it: the alias files of
        // `-remove_redundant_dbs`, the files of the databases that the run opens.
        let db_use = db_use.walked();
        let opens = db_use.opens_database();
        if !self.remove_redundant && !opens {
            return (false, false);
        }
        let walk = found.walk(self.remove_redundant, &created[..candidates.len()]);
        let finds = opens && !walk.dbs.is_empty();
        if walk
            .alias_reads
            .iter()
            .any(|file| matches_bytes_path(candidates, file))
        {
            return (true, finds);
        }
        let reads = opens
            && walk.dbs.iter().any(|db| {
                let name = crate::utils::os_bytes::os_string_from_bytes(db.quoted.clone());
                let seqtypes = seqtype_slice(db.seqtype);
                let entry = EntryArgs::default();
                database_reads_named(&name, seqtypes, search_path, db_use, candidates, entry).0
            });
        (reads, finds)
    }
}

/// The sequence types of a database of `seqtype`.
fn seqtype_slice(seqtype: SeqType) -> &'static [SeqType] {
    match seqtype {
        SeqType::Protein => &[SeqType::Protein],
        SeqType::Nucleotide => &[SeqType::Nucleotide],
    }
}

/// Adds the database `name` (not empty, not `-`) of `seqtypes` and `db_use` to `out`.
fn push_named_database(
    out: &mut Vec<NamedDatabase>,
    name: &OsStr,
    seqtypes: &'static [SeqType],
    db_use: DbUse,
) {
    if !name.is_empty() && name != "-" {
        let entry = NamedDatabase {
            name: name.to_os_string(),
            seqtypes,
            db_use,
        };
        if !out.contains(&entry) {
            out.push(entry);
        }
    }
}

/// The databases of a LOSAT Web search whose files `web_adapter::search_database_read_files`
/// names (line WQA D19b; line RG-F item F2f).
#[derive(Clone, Copy, Debug, Default)]
pub struct SearchDatabases<'a> {
    /// The argv's `-db` values.
    pub dbs: &'a [&'a str],
    /// BLASTN's `-filtering_db` values.
    pub filtering_dbs: &'a [&'a str],
    /// What an imported strategy makes the run read (`import::strategy_reads`): its database and
    /// the repeat filter's, and the type that the run opens the databases as (that of the
    /// strategy program's subjects, also for `dbs`).
    pub strategy: Option<&'a StrategyReads>,
}

/// The command line's arguments of a run that imports a strategy: the strategy of
/// `-import_search_strategy` (or the library call's `Supplied::strategy`) of a program whose
/// command line imports strategies (`import::imports_strategies`, which `strategy_reads` checks),
/// whether or not the strategy reads. The import keeps of the command line only the inputs of
/// `import::kept_input` and the MegaBLAST index of `MbIndexRequest::of` (`import::Kept`).
struct StrategyRun {
    /// The file of `-import_search_strategy` (`None` for the library call's strategy).
    path: Option<OsString>,
    /// `KeptDatabase::has_been_set`: the command line gives `-db` or `-subject` (a library
    /// call's words, `Inputs::database`, too).
    database_given: bool,
}

/// What the command line of a run says of an imported strategy and of BLASTN's MegaBLAST index,
/// read once for both kinds of run ([`collect_general_inputs`]).
struct CommandLine {
    /// The strategy that the run imports ([`StrategyRun`]), `None` for a run that imports none.
    strategy: Option<StrategyRun>,
    /// BLASTN's `CMbIndexArgs` of the command line (`MbIndexRequest::of`, as the engine and the
    /// import read it; `MbIndexRequest::None` for the other programs).
    mb_index: MbIndexRequest,
    /// `-template_type` or `-template_length` given: the discontiguous template of a run that
    /// imports no strategy (the import drops it, [`run_index`]).
    template: bool,
    /// The command line gives `-db` (a library call's words, `Inputs::database`, too).
    db_given: bool,
}

impl CommandLine {
    /// The command line of `program` with `words`, of which a library call holds `supplied` in
    /// memory.
    fn of<S: AsRef<OsStr>>(program: &str, words: &[S], supplied: Supplied<'_>) -> Self {
        let mut path = None;
        let mut db = None;
        let mut subject_given = false;
        let mut use_index = None;
        let mut task = None;
        let mut index_name = None;
        let mut template = false;
        scan_argv_kinds(program, words, |name, _, value| {
            let Some(value) = value else {
                return;
            };
            match name {
                // A library call's strategy is bytes in memory (`Supplied::strategy`), not a file.
                "import_search_strategy" if !supplied.in_memory.contains(&name) => {
                    path = Some(value.to_os_string());
                }
                "db" => db = Some(value.to_os_string()),
                "subject" => subject_given = true,
                "use_index" => use_index = value.to_str().and_then(crate::ncbi_str::string_to_bool),
                "task" => task = Some(value.to_os_string()),
                "index_name" => index_name = Some(value.to_os_string()),
                "template_type" | "template_length" => template = true,
                _ => {}
            }
        });
        let mb_index = if program == "blastn" {
            MbIndexRequest::of(
                use_index,
                task.as_deref()
                    .and_then(OsStr::to_str)
                    .unwrap_or("megablast"),
                subject_given,
                index_name.as_deref(),
                db.as_deref(),
            )
        } else {
            MbIndexRequest::None
        };
        let imports =
            (path.is_some() && imports_strategies(program)) || supplied.strategy.is_some();
        let strategy = imports.then(|| StrategyRun {
            path,
            database_given: KeptDatabase::has_been_set(db.is_some(), subject_given),
        });
        Self {
            strategy,
            mb_index,
            template,
            db_given: db.is_some(),
        }
    }
}

/// The MegaBLAST index that BLASTN's run reads, by its name and whether it is old style: the one
/// that the command line asks for (`request`, `MbIndexRequest::run_index`), else the one that the
/// strategy forces (`forced`). None with a discontiguous template (`template`: the command line's
/// `-template_type`/`-template_length` without a strategy, the strategy's `MbTemplateType`/
/// `MbTemplateLength` with one), for which `blast_engine::mb_index::megablast_index` looks for no
/// index, nor where the command line asks for an index and names none (the run's error).
fn run_index(
    request: MbIndexRequest,
    forced: Option<String>,
    template: bool,
) -> Option<(Vec<u8>, bool)> {
    if template {
        return None;
    }
    request.run_index(forced)
}

// NCBI reference (598d8ae6): c++/src/corelib/ncbiapp.cpp:843-879
// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:606-628
/// What the strategy file `path` of `program`'s `-import_search_strategy` makes the run read
/// (`import::strategy_reads`, `None` for a program whose command line does not import strategies;
/// `override_subject`: the command line gives `-db` or `-subject`), read before the file of
/// `-logfile` is opened, as NCBI's application opens it before its run reads the strategy. Only a
/// regular file is read, which a second reading finds as the import does: the standard input
/// (`-`), a pipe or a device is read once, by the import, and adds nothing here. A file that does
/// not read as a strategy adds nothing either (the import reports it).
fn strategy_names(program: &str, path: &OsStr, override_subject: bool) -> Option<StrategyReads> {
    if path.is_empty() || path == "-" {
        return None;
    }
    let path = Path::new(path);
    if !std::fs::metadata(path).is_ok_and(|metadata| metadata.is_file()) {
        return None;
    }
    let file = std::fs::File::open(path).ok()?;
    strategy_reads(program, std::io::BufReader::new(file), override_subject)
}

/// The alias file that `blastdb_aliastool` makes, and the databases that it opens for it
/// ([`NewAlias::of`]).
#[derive(Debug)]
struct NewAlias {
    /// `-out`: the name of the alias file without its extension.
    out: Vec<u8>,
    /// The title of the alias file (`blastdb_aliastool::AliasPlan`).
    title: Vec<u8>,
    /// The type of `-dbtype` ([`db_seqtypes`]).
    seqtype: SeqType,
    /// `-dblist`, which the run opens before it makes the file.
    dblist: Option<Vec<u8>>,
    /// How the run makes it (`blastdb_aliastool::alias_mode`; never `AliasMode::None`). The
    /// names of `AliasMode::Names` are `None` for a list file of `-dblist_file` that the run
    /// reads once ([`ListFile::ReadOnce`]), whose names the check does not know.
    mode: AliasMode,
}

impl NewAlias {
    // NCBI reference (598d8ae6): c++/src/app/blastdb/blastdb_aliastool.cpp:433-500
    // After the file of `-logfile` is opened, the run checks `-gilist` (a text list is converted
    // to `<out>.p.gil` or `<out>.n.gil`, which the alias file then names), opens `-dblist`, and
    // makes the alias file of its mode (`blastdb_aliastool::alias_mode`, the run's own reading of
    // its options); a list file of `-dblist_file` is read then.
    /// The alias file that `blastdb_aliastool` with `words` (`-dbtype` read as `dbtype`) makes:
    /// `None` where it makes none, and where the run fails before it reads a database (a
    /// `-gilist` that is not a regular file or not a GI list, a list file that does not open).
    /// The names of a list file that the run reads once are not known here ([`list_file_bytes`]).
    fn of<S: AsRef<OsStr>>(words: &[S], dbtype: Option<SeqType>) -> Option<Self> {
        let mut options = AliasOptions::default();
        let (mut out, mut dblist_file) = (None, None);
        scan_argv_kinds("blastdb_aliastool", words, |name, kind, value| {
            let bytes = || value.map(|value| os_str_bytes(value).into_owned());
            // An `eInteger` key: `CArg_Int8` in the range of `int`; another value stops the run
            // when its arguments are read.
            let integer = || {
                let value = string_to_int8(&os_str_bytes(value?)).ok()?;
                i32::try_from(value).ok()
            };
            match name {
                "db" => options.db = bytes(),
                "dblist" => options.dblist = bytes(),
                "dblist_file" => {
                    options.dblist_file = true;
                    dblist_file = bytes();
                }
                "gilist" => options.gilist = bytes(),
                "seqidlist" => options.seqidlist = bytes(),
                "taxidlist" => options.taxidlist = bytes(),
                "oid_masks" => options.oid_masks = integer(),
                "num_volumes" => options.num_volumes = integer(),
                "title" => options.title = bytes(),
                "out" => out = bytes(),
                "seqid_file_info" | "seqid_file_in" | "gi_file_in" => {
                    options.converts |= value.is_some() || kind == Kind::Flag;
                }
                _ => {}
            }
        });
        // `-dbtype` names one type of blastdb_aliastool's databases.
        let seqtype = db_seqtypes("blastdb_aliastool", dbtype)[0];
        let out = out.unwrap_or_default();
        let AliasPlan { title, mode, .. } = alias_mode(&options, &out, seqtype)?;
        let mode = match mode {
            AliasMode::None => return None,
            AliasMode::Names {
                names: None,
                list,
                filter,
            } => {
                let read = || list_file_bytes(dblist_file.as_deref());
                let names = match aggregate_names(None, read) {
                    Ok(names) => Some(names),
                    Err(ListFile::ReadOnce) => None,
                    Err(ListFile::Fails) => return None,
                };
                AliasMode::Names {
                    names,
                    list,
                    filter,
                }
            }
            mode => mode,
        };
        Some(Self {
            out,
            title,
            seqtype,
            dblist: options.dblist,
            mode,
        })
    }

    // NCBI reference (598d8ae6): c++/src/app/blastdb/blastdb_aliastool.cpp:453-458
    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_writer/writedb.cpp:394-396
    // The run opens `-dblist` before it makes the alias file, and stops there when it does not
    // open; it opens the new file once it has closed it (`s_ComputeNumSequencesAndDbLength`),
    // and reads the GI list that the file names (`GetTotals` of `eFilteredAll`). The GI list that
    // the run converts a text `-gilist` to counts only as that reading: the run writes it first,
    // whatever it does after, and a `-logfile` that names it gets NCBI's bytes, the list's last
    // bytes over the start of the log (`blastdb_aliastool::work::convert_gi_list`).
    /// The files that the run reads to make the alias file, its reader looking on `search_path`
    /// for the use `db_use` (`alias_file`'s readings, the run's own resolution, which finds the
    /// files that the run writes as the run finds them). Where the names of the list are not
    /// known, the reader reads the file and its GI list, and none of its databases.
    fn read_paths(&self, search_path: &SearchPath, db_use: DbUse) -> Vec<Vec<u8>> {
        if let Some(dblist) = &self.dblist {
            if SeqDb::open_in(dblist, self.seqtype, search_path).is_err() {
                return Vec::new();
            }
        }
        let (out, seqtype, title) = (&self.out, self.seqtype, &self.title);
        match &self.mode {
            AliasMode::Names {
                names,
                list,
                filter,
            } => {
                let names: Option<Vec<&[u8]>> = names
                    .as_ref()
                    .map(|names| names.iter().map(Vec::as_slice).collect());
                let read = alias_file::read_paths(
                    out,
                    names.as_deref(),
                    seqtype,
                    list,
                    *filter,
                    title,
                    search_path,
                    db_use,
                );
                read.files
            }
            AliasMode::Volumes(num_volumes) => {
                let num_volumes = u32::try_from(*num_volumes).unwrap_or_default();
                alias_file::volumes_read_paths(out, num_volumes, seqtype, search_path, db_use)
            }
            AliasMode::OidMasks { db, mask } => {
                let path = search_path;
                alias_file::oid_mask_read_paths(db, out, seqtype, *mask, title, path, db_use)
            }
            AliasMode::None => Vec::new(),
        }
    }
}

/// Why the `-logfile` check does not read the names of a `-dblist_file` or of makeprofiledb's
/// `-in` ([`list_file_bytes`]).
enum ListFile {
    /// The run does not open it: it stops before it writes the alias file or opens a profile.
    Fails,
    /// The run reads it once (the standard input `-`, a pipe, a device): a second reading would
    /// not find what the run reads, or would take it from the run.
    ReadOnce,
}

// NCBI reference (598d8ae6): c++/src/app/blastdb/blastdb_aliastool.cpp:556-564
// `AsInputFile` opens the list when the names are read, after the alias file's GI list is
// checked; `getline` ends at the stream's first failure (on Linux a folder opens and reads
// nothing; elsewhere it does not open).
/// The bytes of the list file `value` of `-dblist_file`, or of makeprofiledb's `-in`, as the run
/// reads them (`ncbi_app::files::open_input_file`, the bytes before a read fails): those of a
/// regular file or of a folder, which a second reading finds as the run does.
fn list_file_bytes(value: Option<&[u8]>) -> Result<Vec<u8>, ListFile> {
    let value = value.unwrap_or_default();
    if value == b"-" {
        return Err(ListFile::ReadOnce);
    }
    let path = path_of_bytes(value);
    let metadata = std::fs::metadata(&path).map_err(|_| ListFile::Fails)?;
    if !metadata.is_file() && !metadata.is_dir() {
        return Err(match opens_to_read(&path, &metadata) {
            true => ListFile::ReadOnce,
            false => ListFile::Fails,
        });
    }
    let mut file = files::open_text_file(path.as_os_str()).map_err(|_| ListFile::Fails)?;
    let mut bytes = Vec::new();
    let _ = file.read_to_end(&mut bytes);
    Ok(bytes)
}

/// Whether the run opens `path` (`metadata`), a file that is neither a regular file nor a
/// folder, to read it, without opening it here (a pipe would wait for its writer): on Unix a
/// socket does not open, and another file opens where the process may read it
/// (`utils::open_access::open_permits`).
#[cfg(unix)]
fn opens_to_read(path: &Path, metadata: &std::fs::Metadata) -> bool {
    use crate::utils::open_access::open_permits;
    use std::os::unix::fs::FileTypeExt;
    !metadata.file_type().is_socket() && open_permits(path, rustix::fs::Access::READ_OK)
}

/// Whether the run opens `path`, a file that is neither a regular file nor a folder, to read it:
/// it does outside Unix.
#[cfg(not(unix))]
fn opens_to_read(_path: &Path, _metadata: &std::fs::Metadata) -> bool {
    true
}

/// Whether any path in `candidates` refers to the same file (or missing target) as any input in
/// `inputs`: its files, the profiles of its list, the files of its databases, the taxonomy files
/// that the run looks for along the search path (`seqdb::taxdb::read_paths`, line WQA D35) and its
/// MegaBLAST index. The walk of the run's directory that this makes (`RunInputs::walk`) goes to
/// `walked`.
fn matches_any_input(
    program: &str,
    candidates: &[LogTarget],
    inputs: &RunInputs,
    start: &ApplicationStart,
    walked: &mut Option<Found>,
) -> bool {
    for candidate in candidates {
        if inputs.files.iter().any(|input| candidate.same_file(input)) {
            return true;
        }
    }
    if inputs
        .profiles
        .as_ref()
        .is_some_and(|profiles| profiles.opens(|path| matches_candidate(candidates, path)))
    {
        return true;
    }
    if inputs.databases.is_empty()
        && inputs.named_databases.is_empty()
        && inputs.mb_index.is_none()
        && inputs.new_alias.is_none()
        && inputs.output_dbs.is_empty()
        && inputs.walk.is_none()
        && !inputs.db_use.reads_taxonomy_files(TaxonomyRead::None)
    {
        return false;
    }
    // Made where a file of a database is looked for along it (the output database of makeblastdb
    // and makeprofiledb too, `output_dbs`): a walk whose run opens none of the databases it finds
    // (`-list_outfmt %f`) reads no file there. The run makes its own: makeblastdb's build makes it
    // after it has removed the old database (`writedb::makeblastdb::copy_input_databases`).
    let search_path = LazyCell::new(|| {
        let registry_blastdb = start.settings().ok().and_then(|s| s.blastdb);
        SearchPath::from_environment(registry_blastdb.as_deref())
    });
    for (db_base, seqtype) in &inputs.output_dbs {
        if crate::seqdb::alias::output_db_read_paths(db_base, *seqtype, &search_path)
            .iter()
            .any(|file| matches_bytes_path(candidates, file))
        {
            return true;
        }
    }
    let seqtypes = db_seqtypes(program, inputs.dbtype);
    let databases = inputs
        .databases
        .iter()
        .map(|db| (db.as_os_str(), seqtypes, inputs.db_use))
        .chain(
            inputs
                .named_databases
                .iter()
                .map(|db| (db.name.as_os_str(), db.seqtypes, db.db_use)),
        );
    let mut volumes_of: Vec<(&OsStr, Vec<Vec<u8>>)> = Vec::new();
    let entry = EntryArgs {
        entry: inputs.entry.as_deref(),
        batch: inputs.entry_batch.as_deref(),
    };
    // Whether reading each database reaches a sequence (`RunInputs::taxonomy_database`), and the
    // databases whose reach the run's unread `-entry_batch` decides (`EntryReach::Batch`).
    let mut reached = Vec::new();
    let mut by_batch = Vec::new();
    for (db, seqtypes, db_use) in databases {
        let (named, volumes, reach) =
            database_reads_named(db, seqtypes, &search_path, db_use, candidates, entry);
        if named {
            return true;
        }
        if reach == EntryReach::Batch {
            by_batch.push((reached.len(), db, seqtypes, db_use));
        }
        volumes_of.push((db, volumes));
        reached.push(reach.can_reach());
    }
    if inputs.new_alias.as_ref().is_some_and(|alias| {
        alias
            .read_paths(&search_path, inputs.db_use)
            .iter()
            .any(|file| matches_bytes_path(candidates, file))
    }) {
        return true;
    }
    if let Some(walk) = &inputs.walk {
        let (reads, finds) = walk.reads_any(candidates, inputs.db_use, &search_path, walked);
        if reads {
            return true;
        }
        reached.push(finds);
    }
    let batch_indices: Vec<usize> = by_batch.iter().map(|&(index, ..)| index).collect();
    if names_taxonomy_file(
        candidates,
        &search_path,
        inputs,
        &mut reached,
        &batch_indices,
        |at| {
            let (_, db, seqtypes, db_use) = by_batch[at];
            let read = read_database(db, seqtypes, &search_path, entry.batch_use(db_use));
            read.reach.can_reach()
        },
    ) {
        return true;
    }
    inputs.mb_index.as_ref().is_some_and(|index| {
        matches_mb_index(candidates, index, &volumes_of, &search_path, inputs.db_use)
    })
}

/// The sequence types tried when resolving a BLAST database for `program` (`SeqDb::open_in` /
/// `SeqDb::open_guessing` order).
fn db_seqtypes(program: &str, dbtype: Option<SeqType>) -> &'static [SeqType] {
    match program {
        "blastn" | "tblastn" | "tblastx" | "dustmasker" | "windowmasker" | "makembindex" => {
            &[SeqType::Nucleotide]
        }
        "blastp" | "blastx" | "psiblast" | "deltablast" | "rpsblast" | "rpstblastn"
        | "segmasker" => &[SeqType::Protein],
        // `-dbtype`'s default is `prot` (`seq_type`).
        "blastdb_aliastool" if dbtype != Some(SeqType::Nucleotide) => &[SeqType::Protein],
        _ => match dbtype {
            Some(SeqType::Protein) => &[SeqType::Protein],
            Some(SeqType::Nucleotide) => &[SeqType::Nucleotide],
            None => &[SeqType::Protein, SeqType::Nucleotide],
        },
    }
}

/// The ids that a `blastdbcmd` run looks up: its `-entry` (`entry`) and the file of its
/// `-entry_batch` (`batch`), which the check reads only where `-logfile` names a file that they
/// decide (`seqdb::PendingRead`, `seqdb::EntryReach::Batch`).
#[derive(Clone, Copy, Default)]
struct EntryArgs<'a> {
    entry: Option<&'a OsStr>,
    batch: Option<&'a OsStr>,
}

impl EntryArgs<'_> {
    /// `db_use` with the ids of the run's `-entry_batch` read (`DbUse::with_entry_batch`): their
    /// lookups (`blastdbcmd::entry_batch_lookups`, the check's one reader of the batch), every
    /// kind where the run names no batch file.
    fn batch_use(self, db_use: DbUse) -> DbUse {
        let lookups = self.batch.map_or(
            crate::blastdbcmd::EntryLookups::ALL,
            crate::blastdbcmd::entry_batch_lookups,
        );
        db_use.with_entry_batch(lookups)
    }
}

/// What reading a BLAST database checks or opens for each sequence type that the run tries
/// ([`read_database`]).
struct DatabaseRead {
    /// The files of every type tried (`seqdb::DbReadPaths::files`).
    files: Vec<Vec<u8>>,
    /// The files whose reading waits for what the check has not read (`seqdb::PendingRead`).
    pending: Vec<crate::seqdb::PendingRead>,
    /// The volumes of the type that opens (none where none opens).
    volumes: Vec<Vec<u8>>,
    /// Whether the reading reaches a sequence, of the last type tried (`seqdb::EntryReach`).
    reach: EntryReach,
}

/// What reading BLAST database `db_name` with the use `db_use` checks or opens
/// (`SeqDb::read_paths`) for each of `seqtypes` that the run tries, in the order and with the rule
/// of `SeqDb::open_guessing` ([`DatabaseRead`]). A database that does not resolve gives the files
/// that its resolution checked, which `-logfile` would create and the run then read.
fn read_database(
    db_name: &OsStr,
    seqtypes: &[SeqType],
    search_path: &SearchPath,
    db_use: DbUse,
) -> DatabaseRead {
    let db_bytes = crate::utils::os_bytes::os_str_bytes(db_name);
    let mut files = Vec::new();
    let mut pending = Vec::new();
    let mut reach = EntryReach::Sequences;
    let volumes = SeqDb::open_guessing(seqtypes, |seqtype| {
        let read = SeqDb::read_paths(db_bytes.as_ref(), seqtype, search_path, db_use);
        files.extend(read.files);
        pending.extend(read.pending);
        reach = read.reach;
        match read.error {
            None => Ok(read.volumes),
            Some(error) => Err(error),
        }
    })
    .unwrap_or_default();
    DatabaseRead {
        files,
        pending,
        volumes,
        reach,
    }
}

/// Whether one of `candidates` (the files of `-logfile`) names a file that reading BLAST database
/// `db_name` checks or opens ([`read_database`]), the volumes of the type that opens, and whether
/// its reading reaches a sequence (`seqdb::EntryReach`): `(named, volumes, reach)`. A file that
/// the run reads only if its volume's headers, its `-entry_batch` or the GIs of its bare numbers
/// (`entry`) say so (`seqdb::PendingRead`, line WQA D41) is decided, and those read, only where a
/// candidate names it.
fn database_reads_named(
    db_name: &OsStr,
    seqtypes: &[SeqType],
    search_path: &SearchPath,
    db_use: DbUse,
    candidates: &[LogTarget],
    entry: EntryArgs<'_>,
) -> (bool, Vec<Vec<u8>>, EntryReach) {
    let DatabaseRead {
        files,
        pending,
        volumes,
        reach,
    } = read_database(db_name, seqtypes, search_path, db_use);
    // A file of a complete id-index pair is one of `files`, taken out for the headers to decide
    // where a candidate names it (`PendingRead::in_files`).
    let decided: std::collections::HashSet<&[u8]> = pending
        .iter()
        .filter(|read| read.in_files())
        .map(crate::seqdb::PendingRead::file)
        .collect();
    let named = files
        .iter()
        .filter(|file| !decided.contains(file.as_slice()))
        .any(|file| matches_bytes_path(candidates, file))
        || pending
            .iter()
            .filter(|read| matches_bytes_path(candidates, read.file()))
            .any(|read| {
                read.read(
                    || {
                        let exact = entry.batch_use(db_use);
                        database_reads_named(
                            db_name,
                            seqtypes,
                            search_path,
                            exact,
                            candidates,
                            entry,
                        )
                        .0
                    },
                    |seqtype| {
                        crate::blastdbcmd::bare_number_misses_gis(
                            crate::utils::os_bytes::os_str_bytes(db_name).as_ref(),
                            seqtype,
                            search_path,
                            entry.entry,
                            entry.batch,
                        )
                    },
                )
            });
    (named, volumes, reach)
}

/// Whether one of `candidates` (the files of `-logfile`) names a taxonomy file that the run looks
/// for along `search_path` (`seqdb::taxdb::read_paths`), its databases' reading reaching a
/// sequence as `reached` says (`RunInputs::taxonomy_database`). Where the run's `-entry_batch`,
/// whose ids are not read, decides that of the databases at `by_batch` in `reached`
/// (`seqdb::EntryReach::Batch`, counted as reached), a candidate that names a file of that answer
/// is decided again with them as `batch_reaches(at)` says for the `at`-th of `by_batch`, which
/// reads the batch (`EntryArgs::batch_use`): a run whose `-logfile` names no taxonomy file reads
/// no batch for it (line WQA D35).
fn names_taxonomy_file(
    candidates: &[LogTarget],
    search_path: &SearchPath,
    inputs: &RunInputs,
    reached: &mut [bool],
    by_batch: &[usize],
    mut batch_reaches: impl FnMut(usize) -> bool,
) -> bool {
    let named = |reached: &[bool]| {
        let database = inputs.taxonomy_database(Some(reached));
        if !inputs.db_use.reads_taxonomy_files(database) {
            return false;
        }
        // Each file is compared where the walk of the search path checks it, with what that
        // walk read there (`LogTarget::same_file_read`).
        let mut matched = false;
        crate::seqdb::taxdb::read_paths(
            search_path,
            inputs.db_use,
            database,
            |file, not_a_file| {
                matched = matched
                    || candidates
                        .iter()
                        .any(|candidate| candidate.same_file_read(file, not_a_file));
            },
        );
        matched
    };
    if !named(&*reached) {
        return false;
    }
    if by_batch.is_empty() {
        return true;
    }
    for (at, &index) in by_batch.iter().enumerate() {
        reached[index] = batch_reaches(at);
    }
    named(&*reached)
}

/// Whether any candidate `-logfile` path matches a file of the MegaBLAST index that the loader
/// looks for (`index`): the old-style index volumes of each name, or the new-style index of the
/// volumes of each `-db` value (`volumes_of`, from `database_reads_named`) and then its
/// old-style index volumes.
fn matches_mb_index(
    candidates: &[LogTarget],
    index: &MbIndexNames,
    volumes_of: &[(&OsStr, Vec<Vec<u8>>)],
    search_path: &SearchPath,
    db_use: DbUse,
) -> bool {
    match index {
        MbIndexNames::OldStyle(names) => names
            .iter()
            .any(|name| matches_old_style_index(candidates, name, search_path, db_use)),
        MbIndexNames::NewStyle(dbs) => dbs.iter().any(|db| {
            let volumes = volumes_of
                .iter()
                .find(|(name, _)| *name == db.as_os_str())
                .map_or(&[][..], |(_, volumes)| volumes.as_slice());
            matches_new_style_index(candidates, volumes, search_path, files::LineEnds::HOST)
                || matches_old_style_index(candidates, db, search_path, db_use)
        }),
    }
}

/// Whether any candidate `-logfile` path matches a file of the new-style index of the database
/// `volumes` that the loader reads (`AddIndexInfo`): each volume's super header (`<volume>.shd`),
/// and where it loads, the index volumes it names along `search_path` up to the first one not
/// found (`volume_super_header`, `index_volume_names`). A volume without a super header has no
/// index volume that the loader reads. The names are a superset where the loader stops before it
/// reads them: it compares the volume's number of sequences with the super header's first, which
/// needs the volume's own index file, and the check does not read it; and the old-style names of
/// the `-db` value that [`matches_mb_index`] adds are read only after the new style fails. The
/// super headers are read in the text mode of `text_mode` (`LineEnds::HOST` in a run).
fn matches_new_style_index(
    candidates: &[LogTarget],
    volumes: &[Vec<u8>],
    search_path: &SearchPath,
    text_mode: files::LineEnds,
) -> bool {
    for volume in volumes {
        let (shd, header) = volume_super_header(volume, text_mode);
        if matches_bytes_path(candidates, &shd) {
            return true;
        }
        // A number of index volumes that the read leaves partly unset (Windows only) is refused
        // before the loader looks for any (PD-LOSAT-NCBI-DEFECTS #2047).
        let Some(num_vol) = header.and_then(|header| header.num_vol) else {
            continue;
        };
        for name in index_volume_names(volume, num_vol) {
            let resolved = search_path.resolve_file(&name);
            if matches_bytes_path(candidates, resolved.as_deref().unwrap_or(&name)) {
                return true;
            }
            if resolved.is_none() {
                break;
            }
        }
    }
    false
}

/// Whether any candidate `-logfile` path matches an old-style MegaBLAST index volume that the
/// loader looks for along `search_path` for the value `index_name` (`old_style_names`: every
/// volume of each name's range, `<base>.NN.idx`, 00 to 99 by default); the loader refuses a range
/// that it never finishes before it looks for that name's volumes. Also the files that finding the
/// database of each name checks or reads (`BlastnDatabase::volumes_of_name`).
fn matches_old_style_index(
    candidates: &[LogTarget],
    index_name: &OsStr,
    search_path: &SearchPath,
    db_use: DbUse,
) -> bool {
    let bytes = crate::utils::os_bytes::os_str_bytes(index_name);
    for name in old_style_names(&bytes) {
        let Some(volumes) = name.volume_files() else {
            return false;
        };
        for (_, file) in volumes {
            let target = search_path.resolve_file(&file).unwrap_or(file);
            if matches_bytes_path(candidates, &target) {
                return true;
            }
        }
        let read = SeqDb::read_paths(name.base(), SeqType::Nucleotide, search_path, db_use);
        let mut looked_up = read.files.iter().take(read.looked_up);
        if looked_up.any(|file| matches_bytes_path(candidates, file)) {
            return true;
        }
    }
    false
}

fn matches_bytes_path(candidates: &[LogTarget], path: &[u8]) -> bool {
    let path = crate::utils::os_bytes::path_of_bytes(path);
    matches_candidate(candidates, &path)
}

fn matches_candidate(candidates: &[LogTarget], target: &Path) -> bool {
    candidates
        .iter()
        .any(|candidate| candidate.same_file(target))
}

impl RunInputs {
    fn add_file(&mut self, value: &OsStr) {
        push_non_empty_file(&mut self.files, value);
    }

    fn add_non_stdin(&mut self, value: &OsStr) {
        push_non_stdin_file(&mut self.files, value);
    }

    fn add_db(&mut self, value: &OsStr) {
        push_db_list(&mut self.databases, value);
    }

    /// The counts file of BLASTN's window masker for `taxid` (`-window_masker_taxid`, a strategy's
    /// `WindowMaskerTaxId`): `<path>/<taxid>/wmasker.obinary` under the registry's
    /// `[WINDOW_MASKER] WINDOW_MASKER_PATH` (`.` without one); none for 0.
    fn add_window_masker_taxid(&mut self, taxid: i32, start: &ApplicationStart) {
        if taxid == 0 {
            return;
        }
        let base = start
            .settings()
            .ok()
            .and_then(|s| s.window_masker_registry.ok())
            .and_then(|r| r.path)
            .filter(|p| !p.is_empty())
            .map(crate::utils::os_bytes::path_from_bytes)
            .unwrap_or_else(|| PathBuf::from("."));
        push_file(
            &mut self.files,
            base.join(taxid.to_string()).join("wmasker.obinary"),
        );
    }

    /// The names that an imported strategy makes the run read (`reads`): its database as the type
    /// of its program's subjects, the repeat filter's database (with the reads of its sequences
    /// alone, `DbUse::REPEATS`, as `-filtering_db`) and the window masker's database or counts of
    /// its taxid. Its MegaBLAST index is the run's unless the command line names one
    /// (`add_run_index`).
    fn add_strategy(&mut self, reads: &StrategyReads, start: &ApplicationStart) {
        if let Some(database) = &reads.database {
            push_named_database(
                &mut self.named_databases,
                OsStr::new(database),
                seqtype_slice(reads.database_type),
                self.db_use,
            );
        }
        if let Some(database) = &reads.filtering_db {
            push_named_database(
                &mut self.named_databases,
                OsStr::new(database),
                &[SeqType::Nucleotide],
                DbUse::REPEATS,
            );
        }
        if let Some(taxid) = reads.window_masker_taxid {
            self.add_window_masker_taxid(taxid, start);
        }
        if let Some(database) = &reads.window_masker_db {
            self.add_file(OsStr::new(database));
        }
    }

    /// The MegaBLAST index `name` that a run importing a strategy searches with
    /// (`MbIndexRequest::run_index`): the old-style index files of the name, or for a new-style
    /// index (`old_style` false) the volumes' new-style index files and the old-style fallback,
    /// adding the database of the name (`DbUse::SEQUENCES`) if not already resolved so its
    /// volumes and `.nin`/`.ndb` opens are covered too.
    fn add_run_index(&mut self, name: &[u8], old_style: bool) {
        let name = crate::utils::os_bytes::os_string_from_bytes(name.to_vec());
        if old_style {
            self.mb_index = Some(MbIndexNames::OldStyle(vec![name]));
        } else {
            let already_nucl = self.databases.iter().any(|db| db == &name)
                || self
                    .named_databases
                    .iter()
                    .any(|db| db.name == name && db.seqtypes.contains(&SeqType::Nucleotide));
            if !already_nucl {
                push_named_database(
                    &mut self.named_databases,
                    &name,
                    &[SeqType::Nucleotide],
                    DbUse::SEQUENCES,
                );
            }
            self.mb_index = Some(MbIndexNames::NewStyle(vec![name]));
        }
    }
    fn set_dbtype(&mut self, value: &OsStr) {
        self.dbtype = match value.to_str() {
            Some("prot") => Some(SeqType::Protein),
            Some("nucl") => Some(SeqType::Nucleotide),
            _ => None,
        };
    }
}

fn parse_ncbi_bool(value: &OsStr) -> bool {
    value
        .to_str()
        .and_then(crate::ncbi_str::string_to_bool)
        .unwrap_or(false)
}

fn push_file(out: &mut Vec<PathBuf>, path: PathBuf) {
    if !path.as_os_str().is_empty() && !out.contains(&path) {
        out.push(path);
    }
}

fn push_non_empty_file(out: &mut Vec<PathBuf>, value: &OsStr) {
    if !value.is_empty() {
        push_file(out, PathBuf::from(value));
    }
}

fn push_non_stdin_file(out: &mut Vec<PathBuf>, value: &OsStr) {
    if !value.is_empty() && value != "-" {
        push_file(out, PathBuf::from(value));
    }
}

fn push_db_list(out: &mut Vec<OsString>, value: &OsStr) {
    if !value.is_empty() && value != "-" {
        let os = value.to_os_string();
        if !out.contains(&os) {
            out.push(os);
        }
    }
}

/// Splits an `OsStr` on a single ASCII delimiter byte without losing non-UTF-8 bytes.
fn split_os_byte(value: &OsStr, delim: u8) -> Vec<OsString> {
    let bytes = value.as_encoded_bytes();
    bytes
        .split(|&b| b == delim)
        .map(|slice| {
            // SAFETY: `slice` is delimited by an ASCII byte in `value`, so both ends are valid
            // encoded boundaries.
            unsafe { OsStr::from_encoded_bytes_unchecked(slice) }.to_os_string()
        })
        .collect()
}

/// Trims leading and trailing ASCII spaces from an `OsStr`.
fn trim_ascii_spaces(value: &OsStr) -> OsString {
    let bytes = crate::ncbi_str::truncate_spaces(value.as_encoded_bytes());
    // SAFETY: `truncate_spaces` trims only ASCII whitespace bytes from the ends of `value`.
    unsafe { OsStr::from_encoded_bytes_unchecked(bytes) }.to_os_string()
}

/// Splits space-separated tokens with optional double quotes (as NCBI splits `-db` and
/// `makeblastdb -in`), preserving non-UTF-8 bytes.
fn split_quoted_os(value: &OsStr) -> Vec<OsString> {
    let bytes = value.as_encoded_bytes();
    let mut parts = Vec::new();
    let mut current: Vec<u8> = Vec::new();
    let mut in_quotes = false;
    let mut at = 0;
    while at < bytes.len() {
        match bytes[at] {
            b'"' => in_quotes = !in_quotes,
            b' ' | b'\t' if !in_quotes => {
                if !current.is_empty() {
                    // SAFETY: `current` contains verbatim slices from `bytes` split only at ASCII
                    // `"` / `' '` / `'\t'`.
                    let os = unsafe {
                        OsString::from_encoded_bytes_unchecked(std::mem::take(&mut current))
                    };
                    parts.push(os);
                }
            }
            b => current.push(b),
        }
        at += 1;
    }
    if !current.is_empty() {
        // SAFETY: as above.
        parts.push(unsafe { OsString::from_encoded_bytes_unchecked(current) });
    }
    parts
}

#[cfg(test)]
#[path = "log_inputs_tests.rs"]
mod tests;
