//! A search: a program and its argv, checked by the command line's parser.
//!
//! The command line is the one definition of the options (NCBI's `CBlastAppArgs`); the library
//! API takes the same words and parses them with the same parser, so an option means, and fails,
//! exactly as on the command line (LOSAT Web ABI v2 §7 does the same).
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/cmdline_flags.cpp:46,51,75
#![warn(missing_docs, unused)]

use std::ffi::{OsStr, OsString};

use super::error::Error;
use super::id::Id;
use super::input::{is_protein, report_id, Inputs, QueryFile, Role};
use super::program::Program;
use crate::blastinput::fasta_reader::FastaRecord;
use crate::blastinput::ncbi_environment::DiagTarget;
use crate::cli::{Cli, Commands};
use crate::ncbi_app::args::Reading;

// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:3441-3443
// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:2657-2660
/// The options that the library API sets itself and does not take in an argv: the inputs
/// (`Inputs` gives the records and their names, a database's name, and the PSSM file of a PSSM
/// query, `-in_pssm` of psiblast and tblastn, and the search strategy file of
/// `-import_search_strategy`, `Search::read_strategy` and `Inputs::strategy`), the output file and
/// the output format (arguments of `run_collect`, `run` and `run_to_file`). psiblast's `-in_msa` is
/// owned the same way for that program only (`Inputs::msa`; `alignment_owned`), and so is not in
/// this list.
pub const API_OWNED: &[&str] = &[
    "query",
    "subject",
    "db",
    "in_pssm",
    "import_search_strategy",
    "out",
    "outfmt",
];

// No NCBI counterpart: the search strategy file (`-export_search_strategy`,
// `report::archive::strategy`) is an output outside those the API owns too: a file the caller
// did not give. The command line writes it.
/// The options that write the search strategy file (line RG-F1).
const STRATEGY_FILES: &[&str] = &["export_search_strategy"];

/// The options of `program`'s command line that write a file the library API does not write (the
/// search strategy, `STRATEGY_FILES`, line RG item F1b-1; the same for every program): they are not in an argv that
/// `validate` accepts, and `describe` leaves them out. psiblast's and deltablast's PSSM files
/// (`-out_pssm`, `-out_ascii_pssm`, `-save_pssm_after_last_round`, `-save_each_pssm`) are written
/// where the command line writes them (series Q item Q6a). The searches of records of LOSAT Web
/// take the search strategy file, through the run's files (line RG item F1w,
/// `web_adapter::give_strategy`).
pub(crate) fn file_options(_program: Program) -> &'static [&'static str] {
    STRATEGY_FILES
}

/// The option of `program`'s command line that gives the query as an alignment (psiblast's
/// `-in_msa`): the library API gives the alignment as the inputs (`Inputs::msa`), so `validate`
/// refuses the option and `describe` leaves it out. Its `-msa_master_idx` and
/// `-ignore_msa_master` are argv options (`ALIGNMENT_ARGUMENTS`), as on the command line.
pub(crate) fn alignment_owned(program: Program) -> &'static [&'static str] {
    match program {
        Program::Psiblast => &["in_msa"],
        _ => &[],
    }
}

/// The option of `program`'s command line that gives a PHI-BLAST pattern file (psiblast's
/// `-phi_pattern`, item PS8a): the library API gives the pattern as the inputs
/// (`Inputs::phi_pattern`, item PS8b), so `validate` refuses the option and `describe` leaves it
/// out.
pub(crate) fn pattern_owned(program: Program) -> &'static [&'static str] {
    match program {
        Program::Psiblast => &["phi_pattern"],
        _ => &[],
    }
}

/// The options that choose the master of the query alignment: the command line takes them with
/// `-in_msa` only (`-msa_master_idx` and `-ignore_msa_master`, psiblast's), which the parser
/// excludes from `-query`. An argv that holds one is checked with the alignment as the query.
const ALIGNMENT_ARGUMENTS: &[&str] = &["msa_master_idx", "ignore_msa_master"];

/// A program and an argv that the command line's parser accepted.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Search {
    program: Program,
    argv: Vec<String>,
    /// The `-out` of [`run_to_file`](super::run_to_file)'s searches (`Search::writing_to`).
    out: Option<std::path::PathBuf>,
}

impl Search {
    /// A search of `argv` that `validate` has not checked: the tests of a call's reading of an argv
    /// that only its start can make fail (`start_tests`: an argument error with `-logfile`, which
    /// `validate` reports as without one).
    #[cfg(test)]
    pub(crate) fn unchecked(program: Program, argv: &[&str]) -> Search {
        Search {
            program,
            argv: argv.iter().map(|word| word.to_string()).collect(),
            out: None,
        }
    }

    /// The program.
    pub fn program(&self) -> Program {
        self.program
    }

    /// The argv as given: the options after the program name.
    pub fn argv(&self) -> &[String] {
        &self.argv
    }

    /// The id that the reports of this search write for `record`, a record of the input `role` read
    /// for this search: [`HspRecord::query_id`](super::HspRecord::query_id) of a query record and
    /// [`HspRecord::subject_id`](super::HspRecord::subject_id) of a subject record, made by the
    /// function that makes those (the first two columns of the default tabular report, `qaccver`
    /// and `saccver`). Three records have other ids: a database's sequence (the id of the
    /// database's hit list); in TBLASTN under `-parse_deflines` (the rows of the other programs,
    /// PSIBLAST and DELTABLAST among them, show every subject as itself), a subject record whose id
    /// the search finds as a query's with other contents (the rows show that query's id and length,
    /// as the command line's do); and, under `-parse_deflines`, a query record whose ids repeat an
    /// earlier query's (the rows show the earlier query's id, as the command line's do).
    pub fn record_id(&self, role: Role, record: &FastaRecord) -> Id {
        Id::new(&report_id(record, role, is_protein(self.program, role)))
    }

    /// Whether the argv has `-dryrun`: every search of it runs the NCBI application start (it
    /// opens the file of `-logfile`, loads the file of `-conffile`) and checks the settings, then
    /// ends without a search, as the command line's dry run does. [`run`](super::run()) writes
    /// nothing, [`run_collect`](super::run_collect) gives an empty report per format,
    /// [`run_to_file`](super::run_to_file) makes no file and [`run_batches`](super::run_batches)
    /// one batch of no query. The records are not read then: the inputs may be empty.
    pub fn dry_run(&self) -> bool {
        use crate::blastinput::ncbi_environment::{preparse, Preparsed};
        matches!(preparse(&self.argv), Preparsed::Words { dryrun: true, .. })
    }

    /// The file of `run_to_file` (`writing_to`).
    pub(crate) fn out_path(&self) -> Option<&std::path::Path> {
        self.out.as_deref()
    }

    /// The parsed arguments of the search's argv with an `-import_search_strategy` (the file
    /// itself is the engine's import's, `Search::read_strategy`) and neither `-query`,
    /// `-subject` nor `-out`: the command line's import without overrides (`strategy_words`),
    /// read before a call starts, so the posts of an argument error are the error's.
    pub(crate) fn strategy_command(&self) -> Result<Commands, Error> {
        parse_words(
            self.program,
            self.strategy_words(None),
            &DiagTarget::Stderr,
            None,
        )
    }

    /// The words of a strategy's search after the program's name: the argv with
    /// `-import_search_strategy strategy`, `-query -` and the `-out` `out`.
    fn strategy_words(&self, out: Option<&std::path::Path>) -> Vec<OsString> {
        call_words(
            (QUERY, OsStr::new("-")),
            None,
            out,
            &self.argv,
            &["-import_search_strategy", "strategy"],
        )
    }

    // No NCBI counterpart: the library's inputs are records and bytes, which the command line
    // names by files; the call's reader reads the command line of the same search.
    /// The words of the search of `inputs` after the program's name, as `Search::command` reads
    /// them: the command line's `-query` (or `-in_pssm`, `-in_msa`), `-subject` or `-db`, `-out`
    /// (`Search::writing_to`) and the argv, with psiblast's `-phi_pattern` (`Inputs::phi_pattern`);
    /// for a strategy's inputs `strategy_words` with the search's `-out`. The start of the call
    /// reads these (`CallStart::new`): its `-logfile` check makes the one reading of them, which
    /// the call's reader takes; `-query`, `-subject`, `-phi_pattern` and `-import_search_strategy`
    /// name what the call holds in memory (`IN_MEMORY`), the other inputs the files and the
    /// database that it reads.
    pub(crate) fn words(&self, inputs: &Inputs<'_>) -> Vec<OsString> {
        if inputs.strategy.is_some() {
            return self.strategy_words(self.out.as_deref());
        }
        let query = match inputs.query_file {
            Some(file @ QueryFile::Pssm(_)) => (PSSM, file.path().as_os_str()),
            Some(file @ QueryFile::Alignment(_)) => (MSA, file.path().as_os_str()),
            None if inputs.opening
                && self.program == Program::Psiblast
                && names_alignment(&self.argv) =>
            {
                some_alignment()
            }
            None => (QUERY, OsStr::new(inputs.query_name)),
        };
        let subject_flag = if inputs.database { DATABASE } else { SUBJECT };
        let pattern: &[&str] = match inputs.phi_pattern {
            Some(_) => &[PATTERN, "phi_pattern"],
            None => &[],
        };
        call_words(
            query,
            Some([subject_flag, inputs.subject_name]),
            self.out.as_deref(),
            &self.argv,
            pattern,
        )
    }

    /// The parsed arguments, with either kind of subject: `validate` accepted one of them. The
    /// reader's options come from here before the search refuses what the API does not take
    /// (`parse`).
    pub(super) fn any_subject(&self) -> Commands {
        parse_for_some_inputs(self.program, &self.argv).expect("validated argv")
    }

    /// The inputs of the search that opens the database `name` for a session (`api::open_session`)
    /// or for its names alone (`api::resolve_database`): no query, given as what the argv's options
    /// need, as `validate` checks an argv before its inputs are known (`parse_for_some_inputs`):
    /// query records, or for psiblast's `-msa_master_idx` and `-ignore_msa_master` an alignment
    /// (`Search::words`), whose file no opening reads. `Search::command` leaves out what only some
    /// calls refuse (`leave_to_the_calls`).
    pub(super) fn opening<'a>(&self, name: &'a str) -> Inputs<'a> {
        Inputs {
            opening: true,
            ..Inputs::database(&[], name)
        }
    }

    /// Whether the search's argv has `-parse_deflines` (`read_inputs`).
    pub(crate) fn parse_deflines(&self) -> bool {
        super::input::parse_deflines_of(&self.any_subject())
    }

    // NCBI reference (598d8ae6): c++/include/algo/blast/blastinput/blast_input_aux.hpp:79-87
    // (cited at `ncbi_app::constraint::Constraint::MaxFileNameLength`)
    /// The search of `run_to_file`, whose `-out` is `path`: the parser checks it as the command
    /// line's `-out` (a file name of 256 bytes or more is NCBI's `Illegal value`, dry run or not),
    /// and the arguments carry it to the search, which makes the file where the command line makes
    /// it (`ReportOutputs::open_out`).
    pub(crate) fn writing_to(&self, path: &std::path::Path) -> Search {
        Search {
            out: Some(path.to_path_buf()),
            ..self.clone()
        }
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:1241-1248
    /// The parsed arguments of the search of `inputs`: the command line's `-query` (or `-in_pssm`
    /// for a PSSM query, `Inputs::pssm`, or `-in_msa` for an alignment, `Inputs::msa`) and
    /// `-subject` or `-db` values, and `-out` for `run_to_file` (`Search::writing_to`). An option
    /// can hold for one kind of input only (`-subject_loc` excludes `-db`, `-seqidlist` excludes
    /// `-subject`, `-query_loc` excludes `-in_pssm` and `-in_msa`, `-msa_master_idx` needs
    /// `-in_msa`), so this can fail with the parser's message where `validate`, which knows no
    /// inputs, could not. A PSSM query is psiblast's and tblastn's only, an alignment query
    /// psiblast's, and each a file (not `-`). The reader reads `words`, the words of `inputs`
    /// (`Search::words`) that the call's start read; the posts of an argument error go to
    /// `target`, the call's `-logfile` target (`CallStart::new`), as the command line's go to its
    /// own, and the reader takes `checked`, the reading that the start's `-logfile` check made of
    /// `words`, in place of a reading of its own (`None`: the start made none).
    pub(crate) fn command(
        &self,
        inputs: Inputs<'_>,
        words: Vec<OsString>,
        target: &DiagTarget,
        checked: Option<Reading>,
    ) -> Result<Commands, Error> {
        debug_assert!(
            words == self.words(&inputs),
            "the words of the call's inputs"
        );
        // A strategy's arguments are the import's (`Search::read_strategy`), set on the program's
        // defaults; the search's `-out` is the only word of its own that they take.
        if let Some(strategy) = inputs.strategy {
            if self.out.is_some() {
                // The parser checks the name of `-out` as for any search (`strategy_words` with
                // the search's `-out`).
                parse_words(self.program, words, target, checked)?;
            }
            return strategy.command(self);
        }
        if let Some(file) = inputs.query_file {
            let (programs, what) = match file {
                QueryFile::Pssm(_) => ("psiblast and tblastn", "a PSSM query (Inputs::pssm)"),
                QueryFile::Alignment(_) => ("psiblast", "a query alignment (Inputs::msa)"),
            };
            let takes = match file {
                QueryFile::Pssm(_) => {
                    matches!(self.program, Program::Psiblast | Program::Tblastn)
                }
                QueryFile::Alignment(_) => self.program == Program::Psiblast,
            };
            if !takes {
                return Err(Error::Argv(
                    format!(
                        "{what} is searched by {programs}, not by {}",
                        self.program.name()
                    )
                    .into(),
                ));
            }
            // `-in_pssm -` and `-in_msa -` read the command line's standard input, which the
            // library does not read (`run_to_file` does not write it either).
            if file.path().as_os_str() == "-" {
                return Err(Error::Argv(
                    format!(
                        "Inputs::{} reads a file: `-` is the command line's standard input",
                        match file {
                            QueryFile::Pssm(_) => "pssm",
                            QueryFile::Alignment(_) => "msa",
                        }
                    )
                    .into(),
                ));
            }
        }
        // psiblast's pattern (`Inputs::phi_pattern`): the parser takes `-phi_pattern` with the
        // argv, so that it checks the options against it as on the command line, and the options
        // read the bytes in place of a file (`PsiblastArgs::phi_pattern_bytes`).
        if inputs.phi_pattern.is_some() && self.program != Program::Psiblast {
            return Err(Error::Argv(
                format!(
                    "a PHI-BLAST pattern (Inputs::phi_pattern) is searched by psiblast, not by {}",
                    self.program.name()
                )
                .into(),
            ));
        }
        let mut commands = parse(self.program, &self.argv, words, target, checked)?;
        if let (Some(pattern), Commands::Psiblast(args)) = (inputs.phi_pattern, &mut commands) {
            args.phi_pattern_bytes = Some(pattern.into());
        }
        if inputs.opening {
            leave_to_the_calls(&mut commands);
        }
        Ok(commands)
    }

    /// [`Search::command`] of the words of `inputs` (`Search::words`) of a call without a start:
    /// the tests' parse of a call's inputs.
    #[cfg(test)]
    pub(crate) fn command_alone(&self, inputs: Inputs<'_>) -> Result<Commands, Error> {
        self.command(inputs, self.words(&inputs), &DiagTarget::Stderr, None)
    }
}

/// The flags of the two kinds of query and of subject.
const QUERY: &str = "-query";
const PSSM: &str = "-in_pssm";
const MSA: &str = "-in_msa";
const PATTERN: &str = "-phi_pattern";
const SUBJECT: &str = "-subject";
const DATABASE: &str = "-db";

/// The options of a call's words (`Search::words`) that name what the call holds in memory, not a
/// file that its run reads: its query and subject records (`-query`, `-subject`), psiblast's
/// pattern (`-phi_pattern`) and the bytes of its strategy (`-import_search_strategy`). An argv
/// holds none of them (`validate`), so every one comes from the call; the start's `-logfile` check
/// reads them as such (`report::log_inputs::Supplied::in_memory`).
pub(crate) const IN_MEMORY: &[&str] =
    &["query", "subject", "phi_pattern", "import_search_strategy"];

/// The options of the words of an opening (`Search::opening`) that name no file and no records: a
/// session's queries are those of its calls, a resolution has none.
pub(crate) const OPENING_QUERIES: &[&str] = &["query", "in_msa"];

/// The words with which `parse_for_some_inputs` and an opening (`Search::opening`) parse the
/// options of an alignment: a name, whose file nothing reads.
fn some_alignment() -> (&'static str, &'static OsStr) {
    (MSA, OsStr::new("alignment"))
}

// No NCBI counterpart: NCBI's application knows its query and its format before it opens its
// database.
/// Takes from the arguments `commands` of an opening (`Search::opening`) what only some calls of a
/// session refuse, so that the opening refuses what every call refuses and nothing else. Each call
/// checks every option for its own queries and formats.
///
/// What the queries decide before the database is open:
///
/// - `-word_size`, `-threshold` and `-xdrop_ungap` of psiblast, which PHI-BLAST does not check
///   (`Inputs::phi_pattern`; `protein_options_check::validate_protein_options`), unless the words
///   hold an option of an alignment query, which no pattern goes with;
/// - the alignment of psiblast, whose options the opening parses with a name (`Search::words`).
///
/// What the formats decide there: `-html`, for which the formats up to 4 read the registry files
/// of the formatter (`blastinput::app::html_links`), and the size of the hit list, of which the
/// opening's `-outfmt 0` refuses the least (`report_counts::report_counts_from`: it is empty there
/// only with `-num_descriptions 0 -num_alignments 0`, and then for every format).
fn leave_to_the_calls(commands: &mut Commands) {
    match commands {
        Commands::Blastp(args) => args.html = false,
        Commands::Blastn(args) => args.html = false,
        Commands::Blastx(args) => args.html = false,
        Commands::Tblastx(args) => args.html = false,
        Commands::Tblastn(args) => args.html = false,
        Commands::Psiblast(args) => {
            args.html = false;
            if args.in_msa.take().is_none() {
                args.word_size = None;
                args.threshold = None;
                args.xdrop_ungap = None;
            }
        }
        Commands::Rpsblast(args) => args.html = false,
        Commands::Rpstblastn(args) => args.html = false,
        Commands::Deltablast(args) => args.html = false,
        Commands::Makedb(_) | Commands::Rpsbproc(_) => {
            unreachable!("Program::parse admits the search programs only")
        }
    }
}

/// The key of an argv word: the option name, without a value joined by `=`.
fn key(word: &str) -> &str {
    word.split('=').next().unwrap_or("")
}

/// The option that an argv key names, without its one or two dashes; `None` for a value.
fn option_name(key: &str) -> Option<&str> {
    let name = key.strip_prefix('-')?;
    Some(name.strip_prefix('-').unwrap_or(name))
}

/// Whether an option of `argv` needs psiblast's alignment query (`ALIGNMENT_ARGUMENTS`).
fn names_alignment(argv: &[String]) -> bool {
    argv.iter()
        .any(|word| option_name(key(word)).is_some_and(|name| ALIGNMENT_ARGUMENTS.contains(&name)))
}

/// The parsed arguments of an argv that `validate` checks or a search reads before it knows its
/// inputs: they hold if they hold for one kind of query (`-query`; psiblast's `-in_msa`, which
/// the options of the alignment need) and one kind of subject (`-subject` or `-db`). The error is
/// that of the kind the argv's options name (the alignment's, when it has `-msa_master_idx` or
/// `-ignore_msa_master`), else that of the records.
fn parse_for_some_inputs(program: Program, argv: &[String]) -> Result<Commands, Error> {
    let aligned = names_alignment(argv);
    let records = (QUERY, OsStr::new("query"));
    let alignment = some_alignment();
    let queries = match (program, aligned) {
        (Program::Psiblast, true) => vec![alignment, records],
        (Program::Psiblast, false) => vec![records, alignment],
        _ => vec![records],
    };
    // The parsers of rpsblast and rpstblastn know no `-subject`: its error would hide the argv's
    // own.
    let subject_flags: &[&str] = match program {
        Program::Rpsblast | Program::Rpstblastn => &[DATABASE],
        _ => &[SUBJECT, DATABASE],
    };
    let mut first_error = None;
    for query in queries {
        for &subject_flag in subject_flags {
            let words = call_words(query, Some([subject_flag, "subject"]), None, argv, &[]);
            match parse(program, argv, words, &DiagTarget::Stderr, None) {
                Ok(commands) => return Ok(commands),
                Err(error) => {
                    first_error.get_or_insert(error);
                }
            }
        }
    }
    Err(first_error.expect("at least one kind of inputs"))
}

/// `parse_words` of `words` (`call_words` of the argv `argv`) after the refusal of the options of
/// `argv` that the library API does not take (`file_options`). `validate` and every search
/// (`Search::command`) come here.
fn parse(
    program: Program,
    argv: &[String],
    words: Vec<OsString>,
    target: &DiagTarget,
    checked: Option<Reading>,
) -> Result<Commands, Error> {
    for word in argv {
        let key = key(word);
        if let Some(name) = option_name(key).filter(|name| file_options(program).contains(name)) {
            debug_assert!(STRATEGY_FILES.contains(&name));
            return Err(Error::Argv(format!(
                "{key} is not accepted by the library API: the library API writes no search strategy file"
            ).into()));
        }
    }
    parse_words(program, words, target, checked)
}

/// The words of a call after the program's name: `<query_flag> <query> [<subject_flag> <subject>]
/// [-out=<out>] <argv...> <extra...>` (`query`: `-query` and the query's name, or `-in_pssm` and
/// the PSSM file; `subject`: the subject flag and the subject; `extra`: the words that the call
/// adds after the argv). The `-out` value is one word with its option, so that NCBI's reading of
/// its toolkit's words (`ncbi_environment::preparse`: `-dryrun`, the versions, `--`) takes no file
/// name for one; the words keep the bytes of a name that is not UTF-8, the PSSM file's too.
fn call_words(
    (query_flag, query): (&str, &OsStr),
    subject: Option<[&str; 2]>,
    out: Option<&std::path::Path>,
    argv: &[String],
    extra: &[&str],
) -> Vec<OsString> {
    let subject = subject
        .into_iter()
        .flat_map(|[flag, name]| [OsString::from(flag), OsString::from(name)]);
    let out = out.map(|path| {
        let mut word = OsString::from("-out=");
        word.push(path);
        word
    });
    [OsString::from(query_flag), query.to_os_string()]
        .into_iter()
        .chain(subject)
        .chain(out)
        .chain(argv.iter().map(OsString::from))
        .chain(extra.iter().map(OsString::from))
        .collect()
}

/// Parses `losat <program> <words...>` (`call_words`) with the command line's parser, whose
/// reader takes `checked`, the start's reading of `words` (`None`: it reads them itself).
fn parse_words(
    program: Program,
    words: Vec<OsString>,
    target: &DiagTarget,
    checked: Option<Reading>,
) -> Result<Commands, Error> {
    let cli: Cli = crate::cli::try_parse_with_own_start(
        [OsString::from("losat"), OsString::from(program.name())]
            .into_iter()
            .chain(words),
        target,
        checked,
    )
    .map_err(Error::of_argv)?;
    Ok(cli.command)
}

/// Checks an argv for `program`: the options after the program name, as on the command line
/// (`-evalue 1e-5 -num_threads 4`). Every word goes to the command line's parser, so an
/// option means, and fails, exactly as there; the error is the parser's message.
///
/// The library API sets the inputs and the outputs itself, so `-query`, `-subject`, `-db`,
/// `-in_pssm`, `-in_msa`, `-out` and `-outfmt` are refused (`API_OWNED`; a PSSM query of psiblast
/// and tblastn is given as `Inputs::pssm`, psiblast's alignment query as `Inputs::msa`, whose
/// `-msa_master_idx` and `-ignore_msa_master` are options of the argv). It writes no search strategy file
/// (`-export_search_strategy` is refused, here and by every search). psiblast's and deltablast's
/// PSSM files (`-out_pssm`, `-out_ascii_pssm`, with `-save_pssm_after_last_round` and
/// `-save_each_pssm`) are written by every search where the command line writes them, with its
/// names. The checks of the options that the command line makes before it searches (ranges,
/// scoring, the hit list size of each format) come with `run` and `run_collect`, which know the
/// formats and the inputs, and report them with the command line's messages.
pub fn validate(program: Program, argv: &[&str]) -> Result<Search, Error> {
    for word in argv {
        let key = key(word);
        let Some(name) = option_name(key) else {
            continue;
        };
        // `-in_pssm` is psiblast's and tblastn's input (`Inputs::pssm`); the other programs' parser
        // knows no such option.
        if name == "in_pssm" {
            if !matches!(program, Program::Psiblast | Program::Tblastn) {
                continue;
            }
            return Err(Error::Argv(format!(
                "{key} is not accepted by the library API: a PSSM query is given as the inputs (Inputs::pssm)"
            ).into()));
        }
        // `-in_msa` is the command line's alternative to a query (psiblast's alignment, series PS
        // item PS6), given as the inputs (`Inputs::msa`); the other programs' parser knows no
        // such option.
        if alignment_owned(program).contains(&name) {
            return Err(Error::Argv(format!(
                "{key} is not accepted by the library API: a query alignment is given as the inputs (Inputs::msa)"
            ).into()));
        }
        if pattern_owned(program).contains(&name) {
            return Err(Error::Argv(format!(
                "{key} is not accepted by the library API: a PHI-BLAST pattern is given as the inputs (Inputs::phi_pattern)"
            ).into()));
        }
        if name == "import_search_strategy" {
            return Err(Error::Argv(format!(
                "{key} is not accepted by the library API: a search strategy is given as bytes (Search::read_strategy, Inputs::strategy)"
            ).into()));
        }
        if API_OWNED.contains(&name) {
            return Err(Error::Argv(format!(
                "{key} is not accepted by the library API: the inputs are given as records and the outputs as formats"
            ).into()));
        }
    }
    let argv: Vec<String> = argv.iter().map(|word| word.to_string()).collect();
    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:2377-2381
    // An argv is checked before the inputs are known: it holds if it holds for one kind of
    // query and subject, and the search parses it again for the kind it has (`Search::command`).
    parse_for_some_inputs(program, &argv)?;
    Ok(Search {
        program,
        argv,
        out: None,
    })
}

#[cfg(test)]
#[path = "search_tests.rs"]
mod tests;
