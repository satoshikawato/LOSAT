//! `-import_search_strategy <file>`: what NCBI's `RecoverSearchStrategy` and
//! `s_ImportSearchStrategy` make of a strategy file before the running program takes it as its
//! own options and inputs (`SetOptionsForSavedStrategy`): [`apply`], the one import of the
//! command line, the library API and LOSAT Web, over each program's table of the strategy's
//! setters ([`StrategyArgs`]).
//!
//! The file is read as `ExtractBlast4Request` reads it: first as a
//! `Blast4-get-search-strategy-reply`, then, from the start of the input, as a `Blast4-request`;
//! a serial error of either read is NCBI's error that the strategy cannot be read
//! (`failed_to_read`). The options are the strategy's (`read::options::import_request`); the
//! queries are the FASTA text NCBI writes and reads back (`read::queries`), handed to the program
//! as an unnamed temporary file (NCBI's `CTmpFile`, [`StrategyText`]); the subject is the
//! strategy's database or its Bioseqs.
//!
//! LOSAT refuses, as not yet ported, what it has no reader for: binary ASN.1 and XML strategies,
//! `seq-loc-list` queries and subjects, PSSM queries in the programs that take them, and GI lists.
//!
//! NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:532-628
//! NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:3800-3837
//! NCBI reference (598d8ae6): c++/src/algo/blast/api/remote_blast.cpp:2257-2331

use std::io::{Read as IoRead, Seek};
use std::path::Path;

use anyhow::Result;

use super::options::{import_request, EProgram, ImportedOptions, SeqRange, Setter};
use super::queries::{render_queries, RenderError, Rendered, Text};
use super::request::{Queries, Request, Subject};
use super::Stop as RequestStop;
use crate::blastinput::app::Program;
use crate::blastinput::fasta_reader::believed::StrategySubjects;
use crate::cli::{Commands, NativeError};
use crate::ncbi_exception::NcbiException;
use crate::report::archive::options::{Param, ParamValue, RemoteOptions};
use crate::report::serial::asn_input::Names;
use crate::report::serial::asn_types::read::{Built, ReadError};
use crate::report::serial::asn_types::stream::{guess_encoding, Encoding, GuessStop};
use crate::report::serial::asn_types::table::named;
use crate::report::serial::asn_types::view::V;
use crate::report::serial::asn_types::Value;

/// What the running program's command line says before the strategy is read.
pub(crate) struct Command<'a> {
    /// `-import_search_strategy`'s value (`-`: the standard input).
    pub(crate) path: &'a Path,
    /// Where the strategy's bytes come from.
    pub(crate) source: Source<'a>,
    /// The running program's name in LOSAT's refusals (`BLASTN`, ...).
    pub(crate) program: &'static str,
    /// `override_query`: `-query` has a value other than `-`.
    pub(crate) override_query: bool,
    /// `override_subject` (`CBlastDatabaseArgs::HasBeenSet`): `-db` or `-subject` given.
    pub(crate) override_subject: bool,
    /// `-use_index` given with a value other than its default (false).
    pub(crate) use_index_set: bool,
}

/// Where an import reads the strategy that `-import_search_strategy` names.
#[derive(Clone, Copy)]
pub(crate) enum Source<'a> {
    /// The command line's file of that name (`-`: the standard input).
    File,
    /// The bytes that a caller holds under that name (the library API and LOSAT Web, which have
    /// no file to name).
    Bytes(&'a [u8]),
    /// A caller that holds no file under that name (LOSAT Web's name that is not registered): the
    /// command line's file that is not accessible.
    Missing,
}

/// The strategy's subject when the command line does not override it.
pub(crate) enum ImportedSubject {
    /// `s_ImportDatabase`: the database name as stored.
    Database(String),
    /// `s_ImportSubjects`: the Bioseqs, each searched whole.
    Sequences(Vec<Value>),
}

/// What the import hands to the running program.
pub(crate) struct Imported {
    /// `CImportStrategy`'s options (the builder's setters, the database filters, the query
    /// range and PSI-BLAST's iteration count).
    pub(crate) options: ImportedOptions,
    /// The queries as NCBI's temporary FASTA file, `None` when `-query` overrides them.
    pub(crate) queries: Option<Rendered>,
    /// The subject, `None` when `-db` or `-subject` overrides it.
    pub(crate) subject: Option<ImportedSubject>,
    /// The warnings posted so far, in order (the text after `Warning: [<program>] `).
    pub(crate) warnings: Vec<String>,
    /// Whether the FASTA texts of the queries and subjects go to temporary files as they are
    /// written (a command line, which names the strategy's file), or are held whole for a caller
    /// that gave the strategy's bytes ([`strategy_text`]).
    pub(crate) to_files: bool,
}

impl Imported {
    /// The strategy's program (`m_OptsHandle->GetOptions().GetProgramType()` and the task).
    pub(crate) fn program(&self) -> EProgram {
        self.options.options.program
    }

    // NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:594-598
    /// `GetQueryRange()`, `None` when it is empty or `-query` overrides the queries (the import
    /// sets the range only with the strategy's queries).
    pub(crate) fn query_range(&self) -> Option<SeqRange> {
        let range = self.options.options.query_range;
        (self.queries.is_some() && range != SeqRange::EMPTY).then_some(range)
    }
}

/// The databases and files that a strategy names and that the run of its import then opens, which
/// its command line does not name (line RG-F item F2f): the input set of LOSAT's refusal of a
/// `-logfile` that names a file the run reads (`report::log_inputs`, line WQA D23), which NCBI's
/// application opens before it reads the strategy. The names are the strategy's whether the
/// import then takes them or refuses the strategy: the file of `-logfile` is open by then, and the
/// posts of a failed import go into it.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct StrategyReads {
    /// The strategy's database (`s_ImportDatabase`), when the command line names neither `-db`
    /// nor `-subject`: the running program's `-db`.
    pub database: Option<String>,
    /// The type that the database is opened as: that of the subjects of the strategy's program
    /// (`EProgram::subject_is_nucleotide`), not of the running one's (blastx running a TBLASTX
    /// strategy opens a nucleotide database).
    pub database_type: crate::seqdb::SeqType,
    /// Whether the strategy's program is BLASTN's (blastn, megablast, dc-megablast: a task that
    /// BLASTN runs, whose database may be searched with its MegaBLAST index).
    pub blastn_task: bool,
    /// The repeat filter's database (`RepeatFiltering`, `RepeatFilteringDB`, a `FilterString`'s
    /// `R`), BLASTN's `-filtering_db`: a nucleotide database.
    pub filtering_db: Option<String>,
    /// The window masker's taxid (`WindowMaskerTaxId`, a `FilterString`'s `W -t`), BLASTN's
    /// `-window_masker_taxid` (0 masks nothing), where no database is named.
    pub window_masker_taxid: Option<i32>,
    /// The window masker's database (a `FilterString`'s `W -d`), BLASTN's `-window_masker_db`,
    /// which the run reads in the place of the taxid's counts.
    pub window_masker_db: Option<String>,
    /// The MegaBLAST index that the strategy forces (`ForceMbIndex` with `MbIndexName`), which
    /// BLASTN opens as the database of that name (a new-style index) or the old-style index
    /// files of the name, unless the command line names its own (`MbIndexRequest::run_index`).
    pub mb_index: Option<String>,
    /// Whether the strategy sets a discontiguous template (`MbTemplateType` or
    /// `MbTemplateLength`), with which BLASTN's run reads no MegaBLAST index: the search with both
    /// looks for none (`blast_engine::mb_index::megablast_index`), and the import refuses one
    /// alone before the search. The import drops the command line's template.
    pub template: bool,
}

impl StrategyReads {
    // NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:565-579
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_options_builder.cpp:239-241
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_options_cxx.cpp:1042-1051
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_options_local_priv.hpp:695-730
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_options_local_priv.hpp:971-998
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_objmgr_tools.cpp:190-224
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/winmask_filter.cpp:216-226
    /// The names of the strategy whose options are `options` and whose subject is the database
    /// `database` (`None`: its subjects are Bioseqs, or the command line overrides them): the
    /// setters read as the run's local options take them, in their order (`Collected::take`: the
    /// last repeat filter setter and the forced index; `WindowMaskerTaxId`; a `FilterString`,
    /// which clears the filters and sets those of the string, `filter_string`'s reading, as
    /// `RemoteOptions` reads it), the database's type that of the options' program type. The
    /// repeat filter and the window masker read their files only for a query that is nucleotide
    /// and not translated (`CBlastQuerySourceOM`), the window masker its database in the place of
    /// its taxid's counts.
    pub(crate) fn of(database: Option<&str>, options: &ImportedOptions) -> Self {
        use crate::report::archive::filter_string::{
            filtering_options_from_string, WindowMaskerFilter,
        };
        let program = options.options.program;
        let mut collected = Collected::default();
        let mut window_masker: Option<WindowMaskerFilter> = None;
        for setter in &options.options.setters {
            match setter {
                Setter::WindowMaskerTaxId(taxid) => {
                    window_masker.get_or_insert_default().taxid = *taxid;
                }
                Setter::FilterString(text) => {
                    let blastn = program.blastn_or_mapping();
                    let local =
                        filtering_options_from_string(text.as_bytes(), blastn).unwrap_or_default();
                    collected.repeat = Some(
                        local
                            .repeat_db
                            .filter(|_| blastn)
                            .map(|name| String::from_utf8_lossy(&name).into_owned()),
                    );
                    window_masker = Some(local.window_masker.unwrap_or_default());
                }
                other => {
                    collected.take(other);
                }
            }
        }
        let filters_query = program.query_is_nucleotide() && !program.query_is_translated();
        let window_masker = window_masker.filter(|_| filters_query);
        let window_masker_db = window_masker
            .as_ref()
            .and_then(|masker| masker.database.as_deref())
            .map(|name| String::from_utf8_lossy(name).into_owned());
        Self {
            database: database.map(str::to_string),
            database_type: if program.subject_is_nucleotide() {
                crate::seqdb::SeqType::Nucleotide
            } else {
                crate::seqdb::SeqType::Protein
            },
            blastn_task: matches!(
                program,
                EProgram::Blastn | EProgram::Megablast | EProgram::DiscMegablast
            ),
            filtering_db: collected.repeat.flatten().filter(|_| filters_query),
            window_masker_taxid: window_masker
                .filter(|masker| masker.database.is_none())
                .map(|masker| masker.taxid),
            window_masker_db,
            template: collected.template_type.is_some() || collected.template_length.is_some(),
            mb_index: collected.index,
        }
    }
}

// NCBI reference (598d8ae6): c++/src/corelib/ncbiapp.cpp:843-879
// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:606-628
/// The names that the strategy read from `input` makes the run of `program` (NCBI's name of the
/// running application) open ([`StrategyReads`]), read as the import reads the strategy
/// (`extract_request`, the request, its options) but without the import's queries, subjects and
/// posts, and with `override_subject` where the command line gives `-db` or `-subject`
/// (`CBlastDatabaseArgs::HasBeenSet`). NCBI's application opens the file of `-logfile` before its
/// `Run` reads the strategy, so LOSAT reads the names before the file is opened. `None` for a
/// program whose command line does not import strategies ([`imports_strategies`]) and where the
/// input does not read as a strategy whose options are built: the import then fails with its own
/// error, which this reading neither writes nor changes.
pub(crate) fn strategy_reads<R: IoRead + Seek>(
    program: &str,
    input: R,
    override_subject: bool,
) -> Option<StrategyReads> {
    if !imports_strategies(program) {
        return None;
    }
    let request = Request::from_strategy(extract_request(input, "").ok()?).ok()?;
    let options = import_request(&request).ok()?;
    let database = match (&request.subject, override_subject) {
        (Subject::Database(name), false) => Some(String::from_utf8_lossy(name).into_owned()),
        _ => None,
    };
    Some(StrategyReads::of(database.as_deref(), &options))
}

/// `s_ImportSearchStrategy`'s `CInputException` for a file that does not read as a request
/// (its message in LOSAT's words is NCBI's).
fn failed_to_read() -> anyhow::Error {
    crate::blastinput::app::options_error("Failed to read search strategy")
}

/// LOSAT's refusal of a part of a strategy that it does not read yet.
fn unported(what: &str, program: &str) -> anyhow::Error {
    anyhow::anyhow!("{what} is not supported by LOSAT's {program}")
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.hpp:167-267
/// What `CATCH_ALL` reports of an exception the import throws.
fn caught(exception: &NcbiException) -> anyhow::Error {
    NativeError::exception(exception).into()
}

/// The error of a read of `ExtractBlast4Request`'s second attempt: a `CSerialException` is the
/// import's read failure (`failed_to_read`); any other exception leaves the import for
/// `CATCH_ALL`.
fn read_error(error: ReadError, program: &str) -> anyhow::Error {
    match error {
        ReadError::Serial(_) => failed_to_read(),
        ReadError::Exception(exception) => caught(&exception),
        // `CEofException` is a `CIOException` other than `eFlush`: `CATCH_ALL` ends the run
        // without a post and with its status, 0.
        ReadError::Eof => NativeError::silent_end().into(),
        ReadError::Std(what) => NativeError::std_exception(what).into(),
        ReadError::OutOfMemory => NativeError::out_of_memory().into(),
        ReadError::Unsupported(what) => unported(&what, program),
    }
}

/// The guess's answer for one read of `ExtractBlast4Request`: `Ok(true)` for text, `Ok(false)`
/// for an input that NCBI's switch does not read (`default`), LOSAT's refusal for binary ASN.1
/// and XML.
fn text_encoding(encoding: &Result<Encoding, GuessStop>, program: &str) -> Result<bool> {
    match encoding {
        Ok(Encoding::Text) => Ok(true),
        Ok(Encoding::Other) => Ok(false),
        Ok(Encoding::Binary) => Err(unported("a search strategy in binary ASN.1", program)),
        Ok(Encoding::Xml) => Err(unported("a search strategy in XML", program)),
        Err(GuessStop::Exception(exception)) => Err(caught(exception)),
        Err(GuessStop::Undecided(detail)) => Err(unported(
            &format!("a search strategy file whose format NCBI's format guess decides by reading memory past it ({detail})"),
            program,
        )),
    }
}

/// The posts of NCBI's reader: LOSAT refuses a strategy on which the reader posts, as it does
/// not write those posts in the import's order yet.
fn no_posts(posts: &[crate::report::serial::asn_types::Post], program: &str) -> Result<()> {
    if posts.is_empty() {
        Ok(())
    } else {
        Err(unported(
            "a search strategy whose reading posts messages",
            program,
        ))
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/remote_blast.cpp:2258-2273
// NCBI reference (598d8ae6): c++/src/algo/blast/api/remote_blast.cpp:2295-2309
/// `ExtractBlast4Request` of the input stream: the request of a strategy file, the reply type first.
/// Both attempts read with the one registry of classes of NCBI's process (`Built`): what the
/// first attempt built is there for the second.
fn extract_request<R: IoRead + Seek>(input: R, program: &str) -> Result<Value> {
    let mut built = Built::starting(Names::STRATEGY.start);
    let guessed = guess_encoding(input);
    // The first attempt: its exceptions are caught, and the guess of an input that is not read
    // here is a failed attempt too.
    let first = match guessed.encoding {
        Ok(Encoding::Text) => {
            let mut stream = guessed.into_text(Names::STRATEGY, &mut built);
            let (read, posts) = stream.read_object(named::BLAST4_GET_SEARCH_STRATEGY_REPLY);
            match read {
                Ok(value) => {
                    no_posts(&posts, program)?;
                    return Ok(value);
                }
                Err(_) => stream.rewind(),
            }
        }
        // Both types are a SEQUENCE (`Blast4-get-search-strategy-reply ::= Blast4-request`): a
        // binary stream whose first byte is not its tag (0x30) fails both reads, and NCBI's
        // `s_ImportSearchStrategy` reports its read failure (`failed_to_read`; a text file with a
        // byte order mark is guessed binary).
        Ok(Encoding::Binary) => {
            let (taken, _) = guessed.into_parts();
            if taken.first() != Some(&0x30) {
                return Err(failed_to_read());
            }
            return Err(unported("a search strategy in binary ASN.1", program));
        }
        Ok(Encoding::Xml) => {
            text_encoding(&guessed.encoding, program)?;
            unreachable!("binary and XML strategies are refused")
        }
        Ok(Encoding::Other) | Err(GuessStop::Exception(_)) => {
            let (_, mut input) = guessed.into_parts();
            input.seek(std::io::SeekFrom::Start(0)).map(|_| input)
        }
        Err(GuessStop::Undecided(_)) => {
            text_encoding(&guessed.encoding, program)?;
            unreachable!("an undecided guess is refused")
        }
    };
    // `seekg` back to the start of an input that cannot seek (a pipe) fails its stream: NCBI's second guess
    // reads nothing and its `default` throws.
    let input = first.map_err(|_| failed_to_read())?;
    let guessed = guess_encoding(input);
    if !text_encoding(&guessed.encoding, program)? {
        // NCBI's switch over the guessed format throws a serial exception for a format it does
        // not read, which the import reports as its read failure.
        return Err(failed_to_read());
    }
    let mut stream = guessed.into_text(Names::STRATEGY, &mut built);
    let (read, posts) = stream.read_object(named::BLAST4_REQUEST);
    no_posts(&posts, program)?;
    read.map_err(|error| read_error(error, program))
}

/// `GetImportSearchStrategyStream`: the file (`AsInputFile()`; `-` is the standard input), or
/// the argument layer's error for a file that cannot be opened.
fn open_strategy(path: &Path, program: &str) -> Result<crate::blastinput::input_files::InputFile> {
    if path.as_os_str() == "-" {
        return crate::blastinput::input_files::open_input(path, "import_search_strategy", program);
    }
    std::fs::File::open(path)
        .map(crate::blastinput::input_files::InputFile::from)
        .map_err(|_| crate::cli::inaccessible("import_search_strategy", path))
}

/// `Blast_ProgramNameFromType` of the options' program type (blast_program.c), for the PSSM
/// error of `s_ImportPssm`.
fn program_type_name(program: EProgram) -> &'static str {
    match program {
        EProgram::Blastn
        | EProgram::Megablast
        | EProgram::DiscMegablast
        | EProgram::VecScreen
        | EProgram::Mapper => "blastn",
        EProgram::PhiBlastp | EProgram::Blastp | EProgram::DeltaBlast => "blastp",
        EProgram::PhiBlastn => "phiblastn",
        other => other.task_name(),
    }
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:543-549
// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:565-599
/// `RecoverSearchStrategy` up to `SetOptionsForSavedStrategy`: the strategy's options, queries
/// and subject, and the warnings posted on the way. An error comes after the warnings posted
/// before it, which the caller writes first ([`Imported::warnings`] of the error's
/// [`ImportFailure`]).
pub(crate) fn recover(command: &Command<'_>) -> std::result::Result<Imported, ImportFailure> {
    let mut warnings = Vec::new();
    let fail = |warnings: &Vec<String>, error: anyhow::Error| ImportFailure {
        warnings: warnings.clone(),
        error,
    };
    if command.use_index_set {
        warnings.push("Overriding megablast BLAST DB indexed options in saved strategy".into());
    }
    let program = command.program;
    let to_files = matches!(command.source, Source::File);
    let value = match command.source {
        Source::Bytes(bytes) => extract_request(std::io::Cursor::new(bytes), program),
        Source::File => {
            open_strategy(command.path, program).and_then(|input| extract_request(input, program))
        }
        Source::Missing => Err(crate::cli::inaccessible(
            "import_search_strategy",
            command.path,
        )),
    }
    .map_err(|e| fail(&warnings, e))?;
    let request = Request::from_strategy(value).map_err(|stop| {
        let error = match stop {
            RequestStop::Exception(exception) => caught(&exception),
            RequestStop::NullElement => unported(
                "a search strategy with an element stated as NULL in a list",
                program,
            ),
            other => unreachable!("not a stop of the strategy's import: {other:?}"),
        };
        fail(&warnings, error)
    })?;
    let options = import_request(&request).map_err(|e| fail(&warnings, caught(&e)))?;
    let subject = if command.override_subject {
        warnings.push("Overriding database/subject in saved strategy".into());
        None
    } else {
        Some(import_subject(request.subject, &options, program).map_err(|e| fail(&warnings, e))?)
    };
    let queries = if command.override_query {
        warnings.push("Overriding query in saved strategy".into());
        None
    } else {
        Some(
            import_queries(&request.queries, &options, program, to_files)
                .map_err(|e| fail(&warnings, e))?,
        )
    };
    Ok(Imported {
        options,
        queries,
        subject,
        warnings,
        to_files,
    })
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:395-439
/// Where the FASTA text of the strategy's queries or subjects (`role`: `query`, `subject`) is
/// written: a command line's unnamed temporary file (`to_files`; NCBI writes the queries to a
/// temporary file at the import), else memory.
fn strategy_text(to_files: bool, role: &str) -> Result<Text> {
    Ok(if to_files {
        Text::file(crate::blastinput::input_files::temporary_output(role)?)
    } else {
        Text::held()
    })
}

/// The error of a rendering of the strategy's queries or subjects for `program`.
fn render_error(error: RenderError, program: &str) -> anyhow::Error {
    match error {
        RenderError::Exception(exception) => caught(&exception),
        RenderError::Unsupported(part) => unported(&part, program),
        RenderError::Write(error) => error.into(),
    }
}

/// An import that failed, after the warnings it posted.
pub(crate) struct ImportFailure {
    pub(crate) warnings: Vec<String>,
    pub(crate) error: anyhow::Error,
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:452-465
// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:468-496
// NCBI reference (598d8ae6): c++/src/algo/blast/api/uniform_search.cpp:98-131
/// `s_ImportDatabase` and `s_ImportSubjects`: the strategy's subject. `s_ImportDatabase` gives
/// the database the strategy's positive list, then its negative list, each when the strategy has
/// it, empty or not: with both, the second throws (`two_id_lists_error`), before the queries'
/// import posts `Overriding query in saved strategy` (probe `*.both*.q` of line WPUB item SDL6).
fn import_subject(
    subject: Subject,
    options: &ImportedOptions,
    program: &str,
) -> Result<ImportedSubject> {
    match subject {
        Subject::Database(name) => {
            let built = &options.options;
            if let Some(limit) = &built.entrez_query {
                return Err(NativeError::std_exception(&format!(
                    "Entrez query '{limit}' will not be processed locally.\nPlease use the -remote option."
                ))
                .into());
            }
            if built.gi_list.is_some() || built.negative_gi_list.is_some() {
                return Err(unported("a search strategy with a GI list", program));
            }
            if built.taxid_list.is_some() && built.negative_taxid_list.is_some() {
                return Err(crate::algorithm::common::database::two_id_lists_error());
            }
            Ok(ImportedSubject::Database(
                String::from_utf8_lossy(&name).into_owned(),
            ))
        }
        Subject::Sequences(bioseqs) => Ok(ImportedSubject::Sequences(bioseqs)),
        Subject::SeqLocList => Err(unported(
            "a search strategy whose subject is a list of sequence locations",
            program,
        )),
    }
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:372-392
/// `s_ImportPssm` and `s_ImportQueries`: the queries as the text of NCBI's temporary FASTA file
/// (`ImportRun::queries_input` makes the file where a run reads one).
fn import_queries(
    queries: &Queries,
    options: &ImportedOptions,
    program: &str,
    to_files: bool,
) -> Result<Rendered> {
    match queries {
        Queries::Pssm(_) => {
            if matches!(program, "BLASTN" | "BLASTP" | "BLASTX" | "TBLASTX") {
                Err(crate::blastinput::app::engine_error(format!(
                    "PSSM found in saved strategy, but not supported for {}",
                    program_type_name(options.options.program)
                )))
            } else {
                Err(unported("a search strategy whose query is a PSSM", program))
            }
        }
        Queries::SeqLocList(_) => Err(unported(
            "a search strategy whose queries are a list of sequence locations",
            program,
        )),
        Queries::BioseqSet(set) => render_queries(
            V::new(named::BIOSEQ_SET, set),
            strategy_text(to_files, "query")?,
        )
        .map_err(|error| render_error(error, program)),
    }
}

// NCBI reference (598d8ae6): c++/src/corelib/ncbiargs.cpp:983-986
/// The arguments of the running program's command line as NCBI's `CArgs` holds them: every
/// argument given, with its text, and every argument with a default that is not given, with the
/// default's text.
pub(crate) struct NcbiArguments {
    /// `(name, text)`, in `CArgs::GetAll`'s order (by name, as the descriptions compare their
    /// names).
    all: Vec<(String, String)>,
}

impl NcbiArguments {
    /// The arguments of `program` (NCBI's name, `blastn` ...) given as `given` (name and text, a
    /// flag's text empty), over the defaults of NCBI's argument descriptions (the tables of the
    /// program's `-xmlhelp` XML, `ncbi_app::args::arguments`).
    pub(crate) fn new(program: &str, given: &[(String, String)]) -> Self {
        let mut all: std::collections::BTreeMap<String, String> =
            crate::ncbi_app::args::arguments(program)
                .into_iter()
                .flat_map(crate::ncbi_app::args::Arguments::defaults)
                .map(|(name, text)| (name.to_string(), text.to_string()))
                .collect();
        for (name, text) in given {
            all.insert(name.clone(), text.clone());
        }
        Self {
            all: all.into_iter().collect(),
        }
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:3698-3726
/// `can_override` of `x_IssueWarningsForIgnoredOptions`.
const CAN_OVERRIDE: &[&str] = &[
    "query",
    "query_loc",
    "subject",
    "subject_loc",
    "lcase_masking",
    "db",
    "dbsize",
    "entrez_query",
    "db_soft_mask",
    "db_hard_mask",
    "use_index",
    "index_name",
    "strand",
    "parse_deflines",
    "out",
    "outfmt",
    "num_descriptions",
    "num_alignments",
    "max_target_seqs",
    "remote",
    "num_threads",
    "import_search_strategy",
    "remote_verbose",
    "verbose",
];

// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:3728-3773
/// `has_defaults` of `x_IssueWarningsForIgnoredOptions` for the strategy's program and task
/// (cmdline_flags.cpp: `kDfltArgCompBasedStats` `2`, `...Delta` `1`, `kDfltArgNoFiltering` `no`,
/// `kDfltArgSegFiltering` `12 2.2 2.5`, `kDfltArgDustFiltering` `20 64 1`, the lookup-table
/// masking `false`/`true`, `kDfltArgOldStyleIndex` `true`, `kDfltArgMaskLevel` `-1`,
/// `kDfltOffDiagonalRange` and `kDfltArgMaxIntronLength` 0, `kDfltArgPSINumIterations` 1;
/// `BLAST_EXPECT_VALUE` 10, the gap triggers 22 and 27, `BLAST_GENETIC_CODE` 1,
/// `PSI_PSEUDO_COUNT_CONST` 0 and `PSI_INCLUSION_ETHRESH` 0.002 as `NStr`'s texts).
fn has_default(name: &str, program: EProgram, task: &str) -> Option<&'static str> {
    let protein = !program.query_is_nucleotide();
    Some(match name {
        "comp_based_stats" => {
            if matches!(program, EProgram::RpsBlast | EProgram::RpsTblastn) {
                "1"
            } else {
                "2"
            }
        }
        "evalue" => "10",
        "old_style_index" => "true",
        "seg" if protein => {
            if task.contains("blastp") || task.contains("psiblast") {
                "no"
            } else {
                "12 2.2 2.5"
            }
        }
        "dust" if !protein => "20 64 1",
        "soft_masking" => {
            if protein {
                "false"
            } else {
                "true"
            }
        }
        "gap_trigger" => {
            if protein {
                "22"
            } else {
                "27"
            }
        }
        "off_diagonal_range" => "0",
        "mask_level" => "-1",
        "max_intron_length" => "0",
        "query_gencode" | "db_gencode" => "1",
        "pseudocount" => "0",
        "inclusion_ethresh" => "0.002",
        "num_iterations" => "1",
        _ => return None,
    })
}

// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:3775-3797
/// `x_IssueWarningsForIgnoredOptions`: the warnings (text after `Warning: [<program>] `) for the
/// arguments of the command line that the strategy's options replace, given the strategy's
/// program and task.
pub(crate) fn ignored_option_warnings(
    arguments: &NcbiArguments,
    program: EProgram,
    task: &str,
) -> Vec<String> {
    let mut warnings = Vec::new();
    for (name, text) in &arguments.all {
        let warning = format!("{name} cannot be overridden when using a search strategy");
        let default = if name == "task" {
            Some(task)
        } else {
            has_default(name, program, task)
        };
        if let Some(default) = default {
            if default == text {
                continue;
            }
            if name == "task" && text == "megablast" {
                continue;
            }
            warnings.push(warning.clone());
        }
        if !CAN_OVERRIDE.contains(&name.as_str()) {
            warnings.push(warning);
        }
    }
    warnings
}

// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:303-307
/// What a run that imports a strategy carries into the program's own flow (each program's
/// `import` field): the texts that stand for its query and subject inputs, and the warnings that
/// NCBI posts during the import.
#[derive(Clone, Debug)]
pub(crate) struct ImportRun {
    /// The strategy's queries (the text of NCBI's temporary FASTA file), read in place of
    /// `-query` (`open_query`).
    pub(crate) queries: Option<std::sync::Arc<StrategyText>>,
    /// The strategy's subject Bioseqs as FASTA text (`queries::render_subjects`), read in place
    /// of `-subject` and named in no report (`User specified sequence set.`).
    pub(crate) subjects: Option<std::sync::Arc<StrategyText>>,
    /// The ids of these subjects, which their reader takes beside the text (`subject_source`);
    /// none where it reads the text as any `-subject` file: each subject's one id is the
    /// `Subject_N` that the reader gives it, and the run has no `-parse_deflines`.
    pub(crate) subject_ids: Option<std::sync::Arc<StrategySubjects>>,
    /// The strategy's subject Bioseqs as read, for the archive's request
    /// (`archive::ArchiveRequest::subjects`), where the run may write one (`import_into`).
    pub(crate) subject_bioseqs: Option<std::sync::Arc<Vec<Value>>>,
    /// `RecoverSearchStrategy`'s warnings, posted before the program's own.
    pub(crate) warnings: Vec<String>,
    /// `x_IssueWarningsForIgnoredOptions`' warnings, posted after the formatting handler's.
    pub(crate) option_warnings: Vec<String>,
    /// The running application (`Start::app`): the program of the command line, the library call
    /// or the Web run, also when it runs another program's strategy. Everything that NCBI does
    /// as the application (the diagnostics' prefix, the formatting handler and its checks, the
    /// pairwise report's formatter) reads this, never the strategy's program; what the strategy's
    /// options decide (the search, the XML and JSON reference) reads the options.
    pub(crate) app: Program,
    /// The effective search space is the strategy's `EffectiveSearchSpace`, which does not set
    /// `OLD_FSC` in the environment as the command line's `-searchsp` does.
    pub(crate) searchsp_from_strategy: bool,
    /// blastn's MegaBLAST database index of the import (`import_into`): the strategy's
    /// (`ForceMbIndex` with its name, a new-style index), or the one that the command line's
    /// `-use_index true` names over it; the name and whether the index is old-style.
    pub(crate) mb_index: Option<(Vec<u8>, bool)>,
    /// The command line's `-use_index true` names no index: NCBI's error of the index arguments,
    /// raised at their place among the handlers (`after_database`).
    pub(crate) index_without_name: bool,
    /// The strategy's query range (`Start::query_range`), which the program's query options
    /// take in place of `-query_loc`'s.
    pub(crate) query_range: Option<crate::blastinput::seq_range::SequenceRange>,
    /// The remote options of the handle that the strategy's options build (the factory's handle
    /// of its program, then what each setter records, in the file's order:
    /// `options::RemoteOptions::built`): the archive's options (`options::OptionInputs::imported`).
    pub(crate) recorded: Vec<crate::report::archive::options::Param>,
    /// The databases and files that the strategy makes the run open (the library API's input set
    /// of `-logfile`'s refusal, `report::log_inputs`).
    pub(crate) reads: StrategyReads,
}

impl ImportRun {
    /// The archive's inputs of the import `import` (`OptionInputs`): the options that the strategy
    /// recorded, the Bioseqs of its subjects as read, and the running application, which names the
    /// request. The one place that fills them, for the five programs; none without an import.
    pub(crate) fn fill_archive_inputs(
        import: Option<&ImportRun>,
        inputs: &mut crate::report::archive::options::OptionInputs,
    ) {
        inputs.imported = import.map(|run| run.recorded.clone());
        inputs.imported_subjects = import.and_then(|run| run.subject_bioseqs.clone());
        inputs.application = import.map(|run| run.app.ncbi_name());
    }

    // NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:354-367
    /// Whether `-subject` records of the run have ids of their own: with `-parse_deflines`
    /// (`parse_deflines`, which alone decides how the queries are read), or where a subject Bioseq
    /// of the strategy (`import`) has another id than the reader's, as NCBI searches each Bioseq
    /// under its own.
    pub(crate) fn subject_ids_read(import: Option<&ImportRun>, parse_deflines: bool) -> bool {
        parse_deflines || import.is_some_and(|run| run.subject_ids.is_some())
    }

    /// Whether a mask goes to the rows of every sequence whose Seq-id matches its own
    /// (`seqid::relation::row_matches`), as in NCBI BLAST+: not where the queries have the ids
    /// `Query_N` of the reader (no `-parse_deflines`) and the subjects are a strategy's with ids of
    /// their own (`subject_ids_read`), of which one may be `Query_N` too
    /// (`PD-LOSAT-NCBI-DEFECTS.d/2767.md`).
    pub(crate) fn rows_match_by_id(subject_ids_read: bool, parse_deflines: bool) -> bool {
        parse_deflines || !subject_ids_read
    }

    /// The reader `config` of the run's `-subject` records: for a strategy's (`import`), which are
    /// Bioseqs (`ReaderConfig::of_bioseqs`), without the ids of their lines, as the ids come beside
    /// the text (`subject_source`); else with `-parse_deflines` or without it (`parse_deflines`).
    pub(crate) fn subject_config(
        import: Option<&ImportRun>,
        parse_deflines: bool,
        config: crate::blastinput::fasta_reader::ReaderConfig,
    ) -> crate::blastinput::fasta_reader::ReaderConfig {
        let of_strategy = import.is_some_and(|run| run.subjects.is_some());
        config
            .with_parse_deflines(parse_deflines && !of_strategy)
            .with_of_bioseqs(of_strategy)
    }

    /// The source of the run's `-subject` records, which `open` opens with the reader that it gets
    /// (`config` as `subject_config` makes it); a strategy's records get their ids
    /// (`subject_ids`). The one place where a run opens its subjects.
    pub(crate) fn subject_source<R: std::io::Read, G: crate::blastinput::fasta_reader::Growth>(
        import: Option<&ImportRun>,
        parse_deflines: bool,
        config: crate::blastinput::fasta_reader::ReaderConfig,
        open: impl FnOnce(
            crate::blastinput::fasta_reader::ReaderConfig,
        ) -> crate::blastinput::fasta_reader::FastaInputSource<R, G>,
    ) -> crate::blastinput::fasta_reader::FastaInputSource<R, G> {
        let mut source = open(Self::subject_config(import, parse_deflines, config));
        source.set_strategy_subjects(import.and_then(|run| run.subject_ids.clone()));
        source
    }

    /// The query range of a search of the import `import` and the argument `query_loc`
    /// (`-query_loc`): the strategy's, which stands for `-query_loc`'s (`import::apply`), else
    /// `-query_loc`'s; `None` for a value that does not parse, which stops the search before it
    /// reads a query batch.
    pub(crate) fn query_range_of(
        import: Option<&ImportRun>,
        query_loc: Option<&std::ffi::OsStr>,
    ) -> Option<crate::blastinput::seq_range::SequenceRange> {
        use crate::blastinput::seq_range::{parse_optional_range, RangeRole};
        import.and_then(|import| import.query_range).or_else(|| {
            parse_optional_range(query_loc, RangeRole::Query)
                .ok()
                .flatten()
        })
    }

    /// `RecoverSearchStrategy`'s warnings as the running program posts them.
    pub(crate) fn warning_lines(&self) -> Vec<u8> {
        Self::lines(&self.warnings, self.app.ncbi_name())
    }

    /// The running application of a run of the program `own`'s engine: the program of the
    /// command line that imported the strategy (`ImportRun::app`), else `own`. The one reading
    /// of the identity that the diagnostics' prefix and the formatting handler take.
    pub(crate) fn running(import: Option<&ImportRun>, own: Program) -> Program {
        import.map_or(own, |run| run.app)
    }

    /// The lines of `warnings` as the program `program` (NCBI's name) posts them.
    pub(crate) fn lines(warnings: &[String], program: &str) -> Vec<u8> {
        let mut text = Vec::new();
        for warning in warnings {
            text.extend_from_slice(format!("Warning: [{program}] {warning}\n").as_bytes());
        }
        text
    }

    /// The query input of the run: the strategy's queries, else `-query`.
    fn open_query(&self, path: &Path) -> Result<crate::blastinput::input_files::InputFile> {
        match &self.queries {
            Some(text) => Self::input_of("query", text),
            None => crate::blastinput::input_files::open_input(path, "query", self.app.name()),
        }
    }

    /// Writes `RecoverSearchStrategy`'s warnings of the import `import` to the diagnostics of a run
    /// of records, first of all: the command line's import has written them before its run
    /// (`import_as`), so what a run refuses at its start (its early reading of `-outfmt`, its
    /// thread count) comes after them there too. The run's archive saves them later
    /// (`handlers_before_database`).
    pub(crate) fn post_warnings(
        import: Option<&ImportRun>,
        diagnostics: &mut dyn std::io::Write,
    ) -> std::io::Result<()> {
        match import {
            Some(run) => diagnostics.write_all(&run.warning_lines()),
            None => Ok(()),
        }
    }

    /// Writes the formatting handler's lines `lines` of a run of the import `import`: a run of an
    /// import has written them before its database arguments (`handlers_before_database`).
    pub(crate) fn write_handler_lines(
        import: Option<&ImportRun>,
        lines: &crate::blastinput::report_counts::HandlerLines,
        diagnostics: &mut dyn std::io::Write,
        archive: Option<&crate::report::archive::ArchiveHandle>,
    ) -> std::io::Result<()> {
        match import {
            Some(_) => Ok(()),
            None => lines.write(diagnostics, archive),
        }
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:3821-3831
    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:3407-3410
    /// What `SetOptionsForSavedStrategy` does between the database arguments and the check of the
    /// options: the index arguments' error where `-use_index true` names no index, then
    /// `x_IssueWarningsForIgnoredOptions`' warnings, as the running program posts them.
    pub(crate) fn after_database(
        import: Option<&ImportRun>,
        diagnostics: &mut dyn std::io::Write,
    ) -> Result<()> {
        let Some(run) = import else {
            return Ok(());
        };
        if run.index_without_name {
            return Err(crate::blastinput::app::options_error(
                "Can not deduce database index name",
            ));
        }
        diagnostics.write_all(&Self::lines(&run.option_warnings, run.app.ncbi_name()))?;
        Ok(())
    }

    /// An input file of the strategy's `text` (an unnamed temporary file, which a run that reads
    /// its sequences from a file opens in place of `-query` or `-subject`).
    pub(crate) fn input_of(
        role: &str,
        text: &StrategyText,
    ) -> Result<crate::blastinput::input_files::InputFile> {
        text.open(role)
    }

    /// `old_fsc` of a run: `-searchsp` sets it, the strategy's effective search space does not.
    pub(crate) fn old_fsc(import: Option<&ImportRun>, searchsp: Option<i64>) -> bool {
        (searchsp.is_some() && !import.is_some_and(|run| run.searchsp_from_strategy))
            || crate::blastinput::app::old_fsc_environment()
    }
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:395-439
/// The strategy's queries or subjects as FASTA text, held once: the unnamed temporary file that
/// the import wrote them to (a command line, [`strategy_text`]; NCBI writes the queries to a
/// temporary file at the import and reads the queries from it), whose handle each open reads from
/// its start, or the bytes, which a caller that reads records from bytes (the library API and
/// LOSAT Web) takes (`take`), and which a first open writes to such a file. A run holds no copy of
/// the text beside the file, as the command line's `-query` holds none beside its file.
#[derive(Debug)]
pub(crate) struct StrategyText(std::sync::Mutex<Held>);

/// Where a [`StrategyText`] is.
#[derive(Debug)]
enum Held {
    Text(Vec<u8>),
    File(std::fs::File),
    /// Taken by a caller that reads records (`take`).
    Taken,
}

impl StrategyText {
    pub(crate) fn new(text: Rendered) -> Self {
        Self(std::sync::Mutex::new(match text {
            Rendered::Bytes(bytes) => Held::Text(bytes),
            Rendered::File(file) => Held::File(file),
        }))
    }

    /// The text as an input file of the run (`role`: `query` or `subject`), positioned at its
    /// start: the first open writes the text to the temporary file and drops it.
    pub(crate) fn open(&self, role: &str) -> Result<crate::blastinput::input_files::InputFile> {
        let mut held = self
            .0
            .lock()
            .unwrap_or_else(std::sync::PoisonError::into_inner);
        if let Held::Text(text) = &*held {
            let file = crate::blastinput::input_files::temporary_input(role, text)?;
            *held = Held::File(file);
        }
        match &*held {
            Held::File(file) => {
                let mut copy = file.try_clone()?;
                copy.seek(std::io::SeekFrom::Start(0))?;
                Ok(crate::blastinput::input_files::InputFile::from(copy))
            }
            Held::Text(_) | Held::Taken => {
                anyhow::bail!("the search strategy's {role} sequences were taken as records")
            }
        }
    }

    /// The text, for a caller that reads records from it: what the strategy carries, read back
    /// from the temporary file once a run has opened it.
    pub(crate) fn take(&self) -> Result<Vec<u8>> {
        let mut held = self
            .0
            .lock()
            .unwrap_or_else(std::sync::PoisonError::into_inner);
        match std::mem::replace(&mut *held, Held::Taken) {
            Held::Text(text) => Ok(text),
            Held::File(file) => {
                let mut copy = file.try_clone()?;
                copy.seek(std::io::SeekFrom::Start(0))?;
                let mut text = Vec::new();
                copy.read_to_end(&mut text)?;
                *held = Held::File(file);
                Ok(text)
            }
            Held::Taken => Ok(Vec::new()),
        }
    }
}

/// The start of an import: the strategy read, and the program's defaults to apply it to.
pub(crate) struct Start {
    pub(crate) imported: Imported,
    /// The arguments of the command line as NCBI's `CArgs` holds them.
    pub(crate) arguments: NcbiArguments,
    /// The running application, the program of the command line, also when it runs another
    /// program's strategy (`import`).
    pub(crate) app: Program,
}

/// `RecoverSearchStrategy` for the running application `app` (`blastp` ...) whose command line
/// gave the arguments `given` ([`crate::cli::GivenArguments`]): the strategy, or the error after
/// the warnings posted before it (written to `diagnostics` here, as NCBI posts them before its
/// `CATCH_ALL` reports the error; the command line's are its standard error).
pub(crate) fn start(
    command: &Command<'_>,
    app: Program,
    given: &[(String, String)],
    diagnostics: &mut dyn std::io::Write,
) -> Result<Start> {
    let arguments = NcbiArguments::new(app.ncbi_name(), given);
    match recover(command) {
        Ok(imported) => Ok(Start {
            imported,
            arguments,
            app,
        }),
        Err(failure) => {
            let _ = diagnostics.write_all(&ImportRun::lines(&failure.warnings, app.ncbi_name()));
            Err(failure.error)
        }
    }
}

impl Start {
    /// The run state of the import: the subjects rendered for a reader with or without
    /// `-parse_deflines` and their ids, the strategy's query range unless the command line gives
    /// `-query_loc` (`query_loc`), the queries moved in (no copy), and the warnings of the options
    /// for the strategy's program and task; with `archive`, the subject Bioseqs too (moved).
    pub(crate) fn run(
        &mut self,
        parse_deflines: bool,
        query_loc: Option<&std::ffi::OsStr>,
        archive: bool,
        program: &str,
    ) -> Result<ImportRun> {
        let (mut subject_bioseqs, mut subject_ids) = (None, None);
        // The subjects' molecule is that of the strategy's program, as its database's
        // (`StrategyReads::database_type`).
        let protein = !self.imported.program().subject_is_nucleotide();
        let subjects = match &mut self.imported.subject {
            Some(ImportedSubject::Sequences(bioseqs)) => {
                let values: Vec<V<'_>> = bioseqs
                    .iter()
                    .map(|bioseq| V::new(named::BIOSEQ, bioseq))
                    .collect();
                let (text, ids) = super::queries::render_subjects(
                    &values,
                    protein,
                    parse_deflines,
                    strategy_text(self.imported.to_files, "subject")?,
                )
                .map_err(|error| render_error(error, program))?;
                subject_ids = ids.map(std::sync::Arc::new);
                subject_bioseqs = archive.then(|| std::sync::Arc::new(std::mem::take(bioseqs)));
                Some(std::sync::Arc::new(StrategyText::new(text)))
            }
            _ => None,
        };
        let query_range = self.query_range(query_loc, program)?;
        let task = self.imported.program().task_name();
        Ok(ImportRun {
            queries: self
                .imported
                .queries
                .take()
                .map(|text| std::sync::Arc::new(StrategyText::new(text))),
            subjects,
            subject_ids,
            subject_bioseqs,
            warnings: self.imported.warnings.clone(),
            option_warnings: ignored_option_warnings(
                &self.arguments,
                self.imported.program(),
                task,
            ),
            app: self.app,
            searchsp_from_strategy: false,
            mb_index: None,
            index_without_name: false,
            query_range,
            recorded: RemoteOptions::built(&self.imported.options.options).into_params(),
            reads: StrategyReads::of(self.database(), &self.imported.options),
        })
    }

    /// The strategy's database name, when its subject is a database the command line does not
    /// override.
    pub(crate) fn database(&self) -> Option<&str> {
        match &self.imported.subject {
            Some(ImportedSubject::Database(name)) => Some(name),
            _ => None,
        }
    }

    // NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:468-496
    /// The strategy's taxid list over its database (`s_ImportDatabase`): the stored lists are
    /// the taxids themselves (the command line's expansion happened at the export), so a list is
    /// `-taxids` or `-negative_taxids` with `-no_taxid_expansion`. A list without a taxid is a
    /// list too: it filters nothing (probe `E.blastp.taxid_empty`: the bytes of the strategy
    /// without it), and the archive keeps it, empty (`DbFilterArgs::archive_parameters`). A
    /// strategy with both lists ends at its import (`import_subject`).
    pub(crate) fn db_filter(&self) -> crate::blastinput::db_filter::DbFilterArgs {
        let options = &self.imported.options.options;
        let join = |list: &[i32]| -> std::ffi::OsString {
            list.iter()
                .map(i32::to_string)
                .collect::<Vec<_>>()
                .join(",")
                .into()
        };
        let mut filter = crate::blastinput::db_filter::DbFilterArgs::default();
        if let Some(list) = options.taxid_list.as_deref() {
            filter.taxids = Some(join(list));
        } else if let Some(list) = options.negative_taxid_list.as_deref() {
            filter.negative_taxids = Some(join(list));
        } else {
            return filter;
        }
        filter.no_taxid_expansion = true;
        filter
    }

    // NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:498-511
    /// The strategy's database mask (`s_ImportDatabase`): the algorithm's key before its id, and
    /// the masking type (soft when the strategy has none).
    pub(crate) fn db_mask(&self) -> Option<(DbMaskAlgorithm, i32)> {
        let options = &self.imported.options;
        let kind = if options.subject_masking_type == 0 {
            1
        } else {
            options.subject_masking_type
        };
        if !options.filtering_key.is_empty() {
            Some((DbMaskAlgorithm::Key(options.filtering_key.clone()), kind))
        } else if options.filtering_id != -1 {
            Some((DbMaskAlgorithm::Id(options.filtering_id), kind))
        } else {
            None
        }
    }

    /// LOSAT's refusal of a part of a strategy that the program does not take.
    pub(crate) fn unported(what: &str, program: &str) -> anyhow::Error {
        unported(what, program)
    }

    // NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:594-598
    /// The query range of the strategy (`GetQueryRange`, which `s_ImportSearchStrategy` sets
    /// unless it is empty), as the closed range
    /// of `CQueryOptionsArgs`: `None` when the command line gives `-query_loc` (its
    /// `ExtractAlgorithmOptions` sets the range again) or the strategy has none. A range without
    /// a start or an end keeps `kEmptyRange`'s bound, which `record_interval` reads as NCBI's
    /// reader does. A range of one letter or of none is refused (NCBI's error at the first query,
    /// or, for an end at the first or second letter, a search from the start on): a run saves one where
    /// the first query ends at the start of its `-query_loc`, or one letter before it, and the range
    /// that its other queries were searched in is then not in the file.
    fn query_range(
        &self,
        given: Option<&std::ffi::OsStr>,
        program: &str,
    ) -> Result<Option<crate::blastinput::seq_range::SequenceRange>> {
        use crate::blastinput::seq_range::SequenceRange;
        let Some(range) = self.imported.query_range() else {
            return Ok(None);
        };
        if given.is_some() {
            return Ok(None);
        }
        let start = if range.from == SeqRange::EMPTY.from {
            0
        } else {
            range.from
        };
        if range.to_open.saturating_sub(start) < 2 {
            return Err(unported(
                "a search strategy whose saved query range has fewer than two letters",
                program,
            ));
        }
        Ok(Some(SequenceRange {
            from: range.from as usize,
            to: (range.to_open - 1) as usize,
        }))
    }

    /// LOSAT's refusal of a setter that the program does not take from a strategy, the option
    /// named by its field in the strategy file and its value.
    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:1021-1036
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/gencode_singleton.c:65-69
    /// The genetic code `n` of a strategy (`QueryGeneticCode`, `DbGeneticCode`; `which` names
    /// it): the command line takes only the codes of NCBI's tables, and NCBI's search fails
    /// without a table for the code (it ends on a signal), so LOSAT refuses a code without one.
    pub(crate) fn genetic_code(n: i32, which: &str, program: &str) -> anyhow::Result<u8> {
        u8::try_from(n)
            .ok()
            .filter(|id| crate::utils::genetic_code::GeneticCode::try_from_id(*id).is_ok())
            .ok_or_else(|| {
                unported(
                    &format!("a search strategy with this {which} genetic code"),
                    program,
                )
            })
    }

    pub(crate) fn unported_setter(setter: &Setter, program: &str) -> anyhow::Error {
        unported(
            &format!("a search strategy with the option {}", option_text(setter)),
            program,
        )
    }

    /// LOSAT's refusal of a strategy of another program than the running one, where NCBI's
    /// output is not that program's import.
    pub(crate) fn unported_program(&self, program: &str) -> anyhow::Error {
        unported(
            &format!(
                "a search strategy of {} (one program running another's strategy)",
                self.imported.program().task_name()
            ),
            program,
        )
    }
}

/// A setter as the strategy file names it: its field and its value (`recorded_params`).
fn option_text(setter: &Setter) -> String {
    match setter {
        Setter::StrandOption(strand) => format!("StrandOption {strand}"),
        Setter::UseIndex { index_name } => format!("MbIndexName \"{index_name}\""),
        _ => match recorded_params(setter).first() {
            Some(param) => {
                let value = match &param.value {
                    ParamValue::Boolean(true) => "TRUE".to_string(),
                    ParamValue::Boolean(false) => "FALSE".to_string(),
                    ParamValue::Integer(n) => n.to_string(),
                    ParamValue::BigInteger(n) => n.to_string(),
                    ParamValue::Real(v) | ParamValue::Evalue(v) => v.to_string(),
                    ParamValue::Str(text) => format!("\"{}\"", String::from_utf8_lossy(text)),
                    ParamValue::IntegerList(list) => list
                        .iter()
                        .map(i32::to_string)
                        .collect::<Vec<_>>()
                        .join(","),
                    ParamValue::StrandType(n) => n.to_string(),
                    ParamValue::BigIntegerList(list) => list
                        .iter()
                        .map(i64::to_string)
                        .collect::<Vec<_>>()
                        .join(","),
                };
                format!("{} {value}", param.name())
            }
            None => String::new(),
        },
    }
}

/// A database mask algorithm of a strategy (`SetFilteringAlgorithm`'s key or id).
#[derive(Clone, Debug, PartialEq)]
pub(crate) enum DbMaskAlgorithm {
    Id(i32),
    Key(String),
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_options_local_priv.hpp:759-791,841-874
/// The DUST or SEG options as a strategy's setters leave them, in the file's order:
/// `SetDustFiltering`/`SetSegFiltering` drop the options and, when true, make them again with
/// their defaults; a parameter's setter makes them with their defaults when absent and sets its
/// value. Untouched (`None`), the task's default stays.
#[derive(Clone, Copy, Debug)]
pub(crate) struct FilterSetters<T: Copy> {
    defaults: T,
    state: Option<Option<T>>,
}

impl<T: Copy> FilterSetters<T> {
    fn on(&mut self, on: bool) {
        self.state = Some(on.then_some(self.defaults));
    }

    fn set(&mut self, change: impl FnOnce(&mut T)) {
        let mut options = self.state.flatten().unwrap_or(self.defaults);
        change(&mut options);
        self.state = Some(Some(options));
    }
}

/// DUST's level, window and linker (`SDustOptionsNew`: 20, 64, 1).
pub(crate) type DustSetters = FilterSetters<(i32, i32, i32)>;
/// SEG's window, low and high cut (`SSegOptionsNew`: 12, 2.2, 2.5).
pub(crate) type SegSetters = FilterSetters<(i32, f64, f64)>;

impl Default for DustSetters {
    fn default() -> Self {
        FilterSetters {
            defaults: (20, 64, 1),
            state: None,
        }
    }
}

impl Default for SegSetters {
    fn default() -> Self {
        FilterSetters {
            defaults: (12, 2.2, 2.5),
            state: None,
        }
    }
}

impl DustSetters {
    /// Takes a DUST setter (`true`), or leaves any other.
    pub(crate) fn take(&mut self, setter: &super::options::Setter) -> bool {
        use super::options::Setter;
        match *setter {
            Setter::DustFiltering(on) => self.on(on),
            Setter::DustFilteringLevel(n) => self.set(|o| o.0 = n),
            Setter::DustFilteringWindow(n) => self.set(|o| o.1 = n),
            Setter::DustFilteringLinker(n) => self.set(|o| o.2 = n),
            _ => return false,
        }
        true
    }

    /// The `-dust` value of the options the setters left, `None` when untouched.
    pub(crate) fn value(&self) -> Option<String> {
        self.state.map(|state| match state {
            None => "no".to_string(),
            Some((level, window, linker)) => format!("{level} {window} {linker}"),
        })
    }
}

impl SegSetters {
    /// Takes a SEG setter (`true`), or leaves any other.
    pub(crate) fn take(&mut self, setter: &super::options::Setter) -> bool {
        use super::options::Setter;
        match *setter {
            Setter::SegFiltering(on) => self.on(on),
            Setter::SegFilteringWindow(n) => self.set(|o| o.0 = n),
            Setter::SegFilteringLocut(v) => self.set(|o| o.1 = v),
            Setter::SegFilteringHicut(v) => self.set(|o| o.2 = v),
            _ => return false,
        }
        true
    }

    /// The `-seg` value of the options the setters left, `None` when untouched. The program's
    /// reader of `-seg` (`app::read_seg_option`) reads each cut back as the strategy's real: a
    /// finite one in Rust's shortest form that reads back as the same double, and the values
    /// that NCBI's ASN.1 reader takes and its argument reader does not (an infinity, NaN) with a
    /// sign, which its reader of the first byte takes and `strtod` reads.
    pub(crate) fn value(&self) -> Option<String> {
        self.state.map(|state| match state {
            None => "no".to_string(),
            Some((window, locut, hicut)) => {
                format!("{window} {} {}", seg_cut_text(locut), seg_cut_text(hicut))
            }
        })
    }
}

// NCBI reference (598d8ae6): c++/src/serial/objistrasn.cpp:801-813
// NCBI reference (598d8ae6): c++/src/corelib/ncbistr.cpp:1312-1319
/// A SEG cut of a strategy as the text `read_seg_option` reads back as that value.
fn seg_cut_text(cut: f64) -> String {
    if cut.is_nan() {
        // The sign of the NaN too (NCBI's reader gives the one with the sign bit set).
        if cut.is_sign_negative() {
            "-nan"
        } else {
            "+nan"
        }
        .to_string()
    } else if cut.is_infinite() {
        if cut > 0.0 { "+inf" } else { "-inf" }.to_string()
    } else {
        format!("{cut}")
    }
}

/// The parameters a setter of the builder names (`CBlastOptions`'s `Set*` calls `m_Remote->SetValue`
/// with the field of the value it takes): what the handle records of most setters
/// (`options::RemoteOptions::apply` has those whose record differs: `SetFilterString`,
/// `SetWindowMaskerTaxId` of 0, `SetUseIndex` without a name), and the option that LOSAT's refusals of
/// a setter name (`option_text`). `StrandOption` (blastn's: the values 1 to 3, the others are
/// refused) records its `strand-type`.
pub(crate) fn recorded_params(setter: &Setter) -> Vec<Param> {
    use crate::report::archive::fields as f;
    use ParamValue::{BigInteger, Boolean, Evalue, Integer, Real, Str};
    let one = |field, value| vec![Param::new(field, value)];
    match setter {
        Setter::BestHitScoreEdge(v) => one(f::BEST_HIT_SCORE_EDGE, Real(*v)),
        Setter::BestHitOverhang(v) => one(f::BEST_HIT_OVERHANG, Real(*v)),
        Setter::CompositionBasedStats(v) => one(f::COMPOSITION_BASED_STATS, Integer(*v)),
        Setter::CullingLimit(v) => one(f::CULLING_LIMIT, Integer(*v)),
        Setter::DbGeneticCode(v) => one(f::DB_GENETIC_CODE, Integer(*v)),
        Setter::DbLength(v) => one(f::DB_LENGTH, BigInteger(*v)),
        Setter::DustFiltering(v) => one(f::DUST_FILTERING, Boolean(*v)),
        Setter::DustFilteringLevel(v) => one(f::DUST_FILTERING_LEVEL, Integer(*v)),
        Setter::DustFilteringWindow(v) => one(f::DUST_FILTERING_WINDOW, Integer(*v)),
        Setter::DustFilteringLinker(v) => one(f::DUST_FILTERING_LINKER, Integer(*v)),
        Setter::DomainInclusionThreshold(v) => one(f::DOMAIN_INCLUSION_THRESHOLD, Real(*v)),
        Setter::EffectiveSearchSpace(v) => one(f::EFFECTIVE_SEARCH_SPACE, BigInteger(*v)),
        Setter::EvalueThreshold(v) => one(f::EVALUE_THRESHOLD, Evalue(*v)),
        Setter::FilterString(v) => one(f::FILTER_STRING, Str(v.as_bytes().to_vec())),
        Setter::GapExtensionCost(v) => one(f::GAP_EXTENSION_COST, Integer(*v)),
        Setter::GapOpeningCost(v) => one(f::GAP_OPENING_COST, Integer(*v)),
        Setter::GapTracebackAlgorithm(v) => one(f::GAP_TRACEBACK_ALGORITHM, Integer(*v)),
        Setter::GapTrigger(v) => one(f::GAP_TRIGGER, Real(*v)),
        Setter::GapXDropoff(v) => one(f::GAP_X_DROPOFF, Real(*v)),
        Setter::GapXDropoffFinal(v) => one(f::GAP_X_DROPOFF_FINAL, Real(*v)),
        Setter::GapExtnAlgorithm(v) => one(f::GAP_EXTN_ALGORITHM, Integer(*v)),
        Setter::HitlistSize(v) => one(f::HITLIST_SIZE, Integer(*v)),
        Setter::InclusionThreshold(v) => one(f::INCLUSION_THRESHOLD, Real(*v)),
        Setter::IgnoreMsaMaster(v) => one(f::IGNORE_MSA_MASTER, Boolean(*v)),
        Setter::LongestIntronLength(v) => one(f::LONGEST_INTRON_LENGTH, Integer(*v)),
        Setter::MbTemplateLength(v) => one(f::MB_TEMPLATE_LENGTH, Integer(i32::from(*v))),
        Setter::MbTemplateType(v) => one(f::MB_TEMPLATE_TYPE, Integer(i32::from(*v))),
        Setter::MatchReward(v) => one(f::MATCH_REWARD, Integer(*v)),
        Setter::MatrixName(v) => one(f::MATRIX_NAME, Str(v.as_bytes().to_vec())),
        Setter::MismatchPenalty(v) => one(f::MISMATCH_PENALTY, Integer(*v)),
        Setter::MaskAtHash(v) => one(f::MASK_AT_HASH, Boolean(*v)),
        Setter::MaxHspsPerSubject(v) => one(f::MAX_HSPS_PER_SUBJECT, Integer(*v)),
        Setter::OutOfFrameMode(v) => one(f::OUT_OF_FRAME_MODE, Boolean(*v)),
        Setter::PhiPattern { pattern, .. } => one(f::PHI_PATTERN, Str(pattern.as_bytes().to_vec())),
        Setter::PercentIdentity(v) => one(f::PERCENT_IDENTITY, Real(*v)),
        Setter::PseudoCount(v) => one(f::PSEUDO_COUNT, Integer(*v)),
        Setter::QueryGeneticCode(v) => one(f::QUERY_GENETIC_CODE, Integer(*v)),
        Setter::QueryCovHspPerc(v) => one(f::QUERY_COV_HSP_PERC, Real(*v)),
        Setter::RepeatFiltering(v) => one(f::REPEAT_FILTERING, Boolean(*v)),
        Setter::RepeatFilteringDb(v) => one(f::REPEAT_FILTERING_DB, Str(v.as_bytes().to_vec())),
        Setter::StrandOption(v) if (1..=3).contains(v) => {
            one(f::STRAND_OPTION, ParamValue::StrandType(*v))
        }
        Setter::StrandOption(_) => Vec::new(),
        Setter::SegFiltering(v) => one(f::SEG_FILTERING, Boolean(*v)),
        Setter::SegFilteringWindow(v) => one(f::SEG_FILTERING_WINDOW, Integer(*v)),
        Setter::SegFilteringLocut(v) => one(f::SEG_FILTERING_LOCUT, Real(*v)),
        Setter::SegFilteringHicut(v) => one(f::SEG_FILTERING_HICUT, Real(*v)),
        Setter::SumStatisticsMode(v) => one(f::SUM_STATISTICS_MODE, Boolean(*v)),
        Setter::SmithWatermanMode(v) => one(f::SMITH_WATERMAN_MODE, Boolean(*v)),
        // `SetGappedMode` with the value negated records `UngappedMode`, the value read.
        Setter::GappedMode(v) => one(f::GAPPED_MODE, Boolean(!*v)),
        Setter::UnifiedP(v) => one(f::UNIFIED_P, Integer(*v)),
        Setter::SubjectBestHit => one(f::SUBJECT_BEST_HIT, Boolean(true)),
        Setter::WindowMaskerTaxId(v) => one(f::WINDOW_MASKER_TAX_ID, Integer(*v)),
        Setter::WindowSize(v) => one(f::WINDOW_SIZE, Integer(*v)),
        Setter::WordSize(v) => one(f::WORD_SIZE, Integer(*v)),
        Setter::WordThreshold(v) => one(f::WORD_THRESHOLD, Integer(*v)),
        Setter::UseIndex { index_name } => vec![
            Param::new(f::FORCE_MB_INDEX, Boolean(true)),
            Param::new(f::MB_INDEX_NAME, Str(index_name.as_bytes().to_vec())),
        ],
    }
}

/// One of the five search programs' arguments as the import of a search strategy sets them
/// (`SetOptionsForSavedStrategy`): the arguments that the program's command line keeps, and the
/// program's table of the strategy's setters over its own typed options, the options of its
/// command line. Everything else of the import is [`apply`]'s, the same for every program and
/// every caller (the command line, the library API, LOSAT Web).
pub(crate) trait StrategyArgs: Sized {
    /// The program whose engine runs the strategy. LOSAT's refusals of the import name the
    /// running application (`Start::app`), which is another program where it runs this program's
    /// strategy.
    const PROGRAM: crate::blastinput::app::Program;
    /// Whether a strategy of `program` is the program's own.
    fn runs(program: EProgram) -> bool;
    /// Whether the arguments give a strategy that is not imported yet.
    fn imports(&self) -> bool;
    /// The arguments of a command line that gives nothing (`losat <program>`).
    fn defaults() -> Result<Self>;
    /// What `SetOptionsForSavedStrategy` takes from the command line of these arguments.
    fn kept(self) -> Kept;
    /// The arguments that `kept` gives over these ones (the program's defaults).
    fn keep(&mut self, kept: Kept) -> Result<()>;
    /// The arguments that the import sets in the same way in every program.
    fn fields(&mut self) -> Fields<'_>;
    /// The arguments that the run of the import takes before the database arguments.
    fn early(&self) -> EarlyArguments<'_>;
    /// `-task`.
    fn set_task(&mut self, task: &str);
    /// The program's table: `setter` set on the option of the command line that it stands for,
    /// `false` for a setter that the program does not take; a refusal names the running
    /// application `app`.
    fn set(&mut self, setter: &Setter, app: Program) -> Result<bool>;
    /// The options of the setters that act together (`collected`), after the table, with the
    /// import's run state (`run`, whose `ImportRun::app` the refusals name).
    fn finish(&mut self, collected: Collected, run: &ImportRun) -> Result<()>;
    fn into_command(self) -> Commands;
}

/// The arguments of the program that [`StrategyArgs::fields`] gives the import.
pub(crate) struct Fields<'a> {
    pub(crate) import_search_strategy: &'a mut Option<std::path::PathBuf>,
    pub(crate) db: &'a mut Option<std::ffi::OsString>,
    pub(crate) subject: &'a mut Option<std::path::PathBuf>,
    pub(crate) subject_loc: &'a mut Option<std::ffi::OsString>,
    pub(crate) db_filter: &'a mut crate::blastinput::db_filter::DbFilterArgs,
    pub(crate) db_mask: &'a mut crate::blastinput::db_mask::DbMaskArgs,
    pub(crate) dbsize: &'a mut Option<i64>,
    pub(crate) searchsp: &'a mut Option<i64>,
    pub(crate) formatting: &'a mut crate::blastinput::report_counts::FormattingArgs,
    pub(crate) import: &'a mut Option<ImportRun>,
}

/// The arguments of the command line that `SetOptionsForSavedStrategy` takes before the database
/// arguments ([`handlers_before_database`]), and the import's run state.
pub(crate) struct EarlyArguments<'a> {
    pub(crate) import: Option<&'a ImportRun>,
    pub(crate) query: &'a Path,
    pub(crate) query_loc: Option<&'a std::ffi::OsStr>,
    pub(crate) out: Option<&'a Path>,
    pub(crate) outfmt: &'a std::ffi::OsStr,
    pub(crate) max_target_seqs: Option<usize>,
    pub(crate) num_descriptions: Option<usize>,
    pub(crate) num_alignments: Option<usize>,
    pub(crate) formatting: &'a crate::blastinput::report_counts::FormattingArgs,
    pub(crate) num_threads: usize,
}

/// The files of the run of an import that [`before_database`] opened.
pub(crate) struct EarlyFiles {
    /// The queries: the strategy's, else `-query`.
    pub(crate) query: crate::blastinput::input_files::InputFile,
    /// `-out`, `None` for the standard output.
    pub(crate) out: Option<std::fs::File>,
}

// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:3810-3820
/// What `SetOptionsForSavedStrategy` does before the database arguments, in every run of an import
/// (the command line's, the library's, LOSAT Web's): the run of an imported strategy takes its
/// arguments in another order than a run without one (`SetOptions`, whose first handler is the
/// database arguments'). It reads `-query_loc`, opens the queries and creates `-out` (`open`, the
/// caller's own files), and runs the formatting handler: its errors for each `-outfmt` of the run
/// (`outfmts`, one on the command line), which NCBI does not read earlier here
/// (`ArchiveFormatRequested` is `SetOptions`'), then its warnings.
///
/// The import's own warnings are in the diagnostics by now (`import_as`,
/// `ImportRun::post_warnings`); the archive of the run, `archive`, saves them here, where it
/// exists.
fn handlers_before_database<A: StrategyArgs, Files>(
    args: &A,
    run: &ImportRun,
    outfmts: &[&[u8]],
    diagnostics: &mut dyn std::io::Write,
    archive: Option<&crate::report::archive::ArchiveHandle>,
    open: impl FnOnce() -> Result<Files>,
) -> Result<Files> {
    use crate::blastinput::app::{formatting_handler_check_of_run, parse_formatting_string};
    use crate::blastinput::report_counts::run_report_counts_with;
    use crate::blastinput::seq_range::{parse_optional_range, RangeRole};
    let early = args.early();
    if let Some(archive) = archive {
        archive.feed(&run.warning_lines());
    }
    parse_optional_range(early.query_loc, RangeRole::Query)?;
    let files = open()?;
    let mut numbers = Vec::with_capacity(outfmts.len());
    for outfmt in outfmts {
        let choice = parse_formatting_string(outfmt)?;
        formatting_handler_check_of_run(&choice, run.app, A::PROGRAM)?;
        numbers.push(choice.number);
    }
    let (_, lines) = run_report_counts_with(
        run.app.ncbi_name(),
        &numbers,
        early.max_target_seqs,
        early.num_descriptions,
        early.num_alignments,
        early.formatting,
    )?;
    lines.write(diagnostics, archive)?;
    Ok(files)
}

/// [`handlers_before_database`] of the command line, which opens the queries (the strategy's, else
/// `-query`) and creates `-out`. `None` for a run without an import, which does all of it at the
/// places of `SetOptions`.
pub(crate) fn before_database<A: StrategyArgs>(
    args: &A,
    diagnostics: &mut dyn std::io::Write,
    archive: Option<&crate::report::archive::ArchiveHandle>,
) -> Result<Option<EarlyFiles>> {
    let early = args.early();
    let Some(run) = early.import else {
        return Ok(None);
    };
    let outfmt = crate::utils::os_bytes::os_str_bytes(early.outfmt);
    handlers_before_database(args, run, &[&*outfmt], diagnostics, archive, || {
        let query = run.open_query(early.query)?;
        let out = early
            .out
            .filter(|path| path.as_os_str() != "-")
            .map(crate::cli::create_out_file)
            .transpose()?;
        Ok(EarlyFiles { query, out })
    })
    .map(Some)
}

/// [`handlers_before_database`] of a run of records (`ReportOutputs::run_records`), whose formats
/// are `formats`: the queries are read already, and `-out` is the file of `run_to_file`
/// (`local_blast::open_out`), which the program's own flow then finds made. Nothing for a run
/// without an import.
pub(crate) fn before_database_of_records<A: StrategyArgs>(
    args: &A,
    formats: &mut [crate::api::local_blast::FormatOutput<'_>],
    diagnostics: &mut dyn std::io::Write,
    archive: Option<&crate::report::archive::ArchiveHandle>,
) -> Result<()> {
    let Some(run) = args.early().import else {
        return Ok(());
    };
    let outfmts: Vec<&[u8]> = formats.iter().map(|format| format.outfmt).collect();
    handlers_before_database(args, run, &outfmts, diagnostics, archive, || {
        crate::api::local_blast::open_out(formats)
    })
}

/// [`handlers_before_database`] of a run of the output formats `outfmts` that ends before its
/// program's entry (LOSAT Web's inputs, a library call's refusals), with what comes before it in
/// the run: `RecoverSearchStrategy`'s warnings and LOSAT's check of the thread count, in the order
/// of the command line. `open` makes the caller's `-out`. Nothing for arguments without an import.
pub(crate) fn before_inputs<A: StrategyArgs>(
    args: &A,
    outfmts: &[&[u8]],
    diagnostics: &mut dyn std::io::Write,
    open: impl FnOnce() -> Result<()>,
) -> Result<()> {
    let early = args.early();
    let Some(run) = early.import else {
        return Ok(());
    };
    ImportRun::post_warnings(Some(run), diagnostics)?;
    checks_before_query(args)?;
    handlers_before_database(args, run, outfmts, diagnostics, None, open)
}

/// The checks of a run of an import after its warnings and before it opens its queries: LOSAT's
/// check of the thread count, then `-query_loc`, which `handlers_before_database` reads again
/// where the run takes the range (`before_inputs` reads it twice, the second time without an
/// error). An error of the reading of the strategy's sequences (`Search::read_strategy`, which
/// reads them all at once) comes after them, as the command line reads the sequences after them.
pub(crate) fn checks_before_query<A: StrategyArgs>(args: &A) -> Result<()> {
    use crate::blastinput::seq_range::{parse_optional_range, RangeRole};
    let early = args.early();
    crate::utils::threading::validate_threads(early.num_threads)?;
    parse_optional_range(early.query_loc, RangeRole::Query)?;
    Ok(())
}

/// The arguments that the import keeps from the running program's command line: the classes
/// that `SetOptionsForSavedStrategy` extracts again (the query options, `-out`, the formatting
/// options, the threads, the database or subjects when given, the MegaBLAST index), and the
/// arguments the command line gave, for the warnings. One program hands them to the program
/// whose strategy it runs.
pub(crate) struct Kept {
    pub(crate) path: std::path::PathBuf,
    pub(crate) given: Vec<(String, String)>,
    pub(crate) query: std::path::PathBuf,
    pub(crate) query_loc: Option<std::ffi::OsString>,
    /// `-strand`, `None` for a program without it (a protein query).
    pub(crate) strand: Option<String>,
    pub(crate) lcase_masking: bool,
    pub(crate) parse_deflines: bool,
    pub(crate) id_scope: Option<std::sync::Arc<crate::seqid::id_scope::IdScope>>,
    pub(crate) out: Option<std::path::PathBuf>,
    pub(crate) outfmt: std::ffi::OsString,
    pub(crate) show_gis: bool,
    /// `-html`, a formatting option of the command line that no strategy records.
    pub(crate) html: bool,
    pub(crate) num_descriptions: Option<usize>,
    pub(crate) num_alignments: Option<usize>,
    /// `-max_target_seqs` as given (blastx keeps values below 1 for its own error).
    pub(crate) max_target_seqs: Option<i64>,
    pub(crate) formatting: crate::blastinput::report_counts::FormattingArgs,
    /// `-num_threads` as given (blastx keeps its own type).
    pub(crate) num_threads: i64,
    pub(crate) mt_mode: Option<u8>,
    /// `CBlastDatabaseArgs`, when the command line gives `-db` or `-subject` (`HasBeenSet`).
    pub(crate) database: Option<KeptDatabase>,
    /// `-use_index true` given: NCBI's warning that the strategy's index options are overridden.
    pub(crate) use_index: bool,
    /// What `CMbIndexArgs` of the command line asks for.
    pub(crate) mb_index: MbIndexRequest,
}

/// `CBlastDatabaseArgs` of a command line that gives `-db` or `-subject`.
pub(crate) struct KeptDatabase {
    pub(crate) db: Option<std::ffi::OsString>,
    pub(crate) subject: Option<std::path::PathBuf>,
    pub(crate) subject_loc: Option<std::ffi::OsString>,
    pub(crate) db_filter: crate::blastinput::db_filter::DbFilterArgs,
    pub(crate) db_mask: crate::blastinput::db_mask::DbMaskArgs,
    pub(crate) dbsize: Option<i64>,
}

impl KeptDatabase {
    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:2178-2186
    /// `CBlastDatabaseArgs::HasBeenSet`: whether a command line that gives `-db` (`db_given`) or
    /// `-subject` (`subject_given`) keeps its database arguments for an imported strategy.
    pub(crate) fn has_been_set(db_given: bool, subject_given: bool) -> bool {
        db_given || subject_given
    }

    /// The database arguments of a command line, `None` when it gives neither `-db` nor
    /// `-subject` ([`Self::has_been_set`]).
    pub(crate) fn given(
        db: Option<std::ffi::OsString>,
        subject: Option<std::path::PathBuf>,
        subject_loc: Option<std::ffi::OsString>,
        db_filter: crate::blastinput::db_filter::DbFilterArgs,
        db_mask: crate::blastinput::db_mask::DbMaskArgs,
        dbsize: Option<i64>,
    ) -> Option<Self> {
        Self::has_been_set(db.is_some(), subject.is_some()).then_some(Self {
            db,
            subject,
            subject_loc,
            db_filter,
            db_mask,
            dbsize,
        })
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:3377-3417
/// What `CMbIndexArgs::ExtractAlgorithmOptions` of the command line does with an imported
/// strategy (`SetOptionsForSavedStrategy` runs it for blastn, whose `-use_index` always has a
/// value): with `-use_index true`, the command line's `-task` megablast and no `-subject`, it
/// names the index by `-index_name` (old style) or `-db` (new style), or throws; otherwise the
/// strategy's index options stay.
#[derive(Clone, Debug, PartialEq)]
pub(crate) enum MbIndexRequest {
    None,
    Index { name: Vec<u8>, old_style: bool },
    NoName,
}

impl MbIndexRequest {
    /// The request of blastn's command line.
    pub(crate) fn of(
        use_index: Option<bool>,
        task: &str,
        subject_given: bool,
        index_name: Option<&std::ffi::OsStr>,
        db: Option<&std::ffi::OsStr>,
    ) -> Self {
        if use_index != Some(true) || task != "megablast" || subject_given {
            return Self::None;
        }
        match (index_name, db) {
            (Some(name), _) => Self::Index {
                name: crate::utils::os_bytes::os_str_bytes(name).into_owned(),
                old_style: true,
            },
            (None, Some(db)) => Self::Index {
                name: crate::utils::os_bytes::os_str_bytes(db).into_owned(),
                old_style: false,
            },
            (None, None) => Self::NoName,
        }
    }

    /// The MegaBLAST index that the run searches with, by its name and whether it is old style:
    /// the one that the command line names, else the one that the strategy forces (`strategy`,
    /// `ForceMbIndex` with `MbIndexName`: a new-style index by its name, whose loader goes on to
    /// the old-style index files of the name). None where the command line asks for an index and
    /// names none, whose error the run raises (`ImportRun::after_database`).
    pub(crate) fn run_index(self, strategy: Option<String>) -> Option<(Vec<u8>, bool)> {
        match self {
            Self::NoName => None,
            Self::Index { name, old_style } => Some((name, old_style)),
            Self::None => strategy.map(|name| (name.into_bytes(), false)),
        }
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:3800-3837
// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:2178-2186
/// Whether a run that imports a strategy reads the input that its command line's option `name`
/// names (a file, a database or a taxid filter), where the command line keeps its database
/// arguments or not (`database_given`, [`KeptDatabase::has_been_set`]): the arguments of [`Kept`],
/// which are the classes that `SetOptionsForSavedStrategy` extracts again. They are the query
/// (`CStdCmdLineArgs`) and, with `-db` or `-subject`, the database arguments with their filters
/// (`CBlastDatabaseArgs`). It extracts no other class: the filtering options (`-filtering_db`,
/// `-window_masker_db`, `-window_masker_taxid`) and the PSSM inputs (`-in_pssm`, `-in_msa`) are not
/// read, and NCBI posts that they cannot be overridden and runs on. The command line's MegaBLAST
/// index follows [`MbIndexRequest::of`] and [`MbIndexRequest::run_index`].
pub(crate) fn kept_input(name: &str, database_given: bool) -> bool {
    match name {
        "import_search_strategy" | "query" => true,
        "db" | "subject" | "gilist" | "negative_gilist" | "seqidlist" | "negative_seqidlist"
        | "taxids" | "negative_taxids" | "taxidlist" | "negative_taxidlist" | "ipglist"
        | "negative_ipglist" => database_given,
        _ => false,
    }
}

/// The repeat filter database of `SRepeatFilterOptionsNew` (`kDefaultRepeatFilterDb`).
// NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_options.h:246
const DEFAULT_REPEAT_FILTER_DB: &str = "repeat/repeat_9606";

/// The setters of a strategy that act together, collected in the file's order and applied by
/// the program after its table ([`StrategyArgs::finish`]).
#[derive(Default)]
pub(crate) struct Collected {
    pub(crate) dust: DustSetters,
    pub(crate) seg: SegSetters,
    pub(crate) composition: Option<i32>,
    pub(crate) unified_p: Option<i32>,
    pub(crate) extension: Option<i32>,
    pub(crate) traceback: Option<i32>,
    pub(crate) template_type: Option<u8>,
    pub(crate) template_length: Option<u8>,
    /// The repeat filter: untouched (`None`), off (`Some(None)`) or its database.
    pub(crate) repeat: Option<Option<String>>,
    /// The MegaBLAST index that the strategy forces (`ForceMbIndex`), by its name.
    pub(crate) index: Option<String>,
}

impl Collected {
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_options_local_priv.hpp:925-959
    /// Takes a setter that acts with others (`true`), or leaves it to the program's table. The
    /// repeat filter's switch drops its options and, when on, makes them again with the default
    /// database; its database setter makes them when absent and names the database.
    fn take(&mut self, setter: &Setter) -> bool {
        if self.dust.take(setter) || self.seg.take(setter) {
            return true;
        }
        match setter {
            Setter::CompositionBasedStats(n) => self.composition = Some(*n),
            Setter::UnifiedP(n) => self.unified_p = Some(*n),
            Setter::GapExtnAlgorithm(n) => self.extension = Some(*n),
            Setter::GapTracebackAlgorithm(n) => self.traceback = Some(*n),
            Setter::MbTemplateType(n) => self.template_type = Some(*n),
            Setter::MbTemplateLength(n) => self.template_length = Some(*n),
            Setter::RepeatFiltering(on) => {
                self.repeat = Some(on.then(|| DEFAULT_REPEAT_FILTER_DB.to_string()))
            }
            Setter::RepeatFilteringDb(name) => self.repeat = Some(Some(name.clone())),
            Setter::UseIndex { index_name } => self.index = Some(index_name.clone()),
            _ => return false,
        }
        true
    }

    /// The refusal of a program that has none of `option` (the strategy's field) unless the
    /// setters left it off or untouched (`off`).
    fn refuse_unless(off: bool, option: &str, program: &str) -> Result<()> {
        if off {
            Ok(())
        } else {
            Err(unported(
                &format!("a search strategy with the option {option}"),
                program,
            ))
        }
    }

    /// DUST left off or untouched (a program of protein queries).
    pub(crate) fn no_dust(&self, program: &str) -> Result<()> {
        let off = self.dust.value().is_none_or(|value| value == "no");
        Self::refuse_unless(off, "DustFiltering", program)
    }

    /// SEG left off or untouched (blastn).
    pub(crate) fn no_seg(&self, program: &str) -> Result<()> {
        let off = self.seg.value().is_none_or(|value| value == "no");
        Self::refuse_unless(off, "SegFiltering", program)
    }

    /// No composition-based statistics and no unified P-value (blastn).
    pub(crate) fn no_composition(&self, program: &str) -> Result<()> {
        Self::refuse_unless(self.composition.is_none(), "CompositionBasedStats", program)?;
        Self::refuse_unless(self.unified_p.is_none(), "UnifiedP", program)
    }

    /// The repeat filter left off or untouched (the programs other than blastn).
    pub(crate) fn no_repeat(&self, program: &str) -> Result<()> {
        let off = self.repeat.as_ref().is_none_or(Option::is_none);
        Self::refuse_unless(off, "RepeatFilteringDB", program)
    }

    /// No gapped extension or traceback algorithm, no discontiguous template (the programs other
    /// than blastn).
    pub(crate) fn no_nucleotide_algorithms(&self, program: &str) -> Result<()> {
        Self::refuse_unless(self.extension.is_none(), "GapExtnAlgorithm", program)?;
        Self::refuse_unless(self.traceback.is_none(), "GapTracebackAlgorithm", program)?;
        Self::refuse_unless(self.template_type.is_none(), "MBTemplateType", program)?;
        Self::refuse_unless(self.template_length.is_none(), "MBTemplateLength", program)
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_kappa.c:3041-3043
    // NCBI reference (598d8ae6): c++/src/algo/blast/composition_adjustment/composition_adjustment.c:1447-1456
    // NCBI reference (598d8ae6): c++/src/algo/blast/composition_adjustment/composition_adjustment.c:1525-1531
    /// The `-comp_based_stats` value of the setters (`None` when untouched): a mode 0 to 3,
    /// with the unified P-value (`u`) where the program takes it (`unified`). NCBI's redo reads
    /// a `UnifiedP` above 0 as unified P-values and any other value as none (a strategy can carry
    /// any `int`; the command line sets 1).
    pub(crate) fn composition_value(&self, unified: bool, program: &str) -> Result<Option<String>> {
        let unified_p = self.unified_p.unwrap_or(0);
        let Some(mode) = self.composition else {
            return Self::refuse_unless(unified_p <= 0, "UnifiedP", program).map(|()| None);
        };
        if !(0..=3).contains(&mode) || (unified_p > 0 && !unified) {
            return Err(unported(
                &format!("a search strategy with composition-based statistics {mode} (unified P {unified_p})"),
                program,
            ));
        }
        Ok(Some(format!(
            "{mode}{}",
            if unified_p > 0 { "u" } else { "" }
        )))
    }
}

/// `-import_search_strategy` (`RecoverSearchStrategy`, `SetOptionsForSavedStrategy`): the
/// arguments of the strategy's program for the strategy file named in `command` (or its bytes,
/// `source`, for a caller without a file), which the run then searches as any other: the
/// program's defaults with the strategy's options set on them in the file's order, and from the
/// command line only what NCBI extracts again. A strategy of another program is that program's
/// arguments where NCBI's output is that program's import with the running program's warnings
/// (blastn and blastx running a TBLASTX strategy, tblastx a BLASTX or BLASTN one: probes
/// `C.blastn.from.tblastx.db`, `C.blastx.from.tblastx.db`, `C.tblastx.from.blastx.db`,
/// `C.tblastx.from.blastn.db`); other pairs are refused. Arguments without a strategy are
/// returned as they are. The one import of the command line, the library API and LOSAT Web.
pub(crate) fn apply(
    command: Commands,
    source: Source<'_>,
    diagnostics: &mut dyn std::io::Write,
) -> Result<Commands> {
    use crate::algorithm::{blastn, blastp, blastx, tblastn, tblastx};
    match command {
        Commands::Blastn(args) if args.imports() => {
            import::<blastn::BlastnArgs>(args, source, diagnostics)
        }
        Commands::Blastp(args) if args.imports() => {
            import::<blastp::BlastpArgs>(args, source, diagnostics)
        }
        Commands::Blastx(args) if args.imports() => {
            import::<blastx::BlastxArgs>(args, source, diagnostics)
        }
        Commands::Tblastn(args) if args.imports() => {
            import::<tblastn::TblastnArgs>(args, source, diagnostics)
        }
        Commands::Tblastx(args) if args.imports() => {
            import::<tblastx::TblastxArgs>(args, source, diagnostics)
        }
        other => Ok(other),
    }
}

/// Where [`apply_in_run`] writes the error archive of an import that fails.
pub(crate) enum ErrorArchiveTo<'a> {
    /// The command line's output: its `-out` file, else its standard output.
    CommandLine,
    /// The bytes of a caller that names no file (the library API and LOSAT Web, which give the
    /// strategy's bytes): what the command line's output of the same arguments holds.
    Bytes(&'a mut Vec<u8>),
}

// NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:128-133
// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:913-929
/// [`apply`] at the start of a run, the one import of the command line, the library API and
/// LOSAT Web. NCBI reads the strategy inside `Run`, so an error of the import ends as the run's
/// later errors end: where the arguments' `-outfmt` text is 11 (`ArchiveHandle::with_outfmt_text`),
/// the error archive of the posts until then and of the error (`PrintErrorArchive`) is the output,
/// written to `archive`. (The run of an import that is done saves the import's warnings itself,
/// [`before_database`].) The library API's arguments have no `-outfmt` (its formats are named at
/// each call, after the strategy is read), so its import writes none.
pub(crate) fn apply_in_run(
    command: Commands,
    source: Source<'_>,
    diagnostics: &mut (dyn std::io::Write + Send),
    archive: ErrorArchiveTo<'_>,
) -> Result<Commands> {
    use crate::report::archive::{
        options::OptionInputs, write_run_error_archive, write_run_error_archive_into,
        ArchiveHandle, DiagTee, OptionsHandle,
    };
    let Some((program, arguments)) = arguments(&command) else {
        return Ok(command);
    };
    let outfmt = arguments.outfmt.to_os_string();
    let app = program.ncbi_name();
    let handle = ArchiveHandle::for_program(
        &OptionInputs::new(program, app),
        None,
        &OptionsHandle::default(),
    )
    .with_outfmt_text(crate::utils::os_bytes::os_str_bytes(&outfmt));
    if !handle.error_archive_enabled() {
        return apply(command, source, diagnostics);
    }
    let out = arguments.out.map(Path::to_path_buf);
    let mut diagnostics = DiagTee::new(diagnostics, handle.clone());
    apply(command, source, &mut diagnostics).inspect_err(|error| match archive {
        ErrorArchiveTo::CommandLine => {
            write_run_error_archive(Some(&handle), error, out.as_deref(), app, &outfmt)
        }
        ErrorArchiveTo::Bytes(bytes) => write_run_error_archive_into(&handle, error, bytes),
    })
}

/// Whether the command line of the program named `name` (NCBI's name) imports the strategy of its
/// `-import_search_strategy` ([`apply`]'s programs; the parsers of psiblast, rpsblast and
/// rpstblastn refuse the option).
pub(crate) fn imports_strategies(name: &str) -> bool {
    matches!(name, "blastn" | "blastp" | "blastx" | "tblastn" | "tblastx")
}

/// Whether the arguments `command` give a strategy that is not imported yet ([`apply`] imports
/// it).
pub(crate) fn imports(command: &Commands) -> bool {
    arguments(command).is_some()
}

/// The running program of the arguments `command` and what it takes of them before the database
/// arguments, where they give a strategy that is not imported yet.
fn arguments(command: &Commands) -> Option<(Program, EarlyArguments<'_>)> {
    fn of<A: StrategyArgs>(args: &A) -> Option<(Program, EarlyArguments<'_>)> {
        args.imports().then(|| (A::PROGRAM, args.early()))
    }
    match command {
        Commands::Blastn(args) => of(args),
        Commands::Blastp(args) => of(args),
        Commands::Blastx(args) => of(args),
        Commands::Tblastn(args) => of(args),
        Commands::Tblastx(args) => of(args),
        _ => None,
    }
}

/// The import of the running program `A`'s arguments.
fn import<A: StrategyArgs>(
    args: A,
    source: Source<'_>,
    diagnostics: &mut dyn std::io::Write,
) -> Result<Commands> {
    use crate::algorithm::{blastn::BlastnArgs, blastx::BlastxArgs, tblastx::TblastxArgs};
    use EProgram::{Blastn, Blastx, DiscMegablast, Megablast, Tblastx};
    let kept = args.kept();
    let program = A::PROGRAM.name();
    let start = start(
        &Command {
            path: &kept.path,
            source,
            program,
            override_query: kept.query.as_os_str() != "-",
            override_subject: kept.database.is_some(),
            use_index_set: kept.use_index,
        },
        A::PROGRAM,
        &kept.given,
        diagnostics,
    )?;
    let target = start.imported.program();
    if A::runs(target) {
        return import_as::<A>(start, kept, diagnostics);
    }
    match (A::PROGRAM, target) {
        (Program::Blastn | Program::Blastx, Tblastx) => {
            import_as::<TblastxArgs>(start, kept, diagnostics)
        }
        (Program::Tblastx, Blastx) => import_as::<BlastxArgs>(start, kept, diagnostics),
        (Program::Tblastx, Blastn | Megablast | DiscMegablast) => {
            import_as::<BlastnArgs>(start, kept, diagnostics)
        }
        _ => {
            let _ = diagnostics.write_all(&ImportRun::lines(
                &start.imported.warnings,
                start.app.ncbi_name(),
            ));
            Err(start.unported_program(program))
        }
    }
}

/// The import as the arguments of the program `T` (the running program's or, for another
/// program's strategy, that program's). The import's warnings are written when it is done, whether
/// it gives arguments or an error: NCBI has posted them by then, so that every later error of the
/// run comes after them. A command line's are on its standard error (its run saves them for the
/// archive, [`before_database`]); the library API and LOSAT Web take them only before an error, and
/// their runs write them first ([`ImportRun::post_warnings`], at each program's entry).
fn import_as<T: StrategyArgs>(
    mut start: Start,
    kept: Kept,
    diagnostics: &mut dyn std::io::Write,
) -> Result<Commands> {
    let imported = import_into::<T>(&mut start, kept);
    let _ = diagnostics.write_all(&ImportRun::lines(
        &start.imported.warnings,
        start.app.ncbi_name(),
    ));
    imported
}

// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:3800-3837
// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:2565-2572
fn import_into<T: StrategyArgs>(start: &mut Start, mut kept: Kept) -> Result<Commands> {
    // LOSAT's refusals of the import name the running application, also where it runs another
    // program's strategy with `T`'s engine.
    let app = start.app;
    let program = app.name();
    let mut out = T::defaults()?;
    let path = kept.path.clone();
    let parse_deflines = kept.parse_deflines;
    let query_loc = kept.query_loc.clone();
    let database = kept.database.take();
    let mb_index = std::mem::replace(&mut kept.mb_index, MbIndexRequest::None);
    // A command line writes the archive with `-outfmt 11` only; a caller that gives the strategy's
    // bytes names its formats at the run (`api::local_blast::ReportOutputs`).
    let archive = !start.imported.to_files
        || crate::blastinput::app::parse_formatting_string(crate::utils::os_bytes::os_str_bytes(
            &kept.outfmt,
        ))
        .is_ok_and(|choice| choice.number == crate::blastinput::app::output_format::ARCHIVE_FORMAT);
    out.keep(kept)?;
    let mut run = start.run(parse_deflines, query_loc.as_deref(), archive, program)?;
    let fields = out.fields();
    *fields.import_search_strategy = Some(path);
    // `CBlastDatabaseArgs` of the command line when it gives the database or the subjects, else
    // the strategy's database, its filters and its mask, or its subjects. The command line's
    // `-dbsize` is set after the strategy's options, unless the strategy's search space trumps
    // it.
    let mut cli_dbsize = None;
    match database {
        Some(given) => {
            *fields.db = given.db;
            *fields.subject = given.subject;
            *fields.subject_loc = given.subject_loc;
            *fields.db_filter = given.db_filter;
            *fields.db_mask = given.db_mask;
            cli_dbsize = given.dbsize;
        }
        None => {
            if let Some(name) = start.database() {
                *fields.db = Some(name.into());
                *fields.db_filter = start.db_filter();
                if let Some((algorithm, kind)) = start.db_mask() {
                    let value = match algorithm {
                        DbMaskAlgorithm::Id(id) => id.to_string(),
                        DbMaskAlgorithm::Key(key) => key,
                    };
                    match kind {
                        1 => fields.db_mask.db_soft_mask = Some(value.into()),
                        2 => fields.db_mask.db_hard_mask = Some(value.into()),
                        _ => {
                            return Err(unported(
                                "a search strategy with this database masking type",
                                program,
                            ))
                        }
                    }
                }
            }
            // Else the strategy's subjects. The Owner's decision F2-Q1 (2026-11-20 「Q1=C」,
            // PD-LOSAT-NCBI-DEFECTS exception 33): they are searched once with the command line's
            // `-num_threads`, as `-subject`'s records are, and the output is the `-num_threads 1`
            // output (NCBI searches them once per thread or aborts: its thread check reads only
            // the command line's `-subject`). The run keeps the threads: nothing here changes them
            // (`a_strategys_subjects_keep_the_threads_of_the_command_line`).
        }
    }
    out.set_task(start.imported.program().task_name());
    let mut collected = Collected::default();
    for setter in &start.imported.options.options.setters {
        if collected.take(setter) {
            continue;
        }
        let fields = out.fields();
        match setter {
            Setter::EffectiveSearchSpace(n) => {
                *fields.searchsp = Some(*n);
                run.searchsp_from_strategy = true;
            }
            Setter::DbLength(n) => *fields.dbsize = Some(*n),
            // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:3832-3835
            // The value as the file gives it: one below 1 meets the options' check after the
            // import (`FormattingArgs::hitlist_start_count`).
            Setter::HitlistSize(n) => fields.formatting.hitlist_start = Some(*n),
            other => {
                if !out.set(other, app)? {
                    return Err(Start::unported_setter(other, program));
                }
            }
        }
    }
    // `CMbIndexArgs` of the command line, after the strategy's options: the index it names, else
    // the strategy's (a new-style index by its name). The index is searched by blastn's loader
    // of a database (`blast_engine::mb_index`), which LOSAT runs for blastn's searches of a
    // database only.
    run.index_without_name = mb_index == MbIndexRequest::NoName;
    let index = mb_index.run_index(collected.index.take());
    if index.is_some() && (T::PROGRAM != Program::Blastn || out.fields().db.is_none()) {
        return Err(unported(
            "a search strategy with a MegaBLAST database index (ForceMbIndex) outside a BLASTN search of a database",
            program,
        ));
    }
    run.mb_index = index;
    out.finish(collected, &run)?;
    let fields = out.fields();
    if fields.searchsp.is_none() {
        if let Some(size) = cli_dbsize {
            *fields.dbsize = Some(size);
        }
    }
    *fields.import = Some(run);
    Ok(out.into_command())
}

/// The arguments of `losat <name>` with nothing else given (a program's defaults).
pub(crate) fn defaults_of(name: &str) -> Result<Commands> {
    let cli: crate::cli::Cli = crate::cli::try_parse_from(["losat", name])?;
    Ok(cli.command)
}
