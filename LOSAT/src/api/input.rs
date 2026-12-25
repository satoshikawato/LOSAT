//! The inputs of a search: FASTA records in memory, read by the program's own reader.
//!
//! The command line reads its `-query` and `-subject` files with NCBI's FASTA reader
//! (`CBlastFastaInputSource`, ported in `blastinput::fasta_reader`); the library API reads
//! bytes with the same reader and the same flags, so a search of the records it returns is the
//! search of the files that hold those bytes (LOSAT Web ABI v2 `register`, docs/web/abi_v2.md
//! §4, reads them the same way).
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_fasta_input.cpp:316-361
#![warn(missing_docs, unused)]

use super::error::Error;
use super::program::Program;
use super::search::Search;
use crate::blastinput::fasta_reader::{
    read_all, read_queries, FastaInputSource, FastaRecord, ParseErrorCode, QueryRecords, ReadError,
    ReaderConfig,
};
use crate::blastinput::input_files::{open_file_input, read_to_failure};
use crate::blastinput::query_batch::QueryReading;
use crate::cli::Commands;

/// Which input of a search a FASTA holds. The reader's flags and the generated local IDs
/// (`Query_N`, `Subject_N`) depend on it.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Role {
    /// The `-query` input.
    Query,
    /// The `-subject` input.
    Subject,
}

// NCBI reference (598d8ae6): c++/src/app/blast/blastp_app.cpp:202-216
// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_scope_src.cpp:78-80
/// Whether the program reads the input of `role` as protein (`fAssumeProt`) or nucleotide
/// (`fAssumeNuc`) sequences.
pub(super) fn is_protein(program: Program, role: Role) -> bool {
    match (program, role) {
        (Program::Blastn, _) | (Program::Tblastx, _) => false,
        (Program::Blastp | Program::Psiblast, _) => true,
        (Program::Tblastn, Role::Query) => true,
        (Program::Tblastn, Role::Subject) => false,
        (Program::Blastx, Role::Query) => false,
        (Program::Blastx, Role::Subject) => true,
    }
}

/// A query that a file holds in place of FASTA records (`Inputs::pssm`, `Inputs::msa`): the
/// search reads the file as the command line reads its `-in_pssm` or `-in_msa`, and the one query
/// is the sequence it gives.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum QueryFile<'a> {
    /// A PSSM file (`-in_pssm` of psiblast and tblastn).
    Pssm(&'a std::path::Path),
    /// A multiple sequence alignment (`-in_msa` of psiblast), made into the query's PSSM.
    Alignment(&'a std::path::Path),
}

impl<'a> QueryFile<'a> {
    /// The file.
    pub(crate) fn path(self) -> &'a std::path::Path {
        match self {
            QueryFile::Pssm(path) | QueryFile::Alignment(path) => path,
        }
    }
}

/// The files of a search that show its input records as its reader gives them: the BLAST archive
/// (outfmt 11) and the search strategy (`-export_search_strategy`). The command line's reader keeps
/// the deflines for either (`ReaderConfig::with_defline`), and only the archive's list of the
/// `-subject` records answers two records of one weak id family (`ReaderConfig::with_archive`):
/// a run that writes the strategy alone reads as the command line's reader of that run does. A
/// reading without them (`read_inputs`) reads those records as the archive's reader does, and the
/// search refuses them where it writes another format (`check_subject_id_families`).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct RecordFiles {
    /// The search writes the BLAST archive (outfmt 11).
    pub archive: bool,
    /// The search writes a search strategy file (`-export_search_strategy`).
    pub strategy: bool,
    /// The search writes the BLAST archive besides what its argv asks for (LOSAT Web's every run,
    /// stream 13 of docs/web/abi_v2.md §5): the records keep what the archive shows of them, and
    /// are read and refused as the argv's own reader reads and refuses them. The archive of a
    /// record that the reader of `-outfmt 11` refuses fails alone (`archive_records_refusal`).
    pub unasked_archive: bool,
}

impl RecordFiles {
    /// The files of a search that writes the archive (`archive`) and the strategy (`strategy`).
    pub fn new(archive: bool, strategy: bool) -> Self {
        Self {
            archive,
            strategy,
            unasked_archive: false,
        }
    }

    /// Whether the records keep their deflines and, where a range cuts them, their whole letters:
    /// the search writes the archive or the strategy.
    pub fn keeps_deflines(self) -> bool {
        self.archive || self.strategy || self.unasked_archive
    }

    /// Whether the records keep their deflines for the archive that the argv does not ask for alone
    /// (`unasked_archive`, neither `archive` nor `strategy`): the reader refuses nothing for that
    /// archive, which fails alone where it cannot write a record. Where the argv asks for the
    /// archive or the strategy, the reader refuses as the command line's reader of the argv does.
    pub(crate) fn for_unasked_archive_only(self) -> bool {
        self.unasked_archive && !self.archive && !self.strategy
    }
}

/// The reader configuration of the command line for the input of `role`: the program's flags,
/// and NCBI's data loaders on (the command line without `.ncbirc` or `DATA_LOADERS`) or as the
/// application's settings give them (`data_loaders`, `ApplicationSettings::data_loaders`).
/// `files` is what the search writes of the records ([`RecordFiles`]), or `None` where its
/// formats are not known yet (`read_inputs`).
fn reader_config(
    program: Program,
    role: Role,
    files: Option<RecordFiles>,
    data_loaders: bool,
) -> ReaderConfig {
    let name = program.reader_name();
    let protein = is_protein(program, role);
    let config = match role {
        Role::Query => ReaderConfig::query(name, protein, data_loaders),
        Role::Subject => ReaderConfig::subject(name, protein, data_loaders),
    };
    match files {
        // The archive (outfmt 11) shows each record's defline as it is written, and the formats of
        // the searches of the records are not known here (`check_archive_inputs`,
        // `check_subject_id_families`).
        None => config.with_defline(true).with_archive_unknown(),
        // The command line's reader, which keeps the deflines for the archive and the strategy and
        // refuses as it reads what the archive cannot write (`refuse_range_in_archive`).
        Some(files) => config.with_record_files(files),
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/readers/fasta.cpp:633-640
// LOSAT's archive does not write this Seq-hist alignment of a record with a range; the command
// line's reader refuses such a record as it reads it.
/// The refusal of a search that writes the BLAST archive of records with a range in their first
/// word under `-parse_deflines` (`archive_records_refusal`). Every search of read records that
/// writes the archive checks them (`run::check_inputs`, with a reader error that comes first).
/// The refusal comes with the input of the refused record.
pub(super) fn check_archive_inputs(
    program: Program,
    inputs: Inputs<'_>,
) -> Result<(), (Error, Role)> {
    match ranged_input(inputs.query, inputs.subject) {
        Some(role) => Err((Error::search(&ranged_refusal(program, role)), role)),
        None => Ok(()),
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/readers/fasta.cpp:633-640
/// The refusal (`refuse_range_in_archive`) of the BLAST archive (outfmt 11) of a search of
/// `program` over the records `query` and `subject` (none for a database) read under
/// `-parse_deflines` by a reader that did not refuse them (`ReaderConfig::with_archive_unknown`, or
/// the reader of a run without the archive): the first record whose first word had a range
/// (`BelievedIds::ranged`), of the subjects, then of the queries, as the command line reads the
/// subjects before the queries (NCBI's `InitializeSubject` before the first query batch, a
/// subject's reader error first). The one check of the library's searches
/// (`check_archive_inputs`) and of LOSAT Web's archive of a run that does not ask for it, which
/// fails alone (`web_adapter::archive_records_refusal`).
pub fn archive_records_refusal(
    program: Program,
    query: &[FastaRecord],
    subject: &[FastaRecord],
) -> anyhow::Result<()> {
    match ranged_input(query, subject) {
        Some(role) => Err(ranged_refusal(program, role)),
        None => Ok(()),
    }
}

/// The input of the first record of `archive_records_refusal`, in its order: the subjects, then
/// the queries.
fn ranged_input(query: &[FastaRecord], subject: &[FastaRecord]) -> Option<Role> {
    [(Role::Subject, subject), (Role::Query, query)]
        .into_iter()
        .find(|(_, records)| {
            records
                .iter()
                .any(|record| record.believed().is_some_and(|believed| believed.ranged))
        })
        .map(|(role, _)| role)
}

/// `archive_records_refusal`'s refusal of a record of the input `role`.
fn ranged_refusal(program: Program, role: Role) -> anyhow::Error {
    use crate::blastinput::fasta_reader::believed::refuse_range_in_archive;
    let role = match role {
        Role::Subject => "subject",
        Role::Query => "query",
    };
    refuse_range_in_archive(role, program.reader_name())
}

// No NCBI counterpart: NCBI's reader reads for one format; the command line's reader of a run that
// does not write the archive refuses these records as it reads them (`believed::duplicate_id`).
/// The refusal of a search that writes a format other than the BLAST archive (outfmt 11) of two
/// `-subject` records of one weak id family under `-parse_deflines` (a name with and without an
/// accession, an accession with and without a version), with the message of the command line's
/// reader of that format, which refuses the second as it reads it. The reader of `read_inputs`,
/// which does not know the formats, reads them as the archive's reader does: only the archive's
/// list of the records answers them (`report::db_subject::archive_listed`). The records are
/// checked in their order as that reader checks them, each id after the ids before it. Every
/// search of read records checks them (`run::check_inputs`, with a reader error that comes first).
pub(super) fn check_subject_id_families(program: Program, inputs: Inputs<'_>) -> Result<(), Error> {
    use crate::blastinput::fasta_reader::believed::{duplicate_id, SeenIdSet};
    let name = program.reader_name();
    let mut seen = SeenIdSet::default();
    for record in inputs.subject {
        let Some(believed) = record
            .source
            .as_ref()
            .and_then(|source| source.believed.as_deref())
        else {
            continue;
        };
        if let Some(refusal) = duplicate_id(&believed.ids, &mut seen, "subject", name, name, false)
        {
            return Err(Error::search(&refusal));
        }
    }
    Ok(())
}

// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_input.cpp:146-152
/// Reads every record of a FASTA input, as the command line reads the file named by `-query`
/// or `-subject` of `program`: the same reader, the same flags, the same generated local IDs.
///
/// Every record the reader returns is kept, records without residues and a first record
/// without a defline included. The reader's messages about a record stay with it
/// (`FastaRecord::warnings`) and a search writes them where the command line writes them, so
/// a search of the records is the command line's search of the file. An input of white space
/// only has no record. A reader error is the command line's message (`Error::Input`).
pub fn read_fasta(program: Program, role: Role, bytes: &[u8]) -> Result<Vec<FastaRecord>, Error> {
    read_source(
        FastaInputSource::from_bytes(bytes, reader_config(program, role, None, true)),
        role,
    )
    .map_err(Error::from)
}

/// Reads every record of an input source; a reader error is the command line's message: the
/// subjects end as `GetAllSeqs` ends (`ReadError::into_all_seqs_error`), the queries as a batch of
/// queries ends (`ReadError::into_app_error`, `GetNextSeqBatch` rethrows the reader's exception).
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_input.cpp:205-214
fn read_source<R: std::io::Read>(
    mut source: FastaInputSource<R>,
    role: Role,
) -> Result<Vec<FastaRecord>, InputError> {
    read_all(&mut source, &mut |_| Ok(())).map_err(|error| {
        InputError(match role {
            Role::Query => error.into_app_error(),
            Role::Subject => error.into_all_seqs_error(),
        })
    })
}

/// The error of a reading of a search's inputs ([`read_search_inputs`]), as the program ends with
/// it: `Error::Input` holds its text without the line end, which alone tells NCBI's message from
/// LOSAT's own refusal after the lines of a run (`super::error::after_lines`).
#[derive(Debug)]
pub struct InputError(anyhow::Error);

impl InputError {
    /// The text as a run's error has it (`super::error::chain_bytes`): with its line end where the
    /// command line writes it as it is, without one where it writes `Error: ` before it.
    pub fn text(&self) -> Vec<u8> {
        super::error::chain_bytes(&self.0)
    }

    /// The error after `lines`, the warnings that the command line has written before it
    /// (`super::error::after_lines`).
    pub(crate) fn after(&self, lines: &[u8]) -> Error {
        super::error::input_after_lines(lines, self.text())
    }
}

impl From<InputError> for Error {
    fn from(error: InputError) -> Self {
        error.after(&[])
    }
}

// NCBI reference (598d8ae6): c++/src/corelib/ncbiargs.cpp:615-619
/// The bytes of the file `path`, as the command line opens and reads its `-query` or `-subject`
/// argument: the same message for a file that does not open (`Error::Input`), a file named `.gz`,
/// `.bz2` or `.zst` is inflated (`PD-LOSAT-CLI-NONSEARCH-DIFFERENCES`, exception 8), and a read
/// that fails ends the bytes, as it ends the command line's input: a directory gives no byte (the
/// command line's query of a directory is empty). `read_fasta` and `read_inputs` read the bytes.
pub fn read_input_file(role: Role, path: &std::path::Path) -> Result<Vec<u8>, Error> {
    let name = match role {
        Role::Query => "query",
        Role::Subject => "subject",
    };
    let mut file = open_file_input(path, name)
        .map_err(|error| Error::Input(super::error::input_bytes(&error)))?;
    Ok(read_to_failure(&mut file))
}

// NCBI reference (598d8ae6): c++/src/app/blast/blastn_app.cpp:188-213
/// Reads the query and subject FASTA bytes of `search`, as the command line reads its `-query`
/// and `-subject` files: the records that `read_fasta` gives, and with `-parse_deflines` in the
/// search's argv the ids of their deflines. The subjects come first, in one scope of ids with the
/// queries, as NCBI reads them: a query and a subject with one id are one sequence to the reports.
///
/// A search with `-parse_deflines` takes its records from here; a search of a database gives no
/// subject bytes. Returns `(query, subject)`: every query record, or the reader's error
/// (`Error::Input`) where a query record does not read, before any search. [`read_input_records`]
/// keeps the query records read before that error, and the error, which a search of them meets
/// where the command line meets it: after the reports of the query batches before.
pub fn read_inputs(
    search: &Search,
    query: &[u8],
    subject: &[u8],
) -> Result<(Vec<FastaRecord>, Vec<FastaRecord>), Error> {
    let mut records = read_input_records(search, query, subject)?;
    // The records leave their ids here: a query that the scope found as a subject record with
    // other contents is refused, as no search of them could resolve it.
    if let Some(scope) = records.id_scope.as_deref().filter(|scope| scope.differs()) {
        refuse_subject_finds(
            scope,
            search.program().reader_name(),
            &mut records.query,
            &mut records.query_end,
        );
    }
    match records.query_end {
        QueryEnd::Error(error) => Err(Error::Input(error.message)),
        QueryEnd::Input | QueryEnd::BlankLines => Ok((records.query, records.subject)),
    }
}

// NCBI reference (598d8ae6): c++/src/app/blast/blastn_app.cpp:277-279
/// Reads the query and subject FASTA bytes of `search` as [`read_inputs`] does, and keeps how the
/// reading of the query ended ([`QueryEnd`]): the command line reads its queries one batch at a
/// time, so a query record that its reader cannot read ends the run in the batch that reads it,
/// after the reports of the batches before (line WQA's D10, 2026-11-19). The records are those
/// read before the end; a search of [`InputRecords::inputs`] (or of [`Inputs::query_end`]) meets
/// the end where the command line meets it. A subject's error fails here, as the command line
/// reads every subject before the first query. A subject record whose refusal depends on the
/// format (under `-parse_deflines`, an id with a range for the archive, outfmt 11, and two records
/// of one weak id family for the other formats) is read here and refused by the search
/// (`Error::Search`), which knows the formats; a reader error of a later record is returned here
/// first.
pub fn read_input_records(
    search: &Search,
    query: &[u8],
    subject: &[u8],
) -> Result<InputRecords, Error> {
    read_search_inputs(
        search.program(),
        &search.any_subject(),
        None,
        true,
        query,
        subject,
    )
    .map_err(Error::from)
}

/// The records of a search's inputs as the command line reads its `-query` and `-subject` files
/// ([`read_input_records`]).
#[derive(Debug, Clone, Default)]
pub struct InputRecords {
    /// The query records read before the end of the query input (`query_end`).
    pub query: Vec<FastaRecord>,
    /// How the reading of the query ended after `query`.
    pub query_end: QueryEnd,
    /// The subject records.
    pub subject: Vec<FastaRecord>,
    /// With `-parse_deflines`, the ids of both readings (`read_search_inputs`), which the search
    /// of these records keeps as the command line keeps its readers' (`set_id_scope`): it resolves
    /// a query that the scope found as a subject record with other contents, as the command line
    /// does (line RG-XT item X7-6).
    pub(crate) id_scope: Option<std::sync::Arc<crate::seqid::id_scope::IdScope>>,
}

impl InputRecords {
    /// The query records against the subject records ([`Inputs::new`]), with the query's end
    /// and the ids of their reading.
    pub fn inputs(&self) -> Inputs<'_> {
        Inputs {
            id_scope: self.id_scope.as_ref(),
            ..Inputs::new(&self.query, &self.subject).query_end(&self.query_end)
        }
    }

    /// The query records against the BLAST database `name` ([`Inputs::database`]), with the
    /// query's end and the ids of their reading.
    pub fn database<'a>(&'a self, name: &'a str) -> Inputs<'a> {
        Inputs {
            id_scope: self.id_scope.as_ref(),
            ..Inputs::database(&self.query, name).query_end(&self.query_end)
        }
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_input.cpp:140-152
/// How the reading of a query input ended after its records ([`InputRecords::query_end`]): what
/// the command line's query batches meet after the last record read. A search meets it in the
/// batch being read when the records run out before the batch reaches its size, and else in a
/// batch of its own.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub enum QueryEnd {
    /// The end of the input (`CBlastInput::End()`); an input of white space only has no record
    /// and is NCBI's `Query is Empty!` (`IsIStreamEmpty`).
    #[default]
    Input,
    /// Blank and comment lines where the reader expected a record (`eEOF`): the batch being read
    /// ends there. An input that has nothing else gives a first batch without a query, NCBI's
    /// `Empty CBlastQueryVector` (`LOSAT engine error: Empty CBlastQueryVector`).
    BlankLines,
    /// The reader's error on the record after the records read: the run ends with it in that
    /// record's batch.
    Error(QueryError),
}

/// The reader's error on a query record ([`QueryEnd::Error`]): the command line's message, and
/// the reader's messages about the record that it wrote before the error.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct QueryError {
    /// The command line's message without its last newline (`Error::Input`'s bytes).
    message: Vec<u8>,
    /// The reader's messages about the record, before the error.
    warnings: Vec<u8>,
    failure: ReadFailure,
}

/// A reader error as data, so that each search of the records meets the same error
/// (`QueryError::read_error`).
#[derive(Debug, Clone, PartialEq, Eq)]
enum ReadFailure {
    /// `ReadError::Parse`.
    Parse {
        code: ParseErrorCode,
        message: String,
        line: u64,
    },
    /// `ReadError::Unsupported`, LOSAT's refusal: its text (a `NativeError`'s bytes), and its
    /// exit status where it is a `NativeError`.
    Refused { exit: Option<i32>, text: Vec<u8> },
}

impl QueryError {
    fn new(error: ReadError, warnings: Vec<u8>) -> Self {
        let failure = match &error {
            ReadError::Parse {
                code,
                message,
                line,
            } => ReadFailure::Parse {
                code: *code,
                message: message.clone(),
                line: *line,
            },
            ReadError::Unsupported(refusal) => {
                match refusal.downcast_ref::<crate::cli::NativeError>() {
                    Some(native) => ReadFailure::Refused {
                        exit: Some(native.exit),
                        text: native.text().into_owned(),
                    },
                    None => ReadFailure::Refused {
                        exit: None,
                        text: format!("{refusal:#}").into_bytes(),
                    },
                }
            }
            // The messages of the records are kept, not written: no write fails here.
            ReadError::Write(error) => ReadFailure::Refused {
                exit: None,
                text: error.to_string().into_bytes(),
            },
        };
        let message = super::error::input_bytes(&error.into_app_error());
        Self {
            message,
            warnings,
            failure,
        }
    }

    /// The command line's message, without its last newline: what [`read_inputs`] fails with
    /// (`Error::Input`).
    pub fn message(&self) -> &[u8] {
        &self.message
    }

    /// The reader's error, as the reader gave it.
    fn read_error(&self) -> ReadError {
        match &self.failure {
            ReadFailure::Parse {
                code,
                message,
                line,
            } => ReadError::Parse {
                code: *code,
                message: message.clone(),
                line: *line,
            },
            ReadFailure::Refused {
                exit: Some(exit),
                text,
            } => ReadError::Unsupported(
                crate::cli::NativeError {
                    exit: *exit,
                    message: text.clone(),
                }
                .into(),
            ),
            ReadFailure::Refused { exit: None, text } => {
                ReadError::Unsupported(anyhow::anyhow!("{}", String::from_utf8_lossy(text)))
            }
        }
    }

    /// The reader's messages about the record before the error, which the search writes before
    /// the error.
    pub(crate) fn warnings(&self) -> &[u8] {
        &self.warnings
    }

    /// The error as the programs end with it (`ReadError::into_app_error`).
    pub(crate) fn app_error(&self) -> anyhow::Error {
        self.read_error().into_app_error()
    }
}

impl std::fmt::Display for QueryError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(&String::from_utf8_lossy(&self.message))
    }
}

impl QueryEnd {
    /// The end of the command line's reading of the queries (`fasta_reader::read_queries`).
    fn of(end: crate::blastinput::fasta_reader::QueryEnd) -> Self {
        use crate::blastinput::fasta_reader::QueryEnd as Read;
        match end {
            Read::Input => QueryEnd::Input,
            Read::EofError => QueryEnd::BlankLines,
            Read::Error { error, warnings } => QueryEnd::Error(QueryError::new(error, warnings)),
        }
    }

    /// The reading that a program's search meets after the records (`QueryReading`): the records
    /// of an input read to its end are `QueryReading::Records` (no record: `Query is Empty!`).
    pub(crate) fn reading(&self) -> QueryReading {
        match self {
            QueryEnd::Input => QueryReading::Records,
            QueryEnd::BlankLines => QueryReading::BlankLines,
            QueryEnd::Error(error) => QueryReading::Error {
                error: error.read_error(),
                warnings: error.warnings.clone(),
            },
        }
    }

    /// Whether the end is the end of the input: records without one are NCBI's `Query is Empty!`
    /// where a program checks it before its batches (`run_local` of TBLASTN and BLASTX).
    pub(crate) fn is_input(&self) -> bool {
        matches!(self, QueryEnd::Input)
    }
}

/// The query records of `bytes` as the command line reads its `-query` file with `config`, and
/// how the reading ended: NCBI's `IsIStreamEmpty` first (white space only: no record, the end of
/// the input), then the batches' reading (`fasta_reader::read_queries`), which stops at the
/// reader's first error. LOSAT Web's `register` reads a query so (`web_adapter`).
pub fn read_query_records(bytes: &[u8], config: ReaderConfig) -> (Vec<FastaRecord>, QueryEnd) {
    read_query_source(FastaInputSource::from_bytes(bytes, config), bytes)
}

/// `read_query_records` of a source made of `bytes`.
fn read_query_source<R: std::io::Read>(
    mut source: FastaInputSource<R>,
    bytes: &[u8],
) -> (Vec<FastaRecord>, QueryEnd) {
    if crate::blastinput::input_files::is_blank(bytes) {
        return (Vec::new(), QueryEnd::Input);
    }
    let QueryRecords { records, end } = read_queries(&mut source);
    (records, QueryEnd::of(end))
}

/// Whether the arguments `command` have `-parse_deflines`: a search that reads the ids of the
/// deflines, whose query and subjects are read together for its arguments (`read_search_inputs`).
pub fn parse_deflines_of(command: &Commands) -> bool {
    match command {
        Commands::Blastp(args) => args.parse_deflines,
        Commands::Tblastn(args) => args.parse_deflines,
        Commands::Blastn(args) => args.parse_deflines,
        Commands::Tblastx(args) => args.parse_deflines,
        Commands::Blastx(args) => args.parse_deflines,
        Commands::Psiblast(args) => args.parse_deflines,
        Commands::Rpsblast(_)
        | Commands::Deltablast(_)
        | Commands::Rpstblastn(_)
        | Commands::Makedb(_)
        | Commands::Rpsbproc(_) => false,
    }
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:162-236 (cited at
// `believed::refused_id`)
/// Whether the arguments `command` search a BLAST database (`-db`; rpsblast and rpstblastn always),
/// whose query reader refuses a query `gnl|BL_ORD_ID|n` (`ReaderConfig::database`): a `-subject`
/// search's does not. LOSAT Web's *validation* reports it, and its reader of each input takes it
/// (`web/adapter`, docs/web/abi_v2.md §4, §9).
pub fn database_of(command: &Commands) -> bool {
    match command {
        Commands::Blastp(args) => args.db.is_some(),
        Commands::Tblastn(args) => args.db.is_some(),
        Commands::Blastn(args) => args.db.is_some(),
        Commands::Tblastx(args) => args.db.is_some(),
        Commands::Blastx(args) => args.db.is_some(),
        Commands::Psiblast(args) => args.db.is_some(),
        Commands::Deltablast(args) => args.db.is_some(),
        Commands::Rpsblast(_) | Commands::Rpstblastn(_) => true,
        Commands::Makedb(_) | Commands::Rpsbproc(_) => false,
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_input.cpp:67-72
/// The `-strand` value of the arguments `command`, for the programs that have the option.
fn strand_of(command: &Commands) -> Option<&str> {
    match command {
        Commands::Blastn(args) => Some(args.strand.as_str()),
        Commands::Blastx(args) => Some(args.strand.as_str()),
        Commands::Tblastx(args) => Some(args.strand.as_str()),
        _ => None,
    }
}

/// The query and subject FASTA bytes of a search of `program` with the parsed arguments `command`
/// (the command line's, of that program), read as the command line reads its `-query` and
/// `-subject` files: the reader of `read_fasta`, with `-parse_deflines` the ids of the deflines,
/// read in one scope of ids, the subjects first, and the query's `-strand`. `files` is whether the
/// search writes the BLAST archive (outfmt 11) or a search strategy ([`RecordFiles`]), whose
/// Bioseqs show the deflines as read: the reader keeps them then, and refuses an id with a range as
/// it reads it, as the command line's reader does (`refuse_range_in_archive`), but for an archive
/// that the argv does not ask for (`RecordFiles::unasked_archive`); two subject records
/// of one weak id family are read for the archive alone. `None` where the formats are not known yet
/// (`read_inputs`): every defline is kept, and the search refuses such a record when it writes the
/// archive (`check_archive_inputs`); two subject records of one weak id family are read, and the
/// search refuses them when it writes another format (`check_subject_id_families`).
/// `data_loaders` is whether NCBI's data loaders are on (`ApplicationSettings::data_loaders` of
/// the search's start; the library reads with them on, `CallStart::settings`), under which the
/// reader refuses a first line that NCBI would fetch as a Seq-id and without which it reads that
/// line as data. A subject's reader error is the command line's (`InputError`); the
/// query keeps the records read before its reader's error and the error (`QueryEnd`), which the
/// search meets in its batch, as the command line's batches read the queries
/// (`read_query_records`). The one reading of `read_input_records` and LOSAT Web's
/// `register_inputs` (`web/adapter`, docs/web/abi_v2.md §4).
pub fn read_search_inputs(
    program: Program,
    command: &Commands,
    files: Option<RecordFiles>,
    data_loaders: bool,
    query: &[u8],
    subject: &[u8],
) -> Result<InputRecords, InputError> {
    let parse_deflines = parse_deflines_of(command);
    let database = database_of(command);
    let scope = parse_deflines.then(|| std::sync::Arc::new(crate::seqid::id_scope::IdScope::new()));
    let source = |role: Role, bytes| {
        let config = reader_config(program, role, files, data_loaders)
            .with_parse_deflines(parse_deflines)
            .with_database(database);
        let config = match strand_of(command) {
            Some(strand) if role == Role::Query => config.with_strand(strand),
            _ => config,
        };
        let mut source = FastaInputSource::from_bytes(bytes, config);
        source.set_id_scope(scope.clone());
        source
    };
    let subject = read_source(source(Role::Subject, subject), Role::Subject)?;
    let (query, query_end) = read_query_source(source(Role::Query, query), query);
    Ok(InputRecords {
        query,
        query_end,
        subject,
        id_scope: scope,
    })
}

/// Sets the ids of the reading of a search's records (`InputRecords::id_scope`) as the program's
/// `id_scope` in its arguments `command`, as the command line's readers set it: the search resolves
/// the finds of its `-subject` records in them (`query_batch::SubjectFinds::resolve`), as the
/// command line does. The programs without a `-subject` scope keep their arguments. `api::run`'s
/// call and LOSAT Web's run (`web/adapter`) set it; no search of them adds a record to it.
pub fn set_id_scope(
    command: &mut Commands,
    scope: Option<&std::sync::Arc<crate::seqid::id_scope::IdScope>>,
) {
    match command {
        Commands::Blastp(args) => args.id_scope = scope.cloned(),
        Commands::Psiblast(args) => args.id_scope = scope.cloned(),
        Commands::Blastn(args) => args.id_scope = scope.cloned(),
        Commands::Tblastx(args) => args.id_scope = scope.cloned(),
        Commands::Tblastn(args) => args.id_scope = scope.cloned(),
        Commands::Blastx(args) => args.id_scope = scope.cloned(),
        Commands::Rpsblast(_)
        | Commands::Deltablast(_)
        | Commands::Rpstblastn(_)
        | Commands::Makedb(_)
        | Commands::Rpsbproc(_) => {}
    }
}

// NCBI reference (598d8ae6): c++/src/objmgr/data_source.cpp:1439-1471 (cited at
// `IdScope::add_record`: the scope finds a subject's id among the queries)
/// The query records `query` (their reading's end `end`) of `read_inputs` under `-parse_deflines`,
/// where the scope `scope` found a query as a subject record with other contents
/// (`IdScope::differs`): `read_inputs` returns the records without the scope of their reads, so no
/// search of them could resolve such a find (`query_batch::SubjectFinds::resolve`), and LOSAT
/// refuses it here (`subject_find_end`): the first such query ends the reading, the records before
/// it are kept. Rare: an ordinary reading never comes here.
#[cold]
#[inline(never)]
fn refuse_subject_finds(
    scope: &crate::seqid::id_scope::IdScope,
    program: &str,
    query: &mut Vec<FastaRecord>,
    end: &mut QueryEnd,
) {
    if let Some((at, refused)) = subject_find_end(scope, program, query) {
        query.truncate(at);
        *end = refused;
    }
}

// NCBI reference (598d8ae6): c++/src/objmgr/data_source.cpp:1439-1471 (cited at
// `IdScope::add_record`: the scope finds a subject's id among the queries)
/// The first query of `query` that the scope `scope`, of one reading of the queries and the
/// subjects under `-parse_deflines`, found as a subject record with other contents, and how the
/// query records end there: LOSAT's refusal of that query, in today's words
/// (`id_scope::subject_find_refusal`, `program`'s), as the command line's reader refused it
/// before line RG-XT item X7-6, which ends the reading at the query as a reader's error on it
/// ends it (`QueryEnd::Error`), the query's reader messages with it. The one refusal of such a
/// query of records without the scope of their reading: `read_inputs` returns it
/// (`refuse_subject_finds`), and a search of records of two readings meets it where it meets a
/// reader's error on a query (`run::check_inputs`). None where the scope finds no such query.
#[cold]
#[inline(never)]
pub(super) fn subject_find_end(
    scope: &crate::seqid::id_scope::IdScope,
    program: &str,
    query: &[FastaRecord],
) -> Option<(usize, QueryEnd)> {
    use crate::seqid::id_scope::Collision;
    let (at, id) = query.iter().enumerate().find_map(|(at, record)| {
        let believed = record.believed()?;
        match scope.collision(&believed.ids, "query") {
            Collision::Differs { id } => Some((at, believed.ids.get(id)?)),
            Collision::None | Collision::Shared(_) => None,
        }
    })?;
    let error = ReadError::Unsupported(crate::seqid::id_scope::subject_find_refusal(id, program));
    let warnings = query[at].warnings.clone();
    Some((at, QueryEnd::Error(QueryError::new(error, warnings))))
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:162-236 (cited at
// `believed::refused_id`)
/// The first query of `query` whose ids name a database ordinal (`gnl|BL_ORD_ID|n`), and how the
/// query records of a search of a BLAST database end there: records read for either kind of
/// subject (`Search::any_subject`: a `-subject` search's reader, which keeps such a query) meet
/// the refusal of the reader of the command line's `-db` search (`believed::refused_id`, in
/// `program`'s words), which ends the reading at the query as a reader's error on it ends it
/// (`QueryEnd::Error`), with the messages of the query's defline (`defline_messages`), where
/// `run::check_inputs` meets it. None where no query has such an id.
pub(super) fn database_ordinal_end(
    program: Program,
    query: &[FastaRecord],
) -> Option<(usize, QueryEnd)> {
    query.iter().enumerate().find_map(|(at, record)| {
        let refusal = crate::blastinput::fasta_reader::believed::refused_id(
            &record.believed()?.ids,
            "query",
            true,
            "-parse_deflines",
            program.reader_name(),
        )?;
        let error = ReadError::Unsupported(refusal);
        let warnings = defline_messages(program, record);
        Some((at, QueryEnd::Error(QueryError::new(error, warnings))))
    })
}

/// The messages of the defline of `record` (a query of `program` read under `-parse_deflines`),
/// which its messages start with: the command line's reader of a `-db` search refuses a query
/// `gnl|BL_ORD_ID|n` as it parses the defline (`reader::parse_believed_def_line`), before the
/// record's data lines and the messages of its title, which the reader posts at the record's end
/// (`assemble_seq`), so it writes those of the Seq-id parser only. Their count is that of the lines
/// the parser posts for the defline alone (their text names the record's line, which the record's
/// own messages hold). None for a record whose reader did not keep its defline.
fn defline_messages(program: Program, record: &FastaRecord) -> Vec<u8> {
    let Some(defline) = record
        .source
        .as_ref()
        .map(|source| source.defline.as_slice())
        .filter(|defline| !defline.is_empty())
    else {
        return Vec::new();
    };
    let mut lines = 0;
    // The reader posts each message as a line (`parse_believed_def_line`).
    let _ = crate::blastinput::fasta_reader::believed::parse_believed_defline(
        defline,
        is_protein(program, Role::Query),
        program.reader_name(),
        0,
        &mut |message: &[u8]| {
            lines += 1 + message.iter().filter(|&&byte| byte == b'\n').count();
        },
    );
    let end = match lines {
        0 => 0,
        lines => record
            .warnings
            .iter()
            .enumerate()
            .filter(|&(_, &byte)| byte == b'\n')
            .nth(lines - 1)
            .map_or(record.warnings.len(), |(at, _)| at + 1),
    };
    record.warnings[..end].to_vec()
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:797-799
/// The inputs of one search: the query and subject records, and the names that the reports
/// show for them where the command line shows its `-query` and `-subject` file names (the
/// `Database:` line of a `-subject` search, `User specified sequence set (Input: NAME)`).
///
/// The records come from [`read_fasta`] with the search's program and the input's role, or
/// from [`FastaRecord::new`]. A database subject comes from [`Inputs::database`]: the engine
/// opens it by its name, as the command line opens `-db`. A PSSM query of psiblast and tblastn
/// comes from [`Inputs::pssm`] and [`Inputs::pssm_database`]: the engine reads the file, as the
/// command line reads `-in_pssm`. A query alignment of psiblast comes from [`Inputs::msa`] and
/// [`Inputs::msa_database`]: the engine reads the file as the command line reads `-in_msa`.
#[derive(Debug, Clone, Copy)]
pub struct Inputs<'a> {
    /// The query records (`-query`); none for a query file (`query_file`).
    pub(crate) query: &'a [FastaRecord],
    /// The subject records (`-subject`); none for a database.
    pub(crate) subject: &'a [FastaRecord],
    /// What the reports show as the query's file name. The command line's default is the
    /// `-query` argument; the API's is `query`.
    pub(crate) query_name: &'a str,
    /// What the reports show as the subject set's file name, or the name of the database. The
    /// command line's default is the `-subject` argument; the API's is `subject`.
    pub(crate) subject_name: &'a str,
    /// Whether the subject is the database `subject_name` (`-db`).
    pub(crate) database: bool,
    /// The file whose sequence is the one query (`-in_pssm`, `-in_msa`), in place of query
    /// records.
    pub(crate) query_file: Option<QueryFile<'a>>,
    /// The search strategy whose queries and subject (or database) these are
    /// (`Inputs::strategy`).
    pub(crate) strategy: Option<&'a super::strategy::Strategy>,
    /// How the reading of the query records ended (`Inputs::query_end`); `None`: at the end of
    /// the input.
    pub(crate) query_end: Option<&'a QueryEnd>,
    /// psiblast's PHI-BLAST pattern file, its bytes (`Inputs::phi_pattern`).
    pub(crate) phi_pattern: Option<&'a [u8]>,
    /// The ids of the reading of the records under `-parse_deflines` (`InputRecords::id_scope`),
    /// which the search keeps (`set_id_scope`); none for records that left their reading
    /// (`Inputs::new`, `check_inputs`).
    pub(crate) id_scope: Option<&'a std::sync::Arc<crate::seqid::id_scope::IdScope>>,
}

impl<'a> Inputs<'a> {
    /// What the call's start reads of these inputs beyond the call's words (`Search::words`,
    /// which name each of them as the command line does) where it refuses a `-logfile` that names
    /// a file the run reads (`report::log_inputs`, line WQA D23): the words' options of what the
    /// call holds in memory (`search::IN_MEMORY`), and what the strategy makes the run read (its
    /// import's, which named the database the inputs show).
    pub(crate) fn supplied(&self) -> crate::report::log_inputs::Supplied<'a> {
        crate::report::log_inputs::Supplied {
            in_memory: super::search::IN_MEMORY,
            strategy: self.strategy.and_then(super::strategy::Strategy::reads),
        }
    }

    /// The query and subject records, shown as `query` and `subject`.
    ///
    /// Under `-parse_deflines`, the search refuses a query that a subject record finds as a record
    /// with other contents, as [`read_inputs`] refuses it, also where the queries and the subjects
    /// come from two readings, where it meets a reader's error on that query ([`QueryEnd`]): after
    /// the checks of the options and of the formats, and the reports of the query batches before
    /// the batch of that query; [`InputRecords::inputs`] keeps the ids of one reading, with which
    /// the search treats such a query as the command line does. A query of a subject record's
    /// defline and letters is one record with it, as in one reading of both, also where they come
    /// from two readings (the query-anchored formats, outfmt 1 to 4, stack the subject's rows on
    /// the query's).
    pub fn new(query: &'a [FastaRecord], subject: &'a [FastaRecord]) -> Self {
        Self {
            query,
            subject,
            query_name: "query",
            subject_name: "subject",
            database: false,
            query_file: None,
            strategy: None,
            query_end: None,
            phi_pattern: None,
            id_scope: None,
        }
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:2472-2476
    /// The query records against the BLAST database `name`: the command line's `-db name`, one
    /// or more space-separated names, resolved as there (the `BLASTDB` search path). The search
    /// opens the database.
    pub fn database(query: &'a [FastaRecord], name: &'a str) -> Self {
        Self {
            query,
            subject: &[],
            query_name: "query",
            subject_name: name,
            database: true,
            query_file: None,
            strategy: None,
            query_end: None,
            phi_pattern: None,
            id_scope: None,
        }
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:1338-1340
    // NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:450
    /// The query of the PSSM file `path` (psiblast's checkpoint file, as `-out_pssm` writes it)
    /// against the subject records: the command line's `-in_pssm path` of psiblast and of tblastn
    /// (PSI-TBLASTN), in place of `-query`. The search reads the file as the command line reads
    /// it, with its messages and errors (not `-`, the command line's standard input); the one
    /// query is the PSSM's sequence (query 0 of the results, `HspRecord::query_id` as the reports
    /// show it).
    pub fn pssm(path: &'a std::path::Path, subject: &'a [FastaRecord]) -> Self {
        Self {
            query_file: Some(QueryFile::Pssm(path)),
            ..Self::new(&[], subject)
        }
    }

    /// The query of the PSSM file `path` against the BLAST database `name`: the command line's
    /// `-in_pssm path -db name` (`Inputs::pssm`, `Inputs::database`).
    pub fn pssm_database(path: &'a std::path::Path, name: &'a str) -> Self {
        Self {
            query_file: Some(QueryFile::Pssm(path)),
            ..Self::database(&[], name)
        }
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:1184-1229
    /// The query of the alignment file `path` against the subject records: the command line's
    /// `-in_msa path` of psiblast, in place of `-query`. The search reads the file as the command
    /// line reads it, with its messages and errors (not `-`, the command line's standard input);
    /// the one query is the alignment's master (query 0 of the results, `HspRecord::query_id` as
    /// the reports show it), whose row `-msa_master_idx` and `-ignore_msa_master` of the argv
    /// choose, as on the command line. Only psiblast searches an alignment.
    pub fn msa(path: &'a std::path::Path, subject: &'a [FastaRecord]) -> Self {
        Self {
            query_file: Some(QueryFile::Alignment(path)),
            ..Self::new(&[], subject)
        }
    }

    /// The query of the alignment file `path` against the BLAST database `name`: the command
    /// line's `-in_msa path -db name` (`Inputs::msa`, `Inputs::database`).
    pub fn msa_database(path: &'a std::path::Path, name: &'a str) -> Self {
        Self {
            query_file: Some(QueryFile::Alignment(path)),
            ..Self::database(&[], name)
        }
    }

    // NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:565-599
    /// The queries and the subjects (or the database) that the search strategy `strategy` carries
    /// (`Search::read_strategy`): the command line's `-import_search_strategy FILE` without
    /// `-query`, `-subject` or `-db`. The search is the one that read the strategy; its argv
    /// supplies the options that the import takes from the command line, and the strategy the
    /// others. The reports name the subject set as the command line names an imported one
    /// (`User specified sequence set.`).
    pub fn strategy(strategy: &'a super::strategy::Strategy) -> Self {
        Self {
            query: strategy.queries(),
            subject: strategy.subjects(),
            query_name: "query",
            subject_name: strategy.database().unwrap_or("subject"),
            database: strategy.database().is_some(),
            query_file: None,
            strategy: Some(strategy),
            query_end: Some(strategy.query_end()),
            phi_pattern: None,
            id_scope: strategy.id_scope(),
        }
    }

    /// The same inputs, whose query records end with `end` ([`read_input_records`]): a search
    /// meets it where the command line's query batches meet it, after the reports of the batches
    /// before ([`QueryEnd`]). Without it the query records are those of a whole input. A PSSM or
    /// alignment query has no records and no end.
    pub fn query_end(self, end: &'a QueryEnd) -> Self {
        Self {
            query_end: Some(end),
            ..self
        }
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:1366-1411
    /// The same inputs, searched with the PHI-BLAST pattern of the pattern file whose bytes are
    /// `pattern`: the command line's `-phi_pattern FILE` of psiblast (round 1 a PHI-BLAST search
    /// of the pattern's occurrences in each query, `HspRecord::occurrence`). The search reads the
    /// bytes as the command line reads the file, with its messages and errors; the argv takes
    /// the options that NCBI's parser checks against `-phi_pattern` as the command line does.
    /// Only psiblast searches a pattern.
    pub fn phi_pattern(self, pattern: &'a [u8]) -> Self {
        Self {
            phi_pattern: Some(pattern),
            ..self
        }
    }

    /// How the reading of the query records ended (`Inputs::query_end`).
    pub(crate) fn end(&self) -> &'a QueryEnd {
        static INPUT: QueryEnd = QueryEnd::Input;
        self.query_end.unwrap_or(&INPUT)
    }

    /// The number of queries: the records, or the one sequence of a PSSM or alignment file.
    pub(crate) fn query_count(&self) -> usize {
        match self.query_file {
            Some(_) => 1,
            None => self.query.len(),
        }
    }

    /// The same inputs, shown with these names (the file names of a command line whose output
    /// the search is to reproduce). A database keeps its name, a PSSM or alignment query its file.
    pub fn named(self, query_name: &'a str, subject_name: &'a str) -> Self {
        Self {
            query_name,
            subject_name: if self.database {
                self.subject_name
            } else {
                subject_name
            },
            ..self
        }
    }
}

#[cfg(test)]
#[path = "input_tests.rs"]
mod tests;

#[cfg(test)]
#[path = "reader_end_tests.rs"]
mod reader_end_tests;
