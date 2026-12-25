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
    read_all, read_queries_noting, FastaInputSource, FastaRecord, ParseErrorCode, QueryReadOn,
    QueryRecords, ReadError, ReaderConfig,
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

// NCBI reference (598d8ae6): c++/src/objmgr/data_source.cpp:1439-1471 (cited at
// `IdScope::add_record`: the scope finds a subject's id among the queries)
/// The ids of one reading of `program`'s records under `-parse_deflines` (`IdScope`) as its
/// readers add them (`IdScope::add_record`): the subjects `subject`, then the queries `query`,
/// each record with its mark (`RecordMark`: the defline that the reading keeps, the record's whole
/// letters in upper case; none for ids not written on the defline). With it, the indices (ascending)
/// of the queries that it found as one record with a subject as it read them (`Collision::Shared`)
/// and that their own reading did not mark so (`BelievedIds::shared`). The one maker of such a
/// scope from records read before (`run::call_reading`, `RankedInputs::rescope`).
pub(super) fn scope_of_records(
    program: Program,
    subject: &[FastaRecord],
    query: &[FastaRecord],
) -> (crate::seqid::id_scope::IdScope, Vec<usize>) {
    use crate::seqid::id_scope::{Collision, IdScope, RecordMark};
    let scope = IdScope::new();
    let mut shared = Vec::new();
    for (role, records, name) in [
        (Role::Subject, subject, "subject"),
        (Role::Query, query, "query"),
    ] {
        for (index, record) in records.iter().enumerate() {
            let Some(believed) = record.believed() else {
                continue;
            };
            let defline = record
                .source
                .as_deref()
                .map_or(&[][..], |source| &source.defline);
            // The reading's mark: the record's whole letters (`archive_letters`, also of a cut
            // record), which the mark takes in upper case; its gaps are runs among them, as the
            // reader's mark takes them (`RecordMark::new`).
            let mark = (believed.written_ids && !defline.is_empty()).then(|| {
                RecordMark::new(
                    defline,
                    is_protein(program, role),
                    record.archive_letters(),
                    std::iter::empty(),
                )
            });
            let collision = scope.add_record(&believed.ids, mark, name);
            if role == Role::Query
                && matches!(collision, Collision::Shared(_))
                && believed.shared.is_none()
            {
                shared.push(index);
            }
        }
    }
    (scope, shared)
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
/// where the command line meets it: after the reports of the query batches before. The records
/// returned here leave their reading, its ids and its notes: where the first read of a call's
/// rank of a `gi` fails at one of their queries, the call ends at its start, while a call of
/// [`read_input_records`]'s goes on as the command line's reader does (`RankedInputs::of`).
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
    /// With `-parse_deflines`, where the reading of the queries would have gone on from its first
    /// records with a `gi` had the rank of a `gi` failed there (`fasta_reader::QueryReadOn`): the
    /// reading here reads no rank of a call, and the search of these records, whose call reads its
    /// own, goes on from there as the command line's reader does (`RankedInputs`).
    pub(crate) read_on: Vec<QueryReadOn>,
}

impl InputRecords {
    /// The query records against the subject records ([`Inputs::new`]), with the query's end
    /// and the ids and notes of their reading.
    pub fn inputs(&self) -> Inputs<'_> {
        Inputs {
            id_scope: self.id_scope.as_ref(),
            read_on: &self.read_on,
            ..Inputs::new(&self.query, &self.subject).query_end(&self.query_end)
        }
    }

    /// The query records against the BLAST database `name` ([`Inputs::database`]), with the
    /// query's end and the ids and notes of their reading.
    pub fn database<'a>(&'a self, name: &'a str) -> Inputs<'a> {
        Inputs {
            id_scope: self.id_scope.as_ref(),
            read_on: &self.read_on,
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
    /// `ReadError::Unsupported`, LOSAT's refusal (or `ReadError::Rank`, the run's end): its text
    /// (a `NativeError`'s bytes), and its exit status where it is a `NativeError`.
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
            ReadError::Rank(native) => ReadFailure::Refused {
                exit: Some(native.exit),
                text: native.text().into_owned(),
            },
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
    /// The end of the library's reading of the queries (`read_query_source`). That reading is made
    /// outside any run, whose rank of a `gi` (NCBI's default) never fails, and only a query
    /// defline whose rank failed writes a message after the last record
    /// (`fasta_reader::QueryEnd::EofError`): an `eEOF` here has none. The messages of the
    /// records that a call's own rank skips come from the call's replay (`RankedInputs::of`,
    /// `ReadingEnd::BlankLines`).
    fn of(end: crate::blastinput::fasta_reader::QueryEnd) -> Self {
        use crate::blastinput::fasta_reader::QueryEnd as Read;
        match end {
            Read::Input => QueryEnd::Input,
            Read::EofError { .. } => QueryEnd::BlankLines,
            Read::Error { error, warnings } => QueryEnd::Error(QueryError::new(error, warnings)),
        }
    }
}

/// How a call's reading of its query records ended, as its search meets it (`Inputs::end`): the
/// public end ([`QueryEnd`]) borrowed, with the messages that an `eEOF` carries where the call's
/// replay of the reading with its own rank of a `gi` skipped query deflines after the last record
/// (`RankedInputs::of`: the reader's posts of the failed reads, which the batch being read writes
/// before it ends). The programs' searches of records take it (`run_local_*`).
#[derive(Debug, Clone, Copy)]
pub(crate) enum ReadingEnd<'a> {
    /// [`QueryEnd::Input`].
    Input,
    /// [`QueryEnd::BlankLines`], after `warnings`, the reader's messages after the last record
    /// (none for an end that a caller gave, [`Inputs::query_end`]).
    BlankLines { warnings: &'a [u8] },
    /// [`QueryEnd::Error`], the error with its messages before it.
    Error(&'a QueryError),
}

impl<'a> ReadingEnd<'a> {
    /// `end`, an `eEOF` of which comes after `warnings` (the messages after the last record).
    fn of(end: &'a QueryEnd, warnings: &'a [u8]) -> Self {
        match end {
            QueryEnd::Input => ReadingEnd::Input,
            QueryEnd::BlankLines => ReadingEnd::BlankLines { warnings },
            QueryEnd::Error(error) => ReadingEnd::Error(error),
        }
    }

    /// The reading that a program's search meets after the records (`QueryReading`): the records
    /// of an input read to its end are `QueryReading::Records` (no record: `Query is Empty!`).
    pub(crate) fn reading(self) -> QueryReading {
        match self {
            ReadingEnd::Input => QueryReading::Records,
            ReadingEnd::BlankLines { warnings } => QueryReading::BlankLines {
                warnings: warnings.to_vec(),
            },
            ReadingEnd::Error(error) => QueryReading::Error {
                error: error.read_error(),
                warnings: error.warnings.clone(),
            },
        }
    }

    /// Whether the end is the end of the input: records without one are NCBI's `Query is Empty!`
    /// where a program checks it before its batches (`run_local` of TBLASTN and BLASTX).
    pub(crate) fn is_input(self) -> bool {
        matches!(self, ReadingEnd::Input)
    }
}

impl<'a> From<&'a QueryEnd> for ReadingEnd<'a> {
    /// An end that a caller gave ([`Inputs::query_end`]): its `eEOF` has no messages.
    fn from(end: &'a QueryEnd) -> Self {
        ReadingEnd::of(end, &[])
    }
}

/// The query records of `bytes` as the command line reads its `-query` file with `config`, and
/// how the reading ended: NCBI's `IsIStreamEmpty` first (white space only: no record, the end of
/// the input), then the batches' reading (`fasta_reader::read_queries`), which stops at the
/// reader's first error. LOSAT Web's `register` reads a query so (`web_adapter`).
/// LOSAT Web reads no `SEQ_ID_*` variable, so its rank of a `gi` never fails: the reader's notes of
/// where the reading goes on after a failed one (`fasta_reader::QueryReadOn`) are dropped.
pub fn read_query_records(bytes: &[u8], config: ReaderConfig) -> (Vec<FastaRecord>, QueryEnd) {
    let (records, end, _) = read_query_source(FastaInputSource::from_bytes(bytes, config), bytes);
    (records, end)
}

/// `read_query_records` of a source made of `bytes`, with the reader's notes of where the reading
/// would have gone on after a failed rank of a `gi` (`InputRecords::read_on`).
fn read_query_source<R: std::io::Read>(
    mut source: FastaInputSource<R>,
    bytes: &[u8],
) -> (Vec<FastaRecord>, QueryEnd, Vec<QueryReadOn>) {
    if crate::blastinput::input_files::is_blank(bytes) {
        return (Vec::new(), QueryEnd::Input, Vec::new());
    }
    let (QueryRecords { records, end }, read_on) = read_queries_noting(&mut source);
    (records, QueryEnd::of(end), read_on)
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
    let scope = parse_deflines.then(|| std::sync::Arc::new(crate::seqid::id_scope::IdScope::new()));
    let source = |role: Role, bytes| {
        let config =
            reader_config(program, role, files, data_loaders).with_parse_deflines(parse_deflines);
        let config = match strand_of(command) {
            Some(strand) if role == Role::Query => config.with_strand(strand),
            _ => config,
        };
        let mut source = FastaInputSource::from_bytes(bytes, config);
        source.set_id_scope(scope.clone());
        source
    };
    let subject = read_source(source(Role::Subject, subject), Role::Subject)?;
    let (query, query_end, read_on) = read_query_source(source(Role::Query, query), query);
    Ok(InputRecords {
        query,
        query_end,
        subject,
        id_scope: scope,
        read_on,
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
    /// How the reading of the query records ended (`Inputs::query_end`, `RankedInputs::inputs`);
    /// `None`: at the end of the input.
    pub(crate) query_end: Option<ReadingEnd<'a>>,
    /// psiblast's PHI-BLAST pattern file, its bytes (`Inputs::phi_pattern`).
    pub(crate) phi_pattern: Option<&'a [u8]>,
    /// The ids of the reading of the records under `-parse_deflines` (`InputRecords::id_scope`),
    /// which the search keeps (`set_id_scope`); none for records that left their reading
    /// (`Inputs::new`, `check_inputs`).
    pub(crate) id_scope: Option<&'a std::sync::Arc<crate::seqid::id_scope::IdScope>>,
    /// Where the reading of the query records would have gone on after a failed rank of a `gi`
    /// (`InputRecords::read_on`), which the call replays with its own rank (`RankedInputs`); none
    /// for records that left their reading, whose failed rank ends the call at its start.
    pub(crate) read_on: &'a [QueryReadOn],
}

/// The records of a call's inputs ranked with the call's rank of a `gi` (`CallStart::gi_rank`).
/// A record read before the call (`read_fasta`, `read_input_records`, a strategy's) holds its
/// Seq-ids ranked with the rank of the thread that read it (`seqid::rank::read`), and the
/// call's run ranks with its own start's, read from the environment at the call's start: the run
/// reads these in place of the inputs' records (`inputs`). Each role's records are copied only
/// where one of them ranks otherwise (`fasta_reader::ranked_records`: `-parse_deflines` ids with a
/// `gi`, read with the other rank) or where the reading of the queries goes on otherwise after a
/// failed read of the rank (`of`), which also gives the queries their own end (`end`).
#[derive(Default)]
pub(super) struct RankedInputs {
    query: Option<Vec<FastaRecord>>,
    subject: Option<Vec<FastaRecord>>,
    /// The end of the reading of the queries after a failed read of the rank, in place of the
    /// inputs' (`Inputs::query_end`).
    end: Option<QueryEnd>,
    /// The messages of `end` where it is an `eEOF` (`QueryEnd::BlankLines`): the posts of the
    /// query deflines skipped after the last record, and the messages of the inputs' `eEOF`
    /// after them (`ReadingEnd::BlankLines`).
    end_warnings: Vec<u8>,
    /// The ids of the call's reading where its replay of the queries dropped a record of the
    /// reading (`rescope`), in place of the inputs' (`Inputs::id_scope`).
    id_scope: Option<std::sync::Arc<crate::seqid::id_scope::IdScope>>,
}

impl RankedInputs {
    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_fasta_input.cpp:462-463
    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_input.cpp:140-155
    /// The records of `inputs` ranked with the rank of a `gi` of the call's run, which the
    /// calling thread runs (`CallStart::rank`), read where the command line's reading of
    /// `program`'s inputs reads it (`believed::BelievedIds::read`): the subjects first, read
    /// before the queries, at one read where one of them holds a `gi` (its failure, the first
    /// read of an unreadable `SEQ_ID_*` value, ends the call); then each query record with a `gi`
    /// in turn until a read succeeds, whose rank the rest take. A failed read at a query record
    /// is posted after the record's defline messages, and the reading goes on from the line after
    /// its defline as the command line's batch reader of the queries does
    /// (`FastaReader::read_one_seq_inner`), as the reading noted it (`Inputs::read_on`): the
    /// record's first data line ends the queries there with the reader's `eNoDefline`; a record
    /// without one is skipped, its messages before the next record's (or the end's). A query
    /// record without a note (records that left their reading, `Inputs::new`) ends the call at
    /// the failed read. The queries' reads are made with a copy of the call's rank, and those that
    /// fail are left for the call's batch loop (`replay_queries`, `seqid::rank::defer_query_reads`):
    /// NCBI reads the queries batch by batch, and a database's subjects at each batch's load
    /// (`SubjectRank::at_load`), whose read fails before a later batch's query reads it (line
    /// DBID item seqrank-batch-order, review 3 B2). The call's ids are then those of the subjects
    /// and the queries kept (`rescope`), as the command line's reader makes them.
    pub(super) fn of(
        inputs: &Inputs<'_>,
        program: Program,
    ) -> Result<Self, crate::seqid::rank::RankError> {
        let gi = |records: &[FastaRecord]| records.iter().any(FastaRecord::has_gi);
        // The record that ended the reading with an error read the rank at its defline.
        let end_read_on = match inputs.end() {
            ReadingEnd::Error(_) => inputs.read_on.iter().find(|note| note.ids.is_none()),
            ReadingEnd::Input | ReadingEnd::BlankLines { .. } => None,
        };
        if !gi(inputs.query) && !gi(inputs.subject) && end_read_on.is_none() {
            return Ok(Self::default());
        }
        let rank = if gi(inputs.subject) {
            Some(crate::seqid::rank::read()?)
        } else {
            None
        };
        let subject = rank
            .and_then(|rank| crate::blastinput::fasta_reader::ranked_records(inputs.subject, rank));
        // The queries are read with a copy of the call's rank as at its start (the subjects' read
        // above failed, ending the call, or left nothing that a query's read meets): the reads
        // that fail there are left for the call's batch loop, which makes them where NCBI's
        // reading of each batch does (`seqid::rank::defer_query_reads`), as the command line's
        // reading does (`fasta_reader::read_queries_ahead`).
        let mut deferred = Vec::new();
        let replayed = {
            let _copy = crate::seqid::rank::enter(crate::seqid::rank::read_ahead());
            Self::replay_queries(inputs, program, (rank, subject, end_read_on), &mut deferred)
        };
        crate::seqid::rank::defer_query_reads(&deferred);
        let mut ranked = replayed?;
        ranked.rescope(inputs, program);
        Ok(ranked)
    }

    /// The ids of the call's reading (`InputRecords::id_scope`, `-parse_deflines`) where the replay
    /// of `inputs`' queries dropped a record of the reading (one it skips, or from the one whose
    /// data line ends the queries): those of the subjects and the queries kept, in the readers'
    /// order (`scope_of_records`), as the command line's reader adds them, which never adds a
    /// record it skips or does not reach. So a subject is not found as such a query, and a later
    /// query of its ids is not taken for it (line DBID item seqrank-idscope, review 3 S3(b)).
    /// Rare: only a failed read of the call's rank drops a record.
    #[cold]
    fn rescope(&mut self, inputs: &Inputs<'_>, program: Program) {
        let Some(query) = self.query.as_deref() else {
            return;
        };
        if inputs.id_scope.is_none() || query.len() == inputs.query.len() {
            return;
        }
        let subject = self.subject.as_deref().unwrap_or(inputs.subject);
        let (scope, _) = scope_of_records(program, subject, query);
        self.id_scope = Some(std::sync::Arc::new(scope));
    }

    /// The queries' part of `of`, read with a copy of the call's rank: `rank`, the rank read for
    /// the subjects; `subject`, the subjects ranked with it; `end_read_on`, the note of the record
    /// that ended the reading with an error. Each failed read is noted in `deferred` with the
    /// number of query records kept before it.
    fn replay_queries(
        inputs: &Inputs<'_>,
        program: Program,
        (mut rank, subject, end_read_on): (
            Option<crate::seqid::rank::Ranked>,
            Option<Vec<FastaRecord>>,
            Option<&QueryReadOn>,
        ),
        deferred: &mut Vec<usize>,
    ) -> Result<Self, crate::seqid::rank::RankError> {
        let records = inputs.query;
        let mut query: Option<Vec<FastaRecord>> = None;
        // The messages of the records skipped so far, which the next record (or the end) carries.
        let mut posted = Vec::new();
        let post = |error: crate::seqid::rank::RankError,
                    note: &QueryReadOn,
                    warnings: &[u8],
                    posted: &mut Vec<u8>| {
            let written = note.read_on.defline_warnings.min(warnings.len());
            posted.extend_from_slice(&warnings[..written]);
            posted.extend_from_slice(&error.post_line(program.reader_name()));
        };
        for (index, record) in records.iter().enumerate() {
            if rank.is_none() && record.has_gi() {
                match crate::seqid::rank::read() {
                    Ok(read) => rank = Some(read),
                    Err(error) => {
                        let own = record
                            .source
                            .as_deref()
                            .and_then(|source| source.believed.as_ref());
                        let note = inputs
                            .read_on
                            .iter()
                            .find(|note| match (&note.ids, own) {
                                (Some(ids), Some(own)) => std::sync::Arc::ptr_eq(ids, own),
                                _ => false,
                            })
                            .ok_or(error)?;
                        let kept = query.get_or_insert_with(|| records[..index].to_vec());
                        deferred.push(kept.len());
                        post(error, note, &record.warnings, &mut posted);
                        if let Some(line) = note.read_on.data_line {
                            let error = QueryError::new(ReadError::no_defline(line), posted);
                            return Ok(Self {
                                query,
                                subject,
                                end: Some(QueryEnd::Error(error)),
                                end_warnings: Vec::new(),
                                id_scope: None,
                            });
                        }
                        continue;
                    }
                }
            }
            let ranked = rank.and_then(|rank| record.ranked(rank));
            if query.is_none() && (ranked.is_some() || !posted.is_empty()) {
                query = Some(records[..index].to_vec());
            }
            if let Some(query) = query.as_mut() {
                let mut record = ranked.unwrap_or_else(|| record.clone());
                if !posted.is_empty() {
                    posted.extend_from_slice(&record.warnings);
                    record.warnings = std::mem::take(&mut posted);
                }
                query.push(record);
            }
        }
        let mut end = None;
        let mut end_warnings = Vec::new();
        if let (ReadingEnd::Error(error), Some(note), None) = (inputs.end(), end_read_on, rank) {
            if let Err(failed) = crate::seqid::rank::read() {
                deferred.push(query.as_ref().map_or(records.len(), Vec::len));
                // The reader's errors after a defline come at the record's data and gap lines
                // (`ReadOn::data_line`); a note without one is no error's, and the call ends at the
                // failed read, as for a record without a note.
                let line = note.read_on.data_line.ok_or(failed)?;
                post(failed, note, &error.warnings, &mut posted);
                let error =
                    QueryError::new(ReadError::no_defline(line), std::mem::take(&mut posted));
                end = Some(QueryEnd::Error(error));
            }
        }
        if !posted.is_empty() {
            end = Some(match inputs.end() {
                // A skipped record after the last one leaves the reader at blank lines or at the
                // end of the input: an `eEOF`, after the posts.
                ReadingEnd::Input => {
                    end_warnings = posted;
                    QueryEnd::BlankLines
                }
                ReadingEnd::BlankLines { warnings } => {
                    posted.extend_from_slice(warnings);
                    end_warnings = posted;
                    QueryEnd::BlankLines
                }
                ReadingEnd::Error(error) => {
                    posted.extend_from_slice(&error.warnings);
                    QueryEnd::Error(QueryError {
                        warnings: posted,
                        ..error.clone()
                    })
                }
            });
        }
        Ok(Self {
            query,
            subject,
            end,
            end_warnings,
            id_scope: None,
        })
    }

    /// `inputs` with the records ranked here in place of theirs, the queries' end and the ids of
    /// the reading here in place of theirs.
    pub(super) fn inputs<'r>(&'r self, inputs: Inputs<'r>) -> Inputs<'r> {
        Inputs {
            query: self.query.as_deref().unwrap_or(inputs.query),
            subject: self.subject.as_deref().unwrap_or(inputs.subject),
            query_end: self
                .end
                .as_ref()
                .map(|end| ReadingEnd::of(end, &self.end_warnings))
                .or(inputs.query_end),
            id_scope: self.id_scope.as_ref().or(inputs.id_scope),
            ..inputs
        }
    }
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
            read_on: &[],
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
            read_on: &[],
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
            query_end: Some(strategy.query_end().into()),
            phi_pattern: None,
            id_scope: strategy.id_scope(),
            read_on: strategy.read_on(),
        }
    }

    /// The same inputs, whose query records end with `end` ([`read_input_records`]): a search
    /// meets it where the command line's query batches meet it, after the reports of the batches
    /// before ([`QueryEnd`]). Without it the query records are those of a whole input. A PSSM or
    /// alignment query has no records and no end.
    pub fn query_end(self, end: &'a QueryEnd) -> Self {
        Self {
            query_end: Some(end.into()),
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
    pub(crate) fn end(&self) -> ReadingEnd<'a> {
        self.query_end.unwrap_or(ReadingEnd::Input)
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
