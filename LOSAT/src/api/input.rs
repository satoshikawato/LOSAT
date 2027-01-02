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
use super::packed::PackedRecords;
use super::program::Program;
use super::search::Search;
use crate::blastinput::fasta_reader::{
    read_all, read_queries, BytesReader, FastaInputSource, FastaRecord, Growth, InputBytes,
    ParseErrorCode, QueryRecords, ReadError, ReaderConfig,
};
use crate::blastinput::input_files::{open_file_input, read_to_failure};
use crate::blastinput::packed_records::PackedSides;
use crate::blastinput::query_batch::QueryReading;
use crate::cli::Commands;
use crate::report::archive::bioseq::SeqLocStrand;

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
        (Program::Blastp | Program::Psiblast | Program::Deltablast | Program::Rpsblast, _) => true,
        (Program::Tblastn, Role::Query) => true,
        (Program::Tblastn, Role::Subject) => false,
        (Program::Blastx | Program::Rpstblastn, Role::Query) => false,
        (Program::Blastx | Program::Rpstblastn, Role::Subject) => true,
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/format_flags.cpp:38-40
// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:474-504
// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:522-532
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:212-245
// `shown_id` and `subject_tabular_id` are the first two columns of the default report (`qaccver
// saccver`), as `s_ReplaceLocalId` makes them from a record's ids and title. The subject's also
// goes through `GetSeqIdList`, which gives a local id `Subject_N` the first word of the title that
// NCBI makes for the record: `unnamed` for a protein without a title.
/// The id that the reports show for `record`, a record of the input `role`: the query's
/// `shown_id`, and for a subject its `subject_tabular_id` (`protein`: whether the program reads
/// the subject as protein), or its `shown_id` where that gives none. The one producer of
/// `HspRecord::query_id` and `HspRecord::subject_id` from records (`run::records`) and of
/// [`Search::record_id`].
pub(crate) fn report_id(record: &FastaRecord, role: Role, protein: bool) -> Vec<u8> {
    match role {
        Role::Query => record.shown_id().to_vec(),
        Role::Subject => record
            .subject_tabular_id(protein)
            .ok()
            .flatten()
            .unwrap_or_else(|| record.shown_id().to_vec()),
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
/// the deflines for either (`ReaderConfig::with_defline`).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct RecordFiles {
    /// The search writes the BLAST archive (outfmt 11).
    pub archive: bool,
    /// The search writes a search strategy file (`-export_search_strategy`).
    pub strategy: bool,
    /// The search writes the BLAST archive besides what its argv asks for (LOSAT Web's every run,
    /// stream 13 of docs/web/abi_v2.md §5): the records keep what the archive shows of them, and
    /// are read and refused as the argv's own reader reads and refuses them.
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
}

/// The reader configuration of the command line for the input of `role`: the program's flags,
/// and NCBI's data loaders on (the command line without `.ncbirc` or `DATA_LOADERS`) or as the
/// application's settings give them (`data_loaders`, `ApplicationSettings::data_loaders`).
/// `files` is what the search writes of the records ([`RecordFiles`]), or `None` where its
/// formats are not known yet (`read_inputs`).
pub(super) fn reader_config(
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
        // the searches of the records are not known here.
        None => config.with_defline(true),
        // The command line's reader, which keeps the deflines for the archive and the strategy.
        Some(files) => config.with_record_files(files),
    }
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
fn read_source<R: std::io::Read, G: Growth>(
    mut source: FastaInputSource<R, G>,
    role: Role,
) -> Result<Vec<FastaRecord>, InputError> {
    read_all(&mut source, &mut |_| Ok(())).map_err(|error| {
        InputError(match role {
            Role::Query => error.into_app_error(),
            Role::Subject => error.into_all_seqs_error(),
        })
    })
}

/// The error of a reading of a search's inputs (`read_search_inputs`), as the program ends with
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
/// queries, as NCBI reads them: a query and a subject with one id are one sequence to the reports
/// (not in `blastn`, `blastp`, `blastx` and `tblastx`, which show each hit as the subject that was
/// hit).
///
/// A search with `-parse_deflines` takes its records from here; a search of a database gives no
/// subject bytes. Returns `(query, subject)`: every query record, or the reader's error
/// (`Error::Input`) where a query record does not read, before any search. [`read_input_records`]
/// keeps the query records read before that error, and the error, which a search of them meets
/// where the command line meets it: after the reports of the query batches before.
///
/// The records here are plain vectors without the options and the ids of their reading: a search
/// takes them as read with its own options, and looks for two subject records of one weak family
/// itself (`subject_pair`). The search's check of those options covers the records of
/// [`read_input_records`] ([`InputRecords`]), which carry them.
pub fn read_inputs(
    search: &Search,
    query: &[u8],
    subject: &[u8],
) -> Result<(Vec<FastaRecord>, Vec<FastaRecord>), Error> {
    let mut records = read_input_records(search, query, subject)?;
    // The records leave their ids here: a query that the scope found as a subject record with
    // other contents is refused, as no search of them could resolve it (none where the program's
    // hits are their own records, `hits_are_own_records`).
    if let Some(scope) = records.id_scope.as_deref().filter(|scope| scope.differs()) {
        refuse_subject_finds(
            scope,
            search.program(),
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
/// reads every subject before the first query.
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
///
/// The records of `read_input_records` carry the options of their reading: the program,
/// `-parse_deflines`, and with `-parse_deflines` the query's `-strand` (the reader keeps the strand
/// with the ids of the deflines, and without them reads the same records under every `-strand`).
/// The inputs made of them here ([`inputs`], [`database`], [`against`], [`pssm`], [`msa`]) carry
/// them too, and a search whose options differ refuses them before it searches (`Error::Argv`,
/// naming the option): a subject read under another `-strand` is taken (its reader does not take
/// the option). Records without them (the fields of this value given to [`Inputs::new`],
/// [`InputRecords::default`], or records of [`read_fasta`], [`read_inputs`] or
/// [`FastaRecord::new`]) are taken as read with the search's own options, as before.
///
/// [`inputs`]: InputRecords::inputs
/// [`database`]: InputRecords::database
/// [`against`]: InputRecords::against
/// [`pssm`]: InputRecords::pssm
/// [`msa`]: InputRecords::msa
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
    /// does (line RG-XT item X7-6). A search of other records than that reading's (`query` and
    /// `subject` are the caller's to change) reads the ids of its own (`IdScope::has_read`).
    pub(crate) id_scope: Option<std::sync::Arc<crate::seqid::id_scope::IdScope>>,
    /// The options of the reading of the records (`read_search_inputs`), which a search of them
    /// checks (`run::check_inputs`); none for records that no reading made (`Default`).
    pub(crate) read_options: Option<ReadOptions>,
}

impl InputRecords {
    /// The query records against the subject records ([`Inputs::new`]), with the query's end
    /// and the ids and options of their reading.
    pub fn inputs(&self) -> Inputs<'_> {
        Inputs {
            id_scope: self.id_scope.as_ref(),
            query_read: self.read_options.as_ref(),
            subject_read: self.read_options.as_ref(),
            ..Inputs::new(&self.query, &self.subject).query_end(&self.query_end)
        }
    }

    /// The query records against the BLAST database `name` ([`Inputs::database`]), with the
    /// query's end and the ids and options of their reading.
    pub fn database<'a>(&'a self, name: &'a str) -> Inputs<'a> {
        Inputs {
            id_scope: self.id_scope.as_ref(),
            query_read: self.read_options.as_ref(),
            ..Inputs::database(&self.query, name).query_end(&self.query_end)
        }
    }

    /// The query records of these records, with the query's end, against the subject records of
    /// `subject` ([`Inputs::new`]): records of two readings, such as a query read once and
    /// searched against several subject sets. Each side keeps the options of its reading, which
    /// the search checks. The ids of the readings stay behind, as with [`Inputs::new`]: under
    /// `-parse_deflines` the search reads the records as one reading of both reads them (a query
    /// that a subject record finds with other contents is refused where the search meets it, but in
    /// `blastn`, `blastp`, `blastx` and `tblastx`; a query of a subject record's defline and letters
    /// is one record with it). The records of one reading are searched with
    /// [`inputs`](InputRecords::inputs).
    pub fn against<'a>(&'a self, subject: &'a InputRecords) -> Inputs<'a> {
        Inputs {
            query_read: self.read_options.as_ref(),
            subject_read: subject.read_options.as_ref(),
            ..Inputs::new(&self.query, &subject.subject).query_end(&self.query_end)
        }
    }

    /// The query of the PSSM file `path` against the subject records of these records
    /// ([`Inputs::pssm`]), with the options of their reading.
    pub fn pssm<'a>(&'a self, path: &'a std::path::Path) -> Inputs<'a> {
        Inputs {
            subject_read: self.read_options.as_ref(),
            ..Inputs::pssm(path, &self.subject)
        }
    }

    /// The query of the alignment file `path` against the subject records of these records
    /// ([`Inputs::msa`]), with the options of their reading.
    pub fn msa<'a>(&'a self, path: &'a std::path::Path) -> Inputs<'a> {
        Inputs {
            subject_read: self.read_options.as_ref(),
            ..Inputs::msa(path, &self.subject)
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

    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_input.cpp:140-152
    /// The error that a search of the records meets where it reads the failing record: in the
    /// query batch that reads it, after the reports of the batches before ([`QueryEnd`]). It is
    /// the error that [`run`](super::run()), [`run_collect`](super::run_collect),
    /// [`run_to_file`](super::run_to_file) and [`run_batches`](super::run_batches) return there
    /// (`Error::Search`, the command line's text as the API reports a search's error), made by the
    /// same function as theirs. [`read_inputs`] fails before any search with `Error::Input` of
    /// [`message`](Self::message) instead, whose kind is not the search's (and whose bytes may
    /// differ in the last line feed).
    pub fn search_error(&self) -> Error {
        Error::search(&self.app_error())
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

    /// The reader's messages about the failing record, which it wrote before the error: the bytes
    /// that [`run`](super::run()) and [`run_to_file`](super::run_to_file) of the records write to
    /// their diagnostics (tblastx, rpsblast and rpstblastn with `-logfile`: to that file) before
    /// the error ([`search_error`](Self::search_error)), after the messages of the records of that
    /// batch.
    /// The error of [`run_collect_written`](super::run_collect_written) holds them the same way
    /// (`Failed::diagnostics`), and the batch that fails leaves them in
    /// [`Batches::failed_diagnostics`](super::Batches::failed_diagnostics), of
    /// [`run_batches`](super::run_batches) as of
    /// [`run_batches_written`](super::run_batches_written); [`run_collect`](super::run_collect)
    /// returns the error alone.
    pub fn warnings(&self) -> &[u8] {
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

/// The query records of the input `bytes` as the command line reads its `-query` file with `config`, and
/// how the reading ended: NCBI's `IsIStreamEmpty` first (white space only: no record, the end of
/// the input), then the batches' reading (`fasta_reader::read_queries`), which stops at the
/// reader's first error. LOSAT Web's `register` reads a query so (`web_adapter`).
pub fn read_query_records<I: InputBytes + ?Sized>(
    bytes: &I,
    config: ReaderConfig,
) -> (Vec<FastaRecord>, QueryEnd) {
    read_query_source(FastaInputSource::from_reader(bytes.reader(), config), bytes)
}

/// `read_query_records` of a source made of `bytes`.
fn read_query_source<R: std::io::Read, G: Growth, I: InputBytes + ?Sized>(
    mut source: FastaInputSource<R, G>,
    bytes: &I,
) -> (Vec<FastaRecord>, QueryEnd) {
    if bytes.is_blank() {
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
        Commands::Rpsblast(args) => args.parse_deflines,
        Commands::Rpstblastn(args) => args.parse_deflines,
        Commands::Deltablast(args) => args.parse_deflines,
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
        Commands::Rpstblastn(args) => Some(args.strand.as_str()),
        _ => None,
    }
}

/// The options of a search that its reader of records takes (`read_search_inputs`): the program,
/// whose readers read each input as protein or nucleotide and name it in their messages,
/// `-parse_deflines`, and with it the query's `-strand` (the subject reader does not take it, and
/// the query reader keeps it with the ids of the deflines alone, `BelievedIds::strand`). Records of
/// [`read_input_records`] carry those of their reading ([`InputRecords`]), and a search of other
/// options refuses them (`refusal`, `run::check_inputs`). The other inputs of the reader are the
/// same for every reading of `read_input_records`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) struct ReadOptions {
    program: Program,
    parse_deflines: bool,
    /// The `-strand` with `-parse_deflines`; none without it, and for a program without the option.
    strand: Option<SeqLocStrand>,
}

impl ReadOptions {
    /// The options of a search of `program` with the parsed arguments `command`.
    pub(crate) fn of(program: Program, command: &Commands) -> Self {
        let parse_deflines = parse_deflines_of(command);
        Self {
            program,
            parse_deflines,
            // The reader keeps the strand with the ids of `-parse_deflines` alone
            // (`BelievedIds::strand`).
            strand: strand_of(command)
                .filter(|_| parse_deflines)
                .map(SeqLocStrand::of_option),
        }
    }

    /// Whether the options have `-parse_deflines`.
    pub(crate) fn parse_deflines(&self) -> bool {
        self.parse_deflines
    }

    /// The refusal of a search of the options `search` of the records of the input `role` that were
    /// read with these options: none where the program and `-parse_deflines` are the search's, and
    /// for a query read with `-parse_deflines` the `-strand` too; otherwise LOSAT's message
    /// (`Error::Argv`), which names the option, the records' value and the search's.
    pub(crate) fn refusal(&self, search: &ReadOptions, role: Role) -> Option<Vec<u8>> {
        let records = match role {
            Role::Query => "query",
            Role::Subject => "subject",
        };
        let again = "read the records with a search of the same program and options";
        let message = if self.program != search.program {
            format!(
                "the {records} records were read for {}, not for {}; {again}",
                self.program, search.program
            )
        } else if self.parse_deflines != search.parse_deflines {
            let (read, searched) = match self.parse_deflines {
                true => ("with it", "does not have it"),
                false => ("without it", "has it"),
            };
            format!(
                "-parse_deflines: the {records} records were read {read}, this search \
                 {searched}; {again}"
            )
        } else if role == Role::Query && self.strand != search.strand {
            format!(
                "-strand: the query records were read with -strand {}, this search has -strand {}; \
                 {again}",
                strand_word(self.strand),
                strand_word(search.strand)
            )
        } else {
            return None;
        };
        Some(message.into_bytes())
    }
}

/// The value of `-strand` that `strand` is (`SeqLocStrand::of_option`).
fn strand_word(strand: Option<SeqLocStrand>) -> &'static str {
    match strand {
        Some(SeqLocStrand::Plus) => "plus",
        Some(SeqLocStrand::Minus) => "minus",
        Some(SeqLocStrand::Both | SeqLocStrand::Unknown) | None => "both",
    }
}

/// The query and subject FASTA bytes of a search of `program` with the parsed arguments `command`
/// (the command line's, of that program), read as the command line reads its `-query` and
/// `-subject` files: the reader of `read_fasta`, with `-parse_deflines` the ids of the deflines,
/// read in one scope of ids, the subjects first, and the query's `-strand`. `files` is whether the
/// search writes the BLAST archive (outfmt 11) or a search strategy ([`RecordFiles`]), whose
/// Bioseqs show the deflines as read: the reader keeps them then (also for an archive that the argv
/// does not ask for, `RecordFiles::unasked_archive`). `None` where the formats are not known yet
/// (`read_inputs`): every defline is kept.
/// `data_loaders` is whether NCBI's data loaders are on (`ApplicationSettings::data_loaders` of
/// the search's start; the library reads with them on, `CallStart::settings`), under which the
/// reader refuses a first line that NCBI would fetch as a Seq-id and without which it reads that
/// line as data. A subject's reader error is the command line's (`InputError`); the
/// query keeps the records read before its reader's error and the error (`QueryEnd`), which the
/// search meets in its batch, as the command line's batches read the queries
/// (`read_query_records`). The one reading of `read_input_records` and LOSAT Web's
/// `register_inputs` (`web/adapter`, docs/web/abi_v2.md §4), which takes it in its parts
/// ([`SearchReading`]).
pub fn read_search_inputs<I: InputBytes + ?Sized>(
    program: Program,
    command: &Commands,
    files: Option<RecordFiles>,
    data_loaders: bool,
    query: &I,
    subject: &I,
) -> Result<InputRecords, InputError> {
    let reading = SearchReading::new(program, command, files, data_loaders);
    let subject = reading.subject(subject)?;
    let query = reading.query(query);
    Ok(reading.records(query, subject))
}

/// The reading of `read_search_inputs` in its parts, for a caller that looks at the subject's
/// before the query is read (LOSAT Web's `register_inputs`): the subject first.
pub struct SearchReading<'c> {
    program: Program,
    command: &'c Commands,
    files: Option<RecordFiles>,
    data_loaders: bool,
    /// The records carry the options of this reading (`InputRecords::read_options`), from the
    /// values its reader takes.
    read_options: ReadOptions,
    scope: Option<std::sync::Arc<crate::seqid::id_scope::IdScope>>,
}

impl<'c> SearchReading<'c> {
    /// The arguments are those of `read_search_inputs`.
    pub fn new(
        program: Program,
        command: &'c Commands,
        files: Option<RecordFiles>,
        data_loaders: bool,
    ) -> Self {
        let read_options = ReadOptions::of(program, command);
        let scope = read_options
            .parse_deflines()
            .then(|| std::sync::Arc::new(crate::seqid::id_scope::IdScope::new()));
        Self {
            program,
            command,
            files,
            data_loaders,
            read_options,
            scope,
        }
    }

    fn source<R: BytesReader>(&self, role: Role, reader: R) -> FastaInputSource<R, R::Growth> {
        let config = reader_config(self.program, role, self.files, self.data_loaders)
            .with_parse_deflines(self.read_options.parse_deflines());
        let config = match strand_of(self.command) {
            Some(strand) if role == Role::Query => config.with_strand(strand),
            _ => config,
        };
        let mut source = FastaInputSource::from_reader(reader, config);
        source.set_id_scope(self.scope.clone());
        source
    }

    /// The records of the subject, or the error that ends the command line.
    pub fn subject<I: InputBytes + ?Sized>(
        &self,
        subject: &I,
    ) -> Result<Vec<FastaRecord>, InputError> {
        read_source(self.source(Role::Subject, subject.reader()), Role::Subject)
    }

    /// The records of the query before its reader's error, and the error.
    pub fn query<I: InputBytes + ?Sized>(&self, query: &I) -> (Vec<FastaRecord>, QueryEnd) {
        read_query_source(self.source(Role::Query, query.reader()), query)
    }

    /// The inputs that `query` and `subject` of this reading gave.
    pub fn records(
        self,
        (query, query_end): (Vec<FastaRecord>, QueryEnd),
        subject: Vec<FastaRecord>,
    ) -> InputRecords {
        InputRecords {
            query,
            query_end,
            subject,
            id_scope: self.scope,
            read_options: Some(self.read_options),
        }
    }
}

// No NCBI counterpart: NCBI's reader reads the records of one file.
/// Whether two of the `-subject` records `subjects` of a call, read under `-parse_deflines`, are of
/// one weak family, as the reader notes it (`IdScope::note_subject_pair`); the reader's refusal
/// (`believed::duplicate_id`) of two records of one id. Records of two readings may join either
/// (`InputRecords::subject`, `Inputs::new`).
pub(super) fn subject_pair(program: Program, subjects: &[FastaRecord]) -> Result<bool, Error> {
    use crate::blastinput::fasta_reader::believed::{duplicate_id, SeenIdSet};
    let name = program.reader_name();
    let mut seen = SeenIdSet::default();
    for believed in subjects.iter().filter_map(FastaRecord::believed) {
        if let Some(refusal) = duplicate_id(&believed.ids, &mut seen, "subject", name, name) {
            return Err(Error::search(&refusal));
        }
    }
    Ok(seen.weak_pair())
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
        Commands::Deltablast(args) => args.id_scope = scope.cloned(),
        Commands::Blastn(args) => args.id_scope = scope.cloned(),
        Commands::Tblastx(args) => args.id_scope = scope.cloned(),
        Commands::Tblastn(args) => args.id_scope = scope.cloned(),
        Commands::Blastx(args) => args.id_scope = scope.cloned(),
        Commands::Rpsblast(_)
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
/// it are kept. Nothing ends where the program's hits are their own records
/// (`hits_are_own_records`). Rare: an ordinary reading never comes here.
#[cold]
#[inline(never)]
fn refuse_subject_finds(
    scope: &crate::seqid::id_scope::IdScope,
    program: Program,
    query: &mut Vec<FastaRecord>,
    end: &mut QueryEnd,
) {
    if let Some((at, refused)) = subject_find_end(scope, program, query) {
        query.truncate(at);
        *end = refused;
    }
}

// No NCBI counterpart: NCBI's reports read the record that its scope finds by the hit's id.
/// Whether the reports of `program` show each hit as the record that it is aligned to, whatever
/// other record has its id (PD-LOSAT-NCBI-DEFECTS, line RG-ID): a query's id on a `-subject` record
/// then decides nothing, and no query is refused for it. A program joins as its engine takes that
/// form; the function goes with the last one.
fn hits_are_own_records(program: Program) -> bool {
    matches!(
        program,
        Program::Blastn
            | Program::Blastp
            | Program::Blastx
            | Program::Rpsblast
            | Program::Rpstblastn
            | Program::Tblastx
    )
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
/// reader's error on a query (`run::check_inputs`). None where the scope finds no such query: a
/// copy of a subject that another subject finds too (`Collision::SharedAndFound`) is searched, in
/// the scope of the call's own reading (`run::left_reading`); and none where the program's hits are
/// their own records (`hits_are_own_records`), which a find changes nothing of.
#[cold]
#[inline(never)]
pub(super) fn subject_find_end(
    scope: &crate::seqid::id_scope::IdScope,
    program: Program,
    query: &[FastaRecord],
) -> Option<(usize, QueryEnd)> {
    use crate::seqid::id_scope::Collision;
    if hits_are_own_records(program) {
        return None;
    }
    let (at, id) = query.iter().enumerate().find_map(|(at, record)| {
        let believed = record.believed()?;
        match scope.collision(&believed.ids, "query") {
            Collision::Differs { id } => Some((at, believed.ids.get(id)?)),
            Collision::None | Collision::Shared(_) | Collision::SharedAndFound { .. } => None,
        }
    })?;
    let refusal = crate::seqid::id_scope::subject_find_refusal(id, program.reader_name());
    let error = ReadError::Unsupported(refusal);
    let warnings = query[at].warnings.clone();
    Some((at, QueryEnd::Error(QueryError::new(error, warnings))))
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:797-799
/// The inputs of one search: the query and subject records, and the names that the reports
/// show for them where the command line shows its `-query` and `-subject` file names (the
/// `Database:` line of a `-subject` search, `User specified sequence set (Input: NAME)`).
///
/// The records come from [`read_fasta`] with the search's program and the input's role, or
/// from [`FastaRecord::new`]; blastn also takes records with packed letters ([`Inputs::packed`],
/// [`Inputs::packed_database`]). A database subject comes from [`Inputs::database`]: the engine
/// opens it by its name, as the command line opens `-db`. A PSSM query of psiblast and tblastn
/// comes from [`Inputs::pssm`] and [`Inputs::pssm_database`]: the engine reads the file, as the
/// command line reads `-in_pssm`. A query alignment of psiblast comes from [`Inputs::msa`] and
/// [`Inputs::msa_database`]: the engine reads the file as the command line reads `-in_msa`.
///
/// The records of [`read_input_records`] carry the options of their reading (the program,
/// `-parse_deflines`, and with it the query's `-strand`), and so do the inputs that
/// [`InputRecords`] makes of them ([`InputRecords::inputs`], [`InputRecords::database`],
/// [`InputRecords::against`], [`InputRecords::pssm`], [`InputRecords::msa`]): a search whose
/// options differ refuses them (`Error::Argv`, naming the option), except for a subject read under
/// another `-strand`, which its reader does not take. The constructors here take records without
/// them (from [`read_fasta`], [`read_inputs`], [`FastaRecord::new`], a strategy, or the fields of
/// an `InputRecords`): the search takes those as read with its own options, which is the caller's
/// to hold.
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
    /// Whether these are the inputs of an opening without a search (`Search::opening`), a
    /// session's, whose queries later calls name, or a resolution's: no query, of any kind.
    pub(crate) opening: bool,
    /// The search strategy whose queries and subject (or database) these are
    /// (`Inputs::strategy`).
    pub(crate) strategy: Option<&'a super::strategy::Strategy>,
    /// How the reading of the query records ended (`Inputs::query_end`); `None`: at the end of
    /// the input.
    pub(crate) query_end: Option<&'a QueryEnd>,
    /// psiblast's PHI-BLAST pattern file, its bytes (`Inputs::phi_pattern`).
    pub(crate) phi_pattern: Option<&'a [u8]>,
    /// The ids of the reading of the records under `-parse_deflines` (`InputRecords::id_scope`),
    /// which the search keeps (`set_id_scope`) where the records are that reading's
    /// (`run::check_inputs`); none for records that left their reading (`Inputs::new`).
    pub(crate) id_scope: Option<&'a std::sync::Arc<crate::seqid::id_scope::IdScope>>,
    /// The signal with which the caller stops the search (`Inputs::stop`).
    pub(crate) stop: Option<&'a crate::utils::stop::StopSignal>,
    /// Whether the results carry the values of the description table of each subject
    /// (`Inputs::subject_rows`, `Outcome::subject_row`).
    pub(crate) subject_rows: bool,
    /// The options of the reading of the query records (`InputRecords::read_options`), which the
    /// search checks (`run::check_inputs`); none for records without them.
    pub(crate) query_read: Option<&'a ReadOptions>,
    /// The options of the reading of the subject records, as `query_read`.
    pub(crate) subject_read: Option<&'a ReadOptions>,
    /// The packed letters of the query and subject records, whose `sequence` is then empty
    /// (`Inputs::packed`); none for records that hold their letters.
    pub(crate) packed: Option<PackedSides<'a>>,
}

impl<'a> Inputs<'a> {
    /// What the call's start reads of these inputs beyond the call's words (`Search::words`,
    /// which name each of them as the command line does) where it refuses a `-logfile` that names
    /// a file the run reads (`report::log_inputs`, line WQA D23): the words' options of what the
    /// call holds in memory (`search::IN_MEMORY`), and what the strategy makes the run read (its
    /// import's, which named the database the inputs show). The formats of the call's reports are
    /// not the inputs': its start gives them (`CallStart::new`).
    pub(crate) fn supplied(&self) -> crate::report::log_inputs::Supplied<'a> {
        crate::report::log_inputs::Supplied {
            in_memory: if self.opening {
                super::search::OPENING_QUERIES
            } else {
                super::search::IN_MEMORY
            },
            strategy: self.strategy.and_then(super::strategy::Strategy::reads),
            formats: &[],
        }
    }

    /// The query and subject records, shown as `query` and `subject`.
    ///
    /// Under `-parse_deflines`, the search refuses a query that a subject record finds as a record
    /// with other contents, as [`read_inputs`] refuses it, also where the queries and the subjects
    /// come from two readings, where it meets a reader's error on that query ([`QueryEnd`]): after
    /// the checks of the options and of the formats, and the reports of the query batches before
    /// the batch of that query; [`InputRecords::inputs`] keeps the ids of one reading, with which
    /// the search treats such a query as the command line does. `blastn`, `blastp`, `blastx` and
    /// `tblastx` refuse no such query: they show each hit as the subject that was hit. A query of a
    /// subject record's defline and letters is one record with it, as in one reading of both, also where they come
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
            opening: false,
            strategy: None,
            query_end: None,
            phi_pattern: None,
            id_scope: None,
            stop: None,
            subject_rows: false,
            query_read: None,
            subject_read: None,
            packed: None,
        }
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:2472-2476
    /// The query records against the BLAST database `name`: the command line's `-db name`, one
    /// or more space-separated names, resolved as there (the `BLASTDB` search path). The search
    /// opens the database.
    /// A name may be a path (`/data/db/swissprot`). The names are separated by spaces, so a path
    /// with a space needs double quotes inside the string (`"\"/data/my db/swissprot\""`).
    pub fn database(query: &'a [FastaRecord], name: &'a str) -> Self {
        Self {
            query,
            subject: &[],
            query_name: "query",
            subject_name: name,
            database: true,
            query_file: None,
            opening: false,
            strategy: None,
            query_end: None,
            phi_pattern: None,
            id_scope: None,
            stop: None,
            subject_rows: false,
            query_read: None,
            subject_read: None,
            packed: None,
        }
    }

    /// The query and subject records of two sets with packed letters, or of one set in both roles,
    /// shown as `query` and `subject`: [`Inputs::new`] for blastn records that hold their letters
    /// in less memory. Every call gives what it gives for the same records in `Inputs::new`; the
    /// other programs refuse packed records (`Error::Argv`).
    pub fn packed(query: &'a PackedRecords, subject: &'a PackedRecords) -> Self {
        Self {
            packed: Some(PackedSides {
                query: Some(query.set().side()),
                subject: Some(subject.set().side()),
            }),
            ..Self::new(query.set().records(), subject.set().records())
        }
    }

    /// The query records of a set with packed letters against the BLAST database `name`
    /// ([`Inputs::packed`], [`Inputs::database`]).
    pub fn packed_database(query: &'a PackedRecords, name: &'a str) -> Self {
        Self {
            packed: Some(PackedSides {
                query: Some(query.set().side()),
                subject: None,
            }),
            ..Self::database(query.set().records(), name)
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
            opening: false,
            strategy: Some(strategy),
            query_end: Some(strategy.query_end()),
            phi_pattern: None,
            id_scope: strategy.id_scope(),
            stop: None,
            subject_rows: false,
            query_read: None,
            subject_read: None,
            packed: None,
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

    // NCBI reference (598d8ae6): c++/include/algo/blast/core/blast_def.h:347-354
    /// The same inputs, whose search ends with [`Error::Stopped`] once
    /// `signal` is set, from any thread ([`StopSignal::stop`](super::StopSignal::stop)). The
    /// engine looks at the signal between its units of work (a subject, a part of a long subject, a
    /// group of HSPs), between the subjects and between groups of the rows that it reports, and
    /// where it writes a report; how long it takes to see it depends on the search, and no time is
    /// promised.
    ///
    /// A stopped call gives no result: [`run_collect`](super::run_collect) returns the error alone,
    /// and [`run_batches`](super::run_batches) the error in place of the batch it was searching,
    /// after which the iterator ends (the batches before it stand). The writers of
    /// [`run`](super::run()) and the file of [`run_to_file`](super::run_to_file) keep what was
    /// written, a report cut at some place. A search that ended before it saw the signal gives its
    /// whole result.
    ///
    /// The signal stays set: a search that starts with it is not run, and a new search takes a new
    /// signal. The [`Search`] can be used again.
    pub fn stop(self, signal: &'a crate::utils::stop::StopSignal) -> Self {
        Self {
            stop: Some(signal),
            ..self
        }
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:1518-1560
    /// The same inputs, whose results carry, where `ask` is true, the values of each subject's
    /// row in NCBI's description table (`Outcome::subject_row`, `Batch::subject_row`): the columns
    /// Max Score, Total Score, Query Cover, E value and Per. Ident, as NCBI's Web table names them,
    /// which `-outfmt 0 -sorthits` writes as "Score (Bits)", "Total Score", "Query cover", "E
    /// Value" and "Max Ident" (the identity as a whole number), made by the search with its hit
    /// list. The calls that hand over records ask the search for them (`run_collect`, `run_batches`
    /// and their `_written` forms); `run` and `run_to_file`, which hand over none, ignore it. Where
    /// `ask` is false, as without this call, the search makes none.
    pub fn subject_rows(self, ask: bool) -> Self {
        Self {
            subject_rows: ask,
            ..self
        }
    }

    /// How the reading of the query records ended (`Inputs::query_end`).
    pub(crate) fn end(&self) -> &'a QueryEnd {
        static INPUT: QueryEnd = QueryEnd::Input;
        self.query_end.unwrap_or(&INPUT)
    }

    /// The number of letters of each record of `role`, which the records hold or their packed side.
    pub(super) fn lengths(self, role: Role) -> impl Iterator<Item = usize> + 'a {
        let count = match role {
            Role::Query => self.query.len(),
            Role::Subject => self.subject.len(),
        };
        (0..count).map(move |index| self.length(role, index).unwrap_or(0))
    }

    /// The number of letters of record `index` of `role`; `None` past the last record.
    pub(super) fn length(&self, role: Role, index: usize) -> Option<usize> {
        let (records, packed) = match role {
            Role::Query => (self.query, self.packed.and_then(|packed| packed.query)),
            Role::Subject => (self.subject, self.packed.and_then(|packed| packed.subject)),
        };
        match packed {
            Some(side) => side.length(index),
            None => records.get(index).map(|record| record.seq().len()),
        }
    }

    /// The id that the reports show for query record `index` (`report_id`). A packed record holds
    /// the local ID that it has as a subject (`PackedSide::query_id`).
    pub(super) fn query_report_id(&self, index: usize) -> Vec<u8> {
        let record = &self.query[index];
        let Some(side) = self.packed.and_then(|packed| packed.query) else {
            return report_id(record, Role::Query, false);
        };
        let mut named = record.clone();
        named.local_id = side.query_id(index, record);
        report_id(&named, Role::Query, false)
    }

    /// The same inputs with the query records `range` alone, which keep the IDs that they have in
    /// the whole (`run_batches`).
    pub(super) fn query_batch(self, range: std::ops::Range<usize>) -> Self {
        let packed = self.packed.map(|packed| PackedSides {
            query: packed.query.map(|side| side.batch(range.clone())),
            ..packed
        });
        Self {
            query: &self.query[range],
            packed,
            ..self
        }
    }

    /// The same inputs with the subject records `records`, which hold their letters.
    pub(super) fn with_subject_letters(self, records: &'a [FastaRecord]) -> Self {
        let packed = self.packed.map(|packed| PackedSides {
            subject: None,
            ..packed
        });
        Self {
            subject: records,
            packed,
            ..self
        }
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
