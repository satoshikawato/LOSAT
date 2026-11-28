//! blast_formatter's run over the objects of a BLAST archive (`-archive`): NCBI's
//! `CBlastFormatterApp::Run` with `CRemoteBlast::LoadFromArchive` and `PrintFormattedOutput`
//! (c++/src/app/blast/blast_formatter.cpp:329-531) over the archive reader
//! (`report::archive::read`): the formats 8, 9 and 12, which write each query's Seq-aligns as
//! the archive holds them, cut to the hit list size, inside the one Seq-annot wrapper of the
//! search programs (`report::serial::seqalign::write_document_to`, decision F3-2 of line RG), the
//! format 11, which writes the archive again with the search programs' writer (`archive_out`,
//! `report::archive::writer::write_archive_document`), and the tabular formats 6, 7, 10 and 20
//! (`tabular`).
//!
//! The object loop keeps what NCBI's `CRemoteBlast` keeps from one object to the next: the
//! options of the first search object (`GetSearchOptions` builds them once: the program, the
//! taxids, the database's filtering algorithm), the hit list size that `ExtractAlgorithmOptions`
//! set last, the database that the last database object named (`m_Dbs`, which an object of
//! `-subject` sequences does not clear) and the `-out` stream, opened when the first object is
//! formatted. Where NCBI's result would depend on its servers (a database that cannot be opened
//! here), on memory its input does not decide, or on a form LOSAT does not read, the run stops
//! with LOSAT's refusal (`refusals::Refusal`) at the point where NCBI meets it.

use std::cell::RefCell;
use std::ffi::OsStr;
use std::io::{Read, Write};
use std::path::Path;

use super::archive_out;
use super::formatter_options::FormatterOptions;
use super::formatting::{extract_formatting, sam_check};
use super::refusals::{self, Refusal};
use super::search_program::{blast_type, program_type};
use super::{Options, PROGRAM};
use crate::algorithm::common::database::{
    database_error, database_error_of, list_warning_line, open_search_database, pairwise_database,
    TaxdbRun,
};
use crate::blastinput::app::{
    engine_error, options_error_bytes, output_format, prefetch_seqs_limit, xinclude_check_for,
};
use crate::blastinput::db_mask::name_mask_error;
use crate::blastinput::ncbi_environment::ApplicationSettings;
use crate::cli::{command_line_argument_error, NativeError};
use crate::ncbi_app::files::{self, OutputDevice};
use crate::ncbi_app::Diag;
use crate::ncbi_exception::{NcbiException, ThrowSite};
use crate::report::archive::fields;
use crate::report::archive::options::{ParamValue, RemoteOptions};
use crate::report::archive::read::options::{archive_request, BuiltOptions, EProgram};
use crate::report::archive::read::queries::{check_setup_letters, RenderError, SubjectSetup};
use crate::report::archive::read::request::{Bioseq, ParamSet, Queries, Subject};
use crate::report::archive::read::{
    seq_align_id, Archive, ArchiveReader, Message, Search, Severity, Stop,
};
use crate::report::archive::writer::FLUSH_BYTES;
use crate::report::run_files::{OpenFiles, OpenedFile};
use crate::report::serial::asn_input::Names;
use crate::report::serial::asn_types::read_xml::XmlStyle;
use crate::report::serial::asn_types::stream::{guess_encoding, Encoding, GuessStop};
use crate::report::serial::asn_types::view::V;
use crate::report::serial::asn_types::write::write_value;
use crate::report::serial::asn_types::ReadError;
use crate::report::serial::encoder::{Encoder, SerialError};
use crate::report::serial::seqalign::{
    write_document, write_document_posting, AnnotDesc, DatabaseDesc, SeqAlignError,
    SeqAnnotDocument, SerialFormat,
};
use crate::report::serial::seqalign_read::ReadAlign;
use crate::report::tabular::TabularSpec;
use crate::seqdb::{DbList, SeqDb, SeqDbError, SeqType, TaxidList};
use crate::seqid::defline_set::{compare, Sic};
use crate::seqid::ParsedSeqId;
use crate::writedb::cout::CoutBuf;
use crate::writedb::metadata::{OStreamBuffer, ObjectOStream};
use crate::writedb::ofstream::{BasicStream, FileBuf, IoState, StreamBuf};

// NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:506-529
/// The formatting of the archive `archive` with the command line's `options` and the
/// application's `settings` (the registry's `[BLAST] BLASTDB`), its reports written to `-out`
/// (`out` is the standard output, `files` the run's files), its diagnostics on `diag`; the exit
/// status. The errors are
/// `CATCH_ALL`'s (`super::catch_all`), after what was written before them; the stream writes what
/// it holds when the run ends (`CArgs` closes the file of `-out`; `cout` is flushed at the
/// program's end).
pub(crate) fn format_archive(
    options: &Options,
    settings: &ApplicationSettings,
    archive: &mut dyn Read,
    out: &mut dyn Write,
    files: &OpenFiles,
    diag: &mut Diag,
) -> i32 {
    let mut run = Run {
        options,
        settings,
        output: Output {
            stdout: Some(out),
            files,
            stream: None,
            formatting: false,
        },
        search_options: None,
        algorithm_options: None,
        hitlist: 0,
        database: None,
        opened: None,
        formatter_options: None,
        psi_step: Ok(0),
        taxdb: TaxdbRun::running(""),
        structured: None,
        buf: Vec::new(),
    };
    let result = run.run_all(archive, diag);
    run.output.end_object();
    match result {
        Ok(()) => 0,
        Err(error) => super::catch_all(diag, error),
    }
}

/// What the loop keeps from one archive object to the next (`CRemoteBlast`'s members, and the
/// `-out` stream of `CArgs`).
struct Run<'r, 'o> {
    options: &'r Options,
    settings: &'r ApplicationSettings,
    output: Output<'o>,
    /// The options of the first search object (`m_CBOH`, `m_TaxidList`,
    /// `m_DbFilteringAlgorithmId`, `m_Task`), which every later object is formatted with.
    search_options: Option<BuiltOptions>,
    /// The remote options of `m_CBOH` (`-outfmt 11`), built once on the first search object
    /// (`RemoteOptions::built`, `GetSearchOptions`) and set across objects (`HitlistSize`, RPS
    /// `MatrixName`, `Run::print`).
    algorithm_options: Option<RemoteOptions>,
    /// The options' hit list size: the first object's, then what `ExtractAlgorithmOptions` set
    /// for the last formatted object (`opts.SetHitlistSize` on the kept options).
    hitlist: i32,
    /// `m_Dbs`: the name and residue type of the database of the last database object.
    database: Option<(Vec<u8>, bool)>,
    /// The database opened for an earlier object (`opened_database`).
    opened: Option<OpenedDatabase>,
    /// The values of the first object's options that the reports print (`FormatterOptions`,
    /// built once with `search_options`; `None` before the first search object), with the
    /// matrix name as the next object's formatter takes it (`opts.GetMatrixName()`): an
    /// `rpsblast` or `rpstblastn` object's `GetResultSet` sets the matrix of its search
    /// statistics on those options after its formatter is made, for the objects after it
    /// (`Run::print`, with the remote options' `MatrixName`).
    formatter_options: Option<FormatterOptions>,
    /// `GetPsiNumberOfIterations`: the `Web_StepNumber` of the format options that the last
    /// object of the `psi` service read (`m_FormatOpts`; 0 without one), `Err` for a value that
    /// is no integer.
    psi_step: Result<u32, ()>,
    /// The run's record of the taxonomy database (`tabular::ObjectInputs::taxdb`).
    taxdb: TaxdbRun,
    /// Open cross-object structured document (outfmt 5, 13, 14, 15, 16; `structured::Document`).
    structured: Option<super::structured::Document>,
    /// The encoder's buffer of one output document.
    buf: Vec<u8>,
}

/// The `-out` stream: the standard output until `-out` is opened (`AsOutputFile`, at the first
/// formatted object), then `cout` or the file's `ofstream` as the release's C++ runtime has them
/// (`writedb::ofstream`, `writedb::cout`: what they hold, when a write fails, their state and its
/// exceptions).
pub(super) struct Output<'o> {
    /// The standard output until `-out` is opened.
    stdout: Option<&'o mut dyn Write>,
    /// The run's files, where `-out` is opened (`OpenFiles::create`).
    files: &'o OpenFiles,
    /// The opened stream.
    stream: Option<BasicStream<OutBuf<'o>>>,
    /// Whether an object's formatter holds the stream (`begin_object`, `end_object`).
    formatting: bool,
}

/// The buffer of the `-out` stream: the file's (`writedb::ofstream::FileBuf`, the `ofstream` of
/// an `eOutputFile` argument) or the standard output's (`writedb::cout::CoutBuf`, NCBI's `cout`:
/// the C library's `stdout`, whose block is the device's, 4096 bytes on a pipe or `/dev/full`;
/// observed with blast_formatter 2.17.0, a Seq-annot of 2390 bytes failing at its close and one
/// of 4845 bytes in its write, line RG item F3, agent C6, 2026-11-23,
/// `remaining-gaps-20261112/F/f3/tmp/c6/pc`). Its stream can be set to throw (`exceptions`).
enum OutBuf<'o> {
    File(FileBuf<OpenedFile>),
    Cout(CoutBuf<'o>),
}

impl StreamBuf for OutBuf<'_> {
    const MASKABLE: bool = true;

    fn put_bytes(&mut self, data: &[u8]) -> bool {
        match self {
            OutBuf::File(buf) => StreamBuf::put_bytes(buf, data),
            OutBuf::Cout(buf) => StreamBuf::put_bytes(buf, data),
        }
    }

    fn put_byte(&mut self, byte: u8) -> bool {
        match self {
            OutBuf::File(buf) => StreamBuf::put_byte(buf, byte),
            OutBuf::Cout(buf) => StreamBuf::put_byte(buf, byte),
        }
    }

    fn sync(&mut self) -> bool {
        match self {
            OutBuf::File(buf) => StreamBuf::sync(buf),
            OutBuf::Cout(buf) => StreamBuf::sync(buf),
        }
    }

    /// Never: blast_formatter links NCBI's connection library, which masks SIGPIPE
    /// (ncbi_socket.c:865-873), so a write to a closed pipe is a failed write like the others
    /// (observed: blast_formatter 2.17.0 aborts on a closed standard output as on `/dev/full`;
    /// line RG item F3, agent C6, 2026-11-23).
    fn closed_pipe(&self) -> bool {
        false
    }
}

impl Drop for OutBuf<'_> {
    /// At the program's end the C library writes what `stdout` holds, whatever `cout`'s state
    /// (the file of `-out` is closed by its buffer's own destructor).
    fn drop(&mut self) {
        if let OutBuf::Cout(buf) = self {
            StreamBuf::sync(buf);
        }
    }
}

impl<'o> Output<'o> {
    // NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:335
    /// `args[kArgOutput].AsOutputFile()` of `-out` `value`: opened the first time (NCBI's
    /// `Argument "out". File is not accessible` there), the same stream after.
    fn open(&mut self, value: &OsStr) -> anyhow::Result<()> {
        if self.stream.is_some() {
            return Ok(());
        }
        let stdout = self
            .stdout
            .take()
            .expect("the standard output until -out is opened");
        let file = files::open_output_device("out", value, stdout, self.files)
            .map_err(|error| command_line_argument_error(error.message()))?;
        let buf = match file {
            OutputDevice::Stdout(out) => {
                OutBuf::Cout(CoutBuf::new(out, crate::cli::NcbiStdio::cout()))
            }
            OutputDevice::File(file) => OutBuf::File(FileBuf::of_file(file)),
            // LOSAT Web's refusal of a name that it does not write, in blastdbcmd's words
            // (`OutputDevice::Refused`); the command line and the library open every name.
            OutputDevice::Refused(reason) => {
                return Err(anyhow::anyhow!(crate::seqmasks_io::run::unsupported(
                    &reason, PROGRAM
                )))
            }
        };
        self.stream = Some(BasicStream::with_buf(buf));
        Ok(())
    }

    /// The opened stream and whether it is `cout`.
    fn opened(&mut self) -> (&mut BasicStream<OutBuf<'o>>, bool) {
        let stream = self
            .stream
            .as_mut()
            .expect("-out opened at the object's start");
        let is_stdout = matches!(stream.rdbuf(), OutBuf::Cout(_));
        (stream, is_stdout)
    }

    /// Whether the opened stream is standard output (`cout`).
    pub(super) fn is_stdout(&mut self) -> bool {
        self.opened().1
    }

    /// Inserts `bytes` into the opened stream; returns `true` if `badbit` threw.
    pub(super) fn insert_throws(&mut self, bytes: &[u8]) -> bool {
        let (stream, _) = self.opened();
        stream.insert(bytes);
        stream.take_thrown()
    }

    /// Flushes the opened stream; returns `true` if `badbit` threw.
    pub(super) fn flush_throws(&mut self) -> bool {
        let (stream, _) = self.opened();
        stream.flush();
        stream.take_thrown()
    }

    /// Sets `badbit` on the opened stream and clears its thrown flag.
    pub(super) fn set_badbit(&mut self) {
        let (stream, _) = self.opened();
        stream.setstate(IoState::BAD);
        let _ = stream.take_thrown();
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:118-119
    /// The constructor of the object's formatter (`CBlastFormat`): the stream set to throw on
    /// `badbit`, which throws at once on a stream that failed before (`BLAST failed to write
    /// output`; the destructor of a formatter whose constructor threw does not run).
    fn begin_object(&mut self) -> anyhow::Result<()> {
        let (stream, _) = self.opened();
        stream.set_exceptions(IoState::BAD);
        if stream.take_thrown() {
            return Err(NativeError::write_failure().into());
        }
        self.formatting = true;
        Ok(())
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:318-324
    /// The formatter's destructor, at the object's end or on an error that leaves it: the
    /// stream's former mask (none) restored, then `flush`.
    fn end_object(&mut self) {
        if !std::mem::take(&mut self.formatting) {
            return;
        }
        let (stream, _) = self.opened();
        stream.set_exceptions(IoState::GOOD);
        stream.flush();
    }

    /// `cerr`'s tie to `cout` before a diagnostic line where the diagnostics go to `cerr`
    /// (`tied`): `cout` writes what it holds first (a file of `-out` does not). The posts of the
    /// loop come between objects, where the stream throws on nothing.
    fn before_diagnostic(&mut self, tied: bool) {
        if let Some(stream) = &mut self.stream {
            if tied && matches!(stream.rdbuf(), OutBuf::Cout(_)) {
                stream.flush();
                let _ = stream.take_thrown();
            }
        }
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:689-698
    // NCBI reference (598d8ae6): c++/src/serial/objostr.cpp:310-323
    // NCBI reference (598d8ae6): c++/src/serial/objostr.cpp:559-564
    /// Writes one serialized object (a Seq-annot or a Blast4-archive) into the stream through a
    /// fresh `ObjectOStream` (`writedb::metadata::ObjectOStream`, no diagnostic prefix): `write`
    /// receives the buffered sink and diagnostics stream, then `EndOfWrite`, and the destructor
    /// closes it. A close that fails posts `802.4` (`ObjectOStream::destroy`); a write that threw
    /// ends the run (`BLAST failed to write output`, exit status 6). Where the posts go to `cerr`
    /// and the stream is `cout`, the post's flush of `cout` (the tie) throws again inside the
    /// destructor: `std::terminate` (`NativeError::ios_failure_abort`), without the post.
    pub(super) fn write_object(
        &mut self,
        diag: &mut Diag,
        write: impl FnOnce(&mut dyn Write, &mut dyn Write) -> anyhow::Result<()>,
    ) -> anyhow::Result<()> {
        // NCBI reference (598d8ae6): c++/src/corelib/ncbidiag.cpp:6476-6492,7570-7610
        let tied = diag.is_cerr();
        let (stream, is_stdout) = self.opened();
        let tie = tied && is_stdout;
        let mut object = ObjectOStream::new(OStreamBuffer::new(stream), None);
        let mut sink = AnnotSink {
            buffer: &mut object.output,
            tie,
        };
        let written = write(&mut sink, &mut DiagWriter(&mut *diag)).and_then(|()| {
            object
                .output
                .end_of_write()
                .map_err(|_| anyhow::Error::from(thrown()))
        });
        let mut posts = Vec::new();
        object.destroy(&mut posts);
        if !posts.is_empty() {
            if tie {
                return Err(NativeError::ios_failure_abort().into());
            }
            diag.write_text(&posts);
        }
        written.map_err(|error| {
            if is_thrown(&error) {
                NativeError::write_failure().into()
            } else {
                error
            }
        })
    }

    /// The insertion of the Seq-annot of `desc` and `aligns` in `format` into the stream.
    fn write_annot(
        &mut self,
        format: SerialFormat,
        desc: AnnotDesc<'_>,
        aligns: &[V<'_>],
        buf: &mut Vec<u8>,
        diag: &mut Diag,
    ) -> anyhow::Result<()> {
        self.write_object(diag, |sink, diagnostics| {
            write_streamed(format, desc, aligns, buf, sink, diagnostics)
        })
    }
}

/// The `ios_base::failure` of the stream (a state change that met its exceptions mask), as the
/// I/O error of the writes of a Seq-annot (`AnnotSink`).
#[derive(Debug)]
struct Thrown;

impl std::fmt::Display for Thrown {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(crate::writedb::ofstream::IOS_FAILURE_WHAT)
    }
}

impl std::error::Error for Thrown {}

fn thrown() -> std::io::Error {
    std::io::Error::other(Thrown)
}

/// Whether `error` is the stream's throw (`thrown`).
fn is_thrown(error: &anyhow::Error) -> bool {
    error
        .downcast_ref::<std::io::Error>()
        .and_then(|error| error.get_ref())
        .is_some_and(|inner| inner.is::<Thrown>())
}

/// The bytes of a Seq-annot as its object stream's buffer takes them (`COStreamBuffer::Write`);
/// a throw of the stream is `thrown`. `flush` is `cerr`'s tie to `cout` before a post of a
/// replaced byte (`tie`): what the buffer and `cout` hold is written; otherwise nothing.
struct AnnotSink<'b, 'a, 'o> {
    buffer: &'b mut OStreamBuffer<'a, OutBuf<'o>>,
    tie: bool,
}

impl Write for AnnotSink<'_, '_, '_> {
    fn write(&mut self, data: &[u8]) -> std::io::Result<usize> {
        self.buffer.write_bytes(data).map_err(|_| thrown())?;
        Ok(data.len())
    }

    fn flush(&mut self) -> std::io::Result<()> {
        if self.tie {
            self.buffer.end_of_write().map_err(|_| thrown())?;
            let stream = self.buffer.output();
            stream.flush();
            if stream.take_thrown() {
                return Err(thrown());
            }
        }
        Ok(())
    }
}

/// The diagnostics as a stream, for the posts of the bytes that NCBI's object stream replaces
/// while it writes a Seq-annot (`write_document_posting`).
struct DiagWriter<'d, 'a>(&'d mut Diag<'a>);

impl Write for DiagWriter<'_, '_> {
    fn write(&mut self, buf: &[u8]) -> std::io::Result<usize> {
        self.0.write_text(buf);
        Ok(buf.len())
    }

    fn flush(&mut self) -> std::io::Result<()> {
        Ok(())
    }
}

/// The database that an earlier object opened: its name, residue type and title, and the
/// warnings of its taxid list, which NCBI posts each time it opens it again.
struct OpenedDatabase {
    name: Vec<u8>,
    protein: bool,
    title: Vec<u8>,
    warnings: Vec<u8>,
    /// The database restricted to the options' taxid list: NCBI's BLAST database data loader of
    /// the tabular formats' subjects (`tabular::ObjectInputs::database`).
    db: SeqDb,
}

impl<'r, 'o> Run<'r, 'o> {
    /// Runs `objects` and, on clean EOF, closes any open structured document (`PrintEpilog`).
    /// On a read error or trailing garbage, the document is left unclosed (D15).
    fn run_all(&mut self, archive: &mut dyn Read, diag: &mut Diag) -> anyhow::Result<()> {
        self.objects(archive, diag)?;
        if let Some(mut doc) = self.structured.take() {
            doc.finish(&mut self.output, diag)?;
        }
        Ok(())
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/api/remote_blast.cpp:796-818
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/remote_blast.cpp:1657-1665
    /// The `CRemoteBlast` made of a stream and the loop of `LoadFromArchive`: the encoding guessed
    /// (`CFormatGuess`, accepting ASN.1 text, ASN.1 binary and ASN.1-style XML), then each object
    /// read, its messages posted and, unless it is the error archive, formatted.
    fn objects(&mut self, archive: &mut dyn Read, diag: &mut Diag) -> anyhow::Result<()> {
        let guessed = guess_encoding(archive);
        let mut reader = match guessed.encoding {
            Ok(Encoding::Text) => ArchiveReader::new(guessed.into_text(Names::BLAST_ARCHIVE)),
            Ok(Encoding::Binary) => {
                ArchiveReader::binary(guessed.into_binary(Names::BLAST_ARCHIVE))
            }
            Ok(Encoding::Xml) => {
                ArchiveReader::xml(guessed.into_xml(XmlStyle::Asn, Names::BLAST_ARCHIVE))
            }
            Ok(Encoding::Other) => return Err(invalid_archive()),
            Err(GuessStop::Exception(exception)) => return Err(exception_error(&exception)),
            Err(GuessStop::Undecided(what)) => return Err(Refusal::Undecided(what).into()),
        };
        while let Some((read, posts)) = reader.next_archive() {
            for post in &posts {
                post_line(&mut self.output, diag, &post.line(None));
            }
            let archive = read.map_err(read_error)?;
            self.object(archive, diag)?;
        }
        Ok(())
    }

    /// One object as `LoadFromArchive` reads it (its messages, then the request: `CImportStrategy`
    /// and, for the first search object, `GetSearchOptions`) and `PrintFormattedOutput` formats
    /// it. When a structured document (5, 13-16) is already open, every later object — including
    /// Error objects (D3) — is formatted inside that document.
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/remote_blast.cpp:1727-1739
    // NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:453-490
    fn object(&mut self, archive: Archive, diag: &mut Diag) -> anyhow::Result<()> {
        self.post_messages(&archive.messages, diag)?;
        if self.structured.is_some() {
            return self.structured_next(archive.search, diag);
        }
        let search = match archive.search.map_err(stop_error)? {
            Some(search) => search,
            None => return Ok(()),
        };
        if let Subject::Database(name) = &search.request.subject {
            self.database = Some((name.clone(), search.request.db_is_protein()));
        }
        // NCBI reference (598d8ae6): c++/src/algo/blast/api/remote_blast.cpp:1733-1737
        if search.request.service == b"psi" {
            self.psi_step = match search
                .request
                .param(ParamSet::Format, b"Web_StepNumber")
                .map(|param| param.value().choice())
            {
                None => Ok(0),
                Some(("integer", value)) => Ok(value.int() as u32),
                Some(_) => Err(()),
            };
        }
        if self.search_options.is_none() {
            let options = archive_request(&search.request).map_err(|e| exception_error(&e))?;
            self.hitlist = options.hitlist_size();
            self.formatter_options = Some(FormatterOptions::of(&options));
            self.algorithm_options = Some(RemoteOptions::built(&options));
            self.search_options = Some(options);
        }
        let printed = self.print(search, diag);
        if self.structured.is_none() {
            self.output.end_object();
        }
        printed
    }

    /// Formats object 2..N (search or Error) inside an already-open structured document.
    fn structured_next(
        &mut self,
        search: Result<Option<Search>, Stop>,
        diag: &mut Diag,
    ) -> anyhow::Result<()> {
        let mut doc = self.structured.take().expect("open structured document");
        let outcome = match search.map_err(stop_error)? {
            None => doc.error_object(&mut self.output, diag),
            Some(search) => {
                if search.request.service == b"psi" {
                    self.psi_step = match search
                        .request
                        .param(ParamSet::Format, b"Web_StepNumber")
                        .map(|param| param.value().choice())
                    {
                        None => Ok(0),
                        Some(("integer", value)) => Ok(value.int() as u32),
                        Some(_) => Err(()),
                    };
                }
                let search_options = self.search_options.as_ref().expect("options of object 1");
                let database = match doc.database_key() {
                    Some((name, protein)) => {
                        let (res, _warnings) = opened_database_checked(
                            &mut self.opened,
                            name,
                            protein,
                            search_options,
                            self.settings,
                        );
                        Some(&res?.db)
                    }
                    None => None,
                };
                let sets = search
                    .results
                    .alignment_sets(&search.request.queries)
                    .map_err(stop_error)?;
                let masks = search
                    .results
                    .masks(search.request.queries.num_queries(), || {
                        search.request.query_is_translated()
                    })
                    .map_err(stop_error)?;
                let alignments = search.results.alignments();
                let iteration = if search_options.program == EProgram::PsiBlast {
                    self.psi_step.map(|step| (step != u32::MAX).then_some(step))
                } else {
                    Ok(None)
                };
                let obj_args = super::structured::ObjectArgs {
                    settings: self.settings,
                    options: search_options,
                    database,
                    taxdb: &self.taxdb,
                    iteration,
                };
                doc.object(
                    &obj_args,
                    &search.request,
                    &search.results,
                    &sets,
                    &alignments,
                    &masks,
                    &mut self.output,
                    diag,
                )
            }
        };
        self.structured = Some(doc);
        outcome
    }

    /// The stored messages as `LoadFromArchive` posts them at the diagnostic level `Warning`:
    /// the text alone, in LOSAT's words (`wording::losat_bytes`); `Info` and `Trace` are below the
    /// level. A `Fatal` message ends NCBI's program (`abort`): refused.
    // NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:505
    // (`LoadFromArchive` posts each message with `LOG_POST`, cited at
    // `report::archive::read::messages`.)
    fn post_messages(&mut self, messages: &[Message], diag: &mut Diag) -> anyhow::Result<()> {
        for message in messages {
            match message.severity {
                Severity::Info | Severity::Trace => {}
                Severity::Fatal => return Err(Refusal::FatalMessage.into()),
                Severity::Warning | Severity::Error | Severity::Critical => {
                    let mut line = crate::wording::losat_bytes(&message.text).into_owned();
                    line.push(b'\n');
                    post_line(&mut self.output, diag, &line);
                }
            }
        }
        Ok(())
    }

    // NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:335-359
    // NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:426-430
    // NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:453-467
    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:2957-2962
    // (the formats up to 4: `-max_target_seqs`, or the larger of the description and alignment
    // counts where `-num_descriptions` or `-num_alignments` is given, cited at
    // `blastinput::report_counts::report_counts_from`.)
    /// Whether the command line's options set the hit list size of `ExtractAlgorithmOptions` for
    /// the output format `outfmt`, so that the options' own size is not kept.
    fn options_set_hitlist(&self, outfmt: i32) -> bool {
        let options = self.options;
        options.max_target_seqs.is_some()
            || options.num_alignments.is_some()
            || (outfmt <= output_format::FLAT_QUERY_ANCHORED_NO_IDENTITIES
                && options.num_descriptions.is_some())
    }

    /// `PrintFormattedOutput` of one search object, in NCBI's order: `-out` opened, the
    /// formatting options of the object (`extract_formatting` with the kept hit list size, its
    /// warnings), the check of SAM, the queries (`check_queries`), the database or the subject
    /// sequences (`subject_database`), the formatter's constructor (`Output::begin_object`), the
    /// check of the XInclude formats (13 and 14 without `-out`); the output formats that LOSAT
    /// does not write are refused there, after NCBI's errors that come before any output. The
    /// kept options then take the object's hit list size and an RPS object's matrix
    /// (`SetMatrixName` of `GetResultSet`); the format 11 writes the archive of the object with
    /// them (`CBlastFormat::WriteArchive`, `archive_out::write_archive`); the others read the
    /// results (`GetResultSet`: the alignments of each query, the masks), the prefetch's
    /// variable, and write the Seq-annot of each query that has alignments
    /// (`x_PrintStructuredReport`, `Output::write_annot`) or the tabular report of the object
    /// (`tabular::print_object`).
    fn print(&mut self, mut search: Search, diag: &mut Diag) -> anyhow::Result<()> {
        self.output.open(&self.options.out)?;
        // A negative hit list size (an archive that NCBI's searches do not write, probes
        // P9.005, P9.009): `ExtractAlgorithmOptions` keeps it where no option sets the size, and
        // posts its warning (`hitlist_size < 5`) as for 0, which the handler reads in its place.
        let formatting = extract_formatting(self.options, self.hitlist.max(0) as usize)?;
        post_line(&mut self.output, diag, &formatting.warnings);
        let set_hitlist = self.options_set_hitlist(formatting.choice.number);
        if self.hitlist >= 0 || set_hitlist {
            self.hitlist = i32::try_from(formatting.counts.hitlist_size)
                .expect("a hit list size that the handler read from an int");
        }
        let search_options = self
            .search_options
            .as_ref()
            .expect("the options of the first search object");
        let program = program_type(search_options.program);
        sam_check(&formatting.choice, program.blastn)?;
        let request = &search.request;
        check_queries(&request.queries)?;
        let database = match &self.database {
            Some((name, protein)) => Some(opened_database_checked(
                &mut self.opened,
                name,
                *protein,
                search_options,
                self.settings,
            )),
            None => {
                check_subjects(&request.subject)?;
                None
            }
        };
        let database = match database {
            Some((outcome, warnings)) => {
                post_line(&mut self.output, diag, &warnings);
                Some(outcome?)
            }
            None => None,
        };
        // NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:402-422
        self.output.begin_object()?;
        if database.is_none() {
            let (warnings, end) = setup_subjects(&request.subject, search_options.program)?;
            post_line(&mut self.output, diag, &warnings);
            if let Some(end) = end {
                return Err(end);
            }
        }
        xinclude_check_for(&formatting.choice, Some(Path::new(&self.options.out)))?;
        if let Some(refusal) = refusals::output_format(formatting.choice.number) {
            return Err(refusal.into());
        }
        // The options' matrix name when this object's formatter was made, before `GetResultSet`.
        let matrix_name = self
            .formatter_options
            .as_ref()
            .and_then(|options| options.matrix_name.clone());
        let algo = self
            .algorithm_options
            .as_mut()
            .expect("the options of the first search object");
        // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_args.cpp:2978
        // `ExtractAlgorithmOptions` sets the hit list size in the options of every object
        // (`SetHitlistSize`), which only the format 11 writes.
        algo.set(fields::HITLIST_SIZE, ParamValue::Integer(self.hitlist));
        // NCBI reference (598d8ae6): c++/src/algo/blast/api/remote_blast.cpp:2205-2215
        // `GetResultSet` sets the matrix of an `rpsblast` or `rpstblastn` object's search
        // statistics on the kept options (`SetMatrixName`): the remote parameter that the format
        // 11 writes of this object, and the name that the formatters of the objects after it take.
        if let Some(matrix) = search.results.search_stats(&request.service).matrix {
            algo.set(fields::MATRIX_NAME, ParamValue::Str(matrix.clone()));
            self.formatter_options
                .as_mut()
                .expect("the options of the first search object")
                .matrix_name = Some(matrix);
        }
        if formatting.choice.number == output_format::ARCHIVE_FORMAT {
            let database = self.database.as_ref().map(|(name, _)| name.as_slice());
            return archive_out::write_archive(
                &search,
                search_options,
                algo,
                database,
                self.psi_step,
                &mut self.output,
                &mut self.buf,
                diag,
            );
        }
        let sets = search
            .results
            .alignment_sets(&request.queries)
            .map_err(stop_error)?;
        let masks = search
            .results
            .masks(request.queries.num_queries(), || {
                request.query_is_translated()
            })
            .map_err(stop_error)?;
        let structured = super::structured::is_structured(formatting.choice.number);
        let tabular = TabularSpec::of_formatter(&formatting.choice).is_some();
        let pairwise = (output_format::PAIRWISE..=output_format::FLAT_QUERY_ANCHORED_NO_IDENTITIES)
            .contains(&formatting.choice.number);
        if !structured && !tabular && !pairwise && prefetch_seqs_limit()? == Some(i32::MAX) {
            return Err(Refusal::Prefetch.into());
        }
        let iteration = if search_options.program == EProgram::PsiBlast {
            self.psi_step.map(|step| (step != u32::MAX).then_some(step))
        } else {
            Ok(None)
        };
        if structured {
            let subjects = if database.is_none() {
                Some(std::mem::replace(
                    &mut search.request.subject,
                    Subject::Database(Vec::new()),
                ))
            } else {
                None
            };
            let out_path = Path::new(&self.options.out);
            let open_args = super::structured::OpenArgs {
                options: search_options,
                formatter: self
                    .formatter_options
                    .as_ref()
                    .expect("the options of the first search object"),
                choice: &formatting.choice,
                queries: &search.request.queries,
                hitlist: self.hitlist as u32,
                believe: self.options.parse_deflines,
                out_path,
                database: database.map(|d| (d.name.as_slice(), d.protein, &d.db)),
                subjects,
                side_file_sink: self.output.files.side_file_sink(out_path),
            };
            let mut doc = super::structured::Document::open(open_args, &mut self.output, diag)?;
            let alignments = search.results.alignments();
            let obj_args = super::structured::ObjectArgs {
                settings: self.settings,
                options: search_options,
                database: database.map(|d| &d.db),
                taxdb: &self.taxdb,
                iteration,
            };
            let outcome = doc.object(
                &obj_args,
                &search.request,
                &search.results,
                &sets,
                &alignments,
                &masks,
                &mut self.output,
                diag,
            );
            doc.remember_obj1_queries(search.request.queries);
            self.structured = Some(doc);
            return outcome;
        }
        let alignments = search.results.alignments();
        if tabular || pairwise {
            let inputs = super::tabular::ObjectInputs {
                settings: self.settings,
                options: search_options,
                believe: self.options.parse_deflines,
                choice: &formatting.choice,
                formatter: self
                    .formatter_options
                    .as_ref()
                    .expect("the options of the first search object"),
                matrix_name: matrix_name.as_deref(),
                hitlist: self.hitlist as u32,
                database: database.map(|database| (database.name.as_slice(), &database.db)),
                taxdb: &self.taxdb,
                iteration,
            };
            let mut sink = TabularSink {
                output: &mut self.output,
                diag,
            };
            if pairwise {
                let pairwise_inputs = super::pairwise::PairwiseInputs {
                    formatting: &formatting,
                    masks: &masks,
                };
                return super::pairwise::print_object(
                    &inputs,
                    &pairwise_inputs,
                    request,
                    &search.results,
                    &sets,
                    &alignments,
                    &mut sink,
                );
            }
            return super::tabular::print_object(&inputs, request, &sets, &alignments, &mut sink);
        }
        psi_round(iteration, sets.len())?;
        let format = match formatting.choice.number {
            output_format::ASN_TEXT => SerialFormat::AsnText,
            output_format::ASN_BINARY => SerialFormat::AsnBinary,
            _ => SerialFormat::Json,
        };
        // `PruneSeqalign` takes the size as an unsigned int: a negative size is its value modulo
        // 2^32.
        let number = self.hitlist as u32;
        for set in sets {
            let set = &alignments[set];
            if set.is_empty() {
                continue;
            }
            let pruned = prune_seqalign(set, number).map_err(stop_error)?;
            let (task, program_number) = blast_type(search_options.program)?;
            let desc = AnnotDesc {
                task,
                program: program_number,
                database: match &database {
                    Some(database) => DatabaseDesc::of_name(
                        &database.name,
                        &database.title,
                        program.subject_nucleotide,
                    ),
                    None => DatabaseDesc::None,
                },
            };
            self.output
                .write_annot(format, desc, &pruned, &mut self.buf, diag)?;
        }
        Ok(())
    }
}

/// The `-out` stream and the diagnostics of a tabular report (`tabular::ReportSink`): the bytes
/// inserted into the stream, whose failure (`badbit`, which throws) ends the run with `BLAST
/// failed to write output`.
struct TabularSink<'x, 'o, 'd> {
    output: &'x mut Output<'o>,
    diag: &'x mut Diag<'d>,
}

impl super::tabular::ReportSink for TabularSink<'_, '_, '_> {
    fn write(&mut self, bytes: &[u8]) -> anyhow::Result<()> {
        let (stream, _) = self.output.opened();
        stream.insert(bytes);
        if stream.take_thrown() {
            return Err(NativeError::write_failure().into());
        }
        Ok(())
    }

    fn flush(&mut self) -> anyhow::Result<()> {
        let (stream, _) = self.output.opened();
        stream.flush();
        if stream.take_thrown() {
            return Err(NativeError::write_failure().into());
        }
        Ok(())
    }

    fn post(&mut self, lines: &[u8]) {
        post_line(self.output, self.diag, lines);
    }

    fn badbit(&mut self) -> anyhow::Error {
        let (stream, _) = self.output.opened();
        stream.setstate(IoState::BAD);
        let _ = stream.take_thrown();
        NativeError::write_failure().into()
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1911-1931
    // NCBI reference (598d8ae6): c++/src/serial/objostr.cpp:317-324
    // NCBI reference (598d8ae6): c++/src/corelib/ncbidiag.cpp:6476-6492,7570-7610
    /// The search programs' end of a failed write in the alignments (`ReportStream`'s
    /// `Site::Alignments`): the vestigial `out2`, an object stream on the report's stream, flushes
    /// it again in its destructor (while the insertion's exception unwinds, or as its own flush at
    /// the alignments' end) and posts 802.4 where that flush fails. A file keeps the bytes it could
    /// not write, so the flush fails again; standard output keeps none (`CoutBuf`), so only the
    /// alignments' own flush posts there, and where the posts go to `cerr` the post's flush of
    /// `cout` (the tie) throws inside the post: `std::terminate`. blast_formatter's posts carry
    /// no application name.
    fn alignments_failed(&mut self, error: anyhow::Error, flushing: bool) -> anyhow::Error {
        let tied = self.diag.is_cerr();
        let (_, is_stdout) = self.output.opened();
        if is_stdout && !flushing {
            return error;
        }
        if is_stdout && tied {
            return NativeError::ios_failure_abort().into();
        }
        self.diag
            .write_text(crate::report::ostream::cannot_close_post_tagged("").as_bytes());
        error
    }
}

/// Posts `text` (whole diagnostic lines, none when empty) after the standard output written
/// before it (`Output::before_diagnostic`).
pub(super) fn post_line(output: &mut Output<'_>, diag: &mut Diag, text: &[u8]) {
    if text.is_empty() {
        return;
    }
    // NCBI reference (598d8ae6): c++/src/corelib/ncbidiag.cpp:6476-6492,7570-7610
    output.before_diagnostic(diag.is_cerr());
    diag.write_text(text);
}

/// The Seq-annot of one query of an archive: the program's type and database in its `desc`, and
/// the query's Seq-aligns as read, cut by `prune_seqalign`; `spill` takes the encoder's final
/// bytes after each Seq-align (`Spill`).
struct ArchiveDocument<'d> {
    desc: AnnotDesc<'d>,
    aligns: &'d [V<'d>],
    spill: Option<&'d RefCell<Spill<'d>>>,
}

impl SeqAnnotDocument for ArchiveDocument<'_> {
    fn desc(&self) -> AnnotDesc<'_> {
        self.desc
    }

    /// Each Seq-align as the archive holds it (`asn_types::write::write_value`): NCBI's
    /// formatter writes the objects it read.
    fn write_aligns<E: Encoder>(&self, enc: &mut E) {
        for align in self.aligns {
            enc.element();
            write_value(enc, align.ty, align.value);
            if let Some(spill) = self.spill {
                spill.borrow_mut().after_element(enc);
            }
        }
    }
}

/// The bytes that a Seq-annot's encoder has made final, handed on after a Seq-align once it holds
/// `FLUSH_BYTES` of them (`Encoder::flush_to`), so that a Seq-annot of any size is written with
/// little memory, as NCBI's object stream writes through its buffer. The ASN.1 text and binary
/// formats keep the last `SPILL_LAG` bytes back (`lag`): a Seq-annot that their plain encoder
/// stops on is written again through `Traced` behind the `written` bytes (`write_streamed`), and
/// NCBI's buffer (4096 bytes) had written more than those when it posted the first replaced byte.
pub(super) struct Spill<'w> {
    out: &'w mut dyn Write,
    lag: usize,
    /// The final bytes held back.
    held: Vec<u8>,
    /// The bytes handed to `out`.
    written: usize,
    /// The first error of `out`, after which nothing more is handed on.
    error: Option<std::io::Error>,
}

/// The bytes that `Spill` keeps back for the ASN.1 text and binary formats.
pub(super) const SPILL_LAG: usize = 2 * crate::writedb::ofstream::BUFSIZ;

impl<'w> Spill<'w> {
    pub(super) fn new(out: &'w mut dyn Write, lag: usize) -> Self {
        Spill {
            out,
            lag,
            held: Vec::new(),
            written: 0,
            error: None,
        }
    }

    pub(super) fn into_parts(self) -> (Vec<u8>, usize, Option<std::io::Error>) {
        (self.held, self.written, self.error)
    }

    /// After an element of a long list: the encoder's final bytes handed on, once it
    /// holds `FLUSH_BYTES` and has met no error.
    pub(super) fn after_element<E: Encoder>(&mut self, enc: &mut E) {
        if self.error.is_some() || enc.error().is_some() || enc.buffered() < FLUSH_BYTES {
            return;
        }
        let handed = if self.lag == 0 {
            let mut counted = Counted {
                inner: &mut *self.out,
                bytes: 0,
            };
            let handed = enc.flush_to(&mut counted, false);
            self.written += counted.bytes;
            handed
        } else {
            enc.flush_to(&mut self.held, false).and_then(|()| {
                let count = self.held.len().saturating_sub(self.lag);
                self.out.write_all(&self.held[..count])?;
                self.held.drain(..count);
                self.written += count;
                Ok(())
            })
        };
        if let Err(error) = handed {
            self.error = Some(error);
        }
    }
}

/// A writer that counts the bytes it passes on.
struct Counted<'w> {
    inner: &'w mut dyn Write,
    bytes: usize,
}

impl Write for Counted<'_> {
    fn write(&mut self, data: &[u8]) -> std::io::Result<usize> {
        let count = self.inner.write(data)?;
        self.bytes += count;
        Ok(count)
    }

    fn flush(&mut self) -> std::io::Result<()> {
        self.inner.flush()
    }
}

/// A writer that drops the first `skip` bytes it is given (those that `Spill` handed on).
pub(super) struct SkipWriter<'w> {
    pub(super) inner: &'w mut dyn Write,
    pub(super) skip: usize,
}

impl Write for SkipWriter<'_> {
    fn write(&mut self, data: &[u8]) -> std::io::Result<usize> {
        let dropped = self.skip.min(data.len());
        self.skip -= dropped;
        self.inner.write_all(&data[dropped..])?;
        Ok(data.len())
    }

    fn flush(&mut self) -> std::io::Result<()> {
        self.inner.flush()
    }
}

/// `write_document_to` of the Seq-annot of `desc` and `aligns` to `out`, element by element
/// (`Spill`): the plain encoder of `format`, then what it holds; a Seq-annot with a string byte
/// that NCBI's ASN.1 text or binary stream writes as `#` with an error message is written again
/// through `Traced` (`write_document_posting`, no prefix: blast_formatter sets none), the bytes
/// already handed on dropped. On another error of the encoder the bytes handed on stay written.
fn write_streamed(
    format: SerialFormat,
    desc: AnnotDesc<'_>,
    aligns: &[V<'_>],
    buf: &mut Vec<u8>,
    out: &mut dyn Write,
    diagnostics: &mut dyn Write,
) -> anyhow::Result<()> {
    buf.clear();
    let (plain, held, written, error) = {
        let spill = RefCell::new(Spill {
            out: &mut *out,
            lag: if format == SerialFormat::Json {
                0
            } else {
                SPILL_LAG
            },
            held: Vec::new(),
            written: 0,
            error: None,
        });
        let document = ArchiveDocument {
            desc,
            aligns,
            spill: Some(&spill),
        };
        let plain = write_document(format, &document, buf);
        let mut spill = spill.borrow_mut();
        (
            plain,
            std::mem::take(&mut spill.held),
            spill.written,
            spill.error.take(),
        )
    };
    if let Some(error) = error {
        return Err(error.into());
    }
    match plain {
        Ok(()) => {
            out.write_all(&held)?;
            out.write_all(buf)?;
            Ok(())
        }
        Err(SerialError::NonVisibleChar(byte)) => {
            let document = ArchiveDocument {
                desc,
                aligns,
                spill: None,
            };
            let mut skip = SkipWriter {
                inner: out,
                skip: written,
            };
            write_document_posting(format, byte, &document, None, buf, &mut skip, diagnostics)
        }
        Err(error) => Err(unwritable(error, format)),
    }
}

/// The refusal of a value of the Seq-annot that the plain encoder of `format` stopped on, other
/// than a byte that NCBI writes as `#` (`Refusal::Unwritable`); an error of another kind is the
/// writer's.
fn unwritable(error: SerialError, format: SerialFormat) -> anyhow::Error {
    let what = match error {
        SerialError::JsonDouble(_) => "a NaN or an infinite real number",
        SerialError::OctetString => "an OCTET STRING",
        SerialError::Unwritten(what) => what,
        other => return SeqAlignError::Serial(other).into(),
    };
    Refusal::Unwritable(what, format.outfmt()).into()
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:1014-1040
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:690-698
/// `PruneSeqalign` of a Seq-align set to `number`, the hit list size (`m_HitlistSize`): the
/// Seq-aligns of the first `number` subjects, a new subject where the subject's id (row 1) does
/// not match the one before; a `disc` Seq-align counts as one more and is kept without the
/// check. NCBI writes the Seq-annot of a query with alignments also when nothing is left.
pub(super) fn prune_seqalign<'a, A: Pruned<'a>>(set: &[A], number: u32) -> Result<Vec<A>, Stop> {
    let mut kept = Vec::with_capacity(set.len());
    let mut previous: Option<&ParsedSeqId> = None;
    let mut count: u32 = 0;
    for &align in set {
        if align.disc() {
            count = count.wrapping_add(1);
        } else {
            let subject = align.subject_id()?;
            if previous.is_none_or(|previous| compare(subject, previous) != Sic::Yes) {
                count = count.wrapping_add(1);
            }
            if count > number {
                break;
            }
            previous = Some(subject);
        }
        kept.push(align);
    }
    Ok(kept)
}

/// A Seq-align as `PruneSeqalign` reads it: an archive's node (formats 8, 9 and 12) or one that
/// the tabular formats read after the ungapped split (`ReadAlign`).
pub(super) trait Pruned<'a>: Copy {
    /// Whether its segments are `disc`.
    fn disc(self) -> bool;
    /// `GetSeq_id` of row 1.
    fn subject_id(self) -> Result<&'a ParsedSeqId, Stop>;
}

impl<'a> Pruned<'a> for V<'a> {
    fn disc(self) -> bool {
        self.field("segs").choice().0 == "disc"
    }

    fn subject_id(self) -> Result<&'a ParsedSeqId, Stop> {
        seq_align_id(self, 1)
    }
}

impl<'a> Pruned<'a> for ReadAlign<'a> {
    fn disc(self) -> bool {
        self.variant() == "disc"
    }

    fn subject_id(self) -> Result<&'a ParsedSeqId, Stop> {
        self.seq_id(1)
    }
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:170-180
// NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:199-221
// NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:164-165
// NCBI reference (598d8ae6): c++/include/algo/blast/api/sseqloc.hpp:261-266
/// `x_ExtractQueries` and the scope of its first query (`GetScope` of the first): NCBI's errors of
/// a PSSM without a query or with a set of them (`std::runtime_error`, exit status 255) and of a
/// location other than `whole` or `int` (`LOSAT engine error`, exit status 3); a Bioseq without
/// an id (where NCBI reads the first id through a null pointer) and a request without a query
/// (the scope of the first of an empty vector) are refused.
pub(super) fn check_queries(queries: &Queries) -> anyhow::Result<()> {
    let count = match queries {
        Queries::Pssm(_) => {
            let query = queries
                .pssm()
                .and_then(|pssm| pssm.field("pssm").get("query"));
            let Some(query) = query else {
                return Err(NativeError::std_exception("PSSM has no query").into());
            };
            match query.choice() {
                ("seq", bioseq) if bioseq.field("id").item(0).is_none() => {
                    return Err(Refusal::Undecided(QUERY_WITHOUT_ID).into())
                }
                ("seq", _) => 1,
                _ => {
                    return Err(NativeError::std_exception(
                        "Cannot have multiple queries in a PSSM",
                    )
                    .into())
                }
            }
        }
        Queries::SeqLocList(_) => {
            let mut count = 0;
            for loc in queries.seq_locs() {
                if !matches!(loc.choice().0, "whole" | "int") {
                    return Err(engine_error(
                        "Only whole or int typed seq_loc is supported for CBlastQueryVector",
                    ));
                }
                count += 1;
            }
            count
        }
        Queries::BioseqSet(_) => {
            let bioseqs = queries.bioseqs();
            if bioseqs.iter().any(|bioseq| bioseq.ids().next().is_none()) {
                return Err(Refusal::Undecided(QUERY_WITHOUT_ID).into());
            }
            bioseqs.len()
        }
    };
    if count == 0 {
        return Err(Refusal::Undecided(
            "the scope of the first query of a request without a query",
        )
        .into());
    }
    Ok(())
}

/// What NCBI dereferences for a query Bioseq without an id.
const QUERY_WITHOUT_ID: &str = "the first id of a query that has no id";

// NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:234-246
// NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:390-392
/// `s_ConvertSubjects2TSeqLocVector` of the object's subject sequences (no database object came
/// before): a Bioseq without its length is NCBI's unset member (invalid input); one without an
/// id NCBI ranks (`*seqid` of a null `CRef`) and no subject at all (`front()` of an empty vector;
/// the archive reader makes a `seq-loc-list` subject an empty list) are refused.
fn check_subjects(subject: &Subject) -> anyhow::Result<()> {
    let bioseqs = subject.bioseqs();
    for bioseq in &bioseqs {
        if bioseq.best_id().is_none() {
            return Err(Refusal::Undecided("the best id of a subject that has none").into());
        }
        if bioseq.length().is_none() {
            return Err(invalid_archive());
        }
    }
    if bioseqs.is_empty() {
        return Err(Refusal::Undecided("the first subject of a request without one").into());
    }
    Ok(())
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:270-283
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:129-140
// NCBI reference (598d8ae6): c++/src/algo/blast/api/local_db_adapter.cpp:107-148
// NCBI reference (598d8ae6): c++/src/algo/blast/api/seqsrc_multiseq.cpp:510-526
// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_setup_cxx.cpp:732-797
// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_setup_cxx.cpp:1124-1152
/// The formatter's constructor of an object of subject sequences in its scan mode
/// (`BL2SEQ_LEGACY` unset, `s_InitializeSubject`): `MakeSeqSrc` sets up the subjects
/// (`SetupSubjects_OMF`), which reads each subject Bioseq whole, in order
/// (`queries::check_setup_letters`, by the program's subject molecule, `GetSubjectEncoding`;
/// the programs for which that function aborts set up nothing here). A Bioseq of 0 letters is
/// skipped with the warning `<id> <title>: Subject sequence contains no data` (`GetSeqIdString`
/// of the id that `FindBestChoice` with `BestRank` picks, the first title; probes `of6_s_empty`,
/// `of6_e_*` of agent E3, 2026-11-27). The first exception (rethrown at the setup with its
/// message, `NCBI_RETHROW_SAME`: at line 793 a `CBlastException`, at 797 any other) is the
/// report of the chain (`ReportAll`) in a `CBlastException` `eSeqSrcInit`, NCBI's engine error
/// (exit status 3), in every output format, before the object's first byte (probes
/// `of6_slen_huge`, `of6_slen_short`, `of8_slen_big`, `of6_s_*`, `of6_c_*`, `of6_e_nodata`); a
/// read that LOSAT does not reproduce is refused (`Err`, before any warning). A Bioseq that
/// declares 4294967295 letters and reads (a delta whose segments resolve) ends there at its
/// length (`query_length`), the same way. The warnings of the Bioseqs before NCBI's end, and
/// that end.
fn setup_subjects(
    subject: &Subject,
    program: EProgram,
) -> anyhow::Result<(Vec<u8>, Option<anyhow::Error>)> {
    let mut warnings = Vec::new();
    if std::env::var_os("BL2SEQ_LEGACY").is_some() {
        return Ok((warnings, None));
    }
    let protein = match program {
        EProgram::Blastn
        | EProgram::Megablast
        | EProgram::DiscMegablast
        | EProgram::VecScreen
        | EProgram::Mapper
        | EProgram::Tblastn
        | EProgram::PsiTblastn
        | EProgram::Tblastx => false,
        EProgram::Blastp
        | EProgram::Blastx
        | EProgram::PsiBlast
        | EProgram::DeltaBlast
        | EProgram::PhiBlastp => true,
        EProgram::RpsBlast | EProgram::RpsTblastn | EProgram::PhiBlastn => {
            return Ok((warnings, None))
        }
    };
    for (index, bioseq) in subject.bioseqs().into_iter().enumerate() {
        let end: anyhow::Error = match check_setup_letters(bioseq, protein) {
            // The location of the subject is `0` to `length - 1` of its declared length
            // (`s_ConvertSubjects2TSeqLocVector`): after a read, `GetLength` of one that declares
            // 4294967295 letters (`kInvalidSeqPos`) throws (`query_length`).
            Ok(SubjectSetup::Read) if bioseq.length() == Some(i64::from(u32::MAX)) => {
                let length = query_length(index, bioseq);
                let seq_src = NcbiException::new(SEQ_SRC_INIT, length.what());
                NativeError::exception(&seq_src).into()
            }
            Ok(SubjectSetup::Read) => continue,
            Ok(SubjectSetup::Empty) => {
                warnings.extend_from_slice(b"Warning: ");
                if let Some(id) = bioseq.best_id() {
                    crate::seqid::label::content(id, false, &mut warnings);
                    warnings.push(b' ');
                }
                warnings.extend_from_slice(bioseq.title().unwrap_or_default());
                warnings.extend_from_slice(b": Subject sequence contains no data\n");
                continue;
            }
            Err(RenderError::Exception(exception)) => {
                let message = exception.get_msg().to_vec();
                let line = if exception.first_site().kind.starts_with("CBlastException::") {
                    793
                } else {
                    797
                };
                let setup = exception.rethrow_same(
                    "src/algo/blast/api/blast_setup_cxx.cpp",
                    line,
                    "BLAST::ncbi::blast::SetupSubjects_OMF",
                    message,
                );
                // The message is the chain's report (`ReportAll`), in LOSAT's words (`what`).
                let seq_src = NcbiException::new(SEQ_SRC_INIT, setup.what());
                NativeError::exception(&seq_src).into()
            }
            Err(RenderError::Unsupported(what)) => return Err(Refusal::SubjectSetup(what).into()),
            Err(RenderError::Write(error)) => return Err(error.into()),
        };
        return Ok((warnings, Some(end)));
    }
    Ok((warnings, None))
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:231-255
// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_objmgr_tools.cpp:323-344
// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_setup_cxx.cpp:858-859
/// The throw of `CBlastQuerySourceOM::GetLength` at the subject `index` (counted over every
/// subject Bioseq) of the setup (`max_subjlen`, after its letters are read), whose location
/// is `kInvalidSeqPos` letters long: `Could not find length of query # <index> with Seq-id
/// [<AsFastaString of its id>]` (the id that `FindBestChoice` with `BestRank` picks). NCBI's
/// report of it names its module but no function (probe C of agent E3c, 2026-11-28:
/// `of*_c_dlen*`, `of6_c_dlen_p`, and `of6_l_dlen_nolegacy*` of agent E3L).
fn query_length(index: usize, bioseq: Bioseq<'_>) -> NcbiException {
    let mut message =
        format!("Could not find length of query # {index} with Seq-id [").into_bytes();
    if let Some(id) = bioseq.best_id() {
        crate::seqid::label::fasta(id, &mut message);
    }
    message.push(b']');
    NcbiException::new(QUERY_LENGTH, message)
}

/// Where `CBlastQuerySourceOM::GetLength` throws.
const QUERY_LENGTH: ThrowSite = ThrowSite {
    file: "src/algo/blast/api/blast_objmgr_tools.cpp",
    line: 337,
    kind: "CBlastException::eInvalid",
    function: Some("BLAST::"),
};

/// Where `s_CheckForBlastSeqSrcErrors` throws the error of a sequence source's setup.
const SEQ_SRC_INIT: ThrowSite = ThrowSite {
    file: "src/algo/blast/api/local_db_adapter.cpp",
    line: 120,
    kind: "CBlastException::eSeqSrcInit",
    function: Some("BLAST::ncbi::blast::s_CheckForBlastSeqSrcErrors"),
};

// NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:374-385
// NCBI reference (598d8ae6): c++/src/algo/blast/api/uniform_search.cpp:100-106
// NCBI reference (598d8ae6): c++/src/algo/blast/api/uniform_search.cpp:124-131
// The formatter gives the search database a positive list where the options' taxid list is not
// empty, and a negative list where their negative taxid list is not empty; the second list of a
// database throws (`CBlastException` `eInvalidArgument`, which `CATCH_ALL` reports as an engine
// error, exit status 3), before the database is opened.
/// `opened_database` after the formatter's id lists: both taxid lists of the options are NCBI's
/// engine error.
fn opened_database_checked<'d>(
    opened: &'d mut Option<OpenedDatabase>,
    name: &[u8],
    protein: bool,
    options: &BuiltOptions,
    settings: &ApplicationSettings,
) -> (anyhow::Result<&'d OpenedDatabase>, Vec<u8>) {
    let set = |list: &Option<Vec<i32>>| list.as_ref().is_some_and(|list| !list.is_empty());
    if set(&options.taxid_list) && set(&options.negative_taxid_list) {
        let exception = NcbiException::new(SET_NEGATIVE_GI_LIST, ID_LISTS);
        return (Err(NativeError::exception(&exception).into()), Vec::new());
    }
    opened_database(opened, name, protein, options, settings)
}

/// Where `CSearchDatabase::SetNegativeGiList` throws.
const SET_NEGATIVE_GI_LIST: ThrowSite = ThrowSite {
    file: "src/algo/blast/api/uniform_search.cpp",
    line: 127,
    kind: "CBlastException::eInvalidArgument",
    function: Some("ncbi::blast::CSearchDatabase::SetNegativeGiList"),
};

/// The message of `SET_NEGATIVE_GI_LIST`.
const ID_LISTS: &str = "Cannot have more than one type of id list filtering.";

// NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:364-387
// NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:285-297
// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:380-398
/// The database of a database search as `PrintFormattedOutput` opens it, through the search
/// programs' open path (`common::database::open_search_database`, the list of
/// `SeqDb::restrict`, the alias files' counts, the formatter's reopening of each name and its
/// filtering algorithm): the database (its title for the Seq-annot) and the warnings of the
/// taxid list, which come before the outcome. NCBI opens the database with the taxid list of the
/// first object's options (`GetSeqDb`); an error of NCBI's database reader there makes NCBI ask
/// its servers for the database (`CRemoteBlastDbDataLoader`): refused (`Refusal::Database`,
/// decisions F3-5 and F3-6 (1) of line RG). The negative taxid list is built of the positive one
/// (an empty list where the request has only a negative one; both lists are
/// `opened_database_checked`'s error), so it restricts nothing. The
/// formatter's reopening of each name without the list (`GetBlastDbInfo`) and the filtering
/// algorithm (`Filtering algorithm ID N is not supported.`) end with `LOSAT database error`
/// (NCBI's `BLAST Database error`), exit status 2. An object whose database was opened for an
/// earlier one reuses it: the options are the first object's, so NCBI opens it again the same
/// way and posts the same warnings.
fn opened_database<'d>(
    opened: &'d mut Option<OpenedDatabase>,
    name: &[u8],
    protein: bool,
    options: &BuiltOptions,
    settings: &ApplicationSettings,
) -> (anyhow::Result<&'d OpenedDatabase>, Vec<u8>) {
    let reused = opened
        .as_ref()
        .is_some_and(|database| database.name == name && database.protein == protein);
    if !reused {
        let mut warnings = Vec::new();
        match open_database(name, protein, options, settings, &mut warnings) {
            Ok((title, db)) => {
                *opened = Some(OpenedDatabase {
                    name: name.to_vec(),
                    protein,
                    title,
                    warnings,
                    db,
                });
            }
            Err(error) => return (Err(error), warnings),
        }
    }
    let database = opened.as_ref().expect("opened above or before");
    (Ok(database), database.warnings.clone())
}

/// `opened_database` of a database not opened before: its title (`pairwise_database`) and the
/// restricted database, the warnings of its taxid list appended to `warnings`.
fn open_database(
    name: &[u8],
    protein: bool,
    options: &BuiltOptions,
    settings: &ApplicationSettings,
    warnings: &mut Vec<u8>,
) -> anyhow::Result<(Vec<u8>, SeqDb)> {
    let text = std::str::from_utf8(name)
        .map_err(|_| Refusal::Database(String::from_utf8_lossy(name).into_owned()))?;
    let seqtype = if protein {
        SeqType::Protein
    } else {
        SeqType::Nucleotide
    };
    let mut db: SeqDb = open_search_database(name, seqtype, settings)
        .map_err(|error| remote_database(&error, text))?;
    if let Some(taxids) = options
        .taxid_list
        .as_ref()
        .filter(|taxids| !taxids.is_empty())
    {
        let list = DbList::Taxids(TaxidList::Positive(taxids.iter().copied().collect()));
        let mut posted = Vec::new();
        let restricted = db.restrict(&list, &mut posted);
        for warning in posted {
            warnings.extend(list_warning_line(warning, None));
        }
        restricted.map_err(|error| remote_database(&error, text))?;
    }
    db.check_alias_values()
        .map_err(|error| remote_database(&error, text))?;
    // `GetSearchOptions` keeps the filtering algorithm of the options only when it is not -1
    // (remote_blast.cpp:2056-2059).
    let filtering = options.db_filtering_algorithm_id.filter(|&id| id != -1);
    db.read_name_records(name, filtering.is_some())
        .map_err(|error| database_error(error, PROGRAM))?;
    if let Some(id) = filtering {
        db.name_mask_details(id)
            .map_err(|error| name_mask_error(&error, PROGRAM))?;
    }
    Ok((pairwise_database(&db).definition, db))
}

/// An error of NCBI's database reader where `GetSeqDb` opens the database `name`: a
/// `CSeqDBException` makes NCBI ask its servers (refused); another exception of NCBI's leaves
/// for `CATCH_ALL`; a database that LOSAT does not read is LOSAT's refusal.
fn remote_database(error: &SeqDbError, name: &str) -> anyhow::Error {
    match error.ncbi_exception() {
        Some(exception) if !exception.kind().starts_with("CSeqDBException::") => {
            NativeError::exception(exception).into()
        }
        Some(_) => Refusal::Database(name.to_string()).into(),
        None if error.ncbi_message().is_some() => Refusal::Database(name.to_string()).into(),
        None => database_error_of(error, PROGRAM),
    }
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:456-462
// NCBI reference (598d8ae6): c++/src/algo/blast/api/remote_blast.cpp:2645-2662
/// The round that `PrintOneResultSet` takes of each of an object's `sets` result sets, of its
/// `iteration` (as `Run::print` reads it, `Err` for a `Web_StepNumber` that is no integer): the
/// formats' one owner of the check. `GetPsiNumberOfIterations` is called in the loop over the
/// result sets, so such a step throws at the first set (`GetInteger`, a serial exception: probe
/// E1 probe1 O8 in 6, 7, 20 and 8) and not where there is none.
pub(super) fn psi_round(
    iteration: Result<Option<u32>, ()>,
    sets: usize,
) -> anyhow::Result<Option<u32>> {
    match iteration {
        Ok(round) => Ok(round),
        Err(()) if sets == 0 => Ok(None),
        Err(()) => Err(invalid_archive()),
    }
}

/// `Invalid input format for BLAST Archive.`: the `CInputException` that `Run` throws for an
/// input of another format and for a `CSerialException` of the loop (`BLAST query/options
/// error`, exit status 1).
pub(super) fn invalid_archive() -> anyhow::Error {
    options_error_bytes(b"Invalid input format for BLAST Archive.")
}

/// The archive reader's error, as the loop ends with it: a `CSerialException` is
/// `invalid_archive`; the end of the text inside the root object (`CEofException`, a
/// `CIOException` that `CATCH_ALL` ends without a post) keeps the exit status 0.
fn read_error(error: ReadError) -> anyhow::Error {
    match error {
        ReadError::Serial(_) => invalid_archive(),
        ReadError::Eof => NativeError::silent_end().into(),
        ReadError::Exception(exception) => exception_error(&exception),
        ReadError::Std(what) => NativeError::std_exception(what).into(),
        ReadError::OutOfMemory => NativeError::out_of_memory().into(),
        ReadError::Unsupported(text) => Refusal::UnreadArchive(text).into(),
    }
}

/// Where NCBI's code stops on the archive (`Stop`), as the run ends there: the serial exceptions
/// of a CHOICE or an unset member are `invalid_archive` (the loop's `catch`); an exception is
/// `exception_error`'s; a null pointer (an element stated as `NULL` in a list too), an `abort`
/// and a read of memory the input does not decide are refused.
pub(super) fn stop_error(stop: Stop) -> anyhow::Error {
    match stop {
        Stop::Exception(exception) => exception_error(&exception),
        Stop::InvalidSelection { .. } | Stop::Unassigned { .. } => invalid_archive(),
        Stop::NullPointer(what) | Stop::Abort(what) | Stop::Undefined(what) => {
            Refusal::Undecided(what).into()
        }
        Stop::NullElement => Refusal::Undecided("an element stated as NULL in a list").into(),
    }
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.hpp:216-228
/// An exception of NCBI's that leaves the loop, by its class: a serial exception is
/// `invalid_archive`; the others are `NativeError::exception`'s (a `CBlastException`,
/// `CRemoteBlastException` too, by its code and message; a `CSeqDBException`; `Error: ` with
/// `what()`). The archive reader and the request's options raise no `CInputException` or
/// `CArgException`.
fn exception_error(exception: &NcbiException) -> anyhow::Error {
    let kind = exception.kind();
    let class = kind.split("::").next().unwrap_or(kind);
    match class {
        "CSerialException" => invalid_archive(),
        class if crate::wording::SERIAL_EXCEPTION_CLASSES.contains(&class) => invalid_archive(),
        _ => NativeError::exception(exception).into(),
    }
}

#[cfg(test)]
#[path = "archive_tests.rs"]
mod archive_tests;
