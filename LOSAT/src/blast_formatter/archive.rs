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

use std::ffi::OsStr;
use std::hash::Hasher;
use std::io::{Read, Write};
use std::path::Path;

use rustc_hash::FxHasher;

use super::archive_out;
use super::formatter_options::FormatterOptions;
use super::formatting::{extract_formatting, sam_check};
use super::own_record::HitIds;
use super::refusals::{self, formats_of, FormatsName, Refusal};
use super::search_program::{blast_type, program_type, ProgramType};
use super::{Options, PROGRAM};
use crate::algorithm::common::database::{
    database_error, database_error_of, list_warning_line, open_search_database, pairwise_database,
    two_id_lists_error, PrefetchFormat, TaxdbRun,
};
use crate::blastinput::app::{
    engine_error, options_error_bytes, output_format, parse_formatting_string, prefetch_seqs_limit,
    xinclude_check_for,
};
use crate::blastinput::db_mask::name_mask_error;
use crate::blastinput::ncbi_environment::ApplicationSettings;
use crate::blastinput::report_counts::ReportCounts;
use crate::cli::{command_line_argument_error, NativeError};
use crate::ncbi_app::files::{self, OutputDevice};
use crate::ncbi_app::Diag;
use crate::ncbi_exception::{NcbiException, ThrowSite};
use crate::report::archive::fields;
use crate::report::archive::options::{ParamValue, RemoteOptions};
use crate::report::archive::read::options::{archive_request, BuiltOptions, EProgram};
use crate::report::archive::read::queries::{
    check_bioseq_ids, check_setup_letters, RenderError, SubjectSetup,
};
use crate::report::archive::read::request::{Bioseq, ParamSet, Queries, Request, Subject};
use crate::report::archive::read::{
    seq_align_id, Archive, ArchiveReader, Message, Search, Severity, Stop,
};
use crate::report::archive::writer::FLUSH_BYTES;
use crate::report::db_subject::Shown;
use crate::report::ostream::{ObjectPieces, ReportStream, ReportWrite, Site};
use crate::report::query_warnings::{write_posts_part, HitPosts, PartCarry};
use crate::report::run_files::OpenFiles;
use crate::report::serial::asn_ber::AsnBinaryEncoder;
use crate::report::serial::asn_input::Names;
use crate::report::serial::asn_text::AsnTextEncoder;
use crate::report::serial::asn_types::read::{Built, ClassSet};
use crate::report::serial::asn_types::read_xml::XmlStyle;
use crate::report::serial::asn_types::stream::{guess_encoding, Encoding, GuessStop};
use crate::report::serial::asn_types::table::member;
use crate::report::serial::asn_types::view::V;
use crate::report::serial::asn_types::write::ValueWriter;
use crate::report::serial::asn_types::ReadError;
use crate::report::serial::encoder::{Encoder, PassSink, ReplacedChar, SerialError, Traced};
use crate::report::serial::json::{JsonEncoder, JsonThrow};
use crate::report::serial::seqalign::{
    document_pass, hand_on_thrown, json_throw, post_thrown, write_seq_annot, AnnotDesc,
    DatabaseDesc, SeqAlignError, SeqAnnotDocument, SerialFormat,
};
use crate::report::serial::seqalign_read::ReadAlign;
use crate::report::tabular::TabularSpec;
use crate::seqdb::{DbList, DbUse, SeqDb, SeqDbError, SeqType, TaxidList};
use crate::seqid::defline_set::match_keys_hashed;
use crate::seqid::mask_handle::with_handle_key;
use crate::seqid::relation::{hash_handle_bytes, AddedHandles};
use crate::seqid::ParsedSeqId;

// NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:506-529
/// The formatting of the archive `archive` with the command line's `options` and the
/// application's `settings` (the registry's `[BLAST] BLASTDB`), its reports written to `-out`
/// (`out` is the standard output, `files` the run's files), its diagnostics on `diag`; the exit
/// status. The errors are
/// `CATCH_ALL`'s (`super::catch_all`), after what was written before them; the stream writes what
/// it holds when the run ends (`CArgs` closes the file of `-out`; `cout` is flushed at the
/// program's end), and a failed write of it that NCBI does not report ends a run that ended well
/// with exit status 6 (`Output::end`).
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
            sam_records: None,
            posts: Posts::default(),
        },
        search_options: None,
        algorithm_options: None,
        hitlist: 0,
        database: None,
        opened: None,
        formatter_options: None,
        psi_step: Ok(0),
        taxdb: TaxdbRun::unprefixed(),
        loaders: super::tabular::LoaderRun::default(),
        subject_index: std::cell::Cell::new(0),
        shown: ReportCounts::default().shown(),
        structured: None,
        buf: Vec::new(),
    };
    let result = run.run_all(archive, diag);
    match run.output.end(result) {
        Ok(()) => 0,
        Err(error) => super::catch_all(diag, error),
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/remote_blast.cpp:796-818
/// Opens the typed archive reader for `archive` after guessing its encoding, with NCBI's registry
/// of classes as blast_formatter's process has built it before it reads the archive (a new one
/// for each reading: the run's, and `archive_databases`'s reading of its own).
fn open_archive_reader(archive: &mut dyn Read) -> anyhow::Result<ArchiveReader<&mut dyn Read>> {
    let guessed = guess_encoding(archive);
    let built = Built::starting(Names::BLAST_ARCHIVE.start);
    match guessed.encoding {
        Ok(Encoding::Text) => Ok(ArchiveReader::new(
            guessed.into_text(Names::BLAST_ARCHIVE, built),
        )),
        Ok(Encoding::Binary) => Ok(ArchiveReader::binary(
            guessed.into_binary(Names::BLAST_ARCHIVE, built),
        )),
        Ok(Encoding::Xml) => Ok(ArchiveReader::xml(guessed.into_xml(
            XmlStyle::Asn,
            Names::BLAST_ARCHIVE,
            built,
        ))),
        Ok(Encoding::Other) => Err(invalid_archive()),
        Err(GuessStop::Exception(exception)) => Err(exception_error(&exception)),
        Err(GuessStop::Undecided(what)) => Err(Refusal::Undecided(what).into()),
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/remote_blast.cpp:796-818
/// The objects of the archive `archive` as `Run::objects` reads them, each given to `visit` with
/// the messages that the reader posted while it read it, until the end of the data or the first
/// error (`visit`'s, or that of an archive whose encoding is none that NCBI reads). The classes
/// that `visit` gives back, those that the process built while it formatted the object
/// ([`Formatted::classes`]), are in NCBI's registry when the next object is read; those that it
/// may have built, or not (the second set: `Run::unsure_classes`), refuse an object that names one
/// of them, in the formats `formats` (`PREFETCH_THROW_CLASSES`).
fn each_object(
    archive: &mut dyn Read,
    formats: FormatsName,
    visit: &mut dyn FnMut(
        Result<Archive, ReadError>,
        Vec<crate::report::serial::asn_types::Post>,
    ) -> anyhow::Result<(ClassSet, ClassSet)>,
) -> anyhow::Result<()> {
    let mut reader = open_archive_reader(archive)?;
    while let Some((read, posts)) = reader.next_archive() {
        if reader.classes_mut().asked_unsure() {
            return Err(super::tabular::refused_in(formats, PREFETCH_THROW_CLASSES));
        }
        let (built, unsure) = visit(read, posts)?;
        let classes = reader.classes_mut();
        classes.note_set(&built);
        classes.note_unsure(&unsure);
    }
    Ok(())
}

/// The refusal of an object that names a class of the definition lines (`:Blast-def-line`) where
/// another type belongs, after an object whose prefetch a lookup's throw ended: NCBI knows the
/// class if the prefetch loaded a database sequence before the throw (`Subjects::prefetch`).
const PREFETCH_THROW_CLASSES: &str = "an object that names a definition line's type where another \
     type belongs, after an object with an id whose lookup in the database throws, where the \
     database sequences that NCBI BLAST+'s prefetch loads before the throw decide what it reads";

/// What of a search object and of its formatting decides the classes that blast_formatter's
/// process has built once it has formatted the object ([`Formatted::classes`]).
#[derive(Clone, Copy, Debug)]
struct Formatted {
    /// The kind of the object's queries.
    queries: QueryKind,
    /// The output format (`-outfmt`'s number).
    outfmt: i32,
    /// Whether the object's results hold a Seq-align.
    has_alignments: bool,
    /// The counts of the description lines and the alignments that the pairwise reports (0 to 4)
    /// show of each query (`-num_descriptions`, `-num_alignments`).
    shown: Shown,
    /// Whether the report read a subject's Bioseq in a way that builds the classes of its
    /// definition lines: its prefetch, a table's row, a pairwise report's description table or
    /// alignment display, or another report's hits read a database sequence, or extracted the
    /// binary definition lines of a query Bioseq or a `-subject` Bioseq that holds them
    /// (`tabular::LoaderRun::subjects_read`).
    report_read: bool,
    /// Whether the archive of the format 11 is written from the PSSM of the results
    /// (`archive_out::results_pssm`), not from the object's queries.
    results_pssm: bool,
}

impl Formatted {
    /// The classes that blast_formatter's process has built once it has formatted the object (its
    /// build point after each archive), measured with NCBI 2.17.0 for queries of each kind: the
    /// options' ([`ClassSet::OPTIONS`]); by the kind of the queries, a Bioseq-set's walk
    /// ([`ClassSet::BIOSEQ_SET_QUERIES`]), the Bioseq-set of a PSSM's archive in the format 11
    /// ([`ClassSet::PSSM_ARCHIVE`], unless the archive is that of the results' PSSM), a
    /// Seq-loc-list's fetch from the database ([`ClassSet::LOCATED_QUERIES`], and its definition
    /// lines where the format loads the queries, [`loads_queries`](Self::loads_queries)); the
    /// definition lines' where a subject was read from the database
    /// ([`reads_subjects`](Self::reads_subjects)); where the results hold a Seq-align, those of
    /// the alignments that the pairwise reports 0 to 4 show ([`ClassSet::PAIRWISE`],
    /// [`ClassSet::QUERY_ANCHORED`]: none with `-num_alignments 0`), of the Seq-annots
    /// ([`ClassSet::SEQ_ANNOT`]) and of SAM ([`ClassSet::SAM`]); those of the XML of `-outfmt 5`,
    /// its hits' only with a Seq-align. An error archive builds none ([`ClassSet::EMPTY`]).
    fn classes(&self) -> ClassSet {
        use output_format::{
            ARCHIVE_FORMAT, ASN_BINARY, ASN_TEXT, FLAT_QUERY_ANCHORED_NO_IDENTITIES, JSON_SEQALIGN,
            PAIRWISE, QUERY_ANCHORED_IDENTITIES, SAM, XML,
        };
        let outfmt = self.outfmt;
        let mut built = ClassSet::OPTIONS;
        match self.queries {
            QueryKind::BioseqSet => built = built.union(ClassSet::BIOSEQ_SET_QUERIES),
            QueryKind::Pssm if outfmt == ARCHIVE_FORMAT && !self.results_pssm => {
                built = built.union(ClassSet::PSSM_ARCHIVE);
            }
            QueryKind::Pssm => {}
            QueryKind::SeqLocList => {
                built = built.union(ClassSet::LOCATED_QUERIES);
                if self.loads_queries() {
                    built = built.union(ClassSet::DEFLINES);
                }
            }
        }
        if self.reads_subjects() {
            built = built.union(ClassSet::DEFLINES);
        }
        if self.has_alignments {
            // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1550-1551
            // NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1916-1918
            // The pairwise reports keep the first `-num_alignments` hits (`PruneSeqalign`), and
            // `DisplaySeqalign` of none returns before its iterators.
            built = built.union(match outfmt {
                PAIRWISE..=FLAT_QUERY_ANCHORED_NO_IDENTITIES if self.shown.alignments == 0 => {
                    ClassSet::EMPTY
                }
                PAIRWISE => ClassSet::PAIRWISE,
                QUERY_ANCHORED_IDENTITIES..=FLAT_QUERY_ANCHORED_NO_IDENTITIES => {
                    ClassSet::QUERY_ANCHORED
                }
                SAM => ClassSet::SAM,
                ASN_TEXT | ASN_BINARY | JSON_SEQALIGN => ClassSet::SEQ_ANNOT,
                _ => ClassSet::EMPTY,
            });
        }
        if outfmt == XML {
            built = built.union(ClassSet::BLAST_OUTPUT);
            if self.has_alignments {
                built = built.union(ClassSet::BLAST_OUTPUT_HITS);
            }
        }
        built
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:689-707
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:750-753
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:767
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1479
    // NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:431-445
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1121-1130
    /// Whether the format's report loads the Bioseqs of the queries through the object's scope:
    /// not the Seq-annots 8, 9 and 12 (`x_PrintStructuredReport` writes the Seq-aligns alone),
    /// SAM only where the results hold a Seq-align (it writes, and so loads, nothing without
    /// one), the archive 11 unless it is written from the PSSM of the results (the archive of
    /// the queries calls `GetBioseqSet`, the one of the results' PSSM no query's), every other
    /// format (the tables, the pairwise reports, the XML and organism reports).
    fn loads_queries(&self) -> bool {
        use output_format::{ARCHIVE_FORMAT, ASN_BINARY, ASN_TEXT, JSON_SEQALIGN, SAM};
        match self.outfmt {
            ASN_TEXT | ASN_BINARY | JSON_SEQALIGN => false,
            SAM => self.has_alignments,
            ARCHIVE_FORMAT => !self.results_pssm,
            _ => true,
        }
    }

    // NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:713-753
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:833-837
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:570-611
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:1084-1091
    // NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:737-739
    /// Whether the formatting read a subject's Bioseq in a way that built the classes of its
    /// definition lines (only where the results hold a Seq-align): none in the Seq-annots and the
    /// archive (`PrefetchFormat::reports_load_no_subject`; at `PRE_FETCH_SEQS_LIMIT=2147483647`
    /// NCBI's prefetch loads the database sequences for 8, 9 and 12 too, and LOSAT refuses that
    /// run, `Refusal::Prefetch`); in the other reports, where the report itself read one
    /// (`report_read`: their prefetch loaded one, a table's row read one, a pairwise report's
    /// description table or alignment display showed one, another report wrote one; without the
    /// prefetch, `6 qseqid evalue` reads none, nor a pairwise report that shows no description
    /// line and no alignment) that is a database sequence, or a query Bioseq or a `-subject`
    /// Bioseq with binary definition lines where the read extracts them
    /// (`tabular::SubjectSource::builds_deflines`), with a database or without (bl2seq).
    fn reads_subjects(&self) -> bool {
        self.has_alignments
            && !PrefetchFormat::of(self.outfmt, false).reports_load_no_subject()
            && self.report_read
    }
}

/// The kind of an object's queries (`Blast4-queries`), which decides what its formatting builds
/// ([`Formatted::classes`]).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum QueryKind {
    BioseqSet,
    Pssm,
    SeqLocList,
}

impl QueryKind {
    fn of(queries: &Queries) -> Self {
        match queries {
            Queries::BioseqSet(_) => Self::BioseqSet,
            Queries::Pssm(_) => Self::Pssm,
            Queries::SeqLocList(_) => Self::SeqLocList,
        }
    }
}

/// The databases that a blast_formatter run of an archive file opens, with what the options of
/// its first search object ask of them (no NCBI counterpart; line WQA D26, the files of
/// `-logfile` that the run reads; [`archive_databases`]).
#[derive(Debug, Default, PartialEq, Eq)]
pub(crate) struct ArchiveDatabases {
    /// The database of each database search object (`Subject::Database`, with its molecule,
    /// `db_is_protein`), as `Run::object` takes it, each once.
    pub(crate) databases: Vec<(Vec<u8>, SeqType)>,
    /// The first search object's options (`archive_request`, kept for every object as
    /// `Run::search_options`) restrict each database to a taxid list (`opened_database`).
    taxid_list: bool,
    /// Those options name a filtering algorithm (`db_filtering_algorithm_id` other than -1),
    /// whose description `opened_database` reads of each database.
    filtering: bool,
    /// The program of those options (`program_type`), which decides what SAM and the organism
    /// report read of each database (`SubjectReads::of`); none where they were not read.
    program: Option<ProgramType>,
}

impl ArchiveDatabases {
    /// What the run of `run_use` (the command line's, `log_inputs::db_use`) can open of the
    /// files of each database: that, and what the archive's options ask and their program decides
    /// (`DbUse::note_archive_options`).
    pub(crate) fn use_of(&self, run_use: DbUse) -> DbUse {
        let mut db_use = run_use;
        db_use.note_archive_options(self.taxid_list, self.filtering, self.program);
        db_use
    }
}

/// The databases that a blast_formatter run of the archive file `path` opens (no NCBI
/// counterpart; line WQA D26, the files of `-logfile` that the run reads), up to the first object
/// that the run stops at, with the options of the first search object as `Run::object` builds
/// them (`archive_request`: none when they do not build, and the run stops there; none when they
/// give a taxid list and a negative one, which `opened_database_checked` refuses before it opens
/// a database). Only a regular file is read, which a second reading finds as the run does: the
/// standard input (`-`), a pipe or a device is read once, by the run, and names none here (as
/// `log_inputs::strategy_names` reads a strategy file). None for a file that does not open.
pub(crate) fn archive_databases(path: &OsStr) -> ArchiveDatabases {
    let mut found = ArchiveDatabases::default();
    if !std::fs::metadata(Path::new(path)).is_ok_and(|metadata| metadata.is_file()) {
        return found;
    }
    let Ok(mut archive) = files::open_text_file(path) else {
        return found;
    };
    let mut options_read = false;
    let Ok(mut reader) = open_archive_reader(&mut archive) else {
        return found;
    };
    while let Some(read) = reader.next_request() {
        let Ok(Ok(Some(request))) = read else {
            if matches!(read, Ok(Ok(None))) {
                continue;
            }
            break;
        };
        if !options_read {
            options_read = true;
            let Ok(options) = archive_request(&request) else {
                break;
            };
            if taxid_lists_checked(&options).is_err() {
                break;
            }
            found.taxid_list = is_set(&options.taxid_list);
            found.filtering = options.db_filtering_algorithm_id.is_some_and(|id| id != -1);
            found.program = Some(program_type(options.program));
        }
        if let Subject::Database(name) = &request.subject {
            let seqtype = if request.db_is_protein() {
                SeqType::Protein
            } else {
                SeqType::Nucleotide
            };
            if !found
                .databases
                .iter()
                .any(|(known, known_type)| known == name && *known_type == seqtype)
            {
                found.databases.push((name.clone(), seqtype));
            }
        }
    }
    found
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
    /// What the objects before left in NCBI's database loaders (`tabular::ObjectInputs::loaders`).
    loaders: super::tabular::LoaderRun,
    /// The run's index of the subject that outfmt 7's next header names
    /// (`tabular::ObjectInputs::subject_index`).
    subject_index: std::cell::Cell<u32>,
    /// The counts of the description lines and the alignments that the pairwise reports show of
    /// each query, as the last formatted object's options set them (`ReportCounts::shown`).
    shown: Shown,
    /// Open cross-object structured document (outfmt 5, 13, 14, 15, 16; `structured::Document`).
    structured: Option<super::structured::Document>,
    /// The encoder's buffer of one output document.
    buf: Vec<u8>,
}

/// The `-out` stream: the standard output until `-out` is opened (`AsOutputFile`, at the first
/// formatted object), then NCBI's stream of it, the search programs' report stream
/// (`ReportStream::formatter_output`: the command line's standard output or the file, which each
/// object's formatter sets to throw while it lives, `begin_object`, `end_object`), or the
/// caller's writer of a library run's or LOSAT Web's standard output, the tools' caller stream
/// that throws (`files::formatter_standard_output`).
pub(super) struct Output<'o> {
    /// The standard output until `-out` is opened.
    stdout: Option<&'o mut dyn Write>,
    /// The run's files, where `-out` is opened (`OpenFiles::create`).
    files: &'o OpenFiles,
    /// The opened stream.
    stream: Option<OutStream<'o>>,
    /// Whether an object's formatter holds the stream (`begin_object`, `end_object`).
    formatting: bool,
    /// The object's SAM records (`ReportSink::sam_records`), which `end_object` writes after the
    /// formatter's end.
    sam_records: Option<crate::report::sam::SamDocument>,
    /// The stream's own posts (`Core::post`'s 802.4), which go where the diagnostics go
    /// (`drain_posts`).
    posts: Posts,
}

/// The opened `-out` stream (`Output`).
enum OutStream<'o> {
    /// NCBI's stream: the command line's standard output, or a file.
    Report(ReportStream),
    /// The caller's writer of a library run's or LOSAT Web's standard output
    /// (`files::formatter_standard_output`: each insertion written at once, a flush of NCBI's
    /// flushes the writer; a failed write fails every later one, and a failure while a formatter
    /// lives ends the run with "BLAST failed to write output", exit status 6, `CATCH_ALL`'s: the
    /// caller's writers are tied by nothing, so no `std::terminate`).
    Caller(files::OutputFile<'o>),
}

/// The posts of the stream (`ReportStream::formatter_output`), kept until the run writes them
/// with its diagnostics (`Output::drain_posts`).
#[derive(Clone, Default)]
struct Posts(std::sync::Arc<std::sync::Mutex<Vec<u8>>>);

impl Posts {
    /// The posts kept so far, which are forgotten.
    fn take(&self) -> Vec<u8> {
        std::mem::take(
            &mut *self
                .0
                .lock()
                .unwrap_or_else(std::sync::PoisonError::into_inner),
        )
    }
}

impl Write for Posts {
    fn write(&mut self, buf: &[u8]) -> std::io::Result<usize> {
        self.0
            .lock()
            .unwrap_or_else(std::sync::PoisonError::into_inner)
            .extend_from_slice(buf);
        Ok(buf.len())
    }

    fn flush(&mut self) -> std::io::Result<()> {
        Ok(())
    }
}

/// Whether `error` is the report stream's failed write of an object that it took whole
/// (`is_undecided_report_write_failure`): NCBI's pieces of the object decide NCBI's end.
fn is_undecided(error: &anyhow::Error) -> bool {
    error
        .downcast_ref::<std::io::Error>()
        .is_some_and(crate::report::ostream::is_undecided_report_write_failure)
}

impl<'o> Output<'o> {
    // NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:335
    /// `args[kArgOutput].AsOutputFile()` of `-out` `value`: opened the first time (NCBI's
    /// `Argument "out". File is not accessible` there), the same stream after. `tied`: the
    /// diagnostics go to `cerr` (`Diag::is_cerr`), whose posts flush standard output first.
    fn open(&mut self, value: &OsStr, tied: bool) -> anyhow::Result<()> {
        if self.stream.is_some() {
            return Ok(());
        }
        let stdout = self
            .stdout
            .take()
            .expect("the standard output until -out is opened");
        let file = files::open_output_device("out", value, stdout, self.files)
            .map_err(|error| command_line_argument_error(error.message()))?;
        let posts = Box::new(self.posts.clone());
        let stream = match file {
            OutputDevice::Stdout(out) if !self.files.command_line() => {
                OutStream::Caller(files::formatter_standard_output(out, self.files))
            }
            OutputDevice::Stdout(_) => {
                OutStream::Report(ReportStream::formatter_output(None, posts, !tied))
            }
            OutputDevice::File(file) => {
                let stdio = file.stdio();
                OutStream::Report(ReportStream::formatter_output(
                    Some((Box::new(file), stdio)),
                    posts,
                    !tied,
                ))
            }
            // LOSAT Web's refusal of a name that it does not write, in blastdbcmd's words
            // (`OutputDevice::Refused`); the command line and the library open every name.
            OutputDevice::Refused(reason) => {
                return Err(anyhow::anyhow!(crate::seqmasks_io::run::unsupported(
                    &reason, PROGRAM
                )))
            }
        };
        if let OutStream::Report(stream) = &stream {
            if self.files.command_line() {
                stream.tie_to_process();
            }
        }
        self.stream = Some(stream);
        Ok(())
    }

    /// The opened stream as the formatter writes it (`ReportWrite`: NCBI's insertions, flushes and
    /// regions); an error of a write is NCBI's failed write, which `end_object` ends as NCBI does.
    fn writer(&mut self) -> &mut dyn ReportWrite {
        match self
            .stream
            .as_mut()
            .expect("-out opened at the object's start")
        {
            OutStream::Report(stream) => stream,
            OutStream::Caller(caller) => caller,
        }
    }

    /// The report stream of the command line or of a file (`None` for the caller's writer), with
    /// the state of `cerr` that `diag` saw (`ReportStream::note_cerr_failed`).
    fn report(&self, diag: &Diag) -> Option<ReportStream> {
        match &self.stream {
            Some(OutStream::Report(stream)) => {
                if diag.cerr_failed() {
                    stream.note_cerr_failed();
                }
                Some(stream.share())
            }
            _ => None,
        }
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml_format.cpp:745-764
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:750-765
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:877-892
    /// The insertion of `report`, a part of the structured document of the formats 5 and 13 to 16
    /// (`structured::Document`: its prolog, a query's report, its end), into the stream, with the
    /// posts `hits` of query `query`, by the search programs' one writer of a structured report
    /// (`query_warnings::write_posts_to`): the bytes as NCBI inserts them (the regions and flushes
    /// of the posts' cuts, `Site::XmlIteration` and `Site::Xml2Report`, whose failures NCBI's
    /// formatter catches), each post where the diagnostics go after the stream's own posts before
    /// it (`PostSink`). Any other failure of the stream is returned for `end_object`.
    pub(super) fn write_structured(
        &mut self,
        report: &[u8],
        hits: &HitPosts<'_>,
        query: usize,
        diag: &mut Diag,
    ) -> anyhow::Result<()> {
        self.write_structured_part(report, hits, query, &mut PartCarry::default(), true, diag)
    }

    /// `write_structured` of a part of a query's report written as soon as it is final in NCBI's
    /// order (`blast_xml::writer::HitSink::drain`), after the parts before it, which ended in
    /// `carry` (`query_warnings::write_posts_part`); what follows the report's end is the `last`
    /// part's.
    pub(super) fn write_structured_part(
        &mut self,
        report: &[u8],
        hits: &HitPosts<'_>,
        query: usize,
        carry: &mut PartCarry,
        last: bool,
        diag: &mut Diag,
    ) -> anyhow::Result<()> {
        let stream = self.report(diag);
        let mut sink = PostSink {
            posts: self.posts.clone(),
            diag: &mut *diag,
            report: stream.as_ref(),
        };
        let writer: &mut dyn ReportWrite = match self
            .stream
            .as_mut()
            .expect("-out opened at the object's start")
        {
            OutStream::Report(stream) => stream,
            OutStream::Caller(caller) => caller,
        };
        let written = write_posts_part(report, hits, query, writer, &mut sink, None, carry, last);
        self.drain_posts(diag);
        // The run's error as its writer raised it: the mark of a format's own error
        // (`api::local_blast::AloneExact`) is for a search's call of several formats only.
        written.map_err(|error| crate::api::local_blast::AloneExact::take(error).0)
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:118-119
    /// The constructor of the object's formatter (`CBlastFormat`) for a report that starts in
    /// `site` (`Site::of_format`): the stream set to throw on `badbit`, which throws at once on a
    /// stream that failed before (`BLAST failed to write output` at `end_object`, or, where the
    /// posts flush standard output first, `std::terminate`: `ReportStream::begin_formatter`; the
    /// destructor of a formatter whose constructor threw does not run, and its flush would write
    /// nothing).
    fn begin_object(&mut self, site: Site, diag: &Diag) -> anyhow::Result<()> {
        self.formatting = true;
        if let Some(stream) = self.report(diag) {
            stream.begin_formatter(site)?;
        } else if let Some(OutStream::Caller(caller)) = &self.stream {
            if caller.bad().unwrap_or(true) {
                return Err(files::caller_failure().into());
            }
        }
        Ok(())
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:318-324
    // NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.hpp:252-255
    /// The formatter's destructor after the object's `result` (the stream's former mask, none,
    /// restored, then `flush`, then its members': SAM's records, `sam_records`, whose failed
    /// write NCBI does not report: the run's `end` does) and, for a failure of the stream while
    /// the formatter lived, the application's `CATCH_ALL` (`ReportStream::finish`: "BLAST failed
    /// to write output", exit status 6, after the posts of the region, or `std::terminate`);
    /// otherwise `result`.
    fn end_object(&mut self, result: anyhow::Result<()>, diag: &mut Diag) -> anyhow::Result<()> {
        if !std::mem::take(&mut self.formatting) {
            return result;
        }
        let records = self.sam_records.take();
        let ended = match self.report(diag) {
            Some(mut stream) => {
                let ended = stream.finish(result);
                if let Some(mut records) = records {
                    let _ = records.finish(&mut stream);
                }
                ended
            }
            None => {
                if let Some(OutStream::Caller(caller)) = &mut self.stream {
                    // The destructor's flush with the mask restored: a failure sets `badbit`
                    // alone, which the next formatter's constructor throws on.
                    let _ = ReportWrite::ncbi_flush(caller);
                    if let Some(mut records) = records {
                        let _ = records.finish(caller);
                    }
                }
                result.map_err(|error| {
                    if files::is_caller_failure(&error) {
                        NativeError::write_failure().into()
                    } else {
                        error
                    }
                })
            }
        };
        self.drain_posts(diag);
        ended
    }

    /// The run's end after its objects, `result` being its result (`ReportStream::end`): a run that
    /// ended well, but whose writes of the stream failed where NCBI does not report it (SAM's
    /// records, a flush after the formatter's end), ends with "BLAST failed to write output",
    /// exit status 6, where NCBI's exit status is 0 (Owner decision RGCUT-1, 2026-12-04,
    /// Q-RGCUT=A: a run that failed always ends non-zero); a failed run ends with its error.
    fn end(&mut self, result: anyhow::Result<()>) -> anyhow::Result<()> {
        match &mut self.stream {
            Some(OutStream::Report(stream)) => stream.end(result),
            Some(OutStream::Caller(caller)) => {
                let ended_well = result
                    .as_ref()
                    .map_or_else(crate::cli::is_silent_end, |()| true);
                if ended_well && !matches!(caller.bad(), Ok(false)) {
                    return Err(NativeError::write_failure().into());
                }
                result
            }
            None => result,
        }
    }

    /// Writes the stream's own posts (`Posts`) where the diagnostics go, in the order of NCBI's
    /// (each was made where NCBI makes it, after the stream's writes before it).
    fn drain_posts(&mut self, diag: &mut Diag) {
        let posts = self.posts.take();
        if !posts.is_empty() {
            diag.write_text(&posts);
        }
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:689-698
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1051-1063
    // NCBI reference (598d8ae6): c++/src/serial/objostr.cpp:310-323
    // NCBI reference (598d8ae6): c++/src/serial/objostr.cpp:559-564
    /// The insertion of one serial object (a query's Seq-annot, `write_annot`, or the
    /// Blast4-archive of the format 11, `archive_out::write_archive`) into the stream, as the
    /// search programs insert theirs (`report::serial::seqalign::write_query_to`,
    /// `report::archive::writer::write_archive`): one object of NCBI's object stream
    /// (`Site::Serial`), its bytes (`write`, given the stream and the diagnostics: NCBI's pieces,
    /// each one insertion), then `~CObjectOStream`'s flush. Where a device write fails, NCBI's pieces of the
    /// object (`object`, a second encoding through `Traced`) decide NCBI's end: `Close`'s 802.4
    /// and the end of the run, or the 802.4 alone where only `Close`'s flush fails (the run goes
    /// on with the failed stream, whose next formatter throws); on standard output tied to
    /// `cerr`, `std::terminate`.
    pub(super) fn write_object(
        &mut self,
        diag: &mut Diag,
        write: impl FnOnce(&mut dyn ReportWrite, &mut dyn Write) -> anyhow::Result<()>,
        mut object: impl ObjectPieces,
    ) -> anyhow::Result<()> {
        let report = self.report(diag);
        let writer = self.writer();
        writer.site(Site::Serial)?;
        let mut diagnostics = DiagWriter {
            diag: &mut *diag,
            report: report.as_ref(),
        };
        let written = write(&mut *writer, &mut diagnostics).and_then(|()| Ok(writer.ncbi_flush()?));
        let ended = match written {
            Err(error) if is_undecided(&error) => {
                writer.resolve_object(&mut object).map_err(Into::into)
            }
            written => written,
        }
        .and_then(|()| Ok(writer.site(Site::Report)?));
        self.drain_posts(diag);
        ended
    }

    /// The insertion of the Seq-annot of `desc` and `aligns` in `format` into the stream (it
    /// takes the format, then the Seq-annot; `write_object`).
    fn write_annot(
        &mut self,
        format: SerialFormat,
        desc: AnnotDesc<'_>,
        aligns: &[V<'_>],
        buf: &mut Vec<u8>,
        diag: &mut Diag,
    ) -> anyhow::Result<()> {
        self.write_object(
            diag,
            |out, diagnostics| write_streamed(format, desc, aligns, buf, out, diagnostics),
            |sink: &mut dyn PassSink| {
                document_pass(format, &ArchiveDocument { desc, aligns }, sink)
            },
        )
    }
}

/// The diagnostics as a stream, for the posts of the bytes that NCBI's object stream replaces
/// while it writes a Seq-annot (`write_streamed`): after each, the state of `cerr` for the
/// report stream `report` (`ReportStream::note_cerr_failed`).
struct DiagWriter<'d, 'a> {
    diag: &'d mut Diag<'a>,
    report: Option<&'d ReportStream>,
}

impl Write for DiagWriter<'_, '_> {
    fn write(&mut self, buf: &[u8]) -> std::io::Result<usize> {
        self.diag.write_text(buf);
        if let (Some(report), true) = (self.report, self.diag.cerr_failed()) {
            report.note_cerr_failed();
        }
        Ok(buf.len())
    }

    fn flush(&mut self) -> std::io::Result<()> {
        Ok(())
    }
}

/// The diagnostics as a stream for the posts of a structured report (`Output::write_structured`):
/// before each text, the stream's own posts made before it (`Posts`, as `post_line`); a text
/// written as a `cerr` text (`ostream::writing_cerr`: BLAST XML's per-query lines of the
/// database's alias files) through `Diag::cerr`, as `cerr_line`; after it, the state of `cerr` for
/// the report stream `report` (`ReportStream::note_cerr_failed`).
struct PostSink<'d, 'a> {
    posts: Posts,
    diag: &'d mut Diag<'a>,
    report: Option<&'d ReportStream>,
}

impl Write for PostSink<'_, '_> {
    fn write(&mut self, buf: &[u8]) -> std::io::Result<usize> {
        let before = self.posts.take();
        if !before.is_empty() {
            self.diag.write_text(&before);
        }
        if crate::report::ostream::writing_cerr() {
            self.diag.cerr(buf);
        } else {
            self.diag.write_text(buf);
        }
        if let (Some(report), true) = (self.report, self.diag.cerr_failed()) {
            report.note_cerr_failed();
        }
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
    warnings: OpenTexts,
    /// The database restricted to the options' taxid list: NCBI's BLAST database data loader of
    /// the tabular formats' subjects (`tabular::ObjectInputs::database`).
    db: SeqDb,
}

impl<'r, 'o> Run<'r, 'o> {
    // NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:452-491
    /// The archive's objects (`objects`); where the formats 5 and 13 to 16 opened their document on
    /// the first search object (`structured::Document`), its formatter lives until the archive's
    /// end: the document's end (`PrintEpilog`) after the last object, then the formatter's
    /// destructor (`Output::end_object`). An object that cannot be read (or trailing bytes that
    /// are no object) ends the run with the document unclosed (decision D15 of line RG-F3).
    fn run_all(&mut self, archive: &mut dyn Read, diag: &mut Diag) -> anyhow::Result<()> {
        let read = self.objects(archive, diag);
        let Some(mut document) = self.structured.take() else {
            return read;
        };
        let ended = read.and_then(|()| document.finish(&mut self.output, diag));
        self.output.end_object(ended, diag)
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/api/remote_blast.cpp:796-818
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/remote_blast.cpp:1657-1665
    /// The `CRemoteBlast` made of a stream and the loop of `LoadFromArchive`: the encoding guessed
    /// (`CFormatGuess`, accepting ASN.1 text, ASN.1 binary and ASN.1-style XML), then each object
    /// read, its messages posted and, unless it is the error archive, formatted (and the classes
    /// built by the formatting noted for the next object: `each_object`).
    fn objects(&mut self, archive: &mut dyn Read, diag: &mut Diag) -> anyhow::Result<()> {
        let outfmt = parse_formatting_string(&self.options.outfmt).map_or(-1, |c| c.number);
        each_object(archive, formats_of(outfmt), &mut |read, posts| {
            for post in &posts {
                post_line(&mut self.output, diag, &post.line(None));
            }
            let archive = read.map_err(read_error)?;
            let built = self.object(archive, diag)?;
            Ok((built, self.unsure_classes()))
        })
    }

    /// The classes that the process may have built, or not, while it formatted the object: the
    /// definition lines' where only the loads of a prefetch that a lookup's throw ended may have
    /// read a database sequence (`LoaderRun::subjects_read_unsure`).
    fn unsure_classes(&self) -> ClassSet {
        if self.loaders.subjects_read_unsure() {
            ClassSet::DEFLINES
        } else {
            ClassSet::EMPTY
        }
    }

    /// One object as `LoadFromArchive` reads it (its messages, then the request: `CImportStrategy`
    /// and, for the first search object, `GetSearchOptions`) and `PrintFormattedOutput` formats
    /// it. When a structured document (5, 13-16) is already open, every later object — including
    /// Error objects — is formatted inside that document. Gives the classes that the process
    /// has built once the object is formatted (`Formatted::classes`).
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/remote_blast.cpp:1727-1739
    // NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:453-490
    fn object(&mut self, archive: Archive, diag: &mut Diag) -> anyhow::Result<ClassSet> {
        self.post_messages(&archive.messages, diag)?;
        if self.structured.is_some() {
            return self.structured_next(archive.search, diag);
        }
        let search = match archive.search.map_err(stop_error)? {
            Some(search) => search,
            None => return Ok(ClassSet::EMPTY),
        };
        let has_alignments = search.results.has_alignments();
        if let Subject::Database(name) = &search.request.subject {
            self.database = Some((name.clone(), search.request.db_is_protein()));
        }
        self.read_psi_step(&search.request);
        if self.search_options.is_none() {
            let options = archive_request(&search.request).map_err(|e| exception_error(&e))?;
            self.hitlist = options.hitlist_size();
            self.formatter_options = Some(FormatterOptions::of(&options));
            self.algorithm_options = Some(RemoteOptions::built(&options));
            self.search_options = Some(options);
        }
        let queries = QueryKind::of(&search.request.queries);
        let is_psiblast = self
            .search_options
            .as_ref()
            .is_some_and(|options| options.program == EProgram::PsiBlast);
        let results_pssm = archive_out::results_pssm(&search, is_psiblast).is_some();
        let printed = self.print(search, diag);
        let built = Formatted {
            queries,
            outfmt: parse_formatting_string(&self.options.outfmt).map_or(-1, |c| c.number),
            has_alignments,
            shown: self.shown,
            report_read: self.loaders.subjects_read(),
            results_pssm,
        }
        .classes();
        if self.structured.is_some() {
            // The document's formatter lives until the archive's end (`run_all`).
            return printed.map(|()| built);
        }
        self.output.end_object(printed, diag).map(|()| built)
    }

    // NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:476-489
    /// An object after the first search object of the formats 5 and 13 to 16, which NCBI's loop
    /// formats in the open document (`structured::Document`): an Error object as the previous
    /// request's queries without results (decision D3 of line RG-F3), a search object with the
    /// first object's options and database or subjects.
    fn structured_next(
        &mut self,
        search: Result<Option<Search>, Stop>,
        diag: &mut Diag,
    ) -> anyhow::Result<ClassSet> {
        let mut document = self.structured.take().expect("an open structured document");
        let outcome = self.structured_object(&mut document, search, diag);
        self.structured = Some(document);
        outcome
    }

    // NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:479-487
    /// `structured_next` of `document`, which the caller keeps whatever the outcome. The object's
    /// loads come after the earlier objects' (`LoaderRun::next_object`, as `print` begins an
    /// object): NCBI's loop gives the object a scope of its own (`-outfmt 5`) or adds it to the
    /// open one, with the first object's database, whose loader keeps the ids of the earlier
    /// objects' loads (line RG-F3 item WKF, review R-WKF-1 H2, archive MG0 at `-outfmt 5`).
    fn structured_object(
        &mut self,
        document: &mut super::structured::Document,
        search: Result<Option<Search>, Stop>,
        diag: &mut Diag,
    ) -> anyhow::Result<ClassSet> {
        self.loaders.next_object();
        let Some(search) = search.map_err(stop_error)? else {
            return document
                .error_object(&mut self.output, diag)
                .map(|()| ClassSet::EMPTY);
        };
        self.read_psi_step(&search.request);
        let search_options = self
            .search_options
            .as_ref()
            .expect("the options of the first search object");
        let database = match document.database_key() {
            Some((name, protein)) => {
                let (opened, _warnings) = opened_database_checked(
                    &mut self.opened,
                    name,
                    protein,
                    search_options,
                    self.settings,
                );
                Some(&opened?.db)
            }
            None => None,
        };
        let has_alignments = search.results.has_alignments();
        let request = &search.request;
        let sets = search
            .results
            .alignment_sets(&request.queries)
            .map_err(stop_error)?;
        let query_ids = request.queries.query_ids().map_err(stop_error)?;
        let masks = search
            .results
            .masks(request.queries.num_queries(), query_ids, || {
                request.query_is_translated()
            })
            .map_err(stop_error)?;
        let alignments = search.results.alignments();
        let hit_ids = match database {
            Some(_) => HitIds::default(),
            None => own_hits(
                request,
                &sets,
                &alignments,
                search_options,
                (self.formatter_options.as_ref(), &self.loaders),
            )?,
        };
        let iteration = Self::iteration(self.psi_step, search_options.program);
        let args = super::structured::ObjectArgs {
            queries: &request.queries,
            subject: &request.subject,
            service: &request.service,
            results: &search.results,
            sets: &sets,
            alignments: &alignments,
            masks: &masks,
            settings: self.settings,
            options: search_options,
            database,
            taxdb: &self.taxdb,
            loaders: &self.loaders,
            iteration,
            subject_index: &self.subject_index,
            seq_ids: search.seq_ids,
            hit_ids: &hit_ids,
        };
        document.object(&args, &mut self.output, diag)?;
        Ok(Formatted {
            queries: QueryKind::of(&request.queries),
            outfmt: parse_formatting_string(&self.options.outfmt).map_or(-1, |c| c.number),
            has_alignments,
            shown: self.shown,
            report_read: self.loaders.subjects_read(),
            results_pssm: false,
        }
        .classes())
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/api/remote_blast.cpp:1733-1737
    /// `GetPsiNumberOfIterations` after an object of the `psi` service (`psi_step`).
    fn read_psi_step(&mut self, request: &Request) {
        if request.service == b"psi" {
            self.psi_step = match request
                .param(ParamSet::Format, b"Web_StepNumber")
                .map(|param| param.value().choice())
            {
                None => Ok(0),
                Some(("integer", value)) => Ok(value.int() as u32),
                Some(_) => Err(()),
            };
        }
    }

    // NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:452-467
    /// The round that `PrintOneResultSet` takes where the run's task is psiblast
    /// (`GetPsiNumberOfIterations`), `numeric_limits<unsigned int>::max()` otherwise: no
    /// `# Iteration:` line.
    fn iteration(psi_step: Result<u32, ()>, program: EProgram) -> Result<Option<u32>, ()> {
        if program == EProgram::PsiBlast {
            psi_step.map(|step| (step != u32::MAX).then_some(step))
        } else {
            Ok(None)
        }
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
    fn print(&mut self, search: Search, diag: &mut Diag) -> anyhow::Result<()> {
        self.loaders.next_object();
        self.output.open(&self.options.out, diag.is_cerr())?;
        // A negative hit list size (an archive that NCBI's searches do not write, probes
        // P9.005, P9.009): `ExtractAlgorithmOptions` keeps it where no option sets the size, and
        // posts its warning (`hitlist_size < 5`) as for 0, which the handler reads in its place.
        let formatting = extract_formatting(self.options, self.hitlist)?;
        self.shown = formatting.counts.shown();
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
                warnings.write(&mut self.output, diag);
                Some(outcome?)
            }
            None => None,
        };
        // NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:402-422
        self.output
            .begin_object(Site::of_format(formatting.choice.number), diag)?;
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
            // The queries that are locations are looked up (`archive_out::located_endpoint`).
            if database.is_none() && request.queries.seq_locs().next().is_some() {
                let sets = search
                    .results
                    .alignment_sets(&request.queries)
                    .map_err(stop_error)?;
                let alignments = search.results.alignments();
                let of_run = (self.formatter_options.as_ref(), &self.loaders);
                own_hits(request, &sets, &alignments, search_options, of_run)?;
            }
            let name = self.database.as_ref().map(|(name, _)| name.as_slice());
            return archive_out::write_archive(
                &search,
                search_options,
                algo,
                name,
                database.map(|database| (database.name.as_slice(), &database.db)),
                &self.taxdb,
                &self.loaders,
                self.options.parse_deflines,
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
        let query_ids = request.queries.query_ids().map_err(stop_error)?;
        let masks = search
            .results
            .masks(request.queries.num_queries(), query_ids, || {
                request.query_is_translated()
            })
            .map_err(stop_error)?;
        // `BlastFormatter_PreFetchSequenceData`: a value of `PRE_FETCH_SEQS_LIMIT` that is no
        // integer stops NCBI here (the search programs' one reader of the variable, decision
        // F3-6 (4)); NCBI's formats 8, 9 and 12 fetch nothing for any other value but `INT_MAX`
        // (`s_IsPrefetchFormat`, cited at `common::database::prefetch_reads_seq_aligns`), with
        // which NCBI loads each subject through its data loaders: refused (decision C3-1). Their
        // `PrintProlog` writes nothing; the tabular driver reads the variable after its prolog.
        let tabular = TabularSpec::of_formatter(&formatting.choice).is_some();
        // The pairwise report and the structured document read the variable themselves
        // (`pairwise::print_object`, `structured::Document::open` and `object`): a value that is
        // no integer ends them after their prolog.
        let pairwise = (output_format::PAIRWISE..=output_format::FLAT_QUERY_ANCHORED_NO_IDENTITIES)
            .contains(&formatting.choice.number);
        // The SAM report reads the variable after its prolog (`sam_archive::print_object`), the
        // organism report (no prolog) before its first byte (`organism::print_object`); both, as
        // the tabular driver, prefetch for `INT_MAX` as for no value, which NCBI does with the
        // same bytes (rows of18_prefetch_max*).
        let sam = formatting.choice.number == output_format::SAM;
        let organism = formatting.choice.number == output_format::TAX_FORMAT;
        let reported = tabular || pairwise || sam || organism;
        let structured = super::structured::is_structured(formatting.choice.number);
        if !structured && !reported && prefetch_seqs_limit()? == Some(i32::MAX) {
            return Err(Refusal::Prefetch(formatting.choice.number).into());
        }
        let alignments = search.results.alignments();
        let hit_ids = match database {
            Some(_) => HitIds::default(),
            None if structured || reported => own_hits(
                request,
                &sets,
                &alignments,
                search_options,
                (self.formatter_options.as_ref(), &self.loaders),
            )?,
            None => super::own_record::hit_ids(request, &alignments, self.loaders.first_object()),
        };
        let iteration = Self::iteration(self.psi_step, search_options.program);
        if structured {
            // The document keeps the queries of object 1 for the objects after it.
            let Request {
                queries,
                subject,
                service,
                ..
            } = search.request;
            let out_path = Path::new(&self.options.out);
            let open_args = super::structured::OpenArgs {
                options: search_options,
                formatter: self
                    .formatter_options
                    .as_ref()
                    .expect("the options of the first search object"),
                choice: &formatting.choice,
                queries: &queries,
                hitlist: self.hitlist as u32,
                believe: self.options.parse_deflines,
                out_path,
                database: database.map(|d| (d.name.as_slice(), d.protein, &d.db)),
                subjects: database.is_none().then_some(&subject),
                side_file_sink: self.output.files.side_file_sink(out_path),
            };
            let mut doc = super::structured::Document::open(open_args, &mut self.output, diag)?;
            let obj_args = super::structured::ObjectArgs {
                queries: &queries,
                subject: &subject,
                service: &service,
                results: &search.results,
                sets: &sets,
                alignments: &alignments,
                masks: &masks,
                settings: self.settings,
                options: search_options,
                database: database.map(|d| &d.db),
                taxdb: &self.taxdb,
                loaders: &self.loaders,
                iteration,
                subject_index: &self.subject_index,
                seq_ids: search.seq_ids,
                hit_ids: &hit_ids,
            };
            let outcome = doc.object(&obj_args, &mut self.output, diag);
            self.structured = Some(doc);
            return outcome;
        }
        if reported {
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
                loaders: &self.loaders,
                iteration,
                subject_index: &self.subject_index,
                seq_ids: search.seq_ids,
                seq_loc_list: matches!(request.queries, Queries::SeqLocList(_)),
                hit_ids: &hit_ids,
            };
            // NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:877-885
            // The `@PG` line's command line, the run's (`OpenFiles::cmdline_args`): the process's
            // arguments on the command line, `losat blast_formatter ` and the words in LOSAT Web,
            // none in a library call.
            let command_line = if sam {
                self.output.files.cmdline_args()
            } else {
                None
            };
            let mut sink = TabularSink {
                output: &mut self.output,
                diag,
                database: inputs.database.map(|(_, db)| db),
            };
            if organism {
                return super::organism::print_object(
                    &inputs,
                    formatting.html,
                    request,
                    &sets,
                    &alignments,
                    &mut sink,
                );
            }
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
            if sam {
                return super::sam_archive::print_object(
                    &inputs,
                    request,
                    &sets,
                    &alignments,
                    command_line,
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
            let pruned = prune_seqalign(set, number, &hit_ids).map_err(stop_error)?;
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

/// The `-out` stream and the diagnostics of a tabular or pairwise report (`tabular::ReportSink`):
/// the bytes inserted into the stream (`Output::writer`), its regions (`Site`) and flushes; an
/// error of any of them is NCBI's failed write, which the object's end decides
/// (`Output::end_object`, in `Site::of_format` or the writer's declared region).
struct TabularSink<'x, 'o, 'd> {
    output: &'x mut Output<'o>,
    diag: &'x mut Diag<'d>,
    /// The report's database: the owner of the lines that its first look-up of a Seq-id writes.
    database: Option<&'x SeqDb>,
}

impl super::tabular::ReportSink for TabularSink<'_, '_, '_> {
    fn sam_records(&mut self, document: crate::report::sam::SamDocument) {
        self.output.sam_records = Some(document);
    }

    fn write(&mut self, bytes: &[u8]) -> anyhow::Result<()> {
        Ok(self.output.writer().write_all(bytes)?)
    }

    fn flush(&mut self) -> anyhow::Result<()> {
        Ok(self.output.writer().ncbi_flush()?)
    }

    fn site(&mut self, site: Site) -> anyhow::Result<()> {
        Ok(self.output.writer().site(site)?)
    }

    fn post(&mut self, lines: &[u8]) {
        post_line(self.output, self.diag, lines);
    }

    fn lookup(&mut self, pending: &mut Vec<u8>) -> anyhow::Result<()> {
        let Some(database) = self.database else {
            return Ok(());
        };
        let lines = database.take_cerr();
        if lines.is_empty() {
            return Ok(());
        }
        self.write(pending)?;
        pending.clear();
        for line in &lines {
            cerr_line(self.output, self.diag, line);
        }
        Ok(())
    }

    fn badbit(&mut self) -> anyhow::Result<()> {
        Ok(self.output.writer().badbit()?)
    }
}

/// Posts `text` (whole diagnostic lines, none when empty) after the stream's own posts before it
/// (`Output::drain_posts`); on the command line `Diag` makes the stream's writes before the text
/// (`cerr`'s tie to standard output, `report::ostream::tie_standard_output`).
pub(super) fn post_line(output: &mut Output<'_>, diag: &mut Diag, text: &[u8]) {
    if text.is_empty() {
        return;
    }
    // NCBI reference (598d8ae6): c++/src/corelib/ncbidiag.cpp:6476-6492,7570-7610
    output.drain_posts(diag);
    diag.write_text(text);
    if diag.cerr_failed() {
        if let Some(OutStream::Report(stream)) = &output.stream {
            stream.note_cerr_failed();
        }
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbimpl.cpp:229-262
/// `post_line` of a text that NCBI inserts into `cerr` itself (`Diag::cerr`): on the standard
/// error, also with `-logfile`, after the output so far (`cerr` is tied to `cout`). A database
/// whose constructor did not build its OID list builds it at the report's first read of a
/// subject (`x_GetOidList`), only where NCBI's report reads one: the lines of a build that LOSAT
/// made for itself wait for that read, also in a later object (review R-O4-1f M1 of line RG-F3).
pub(super) fn cerr_line(output: &mut Output<'_>, diag: &mut Diag, text: &[u8]) {
    output.drain_posts(diag);
    diag.cerr(text);
}

/// The Seq-annot of one query of an archive: the program's type and database in its `desc`, and
/// the query's Seq-aligns as read, cut by `prune_seqalign`.
struct ArchiveDocument<'d> {
    desc: AnnotDesc<'d>,
    aligns: &'d [V<'d>],
}

impl SeqAnnotDocument for ArchiveDocument<'_> {
    fn desc(&self) -> AnnotDesc<'_> {
        self.desc
    }

    // NCBI reference (598d8ae6): c++/src/util/strbuffer.cpp:880-898
    /// Each Seq-align as the archive holds it (`asn_types::write::write_value`, by one
    /// `ValueWriter` for them all): NCBI's formatter writes the objects it read, through its
    /// buffer, so `hand_on` (`Spill::after_step`) is called before a step of the writer once the
    /// encoder holds `FLUSH_BYTES`, inside a Seq-align (a long list of segments, a nest of any
    /// depth) as between two; where the encoder has an error there, the writer stops (no more
    /// Seq-aligns: NCBI's stream throws at a NaN or an infinity of the JSON stream).
    fn write_aligns<E: Encoder, H: FnMut(&mut E)>(&self, enc: &mut E, hand_on: &mut H) {
        let mut writer = ValueWriter::new();
        for align in self.aligns {
            enc.element();
            if !writer.write(enc, align.ty, align.value, FLUSH_BYTES, &mut *hand_on) {
                break;
            }
        }
    }
}

/// The bytes that a document's encoder (`Traced`) has made final, handed on after an element of a
/// long list or before a step of a Seq-align's writer once it holds `FLUSH_BYTES` of them
/// (`Encoder::flush_to`: each write of NCBI's object stream's buffer by itself), so that a document
/// of any size, and a Seq-align nested to any depth, is written with little memory, as NCBI's
/// object stream writes through its buffer.
pub(super) struct Spill<'w> {
    out: &'w mut dyn Write,
    /// The first error of `out`, after which nothing more is handed on.
    error: Option<std::io::Error>,
}

impl<'w> Spill<'w> {
    pub(super) fn new(out: &'w mut dyn Write) -> Self {
        Spill { out, error: None }
    }

    /// The first error of `out`.
    pub(super) fn into_error(self) -> Option<std::io::Error> {
        self.error
    }

    /// Before a step of a writer (`ValueWriter::write`) or after an element of a long list: the
    /// encoder's final bytes handed on, once it holds `FLUSH_BYTES` and has met no error; after
    /// a failed hand-on, dropped (`Encoder::drop_final`: NCBI's stream writes nothing more, and
    /// the rest of the document holds no more memory than before).
    pub(super) fn after_step<E: Encoder>(&mut self, enc: &mut E) {
        if enc.error().is_some() || enc.buffered() < FLUSH_BYTES {
            return;
        }
        if self.error.is_some() {
            enc.drop_final();
        } else if let Err(error) = enc.flush_to(&mut *self.out, false) {
            self.error = Some(error);
        }
    }
}

/// `write_document_to` of the Seq-annot of `desc` and `aligns` to `out` through `Traced`, element
/// by element (`Spill`): each write of NCBI's object stream's buffer (its pieces) is handed on by
/// itself, one insertion into the stream, and a string byte that NCBI's ASN.1 text or binary
/// stream writes as `#` is posted on `diagnostics` where NCBI posts it (no prefix: blast_formatter
/// sets none). Where NCBI's JSON stream throws at a NaN or an infinity (outfmt 12), the bytes
/// before the value reach the output behind those handed on (`write_spilled`), then the stream's
/// post (`JsonThrow::post`, 802.5, no prefix) and `Close` (`post_thrown`), and the loop's `catch`
/// of the `CSerialException` ends the run (`invalid_archive`, exit status 1), as the search
/// programs end theirs (`report::serial::seqalign::write_query_to`). On another error of the
/// encoder the bytes handed on stay written.
///
/// NCBI reference (598d8ae6): c++/src/serial/objostrjson.cpp:210-217
/// NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:506-529
fn write_streamed(
    format: SerialFormat,
    desc: AnnotDesc<'_>,
    aligns: &[V<'_>],
    buf: &mut Vec<u8>,
    out: &mut dyn ReportWrite,
    diagnostics: &mut dyn Write,
) -> anyhow::Result<()> {
    buf.clear();
    let post = |replaced: &ReplacedChar| {
        diagnostics.write_all(&replaced.post(None))?;
        diagnostics.flush()
    };
    let thrown = match format {
        SerialFormat::AsnText => write_spilled(
            Traced::new(AsnTextEncoder::new(buf), 0).posting(post),
            format,
            desc,
            aligns,
            out,
        ),
        SerialFormat::AsnBinary => write_spilled(
            Traced::new(AsnBinaryEncoder::new(buf), 0).posting(post),
            format,
            desc,
            aligns,
            out,
        ),
        SerialFormat::Json => write_spilled(
            Traced::new(JsonEncoder::new(buf), 0).posting(post),
            format,
            desc,
            aligns,
            out,
        ),
    }?;
    let Some(thrown) = thrown else {
        return Ok(());
    };
    post_thrown(&thrown, None, out, diagnostics)?;
    Err(invalid_archive())
}

/// The Seq-annot written through `enc` (`write_streamed`), then what `enc` holds. Where NCBI's
/// JSON stream threw at a NaN or an infinity (`json_throw`, from the document's start: `Spill`
/// handed on its first bytes), the bytes before the value as NCBI writes them (`hand_on_thrown`),
/// and the throw.
fn write_spilled<E, P>(
    mut enc: Traced<E, P>,
    format: SerialFormat,
    desc: AnnotDesc<'_>,
    aligns: &[V<'_>],
    out: &mut dyn ReportWrite,
) -> anyhow::Result<Option<Box<JsonThrow>>>
where
    E: Encoder,
    P: FnMut(&ReplacedChar) -> std::io::Result<()>,
{
    let mut spill = Spill::new(&mut *out);
    let document = ArchiveDocument { desc, aligns };
    write_seq_annot(&mut enc, &document, &mut |enc: &mut Traced<E, P>| {
        spill.after_step(enc)
    });
    if let Some(error) = spill.into_error() {
        return Err(error.into());
    }
    match enc.error() {
        None => {
            enc.flush_to(out, true)?;
            Ok(None)
        }
        Some(error @ SerialError::JsonDouble(_)) => {
            let Some(thrown) = json_throw(&document) else {
                return Err(unwritable(error, format));
            };
            hand_on_thrown(&mut enc, thrown.at, &document, out)?;
            Ok(Some(thrown))
        }
        Some(error) => Err(unwritable(error, format)),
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
/// not match the one before or names another record (`HitIds`); a `disc` Seq-align counts as one more and is kept without the
/// check. NCBI writes the Seq-annot of a query with alignments also when nothing is left.
pub(super) fn prune_seqalign<'a, A: Pruned<'a>>(
    set: &[A],
    number: u32,
    hit_ids: &HitIds,
) -> Result<Vec<A>, Stop> {
    let kept = prune_seqalign_len(set, number, hit_ids, |_, _| {})?;
    Ok(set[..kept].to_vec())
}

/// `own_record::prove` of an object without a database.
fn own_hits(
    request: &Request,
    sets: &[std::ops::Range<usize>],
    alignments: &[V<'_>],
    options: &BuiltOptions,
    (formatter, loaders): (Option<&FormatterOptions>, &super::tabular::LoaderRun),
) -> anyhow::Result<HitIds> {
    let ungapped = formatter.is_some_and(|options| !options.gapped);
    super::own_record::prove(
        request,
        sets,
        alignments,
        (ungapped, loaders.first_object()),
        &super::tabular::genetic_codes(options),
    )
}

/// `prune_seqalign` as the number of Seq-aligns it keeps (the first ones of `set`), each of which
/// it hands to `kept` with its subject id (`None` for a `disc` one) and whether that id starts a
/// new subject (it does not match the subject id of the Seq-align before; a `disc` one is not
/// compared and starts one).
pub(super) fn prune_seqalign_len<'a, A: Pruned<'a>>(
    set: &[A],
    number: u32,
    hit_ids: &HitIds,
    mut kept: impl FnMut(Option<&'a ParsedSeqId>, bool),
) -> Result<usize, Stop> {
    let mut previous: Option<&ParsedSeqId> = None;
    let mut count: u32 = 0;
    for (at, &align) in set.iter().enumerate() {
        if align.disc() {
            count = count.wrapping_add(1);
            kept(None, true);
        } else {
            let subject = align.subject_id()?;
            let new_subject = previous.is_none_or(|previous| !hit_ids.same(subject, previous));
            if new_subject {
                count = count.wrapping_add(1);
            }
            if count > number {
                return Ok(at);
            }
            previous = Some(subject);
            kept(Some(subject), new_subject);
        }
    }
    Ok(set.len())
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
        self.field(member::seq_align::SEGS).choice().0 == "disc"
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
            let query = queries.pssm().and_then(|pssm| {
                pssm.field(member::pssmwithparameters::PSSM)
                    .get(member::pssm::QUERY)
            });
            let Some(query) = query else {
                return Err(NativeError::std_exception("PSSM has no query").into());
            };
            match query.choice() {
                ("seq", bioseq) if bioseq.field(member::bioseq::ID).item(0).is_none() => {
                    return Err(Refusal::Undecided(QUERY_WITHOUT_ID).into())
                }
                ("seq", bioseq) => {
                    add_bioseq(Bioseq::of(bioseq), "query Bioseq")?;
                    1
                }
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
            for &bioseq in &bioseqs {
                add_bioseq(bioseq, "query Bioseq")?;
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

// NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:202-209, 235-240
// NCBI reference (598d8ae6): c++/src/objmgr/tse_info.cpp:891-904
/// The request's Bioseq `bioseq` added to NCBI's scope: two ids of one handle in it
/// (`gb|AB000001.1|` and `emb|AB000001.1|`, `lcl|a` and `lcl|A`) throw, and the run ends before
/// the object's first byte (NCBI BLAST+ 2.17.0 exit status 255, in every output format that adds
/// it: an XML or JSON document adds the `-subject` Bioseqs of its first object only).
fn add_bioseq(bioseq: Bioseq<'_>, role: &str) -> anyhow::Result<()> {
    check_bioseq_ids(bioseq, role).map_err(|error| match error {
        RenderError::Exception(exception) => NativeError::exception(&exception).into(),
        RenderError::Unsupported(_) | RenderError::Write(_) => Refusal::UnreadArchive(format!(
            "a {role} that holds two Seq-ids that NCBI BLAST+ takes as one, on which it stops"
        ))
        .into(),
    })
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
        add_bioseq(*bioseq, "-subject Bioseq")?;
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
/// the programs for which that function aborts set up nothing here), by its Seq-id: the letters
/// and the title are those of the first added Bioseq that holds it (`AddedHandles::first_holder`;
/// itself where no two share an id, [`handles_repeat`], and for a best id without a handle
/// here, a `giim` id, where NCBI's scope finds none and ends the run: `Cannot resolve gim|5:
/// unknown`). A Bioseq of 0 letters is skipped with the warning `<id> <title>: Subject sequence
/// contains no data` (`GetSeqIdString` of the id that `FindBestChoice` with `BestRank` picks, the
/// found one's first title; probes `of6_s_empty`, `of6_e_*` of agent E3, 2026-11-27). An XML or
/// JSON document has the one formatter of its first object, and sets up no subject of the objects
/// after it.
/// The first exception (rethrown at the setup with its message, `NCBI_RETHROW_SAME`: at line 793 a
/// `CBlastException`, at 797 any other) is the report of the chain (`ReportAll`) in a
/// `CBlastException` `eSeqSrcInit`, NCBI's engine error (exit status 3), in every output format,
/// before the object's first byte (probes `of6_slen_huge`, `of6_slen_short`, `of8_slen_big`,
/// `of6_s_*`, `of6_c_*`, `of6_e_nodata`); a read that LOSAT does not reproduce is refused (`Err`,
/// before any warning). A Bioseq that declares 4294967295 letters and reads (a delta whose segments
/// resolve) ends there at its length (`query_length`), the same way. The warnings of the Bioseqs
/// before NCBI's end, and that end.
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
    let bioseqs = subject.bioseqs();
    let ids_of = |at: usize| bioseqs[at].ids();
    let repeat =
        bioseqs.len() > 1 && handles_repeat(bioseqs.iter().flat_map(|bioseq| bioseq.ids()));
    let added = repeat.then(|| {
        let ids = (0..bioseqs.len()).flat_map(|at| ids_of(at).map(move |id| (at, id)));
        AddedHandles::new(ids, ids_of)
    });
    for (index, &bioseq) in bioseqs.iter().enumerate() {
        let first =
            (added.as_ref()).and_then(|added| added.first_holder(bioseq.best_id()?, ids_of));
        let found = bioseqs[first.unwrap_or(index)];
        let end: anyhow::Error = match check_setup_letters(bioseq, found, protein) {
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
                warnings.extend_from_slice(found.title().unwrap_or_default());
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

/// Whether two of the Seq-ids `ids` have one handle (or two of one hash): elsewhere each id has one
/// holder. The handles are made only of ids that share a cheaper key, as two ids of one handle do:
/// one of `CSeq_id::Match`, but for a PDB id, whose match key keeps the letter case of the molecule
/// that its handle leaves out, the molecule without case and the chain.
fn handles_repeat<'a>(ids: impl Iterator<Item = &'a ParsedSeqId>) -> bool {
    let mut keys = Vec::with_capacity(ids.size_hint().0);
    for id in ids {
        if let ParsedSeqId::Pdb(pdb) = id {
            let mut key = FxHasher::default();
            pdb.mol
                .iter()
                .for_each(|letter| key.write_u8(letter.to_ascii_uppercase()));
            let chain = [pdb.chain.unwrap_or_default() as u8];
            key.write(pdb.chain_id.as_deref().unwrap_or(&chain));
            keys.push((key.finish(), id));
        } else {
            match_keys_hashed::<FxHasher>(id, |key| keys.push((key, id)));
        }
    }
    keys.sort_unstable_by_key(|&(key, _)| key);
    let alike = keys.chunk_by(|a, b| a.0 == b.0).filter(|ids| ids.len() > 1);
    let mut handles = Vec::new();
    for ids in alike {
        handles.clear();
        handles.extend((ids.iter()).filter_map(|(_, id)| with_handle_key(id, hash_handle_bytes)));
        handles.sort_unstable();
        if handles.windows(2).any(|two| two[0] == two[1]) {
            return true;
        }
    }
    false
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
) -> (anyhow::Result<&'d OpenedDatabase>, OpenTexts) {
    if let Err(refused) = taxid_lists_checked(options) {
        return (Err(refused), OpenTexts::default());
    }
    opened_database(opened, name, protein, options, settings)
}

/// Whether the taxid list `list` of a request's options is given and not empty.
fn is_set(list: &Option<Vec<i32>>) -> bool {
    list.as_ref().is_some_and(|list| !list.is_empty())
}

/// `CSearchDatabase::SetNegativeGiList`'s refusal of options that give a taxid list and a
/// negative one, before any database is opened (`two_id_lists_error`).
fn taxid_lists_checked(options: &BuiltOptions) -> anyhow::Result<()> {
    if is_set(&options.taxid_list) && is_set(&options.negative_taxid_list) {
        return Err(two_id_lists_error());
    }
    Ok(())
}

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
) -> (anyhow::Result<&'d OpenedDatabase>, OpenTexts) {
    let reused = opened
        .as_ref()
        .is_some_and(|database| database.name == name && database.protein == protein);
    if !reused {
        let mut warnings = OpenTexts::default();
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

/// What the opening of the database writes on the diagnostics before its outcome: the posts of
/// its taxid list, then the lines that the builds of the OID lists of its `CSeqDB` and of the
/// reopening of each name insert into `cerr` (`SeqDb::take_cerr`, `SeqDb::take_name_cerr`).
#[derive(Clone, Default)]
struct OpenTexts {
    posts: Vec<u8>,
    cerr: Vec<Vec<u8>>,
}

impl OpenTexts {
    /// Writes the texts in their order (`post_line`, `cerr_line`).
    fn write(&self, output: &mut Output<'_>, diag: &mut Diag) {
        post_line(output, diag, &self.posts);
        for line in &self.cerr {
            cerr_line(output, diag, line);
        }
    }
}

/// `opened_database` of a database not opened before: its title (`pairwise_database`) and the
/// restricted database, the texts of its opening appended to `warnings`, before an error too.
fn open_database(
    name: &[u8],
    protein: bool,
    options: &BuiltOptions,
    settings: &ApplicationSettings,
    warnings: &mut OpenTexts,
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
            warnings.posts.extend(list_warning_line(warning, None));
        }
        restricted.map_err(|error| remote_database(&error, text))?;
    }
    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbimpl.cpp:109-124
    // The constructor's build of the OID list where it scans the totals (else the report's
    // report's first read of a subject builds it: the prefetch, or the first load where it does
    // not run, `ReportSink::lookup` and `structured::Document::object`), then the reopening of each name
    // (`GetBlastDbInfo`): their `cerr` lines (probe O4 of line RG-F3).
    warnings.cerr.extend(db.take_cerr());
    db.check_alias_values()
        .map_err(|error| remote_database(&error, text))?;
    // `GetSearchOptions` keeps the filtering algorithm of the options only when it is not -1
    // (remote_blast.cpp:2056-2059).
    let filtering = options.db_filtering_algorithm_id.filter(|&id| id != -1);
    let read = db.read_name_records(name, filtering.is_some());
    warnings.cerr.extend(db.take_name_cerr());
    read.map_err(|error| database_error(error, PROGRAM))?;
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
    if is_serial_exception(exception) {
        invalid_archive()
    } else {
        NativeError::exception(exception).into()
    }
}

/// Whether `exception` is of a serial exception class (`CSerialException` and the classes of
/// `wording::SERIAL_EXCEPTION_CLASSES`): the run reports it as an invalid archive.
pub(super) fn is_serial_exception(exception: &NcbiException) -> bool {
    let kind = exception.kind();
    let class = kind.split("::").next().unwrap_or(kind);
    class == "CSerialException" || crate::wording::SERIAL_EXCEPTION_CLASSES.contains(&class)
}

#[cfg(test)]
#[path = "archive_tests.rs"]
mod archive_tests;
