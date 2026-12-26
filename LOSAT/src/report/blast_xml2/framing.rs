//! The framings of an XML2 / JSON document: where a query's report goes and what comes before and
//! after the reports (DESIGN_OF5 1.1, 1.2).
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2332-2356
//! There is one document per query and every document is complete (the report header, the
//! parameters, one `Search`). Outfmt 16 writes them one after the other after the XML2 root's
//! start tag, outfmt 15 as the elements of one JSON array, outfmts 14 and 13 each to a file of
//! its own (`<base>_<n>.xml`, `<base>_<n>.json`) with a master file at `-out` (OF5c).
//!
//! `-subject` searches keep the last query's result back until the next query's arrives
//! (`m_IsBl2Seq`, the accumulated results of blast_format.cpp:2363-2404) and write it in the
//! epilog. NCBI's epilog is not reached after a failed query batch, so that held report is
//! never written: the document of a failed run lacks the last formatted query's report. The
//! programs do not make that report (`Xml2Document::unwritten`) and refuse none of its texts
//! (`blast_xml::written_queries`).
//!
//! NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2362-2385, :2383-2389
//! NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2206-2219
//!
//! A result whose query's Seq-id matches that of the held report's first result joins the held
//! report (`XmlQuery::joins_held`): NCBI accumulates it, and writes the results of one Seq-id as
//! one report whose `bl2seq` list has a `Search` for each (`Xml2Writer`'s join, `HeldSearches`).
//!
//! A report that LOSAT refuses (a title that NCBI's definition line generator reads past the end of,
//! `blast_xml::names::Refusal`) is not made, and is refused where NCBI makes it
//! (`Xml2Document::hold_refused`): a `-db` report at its arrival, after the reports before it; a
//! held `-subject` report where the document would write it (the arrival of another query's result,
//! in the same report call or a later one of the run, or the epilog), since NCBI makes that report,
//! and crashes on it, only when it writes it, after the reports before it (each flushed when it is
//! written); a run that an error stops first never makes it (it is dropped with the report). The
//! side file of a refused report of outfmt 13 or 14 is left empty, as NCBI opens it before it makes
//! the report.

use std::io::{self, Write};
use std::path::Path;

use anyhow::Result;

use super::files::{run_side_files, SideFileSink};
use crate::ncbi_exception::NcbiException;
use crate::report::blast_xml::writer::{DocumentPost, DocumentPosts};
use crate::report::serial::xml::XML2_ROOT_ATTRIBUTES;

/// What a report's writer hands the framing with the report's bytes (`Xml2Document::report`):
/// what NCBI posts while it writes the report (`DocumentPost`, at offsets of the report), and the
/// exception of a 14 or 13 side file, which ends the run when the report is written
/// (blastxml2_format.cpp:768-778 and 859-869 have no `catch`; outfmt 16's and 15's reports catch
/// their exceptions and post them, `report::blast_xml2::writer`). Dropping it loses them, so it is
/// `must_use`.
#[derive(Clone, Debug, Default)]
#[must_use = "a report's posts and the side file's exception go to the framing (Xml2Document::report)"]
pub struct MadeReport {
    pub posts: Vec<DocumentPost>,
    pub ends_run: Option<Box<NcbiException>>,
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:356-410
/// What NCBI posts at a `Hit` of a held database report besides the load of its subject, as the
/// report's writer made it (`Xml2Document::hold_hits`): the messages of the `Hit`'s own lookups
/// (`CSeqDB::GetTaxInfo` of each `HitDescr`, `TaxdbPrinter`), and whether it asks the taxonomy
/// database (the first `Hit` that asks writes the texts of opening it where the run's lookups have
/// not, `HeldArrival::opening`). NCBI makes those lookups when it makes the report, at the next
/// report's arrival or at the epilog (`Xml2Document::arrive`).
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct HeldHitText {
    pub asks: bool,
    pub text: Vec<u8>,
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2380-2399
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2205-2216
/// The texts of the loads of a held database report's `Hit`s where NCBI makes the report (at the
/// arrival of report `at` of a call, after its batch's prefetch, or at the epilog), in the
/// program's model of the run's loads (`report::db_subject::HeldMade`): the text of each `Hit`'s
/// load (`reads`, each named by the `Hit`'s place among the report's, as
/// `query_warnings::SubjectRead` gives it), the texts of opening the taxonomy database where a
/// `Hit`'s own lookup opens it (`opening`, written at the first `Hit` that asks), and the place of
/// the `Hit` whose load threw and failed the report (`thrown`: no `Hit` after it is made).
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct HeldArrival {
    pub at: usize,
    pub reads: crate::report::query_warnings::QueryReads,
    pub opening: Vec<u8>,
    pub thrown: Option<usize>,
}

/// Which of NCBI's four document forms a run writes.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Xml2Kind {
    /// Outfmt 16 (`eXml2_S`): all reports on the output stream.
    Single16,
    /// Outfmt 15 (`eJson_S`): all reports in one JSON array on the output stream.
    Single15,
    /// Outfmt 14 (`eXml2`): one `<base>_<n>.xml` file per report and a master file.
    Files14,
    /// Outfmt 13 (`eJson`): one `<base>_<n>.json` file per report and a master file.
    Files13,
}

impl Xml2Kind {
    /// The document form of a `-outfmt` format (`None` for the formats that are not XML2 or JSON
    /// documents of `CBlastOutput2`).
    pub fn of(format: crate::blastinput::app::ReportFormat) -> Option<Self> {
        use crate::blastinput::app::ReportFormat;
        match format {
            ReportFormat::Xml2S => Some(Self::Single16),
            ReportFormat::JsonS => Some(Self::Single15),
            ReportFormat::Xml2 => Some(Self::Files14),
            ReportFormat::Json => Some(Self::Files13),
            _ => None,
        }
    }

    /// The `-outfmt` format of the document form (the inverse of `of`).
    pub fn report_format(self) -> crate::blastinput::app::ReportFormat {
        use crate::blastinput::app::ReportFormat;
        match self {
            Self::Single16 => ReportFormat::Xml2S,
            Self::Single15 => ReportFormat::JsonS,
            Self::Files14 => ReportFormat::Xml2,
            Self::Files13 => ReportFormat::Json,
        }
    }

    /// Whether the document is written as side files with a master file (outfmt 13 and 14).
    pub fn is_files(self) -> bool {
        matches!(self, Self::Files14 | Self::Files13)
    }

    /// Whether the document is XML (outfmt 16 and 14), not JSON (15 and 13).
    pub fn is_xml(self) -> bool {
        matches!(self, Xml2Kind::Single16 | Xml2Kind::Files14)
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:412-417, 750-760
    // (cited at `report::db_subject::HitLoads`: the `Hit` whose lookup throws, and the report
    // function that catches it)
    /// What the document does after a `Hit` whose subject's lookup throws
    /// (`report::db_subject::AfterThrow`): the stream forms (15 and 16) leave the query's report
    /// out with the exception's post, the forms of side files (13 and 14) end the run with it.
    pub fn after_throw(self) -> crate::report::db_subject::AfterThrow {
        if self.is_files() {
            crate::report::db_subject::AfterThrow::EndsRun
        } else {
            crate::report::db_subject::AfterThrow::EndsReport
        }
    }
}

/// A side file NCBI cannot open: `CArgException` "Cannot open output file", which the application
/// reports as "Command line argument error: ..." with exit status 1 (see `Xml2Document::write`).
pub fn side_file_open_error() -> anyhow::Error {
    crate::cli::NativeError {
        exit: 1,
        message: "Command line argument error: Cannot open output file\n".into(),
    }
    .into()
}

/// A write to a side file that fails after it was opened (a full disk) where no stream of NCBI's
/// is modelled: a caller's receiver that fails, a library call's side files and blast_formatter's
/// (`ostream::write_side_file` and `ostream::SideFileWriter`, which writes it in parts, end the
/// command line's search with NCBI's 802.5 post, then this error's text and exit status). The run
/// stops with the message and the exit status of a failed write to `-out` in outfmt 0 (`BLAST
/// failed to write output`, exit status 6; the side files written before stay, the master file
/// stays empty).
pub fn side_file_write_error() -> anyhow::Error {
    crate::cli::NativeError::write_failure().into()
}

/// The files of a 13 / 14 run: `create(n)` opens the file of the n-th report (`<base>_<n>.xml` or
/// `<base>_<n>.json`), and `listed(n)` is the name the master file gives for it (the two differ:
/// the master drops the directory and always uses the XML rule for the base, `files::base_name`).
pub trait SideFiles {
    fn create(&mut self, n: u32) -> io::Result<Box<dyn Write + '_>>;
    fn listed(&self, n: u32) -> Vec<u8>;

    /// Writes the n-th report, whole, as its side file: opens it (`create`; a failure is NCBI's
    /// "Cannot open output file", `side_file_open_error`) and writes it (a failure is
    /// `side_file_write_error`). A caller's receiver takes the bytes as they are
    /// (`files::ReceivedSideFiles`).
    fn write_file(&mut self, n: u32, report: &[u8]) -> Result<()> {
        let mut file = self.create(n).map_err(|_| side_file_open_error())?;
        file.write_all(report)
            .and_then(|()| file.flush())
            .map_err(|_| side_file_write_error())
    }

    /// Whether the n-th side file can be opened, asked without leaving a mark by a run that holds
    /// its side files in memory, where NCBI opens the file (`FsSideFiles::check_openable`). Side
    /// files that are no files of their own (a caller's receiver) can always be.
    fn check_openable(&self, _n: u32) -> io::Result<()> {
        Ok(())
    }

    /// Opens the n-th report's side file for a report written in parts while it is made
    /// (`Xml2Document::begin_report_in_parts`), as NCBI opens it before it serializes the report
    /// (a failure is "Cannot open output file", `side_file_open_error`). Side files that are no
    /// files of their own take the report whole at its last part (`write_file`): a report in one
    /// part as it is, without a copy.
    fn open_parts(&mut self, _n: u32) -> Result<SideFileParts> {
        Ok(SideFileParts::Whole(Vec::new()))
    }
}

/// The side file of a report of outfmt 13 or 14 written in parts while it is made
/// (`SideFiles::open_parts`).
pub enum SideFileParts {
    /// The parts before the last kept, handed with the last to `SideFiles::write_file` whole; a
    /// report in one part is handed as it is.
    Whole(Vec<u8>),
    /// The parts written to the file as NCBI's stream writes them (`ostream::SideFileWriter`).
    File(crate::report::ostream::SideFileWriter),
}

impl SideFileParts {
    /// The next part, `bytes`, of which `pieces` are the writes of NCBI's object stream's buffer,
    /// of the n-th report's side file of `files`; the report's `last` part ends it.
    fn part<F: SideFiles + ?Sized>(
        &mut self,
        files: &mut F,
        n: u32,
        bytes: &[u8],
        pieces: &[crate::report::serial::out_buffer::BufferPiece],
        last: bool,
    ) -> Result<()> {
        match self {
            SideFileParts::Whole(kept) if last && kept.is_empty() => files.write_file(n, bytes),
            SideFileParts::Whole(kept) => {
                kept.extend_from_slice(bytes);
                if last {
                    files.write_file(n, &std::mem::take(kept))
                } else {
                    Ok(())
                }
            }
            SideFileParts::File(writer) => writer.part(bytes, pieces),
        }
    }

    /// Whether the parts' `pieces` are written (`ostream::SideFileWriter::takes_pieces`): a
    /// report made whole builds them only for such a file (`Xml2Document::write`).
    fn takes_pieces(&self) -> bool {
        match self {
            SideFileParts::Whole(_) => false,
            SideFileParts::File(writer) => writer.takes_pieces(),
        }
    }

    /// After a failed `part`: the bytes of the part NCBI's object stream had written before the
    /// failing write (`ostream::SideFileWriter::posted_before_failure`); `None` where no write of
    /// NCBI's is modelled (side files that are no files of their own, a library call's).
    fn posted_before_failure(&self) -> Option<usize> {
        match self {
            SideFileParts::Whole(_) => None,
            SideFileParts::File(writer) => writer.posted_before_failure(),
        }
    }

    /// The end of the side file, after its last part: `Close` of a file, whose chain of posts
    /// where only its flush failed is returned (`ostream::SideFileWriter::finish`), for the
    /// report's posts before it.
    fn finish(self) -> Result<Option<Vec<u8>>> {
        match self {
            SideFileParts::Whole(_) => Ok(None),
            SideFileParts::File(writer) => writer.finish(),
        }
    }
}

/// The side files of a run that writes none (outfmt 15 and 16), and of the callers that have
/// neither a file name nor a receiver for them (`files::run_side_files`).
pub struct NoSideFiles;

impl SideFiles for NoSideFiles {
    fn create(&mut self, _n: u32) -> io::Result<Box<dyn Write + '_>> {
        Err(io::Error::other(
            "outfmt 13 and 14 need a file name for the side files",
        ))
    }

    fn listed(&self, _n: u32) -> Vec<u8> {
        Vec::new()
    }
}

/// The side files a run chooses at run time (`Xml2Document::for_run`).
pub type RunSideFiles = Box<dyn SideFiles + Send>;

impl SideFiles for RunSideFiles {
    fn create(&mut self, n: u32) -> io::Result<Box<dyn Write + '_>> {
        (**self).create(n)
    }

    fn listed(&self, n: u32) -> Vec<u8> {
        (**self).listed(n)
    }

    fn write_file(&mut self, n: u32, report: &[u8]) -> Result<()> {
        (**self).write_file(n, report)
    }

    fn check_openable(&self, n: u32) -> io::Result<()> {
        (**self).check_openable(n)
    }

    fn open_parts(&mut self, n: u32) -> Result<SideFileParts> {
        (**self).open_parts(n)
    }
}

/// The start of an outfmt 16 document (`BlastXML2_PrintHeader`, blastxml2_format.cpp:781-802):
/// the declaration and the `BlastXML2` root's start tag with its namespace attributes, which ends
/// the line before `>`.
pub fn header16() -> String {
    format!("<?xml version=\"1.0\" encoding=\"US-ASCII\"?>\n<BlastXML2{XML2_ROOT_ATTRIBUTES}>")
}

/// The start of an outfmt 15 document (blastxml2_format.cpp:834-837).
pub const HEAD15: &[u8] = b"{\n\"BlastOutput2\": [\n";

/// The end of an outfmt 16 document (`PrintEpilog`, blast_format.cpp:2419-2423).
pub const TAIL16: &[u8] = b"</BlastXML2>\n";

/// The end of an outfmt 15 document (blast_format.cpp:2440-2445).
pub const TAIL15: &[u8] = b"]\n}\n";

/// The start of the master file of outfmt 14 (`x_GenerateXML2MasterFile`, blast_format.cpp:2425-2437):
/// one `<xi:include href="<file>"/>` line follows for each side file, then `</BlastXML2>`.
///
/// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2425-2437
pub const MASTER14_HEAD: &[u8] = b"<?xml version=\"1.0\"?>\n<BlastXML2\nxmlns=\"http://www.ncbi.nlm.nih.gov\"\nxmlns:xi=\"http://www.w3.org/2003/XInclude\"\nxmlns:xs=\"http://www.w3.org/2001/XMLSchema-instance\"\nxs:schemaLocation=\"http://www.ncbi.nlm.nih.gov http://www.ncbi.nlm.nih.gov/data_specs/schema_alt/NCBI_BlastOutput2.xsd\">\n";

/// What `PrintProlog` writes for a document of `kind` (nothing for the side-file forms).
pub fn prolog_bytes(kind: Xml2Kind) -> Vec<u8> {
    match kind {
        Xml2Kind::Single16 => header16().into_bytes(),
        Xml2Kind::Single15 => HEAD15.to_vec(),
        Xml2Kind::Files14 | Xml2Kind::Files13 => Vec::new(),
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/data4xml2format.cpp:95-110
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:579-612
/// What the held report of a `-subject` or iterative run keeps for the results that join it
/// (`XmlQuery::joins_held`, `Xml2Writer`): where its last `Search` ends (its last `Iteration`, of
/// an iterative database search), how many results it holds (`count`, which numbers the next
/// `Iteration`), the id, title and length that its first `Search` shows and the masks that it
/// lists and applies (NCBI's report shows every `Search` with its query `m_Query` and the masks
/// of its first result), and whether its stream threw (no later `Search` is written). The
/// buffers are reused from report to report.
#[derive(Clone, Debug, Default)]
pub struct HeldSearches {
    pub(super) end: usize,
    /// Number of searches (or iterations) currently in the held report.
    pub(super) count: i32,
    pub(super) id: Vec<u8>,
    pub(super) title: Vec<u8>,
    pub(super) len: i32,
    pub(super) masks: Vec<crate::report::blast_xml::QueryMask>,
    pub(super) cut: bool,
}

/// The held report of a `-subject` run as a result that joins it changes it
/// (`Xml2Document::held_report`): its bytes, what its writer handed with them, the exception of
/// its making, and its `Search`es.
pub(super) struct HeldReport<'d> {
    pub(super) report: &'d mut Vec<u8>,
    pub(super) made: &'d mut MadeReport,
    pub(super) failure: &'d mut Option<crate::ncbi_exception::NcbiException>,
    pub(super) searches: &'d mut HeldSearches,
}

/// The document of one run: the reports of the formatted queries and the state that the
/// framing needs (the count of reports, the held report of a `-subject` run).
pub struct Xml2Document<F: SideFiles = NoSideFiles> {
    kind: Xml2Kind,
    /// `m_XMLFileCount`: the reports written so far.
    written: u32,
    /// Whether the document's start has been written. NCBI writes it before the search
    /// (`PrintProlog`); LOSAT where the program writes it (`start`: BLASTX before the search, the
    /// others' reports before the warnings of their first query, `StructuredXml::start`), else
    /// with the first report or the epilog.
    started: bool,
    /// Reports are held (`reports_held`: a `-subject` run, `m_IsBl2Seq`, or an iterative
    /// program's, `m_IsIterative`): a report is written when the next one arrives.
    delayed: bool,
    pending: Vec<u8>,
    pending_made: MadeReport,
    has_pending: bool,
    /// The empty buffer that the next report is made in (`report`, `take_room`), with the room of
    /// a report made before (`keep_room`).
    room: Vec<u8>,
    /// The held report (`delayed`) failed with this exception (`CaughtException`): NCBI makes it,
    /// and fails, when it writes it.
    pending_failure: Option<crate::ncbi_exception::NcbiException>,
    /// The `Search`es of the held report (`HeldSearches`).
    held: HeldSearches,
    /// What the held database report's `Hit`s post besides their loads, in order
    /// (`hold_hits`), posted where NCBI makes the report (`arrive`).
    pending_hits: Vec<HeldHitText>,
    /// LOSAT's refusal of the held report (`hold_refused`), returned where it would be written.
    held_refusal: Option<anyhow::Error>,
    files: F,
    /// The side file of the report of outfmt 13 or 14 written in parts now
    /// (`begin_report_in_parts`).
    side: Option<SideFileParts>,
    /// The posts of the reports written to the output buffers since `take_posts`, and the
    /// exception of a 14 side file that ends the run after them.
    posts: DocumentPosts,
}

impl Xml2Document<NoSideFiles> {
    /// A document of kind `kind` on the output stream; `delayed` for a `-subject` search. The
    /// unit tests make documents this way; a run uses `for_run`.
    #[cfg(test)]
    pub fn new(kind: Xml2Kind, delayed: bool) -> Self {
        Self::with_files(kind, delayed, NoSideFiles)
    }
}

impl Xml2Document<RunSideFiles> {
    /// The document of a run with `-out` `out`: the side files of outfmt 13 and 14 are written
    /// next to it (`FsSideFiles`), or handed to the caller's receiver when the format's output
    /// gives one (`sink`, `files::run_side_files`); outfmt 15 and 16 have none. A caller with
    /// outfmt 13 or 14 and neither gets an error when the first report is written.
    pub fn for_run(
        kind: Xml2Kind,
        delayed: bool,
        out: Option<&Path>,
        sink: Option<&SideFileSink>,
    ) -> Self {
        Self::with_files(kind, delayed, run_side_files(kind, out, sink))
    }
}

/// The framing state that one report call hands to the next when a run's reports are written by
/// several calls (psiblast's rounds, each a call of its own, `blastp::blast_engine::psi_round`; the
/// BLASTP block search, `x_query_blocks.rs`; BLASTN's report stream,
/// `blastn::blast_engine::x_rpt_stream`): the count of reports written, whether the start of the
/// document has been written, and the held report of a `-subject` or iterative run (with its
/// refusal, `Xml2Document::hold_refused`). (BLASTN's report stream hands the sizes of the
/// writer's buffers on beside it: `report::blast_xml::BufferSizes`.)
#[derive(Default)]
pub struct Xml2Carry {
    written: u32,
    started: bool,
    pending: Vec<u8>,
    pending_made: MadeReport,
    has_pending: bool,
    pending_failure: Option<crate::ncbi_exception::NcbiException>,
    held: HeldSearches,
    pending_hits: Vec<HeldHitText>,
    held_refusal: Option<anyhow::Error>,
}

impl Xml2Carry {
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:360-367
    /// The start of a document of kind `kind` where the run stops with an error of NCBI's before any
    /// call wrote it (NCBI's exit flushes the start that `PrintProlog` wrote): appended to `out`
    /// once, nothing where it was written.
    pub fn start_at_stop(&mut self, kind: Xml2Kind, out: &mut Vec<u8>) {
        if !std::mem::replace(&mut self.started, true) {
            out.extend_from_slice(&prolog_bytes(kind));
        }
    }
}

/// The framing states of a run's output formats (`Xml2Carry`, by the format's place in the run's
/// outputs), which the run's report calls hand on: a call's document of an XML2 or JSON format
/// takes the state of its format (`take`) and puts it back after its reports (`put`).
#[derive(Default)]
pub struct Xml2Carries {
    carries: std::sync::Mutex<Vec<Xml2Carry>>,
}

impl Xml2Carries {
    /// The state that the calls before handed on for the format at `format`, leaving a new one
    /// (a run's first call gets a new one).
    pub fn take(&self, format: usize) -> Xml2Carry {
        let mut carries = self
            .carries
            .lock()
            .expect("the carries of the run's formats");
        carries
            .get_mut(format)
            .map(std::mem::take)
            .unwrap_or_default()
    }

    /// Hands the state `carry` of the format at `format` on to the next call.
    pub fn put(&self, format: usize, carry: Xml2Carry) {
        let mut carries = self
            .carries
            .lock()
            .expect("the carries of the run's formats");
        if carries.len() <= format {
            carries.resize_with(format + 1, Xml2Carry::default);
        }
        carries[format] = carry;
    }

    /// Appends to `out` the start of the document of kind `kind` of the format at `format`
    /// (`Xml2Document::start`) unless a call wrote it, and hands the started document on: the
    /// calls after it write no start of their own. psiblast's round driver starts the documents
    /// before its query loop, ahead of everything that a query's rounds write
    /// (`blastp::blast_engine::psi_round`).
    pub fn start(&self, format: usize, kind: Xml2Kind, out: &mut Vec<u8>) {
        let mut document = Xml2Document::with_files(kind, false, NoSideFiles);
        document.resume(self.take(format));
        document.start(out);
        self.put(format, document.take_carry());
    }
}

impl<F: SideFiles> Xml2Document<F> {
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2203-2216
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2380-2399
    /// The held report's `Hit` threw where NCBI made the report, at the next query's arrival or
    /// the epilog (`db_subject::HitLoads::held_failure`): the report fails with `exception` where
    /// it is written (`report`, `epilog`), as one whose making threw. A report that already failed
    /// keeps its first exception.
    pub fn fail_held(&mut self, exception: crate::ncbi_exception::NcbiException) {
        if self.has_pending && self.pending_failure.is_none() {
            self.pending_failure = Some(exception);
        }
    }

    /// Takes the state of the run so far, leaving the document as new. A later call's document
    /// takes it up with [`Xml2Document::resume`].
    pub fn take_carry(&mut self) -> Xml2Carry {
        Xml2Carry {
            written: std::mem::take(&mut self.written),
            started: std::mem::take(&mut self.started),
            pending: std::mem::take(&mut self.pending),
            pending_made: std::mem::take(&mut self.pending_made),
            has_pending: std::mem::take(&mut self.has_pending),
            pending_failure: self.pending_failure.take(),
            held: std::mem::take(&mut self.held),
            pending_hits: std::mem::take(&mut self.pending_hits),
            held_refusal: self.held_refusal.take(),
        }
    }

    /// Continues the run whose state `carry` holds (from [`Xml2Document::take_carry`]): the document
    /// is then the one the earlier calls wrote, so its start is not written again, a report
    /// is numbered after the written ones, and a held report is written when the next arrives.
    pub fn resume(&mut self, carry: Xml2Carry) {
        self.written = carry.written;
        self.started = carry.started;
        self.pending = carry.pending;
        self.pending_made = carry.pending_made;
        self.has_pending = carry.has_pending;
        self.pending_failure = carry.pending_failure;
        self.held = carry.held;
        self.pending_hits = carry.pending_hits;
        self.held_refusal = carry.held_refusal;
    }

    /// The posts of the reports written since the last call, at offsets of the output buffers of
    /// the calls that wrote them, and the exception that ends the run after them
    /// (`StructuredXml::take_posts`).
    pub fn take_posts(&mut self) -> DocumentPosts {
        std::mem::take(&mut self.posts)
    }

    pub fn with_files(kind: Xml2Kind, delayed: bool, files: F) -> Self {
        Self {
            kind,
            written: 0,
            started: false,
            delayed,
            pending: Vec::new(),
            pending_made: MadeReport::default(),
            has_pending: false,
            room: Vec::new(),
            pending_failure: None,
            held: HeldSearches::default(),
            pending_hits: Vec::new(),
            held_refusal: None,
            files,
            side: None,
            posts: DocumentPosts::default(),
        }
    }

    pub fn kind(&self) -> Xml2Kind {
        self.kind
    }

    /// Writes the document's start now, when a program writes it before its first report
    /// (`PrintProlog`, before the search: BLASTX, so that a run that stops at its first batch
    /// still has it; the reports of the other programs before the warnings of their first query,
    /// `StructuredXml::start`). The first report or the epilog then writes no start of its own.
    pub fn start(&mut self, out: &mut Vec<u8>) {
        self.prolog(out);
    }

    /// The start that `start` gave a caller was not written: the caller holds it until the output's
    /// first write or flush, as NCBI's stream holds the start that `PrintProlog` wrote until its
    /// first flush, and the call ended before one (a `-subject` report call that only held its
    /// report: BLASTN's report stream). The next call or the epilog writes it.
    pub fn start_not_written(&mut self) {
        self.started = false;
    }

    /// The document's start, once (`PrintProlog`, blast_format.cpp:360-367).
    fn prolog(&mut self, out: &mut Vec<u8>) {
        if std::mem::replace(&mut self.started, true) {
            return;
        }
        out.extend_from_slice(&prolog_bytes(self.kind));
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:877-882
    /// Hands one query's report (`x_PrintXML2Report`): appends to `out` what the framing writes
    /// before the report that this call writes (the document's start if it is not written yet,
    /// outfmt 15's separator `,\n` before every report but the first), then `make` formats the
    /// query's report into an empty buffer, given where the report written now starts in `out`,
    /// and the framing appends the report written now to `out`. The buffer is the document's room
    /// or that of an empty `out`, whichever is larger: the report written last became the
    /// output's buffer (`take_report`), so its room makes the next report. NCBI writes the
    /// separator (`x_WriteXML2`, blast_format.cpp:2337-2342) before `s_FillBlastOutput` loads the
    /// report's subjects, and writes the report after those loads: what they post comes between
    /// the two.
    /// The report is held (a `-subject` run's or an iterative program's, `reports_held`, the only
    /// ones made whole: a report that is not held is written in parts while it is made,
    /// `start_report_in_parts`) and the one held before it
    /// is written, with what `make` handed with it (`MadeReport`: its posts come when it is
    /// written, after what the call posted before). A failure of `make` returns it with the
    /// framing's bytes in `out` (the caller truncates `out`) and the document's count of reports
    /// unchanged.
    pub fn report(
        &mut self,
        out: &mut Vec<u8>,
        make: impl FnOnce(usize, &mut Vec<u8>) -> Result<MadeReport>,
    ) -> Result<()> {
        debug_assert!(
            self.delayed,
            "a report that is not held is written in parts"
        );
        // NCBI makes the held report when this result arrives, before it accumulates this one.
        self.release_held()?;
        // The caller wrote and emptied the output, whose buffer the report written last was made
        // in: the next one is made there.
        if out.is_empty() && out.capacity() > self.room.capacity() {
            std::mem::swap(out, &mut self.room);
        }
        self.prolog(out);
        // The held report is made now: its `Hit`s post here, where the writer did not hand the
        // model's texts of their loads (`arrive`).
        if self.delayed && self.has_pending {
            self.arrive(None);
        }
        // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2380-2399
        // A held report whose making raised an exception ends a run of outfmt 13 and 14 where it
        // is written, at the arrival of the next query's first result, which NCBI only
        // accumulates there: the run never makes the arriving report (the walk of the loads ends
        // the run at its arrival, `db_subject::CallReads::held`, so none of its `Hit`s loads).
        if self.has_pending && self.kind.is_files() {
            if let Some(exception) = self.pending_failure.take() {
                self.has_pending = false;
                self.pending.clear();
                let made = std::mem::take(&mut self.pending_made);
                return self.failed(made, exception, out.len());
            }
        }
        // The report written now: the one held before this one.
        if self.has_pending {
            self.separator(out);
        }
        let mut report = self.take_room();
        // A report that raised an exception that NCBI's report function catches
        // (`CaughtException`) is a failed report (`failed`), held as the others are; it made no
        // bytes and posted nothing of its stream.
        let (mut made, failure) = match make(out.len(), &mut report) {
            Ok(made) => (made, None),
            Err(error) => match error.downcast::<crate::report::blast_xml::CaughtException>() {
                Ok(caught) => (MadeReport::default(), Some(caught.0)),
                Err(error) => {
                    self.keep_room(report);
                    return Err(error);
                }
            },
        };
        // The report just made is held; the one held before it is written now. (A `-subject`
        // run reads no database: a failed making cuts no loads, `DocumentPosts::cut`.)
        let had_pending = std::mem::replace(&mut self.has_pending, true);
        std::mem::swap(&mut report, &mut self.pending);
        // A held report keeps no more room than its own growth leaves (a buffer doubles), whatever
        // the size of the report whose room it was made in.
        self.pending.shrink_to(2 * self.pending.len());
        std::mem::swap(&mut made, &mut self.pending_made);
        let failure = std::mem::replace(&mut self.pending_failure, failure);
        let result = match failure {
            _ if !had_pending => Ok(()),
            Some(exception) => self.failed(made, exception, out.len()),
            None => self.write(&mut report, made, out),
        };
        self.keep_room(report);
        result
    }

    /// The empty buffer to make a report in (`room`), handed back by `keep_room`.
    pub(super) fn take_room(&mut self) -> Vec<u8> {
        std::mem::take(&mut self.room)
    }

    /// Keeps the buffer of a report written or not made, emptied, for the next report: the larger
    /// of it and the one kept.
    pub(super) fn keep_room(&mut self, mut buffer: Vec<u8>) {
        if buffer.capacity() > self.room.capacity() {
            buffer.clear();
            self.room = buffer;
        }
    }

    /// The capacity of the kept room (`BufferSizes`).
    pub(super) fn room_size(&self) -> usize {
        self.room.capacity()
    }

    /// What the framing writes before a report that is not held and is written in parts while it
    /// is made (`blast_xml2::writer`'s `ReportParts`), as `report` writes it before the report it
    /// makes: the document's start if it is not written yet, outfmt 15's separator. The report
    /// then starts (`begin_report_in_parts`) at its first part, or fails (`report_failed`).
    pub(crate) fn start_report_in_parts(&mut self, out: &mut Vec<u8>) -> Result<()> {
        debug_assert!(!self.delayed, "a report written at once");
        self.release_held()?;
        self.prolog(out);
        self.separator(out);
        Ok(())
    }

    /// The report that `start_report_in_parts` started raised `exception` while it was made
    /// (`CaughtException`), before any of it was written: as `report` handles a failed report
    /// (`report_ended`). Its making posted nothing that waits for it (`report` holds a failed
    /// making with `MadeReport::default()`), so no post is placed (`failed`).
    pub(crate) fn report_failed(
        &mut self,
        exception: crate::ncbi_exception::NcbiException,
    ) -> Result<()> {
        self.posts.cut = true;
        self.report_ended(exception)
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2334-2354
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:768-778
    /// A report whose making raised `exception` where NCBI writes it: counted as written (the
    /// separator before it stays, so a JSON document can hold `,\n,\n`); the stream forms catch
    /// the exception (`CaughtException`, the program posts its message and goes on), the file
    /// forms (outfmt 13 and 14) have opened the report's file, which stays empty, and end the
    /// program with it (`CATCH_ALL`, exit status 255, 2 for a `CSeqDBException` of a subject's
    /// lookup, `cli::NativeError::exception`; the master file stays empty: no epilog)
    /// after what the making posted (`made`: the loads of its `Hit`s before the one that threw, at
    /// `at` of the output): the exception is handed back after the posts
    /// (`DocumentPosts::ends_run`, by `query_warnings::write_hit_posts`).
    fn failed(
        &mut self,
        made: MadeReport,
        exception: crate::ncbi_exception::NcbiException,
        at: usize,
    ) -> Result<()> {
        // A failed report writes no byte: its posts come where it would start.
        self.posts.posts.extend(
            made.posts
                .into_iter()
                .map(|post| DocumentPost { at, ..post }),
        );
        self.report_ended(exception)
    }

    /// The end of a failed report after its posts (`failed`, `report_failed`): counted as
    /// written; `exception` is handed back (outfmt 15 and 16) or ends the run after the posts
    /// (outfmt 13 and 14, whose report file is written empty).
    fn report_ended(&mut self, exception: crate::ncbi_exception::NcbiException) -> Result<()> {
        match self.kind {
            Xml2Kind::Single16 | Xml2Kind::Single15 => {
                self.written += 1;
                Err(crate::report::blast_xml::CaughtException(exception).into())
            }
            Xml2Kind::Files14 | Xml2Kind::Files13 => {
                self.file_left_empty()?;
                self.posts.ends_run = Some(Box::new(exception));
                Ok(())
            }
        }
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:768-778
    /// A report of outfmt 13 or 14 that is not made where NCBI opens its file: it fails (`failed`)
    /// or LOSAT refuses it (`refused`). The report is counted as written and its file is written
    /// empty.
    fn file_left_empty(&mut self) -> Result<()> {
        self.written += 1;
        self.files.write_file(self.written, &[])
    }

    /// Whether a report is held back until the next one arrives (`reports_held`: a `-subject`
    /// run or an iterative program's).
    pub fn holds_back(&self) -> bool {
        self.delayed
    }

    /// The writer of the report just held (a database report of psiblast's iterative search,
    /// whose `Hit`s NCBI makes, and whose lookups it makes, when it makes the report) hands what
    /// its `Hit`s post besides their loads (`HeldHitText`, in order), for a result that joins it
    /// after the held report's own (a result that joins a report whose making failed makes no
    /// `Hit`, `writer::join_search`).
    pub fn hold_hits(&mut self, hits: Vec<HeldHitText>) {
        if self.delayed && self.has_pending {
            self.pending_hits.extend(hits);
        }
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:356-410
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2337-2342
    /// NCBI makes the held report now (the next report's arrival, the epilog): each of its `Hit`s
    /// loads its subject, which writes the model's text of that load (`arrival`: the first
    /// format's, `HeldArrival::reads`), then makes its lookups, the first `Hit` that asks with the
    /// texts of opening the taxonomy database (`HeldArrival::opening`), and posts their messages
    /// (`hold_hits`); the `Hit` whose load threw (`HeldArrival::thrown`) writes its load's text and
    /// ends the making. NCBI posts all of it after the report's separator and before its bytes
    /// (`x_WriteXML2`): one post at the report's start. Nothing is held: nothing is posted.
    pub fn arrive(&mut self, arrival: Option<&HeldArrival>) {
        if !(self.delayed && self.has_pending) {
            return;
        }
        let hits = std::mem::take(&mut self.pending_hits);
        let (reads, opening, thrown) = match arrival {
            Some(arrival) => (&arrival.reads[..], &arrival.opening[..], arrival.thrown),
            None => (&[][..], &[][..], None),
        };
        let places = reads
            .iter()
            .map(|read| read.subject as usize + 1)
            .max()
            .unwrap_or(0)
            .max(hits.len());
        let mut text = Vec::new();
        let mut opened = false;
        for place in 0..places {
            for read in reads.iter().filter(|read| read.subject as usize == place) {
                text.extend(read.placed());
            }
            if thrown == Some(place) {
                break;
            }
            if let Some(hit) = hits.get(place) {
                if hit.asks && !opened {
                    opened = true;
                    text.extend_from_slice(opening);
                }
                text.extend_from_slice(&hit.text);
            }
        }
        if !text.is_empty() {
            self.pending_made.posts.insert(
                0,
                DocumentPost {
                    at: 0,
                    text,
                    cerr: false,
                },
            );
        }
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2362-2416
    /// The arrival of a result whose report LOSAT refuses (`refusal`). A document that writes each
    /// report at once (a `-db` run of a program that is not iterative) refuses it now (`refused`):
    /// NCBI makes the report here, after the reports before it. A document that holds each report
    /// back (`reports_held`: a `-subject` run or an iterative program's): NCBI makes the
    /// accumulated report, and crashes on it, only where it writes it (when the result of another
    /// query arrives, in a later batch too, or in the epilog), so the refusal is held in the
    /// report's place and returned there (`release_held`); a run that stops before never makes it.
    /// As at a report's arrival, `out` gets the report held before it (`write_held`, with the
    /// document's start where it is the first), unless the result joins it (`joins_held`): then
    /// the held report is refused (its first refusal kept). The refusal is held whatever the held
    /// report's writing returns (its failure that NCBI's report function catches,
    /// `CaughtException`, is posted and the run goes on). A refused first report thus writes
    /// nothing, not even the start.
    pub fn hold_refused(
        &mut self,
        out: &mut Vec<u8>,
        joins_held: bool,
        refusal: anyhow::Error,
    ) -> Result<()> {
        if !self.delayed {
            return Err(self.refused(refusal));
        }
        if joins_held && self.has_pending {
            self.held_refusal.get_or_insert(refusal);
            return Ok(());
        }
        let written = self.write_held(out);
        self.has_pending = true;
        self.pending.clear();
        self.pending_made = MadeReport::default();
        self.pending_failure = None;
        self.held = HeldSearches::default();
        self.pending_hits.clear();
        self.held_refusal = Some(refusal);
        written
    }

    /// Whether the held report is refused (`hold_refused`): a result that joins it adds nothing.
    pub fn held_refused(&self) -> bool {
        self.has_pending && self.held_refusal.is_some()
    }

    /// Where the document writes the held report: its refusal (`hold_refused`, `refused`), if it
    /// has one.
    fn release_held(&mut self) -> Result<()> {
        match self.held_refusal.take() {
            Some(refusal) if self.has_pending => Err(self.refused(refusal)),
            _ => Ok(()),
        }
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:768-778
    /// LOSAT's refusal of a report where NCBI makes it (`hold_refused`, `release_held`): the forms
    /// of side files (outfmt 13 and 14) have opened the report's file, which stays empty, as for a
    /// report that fails (`failed`; NCBI BLAST+ 2.17.0 leaves `o_2.xml` empty after `o_1.xml`, and
    /// `o_1.xml` empty for a refused first report, with `-subject` and `-db` alike: remaining-gaps
    /// DECISIONS D-SO-8). A file that cannot be opened fails first (`side_file_open_error`).
    fn refused(&mut self, refusal: anyhow::Error) -> anyhow::Error {
        if self.kind.is_files() {
            if let Err(error) = self.file_left_empty() {
                return error;
            }
        }
        refusal
    }

    /// The held report, written where the result of another query arrives (`hold_refused`) or the
    /// run stops (`unwritten`): its refusal where LOSAT refuses it (`release_held`), else the
    /// document's start where it is not written yet, the separator and the report (or its
    /// failure, `failed`). Nothing where no report is held.
    fn write_held(&mut self, out: &mut Vec<u8>) -> Result<()> {
        if !self.has_pending {
            return Ok(());
        }
        self.release_held()?;
        // NCBI makes the held report now: its `Hit`s post here (`arrive`).
        self.arrive(None);
        self.has_pending = false;
        let mut pending = std::mem::take(&mut self.pending);
        let made = std::mem::take(&mut self.pending_made);
        self.prolog(out);
        self.separator(out);
        let result = match self.pending_failure.take() {
            Some(exception) => self.failed(made, exception, out.len()),
            None => self.write(&mut pending, made, out),
        };
        self.keep_room(pending);
        result
    }

    /// The held database report that its writer made where NCBI makes it (`StructuredXml::write_made`),
    /// written now as `report` writes the report held before an arriving one (`write_held`).
    pub fn write_made(&mut self, out: &mut Vec<u8>) -> Result<()> {
        self.write_held(out)
    }

    /// The `Search`es of the report that the next report call holds (`HeldSearches`), which its
    /// writer sets for the report it makes.
    pub(super) fn held_searches_mut(&mut self) -> &mut HeldSearches {
        &mut self.held
    }

    /// The held report of a `-subject` run, for a result that joins it (`HeldReport`); `None`
    /// where no report is held.
    pub(super) fn held_report(&mut self) -> Option<HeldReport<'_>> {
        (self.delayed && self.has_pending).then_some(HeldReport {
            report: &mut self.pending,
            made: &mut self.pending_made,
            failure: &mut self.pending_failure,
            searches: &mut self.held,
        })
    }

    /// The arrival of the report of the last query of a `-subject` run that stops, which NCBI
    /// holds back and never writes: the report is not made, and the one held before it is
    /// written now, as `report` would write it, unless the result joins it (`joins_held`,
    /// `XmlQuery::joins_held`): NCBI accumulates the result, and the held report is never written
    /// either.
    pub fn unwritten(&mut self, out: &mut Vec<u8>, joins_held: bool) -> Result<()> {
        debug_assert!(self.delayed, "only a held report is never written");
        if !self.has_pending || joins_held {
            // Never written, so never made: nor is its refusal. The run stops with NCBI's error,
            // whose exit flushes the start that `PrintProlog` wrote.
            self.has_pending = false;
            self.held_refusal = None;
            self.pending_hits.clear();
            self.prolog(out);
            return Ok(());
        }
        // A refused held report crashes NCBI before its stream flushed the start.
        self.write_held(out)
    }

    /// `x_WriteXML2`'s separator of outfmt 15's reports: `,\n` before every report but the first.
    fn separator(&self, out: &mut Vec<u8>) {
        if self.kind == Xml2Kind::Single15 && self.written > 0 {
            out.extend_from_slice(b",\n");
        }
    }

    /// `x_WriteXML2`: one report made whole (a held one) into the stream (after its separator,
    /// `separator`) or its own file, as a report written in parts is written: its one part, the
    /// last (`report_part`), and its end (`end_report`). A side file's posts keep their order at
    /// the output's place before them, then `Close`'s chain; a side file whose report threw is
    /// written up to the failing byte, and the exception ends the run after the report's posts
    /// (`DocumentPosts::ends_run`, handed back by the writer of the posts; the master file stays
    /// empty: `epilog` writes no end). The report's bytes go into the stream from their buffer
    /// (`take_report`), which is left empty.
    fn write(&mut self, report: &mut Vec<u8>, made: MadeReport, out: &mut Vec<u8>) -> Result<()> {
        use crate::report::ostream::{report_pieces, Site};
        let MadeReport { posts, ends_run } = made;
        if !self.kind.is_files() {
            debug_assert!(ends_run.is_none(), "16 and 15 catch their exceptions");
            let site = self.begin_report(out);
            let pieces = report_pieces(site, report);
            self.place_part(report.len(), pieces, &[], posts, true, out.len());
            take_report(out, report);
            return self.end_report(out, None);
        }
        // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:768-777
        // The side file is opened (a failure is a `CArgException`, caught by the application,
        // blast_app_util.hpp:177-180: "Command line argument error: " and the message, exit
        // status 1; the side files written before stay, the master file stays empty), then the
        // report is filled (its posts) and serialized to it.
        self.begin_report_in_parts(out)?;
        // NCBI's writes of the report's object stream, where the side file writes them.
        let pieces = match &self.side {
            Some(side) if side.takes_pieces() => report_pieces(
                Site::Xml2Report {
                    json: !self.kind.is_xml(),
                },
                report,
            ),
            _ => Vec::new(),
        };
        self.report_part(report, pieces, &[], posts, true, out)?;
        report.clear();
        self.end_report(out, ends_run)
    }

    /// The start of a report of outfmt 16 or 15 on the output stream (`write`, or a report
    /// written in parts while it is made): the report is counted as written, and it is one
    /// object of NCBI's stream inside the report function's `try` (`ostream::Site::Xml2Report`,
    /// the site returned), then `Close`'s flush (`end_report`); what follows is outside.
    pub(crate) fn begin_report(&mut self, out: &[u8]) -> crate::report::ostream::Site {
        use crate::report::ostream::{Cut, Site};
        debug_assert!(!self.kind.is_files(), "a report on the output stream");
        self.written += 1;
        let site = Site::Xml2Report {
            json: self.kind == Xml2Kind::Single15,
        };
        self.posts.cuts.push(out.len(), Cut::Site(site));
        site
    }

    /// The start of a report written in parts while it is made (`blast_xml2::writer`'s
    /// `ReportParts`), at its first part: of outfmt 16 or 15 on the output stream
    /// (`begin_report`); of 13 or 14 in its side file, counted as written and opened
    /// (`SideFiles::open_parts`).
    pub(crate) fn begin_report_in_parts(&mut self, out: &[u8]) -> Result<()> {
        if !self.kind.is_files() {
            self.begin_report(out);
            return Ok(());
        }
        self.written += 1;
        self.side = Some(self.files.open_parts(self.written)?);
        Ok(())
    }

    /// A part of the report that `begin_report` started: its `bytes`, made of NCBI's writes of
    /// its object stream's buffer whose sizes are `pieces` (`out_buffer::PieceModel`, in
    /// order, as many bytes as `bytes`), each one insertion into the report's stream, whose
    /// buffer writes as NCBI's does (the `-out` file's writes each piece of 1,024 bytes or more
    /// with what it holds), and what NCBI posts there (`posts`, at offsets of `bytes`). The
    /// report's `last` part ends with the report's last piece, whose end is the report's
    /// (`end_report`'s flush) and no insertion's. A report written whole is one last part.
    /// The pieces of a part that starts or ends inside the report go with the part's cuts
    /// (`ostream::Cuts::object_pieces`), with `after`, the report's bytes that NCBI's buffer kept
    /// after them (none for the last part): where a write of the part fails, they decide NCBI's
    /// end (a report in one part gives them again from its bytes). A part of a report of 13 or
    /// 14 goes to its side file (`begin_report_in_parts`), its posts at the output's place before
    /// them, as `write` places a side file's.
    pub(crate) fn report_part(
        &mut self,
        bytes: &[u8],
        pieces: Vec<crate::report::serial::out_buffer::BufferPiece>,
        after: &[u8],
        posts: Vec<DocumentPost>,
        last: bool,
        out: &mut Vec<u8>,
    ) -> Result<()> {
        let base = out.len();
        if self.kind.is_files() {
            // A part after a failed one: NCBI's report ended there.
            let Some(side) = self.side.as_mut() else {
                return Ok(());
            };
            let written = side.part(&mut self.files, self.written, bytes, &pieces, last);
            let posted = match &written {
                Ok(()) => usize::MAX,
                Err(_) => match side.posted_before_failure() {
                    Some(posted) => posted,
                    None => return written,
                },
            };
            self.posts.posts.extend(
                posts
                    .into_iter()
                    .filter(|post| post.at <= posted)
                    .map(|post| DocumentPost { at: base, ..post }),
            );
            // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:766-778
            // A write of the part that failed ends NCBI's report and its run after the posts it
            // made (fill, then serialization): the caller's writer of the posts ends the run
            // after them (`DocumentPosts::failed`); the side file is not closed again.
            if let Err(error) = written {
                self.side = None;
                self.posts.failed = Some(error.downcast::<crate::cli::NativeError>()?);
            }
            return Ok(());
        }
        self.place_part(bytes.len(), pieces, after, posts, last, base);
        out.extend_from_slice(bytes);
        Ok(())
    }

    /// The posts and the cuts of a part of a report of outfmt 16 or 15 (`report_part`), `len`
    /// bytes that start at `base` of the output, where the caller puts them.
    fn place_part(
        &mut self,
        len: usize,
        pieces: Vec<crate::report::serial::out_buffer::BufferPiece>,
        after: &[u8],
        posts: Vec<DocumentPost>,
        last: bool,
        base: usize,
    ) {
        use crate::report::ostream::Cut;
        self.posts
            .posts
            .extend(posts.into_iter().map(|post| DocumentPost {
                at: base + post.at,
                ..post
            }));
        // A report in one part (its region starts at the part, which is its last) keeps no
        // record: where its write fails, NCBI's writes of it are taken back from its bytes
        // (`ostream::CutCursor::region_failed`), as for an object a held output replays. Only a
        // part that starts or ends inside the report has writes its bytes cannot give.
        let whole = last && self.posts.cuts.declares_region_at(base);
        let end_of_part = base + len;
        let mut end = base;
        for piece in &pieces {
            end += piece.size;
            if !last || end < end_of_part {
                self.posts.cuts.push(end, Cut::Insertion);
            }
        }
        debug_assert_eq!(end, end_of_part, "the pieces are the part's bytes");
        debug_assert!(
            !last || after.is_empty(),
            "the report's last part keeps nothing"
        );
        if !whole {
            self.posts.cuts.object_pieces(base, pieces, after);
        }
    }

    /// The end of the report that `begin_report` started, after its last part (`report_part`):
    /// `Close`'s flush, then the bytes outside the report function's `try`. A report of 13 or 14
    /// closes its side file, and the exception of its stream's throw (`ends_run`) ends the run
    /// after it, as `write` ends it.
    pub(crate) fn end_report(
        &mut self,
        out: &[u8],
        ends_run: Option<Box<crate::ncbi_exception::NcbiException>>,
    ) -> Result<()> {
        use crate::report::ostream::{Cut, Site};
        if self.kind.is_files() {
            // A side file whose part failed ends the run (`report_part`), not its stream's
            // throw.
            let Some(side) = self.side.take() else {
                return Ok(());
            };
            // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:728-742
            // The object stream's `Close` (its `unique_ptr`'s end) comes after the report's
            // serialization and its posts.
            let in_pieces = side.takes_pieces();
            let chain = match side.finish() {
                Ok(chain) => chain,
                // A `Close` that failed where no chain of NCBI's is posted (blast_formatter's
                // side file) ends the run after the report's posts, as a failed part does
                // (`report_part`); a library call's ends it at once, as its failed part does.
                Err(error) if in_pieces => {
                    self.posts.failed = Some(error.downcast::<crate::cli::NativeError>()?);
                    return Ok(());
                }
                Err(error) => return Err(error),
            };
            if let Some(text) = chain {
                self.posts.posts.push(DocumentPost {
                    at: out.len(),
                    text,
                    cerr: false,
                });
            }
            if let Some(exception) = ends_run {
                self.posts.ends_run = Some(exception);
            }
            return Ok(());
        }
        debug_assert!(ends_run.is_none(), "16 and 15 catch their exceptions");
        self.posts.cuts.push(out.len(), Cut::Flush);
        self.posts.cuts.push(out.len(), Cut::Site(Site::Report));
        Ok(())
    }

    /// `PrintEpilog` (blast_format.cpp:2203-2230): the held report of a `-subject` run, then
    /// the document's end. A run that stops at a failed batch does not call it.
    pub fn epilog(&mut self, out: &mut Vec<u8>) -> Result<()> {
        // A refused held report crashes NCBI before its stream flushed the start.
        if self.has_pending {
            self.release_held()?;
        }
        self.prolog(out);
        // The held report that fails: the end of a stream form follows its message
        // (`CaughtException`, returned after the end); a file form stops here.
        let mut caught = None;
        if self.has_pending {
            self.arrive(None);
            self.has_pending = false;
            let mut pending = std::mem::take(&mut self.pending);
            let made = std::mem::take(&mut self.pending_made);
            self.separator(out);
            match self.pending_failure.take() {
                Some(exception) => match self.failed(made, exception, out.len()) {
                    Err(error) if error.is::<crate::report::blast_xml::CaughtException>() => {
                        caught = Some(error)
                    }
                    result => result?,
                },
                None => self.write(&mut pending, made, out)?,
            }
            // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:775-777
            // No `catch`: the held report's exception, or its side file's failed write, leaves
            // `PrintEpilog` before the document's end (the master file stays empty).
            if self.posts.ends_run.is_some() || self.posts.failed.is_some() {
                return Ok(());
            }
        }
        // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2203-2230
        // The held report's post comes before the document's end (`DocumentPosts::caught_at`).
        if caught.is_some() {
            self.posts.caught_at = Some(out.len());
        }
        match self.kind {
            Xml2Kind::Single16 => out.extend_from_slice(TAIL16),
            Xml2Kind::Single15 => out.extend_from_slice(TAIL15),
            Xml2Kind::Files14 => {
                out.extend_from_slice(MASTER14_HEAD);
                for n in 1..=self.written {
                    out.extend_from_slice(b"\t<xi:include href=\"");
                    out.extend_from_slice(&self.files.listed(n));
                    out.extend_from_slice(b"\"/>\n");
                }
                out.extend_from_slice(b"</BlastXML2>\n");
            }
            Xml2Kind::Files13 => {
                // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2447-2457
                // The master ends without an end of line.
                out.extend_from_slice(b"{\n\t\"BlastJSON\": [\n");
                for n in 1..=self.written {
                    out.extend_from_slice(b"\t\t{\"File\": \"");
                    out.extend_from_slice(&self.files.listed(n));
                    out.extend_from_slice(b"\" }");
                    if n != self.written {
                        out.push(b',');
                    }
                    out.push(b'\n');
                }
                out.extend_from_slice(b"\t]\n}");
            }
        }
        match caught {
            Some(error) => Err(error),
            None => Ok(()),
        }
    }
}

/// Puts the report `report` after the bytes of the output `out` and leaves `report` empty. Where
/// the output holds more bytes than the report, the report is copied after them; else the
/// report's own buffer becomes the output, with the output's bytes copied in front of the
/// report's, which move within their buffer (where the output holds none, nothing is copied or
/// moved), so no second buffer of the report is made, and `report` keeps the output's buffer. A
/// report written whole (`Xml2Document::write`: a held one) mostly holds more bytes than its
/// output holds before it (the document's start, outfmt 15's separator).
fn take_report(out: &mut Vec<u8>, report: &mut Vec<u8>) {
    if out.len() > report.len() {
        out.extend_from_slice(report);
        report.clear();
        return;
    }
    let (before, len) = (out.len(), report.len());
    if before > 0 {
        report.resize(before + len, 0);
        report.copy_within(..len, before);
        report[..before].copy_from_slice(out);
    }
    out.clear();
    std::mem::swap(out, report);
}
