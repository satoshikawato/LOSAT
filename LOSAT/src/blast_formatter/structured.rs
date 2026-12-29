//! blast_formatter's structured reports (`-outfmt 5, 13, 14, 15, 16`) across all objects of a
//! BLAST archive: NCBI's `CBlastFormat` loop in `blast_formatter.cpp:452-491`, driving the search
//! programs' existing writers (`report::blast_xml::BlastXmlWriter` and
//! `report::blast_xml2::Xml2Writer`) through one archive adapter.
//!
//! One document spans the entire archive (N1-N3): object 1 decides the options, matrix, hit list
//! size, database or `-subject` Bioseqs, and formatting warnings; later search objects format
//! inside the open document, Error objects after object 1 emit one empty query report per query of
//! the previous request with zero statistics, and a read failure or trailing garbage ends without
//! closing the document.

use std::borrow::Cow;
use std::collections::BTreeSet;
use std::io;
use std::ops::Range;
use std::path::Path;
use std::sync::Arc;

use anyhow::Result;

use super::archive::{
    cerr_line, check_queries, invalid_archive, is_serial_exception, post_line, prune_seqalign_len,
    psi_round, stop_error, Output,
};
use super::formatter_options::FormatterOptions;
use super::pairwise::{covered_program, UNCOVERED_PROGRAM};
use super::refusals::{Refusal, STRUCTURED_FORMATS};
use super::search_program::{formatter_program, program_type};
use super::tabular::{
    asks_no_server, hit_alternatives, object_queries, prefetch_object, prefetches, row_keys,
    scope_index, shown_of, BioseqKey, DeflinesField, LetterCache, LetterEnd, MadeMaps, MetIds,
    ObjectInputs, QueryEntry, QueryIds, QueryLookups, ScopeBioseqs, ScopeInputs, Shown,
    SubjectRead, SubjectSource, Subjects,
};
use super::PROGRAM;
use crate::algorithm::common::database::{
    database_error, pairwise_database, prefetch_messages, prefetch_warning_of,
    read_reported_taxonomy, HitLookups, ReportedHeader, TaxdbNotes, TaxdbPrinter, TaxdbRun,
    TaxdbSetting,
};
use crate::blastinput::app::{prefetch_seqs_limit, FormatChoice, ReportFormat};
use crate::blastinput::fasta_reader::believed::BelievedIds;
use crate::blastinput::ncbi_environment::ApplicationSettings;
use crate::common::GapEditOp;
use crate::core::subject_pos::{query_one_based, AlignRow, SubjectLengths, SubjectPos};
use crate::ncbi_app::Diag;
use crate::report::archive::bioseq::SeqLocStrand;
use crate::report::archive::read::options::{BuiltOptions, EProgram};
use crate::report::archive::read::queries::RenderError;
use crate::report::archive::read::request::{Bioseq, Queries, Subject};
use crate::report::archive::read::results::{MaskRange, Results};
use crate::report::blast_xml::hsp::translation_frame;
use crate::report::blast_xml::matrix::{unsupported_score_matrix, FormattingMatrix};
use crate::report::blast_xml::records::{
    HitTaxonomy, QueryMask, ResultSet, XmlHit, XmlHsp, XmlQuery, XmlRun, XmlStats,
};
use crate::report::blast_xml::subjects::SubjectNames;
use crate::report::blast_xml::writer::{
    caught_post, BlastXmlWriter, DocumentPosts, HitSink, StructuredXml,
};
use crate::report::blast_xml::{
    CaughtException, REFERENCE_COMP_BASED_STATS, REFERENCE_DELTA_BLAST, REFERENCE_GAPPED_BLAST,
    REFERENCE_MEGABLAST, REFERENCE_PHI_BLAST,
};
use crate::report::blast_xml2::framing::{RunSideFiles, Xml2Kind};
use crate::report::blast_xml2::{subject_name, Xml2Run, Xml2Target, Xml2Writer};
use crate::report::pairwise::Ancillary;
use crate::report::query_anchored::aln_vec::{AlnMap, MapBuffers};
use crate::report::query_warnings::{HitPosts, PartCarry};
use crate::report::record::ProgramType;
use crate::report::serial::asn_types::read::SeqIdsRead;
use crate::report::serial::asn_types::table::member;
use crate::report::serial::asn_types::view::V;
use crate::report::serial::seqalign::Strand;
use crate::report::serial::seqalign_read::{read_set, PairDenseg, ReadAlign, ReadStop};
use crate::report::tabular_seqalign::GeneticCodes;
use crate::report::tabular_seqalign::{pair_denseg, row_extent};
use crate::seqdb::{SeqDb, SeqType};
use crate::seqid::defline_set::{compare, MatchIndex, Sic};
use crate::seqid::mask_handle::PrintedAlternatives;
use crate::seqid::ParsedSeqId;

/// Whether `outfmt` is one of the structured XML / JSON formats (5, 13, 14, 15, 16) that span
/// the whole archive as one document.
// NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:470-475
pub(super) fn is_structured(outfmt: i32) -> bool {
    ReportFormat::from_number(outfmt)
        .is_some_and(|format| format == ReportFormat::Xml || Xml2Kind::of(format).is_some())
}

/// Refusal helper for forms not yet covered by structured formats.
fn refused(what: &str) -> anyhow::Error {
    super::tabular::refused_in(STRUCTURED_FORMATS, what)
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:710-719
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2366-2372, 2394-2413
/// The query that the report shows for each result (`tabular::shown_of`), refused where no
/// query's Seq-id matches a result's (a query Bioseq whose best id is not its first id and is no
/// query's first id, as ids `lcl|x` and `gb|AB000011.1|`): NCBI's report takes no query there and
/// NCBI BLAST+ 2.17.0 exits 139 (SIGSEGV), or with a `-db` archive exits 255 at 13 and 14 and at
/// 15 and 16 writes an error and the other results only, so the report has no result to copy
/// (PD-LOSAT-NCBI-DEFECTS #1958, rule 3; rows `l2q_p5n_*`). Asked for object 1 before the prolog
/// (`Document::open`) and for each object before its first byte (`Document::object`).
fn shown_or_refused(shown: Vec<Option<usize>>) -> Result<Vec<usize>> {
    shown
        .into_iter()
        .map(|s| {
            s.ok_or_else(|| refused("a query Bioseq whose best Seq-id is no query's first Seq-id"))
        })
        .collect()
}

/// The Bioseq of a query that is a subject (`SubjectSource::Query`): NCBI's scope finds a query
/// for a subject id only among the request's Bioseqs (`ScopeBioseqs::queries_holding`).
fn query_bioseq<'r>(query: &QueryEntry<'r>) -> Bioseq<'r> {
    query
        .bioseq()
        .expect("a subject that is a query is a Bioseq of the request")
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml_format.cpp:745-764
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:768-778
/// How the reads of an HSP's letters end its report: NCBI's exception, which the XML report
/// catches (`CaughtException`: no `try` around the HSP's `CAlnVec` reads), or LOSAT's refusal.
fn letter_failure(end: LetterEnd) -> anyhow::Error {
    match end {
        LetterEnd::Refusal(error) => error,
        LetterEnd::Exception(exception) => CaughtException(exception).into(),
    }
}

/// Refusal / stop mapping for a Seq-align read failure.
fn read_stop(stop: ReadStop) -> anyhow::Error {
    match stop {
        ReadStop::Stop(stop) => stop_error(stop),
        ReadStop::Unsupported(what) => refused(what),
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml_format.cpp:170-180, 745-764
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:158-168, 749-765
/// A Seq-align read made inside a query's report (`CreateDensegFromStdseg` of an HSP): NCBI's
/// exception is the report's, which BLAST XML and the XML2 and JSON streams catch and 13 and 14
/// do not (`CaughtException`); other ends as `read_stop`.
fn caught_read_stop(stop: ReadStop) -> anyhow::Error {
    match stop {
        ReadStop::Stop(crate::report::archive::read::Stop::Exception(exception)) => {
            CaughtException(exception).into()
        }
        other => read_stop(other),
    }
}

/// The underlying structured writer of one open archive document.
enum DocWriter {
    Xml5(Box<BlastXmlWriter>),
    Xml2(Box<Xml2Writer<RunSideFiles>>),
}

impl DocWriter {
    fn is_xml2(&self) -> bool {
        matches!(self, DocWriter::Xml2(_))
    }

    fn holds_back(&self) -> bool {
        match self {
            DocWriter::Xml5(_) => false,
            DocWriter::Xml2(writer) => writer.holds_back(),
        }
    }

    fn start(&mut self, run: Option<&XmlRun<'_>>, out: &mut Vec<u8>) -> Result<()> {
        match self {
            DocWriter::Xml5(writer) => writer.start(run, out),
            DocWriter::Xml2(writer) => writer.start(run, out),
        }
    }

    fn query<H>(
        &mut self,
        run: &XmlRun<'_>,
        query: &XmlQuery<'_>,
        out: &mut Vec<u8>,
        hits: H,
    ) -> Result<()>
    where
        H: FnOnce(&mut HitSink<'_>) -> Result<()>,
    {
        match self {
            DocWriter::Xml5(writer) => writer.query(run, query, out, hits),
            DocWriter::Xml2(writer) => writer.query(run, query, out, hits),
        }
    }

    fn finish(&mut self, out: &mut Vec<u8>) -> Result<()> {
        match self {
            DocWriter::Xml5(writer) => writer.finish(out),
            DocWriter::Xml2(writer) => writer.finish(out),
        }
    }

    fn unwritten(&mut self, out: &mut Vec<u8>) -> Result<()> {
        match self {
            DocWriter::Xml5(_) => Ok(()),
            DocWriter::Xml2(writer) => writer.unwritten(out, false),
        }
    }

    fn take_posts(&mut self) -> DocumentPosts {
        match self {
            DocWriter::Xml5(writer) => writer.take_posts(),
            DocWriter::Xml2(writer) => writer.take_posts(),
        }
    }

    fn caught(&self, written: Result<()>) -> Result<Option<Vec<u8>>> {
        match self {
            DocWriter::Xml5(writer) => caught_post(written, writer.as_ref(), ""),
            DocWriter::Xml2(writer) => caught_post(written, writer.as_ref(), ""),
        }
    }
}

/// Summary of one query of the previous search request, kept for formatting Error objects that
/// follow a search object (D3: `m_Queries` is unchanged across an Error object).
struct StaleQuery {
    id: Vec<u8>,
    title: Vec<u8>,
    fasta_id: Vec<u8>,
    len: i32,
    seq_id: Option<ParsedSeqId>,
    /// The results' query id (`ends_held`, [`StaleQuery::result_id`]) where it is another id than
    /// `seq_id`; `None` where it is the same id as `seq_id` (the same object, as a query Bioseq
    /// shown for its own result, or an id equal to it in every field, as a location's id that is
    /// its Bioseq's best id: every reader reads the two alike) or the query has none (`seq_id`
    /// stands for it). Boxed: the field of a query without one is a pointer's width.
    result_id: Option<Box<ParsedSeqId>>,
}

impl StaleQuery {
    /// A query's summary whose results' query id is `result_id`: kept only where it is another id
    /// than `seq_id` (the field's rule).
    fn new(identity: QueryIdentity<'_>, len: i32, result_id: Option<&ParsedSeqId>) -> Self {
        let (id, title, fasta_id, seq_id) = identity;
        let result_id = result_id
            .filter(|&id| !seq_id.is_some_and(|best| std::ptr::eq(best, id) || best == id))
            .map(|id| Box::new(id.clone()));
        Self {
            id,
            title,
            fasta_id,
            len,
            seq_id: seq_id.cloned(),
            result_id,
        }
    }

    /// The results' query id (`ends_held`).
    fn result_id(&self) -> Option<&ParsedSeqId> {
        self.result_id.as_deref().or(self.seq_id.as_ref())
    }
}

/// One `Hit` of an XML2/JSON report, made before the report writes any of it (`HspMaker::fill_hits`):
/// a query's own report, or one held (`m_AccumulatedResults`).
struct HeldHit<'n> {
    names: Cow<'n, SubjectNames>,
    slen: SubjectPos,
    /// The range of its HSPs in its query's `HitData::hsps`.
    hsps: Range<usize>,
    /// The exception that the HSP after `hsps` raised (`CaughtException`), raised again where
    /// the report writes that HSP; the query's later hits are not made.
    thrown: Option<crate::ncbi_exception::NcbiException>,
    /// The lines of the OID list's build at the object's first load of a subject (`first_load`
    /// of `Document::object`), posted before `tax_note`.
    load_lines: Vec<u8>,
    tax_note: Vec<u8>,
}

impl HeldHit<'_> {
    /// The `Hit` kept past its object (a held report's).
    fn into_owned(self) -> HeldHit<'static> {
        HeldHit {
            names: Cow::Owned(self.names.into_owned()),
            slen: self.slen,
            hsps: self.hsps,
            thrown: self.thrown,
            load_lines: self.load_lines,
            tax_note: self.tax_note,
        }
    }

    /// Whether NCBI's making of the `Hit` throws (`CaughtException`): its subject's lookup
    /// (`SubjectNames::lookup_throws`) or the letters of one of its HSPs (`thrown`). The report
    /// ends there (`HspMaker::fill_hits`).
    fn throws(&self) -> bool {
        self.thrown.is_some() || self.names.lookup_throws.is_some()
    }
}

/// What the `Hit`s of one query's report hold (`HspMaker::fill_hits`), in three buffers for all of
/// them: no buffer of its own per `Hit` or per row. A report written at once (`write_held`) hands
/// them back emptied (`Document::hit_data`), so that the next query's `Hit`s reuse them.
#[derive(Default)]
struct HitData {
    hsps: Vec<OwnedHsp>,
    /// The edit operations of the HSPs (`OwnedHsp::ops`).
    ops: Vec<GapEditOp>,
    /// The letters of the HSPs' rows (`OwnedHsp::qrow`, `OwnedHsp::srow`).
    rows: Vec<u8>,
}

impl HitData {
    /// The buffers emptied, their room kept.
    fn cleared(mut self) -> Self {
        self.hsps.clear();
        self.ops.clear();
        self.rows.clear();
        self
    }
}

/// One iteration or `-subject` search of an XML2/JSON query: buffered for the currently held
/// query so `CScope::AddScope` conflicts from subsequent iterations of the same query are
/// evaluated at NCBI's flush point (`x_PrintXML2Report` / `PrintEpilog`), or, where it is not
/// held, written at once with the query's names borrowed.
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2358-2403
// NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:482-487
struct HeldIter<'n> {
    /// The query's ids and title: owned by an iteration held for a later flush (`held_iters`),
    /// borrowed from the object's query (`stale_queries`) by one written at once.
    seq_id: Option<Cow<'n, ParsedSeqId>>,
    /// The results' query id (`ends_held`, `StaleQuery::result_id`), owned or borrowed as
    /// `seq_id`.
    result_id: Option<Cow<'n, ParsedSeqId>>,
    id: Cow<'n, [u8]>,
    title: Cow<'n, [u8]>,
    fasta_id: Cow<'n, [u8]>,
    len: i32,
    stats: XmlStats,
    masks: Vec<QueryMask>,
    result: ResultSet,
    hits: Vec<HeldHit<'n>>,
    /// The HSPs and rows of `hits`.
    data: HitData,
}

/// Static parameters captured from object 1 that stay fixed for every object of the archive
/// document (D1, D2).
struct DocHead {
    program: EProgram,
    program_name: &'static str,
    version: String,
    reference: &'static str,
    nucleotide: bool,
    protein_subjects: bool,
    db_name: Vec<u8>,
    db_num: i64,
    db_len: i64,
    db_len_overflow: bool,
    /// `XmlRun::db_lines`: what NCBI's report data reads of the database's names again for each
    /// query writes to the diagnostics (`PairwiseDatabase::reopen_cerr`).
    db_lines: Vec<Vec<u8>>,
    choice: FormatChoice,
    hitlist: u32,
    believe: bool,
    /// Owned `-subject` Bioseqs from object 1 (used for every later object of a `-subject` archive).
    subjects: Option<Subject>,
    /// Owned database name & residue type from object 1 (if database search).
    database_key: Option<(Vec<u8>, bool)>,
    /// Options snapshot from object 1 (matrix name may be updated by RPS `GetResultSet`).
    formatter: FormatterOptions,
    /// Current `GetMatrixName()` string (for `XmlRun::matrix` and `positives`).
    matrix_name: Option<String>,
    positives: Option<FormattingMatrix>,
    /// A protein program's matrix name that NCBI's XML report data does not find
    /// (`report_data`).
    matrix_unknown: bool,
}

impl DocHead {
    fn xml_run(&self) -> XmlRun<'_> {
        XmlRun {
            program: self.program_name,
            app: "",
            version: &self.version,
            reference: self.reference,
            db_name: &self.db_name,
            matrix: self.matrix_name.as_deref(),
            expect: self.formatter.expect,
            gap_open: self.formatter.gap_open,
            gap_extend: self.formatter.gap_extend,
            reward_penalty: Some((self.formatter.reward, self.formatter.penalty)),
            filter: &self.formatter.filter_string,
            pattern: self.formatter.phi_pattern.as_deref(),
            db_num: self.db_num,
            db_len: self.db_len,
            db_len_overflow: self.db_len_overflow,
            db_lines: &self.db_lines,
            positives: self.positives.as_ref(),
        }
    }

    fn update_matrix(&mut self, matrix: &[u8]) {
        let name = String::from_utf8_lossy(matrix).into_owned();
        if self.matrix_name.as_deref() == Some(name.as_str()) {
            return;
        }
        (self.positives, self.matrix_unknown) = formatting_matrix(Some(&name), self.nucleotide);
        self.matrix_name = Some(name);
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/format/data4xmlformat.cpp:185-218
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2362-2392
    /// NCBI makes a query's report data where it writes the query's report (BLAST XML, and the
    /// XML2 and JSON documents that are not held), or where it writes the held reports
    /// (`flush_held_iters`): a matrix name that the data does not find by `strcmp` stops the run
    /// there (`unsupported_score_matrix`), after what the run wrote before it (the XML2 and JSON
    /// headers of `PrintProlog`); `blast_xml::matrix::XmlMatrixFailure` of the search programs.
    fn report_data(&self) -> Result<()> {
        if self.matrix_unknown {
            return Err(unsupported_score_matrix());
        }
        Ok(())
    }
}

/// The formatting matrix of a protein program's matrix `name` (`FormattingMatrix`), and whether
/// NCBI's XML report data does not find it (`DocHead::report_data`).
fn formatting_matrix(name: Option<&str>, nucleotide: bool) -> (Option<FormattingMatrix>, bool) {
    match name {
        Some(name) if !nucleotide => {
            let matrix = FormattingMatrix::new(name);
            let unknown = matrix.is_none();
            (matrix, unknown)
        }
        _ => (None, false),
    }
}

/// One open structured document spanning all archive objects (outfmt 5, 13, 14, 15, 16).
// NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:452-491
pub(super) struct Document {
    writer: DocWriter,
    head: DocHead,
    stale_queries: Vec<StaleQuery>,
    /// Owned queries of object 1 for XML2/JSON (`CScope` priority 1: beats later `AddScope`
    /// child scopes at priority 9; `blast_formatter.cpp:482-487`, `scope_impl.cpp:206-216`).
    obj1_queries: Option<Queries>,
    /// Object 1's queries at `-outfmt 5`, for the type of a printed Seq-id alone (`MetIds`): its
    /// objects have a `CScope` each, but NCBI's one `CBlastFormat` of the document holds the first
    /// one, so the handles of its queries live to the document's end (`blast_format.cpp:100`).
    obj1_met: Option<Queries>,
    /// The Seq-ids of XML2/JSON's cumulative `CScope` of the queries (`QueryScope`).
    scope_ids: ScopeIds,
    /// Iterations / `-subject` searches of the currently held XML2/JSON query (`holds_back()`).
    held_iters: Vec<HeldIter<'static>>,
    buf: Vec<u8>,
    /// The buffers of the `Hit`s of the query written now (`HitData`), kept from query to query.
    hit_data: HitData,
}

/// What `Document::open` asked of object 1's query Bioseqs (a request's Bioseqs; none for the
/// queries of a `seq-loc-list`, whose sequences each object finds), for object 1's
/// `Document::object` (the same request Bioseqs at the same places: no earlier object's scope
/// resolves them): each one's ids (`QueryEntry::request_bioseq_ids`), which its scope finds
/// (`ScopeBioseqs::with_query_ids`), and the query that the report shows for each result
/// (`shown_or_refused`, before the prolog).
pub(super) struct Obj1Queries<'q> {
    ids: Vec<QueryIds<'q>>,
    shown: Vec<usize>,
}

/// Inputs to open a structured document at object 1.
pub(super) struct OpenArgs<'a> {
    pub(super) options: &'a BuiltOptions,
    pub(super) formatter: &'a FormatterOptions,
    pub(super) choice: &'a FormatChoice,
    pub(super) queries: &'a Queries,
    pub(super) hitlist: u32,
    pub(super) believe: bool,
    pub(super) out_path: &'a Path,
    pub(super) database: Option<(&'a [u8], bool, &'a SeqDb)>,
    pub(super) subjects: Option<Subject>,
    pub(super) side_file_sink: Option<crate::report::blast_xml2::SideFileSink>,
}

/// Per-object inputs when formatting an object into an already-open `Document`: the run's, and
/// the object's queries, service and results, with the result sets, Seq-aligns and masks read
/// from them.
pub(super) struct ObjectArgs<'a> {
    pub(super) queries: &'a Queries,
    pub(super) service: &'a [u8],
    pub(super) results: &'a Results,
    pub(super) sets: &'a [Range<usize>],
    pub(super) alignments: &'a [V<'a>],
    pub(super) masks: &'a [Vec<MaskRange<'a>>],
    pub(super) settings: &'a ApplicationSettings,
    pub(super) options: &'a BuiltOptions,
    pub(super) database: Option<&'a SeqDb>,
    pub(super) taxdb: &'a TaxdbRun,
    /// What the archive's earlier objects left in NCBI's database loaders
    /// (`tabular::ObjectInputs::loaders`).
    pub(super) loaders: &'a super::tabular::LoaderRun,
    pub(super) iteration: std::result::Result<Option<u32>, ()>,
    /// The run's index of outfmt 7's subjects (`tabular::ObjectInputs::subject_index`), which the
    /// scope's inputs carry.
    pub(super) subject_index: &'a std::cell::Cell<u32>,
    /// What the reader saw of the object's Seq-ids (`tabular::ObjectInputs::seq_ids`).
    pub(super) seq_ids: SeqIdsRead,
}

/// Publication reference string by BLAST task (`s_GetBlastPublication`).
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml_format.cpp:653-671
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:637-654
fn xml_reference(program: EProgram, xml2: bool) -> &'static str {
    match program {
        EProgram::Megablast => REFERENCE_MEGABLAST,
        EProgram::Mapper if !xml2 => REFERENCE_MEGABLAST,
        EProgram::PhiBlastp | EProgram::PhiBlastn => REFERENCE_PHI_BLAST,
        EProgram::PsiBlast => REFERENCE_COMP_BASED_STATS,
        EProgram::DeltaBlast => REFERENCE_DELTA_BLAST,
        _ => REFERENCE_GAPPED_BLAST,
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/data4xml2format.cpp:174-185
// NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:236-246
/// XML2 `Target::subjects` strings from object 1's `-subject` Bioseqs: the `subject_name` of the
/// id of each Bioseq's Seq-loc, the `BestRank` best of its ids (`s_ConvertSubjects2TSeqLocVector`;
/// `check_subjects` refused a Bioseq without one).
fn xml2_subject_names(subject: &Subject) -> Arc<[String]> {
    let names: Vec<String> = subject
        .bioseqs()
        .into_iter()
        .map(|bioseq| bioseq.best_id().map_or_else(String::new, subject_name))
        .collect();
    Arc::from(names)
}

/// `CAlignFormatUtil::GetSeqIdString` believing local ids of a Bioseq with the ids `ids`:
/// `WorstRank` best id as `GetBareId`.
// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:623-666
fn seq_id_string<'a>(ids: impl IntoIterator<Item = &'a ParsedSeqId>) -> String {
    let mut out = Vec::new();
    crate::seqid::label::seq_id_string(ids, &mut out);
    String::from_utf8_lossy(&out).into_owned()
}

/// Query ID and generated title for XML5 / XML2 (`GenerateDefline` of the whole query Bioseq,
/// `tabular::bioseq_titles`, + `GetSeqIdString`).
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml_format.cpp:552-566
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:585-596
fn xml_query_identity(bioseq: Bioseq<'_>) -> Result<(Vec<u8>, Vec<u8>)> {
    let ids: Vec<_> = bioseq.ids().cloned().collect();
    let titles = super::tabular::bioseq_titles(bioseq, &ids)
        .map_err(|what| refused(&format!("a query Bioseq {what}")))?;
    match titles.into_title(false) {
        Ok(defline) => {
            if defline.reads_past_end {
                return Err(crate::report::blast_xml::names::Refusal::ReadsPastEnd
                    .error(PROGRAM, "a query title"));
            }
            Ok((seq_id_string(&ids).into_bytes(), defline.text))
        }
        Err(_) => {
            let mut fallback = Vec::new();
            if let Some(best) = bioseq.best_id() {
                crate::seqid::label::fasta(best, &mut fallback);
            }
            Ok((fallback, Vec::new()))
        }
    }
}

/// A query's XML id, title, the FASTA form of its best id and that id (`located_identity`).
type QueryIdentity<'q> = (Vec<u8>, Vec<u8>, Vec<u8>, Option<&'q ParsedSeqId>);

/// The XML query id and title (`xml_query_identity`), the FASTA form of the best id and that id
/// of the query `query`: of its Bioseq (a query Bioseq, the `-subject` Bioseq of a location), of
/// the Bioseq that the database's loader makes for a location (the ids and title of its
/// definition line, `ParsedSubject::bioseq_title`), or for a location of a local id that no place
/// holds the id in FASTA form and no title (`GetSeqIdString` and `GenerateDefline` of the null
/// Bioseq handle are not reached: NCBI's report catches their throw; probe rows `l5_loc_lcl_c_*`
/// of line RG-F3 item 5L).
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml_format.cpp:552-566
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:585-596
fn located_identity<'q>(query: &'q QueryEntry<'_>, protein: bool) -> Result<QueryIdentity<'q>> {
    let fasta_of = |best: Option<&ParsedSeqId>| {
        let mut fasta_id = Vec::new();
        if let Some(best) = best {
            crate::seqid::label::fasta(best, &mut fasta_id);
        }
        fasta_id
    };
    if let Some(bioseq) = query.bioseq() {
        let (id, title) = xml_query_identity(bioseq)?;
        let best = bioseq.best_id();
        return Ok((id, title, fasta_of(best), best));
    }
    let best = crate::seqid::rank::find_best(query.scope_ids(), crate::seqid::rank::text_score);
    let fasta_id = fasta_of(best);
    let seq_id = best;
    let Some((_, subject)) = query.database_sequence() else {
        return Ok((fasta_id.clone(), Vec::new(), fasta_id, seq_id));
    };
    match subject.bioseq_title(protein, false) {
        Ok(defline) if defline.reads_past_end => {
            Err(crate::report::blast_xml::names::Refusal::ReadsPastEnd
                .error(PROGRAM, "a query title"))
        }
        Ok(defline) => Ok((
            seq_id_string(query.scope_ids()).into_bytes(),
            defline.text,
            fasta_id,
            seq_id,
        )),
        Err(_) => Ok((fasta_id.clone(), Vec::new(), fasta_id, seq_id)),
    }
}

// NCBI reference (598d8ae6): c++/src/objmgr/util/seq_loc_util.cpp:71-85
/// `sequence::GetLength` of the query location `loc` (a whole sequence or an interval,
/// `check_queries`) whose sequence NCBI's scope gives as `block`, as the report's `int`: an
/// interval's to less its from plus one, a whole sequence's length (`kInvalidSeqPos` for a local
/// id that no place holds, `QueryEntry::unresolved`).
fn location_length(loc: V<'_>, block: &QueryEntry<'_>) -> i32 {
    let length = match loc.choice() {
        ("int", int) => {
            let at = |m| int.field(m).int();
            at(member::seq_interval::TO)
                .wrapping_sub(at(member::seq_interval::FROM))
                .wrapping_add(1)
        }
        _ => block.length,
    };
    // NCBI's `TSeqPos` (32 bits, wrapping) as the report's `int`.
    length as i32
}

impl Document {
    /// Opens a structured document on object 1: validates refusals, writes `PrintProlog`, and
    /// prepares the writer for object 1 and all subsequent objects. Returns with it what it asked
    /// of object 1's query Bioseqs, for object 1's `object`.
    // NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:402-431
    pub(super) fn open<'q>(
        args: OpenArgs<'q>,
        output: &mut Output<'_>,
        diag: &mut Diag,
    ) -> Result<(Self, Option<Obj1Queries<'q>>)> {
        let program = args.options.program;
        // The programs of the pairwise formats.
        if !covered_program(program) {
            return Err(refused(UNCOVERED_PROGRAM));
        }
        // Check object 1's queries before `PrintProlog` so that their errors leave no partial
        // prolog on stdout: `check_queries` (NCBI's errors of a location other than a whole
        // sequence or an interval and of a PSSM without one query; a Bioseq without an id,
        // refused).
        // NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:397-432
        check_queries(args.queries)?;
        // A result of object 1 that shows no query (`shown_or_refused`), before the prolog: its
        // queries are the request's Bioseqs (no earlier object's scope resolves them), kept for
        // object 1's `object`.
        let obj1 = if matches!(args.queries, Queries::SeqLocList(_)) {
            None
        } else {
            let ids: Vec<QueryIds<'q>> = args
                .queries
                .bioseqs()
                .into_iter()
                .map(QueryEntry::request_bioseq_ids)
                .collect();
            let shown = shown_or_refused(shown_of(&ids))?;
            Some(Obj1Queries { ids, shown })
        };
        // Check `PRE_FETCH_SEQS_LIMIT=INT_MAX` before writing any prolog byte; non-numeric values
        // are checked after `PrintProlog` (D14).
        if matches!(prefetch_seqs_limit(), Ok(Some(i32::MAX))) {
            return Err(Refusal::Prefetch(args.choice.number).into());
        }
        let ptype = program_type(program);
        let nucleotide = ptype.blastn;
        let protein_subjects = !ptype.subject_nucleotide;
        let prog_name = formatter_program(program);
        let version = format!(
            "{} {}",
            prog_name.to_ascii_uppercase(),
            crate::wording::report_version!()
        );
        let report_format =
            ReportFormat::from_number(args.choice.number).expect("checked by is_structured");
        let xml2_kind = Xml2Kind::of(report_format);
        let reference = xml_reference(program, xml2_kind.is_some());

        let (db_name, db_num, db_len, db_len_overflow, db_lines, database_key) = match args.database
        {
            Some((name, protein, db)) => {
                let info = pairwise_database(db);
                (
                    name.to_vec(),
                    info.num_sequences,
                    info.total_letters,
                    info.total_letters_overflow,
                    info.reopen_cerr,
                    Some((name.to_vec(), protein)),
                )
            }
            None => (Vec::new(), 0, 0, false, Vec::new(), None),
        };
        let matrix_name = args
            .formatter
            .matrix_name
            .as_deref()
            .map(|m| String::from_utf8_lossy(m).into_owned());
        let (positives, matrix_unknown) = formatting_matrix(matrix_name.as_deref(), nucleotide);

        let mut writer = match xml2_kind {
            None => DocWriter::Xml5(Box::new(BlastXmlWriter::new(0))),
            Some(kind) => {
                let (target, subject_names) = match &args.subjects {
                    Some(subject) => {
                        let names = xml2_subject_names(subject);
                        (Xml2Target::Subjects(names.len()), Some(names))
                    }
                    None => (Xml2Target::Database, None),
                };
                // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_options_cxx.cpp:862-872
                let xml2_program_type = match program {
                    EProgram::PsiBlast | EProgram::DeltaBlast => Some(ProgramType::PsiBlast),
                    EProgram::PsiTblastn => Some(ProgramType::PsiTblastn),
                    _ => None,
                };
                // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:549-553
                // The report data's genetic codes that are not 0 (`report_genetic_codes`).
                let [query_gencode, db_gencode] = report_genetic_codes(args.options, true)
                    .numbers
                    .map(|code| (code != 0).then_some(code));
                let params = Xml2Run {
                    target,
                    subject_names,
                    gapped: args.formatter.gapped,
                    cbs: args.formatter.cbs,
                    query_gencode,
                    db_gencode,
                    program_type: xml2_program_type,
                    // NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:398-415
                    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1425-1427
                    // blast_formatter's queries stay in its scope: its loop resets no scope, and
                    // `PrintOneResultSet` resets it only for a remote search (`-rid`, or a
                    // database read from NCBI's servers).
                    query_dropped: false,
                };
                let out_opt = (!args.out_path.as_os_str().is_empty()
                    && args.out_path.as_os_str() != "-")
                    .then_some(args.out_path);
                DocWriter::Xml2(Box::new(Xml2Writer::for_run(
                    kind,
                    params,
                    out_opt,
                    args.side_file_sink.as_ref(),
                )))
            }
        };

        let head = DocHead {
            program,
            program_name: prog_name,
            version,
            reference,
            nucleotide,
            protein_subjects,
            db_name,
            db_num,
            db_len,
            db_len_overflow,
            db_lines,
            choice: args.choice.clone(),
            hitlist: args.hitlist,
            believe: args.believe,
            subjects: args.subjects,
            database_key,
            formatter: args.formatter.clone(),
            matrix_name,
            positives,
            matrix_unknown,
        };

        let mut buf = Vec::new();
        {
            let run = head.xml_run();
            writer.start(Some(&run), &mut buf)?;
        }
        flush_prolog(&buf, output, diag)?;
        buf.clear();

        Ok((
            Document {
                writer,
                head,
                stale_queries: Vec::new(),
                obj1_queries: None,
                obj1_met: None,
                scope_ids: ScopeIds::default(),
                held_iters: Vec::new(),
                buf,
                hit_data: HitData::default(),
            },
            obj1,
        ))
    }

    /// Retains object 1's query Bioseqs for XML2/JSON cumulative `CScope::AddScope` resolution
    /// on objects 2..N; for XML5, which resets `scope` per object, only as ids that were met
    /// before (`obj1_met`).
    // NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:482-487
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:100
    pub(super) fn remember_obj1_queries(&mut self, queries: Queries) {
        if self.writer.is_xml2() {
            self.scope_ids.obj1 = std::cell::OnceCell::new();
            self.obj1_queries = Some(queries);
        } else {
            self.obj1_met = Some(queries);
        }
    }

    /// Database key `(name, protein)` from object 1 if this document is against a database.
    pub(super) fn database_key(&self) -> Option<(&[u8], bool)> {
        self.head
            .database_key
            .as_ref()
            .map(|(name, protein)| (name.as_slice(), *protein))
    }

    /// Formats one search object inside the open document (`blast_formatter.cpp:453-489`); object
    /// 1 with what `open` asked of its query Bioseqs (`obj1`).
    pub(super) fn object(
        &mut self,
        args: &ObjectArgs<'_>,
        obj1: Option<Obj1Queries<'_>>,
        output: &mut Output<'_>,
        diag: &mut Diag,
    ) -> Result<()> {
        let &ObjectArgs {
            queries: request_queries,
            service,
            results,
            sets,
            alignments,
            masks,
            ..
        } = args;
        // NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:397-432
        check_queries(request_queries)?;
        // RPS-BLAST search statistics can set `matrix_name` for this and later objects.
        if let Some(matrix) = results.search_stats(service).matrix {
            self.head.update_matrix(&matrix);
        }

        // Prefetch: runs per object after prolog (`blast_formatter.cpp:455`).
        let prefetch_limit = prefetch_seqs_limit()?;
        if prefetch_limit == Some(i32::MAX) {
            return Err(Refusal::Prefetch(self.head.choice.number).into());
        }

        // XML2/JSON objects 2..N add each object's query scope via `CScope::AddScope` at priority
        // 9 before `PrintOneResultSet` (`blast_formatter.cpp:486`, `scope_impl.cpp:206-216`).
        if self.obj1_queries.is_some() {
            record_added_queries(&mut self.scope_ids.added_counts, request_queries);
        }
        let query_scope = QueryScope::new(self.obj1_queries.as_ref(), &self.scope_ids);
        let is_xml2 = self.writer.is_xml2();
        let subject_bioseqs = self
            .head
            .subjects
            .as_ref()
            .map(Subject::bioseqs)
            .unwrap_or_default();
        // The scope index of the `-subject` Bioseqs, made once for the query locations' lookups
        // (`object_queries`) and the scope's (`ScopeBioseqs::with_query_ids`).
        let subject_ids = scope_index(&subject_bioseqs, |_, _, _| {});
        let inputs = ObjectInputs {
            settings: args.settings,
            options: args.options,
            believe: self.head.believe,
            choice: &self.head.choice,
            formatter: &self.head.formatter,
            matrix_name: self.head.matrix_name.as_deref().map(str::as_bytes),
            hitlist: self.head.hitlist,
            database: args.database.map(|db| (self.head.db_name.as_slice(), db)),
            taxdb: args.taxdb,
            loaders: args.loaders,
            iteration: args.iteration,
            subject_index: args.subject_index,
            seq_ids: args.seq_ids,
            seq_loc_list: matches!(request_queries, Queries::SeqLocList(_)),
        };
        // NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:180-221
        // The queries of a `seq-loc-list` are the sequences that NCBI's scope gives for their
        // locations (`object_queries`, the one lookup of the pairwise and tabular formats);
        // query Bioseqs are the request's. With them, whether a query can have located ids, which
        // alone `load_names` walks: a `seq-loc-list`'s, or object 1's that a later object's query
        // Bioseqs are (`QueryEntry::kept`).
        let (queries, locations): (Vec<QueryEntry<'_>>, bool) = if inputs.seq_loc_list {
            let queries = object_queries(
                &inputs,
                request_queries,
                &subject_bioseqs,
                &subject_ids,
                STRUCTURED_FORMATS,
            )?;
            (queries, true)
        } else {
            // NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:149-166
            // NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:1115-1126
            // XML2/JSON objects 2..N: the whole sequence of a query Bioseq's first Seq-id, which
            // the scope finds where it found it before: a Seq-id that one of object 1's query
            // locations resolved is that sequence (`ScopeIds::obj1_located`, the location's
            // lookup again): the first of object 1's queries whose scope found it
            // (`QueryEntry::found`) and whose location `compare` finds the same.
            let mut obj1_entries: Option<(Vec<QueryEntry<'_>>, MatchIndex)> = None;
            let bioseqs = request_queries.bioseqs();
            let mut entries = Vec::with_capacity(bioseqs.len());
            for bioseq in bioseqs {
                let kept_id = bioseq
                    .ids()
                    .next()
                    .filter(|id| query_scope.located_in_obj1(id));
                if let (Some(id), Some(obj1)) = (kept_id, self.obj1_queries.as_ref()) {
                    let (located, index) = match &mut obj1_entries {
                        Some(located) => located,
                        None => {
                            let located = object_queries(
                                &inputs,
                                obj1,
                                &subject_bioseqs,
                                &subject_ids,
                                STRUCTURED_FORMATS,
                            )?;
                            // The locations of the queries whose scope found them alone.
                            let mut index = MatchIndex::with_capacity(located.len());
                            for (at, entry) in located.iter().enumerate() {
                                if let Some(loc) = entry.location().filter(|_| entry.found()) {
                                    index.add(loc, at);
                                }
                            }
                            obj1_entries.insert((located, index))
                        }
                    };
                    if let Some(at) = index.first(id, |at| {
                        located[at]
                            .location()
                            .is_some_and(|loc| compare(loc, id) == Sic::Yes)
                    }) {
                        entries.push(located[at].kept());
                        continue;
                    }
                }
                // Priority-1 Bioseq from object 1 beats later priority-9 `AddScope` Bioseqs
                // in XML2/JSON (`blast_formatter.cpp:486`).
                let resolved = if is_xml2 && !query_scope.obj1.is_empty() {
                    bioseq
                        .best_id()
                        .and_then(|id| find_bioseq_by_id(&query_scope, id))
                        .unwrap_or(bioseq)
                } else {
                    bioseq
                };
                entries.push(QueryEntry::new(resolved, self.head.believe));
            }
            (entries, obj1_entries.is_some())
        };
        if sets.len() > queries.len() {
            return Err(refused("a result set without its query Bioseq"));
        }
        // The scope of the queries and the query that the report shows for each result, refused
        // before the object's first byte where none (`shown_or_refused`), of one ask of each
        // query's ids (`QueryEntry::seq_ids`): object 1's query Bioseqs' as `open` asked them
        // (`Obj1Queries`), else as the scope asks them here.
        let load_names = super::tabular::load_names(
            inputs.database.is_some(),
            if locations { queries.as_slice() } else { &[] },
            sets,
            alignments,
            inputs.seq_ids,
        );
        let (mut scope, shown_by_result) = match obj1 {
            Some(Obj1Queries { ids, shown }) => (
                ScopeBioseqs::with_query_ids(
                    &queries,
                    &subject_bioseqs,
                    subject_ids,
                    inputs.loaders,
                    load_names,
                    |at| ids[at],
                ),
                shown,
            ),
            None => {
                let mut asked = Vec::with_capacity(queries.len());
                let scope = ScopeBioseqs::with_query_ids(
                    &queries,
                    &subject_bioseqs,
                    subject_ids,
                    inputs.loaders,
                    load_names,
                    |at| {
                        let ids = queries[at].seq_ids();
                        asked.push(ids);
                        ids
                    },
                );
                (scope, shown_or_refused(shown_of(&asked))?)
            }
        };

        let mut subjects = Subjects::default();
        // The sequence maps that NCBI's scope has made where a `Hit` reads its subject's length
        // (`hit_subject`): the prefetch's, then those of each HSP's rows
        // (`LetterCache::read_rows`).
        let mut made = MadeMaps::new(scope.queries.len(), scope.subjects.len());
        let prefetches = prefetches(&mut scope, prefetch_limit, sets);
        let prefetch = prefetches
            .then(|| {
                prefetch_object(
                    sets,
                    alignments,
                    &mut subjects,
                    &inputs,
                    &scope,
                    Some(&mut made),
                    Shown::Subject,
                )
            })
            .transpose()?
            .unwrap_or_default();
        let prefetched = prefetch.loaded;
        let prefetched_subjects = subjects.sources.len();

        // Build pruned & grouped hits per query and collect all referenced subjects.
        // The Seq-align subject ids that NCBI's scope gets no Bioseq for, in FASTA form: those of
        // an object without a database that no Bioseq of it holds (`ScopeBioseqs::holds_none`;
        // NCBI's offline bytes, also where it asks a server first) and those that a database
        // lacks and NCBI asks no server for (`SubjectSource::NoBioseq`). The `Hit` of each is the
        // `catch`'s (`SubjectNames::of_unloaded`; `of_lookup_throw` where the database's lookup
        // throws on the id, `SubjectSource::load_throws`), named after the object's subjects.
        // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:710-719
        // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2366-2372, 2394-2413
        // Each block's query is the sequence that NCBI's scope gives, at its result set's turn
        // (`QueryLookups::block_query`, after the loads before it), for the location of the query
        // that the report shows for it (`shown_of`): the result set's own
        // Seq-id is not looked up where another query is shown. Each Seq-align's query is the
        // one it gives for the Seq-align's query id (`ScopeBioseqs::row_query`), as in the
        // pairwise and tabular formats, for a query Bioseq's result too: a Seq-align id that an
        // earlier query Bioseq holds as well reads that one's letters (archive `l5_l2_na` of
        // line RG-F3 item L2Q).
        let ungapped = !self.head.formatter.gapped;
        let scope_inputs = ScopeInputs {
            format: STRUCTURED_FORMATS,
            ..inputs.scope()
        };
        let mut lookups = QueryLookups::new();
        let mut blocks: Vec<usize> = Vec::with_capacity(sets.len());
        // The FASTA ids of the hits' subjects that no Bioseq holds, in the order first seen, with
        // the length that XML2 and JSON read of each, or the exception that each load of the
        // subject throws (`SubjectSource::load_throws`), and each one's place among them.
        type LengthRead = std::result::Result<SubjectPos, crate::ncbi_exception::NcbiException>;
        let mut unscoped: Vec<(Vec<u8>, LengthRead)> = Vec::new();
        let mut unscoped_at: rustc_hash::FxHashMap<Vec<u8>, usize> =
            rustc_hash::FxHashMap::default();
        let formats = inputs.formats();
        let unheld = |id: &ParsedSeqId| -> Result<bool> {
            Ok(inputs.database.is_none() && scope.holds_none(id, formats)?)
        };
        let no_bioseq = |subjects: &Subjects<'_>, at: usize| {
            matches!(subjects.sources[at], SubjectSource::NoBioseq(_))
        };
        let mut query_groups: Vec<Vec<HitGroup<'_, HitSubject>>> = Vec::with_capacity(sets.len());
        // The subject id of each Seq-align that the pruning keeps (`None`: `disc`) and whether it
        // starts a new subject there (`prune_seqalign_len`).
        let mut subject_ids: Vec<(Option<&ParsedSeqId>, bool)> = Vec::new();
        for (q, set) in sets.iter().enumerate() {
            if inputs.seq_loc_list {
                let shown = shown_by_result[q];
                blocks.push(lookups.block_query(&scope, shown, &scope_inputs, &mut subjects)?);
            }
            let all = read_set(&alignments[set.clone()], ungapped && !set.is_empty());
            subject_ids.clear();
            let kept = prune_seqalign_len(&all, self.head.hitlist, |id, new_subject| {
                subject_ids.push((id, new_subject));
            })
            .map_err(stop_error)?;
            let mut groups: Vec<HitGroup<'_, HitSubject>> = Vec::new();
            // Whether a hit before ended the query's report: XML2 and JSON leave it at the load of
            // a subject whose lookup throws, and read none of the hits after it.
            let mut left = false;
            let mut prev_id: Option<&ParsedSeqId> = None;
            for (&align, &(sid, new_subject)) in all[..kept].iter().zip(&subject_ids) {
                let Some(sid) = sid else {
                    return Err(refused("a discontinuous (disc) Seq-align"));
                };
                let query_id = align.seq_id(0).map_err(stop_error)?;
                let row = scope.row_query(query_id, &mut lookups, &scope_inputs, &mut subjects)?;
                // Where the hit so far is the Seq-align before alone, the pruning compared the two
                // ids already (`prev_id` is that Seq-align's subject id).
                let same = if groups.last().is_none_or(|group| group.aligns.len() == 1) {
                    !new_subject
                } else {
                    prev_id.is_some_and(|prev| compare(sid, prev) == Sic::Yes)
                };
                if same {
                    if let Some(group) = groups.last_mut() {
                        // A Seq-align whose id matches the hit's first one's without being equal
                        // to it can find another Bioseq, or none, or one where that finds none:
                        // the hit is the first one's, the HSP its own id's, as in the pairwise
                        // report (`PlannedQuery::subject_of`; NCBI BLAST+ 2.17.0, line DBID s7wk
                        // S1, rows `d75_sra1_5`, `d75_sra1r_5`). No id of a hit past the end of
                        // the report (`left`) is looked up.
                        // The archive reader shares one allocation of equal ids that follow
                        // each other (`shared_id`).
                        let equal = |last: &ParsedSeqId| std::ptr::eq(last, sid) || last == sid;
                        if !prev_id.is_some_and(equal) && !left {
                            let first = match group.subject {
                                HitSubject::Source(first) => Some(first),
                                HitSubject::Unscoped(_) => None,
                            };
                            let own = if unheld(sid)? {
                                None
                            } else {
                                let hit = (prev_id.unwrap_or(sid), first);
                                let source = subjects.index_in_hit(
                                    &inputs,
                                    &scope,
                                    sid,
                                    hit,
                                    &mut lookups,
                                )?;
                                Some(source).filter(|&source| !no_bioseq(&subjects, source))
                            };
                            if own != first {
                                group.own.push((group.aligns.len(), own));
                            }
                        }
                        group.aligns.push(align);
                        group.rows.push(row);
                    }
                } else {
                    let source = if unheld(sid)? {
                        None
                    } else if left {
                        Some(subjects.index_unread(&inputs, &scope, sid)?)
                    } else {
                        // The hit's report reads its subject's Bioseq.
                        let source = subjects.index_of(&inputs, &scope, sid)?;
                        inputs.loaders.note_subject_read(
                            &subjects.sources[source],
                            SubjectRead::Extracts(&scope),
                        );
                        left = is_xml2 && subjects.sources[source].load_throws().is_some();
                        Some(source)
                    };
                    let subject = if let Some(source) =
                        source.filter(|&source| !no_bioseq(&subjects, source))
                    {
                        HitSubject::Source(source)
                    } else {
                        let mut fasta_id = Vec::new();
                        crate::seqid::label::fasta(sid, &mut fasta_id);
                        let at = match unscoped_at.get(&fasta_id) {
                            Some(&at) => at,
                            None => {
                                let throws = source
                                    .and_then(|at| subjects.sources[at].load_throws().cloned());
                                let read = match (throws, source) {
                                    (Some(exception), _) => Err(exception),
                                    // A hit that the report does not reach: no length is read.
                                    (None, _) if left => Ok(-1),
                                    (None, source) => {
                                        let own = match source {
                                            Some(at) => {
                                                subjects.text_length(&inputs, &scope, at, sid)?
                                            }
                                            None => None,
                                        };
                                        // No length, or the 0 of a server's answer that does not
                                        // come.
                                        let none = if asks_no_server(sid) { -1 } else { 0 };
                                        Ok(own.unwrap_or(none))
                                    }
                                };
                                let next = unscoped.len();
                                unscoped.push((fasta_id.clone(), read));
                                // Another query's report may read the length of the id.
                                if !left {
                                    unscoped_at.insert(fasta_id, next);
                                }
                                next
                            }
                        };
                        HitSubject::Unscoped(at)
                    };
                    groups.push(HitGroup {
                        subject,
                        aligns: vec![align],
                        rows: vec![row],
                        own: Vec::new(),
                    });
                    prev_id = Some(sid);
                }
            }
            query_groups.push(groups);
        }
        let sources = subjects.sources.len();
        let query_groups: Vec<Vec<HitGroup<'_, usize>>> = query_groups
            .into_iter()
            .map(|groups| {
                groups
                    .into_iter()
                    .map(|group| HitGroup {
                        subject: group.subject.index(sources),
                        aligns: group.aligns,
                        rows: group.rows,
                        own: group.own,
                    })
                    .collect()
            })
            .collect();

        // Prefetch messages & taxonomy lookup (XML2/JSON).
        let load_texts = if let Some((_, db)) = inputs.database {
            let entries =
                subjects.sources[..prefetched_subjects]
                    .iter()
                    .filter_map(|src| match src {
                        SubjectSource::Database {
                            ordinal, header, ..
                        } => {
                            let parsed = match header {
                                ReportedHeader::Parsed(parsed) => Some(parsed.as_ref()),
                                ReportedHeader::Stored(_) => None,
                            };
                            Some((*ordinal, parsed))
                        }
                        _ => None,
                    });
            prefetch_messages(db, inputs.taxdb, entries, PROGRAM)?
        } else {
            Vec::new()
        };
        // NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:658-690
        // NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:455-456
        // The prefetch's first look-up of a subject by its Seq-id builds the OID list of a
        // database whose constructor did not (`tabular`'s rule): its lines after the prolog
        // (15 and 16: the document's head) and before outfmt 5's header; where the prefetch does
        // not run, the first `Hit`'s load of its subject builds it (`first_load` below; review
        // R-O4-1f H3 of line RG-F3, rows `aff_g4n_5`, `aff_g4n_15`, `aff_g4n_16`, `aff_g4n_5pf`).
        let mut first_load = match inputs.database {
            Some((_, db)) if prefetched => {
                for line in db.take_cerr() {
                    cerr_line(output, diag, &line);
                }
                None
            }
            Some((_, db)) => Some(db),
            None => None,
        };
        post_line(output, diag, &load_texts);
        // The prefetch's warning follows its loads.
        if prefetch.threw {
            post_line(output, diag, &prefetch_warning_of(None));
        }

        // `GetPsiNumberOfIterations` check per object (matches `blast_formatter.cpp:458-462`).
        psi_round(args.iteration, sets.len())?;

        // Build `SubjectNames` (and XML2 taxonomy notes if needed) for every referenced subject;
        // a `Hit` is written of each subject of a group, but in XML2 and JSON of none after one
        // whose lookup throws (the report ends there): no names are made of those.
        let mut written = vec![false; sources];
        for groups in &query_groups {
            for group in groups {
                match written.get_mut(group.subject) {
                    Some(hit) => *hit = true,
                    None if is_xml2 && unscoped[group.subject - sources].1.is_err() => break,
                    None => {}
                }
            }
        }
        // The Seq-aligns' ids are none that the scope's Bioseqs have not brought before them.
        let obj1_met = self.obj1_met.as_ref().map(Queries::bioseqs);
        let met = MetIds {
            loaders: inputs.loaders,
            first_queries: obj1_met.as_deref().unwrap_or(&query_scope.obj1),
            queries: &queries,
            scope: &scope,
            subjects: &subjects,
            lookups: &lookups,
            sets: &[],
            alignments: &[],
            prefetches,
            prefetched,
            prefetched_subjects,
        };
        let alternatives = hit_alternatives(&met, &written)?;
        let (mut subject_names, mut subject_lengths, taxdb_notes) = build_subject_names(
            &subjects,
            (&written, &alternatives),
            &scope,
            inputs.database.map(|(_, db)| db),
            inputs.taxdb,
            self.head.protein_subjects,
            is_xml2,
            inputs.settings,
        )?;
        // NCBI reference (598d8ae6): c++/src/objmgr/util/seq_loc_util.cpp:71-85
        // NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:2935-2969
        // NCBI reference (598d8ae6): c++/src/objtools/data_loaders/genbank/gbnative.cpp:754-765
        // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:405-417
        // The ids that no Bioseq holds: XML2's and JSON's `len` is `sequence::GetLength` of the
        // id: the one that the id's text finds in the database (`Subjects::text_length`), else
        // `kInvalidSeqPos` as NCBI's `int` where NCBI asks no server, else its offline 0
        // (the GenBank loader's `GetSequenceLength`). Of an id whose lookup in the database throws
        // on the id itself (`SubjectSource::thrown`), the load throws in its place: outfmt 5 writes
        // the `catch`'s `Hit`, XML2 and JSON leave the query's report there
        // (`SubjectNames::of_lookup_throw`; NCBI BLAST+ 2.17.0, line DBID pig-bf-throws).
        for (fasta_id, read) in unscoped {
            let (names, length) = match read {
                Ok(length) => (SubjectNames::of_unloaded(fasta_id), length),
                Err(exception) => (SubjectNames::of_lookup_throw(fasta_id, exception), -1),
            };
            subject_names.push(names);
            subject_lengths.push(length);
        }

        // Prepare query identities (and save stale queries for any following Error object, D3).
        let query_protein = !self.head.nucleotide;
        let mut stale = Vec::with_capacity(queries.len());
        let locs: Vec<_> = request_queries.seq_locs().collect();
        for (q, query) in queries.iter().enumerate() {
            // The report shows the first query whose Seq-id matches the result's
            // (`shown_of`; a query Bioseq's first id matches a later one's best
            // id, as gb `AB000011` and `AB000011.1`): its identity and length, of the
            // sequence of the block of `q` (the shown query's location looked up at `q`'s turn,
            // `block_query`; a query without a result set the block of its shown query, else its
            // own; a query Bioseq the one that the scope finds for the shown one's first id,
            // `ScopeBioseqs::shown_bioseq`: an earlier query Bioseq that holds it too).
            let shown = shown_by_result[q];
            let block = blocks
                .get(q)
                .or_else(|| blocks.get(shown))
                .map_or(&queries[scope.shown_bioseq(shown)], |&at| {
                    lookups.entry(&queries, at)
                });
            let identity = located_identity(block, query_protein)?;
            let len = match locs.get(shown) {
                Some(&loc) => location_length(loc, block),
                None => block.length as i32,
            };
            // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2376-2377
            // NCBI reference (598d8ae6): c++/src/algo/blast/api/remote_blast.cpp:2107-2110
            // The results' query id, which NCBI's held XML2/JSON report compares: a location's
            // Seq-id, a query Bioseq's best id (`q`'s own, not the shown query's), kept where it is
            // not the shown query's best id (`StaleQuery::result_id`).
            stale.push(StaleQuery::new(identity, len, query.result_id()));
        }
        self.stale_queries = stale;

        // Object-level statistics (D4 + R1: Ancillary::of_archive with psi_slots_read = false).
        let psi_task = self.head.program == EProgram::PsiBlast;
        let search_stats = results.search_stats(service);
        let ka = results.karlin_blocks();
        let ancillary = Ancillary::of_archive(
            ka.ungapped,
            ka.gapped,
            search_stats.effective_search_space,
            psi_task,
            false,
        );
        let obj_stats = XmlStats::of_archive(&ancillary, search_stats.length_adjustment);

        let mut maker = HspMaker {
            scope: &scope,
            lookups: &lookups,
            inputs: &inputs,
            codes: report_genetic_codes(inputs.options, is_xml2),
            letters: LetterCache::new(inputs.formats()),
            map_bufs: MapBuffers::default(),
            made,
            scratch: HitData::default(),
        };
        let mut tax_printer = taxdb_notes.printer();
        let holds_back = self.writer.holds_back();
        let object_subjects = ObjectSubjects {
            subjects: &subjects,
            names: &subject_names,
            lengths: &subject_lengths,
        };

        for (q_idx, groups) in query_groups.iter().enumerate() {
            // The masks of the result's own query (the result's masked regions), not those of
            // the query that the report shows for it (`shown_of`): a query
            // Bioseq whose best id is a later query's first id shows that later query and its
            // own masks (probe `p5` of line RG-F3 item L2Q, fix round 1: NCBI BLAST+ 2.17.0's
            // XML2 and JSON give result 1 the masks of query 1, whose shown query is query 2).
            let q_masks = convert_masks(masks.get(q_idx).map(Vec::as_slice).unwrap_or(&[]));
            let q_stale = &self.stale_queries[q_idx];
            // The result after the trim to the hitlist size that precedes the XML2 report.
            let result = ResultSet::trimmed_to(self.head.hitlist, !sets[q_idx].is_empty());
            // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:750-760
            // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2358-2403
            // XML2 and JSON make the whole report's data (every `Hit`, loading its subject) before
            // they write any of it (`HspMaker::fill_hits`); a `-subject` or iterative search's
            // report is held until NCBI makes it (`flush_held_iters`), any other is written now.
            if is_xml2 {
                if holds_back {
                    if ends_held(&self.held_iters, q_stale.result_id()) {
                        flush_held_iters(
                            &mut self.held_iters,
                            &mut self.writer,
                            &self.head,
                            &query_scope,
                            &mut self.buf,
                            output,
                            diag,
                        )?;
                    }
                    let mut data = HitData::default();
                    let hits = maker.fill_hits(
                        groups,
                        &object_subjects,
                        &mut tax_printer,
                        None,
                        false,
                        &mut data,
                    )?;
                    self.held_iters.push(HeldIter {
                        seq_id: q_stale.seq_id.clone().map(Cow::Owned),
                        result_id: q_stale.result_id().cloned().map(Cow::Owned),
                        id: Cow::Owned(q_stale.id.clone()),
                        title: Cow::Owned(q_stale.title.clone()),
                        fasta_id: Cow::Owned(q_stale.fasta_id.clone()),
                        len: q_stale.len,
                        stats: obj_stats,
                        masks: q_masks,
                        result,
                        hits: hits.into_iter().map(HeldHit::into_owned).collect(),
                        data,
                    });
                    continue;
                }
                let conflicted = query_scope.conflicted(q_stale.seq_id.as_ref());
                self.head.report_data()?;
                let mut data = std::mem::take(&mut self.hit_data);
                let hits = maker.fill_hits(
                    groups,
                    &object_subjects,
                    &mut tax_printer,
                    Some(&mut first_load),
                    conflicted,
                    &mut data,
                )?;
                let iter = HeldIter {
                    seq_id: q_stale.seq_id.as_ref().map(Cow::Borrowed),
                    result_id: q_stale.result_id().map(Cow::Borrowed),
                    id: Cow::Borrowed(&q_stale.id),
                    title: Cow::Borrowed(&q_stale.title),
                    fasta_id: Cow::Borrowed(&q_stale.fasta_id),
                    len: q_stale.len,
                    stats: obj_stats,
                    masks: q_masks,
                    result,
                    hits,
                    data,
                };
                let place = HeldPlace {
                    joins_held: false,
                    conflicted,
                };
                let run = self.head.xml_run();
                self.hit_data = write_held(
                    iter,
                    place,
                    &run,
                    &mut self.writer,
                    &mut self.buf,
                    output,
                    diag,
                )?;
                continue;
            }

            // BLAST XML writes each `Hit` as it makes it (`HitSink::drain`).
            let has_hits = !groups.is_empty();
            let xml_query = XmlQuery {
                id: &q_stale.id,
                title: &q_stale.title,
                len: q_stale.len,
                stats: obj_stats,
                message: (!has_hits).then_some(b"No hits found".as_slice()),
                result,
                masks: &q_masks,
                joins_held: false,
                found: false,
            };

            self.head.report_data()?;
            let mut hit_posts = HitPosts::default();
            // The parts of the report written so far (`HitSink::drain`).
            let mut carry = PartCarry::default();
            self.buf.clear();
            let run = self.head.xml_run();
            let written = self.writer.query(&run, &xml_query, &mut self.buf, |sink| {
                for HitGroup {
                    subject: src_idx,
                    aligns,
                    rows,
                    own,
                } in groups
                {
                    let (thrown_names, slen) = maker.hit_subject(
                        subject_lengths.get(*src_idx),
                        subjects.sources.get(*src_idx),
                        aligns,
                    )?;
                    let names = thrown_names.as_ref().unwrap_or(&subject_names[*src_idx]);
                    let own = object_subjects.own_of(own);
                    // The lines of the OID list's build at the object's first load of a subject
                    // (`first_load`), before the texts of that load.
                    if let Some(db) = first_load.take() {
                        let lines = db.take_cerr().concat();
                        if !lines.is_empty() {
                            hit_posts.document(DocumentPosts {
                                posts: vec![crate::report::blast_xml::writer::DocumentPost {
                                    at: sink.position(),
                                    text: lines,
                                    cerr: true,
                                }],
                                ..Default::default()
                            });
                        }
                    }
                    let hit = XmlHit::of(names, slen);
                    sink.hit(&hit, |hsp_sink| {
                        maker.write_group_hsps(
                            hsp_sink,
                            aligns,
                            rows,
                            object_subjects.hsp_subject(*src_idx, slen),
                            &own,
                        )
                    })?;
                    // The report so far is final (NCBI has inserted the `Hit`): it is written with
                    // its posts now, so that no report is held whole.
                    sink.drain(|part, posts| {
                        hit_posts.document(posts);
                        let part_posts = std::mem::take(&mut hit_posts);
                        output.write_structured_part(
                            part,
                            &part_posts,
                            q_idx,
                            &mut carry,
                            false,
                            diag,
                        )
                    })?;
                }
                Ok(())
            });
            let caught = self.writer.caught(written)?;
            let doc_posts = self.writer.take_posts();
            let serial_end = doc_posts
                .ends_run
                .as_deref()
                .is_some_and(|e| is_serial_exception(&e.exception));
            if let Some(post) = caught {
                hit_posts.caught(post);
            }
            hit_posts.document(doc_posts);
            flush_report_end(
                &self.buf, &hit_posts, q_idx, serial_end, &mut carry, output, diag,
            )?;
        }
        if is_xml2 && inputs.seq_loc_list && self.obj1_queries.is_none() {
            // Object 1 (`remember_obj1_queries` follows it): the Seq-ids whose handles its
            // query locations resolved stay in the XML2/JSON scope.
            let mut obj1_located = IndexedIds::default();
            for id in queries
                .iter()
                .filter(|query| query.found())
                .filter_map(QueryEntry::location)
            {
                obj1_located.push(id.clone(), ());
            }
            self.scope_ids.obj1_located = obj1_located;
        }
        Ok(())
    }

    /// Formats an Error object that arrives after object 1 (D3): reuses `stale_queries` from the
    /// previous request with 0 hits, `"No hits found"`, and zero statistics (or -1 for psiblast).
    // NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:457-481
    pub(super) fn error_object(&mut self, output: &mut Output<'_>, diag: &mut Diag) -> Result<()> {
        let psi_task = self.head.program == EProgram::PsiBlast;
        let ancillary = Ancillary::of_archive((0.0, 0.0, 0.0), (0.0, 0.0, 0.0), 0, psi_task, false);
        let obj_stats = XmlStats::of_archive(&ancillary, 0);
        let query_scope = QueryScope::new(self.obj1_queries.as_ref(), &self.scope_ids);
        let is_xml2 = self.writer.is_xml2();
        let holds_back = self.writer.holds_back();

        for q_idx in 0..self.stale_queries.len() {
            if holds_back {
                if ends_held(&self.held_iters, self.stale_queries[q_idx].result_id()) {
                    flush_held_iters(
                        &mut self.held_iters,
                        &mut self.writer,
                        &self.head,
                        &query_scope,
                        &mut self.buf,
                        output,
                        diag,
                    )?;
                }
                let q_stale = &self.stale_queries[q_idx];
                self.held_iters.push(HeldIter {
                    seq_id: q_stale.seq_id.clone().map(Cow::Owned),
                    result_id: q_stale.result_id().cloned().map(Cow::Owned),
                    id: Cow::Owned(q_stale.id.clone()),
                    title: Cow::Owned(q_stale.title.clone()),
                    fasta_id: Cow::Owned(q_stale.fasta_id.clone()),
                    len: q_stale.len,
                    stats: obj_stats,
                    masks: Vec::new(),
                    // An Error object's result has no alignments: the trim keeps its empty set.
                    result: ResultSet::Searched,
                    hits: Vec::new(),
                    data: HitData::default(),
                });
                continue;
            }
            let q_stale = &self.stale_queries[q_idx];
            let conflicted = is_xml2 && query_scope.conflicted(q_stale.seq_id.as_ref());
            let xml_query = XmlQuery {
                id: if conflicted {
                    &q_stale.fasta_id
                } else {
                    &q_stale.id
                },
                title: if conflicted { &[] } else { &q_stale.title },
                len: q_stale.len,
                stats: obj_stats,
                message: Some(b"No hits found"),
                // An Error object's result has no alignments: the trim keeps its empty set.
                result: ResultSet::Searched,
                masks: &[],
                joins_held: false,
                found: false,
            };
            self.head.report_data()?;
            self.buf.clear();
            let run = self.head.xml_run();
            let written = self
                .writer
                .query(&run, &xml_query, &mut self.buf, |_| Ok(()));
            let caught = self.writer.caught(written)?;
            let doc_posts = self.writer.take_posts();
            let serial_end = doc_posts
                .ends_run
                .as_deref()
                .is_some_and(|e| is_serial_exception(&e.exception));
            let mut hit_posts = HitPosts::default();
            if let Some(post) = caught {
                hit_posts.caught(post);
            }
            hit_posts.document(doc_posts);
            flush_hit_posts(&self.buf, &hit_posts, q_idx, serial_end, output, diag)?;
        }
        Ok(())
    }

    /// Closes the document on clean EOF (`PrintEpilog`, `blast_formatter.cpp:491`).
    pub(super) fn finish(&mut self, output: &mut Output<'_>, diag: &mut Diag) -> Result<()> {
        if !self.held_iters.is_empty() {
            let query_scope = QueryScope::new(self.obj1_queries.as_ref(), &self.scope_ids);
            flush_held_iters(
                &mut self.held_iters,
                &mut self.writer,
                &self.head,
                &query_scope,
                &mut self.buf,
                output,
                diag,
            )?;
        }
        self.buf.clear();
        let finished = self.writer.finish(&mut self.buf);
        let caught = self.writer.caught(finished)?;
        let mut doc_posts = self.writer.take_posts();
        let serial_end = doc_posts
            .ends_run
            .as_deref()
            .is_some_and(|e| is_serial_exception(&e.exception));
        let mut hit_posts = HitPosts::default();
        if let Some(post) = caught {
            if let Some(rest) = doc_posts.place_caught(post) {
                hit_posts.caught(rest);
            }
        }
        hit_posts.document(doc_posts);
        flush_hit_posts(&self.buf, &hit_posts, 0, serial_end, output, diag)
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2366-2385
/// Whether NCBI's held XML2/JSON report of `held` ends before the results of the query id
/// `result_id` (`StaleQuery::result_id`): it holds results and their first one's query id does
/// not match `result_id` (`CSeq_id::Match`; no id matches none).
fn ends_held(held: &[HeldIter<'_>], result_id: Option<&ParsedSeqId>) -> bool {
    held.first()
        .is_some_and(|first| match (first.result_id.as_deref(), result_id) {
            (Some(a), Some(b)) => compare(a, b) != Sic::Yes,
            _ => true,
        })
}

/// What the HSPs of a Seq-align read of its subject's Bioseq: where it comes from, whether it is a
/// nucleotide sequence (`IsNa` of its handle) and its length (`HspMaker::group_hsp`).
#[derive(Clone, Copy)]
struct HspSubject<'s> {
    source: &'s SubjectSource,
    nucleotide: bool,
    length: SubjectPos,
}

/// The subject of a hit's Seq-align `at`: its own where `own` holds one for it (`HitGroup::own`;
/// `None` in it: no Bioseq holds its id), else the hit's (`hit`).
fn hsp_subject_at<'s>(
    own: &[(usize, Option<HspSubject<'s>>)],
    at: usize,
    hit: Option<HspSubject<'s>>,
) -> Option<HspSubject<'s>> {
    match own.binary_search_by_key(&at, |&(align, _)| align) {
        Ok(found) => own[found].1,
        Err(_) => hit,
    }
}

/// Seq-ids in the order added, each with a value, and their [`MatchIndex`], made when a lookup
/// first reads it (a list that no lookup reads, as object 1's `ScopeIds::obj1_located` in a
/// document of one object, makes none).
struct IndexedIds<T> {
    ids: Vec<(ParsedSeqId, T)>,
    index: std::cell::OnceCell<MatchIndex>,
}

impl<T> Default for IndexedIds<T> {
    fn default() -> Self {
        IndexedIds {
            ids: Vec::new(),
            index: std::cell::OnceCell::new(),
        }
    }
}

impl<T> IndexedIds<T> {
    /// Adds `id` with its value `value` after the others.
    fn push(&mut self, id: ParsedSeqId, value: T) {
        if let Some(index) = self.index.get_mut() {
            index.add(&id, self.ids.len());
        }
        self.ids.push((id, value));
    }

    /// The index of the ids, made on first use.
    fn index(&self) -> &MatchIndex {
        self.index.get_or_init(|| {
            let mut index = MatchIndex::with_capacity(self.ids.len());
            for (at, (id, _)) in self.ids.iter().enumerate() {
                index.add(id, at);
            }
            index
        })
    }

    /// The first of the ids that `compare` finds the same as `id` (`Sic::Yes`) whose value
    /// `takes` takes: none of an empty list (its index is not made).
    fn first(&self, id: &ParsedSeqId, takes: impl Fn(&T) -> bool) -> Option<usize> {
        if self.ids.is_empty() {
            return None;
        }
        self.index().first(id, |at| {
            let (existing, value) = &self.ids[at];
            takes(value) && compare(existing, id) == Sic::Yes
        })
    }

    /// [`IndexedIds::first`] of `id`, and where it finds none, `id` added with its value `value`
    /// after the others ([`IndexedIds::push`]): `id`'s keys hashed once for both
    /// (`MatchIndex::first_or_add`).
    fn first_or_push(
        &mut self,
        id: &ParsedSeqId,
        value: T,
        takes: impl Fn(&T) -> bool,
    ) -> Option<usize> {
        self.index();
        let IndexedIds { ids, index } = self;
        let index = index.get_mut().expect("made above");
        let found = index.first_or_add(id, ids.len(), |at| {
            let (existing, value) = &ids[at];
            takes(value) && compare(existing, id) == Sic::Yes
        });
        if found.is_none() {
            ids.push((id.clone(), value));
        }
        found
    }
}

/// Records every query Bioseq of objects 2..N added via `scope->AddScope` at priority 9.
// NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:486
// NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:206-216
fn record_added_queries(counts: &mut IndexedIds<usize>, queries: &Queries) {
    for bioseq in queries.bioseqs() {
        if let Some(best) = bioseq.best_id() {
            record_added_query(counts, best);
        }
    }
}

/// Counts a query Bioseq of the best id `best` (`record_added_queries`) under the first Seq-id
/// counted before that `compare` finds the same, else under its own.
fn record_added_query(counts: &mut IndexedIds<usize>, best: &ParsedSeqId) {
    if let Some(at) = counts.first_or_push(best, 1, |_| true) {
        counts.ids[at].1 += 1;
    }
}

/// The Seq-ids of XML2/JSON's cumulative `CScope` of the queries after object 1, each list with
/// its index (`MatchIndex`), as `QueryScope` reads them.
// NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:482-487
#[derive(Default)]
struct ScopeIds {
    /// Object 1's query Bioseqs (by index of `Queries::bioseqs`) under each of their Seq-ids,
    /// made when an object after it first looks one up (`find_bioseq_by_id`): a document of one
    /// object makes none.
    obj1: std::cell::OnceCell<MatchIndex>,
    /// The Seq-ids of object 1's query locations whose sequence NCBI's scope found (the
    /// database's or a `-subject` Bioseq, `QueryEntry::found`), XML2/JSON only: the scope keeps
    /// the handle that it found for each across objects (`CScope_Impl::x_ClearCacheOnNewDS`
    /// clears only unresolved ones), so a query Bioseq of a later object with one of these
    /// Seq-ids (a PSI-BLAST round's PSSM) is that sequence and never conflicts.
    obj1_located: IndexedIds<()>,
    /// Number of objects 2..N whose `AddScope` added a query Bioseq with each Seq-id at
    /// priority 9 (XML2/JSON only): a count >= 2 for an id absent from object 1 triggers
    /// `CObjMgrException::eFindConflict`.
    added_counts: IndexedIds<usize>,
}

/// XML2/JSON's cumulative `CScope` of the queries: object 1's query Bioseqs (priority 1) and the
/// number of objects 2..N whose `AddScope` added a query Bioseq with each Seq-id (priority 9,
/// `ScopeIds::added_counts`).
// NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:482-487
struct QueryScope<'a> {
    obj1: Vec<Bioseq<'a>>,
    ids: &'a ScopeIds,
}

/// The first of object 1's query Bioseqs (`QueryScope::obj1`) having any Seq-id that `compare`
/// finds the same as `id` (`CScope` priority-1 lookup), among those of `id`'s keys
/// (`ScopeIds::obj1`).
fn find_bioseq_by_id<'a>(scope: &QueryScope<'a>, id: &ParsedSeqId) -> Option<Bioseq<'a>> {
    if scope.obj1.is_empty() {
        return None;
    }
    let index = scope.ids.obj1.get_or_init(|| {
        let mut index = MatchIndex::with_capacity(scope.obj1.len());
        for (at, bioseq) in scope.obj1.iter().enumerate() {
            for id in bioseq.ids() {
                index.add(id, at);
            }
        }
        index
    });
    index
        .first(id, |at| {
            scope.obj1[at]
                .ids()
                .any(|cand| compare(cand, id) == Sic::Yes)
        })
        .map(|at| scope.obj1[at])
}

impl<'a> QueryScope<'a> {
    fn new(obj1_queries: Option<&'a Queries>, ids: &'a ScopeIds) -> Self {
        QueryScope {
            obj1: obj1_queries.map(Queries::bioseqs).unwrap_or_default(),
            ids,
        }
    }

    /// Whether NCBI's scope keeps a handle for `id` that object 1's query locations resolved
    /// (`ScopeIds::obj1_located`).
    // NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:1115-1126
    fn located_in_obj1(&self, id: &ParsedSeqId) -> bool {
        self.ids.obj1_located.first(id, |_| true).is_some()
    }

    /// Whether looking up `query_id` throws `CObjMgrException::eFindConflict`: absent from
    /// object 1 (a query Bioseq at priority 1, or a handle that its query locations resolved)
    /// and present in two or more `AddScope` child scopes (priority 9).
    // NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:486
    // NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:206-216
    fn conflicted(&self, query_id: Option<&ParsedSeqId>) -> bool {
        let Some(id) = query_id else {
            return false;
        };
        // The counts first: where no Seq-id was added twice (a document of one object), object
        // 1's lists are not read and their indexes not made; the answer is the same.
        self.ids
            .added_counts
            .first(id, |&count| count >= 2)
            .is_some()
            && find_bioseq_by_id(self, id).is_none()
            && !self.located_in_obj1(id)
    }
}

/// The subject of a `Hit` while an object's Seq-aligns are grouped: one of the object's
/// subjects (`Subjects::sources`, by index), or a Seq-align id that no Bioseq of the request
/// holds (by index of the object's such ids, named after the subjects).
#[derive(Clone, Copy)]
enum HitSubject {
    Source(usize),
    Unscoped(usize),
}

impl HitSubject {
    /// The index of the subject's names, of `sources` subjects first.
    fn index(self, sources: usize) -> usize {
        match self {
            HitSubject::Source(at) => at,
            HitSubject::Unscoped(at) => sources + at,
        }
    }
}

/// The Seq-aligns of one `Hit` of a query (one subject, `subject`: a `HitSubject` while the
/// object's Seq-aligns are grouped, then the index of its names), the query of each (`rows`:
/// `ScopeBioseqs::row_query`'s index of `QueryLookups::entry`) and those of them whose id does
/// not find what the first Seq-align's finds (`own`: index among `aligns`, in order, with the
/// index of the subject that it finds, `None` where no Bioseq holds it).
struct HitGroup<'a, S> {
    subject: S,
    aligns: Vec<ReadAlign<'a>>,
    rows: Vec<usize>,
    own: Vec<(usize, Option<usize>)>,
}

/// Flushes all buffered iterations of the currently held XML2/JSON query to `writer` and `output`.
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2380-2393
fn flush_held_iters(
    held_iters: &mut Vec<HeldIter<'static>>,
    writer: &mut DocWriter,
    head: &DocHead,
    query_scope: &QueryScope<'_>,
    buf: &mut Vec<u8>,
    output: &mut Output<'_>,
    diag: &mut Diag,
) -> Result<()> {
    let iters = std::mem::take(held_iters);
    if iters.is_empty() {
        return Ok(());
    }
    head.report_data()?;
    let conflicted = query_scope.conflicted(iters[0].seq_id.as_deref());
    let run = head.xml_run();
    for (idx, iter) in iters.into_iter().enumerate() {
        let place = HeldPlace {
            joins_held: idx > 0,
            conflicted,
        };
        write_held(iter, place, &run, writer, buf, output, diag)?;
    }
    buf.clear();
    let flushed = writer.unwritten(buf);
    let caught = writer.caught(flushed)?;
    let mut doc_posts = writer.take_posts();
    let serial_end = doc_posts
        .ends_run
        .as_deref()
        .is_some_and(|e| is_serial_exception(&e.exception));
    let mut hit_posts = HitPosts::default();
    if let Some(post) = caught {
        if let Some(rest) = doc_posts.place_caught(post) {
            hit_posts.caught(rest);
        }
    }
    hit_posts.document(doc_posts);
    flush_hit_posts(buf, &hit_posts, 0, serial_end, output, diag)
}

/// Where the report of a query whose `Hit`s were made before it (`HspMaker::fill_hits`) goes
/// (`write_held`).
#[derive(Clone, Copy)]
struct HeldPlace {
    /// It joins the report held before it (`XmlQuery::joins_held`).
    joins_held: bool,
    /// Its query's ids conflict in NCBI's scope (`QueryScope::conflicted`): its `Hit`s are the
    /// unloaded subject's (`XmlHit::unloaded`).
    conflicted: bool,
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:750-760
/// Writes the XML2 or JSON report of `iter`, whose `Hit`s were made before it
/// (`HspMaker::fill_hits`), at `place`, to `writer` and `output`: the posts of the making (the
/// lines of the first load of a subject, the taxonomy notes) at the report's start
/// (`HitSink::position`), where NCBI makes the report's data before it writes any of it. What
/// NCBI's object stream has written of the report after each `Hit` goes to `output` at once
/// (`HitSink::drain`), so that the report's bytes are not held whole; a report whose making threw
/// (`HeldHit::throws`: NCBI writes nothing of it) is decided before its first byte and written
/// whole. Returns the buffers of its `Hit`s emptied (`HitData::cleared`), for the next query's.
fn write_held(
    iter: HeldIter<'_>,
    place: HeldPlace,
    run: &XmlRun<'_>,
    writer: &mut DocWriter,
    buf: &mut Vec<u8>,
    output: &mut Output<'_>,
    diag: &mut Diag,
) -> Result<HitData> {
    let conflicted = place.conflicted;
    let HeldIter {
        id,
        title,
        fasta_id,
        len,
        stats,
        masks,
        result,
        mut hits,
        data,
        ..
    } = iter;
    let xml_query = XmlQuery {
        id: if conflicted { &fasta_id } else { &id },
        title: if conflicted { &[] } else { &title },
        len,
        stats,
        message: hits.is_empty().then_some(b"No hits found".as_slice()),
        result,
        masks: &masks,
        joins_held: place.joins_held,
        found: false,
    };
    let mut hit_posts = HitPosts::default();
    // The parts of the report written so far (`HitSink::drain`).
    let mut carry = PartCarry::default();
    // NCBI's making threw (`CaughtException`, `HeldHit::throws`): nothing of the report is
    // written before the throw is caught, so no part is handed on before it.
    let in_parts = !hits.iter().any(HeldHit::throws);
    buf.clear();
    let written = writer.query(run, &xml_query, buf, |sink| {
        // The posts of the making, at the report's start, before its first part.
        let pos = sink.position();
        for h in &mut hits {
            for (text, cerr) in [
                (std::mem::take(&mut h.load_lines), true),
                (std::mem::take(&mut h.tax_note), false),
            ] {
                if !text.is_empty() {
                    hit_posts.document(DocumentPosts {
                        posts: vec![crate::report::blast_xml::writer::DocumentPost {
                            at: pos,
                            text,
                            cerr,
                        }],
                        ..Default::default()
                    });
                }
            }
        }
        // Each `Hit` is dropped once written.
        for h in hits {
            let mut hit = XmlHit::of(&h.names, h.slen);
            if conflicted {
                hit.unloaded = true;
            }
            sink.hit(&hit, |hsp_sink| {
                for owned in &data.hsps[h.hsps.clone()] {
                    owned.write(hsp_sink, &data, conflicted)?;
                }
                match &h.thrown {
                    Some(exception) => Err(CaughtException(exception.clone()).into()),
                    None => Ok(()),
                }
            })?;
            if in_parts {
                sink.drain(|part, posts| {
                    hit_posts.document(posts);
                    let part_posts = std::mem::take(&mut hit_posts);
                    output.write_structured_part(part, &part_posts, 0, &mut carry, false, diag)
                })?;
            }
        }
        Ok(())
    });
    let caught = writer.caught(written)?;
    let doc_posts = writer.take_posts();
    let serial_end = doc_posts
        .ends_run
        .as_deref()
        .is_some_and(|e| is_serial_exception(&e.exception));
    if let Some(post) = caught {
        hit_posts.caught(post);
    }
    hit_posts.document(doc_posts);
    flush_report_end(buf, &hit_posts, 0, serial_end, &mut carry, output, diag)?;
    Ok(data.cleared())
}

/// Converts archive `MaskRange` values into `QueryMask` records (each of its frame: 0 for a
/// program that does not translate the query).
fn convert_masks(masks: &[MaskRange<'_>]) -> Vec<QueryMask> {
    masks
        .iter()
        .map(|mask| QueryMask {
            from: mask.from as i32,
            to: mask.to as i32,
            frame: mask.frame,
        })
        .collect()
}

/// Builds `SubjectNames`, lengths (`SubjectLengths`, 4 bytes per subject as in dev), and XML2
/// `TaxdbNotes` for every subject source referenced by the object.
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml_format.cpp:365-415
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:355-430
fn build_subject_names(
    subjects: &Subjects<'_>,
    (written, alternatives): (&[bool], &PrintedAlternatives),
    scope: &ScopeBioseqs<'_, '_>,
    db: Option<&SeqDb>,
    taxdb: &TaxdbRun,
    protein: bool,
    is_xml2: bool,
    settings: &ApplicationSettings,
) -> Result<(Vec<SubjectNames>, SubjectLengths, TaxdbNotes)> {
    let sources = &subjects.sources;
    // Collect database ordinals and parsed headers for batch taxonomy lookup in XML2/JSON.
    let mut db_ordinals = Vec::new();
    let mut db_parsed: Vec<Option<Arc<crate::report::db_subject::ParsedSubject>>> = Vec::new();
    let mut db_reported = BTreeSet::new();
    let mut db_rank_of = vec![None; sources.len()];
    for (idx, source) in sources.iter().enumerate() {
        if let SubjectSource::Database {
            ordinal, header, ..
        } = source
        {
            let rank = db_ordinals.len();
            db_rank_of[idx] = Some(rank);
            db_ordinals.push(*ordinal);
            db_parsed.push(match header {
                ReportedHeader::Parsed(parsed) => Some(Arc::clone(parsed)),
                ReportedHeader::Stored(_) => None,
            });
            db_reported.insert(rank);
        }
    }
    let (taxids, taxonomy, parsed_taxonomy, mut taxdb_notes) = if is_xml2 && !db_ordinals.is_empty()
    {
        let db = db.expect("database subjects have a database");
        read_reported_taxonomy(
            db,
            taxdb,
            &db_ordinals,
            &db_reported,
            &db_parsed,
            (PROGRAM, true),
        )?
    } else {
        (Vec::new(), Vec::new(), Vec::new(), TaxdbNotes::default())
    };

    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:379-386
    // XML2 and JSON look the taxid of each definition line that a request's Bioseq carries up as
    // a database sequence's (`HitLookups`), made at the first line with a taxid (and with them
    // the run's setting of the search path, `TaxdbSetting`).
    let mut request_lookups = None;
    let mut taxonomy_of = |deflines: &[crate::seqid::BlastDefline]| -> Result<Vec<HitTaxonomy>> {
        if !is_xml2 || deflines.iter().all(|line| line.taxid.unwrap_or(0) == 0) {
            return Ok(Vec::new());
        }
        match request_lookups.get_or_insert_with(|| {
            HitLookups::for_request_lines(taxdb, db, &TaxdbSetting::of(settings), PROGRAM)
        }) {
            Some(lookups) => lookups.of_deflines(deflines),
            None => Ok(Vec::new()),
        }
    };
    let mut names_out = Vec::with_capacity(sources.len());
    let mut lengths_out = SubjectLengths::with_capacity(sources.len());
    for (idx, source) in sources.iter().enumerate() {
        match source {
            SubjectSource::Database {
                ordinal, header, ..
            } => {
                let db = db.expect("a database subject");
                let oid = db.oid(*ordinal);
                let len = if db.seqtype() == SeqType::Protein {
                    db.protein_length(*ordinal)
                        .map(|l| l as SubjectPos)
                        .map_err(|e| database_error(e, PROGRAM))?
                } else {
                    db.nucleotide_length(*ordinal)
                        .map(|l| l as SubjectPos)
                        .map_err(|e| database_error(e, PROGRAM))?
                };
                let rank = db_rank_of[idx].expect("database rank");
                let names = match header {
                    ReportedHeader::Stored(stored) => {
                        let taxid = taxids.get(rank).copied().unwrap_or(stored.taxid);
                        let tax = taxonomy.get(rank).cloned().unwrap_or(HitTaxonomy::Unnamed);
                        SubjectNames::of_database_sequence(oid, &stored.title, taxid, tax)
                    }
                    ReportedHeader::Parsed(parsed) => {
                        let tax = parsed_taxonomy.get(rank).map(Vec::as_slice).unwrap_or(&[]);
                        SubjectNames::of_parsed(parsed, tax)
                    }
                };
                names_out.push(names);
                lengths_out.push(len);
            }
            SubjectSource::Bioseq(index) => {
                let bioseq = scope.subjects[*index];
                let alignment_id = || subjects.alignment_id(idx);
                let (names, len) = bioseq_subject_names(
                    (bioseq, || scope.deflines_field(source)),
                    (protein, is_xml2),
                    written[idx].then_some(alternatives),
                    alignment_id,
                    &mut taxonomy_of,
                )?;
                names_out.push(names);
                lengths_out.push(len);
            }
            SubjectSource::Query(index) => {
                let bioseq = query_bioseq(&scope.queries[*index]);
                let alignment_id = || subjects.alignment_id(idx);
                let (names, len) = bioseq_subject_names(
                    (bioseq, || scope.deflines_field(source)),
                    (protein, is_xml2),
                    written[idx].then_some(alternatives),
                    alignment_id,
                    &mut taxonomy_of,
                )?;
                names_out.push(names);
                lengths_out.push(len);
            }
            // Its hits are `HitSubject::Unscoped`, named after the subjects: these names are
            // the same ones, kept by subject index.
            SubjectSource::NoBioseq(subject) => {
                let mut fasta_id = Vec::new();
                crate::seqid::label::fasta(subject.alignment_id(), &mut fasta_id);
                names_out.push(match subject.lookup_throws() {
                    Some(exception) => SubjectNames::of_lookup_throw(fasta_id, exception),
                    None => SubjectNames::of_unloaded(fasta_id),
                });
                lengths_out.push(-1);
            }
        }
    }
    if let Some(Some(lookups)) = request_lookups {
        lookups.into_notes(taxdb, &mut taxdb_notes);
    }
    Ok((names_out, lengths_out, taxdb_notes))
}

/// Builds `SubjectNames` and length for a `-subject` or self-hit query Bioseq. Its titles
/// (`tabular::bioseq_titles`) are made where the report writes a `Hit` of the subject
/// (`written`), whose title NCBI makes there, and a title that LOSAT does not make is refused
/// there; the names of a subject without a `Hit` (`None`) are never read, and are not made. Where
/// it has no definition lines, its ids print under the alternatives of `written`. Its
/// definition lines are those that the scope's walk of its descriptors found (`field`,
/// `ScopeBioseqs::deflines_field`), decoded here. The `catch` of a throw of its definition lines
/// names it by its Seq-align id (`alignment_id`, the first that found it, and whether another id
/// found it too: refused there, as each `Hit` of NCBI's `catch` writes its own).
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:393-406
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml_format.cpp:383-390
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:264
fn bioseq_subject_names<'s, 'r>(
    (bioseq, field): (Bioseq<'r>, impl FnOnce() -> Option<DeflinesField<'r>>),
    (protein, is_xml2): (bool, bool),
    written: Option<&PrintedAlternatives>,
    alignment_id: impl FnOnce() -> Option<(&'s ParsedSeqId, bool)>,
    taxonomy_of: &mut dyn FnMut(&[crate::seqid::BlastDefline]) -> Result<Vec<HitTaxonomy>>,
) -> Result<(SubjectNames, SubjectPos)> {
    let len = bioseq.length().unwrap_or(0);
    let Some(alternatives) = written else {
        return Ok((SubjectNames::of_unloaded(Vec::new()), len));
    };
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml_format.cpp:374-396
    // The `Hit_id` and `Hit_def` of a Bioseq with definition lines of its own are theirs.
    let ids: Vec<ParsedSeqId> = bioseq.ids().cloned().collect();
    let request =
        field().map(|field| field.and_then(crate::writedb::deflines::decode_request_deflines));
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:365
    // A set without a line takes the branch of a Bioseq without definition lines: the Bioseq's
    // names, but outfmt 5's `Hit_id` and `Hit_def` (`GetBioseqHandleDeflineAndId`) are those of
    // no line: empty, and `No definition line`.
    let lineless = matches!(&request, Some(Ok(set)) if set.deflines.is_empty());
    if let Some(deflines) = request.filter(|_| !lineless) {
        let mut catch_fasta = Vec::new();
        let (id, several) =
            alignment_id().expect("a subject with a Hit has the Seq-align id that found it");
        crate::seqid::label::fasta(id, &mut catch_fasta);
        let taxonomy = match &deflines {
            Ok(set) => taxonomy_of(&set.deflines)?,
            Err(_) => Vec::new(),
        };
        let (names, stopped) =
            SubjectNames::of_bioseq_deflines(deflines, &ids, catch_fasta, &taxonomy)
                .map_err(|what| refused(&what))?;
        // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml_format.cpp:372,401
        // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:357,412-415
        // Each `Hit`'s `catch`, and XML2's and JSON's stop of the walk of the lines (a taxid
        // the taxonomy database lacks, a line without a Seq-id), write that Hit's own Seq-align
        // id; LOSAT names a subject once, by the first.
        if several && (names.defline_thrown || names.unloaded || (is_xml2 && stopped)) {
            return Err(refused(
                "a subject Bioseq found by more than one Seq-align id, whose definition lines \
                 NCBI BLAST+ names in each Hit by that Hit's id",
            ));
        }
        return Ok((names, len));
    }
    let title = bioseq.title().unwrap_or_default();
    let titles = super::tabular::bioseq_titles(bioseq, &ids)
        .map_err(|what| refused(&format!("a subject Bioseq {what}")))?;
    // The `Hit` shows the ids of the Bioseq's handles (`hit_alternatives`).
    let ids = alternatives.printed(&ids).unwrap_or(ids);
    let believed = BelievedIds::new(ids, SeqLocStrand::Unknown);
    let mut names = SubjectNames::of_bioseq(&believed, title, Some(titles), protein)
        .map_err(|r| r.error(PROGRAM, "a subject title"))?;
    // A Bioseq without Blast-def-line-set (including a local-id self-hit query in a `-db`
    // archive) emits its own `HitDescr` with no `<accession>` when its best id is local.
    if names.descriptions.is_empty() {
        names
            .descriptions
            .push(crate::report::db_subject::HitDescription {
                id: names.id.clone(),
                accession: Vec::new(),
                title: Some(names.title.clone()),
                taxid: 0,
                taxonomy: HitTaxonomy::Unnamed,
            });
    }
    if lineless && !is_xml2 {
        names.id = Vec::new();
        names.title = Vec::new();
    }
    Ok((names, len))
}

/// What the `Hit`s of an object read of its subjects (`HspMaker::fill_hits`): the subjects, the
/// names of each (`build_subject_names`, then those of the ids that no Bioseq holds) and the
/// length each declares (`SubjectLengths`).
struct ObjectSubjects<'s, 'db> {
    subjects: &'s Subjects<'db>,
    names: &'s [SubjectNames],
    lengths: &'s SubjectLengths,
}

impl<'s> ObjectSubjects<'s, '_> {
    /// The subject `src_idx` as its HSPs read it, of `length` letters; `None` where no Bioseq
    /// holds its id (`HitSubject::Unscoped`). The query's reads are its row query's (`group_hsp`).
    fn hsp_subject(&self, src_idx: usize, length: SubjectPos) -> Option<HspSubject<'s>> {
        Some(HspSubject {
            source: self.subjects.sources.get(src_idx)?,
            nucleotide: self.subjects.nucleotide(src_idx),
            length,
        })
    }

    /// The own subjects of a hit's Seq-aligns (`own`, `HitGroup::own`), each of the length that
    /// its Bioseq declares.
    fn own_of(&self, own: &[(usize, Option<usize>)]) -> Vec<(usize, Option<HspSubject<'s>>)> {
        own.iter()
            .map(|&(at, source)| {
                let own = source.and_then(|idx| self.hsp_subject(idx, self.lengths.get(idx)));
                (at, own)
            })
            .collect()
    }
}

/// What makes the HSPs of an object's Seq-aligns (`HspMaker::group_hsp`): the object's scope and
/// inputs, the report's genetic codes (`report_genetic_codes`), the letters that the reads of the
/// HSPs' rows hold, their sequence maps' buffers (reused from HSP to HSP; each HSP's Dense-seg is
/// its own, dropped before the HSP is written), and the sequence maps that NCBI's scope has made
/// (`MadeMaps`: the prefetch's, then those of each HSP's rows), which a `Hit` reads its subject's
/// length from (`HspMaker::hit_subject`).
struct HspMaker<'p, 'b, 'r> {
    scope: &'p ScopeBioseqs<'b, 'r>,
    /// The queries that the object's Seq-aligns found (`QueryLookups::entry` of `HitGroup::rows`).
    lookups: &'p QueryLookups<'r>,
    inputs: &'p ObjectInputs<'p>,
    codes: GeneticCodes,
    letters: LetterCache<'r>,
    map_bufs: MapBuffers,
    made: MadeMaps,
    /// The rows and edit operations of the HSP that `write_group_hsps` writes.
    scratch: HitData,
}

impl<'p, 'r> HspMaker<'p, '_, 'r> {
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml_format.cpp:373-407
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:405-417
    // NCBI reference (598d8ae6): c++/src/objmgr/bioseq_info.cpp:676-685
    /// What the `Hit` of the subject `source` (`None`: a Seq-align id that no Bioseq holds; Seq-aligns
    /// `aligns`) reads of its length (`GetBioseqLength`, declared `length`): where NCBI's scope has
    /// made the sequence map of a Bioseq that declares 4294967295 letters (`MadeMaps::map_length`),
    /// the map's length, or where that throws the names of NCBI's catch
    /// (`SubjectNames::of_lookup_throw`, of the Seq-align id) in place of the subject's own; with the
    /// length read, which the `Hit` writes at its value, as LOSAT's searches write a subject's
    /// length: a length of 2^31 letters or more, nucleotide or protein, which NCBI's `int` of it
    /// makes negative (`<Hit_len>-1</Hit_len>` for a Bioseq that declares 4294967295 letters), is
    /// the true one (`PD-LOSAT-NCBI-DEFECTS` approved exception 40, as
    /// `PD-LOSAT-NCBI-DEFECTS #2066` extends it, Owner 2026-12-10 and 2026-12-22; probes
    /// `c_dlen_p`, `p_huge`, `slen_huge` of agents 5A4 and 5A7).
    fn hit_subject(
        &self,
        length: SubjectPos,
        source: Option<&SubjectSource>,
        aligns: &[ReadAlign<'_>],
    ) -> Result<(Option<SubjectNames>, SubjectPos)> {
        let key = source.and_then(BioseqKey::of_subject);
        match self.bioseq_length(key, length, "a subject Bioseq")? {
            Ok(length) => Ok((None, length)),
            Err(exception) => {
                let mut fasta_id = Vec::new();
                let align = aligns.first().expect("a Hit has a Seq-align");
                crate::seqid::label::fasta(align.seq_id(1).map_err(stop_error)?, &mut fasta_id);
                Ok((Some(SubjectNames::of_lookup_throw(fasta_id, exception)), 0))
            }
        }
    }

    // NCBI reference (598d8ae6): c++/src/objmgr/bioseq_info.cpp:676-685
    /// `GetBioseqLength` of the Bioseq `key` (`None`: a database sequence) that declares `length`
    /// letters: where NCBI's scope has made the sequence map of a Bioseq that declares 4294967295
    /// letters (`MadeMaps::map_length`), the map's length (its `TSeqPos`) or the map's exception
    /// (`Err`), else `length`. Its value, not NCBI's `int` of it: the query row's frame narrows it
    /// (`OwnedHsp::set_translated`); a subject's `Hit` length and frame are its value. `what`
    /// names the Bioseq in a refusal.
    fn bioseq_length(
        &self,
        key: Option<BioseqKey>,
        length: SubjectPos,
        what: &str,
    ) -> Result<std::result::Result<SubjectPos, crate::ncbi_exception::NcbiException>> {
        let Some(key) = key else {
            return Ok(Ok(length));
        };
        match self.made.map_length(key, key.bioseq(self.scope)) {
            None => Ok(Ok(length)),
            Some(Ok(map_length)) => Ok(Ok(SubjectPos::from(map_length))),
            Some(Err(RenderError::Exception(exception))) => Ok(Err(exception)),
            Some(Err(RenderError::Unsupported(part))) => Err(refused(&format!(
                "{what} declaring 4294967295 letters with {part}"
            ))),
            Some(Err(RenderError::Write(error))) => Err(error.into()),
        }
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:656-716, 750-760
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:864-890
    /// The `Hit`s of a query's subject groups `groups` (of `object`'s subjects), made whole
    /// before its XML2 or JSON report writes any of them, as NCBI makes the report's data
    /// (`s_FillBlastOutput`) before it serializes it: of each `Hit` its subject's read
    /// (`hit_subject`), the lines of the object's first load of a subject (`first_load`, where the
    /// report takes them: `Document::object`), its taxonomy notes (`taxonomy`), then its HSPs
    /// (`collect_group_hsps`). The making stops at the `Hit` that raises NCBI's exception that the
    /// report catches, its lookup's (`SubjectNames::lookup_throws`, before any HSP) or an HSP's
    /// (`HeldHit::thrown`), as NCBI's does. `conflicted`: the query's ids conflict in NCBI's scope
    /// (`QueryScope::conflicted`), so that its `Hit`s are the unloaded subject's (`XmlHit::unloaded`)
    /// and read no alignment.
    fn fill_hits<'n>(
        &mut self,
        groups: &[HitGroup<'r, usize>],
        object: &ObjectSubjects<'n, '_>,
        taxonomy: &mut TaxdbPrinter<'_>,
        mut first_load: Option<&mut Option<&SeqDb>>,
        conflicted: bool,
        data: &mut HitData,
    ) -> Result<Vec<HeldHit<'n>>> {
        let mut hits = Vec::with_capacity(groups.len());
        for HitGroup {
            subject: src_idx,
            aligns,
            rows,
            own,
        } in groups
        {
            let source = object.subjects.sources.get(*src_idx);
            // A `Hit` of a query whose ids conflict reads no alignment, of any subject.
            let own = object.own_of(if conflicted { &[] } else { own });
            let (thrown_names, slen) =
                self.hit_subject(object.lengths.get(*src_idx), source, aligns)?;
            let names = match thrown_names {
                Some(names) => Cow::Owned(names),
                None => Cow::Borrowed(&object.names[*src_idx]),
            };
            let mut load_lines = Vec::new();
            if let Some(load) = first_load.as_deref_mut().filter(|_| !conflicted) {
                if let Some(db) = load.take() {
                    load_lines = db.take_cerr().concat();
                }
            }
            let mut tax_note = Vec::new();
            taxonomy.at_names(&names, &mut tax_note)?;
            let lookup_throws = names.lookup_throws.is_some();
            let reads = !names.unloaded && !lookup_throws && !conflicted;
            let start = data.hsps.len();
            let mut hit = HeldHit {
                names,
                slen,
                hsps: start..start,
                thrown: None,
                load_lines,
                tax_note,
            };
            // The `Hit` whose lookup throws leaves the report before anything of it is made.
            if !lookup_throws {
                self.collect_group_hsps(
                    aligns,
                    rows,
                    object.hsp_subject(*src_idx, slen).filter(|_| reads),
                    &own,
                    &mut hit,
                    data,
                )?;
            }
            let ends = hit.throws();
            hits.push(hit);
            if ends {
                break;
            }
        }
        Ok(hits)
    }

    /// Collects the HSPs of one subject group into `data` (their range is `HeldHit::hsps` of
    /// `hit`), up to the one whose letters raise NCBI's exception that the report catches
    /// (`CaughtException`, kept as `HeldHit::thrown`); each of the subject `subject` or its own in
    /// `own` (`hsp_subject_at`) and of the queries `rows` of the Seq-aligns `aligns`, or the
    /// `catch`'s HSP where NCBI's scope gets no Bioseq for either (`subject` `None`:
    /// `SubjectNames::unloaded`, or a `Hit` that reads no alignment; a query of a location that no
    /// place holds, `QueryEntry::found`).
    fn collect_group_hsps(
        &mut self,
        aligns: &[ReadAlign<'r>],
        rows: &[usize],
        subject: Option<HspSubject<'_>>,
        own: &[(usize, Option<HspSubject<'_>>)],
        hit: &mut HeldHit<'_>,
        data: &mut HitData,
    ) -> Result<()> {
        for (at, (align, &row)) in aligns.iter().zip(rows).enumerate() {
            let found = self.query(row).found();
            let Some(subject) = hsp_subject_at(own, at, subject).filter(|_| found) else {
                data.hsps.push(OwnedHsp::caught(align)?);
                hit.hsps.end = data.hsps.len();
                continue;
            };
            let (kept_rows, kept_ops) = (data.rows.len(), data.ops.len());
            match self.group_hsp(align, row, subject, data) {
                Ok(hsp) => {
                    data.hsps.push(hsp);
                    hit.hsps.end = data.hsps.len();
                }
                Err(error) => {
                    // What the HSP that threw made is not kept.
                    data.rows.truncate(kept_rows);
                    data.ops.truncate(kept_ops);
                    match error.downcast::<CaughtException>() {
                        Ok(CaughtException(exception)) => {
                            hit.thrown = Some(exception);
                            return Ok(());
                        }
                        Err(error) => return Err(error),
                    }
                }
            }
        }
        Ok(())
    }

    /// Writes all HSPs of one subject group to `hsp_sink`: each of the subject `subject` (where the
    /// sink reads its alignments) or its own in `own` (`hsp_subject_at`) and of the queries `rows`
    /// of the Seq-aligns `aligns`, or the `catch`'s where no Bioseq holds the Seq-align's subject
    /// id (`None`) or no place the query's location (`QueryEntry::found`).
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml_format.cpp:107-339
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:95-339
    fn write_group_hsps(
        &mut self,
        hsp_sink: &mut crate::report::blast_xml::writer::HspSink<'_>,
        aligns: &[ReadAlign<'r>],
        rows: &[usize],
        subject: Option<HspSubject<'_>>,
        own: &[(usize, Option<HspSubject<'_>>)],
    ) -> Result<()> {
        let subject = subject.filter(|_| hsp_sink.reads_alignment());
        // Each HSP's rows and edit operations in one store, emptied for the next.
        let mut data = std::mem::take(&mut self.scratch);
        for (at, (align, &row)) in aligns.iter().zip(rows).enumerate() {
            data = data.cleared();
            let found = self.query(row).found();
            let hsp = match hsp_subject_at(own, at, subject).filter(|_| found) {
                Some(subject) => self.group_hsp(align, row, subject, &mut data)?,
                None => OwnedHsp::caught(align)?,
            };
            hsp.write(hsp_sink, &data, false)?;
        }
        self.scratch = data;
        Ok(())
    }

    /// The query of a Seq-align whose row query (`ScopeBioseqs::row_query`) is `row`.
    fn query(&self, row: usize) -> &'p QueryEntry<'r> {
        self.lookups.entry(self.scope.queries, row)
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml_format.cpp:213-241
    /// The HSP of the Seq-align `align` of the query `row` (`HitGroup::rows`) and the subject
    /// `source` (`build_xml_hsp`), after the reads of its rows' letters that its `CAlnVec` makes
    /// (`LetterCache::read_rows`, then `LetterCache::letters`): NCBI's exception at one ends the
    /// report (`letter_failure`). `slen`: the subject's length that its `Hit` read (`hit_subject`),
    /// the declared one where no map was made then or the subject is the Seq-align's own
    /// (`HitGroup::own`). Its rows' letters and edit operations go to `data`
    /// (`HitData::rows`, `HitData::ops`).
    fn group_hsp(
        &mut self,
        align: &ReadAlign<'r>,
        row: usize,
        HspSubject {
            source,
            nucleotide: subject_na,
            length: slen,
        }: HspSubject<'_>,
        data: &mut HitData,
    ) -> Result<OwnedHsp> {
        let query = (row, self.query(row));
        // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml_format.cpp:143-150, 197-203
        // `IsNa` of the Bioseq handles of the Seq-align's query and subject rows, whatever the
        // program: both make `kIsBlastn` (`XmlHsp::blastn`) of a Seq-align that is no Std-seg
        // (probe `c_n_eaa` of agent 5A4: a BLASTN archive's protein `-subject` Bioseq) and
        // TBLASTX's translated Dense-seg of a Std-seg; each sets the frame of its row of a Std-seg
        // (`XmlHsp::framed`). The query's handle is its row query's, as for its length below.
        let na = [query.1.nucleotide, subject_na];
        let both_na = na[0] && na[1];
        let scores = align.scores().map_err(read_stop)?;
        let raw_score = scores.int_score().map_err(read_stop)?;
        // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml_format.cpp:143-166
        // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:131-154
        // `GetBioseqLength` of each row, read for every HSP before its letters, so that a map
        // which an earlier HSP's read made gives its length (`bioseq_length`); where one throws,
        // NCBI's `catch` adds the HSP as is. NCBI keeps the lengths in a 32-bit signed integer;
        // LOSAT keeps their values, and the frames narrow the query's (`set_translated`). The
        // query is the Seq-align's row query (`HitGroup::rows`), whose Bioseq NCBI's scope gives
        // for its query id: a location's whole sequence.
        let [query_key, subject_key] = row_keys(query, source);
        let declared = [
            (query_key, query.1.length, "a query Bioseq"),
            (subject_key, slen, "a subject Bioseq"),
        ];
        let mut lengths: [SubjectPos; 2] = [0; 2];
        for (length, (key, declared, what)) in lengths.iter_mut().zip(declared) {
            match self.bioseq_length(key, declared, what)? {
                Ok(read) => *length = read,
                Err(_) => return OwnedHsp::caught(align),
            }
        }
        // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml_format.cpp:170-180, 205-206
        // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:158-168, 193-194
        // A Std-seg (`kTranslated`) of a nucleotide query and subject (`both_na`) is TBLASTX's:
        // `CreateTranslatedDensegFromNADenseg`; `kIsBlastn` is `both_na` of a Seq-align that is not.
        // A Std-seg's row without letters converts (`converted_dense_seg`): its range below
        // throws first.
        let translated = align.variant() == "std";
        let ds = align
            .converted_dense_seg(both_na)
            .map_err(caught_read_stop)?;
        // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml_format.cpp:241-246
        // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:229-234
        // NCBI reference (598d8ae6): c++/src/objects/seqalign/Seq_align.cpp:171-230, 262-264, 283-285
        // A Std-seg's `GetSeqStart` and `GetSeqStop` are its `GetSeqRange` (`row_range`), read
        // before the rows' letters, the query row's then the subject row's: a row with no
        // letters throws ("Row is empty"; so does a row whose intervals all run backwards), and
        // so does a row whose first segment is a gap, whose id is then unset and differs from
        // the next segment's ("Row seqids not consistent": `rpstblastn -use_sw_tback` HSPs that
        // start with a gap in the profile row); either ends the report as a letter read's
        // exception does.
        let std_ranges = if translated {
            Some([
                align.row_range(0).map_err(caught_read_stop)?,
                align.row_range(1).map_err(caught_read_stop)?,
            ])
        } else {
            None
        };
        debug_assert_eq!(ds.rows_with_letters(), [true, true], "a row's range read");
        let denseg = pair_denseg(&ds);
        let aln = AlnMap::new_in(&denseg, &mut self.map_bufs).map_err(refused)?;
        self.letters
            .read_rows(&aln, self.scope, query, source, &mut self.made)
            .map_err(letter_failure)?;
        let span = row_extent(&ds, 1);
        let plus = crate::report::query_anchored::pair_plus(ds.strands, ds.first_minus);
        let row_letters = self
            .letters
            .letters(
                span,
                Some(plus),
                self.codes.display_for_widths(ds.widths),
                self.scope,
                self.inputs,
                source,
                query,
            )
            .map_err(letter_failure)?;
        let scores = HspScores {
            score: raw_score,
            bit_score: scores.bit_score,
            evalue: scores.evalue,
            alignment_identities: scores.int_num_ident().map_err(read_stop)?,
        };
        // `GetWholeAlnSeqString` of the query row, then of the subject row.
        let mut row_into = |row: usize| {
            let start = data.rows.len();
            aln.aln_letters_into(row, &row_letters, &mut data.rows)
                .map(|()| start..data.rows.len())
                .map_err(|error| row_string_end(&error, row, &self.codes))
        };
        let qrow = row_into(0)?;
        let srow = row_into(1)?;
        let mut hsp = build_xml_hsp(
            &ds,
            &aln,
            std_ranges,
            scores,
            both_na && !translated,
            [qrow, srow],
            (align.variant() != "dendiag").then_some(&mut data.ops),
        )?;
        if translated {
            hsp.set_translated(na, ds.strands, ds.widths[0], lengths);
        }
        if query_row_holds_no_position(&aln) {
            hsp.query_step = 0;
        }
        Ok(hsp)
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnmap.cpp:410-412
// NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnmap.cpp:433-435
// NCBI reference (598d8ae6): c++/include/objtools/alnmgr/alnmap.hpp:665-681
/// Whether no position lies in the query row of `aln`, so that no mask is shown in it
/// (`XmlHsp::query_step` 0). The masks map their positions through the row's range in the
/// Dense-seg, `GetSeqStart` of its first segment with letters and `GetSeqStop` of its last, which
/// NCBI compares as `TSignedSeqPos`, a 32-bit `int` (the query's rule, `AlignRow::signed_pos`):
/// a row whose start is then past its stop holds no position. Such a row ends at 2^31 or past it
/// (its start lies below 2^31, `check_pair`, and its stop as an `int` is negative, or below its
/// start where the stop is 2^32 or more), or its segments run against its strand (from its high
/// end without a minus strand, from its low end on the minus strand), or its one segment with
/// letters has length 0 (the last two: an archive's, of any program; no search makes one).
fn query_row_holds_no_position(aln: &AlnMap<'_>) -> bool {
    let signed = |pos: u64| AlignRow::Query.signed_pos(pos as i64);
    signed(aln.seq_start(0)) > signed(aln.seq_stop(0))
}

/// The fields of one `XmlHsp`, its rows and edit operations at ranges of its `HitData`. The
/// frames (-3 to 3, `translation_frame`) are held in a byte each, so that an HSP keeps dev's
/// 120 bytes with its 64-bit subject range (`hit_from`, `hit_to`).
struct OwnedHsp {
    score: i32,
    bit_score: f64,
    evalue: f64,
    query_from: i32,
    query_to: i32,
    hit_from: SubjectPos,
    hit_to: SubjectPos,
    query_frame: i8,
    hit_frame: i8,
    framed: [bool; 2],
    /// The letters of the query row in `HitData::rows`.
    qrow: Range<usize>,
    /// The letters of the subject row in `HitData::rows`.
    srow: Range<usize>,
    /// Its edit operations in `HitData::ops`; `None` where it writes none (`XmlHsp::ops`).
    ops: Option<Range<usize>>,
    query_first: i32,
    query_step: i32,
    blastn: bool,
    alignment_identities: i32,
    /// NCBI's scope gets no Bioseq, or no length, of one of its rows (`OwnedHsp::caught`): the
    /// report writes the HSP as NCBI's `catch` does (`HspSink::caught_hsp`).
    caught: bool,
}

impl OwnedHsp {
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml_format.cpp:152-165
    /// The HSP of `align` added as is, of its scores only (`XmlHsp::unaligned`): where NCBI's
    /// report gets no Bioseq or length of its rows (the `catch` of `GetBioseqLength`).
    fn caught(align: &ReadAlign<'_>) -> Result<Self> {
        let scores = align.scores().map_err(read_stop)?;
        Ok(OwnedHsp::unaligned(HspScores {
            score: scores.int_score().map_err(read_stop)?,
            bit_score: scores.bit_score,
            evalue: scores.evalue,
            alignment_identities: scores.int_num_ident().map_err(read_stop)?,
        }))
    }

    /// The HSP of `scores` alone, without rows.
    fn unaligned(scores: HspScores) -> Self {
        OwnedHsp {
            score: scores.score,
            bit_score: scores.bit_score,
            evalue: scores.evalue,
            query_from: 0,
            query_to: 0,
            hit_from: 0,
            hit_to: 0,
            query_frame: 0,
            hit_frame: 0,
            framed: [false, false],
            qrow: 0..0,
            srow: 0..0,
            ops: None,
            query_first: 0,
            query_step: 1,
            blastn: false,
            alignment_identities: scores.alignment_identities,
            caught: true,
        }
    }

    /// Writes the HSP, its rows and edit operations in `data`, through `hsp_sink`; as `caught`
    /// writes it where NCBI's scope gets no Bioseq of its query (`conflicted`,
    /// `HeldPlace::conflicted`), which a held report knows only after its HSPs are made.
    #[inline]
    fn write(
        &self,
        hsp_sink: &mut crate::report::blast_xml::writer::HspSink<'_>,
        data: &HitData,
        conflicted: bool,
    ) -> Result<()> {
        let hsp = self.as_xml_hsp(data);
        if self.caught || conflicted {
            hsp_sink.caught_hsp(&hsp)
        } else {
            hsp_sink.hsp(&hsp)
        }
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml_format.cpp:85-97, 254-268
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:247-259
    /// Sets the frames of a translated HSP (a Std-seg's), whose positions are the Std-seg's
    /// (`GetSeqStart` / `GetSeqStop`, the record's nucleotides of a translated row, lower first):
    /// the frame of each nucleotide row (`na`) by the strand of the Dense-seg's row (`strands`)
    /// and the row's length that the HSP read (`lengths`, `GetBioseqLength`, as the row holds it:
    /// `AlignRow::signed_pos`), as the search programs' reports write them, and the frames as set
    /// (`framed`); and of a query row of codons (`query_width` 3), the walk of its residues, from
    /// the highest nucleotide on the minus strand (`XmlHsp::query_first`).
    fn set_translated(
        &mut self,
        na: [bool; 2],
        strands: [Strand; 2],
        query_width: u32,
        lengths: [SubjectPos; 2],
    ) {
        // The query's positions and length are NCBI's `int`s (the frame's arithmetic is theirs);
        // the subject's positions and length are their values (line RG-D2 item ls), so that a
        // minus-strand subject's frame counts from its true length, as the searches' do.
        let ends: [(SubjectPos, SubjectPos); 2] = [
            (self.query_from.into(), self.query_to.into()),
            (self.hit_from, self.hit_to),
        ];
        let frames: [i8; 2] = std::array::from_fn(|row| {
            let (from, to) = ends[row];
            if na[row] {
                let length = AlignRow::of(row).signed_pos(lengths[row]);
                // -3 to 3.
                translation_frame(strands[row] != Strand::Minus, from, to, length) as i8
            } else {
                0
            }
        });
        [self.query_frame, self.hit_frame] = frames;
        self.framed = na;
        if query_width == 3 {
            let plus = strands[0] != Strand::Minus;
            self.query_first = if plus { self.query_from } else { self.query_to } - 1;
            self.query_step = if plus { 3 } else { -3 };
        }
    }

    fn as_xml_hsp<'a>(&'a self, data: &'a HitData) -> XmlHsp<'a> {
        XmlHsp {
            score: self.score,
            bit_score: self.bit_score,
            evalue: self.evalue,
            query_from: self.query_from,
            query_to: self.query_to,
            hit_from: self.hit_from,
            hit_to: self.hit_to,
            query_frame: self.query_frame.into(),
            hit_frame: self.hit_frame.into(),
            framed: self.framed,
            qrow: &data.rows[self.qrow.clone()],
            srow: &data.rows[self.srow.clone()],
            ops: self.ops.clone().map(|ops| &data.ops[ops]),
            query_first: self.query_first,
            query_step: self.query_step,
            blastn: self.blastn,
            alignment_identities: self.alignment_identities,
        }
    }
}

/// The scores of one HSP as NCBI's XML reports write them (`int` score and identities).
#[derive(Clone, Copy)]
struct HspScores {
    score: i32,
    bit_score: f64,
    evalue: f64,
    alignment_identities: i32,
}

/// Builds one `OwnedHsp` from `PairDenseg`, applying NCBI's XML reverse rule (`first_minus`), of
/// the rows whose letters are at `rows` (query, subject: `OwnedHsp::qrow`, `srow`); with `ops`
/// (`None` for a Dense-diag, which writes no edit operations) the Dense-seg's edit operations,
/// added to it (`OwnedHsp::ops`).
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml_format.cpp:213-241
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:198-235
fn build_xml_hsp(
    ds: &PairDenseg,
    aln: &AlnMap<'_>,
    std_ranges: Option<[(u64, u64); 2]>,
    scores: HspScores,
    blastn: bool,
    rows: [Range<usize>; 2],
    ops: Option<&mut Vec<GapEditOp>>,
) -> Result<OwnedHsp> {
    let HspScores {
        score,
        bit_score,
        evalue,
        alignment_identities,
    } = scores;
    let [qrow, srow] = rows;

    // NCBI reference (598d8ae6): c++/src/objects/seqalign/Dense_seg.cpp:165-238
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml_format.cpp:228-259
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:216-247
    // `GetSeqStart` / `GetSeqStop` of the Seq-align plus one: a Std-seg's `GetSeqRange`
    // (`std_ranges`), else the Dense-seg's (`AlnMap::seq_start` / `seq_stop`: a row's positions
    // do not change with the order of its segments). The query's: NCBI's unsigned `TSeqPos`
    // stored in an `int`, wrapping where the row ends at 2^31 or past (AGENTS.md); the subject's:
    // their values past 2^31 (`AlignRow`; line RG-D2 item ls, Owner 2026-11-30 Q-LS-OUT=A).
    let [(q_start, q_stop), (s_start, s_stop)] = std_ranges.unwrap_or_else(|| {
        [
            (aln.seq_start(0), aln.seq_stop(0)),
            (aln.seq_start(1), aln.seq_stop(1)),
        ]
    });
    let query_from = query_one_based(q_start);
    let query_to = query_one_based(q_stop);
    let mut hit_from: SubjectPos = AlignRow::Subject.one_based(s_start);
    let mut hit_to: SubjectPos = AlignRow::Subject.one_based(s_stop);
    // Frames 1 and the minus subject's range reversed for a `kIsBlastn` HSP (`blastn`), else 0.
    let (query_frame, hit_frame) = if blastn {
        if ds.first_minus {
            std::mem::swap(&mut hit_from, &mut hit_to);
            (1, -1)
        } else {
            (1, 1)
        }
    } else {
        (0, 0)
    };

    let ops = match ops {
        None => None,
        Some(ops) => {
            let start = ops.len();
            push_edit_ops(ds, ops)?;
            Some(start..ops.len())
        }
    };

    Ok(OwnedHsp {
        score,
        bit_score,
        evalue,
        query_from,
        query_to,
        hit_from,
        hit_to,
        query_frame,
        hit_frame,
        framed: [false, false],
        qrow,
        srow,
        ops,
        query_first: aln.seq_start(0) as i32,
        query_step: 1,
        blastn,
        alignment_identities,
        caught: false,
    })
}

/// The edit operations of the Dense-seg `ds` (in the order of NCBI's XML reverse rule,
/// `first_minus`), added to `ops`.
fn push_edit_ops(ds: &PairDenseg, ops: &mut Vec<GapEditOp>) -> Result<()> {
    let lens = ds.lens();
    let segs = lens.len();
    for idx in 0..segs {
        let seg = if ds.first_minus { segs - 1 - idx } else { idx };
        let len = lens[seg];
        let op = match (ds.has_letters(seg * 2), ds.has_letters(seg * 2 + 1)) {
            (true, true) => GapEditOp::Sub(len),
            (false, true) => GapEditOp::Del(len),
            (true, false) => GapEditOp::Ins(len),
            (false, false) => {
                return Err(refused("a Dense-seg segment without letters in either row"));
            }
        };
        ops.push(op);
    }
    Ok(())
}

// NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnvec.cpp:893-904
// NCBI reference (598d8ae6): c++/src/objects/seqfeat/Genetic_code_table.cpp:554-557
/// How `GetWholeAlnSeqStrings` of the row `row` ends the HSP (it ends only where it translates
/// a row, with the report's `codes`): NCBI's exception (`translation_failure`: TBLASTX's
/// Seq-align of a BLASTN archive, whose database code is 0, and every translated row of the
/// XML2 and JSON reports of a program that translates neither side), which the XML report
/// catches (`CaughtException`).
fn row_string_end(error: &std::io::Error, row: usize, codes: &GeneticCodes) -> anyhow::Error {
    match crate::report::tabular_seqalign::translation_failure(error, row, codes)
        .or_else(|| crate::ncbi_exception::NcbiException::of_io_error(error).cloned())
    {
        Some(exception) => CaughtException(exception).into(),
        None => refused("an alignment row whose letters do not read"),
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:233-234, 720-737
// NCBI reference (598d8ae6): c++/src/algo/blast/format/data4xml2format.cpp:344-356
/// The genetic codes that the report translates its HSPs' rows with: BLAST XML's are the
/// formatter's (`m_QueryGenCode`, `m_DbGenCode`: `tabular::genetic_codes`); the XML2 and JSON
/// report data's are 0 for a side that the first object's program does not translate
/// (`Blast_QueryIsTranslated`: BLASTX, TBLASTX, RPS-TBLASTN; `Blast_SubjectIsTranslated`:
/// TBLASTN, TBLASTX, PSI-TBLASTN).
fn report_genetic_codes(options: &BuiltOptions, xml2: bool) -> GeneticCodes {
    let codes = super::tabular::genetic_codes(options);
    if !xml2 {
        return codes;
    }
    let [query, db] = codes.numbers;
    let query_translated = matches!(
        options.program,
        EProgram::Blastx | EProgram::Tblastx | EProgram::RpsTblastn
    );
    let subject_translated = matches!(
        options.program,
        EProgram::Tblastn | EProgram::Tblastx | EProgram::PsiTblastn
    );
    GeneticCodes::new(
        if query_translated { query } else { 0 },
        if subject_translated { db } else { 0 },
    )
}

/// Writes the document's prolog `bytes` (`PrintProlog`) into the stream, as the search programs
/// write theirs (one insertion, in `Site::Report`).
fn flush_prolog(bytes: &[u8], output: &mut Output<'_>, diag: &mut Diag) -> Result<()> {
    if bytes.is_empty() {
        return Ok(());
    }
    output.write_structured(bytes, &HitPosts::default(), 0, diag)
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:517-524
/// Writes `report`, a query's report or the document's end, with its posts `hit_posts`
/// (`Output::write_structured`). The exception of a 13 or 14 side file that ends the run
/// (`DocumentPosts::ends_run`), a serial exception (`serial_end`, `archive::is_serial_exception`:
/// `CSerialException` and its subclasses, such as the `CInvalidChoiceSelection` of a subject
/// whose lookup throws on its id), leaves NCBI's formatting loop through its `catch` of serial
/// exceptions: `Invalid input format for BLAST Archive.`, exit
/// status 1. A failure of the stream is the stream's (`Output::end_object`).
fn flush_hit_posts(
    report: &[u8],
    hit_posts: &HitPosts<'_>,
    query: usize,
    serial_end: bool,
    output: &mut Output<'_>,
    diag: &mut Diag,
) -> Result<()> {
    flush_report_end(
        report,
        hit_posts,
        query,
        serial_end,
        &mut PartCarry::default(),
        output,
        diag,
    )
}

/// `flush_hit_posts` of the last part of a report whose parts before were written as they were
/// made (`HitSink::drain`, `Output::write_structured_part`), ending in `carry`.
fn flush_report_end(
    report: &[u8],
    hit_posts: &HitPosts<'_>,
    query: usize,
    serial_end: bool,
    carry: &mut PartCarry,
    output: &mut Output<'_>,
    diag: &mut Diag,
) -> Result<()> {
    let written = output.write_structured_part(report, hit_posts, query, carry, true, diag);
    match written {
        Err(error) if serial_end && error.downcast_ref::<io::Error>().is_none() => {
            Err(invalid_archive())
        }
        written => written,
    }
}

#[cfg(test)]
#[path = "structured_tests.rs"]
mod tests;
