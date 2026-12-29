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
use std::rc::Rc;
use std::sync::Arc;

use anyhow::Result;
use rustc_hash::{FxHashMap, FxHashSet};

use super::align_rows::{AlignRows, Asked, NumberedRows};
use super::archive::{
    cerr_line, check_queries, invalid_archive, is_serial_exception, post_line, prune_seqalign_len,
    psi_round, stop_error, Output,
};
use super::formatter_options::FormatterOptions;
use super::pairwise::{covered_program, UNCOVERED_PROGRAM};
use super::refusals::{Refusal, STRUCTURED_FORMATS};
use super::search_program::{formatter_program, program_type};
use super::tabular::{
    hit_ids, object_queries, prefetch_object, row_keys, scope_index, shown_of, start_handles_of,
    title_may_bind, BindAnswer, BioseqKey, DatabaseBioseq, Handles, IdEntry, KeptAnswers,
    LetterCache, LetterEnd, LoaderRun, LocatedHandles, MadeMaps, ObjectInputs, PrefetchAligns,
    PrefetchRead, QueriesAlone, QueryBinds, QueryEntry, QueryIds, QueryLookups, QueryPick, RowIds,
    ScopeBioseqs, ScopeHandle, ScopeInputs, SubjectRead, SubjectSource, Subjects, TitleBinds,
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
use crate::ncbi_exception::NcbiException;
use crate::report::archive::bioseq::SeqLocStrand;
use crate::report::archive::read::options::{BuiltOptions, EProgram};
use crate::report::archive::read::queries::RenderError;
use crate::report::archive::read::request::{Bioseq, Queries, Subject};
use crate::report::archive::read::results::{MaskRange, Results};
use crate::report::archive::read::seq_loc_id;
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
use crate::report::serial::asn_types::compact::CompactValues;
use crate::report::serial::asn_types::read::SeqIdsRead;
use crate::report::serial::asn_types::table::member;
use crate::report::serial::asn_types::view::V;
use crate::report::serial::asn_types::Value;
use crate::report::serial::seqalign::Strand;
use crate::report::serial::seqalign_read::{iter_set, read_set, PairDenseg, ReadAlign, ReadStop};
use crate::report::tabular_seqalign::GeneticCodes;
use crate::report::tabular_seqalign::{pair_denseg, row_extent};
use crate::seqdb::{SeqDb, SeqType};
use crate::seqid::defline_set::{compare, Sic};
use crate::seqid::mask_handle::{with_handle_key, UnpackedAccessions};
use crate::seqid::relation::{
    asks_name_blockers, has_handle, index_keys, weak_keys, AddedHandles, Finds, HandleRanks,
    NameBlockers, OwnKeys, ScopeIndex,
};
use crate::seqid::ParsedSeqId;
use crate::writedb::deflines::decode_request_deflines;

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
/// Where the XML2/JSON writer holds reports back (`holds`), a result whose query id (of
/// `result_ids`, in order) joins the held report ([`joins_held`]; `held`: the first result's query
/// id of the report held at the object's start) looks no query up: it is not refused and takes its
/// own (rows `wkfl3_L1RsP_*` of line RG-F3 item WKF-L3, WKFL3-17k4); each other result starts the
/// held report.
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2376-2391
fn shown_or_refused<'i>(
    shown: Vec<Option<usize>>,
    result_ids: impl IntoIterator<Item = Option<&'i ParsedSeqId>>,
    holds: bool,
    mut held: Option<&'i ParsedSeqId>,
) -> Result<Vec<usize>> {
    let mut result_ids = result_ids.into_iter();
    (shown.into_iter().enumerate())
        .map(|(q, s)| {
            let result_id = result_ids.next().flatten();
            if holds {
                if joins_held(held, result_id) {
                    return Ok(s.unwrap_or(q));
                }
                held = result_id;
            }
            s.ok_or_else(|| refused("a query Bioseq whose best Seq-id is no query's first Seq-id"))
        })
        .collect()
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_options_cxx.cpp:862-872
/// The program type of the XML2/JSON report data of the program `program` (`Xml2Run::program_type`),
/// whose iterative types hold the reports back (`Xml2Run::holds_back`).
fn xml2_program_type(program: EProgram) -> Option<ProgramType> {
    match program {
        EProgram::PsiBlast | EProgram::DeltaBlast => Some(ProgramType::PsiBlast),
        EProgram::PsiTblastn => Some(ProgramType::PsiTblastn),
        _ => None,
    }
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
#[derive(Clone)]
struct StaleQuery {
    id: Vec<u8>,
    title: Vec<u8>,
    fasta_id: Vec<u8>,
    len: i32,
    seq_id: Option<ParsedSeqId>,
    /// The results' query id (`ends_held`, [`StaleQuery::result_id`]) where it is another id than
    /// `seq_id`; `None` where it is the same id as `seq_id` (the same object, as a query Bioseq
    /// shown for its own result, or an id equal to it in every field, as a location's id that is
    /// its Bioseq's best id: every reader reads the two alike). Boxed: the field of a query
    /// without one is a pointer's width.
    result_id: Option<Box<ParsedSeqId>>,
    /// The location of the query that the report shows (`shown_of`) where a `-subject` Bioseq
    /// gives its sequence, which NCBI's report looks up (`QueryScope::query_lookup`); `None` for any
    /// other query. Boxed as `result_id`.
    location: Option<Box<ParsedSeqId>>,
    /// Whether the shown query is a whole location or a query Bioseq, whose `len` the scope gives
    /// (an interval's is its own, `location_length`): a held report's is that of the scope of its
    /// flush (`Document::rebind_held`, [`HeldReport::flushed_len`]).
    whole: bool,
}

impl StaleQuery {
    /// A query's summary whose results' query id is `result_id` (kept only where it is another id
    /// than `seq_id`, the field's rule) and whose shown query's `-subject` location is `location`,
    /// a whole location where `whole`.
    fn new(
        identity: QueryIdentity<'_>,
        len: i32,
        result_id: Option<&ParsedSeqId>,
        location: Option<&ParsedSeqId>,
        whole: bool,
    ) -> Self {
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
            location: location.map(|id| Box::new(id.clone())),
            whole,
        }
    }

    /// The Seq-id that the report's lookup of its query asks (`QueryScope::query_lookup`): its
    /// `-subject` location's, else the query's own.
    fn lookup_id(&self) -> Option<&ParsedSeqId> {
        self.location.as_deref().or(self.seq_id.as_ref())
    }

    /// What the report's lookup of its query finds in the scope `scope` of the object whose table
    /// is `table`: a location's Seq-id is one that the `-subject` Bioseqs hold (`location`).
    fn looked_up(&self, scope: &QueryScope<'_, '_>, table: &Handles) -> QueryLookup {
        let asked = self.lookup_id().map(|id| (None, id));
        scope.query_lookup(asked, |_| self.location.is_some(), table)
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
    thrown: Option<NcbiException>,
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

/// One iteration or `-subject` search of an XML2/JSON query whose `Hit`s are made
/// (`HspMaker::fill_hits`), written at once or at the flush of the currently held query
/// (`HeldReport::made`, `flush_held_iters`).
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2358-2403
// NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:482-487
struct HeldIter<'n> {
    /// The query's ids and names: borrowed from the object's query (`stale_queries`), or those
    /// that a report kept past its object owns (`HeldReport::query`). Its results' query id
    /// (`StaleQuery::result_id`, `CSearchResults::GetSeqId`) names its result set; each
    /// Seq-align's own query id decides its HSP (`group_set`).
    query: Cow<'n, StaleQuery>,
    /// The report's `query_len` (`HeldReport::flushed_len`, or the query's own).
    len: i32,
    stats: XmlStats,
    masks: Vec<QueryMask>,
    result: ResultSet,
    hits: Vec<HeldHit<'n>>,
    /// The HSPs and rows of `hits`.
    data: HitData,
    /// Whether the report's object made them ([`HeldSet::Made`]), not its flush.
    made_before: bool,
}

impl HeldIter<'_> {
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml_format.cpp:152-165
    /// Leaves the HSPs that the report's object made only their scores, where the lookup of its
    /// query conflicts at the flush: each is then the `catch`'s, as `group_set` groups one at the
    /// flush.
    fn conflict(&mut self) {
        if self.made_before {
            for hsp in &mut self.data.hsps {
                let scores = HspScores {
                    score: hsp.score,
                    bit_score: hsp.bit_score,
                    evalue: hsp.evalue,
                    alignment_identities: hsp.alignment_identities,
                };
                *hsp = OwnedHsp {
                    caught: true,
                    ..OwnedHsp::unaligned(scores)
                };
            }
        }
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2358-2403
// NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:482-487
/// One iteration or `-subject` search of the currently held XML2/JSON query (`holds_back()`):
/// its query (`query`: borrowed from its object's queries while the object is formatted, owned
/// once kept past it), statistics, masks and result, and its result set (`set`), whose
/// `Hit`s NCBI makes at the report's flush (`x_PrintXML2Report` / `PrintEpilog`), in the scope
/// that the flush finds (line RG-F3 item WKF-L3, review 7 M-2 and L-3, decision D93-3).
struct HeldReport<'q> {
    query: Cow<'q, StaleQuery>,
    stats: XmlStats,
    masks: Vec<QueryMask>,
    result: ResultSet,
    set: HeldSet,
}

/// The result set of a held report ([`HeldReport`]).
enum HeldSet {
    /// An Error object's result: no Seq-aligns.
    Empty,
    /// The result set `q` of the object that `Document::object` formats, whose `Hit`s its flush
    /// makes of the object's groups of it.
    Object(usize),
    /// Kept past its object (D93-5): a compact copy of each Seq-align that its pruning reads,
    /// with the value's type, and the query that its rows read ([`HeldQuery`]); the flushing
    /// object looks its rows up first (`PrefetchAligns::held`) and groups it in its own scope
    /// (cells `Fe1_15`, `Fe1_16`, `Fq_15` of WKFL3-17c of line RG-F3 item WKF-L3, NCBI BLAST+
    /// 2.17.0, rc 0, each twice); and the Seq-ids of those Seq-aligns (`ids`, each once), which
    /// the flushing object's scope asks the earlier objects' query Bioseqs for
    /// ([`EarlierStore::found`]).
    Kept {
        aligns: CompactValues,
        query: HeldQuery,
        ids: Box<[ParsedSeqId]>,
    },
    /// Its `Hit`s, made in its object where a title may have bound Seq-ids before
    /// ([`TitleBinds`]), as before #2021: the flushing object's lookups are then not known.
    Made {
        hits: Vec<HeldHit<'static>>,
        data: HitData,
    },
}

/// The query whose sequence the rows of a result set kept past its object read
/// ([`HeldSet::Kept`]), a query of the flushing object's scope after its own: an earlier
/// object's query Bioseq (`Earlier`, its position in the document's store of them,
/// [`EarlierStore`]: object 1's, then the compact ones of objects 2..N), the `-subject` Bioseq of
/// a query location (`Subject`: the position `taken`, and where several hold the location's
/// Seq-id all of them, `holders`, of which the flushing object's scope may take another,
/// `ScopeBioseqs::subject_holders`), or none: a database's sequence, which the rows' lookups find in
/// the database.
enum HeldQuery {
    None,
    Earlier(usize),
    Subject { taken: usize, holders: Vec<usize> },
}

impl<'q> HeldReport<'q> {
    /// Takes the `Hit`s that the report's object made ([`HeldSet::Made`]), if it did.
    fn take_made(&mut self) -> Option<(Vec<HeldHit<'static>>, HitData)> {
        if let HeldSet::Made { hits, data } = &mut self.set {
            return Some((std::mem::take(hits), std::mem::take(data)));
        }
        None
    }

    /// The report kept past its object, which owns its query.
    fn into_owned(self) -> HeldReport<'static> {
        HeldReport {
            query: Cow::Owned(self.query.into_owned()),
            stats: self.stats,
            masks: self.masks,
            result: self.result,
            set: self.set,
        }
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:582-596
    // NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:2935-2969
    /// The report's `query_len` at its flush in the scope `scope` (NCBI's `sequence::GetLength`
    /// of its query location then): of a whole `-subject` location whose lookup there finds two
    /// copies of the `-subject` Bioseqs (`ScopeBioseqs::location_conflict`), the length that the
    /// data source gives, as of a location of the flushing object (`located_queries`); refused
    /// where NCBI picks that by memory addresses; else the length of its own object's scope
    /// (rows `wkfl3_F3x_15`, `wkfl3_F3y_15` of line RG-F3 item WKF-L3: NCBI BLAST+ 2.17.0 writes
    /// the length of the Bioseq that the ranks of object 1's records order last, in both of the
    /// report's `Search`es).
    fn flushed_len(&self, scope: &ScopeBioseqs<'_, '_>) -> Result<i32> {
        let conflict = (self.query.location.as_deref())
            .filter(|_| self.query.whole)
            .and_then(|location| scope.location_conflict(location));
        match conflict {
            None => Ok(self.query.len),
            Some((_, true)) => Err(refused(&format!(
                "a query location whose id names several -subject Bioseqs, {}",
                crate::seqid::relation::PICKED_BY_ADDRESS
            ))),
            Some((source, false)) => Ok(scope.subjects[source].length().unwrap_or(0) as i32),
        }
    }

    /// The report with its `query_len` `len`, its `Hit`s `hits` and their HSPs and rows `data`,
    /// made at its flush.
    fn made(self, len: i32, hits: Vec<HeldHit<'q>>, data: HitData) -> HeldIter<'q> {
        HeldIter {
            query: self.query,
            len,
            stats: self.stats,
            masks: self.masks,
            result: self.result,
            hits,
            data,
            made_before: false,
        }
    }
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
    /// The scope inputs of an object of the document (a search object's, or the Error object's
    /// whose flush makes held `Hit`s, `made_at_error`): the run's `run` with the document's, and
    /// whether the object's own queries are a `seq-loc-list` (`ObjectInputs::seq_loc_list`).
    fn object_inputs<'h>(&'h self, run: RunInputs<'h>, seq_loc_list: bool) -> ObjectInputs<'h> {
        ObjectInputs {
            settings: run.settings,
            options: run.options,
            believe: self.believe,
            choice: &self.choice,
            formatter: &self.formatter,
            matrix_name: self.matrix_name.as_deref().map(str::as_bytes),
            hitlist: self.hitlist,
            database: run.database.map(|db| (self.db_name.as_slice(), db)),
            taxdb: run.taxdb,
            loaders: run.loaders,
            iteration: run.iteration,
            subject_index: run.subject_index,
            seq_ids: run.seq_ids,
            seq_loc_list,
        }
    }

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
    /// The Seq-ids of XML2/JSON's cumulative `CScope` of the queries and the `-subject` Bioseqs
    /// that object 1's query locations took (`QueryScope`, [`ScopeIds`]).
    scope_ids: ScopeIds,
    /// The `-subject` Bioseqs (positions in `head.subjects`) that the row lookups of the objects
    /// before noted (`ScopeBioseqs::untitled_ties`), XML2/JSON only: NCBI formats every object in
    /// one scope there, which keeps the Seq-id that a lookup bound to an earlier added Bioseq, so
    /// a later object that makes the title of one of these warns about it, which LOSAT does not
    /// write (`ScopeBioseqs::carry_untitled_ties`; at `-outfmt 5` each object has a scope of its
    /// own, and NCBI does not warn).
    subject_ties: Vec<usize>,
    /// The query Bioseqs of the objects formatted so far that XML2/JSON's one scope keeps for
    /// the objects after them, with the index of their Seq-ids ([`EarlierStore`]).
    earlier: EarlierStore,
    /// The handles that XML2/JSON's one scope keeps for the `-subject` Bioseqs
    /// (`QueryScope::query_lookup`).
    bindings: ScopeBindings,
    /// Iterations / `-subject` searches of the currently held XML2/JSON query (`holds_back()`)
    /// kept past their objects, which own their queries; an object's own borrow
    /// `stale_queries` while it is formatted.
    held_iters: Vec<HeldReport<'static>>,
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

/// Per-object inputs when formatting an object into an already-open `Document`: the run's
/// (`run`), and the object's queries, service and results, with the result sets, Seq-aligns and
/// masks read from them.
pub(super) struct ObjectArgs<'a> {
    pub(super) queries: &'a Queries,
    pub(super) service: &'a [u8],
    pub(super) results: &'a Results,
    pub(super) sets: &'a [Range<usize>],
    pub(super) alignments: &'a [V<'a>],
    pub(super) masks: &'a [Vec<MaskRange<'a>>],
    pub(super) run: RunInputs<'a>,
}

/// What formatting an object into the open `Document` reads of the run, a search object's and an
/// Error object's alike (`DocHead::object_inputs`): the settings, the first search object's
/// options, its database, the taxonomy database, the loaders, the iteration, outfmt 7's
/// subject index and what the reader saw of the object's Seq-ids.
#[derive(Clone, Copy)]
pub(super) struct RunInputs<'a> {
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
/// `tabular::bioseq_titles`, + `GetSeqIdString`); where the title throws, the `catch`'s id, the
/// FASTA form of `catch_id` (the report's query Seq-id, `located_identity`).
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml_format.cpp:552-566
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:585-596
fn xml_query_identity(
    bioseq: Bioseq<'_>,
    catch_id: Option<&ParsedSeqId>,
) -> Result<(Vec<u8>, Vec<u8>)> {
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
            if let Some(id) = catch_id {
                crate::seqid::label::fasta(id, &mut fallback);
            }
            Ok((fallback, Vec::new()))
        }
    }
}

/// A query's XML id, title, the FASTA form of the report's query Seq-id (the id that NCBI's
/// `catch` writes) and its best id (`located_identity`).
type QueryIdentity<'q> = (Vec<u8>, Vec<u8>, Vec<u8>, Option<&'q ParsedSeqId>);

/// The XML query id and title (`xml_query_identity`), the FASTA form of the report's query
/// Seq-id (`q_loc`'s: the shown query's location `location` where it is one, else the id in
/// NCBI's query vector `vector_id` of a query Bioseq, else the best id; the id that NCBI's
/// `catch` writes where the report's lookup or title throws) and that id where `location` is
/// none (the report's lookup's: `StaleQuery::seq_id`), else the best id
/// of the query `query`: of its Bioseq (a query Bioseq, the `-subject` Bioseq of a location), of
/// the Bioseq that the database's loader makes for a location (the ids and title of its
/// definition line, `ParsedSubject::bioseq_title`), or for a location of a local id that no place
/// holds the id in FASTA form and no title (`GetSeqIdString` and `GenerateDefline` of the null
/// Bioseq handle are not reached: NCBI's report catches their throw; probe rows `l5_loc_lcl_c_*`
/// of line RG-F3 item 5L).
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml_format.cpp:552-566
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:585-596
fn located_identity<'q>(
    query: &'q QueryEntry<'_>,
    location: Option<&ParsedSeqId>,
    vector_id: Option<&'q ParsedSeqId>,
    protein: bool,
) -> Result<QueryIdentity<'q>> {
    let fasta_of = |best: Option<&ParsedSeqId>| {
        let mut fasta_id = Vec::new();
        if let Some(id) = location.or(best) {
            crate::seqid::label::fasta(id, &mut fasta_id);
        }
        fasta_id
    };
    if let Some(bioseq) = query.bioseq() {
        let best = bioseq.best_id();
        let seq_id = if location.is_some() {
            best
        } else {
            vector_id.or(best)
        };
        let (id, title) = xml_query_identity(bioseq, location.or(seq_id))?;
        return Ok((id, title, fasta_of(seq_id), seq_id));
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
        let report_format =
            ReportFormat::from_number(args.choice.number).expect("checked by is_structured");
        let xml2_kind = Xml2Kind::of(report_format);
        // A result of object 1 that shows no query (`shown_or_refused`; none is held before it),
        // before the prolog: its queries are the request's Bioseqs (no earlier object's scope
        // resolves them), kept for object 1's `object`.
        let obj1 = if matches!(args.queries, Queries::SeqLocList(_)) {
            None
        } else {
            let ids: Vec<QueryIds<'q>> = args
                .queries
                .bioseqs()
                .into_iter()
                .map(QueryEntry::request_bioseq_ids)
                .collect();
            let iterative = xml2_program_type(program).is_some_and(ProgramType::is_iterative);
            let holds = xml2_kind.is_some()
                && crate::report::blast_xml2::reports_held(args.subjects.is_some(), iterative);
            let result_ids = ids.iter().map(|ids| ids[1]);
            let shown = shown_or_refused(shown_of(&ids), result_ids, holds, None)?;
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
                    program_type: xml2_program_type(program),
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
                scope_ids: ScopeIds::default(),
                subject_ties: Vec::new(),
                earlier: EarlierStore::default(),
                bindings: ScopeBindings::default(),
                held_iters: Vec::new(),
                buf,
                hit_data: HitData::default(),
            },
            obj1,
        ))
    }

    /// Retains object 1's query Bioseqs for XML2/JSON cumulative `CScope::AddScope` resolution
    /// on objects 2..N (XML5 resets `scope` per object and needs none).
    // NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:482-487
    pub(super) fn remember_obj1_queries(&mut self, queries: Queries) {
        if self.writer.is_xml2() {
            self.obj1_queries = Some(queries);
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
    /// 1 with what `open` asked of its query Bioseqs (`obj1`); the archive's last object (`last`)
    /// flushes the held XML2/JSON report at its end, in its scope (`PrintEpilog`).
    pub(super) fn object(
        &mut self,
        args: &ObjectArgs<'_>,
        obj1: Option<Obj1Queries<'_>>,
        last: bool,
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
        // NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:486-488
        // and add the `-subject` scope again (`ScopeBindings::readded`).
        if self.obj1_queries.is_some() {
            self.earlier.index_obj1(self.obj1_queries.as_ref());
            self.bindings.readded = true;
        }
        let own_bioseqs = OwnQueries::new(request_queries.bioseqs(), self.earlier.len());
        if self.obj1_queries.is_some() {
            self.earlier.index_own(&own_bioseqs.bioseqs);
        }
        let is_xml2 = self.writer.is_xml2();
        let subject_bioseqs = self
            .head
            .subjects
            .as_ref()
            .map(Subject::bioseqs)
            .unwrap_or_default();
        // XML2/JSON objects 2..N: the one scope keeps object 1's query and `-subject` Bioseqs, so
        // the ranks of their records order this object's handles too (D93-4).
        if let Some(obj1) = &self.obj1_queries {
            args.run.loaders.keep_first_ranks(obj1, &subject_bioseqs);
        }
        let bioseqs =
            (request_queries.bioseqs().into_iter()).chain(subject_bioseqs.iter().copied());
        args.run.loaders.note_packed_types(bioseqs, is_xml2);
        let inputs = self
            .head
            .object_inputs(args.run, matches!(request_queries, Queries::SeqLocList(_)));
        // NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:180-221
        // The queries of a `seq-loc-list` are the sequences that NCBI's scope gives for their
        // locations (`object_queries`, the one lookup of the pairwise and tabular formats);
        // query Bioseqs are the request's. With them, whether an own query can have located ids,
        // which alone `load_names` walks: a `seq-loc-list`'s, or object 1's that a later object's
        // query Bioseqs are (`QueryEntry::kept`).
        // The object's lookups in NCBI's order (`SubjectScope::replay`): of a run of query
        // locations in `object_queries`, of query Bioseqs in `ScopeBioseqs::replay_subjects`.
        // Both read the object's scope: of an XML2/JSON object 2..N, the document's one scope
        // with the answers that it keeps (`ScopeBindings`, `SubjectScope::seed`).
        // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2358-2403
        // The reports held past their objects (`HeldSet::Kept`) that this object flushes
        // (`HeldValues::flushed`): NCBI makes their `Hit`s at the flush, so their rows are looked
        // up after the prefetch and before this object's result sets (`PrefetchAligns::held`),
        // their queries are the scope's after this object's own (`HeldValues::entries`) and
        // their Seq-aligns are grouped in this object's scope, before its own result sets.
        // After those the scope holds the earlier objects' query Bioseqs (`EarlierQueries`).
        let held_values: HeldValues;
        let held_sets: Vec<Vec<V<'_>>>;
        let held_rows: AlignRows<'_>;
        let obj1_bioseqs = match &self.obj1_queries {
            Some(queries) => queries.bioseqs(),
            None => request_queries.bioseqs(),
        };
        // The object's one table of Seq-ids and handles ([`Handles`]), which its queries, its
        // scope's adds and its replay read after, and the Seq-ids of the object's lookups by
        // their numbers there: of its queries, then of its Seq-aligns, whose rows are kept as
        // numbers (`rows`, [`AlignRows`]), in XML2/JSON where a lookup of the object asks them:
        // of objects 2..N, and of an object 1 with `-subject` Bioseqs.
        let mut table = Handles::default();
        let mut rows = AlignRows::default();
        let ungapped = !self.head.formatter.gapped;
        let numbered = is_xml2 && (self.obj1_queries.is_some() || !subject_bioseqs.is_empty());
        if numbered {
            // Of each query the id that the rows of its result set name, with its number.
            let mut named = Vec::with_capacity(sets.len());
            for (bioseq, [_, best]) in own_bioseqs.bioseqs.iter().zip(&own_bioseqs.ids) {
                for id in bioseq.ids() {
                    let number = rows.note(id, &mut table);
                    if best.is_some_and(|best| std::ptr::eq(best, id)) {
                        named.push((id, number));
                    }
                }
            }
            for id in request_queries.seq_locs().filter_map(seq_loc_id) {
                named.push((id, rows.note(id, &mut table)));
            }
            let own_sets = sets.iter().map(|set| &alignments[set.clone()]);
            let cut = (self.head.hitlist, ungapped);
            rows.add_sets(own_sets, &named, cut, &mut table);
            // The Seq-aligns after the last result set's match no query
            // (`Results::alignment_sets`): no report reads them, the scope's finds do.
            let of_sets = (sets.iter().filter(|set| !set.is_empty()))
                .map(|set| set.end)
                .max()
                .unwrap_or(0);
            let mut unmatched = Vec::new();
            align_ids(&alignments[of_sets..], ungapped, &mut unmatched);
            for id in unmatched {
                rows.note(id, &mut table);
            }
        }
        let read = PrefetchRead::of(
            prefetch_limit,
            sets,
            alignments,
            numbered.then_some(&rows),
            inputs.formats(),
        );
        // XML2/JSON: the prefetch's bulk lookup binds the query data sources' Seq-ids that it
        // asks, before the flush and the object's reports read them (`ScopeBindings`); it makes
        // their handles first (`s_ExtractSeqidsAndRanges`), which its lookups see.
        let prefetch_ids = (read.as_ref())
            .filter(|_| is_xml2 && self.obj1_queries.is_some())
            .and_then(PrefetchRead::firsts);
        let (held_new, held_at) = if self.obj1_queries.is_some() {
            let (held_ids, held_at) = held_lookups(&self.held_iters);
            (table.note_new(held_ids), held_at)
        } else {
            (Vec::new(), Vec::new())
        };
        let may_bind =
            numbered && ScopeBioseqs::titles_may_bind(&subject_bioseqs, args.run.loaders);
        let titles = if may_bind && self.obj1_queries.is_some() {
            let asked = prefetch_ids.unwrap_or_default();
            self.object_title_binds((args, last), &own_bioseqs, &subject_bioseqs, asked, &table)
        } else {
            None
        };
        // The earlier objects' query Bioseqs that these Seq-ids and the held reports' queries and
        // Seq-aligns (`held_lookups`) find, with the held reports' queries, and below the query
        // data sources of those and of the object's own query Bioseqs ([`ScopeSources`]).
        let mut earlier_found = if self.obj1_queries.is_some() {
            let ids = rows.entries().chain(held_new.iter().copied());
            self.earlier.found(&table, ids, held_at)
        } else {
            EarlierFound::default()
        };
        let holders = std::mem::take(&mut earlier_found.holders);
        let earlier = earlier_found.queries(&obj1_bioseqs);
        let query_sources = (is_xml2 && self.obj1_queries.is_some()).then(|| {
            let made = (subject_bioseqs.iter().flat_map(|&bioseq| bioseq.ids()))
                .chain(request_queries.seq_locs().filter_map(seq_loc_id))
                .chain(prefetch_ids.into_iter().flatten().map(|&(_, id)| id));
            let holders = holders.decide(
                &self.earlier,
                &table,
                rows.entries().chain(held_new.iter().copied()),
                (&earlier, Some(&own_bioseqs)),
                (&self.bindings.answers, &self.scope_ids),
            );
            self.bindings.sources(
                &self.earlier,
                (&earlier, holders),
                (&own_bioseqs.bioseqs, own_bioseqs.base),
                (args.run.loaders, titles.clone()),
                made,
            )
        });
        if let Some(ids) = prefetch_ids {
            let scope = QueryScope::new(
                query_sources.as_ref(),
                &self.scope_ids,
                &self.bindings.answers,
                self.bindings.readded,
            );
            let binds = ScopeBindings::prefetch_binds(ids.iter().copied(), &scope, &table);
            self.bindings.bind(binds);
        }
        let mut query_scope = QueryScope::new(
            query_sources.as_ref(),
            &self.scope_ids,
            &self.bindings.answers,
            self.bindings.readded,
        );
        Self::rebind_held(
            &mut self.held_iters,
            (&query_scope, &table),
            (&earlier, Some(&own_bioseqs)),
            &subject_bioseqs,
            &self.head,
        )?;
        let mut aligns = object_aligns((sets, alignments), &[], inputs.hitlist);
        let believe = self.head.believe;
        let (queries, rest, locations): (Vec<QueryEntry<'_>>, _, bool) = if inputs.seq_loc_list {
            let ids = request_queries.seq_locs().map(seq_loc_id);
            held_values = HeldValues::flushed(&self.held_iters, last, ids.take(sets.len()));
            held_sets = held_values.sets();
            held_rows = held_rows_of(&held_sets, (inputs.hitlist, ungapped), &mut table);
            aligns.held = &held_sets;
            aligns.numbered = numbered.then_some(NumberedRows {
                held: &held_rows,
                located: &held_values.located,
                titles: may_bind,
                own: &rows,
            });
            let mut rest = held_values.entries(
                &self.held_iters,
                &earlier,
                &subject_bioseqs,
                (believe, inputs.database.is_some()),
            );
            rest.extend(earlier.entries(&[], &rest, believe));
            // The query data source of the scope holds the held reports' and the earlier
            // objects' query Bioseqs, which the lookups of the replay ask first (`query_bioseqs`).
            let bioseqs = rest.iter().any(|entry| entry.location().is_none());
            let rest_scope = bioseqs.then(|| {
                // Asked for its query data source alone: no database load.
                let mut scope = ScopeBioseqs::new(&rest, &subject_bioseqs, inputs.loaders, false);
                if titles.is_some() {
                    scope.set_alone(&QueriesAlone::default(), titles.clone());
                }
                scope
            });
            let given = std::cell::Cell::new(table);
            let located = object_queries(
                &inputs,
                request_queries,
                &subject_bioseqs,
                STRUCTURED_FORMATS,
                Some((
                    PrefetchAligns {
                        kept: self.bindings.kept().filter(|_| is_xml2),
                        query_bioseqs: rest_scope.as_ref(),
                        table: Some(&given),
                        ..aligns
                    },
                    read.as_ref(),
                )),
            )?;
            drop(rest_scope);
            // Left here by the locations of a database.
            table = given.take();
            (located, rest, true)
        } else {
            let OwnEntries {
                entries,
                unshown,
                located,
            } = own_bioseqs.entries(
                is_xml2,
                &inputs,
                (self.obj1_queries.as_ref(), &obj1_bioseqs),
                (&earlier, &subject_bioseqs),
                (&query_scope, &self.bindings, &table),
            )?;
            let ids =
                (entries.iter().enumerate()).map(|(q, entry)| own_bioseqs.result_id(q, entry));
            held_values = HeldValues::flushed(&self.held_iters, last, ids.take(sets.len()));
            held_sets = held_values.sets();
            held_rows = held_rows_of(&held_sets, (inputs.hitlist, ungapped), &mut table);
            aligns.held = &held_sets;
            aligns.numbered = numbered.then_some(NumberedRows {
                held: &held_rows,
                located: &held_values.located,
                titles: may_bind,
                own: &rows,
            });
            let mut rest = held_values.entries(
                &self.held_iters,
                &earlier,
                &subject_bioseqs,
                (believe, inputs.database.is_some()),
            );
            rest.extend(earlier.entries(&entries, &rest, believe));
            rest.extend(unshown);
            (entries, rest, located)
        };
        if sets.len() > queries.len() {
            return Err(refused("a result set without its query Bioseq"));
        }
        let own_queries = queries.len();
        let mut queries = queries;
        // Room for the rest exactly: nothing else is added to the object's queries, and an
        // amortized growth would double their block for one entry more.
        queries.reserve_exact(rest.len());
        queries.extend(rest);
        // The scope of the queries and the query that the report shows for each result, refused
        // before the object's first byte where none (`shown_or_refused`), of one ask of each
        // query's ids (`OwnQueries::seq_ids`): object 1's query Bioseqs' as `open` asked them
        // (`Obj1Queries`), else as the scope asks them here.
        // The queries after the object's own are the held reports' and the earlier objects', whose
        // Seq-aligns the fact of this object's Seq-ids does not tell (`held_load_names`).
        let load_names = super::tabular::load_names(
            inputs.database.is_some(),
            if locations || own_queries < queries.len() {
                queries.as_slice()
            } else {
                &[]
            },
            sets,
            alignments,
            inputs.seq_ids,
        ) || held_load_names(inputs.database.is_some(), &self.held_iters);
        let (mut scope, asked, shown_by_result) = match obj1 {
            Some(Obj1Queries { ids, shown }) => (
                ScopeBioseqs::with_query_ids(
                    &queries,
                    &subject_bioseqs,
                    inputs.loaders,
                    load_names,
                    table,
                    |at| ids[at],
                ),
                ids,
                shown,
            ),
            None => {
                let mut asked = Vec::with_capacity(queries.len());
                let scope = ScopeBioseqs::with_query_ids(
                    &queries,
                    &subject_bioseqs,
                    inputs.loaders,
                    load_names,
                    table,
                    |at| {
                        if at >= own_queries {
                            return queries[at].seq_ids();
                        }
                        let ids = own_bioseqs.seq_ids(at, &queries[at]);
                        asked.push(ids);
                        ids
                    },
                );
                let own = queries.iter().take(own_queries).enumerate();
                let result_ids = own.map(|(q, query)| own_bioseqs.result_id(q, query));
                let held = self.held_iters.first().and_then(|h| h.query.result_id());
                let holds = self.writer.holds_back();
                let shown = shown_or_refused(shown_of(&asked), result_ids, holds, held)?;
                (scope, asked, shown)
            }
        };
        scope.own_queries = own_queries;
        if may_bind {
            let obj1 = (self.obj1_queries.as_ref()).map(|obj1| (obj1, &obj1_bioseqs[..]));
            scope.set_alone(&own_bioseqs.alone(request_queries, obj1), titles.clone());
        }
        // XML2/JSON: the single lookups of the query data sources' Seq-ids that this object's
        // reports make, in NCBI's order after the prefetch ([`ObjectLookups`]: the held report's
        // where a result or the archive's end flushes it, then each own report's written in this
        // object), touch what they find and bind the Seq-ids that one object's data source alone
        // finds, for this object and those after it (`ScopeBindings::single_binds`); a report
        // that the object holds past its end makes its own at its flush.
        if query_sources.is_some() {
            let mut lookups = ObjectLookups::new(&self.held_iters, self.writer.holds_back());
            for (q, query) in queries.iter().enumerate().take(sets.len()) {
                lookups.result(
                    own_bioseqs.result_id(q, query),
                    asked[shown_by_result[q]][0],
                    (&rows, q),
                );
            }
            let binds = ScopeBindings::single_binds(lookups.end(last), &query_scope, scope.table());
            self.bindings.bind(binds);
            query_scope = QueryScope::new(
                query_sources.as_ref(),
                &self.scope_ids,
                &self.bindings.answers,
                self.bindings.readded,
            );
            Self::rebind_held(
                &mut self.held_iters,
                (&query_scope, scope.table()),
                (&earlier, Some(&own_bioseqs)),
                &subject_bioseqs,
                &self.head,
            )?;
        }
        // XML2/JSON: the scope's query data sources answer as the document's one scope binds them
        // (`QueryScope::binds`); the rows' lookups of the `-subject` Bioseqs read the object's
        // scope, which starts from the answers kept (`ScopeBindings::kept`).
        let (held_ids, _) = held_lookups(&self.held_iters);
        let ids = (rows.entries().map(|(number, id)| (Some(number), id)))
            .chain(held_ids.into_iter().map(|id| (None, id)));
        let places = (&earlier, Some(&own_bioseqs));
        bind_and_replay(
            &mut scope,
            &query_scope,
            (&queries, &asked),
            places,
            ids,
            (&aligns, read.as_ref()),
            self.bindings.kept().filter(|_| is_xml2),
        )?;
        // XML2/JSON's one scope keeps the answers of the prefetch's lookups and of the rows of
        // the reports held past their objects that this object flushes (`ScopeBindings`,
        // `PrefetchAligns::held`). The XML report asks nothing here: its scope ends with the
        // object, and the question would make the rows' lookups (`ScopeBioseqs::subject_scope`).
        if let Some(lookups) = is_xml2.then(|| scope.subject_scope()).flatten() {
            self.bindings.answers.keep_from(lookups, 0);
        }
        if may_bind {
            let read = (read.is_none().then_some(inputs.hitlist), ungapped);
            let flushed = !held_sets.is_empty();
            let (held_ids, _) = held_lookups(if flushed { &self.held_iters } else { &[] });
            let kept = Some(&self.bindings.answers).filter(|kept| kept.by_source);
            let (subject_ids, query_ids) = row_ids_of((sets, alignments), read);
            let own = own_bioseqs.asked(request_queries);
            scope.note_answered((&subject_ids, &query_ids), (&own, &held_ids), kept);
        }
        // NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:481-487
        // XML2/JSON: the bindings of the earlier objects' lookups stay in the one scope.
        if is_xml2 {
            scope.carry_untitled_ties(&self.subject_ties);
        }

        let mut subjects = Subjects::default();
        // The sequence maps that NCBI's scope has made where a `Hit` reads its subject's length
        // (`hit_subject`): the prefetch's, then those of each HSP's rows
        // (`LetterCache::read_rows`).
        let mut made = MadeMaps::new(scope.queries.len(), scope.subjects.len());
        let prefetch = read
            .map(|read| {
                prefetch_object(
                    read,
                    sets,
                    alignments,
                    &mut subjects,
                    &inputs,
                    &scope,
                    Some(&mut made),
                )
            })
            .transpose()?
            .unwrap_or_default();
        let prefetched = prefetch.loaded;
        // With the handles that the object's prefetch and its flush resolved: of the held
        // reports' locations, to a `-subject` Bioseq.
        query_scope = QueryScope::new(
            query_sources.as_ref(),
            &self.scope_ids,
            &self.bindings.answers,
            self.bindings.readded,
        );
        if !self.held_iters.is_empty() {
            Self::rebind_held(
                &mut self.held_iters,
                (&query_scope, scope.table()),
                (&earlier, Some(&own_bioseqs)),
                &subject_bioseqs,
                &self.head,
            )?;
        }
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
        let mut unscoped = Unscoped::default();
        let mut query_groups: Vec<Vec<HitGroup<'_, HitSubject>>> = Vec::with_capacity(sets.len());
        // The subject id of each Seq-align that the pruning keeps (`group_set`'s scratch).
        let mut subject_ids: Vec<(Option<&ParsedSeqId>, bool)> = Vec::new();
        let mut held_groups = Vec::with_capacity(held_sets.len());
        let query_binds = is_xml2.then_some(&query_scope);
        for (at, set) in held_sets.iter().enumerate() {
            let place = GroupPlace {
                scope: &scope,
                inputs: &inputs,
                scope_inputs: &scope_inputs,
                query_scope: query_binds,
                numbers: numbered.then(|| held_rows.report_rows(at)),
            };
            held_groups.push(group_set(
                set,
                ungapped && !set.is_empty(),
                self.head.hitlist,
                &place,
                GroupState {
                    lookups: &mut lookups,
                    subjects: &mut subjects,
                    unscoped: &mut unscoped,
                    subject_ids: &mut subject_ids,
                },
            )?);
        }
        // The rows of a report held past the object are looked up at its flush alone, in the scope
        // of then (`HeldSet::Kept`): nothing reads groups of them here, unless a title may have
        // bound Seq-ids before (`HeldSet::Made`).
        let own = queries.iter().take(sets.len()).enumerate();
        let result_ids = own.map(|(q, query)| own_bioseqs.result_id(q, query));
        let written_here = if self.writer.holds_back() && !last {
            written_results(&self.held_iters, result_ids)
        } else {
            sets.len()
        };
        // Asked where a report is held alone: the question makes the rows' lookups.
        let made_here = written_here < sets.len()
            && (self.bindings.answers.by_source || scope.titles_bind_by(written_here));
        for (q, set) in sets.iter().enumerate() {
            if inputs.seq_loc_list {
                let shown = shown_by_result[q];
                blocks.push(lookups.block_query(&scope, shown, &scope_inputs, &mut subjects)?);
            }
            if q >= written_here && !made_here {
                query_groups.push(Vec::new());
                continue;
            }
            let set = &alignments[set.clone()];
            let place = GroupPlace {
                scope: &scope,
                inputs: &inputs,
                scope_inputs: &scope_inputs,
                query_scope: query_binds,
                numbers: numbered.then(|| rows.report_rows(q)),
            };
            query_groups.push(group_set(
                set,
                ungapped && !set.is_empty(),
                self.head.hitlist,
                &place,
                GroupState {
                    lookups: &mut lookups,
                    subjects: &mut subjects,
                    unscoped: &mut unscoped,
                    subject_ids: &mut subject_ids,
                },
            )?);
        }
        let sources = subjects.sources.len();
        let query_groups = indexed_groups(query_groups, sources);
        let held_groups = indexed_groups(held_groups, sources);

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
        psi_round(args.run.iteration, sets.len())?;

        // Build `SubjectNames` (and XML2 taxonomy notes if needed) for every referenced subject;
        // a `Hit` is written of each subject of a group (in XML2 and JSON none is grouped after one
        // whose lookup throws, where the report ends: `group_set`).
        let mut written = vec![false; sources];
        for group in query_groups.iter().chain(&held_groups).flatten() {
            if let Some(hit) = written.get_mut(group.subject) {
                *hit = true;
            }
        }
        let (mut subject_names, mut subject_lengths, taxdb_notes) = build_subject_names(
            &subjects,
            &written,
            &scope,
            inputs.database.map(|(_, db)| db),
            inputs.taxdb,
            self.head.protein_subjects,
            is_xml2,
            inputs.settings,
        )?;
        // NCBI reference (598d8ae6): c++/src/objmgr/util/seq_loc_util.cpp:71-85
        // NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:2935-2969
        // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:405-417
        // The ids that no Bioseq holds: XML2's and JSON's `len` is `sequence::GetLength` of the
        // id, `kInvalidSeqPos` as NCBI's `int`; of a conflict, the data source's length.
        unscoped.name_into(&mut subject_names, &mut subject_lengths);

        // Prepare query identities (and save stale queries for any following Error object, D3).
        let query_protein = !self.head.nucleotide;
        let mut stale = Vec::with_capacity(queries.len());
        let locs: Vec<_> = request_queries.seq_locs().collect();
        for (q, query) in queries[..own_queries].iter().enumerate() {
            // The report shows the first query whose Seq-id matches the result's
            // (`shown_of`; a query Bioseq's first id matches a later one's best
            // id, as gb `AB000011` and `AB000011.1`): its identity and length, of the
            // sequence of the block of `q` (the shown query's location looked up at `q`'s turn,
            // `block_query`; a query without a result set the block of its shown query, else its
            // own; a query Bioseq the one that the scope finds for the shown one's first id,
            // `ScopeBioseqs::shown_bioseq`: an earlier query Bioseq that holds it too, or the one
            // that an earlier lookup of XML2/JSON's one scope bound the id to).
            let shown = shown_by_result[q];
            let block = blocks
                .get(q)
                .or_else(|| blocks.get(shown))
                .map_or(&queries[scope.shown_bioseq(shown)], |&at| {
                    lookups.entry(&queries, at)
                });
            // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:582-596
            // The report looks the shown query's location up (`q_loc`: a query Bioseq's is the
            // whole of its id in NCBI's query vector, `OwnQueries::seq_ids`); the `catch` of its
            // lookup writes that Seq-id.
            let location = queries[shown].location();
            let vector_id = asked[shown][0];
            let identity = located_identity(block, location, vector_id, query_protein)?;
            let loc = locs.get(shown);
            let len = match loc {
                Some(&loc) => location_length(loc, block),
                None => block.length as i32,
            };
            // A query Bioseq's is the whole of its id in NCBI's query vector.
            let whole = loc.is_none_or(|loc| loc.choice().0 == "whole");
            // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2376-2377
            // NCBI reference (598d8ae6): c++/src/algo/blast/api/remote_blast.cpp:2107-2110
            // The results' query id, which NCBI's held XML2/JSON report compares: a location's
            // Seq-id, a query Bioseq's best id (`q`'s own request Bioseq's, not the shown query's
            // nor the Bioseq that the scope gives, `OwnQueries::result_id`), kept where it is not
            // the shown query's best id (`StaleQuery::result_id`).
            // A location whose sequence a `-subject` Bioseq gives (`QueryScope::query_lookup`).
            let subject_location = location.filter(|_| block.bioseq().is_some());
            stale.push(StaleQuery::new(
                identity,
                len,
                own_bioseqs.result_id(q, query),
                subject_location,
                whole,
            ));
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

        // The held reports: those kept past their objects, then the object's own, which borrow
        // its queries.
        let mut held_iters: Vec<HeldReport<'_>> = std::mem::take(&mut self.held_iters);
        let held_groups = HeldGroups {
            object: &query_groups,
            kept: &held_groups,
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
                    if ends_held(&held_iters, q_stale.result_id()) {
                        let made = make_held(
                            std::mem::take(&mut held_iters),
                            &scope,
                            &held_groups,
                            &mut |groups, data| {
                                let taxonomy = &mut tax_printer;
                                maker.fill_hits(groups, &object_subjects, taxonomy, None, data)
                            },
                        )?;
                        flush_held_iters(
                            made,
                            &mut self.writer,
                            &self.head,
                            (&query_scope, || scope.table()),
                            &mut self.buf,
                            output,
                            diag,
                        )?;
                    }
                    held_iters.push(HeldReport {
                        query: Cow::Borrowed(q_stale),
                        stats: obj_stats,
                        masks: q_masks,
                        result,
                        set: HeldSet::Object(q_idx),
                    });
                    continue;
                }
                let place = HeldPlace::of((&query_scope, scope.table()), q_stale, false)?;
                self.head.report_data()?;
                let mut data = std::mem::take(&mut self.hit_data);
                let hits = maker.fill_hits(
                    groups,
                    &object_subjects,
                    &mut tax_printer,
                    Some(&mut first_load),
                    &mut data,
                )?;
                let iter = HeldIter {
                    query: Cow::Borrowed(q_stale),
                    len: q_stale.len,
                    stats: obj_stats,
                    masks: q_masks,
                    result,
                    hits,
                    data,
                    made_before: false,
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
                    let own = own_sources(own, &object_subjects);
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
                    // The Seq-aligns of the hit's own subject find it unless its lookup throws.
                    let subject = (subjects.sources.get(*src_idx))
                        .filter(|_| hit.reads_alignment())
                        .map(|source| OwnSubject {
                            source,
                            length: slen,
                            na: object_subjects.subject_na(*src_idx),
                        });
                    sink.hit(&hit, |hsp_sink| {
                        maker.write_group_hsps(hsp_sink, aligns, rows, subject, &own)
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
        if is_xml2 {
            self.subject_ties = scope.untitled_ties();
        }
        if last {
            // NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:489-491
            // The archive's last object: `PrintEpilog` flushes the held report in the scope
            // that it left, and nothing comes between.
            let made = make_held(held_iters, &scope, &held_groups, &mut |groups, data| {
                let taxonomy = &mut tax_printer;
                maker.fill_hits(groups, &object_subjects, taxonomy, None, data)
            })?;
            flush_held_iters(
                made,
                &mut self.writer,
                &self.head,
                (&query_scope, || scope.table()),
                &mut self.buf,
                output,
                diag,
            )?;
        } else {
            if let Some(lookups) = is_xml2.then(|| scope.subject_scope()).flatten() {
                // Object 1: the answers that its lookups made before its held tail (written
                // after the `-subject` Bioseqs are added again) stay in the scope; a held tail
                // looks its rows up at its flush (`PrefetchAligns::held`).
                let tail = query_groups.len().saturating_sub(held_iters.len());
                if !self.bindings.readded {
                    self.bindings.answers.keep_from(lookups, tail);
                }
            }
            // The Bioseqs that the object's lookups touched stay touched in the one scope.
            if let Some(sources) = &query_sources {
                self.bindings.touched = sources.touched.take();
            }
            // XML2/JSON's one scope keeps the query Bioseqs of an object 2..N for the objects
            // after it (object 1's: `remember_obj1_queries`, `EarlierStore::index_obj1`).
            // At the positions that `own_bioseqs` gives them.
            if self.obj1_queries.is_some() {
                self.earlier.add(&own_bioseqs.bioseqs);
            }
            let places = KeptPlaces {
                obj1: &obj1_bioseqs,
                earlier: &earlier,
                obj1_places: PlaceIndex::default(),
                subjects: &subject_bioseqs,
                subject_places: PlaceIndex::default(),
                own: &own_bioseqs,
            };
            // A report held past its object keeps its Seq-aligns and its query (D93-5).
            let (hitlist, ungapped) = (self.head.hitlist, !self.head.formatter.gapped);
            let kept = held_iters.into_iter().map(|mut report| {
                if let HeldSet::Object(q) = report.set {
                    report.set = if made_here {
                        maker.made_set(&query_groups[q], &object_subjects, &mut tax_printer)?
                    } else {
                        let set = &alignments[sets[q].clone()];
                        kept_set(set, hitlist, ungapped, &queries[q], (&scope, &places))
                    };
                }
                Ok(report.into_owned())
            });
            self.held_iters = kept.collect::<Result<_>>()?;
        }
        if is_xml2 && !last && inputs.seq_loc_list && self.obj1_queries.is_none() {
            // Object 1 (`remember_obj1_queries` follows it).
            let tail = sets.len().saturating_sub(self.held_iters.len());
            (self.scope_ids).locate(&queries, tail, &subject_bioseqs, &self.bindings.answers);
        }
        if !last {
            // Of each object before the last, object 1 too; nothing without a database's
            // locations in object 1.
            let handles = lookups.handles_of(&scope, &subjects, &self.scope_ids.obj1_sequences);
            self.scope_ids.keep(handles);
        }
        Ok(())
    }

    /// [`ScopeBindings::title_binds`] of an object 2..N of the arguments `args` (the archive's `last`),
    /// whose query Bioseqs are `own` and whose table is `table`: the Seq-ids `prefetched` are those of its
    /// prefetch.
    fn object_title_binds(
        &self,
        (args, last): (&ObjectArgs<'_>, bool),
        own: &OwnQueries<'_>,
        subjects: &[Bioseq<'_>],
        prefetched: &[Asked<'_>],
        table: &Handles,
    ) -> Option<Rc<TitleBinds>> {
        let locations = || args.queries.seq_locs().map(seq_loc_id);
        let results = locations().chain(own.ids.iter().map(|&[_, best]| best));
        let results = results.take(args.sets.len());
        let flushes = HeldValues::flushes(&self.held_iters, last, results);
        let reports = if flushes { &self.held_iters[..] } else { &[] };
        let cut = (self.head.hitlist, !self.head.formatter.gapped);
        let sets = args.sets.iter();
        let hits = sets.flat_map(|set| hit_ids(&args.alignments[set.clone()], cut));
        let titled: Vec<_> = locations().flatten().chain(hits).collect();
        let table = (table, &self.earlier);
        (self.bindings).title_binds(subjects, (reports, &titled), prefetched, table)
    }

    /// [`ScopeBindings::title_binds`] of the titles made so far, at the end of the archive or at an
    /// Error object.
    fn title_binds_now(&self) -> Option<Rc<TitleBinds>> {
        let subjects = self.head.subjects.as_ref().map(Subject::bioseqs);
        let subjects = subjects.unwrap_or_default();
        let table = (&Handles::default(), &self.earlier);
        (self.bindings).title_binds(&subjects, (&[], &[]), &[], table)
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:582-596
    /// Makes each held report's query the Bioseq that the document's one scope `scope` gives its
    /// Seq-id, or its `-subject` location, at the flush ([`QueryScope::answer`]), with that
    /// Bioseq's identity and length: NCBI makes the report's query there, by one lookup (cell
    /// `H8_15` of WKFL3-17c13 of line RG-F3 item WKF-L3: object 4's prefetch bound
    /// `lcl|Query_3`, which objects 2 and 3 hold, to object 2's Bioseq, which both held
    /// iterations show; cells `m9a` and `f_l82_142_min` of review 9 M-9: a location that a later
    /// object's query Bioseq holds, or that its prefetch bound to another `-subject` Bioseq). A
    /// location that a query Bioseq answers is that Bioseq's Seq-id from then on
    /// (`StaleQuery::location`). The query Bioseqs are the earlier objects' (`earlier`) and the
    /// object's own (`own`), the `-subject` Bioseqs `subjects`; of the document's `head`; the
    /// object's table is `table`.
    fn rebind_held(
        held: &mut [HeldReport<'_>],
        (scope, table): (&QueryScope<'_, '_>, &Handles),
        (earlier, own): (&EarlierQueries<'_>, Option<&OwnQueries<'_>>),
        subjects: &[Bioseq<'_>],
        head: &DocHead,
    ) -> Result<()> {
        let of_flush = |report: &&mut HeldReport<'_>| !matches!(report.set, HeldSet::Made { .. });
        for report in held.iter_mut().filter(of_flush) {
            let location = report.query.location.as_deref();
            let Some(id) = report.query.lookup_id() else {
                continue;
            };
            // The place among the data sources, and the `-subject` Bioseq of a location alone:
            // a pick by address is refused with the report's place (`HeldPlace::of`).
            let (of_queries, at) = match scope.answer((None, id), table) {
                Some(FlushedQuery::Query(SourceFinds::One(pick))) => (true, pick.reported()),
                Some(FlushedQuery::Query(SourceFinds::Conflict { first, .. })) => {
                    (true, Some(first))
                }
                Some(FlushedQuery::Subject(at)) if location.is_some() => {
                    if at.is_none() {
                        return Err(refused(&format!(
                            "a query location whose id names several -subject Bioseqs, {}",
                            crate::seqid::relation::PICKED_BY_ADDRESS
                        )));
                    }
                    (false, at)
                }
                Some(FlushedQuery::Subject(_)) | None => continue,
            };
            let Some(at) = at else {
                continue;
            };
            let stays = match &report.set {
                HeldSet::Kept { query, .. } => match query {
                    HeldQuery::Earlier(held) => of_queries && location.is_none() && *held == at,
                    HeldQuery::Subject { taken, .. } => !of_queries && *taken == at,
                    HeldQuery::None => false,
                },
                HeldSet::Empty | HeldSet::Object(_) | HeldSet::Made { .. } => false,
            };
            if stays {
                continue;
            }
            let (bioseq, location) = if of_queries {
                (earlier.get(at).or_else(|| own?.get(at)), None)
            } else {
                (subjects.get(at).copied(), location)
            };
            let Some(bioseq) = bioseq else {
                continue;
            };
            let entry = QueryEntry::new(bioseq, head.believe);
            let identity = located_identity(&entry, location, Some(id), !head.nucleotide)?;
            let len = if report.query.whole {
                entry.length as i32
            } else {
                report.query.len
            };
            let (result_id, whole) = (report.query.result_id(), report.query.whole);
            let stale = StaleQuery::new(identity, len, result_id, location, whole);
            report.query = Cow::Owned(stale);
            if let HeldSet::Kept { query: kept, .. } = &mut report.set {
                match kept {
                    HeldQuery::Subject { taken, .. } if !of_queries => *taken = at,
                    kept if of_queries => *kept = HeldQuery::Earlier(at),
                    _ => {}
                }
            }
        }
        Ok(())
    }

    /// Formats an Error object that arrives after object 1 (D3): reuses `stale_queries` from the
    /// previous request with 0 hits, `"No hits found"`, and zero statistics (or -1 for psiblast).
    /// A held XML2/JSON report that one of its results ends, or that it ends as the archive's
    /// last object (`last`), is flushed with its `Hit`s made in the scope of its re-add
    /// (`made_at_error`, of the run's inputs `run`).
    // NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:457-491
    pub(super) fn error_object(
        &mut self,
        run: RunInputs<'_>,
        last: bool,
        output: &mut Output<'_>,
        diag: &mut Diag,
    ) -> Result<()> {
        let psi_task = self.head.program == EProgram::PsiBlast;
        let ancillary = Ancillary::of_archive((0.0, 0.0, 0.0), (0.0, 0.0, 0.0), 0, psi_task, false);
        let obj_stats = XmlStats::of_archive(&ancillary, 0);
        // NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:486-488
        // The `-subject` scope is added again before an Error object too, and the queries of the
        // object before it.
        if self.obj1_queries.is_some() {
            self.bindings.readded = true;
            self.earlier.readd();
        }
        let is_xml2 = self.writer.is_xml2();
        let holds_back = self.writer.holds_back();

        if holds_back {
            // The reports of this object borrow the queries until its end (an error there ends
            // the document, which reads neither list again).
            let stale_queries = std::mem::take(&mut self.stale_queries);
            let mut held: Vec<HeldReport<'_>> = std::mem::take(&mut self.held_iters);
            for q_stale in &stale_queries {
                if ends_held(&held, q_stale.result_id()) {
                    self.flush_at_error(std::mem::take(&mut held), run, output, diag)?;
                }
                // An Error object's result has no alignments: the trim keeps its empty set.
                held.push(HeldReport {
                    query: Cow::Borrowed(q_stale),
                    stats: obj_stats,
                    masks: Vec::new(),
                    result: ResultSet::Searched,
                    set: HeldSet::Empty,
                });
            }
            if last && !held.is_empty() {
                // NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:489-491
                // The archive's last object: `PrintEpilog` flushes the held report in the scope
                // that the re-add left.
                self.flush_at_error(std::mem::take(&mut held), run, output, diag)?;
            }
            self.held_iters = held.into_iter().map(HeldReport::into_owned).collect();
            self.stale_queries = stale_queries;
            return Ok(());
        }
        // XML2/JSON: the query data sources of the one scope that the lookups of the queries'
        // Seq-ids read (`ScopeSources`, of the earlier query Bioseqs that they find).
        let one_scope = is_xml2 && self.obj1_queries.is_some();
        let obj1_bioseqs = match &self.obj1_queries {
            Some(queries) if one_scope => {
                self.earlier.index_obj1(Some(queries));
                queries.bioseqs()
            }
            _ => Vec::new(),
        };
        let mut table = Handles::default();
        let stale_new = table.note_new(
            (self.stale_queries.iter())
                .filter(|_| one_scope)
                .filter_map(StaleQuery::lookup_id),
        );
        let stale_ids = || stale_new.iter().copied();
        let titles = self.title_binds_now();
        let mut found = self.earlier.found(&table, stale_ids(), []);
        let holders = std::mem::take(&mut found.holders);
        let earlier = found.queries(&obj1_bioseqs);
        let sources = one_scope.then(|| {
            let made = self.head.subjects.iter().flat_map(Subject::bioseqs);
            let made = made.flat_map(Bioseq::ids);
            let own = (&[][..], self.earlier.len());
            let holders = holders.decide(
                &self.earlier,
                &table,
                stale_ids(),
                (&earlier, None),
                (&self.bindings.answers, &self.scope_ids),
            );
            (self.bindings).sources(
                &self.earlier,
                (&earlier, holders),
                own,
                (run.loaders, titles.clone()),
                made,
            )
        });
        for (q_idx, q_stale) in self.stale_queries.iter().enumerate() {
            let query_scope = QueryScope::new(
                sources.as_ref(),
                &self.scope_ids,
                &self.bindings.answers,
                self.bindings.readded,
            );
            let conflicted = q_stale.looked_up(&query_scope, &table).shown()? && is_xml2;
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
        // The reports' queries are those of the last search object's reports, whose lookups
        // touched and bound them already.
        if let Some(sources) = &sources {
            self.bindings.touched = sources.touched.take();
        }
        Ok(())
    }

    /// Flushes the held XML2/JSON report `reports` at an Error object (`error_object`), its
    /// `Hit`s made in the scope of the object's re-add (`made_at_error`, of the run's inputs
    /// `run`).
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2380-2393
    fn flush_at_error(
        &mut self,
        mut reports: Vec<HeldReport<'_>>,
        run: RunInputs<'_>,
        output: &mut Output<'_>,
        diag: &mut Diag,
    ) -> Result<()> {
        self.earlier.index_obj1(self.obj1_queries.as_ref());
        // The earlier query Bioseqs that the held reports' lookups find, and the query data
        // sources of the one scope (`ScopeSources`), which the flush's lookups and its reports'
        // queries read.
        let obj1_bioseqs = (self.obj1_queries.as_ref())
            .map(Queries::bioseqs)
            .unwrap_or_default();
        let (held_ids, held_at) = held_lookups(&reports);
        let mut table = Handles::default();
        let held_new = table.note_new(held_ids);
        let held_ids = || held_new.iter().copied();
        let titles = self.title_binds_now();
        let mut found = self.earlier.found(&table, held_ids(), held_at);
        let holders = std::mem::take(&mut found.holders);
        let earlier = found.queries(&obj1_bioseqs);
        let sources = (self.writer.is_xml2() && self.obj1_queries.is_some()).then(|| {
            let made = self.head.subjects.iter().flat_map(Subject::bioseqs);
            let made = made.flat_map(Bioseq::ids);
            let own = (&[][..], self.earlier.len());
            let holders = holders.decide(
                &self.earlier,
                &table,
                held_ids(),
                (&earlier, None),
                (&self.bindings.answers, &self.scope_ids),
            );
            (self.bindings).sources(
                &self.earlier,
                (&earlier, holders),
                own,
                (run.loaders, titles.clone()),
                made,
            )
        });
        // The flush's single lookups ([`flush_lookups`]), as at a search object's.
        let query_scope = QueryScope::new(
            sources.as_ref(),
            &self.scope_ids,
            &self.bindings.answers,
            self.bindings.readded,
        );
        let binds = ScopeBindings::single_binds(flush_lookups(&reports), &query_scope, &table);
        self.bindings.bind(binds);
        let query_scope = QueryScope::new(
            sources.as_ref(),
            &self.scope_ids,
            &self.bindings.answers,
            self.bindings.readded,
        );
        let subjects = (self.head.subjects.as_ref())
            .map(Subject::bioseqs)
            .unwrap_or_default();
        Self::rebind_held(
            &mut reports,
            (&query_scope, &table),
            (&earlier, None),
            &subjects,
            &self.head,
        )?;
        let (made, table, handles) = made_at_error(
            reports,
            &self.head,
            (&earlier, sources.as_ref(), &self.scope_ids, table),
            &mut self.bindings,
            &mut self.subject_ties,
            run,
        )?;
        let query_scope = QueryScope::new(
            sources.as_ref(),
            &self.scope_ids,
            &self.bindings.answers,
            self.bindings.readded,
        );
        flush_held_iters(
            made,
            &mut self.writer,
            &self.head,
            (&query_scope, || &table),
            &mut self.buf,
            output,
            diag,
        )?;
        if let Some(sources) = &sources {
            self.bindings.touched = sources.touched.take();
        }
        self.scope_ids.keep(handles);
        Ok(())
    }

    /// Closes the document on clean EOF (`PrintEpilog`, `blast_formatter.cpp:491`): the epilog
    /// alone, as the archive's last object flushed the held XML2/JSON report at its end
    /// (`object`, `error_object`).
    pub(super) fn finish(&mut self, output: &mut Output<'_>, diag: &mut Diag) -> Result<()> {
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
/// not match `result_id` ([`joins_held`]).
fn ends_held(held: &[HeldReport<'_>], result_id: Option<&ParsedSeqId>) -> bool {
    held.first()
        .is_some_and(|first| !joins_held(first.query.result_id(), result_id))
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2376-2377
/// Whether the results of the query id `result_id` join the held XML2/JSON report whose first
/// result's query id is `first`: the two match (`CSeq_id::Match`; no id matches none).
fn joins_held(first: Option<&ParsedSeqId>, result_id: Option<&ParsedSeqId>) -> bool {
    matches!((first, result_id), (Some(a), Some(b)) if compare(a, b) == Sic::Yes)
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2358-2403
/// How many of an object's first results are in reports that it writes, where its writer holds
/// reports back and objects follow it: those before the report that stays held at its end, whose
/// rows NCBI looks up at the flush. `held`: the report held before the object; `result_ids`: the
/// query ids of the object's results. Line RG-F3 item WKF-L3, cells `i_33`, `k_55` and `i_0`
/// (NCBI BLAST+ 2.17.0 rc 0, stderr empty, each twice): object 2's held rows name two query
/// Bioseqs alike, one by memory addresses, but conflict with object 3's at the flush.
fn written_results<'i>(
    held: &'i [HeldReport<'_>],
    result_ids: impl Iterator<Item = Option<&'i ParsedSeqId>>,
) -> usize {
    let mut written = 0;
    let mut first = held.first().map(|report| report.query.result_id());
    for (at, id) in result_ids.enumerate() {
        if !first.is_some_and(|first| joins_held(first, id)) {
            written = at;
            first = Some(id);
        }
    }
    written
}

/// The subject that a Seq-align's own lookup finds (`HitGroup::own`): its source, the length that
/// its Bioseq declares and whether it is a nucleotide sequence (`ObjectSubjects::subject_na`).
#[derive(Clone, Copy)]
struct OwnSubject<'s> {
    source: &'s SubjectSource,
    length: SubjectPos,
    na: bool,
}

/// The own subjects of a hit's Seq-aligns `own` (`HitGroup::own`), of `object`'s; `None`: the
/// Seq-align's HSP is the `catch`'s.
fn own_sources<'s>(
    own: &[(usize, Option<usize>)],
    object: &ObjectSubjects<'s, '_>,
) -> Vec<(usize, Option<OwnSubject<'s>>)> {
    own.iter()
        .map(|&(at, source)| {
            let subject = source.map(|source| OwnSubject {
                source: &object.subjects.sources[source],
                length: object.lengths.get(source),
                na: object.subject_na(source),
            });
            (at, subject)
        })
        .collect()
}

/// The subject of a hit's Seq-align `at`: its own (`own_sources`) where it is not the hit's
/// (`subject`); `None`: its HSP is the `catch`'s.
fn own_source<'s>(
    own: &[(usize, Option<OwnSubject<'s>>)],
    at: usize,
    subject: Option<OwnSubject<'s>>,
) -> Option<OwnSubject<'s>> {
    match own.binary_search_by_key(&at, |&(align, _)| align) {
        Ok(found) => own[found].1,
        Err(_) => subject,
    }
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:452-488
// NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:1115-1126, 3280-3330
/// The handles of the `-subject` Bioseqs that XML2/JSON's one scope keeps across objects (NCBI
/// formats every object in one scope there and adds the `-subject` scope again before each
/// object 2..N, `s_InitializeSubject`): those that object 1's lookups made before its held tail
/// (its prefetch's, its reports' query locations and rows, `KeptAnswers::keep_from`) and
/// those of each object's prefetch, whose bulk lookup resolves without a conflict, with their
/// answers. A resolved handle stays (`x_ClearCacheOnNewDS` makes only unresolved ones look up
/// again); a later lookup of another Seq-id finds it in two copies (`QueryScope::query_lookup`,
/// `SubjectScope::seed`).
///
/// It also keeps the bindings of the Seq-ids of the query data sources that each object 2..N's
/// `AddScope` adds (priority 9; object 1's query Bioseqs, priority 1, answer before them):
/// in the same map (`answers`), each handle with the position in the [`EarlierStore`] of the
/// query Bioseq that it is bound to. The prefetch's bulk lookup binds an id that they hold to the
/// first data source's (`GetBioseqHandles`, [`Self::prefetch_binds`]); a single lookup binds it where one object's
/// data source alone holds it ([`Self::single_binds`]); an id that two objects' data sources hold
/// and no lookup bound throws `CObjMgrException::eFindConflict` at each lookup and stays unbound
/// (`QueryScope::query_lookup`, `QueryBinds`). Where several Bioseqs of
/// one data source hold the id alike and no lookup before decides, NCBI picks by memory addresses
/// ([`QueryPick::ByAddress`]), and a reader that shows what differs among them refuses. Its readers: the report of a query
/// (`QueryScope::query_lookup`), a held report's flush (`Document::rebind_held`), the replay and the rows
/// (`ScopeBioseqs::bind_queries`) and an object's own query Bioseqs (`OwnQueries::entries`). Line
/// RG-F3 item WKF-L3, decision D97-1; cells `H8`, `H10` of WKFL3-17c13 and 17c14 (NCBI BLAST+
/// 2.17.0, rc 0, each twice).
#[derive(Default)]
struct ScopeBindings {
    /// Whether the `-subject` Bioseqs were added again (an object 2..N began).
    readded: bool,
    /// Every handle that the scope resolved, with what it is bound to.
    answers: KeptAnswers,
    /// The touched query Bioseqs of objects 2..N between two objects ([`ScopeSources::touched`],
    /// which holds them while an object's lookups run).
    touched: TouchedBioseqs,
}

impl ScopeBindings {
    /// The kept answers once the `-subject` Bioseqs were added again (`SubjectScope::seed`).
    fn kept(&self) -> Option<&KeptAnswers> {
        self.readded.then_some(&self.answers)
    }

    /// The query data sources that an object's lookups read ([`ScopeSources::new`] of the same
    /// arguments), with the verdicts `holders` of the object ([`Holders::decide`]) and what the
    /// earlier objects' lookups touched, after [`Self::carry_over`].
    fn sources<'v: 'i, 'i>(
        &mut self,
        store: &EarlierStore,
        (earlier, holders): (&EarlierQueries<'v>, Holders),
        own: (&[Bioseq<'v>], usize),
        (loaders, titles): (&LoaderRun, Option<Rc<TitleBinds>>),
        made: impl IntoIterator<Item = &'i ParsedSeqId>,
    ) -> ScopeSources<'v> {
        self.carry_over(store, &holders, earlier);
        let touched = std::mem::take(&mut self.touched);
        ScopeSources {
            titles,
            ..ScopeSources::new(store, earlier, own, loaders, made, touched, Some(holders))
        }
    }

    // NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:2117-2157
    // NCBI reference (598d8ae6): c++/src/objmgr/scope_info.cpp:443-489, 832-882
    /// Moves what the lookups of the earlier objects noted as bits ([`TouchedBioseqs::asked`]) of
    /// the Bioseqs that several can now answer with (`holders.contested`) to the scope's answers
    /// and the data sources' history, before the object's first lookup: each handle bound to its
    /// Bioseq, which its data source of then returned. So late is as good as at once: no lookup
    /// between could find that Bioseq by another handle than its own, and the history keeps no
    /// order. The Bioseqs of an Error object's re-add keep the number of their first data source.
    fn carry_over(
        &mut self,
        store: &EarlierStore,
        holders: &Holders,
        earlier: &EarlierQueries<'_>,
    ) {
        let obj1 = store.obj1.unwrap_or(0);
        for &at in holders.contested.iter().filter(|&&at| at >= obj1) {
            // The object's own Bioseqs are none of these: no lookup asked them yet.
            let Some(bioseq) = earlier.get(at) else {
                continue;
            };
            for (nth, id) in bioseq.ids().enumerate() {
                if !self.touched.take_asked(store.slot(at, nth)) {
                    continue;
                }
                if let Some(key) = ScopeHandle::of(id) {
                    self.answers.bind_query(key, QueryPick::One(at));
                }
                let number = *store.sources_of(at).start();
                self.touched.known.insert((number, at), true);
            }
        }
    }

    /// The Seq-ids of the `-subject` Bioseqs `subjects` that titles may have bound before a lookup
    /// of an object; `None` where none may: no title made so far binds (`KeptAnswers::by_source`),
    /// nor one that the object makes after the lookups of its prefetch (`prefetched`, numbered in
    /// its table `table`): of one of the held reports `flushed` that it writes (the `-subject`
    /// Bioseq of the report's query, or one that a hit's id finds), or of its own reports, whose
    /// locations and first Seq-ids of each hit are `own`. A lookup after the first object finds a
    /// `-subject` Bioseq only by an id that an answer kept, or the prefetch, bound to it: no query
    /// of `store` holds such an id.
    fn title_binds(
        &self,
        subjects: &[Bioseq<'_>],
        (flushed, own): (&[HeldReport<'_>], &[&ParsedSeqId]),
        prefetched: &[Asked<'_>],
        (table, store): (&Handles, &EarlierStore),
    ) -> Option<Rc<TitleBinds>> {
        if self.answers.by_source {
            return Some(Rc::new(TitleBinds::new(subjects, None)));
        }
        let index = scope_index(subjects, OwnKeys::of);
        let finds =
            |index: &ScopeIndex, id: &ParsedSeqId| index.finds_with(id, NameBlockers::Unknown);
        // Of several that hold the id itself, the first added.
        let first = |id: &ParsedSeqId| subjects.iter().position(|s| s.ids().any(|held| held == id));
        let binds = |id: &ParsedSeqId| {
            let bound = ScopeHandle::of(id).and_then(|key| self.answers.subject(&key));
            let bound = bound.or_else(|| {
                let asked = prefetched.iter().any(|(_, first)| *first == id);
                match finds(&index, id).filter(|_| asked && finds(&store.index, id).is_none())? {
                    Finds::One(at) => Some(at),
                    Finds::Several => first(id),
                }
            });
            bound.is_some_and(|at| title_may_bind(subjects[at]))
        };
        let of_report = |report: &HeldReport<'_>| match &report.set {
            HeldSet::Kept { query, ids, .. } => {
                matches!(query, HeldQuery::Subject { taken, .. }
                    if subjects.get(*taken).is_some_and(|&subject| title_may_bind(subject)))
                    || ids.iter().any(binds)
            }
            HeldSet::Empty | HeldSet::Object(_) | HeldSet::Made { .. } => false,
        };
        (flushed.iter().any(of_report) || own.iter().any(|id| binds(id))).then(|| {
            let before = (prefetched.iter().filter_map(|&(number, _)| number))
                .filter_map(|number| table.at(number).handle);
            let (held, _) = held_lookups(flushed);
            let before = before.chain(held.into_iter().filter_map(|id| table.read(id).handle));
            Rc::new(TitleBinds::new(subjects, Some(before.collect())))
        })
    }

    /// The bindings that the prefetch's bulk lookup makes of the handles that it asks (`ids`,
    /// `PrefetchRead::firsts`) and that the query data sources of objects 2..N find: each to the
    /// first data source's Bioseq (also where a single lookup conflicts), which it touches
    /// ([`ScopeSources::prefetch_finds`]), of those that [`Self::binds_by`] makes.
    fn prefetch_binds<'i>(
        ids: impl IntoIterator<Item = Asked<'i>>,
        scope: &QueryScope<'_, '_>,
        table: &Handles,
    ) -> Vec<(ScopeHandle, QueryPick)> {
        Self::binds_by(ids, scope, table, |sources, own, id| {
            sources.prefetch_finds(own, id)
        })
    }

    /// The bindings that the single lookups of `ids`, in NCBI's order ([`ObjectLookups`],
    /// [`flush_lookups`]), make: of an id that one object's query data source alone finds
    /// ([`SourceFinds::One`]; else the lookup conflicts and binds nothing), as
    /// [`Self::prefetch_binds`]. Each lookup touches what it finds
    /// ([`ScopeSources::look_up`]), which decides the lookups after it.
    fn single_binds<'i>(
        ids: impl IntoIterator<Item = Asked<'i>>,
        scope: &QueryScope<'_, '_>,
        table: &Handles,
    ) -> Vec<(ScopeHandle, QueryPick)> {
        Self::binds_by(ids, scope, table, |sources, own, id| {
            match sources.look_up(own, id)? {
                SourceFinds::One(pick) => Some(pick),
                SourceFinds::Conflict { .. } => None,
            }
        })
    }

    /// The bindings that the lookups `look_up` of `ids` make in the query data sources of the
    /// scope `scope` of the object whose table is `table`, each of a handle that is still to look
    /// up there ([`QueryScope::unbound`]), once: its lookup again finds what the first one touched.
    fn binds_by<'i>(
        ids: impl IntoIterator<Item = Asked<'i>>,
        scope: &QueryScope<'_, '_>,
        table: &Handles,
        look_up: impl Fn(&ScopeSources<'_>, &OwnKeys, &ParsedSeqId) -> Option<QueryPick>,
    ) -> Vec<(ScopeHandle, QueryPick)> {
        let Some(sources) = scope.sources else {
            return Vec::new();
        };
        let mut seen: FxHashSet<ScopeHandle> = FxHashSet::default();
        (ids.into_iter())
            .filter_map(|asked| {
                let (key, own) = scope.unbound(asked, table)?;
                if !seen.insert(key.clone()) {
                    return None;
                }
                Some((key, look_up(sources, &own, asked.1)?))
            })
            .collect()
    }

    /// Keeps the bindings `binds` (of one lookup or one object's lookups: the first of a handle).
    fn bind(&mut self, binds: Vec<(ScopeHandle, QueryPick)>) {
        for (key, pick) in binds {
            self.answers.bind_query(key, pick);
        }
    }

    /// The position in the [`EarlierStore`] of the query Bioseq that the handle of the Seq-id of
    /// `entry` is bound to (an entry of the object's table `table`), if to one whose report the
    /// archive decides ([`QueryPick::reported`]; the report of a query bound to another is
    /// refused, [`HeldPlace::of`]).
    fn bound(&self, entry: IdEntry, table: &Handles) -> Option<usize> {
        if self.answers.is_empty() {
            return None;
        }
        self.answers
            .query(table.handle_key(entry.handle?))?
            .reported()
    }

    /// The `-subject` Bioseq (its position) that the handle of the Seq-id of `entry` is bound to,
    /// if to one ([`Self::bound`]).
    fn bound_subject(&self, entry: IdEntry, table: &Handles) -> Option<usize> {
        if self.answers.is_empty() {
            return None;
        }
        self.answers.subject(table.handle_key(entry.handle?))
    }
}

/// The Seq-ids of XML2/JSON's cumulative `CScope` of the queries after object 1 that object 1's
/// query locations resolved, as `QueryScope` reads them.
// NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:482-487
#[derive(Default)]
struct ScopeIds {
    /// The Seq-ids of object 1's query locations whose sequence NCBI's scope found (the
    /// database's or a `-subject` Bioseq, `QueryEntry::found`), XML2/JSON only: the scope keeps
    /// the handle that it found for each across objects (`CScope_Impl::x_ClearCacheOnNewDS`
    /// clears only unresolved ones), so a query Bioseq of a later object with one of these
    /// Seq-ids (a PSI-BLAST round's PSSM) is that sequence and never conflicts. Each with the
    /// `-subject` Bioseq (position in `head.subjects`) that it took in object 1's scope after
    /// NCBI's lookups before it (the prefetch's, `SubjectScope`), `None` for a database's
    /// sequence: the handle that the scope kept, which a later object's query of that Seq-id gets
    /// (cell `A3_15` of line RG-F3 item WKF-L3, NCBI BLAST+ 2.17.0: the Bioseq that object 1's
    /// prefetch found, not the data source's first holder). By their handles, the first of each:
    /// another Seq-id that `CSeq_id::Match` finds the same (`gb|X|` of `gb|X.1|`) has a handle of
    /// its own, whose lookup is made (cells `g_50`, `class_g50_a`, `class_g50_e`, `k_37` and
    /// `class_k37_d`, NCBI BLAST+ 2.17.0 rc 0, stderr empty, each twice: the later object's query
    /// Bioseq). An id without a handle of its own ([`ScopeHandle::of`]) keeps none.
    /// With a database, also the handles that any object's lookups resolved to one of
    /// `obj1_sequences` ([`Self::keep`]), each with that location's Seq-id.
    obj1_located: FxHashMap<ScopeHandle, (ParsedSeqId, Option<usize>)>,
    /// The database Bioseqs that object 1's query locations found, each with the Seq-id of the
    /// first location of it; empty without a database or where no object follows object 1.
    obj1_sequences: FxHashMap<DatabaseBioseq, ParsedSeqId>,
}

impl ScopeIds {
    /// Notes the Seq-ids whose handles the query locations `queries` of object 1 resolved, which
    /// stay in the XML2/JSON scope, to the `-subject` Bioseqs `subjects` or the database's. A
    /// `-subject` location of the reports held past the object (from the query `tail` on) is
    /// looked up at their flush, after the next object's query Bioseqs were added: its handle is
    /// kept only where another lookup of the object resolved it (`answers`: the prefetch's; review
    /// 9 M-9, cells `f_l52_38_min` and `m9c`).
    fn locate(
        &mut self,
        queries: &[QueryEntry<'_>],
        tail: usize,
        subjects: &[Bioseq<'_>],
        answers: &KeptAnswers,
    ) {
        self.obj1_located.clear();
        self.obj1_sequences.clear();
        let subject_places = PlaceIndex::default();
        for (q, query) in queries.iter().enumerate().filter(|(_, q)| q.found()) {
            let Some(id) = query.location() else {
                continue;
            };
            let Some(key) = ScopeHandle::of(id) else {
                continue;
            };
            if q >= tail && query.bioseq().is_some() && !answers.contains(&key) {
                continue;
            }
            let taken = (query.bioseq())
                .and_then(|bioseq| subject_places.at(bioseq, subjects.iter().copied().enumerate()));
            self.obj1_located.entry(key).or_insert((id.clone(), taken));
            if let Some(sequence) = query.database_bioseq() {
                self.obj1_sequences.entry(sequence).or_insert(id.clone());
            }
        }
    }

    // NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:1115-1126
    /// Keeps the handles `handles` that an object's or a flush's lookups resolved to a database
    /// sequence of object 1's query locations ([`QueryLookups::handles_of`]), each with that
    /// location's Seq-id: NCBI's scope keeps every handle that it resolved, by whatever Seq-id of
    /// the sequence, and none that no lookup asked, so a later object's query Bioseq of such a
    /// Seq-id is the database's sequence (line RG-F3 item WKF-L3, NCBI BLAST+ 2.17.0 rc 0, each
    /// twice, with and without the prefetch: rows `wkfl3_dbask_15`, `wkfl3_dbgi_15`,
    /// `wkfl3_dbfam_15`, and `wkfl3_dbmid_15`, asked by object 2 alone; `wkfl3_dbunask_15`, never
    /// asked).
    ///
    /// Also kept here, but not by NCBI: the Seq-align ids that the prefetch read and no lookup
    /// asked. NCBI's prefetch asks the first of each family alone (`tabular::family_firsts`), and
    /// the others are asked by their rows, which a cut hit list (`HitlistSize`) does not write; a
    /// later query Bioseq of such an id is its own in NCBI, here the database's (item f3-dbbound).
    ///
    /// Not kept here: the handles that the lookups resolved to any other database sequence (a
    /// Seq-align's subject, another definition line's Bioseq of a location's ordinal id, a
    /// location of an object 2..N) and all of an archive whose object 1 has query Bioseqs. A
    /// later query Bioseq of such a Seq-id is the database's too in NCBI, here still its own (item
    /// f3-dbbound: it needs a record of every object's lookups).
    fn keep(&mut self, handles: LocatedHandles) {
        for (key, location) in handles {
            self.obj1_located.entry(key).or_insert((location, None));
        }
    }
}

/// What a report's lookup of its query finds ([`QueryScope::query_lookup`]).
struct QueryLookup {
    /// It throws `CObjMgrException::eFindConflict`: two data sources hold the query.
    conflicted: bool,
    /// NCBI picks the sequence by memory addresses among several that the report shows
    /// differently.
    by_address: bool,
}

impl QueryLookup {
    /// Whether the lookup of a query that the report shows conflicts; refused where NCBI picks
    /// its sequence by memory addresses.
    fn shown(self) -> Result<bool> {
        if self.by_address {
            return Err(refused(&format!(
                "a query id that names several query Bioseqs of the request, {}",
                crate::seqid::relation::PICKED_BY_ADDRESS
            )));
        }
        Ok(self.conflicted)
    }
}

/// What the scope gives a report's lookup of its query ([`QueryScope::answer`]).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum FlushedQuery {
    /// The finds of the query data sources, or the query Bioseq bound to the handle.
    Query(SourceFinds),
    /// The `-subject` Bioseq at this position; `None`: one of several by memory addresses.
    Subject(Option<usize>),
}

/// XML2/JSON's cumulative `CScope` of the queries of an object 2..N: its query data sources
/// ([`ScopeSources`]: object 1's query Bioseqs at priority -1, each object 2..N's at priority 9),
/// the handles that object 1's query locations resolved and the bindings of the document's one
/// scope.
// NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:482-487
struct QueryScope<'a, 'k> {
    ids: &'a ScopeIds,
    /// The query data sources that the object's lookups read; `None` in object 1 and every
    /// other format.
    sources: Option<&'k ScopeSources<'k>>,
    /// The handles that the scope resolved (`ScopeBindings::answers`). Lifetime `'k`: the
    /// document binds more handles after the object's lookups, while its queries borrow `'a`.
    bound: &'k KeptAnswers,
    /// Whether the `-subject` Bioseqs were added again (`ScopeBindings::readded`).
    readded: bool,
}

impl<'a, 'k> QueryScope<'a, 'k> {
    fn new(
        sources: Option<&'k ScopeSources<'k>>,
        ids: &'a ScopeIds,
        bound: &'k KeptAnswers,
        readded: bool,
    ) -> Self {
        QueryScope {
            ids,
            sources,
            bound,
            readded: readded && !bound.by_source,
        }
    }

    /// The first Seq-id of the handle of `id` that object 1's query locations resolved, whose
    /// answer NCBI's scope keeps (`ScopeIds::obj1_located`), with the `-subject` Bioseq that it
    /// took.
    // NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:1115-1126
    fn located(&self, id: &ParsedSeqId) -> Option<(&'a ParsedSeqId, Option<usize>)> {
        let located = &self.ids.obj1_located;
        // Without them no key of `id` is made.
        if located.is_empty() {
            return None;
        }
        let (kept, taken) = located.get(&ScopeHandle::of(id)?)?;
        Some((kept, *taken))
    }

    /// Whether NCBI's scope keeps a handle for `id` that object 1's query locations resolved
    /// (`ScopeIds::obj1_located`).
    // NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:1115-1126
    fn located_in_obj1(&self, id: &ParsedSeqId) -> bool {
        self.located(id).is_some()
    }

    /// Whether `query_lookup` can find a conflict: the scope has query data sources of objects
    /// 2..N, or its `-subject` Bioseqs were added again.
    fn asks(&self) -> bool {
        self.readded || self.sources.is_some()
    }

    /// The lookup of a query's Seq-id `id`, of a report ([`StaleQuery::looked_up`]) or of a
    /// Seq-align (`group_set`), and the one rule that it conflicts. The scope answers as for any
    /// Seq-id: a handle that a lookup before kept (`bound`); then object 1's query Bioseqs
    /// (priority -1, or a handle that its query locations resolved); then the query data sources
    /// of the objects 2..N (priority 9), of which two that hold it throw
    /// `CObjMgrException::eFindConflict` ([`QueryLookup::conflicted`],
    /// [`SourceFinds::Conflict`]); then the `-subject` Bioseqs (priority 10): once they were added
    /// again two data sources hold an id that they hold (`in_subjects`, asked only where nothing before them answers), as each
    /// object's `AddScope` of the `-subject` scope copies its Bioseqs into a data source of its
    /// own at one priority. Line RG-F3 item WKF-L3, cells `Eb`, `Ec`, `Ew`, `Na`, `Nb` (NCBI
    /// BLAST+ 2.17.0, rc 0, twice), `PC_15` of review 8 M-1 and `m9a` of review 9 M-9 (a held
    /// location that object 2's query Bioseq holds). It gives a sequence by memory
    /// addresses ([`QueryLookup::by_address`]) where the id names several query Bioseqs that the
    /// report shows differently: the one bound to its handle ([`QueryPick::ByAddress`]), or the
    /// first of a conflict among several
    /// of differing lengths ([`SourceFinds::Conflict`]: the `catch` shows the length alone).
    /// `table`: the object's ([`Self::answer`]).
    // NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:486-488
    // NCBI reference (598d8ae6): c++/include/algo/blast/blastinput/blast_args.hpp:951-955
    // NCBI reference (598d8ae6): c++/src/objmgr/priority.cpp:143-173
    // NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:206-216, 1115-1126, 2117-2157
    fn query_lookup(
        &self,
        asked: Option<Asked<'_>>,
        in_subjects: impl FnOnce(&ParsedSeqId) -> bool,
        table: &Handles,
    ) -> QueryLookup {
        let found = |conflicted: bool, by_address: bool| QueryLookup {
            conflicted,
            by_address,
        };
        let Some((number, id)) = asked else {
            return found(false, false);
        };
        match self.answer((number, id), table) {
            Some(FlushedQuery::Query(SourceFinds::Conflict { by_address, .. })) => {
                found(true, by_address)
            }
            Some(FlushedQuery::Query(SourceFinds::One(pick))) => {
                found(false, pick == QueryPick::ByAddress { alike: None })
            }
            Some(FlushedQuery::Subject(_)) => found(false, false),
            None => found(self.readded && in_subjects(id), false),
        }
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:582-596
    // NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:206-216, 1115-1126, 2117-2157
    /// What the scope gives a report's lookup of its query's Seq-id `id`, before the copies of the
    /// `-subject` Bioseqs: what the handle is bound to, else object 1's query Bioseq, else what
    /// the query data sources of the objects 2..N find. `None` where none of them answers, and
    /// for a handle that object 1's query locations resolved. The one owner of the order for the
    /// report's place ([`Self::query_lookup`]) and its query (`Document::rebind_held`). By the
    /// verdict on the handle of `id` in the object's table `table` first: a sole holder is the
    /// answer, bound or not ([`Holder::Sole`]).
    fn answer(&self, (number, id): Asked<'_>, table: &Handles) -> Option<FlushedQuery> {
        let holder = self.holder(number, id, table);
        if let Holder::Sole { at, .. } = holder {
            let sole = QueryPick::One(at as usize);
            return Some(FlushedQuery::Query(SourceFinds::One(sole)));
        }
        if let Some(key) = ScopeHandle::of(id).filter(|key| self.bound.contains(key)) {
            return Some(match self.bound.query(&key) {
                Some(pick) => FlushedQuery::Query(SourceFinds::One(pick)),
                None => FlushedQuery::Subject(self.bound.subject(&key)),
            });
        }
        self.sources?;
        if holder == Holder::None {
            return None;
        }
        let own = OwnKeys::of(id);
        if let Some(at) = self.obj1_finds(&own, id) {
            return Some(FlushedQuery::Query(SourceFinds::One(QueryPick::One(at))));
        }
        if self.located_in_obj1(id) {
            return None;
        }
        self.later_finds(&own, id).map(FlushedQuery::Query)
    }

    /// Whether object 1 answers the lookup of `id` (own keys `own`): a query Bioseq of it
    /// (priority -1) holds it, or a handle that its query locations resolved.
    fn in_obj1(&self, own: &OwnKeys, id: &ParsedSeqId) -> bool {
        self.obj1_finds(own, id).is_some() || self.located_in_obj1(id)
    }

    /// The position of object 1's query Bioseq that its data source finds for `id`.
    fn obj1_finds(&self, own: &OwnKeys, id: &ParsedSeqId) -> Option<usize> {
        self.sources?.obj1_finds(own, id)
    }

    /// What the query data sources of objects 2..N find for `id`
    /// ([`ScopeSources::later_finds`]).
    fn later_finds(&self, own: &OwnKeys, id: &ParsedSeqId) -> Option<SourceFinds> {
        self.sources?.later_finds(own, id)
    }

    /// The object's verdict on the handle of the number `handle` in its table.
    fn verdict(&self, handle: Option<u32>) -> Holder {
        let holders = self.sources.and_then(|sources| sources.holders.as_ref());
        (holders.zip(handle)).map_or(Holder::Undecided, |(holders, handle)| {
            holders.of_handle(handle)
        })
    }

    /// The object's verdict on the handle of `id`, by its entry in the object's table `table`
    /// (of the number `number` where the caller has it); none on an id that the object did not
    /// note there.
    fn holder(&self, number: Option<u32>, id: &ParsedSeqId, table: &Handles) -> Holder {
        if self.sources.is_none() {
            return Holder::Undecided;
        }
        let entry = match number {
            Some(number) => Some(table.at(number)),
            None => table.kept(id),
        };
        self.verdict(entry.and_then(|entry| entry.handle))
    }

    /// Makes NCBI's lookup of `id` ([`Self::holder`]) where the verdict tells all of it: of a
    /// sole holder one bit ([`TouchedBioseqs::asked`]), of none nothing; `false`: the lookup is
    /// still to make.
    fn looks_up_alone(&self, (number, id): Asked<'_>, table: &Handles) -> bool {
        match self.holder(number, id, table) {
            Holder::Sole { slot, .. } => {
                if let Some(sources) = self.sources {
                    sources.touched.borrow_mut().ask(slot);
                }
                true
            }
            Holder::None => true,
            Holder::Undecided | Holder::Several => false,
        }
    }

    /// Whether a title may have bound the Seq-id `asked` ([`TitleBinds::takes`]).
    fn titles_take(&self, (number, id): Asked<'_>, table: &Handles) -> bool {
        let titles = self.sources.and_then(|sources| sources.titles.as_ref());
        titles.is_some_and(|titles| {
            let entry = number.map_or_else(|| table.read(id), |number| table.at(number));
            titles.takes(&entry, id)
        })
    }

    /// The handle and the own keys of the Seq-id `asked` where its lookup is still to make: the
    /// verdict in the object's table `table` does not tell it ([`Self::looks_up_alone`], which
    /// makes it then), the scope binds nothing for it yet (no answer kept, of the `-subject`
    /// Bioseqs or a query binding), and object 1 does not answer it.
    fn unbound(&self, asked: Asked<'_>, table: &Handles) -> Option<(ScopeHandle, OwnKeys)> {
        // Nor is an id that a title may have bound bound here.
        if self.titles_take(asked, table) || self.looks_up_alone(asked, table) {
            return None;
        }
        let (_, id) = asked;
        let key = ScopeHandle::of(id)?;
        if self.bound.contains(&key) {
            return None;
        }
        let own = OwnKeys::of(id);
        (!self.in_obj1(&own, id)).then_some((key, own))
    }

    /// The bound handles of `ids` (the object's lookups' Seq-ids), each with the first of
    /// the scope's queries (`positions`: the place of each in the [`EarlierStore`]) of the bound
    /// Bioseq, and the handles of `ids` that two objects' query data sources find and no lookup
    /// bound, where object 1 does not answer them ([`Self::query_lookup`]), each with the first
    /// query of the first data source's Bioseq, the handles of `ids` whose Bioseq NCBI picks by memory
    /// addresses, each with the first query of the one that stands for them in a query's report
    /// (`BindAnswer::ByAddress`), and the handles of `ids` that object 1's query locations
    /// resolved to the database's sequence ([`Self::located`]): what the object's
    /// [`ScopeBioseqs`] reads (`ScopeBioseqs::bind_queries`), by the
    /// numbers of the handles in the object's table `table`, which holds every id read here
    /// ([`AlignRows::note`], [`Handles::note_new`]). A handle that one Bioseq alone can answer
    /// ([`Holder::Sole`]) is left out: the scope's own find is that Bioseq's query.
    fn binds<'i>(
        &self,
        table: &Handles,
        positions: &[Option<usize>],
        ids: impl IntoIterator<Item = Asked<'i>>,
    ) -> QueryBinds {
        let mut binds = QueryBinds::default();
        let mut query_at: FxHashMap<usize, usize> = FxHashMap::default();
        for (at, position) in positions.iter().enumerate() {
            if let Some(position) = *position {
                query_at.entry(position).or_insert(at);
            }
        }
        // A handle without a number in the table would lose its answer.
        let entry_of = |(number, id): Asked<'_>| {
            let entry = number.map_or_else(|| table.read(id), |number| table.at(number));
            debug_assert!(entry.handle.is_some() || ScopeHandle::of(id).is_none());
            entry
        };
        if self.sources.is_none() {
            return binds;
        }
        let alike_at = |alike: Option<usize>| query_at.get(&alike?).copied();
        // Each handle once, by its number: the ids of one handle find the same.
        let mut seen: Vec<bool> = Vec::new();
        for (number, id) in ids {
            let entry = entry_of((number, id));
            let Some(handle) = entry.handle else {
                continue;
            };
            let at = handle as usize;
            if at >= seen.len() {
                seen.resize(at + 1, false);
            }
            if std::mem::replace(&mut seen[at], true) {
                continue;
            }
            let holder = self.verdict(entry.handle);
            if matches!(holder, Holder::Sole { .. }) {
                continue;
            }
            let key = table.handle_key(handle);
            // A handle that a lookup bound (the prefetch's, by a weak match too: a Seq-id that
            // no query Bioseq has, `gb|X|` of `gb|X.1|`, or a local `str "5"` of `id 5`): the
            // bound Bioseq's query.
            if let Some(pick) = self.bound.query(key) {
                match pick {
                    QueryPick::One(position) => {
                        if let Some(&at) = query_at.get(&position) {
                            binds.bind(handle, BindAnswer::Bound(at));
                        }
                    }
                    QueryPick::ByAddress { alike } => {
                        binds.bind(handle, BindAnswer::ByAddress(alike_at(alike)));
                    }
                }
                continue;
            }
            // A handle that object 1's query location resolved to the database's sequence stays
            // that sequence, and one that a `-subject` Bioseq answered stays that Bioseq
            // (`BindAnswer::Elsewhere`).
            if self.bound.subject(key).is_some() || matches!(self.located(id), Some((_, None))) {
                binds.bind(handle, BindAnswer::Elsewhere);
                continue;
            }
            if holder == Holder::None || self.titles_take((number, id), table) {
                continue;
            }
            let found = match self.later_finds(&entry.own, id) {
                None | Some(SourceFinds::One(QueryPick::One(_))) => continue,
                Some(found) => found,
            };
            if self.in_obj1(&entry.own, id) {
                continue;
            }
            match found {
                SourceFinds::One(pick) => {
                    binds.bind(handle, BindAnswer::ByAddress(alike_at(pick.reported())));
                }
                SourceFinds::Conflict { first, by_address } => {
                    if let Some(&at) = query_at.get(&first) {
                        binds.bind(handle, BindAnswer::Conflict { at, by_address });
                    }
                }
            }
        }
        binds
    }
}

/// The first positions of Bioseqs by their places (`Bioseq::place`), made on first use, so that
/// a position asked for each query or report walks the Bioseqs once.
#[derive(Default)]
struct PlaceIndex(std::cell::OnceCell<FxHashMap<usize, usize>>);

impl PlaceIndex {
    /// The first position of `bioseq` among `bioseqs`, each with its position (the same ones at
    /// each call).
    fn at<'v>(
        &self,
        bioseq: Bioseq<'_>,
        bioseqs: impl IntoIterator<Item = (usize, Bioseq<'v>)>,
    ) -> Option<usize> {
        let places = self.0.get_or_init(|| {
            let mut places = FxHashMap::default();
            for (at, held) in bioseqs {
                places.entry(held.place()).or_insert(at);
            }
            places
        });
        places.get(&bioseq.place()).copied()
    }
}

/// An object's own queries as its scope gives them ([`OwnQueries::entries`]).
struct OwnEntries<'a> {
    /// The query of each own query Bioseq, in order.
    entries: Vec<QueryEntry<'a>>,
    /// The own query Bioseqs whose query is another Bioseq of the scope, and the `-subject`
    /// Bioseqs of best ids: queries without a result set, after the rest.
    unshown: Vec<QueryEntry<'a>>,
    /// Whether object 1's query locations were looked up again for one of them.
    located: bool,
}

/// The query Bioseqs of the object formatted now (`bioseqs`), which the [`EarlierStore`] keeps
/// from position `base` on after it, with the index of their places, made on first use (the
/// positions that `QueryScope::binds` reads).
struct OwnQueries<'a> {
    bioseqs: Vec<Bioseq<'a>>,
    /// The two Seq-ids of each (`QueryEntry::request_bioseq_ids`), read once.
    ids: Vec<QueryIds<'a>>,
    base: usize,
    places: PlaceIndex,
}

impl<'a> OwnQueries<'a> {
    fn new(bioseqs: Vec<Bioseq<'a>>, base: usize) -> Self {
        OwnQueries {
            ids: (bioseqs.iter())
                .map(|&bioseq| QueryEntry::request_bioseq_ids(bioseq))
                .collect(),
            bioseqs,
            base,
            places: PlaceIndex::default(),
        }
    }

    /// The position of `bioseq` (by its place), if it is one of them.
    fn at(&self, bioseq: Bioseq<'_>) -> Option<usize> {
        let own = self.bioseqs.iter().copied().enumerate();
        self.places.at(bioseq, own).map(|at| self.base + at)
    }

    /// The Seq-ids by which the reports look the object's queries `queries` up, whose query Bioseqs
    /// these are.
    fn asked<'q>(&'q self, queries: &'q Queries) -> Vec<&'q ParsedSeqId> {
        let own = self.ids.iter().flatten().copied().flatten();
        own.chain(queries.seq_locs().filter_map(seq_loc_id))
            .collect()
    }

    /// The queries `queries` of the object, whose query Bioseqs these are, for a scope of the
    /// object alone but for object 1's queries and their Bioseqs `obj1` (`None` in object 1).
    fn alone<'q>(
        &'q self,
        queries: &'q Queries,
        obj1: Option<(&'q Queries, &'q [Bioseq<'a>])>,
    ) -> QueriesAlone<'q, 'a> {
        let locations = |queries: &'q Queries| queries.seq_locs().filter_map(seq_loc_id).collect();
        QueriesAlone {
            locations: locations(queries),
            bioseqs: &self.bioseqs,
            ids: &self.ids,
            obj1_locations: obj1.map_or_else(Vec::new, |(queries, _)| locations(queries)),
            obj1_bioseqs: obj1.map_or(&[], |(_, bioseqs)| bioseqs),
        }
    }

    /// The Bioseq at the position `at` of the [`EarlierStore`], if one of these.
    fn get(&self, at: usize) -> Option<Bioseq<'a>> {
        self.bioseqs.get(at.checked_sub(self.base)?).copied()
    }

    // NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:149-166
    // NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:1115-1126
    /// The object's own queries as the scope gives them, each the whole sequence of its query
    /// Bioseq's first Seq-id, looked up in the order of the scope's places: a handle that object
    /// 1's query locations resolved, a `-subject` Bioseq or an earlier query Bioseq that a lookup
    /// before bound, object 1's query Bioseqs, else the own query Bioseq (all but the last in
    /// XML2/JSON objects 2..N alone, `is_xml2`). `obj1`: object 1's queries, `None` in object 1
    /// and every other format, and `obj1_bioseqs`, their query Bioseqs; `query_scope`,
    /// `bindings` and `table`: the object's, after the prefetch's binds.
    fn entries(
        &self,
        is_xml2: bool,
        inputs: &ObjectInputs<'_>,
        (obj1, obj1_bioseqs): (Option<&'a Queries>, &[Bioseq<'a>]),
        (earlier, subject_bioseqs): (&EarlierQueries<'a>, &[Bioseq<'a>]),
        (query_scope, bindings, table): (&QueryScope<'_, '_>, &ScopeBindings, &Handles),
    ) -> Result<OwnEntries<'a>> {
        let believe = inputs.believe;
        // XML2/JSON objects 2..N: the whole sequence of a query Bioseq's first Seq-id, which
        // the scope finds where it found it before: a Seq-id whose handle one of object 1's
        // query locations resolved is that sequence (`ScopeIds::obj1_located`, the location's
        // lookup again): the first of object 1's queries whose scope found it
        // (`QueryEntry::found`) and whose location has the handle that `located` gives.
        let mut obj1_entries: Option<(Vec<QueryEntry<'_>>, FxHashMap<ScopeHandle, usize>)> = None;
        let mut entries = Vec::with_capacity(self.bioseqs.len());
        // The own Bioseqs whose query is another Bioseq of the scope: the object's query
        // data source holds them all the same, so a lookup of another of their Seq-ids finds
        // them (rows `wkfl3_L2Ggpi_*`), as queries without a result set, after the rest.
        let mut unshown = Vec::new();
        // The entry of an own Seq-id in the object's table, which holds each of them where a
        // lookup before bound a handle or the scope has query data sources: one find for all
        // the lookups of the id below.
        let asks = is_xml2 && (!bindings.answers.is_empty() || query_scope.sources.is_some());
        let entry_of = |id: Option<&ParsedSeqId>| {
            let entry = table.kept(id.filter(|_| asks)?);
            debug_assert!(entry.is_some() || query_scope.sources.is_none(), "{id:?}");
            entry
        };
        for (&bioseq, &[first, best]) in self.bioseqs.iter().zip(&self.ids) {
            let kept = first.and_then(|id| query_scope.located(id));
            if let (Some((kept, taken)), Some(obj1)) = (kept, obj1) {
                // A `-subject` Bioseq that object 1's location took: the scope's kept handle.
                if let Some(at) = taken {
                    let entry = QueryEntry::new(subject_bioseqs[at], believe);
                    entries.push(entry.at_location(kept).kept());
                    unshown.push(QueryEntry::new(bioseq, believe));
                    continue;
                }
                let (located, index) = match &mut obj1_entries {
                    Some(located) => located,
                    None => {
                        let located = object_queries(
                            inputs,
                            obj1,
                            subject_bioseqs,
                            STRUCTURED_FORMATS,
                            None,
                        )?;
                        // The locations of the queries whose scope found them alone.
                        let mut index = FxHashMap::default();
                        for (at, entry) in located.iter().enumerate() {
                            let found = entry.location().filter(|_| entry.found());
                            if let Some(key) = found.and_then(ScopeHandle::of) {
                                index.entry(key).or_insert(at);
                            }
                        }
                        obj1_entries.insert((located, index))
                    }
                };
                // By the location's handle: with a database `id` can be another Seq-id of the
                // location's sequence (`ScopeIds::keep`).
                if let Some(&at) = ScopeHandle::of(kept).and_then(|key| index.get(&key)) {
                    entries.push(located[at].kept());
                    unshown.push(QueryEntry::new(bioseq, believe));
                    continue;
                }
            }
            let best_entry = entry_of(best);
            // XML2/JSON: a Seq-id that a `-subject` Bioseq answered before stays that Bioseq's
            // (rows `wkfl3_ds1_*` to `wkfl3_ds4_*`): the query is the one of a location that
            // the Bioseq gives; of the best id alone, which the HSPs' rows ask, a query
            // without a result set.
            let of_subject = |id: Option<&ParsedSeqId>, entry: Option<IdEntry>| {
                let subject = *subject_bioseqs.get(bindings.bound_subject(entry?, table)?)?;
                Some(QueryEntry::new(subject, believe).at_location(id?))
            };
            let first_entry = if first == best {
                best_entry
            } else {
                unshown.extend(of_subject(best, best_entry));
                entry_of(first)
            };
            if let Some(entry) = of_subject(first, first_entry) {
                entries.push(entry);
                unshown.push(QueryEntry::new(bioseq, believe));
                continue;
            }
            // XML2/JSON: a Seq-id that an earlier lookup bound finds the bound Bioseq
            // (`ScopeBindings`; cell `H10`).
            let bound = best_entry
                .and_then(|entry| bindings.bound(entry, table))
                .and_then(|at| earlier.get(at));
            if let Some(bound) = bound {
                entries.push(QueryEntry::new(bound, believe));
                unshown.push(QueryEntry::new(bioseq, believe));
                continue;
            }
            // Priority-1 Bioseq from object 1 beats later priority-9 `AddScope` Bioseqs
            // in XML2/JSON (`blast_formatter.cpp:486`).
            let resolved = (best_entry.zip(best))
                .and_then(|(entry, id)| query_scope.obj1_finds(&entry.own, id))
                .and_then(|at| Some((at, *obj1_bioseqs.get(at)?)));
            let own = QueryEntry::new(bioseq, believe);
            entries.push(match resolved {
                // Of object 1's query data source (`QueryEntry::in_obj1_source`).
                Some((at, obj1)) => {
                    unshown.push(own);
                    QueryEntry::new(obj1, believe).in_obj1_source(at)
                }
                None => own,
            });
        }
        Ok(OwnEntries {
            entries,
            unshown,
            located: obj1_entries.is_some(),
        })
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/api/remote_blast.cpp:2076-2087
    /// The results' query id (`CSearchResults::GetSeqId`) of the object's query `q`, whose entry
    /// is `entry`: the best id of its own query Bioseq of the request
    /// (`s_ExtractQueryIdsFromBioseqSet`), also where NCBI's scope gives it another Bioseq (one
    /// that an earlier lookup bound its handle to, or object 1's: `QueryEntry::new` of that
    /// Bioseq) or the sequence that object 1's location resolved (`QueryEntry::kept`, which
    /// [`Self::seq_ids`] gives no id to show a query for); a query location's Seq-id. The one id
    /// that the readers of an object's results compare with a held report's ([`joins_held`]).
    /// Line RG-F3 item WKF-L3, cells `K2ISS_15` and `K2SII_15` of WKFL3-17k (NCBI
    /// BLAST+ 2.17.0 rc 0, twice): object 2's prefetch binds `lcl|"5"` to object 2's query
    /// `lcl|5`, and object 3's query `lcl|"5"` reads that Bioseq: its HSP is aligned. Row
    /// `wkfl3_keptjoin_15`: object 2's first query keeps object 1's location, and its second one
    /// joins the held report all the same.
    fn result_id<'q>(&'q self, q: usize, entry: &'q QueryEntry<'_>) -> Option<&'q ParsedSeqId> {
        match self.ids.get(q) {
            Some(&[_, own]) => own,
            None => entry.seq_ids()[1],
        }
    }

    // NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:149-166
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/remote_blast.cpp:2076-2087
    /// The Seq-ids in NCBI's query vector and of its result (`QueryEntry::seq_ids`) of the
    /// object's query `q`, whose entry is `entry`: of its own query Bioseq of the request
    /// (`QueryEntry::request_bioseq_ids`: the vector holds the whole of its first id), also where
    /// NCBI's scope gives it another Bioseq (one that an earlier lookup bound its handle to, or
    /// object 1's), whose report shows what the scope finds for that first id; the entry's own
    /// for any other query (none for one that object 1's location resolved, which its report
    /// shows itself; its result's id is [`Self::result_id`]). Line RG-F3 item WKF-L3, rows `wkfl3_L2Rsgs_*` of WKFL3-17k4 (NCBI
    /// BLAST+ 2.17.0 rc 0, twice): object 3's query `lcl|"5"`, bound to object 2's Bioseq
    /// \[`gb|AB000021.1|`, `lcl|"5"`\], shows that Bioseq's `AB000021.1` and title.
    fn seq_ids<'q>(&self, q: usize, entry: &'q QueryEntry<'_>) -> QueryIds<'q>
    where
        'a: 'q,
    {
        let ids = entry.seq_ids();
        match self.ids.get(q).filter(|_| ids[1].is_some()) {
            Some(&own) => own,
            None => ids,
        }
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
/// `ScopeBioseqs::row_query`'s index of `QueryLookups::entry`) and those of them whose own
/// lookups give another answer than the `Hit`'s subject (`own`: index among `aligns`, in order,
/// with the subject index of another `-subject` Bioseq, or `None` where the lookup of the
/// Seq-align's query id or subject id gives no Bioseq: its HSP is the `catch`'s).
struct HitGroup<'a, S> {
    subject: S,
    aligns: Vec<ReadAlign<'a>>,
    rows: Vec<usize>,
    own: Vec<(usize, Option<usize>)>,
}

/// The groups of result sets `groups` with each subject an index among the object's `sources`
/// subjects and its unscoped ids after them (`HitSubject::index`).
fn indexed_groups(
    groups: Vec<Vec<HitGroup<'_, HitSubject>>>,
    sources: usize,
) -> Vec<Vec<HitGroup<'_, usize>>> {
    (groups.into_iter())
        .map(|groups| {
            (groups.into_iter())
                .map(|group| HitGroup {
                    subject: group.subject.index(sources),
                    aligns: group.aligns,
                    rows: group.rows,
                    own: group.own,
                })
                .collect()
        })
        .collect()
}

/// The scope that `group_set` groups a result set's Seq-aligns in: the object's scope, its inputs
/// and those of its lookups; XML2/JSON's scope of the queries (`query_scope`); and the numbers in
/// the object's table of the two Seq-ids of each row of the set (`numbers`, [`AlignRows::report_rows`]; `None` where the
/// object's rows are not numbered: each lookup finds its Seq-id).
struct GroupPlace<'p, 'b, 'r, 'db, 's, 'k> {
    scope: &'p ScopeBioseqs<'b, 'r>,
    inputs: &'p ObjectInputs<'db>,
    scope_inputs: &'p ScopeInputs<'db>,
    query_scope: Option<&'p QueryScope<'s, 'k>>,
    numbers: Option<&'p [[u32; 2]]>,
}

/// What the lookup of a Seq-align's subject id finds (`group_set`): the subject (index), `None`
/// where it gives no Bioseq, and the conflicts that explain it.
struct SubjectFound {
    source: Option<usize>,
    /// `ScopeBioseqs::subject_conflict`.
    conflict: Option<(usize, bool)>,
    /// `ScopeBioseqs::query_conflict`.
    query_conflict: Option<(usize, bool)>,
}

/// The FASTA ids of the hits' subjects that no Bioseq of the scope holds (`group_set`), in the
/// order first seen, each with its `len` (`SubjectMiss::Conflict`'s data source length, else -1)
/// and the exception that each load of the subject throws (`SubjectSource::load_throws`), and
/// each one's place among them (`at`: no scan of those seen before).
#[derive(Default)]
struct Unscoped {
    ids: Vec<(Vec<u8>, SubjectPos, Option<NcbiException>)>,
    at: FxHashMap<Vec<u8>, usize>,
}

impl Unscoped {
    /// The place of `fasta_id` among the ids, added with its `len` and the exception `throws` of
    /// its load where first seen.
    fn place(
        &mut self,
        fasta_id: Vec<u8>,
        len: SubjectPos,
        throws: Option<&NcbiException>,
    ) -> usize {
        let next = self.ids.len();
        let ids = &mut self.ids;
        *self.at.entry(fasta_id).or_insert_with_key(|fasta_id| {
            ids.push((fasta_id.clone(), len, throws.cloned()));
            next
        })
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:405-417
    /// Adds the names and the length of each id to `names` and `lengths`, after the object's
    /// subjects (`HitSubject::index`). Of an id whose lookup in the database throws on the id
    /// itself (`SubjectSource::thrown`), the load throws in its place: outfmt 5 writes the
    /// `catch`'s `Hit`, XML2 and JSON leave the query's report there
    /// (`SubjectNames::of_lookup_throw`; NCBI BLAST+ 2.17.0, line DBID pig-bf-throws).
    fn name_into(self, names: &mut Vec<SubjectNames>, lengths: &mut SubjectLengths) {
        for (fasta_id, len, throws) in self.ids {
            names.push(match throws {
                Some(exception) => SubjectNames::of_lookup_throw(fasta_id, exception),
                None => SubjectNames::of_unloaded(fasta_id),
            });
            lengths.push(len);
        }
    }
}

/// What `group_set` adds to: the queries of the Seq-aligns (`ScopeBioseqs::row_query`), the
/// object's subjects (`Subjects::index_of`), the Seq-align subject ids that no Bioseq of the scope
/// holds (`Unscoped`), and the subject id of each Seq-align that the pruning keeps (scratch,
/// `prune_seqalign_len`).
struct GroupState<'s, 'r, 'db, 'a> {
    lookups: &'s mut QueryLookups<'r>,
    subjects: &'s mut Subjects<'db>,
    unscoped: &'s mut Unscoped,
    subject_ids: &'s mut Vec<(Option<&'a ParsedSeqId>, bool)>,
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:710-719
// NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:2117-2157, 2935-2969
/// The `Hit`s of one result set's Seq-aligns `set` (`ungapped`: of an ungapped search, whose
/// Dense-diags `read_set` makes Seq-aligns of their own) after the pruning to `hitlist` subjects
/// (`prune_seqalign_len`), each of one subject (`HitGroup`), looked up in `place`'s scope: each
/// Seq-align's query (`ScopeBioseqs::row_query`) and each `Hit`'s subject, one of the object's
/// subjects (`Subjects::index_of`) or a Seq-align id that the scope gets no Bioseq for: of an
/// object without a database that no Bioseq of it holds (`ScopeBioseqs::holds_none`), that a
/// database lacks (`SubjectSource::NoBioseq`) or that the scope finds in two copies of the
/// `-subject` Bioseqs (`ScopeBioseqs::subject_conflict`), whose `Hit` is the `catch`'s, named
/// after the object's subjects (`HitSubject::Unscoped`). NCBI looks up both ids of each Seq-align
/// for its HSP: a later Seq-align of a `Hit` whose own ids are answered otherwise is in
/// `HitGroup::own`. XML2 and JSON (`GroupPlace::query_scope`) leave the query's report at the
/// load of a subject whose lookup throws (`SubjectSource::load_throws`), before any HSP of its
/// `Hit`: that `Hit` is the last group, and none of the Seq-aligns after its first is looked up.
fn group_set<'a, 'r, 'db>(
    set: &[V<'a>],
    ungapped: bool,
    hitlist: u32,
    place: &GroupPlace<'_, '_, 'r, 'db, '_, '_>,
    state: GroupState<'_, 'r, 'db, 'a>,
) -> Result<Vec<HitGroup<'a, HitSubject>>> {
    let GroupPlace {
        scope,
        inputs,
        scope_inputs,
        query_scope,
        numbers,
    } = *place;
    let GroupState {
        lookups,
        subjects,
        unscoped,
        subject_ids,
    } = state;
    let formats = inputs.formats();
    let unheld = |id: &ParsedSeqId, number: Option<u32>| -> Result<bool> {
        Ok(inputs.database.is_none() && scope.holds_none(id, number, formats)?)
    };
    let is_xml2 = query_scope.is_some();
    let no_bioseq = |subjects: &Subjects<'_>, at: usize| {
        matches!(subjects.sources[at], SubjectSource::NoBioseq(_))
    };
    // The two copies of the `-subject` Bioseqs that the lookup of a Seq-id in an XML2/JSON object
    // 2..N finds: of a Seq-align's subject id, and of its query id that no query data source
    // answers (`QueryScope::query_lookup`), a location's or a row's (`ScopeBioseqs::subject_row`).
    let two_copies = |id: &ParsedSeqId, number: Option<u32>| scope.subject_conflict(id, number);
    // A Seq-id whose lookup in an XML2/JSON object 2..N finds two copies of the `-subject`
    // Bioseqs (`two_copies`), or two objects' query data sources that hold it, unbound
    // (`ScopeBindings`), gets no Bioseq, as one that nothing holds.
    let find = |subjects: &mut Subjects<'db>,
                sid: &ParsedSeqId,
                number: Option<u32>|
     -> Result<SubjectFound> {
        let conflict = two_copies(sid, number);
        let query_conflict = scope.query_conflict(sid, number);
        let source = if conflict.is_some() || query_conflict.is_some() || unheld(sid, number)? {
            None
        } else {
            Some(subjects.index_of(inputs, scope, sid)?)
        };
        Ok(SubjectFound {
            source,
            conflict,
            query_conflict,
        })
    };
    let query_scope = query_scope.filter(|scope| scope.asks());
    let all = read_set(set, ungapped);
    debug_assert!(
        numbers.is_none_or(|rows| rows.len() == all.len()),
        "the numbered rows are the report's"
    );
    subject_ids.clear();
    let kept = prune_seqalign_len(&all, hitlist, |id, new_subject| {
        subject_ids.push((id, new_subject));
    })
    .map_err(stop_error)?;
    let mut groups: Vec<HitGroup<'a, HitSubject>> = Vec::new();
    let mut prev_id: Option<&ParsedSeqId> = None;
    // The subject id of the Seq-align before and the subject that its own lookup found, and the
    // query id before with whether its lookup conflicts: equal ids find the same.
    let mut found_before: Option<(&ParsedSeqId, Option<usize>)> = None;
    let mut query_before: Option<(&ParsedSeqId, bool)> = None;
    // Whether the last group's subject ended the report (XML2 and JSON).
    let mut left = false;
    let rows = all[..kept].iter().zip(subject_ids.iter());
    for (at, (&align, &(sid, new_subject))) in rows.enumerate() {
        let [query_number, subject_number] = numbers.map_or([None; 2], |rows| rows[at].map(Some));
        let Some(sid) = sid else {
            return Err(refused("a discontinuous (disc) Seq-align"));
        };
        let query_id = align.seq_id(0).map_err(stop_error)?;
        if left {
            continue;
        }
        let row = scope.row_query(query_id, query_number, lookups, scope_inputs, subjects)?;
        let query_conflicted = match (query_scope, query_before) {
            (None, _) => false,
            (Some(_), Some((id, conflicted))) if id == query_id => conflicted,
            // A title may have bound the id.
            (Some(query_scope), _)
                if query_scope.titles_take((query_number, query_id), scope.table()) =>
            {
                false
            }
            (Some(query_scope), _) => {
                let in_subjects = |id: &ParsedSeqId| two_copies(id, query_number).is_some();
                let conflicted = query_scope
                    .query_lookup(Some((query_number, query_id)), in_subjects, scope.table())
                    .conflicted;
                query_before = Some((query_id, conflicted));
                conflicted
            }
        };
        // Where the hit so far is the Seq-align before alone, the pruning compared the two
        // ids already (`prev_id` is that Seq-align's subject id).
        let same = if groups.last().is_none_or(|group| group.aligns.len() == 1) {
            !new_subject
        } else {
            prev_id.is_some_and(|prev| compare(sid, prev) == Sic::Yes)
        };
        if same {
            if let Some(group) = groups.last_mut() {
                // A Seq-align of another Bioseq, of the `-subject` or the database, than the
                // hit's first Seq-align's (their ids match, as `gb|X|` and `gb|X.1|`): the hit is
                // that one's, the HSP its own Bioseq's (its letters), as in the pairwise report (`PlannedQuery::subject_of`; NCBI
                // BLAST+ 2.17.0, line DBID s7wk S1); one whose own lookup finds none has the
                // `catch`'s HSP. Equal ids find the same: no lookup.
                let first = match group.subject {
                    HitSubject::Source(first) => Some(first),
                    HitSubject::Unscoped(_) => None,
                };
                let source = match found_before {
                    Some((id, source)) if id == sid => source,
                    _ => {
                        let source = find(subjects, sid, subject_number)?
                            .source
                            .filter(|&source| !no_bioseq(subjects, source));
                        if let Some(source) = source {
                            // The HSP reads the letters of a database sequence.
                            (inputs.loaders)
                                .note_subject_read(&subjects.sources[source], SubjectRead::Loads);
                        }
                        found_before = Some((sid, source));
                        source
                    }
                };
                let own = source.filter(|_| !query_conflicted);
                if own != first {
                    group.own.push((group.aligns.len(), own));
                }
                group.aligns.push(align);
                group.rows.push(row);
            }
        } else {
            // Of a conflict, the `catch`'s `Hit`, whose `len` the data source gives (cells `Fc`,
            // `Ff` of WKFL3-16a), or the first added holder of two objects' query data sources
            // (cell `H8_15p0`).
            let SubjectFound {
                source,
                conflict,
                query_conflict,
            } = find(subjects, sid, subject_number)?;
            if let Some(source) = source {
                // The hit's `len`, which its first Seq-align's id gives.
                if is_xml2 && subjects.length_by_spelling(inputs, scope, sid, source)? {
                    return Err(refused(
                        "a hit on a local Seq-id that a query location names in another letter \
                         case, where NCBI BLAST+ shows no sequence but the length that the \
                         database gives",
                    ));
                }
                // The hit's report reads its subject's Bioseq (where NCBI makes the hit: a held
                // report's at its flush).
                inputs
                    .loaders
                    .note_subject_read(&subjects.sources[source], SubjectRead::Extracts(scope));
            }
            let throws = source.and_then(|source| subjects.sources[source].load_throws());
            left = is_xml2 && throws.is_some();
            let subject =
                if let Some(source) = source.filter(|&source| !no_bioseq(subjects, source)) {
                    HitSubject::Source(source)
                } else {
                    let mut fasta_id = Vec::new();
                    crate::seqid::label::fasta(sid, &mut fasta_id);
                    let len = match query_conflict {
                        Some((_, true)) => {
                            return Err(refused(&format!(
                                "a subject id that names several query Bioseqs, {}",
                                crate::seqid::relation::PICKED_BY_ADDRESS
                            )))
                        }
                        Some((at, false)) => SubjectPos::from(
                            (scope.queries[at].bioseq())
                                .and_then(|bioseq| bioseq.length())
                                .unwrap_or(0),
                        ),
                        None => conflict
                            .map(|(at, by_address)| conflict_len(scope, at, by_address))
                            .transpose()?
                            .unwrap_or(-1),
                    };
                    HitSubject::Unscoped(unscoped.place(fasta_id, len, throws))
                };
            let source = match subject {
                HitSubject::Source(source) => Some(source),
                HitSubject::Unscoped(_) => None,
            };
            found_before = Some((sid, source));
            let caught = query_conflicted && source.is_some();
            groups.push(HitGroup {
                subject,
                aligns: vec![align],
                rows: vec![row],
                own: if caught { vec![(0, None)] } else { Vec::new() },
            });
            prev_id = Some(sid);
        }
    }
    Ok(groups)
}

/// The subject of a `Hit` that `HspMaker::fill_hit` makes: its source (`None`: a Seq-align id that
/// no Bioseq holds), its names, the length that it declares, whether it is a nucleotide sequence
/// (`ObjectSubjects::subject_na`) and the hit's Seq-aligns of their own subject (`own_sources`).
struct HitOf<'s, 'n> {
    source: Option<&'s SubjectSource>,
    names: Cow<'n, SubjectNames>,
    length: SubjectPos,
    na: bool,
    own: Vec<(usize, Option<OwnSubject<'s>>)>,
}

/// Writes the iterations of the currently held XML2/JSON query, their `Hit`s made at its flush
/// (`make_held`), to `writer` and `output`; their query is looked up in the scope `query_scope`
/// of the object whose table `table` gives, asked only where a report is held (the table of an
/// object whose replay is begun makes the lookups after the prefetch's).
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2380-2393
fn flush_held_iters<'t>(
    iters: Vec<HeldIter<'_>>,
    writer: &mut DocWriter,
    head: &DocHead,
    (query_scope, table): (&QueryScope<'_, '_>, impl FnOnce() -> &'t Handles),
    buf: &mut Vec<u8>,
    output: &mut Output<'_>,
    diag: &mut Diag,
) -> Result<()> {
    if iters.is_empty() {
        return Ok(());
    }
    let table = table();
    head.report_data()?;
    // The report's one query is the first held iteration's shown query (`HeldPlace::of`).
    let first = &iters[0].query;
    let places: Vec<HeldPlace> = (0..iters.len())
        .map(|idx| HeldPlace::of((query_scope, table), first, idx > 0))
        .collect::<Result<_>>()?;
    let run = head.xml_run();
    for (mut iter, place) in iters.into_iter().zip(places) {
        if place.query_conflicted {
            iter.conflict();
        }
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

// NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:2935-2969
/// The `len` of the `catch`'s `Hit` of a subject id whose lookup finds two copies of the
/// `-subject` Bioseqs (`SubjectMiss::Conflict`): the length that the data source gives, of its
/// Bioseq at `source` (`GetSequenceLength`; cells `Fc`, `Ff` of WKFL3-16a); refused where it
/// takes that Bioseq among several of differing lengths by memory addresses (`by_address`).
fn conflict_len(
    scope: &ScopeBioseqs<'_, '_>,
    source: usize,
    by_address: bool,
) -> Result<SubjectPos> {
    if by_address {
        return Err(refused(&format!(
            "a subject id that names several -subject Bioseqs, {}",
            crate::seqid::relation::PICKED_BY_ADDRESS
        )));
    }
    let length = scope.subjects[source].length().unwrap_or(0);
    Ok(SubjectPos::from(length))
}

/// The values of the reports held past their objects (`held`, [`HeldSet::Kept`]), expanded for
/// the object that flushes them: each kept result set's Seq-aligns (`sets`) and the `-subject`
/// Bioseq that its query location takes (`located`, [`HeldQuery::Subject`]).
#[derive(Default)]
struct HeldValues {
    sets: Vec<Vec<(u16, Value)>>,
    located: Vec<Option<usize>>,
}

impl HeldValues {
    /// The values of the kept reports of `held`.
    fn of(held: &[HeldReport<'_>]) -> Self {
        let mut values = HeldValues::default();
        for report in held {
            if let HeldSet::Kept { aligns, query, .. } = &report.set {
                let set = (0..aligns.len()).filter_map(|at| aligns.get(at));
                values.sets.push(set.collect());
                values.located.push(match query {
                    HeldQuery::Subject { taken, .. } => Some(*taken),
                    HeldQuery::Earlier(_) | HeldQuery::None => None,
                });
            }
        }
        values
    }

    /// The values of the kept reports of `held` that an object flushes, whose results' query ids
    /// are `result_ids`: where one of them ends the held report (`ends_held`) or the object is the
    /// archive's last (`last`, whose end flushes it); none otherwise.
    fn flushed<'i>(
        held: &[HeldReport<'_>],
        last: bool,
        result_ids: impl Iterator<Item = Option<&'i ParsedSeqId>>,
    ) -> Self {
        if Self::flushes(held, last, result_ids) {
            Self::of(held)
        } else {
            HeldValues::default()
        }
    }

    /// Whether [`Self::flushed`] gives the values of the kept reports.
    fn flushes<'i>(
        held: &[HeldReport<'_>],
        last: bool,
        mut result_ids: impl Iterator<Item = Option<&'i ParsedSeqId>>,
    ) -> bool {
        let kept = held
            .iter()
            .any(|report| matches!(report.set, HeldSet::Kept { .. }));
        kept && (last || result_ids.any(|id| ends_held(held, id)))
    }

    /// The Seq-aligns of each kept result set (`PrefetchAligns::held`, `group_set`).
    fn sets(&self) -> Vec<Vec<V<'_>>> {
        (self.sets.iter())
            .map(|set| set.iter().map(|(ty, align)| V::new(*ty, align)).collect())
            .collect()
    }

    /// The queries of the kept reports of `held` (whose values these are) in the flushing
    /// object's scope, after its own ([`HeldQuery`]): of the earlier objects' query Bioseqs
    /// `earlier` or of the `-subject` Bioseqs `subjects` (each that holds the location's Seq-id:
    /// the flush's lookup may take another than its object's did, cells `e1` to `e3` of review 9
    /// M-9) or a location that none holds; none for a database's sequence (`database`), nor for a
    /// query Bioseq that is the flushing object's own. A held query location of a `-subject` Bioseq is a query at its location (`QueryEntry::at_location`) whatever the
    /// flushing object's queries are (locations, Bioseqs, or none at an Error object): NCBI's
    /// query data source holds no Bioseq of a location, and the lookups find it through the
    /// `-subject` Bioseq that its location took (`ScopeBioseqs::locations_holding`; rows
    /// `wkfl3_Ec_15`, `wkfl3_Nb_15`, `wkfl3_Nc_15`, `wkfl3_LF*`, `wkfl3_G1_15p0` and
    /// `wkfl3_G2_15p0` of line RG-F3 item WKF-L3).
    fn entries<'v>(
        &self,
        held: &[HeldReport<'_>],
        earlier: &EarlierQueries<'v>,
        subjects: &[Bioseq<'v>],
        (believe, database): (bool, bool),
    ) -> Vec<QueryEntry<'v>> {
        let kept = held.iter().filter_map(|report| match &report.set {
            HeldSet::Kept { query, .. } => Some((query, &report.query)),
            _ => None,
        });
        let mut entries = Vec::with_capacity(self.sets.len());
        for ((query, shown), _) in kept.zip(&self.sets) {
            let location = shown.location.as_deref();
            let (taken, holders) = match query {
                HeldQuery::Earlier(at) => {
                    entries.extend(earlier.entry(*at, believe));
                    continue;
                }
                HeldQuery::Subject { taken, holders } => (taken, holders),
                // A location that no `-subject` Bioseq holds.
                HeldQuery::None if !database => {
                    let id = shown.result_id();
                    entries.extend(id.map(|id| QueryEntry::unresolved(id, believe, None)));
                    continue;
                }
                HeldQuery::None => continue,
            };
            let others = holders.iter().filter(|&at| at != taken);
            for bioseq in std::iter::once(taken).chain(others) {
                let Some(&bioseq) = subjects.get(*bioseq) else {
                    continue;
                };
                let entry = QueryEntry::new(bioseq, believe);
                // A query Bioseq whose id the scope gives this Bioseq is a query at that id: the
                // query data source does not hold it.
                entries.push(match location.or_else(|| shown.result_id()) {
                    Some(location) => entry.at_location(location),
                    None => entry,
                });
            }
        }
        entries
    }
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:481-488
// NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:206-216
/// The query Bioseqs that XML2/JSON's one scope keeps for the objects after theirs (`AddScope`
/// of each object's queries' scope), each at its position: object 1's first (`obj1` of them,
/// which `Document::obj1_queries` holds), then those of the objects 2..N (`values`: a compact
/// copy of each with its value's type, kept from the end of its object to the end of the run,
/// the one copy LOSAT keeps of them); and the index of their Seq-ids (`index`, the first Bioseq
/// of each key, [`index_keys`]; `more`, the later Bioseqs of a key that several have). Both
/// grow once per object, object 1's at the first object after it (`index_obj1`, none for an
/// archive of one object); a later object expands only the Bioseqs that its lookups' ids find
/// ([`EarlierStore::found`]). Empty elsewhere (`-outfmt 5`, whose scope each object makes
/// again).
#[derive(Default)]
struct EarlierStore {
    obj1: Option<usize>,
    values: CompactValues,
    index: ScopeIndex,
    more: FxHashMap<u64, Vec<usize>>,
    /// The query data sources added after object 1's ([`ScopeSources`]), in order, each by the
    /// position of its first Bioseq: one for each object 2..N with query Bioseqs, and one more of
    /// the same Bioseqs for each Error object after it ([`Self::readd`]), of the same start.
    starts: Vec<usize>,
    /// The start of the last object's query data source; `None` for object 1 and for an object
    /// without query Bioseqs.
    previous: Option<usize>,
    /// The number of Seq-ids of the indexed Bioseqs of objects 2..N up to each ([`Self::slot`]):
    /// the ones kept (`values`) and, once [`Self::index_own`] indexed them, those of the object
    /// formatted now.
    slot_ends: Vec<u32>,
}

impl EarlierStore {
    /// The number of Bioseqs kept.
    fn len(&self) -> usize {
        self.obj1.unwrap_or(0) + self.values.len()
    }

    /// Indexes object 1's query Bioseqs (`obj1`, `Document::obj1_queries`) once, before the
    /// first object after it reads the store.
    fn index_obj1(&mut self, obj1: Option<&Queries>) {
        if let (None, Some(queries)) = (self.obj1, obj1) {
            let bioseqs = queries.bioseqs();
            self.index_bioseqs(&bioseqs);
            self.obj1 = Some(bioseqs.len());
            debug_assert!(self.slot_ends.is_empty(), "object 1 comes first");
        }
    }

    /// Indexes the Seq-ids of `bioseqs`, the query Bioseqs of an object 2..N, at the positions
    /// that [`Self::add`] gives them after the object: before the object's lookups, whose
    /// holders ([`Self::found`]) they are too. Nothing where they are indexed.
    fn index_own(&mut self, bioseqs: &[Bioseq<'_>]) {
        if self.slot_ends.len() > self.values.len() {
            return;
        }
        self.index_bioseqs(bioseqs);
        let mut end = self.slot_ends.last().copied().unwrap_or(0);
        self.slot_ends.extend(bioseqs.iter().map(|bioseq| {
            end += u32::try_from(bioseq.ids().count()).expect("a Bioseq's Seq-ids fit in u32");
            end
        }));
    }

    /// The number of the Seq-id `nth` of the Bioseq at the position `at` among all Seq-ids of the
    /// query Bioseqs of objects 2..N, for [`TouchedBioseqs::asked`].
    fn slot(&self, at: usize, nth: usize) -> u32 {
        let before = (at - self.obj1.unwrap_or(0)).checked_sub(1);
        let start = before.map_or(0, |before| self.slot_ends[before]);
        start + u32::try_from(nth).expect("a Bioseq's Seq-ids fit in u32")
    }

    /// Keeps the query Bioseqs `bioseqs` of an object 2..N at the end of the store and indexes
    /// their Seq-ids ([`Self::index_own`]); the position of the first.
    fn add(&mut self, bioseqs: &[Bioseq<'_>]) -> usize {
        let base = self.len();
        self.previous = (!bioseqs.is_empty()).then_some(base);
        self.starts.extend(self.previous);
        self.index_own(bioseqs);
        self.values.extend(bioseqs.iter().map(|bioseq| {
            let value = bioseq.value();
            (value.ty, value.value)
        }));
        base
    }

    /// Adds the Seq-ids of `bioseqs`, the next ones of the store, to its index.
    fn index_bioseqs(&mut self, bioseqs: &[Bioseq<'_>]) {
        for (at, bioseq) in (self.len()..).zip(bioseqs) {
            for id in bioseq.ids() {
                let more = &mut self.more;
                (self.index).add_noting(at, OwnKeys::of(id).keys(), id, |key| {
                    let held = more.entry(key).or_default();
                    if held.last() != Some(&at) {
                        held.push(at);
                    }
                });
            }
        }
        self.index.settle();
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/api/remote_blast.cpp:1657-1706
    // NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:478-488
    /// Adds the last object's query Bioseqs once more as a data source of their own, as an Error
    /// object does: NCBI reads no queries of it, keeps those of the object before and adds their
    /// scope as for any object. The values are the ones kept. Nothing after object 1, whose data
    /// source answers first. Rows `wkfl3_e1_*` to `wkfl3_e6_*` (NCBI BLAST+ 2.17.0 rc 0, twice).
    fn readd(&mut self) {
        self.starts.extend(self.previous);
    }

    /// The data sources of the Bioseq at the position `at`: 0 for object 1's, `k` for the `k`th
    /// added after it; several where an Error object added it again.
    fn sources_of(&self, at: usize) -> std::ops::RangeInclusive<usize> {
        let last = self.starts.partition_point(|&start| start <= at);
        let first = match last.checked_sub(1) {
            Some(held) => {
                self.starts
                    .partition_point(|&start| start < self.starts[held])
                    + 1
            }
            None => 0,
        };
        first..=last
    }

    /// The Bioseqs of the store that the ids `ids` find (every Bioseq of a key that a lookup
    /// of the id reads: its own keys and its weak keys, `ScopeIndex::finds`), and those at the
    /// positions `held`, each once, in order, with the values of objects 2..N's expanded, and
    /// which of them can answer each handle ([`Holders::note`]). Each id comes once, with the
    /// number of its entry in the object's table `table`.
    fn found<'i>(
        &self,
        table: &Handles,
        ids: impl IntoIterator<Item = (u32, &'i ParsedSeqId)>,
        held: impl IntoIterator<Item = usize>,
    ) -> EarlierFound {
        let mut at: Vec<usize> = held.into_iter().collect();
        let mut keys = Vec::new();
        let mut holders = Holders::default();
        for (number, id) in ids {
            let entry = table.at(number);
            let start = at.len();
            keys.clear();
            keys.extend_from_slice(entry.own.keys());
            weak_keys(id, &mut keys);
            for &key in &keys {
                if let Some(first) = self.index.first_holder(key) {
                    at.push(first);
                    at.extend(self.more.get(&key).into_iter().flatten().copied());
                }
            }
            holders.note(entry.handle, &at[start..]);
        }
        at.sort_unstable();
        at.dedup();
        let obj1 = self.obj1.unwrap_or(0);
        let values = (at.iter())
            .filter_map(|&p| {
                let (ty, value) = self.values.get(p.checked_sub(obj1)?)?;
                Some((p, ty, value))
            })
            .collect();
        EarlierFound {
            at,
            values,
            holders,
        }
    }
}

// NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:2117-2157, 3280-3343
// NCBI reference (598d8ae6): c++/src/objmgr/scope_info.cpp:832-882, 974-985
/// Which query Bioseqs can answer the lookups of one handle in an XML2/JSON object 2..N
/// ([`Holders`]): those with a key, own or weak, of a Seq-id of it that the object asks
/// (`weak_keys`, whatever the handles block: a superset of what NCBI's lookup finds).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
enum Holder {
    /// The object noted no Seq-id of the handle: the data sources are asked.
    #[default]
    Undecided,
    /// None: no query data source finds it.
    None,
    /// The one at the position `at` of the [`EarlierStore`], of one data source of objects 2..N,
    /// which holds the handle itself: whatever the scope touched before, every lookup finds it,
    /// binds the handle to it and conflicts with none. The scope notes that lookup as one bit at
    /// `slot` ([`EarlierStore::slot`], [`TouchedBioseqs::asked`]).
    Sole { at: u32, slot: u32 },
    /// Several, or one whose answer other facts of the scope decide ([`Holders::decide`]).
    Several,
}

/// The verdict on each handle that an XML2/JSON object 2..N asks, made once of the
/// [`EarlierStore`]'s index before the object's lookups, so that only the lookups that several
/// Bioseqs may answer ask the data sources ([`ScopeSources`], which hold the Bioseqs of
/// `contested` alone).
#[derive(Default)]
struct Holders {
    /// By the number of the handle in the object's table ([`Handles`]).
    of: Vec<Holder>,
    /// The positions in the [`EarlierStore`] of the holders of each [`Holder::Several`] and of
    /// each asked id without a handle, whose every lookup asks the data sources; once
    /// [`Self::decide`] ended, sorted and each once.
    contested: Vec<usize>,
}

impl Holders {
    /// The verdict on the handle of the number `handle`.
    fn of_handle(&self, handle: u32) -> Holder {
        self.of.get(handle as usize).copied().unwrap_or_default()
    }

    /// Notes that the Bioseqs at the positions `held` have the keys of an id of the handle
    /// `handle`. The ids of one handle can have other weak keys (`gb|X.1|` and `emb|X.1|`), so
    /// the verdict is that of all of them. A sole one's slot is not known yet
    /// ([`Self::decide`]).
    fn note(&mut self, handle: Option<u32>, held: &[usize]) {
        let Some(handle) = handle else {
            self.contested.extend(held);
            return;
        };
        let found = match held {
            [] => Holder::None,
            [first, rest @ ..] if rest.iter().all(|at| at == first) => Holder::Sole {
                at: u32::try_from(*first).expect("a query Bioseq's position fits in u32"),
                slot: 0,
            },
            _ => Holder::Several,
        };
        let number = handle as usize;
        if number >= self.of.len() {
            self.of.resize(number + 1, Holder::Undecided);
        }
        let before = self.of[number];
        if before == Holder::Undecided {
            self.of[number] = found;
        } else if before != found {
            self.of[number] = Holder::Several;
        }
        if self.of[number] == Holder::Several {
            self.contested.extend(held);
            if let Holder::Sole { at, .. } = before {
                self.contested.push(at as usize);
            }
        }
    }

    // NCBI reference (598d8ae6): c++/src/objmgr/scope_info.cpp:832-939
    // NCBI reference (598d8ae6): c++/src/objmgr/data_source.cpp:1438-1470
    /// The verdicts of the object once its Bioseqs are read (`earlier`, `own`), of the ids `ids`
    /// that [`EarlierStore::found`] noted. A handle keeps its sole holder where that Bioseq is of
    /// one data source of objects 2..N (object 1's answers at a priority of its own, an Error
    /// object's re-add makes two), holds the handle itself (a weak match alone can be blocked),
    /// and nothing else in the scope answers first: no answer kept (`answers`), no query location
    /// of object 1 (`located`), no unpacked accession (`asks_name_blockers`).
    ///
    /// A lookup that several may answer prefers a Bioseq that the scope touched, so every handle
    /// of each of its holders is [`Holder::Several`] too: a lookup of one touches that holder.
    /// One pass is enough: a handle that turns so was held by that Bioseq alone.
    fn decide<'i>(
        mut self,
        store: &EarlierStore,
        table: &Handles,
        ids: impl IntoIterator<Item = (u32, &'i ParsedSeqId)>,
        (earlier, own): (&EarlierQueries<'_>, Option<&OwnQueries<'_>>),
        (answers, located): (&KeptAnswers, &ScopeIds),
    ) -> Self {
        let obj1 = store.obj1.unwrap_or(0);
        let bioseq_at = |at: usize| earlier.get(at).or_else(|| own?.get(at));
        for (number, id) in ids {
            let Some(handle) = table.at(number).handle else {
                continue;
            };
            let Holder::Sole { at: position, .. } = self.of_handle(handle) else {
                continue;
            };
            let at = position as usize;
            // The object's own Bioseqs, past the store's, are one data source.
            let one_source = || {
                at >= store.len() || {
                    let numbers = store.sources_of(at);
                    numbers.start() == numbers.end()
                }
            };
            let sole = at >= obj1
                && one_source()
                && !answers.contains(table.handle_key(handle))
                && !located.obj1_located.contains_key(table.handle_key(handle))
                && !asks_name_blockers(id);
            let nth = bioseq_at(at).filter(|_| sole).and_then(|bioseq| {
                (bioseq.ids().position(|held| held == id)).or_else(|| {
                    (bioseq.ids()).position(|held| table.read(held).handle == Some(handle))
                })
            });
            self.of[handle as usize] = match nth {
                Some(nth) => Holder::Sole {
                    at: position,
                    slot: store.slot(at, nth),
                },
                None => {
                    self.contested.push(at);
                    Holder::Several
                }
            };
        }
        self.contested.sort_unstable();
        self.contested.dedup();
        for &at in self.contested.iter().filter(|&&at| at >= obj1) {
            for held in bioseq_at(at).into_iter().flat_map(|bioseq| bioseq.ids()) {
                let Some(handle) = table.read(held).handle else {
                    continue;
                };
                if let Some(holder @ Holder::Sole { .. }) = self.of.get_mut(handle as usize) {
                    *holder = Holder::Several;
                }
            }
        }
        self
    }

    /// Whether the data sources hold the Bioseq at the position `at` of the [`EarlierStore`].
    fn contests(&self, at: usize) -> bool {
        self.contested.binary_search(&at).is_ok()
    }
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:481-488
// NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:2117-2157, 3279-3304
// NCBI reference (598d8ae6): c++/src/objmgr/scope_info.cpp:974-985
// NCBI reference (598d8ae6): c++/src/objmgr/data_source.cpp:1438-1470, 2063-2068
/// The query data sources of XML2/JSON's one scope as an object 2..N's lookups read them, the
/// one owner of their answers: object 1's (`AddBioseq`, priority -1) first, then each object
/// 2..N's (`AddScope` of its queries' scope, priority 9) in the order added, the object
/// formatted now last, each with the Bioseqs of the [`EarlierStore`] that the object's lookups
/// find ([`EarlierStore::found`]) by their positions. A data source finds what `x_GetSeqMatch`
/// finds (the id's own handle, else a handle it matches weakly), first among the Bioseqs that the
/// scope has touched there, then among all (`source_finds`).
/// A single lookup asks every data source of a priority, and two of priority 9 that find a
/// Bioseq conflict (`x_FindBioseqInfo`, [`SourceFinds::Conflict`]); the prefetch's bulk lookup
/// binds an id to the first whole data source's answer (`x_GetBioseqHandlesSorted`, later data
/// sources skip a matched id). Line RG-F3 item WKF-L3, review 8 M-1, cells `PB_15`, `PB_15p0`,
/// `PC_15` (NCBI BLAST+ 2.17.0 rc 0, twice).
///
/// A `pir` or `prf` accession alone finds a Bioseq of that name alone only where NCBI's handle
/// tree holds no unpacked accession of its packed prefix (`CSeq_id_Textseq_Tree::FindMatch`,
/// `NameBlockers`): the handles that the process holds at the object's prefetch (`handles`),
/// which its bulk lookup sees and which the object's other lookups hold too (row `wkf_mg0_15`,
/// NCBI BLAST+ 2.17.0 rc 0: the handle of object 1's load `gb|AB34|NAMEX` keeps object 2's
/// Seq-align id `pir|AB12|` from its query `gb||AB12`; the database's `pir|AB12|` answers).
// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:659-697, 763-772
// NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_tree.cpp:1438-1489
struct ScopeSources<'v> {
    sources: Vec<SourceBioseqs<'v>>,
    /// The Bioseqs of objects 2..N that the scope has taken from their data sources
    /// ([`TouchedBioseqs`]), of this object's lookups so far and of the earlier objects'
    /// (`ScopeBindings::touched`): read and written by the lookups of these sources alone.
    touched: std::cell::RefCell<TouchedBioseqs>,
    ranks: Arc<HandleRanks>,
    /// The handles' unpacked accessions of the trees where a data source holds a name alone
    /// (`ScopeIndex::only_name_trees`; `None` where none does, and no lookup asks them).
    handles: Option<UnpackedAccessions>,
    /// The verdicts of the object, whose contested Bioseqs alone the data sources of objects 2..N
    /// hold; `None`: they hold every Bioseq found, and answer every lookup.
    holders: Option<Holders>,
    /// The Seq-ids that a title may have bound, to which these data sources bind none.
    titles: Option<Rc<TitleBinds>>,
}

// NCBI reference (598d8ae6): c++/src/objmgr/scope_info.cpp:443-489, 832-853, 956-971
/// The query Bioseqs of objects 2..N that a lookup of XML2/JSON's one scope has returned from
/// their data source (`m_TSE_LockSet`, the history of a data source: a lookup that ends in a
/// conflict adds both Bioseqs too), each with whether the scope bound a handle to it. Object 1's
/// need none: `AddBioseq` touches and binds each.
#[derive(Debug, Default, PartialEq, Eq)]
struct TouchedBioseqs {
    /// By the data source ([`EarlierStore::sources_of`]) and the position in the
    /// [`EarlierStore`].
    known: FxHashMap<(usize, usize), bool>,
    /// The lookups whose Bioseq NCBI picked by memory addresses: the data source, the positions
    /// of which one is touched, and whether a handle was bound to it.
    one_of: Vec<(usize, Vec<usize>, bool)>,
    /// The indices in `one_of` of the lookups by each data source and position of theirs.
    one_of_at: FxHashMap<(usize, usize), Vec<usize>>,
    /// The Seq-ids (by [`EarlierStore::slot`]) whose handles a lookup bound to the Bioseq of
    /// theirs, their sole holder then ([`Holder::Sole`]): no lookup needs to know it until
    /// another can answer it too, when [`ScopeBindings::carry_over`] moves it to `known` and to
    /// the scope's answers.
    asked: Vec<bool>,
}

impl TouchedBioseqs {
    /// Notes that a lookup bound the handle of the Seq-id at `slot` to its sole holder.
    fn ask(&mut self, slot: u32) {
        let slot = slot as usize;
        if slot >= self.asked.len() {
            self.asked.resize(slot + 1, false);
        }
        self.asked[slot] = true;
    }

    /// Whether [`Self::ask`] noted `slot`, which it takes back.
    fn take_asked(&mut self, slot: u32) -> bool {
        (self.asked.get_mut(slot as usize)).is_some_and(std::mem::take)
    }

    /// Notes that a lookup returned `found` from the data source `number`, and bound a handle to
    /// it where `bound`.
    fn touch(&mut self, number: usize, found: &SourcePick, bound: bool) {
        match found {
            SourcePick::One(at) => *self.known.entry((number, *at)).or_insert(false) |= bound,
            SourcePick::ByAddress { of, .. } => {
                let one_of = (number, of.clone(), bound);
                let same = |n: &usize| self.one_of[*n] == one_of;
                if !self.one_of_at(number, &of[..1]).iter().any(same) {
                    for &at in of {
                        let lookups = self.one_of_at.entry((number, at)).or_default();
                        lookups.push(self.one_of.len());
                    }
                    self.one_of.push(one_of);
                }
            }
        }
    }

    /// The lookups of `one_of` (their indices, in order, once each) that may have touched one of
    /// the positions `held` of the data source `number`.
    fn one_of_at(&self, number: usize, held: &[usize]) -> Vec<usize> {
        let mut lookups: Vec<usize> = (held.iter())
            .filter_map(|&at| self.one_of_at.get(&(number, at)))
            .flatten()
            .copied()
            .collect();
        lookups.sort_unstable();
        lookups.dedup();
        lookups
    }
}

/// One query data source of [`ScopeSources`]: its Bioseqs that the object's lookups find, each
/// with its position in the [`EarlierStore`], in order, the index of their Seq-ids (by index
/// among them) and their handles, made by the first lookup whose keys find several.
#[derive(Default)]
struct SourceBioseqs<'v> {
    /// The data source's number ([`EarlierStore::sources_of`]).
    number: usize,
    bioseqs: Vec<(usize, Bioseq<'v>)>,
    index: ScopeIndex,
    handles: std::cell::OnceCell<AddedHandles>,
    /// Each key of these Bioseqs with each Bioseq (by index) that has it, sorted, made by the
    /// first lookup that several may answer ([`Self::holders`]).
    held_keys: std::cell::OnceCell<Vec<(u64, usize)>>,
}

/// The Bioseq that one query data source of an object 2..N finds for an id, by its position in the
/// [`EarlierStore`].
#[derive(Clone, Debug, PartialEq, Eq)]
enum SourcePick {
    /// The one that the archive decides (of several whose `Hit`s and reports show the same,
    /// [`same_hit`], the first added: the same bytes).
    One(usize),
    /// One of these, in the order added, by the addresses of NCBI's records; `lengths_differ`:
    /// whether not all have one length; `alike`: whether a query's report shows the same of
    /// each ([`same_report`]).
    ByAddress {
        of: Vec<usize>,
        lengths_differ: bool,
        alike: bool,
    },
}

/// What the priority-9 query data sources of [`ScopeSources`] find for an id: one Bioseq, or
/// a conflict, with the Bioseq that the whole first data source gives (its position; `by_address`:
/// NCBI picks it by memory addresses among several of differing lengths, the one thing that a
/// `catch` shows of it): [`ScopeSources::finds_of`].
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum SourceFinds {
    One(QueryPick),
    Conflict { first: usize, by_address: bool },
}

impl SourcePick {
    /// The pick as the scope binds it.
    fn pick(&self) -> QueryPick {
        match self {
            SourcePick::One(at) => QueryPick::One(*at),
            SourcePick::ByAddress { of, alike, .. } => QueryPick::ByAddress {
                alike: alike.then_some(of[0]),
            },
        }
    }
}

impl<'v> ScopeSources<'v> {
    /// The data sources of the found Bioseqs `earlier` (object 1's below `store.obj1`) and of the
    /// object's own query Bioseqs `own` (from the position `base` on), with the handle ranks of
    /// the run's first object and the handles that the process holds (`start_handles_of`: the
    /// loaders' of the earlier objects, the data sources' Bioseqs' and `made`, the other handles
    /// made before the object's lookups: of the `-subject` Bioseqs, the query locations and the
    /// prefetch's Seq-ids) of `loaders`; `touched`: the Bioseqs that the earlier objects' lookups
    /// touched; `holders`: the object's verdicts ([`Holders::decide`]), where they are made.
    fn new<'i>(
        store: &EarlierStore,
        earlier: &EarlierQueries<'v>,
        (own, base): (&[Bioseq<'v>], usize),
        loaders: &LoaderRun,
        made: impl IntoIterator<Item = &'i ParsedSeqId>,
        touched: TouchedBioseqs,
        holders: Option<Holders>,
    ) -> Self
    where
        'v: 'i,
    {
        let wanted = |at: usize| (holders.as_ref()).is_none_or(|holders| holders.contests(at));
        let mut sources: Vec<SourceBioseqs<'v>> = vec![SourceBioseqs::default()];
        // Each found Bioseq in each of its data sources, in the order that these were added.
        let mut held: Vec<(usize, usize, Bioseq<'v>)> = (earlier.found.iter())
            .filter(|&&(at, _)| at < earlier.obj1 || wanted(at))
            .flat_map(|&(at, bioseq)| {
                let numbers = if at < earlier.obj1 {
                    0..=0
                } else {
                    store.sources_of(at)
                };
                numbers.map(move |number| (number, at, bioseq))
            })
            .collect();
        held.sort_by_key(|&(number, at, _)| (number, at));
        for (number, at, bioseq) in held {
            if sources.last().is_some_and(|source| source.number != number) {
                sources.push(SourceBioseqs::numbered(number));
            }
            sources.last_mut().expect("a data source").add(at, bioseq);
        }
        sources.push(SourceBioseqs::numbered(store.starts.len() + 1));
        for (at, &bioseq) in (base..).zip(own).filter(|&(at, _)| wanted(at)) {
            sources.last_mut().expect("a data source").add(at, bioseq);
        }
        let mut trees = 0;
        for source in &mut sources {
            source.index.settle();
            trees |= source.index.only_name_trees();
        }
        let handles = (trees != 0).then(|| {
            // Those that the data sources need not hold too: their handles block the same.
            let held = (earlier.found.iter().map(|&(_, bioseq)| bioseq))
                .chain(own.iter().copied())
                .flat_map(|bioseq| bioseq.ids());
            start_handles_of(held.chain(made), loaders, trees)
        });
        let ranks = loaders.object_ranks().unwrap_or_default();
        ScopeSources {
            sources,
            touched: std::cell::RefCell::new(touched),
            ranks,
            handles,
            holders,
            titles: None,
        }
    }

    /// What the data sources' lookups know of the handles' unpacked accessions (`handles`).
    fn name_blockers(&self) -> NameBlockers<'_> {
        match &self.handles {
            Some(held) => NameBlockers::Known(held, held.now()),
            None => NameBlockers::Unknown,
        }
    }

    /// What the Bioseqs `source` find for `id`, whose own keys are `own` (`BestResolve`; the
    /// position of the one): the first added that holds its own handle, else the one its handles
    /// tell (`ScopeIndex::finds_added`).
    fn finds_in(
        &self,
        source: &SourceBioseqs<'v>,
        own: &OwnKeys,
        id: &ParsedSeqId,
    ) -> Option<Finds> {
        let found = (source.index).finds_added(
            (own, id),
            self.name_blockers(),
            &source.handles,
            || &*self.ranks,
            || source.added(),
            |item| source.bioseqs[item].1.ids(),
        )?;
        Some(match found {
            Finds::One(at) => Finds::One(source.bioseqs[at].0),
            Finds::Several => Finds::Several,
        })
    }

    // NCBI reference (598d8ae6): c++/src/objmgr/scope_info.cpp:832-939
    // NCBI reference (598d8ae6): c++/src/objmgr/data_source.cpp:1495-1519
    /// The Bioseq that a single lookup of `id`, whose own keys are `own`, finds in the data source
    /// `source` of an object 2..N: of the Bioseqs that the scope has touched there (`touched`: the
    /// one that holds the id itself, else the one that it matches weakly; of several alike, one
    /// that the scope bound a handle to, `x_IsBetter`), and only where none of those has the id,
    /// of the whole data source (`whole_finds`). Where an earlier lookup touched one of several by
    /// address (`TouchedBioseqs::one_of`), the answer is decided only if each of them gives the
    /// same. Line RG-F3 item WKF-L3, WKFL3-17k5 and 17k6, rows `wkfl3_L2Esgp_*`, `wkfl3_p*` and
    /// `wkfl3_q*` (NCBI BLAST+ 2.17.0 rc 0, twice): object 3 = \[`gb|AB000021.1|`\],
    /// \[`lcl|"5"`, `gb|AB000021.1|`\] shows its second query for `gb|AB000021.1|` once a lookup
    /// of `lcl|"5"` touched it.
    fn source_finds(
        &self,
        source: &SourceBioseqs<'v>,
        own: &OwnKeys,
        id: &ParsedSeqId,
    ) -> Option<SourcePick> {
        let touched = self.touched.borrow();
        // One Bioseq alone with a key of the id is the answer, touched or not.
        if (touched.known.is_empty() && touched.one_of.is_empty())
            || !self.several_hold(source, own, id)
        {
            return self.whole_finds(source, own, id);
        }
        // A Bioseq without a key of the id is never found, touched or not.
        let holders: Vec<usize> = (source.holders(own, id).into_iter())
            .map(|item| source.bioseqs[item].0)
            .collect();
        let known: Vec<(usize, bool)> = (holders.iter())
            .filter_map(|&at| Some((at, *touched.known.get(&(source.number, at))?)))
            .collect();
        let mut maybe: Vec<(usize, bool)> = Vec::new();
        for lookup in touched.one_of_at(source.number, &holders) {
            let (_, of, bound) = &touched.one_of[lookup];
            if of.iter().any(|&at| self.holds(source, at, own, id)) {
                maybe.extend(of.iter().map(|&at| (at, *bound)));
            }
        }
        if maybe.is_empty() {
            return self.touched_finds(source, known, own, id);
        }
        let mut of = Vec::new();
        for (at, bound) in maybe {
            let mut with = known.clone();
            match with.iter_mut().find(|(known, _)| *known == at) {
                Some((_, known)) => *known |= bound,
                None => with.push((at, bound)),
            }
            match self.touched_finds(source, with, own, id) {
                Some(SourcePick::One(at)) => of.push(at),
                Some(SourcePick::ByAddress { of: alike, .. }) => of.extend(alike),
                None => {}
            }
        }
        source.pick_of(of)
    }

    /// [`Self::source_finds`] once the scope touched `touched` of the data source `source`, each
    /// with whether it bound a handle to it.
    fn touched_finds(
        &self,
        source: &SourceBioseqs<'v>,
        mut touched: Vec<(usize, bool)>,
        own: &OwnKeys,
        id: &ParsedSeqId,
    ) -> Option<SourcePick> {
        touched.sort_by_key(|&(at, bound)| (!bound, at));
        let mut among = SourceBioseqs::default();
        let mut bound_to = 0;
        for (at, bound) in touched {
            if let Some(bioseq) = source.get(at) {
                among.add(at, bioseq);
                bound_to += usize::from(bound);
            }
        }
        let found = self.alike(&among, bound_to, own, id);
        if found.is_empty() {
            return self.whole_finds(source, own, id);
        }
        source.pick_of(found.iter().map(|&item| among.bioseqs[item].0).collect())
    }

    // NCBI reference (598d8ae6): c++/src/objmgr/priority.cpp:155-168
    // NCBI reference (598d8ae6): c++/include/objmgr/impl/tse_lock.hpp:162
    /// The Bioseq that the whole data source `source` of an object 2..N finds for `id`, whose own
    /// keys are `own`, whatever was touched: of several untouched ones that hold it alike, one by
    /// address (D108-2). NCBI copies the object's Bioseqs into the data source in the order of a
    /// map keyed by their records' addresses, so its choice, of two too, changes with `-outfmt`
    /// and the heap's settings; a weak match of several handles follows their records' addresses.
    fn whole_finds(
        &self,
        source: &SourceBioseqs<'v>,
        own: &OwnKeys,
        id: &ParsedSeqId,
    ) -> Option<SourcePick> {
        let found = self.alike(source, 0, own, id);
        source.pick_of(found.iter().map(|&item| source.bioseqs[item].0).collect())
    }

    /// The Bioseq of `source` that alone has a key, own (`own`) or weak, of `id`, or several.
    fn held_in(
        &self,
        source: &SourceBioseqs<'v>,
        own: &OwnKeys,
        id: &ParsedSeqId,
    ) -> Option<Finds> {
        (source.index).held_by_any_key(own, id, self.name_blockers())
    }

    /// Whether several Bioseqs of `source` have a key, own (`own`) or weak, of `id`.
    fn several_hold(&self, source: &SourceBioseqs<'v>, own: &OwnKeys, id: &ParsedSeqId) -> bool {
        self.held_in(source, own, id) == Some(Finds::Several)
    }

    /// Whether the Bioseq at the position `at` of the store is one of `source` that `id` finds
    /// where the source holds no other.
    fn holds(
        &self,
        source: &SourceBioseqs<'v>,
        at: usize,
        own: &OwnKeys,
        id: &ParsedSeqId,
    ) -> bool {
        source.get(at).is_some_and(|bioseq| {
            let mut alone = SourceBioseqs::default();
            alone.add(at, bioseq);
            self.finds_in(&alone, own, id).is_some()
        })
    }

    // NCBI reference (598d8ae6): c++/src/objmgr/data_source.cpp:1437-1468
    // NCBI reference (598d8ae6): c++/src/objmgr/scope_info.cpp:865-939
    /// The Bioseqs of `source` (by index) among which NCBI's lookup of `id` takes one by address,
    /// or the one it finds; none where it finds none. NCBI's walk of the handles that `id` finds
    /// ends at one of them (`AddedHandles::walk_ends`), and the lookup takes a Bioseq that holds
    /// that handle: of several, one that the scope bound a handle to (the first `bound` of
    /// `source`), else any.
    fn alike(
        &self,
        source: &SourceBioseqs<'v>,
        bound: usize,
        own: &OwnKeys,
        id: &ParsedSeqId,
    ) -> Vec<usize> {
        match self.finds_in(source, own, id) {
            None => return Vec::new(),
            Some(Finds::One(at)) if !self.several_hold(source, own, id) => {
                return vec![source.item(at).expect("a Bioseq of the data source")];
            }
            Some(_) => {}
        }
        let ends = AddedHandles::walk_ends(
            &source.handles,
            id,
            self.name_blockers(),
            &self.ranks,
            || source.added(),
            |item| source.bioseqs[item].1.ids(),
        );
        // A Bioseq that holds a handle that `id` finds has a key of `id`.
        let holders = source.holders(own, id);
        let mut alike = Vec::new();
        for end in ends {
            with_handle_key(end, |handle| {
                let holds = |&item: &usize| {
                    let mut ids = source.bioseqs[item].1.ids();
                    ids.any(|held| has_handle(held, handle))
                };
                let mut holding: Vec<usize> = holders.iter().copied().filter(holds).collect();
                if holding.iter().any(|&item| item < bound) {
                    holding.retain(|&item| item < bound);
                }
                alike.extend(holding);
            });
        }
        alike.sort_unstable();
        alike.dedup();
        alike
    }

    /// The position of object 1's query Bioseq that its data source finds for `id`: of several
    /// that hold it the first added (`AddBioseq` in the archive's order, no copy).
    fn obj1_finds(&self, own: &OwnKeys, id: &ParsedSeqId) -> Option<usize> {
        match self.finds_in(&self.sources[0], own, id)? {
            Finds::One(at) => Some(at),
            Finds::Several => None,
        }
    }

    /// The finds of a single lookup of `id`, whose own keys are `own`, in the query data sources
    /// of objects 2..N: the first data source's and the second's, where the lookup conflicts and
    /// asks no other. Each with its data source's number.
    fn single_finds(&self, own: &OwnKeys, id: &ParsedSeqId) -> [Option<(usize, SourcePick)>; 2] {
        let mut finds = (self.sources[1..].iter())
            .filter_map(|source| Some((source.number, self.source_finds(source, own, id)?)));
        [finds.next(), finds.next()]
    }

    // NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:2935-2969
    // NCBI reference (598d8ae6): c++/src/objmgr/data_source.cpp:1473-1486, 1629-1635
    /// What the finds `finds` ([`Self::single_finds`]) of a single lookup of `id`, whose own keys
    /// are `own`, give the scope: the one Bioseq, or a conflict. A conflict binds nothing, so the
    /// length that the `catch` shows is asked of each data source as a whole, whatever the scope
    /// touched there: the first one's answer ([`Self::whole_finds`]). Line RG-F3 item WKF-L3,
    /// review 9 M-1, cells `c4a`, `c4c` and `c1a` (NCBI BLAST+ 2.17.0 rc 0): object 2 =
    /// \[W, X\] of 100 letters and \[V, X\] of 200, the second touched; of X, in conflict with
    /// object 3's, the length is that of either, by the heap's settings.
    fn finds_of(
        &self,
        finds: &[Option<(usize, SourcePick)>; 2],
        own: &OwnKeys,
        id: &ParsedSeqId,
    ) -> Option<SourceFinds> {
        let (number, found) = finds[0].as_ref()?;
        if finds[1].is_none() {
            return Some(SourceFinds::One(found.pick()));
        }
        let source = (self.sources.iter()).find(|source| source.number == *number)?;
        Some(match self.whole_finds(source, own, id)? {
            SourcePick::One(first) => SourceFinds::Conflict {
                first,
                by_address: false,
            },
            SourcePick::ByAddress {
                of, lengths_differ, ..
            } => SourceFinds::Conflict {
                first: of[0],
                by_address: lengths_differ,
            },
        })
    }

    /// What a single lookup of `id`, whose own keys are `own`, would find now in the query data
    /// sources of objects 2..N. A question of LOSAT's own, which touches nothing: NCBI's lookups
    /// are [`Self::look_up`] and [`Self::prefetch_finds`].
    fn later_finds(&self, own: &OwnKeys, id: &ParsedSeqId) -> Option<SourceFinds> {
        self.finds_of(&self.single_finds(own, id), own, id)
    }

    // NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:2117-2157, 2195-2230
    /// NCBI's single lookup of `id` ([`Self::later_finds`]): touches the Bioseq that it finds and
    /// binds, or both of a conflict, which binds none.
    fn look_up(&self, own: &OwnKeys, id: &ParsedSeqId) -> Option<SourceFinds> {
        let finds = self.single_finds(own, id);
        let bound = finds[1].is_none();
        for (number, found) in finds.iter().flatten() {
            self.touched.borrow_mut().touch(*number, found, bound);
        }
        self.finds_of(&finds, own, id)
    }

    // NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:3280-3343
    // NCBI reference (598d8ae6): c++/src/objmgr/scope_info.cpp:974-1000
    /// The prefetch's bulk lookup of `id`, whose own keys are `own`: the Bioseq of the first of
    /// the query data sources of objects 2..N that holds it, chosen from the whole data source
    /// whatever was touched, which it touches and binds; the later data sources are not asked.
    fn prefetch_finds(&self, own: &OwnKeys, id: &ParsedSeqId) -> Option<QueryPick> {
        let (number, found) = (self.sources[1..].iter())
            .find_map(|source| Some((source.number, self.whole_finds(source, own, id)?)))?;
        self.touched.borrow_mut().touch(number, &found, true);
        Some(found.pick())
    }
}

impl<'v> SourceBioseqs<'v> {
    /// The data source `number` without a Bioseq yet.
    fn numbered(number: usize) -> Self {
        SourceBioseqs {
            number,
            ..SourceBioseqs::default()
        }
    }

    /// Adds the Bioseq at the position `at`.
    fn add(&mut self, at: usize, bioseq: Bioseq<'v>) {
        let item = self.bioseqs.len();
        for id in bioseq.ids() {
            self.index.add(item, id);
        }
        self.bioseqs.push((at, bioseq));
    }

    /// The Seq-ids of these Bioseqs, each with its Bioseq's index, in the order added.
    fn added(&self) -> impl Iterator<Item = (usize, &'v ParsedSeqId)> + '_ {
        (self.bioseqs.iter().enumerate())
            .flat_map(|(item, (_, bioseq))| bioseq.ids().map(move |id| (item, id)))
    }

    /// The Bioseqs of these (by index, in order, once each) that have a key, own (`own`) or weak,
    /// of `id`: every one that a lookup of `id` can find, whatever the handles block
    /// (`weak_keys`: a superset).
    fn holders(&self, own: &OwnKeys, id: &ParsedSeqId) -> Vec<usize> {
        let held_keys = self.held_keys.get_or_init(|| {
            let mut held_keys: Vec<(u64, usize)> = Vec::new();
            for (item, held) in self.added() {
                index_keys(held, |key| held_keys.push((key, item)));
            }
            held_keys.sort_unstable();
            held_keys
        });
        let mut keys = own.keys().to_vec();
        weak_keys(id, &mut keys);
        let mut holders: Vec<usize> = Vec::new();
        for key in keys {
            let first = held_keys.partition_point(|&(held, _)| held < key);
            let of_key = held_keys[first..]
                .iter()
                .take_while(|(held, _)| *held == key);
            holders.extend(of_key.map(|&(_, item)| item));
        }
        holders.sort_unstable();
        holders.dedup();
        holders
    }

    /// The index of the Bioseq at the position `at` of the store, if one of these.
    fn item(&self, at: usize) -> Option<usize> {
        // In the order of their positions but for those of `touched_finds`.
        (self
            .bioseqs
            .binary_search_by_key(&at, |&(held, _)| held)
            .ok())
        .or_else(|| self.bioseqs.iter().position(|&(held, _)| held == at))
    }

    /// The Bioseq at the position `at` of the store, if one of these.
    fn get(&self, at: usize) -> Option<Bioseq<'v>> {
        Some(self.bioseqs[self.item(at)?].1)
    }

    /// The pick among the Bioseqs at the positions `of`, of which NCBI takes one by address: the
    /// first added where every reader shows the same of them, whose bytes are the same whichever
    /// it takes. Those with other Seq-ids stay a tie though a report shows the same of them: the
    /// one that NCBI takes decides later lookups of those Seq-ids ([`TouchedBioseqs::one_of`]).
    fn pick_of(&self, mut of: Vec<usize>) -> Option<SourcePick> {
        of.sort_unstable();
        of.dedup();
        let first = *of.first()?;
        if of.len() == 1 {
            return Some(SourcePick::One(first));
        }
        let held: Vec<Bioseq<'v>> = of.iter().filter_map(|&at| self.get(at)).collect();
        let all = |same: fn(Bioseq<'v>, Bioseq<'v>) -> bool| {
            held[1..].iter().all(|&bioseq| same(held[0], bioseq))
        };
        if all(same_hit) {
            return Some(SourcePick::One(first));
        }
        let lengths_differ = held
            .iter()
            .any(|bioseq| bioseq.length() != held[0].length());
        Some(SourcePick::ByAddress {
            of,
            lengths_differ,
            alike: all(same_report),
        })
    }
}

/// Whether the XML2 and JSON reports of a query show the same whichever of two query Bioseqs
/// NCBI's scope gives for it (of two `-subject` Bioseqs, a part of `tabular::same_shown`): its id and title ([`xml_query_identity`]; of two that LOSAT does
/// not title, the report refuses either), its length and its letters (`inst`).
pub(super) fn same_report(one: Bioseq<'_>, other: Bioseq<'_>) -> bool {
    let [one_inst, other_inst] =
        [one, other].map(|bioseq| bioseq.value().field(member::bioseq::INST).value);
    one_inst == other_inst
        && match [one, other].map(|bioseq| xml_query_identity(bioseq, None)) {
            [Ok(one), Ok(other)] => one == other,
            [one, other] => one.is_err() && other.is_err(),
        }
}

/// Whether also the `Hit` of a subject shows the same of both (`bioseq_subject_names`: all the
/// Seq-ids, in order, and the title).
fn same_hit(one: Bioseq<'_>, other: Bioseq<'_>) -> bool {
    one.ids().eq(other.ids()) && one.title() == other.title() && same_report(one, other)
}

/// The Bioseqs of the [`EarlierStore`] that one object's lookups find (`EarlierStore::found`):
/// their positions (`at`, with those of the object's own that [`EarlierStore::index_own`]
/// indexed, which have no value here) and the expanded values of those of objects 2..N, with
/// their positions (`values`).
#[derive(Default)]
struct EarlierFound {
    at: Vec<usize>,
    values: Vec<(usize, u16, Value)>,
    /// Which of them can answer each handle, until [`Holders::decide`] takes it.
    holders: Holders,
}

impl EarlierFound {
    /// Their Bioseqs with their positions, in order: object 1's of `obj1` (its query Bioseqs),
    /// the others' of `values`.
    fn queries<'v>(&'v self, obj1: &[Bioseq<'v>]) -> EarlierQueries<'v> {
        let mut values = self.values.iter().peekable();
        let found = (self.at.iter()).filter_map(|&p| match values.peek() {
            Some(&&(at, ty, ref value)) if at == p => {
                values.next();
                Some((p, Bioseq::of(V::new(ty, value))))
            }
            _ => Some((p, *obj1.get(p)?)),
        });
        EarlierQueries {
            found: found.collect(),
            obj1: obj1.len(),
            places: PlaceIndex::default(),
        }
    }
}

/// The query Bioseqs of the objects before an XML2/JSON object 2..N (or an Error object's
/// re-add) that NCBI's one scope keeps and its lookups find ([`EarlierFound::queries`]), each
/// with its position in the [`EarlierStore`], in order (`found`); none elsewhere. The positions
/// below `obj1` are object 1's query Bioseqs, whose queries answer first
/// (`QueryEntry::in_obj1_source`).
#[derive(Default)]
struct EarlierQueries<'v> {
    found: Vec<(usize, Bioseq<'v>)>,
    obj1: usize,
    places: PlaceIndex,
}

impl<'v> EarlierQueries<'v> {
    /// The Bioseq at the position `at` of the store, if found.
    fn get(&self, at: usize) -> Option<Bioseq<'v>> {
        let found = self.found.binary_search_by_key(&at, |&(p, _)| p).ok()?;
        Some(self.found[found].1)
    }

    /// The query of the Bioseq at the position `at` of the store, if found: of object 1's query
    /// data source where `at` is object 1's (`QueryEntry::in_obj1_source`).
    fn entry(&self, at: usize, believe: bool) -> Option<QueryEntry<'v>> {
        let entry = QueryEntry::new(self.get(at)?, believe);
        Some(if at < self.obj1 {
            entry.in_obj1_source(at)
        } else {
            entry
        })
    }

    /// The position in the store of the found Bioseq `bioseq` (by its place), if any.
    fn at(&self, bioseq: Bioseq<'_>) -> Option<usize> {
        self.places.at(bioseq, self.found.iter().copied())
    }

    /// The queries of the scope after the object's own (`own`) and the held reports' (`held`):
    /// each earlier query Bioseq that none of them is, as a query without a result set
    /// (`QueryEntry::new`), object 1's first. NCBI's query data source holds them all, so a
    /// Seq-align id of the object that only one of them holds finds it (cells `H1` to `H8` of
    /// WKFL3-17c10 to 17c13 of line RG-F3 item WKF-L3, NCBI BLAST+ 2.17.0 rc 0, each twice; of
    /// two that hold it, the first added: `H8`).
    fn entries(
        &self,
        own: &[QueryEntry<'v>],
        held: &[QueryEntry<'v>],
        believe: bool,
    ) -> Vec<QueryEntry<'v>> {
        let taken: FxHashSet<usize> = (own.iter().chain(held))
            .filter_map(|entry| Some(entry.bioseq()?.place()))
            .collect();
        (self.found.iter())
            .filter(|(_, bioseq)| !taken.contains(&bioseq.place()))
            .filter_map(|&(at, _)| self.entry(at, believe))
            .collect()
    }
}

/// The places where a held report's query Bioseq is kept past its object (`kept_set`,
/// [`HeldQuery`]): object 1's query Bioseqs (`obj1`, at their positions of the
/// [`EarlierStore`]), the earlier objects' query Bioseqs that the object found (`earlier`), the
/// `-subject` Bioseqs (`subjects`), and the object's own query Bioseqs (`own`), which know their
/// positions in the store; `obj1` and `subjects` with the index of their places.
struct KeptPlaces<'k, 'v> {
    obj1: &'k [Bioseq<'v>],
    obj1_places: PlaceIndex,
    earlier: &'k EarlierQueries<'v>,
    subjects: &'k [Bioseq<'v>],
    subject_places: PlaceIndex,
    own: &'k OwnQueries<'v>,
}

/// The result set `set` of a held report as it is kept past its object ([`HeldSet::Kept`]): a
/// compact copy of each Seq-align up to the last one that the pruning to `hitlist` subjects
/// keeps (`prune_seqalign_len`; the grouping reads no other), their Seq-ids as the formatter
/// reads them (`ungapped`, [`align_ids`]), and the query `query` whose sequence its rows read,
/// by its place among `places` ([`HeldQuery`]), of its object's scope `scope`.
fn kept_set(
    set: &[V<'_>],
    hitlist: u32,
    ungapped: bool,
    query: &QueryEntry<'_>,
    (scope, places): (&ScopeBioseqs<'_, '_>, &KeptPlaces<'_, '_>),
) -> HeldSet {
    let kept = prune_seqalign_len(set, hitlist, |_, _| {}).unwrap_or(set.len());
    let aligns = CompactValues::of(set[..kept].iter().map(|align| (align.ty, align.value)));
    let mut ids = Vec::new();
    align_ids(&set[..kept], ungapped, &mut ids);
    let ids = ids.into_iter().cloned().collect();
    let query = match query.bioseq() {
        None => HeldQuery::None,
        Some(bioseq) => {
            // The queries' and the `-subject` Bioseqs have no place in common, so the order
            // decides nothing: first the indices that the object's binds made.
            let obj1 = || {
                let bioseqs = places.obj1.iter().copied().enumerate();
                places.obj1_places.at(bioseq, bioseqs)
            };
            let of_queries = (places.earlier.at(bioseq))
                .or_else(|| places.own.at(bioseq))
                .or_else(obj1);
            let subjects = places.subjects.iter().copied().enumerate();
            match of_queries {
                Some(at) => HeldQuery::Earlier(at),
                None => match places.subject_places.at(bioseq, subjects) {
                    Some(taken) => HeldQuery::Subject {
                        taken,
                        holders: (query.location())
                            .map_or_else(Vec::new, |id| scope.subject_holders(id)),
                    },
                    None => HeldQuery::None,
                },
            }
        }
    };
    HeldSet::Kept { aligns, query, ids }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:131-150
/// Pushes the Seq-ids of the Seq-aligns `set`, read as the formatter reads them (`ungapped`,
/// `iter_set`), to `out`, in the order that the XML2/JSON report looks them up: of each
/// Seq-align the subject's (the `Hit`'s), then the query's (its HSP's rows), each row's run of
/// equal ones once; a row whose id does not read adds none.
fn align_ids<'a>(set: &[V<'a>], ungapped: bool, out: &mut Vec<&'a ParsedSeqId>) {
    let mut last: [Option<&ParsedSeqId>; 2] = [None; 2];
    for align in iter_set(set, ungapped) {
        for row in [1, 0] {
            if let Ok(id) = align.seq_id(row) {
                if last[row] != Some(id) {
                    out.push(id);
                    last[row] = Some(id);
                }
            }
        }
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2366-2403
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:582-596
/// The Seq-ids of the lookups that the flush of the held report `held` makes, in order: its one
/// query's, of its first result (its location's where a `-subject` Bioseq gave it, which the
/// query data sources are asked for first), then those of each kept result set's Seq-aligns
/// ([`align_ids`]).
fn flush_lookups<'h>(held: &'h [HeldReport<'_>]) -> Vec<Asked<'h>> {
    let query = held.first().and_then(|report| report.query.lookup_id());
    let rows = held.iter().filter_map(|report| match &report.set {
        HeldSet::Kept { ids, .. } => Some(ids),
        _ => None,
    });
    (query.into_iter().chain(rows.flatten()))
        .map(|id| (None, id))
        .collect()
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2358-2403
/// The Seq-ids of the single lookups that the reports written in an XML2/JSON object make, in
/// NCBI's order (`made`): report after report, each at its writing; those of the report held now
/// wait (`held`) until a result ends it or the archive ends.
struct ObjectLookups<'i> {
    made: Vec<Asked<'i>>,
    held: Vec<Asked<'i>>,
    /// The first result's query id of the report held now, if one is held.
    first: Option<Option<&'i ParsedSeqId>>,
    /// Whether the writer holds reports back (`DocWriter::holds_back`).
    holds: bool,
}

impl<'i> ObjectLookups<'i> {
    /// Before the object's results: the report `held` past the earlier objects.
    fn new(held: &'i [HeldReport<'_>], holds: bool) -> Self {
        ObjectLookups {
            made: Vec::new(),
            held: flush_lookups(held),
            first: held.first().map(|first| first.query.result_id()),
            holds,
        }
    }

    /// The next result, of the query id `result_id`, whose report would look up the query
    /// `query` and the rows of the result set `set` of `rows` ([`AlignRows::push_lookups`]): it
    /// joins the held report ([`joins_held`]), which looks its own query up, or ends it.
    fn result(
        &mut self,
        result_id: Option<&'i ParsedSeqId>,
        query: Option<&'i ParsedSeqId>,
        (rows, set): (&AlignRows<'i>, usize),
    ) {
        let joins = self.holds && (self.first).is_some_and(|first| joins_held(first, result_id));
        if !joins {
            self.made.append(&mut self.held);
            self.first = Some(result_id);
            self.held.extend(query.map(|id| (None, id)));
        }
        rows.push_lookups(set, &mut self.held);
    }

    /// The lookups made by the end of the object, with the held report's where nothing holds it
    /// past the object: the archive's last (`last`), or a writer that holds none back.
    fn end(mut self, last: bool) -> Vec<Asked<'i>> {
        if last || !self.holds {
            self.made.append(&mut self.held);
        }
        self.made
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2358-2403
/// Binds the query data sources of the flushing XML2/JSON scope `scope` as the document's one
/// scope does ([`QueryScope::binds`] of `ids`, the Seq-ids of the lookups of the object and of
/// the held reports that it flushes: each query of `queries` at its place in the
/// [`EarlierStore`], of the found Bioseqs or of the object's own, `places`; `asked`, the two
/// Seq-ids of each of the object's own queries, `OwnQueries::seq_ids`), where the scope
/// has the query data sources of an object 2..N (`QueryScope::sources`), then replays the
/// rows' lookups of the `-subject` Bioseqs (`aligns` after the prefetch's `read`, from the answers
/// `kept`). The one builder of the flushing scope of a search object (`Document::object`) and of an
/// Error object (`made_at_error`): line RG-F3 item WKF-L3, review 8 M-2, cell `H8e_15p0` (NCBI
/// BLAST+ 2.17.0 rc 0, twice: object 4's held report flushed at the Error object writes the
/// `catch`'s `Hit`, `lcl|Query_3`).
fn bind_and_replay<'i, 'b, 'r>(
    scope: &mut ScopeBioseqs<'b, 'r>,
    query_scope: &QueryScope<'_, '_>,
    (queries, asked): (&[QueryEntry<'_>], &[QueryIds<'_>]),
    (earlier, own): (&EarlierQueries<'_>, Option<&OwnQueries<'_>>),
    ids: impl IntoIterator<Item = Asked<'i>>,
    (aligns, read): (&PrefetchAligns<'b, 'r>, Option<&PrefetchRead<'_>>),
    kept: Option<&KeptAnswers>,
) -> Result<()> {
    if query_scope.sources.is_some() {
        let positions: Vec<Option<usize>> = (queries.iter())
            .map(|entry| {
                let bioseq = entry.bioseq().filter(|_| entry.location().is_none())?;
                earlier.at(bioseq).or_else(|| own?.at(bioseq))
            })
            .collect();
        let binds = query_scope.binds(scope.table(), &positions, ids);
        scope.bind_queries(binds, asked);
    }
    scope.replay_subjects(aligns, read, kept, STRUCTURED_FORMATS)
}

/// The plan of an object's lookups in a structured format ([`PrefetchAligns`]): of its result
/// sets `sets` of `alignments`, the held report's `held` that it flushes and the pruning to `cut`
/// subjects. Its rows are read of the Seq-aligns until the caller numbers them
/// (`PrefetchAligns::numbered`).
fn object_aligns<'p, 'a>(
    (sets, alignments): (&'p [Range<usize>], &'p [V<'a>]),
    held: &'p [Vec<V<'a>>],
    cut: u32,
) -> PrefetchAligns<'p, 'a> {
    PrefetchAligns {
        sets,
        alignments,
        held,
        locations: true,
        rows: RowIds::QuerySubject,
        cut,
        headers: None,
        kept: None,
        query_bioseqs: None,
        table: None,
        numbered: None,
    }
}

/// The rows of the held reports' result sets `sets` ([`HeldValues::sets`]) that an object
/// flushes, pruned and read as `read` says ([`AlignRows::add_sets`]), numbered in the object's
/// table `table`.
fn held_rows_of<'v>(sets: &[Vec<V<'v>>], read: (u32, bool), table: &mut Handles) -> AlignRows<'v> {
    AlignRows::of(sets.iter().map(Vec::as_slice), read, table)
}

/// The subject ids and the query ids of the Seq-aligns of the result sets `sets` of `alignments`:
/// of all, which a prefetch reads, or of those that the hit limit `cut` keeps, read as the
/// formatter reads them (`ungapped`, `iter_set`).
fn row_ids_of<'a>(
    (sets, alignments): (&[Range<usize>], &[V<'a>]),
    (cut, ungapped): (Option<u32>, bool),
) -> (Vec<&'a ParsedSeqId>, Vec<&'a ParsedSeqId>) {
    let (mut subject_ids, mut query_ids) = (Vec::new(), Vec::new());
    for set in sets {
        let set = &alignments[set.clone()];
        let kept = cut.and_then(|cut| prune_seqalign_len(set, cut, |_, _| {}).ok());
        for align in iter_set(&set[..kept.unwrap_or(set.len())], ungapped) {
            query_ids.extend(align.seq_id(0));
            subject_ids.extend(align.seq_id(1));
        }
    }
    (subject_ids, query_ids)
}

/// What the flushing object's scope asks the [`EarlierStore`] for the held reports `held`: the
/// Seq-ids of their queries ([`StaleQuery::lookup_id`]), which their reports' lookups ask
/// ([`QueryScope::query_lookup`]), and of the kept ones ([`HeldSet::Kept`]) their Seq-aligns'
/// Seq-ids and the positions of their queries kept there ([`HeldQuery::Earlier`]).
fn held_lookups<'h>(held: &'h [HeldReport<'_>]) -> (Vec<&'h ParsedSeqId>, Vec<usize>) {
    let (mut ids, mut at) = (Vec::new(), Vec::new());
    for report in held {
        ids.extend(report.query.lookup_id());
        if let HeldSet::Kept {
            ids: kept, query, ..
        } = &report.set
        {
            ids.extend(kept.iter());
            if let HeldQuery::Earlier(p) = query {
                at.push(*p);
            }
        }
    }
    (ids, at)
}

/// `tabular::load_names` of the Seq-ids of the held reports `held` ([`held_lookups`]), whose
/// objects' readers saw them, not this object's: whether one of them can take a load of the
/// database (`database`: one is read) by a name alone.
fn held_load_names(database: bool, held: &[HeldReport<'_>]) -> bool {
    database && held_lookups(held).0.into_iter().any(asks_name_blockers)
}

/// The groups of the result sets of a flushing object and of the reports kept past their
/// objects that it groups ([`HeldValues`]), of which `make_held` makes held reports' `Hit`s.
struct HeldGroups<'g, 'r> {
    object: &'g [Vec<HitGroup<'r, usize>>],
    kept: &'g [Vec<HitGroup<'r, usize>>],
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2380-2393
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:750-760
/// The held reports `reports` with their `Hit`s, which NCBI makes at the report's flush, in
/// order, by `fill` (`HspMaker::fill_hits` of the flushing scope `scope`): of a result set of the
/// flushing object its groups (`groups.object`), of one kept past its object the next of
/// `groups.kept`, of an Error object's none; and with their `query_len` in that scope
/// (`HeldReport::flushed_len`).
fn make_held<'g, 'r, 'n>(
    reports: Vec<HeldReport<'n>>,
    scope: &ScopeBioseqs<'_, '_>,
    groups: &HeldGroups<'g, 'r>,
    fill: &mut dyn FnMut(&'g [HitGroup<'r, usize>], &mut HitData) -> Result<Vec<HeldHit<'n>>>,
) -> Result<Vec<HeldIter<'n>>> {
    let mut kept = groups.kept.iter();
    let mut made = Vec::with_capacity(reports.len());
    for mut report in reports {
        if let Some((hits, data)) = report.take_made() {
            let len = report.query.len;
            made.push(HeldIter {
                made_before: true,
                ..report.made(len, hits, data)
            });
            continue;
        }
        let of: &'g [HitGroup<'r, usize>] = match report.set {
            HeldSet::Empty | HeldSet::Made { .. } => &[],
            HeldSet::Object(q) => &groups.object[q],
            HeldSet::Kept { .. } => kept
                .next()
                .expect("the flushing object groups every kept report"),
        };
        let len = report.flushed_len(scope)?;
        let mut data = HitData::default();
        let hits = fill(of, &mut data)?;
        made.push(report.made(len, hits, data));
    }
    Ok(made)
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:479-491
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2380-2393
/// The held reports `reports` with their `Hit`s made at an Error object's flush, in the scope of
/// its re-add (no Seq-align of its own and no prefetch): of the queries of the reports kept past
/// their objects ([`HeldValues::entries`]: the earlier objects' query Bioseqs, object 1's
/// `Queries` and the store of them, [`EarlierStore`], of `earlier`, or the `-subject`
/// Bioseqs), then the other earlier query Bioseqs that their Seq-ids find
/// ([`EarlierStore::found`], [`EarlierQueries::entries`]),
/// the rows of their result sets looked up as the flush of a search object
/// does (`PrefetchAligns::held`, with the answers that the one scope keeps, `kept`, which then
/// keeps these too, and the untitled ties of the earlier objects, `ties`, which these update),
/// then grouped and made (`make_held`, `HspMaker::fill_hits`) with the document's `head` and the
/// run's inputs `run` (cells `Fe1_15`, `Fe1_16` of WKFL3-17c of line RG-F3 item WKF-L3, NCBI
/// BLAST+ 2.17.0, rc 0, twice: the `catch`'s `Hit`). With the object's table, which it takes:
/// the reports' lookups of their queries read it (`flush_held_iters`). And the handles that the
/// flush's lookups resolved to a database sequence of object 1's locations ([`ScopeIds::keep`]).
fn made_at_error<'q>(
    reports: Vec<HeldReport<'q>>,
    head: &DocHead,
    (earlier, sources, scope_ids, mut table): (
        &EarlierQueries<'_>,
        Option<&ScopeSources<'_>>,
        &ScopeIds,
        Handles,
    ),
    kept: &mut ScopeBindings,
    ties: &mut Vec<usize>,
    run: RunInputs<'_>,
) -> Result<(Vec<HeldIter<'q>>, Handles, LocatedHandles)> {
    let values = HeldValues::of(&reports);
    // Without a result set kept past its object (only Error objects' reports), the scope is read
    // only for the length of a whole `-subject` location (`HeldReport::flushed_len`).
    let reads_scope =
        |report: &HeldReport<'_>| report.query.whole && report.query.location.is_some();
    if values.sets.is_empty() && !reports.iter().any(reads_scope) {
        let made = (reports.into_iter())
            .map(|mut report| {
                let made = report.take_made();
                let made_before = made.is_some();
                let ((hits, data), len) = (made.unwrap_or_default(), report.query.len);
                HeldIter {
                    made_before,
                    ..report.made(len, hits, data)
                }
            })
            .collect();
        return Ok((made, table, Vec::new()));
    }
    let sets = values.sets();
    let subject_bioseqs = (head.subjects.as_ref())
        .map(Subject::bioseqs)
        .unwrap_or_default();
    // An Error object has no queries and no Seq-aligns of its own.
    let inputs = head.object_inputs(run, false);
    let database = inputs.database.is_some();
    let believe = (head.believe, database);
    let mut queries = values.entries(&reports, earlier, &subject_bioseqs, believe);
    queries.extend(earlier.entries(&[], &queries, head.believe));
    let load_names = super::tabular::load_names(database, &queries, &[], &[], inputs.seq_ids)
        || held_load_names(database, &reports);
    // With the table of the flush's lookups (`table`), whose numbers its binds and the rows of
    // the held result sets have.
    let read = (head.hitlist, !head.formatter.gapped);
    let held_rows = held_rows_of(&sets, read, &mut table);
    let own_rows = AlignRows::default();
    let mut scope = ScopeBioseqs::with_query_ids(
        &queries,
        &subject_bioseqs,
        inputs.loaders,
        load_names,
        table,
        |at| queries[at].seq_ids(),
    );
    if kept.answers.by_source {
        let titles = TitleBinds::new(&subject_bioseqs, None);
        scope.set_alone(&QueriesAlone::default(), Some(Rc::new(titles)));
    }
    let mut aligns = object_aligns((&[], &[]), &sets, head.hitlist);
    aligns.numbered = Some(NumberedRows {
        held: &held_rows,
        located: &values.located,
        titles: ScopeBioseqs::titles_may_bind(&subject_bioseqs, run.loaders),
        own: &own_rows,
    });
    let query_scope = QueryScope::new(sources, scope_ids, &kept.answers, kept.readded);
    let (held_ids, _) = held_lookups(&reports);
    let places = (earlier, None);
    bind_and_replay(
        &mut scope,
        &query_scope,
        (&queries, &[]),
        places,
        held_ids.into_iter().map(|id| (None, id)),
        (&aligns, None),
        kept.kept(),
    )?;
    if let Some(lookups) = scope.subject_scope() {
        kept.answers.keep_from(lookups, 0);
    }
    // Made again with the answers kept above, as a search object's (`Document::object`).
    let query_scope = QueryScope::new(sources, scope_ids, &kept.answers, kept.readded);
    scope.carry_untitled_ties(ties);
    let mut subjects = Subjects::default();
    let made = MadeMaps::new(scope.queries.len(), scope.subjects.len());
    let scope_inputs = ScopeInputs {
        format: STRUCTURED_FORMATS,
        ..inputs.scope()
    };
    let mut lookups = QueryLookups::new();
    let mut unscoped = Unscoped::default();
    let mut subject_ids: Vec<(Option<&ParsedSeqId>, bool)> = Vec::new();
    let mut groups = Vec::with_capacity(sets.len());
    for (at, set) in sets.iter().enumerate() {
        let place = GroupPlace {
            scope: &scope,
            inputs: &inputs,
            scope_inputs: &scope_inputs,
            query_scope: Some(&query_scope),
            numbers: Some(held_rows.report_rows(at)),
        };
        groups.push(group_set(
            set,
            !head.formatter.gapped && !set.is_empty(),
            head.hitlist,
            &place,
            GroupState {
                lookups: &mut lookups,
                subjects: &mut subjects,
                unscoped: &mut unscoped,
                subject_ids: &mut subject_ids,
            },
        )?);
    }
    let groups = indexed_groups(groups, subjects.sources.len());
    let mut written = vec![false; subjects.sources.len()];
    for group in groups.iter().flatten() {
        if let Some(hit) = written.get_mut(group.subject) {
            *hit = true;
        }
    }
    let (mut names, mut lengths, taxdb_notes) = build_subject_names(
        &subjects,
        &written,
        &scope,
        inputs.database.map(|(_, db)| db),
        inputs.taxdb,
        head.protein_subjects,
        true,
        inputs.settings,
    )?;
    unscoped.name_into(&mut names, &mut lengths);
    *ties = scope.untitled_ties();
    let mut maker = HspMaker {
        scope: &scope,
        lookups: &lookups,
        inputs: &inputs,
        codes: report_genetic_codes(inputs.options, true),
        letters: LetterCache::new(inputs.formats()),
        map_bufs: MapBuffers::default(),
        made,
        scratch: HitData::default(),
    };
    let mut tax_printer = taxdb_notes.printer();
    let object_subjects = ObjectSubjects {
        subjects: &subjects,
        names: &names,
        lengths: &lengths,
    };
    let groups = HeldGroups {
        object: &[],
        kept: &groups,
    };
    let made = make_held(reports, &scope, &groups, &mut |groups, data| {
        let hits = maker.fill_hits(groups, &object_subjects, &mut tax_printer, None, data)?;
        Ok(hits.into_iter().map(HeldHit::into_owned).collect())
    })?;
    let handles = lookups.handles_of(&scope, &subjects, &scope_ids.obj1_sequences);
    Ok((made, scope.into_table(), handles))
}

/// Where the report of a query whose `Hit`s were made before it (`HspMaker::fill_hits`) goes
/// (`write_held`).
#[derive(Clone, Copy)]
struct HeldPlace {
    /// It joins the report held before it (`XmlQuery::joins_held`).
    joins_held: bool,
    /// The lookup of the report's query (its shown query's location, `StaleQuery::seq_id`, of the
    /// first held iteration: NCBI's report data holds one query) conflicts in NCBI's scope
    /// (`QueryScope::query_lookup`): its `query_id` is the location's Seq-id, without a title.
    query_conflicted: bool,
}

impl HeldPlace {
    // NCBI reference (598d8ae6): c++/include/algo/blast/format/data4xml2format.hpp:151-152
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:131-150, 582-596
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/remote_blast.cpp:443-466
    /// The place of a `Search` of a report (`joins_held`: after the report's first) in the scope
    /// `scope` of the object whose table is `table`: each `Search` looks the report's one query
    /// `query` up (of the first held iteration: the report data's `m_Query`) by
    /// [`QueryScope::query_lookup`], each HSP its own Seq-align's query id (`group_set`) (cell `PC_15` of review 8 M-1 of line RG-F3 item WKF-L3, NCBI
    /// BLAST+ 2.17.0, rc 0, twice: in a report of `lcl|5` and `lcl|"5"`, the first `Search`'s
    /// HSPs are the `catch`'s, the second's aligned, its Seq-aligns' query id bound by the
    /// flushing object's prefetch). Refused where the
    /// report shows a query that NCBI picks by memory addresses
    /// ([`QueryLookup::shown`]; an HSP's: `ScopeBioseqs::row_query`).
    fn of(
        (scope, table): (&QueryScope<'_, '_>, &Handles),
        query: &StaleQuery,
        joins_held: bool,
    ) -> Result<Self> {
        let query_conflicted = query.looked_up(scope, table).shown()?;
        Ok(HeldPlace {
            joins_held,
            query_conflicted,
        })
    }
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
    let HeldIter {
        query,
        len,
        stats,
        masks,
        result,
        mut hits,
        data,
        made_before: _,
    } = iter;
    let xml_query = XmlQuery {
        id: if place.query_conflicted {
            &query.fasta_id
        } else {
            &query.id
        },
        title: if place.query_conflicted {
            &[]
        } else {
            &query.title
        },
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
            let hit = XmlHit::of(&h.names, h.slen);
            sink.hit(&hit, |hsp_sink| {
                for owned in &data.hsps[h.hsps.clone()] {
                    owned.write(hsp_sink, &data)?;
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
    written: &[bool],
    scope: &ScopeBioseqs<'_, '_>,
    db: Option<&SeqDb>,
    taxdb: &TaxdbRun,
    protein: bool,
    is_xml2: bool,
    settings: &ApplicationSettings,
) -> Result<(Vec<SubjectNames>, SubjectLengths, TaxdbNotes)> {
    if let Some(what) = scope.refused_binds() {
        return Err(refused(what));
    }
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
                let (names, len) = bioseq_subject_names(
                    (scope, source, bioseq),
                    (protein, is_xml2),
                    written[idx],
                    || subjects.alignment_id(idx),
                    &mut taxonomy_of,
                )?;
                names_out.push(names);
                lengths_out.push(len);
            }
            SubjectSource::Query(index) => {
                let bioseq = query_bioseq(&scope.queries[*index]);
                let (names, len) = bioseq_subject_names(
                    (scope, source, bioseq),
                    (protein, is_xml2),
                    written[idx],
                    || subjects.alignment_id(idx),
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

/// Builds `SubjectNames` and length for the Bioseq `bioseq` of the subject `source` of `scope`, a
/// `-subject` Bioseq or a self-hit query Bioseq. Its titles (`ScopeBioseqs::made_titles`) are made
/// where the report writes a `Hit` of the subject (`written`), whose title NCBI makes there, and a
/// title that LOSAT does not make is refused there; the names of a subject without a `Hit` are
/// never read, and are not made. Its definition lines are those that the scope's walk of its
/// descriptors found (`ScopeBioseqs::deflines_field`), decoded here. The `catch` of a throw of its
/// definition lines names it by its Seq-align id (`alignment_id`, the first that found it, and
/// whether another id found it too: refused there, as each `Hit` of NCBI's `catch` writes its own).
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:393-406
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml_format.cpp:383-390
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:264
fn bioseq_subject_names<'s>(
    (scope, source, bioseq): (&ScopeBioseqs<'_, '_>, &SubjectSource, Bioseq<'_>),
    (protein, is_xml2): (bool, bool),
    written: bool,
    alignment_id: impl FnOnce() -> Option<(&'s ParsedSeqId, bool)>,
    taxonomy_of: &mut dyn FnMut(&[crate::seqid::BlastDefline]) -> Result<Vec<HitTaxonomy>>,
) -> Result<(SubjectNames, SubjectPos)> {
    let len = bioseq.length().unwrap_or(0);
    if !written {
        return Ok((SubjectNames::of_unloaded(Vec::new()), len));
    }
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml_format.cpp:374-396
    // The `Hit_id` and `Hit_def` of a Bioseq with definition lines of its own are theirs.
    let ids: Vec<ParsedSeqId> = bioseq.ids().cloned().collect();
    let request =
        (scope.deflines_field(source)).map(|field| field.and_then(decode_request_deflines));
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
    let subject = match *source {
        SubjectSource::Bioseq(at) => Some(at),
        _ => None,
    };
    let titles = (scope.made_titles(bioseq, subject, &ids))
        .map_err(|what| refused(&format!("a subject Bioseq {what}")))?;
    let believed = BelievedIds::new(ids, SeqLocStrand::Unknown);
    let mut names = SubjectNames::of_bioseq(&believed, title, Some(titles), protein)
        .map_err(|r| r.error(PROGRAM, "a subject title"))?;
    let shown = |id: &ParsedSeqId| {
        let mut fasta = Vec::new();
        crate::seqid::label::fasta(id, &mut fasta);
        // After its GI, where it has one (cell `c2t_l1_80`).
        names.id.ends_with(&fasta)
    };
    if (bioseq.ids()).any(|id| scope.first_of_another_type(id) && shown(id)) {
        return Err(refused(
            "a subject Bioseq whose GenBank, EMBL or DDBJ id NCBI BLAST+ writes with the type of \
             an earlier Bioseq's accession of the same prefix, digit count and version",
        ));
    }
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

impl ObjectSubjects<'_, '_> {
    /// `IsNa` of the subject's Bioseq handle of the HSPs of a `Hit` of subject `src_idx` (the
    /// database's type), whatever the program; the query's is its row query's (`group_hsp`).
    fn subject_na(&self, src_idx: usize) -> bool {
        src_idx < self.subjects.sources.len() && self.subjects.nucleotide(src_idx)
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
    ) -> Result<std::result::Result<SubjectPos, NcbiException>> {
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

    /// The result set of a held report whose `Hit`s its object makes ([`HeldSet::Made`]), of the
    /// subject groups `groups`.
    fn made_set(
        &mut self,
        groups: &[HitGroup<'r, usize>],
        object: &ObjectSubjects<'_, '_>,
        taxonomy: &mut TaxdbPrinter<'_>,
    ) -> Result<HeldSet> {
        let mut data = HitData::default();
        let hits = self.fill_hits(groups, object, taxonomy, None, &mut data)?;
        let hits = hits.into_iter().map(HeldHit::into_owned).collect();
        Ok(HeldSet::Made { hits, data })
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
    /// (`HeldHit::thrown`), as NCBI's does. A `Hit` looks its subject up before any HSP does its
    /// query, so the first load is the first `Hit`'s also where its HSPs are the `catch`'s.
    fn fill_hits<'n>(
        &mut self,
        groups: &[HitGroup<'r, usize>],
        object: &ObjectSubjects<'n, '_>,
        taxonomy: &mut TaxdbPrinter<'_>,
        mut first_load: Option<&mut Option<&SeqDb>>,
        data: &mut HitData,
    ) -> Result<Vec<HeldHit<'n>>> {
        let mut hits = Vec::with_capacity(groups.len());
        for group in groups {
            let src_idx = group.subject;
            let source = object.subjects.sources.get(src_idx);
            let mut load_lines = Vec::new();
            if let Some(load) = first_load.as_deref_mut() {
                if let Some(db) = load.take() {
                    load_lines = db.take_cerr().concat();
                }
            }
            let subject = HitOf {
                source,
                names: Cow::Borrowed(&object.names[src_idx]),
                length: object.lengths.get(src_idx),
                na: object.subject_na(src_idx),
                own: own_sources(&group.own, object),
            };
            let hit = self.fill_hit(group, subject, taxonomy, load_lines, data)?;
            let ends = hit.throws();
            hits.push(hit);
            if ends {
                break;
            }
        }
        Ok(hits)
    }

    /// The `Hit` of the subject group `group` of the subject `subject` (`fill_hits`), with the
    /// lines of the object's first load of a subject `load_lines`: its subject's read
    /// (`hit_subject`), its taxonomy notes (`taxonomy`), then its HSPs (`collect_group_hsps`).
    fn fill_hit<'n>(
        &mut self,
        group: &HitGroup<'r, usize>,
        subject: HitOf<'_, 'n>,
        taxonomy: &mut TaxdbPrinter<'_>,
        load_lines: Vec<u8>,
        data: &mut HitData,
    ) -> Result<HeldHit<'n>> {
        let HitOf {
            source,
            names,
            length,
            na,
            own,
        } = subject;
        let (thrown_names, slen) = self.hit_subject(length, source, &group.aligns)?;
        let names = thrown_names.map_or(names, Cow::Owned);
        let mut tax_note = Vec::new();
        taxonomy.at_names(&names, &mut tax_note)?;
        let lookup_throws = names.lookup_throws.is_some();
        let reads = XmlHit::of(&names, slen).reads_alignment();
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
                &group.aligns,
                &group.rows,
                source.filter(|_| reads).map(|source| OwnSubject {
                    source,
                    length: slen,
                    na,
                }),
                &own,
                &mut hit,
                data,
            )?;
        }
        Ok(hit)
    }

    /// Collects the HSPs of one subject group into `data` (their range is `HeldHit::hsps` of
    /// `hit`), up to the one whose letters raise NCBI's exception that the report catches
    /// (`CaughtException`, kept as `HeldHit::thrown`): of each of the Seq-aligns `aligns` its HSP
    /// (`align_hsp`).
    fn collect_group_hsps(
        &mut self,
        aligns: &[ReadAlign<'r>],
        rows: &[usize],
        subject: Option<OwnSubject<'_>>,
        own: &[(usize, Option<OwnSubject<'_>>)],
        hit: &mut HeldHit<'_>,
        data: &mut HitData,
    ) -> Result<()> {
        for (at, (align, &row)) in aligns.iter().zip(rows).enumerate() {
            let (kept_rows, kept_ops) = (data.rows.len(), data.ops.len());
            match self.align_hsp(align, row, own_source(own, at, subject), data) {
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

    /// Writes all HSPs of one subject group to `hsp_sink`: of each of the Seq-aligns `aligns` its
    /// HSP (`align_hsp`), of the query of `rows` and the subject `subject` (or the Seq-align's own
    /// of `own`: `own_source`).
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml_format.cpp:107-339
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:95-339
    fn write_group_hsps(
        &mut self,
        hsp_sink: &mut crate::report::blast_xml::writer::HspSink<'_>,
        aligns: &[ReadAlign<'r>],
        rows: &[usize],
        subject: Option<OwnSubject<'_>>,
        own: &[(usize, Option<OwnSubject<'_>>)],
    ) -> Result<()> {
        // Each HSP's rows and edit operations in one store, emptied for the next.
        let mut data = std::mem::take(&mut self.scratch);
        for (at, (align, &row)) in aligns.iter().zip(rows).enumerate() {
            data = data.cleared();
            let hsp = self.align_hsp(align, row, own_source(own, at, subject), &mut data)?;
            hsp.write(hsp_sink, &data)?;
        }
        self.scratch = data;
        Ok(())
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml_format.cpp:131-165
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:121-153
    /// The HSP of the Seq-align `align` in every structured format: of the query `row` and the
    /// subject `subject` that its own lookups find (`group_hsp`), or the `catch`'s where NCBI's
    /// scope gets no Bioseq for either (`None`; a query of a location that no place holds,
    /// `QueryEntry::found`), whatever the `Hit`'s lookup found: the `Hit` "Unknown" of a first
    /// Seq-align whose id finds none shows a later one's alignment (cells `sra_late`,
    /// `sra_late3`).
    fn align_hsp(
        &mut self,
        align: &ReadAlign<'r>,
        row: usize,
        subject: Option<OwnSubject<'_>>,
        data: &mut HitData,
    ) -> Result<OwnedHsp> {
        match subject.filter(|_| self.query(row).found()) {
            Some(OwnSubject { source, length, na }) => {
                self.group_hsp(align, row, source, na, length, data)
            }
            None => OwnedHsp::of_catch(align),
        }
    }

    /// The query of a Seq-align whose row query (`ScopeBioseqs::row_query`) is `row`.
    fn query(&self, row: usize) -> &'p QueryEntry<'r> {
        self.lookups.entry(self.scope.queries, row)
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml_format.cpp:213-241
    /// The HSP of the Seq-align `align` of the query `row` (`HitGroup::rows`) and the subject
    /// `source`
    /// (`build_xml_hsp`), after the reads of its rows' letters that its `CAlnVec` makes
    /// (`LetterCache::read_rows`, then `LetterCache::letters`): NCBI's exception at one ends the
    /// report (`letter_failure`). `subject_na`: whether the subject is a nucleotide sequence
    /// (`IsNa`); `slen`: the subject's length that its `Hit` read (`hit_subject`), the declared
    /// one where no map was made then. Its rows' letters and edit operations go to `data`
    /// (`HitData::rows`, `HitData::ops`).
    fn group_hsp(
        &mut self,
        align: &ReadAlign<'r>,
        row: usize,
        source: &SubjectSource,
        subject_na: bool,
        slen: SubjectPos,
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
                Err(_) => return OwnedHsp::of_catch(align),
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
    /// The HSP is NCBI's `catch`'s (`OwnedHsp::of_catch`), written with its scores alone
    /// (`HspSink::caught_hsp`).
    caught: bool,
}

impl OwnedHsp {
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml_format.cpp:152-165
    /// The HSP of the Seq-align `align` that NCBI adds as is, of its scores only: where the report
    /// gets no Bioseq or length of its rows (the `catch` of `GetBioseqHandle` and
    /// `GetBioseqLength`).
    fn of_catch(align: &ReadAlign<'_>) -> Result<Self> {
        let scores = align.scores().map_err(read_stop)?;
        Ok(OwnedHsp {
            caught: true,
            ..OwnedHsp::unaligned(HspScores {
                score: scores.int_score().map_err(read_stop)?,
                bit_score: scores.bit_score,
                evalue: scores.evalue,
                alignment_identities: scores.int_num_ident().map_err(read_stop)?,
            })
        })
    }

    /// Writes the HSP, whose rows and edit operations are in `data`, to `sink`: with its
    /// alignment or as the `catch`'s.
    fn write(
        &self,
        sink: &mut crate::report::blast_xml::writer::HspSink<'_>,
        data: &HitData,
    ) -> Result<()> {
        let hsp = self.as_xml_hsp(data);
        if self.caught {
            sink.caught_hsp(&hsp)
        } else {
            sink.hsp(&hsp)
        }
    }

    /// An HSP of the scores `scores`, without coordinates, frames or rows (`XmlHsp::unaligned`).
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
            caught: false,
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
        .or_else(|| NcbiException::of_io_error(error).cloned())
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
