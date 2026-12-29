//! blast_formatter's tabular formats (`-outfmt 6`, 7, 10 and 20, with any field list and
//! delimiter) of one archive object: NCBI's `CBlastFormat` with `PrintProlog`, the prefetch,
//! `PrintOneResultSet` (`x_PrintTabularReport`) of each query and `PrintEpilog`; the rows are
//! made by the one producer of tabular rows of Seq-aligns (`report::tabular_seqalign`) and
//! written by the shared writer (`report::tabular`), decision F3-13 of line RG.
//!
//! NCBI's scope finds each row's query among the request's queries, and its subject in the
//! database that the archive names (its BLAST database data loader: the first OID that the lookup
//! of the Seq-align's subject id gives, `SeqidLookup::seqid_to_oid`, decision F3-14, whose Bioseq
//! is the definition line that holds that id) or among the request's `-subject` Bioseqs; queries
//! given as locations are the database's or the subjects' sequences of their ids, loaded at their
//! blocks in the same scope (`located_queries`). What LOSAT does not find as NCBI's scope would
//! is refused by name before the object's first byte: a subject or a located query that neither
//! the database nor the subjects hold (NCBI asks its servers; for a local or SRA Seq-id,
//! `asks_no_server`, it writes rows without the query's sequence, or follows the null Bioseq
//! handle), and the forms that this
//! driver does not cover (`Refusal::NotCovered`), such as ids that NCBI's scope could find
//! elsewhere. The translated programs' Std-seg Seq-aligns are read as the others
//! (`report::tabular_seqalign`, PR 3b of line RG item F3), and `-subject` with `BL2SEQ_LEGACY` in
//! outfmt 7 names each query's subject (`Bl2seqSubjects`).

use std::borrow::{Borrow, Cow};
use std::cell::{Cell, OnceCell, RefCell};
use std::num::NonZeroUsize;
use std::sync::{Arc, OnceLock};

use anyhow::Result;
use rustc_hash::{FxHashMap, FxHashSet};

use super::formatter_options::FormatterOptions;
use super::refusals::{FormatsName, Refusal, PAIRWISE_FORMATS};
use super::PROGRAM;
use crate::algorithm::common::database::{
    database_error, loader_keeps, parsed_refusal, prefetch_messages, prefetch_warning_of,
    read_header_of_id, request_tabular_names, subject_taxonomy, tabular_names, HeaderReader,
    ReportedHeader, StoredTitle, TaxdbRun, TaxdbSetting,
};
use crate::algorithm::common::tabular::{SubjectId, SubjectValues, TabularSubjects};
use crate::blastinput::app::FormatChoice;
use crate::blastinput::fasta_reader::believed::BelievedIds;
use crate::blastinput::ncbi_environment::ApplicationSettings;
use crate::config::ScoringMatrix;
use crate::record::FastaRecord;
use crate::report::archive::bioseq::SeqLocStrand;
use crate::report::archive::read::options::{BuiltOptions, EProgram, Setter};
use crate::report::archive::read::queries::seq_vector::{RowVector, SeqMap};
use crate::report::archive::read::queries::RenderError;
use crate::report::archive::read::request::{Bioseq, Queries, Request};
use crate::report::archive::read::{seq_align_id, Stop};
use crate::report::db_subject::{
    handle_key, pass_pieces, DisplayFound, HandleKey, HitLoad, IdKeys, LoadsBefore, ParsedSubject,
    ScopeWalk, NO_LINE,
};
use crate::report::defline::BioseqTitles;
use crate::report::query_anchored::aln_vec::{letter_range, translation, AlnMap};
use crate::report::query_anchored::{display_reads, DisplayRead, GroupEnd};
use crate::report::serial::asn_types::read::SeqIdsRead;
use crate::report::serial::asn_types::table::member;
use crate::report::serial::asn_types::view::V;
use crate::report::serial::seqalign::Strand;
use crate::report::serial::seqalign_read::{iter_set, read_set, PairDenseg, ReadAlign, ReadStop};
use crate::report::tabular::{
    failed_database_subject, failed_record_title, row_stop_refusal, taxdb_warning_line_of,
    HeaderTarget, MapLengthLookup, SubjectFetch, SubjectLookup, TabularField, TabularKind,
    TabularNames, TabularQuery, TabularRows, TabularSpec, TabularTaxonomy, TabularWriter,
};
use crate::report::tabular_seqalign::{
    caught_hsp, reads_letters, row_hsp, row_plan, row_reads, row_scores, subject_scores,
    CountsRead, GeneticCodes, RowBuffers, RowCodes, RowContext, RowLetters, RowPlan, RowSequence,
    RowSource, SubjectScores, QUERY_FIELDS,
};
use crate::seqdb::lookup::SeqidLookup;
use crate::seqdb::{NucleotideAmbiguity, RebuildDna, SeqDb, SeqType};
use crate::seqid::defline_set::{
    compare, compare_ordered, ordered_key, tabular_id, MatchIndex, Sic, TabularId,
};
use crate::seqid::id_scope::{weak_match_choice, Finds, ScopeIndex};
use crate::seqid::mask_handle::{
    mask_handle_key, mask_handle_key_into, packed_genbank_family, unpacked_accession,
    with_handle_key, AsRead, PackedGenbankFamily, PrintedAlternatives, UnpackedAccessions,
    TEXT_TREES,
};
use crate::seqid::model::ObjectId;
use crate::seqid::relation::{
    asks_name_blockers, found_by_name_alone, has_handle, loaded_find, own_key_joins_unlinked,
    weak_match_ends, AddedHandles, LoadedFind, NameBlockers, OwnKeys, SharedValues, WeakHolders,
    UNSURE_FIND,
};
use crate::seqid::ParsedSeqId;

/// Where the object's report goes: the `-out` stream and the diagnostics (`archive::Output`,
/// `Diag`).
pub(super) trait ReportSink {
    /// Writes `bytes` to the stream.
    fn write(&mut self, bytes: &[u8]) -> Result<()>;
    /// `flush()` of the stream (the destructor of each `CBlastTabularInfo`, the alignments'
    /// `endl` and end).
    fn flush(&mut self) -> Result<()>;
    /// Declares NCBI's report region `site` (`report::ostream::ReportWrite::site`).
    fn site(&mut self, site: crate::report::ostream::Site) -> Result<()>;
    /// Posts the diagnostic lines `lines` (none when empty) after the stream's bytes before them.
    fn post(&mut self, lines: &[u8]);
    /// The report's first look-up of a subject by its Seq-id: the lines that NCBI's build of the
    /// database's OID list writes there (`SeqDb::take_cerr`: none where the database built it
    /// at its open or no look-up was due), after `pending`, the bytes of the report not written
    /// yet (written first, and cleared, where a line follows).
    fn lookup(&mut self, pending: &mut Vec<u8>) -> Result<()>;
    /// Sets the stream's `badbit` (an insertion of a null `const char*`, the pairwise epilog's
    /// matrix name, `report::ostream::ReportWrite::badbit`), which throws on NCBI's stream.
    fn badbit(&mut self) -> Result<()>;
    /// The object's SAM records (`sam_archive::print_object`), which `~CSAM_Formatter`, a member
    /// of the object's `CBlastFormat`, writes after the flush of `~CBlastFormat`'s body: the
    /// stream throws no more (`archive::Output::end_object`).
    fn sam_records(&mut self, document: crate::report::sam::SamDocument);
}

/// What the object's report reads besides the archive's search.
pub(super) struct ObjectInputs<'a> {
    pub(super) settings: &'a ApplicationSettings,
    /// The options of the first search object (`m_CBOH`).
    pub(super) options: &'a BuiltOptions,
    /// blast_formatter's `-parse_deflines` (`m_BelieveQuery`).
    pub(super) believe: bool,
    pub(super) choice: &'a FormatChoice,
    /// The values of the options that the reports print (`FormatterOptions`, the run's: an
    /// `rpsblast` object's `GetResultSet` has set its matrix name).
    pub(super) formatter: &'a FormatterOptions,
    /// The options' matrix name when the object's formatter is made (`opts.GetMatrixName()`,
    /// before `GetResultSet`), `None` for NULL.
    pub(super) matrix_name: Option<&'a [u8]>,
    /// The hit list size (`m_HitlistSize`) as `PruneSeqalign` takes it.
    pub(super) hitlist: u32,
    /// The database of a database object: its name and the restricted reader that opened it.
    pub(super) database: Option<(&'a [u8], &'a SeqDb)>,
    /// The run's record of the taxonomy database (NCBI's static `CTaxDBFileInfo`, the volumes'
    /// lookups of the run).
    pub(super) taxdb: &'a TaxdbRun,
    /// What the archive's earlier objects left in NCBI's database loaders, and this object's
    /// loads for the objects after it.
    pub(super) loaders: &'a LoaderRun,
    /// The psiblast round that `PrintOneResultSet` takes (`GetPsiNumberOfIterations` where the
    /// run's task is psiblast; `numeric_limits<unsigned int>::max()`, no line, otherwise), `Err`
    /// where its `Web_StepNumber` is no integer.
    pub(super) iteration: std::result::Result<Option<u32>, ()>,
    /// The run's index of the next subject that outfmt 7's header names where the formatter has
    /// no database name (`x_CreateSubjectBioseq`'s static `subj_index`: `-subject` archives with
    /// `BL2SEQ_LEGACY` set), kept across the objects.
    pub(super) subject_index: &'a std::cell::Cell<u32>,
    /// What the reader saw of the object's Seq-ids (`archive::read::Search::seq_ids`), which
    /// [`load_names`] asks before it walks the Seq-aligns' ids.
    pub(super) seq_ids: SeqIdsRead,
    /// Whether the request's queries are a `seq-loc-list` (`Queries::SeqLocList`): else its
    /// queries are its query Bioseqs (`object_queries`), none of them a location, so that
    /// [`ScopeBioseqs::of_object`] walks no query's located ids for [`load_names`].
    pub(super) seq_loc_list: bool,
}

impl ObjectInputs<'_> {
    /// The name of the run's formats in the refusals of the readers that the tabular, pairwise
    /// and structured reports share (`refusals::formats_of` of the run's output format).
    pub(super) fn formats(&self) -> FormatsName {
        super::refusals::formats_of(self.choice.number)
    }
}

/// What NCBI's scope of an object's queries is made of (`QueryLookups`): the database of a
/// database object, the run's taxonomy record, blast_formatter's `-parse_deflines`; and the
/// formats whose refusals its lookups give (`refusals::TABULAR_FORMATS`,
/// `refusals::ARCHIVE_FORMATS`).
#[derive(Clone, Copy)]
pub(super) struct ScopeInputs<'a> {
    pub(super) database: Option<(&'a [u8], &'a SeqDb)>,
    pub(super) taxdb: &'a TaxdbRun,
    pub(super) loaders: &'a LoaderRun,
    pub(super) believe: bool,
    pub(super) format: FormatsName,
}

impl<'a> ObjectInputs<'a> {
    /// The scope's inputs of the tabular formats.
    pub(super) fn scope(&self) -> ScopeInputs<'a> {
        ScopeInputs {
            database: self.database,
            taxdb: self.taxdb,
            loaders: self.loaders,
            believe: self.believe,
            format: self.formats(),
        }
    }
}

// NCBI reference (598d8ae6): c++/include/objects/seq/seq_id_handle.hpp:193-200
/// Whether NCBI's `CSeq_id_Handle::GetHandle` gives the two ids one handle (`mask_handle_key`:
/// `gb|X.1|` and `emb|X.1|` are one where the accession packs).
fn one_handle(a: &ParsedSeqId, b: &ParsedSeqId) -> bool {
    match (mask_handle_key(a), mask_handle_key(b)) {
        (Ok(Some(a)), Ok(Some(b))) => a == b,
        _ => a == b,
    }
}

/// The refusal of a printed GenBank, EMBL or DDBJ id whose family is mixed across alternatives.
const MIXED_ALTERNATIVES: &str =
    "a qseqid or sseqid, or the sallseqid of a subject that is not a database \
     sequence, that shows a GenBank, EMBL or DDBJ id whose accession prefix, \
     digit count (leading zeros past six digits count to the prefix) and version \
     the run also meets under another of these three types, where LOSAT cannot \
     show that NCBI BLAST+ meets an id of the shown type first (NCBI BLAST+ \
     prints the type of the first one it meets)";

/// LOSAT's refusal where a query location may find another Bioseq than LOSAT's
/// (`Subjects::location_finds_other`).
pub(super) const LOCATION_FINDS_OTHER: &str =
    "a query location of a Seq-id without a version that matches an id of several -subject \
     Bioseqs, of which NCBI BLAST+ takes the best of those that its report has loaded";

/// Records `alt` in `families` under `family`, tracking the first alternative seen and whether
/// more than one alternative was seen for that family.
fn record_family_alternative(
    families: &mut FxHashMap<PackedGenbankFamily, (u8, bool)>,
    family: PackedGenbankFamily,
    alt: u8,
) {
    families
        .entry(family)
        .and_modify(|(first, mixed)| *mixed |= *first != alt)
        .or_insert((alt, false));
}

// NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_tree.cpp:810-816, 825-880, 1161-1185
// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:509-566
// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:658-698
/// Refuses rows whose `qseqid` or `sseqid`, or `sallseqid` of a subject without definition lines,
/// show (`shown_families`) a GenBank, EMBL or DDBJ id that packs, where the run's ids
/// (`met_families`) hold its family (`packed_genbank_family`: its accession's prefix and digit
/// count as `ParseAcc` packs them, and its version) under two of those three alternatives, unless
/// LOSAT knows that the first id of the family that NCBI BLAST+ makes a handle of has the shown
/// id's alternative. NCBI keeps one record of each family, whatever the alternative, made by that
/// first id, and prints its alternative for every id of the family that it prints from a handle:
/// `SetQueryId` and `SetSubjectId`, and `x_SetSubjectIds` for a subject whose Bioseq has no
/// `Blast-def-line-set` (a `-subject` Bioseq, a query Bioseq). `sallseqid` of a database
/// sequence prints its definition lines' ids as they are, as LOSAT does.
///
/// `order` holds the run's first handles in NCBI's order, in groups (`HandleGroup`): the first
/// group that holds an id of the family gives its alternative as its kind says; where it does
/// not (LOSAT does not model the order inside the group), or where no group holds the family
/// (what comes after the last group), the family stays undecided and is refused. A decided
/// family prints every shown id under the decided alternative: the result holds the families
/// where that is not the shown id's own (one shown id of another alternative, or shown ids of
/// two), which the rows print through it (`PrintedAlternatives`), and whether a family stays
/// undecided.
fn decide_mixed_alternatives(
    shown_families: &FxHashMap<PackedGenbankFamily, (u8, bool)>,
    met_families: &FxHashMap<PackedGenbankFamily, (u8, bool)>,
    order: &[(HandleGroup, Vec<&ParsedSeqId>)],
) -> (PrintedAlternatives, bool) {
    let mut printed = PrintedAlternatives::default();
    let mut undecided = false;
    for (&family, &(shown_alt, multi_shown)) in shown_families {
        if !met_families.get(&family).is_some_and(|&(_, mixed)| mixed) {
            continue;
        }
        match first_alternative_of(order, family) {
            Some(alt) if multi_shown || alt != shown_alt => printed.insert(family, alt),
            Some(_) => {}
            None => undecided = true,
        }
    }
    (printed, undecided)
}

/// How a group of the run's first handles (`decide_mixed_alternatives`) gives the alternative of
/// a family that it holds.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum HandleGroup {
    /// LOSAT does not model the order of the group's handles: the family stays undecided.
    Unknown,
    /// The group's ids of the family decide where they have one alternative (LOSAT does not
    /// model the order inside the group).
    OneAlternative,
    /// NCBI makes the group's handles in the order of its ids: the first id of the family
    /// decides.
    InOrder,
}

/// The first alternative of `family` in `order` where its first group decides it.
fn first_alternative_of(
    order: &[(HandleGroup, Vec<&ParsedSeqId>)],
    family: PackedGenbankFamily,
) -> Option<u8> {
    let (group, ids) = order.iter().find(|(_, ids)| {
        ids.iter()
            .any(|id| packed_genbank_family(id) == Some(family))
    })?;
    let mut alternatives = ids
        .iter()
        .filter(|id| packed_genbank_family(id) == Some(family))
        .map(|id| id.alternative());
    let first = alternatives.next()?;
    match group {
        HandleGroup::Unknown => None,
        HandleGroup::OneAlternative => alternatives.all(|other| other == first).then_some(first),
        HandleGroup::InOrder => Some(first),
    }
}

/// Calls `visit` on each Seq-id that a subject's sequence brings to the scope (a database
/// sequence's definition lines' ids, a `-subject` Bioseq's ids, or the query's `met_ids`).
fn visit_source_ids<'s>(
    source: &'s SubjectSource,
    scope: &'s ScopeBioseqs<'_, '_>,
    mut visit: impl FnMut(&'s ParsedSeqId),
) {
    match source {
        SubjectSource::Database {
            header: ReportedHeader::Parsed(subject),
            ..
        } => {
            for line in subject.deflines() {
                for id in &line.ids {
                    visit(id);
                }
            }
        }
        SubjectSource::Database { .. } | SubjectSource::NoBioseq(_) => {}
        SubjectSource::Bioseq(at) => {
            for id in scope.subjects[*at].ids() {
                visit(id);
            }
        }
        SubjectSource::Query(at) => {
            for id in scope.queries[*at].met_ids() {
                visit(id);
            }
        }
    }
}

/// The Seq-ids that a subject's sequence brings to the scope (`visit_source_ids`).
fn source_ids<'s>(
    source: &'s SubjectSource,
    scope: &'s ScopeBioseqs<'_, '_>,
) -> Vec<&'s ParsedSeqId> {
    let mut out = Vec::new();
    visit_source_ids(source, scope, |id| out.push(id));
    out
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:229-246
// NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:357-358
// NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:388-391
// NCBI reference (598d8ae6): c++/src/objmgr/bioseq_info.cpp:300-304
/// Checks whether any printed `qseqid`, `sseqid` or non-database `sallseqid` shows a packed
/// GenBank, EMBL or DDBJ family that this run meets under two alternatives without a proven
/// first-met alternative, and gives the alternatives that the rows print
/// (`MetIds::alternatives`).
fn check_mixed_alternatives(
    spec: &TabularSpec,
    met: &MetIds<'_, '_, '_, '_>,
    plans: &[QueryPlan<'_>],
    printed: &[bool],
) -> Result<PrintedAlternatives> {
    let &MetIds {
        queries,
        scope,
        subjects,
        lookups,
        ..
    } = met;
    let handle_ids = |source: &SubjectSource| {
        spec.has(TabularField::SubjectSeqId)
            || (spec.has(TabularField::SubjectAllSeqIds)
                && !matches!(source, SubjectSource::Database { .. }))
    };
    let mut shown_families: FxHashMap<PackedGenbankFamily, (u8, bool)> = FxHashMap::default();
    let mut record_shown = |id: &ParsedSeqId| {
        if let Some(family) = packed_genbank_family(id) {
            record_family_alternative(&mut shown_families, family, id.alternative());
        }
    };
    if spec.has(TabularField::QuerySeqId) {
        let mut seen_queries = vec![false; lookups.entries(queries)];
        for plan in plans {
            for row in &plan.rows {
                let q_idx = row.query as usize;
                if !std::mem::replace(&mut seen_queries[q_idx], true) {
                    for id in &lookups.entry(queries, q_idx).shown_ids().ids {
                        record_shown(id);
                    }
                }
            }
        }
    }
    for (s_idx, source) in subjects.sources.iter().enumerate() {
        if printed[s_idx] && handle_ids(source) {
            visit_source_ids(source, scope, &mut record_shown);
        }
    }
    match met.alternatives(&shown_families) {
        (_, true) => Err(refused(MIXED_ALTERNATIVES)),
        (printed, false) => {
            // Whether the `-subject` Bioseqs hold a shown family under two types.
            let mixed_subjects = || {
                let mut held = FxHashMap::default();
                let ids = scope.subjects.iter().flat_map(|bioseq| bioseq.ids());
                for id in ids {
                    if let Some(family) = packed_genbank_family(id) {
                        record_family_alternative(&mut held, family, id.alternative());
                    }
                }
                let mut mixed = held.iter().filter(|(_, &(_, mixed))| mixed);
                mixed.any(|(family, _)| shown_families.contains_key(family))
            };
            if subjects.location_finds_other(scope, met.prefetched)
                && (!printed.is_empty() || mixed_subjects())
            {
                return Err(refused(LOCATION_FINDS_OTHER));
            }
            Ok(printed)
        }
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:188-206, 248-265
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml_format.cpp:383-390
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:393-406
/// The alternatives that the `Hit`s of the XML and JSON reports print (`MetIds::alternatives`):
/// each shows of a subject without definition lines, `written` by subject index, the best id of
/// its Bioseq's handle (`GetSeqIdList`), as `sseqid` shows them all. An undecided family is
/// refused beside unequal copies of a subject id (`Subjects::finds_copies`); else it prints as the
/// archive holds it.
pub(super) fn hit_alternatives(
    met: &MetIds<'_, '_, '_, '_>,
    written: &[bool],
) -> Result<PrintedAlternatives> {
    let mut shown: FxHashMap<PackedGenbankFamily, (u8, bool)> = FxHashMap::default();
    for (source, _) in met
        .subjects
        .sources
        .iter()
        .zip(written)
        .filter(|hit| *hit.1)
    {
        let bioseq = match source {
            SubjectSource::Bioseq(at) => Some(met.scope.subjects[*at]),
            SubjectSource::Query(at) => met.scope.queries[*at].bioseq(),
            _ => None,
        };
        let best = bioseq.and_then(|bioseq| {
            crate::seqid::rank::find_best(bioseq.ids(), crate::seqid::rank::text_score)
        });
        if let Some((id, family)) = best.and_then(|id| Some((id, packed_genbank_family(id)?))) {
            record_family_alternative(&mut shown, family, id.alternative());
        }
    }
    if shown.is_empty() {
        // The `Hit`s of database sequences print their definition lines' ids.
        return Ok(PrintedAlternatives::default());
    }
    match met.alternatives(&shown) {
        (_, true) if met.subjects.finds_copies(met.scope) => Err(refused_in(
            super::refusals::STRUCTURED_FORMATS,
            "a Hit of a GenBank, EMBL or DDBJ id whose accession prefix, digit count and version \
             the run also meets under another of these three types, where LOSAT cannot show which \
             one NCBI BLAST+ meets first, beside unequal -subject Bioseqs of one id",
        )),
        (printed, _) => Ok(printed),
    }
}

/// What a run has met of Seq-ids when it writes an object's rows, in NCBI's order as far as LOSAT
/// models it: the object's queries, scope, subjects and further query entries, its result sets and
/// Seq-aligns, whether the prefetch runs and ran whole, and the subjects that it loaded.
pub(super) struct MetIds<'a, 'b, 'r, 'db> {
    pub(super) loaders: &'a LoaderRun,
    /// The first object's query Bioseqs in a later object of its document (`-outfmt 5`, `13` to
    /// `16`): NCBI met their ids before those of the `-subject` Bioseqs and of `queries`.
    pub(super) first_queries: &'a [Bioseq<'a>],
    pub(super) queries: &'a [QueryEntry<'r>],
    pub(super) scope: &'a ScopeBioseqs<'b, 'r>,
    pub(super) subjects: &'a Subjects<'db>,
    pub(super) lookups: &'a QueryLookups<'r>,
    pub(super) sets: &'a [std::ops::Range<usize>],
    pub(super) alignments: &'a [V<'r>],
    pub(super) prefetches: bool,
    pub(super) prefetched: bool,
    pub(super) prefetched_subjects: usize,
}

impl MetIds<'_, '_, '_, '_> {
    /// The alternatives under which the ids of `shown_families` print, where a shown id has
    /// another (`PrintedAlternatives`), and whether a family stays undecided
    /// (`decide_mixed_alternatives`). Records any packed GenBank, EMBL or DDBJ ids met in this
    /// object for later objects (`LoaderRun::note_met_gb`). The `-subject`
    /// Bioseqs come to the scope after the queries (`x_ExtractQueries`, then
    /// `s_ConvertSubjects2TSeqLocVector`), one `AddBioseq` each in the request's order, and each
    /// makes the handles of its ids in their order (`CBioseq_Info::x_SetObject`): where no earlier
    /// handle and no query holds the family, the first `-subject` Bioseq that holds an id of the
    /// family gives its alternative (NCBI BLAST+ 2.17.0 blast_formatter: the subject
    /// `emb|AB000014.1|` of the `-subject` Bioseqs `emb|AB000014.1|` and `gb|AB000011.1|` prints as
    /// `emb|AB000014.1|`, and as `gb|AB000014.1|` in the other order: rows `of6_bl2_mixalt_s2` and
    /// `of6_bl2_mixalt_s1`).
    fn alternatives(
        &self,
        shown_families: &FxHashMap<PackedGenbankFamily, (u8, bool)>,
    ) -> (PrintedAlternatives, bool) {
        let track_loads = self.loaders.has_gb_loads();
        if shown_families.is_empty() && !track_loads {
            return (PrintedAlternatives::default(), false);
        }
        let mut met_families: FxHashMap<PackedGenbankFamily, (u8, bool)> = FxHashMap::default();
        let earlier = self.loaders.earlier_families();
        let mut visit_met = |id: &ParsedSeqId| {
            if let Some(family) = packed_genbank_family(id) {
                if shown_families.contains_key(&family) {
                    record_family_alternative(&mut met_families, family, id.alternative());
                }
                if track_loads {
                    self.loaders.note_met_gb(family, id);
                }
            }
        };
        for &align in self.alignments {
            if let Ok(id) = seq_align_id(align, 0) {
                visit_met(id);
            }
            if let Ok(id) = seq_align_id(align, 1) {
                visit_met(id);
            }
        }
        for query in self.queries {
            for id in query.met_ids() {
                visit_met(id);
            }
        }
        for id in self.first_queries.iter().flat_map(|bioseq| bioseq.ids()) {
            visit_met(id);
        }
        for bioseq in self.scope.subjects {
            for id in bioseq.ids() {
                visit_met(id);
            }
        }
        for query in &self.lookups.rows {
            for id in query.met_ids() {
                visit_met(id);
            }
        }
        for source in &self.subjects.sources {
            visit_source_ids(source, self.scope, &mut visit_met);
        }
        for id in &earlier {
            visit_met(id);
        }
        if !met_families.values().any(|&(_, mixed)| mixed) {
            return (PrintedAlternatives::default(), false);
        }
        // At least one shown family is mixed across alternatives: check whether NCBI's first-met
        // handle order proves the shown alternative. The request's query Bioseqs come to the scope
        // before its `-subject` Bioseqs, which `AddBioseq` adds one by one, each making the handles
        // of its ids in their order; LOSAT does not model the order of the queries' handles. Those
        // of the first archive's queries were made before all of these: they decide where they
        // have one alternative (rows `d75_emb2_5`, `d75_gb2_5`).
        let mut order: Vec<(HandleGroup, Vec<&ParsedSeqId>)> = vec![
            (HandleGroup::Unknown, earlier.iter().collect()),
            (
                HandleGroup::OneAlternative,
                self.first_queries
                    .iter()
                    .flat_map(|bioseq| bioseq.ids())
                    .collect(),
            ),
            (
                HandleGroup::Unknown,
                self.queries
                    .iter()
                    .filter(|query| query.bioseq().is_some())
                    .flat_map(QueryEntry::met_ids)
                    .collect(),
            ),
            (
                HandleGroup::InOrder,
                self.scope
                    .subjects
                    .iter()
                    .flat_map(|bioseq| bioseq.ids())
                    .collect(),
            ),
        ];
        if self.prefetched {
            let aligned = self
                .sets
                .iter()
                .flat_map(|set| &self.alignments[set.clone()])
                .filter_map(|&align| seq_align_id(align, 1).ok());
            order.push((HandleGroup::OneAlternative, aligned.collect()));
            let loaded = self.subjects.sources[..self.prefetched_subjects]
                .iter()
                .flat_map(|source| source_ids(source, self.scope));
            order.push((HandleGroup::OneAlternative, loaded.collect()));
        }
        if self.prefetched || !self.prefetches {
            let location = self
                .queries
                .first()
                .and_then(|query| query.location.as_ref());
            order.push((HandleGroup::OneAlternative, location.into_iter().collect()));
        }
        decide_mixed_alternatives(shown_families, &met_families, &order)
    }
}

/// The refusal of a form that the tabular formats do not write yet.
fn refused(what: &str) -> anyhow::Error {
    refused_in(super::refusals::TABULAR_FORMATS, what)
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:710-719
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2366-2372, 2394-2413
// NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:149-166
// NCBI reference (598d8ae6): c++/src/algo/blast/api/remote_blast.cpp:2076-2112
/// For each query of `ids` (its Seq-ids in NCBI's query vector and of its result,
/// [`QueryEntry::seq_ids`]), the query that NCBI's XML, XML2 and JSON reports show for its
/// result: the first of the whole
/// vector whose Seq-id matches the result's (`CSeq_id::Match`), whose identity and length the
/// report reads (the masks are the result's own): two locations of one sequence show the first's;
/// a query Bioseq whose id an earlier one's matches, as gb `AB000011` and `AB000011.1`, shows the
/// earlier; one whose first id is not its best id, the later query whose first id is; a query
/// without a result id its own.
/// `None` where no query's Seq-id matches the result's: NCBI's report takes no query there and NCBI
/// BLAST+ 2.17.0 crashes (`structured::shown_or_refused` refuses it). Each result compares the
/// queries that share a key with its Seq-id alone, the least first (`defline_set::MatchIndex`); a
/// result whose Seq-id is its query's own (the same id: a Bioseq whose first id is its best) is
/// not compared with its own query, which it matches (`compare`: each alternative's `Match` is
/// reflexive where the id has the values that its keys hash), so no query after its own comes
/// first: it is looked up as its query is added (`MatchIndex::add_first`, the id's keys hashed
/// once), the other results once every query is added.
pub(super) fn shown_of(ids: &[QueryIds<'_>]) -> Vec<Option<usize>> {
    let matches = |s: usize, id: &ParsedSeqId| {
        ids[s][0].is_some_and(|other| std::ptr::eq(other, id) || compare(other, id) == Sic::Yes)
    };
    let mut index = MatchIndex::with_capacity(ids.len());
    let mut shown = Vec::with_capacity(ids.len());
    let mut later = Vec::new();
    for (q, &[query_id, id]) in ids.iter().enumerate() {
        match (query_id, id) {
            (Some(query_id), Some(id)) if std::ptr::eq(query_id, id) => {
                shown.push(index.add_first(id, q, |s| matches(s, id)));
            }
            _ => {
                if let Some(query_id) = query_id {
                    index.add(query_id, q);
                }
                if id.is_some() {
                    later.push(q);
                }
                shown.push(Some(q));
            }
        }
    }
    for q in later {
        if let Some(id) = ids[q][1] {
            shown[q] = index.first(id, |s| matches(s, id));
        }
    }
    shown
}

/// The refusal of a form that the formats `format` (`refusals::TABULAR_FORMATS`,
/// `refusals::PAIRWISE_FORMATS`) do not write yet.
pub(super) fn refused_in(format: FormatsName, what: &str) -> anyhow::Error {
    Refusal::NotCovered {
        format,
        what: what.to_string(),
    }
    .into()
}

/// A stop of a Seq-align's read as the run's error.
fn read_stop(stop: ReadStop) -> anyhow::Error {
    match stop {
        ReadStop::Stop(stop) => super::archive::stop_error(stop),
        ReadStop::Unsupported(what) => refused(what),
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:183
// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:3549-3562
// NCBI reference (598d8ae6): c++/src/util/tables/raw_scoremat.c:121-166
/// `GetAsciiProteinMatrix` of the options' matrix name: `NCBISM_GetStandardMatrix` (`blosum` and
/// 45, 50, 62, 80 or 90; `pam` and 250, 30 or 70; a name that begins with `identity`; the case of
/// the prefixes ignored), none for a NULL or blank name and for every other one (the positives
/// are then the identities).
pub(super) fn formatter_matrix(name: Option<&[u8]>) -> Option<ScoringMatrix> {
    let name = name?;
    let lower = name.to_ascii_lowercase();
    let rest = |prefix: &[u8]| lower.starts_with(prefix).then(|| &name[prefix.len()..]);
    match lower.first()? {
        b'b' => match rest(b"blosum")? {
            b"45" => Some(ScoringMatrix::Blosum45),
            b"50" => Some(ScoringMatrix::Blosum50),
            b"62" => Some(ScoringMatrix::Blosum62),
            b"80" => Some(ScoringMatrix::Blosum80),
            b"90" => Some(ScoringMatrix::Blosum90),
            _ => None,
        },
        b'p' => match rest(b"pam")? {
            b"250" => Some(ScoringMatrix::Pam250),
            b"30" => Some(ScoringMatrix::Pam30),
            b"70" => Some(ScoringMatrix::Pam70),
            _ => None,
        },
        b'i' => lower
            .starts_with(b"identity")
            .then_some(ScoringMatrix::Identity),
        _ => None,
    }
}

/// The programs whose Seq-aligns the tabular formats write: those of one Dense-seg or Dense-diag
/// per HSP (blastn's tasks, blastp, PSI-BLAST, DELTA-BLAST, PHI-BLAST of a protein query,
/// RPS-BLAST) and the translated ones of Std-segs (BLASTX, TBLASTN, TBLASTX, RPSTBLASTN,
/// PSI-TBLASTN).
fn covered(program: EProgram) -> bool {
    matches!(
        program,
        EProgram::Blastn
            | EProgram::Megablast
            | EProgram::DiscMegablast
            | EProgram::Blastp
            | EProgram::PsiBlast
            | EProgram::DeltaBlast
            | EProgram::PhiBlastp
            | EProgram::RpsBlast
            | EProgram::Blastx
            | EProgram::Tblastn
            | EProgram::Tblastx
            | EProgram::RpsTblastn
            | EProgram::PsiTblastn
    )
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:233-234
// NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_options.c:526, 1621
// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_options_local_priv.hpp:556-559
/// The formatter's genetic codes (`GetQueryGeneticCode`, `GetDbGeneticCode`): the last setter of
/// each, else the factory's: `BLAST_GENETIC_CODE` (1) for the query; for the database 1 where the
/// program's subjects are translated (TBLASTN, TBLASTX, PSI-TBLASTN), else 0 (`SetProgram`
/// clears it).
pub(super) fn genetic_codes(options: &BuiltOptions) -> GeneticCodes {
    let last = |query: bool| {
        options
            .setters
            .iter()
            .rev()
            .find_map(|setter| match setter {
                Setter::QueryGeneticCode(code) if query => Some(*code),
                Setter::DbGeneticCode(code) if !query => Some(*code),
                _ => None,
            })
    };
    let translated_subjects = matches!(
        options.program,
        EProgram::Tblastn | EProgram::Tblastx | EProgram::PsiTblastn
    );
    GeneticCodes::new(
        last(true).unwrap_or(1),
        last(false).unwrap_or(i32::from(translated_subjects)),
    )
}

/// A sequence of NCBI's scope, the same for each id and location of it: that of a query
/// (`QueryEntry::scope_sequence`) and of a subject (`SubjectSource::sequence`), so that a query
/// location and a subject of one sequence are one.
#[derive(Clone, PartialEq, Eq, PartialOrd, Ord, Hash)]
enum ScopeSequence {
    /// A Bioseq of the request (a query Bioseq, a `-subject` Bioseq), by its place
    /// (`Bioseq::place`).
    Bioseq(usize),
    /// A database sequence: its ordinal id and the index of its Bioseq's definition line
    /// (`ParsedSubject::bioseq_line`; 0 for a header without parsed Seq-ids): loads by ids of
    /// other lines make other Bioseqs (the data loader's blob id is the OID and the id asked
    /// for).
    Database { ordinal: u32, line: usize },
    /// A query location's Seq-id that no place holds and NCBI asks no server for
    /// (`asks_no_server`), by the key of NCBI's Seq-id handle ([`FoundKey`]).
    Unresolved(FoundKey),
}

/// Where a query's letters are: its Bioseq in the request, or for a query given as a location
/// the database sequence (its ordinal id) that the scope's loader of the database gives for its
/// Seq-id (the queries' own scope has no loader, blast_formatter.cpp:197).
#[derive(Clone, Copy)]
enum QuerySequence<'r> {
    Bioseq(Bioseq<'r>),
    Database(u32),
    /// A query location of a Seq-id that neither the database nor the `-subject` Bioseqs hold and
    /// that the scope's last loader, GenBank's, asks NCBI's servers not for (`asks_no_server`): it
    /// gives no Bioseq.
    Unresolved,
}

/// A query's letters as the rows read them (`QueryEntry::letters`).
pub(super) enum QueryLetters<'r> {
    /// A query Bioseq of the request.
    Bioseq(Bioseq<'r>),
    /// The letters of a query location's database sequence whole (IUPAC, or the protein's FASTA
    /// letters).
    Database(Vec<u8>),
}

/// One query of the request as the rows show it: its Bioseq, or the database's Bioseq of a query
/// given as a location (`located_query`).
#[derive(Clone)]
pub(super) struct QueryEntry<'r> {
    sequence: QuerySequence<'r>,
    /// The ids of a database query's Bioseq (its definition line's, `GetId()`), by which the rows'
    /// query ids find it; empty for a query Bioseq of the request (its own ids).
    located_ids: Vec<ParsedSeqId>,
    /// `SetQueryId`: the ids after `s_ReplaceLocalId`, whose tabular ids and GI the rows print
    /// (`shown_ids`): of a query Bioseq of the request made at their first read, so a scope that
    /// only finds the request's Bioseqs makes none (`archived_request_subjects`).
    ids: OnceLock<BelievedIds>,
    /// The formatter's `-parse_deflines`, of which `shown_ids` makes a query Bioseq's ids.
    believe: bool,
    pub(super) length: i64,
    /// Whether the query is a nucleotide sequence (`bioseq_protein` false).
    pub(super) nucleotide: bool,
    /// Whether a query Bioseq's `Seq-inst.mol` is `aa` (`found_protein`), read once with
    /// `nucleotide` (`QueryEntry::new`); false for a query that is no Bioseq of the request.
    bioseq_aa: bool,
    /// outfmt 7's `# Query:` text before its spaces are cut (`x_AcknowledgeBlastSequence`), the
    /// pairwise report's `Query=` text (`title`): of a query Bioseq of the request made at its
    /// first read, so a scope that only finds the request's Bioseqs makes none.
    title: OnceLock<Vec<u8>>,
    /// The header of a query location's database sequence as the data loader reads it for the
    /// location's Seq-id, whose load each query block makes (`Subjects::load_query`).
    loaded: Option<std::sync::Arc<ParsedSubject>>,
    /// The Seq-id of a query given as a location, whose lookup at its block's load gives the
    /// block's query (`QueryLookups::block_query`); `None` for a query Bioseq and a row's query.
    location: Option<ParsedSeqId>,
    /// Whether the query is a Bioseq of the request's queries (`QueryEntry::new`, never given as
    /// a location), whose result's id is its best id (`QueryEntry::seq_ids`).
    request_bioseq: bool,
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:474-504
// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:4934-4942
/// `s_ReplaceLocalId` of each id of a Bioseq whose first title is `title`: a local id becomes the
/// first word of `GetTitle` (the titles, each followed by a space: the first title's first word,
/// empty where the first title is empty or begins with a space) unless that is empty or
/// `parse_local` is set, where it is its own text.
fn replaced_ids<'i>(
    ids: impl IntoIterator<Item = &'i ParsedSeqId>,
    title: &[u8],
    parse_local: bool,
) -> Vec<ParsedSeqId> {
    let word = crate::report::defline::first_word(title);
    ids.into_iter()
        .map(|id| match id {
            ParsedSeqId::Local(local) => {
                let token = if word.is_empty() || parse_local {
                    match local {
                        ObjectId::Str(text) => text.clone(),
                        ObjectId::Id(n) => n.to_string().into_bytes(),
                    }
                } else {
                    word.to_vec()
                };
                ParsedSeqId::Local(ObjectId::Str(token))
            }
            other => other.clone(),
        })
        .collect()
}

impl<'r> QueryEntry<'r> {
    /// Whether the query is a nucleotide sequence.
    pub(super) fn nucleotide(&self) -> bool {
        self.nucleotide
    }

    // NCBI reference (598d8ae6): c++/include/objmgr/bioseq_handle.hpp:860-863
    // NCBI reference (598d8ae6): c++/include/objects/seq/Seq_inst.hpp:97-100
    /// Whether the Bioseq that NCBI's scope finds for the query is a protein (`IsProtein`: its
    /// molecule is `aa`), the one owner of the query's molecule in the rows that read it
    /// (`CAlnMixSeq::m_IsAA`, as a query row and as a subject, `SubjectSource::found_protein`):
    /// a query Bioseq's `Seq-inst.mol`, so not one of `other` or none, whose letters read as a
    /// nucleotide sequence's though `nucleotide` is false; else the sequence's kind (a location's
    /// database sequence has the database's type, which can be of another kind than the program's
    /// query, line RG item X7-3).
    pub(super) fn found_protein(&self) -> bool {
        match self.sequence {
            QuerySequence::Bioseq(_) => self.bioseq_aa,
            QuerySequence::Database(_) | QuerySequence::Unresolved => !self.nucleotide,
        }
    }

    /// The query Bioseq `bioseq` (at least one id, `check_queries`) of a formatter whose
    /// `-parse_deflines` is `believe`, with its `# Query:` text (`acknowledged_title`), its
    /// length (`inst.length`, 0 where unset) and its residue type (`bioseq_protein`).
    pub(super) fn new(bioseq: Bioseq<'r>, believe: bool) -> Self {
        let molecule = bioseq.molecule();
        QueryEntry {
            length: bioseq.length().unwrap_or(0),
            nucleotide: !molecule_protein(molecule),
            bioseq_aa: molecule_aa(molecule),
            ..Self::in_scope(bioseq, believe)
        }
    }

    /// The query Bioseq `bioseq` of [`new`](Self::new) as a scope that only finds the request's
    /// Bioseqs holds it (`archived_request_subjects`), which reads neither its length nor its
    /// residue type: those are not read from the Bioseq (`length` 0, `nucleotide` and `bioseq_aa`
    /// false). Its ids and title are [`new`](Self::new)'s.
    fn in_scope(bioseq: Bioseq<'r>, believe: bool) -> Self {
        QueryEntry {
            sequence: QuerySequence::Bioseq(bioseq),
            located_ids: Vec::new(),
            ids: OnceLock::new(),
            believe,
            length: 0,
            nucleotide: false,
            bioseq_aa: false,
            title: OnceLock::new(),
            loaded: None,
            location: None,
            request_bioseq: true,
        }
    }

    /// The query's ids after `s_ReplaceLocalId` (`SetQueryId`, `ids`): a query Bioseq's of its
    /// ids and first title, made at the first read.
    fn shown_ids(&self) -> &BelievedIds {
        self.ids.get_or_init(|| match self.sequence {
            QuerySequence::Bioseq(bioseq) => BelievedIds::of_bioseq(
                replaced_ids(
                    bioseq.ids(),
                    bioseq.title().unwrap_or_default(),
                    self.believe,
                ),
                SeqLocStrand::Unknown,
            ),
            QuerySequence::Database(_) | QuerySequence::Unresolved => {
                unreachable!("a database or unresolved query's ids are made with it")
            }
        })
    }

    /// outfmt 7's `# Query:` text before its spaces are cut, the pairwise report's `Query=` text
    /// (`acknowledged_title`): a query Bioseq's made at the first read.
    pub(super) fn title(&self) -> &[u8] {
        self.title.get_or_init(|| match self.sequence {
            QuerySequence::Bioseq(bioseq) => acknowledged_title(bioseq, self.believe),
            QuerySequence::Database(_) | QuerySequence::Unresolved => {
                unreachable!("a database or unresolved query's title is made with it")
            }
        })
    }

    /// The query of the location of the Seq-id `id` whose sequence is this one.
    fn at_location(mut self, id: &ParsedSeqId) -> Self {
        self.location = Some(id.clone());
        self.request_bioseq = false;
        self
    }

    /// The Seq-id of a query given as a location (`None` for a query Bioseq and a row's query).
    pub(super) fn location(&self) -> Option<&ParsedSeqId> {
        self.location.as_ref()
    }

    /// The query of a later object of one XML2/JSON scope whose Seq-id this query location's
    /// lookup resolved (`structured::ScopeIds::obj1_located`): the scope gives the handle that it
    /// kept, so the query is this sequence, not a location whose block loads it again.
    pub(super) fn kept(&self) -> Self {
        QueryEntry {
            location: None,
            ..self.clone()
        }
    }

    /// The query's Bioseq in the request (`None` for a query given as a location).
    pub(super) fn bioseq(&self) -> Option<Bioseq<'r>> {
        match self.sequence {
            QuerySequence::Bioseq(bioseq) => Some(bioseq),
            QuerySequence::Database(_) | QuerySequence::Unresolved => None,
        }
    }

    /// Where the rows read the query's letters: its Bioseq of the request (which the caller
    /// reads, whole or through its sequence map), or the letters of a query location's database
    /// sequence whole, read here (`database_letters`); `None` for a location that no place holds
    /// or without the database `db`.
    pub(super) fn letters(
        &self,
        db: Option<&SeqDb>,
    ) -> Option<std::result::Result<QueryLetters<'r>, crate::seqdb::SeqDbError>> {
        match (self.sequence, db) {
            (QuerySequence::Bioseq(bioseq), _) => Some(Ok(QueryLetters::Bioseq(bioseq))),
            (QuerySequence::Database(ordinal), Some(db)) => {
                Some(database_letters(db, ordinal).map(QueryLetters::Database))
            }
            _ => None,
        }
    }

    /// The database sequence of a query given as a location (its ordinal id) and the header that
    /// the loader reads for the location's Seq-id; `None` for a query Bioseq.
    pub(super) fn database_sequence(&self) -> Option<(u32, &ParsedSubject)> {
        match (self.sequence, &self.loaded) {
            (QuerySequence::Database(ordinal), Some(subject)) => Some((ordinal, subject)),
            _ => None,
        }
    }

    // NCBI reference (598d8ae6): c++/src/objmgr/util/seq_loc_util.cpp:71-85
    // NCBI reference (598d8ae6): c++/src/objtools/data_loaders/genbank/gbnative.cpp:783-788
    /// The query location of the Seq-id `id` that neither the database nor the `-subject` Bioseqs
    /// hold and NCBI asks no server for (`QuerySequence::Unresolved`), of a formatter of the
    /// database `database` whose `-parse_deflines` is `believe`: found by its rows' query ids as
    /// `id`, its length `GetLength`'s of an id without a Bioseq (`GetSequenceLength` gives
    /// `kInvalidSeqPos`), its residue type the scope's for an id that nothing holds
    /// (`unheld_id_nucleotide`).
    fn unresolved(id: &ParsedSeqId, believe: bool, database: Option<&SeqDb>) -> Self {
        let ids = std::slice::from_ref(id);
        QueryEntry {
            sequence: QuerySequence::Unresolved,
            located_ids: ids.to_vec(),
            ids: OnceLock::from(BelievedIds::of_bioseq(
                replaced_ids(ids, b"", believe),
                SeqLocStrand::Unknown,
            )),
            believe,
            length: i64::from(u32::MAX),
            nucleotide: unheld_id_nucleotide(database),
            bioseq_aa: false,
            title: OnceLock::from(acknowledged_text(ids, [], believe)),
            loaded: None,
            location: Some(id.clone()),
            request_bioseq: false,
        }
    }

    /// The ids of a query given as a location: its database Bioseq's (its definition line's) or
    /// the Seq-id of a location that no place holds; empty for a query Bioseq of the request.
    pub(super) fn located_ids(&self) -> &[ParsedSeqId] {
        &self.located_ids
    }

    /// The ids of the Bioseq that NCBI's scope gives for the query: its Bioseq's in the request,
    /// the definition line's of its database sequence (`database_sequence`), or the Seq-id of a
    /// location that no place holds (`located_ids`).
    pub(super) fn scope_ids(&self) -> impl Iterator<Item = &ParsedSeqId> {
        let others = match (self.bioseq(), self.database_sequence()) {
            (Some(_), _) => &[][..],
            (None, Some((_, subject))) => &subject.bioseq_defline().ids[..],
            (None, None) => &self.located_ids[..],
        };
        self.bioseq()
            .into_iter()
            .flat_map(Bioseq::ids)
            .chain(others)
    }

    /// Whether NCBI's scope gives the query's Bioseq (not `QuerySequence::Unresolved`).
    pub(super) fn found(&self) -> bool {
        !matches!(self.sequence, QuerySequence::Unresolved)
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:710-719
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2366-2372, 2394-2413
    // NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:149-166
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/remote_blast.cpp:2076-2112
    /// The query's Seq-ids in NCBI's query vector (`GetQueryId`) and of its result
    /// (`CSearchResults::GetSeqId`): a location's Seq-id for both; a query Bioseq's
    /// [`request_bioseq_ids`](Self::request_bioseq_ids); none for a query that an earlier
    /// object's location resolved. The ids that the XML, XML2 and JSON reports show a query for
    /// ([`shown_of`]) and that `ScopeBioseqs::new` finds the query Bioseqs of.
    pub(super) fn seq_ids(&self) -> QueryIds<'_> {
        match (&self.location, self.sequence) {
            (Some(id), _) => [Some(id); 2],
            (None, QuerySequence::Bioseq(bioseq)) if self.request_bioseq => {
                Self::request_bioseq_ids(bioseq)
            }
            (None, _) => [None; 2],
        }
    }

    /// A query Bioseq of the request's ids in NCBI's query vector and of its result
    /// ([`seq_ids`](Self::seq_ids)): its first id and its best id.
    pub(super) fn request_bioseq_ids(bioseq: Bioseq<'_>) -> QueryIds<'_> {
        [bioseq.ids().next(), bioseq.best_id()]
    }

    /// The Seq-id of the query's result (`CSearchResults::GetSeqId`, [`seq_ids`](Self::seq_ids)).
    pub(super) fn result_id(&self) -> Option<&ParsedSeqId> {
        self.seq_ids()[1]
    }

    /// Whether NCBI's scope gives one sequence for this query and `other` (`scope_sequence`).
    pub(super) fn is_sequence_of(&self, other: &QueryEntry<'_>) -> bool {
        self.scope_sequence() == other.scope_sequence()
    }

    /// The sequence that NCBI's scope gives for the query, the same for two locations of one
    /// sequence (`ScopeBioseqs::new`): a Bioseq of the request by its place in the archive (a
    /// `-subject` Bioseq, whatever the location's interval), a database sequence by its ordinal
    /// id and the definition line of its Bioseq, and the Seq-id of a location that no place
    /// holds.
    fn scope_sequence(&self) -> ScopeSequence {
        match self.sequence {
            QuerySequence::Bioseq(bioseq) => ScopeSequence::Bioseq(bioseq.place()),
            QuerySequence::Database(ordinal) => ScopeSequence::Database {
                ordinal,
                line: self
                    .loaded
                    .as_ref()
                    .map_or(0, |subject| subject.bioseq_line()),
            },
            QuerySequence::Unresolved => ScopeSequence::Unresolved(
                FoundKey::of(&self.located_ids[0]).expect("a local or SRA Seq-id has a handle key"),
            ),
        }
    }

    /// The query's values that the rows print, of its ids (`ids`) or of `printed` where the run
    /// prints them under another alternative (`PrintedAlternatives`).
    fn query<'s>(&'s self, printed: Option<&'s BelievedIds>) -> TabularQuery<'s> {
        let ids = printed.unwrap_or_else(|| self.shown_ids());
        TabularQuery {
            id: &ids.tabular[0],
            accession: &ids.tabular[1],
            accession_version: &ids.tabular[2],
            gi: ids.gi,
            length: usize::try_from(self.length).unwrap_or(0),
            caught: false,
        }
    }

    /// The Seq-ids of the query that NCBI's scope makes handles of: its location's, its
    /// Bioseq's (the request's, or the database sequence's definition line), and those that
    /// `SetQueryId` prints.
    fn met_ids(&self) -> impl Iterator<Item = &ParsedSeqId> {
        self.location
            .iter()
            .chain(&self.located_ids)
            .chain(self.bioseq().into_iter().flat_map(Bioseq::ids))
            .chain(&self.shown_ids().ids)
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:629-664
// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:669-683
// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:713-740
/// outfmt 7's text of the Bioseq `bioseq` (`x_AcknowledgeBlastSequence`, `# Query:` and
/// `# Subject:`) before its spaces are cut, of a formatter whose `-parse_deflines` is `believe`:
/// `GetSeqIdString` (the id that `FindBestChoice` with `WorstRank` picks, by `GetBareId`, unless
/// it is local and the ids are not believed; `[BLAST] LONG_SEQID` is refused by every program), a
/// space and every title joined (`GetSeqDescrString`).
fn acknowledged_title(bioseq: Bioseq<'_>, believe: bool) -> Vec<u8> {
    acknowledged_text(bioseq.ids(), bioseq.titles(), believe)
}

/// `acknowledged_title` of a Bioseq of the ids `ids` and the titles `titles`.
fn acknowledged_text<'i>(
    ids: impl IntoIterator<Item = &'i ParsedSeqId>,
    titles: impl IntoIterator<Item = &'i [u8]>,
    believe: bool,
) -> Vec<u8> {
    let mut title = Vec::new();
    let best = crate::seqid::rank::find_best(ids, crate::seqid::rank::text_score);
    if let Some(id) = best {
        if !matches!(id, ParsedSeqId::Local(_)) || believe {
            crate::seqid::label::bare(id, &mut title);
        }
    }
    title.push(b' ');
    for each in titles {
        title.extend_from_slice(each);
    }
    title
}

// NCBI reference (598d8ae6): c++/src/objmgr/scope_info.cpp:865-882
// NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_tree.cpp:1444-1487
/// The `-subject` Bioseq or Bioseqs of `subjects` that NCBI's scope finds for `id`, whose own keys
/// are `own` ([`OwnKeys::of`], made once by the caller for its lookups of `id`; `ScopeIndex::finds`
/// of `index`, their `scope_index`, each key looked up once), in a lookup whose handles' unpacked
/// accessions are `blockers` (`ScopeBioseqs::with_blockers`: they hold those of every `-subject`
/// Bioseq's ids, which the scope holds from the start, `start_handles`): a Bioseq that holds `id`
/// itself (of several, `subject_holding_own_handle`; one that holds only another handle of its own
/// key is one of the weak matches below, archive of `gb|AB000013.1|LOCN` and `gb|AB000013|`: NCBI
/// BLAST+ 2.17.0 finds the first for `gb|AB000013|LOCN`; none where the one that its own key finds
/// holds only a handle that NCBI does not match to `id`'s, `own_key_joins_unlinked`: a patent's
/// `number` for its `app-number`); else those that `id` matches weakly by an id
/// that the exact rule of the pair takes (`relation::loaded_find`), and of several the one that
/// the scope takes among the handles found (`relation::weak_match_choice`: an accession without a
/// version finds its highest version, as the archive lists it, line DBID item s7wk-a11), a
/// handle's Bioseq taken as the first added of its holders (the add order; NCBI's pick follows its
/// heap: `subject_holding_own_handle`, an approved difference); several where that choice is not
/// sure. `made` keeps that answer for each id held by several (`OwnHandleFinds`), made once for
/// the lookups in `index`. A `pir` or `prf` accession alone
/// that packs, such as `pir|AB12|`, finds a Bioseq that holds that name alone (`gb||AB12`) where
/// no handle of the name's tree holds an unpacked accession of its prefix at the lookup (line
/// RG-F3 item WKF): NCBI's own archive carries such an id (its `-subject` run lists a record
/// `lcl|AB12|gb||AB12` in the place of a later `pir|AB12|`), and its blast_formatter finds that
/// Bioseq for `pir|AB12|` there, and not where the query is `gb|AB34|NAMEX` (probe of line DBID
/// item s7dl, `blastdb-ids-20261021/R/ad85/s7dl/m2/probe/`, n_s1 and c_s1q). Where the handles are
/// not known (`NameBlockers::Unknown`), refused ([`subject_unsure`]) where they decide whether a
/// handle is found (`LoadedFind::Unsure`, line RG-KB item 12i-c): of the one Bioseq that the keys
/// find, where none of its ids is surely found; of several, any such handle. blast_formatter's
/// lookups know the handles wherever a `-subject` Bioseq holds a name alone (`ScopeBioseqs`
/// keeps them for its trees), so they find or skip that Bioseq as NCBI does and never refuse it:
/// NCBI's own `-subject` archive of probe n_s1 is written (line RG-KB item 12i-d, decision
/// KB-12id-1); one that asks `Unknown` has no name alone among the `-subject` Bioseqs to find.
fn subject_finds(
    index: &ScopeIndex,
    subjects: &[Bioseq<'_>],
    made: &OwnHandleFinds,
    own: &OwnKeys,
    id: &ParsedSeqId,
    blockers: NameBlockers<'_>,
) -> std::result::Result<Option<Finds>, Cow<'static, str>> {
    let found = match index.finds_itself(own) {
        None => index.found_weakly(id, blockers),
        Some(Finds::Several) if made.locations => return Ok(Some(Finds::Several)),
        // Several Bioseqs hold the id's own key (`subject_holding_own_handle`).
        Some(Finds::Several) => {
            return Ok(subject_holding_own_handle(index, subjects, made, own, id));
        }
        Some(found @ Finds::One(at)) => {
            let holds = || subjects[at].ids().any(|held| one_handle(held, id));
            if own_key_joins_unlinked(id) {
                return Ok(holds().then_some(found));
            }
            // Only a text Seq-id with an accession has weak matches beside another handle of its
            // own key (`gb|X|` and `gb|X.1|NAME` for `gb|X|NAME`): NCBI's walk takes one of all.
            let alone = id.textseq().is_none_or(|text| text.accession.is_none())
                || subjects[at].ids().any(|held| held == id)
                || match index.found_weakly(id, blockers) {
                    None => true,
                    Some(Finds::One(other)) => other == at,
                    Some(Finds::Several) => false,
                }
                || holds();
            if alone {
                return Ok(Some(found));
            }
            Some(Finds::Several)
        }
    };
    if found.is_none() {
        return Ok(found);
    }
    let registered = || subjects.iter().flat_map(|bioseq| bioseq.ids());
    let finds = |id_held: &ParsedSeqId| {
        loaded_find(std::slice::from_ref(id_held), registered, id, blockers)
    };
    if let Some(Finds::One(at)) = found {
        let mut unsure = false;
        for id_held in subjects[at].ids() {
            match finds(id_held) {
                LoadedFind::Found => return Ok(found),
                LoadedFind::NotFound => {}
                LoadedFind::Unsure => unsure = true,
            }
        }
        return if unsure {
            Err(subject_unsure())
        } else {
            Ok(None)
        };
    }
    let mut held: Vec<(&ParsedSeqId, usize)> = Vec::new();
    for at in made.matched_holders(index, subjects, own, id, blockers) {
        let bioseq = subjects[at];
        for id_held in bioseq.ids() {
            match finds(id_held) {
                LoadedFind::Found => {}
                LoadedFind::NotFound => continue,
                LoadedFind::Unsure => return Err(subject_unsure()),
            }
            // A handle that several Bioseqs hold is taken as the first added one's, whether the
            // others are equal to it or not (the add order, `subject_holding_own_handle`); with
            // query locations several (`OwnHandleFinds::locations`).
            match held.iter().find(|&&(other, _)| one_handle(other, id_held)) {
                None => held.push((id_held, at)),
                Some(&(_, first))
                    if (made.locations
                        || (made.at_reads && has_another_handle(bioseq, id_held)))
                        && subjects[first].value().value != bioseq.value().value =>
                {
                    return Ok(Some(Finds::Several));
                }
                Some(_) => {}
            }
        }
    }
    if held.is_empty() {
        return Ok(None);
    }
    Ok(weak_match_choice(&held).map_or(found, |at| Some(Finds::One(at))))
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:229-246
// NCBI reference (598d8ae6): c++/src/objmgr/data_source.cpp:243-249, 1437-1468
// NCBI reference (598d8ae6): c++/src/objmgr/scope_info.cpp:865-938
// NCBI reference (598d8ae6): c++/src/objmgr/priority.cpp:155-166
// NCBI reference (598d8ae6): c++/include/objmgr/impl/tse_lock.hpp:162
/// The `-subject` Bioseq that LOSAT takes for `id`, whose own keys `own` ([`OwnKeys::of`])
/// several `-subject` Bioseqs hold ([`ScopeIndex::finds_itself`]; read in `index`'s holders of
/// those keys, [`ScopeIndex::own_holders`]): the first added of the Bioseqs that hold the id's own
/// handle, whether the others are equal to it or not and whatever the run looked up before. That
/// is the order of blast_formatter's adds, which `x_IsBetter` prefers ("we'll prefer the first
/// one added"), and NCBI BLAST+ 2.17.0's pick wherever the copies lie in memory in the order of
/// their adds (probe of line WQA-AR item D75: copies of one id that differ in the title or the
/// letters, in either order, three copies, and a later copy found first by an id of its own).
/// It is not NCBI's rule for every input: the formatter's scope takes the `-subject` scope by
/// `AddScope`, which copies its TSEs in the order of their addresses (`GetStaticBlobs`, a map by
/// `CTSE_Info*`), and the blob order follows that copy, so NCBI writes the copy that lies lower in
/// memory; on Linux that is the later copy for some pairs from the 65th `-subject` Bioseq on
/// (review 3 of PR #2182, H1: a block that the heap freed and gave again), and one later copy in
/// every place of an id of many such copies (review 4 of PR #2182, M-C: copy 57 of 800 and more
/// copies of one id after 200 `-subject` Bioseqs). LOSAT does not model the allocator: an approved
/// difference (`PD-LOSAT-NCBI-DEFECTS` exception #2182, Owner 2026-12-27).
/// `Several` where a Bioseq of the own key holds only another handle that the id
/// matches (`lcl id 5` and `lcl str "5"`, `gb|X.3|` and `gb|X.3|NAME`, a general tag in its two
/// forms): the `-subject` Bioseqs are a scope of their own that the formatter's scope takes by
/// `AddScope`, where every lookup of either form finds the Bioseq
/// that the run's first lookup of the two found (the same probe), and LOSAT does not model the
/// order of the run's lookups. A Bioseq of the own key that holds only a handle that NCBI does not
/// match to the id's (`own_key_joins_unlinked`: `patent number "7"` and `app-number "7"`, general
/// `tag id -5` and `str "-5"`) is passed over, and `None` where no other is left. The answer
/// depends on `index`, `subjects` and the id's handle alone, so it is made once for each handle
/// and kept in `made` for the other lookups of the id (review 4 of PR #2182, M-A: the places of
/// one id that many `-subject` copies hold); the walk stops at the first holder that gives
/// `Several` and takes the least holder, in any order of `own_holders`. `Several` also in a report
/// without the prefetch (`made.at_reads`) where a later copy holds another id, by which the run can
/// have found it first.
fn subject_holding_own_handle(
    index: &ScopeIndex,
    subjects: &[Bioseq<'_>],
    made: &OwnHandleFinds,
    own: &OwnKeys,
    id: &ParsedSeqId,
) -> Option<Finds> {
    let make = |handle: &[u8]| {
        let pass = own_key_joins_unlinked(id);
        let mut first: Option<usize> = None;
        // The last copy that another id finds.
        let mut by_another: Option<usize> = None;
        for at in index.own_holders(own) {
            if holds_handle(subjects[at], handle) {
                first = Some(first.map_or(at, |first| first.min(at)));
                if made.at_reads && has_another_handle(subjects[at], id) {
                    by_another = by_another.max(Some(at));
                }
            } else if !pass {
                return Some(Finds::Several);
            }
        }
        if by_another > first {
            return Some(Finds::Several);
        }
        first.map(Finds::One)
    };
    with_handle_key(id, |handle| made.get_or_make(handle, || make(handle)))
        .unwrap_or(Some(Finds::Several))
}

/// Whether `id` is a text Seq-id of an accession without a version.
fn bare_accession(id: &ParsedSeqId) -> bool {
    id.textseq()
        .is_some_and(|text| text.accession.is_some() && text.version.is_none())
}

/// Whether an id of `bioseq` has the handle `handle` (`mask_handle_key`'s bytes).
fn holds_handle(bioseq: Bioseq<'_>, handle: &[u8]) -> bool {
    bioseq.ids().any(|held| has_handle(held, handle))
}

/// Whether an id of `bioseq` has another handle than `id`.
fn has_another_handle(bioseq: Bioseq<'_>, id: &ParsedSeqId) -> bool {
    bioseq.ids().any(|held| !one_handle(held, id))
}

/// What [`subject_holding_own_handle`] gave for each id that several `-subject` Bioseqs of one
/// scope index hold, by its handle's bytes, which decide its own keys too (two handles of one own
/// key, such as `lcl id 5` and `lcl str "5"`, are kept apart): made for the lookups of one index
/// and its Bioseqs, which no lookup changes (`ScopeBioseqs::own_finds`, `located_queries`), so
/// that each id's holders are walked once however many places ask it.
#[derive(Default)]
pub(super) struct OwnHandleFinds {
    by_handle: RefCell<FxHashMap<Box<[u8]>, Option<Finds>>>,
    /// Whether NCBI's report looks its subjects up one by one at its reads, without the prefetch
    /// ([`prefetches`]): their order, which LOSAT does not model, decides which Bioseq an id
    /// finds. So the lookups go no further than an answer that no order changes: of the copies of
    /// an id, one that another id can find first is refused (`subject_holding_own_handle`), as is
    /// a Bioseq in two hits also where the report does not show both (`Subjects::in_two_hits`).
    /// A further id of a hit goes by the order of the reads (`Subjects::index_in_hit`).
    pub(super) at_reads: bool,
    /// Whether the request's queries are locations on its `-subject` Bioseqs: a query's Bioseq is
    /// then found as the hits' are, so that the order of all lookups decides which of the Bioseqs
    /// of one id each of them finds. LOSAT does not model it: such an id names several.
    pub(super) locations: bool,
    /// The `-subject` Bioseqs of each weak key, made where a lookup first asks for several
    /// (`matched_holders`).
    weak: OnceCell<WeakHolders>,
}

impl OwnHandleFinds {
    /// The `-subject` Bioseqs of `subjects` (`index`: their `scope_index`) that may hold an id
    /// that `id` finds, in their order: those of its own keys `own` and those that it matches
    /// weakly ([`ScopeIndex::own_holders`], [`ScopeIndex::weak_holders`]), with no look at the
    /// others. The own keys give none where they join handles that NCBI does not match
    /// (`own_key_joins_unlinked`).
    fn matched_holders(
        &self,
        index: &ScopeIndex,
        subjects: &[Bioseq<'_>],
        own: &OwnKeys,
        id: &ParsedSeqId,
        blockers: NameBlockers<'_>,
    ) -> Vec<usize> {
        let all = || {
            let subjects = subjects.iter().enumerate();
            let ids = subjects.flat_map(|(at, bioseq)| bioseq.ids().map(move |id| (at, id)));
            self.weak.get_or_init(|| WeakHolders::of(ids))
        };
        let mut holders = index.weak_holders(id, blockers, all);
        if !own_key_joins_unlinked(id) {
            holders.extend(index.own_holders(own));
            holders.sort_unstable();
            holders.dedup();
        }
        holders
    }

    /// The answer kept for `handle`, else `make`'s, kept.
    fn get_or_make(&self, handle: &[u8], make: impl FnOnce() -> Option<Finds>) -> Option<Finds> {
        let kept = self.by_handle.borrow().get(handle).copied();
        kept.unwrap_or_else(|| {
            let made = make();
            self.by_handle.borrow_mut().insert(handle.into(), made);
            made
        })
    }
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:150-166, 180-221
/// The `-subject` Bioseqs that NCBI's archive (`-outfmt 11`) writes in their places for a request
/// of query Bioseqs or a PSSM's query (`queries`, the request's `Queries::bioseqs` that the
/// archive's queries read; `ScopeBioseqs::archived_subjects`): the scope of the query Bioseqs that
/// blast_formatter adds (`AddBioseq`, as `object_queries` takes them) and of the `-subject`
/// Bioseqs `subjects` (`archive_subject_index`). The places ask no query's own find
/// (`ScopeBioseqs::bioseqs_found`), so the scope asks none (`with_query_ids`), and read no query's
/// length or residue type, so its queries have none (`QueryEntry::in_scope`). A place whose best
/// id shares no value with another id of the request (`SharedValues`) is its own Bioseq, as read,
/// since the scope finds no other; where no two ids share one, no scope is made.
pub(super) fn archived_request_subjects<'r>(
    inputs: &ScopeInputs<'_>,
    queries: &[Bioseq<'r>],
    subjects: Vec<Bioseq<'r>>,
) -> Result<Vec<Bioseq<'r>>> {
    let request = queries.iter().chain(&subjects);
    let shared = SharedValues::of(request.flat_map(|bioseq| bioseq.ids()));
    if shared.is_empty() {
        return Ok(subjects);
    }
    let entries: Vec<QueryEntry<'r>> = queries
        .iter()
        .map(|&bioseq| QueryEntry::in_scope(bioseq, inputs.believe))
        .collect();
    let (subject_ids, best) = archive_subject_index(&subjects, &shared);
    // No lookup of a place takes a database load.
    ScopeBioseqs::with_query_ids(
        &entries,
        &subjects,
        subject_ids,
        inputs.loaders,
        false,
        |_| [None; 2],
    )
    .archived_subjects(best, inputs.format)
}

/// Each `-subject` Bioseq's best id (`Bioseq::best_id`; none where it shares no value,
/// `SharedValues`) with its own keys where the Bioseq's scope index made them
/// (`archive_subject_index`), for its lookup in `archived_subjects`.
pub(super) type BestIds<'b> = Vec<(Option<&'b ParsedSeqId>, Option<OwnKeys>)>;

/// The scope index of those `-subject` Bioseqs `subjects` of an archive's search that hold an id
/// of the values `shared` (`scope_index_of`: no lookup of a place finds another) and each Bioseq's
/// best id (`BestIds`), for the lookups of its places (`archived_subjects`) with query Bioseqs
/// (`archived_request_subjects`). The own keys of a best id are those that the index made for it,
/// else made at its lookup (a best id other than the first of a Bioseq that the index does not
/// add, `ScopeIndex::add_first_unless_repeated`).
pub(super) fn archive_subject_index<'b>(
    subjects: &[Bioseq<'b>],
    shared: &SharedValues,
) -> (ScopeIndex, BestIds<'b>) {
    let mut best: BestIds<'b> = subjects
        .iter()
        .map(|bioseq| (bioseq.best_id().filter(|id| shared.repeat(id)), None))
        .collect();
    let takes = |bioseq: Bioseq<'_>| bioseq.ids().any(|id| shared.repeat(id));
    let index = scope_index_of(subjects, takes, |at, id, own| {
        let (best_id, kept) = &mut best[at];
        if best_id.is_some_and(|best_id| std::ptr::eq(best_id, id)) {
            *kept = Some(*own);
        }
    });
    (index, best)
}

/// LOSAT's words for a `-subject` Bioseq that NCBI's scope finds for a Seq-id or not by the other
/// handles of the run ([`subject_finds`], `seqid::relation::UNSURE_FIND`).
fn subject_unsure() -> Cow<'static, str> {
    Cow::Owned(format!("a Seq-id and a -subject sequence {UNSURE_FIND}"))
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:150-166, 202-219
/// The unpacked accessions of the handles that NCBI's process holds before the object's lookups
/// (`ScopeBioseqs::handles`): of the query Bioseqs' ids (`AddBioseq`), the query locations' ids
/// and the `-subject` Bioseqs' ids (line RG-F3 item WKF, probes A2sL, A2qL, G1L, K1L), and those
/// that the BLAST database loaders keep from the archive's earlier objects (`loaders`,
/// `LoaderRun::earlier_unpacked`): of the trees `trees` alone, as every later note
/// (`UnpackedAccessions::in_trees`).
fn start_handles(
    queries: &[QueryEntry<'_>],
    subjects: &[Bioseq<'_>],
    loaders: &LoaderRun,
    trees: u32,
) -> UnpackedAccessions {
    let mut held = loaders.earlier_unpacked(trees);
    for query in queries {
        if let Some(bioseq) = query.bioseq() {
            held.extend(bioseq.ids().filter_map(unpacked_accession));
        }
        held.extend(query.located_ids.iter().filter_map(unpacked_accession));
    }
    for bioseq in subjects {
        held.extend(bioseq.ids().filter_map(unpacked_accession));
    }
    UnpackedAccessions::in_trees(trees, held)
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:291, 359
// NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_mapper.cpp:186-210
/// Whether a lookup of an object can take a database load by a name alone, so that the handles
/// of the run decide it (`ScopeBioseqs::new`'s `load_names`): a database is read (`database`)
/// and an id that the object looks up there is a `pir` or `prf` accession alone that packs
/// (`relation::asks_name_blockers`): a query location's (`queries`), or the query's or the
/// subject's id of a Seq-align of the sets `sets` of `alignments`. Such a lookup weak-matches
/// across every text tree of NCBI's one Seq-id mapper, each giving its name alone unless it holds
/// an unpacked accession of that prefix then (line RG-KB item 12i-d2). One test per id, and none
/// without a database. The Seq-aligns' ids are the object's: they are walked only where the
/// reader saw a `pir` or `prf` Seq-id in this object (`seq_ids`, `SeqIdsRead::pir_or_prf`: the fact
/// of this object alone, which the reader resets per object); a query location's ids are its
/// database sequence's (`database_query`), each tested, and a caller whose queries are no
/// locations gives none (`ScopeBioseqs::of_object`, `ObjectInputs::seq_loc_list`).
pub(super) fn load_names(
    database: bool,
    queries: &[QueryEntry<'_>],
    sets: &[std::ops::Range<usize>],
    alignments: &[V<'_>],
    seq_ids: SeqIdsRead,
) -> bool {
    database
        && (queries
            .iter()
            .flat_map(|query| &query.located_ids)
            .any(asks_name_blockers)
            || seq_ids.pir_or_prf()
                && sets
                    .iter()
                    .flat_map(|set| iter_set(&alignments[set.clone()], false))
                    .any(|align| (0..2).any(|row| align.seq_id(row).is_ok_and(asks_name_blockers))))
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:231-246
/// The scope index (`id_scope::ScopeIndex`) of the ids of the `-subject` Bioseqs `subjects`, by
/// position, which NCBI's blast_formatter adds to its scope one by one: a Bioseq equal to an
/// earlier one that the scope finds for its first id adds none
/// (`ScopeIndex::add_first_unless_repeated`), as the copy of an earlier record that NCBI's archive
/// lists in the place of a record whose id finds it (`report::db_subject::archive_listed`, line
/// DBID item s7wk-a11); any other two Bioseqs of one
/// id are both added, and LOSAT takes the first added of them that holds the id's own handle
/// (`subject_holding_own_handle`: the add order; NCBI's scope takes the copy that lies lower in
/// memory, an approved difference). The adds keep the Bioseqs of each own key that several hold
/// (`ScopeIndex::add_bioseq_keys`) for that lookup.
/// Each id's own keys are made once, for the test and the add, and given to `keep` with the
/// position of its Bioseq: the first id of every Bioseq and every id of a Bioseq that the index
/// adds. A caller that looks up some of those ids after the index is made
/// (`archive_subject_index`) keeps their keys and makes none again; the others keep none
/// (`|_, _, _| {}`). An object's caller makes it once where it takes the `-subject` Bioseqs and
/// hands it to each of their lookups: its query locations' (`located_queries`) and its scope's
/// (`ScopeBioseqs::new`).
pub(super) fn scope_index(
    subjects: &[Bioseq<'_>],
    keep: impl FnMut(usize, &ParsedSeqId, &OwnKeys),
) -> ScopeIndex {
    scope_index_of(subjects, |_| true, keep)
}

/// `scope_index` of the Bioseqs of `subjects` that `takes` takes, by their positions in
/// `subjects`.
fn scope_index_of(
    subjects: &[Bioseq<'_>],
    takes: impl Fn(Bioseq<'_>) -> bool,
    mut keep: impl FnMut(usize, &ParsedSeqId, &OwnKeys),
) -> ScopeIndex {
    let mut index = ScopeIndex::default();
    for (at, &bioseq) in subjects.iter().enumerate() {
        if !takes(bioseq) {
            continue;
        }
        let mut ids = bioseq.ids();
        let Some(first) = ids.next() else {
            continue;
        };
        let first_own = OwnKeys::of(first);
        keep(at, first, &first_own);
        let equal = |earlier: usize| subjects[earlier].value().value == bioseq.value().value;
        if index
            .add_first_unless_repeated(at, &first_own, first, equal)
            .is_none()
        {
            for id in ids {
                let own = OwnKeys::of(id);
                keep(at, id, &own);
                index.add_bioseq_keys(at, own.keys(), id);
            }
        }
    }
    index
}

/// The request's Bioseqs as NCBI's scope finds them by id (`id_scope::ScopeIndex::finds`: a
/// Bioseq of the id itself, else one that the id matches weakly; a versioned text Seq-id finds no
/// Bioseq of that accession without its version): the queries' scope, which blast_formatter adds
/// before the database's loader and the `-subject` Bioseqs' scope (at
/// `kSubjectsDataLoaderPriority`), so that a query Bioseq is found first.
pub(super) struct ScopeBioseqs<'b, 'r> {
    pub(super) queries: &'b [QueryEntry<'r>],
    /// The ids of the queries that are Bioseqs of the request (a query Bioseq, or the `-subject`
    /// Bioseq of a query location), each at the index of the first query of its sequence; a query
    /// Bioseq equal to an earlier one adds none (`add_query_bioseq`).
    pub(super) query_ids: ScopeIndex,
    /// The ids by which a row's query id finds a non-Bioseq query (the database Bioseq's of a
    /// query location that the database holds, and the Seq-id of a location that no place holds,
    /// `QueryEntry::unresolved`), at the index of the first query of its sequence. Query Bioseqs
    /// are indexed in `query_ids` alone (every caller checks `query_ids` first).
    row_ids: ScopeIndex,
    /// The first query of each located sequence (`QueryEntry::scope_sequence`, populated only for
    /// `SeqLocList` queries; `BioseqSet` queries have distinct `Bioseq::place()` values and are
    /// never looked up by database sequence).
    query_of: FxHashMap<ScopeSequence, usize>,
    pub(super) subjects: &'b [Bioseq<'r>],
    pub(super) subject_ids: ScopeIndex,
    /// The handles of the query Bioseqs' text ids, made by the first lookup whose keys find
    /// several of them (`queries_holding`).
    added_handles: OnceCell<AddedHandles>,
    /// The unpacked accessions of the handles that NCBI's process holds so far
    /// (`UnpackedAccessions`), which decide a `pir` or `prf` accession's match to a name alone
    /// (`relation::NameBlockers`): kept only where a data source here holds a name alone, the
    /// only ids that match can find, and of those ids' trees alone
    /// (`ScopeIndex::only_name_trees`), and of every text tree where a lookup can take a
    /// database load's name alone ([`load_names`]); `None` elsewhere (a lookup there takes no
    /// borrow).
    handles: Option<RefCell<UnpackedAccessions>>,
    /// The answers of the lookups of `subject_ids` for an id that several `-subject` Bioseqs hold
    /// (`subject_finds`), each made once.
    pub(super) own_finds: OwnHandleFinds,
    /// For each query Bioseq of the request, the query Bioseq that the scope finds for its
    /// Seq-id in NCBI's query vector and for its result's (`QueryEntry::seq_ids`:
    /// `query_bioseq_of`), [`NO_BIOSEQ`] where none or several do and for a query location:
    /// asked once with the keys that the adds made (`with_query_ids`), for
    /// `shown_bioseq` and `QueryLookups::block_query_found`.
    bioseqs_found: Vec<[u32; 2]>,
    /// The binary definition lines that the walks of the Bioseqs' descriptors found so far
    /// (`Self::deflines_field`).
    deflines_held: RefCell<DeflinesHeld<'r>>,
}

/// The data of a Bioseq's binary definition lines, or why LOSAT refuses its descriptors
/// (`request_deflines_field`).
pub(super) type DeflinesField<'r> = std::result::Result<
    &'r crate::report::serial::asn_types::Value,
    crate::writedb::deflines::RequestDeflinesError,
>;

/// What the walks of the descriptors of a scope's Bioseqs for binary definition lines found
/// (`ScopeBioseqs::deflines_field`): each Bioseq's are walked at the first ask for it, and no
/// others.
#[derive(Debug, Default)]
struct DeflinesHeld<'r> {
    /// For each Bioseq of the scope, the queries' before the `-subject` ones, [`Self::NOT_ASKED`],
    /// [`Self::HOLDS_NONE`], or the index in `found` of what its walk found, plus
    /// [`Self::FOUND`]; empty before the first ask.
    asked: Vec<u32>,
    found: Vec<DeflinesField<'r>>,
}

impl DeflinesHeld<'_> {
    const NOT_ASKED: u32 = 0;
    const HOLDS_NONE: u32 = 1;
    const FOUND: u32 = 2;
}

/// [`ScopeBioseqs::bioseqs_found`] where the scope finds no one query Bioseq.
const NO_BIOSEQ: u32 = u32::MAX;

/// A query's Seq-ids in NCBI's query vector and of its result (`QueryEntry::seq_ids`).
pub(super) type QueryIds<'q> = [Option<&'q ParsedSeqId>; 2];

/// A query Bioseq's ids in NCBI's query vector and its result's (`QueryEntry::seq_ids`), each
/// with its own keys, as `ScopeBioseqs::with_query_ids` asks them once.
type AskedIds<'q> = [Option<(&'q ParsedSeqId, OwnKeys)>; 2];

impl<'r> ScopeBioseqs<'_, 'r> {
    /// The binary definition lines of the request Bioseq of `source` (a query's or a `-subject`
    /// Bioseq), or why LOSAT refuses its descriptors: `None` where it holds none; a database
    /// sequence and a hit without a Bioseq are not request Bioseqs. The one walk of the
    /// Bioseq's descriptors by NCBI's rule (`request_deflines_field`), made at the first ask for
    /// this Bioseq and kept: a report walks those of the subjects that it reads, each once. A
    /// refusal is kept as what the walk found and raised by the reader that asks for the lines.
    pub(super) fn deflines_field(&self, source: &SubjectSource) -> Option<DeflinesField<'r>> {
        let queries = self.queries.len();
        let place = match *source {
            SubjectSource::Query(at) => at,
            SubjectSource::Bioseq(at) => queries + at,
            SubjectSource::Database { .. } | SubjectSource::NoBioseq(_) => return None,
        };
        let mut held = self.deflines_held.borrow_mut();
        match held.asked.get(place).copied() {
            None | Some(DeflinesHeld::NOT_ASKED) => {}
            Some(DeflinesHeld::HOLDS_NONE) => return None,
            Some(found) => return Some(held.found[(found - DeflinesHeld::FOUND) as usize]),
        }
        let bioseq = match place.checked_sub(queries) {
            Some(at) => Some(self.subjects[at]),
            None => self.queries[place].bioseq(),
        };
        let field = bioseq.and_then(|bioseq| {
            crate::writedb::deflines::request_deflines_field(bioseq.value().value)
        });
        let answer = match field {
            None => DeflinesHeld::HOLDS_NONE,
            Some(field) => {
                let at = u32::try_from(held.found.len()).expect("a Bioseq index of u32 sources");
                held.found.push(field);
                at + DeflinesHeld::FOUND
            }
        };
        if held.asked.is_empty() {
            held.asked = vec![DeflinesHeld::NOT_ASKED; queries + self.subjects.len()];
        }
        held.asked[place] = answer;
        field
    }

    // NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:150-166, 211-219
    /// Adds the query Bioseq `bioseq` of the query `at` of `queries` to `query_ids`
    /// (`scope_index`), as NCBI's blast_formatter adds the request's query Bioseqs to its scope one
    /// by one (`AddBioseq`): a Bioseq equal to the one that the scope finds for its first id (a
    /// query record repeated exactly, which the search reads as the earlier record, line DBID
    /// item U1d: `query_batch::QueryScope::add`) adds no ids, so the scope finds the earlier Bioseq
    /// for both, whose names and letters are its own; of any other two Bioseqs of one id the scope
    /// finds the first added (`queries_holding`).
    /// Each id's own keys are made once, for the lookup and the add. Returns the query's ids in
    /// NCBI's query vector and its result's (`ids`, `QueryEntry::seq_ids`; none for a query
    /// location) with their own keys, for their lookups after the adds (`with_query_ids`): the keys that
    /// the add made, or made here for an id that a repeated Bioseq does not add (64 bytes per
    /// query on a 64-bit target, freed when `with_query_ids` returns).
    fn add_query_bioseq<'q>(
        query_ids: &mut ScopeIndex,
        queries: &'q [QueryEntry<'r>],
        at: usize,
        bioseq: Bioseq<'r>,
        ids: QueryIds<'q>,
    ) -> AskedIds<'q> {
        let asked = if queries[at].location.is_none() {
            ids
        } else {
            [None; 2]
        };
        let mut made: [Option<OwnKeys>; 2] = [None; 2];
        let mut keep = |id: &ParsedSeqId, own: OwnKeys| {
            for (asked, made) in asked.iter().zip(&mut made) {
                if asked.is_some_and(|asked| std::ptr::eq(asked, id)) {
                    *made = Some(own);
                }
            }
        };
        let mut ids = bioseq.ids();
        if let Some(first) = ids.next() {
            let first_own = OwnKeys::of(first);
            keep(first, first_own);
            let equal = |earlier: usize| {
                queries[earlier]
                    .bioseq()
                    .is_some_and(|added| added.value().value == bioseq.value().value)
            };
            if query_ids
                .add_first_unless_repeated(at, &first_own, first, equal)
                .is_none()
            {
                for id in ids {
                    let own = OwnKeys::of(id);
                    keep(id, own);
                    query_ids.add_bioseq_keys(at, own.keys(), id);
                }
            }
        }
        // An asked id that no add made keys for (of a repeated Bioseq) makes its own.
        let [query_id, result_id] = asked;
        let [query_own, result_own] = made;
        [
            query_id.map(|id| (id, query_own.unwrap_or_else(|| OwnKeys::of(id)))),
            result_id.map(|id| (id, result_own.unwrap_or_else(|| OwnKeys::of(id)))),
        ]
    }

    // NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:202-210
    /// The scope of the queries `queries` and the `-subject` Bioseqs `subjects`. Two locations of
    /// a `seq-loc-list` that name one sequence (`QueryEntry::scope_sequence`: two intervals of
    /// one Seq-id, or two Seq-ids of one Bioseq) are one Bioseq of NCBI's scope, whose rows and
    /// letters are the same for each: their ids find the first of them. The handles start with
    /// those that the run's loaders `loaders` keep from the archive's earlier objects, and are
    /// kept in every text tree where a lookup can take a database load's name alone
    /// (`load_names`: [`load_names`]). `subject_ids` is the scope index of `subjects`
    /// (`scope_index`), which the caller made for the lookups of the object's query locations too
    /// (`located_queries`).
    pub(super) fn new<'b>(
        queries: &'b [QueryEntry<'r>],
        subjects: &'b [Bioseq<'r>],
        subject_ids: ScopeIndex,
        loaders: &LoaderRun,
        load_names: bool,
    ) -> ScopeBioseqs<'b, 'r> {
        Self::with_query_ids(queries, subjects, subject_ids, loaders, load_names, |at| {
            queries[at].seq_ids()
        })
    }

    /// [`new`](Self::new) for the object of `inputs`: with its loaders, and [`load_names`] of its
    /// database, its queries `queries` (`object_queries` of its request: their located ids only
    /// for a `seq-loc-list`, `ObjectInputs::seq_loc_list`; query Bioseqs have none, so that a
    /// query costs nothing there) and the Seq-aligns of its result sets `sets` of `alignments`.
    /// `subject_ids` as for `new`.
    pub(super) fn of_object<'b>(
        inputs: &ObjectInputs<'_>,
        queries: &'b [QueryEntry<'r>],
        subjects: &'b [Bioseq<'r>],
        subject_ids: ScopeIndex,
        sets: &[std::ops::Range<usize>],
        alignments: &[V<'_>],
    ) -> ScopeBioseqs<'b, 'r> {
        debug_assert!(
            inputs.seq_loc_list || queries.iter().all(|query| query.located_ids.is_empty()),
            "a query Bioseq of the request has no located ids"
        );
        let locations = if inputs.seq_loc_list { queries } else { &[] };
        let load_names = load_names(
            inputs.database.is_some(),
            locations,
            sets,
            alignments,
            inputs.seq_ids,
        );
        Self::new(queries, subjects, subject_ids, inputs.loaders, load_names)
    }

    /// [`new`](Self::new), where `ids` gives each query's `QueryEntry::seq_ids` (asked here once
    /// for each query, in order): a caller that asked them already hands those in, and one that
    /// reads them again (the XML, XML2 and JSON reports' `shown_of`) keeps them as they are asked.
    pub(super) fn with_query_ids<'b>(
        queries: &'b [QueryEntry<'r>],
        subjects: &'b [Bioseq<'r>],
        subject_ids: ScopeIndex,
        loaders: &LoaderRun,
        load_names: bool,
        mut ids: impl FnMut(usize) -> QueryIds<'b>,
    ) -> ScopeBioseqs<'b, 'r> {
        let mut query_ids = ScopeIndex::default();
        let mut row_ids = ScopeIndex::default();
        let mut query_of = FxHashMap::default();
        // Each query Bioseq's two ids that `bioseqs_found` asks, with the keys that the adds made.
        let mut asked: Vec<AskedIds<'_>> = vec![[None; 2]; queries.len()];
        let mut locations = false;
        for (at, query) in queries.iter().enumerate() {
            let query_seq_ids = ids(at);
            if query.location.is_some() {
                locations = !subjects.is_empty();
                let sequence = query.scope_sequence();
                if query_of.contains_key(&sequence) {
                    continue;
                }
                query_of.insert(sequence, at);
            }
            match query.bioseq() {
                Some(bioseq) => {
                    asked[at] =
                        Self::add_query_bioseq(&mut query_ids, queries, at, bioseq, query_seq_ids);
                }
                None => {
                    for id in &query.located_ids {
                        row_ids.add(at, id);
                    }
                }
            }
        }
        // A database load can hold a name alone in any text tree: where a lookup can take one
        // (`load_names`), every text tree's handles are kept from the start, as each lookup's
        // answer is that of the handles at its moment.
        let load_trees = if load_names {
            TEXT_TREES.iter().fold(0, |trees, &tree| trees | 1 << tree)
        } else {
            0
        };
        let trees = [&query_ids, &row_ids, &subject_ids]
            .iter()
            .fold(load_trees, |trees, index| trees | index.only_name_trees());
        let handles = (trees != 0).then(|| start_handles(queries, subjects, loaders, trees));
        let own_finds = OwnHandleFinds {
            locations,
            ..OwnHandleFinds::default()
        };
        let mut scope = ScopeBioseqs {
            queries,
            query_ids,
            row_ids,
            query_of,
            subjects,
            subject_ids,
            added_handles: OnceCell::new(),
            handles: handles.map(RefCell::new),
            own_finds,
            bioseqs_found: Vec::new(),
            deflines_held: RefCell::default(),
        };
        // After every add: what the scope finds for each query Bioseq's two ids asked above (none
        // for a query location or a query without its Bioseq in the request). No handle blocks
        // these finds (`NameBlockers::Unknown` at any moment): each id is one of the query
        // Bioseq's own, whose exact handle the query data source holds (the Bioseq, or an earlier
        // one equal to it), and `x_GetSeqMatch` takes the exact handle before any weak match
        // (`ScopeIndex::finds_added` keeps the first Bioseq of the id's own key, which holds that
        // handle, and where its keys find several, that handle's holder): the moment of NCBI's
        // lookup (after the prefetch) decides nothing here.
        let found = |asked: Option<(&ParsedSeqId, OwnKeys)>| {
            asked.map_or(NO_BIOSEQ, |(id, own)| {
                match scope.queries_holding_keys(&own, id, NameBlockers::Unknown) {
                    Some(Finds::One(at)) => u32::try_from(at).expect("a query index fits in u32"),
                    _ => NO_BIOSEQ,
                }
            })
        };
        let bioseqs_found = asked
            .into_iter()
            .map(|asked| match asked {
                // A Bioseq whose first id is its best id asks the one id once.
                [Some((query_id, _)), Some((result_id, _))]
                    if std::ptr::eq(query_id, result_id) =>
                {
                    [found(asked[0]); 2]
                }
                [query_id, result_id] => [found(query_id), found(result_id)],
            })
            .collect();
        scope.bioseqs_found = bioseqs_found;
        scope
    }

    // NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_mapper.cpp:186-215
    // NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_tree.cpp:1438-1489
    // NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:658-698
    /// Notes the handles of the ids `ids`, which NCBI's process makes from here on (a lookup, the
    /// prefetch's Seq-align ids, a load's definition lines): a lookup after them sees their
    /// unpacked accessions (`handles`; nothing where none is kept). Line RG-F3 item WKF: the
    /// handles at a lookup decide, not those of the whole archive (probes B7L, D1L and
    /// `PRE_FETCH_SEQS_LIMIT=0`).
    pub(super) fn note_handles<'i>(&self, ids: impl IntoIterator<Item = &'i ParsedSeqId>) {
        if let Some(held) = &self.handles {
            held.borrow_mut().add_ids(ids);
        }
    }

    // NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:336-343
    /// `note_handles` of a load of the database sequence `source`: the ids of every definition
    /// line of it, which the load registers (`RegisterIds`).
    pub(super) fn note_load(&self, source: &SubjectSource) {
        if self.handles.is_none() {
            return;
        }
        if let SubjectSource::Database {
            header: ReportedHeader::Parsed(subject),
            ..
        } = source
        {
            self.note_handles(subject.deflines().iter().flat_map(|line| line.ids.iter()));
        }
    }

    /// Whether the lookups see the handles at their moment (`handles`: a data source holds a name
    /// alone), so that the order of the lookups and the loads decides their answers.
    pub(super) fn keeps_handles(&self) -> bool {
        self.handles.is_some()
    }

    /// What the lookups know now of the handles' unpacked accessions (`handles`).
    fn with_blockers<T>(&self, f: impl FnOnce(NameBlockers<'_>) -> T) -> T {
        self.with_blockers_at(None, f)
    }

    /// `with_blockers` of a lookup at the moment `moment` (`handles_now` then; `None`: now).
    fn with_blockers_at<T>(&self, moment: Option<u32>, f: impl FnOnce(NameBlockers<'_>) -> T) -> T {
        match &self.handles {
            Some(held) => {
                let held = held.borrow();
                f(NameBlockers::Known(
                    &held,
                    moment.unwrap_or_else(|| held.now()),
                ))
            }
            None => f(NameBlockers::Unknown),
        }
    }

    /// The moment of the handles now (`UnpackedAccessions::now`; `None` where they are not kept):
    /// a later lookup at it sees the handles as they are now (`display_holding`).
    pub(super) fn handles_now(&self) -> Option<u32> {
        self.handles.as_ref().map(|held| held.borrow().now())
    }

    /// The query Bioseq or Bioseqs of the request (`query_ids`) that NCBI's scope finds for `id`
    /// (none for a query location that the database holds, which only the database's loader
    /// gives, or that no place holds), by the one rule of Bioseqs added one by one
    /// (`ScopeIndex::finds_added`: the first added of those that hold `id`'s own handle, else of
    /// the handles that `id` matches weakly the first added of the one that NCBI's walk takes,
    /// `seqid::relation::weak_match_choice`); several where that walk ends at two.
    pub(super) fn queries_holding(&self, id: &ParsedSeqId) -> Option<Finds> {
        self.queries_holding_at(id, None)
    }

    /// `queries_holding` of a lookup that sees the handles as they were at the moment `moment`
    /// (`handles_now` then; `None`: now).
    fn queries_holding_at(&self, id: &ParsedSeqId, moment: Option<u32>) -> Option<Finds> {
        self.with_blockers_at(moment, |blockers| {
            self.queries_holding_keys(&OwnKeys::of(id), id, blockers)
        })
    }

    /// `queries_holding` of `id`, whose own keys the caller made for its lookups of `id` in both
    /// data sources (`own`, [`OwnKeys::of`] of `id`: `subjects_holding` next).
    fn queries_holding_own(&self, own: &OwnKeys, id: &ParsedSeqId) -> Option<Finds> {
        self.with_blockers(|blockers| self.queries_holding_keys(own, id, blockers))
    }

    /// `queries_holding` of `id`, whose own keys the caller made (`own`, [`OwnKeys::of`] of
    /// `id`), with the handles' unpacked accessions `blockers` (`with_blockers_at`).
    fn queries_holding_keys(
        &self,
        own: &OwnKeys,
        id: &ParsedSeqId,
        blockers: NameBlockers<'_>,
    ) -> Option<Finds> {
        self.query_ids.finds_added(
            (own, id),
            blockers,
            &self.added_handles,
            || self.query_bioseq_ids(),
            |at| self.query_ids_of(at),
        )
    }

    /// The ids of the query Bioseq of the query `at` (none for a query location).
    fn query_ids_of(&self, at: usize) -> impl Iterator<Item = &'r ParsedSeqId> + '_ {
        self.queries[at].bioseq().into_iter().flat_map(Bioseq::ids)
    }

    /// The ids of the query Bioseqs of the request, each with its query, in the order of the
    /// queries: the ids that `query_ids` holds, and those of a query Bioseq or location equal to
    /// an earlier one's (`add_query_bioseq`, `new`), whose handles the earlier one holds first.
    fn query_bioseq_ids(&self) -> impl Iterator<Item = (usize, &'r ParsedSeqId)> + '_ {
        self.queries
            .iter()
            .enumerate()
            .filter_map(|(at, query)| Some((at, query.bioseq()?)))
            .flat_map(|(at, bioseq)| bioseq.ids().map(move |id| (at, id)))
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:432-433, 497-498, 853, 1588
    /// The query Bioseq or Bioseqs of the request that NCBI's scope finds for the display id of
    /// the database sequence `subject`: the description table looks its title up again by that id
    /// (a second `GetBioseqHandle`), and the scope finds a query before the database's sequence.
    /// `None` where no query has it or the display id's handle is the Seq-align id's (that lookup
    /// is the first one's: `queries_holding`). The same find as `queries_holding`, which becomes
    /// `Scope::find_display`. NCBI looks the display id up right after the load of the sequence
    /// for its description line (the loop over the lines loads each, then looks it up), so the lookup
    /// sees the handles as they were at `moment`: those after the sequence's first lookup and load
    /// (`Subjects::looked_at`), not those of later loads (probe D1L with `PRE_FETCH_SEQS_LIMIT=0`).
    pub(super) fn display_holding(
        &self,
        subject: &ParsedSubject,
        moment: Option<u32>,
    ) -> Option<Finds> {
        self.queries_holding_at(subject.display_other_id()?, moment)
    }

    // NCBI reference (598d8ae6): c++/src/objmgr/scope_info.cpp:865-882, 919-938
    /// The Bioseqs of the request that NCBI's scope chooses from for `name`, an id of one of them,
    /// the one that it finds first: the query Bioseq, whose data source it asks first (`Err`:
    /// [`SEVERAL_QUERIES`]), else the `-subject` Bioseqs of the name's handle that
    /// `loaded` takes, as they were added.
    fn request_bioseqs(
        &self,
        name: &ParsedSeqId,
        loaded: impl Fn(&ScopeSequence) -> bool,
    ) -> std::result::Result<Vec<BioseqKey>, &'static str> {
        let own = OwnKeys::of(name);
        match self.queries_holding_own(&own, name) {
            Some(Finds::One(query)) => return Ok(vec![BioseqKey::Query(query)]),
            Some(Finds::Several) => return Err(SEVERAL_QUERIES),
            None => {}
        }
        let mut holders = with_handle_key(name, |handle| {
            let holders = self.subject_ids.own_holders(&own).filter(|&at| {
                let bioseq = self.subjects[at];
                holds_handle(bioseq, handle) && loaded(&ScopeSequence::Bioseq(bioseq.place()))
            });
            holders.collect::<Vec<_>>()
        })
        .unwrap_or_default();
        holders.sort_unstable();
        Ok(holders.into_iter().map(BioseqKey::Subject).collect())
    }

    /// `display_holding` by the display id `display` itself; `or_later`: the lookup can also come
    /// after the moment, at one that LOSAT does not know. `None` where the handles made since the
    /// moment would then give another answer.
    pub(super) fn display_id_holding(
        &self,
        display: &ParsedSeqId,
        moment: Option<u32>,
        or_later: bool,
    ) -> Option<Option<Finds>> {
        let found = self.queries_holding_at(display, moment);
        (!or_later || found == self.queries_holding_at(display, None)).then_some(found)
    }

    /// The one query Bioseq of the request that NCBI's scope finds for `id` (`queries_holding`):
    /// the first added of those that hold it, an earlier one equal to it where it repeats one
    /// (`add_query_bioseq`); `None` where none or several (`ScopeIndex::finds_added`) do.
    #[cfg(test)]
    pub(super) fn query_bioseq_of(&self, id: &ParsedSeqId) -> Option<usize> {
        match self.queries_holding(id)? {
            Finds::One(at) => Some(at),
            Finds::Several => None,
        }
    }

    // NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:149-166
    /// The query whose identity, title and length NCBI's XML, XML2 and JSON reports show for the
    /// shown query `s` ([`shown_of`]): a query Bioseq's query is the whole sequence
    /// of its first id (`SetWhole`), which the report reads in the scope, so the Bioseq that the
    /// scope finds for that id (`query_bioseq_of`, an earlier query Bioseq that holds it as
    /// another of its ids); else `s` (a location, which the object's lookups give).
    pub(super) fn shown_bioseq(&self, s: usize) -> usize {
        self.bioseq_found(s, 0).unwrap_or(s)
    }

    /// The query Bioseq that the scope finds for the query Bioseq `q`'s Seq-id in NCBI's query
    /// vector (`which` 0) or its result's (1; `QueryEntry::seq_ids`):
    /// `query_bioseq_of` of the id (`bioseqs_found`); `None` for a query location.
    pub(super) fn bioseq_found(&self, q: usize, which: usize) -> Option<usize> {
        match self.bioseqs_found[q][which] {
            NO_BIOSEQ => None,
            at => Some(at as usize),
        }
    }

    // NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:2972-3006
    // NCBI reference (598d8ae6): c++/src/objmgr/scope_info.cpp:832-882
    // NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:180-221
    /// The query whose sequence NCBI's scope gives for a row's query id `id`, with the scope's
    /// state of the object's rows before it (`lookups`, the subjects found so far `subjects`):
    /// the index of the first query of its sequence, or of a database sequence that no query is
    /// (`QueryLookups::entry`). The scope keeps the sequence it found for an id (its record of
    /// the id's handle): a row of the id finds it again. Else it asks its places in order: the
    /// request's query Bioseqs (`queries_holding`, the earlier of two equal ones); the
    /// database's (`QueryLookups::database`); without a database the `-subject` Bioseqs, which
    /// hold a query location's sequence; last GenBank's loader, which asks NCBI's servers for
    /// none of an id of `asks_no_server` and gives nothing (a location that no place holds,
    /// `QueryEntry::unresolved`).
    pub(super) fn row_query<'db>(
        &self,
        id: &ParsedSeqId,
        lookups: &mut QueryLookups<'r>,
        inputs: &ScopeInputs<'db>,
        subjects: &mut Subjects<'db>,
    ) -> Result<usize> {
        if let Some((last_id, at)) = &lookups.last_found {
            if last_id == id {
                return Ok(*at);
            }
        }
        lookups.key_buf.clear();
        let keyed = write_found_key(id, &mut lookups.key_buf);
        if keyed {
            if let Some(&at) = lookups.found.get(lookups.key_buf.as_slice()) {
                lookups.last_found = Some((id.clone(), at));
                return Ok(at);
            }
        }
        self.note_handles([id]);
        let at = match self.queries_holding(id) {
            Some(Finds::One(at)) => at,
            Some(Finds::Several) => {
                return Err(refused_in(
                    inputs.format,
                    "a query id that names several query Bioseqs of the request",
                ))
            }
            None => match inputs.database {
                Some((name, db)) => {
                    lookups.database(self, id, inputs, (name, db), subjects, Lookup::Handle)?
                }
                None => {
                    match self.with_blockers(|blockers| self.row_ids.finds_with(id, blockers)) {
                        Some(Finds::One(at)) => at,
                        None => {
                            return Err(refused_in(
                                inputs.format,
                                "a query id that names none of the request's queries",
                            ))
                        }
                        Some(Finds::Several) => {
                            return Err(refused_in(
                                inputs.format,
                                "a query id that names several query locations of the request",
                            ))
                        }
                    }
                }
            },
        };
        if keyed {
            // `key_buf` still holds the key written above (only this method writes it).
            lookups.found.insert(FoundKey(lookups.key_buf.clone()), at);
            lookups.last_found = Some((id.clone(), at));
        }
        Ok(at)
    }

    // NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:2735-2786
    // NCBI reference (598d8ae6): c++/src/objmgr/data_source.cpp:1390-1471, 1540-1558
    // NCBI reference (598d8ae6): c++/src/objmgr/util/sequence.cpp:598-599
    /// The query whose sequence's ids NCBI's `CScope::GetAccVer` reads for an id `id` that is no
    /// accession with a version (`sequence::GetId` with `eGetId_ForceAcc`, SAM's names): as
    /// `row_query`, but with a database its scope takes only a handle of `id` itself that a load
    /// resolved before (a subject's), else the database's loader's sequence of `id` alone: not a
    /// sequence that it loaded for another id (`QueryLookups::loaded_sequence`, the latest version
    /// for an id without one), which its data source finds only under the locks of a load.
    pub(super) fn accver_query<'db>(
        &self,
        id: &ParsedSeqId,
        lookups: &mut QueryLookups<'r>,
        inputs: &ScopeInputs<'db>,
        subjects: &mut Subjects<'db>,
    ) -> Result<usize> {
        match (self.queries_holding(id), inputs.database) {
            (None, Some((name, db))) => {
                lookups.database(self, id, inputs, (name, db), subjects, Lookup::AccVer)
            }
            _ => self.row_query(id, lookups, inputs, subjects),
        }
    }

    /// The `-subject` Bioseq or Bioseqs that NCBI's scope finds for `id` at the handles of now
    /// (`with_blockers`), whose own keys the caller made for its lookups of `id` in both data
    /// sources (`own`, [`OwnKeys::of`] of `id`: `queries_holding_own` first), with its refusal's
    /// words (`subject_finds`).
    fn subjects_holding(
        &self,
        own: &OwnKeys,
        id: &ParsedSeqId,
    ) -> std::result::Result<Option<Finds>, Cow<'static, str>> {
        self.with_blockers(|blockers| {
            subject_finds(
                &self.subject_ids,
                self.subjects,
                &self.own_finds,
                own,
                id,
                blockers,
            )
        })
    }

    /// The `-subject` Bioseq or Bioseqs that hold an id that `id` matches weakly, as far as the
    /// keys tell it ([`ScopeIndex::found_weakly`]), whether one holds `id` itself or not.
    fn subjects_matched_weakly(&self, id: &ParsedSeqId) -> Option<Finds> {
        self.with_blockers(|blockers| self.subject_ids.found_weakly(id, blockers))
    }

    /// Those of `matched_holders` that hold `id` by a match alone: neither the Bioseq `at`, which
    /// LOSAT takes for it, nor another that holds `id` itself.
    fn other_holders(&self, id: &ParsedSeqId, at: usize) -> Vec<usize> {
        let mut others = self.matched_holders(id);
        let holds = |other: usize| self.subjects[other].ids().any(|held| one_handle(held, id));
        others.retain(|&other| other != at && !holds(other));
        others
    }

    /// Whether several `-subject` Bioseqs of the scope's index hold an own key of `id`.
    fn several_hold(&self, id: &ParsedSeqId) -> bool {
        let own = OwnKeys::of(id);
        let several = self.subject_ids.own_holders(&own).nth(1).is_some();
        several
    }

    /// Whether several `-subject` Bioseqs hold `id`, or, where none does, an id that it matches.
    /// None does where no own key is of several Bioseqs (`ScopeIndex::holds_shared`): asked first,
    /// so that a report without copies looks no id up for it.
    fn finds_copies(&self, id: &ParsedSeqId) -> bool {
        if !self.subject_ids.holds_shared() {
            return false;
        }
        if self.subject_ids.first_holding(id).is_some() {
            return self.several_hold(id);
        }
        let holders = self.matched_holders(id).into_iter();
        let mut held = holders.flat_map(|at| self.subjects[at].ids());
        held.any(|held| {
            let registered = || self.subjects.iter().flat_map(|bioseq| bioseq.ids());
            self.several_hold(held)
                && loaded_match(
                    self,
                    std::slice::from_ref(held),
                    registered,
                    id,
                    subject_unsure,
                )
                .unwrap_or(true)
        })
    }

    /// The `-subject` Bioseqs that may hold an id that `id` finds, in their order
    /// (`OwnHandleFinds::matched_holders`).
    fn matched_holders(&self, id: &ParsedSeqId) -> Vec<usize> {
        let (index, subjects) = (&self.subject_ids, self.subjects);
        self.with_blockers(|blockers| {
            let own = OwnKeys::of(id);
            self.own_finds
                .matched_holders(index, subjects, &own, id, blockers)
        })
    }

    // NCBI reference (598d8ae6): c++/src/objmgr/scope_info.cpp:919-938, 974-998
    /// Whether the order of the report's reads, which LOSAT does not model, can decide which
    /// `-subject` Bioseq NCBI's scope finds for one of the Seq-align subject ids `ids` where the
    /// prefetch keeps no answer: of the copies of the id another id can find a later one first
    /// (`subject_finds` of a report without the prefetch, `OwnHandleFinds::at_reads`). The
    /// prefetch has loaded the Bioseqs of all ids by then, so an id that matches another one
    /// weakly finds its own as after a whole prefetch (`ncbi/d75_ma_5.out`, `d75_me_5.out`), but
    /// where NCBI looks the ids up `in_pieces`: a later piece's are not loaded, and an earlier read
    /// can have loaded the other one (`Subjects::refuse_loaded_match`). Not for query locations,
    /// whose shared ids name several (`OwnHandleFinds::locations`), nor for an id that a query
    /// Bioseq holds, found first.
    fn reads_decide(&self, ids: &[&ParsedSeqId], in_pieces: bool) -> bool {
        if self.own_finds.locations {
            return false;
        }
        let at_reads = OwnHandleFinds {
            at_reads: true,
            ..OwnHandleFinds::default()
        };
        let mut asked: FxHashSet<&ParsedSeqId> = FxHashSet::default();
        ids.iter().filter(|&&id| asked.insert(id)).any(|&id| {
            let own = OwnKeys::of(id);
            if self.queries_holding_own(&own, id).is_some() {
                return false;
            }
            let found = self.with_blockers(|blockers| {
                let (index, subjects) = (&self.subject_ids, self.subjects);
                subject_finds(index, subjects, &at_reads, &own, id, blockers)
            });
            match found {
                Ok(Some(Finds::One(at))) if in_pieces => !self.other_holders(id, at).is_empty(),
                Ok(Some(Finds::One(_))) => false,
                Ok(Some(Finds::Several)) => true,
                // None holds it, or its lookup is refused in its own words.
                Ok(None) | Err(_) => false,
            }
        })
    }

    /// Whether NCBI's scope of an object without a database gets no Bioseq for the Seq-align
    /// subject id `id`: no query and no `-subject` Bioseq of the request holds it; refused in the
    /// formats `formats` where the other handles of the run decide (`subject_finds`). The id's own
    /// keys are made once, for both data sources.
    pub(super) fn holds_none(&self, id: &ParsedSeqId, formats: FormatsName) -> Result<bool> {
        let own = OwnKeys::of(id);
        Ok(self.queries_holding_own(&own, id).is_none()
            && self
                .subjects_holding(&own, id)
                .map_err(|what| refused_in(formats, &what))?
                .is_none())
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1074-1086
    // NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:2117-2156
    // NCBI reference (598d8ae6): c++/include/algo/blast/blastinput/blast_args.hpp:886, 945-956
    /// The Bioseq that NCBI's archive (`-outfmt 11`) of a request of query Bioseqs or a PSSM's
    /// query writes in each place of the `-subject` Bioseqs (`WriteArchive` of a search of
    /// `-subject` sequences, which makes each place a whole Seq-loc of its best id,
    /// `FindBestChoice` by `BestRank`, and writes the Bioseq that the formatter's scope finds for
    /// it). The scope asks its data sources by priority and takes the first that finds one
    /// (`x_FindBioseqInfo`): the query Bioseqs that blast_formatter added (`AddBioseq`), which hold
    /// the id itself or weakly (`queries_holding`), then the `-subject` Bioseqs' scope, which it
    /// added at the lower `kSubjectsDataLoaderPriority`: LOSAT takes the first added of the
    /// `-subject` Bioseqs that hold the id (`subject_finds`; NCBI BLAST+ 2.17.0 blast_formatter,
    /// probe of line WQA-AR item D75: a later copy of one id that differs in the title, the letters
    /// or another id is written as the first one, and a query Bioseq of the id in both places),
    /// where NCBI writes the copy that lies lower in memory (`subject_holding_own_handle`: an
    /// approved difference for some copies from the 65th `-subject` Bioseq on: a pair's later copy,
    /// and one later copy in every place of an id of many copies). A Bioseq without a best id is
    /// written as read; refused (in the formats `format`) where the find depends on the order of
    /// the run's lookups (`subject_holding_own_handle`) or names several query Bioseqs. `best` are
    /// the best ids of the scope's `-subject` Bioseqs with the own keys that their scope index made
    /// (`archive_subject_index`), each made once for both data sources.
    pub(super) fn archived_subjects(
        &self,
        best: BestIds<'r>,
        format: FormatsName,
    ) -> Result<Vec<Bioseq<'r>>> {
        debug_assert!(
            self.queries.iter().all(|query| query.location.is_none()),
            "with query locations each -subject Bioseq is written in its own place"
        );
        self.subjects
            .iter()
            .zip(best)
            .map(|(&bioseq, (best_id, kept))| {
                let Some(id) = best_id else {
                    return Ok(bioseq);
                };
                let own = kept.unwrap_or_else(|| OwnKeys::of(id));
                match self.queries_holding_own(&own, id) {
                    Some(Finds::One(at)) => {
                        return Ok(self.queries[at]
                            .bioseq()
                            .expect("an added query is a Bioseq"))
                    }
                    Some(Finds::Several) => {
                        return Err(refused_in(
                            format,
                            "a -subject Bioseq whose best id names several query Bioseqs of the \
                             request",
                        ))
                    }
                    None => {}
                }
                match self
                    .subjects_holding(&own, id)
                    .map_err(|what| refused_in(format, &what))?
                {
                    Some(Finds::One(at)) => Ok(self.subjects[at]),
                    None => Ok(bioseq),
                    Some(Finds::Several) => Err(refused_in(
                        format,
                        "a -subject Bioseq whose best id names several -subject Bioseqs of the \
                         request",
                    )),
                }
            })
            .collect()
    }
}

/// How NCBI's scope looks a query's Seq-id up in a database (`QueryLookups::database`).
#[derive(Clone, Copy, PartialEq, Eq)]
enum Lookup {
    /// `GetBioseqHandle` (`ScopeBioseqs::row_query`): also among the sequences loaded before.
    Handle,
    /// `GetAccVer` (`ScopeBioseqs::accver_query`): not among the sequences loaded before.
    AccVer,
}

/// The sequence loaded so far that a further id of a hit finds without a database
/// (`QueryLookups::loaded_subject`).
enum LoadedSubject {
    /// A subject, by subject index.
    Subject(usize),
    /// The `-subject` Bioseq of this index in the request, which can be no subject yet.
    Bioseq(usize),
}

/// Where a database sequence came into NCBI's scope.
#[derive(Clone, Copy)]
enum LoadedFrom {
    /// A query block's query (the first query of its sequence), or a row's query that is one.
    Query(usize),
    /// A subject, by subject index.
    Subject(usize),
    /// A row's query that no query is, by its index in `QueryLookups::rows`.
    Row(usize),
}

/// Writes the [`FoundKey`] bytes of `id` into `out` (`0` + `handle_superset_key` for a local id,
/// `1` + `mask_handle_key_into` for another id); returns `false` when `id` has no reusable handle
/// key (a Textseq-id with neither accession nor name, or a `giim` id).
fn write_found_key(id: &ParsedSeqId, out: &mut Vec<u8>) -> bool {
    match id {
        ParsedSeqId::Local(_) => {
            out.push(0);
            crate::seqid::defline_set::handle_superset_key(id, out);
            true
        }
        _ => {
            out.push(1);
            matches!(mask_handle_key_into(id, out), Ok(true))
        }
    }
}

/// Whether `FoundKey::of(id)` returns `None` (a `giim` id, or a Textseq-id with neither accession
/// nor name, each of which gets a fresh handle in NCBI BLAST+).
fn may_lack_found_key(id: &ParsedSeqId) -> bool {
    matches!(id, ParsedSeqId::Giim(_))
        || id
            .textseq()
            .is_some_and(|text| text.accession.is_none() && text.name.is_none())
}

/// A row's query id as NCBI's scope keeps what it found for it (the id's `CSeq_id_Handle`): a
/// local id by `defline_set::handle_superset_key`, exact there (`lcl|9` as a string and as a
/// number are one handle), another id by its handle's key (`mask_handle_key`: without case, and
/// one for `gb|X.1|` and `emb|X.1|` where the accession packs).
#[derive(Clone, PartialEq, Eq, PartialOrd, Ord, Hash)]
struct FoundKey(Vec<u8>);

impl Borrow<[u8]> for FoundKey {
    fn borrow(&self) -> &[u8] {
        &self.0
    }
}

impl FoundKey {
    /// The key of `id`; `None` for an id of which the scope keeps no record that a later id
    /// finds: one that `mask_handle_key` cannot key (a Textseq-id with neither accession nor
    /// name, a new handle on every call; a giim id, whose handle depends on the giim ids made
    /// before it), so its lookup is made again.
    fn of(id: &ParsedSeqId) -> Option<Self> {
        let mut key = Vec::new();
        write_found_key(id, &mut key).then_some(Self(key))
    }

    /// The tree and upper-case accession of the handle where its id is a text Seq-id whose
    /// handle is not packed (`mask_handle::unpacked_accession`) of one of the trees `trees` (bit
    /// `1 << tree`).
    fn unpacked_accession(&self, trees: u32) -> Option<(u8, Box<[u8]>)> {
        let (1, key) = self.0.split_first()? else {
            return None;
        };
        let (tree, accession) = crate::seqid::mask_handle::unpacked_accession_of_key(key)?;
        (trees & (1 << tree) != 0)
            .then(|| (tree, accession.to_ascii_uppercase().into_boxed_slice()))
    }
}

/// A BLAST database as its data loader is registered: its name and whether it is a protein
/// database (`LoaderRun`).
type LoaderDatabase = (Vec<u8>, bool);

/// The ids of a sequence loaded in the current archive object, held until [`LoaderRun::next_object`]
/// builds the earlier-object lookup tables for a subsequent object.
enum PendingLoad {
    Subject(Arc<ParsedSubject>),
    #[cfg(test)]
    Ids(Vec<ParsedSeqId>),
}

impl PendingLoad {
    /// Calls `visit` on each Seq-id registered by this load.
    fn visit_ids(&self, mut visit: impl FnMut(&ParsedSeqId)) {
        match self {
            PendingLoad::Subject(subject) => {
                for line in subject.deflines() {
                    for id in &line.ids {
                        visit(id);
                    }
                }
            }
            #[cfg(test)]
            PendingLoad::Ids(ids) => {
                for id in ids {
                    visit(id);
                }
            }
        }
    }
}

/// The refusal of an id whose sequence an earlier load decides (`LoaderRun::resolve`).
const LOADED_BEFORE: &str = "an id whose sequence in the \
     database may be another than the one an earlier load left for it, where NCBI BLAST+ \
     keeps the loads for the whole run and its map of ids drops the least recently used past \
     1000 of them";

/// The refusal of an id whose answer NCBI's loader takes from the load of an earlier object that
/// it may not have made (`Unsure::Prefetch`), where the database's lookup answers otherwise.
const LOADED_BEFORE_THROW: &str = "an id of a database sequence that NCBI BLAST+'s prefetch of an \
     earlier object loads before or after an id whose lookup in the database throws, where its \
     data loader gives that sequence for the id only if it was loaded";

/// Why NCBI may not have made a load of an object (`LoaderRun::note_loads_unsure`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Unsure {
    /// No prefetch loaded the sequence, and no row of the table loads it (its fields read nothing
    /// of it, or its length alone): NCBI does not make the load, so it registers none of its ids
    /// for the later objects (`LoaderState::flush_pending`).
    Rows,
    /// The prefetch ended at a lookup's throw, before or after the load. A later id of it is
    /// refused where the database's lookup gives another answer (`LoaderRun::resolve_slot`).
    Prefetch,
}

/// The size of the BLAST database data loader's map of ids (`m_Ids`, which its constructor makes
/// for 1000 handles).
const MAP_HANDLES: usize = 1000;

/// Interior state of [`LoaderRun`]. Current-object loads and handle lookups stay in flat deferred
/// lists and are indexed into `earlier`, `handles` and `families` only when `next_object` begins a
/// later archive object, so single-object archives and the final object pay no map-building cost.
#[derive(Default)]
struct LoaderState {
    /// Distinct `(database name, is_protein)` loaders seen in this run, indexed by slot.
    databases: Vec<LoaderDatabase>,
    /// Handles registered by earlier objects' loads, indexed by database slot.
    earlier: Vec<FxHashMap<FoundKey, u32>>,
    /// The (slot, OID) of `earlier` that NCBI may have loaded, or not (`Unsure::Prefetch`): no
    /// report read them.
    unsure: FxHashSet<(usize, u32)>,
    /// Distinct keyed handles and count of unkeyed handles held by each database slot's map.
    handles: Vec<(FxHashSet<FoundKey>, usize)>,
    /// One id per alternative of each packed GenBank/EMBL/DDBJ family met by earlier objects' loads.
    families: FxHashMap<PackedGenbankFamily, Vec<ParsedSeqId>>,
    /// Database sequences loaded by the current object, in load order.
    pending_loads: Vec<(usize, u32, PendingLoad)>,
    /// Lookup handles seen by the current object while `earlier[slot]` was empty.
    pending_handles: Vec<(usize, ParsedSeqId)>,
    /// Packed GenBank/EMBL/DDBJ ids met by the current object.
    pending_met: Vec<(PackedGenbankFamily, ParsedSeqId)>,
    /// Reusable buffer for [`write_found_key`] lookups in `earlier`.
    key_buf: Vec<u8>,
    /// Whether the lookups now are of a hit that NCBI's report does not look up
    /// (`LoaderRun::unregistered`): they register no handle.
    unread: bool,
}

impl LoaderState {
    fn slot(&mut self, name: &[u8], protein: bool) -> usize {
        if let Some(at) = self
            .databases
            .iter()
            .position(|(db_name, db_prot)| *db_prot == protein && db_name.as_slice() == name)
        {
            return at;
        }
        let at = self.databases.len();
        self.databases.push((name.to_vec(), protein));
        self.earlier.push(FxHashMap::default());
        self.handles.push((FxHashSet::default(), 0));
        at
    }

    fn note_handle_slot(&mut self, slot: usize, key: Option<FoundKey>) {
        let (keyed, unkeyed) = &mut self.handles[slot];
        match key {
            Some(key) => {
                keyed.insert(key);
            }
            None => *unkeyed += 1,
        }
    }

    // NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:186
    // NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/cached_sequence.cpp:98-110
    /// Whether `slot`'s handle map has held at least `MAP_HANDLES` distinct handles, counting
    /// both earlier handles (`handles[slot]`) and this object's deferred `pending_loads` for
    /// `slot` (each `(slot, oid)` once, matching `flush_pending`).
    fn slot_at_handle_limit(&self, slot: usize) -> bool {
        let (keyed, unkeyed) = &self.handles[slot];
        let mut total = keyed.len() + unkeyed;
        if total >= MAP_HANDLES {
            return true;
        }
        if self.pending_loads.is_empty() {
            return false;
        }
        let mut seen_oids: FxHashSet<u32> = FxHashSet::default();
        let mut extra_keys: FxHashSet<FoundKey> = FxHashSet::default();
        for (load_slot, oid, load) in &self.pending_loads {
            if *load_slot != slot || !seen_oids.insert(*oid) {
                continue;
            }
            let mut reached = false;
            load.visit_ids(|id| {
                if reached {
                    return;
                }
                match FoundKey::of(id) {
                    Some(key) => {
                        if !keyed.contains(&key) && extra_keys.insert(key) {
                            total += 1;
                        }
                    }
                    None => total += 1,
                }
                if total >= MAP_HANDLES {
                    reached = true;
                }
            });
            if reached {
                return true;
            }
        }
        false
    }

    // NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:312-319
    /// The loads and lookups of the object that ends, into the maps of the earlier objects;
    /// `unsure`: the OIDs of its loads that NCBI may not have made; those that it did not make
    /// (`Unsure::Rows`) are none: `GetSequenceLength` asks the database alone, so no handle of
    /// such a sequence stays, nor the record of its ids' families (NCBI BLAST+ 2.17.0,
    /// `PRE_FETCH_SEQS_LIMIT=0`, `-outfmt '6 qseqid slen'`: row `pigl_fam_0_slen`).
    fn flush_pending(&mut self, unsure: &FxHashMap<u32, Unsure>) {
        if self.pending_loads.is_empty()
            && self.pending_handles.is_empty()
            && self.pending_met.is_empty()
        {
            return;
        }
        let pending_handles = std::mem::take(&mut self.pending_handles);
        for (slot, id) in pending_handles {
            let key = FoundKey::of(&id);
            self.note_handle_slot(slot, key);
        }
        let pending_loads = std::mem::take(&mut self.pending_loads);
        let pending_met = std::mem::take(&mut self.pending_met);
        let mut loaded_oids: FxHashSet<(usize, u32)> = FxHashSet::default();
        let mut loaded_gb: FxHashSet<PackedGenbankFamily> = FxHashSet::default();
        let track_met = !pending_met.is_empty();
        for (slot, oid, load) in pending_loads {
            let why = unsure.get(&oid);
            if why == Some(&Unsure::Rows) || !loaded_oids.insert((slot, oid)) {
                continue;
            }
            // Whether an earlier object's load registered the sequence already.
            let mut known = false;
            load.visit_ids(|id| {
                let key = FoundKey::of(id);
                self.note_handle_slot(slot, key.clone());
                if let Some(key) = key {
                    known |= self.earlier[slot].insert(key, oid) == Some(oid);
                }
                if track_met {
                    if let Some(family) = packed_genbank_family(id) {
                        loaded_gb.insert(family);
                    }
                }
            });
            let held = self.unsure.remove(&(slot, oid));
            // A sequence that an earlier object loaded for certain stays so.
            if why.is_some() && (held || !known) {
                self.unsure.insert((slot, oid));
            }
        }
        if track_met && !loaded_gb.is_empty() {
            for (family, id) in pending_met {
                if loaded_gb.contains(&family) {
                    add_alternative(self.families.entry(family).or_default(), id);
                }
            }
        }
    }
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:246-260
// NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:186
// NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:380-387
// NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:421
// NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/cached_sequence.cpp:98-110
// NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_handle.cpp:89-92
/// What the archive's earlier objects left in NCBI's BLAST database data loaders, which stay
/// registered for the whole run (`RegisterOMDataLoader`, one loader for each database name):
/// each loaded sequence's definition lines' ids by handle, with its OID (`m_Ids`, which
/// `x_GetOid` reads before the database's lookup: a hit is the OID of the latest load that
/// registered the handle, `RegisterIds`), and the families of GenBank, EMBL and DDBJ ids
/// (`packed_genbank_family`) that those loads met, whose one record (the type of the first id of
/// the family) lives while a handle holds it. The map holds 1000 handles in least recently used
/// order: while a database's loads and lookups registered fewer, nothing is dropped and a lookup
/// of an id that a load registered gives that load's OID (`resolve`); from 1000 on, a lookup is
/// refused where the load's OID is not the database's own answer, and LOSAT does not model the
/// data source's cache of 10 blobs. The families that the earlier loads met come first in an
/// order that LOSAT does not decide (`decide_mixed_alternatives`). An object without a database
/// adds nothing.
#[derive(Default)]
pub(super) struct LoaderRun {
    state: std::cell::RefCell<LoaderState>,
    /// Whether the current object's report read a subject's Bioseq in a way that builds the
    /// classes of the definition lines ([`Self::subjects_read`]).
    subjects_read: std::cell::Cell<bool>,
    /// The OIDs of the current object's loads that NCBI may not have made, and why
    /// ([`Self::note_loads_unsure`]), those that its report read left out.
    unsure: std::cell::RefCell<FxHashMap<u32, Unsure>>,
    /// Whether a further read of a subject changes neither ([`Self::reads_noted`]).
    reads_noted: std::cell::Cell<bool>,
}

impl LoaderRun {
    /// The start of an archive object: the loads of the object before become earlier ones, a
    /// later load of a handle replacing an earlier (`RegisterIds` writes the load's OID over the
    /// handle's).
    pub(super) fn next_object(&self) {
        let unsure = self.unsure.take();
        self.state.borrow_mut().flush_pending(&unsure);
        self.subjects_read.set(false);
        self.reads_noted.set(false);
    }

    /// The database sequences `oids` of the current object whose loads NCBI may not have made for
    /// the reason `why`, but for those that the report then reads
    /// (`note_subject_read`). Where its prefetch ended at a lookup's throw, which of them NCBI had
    /// loaded before is not known (`Subjects::prefetch`), so neither are the ids that the loader
    /// holds of them nor the classes of the definition lines: a later object that asks for one is
    /// refused (`resolve_slot`, `subjects_read_unsure`). Where nothing loaded them, the table's
    /// rows found them (`PrePass::note_unread`): the loader holds none of their ids.
    fn note_loads_unsure(&self, oids: impl IntoIterator<Item = u32>, why: Unsure) {
        let mut unsure = self.unsure.borrow_mut();
        unsure.extend(oids.into_iter().map(|oid| (oid, why)));
        if !unsure.is_empty() {
            self.reads_noted.set(false);
        }
    }

    /// Whether only the loads of a prefetch that a lookup's throw ended (`note_loads_unsure`) can
    /// have built the classes of the definition lines in the current object.
    pub(super) fn subjects_read_unsure(&self) -> bool {
        !self.subjects_read.get()
            && self
                .unsure
                .borrow()
                .values()
                .any(|&why| why == Unsure::Prefetch)
    }

    // NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:727-752
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:833-837
    /// Whether the report of the current object read a subject's Bioseq in a way that builds the
    /// classes of the subject's definition lines (`note_subject_read`, `note_subjects_read`,
    /// `archive::Formatted::reads_subjects`): its prefetch loaded a database sequence
    /// (`prefetch_object`), a table's row read its subject's Bioseq
    /// (`TabularSpec::subject_fetch`; `slen` reads the length alone), a pairwise report's
    /// description table or alignment display showed its hit
    /// (`pairwise::note_shown_subjects_read`), or another report wrote its hit (SAM, the XML and
    /// JSON reports, the organism report): a database sequence at any of them, a request Bioseq
    /// with binary definition lines where the read extracts them ([`SubjectRead::Extracts`]).
    pub(super) fn subjects_read(&self) -> bool {
        self.subjects_read.get()
    }

    /// Whether a further read of a subject by the current object's report has nothing to note: one
    /// was read ([`Self::subjects_read`]) and none is left of the loads that NCBI may not have made
    /// (`note_loads_unsure`). What a report asks before it notes its reads, a table at each row.
    #[inline(always)]
    pub(super) fn reads_noted(&self) -> bool {
        self.reads_noted.get()
    }

    /// The current object's report read the subject `source` as `how` reads it, which builds the
    /// classes of the definition lines where the read does (`SubjectSource::builds_deflines`;
    /// [`Self::subjects_read`]): a report that reads one subject at a time, such as a table's row.
    /// Inlined with no iterator, as a table asks it at each row (through the iterator of
    /// [`Self::note_subjects_read`], out of line, a table of 500 rows whose reads build no
    /// definition line cost 15 to 18 instructions a row).
    #[inline(always)]
    pub(super) fn note_subject_read(&self, source: &SubjectSource, how: SubjectRead<'_, '_, '_>) {
        if !self.reads_noted() && source.builds_deflines(how) {
            self.note_read(source);
        }
    }

    /// The read of `source`, which builds the classes of the definition lines.
    #[cold]
    #[inline(never)]
    fn note_read(&self, source: &SubjectSource) {
        self.subjects_read.set(true);
        let mut unsure = self.unsure.borrow_mut();
        if let SubjectSource::Database { oid, .. } = source {
            unsure.remove(oid);
        }
        self.reads_noted.set(unsure.is_empty());
    }

    /// [`Self::note_subject_read`] for the subjects `read`, which a report reads at once (the
    /// prefetch, the shown hits of a pairwise report's query).
    pub(super) fn note_subjects_read<'s>(
        &self,
        read: impl IntoIterator<Item = &'s SubjectSource>,
        how: SubjectRead<'_, '_, '_>,
    ) {
        if self.reads_noted() {
            return;
        }
        for source in read {
            if source.builds_deflines(how) {
                self.note_read(source);
                if self.reads_noted() {
                    return;
                }
            }
        }
    }

    /// `f`, whose lookups are of a hit that NCBI's report does not look up
    /// (`Subjects::index_unread`): they register no handle in the loaders' maps (`resolve`),
    /// which the earlier objects' handles of a later object would show (`earlier_unpacked`;
    /// line RG-F3 item WKF, review R-WKF-1 H1 and H2, archive MU).
    fn unregistered<T>(&self, f: impl FnOnce() -> T) -> T {
        let before = std::mem::replace(&mut self.state.borrow_mut().unread, true);
        let out = f();
        self.state.borrow_mut().unread = before;
        out
    }

    /// The OID that NCBI's `x_GetOid` gives for `id` in the database `(name, protein)` where the
    /// map holds the id's handle, whose lookup in the database gave `found` (an OID, none, or an
    /// error, which counts as none):
    /// the OID of the latest load of an earlier object that registered it (the loads are in the
    /// order of the scope's, `ScopeWalk::load`), `None` where no earlier load did (the database's
    /// lookup decides; within one object the scope finds the sequences that it holds before the
    /// loader is asked, and a repeated lookup gives the same OID). Refused where the map held
    /// `MAP_HANDLES` handles or more, so that it may have dropped the handle, and the lookup gives
    /// another OID; and where a prefetch that a throw ended may not have made that load and the
    /// lookup decides otherwise (`Unsure::Prefetch`). A sequence that an earlier object's rows
    /// found without a load (`Unsure::Rows`) left no handle. The current object's loads are asked
    /// where the lookup throws (`Subjects::index_by`).
    fn resolve<E>(
        &self,
        (name, protein): (&[u8], bool),
        id: &ParsedSeqId,
        found: &std::result::Result<Option<u32>, E>,
        format: FormatsName,
    ) -> Result<Option<u32>> {
        let answer = found.as_ref().ok().copied().flatten();
        self.resolve_slot(name, protein, id, answer, format)
    }

    /// [`Self::resolve`] in the loader of `database`.
    #[cfg(test)]
    fn resolve_in(
        &self,
        database: &LoaderDatabase,
        id: &ParsedSeqId,
        found: Option<u32>,
        format: FormatsName,
    ) -> Result<Option<u32>> {
        self.resolve((&database.0, database.1), id, &Ok::<_, ()>(found), format)
    }

    /// [`Self::resolve`] for the loader `(name, protein)`.
    fn resolve_slot(
        &self,
        name: &[u8],
        protein: bool,
        id: &ParsedSeqId,
        found: Option<u32>,
        format: FormatsName,
    ) -> Result<Option<u32>> {
        let mut state = self.state.borrow_mut();
        let slot = state.slot(name, protein);
        if state.earlier[slot].is_empty() {
            if (found.is_some() || may_lack_found_key(id)) && !state.unread {
                state.pending_handles.push((slot, id.clone()));
            }
            return Ok(None);
        }
        state.key_buf.clear();
        if !write_found_key(id, &mut state.key_buf) {
            if !state.unread {
                state.note_handle_slot(slot, None);
            }
            return Ok(None);
        }
        let registered = state.earlier[slot].get(state.key_buf.as_slice()).copied();
        let Some(registered) = registered else {
            // A lookup that finds the id registers its handle (`m_Ids.insert`, bdbloader.cpp:421).
            if found.is_some() && !state.unread {
                let key = FoundKey(state.key_buf.clone());
                state.note_handle_slot(slot, Some(key));
            }
            return Ok(None);
        };
        if Some(registered) == found {
            Ok(Some(registered))
        } else if state.unsure.contains(&(slot, registered)) {
            Err(refused_in(format, LOADED_BEFORE_THROW))
        } else if !state.slot_at_handle_limit(slot) {
            Ok(Some(registered))
        } else {
            Err(refused_in(format, LOADED_BEFORE))
        }
    }

    /// The load of the database sequence `source` (one that `database_sequence` gave) of the
    /// database `name` (`db`) into this object's scope, in the order of NCBI's loads: a subject
    /// that the prefetch or a row admits (`Subjects::admit`), a query that a block or a row
    /// looks up (`QueryLookups::database`). Nothing for a sequence without a parsed definition
    /// line, or one that the object loaded before.
    fn note_source(&self, (name, db): (&[u8], &SeqDb), source: &SubjectSource) {
        if let SubjectSource::Database {
            oid,
            header: ReportedHeader::Parsed(subject),
            ..
        } = source
        {
            let mut state = self.state.borrow_mut();
            let slot = state.slot(name, db.seqtype() == SeqType::Protein);
            state
                .pending_loads
                .push((slot, *oid, PendingLoad::Subject(Arc::clone(subject))));
        }
    }

    /// [`Self::note_source`] for test-supplied ids in the loader of `database`.
    #[cfg(test)]
    fn note_load_in<'i>(
        &self,
        database: &LoaderDatabase,
        oid: u32,
        ids: impl IntoIterator<Item = &'i ParsedSeqId>,
    ) {
        let mut state = self.state.borrow_mut();
        let slot = state.slot(&database.0, database.1);
        state.pending_loads.push((
            slot,
            oid,
            PendingLoad::Ids(ids.into_iter().cloned().collect()),
        ));
    }

    // NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:186
    // NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:421
    /// The unpacked accessions (`mask_handle::unpacked_accession`) of the handles that the
    /// loaders' maps hold from the earlier objects (the ids of their loads' definition lines and
    /// the ids that their lookups found), which NCBI's process keeps for the run: a later
    /// object's lookups see them from its start (`start_handles`; line RG-F3 item WKF, review
    /// R-WKF-1 H2, archives MG0 and MG2). The map's drop of a handle past its 1000 is not
    /// modelled: LOSAT keeps every one. Of the trees `trees` alone (bit `1 << tree`,
    /// `UnpackedAccessions::in_trees`).
    pub(super) fn earlier_unpacked(&self, trees: u32) -> Vec<(u8, Box<[u8]>)> {
        let state = self.state.borrow();
        state
            .handles
            .iter()
            .flat_map(|(keyed, _)| keyed.iter())
            .filter_map(|key| key.unpacked_accession(trees))
            .collect()
    }

    /// Whether any sequence loaded by the current object holds a packed GenBank, EMBL or DDBJ id.
    fn has_gb_loads(&self) -> bool {
        let state = self.state.borrow();
        state.pending_loads.iter().any(|(_, _, load)| match load {
            PendingLoad::Subject(subject) => subject
                .deflines()
                .iter()
                .flat_map(|line| &line.ids)
                .any(|id| packed_genbank_family(id).is_some()),
            #[cfg(test)]
            PendingLoad::Ids(ids) => ids.iter().any(|id| packed_genbank_family(id).is_some()),
        })
    }

    /// One id of each type of each family that the earlier objects' loads met.
    fn earlier_families(&self) -> Vec<ParsedSeqId> {
        let state = self.state.borrow();
        if state.families.is_empty() {
            return Vec::new();
        }
        state.families.values().flatten().cloned().collect()
    }

    /// Records a packed GenBank, EMBL or DDBJ id met by the current object; [`Self::next_object`]
    /// keeps those belonging to families of this object's loads for later objects.
    fn note_met_gb(&self, family: PackedGenbankFamily, id: &ParsedSeqId) {
        self.state
            .borrow_mut()
            .pending_met
            .push((family, id.clone()));
    }
}

/// Adds `id` to `ids`, one id of each type of a family.
fn add_alternative(ids: &mut Vec<ParsedSeqId>, id: ParsedSeqId) {
    if ids
        .iter()
        .all(|held| held.alternative() != id.alternative())
    {
        ids.push(id);
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:765-766
// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:658-690
/// NCBI's scope as the rows' query ids find their sequences through the object
/// (`ScopeBioseqs::row_query`): the database sequences it has loaded (each query block's
/// query, the handle of `GetSeqId` that `x_PrintTabularReport` takes, each subject, by the
/// prefetch or at its row, and each row's query that the database's loader gives), the query
/// found for each row's query id, and the rows' queries that no query is.
pub(super) struct QueryLookups<'r> {
    /// The query found for each row's query id, by the id's handle (`FoundKey`).
    found: FxHashMap<FoundKey, usize>,
    /// Most recently resolved keyed row query id (consecutive rows of the same query).
    last_found: Option<(ParsedSeqId, usize)>,
    /// Reusable buffer for [`write_found_key`] lookups.
    key_buf: Vec<u8>,
    /// The subject index that each Seq-align subject id found (`Subjects::keys`), by the id's
    /// handle: the scope's record of the ids that the subjects' loads resolved, which a row's
    /// query id of the same handle finds before any sequence loaded (`database`).
    subject_found: FxHashMap<FoundKey, usize>,
    /// How many of the object's Seq-align subject ids (`Subjects::keys`) `subject_found` has seen.
    subject_keys: usize,
    /// The database sequences loaded, in order, with where their ids are.
    loaded: Vec<LoadedFrom>,
    /// The position in `loaded` of each sequence loaded.
    loaded_at: FxHashMap<ScopeSequence, usize>,
    /// The ids of the sequences of `loaded`, by their position there.
    loaded_ids: ScopeIndex,
    /// How many of the object's subjects (`Subjects::sources`) `loaded` has seen.
    subjects: usize,
    /// The rows' queries that no query is: database sequences that a row's query id finds,
    /// each at the index after the queries' and the ones before it (`entry`).
    rows: Vec<QueryEntry<'r>>,
    /// The index in `rows` of each of their sequences.
    row_of: FxHashMap<ScopeSequence, usize>,
    /// The query of each block, as an index of `entry` (`block_query`).
    blocks: Vec<usize>,
}

impl<'r> QueryLookups<'r> {
    /// The lookups of the rows of an object, before any.
    pub(super) fn new() -> Self {
        QueryLookups {
            found: FxHashMap::default(),
            last_found: None,
            key_buf: Vec::new(),
            subject_found: FxHashMap::default(),
            subject_keys: 0,
            loaded: Vec::new(),
            loaded_at: FxHashMap::default(),
            loaded_ids: ScopeIndex::default(),
            subjects: 0,
            rows: Vec::new(),
            row_of: FxHashMap::default(),
            blocks: Vec::new(),
        }
    }

    /// How many queries `entry` gives, of the queries `queries`: theirs, then the rows' others.
    pub(super) fn entries(&self, queries: &[QueryEntry<'_>]) -> usize {
        queries.len() + self.rows.len()
    }

    /// The query of the index `at` that `ScopeBioseqs::row_query` gives, of the queries
    /// `queries`.
    pub(super) fn entry<'s>(
        &'s self,
        queries: &'s [QueryEntry<'r>],
        at: usize,
    ) -> &'s QueryEntry<'r> {
        queries
            .get(at)
            .unwrap_or_else(|| &self.rows[at - queries.len()])
    }

    /// The ids of a database subject's Bioseq (none for a header without parsed Seq-ids, which
    /// no row's query id finds).
    fn subject_ids(source: &SubjectSource) -> &[ParsedSeqId] {
        match source {
            SubjectSource::Database {
                header: ReportedHeader::Parsed(subject),
                ..
            } => &subject.bioseq_defline().ids,
            _ => &[],
        }
    }

    /// Whether NCBI's scope finds a loaded sequence whose Bioseq has the ids `held` for the id
    /// `id` (`seqid::relation::loaded_find`, with the handles of every loaded sequence's ids and
    /// the run's handles now, `ScopeBioseqs::with_blockers`): refused where the handles are not
    /// known and decide (`seqid::relation::UNSURE_FIND`).
    fn loaded_finds(
        &self,
        scope: &ScopeBioseqs<'_, '_>,
        subjects: &[SubjectSource],
        held: &[ParsedSeqId],
        id: &ParsedSeqId,
    ) -> std::result::Result<bool, Cow<'static, str>> {
        let registered = || {
            self.loaded
                .iter()
                .flat_map(move |&from| self.ids(scope, subjects, from))
        };
        loaded_match(scope, held, registered, id, || {
            Cow::Owned(format!("a query id and a loaded sequence {UNSURE_FIND}"))
        })
    }

    /// The ids of a loaded sequence.
    fn ids<'s>(
        &'s self,
        scope: &'s ScopeBioseqs<'_, '_>,
        subjects: &'s [SubjectSource],
        from: LoadedFrom,
    ) -> &'s [ParsedSeqId] {
        match from {
            LoadedFrom::Query(at) => &scope.queries[at].located_ids,
            LoadedFrom::Subject(at) => Self::subject_ids(&subjects[at]),
            LoadedFrom::Row(at) => &self.rows[at].located_ids,
        }
    }

    /// The load of the sequence `sequence` of the ids `ids` (nothing where it is loaded).
    fn load(&mut self, ids: &[ParsedSeqId], sequence: ScopeSequence, from: LoadedFrom) {
        let at = self.loaded.len();
        if let std::collections::hash_map::Entry::Vacant(vacant) = self.loaded_at.entry(sequence) {
            vacant.insert(at);
        } else {
            return;
        }
        for id in ids {
            self.loaded_ids.add(at, id);
        }
        self.loaded.push(from);
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:765-768
    // NCBI reference (598d8ae6): c++/src/objmgr/scope_info.cpp:832-882
    /// The load of the block of query `q` (`x_PrintTabularReport`'s handle of its Seq-id), after
    /// the loads before it (the prefetch's, the blocks' and rows' before): a query Bioseq is the
    /// first query Bioseq that holds its best id (its own, or an earlier one of that id); a query
    /// location's Seq-id finds its sequence as a row's query id does
    /// (`ScopeBioseqs::row_query`: the sequence found for the id before, one loaded before, the
    /// latest version for an id without one, else the database's loader), which can be another
    /// than the location's own (`located_queries`, the loader's answer for the Seq-id alone).
    /// Where the database's loader gives it, its load takes the scope's places as a subject's
    /// (`Subjects::load_query`). The index of `entry` of the block's query (its header, length
    /// and load texts), kept in `blocks`.
    pub(super) fn block_query<'db>(
        &mut self,
        scope: &ScopeBioseqs<'_, 'r>,
        q: usize,
        inputs: &ScopeInputs<'db>,
        subjects: &mut Subjects<'db>,
    ) -> Result<usize> {
        self.block_query_found(scope, q, inputs, subjects)
            .map(|(at, _)| at)
    }

    /// [`Self::block_query`], and whether the scope found the query Bioseq of a query Bioseq's
    /// result id (`ScopeBioseqs::query_bioseq_of`; where it finds none or several the block is
    /// the query's own), `true` for a location: the one lookup of the block that the organism
    /// report's refusal reads too.
    pub(super) fn block_query_found<'db>(
        &mut self,
        scope: &ScopeBioseqs<'_, 'r>,
        q: usize,
        inputs: &ScopeInputs<'db>,
        subjects: &mut Subjects<'db>,
    ) -> Result<(usize, bool)> {
        let (at, found) = match &scope.queries[q].location {
            // A query Bioseq's result id (its best id) finds the first query Bioseq that holds
            // it (`ScopeBioseqs::queries_holding`): an earlier one of the same id, as NCBI's
            // pairwise report's block shows it (edge archive `l2q_sev` of line RG-F3 item L2Q).
            None => match scope.bioseq_found(q, 1) {
                Some(at) => (at, true),
                None => (q, false),
            },
            Some(id) => {
                let before = self.loaded.len();
                let at = scope.row_query(id, self, inputs, subjects)?;
                if self.loaded[before..]
                    .iter()
                    .any(|from| matches!(from, LoadedFrom::Query(_)))
                {
                    subjects.load_query(inputs, self.entry(scope.queries, at))?;
                }
                (at, true)
            }
        };
        self.blocks.push(at);
        Ok((at, found))
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:765-768
    /// The sequence that the database's loader gave for a row's query id since `before` loads
    /// (`database`), as an index of `entry` of the queries `queries`: a row's query that no
    /// query is, or a query's sequence that a block loads later or never (its block then finds
    /// it loaded): the one load of the row, whose taxonomy texts the row writes.
    fn row_load_since(&self, queries: usize, before: usize) -> Option<usize> {
        self.loaded[before..].iter().find_map(|from| match *from {
            LoadedFrom::Query(at) => Some(at),
            LoadedFrom::Row(at) => Some(queries + at),
            LoadedFrom::Subject(_) => None,
        })
    }

    /// The query of the block of query `q` (`block_query`), of the queries `queries`.
    fn block<'s>(&'s self, queries: &'s [QueryEntry<'r>], q: usize) -> &'s QueryEntry<'r> {
        self.entry(queries, self.blocks[q])
    }

    /// The loads of the database subjects found since the last call, in the order of their loads
    /// (`Subjects::prefetch`), and the Seq-align subject ids that they resolved.
    fn load_subjects(&mut self, scope: &ScopeBioseqs<'_, '_>, subjects: &Subjects<'_>) {
        for (at, source) in subjects.sources.iter().enumerate().skip(self.subjects) {
            if matches!(source, SubjectSource::Database { .. }) {
                let sequence = source.sequence(scope);
                self.load(Self::subject_ids(source), sequence, LoadedFrom::Subject(at));
            }
        }
        self.subjects = subjects.sources.len();
        for (id, at) in &subjects.keys[self.subject_keys..] {
            if let Some(key) = FoundKey::of(id) {
                self.subject_found.entry(key).or_insert(*at);
            }
        }
        self.subject_keys = subjects.keys.len();
    }

    // NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:336-343
    /// The query of the database sequence that NCBI's scope gives for a row's query id `id`
    /// (`ScopeBioseqs::row_query`) of the database `database`: the one that a subject's load
    /// resolved the id's handle to (the scope's record of the id, `subject_found`), else among
    /// the sequences that it has loaded (`loaded_sequence`) or else the one that the database's
    /// loader gives for `id`
    /// (`database_sequence`), loaded from then on; a sequence that no query is becomes a row's
    /// query (`rows`, `database_query`). An id of `asks_no_server` that the database does not hold
    /// is a query location's that no place holds (`QueryEntry::unresolved`); another, NCBI's ask
    /// of its servers (refused by `database_sequence`). `GetAccVer`'s lookup (`Lookup::AccVer`)
    /// skips the loaded sequences.
    fn database<'db>(
        &mut self,
        scope: &ScopeBioseqs<'_, 'r>,
        id: &ParsedSeqId,
        inputs: &ScopeInputs<'db>,
        (name, db): (&'db [u8], &'db SeqDb),
        subjects: &mut Subjects<'db>,
        how: Lookup,
    ) -> Result<usize> {
        let queries = scope.queries.len();
        self.load_subjects(scope, subjects);
        let make = |source: &SubjectSource| {
            database_query(db, source, inputs.taxdb, inputs.believe, inputs.format)
        };
        let resolved = FoundKey::of(id)
            .and_then(|key| self.subject_found.get(&key))
            .filter(|&&at| matches!(subjects.sources[at], SubjectSource::Database { .. }));
        let loaded = match resolved {
            Some(&at) => Some(LoadedFrom::Subject(at)),
            None if how == Lookup::AccVer => None,
            None => self
                .loaded_sequence(scope, &subjects.sources, id)
                .map_err(|what| refused_in(inputs.format, &what))?,
        };
        match loaded {
            Some(LoadedFrom::Query(at)) => return Ok(at),
            Some(LoadedFrom::Row(at)) => return Ok(queries + at),
            Some(LoadedFrom::Subject(at)) => {
                let source = &subjects.sources[at];
                let sequence = source.sequence(scope);
                if let Some(&q) = scope.query_of.get(&sequence) {
                    return Ok(q);
                }
                if let Some(&row) = self.row_of.get(&sequence) {
                    return Ok(queries + row);
                }
                let entry = make(source)?;
                self.row_of.insert(sequence, self.rows.len());
                self.rows.push(entry);
                return Ok(queries + self.rows.len() - 1);
            }
            None => {}
        }
        let (lookup, headers, _) = subjects.readers(db)?;
        let source = if asks_no_server(id) {
            let Some(resolved) =
                lookup_database_oid((name, db), lookup, id, inputs.loaders, inputs.format)?
                    .taken(inputs.format)?
            else {
                return match scope.row_ids.finds(id) {
                    Some(Finds::One(at)) if !scope.queries[at].found() => Ok(at),
                    _ => Err(refused_in(
                        inputs.format,
                        "a query id that names none of the request's queries",
                    )),
                };
            };
            database_sequence_of(db, headers, id, resolved, inputs.format, Some(scope))?
        } else {
            database_sequence(
                (name, db),
                lookup,
                headers,
                id,
                (inputs.loaders, Some(scope)),
                inputs.format,
            )?
        };
        let source = kept_or_refused(source, inputs.format)?;
        inputs.loaders.note_source((name, db), &source);
        scope.note_load(&source);
        if let SubjectSource::Database {
            header: ReportedHeader::Parsed(subject),
            ..
        } = &source
        {
            subjects.query_loads.push(Arc::clone(subject));
        }
        let sequence = source.sequence(scope);
        if let Some(&q) = scope.query_of.get(&sequence) {
            self.load(
                &scope.queries[q].located_ids,
                sequence,
                LoadedFrom::Query(q),
            );
            return Ok(q);
        }
        let entry = make(&source)?;
        let row = self.rows.len();
        self.load(&entry.located_ids, sequence.clone(), LoadedFrom::Row(row));
        self.row_of.insert(sequence, row);
        self.rows.push(entry);
        Ok(queries + row)
    }

    // NCBI reference (598d8ae6): c++/src/objmgr/scope_info.cpp:865-882, 919-938, 1564-1567, 1753-1800
    /// The loaded database sequence that NCBI's scope finds for an id `id` that no load before
    /// resolved (`x_GetSeqMatch`; the ids that one resolved are found as it found them,
    /// `database`): of those that hold it, the first loaded (`x_IsBetter`: whether the sequence
    /// resolved a Bioseq of the id, true for each loaded one, whose Bioseq's record in the scope
    /// indexes every id of it; then the blob order, equal for a database's sequences; then the
    /// load index), else of those that it matches weakly, by an accession without a version: of
    /// the ids by which they hold it that the exact rule of the pair takes (`loaded_finds`, refused
    /// where the other handles of the run decide), NCBI's choice (`relation::weak_match_choice`:
    /// the highest version of one tree), the first loaded of its holders; refused where that
    /// choice depends on the order of handles of one packed value, which memory addresses decide
    /// in NCBI BLAST+. Of several that `id` matches by its name alone: refused. `None` where no loaded
    /// sequence has it.
    fn loaded_sequence(
        &self,
        scope: &ScopeBioseqs<'_, '_>,
        subjects: &[SubjectSource],
        id: &ParsedSeqId,
    ) -> std::result::Result<Option<LoadedFrom>, Cow<'static, str>> {
        if let Some(at) = self.loaded_ids.first_holding(id) {
            return Ok(Some(self.loaded[at]));
        }
        match self.loaded_ids.finds(id) {
            None => return Ok(None),
            // Found by a weak key alone (no load holds `id` itself), which the exact rule of the
            // pair narrows (`loaded_find`).
            Some(Finds::One(at)) => {
                let held = self.ids(scope, subjects, self.loaded[at]);
                return Ok(self
                    .loaded_finds(scope, subjects, held, id)?
                    .then_some(self.loaded[at]));
            }
            Some(Finds::Several) => {}
        }
        if !bare_accession(id) {
            return Err(Cow::Borrowed(
                "a query id that two loaded database sequences match, by an id that is \
                        not an accession without a version",
            ));
        }
        // The ids by which the loaded sequences hold the accession (`GetMatchingHandles`), each
        // with the first loaded of its holders (`x_FindBestTSE` of that id). The key store keeps
        // only a key's first sequence (`ScopeIndex`), so the loads are walked here in their order:
        // only those that the id matches weakly hold an id that `loaded_find` takes, as no load
        // holds the id itself.
        let loaded = self.loaded.iter().enumerate().flat_map(|(at, &from)| {
            let ids = self.ids(scope, subjects, from).iter();
            ids.map(move |id_held| (at, id_held))
        });
        let finds = |id_held: &ParsedSeqId| {
            self.loaded_finds(scope, subjects, std::slice::from_ref(id_held), id)
        };
        Ok(loaded_choice(loaded, finds)?.map(|at| self.loaded[at]))
    }

    /// Whether the subject `hit` is the one that NCBI's scope of a report without the prefetch
    /// gives for `id`, a further Seq-align subject id of its hit that several loaded database
    /// sequences match by a name alone: the last loaded of them. That choice goes by the
    /// handles' addresses: NCBI BLAST+ 2.17.0 took this one in the ten cells probed (rows
    /// `d75_nna2_5_np`, `d75_nnb2_5_np`, `d75_nnd_5_np`), so no other answer is given.
    fn last_by_name(
        &mut self,
        scope: &ScopeBioseqs<'_, '_>,
        subjects: &Subjects<'_>,
        id: &ParsedSeqId,
        hit: usize,
    ) -> bool {
        self.load_subjects(scope, subjects);
        if bare_accession(id)
            || own_key_joins_unlinked(id)
            || self.loaded_ids.first_holding(id).is_some()
            || !matches!(self.loaded_ids.finds(id), Some(Finds::Several))
        {
            return false;
        }
        for &from in self.loaded.iter().rev() {
            let held = self.ids(scope, &subjects.sources, from);
            match self.loaded_finds(scope, &subjects.sources, held, id) {
                Ok(true) => return matches!(from, LoadedFrom::Subject(at) if at == hit),
                Ok(false) => {}
                Err(_) => return false,
            }
        }
        false
    }

    /// The Bioseq that NCBI's scope of a report without the prefetch and without a database gives
    /// for `id`, a further Seq-align subject id of a hit: the answer that it keeps for the id's
    /// handle, else of the `-subject` Bioseqs loaded so far (`found_bioseq`). `None` where none
    /// matches it, and for an id whose own keys join handles that NCBI does not match
    /// (`own_key_joins_unlinked`).
    fn loaded_subject(
        &mut self,
        scope: &ScopeBioseqs<'_, 'r>,
        subjects: &Subjects<'_>,
        id: &ParsedSeqId,
    ) -> std::result::Result<Option<LoadedSubject>, Cow<'static, str>> {
        if own_key_joins_unlinked(id) {
            return Ok(None);
        }
        self.load_subjects(scope, subjects);
        // Not for a local id, whose key joins two handles (`lcl id 5` and `lcl str "5"`).
        let key = FoundKey::of(id).filter(|_| !matches!(id, ParsedSeqId::Local(_)));
        if let Some(key) = &key {
            if let Some(&at) = self.subject_found.get(key) {
                let held = !matches!(subjects.sources[at], SubjectSource::NoBioseq(_));
                return Ok(held.then_some(LoadedSubject::Subject(at)));
            }
        }
        let loaded = |at: usize| subjects.subject_of_bioseq(scope, at).is_some();
        let found = found_bioseq(scope, loaded, id)?;
        Ok(found.map(LoadedSubject::Bioseq))
    }
}

// NCBI reference (598d8ae6): c++/src/objmgr/scope_info.cpp:865-882, 919-938
/// The `-subject` Bioseq that NCBI's scope finds for `id` among those that are `loaded` (by
/// index), those that the Seq-aligns found so far: the one that holds it, else by a weak match (`loaded_choice`); of
/// the holders of one handle the first added (NCBI BLAST+ 2.17.0, rows `d75_two2_5_np`,
/// `d75_bare_5_np`).
fn found_bioseq(
    scope: &ScopeBioseqs<'_, '_>,
    loaded: impl Fn(usize) -> bool,
    id: &ParsedSeqId,
) -> std::result::Result<Option<usize>, Cow<'static, str>> {
    one_end(&found_bioseqs(scope, loaded, id)?)
}

/// `found_bioseq`, with every Bioseq that NCBI's scope may find where memory addresses decide.
fn found_bioseqs(
    scope: &ScopeBioseqs<'_, '_>,
    loaded: impl Fn(usize) -> bool,
    id: &ParsedSeqId,
) -> std::result::Result<Vec<usize>, Cow<'static, str>> {
    let subjects = scope.subjects;
    let mut found = scope.matched_holders(id);
    found.retain(|&at| loaded(at));
    let ids = || {
        let found = found.iter();
        found.flat_map(move |&at| subjects[at].ids().map(move |id| (at, id)))
    };
    if let Some((at, _)) = ids().find(|(_, held)| one_handle(held, id)) {
        return Ok(vec![at]);
    }
    let registered = || subjects.iter().flat_map(|bioseq| bioseq.ids());
    loaded_ends(ids(), |held| {
        let held = std::slice::from_ref(held);
        loaded_match(scope, held, registered, id, subject_unsure)
    })
}

/// `seqid::relation::loaded_find` of `id` in a sequence of the ids `held`, with the handles of
/// the ids `registered` and the run's now: refused with the words `unsure` where those decide and
/// are not known.
fn loaded_match<'a, I: Iterator<Item = &'a ParsedSeqId>>(
    scope: &ScopeBioseqs<'_, '_>,
    held: &[ParsedSeqId],
    registered: impl Fn() -> I,
    id: &ParsedSeqId,
    unsure: impl FnOnce() -> Cow<'static, str>,
) -> std::result::Result<bool, Cow<'static, str>> {
    match scope.with_blockers(|blockers| loaded_find(held, registered, id, blockers)) {
        LoadedFind::Found => Ok(true),
        LoadedFind::NotFound => Ok(false),
        LoadedFind::Unsure => Err(unsure()),
    }
}

/// Whether `id` matches the id `held` of a `-subject` Bioseq (`loaded_match`), or LOSAT does not
/// know it.
fn may_match(scope: &ScopeBioseqs<'_, '_>, held: &ParsedSeqId, id: &ParsedSeqId) -> bool {
    let registered = || scope.subjects.iter().flat_map(|bioseq| bioseq.ids());
    let held = std::slice::from_ref(held);
    loaded_match(scope, held, registered, id, subject_unsure).unwrap_or(true)
}

/// LOSAT's refusal of an id for which NCBI's scope finds a loaded Bioseq that is not LOSAT's
/// (`Subjects::refuse_loaded_match`, `Subjects::end_query`).
pub(super) fn loaded_match_refusal(formats: FormatsName) -> anyhow::Error {
    refused_in(
        formats,
        "a subject id that matches another -subject Bioseq, which an earlier hit loaded",
    )
}

/// LOSAT's reason where NCBI's scope finds no one query Bioseq for a display id.
pub(super) const SEVERAL_QUERIES: &str =
    "a display id that names several query Bioseqs of the request";

/// The title of a hit's line in the description table (`DisplayFinds::described`).
#[derive(Debug, PartialEq, Eq)]
pub(super) enum Described {
    /// The hit's own Bioseq's.
    Own,
    /// That of another Bioseq of the request.
    By(BioseqKey),
    /// That of the hit's own Bioseq or of one of these: refused where the titles differ, as NCBI
    /// BLAST+'s answer is not known (no probe).
    Unsure(Vec<BioseqKey>),
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:432-433, 497-498
// NCBI reference (598d8ae6): c++/src/objmgr/scope_info.cpp:865-882, 919-938
/// What NCBI's scope has found of an object without a database when a description table looks a
/// hit's title up again, by the display id of the hit's Bioseq: the Bioseqs loaded so far, of
/// which it finds the first added (`ScopeBioseqs::request_bioseqs`), and the answer that it keeps
/// for each id (NCBI BLAST+ 2.17.0 on 900 generated archives of nucleotides and 300 of proteins;
/// rows `d75_two2_0`, `d75_abc_0`, `d75_ttb_0`, `d75_tte_0`).
#[derive(Default)]
pub(super) struct DisplayFinds {
    loaded: FxHashSet<ScopeSequence>,
    found: FxHashMap<FoundKey, BioseqKey>,
    /// The ids for which the scope keeps one of several Bioseqs, LOSAT does not know which.
    ties: FxHashMap<FoundKey, Vec<BioseqKey>>,
    /// Where the order of the reads is not modelled: the sequences loaded before the first of
    /// them, and all that the object can load.
    unordered: Option<[FxHashSet<ScopeSequence>; 2]>,
}

impl DisplayFinds {
    /// The finds of an object whose queries are Bioseqs, after the prefetch of the `answers` (of
    /// every Seq-align subject id; where they are not known, no order of the reads is), or `None`
    /// where each display id of `subjects` is of one Bioseq of the request and the scope keeps no
    /// other for one (`Subjects::shown_by`, `Subjects::keeps_bioseqs`).
    pub(super) fn of(
        scope: &ScopeBioseqs<'_, '_>,
        subjects: &Subjects<'_>,
        answers: Answers,
    ) -> Option<Self> {
        let mut finds = DisplayFinds::default();
        let mut sources = subjects.sources.iter();
        if subjects.shown_by.is_empty()
            && !subjects.keeps_bioseqs(scope)
            && !sources.any(|source| Self::display_shared(scope, source))
        {
            return None;
        }
        match answers {
            Answers::NoneKept => {}
            Answers::Every => {
                for (id, at) in &subjects.keys {
                    if let Some(source) = subjects.sources.get(*at) {
                        finds.read(scope, id, source);
                    }
                }
                for (id, source) in &subjects.unread_finds {
                    finds.read(scope, id, source);
                }
            }
            Answers::Unknown => finds.set_unordered(scope, subjects),
        }
        Some(finds)
    }

    /// The display id of a Bioseq: its first best id by `WorstRank`.
    fn display_id(bioseq: Bioseq<'_>) -> Option<&'_ ParsedSeqId> {
        crate::seqid::rank::find_best(bioseq.ids(), crate::seqid::rank::text_score)
    }

    /// Whether another Bioseq of the request can be found for the display id of `source`.
    fn display_shared(scope: &ScopeBioseqs<'_, '_>, source: &SubjectSource) -> bool {
        let Some(own) = BioseqKey::of_subject(source).map(|key| key.bioseq(scope)) else {
            return false;
        };
        let Some(display) = Self::display_id(own) else {
            return false;
        };
        scope
            .request_bioseqs(display, |_| true)
            .map_or(true, |holders| {
                let mut places = holders.iter().map(|found| found.bioseq(scope).place());
                places.any(|place| place != own.place())
            })
    }

    /// The reads of the object come in an order that is not modelled (a sort, a count that cuts a
    /// query's hits, psiblast; `Answers::Unknown`): `described` then answers only what no order
    /// changes. The first call stays.
    pub(super) fn set_unordered(&mut self, scope: &ScopeBioseqs<'_, '_>, subjects: &Subjects<'_>) {
        if self.unordered.is_none() {
            let object = subjects.sources.iter().map(|source| source.sequence(scope));
            let object = object.chain(self.loaded.iter().cloned());
            self.unordered = Some([self.loaded.clone(), object.collect()]);
        }
    }

    /// The read of the Seq-align subject id `id`, which found `source`.
    pub(super) fn read(
        &mut self,
        scope: &ScopeBioseqs<'_, '_>,
        id: &ParsedSeqId,
        source: &SubjectSource,
    ) {
        if let Some(key) = BioseqKey::of_subject(source) {
            self.note(id, source.sequence(scope), key);
        }
    }

    /// The read of the Seq-align subject id `id` in the alignments of a query, for which LOSAT
    /// found the subject `index`: NCBI's scope can keep another Bioseq (`Subjects::shown_by`).
    pub(super) fn read_further(
        &mut self,
        scope: &ScopeBioseqs<'_, '_>,
        id: &ParsedSeqId,
        subjects: &Subjects<'_>,
        index: usize,
    ) {
        match (subjects.kept_other(id), FoundKey::of(id)) {
            (Some(&[other]), _) => self.read(scope, id, &SubjectSource::Bioseq(other)),
            (Some(others), Some(key)) => {
                let others = others.iter().map(|&other| BioseqKey::Subject(other));
                self.ties.entry(key).or_insert_with(|| others.collect());
            }
            _ => self.read(scope, id, &subjects.sources[index]),
        }
    }

    fn note(&mut self, id: &ParsedSeqId, sequence: ScopeSequence, key: BioseqKey) {
        self.loaded.insert(sequence);
        if let Some(id) = FoundKey::of(id) {
            self.found.entry(id).or_insert(key);
        }
    }

    /// Whose title the line of a hit of `source` has, read just before.
    pub(super) fn described(
        &mut self,
        scope: &ScopeBioseqs<'_, '_>,
        source: &SubjectSource,
    ) -> std::result::Result<Described, &'static str> {
        let Some(own) = BioseqKey::of_subject(source) else {
            return Ok(Described::Own);
        };
        let Some(display) = Self::display_id(own.bioseq(scope)) else {
            return Ok(Described::Own);
        };
        let key = FoundKey::of(display);
        let kept = key.as_ref().and_then(|key| self.found.get(key)).copied();
        let tie = key.as_ref().and_then(|key| self.ties.get(key));
        if let Some(holders) = tie.filter(|_| kept.is_none()) {
            return Ok(Described::Unsure(holders.clone()));
        }
        let loaded = |sequence: &ScopeSequence| self.loaded.contains(sequence);
        let found = match kept {
            Some(found) => found,
            None => match scope.request_bioseqs(display, loaded)?.first() {
                Some(&found) => found,
                None => return Ok(Described::Own),
            },
        };
        if let Some(key) = key {
            self.found.entry(key).or_insert(found);
        }
        let is_query = |key: BioseqKey| matches!(key, BioseqKey::Query(_));
        if let Some([start, object]) = self.unordered.as_ref().filter(|_| !is_query(found)) {
            let holders = scope.request_bioseqs(display, |sequence| object.contains(sequence))?;
            // Settled: the first added of all is loaded before every table.
            let first = holders.first().map(|first| first.bioseq(scope).place());
            let settled = first.is_none_or(|first| {
                first == found.bioseq(scope).place()
                    && (holders.len() == 1 || start.contains(&ScopeSequence::Bioseq(first)))
            });
            if !settled {
                return Ok(Described::Unsure(holders));
            }
        }
        let [own_bioseq, other] = [own, found].map(|key| key.bioseq(scope));
        if own_bioseq.place() == other.place() {
            return Ok(Described::Own);
        }
        // Not probed: a find by a weak match that no read before made (row `d75_ka004_0_np`).
        let held = || with_handle_key(display, |handle| holds_handle(other, handle));
        if kept.is_none() && !held().unwrap_or(false) {
            return Ok(Described::Unsure(vec![found]));
        }
        Ok(Described::By(found))
    }
}

/// The query Bioseq that NCBI's scope finds for the subject id `id` of the own keys `own`, before
/// any other data source; refused where several hold it.
fn query_source(
    inputs: &ObjectInputs<'_>,
    scope: &ScopeBioseqs<'_, '_>,
    own: &OwnKeys,
    id: &ParsedSeqId,
) -> Result<Option<SubjectSource>> {
    match scope.queries_holding_own(own, id) {
        Some(Finds::One(query)) => Ok(Some(SubjectSource::Query(query))),
        Some(Finds::Several) => Err(refused_in(
            inputs.formats(),
            "a subject id that names several query Bioseqs of the request",
        )),
        None => Ok(None),
    }
}

/// The holder that NCBI's scope takes for an id that no loaded sequence holds itself, of `loaded`
/// (the ids of the loaded sequences, each with its holder): NCBI walks those that the id `finds`
/// in their handles' order and takes each one that the id before is not better than
/// (`weak_match_choice`), with the first holder of each handle. `None` where it finds none.
fn loaded_choice<'a, T: Copy + PartialEq>(
    loaded: impl Iterator<Item = (T, &'a ParsedSeqId)>,
    finds: impl Fn(&ParsedSeqId) -> std::result::Result<bool, Cow<'static, str>>,
) -> std::result::Result<Option<T>, Cow<'static, str>> {
    one_end(&loaded_ends(loaded, finds)?)
}

/// Every holder that `loaded_choice` may take: several where the memory addresses decide.
fn loaded_ends<'a, T: Copy + PartialEq>(
    loaded: impl Iterator<Item = (T, &'a ParsedSeqId)>,
    finds: impl Fn(&ParsedSeqId) -> std::result::Result<bool, Cow<'static, str>>,
) -> std::result::Result<Vec<T>, Cow<'static, str>> {
    let mut held: Vec<(&ParsedSeqId, T)> = Vec::new();
    for (at, id_held) in loaded {
        if finds(id_held)? && !held.iter().any(|&(other, _)| one_handle(other, id_held)) {
            held.push((id_held, at));
        }
    }
    Ok(weak_match_ends(&held).into_iter().flatten().collect())
}

/// The one holder of `ends` (`loaded_ends`), refused where there are several.
fn one_end<T: Copy>(ends: &[T]) -> std::result::Result<Option<T>, Cow<'static, str>> {
    match ends {
        [] => Ok(None),
        &[holder] => Ok(Some(holder)),
        _ => Err(Cow::Borrowed(
            "a query id that two loaded database sequences match, by an accession without a \
             version, where NCBI BLAST+'s choice between them depends on memory addresses",
        )),
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:258
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:2302
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1262-1268
// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:844-847
// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:727-752
/// How a report reads a subject's Bioseq ([`SubjectSource::builds_deflines`]).
#[derive(Clone, Copy)]
pub(super) enum SubjectRead<'s, 'b, 'r> {
    /// It loads the Bioseq alone: the prefetch, SAM, a table's row without a field that reads
    /// the definition lines (`TabularSpec::reads_defline`), the merged alignment display of
    /// outfmt 1 to 4 but where `Extracts` says.
    Loads,
    /// It also extracts the Bioseq's binary definition lines (`CSeqDB::ExtractBlastDefline`), a
    /// request Bioseq's from the Bioseqs of the scope: the pairwise report's description table,
    /// the alignment display of outfmt 0 (at a hit's heading, and under `-html` at each Seq-align
    /// of a local subject id whose subject row it reaches), that of outfmt 1 to 4 only under
    /// `-html` for a hit whose row in that view has a local id, the id through which the view
    /// first reached its Bioseq
    /// (`pairwise::note_shown_subjects_read`), a table's row with a field that reads them, the XML
    /// and JSON reports, the organism report.
    Extracts(&'s ScopeBioseqs<'b, 'r>),
}

/// Where a subject of the object's rows comes from.
pub(super) enum SubjectSource {
    /// A database sequence: its OID, ordinal id and header.
    Database {
        oid: u32,
        ordinal: u32,
        header: ReportedHeader,
    },
    /// The request's `-subject` Bioseq at this index.
    Bioseq(usize),
    // NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:291, 486
    /// The query Bioseq at this index, which NCBI's scope finds before a database sequence or a
    /// `-subject` Bioseq of the same id (`ScopeBioseqs`): a self-hit of a search whose query ids
    /// are the subject's.
    Query(usize),
    // NCBI reference (598d8ae6): c++/src/objtools/data_loaders/genbank/dispatcher.cpp:261-266
    /// A Seq-align id that no Bioseq of the request and no database sequence holds and for which
    /// NCBI asks no server (`asks_no_server`): NCBI's scope gets no Bioseq for it
    /// (`ParsedSubject::no_bioseq`, whose `empty_handle` the reports' empty-handle branches
    /// read). Also a Seq-align id whose lookup in the database throws on the id itself
    /// (`SubjectSource::thrown`): its subject's `ParsedSubject::lookup_throws` gives the exception.
    NoBioseq(Arc<ParsedSubject>),
}

/// The subject of the Seq-align id `id` whose lookup throws `exception` on the id itself
/// ([`SubjectSource::thrown`]; under another text of the id, `pairwise`'s `run_parsed`).
pub(super) fn thrown_subject(
    id: &ParsedSeqId,
    exception: crate::ncbi_exception::NcbiException,
) -> ParsedSubject {
    ParsedSubject::no_bioseq(id.clone()).resolved(crate::report::db_subject::ScopeResolution {
        found: Some(crate::report::db_subject::FoundInstead::ThrowsOnId(
            exception,
        )),
        ..Default::default()
    })
}

impl SubjectSource {
    // NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:392-395
    // NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:406
    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1067-1068
    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1195-1263
    /// Whether the report's read `read` of the subject builds the class of NCBI's definition lines
    /// (`LoaderRun::note_subject_read`): every read of a database sequence, whose definition
    /// lines the database's loader builds; a read that extracts the binary definition lines
    /// ([`SubjectRead::Extracts`]) of a query Bioseq or a `-subject` Bioseq that holds them
    /// (`writedb::deflines::request_deflines_field`, the object that
    /// `CSeqDB::ExtractBlastDefline` deserializes for any handle: `ScopeBioseqs::deflines_field`).
    /// The loader finds no OID for an id that no Bioseq holds and loads nothing for it, and the
    /// scope gives a query Bioseq or a `-subject` Bioseq without the loader. Inlined into each
    /// asker, as a table asks it at each row (`held_in`).
    #[inline(always)]
    pub(super) fn builds_deflines(&self, read: SubjectRead<'_, '_, '_>) -> bool {
        match (self, read) {
            (SubjectSource::Database { .. }, _) => true,
            (SubjectSource::Bioseq(_) | SubjectSource::Query(_), SubjectRead::Extracts(scope)) => {
                self.held_in(scope)
            }
            (SubjectSource::Bioseq(_) | SubjectSource::Query(_), SubjectRead::Loads)
            | (SubjectSource::NoBioseq(_), _) => false,
        }
    }

    /// Whether the subject is a query Bioseq or a `-subject` Bioseq without binary definition
    /// lines (`ScopeBioseqs::deflines_field`).
    pub(super) fn is_bioseq_without_deflines(&self, scope: &ScopeBioseqs<'_, '_>) -> bool {
        matches!(self, SubjectSource::Bioseq(_) | SubjectSource::Query(_)) && !self.held_in(scope)
    }

    /// Whether the id of a subject that LOSAT gives no Bioseq (`NoBioseq`) names `-subject`
    /// Bioseqs, several (`Subjects::source_for`).
    pub(super) fn is_one_of_several(&self, scope: &ScopeBioseqs<'_, '_>) -> bool {
        let SubjectSource::NoBioseq(subject) = self else {
            return false;
        };
        let id = subject.alignment_id();
        !matches!(scope.subjects_holding(&OwnKeys::of(id), id), Ok(None))
    }

    /// Whether the query Bioseq or `-subject` Bioseq of this source holds binary definition lines
    /// (`ScopeBioseqs::deflines_field`; one whose descriptors LOSAT refuses holds them too: NCBI
    /// reads its descriptors there). Not inlined, so that [`Self::builds_deflines`], which a table
    /// asks at each row, decides a read that loads the subject alone or reads a database sequence
    /// in line (out of line, that call cost a table of 500 rows that reads no definition line
    /// 9,000 instructions).
    #[inline(never)]
    fn held_in(&self, scope: &ScopeBioseqs<'_, '_>) -> bool {
        scope.deflines_field(self).is_some()
    }

    /// The subject of the Seq-align id `id` that no Bioseq of the request and no database
    /// sequence holds (the caller's lookups): [`SubjectSource::NoBioseq`] where NCBI asks no
    /// server for it (`asks_no_server`), `None` where it asks NCBI's servers.
    fn no_bioseq(id: &ParsedSeqId) -> Option<SubjectSource> {
        asks_no_server(id).then(|| Self::unheld(id)).flatten()
    }

    /// The subject of the id `id` that no sequence holds, whoever NCBI asks for it; `None` for an
    /// id without a key (`FoundKey::of`).
    fn unheld(id: &ParsedSeqId) -> Option<SubjectSource> {
        FoundKey::of(id)
            .is_some()
            .then(|| SubjectSource::NoBioseq(Arc::new(ParsedSubject::no_bioseq(id.clone()))))
    }

    // NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:393
    // NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:760-786
    /// The subject of the Seq-align id `id` whose lookup in the database throws `exception` on the
    /// id itself (`LoaderOid::Throws`): NCBI's scope gets no Bioseq for it, as for a subject of
    /// [`SubjectSource::no_bioseq`], and each load of it throws (`ParsedSubject::lookup_throws` of
    /// `FoundInstead::ThrowsOnId`): the prefetch writes its warning (`Subjects::prefetch`),
    /// outfmt 0 to 4 end where the alignments load it (`pairwise`'s `HitLoads::of_throws`), XML2
    /// and JSON leave the query's report there (`SubjectNames::of_lookup_throw`), the tables write
    /// the rows of a load that throws (`SubjectValues::thrown`) and end where a row reads it after
    /// the subject block (`PrePass::row`), SAM ends at the subject's first record
    /// (`sam_archive`'s `HandleThrows`), and the others write the empty handle (NCBI BLAST+
    /// 2.17.0, line DBID pig-bf-throws).
    fn thrown(id: &ParsedSeqId, exception: crate::ncbi_exception::NcbiException) -> SubjectSource {
        SubjectSource::NoBioseq(Arc::new(thrown_subject(id, exception)))
    }

    /// The exception that each load of the source throws (`SubjectSource::thrown`), `None` for
    /// every other source: `ParsedSubject::lookup_throws` of a subject that no Bioseq holds,
    /// whose only throw is the lookup's on the id itself (`ParsedSubject::throws_on_id`, the
    /// owner of that arm; `database_sequence_of` refuses a lookup that fails on a file), borrowed
    /// for the rows' values (`SubjectValues::thrown`).
    pub(super) fn load_throws(&self) -> Option<&crate::ncbi_exception::NcbiException> {
        match self {
            SubjectSource::NoBioseq(subject) => subject.throws_on_id(),
            _ => None,
        }
    }

    /// Whether each load of the source is a Bioseq of its own (`Subjects::subject_index`): a
    /// database sequence with parsed Seq-ids, whose loads can come by several ids.
    fn is_own_load(&self) -> bool {
        matches!(
            self,
            SubjectSource::Database {
                header: ReportedHeader::Parsed(_),
                ..
            }
        )
    }

    /// The sequence of the source in the scope `scope` (`ScopeSequence`). A database sequence's
    /// Bioseq has the definition line that its load's id finds (`ParsedSubject::bioseq_line`);
    /// two loads by one line are two Bioseqs of one `ScopeSequence` (`is_own_load`).
    fn sequence(&self, scope: &ScopeBioseqs<'_, '_>) -> ScopeSequence {
        match self {
            SubjectSource::Database {
                ordinal, header, ..
            } => ScopeSequence::Database {
                ordinal: *ordinal,
                line: match header {
                    ReportedHeader::Parsed(subject) => subject.bioseq_line(),
                    ReportedHeader::Stored(_) => 0,
                },
            },
            SubjectSource::Bioseq(at) => ScopeSequence::Bioseq(scope.subjects[*at].place()),
            SubjectSource::Query(at) => scope.queries[*at].scope_sequence(),
            SubjectSource::NoBioseq(subject) => ScopeSequence::Unresolved(
                FoundKey::of(subject.alignment_id()).expect("an id of `SubjectSource::unheld`"),
            ),
        }
    }

    // NCBI reference (598d8ae6): c++/include/objmgr/bioseq_handle.hpp:860-863
    // NCBI reference (598d8ae6): c++/include/objects/seq/Seq_inst.hpp:97-100
    /// Whether the Bioseq that NCBI's scope finds for the source is a protein (`IsProtein`: its
    /// molecule is `aa`, so not for `other` or none), the one owner of a subject row's molecule
    /// in the reports that read it (`CAlnMixSeq::m_IsAA`): a database's sequence type, a
    /// `-subject` Bioseq's (`subjects`) or a query Bioseq's (`queries`) `Seq-inst.mol`, which can
    /// be of another kind than the program's subjects (a query's: `QueryEntry::found_protein`).
    pub(super) fn found_protein(
        &self,
        subjects: &[Bioseq<'_>],
        queries: &[QueryEntry<'_>],
        db: Option<&SeqDb>,
    ) -> bool {
        match *self {
            SubjectSource::Database { .. } => {
                db.expect("a database subject").seqtype() == SeqType::Protein
            }
            SubjectSource::Bioseq(at) => bioseq_aa(subjects[at]),
            SubjectSource::Query(at) => queries[at].found_protein(),
            // No Bioseq for the scope to find; left out of the sections (`section_hsps`).
            SubjectSource::NoBioseq(_) => false,
        }
    }

    /// Whether the subject is the sequence of NCBI's scope that `query` is (one Bioseq to
    /// `CAlnMix`, `x_IdentifyAlnMixSeq`): a query Bioseq among its own subjects, a query
    /// location's database sequence or `-subject` Bioseq as a subject.
    pub(super) fn is_sequence_of(
        &self,
        scope: &ScopeBioseqs<'_, '_>,
        query: &QueryEntry<'_>,
    ) -> bool {
        self.sequence(scope) == query.scope_sequence()
    }
}

/// The database sequences of the subjects `sources` as NCBI loads them, in their order: each
/// `(ordinal id, parsed Seq-ids)` ([`database_load`]).
pub(super) fn database_loads(
    sources: &[SubjectSource],
) -> impl Iterator<Item = (u32, Option<&crate::report::db_subject::ParsedSubject>)> + '_ {
    sources.iter().filter_map(database_load)
}

/// The database sequence of the subject `source` as NCBI loads it: `(ordinal id, parsed Seq-ids)`;
/// `None` for a subject that is not in the database.
pub(super) fn database_load(
    source: &SubjectSource,
) -> Option<(u32, Option<&crate::report::db_subject::ParsedSubject>)> {
    match source {
        SubjectSource::Database {
            ordinal, header, ..
        } => Some((
            *ordinal,
            match header {
                ReportedHeader::Parsed(subject) => Some(&**subject),
                ReportedHeader::Stored(_) => None,
            },
        )),
        SubjectSource::Bioseq(_) | SubjectSource::Query(_) | SubjectSource::NoBioseq(_) => None,
    }
}

/// Where NCBI loads the database subjects of an object ([`load_texts_of`]).
#[derive(Clone, Copy, PartialEq, Eq)]
pub(super) enum LoadsAt {
    /// blast_formatter's prefetch, which loads every Seq-align's subject at once
    /// (`common::database::formatter_prefetch_texts`).
    Prefetch,
    /// The reads of the report, one by one in their order (`common::database::prefetch_messages`),
    /// where the prefetch is off (`PRE_FETCH_SEQS_LIMIT`).
    Reads,
}

/// NCBI's texts of the taxonomy database at the loads of the database subjects `sources` (each
/// once, in the order of their first Seq-align) where `at` loads them, for every format of the
/// object (the one owner of these texts: tabular, pairwise, SAM and the organism report). Empty
/// without a database.
pub(super) fn load_texts_of(
    inputs: &ObjectInputs<'_>,
    sources: &[SubjectSource],
    at: LoadsAt,
) -> Result<Vec<u8>> {
    let Some((_, db)) = inputs.database else {
        return Ok(Vec::new());
    };
    match at {
        LoadsAt::Prefetch => crate::algorithm::common::database::formatter_prefetch_texts(
            db,
            inputs.taxdb,
            database_loads(sources),
            PROGRAM,
        ),
        LoadsAt::Reads => prefetch_messages(db, inputs.taxdb, database_loads(sources), PROGRAM),
    }
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:658-690
/// NCBI's texts of the loads of the database subjects where the prefetch is off: the report loads
/// a subject at its first read, once per run, as the scope keeps the sequence. `reads`: the
/// indexes in `sources` of the subjects that the report reads, in the order of its reads; each read
/// of the result is a subject's first (`subject` its index), in that order
/// (`common::database::subject_read_texts`; `rows`: which reads look their taxid up).
pub(super) fn first_read_texts(
    db: &SeqDb,
    taxdb: &TaxdbRun,
    reads: impl IntoIterator<Item = usize>,
    sources: &[SubjectSource],
    rows: crate::algorithm::common::database::RowLookups,
) -> Result<crate::report::query_warnings::QueryReads> {
    let mut read = vec![false; sources.len()];
    let loads = reads.into_iter().filter_map(|subject| {
        if std::mem::replace(read.get_mut(subject)?, true) {
            return None;
        }
        let (ordinal, parsed) = database_load(&sources[subject])?;
        Some((u32::try_from(subject).ok()?, ordinal, parsed))
    });
    crate::algorithm::common::database::subject_read_texts(
        db,
        taxdb,
        loads,
        (rows, &crate::algorithm::common::database::nothing_found),
        PROGRAM,
    )
}

/// What a subject's admission notes of its load (`Subjects::subject_index`).
#[derive(Clone, Copy, PartialEq, Eq)]
enum Note {
    /// The load (`LoaderRun::note_source`) and its definition lines' ids in the handles
    /// (`ScopeBioseqs::note_load`).
    Load,
    /// The load; not the handles: the prefetch's pieces noted them before.
    Noted,
    /// Nothing yet: NCBI's report does not look the hit up, so does not load it
    /// (`Subjects::index_unread`).
    Unread,
}

/// How a report asks for the subject of a Seq-align id (`Subjects::index_by`).
enum Asked<'a, 'r> {
    /// A row or a hit's first id (`Subjects::index_of`).
    Read,
    /// Without the prefetch, a further id of a hit: the hit's first id and its subject, and the
    /// sequences loaded so far (`Subjects::index_in_hit`).
    InHit(&'a ParsedSeqId, Option<usize>, &'a mut QueryLookups<'r>),
    /// Without a database, a row that shows nothing of its subject
    /// (`TabularSpec::shows_no_subject`): a subject without a Bioseq (`SubjectSource::NoBioseq`)
    /// also where NCBI asks its servers for the id, or several Bioseqs hold it: the row shows
    /// neither the answer nor the pick (rows `d75_neg1_6q`, `d75_xlr_6q_np`). Kept apart from the
    /// ids that a row reads (`index_unread`).
    Unshown,
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:1079-1131
/// When NCBI's report reads a Seq-align subject id that a driver looks up in the archive's order
/// (`Subjects::index_when`). The pairwise report's description table reads the first id of each of
/// its hits before the alignments read any other id of the query.
#[derive(Clone, Copy, Default, PartialEq, Eq)]
pub(super) enum When {
    /// After the ids that the driver looked up before it, or in the query's description table.
    #[default]
    InTurn,
    /// In the query's alignments, after its description table (`Subjects::end_query`).
    Alignments,
    /// As `Alignments`, where the report shows of the id's Bioseq only its letters: a further id
    /// of a hit at `-outfmt 0`.
    Letters,
    /// Never, or nothing of what it finds is shown: a further id of a hit that only the description
    /// table shows.
    Never,
    /// Nothing of what it finds is shown, whichever `-subject` Bioseq that is: several are no
    /// refusal, no Bioseq is one as elsewhere (a subject that the organism report drops).
    Dropped,
    /// In the order that a sort gives the hits of the query, where the driver does not follow it.
    Sorted,
    /// In turn, the driver following NCBI's order over all of the query's reads
    /// (`ReadHits::load_in_order`): an id finds the loaded `-subject` Bioseq that NCBI's scope
    /// finds for it (`Subjects::loaded_before`). `letters`: a read that shows only letters, as
    /// `Letters`.
    Ordered { letters: bool },
    /// In an order of the report's own, that of the SAM records (`Subjects::record_read`).
    Unordered,
}

impl When {
    /// Whether the driver does not know the order of the reads.
    fn is_unordered(self) -> bool {
        matches!(self, When::Sorted | When::Unordered)
    }
}

/// What a report shows of the subject of an id (`Subjects::source_for`).
#[derive(Clone, Copy, PartialEq, Eq)]
pub(super) enum Shown {
    /// The subject, or something that depends on it.
    Subject,
    /// Nothing (`TabularSpec::shows_no_subject`).
    Nothing,
}

/// Whose title the description line of a hit writes (`Subjects::hit_title`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum TitleOf {
    /// The hit's subject's, as its record has it.
    Own,
    /// That of the subject's sequence by this definition line.
    Line(usize),
    /// Another subject's, by its index.
    Subject(usize),
    /// A query Bioseq's of the request.
    Query(usize),
}

/// The second lookup of a hit's description line (`Subjects::hit_title`).
#[derive(Clone, Debug, PartialEq, Eq)]
pub(super) struct HitTitle {
    pub(super) of: TitleOf,
    /// The subject whose Bioseq the scope held for the display id, where one is.
    pub(super) held: Option<usize>,
    /// The display id where the lookup loaded a Bioseq by it.
    pub(super) loaded: Option<ParsedSeqId>,
}

impl HitTitle {
    /// The title of the subject's own record, by no lookup that a load can answer otherwise.
    const OWN: Self = HitTitle {
        of: TitleOf::Own,
        held: None,
        loaded: None,
    };
}

/// What a read of a hit's Seq-align id finds (`Subjects::loaded_source`).
enum Loaded {
    /// The subject whose Bioseq the scope held for the id.
    Held(usize),
    /// A sequence to admit; with a Bioseq that the scope held and no subject is, its sequence.
    Admit(SubjectSource, Option<ScopeSequence>),
}

/// The object's subjects in the order of their loads (the prefetch's pass, `Subjects::prefetch`,
/// then the rows' first Seq-align of each), with the Seq-align subject ids
/// found for each, and the database's lookup and header reader kept open for the object.
#[derive(Default)]
pub(super) struct Subjects<'db> {
    pub(super) sources: Vec<SubjectSource>,
    /// The Seq-align subject ids found, each with its subject index, by position.
    keys: Vec<(ParsedSeqId, usize)>,
    /// The position in `keys` of each id. Ids are one key where they are equal: two ids that
    /// NCBI's scope may find as two sequences (`gb|X|` and `gb|X.1|`) are never one.
    key_at: FxHashMap<ParsedSeqId, usize>,
    /// The ids that another text of their handle answered (`handle_answer`).
    other_texts: FxHashSet<ParsedSeqId>,
    /// The subject index of each sequence (`SubjectSource::sequence`); of a database sequence's
    /// line, the subject loaded first, which stands for every load by that line where the scope's
    /// index gives one of them for an id that is not asked of the loader (`loaded_source`): each
    /// load is a Bioseq of its own (`subject_index`).
    by_sequence: FxHashMap<ScopeSequence, usize>,
    /// The subject index that the first id of each handle found, of the handles that a database
    /// sequence was found by and of the ids that a database finds by their text (`text_key`),
    /// held or not (the scope's `m_Seq_idMap`): what the scope's cache gives for an id of that
    /// handle (`load_of`, `handle_answer`).
    by_handle: FxHashMap<HandleKey, usize>,
    /// Index in `keys` of the most recently matched subject id (consecutive HSPs of one subject).
    last: Option<usize>,
    /// One `SeqidLookup`, `HeaderReader` and `ScopeWalk` opened lazily for the whole object.
    db_readers: Option<(SeqidLookup<'db>, HeaderReader<'db>, ScopeWalk)>,
    /// Whether each subject is a nucleotide sequence and its length (`GetSequenceType`,
    /// `GetBioseqLength`), by subject index.
    pub(super) facts: Vec<(bool, i64)>,
    /// The moment of the handles (`ScopeBioseqs::handles_now`) right after the first `index_of`
    /// of each subject whose lookups can ask the handles (`display_asks`), where the handles are
    /// kept: what a later lookup of that row's sequence sees (`looked_at`). By subject index
    /// (sorted: an entry is added at the subject's admission, `subject_index`); no entry for the
    /// other subjects, whose lookups see the same at any moment.
    looked: Vec<(usize, Option<u32>)>,
    /// The Seq-align subject ids that `index_unread` found, each with its subject index: ids of
    /// hits that NCBI's report never looks up. A read of one (`index_of`) looks it up anew.
    unread_at: FxHashMap<ParsedSeqId, usize>,
    /// The subjects that `index_unread` admitted, whose load neither the loaders nor the handles
    /// have noted: their first read notes it (`subject_index`).
    unnoted: FxHashSet<usize>,
    /// The Seq-align subject ids of a prefetch that threw after its lookups, each with the Bioseq
    /// that it found (`note_unread_finds`): the report may stop before it reads them.
    unread_finds: Vec<(ParsedSeqId, SubjectSource)>,
    /// When NCBI's report reads the id looked up now (`index_when`).
    when: When,
    /// In a report whose reads decide (`reads_load`), the `-subject` Bioseqs that LOSAT looked up
    /// and that NCBI's report has not loaded: found for ids that the alignments of the query read
    /// (`further`) or nothing does (`When::Never`), or shown by another Bioseq (`shown_by`). By
    /// subject index.
    late: FxHashSet<usize>,
    /// The reads of the query's alignments that find a Bioseq of `late` or an id of `shown_by`, in
    /// their order, and in an order of the report's own (`When::is_unordered`) those of an id that
    /// matches the id of a `-subject` Bioseq: the
    /// position of the id in `keys`, and when it is read. `end_query` decides them.
    further: Vec<(usize, When)>,
    /// Those of `further` that took the Bioseq of their own key in the place of another match
    /// (`loaded_by_own_key`), by the position of the id in `keys`.
    own_key_reads: FxHashSet<usize>,
    /// Whether the id looked up now did so, or took one loaded before (`loaded_before`).
    took_own_key: bool,
    /// The ids for which NCBI's scope keeps another Bioseq than LOSAT's, one loaded before with
    /// equal letters (`end_query`, `record_read`): the index of that `-subject` Bioseq in the request, or of each
    /// that it may be.
    shown_by: FxHashMap<FoundKey, Vec<usize>>,
    /// The handles of the ids found that several `-subject` Bioseqs hold, of the first
    /// `copied_upto` of `keys` (`note_copied`).
    copied: FxHashSet<FoundKey>,
    copied_upto: usize,
    /// Whether an id found that is not in `copied` matches one that several `-subject` Bioseqs
    /// hold, or is one of a hit that the report does not read (`note_copied`, `index_apart`).
    found_copies: bool,
    /// Whether a sort's read of an id, without the prefetch, matches another `-subject` Bioseq than
    /// LOSAT's that the report has looked up too (`matches_found`). Beside an id that several
    /// `-subject` Bioseqs hold, or one of a hit that the report does not read that names none
    /// (`unread_names_none`), the report is refused, in this query or a later one.
    matched_in_sort: bool,
    /// The Bioseqs that the second lookup of a description line loaded (`hit_title`), which are
    /// no subject's: a later id that finds one is that Bioseq's (`loaded_source`).
    display_loads: FxHashSet<ScopeSequence>,
    /// The database sequences that the rows' query ids loaded (`QueryLookups::database`):
    /// read only for an id whose lookup throws (`registered`).
    query_loads: Vec<Arc<ParsedSubject>>,
    /// The subjects that a load of the object gave for an id whose lookup throws
    /// (`index_registered`).
    by_loads: Vec<usize>,
    /// The subjects before the current query (`begin_query`), and those of them that only this
    /// query read first (`unnoted` before): read for an id whose lookup throws
    /// (`refuse_registered_later`).
    query_start: usize,
    first_reads: Vec<usize>,
}

impl<'db> Subjects<'db> {
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_aux.cpp:1110-1153
    /// Notes in `unread_finds` what the prefetch's lookups found for its Seq-align subject ids
    /// `ids`, before the length of a null handle threw: the scope keeps each answer
    /// (`Answers::Every`), or LOSAT does not know one of them (`Answers::Unknown`).
    fn note_unread_finds(
        &mut self,
        inputs: &ObjectInputs<'db>,
        scope: &ScopeBioseqs<'_, '_>,
        ids: &[&ParsedSeqId],
    ) -> Answers {
        let mut asked: FxHashSet<&ParsedSeqId> = FxHashSet::default();
        for &id in ids.iter().filter(|&&id| asked.insert(id)) {
            let source = match self.source_of(inputs, scope, id) {
                Ok((SubjectSource::NoBioseq(_), _)) => continue,
                Ok((source, _)) => source,
                Err(_) => return Answers::Unknown,
            };
            self.unread_finds.push((id.clone(), source));
        }
        Answers::Every
    }

    /// The start of a query's report: the number of the subjects before it.
    pub(super) fn begin_query(&mut self) -> usize {
        self.query_start = self.sources.len();
        self.first_reads.clear();
        self.query_start
    }

    /// Whether the subject `s_idx` is a nucleotide sequence (`GetSequenceType`, `IsNa` of its
    /// Bioseq: `source_facts`).
    pub(super) fn nucleotide(&self, s_idx: usize) -> bool {
        self.facts[s_idx].0
    }

    /// The first Seq-align subject id that found the subject `s_idx` (`index_of`), whose FASTA
    /// form a report's `catch` writes, and whether another id found it too (each `Hit` of NCBI's
    /// `catch` writes its own); `None` for a subject that no read found.
    pub(super) fn alignment_id(&self, s_idx: usize) -> Option<(&ParsedSeqId, bool)> {
        let mut found = self.keys.iter().filter(|&&(_, at)| at == s_idx);
        let (first, _) = found.next()?;
        Some((first, found.next().is_some()))
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:432-433, 497-498
    /// Whether the description line of a hit whose Seq-align id is `id` and whose subject is
    /// `index` can be another than the subject's own record has it: a database sequence with
    /// parsed Seq-ids found by another id, or whose display id for `id` has another handle, by
    /// which NCBI looks the title up again (`hit_title`).
    pub(super) fn describes_apart(&self, index: usize, id: &ParsedSeqId) -> bool {
        match &self.sources[index] {
            SubjectSource::Database {
                header: ReportedHeader::Parsed(subject),
                ..
            } => !subject.is_alignment_id(id) || subject.display_other_id_for(id).is_some(),
            _ => false,
        }
    }

    /// Whether the description line of a hit whose Seq-align id is `id` shows the id of its
    /// subject's record, `index`'s: not where `id` found a database sequence with parsed Seq-ids
    /// that is a subject of another id.
    pub(super) fn describes_by_own_id(&self, index: usize, id: &ParsedSeqId) -> bool {
        match &self.sources[index] {
            SubjectSource::Database {
                header: ReportedHeader::Parsed(subject),
                ..
            } => subject.is_alignment_id(id),
            _ => true,
        }
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:432-433, 497-498
    /// Whether the display id of the database subject `index` under its hits' "use this seqid"
    /// lists (`listed`: its view under them) is one by which the report found another sequence of
    /// the database: NCBI's second lookup then gives the description line that sequence's title.
    pub(super) fn display_id_elsewhere(&self, index: usize, listed: &ParsedSubject) -> bool {
        let sequence = |at: usize| match self.sources[at] {
            SubjectSource::Database { ordinal, .. } => Some(ordinal),
            _ => None,
        };
        (listed.display_other_id())
            .and_then(handle_key)
            .and_then(|handle| self.load_of(handle))
            .filter(|held| !self.unnoted.contains(held))
            .is_some_and(|held| sequence(held) != sequence(index))
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:432-433, 497-498
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:4727-4785
    /// The title of the description line of a hit whose Seq-align id is `id` and whose subject is
    /// `index`, by the scope's state now: `GetDisplayIds` gives the display id of the line of the
    /// subject's Bioseq that holds `id`, and the title is `GenerateDefline` of the Bioseq that a
    /// second lookup finds for that id: a query of the request, else the Bioseq that the scope
    /// holds (its cache, then its index), else a load by the display id. The second lookup is
    /// `id`'s own where both have one handle. Refused where LOSAT does not know that Bioseq or
    /// has no subject of it.
    pub(super) fn hit_title(
        &mut self,
        inputs: &ObjectInputs<'db>,
        scope: &ScopeBioseqs<'_, '_>,
        index: usize,
        id: &ParsedSeqId,
    ) -> Result<HitTitle> {
        let (
            SubjectSource::Database {
                ordinal,
                header: ReportedHeader::Parsed(subject),
                ..
            },
            Some((_, db)),
        ) = (&self.sources[index], inputs.database)
        else {
            return Ok(HitTitle::OWN);
        };
        let (ordinal, own_line) = (*ordinal, subject.bioseq_line());
        let own_id = subject.is_alignment_id(id);
        // No Bioseq is found by the subject's own id, or its build throws: its record has the line
        // of the `catch` for that id; what another id of it finds is not known.
        if subject.empty_handle() || subject.bioseq_load_throws() || subject.unfetchable() {
            return if own_id {
                Ok(HitTitle::OWN)
            } else {
                Err(refused_in(inputs.formats(), DISPLAY_ELSEWHERE))
            };
        }
        let Some(display) = subject.display_other_id_for(id) else {
            return Ok(HitTitle::OWN);
        };
        // The moment of the subject's own first lookup, which its record's title is made at too
        // (`pairwise::described_by_query`); another id of it is looked up later.
        let moment = self.looked_at(index);
        let Some(query) = scope.display_id_holding(display, moment, !own_id) else {
            return Err(refused_in(inputs.formats(), DISPLAY_ELSEWHERE));
        };
        match query {
            // (The subject's record has that query's title.)
            Some(_) if own_id => return Ok(HitTitle::OWN),
            Some(Finds::One(at)) => {
                return Ok(HitTitle {
                    of: TitleOf::Query(at),
                    ..HitTitle::OWN
                })
            }
            Some(Finds::Several) => {
                return Err(refused_in(
                    inputs.formats(),
                    "a display id that names several query Bioseqs of the request",
                ))
            }
            None => {}
        }
        let (keys, handle, display) = (IdKeys::of(display), handle_key(display), display.clone());
        let (_, _, walk) = self.readers(db)?;
        let (sequence, line, loaded) = match walk.report_display(&keys) {
            DisplayFound::Bioseq {
                sequence,
                line,
                loaded,
            } => (sequence.ordinal(), line, loaded),
            // The loader is asked for an id of the subject's own line: its title.
            DisplayFound::Nowhere if own_id => return Ok(HitTitle::OWN),
            DisplayFound::Nowhere | DisplayFound::Unknown => {
                return Err(refused_in(inputs.formats(), DISPLAY_ELSEWHERE))
            }
        };
        let place = ScopeSequence::Database {
            ordinal: sequence,
            line,
        };
        let held = handle
            .and_then(|handle| self.load_of(handle))
            .or_else(|| self.by_sequence.get(&place).copied())
            .filter(|held| !loaded && !self.unnoted.contains(held));
        let of = match held {
            _ if sequence == ordinal && line == own_line => TitleOf::Own,
            _ if sequence == ordinal => TitleOf::Line(line),
            Some(held) => TitleOf::Subject(held),
            None => return Err(refused_in(inputs.formats(), DISPLAY_ELSEWHERE)),
        };
        if loaded {
            self.display_loads.insert(place);
        }
        Ok(HitTitle {
            of,
            held,
            loaded: loaded.then_some(display),
        })
    }

    /// The subject index of the Seq-align subject id `id` where an id equal to it was found
    /// before.
    pub(super) fn known(&mut self, id: &ParsedSeqId) -> Option<usize> {
        if let Some(at) = self.last {
            if self.keys[at].0 == *id {
                return Some(self.keys[at].1);
            }
        }
        let &at = self.key_at.get(id)?;
        self.last = Some(at);
        Some(self.keys[at].1)
    }

    // NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:1706-1714
    // NCBI reference (598d8ae6): c++/include/objects/seq/seq_id_handle.hpp:193-196
    /// The handle of `id` where a database finds the id by its text: a local or SRA id
    /// (`asks_no_server`), `lcl|AbC1` but not `lcl|abc1`. NCBI's scope keeps one answer per
    /// handle, that of the first text (rows `d75_lc_*`, `d75_lcr_*`, `d75_gc_0`). `None` without a
    /// database (`subjects_holding` goes by the handle) and for the other ids: every text of one
    /// finds the same, but for a `general` id of another database than SRA (`gnl|FOO|AbC1` and
    /// `gnl|FOO|abc1`), whose text that is not the sequence's own is refused.
    fn text_key(inputs: &ObjectInputs<'db>, id: &ParsedSeqId) -> Option<HandleKey> {
        (inputs.database.is_some() && asks_no_server(id))
            .then(|| handle_key(id))
            .flatten()
    }

    /// The subject whose load found the handle `handle` (`by_handle`): a database sequence with
    /// parsed Seq-ids.
    fn load_of(&self, handle: HandleKey) -> Option<usize> {
        let found = self.by_handle.get(&handle).copied();
        found.filter(|&index| self.sources[index].is_own_load())
    }

    // NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:1706-1714
    /// The subject index of the `-subject` Bioseq that NCBI's scope keeps for the handle of `id`,
    /// by whichever text of it a read in NCBI's order found one loaded before (`loaded_before`).
    fn kept_bioseq(&self, id: &ParsedSeqId) -> Option<usize> {
        let &index = self.by_handle.get(&handle_key(id)?)?;
        matches!(self.sources[index], SubjectSource::Bioseq(_)).then_some(index)
    }

    /// Whether NCBI's scope keeps for an id a `-subject` Bioseq loaded before in the place of the
    /// id's own (`kept_bioseq`), which the title of a line whose display id it is then comes from
    /// too (row `d75_ka004_0_np`: `lcl|b0`, of the Bioseq that holds `gb|AB000013.2|LOCN`, after a
    /// read of that id found the Bioseq of `gb||LOCN`).
    fn keeps_bioseqs(&self, scope: &ScopeBioseqs<'_, '_>) -> bool {
        let of_subject_set =
            |&index: &usize| matches!(self.sources[index], SubjectSource::Bioseq(_));
        Self::reads_load(scope) && self.by_handle.values().any(of_subject_set)
    }

    /// The subject index that an id of the handle `key` of `id` (`text_key`) found before.
    fn handle_answer(&mut self, key: Option<HandleKey>, id: &ParsedSeqId) -> Option<usize> {
        let &index = self.by_handle.get(&key?)?;
        self.other_texts.insert(id.clone());
        Some(index)
    }

    /// The subject index of the Seq-align subject id `id`, found where no Seq-align before had
    /// it: one that a report reads, which loads it where it is (`ScopeWalk::load`). The walk
    /// holds the loads of the reads before this one, which tell the sequence of an id whose lookup
    /// throws (`index_by`, `registered`); where NCBI reads in another order, the report asks
    /// `refuse_registered_later`.
    pub(super) fn index_of(
        &mut self,
        inputs: &ObjectInputs<'db>,
        scope: &ScopeBioseqs<'_, '_>,
        id: &ParsedSeqId,
    ) -> Result<usize> {
        self.index_at(inputs, scope, id, Asked::Read)
    }

    /// `index_of` of an id that NCBI's report reads `when`: which of the subjects are loaded by
    /// then decides a refusal (`refuse_loaded_match`), now or at the query's end (`end_query`).
    pub(super) fn index_when(
        &mut self,
        inputs: &ObjectInputs<'db>,
        scope: &ScopeBioseqs<'_, '_>,
        id: &ParsedSeqId,
        when: When,
    ) -> Result<usize> {
        self.when = when;
        let index = self.index_of(inputs, scope, id);
        self.when = When::InTurn;
        index
    }

    /// When the report reads the subjects looked up from here on: those of the prefetch
    /// (`prefetch_object`), which takes no `When` of its own.
    pub(super) fn set_when(&mut self, when: When) {
        self.when = when;
    }

    // NCBI reference (598d8ae6): c++/src/objmgr/scope_info.cpp:865-882
    // NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:3288-3368
    /// The reads of a query's alignments, in their order, once the driver has looked up all ids of
    /// the query: the description table has loaded the Bioseqs of the first ids of all its hits by
    /// then, also of the hits after (`further`). Each loads its Bioseq, but where a loaded one
    /// matches the id: refused (`refuse_loaded_match`), unless the report shows only letters of it
    /// (`When::Letters`) and the two have one `Seq-inst`. NCBI's scope then keeps the loaded one as
    /// the id's answer, and a read of the id that shows more is refused (row `d75_oa_0_np`; row
    /// `d75_cj_0_np`: one of two, as memory addresses decide, with the letters of both).
    pub(super) fn end_query(
        &mut self,
        formats: FormatsName,
        scope: &ScopeBioseqs<'_, '_>,
    ) -> Result<()> {
        let further = std::mem::take(&mut self.further);
        let mut asked: FxHashSet<usize> = FxHashSet::default();
        self.matched_in_sort = self.matched_in_sort
            || further.iter().any(|&(key_at, when)| {
                when == When::Sorted && asked.insert(key_at) && self.matches_found(scope, key_at)
            });
        if self.matched_in_sort || further.iter().any(|&(_, when)| when.is_unordered()) {
            self.note_copied(scope);
        }
        if self.matched_in_sort
            && (self.found_copies || !self.copied.is_empty() || self.unread_names_none(scope))
        {
            return Err(loaded_match_refusal(formats));
        }
        let mut decided: FxHashSet<usize> = FxHashSet::default();
        for (key_at, when) in further {
            let (id, index) = &self.keys[key_at];
            if when.is_unordered() {
                if let SubjectSource::Bioseq(at) = self.sources[*index] {
                    // A read after it, which the sort can put before it, loaded the better match.
                    let better =
                        self.own_key_reads.remove(&key_at) && self.best_match_loaded(scope, id, at);
                    if decided.insert(key_at)
                        && (better
                            || self.matches_read_copy(scope, id, at)
                            || when == When::Sorted && self.own_key_found_other(scope, id, at))
                    {
                        return Err(loaded_match_refusal(formats));
                    }
                }
                continue;
            }
            let key = FoundKey::of(id);
            if key
                .as_ref()
                .is_some_and(|key| self.shown_by.contains_key(key))
            {
                if when == When::Letters {
                    continue;
                }
                return Err(loaded_match_refusal(formats));
            }
            let SubjectSource::Bioseq(at) = self.sources[*index] else {
                continue;
            };
            // The table of a later hit loaded the better match before the alignments read the id.
            if self.own_key_reads.remove(&key_at) && self.best_match_loaded(scope, id, at) {
                return Err(loaded_match_refusal(formats));
            }
            let others = self
                .loaded_others(scope, id, at)
                .map_err(|_| loaded_match_refusal(formats))?;
            if others.is_empty() {
                self.late.remove(index);
                continue;
            }
            let inst = |at: usize| scope.subjects[at].value().field(member::bioseq::INST).value;
            match key {
                Some(key)
                    if when == When::Letters
                        && others.iter().all(|&other| inst(other) == inst(at)) =>
                {
                    self.shown_by.insert(key, others);
                }
                _ => return Err(loaded_match_refusal(formats)),
            }
        }
        Ok(())
    }

    // NCBI reference (598d8ae6): c++/src/objtools/format/sam_formatter.cpp:132-142, 208-245
    // NCBI reference (598d8ae6): c++/src/objmgr/scope_info.cpp:865-882
    /// The read of the subject `index` by a SAM record of the Seq-align subject id `id` that writes
    /// it as `name`, without the prefetch, once the driver knows the order of the query's records:
    /// it loads the subject, but where a Bioseq that a record before loaded matches `name` NCBI's
    /// scope gives that one (`gb|AB000013|` after `gb|AB000013.1|LOCN`), and keeps it for `name`
    /// (`shown_by`). Refused where the record `differs` with it. The next record of the id `name`
    /// itself is written with the accession of the Bioseq kept: refused where it `renames` it.
    pub(super) fn record_read(
        &mut self,
        formats: FormatsName,
        scope: &ScopeBioseqs<'_, '_>,
        (id, name, index): (&ParsedSeqId, &ParsedSeqId, usize),
        differs: impl Fn(Bioseq<'_>, Bioseq<'_>) -> bool,
        renames: impl Fn(Bioseq<'_>) -> bool,
    ) -> Result<()> {
        let SubjectSource::Bioseq(at) = self.sources[index] else {
            return Ok(());
        };
        let kept = self.kept_other(id).unwrap_or_default();
        if kept.iter().any(|&other| renames(scope.subjects[other])) {
            return Err(loaded_match_refusal(formats));
        }
        let kept = self.kept_other(name).map(<[usize]>::to_vec);
        let others = match kept {
            Some(kept) => kept,
            None if !self.late.contains(&index) => return Ok(()),
            None => {
                let others = self
                    .loaded_others(scope, name, at)
                    .map_err(|_| loaded_match_refusal(formats))?;
                if others.is_empty() {
                    self.late.remove(&index);
                    return Ok(());
                }
                let key = FoundKey::of(name).ok_or_else(|| loaded_match_refusal(formats))?;
                self.shown_by.insert(key, others.clone());
                others
            }
        };
        let own = scope.subjects[at];
        if others
            .iter()
            .any(|&other| differs(own, scope.subjects[other]))
        {
            return Err(loaded_match_refusal(formats));
        }
        Ok(())
    }

    /// Whether the order of a query's SAM records, which write the subjects of `named` as the
    /// names beside them, decides which Bioseqs NCBI's scope gives them (`record_read`). Where no
    /// name matches another `-subject` Bioseq, it does not, and the records load the subjects.
    pub(super) fn records_decide<'n>(
        &mut self,
        scope: &ScopeBioseqs<'_, '_>,
        named: impl Iterator<Item = (&'n ParsedSeqId, usize)> + Clone,
    ) -> bool {
        if self.late.is_empty() && self.shown_by.is_empty() {
            return false;
        }
        let mut names = named.clone();
        if names.any(|(name, _)| scope.subjects_matched_weakly(name).is_some()) {
            return true;
        }
        for (_, index) in named {
            self.late.remove(&index);
        }
        false
    }

    /// Whether the choice among all matches of `id` is another Bioseq than `at` (that of the id's
    /// own key, `loaded_by_own_key`) that the report has loaded by the read decided now; where the
    /// choice is several, whether the loaded matches give another one.
    fn best_match_loaded(&self, scope: &ScopeBioseqs<'_, '_>, id: &ParsedSeqId, at: usize) -> bool {
        match scope.subjects_holding(&OwnKeys::of(id), id) {
            Ok(Some(Finds::One(best))) => {
                let index = self.subject_of_bioseq(scope, best);
                best != at && index.is_some_and(|index| self.is_loaded(index))
            }
            Ok(Some(Finds::Several)) => {
                let loaded = |at: usize| {
                    let index = self.subject_of_bioseq(scope, at);
                    index.is_some_and(|index| self.is_loaded(index))
                };
                found_bioseqs(scope, loaded, id)
                    .map_or(true, |found| found.iter().any(|&found| found != at))
            }
            _ => true,
        }
    }

    /// Whether the id `id`, for which LOSAT takes the `-subject` Bioseq `at`, matches the id of
    /// another Bioseq, where several `-subject` Bioseqs hold one of the two ids (`copied`, up to
    /// date by `note_copied`): `id` itself, and the report has looked the other Bioseq up, or an id
    /// of the other Bioseq that the report has read. In an order of the reads that LOSAT does not
    /// know NCBI's scope may find another copy, so `id` is refused then (archive of
    /// `gb|AB000013|` and two Bioseqs of `gb|AB000013.2|`, and of `gb|AB000013.1|` and two of
    /// `gb|AB000013|`, at `-sorthits 1`: NCBI BLAST+ 2.17.0 shows the first Bioseq for both ids).
    fn matches_read_copy(&self, scope: &ScopeBioseqs<'_, '_>, id: &ParsedSeqId, at: usize) -> bool {
        if self.copied.is_empty() {
            return false;
        }
        let copied =
            |id: &ParsedSeqId| FoundKey::of(id).is_some_and(|key| self.copied.contains(&key));
        let id_copied = copied(id);
        scope.other_holders(id, at).into_iter().any(|other| {
            let read = id_copied && self.subject_of_bioseq(scope, other).is_some();
            let mut held = scope.subjects[other].ids();
            held.any(|held| (read || copied(held)) && may_match(scope, held, id))
        })
    }

    /// Whether the id `key_at` of `keys` matches another `-subject` Bioseq of other bytes that the
    /// report has looked up: under a sort LOSAT does not know which of the two NCBI's scope loads
    /// first (`matched_in_sort`).
    fn matches_found(&self, scope: &ScopeBioseqs<'_, '_>, key_at: usize) -> bool {
        let (id, index) = &self.keys[key_at];
        let SubjectSource::Bioseq(at) = self.sources[*index] else {
            return false;
        };
        let value = |at: usize| scope.subjects[at].value().value;
        scope.other_holders(id, at).into_iter().any(|other| {
            self.subject_of_bioseq(scope, other).is_some()
                && value(other) != value(at)
                && scope.subjects[other]
                    .ids()
                    .any(|held| may_match(scope, held, id))
        })
    }

    /// Whether the own keys of `id`, for which LOSAT takes the `-subject` Bioseq `at`, find another
    /// one by another handle, which the report has looked up (`loaded_by_own_key`): under a sort
    /// LOSAT does not know which of the two NCBI's scope loads first.
    fn own_key_found_other(
        &self,
        scope: &ScopeBioseqs<'_, '_>,
        id: &ParsedSeqId,
        at: usize,
    ) -> bool {
        match scope.subject_ids.finds_itself(&OwnKeys::of(id)) {
            Some(Finds::One(held)) => held != at && self.subject_of_bioseq(scope, held).is_some(),
            _ => false,
        }
    }

    /// Adds to `copied` those of the ids found since its last call that several `-subject` Bioseqs
    /// of other bytes hold: a Bioseq equal to an earlier one is not in the index
    /// (`ScopeIndex::add_first_unless_repeated`), and gives the report nothing else than that one.
    fn note_copied(&mut self, scope: &ScopeBioseqs<'_, '_>) {
        for (id, _) in &self.keys[self.copied_upto..] {
            match FoundKey::of(id).filter(|_| scope.several_hold(id)) {
                Some(key) => {
                    self.copied.insert(key);
                }
                None => self.found_copies = self.found_copies || scope.finds_copies(id),
            }
        }
        self.copied_upto = self.keys.len();
    }

    /// Whether several `-subject` Bioseqs of other bytes hold an id that the report looked up, or
    /// one that such an id matches (`ScopeBioseqs::finds_copies`).
    pub(super) fn finds_copies(&self, scope: &ScopeBioseqs<'_, '_>) -> bool {
        self.found_copies || self.keys.iter().any(|(id, _)| scope.finds_copies(id))
    }

    // NCBI reference (598d8ae6): c++/src/objmgr/scope_info.cpp:865-882
    /// Whether NCBI's scope may give for a query location without a version, or for a hit that
    /// LOSAT gives the location's Bioseq, another `-subject` Bioseq: it takes the best match of
    /// the Bioseqs loaded before. So for a hit whose id that Bioseq does not hold and another one
    /// matches too (without the prefetch, one that a hit before it loaded), and, where the prefetch
    /// (`prefetched`) loads the hits' Bioseqs before the location's, for a location whose own
    /// Bioseq no hit loads and that a loaded one matches.
    /// Asked only for reports that LOSAT writes by the order of the loads alone.
    pub(super) fn location_finds_other(
        &self,
        scope: &ScopeBioseqs<'_, '_>,
        prefetched: bool,
    ) -> bool {
        scope.queries.iter().enumerate().any(|(at, query)| {
            let location = query.location.as_ref().filter(|id| {
                let text = id.textseq();
                text.is_some_and(|text| text.version.is_none())
            });
            let (Some(location), Some(bioseq)) = (location, query.bioseq()) else {
                return false;
            };
            let is_own = |subject: &Bioseq<'_>| subject.place() == bioseq.place();
            let Some(own) = scope.subjects.iter().position(is_own) else {
                return false;
            };
            let (mut own_loaded, mut others_loaded) = (false, FxHashSet::default());
            for (hit, index) in &self.keys {
                match self.sources[*index] {
                    SubjectSource::Query(query) if query == at => {}
                    SubjectSource::Bioseq(other) => {
                        others_loaded.insert(other);
                        continue;
                    }
                    _ => continue,
                }
                let mut others = scope.matched_holders(hit).into_iter();
                if !bioseq.ids().any(|held| one_handle(held, hit))
                    && others.any(|at| at != own && (prefetched || others_loaded.contains(&at)))
                {
                    return true;
                }
                own_loaded = true;
            }
            let mut others = scope.other_holders(location, own).into_iter();
            prefetched && !own_loaded && others.any(|at| others_loaded.contains(&at))
        })
    }

    /// Whether the reads of the report load the `-subject` Bioseqs one by one, and so decide which
    /// of them an id finds: without the prefetch. With query locations the hits' reads load them in
    /// the same way; one that a location loaded is a query's, found before (`query_source`).
    fn reads_load(scope: &ScopeBioseqs<'_, '_>) -> bool {
        scope.own_finds.at_reads
    }

    /// The subject index of the `-subject` Bioseq `at`, where an id found it.
    fn subject_of_bioseq(&self, scope: &ScopeBioseqs<'_, '_>, at: usize) -> Option<usize> {
        let sequence = ScopeSequence::Bioseq(scope.subjects[at].place());
        self.by_sequence.get(&sequence).copied()
    }

    /// Whether NCBI's report has loaded the subject `index` by the read decided now.
    fn is_loaded(&self, index: usize) -> bool {
        !self.unnoted.contains(&index) && !self.late.contains(&index)
    }

    /// The other `-subject` Bioseq that NCBI's scope keeps for the id `id`, or each that it may be
    /// (`shown_by`).
    pub(super) fn kept_other(&self, id: &ParsedSeqId) -> Option<&[usize]> {
        if self.shown_by.is_empty() {
            return None;
        }
        self.shown_by.get(&FoundKey::of(id)?).map(Vec::as_slice)
    }

    /// `index_by` of a read whose loads before are those that the walk holds (`registered`).
    fn index_at<'r>(
        &mut self,
        inputs: &ObjectInputs<'db>,
        scope: &ScopeBioseqs<'_, 'r>,
        id: &ParsedSeqId,
        asked: Asked<'_, 'r>,
    ) -> Result<usize> {
        self.index_by(inputs, scope, id, asked, |subjects, thrown| {
            subjects.registered(thrown, inputs.formats())
        })
    }

    /// The ordinal id of the sequence that a load of a report whose every lookup loads registered
    /// the subject id of `thrown` for (`ScopeWalk::registered_ordinal`), whose lookup in the
    /// database throws; `None` where no load did. Refused in the formats `format` where the walk
    /// does not know it, where only the load of a row's own query id holds it (LOSAT does not
    /// follow at which of the report's reads NCBI makes that load), and where the walk's map
    /// dropped the id of a subject that the report read (`read_holds`).
    fn registered(&self, thrown: &ParsedSubject, format: FormatsName) -> Result<Option<u32>> {
        let found = match &self.db_readers {
            Some((_, _, walk)) => walk.registered_ordinal(thrown),
            None => Ok(None),
        };
        let key = FoundKey::of(thrown.alignment_id());
        let holds = |subject: &ParsedSubject| {
            let mut ids = subject.deflines().iter().flat_map(|line| line.ids.iter());
            key.is_some() && ids.any(|id| FoundKey::of(id) == key)
        };
        let what = match found {
            Ok(Some(ordinal)) => return Ok(Some(ordinal)),
            Ok(None) if self.read_holds(holds) => LOADED_BEFORE,
            Ok(None) if !self.query_loads.iter().any(|loaded| holds(loaded)) => return Ok(None),
            Ok(None) | Err(()) => SCOPE_ELSEWHERE,
        };
        Err(refused_in(format, what))
    }

    // NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:186
    // NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/cached_sequence.cpp:98-110
    /// Whether a database subject that a report read is one that `holds` tells. NCBI's loader may
    /// load such a subject again at a later read, which registers its ids again; the walk notes the
    /// first read alone, so past `MAP_HANDLES` ids it does not know whether the map holds them.
    fn read_holds(&self, holds: impl Fn(&ParsedSubject) -> bool) -> bool {
        self.sources.iter().enumerate().any(|(at, source)| {
            let subject = database_load(source).and_then(|(_, subject)| subject);
            subject.is_some_and(&holds) && !self.unnoted.contains(&at)
        })
    }

    // NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:379-387
    // NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/cached_sequence.cpp:98-110
    /// The one look-up of a subject id by a read of the report (`index_of`, `index_in_hit`, a
    /// table's row), as `asked` says. The ordinal id of the sequence that a load of the object
    /// registered the id for comes from `registered`, asked only for an id whose lookup in the
    /// database throws (`SubjectSource::load_throws`), at each read of it, as NCBI keeps no lookup
    /// that threw: its loader reads its map of ids before the database, and a load registers every
    /// id of its sequence. No such id has a handle of its text (`text_key`), and none is a
    /// `-subject` Bioseq's (`late`, `further`).
    fn index_by<'r>(
        &mut self,
        inputs: &ObjectInputs<'db>,
        scope: &ScopeBioseqs<'_, 'r>,
        id: &ParsedSeqId,
        asked: Asked<'_, 'r>,
        registered: impl FnOnce(&Self, &ParsedSubject) -> Result<Option<u32>>,
    ) -> Result<usize> {
        let shows_all = matches!(self.when, When::InTurn | When::Ordered { letters: false });
        if shows_all && self.kept_other(id).is_some() {
            return Err(loaded_match_refusal(inputs.formats()));
        }
        self.took_own_key = false;
        let mut index = match self.known(id) {
            Some(index) => {
                // An id that the alignments or nothing read before, now in the table.
                if self.late.contains(&index) {
                    if let SubjectSource::Bioseq(at) = self.sources[index] {
                        self.refuse_loaded_match(inputs.formats(), scope, id, at)?;
                    }
                }
                index
            }
            None => {
                scope.note_handles([id]);
                match asked {
                    Asked::Unshown => {
                        return self.index_apart(inputs, scope, id, Shown::Nothing);
                    }
                    Asked::Read => self.index_first(inputs, scope, id)?,
                    Asked::InHit(first, hit, lookups) => {
                        self.index_first_in_hit(inputs, scope, id, (first, hit), lookups)?
                    }
                }
            }
        };
        if let SubjectSource::NoBioseq(subject) = &self.sources[index] {
            if subject.throws_on_id().is_some() {
                let thrown = Arc::clone(subject);
                if let Some(ordinal) = registered(&*self, &thrown)? {
                    index = self.index_registered(inputs, scope, id, ordinal)?;
                }
            }
        }
        match self.when {
            When::InTurn | When::Ordered { .. } => {
                self.late.remove(&index);
            }
            When::Alignments | When::Letters => {
                let own_key = std::mem::take(&mut self.took_own_key);
                if own_key || self.late.contains(&index) || self.kept_other(id).is_some() {
                    let read = self.last.map(|key_at| (key_at, self.when));
                    if own_key {
                        self.own_key_reads.extend(self.last);
                    }
                    if self.further.last().copied() != read {
                        self.further.extend(read);
                    }
                }
            }
            When::Sorted | When::Unordered => {
                let read = self.last.map(|key_at| (key_at, self.when));
                if std::mem::take(&mut self.took_own_key) {
                    self.own_key_reads.extend(self.last);
                }
                if scope.own_finds.at_reads
                    && self.further.last().copied() != read
                    && scope.subjects_matched_weakly(id).is_some()
                {
                    self.further.extend(read);
                }
            }
            When::Never | When::Dropped => {}
        }
        if let Ok(at) = self
            .looked
            .binary_search_by_key(&index, |&(s_idx, _)| s_idx)
        {
            let moment = &mut self.looked[at].1;
            if moment.is_none() {
                *moment = scope.handles_now();
            }
        }
        Ok(index)
    }

    // NCBI reference (598d8ae6): c++/src/objmgr/scope_info.cpp:865-882
    /// `index_of` for `id`, a further id of the hit of the subject `hit` whose first Seq-align
    /// names `first`, which matches it. Without the prefetch (`OwnHandleFinds::at_reads`) an id
    /// not known yet is first asked of the sequences loaded so far
    /// (`QueryLookups::loaded_subject`), as a row's query id is: rows `d75_v12a_5_np`,
    /// `d75_v12b_5_np`, `d75_abc_5_np`, `d75_name_5_np`.
    pub(super) fn index_in_hit<'r>(
        &mut self,
        inputs: &ObjectInputs<'db>,
        scope: &ScopeBioseqs<'_, 'r>,
        id: &ParsedSeqId,
        (first, hit): (&ParsedSeqId, Option<usize>),
        lookups: &mut QueryLookups<'r>,
    ) -> Result<usize> {
        let asked = if scope.own_finds.at_reads && !scope.own_finds.locations {
            Asked::InHit(first, hit, lookups)
        } else {
            Asked::Read
        };
        self.index_at(inputs, scope, id, asked)
    }

    /// `index_by` of the id `id`, not found before: what another text of its handle found
    /// (`handle_answer`), else what its own read finds (`loaded_source`).
    fn index_first(
        &mut self,
        inputs: &ObjectInputs<'db>,
        scope: &ScopeBioseqs<'_, '_>,
        id: &ParsedSeqId,
    ) -> Result<usize> {
        if let Some(index) = self.handle_answer(Self::text_key(inputs, id), id) {
            return Ok(self.found(id, index));
        }
        let ordered = matches!(self.when, When::Ordered { .. }) && Self::reads_load(scope);
        let kept = ordered && !self.by_handle.is_empty();
        if let Some(index) = kept.then(|| self.kept_bioseq(id)).flatten() {
            return Ok(self.found(id, index));
        }
        let loaded = self.loaded_source(inputs, scope, id)?;
        let index = self.index_loaded(inputs, scope, id, loaded)?;
        if ordered && std::mem::take(&mut self.took_own_key) {
            if let Some(handle) = handle_key(id) {
                self.by_handle.entry(handle).or_insert(index);
            }
        }
        Ok(index)
    }

    /// `index_first` of a further id of a hit (`Asked::InHit`). Without a database the
    /// sequences loaded so far come first, but for a query Bioseq's id, whose data source NCBI's
    /// scope asks before (`query_source`): that of the hit where none matches another text of
    /// its first id's handle, whose answer the scope keeps. Of a database the walk's places
    /// answer (`load_found`), but for a name that several loaded sequences hold, of which NCBI's
    /// scope gives the one loaded last (`QueryLookups::last_by_name`).
    fn index_first_in_hit<'r>(
        &mut self,
        inputs: &ObjectInputs<'db>,
        scope: &ScopeBioseqs<'_, 'r>,
        id: &ParsedSeqId,
        (first, hit): (&ParsedSeqId, Option<usize>),
        lookups: &mut QueryLookups<'r>,
    ) -> Result<usize> {
        if inputs.database.is_some() {
            return self.index_first(inputs, scope, id).or_else(|refused| {
                match hit.filter(|&hit| lookups.last_by_name(scope, self, id, hit)) {
                    Some(hit) => Ok(self.found(id, hit)),
                    None => Err(refused),
                }
            });
        }
        let loaded = if query_source(inputs, scope, &OwnKeys::of(id), id)?.is_some() {
            None
        } else {
            lookups
                .loaded_subject(scope, self, id)
                .map_err(|what| refused_in(inputs.formats(), &what))?
        };
        let index = match loaded {
            Some(LoadedSubject::Bioseq(at)) => {
                let source = SubjectSource::Bioseq(at);
                Some(self.subject_index(inputs, scope, id, source, Note::Load)?)
            }
            Some(LoadedSubject::Subject(index)) => Some(index),
            None => hit.filter(|_| one_handle(id, first)),
        };
        match index {
            Some(index) => Ok(self.found(id, index)),
            None => self.index_first(inputs, scope, id),
        }
    }

    /// The subject index of what the read of the hit's Seq-align id `id` found (`loaded`).
    fn index_loaded(
        &mut self,
        inputs: &ObjectInputs<'db>,
        scope: &ScopeBioseqs<'_, '_>,
        id: &ParsedSeqId,
        loaded: Loaded,
    ) -> Result<usize> {
        match loaded {
            Loaded::Held(index) => Ok(self.found(id, index)),
            Loaded::Admit(source, held) => {
                let index = self.admit(inputs, scope, id, source, false)?;
                if let Some(held) = held {
                    self.by_sequence.entry(held).or_insert(index);
                }
                Ok(index)
            }
        }
    }

    /// Refuses, in the formats `format`, two states of the current query (`begin_query`) for the
    /// hits `read` (indexes of `sources`):
    ///
    /// - A hit whose lookup throws and a later load of the query that registered its id
    ///   (`registered`). Without a sort, `read` are the hits that the pairwise report's description
    ///   table and alignments both read: NCBI's table meets the throw, and its alignments, which
    ///   look the hit up again, find that sequence. A hit that one of them reads keeps its throw.
    /// - Under a sort (`sorted`, all the hits that the report reads), also a hit that a load of
    ///   this query registered (`by_loads`), where no query before loaded the sequence: the sort
    ///   decides which NCBI reads first.
    pub(super) fn refuse_registered_later(
        &self,
        read: impl Iterator<Item = usize>,
        sorted: bool,
        format: FormatsName,
    ) -> Result<()> {
        for at in read {
            let refused = match &self.sources[at] {
                SubjectSource::NoBioseq(subject) if subject.throws_on_id().is_some() => {
                    self.registered(subject, format)?.is_some()
                }
                SubjectSource::Database { ordinal, .. }
                    if sorted && self.by_loads.contains(&at) =>
                {
                    !self.loaded_before_query(*ordinal)
                }
                _ => false,
            };
            if refused {
                return Err(refused_in(format, SCOPE_ELSEWHERE));
            }
        }
        Ok(())
    }

    /// Whether the read that gave the subject `index` can be one of an id whose lookup in the
    /// database throws: the throw, or the sequence that a load registered the id for
    /// (`index_registered`).
    pub(super) fn read_of_throw(&self, index: usize) -> bool {
        self.sources[index].load_throws().is_some() || self.by_loads.contains(&index)
    }

    /// Whether a query before the current one, or the prefetch, loaded the database sequence
    /// `ordinal`: not where they found it for hits that no report read (`index_unread`).
    fn loaded_before_query(&self, ordinal: u32) -> bool {
        let mut before = self.sources.iter().enumerate().take(self.query_start);
        before.any(|(at, source)| {
            database_load(source).is_some_and(|(earlier, _)| earlier == ordinal)
                && !self.unnoted.contains(&at)
                && !self.first_reads.contains(&at)
        })
    }

    /// The subject index of the database sequence `ordinal`, which the loader's map of ids gives
    /// for the Seq-align subject id `id` (`index_by`), as an earlier object's load gives one
    /// (`LoaderOid::Found`): the id finds it from then on.
    #[cold]
    fn index_registered(
        &mut self,
        inputs: &ObjectInputs<'db>,
        scope: &ScopeBioseqs<'_, '_>,
        id: &ParsedSeqId,
        ordinal: u32,
    ) -> Result<usize> {
        let (_, db) = inputs.database.expect("a lookup in a database threw");
        let (_, headers, _) = self.readers(db)?;
        let oid = (db.oid(ordinal).get(), true);
        let found = database_sequence_of(db, headers, id, oid, inputs.formats(), Some(scope))?;
        let loaded = self.load_found(inputs, scope, id, found)?;
        let index = self.index_loaded(inputs, scope, id, loaded)?;
        self.by_loads.push(index);
        Ok(index)
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:1082-1084
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1550-1551
    /// `index_of` of the Seq-align subject id `id` of a hit that NCBI's report never looks up
    /// (the pairwise report's hits past its description table and alignments, without the
    /// prefetch): the subject that the id's lookup gives (`source_of`), but without the handles
    /// of the lookup, without a moment (`looked_at`) and without a load, neither in the loaders
    /// and the handles nor in the scope's places (`ScopeWalk`, whose load a later lookup of
    /// another id would find), which only NCBI's lookups make. So no answer of those places
    /// refuses it either (`loaded_source`: another sequence there, or none where `x_GetOid`
    /// does not keep the lookup's sequence): NCBI never asks its scope, its loader or its
    /// servers for such a hit. A later read of the id (`index_of`, another query's shown hit)
    /// looks it up anew, at its own moment, and loads it then (line RG-F3 item WKF, review
    /// R-WKF-1 H1 and H2, archives MTL and MU; line RG-KB item 12i-d2, review rvi12d4 R4-1 and
    /// R4-2: `kb12ic/al9`'s one hit under `-num_descriptions 0 -num_alignments 0`, and an
    /// unread hit whose load would answer another query's read hit that `x_GetOid` does not keep).
    pub(super) fn index_unread(
        &mut self,
        inputs: &ObjectInputs<'db>,
        scope: &ScopeBioseqs<'_, '_>,
        id: &ParsedSeqId,
    ) -> Result<usize> {
        self.index_apart(inputs, scope, id, Shown::Nothing)
    }

    /// `index_unread`, of an id of which the report shows `shown`.
    fn index_apart(
        &mut self,
        inputs: &ObjectInputs<'db>,
        scope: &ScopeBioseqs<'_, '_>,
        id: &ParsedSeqId,
        shown: Shown,
    ) -> Result<usize> {
        if let Some(index) = self.known(id) {
            return Ok(index);
        }
        if let Some(&index) = self.unread_at.get(id) {
            return Ok(index);
        }
        let index = match self.handle_answer(Self::text_key(inputs, id), id) {
            Some(index) => index,
            None => {
                let (source, _) = inputs
                    .loaders
                    .unregistered(|| self.source_for(inputs, scope, id, shown))?;
                self.subject_index(inputs, scope, id, source, Note::Unread)?
            }
        };
        self.unread_at.insert(id.clone(), index);
        self.found_copies = self.found_copies || scope.finds_copies(id);
        Ok(index)
    }

    /// Whether an id of a hit that the report does not read (`index_apart`) names no Bioseq, and
    /// NCBI asks its servers for it (`SubjectSource::no_bioseq`).
    fn unread_names_none(&self, scope: &ScopeBioseqs<'_, '_>) -> bool {
        self.unread_at.iter().any(|(id, &index)| {
            let source = &self.sources[index];
            matches!(source, SubjectSource::NoBioseq(_))
                && !source.is_one_of_several(scope)
                && SubjectSource::no_bioseq(id).is_none()
        })
    }

    /// `source_of` of `id` and its load (`load_found`) by a read of the hit (`index_of`). An id
    /// that is not in the database is refused only where the scope holds no Bioseq for it either:
    /// NCBI asks the scope first (`gb||NAMEA`, which no line has, finds a loaded `gb|A.2|NAMEA`).
    fn loaded_source(
        &mut self,
        inputs: &ObjectInputs<'db>,
        scope: &ScopeBioseqs<'_, '_>,
        id: &ParsedSeqId,
    ) -> Result<Loaded> {
        let found = match self.source_of(inputs, scope, id) {
            Ok(found) => found,
            Err(missing) => {
                let not_found = matches!(
                    missing.downcast_ref::<Refusal>(),
                    Some(Refusal::NotInDatabase { .. })
                );
                return match inputs.database.filter(|_| not_found) {
                    Some((_, db)) => self.held_without_lookup(inputs, db, id, missing),
                    None => Err(missing),
                };
            }
        };
        self.load_found(inputs, scope, id, found)
    }

    /// The load of `source` by `id` where it is a database sequence (`ScopeWalk::report_load`, with
    /// whether `x_GetOid` keeps it, `gives`): refused where the scope's places give another
    /// sequence that is no subject, or none where the loader would be asked. Where the scope held
    /// the Bioseq, the subject of its load, whichever sequence the id's own lookup gives: the one
    /// its handle found before (the scope's cache), else the first loaded by the line that the walk
    /// gives (its index: of the ids that match this one, the highest version). A Bioseq that only a
    /// query location loaded (`load_query`) is no subject: LOSAT then makes one of the id's own
    /// line, which can be another line than that load's (its present form, without the prefetch or
    /// for an id that the prefetch does not ask).
    fn load_found(
        &mut self,
        inputs: &ObjectInputs<'db>,
        scope: &ScopeBioseqs<'_, '_>,
        id: &ParsedSeqId,
        (source, gives): (SubjectSource, LoaderGives),
    ) -> Result<Loaded> {
        let mut place = None;
        if let (
            SubjectSource::Database {
                header: ReportedHeader::Parsed(subject),
                ..
            },
            Some((_, db)),
        ) = (&source, inputs.database)
        {
            let (_, _, walk) = self.readers(db)?;
            let (load, held) = walk.report_load(subject, gives.kept);
            place = held.map(|(sequence, line)| match line {
                NO_LINE => source.sequence(scope),
                line => ScopeSequence::Database {
                    ordinal: sequence.ordinal(),
                    line: line as usize,
                },
            });
            if let Some(place) = &place {
                if let Some(index) = self.subject_held(id, place) {
                    return Ok(Loaded::Held(index));
                }
            }
            // A Bioseq that a description line's second lookup loaded, by another line than the
            // id's own lookup gives.
            let by_display = place.as_ref().is_some_and(|place| {
                self.display_loads.contains(place) && source.sequence(scope) != *place
            });
            if by_display
                || gives.other_line
                || !matches!(load, Some(HitLoad::Loaded | HitLoad::Placed))
            {
                return Err(refused_in(inputs.formats(), SCOPE_ELSEWHERE));
            }
        }
        Ok(Loaded::Admit(source, place))
    }

    /// The subject of the Bioseq `place` that the scope holds for `id`: the one that its handle
    /// found before, else the first loaded by that line; `None` for a Bioseq that is no loaded
    /// subject (one that `index_unread` admitted is loaded by its first read, `subject_index`).
    fn subject_held(&self, id: &ParsedSeqId, place: &ScopeSequence) -> Option<usize> {
        let cached = handle_key(id).and_then(|handle| self.load_of(handle));
        cached
            .or_else(|| self.by_sequence.get(place).copied())
            .filter(|index| !self.unnoted.contains(index))
    }

    // NCBI reference (598d8ae6): c++/src/objmgr/scope_info.cpp:832-842
    /// `loaded_source` of an id that the database's lookup does not find: the subject whose Bioseq
    /// the scope holds for it; `missing`, the refusal of the lookup, where it holds none (NCBI's
    /// loader then gives none, and the scope asks NCBI's servers).
    fn held_without_lookup(
        &mut self,
        inputs: &ObjectInputs<'db>,
        db: &'db SeqDb,
        id: &ParsedSeqId,
        missing: anyhow::Error,
    ) -> Result<Loaded> {
        let (_, _, walk) = self.readers(db)?;
        let place = match walk.report_display(&IdKeys::of(id)) {
            DisplayFound::Nowhere => return Err(missing),
            DisplayFound::Bioseq {
                sequence,
                line,
                loaded: false,
            } => Some(ScopeSequence::Database {
                ordinal: sequence.ordinal(),
                line,
            }),
            DisplayFound::Bioseq { .. } | DisplayFound::Unknown => None,
        };
        place
            .and_then(|place| self.subject_held(id, &place))
            .map(Loaded::Held)
            .ok_or_else(|| refused_in(inputs.formats(), SCOPE_ELSEWHERE))
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:497-498, 853, 1588
    /// The moment of the handles right after the first lookup and load of the subject `s_idx` by
    /// a row (`index_of`; after the prefetch's loads where it runs), at which NCBI's description
    /// line of that sequence looks its display id up (`ScopeBioseqs::display_holding`); `None`
    /// where the handles are not kept, no row looked it up or no lookup of it asks the handles
    /// (`display_asks`; a lookup then sees them now, with the same answer).
    pub(super) fn looked_at(&self, s_idx: usize) -> Option<u32> {
        let at = self
            .looked
            .binary_search_by_key(&s_idx, |&(at, _)| at)
            .ok()?;
        self.looked[at].1
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_aux.cpp:1111-1115
    // NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:658-698
    /// The subjects of the prefetch (`LoadSequencesToScope`: `GetBioseqHandles` of the ids of
    /// every Seq-align, `ids`, each resolved once by the loader in NCBI's pass order and not by
    /// what its loads before hold): where an id's sequence is another than the one that its lookup
    /// gives (`ScopeWalk::bulk`), the object is refused. The subjects come in the order of that
    /// pass, the order of their loads (`QueryLookups::load_subjects`), those of the request's
    /// Bioseqs before them. The lookups come piece by piece of that pass (`pass_pieces`), each
    /// piece's before its loads and after the loads of the pieces before it, which register the
    /// ids of their definition lines (`ScopeBioseqs::note_load`; line RG-F3 item WKF, probe X1L).
    /// That order decides an answer only where the lookups see the handles at their moment
    /// (`ScopeBioseqs::keeps_handles`), a database loads and an id of the pass asks the
    /// handles (`relation::asks_name_blockers`); elsewhere the pieces are not taken. With a
    /// database: whether one of them is a subject that no Bioseq holds
    /// (`SubjectSource::NoBioseq`; `false` without one), and whether the load of one of those
    /// throws (`SubjectSource::load_throws`), which ends NCBI's loads there
    /// (`GetBioseqHandles`, whose loop over the handles stops at the throw; the prefetch's `catch`
    /// writes its warning): each database sequence may then have been loaded before the throw
    /// or not (`ScopeWalk::failed_prefetch`), which is refused only where that order shows
    /// (`PREFETCH_THROW_ORDER`: a text of the loads, or the handles' moment of a lookup).
    pub(super) fn prefetch<'i>(
        &mut self,
        inputs: &ObjectInputs<'db>,
        scope: &ScopeBioseqs<'_, '_>,
        ids: &[&'i ParsedSeqId],
    ) -> Result<(bool, bool)> {
        let mut seen: FxHashSet<&ParsedSeqId> = FxHashSet::default();
        let mut last_seen: Option<&ParsedSeqId> = None;
        let has_known = !self.keys.is_empty();
        // Whether the pieces can decide: an id of the pass asks the handles
        // (`asks_name_blockers`; the lookups of the ids known before make none, which takes the
        // pieces where they did not need to, with the same answers).
        let pieces_decide = inputs.database.is_some()
            && scope.keeps_handles()
            && ids.iter().any(|id| asks_name_blockers(id));
        // The ids to look up after the pieces are known, where they decide.
        let mut todo: Vec<&ParsedSeqId> = Vec::new();
        // The lookups of one piece (the order of the ids, no load between them) as the ids come,
        // where the pieces do not decide; else after the pieces are known.
        let mut pending: Vec<(&ParsedSeqId, SubjectSource)> = Vec::new();
        // NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:658-698
        // The pass holds the first text of each handle (`text_key`); after the admits the ids of
        // its other texts take its answer.
        let mut handles: FxHashSet<HandleKey> = FxHashSet::default();
        let mut others: Vec<(&ParsedSeqId, HandleKey)> = Vec::new();
        for &id in ids {
            if last_seen == Some(id) {
                continue;
            }
            last_seen = Some(id);
            if (!has_known || self.known(id).is_none()) && seen.insert(id) {
                if let Some(key) = Self::text_key(inputs, id) {
                    if self.by_handle.contains_key(&key) || !handles.insert(key) {
                        others.push((id, key));
                        continue;
                    }
                }
                if pieces_decide {
                    todo.push(id);
                } else {
                    pending.push((id, self.prefetched_source(inputs, scope, id)?));
                }
            }
        }
        // Several pieces only where they can decide and LOSAT knows them (`pass_pieces`); else
        // one.
        let pieces = pieces_decide
            .then(|| pass_pieces(ids))
            .flatten()
            .filter(|pieces| pieces.iter().any(|&piece| piece != 0));
        pending.reserve(todo.len());
        // Where the pieces are taken, the loop below notes the loads of every piece, so that
        // their admits do not note them a second time.
        let loads_noted = pieces.is_some();
        match pieces {
            None => {
                for &id in &todo {
                    pending.push((id, self.prefetched_source(inputs, scope, id)?));
                }
            }
            Some(pieces) => {
                let by_id: FxHashMap<&ParsedSeqId, u32> = ids.iter().copied().zip(pieces).collect();
                let piece_of: Vec<u32> = todo.iter().map(|id| by_id[id]).collect();
                let mut by_piece: Vec<usize> = (0..todo.len()).collect();
                by_piece.sort_by_key(|&at| piece_of[at]);
                let mut found: Vec<(usize, SubjectSource)> = Vec::with_capacity(todo.len());
                for piece in by_piece.chunk_by(|&a, &b| piece_of[a] == piece_of[b]) {
                    for &at in piece {
                        found.push((at, self.prefetched_source(inputs, scope, todo[at])?));
                    }
                    // The piece's loads, which the lookups of the pieces after it see; the last
                    // piece's here too, as no lookup comes before the admits below.
                    for (_, source) in &found[found.len() - piece.len()..] {
                        scope.note_load(source);
                    }
                }
                // In the order of the ids (`found` holds each once).
                found.sort_unstable_by_key(|&(at, _)| at);
                pending.extend(found.into_iter().map(|(at, source)| (todo[at], source)));
            }
        }
        let mut order = Vec::new();
        let mut finds_none = false;
        // Without a database no lookup throws.
        let mut throws = false;
        if let Some((_, db)) = inputs.database {
            let parsed = pending
                .iter()
                .enumerate()
                .filter_map(|(at, (_, source))| match source {
                    SubjectSource::Database {
                        header: ReportedHeader::Parsed(subject),
                        ..
                    } => Some((at, &**subject)),
                    SubjectSource::NoBioseq(_) => {
                        finds_none = true;
                        None
                    }
                    _ => None,
                })
                .collect::<Vec<_>>();
            // A subject whose load throws is one that no Bioseq holds.
            throws = finds_none
                && pending
                    .iter()
                    .any(|(_, source)| source.load_throws().is_some());
            // The loads made before the throw are those of the first handles; the others come at
            // the reports' reads. That order shows only in the texts of the loads and in the
            // handles' moment of a lookup that asks them (`keeps_handles`): there the object is
            // refused, as the search programs refuse a load whose place to the throw they do not
            // know where it writes a text (`common::database::batch_prefetch`).
            if throws
                && (inputs.taxdb.subject_reads_can_post(db)
                    || (scope.keeps_handles()
                        && (pieces_decide
                            || pending.iter().any(|(_, source)| display_asks(source)))))
                && pending
                    .iter()
                    .any(|(_, source)| matches!(source, SubjectSource::Database { .. }))
            {
                return Err(refused_in(inputs.formats(), PREFETCH_THROW_ORDER));
            }
            let (_, _, walk) = self.readers(db)?;
            let elsewhere = |load: &HitLoad| !matches!(load, HitLoad::Loaded | HitLoad::Placed);
            let given_elsewhere = if throws {
                // Each database sequence may have been loaded before the throw
                // (`ScopeWalk::failed_prefetch`); the places then give each Seq-align id its
                // answer (`ScopeWalk::peek`: a blob loaded before that registered the id of the
                // subject that throws gave the pass that blob), as for the search programs'
                // failed prefetch (`HitLoads::prefetched`). The subjects come in the order of
                // the Seq-aligns, that of the reports' reads.
                walk.failed_prefetch(parsed.iter().copied());
                pending.iter().any(|(_, source)| match source {
                    SubjectSource::Database {
                        header: ReportedHeader::Parsed(subject),
                        ..
                    }
                    | SubjectSource::NoBioseq(subject) => elsewhere(&walk.peek(subject)),
                    _ => false,
                })
            } else {
                let answers;
                (order, answers) = walk.bulk_in_order(parsed);
                answers.values().any(elsewhere)
            };
            if given_elsewhere {
                return Err(refused_in(inputs.formats(), SCOPE_ELSEWHERE));
            }
        }
        let mut slots: Vec<Option<(&ParsedSeqId, SubjectSource)>> =
            pending.into_iter().map(Some).collect();
        let mut loaded = vec![false; slots.len()];
        for &at in &order {
            loaded[at] = true;
        }
        for at in 0..slots.len() {
            if !loaded[at] {
                if let Some((id, source)) = slots[at].take() {
                    self.admit(inputs, scope, id, source, loads_noted)?;
                }
            }
        }
        for at in order {
            if let Some((id, source)) = slots[at].take() {
                self.admit(inputs, scope, id, source, loads_noted)?;
            }
        }
        for (id, key) in others {
            if let Some(index) = self.handle_answer(Some(key), id) {
                self.found(id, index);
            }
        }
        Ok((finds_none, throws))
    }

    /// Whether the Seq-align subject id `id`, found before (of a hit that the report reads, or
    /// by `index_unread`), is that of a subject that no Bioseq holds (`SubjectSource::NoBioseq`).
    pub(super) fn finds_no_bioseq(&self, id: &ParsedSeqId) -> bool {
        let read = self.key_at.get(id).map(|&at| self.keys[at].1);
        read.or_else(|| self.unread_at.get(id).copied())
            .is_some_and(|index| matches!(self.sources[index], SubjectSource::NoBioseq(_)))
    }

    /// Whether one subject that a sequence holds is in two of a query's hits (`runs`, their first
    /// sources; `joined`, the hits and sources of the Bioseqs joined to them), whatever the report
    /// shows of them.
    pub(super) fn in_two_hits(
        &self,
        runs: &[u32],
        joined: impl Iterator<Item = (usize, u32)>,
    ) -> bool {
        let hits = runs.iter().copied().enumerate().chain(joined);
        super::pairwise::bioseq_in_hits(hits.filter(|&(_, source)| {
            !matches!(self.sources[source as usize], SubjectSource::NoBioseq(_))
        }))
    }

    /// `source_of` of a Seq-align subject id `id` that the prefetch loads ([`kept_or_refused`]).
    fn prefetched_source(
        &mut self,
        inputs: &ObjectInputs<'db>,
        scope: &ScopeBioseqs<'_, '_>,
        id: &ParsedSeqId,
    ) -> Result<SubjectSource> {
        kept_or_refused(self.source_of(inputs, scope, id)?, inputs.formats())
    }

    // NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:2935-2969
    /// The length that NCBI's `sequence::GetLength` gives for the Seq-align subject id `id` of the
    /// subject `s_idx` where another text of its handle made that subject: the scope keeps the
    /// first text's answer for the handle (`text_key`), and asks the loader for a length by the
    /// id's own text (rows `d75_lcrs_13`, `d75_lcrs_15`, `d75_lcrs_6sl`; `d75_lc_6sl_np`, where
    /// it finds none: 4294967295). `None`: the subject's own.
    pub(super) fn text_length(
        &mut self,
        inputs: &ObjectInputs<'db>,
        scope: &ScopeBioseqs<'_, '_>,
        s_idx: usize,
        id: &ParsedSeqId,
    ) -> Result<Option<i64>> {
        let held = match &self.sources[s_idx] {
            SubjectSource::NoBioseq(subject) if subject.alignment_id() != id => false,
            SubjectSource::Database { .. } if self.other_texts.contains(id) => true,
            _ => return Ok(None),
        };
        let (source, _) = inputs
            .loaders
            .unregistered(|| self.source_of(inputs, scope, id))?;
        match source {
            SubjectSource::Database { .. } => Ok(Some(source_facts(inputs, scope, &source)?.1)),
            _ => Ok(held.then_some(i64::from(u32::MAX))),
        }
    }

    // NCBI reference (598d8ae6): c++/src/objtools/format/sam_formatter.cpp:183-245
    /// Whether NCBI's scope finds for `name`, an id of the Bioseq of the request that the subject
    /// `s_idx` is, a Bioseq that `differs` from it: a query Bioseq, whose data source it asks
    /// first, else the first added of the object's subjects that hold the name (a copy that no
    /// Seq-align finds is not in the scope's places).
    pub(super) fn name_finds_other(
        &self,
        scope: &ScopeBioseqs<'_, '_>,
        s_idx: usize,
        name: &ParsedSeqId,
        differs: impl Fn(Bioseq<'_>, Bioseq<'_>) -> bool,
    ) -> bool {
        // The records of a request with query locations are not asked (`OwnHandleFinds::locations`).
        if scope.own_finds.locations {
            return false;
        }
        let Some(key) = BioseqKey::of_subject(&self.sources[s_idx]) else {
            return false;
        };
        let loaded = |found: &ScopeSequence| self.by_sequence.contains_key(found);
        let found = scope.request_bioseqs(name, loaded);
        found.map_or(true, |found| {
            let first = found.first();
            first.is_some_and(|first| differs(key.bioseq(scope), first.bioseq(scope)))
        })
    }

    /// The sequence of the Seq-align subject id `id`: a query Bioseq of the request, a
    /// `-subject` Bioseq, or the database's loader's answer for the id (not yet loaded), and
    /// whether `x_GetOid` keeps that answer ([`database_sequence_of`]; true for the others).
    fn source_of(
        &mut self,
        inputs: &ObjectInputs<'db>,
        scope: &ScopeBioseqs<'_, '_>,
        id: &ParsedSeqId,
    ) -> Result<(SubjectSource, LoaderGives)> {
        self.source_for(inputs, scope, id, Shown::Subject)
    }

    /// `source_of` of an id of which the report shows `shown`: without a database, of nothing
    /// shown, a miss and several holders are no refusal (`Asked::Unshown`).
    fn source_for(
        &mut self,
        inputs: &ObjectInputs<'db>,
        scope: &ScopeBioseqs<'_, '_>,
        id: &ParsedSeqId,
        shown: Shown,
    ) -> Result<(SubjectSource, LoaderGives)> {
        // The id's own keys, made once for both data sources.
        let own = OwnKeys::of(id);
        let source = match query_source(inputs, scope, &own, id)? {
            Some(source) => source,
            None => match inputs.database {
                None => {
                    let unheld = || {
                        refused_in(
                            inputs.formats(),
                            "a subject id that names no -subject Bioseq of the request, or \
                             several",
                        )
                    };
                    let mut found = scope
                        .subjects_holding(&own, id)
                        .map_err(|what| refused_in(inputs.formats(), &what))?;
                    if let Some(best) = found.filter(|_| shown == Shown::Subject) {
                        if let When::Ordered { letters } = self.when {
                            let before = self.loaded_before(scope, id, best, letters);
                            let before =
                                before.ok_or_else(|| loaded_match_refusal(inputs.formats()))?;
                            self.took_own_key = before.is_some();
                            found = before.map(Finds::One).or(found);
                        } else if let Some(held) = self.loaded_by_own_key(scope, &own, id, best) {
                            self.took_own_key = true;
                            found = Some(Finds::One(held));
                        }
                        if let Some(Finds::One(at)) = found {
                            self.refuse_loaded_match(inputs.formats(), scope, id, at)?;
                        }
                    }
                    match found {
                        Some(Finds::One(at)) => SubjectSource::Bioseq(at),
                        // Built on the miss path alone.
                        None if shown == Shown::Subject => {
                            SubjectSource::no_bioseq(id).ok_or_else(unheld)?
                        }
                        Some(Finds::Several)
                            if shown == Shown::Subject && self.when != When::Dropped =>
                        {
                            return Err(unheld())
                        }
                        None | Some(Finds::Several) => {
                            SubjectSource::unheld(id).ok_or_else(unheld)?
                        }
                    }
                }
                Some((name, db)) => {
                    let (lookup, headers, _) = self.readers(db)?;
                    return database_sequence(
                        (name, db),
                        lookup,
                        headers,
                        id,
                        (inputs.loaders, Some(scope)),
                        inputs.formats(),
                    );
                }
            },
        };
        Ok((source, LoaderGives::AS_IS))
    }

    // NCBI reference (598d8ae6): c++/src/objmgr/scope_info.cpp:865-882
    /// Refuses, in a report without the prefetch, a Seq-align subject id `id` for which LOSAT takes
    /// the `-subject` Bioseq `at`, not loaded yet, where an earlier read loaded another one that
    /// `id` matches (`gb|AB000013.2|LOCN` after `gb||LOCN`): NCBI's scope asks the loaded Bioseqs
    /// for the id and for its weak matches before it loads one. The loaded one is not taken in its
    /// place, as the drivers look the ids up in the archive's order: the Bioseqs loaded are those
    /// of the reads before this one in the report's order (`is_loaded`; not of a hit that the
    /// report does not read, `unnoted`). A read of the query's alignments waits for its end, when
    /// all first ids that its description table reads before are known (`end_query`). Not where the
    /// driver does not know the order (SAM and a sort, but for copies, `matches_read_copy`:
    /// `When::is_unordered`), nor for an id that the report never reads.
    fn refuse_loaded_match(
        &self,
        formats: FormatsName,
        scope: &ScopeBioseqs<'_, '_>,
        id: &ParsedSeqId,
        at: usize,
    ) -> Result<()> {
        if !matches!(self.when, When::InTurn | When::Ordered { .. }) || !Self::reads_load(scope) {
            return Ok(());
        }
        match self.loaded_others(scope, id, at) {
            Ok(others) if others.is_empty() => Ok(()),
            Ok(_) | Err(_) => Err(loaded_match_refusal(formats)),
        }
    }

    // NCBI reference (598d8ae6): c++/src/objmgr/scope_info.cpp:823-838, 865-882
    /// The `-subject` Bioseq that a read of `id` in NCBI's order (`When::Ordered`) finds among
    /// those loaded before it, where `best` is the choice among all: `CDataSource_ScopeInfo`
    /// asks the loaded Bioseqs for the id, then for each id that it matches weakly, before its data
    /// source loads one (row `d75_zb4_0sh3_np`: `gb|AB000013|` after `gb|AB000013.2|` shows the
    /// Bioseq of the latter in a hit of its own). `Some(None)` where none of them matches: the read
    /// loads `best`. `None` where memory addresses decide which of several it is, but where the
    /// report shows only `letters` of it and all have one `Seq-inst`: the first of them then, with
    /// each kept in `shown_by`.
    fn loaded_before(
        &mut self,
        scope: &ScopeBioseqs<'_, '_>,
        id: &ParsedSeqId,
        best: Finds,
        letters: bool,
    ) -> Option<Option<usize>> {
        if !Self::reads_load(scope) {
            return Some(None);
        }
        let others = match best {
            Finds::One(at) => self.loaded_others(scope, id, at),
            Finds::Several => {
                let loaded = |at: usize| {
                    let index = self.subject_of_bioseq(scope, at);
                    index.is_some_and(|index| self.is_loaded(index))
                };
                found_bioseqs(scope, loaded, id)
            }
        };
        let others = others.ok()?;
        let first = others.first().copied();
        if others.len() > 1 {
            let inst = |at: usize| scope.subjects[at].value().field(member::bioseq::INST).value;
            let one = others.windows(2).all(|pair| inst(pair[0]) == inst(pair[1]));
            let key = FoundKey::of(id).filter(|_| letters && one)?;
            self.shown_by.insert(key, others);
        }
        Some(first)
    }

    // NCBI reference (598d8ae6): c++/src/objmgr/scope_info.cpp:865-882
    /// The `-subject` Bioseq that a read in turn of `id`, of the own keys `own`, takes in a report
    /// without the prefetch in the place of `best`, the choice among all matches (or several, of a
    /// handle that unequal Bioseqs hold): where that one is not loaded and the loaded match is the
    /// one Bioseq that the own keys find, by another handle, that one (`gb|AB000013|LOCN` after
    /// `gb|AB000013|`, beside `gb|AB000013.1|LOCN`: NCBI BLAST+ 2.17.0 shows the Bioseq of
    /// `gb|AB000013|` for both). A read of the alignments has before it those that the driver
    /// looked up before, and `end_query` asks whether the table loads the better match before it
    /// (`best_match_loaded`). Under a sort the reads before are those that the driver looked up
    /// before, and `own_key_found_other` decides the others. With query locations the hits' reads
    /// load the Bioseqs in the same way; one that a location loaded is a query's, found before this
    /// (`query_source`).
    fn loaded_by_own_key(
        &self,
        scope: &ScopeBioseqs<'_, '_>,
        own: &OwnKeys,
        id: &ParsedSeqId,
        best: Finds,
    ) -> Option<usize> {
        let read = |index: usize| match self.when {
            When::Alignments | When::Letters => !self.unnoted.contains(&index),
            _ => self.is_loaded(index),
        };
        if matches!(self.when, When::Unordered | When::Never | When::Dropped)
            || !scope.own_finds.at_reads
        {
            return None;
        }
        let Some(Finds::One(held)) = scope.subject_ids.finds_itself(own) else {
            return None;
        };
        let others = match best {
            Finds::One(at) if at == held => return None,
            Finds::One(at) => self.others_read(scope, id, at, read),
            Finds::Several => {
                let loaded = |at: usize| self.subject_of_bioseq(scope, at).is_some_and(&read);
                found_bioseqs(scope, loaded, id)
            }
        };
        others.is_ok_and(|others| others == [held]).then_some(held)
    }

    /// The loaded `-subject` Bioseq that NCBI's scope finds for `id` in the place of the Bioseq
    /// `at`, where that one is not loaded and the two are not equal: each that it may be where the
    /// memory addresses decide (an error: LOSAT does not know whether one matches).
    fn loaded_others(
        &self,
        scope: &ScopeBioseqs<'_, '_>,
        id: &ParsedSeqId,
        at: usize,
    ) -> std::result::Result<Vec<usize>, Cow<'static, str>> {
        self.others_read(scope, id, at, |index| self.is_loaded(index))
    }

    /// `loaded_others`, a Bioseq being loaded where `read` says so of its subject index.
    fn others_read(
        &self,
        scope: &ScopeBioseqs<'_, '_>,
        id: &ParsedSeqId,
        at: usize,
        read: impl Fn(usize) -> bool,
    ) -> std::result::Result<Vec<usize>, Cow<'static, str>> {
        let loaded = |at: usize| self.subject_of_bioseq(scope, at).is_some_and(&read);
        if scope.subjects_matched_weakly(id).is_none() || loaded(at) {
            return Ok(Vec::new());
        }
        let value = |at: usize| scope.subjects[at].value().value;
        let mut others = found_bioseqs(scope, loaded, id)?;
        if others.iter().all(|&other| value(other) == value(at)) {
            others.clear();
        }
        Ok(others)
    }

    /// The subject index of the sequence `source` that the Seq-align subject id `id` found; a
    /// database sequence that no subject is yet is a load of the object, in the order of NCBI's
    /// loads (`LoaderRun::note_source`), whose handles the scope notes (`ScopeBioseqs::note_load`)
    /// unless `load_noted` (the prefetch's pieces noted it before).
    fn admit(
        &mut self,
        inputs: &ObjectInputs<'db>,
        scope: &ScopeBioseqs<'_, '_>,
        id: &ParsedSeqId,
        source: SubjectSource,
        load_noted: bool,
    ) -> Result<usize> {
        let note = if load_noted { Note::Noted } else { Note::Load };
        let index = self.subject_index(inputs, scope, id, source, note)?;
        Ok(self.found(id, index))
    }

    /// Keeps the subject index `index` that the Seq-align subject id `id` found, which it returns.
    fn found(&mut self, id: &ParsedSeqId, index: usize) -> usize {
        let key_at = self.keys.len();
        self.key_at.insert(id.clone(), key_at);
        self.keys.push((id.clone(), index));
        self.last = Some(key_at);
        // `text_key` of an id of a database's object; without a database nothing asks it.
        let by_text = !matches!(self.sources[index], SubjectSource::Bioseq(_));
        if self.sources[index].is_own_load() || (by_text && asks_no_server(id)) {
            if let Some(handle) = handle_key(id) {
                self.by_handle.entry(handle).or_insert(index);
            }
        }
        index
    }

    // NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:440-449
    // NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:3280-3335
    /// The subject index of the sequence `source`: a database sequence is a load of the object, in
    /// the order of NCBI's loads (`LoaderRun::note_source`), whose handles the scope notes as
    /// `note` says; a subject that `index_unread` admitted is loaded at its first read. Each load
    /// of a database sequence with parsed Seq-ids is a subject of its own, also by the line of a
    /// subject before (`gb|A.1|` and `gb|A|`, both asked by the prefetch): the loader's blob id
    /// holds the handle asked, and the scope makes a Bioseq of each blob. An id of a handle asked
    /// before is that load's.
    fn subject_index(
        &mut self,
        inputs: &ObjectInputs<'db>,
        scope: &ScopeBioseqs<'_, '_>,
        id: &ParsedSeqId,
        source: SubjectSource,
        note: Note,
    ) -> Result<usize> {
        let sequence = source.sequence(scope);
        if let Some(&index) = self.by_sequence.get(&sequence) {
            let first_read =
                note != Note::Unread && !self.unnoted.is_empty() && self.unnoted.remove(&index);
            if first_read {
                self.first_reads.push(index);
                Self::note(inputs, scope, &self.sources[index], note);
                self.note_late(scope, index);
            }
            if first_read || note == Note::Unread || !source.is_own_load() {
                return Ok(index);
            }
            let asked = handle_key(id).and_then(|handle| self.load_of(handle));
            if let Some(index) = asked {
                return Ok(index);
            }
        }
        let facts = source_facts(inputs, scope, &source)?;
        match note {
            Note::Unread => {
                self.unnoted.insert(self.sources.len());
            }
            Note::Load | Note::Noted => {
                Self::note(inputs, scope, &source, note);
            }
        }
        if scope.keeps_handles() && display_asks(&source) {
            self.looked.push((self.sources.len(), None));
        }
        let index = self.sources.len();
        self.by_sequence.entry(sequence).or_insert(index);
        self.sources.push(source);
        self.facts.push(facts);
        if note != Note::Unread {
            self.note_late(scope, index);
        }
        Ok(index)
    }

    /// The first look-up of the subject `index`, for the read of now (`when`): kept in `late` where
    /// NCBI's report does not load it in turn.
    fn note_late(&mut self, scope: &ScopeBioseqs<'_, '_>, index: usize) {
        if !matches!(
            self.when,
            When::InTurn | When::Ordered { .. } | When::Sorted
        ) && Self::reads_load(scope)
            && matches!(self.sources[index], SubjectSource::Bioseq(_))
        {
            self.late.insert(index);
        }
    }

    /// The load of the subject `source` in the loaders and, as `note` says, its ids in the
    /// handles.
    fn note(
        inputs: &ObjectInputs<'db>,
        scope: &ScopeBioseqs<'_, '_>,
        source: &SubjectSource,
        note: Note,
    ) {
        if let Some(database) = inputs.database {
            inputs.loaders.note_source(database, source);
        }
        if note == Note::Load {
            scope.note_load(source);
        }
    }

    /// The object's readers of the database `db`, opened at the first load.
    fn readers(
        &mut self,
        db: &'db SeqDb,
    ) -> Result<&mut (SeqidLookup<'db>, HeaderReader<'db>, ScopeWalk)> {
        if self.db_readers.is_none() {
            let lookup = db
                .seqid_lookup()
                .map_err(|error| database_error(error, PROGRAM))?;
            let headers = HeaderReader::new(db, false);
            let walk = ScopeWalk::new(LoadsBefore::none(), Some(false));
            self.db_readers = Some((lookup, headers, walk));
        }
        Ok(self.db_readers.as_mut().expect("opened above"))
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:766-768
    /// The load of the query `query` at the start of its block (`x_PrintTabularReport`'s
    /// `GetBioseqHandle`) where the database's loader gives it (`QueryLookups::block_query`):
    /// after the prefetch's loads of every subject, and where the prefetch is off after the rows
    /// of the queries before. A query location's Seq-id takes the scope's places as a subject's
    /// ([`ScopeWalk::load`]); one that they do not answer with the sequence that its own
    /// definition line makes is refused.
    fn load_query(&mut self, inputs: &ScopeInputs<'db>, query: &QueryEntry<'_>) -> Result<()> {
        let (Some(_), Some((_, db))) = (&query.loaded, inputs.database) else {
            return Ok(());
        };
        let (_, _, walk) = self.readers(db)?;
        load_located(walk, query, inputs.format)
    }
}

/// The load of the query location `query` at the scope's places `walk` ([`ScopeWalk::load`],
/// nothing for a query of a Bioseq): one that they do not answer with the sequence that its own
/// definition line makes is refused in the formats `format`.
pub(super) fn load_located(
    walk: &mut ScopeWalk,
    query: &QueryEntry<'_>,
    format: FormatsName,
) -> Result<()> {
    let Some(subject) = &query.loaded else {
        return Ok(());
    };
    if !matches!(walk.load(subject), HitLoad::Loaded | HitLoad::Placed) {
        return Err(refused_in(
            format,
            "a query location whose database sequence NCBI BLAST+'s scope finds otherwise",
        ));
    }
    Ok(())
}

/// Whether a lookup of the display id of the subject `source` (`ScopeBioseqs::display_holding`,
/// an id of its definition lines) can ask the handles (`relation::asks_name_blockers`), so that
/// its answer can depend on its moment (`Subjects::looked_at`): a parsed database sequence with
/// such an id. Asked of every id of its lines, not only of the display id.
fn display_asks(source: &SubjectSource) -> bool {
    matches!(
        source,
        SubjectSource::Database {
            header: ReportedHeader::Parsed(subject),
            ..
        } if subject
            .deflines()
            .iter()
            .flat_map(|line| line.ids.iter())
            .any(asks_name_blockers)
    )
}

/// Whether the subject `source` is a nucleotide sequence and its length (`GetSequenceType`,
/// `GetBioseqLength`): the database's residue type and the sequence's length, or the Bioseq's.
fn source_facts(
    inputs: &ObjectInputs<'_>,
    scope: &ScopeBioseqs<'_, '_>,
    source: &SubjectSource,
) -> Result<(bool, i64)> {
    Ok(match *source {
        SubjectSource::Database { ordinal, .. } => {
            let (_, db) = inputs.database.expect("a database subject");
            let nucleotide = db.seqtype() != SeqType::Protein;
            let length = if nucleotide {
                db.nucleotide_length(ordinal).map(|length| length as i64)
            } else {
                db.protein_length(ordinal).map(i64::from)
            }
            .map_err(|error| database_error(error, PROGRAM))?;
            (nucleotide, length)
        }
        SubjectSource::Bioseq(at) => {
            let bioseq = scope.subjects[at];
            (!bioseq_protein(bioseq), bioseq.length().unwrap_or(0))
        }
        SubjectSource::Query(at) => {
            let query = &scope.queries[at];
            (query.nucleotide, query.length)
        }
        // NCBI reference (598d8ae6): c++/src/objmgr/util/seq_loc_util.cpp:71-85
        // No Bioseq: no length (the reports that write one write their own, `Hit_len` 0 and
        // `len` -1). Its residue type is the scope's for an id that nothing holds, as a query
        // location's (`unheld_id_nucleotide`): not nucleotide without a database, whatever the
        // program. A TBLASTX archive's tabular row of such a subject so converts its Std-seg
        // without `CreateTranslatedDensegFromNADenseg` (`tabular.cpp:913-924`, rows `btx_txqcv_*`).
        SubjectSource::NoBioseq(_) => (unheld_id_nucleotide(inputs.database.map(|(_, db)| db)), 0),
    })
}

// NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:2972-3006
// NCBI reference (598d8ae6): c++/src/objmgr/data_loader.cpp:471-479
// NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:336-343
/// Whether NCBI's scope (`GetSequenceType`) takes a Seq-id that no Bioseq holds as nucleotide,
/// in a formatter of the database `database`: a database's loader gives the database's residue
/// type for any Seq-id, which the scope takes as found; without a database no place knows the id
/// (`eMol_not_set`, not nucleotide), whatever the program. The one rule of a query location
/// that nothing holds (`QueryEntry::unresolved`) and of a subject that no Bioseq holds
/// (`SubjectSource::NoBioseq` in `source_facts`).
fn unheld_id_nucleotide(database: Option<&SeqDb>) -> bool {
    database.is_some_and(|db| db.seqtype() != SeqType::Protein)
}

/// What LOSAT's refusal at a row where NCBI has no result (`report::tabular::row_stop_refusal`)
/// says of the subject `subject` that no Bioseq holds ([`SubjectSource::NoBioseq`]): its
/// Seq-align id, as `failed_database_subject` names a database sequence.
fn failed_no_bioseq(subject: &ParsedSubject) -> String {
    let id = String::from_utf8_lossy(&subject.alignment_fasta()).into_owned();
    if subject.lookup_throws().is_some() {
        return format!(
            "subject Seq-id {id}, whose lookup in the database throws on the id itself, by which \
             NCBI BLAST+'s scope gets no Bioseq"
        );
    }
    format!(
        "subject Seq-id {id} is a local or SRA Seq-id that neither the request nor the database \
         holds, by which NCBI BLAST+'s scope gets no Bioseq"
    )
}

/// What NCBI's loader does with the sequence that a Seq-align id's lookup gives
/// ([`database_sequence_of`]).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct LoaderGives {
    /// Whether `x_GetOid` keeps the sequence for the id.
    kept: bool,
    /// Whether the loaded Bioseq is of another definition line than the one that the formatters
    /// take for the id (`ParsedSubject::unfetchable`), so that LOSAT does not know its report.
    /// The Bioseqs that the scope holds are asked before the loader: one that it finds for the id
    /// is the hit's, whatever the loader would give (`Subjects::loaded_source`).
    other_line: bool,
}

impl LoaderGives {
    /// The sequence as it is, or no database sequence.
    const AS_IS: Self = Self {
        kept: true,
        other_line: false,
    };
}

/// The refusal of a database sequence whose load by an id of an archive NCBI's places may answer
/// with another sequence, or with none.
pub(super) const SCOPE_ELSEWHERE: &str =
    "a database sequence that NCBI BLAST+'s lookup of its Seq-align id may not give as it is";

/// The refusal of a description line whose second lookup, by the display id, finds a Bioseq that
/// LOSAT does not know (`Subjects::hit_title`).
pub(super) const DISPLAY_ELSEWHERE: &str = "a hit whose description line has the title of the \
     sequence that NCBI BLAST+'s scope finds for its display id, which LOSAT does not know";

// NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:379-424
// NCBI reference (598d8ae6): c++/src/objtools/data_loaders/genbank/dispatcher.cpp:261-266
/// The refusal of a Seq-align id whose database sequence NCBI's scope does not get by that id (an
/// empty Bioseq handle, [`empty_handle_asks_servers`]): blast_formatter's scope then asks its
/// GenBank loader, which asks NCBI's servers for the id. It covers every id that the GenBank
/// loader asks for (not `asks_no_server`) whose load the lookup gives as it is and leaves that
/// handle: the sequence's own empty handle (`ParsedSubject::scope_finds_none`, line RG-KB item
/// 12), and every `loaded_find` `NotFound`, such as the pdb blank chain `pdb|1ABC|` of a sequence
/// `pdb|1ABC|A` or `pir|AB12|` of a Bioseq that holds it by the name alone (`gb||AB12`) where the
/// sequence's line `gb|AB34|NAMEX` blocks that name (line RG-KB item 12i-c). The scope's fall
/// through to its GenBank loader is the same for each, but only the pdb blank chain was probed
/// (probe i2/bf of line DBID item pdbblank: the GetRecords request for that id on the archive of
/// `tests/db_search/kb12i/pv4`, retried every 30 s). Where another hit of the archive loaded that
/// sequence, NCBI asks no server (line DBID item pdbblank); LOSAT refuses there too, as it does not
/// write that output yet.
const SCOPE_ASKS_SERVERS: &str = "a Seq-align id whose database sequence NCBI BLAST+'s scope does \
     not get by that id (an empty Bioseq handle), for which NCBI BLAST+ then asks NCBI's servers, \
     unless another hit of the archive loaded that sequence,";

/// The refusal of a Seq-id whose lookup in the database fails on a file, or of a row's query id
/// or a query location whose lookup throws (`LoaderOid::taken`).
const LOOKUP_THROWS: &str = "an id whose lookup in the database throws, where NCBI BLAST+'s \
     data loader may give a sequence loaded before";

/// The refusal of an object whose prefetch loads database sequences and a subject whose lookup
/// throws on the id, where the loads' order to the throw shows (`Subjects::prefetch`).
const PREFETCH_THROW_ORDER: &str = "database sequences that NCBI BLAST+'s prefetch loads before \
     or after an id whose lookup in the database throws, where that order shows in the texts of \
     the loads or in the Seq-id handles that a lookup asks";

/// What NCBI's BLAST database data loader resolves for a Seq-id (`resolve_database_oid`).
#[derive(Debug, PartialEq, Eq)]
enum LoaderOid {
    /// This OID, and whether an earlier load supplied it.
    Found(u32, bool),
    /// Neither an earlier load nor the database's lookup holds the id.
    NotFound,
    /// No earlier load holds the id, and the database's lookup throws this exception on the id
    /// itself, before it reads a file (`SeqidLookup::throws_on_id`). Boxed: every lookup's
    /// answer stays two words, as the OID's alone was (`Subjects::source_of`'s cost per id).
    Throws(Box<crate::ncbi_exception::NcbiException>),
}

impl LoaderOid {
    /// The OID and whether an earlier load supplied it, `None` where nothing holds the id; a
    /// lookup that throws is refused in the formats `format` (`LOOKUP_THROWS`): a row's query id
    /// and a query location, which LOSAT does not take through such a lookup.
    fn taken(self, format: FormatsName) -> Result<Option<(u32, bool)>> {
        match self {
            LoaderOid::Found(oid, from_loader) => Ok(Some((oid, from_loader))),
            LoaderOid::NotFound => Ok(None),
            LoaderOid::Throws(_) => Err(refused_in(format, LOOKUP_THROWS)),
        }
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:393
// NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:440-449
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbimpl.cpp:1381-1459
/// The database OID that NCBI's BLAST database data loader resolves from an earlier load's
/// registered OID (`hit`, `LoaderRun::resolve`) and the restricted database's own lookup
/// (`found`, `SeqidLookup::seqid_to_oid`): `Found` with whether the earlier load supplied it,
/// `NotFound` where neither holds the id, and where no earlier load holds it and the lookup
/// fails, `Throws` with the exception that the lookup throws on the id itself (`throws`,
/// `SeqidLookup::throws_on_id`: the line `PIG:abc` of an archive over a database that makeblastdb
/// made with `gnl|PIG|abc`, NCBI BLAST+ 2.17.0, line DBID pig-bf-throws), else (a file's error)
/// LOSAT's refusal in the formats `format` (`LOOKUP_THROWS`).
fn resolve_database_oid<E>(
    hit: Option<u32>,
    found: std::result::Result<Option<u32>, E>,
    throws: impl FnOnce() -> Option<crate::ncbi_exception::NcbiException>,
    format: FormatsName,
) -> Result<LoaderOid> {
    match (hit, found) {
        (Some(oid), _) => Ok(LoaderOid::Found(oid, true)),
        (None, Ok(Some(oid))) => Ok(LoaderOid::Found(oid, false)),
        (None, Ok(None)) => Ok(LoaderOid::NotFound),
        (None, Err(_)) => match throws() {
            Some(exception) => Ok(LoaderOid::Throws(Box::new(exception))),
            None => Err(refused_in(format, LOOKUP_THROWS)),
        },
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:393
// NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:440-449
/// [`resolve_database_oid`] for `id` in `(name, db)` through `lookup` and `loaders`.
fn lookup_database_oid(
    (name, db): (&[u8], &SeqDb),
    lookup: &SeqidLookup<'_>,
    id: &ParsedSeqId,
    loaders: &LoaderRun,
    format: FormatsName,
) -> Result<LoaderOid> {
    let found = lookup.seqid_to_oid(id);
    let protein = db.seqtype() == SeqType::Protein;
    let hit = loaders.resolve((name, protein), id, &found, format)?;
    resolve_database_oid(hit, found, || lookup.throws_on_id(id), format)
}

// NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:393
// NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:440-449
/// The database sequence that NCBI's BLAST database data loader serves for the Seq-id `id` (a
/// Seq-align subject id, or a row's query id): the first OID of the restricted database's
/// lookup (`seqid_to_oid`), its header read for `id` as the loader builds its Bioseq
/// (`read_header_of_id`: the definition line that holds `id`, which can be another than the
/// search programs' Seq-align id). Not found is NCBI's ask of its servers, or for an id of
/// `asks_no_server` no sequence and no ask (`SubjectSource::NoBioseq`: an empty Bioseq handle,
/// which every format writes as NCBI does, the tables up to a row where NCBI has no result,
/// `failed_no_bioseq`); a lookup that throws on the id itself is such a subject whose loads
/// throw (`SubjectSource::thrown`); a lookup that fails on a file, a
/// header with a UTF8String, a parsed header whose Bioseq NCBI's lookup or loader may not give as
/// it is ([`load_given`]: `ParsedSubject::found`, `unfetchable`, `bioseq_load_throws`,
/// `empty_handle`, or a Bioseq whose ids NCBI's scope may not find for `id`, [`scope_find`],
/// with the lookup's handles: those of the scope `scope` of the pair `loaders`, unknown where
/// there is none yet; an empty handle for which NCBI asks its servers,
/// [`empty_handle_asks_servers`], in its own words) are refused; an id that an earlier load
/// registered gives that load's OID (`LoaderRun::resolve`, refused where the map may have dropped
/// it). With the sequence, whether `x_GetOid` keeps it for `id` ([`database_sequence_of`]; true
/// for no sequence). The scope's places ([`ScopeWalk::report_load`], with whether `x_GetOid` keeps
/// it) are asked at the load, and the load's ids kept for the objects
/// after it (`LoaderRun::note_source`), by the caller.
fn database_sequence(
    (name, db): (&[u8], &SeqDb),
    lookup: &SeqidLookup<'_>,
    headers: &HeaderReader<'_>,
    id: &ParsedSeqId,
    (loaders, scope): (&LoaderRun, Option<&ScopeBioseqs<'_, '_>>),
    format: FormatsName,
) -> Result<(SubjectSource, LoaderGives)> {
    let resolved = match lookup_database_oid((name, db), lookup, id, loaders, format)? {
        LoaderOid::Found(oid, from_loader) => (oid, from_loader),
        LoaderOid::Throws(exception) => {
            return Ok((SubjectSource::thrown(id, *exception), LoaderGives::AS_IS))
        }
        LoaderOid::NotFound => {
            if let Some(source) = SubjectSource::no_bioseq(id) {
                return Ok((source, LoaderGives::AS_IS));
            }
            let mut fasta = Vec::new();
            crate::seqid::label::fasta(id, &mut fasta);
            return Err(Refusal::NotInDatabase {
                database: String::from_utf8_lossy(name).into_owned(),
                id: String::from_utf8_lossy(&fasta).into_owned(),
            }
            .into());
        }
    };
    database_sequence_of(db, headers, id, resolved, format, scope)
}

// NCBI reference (598d8ae6): c++/src/objtools/data_loaders/genbank/dispatcher.cpp:261-266
// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_scope_src.cpp:249-260
/// Whether NCBI's last loader of a Seq-id, GenBank's, asks NCBI's servers for none of the
/// sequence of `id`: a local id, or a general id of the database `SRA` in any case
/// (`gnl|SRA|...`, `gnl|sra|...`). For such an id that neither the database nor the `-subject`
/// Bioseqs hold, NCBI's scope finds no sequence and makes no server call; for another, it asks
/// NCBI's servers. The one test of this for every Seq-id that the scope looks up (subjects,
/// query locations, rows' query ids).
pub(super) fn asks_no_server(id: &ParsedSeqId) -> bool {
    match id {
        ParsedSeqId::Local(_) => true,
        ParsedSeqId::General(tag) => tag.db.eq_ignore_ascii_case(b"SRA"),
        _ => false,
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:393-417
// NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:440-449
/// Builds [`SubjectSource::Database`] for `id` from a resolved `(oid, from_loader)` pair
/// (`lookup_database_oid`), refused where [`load_given`] is, with the handles of the
/// scope `scope` at this lookup (`ScopeBioseqs::with_blockers`; `None`, a query location read
/// before the scope exists: not known, `NameBlockers::Unknown`): the one place where a database
/// load asks the run's handles. With it, whether `x_GetOid` keeps the sequence that the
/// database's lookup gives (false where `from_loader` is, the loader's map of ids, which it
/// answers first, did not give it, and none of its ids, `GetSeqIDs`, every definition line's,
/// compares equal to the handle's Seq-id: `ParsedSubject::loader_id`;
/// `algorithm::common::database::loader_keeps`, the test of `loader_oid` too, of a header with
/// parsed Seq-ids). Where it does not, the loader serves nothing for `id`, and NCBI's scope asks
/// its next loader, GenBank's, which asks NCBI's servers but for an id of [`asks_no_server`] (line
/// RG-KB item 12i-d2: `pir|AB12|` of `tests/db_search/kb12ic/al8`, whose lookup gives `aAo` by
/// the name `AB12` of its `lcl|AB12`; NCBI BLAST+ 2.17.0 writes the description line
/// `pir|AB12| Unknown` and stops), not the other sequence that holds `id`; but only once the
/// scope's places before the loader (its cache, its index of the Bioseqs that it holds, the
/// loader's map) give no Bioseq for `id`, which the load of a hit that a report reads asks
/// ([`ScopeWalk::report_load`]); the other lookups of this module, the prefetch's among them
/// (which loads every hit, read or not), ask only their caller's own places before the loader,
/// where they have any ([`kept_or_refused`]); without the prefetch, a hit that NCBI's report
/// never reads makes no load and so no such test (`Subjects::index_unread`).
fn database_sequence_of(
    db: &SeqDb,
    headers: &HeaderReader<'_>,
    id: &ParsedSeqId,
    (oid, from_loader): (u32, bool),
    format: FormatsName,
    scope: Option<&ScopeBioseqs<'_, '_>>,
) -> Result<(SubjectSource, LoaderGives)> {
    let ordinal = db.ordinal_of(oid);
    if db.utf8_string_path(ordinal).is_some() {
        return Err(refused_in(
            format,
            "a database sequence whose header holds a UTF8String",
        ));
    }
    let header = read_header_of_id(headers, ordinal, id, from_loader, PROGRAM)?;
    let mut gives = LoaderGives::AS_IS;
    if let ReportedHeader::Parsed(subject) = &header {
        gives.kept = from_loader || loader_keeps(subject.defline_set(), &subject.loader_id());
        let find = scope.map_or_else(
            || scope_find(subject, id, NameBlockers::Unknown),
            |scope| scope.with_blockers(|blockers| scope_find(subject, id, blockers)),
        );
        if empty_handle_asks_servers(subject, id, find) {
            return Err(refused_in(format, SCOPE_ASKS_SERVERS));
        }
        match load_given(subject, id, find) {
            Given::AsIs => {}
            Given::OtherLine => gives.other_line = true,
            Given::Elsewhere => return Err(refused_in(format, SCOPE_ELSEWHERE)),
        }
    }
    let source = SubjectSource::Database {
        oid,
        ordinal,
        header,
    };
    Ok((source, gives))
}

// NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:393-417
/// The sequence `source` of a lookup ([`database_sequence_of`]) where the loader gives it as it is
/// (`gives`), else refused (`SCOPE_ELSEWHERE`): the lookups whose id no place before NCBI's loader
/// answers here (a query location's, read before the scope exists; a row's query id, after the
/// caller's own find in the scope's Bioseqs; the prefetch's, whose pass skips the scope's index
/// and whose cache and `m_Ids` the lookup's `from_loader` already holds).
fn kept_or_refused(
    (source, gives): (SubjectSource, LoaderGives),
    format: FormatsName,
) -> Result<SubjectSource> {
    if gives != LoaderGives::AS_IS {
        return Err(refused_in(format, SCOPE_ELSEWHERE));
    }
    Ok(source)
}

/// The answer of [`load_given`].
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Given {
    /// The Bioseq, and by the line that the formatters show for the id.
    AsIs,
    /// The Bioseq, of another line than that one (`LoaderGives::other_line`).
    OtherLine,
    /// Another sequence, or none, or LOSAT does not know.
    Elsewhere,
}

// NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:440-449
// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:4762
/// How NCBI's lookup and loader give the database sequence `subject` for the id `id` of its load,
/// whose find by NCBI's scope is `find` ([`scope_find`] of that id).
/// [`Given::Elsewhere`] ([`database_sequence_of`]'s refusal, `SCOPE_ELSEWHERE`): the lookup gives
/// another sequence or none (`ParsedSubject::found`), the load throws (`bioseq_load_throws`),
/// the handle is empty (`ParsedSubject::empty_handle`), NCBI's scope does not get its Bioseq for
/// `id`, or gets it or not by the rest of the run's handles (`find`, line RG-KB item 12i-c), or
/// `id` is a `giim` id, which no handle finds again. [`Given::OtherLine`]: the scope
/// gets it but the formatters do not find its definition line (`unfetchable`). The empty handles
/// of an id that NCBI asks its servers for are refused before, in their own words
/// ([`empty_handle_asks_servers`]). A Bioseq that the
/// scope gets by the name of a `pir` or `prf` accession alone (`seqid::relation::
/// found_by_name_alone`: its line holds `id` only by its local form) is the one the formatters
/// show: NCBI BLAST+ 2.17.0 writes its rows (probe P of 12i-d2: `pir|AB12|` of `tests/db_search/
/// kb12ic/al1` gives `aA`'s Bioseq and letters in every format), where `x_GetOid` keeps the
/// sequence, as it does there (`aA`'s second definition line is `pir|AB12`), which
/// [`database_sequence_of`] tests before this.
fn load_given(subject: &ParsedSubject, id: &ParsedSeqId, find: LoadedFind) -> Given {
    if subject.found().is_some() || subject.bioseq_load_throws() || subject.empty_handle() {
        return Given::Elsewhere;
    }
    let by_name = || found_by_name_alone(&subject.bioseq_defline().ids, id);
    match find {
        LoadedFind::NotFound | LoadedFind::Unsure => Given::Elsewhere,
        LoadedFind::Found if !subject.unfetchable() || by_name() => Given::AsIs,
        LoadedFind::Found if matches!(id, ParsedSeqId::Giim(_)) => Given::Elsewhere,
        LoadedFind::Found => Given::OtherLine,
    }
}

/// Whether NCBI's scope gets the Bioseq of the database sequence `subject` that the lookup of `id`
/// loads, for `id` (`seqid::relation::loaded_find`), with the run's other handles `blockers` where
/// they are known (the caller's scope at its lookup, `ScopeBioseqs::with_blockers`, line RG-KB
/// item 12i-d2).
fn scope_find(subject: &ParsedSubject, id: &ParsedSeqId, blockers: NameBlockers<'_>) -> LoadedFind {
    loaded_find(
        &subject.bioseq_defline().ids,
        || subject.deflines().iter().flat_map(|line| line.ids.iter()),
        id,
        blockers,
    )
}

// NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:379-424
// NCBI reference (598d8ae6): c++/src/objtools/data_loaders/genbank/dispatcher.cpp:261-266
/// Whether the load of the database sequence `subject` by the Seq-align id `id`, which the
/// lookup gives as it is and whose build does not throw, leaves NCBI's scope an empty Bioseq
/// handle for `id` (`ParsedSubject::empty_handle`, the search programs' predicate of the same
/// handle, or a `find` of `NotFound`, [`scope_find`] of `id`) for an id of which NCBI's GenBank
/// loader asks NCBI's servers (`asks_no_server`): where the search programs write an empty handle
/// (they have no GenBank loader), blast_formatter's scope asks those servers, so its report is
/// theirs (`SCOPE_ASKS_SERVERS`, as `Refusal::NotInDatabase`, which names the cases and what was
/// probed). The pdb blank chain `pdb|1ABC|` of a sequence `pdb|1ABC|A` (line DBID item pdbblank)
/// is a `NotFound`, not an `empty_handle`: here the lookup's first OID is the loaded sequence
/// itself, its header read for the id.
fn empty_handle_asks_servers(subject: &ParsedSubject, id: &ParsedSeqId, find: LoadedFind) -> bool {
    !asks_no_server(id)
        && subject.found().is_none()
        && !subject.bioseq_load_throws()
        && (subject.empty_handle() || find == LoadedFind::NotFound)
}

/// One subject of the object's rows, by subject index.
struct SubjectEntry<'d> {
    values: SubjectValues<'d>,
    nucleotide: bool,
}

/// The subjects that are Bioseqs of the request (a `-subject` Bioseq, or a query's) as the search
/// programs' records (`TabularSubjects::Records`), by subject index (a database subject's entry
/// is empty): a Bioseq of one local id has the id of `listed_subject_id` of its text and its
/// generated title (`bioseq_titles`), one of other ids its parsed subject (of its own ids: the
/// pairwise formats', and the tabular rows' where it has no local id).
pub(super) struct BioseqRecords {
    ids: Vec<SubjectId>,
    pub(super) lengths: Vec<usize>,
    pub(super) parsed: Vec<Option<Arc<ParsedSubject>>>,
    /// The definition lines that a Bioseq carries in its own `ASN1_BlastDefLine` user object
    /// (`request_deflines`) as a database sequence's record, by subject index; `None` for a
    /// Bioseq without them and for one whose report does not read them (the tabular rows read
    /// them where they print, the organism report always). The list ends at the last subject
    /// with them: empty where none has them.
    deflines: Vec<Option<Arc<ParsedSubject>>>,
    /// The tabular rows' forms of a Bioseq with a local id among several ids (`ReplacedLocals`).
    replaced: Vec<Option<ReplacedLocals>>,
    pub(super) records: Vec<FastaRecord>,
    /// The lengths as `TabularSubjects::Records` reads them (`lengths`, by subject index).
    length_of: Box<dyn Fn(usize) -> usize + Sync>,
    /// Whether each Bioseq is no nucleotide sequence (`bioseq_protein`), by subject index.
    pub(super) protein: Vec<bool>,
    /// The titles that NCBI's formatters generate of each Bioseq of one local id
    /// (`bioseq_titles`), by subject index: their one owner (a Bioseq of other ids has its titles
    /// in its parsed subject, `ParsedSubject::bioseq_titles`; `titles_of` gives either). `None`
    /// for a database subject, for a Bioseq whose titles LOSAT does not make (`title_refusals`)
    /// and for one whose titles the report does not read (`of`'s `read`).
    pub(super) titles: Vec<Option<BioseqTitles>>,
    /// The Bioseqs whose titles LOSAT does not make (`bioseq_titles`) among those whose titles the
    /// report reads, in subject order (none, and no allocation, where it makes every title): the
    /// report that uses a title refuses its Bioseq (the pairwise and structured formats for each
    /// subject they show, the organism report for a protein, the tabular rows for a subject whose
    /// id they print: `TitlesRead::SubjectIds`).
    pub(super) title_refusals: Vec<TitleRefusal>,
    /// The Bioseqs of whose own definition lines an outfmt 0 to 4 report writes, by subject index
    /// in order.
    pub(super) own_lines: Vec<OwnLines>,
}

/// LOSAT's reason where a part of an outfmt 0 to 4 report writes other bytes of the definition
/// lines that a subject Bioseq carries (an `ASN1_BlastDefLine` user object), which NCBI's
/// formatters write in place of the Bioseq's ids and titles, than of the Bioseq
/// (`OwnLines`, asked by `pairwise::plan_hit_lists`).
pub(super) const UNREAD_DEFLINES: &str = "a subject Bioseq with definition lines of its own (an \
     ASN1_BlastDefLine user object), whose description and heading this report does not write \
     as NCBI BLAST+ does";

/// The parts of an outfmt 0 to 4 report that read the definition lines of a subject that it shows
/// (`TitlesRead::Shown`; `pairwise::shown_lines`, of the model of the hits whose lines NCBI's
/// report extracts, `pairwise::HitReads`). None: no line of the subject is read, as where the
/// merged view of outfmt 1 to 4 loads it without `-html`.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub(super) struct LinesRead {
    /// Outfmt 0's alignment heading.
    pub(super) heading: bool,
    /// A description line.
    pub(super) described: bool,
    /// The merged view under `-html` for a hit whose row has a local id
    /// (`CAlignFormatUtil::GetTaxidForSeqid`): it writes nothing of the lines, as the row's link
    /// takes a flag that no BLAST program sets (`query_anchored::View`).
    pub(super) merged: bool,
}

impl LinesRead {
    /// Whether a part of the report writes bytes of the lines.
    fn written(self) -> bool {
        self.heading || self.described
    }
}

/// How an outfmt 0 to 4 report shows a subject's id: the links of `-html` (`links`: `None`
/// without it), and a GI before it with `-show_gis` (`show_gis`).
#[derive(Clone, Copy, Debug)]
pub(super) struct ShownIds<'a> {
    pub(super) links: Option<&'a Arc<crate::report::html_ids::HtmlLinks>>,
    pub(super) show_gis: bool,
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:2192-2221,2250-2273
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:2308-2361,2413-2463
/// Whether outfmt 0's heading writes of the definition line `line` alone the bytes that LOSAT
/// writes of the Bioseq `bioseq` (a line of its Seq-ids alone, titled `titles`), which it writes in
/// the lines' branch too (`ParsedSubject::set_binary_lines`): the id has the same bytes, and the
/// title is the Bioseq's own title descriptor where each of its lines has that title
/// (`own_title`), else its generated title (as an unset or empty one is).
fn heads_as_the_bioseq(
    line: &crate::seqid::BlastDefline,
    bioseq: &crate::seqid::BlastDefline,
    (titles, own_title): (&BioseqTitles, bool),
    shown: ShownIds<'_>,
) -> bool {
    let titled = match line.title.as_deref() {
        None | Some([]) => true,
        Some(title) => {
            own_title
                || titles
                    .title(false)
                    .is_ok_and(|generated| generated.text == title)
        }
    };
    if !titled {
        return false;
    }
    // Equal Seq-ids give the same id, GI and anchor, and a link that only the taxid can change.
    let same_taxid = || line.taxid.unwrap_or(0) == bioseq.taxid.unwrap_or(0);
    if line.ids == bioseq.ids && !line.ids.is_empty() && (shown.links.is_none() || same_taxid()) {
        return true;
    }
    writes_the_same_id(line, bioseq, shown)
}

/// Whether outfmt 0's heading writes the same bytes, up to the title, of the definition lines
/// `line` and `bioseq` (`heads_as_the_bioseq`): the ids written of both and compared.
fn writes_the_same_id(
    line: &crate::seqid::BlastDefline,
    bioseq: &crate::seqid::BlastDefline,
    ShownIds { links, show_gis }: ShownIds<'_>,
) -> bool {
    use crate::report::html_ids::{HtmlHeading, HtmlReport};
    use crate::seqid::defline_set::alignment_line_id;
    let (Some(line_id), Some(bioseq_id)) = (line.display_id(), bioseq.display_id()) else {
        return false;
    };
    let Some(links) = links else {
        let (mut of_line, mut of_bioseq) = (Vec::new(), Vec::new());
        alignment_line_id(line, show_gis, false, &mut of_line);
        alignment_line_id(bioseq, show_gis, false, &mut of_bioseq);
        return of_line == of_bioseq;
    };
    let report = HtmlReport::new(links, std::iter::empty());
    let posts = std::cell::RefCell::default();
    let heading = HtmlHeading {
        report: &report,
        s_idx: 0,
        rank: 1,
        posts: &posts,
    };
    // `None` where the registry throws: the heading is not written then.
    let written = |of: &crate::seqid::BlastDefline, display: &ParsedSeqId| {
        let mut out = Vec::new();
        let taxid = of.taxid.unwrap_or(0);
        let id = |out: &mut Vec<u8>| alignment_line_id(of, show_gis, false, out);
        heading
            .line_id(&of.ids, display, of.gi(), taxid, true, id, &mut out)
            .ok()
            .map(|_| out)
    };
    written(line, line_id) == written(bioseq, bioseq_id)
}

/// The own definition lines of a subject Bioseq of which an outfmt 0 to 4 report writes
/// (`BioseqRecords::own_lines`). LOSAT writes the report from the Bioseq, so each part of it that
/// writes of the lines is asked for its bytes (`heading`, `description`), by the "use this seqid"
/// list that it reads.
#[derive(Clone, Debug)]
pub(super) struct OwnLines {
    /// The Bioseq's subject index.
    pub(super) at: usize,
    set: crate::seqid::defline_set::DeflineSet,
    /// The Bioseq's Seq-ids, as a line of them alone.
    bioseq: crate::seqid::BlastDefline,
    /// Whether the title of every line is the Bioseq's own title descriptor, not empty: the
    /// heading writes it as it is, else the title that NCBI generates of the Bioseq
    /// (`ParsedSubject::set_binary_lines`).
    pub(super) own_title: bool,
    /// Whether each line alone gives the heading's bytes (`heads_as_the_bioseq`; none where no
    /// heading reads the lines).
    heads: Vec<bool>,
    /// Whether every line has a Seq-id and the description line's link is the one without a
    /// taxid.
    describes: bool,
    /// Whether the report's description lines show a GI (`-show_gis`, `-html`).
    shows_gi: bool,
    show_gis: bool,
}

/// Which bytes a part of the report, or each of several, writes of a Bioseq's own definition
/// lines (`OwnLines`): neither where LOSAT does not write them.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) struct LineBytes {
    /// Those of the Bioseq without a "use this seqid" list.
    pub(super) unlisted: bool,
    /// Those that the list makes of a line of the Bioseq's Seq-ids.
    pub(super) listed: bool,
}

impl LineBytes {
    /// Of no part.
    pub(super) const ANY: Self = Self {
        unlisted: true,
        listed: true,
    };
    const OTHERS: Self = Self {
        unlisted: false,
        listed: false,
    };

    /// These of the parts of both.
    pub(super) fn and(self, other: Self) -> Self {
        Self {
            unlisted: self.unlisted && other.unlisted,
            listed: self.listed && other.listed,
        }
    }
}

impl OwnLines {
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:484-494
    /// The lines `set` (at least one) of the Bioseq of subject index `at`, whose Seq-ids are
    /// those of `bioseq`, whose title descriptor is `title` (empty: none) and whose generated
    /// titles are `titles`; `heading`: whether a heading reads them.
    pub(super) fn new(
        at: usize,
        set: crate::seqid::defline_set::DeflineSet,
        bioseq: crate::seqid::BlastDefline,
        (title, titles): (&[u8], &BioseqTitles),
        heading: bool,
        shown: ShownIds<'_>,
    ) -> Self {
        // The first taxid of the lines enters the link of a local id, whichever line is shown.
        let taxid = set.deflines.iter().find_map(|line| line.taxid);
        let takes_taxid = shown.links.is_some_and(|links| {
            bioseq.display_id().is_some_and(|display| {
                links.description_link_takes_taxid(&bioseq.ids, display, taxid.unwrap_or(0))
            })
        });
        let own_title = !title.is_empty()
            && (set.deflines.iter()).all(|line| line.title.as_deref() == Some(title));
        let heads = |line| heads_as_the_bioseq(line, &bioseq, (titles, own_title), shown);
        Self {
            at,
            own_title,
            heads: if heading {
                set.deflines.iter().map(heads).collect()
            } else {
                Vec::new()
            },
            describes: !takes_taxid && set.deflines.iter().all(|line| !line.ids.is_empty()),
            shows_gi: shown.show_gis || shown.links.is_some(),
            show_gis: shown.show_gis,
            set,
            bioseq,
        }
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:2192-2206
    /// The bytes of a heading under the list `list` (empty: none), which writes every line that
    /// the list keeps; `None` where NCBI throws at a string of it. NCBI throws too at a line
    /// without a Seq-id, whether the list keeps it or not: other bytes.
    pub(super) fn heading<S: AsRef<[u8]>>(&self, list: &[S]) -> Option<LineBytes> {
        use crate::report::use_this_seq::shows;
        let mut kept = Vec::new();
        for (at, line) in self.set.deflines.iter().enumerate() {
            if line.ids.is_empty() {
                return Some(LineBytes::OTHERS);
            }
            if shows(list, line)? {
                kept.push(at);
            }
        }
        let bioseq_kept = shows(list, &self.bioseq) == Some(true);
        Some(match kept[..] {
            [] => LineBytes {
                unlisted: false,
                listed: !bioseq_kept,
            },
            [at] if self.heads.get(at) == Some(&true) => LineBytes {
                unlisted: true,
                listed: bioseq_kept,
            },
            _ => LineBytes::OTHERS,
        })
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:4735-4793
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:433,459-498
    /// The bytes of the description line of a hit under the list `list` (empty: none, by the
    /// Seq-align id `aln_id`): the display id of one line, its GI (0 where the list or the
    /// Seq-align id does not name it) and the title of the Bioseq that the id finds. No other
    /// member of a line is written. `None` where NCBI throws at a string of the list. LOSAT's line
    /// is that of the Bioseq's ids as one line, found by the Seq-align id `written_id`
    /// (`ParsedSubject::described_id`), so it has GI 0 too where that id is none of them.
    pub(super) fn description<S: AsRef<[u8]>>(
        &self,
        list: &[S],
        (aln_id, written_id): (&ParsedSeqId, &ParsedSeqId),
    ) -> Option<LineBytes> {
        use crate::report::use_this_seq::shows;
        use crate::seqid::defline_set::line_names;
        let shown = if list.is_empty() {
            self.set.display_defline(aln_id)
        } else {
            for line in &self.set.deflines {
                shows(list, line)?;
            }
            (self.set).display_defline_by(|line| shows(list, line) == Some(true))
        };
        let Some(shown) = shown.filter(|_| self.describes) else {
            return Some(LineBytes::OTHERS);
        };
        let line = &self.set.deflines[shown.index];
        if !line.display_id().is_some_and(|id| self.describes_id(id)) {
            return Some(LineBytes::OTHERS);
        }
        let gi = if shown.found { line.gi() } else { 0 };
        let gi_where = |named: bool| if named { self.bioseq.gi() } else { 0 };
        let unlisted = gi_where(line_names(&self.bioseq, written_id));
        let listed = if list.is_empty() {
            unlisted
        } else {
            gi_where(shows(list, &self.bioseq) == Some(true))
        };
        Some(LineBytes {
            unlisted: !self.shows_gi || gi == unlisted,
            listed: !self.shows_gi || gi == listed,
        })
    }

    /// Whether a description line writes the same of the display id `id` as of the Bioseq's (its
    /// text and its label, which the links take), and `id` finds the Bioseq, whose title it shows.
    fn describes_id(&self, id: &ParsedSeqId) -> bool {
        use crate::report::html_ids::description_accession;
        use crate::seqid::defline_set::description_id;
        let written = |id: &ParsedSeqId| {
            let (mut text, mut label) = (Vec::new(), Vec::new());
            description_id(id, 0, self.show_gis, &mut text);
            description_accession(id, &mut label);
            (text, label)
        };
        self.bioseq.display_id().is_some_and(|display| {
            display == id
                || (written(display) == written(id)
                    && self
                        .bioseq
                        .ids
                        .iter()
                        .any(|held| compare(held, id) == Sic::Yes))
        })
    }
}

/// A Bioseq whose titles LOSAT does not make (`BioseqRecords::title_refusals`).
#[derive(Clone, Copy, Debug)]
pub(super) struct TitleRefusal {
    /// The Bioseq's subject index.
    pub(super) at: usize,
    /// LOSAT's reason, after "a Bioseq" (`bioseq_titles`).
    pub(super) what: &'static str,
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:219-227,264,498
// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:828-840
/// The Bioseqs whose titles a report reads (`BioseqRecords::of`), as NCBI makes a title only
/// where its report reads it.
#[derive(Clone, Copy)]
pub(super) enum TitlesRead<'a> {
    /// Every Bioseq's (the organism report's).
    Every,
    /// Those of the subjects that the report shows, by subject index (`shown`: the pairwise
    /// formats', `pairwise::shown_subjects`), whether any part of the report reads definition
    /// lines (`reads_lines`: `pairwise::reads_lines`; where none does, no Bioseq is looked at for
    /// lines), what the report reads of each one's (`lines`, by subject index:
    /// `pairwise::shown_lines`, asked only of a Bioseq with lines of its own) and how it shows an
    /// id (`ids`).
    Shown {
        shown: &'a [bool],
        reads_lines: bool,
        lines: &'a dyn Fn(usize) -> LinesRead,
        ids: ShownIds<'a>,
    },
    /// The tabular rows': those of the subjects that the rows print (`printed`, by subject index)
    /// where the subject id reads the title (`GetSeqIdList` makes it for a `lcl|Subject_` or
    /// `gnl|BL_ORD_ID` id). Of a Bioseq of one local id (`listed_subject_id`), only where the
    /// rows print a field of `SetSubjectId` (`subject_ids`: `sseqid`, `sgi`, `sacc`, `saccver`),
    /// the fields that print its id (`BioseqRecords::ids`); of other ids
    /// (`subject_id_reads_title`), for every row, as their parsed subject reads it
    /// (`ParsedSubject::tabular_ids`), and refused only where the rows print such a field.
    SubjectIds {
        printed: &'a [bool],
        subject_ids: bool,
        /// Whether the rows print a field that reads a subject's definition lines
        /// (`CSeqDB::ExtractBlastDefline`): the `sall` ids, the taxonomy fields or the titles.
        deflines: bool,
    },
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:522-565
/// The subjects that the tabular rows show of a Bioseq with a local id among several ids, each
/// local id replaced by `s_ReplaceLocalId` (`replace_local_ids`): the subject id's form
/// (`SetSubjectId`, whose flag is set where `m_ParseSubjectDefline` is not) and, where its flag
/// `m_ParseLocalIds` makes other ids, the `sall` ids' (`x_SetSubjectIds` of a Bioseq without a
/// Blast-def-line set). The subject id's form has the Bioseq's generated titles where the report
/// made them (a copy of those of its parsed subject, `BioseqRecords::titles_of`), whose first word
/// `GetSeqIdList` puts in the place of a `lcl|Subject_` or `gnl|BL_ORD_ID` id.
struct ReplacedLocals {
    subject: Arc<ParsedSubject>,
    all: Option<Arc<ParsedSubject>>,
}

/// The ids `ids` of a Bioseq titled `title` after `s_ReplaceLocalId` with the flag `keep`: each
/// local id a local `Str` id of `report::defline::replaced_local_text` of its text.
fn replace_local_ids(ids: &[ParsedSeqId], title: &[u8], keep: bool) -> Vec<ParsedSeqId> {
    ids.iter()
        .map(|id| match id {
            ParsedSeqId::Local(local) => {
                let text = match local {
                    ObjectId::Str(text) => std::borrow::Cow::Borrowed(text.as_slice()),
                    ObjectId::Id(n) => std::borrow::Cow::Owned(n.to_string().into_bytes()),
                };
                let replaced = crate::report::defline::replaced_local_text(&text, title, keep);
                ParsedSeqId::Local(ObjectId::Str(replaced.to_vec()))
            }
            other => other.clone(),
        })
        .collect()
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:522-532
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:219-227
/// Whether `SetSubjectId` makes the title of a Bioseq of the ids `ids` titled `title`: of its ids,
/// each local id replaced by `s_ReplaceLocalId` with the flag `parse_local` (`replace_local_ids`),
/// `GetSeqIdList` replaces a `gnl|BL_ORD_ID` or `lcl|Subject_` id by the title's first word
/// (`seqid::defline_set::replaces_an_id`).
fn subject_id_reads_title(ids: &[ParsedSeqId], title: &[u8], parse_local: bool) -> bool {
    crate::seqid::defline_set::replaces_an_id(&replace_local_ids(ids, title, parse_local))
}

/// Whether `bioseq` is no nucleotide sequence (`CSeq_inst::IsNa` of its `inst.mol` false): NCBI's
/// formatter takes the residue type of each subject from its scope (`GetSequenceType`), not of
/// the search's program, which is the first object's in an archive of several programs.
pub(super) fn bioseq_protein(bioseq: Bioseq<'_>) -> bool {
    molecule_protein(bioseq.molecule())
}

/// Whether a `Seq-inst.mol` value is no nucleotide molecule's (`bioseq_protein`).
fn molecule_protein(molecule: i64) -> bool {
    // `Seq-inst.mol`: 1 dna, 2 rna, 4 na.
    !matches!(molecule, 1 | 2 | 4)
}

// NCBI reference (598d8ae6): c++/include/objects/seq/Seq_inst.hpp:97-100
/// Whether `bioseq` is a protein (`CSeq_inst::IsAa`: its `inst.mol` is `aa`). A Bioseq of the
/// molecule `other` or none is neither this nor a nucleotide sequence (`bioseq_protein`).
pub(super) fn bioseq_aa(bioseq: Bioseq<'_>) -> bool {
    molecule_aa(bioseq.molecule())
}

/// Whether a `Seq-inst.mol` value is a protein's (`bioseq_aa`, `QueryEntry::found_protein`).
fn molecule_aa(molecule: i64) -> bool {
    molecule == crate::report::archive::read::queries::MOL_AA
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:264,498
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:2254,2273
// NCBI reference (598d8ae6): c++/src/objtools/align_format/taxFormat.cpp:925-926
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml_format.cpp:559,705
/// The titles that NCBI's formatters make of the Bioseq `bioseq` of the request (a `-subject` or
/// query Bioseq, which the scope holds as an entry of its own): `GenerateDefline` of the whole
/// Bioseq, its Seq-ids (`ids`, as the Bioseq lists them), its own descriptors (a BioSource's
/// names among them), its `inst` and its features, as makeblastdb makes the title of that Bioseq
/// (`writedb::asn_source::lone_bioseq_titles`). `Err` with LOSAT's reason where LOSAT does not
/// make them, after "a Bioseq"; the caller raises it only where the report uses the title.
pub(crate) fn bioseq_titles(
    bioseq: Bioseq<'_>,
    ids: &[ParsedSeqId],
) -> std::result::Result<BioseqTitles, &'static str> {
    crate::writedb::asn_source::lone_bioseq_titles(bioseq.value().value, ids)
        .map_err(crate::writedb::asn_source::LoneTitleEnd::reason)
}

/// Whether the descriptors `descr` of a Bioseq (`None` for none) hold a BioSource or an Org-ref,
/// whose taxid `sequence::GetTaxId` reads: each descriptor told by its variant's index
/// (`V::variant`), not its name.
fn taxon_descriptor(descr: Option<V<'_>>) -> bool {
    descr.is_some_and(|descr| {
        descr.items().any(|desc| {
            desc.variant(member::seqdesc::SOURCE).is_some()
                || desc.variant(member::seqdesc::ORG).is_some()
        })
    })
}

impl BioseqRecords {
    /// LOSAT's reason where it does not make the titles of the Bioseq of subject index `at`
    /// (`title_refusals`).
    pub(super) fn title_refusal(&self, at: usize) -> Option<&'static str> {
        self.title_refusals
            .iter()
            .find(|refusal| refusal.at == at)
            .map(|refusal| refusal.what)
    }

    /// The definition lines that the Bioseq of subject index `at` carries as a database
    /// sequence's record, where the report reads them (`deflines`).
    pub(super) fn request_deflines(&self, at: usize) -> Option<&Arc<ParsedSubject>> {
        self.deflines.get(at).and_then(Option::as_ref)
    }

    /// Whether a Bioseq carries definition lines that the report reads (`request_deflines`).
    pub(super) fn has_request_deflines(&self) -> bool {
        !self.deflines.is_empty()
    }

    /// The titles that LOSAT made of the Bioseq of subject index `at`: its own (`titles`) or its
    /// parsed subject's (`ParsedSubject::bioseq_titles`).
    pub(super) fn titles_of(&self, at: usize) -> Option<&BioseqTitles> {
        self.titles[at]
            .as_ref()
            .or_else(|| self.parsed[at].as_deref()?.bioseq_titles())
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:787-790
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:582-603
    /// The records of the Bioseqs that `sources` name, by subject index, of an object whose
    /// formatter's `-parse_deflines` is `believe` and that searched a database (`database`) or
    /// `-subject` sequences. The local id of a subject id is kept where `s_ReplaceLocalId`'s flag
    /// (`m_ParseSubjectDefline` unset) is set: always for a database object, with `-parse_deflines`
    /// for a `-subject` object (bl2seq's). Where the rows read the subject Bioseq's taxid
    /// (`reads_taxid`: the tabular rows' taxonomy columns, `x_SetTaxInfo`'s `GetTaxId`), a
    /// Bioseq with a BioSource or an Org-ref of its own is refused: NCBI shows that taxid, which
    /// LOSAT does not read (the organism report reads a taxid only from a Blast-def-line,
    /// taxFormat.cpp:959-964). Those of the sets around a query Bioseq are not read: NCBI's scope
    /// holds each query Bioseq alone (`Queries::bioseqs`). The titles (`bioseq_titles`) are made
    /// of the Bioseqs whose titles the report reads (`read`), as NCBI makes a title only where its
    /// report reads it: the others have none (`titles`), no refusal (`title_refusals`) and, for
    /// one local id, its replaced text as its id, which the rows print in no field that reads it
    /// (`TitlesRead::SubjectIds`).
    pub(super) fn of(
        sources: &[SubjectSource],
        scope: &ScopeBioseqs<'_, '_>,
        believe: bool,
        database: bool,
        reads_taxid: bool,
        formats: FormatsName,
        read: TitlesRead<'_>,
    ) -> Result<Self> {
        let refused = |what: &str| refused_in(formats, what);
        // One entry of each list per source.
        let count = sources.len();
        let mut records = BioseqRecords {
            ids: Vec::with_capacity(count),
            lengths: Vec::with_capacity(count),
            parsed: Vec::with_capacity(count),
            deflines: Vec::new(),
            replaced: Vec::with_capacity(count),
            records: Vec::with_capacity(count),
            length_of: Box::new(|_| 0),
            protein: Vec::with_capacity(count),
            titles: Vec::with_capacity(count),
            title_refusals: Vec::new(),
            own_lines: Vec::new(),
        };
        for source in sources {
            let (bioseq, parse_local) = match *source {
                SubjectSource::Database { .. } | SubjectSource::NoBioseq(_) => {
                    records.ids.push(None);
                    records.parsed.push(None);
                    records.replaced.push(None);
                    records
                        .records
                        .push(FastaRecord::new(String::new(), b"", b""));
                    records.lengths.push(0);
                    records.protein.push(false);
                    records.titles.push(None);
                    continue;
                }
                SubjectSource::Bioseq(at) => (scope.subjects[at], believe),
                SubjectSource::Query(at) => (
                    scope.queries[at].bioseq().expect("a query Bioseq"),
                    database || believe,
                ),
            };
            if reads_taxid && taxon_descriptor(bioseq.value().get(member::bioseq::DESCR)) {
                return Err(refused(
                    "a subject Bioseq with a BioSource or an Org-ref, \
                     whose taxid NCBI BLAST+ shows",
                ));
            }
            let protein = bioseq_protein(bioseq);
            records.protein.push(protein);
            // A title that LOSAT does not make is refused where the report uses it
            // (`title_refusals`). The titles are made here where the report reads them whatever
            // the ids (`made`), else where the subject id of a row that the report prints (`row`)
            // reads them (below; `TitlesRead::SubjectIds`).
            let index = records.titles.len();
            let (made, row, subject_ids, reads_deflines) = match read {
                TitlesRead::Every => (true, false, false, true),
                TitlesRead::Shown {
                    shown, reads_lines, ..
                } => (shown[index], false, false, reads_lines),
                TitlesRead::SubjectIds {
                    printed,
                    subject_ids,
                    deflines,
                    ..
                } => (false, printed[index], subject_ids, deflines),
            };
            let title = bioseq.title().unwrap_or_default();
            let ids: Vec<ParsedSeqId> = bioseq.ids().cloned().collect();
            let mut titles = made.then(|| bioseq_titles(bioseq, &ids));
            // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:534-596,808-861
            // The definition lines of the Bioseq's own `ASN1_BlastDefLine` user object, which the
            // formatters read (`CSeqDB::ExtractBlastDefline`) where they show the subject: the
            // tabular rows and outfmt 0 to 4 only where a field or a part that they print reads
            // them (`reads_deflines`). The rows take them (`sall` ids, titles, taxid), as the XML
            // and JSON do (`structured::bioseq_subject_names`), and the organism report lists them
            // (below, `TitlesRead::Every`). Here lines that NCBI's reader cannot read are refused where a
            // report reads them (no report made here but the merged view of outfmt 1 to 4 under
            // `-html` writes NCBI's `catch` of them: `RequestDeflinesError::refusal`; outfmt 0
            // to 4 below), and readable lines in outfmt 0 to 4 where a part of the report writes
            // other bytes of them than the Bioseq's (`own_lines`, `UNREAD_DEFLINES`).
            let field = if (made || row) && reads_deflines {
                scope.deflines_field(source)
            } else {
                None
            };
            // NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:4495-4545
            // NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:1210-1231
            // What outfmt 0 to 4 read of a shown subject's lines, asked only of a Bioseq that has
            // them: where no part reads them, NCBI never extracts them and they are not decoded,
            // whatever their octets; where only the merged view reads them (`LinesRead::merged`),
            // `GetTaxidForSeqid` catches its reader's throw.
            let shown_read = match (read, &field) {
                (TitlesRead::Shown { lines, .. }, Some(_)) => Some(lines(index)),
                _ => None,
            };
            let request = match field {
                _ if shown_read.is_some_and(|read| !read.written() && !read.merged) => None,
                None => None,
                Some(field) => {
                    Some(field.and_then(crate::writedb::deflines::decode_request_deflines))
                }
            };
            let request = match (request, read) {
                (None, _) => None,
                (Some(Err(crate::writedb::deflines::RequestDeflinesError::Throws)), _)
                    if shown_read.is_some_and(|read| !read.written()) =>
                {
                    None
                }
                (Some(Err(why)), _) => {
                    return Err(refused(&format!("a subject Bioseq {}", why.refusal())));
                }
                // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:534-548
                // NCBI reference (598d8ae6): c++/src/objtools/align_format/taxFormat.cpp:999-1029
                // A set without a line takes the writers' branch of a Bioseq without definition
                // lines: its own ids and title (the organism report's lookup of taxid 0 throws
                // there, `catch`: nothing is listed of it).
                (Some(Ok(set)), _) if set.deflines.is_empty() => None,
                (Some(Ok(set)), TitlesRead::SubjectIds { .. }) => Some(set),
                // The report lists each line that the Seq-align's "use this seqid" list keeps
                // by its taxid's names as a database sequence's lines
                // (`ParsedSubject::tax_deflines`, `organism::listed_subject`). A lookup that
                // throws (no taxonomy database) lists none, after its line widened the columns.
                (Some(Ok(set)), TitlesRead::Every) => Some(set),
                // Outfmt 0 to 4 write the report from the Bioseq where the set gives its bytes in
                // each part that writes of the lines, and refuse every other set: asked by hit,
                // with the "use this seqid" lists (`pairwise::plan_hit_lists`). The title of a
                // Bioseq that a part shows is made (`made`).
                (
                    Some(Ok(set)),
                    TitlesRead::Shown {
                        lines,
                        ids: as_shown,
                        ..
                    },
                ) => {
                    let read = lines(index);
                    if read.written() {
                        let titles = match titles.as_ref().expect("a shown subject's titles") {
                            Ok(titles) => titles,
                            Err(what) => return Err(refused(&format!("a subject Bioseq {what}"))),
                        };
                        let own = crate::seqid::BlastDefline {
                            ids: ids.clone(),
                            ..Default::default()
                        };
                        let heading = read.heading;
                        let own =
                            OwnLines::new(index, set, own, (title, titles), heading, as_shown);
                        records.own_lines.push(own);
                    }
                    None
                }
            };
            let request = match request {
                None => None,
                Some(set) => {
                    // NCBI reference (598d8ae6): c++/src/objtools/align_format/taxFormat.cpp:967-971
                    // The organism report reads the Bioseq's title (`GenerateDefline`) only for a
                    // line whose title is unset or empty (`ParsedSubject::tax_deflines`), the
                    // tabular subject id only for an id that its first word replaces.
                    let bioseq_titled = set.deflines.iter().any(|defline| match read {
                        TitlesRead::Every => defline.title.as_deref().is_none_or(<[u8]>::is_empty),
                        _ => crate::seqid::defline_set::replaces_an_id(&defline.ids),
                    });
                    if bioseq_titled && titles.is_none() {
                        titles = Some(bioseq_titles(bioseq, &ids));
                    }
                    if let (true, Some(&Err(what))) = (bioseq_titled, titles.as_ref()) {
                        return Err(refused(&format!("a subject Bioseq {what}")));
                    }
                    let subject = ParsedSubject::of_request(set).map_err(|problem| {
                        refused(&format!(
                            "a subject Bioseq whose definition lines {problem}"
                        ))
                    })?;
                    Some(Arc::new(match titles.as_ref() {
                        Some(Ok(titles)) if bioseq_titled => {
                            subject.with_bioseq_titles(titles.clone())
                        }
                        _ => subject,
                    }))
                }
            };
            if let Some(request) = request {
                records.deflines.resize(index, None);
                records.deflines.push(Some(request));
            }
            let locals = ids
                .iter()
                .filter(|id| matches!(id, ParsedSeqId::Local(_)))
                .count();
            let length = usize::try_from(bioseq.length().unwrap_or(0)).unwrap_or(0);
            match (locals, ids.as_slice()) {
                (1, [ParsedSeqId::Local(local)]) => {
                    let text = match local {
                        ObjectId::Str(text) => String::from_utf8(text.clone())
                            .map_err(|_| refused("a subject Bioseq whose local id is not UTF-8"))?,
                        ObjectId::Id(n) => n.to_string(),
                    };
                    // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:522-532
                    // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:558-565
                    // `s_ReplaceLocalId` keeps the local id's text where its flag is set: for the
                    // subject id unless `m_ParseSubjectDefline` (`parse_local`: always in a
                    // database object; a -subject object is bl2seq's, whose subject deflines are
                    // parsed unless `-parse_deflines`), for the `sall` ids where
                    // `m_ParseLocalIds` (`-parse_deflines`): with the option the record shows its
                    // local id as a record of `-parse_deflines` does (`believing`).
                    // The token of a local id is the first word of the title descriptor
                    // (tabular.cpp:486); a `Subject_` id's is the generated title's
                    // (`listed_subject_id`).
                    let replaced = crate::report::defline::replaced_local_text(
                        text.as_bytes(),
                        title,
                        parse_local,
                    );
                    let id = crate::report::defline::listed_subject_id(replaced, || {
                        if row && subject_ids {
                            titles = Some(bioseq_titles(bioseq, &ids));
                        }
                        match &titles {
                            Some(Ok(titles)) => titles.title(false).map(|title| {
                                crate::report::defline::first_word(title.text).to_vec()
                            }),
                            Some(Err(_)) | None => Ok(Vec::new()),
                        }
                    })
                    .ok()
                    .map(Arc::from);
                    if let Some(&Err(what)) = titles.as_ref() {
                        records
                            .title_refusals
                            .push(TitleRefusal { at: index, what });
                    }
                    records.parsed.push(None);
                    records.ids.push(id);
                    let record = FastaRecord::new(text, title, b"");
                    records.records.push(if believe {
                        record.believing(vec![ParsedSeqId::Local(local.clone())])
                    } else {
                        record
                    });
                    records.replaced.push(None);
                }
                _ => {
                    if row && subject_id_reads_title(&ids, title, parse_local) {
                        titles = Some(bioseq_titles(bioseq, &ids));
                    }
                    if let Some(&Err(what)) = titles.as_ref().filter(|_| made || subject_ids) {
                        records
                            .title_refusals
                            .push(TitleRefusal { at: index, what });
                    }
                    // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:474-505
                    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:219-227
                    // A local id among other ids (or several local ids): each replaced, the
                    // subject id's as the one local id's above, the `sall` ids' where
                    // `m_ParseLocalIds`. `GetSeqIdList` then replaces a `lcl|Subject_` or
                    // `gnl|BL_ORD_ID` id of the subject id with the first word of the Bioseq's
                    // generated title (its BioSource's name where it has no title), so the
                    // subject id's form has the Bioseq's titles; the `sall` ids' form needs none
                    // (`x_SetSubjectIds` of a Bioseq without a Blast-def-line set makes no title).
                    let form = |keep, titles: Option<&BioseqTitles>| {
                        let ids = replace_local_ids(&ids, title, keep);
                        let subject = ParsedSubject::of_record(
                            &BelievedIds::new(ids, SeqLocStrand::Unknown),
                            title,
                        );
                        Arc::new(match titles {
                            Some(titles) => subject.with_bioseq_titles(titles.clone()),
                            None => subject,
                        })
                    };
                    let made_titles = titles.as_ref().and_then(|titles| titles.as_ref().ok());
                    records.replaced.push((locals > 0).then(|| ReplacedLocals {
                        subject: form(parse_local, made_titles),
                        all: (believe != parse_local).then(|| form(believe, None)),
                    }));
                    let believed = BelievedIds::new(ids, SeqLocStrand::Unknown);
                    let subject = ParsedSubject::of_record(&believed, title);
                    // The parsed subject owns the titles (`titles_of`).
                    records.parsed.push(Some(Arc::new(match titles.take() {
                        Some(Ok(titles)) => subject.with_bioseq_titles(titles),
                        Some(Err(_)) | None => subject,
                    })));
                    records.ids.push(None);
                    records
                        .records
                        .push(FastaRecord::new(String::new(), title, b""));
                }
            }
            records.titles.push(titles.and_then(Result::ok));
            records.lengths.push(length);
        }
        let lengths = records.lengths.clone();
        records.length_of = Box::new(move |s_idx| lengths.get(s_idx).copied().unwrap_or(0));
        Ok(records)
    }
}

/// The values that the fields of `spec` show of each subject (`sources`, by subject index) that
/// a row prints (`printed`), `None` for the others, with the ids that `sseqid` prints from their
/// handles, and the `sall` ids of a subject without definition lines, under the alternatives of
/// `alternatives` (a database sequence's `sall` ids keep their definition lines' own).
fn subject_entries<'d>(
    db: Option<&SeqDb>,
    spec: &TabularSpec,
    sources: &'d [SubjectSource],
    records: &'d BioseqRecords,
    printed: &[bool],
    alternatives: &PrintedAlternatives,
) -> Result<Vec<Option<SubjectEntry<'d>>>> {
    let needs = spec.needs();
    let mut entries = Vec::with_capacity(sources.len());
    for (index, source) in sources.iter().enumerate() {
        if !printed[index] {
            entries.push(None);
            continue;
        }
        // A title that the rows read and LOSAT does not make (`TitlesRead::SubjectIds`).
        if let Some(refusal) = records
            .title_refusals
            .iter()
            .find(|refusal| refusal.at == index)
        {
            return Err(refused(&format!("a subject Bioseq {}", refusal.what)));
        }
        // The subject's residue type (`bioseq_protein`): the database's, or the Bioseq's.
        let protein = match (source, db) {
            (SubjectSource::Database { .. }, Some(db)) => db.seqtype() == SeqType::Protein,
            _ => records.protein[index],
        };
        let mut values = match (source, db) {
            (
                SubjectSource::Database {
                    ordinal, header, ..
                },
                Some(db),
            ) => {
                let length = if protein {
                    db.protein_length(*ordinal).map(|length| length as usize)
                } else {
                    db.nucleotide_length(*ordinal)
                }
                .map_err(|error| database_error(error, PROGRAM))?;
                let oid = db.oid(*ordinal);
                match header {
                    ReportedHeader::Parsed(subject) => {
                        let taxonomy = if needs.taxonomy {
                            TabularTaxonomy::of_deflines(subject.deflines())
                        } else {
                            TabularTaxonomy::default()
                        };
                        SubjectValues::of_parsed_printed(
                            subject,
                            spec,
                            length,
                            std::borrow::Cow::Owned(taxonomy),
                            protein,
                            true,
                            index,
                            (alternatives, AsRead),
                            |problem| parsed_refusal(oid, &format!("has {problem}"), PROGRAM),
                        )?
                    }
                    ReportedHeader::Stored(StoredTitle { title, source, .. }) => {
                        let taxonomy = if needs.taxonomy {
                            let set = db
                                .defline_set(*ordinal)
                                .map_err(|error| database_error(error, PROGRAM))?;
                            TabularTaxonomy::of_deflines(&set.deflines)
                        } else {
                            TabularTaxonomy::default()
                        };
                        SubjectValues::of_stored(
                            title, source, oid, spec, length, taxonomy, protein, index, PROGRAM,
                        )?
                    }
                }
            }
            // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:808-882
            // NCBI reference (598d8ae6): c++/src/objmgr/util/seq_loc_util.cpp:71-85
            // An empty Bioseq handle (`ParsedSubject::scope_finds_none`): the rows of the search
            // programs' empty handle (`FailedLookup::empty_handle`), with the length
            // `kInvalidSeqPos` that `GetSequenceLength` gives where no Bioseq holds the id (`slen`
            // of a row that leaves the subject block out; a row that reads the handle prints 0).
            // A subject whose lookup in the database throws on the id (`SubjectSource::thrown`):
            // its load throws in the subject block, whose `catch` leaves the members as the rows
            // before set them, as for the search programs' subject whose load throws
            // (`SubjectValues::thrown`, `SubjectLookup::Throws`: after a row that found its
            // subject, that subject's ids and the counts of `x_ResetFields`; in a first row, the
            // null pointer of `saccver`). A row that reads it after that block ends the run there
            // (`PrePass::row`).
            (SubjectSource::NoBioseq(subject), _) => match source.load_throws() {
                Some(exception) => {
                    SubjectValues::thrown(subject, exception, u32::MAX as usize, index)
                }
                None => SubjectValues::of_parsed(
                    subject,
                    spec,
                    u32::MAX as usize,
                    std::borrow::Cow::Owned(TabularTaxonomy::default()),
                    protein,
                    false,
                    index,
                    |problem| {
                        refused(&format!(
                            "a subject Seq-id {} that has {problem}",
                            String::from_utf8_lossy(&subject.alignment_fasta())
                        ))
                    },
                )?,
            },
            (SubjectSource::Bioseq(_) | SubjectSource::Query(_), _) => {
                let replaced = records.replaced[index].as_ref();
                let shown = replaced
                    .map(|forms| &forms.subject)
                    .or(records.parsed[index].as_ref());
                match shown.map(|subject| &**subject) {
                    Some(subject) => {
                        let values = |subject: &'d ParsedSubject| {
                            SubjectValues::of_parsed_printed(
                                subject,
                                spec,
                                records.lengths[index],
                                std::borrow::Cow::Owned(TabularTaxonomy::default()),
                                protein,
                                false,
                                index,
                                (alternatives, alternatives),
                                |problem| {
                                    refused(&format!(
                                        "a subject Bioseq {} that has {problem}",
                                        String::from_utf8_lossy(&subject.alignment_fasta())
                                    ))
                                },
                            )
                        };
                        let shown = values(subject)?;
                        match replaced.and_then(|forms| forms.all.as_deref()) {
                            Some(all) => shown.with_all_ids_of(values(all)?),
                            None => shown,
                        }
                    }
                    None => TabularSubjects::Records {
                        ids: &records.ids,
                        length: &*records.length_of,
                        parsed: &[],
                        records: &records.records,
                        seen: Default::default(),
                    }
                    .values(index, spec, PROGRAM)?,
                }
            }
            (SubjectSource::Database { .. }, None) => {
                unreachable!("a database subject of a database object")
            }
        };
        // The `sall` ids, titles and taxonomy of a Bioseq with definition lines of its own
        // (`BioseqRecords::deflines`) are theirs, whatever form its own ids take.
        if let Some(own) = records.request_deflines(index) {
            let taxonomy = if needs.taxonomy {
                TabularTaxonomy::of_deflines(own.deflines())
            } else {
                TabularTaxonomy::default()
            };
            values.take_deflines_of(SubjectValues::of_parsed(
                own,
                spec,
                records.lengths[index],
                std::borrow::Cow::Owned(taxonomy),
                protein,
                true,
                index,
                |problem| {
                    refused(&format!(
                        "a subject Bioseq whose definition lines have {problem}"
                    ))
                },
            )?);
        }
        entries.push(Some(SubjectEntry {
            values,
            nucleotide: !protein,
        }));
    }
    Ok(entries)
}

/// The object's report (`PrintFormattedOutput` of a tabular format after the results are
/// read): the prolog, the prefetch, each query's report, the epilog. Every refusal of the
/// archive by LOSAT comes before the object's first byte but that of a row where NCBI has no
/// result (`TabularWriter::row`'s stop), which follows NCBI's bytes before the stop as in the
/// search programs; NCBI's exceptions come where NCBI meets them, after the bytes before (the
/// pre-pass finds them first). An error of a read of the database (NCBI reads it at the row
/// too) or of a write of the output ends the run where it happens, after the queries written
/// before.
pub(super) fn print_object(
    inputs: &ObjectInputs<'_>,
    request: &Request,
    sets: &[std::ops::Range<usize>],
    alignments: &[V<'_>],
    sink: &mut dyn ReportSink,
) -> Result<()> {
    let options = inputs.options;
    if !covered(options.program) {
        return Err(refused(
            "a program other than blastn, blastp, blastx, tblastn, tblastx, psiblast, \
             deltablast, PHI-BLAST of a protein query, rpsblast and rpstblastn",
        ));
    }
    let spec = TabularSpec::of_formatter(inputs.choice).expect("a tabular format");
    let commented = spec.kind == TabularKind::Commented;
    let program = super::search_program::program_type(options.program);
    let blastn = program.blastn;
    // `m_IsUngappedSearch`: the last `GappedMode` call of the options (ungapped for TBLASTX by
    // default, gapped otherwise).
    let ungapped = !inputs.formatter.gapped;
    let codes = genetic_codes(options);
    let matrix = formatter_matrix(inputs.matrix_name);
    let version = format!(
        "{} {}",
        super::search_program::formatter_program(options.program).to_ascii_uppercase(),
        crate::wording::report_version!()
    );
    // The program whose rules decide where a row with an empty Bioseq handle stops
    // (`TabularWriter::row`): the formatter reads a nucleotide or a protein search's rows.
    let row_program = if blastn {
        crate::blastinput::app::Program::Blastn
    } else {
        crate::blastinput::app::Program::Blastp
    };
    let writer = TabularWriter::new(&spec, row_program, &version, matrix);
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:757,915,978-980,1071-1085
    // A Std-seg row's (`kTranslated`): the report's program decides its letters (`GetNoFetch`,
    // BLASTN's fetches none for the identities), the row's form its minus-strand subject frame,
    // which reads the subject's Bioseq handle (`GetFrame`), as for its look-ups (`lookups`).
    let std_writer = TabularWriter::new(&spec, row_program, &version, matrix).translated_rows();
    let database_text: &[u8] = match inputs.database {
        Some((name, _)) => name,
        None => b"User specified sequence set (Input: )",
    };
    let taxdb_found = match inputs.database {
        Some((_, db)) => inputs.taxdb.found(db),
        None => subject_taxonomy(Some(&TaxdbSetting::of(inputs.settings)), [&spec])
            .found
            .unwrap_or(false),
    };
    let warning = (spec.checks_taxdb() && !taxdb_found).then(|| taxdb_warning_line_of(None));
    let post_warning = |sink: &mut dyn ReportSink| {
        if let Some(line) = &warning {
            sink.post(line.as_bytes());
        }
    };
    // `PrintProlog`: outfmt 20's line of the field names, after its formatter's warning.
    let print_prolog = |sink: &mut dyn ReportSink| -> Result<()> {
        if spec.kind == TabularKind::CsvWithHeader {
            post_warning(sink);
            let mut line = Vec::new();
            writer.prolog(&mut line)?;
            sink.write(&line)?;
            sink.flush()?;
        }
        Ok(())
    };
    // NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:430, 455
    // NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:728-734
    // The prefetch, after `PrintProlog` and before any Seq-align is read, converts
    // `PRE_FETCH_SEQS_LIMIT` first: a value that is no integer ends the run after the prolog.
    let prefetch_limit = match crate::blastinput::app::prefetch_seqs_limit() {
        Ok(limit) => limit,
        Err(error) => {
            print_prolog(sink)?;
            return Err(error);
        }
    };

    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:766-768
    // A location that no place holds: NCBI's load asks its servers (refused). For an id of
    // `asks_no_server` it gives nothing: outfmt 7's header follows the null Bioseq handle (refused), the other formats
    // write the query's rows without its sequence (the rows of tests/blast_formatter from
    // of10_loc_lcl_c on, and of6_loc_lcl_c).
    let subject_bioseqs = request.subject.bioseqs();
    let subject_ids = scope_index(&subject_bioseqs, |_, _, _| {});
    let queries = object_queries(
        inputs,
        &request.queries,
        &subject_bioseqs,
        &subject_ids,
        inputs.formats(),
    )?;
    if commented && !queries.iter().all(QueryEntry::found) {
        return Err(Refusal::Undecided(LOCAL_ELSEWHERE).into());
    }
    if sets.len() > queries.len() {
        return Err(refused("a result set without its query Bioseq"));
    }
    let mut scope = ScopeBioseqs::of_object(
        inputs,
        &queries,
        &subject_bioseqs,
        subject_ids,
        sets,
        alignments,
    );
    let mut subjects = Subjects::default();

    // NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:658-690, 725-786
    // `BlastFormatter_PreFetchSequenceData`: unless `PRE_FETCH_SEQS_LIMIT` is 0 or below the
    // count of the object's Seq-aligns (`INT_MAX` always loads), the ids and ranges of every
    // Seq-align as the archive holds it (`prefetch_reads`), then the loads of their subjects.
    // One of NCBI's exceptions there ends the prefetch, and NCBI posts its warning: without a
    // database before any load (the rows load their subjects), with one after its loads
    // (`PrefetchRun`).
    // The sequence maps that the prefetch makes, and the subjects whose length then throws in
    // the rows' subject block (`MadeMaps::length_throws`).
    let mut made = MadeMaps::new(queries.len(), subject_bioseqs.len());
    let prefetches = prefetches(&mut scope, prefetch_limit, sets);
    // Of a table that shows nothing of the subjects even where a Std-seg is read.
    let shown = if spec.shows_no_subject(blastn, true) {
        Shown::Nothing
    } else {
        Shown::Subject
    };
    let prefetch = prefetches
        .then(|| {
            prefetch_object(
                sets,
                alignments,
                &mut subjects,
                inputs,
                &scope,
                Some(&mut made),
                shown,
            )
        })
        .transpose()?
        .unwrap_or_default();
    let prefetched = prefetch.loaded;
    let prefetched_subjects = subjects.sources.len();
    let length_throws = made.length_throws(&subjects.sources, &scope);

    // The queries' reports as NCBI makes them, read before any byte (every refusal comes
    // first): each query's Seq-aligns (the ungapped split where the result set has
    // alignments), `PruneSeqalign`, `InsertSubjectScores` and each row's reads, up to the first
    // of NCBI's exceptions, which ends the object after the rows before it. The round that
    // `PrintOneResultSet` takes is read for the first query (`archive::psi_round`): a
    // `Web_StepNumber` that is no integer throws there (`GetInteger`, a serial exception of the
    // loop; probe E1 probe1 O8).
    let mut checks = PrePass {
        inputs,
        scope: &scope,
        spec: &spec,
        blastn,
        codes: &codes,
        maps: BioseqMaps::default(),
        buffers: RowBuffers::default(),
        made,
        length_throws: &length_throws,
        lookups: QueryLookups::new(),
        fetches: [false, true].map(|std_seg| spec.subject_fetch_rows(row_program, std_seg)),
        loads: RefCell::default(),
    };
    let mut plans: Vec<QueryPlan<'_>> = Vec::with_capacity(sets.len());
    let mut stop: Option<NcbiStop> = None;
    let round = super::archive::psi_round(inputs.iteration, sets.len());
    if round.is_ok() {
        for (q, set) in sets.iter().enumerate() {
            let block = checks
                .lookups
                .block_query(&scope, q, &inputs.scope(), &mut subjects)?;
            let query = checks.lookups.entry(&queries, block);
            let query_length = query.found().then_some(query.length);
            let all = read_set(&alignments[set.clone()], ungapped && !set.is_empty());
            let mut plan = QueryPlan {
                count: all.len(),
                aligns: Vec::new(),
                scores: Vec::new(),
                rows: Vec::new(),
                loads: Vec::new(),
                found: vec![subjects.sources.len()],
            };
            let read = super::archive::prune_seqalign(&all, inputs.hitlist)
                .map_err(ReadStop::Stop)
                .and_then(|pruned| {
                    let scores =
                        subject_scores(&pruned, query_length, &spec, &inputs.choice.spec, blastn)?;
                    Ok((pruned, scores))
                });
            match read.map_err(end_of) {
                Ok((pruned, scores)) => (plan.aligns, plan.scores) = (pruned, scores),
                Err(End::Refusal(error)) => return Err(error),
                Err(End::Ncbi(error)) => {
                    plans.push(plan);
                    stop = Some(NcbiStop {
                        error,
                        subject: None,
                    });
                    break;
                }
            }
            for align in &plan.aligns {
                let before = checks.lookups.loaded.len();
                let row = checks.row(align, (&plans, &plan), &mut subjects);
                if let Some(at) = checks.lookups.row_load_since(queries.len(), before) {
                    plan.loads.push((plan.rows.len(), at));
                }
                plan.found.push(subjects.sources.len());
                match row {
                    Ok(row) => plan.rows.push(row),
                    Err(RowEnd::Refusal(error)) => return Err(error),
                    Err(RowEnd::Ncbi(found)) => {
                        stop = Some(found);
                        break;
                    }
                }
            }
            plans.push(plan);
            if stop.is_some() {
                break;
            }
        }
    }

    checks.note_unread(&plans, &subjects.sources, prefetched_subjects);
    let mut printed = vec![false; subjects.sources.len()];
    let mut row_subjects: Vec<Vec<usize>> = Vec::with_capacity(plans.len());
    for plan in &plans {
        let mut runs: Vec<usize> = plan.rows.iter().map(|row| row.subject as usize).collect();
        runs.dedup();
        row_subjects.push(runs);
    }
    // The row where NCBI's exception comes after its subject's values were read (its letters).
    if let (
        Some(NcbiStop {
            subject: Some(s_idx),
            ..
        }),
        Some(runs),
    ) = (&stop, row_subjects.last_mut())
    {
        if runs.last() != Some(s_idx) {
            runs.push(*s_idx);
        }
    }
    for &s_idx in row_subjects.iter().flatten() {
        printed[s_idx] = true;
    }
    // `sseqid` prints every subject's ids from its handle, `sallseqid` those of a subject whose
    // Bioseq has no `Blast-def-line-set` (`x_SetSubjectIds`): under the alternative of each
    // family that `alternatives` gives.
    let mut alternatives = PrintedAlternatives::default();
    if spec.has(TabularField::QuerySeqId)
        || spec.has(TabularField::SubjectSeqId)
        || spec.has(TabularField::SubjectAllSeqIds)
    {
        alternatives = check_mixed_alternatives(
            &spec,
            &MetIds {
                loaders: inputs.loaders,
                first_queries: &[],
                queries: &queries,
                scope: &scope,
                subjects: &subjects,
                lookups: &checks.lookups,
                sets,
                alignments,
                prefetches,
                prefetched,
                prefetched_subjects,
            },
            &plans,
            &printed,
        )?;
    }
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:522-567,828-840
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:219-227
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:389-439,856-860
    // The rows read the titles of the subjects that they print only through the fields of
    // `SetSubjectId` (sseqid, sgi, sacc, saccver), whose `GetSeqIdList` makes the title for a
    // `lcl|Subject_` or `gnl|BL_ORD_ID` id. The `sall` ids of a Bioseq without a Blast-def-line
    // set are its Seq-ids after `s_ReplaceLocalId` alone (`x_SetSubjectIds`), which reads the
    // title descriptor only, and `stitle` and `salltitles` read a Blast-def-line set alone; no
    // other field reads the Bioseq's generated title.
    let records = BioseqRecords::of(
        &subjects.sources,
        &scope,
        inputs.believe,
        inputs.database.is_some(),
        spec.needs().taxonomy,
        inputs.formats(),
        TitlesRead::SubjectIds {
            printed: &printed,
            subject_ids: spec.has_any(&[
                TabularField::SubjectSeqId,
                TabularField::SubjectGi,
                TabularField::SubjectAccession,
                TabularField::SubjectAccessionVersion,
            ]),
            deflines: spec.has_any(&[
                TabularField::SubjectAllSeqIds,
                TabularField::SubjectAllGis,
                TabularField::SubjectAllAccessions,
                TabularField::SubjectTaxId,
                TabularField::SubjectSciName,
                TabularField::SubjectCommonName,
                TabularField::SubjectBlastName,
                TabularField::SubjectSuperKingdom,
                TabularField::SubjectTaxIds,
                TabularField::SubjectSciNames,
                TabularField::SubjectCommonNames,
                TabularField::SubjectBlastNames,
                TabularField::SubjectSuperKingdoms,
                TabularField::SubjectTitle,
                TabularField::SubjectAllTitles,
            ]),
        },
    )?;
    let db = inputs.database.map(|(_, db)| db);
    let entries = subject_entries(
        db,
        &spec,
        &subjects.sources,
        &records,
        &printed,
        &alternatives,
    )?;
    // `SetQueryId` prints each query's ids from their handles too: the ids of a query entry that
    // `alternatives` prints otherwise, by entry (none where it prints none so).
    let printed_queries: Vec<Option<BelievedIds>> = if alternatives.is_empty() {
        Vec::new()
    } else {
        (0..checks.lookups.entries(&queries))
            .map(|at| {
                let ids = &checks.lookups.entry(&queries, at).shown_ids().ids;
                alternatives
                    .printed(ids)
                    .map(|ids| BelievedIds::of_bioseq(ids, SeqLocStrand::Unknown))
            })
            .collect()
    };
    let taxonomies: Vec<TabularTaxonomy> = entries
        .iter()
        .map(|entry| match entry {
            Some(entry) => entry
                .values
                .subject(None, entry.nucleotide, -1, -1)
                .taxonomy
                .clone(),
            None => TabularTaxonomy::default(),
        })
        .collect();
    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1306-1473
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:669-695
    // The texts of the taxonomy database in NCBI's order of what asks it (the prefetch's loads,
    // then each block's query, then at each row its query that the database's loader gives,
    // its subject that the prefetch does not load and its name lookups): the texts of opening
    // go to the first of them (`CSeqDBVol::x_GetTaxonomy` at a load, `GetTaxNames` at a row's
    // name), and a load writes the lookups that the run has not made before.
    let subject_texts = |range: std::ops::Range<usize>| {
        if range.is_empty() {
            return Ok(Vec::new());
        }
        load_texts_of(inputs, &subjects.sources[range], LoadsAt::Reads)
    };
    // The prefetch's loads; the subjects that it does not load (PRE_FETCH_SEQS_LIMIT, or
    // Seq-aligns that NCBI BLAST+'s prefetch cannot read) load where a block's query or a row
    // finds them first (`QueryPlan::found`), and their texts are written there.
    let load_texts = load_texts_of(
        inputs,
        &subjects.sources[..prefetched_subjects],
        LoadsAt::Prefetch,
    )?;
    let mut found = prefetched_subjects;
    // The first row that looks a name up, before which no load opened the database, opens it
    // (`TaxdbRun::open_for_rows`).
    let mut names_open = db.filter(|_| spec.needs().taxonomy_names);
    let mut query_texts = Vec::with_capacity(plans.len());
    let mut row_load_texts: Vec<Vec<(usize, Vec<u8>)>> = Vec::with_capacity(plans.len());
    for (q, plan) in plans.iter().enumerate() {
        let block = checks.lookups.block(&queries, q);
        let mut text = query_load_texts(inputs.database, inputs.taxdb, [block])?.concat();
        text.extend(subject_texts(found..plan.found[0])?);
        query_texts.push(text);
        let mut texts = Vec::new();
        for n in 0..plan.found.len() - 1 {
            let mut text = Vec::new();
            for &(_, at) in plan.loads.iter().filter(|(row, _)| *row == n) {
                let query = checks.lookups.entry(&queries, at);
                text.extend(query_load_texts(inputs.database, inputs.taxdb, [query])?.concat());
            }
            // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:782-854
            // Then its subject's load where the row finds it first (the subject id's
            // `GetBioseqHandle`, after the query's and before the names' lookups).
            text.extend(subject_texts(plan.found[n]..plan.found[n + 1])?);
            if !text.is_empty() {
                texts.push((n, text));
            }
            // The row's subject, or the subject of NCBI's exception at the row whose letters
            // throw (its values are read first).
            let looked_up = match plan.rows.get(n) {
                Some(row) => Some((row.subject as usize, row.length_throws)),
                None => stop
                    .as_ref()
                    .and_then(|stop| stop.subject)
                    .map(|s| (s, false)),
            };
            if let (Some(db), Some((s_idx, length_throws))) = (names_open, looked_up) {
                let entry = entry_of(&entries, s_idx);
                if row_looks_up_names(&spec, &writer, entry, length_throws) {
                    inputs.taxdb.open_for_rows(db, PROGRAM)?;
                    names_open = None;
                }
            }
        }
        found = plan.found[plan.found.len() - 1];
        row_load_texts.push(texts);
    }
    let names: Option<TabularNames> = match inputs.database {
        Some((_, db)) => tabular_names(db, inputs.taxdb, &spec, &taxonomies, PROGRAM)?,
        // Without a database only a Bioseq's own definition lines give a subject a taxonomy.
        None if records.has_request_deflines() => request_tabular_names(
            &TaxdbSetting::of(inputs.settings),
            inputs.taxdb,
            &spec,
            &taxonomies,
            PROGRAM,
        )?,
        None => None,
    };

    // outfmt 7's `# Subject:` line of each query where the formatter has no database name.
    let subject_headers =
        if commented && inputs.database.is_none() && std::env::var_os("BL2SEQ_LEGACY").is_some() {
            Some(subject_header_texts(
                inputs,
                &scope,
                &subject_bioseqs,
                plans.len(),
            )?)
        } else {
            None
        };

    print_prolog(sink)?;
    // NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:658-690
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:1072-1084
    // The prefetch looks every subject up by its Seq-id: the first look-up builds the OID list
    // of a database whose constructor did not (probe O4-20, rows `aff_g4n_*`); where the
    // prefetch does not run, the first row that looks its subject up makes it (below), and a
    // table whose rows look up none writes no line (`6 qseqid evalue`). Which rows do is the
    // field list's rule for the report's program (BLASTN's without fetches) for a Dense-seg row
    // and for a Std-seg row (`kTranslated`, whose counts' block also looks the subject up for its
    // frame).
    let mut looked_up = prefetched;
    let lookups = [false, true].map(|std_seg| spec.subject_lookup_rows(row_program, std_seg));
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:844-847
    // How a row that looks its subject up reads it: the subject block also extracts the
    // definition lines where a field reads them (the object's field list, one for its rows).
    let subject_read = if spec.reads_defline() {
        SubjectRead::Extracts(&scope)
    } else {
        SubjectRead::Loads
    };
    if prefetched {
        sink.lookup(&mut Vec::new())?;
    }
    sink.post(&load_texts);
    // The prefetch's warning follows its loads.
    if prefetch.threw {
        sink.post(&prefetch_warning_of(None));
    }
    let iteration = round?;

    let mut letters = LetterCache::new(inputs.formats());
    // The pre-pass's vectors, which its rows are done with: one Dense-seg and one set of map
    // buffers live through the print loop, not a stale second of each.
    let mut buffers = std::mem::take(&mut checks.buffers);
    let last = plans.len().saturating_sub(1);
    for (q, plan) in plans.iter().enumerate() {
        post_warning(sink);
        if let Some(text) = query_texts.get(q) {
            sink.post(text);
        }
        let target = match &subject_headers {
            None => HeaderTarget::Database(database_text),
            Some(texts) => match texts.get(q) {
                Some(text) => HeaderTarget::Subject(text),
                // `CSeqVecSeqInfoSrc::GetId` of an index past the object's subjects.
                None => {
                    return Err(crate::blastinput::app::engine_error(
                        "Index out of range for id retrieval",
                    ))
                }
            },
        };
        let mut out = Vec::new();
        writer.header_of(
            &mut out,
            iteration,
            checks.lookups.block(&queries, q).title(),
            target,
            Some(plan.count),
        )?;
        let mut rows = TabularRows::default();
        let load_texts_of = |n: usize| {
            row_load_texts[q]
                .iter()
                .filter(move |(at, _)| *at == n)
                .map(|(_, text)| text)
        };
        for (n, row) in plan.rows.iter().enumerate() {
            // The texts of the load of the row's query, after the rows before it.
            for text in load_texts_of(n) {
                sink.write(&out)?;
                out.clear();
                sink.post(text);
            }
            let (q_idx, s_idx) = (row.query as usize, row.subject as usize);
            let (qcovs, qcovus) = plan.scores.get(n).copied().unwrap_or((-1, -1));
            let align = &plan.aligns[n];
            let query = checks.lookups.entry(&queries, q_idx);
            let mut ctx = row_context(
                &spec,
                blastn,
                &codes,
                query,
                subjects.facts[s_idx],
                &subjects.sources[s_idx],
            );
            if let Some(length) = row.query_length {
                ctx.query_length = i64::from(length);
            }
            let planned = row_scores(align, &spec)
                .and_then(|scores| row_plan(align, scores, &ctx))
                .map_err(read_stop)?;
            // The row's reads before its subject's (its scores, its query block) look nothing
            // of the database up, and the planning pass met none of their exceptions here.
            let std_row = align.variant() == "std";
            let lookup = lookups[usize::from(std_row)];
            if !looked_up && planned.looks_up_subject(&spec, lookup) {
                looked_up = true;
                sink.lookup(&mut out)?;
            }
            if planned.looks_up_subject(&spec, checks.fetches[usize::from(std_row)]) {
                inputs
                    .loaders
                    .note_subject_read(&subjects.sources[s_idx], subject_read);
            }
            let hsp = if row.caught {
                caught_hsp(&planned)
            } else {
                let sequences = match letters.row(
                    &planned,
                    &ctx,
                    &scope,
                    inputs,
                    &subjects.sources[s_idx],
                    (q_idx, query),
                ) {
                    Ok(sequences) => sequences,
                    Err(end) => return Err(end_at_row(sink, &out, end)),
                };
                if let Some(length) = row.frame_lengths[0] {
                    ctx.query_length = i64::from(length);
                }
                if let Some(length) = row.frame_lengths[1] {
                    ctx.subject_length = i64::from(length);
                }
                row_hsp(&planned, &ctx, &sequences, &mut buffers).map_err(read_stop)?
            };
            let entry = entry_of(&entries, s_idx);
            let mut subject = entry
                .values
                .subject(names.as_ref(), entry.nucleotide, qcovs, qcovus);
            if let Some(length) = row.subject_length {
                subject.length = length as usize;
            }
            // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:863-870
            // The catch pushes the row's own Seq-align id: of rows that name one subject by
            // several texts of its id, each its own (rows `d75_uqn_6`).
            let pushed: [Vec<u8>; 2];
            if row.length_throws || !matches!(subject.lookup, SubjectLookup::Found) {
                let id = align
                    .seq_id(1)
                    .map_err(|stop| read_stop(ReadStop::Stop(stop)))?;
                pushed = [TabularId::Full, TabularId::Accession].map(|kind| {
                    let mut out = Vec::new();
                    tabular_id(std::slice::from_ref(id), kind, &mut out);
                    out
                });
                let gi = id.gi().unwrap_or(0);
                subject.lookup = if row.length_throws {
                    caught_lookup(subject.lookup, &pushed[0], gi, &pushed[1])
                } else {
                    subject.lookup.of_row(&pushed[0], gi, &pushed[1])
                };
            }
            let mut query_row = query.query(printed_queries.get(q_idx).and_then(Option::as_ref));
            if let Some(length) = row.query_length {
                query_row.length = length as usize;
            }
            let kept = rows.last_found().map(|kept| {
                let kept = entry_of(&entries, kept);
                kept.values
                    .subject(names.as_ref(), kept.nucleotide, qcovs, qcovus)
            });
            // A row that ends at the query block's `catch` (`RowPlan::leaves`) shows the
            // Seq-align's query id as it is (`SetQueryId` of the id of its row 0, `GetSeq_id`), no
            // subject strand (`m_SubjectStrand` empty: `N/A`), and the subject's length only where
            // the subject block read it.
            let caught;
            let shown_query = if planned.leaves {
                subject.nucleotide = false;
                if !spec.reads_subject_bioseq() {
                    subject.length = 0;
                }
                let id = align.seq_id(0).map_err(super::archive::stop_error)?;
                caught = BelievedIds::of_bioseq(vec![id.clone()], SeqLocStrand::Unknown);
                TabularQuery {
                    id: &caught.tabular[0],
                    accession: &caught.tabular[1],
                    accession_version: &caught.tabular[2],
                    gi: caught.gi,
                    // A query without a Bioseq throws before its length is set.
                    length: if query.found() { query_row.length } else { 0 },
                    caught: true,
                }
            } else {
                query_row
            };
            // The texts of the row's lookups of the taxonomy database follow the rows before it.
            post_row_texts(sink, &mut out, names.as_ref(), &spec, &writer, &subject)?;
            // A row where NCBI has no result ends the run after the bytes before its stop
            // (`report::tabular::row_stop_end`).
            let row_writer = if std_row { &std_writer } else { &writer };
            if let Some(stop) = row_writer.row(
                &mut out,
                &mut rows,
                &shown_query,
                &subject,
                kept.as_ref(),
                &hsp,
            ) {
                sink.write(&out)?;
                sink.flush()?;
                let describe = match &subjects.sources[stop.subject] {
                    SubjectSource::Database { oid, .. } => {
                        failed_database_subject(oid, None, None, stop.lineless)
                    }
                    SubjectSource::Bioseq(at) | SubjectSource::Query(at) => {
                        failed_record_title(*at, records.records[stop.subject].shown_id())
                    }
                    SubjectSource::NoBioseq(subject) => failed_no_bioseq(subject),
                };
                return Err(row_stop_refusal(stop, describe, PROGRAM));
            }
        }
        if q == last {
            if let Some(NcbiStop { error, subject }) = stop.take() {
                for text in load_texts_of(plan.rows.len()) {
                    sink.write(&out)?;
                    out.clear();
                    sink.post(text);
                }
                // The row whose letters throw read its subject's values first.
                if let Some(s_idx) = subject {
                    let entry = entry_of(&entries, s_idx);
                    let shown = entry
                        .values
                        .subject(names.as_ref(), entry.nucleotide, -1, -1);
                    post_row_texts(sink, &mut out, names.as_ref(), &spec, &writer, &shown)?;
                }
                // `CBlastTabularInfo`'s destructor flushes the rows before the exception.
                sink.write(&out)?;
                sink.flush()?;
                return Err(error);
            }
        }
        sink.write(&out)?;
        sink.flush()?;
    }
    // `PrintEpilog`: outfmt 7's count of the queries formatted.
    if commented {
        post_warning(sink);
        let mut line = Vec::new();
        writer.epilog(&mut line, plans.len())?;
        sink.write(&line)?;
        sink.flush()?;
    }
    Ok(())
}

/// The refusal of queries given as locations that NCBI BLAST+ asks its servers for.
const LOCATED_ELSEWHERE: &str =
    "queries given as locations that neither the database nor the subjects hold, whose \
     sequences NCBI BLAST+ asks its servers for";

/// What NCBI BLAST+ has no defined result for (`Refusal::Undecided`) where a query location's
/// id of `asks_no_server` is in neither the database nor the subjects and NCBI reads the query's
/// Bioseq: the null Bioseq handle that its scope gives (outfmt 7's header, `-outfmt 11`'s
/// archive).
pub(super) const LOCAL_ELSEWHERE: &str =
    "the Bioseq of a query location of a local or SRA Seq-id that neither the database nor the \
     subjects hold";

/// What NCBI BLAST+ has no defined result for (`Refusal::Undecided`) where such a query's row
/// prints its frame on the minus strand of a translated alignment: the length of its null Bioseq
/// handle (`GetFrame`).
const UNRESOLVED_FRAME: &str =
    "the query frame on the minus strand of a query location of a local or SRA Seq-id that \
     neither the database nor the subjects hold";

/// The queries `queries` of an object whose `-subject` Bioseqs are `subjects` (of the scope index
/// `subject_ids`, `scope_index`) as every output format but `-outfmt 11` takes them
/// (`ObjectInputs`): its query Bioseqs, or the sequences that NCBI's scope gives for the locations
/// of a `seq-loc-list` (`located_queries`, refused in the formats `format` where NCBI asks its
/// servers for one).
pub(super) fn object_queries<'r>(
    inputs: &ObjectInputs<'_>,
    queries: &'r Queries,
    subjects: &[Bioseq<'r>],
    subject_ids: &ScopeIndex,
    format: FormatsName,
) -> Result<Vec<QueryEntry<'r>>> {
    match queries {
        Queries::SeqLocList(_) => match located_queries(
            &ScopeInputs {
                format,
                ..inputs.scope()
            },
            subjects,
            subject_ids,
            queries,
        )? {
            Located::Found(queries) => Ok(queries),
            Located::Elsewhere => Err(refused_in(format, LOCATED_ELSEWHERE)),
        },
        _ => Ok(queries
            .bioseqs()
            .into_iter()
            .map(|bioseq| QueryEntry::new(bioseq, inputs.believe))
            .collect()),
    }
}

/// The queries of a pairwise report's object of `sets` result sets (`object_queries`), with the
/// index of the ids of its `-subject` Bioseqs `subjects` that their locations and the object's
/// scope look up.
pub(super) fn indexed_queries<'r>(
    inputs: &ObjectInputs<'_>,
    queries: &'r Queries,
    subjects: &[Bioseq<'r>],
    sets: usize,
) -> Result<(Vec<QueryEntry<'r>>, ScopeIndex)> {
    let ids = scope_index(subjects, |_, _, _| {});
    let queries = object_queries(inputs, queries, subjects, &ids, PAIRWISE_FORMATS)?;
    if sets > queries.len() {
        return Err(refused_in(
            PAIRWISE_FORMATS,
            "a result set without its query Bioseq",
        ));
    }
    Ok((queries, ids))
}

/// What NCBI's scope gives for the queries of a `seq-loc-list` (`located_queries`).
pub(super) enum Located<'r> {
    /// The sequence of each location, in order; a location of an id of `asks_no_server` that
    /// neither the database nor the `-subject` Bioseqs hold has none (`QueryEntry::unresolved`):
    /// NCBI's scope asks its last loader (GenBank's) for it, which gives nothing for such an id.
    Found(Vec<QueryEntry<'r>>),
    /// A location of another Seq-id that neither holds: NCBI's scope asks its last loader,
    /// NCBI's servers, for it.
    Elsewhere,
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:180-221
// NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:258-323
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1310-1470
/// The queries of a `seq-loc-list` (each a whole sequence or an interval, `check_queries`) as
/// NCBI's scope gives them, the one lookup of a query location of every output format: the
/// queries' scope has no loader, so `s_InitializeSubject` adds the places of the object's
/// subjects to it (the loader of the database `database`, or the scope of the `-subject`
/// Bioseqs `subjects`), then GenBank's loader (NCBI's servers). A database's loader gives each
/// Seq-id's sequence (`database_sequence`, the subjects' read), whose Bioseq is the query: the ids
/// and title of its definition line that holds the Seq-id (`GetBioseq` with the Seq-id as its
/// target), the whole sequence's length and letters, the database's residue type. Its load takes
/// the scope's places as a subject's (`Subjects::load_query`) and the volume's lookups of its
/// taxids as a subject's load (`query_load_texts`). The `-subject` Bioseq that the scope finds for
/// the Seq-id (`id_scope::ScopeIndex::finds`, in `subject_ids`, the scope index of `subjects` that
/// the caller made for the scope's lookups too, `scope_index`) is the query itself. A Seq-id that
/// neither holds is `Located::Elsewhere`. Refused in the formats `format`: a sequence with taxids
/// where the taxonomy database's lookups throw (`TaxdbRun::load_throws`), with a title that the
/// reader repairs, a database sequence without a parsed definition line, and a Seq-id that names
/// several `-subject` Bioseqs.
pub(super) fn located_queries<'r>(
    inputs: &ScopeInputs<'_>,
    subjects: &[Bioseq<'r>],
    subject_ids: &ScopeIndex,
    queries: &'r Queries,
) -> Result<Located<'r>> {
    let ScopeInputs {
        database,
        taxdb,
        believe,
        format,
        ..
    } = *inputs;
    let ids = || {
        queries.seq_locs().map(|loc| match loc.choice() {
            ("whole", id) => Ok(id.seq_id()),
            ("int", int) => Ok(int.field(member::seq_interval::ID).seq_id()),
            _ => Err(refused_in(
                format,
                "a query location other than a whole sequence or an interval",
            )),
        })
    };
    let Some((name, db)) = database else {
        // The handles at these lookups (line RG-F3 item WKF, probe R2s): the `-subject`
        // Bioseqs' ids and the query locations' (`start_handles`), kept where a `-subject`
        // Bioseq has a name alone, of those names' trees (`ScopeBioseqs::handles`).
        let trees = subject_ids.only_name_trees();
        let handles = (trees != 0).then(|| {
            let mut held = UnpackedAccessions::in_trees(
                trees,
                subjects
                    .iter()
                    .flat_map(|b| b.ids())
                    .filter_map(unpacked_accession),
            );
            held.add_ids(ids().filter_map(|id| id.ok()));
            held
        });
        let blockers = handles.as_ref().map_or(NameBlockers::Unknown, |held| {
            NameBlockers::Known(held, held.now())
        });
        let made = OwnHandleFinds {
            locations: true,
            ..OwnHandleFinds::default()
        };
        let mut out = Vec::new();
        for id in ids() {
            let id = id?;
            match subject_finds(subject_ids, subjects, &made, &OwnKeys::of(id), id, blockers)
                .map_err(|what| refused_in(format, &what))?
            {
                Some(Finds::One(at)) => {
                    out.push(QueryEntry::new(subjects[at], believe).at_location(id))
                }
                None if asks_no_server(id) => out.push(QueryEntry::unresolved(id, believe, None)),
                None => return Ok(Located::Elsewhere),
                Some(Finds::Several) => {
                    return Err(refused_in(
                        format,
                        "a query location whose id names several -subject Bioseqs",
                    ))
                }
            }
        }
        return Ok(Located::Found(out));
    };
    let lookup = db
        .seqid_lookup()
        .map_err(|error| database_error(error, PROGRAM))?;
    let headers = HeaderReader::new(db, false);
    let mut out = Vec::new();
    for id in ids() {
        let id = id?;
        let Some(resolved) =
            lookup_database_oid((name, db), &lookup, id, inputs.loaders, format)?.taken(format)?
        else {
            if !asks_no_server(id) {
                return Ok(Located::Elsewhere);
            }
            out.push(QueryEntry::unresolved(id, believe, Some(db)));
            continue;
        };
        // No scope here yet: the handles are not known (`NameBlockers::Unknown`).
        let source = kept_or_refused(
            database_sequence_of(db, &headers, id, resolved, format, None)?,
            format,
        )?;
        out.push(database_query(db, &source, taxdb, believe, format)?.at_location(id));
    }
    Ok(Located::Found(out))
}

/// The query whose Bioseq is the database sequence `source` (`database_sequence`) of the
/// database `db` (a query location's, or the one that NCBI's scope gives for a row's query id,
/// `ScopeBioseqs::row_query`), of a formatter whose `-parse_deflines` is `believe`: the ids and
/// title of its definition line that holds the Seq-id of its load, the whole sequence's length
/// and letters, the database's residue type. Refused in the formats `format`: a sequence with
/// taxids where the taxonomy database's lookups throw (`TaxdbRun::load_throws`), with a title
/// that the reader repairs, and a database sequence without a parsed definition line.
fn database_query<'r>(
    db: &SeqDb,
    source: &SubjectSource,
    taxdb: &TaxdbRun,
    believe: bool,
    format: FormatsName,
) -> Result<QueryEntry<'r>> {
    let SubjectSource::Database {
        ordinal, header, ..
    } = source
    else {
        unreachable!("a database sequence");
    };
    let ordinal = *ordinal;
    let protein = db.seqtype() == SeqType::Protein;
    let ReportedHeader::Parsed(subject) = header else {
        return Err(refused_in(
            format,
            "a query (a location, or a row's query id) whose database sequence has no parsed \
             definition line",
        ));
    };
    let defline = subject.bioseq_defline();
    if defline.replaced_title_bytes > 0 {
        return Err(refused_in(
            format,
            "a query (a location, or a row's query id) whose database sequence has a \
             definition line that NCBI BLAST+ repairs",
        ));
    }
    if !subject.volume_lookups().is_empty() && taxdb.load_throws(db) {
        return Err(refused_in(
            format,
            "a query (a location, or a row's query id) whose database sequence has taxids, \
             where the taxonomy database's lookups throw",
        ));
    }
    let title = defline.title.as_deref().unwrap_or_default();
    let length = if protein {
        db.protein_length(ordinal).map(i64::from)
    } else {
        db.nucleotide_length(ordinal).map(|length| length as i64)
    }
    .map_err(|error| database_error(error, PROGRAM))?;
    let shown = replaced_ids(&defline.ids, title, believe);
    Ok(QueryEntry {
        sequence: QuerySequence::Database(ordinal),
        located_ids: defline.ids.clone(),
        ids: OnceLock::from(BelievedIds::of_bioseq(shown, SeqLocStrand::Unknown)),
        believe,
        length,
        nucleotide: !protein,
        bioseq_aa: false,
        title: OnceLock::from(acknowledged_text(&defline.ids, [title], believe)),
        loaded: Some(subject.clone()),
        location: None,
        request_bioseq: false,
    })
}

/// The texts of the taxonomy database at the load of each query of `queries` (the queries of
/// the blocks that the object writes, `QueryLookups::block`, or every query of an archive that
/// `-outfmt 11` writes), after the prefetch's (`prefetch_messages` of its database sequence at
/// that point of the run's lookups): the volume looks a positive taxid up once in the run, so a
/// sequence loaded before (a subject of the same id) writes none again. Empty for a query
/// Bioseq of the request or a `-subject` Bioseq.
pub(super) fn query_load_texts<'q, 'r: 'q>(
    database: Option<(&[u8], &SeqDb)>,
    taxdb: &TaxdbRun,
    queries: impl IntoIterator<Item = &'q QueryEntry<'r>>,
) -> Result<Vec<Vec<u8>>> {
    queries
        .into_iter()
        .map(|query| match (&query.loaded, query.sequence, database) {
            (Some(subject), QuerySequence::Database(ordinal), Some((_, db))) => {
                prefetch_messages(db, taxdb, [(ordinal, Some(&**subject))], PROGRAM)
            }
            _ => Ok(Vec::new()),
        })
        .collect()
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/objmgr_query_data.cpp:60-87
/// The queries of a `seq-loc-list` (`queries`, of `located_queries` with the `-subject` Bioseqs
/// `subjects`) as `x_Process_Query`'s `GetBioseqSet` loads them for the archive formats, where
/// nothing is loaded before: each location finds its query as a block's query does
/// (`QueryLookups::block_query`: the sequence found for its Seq-id before, one loaded before,
/// else the database's loader). The query of each location (an index of `queries`: the scope
/// finds no sequence but a location's) and the texts of the new loads in order
/// (`query_load_texts`). `subject_ids` is the scope index of `subjects` (`scope_index`), which the
/// locations' lookups took (`located_queries`).
pub(super) fn located_loads(
    inputs: &ScopeInputs<'_>,
    queries: &[QueryEntry<'_>],
    subjects: &[Bioseq<'_>],
    subject_ids: ScopeIndex,
) -> Result<(Vec<usize>, Vec<u8>)> {
    // No Seq-align is walked here: the reader's fact decides nothing.
    let load_names = load_names(
        inputs.database.is_some(),
        queries,
        &[],
        &[],
        SeqIdsRead::ANY,
    );
    let scope = ScopeBioseqs::new(queries, subjects, subject_ids, inputs.loaders, load_names);
    let mut lookups = QueryLookups::new();
    let mut found = Subjects::default();
    let mut loads = Vec::new();
    for q in 0..queries.len() {
        let before = lookups.loaded.len();
        let at = lookups.block_query(&scope, q, inputs, &mut found)?;
        if lookups.loaded[before..]
            .iter()
            .any(|from| matches!(from, LoadedFrom::Query(_)))
        {
            loads.push(&queries[at]);
        }
    }
    let texts = query_load_texts(inputs.database, inputs.taxdb, loads)?.concat();
    Ok((lookups.blocks, texts))
}

/// The letters of the database sequence `ordinal` as a row reads them (IUPAC, or the protein's
/// FASTA letters).
pub(super) fn database_letters(
    db: &SeqDb,
    ordinal: u32,
) -> std::result::Result<Vec<u8>, crate::seqdb::SeqDbError> {
    if db.seqtype() == SeqType::Protein {
        let block = db.read_sequence(ordinal)?;
        return Ok(crate::sequence::stdaa_letters::protein_fasta_letters(
            block.protein(0),
        ));
    }
    db.loader_iupac(ordinal)
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:797-808, 1024-1047
// NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:232-246, 276-279
// NCBI reference (598d8ae6): c++/src/algo/blast/api/seqinfosrc_seqvec.cpp:61-77
// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:700-746
/// `x_CreateSubjectBioseq` for the headers of `count` queries of a `-subject` object whose
/// formatter has no database name (`BL2SEQ_LEGACY` set: the subjects' adapter is not in its
/// scan mode): the text of `AcknowledgeBlastSubject` (`acknowledged_title`) of the Bioseq that
/// the scope finds for the id of the subject at the run's index (`FindBestChoice` of its ids by
/// `BestRank`; the query Bioseqs before the subjects), the index then moving on and starting
/// again at 0 past the object's last subject. The texts stop before the query whose index is
/// past the object's subjects (an index kept from an object of more subjects), where NCBI's
/// `GetId` throws (the run's engine error).
fn subject_header_texts(
    inputs: &ObjectInputs<'_>,
    scope: &ScopeBioseqs<'_, '_>,
    subjects: &[Bioseq<'_>],
    count: usize,
) -> Result<Vec<Vec<u8>>> {
    if subjects.is_empty() {
        return Err(refused("-subject archives without subject Bioseqs"));
    }
    let mut texts = Vec::with_capacity(count);
    let mut index = inputs.subject_index.get();
    for _ in 0..count {
        let Some(&subject) = subjects.get(index as usize) else {
            break;
        };
        index += 1;
        if index as usize >= subjects.len() {
            index = 0;
        }
        let Some(id) = subject.best_id() else {
            return Err(refused("a subject Bioseq without an id that names it"));
        };
        let own = OwnKeys::of(id);
        let shown = match scope.queries_holding_own(&own, id) {
            Some(Finds::One(at)) => scope.queries[at].bioseq().expect("a query Bioseq"),
            None => match scope
                .subjects_holding(&own, id)
                .map_err(|what| refused(&what))?
            {
                Some(Finds::One(at)) => scope.subjects[at],
                _ => return Err(refused("a subject id that names several -subject Bioseqs")),
            },
            _ => return Err(refused("a subject id that names several query Bioseqs")),
        };
        texts.push(acknowledged_title(shown, inputs.believe));
    }
    inputs.subject_index.set(index);
    Ok(texts)
}

/// The lookup of a row's subject whose length throws in its subject block (`GetBioseqLength`):
/// the catch's (`MapLengthLookup`), which pushes the row's Seq-align id (`full`, `gi`,
/// `accession`), after the subject's own lookup `own` (whether its `SetSubjectId` throws).
fn caught_lookup<'a>(
    own: SubjectLookup<'_>,
    full: &'a [u8],
    gi: i64,
    accession: &'a [u8],
) -> SubjectLookup<'a> {
    SubjectLookup::MapLength(MapLengthLookup {
        full,
        gi,
        accession,
        subject_id: matches!(own, SubjectLookup::Failed(f) if f.subject_id),
    })
}

/// Whether a row of the subject `entry` asks the taxonomy database for a name, where
/// `post_row_texts` writes the texts of its lookups: a row that sets its subject
/// (`TabularWriter::sets_subject`; the catch's lookup where the subject's length throws in the
/// subject block, `length_throws`) and looks a taxid up (`TabularNames::row_lookups`).
fn row_looks_up_names(
    spec: &TabularSpec,
    writer: &TabularWriter,
    entry: &SubjectEntry<'_>,
    length_throws: bool,
) -> bool {
    let mut subject = entry.values.subject(None, entry.nucleotide, -1, -1);
    if length_throws {
        subject.lookup = caught_lookup(subject.lookup, b"", 0, b"");
    }
    writer.sets_subject(&subject) && !TabularNames::row_lookups(spec, subject.taxonomy).is_empty()
}

/// The entry of the printed subject `s_idx`.
fn entry_of<'e, 'd>(entries: &'e [Option<SubjectEntry<'d>>], s_idx: usize) -> &'e SubjectEntry<'d> {
    entries[s_idx].as_ref().expect("a printed subject")
}

/// Posts the texts of the lookups of the taxonomy database of a row's subject `subject`, after
/// the rows before it (`out`, written first).
fn post_row_texts(
    sink: &mut dyn ReportSink,
    out: &mut Vec<u8>,
    names: Option<&TabularNames>,
    spec: &TabularSpec,
    writer: &TabularWriter,
    subject: &crate::report::tabular::TabularSubject<'_>,
) -> Result<()> {
    if let (Some(names), true) = (names, writer.sets_subject(subject)) {
        let text = names.row_messages(spec, subject.taxonomy);
        if !text.is_empty() {
            sink.write(out)?;
            out.clear();
            sink.post(&text);
        }
    }
    Ok(())
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:658-690
// NCBI reference (598d8ae6): c++/src/objects/seqalign/Seq_align.cpp:153-160, 294-316
// NCBI reference (598d8ae6): c++/src/objects/seqalign/Dense_seg.cpp:165-270
/// `s_ExtractSeqidsAndRanges` over the Seq-aligns of `sets` (`alignments`) as the archive holds
/// them: `GetSeq_id` and `GetSeqRange` of the subject's row and `GetSeqStrand` of the query's (a
/// Dense-seg's or Dense-diags', as the tabular formats read them, `ReadAlign::dense_seg`; a
/// Std-seg's own range, `ReadAlign::std_range`, after which its strands read; those of
/// discontinuous segments, `ReadAlign::row_range` and `ReadAlign::row_strand`).
/// The subject ids read, one per Seq-align in the order of `sets` (`Some`); `None` where one of
/// NCBI's exceptions ends them (the prefetch's warning); a stop that NCBI has no result for, and a
/// form that LOSAT does not read as NCBI, is refused (in the formats of the run, `format`).
fn prefetch_reads<'a>(
    sets: &[std::ops::Range<usize>],
    alignments: &[V<'a>],
    format: FormatsName,
) -> Result<Option<Vec<&'a ParsedSeqId>>> {
    let mut ids = Vec::with_capacity(sets.iter().map(|set| set.len()).sum());
    for set in sets {
        for align in iter_set(&alignments[set.clone()], false) {
            let read =
                align
                    .seq_id(1)
                    .map_err(ReadStop::Stop)
                    .and_then(|id| match align.variant() {
                        "denseg" | "dendiag" => align.dense_seg(false).map(|_| id),
                        "std" => align.std_range(1).map(|_| id),
                        "disc" => align.row_range(1).and_then(|_| {
                            if align.row_strand(0)? == Strand::Minus {
                                align.row_strand(1)?;
                            }
                            Ok(id)
                        }),
                        _ => Err(ReadStop::Unsupported(
                            "segments other than a Dense-seg, Dense-diags or Std-segs",
                        )),
                    });
            // A form LOSAT does not read is refused in the formats of the run (`format`).
            let read = read.map_err(|stop| match stop {
                ReadStop::Unsupported(what) => End::Refusal(refused_in(format, what)),
                stop => end_of(stop),
            });
            match read {
                Ok(id) => ids.push(id),
                Err(End::Ncbi(_)) => return Ok(None),
                Err(End::Refusal(error)) => return Err(error),
            }
        }
    }
    Ok(Some(ids))
}

/// How a stop on a Seq-align ends the object (`archive::stop_error`): NCBI's exceptions
/// (`Ncbi`, a `CException` or a serial exception) where NCBI meets them, after the bytes before;
/// the stops that NCBI has no result for (a null pointer, an `abort`, memory the input does not
/// decide) and the forms LOSAT does not read as NCBI are refused, before any byte.
enum End {
    Ncbi(anyhow::Error),
    Refusal(anyhow::Error),
}

/// The end of `stop` (`End`).
fn end_of(stop: ReadStop) -> End {
    match stop {
        ReadStop::Stop(
            stop @ (Stop::Exception(_) | Stop::InvalidSelection { .. } | Stop::Unassigned { .. }),
        ) => End::Ncbi(super::archive::stop_error(stop)),
        other => End::Refusal(read_stop(other)),
    }
}

/// NCBI's exception that ends the object after the rows of the last query read
/// (`QueryPlan::rows`), and the subject of the row that throws where it read its values first.
struct NcbiStop {
    error: anyhow::Error,
    subject: Option<usize>,
}

/// How the reads of a row end the object (`End`, with the row's subject for `NcbiStop`).
enum RowEnd {
    Ncbi(NcbiStop),
    Refusal(anyhow::Error),
}

impl From<End> for RowEnd {
    fn from(end: End) -> Self {
        match end {
            End::Ncbi(error) => RowEnd::Ncbi(NcbiStop {
                error,
                subject: None,
            }),
            End::Refusal(error) => RowEnd::Refusal(error),
        }
    }
}

/// What the pre-pass found of one query's report: the count of its Seq-aligns as the formatter
/// reads them (outfmt 7's line), those `PruneSeqalign` keeps, their coverages, and each row that
/// NCBI prints (to its exception).
struct QueryPlan<'a> {
    count: usize,
    aligns: Vec<ReadAlign<'a>>,
    scores: SubjectScores,
    rows: Vec<PlannedRow>,
    /// The rows (by their place in the block, the row of NCBI's exception last) whose query id
    /// the database's loader gave a sequence for, with its index of `QueryLookups::entry`
    /// (`QueryLookups::row_load_since`).
    loads: Vec<(usize, usize)>,
    /// The count of the object's subjects found (`Subjects::sources`) before the block's rows,
    /// then after each row (the row of NCBI's exception last): the subjects that a row finds are
    /// its loads where the prefetch does not load them.
    found: Vec<usize>,
}

/// A row that NCBI prints: its query and subject index, and what its `SetFields` reads of their
/// lengths where a sequence map makes them other than declared (`MadeMaps::map_length`).
#[derive(Clone, Copy, Debug)]
struct PlannedRow {
    query: u32,
    subject: u32,
    /// `m_QueryLength` (`qlen`, `qcovhsp`) and `m_SubjectLength` (`slen`) where a sequence map
    /// gives them; `None`: the declared lengths.
    query_length: Option<u32>,
    subject_length: Option<u32>,
    /// `GetBioseqLength` of the query and of the subject at `GetFrame` (tabular.cpp:1071-1085,
    /// after `GetWholeAlnSeqString` may have made their sequence maps) where a sequence map gives
    /// them; `None`: the declared lengths.
    frame_lengths: [Option<u32>; 2],
    /// The subject block's catch: `GetBioseqLength` threw (`MapLengthLookup`), the row has the
    /// values of `x_ResetFields` but the scores, the query's and the subject's ids.
    length_throws: bool,
    /// Whether the row ends at the subject block's catch (`return -1`, tabular.cpp:833-878): its
    /// length throws (`length_throws`), or the subject's Bioseq handle is empty (a subject that
    /// no Bioseq holds, `SubjectSource::NoBioseq`). Such a row reads nothing of the counts'
    /// block: it is written with `caught_hsp`.
    caught: bool,
}

/// The reads of the rows before any byte (`PrePass::row`).
struct PrePass<'p, 'b, 'r> {
    inputs: &'p ObjectInputs<'p>,
    scope: &'p ScopeBioseqs<'b, 'r>,
    spec: &'p TabularSpec,
    blastn: bool,
    codes: &'p GeneticCodes,
    /// The sequence maps of the current query and subject Bioseq.
    maps: BioseqMaps<'r>,
    buffers: RowBuffers,
    /// Which Bioseqs have their sequence map made in NCBI's scope.
    made: MadeMaps,
    /// By subject index: whether its length throws in the subject block.
    length_throws: &'p [bool],
    /// The scope's lookups of the rows' query ids.
    lookups: QueryLookups<'r>,
    /// Which Dense-seg and Std-seg rows load their subject (`TabularSpec::subject_fetch_rows`).
    fetches: [SubjectFetch; 2],
    /// The loads of the rows read, filled where an id's lookup throws (`registered_before`).
    loads: RefCell<RowLoads>,
}

/// The ids that the loads of a table's blocks and rows registered in the loader's map of ids:
/// read up to the row that asked last (`PrePass::registered_before`).
#[derive(Default)]
struct RowLoads {
    /// The blocks, the whole plans and the rows of the plan after them that were read.
    blocks: usize,
    plans: usize,
    rows: usize,
    /// The queries (`true`, by their index of `QueryLookups::entry`) and subjects read.
    seen: FxHashSet<(bool, usize)>,
    /// The ordinal id of the sequence of each id of every definition line (`RegisterIds`); `None`
    /// where two sequences hold it.
    ids: FxHashMap<FoundKey, Option<u32>>,
    /// The handles of the loader's map that `ids` does not hold: ids without a key, and Seq-align
    /// ids that no definition line of their sequence holds.
    others: usize,
}

impl RowLoads {
    /// The load of the database sequence `ordinal` of the definition lines `subject`.
    fn add(&mut self, ordinal: u32, subject: &ParsedSubject) {
        let lines = subject.deflines().iter().flat_map(|line| line.ids.iter());
        for id in lines {
            let Some(key) = FoundKey::of(id) else {
                self.others += 1;
                continue;
            };
            let held = self.ids.entry(key).or_insert(Some(ordinal));
            if *held != Some(ordinal) {
                *held = None;
            }
        }
        let asked = FoundKey::of(subject.alignment_id());
        if asked.is_none_or(|key| !self.ids.contains_key(&key)) {
            self.others += 1;
        }
    }

    // NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:186
    /// The ordinal id of the sequence that the loader's map holds for the id `key`; `None` where
    /// no load registered it. Else why LOSAT refuses it: two sequences hold it, or the map, which
    /// keeps `MAP_HANDLES` handles, may have dropped it.
    fn holder(&self, key: &FoundKey) -> Result<Option<u32>, &'static str> {
        match self.ids.get(key) {
            None => Ok(None),
            Some(None) => Err(SCOPE_ELSEWHERE),
            Some(_) if self.ids.len() + self.others >= MAP_HANDLES => Err(LOADED_BEFORE),
            Some(&ordinal) => Ok(ordinal),
        }
    }
}

impl<'p> PrePass<'p, '_, '_> {
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:776-916
    /// After the object's last row: the database sequences that the rows of `plans` found by their
    /// subject or query ids and that nothing loaded are loads that NCBI does not make
    /// (`LoaderRun::note_loads_unsure`), until the report writes a row that loads its subject
    /// (`LoaderRun::note_subject_read`): a row whose fields read nothing of the subject, or its
    /// length alone, loads none. The prefetch loaded the first `prefetched` of `sources`, a block
    /// its query, and a row its query where its fields read it (`loads_query`). Nothing where the
    /// prefetch found every subject and no row a query of its own.
    fn note_unread(&self, plans: &[QueryPlan<'_>], sources: &[SubjectSource], prefetched: usize) {
        let (loaded, found) = sources.split_at(prefetched);
        let Some((_, db)) = self.inputs.database else {
            return;
        };
        if found.is_empty() && self.lookups.rows.is_empty() {
            return;
        }
        let subject = |source: &SubjectSource| match source {
            SubjectSource::Database { ordinal, .. } => Some(*ordinal),
            _ => None,
        };
        let query = |at: usize| match self.lookups.entry(self.scope.queries, at).sequence {
            QuerySequence::Database(ordinal) => Some(ordinal),
            _ => None,
        };
        let blocks = self.lookups.blocks.iter().filter_map(|&at| query(at));
        let mut loaded: FxHashSet<u32> = loaded.iter().filter_map(subject).chain(blocks).collect();
        let mut unread: FxHashSet<u32> = found.iter().filter_map(subject).collect();
        for plan in plans {
            for (row, align) in plan.rows.iter().zip(&plan.aligns) {
                match query(row.query as usize) {
                    Some(ordinal) if loaded.contains(&ordinal) => {}
                    Some(ordinal) if self.loads_query(row.caught, align) => {
                        loaded.insert(ordinal);
                    }
                    Some(ordinal) => {
                        unread.insert(ordinal);
                    }
                    None => {}
                }
            }
        }
        let unread = unread.difference(&loaded).map(|&at| db.oid(at).get());
        self.inputs.loaders.note_loads_unsure(unread, Unsure::Rows);
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:776-787
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:972-987
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:1071-1077
    /// Whether the row of `align` loads its query's Bioseq: in the query block, or where the row
    /// reaches the counts' block (not one that ended at the subject block's `catch`, `caught`) for
    /// the letters of both rows or a translated row's query frame. `qlen` alone reads the length
    /// without a load, as `slen`.
    fn loads_query(&self, caught: bool, align: &ReadAlign<'_>) -> bool {
        let spec = self.spec;
        if spec.has_any(&QUERY_FIELDS) {
            return true;
        }
        let frame = align.variant() == "std"
            && spec.has_any(&[TabularField::QueryFrame, TabularField::Frames]);
        !caught
            && (frame || reads_letters(spec, self.blastn))
            && row_scores(align, spec).is_ok_and(|scores| spec.opens_counts(&scores.identities()))
    }

    /// Whether the row `row` of `align` loads its subject's Bioseq: the rule of the rows as they
    /// are written (`RowPlan::looks_up_subject` with `fetches`).
    fn loads_subject(
        &self,
        row: &PlannedRow,
        align: &ReadAlign<'_>,
        subjects: &Subjects<'_>,
    ) -> bool {
        let at = row.subject as usize;
        let ctx = row_context(
            self.spec,
            self.blastn,
            self.codes,
            self.lookups.entry(self.scope.queries, row.query as usize),
            subjects.facts[at],
            &subjects.sources[at],
        );
        let fetch = self.fetches[usize::from(align.variant() == "std")];
        row_scores(align, self.spec)
            .and_then(|scores| row_plan(align, scores, &ctx))
            .is_ok_and(|planned| planned.looks_up_subject(self.spec, fetch))
    }

    /// The load of the query `at` (`QueryLookups::entry`) into `loads`, where it is a database
    /// sequence.
    fn add_query(&self, loads: &mut RowLoads, at: usize) {
        if loads.seen.insert((true, at)) {
            let query = self.lookups.entry(self.scope.queries, at);
            if let Some((ordinal, subject)) = query.database_sequence() {
                loads.add(ordinal, subject);
            }
        }
    }

    /// The loads of the row `row` of `align` into `loads`: its query's and its subject's.
    fn add_row(
        &self,
        loads: &mut RowLoads,
        row: &PlannedRow,
        align: &ReadAlign<'_>,
        subjects: &Subjects<'_>,
    ) {
        if self.loads_query(row.caught, align) {
            self.add_query(loads, row.query as usize);
        }
        let at = row.subject as usize;
        if let SubjectSource::Database {
            ordinal,
            header: ReportedHeader::Parsed(subject),
            ..
        } = &subjects.sources[at]
        {
            if !loads.seen.contains(&(false, at)) && self.loads_subject(row, align, subjects) {
                loads.seen.insert((false, at));
                loads.add(*ordinal, subject);
            }
        }
    }

    // NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:312-319,379-387
    // NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/cached_sequence.cpp:98-110
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:776-898
    // NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:2945-2953
    /// The ordinal id of the sequence that NCBI's loader holds for the subject id of `thrown`, whose
    /// lookup in the database throws, at the row of `align` and the query `query`: one that a
    /// block, a row before it (`before`: the plans of the blocks before, and this block's so far)
    /// or this row's own query before its subject loaded. `None` for a row that reads its subject's
    /// length first (`slen` without the subject block): NCBI's `GetSequenceLength` asks the ids
    /// that the scope resolved before, then the database, not the loader's map. Refused as
    /// `RowLoads::holder` says.
    #[cold]
    fn registered_before<'a>(
        &self,
        subjects: &Subjects<'_>,
        thrown: &ParsedSubject,
        (query, align): (usize, &ReadAlign<'_>),
        (plans, block): (&[QueryPlan<'a>], &QueryPlan<'a>),
    ) -> Result<Option<u32>> {
        let subject_block = self.spec.reads_subject_bioseq();
        if !subject_block && self.spec.has(TabularField::SubjectLength) {
            return Ok(None);
        }
        let mut loads = self.loads.borrow_mut();
        let loads = &mut *loads;
        for &at in &self.lookups.blocks[loads.blocks..] {
            self.add_query(loads, at);
        }
        loads.blocks = self.lookups.blocks.len();
        for plan in plans[loads.plans..].iter().chain([block]) {
            for (row, align) in plan.rows.iter().zip(&plan.aligns).skip(loads.rows) {
                self.add_row(loads, row, align, subjects);
            }
            loads.rows = 0;
        }
        (loads.plans, loads.rows) = (plans.len(), block.rows.len());
        if (self.spec.has_any(&QUERY_FIELDS) || !subject_block) && self.loads_query(false, align) {
            self.add_query(loads, query);
        }
        let Some(key) = FoundKey::of(thrown.alignment_id()) else {
            return Ok(None);
        };
        loads
            .holder(&key)
            .map_err(|what| refused_in(self.inputs.formats(), what))
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:749-1096
    // NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnvec.cpp:893-904
    /// The reads of the row of `align` in `SetFields`' order: its scores, its query (`GetSeq_id`
    /// of row 0, among the request's queries), its subject (row 1, `Subjects::index_by` with the
    /// loads `before` it, `registered_before`), the
    /// coverage and Dense-seg that it reads (`row_plan`; a Std-seg's Dense-seg is made after its
    /// subject's values are read; `RowPlan::counts_stop`, the exception of discontinuous segments
    /// or a Std-seg's conversion that throws or whose form LOSAT refuses, is raised after the
    /// lengths), and where it reads letters (`reads_letters`) the reads of its
    /// query and of a subject that is a Bioseq of the request (`row_reads`: each row's vector,
    /// `RowVector`, whose throw is NCBI's at the row; a database subject's letters, and a query
    /// location's, are read at the row), each row's translation after its reads
    /// (`RowPlan::translation_stop`). The row's query and subject index.
    fn row<'a>(
        &mut self,
        align: &ReadAlign<'_>,
        before: (&[QueryPlan<'a>], &QueryPlan<'a>),
        subjects: &mut Subjects<'p>,
    ) -> Result<PlannedRow, RowEnd> {
        let scores = row_scores(align, self.spec).map_err(end_of)?;
        let query_id = align
            .seq_id(0)
            .map_err(|stop| end_of(ReadStop::Stop(stop)))?;
        let q_idx = self
            .scope
            .row_query(query_id, &mut self.lookups, &self.inputs.scope(), subjects)
            .map_err(RowEnd::Refusal)?;
        let id = align
            .seq_id(1)
            .map_err(|stop| end_of(ReadStop::Stop(stop)))?;
        // Without a database, a subject of which the row shows nothing is taken without its Bioseq.
        let translated = align.variant() == "std";
        let unshown =
            self.inputs.database.is_none() && self.spec.shows_no_subject(self.blastn, translated);
        let asked = if unshown { Asked::Unshown } else { Asked::Read };
        let s_idx = subjects
            .index_by(self.inputs, self.scope, id, asked, |subjects, thrown| {
                self.registered_before(subjects, thrown, (q_idx, align), before)
            })
            .map_err(RowEnd::Refusal)?;
        // `GetBioseqLength` of the query and of the subject where a sequence map gives it: the
        // query block's (a catch there is LOSAT's refusal), the subject block's (its catch ends
        // the row's fields), then `qlen`'s and `slen`'s own reads where those blocks did not set
        // them, outside any `try` (NCBI's exception at the row).
        let spec = self.spec;
        let query = self.lookups.entry(self.scope.queries, q_idx);
        // A query location's database sequence has no sequence map of the request.
        let [query_key, subject_key] = row_keys((q_idx, query), &subjects.sources[s_idx]);
        let query_block = spec.has_any(&QUERY_FIELDS);
        let subject_block = spec.reads_subject_bioseq();
        // A subject that no Bioseq holds: an empty Bioseq handle (`FailedLookup::empty_handle`).
        let no_bioseq = matches!(subjects.sources[s_idx], SubjectSource::NoBioseq(_));
        let made = &self.made;
        let scope = self.scope;
        let read_length = |key: BioseqKey| match made.map_length(key, key.bioseq(scope)) {
            None => Ok(None),
            Some(Ok(length)) => Ok(Some(length)),
            Some(Err(error)) => Err(length_end(error, key, s_idx)),
        };
        if query_block
            && query_key
                .is_some_and(|key| matches!(made.map_length(key, key.bioseq(scope)), Some(Err(_))))
        {
            return Err(RowEnd::Refusal(refused(
                "a query Bioseq declaring 4294967295 letters whose sequence map (made by the \
                 prefetch of a self-hit) throws at its length in a row's query block, where \
                 NCBI BLAST+'s catch shows the Seq-align's query id",
            )));
        }
        let length_throws = subject_block && self.length_throws.get(s_idx) == Some(&true);
        let mut row = PlannedRow {
            query: q_idx as u32,
            subject: s_idx as u32,
            query_length: None,
            subject_length: None,
            frame_lengths: [None, None],
            length_throws,
            caught: length_throws || (no_bioseq && subject_block),
        };
        if let (true, Some(key)) = (query_block, query_key) {
            row.query_length = read_length(key)?;
        }
        let mut ctx = row_context(
            self.spec,
            self.blastn,
            self.codes,
            query,
            subjects.facts[s_idx],
            &subjects.sources[s_idx],
        );
        if let Some(length) = row.query_length {
            ctx.query_length = i64::from(length);
        }
        let at_row = |error| {
            RowEnd::Ncbi(NcbiStop {
                error,
                subject: Some(s_idx),
            })
        };
        let mut plan = row_plan(align, scores, &ctx).map_err(|stop| match end_of(stop) {
            End::Ncbi(error) if translated => at_row(error),
            other => other.into(),
        })?;
        // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:833-882
        // The subject block's catch ends the row (`return -1`) where its load throws, and where
        // its Bioseq handle is empty (`SetSubjectId` of the handle throws).
        if row.caught {
            return Ok(row);
        }
        if subject_block {
            if let Some(key) = subject_key {
                row.subject_length = read_length(key)?;
            }
        }
        let declared_zero = |key: BioseqKey| key.bioseq(self.scope).length() == Some(0);
        if let Some(key) = query_key {
            if spec.has(TabularField::QueryLength)
                && (!query_block || row.query_length.map_or(declared_zero(key), |l| l == 0))
            {
                row.query_length = read_length(key)?;
            }
        }
        // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:891-898
        // `slen` without the subject block asks for the length by the row's id (`text_length`),
        // for a held subject where neither the prefetch nor the letters made its Bioseq handle.
        let no_handle = scope.own_finds.at_reads && !reads_letters(spec, self.blastn);
        if (no_bioseq || no_handle) && spec.light_length() {
            if let Some(length) = subjects
                .text_length(self.inputs, self.scope, s_idx, id)
                .map_err(RowEnd::Refusal)?
            {
                row.subject_length = u32::try_from(length).ok();
            }
        }
        // Such a subject whose lookup in the database throws on the id: each load of it throws
        // that exception (`SubjectSource::load_throws`), at each read of the subject below
        // (`thrown_end`). Only a subject that no Bioseq holds is asked.
        let thrown = if no_bioseq {
            subjects.sources[s_idx].load_throws()
        } else {
            None
        };
        if let Some(key) = subject_key {
            if spec.has(TabularField::SubjectLength)
                && (!subject_block || row.subject_length.map_or(declared_zero(key), |l| l == 0))
            {
                row.subject_length = read_length(key)?;
            }
        }
        // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:891-898
        // `slen` of a row without the subject block (a row with it has left above):
        // `sequence::GetLength` by the Seq-align id loads the subject, outside any `catch`. The
        // fields are read only for such a subject: a row of any other subject pays one test.
        if let Some(exception) = thrown {
            if spec.has(TabularField::SubjectLength) {
                return Err(thrown_end(exception, s_idx));
            }
        }
        // Where the counts' block opens, before `CAlnVec` reads the query row's letters: a
        // Std-seg's conversion throws or LOSAT refuses its form (`tabular.cpp:913-921`), or
        // `GetDenseg` of discontinuous segments throws (`tabular.cpp:932-933`).
        if let Some(stop) = plan.counts_stop.take() {
            return Err(match end_of(stop) {
                End::Ncbi(error) => at_row(error),
                other => other.into(),
            });
        }
        // NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnmap.cpp:716-754
        // A read of a row without letters (`RowPlan::gaps_only_read`) throws `CAlnMap`'s
        // exception: the lengths' and row 0's letters' before any letter, row 1's letters' after
        // row 0's letters and their translation, the rows' ends' after the letters.
        let gaps_only = plan.gaps_only_read(&ctx);
        let gaps_only_at = |at: CountsRead| {
            gaps_only
                .filter(|read| read.at == at)
                .map(|read| at_row(crate::cli::NativeError::exception(&read.exception()).into()))
        };
        if let Some(end) = gaps_only_at(CountsRead::BeforeLetters) {
            return Err(end);
        }
        // NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnvec.cpp:86-103
        // `CAlnVec` reads the query row's letters first: a query that the scope does not give
        // throws there, unless the row has left at the query block's catch (`RowPlan::leaves`).
        if !query.found() && !plan.leaves && reads_letters(spec, self.blastn) {
            let exception = crate::report::tabular::unresolved_row(query_id);
            return Err(at_row(
                crate::cli::NativeError::exception(&exception).into(),
            ));
        }
        if reads_letters(spec, self.blastn) {
            // A query location's letters are its database sequence's, read at the row.
            let keys = [query_key, subject_key];
            self.maps.set(self.scope, keys);
            let scope = self.scope;
            let mut vectors = RowVectors::new(&self.maps, keys);
            // The rows before the one whose reads end the row read whole (each is translated).
            let mut reached = 0;
            let read = row_reads(&plan, &ctx, &mut self.buffers, |row, plus, from, to| {
                reached = row;
                vectors.read(scope, row, plus, from, to).map_err(|end| {
                    let (error, key) = *end;
                    LetterError::Read(error, key)
                })
            });
            // `CAlnVec`'s vector of a row makes its Bioseq's sequence map.
            for key in vectors.made() {
                self.made.make(key);
            }
            // `GetWholeAlnSeqString` translates each row after its letters (row 0, then row 1),
            // reading the sequence map's length where the map has been made.
            let translated_rows = if read.is_ok() { 2 } else { reached };
            for row in 0..translated_rows {
                if row == 1 {
                    if let Some(end) = gaps_only_at(CountsRead::SubjectLetters) {
                        return Err(end);
                    }
                }
                // NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnvec.cpp:86-103
                // The subject row of a subject that no Bioseq holds throws at its Bioseq handle
                // (`CAlnVec::GetBioseqHandle`), after the query row's letters and translation,
                // where the counts' block opens: the row writer's rule
                // (`TabularSpec::empty_handle_reads_letters`; `nident` alone opens it only with
                // identities, and a row that ends at the query block's `catch` never). The
                // scope's `GetBioseqHandle` there loads a subject whose load throws, which throws
                // its exception instead (`thrown_end`).
                if row == 1
                    && no_bioseq
                    && spec.empty_handle_reads_letters(self.blastn, plan.identities(), plan.leaves)
                {
                    if let Some(exception) = thrown {
                        return Err(thrown_end(exception, s_idx));
                    }
                    let exception = crate::report::tabular::unresolved_row(id);
                    return Err(at_row(
                        crate::cli::NativeError::exception(&exception).into(),
                    ));
                }
                if let Some(Ok(length)) =
                    keys[row].and_then(|key| self.made.map_length(key, key.bioseq(self.scope)))
                {
                    if row == 0 {
                        ctx.query_length = i64::from(length);
                    } else {
                        ctx.subject_length = i64::from(length);
                    }
                }
                match plan.translation_stop(&ctx, row) {
                    Ok(None) => {}
                    Ok(Some(exception)) => {
                        return Err(at_row(
                            crate::cli::NativeError::exception(&exception).into(),
                        ))
                    }
                    Err(stop) => return Err(end_of(stop).into()),
                }
            }
            match read {
                Ok(()) => {}
                Err(LetterError::Stop(stop)) => return Err(end_of(stop).into()),
                Err(LetterError::Read(error, key)) => return Err(length_end(error, key, s_idx)),
            }
        }
        if let Some(end) = gaps_only_at(CountsRead::Ends) {
            return Err(end);
        }
        // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:1071-1085
        // NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:1233-1245
        // `GetFrame` of a translated alignment reads `GetBioseqLength` of each row on the minus
        // strand, after `GetWholeAlnSeqString` may have made its sequence map. Its handle,
        // `GetBioseqHandle` by the row's Seq-align id, is read on either strand: the subject frame
        // of a subject whose load throws throws there (`thrown_end`).
        if let Some(strands) = plan.translated_strands() {
            let need = [
                spec.has_any(&[TabularField::QueryFrame, TabularField::Frames]),
                spec.has_any(&[TabularField::SubjectFrame, TabularField::Frames]),
            ];
            for (i, key) in [query_key, subject_key].into_iter().enumerate() {
                if i == 1 && need[i] {
                    if let Some(exception) = thrown {
                        return Err(thrown_end(exception, s_idx));
                    }
                }
                if need[i] && strands[i] == Strand::Minus {
                    // `GetBioseqLength` of the null Bioseq handle of a query that the scope does
                    // not give.
                    if i == 0 && !query.found() {
                        return Err(RowEnd::Refusal(Refusal::Undecided(UNRESOLVED_FRAME).into()));
                    }
                    if let Some(key) = key {
                        row.frame_lengths[i] =
                            match self.made.map_length(key, key.bioseq(self.scope)) {
                                None => None,
                                Some(Ok(length)) => Some(length),
                                Some(Err(error)) => return Err(length_end(error, key, s_idx)),
                            };
                    }
                }
            }
        }
        Ok(row)
    }
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:506-529
/// How a read of the subject `s_idx`, whose load throws `exception` (`SubjectSource::load_throws`),
/// outside the subject block's `try` ends the object at its row: the exception leaves `SetFields`
/// and the formatting loop, whose `catch` of a serial exception (the `CInvalidChoiceSelection` of a
/// string tag) ends the run as an invalid archive (`archive::stop_error`), after the rows before it
/// (probe of line DBID pig-bf-throws, `blastdb-ids-20261021/R/ad131/pigb/f5/p1`).
#[cold]
fn thrown_end(exception: &crate::ncbi_exception::NcbiException, s_idx: usize) -> RowEnd {
    RowEnd::Ncbi(NcbiStop {
        error: super::archive::stop_error(Stop::Exception(exception.clone())),
        subject: Some(s_idx),
    })
}

/// How a read of the Bioseq `key` (its letters or its length) ends the object at a row of the
/// subject `s_idx`: NCBI's exception there, after the subject's values (`NcbiStop`), or LOSAT's
/// refusal.
fn length_end(error: RenderError, key: BioseqKey, s_idx: usize) -> RowEnd {
    match letter_end(error, key.what()) {
        LetterEnd::Exception(exception) => RowEnd::Ncbi(NcbiStop {
            error: crate::cli::NativeError::exception(&exception).into(),
            subject: Some(s_idx),
        }),
        LetterEnd::Refusal(error) => RowEnd::Refusal(error),
    }
}

/// What the row of the query `query` and a subject of `facts` (`Subjects::facts`) and of source
/// `subject` reads besides its Seq-align (`RowContext`).
fn row_context<'s>(
    spec: &'s TabularSpec,
    blastn: bool,
    codes: &'s GeneticCodes,
    query: &QueryEntry<'_>,
    (subject_nucleotide, subject_length): (bool, i64),
    subject: &SubjectSource,
) -> RowContext<'s> {
    RowContext {
        spec,
        no_fetch: blastn,
        query_length: query.length,
        subject_length,
        nucleotide: [query.nucleotide, subject_nucleotide],
        codes,
        query_found: query.found(),
        subject_found: !matches!(subject, SubjectSource::NoBioseq(_)),
    }
}

/// How the read of a row's letters ends the run: NCBI's exception (`CSeqVector_CI`'s, as
/// `report::tabular::query_sequence_end`), or LOSAT's refusal.
pub(super) enum LetterEnd {
    Exception(crate::ncbi_exception::NcbiException),
    Refusal(anyhow::Error),
}

/// The end of the run at a row whose letters do not read: the rows before it (`before`) are
/// written and flushed, then NCBI's exception (exit status 255); a refusal writes nothing.
fn end_at_row(sink: &mut dyn ReportSink, before: &[u8], end: LetterEnd) -> anyhow::Error {
    match end {
        LetterEnd::Exception(exception) => {
            if let Err(error) = sink.write(before).and_then(|()| sink.flush()) {
                return error;
            }
            crate::cli::NativeError::exception(&exception).into()
        }
        LetterEnd::Refusal(error) => error,
    }
}

/// A Bioseq of the request that a row reads: a query's or a `-subject` Bioseq.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum BioseqKey {
    Query(usize),
    Subject(usize),
}

impl BioseqKey {
    /// The Bioseq of the subject `source`, none for a database sequence.
    pub(super) fn of_subject(source: &SubjectSource) -> Option<Self> {
        match *source {
            SubjectSource::Database { .. } | SubjectSource::NoBioseq(_) => None,
            SubjectSource::Bioseq(at) => Some(BioseqKey::Subject(at)),
            SubjectSource::Query(at) => Some(BioseqKey::Query(at)),
        }
    }

    pub(super) fn bioseq<'r>(self, scope: &ScopeBioseqs<'_, 'r>) -> Bioseq<'r> {
        match self {
            BioseqKey::Query(at) => scope.queries[at].bioseq().expect("a query Bioseq"),
            BioseqKey::Subject(at) => scope.subjects[at],
        }
    }

    /// The Bioseq's name in a refusal.
    pub(super) fn what(self) -> &'static str {
        match self {
            BioseqKey::Query(_) => "a query Bioseq",
            BioseqKey::Subject(_) => "a -subject Bioseq",
        }
    }
}

/// The sequence maps of the Bioseqs of a row's query and subject (`SeqMap::of`, one Bioseq at a
/// time for each), or none where the map's constructor ends the run (at the row's first read of
/// it, `BioseqMaps::error`).
#[derive(Default)]
struct BioseqMaps<'r> {
    rows: [Option<(BioseqKey, Option<SeqMap<'r>>)>; 2],
}

impl<'r> BioseqMaps<'r> {
    /// The maps of the row's query and subject Bioseq (`keys`; none for a database subject), each
    /// made where the current one is another Bioseq's.
    fn set(&mut self, scope: &ScopeBioseqs<'_, 'r>, keys: [Option<BioseqKey>; 2]) {
        for (slot, key) in self.rows.iter_mut().zip(keys) {
            let Some(key) = key else {
                continue;
            };
            if slot.as_ref().is_none_or(|(at, _)| *at != key) {
                *slot = Some((key, SeqMap::of(key.bioseq(scope)).ok()));
            }
        }
    }

    /// The map of row `row` (0 the query, 1 the subject) after `set`.
    fn map(&self, row: usize) -> Option<&SeqMap<'r>> {
        self.rows[row].as_ref().and_then(|(_, map)| map.as_ref())
    }

    /// The end of the constructor of the map of row `row` (`map` is none).
    fn error(&self, row: usize, scope: &ScopeBioseqs<'_, 'r>) -> RenderError {
        let (key, _) = self.rows[row].as_ref().expect("a map set");
        match SeqMap::of(key.bioseq(scope)) {
            Err(error) => error,
            Ok(_) => unreachable!("a map whose constructor ended the run"),
        }
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnvec.cpp:109-140 (`x_GetSeqVector`)
/// The vectors of the rows of one alignment (`CAlnVec`, made for each row it reads) of a query and
/// a subject Bioseq of the request (`keys`; none for a database subject or a query location, whose
/// letters are read with the row's), each made at its row's first read from the Bioseq's sequence
/// map (`BioseqMaps`): the reads `GetSeqString` makes of each (`RowVector::read`), whose throw (of
/// the map's constructor or of the read) is NCBI's exception at the row. One owner of these reads
/// for the tabular formats' pre-pass (`PrePass::row`) and the structured formats' HSPs
/// (`LetterCache::read_rows`).
struct RowVectors<'m, 'r> {
    maps: &'m BioseqMaps<'r>,
    keys: [Option<BioseqKey>; 2],
    vectors: [Option<RowVector<'m, 'r>>; 2],
}

impl<'m, 'r> RowVectors<'m, 'r> {
    /// The vectors of the rows whose Bioseqs are `keys`, unmade, after `maps.set(.., keys)`.
    fn new(maps: &'m BioseqMaps<'r>, keys: [Option<BioseqKey>; 2]) -> Self {
        RowVectors {
            maps,
            keys,
            vectors: [None, None],
        }
    }

    /// `GetSeqString` of row `row` (0 the query, 1 the subject; on the plus strand where `plus`)
    /// from `from` to `to`; none for a row of no Bioseq of the request. The end of the read, with
    /// the row's Bioseq (boxed: the end is rare, and the pair is large).
    fn read(
        &mut self,
        scope: &ScopeBioseqs<'_, 'r>,
        row: usize,
        plus: bool,
        from: u64,
        to: u64,
    ) -> std::result::Result<(), Box<(RenderError, BioseqKey)>> {
        let Some(key) = self.keys[row] else {
            return Ok(());
        };
        let vector = match &mut self.vectors[row] {
            Some(vector) => vector,
            vector @ None => match self.maps.map(row) {
                Some(map) => vector.insert(RowVector::new(map, plus)),
                None => return Err(Box::new((self.maps.error(row, scope), key))),
            },
        };
        read_seq_pos(vector, from, to).map_err(|error| Box::new((error, key)))
    }

    /// The Bioseqs whose vector a read made (each makes its Bioseq's sequence map).
    fn made(&self) -> impl Iterator<Item = BioseqKey> + '_ {
        self.vectors
            .iter()
            .zip(self.keys)
            .filter_map(|(vector, key)| vector.as_ref().and(key))
    }
}

/// `GetSeqString` of `vector` from `from` to `to`, the alignment's positions (`AlnMap`'s), which
/// `CSeqVector` reads in `TSeqPos`: a vector is made only for a Bioseq of the request
/// (`BioseqKey`; a database subject has none), whose `Uint4` length its positions fit, and the -1
/// sentinel narrows to NCBI's 4294967295. The one narrowing of the reads of `RowVectors` and of
/// `LetterCache::display_end`.
fn read_seq_pos(
    vector: &mut RowVector<'_, '_>,
    from: u64,
    to: u64,
) -> std::result::Result<(), RenderError> {
    vector.read(from as u32, to as u32)
}

// NCBI reference (598d8ae6): c++/src/objmgr/bioseq_info.cpp:676-685, 704-712
/// Which Bioseqs of the request (`BioseqKey`) have their sequence map made in NCBI's scope
/// (`CBioseq_Info::m_SeqMap`): the prefetch makes some (`prefetch_maps`), the vector of each row's
/// `CAlnVec` makes its Bioseq's. `GetBioseqLength` is the declared length, but where the map is
/// made the map's `GetLength` (`map_length`), which differs only for a Bioseq that declares
/// 4294967295 letters (`SeqMap::length`: it resolves the segments, and throws at one of
/// 4294967295 letters; probes L1 of agent E3L and t_dlen, t_huge* of agent E3, 2026-11-27).
/// One owner for the tabular formats' rows and the structured formats' `Hit` lengths.
pub(super) struct MadeMaps {
    queries: Vec<bool>,
    subjects: Vec<bool>,
}

impl MadeMaps {
    /// No map made, of `queries` query and `subjects` -subject Bioseqs.
    pub(super) fn new(queries: usize, subjects: usize) -> Self {
        MadeMaps {
            queries: vec![false; queries],
            subjects: vec![false; subjects],
        }
    }

    fn slot(&mut self, key: BioseqKey) -> &mut bool {
        match key {
            BioseqKey::Query(at) => &mut self.queries[at],
            BioseqKey::Subject(at) => &mut self.subjects[at],
        }
    }

    /// The map of `key` made.
    pub(super) fn make(&mut self, key: BioseqKey) {
        *self.slot(key) = true;
    }

    /// `GetBioseqLength` of the Bioseq `key` (`bioseq`) where its made map gives it (a Bioseq
    /// that declares 4294967295 letters): the segments' end, or the map's throw; `None`: the
    /// declared length.
    pub(super) fn map_length(
        &self,
        key: BioseqKey,
        bioseq: Bioseq<'_>,
    ) -> Option<std::result::Result<u32, RenderError>> {
        let made = match key {
            BioseqKey::Query(at) => self.queries[at],
            BioseqKey::Subject(at) => self.subjects[at],
        };
        (made && bioseq.length() == Some(i64::from(u32::MAX)))
            .then(|| SeqMap::of(bioseq).and_then(|map| map.length()))
    }

    /// By subject index of `sources`: whether a row's subject block throws at the subject's
    /// length (`GetBioseqLength` of a map that the prefetch made: a map made by a row's read
    /// throws at that read first, which ends the object).
    fn length_throws(&self, sources: &[SubjectSource], scope: &ScopeBioseqs<'_, '_>) -> Vec<bool> {
        sources
            .iter()
            .map(|source| {
                BioseqKey::of_subject(source).is_some_and(|key| {
                    matches!(self.map_length(key, key.bioseq(scope)), Some(Err(_)))
                })
            })
            .collect()
    }
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:725-760
/// Whether `BlastFormatter_PreFetchSequenceData` reads the object's Seq-aligns (`s_PreFetchSeqs`):
/// unless `PRE_FETCH_SEQS_LIMIT` (`limit`, `None` unset) is 0 or below the count of the
/// Seq-aligns of `sets` (`INT_MAX` always loads). Kept in `scope` for its lookups
/// (`OwnHandleFinds::at_reads`), so asked before the first of them.
pub(super) fn prefetches(
    scope: &mut ScopeBioseqs<'_, '_>,
    limit: Option<i32>,
    sets: &[std::ops::Range<usize>],
) -> bool {
    let seq_aligns: usize = sets.iter().map(|set| set.len()).sum();
    let prefetches = match limit {
        None | Some(i32::MAX) => true,
        Some(0) => false,
        Some(limit) => i64::try_from(seq_aligns).unwrap_or(i64::MAX) <= i64::from(limit),
    };
    scope.own_finds.at_reads = !prefetches;
    prefetches
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:658-690, 760-786
// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_aux.cpp:1110-1137
// NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:3320-3330
// NCBI reference (598d8ae6): c++/include/objmgr/tse_handle.hpp:452-456
/// The prefetch of an object that `prefetches` reads (the one owner for the tabular, pairwise and
/// structured reports): the ids and ranges of every Seq-align as the archive holds it
/// (`prefetch_reads`), then `LoadSequencesToScope`: `GetBioseqHandles` of every id, then a delta
/// that takes the length of each subject of a range flipped for a minus query row over a plus
/// subject row, where the null handle of an id that no Bioseq holds throws (`GetBioseqLength`),
/// before any map. One of NCBI's exceptions ends the prefetch and NCBI posts its warning
/// (`PrefetchRun::threw`): without a database before any load, for an id that no Bioseq of the
/// object holds (`ScopeBioseqs::holds_none`; the rows load their subjects); with one after the
/// loads, for an id of a subject that no Bioseq holds (`SubjectSource::NoBioseq`), whose ids the
/// database's lookups did not find, and at the load of a subject whose lookup throws
/// (`SubjectSource::load_throws`, `Subjects::prefetch`). Otherwise the subjects of the Seq-aligns
/// are taken by `Subjects::prefetch` in the order of NCBI's loads (an unheld id has none) and,
/// where `made` is given, the sequence maps are made (`prefetch_maps`). Refusals name the run's
/// formats (`ObjectInputs::formats`).
///
/// Without a database an id that no Bioseq holds and that NCBI asks its servers for (not
/// `asks_no_server`) ends NCBI's prefetch in its lookups, after the loads of the Bioseqs of all
/// ids (of a piece of them, `pass_pieces`) but before the scope keeps an answer of them: the report
/// then looks each subject up at its reads, in their order. Where that order can decide which
/// Bioseq an id finds (`ScopeBioseqs::reads_decide`) and the report shows the subject (`shown`),
/// the object is refused.
pub(super) fn prefetch_object<'db, 'r>(
    sets: &[std::ops::Range<usize>],
    alignments: &[V<'_>],
    subjects: &mut Subjects<'db>,
    inputs: &ObjectInputs<'db>,
    scope: &ScopeBioseqs<'_, 'r>,
    made: Option<&mut MadeMaps>,
    shown: Shown,
) -> Result<PrefetchRun> {
    let formats = inputs.formats();
    let Some(mut ids) = prefetch_reads(sets, alignments, formats)? else {
        return Ok(PrefetchRun::THREW);
    };
    if inputs.database.is_some() {
        take_asked_ids(&mut ids);
    }
    // `s_ExtractSeqidsAndRanges` makes the handles of the ids that it asks before the
    // lookups (line RG-F3 item WKF, probe B7L: a later row's id blocks an earlier row's lookup).
    scope.note_handles(ids.iter().copied());
    let aligns = || {
        sets.iter()
            .flat_map(|set| iter_set(&alignments[set.clone()], false))
    };
    let flipped = |align: &ReadAlign<'_>| prefetch_flipped(align, formats);
    let mut answers = Answers::Every;
    // Without a database the null handles throw before any load; with one every id is looked up
    // and loaded first (an id of `SubjectSource::NoBioseq` has no load), and the null handle of
    // such a subject throws after the loads.
    if inputs.database.is_none() {
        let asks_servers = Cell::new(false);
        let unheld = |id: &ParsedSeqId| -> Result<bool> {
            let unheld = scope.holds_none(id, formats)?;
            if unheld && !asks_no_server(id) {
                asks_servers.set(true);
            }
            Ok(unheld)
        };
        let held = keep_held(&mut ids, aligns(), unheld, flipped)?;
        if shown == Shown::Subject {
            // Every lookup comes before the first length: also those after the flipped range.
            let asks = |id: &ParsedSeqId| {
                !asks_no_server(id) && matches!(scope.holds_none(id, formats), Ok(true))
            };
            let asks_servers = asks_servers.get() || (!held && ids.iter().any(|&id| asks(id)));
            // Read again, as `keep_held` drops ids: where LOSAT does not know the pieces, several.
            let in_pieces = asks_servers
                && prefetch_reads(sets, alignments, formats)?
                    .and_then(|ids| pass_pieces(&ids))
                    .is_none_or(|pieces| pieces.iter().any(|&piece| piece != 0));
            if asks_servers && scope.reads_decide(&ids, in_pieces) {
                return Err(refused_in(
                    formats,
                    "a subject id that finds several -subject Bioseqs, next to one that names none",
                ));
            }
            if in_pieces {
                answers = Answers::Unknown;
            } else if asks_servers {
                answers = Answers::NoneKept;
            } else if !held {
                answers = subjects.note_unread_finds(inputs, scope, &ids);
            }
        }
        if !held {
            return Ok(PrefetchRun {
                answers,
                ..PrefetchRun::THREW
            });
        }
    }
    let (finds_none, throws) = subjects.prefetch(inputs, scope, &ids)?;
    // A load that throws ends the loads and the prefetch there: no length is taken and no map
    // is made. Which database sequences it loaded before the throw is not known
    // (`Subjects::prefetch`): the report's own reads note those that it shows.
    if throws {
        let oids = subjects.sources.iter().filter_map(|source| match source {
            SubjectSource::Database { oid, .. } => Some(*oid),
            _ => None,
        });
        inputs.loaders.note_loads_unsure(oids, Unsure::Prefetch);
        // The scope keeps no answer of lookups that throw (`Answers::NoneKept`).
        return Ok(PrefetchRun {
            loaded: true,
            ..PrefetchRun::THREW
        });
    }
    // Its loads read the database sequences among the subjects they took.
    inputs
        .loaders
        .note_subjects_read(&subjects.sources, SubjectRead::Loads);
    if finds_none
        && !keep_held(
            &mut ids,
            aligns(),
            |id| Ok(subjects.finds_no_bioseq(id)),
            flipped,
        )?
    {
        // The loads ran; no map is made.
        return Ok(PrefetchRun {
            loaded: true,
            threw: true,
            answers,
        });
    }
    if let Some(made) = made {
        prefetch_maps(sets, alignments, subjects, inputs, scope, made)?;
    }
    Ok(PrefetchRun {
        loaded: true,
        threw: false,
        answers,
    })
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:666-697
/// Replaces each of `ids` (the subject id of every Seq-align, in their order) by the id that the
/// prefetch asks for it: `s_ExtractSeqidsAndRanges` keeps the ids in a map ordered by
/// `CSeq_id::CompareOrdered`, whose key is the first id met of those that compare equal
/// (`ordered_key`: `gb|A.1|` and `gb|A.1|NAME`). Another id of that key is looked up where the
/// report reads it, in a scope that holds the key's Bioseq (`Subjects::index_of`).
fn take_asked_ids(ids: &mut [&ParsedSeqId]) {
    let mut asked: FxHashMap<&ParsedSeqId, &ParsedSeqId> = FxHashMap::default();
    let mut first: FxHashMap<Vec<u8>, &ParsedSeqId> = FxHashMap::default();
    let mut last: Option<(&ParsedSeqId, &ParsedSeqId)> = None;
    for id in ids {
        let key = match last {
            Some((before, key)) if before == *id => key,
            _ => *asked
                .entry(*id)
                .or_insert_with(|| *first.entry(ordered_key(id)).or_insert(*id)),
        };
        last = Some((*id, key));
        *id = key;
    }
}

/// What the prefetch of an object did (`prefetch_object`; the default: it does not run).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub(super) struct PrefetchRun {
    /// Its loads ran (`GetBioseqHandles`): the subjects are taken in their order
    /// (`Subjects::prefetch`), and the first look-up's lines and the loads' texts are its own.
    pub(super) loaded: bool,
    /// One of NCBI's exceptions ended it: NCBI posts its warning `Error pre-fetching sequence
    /// data` (`prefetch_warning_of`), after the texts of its loads.
    pub(super) threw: bool,
    pub(super) answers: Answers,
}

// NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:3288-3368
/// The answers of the prefetch's lookups that NCBI's scope keeps for the report
/// (`DisplayFinds::of`).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub(super) enum Answers {
    /// None: it does not run, or throws before or in its lookups (an id for NCBI's servers,
    /// `ncbi/d75_mh_0d3.out`).
    #[default]
    NoneKept,
    /// That of every id, also of a prefetch that throws after its lookups, at the length of a null
    /// handle (`Subjects::unread_finds`).
    Every,
    /// Not modelled: of the pieces before the one that throws, or of an id whose Bioseq LOSAT does
    /// not know.
    Unknown,
}

impl PrefetchRun {
    /// A prefetch that threw before its loads.
    const THREW: Self = Self {
        loaded: false,
        threw: true,
        answers: Answers::NoneKept,
    };
}

/// Keeps in `ids` (the subject id of each of `aligns`, in their order) the ids that NCBI's scope
/// holds (not `unheld`), in order; `false` at the first Seq-align of an unheld id whose range
/// NCBI flips (`flipped`: `GetBioseqLength` of a null handle throws), and the first error of
/// `unheld` (a refusal where the other handles of the run decide, `ScopeBioseqs::holds_none`) or
/// of `flipped`, as they come in the order of `aligns`.
fn keep_held<I: Copy, A>(
    ids: &mut Vec<I>,
    aligns: impl IntoIterator<Item = A>,
    unheld: impl Fn(I) -> Result<bool>,
    mut flipped: impl FnMut(&A) -> Result<bool>,
) -> Result<bool> {
    let mut kept = 0;
    for (at, align) in aligns.into_iter().enumerate() {
        let id = ids[at];
        if !unheld(id)? {
            ids[kept] = id;
            kept += 1;
        } else if flipped(&align)? {
            return Ok(false);
        }
    }
    ids.truncate(kept);
    Ok(true)
}

/// A Seq-align read's stop in the prefetch, a form LOSAT does not read refused in `formats`.
fn prefetch_read_stop(stop: ReadStop, formats: FormatsName) -> anyhow::Error {
    match stop {
        ReadStop::Stop(stop) => super::archive::stop_error(stop),
        ReadStop::Unsupported(what) => refused_in(formats, what),
    }
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:675-685
/// Whether `s_ExtractSeqidsAndRanges` flips the subject range of `align`: a minus query row over
/// a plus subject row (`GetSeqStrand`, `ReadAlign::row_strand`: a Std-seg Seq-align's of its
/// first Std-seg, that of the first sub-alignment of discontinuous segments, a Dense-seg's as the
/// tabular formats read it).
fn prefetch_flipped(align: &ReadAlign<'_>, formats: FormatsName) -> Result<bool> {
    let strand = |row| {
        align
            .row_strand(row)
            .map_err(|stop| prefetch_read_stop(stop, formats))
    };
    Ok(strand(0)? == Strand::Minus && strand(1)? == Strand::Plus)
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:658-690
// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_aux.cpp:1110-1153
/// A Seq-align of `prefetch_maps`: its subject id, the subject's index plus one (`None`: an id
/// that no Bioseq holds), its subject range (`from`, `to`) and whether the range is taken back
/// from the subject's length. The index is held one up, so that `Option` takes no tag of its own
/// and an entry keeps the 40 bytes of dev's 32-bit range with its 64-bit positions.
type PrefetchEntry<'s> = (&'s ParsedSeqId, Option<NonZeroUsize>, u64, u64, bool);

// NCBI reference (598d8ae6): c++/src/objmgr/seq_map.cpp:986-1117
/// The sequence maps that the prefetch makes (`LoadSequencesToScope`, where it reads every
/// Seq-align, `prefetch_reads`): a virtual delta of one interval per Seq-align
/// (`s_ExtractSeqidsAndRanges`: the subject's id and `GetSeqRange` of its row, a Std-seg's or
/// discontinuous segments' own, `ReadAlign::row_range`, by id in `CompareOrdered` order, each
/// id's in the order of the Seq-aligns; the range of a minus query row over a plus subject row
/// (`GetSeqStrand`, `ReadAlign::row_strand`) taken back from the subject's length,
/// `length - to_open` to `length - from + 1`), over which `CanResolveRange` makes the map of each subject that it
/// reaches, interval by interval, and stops at the first throw (its catch, no warning): a map
/// whose constructor throws, or an iteration of the interval that resolves a segment of
/// 4294967295 letters (`SeqMap::plus_range_throws`). The maps change no length but of a Bioseq
/// that declares 4294967295 letters (`MadeMaps::map_length`); without one nothing is read. The
/// interval of a Seq-align id that no Bioseq of an object without a database holds
/// (`ScopeBioseqs::holds_none`) ends the iteration there (`CSeqMap_CI` throws `Cannot resolve`,
/// seq_map_ci.cpp:398-404). Where one is, ranges that NCBI does not read as these intervals, and
/// Seq-ids that NCBI orders by their addresses, are refused, as a form that the run's formats
/// (`ObjectInputs::formats`) do not write.
// NCBI reference (598d8ae6): c++/src/objmgr/seq_map_ci.cpp:390-405
fn prefetch_maps<'db, 'r>(
    sets: &[std::ops::Range<usize>],
    alignments: &[V<'_>],
    subjects: &mut Subjects<'db>,
    inputs: &ObjectInputs<'db>,
    scope: &ScopeBioseqs<'_, 'r>,
    made: &mut MadeMaps,
) -> Result<()> {
    let formats = inputs.formats();
    let declares_huge = |bioseq: Bioseq<'_>| bioseq.length() == Some(i64::from(u32::MAX));
    if !scope
        .queries
        .iter()
        .any(|query| query.bioseq().is_some_and(declares_huge))
        && !scope.subjects.iter().copied().any(declares_huge)
    {
        return Ok(());
    }
    let unread = |what: &str| {
        refused_in(
            formats,
            &format!(
                "a Bioseq declaring 4294967295 letters with {what}, which NCBI BLAST+'s prefetch \
                 reads into its sequence maps"
            ),
        )
    };
    let read_stop = |stop: ReadStop| prefetch_read_stop(stop, formats);
    // By Seq-align (`PrefetchEntry`).
    let mut entries: Vec<PrefetchEntry<'_>> = Vec::new();
    for set in sets {
        for align in read_set(&alignments[set.clone()], false) {
            let id = seq_align_id(align.align_value(), 1).map_err(super::archive::stop_error)?;
            let (from, to) = if matches!(align.variant(), "std" | "disc") {
                // `prefetch_reads` read this range without NCBI's exceptions.
                let (from, to) = align.row_range(1).map_err(read_stop)?;
                if from > to {
                    return Err(unread("a Seq-align whose subject row's range is empty"));
                }
                (from, to)
            } else {
                let ds = align.dense_seg(false).map_err(read_stop)?;
                subject_range(&align, &ds).ok_or_else(|| {
                    unread("a Seq-align whose subject row's range is not one interval")
                })?
            };
            let flipped = prefetch_flipped(&align, formats)?;
            let slot = if inputs.database.is_none() && scope.holds_none(id, formats)? {
                None
            } else {
                Some(NonZeroUsize::MIN.saturating_add(subjects.index_of(inputs, scope, id)?))
            };
            entries.push((id, slot, from, to, flipped));
        }
    }
    let mut unordered = false;
    entries.sort_by(|a, b| {
        compare_ordered(a.0, b.0).unwrap_or_else(|| {
            unordered = true;
            std::cmp::Ordering::Equal
        })
    });
    if unordered {
        return Err(unread(
            "subject ids that NCBI BLAST+ orders by their addresses",
        ));
    }
    let mut intervals = Vec::with_capacity(entries.len());
    // The intervals up to the first of an id that no Bioseq holds, whose resolution throws.
    let mut resolved = None;
    let mut total = 0u64;
    for &(_, slot, from, to, flipped) in &entries {
        // (A flipped range of an id that no Bioseq holds ended the prefetch before any map,
        // `prefetch_object`.)
        let Some(s_idx) = slot.map(|slot| slot.get() - 1) else {
            resolved.get_or_insert(intervals.len());
            total += to - from + 1;
            continue;
        };
        let key = BioseqKey::of_subject(&subjects.sources[s_idx]);
        let (from, to) = match (flipped, key) {
            (false, _) => (from, to),
            (true, Some(key)) => {
                let length = match made.map_length(key, key.bioseq(scope)) {
                    None => key
                        .bioseq(scope)
                        .length()
                        .and_then(|l| u32::try_from(l).ok()),
                    Some(length) => length.ok(),
                };
                length
                    .map(u64::from)
                    .and_then(|length| {
                        Some((
                            length.checked_sub(to.checked_add(1)?)?,
                            (length - from).checked_add(1)?,
                        ))
                    })
                    .ok_or_else(|| {
                        unread("a minus query row over a plus subject row past its length")
                    })?
            }
            (true, None) => {
                return Err(unread(
                    "a minus query row over a plus row of a database subject",
                ))
            }
        };
        total += to - from + 1;
        // A database sequence's interval makes no map (`resolve_maps` passes it); a Bioseq's
        // positions are `TSeqPos` (its length is).
        if key.is_some() {
            let narrow = |position: u64| {
                u32::try_from(position)
                    .map_err(|_| unread("a Seq-align past position 2^32 - 1 of a Bioseq subject"))
            };
            intervals.push((key, narrow(from)?, narrow(to)?));
        }
    }
    if total >= u64::from(u32::MAX) {
        return Err(unread("subject ranges of 2^32 - 1 letters or more"));
    }
    let resolved = &intervals[..resolved.unwrap_or(intervals.len())];
    resolve_maps(resolved, &|key| key.bioseq(scope), made, formats)
}

/// `CanResolveRange` over the prefetch's intervals (`prefetch_maps`: the Bioseq of each, `None`
/// for a database sequence, and its first and last position): the map of each Bioseq reached
/// made, up to the first whose constructor throws or whose iteration of the interval resolves a
/// segment of 4294967295 letters. A map that LOSAT does not read is refused, as a form that the
/// formats `formats` do not write.
fn resolve_maps<'r>(
    intervals: &[(Option<BioseqKey>, u32, u32)],
    bioseq_of: &dyn Fn(BioseqKey) -> Bioseq<'r>,
    made: &mut MadeMaps,
    formats: FormatsName,
) -> Result<()> {
    let mut current: Option<(BioseqKey, Option<SeqMap<'r>>)> = None;
    for &(key, from, to) in intervals {
        // A database sequence's map resolves its ranges.
        let Some(key) = key else {
            continue;
        };
        if current.as_ref().is_none_or(|(at, _)| *at != key) {
            let map = match SeqMap::of(bioseq_of(key)) {
                Ok(map) => Some(map),
                Err(RenderError::Exception(_)) => None,
                Err(error) => {
                    return Err(match letter_end_in(formats, error, key.what()) {
                        LetterEnd::Refusal(error) => error,
                        LetterEnd::Exception(_) => unreachable!("an exception kept above"),
                    })
                }
            };
            current = Some((key, map));
        }
        let Some((_, Some(map))) = &current else {
            break;
        };
        made.make(key);
        if map.plus_range_throws(from, to + 1) {
            break;
        }
    }
    Ok(())
}

// NCBI reference (598d8ae6): c++/src/objects/seqalign/Seq_align.cpp:153-169
// NCBI reference (598d8ae6): c++/src/objects/seqalign/Dense_seg.cpp:165-237
/// `GetSeqRange` of the subject's row of `align` (Dense-seg `ds`) as `(from, to)`: a Dense-seg's
/// `GetSeqStart` to `GetSeqStop` (on a minus row from the last segment with letters back to the
/// first), the union of the Dense-diags' ranges. `None` where NCBI's range is no such interval: a
/// first start past the last stop, a Dense-diag start of -1, no letters. The positions are 64-bit
/// (a long database subject's, Owner 2026-11-30 Q-LS-OUT=A: they never wrap).
fn subject_range(align: &ReadAlign<'_>, ds: &PairDenseg) -> Option<(u64, u64)> {
    let segs = || {
        ds.lens()
            .iter()
            .enumerate()
            .map(|(seg, &len)| (ds.start(2 * seg + 1), len))
    };
    let (from, to) = if align.variant() == "dendiag" {
        let mut range: Option<(u64, u64)> = None;
        for (start, len) in segs() {
            let start = u64::try_from(start).ok()?;
            if len > 0 {
                let stop = start.checked_add(u64::from(len - 1))?;
                range = Some(range.map_or((start, stop), |(a, b)| (a.min(start), b.max(stop))));
            }
        }
        range?
    } else {
        let lettered = || segs().filter(|&(start, _)| start >= 0);
        let (first, last) = (lettered().next()?, lettered().next_back()?);
        let (at_start, at_stop) = if ds.strands[1] == Strand::Minus {
            (last, first)
        } else {
            (first, last)
        };
        let from = u64::try_from(at_start.0).ok()?;
        let to = u64::try_from(at_stop.0)
            .ok()?
            .checked_add(u64::from(at_stop.1))?
            .checked_sub(1)?;
        (from, to)
    };
    (from <= to).then_some((from, to))
}

/// How the reads of a row's letters in the pre-pass end (`PrePass::row`): a stop of the row's
/// alignment map, or the end of a read of the Bioseq `BioseqKey`.
enum LetterError {
    Stop(ReadStop),
    Read(RenderError, BioseqKey),
}

impl From<ReadStop> for LetterError {
    fn from(stop: ReadStop) -> Self {
        LetterError::Stop(stop)
    }
}

/// How the read of the letters of a Bioseq that `what` names ends the run.
fn letter_end(error: RenderError, what: &str) -> LetterEnd {
    letter_end_in(super::refusals::TABULAR_FORMATS, error, what)
}

/// `letter_end` where a form that LOSAT does not read is refused as one that the formats
/// `formats` do not write.
fn letter_end_in(formats: FormatsName, error: RenderError, what: &str) -> LetterEnd {
    match error {
        RenderError::Exception(exception) => LetterEnd::Exception(exception),
        RenderError::Unsupported(part) => {
            LetterEnd::Refusal(refused_in(formats, &format!("{what} with {part}")))
        }
        RenderError::Write(error) => LetterEnd::Refusal(error.into()),
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnvec.cpp:109-140
/// The sequence map of a Bioseq of the request that a report reads whole (the SAM report's rows,
/// `read_bioseq`), after a read of all its letters on the plus strand (`RowVector::read`): the
/// map's or the read's throw ends the run (`LetterEnd`), so that `SeqMap::letters` gives every
/// letter after it. `what` names the Bioseq in a refusal. A Bioseq that declares 4294967295
/// letters, whose length NCBI takes from its map where a map is made (`MadeMaps::map_length`), is
/// refused.
pub(super) fn read_bioseq_map<'r>(
    bioseq: Bioseq<'r>,
    what: &str,
) -> std::result::Result<SeqMap<'r>, LetterEnd> {
    let (map, read) = bioseq_whole_read(bioseq, what)?;
    read.map(|()| map)
}

/// Whether a Bioseq of the request reads whole (`read_bioseq_map`'s read), for a report whose
/// display reads only some of its letters (the pairwise report's rows and query-anchored
/// sequences, `pairwise::validate_object_hits`): `false` where its map's constructor or the read
/// throws NCBI's exception, or where the read is LOSAT's refusal (a packed Seq-data that ends
/// inside its last byte before the Bioseq's length, whose read past the data only a fill that
/// reaches that byte makes), so that the display's own reads decide (`LetterCache::display_end`:
/// the throw of one is NCBI's exception there, the refusal of one ends the run). LOSAT's refusal
/// of the Bioseq itself (its map's, or of its 4294967295 letters) ends the run.
pub(super) fn bioseq_reads_whole(bioseq: Bioseq<'_>, what: &str) -> Result<bool> {
    match bioseq_whole_read(bioseq, what) {
        Ok((_, Ok(()))) => Ok(true),
        Ok((_, Err(_))) | Err(LetterEnd::Exception(_)) => Ok(false),
        Err(LetterEnd::Refusal(error)) => Err(error),
    }
}

/// The sequence map of a Bioseq of the request and the end of the read of all its letters on the
/// plus strand (`RowVector::read`, `read_bioseq_map`, `bioseq_reads_whole`), or the end of the
/// map's constructor (`LetterEnd`; a Bioseq that declares 4294967295 letters is refused).
/// (Inlined into both: the map stays where its caller keeps or drops it, not moved out through
/// the pair.)
#[inline(always)]
fn bioseq_whole_read<'r>(
    bioseq: Bioseq<'r>,
    what: &str,
) -> std::result::Result<(SeqMap<'r>, std::result::Result<(), LetterEnd>), LetterEnd> {
    // (The pairwise report's read: its refusals name the pairwise formats.)
    let formats = super::refusals::PAIRWISE_FORMATS;
    if bioseq.length() == Some(i64::from(u32::MAX)) {
        return Err(LetterEnd::Refusal(refused_in(
            formats,
            &format!("{what} declaring 4294967295 letters"),
        )));
    }
    let end = |error| letter_end_in(formats, error, what);
    let map = SeqMap::of(bioseq).map_err(end)?;
    let length = map.length().map_err(end)?;
    let read = if length > 0 {
        RowVector::new(&map, true).read(0, length - 1).map_err(end)
    } else {
        Ok(())
    };
    Ok((map, read))
}

/// The letters of a Bioseq of the request whole, plus strand, as `CAlnVec`'s vector reads them
/// (`read_bioseq_map`); `what` names it in a refusal.
pub(super) fn read_bioseq(
    bioseq: Bioseq<'_>,
    what: &str,
) -> std::result::Result<Vec<u8>, LetterEnd> {
    let map = read_bioseq_map(bioseq, what)?;
    let mut letters = Vec::new();
    map.letters(0, map.length().unwrap_or(0), &mut letters);
    Ok(letters)
}

/// The letters that the rows read, one sequence at a time: the sequence maps of the current
/// query and subject Bioseq (`BioseqMaps`, whose reads the pre-pass ran: each row's letters are
/// those of its ranges, `SeqMap::letters`), a database protein's letters whole, and of a database
/// nucleotide only the row's range (with the ambiguity runs of the current one), so that the
/// object keeps no more than one sequence of each kind.
pub(super) struct LetterCache<'r> {
    /// The name of the run's formats in a refusal (`ObjectInputs::formats`).
    formats: FormatsName,
    maps: BioseqMaps<'r>,
    /// The letters of the current query given as a location (its index), its database
    /// sequence's whole, and whether they hold a `-` (`RowSequence::gap_letters`).
    located: Option<(usize, Vec<u8>, bool)>,
    /// The letters of the current database protein (its ordinal id) whole.
    protein: Option<(u32, Vec<u8>)>,
    /// The ambiguity of the current database nucleotide (its ordinal id), and whether a run
    /// holds NCBI4na 0 (`NucleotideAmbiguity::holds_gap_code`).
    ambiguity: Option<(u32, NucleotideAmbiguity, bool)>,
    /// A database nucleotide's letters of the row's range, and where they start.
    range: (Vec<u8>, u64),
}

impl<'r> LetterCache<'r> {
    /// The cache of a report of the formats `formats` (`ObjectInputs::formats`).
    pub(super) fn new(formats: FormatsName) -> Self {
        LetterCache {
            formats,
            maps: BioseqMaps::default(),
            located: None,
            protein: None,
            ambiguity: None,
            range: (Vec::new(), 0),
        }
    }

    /// The letters of the row whose plan is `plan` (`RowLetters`), of the query `q_idx` and the
    /// subject `source`; none where the row reads none.
    fn row<'c>(
        &'c mut self,
        plan: &RowPlan,
        ctx: &RowContext<'c>,
        scope: &ScopeBioseqs<'_, 'r>,
        inputs: &ObjectInputs<'_>,
        source: &SubjectSource,
        (q_idx, query): (usize, &QueryEntry<'_>),
    ) -> std::result::Result<RowLetters<'c>, LetterEnd> {
        let range = plan.subject_range(ctx);
        let plus = plan.rows_plus();
        let codes = match (range, plus, plan.widths()) {
            (Some(_), Some(_), Some(widths)) => ctx.codes.display_for_widths(widths),
            _ => [None; 2],
        };
        self.letters(range, plus, codes, scope, inputs, source, (q_idx, query))
    }

    // NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnvec.cpp:893-904
    /// The reads of the letters of the alignment `aln` of the query `q_idx` and the subject
    /// `source` that `GetWholeAlnSeqString` makes of row 0, then of row 1
    /// (`AlnMap::seq_string_reads`), through the rows' vectors (`RowVectors`), before `letters`
    /// takes the row's letters: the throw of one is NCBI's exception there
    /// (`LetterEnd::Exception`). The vector of each row read makes its Bioseq's sequence map
    /// (`made`), also where a read throws.
    pub(super) fn read_rows(
        &mut self,
        aln: &AlnMap<'_>,
        scope: &ScopeBioseqs<'_, 'r>,
        (q_idx, query): (usize, &QueryEntry<'_>),
        source: &SubjectSource,
        made: &mut MadeMaps,
    ) -> std::result::Result<(), LetterEnd> {
        let keys = row_keys((q_idx, query), source);
        self.maps.set(scope, keys);
        let mut vectors = RowVectors::new(&self.maps, keys);
        let mut read = Ok(());
        for row in 0..2 {
            let plus = aln.is_positive_strand(row);
            read = aln.seq_string_reads(row, |from, to| vectors.read(scope, row, plus, from, to));
            if read.is_err() {
                break;
            }
        }
        for key in vectors.made() {
            made.make(key);
        }
        read.map_err(|end| {
            let (error, key) = *end;
            letter_end_in(self.formats, error, key.what())
        })
    }

    // NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnvec.cpp:109-140
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1278-1283
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1950-1981
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:2093-2110
    /// Where the display of the alignment `aln` ends at a read of its rows' letters that throws,
    /// which NCBI's `catch` takes (`GroupEnd`; `None`: no read throws): the display's reads in
    /// its order (`query_anchored::display_reads`: `x_PrepareRowData`'s `GetWholeAlnSeqString`
    /// of each row, before the display writes anything of the alignment; with the anchored
    /// views' line length `line_length`, the insertions' reads of each block of lines,
    /// `x_DoFills`), the Bioseq of the request of row `row` being `key(row)` (none for a
    /// database sequence or a query location: no read throws there). `database(row, (from, to))`
    /// makes each read of such a row's letters, whose failure is LOSAT's error: a row after the
    /// read that throws is never read. Each row reads through its
    /// own vector (`CAlnVec::x_GetSeqVector`), made at its first read from its Bioseq's sequence
    /// map and kept for all the row's reads, as the `CAlnVec` keeps it, so that the throw of the
    /// map's constructor or of a read is NCBI's exception at the row (`LetterEnd::Exception`); a
    /// row that reads none of its letters makes no vector (nor its map). Each read of a row of
    /// width 3 is translated (`GetSeqString`'s `TranslateNAToAA`, `aln_vec::translation`, with
    /// `codes`: the query's for row 0, the database's after), whose throw ends the display there
    /// too, before any later read (one that LOSAT refuses is not made then). One owner of the
    /// reads of a display that NCBI's `catch` skips: outfmt 0's per-HSP `try` writes `Sequence
    /// with id <id> no longer exists in database...alignment skipped` in place of the HSP
    /// (`PairwiseEdge::NullbSkipTranslate`, `DisplayEnds`), a query-anchored section's per-group
    /// `try` writes the group's heading alone, or its lines before the one whose insertion's read
    /// throws (`query_anchored::group_ends`). Asked where a Bioseq of the display does not read
    /// whole (`pairwise::validate_object_hits`); where no read throws, the writer reads the
    /// letters these reads hold (`SeqMap::letters`: outfmt 0's `RowSource::Map`, the
    /// query-anchored views' `HeldLetters`), and up to the read that throws where one does. A read
    /// that LOSAT refuses is the error.
    pub(super) fn display_end(
        &self,
        aln: &AlnMap<'_>,
        scope: &ScopeBioseqs<'_, 'r>,
        key: impl Fn(usize) -> Option<BioseqKey>,
        mut database: impl FnMut(usize, (u64, u64)) -> Result<()>,
        line_length: Option<usize>,
        codes: &GeneticCodes,
    ) -> Result<Option<GroupEnd>> {
        let num_rows = aln.num_rows();
        let maps: Vec<OnceCell<SeqMap<'r>>> = (0..num_rows).map(|_| OnceCell::new()).collect();
        let mut vectors: Vec<Option<RowVector<'_, 'r>>> = (0..num_rows).map(|_| None).collect();
        // `Ok(None)`: NCBI's exception, which the display's `catch` takes; `Err`: LOSAT's refusal.
        let thrown = |end: LetterEnd| match end {
            LetterEnd::Exception(_) => Ok(None),
            LetterEnd::Refusal(error) => Err(error),
        };
        display_reads(aln, line_length, |read| -> Result<Option<usize>> {
            let (DisplayRead::Prepare { row, from, to } | DisplayRead::Insert { row, from, to }) =
                read;
            let plus = aln.is_positive_strand(row);
            let size = match key(row) {
                None => None,
                Some(key) => {
                    let end = |error| letter_end_in(self.formats, error, key.what());
                    let vector = match &mut vectors[row] {
                        Some(vector) => vector,
                        vector @ None => {
                            let map = match maps[row].get() {
                                Some(map) => map,
                                None => match SeqMap::of(key.bioseq(scope)) {
                                    Ok(map) => maps[row].get_or_init(|| map),
                                    Err(error) => return thrown(end(error)),
                                },
                            };
                            vector.insert(RowVector::new(map, plus))
                        }
                    };
                    if let Err(error) = read_seq_pos(vector, from, to) {
                        return thrown(end(error));
                    }
                    vector.size().map(u64::from)
                }
            };
            let range = letter_range(row, plus, from, to, || size);
            if let (None, Some(range)) = (key(row), range) {
                database(row, range)?;
            }
            let letters = range.map_or(0, |(from, to)| {
                usize::try_from(to.wrapping_sub(from).wrapping_add(1)).unwrap_or(usize::MAX)
            });
            if aln.width(row) != 3 {
                return Ok(Some(letters));
            }
            Ok(translation(letters, || codes.display(usize::from(row > 0)))
                .ok()
                .map(|(amino_acids, _)| amino_acids))
        })
    }

    /// The letters of a row of the query `q_idx` and the subject `source` that reads the
    /// subject's letters `range` (from the first to the last, plus strand) with its rows on the
    /// strands `plus` (query, subject: plus where set; `AlnMap::seq_string` reads the strands of
    /// its own map); none where either is `None`.
    #[allow(clippy::too_many_arguments)]
    pub(super) fn letters<'c>(
        &'c mut self,
        range: Option<(u64, u64)>,
        plus: Option<[bool; 2]>,
        codes: RowCodes,
        scope: &ScopeBioseqs<'_, 'r>,
        inputs: &ObjectInputs<'_>,
        source: &SubjectSource,
        (q_idx, query): (usize, &QueryEntry<'_>),
    ) -> std::result::Result<RowLetters<'c>, LetterEnd> {
        let (Some((from, to)), Some(_)) = (range, plus) else {
            return Ok(RowLetters {
                query: RowSequence::NONE,
                subject: RowSequence::NONE,
                codes: [None; 2],
            });
        };
        let keys = row_keys((q_idx, query), source);
        self.maps.set(scope, keys);
        let db_failed = |error| LetterEnd::Refusal(database_error(error, PROGRAM));
        if matches!(query.sequence, QuerySequence::Database(_))
            && self.located.as_ref().is_none_or(|(at, _, _)| *at != q_idx)
        {
            let db = inputs.database.map(|(_, db)| db);
            let Some(QueryLetters::Database(letters)) =
                query.letters(db).transpose().map_err(db_failed)?
            else {
                unreachable!("a database query's letters come from the archive's database");
            };
            // A database's letters: `-` only where a run holds NCBI4na 0, on either strand (the
            // complement of `-` is `-`, of another IUPACna letter a letter).
            let gap_letters = !query.nucleotide || letters.contains(&b'-');
            self.located = Some((q_idx, letters, gap_letters));
        }
        let held = match *source {
            SubjectSource::Database { ordinal, .. } => {
                let (_, db) = inputs.database.expect("a database subject");
                if db.seqtype() == SeqType::Protein {
                    if self.protein.as_ref().is_none_or(|(at, _)| *at != ordinal) {
                        let block = db.read_sequence(ordinal).map_err(db_failed)?;
                        let letters =
                            crate::sequence::stdaa_letters::protein_fasta_letters(block.protein(0));
                        self.protein = Some((ordinal, letters));
                    }
                    let (_, letters) = self.protein.as_ref().expect("read above");
                    Some((&letters[..], 0, letters.len(), true, true))
                } else {
                    if self
                        .ambiguity
                        .as_ref()
                        .is_none_or(|(at, _, _)| *at != ordinal)
                    {
                        let ambiguity = db
                            .nucleotide_ambiguity(ordinal, RebuildDna::Na8)
                            .map_err(db_failed)?;
                        let gap_code = ambiguity.holds_gap_code();
                        self.ambiguity = Some((ordinal, ambiguity, gap_code));
                    }
                    let (_, ambiguity, gap_code) = self.ambiguity.as_ref().expect("read above");
                    // The letters of the range that the subject holds (`RowLetters` reads none
                    // past its end).
                    let length = ambiguity.length();
                    let from = usize::try_from(from).map_or(length, |from| from.min(length));
                    let end =
                        usize::try_from(to).map_or(length, |to| to.saturating_add(1).min(length));
                    let letters = if from < end {
                        db.loader_iupac_range_with(ordinal, from, end, ambiguity)
                            .map_err(db_failed)?
                    } else {
                        Vec::new()
                    };
                    self.range = (letters, from as u64);
                    Some((&self.range.0[..], self.range.1, length, false, *gap_code))
                }
            }
            SubjectSource::Bioseq(_) | SubjectSource::Query(_) => None,
            // No Bioseq: no letters (its rows are refused, its alignments skipped).
            SubjectSource::NoBioseq(_) => Some((&[][..], 0, 0, false, false)),
        };
        let subject = match held {
            Some((letters, offset, length, protein, gap_letters)) => RowSequence {
                letters: RowSource::Held(letters, offset),
                size: length as u64,
                protein,
                gap_letters,
            },
            None => map_sequence(self.maps.map(1)),
        };
        let query = match &self.located {
            Some((at, letters, gap_letters)) if *at == q_idx => RowSequence {
                letters: RowSource::Held(letters, 0),
                size: letters.len() as u64,
                protein: !query.nucleotide,
                gap_letters: *gap_letters,
            },
            _ => map_sequence(self.maps.map(0)),
        };
        Ok(RowLetters {
            query,
            subject,
            codes,
        })
    }
}

/// The Bioseqs of the request that a row of the query `query` (of the index `q_idx` that
/// `QueryLookups::entry` gives: a row's database query is past the scope's queries) and the
/// subject `source` reads (`BioseqKey`): a query location's, a row's database query's and a
/// database subject's are none.
pub(super) fn row_keys(
    (q_idx, query): (usize, &QueryEntry<'_>),
    source: &SubjectSource,
) -> [Option<BioseqKey>; 2] {
    [
        query.bioseq().map(|_| BioseqKey::Query(q_idx)),
        BioseqKey::of_subject(source),
    ]
}

/// The row's sequence of the Bioseq of `map` (`RowSequence`).
/// A row that reads none of its letters (no segment) leaves its vector unmade: its size is not
/// read.
fn map_sequence<'m>(map: Option<&'m SeqMap<'m>>) -> RowSequence<'m> {
    match map {
        Some(map) => RowSequence {
            letters: RowSource::Map(map),
            size: u64::from(map.length().unwrap_or(0)),
            protein: map.is_protein(),
            gap_letters: map.gap_letters(),
        },
        None => RowSequence::NONE,
    }
}

#[cfg(test)]
#[path = "tabular_tests.rs"]
mod tests;
