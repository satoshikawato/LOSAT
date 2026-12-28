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
use std::collections::hash_map::Entry;
use std::hash::{Hash, Hasher};
use std::num::NonZeroUsize;
use std::rc::Rc;
use std::sync::Arc;

use anyhow::Result;
use rustc_hash::{FxHashMap, FxHashSet, FxHasher};

use super::align_rows::{AlignRows, Asked, NumberedRows};
use super::formatter_options::FormatterOptions;
use super::refusals::{FormatsName, Refusal};
use super::structured::same_report;
use super::PROGRAM;
use crate::algorithm::common::database::{
    database_error, loader_keeps, parsed_refusal, prefetch_messages, prefetch_warning_of,
    read_header_of_id, request_tabular_names, subject_taxonomy, tabular_names, HeaderReader,
    ReportedHeader, StoredTitle, SubjectTaxdb, TaxdbRun, TaxdbSetting,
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
<<<<<<< ours
use crate::report::db_subject::{
    forced_accession, is_acc_ver, pass_pieces, HitLoad, LineFinds, LoadsBefore, ParsedSubject,
    ScopeWalk,
};
||||||| base
use crate::report::db_subject::{pass_pieces, HitLoad, LoadsBefore, ParsedSubject, ScopeWalk};
=======
use crate::report::db_subject::{
    handle_key, pass_pieces, DisplayFound, HandleKey, HitLoad, IdKeys, LoadsBefore, ParsedSubject,
    ScopeWalk, NO_LINE,
};
>>>>>>> theirs
use crate::report::defline::BioseqTitles;
use crate::report::query_anchored::aln_vec::{letter_range, translation, AlnMap};
use crate::report::query_anchored::{display_reads, DisplayRead, GroupEnd};
use crate::report::serial::asn_types::read::SeqIdsRead;
use crate::report::serial::asn_types::table::member;
use crate::report::serial::asn_types::view::V;
use crate::report::serial::seqalign::Strand;
use crate::report::serial::seqalign_read::{
    iter_set, read_set, ListReads, PairDenseg, ReadAlign, ReadStop,
};
use crate::report::tabular::{
    failed_database_subject, failed_record_title, row_stop_refusal, taxdb_warning_line_of,
    HeaderTarget, MapLengthLookup, SubjectFetch, SubjectLookup, TabularField, TabularKind,
    TabularNames, TabularQuery, TabularRows, TabularSpec, TabularTaxonomy, TabularWriter,
};
use crate::report::tabular_seqalign::{
    caught_hsp, query_coverage_catches, reads_letters, row_hsp, row_plan, row_reads, row_scores,
    subject_scores, CountsRead, GeneticCodes, RowBuffers, RowCodes, RowContext, RowLetters,
    RowPlan, RowSequence, RowSource, SubjectScores,
};
use crate::seqdb::lookup::SeqidLookup;
use crate::seqdb::{NucleotideAmbiguity, RebuildDna, SeqDb, SeqType};
<<<<<<< ours
use crate::seqid::defline_set::{
    compare, compare_ordered, match_keys_hashed, ordered_key, tabular_id, DeflineSet,
    DisplayDefline, MatchIndex, Sic, TabularId,
};
||||||| base
use crate::seqid::defline_set::{compare, compare_ordered, tabular_id, MatchIndex, Sic, TabularId};
=======
use crate::seqid::defline_set::{
    compare, compare_ordered, ordered_key, tabular_id, MatchIndex, Sic, TabularId,
};
>>>>>>> theirs
use crate::seqid::id_scope::{weak_match_choice, Finds, ScopeIndex};
use crate::seqid::mask_handle::{
    mask_handle_key, mask_handle_key_into, packed_genbank_family, reverse_matches_text,
    text_handle_of_key, unpacked_accession, PackedGenbankFamily, UnpackedAccessions, TEXT_TREES,
};
use crate::seqid::model::ObjectId;
use crate::seqid::relation::{
    asks_name_blockers, found_by_handle_alone, found_by_name_alone, index_keys, loaded_find,
    match_form, matching_ids, met_keys, takes_outgrown_list, weak_keys, weak_match_choice_in,
    AddedHandles, HandleRanks, LoadedFind, NameBlockers, OwnKeys, MATCH_FORMS_ACCESSION,
    MATCH_FORMS_PDB, PICKED_BY_ADDRESS, UNSURE_FIND,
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
    handle_key(a) == handle_key(b)
}

/// The handle of an id as [`one_handle`] tells handles apart: its key (`mask_handle_key`), or
/// for an id without one the id itself.
#[derive(PartialEq, Eq, Hash)]
enum HandleKey<'i> {
    Masked(Vec<u8>),
    Id(&'i ParsedSeqId),
}

fn handle_key(id: &ParsedSeqId) -> HandleKey<'_> {
    match mask_handle_key(id) {
        Ok(Some(key)) => HandleKey::Masked(key),
        _ => HandleKey::Id(id),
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
/// `order` holds the run's first handles in NCBI's order, each group `(decides, ids)`: the first
/// group that holds an id of the family gives its alternative where `decides` is set and its ids
/// of the family have one alternative; else (LOSAT does not model the order inside the group, or
/// what comes after the last group) the family stays undecided.
fn decide_mixed_alternatives(
    shown_families: &FxHashMap<PackedGenbankFamily, (u8, bool)>,
    met_families: &FxHashMap<PackedGenbankFamily, (u8, bool)>,
    order: &[(bool, Vec<&ParsedSeqId>)],
) -> Result<()> {
    for (&family, &(shown_alt, multi_shown)) in shown_families {
        if met_families.get(&family).is_some_and(|&(_, mixed)| mixed)
            && (multi_shown || first_alternative_of(order, family) != Some(shown_alt))
        {
            return Err(refused(MIXED_ALTERNATIVES));
        }
    }
    Ok(())
}

/// The first alternative of `family` in `order` where its first group decides it.
fn first_alternative_of(
    order: &[(bool, Vec<&ParsedSeqId>)],
    family: PackedGenbankFamily,
) -> Option<u8> {
    let (decides, ids) = order.iter().find(|(_, ids)| {
        ids.iter()
            .any(|id| packed_genbank_family(id) == Some(family))
    })?;
    let mut alternatives = ids
        .iter()
        .filter(|id| packed_genbank_family(id) == Some(family))
        .map(|id| id.alternative());
    let first = alternatives.next()?;
    (*decides && alternatives.all(|other| other == first)).then_some(first)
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

/// Checks whether any printed `qseqid`, `sseqid` or non-database `sallseqid` shows a packed
/// GenBank, EMBL or DDBJ family that this run meets under two alternatives without a proven
/// first-met alternative (`decide_mixed_alternatives`), and records any packed GenBank, EMBL or
/// DDBJ ids met in this object for later objects (`LoaderRun::note_met_gb`).
fn check_mixed_alternatives(
    inputs: &ObjectInputs<'_>,
    spec: &TabularSpec,
    queries: &[QueryEntry<'_>],
    scope: &ScopeBioseqs<'_, '_>,
    subjects: &Subjects<'_>,
    lookups: &QueryLookups<'_>,
    sets: &[std::ops::Range<usize>],
    alignments: &[V<'_>],
    plans: &[QueryPlan<'_>],
    printed: &[bool],
    prefetches: bool,
    prefetched: bool,
    prefetched_subjects: usize,
) -> Result<()> {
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
                    for id in &lookups.entry(queries, q_idx).ids.ids {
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
    let track_loads = inputs.loaders.has_gb_loads();
    if shown_families.is_empty() && !track_loads {
        return Ok(());
    }
    let mut met_families: FxHashMap<PackedGenbankFamily, (u8, bool)> = FxHashMap::default();
    let earlier = inputs.loaders.earlier_families();
    let mut visit_met = |id: &ParsedSeqId| {
        if let Some(family) = packed_genbank_family(id) {
            if shown_families.contains_key(&family) {
                record_family_alternative(&mut met_families, family, id.alternative());
            }
            if track_loads {
                inputs.loaders.note_met_gb(family, id);
            }
        }
    };
    for &align in alignments {
        if let Ok(id) = seq_align_id(align, 0) {
            visit_met(id);
        }
        if let Ok(id) = seq_align_id(align, 1) {
            visit_met(id);
        }
    }
    for query in queries {
        for id in query.met_ids() {
            visit_met(id);
        }
    }
    for bioseq in scope.subjects {
        for id in bioseq.ids() {
            visit_met(id);
        }
    }
    for query in &lookups.rows {
        for id in query.met_ids() {
            visit_met(id);
        }
    }
    for source in &subjects.sources {
        visit_source_ids(source, scope, &mut visit_met);
    }
    for id in &earlier {
        visit_met(id);
    }
    if !met_families.values().any(|&(_, mixed)| mixed) {
        return Ok(());
    }
    // At least one shown family is mixed across alternatives: check whether NCBI's first-met
    // handle order proves the shown alternative.
    let mut order: Vec<(bool, Vec<&ParsedSeqId>)> = vec![
        (false, earlier.iter().collect()),
        (
            false,
            queries
                .iter()
                .filter(|query| query.bioseq().is_some())
                .flat_map(QueryEntry::met_ids)
                .chain(scope.subjects.iter().flat_map(|bioseq| bioseq.ids()))
                .collect(),
        ),
    ];
    if prefetched {
        let aligned = sets
            .iter()
            .flat_map(|set| &alignments[set.clone()])
            .filter_map(|&align| seq_align_id(align, 1).ok());
        order.push((true, aligned.collect()));
        let loaded = subjects.sources[..prefetched_subjects]
            .iter()
            .flat_map(|source| source_ids(source, scope));
        order.push((true, loaded.collect()));
    }
    if prefetched || !prefetches {
        let location = queries.first().and_then(|query| query.location.as_ref());
        order.push((true, location.into_iter().collect()));
    }
    decide_mixed_alternatives(&shown_families, &met_families, &order)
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
    /// (`asks_no_server`), by its [`UnresolvedKey`].
    Unresolved(UnresolvedKey),
}

/// A database sequence's Bioseq in NCBI's scope: its ordinal id and the index of its definition
/// line (`ScopeSequence::Database`).
pub(super) type DatabaseBioseq = (u32, usize);

/// Handles that lookups resolved to database Bioseqs of query locations, each with the location's
/// Seq-id ([`QueryLookups::handles_of`]).
pub(super) type LocatedHandles = Vec<(ScopeHandle, ParsedSeqId)>;

impl ScopeSequence {
    /// The Bioseq of a database sequence; `None` for any other.
    fn database(&self) -> Option<DatabaseBioseq> {
        match *self {
            ScopeSequence::Database { ordinal, line } => Some((ordinal, line)),
            ScopeSequence::Bioseq(_) | ScopeSequence::Unresolved(_) => None,
        }
    }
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
    /// gives no Bioseq; or one that an earlier XML2/JSON object's query Bioseq holds, which the
    /// lookups of the location find (`Located::Found`).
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
    /// `SetQueryId`: the ids after `s_ReplaceLocalId`, whose tabular ids and GI the rows print.
    ids: BelievedIds,
    pub(super) length: i64,
    /// Whether the query is a nucleotide sequence (`bioseq_protein` false).
    pub(super) nucleotide: bool,
    /// Whether a query Bioseq's `Seq-inst.mol` is `aa` (`found_protein`), read once with
    /// `nucleotide` (`QueryEntry::new`); false for a query that is no Bioseq of the request.
    bioseq_aa: bool,
    /// outfmt 7's `# Query:` text before its spaces are cut (`x_AcknowledgeBlastSequence`), the
    /// pairwise report's `Query=` text.
    pub(super) title: Vec<u8>,
    /// The header of a query location's database sequence as the data loader reads it for the
    /// location's Seq-id, whose load each query block makes (`Subjects::load_query`).
    loaded: Option<std::sync::Arc<ParsedSubject>>,
    /// The Seq-id of a query given as a location, whose lookup at its block's load gives the
    /// block's query (`QueryLookups::block_query`); `None` for a query Bioseq and a row's query.
    location: Option<ParsedSeqId>,
    /// Whether the query is a Bioseq of the request's queries (`QueryEntry::new`, never given as
    /// a location), whose result's id is its best id (`QueryEntry::seq_ids`).
    request_bioseq: bool,
    /// Where the query's Bioseq is one of the archive's first object's query Bioseqs in the
    /// scope of an XML2/JSON object 2..N (`structured::EarlierQueries`), its position among
    /// those: NCBI's one scope holds them, added in that order, in object 1's query data source,
    /// which answers before the query data sources that each object's `AddScope` adds
    /// (`ScopeBioseqs::obj1_ids`). `None` for every other query.
    obj1_source: Option<u32>,
    /// Of a row's query that is a `-subject` Bioseq of the scope (`QueryLookups::subject_row`),
    /// its index among those (`ScopeBioseqs::subjects`), by which the rows read it
    /// ([`Self::bioseq_key`]); `None` for every other query.
    row_subject: Option<u32>,
    /// Of a query location without a database (`located_queries`): the object's scope of its
    /// `-subject` Bioseqs after NCBI's lookups ([`SubjectScope`]), which the rows read.
    subject_scope: Option<Arc<SubjectScope>>,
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
    /// `-parse_deflines` is `believe`, with its `# Query:` text (`acknowledged_title`).
    pub(super) fn new(bioseq: Bioseq<'r>, believe: bool) -> Self {
        let shown = replaced_ids(bioseq.ids(), bioseq.title().unwrap_or_default(), believe);
        let molecule = bioseq.molecule();
        QueryEntry {
            sequence: QuerySequence::Bioseq(bioseq),
            located_ids: Vec::new(),
            ids: BelievedIds::of_bioseq(shown, SeqLocStrand::Unknown),
            length: bioseq.length().unwrap_or(0),
            nucleotide: !molecule_protein(molecule),
            bioseq_aa: molecule_aa(molecule),
            title: acknowledged_title(bioseq, believe),
            loaded: None,
            location: None,
            request_bioseq: true,
            obj1_source: None,
            row_subject: None,
            subject_scope: None,
        }
    }

    /// The query of a row whose query id finds this Bioseq, the `-subject` Bioseq at `at` of the
    /// scope and no query Bioseq of the request (`QueryLookups::subject_row`).
    fn of_row_subject(mut self, at: usize) -> Self {
        self.request_bioseq = false;
        self.row_subject = Some(u32::try_from(at).expect("a subject index fits in u32"));
        self
    }

    /// The query of the location of the Seq-id `id` whose sequence is this one.
    pub(super) fn at_location(mut self, id: &ParsedSeqId) -> Self {
        self.location = Some(id.clone());
        self.request_bioseq = false;
        self
    }

    // NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:206-216, 300-325, 2117-2155
    /// The query of object 1's query Bioseq `self`, at the position `at` of object 1's query
    /// Bioseqs (the order of the archive), in the scope of an XML2/JSON object 2..N:
    /// object 1's query data source has the priority that `AddBioseq` gives (`kPriority_Default`,
    /// -1), the query scope that each object 2..N's `AddScope` adds has 9, and the scope's lookup
    /// stops at the first priority that finds a Bioseq (`x_FindBioseqInfo`), so object 1's
    /// Bioseqs answer first, even by a weak match where a later object's Bioseq holds the id
    /// itself; of several of them that hold it the first added, the one of the least `at`
    /// (`ScopeBioseqs::obj1_ids`).
    pub(super) fn in_obj1_source(mut self, at: usize) -> Self {
        self.obj1_source = Some(u32::try_from(at).expect("a query index fits in u32"));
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

    /// The Bioseq of the request that the rows of this query, of the index `at` that
    /// `QueryLookups::entry` gives, read ([`row_keys`]): a query's, or the `-subject` Bioseq of a
    /// row's query (`row_subject`), whose index is past the scope's queries; `None` for a database
    /// sequence and a location that no place holds.
    pub(super) fn bioseq_key(&self, at: usize) -> Option<BioseqKey> {
        self.bioseq()?;
        Some(match self.row_subject {
            Some(subject) => BioseqKey::Subject(subject as usize),
            None => BioseqKey::Query(at),
        })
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

    /// The Bioseq of a database sequence that NCBI's scope gives for the query; `None` for any
    /// other query.
    pub(super) fn database_bioseq(&self) -> Option<DatabaseBioseq> {
        self.scope_sequence().database()
    }

    // NCBI reference (598d8ae6): c++/src/objmgr/util/seq_loc_util.cpp:71-85
    // NCBI reference (598d8ae6): c++/src/objtools/data_loaders/genbank/gbnative.cpp:783-788
    /// The query location of the Seq-id `id` that neither the database nor the `-subject` Bioseqs
    /// hold (`QuerySequence::Unresolved`), of a formatter of the database `database` whose
    /// `-parse_deflines` is `believe`. It stands for an id that NCBI asks no server for, and for
    /// one that a query Bioseq of an earlier XML2/JSON object holds, which the readers' lookups
    /// then find (`located_queries`). The entry is found by its rows' query ids as `id`, its
    /// length `GetLength`'s of an id without a Bioseq (`GetSequenceLength` gives
    /// `kInvalidSeqPos`), its residue type the scope's for an id that nothing holds
    /// (`unheld_id_nucleotide`).
    fn unresolved(id: &ParsedSeqId, believe: bool, database: Option<&SeqDb>) -> Self {
        let ids = std::slice::from_ref(id);
        QueryEntry {
            sequence: QuerySequence::Unresolved,
            located_ids: ids.to_vec(),
            ids: BelievedIds::of_bioseq(replaced_ids(ids, b"", believe), SeqLocStrand::Unknown),
            length: i64::from(u32::MAX),
            nucleotide: unheld_id_nucleotide(database),
            bioseq_aa: false,
            title: acknowledged_text(ids, [], believe),
            loaded: None,
            location: Some(id.clone()),
            request_bioseq: false,
            obj1_source: None,
            row_subject: None,
            subject_scope: None,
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
                UnresolvedKey::of(&self.located_ids[0])
                    .expect("checked where the entry is made, or a local or SRA Seq-id"),
            ),
        }
    }

    fn query(&self) -> TabularQuery<'_> {
        TabularQuery {
            id: &self.ids.tabular[0],
            accession: &self.ids.tabular[1],
            accession_version: &self.ids.tabular[2],
            gi: self.ids.gi,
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
            .chain(&self.ids.ids)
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

// NCBI reference (598d8ae6): c++/src/objmgr/scope_info.cpp:885-938
/// The Bioseq of `index` that NCBI's scope finds for the first id of a Bioseq, whose own keys are
/// `first_own` ([`OwnKeys::of`]), where that Bioseq is equal to it (`equal` of its position): a
/// Bioseq added to the scope after an equal one of its ids. The scope takes one of the two for
/// those ids (the one it resolved first, else the first added), whose names and letters are the
/// same, so the later adds no ids to `index`. The one test of the `-subject` Bioseqs' adds
/// (`scope_index`) and the query Bioseqs' (`ScopeBioseqs::add_query_bioseq`), each with the keys
/// that its add makes. It asks the own keys alone (`ScopeIndex::finds_itself`), which is
/// `ScopeIndex::finds` wherever an equal Bioseq is found: an index holds a Bioseq only by the ids
/// of its add, so an equal one holds the id itself under each of its own keys, and an id with no
/// own key has no weak key (a text Seq-id with neither accession nor name, or none of a text
/// tree: `relation::weak_keys`); where the own keys find nothing, the weak keys are not made.
fn repeated_bioseq(
    index: &ScopeIndex,
    first_own: &OwnKeys,
    equal: impl Fn(usize) -> bool,
) -> Option<usize> {
    match index.finds_itself(first_own) {
        Some(Finds::One(earlier)) if equal(earlier) => Some(earlier),
        _ => None,
    }
}

// NCBI reference (598d8ae6): c++/src/objmgr/scope_info.cpp:865-882
// NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_tree.cpp:1444-1487
// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:659-698
// NCBI reference (598d8ae6): c++/src/objects/seqloc/Textseq_id.cpp:178-225
/// The `-subject` Bioseq or Bioseqs of `subjects` that NCBI's scope finds for `id`, whose own keys
/// are `own` ([`OwnKeys::of`], made once by the caller for its lookups of `id`; `ScopeIndex::finds`
/// of `index`, their `scope_index`, each key looked up once), in a lookup whose handles' unpacked
/// accessions are `blockers` (`ScopeBioseqs::with_blockers`: they hold those of every `-subject`
/// Bioseq's ids, which the scope holds from the start, `start_handles`): a Bioseq that holds `id`
/// itself (its handle, `ScopeIndex::finds_own_key`: the only Bioseq with the own key of `id` may
/// hold another handle of that key, `gb|A|NAMEY` for `gb|A|`, and is then one of the walk, where
/// `gb|A.1|` is better; cells `own_l` and `own_q` of line RG-F3 item WKF-L3 review 9 H-1, NCBI
/// BLAST+ 2.17.0 rc 0); none where NCBI finds `id` by its handle alone and only another handle of
/// its key is held (`found_by_handle_alone`: a patent's other number); else those that `id` matches
/// weakly by an id that the exact rule of the pair takes (`relation::loaded_find`), and of several
/// the one that the scope takes among the handles found (`relation::weak_match_choice`: an accession
/// without a version finds its highest version, as the archive lists it, line DBID item s7wk-a11),
/// a handle's Bioseq being the first added of its holders, of which equal copies are one
/// (`scope_index`); several where that choice is not sure. A `pir` or `prf` accession alone that
/// packs, such as `pir|AB12|`, finds a Bioseq that holds that name alone (`gb||AB12`) where
/// no handle of the name's tree holds an unpacked accession of its prefix at the lookup (line
/// RG-F3 item WKF): NCBI's own archive carries such an id (its `-subject` run lists a record
/// `lcl|AB12|gb||AB12` in the place of a later `pir|AB12|`), and its blast_formatter finds that
/// Bioseq for `pir|AB12|` there, and not where the query is `gb|AB34|NAMEX` (probe of line DBID
/// item s7dl, `blastdb-ids-20261021/R/ad85/s7dl/m2/probe/`, n_s1 and c_s1q). Where the handles are
/// not known (`NameBlockers::Unknown`), refused ([`subject_unsure`]) where they decide whether a
/// handle is found (`LoadedFind::Unsure`, line RG-KB item 12i-c): of the one Bioseq that the keys
/// find, where none of its ids is surely found; of several, any such handle. The walk of the
/// handles found orders those of one packed value by the ranks of their records that `ranks`
/// gives (`ScopeBioseqs::handle_ranks`, asked only there; line RG-F3 item WKF-L3). Where `index`
/// holds only some of `subjects` (the Bioseqs that NCBI's scope found before, those of
/// `among`: [`SubjectScope`]), the lookup is among those alone, the handles being all of
/// theirs. Of two
/// Bioseqs that are not equal and hold the id's own handle, or the one handle that the walk
/// finds, the one that `tied` says ([`first_added`]: in the first object the first added, inside
/// and outside the Bioseqs found before; line RG-F3 item WKF-L3 review 3
/// M-3, cells `La3` to `La6` and `M3i_b`, NCBI BLAST+ 2.17.0 rc 0, each twice), the holders by
/// another handle aside (another name or release of an accession.version, `id 7` and
/// `str "7"`; review 4, cells `M11a` and `M11b`): which Bioseq a later handle of a family
/// finds is the object's scope's order of lookups ([`SubjectScope::replay`]; review 6 M-r).
/// `Finds::Several` is a pick by memory addresses, which LOSAT does not follow. blast_formatter's
/// lookups know the handles wherever a `-subject` Bioseq holds a name alone (`ScopeBioseqs`
/// keeps them for its trees), so they find or skip that Bioseq as NCBI does and never refuse it:
/// NCBI's own `-subject` archive of probe n_s1 is written (line RG-KB item 12i-d, decision
/// KB-12id-1); one that asks `Unknown` has no name alone among the `-subject` Bioseqs to find.
fn subject_finds<'h>(
    index: &ScopeIndex,
    among: Option<&[bool]>,
    (subjects, tied): (&[Bioseq<'_>], TiedSubjects),
    own: &OwnKeys,
    id: &ParsedSeqId,
    blockers: NameBlockers<'_>,
    ranks: impl FnOnce() -> &'h HandleRanks,
) -> std::result::Result<Option<Finds>, SubjectMiss> {
    let skipped = |at: usize| among.is_some_and(|among| !among[at]);
    let holds = |at: usize| subjects[at].ids().any(|held| held == id);
    let found = match index.finds_own_key(own, id, blockers, holds) {
        Some(Finds::Several) => {
            // The own key holds several, or one that need not hold the id's own handle.
            let handle = handle_key(id);
            let holds_handle =
                |at: usize| subjects[at].ids().any(|held| handle_key(held) == handle);
            let mut holders = (0..subjects.len()).filter(|&at| !skipped(at) && holds_handle(at));
            match holders.next() {
                // The first added that holds its own handle.
                Some(first) => return first_added(subjects, first, holders, tied),
                None if found_by_handle_alone(id) => return Ok(None),
                // The keys of other handles alone (another name or release): the walk of those.
                None => Some(Finds::Several),
            }
        }
        Some(found) => return Ok(Some(found)),
        None => index.found_weakly(id, blockers),
    };
    if found.is_none() {
        return Ok(found);
    }
    let finds = |id_held: &ParsedSeqId| finds_held(subjects, id_held, id, blockers);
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
            Err(SubjectMiss::Unsure)
        } else {
            Ok(None)
        };
    }
    let (held, later) = walk_holders(subjects, skipped, id, blockers)?;
    if held.is_empty() {
        return Ok(None);
    }
    match weak_match_choice_in(&held, ranks()) {
        Some(at) => {
            let others = later.iter().filter(|&&(first, _)| first == at);
            first_added(subjects, at, others.map(|&(_, other)| other), tied)
        }
        None => Ok(found),
    }
}

// NCBI reference (598d8ae6): c++/src/objmgr/data_source.cpp:1449-1468
/// The handles of the walk of [`subject_finds`] (`x_GetSeqMatch`'s weak matches of `id`, at the
/// handles whose unpacked accessions are `blockers`) among `subjects` but those that `skipped`
/// leaves out: each handle with its first added Bioseq (`held`, in the order of the Bioseqs), and
/// the later Bioseqs of a handle (`later`: the first, the later one).
#[allow(clippy::type_complexity)]
fn walk_holders<'r>(
    subjects: &[Bioseq<'r>],
    skipped: impl Fn(usize) -> bool,
    id: &ParsedSeqId,
    blockers: NameBlockers<'_>,
) -> std::result::Result<(Vec<(&'r ParsedSeqId, usize)>, Vec<(usize, usize)>), SubjectMiss> {
    let mut held: Vec<(&ParsedSeqId, usize)> = Vec::new();
    let mut later: Vec<(usize, usize)> = Vec::new();
    for (at, &bioseq) in subjects.iter().enumerate() {
        if skipped(at) {
            continue;
        }
        for id_held in bioseq.ids() {
            match finds_held(subjects, id_held, id, blockers) {
                LoadedFind::Found => {}
                LoadedFind::NotFound => continue,
                LoadedFind::Unsure => return Err(SubjectMiss::Unsure),
            }
            match held.iter().find(|&&(other, _)| one_handle(other, id_held)) {
                None => held.push((id_held, at)),
                Some(&(_, first)) if first != at => later.push((first, at)),
                Some(_) => {}
            }
        }
    }
    Ok((held, later))
}

/// How the lookup of `id` at the handles whose unpacked accessions are `blockers` finds the
/// handle `id_held` of a `-subject` Bioseq (`relation::loaded_find`, with the handles of the ids
/// of `subjects`; [`subject_finds`]).
fn finds_held(
    subjects: &[Bioseq<'_>],
    id_held: &ParsedSeqId,
    id: &ParsedSeqId,
    blockers: NameBlockers<'_>,
) -> LoadedFind {
    let registered = || subjects.iter().flat_map(|bioseq| bioseq.ids());
    loaded_find(std::slice::from_ref(id_held), registered, id, blockers)
}

// NCBI reference (598d8ae6): c++/src/objmgr/priority.cpp:155-168
/// Which of the `-subject` Bioseqs that are not equal and hold one Seq-id an object's scope finds
/// for it ([`first_added`]). NCBI makes the `-subject` Bioseqs' own scope once, in their order,
/// and copies it into the formatter's scope of each object in the order of memory addresses.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
enum TiedSubjects {
    /// The first added: in the run's first object, whose addresses follow the order of the adds,
    /// and in the XML, XML2 and JSON reports.
    #[default]
    FirstAdded,
    /// The one that the memory addresses decide: in objects 2..N of the other formats but
    /// `-outfmt 11`, whose scope is made for each object (line RG-F3 item WKF-L3, decision D110-2:
    /// cells `na0_len`, `na2_len` and `na3_len` at 17, NCBI BLAST+ 2.17.0 rc 0, whose output
    /// changes with the allocator's settings).
    ByAddress,
    /// [`TiedSubjects::ByAddress`] at `-outfmt 11`, which writes the Bioseq whole, its annotations
    /// too: no two that are not equal are written alike (review 9 M-3, decision D111-1: cells
    /// `c11l` and `c11m`, NCBI BLAST+ 2.17.0 rc 0, whose output changes with the allocator's
    /// settings).
    ByAddressWhole,
}

impl TiedSubjects {
    /// Of the object begun last in a format whose scope is made for each object.
    fn of_object(loaders: &LoaderRun) -> Self {
        if loaders.first_object() {
            TiedSubjects::FirstAdded
        } else {
            TiedSubjects::ByAddress
        }
    }

    /// Of the object begun last at `-outfmt 11`.
    fn of_archive(loaders: &LoaderRun) -> Self {
        match Self::of_object(loaders) {
            TiedSubjects::ByAddress => TiedSubjects::ByAddressWhole,
            tied => tied,
        }
    }
}

// NCBI reference (598d8ae6): c++/src/objmgr/data_source.cpp:240-250, 1389-1431
// NCBI reference (598d8ae6): c++/src/objmgr/scope_info.cpp:920-939
// NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:2505-2524
/// The `-subject` Bioseq `first` (a position in `subjects`) that NCBI's scope finds for a Seq-id
/// held by it and the later Bioseqs `others` ([`subject_finds`]). NCBI gives each Bioseq that a
/// scope adds a version below the one added before, and the scope and the data source both keep
/// the best. So the first added is found in the `-subject` Bioseqs' own scope, and in the
/// formatter's scope where that was filled in the same order ([`TiedSubjects::FirstAdded`]).
/// Where memory addresses gave the order ([`TiedSubjects::ByAddress`]), the first added stands
/// for all only where no later lookup and no report tells them apart ([`same_shown`]; at
/// `-outfmt 11`, [`TiedSubjects::ByAddressWhole`], never, as they are not equal); else
/// `Finds::Several`, which the readers refuse.
///
/// Where some of `others` that are not equal to `first` have no title descriptor,
/// [`SubjectMiss::UntitledTie`] with those: the lookup binds the Seq-id to `first`, and where
/// NCBI then makes the title of one of those of its annotations, it warns that the id is resolved
/// to another Bioseq (cell `T1` of review 3 M-3, line RG-F3 item WKF-L3), which LOSAT does not
/// write ([`ScopeBioseqs::made_titles`]).
fn first_added(
    subjects: &[Bioseq<'_>],
    first: usize,
    others: impl IntoIterator<Item = usize>,
    tied: TiedSubjects,
) -> std::result::Result<Option<Finds>, SubjectMiss> {
    let value = subjects[first].value().value;
    let mut untitled = Vec::new();
    for at in others {
        if subjects[at].value().value == value {
            continue;
        }
        let alike = match tied {
            TiedSubjects::FirstAdded => true,
            TiedSubjects::ByAddress => same_shown(subjects[first], subjects[at]),
            TiedSubjects::ByAddressWhole => false,
        };
        if !alike {
            return Ok(Some(Finds::Several));
        }
        if subjects[at].title().is_none() {
            untitled.push(at);
        }
    }
    if untitled.is_empty() {
        Ok(Some(Finds::One(first)))
    } else {
        Err(SubjectMiss::UntitledTie { first, untitled })
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:155-193
/// Whether every report shows the same of two `-subject` Bioseqs that hold one Seq-id, and every
/// lookup after it finds the same: all their Seq-ids are equal, in order, and their descriptors
/// (every title, the binary definition lines) and what a query's report shows ([`same_report`]:
/// title, length and letters). A Seq-id that only one of them holds tells them apart though no
/// report shows it: a later lookup by an id that matches it finds that Bioseq before any other
/// where the scope found it before, so its bytes follow the address too (cells `c3l` and `c3lb` of
/// line RG-F3 item WKF-L3 review 9 M-2, NCBI BLAST+ 2.17.0 rc 0, whose output changes with the
/// allocator's settings; decision D111-1). Their annotations may differ: no report shows them but
/// `-outfmt 11`'s archive ([`TiedSubjects::ByAddressWhole`]).
fn same_shown<'r>(one: Bioseq<'r>, other: Bioseq<'r>) -> bool {
    let descriptors = |bioseq: Bioseq<'r>| {
        let descriptors = bioseq.value().get(member::bioseq::DESCR);
        descriptors.map(|descriptors| descriptors.value)
    };
    one.ids().eq(other.ids()) && descriptors(one) == descriptors(other) && same_report(one, other)
}

/// Why [`subject_finds`] gives no answer, its words made where a caller refuses ([`Self::words`]).
#[derive(Clone, Debug, PartialEq, Eq)]
pub(super) enum SubjectMiss {
    /// The other handles of the run decide whether a Bioseq is found ([`subject_unsure`]).
    Unsure,
    /// The first added (`first`, its position) of `-subject` Bioseqs that are not equal and hold
    /// the Seq-id, whose later holders `untitled` have no title descriptor ([`first_added`]; in
    /// an object of [`TiedSubjects::ByAddress`] only where [`same_shown`]): a row's subject lookup
    /// takes `first` and notes `untitled`, whose titles are refused where they are made
    /// ([`ScopeBioseqs::row_subjects_holding`]), in a run whose queries' lookup did not take a query
    /// location's Bioseq for the id (`ScopeBioseqs::subjects_holding`); the lookup of an outfmt 7
    /// header's subject refuses it ([`subject_untitled_tie`]); the others take `first`
    /// ([`Self::taken`]).
    UntitledTie { first: usize, untitled: Vec<usize> },
    // NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:482-487
    // NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:2117-2157, 2935-2969
    /// A Seq-id that no lookup before resolved, looked up after an XML2/JSON object 2..N added
    /// the `-subject` Bioseqs again ([`SubjectScope::readded`]): two copies of them hold it and
    /// NCBI's lookup finds no Bioseq; the report's `Hit` is then the unloaded subject's, whose
    /// length is that of the `-subject` Bioseq at `source`, which the data source finds for the
    /// Seq-id (`ScopeBioseqs::subject_conflict`). Where the data source's walk of the handles
    /// that the Seq-id matches weakly meets several alike, each copy still finds one, so the
    /// lookup conflicts as well (cell `F3o` of WKFL3-14j); `source` is then the one that the
    /// walk takes by the ranks of the records that the first object made, which the one scope
    /// keeps (`LoaderRun::object_ranks`, decision D93-4: cells `F3x_15` and `F3y_15`, whose
    /// lengths differ, and `F3o`, `F3w` of WKFL3-16j2). Where those ranks do not order them
    /// (`subject_finds`' several), `source` is the first added of their Bioseqs
    /// (`walk_holders`), and `by_address` says that their lengths differ: NCBI's length is then
    /// that of the one which its walk takes by the memory addresses of its records, which a
    /// reader of the length refuses ([`PICKED_BY_ADDRESS`]; where no length is read, as of an
    /// interval location, or the lengths are equal, any of them gives NCBI's bytes).
    Conflict { source: usize, by_address: bool },
}

impl SubjectMiss {
    fn words(&self) -> Cow<'static, str> {
        match self {
            SubjectMiss::Unsure => subject_unsure(),
            SubjectMiss::UntitledTie { .. } => subject_untitled_tie(),
            SubjectMiss::Conflict { .. } => Cow::Borrowed(SUBJECT_CONFLICT),
        }
    }

    /// What NCBI's scope finds where the lookup makes no row's title: the first added of an
    /// [`SubjectMiss::UntitledTie`]; any other miss stays.
    fn taken(self) -> std::result::Result<Option<Finds>, SubjectMiss> {
        match self {
            SubjectMiss::UntitledTie { first, .. } => Ok(Some(Finds::One(first))),
            miss => Err(miss),
        }
    }
}

/// A query location's lookup `found` (`ScopeBioseqs::locations_holding`) as a subject
/// lookup reads it: two copies of the `-subject` Bioseqs that hold the Seq-id
/// ([`SubjectMiss::Conflict`]) find none of the queries, and the `-subject` Bioseqs' lookup gives
/// that miss (`ScopeBioseqs::subjects_holding`: the `catch`'s `Hit`, cell `LFc` of WKFL3-16f);
/// the lookup of a row's query reads the data source's Bioseq instead
/// (`ScopeBioseqs::row_query`).
fn subject_side(
    found: std::result::Result<Option<Finds>, SubjectMiss>,
) -> std::result::Result<Option<Finds>, SubjectMiss> {
    match found {
        Err(SubjectMiss::Conflict { .. }) => Ok(None),
        found => found,
    }
}

/// LOSAT's words for a Seq-id of a later object of an XML2 or JSON report whose lookup finds two
/// copies of the `-subject` sequences ([`SubjectMiss::Conflict`]), where a lookup other than a
/// `Hit`'s subject reads it.
const SUBJECT_CONFLICT: &str = "a subject id of a later archive object that two copies of the \
    -subject sequences hold, read by a lookup other than its hit's";

/// LOSAT's words for a `-subject` Bioseq that NCBI's scope finds for a Seq-id or not by the other
/// handles of the run ([`subject_finds`], `seqid::relation::UNSURE_FIND`).
fn subject_unsure() -> Cow<'static, str> {
    Cow::Owned(format!("a Seq-id and a -subject sequence {UNSURE_FIND}"))
}

// NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:2505-2524
/// LOSAT's words for a Seq-id that `-subject` Bioseqs hold that are not equal, a later one of them
/// without a title descriptor ([`SubjectMiss::UntitledTie`]), where an outfmt 7 header's subject
/// is looked up by it (`subject_header_texts`): NCBI takes the first added and can warn about the
/// later one as it makes that one's title, which LOSAT does not write.
fn subject_untitled_tie() -> Cow<'static, str> {
    Cow::Borrowed(
        "a Seq-id that two -subject Bioseqs of the request hold that are not equal, the later one \
         without a title of its own, where NCBI BLAST+ 2.17.0 takes the first and can write a \
         warning about the later one, which LOSAT does not write",
    )
}

// NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:3136-3157
/// LOSAT's words, after "a subject Bioseq", for the title of a `-subject` Bioseq without a title
/// descriptor a Seq-id of which a row's subject lookup found in an earlier added `-subject` Bioseq
/// not equal to it (`ScopeBioseqs::made_titles`).
const UNTITLED_TIE_TITLE: &str = "without a title of its own, a Seq-id of which names an earlier \
    -subject Bioseq of the request that is not equal to it, whose title NCBI BLAST+ 2.17.0 makes \
    with a warning about that Seq-id, which LOSAT does not write";

// NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:1788-1800, 3138-3205
/// LOSAT's words for a title that NCBI makes with `GetSynonyms`, which binds a Seq-id that a later
/// lookup of the report reads ([`SubjectScope::titles_bind`]).
const UNTITLED_BINDS: &str =
    "a Bioseq without a title of its own, a Seq-id of which is or matches \
    one that names another Bioseq of the request, where NCBI BLAST+ 2.17.0 takes the Bioseq \
    without a title for that Seq-id once it has made its title";

// NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_tree.cpp:3552-3572
/// LOSAT's words for a lookup of a PDB id without a release date that NCBI answers with the Bioseq
/// of the same chain with one ([`SubjectScope::dates_mix`]).
const PDB_DATED: &str = "a PDB Seq-id without a release date whose chain another Bioseq of the \
    request holds with a release date, where NCBI BLAST+ 2.17.0 takes the Bioseq with the release \
    date for that Seq-id";

// NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:150-166, 202-219
/// The unpacked accessions of the handles that NCBI's process holds before the object's lookups
/// (`ScopeBioseqs::handles`): of the query Bioseqs' ids (`AddBioseq`), the query locations' ids
/// and the `-subject` Bioseqs' ids (line RG-F3 item WKF, probes A2sL, A2qL, G1L, K1L), and those
/// that the BLAST database loaders keep from the archive's earlier objects
/// ([`start_handles_of`]).
fn start_handles(
    queries: &[QueryEntry<'_>],
    subjects: &[Bioseq<'_>],
    loaders: &LoaderRun,
    trees: u32,
) -> UnpackedAccessions {
    let query_ids = queries.iter().flat_map(|query| {
        (query.bioseq().into_iter().flat_map(Bioseq::ids)).chain(&query.located_ids)
    });
    let subject_ids = subjects.iter().flat_map(|&bioseq| bioseq.ids());
    start_handles_of(query_ids.chain(subject_ids), loaders, trees)
}

/// The unpacked accessions of the handles that NCBI's process holds at a lookup: those that the
/// BLAST database loaders keep from the archive's earlier objects (`loaders`,
/// `LoaderRun::earlier_unpacked`) and those of the Seq-ids `ids` (of the Bioseqs that the scope
/// holds and the handles made before), of the trees `trees` alone, as every later note
/// (`UnpackedAccessions::in_trees`). The one builder of the object's scope ([`start_handles`])
/// and of XML2/JSON's query data sources (`structured.rs` `ScopeSources`).
pub(super) fn start_handles_of<'i>(
    ids: impl IntoIterator<Item = &'i ParsedSeqId>,
    loaders: &LoaderRun,
    trees: u32,
) -> UnpackedAccessions {
    let mut held = loaders.earlier_unpacked(trees);
    held.extend(ids.into_iter().filter_map(unpacked_accession));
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
/// earlier one that the scope finds for its first id adds none (`repeated_bioseq`), as the copy
/// of an earlier record that NCBI's archive lists in the place of a record whose id finds it
/// (`report::db_subject::archive_listed`, line DBID item s7wk-a11); any other two Bioseqs of one
/// id stay several.
/// Each id's own keys are asked once (`own`: of the object's table, [`Handles`]), for the test and
/// the add.
pub(super) fn scope_index(
    subjects: &[Bioseq<'_>],
    mut own: impl FnMut(&ParsedSeqId) -> OwnKeys,
) -> ScopeIndex {
    let mut index = ScopeIndex::default();
    for (at, &bioseq) in subjects.iter().enumerate() {
        let mut ids = bioseq.ids();
        let Some(first) = ids.next() else {
            continue;
        };
        let first_own = own(first);
        let equal = |earlier: usize| subjects[earlier].value().value == bioseq.value().value;
        if repeated_bioseq(&index, &first_own, equal).is_none() {
            let rest = ids.map(|id| (id, own(id)));
            for (id, keys) in std::iter::once((first, first_own)).chain(rest) {
                index.add_keys(at, keys.keys(), id);
            }
        }
    }
    index
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:149-166, 202-209, 235-240
// NCBI reference (598d8ae6): c++/include/algo/blast/api/sseqloc.hpp:155-160, 262-266
/// The ranks of the records of the handles that NCBI's process makes for a request of the query
/// Bioseqs `queries` and the `-subject` Bioseqs `subjects` (`relation::HandleRanks`), as it makes
/// them: the query Bioseqs' ids (`x_ExtractQueries`: each query Bioseq's, in order), then the
/// `-subject` Bioseqs' ids, in order (`s_ConvertSubjects2TSeqLocVector`); those that may lie in
/// the memory of an outgrown list have their place at most (`relation::takes_outgrown_list`: 8
/// bytes a query, 32 a `-subject` Bioseq), and so have those of the 2nd `-subject` Bioseq after 2 queries and of the
/// 1st after 3 where a query made the record of another `-subject` Seq-id: NCBI BLAST+ 2.17.0 put
/// them before the queries' records in some malloc settings and after them in others. A query
/// location's Seq-id makes no record there (`CBlastSearchQuery` keeps the location,
/// [`request_bioseqs`]); its lookups make one later, which no Bioseq holds, unless a `-subject`
/// Bioseq's add made it:
/// so it ranks no handle that a lookup takes (line RG-F3 item WKF-L3, review 1 M1: cells
/// `LxU_gp`, `LxU_pg`). The one producer of the ranks, of the run's first object's request alone:
/// made by the first walk of that object that needs them (`ScopeBioseqs::handle_ranks`,
/// `SubjectScope::finds_in`), and kept for XML2/JSON objects 2..N
/// ([`LoaderRun::keep_first_ranks`], [`LoaderRun::object_ranks`]).
fn request_ranks<'q>(
    queries: impl IntoIterator<Item = Bioseq<'q>>,
    subjects: &[Bioseq<'q>],
) -> HandleRanks {
    let mut ranks = HandleRanks::default();
    let mut asked = 0;
    for query in queries {
        asked += 1;
        ranks.add_bioseq(query.ids(), !takes_outgrown_list(asked, 8));
    }
    let shared =
        (subjects.iter().flat_map(|bioseq| bioseq.ids())).any(|id| ranks.rank(id).is_some());
    for (nth, subject) in (1..).zip(subjects) {
        let unsteady = shared && matches!((asked, nth), (2, 2) | (3, 1));
        ranks.add_bioseq(subject.ids(), !(unsteady || takes_outgrown_list(nth, 32)));
    }
    ranks
}

/// The query Bioseqs of the queries `queries` whose ids [`request_ranks`] ranks: each query's
/// Bioseq but a query location's.
fn request_bioseqs<'q, 'r>(queries: &'q [QueryEntry<'r>]) -> impl Iterator<Item = Bioseq<'r>> + 'q {
    (queries.iter())
        .filter(|query| query.location.is_none())
        .filter_map(QueryEntry::bioseq)
}

/// Object 1's query data source in the scope of an XML2/JSON object 2..N
/// ([`QueryDataSource::Obj1`]). The object's queries are in the order of its own results, not in
/// that in which object 1 added its Bioseqs, which decides the first added of several that hold
/// an id: so each Bioseq is numbered here by its rank in object 1's order
/// (`QueryEntry::obj1_source`), of one Bioseq given as two queries the earlier query first.
struct Obj1Source {
    /// The ids of the Bioseqs, each under its rank; one equal to an earlier one adds none
    /// (`ScopeBioseqs::add_query_bioseq`).
    index: ScopeIndex,
    /// The query of each rank.
    queries: Vec<usize>,
}

/// The request's Bioseqs as NCBI's scope finds them by id (`id_scope::ScopeIndex::finds`: a
/// Bioseq of the id itself, else one that the id matches weakly; a versioned text Seq-id finds no
/// Bioseq of that accession without its version): the queries' scope, which blast_formatter adds
/// before the database's loader and the `-subject` Bioseqs' scope (at
/// `kSubjectsDataLoaderPriority`), so that a query Bioseq is found first.
pub(super) struct ScopeBioseqs<'b, 'r> {
    pub(super) queries: &'b [QueryEntry<'r>],
    /// The ids of the queries given as Bioseqs (each query whose `QueryEntry::location` is
    /// `None`: a query Bioseq of the object, a Bioseq that an earlier object's location took
    /// and the scope kept, a report held past its object's query Bioseq), which NCBI's query
    /// data source holds, each at the index of the first query of its sequence; a query Bioseq
    /// equal to an earlier one adds none (`add_query_bioseq`). Of an XML2/JSON object 2..N,
    /// object 1's query Bioseqs are in `obj1_ids` instead ([`QueryDataSource`]).
    pub(super) query_ids: ScopeIndex,
    /// Of an XML2/JSON object 2..N, the ids of the queries whose Bioseqs are object 1's
    /// (`QueryEntry::in_obj1_source`): object 1's query data source, which answers a lookup
    /// before the others (`query_bioseqs_holding`); `None` where the scope holds none of them
    /// (object 1, every other format).
    obj1_ids: Option<Obj1Source>,
    /// The ids of the `-subject` Bioseqs that the query locations took (`query_of`), which no
    /// query data source holds: the `-subject` Bioseqs' data source gives them
    /// (`locations_holding`), and the lookups of a query location's Bioseq read them
    /// (`location_bioseqs_holding`). Each query is a Bioseq or a location on its own, so a
    /// scope holds either kind or both (a report held past its object, flushed by an object of
    /// the other kind: rows `wkfl3_LFm_15`, `wkfl3_G1_15p0` and `wkfl3_G2_15p0` of line RG-F3
    /// item WKF-L3).
    location_ids: ScopeIndex,
    /// The ids by which a row's query id finds a non-Bioseq query (the database Bioseq's of a
    /// query location that the database holds, and the Seq-id of a location that no place holds,
    /// `QueryEntry::unresolved`), at the index of the first query of its sequence. Query Bioseqs
    /// are indexed in `query_ids` and `obj1_ids` alone (every caller asks them first).
    row_ids: ScopeIndex,
    /// The first query of each located sequence (`QueryEntry::scope_sequence`, populated only for
    /// `SeqLocList` queries; `BioseqSet` queries have distinct `Bioseq::place()` values and are
    /// never looked up by database sequence).
    query_of: FxHashMap<ScopeSequence, usize>,
    pub(super) subjects: &'b [Bioseq<'r>],
    pub(super) subject_ids: ScopeIndex,
    /// Which of tied `-subject` Bioseqs a lookup finds, also after the replay
    /// ([`Self::of_object`], `SubjectScope::tied`).
    tied: TiedSubjects,
    /// The run's ([`LoaderRun`]), and whether the archive file has more than one object.
    title_risk: Rc<std::cell::Cell<RunRisk>>,
    several: bool,
    /// The handles of the text ids of the Bioseqs of each [`QueryDataSource`] (`obj1_ids`,
    /// `query_ids`, `location_ids`), each made by the first lookup whose keys find several of
    /// them (`source_holding`).
    added_handles: [OnceCell<AddedHandles>; 3],
    /// The ranks of the records of the queries' and the `-subject` Bioseqs' handles, which order
    /// the handles that an id matches alike (`relation::weak_pick`): of the run's first object,
    /// made by the first lookup that finds several handles (`handle_ranks`); of a later object,
    /// those of the first object that XML2/JSON's one scope keeps, else none, from the start
    /// (`LoaderRun::object_ranks`).
    ranks: OnceCell<Arc<HandleRanks>>,
    /// The type of the first id of each family of packed accessions of the request
    /// ([`Self::first_of_another_type`], which makes it at its first question).
    /// At `-outfmt 5` with several objects from the start ([`LoaderRun::note_packed_types`]).
    first_types: OnceCell<Rc<PackedTypes>>,
    /// The unpacked accessions of the handles that NCBI's process holds so far
    /// (`UnpackedAccessions`), which decide a `pir` or `prf` accession's match to a name alone
    /// (`relation::NameBlockers`): kept only where a data source here holds a name alone, the
    /// only ids that match can find, and of those ids' trees alone
    /// (`ScopeIndex::only_name_trees`), and of every text tree where a lookup can take a
    /// database load's name alone ([`load_names`]); `None` elsewhere (a lookup there takes no
    /// borrow).
    handles: Option<RefCell<UnpackedAccessions>>,
    /// The `-subject` Bioseqs (positions) without a title descriptor that a row's subject lookup
    /// found a Seq-id of in an earlier added `-subject` Bioseq not equal to them
    /// (`row_subjects_holding`; at `-outfmt 13` to `16` also those of the objects before,
    /// `carry_untitled_ties`), whose titles are refused where they are made (`made_titles`).
    untitled_ties: RefCell<Vec<usize>>,
    /// For each query Bioseq of the request, the query Bioseq that the scope finds for its
    /// Seq-id in NCBI's query vector and for its result's (`QueryEntry::seq_ids`:
    /// `query_bioseq_of`), [`NO_BIOSEQ`] where none or several do and for a query location:
    /// asked once with the keys that the adds made (`with_query_ids`), and what XML2/JSON's one
    /// scope binds them to (`bind_queries`), for `shown_bioseq` and `QueryLookups::block_query_found`.
    bioseqs_found: Vec<[u32; 2]>,
    /// The object's scope of the `-subject` Bioseqs of a run of query locations without a
    /// database (`QueryEntry::subject_scope`) or of query Bioseqs ([`Self::replay_subjects`]),
    /// which answers its lookups of the `-subject` Bioseqs; empty while its replay is `begun`.
    subject_scope: OnceCell<Arc<SubjectScope>>,
    /// That scope after the prefetch's lookups alone, until a reader asks what the lookups after
    /// them (of the plan `due`) can decide ([`Self::subject_scope`]).
    begun: RefCell<Option<SubjectScope>>,
    due: Option<PrefetchAligns<'b, 'r>>,
    /// The object's table of Seq-ids and handles ([`Handles`]) before its replay, which takes it
    /// into the `-subject` Bioseqs' scope (`SubjectScope::ids`); that of an object without one.
    table: Handles,
    /// What XML2/JSON's one scope binds the query data sources' Seq-ids to across objects
    /// ([`Self::bind_queries`]); empty elsewhere.
    query_binds: QueryBinds,
    /// The binary definition lines that the walks of the Bioseqs' descriptors found so far
    /// (`Self::deflines_field`).
    deflines_held: RefCell<DeflinesHeld<'r>>,
}

// NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:206-216, 1115-1126, 2117-2157
/// The answers of an XML2/JSON object 2..N's query data sources (object 1's query Bioseqs and
/// those that each object's `AddScope` added) that the document's one scope decides across
/// objects (`structured.rs` `ScopeSources`, `ScopeBindings`), each a [`BindAnswer`] at the number
/// of its handle in the object's one table ([`Handles`], the scope's: [`ScopeBioseqs::table`]), so
/// that a lookup, which has that number in its entry ([`IdEntry`]), reads its answer without a
/// search. Empty for object 1 and every format but XML2/JSON.
// NCBI reference (598d8ae6): c++/include/objmgr/impl/scope_info.hpp:569-572
// NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:1769-1784, 1813-1826
#[derive(Default)]
pub(super) struct QueryBinds {
    answers: Vec<Option<BindAnswer>>,
}

/// The query Bioseq of objects 2..N that the document's one scope binds a handle to.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum QueryPick {
    /// The one at this position in `structured::EarlierStore`.
    One(usize),
    /// One of several that hold the Seq-id alike and whose `Hit`s differ: NCBI's choice follows
    /// the addresses of their records, so a reader that shows what differs refuses
    /// ([`PICKED_BY_ADDRESS`]). `alike`: the first added where the report of a query shows the
    /// same of each (they differ in Seq-ids that it does not show).
    ByAddress { alike: Option<usize> },
}

impl QueryPick {
    /// The position in `structured::EarlierStore` of the one that the report of a query shows,
    /// where the archive decides what it shows.
    pub(super) fn reported(self) -> Option<usize> {
        match self {
            QueryPick::One(at) => Some(at),
            QueryPick::ByAddress { alike } => alike,
        }
    }
}

/// What the document's one scope gives the lookup of a handle ([`QueryBinds::answer`]).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum BindAnswer {
    /// The scope's query that holds the Bioseq that an earlier lookup bound to the handle.
    Bound(usize),
    /// Two objects' data sources find the handle and no lookup bound it: the lookup throws
    /// `CObjMgrException::eFindConflict` (line RG-F3 item WKF-L3, cells `H8`, `H10` of WKFL3-17c13
    /// and 17c14, `PB` of review 8 M-1, NCBI BLAST+ 2.17.0 rc 0, each twice). `at`: the scope's
    /// query of the first data source's Bioseq, whose length NCBI's `catch` gives; `by_address`:
    /// NCBI picks that Bioseq by memory addresses, of candidates that differ in length.
    Conflict { at: usize, by_address: bool },
    /// A query Bioseq that NCBI picks by memory addresses ([`QueryPick::ByAddress`]), with the
    /// query that a query's readers take for each of the candidates.
    ByAddress(Option<usize>),
    /// A sequence that is none of the query Bioseqs (the database's, by object 1's query
    /// locations, or a `-subject` Bioseq, by any lookup), which no query Bioseq answers after it:
    /// NCBI's scope resolves a handle once (rows `l5_ps3_13` to `l5_ps3_16`, NCBI BLAST+ 2.17.0
    /// rc 0: the `Hit`s of the database's `sp|P0E1A2.1|` are the database's, not the PSSM query
    /// Bioseq's that holds its Seq-id; rows `wkfl3_ds2_*`: object 2's query shows the `-subject`
    /// Bioseq that object 1's prefetch gave its Seq-id).
    Elsewhere,
}

impl QueryBinds {
    /// Whether the scope decides no handle: object 1, and every format but XML2/JSON.
    fn is_empty(&self) -> bool {
        self.answers.is_empty()
    }

    /// Gives the handle `handle` the answer `answer`; the first of a handle stays, as NCBI's
    /// scope resolves it once.
    pub(super) fn bind(&mut self, handle: u32, answer: BindAnswer) {
        let at = handle as usize;
        if at >= self.answers.len() {
            self.answers.resize(at + 1, None);
        }
        self.answers[at].get_or_insert(answer);
    }

    /// What the lookup of a Seq-id of the handle `handle` ([`IdEntry::handle`]) gives at the level
    /// of the document's one scope (after object 1's data source); `None` where the scope decides
    /// nothing for it, and for an id without a handle.
    pub(super) fn answer(&self, handle: Option<u32>) -> Option<BindAnswer> {
        *self.answers.get(handle? as usize)?
    }

    /// The query whose length the `catch` of a conflicting lookup of the handle `handle` gives, if
    /// its lookup conflicts, with whether NCBI picks it by memory addresses.
    fn conflict(&self, handle: Option<u32>) -> Option<(usize, bool)> {
        match self.answer(handle)? {
            BindAnswer::Conflict { at, by_address } => Some((at, by_address)),
            BindAnswer::Bound(_) | BindAnswer::ByAddress(_) | BindAnswer::Elsewhere => None,
        }
    }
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

impl<'r> DeflinesHeld<'r> {
    const NOT_ASKED: u32 = 0;
    const HOLDS_NONE: u32 = 1;
    const FOUND: u32 = 2;

    /// What the walk of the Bioseq of `source` found (`ScopeBioseqs::deflines_field`), made at the
    /// first ask for it, in a scope of the queries `queries` and the `-subject` Bioseqs
    /// `subjects`, the same at each ask.
    fn field(
        &mut self,
        (queries, subjects): (&[QueryEntry<'r>], &[Bioseq<'r>]),
        source: &SubjectSource,
    ) -> Option<DeflinesField<'r>> {
        let place = match *source {
            SubjectSource::Query(at) => at,
            SubjectSource::Bioseq(at) => queries.len() + at,
            SubjectSource::Database { .. } | SubjectSource::NoBioseq(_) => return None,
        };
        match self.asked.get(place).copied() {
            None | Some(Self::NOT_ASKED) => {}
            Some(Self::HOLDS_NONE) => return None,
            Some(found) => return Some(self.found[(found - Self::FOUND) as usize]),
        }
        let bioseq = match place.checked_sub(queries.len()) {
            Some(at) => Some(subjects[at]),
            None => queries[place].bioseq(),
        };
        let field = bioseq.and_then(|bioseq| {
            crate::writedb::deflines::request_deflines_field(bioseq.value().value)
        });
        let answer = match field {
            None => Self::HOLDS_NONE,
            Some(field) => {
                let at = u32::try_from(self.found.len()).expect("a Bioseq index of u32 sources");
                self.found.push(field);
                at + Self::FOUND
            }
        };
        if self.asked.is_empty() {
            self.asked = vec![Self::NOT_ASKED; queries.len() + subjects.len()];
        }
        self.asked[place] = answer;
        field
    }
}

/// [`ScopeBioseqs::bioseqs_found`] where the scope finds no one query Bioseq.
const NO_BIOSEQ: u32 = u32::MAX;

/// A query's Seq-ids in NCBI's query vector and of its result (`QueryEntry::seq_ids`).
pub(super) type QueryIds<'q> = [Option<&'q ParsedSeqId>; 2];

// NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:206-216, 300-325, 2117-2155
// NCBI reference (598d8ae6): c++/src/objmgr/data_source.cpp:1438-1470
/// The data sources of NCBI's scope that hold the queries' Bioseqs, each of which a
/// [`ScopeBioseqs`] indexes apart, with its own handles (`added_handles`). NCBI's scope asks its
/// data sources by priority and the first priority that finds a Bioseq ends the lookup
/// (`x_FindBioseqInfo`); a data source finds the Bioseq of the id's own handle, else one that the
/// id matches weakly (`x_GetSeqMatch`). So object 1's query data source, at the priority that
/// `AddBioseq` gives (`kPriority_Default`, -1), answers an XML2/JSON object 2..N's lookups before
/// the query scope that each object 2..N's `AddScope` adds (priority 9), even by a weak match
/// where a later object's Bioseq holds the id itself (line RG-F3 item WKF-L3, cells `M3_15`,
/// `M3_16`, NCBI BLAST+ 2.17.0 rc 0, twice: object 2's Seq-align ids `prf||AB12` and `pir|AB12|`
/// find object 1's query `gb||AB12`, not object 2's own `prf||AB12`).
#[derive(Clone, Copy)]
enum QueryDataSource {
    /// Object 1's query data source in the scope of an XML2/JSON object 2..N (`obj1_ids`).
    Obj1 = 0,
    /// The query data sources of the scope's other queries given as Bioseqs (`query_ids`): those
    /// that the objects' `AddScope` adds, or the one of object 1 and every other format.
    Queries = 1,
    /// The `-subject` Bioseqs' data source, of the Bioseqs that the query locations took
    /// (`location_ids`).
    Locations = 2,
}

impl QueryDataSource {
    /// Whether this data source holds the Bioseq of the query `query` (the one owner of which
    /// index adds it, `with_query_ids`, and, of the other two than object 1's, whose ids its
    /// handles hold, `query_bioseq_ids`; object 1's are those of [`Obj1Source::queries`]).
    fn holds(self, query: &QueryEntry<'_>) -> bool {
        match self {
            QueryDataSource::Obj1 => query.location.is_none() && query.obj1_source.is_some(),
            QueryDataSource::Queries => query.location.is_none() && query.obj1_source.is_none(),
            QueryDataSource::Locations => query.location.is_some(),
        }
    }
}

/// A query Bioseq's ids in NCBI's query vector and its result's (`QueryEntry::seq_ids`), each
/// with its own keys, as `ScopeBioseqs::with_query_ids` asks them once.
type AskedIds<'q> = [Option<(&'q ParsedSeqId, OwnKeys)>; 2];

impl<'s, 'r> ScopeBioseqs<'s, 'r> {
    /// The binary definition lines of the request Bioseq of `source` (a query's or a `-subject`
    /// Bioseq), or why LOSAT refuses its descriptors: `None` where it holds none; a database
    /// sequence and a hit without a Bioseq are not request Bioseqs. The one walk of the
    /// Bioseq's descriptors by NCBI's rule (`request_deflines_field`), made at the first ask for
    /// this Bioseq and kept: the object's replay and its report walk those of the subjects that
    /// they read, each once ([`ScopeHeld::deflines_field`]). A
    /// refusal is kept as what the walk found and raised by the reader that asks for the lines.
    pub(super) fn deflines_field(&self, source: &SubjectSource) -> Option<DeflinesField<'r>> {
        (self.deflines_held.borrow_mut()).field((self.queries, self.subjects), source)
    }

    // NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:150-166, 211-219
    /// Adds the query Bioseq `bioseq` to `index`, the index of its data source
    /// ([`QueryDataSource`]), under the number `item` (above those added before), as NCBI's
    /// blast_formatter adds the request's query Bioseqs to its scope one by one (`AddBioseq`): a
    /// Bioseq equal to the one that the scope finds for its first id (a query record repeated
    /// exactly, which the search reads as the earlier record, line DBID item U1d:
    /// `query_batch::QueryScope::add`; `added` gives the Bioseq of a number) adds no ids, so the
    /// scope finds the earlier Bioseq for both, whose names and letters are its own; of any other
    /// two Bioseqs of one id the scope finds the first added (`queries_holding`).
    /// Each id's own keys are asked once (`own`: of the object's table, [`Handles`]), for the
    /// lookup and the add. Returns the query's ids in NCBI's query vector and its result's
    /// (`asked`, `QueryEntry::seq_ids`; the caller gives none for a query location) with their
    /// own keys, for their lookups after the adds (`with_query_ids`): the keys that the add made,
    /// or made here for an id that a repeated Bioseq does not add (64 bytes per query on a 64-bit
    /// target, freed when `with_query_ids` returns).
    fn add_query_bioseq<'q>(
        index: &mut ScopeIndex,
        item: usize,
        bioseq: Bioseq<'r>,
        added: impl Fn(usize) -> Option<Bioseq<'r>>,
        asked: QueryIds<'q>,
        mut own: impl FnMut(&ParsedSeqId) -> OwnKeys,
    ) -> AskedIds<'q> {
        let mut made: [Option<OwnKeys>; 2] = [None; 2];
        let mut keep = |id: &ParsedSeqId, keys: OwnKeys| {
            for (asked, made) in asked.iter().zip(&mut made) {
                if asked.is_some_and(|asked| std::ptr::eq(asked, id)) {
                    *made = Some(keys);
                }
            }
        };
        let mut ids = bioseq.ids();
        if let Some(first) = ids.next() {
            let first_own = own(first);
            keep(first, first_own);
            let equal = |earlier: usize| {
                added(earlier).is_some_and(|added| added.value().value == bioseq.value().value)
            };
            if repeated_bioseq(index, &first_own, equal).is_none() {
                index.add_keys(item, first_own.keys(), first);
                for id in ids {
                    let keys = own(id);
                    keep(id, keys);
                    index.add_keys(item, keys.keys(), id);
                }
            }
        }
        // An asked id that no add made keys for (of a repeated Bioseq) makes its own.
        let [query_id, result_id] = asked;
        let [query_own, result_own] = made;
        [
            query_id.map(|id| (id, query_own.unwrap_or_else(|| own(id)))),
            result_id.map(|id| (id, result_own.unwrap_or_else(|| own(id)))),
        ]
    }

    // NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:202-210
    /// The scope of the queries `queries` and the `-subject` Bioseqs `subjects`. Two locations of
    /// a `seq-loc-list` that name one sequence (`QueryEntry::scope_sequence`: two intervals of
    /// one Seq-id, or two Seq-ids of one Bioseq) are one Bioseq of NCBI's scope, whose rows and
    /// letters are the same for each: their ids find the first of them. The handles start with
    /// those that the run's loaders `loaders` keep from the archive's earlier objects, and are
    /// kept in every text tree where a lookup can take a database load's name alone
    /// (`load_names`: [`load_names`]).
    pub(super) fn new<'b>(
        queries: &'b [QueryEntry<'r>],
        subjects: &'b [Bioseq<'r>],
        loaders: &LoaderRun,
        load_names: bool,
    ) -> ScopeBioseqs<'b, 'r> {
        let table = Handles::default();
        Self::with_query_ids(queries, subjects, loaders, load_names, table, |at| {
            queries[at].seq_ids()
        })
    }

    /// [`new`](Self::new) for the object of `inputs`: with its loaders, and [`load_names`] of its
    /// database, its queries `queries` (`object_queries` of its request: their located ids only
    /// for a `seq-loc-list`, `ObjectInputs::seq_loc_list`; query Bioseqs have none, so that a
    /// query costs nothing there) and the Seq-aligns of its result sets `sets` of `alignments`.
    pub(super) fn of_object<'b>(
        inputs: &ObjectInputs<'_>,
        queries: &'b [QueryEntry<'r>],
        subjects: &'b [Bioseq<'r>],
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
        ScopeBioseqs {
            tied: TiedSubjects::of_object(inputs.loaders),
            ..Self::new(queries, subjects, inputs.loaders, load_names)
        }
    }

    /// [`new`](Self::new), where `ids` gives each query's `QueryEntry::seq_ids` (asked here once
    /// for each query, in order): a caller that asked them already hands those in, and one that
    /// reads them again (the XML, XML2 and JSON reports' `shown_of`) keeps them as they are asked.
    /// `table` is the object's table as its lookups before made it ([`Handles`]). The ids of the
    /// adds join it where the object's replay reads them (`-subject` Bioseqs without a scope of
    /// query locations, [`Self::replay_subjects`]); elsewhere the adds read it alone. A scope of
    /// query locations holds the object's table already (`PrefetchAligns::table`), which they read.
    pub(super) fn with_query_ids<'b>(
        queries: &'b [QueryEntry<'r>],
        subjects: &'b [Bioseq<'r>],
        loaders: &LoaderRun,
        load_names: bool,
        mut table: Handles,
        mut ids: impl FnMut(usize) -> QueryIds<'b>,
    ) -> ScopeBioseqs<'b, 'r> {
        let subject_scope = queries.iter().find_map(|query| query.subject_scope.clone());
        let replays = subject_scope.is_none() && !subjects.is_empty();
        if replays {
            table.reserve(queries.len() + subjects.len());
        }
        let mut own = |id: &ParsedSeqId| match &subject_scope {
            Some(scope) => scope.ids.own_keys(id),
            None if replays => table.entry(id).own,
            None => table.own_keys(id),
        };
        let mut query_ids = ScopeIndex::default();
        // Object 1's query Bioseqs, each with its position there, its query and that query's ids:
        // added after the others, in the order of object 1 ([`Obj1Source`]).
        let mut obj1_queries: Vec<(u32, usize, Bioseq<'r>, QueryIds<'b>)> = Vec::new();
        let mut location_ids = ScopeIndex::default();
        let mut row_ids = ScopeIndex::default();
        let mut query_of = FxHashMap::default();
        // Each query Bioseq's two ids that `bioseqs_found` asks, with the keys that the adds made.
        let mut asked: Vec<AskedIds<'_>> = vec![[None; 2]; queries.len()];
        for (at, query) in queries.iter().enumerate() {
            let query_seq_ids = ids(at);
            if query.location.is_some() {
                let sequence = query.scope_sequence();
                if query_of.contains_key(&sequence) {
                    continue;
                }
                query_of.insert(sequence, at);
            }
            match query.bioseq() {
                Some(bioseq) => {
                    // Each query in its own data source ([`QueryDataSource`]): a Bioseq of
                    // object 1's query data source or of the others, or the `-subject` Bioseq
                    // that a location took.
                    if let Some(position) =
                        (query.obj1_source).filter(|_| QueryDataSource::Obj1.holds(query))
                    {
                        obj1_queries.push((position, at, bioseq, query_seq_ids));
                        continue;
                    }
                    let (index, asked_ids) = if QueryDataSource::Locations.holds(query) {
                        (&mut location_ids, [None; 2])
                    } else {
                        (&mut query_ids, query_seq_ids)
                    };
                    let added = |earlier: usize| queries[earlier].bioseq();
                    asked[at] =
                        Self::add_query_bioseq(index, at, bioseq, added, asked_ids, &mut own);
                }
                None => {
                    for id in &query.located_ids {
                        row_ids.add(at, id);
                    }
                }
            }
        }
        let obj1_ids = (!obj1_queries.is_empty()).then(|| {
            // Stable: of one Bioseq given as two queries the earlier query stays first.
            obj1_queries.sort_by_key(|&(position, ..)| position);
            let mut index = ScopeIndex::default();
            let added = |rank: usize| Some(obj1_queries[rank].2);
            for (rank, &(_, at, bioseq, query_seq_ids)) in obj1_queries.iter().enumerate() {
                asked[at] = Self::add_query_bioseq(
                    &mut index,
                    rank,
                    bioseq,
                    added,
                    query_seq_ids,
                    &mut own,
                );
            }
            Obj1Source {
                index,
                queries: obj1_queries.iter().map(|&(_, at, ..)| at).collect(),
            }
        });
        let subject_ids = scope_index(subjects, &mut own);
        // A database load can hold a name alone in any text tree: where a lookup can take one
        // (`load_names`), every text tree's handles are kept from the start, as each lookup's
        // answer is that of the handles at its moment.
        let load_trees = if load_names {
            TEXT_TREES.iter().fold(0, |trees, &tree| trees | 1 << tree)
        } else {
            0
        };
        let trees = [&query_ids, &location_ids, &row_ids, &subject_ids]
            .into_iter()
            .chain(obj1_ids.as_ref().map(|obj1| &obj1.index))
            .fold(load_trees, |trees, index| trees | index.only_name_trees());
        let handles = (trees != 0).then(|| start_handles(queries, subjects, loaders, trees));
        let mut scope = ScopeBioseqs {
            queries,
            query_ids,
            obj1_ids,
            location_ids,
            row_ids,
            query_of,
            subjects,
            subject_ids,
            title_risk: Rc::clone(&loaders.title_risk),
            several: loaders.several_objects(),
            tied: TiedSubjects::default(),
            added_handles: Default::default(),
            ranks: (loaders.object_ranks()).map_or_else(OnceCell::new, OnceCell::from),
            first_types: (loaders.packed_types()).map_or_else(OnceCell::new, OnceCell::from),
            handles: handles.map(RefCell::new),
            untitled_ties: RefCell::new(Vec::new()),
            bioseqs_found: Vec::new(),
            // Empty in an object of query locations, whose scope took it.
            table,
            subject_scope: subject_scope.map_or_else(OnceCell::new, OnceCell::from),
            begun: RefCell::default(),
            due: None,
            query_binds: QueryBinds::default(),
            deflines_held: RefCell::default(),
        };
        // After every add: what the scope finds for each query Bioseq's two ids asked above (none
        // for a query location or a query without its Bioseq in the request). No handle blocks
        // these finds (`NameBlockers::Unknown` at any moment): each id is one of the query
        // Bioseq's own, whose exact handle the query data source holds (the Bioseq, or an earlier
        // one equal to it), and `x_GetSeqMatch` takes the exact handle before any weak match
        // (`ScopeIndex::finds_added` keeps the first Bioseq of the id's own key, which holds that
        // handle, and where its keys find several, that handle's holder): the moment of NCBI's
        // lookup (after the prefetch) decides nothing here. But object 1's query data source of an
        // XML2/JSON object 2..N answers before the others (`query_bioseqs_holding`), also by a
        // weak match: there every tree's weak keys count (`NameBlockers::Unknown`, a superset
        // only for a `pir` or `prf` accession alone that packs).
        let found = |asked: Option<(&ParsedSeqId, OwnKeys)>| {
            asked.map_or(NO_BIOSEQ, |(id, own)| {
                // No handle is bound yet (`bind_queries` asks these ids again after its binds).
                let entry = IdEntry { own, handle: None };
                match scope.queries_holding_keys(&entry, id, NameBlockers::Unknown) {
                    Ok(Some(Finds::One(at))) => {
                        u32::try_from(at).expect("a query index fits in u32")
                    }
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

    /// The query location of a database whose Seq-id has the handle of the local id `id` in any
    /// letter case: its lookup's answer is the handle's ([`first_local_lookups`]). `None` for a
    /// request of query Bioseqs, by one test.
    fn located_spelling(&self, id: &ParsedSeqId) -> Option<&QueryEntry<'r>> {
        self.queries.first()?.location.as_ref()?;
        let handle = local_handle(id)?;
        let Some(Finds::One(at)) = self.row_ids.finds(id) else {
            return None;
        };
        let location = self.queries[at].location.as_ref()?;
        (local_handle(location)? == handle).then(|| &self.queries[at])
    }

    /// The query Bioseq or Bioseqs of the request (`query_ids`) that NCBI's scope finds for `id`
    /// (none for a query location that the database holds, which only the database's loader
    /// gives, or that no place holds), by the one rule of Bioseqs added one by one
    /// (`ScopeIndex::finds_added`: the first added of those that hold `id`'s own handle, else of
    /// the handles that `id` matches weakly the first added of the one that NCBI's walk takes,
    /// `seqid::relation::weak_pick`); several where that walk ends at two.
    /// The miss of a query location's `-subject` lookup (`locations_holding`) is that lookup's,
    /// which the lookups of query ids refuse with its words (`row_query`, `accver_query`; review 3
    /// L-e2 of line RG-F3 item WKF-L3), but two copies' ([`SubjectMiss::Conflict`]), whose
    /// data source's Bioseq `row_query` reads.
    pub(super) fn queries_holding(
        &self,
        id: &ParsedSeqId,
    ) -> std::result::Result<Option<Finds>, SubjectMiss> {
        self.queries_holding_at(&self.id_entry(id), id, None)
    }

    /// `queries_holding` of `id`, whose entry the caller read (`entry`, [`Self::id_entry`]), in a
    /// lookup that sees the handles as they were at the moment `moment` (`handles_now` then;
    /// `None`: now).
    fn queries_holding_at(
        &self,
        entry: &IdEntry,
        id: &ParsedSeqId,
        moment: Option<u32>,
    ) -> std::result::Result<Option<Finds>, SubjectMiss> {
        self.with_blockers_at(moment, |blockers| {
            self.queries_holding_keys(entry, id, blockers)
        })
    }

    // NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:956-1050, 1769-1786
    /// `queries_holding` of `id`, whose own keys the caller made for its lookups of `id` in both
    /// data sources (in its entry `entry`, [`Self::id_entry`]: `subjects_holding` next), with the miss of a
    /// query location's `-subject` lookup (`locations_holding`), whose words the subject
    /// lookups give; two copies of `-subject` Bioseqs that hold `id` find none of the queries
    /// ([`subject_side`]). Of the queries given as Bioseqs, none where the object's scope keeps
    /// an answer for the handle of `id` ([`SubjectScope::keeps`]), which the `-subject` lookup
    /// then gives (of a query location's Bioseq, that location: `locations_holding`): NCBI
    /// takes a handle's record before any data source (`x_FindBioseqInfo`), and the query
    /// Bioseqs that an XML2/JSON object 2..N adds leave a resolved handle as it was
    /// (`x_ClearCacheOnNewData`), as the object's replay reads it
    /// ([`SubjectScope::find_after_queries`]; cell `Fq` of review 7 L-3 of line RG-F3 item
    /// WKF-L3, NCBI BLAST+ 2.17.0 rc 0, twice: the `Hit` of object 1's held report whose
    /// Seq-align id object 1's prefetch resolved is that `-subject` Bioseq's, not object 2's
    /// query Bioseq's that also holds it).
    fn queries_holding_own(
        &self,
        entry: &IdEntry,
        id: &ParsedSeqId,
    ) -> std::result::Result<Option<Finds>, SubjectMiss> {
        let kept = self.scope_keeps(entry, id);
        subject_side(self.with_blockers(|blockers| {
            if kept {
                self.locations_holding(id, blockers)
            } else {
                self.queries_holding_keys(entry, id, blockers)
            }
        }))
    }

    /// `queries_holding` of `id`, whose entry the caller read (`entry`, [`Self::id_entry`]),
    /// with the handles' unpacked accessions `blockers` (`with_blockers_at`): the query
    /// data source first, which holds the queries given as Bioseqs (`query_bioseqs_holding`),
    /// then the `-subject` Bioseqs' data source, which holds the Bioseqs that the query
    /// locations took (`locations_holding`), whatever kind the other queries of the scope are.
    fn queries_holding_keys(
        &self,
        entry: &IdEntry,
        id: &ParsedSeqId,
        blockers: NameBlockers<'_>,
    ) -> std::result::Result<Option<Finds>, SubjectMiss> {
        match self.query_bioseqs_holding(entry, id, blockers) {
            None => self.locations_holding(id, blockers),
            found => Ok(found),
        }
    }

    /// The query location or locations whose Bioseq NCBI's scope finds for `id` (with
    /// the handles' unpacked accessions `blockers`); none without a query location.
    /// It reads the entry of `id` itself: the finds made with the scope (`bioseqs_found`) have
    /// no handle in theirs, and the scope's answer is kept by it.
    /// NCBI's query data source holds no Bioseq of a query location (`x_ExtractQueries` adds
    /// none): the `-subject` Bioseqs' data source answers, whose Bioseq is a query's where a
    /// location names it (`query_of`), else none of the queries'. Of `-subject` Bioseqs the
    /// object's scope's answer (`SubjectScope::lookup`), the first added of several that hold
    /// `id`, as this lookup makes no title (`SubjectMiss::taken`); its other miss is that
    /// lookup's own (`subject_finds`; the handles of a name alone are known here,
    /// `ScopeBioseqs::handles`, kept where a `-subject` Bioseq has one). Two copies of the
    /// `-subject` Bioseqs that hold `id` (an XML2/JSON object 2..N, `SubjectScope::seed`) give
    /// their miss, [`SubjectMiss::Conflict`]: the lookup of a row's query reads the query of the
    /// data source's Bioseq (`row_query`), the subject lookups none of the queries
    /// (`queries_holding_own`).
    fn locations_holding(
        &self,
        id: &ParsedSeqId,
        blockers: NameBlockers<'_>,
    ) -> std::result::Result<Option<Finds>, SubjectMiss> {
        if self.query_of.is_empty() {
            return Ok(None);
        }
        let found = self.subjects_holding_with(&self.id_entry(id), id, blockers);
        let Some(found) = found.or_else(SubjectMiss::taken)? else {
            return Ok(None);
        };
        Ok(match found {
            Finds::One(at) => self.located_query(at).map(Finds::One),
            Finds::Several => Some(Finds::Several),
        })
    }

    /// The query whose location names the `-subject` Bioseq at `at` (`query_of`), of a located
    /// run's lookups (`queries_holding_keys`, `subject_row`).
    fn located_query(&self, at: usize) -> Option<usize> {
        let bioseq = ScopeSequence::Bioseq(self.subjects[at].place());
        self.query_of.get(&bioseq).copied()
    }

    // NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:206-216, 2117-2155
    /// The queries given as Bioseqs that `id`, whose entry is `entry` (its handle's number in the
    /// object's table, [`Self::table`]), finds with the handles'
    /// unpacked accessions `blockers`, as NCBI's scope asks its query data sources by priority
    /// (`x_FindBioseqInfo`: the first priority that finds a Bioseq ends the lookup). Of an
    /// XML2/JSON object 2..N, object 1's query data source first (`obj1_ids`, priority -1;
    /// `QueryEntry::in_obj1_source`), then what the document's one scope decides for the handle
    /// (`QueryBinds::answer`: a bound Bioseq, or the first data source's of a conflict) and the
    /// query data sources of the scope's queries (`query_ids`: each object 2..N's `AddScope`,
    /// priority 9, where at most one of them finds the id). Line RG-F3 item WKF-L3, cells `M3_15` and `M3_16` (NCBI
    /// BLAST+ 2.17.0 rc 0, twice): object 2's Seq-align ids `prf||AB12` and `pir|AB12|` find
    /// object 1's query `gb||AB12` by a weak match, not object 2's own `prf||AB12`. Each level is
    /// one data source's own lookup (`source_holding`). A bound handle answers after object 1's
    /// data source as it would before it: each bind is the answer of a lookup that asked object
    /// 1's data source first, which holds the same Bioseqs from object 1 on. A handle that
    /// the scope resolved to another sequence finds none of the queries
    /// ([`BindAnswer::Elsewhere`]).
    fn query_bioseqs_holding(
        &self,
        entry: &IdEntry,
        id: &ParsedSeqId,
        blockers: NameBlockers<'_>,
    ) -> Option<Finds> {
        let own = &entry.own;
        if let found @ Some(_) = self.source_holding(QueryDataSource::Obj1, own, id, blockers) {
            return found;
        }
        match self.query_binds.answer(entry.handle) {
            Some(BindAnswer::Bound(at) | BindAnswer::Conflict { at, .. }) => Some(Finds::One(at)),
            Some(BindAnswer::ByAddress(_)) => Some(Finds::Several),
            Some(BindAnswer::Elsewhere) => None,
            None => self.source_holding(QueryDataSource::Queries, own, id, blockers),
        }
    }

    /// The query that a row's query id `id` takes for each of the query Bioseqs of which NCBI
    /// picks one by memory addresses, where a query's readers show the same of each
    /// ([`QueryPick::ByAddress`]); `None` for several of object 1's, which answer first. `entry`
    /// is the entry of `id`.
    fn alike_query(&self, entry: &IdEntry, id: &ParsedSeqId) -> Option<usize> {
        let Some(BindAnswer::ByAddress(Some(at))) = self.query_binds.answer(entry.handle) else {
            return None;
        };
        self.with_blockers(|blockers| {
            self.source_holding(QueryDataSource::Obj1, &entry.own, id, blockers)
        })
        .is_none()
        .then_some(at)
    }

    /// The query locations whose `-subject` Bioseqs (`location_ids`) `id`, whose own keys are
    /// `own`, finds with the handles' unpacked accessions `blockers` (`source_holding`).
    fn location_bioseqs_holding(
        &self,
        own: &OwnKeys,
        id: &ParsedSeqId,
        blockers: NameBlockers<'_>,
    ) -> Option<Finds> {
        self.source_holding(QueryDataSource::Locations, own, id, blockers)
    }

    // NCBI reference (598d8ae6): c++/src/objmgr/data_source.cpp:1438-1470
    /// The queries of the data source `source` whose Bioseqs `id`, whose own keys are `own`,
    /// finds with the handles' unpacked accessions `blockers` (`x_GetSeqMatch`): the first added
    /// that holds its own handle, else the one of its walk (`ScopeIndex::finds_added`); none
    /// where the scope has no such data source (`obj1_holding`).
    fn source_holding(
        &self,
        source: QueryDataSource,
        own: &OwnKeys,
        id: &ParsedSeqId,
        blockers: NameBlockers<'_>,
    ) -> Option<Finds> {
        let index = match source {
            QueryDataSource::Obj1 => return self.obj1_holding(own, id, blockers),
            QueryDataSource::Queries => &self.query_ids,
            QueryDataSource::Locations => &self.location_ids,
        };
        index.finds_added(
            (own, id),
            blockers,
            &self.added_handles[source as usize],
            || self.handle_ranks(),
            || self.query_bioseq_ids(source),
            |at| self.query_ids_of(at),
        )
    }

    /// `source_holding` of object 1's query data source ([`Obj1Source`], whose Bioseqs are
    /// numbered in the order in which object 1 added them); none where the scope has none.
    fn obj1_holding(
        &self,
        own: &OwnKeys,
        id: &ParsedSeqId,
        blockers: NameBlockers<'_>,
    ) -> Option<Finds> {
        let Obj1Source { index, queries } = self.obj1_ids.as_ref()?;
        let ids_of = |rank: usize| self.query_ids_of(queries[rank]);
        let found = index.finds_added(
            (own, id),
            blockers,
            &self.added_handles[QueryDataSource::Obj1 as usize],
            || self.handle_ranks(),
            || (0..queries.len()).flat_map(move |rank| ids_of(rank).map(move |id| (rank, id))),
            ids_of,
        )?;
        Some(match found {
            Finds::One(rank) => Finds::One(queries[rank]),
            Finds::Several => Finds::Several,
        })
    }

    /// The ranks of the records of the handles that NCBI's process makes for the request
    /// ([`request_ranks`] of the scope's queries and `-subject` Bioseqs), made once, by the first
    /// lookup that needs them; a later object's from the start (`ranks`).
    fn handle_ranks(&self) -> &HandleRanks {
        self.ranks
            .get_or_init(|| Arc::new(request_ranks(request_bioseqs(self.queries), self.subjects)))
    }

    /// The ids of the query Bioseq of the query `at` (none for a query location).
    fn query_ids_of(&self, at: usize) -> impl Iterator<Item = &'r ParsedSeqId> + '_ {
        self.queries[at].bioseq().into_iter().flat_map(Bioseq::ids)
    }

    /// The ids of the queries' Bioseqs of the data source `source` (not object 1's:
    /// `obj1_holding`), each with its query, in the order of the queries: the ids that its index
    /// holds, and those of a query Bioseq or location equal to an earlier one's
    /// (`add_query_bioseq`, `new`), whose handles the earlier one holds first.
    fn query_bioseq_ids(
        &self,
        source: QueryDataSource,
    ) -> impl Iterator<Item = (usize, &'r ParsedSeqId)> + '_ {
        self.queries
            .iter()
            .enumerate()
            .filter(move |(_, query)| source.holds(query))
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
        // A miss needs `-subject` Bioseqs, which a run with a database has none of: several,
        // which the callers refuse.
        let id = subject.display_other_id()?;
        subject_side(self.queries_holding_at(&self.id_entry(id), id, moment))
            .unwrap_or(Some(Finds::Several))
    }

<<<<<<< ours
    /// Whether a description line of the object can show the title of another Bioseq than its
    /// hit's Bioseq of the request ([`Self::line_shows`]): what the object's replay found
    /// (`SubjectScope::shows_other`); `true` in a run without one (a database's).
    fn lines_show_others(&self) -> bool {
        self.subject_scope().is_none_or(|scope| scope.shows_other)
    }

    /// The Bioseq of the request that `source` is; `None` for a database sequence and for no
    /// Bioseq.
    fn bioseq_of_source(&self, source: &SubjectSource) -> Option<Bioseq<'r>> {
        match *source {
            SubjectSource::Bioseq(at) => Some(self.subjects[at]),
            SubjectSource::Query(at) => self.queries[at].bioseq(),
            SubjectSource::Database { .. } | SubjectSource::NoBioseq(_) => None,
        }
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:404-405, 433, 459-498
    /// The other Bioseq of the request whose title the description line of a hit shows, where the
    /// Bioseq that the hit's subject id `id` found (`source`) is the request's: the line looks its
    /// title up by the Seq-id that it shows, that of the line which the hit's first Seq-align
    /// `lined` chooses where that Bioseq has definition lines of its own ([`line_id`]), else
    /// (`None`) the Bioseq's [`display_id`], which a query Bioseq or an earlier `-subject` Bioseq
    /// can hold too. `None` where that lookup gives the hit's own Bioseq ([`Self::title_found`]),
    /// as where that Seq-id is `id`, where the object's replay found no such line
    /// ([`Self::lines_show_others`], asked only for a line that looks up another Seq-id), and for a
    /// source that is no Bioseq of the request (a database's: [`Self::display_holding`]). A line
    /// whose Seq-id matches none of the Bioseq's writes another one, which is refused where the
    /// hit's bytes are asked for ([`OwnLines::description`]). Line RG-F3 item WKF-L3, review 9
    /// M-10 (cells `f_l83_32_min` and `m10b`, NCBI BLAST+ 2.17.0 rc 0, each twice).
    pub(super) fn line_shows(
        &self,
        source: &SubjectSource,
        id: &ParsedSeqId,
        lined: Option<&ReadAlign<'_>>,
    ) -> std::result::Result<Option<LineBioseq<'r>>, Cow<'static, str>> {
        let Some(bioseq) = self.bioseq_of_source(source) else {
            return Ok(None);
        };
        let line = match lined {
            Some(align) => line_id(bioseq, self.deflines_field(source), align),
            None => display_id(bioseq).map(Cow::Borrowed),
        };
        let holds = |line: &ParsedSeqId| {
            (bioseq.ids()).any(|held| held == line || compare(held, line) == Sic::Yes)
        };
        match line.filter(|line| **line != *id && holds(line)) {
            Some(line) if self.lines_show_others() => self.title_found(bioseq, &line),
            _ => Ok(None),
        }
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:433, 497-498
    /// The Bioseq of the request that the Seq-id `display` of a description line ([`line_id`])
    /// finds for the line's title, where it is another one than the hit's Bioseq `bioseq`;
    /// `None` where it is that one. The lookups are a row's
    /// (`queries_holding_own`, then `row_subjects_holding`, which notes the later untitled holders
    /// of the display id: the caller asks before the titles are made). `Err`: LOSAT's words of a
    /// refusal.
    fn title_found(
        &self,
        bioseq: Bioseq<'r>,
        display: &ParsedSeqId,
    ) -> std::result::Result<Option<LineBioseq<'r>>, Cow<'static, str>> {
        let several = |what: &str| -> Cow<'static, str> { Cow::Owned(display_by_address(what)) };
        let entry = self.id_entry(display);
        let queries = self.queries_holding_own(&entry, display);
        let found = match queries.map_err(|miss| miss.words())? {
            Some(Finds::One(query)) => self.queries[query].bioseq().map(|found| (found, None)),
            Some(Finds::Several) => return Err(several("query Bioseqs")),
            None => {
                let subjects = self.row_subjects_holding(&entry, display);
                match subjects.map_err(|miss| miss.words())? {
                    Some(Finds::One(at)) => Some((self.subjects[at], Some(at))),
                    Some(Finds::Several) => return Err(several("-subject Bioseqs")),
                    // The hit's own Bioseq holds the id: only an id without a handle (`giim`).
                    None if bioseq.ids().any(|held| held == display) => None,
                    None => return Err(Cow::Borrowed(NO_TITLE_FOUND)),
                }
            }
        };
        Ok(found.filter(|(found, _)| found.place() != bioseq.place()))
    }

    /// The one query Bioseq of the request that NCBI's scope finds for `id` (`queries_holding`):
    /// the first added of those that hold it, an earlier one equal to it where it repeats one
    /// (`add_query_bioseq`); `None` where none or several (`ScopeIndex::finds_added`) do.
||||||| base
    /// The one query Bioseq of the request that NCBI's scope finds for `id` (`queries_holding`):
    /// the first added of those that hold it, an earlier one equal to it where it repeats one
    /// (`add_query_bioseq`); `None` where none or several (`ScopeIndex::finds_added`) do.
=======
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
>>>>>>> theirs
    #[cfg(test)]
    pub(super) fn query_bioseq_of(&self, id: &ParsedSeqId) -> Option<usize> {
        match self.queries_holding(id).ok().flatten()? {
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
    /// the index of the first query of its sequence, or of a database sequence or a `-subject`
    /// Bioseq that no query is (`QueryLookups::entry`). The scope keeps the sequence it found for an id (its record of
    /// the id's handle): a row of the id finds it again. Else it asks its places in order: the
    /// request's query Bioseqs (`queries_holding`, the earlier of two equal ones); the
    /// database's (`QueryLookups::database`); without a database the `-subject` Bioseqs
    /// ([`Self::subject_row`]), which hold a query location's sequence, also one that an earlier
    /// object's scope bound the id to; last GenBank's loader, which asks NCBI's servers for
    /// none of an id of `asks_no_server` and gives nothing (a location that no place holds,
    /// `QueryEntry::unresolved`). `number` is the number of `id` in the object's table where the
    /// caller has it ([`Self::entry_of`]).
    pub(super) fn row_query<'db>(
        &self,
        id: &ParsedSeqId,
        number: Option<u32>,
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
        let keyed = write_handle_key(id, &mut lookups.key_buf);
        if keyed {
            if let Some(&at) = lookups.found.get(lookups.key_buf.as_slice()) {
                lookups.last_found = Some((id.clone(), at));
                return Ok(at);
            }
        }
        self.note_handles([id]);
        let refuse = |miss: SubjectMiss| refused_in(inputs.format, &miss.words());
        let entry = self.entry_of(id, number);
        let found = match self.queries_holding_at(&entry, id, None) {
            // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:131-150, 582-596
            // NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:2117-2157
            // A located run's query id that two copies of the `-subject` Bioseqs hold: none of the
            // queries' lookups, but the data source's Bioseq (`subject_row`).
            Err(SubjectMiss::Conflict { .. }) => None,
            Ok(Some(Finds::Several)) => {
                Some((self.alike_query(&entry, id)).map_or(Finds::Several, Finds::One))
            }
            found => found.map_err(refuse)?,
        };
        let at = match found {
            Some(Finds::One(at)) => at,
            Some(Finds::Several) => {
                return Err(refused_in(
                    inputs.format,
                    &format!(
                        "a query id that names several query Bioseqs of the request, \
                         {PICKED_BY_ADDRESS}"
                    ),
                ))
            }
            None => match inputs.database {
                Some((name, db)) => {
                    lookups.database(self, id, inputs, (name, db), subjects, Lookup::Handle)?
                }
                None => match self.subject_row(&entry, id, lookups, inputs)? {
                    Some(at) => at,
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
            },
        };
        if keyed {
            // `key_buf` still holds the key written above (only this method writes it).
            lookups
                .found
                .insert(ScopeHandle(lookups.key_buf.clone()), at);
            lookups.last_found = Some((id.clone(), at));
        }
        Ok(at)
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:131-150, 582-596
    // NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:2117-2157
    /// The query whose sequence is the `-subject` Bioseq that NCBI's scope finds for a row's query
    /// id `id` (its entry `entry`) that no query data source holds: a row's query id is looked up
    /// as any Seq-id, so the `-subject` Bioseqs' data source answers after the queries', or the
    /// handle that an earlier object's lookup bound to one of its Bioseqs
    /// (`row_subjects_holding`). A query location's of that Bioseq, else a row's query
    /// (`QueryLookups::subject_row`); `None` where no `-subject` Bioseq holds the id. Of two copies
    /// ([`SubjectMiss::Conflict`]) the data source's Bioseq, as of its location (`located_in`),
    /// whose report and HSPs are the `catch`'s (`structured::group_set`; cells `Eb`, `Ew`, `Na`
    /// of WKFL3-14h, `LFm` of WKFL3-16f). Line RG-F3 item WKF-L3, cells `class_e25_c` (an
    /// earlier object's location), `k_48` (one object, every format), `j_47` and `f_43` (a
    /// Seq-id that an earlier object bound to a `-subject` Bioseq), NCBI BLAST+ 2.17.0 rc 0,
    /// stderr empty, each twice.
    fn subject_row(
        &self,
        entry: &IdEntry,
        id: &ParsedSeqId,
        lookups: &mut QueryLookups<'r>,
        inputs: &ScopeInputs<'_>,
    ) -> Result<Option<usize>> {
        let at = match self.row_subjects_holding(entry, id) {
            Ok(Some(Finds::One(at))) | Err(SubjectMiss::Conflict { source: at, .. }) => at,
            Ok(None) => return Ok(None),
            Ok(Some(Finds::Several)) => {
                return Err(refused_in(
                    inputs.format,
                    &format!("a query id that names several -subject Bioseqs, {PICKED_BY_ADDRESS}"),
                ))
            }
            Err(miss) => return Err(refused_in(inputs.format, &miss.words())),
        };
        Ok(Some(match self.located_query(at) {
            Some(query) => query,
            None => lookups.subject_row(self, at, inputs.believe),
        }))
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
            (Ok(None), Some((name, db))) => {
                lookups.database(self, id, inputs, (name, db), subjects, Lookup::AccVer)
            }
            _ => self.row_query(id, None, lookups, inputs, subjects),
        }
    }

    // NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_tree.cpp:810-816, 825-880, 1161-1185
    /// Whether NCBI writes the id `id` of a Bioseq of the request, from its handle, with another
    /// type than its own: GenBank, EMBL and DDBJ ids whose accessions pack alike
    /// (`packed_genbank_family`) have one record, of the type of the first that the run makes a
    /// handle of. The request's Bioseqs make the first handles, in the order of
    /// [`request_ranks`] (cells `f_eg`, `f_ge2` and `f_q` of review 16, NCBI BLAST+ 2.17.0 rc 0:
    /// `gb|AB000009.1|` after `emb|AB000001.1|` is written `emb|AB000009.1|`).
    pub(super) fn first_of_another_type(&self, id: &ParsedSeqId) -> bool {
        let Some(family) = packed_genbank_family(id) else {
            return false;
        };
        let types = self.first_types.get_or_init(|| {
            let mut types = PackedTypes::default();
            let queries = request_bioseqs(self.queries);
            for id in queries
                .chain(self.subjects.iter().copied())
                .flat_map(Bioseq::ids)
            {
                if let Some(family) = packed_genbank_family(id) {
                    types.entry(family).or_insert(id.alternative());
                }
            }
            Rc::new(types)
        });
        types
            .get(&family)
            .is_some_and(|&first| first != id.alternative())
    }

    /// Whether the object's lookups after the prefetch's are still to be made
    /// ([`Self::subject_scope`]).
    fn awaits_replay(&self) -> bool {
        self.due.is_some() && self.subject_scope.get().is_none()
    }

    /// Whether the request can hold what [`SubjectScope::risk_of`] looks for, told by its Bioseqs'
    /// ids alone: a PDB id with a release date ([`SubjectScope::dates_mix`]), or an [`untitled`]
    /// Bioseq of which another Bioseq shares a handle or an accession, or that a request with an id
    /// of a name alone holds ([`SubjectScope::titles_bind`]: a handle that gives another Bioseq is
    /// the untitled one's own or one that its id matches by the accession). Every rule of `risk_of`
    /// must lie within it.
    fn binds_possible(&self) -> bool {
        let obj1 = self.obj1_ids.as_ref().map(|obj1| &obj1.index);
        let indexes = [Some(&self.subject_ids), Some(&self.query_ids), obj1];
        let indexes = || indexes.into_iter().flatten();
        let names_alone = || indexes().any(ScopeIndex::holds_name_alone);
        // A query of object 1 counts as related to itself.
        let possible = |bioseq: Bioseq<'_>, places: [Option<usize>; 3]| {
            let shared =
                |id| (indexes().zip(places)).any(|(index, place)| index.related_beyond(id, place));
            (bioseq.ids()).any(|id| matches!(id, ParsedSeqId::Pdb(pdb) if pdb.rel.is_some()))
                || (untitled(bioseq) && (names_alone() || bioseq.ids().any(shared)))
        };
        let mut subjects = self.subjects.iter().enumerate();
        subjects.any(|(at, &subject)| possible(subject, [Some(at), None, None]))
            || self.queries.iter().enumerate().any(|(at, query)| {
                !query.request_bioseq
                    || (query.bioseq())
                        .is_none_or(|bioseq| possible(bioseq, [None, Some(at), None]))
            })
    }

    /// Whether [`Self::finds_alike`] can hold for the plan `plan`, told by the ids alone, without
    /// the lookups. It cannot where each Bioseq of the request has one id, no two share a key
    /// (`ScopeIndex::shares_key`) or match in two forms ([`match_form`]: an accession with and
    /// without a version, a PDB molecule with and without a chain), none is held by a name alone, no Seq-id with a name finds a Bioseq by its
    /// accession and another by its name, and, where the report joins hits that do not follow
    /// each other, no two runs of Seq-aligns share a key.
    fn alike_possible(&self, plan: &PrefetchAligns<'_, '_>) -> bool {
        if matches!(plan.rows, RowIds::RefTarget { .. }) {
            return false;
        }
        let indexes = [&self.subject_ids, &self.query_ids, &self.location_ids];
        let bioseqs = || {
            (self.subjects.iter().copied())
                .chain(self.queries.iter().filter_map(|query| query.bioseq()))
        };
        let mut forms = 0;
        if (indexes.iter()).any(|index| index.holds_name_alone() || index.shares_key())
            || bioseqs().any(|bioseq| {
                let mut ids = bioseq.ids();
                forms |= ids.next().map_or(0, match_form);
                ids.next().is_some()
            })
        {
            return true;
        }
        if [MATCH_FORMS_ACCESSION, MATCH_FORMS_PDB]
            .iter()
            .any(|kind| (forms & kind).count_ones() > 1)
        {
            let mut met: FxHashMap<u64, u8> = FxHashMap::default();
            let mut in_two_forms = false;
            for id in bioseqs().flat_map(Bioseq::ids) {
                let form = match_form(id);
                match_keys_hashed::<FxHasher>(id, |key| {
                    let seen = met.entry(key).or_insert(0);
                    in_two_forms |= *seen & !form != 0;
                    *seen |= form;
                });
            }
            if in_two_forms {
                return true;
            }
        }
        let several_by_name = |id: &ParsedSeqId| match id.textseq() {
            Some(text) if text.name.is_some() => {
                let own = OwnKeys::of(id);
                text.accession.is_none()
                    || indexes.iter().any(|index| {
                        let held = index.held_by_any_key(&own, id, NameBlockers::Unknown);
                        held == Some(Finds::Several)
                    })
            }
            _ => false,
        };
        let mut locations = self.queries.iter().filter_map(|q| q.location.as_ref());
        if locations.any(several_by_name) {
            return true;
        }
        let joins_apart = match plan.rows.hit_joins() {
            HitJoins::None | HitJoins::Following { sorted: false } => false,
            HitJoins::Following { sorted: true } | HitJoins::Any => true,
        };
        let mut keys = FxHashSet::default();
        plan.sets.iter().any(|set| {
            keys.clear();
            let mut last = None;
            iter_set(&plan.alignments[set.clone()], false)
                .map_while(|align| align.seq_id(1).ok())
                .any(|id| {
                    if last.replace(id) == Some(id) {
                        return false;
                    }
                    let mut met = false;
                    if joins_apart {
                        met_keys(id, |key| met |= !keys.insert(key));
                    }
                    met || several_by_name(id)
                })
        })
    }

    /// Whether [`SubjectScope::sam_names`] surely gives each Seq-id of the Seq-aligns `aligns` as
    /// its own name, without the lookups that give the names: every Seq-id is an accession with a
    /// version, or one that at most one query Bioseq and one `-subject` Bioseq of the request can
    /// match, whatever was looked up before, and whose name each of them gives as itself.
    pub(super) fn sam_named_alike(&self, aligns: &[ReadAlign<'_>]) -> bool {
        let itself = |id: &ParsedSeqId| {
            if is_acc_ver(id) {
                return true;
            }
            if matches!(id, ParsedSeqId::Pdb(_) | ParsedSeqId::Giim(_)) || asks_name_blockers(id) {
                return false;
            }
            let own = OwnKeys::of(id);
            let held = |index: &ScopeIndex| index.held_by_any_key(&own, id, NameBlockers::Unknown);
            let gives = |bioseq: Option<Bioseq<'_>>| {
                bioseq.is_some_and(|bioseq| forced_accession(id, bioseq.ids()) == id)
            };
            (match held(&self.query_ids) {
                None => true,
                Some(Finds::One(at)) => gives(self.queries[at].bioseq()),
                Some(Finds::Several) => false,
            }) && match held(&self.subject_ids) {
                None => true,
                Some(Finds::One(at)) => gives(Some(self.subjects[at])),
                Some(Finds::Several) => false,
            }
        };
        // A debug build also asks where the lookups are made, for the assertion of the reader.
        (self.awaits_replay() || cfg!(debug_assertions) && self.subject_scope.get().is_some())
            && [0, 1].into_iter().all(|row| {
                let mut last = None;
                aligns.iter().all(|align| {
                    let Ok(id) = align.seq_id(row) else {
                        return false;
                    };
                    last.replace(id) == Some(id) || itself(id)
                })
            })
    }

    /// The names of the two Seq-ids of the object's Seq-align `at` in the SAM report, the query's
    /// first ([`SubjectScope::sam_names`]); `None` where the object has no scope of `-subject`
    /// Bioseqs, or the scope's lookups ended before the Seq-align's result set.
    pub(super) fn sam_names(&self, at: usize) -> Option<[Option<&ParsedSeqId>; 2]> {
        self.subject_scope()?.sam_names(at)
    }

    /// The `-subject` Bioseq or Bioseqs that NCBI's scope finds for `id` at the handles of now
    /// (`with_blockers`), whose own keys the caller made for its lookups of `id` in both data
    /// sources (in its entry `entry`: `queries_holding_own` first), with its refusal's
    /// words (`subjects_holding_with`): the lookup of a row's subject id
    /// ([`Self::row_subjects_holding`]) and of an outfmt 7 header's (`subject_header_texts`),
    /// which give NCBI's first added Bioseq of a Seq-id whose later holders have no title
    /// descriptor as [`SubjectMiss::UntitledTie`] but where the queries' lookup of the run takes
    /// a query location's Bioseq for `id` (`location_ids`, the lookup of a located run before the
    /// first added rule of line RG-F3 item WKF-L3 review 3 M-3: cells `M3i_a` and `M3i_c`, NCBI
    /// BLAST+ 2.17.0 rc 0, stderr empty).
    fn subjects_holding(
        &self,
        entry: &IdEntry,
        id: &ParsedSeqId,
    ) -> std::result::Result<Option<Finds>, SubjectMiss> {
        self.with_blockers(
            |blockers| match self.subjects_holding_with(entry, id, blockers) {
                Err(miss @ SubjectMiss::UntitledTie { .. })
                    if matches!(
                        self.location_bioseqs_holding(&entry.own, id, blockers),
                        Some(Finds::One(_))
                    ) =>
                {
                    miss.taken()
                }
                found => found,
            },
        )
    }

    /// What an outfmt 7 header of a run of query locations takes for its subject id `id` (own
    /// keys `own`) of the answer `answer` of the object's scope at its turn
    /// (`subject_header_texts`): as the queries' lookup and then the `-subject` Bioseqs' read
    /// it (`queries_holding_keys`, `subjects_holding`), the first added of an untitled tie where
    /// it is a query location's Bioseq or a query location's Bioseq holds `id`, the answer
    /// otherwise (the tie's note refuses it, [`SubjectMiss::UntitledTie`]).
    fn located_header_finds(
        &self,
        answer: ScopeAnswer,
        own: &OwnKeys,
        id: &ParsedSeqId,
    ) -> std::result::Result<Option<Finds>, SubjectMiss> {
        match answer {
            Err(miss @ SubjectMiss::UntitledTie { first, .. })
                if self
                    .query_of
                    .contains_key(&ScopeSequence::Bioseq(self.subjects[first].place()))
                    || self.with_blockers(|blockers| {
                        matches!(
                            self.location_bioseqs_holding(own, id, blockers),
                            Some(Finds::One(_))
                        )
                    }) =>
            {
                miss.taken()
            }
            answer => answer,
        }
    }

    // NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:3136-3157
    /// `subjects_holding` of a row's subject id (`Subjects::source_of`): NCBI's first added Bioseq
    /// of a Seq-id that `-subject` Bioseqs hold that are not equal, the later ones without a title
    /// descriptor noted ([`SubjectMiss::UntitledTie`], `untitled_ties`): the lookup binds the
    /// Seq-id to the first, and NCBI warns about it where it makes the title of one of those of
    /// its annotations, which LOSAT does not write ([`Self::made_titles`]; cells `T1`, warned,
    /// and `c2_n` at `-max_target_seqs 1`, whose later holder's title is not made, NCBI BLAST+
    /// 2.17.0 rc 0 and stderr without the warning: line RG-F3 item WKF-L3 review 3, L-f).
    fn row_subjects_holding(
        &self,
        entry: &IdEntry,
        id: &ParsedSeqId,
    ) -> std::result::Result<Option<Finds>, SubjectMiss> {
        match self.subjects_holding(entry, id) {
            Err(SubjectMiss::UntitledTie { first, untitled }) => {
                self.carry_untitled_ties(&untitled);
                Ok(Some(Finds::One(first)))
            }
            found => found,
        }
    }

    // NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:2505-2524, 3136-3157
    /// The titles that NCBI makes of the Bioseq `bioseq` of the request ([`bioseq_titles`]), the
    /// `-subject` Bioseq at `subject` where it is one: refused ([`UNTITLED_TIE_TITLE`]) for a
    /// `-subject` Bioseq that lost a row's subject lookup to an earlier added one, of this object
    /// or of an earlier one of an XML2/JSON document (`untitled_ties`,
    /// [`Self::row_subjects_holding`], [`Self::carry_untitled_ties`]), whose title NCBI makes of
    /// its annotations with a warning that a Seq-id of it is resolved to another Bioseq.
    pub(super) fn made_titles(
        &self,
        bioseq: Bioseq<'_>,
        subject: Option<usize>,
        ids: &[ParsedSeqId],
    ) -> std::result::Result<BioseqTitles, &'static str> {
        if subject.is_some_and(|at| self.untitled_ties.borrow().contains(&at)) {
            return Err(UNTITLED_TIE_TITLE);
        }
        bioseq_titles(bioseq, ids)
    }

    /// Refuses the object (LOSAT's words) where the titles that its report makes can change what
    /// NCBI's lookups find ([`SubjectScope::note_risk`]) and its input alone, without the order of
    /// those lookups, does not tell which Bioseq each Seq-id names ([`Self::finds_alike`]). Line
    /// RG-F3 item WKF-L3, review 18 H-2.
    ///
    /// Both can be of two objects of the archive file, of which LOSAT refuses the later one (cells
    /// `c2t_22_77` and `c2t_232_48`, NCBI BLAST+ 2.17.0 rc 0, each twice). Where neither can be of
    /// this object ([`Self::binds_possible`], [`Self::alike_possible`]) the lookups that no reader
    /// asked are not made for the question.
    pub(super) fn refused_binds(&self) -> Option<&'static str> {
        if self.awaits_replay() && !self.several && !self.binds_possible() {
            return None;
        }
        let risk = self.subject_scope()?.risk.as_ref()?;
        debug_assert!(risk.why.is_none() || self.due.is_none() || self.binds_possible());
        debug_assert!(
            (self.due.as_ref()).is_none_or(|plan| self.alike_possible(plan))
                || !self.finds_alike(risk)
        );
        let before = self.title_risk.get();
        let now = RunRisk {
            why: before.why.or(risk.why),
            alike: before.alike || self.finds_alike(risk),
        };
        self.title_risk.set(now);
        now.why.filter(|_| now.alike)
    }

    // NCBI reference (598d8ae6): c++/src/objmgr/data_source.cpp:1439-1471
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:1750-1757
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/taxFormat.cpp:989-993
    /// Whether a query location or a subject id of the object names several Bioseqs of the request
    /// alike ([`Self::holders_alike`]), or a hit list of `risk` joins Seq-aligns by their ids
    /// otherwise than by the best ids of the Bioseqs found: in a pairwise report two hits that
    /// follow each other (an id that no Bioseq holds is a hit between them), of a query none of
    /// whose hits shares a Bioseq with another, or under a sort or in a query-anchored report any
    /// two hits that share one, also past the report's limits; in the organism report any two,
    /// also those of one Bioseq under ids that do not match.
    fn finds_alike(&self, risk: &TitleRisk) -> bool {
        let several = Some(Finds::Several);
        let mut locations = self.queries.iter().filter_map(|q| q.location.as_ref());
        if locations.any(|id| self.subjects_alike(id) == several) {
            return true;
        }
        let best = |place: usize| match place.checked_sub(self.subjects.len()) {
            None => self.subjects[place].best_id(),
            Some(query) => self.queries[query].bioseq().and_then(Bioseq::best_id),
        };
        let matches = |a: &ParsedSeqId, b: &ParsedSeqId| compare(a, b) == Sic::Yes;
        let best_match = |a, b| matches!((best(a), best(b)), (Some(a), Some(b)) if matches(a, b));
        for ids in &risk.hits {
            let mut found = Vec::with_capacity(ids.len());
            for id in ids {
                match self.holders_alike(id) {
                    Some(Finds::Several) => return true,
                    Some(Finds::One(place)) => found.push((id, Some(place))),
                    None => found.push((id, None)),
                }
            }
            let differs = match risk.joins {
                HitJoins::None => false,
                HitJoins::Following { sorted } => {
                    // Each Bioseq with the runs of ids that find it.
                    let mut hits: Vec<(usize, usize)> = Vec::with_capacity(found.len());
                    let (mut hit, mut next_joins) = (0, false);
                    for (at, &(id, place)) in found.iter().enumerate() {
                        if let Some(&(before, of)) = at.checked_sub(1).and_then(|at| found.get(at))
                        {
                            if !matches(before, id) {
                                hit += 1;
                                next_joins |= matches!((of, place), (Some(a), Some(b))
                                    if best_match(a, b));
                            }
                        }
                        hits.extend(place.map(|place| (place, hit)));
                    }
                    hits.sort_unstable();
                    hits.dedup();
                    let shared = hits.windows(2).any(|two| two[0].0 == two[1].0);
                    // One Bioseq a hit, else the hits are the runs of ids, which a sort can join.
                    let mut held: Vec<usize> = hits.iter().map(|&(_, hit)| hit).collect();
                    held.sort_unstable();
                    let joined = held.windows(2).any(|two| two[0] == two[1]);
                    (sorted && shared) || (next_joins && !shared && !joined)
                }
                HitJoins::Any => {
                    let held: Vec<_> = (found.iter())
                        .filter_map(|&(id, place)| Some((id, place?)))
                        .collect();
                    held.iter().enumerate().any(|(at, &(a, of_a))| {
                        held[at + 1..].iter().any(|&(b, of_b)| {
                            matches(a, b) != (of_a == of_b || best_match(of_a, of_b))
                        })
                    })
                }
            };
            if differs {
                return true;
            }
        }
        false
    }

    /// The Bioseq of the request that the Seq-id `id` names by the data sources alone, as if no
    /// lookup had been made before, the queries' first: its place (a `-subject` Bioseq's, then
    /// the queries' after them); several where two that are not equal hold it, or where the walk
    /// of its weak matches ends at two.
    fn holders_alike(&self, id: &ParsedSeqId) -> Option<Finds> {
        let own = self.own_keys(id);
        let unranked = HandleRanks::default();
        let queries = [
            (QueryDataSource::Queries, &self.query_ids),
            (QueryDataSource::Locations, &self.location_ids),
        ];
        let query = self.with_blockers(|blockers| {
            queries.into_iter().find_map(|(source, index)| {
                index.finds_added(
                    (&own, id),
                    blockers,
                    &self.added_handles[source as usize],
                    || &unranked,
                    || self.query_bioseq_ids(source),
                    |at| self.query_ids_of(at),
                )
            })
        });
        match query {
            Some(Finds::One(at)) => Some(Finds::One(self.subjects.len() + at)),
            Some(Finds::Several) => Some(Finds::Several),
            None => self.subjects_alike(id),
        }
    }

    /// [`Self::holders_alike`] among the `-subject` Bioseqs.
    fn subjects_alike(&self, id: &ParsedSeqId) -> Option<Finds> {
        let index = &self.subject_scope()?.index;
        if let Some(found) = index.finds_itself(&self.own_keys(id)) {
            return Some(found);
        }
        self.with_blockers(|blockers| {
            if let Finds::One(at) = index.found_weakly(id, blockers)? {
                return Some(Finds::One(at));
            }
            let (held, later) = walk_holders(self.subjects, |_| false, id, blockers).ok()?;
            let value = |at: usize| self.subjects[at].value().value;
            if held.is_empty() {
                return None;
            }
            if later.iter().any(|&(first, at)| value(first) != value(at)) {
                return Some(Finds::Several);
            }
            Some(weak_match_choice(&held).map_or(Finds::Several, Finds::One))
        })
    }

    // NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:481-487
    /// Notes the `-subject` Bioseqs (positions) `earlier`, whose titles [`Self::made_titles`] then
    /// refuses: those that a row's lookup lost ([`Self::row_subjects_holding`]), and those that the
    /// row lookups of an earlier object noted ([`Self::untitled_ties`]), where NCBI formats every
    /// object in one scope, which
    /// keeps the bindings of their lookups (`-outfmt 13` to `16`; cell `Lk` at 15 of review 4 L-k
    /// of line RG-F3 item WKF-L3: NCBI warns as object 2 makes the title; at 5, where NCBI makes a
    /// scope for each object, it does not).
    pub(super) fn carry_untitled_ties(&self, earlier: &[usize]) {
        let mut ties = self.untitled_ties.borrow_mut();
        for &at in earlier {
            if !ties.contains(&at) {
                ties.push(at);
            }
        }
    }

    /// The `-subject` Bioseqs (positions) noted so far ([`Self::row_subjects_holding`],
    /// [`Self::carry_untitled_ties`]).
    pub(super) fn untitled_ties(&self) -> Vec<usize> {
        self.untitled_ties.borrow().clone()
    }

    /// `subjects_holding` of a lookup whose handles' unpacked accessions are `blockers`
    /// ([`subject_finds`]), whose walk of the handles that `id` matches weakly follows the ranks of
    /// the request's records (`handle_ranks`, made by the first walk). The one lookup of the
    /// `-subject` Bioseqs of a row's ids, also of its query in a run of query locations
    /// (`queries_holding_keys`): the object's scope after NCBI's lookups answers
    /// ([`SubjectScope::lookup`]: of a run of query locations, [`located_queries`]; of query
    /// Bioseqs, [`Self::replay_subjects`]); a scope without the replay, by the data source.
    fn subjects_holding_with(
        &self,
        entry: &IdEntry,
        id: &ParsedSeqId,
        blockers: NameBlockers<'_>,
    ) -> std::result::Result<Option<Finds>, SubjectMiss> {
        let held = ScopeHeld {
            subjects: self.subjects,
            queries: self.queries,
            queries_hold: None,
            deflines: &self.deflines_held,
        };
        if let Some(scope) = (self.begun.borrow().as_ref()).filter(|scope| scope.keeps(entry)) {
            return scope.lookup(held, entry, id, blockers);
        }
        if let Some(scope) = self.subject_scope() {
            return scope.lookup(held, &self.entry_now(scope, entry, id), id, blockers);
        }
        subject_finds(
            &self.subject_ids,
            None,
            (self.subjects, self.tied),
            &entry.own,
            id,
            blockers,
            || self.handle_ranks(),
        )
    }

    /// Whether NCBI's scope of an object without a database gets no Bioseq for the Seq-align
    /// subject id `id`: no query and no `-subject` Bioseq of the request holds it (a handle whose
    /// answer the scope keeps, that answer: `queries_holding_own`); refused in the
    /// formats `formats` where the other handles of the run decide (`subject_finds`). Two
    /// `-subject` Bioseqs that hold it hold it (review 2c M-2 of line RG-F3 item WKF-L3: a
    /// prefetch that asks only this, cell `c2_b`, NCBI BLAST+ 2.17.0 rc 0; it makes no title,
    /// [`SubjectMiss::taken`]). A lookup of an XML2/JSON object 2..N that finds two copies of
    /// them ([`SubjectMiss::Conflict`]) gets none: the prefetch reads no Bioseq for it and its
    /// `Hit` is the `catch`'s (cell `Fc` of WKFL3-16a of line RG-F3 item WKF-L3, NCBI BLAST+
    /// 2.17.0 rc 0). The id's entry is read once, for both data sources, by its number `number`
    /// where the caller has it ([`Self::entry_of`]).
    pub(super) fn holds_none(
        &self,
        id: &ParsedSeqId,
        number: Option<u32>,
        formats: FormatsName,
    ) -> Result<bool> {
        let held = |found: std::result::Result<Option<Finds>, SubjectMiss>| match found
            .or_else(SubjectMiss::taken)
        {
            Ok(found) => Ok(found.is_some()),
            // Two copies of the `-subject` Bioseqs hold it: NCBI's lookup gets no Bioseq.
            Err(SubjectMiss::Conflict { .. }) => Ok(false),
            Err(miss) => Err(refused_in(formats, &miss.words())),
        };
        let entry = self.entry_of(id, number);
        Ok(!held(self.queries_holding_own(&entry, id))?
            && !held(self.subjects_holding(&entry, id))?)
    }

    /// The object's table: its `-subject` Bioseqs' scope's, else the one before the replay, which
    /// that scope takes with its numbers.
    pub(super) fn table(&self) -> &Handles {
        (self.subject_scope()).map_or(&self.table, |scope| &scope.ids)
    }

    /// The object's table ([`Self::table`]) out of its scope, for the lookups after it; not of an
    /// object of query locations, whose entries share the scope (`QueryEntry::subject_scope`).
    pub(super) fn into_table(self) -> Handles {
        self.subject_scope();
        let Some(scope) = self.subject_scope.into_inner() else {
            return self.table;
        };
        Arc::into_inner(scope)
            .expect("a scope of no query location made its `-subject` scope itself")
            .ids
    }

    /// The own keys of `id`: those that the object made ([`Handles`]), else made now.
    pub(super) fn own_keys(&self, id: &ParsedSeqId) -> OwnKeys {
        if let Some(scope) = &*self.begun.borrow() {
            return scope.ids.own_keys(id);
        }
        self.table().own_keys(id)
    }

    /// The entry of `id` for its lookups in both data sources (`queries_holding_own`,
    /// `subjects_holding`): that of the object's table, else made now; its handle only where a
    /// scope of `-subject` Bioseqs keeps answers by it, or XML2/JSON's one scope decides
    /// handles ([`QueryBinds`]).
    fn id_entry(&self, id: &ParsedSeqId) -> IdEntry {
        if let Some(scope) = &*self.begun.borrow() {
            return scope.id_entry(id);
        }
        match self.subject_scope() {
            Some(scope) => scope.id_entry(id),
            None if self.query_binds.is_empty() => IdEntry {
                own: self.own_keys(id),
                handle: None,
            },
            None => self.table.read(id),
        }
    }

    /// The entry of `id` for its lookups: of the number `number` of the object's table where the
    /// caller has it (an XML2/JSON object's rows, `AlignRows`), else [`Self::id_entry`].
    fn entry_of(&self, id: &ParsedSeqId, number: Option<u32>) -> IdEntry {
        let Some(number) = number else {
            return self.id_entry(id);
        };
        debug_assert_eq!(self.table().find(id), Ok(number), "the number of {id:?}");
        self.table().at(number)
    }

    // NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:1857-1880, 3280-3369
    // NCBI reference (598d8ae6): c++/src/objmgr/scope_info.cpp:974-1000
    /// The object's scope of the `-subject` Bioseqs of a run without a database after NCBI's
    /// lookups of the object in the format `format` whose Seq-aligns `plan` gives
    /// ([`SubjectScope::replay`]), which then answers every lookup of the `-subject` Bioseqs
    /// (`subjects_holding_with`): the scope's handles at the start are this one's
    /// (`handles`), and the query data source answers first (`query_bioseqs_holding`: an id that
    /// a query Bioseq holds binds no `-subject` Bioseq, `x_FindBioseqInfo` and `GetBlobs` by the
    /// data sources' priority). An object of query locations has its scope already
    /// ([`located_queries`]); a scope whose query locations are only reports held past their
    /// object (an XML2/JSON object of query Bioseqs or an Error object that flushes them) makes
    /// it here, its locations' Bioseqs the `-subject` Bioseqs' (`locations_holding`); a run
    /// without `-subject` Bioseqs needs none. Line RG-F3 item
    /// WKF-L3, review 6 M-r: a later handle of a family finds the Bioseq that the lookups found
    /// before (cells `Pa`, `N1` to `N3t`, `N2x`, `Lo`; NCBI BLAST+ 2.17.0 rc 0, each twice). An
    /// XML2/JSON object 2..N starts from the answers that the document's scope keeps
    /// (`kept`, [`SubjectScope::seed`]), as one of query locations does (`plan.kept`, which is
    /// not read here). The scope keeps the plan for the lookups after the prefetch's (`due`), not
    /// the prefetch's read `read`, which `prefetch_object` takes.
    pub(super) fn replay_subjects(
        &mut self,
        plan: &PrefetchAligns<'s, 'r>,
        read: Option<&PrefetchRead<'_>>,
        kept: Option<&KeptAnswers>,
        format: FormatsName,
    ) -> Result<()> {
        // `readded` asks the whole scope alone: the rest of one that starts from kept answers is
        // made here.
        debug_assert!(kept.is_none() || plan.numbered.is_some());
        if self.subject_scope.get().is_some() || self.subjects.is_empty() {
            return Ok(());
        }
        let handles = self.handles.as_ref().map(|held| held.borrow().clone());
        let table = std::mem::take(&mut self.table);
        let mut scope = SubjectScope::with_handles(
            self.ranks.get().cloned(),
            (self.subject_ids.clone(), table),
            self.subjects.len(),
            handles,
        );
        scope.tied = self.tied;
        scope.shared = self.several && matches!(plan.rows, RowIds::QuerySubject);
        self.several = self.several && self.alike_possible(plan);
        scope.several = self.several;
        if let Some(kept) = kept {
            scope.seed(kept);
        }
        self.with_held(|held| scope.replay_prefetch(held, (plan, read), format))?;
        self.begun = RefCell::new(Some(scope));
        self.due = Some(*plan);
        if plan.numbered.is_some() {
            self.subject_scope();
        }
        Ok(())
    }

    /// `f` of what the replay's lookups read, whose entries are of the table that the replay took
    /// ([`Self::replay_subjects`]), whose numbers the binds have.
    fn with_held<T>(&self, f: impl FnOnce(ScopeHeld<'_, 'r>) -> T) -> T {
        let queries_hold = |entry: &IdEntry, id: &ParsedSeqId, blockers: NameBlockers<'_>| {
            self.query_bioseqs_holding(entry, id, blockers)
        };
        f(ScopeHeld {
            subjects: self.subjects,
            queries: self.queries,
            queries_hold: Some(&queries_hold),
            deflines: &self.deflines_held,
        })
    }

    /// Whether the object's scope keeps an answer for the handle of `id`, whose entry is `entry`
    /// ([`SubjectScope::keeps`]): of a handle that the prefetch bound, without the lookups after it.
    fn scope_keeps(&self, entry: &IdEntry, id: &ParsedSeqId) -> bool {
        if let Some(scope) = (self.begun.borrow().as_ref())
            .filter(|scope| (scope.state(entry.handle)).is_some_and(HandleState::is_bound))
        {
            return scope.keeps(entry);
        }
        self.subject_scope()
            .is_some_and(|scope| scope.keeps(&self.entry_now(scope, entry, id)))
    }

    /// The entry of `id` in the replayed scope `scope`: `entry`, but one read while the replay
    /// was begun can lack the handle that the lookups after the prefetch numbered.
    fn entry_now(&self, scope: &SubjectScope, entry: &IdEntry, id: &ParsedSeqId) -> IdEntry {
        match entry.handle {
            None if self.due.is_some() => scope.id_entry(id),
            _ => *entry,
        }
    }

    /// The object's scope of its `-subject` Bioseqs after NCBI's lookups ([`SubjectScope`]): of
    /// its query locations or of its query Bioseqs ([`Self::replay_subjects`]); `None` without.
    /// The lookups after the prefetch's are made here, at the first question that they can
    /// decide: a handle once bound keeps its answer ([`HandleState`]), so the readers of the
    /// Seq-ids that the prefetch bound need none of them (`begun`). They read nothing that a
    /// reader changes and end no object, so when they are made changes no answer.
    pub(super) fn subject_scope(&self) -> Option<&SubjectScope> {
        if let (Some(plan), None) = (&self.due, self.subject_scope.get()) {
            let mut scope = self.begun.take().expect("begun with its plan");
            self.with_held(|held| scope.replay_rows(held, plan, &[]));
            let _ = self.subject_scope.set(Arc::new(scope));
        }
        self.subject_scope.get().map(Arc::as_ref)
    }

    /// The `-subject` Bioseqs (positions) that hold `id`, by its own handle or a weak match, where
    /// several do; none where at most one does, which a look at the index tells: a later object's
    /// scope may take another of them for a query location (`structured::HeldQuery::Subject`).
    pub(super) fn subject_holders(&self, id: &ParsedSeqId) -> Vec<usize> {
        let Some(scope) = self.subject_scope() else {
            return Vec::new();
        };
        let own = self.own_keys(id);
        self.with_blockers(|blockers| {
            if scope.index.held_by_any_key(&own, id, blockers) != Some(Finds::Several) {
                return Vec::new();
            }
            let mut keys = own.keys().to_vec();
            weak_keys(id, &mut keys);
            let holds = |&at: &usize| {
                let mut holds = false;
                for held in self.subjects[at].ids() {
                    index_keys(held, |key| holds |= keys.contains(&key));
                }
                holds
            };
            (0..self.subjects.len()).filter(holds).collect()
        })
    }

    /// Gives the scope what XML2/JSON's one scope binds its query data sources' Seq-ids to
    /// ([`QueryBinds`], by the handles of [`Self::table`]), before its replay
    /// ([`Self::replay_subjects`]) and its readers: a bound
    /// handle finds the bound Bioseq's query (`bioseqs_holding`); a conflict finds none
    /// ([`Self::query_conflict`]). The finds of the query Bioseqs' own ids (`bioseqs_found`,
    /// made before), of which `asked` gives the first queries', are the same lookups: an id that
    /// the one scope answers takes that answer (after object 1's data source, which holds none
    /// of the ids bound or in conflict); of one that NCBI picks by memory addresses among Bioseqs
    /// that a query's report shows differently the query's own Bioseq stays, whose report is
    /// refused (`structured::HeldPlace::of`). Line RG-F3 item WKF-L3, rows `wkfl3_L2Rspi_*` and
    /// `wkfl3_L2Qspi_*` (NCBI BLAST+ 2.17.0 rc 0, twice): object 3's query vector id
    /// `lcl|"5"`, which object 2's prefetch bound to object 2's query, shows that query.
    pub(super) fn bind_queries(&mut self, binds: QueryBinds, asked: &[QueryIds<'_>]) {
        self.query_binds = binds;
        if self.query_binds.is_empty() {
            return;
        }
        let mut bioseqs_found = std::mem::take(&mut self.bioseqs_found);
        for (at, ids) in asked.iter().enumerate() {
            if self.queries[at].location.is_some() {
                continue;
            }
            for (found, id) in bioseqs_found[at].iter_mut().zip(ids) {
                let answer = |id| self.query_binds.answer(self.id_entry(id).handle);
                if let Some(
                    BindAnswer::Bound(query)
                    | BindAnswer::Conflict { at: query, .. }
                    | BindAnswer::ByAddress(Some(query)),
                ) = id.and_then(answer)
                {
                    *found = u32::try_from(query).expect("a query index fits in u32");
                }
            }
        }
        self.bioseqs_found = bioseqs_found;
    }

    /// The query (its index) whose length NCBI's `catch` gives the `Hit` of the Seq-align
    /// subject id `id`, whose lookup in an XML2/JSON object 2..N throws
    /// `CObjMgrException::eFindConflict` because two objects' query data sources hold it and no
    /// lookup bound it ([`QueryBinds`]), with whether NCBI picks that query among several of
    /// differing lengths by memory addresses; `None` where the scope keeps an answer for its handle
    /// (`queries_holding_own`) or for any other id. `number`: [`Self::entry_of`].
    pub(super) fn query_conflict(
        &self,
        id: &ParsedSeqId,
        number: Option<u32>,
    ) -> Option<(usize, bool)> {
        if self.query_binds.is_empty() {
            return None;
        }
        let entry = self.entry_of(id, number);
        if self.scope_keeps(&entry, id) {
            return None;
        }
        self.query_binds.conflict(entry.handle)
    }

    /// The `-subject` Bioseq (position) whose length NCBI's catch gives the `Hit` of the
    /// Seq-align subject id `id`, whose lookup in an XML2/JSON object 2..N finds two copies
    /// ([`SubjectMiss::Conflict`]; no query Bioseq holds it), with whether NCBI picks that
    /// length by memory addresses (`by_address`); `None` for any other lookup. `number`:
    /// [`Self::entry_of`].
    pub(super) fn subject_conflict(
        &self,
        id: &ParsedSeqId,
        number: Option<u32>,
    ) -> Option<(usize, bool)> {
        if !self.readded() {
            return None;
        }
        match self.subject_answer(id, number) {
            Some(Err(SubjectMiss::Conflict { source, by_address })) => Some((source, by_address)),
            _ => None,
        }
    }

    /// The `-subject` Bioseq (position) whose length the data source gives a whole query
    /// location of the Seq-id `id` in an XML2/JSON object 2..N, where the `-subject` Bioseqs'
    /// answer for it is a [`SubjectMiss::Conflict`] (two copies hold it; the query locations that
    /// took it do not count: they are those copies' Bioseqs; a query Bioseq that holds it answers
    /// first, as their data sources come first), with whether NCBI picks that length by
    /// memory addresses (`by_address`); `None` for any other answer. A held report's `query_len`
    /// is that length at its flush (`HeldReport::flushed_len`).
    pub(super) fn location_conflict(&self, id: &ParsedSeqId) -> Option<(usize, bool)> {
        if !self.readded() {
            return None;
        }
        let entry = self.id_entry(id);
        let of_queries = self
            .with_blockers(|blockers| self.query_bioseqs_holding(&entry, id, blockers))
            .is_some();
        if of_queries {
            return None;
        }
        match self.subjects_holding(&entry, id) {
            Err(SubjectMiss::Conflict { source, by_address }) => Some((source, by_address)),
            _ => None,
        }
    }

    /// Whether the object is an XML2/JSON object 2..N (of query Bioseqs or of query locations),
    /// before which NCBI added the `-subject` Bioseqs again ([`SubjectScope::seed`]).
    pub(super) fn readded(&self) -> bool {
        (self.subject_scope.get()).is_some_and(|scope| scope.readded)
    }

    /// What the object's scope answers now for the `Hit` of the Seq-align subject id `id`:
    /// `None` where a query Bioseq holds it and the scope keeps no answer for its handle
    /// (`queries_holding_own`), else the `-subject` Bioseqs' answer (`subjects_holding`).
    /// `number`: [`Self::entry_of`].
    pub(super) fn subject_answer(
        &self,
        id: &ParsedSeqId,
        number: Option<u32>,
    ) -> Option<ScopeAnswer> {
        let entry = self.entry_of(id, number);
        if !matches!(self.queries_holding_own(&entry, id), Ok(None)) {
            return None;
        }
        Some(self.subjects_holding(&entry, id))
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

/// Whether `ScopeHandle::of(id)` returns `None` (a `giim` id, or a Textseq-id with neither
/// accession nor name, each of which gets a fresh handle in NCBI BLAST+).
fn may_lack_handle_key(id: &ParsedSeqId) -> bool {
    matches!(id, ParsedSeqId::Giim(_))
        || id
            .textseq()
            .is_some_and(|text| text.accession.is_none() && text.name.is_none())
}

/// The key of a Seq-id that no place holds, of a query location or a subject
/// (`ScopeSequence::Unresolved`): its handle's ([`ScopeHandle`]), but for a local id, whose number
/// and string of it are one key (`defline_set::handle_superset_key`). It names a sequence that the
/// scope does not have, not what the scope keeps for a handle: the own keys of `row_ids`, which
/// find a row's query location, join `lcl|5` and `lcl|"5"` too, so two such locations are one
/// query here, where two of them would be several for a row's query id.
#[derive(Clone, PartialEq, Eq, PartialOrd, Ord, Hash)]
struct UnresolvedKey(Vec<u8>);

impl UnresolvedKey {
    /// The key of `id`; `None` where [`ScopeHandle::of`] is.
    fn of(id: &ParsedSeqId) -> Option<Self> {
        let mut key = Vec::new();
        let keyed = match id {
            ParsedSeqId::Local(_) => {
                // A byte that no [`ScopeHandle`] begins with.
                key.push(0);
                crate::seqid::defline_set::handle_superset_key(id, &mut key);
                true
            }
            _ => write_handle_key(id, &mut key),
        };
        keyed.then_some(Self(key))
    }
}

// NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_tree.cpp:1998-2058
/// The key of NCBI's `CSeq_id_Handle` of a Seq-id, by which NCBI keeps what a lookup found: its
/// scope for a row's query and subject ids (`QueryLookups::found`, `QueryLookups::subject_found`)
/// and for XML2/JSON's binds (`structured::ScopeBindings`), and the database loader's map of
/// OIDs ([`LoaderRun`]). A local id by its tag, `id 5` apart from `str "5"` (two handles,
/// `m_ById` and `m_ByStr`, which only `FindMatch` links; a string without case), another id by
/// its handle's key (`mask_handle_key`: without case, and one for `gb|X.1|` and `emb|X.1|` where
/// the accession packs). So a lookup of `lcl|5` is not answered by what `lcl|"5"` found, but made
/// (line RG-F3 item WKF-L3, review 8 M-1, cell `PC_15`, NCBI BLAST+ 2.17.0 rc 0, twice: the
/// prefetch's binding of `lcl|"5"` leaves `lcl|5` unbound, and its lookup conflicts; review 9
/// M-5: a row's query ids).
#[derive(Clone, Debug, PartialEq, Eq, Hash)]
pub(super) struct ScopeHandle(Vec<u8>);

impl Borrow<[u8]> for ScopeHandle {
    fn borrow(&self) -> &[u8] {
        &self.0
    }
}

impl std::ops::Deref for ScopeHandle {
    type Target = [u8];

    fn deref(&self) -> &[u8] {
        &self.0
    }
}

impl ScopeHandle {
    /// The key of `id`'s handle; `None` for an id of which the scope keeps no record that a later
    /// id finds: one that `mask_handle_key` cannot key (a Textseq-id with neither accession nor
    /// name, a new handle on every call; a giim id, whose handle depends on the giim ids made
    /// before it), so its lookup is made again.
    pub(super) fn of(id: &ParsedSeqId) -> Option<Self> {
        let mut key = Vec::new();
        write_handle_key(id, &mut key).then_some(Self(key))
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

/// Writes the [`ScopeHandle`] bytes of `id` into `out` (a local id's by `write_local_handle_key`,
/// `1` + `mask_handle_key_into` for another id); returns `false` when `id` has no reusable handle
/// key (a Textseq-id with neither accession nor name, or a `giim` id).
fn write_handle_key(id: &ParsedSeqId, out: &mut Vec<u8>) -> bool {
    match id {
        ParsedSeqId::Local(tag) => {
            write_local_handle_key(tag, out);
            true
        }
        _ => {
            out.push(1);
            matches!(mask_handle_key_into(id, out), Ok(true))
        }
    }
}

/// Writes the [`ScopeHandle`] bytes of the local tag `tag` into `out`: `2`, then `i` and the
/// number or `s` and the string without case.
fn write_local_handle_key(tag: &ObjectId, out: &mut Vec<u8>) {
    out.push(2);
    match tag {
        ObjectId::Id(number) => {
            out.push(b'i');
            out.extend_from_slice(&number.to_le_bytes());
        }
        ObjectId::Str(text) => {
            out.push(b's');
            out.extend(text.iter().map(u8::to_ascii_uppercase));
        }
    }
}

/// The handle of the local id `id` whose tag is a string, which may be spelled in several letter
/// cases; `None` for another id.
fn local_handle(id: &ParsedSeqId) -> Option<ScopeHandle> {
    match id {
        ParsedSeqId::Local(ObjectId::Str(_)) => ScopeHandle::of(id),
        _ => None,
    }
}

/// Of the local ids among `ids` whose handle comes in several spellings, the first of each handle:
/// the one that NCBI's scope looks up where `ids` are the subject ids of a report's hits in the
/// order in which it reads them ([`Subjects::found_spelling`]).
pub(super) fn first_spellings<'i>(
    ids: impl Iterator<Item = &'i ParsedSeqId>,
) -> Vec<&'i ParsedSeqId> {
    let mut firsts: FxHashMap<ScopeHandle, (&ParsedSeqId, bool)> = FxHashMap::default();
    let mut several = Vec::new();
    for id in ids {
        let Some(handle) = local_handle(id) else {
            continue;
        };
        let (first, noted) = firsts.entry(handle).or_insert((id, false));
        if *first != id && !std::mem::replace(noted, true) {
            several.push(*first);
        }
    }
    several
}

/// Byte keys kept once each in one block, numbered in the order in which they came
/// ([`Handles`]): `ends` gives the end of each key in `bytes`, `slots` the number of the key at
/// its hash (at the next free value where another key has the same hash; no key is taken out).
#[derive(Default)]
struct KeyArena {
    bytes: Vec<u8>,
    ends: Vec<usize>,
    slots: FxHashMap<u64, u32>,
}

impl KeyArena {
    /// Room for `count` more keys.
    fn reserve(&mut self, count: usize) {
        self.ends.reserve(count);
        self.slots.reserve(count);
    }

    /// The key `number`.
    fn key(&self, number: u32) -> &[u8] {
        let at = number as usize;
        let start = at.checked_sub(1).map_or(0, |before| self.ends[before]);
        &self.bytes[start..self.ends[at]]
    }

    /// The number of the key of the hash `hash` that `same` takes, else the free slot for it.
    fn find(&self, hash: u64, same: impl Fn(&[u8]) -> bool) -> std::result::Result<u32, u64> {
        let mut slot = hash;
        while let Some(&number) = self.slots.get(&slot) {
            if same(self.key(number)) {
                return Ok(number);
            }
            slot = slot.wrapping_add(1);
        }
        Err(slot)
    }

    /// Keeps the bytes written after the last key as a key at the free slot `slot`
    /// ([`Self::find`]); its number.
    fn keep(&mut self, slot: u64) -> u32 {
        let number = u32::try_from(self.ends.len()).expect("a key's number fits in u32");
        self.ends.push(self.bytes.len());
        self.slots.insert(slot, number);
        number
    }

    /// The number of the key whose bytes are written after the last key: kept where it is new,
    /// taken back where it is held.
    fn number_written(&mut self) -> u32 {
        let start = self.ends.last().copied().unwrap_or(0);
        let written = &self.bytes[start..];
        match self.find(key_hash(written), |key| key == written) {
            Ok(number) => {
                self.bytes.truncate(start);
                number
            }
            Err(slot) => self.keep(slot),
        }
    }
}

/// The hash of the handle key `key` in a [`KeyArena`].
fn key_hash(key: &[u8]) -> u64 {
    let mut hasher = FxHasher::default();
    hasher.write(key);
    hasher.finish()
}

/// Writes what the derived `Hash` of a Seq-id feeds to a hasher after the last key of a
/// [`KeyArena`]: its alternative, whether each optional member is there, and each string after
/// its length, so that two Seq-ids give the same bytes where they are equal alone. A length or an
/// alternative takes one byte where it fits.
struct IdBytes<'a>(&'a mut Vec<u8>);

/// Compares what [`IdBytes`] writes of a Seq-id with the bytes kept of another, without
/// writing it.
struct IdMatch<'k> {
    rest: &'k [u8],
    same: bool,
}

/// The bytes of a length or an alternative in [`IdBytes`] (the first `usize` of them).
fn small_bytes(n: usize) -> ([u8; 9], usize) {
    let mut bytes = [u8::MAX; 9];
    match u8::try_from(n) {
        Ok(small) if small < u8::MAX => {
            bytes[0] = small;
            (bytes, 1)
        }
        _ => {
            bytes[1..].copy_from_slice(&(n as u64).to_le_bytes());
            (bytes, 9)
        }
    }
}

impl Hasher for IdBytes<'_> {
    fn write(&mut self, bytes: &[u8]) {
        self.0.extend_from_slice(bytes);
    }

    fn write_usize(&mut self, n: usize) {
        let (bytes, len) = small_bytes(n);
        self.write(&bytes[..len]);
    }

    fn write_isize(&mut self, n: isize) {
        self.write_usize(n as usize);
    }

    fn finish(&self) -> u64 {
        0
    }
}

impl Hasher for IdMatch<'_> {
    fn write(&mut self, bytes: &[u8]) {
        match self.rest.strip_prefix(bytes) {
            Some(rest) => self.rest = rest,
            None => self.same = false,
        }
    }

    fn write_usize(&mut self, n: usize) {
        let (bytes, len) = small_bytes(n);
        self.write(&bytes[..len]);
    }

    fn write_isize(&mut self, n: isize) {
        self.write_usize(n as usize);
    }

    fn finish(&self) -> u64 {
        0
    }
}

/// Whether the bytes `key` are those that [`IdBytes`] writes of `id`. Never inlined: in the probe
/// loop of [`KeyArena::find`] the compiler makes the lengths of every alternative of a Seq-id
/// before the first probe.
#[inline(never)]
fn is_id(key: &[u8], id: &ParsedSeqId) -> bool {
    let mut held = IdMatch {
        rest: key,
        same: true,
    };
    id.hash(&mut held);
    held.same && held.rest.is_empty()
}

/// The Seq-ids and handles of one archive object, each made once (line RG-F3 item WKF-L3,
/// PERF-P2): every distinct Seq-id that the object's lookups or adds ask, with its own keys and
/// the number of its handle ([`IdEntry`]), so that no later lookup makes them again, and the
/// handles by their [`ScopeHandle`] bytes (NCBI's `CSeq_id_Handle`), never by the own keys: a
/// local `id 5` and `str "5"`, or `gb|X.1|` and `gb|X.1|NAME`, share an own key and are two
/// handles, whose states NCBI keeps apart (rows `wkfl3_K1IIS_15p0`, `wkfl3_K2ISS_15` and
/// `wkfl3_K3IIS_15`, NCBI BLAST+ 2.17.0 rc 0, twice). The Seq-ids are kept as bytes
/// ([`IdBytes`]), so the table holds no Seq-id and borrows none.
#[derive(Default)]
pub(super) struct Handles {
    ids: KeyArena,
    entries: Vec<IdEntry>,
    by_key: KeyArena,
}

/// What [`Handles`] keeps of a Seq-id: its own keys ([`OwnKeys::of`]) and the number of its
/// handle (`None` for an id without a [`ScopeHandle`], whose each lookup is made again).
#[derive(Clone, Copy)]
pub(super) struct IdEntry {
    pub(super) own: OwnKeys,
    pub(super) handle: Option<u32>,
}

impl Handles {
    /// Room for `count` Seq-ids and handles in all.
    fn reserve(&mut self, count: usize) {
        let count = count.saturating_sub(self.entries.len());
        self.ids.reserve(count);
        self.entries.reserve(count);
        self.by_key.reserve(count);
    }

    /// The number of `id`'s entry, else the free slot for it.
    fn find(&self, id: &ParsedSeqId) -> std::result::Result<u32, u64> {
        let mut hasher = FxHasher::default();
        id.hash(&mut hasher);
        self.ids.find(hasher.finish(), |key| is_id(key, id))
    }

    /// The number of `id`'s entry ([`Self::at`]), made and kept at its first ask, with whether
    /// this is that ask.
    pub(super) fn number(&mut self, id: &ParsedSeqId) -> (u32, bool) {
        let slot = match self.find(id) {
            Ok(number) => return (number, false),
            Err(slot) => slot,
        };
        id.hash(&mut IdBytes(&mut self.ids.bytes));
        let number = self.ids.keep(slot);
        let entry = IdEntry {
            own: OwnKeys::of(id),
            handle: self.handle_number(id),
        };
        debug_assert_eq!(self.entries.len(), number as usize);
        self.entries.push(entry);
        (number, true)
    }

    /// The entry of the number `number` ([`Self::number`]).
    pub(super) fn at(&self, number: u32) -> IdEntry {
        self.entries[number as usize]
    }

    /// The entry of `id`, made and kept at its first ask.
    pub(super) fn entry(&mut self, id: &ParsedSeqId) -> IdEntry {
        let (number, _) = self.number(id);
        self.at(number)
    }

    /// Notes the Seq-ids `ids`: those new to the table, each once, with their numbers.
    pub(super) fn note_new<'i>(
        &mut self,
        ids: impl IntoIterator<Item = &'i ParsedSeqId>,
    ) -> Vec<(u32, &'i ParsedSeqId)> {
        (ids.into_iter())
            .filter_map(|id| match self.number(id) {
                (number, true) => Some((number, id)),
                (_, false) => None,
            })
            .collect()
    }

    /// The entry kept of `id`.
    pub(super) fn kept(&self, id: &ParsedSeqId) -> Option<IdEntry> {
        if self.entries.is_empty() {
            return None;
        }
        (self.find(id).ok()).map(|number| self.at(number))
    }

    /// The own keys of `id`: those kept, else made now and not kept.
    pub(super) fn own_keys(&self, id: &ParsedSeqId) -> OwnKeys {
        self.kept(id)
            .map_or_else(|| OwnKeys::of(id), |entry| entry.own)
    }

    /// The entry of `id` for a reader: the one kept, else one made now and not kept, whose
    /// handle is that of another Seq-id where one has it.
    pub(super) fn read(&self, id: &ParsedSeqId) -> IdEntry {
        self.kept(id).unwrap_or_else(|| IdEntry {
            own: OwnKeys::of(id),
            handle: ScopeHandle::of(id)
                .and_then(|key| (self.by_key.find(key_hash(&key.0), |held| held == key.0)).ok()),
        })
    }

    /// The number of the handle of `id`, kept where it is new.
    fn handle_number(&mut self, id: &ParsedSeqId) -> Option<u32> {
        let start = self.by_key.bytes.len();
        if !write_handle_key(id, &mut self.by_key.bytes) {
            self.by_key.bytes.truncate(start);
            return None;
        }
        Some(self.by_key.number_written())
    }

    /// The number of the handle whose [`ScopeHandle`] bytes are `key`, kept where it is new.
    fn number_of_key(&mut self, key: &ScopeHandle) -> u32 {
        self.by_key.bytes.extend_from_slice(&key.0);
        self.by_key.number_written()
    }

    /// The [`ScopeHandle`] bytes of the handle `handle`.
    pub(super) fn handle_key(&self, handle: u32) -> &[u8] {
        self.by_key.key(handle)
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
    earlier: Vec<FxHashMap<ScopeHandle, u32>>,
    /// The (slot, OID) of `earlier` that NCBI may have loaded, or not (`Unsure::Prefetch`): no
    /// report read them.
    unsure: FxHashSet<(usize, u32)>,
    /// Distinct keyed handles and count of unkeyed handles held by each database slot's map.
    handles: Vec<(FxHashSet<ScopeHandle>, usize)>,
    /// One id per alternative of each packed GenBank/EMBL/DDBJ family met by earlier objects' loads.
    families: FxHashMap<PackedGenbankFamily, Vec<ParsedSeqId>>,
    /// Database sequences loaded by the current object, in load order.
    pending_loads: Vec<(usize, u32, PendingLoad)>,
    /// Lookup handles seen by the current object while `earlier[slot]` was empty.
    pending_handles: Vec<(usize, ParsedSeqId)>,
    /// Packed GenBank/EMBL/DDBJ ids met by the current object.
    pending_met: Vec<(PackedGenbankFamily, ParsedSeqId)>,
    /// Reusable buffer for [`write_handle_key`] lookups in `earlier`.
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

    fn note_handle_slot(&mut self, slot: usize, key: Option<ScopeHandle>) {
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
        let mut extra_keys: FxHashSet<ScopeHandle> = FxHashSet::default();
        for (load_slot, oid, load) in &self.pending_loads {
            if *load_slot != slot || !seen_oids.insert(*oid) {
                continue;
            }
            let mut reached = false;
            load.visit_ids(|id| {
                if reached {
                    return;
                }
                match ScopeHandle::of(id) {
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
            let key = ScopeHandle::of(&id);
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
                let key = ScopeHandle::of(id);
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

<<<<<<< ours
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
    /// The archive objects begun so far (`next_object`; 0 before the first, as in a test).
    objects: std::cell::Cell<u64>,
    /// Whether an archive object follows the one begun last ([`Self::note_last`]).
    follows: std::cell::Cell<bool>,
    /// What the objects so far say of titles that can change NCBI's lookups.
    title_risk: Rc<std::cell::Cell<RunRisk>>,
    /// The ranks of the records that the first object's request made, which XML2/JSON's one
    /// scope keeps for the objects after it (`keep_first_ranks`).
    first_ranks: OnceCell<Arc<HandleRanks>>,
    /// The types of the packed accessions' records that NCBI holds in the current object of an
    /// `-outfmt 5` document, and those of its first object ([`Self::note_packed_types`]).
    packed_types: std::cell::RefCell<Option<[Rc<PackedTypes>; 2]>>,
    /// Whether the current object's report read a subject's Bioseq in a way that builds the
    /// classes of the definition lines ([`Self::subjects_read`]).
    subjects_read: std::cell::Cell<bool>,
    /// The OIDs of the current object's loads that NCBI may not have made, and why
    /// ([`Self::note_loads_unsure`]), those that its report read left out.
    unsure: std::cell::RefCell<FxHashMap<u32, Unsure>>,
    /// Whether a further read of a subject changes neither ([`Self::reads_noted`]).
    reads_noted: std::cell::Cell<bool>,
||||||| base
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
    /// the alignment display of outfmt 0, that of outfmt 1 to 4 only under `-html` for a hit whose
    /// row in that view has a local id, the id through which the view first reached its Bioseq
    /// (`pairwise::note_shown_subjects_read`), a table's row with a field that reads them, the XML
    /// and JSON reports, the organism report.
    Extracts(&'s ScopeBioseqs<'b, 'r>),
=======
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
>>>>>>> theirs
}

/// The type (`ParsedSeqId::alternative`) of the record of each family of packed accessions.
type PackedTypes = FxHashMap<PackedGenbankFamily, u8>;

impl LoaderRun {
    /// The start of an archive object: the loads of the object before become earlier ones, a
    /// later load of a handle replacing an earlier (`RegisterIds` writes the load's OID over the
    /// handle's).
    pub(super) fn next_object(&self) {
        let unsure = self.unsure.take();
        self.state.borrow_mut().flush_pending(&unsure);
        self.objects.set(self.objects.get() + 1);
        self.subjects_read.set(false);
        self.reads_noted.set(false);
    }

    /// Notes whether the object begun last is the archive's last one.
    pub(super) fn note_last(&self, last: bool) {
        self.follows.set(!last);
    }

    /// Whether the archive has more than one object.
    fn several_objects(&self) -> bool {
        self.follows.get() || !self.first_object()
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

    /// Whether the object begun last is the run's first, whose Seq-ids' records lie in memory in
    /// the order NCBI's process made them (`relation::HandleRanks`, line RG-F3 item WKF-L3).
    pub(super) fn first_object(&self) -> bool {
        self.objects.get() <= 1
    }

    // NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:482-487
    // NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_tree.cpp:1161-1185
    /// Keeps, once, the ranks of the records that the run's first object made for its request
    /// of the queries `queries` and the `-subject` Bioseqs `subjects` ([`request_ranks`]), for an
    /// XML2/JSON object 2..N: NCBI formats every object there in one scope, which keeps the first
    /// object's query and `-subject` Bioseqs (`AddScope`), so their records stay, and a later
    /// object's Bioseq with a Seq-id of one of those records takes that record again, where it
    /// lies in memory (line RG-F3 item WKF-L3, decision D93-4: cells `F3x_15`, `F3y_15`, NCBI
    /// BLAST+ 2.17.0 rc 0, each twice; [`Self::object_ranks`]).
    pub(super) fn keep_first_ranks(&self, queries: &Queries, subjects: &[Bioseq<'_>]) {
        (self.first_ranks).get_or_init(|| Arc::new(request_ranks(queries.bioseqs(), subjects)));
    }

    // NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:477-488
    // NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_tree.cpp:220-236, 1161-1185
    /// Notes the ids of the request's Bioseqs `bioseqs` (queries, then `-subject` Bioseqs) of an
    /// object of an `-outfmt 5` document of several objects. A packed accession's record keeps
    /// the type of the Seq-id that made it while a handle holds it: the first object's to the
    /// end (the formatter's scope), a later object's until the object after it has made its query
    /// Bioseqs (`queries.Reset(x_ExtractQueries())`), which take the record again.
    pub(super) fn note_packed_types<'i>(&self, bioseqs: impl Iterator<Item = Bioseq<'i>>) {
        if !self.several_objects() {
            return;
        }
<<<<<<< ours
        let mut held = self.packed_types.borrow_mut();
        let mut types = (held.as_ref())
            .map_or_else(PackedTypes::default, |[_, first]| PackedTypes::clone(first));
        for id in bioseqs.flat_map(Bioseq::ids) {
            if let Some(family) = packed_genbank_family(id) {
                let before = held.as_ref().and_then(|[last, _]| last.get(&family));
                let made = before.copied().unwrap_or(id.alternative());
                types.entry(family).or_insert(made);
            }
||||||| base
    }

    /// The sequence of the source in the scope `scope` (`ScopeSequence`): one subject index
    /// serves every id of it, as the scope gives one Bioseq for each of its ids. A database
    /// sequence's Bioseq is the one of the definition line that its load's id finds
    /// (`ParsedSubject::bioseq_line`).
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
                FoundKey::of(subject.alignment_id()).expect("an id of `asks_no_server`"),
            ),
=======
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
                FoundKey::of(subject.alignment_id()).expect("an id of `asks_no_server`"),
            ),
>>>>>>> theirs
        }
        let types = Rc::new(types);
        let first = held.as_ref().map_or(&types, |[_, first]| first).clone();
        *held = Some([types, first]);
    }

    /// The types noted for the current object ([`Self::note_packed_types`]).
    fn packed_types(&self) -> Option<Rc<PackedTypes>> {
        self.packed_types
            .borrow()
            .as_ref()
            .map(|[types, _]| Rc::clone(types))
    }

    /// The ranks that order the handles of the object begun last from its start: `None` in the
    /// run's first object, whose own request's ranks its first walk makes ([`request_ranks`]);
    /// past it, those of the first object's records where XML2/JSON's one scope keeps them
    /// ([`Self::keep_first_ranks`]), else none (a scope for each object: no record of the object
    /// before is known to stay, and one that the object makes has no known address).
    pub(super) fn object_ranks(&self) -> Option<Arc<HandleRanks>> {
        (!self.first_object()).then(|| self.first_ranks.get().cloned().unwrap_or_default())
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

<<<<<<< ours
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
||||||| base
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
    /// The subject index of each sequence (`SubjectSource::sequence`).
    by_sequence: FxHashMap<ScopeSequence, usize>,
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
    /// Whether a Seq-align subject id found a database subject made for another id
    /// (`ParsedSubject::is_alignment_id`, `subject_index`): only then can a hit's description line
    /// be another than the one of the subject kept for its sequence
    /// (`ParsedSubject::describes_hit_of`, true for the subject's own id), which the pairwise
    /// report refuses (`pairwise::refuse_hit_of_another_line`).
    other_ids: bool,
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
=======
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
    /// The subject index of each sequence (`SubjectSource::sequence`); of a database sequence's
    /// line, the subject loaded first, which stands for every load by that line where the scope's
    /// index gives one of them for an id that is not asked of the loader (`loaded_source`): each
    /// load is a Bioseq of its own (`subject_index`).
    by_sequence: FxHashMap<ScopeSequence, usize>,
    /// The subject index of each handle that a database sequence was found by (the scope's
    /// `m_Seq_idMap`): what the scope's cache gives for an id of that handle.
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
>>>>>>> theirs
    }

<<<<<<< ours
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
||||||| base
    /// Whether a Seq-align subject id found a database subject made for another id: when not,
    /// every hit's id is its subject's own (`other_ids`).
    pub(super) fn found_by_other_ids(&self) -> bool {
        self.other_ids
=======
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
            .and_then(|handle| self.by_handle.get(&handle))
            .filter(|held| !self.unnoted.contains(held))
            .is_some_and(|&held| sequence(held).is_some() && sequence(held) != sequence(index))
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
            .and_then(|handle| self.by_handle.get(&handle))
            .or_else(|| self.by_sequence.get(&place))
            .copied()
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
>>>>>>> theirs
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
            if (found.is_some() || may_lack_handle_key(id)) && !state.unread {
                state.pending_handles.push((slot, id.clone()));
            }
            return Ok(None);
        }
        state.key_buf.clear();
        if !write_handle_key(id, &mut state.key_buf) {
            if !state.unread {
                state.note_handle_slot(slot, None);
            }
            return Ok(None);
        }
        let registered = state.earlier[slot].get(state.key_buf.as_slice()).copied();
        let Some(registered) = registered else {
            // A lookup that finds the id registers its handle (`m_Ids.insert`, bdbloader.cpp:421).
            if found.is_some() && !state.unread {
                let key = ScopeHandle(state.key_buf.clone());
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

<<<<<<< ours
    /// One id of each type of each family that the earlier objects' loads met.
    fn earlier_families(&self) -> Vec<ParsedSeqId> {
        let state = self.state.borrow();
        if state.families.is_empty() {
            return Vec::new();
||||||| base
    // NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:379-387
    // NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/cached_sequence.cpp:98-110
    /// `index_of`, where the ordinal id of the sequence that a load of the object registered an id
    /// for comes from `registered`. Asked only for an id whose lookup in the database throws
    /// (`SubjectSource::load_throws`), at each read of it, as NCBI keeps no lookup that threw: its
    /// loader reads its map of ids before the database, and a load registers every id of its
    /// sequence.
    fn index_by(
        &mut self,
        inputs: &ObjectInputs<'db>,
        scope: &ScopeBioseqs<'_, '_>,
        id: &ParsedSeqId,
        registered: impl FnOnce(&Self, &ParsedSubject) -> Result<Option<u32>>,
    ) -> Result<usize> {
        let mut index = match self.known(id) {
            Some(index) => index,
            None => {
                scope.note_handles([id]);
                let source = self.loaded_source(inputs, scope, id)?;
                self.admit(inputs, scope, id, source, false)?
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
        if let Ok(at) = self
            .looked
            .binary_search_by_key(&index, |&(s_idx, _)| s_idx)
        {
            let moment = &mut self.looked[at].1;
            if moment.is_none() {
                *moment = scope.handles_now();
            }
=======
    // NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:379-387
    // NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/cached_sequence.cpp:98-110
    /// `index_of`, where the ordinal id of the sequence that a load of the object registered an id
    /// for comes from `registered`. Asked only for an id whose lookup in the database throws
    /// (`SubjectSource::load_throws`), at each read of it, as NCBI keeps no lookup that threw: its
    /// loader reads its map of ids before the database, and a load registers every id of its
    /// sequence.
    fn index_by(
        &mut self,
        inputs: &ObjectInputs<'db>,
        scope: &ScopeBioseqs<'_, '_>,
        id: &ParsedSeqId,
        registered: impl FnOnce(&Self, &ParsedSubject) -> Result<Option<u32>>,
    ) -> Result<usize> {
        let mut index = match self.known(id) {
            Some(index) => index,
            None => {
                scope.note_handles([id]);
                let loaded = self.loaded_source(inputs, scope, id)?;
                self.index_loaded(inputs, scope, id, loaded)?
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
        if let Ok(at) = self
            .looked
            .binary_search_by_key(&index, |&(s_idx, _)| s_idx)
        {
            let moment = &mut self.looked[at].1;
            if moment.is_none() {
                *moment = scope.handles_now();
            }
>>>>>>> theirs
        }
        state.families.values().flatten().cloned().collect()
    }

<<<<<<< ours
    /// Records a packed GenBank, EMBL or DDBJ id met by the current object; [`Self::next_object`]
    /// keeps those belonging to families of this object's loads for later objects.
    fn note_met_gb(&self, family: PackedGenbankFamily, id: &ParsedSeqId) {
        self.state
            .borrow_mut()
            .pending_met
            .push((family, id.clone()));
||||||| base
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
=======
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
>>>>>>> theirs
    }
}

<<<<<<< ours
/// Adds `id` to `ids`, one id of each type of a family.
fn add_alternative(ids: &mut Vec<ParsedSeqId>, id: ParsedSeqId) {
    if ids
        .iter()
        .all(|held| held.alternative() != id.alternative())
    {
        ids.push(id);
||||||| base
    /// Whether a query before the current one, or the prefetch, loaded the database sequence
    /// `ordinal`: not where they found it for hits that no report read (`index_unread`).
    fn loaded_before_query(&self, ordinal: u32) -> bool {
        let mut before = self.sources.iter().enumerate().take(self.query_start);
        before.any(|(at, source)| {
            database_load(source).is_some_and(|(earlier, _)| earlier == ordinal)
                && !self.unnoted.contains(&at)
                && !self.first_reads.contains(&at)
        })
=======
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
>>>>>>> theirs
    }
}

<<<<<<< ours
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:765-766
// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:658-690
/// NCBI's scope as the rows' query ids find their sequences through the object
/// (`ScopeBioseqs::row_query`): the database sequences it has loaded (each query block's
/// query, the handle of `GetSeqId` that `x_PrintTabularReport` takes, each subject, by the
/// prefetch or at its row, and each row's query that the database's loader gives), the query
/// found for each row's query id, and the rows' queries that no query is (a database's sequences,
/// or `-subject` Bioseqs).
pub(super) struct QueryLookups<'r> {
    /// The query found for each row's query id, by the id's handle ([`ScopeHandle`]).
    found: FxHashMap<ScopeHandle, usize>,
    /// Most recently resolved keyed row query id (consecutive rows of the same query).
    last_found: Option<(ParsedSeqId, usize)>,
    /// Reusable buffer for [`write_handle_key`] lookups.
    key_buf: Vec<u8>,
    /// The subject index that each Seq-align subject id found (`Subjects::keys`), by the id's
    /// handle: the scope's record of the ids that the subjects' loads resolved, which a row's
    /// query id of the same handle finds before any sequence loaded (`database`).
    subject_found: FxHashMap<ScopeHandle, usize>,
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
    /// The rows' queries that no query is: database sequences (`database`) and `-subject`
    /// Bioseqs (`subject_row`) that a row's query id finds, each at the index after the queries'
    /// and the ones before it (`entry`).
    rows: Vec<QueryEntry<'r>>,
    /// The index in `rows` of each of their sequences.
    row_of: FxHashMap<ScopeSequence, usize>,
    /// The query of each block, as an index of `entry` (`block_query`).
    blocks: Vec<usize>,
}
||||||| base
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
        let source = self.load_found(inputs, found)?;
        let index = self.admit(inputs, scope, id, source, false)?;
        self.by_loads.push(index);
        Ok(index)
    }
=======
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
>>>>>>> theirs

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

<<<<<<< ours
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
||||||| base
    /// `source_of` of `id` and its load (`load_found`) by a read of the hit (`index_of`).
    fn loaded_source(
        &mut self,
        inputs: &ObjectInputs<'db>,
        scope: &ScopeBioseqs<'_, '_>,
        id: &ParsedSeqId,
    ) -> Result<SubjectSource> {
        let found = self.source_of(inputs, scope, id)?;
        self.load_found(inputs, found)
    }

    /// The load of `source` where it is a database sequence (`ScopeWalk::report_load`, with
    /// whether `x_GetOid` keeps it, `kept`): refused where the scope's places give another
    /// sequence, or none where the loader would be asked.
    fn load_found(
        &mut self,
        inputs: &ObjectInputs<'db>,
        (source, kept): (SubjectSource, bool),
    ) -> Result<SubjectSource> {
        if let (
=======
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
>>>>>>> theirs
            SubjectSource::Database {
                header: ReportedHeader::Parsed(subject),
                ..
<<<<<<< ours
            } => &subject.bioseq_defline().ids,
            _ => &[],
||||||| base
            },
            Some((_, db)),
        ) = (&source, inputs.database)
        {
            let (_, _, walk) = self.readers(db)?;
            if !matches!(
                walk.report_load(subject, kept),
                Some(HitLoad::Loaded | HitLoad::Placed)
            ) {
                return Err(refused_in(inputs.formats(), SCOPE_ELSEWHERE));
            }
=======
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
>>>>>>> theirs
        }
<<<<<<< ours
||||||| base
        Ok(source)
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
=======
        Ok(Loaded::Admit(source, place))
    }

    /// The subject of the Bioseq `place` that the scope holds for `id`: the one that its handle
    /// found before, else the first loaded by that line; `None` for a Bioseq that is no loaded
    /// subject (one that `index_unread` admitted is loaded by its first read, `subject_index`).
    fn subject_held(&self, id: &ParsedSeqId, place: &ScopeSequence) -> Option<usize> {
        let cached = handle_key(id).and_then(|handle| self.by_handle.get(&handle));
        cached
            .or_else(|| self.by_sequence.get(place))
            .copied()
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
>>>>>>> theirs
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
        match scope.with_blockers(|blockers| loaded_find(held, registered, id, blockers)) {
            LoadedFind::Found => Ok(true),
            LoadedFind::NotFound => Ok(false),
            LoadedFind::Unsure => Err(Cow::Owned(format!(
                "a query id and a loaded sequence {UNSURE_FIND}"
            ))),
        }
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
        if let Entry::Vacant(vacant) = self.loaded_at.entry(sequence) {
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
<<<<<<< ours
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
||||||| base
        inputs: &ObjectInputs<'db>,
        scope: &ScopeBioseqs<'_, '_>,
        id: &ParsedSeqId,
    ) -> Result<(SubjectSource, bool)> {
        // The id's own keys, made once for both data sources.
        let own = OwnKeys::of(id);
        let source = match scope.queries_holding_own(&own, id) {
            Some(Finds::One(query)) => SubjectSource::Query(query),
            Some(Finds::Several) => {
                return Err(refused_in(
                    inputs.formats(),
                    "a subject id that names several query Bioseqs of the request",
                ))
            }
            None => match inputs.database {
                None => {
                    let unheld = || {
                        refused_in(
                            inputs.formats(),
                            "a subject id that names no -subject Bioseq of the request, or \
                             several",
                        )
                    };
                    match scope
                        .subjects_holding(&own, id)
                        .map_err(|what| refused_in(inputs.formats(), &what))?
                    {
                        Some(Finds::One(at)) => SubjectSource::Bioseq(at),
                        // Built on the miss path alone.
                        None => SubjectSource::no_bioseq(id).ok_or_else(unheld)?,
                        Some(Finds::Several) => return Err(unheld()),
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
=======
        inputs: &ObjectInputs<'db>,
        scope: &ScopeBioseqs<'_, '_>,
        id: &ParsedSeqId,
    ) -> Result<(SubjectSource, LoaderGives)> {
        // The id's own keys, made once for both data sources.
        let own = OwnKeys::of(id);
        let source = match scope.queries_holding_own(&own, id) {
            Some(Finds::One(query)) => SubjectSource::Query(query),
            Some(Finds::Several) => {
                return Err(refused_in(
                    inputs.formats(),
                    "a subject id that names several query Bioseqs of the request",
                ))
            }
            None => match inputs.database {
                None => {
                    let unheld = || {
                        refused_in(
                            inputs.formats(),
                            "a subject id that names no -subject Bioseq of the request, or \
                             several",
                        )
                    };
                    match scope
                        .subjects_holding(&own, id)
                        .map_err(|what| refused_in(inputs.formats(), &what))?
                    {
                        Some(Finds::One(at)) => SubjectSource::Bioseq(at),
                        // Built on the miss path alone.
                        None => SubjectSource::no_bioseq(id).ok_or_else(unheld)?,
                        Some(Finds::Several) => return Err(unheld()),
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
>>>>>>> theirs
            },
            Some(id) => {
                let before = self.loaded.len();
                let at = scope.row_query(id, None, self, inputs, subjects)?;
                if self.loaded[before..]
                    .iter()
                    .any(|from| matches!(from, LoadedFrom::Query(_)))
                {
                    subjects.load_query(inputs, self.entry(scope.queries, at))?;
                }
                (at, true)
            }
        };
<<<<<<< ours
        self.blocks.push(at);
        Ok((at, found))
||||||| base
        Ok((source, true))
=======
        Ok((source, LoaderGives::AS_IS))
>>>>>>> theirs
    }

<<<<<<< ours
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
||||||| base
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
        let key_at = self.keys.len();
        self.key_at.insert(id.clone(), key_at);
        self.keys.push((id.clone(), index));
        self.last = Some(key_at);
        Ok(index)
=======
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
        if self.sources[index].is_own_load() {
            if let Some(handle) = handle_key(id) {
                self.by_handle.entry(handle).or_insert(index);
            }
        }
        index
>>>>>>> theirs
    }

<<<<<<< ours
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
||||||| base
    /// The subject index of the sequence `source`: a database sequence that no subject is yet is
    /// a load of the object, in the order of NCBI's loads (`LoaderRun::note_source`), whose
    /// handles the scope notes as `note` says; a subject that `index_unread` admitted is loaded
    /// at its first read. The Seq-align subject id `id` that found `source` is noted where it is
    /// not the subject's own (`other_ids`).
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
            if note != Note::Unread && !self.unnoted.is_empty() && self.unnoted.remove(&index) {
                self.first_reads.push(index);
                Self::note(inputs, scope, &self.sources[index], note);
=======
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
>>>>>>> theirs
            }
<<<<<<< ours
||||||| base
            return Ok(self.note_found_id(index, id));
=======
            if first_read || note == Note::Unread || !source.is_own_load() {
                return Ok(index);
            }
            let asked = handle_key(id).and_then(|handle| self.by_handle.get(&handle).copied());
            if let Some(index) = asked {
                return Ok(index);
            }
>>>>>>> theirs
        }
        self.subjects = subjects.sources.len();
        for (id, at) in &subjects.keys[self.subject_keys..] {
            if let Some(key) = ScopeHandle::of(id) {
                self.subject_found.entry(key).or_insert(*at);
            }
        }
        self.subject_keys = subjects.keys.len();
    }

    // NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:1115-1126
    /// The handles of the query ids and of the Seq-align subject ids (`subjects`) that the
    /// object's lookups resolved to one of the database Bioseqs `located`, each with the Seq-id
    /// that `located` gives for its Bioseq. By the Bioseq found, not by the Seq-ids: any Seq-id
    /// of the Bioseq is one that a lookup can ask, and one that merely matches another names what
    /// the database's loader gave for it (`structured::ScopeIds::keep`).
    pub(super) fn handles_of(
        &self,
        scope: &ScopeBioseqs<'_, 'r>,
        subjects: &Subjects<'_>,
        located: &FxHashMap<DatabaseBioseq, ParsedSeqId>,
    ) -> LocatedHandles {
        if located.is_empty() {
            return Vec::new();
        }
<<<<<<< ours
        let kept = |sequence: ScopeSequence| located.get(&sequence.database()?).cloned();
        let of_queries = self.found.iter().filter_map(|(key, &at)| {
            let query = self.entry(scope.queries, at);
            let location = kept(query.scope_sequence())?;
            Some((key.clone(), location))
        });
        let of_subjects = subjects.keys.iter().filter_map(|(id, at)| {
            let location = kept(subjects.sources[*at].sequence(scope))?;
            Some((ScopeHandle::of(id)?, location))
        });
        of_queries.chain(of_subjects).collect()
    }

    /// The row's query of the `-subject` Bioseq at `at` of the scope `scope`, which no query
    /// location took (`ScopeBioseqs::subject_row`), of a formatter whose `-parse_deflines` is
    /// `believe`: one for each such Bioseq (`rows`).
    fn subject_row(&mut self, scope: &ScopeBioseqs<'_, 'r>, at: usize, believe: bool) -> usize {
        let bioseq = scope.subjects[at];
        let rows = &mut self.rows;
        let row = *(self.row_of)
            .entry(ScopeSequence::Bioseq(bioseq.place()))
            .or_insert_with(|| {
                rows.push(QueryEntry::new(bioseq, believe).of_row_subject(at));
                rows.len() - 1
            });
        scope.queries.len() + row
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
        let resolved = ScopeHandle::of(id)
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
            // A location's handle keeps the answer of its first spelling (`located_in`).
            let located = scope.located_spelling(id).map(|query| query.sequence);
            let resolved = match located {
                Some(QuerySequence::Unresolved) => None,
                Some(QuerySequence::Database(ordinal)) => Some((db.oid(ordinal).get(), true)),
                _ => lookup_database_oid((name, db), lookup, id, inputs.loaders, inputs.format)?
                    .taken(inputs.format)?,
            };
            let Some(resolved) = resolved else {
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
||||||| base
        self.by_sequence.insert(sequence, self.sources.len());
        self.sources.push(source);
        self.facts.push(facts);
        Ok(self.note_found_id(self.sources.len() - 1, id))
    }

    /// The subject index `index`, which the Seq-align subject id `id` found: noted in
    /// `other_ids` where it is a database subject made for another id.
    fn note_found_id(&mut self, index: usize, id: &ParsedSeqId) -> usize {
        if let SubjectSource::Database {
            header: ReportedHeader::Parsed(subject),
            ..
        } = &self.sources[index]
        {
            self.other_ids |= !subject.is_alignment_id(id);
        }
        index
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
=======
        self.by_sequence
            .entry(sequence)
            .or_insert(self.sources.len());
        self.sources.push(source);
        self.facts.push(facts);
        Ok(self.sources.len() - 1)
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
>>>>>>> theirs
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
    /// where the other handles of the run decide), the one that NCBI's walk of their handles picks
    /// (`relation::weak_match_choice`), the first loaded of its holders; refused where the order of
    /// two handles that memory addresses decide in NCBI BLAST+ decides the pick. `None` where no
    /// loaded sequence has it.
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
        if !id
            .textseq()
            .is_some_and(|text| text.accession.is_some() && text.version.is_none())
        {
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
        let mut held: Vec<(&ParsedSeqId, usize)> = Vec::new();
        for (at, &from) in self.loaded.iter().enumerate() {
            for id_held in self.ids(scope, subjects, from) {
                if self.loaded_finds(scope, subjects, std::slice::from_ref(id_held), id)?
                    && !held.iter().any(|&(other, _)| one_handle(other, id_held))
                {
                    held.push((id_held, at));
                }
            }
        }
        // None that the exact rule of the pair takes: the scope finds no load (`loaded_find`).
        if held.is_empty() {
            return Ok(None);
        }
        // NCBI walks those ids in their handles' order and takes each one unless the one taken
        // before is better (`relation::weak_match_choice`); the loads made their records at
        // moments that LOSAT does not follow, so two handles of one packed value are of no known
        // rank.
        match weak_match_choice(&held) {
            Some(at) => Ok(Some(self.loaded[at])),
            None => Err(Cow::Owned(format!(
                "a query id, an accession without a version, that names several loaded database \
                 sequences, {PICKED_BY_ADDRESS}"
            ))),
        }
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
    /// the alignment display of outfmt 0, that of outfmt 1 to 4 only under `-html` for a hit whose
    /// row in that view has a local id, the id through which the view first reached its Bioseq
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

<<<<<<< ours
    /// Whether the query Bioseq or `-subject` Bioseq of this source holds binary definition lines
    /// (`ScopeBioseqs::deflines_field`; one whose descriptors LOSAT refuses holds them too: NCBI
    /// reads its descriptors there). Not
    /// inlined, so that [`Self::builds_deflines`], which a table asks at each row, decides a read
    /// that loads the subject alone or reads a database sequence in line (out of line, that call
    /// cost a table of 500 rows that reads no definition line 9,000 instructions).
    #[inline(never)]
    fn held_in(&self, scope: &ScopeBioseqs<'_, '_>) -> bool {
        scope.deflines_field(self).is_some()
    }
||||||| base
/// The refusal of a database sequence whose load by an id of an archive NCBI's places may answer
/// with another sequence, or with none.
const SCOPE_ELSEWHERE: &str =
    "a database sequence that NCBI BLAST+'s lookup of its Seq-align id may not give as it is";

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
=======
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
>>>>>>> theirs

    /// The subject of the Seq-align id `id` that no Bioseq of the request and no database
    /// sequence holds (the caller's lookups): [`SubjectSource::NoBioseq`] where NCBI asks no
    /// server for it (`asks_no_server`), `None` where it asks NCBI's servers.
    fn no_bioseq(id: &ParsedSeqId) -> Option<SubjectSource> {
        (asks_no_server(id) && UnresolvedKey::of(id).is_some())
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

    /// The sequence of the source in the scope `scope` (`ScopeSequence`): one subject index
    /// serves every id of it, as the scope gives one Bioseq for each of its ids. A database
    /// sequence's Bioseq is the one of the definition line that its load's id finds
    /// (`ParsedSubject::bioseq_line`).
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
                UnresolvedKey::of(subject.alignment_id()).expect("an id of `asks_no_server`"),
            ),
        }
    }

<<<<<<< ours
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
||||||| base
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
/// it is ([`load_given_elsewhere`]: `ParsedSubject::found`, `unfetchable`, `bioseq_load_throws`,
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
) -> Result<(SubjectSource, bool)> {
    let resolved = match lookup_database_oid((name, db), lookup, id, loaders, format)? {
        LoaderOid::Found(oid, from_loader) => (oid, from_loader),
        LoaderOid::Throws(exception) => return Ok((SubjectSource::thrown(id, *exception), true)),
        LoaderOid::NotFound => {
            if let Some(source) = SubjectSource::no_bioseq(id) {
                return Ok((source, true));
            }
            let mut fasta = Vec::new();
            crate::seqid::label::fasta(id, &mut fasta);
            return Err(Refusal::NotInDatabase {
                database: String::from_utf8_lossy(name).into_owned(),
                id: String::from_utf8_lossy(&fasta).into_owned(),
=======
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
>>>>>>> theirs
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

<<<<<<< ours
/// The database sequences of the subjects `sources` as NCBI loads them, in their order: each
/// `(ordinal id, parsed Seq-ids)` ([`database_load`]).
pub(super) fn database_loads(
    sources: &[SubjectSource],
) -> impl Iterator<Item = (u32, Option<&crate::report::db_subject::ParsedSubject>)> + '_ {
    sources.iter().filter_map(database_load)
||||||| base
// NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:393-417
// NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:440-449
/// Builds [`SubjectSource::Database`] for `id` from a resolved `(oid, from_loader)` pair
/// (`lookup_database_oid`), refused where [`load_given_elsewhere`] is, with the handles of the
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
) -> Result<(SubjectSource, bool)> {
    let ordinal = db.ordinal_of(oid);
    if db.utf8_string_path(ordinal).is_some() {
        return Err(refused_in(
            format,
            "a database sequence whose header holds a UTF8String",
        ));
    }
    let header = read_header_of_id(headers, ordinal, id, from_loader, PROGRAM)?;
    let mut kept = true;
    if let ReportedHeader::Parsed(subject) = &header {
        kept = from_loader || loader_keeps(subject.defline_set(), &subject.loader_id());
        let find = scope.map_or_else(
            || scope_find(subject, id, NameBlockers::Unknown),
            |scope| scope.with_blockers(|blockers| scope_find(subject, id, blockers)),
        );
        if empty_handle_asks_servers(subject, id, find) {
            return Err(refused_in(format, SCOPE_ASKS_SERVERS));
        }
        if load_given_elsewhere(subject, id, find) {
            return Err(refused_in(format, SCOPE_ELSEWHERE));
        }
    }
    let source = SubjectSource::Database {
        oid,
        ordinal,
        header,
    };
    Ok((source, kept))
=======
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
>>>>>>> theirs
}

<<<<<<< ours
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
||||||| base
// NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:393-417
/// The sequence `source` of a lookup ([`database_sequence_of`]) where `x_GetOid` keeps it
/// (`kept`), else refused (`SCOPE_ELSEWHERE`): the lookups whose id no place before NCBI's loader
/// answers here (a query location's, read before the scope exists; a row's query id, after the
/// caller's own find in the scope's Bioseqs; the prefetch's, whose pass skips the scope's index
/// and whose cache and `m_Ids` the lookup's `from_loader` already holds).
fn kept_or_refused(
    (source, kept): (SubjectSource, bool),
    format: FormatsName,
) -> Result<SubjectSource> {
    if !kept {
        return Err(refused_in(format, SCOPE_ELSEWHERE));
=======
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
>>>>>>> theirs
    }
}

<<<<<<< ours
/// Where NCBI loads the database subjects of an object ([`load_texts_of`]).
#[derive(Clone, Copy, PartialEq, Eq)]
pub(super) enum LoadsAt {
    /// blast_formatter's prefetch, which loads every Seq-align's subject at once
    /// (`common::database::formatter_prefetch_texts`).
    Prefetch,
    /// The reads of the report, one by one in their order (`common::database::prefetch_messages`),
    /// where the prefetch is off (`PRE_FETCH_SEQS_LIMIT`).
    Reads,
||||||| base
// NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:440-449
/// Whether NCBI's lookup or loader may not give the database sequence `subject` as it is for the
/// id `id` of its load ([`database_sequence_of`]'s refusal, `SCOPE_ELSEWHERE`), whose find by
/// NCBI's scope is `find` ([`scope_find`] of that id): the lookup gives another sequence or none
/// (`ParsedSubject::found`), the load throws (`bioseq_load_throws`), the handle is empty
/// (`ParsedSubject::empty_handle`), NCBI's scope does not get its Bioseq for `id`, or gets it or
/// not by the rest of the run's handles (`find`, line RG-KB item 12i-c), or the scope
/// gets it but the formatters do not find its definition line (`unfetchable`). The empty handles
/// of an id that NCBI asks its servers for are refused before, in their own words
/// ([`empty_handle_asks_servers`]). A Bioseq that the
/// scope gets by the name of a `pir` or `prf` accession alone (`seqid::relation::
/// found_by_name_alone`: its line holds `id` only by its local form) is the one the formatters
/// show: NCBI BLAST+ 2.17.0 writes its rows (probe P of 12i-d2: `pir|AB12|` of `tests/db_search/
/// kb12ic/al1` gives `aA`'s Bioseq and letters in every format), where `x_GetOid` keeps the
/// sequence, as it does there (`aA`'s second definition line is `pir|AB12`), which
/// [`database_sequence_of`] tests before this.
fn load_given_elsewhere(subject: &ParsedSubject, id: &ParsedSeqId, find: LoadedFind) -> bool {
    subject.found().is_some()
        || subject.bioseq_load_throws()
        || subject.empty_handle()
        || match find {
            LoadedFind::Found => {
                subject.unfetchable() && !found_by_name_alone(&subject.bioseq_defline().ids, id)
            }
            LoadedFind::NotFound | LoadedFind::Unsure => true,
        }
=======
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
>>>>>>> theirs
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
    /// The position in `keys` of the first spelling found of each local id's handle
    /// ([`Self::found_spelling`]).
    local_at: FxHashMap<ScopeHandle, usize>,
    /// The subject index of each sequence (`SubjectSource::sequence`).
    by_sequence: FxHashMap<ScopeSequence, usize>,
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
    /// The Seq-align subject ids that the prefetch admitted without making their handles (not
    /// the first of their family, `family_firsts`), where the handles are kept: the first read of
    /// one (`index_of`) makes it (line RG-F3 item WKF-L3, design check C1).
    unhandled: FxHashSet<ParsedSeqId>,
    /// Whether a Seq-align subject id found a database subject made for another id
    /// (`ParsedSubject::is_alignment_id`, `subject_index`): only then can a hit's description line
    /// be another than the one of the subject kept for its sequence
    /// (`ParsedSubject::describes_hit_of`, true for the subject's own id), which the pairwise
    /// report refuses (`pairwise::refuse_hit_of_another_line`).
    other_ids: bool,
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
    /// How `ScopeWalk` of `db_readers` got its loads.
    walked: Walked,
}

/// Whether the loads of the object's `ScopeWalk` are in the order of NCBI's (`Subjects`).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
enum Walked {
    /// One by one, as the plan reads the Seq-aligns: not the report's order, whose description
    /// lines come between the loads.
    #[default]
    ByReads,
    /// The prefetch's, before any description line.
    ByPrefetch,
    /// Those of a prefetch that a throw ended: not known.
    Unsure,
}

/// The lookups of subjects that the pairwise report of one query makes, in NCBI's order: each
/// description line's (the hit's Seq-align id, then the display id), then the alignments'.
pub(super) struct ReportReads<'p> {
    /// The block's query, by index in the object's queries (`PlannedQuery::block`).
    pub(super) block: usize,
    pub(super) lines: Vec<LineRead<'p>>,
    pub(super) aligned: Vec<&'p ParsedSeqId>,
}

/// One description line: its hit's subject (by index in `Subjects::sources`), the subject id and
/// the "use this seqid" list of the hit's first Seq-align.
pub(super) type LineRead<'p> = (usize, &'p ParsedSeqId, Vec<Cow<'p, [u8]>>);

impl<'db> Subjects<'db> {
    /// Whether the display id of the database sequence `subject` can find another sequence of the
    /// object (`ScopeWalk::displays_own`).
    pub(super) fn shares_display_id(&self, subject: &ParsedSubject) -> bool {
        (self.db_readers.as_ref()).is_some_and(|(_, _, walk)| !walk.displays_own(subject))
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:432-433, 497-498
    /// The database subjects whose description lines show the title of another database sequence,
    /// each with that sequence's record: NCBI looks the title up by the line's display id, and its
    /// scope keeps the sequence that an earlier lookup of that id found (a Seq-align's of this or
    /// an earlier line, or an earlier line's display id). `ScopeWalk` answers it, over the lookups
    /// `reads` in the report's order (`None` where that is not known). They are asked only where
    /// two sequences of the object hold one display id ([`Self::shares_display_id`]) or, without a
    /// prefetch, one Seq-align id finds either (`ScopeWalk::loads_own`): the report, a sorted one
    /// above all, looks them up in another order than the plan read them; else this costs one
    /// look-up of each subject's ids. Line RG-F3, review 18 H-3 (cells `r18_dm_p`, `r18_db1_82`,
    /// NCBI BLAST+ 2.17.0 rc 0).
    pub(super) fn titles_of_others<'p>(
        &mut self,
        inputs: &ObjectInputs<'db>,
        scope: &ScopeBioseqs<'_, '_>,
        reads: impl FnOnce() -> Option<Vec<ReportReads<'p>>>,
    ) -> Result<Vec<(usize, Arc<ParsedSubject>)>> {
        fn parsed(source: &SubjectSource) -> Option<&ParsedSubject> {
            database_load(source).and_then(|(_, subject)| subject)
        }
        let loads_other = |subject: &ParsedSubject| {
            self.walked == Walked::ByReads
                && (self.db_readers.as_ref()).is_some_and(|(_, _, walk)| !walk.loads_own(subject))
        };
        let mut subjects = self.sources.iter().filter_map(parsed);
        if !subjects.any(|subject| self.shares_display_id(subject) || loads_other(subject)) {
            return Ok(Vec::new());
        }
        let refuse = || refused_in(inputs.formats(), LINE_FINDS_UNKNOWN);
        let reads = reads().ok_or_else(refuse)?;
        let mut replay = (self.walked == Walked::ByReads)
            .then(|| ScopeWalk::new(LoadsBefore::none(), Some(false)));
        let mut found: Vec<(usize, Arc<ParsedSubject>)> = Vec::new();
        for query in reads {
            if let (Some(walk), Some(entry)) = (&mut replay, scope.queries.get(query.block)) {
                load_located(walk, entry, inputs.formats())?;
            }
            for (at, id, list) in query.lines {
                let own = match &mut replay {
                    Some(walk) => self.load_again(inputs, scope, walk, id)?,
                    None => parsed(&self.sources[at]).cloned().map(Arc::new),
                };
                let Some(mut subject) = own else { continue };
                if !list.is_empty() {
                    subject = Arc::new(subject.under_hit_lists::<Cow<'_, [u8]>>(&[], &list));
                }
                let walk = match (&mut replay, &mut self.db_readers) {
                    (Some(walk), _) | (None, Some((_, _, walk))) => walk,
                    (None, None) => continue,
                };
                match walk.display_line(&subject) {
                    LineFinds::Own => {}
                    LineFinds::Other(sequence, line) if self.walked != Walked::Unsure => {
                        // A line under a list has its own title (`pairwise::describe_listed`).
                        if !list.is_empty() || found.iter().any(|&(before, _)| before == at) {
                            continue;
                        }
                        let queries = scope.queries.iter().filter_map(|q| q.loaded.as_deref());
                        let holder = (self.sources.iter().filter_map(parsed))
                            .chain(queries)
                            .find(|holder| holder.database_sequence() == Some(sequence))
                            .ok_or_else(refuse)?;
                        let record = ParsedSubject::shown_by(holder, line, &subject);
                        found.push((at, Arc::new(record.map_err(|_| refuse())?)));
                    }
                    LineFinds::Other(..) | LineFinds::Unknown => return Err(refuse()),
                }
            }
            if let Some(walk) = &mut replay {
                for id in query.aligned {
                    self.load_again(inputs, scope, walk, id)?;
                }
            }
        }
        Ok(found)
    }

<<<<<<< ours
    /// The database subject that the Seq-align subject id `id` finds, loaded in `walk` (the report's
    /// lookups in their order, `titles_of_others`); `None` for another subject. Refused where the
    /// walk gives another sequence, as `load_found` refuses it.
    fn load_again(
        &mut self,
        inputs: &ObjectInputs<'db>,
        scope: &ScopeBioseqs<'_, '_>,
        walk: &mut ScopeWalk,
        id: &ParsedSeqId,
    ) -> Result<Option<Arc<ParsedSubject>>> {
        let (source, kept) = inputs
            .loaders
            .unregistered(|| self.source_of(inputs, scope, id))?;
        let SubjectSource::Database {
            header: ReportedHeader::Parsed(mut subject),
            ..
        } = source
        else {
            return Ok(None);
        };
        ParsedSubject::drop_positive_list(&mut subject);
        match walk.report_load(&subject, kept) {
            Some(HitLoad::Loaded | HitLoad::Placed) => Ok(Some(subject)),
            _ => Err(refused_in(inputs.formats(), SCOPE_ELSEWHERE)),
        }
||||||| base
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:2192-2221,2250-2273
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:2308-2361,2413-2463
/// Whether outfmt 0's heading writes the bytes of the Bioseq `bioseq` (a line of its Seq-ids
/// alone, titled `titles`) of its definition line `line` alone: the title is the Bioseq's (as an
/// unset or empty one is) and the id has the same bytes in NCBI's two branches. The lines' branch
/// shows a `lcl|Subject_` id that the Bioseq's leaves out (`defline_set::alignment_line_id`),
/// writes the space before the title without `-html` only after an id or a GI, and under `-html`
/// links with the line's taxid and anchors with the id's version (`HtmlHeading::line_id`).
fn heads_as_the_bioseq(
    line: &crate::seqid::BlastDefline,
    bioseq: &crate::seqid::BlastDefline,
    titles: &BioseqTitles,
    shown: ShownIds<'_>,
) -> bool {
    use crate::report::html_ids::anchor;
    let titled = match line.title.as_deref() {
        None | Some([]) => true,
        Some(title) => titles.title(false).is_ok_and(|made| made.text == title),
    };
    if !titled {
        return false;
    }
    if line.ids == bioseq.ids {
        // The id, the GI and the ids of the link are the same: the id's text differs only by the
        // branch, the link by the taxid and the anchor by the version.
        let mut text = Vec::new();
        let same_text =
            crate::seqid::defline_set::line_id_is_a_records(line, shown.show_gis, &mut text);
        if shown.links.is_none() {
            return same_text && !text.is_empty();
        }
        let anchored = |id: &ParsedSeqId, with_version: bool| {
            let mut out = Vec::new();
            anchor(line.gi(), id, with_version, &mut out);
            out
        };
        // The links are made only where one of them can differ. A registry that throws ends both.
        if same_text
            && line.taxid.unwrap_or(0) == bioseq.taxid.unwrap_or(0)
            && line
                .display_id()
                .is_some_and(|id| anchored(id, true) == anchored(id, false))
        {
            return true;
        }
=======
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
>>>>>>> theirs
    }
<<<<<<< ours
||||||| base
    writes_the_same_id(line, bioseq, shown)
}

/// Whether outfmt 0's heading writes the same bytes, up to the title, of the definition line
/// `line` in the lines' branch and of the Bioseq `bioseq` in the Bioseq's
/// (`heads_as_the_bioseq`): the ids written by both and compared.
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
        alignment_line_id(bioseq, show_gis, true, &mut of_bioseq);
        return !of_line.is_empty() && of_line == of_bioseq;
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
    let written = |of: &crate::seqid::BlastDefline, display: &ParsedSeqId, record: bool| {
        let mut out = Vec::new();
        let taxid = of.taxid.unwrap_or(0);
        let id = |out: &mut Vec<u8>| alignment_line_id(of, show_gis, record, out);
        heading
            .line_id(&of.ids, display, of.gi(), taxid, !record, id, &mut out)
            .ok()
            .map(|_| out)
    };
    written(line, line_id, false) == written(bioseq, bioseq_id, true)
}
=======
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
>>>>>>> theirs

<<<<<<< ours
    /// The start of a query's report: the number of the subjects before it.
    pub(super) fn begin_query(&mut self) -> usize {
        self.query_start = self.sources.len();
        self.first_reads.clear();
        self.query_start
    }
||||||| base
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
=======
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
>>>>>>> theirs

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

    /// Whether a Seq-align subject id found a database subject made for another id: when not,
    /// every hit's id is its subject's own (`other_ids`).
    pub(super) fn found_by_other_ids(&self) -> bool {
        self.other_ids
    }

<<<<<<< ours
    /// The subject index of the Seq-align subject id `id` where an id equal to it was found
    /// before.
    fn known(&mut self, id: &ParsedSeqId) -> Option<usize> {
        if let Some(at) = self.last {
            if self.keys[at].0 == *id {
                return Some(self.keys[at].1);
            }
||||||| base
impl OwnLines {
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:484-494
    /// The lines `set` (at least one) of the Bioseq of subject index `at`, whose Seq-ids are
    /// those of `bioseq` and whose titles `titles`; `heading`: whether a heading reads them.
    pub(super) fn new(
        at: usize,
        set: crate::seqid::defline_set::DeflineSet,
        bioseq: crate::seqid::BlastDefline,
        titles: &BioseqTitles,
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
        let heads = |line| heads_as_the_bioseq(line, &bioseq, titles, shown);
        Self {
            at,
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
=======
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
>>>>>>> theirs
        }
        let &at = self.key_at.get(id)?;
        self.last = Some(at);
        Some(self.keys[at].1)
    }

    // NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_tree.hpp:767-770
    // NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:2195-2240
    /// The subject index of the local id `id`, which no equal id found before, where another
    /// spelling of its handle did (`handle`, [`local_handle`]: local ids that differ in letter
    /// case alone are one handle, whose first answer the scope keeps, also that no Bioseq holds
    /// it): `id` finds it from then on. A version 5 database finds a local id by its case, so its
    /// own lookup could answer otherwise (line RG-F3, review 19 H-1, cells `r19_lc_a5` to `_d5`,
    /// NCBI BLAST+ 2.17.0 rc 0).
    fn found_spelling(&mut self, id: &ParsedSeqId, handle: Option<&ScopeHandle>) -> Option<usize> {
        let (_, index) = self.keys[*self.local_at.get(handle?)?];
        self.add_key(id, index);
        Some(self.note_found_id(index, id))
    }

    /// Adds the Seq-align subject id `id`, which found the subject `index`, to `keys`.
    fn add_key(&mut self, id: &ParsedSeqId, index: usize) {
        let key_at = self.keys.len();
        self.key_at.insert(id.clone(), key_at);
        self.keys.push((id.clone(), index));
        self.last = Some(key_at);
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
        self.index_by(inputs, scope, id, |subjects, thrown| {
            subjects.registered(thrown, inputs.formats())
        })
    }

<<<<<<< ours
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
||||||| base
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:4735-4793
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:433,459-498
    /// The bytes of the description line of a hit under the list `list` (empty: none, by the
    /// Seq-align id `aln_id`): the display id of one line, its GI (0 where the list or the
    /// Seq-align id does not name it) and the title of the Bioseq that the id finds. No other
    /// member of a line is written. `None` where NCBI throws at a string of the list.
    pub(super) fn description<S: AsRef<[u8]>>(
        &self,
        list: &[S],
        aln_id: &ParsedSeqId,
    ) -> Option<LineBytes> {
        use crate::report::use_this_seq::shows;
        let shown = if list.is_empty() {
            self.set.display_defline(aln_id)
        } else {
            for line in &self.set.deflines {
                shows(list, line)?;
            }
            (self.set).display_defline_by(|line| shows(list, line) == Some(true))
=======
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
>>>>>>> theirs
        };
        let key = ScopeHandle::of(thrown.alignment_id());
        let holds = |subject: &ParsedSubject| {
            let mut ids = subject.deflines().iter().flat_map(|line| line.ids.iter());
            key.is_some() && ids.any(|id| ScopeHandle::of(id) == key)
        };
<<<<<<< ours
        let what = match found {
            Ok(Some(ordinal)) => return Ok(Some(ordinal)),
            Ok(None) if self.read_holds(holds) => LOADED_BEFORE,
            Ok(None) if !self.query_loads.iter().any(|loaded| holds(loaded)) => return Ok(None),
            Ok(None) | Err(()) => SCOPE_ELSEWHERE,
||||||| base
        let line = &self.set.deflines[shown.index];
        if !line.display_id().is_some_and(|id| self.describes_id(id)) {
            return Some(LineBytes::OTHERS);
        }
        let gi = if shown.found { line.gi() } else { 0 };
        let listed_gi = match shows(list, &self.bioseq) {
            Some(true) => self.bioseq.gi(),
            _ => 0,
=======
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
>>>>>>> theirs
        };
<<<<<<< ours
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
||||||| base
        Some(LineBytes {
            unlisted: !self.shows_gi || gi == self.bioseq.gi(),
            listed: !self.shows_gi || gi == listed_gi,
=======
        Some(LineBytes {
            unlisted: !self.shows_gi || gi == unlisted,
            listed: !self.shows_gi || gi == listed,
>>>>>>> theirs
        })
    }

    // NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:379-387
    // NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/cached_sequence.cpp:98-110
    /// `index_of`, where the ordinal id of the sequence that a load of the object registered an id
    /// for comes from `registered`. Asked only for an id whose lookup in the database throws
    /// (`SubjectSource::load_throws`), at each read of it, as NCBI keeps no lookup that threw: its
    /// loader reads its map of ids before the database, and a load registers every id of its
    /// sequence.
    fn index_by(
        &mut self,
        inputs: &ObjectInputs<'db>,
        scope: &ScopeBioseqs<'_, '_>,
        id: &ParsedSeqId,
        registered: impl FnOnce(&Self, &ParsedSubject) -> Result<Option<u32>>,
    ) -> Result<usize> {
        let mut index = match self.known(id) {
            Some(index) => {
                if !self.unhandled.is_empty() && self.unhandled.remove(id) {
                    scope.note_handles([id]);
                }
                index
            }
            None => {
                let handle = local_handle(id);
                match self.found_spelling(id, handle.as_ref()) {
                    Some(index) => index,
                    None => {
                        scope.note_handles([id]);
                        let source = self.loaded_source(inputs, scope, id)?;
                        let index = self.admit(inputs, scope, id, source, false)?;
                        if let Some(handle) = handle {
                            self.local_at.insert(handle, self.keys.len() - 1);
                        }
                        index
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
        let source = self.load_found(inputs, found)?;
        let index = self.admit(inputs, scope, id, source, false)?;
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
        if let Some(index) = self.known(id) {
            return Ok(index);
        }
        if let Some(&index) = self.unread_at.get(id) {
            return Ok(index);
        }
        let (source, _) = inputs
            .loaders
            .unregistered(|| self.source_of(inputs, scope, id))?;
        let index = self.subject_index(inputs, scope, id, source, Note::Unread)?;
        self.unread_at.insert(id.clone(), index);
        Ok(index)
    }

    // NCBI reference (598d8ae6): c++/src/objmgr/scope_info.cpp:832-882
    /// `index_of` of the Seq-align subject id `id` of a later Seq-align of a database hit: where
    /// the scope finds one of the object's subjects for it before the loader is asked (as
    /// `gb|X|` finds the loaded `gb|X.1|`), that subject (NCBI BLAST+ 2.17.0 rc 0: two databases,
    /// `PRE_FETCH_SEQS_LIMIT=0`, `-outfmt 5` and `15`).
    pub(super) fn index_of_later(
        &mut self,
        inputs: &ObjectInputs<'db>,
        scope: &ScopeBioseqs<'_, '_>,
        id: &ParsedSeqId,
    ) -> Result<usize> {
        if let Some((_, db)) = inputs.database.filter(|_| self.known(id).is_none()) {
            let (source, kept) = inputs
                .loaders
                .unregistered(|| self.source_of(inputs, scope, id))?;
            if let Some((_, Some(subject))) = database_load(&source) {
                let (_, _, walk) = self.readers(db)?;
                if let Some(HitLoad::Shown(shown)) = walk.report_load(subject, kept) {
                    let held = shown.written().and_then(|(sequence, line)| {
                        self.sources.iter().position(|source| {
                            matches!(database_load(source), Some((_, Some(subject)))
                                if subject.database_sequence() == Some(sequence)
                                    && subject.bioseq_line() == line)
                        })
                    });
                    if let Some(index) = held {
                        return Ok(index);
                    }
                }
            }
        }
        self.index_of(inputs, scope, id)
    }

    /// `source_of` of `id` and its load (`load_found`) by a read of the hit (`index_of`).
    fn loaded_source(
        &mut self,
        inputs: &ObjectInputs<'db>,
        scope: &ScopeBioseqs<'_, '_>,
        id: &ParsedSeqId,
    ) -> Result<SubjectSource> {
        let found = self.source_of(inputs, scope, id)?;
        self.load_found(inputs, found)
    }

    /// The load of `source` where it is a database sequence (`ScopeWalk::report_load`, with
    /// whether `x_GetOid` keeps it, `kept`): refused where the scope's places give another
    /// sequence, or none where the loader would be asked.
    fn load_found(
        &mut self,
        inputs: &ObjectInputs<'db>,
        (source, kept): (SubjectSource, bool),
    ) -> Result<SubjectSource> {
        if let (
            SubjectSource::Database {
                header: ReportedHeader::Parsed(subject),
                ..
            },
            Some((_, db)),
        ) = (&source, inputs.database)
        {
            let (_, _, walk) = self.readers(db)?;
            if !matches!(
                walk.report_load(subject, kept),
                Some(HitLoad::Loaded | HitLoad::Placed)
            ) {
                return Err(refused_in(inputs.formats(), SCOPE_ELSEWHERE));
            }
        }
        Ok(source)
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
    /// (`PREFETCH_THROW_ORDER`: a text of the loads, or the handles' moment of a lookup). Equal ids
    /// of `ids` are one reference (`prefetch_reads`).
    fn prefetch<'i>(
        &mut self,
        inputs: &ObjectInputs<'db>,
        scope: &ScopeBioseqs<'_, '_>,
        ids: &[&'i ParsedSeqId],
    ) -> Result<(bool, bool)> {
        let mut seen: FxHashSet<*const ParsedSeqId> = FxHashSet::default();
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
        // The first spelling of each local id's handle, and the later ones, which take its answer
        // (`found_spelling`).
        let mut spelled: FxHashMap<ScopeHandle, &ParsedSeqId> = FxHashMap::default();
        let mut respelled: Vec<(&ParsedSeqId, ScopeHandle)> = Vec::new();
        for &id in ids {
            if seen.insert(std::ptr::from_ref(id)) && (!has_known || self.known(id).is_none()) {
                if let Some(handle) = local_handle(id) {
                    if self.found_spelling(id, Some(&handle)).is_some() {
                        continue;
                    }
                    match spelled.entry(handle) {
                        Entry::Occupied(first) => {
                            respelled.push((id, first.key().clone()));
                            continue;
                        }
                        Entry::Vacant(first) => {
                            first.insert(id);
                        }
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
<<<<<<< ours
                    } => Some((at, &**subject)),
                    SubjectSource::NoBioseq(_) => {
                        finds_none = true;
                        None
||||||| base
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
                        let own = OwnLines::new(index, set, own, titles, heading, as_shown);
                        records.own_lines.push(own);
=======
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
>>>>>>> theirs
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
            self.walked = match throws {
                true => Walked::Unsure,
                false => Walked::ByPrefetch,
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
        for (handle, first) in spelled {
            self.local_at.insert(handle, self.key_at[first]);
        }
        for (id, handle) in respelled {
            self.found_spelling(id, Some(&handle));
        }
        Ok((finds_none, throws))
    }

    /// Whether the Seq-align subject id `id`, found before, is that of a subject that no Bioseq
    /// holds (`SubjectSource::NoBioseq`).
    fn finds_no_bioseq(&self, id: &ParsedSeqId) -> bool {
        self.key_at
            .get(id)
            .is_some_and(|&at| matches!(self.sources[self.keys[at].1], SubjectSource::NoBioseq(_)))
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

    /// The sequence of the Seq-align subject id `id`: a query Bioseq of the request, a
    /// `-subject` Bioseq, or the database's loader's answer for the id (not yet loaded), and
    /// whether `x_GetOid` keeps that answer ([`database_sequence_of`]; true for the others).
    fn source_of(
        &mut self,
        inputs: &ObjectInputs<'db>,
        scope: &ScopeBioseqs<'_, '_>,
        id: &ParsedSeqId,
    ) -> Result<(SubjectSource, bool)> {
        // The id's entry, asked once for both data sources.
        let entry = scope.id_entry(id);
        let refuse = |miss: SubjectMiss| refused_in(inputs.formats(), &miss.words());
        let source = match scope.queries_holding_own(&entry, id).map_err(refuse)? {
            Some(Finds::One(query)) => SubjectSource::Query(query),
            Some(Finds::Several) => {
                return Err(refused_in(
                    inputs.formats(),
                    &format!(
                        "a subject id that names several query Bioseqs of the request, \
                         {PICKED_BY_ADDRESS}"
                    ),
                ))
            }
            None => match inputs.database {
                None => {
                    match scope.row_subjects_holding(&entry, id).map_err(refuse)? {
                        Some(Finds::One(at)) => SubjectSource::Bioseq(at),
                        // Built on the miss path alone.
                        None => SubjectSource::no_bioseq(id).ok_or_else(|| {
                            refused_in(
                                inputs.formats(),
                                "a subject id that names no -subject Bioseq of the request",
                            )
                        })?,
                        Some(Finds::Several) => {
                            return Err(refused_in(
                                inputs.formats(),
                                &format!(
                                    "a subject id that names several -subject Bioseqs of the \
                                     request, {PICKED_BY_ADDRESS}"
                                ),
                            ))
                        }
                    }
                }
                Some((name, db)) => {
                    let (lookup, headers, _) = self.readers(db)?;
                    if let Some(query) = scope.located_spelling(id) {
                        return match query.sequence {
                            QuerySequence::Database(ordinal) => {
                                let oid = (db.oid(ordinal).get(), true);
                                database_sequence_of(
                                    db,
                                    headers,
                                    id,
                                    oid,
                                    inputs.formats(),
                                    Some(scope),
                                )
                            }
                            _ => Ok((SubjectSource::no_bioseq(id).expect("a local id"), true)),
                        };
                    }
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
        Ok((source, true))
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
        self.add_key(id, index);
        Ok(index)
    }

    /// The subject index of the sequence `source`: a database sequence that no subject is yet is
    /// a load of the object, in the order of NCBI's loads (`LoaderRun::note_source`), whose
    /// handles the scope notes as `note` says; a subject that `index_unread` admitted is loaded
    /// at its first read. The Seq-align subject id `id` that found `source` is noted where it is
    /// not the subject's own (`other_ids`).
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
            if note != Note::Unread && !self.unnoted.is_empty() && self.unnoted.remove(&index) {
                self.first_reads.push(index);
                Self::note(inputs, scope, &self.sources[index], note);
            }
            return Ok(self.note_found_id(index, id));
        }
        let facts = source_facts(inputs, scope, &source)?;
        match note {
            Note::Unread => {
                self.unnoted.insert(self.sources.len());
            }
            Note::Load | Note::Noted => Self::note(inputs, scope, &source, note),
        }
        if scope.keeps_handles() && display_asks(&source) {
            self.looked.push((self.sources.len(), None));
        }
        self.by_sequence.insert(sequence, self.sources.len());
        self.sources.push(source);
        self.facts.push(facts);
        Ok(self.note_found_id(self.sources.len() - 1, id))
    }

    /// The subject index `index`, which the Seq-align subject id `id` found: noted in
    /// `other_ids` where it is a database subject made for another id.
    fn note_found_id(&mut self, index: usize, id: &ParsedSeqId) -> usize {
        if let SubjectSource::Database {
            header: ReportedHeader::Parsed(subject),
            ..
        } = &self.sources[index]
        {
            self.other_ids |= !subject.is_alignment_id(id);
        }
        index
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

/// LOSAT's words for a description line whose title lookup finds a sequence that LOSAT does not
/// know (`Subjects::titles_of_others`).
pub(super) const LINE_FINDS_UNKNOWN: &str = "database sequences of one display id, whose \
     description lines may show each other's titles in NCBI BLAST+";

/// The refusal of a database sequence whose load by an id of an archive NCBI's places may answer
/// with another sequence, or with none.
const SCOPE_ELSEWHERE: &str =
    "a database sequence that NCBI BLAST+'s lookup of its Seq-align id may not give as it is";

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
/// it is ([`load_given_elsewhere`]: `ParsedSubject::found`, `unfetchable`, `bioseq_load_throws`,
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
) -> Result<(SubjectSource, bool)> {
    let resolved = match lookup_database_oid((name, db), lookup, id, loaders, format)? {
        LoaderOid::Found(oid, from_loader) => (oid, from_loader),
        LoaderOid::Throws(exception) => return Ok((SubjectSource::thrown(id, *exception), true)),
        LoaderOid::NotFound => {
            if let Some(source) = SubjectSource::no_bioseq(id) {
                return Ok((source, true));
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
fn asks_no_server(id: &ParsedSeqId) -> bool {
    match id {
        ParsedSeqId::Local(_) => true,
        ParsedSeqId::General(tag) => tag.db.eq_ignore_ascii_case(b"SRA"),
        _ => false,
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:393-417
// NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:440-449
/// Builds [`SubjectSource::Database`] for `id` from a resolved `(oid, from_loader)` pair
/// (`lookup_database_oid`), refused where [`load_given_elsewhere`] is, with the handles of the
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
) -> Result<(SubjectSource, bool)> {
    let ordinal = db.ordinal_of(oid);
    if db.utf8_string_path(ordinal).is_some() {
        return Err(refused_in(
            format,
            "a database sequence whose header holds a UTF8String",
        ));
    }
    let header = read_header_of_id(headers, ordinal, id, from_loader, PROGRAM)?;
    let mut kept = true;
    if let ReportedHeader::Parsed(subject) = &header {
        kept = from_loader || loader_keeps(subject.defline_set(), &subject.loader_id());
        let find = scope.map_or_else(
            || scope_find(subject, id, NameBlockers::Unknown),
            |scope| scope.with_blockers(|blockers| scope_find(subject, id, blockers)),
        );
        if empty_handle_asks_servers(subject, id, find) {
            return Err(refused_in(format, SCOPE_ASKS_SERVERS));
        }
        if load_given_elsewhere(subject, id, find) {
            return Err(refused_in(format, SCOPE_ELSEWHERE));
        }
    }
    let source = SubjectSource::Database {
        oid,
        ordinal,
        header,
    };
    Ok((source, kept))
}

// NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:393-417
/// The sequence `source` of a lookup ([`database_sequence_of`]) where `x_GetOid` keeps it
/// (`kept`), else refused (`SCOPE_ELSEWHERE`): the lookups whose id no place before NCBI's loader
/// answers here (a query location's, read before the scope exists; a row's query id, after the
/// caller's own find in the scope's Bioseqs; the prefetch's, whose pass skips the scope's index
/// and whose cache and `m_Ids` the lookup's `from_loader` already holds).
fn kept_or_refused(
    (source, kept): (SubjectSource, bool),
    format: FormatsName,
) -> Result<SubjectSource> {
    if !kept {
        return Err(refused_in(format, SCOPE_ELSEWHERE));
    }
    Ok(source)
}

// NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:440-449
/// Whether NCBI's lookup or loader may not give the database sequence `subject` as it is for the
/// id `id` of its load ([`database_sequence_of`]'s refusal, `SCOPE_ELSEWHERE`), whose find by
/// NCBI's scope is `find` ([`scope_find`] of that id): the lookup gives another sequence or none
/// (`ParsedSubject::found`), the load throws (`bioseq_load_throws`), the handle is empty
/// (`ParsedSubject::empty_handle`), NCBI's scope does not get its Bioseq for `id`, or gets it or
/// not by the rest of the run's handles (`find`, line RG-KB item 12i-c), or the scope
/// gets it but the formatters do not find its definition line (`unfetchable`). The empty handles
/// of an id that NCBI asks its servers for are refused before, in their own words
/// ([`empty_handle_asks_servers`]). A Bioseq that the
/// scope gets by the name of a `pir` or `prf` accession alone (`seqid::relation::
/// found_by_name_alone`: its line holds `id` only by its local form) is the one the formatters
/// show: NCBI BLAST+ 2.17.0 writes its rows (probe P of 12i-d2: `pir|AB12|` of `tests/db_search/
/// kb12ic/al1` gives `aA`'s Bioseq and letters in every format), where `x_GetOid` keeps the
/// sequence, as it does there (`aA`'s second definition line is `pir|AB12`), which
/// [`database_sequence_of`] tests before this.
fn load_given_elsewhere(subject: &ParsedSubject, id: &ParsedSeqId, find: LoadedFind) -> bool {
    subject.found().is_some()
        || subject.bioseq_load_throws()
        || subject.empty_handle()
        || match find {
            LoadedFind::Found => {
                subject.unfetchable() && !found_by_name_alone(&subject.bioseq_defline().ids, id)
            }
            LoadedFind::NotFound | LoadedFind::Unsure => true,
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
/// Whether outfmt 0's heading writes the bytes of the Bioseq `bioseq` (a line of its Seq-ids
/// alone, titled `titles`) of its definition line `line` alone: the title is the Bioseq's (as an
/// unset or empty one is) and the id has the same bytes in NCBI's two branches. The lines' branch
/// shows a `lcl|Subject_` id that the Bioseq's leaves out (`defline_set::alignment_line_id`),
/// writes the space before the title without `-html` only after an id or a GI, and under `-html`
/// links with the line's taxid and anchors with the id's version (`HtmlHeading::line_id`).
fn heads_as_the_bioseq(
    line: &crate::seqid::BlastDefline,
    bioseq: &crate::seqid::BlastDefline,
    titles: &BioseqTitles,
    shown: ShownIds<'_>,
) -> bool {
    use crate::report::html_ids::anchor;
    let titled = match line.title.as_deref() {
        None | Some([]) => true,
        Some(title) => titles.title(false).is_ok_and(|made| made.text == title),
    };
    if !titled {
        return false;
    }
    if line.ids == bioseq.ids {
        // The id, the GI and the ids of the link are the same: the id's text differs only by the
        // branch, the link by the taxid and the anchor by the version.
        let mut text = Vec::new();
        let same_text =
            crate::seqid::defline_set::line_id_is_a_records(line, shown.show_gis, &mut text);
        if shown.links.is_none() {
            return same_text && !text.is_empty();
        }
        let anchored = |id: &ParsedSeqId, with_version: bool| {
            let mut out = Vec::new();
            anchor(line.gi(), id, with_version, &mut out);
            out
        };
        // The links are made only where one of them can differ. A registry that throws ends both.
        if same_text
            && line.taxid.unwrap_or(0) == bioseq.taxid.unwrap_or(0)
            && line
                .display_id()
                .is_some_and(|id| anchored(id, true) == anchored(id, false))
        {
            return true;
        }
    }
    writes_the_same_id(line, bioseq, shown)
}

/// Whether outfmt 0's heading writes the same bytes, up to the title, of the definition line
/// `line` in the lines' branch and of the Bioseq `bioseq` in the Bioseq's
/// (`heads_as_the_bioseq`): the ids written by both and compared.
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
        alignment_line_id(bioseq, show_gis, true, &mut of_bioseq);
        return !of_line.is_empty() && of_line == of_bioseq;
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
    let written = |of: &crate::seqid::BlastDefline, display: &ParsedSeqId, record: bool| {
        let mut out = Vec::new();
        let taxid = of.taxid.unwrap_or(0);
        let id = |out: &mut Vec<u8>| alignment_line_id(of, show_gis, record, out);
        heading
            .line_id(&of.ids, display, of.gi(), taxid, !record, id, &mut out)
            .ok()
            .map(|_| out)
    };
    written(line, line_id, false) == written(bioseq, bioseq_id, true)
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
    /// Whether each line alone gives the heading's bytes (`heads_as_the_bioseq`; none where no
    /// heading reads the lines).
    heads: Vec<bool>,
    /// Whether every line has a Seq-id and the description line's link is the one without a
    /// taxid.
    describes: bool,
    /// Whether the report's description lines show a GI (`-show_gis`, `-html`).
    shows_gi: bool,
    show_gis: bool,
    /// The hits (query and run, in that order) whose description line shows another Bioseq's
    /// title, with that Bioseq's record ([`Self::set_title_of`]): the "use this seqid" list
    /// chooses the line, so the title is one of the hit, not of the subject.
    others: Vec<(usize, u32, Arc<ParsedSubject>)>,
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
    /// those of `bioseq` and whose titles `titles`; `heading`: whether a heading reads them.
    pub(super) fn new(
        at: usize,
        set: crate::seqid::defline_set::DeflineSet,
        bioseq: crate::seqid::BlastDefline,
        titles: &BioseqTitles,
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
        let heads = |line| heads_as_the_bioseq(line, &bioseq, titles, shown);
        Self {
            at,
            heads: if heading {
                set.deflines.iter().map(heads).collect()
            } else {
                Vec::new()
            },
            describes: !takes_taxid && set.deflines.iter().all(|line| !line.ids.is_empty()),
            shows_gi: shown.show_gis || shown.links.is_some(),
            show_gis: shown.show_gis,
            others: Vec::new(),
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
    /// Seq-align id does not name it) and the title of the Bioseq that the id finds, which may be
    /// another one ([`Self::title_of`]). No other member of a line is written. `None` where NCBI
    /// throws at a string of the list.
    pub(super) fn description<S: AsRef<[u8]>>(
        &self,
        list: &[S],
        aln_id: &ParsedSeqId,
    ) -> Option<LineBytes> {
        use crate::report::use_this_seq::shows;
        let shown = described_defline(&self.set, list, aln_id)?;
        let Some(shown) = shown.filter(|_| self.describes) else {
            return Some(LineBytes::OTHERS);
        };
        let line = &self.set.deflines[shown.index];
        if !line.display_id().is_some_and(|id| self.describes_id(id)) {
            return Some(LineBytes::OTHERS);
        }
        let gi = if shown.found { line.gi() } else { 0 };
        let listed_gi = match shows(list, &self.bioseq) {
            Some(true) => self.bioseq.gi(),
            _ => 0,
        };
        Some(LineBytes {
            unlisted: !self.shows_gi || gi == self.bioseq.gi(),
            listed: !self.shows_gi || gi == listed_gi,
        })
    }

    /// Keeps `record` as that of the Bioseq whose title the description line of the hit `run` of
    /// the query `q` shows in place of this one's (`pairwise::lines_of_others`, whose hits are
    /// in the order of `others`).
    pub(super) fn set_title_of(&mut self, (q, run): (usize, u32), record: Arc<ParsedSubject>) {
        self.others.push((q, run, record));
    }

    /// The record of the Bioseq whose title the description line of the hit `run` (an index of
    /// its runs) of the query `q` shows, where it is not this one ([`Self::set_title_of`]).
    pub(super) fn title_of(&self, q: usize, run: u32) -> Option<&Arc<ParsedSubject>> {
        let of_hit = |other: &(usize, u32, _)| (other.0, other.1);
        let at = self.others.binary_search_by_key(&(q, run), of_hit).ok()?;
        Some(&self.others[at].2)
    }

    /// Whether a description line writes the same of the display id `id` as of the Bioseq's (its
    /// text and its label, which the links take), and `id` can find the Bioseq (it matches one of
    /// its ids). The lookup by `id` may give another Bioseq, whose title the line then shows
    /// ([`Self::title_of`]).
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
fn bioseq_protein(bioseq: Bioseq<'_>) -> bool {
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

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:433, 497-498
/// The display id of the ids of the Bioseq `bioseq` of the request (`GetDisplayIds`:
/// `FindBestChoice` of them by `CSeq_id::WorstRank`), by which its description line looks its
/// title up where it has no definition lines of its own ([`line_id`]); `None` where no id ranks.
fn display_id(bioseq: Bioseq<'_>) -> Option<&ParsedSeqId> {
    crate::seqid::rank::find_best(bioseq.ids(), crate::seqid::rank::text_score)
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:4735-4793
/// The definition line of `set` that a description line shows under the "use this seqid" list
/// `list`, or of the Seq-align id `aln_id` where that is empty (`Some(None)` for a set without a
/// line); `None` where NCBI throws at a string of the list.
fn described_defline<S: AsRef<[u8]>>(
    set: &DeflineSet,
    list: &[S],
    aln_id: &ParsedSeqId,
) -> Option<Option<DisplayDefline>> {
    use crate::report::use_this_seq::shows;
    if list.is_empty() {
        return Some(set.display_defline(aln_id));
    }
    for line in &set.deflines {
        shows(list, line)?;
    }
    Some(set.display_defline_by(|line| shows(list, line) == Some(true)))
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:433, 459-498
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:1518-1545
/// The Seq-id by which the description line of a hit looks its title up (`sdl->id`), where the
/// lookup of the hit's subject id found the Bioseq `bioseq` of the request, whose binary
/// definition lines are `field` and whose first Seq-align is `align`: the one rule of the
/// object's replay (`SubjectScope::line_lookups`) and of the printing
/// (`ScopeBioseqs::line_shows`). Without lines, or with a set of none, the Bioseq's
/// [`display_id`]; else that of the line chosen by the Seq-align's list where its scores give an
/// `hspNum` (`PlannedQuery::lists_description`), or by its subject id. `None` where the lines or
/// the list do not read: NCBI writes `Unknown` without a lookup, or ends, and the report refuses
/// them (`BioseqRecords::of`, `OwnLines::description`). Line RG-F3, probe `m121` part B (NCBI
/// BLAST+ 2.17.0 rc 0, each eight times): cells `h_q_aft`, `p_hits_n`, `p_swap_n`, `g_list_emb`.
fn line_id<'b>(
    bioseq: Bioseq<'b>,
    field: Option<DeflinesField<'b>>,
    align: &ReadAlign<'_>,
) -> Option<Cow<'b, ParsedSeqId>> {
    let of_bioseq = || display_id(bioseq).map(Cow::Borrowed);
    let Some(field) = field else {
        return of_bioseq();
    };
    let set = (field.and_then(crate::writedb::deflines::decode_request_deflines)).ok()?;
    if set.deflines.is_empty() {
        return of_bioseq();
    }
    let list = if align.gives_hsp_num() {
        align.use_this_seq(ListReads::Table).ok()?
    } else {
        Vec::new()
    };
    let shown = described_defline(&set, &list, align.seq_id(1).ok()?)??;
    let id = set.deflines[shown.index].display_id()?;
    Some(Cow::Owned(id.clone()))
}

/// LOSAT's words where the Seq-id of a Bioseq's own definition line finds no Bioseq of the
/// request: it has a version that the Bioseq's id, which it matches, has not (`CSeq_id::Match`
/// reads past that, the scope's lookup does not). NCBI's scope then asks NCBI's servers for it,
/// whose answer decides the title (`Unknown` and the hit's own id where they give none). Line
/// RG-F3, probe `m121` part C (cells `v_np`, `v_p`, NCBI BLAST+ 2.17.0 offline, each eight times).
const NO_TITLE_FOUND: &str = "a subject Bioseq whose own definition line has a Seq-id that names \
     no Bioseq of the request (NCBI BLAST+ then asks NCBI's servers for its title)";

/// A Bioseq of the request, with its position where it is a `-subject` one
/// ([`ScopeBioseqs::line_shows`]).
pub(super) type LineBioseq<'r> = (Bioseq<'r>, Option<usize>);

/// LOSAT's words for a display id that several `what` of the request hold, of which NCBI's scope
/// picks one by memory addresses for the title of a description line.
pub(super) fn display_by_address(what: &str) -> String {
    format!("a display id that names several {what} of the request, {PICKED_BY_ADDRESS}")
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

// NCBI reference (598d8ae6): c++/src/objmgr/util/create_defline.cpp:1264, 1407-1410, 3928
// NCBI reference (598d8ae6): c++/src/objmgr/util/create_defline.cpp:1815-1859, 3994-4008
/// Whether `GenerateDefline` makes the title of `bioseq` of its annotations: it has no title
/// descriptor, or one of no more than the marks that NCBI strips from its end, and no PDB or
/// patent id, which gives the title without them.
fn untitled(bioseq: Bioseq<'_>) -> bool {
    (bioseq.title()).is_none_or(|title| title.iter().all(|byte| b".,;~ ".contains(byte)))
        && !(bioseq.ids()).any(|id| matches!(id, ParsedSeqId::Pdb(_) | ParsedSeqId::Patent(_)))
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
    /// holds each query Bioseq alone (`Queries::bioseqs`). The titles (`made_titles`) are made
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
        if let Some(what) = scope.refused_binds() {
            return Err(refused(what));
        }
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
            let (bioseq, subject, parse_local) = match *source {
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
                SubjectSource::Bioseq(at) => (scope.subjects[at], Some(at), believe),
                SubjectSource::Query(at) => (
                    scope.queries[at].bioseq().expect("a query Bioseq"),
                    None,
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
            let make_titles = || scope.made_titles(bioseq, subject, &ids);
            let mut titles = made.then(make_titles);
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
                        let own = OwnLines::new(index, set, own, titles, heading, as_shown);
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
                        titles = Some(make_titles());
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
                            titles = Some(make_titles());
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
                        titles = Some(make_titles());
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
/// a row prints (`printed`), `None` for the others.
fn subject_entries<'d>(
    db: Option<&SeqDb>,
    spec: &TabularSpec,
    sources: &'d [SubjectSource],
    records: &'d BioseqRecords,
    printed: &[bool],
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
                        SubjectValues::of_parsed(
                            subject,
                            spec,
                            length,
                            std::borrow::Cow::Owned(taxonomy),
                            protein,
                            true,
                            index,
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
                            SubjectValues::of_parsed(
                                subject,
                                spec,
                                records.lengths[index],
                                std::borrow::Cow::Owned(TabularTaxonomy::default()),
                                protein,
                                false,
                                index,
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
    // default, gapped otherwise), whose rows are the Seq-aligns' segments (`RowLookups`).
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
    // outfmt 7's `# Subject:` line of each query where the formatter has no database name
    // (`subject_header_texts`).
    let subject_headers =
        commented && inputs.database.is_none() && std::env::var_os("BL2SEQ_LEGACY").is_some();
    // The rows' lookups, which the object's replay makes and the rows' reads follow.
    let row_lookups = RowLookups::of(&spec, blastn, ungapped);
    let read = PrefetchRead::of(prefetch_limit, sets, alignments, None, inputs.formats());
    let aligns = PrefetchAligns {
        sets,
        alignments,
        held: &[],
        locations: true,
        rows: RowIds::Fields(row_lookups),
        cut: inputs.hitlist,
        headers: subject_headers.then(|| inputs.subject_index.get()),
        kept: None,
        query_bioseqs: None,
        table: None,
        numbered: None,
    };
    let queries = object_queries(
        inputs,
        &request.queries,
        &subject_bioseqs,
        inputs.formats(),
        Some((aligns, read.as_ref())),
    )?;
    if commented && !queries.iter().all(QueryEntry::found) {
        return Err(Refusal::Undecided(LOCAL_ELSEWHERE).into());
    }
    if sets.len() > queries.len() {
        return Err(refused("a result set without its query Bioseq"));
    }
    let mut scope = ScopeBioseqs::of_object(inputs, &queries, &subject_bioseqs, sets, alignments);
    // The rows' lookups of the `-subject` Bioseqs read the object's scope.
    scope.replay_subjects(&aligns, read.as_ref(), None, inputs.formats())?;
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
    let prefetches = read.is_some();
    let prefetch = read
        .map(|read| {
            prefetch_object(
                read,
                sets,
                alignments,
                &mut subjects,
                inputs,
                &scope,
                Some(&mut made),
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
        row_lookups,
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
            let all = read_set(&alignments[set.clone()], row_lookups.ungapped);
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
    // Bioseq has no `Blast-def-line-set` (`x_SetSubjectIds`).
    if spec.has(TabularField::QuerySeqId)
        || spec.has(TabularField::SubjectSeqId)
        || spec.has(TabularField::SubjectAllSeqIds)
    {
        check_mixed_alternatives(
            inputs,
            &spec,
            &queries,
            &scope,
            &subjects,
            &checks.lookups,
            sets,
            alignments,
            &plans,
            &printed,
            prefetches,
            prefetched,
            prefetched_subjects,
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
    let entries = subject_entries(db, &spec, &subjects.sources, &records, &printed)?;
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

    let subject_headers = match subject_headers {
        true => Some(subject_header_texts(
            inputs,
            &scope,
            &subject_bioseqs,
            plans.len(),
        )?),
        false => None,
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
            &checks.lookups.block(&queries, q).title,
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
            // The catch pushes the row's Seq-align id (`MapLengthLookup`).
            let pushed: [Vec<u8>; 2];
            if row.length_throws {
                let id = align
                    .seq_id(1)
                    .map_err(|stop| read_stop(ReadStop::Stop(stop)))?;
                pushed = [TabularId::Full, TabularId::Accession].map(|kind| {
                    let mut out = Vec::new();
                    tabular_id(std::slice::from_ref(id), kind, &mut out);
                    out
                });
                subject.lookup =
                    caught_lookup(subject.lookup, &pushed[0], id.gi().unwrap_or(0), &pushed[1]);
            }
            let mut query_row = query.query();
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

// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_aux.cpp:1110-1145
// NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:3280-3369
/// The refusal of a run without a database where the prefetch's `GetBioseqHandles` asks NCBI's
/// servers (GenBank's loader) for the first Seq-align subject id of a family that no Bioseq of
/// the request holds and that is not of [`asks_no_server`]: online, the servers' answer decides
/// the rows (line RG-F3 item WKF-L3, design check C2: cell `Pa2_m2`, NCBI BLAST+ 2.17.0 offline
/// posts its connection errors; a local id that none holds keeps the handles resolved before
/// the throw, cell `Pa3_m2`). As a database run refuses an id that its database lacks.
const PREFETCH_ELSEWHERE: &str =
    "Seq-align subject ids that no Bioseq of the request holds, whose sequences NCBI BLAST+ \
     asks its servers for";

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

/// The Seq-aligns of an object whose lookups NCBI's scope makes in a format's order around those
/// of its query locations ([`object_queries`], `SubjectScope::replay`): its result sets `sets`
/// of `alignments`, whether each result set's query location is looked up (`locations`; not at
/// `-outfmt 17`), the Seq-ids of each Seq-align that the rows look up (`rows`), the number of
/// subjects whose Seq-aligns they reach (`cut`, `PruneSeqalign`'s; `u32::MAX`: every one) and,
/// where outfmt 7's header of each result set names a `-subject` Bioseq (`BL2SEQ_LEGACY`, no
/// database: `subject_header_texts`), the run's index of its first subject (`headers`,
/// `ObjectInputs::subject_index`; `None`
/// elsewhere), the answers that XML2/JSON's one scope keeps where the object is one of query
/// locations among objects 2..N (`kept`, [`SubjectScope::seed`]; `None` elsewhere: one of query
/// Bioseqs gives them to `ScopeBioseqs::replay_subjects`), and the result sets of an earlier
/// object's held XML2/JSON report whose flush this object makes (`held`, each the Seq-aligns that
/// its pruning reads; empty elsewhere): NCBI makes that report's `Hit`s at the flush, after this
/// object's prefetch and before the result sets of this object that join or follow it, so the rows
/// of `held` are the first of the plan's result sets and the prefetch does not read them; and of an
/// XML2/JSON object 2..N of query locations, the query data source of its scope (`query_bioseqs`:
/// the held reports' query Bioseqs and the earlier objects' that its lookups find), which the
/// lookups of its replay ask first, as those of query Bioseqs ask theirs
/// (`ScopeBioseqs::query_bioseqs_holding`; `None` elsewhere), and the object's table of its
/// Seq-ids so far (`table`), which the scope of its query locations takes ([`located_in`]), so that
/// the object has one numbering of its handles ([`QueryBinds`]; `None` elsewhere: a table of its
/// own); and in an XML2/JSON object the rows of `held` and of `sets` as numbers of that table
/// (`numbered`, [`AlignRows`]; `None` elsewhere: the replay reads the Seq-aligns).
#[derive(Clone, Copy)]
pub(super) struct PrefetchAligns<'p, 'a> {
    pub(super) sets: &'p [std::ops::Range<usize>],
    pub(super) alignments: &'p [V<'a>],
    pub(super) held: &'p [Vec<V<'a>>],
    pub(super) locations: bool,
    pub(super) rows: RowIds<'p>,
    pub(super) cut: u32,
    pub(super) headers: Option<u32>,
    pub(super) kept: Option<&'p KeptAnswers>,
    pub(super) query_bioseqs: Option<&'p ScopeBioseqs<'p, 'a>>,
    pub(super) table: Option<&'p Cell<Handles>>,
    pub(super) numbered: Option<NumberedRows<'p>>,
}

/// The lookups of an object in a format's order: its Seq-aligns, with the prefetch's read of them
/// where it runs, which only the lookups of the prefetch read.
pub(super) type ReplayPlan<'p, 'a> = (PrefetchAligns<'p, 'a>, Option<&'p PrefetchRead<'a>>);

impl PrefetchAligns<'_, '_> {
    /// Which of tied `-subject` Bioseqs the lookups of the object begun last find: in the XML,
    /// XML2 and JSON reports ([`RowIds::QuerySubject`]) the first added, in any object.
    fn tied_subjects(&self, loaders: &LoaderRun) -> TiedSubjects {
        match self.rows {
            RowIds::QuerySubject => TiedSubjects::FirstAdded,
            _ => TiedSubjects::of_object(loaders),
        }
    }
}

/// The queries `queries` of an object whose `-subject` Bioseqs are `subjects` as every output
/// format but `-outfmt 11` takes them (`ObjectInputs`): its query Bioseqs, or the sequences that
/// NCBI's scope gives for the locations of a `seq-loc-list` (`located_queries`, refused in the
/// formats `format` where NCBI asks its servers for one), after the prefetch of the object's
/// Seq-aligns `aligns` (`None`: the locations alone, as a later XML2/JSON object looks object 1's
/// locations of a database up again; one of the `-subject` Bioseqs reads object 1's answer,
/// `ScopeIds::obj1_located`).
pub(super) fn object_queries<'r>(
    inputs: &ObjectInputs<'_>,
    queries: &'r Queries,
    subjects: &[Bioseq<'r>],
    format: FormatsName,
    aligns: Option<ReplayPlan<'_, 'r>>,
) -> Result<Vec<QueryEntry<'r>>> {
    match queries {
        Queries::SeqLocList(_) => match located_queries(
            &ScopeInputs {
                format,
                ..inputs.scope()
            },
            subjects,
            queries,
            aligns,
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

/// What NCBI's scope gives for the queries of a `seq-loc-list` (`located_queries`).
pub(super) enum Located<'r> {
    /// The sequence of each location, in order; a location of an id of `asks_no_server` that
    /// neither the database nor the `-subject` Bioseqs hold has none (`QueryEntry::unresolved`):
    /// NCBI's scope asks its last loader (GenBank's) for it, which gives nothing for such an id.
    /// Neither has a location of any id that a query Bioseq of an earlier XML2/JSON object holds
    /// (`SubjectScope::queries_answer`, with a database `ScopeBioseqs::queries_holding` of those
    /// Bioseqs): the readers' lookups find that Bioseq (row `wkfl3_dbqloc_15`).
    Found(Vec<QueryEntry<'r>>),
    /// A location of another Seq-id that no place holds: NCBI's scope asks its last loader,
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
/// the Seq-id (`id_scope::ScopeIndex::finds`) is the query itself. A Seq-id that neither holds is
/// `Located::Elsewhere`. Refused in the formats `format`: a sequence with taxids where the
/// taxonomy database's lookups throw (`TaxdbRun::load_throws`), with a title that the reader
/// repairs, a database sequence without a parsed definition line, and a Seq-id that names several
/// `-subject` Bioseqs. Without a database the one lookup of a query location of every output
/// format but `-outfmt 11` ([`archive_located`]), in the object's scope ([`SubjectScope`]),
/// whose lookups replay NCBI's order around the object's Seq-aligns `aligns`
/// (`SubjectScope::replay`: the prefetch, then for each result set its location and its rows'
/// Seq-ids): among the Bioseqs found before first, then by the data source, as `-outfmt 11`'s
/// lookups (line RG-F3 item WKF-L3 review 6 H-1, cells `Mm1`, `Q4` and `Qx`, NCBI BLAST+ 2.17.0
/// rc 0, each twice); the rows read that scope. An XML2/JSON object 2..N starts from the answers
/// that the document's one scope keeps (`PrefetchAligns::kept`, [`SubjectScope::seed`]): a kept
/// handle reads its answer, another that the data source holds finds two copies, and a location
/// of those makes its report the `catch`'s (cells `LFb` to `LFe` and `LFm` of WKFL3-16f, NCBI
/// BLAST+ 2.17.0 rc 0, each twice).
pub(super) fn located_queries<'r>(
    inputs: &ScopeInputs<'_>,
    subjects: &[Bioseq<'r>],
    queries: &'r Queries,
    aligns: Option<ReplayPlan<'_, 'r>>,
) -> Result<Located<'r>> {
    located_in(inputs, subjects, queries, false, aligns).map(|(located, _)| located)
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1066-1087
// NCBI reference (598d8ae6): c++/src/algo/blast/api/search_strategy.cpp:563-575, 661-678
// NCBI reference (598d8ae6): c++/src/algo/blast/api/objmgr_query_data.cpp:60-80
/// [`located_queries`] for `-outfmt 11`, with the `-subject` Bioseqs (positions in `subjects`)
/// that it writes (`None` with a database). Without a database, `WriteArchive`'s lookups in the
/// formatter's scope are the only ones: the Bioseq of each location's Seq-id, in order
/// (`GetBioseqSet` of the queries), then of each subject's best id (`FindBestChoice` by
/// `BestRank`, `Bioseq::best_id`), in order of the subjects ([`SubjectScope::find`]: among the
/// Bioseqs found before first, then the data source's lookup of every `-subject` Bioseq). So a
/// location takes that rule's Bioseq, and where the data source alone finds several, one that a
/// location before took decides (line RG-F3 item WKF-L3, review 2 H-1 and review 2b L-a: cells
/// `Lx_gp`, `LxU_pg`, `LxU_gp`, `La1` and `La2`, NCBI BLAST+ 2.17.0 rc 0, each twice); of two
/// that are not equal and hold the Seq-id, found before or not, the first added in the run's first
/// object (review 3 M-3: cells `La3` to `La6`), and in a later one, whose scope takes one by the
/// memory addresses, none: refused ([`TiedSubjects::ByAddressWhole`]). The subjects are looked up
/// only where every location is found.
pub(super) fn archive_located<'r>(
    inputs: &ScopeInputs<'_>,
    subjects: &[Bioseq<'r>],
    queries: &'r Queries,
) -> Result<(Located<'r>, Option<Vec<usize>>)> {
    located_in(inputs, subjects, queries, true, None)
}

/// [`located_queries`] after the prefetch of `aligns`, and for `archive` [`archive_located`]'s
/// lookups and written subjects.
fn located_in<'r>(
    inputs: &ScopeInputs<'_>,
    subjects: &[Bioseq<'r>],
    queries: &'r Queries,
    archive: bool,
    aligns: Option<ReplayPlan<'_, 'r>>,
) -> Result<(Located<'r>, Option<Vec<usize>>)> {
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
    let refuse = |miss: SubjectMiss| refused_in(format, &miss.words());
    // NCBI's query data source holds no Bioseq of query locations: of an XML2/JSON object
    // 2..N, the held reports' and the earlier objects' query Bioseqs (`query_bioseqs`).
    let query_bioseqs = aligns.and_then(|(aligns, _)| aligns.query_bioseqs);
    let Some((name, db)) = database else {
        // The locations up to the first that is not a whole sequence or an interval, which is
        // refused at its turn (after an earlier location that no place holds).
        let mut ids = ids();
        let mut locations = Vec::new();
        let mut bad = None;
        for id in ids.by_ref() {
            match id {
                Ok(id) => locations.push(id),
                Err(error) => {
                    bad = Some(error);
                    break;
                }
            }
        }
        // The object's table so far, which this scope's lookups and the readers after it go on
        // with (`PrefetchAligns::table`).
        let table =
            (aligns.and_then(|(aligns, _)| aligns.table)).map_or_else(Handles::default, Cell::take);
        let ranks = inputs.loaders.object_ranks();
        let mut scope = SubjectScope::new(ranks, subjects, &locations, table);
        // That scope binds no handle: its data sources read the entry's own keys alone.
        let queries_hold = |entry: &IdEntry, id: &ParsedSeqId, blockers: NameBlockers<'_>| {
            query_bioseqs.and_then(|scope| scope.query_bioseqs_holding(entry, id, blockers))
        };
        let held = ScopeHeld {
            subjects,
            queries: query_bioseqs.map_or(&[], |scope| scope.queries),
            queries_hold: match query_bioseqs {
                Some(_) => Some(&queries_hold),
                None => None,
            },
            // Of this replay: the object's scope is made of what it finds.
            deflines: &RefCell::default(),
        };
        let plan = if archive { None } else { aligns.as_ref() };
        scope.tied = match plan {
            Some((plan, _)) => plan.tied_subjects(inputs.loaders),
            None if archive => TiedSubjects::of_archive(inputs.loaders),
            // Object 1's locations looked up again (`structured`).
            None => TiedSubjects::FirstAdded,
        };
        scope.several = inputs.loaders.several_objects();
        scope.shared = scope.several
            && plan.is_some_and(|(plan, _)| matches!(plan.rows, RowIds::QuerySubject));
        // An XML2/JSON object 2..N starts from the answers that the document's one scope keeps,
        // as one of query Bioseqs does (`ScopeBioseqs::replay_subjects`).
        if let Some(kept) = plan.and_then(|(plan, _)| plan.kept) {
            scope.seed(kept);
        }
        let answers = scope.replay(held, plan, &locations, format)?;
        let mut out = Vec::new();
        for ((&id, answer), loc) in locations.iter().zip(answers).zip(queries.seq_locs()) {
            // A location that two copies of the `-subject` Bioseqs hold (an XML2/JSON object
            // 2..N): its report is the `catch`'s (`QueryScope::query_lookup`, which reads the kept
            // answers), whose query the data source's Bioseq is (cells `LFc`, `LFm` of
            // WKFL3-16f), which gives it only the length of a whole location (`location_length`):
            // where NCBI picks that by memory addresses (`by_address`), several (refused below).
            let answer = match answer {
                Err(SubjectMiss::Conflict { source, by_address })
                    if !(by_address && loc.choice().0 == "whole") =>
                {
                    Ok(Some(Finds::One(source)))
                }
                Err(SubjectMiss::Conflict { .. }) => Ok(Some(Finds::Several)),
                other => other,
            };
            // The lookups of the query locations make no title.
            match answer.or_else(SubjectMiss::taken).map_err(refuse)? {
                Some(Finds::One(at)) => {
                    out.push(QueryEntry::new(subjects[at], believe).at_location(id))
                }
                None if asks_no_server(id) => out.push(QueryEntry::unresolved(id, believe, None)),
                // The scope asks the query data sources before a server: the lookups of the
                // location find that query Bioseq (or refuse several), as a local id's.
                None if scope.queries_answer(held, id) && UnresolvedKey::of(id).is_some() => {
                    out.push(QueryEntry::unresolved(id, believe, None))
                }
                None => return Ok((Located::Elsewhere, None)),
                Some(Finds::Several) => {
                    return Err(refused_in(
                        format,
                        &format!(
                            "a query location whose id names several -subject Bioseqs, \
                             {PICKED_BY_ADDRESS}"
                        ),
                    ))
                }
            }
        }
        if let Some(error) = bad {
            return Err(error);
        }
        // Where a location is not found, NCBI stops there, before a subject's lookup (review 3
        // L-h of line RG-F3 item WKF-L3; `located_endpoint` refuses it).
        let all_found = out.iter().all(QueryEntry::found);
        let written = (archive && all_found).then(|| {
            let mut subject = |bioseq: &Bioseq<'r>| {
                let id = bioseq.best_id().expect("checked in check_subjects");
                match scope
                    .find(held, id)
                    .or_else(SubjectMiss::taken)
                    .map_err(refuse)?
                {
                    Some(Finds::One(at)) => Ok(at),
                    None => Err(refused_in(format, "a Seq-id that names no -subject Bioseq")),
                    Some(Finds::Several) => Err(refused_in(
                        format,
                        &format!(
                            "a Seq-id that names several -subject Bioseqs, {PICKED_BY_ADDRESS}"
                        ),
                    )),
                }
            };
            subjects
                .iter()
                .map(&mut subject)
                .collect::<Result<Vec<_>>>()
        });
        let written = written.transpose()?;
        // The rows' lookups read the object's scope (`ScopeBioseqs::subject_scope`).
        let scope = Arc::new(scope);
        for entry in &mut out {
            entry.subject_scope = Some(Arc::clone(&scope));
        }
        return Ok((Located::Found(out), written));
    };
    let lookup = db
        .seqid_lookup()
        .map_err(|error| database_error(error, PROGRAM))?;
    let headers = HeaderReader::new(db, false);
    let mut out = Vec::new();
    let mut spellings = None;
    for id in ids() {
        let id = id?;
        // The spelling whose answer the location's handle has (`first_local_lookups`).
        let asked = local_handle(id).and_then(|handle| {
            let spellings = spellings.get_or_insert_with(|| {
                first_local_lookups(aligns.as_ref(), ids().map_while(Result::ok))
            });
            spellings.get(&handle)
        });
        let asked = asked.unwrap_or(id);
        let found = lookup_database_oid((name, db), &lookup, asked, inputs.loaders, format)?;
        let Some(resolved) = found.taken(format)? else {
            // As without a database: the scope asks the query data sources before a server. With
            // a database `query_bioseqs` holds no location's Bioseq, so its answer is theirs.
            let queries_answer = || {
                query_bioseqs.is_some_and(|scope| !matches!(scope.queries_holding(id), Ok(None)))
                    && UnresolvedKey::of(id).is_some()
            };
            if !asks_no_server(id) && !queries_answer() {
                return Ok((Located::Elsewhere, None));
            }
            out.push(QueryEntry::unresolved(id, believe, Some(db)));
            continue;
        };
        // No scope here yet: the handles are not known (`NameBlockers::Unknown`).
        let source = kept_or_refused(
            database_sequence_of(db, &headers, asked, resolved, format, None)?,
            format,
        )?;
        out.push(database_query(db, &source, taxdb, believe, format)?.at_location(id));
    }
    Ok((Located::Found(out), None))
}

// NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_tree.hpp:767-770
// NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:2195-2240
/// The spelling that NCBI's scope looks up first of each local id's handle ([`local_handle`]) in
/// an object of the query locations `locations` whose Seq-aligns are `aligns`: that of the
/// prefetch's subject ids, then the locations'; without the prefetch, of each result set its
/// location, then the ids that its rows look up, of the pairwise reports in the order and up to
/// the limits of their reads (`SubjectScope::pairwise_rows`): an id that the report never reads
/// binds no handle. Its answer is the handle's, which a version 5 database could give otherwise
/// for another spelling ([`Subjects::found_spelling`]).
fn first_local_lookups<'i>(
    aligns: Option<&ReplayPlan<'_, '_>>,
    locations: impl Iterator<Item = &'i ParsedSeqId>,
) -> FxHashMap<ScopeHandle, ParsedSeqId> {
    let mut firsts: FxHashMap<ScopeHandle, ParsedSeqId> = FxHashMap::default();
    let mut note = |id: &ParsedSeqId| {
        if let Some(handle) = local_handle(id) {
            firsts.entry(handle).or_insert_with(|| id.clone());
        }
    };
    let prefetch = aligns.and_then(|(_, read)| read.as_ref());
    if let Some(Ok(Some(read))) = prefetch.map(|read| read.0.as_ref().map(Option::as_ref)) {
        read.ids.iter().for_each(|id| note(id));
    }
    for (at, location) in locations.enumerate() {
        note(location);
        let Some((plan, None)) = aligns else {
            continue;
        };
        let set = plan
            .sets
            .get(at)
            .map_or(&[][..], |set| &plan.alignments[set.clone()]);
        if let RowIds::Pairwise {
            descriptions,
            alignments,
            order,
            ..
        } = plan.rows
        {
            let Some(aligns) = order.of_set(set) else {
                break;
            };
            let kept = |shown: usize| {
                let cut = u32::try_from(shown).unwrap_or(u32::MAX);
                super::archive::prune_seqalign_len(&aligns, cut, |_, _| {}).unwrap_or(0)
            };
            // The description table's: the first query id, then the subjects'.
            let described = match aligns.first() {
                Some(first) if !first.is_global() => kept(descriptions),
                _ => 0,
            };
            for (at, align) in aligns[..described].iter().enumerate() {
                for row in usize::from(at > 0)..2 {
                    let _ = align.seq_id(row).map(&mut note);
                }
            }
            (aligns[..kept(alignments)].iter()).all(|align| {
                plan.rows.walk(align, |_, id| {
                    note(id);
                    true
                })
            });
            continue;
        }
        let Ok(kept) = super::archive::prune_seqalign_len(set, plan.cut, |_, _| {}) else {
            continue;
        };
        for align in iter_set(&set[..kept], plan.rows.split()) {
            let read = match plan.rows {
                RowIds::QuerySubject | RowIds::RefTarget { .. } => {
                    align.seq_id(1).map(&mut note).is_ok()
                }
                rows => rows.walk(&align, |_, id| {
                    note(id);
                    true
                }),
            };
            if !read {
                break;
            }
        }
    }
    firsts
}

/// Where a result set's Seq-aligns start a hit, at which its report makes the title of the
/// subject: with `headings` (`-outfmt 0`) each whose subject id does not match the previous one's,
/// else (`5`, `13` to `16`) each whose subject id does not match that of the hit's first.
#[derive(Default)]
struct HitTitles<'a> {
    headings: bool,
    last: Option<&'a ParsedSeqId>,
}

impl<'a> HitTitles<'a> {
    /// Whether the Seq-align of the subject id `id`, the next of the set, starts a hit.
    fn starts(&mut self, id: &&'a ParsedSeqId) -> bool {
        let starts = (self.last)
            .is_none_or(|last| !std::ptr::eq(last, *id) && compare(id, last) != Sic::Yes);
        if starts || self.headings {
            self.last = Some(id);
        }
        starts
    }
}

/// What a lookup of [`SubjectScope`] gives: the `-subject` Bioseq or Bioseqs found, or its miss.
pub(super) type ScopeAnswer = std::result::Result<Option<Finds>, SubjectMiss>;

/// What a lookup of [`SubjectScope`] reads besides its state: the `-subject` Bioseqs
/// (`subjects`), the queries whose records rank the handles before theirs (`queries`,
/// [`request_ranks`]: a run's query Bioseqs, none of query locations), and of a run of query
/// Bioseqs in the replay, the query Bioseqs that the query data source, which NCBI's scope asks
/// first, finds for an id (`queries_hold`, with its entry and the handles' unpacked accessions
/// now: `ScopeBioseqs::query_bioseqs_holding`); `None` for query locations, whose Bioseqs the
/// query data source does not hold, and for the readers after the replay, which ask the queries
/// themselves first; and the definition lines that the walks of these Bioseqs found so far
/// (`deflines`).
#[derive(Clone, Copy)]
struct ScopeHeld<'h, 'r> {
    subjects: &'h [Bioseq<'r>],
    queries: &'h [QueryEntry<'r>],
    queries_hold: Option<&'h dyn Fn(&IdEntry, &ParsedSeqId, NameBlockers<'_>) -> Option<Finds>>,
    deflines: &'h RefCell<DeflinesHeld<'r>>,
}

impl<'r> ScopeHeld<'_, 'r> {
    /// The Bioseq that the lookup `answer` ([`SubjectScope::find_after_queries`]) found, with its
    /// place: `None` for none, `Some(None)` for several (which the report refuses).
    fn bioseq_of(
        self,
        answer: std::result::Result<ScopeAnswer, Finds>,
    ) -> Option<Option<(Bioseq<'r>, SubjectSource)>> {
        match answer {
            Err(Finds::One(query)) => {
                let bioseq = self.queries[query].bioseq();
                Some(bioseq.map(|bioseq| (bioseq, SubjectSource::Query(query))))
            }
            Ok(answer) => match answer.or_else(SubjectMiss::taken) {
                Ok(Some(Finds::One(at))) => {
                    Some(Some((self.subjects[at], SubjectSource::Bioseq(at))))
                }
                Ok(Some(Finds::Several)) => Some(None),
                Ok(None) | Err(_) => None,
            },
            Err(Finds::Several) => Some(None),
        }
    }

    /// [`ScopeBioseqs::deflines_field`] of the Bioseq of `source` ([`Self::bioseq_of`]), of the
    /// one walk of it.
    fn deflines_field(self, source: &SubjectSource) -> Option<DeflinesField<'r>> {
        (self.deflines.borrow_mut()).field((self.queries, self.subjects), source)
    }
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:482-487
// NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:1115-1126, 3280-3330
/// The one map of the handles that XML2/JSON's one scope has resolved, each with what it is
/// bound to ([`KeptAnswer`]), across objects (NCBI formats every object in one scope): a handle
/// keeps the first answer found, whichever data source gave it, and a data source added later
/// makes only the unresolved handles look up again (`x_ClearCacheOnNewDS`). So a lookup that
/// found nothing or two copies ([`SubjectMiss::Conflict`]) keeps nothing. Line RG-F3 item WKF-L3,
/// rows `wkfl3_ds1_*` to `wkfl3_ds4_*` and `wkfl3_ds7_*` (NCBI BLAST+ 2.17.0 rc 0, twice).
///
/// One target is missing here: a database's sequence. NCBI's scope also keeps a handle that the
/// database answered; LOSAT keeps that only of object 1's query locations
/// (`structured::ScopeIds::obj1_located`), so in a run with a database a later object's query
/// Bioseq of such a Seq-id is still shown as itself.
#[derive(Default)]
pub(super) struct KeptAnswers {
    answers: FxHashMap<ScopeHandle, KeptAnswer>,
}

/// What a handle of [`KeptAnswers`] is bound to.
enum KeptAnswer {
    /// A query Bioseq of an object 2..N.
    Query(QueryPick),
    /// The `-subject` Bioseqs' answer (never none found or a conflict).
    Subjects(ScopeAnswer),
}

impl KeptAnswers {
    /// Whether the scope has resolved the handle `key`.
    pub(super) fn contains(&self, key: &[u8]) -> bool {
        self.answers.contains_key(key)
    }

    /// Whether no handle is resolved.
    pub(super) fn is_empty(&self) -> bool {
        self.answers.is_empty()
    }

    /// The query Bioseq that the handle `key` is bound to, if to one.
    pub(super) fn query(&self, key: &[u8]) -> Option<QueryPick> {
        match self.answers.get(key)? {
            KeptAnswer::Query(pick) => Some(*pick),
            KeptAnswer::Subjects(_) => None,
        }
    }

    /// The `-subject` Bioseq (position) that the handle `key` is bound to, if to one: the first
    /// added of an [`SubjectMiss::UntitledTie`]; none of several that NCBI picks by memory
    /// addresses.
    pub(super) fn subject(&self, key: &[u8]) -> Option<usize> {
        match self.answers.get(key)? {
            KeptAnswer::Subjects(
                Ok(Some(Finds::One(at))) | Err(SubjectMiss::UntitledTie { first: at, .. }),
            ) => Some(*at),
            _ => None,
        }
    }

    /// Binds the handle `key`, if unresolved, to the query Bioseq `pick`.
    pub(super) fn bind_query(&mut self, key: ScopeHandle, pick: QueryPick) {
        (self.answers.entry(key)).or_insert(KeptAnswer::Query(pick));
    }

    /// Whether the scope keeps `answer`, a lookup of the `-subject` Bioseqs, for its handle: not
    /// one that found none or two copies.
    fn keeps(answer: &ScopeAnswer) -> bool {
        !matches!(answer, Ok(None) | Err(SubjectMiss::Conflict { .. }))
    }

    /// Keeps `answer` for the handle `key`, if unresolved ([`Self::keeps`]).
    pub(super) fn keep(&mut self, key: &ScopeHandle, answer: &ScopeAnswer) {
        if Self::keeps(answer) {
            (self.answers.entry(key.clone()))
                .or_insert_with(|| KeptAnswer::Subjects(answer.clone()));
        }
    }

    /// Keeps the answers of the lookups of the object's scope `scope` before its result set
    /// `set` ([`SubjectScope::replay`]: the prefetch's are turn 0; [`Self::keep`]). The rows of
    /// an object's held tail are looked up at its flush, after the next object's re-add and
    /// prefetch ([`PrefetchAligns::held`]).
    pub(super) fn keep_from(&mut self, scope: &SubjectScope, set: usize) {
        for (key, (answer, turn)) in scope.resolved() {
            if *turn as usize <= set && !self.answers.contains_key(key) {
                self.keep(&ScopeHandle(key.to_vec()), answer);
            }
        }
        self.keep_titled(scope, set);
    }

    /// Keeps what the titles made before the end of the object's result set `set` bound
    /// ([`SubjectScope::bind_titled`]), of handles unresolved.
    pub(super) fn keep_titled(&mut self, scope: &SubjectScope, set: usize) {
        for (handle, state) in (0..).zip(&scope.states) {
            if let Some((at, _)) = state.titled.filter(|&(_, turn)| turn as usize <= set) {
                let key = ScopeHandle(scope.ids.handle_key(handle).to_vec());
                self.keep(&key, &Ok(Some(Finds::One(at))));
            }
        }
    }
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:232-246, 329-492, 518-522
// NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:1769-1786, 1857-1880, 2195-2240
// NCBI reference (598d8ae6): c++/src/objmgr/scope_info.cpp:832-882, 920-939
/// The `-subject` Bioseqs of one archive object without a database as NCBI's scope holds them, of a
/// run of query locations (its queries' scope holds no Bioseq, `x_ExtractQueries`) or of query
/// Bioseqs, whose data source answers first (`ScopeHeld::queries_hold`;
/// `ScopeBioseqs::replay_subjects`); blast_formatter makes the scope again for each object: the
/// data source (`index`, their [`scope_index`]),
/// the Bioseqs found before (`found`, their ids in `before`), what the scope keeps for each
/// handle looked up (`states`, by its number in the object's one table `ids`, [`Handles`]: the
/// answer kept for a handle with the turn whose lookup made it, `turn`: 0 the prefetch's, `n + 1` result set `n`'s; an id that it does not
/// key is looked up each time), the unpacked accessions of the handles made so far (`handles`, kept
/// where a `-subject` Bioseq has a name alone, of those names' trees: the `-subject` Bioseqs'
/// ids and the query locations' at the start, `start_handles`, then the prefetch's Seq-align
/// ids and each id looked up) and the ranks of the records of the `-subject` Bioseqs' ids
/// (`request_ranks`: of the run's first object, made by the first walk that needs them; of a
/// later object, those of the first object that XML2/JSON's one scope keeps, else none, from the
/// start, `LoaderRun::object_ranks`). The one lookup is [`Self::find`], NCBI's order of the object's lookups
/// [`Self::replay`], and the rows read the state with [`Self::lookup`]
/// (`ScopeBioseqs::subject_scope`); outfmt 7's header of each result set reads the answer of
/// its subject's lookup at its turn (`headers`, [`Self::header`]). Line RG-F3 item WKF-L3,
/// review 6 H-1, M-s and L-r: one rule for every lookup of the object, in NCBI's order. An
/// XML2/JSON object 2..N starts with the answers that the document's one scope keeps
/// ([`KeptAnswers`], [`Self::readded`]).
pub(super) struct SubjectScope {
    index: ScopeIndex,
    before: ScopeIndex,
    found: Vec<bool>,
    ids: Handles,
    states: Vec<HandleState>,
    /// Whether the object is an XML2/JSON object 2..N, before which NCBI added the `-subject`
    /// Bioseqs again ([`Self::seed`]).
    readded: bool,
    /// Which of tied `-subject` Bioseqs a lookup finds, in the replay and after it.
    tied: TiedSubjects,
    turn: u32,
    /// Whether the report makes the title of each Bioseq, by [`place_of`]
    /// ([`Self::made_title`]).
    titled: Vec<bool>,
    /// The `-subject` Bioseqs by the accessions (lower case) of their text ids, made by the first
    /// title that asks ([`Self::bind_titled`]).
    by_accession: Option<FxHashMap<Vec<u8>, Vec<usize>>>,
    /// What those titles can change ([`Self::note_risk`]).
    risk: Option<TitleRisk>,
    /// Whether the archive file has more than one object ([`RunRisk`]).
    several: bool,
    /// Whether later objects can read the scope's answers ([`KeptAnswers`]): XML2/JSON's one scope.
    shared: bool,
    handles: Option<UnpackedAccessions>,
    ranks: std::sync::OnceLock<Arc<HandleRanks>>,
    headers: Vec<ScopeAnswer>,
    /// The names of the SAM records ([`Self::sam_rows`]).
    sam_names: SamNames,
    /// Whether the second lookup of a printed description line gave another answer than the
    /// line's own Bioseq ([`Self::line_lookups`]): the report's reader asks which
    /// ([`ScopeBioseqs::line_shows`]) only then.
    shows_other: bool,
}

/// What [`SubjectScope`] keeps for a handle: the `-subject` Bioseqs' answer
/// (`resolved`, with the turn whose lookup made it; [`SubjectScope::keep`],
/// [`SubjectScope::seed`]), the query Bioseqs that the query data source gave
/// (`queries`, [`SubjectScope::queries_found`]): the binding of that handle for the rest of the
/// object, as `resolved` is of a `-subject` Bioseq's. A handle's state, once set, does not change.
/// A handle that no lookup bound can have the Bioseq of a title (`titled`).
#[derive(Default)]
struct HandleState {
    resolved: Option<(ScopeAnswer, u32)>,
    queries: Option<Finds>,
    /// The `-subject` Bioseq (position) that the title made of it bound the handle to, with that
    /// title's turn ([`SubjectScope::bind_titled`]).
    titled: Option<(usize, u32)>,
}

impl HandleState {
    /// Whether a lookup of the handle reads its binding ([`SubjectScope::find_after_queries`]).
    fn is_bound(&self) -> bool {
        self.resolved.is_some() || self.queries.is_some()
    }

    /// The answer of [`SubjectScope::find_after_queries`] that the binding gives, if bound.
    fn answer(&self) -> Option<std::result::Result<ScopeAnswer, Finds>> {
        match &self.resolved {
            Some((answer, _)) => Some(Ok(answer.clone())),
            None => self.queries.map(Err),
        }
    }
}

/// How a report joins a query's Seq-aligns into hits by their subject ids
/// ([`ScopeBioseqs::finds_alike`]).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum HitJoins {
    /// By each Seq-align's own lookup.
    None,
    /// Those that follow each other (the pairwise and query-anchored reports); `sorted` where two
    /// hits of one Bioseq do not stay apart in it (`-sorthits`, `-sorthsps`, `-outfmt 1` to `4`).
    Following { sorted: bool },
    /// Each with the last one taken (the organism report).
    Any,
}

/// Of the objects of an archive file so far ([`ScopeBioseqs::refused_binds`]): LOSAT's words for
/// titles that can change what NCBI's lookups find, and whether the ids of one object name
/// several Bioseqs alike.
#[derive(Clone, Copy, Default)]
struct RunRisk {
    why: Option<&'static str>,
    alike: bool,
}

/// Titles of an object that can change what NCBI's lookups find ([`SubjectScope::note_risk`]).
struct TitleRisk {
    /// LOSAT's words for them; none in an archive of several objects, whose others can have some.
    why: Option<&'static str>,
    /// The subject ids of each result set's Seq-aligns, in the archive's order, equal ones that
    /// follow each other once, also those that the report does not look up.
    hits: Vec<Vec<ParsedSeqId>>,
    joins: HitJoins,
}

/// The place of the one Bioseq of the request that the lookup `answer`
/// ([`SubjectScope::find_after_queries`]) gives, in one row of the `count` `-subject` Bioseqs, then
/// the queries.
fn place_of(answer: &std::result::Result<ScopeAnswer, Finds>, count: usize) -> Option<usize> {
    match answer {
        Ok(Ok(Some(Finds::One(at))) | Err(SubjectMiss::UntitledTie { first: at, .. })) => Some(*at),
        Err(Finds::One(query)) => Some(count + query),
        _ => None,
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/format/cigar_formatter.cpp:166-173, 420-430
// NCBI reference (598d8ae6): c++/src/objtools/format/sam_formatter.cpp:132-142, 179-210
/// The names that NCBI's SAM formatter writes for the two Seq-ids of each Seq-align, as the
/// object's scope found them record by record ([`SubjectScope::sam_rows`]).
#[derive(Default)]
struct SamNames {
    /// The names, by their number in the object's table (`SubjectScope::ids`).
    ids: FxHashMap<u32, ParsedSeqId>,
    /// By Seq-align of the object, the numbers of its two names, the query's first
    /// ([`SamNames::UNDECIDED`]: none). It ends before the result set in which a read throws.
    rows: Vec<[u32; 2]>,
}

impl SamNames {
    /// The number of a name that the input alone does not decide ([`SubjectScope::sam_name`]).
    const UNDECIDED: u32 = u32::MAX;
}

/// The Seq-ids of each Seq-align that a format's rows look up, in order ([`PrefetchAligns`]).
#[derive(Clone, Copy)]
pub(super) enum RowIds<'s> {
    /// The query's, then the subject's (the XML, XML2 and JSON reports;
    /// [`SubjectScope::hit_rows`]).
    QuerySubject,
    /// The tabular rows' ([`RowLookups`], which the rows' reads follow too, `PrePass::row`).
    Fields(RowLookups<'s>),
    // NCBI reference (598d8ae6): c++/src/objtools/format/sam_formatter.cpp:181, 210
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/sam.cpp:48, 54-65, 90-93
    /// The names of the reference and of the target (SAM), not the Seq-align's own ids
    /// ([`SubjectScope::sam_rows`]), of each record in the report's order
    /// (`sam_archive::record_order`: the default mode's sort): the query is the reference, or
    /// with `SR` (`subject_reference`) the subject.
    RefTarget { subject_reference: bool },
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:874-900
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/taxFormat.cpp:979-1034
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/taxFormat.cpp:1050-1056
    /// The subject's alone, of every Seq-align of the result set (the organism report,
    /// `x_InitTaxInfoMap`, which no `PruneSeqalign` precedes): a subject id that
    /// `CSeq_id::Match`es the previous id is not looked up (line RG-F3 item WKF-L3, design check
    /// C5: cells `Qx_18`, `Q4_18`). NCBI sets that id only where the HSP's whole step ends
    /// ([`TaxSteps`]); of a Bioseq without definition lines of its own and without names for
    /// taxid 0, the normal case, it never does, and every subject id is looked up (cells `Oc1_n`,
    /// `Oc3_n` of WKFL3-16h).
    TaxSubjects(&'s TaxSteps),
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1517-1560
    /// The pairwise and query-anchored reports (`PrintOneResultSet`; design check C7), of the
    /// Seq-aligns in the order that the report reads them (`order`: the sort of `-sorthits` and
    /// `-sorthsps`): the description table's (`descriptions`, `-num_descriptions`; 0 under
    /// matrix-only scoring, `m_DisableKAStats`), then the alignment display's query and subject
    /// of each Seq-align of the first `alignments` subjects (`-num_alignments`;
    /// [`SubjectScope::pairwise_rows`]).
    Pairwise {
        descriptions: usize,
        alignments: usize,
        order: super::pairwise::ReportOrder,
        /// Whether the report is a query-anchored one (`-outfmt 1` to `4`).
        anchored: bool,
    },
}

impl RowIds<'_> {
    /// How the report of these rows joins Seq-aligns into hits.
    fn hit_joins(self) -> HitJoins {
        match self {
            RowIds::Pairwise {
                order, anchored, ..
            } => HitJoins::Following {
                sorted: order.sort.sorts() || anchored,
            },
            RowIds::TaxSubjects(_) => HitJoins::Any,
            _ => HitJoins::None,
        }
    }

    /// Whether the rows are the segments of each Seq-align: the tabular rows of an ungapped search
    /// ([`RowLookups`]). The other formats' lookups of a Seq-align's segments would look its own
    /// Seq-ids up again, which changes nothing.
    fn split(self) -> bool {
        matches!(self, RowIds::Fields(lookups) if lookups.ungapped)
    }

    /// The lookups of the Seq-ids of `align` that the rows make, in order, each by `look` of the
    /// row (0: query, 1: subject) and its Seq-id, which returns whether it found a Bioseq: the
    /// tabular rows' [`RowLookups::walk`], the others' the same rows of every Seq-align; `false`
    /// where a read throws (the lookups end there).
    fn walk(
        self,
        align: &ReadAlign<'_>,
        mut look: impl FnMut(usize, &ParsedSeqId) -> bool,
    ) -> bool {
        let rows = match self {
            RowIds::Fields(lookups) => return lookups.walk(align, look),
            RowIds::Pairwise { .. } => [Some(0), Some(1)],
            RowIds::TaxSubjects(_) => [Some(1), None],
            RowIds::QuerySubject => unreachable!("the hits' lookups (`hit_rows`)"),
            RowIds::RefTarget { .. } => unreachable!("the names' lookups (`sam_rows`)"),
        };
        for row in rows.into_iter().flatten() {
            let Ok(id) = align.seq_id(row) else {
                return false;
            };
            look(row, id);
        }
        true
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:749-1096
// NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnvec.cpp:86-130
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:791-792
/// The one owner of the tabular rows (`-outfmt 6`, `7`, `10`, `20`) of a field list and of the
/// Seq-ids that each row looks up in NCBI's scope, in `CBlastTabularInfo::SetFields`' order; the
/// object's replay makes them ([`Self::walk`], `SubjectScope::rows_of`), and the rows' reads
/// follow the same rows and fields (`print_object`, `PrePass::row`), so each row reads the answer
/// of its own lookups, which the scope keeps. The rows of an ungapped search are its Seq-aligns'
/// segments (`ungapped`, `PrepareBlastUngappedSeqalign`, before `PruneSeqalign`, which keeps the
/// same subjects), each with its own query coverage. A row looks up:
/// 1. the query block's lookup of the query id (`query`: `qseqid`, `qgi`, `qacc`, `qaccver`,
///    `qcovhsp`, `TabularSpec::reads_query`), then the subject block's of the subject id
///    (`subject`, `TabularSpec::reads_subject_bioseq`); a block whose lookup finds no Bioseq,
///    or whose query coverage throws (`RowPlan::leaves`), ends the row at its `catch`
///    (`bioseqs_found` false) after both blocks;
/// 2. in the counts' block (`TabularSpec::opens_counts`, by the Seq-align's identities with
///    `nident` alone), `GetWholeAlnSeqString`'s lookups of the query id, then the subject id
///    (`letters`, `reads_letters`: `qseq`, `sseq`, `positive`, `ppos`, `btop`, and `nident`,
///    `mismatch` and `pident` but under BLASTN's `SetNoFetch`; `CAlnVec::GetBioseqHandle`
///    throws where it finds no Bioseq, and the object ends there);
/// 3. in that block of a Std-seg (`kTranslated`), `GetFrame`'s lookup of the query id
///    (`frames[0]`: `qframe`, `frames`), then the subject id (`frames[1]`: `sframe`, `frames`).
///
/// A lookup that the scope kept before (the same handle) changes nothing. Line RG-F3 item
/// WKF-L3, review 7 M-1: a row of `pident` or `sseq` without the subject's id fields looks the
/// subject up at its own turn (cells `Rs_6p`, `Rs_6q`, `Pz_6sq0`, `Rn_6p`, `Rn_6q`, NCBI BLAST+
/// 2.17.0 rc 0, each twice).
#[derive(Clone, Copy)]
pub(super) struct RowLookups<'s> {
    spec: &'s TabularSpec,
    pub(super) query: bool,
    pub(super) subject: bool,
    pub(super) letters: bool,
    pub(super) frames: [bool; 2],
    pub(super) ungapped: bool,
}

impl<'s> RowLookups<'s> {
    /// The lookups of the rows of `spec` in a report of BLASTN (`blastn`, `SetNoFetch`) or not,
    /// of an ungapped search (`ungapped`) or not.
    pub(super) fn of(spec: &'s TabularSpec, blastn: bool, ungapped: bool) -> Self {
        RowLookups {
            spec,
            query: spec.reads_query(),
            subject: spec.reads_subject_bioseq(),
            letters: reads_letters(spec, blastn),
            frames: [
                spec.has_any(&[TabularField::QueryFrame, TabularField::Frames]),
                spec.has_any(&[TabularField::SubjectFrame, TabularField::Frames]),
            ],
            ungapped,
        }
    }

    /// The lookups of the row of `align` in order, each made by `look` of the row (0: query, 1:
    /// subject) and its Seq-id, which returns whether it found a Bioseq; `false` where a read of
    /// the row throws before or at a lookup, and the object ends there (`PrePass::row`): its
    /// scores, a Seq-id, a letters' lookup that finds no Bioseq, a frame's of a row on the minus
    /// strand (`GetFrame` reads the length of the null handle). The reads that the counts' block
    /// makes between the lookups (the Dense-seg, the letters, the translation) end the object at
    /// the row's reads, after which nothing reads the scope.
    pub(super) fn walk(
        &self,
        align: &ReadAlign<'_>,
        mut look: impl FnMut(usize, &ParsedSeqId) -> bool,
    ) -> bool {
        let Ok(scores) = row_scores(align, self.spec) else {
            return false;
        };
        let mut found = true;
        for (row, block) in [(0, self.query), (1, self.subject)] {
            if block {
                let Ok(id) = align.seq_id(row) else {
                    return false;
                };
                found &= look(row, id) && (row == 1 || !query_coverage_catches(align));
            }
        }
        let identities = usize::try_from(scores.num_ident()).unwrap_or(0);
        if !found || !self.spec.opens_counts(&identities) {
            return true;
        }
        let translated = align.variant() == "std";
        // (row, looked up, whether no Bioseq throws): the letters', then the frames'.
        let lookups = [
            (0, self.letters, true),
            (1, self.letters, true),
            (0, translated && self.frames[0], false),
            (1, translated && self.frames[1], false),
        ];
        for (row, looks, letters) in lookups {
            if !looks {
                continue;
            }
            let Ok(id) = align.seq_id(row) else {
                return false;
            };
            if !look(row, id)
                && (letters || matches!(align.row_strand(row), Ok(Strand::Minus) | Err(_)))
            {
                return false;
            }
        }
        true
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/taxFormat.cpp:911-926, 1031-1035
/// Whether NCBI's organism report cannot make the title of the `-subject` or query Bioseq
/// `bioseq` that an HSP's lookup found (`x_FillTaxDispParams`: `GenerateDefline` throws, its
/// `HtmlDecode` cannot guess the encoding): the HSP is then not the previous id
/// ([`RowIds::TaxSubjects`]). The report's own title of it: [`bioseq_titles`] of flags 0, whose
/// `Err` the report makes `tax_report::TaxTitle::Throws`; a Bioseq whose titles LOSAT does not
/// make throws nothing here (the report refuses a protein's).
fn tax_title_throws(bioseq: Bioseq<'_>) -> bool {
    let ids: Vec<ParsedSeqId> = bioseq.ids().cloned().collect();
    bioseq_titles(bioseq, &ids).is_ok_and(|titles| titles.title(false).is_err())
}

/// A Bioseq of the request and its definition lines, where it has some of its own
/// (`ScopeBioseqs::deflines_field`).
type LinedBioseq<'r> = (Bioseq<'r>, Option<DeflinesField<'r>>);

// NCBI reference (598d8ae6): c++/src/objtools/align_format/taxFormat.cpp:932-976, 996-1034
// NCBI reference (598d8ae6): c++/src/objtools/align_format/taxFormat.cpp:1050-1056
/// What the organism report's step of an HSP asks besides the HSP's Bioseq and list
/// ([`Self::ends`]).
pub(super) struct TaxSteps {
    /// The taxonomy database of `-subject` sequences (`None`: no `taxdb.bti` on the search path,
    /// or a run with a database, whose lookups are not replayed): it names no taxid.
    taxdb: Option<SubjectTaxdb>,
    /// Whether the database names each taxid asked so far.
    named: RefCell<FxHashMap<i32, bool>>,
    /// Whether the report reads each segment of a Seq-align as one (an ungapped search,
    /// `PrepareBlastUngappedSeqalign`): a piece has no `ext`, so no list of it.
    ungapped: bool,
}

impl TaxSteps {
    /// The steps of a report of the taxonomy database `taxdb` over a search that is ungapped
    /// (`ungapped`) or not.
    pub(super) fn new(taxdb: Option<SubjectTaxdb>, ungapped: bool) -> Self {
        TaxSteps {
            taxdb,
            named: RefCell::default(),
            ungapped,
        }
    }

    /// The steps of a gapped search's report whose taxonomy database names `taxids` alone.
    #[cfg(test)]
    pub(super) fn of_names(taxids: &[i32]) -> Self {
        TaxSteps {
            named: RefCell::new(taxids.iter().map(|&taxid| (taxid, true)).collect()),
            ..Self::new(None, false)
        }
    }

    /// Whether `GetTaxInfo` of `taxid` finds names (it throws otherwise).
    fn names(&self, taxid: i32) -> bool {
        *(self.named.borrow_mut().entry(taxid))
            .or_insert_with(|| (self.taxdb.as_ref()).is_some_and(|taxdb| taxdb.names(taxid)))
    }

    /// Whether NCBI's step of the HSP `align`, whose lookup found the request Bioseq of `found`,
    /// with its definition lines (`ScopeBioseqs::deflines_field`; `None`: several Bioseqs, which
    /// the report refuses), ends without an exception, so that its subject
    /// id becomes `previousId`. The step walks the definition lines that the Bioseq carries
    /// (`ExtractBlastDefline`): each line needs a Seq-id, and a "use this seqid" list of the
    /// Seq-align that converts up to the string that names the line; a line that the list keeps
    /// needs a title that the report can make where it has none of its own
    /// ([`tax_title_throws`]) and names for its taxid (0 where it has none); a line that the list
    /// leaves out needs neither, so an HSP whose list keeps no line ends without a lookup, also
    /// without a taxonomy database. A Bioseq without lines, or with a set of none, is one of its
    /// generated title and taxid 0. Lines that NCBI's reader throws on end no step (the report
    /// refuses them, as those that LOSAT does not read: `BioseqRecords::of`). Line RG-F3, probe
    /// `m121` (NCBI BLAST+ 2.17.0 rc 0, each twice; `wkfl3_Oc1`'s Seq-aligns, the first
    /// Bioseq with lines): cells `Dh`, `Dt`, `Xh`, `Dn`, `De`, `Duh_l`, `Du_no` end where the
    /// database names the taxid shown, `Du`, `Dhu`, `Dhu_l`, `Dhs`, `Dbad`, `Xt` in no database.
    fn ends(&self, found: Option<LinedBioseq<'_>>, align: &ReadAlign<'_>) -> bool {
        let Some((bioseq, field)) = found else {
            return self.names(0);
        };
        let shown =
            |titled: bool, taxid: i32| self.names(taxid) && (titled || !tax_title_throws(bioseq));
        let lines = match field {
            None => return shown(false, 0),
            Some(field) => {
                match field.and_then(crate::writedb::deflines::decode_request_deflines) {
                    Ok(set) => set.deflines,
                    Err(_) => return false,
                }
            }
        };
        if lines.is_empty() {
            return shown(false, 0);
        }
        let Ok(list) = align.use_this_seq(ListReads::Scores) else {
            return false;
        };
        lines.iter().all(|line| {
            !line.ids.is_empty()
                && match crate::report::use_this_seq::shows(&list, line) {
                    Some(true) => shown(
                        line.title.as_deref().is_some_and(|title| !title.is_empty()),
                        line.taxid.unwrap_or(0),
                    ),
                    Some(false) => true,
                    None => false,
                }
        })
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/taxFormat.cpp:989-997, 1030-1035
/// The organism report's previous id (`previousId` of `x_InitTaxInfoMap`) with what its HSP
/// holds (`T`: the report's subject index, nothing for the scope's replay): the one rule of the
/// report's lookups (`organism::print_object`) and of the scope's replay of them
/// ([`SubjectScope::tax_rows`]). An HSP whose subject id `CSeq_id::Match`es it is skipped before
/// its lookup ([`Self::skipped`]); NCBI sets it only where an HSP's whole step ends
/// ([`Self::step_ended`], [`TaxSteps::ends`]). Cells `Qx_18`, `Q4_18`, `Oc1_t`, `Oc1_n`, `Oc3_n`,
/// `Ob2_t`, `Ob5_t`, `Ox1_t`, `Ox1_n`, `Oy1_t` of line RG-F3 item WKF-L3.
pub(super) struct PreviousTaxId<'t, 'a, T> {
    steps: &'t TaxSteps,
    previous: Option<(&'a ParsedSeqId, T)>,
}

impl<'t, 'a, T: Copy> PreviousTaxId<'t, 'a, T> {
    /// No previous id yet, in a report whose steps are `steps`.
    pub(super) fn new(steps: &'t TaxSteps) -> Self {
        PreviousTaxId {
            steps,
            previous: None,
        }
    }

    /// What the previous id's HSP holds.
    pub(super) fn held(&self) -> Option<T> {
        self.previous.map(|(_, held)| held)
    }

    /// What the previous id's HSP holds where the subject id `id` matches it: the HSP is then
    /// skipped before its lookup, and is that one's subject.
    pub(super) fn skipped(&self, id: &ParsedSeqId) -> Option<T> {
        let (before, held) = self.previous?;
        (compare(id, before) == Sic::Yes).then_some(held)
    }

    /// The step of the HSP `align` of the subject id `id` (not skipped, holding `held`), whose
    /// lookup found `found` (`None`: no Bioseq; `Some(None)`: several, which the report refuses):
    /// `id` becomes the previous id where the step ends ([`TaxSteps::ends`]).
    pub(super) fn step_ended(
        &mut self,
        id: &'a ParsedSeqId,
        held: T,
        found: Option<Option<LinedBioseq<'_>>>,
        align: &ReadAlign<'_>,
    ) {
        if found.is_some_and(|found| self.steps.ends(found, align)) {
            self.previous = Some((id, held));
        }
    }
}

impl SubjectScope {
    /// The scope of the `-subject` Bioseqs `subjects` before any lookup, in a request whose query
    /// locations are `locations`, whose handles' records have the ranks `ranks` from the start
    /// (`LoaderRun::object_ranks`: `None` in the run's first object, whose first walk makes them),
    /// with the object's table `ids`.
    fn new(
        ranks: Option<Arc<HandleRanks>>,
        subjects: &[Bioseq<'_>],
        locations: &[&ParsedSeqId],
        mut ids: Handles,
    ) -> Self {
        let index = scope_index(subjects, |id| ids.entry(id).own);
        let trees = index.only_name_trees();
        let handles = (trees != 0).then(|| {
            let mut held = UnpackedAccessions::in_trees(
                trees,
                subjects
                    .iter()
                    .flat_map(|b| b.ids())
                    .filter_map(unpacked_accession),
            );
            held.add_ids(locations.iter().copied());
            held
        });
        Self::with_handles(ranks, (index, ids), subjects.len(), handles)
    }

    /// [`Self::new`] of `count` `-subject` Bioseqs whose data source is `index` ([`scope_index`]),
    /// with the object's table `ids` ([`Handles`])
    /// and whose handles' unpacked accessions at the start are `handles` (of a run of query
    /// Bioseqs `ScopeBioseqs::handles`: also of the query Bioseqs' ids and the earlier objects'
    /// loads; `None` where no data source holds a name alone).
    fn with_handles(
        ranks: Option<Arc<HandleRanks>>,
        (index, ids): (ScopeIndex, Handles),
        count: usize,
        handles: Option<UnpackedAccessions>,
    ) -> Self {
        SubjectScope {
            index,
            before: ScopeIndex::default(),
            found: vec![false; count],
            ids,
            states: Vec::new(),
            readded: false,
            tied: TiedSubjects::default(),
            turn: 0,
            titled: Vec::new(),
            by_accession: None,
            risk: None,
            several: false,
            shared: false,
            handles,
            ranks: ranks.map_or_else(std::sync::OnceLock::new, std::sync::OnceLock::from),
            headers: Vec::new(),
            sam_names: SamNames::default(),
            shows_other: false,
        }
    }

    // NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:482-487
    // NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:1115-1126, 2117-2157
    /// The scope of an XML2/JSON object 2..N, before whose lookups NCBI adds the `-subject`
    /// Bioseqs again to the document's one scope as a copy of their own (`s_InitializeSubject`,
    /// `AddScope`): a handle that a lookup before resolved keeps its answer (`kept`, also of an
    /// earlier object), and any other Seq-id that the data source holds finds two copies
    /// ([`SubjectMiss::Conflict`], [`Self::unresolved`]); of query Bioseqs or of query
    /// locations. Line RG-F3 item WKF-L3, cells `Fa` to `Fh` of WKFL3-16a and `LFb` to `LFe` and
    /// `LFm` of WKFL3-16f (NCBI BLAST+ 2.17.0, rc 0, each twice).
    fn seed(&mut self, kept: &KeptAnswers) {
        self.readded = true;
        for (key, answer) in &kept.answers {
            // A query Bioseq's handle: the query data source answers it (`QueryBinds`).
            let KeptAnswer::Subjects(answer) = answer else {
                continue;
            };
            let at = self.ids.number_of_key(key);
            self.state_mut(at).resolved = Some((answer.clone(), 0));
        }
    }

    /// The state of the handle `handle`, if a lookup made one.
    fn state(&self, handle: Option<u32>) -> Option<&HandleState> {
        self.states.get(handle? as usize)
    }

    /// The state of the handle `handle`, made with those of the handles before it.
    fn state_mut(&mut self, handle: u32) -> &mut HandleState {
        let at = handle as usize;
        if at >= self.states.len() {
            self.states.resize_with(at + 1, HandleState::default);
        }
        &mut self.states[at]
    }

    /// The answer kept for each handle, with the handle's [`ScopeHandle`] bytes.
    fn resolved(&self) -> impl Iterator<Item = (&[u8], &(ScopeAnswer, u32))> {
        (0..)
            .zip(&self.states)
            .filter_map(|(at, state)| Some((self.ids.handle_key(at), state.resolved.as_ref()?)))
    }

    /// The answer of the lookup of the `n`-th outfmt 7 header's subject ([`Self::replay`]).
    fn header(&self, n: usize) -> Option<&ScopeAnswer> {
        self.headers.get(n)
    }

    /// The unpacked accessions of the handles made so far.
    fn blockers(&self) -> NameBlockers<'_> {
        self.handles.as_ref().map_or(NameBlockers::Unknown, |held| {
            NameBlockers::Known(held, held.now())
        })
    }

    /// [`subject_finds`] of `id` (own keys `own`) among the Bioseqs found before (`before`), or
    /// by the data source, of the `-subject` Bioseqs of `held`, whose queries' records rank
    /// before theirs ([`request_ranks`], made here in the run's first object; a later object's
    /// are the scope's from the start, `ranks`).
    fn finds_in(
        &self,
        held: ScopeHeld<'_, '_>,
        before: bool,
        own: &OwnKeys,
        id: &ParsedSeqId,
        blockers: NameBlockers<'_>,
    ) -> ScopeAnswer {
        let ranks = || -> &HandleRanks {
            self.ranks.get_or_init(|| {
                Arc::new(request_ranks(request_bioseqs(held.queries), held.subjects))
            })
        };
        let (index, among) = if before {
            (&self.before, Some(self.found.as_slice()))
        } else {
            (&self.index, None)
        };
        let subjects = (held.subjects, self.tied);
        subject_finds(index, among, subjects, own, id, blockers, ranks)
    }

    /// The lookup of `id` without the answer kept: among the Bioseqs found before (one that
    /// holds the Seq-id itself, the first added, else the walk of the handles that it matches
    /// weakly), and only where they give none, by the data source.
    fn unkept(
        &self,
        held: ScopeHeld<'_, '_>,
        own: &OwnKeys,
        id: &ParsedSeqId,
        blockers: NameBlockers<'_>,
    ) -> ScopeAnswer {
        match self.finds_in(held, true, own, id, blockers)? {
            None => self.finds_in(held, false, own, id, blockers),
            some => Ok(some),
        }
    }

    /// Keeps `answer` for the handle `handle` and notes the Bioseq that it binds as found
    /// before (the first added of an [`SubjectMiss::UntitledTie`]). Several (a walk that NCBI orders by
    /// memory addresses) adds none: what NCBI's later lookups find past it does not follow from
    /// the input alone. A tie is kept with its untitled holders, so that a row's reader of the
    /// handle notes them as the lookup of a row does (`ScopeBioseqs::row_subjects_holding`; line
    /// RG-F3 item WKF-L3, design check C6); the binding itself notes none, at the prefetch, at a
    /// location or at a row of the replay, where NCBI can warn as it makes such a holder's title
    /// (not followed: noting there would refuse runs that the build before wrote, D88-3).
    fn keep(&mut self, subjects: &[Bioseq<'_>], handle: Option<u32>, answer: &ScopeAnswer) {
        if let Ok(Some(Finds::One(at))) | Err(SubjectMiss::UntitledTie { first: at, .. }) = answer {
            self.found_now(subjects, *at);
        }
        if let Some(at) = handle {
            self.state_mut(at).resolved = Some((answer.clone(), self.turn));
        }
    }

    /// Notes that the report makes the title of the Bioseq `source` of the request; of an
    /// [`untitled`] one with definition lines of its own only where it does so for each (`lines`).
    fn made_title(
        &mut self,
        held: ScopeHeld<'_, '_>,
        (bioseq, source): (Bioseq<'_>, &SubjectSource),
        lines: bool,
    ) {
        let place = match *source {
            SubjectSource::Bioseq(at) => at,
            SubjectSource::Query(at) => held.subjects.len() + at,
            _ => return,
        };
        if self.titled.len() <= place {
            self.titled.resize(place + 1, false);
        }
        if !self.titled[place] {
            self.titled[place] =
                lines || !untitled(bioseq) || held.deflines_field(source).is_none();
            if self.shared && self.titled[place] && place < held.subjects.len() {
                self.bind_titled(held, (bioseq, place));
            }
        }
    }

    // NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:2505-2524, 3138-3205
    /// Notes the `-subject` Bioseq `bioseq` at `place`, whose title the report makes now, for each
    /// of its handles that nothing bound before, where it is [`untitled`]: `GetSynonyms` binds them
    /// all in XML2/JSON's one scope, so that a later object, before which NCBI adds the
    /// `-subject` Bioseqs again, still finds the Bioseq by an id that no lookup asked. Line
    /// RG-F3 item WKF-L3, cells `c2t_31_26` and `e137_1` (NCBI BLAST+ 2.17.0 rc 0, each twice).
    ///
    /// Besides its own handles: of an accession with a version, the form without name and release,
    /// which `GetSynonyms` makes; and each handle of a `-subject` Bioseq that one of its ids matches
    /// in reverse (`reverse_matches_text`). A handle that only a Seq-align not looked up yet names
    /// is not made then (cells `r21_wk4` and `r21_wb4`). One that a query Bioseq finds is left as
    /// it is: the report's header can have looked it up before.
    fn bind_titled(&mut self, held: ScopeHeld<'_, '_>, (bioseq, place): (Bioseq<'_>, usize)) {
        if !untitled(bioseq) {
            return;
        }
        for id in bioseq.ids() {
            self.note_titled(None, id, place);
            let Some(text) = id.textseq() else {
                continue;
            };
            if is_acc_ver(id) && (text.name.is_some() || text.release.is_some()) {
                let mut bare = id.clone();
                if let Some(text) = bare.textseq_mut() {
                    (text.name, text.release) = (None, None);
                }
                self.note_titled(Some(held), &bare, place);
            }
            let Some(accession) = text.accession.as_ref() else {
                continue;
            };
            let holders = (self.by_accession)
                .get_or_insert_with(|| {
                    let mut places: FxHashMap<Vec<u8>, Vec<usize>> = FxHashMap::default();
                    for (at, subject) in held.subjects.iter().enumerate() {
                        for text in subject.ids().filter_map(ParsedSeqId::textseq) {
                            if let Some(accession) = &text.accession {
                                (places.entry(accession.to_ascii_lowercase()).or_default())
                                    .push(at);
                            }
                        }
                    }
                    places
                })
                .get(&accession.to_ascii_lowercase())
                .cloned()
                .unwrap_or_default();
            for other in holders.iter().flat_map(|&at| held.subjects[at].ids()) {
                let matched = self.ids.entry(other).handle.is_some_and(|handle| {
                    // The key of another id than a local one: `1`, then `mask_handle_key_into`'s.
                    let key = self.ids.handle_key(handle).strip_prefix(&[1]);
                    (key.and_then(text_handle_of_key))
                        .is_some_and(|text| reverse_matches_text(id, &text))
                });
                if matched {
                    self.note_titled(Some(held), other, place);
                }
            }
        }
    }

    // NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:1788-1800, 3134-3155
    /// Notes the `-subject` Bioseq at `place`, whose title is made now, for the handle of `id` that
    /// no lookup of the object answered before, a conflict too (`x_InitBioseq_Info`); with
    /// `queries`, not for one that a query Bioseq finds.
    fn note_titled(&mut self, queries: Option<ScopeHeld<'_, '_>>, id: &ParsedSeqId, place: usize) {
        let entry = self.ids.entry(id);
        let Some(handle) = entry.handle else {
            return;
        };
        let holds = queries.and_then(|held| held.queries_hold);
        if self.state(Some(handle)).is_some_and(HandleState::is_bound)
            || holds.is_some_and(|holds| holds(&entry, id, self.blockers()).is_some())
        {
            return;
        }
        let turn = self.turn;
        (self.state_mut(handle).titled).get_or_insert((place, turn));
    }

    /// Notes, after the lookups of the plan `plan`, whether the titles that the report makes can
    /// change what they find in NCBI's scope ([`Self::titles_bind`], [`Self::dates_mix`]), with
    /// the subject ids of the result sets (of the first `cut` subjects where `PruneSeqalign` ends
    /// a set), of which [`ScopeBioseqs::refused_binds`] then judges. SAM makes no title.
    fn note_risk(&mut self, held: ScopeHeld<'_, '_>, plan: &PrefetchAligns<'_, '_>) {
        let whole = match plan.rows {
            RowIds::RefTarget { .. } => return,
            RowIds::Pairwise { .. } | RowIds::TaxSubjects(_) => true,
            RowIds::QuerySubject | RowIds::Fields(_) => false,
        };
        let why = self.risk_of((held.subjects, held.queries));
        if why.is_none() && !self.several {
            return;
        }
        let mut hits = Vec::with_capacity(plan.sets.len());
        for set in plan.sets {
            let set = &plan.alignments[set.clone()];
            let pruned = || super::archive::prune_seqalign_len(set, plan.cut, |_, _| {});
            let kept = if whole { Ok(set.len()) } else { pruned() };
            let mut ids: Vec<ParsedSeqId> = Vec::new();
            for align in iter_set(&set[..kept.unwrap_or(set.len())], false) {
                let Ok(id) = align.seq_id(1) else {
                    break;
                };
                if ids.last() != Some(id) {
                    ids.push(id.clone());
                }
            }
            hits.push(ids);
        }
        self.risk = Some(TitleRisk {
            why,
            hits,
            joins: plan.rows.hit_joins(),
        });
    }

    /// Gives up the order of the object's lookups where its titles can change what they find
    /// (`risk`): each handle that the prefetch did not bind then gives the Bioseq that the Seq-id
    /// names by the data sources alone, of the query Bioseqs, the Bioseqs of the query locations
    /// `locations`, then the others ([`ScopeBioseqs::holders_alike`], which refuses several
    /// alike), a description line its own Bioseq. Returns the locations' answers. Line RG-F3 item
    /// WKF-L3, review 20 H-3: cells `r20_d1` and `c2t_31_26` (NCBI BLAST+ 2.17.0 rc 0, each twice).
    fn answer_by_ids(
        &mut self,
        held: ScopeHeld<'_, '_>,
        plan: &PrefetchAligns<'_, '_>,
        locations: &[&ParsedSeqId],
    ) -> Vec<ScopeAnswer> {
        let mut bound: FxHashMap<u32, u32> = FxHashMap::default();
        for (handle, state) in (0u32..).zip(&mut self.states) {
            let taken = state.resolved.take_if(|(_, turn)| *turn > 0);
            if let Some((_, turn)) = taken.filter(|(answer, _)| KeptAnswers::keeps(answer)) {
                bound.insert(handle, turn);
            }
            if let Some((at, turn)) = state.titled.filter(|_| self.readded) {
                (state.resolved).get_or_insert_with(|| (Ok(Some(Finds::One(at))), turn));
            }
        }
        drop(std::mem::take(&mut self.before));
        self.found.fill(false);
        self.shows_other = false;
        let mut answers = Vec::with_capacity(locations.len());
        for id in locations {
            let entry = self.ids.entry(id);
            let state = self.state(entry.handle);
            answers.push(if state.is_some_and(|state| state.queries.is_some()) {
                Ok(None)
            } else {
                self.lookup(held, &entry, id, self.blockers())
            });
        }
        for (at, (id, answer)) in locations.iter().zip(&answers).enumerate() {
            let handle = self.ids.entry(id).handle;
            let is_bound = self.state(handle).is_some_and(HandleState::is_bound);
            // A hit of an earlier result set can have bound the handle.
            let earlier = handle.and_then(|handle| bound.get(&handle).copied());
            self.turn = u32::try_from(at)
                .map_or(u32::MAX, |at| at.saturating_add(1))
                .min(earlier.unwrap_or(u32::MAX));
            self.keep(held.subjects, handle.filter(|_| !is_bound), answer);
        }
        // A handle looked up at turn `t` finds, of the Bioseqs that the first `t` locations found,
        // those that hold it, of several the first added (cells `c2t_l31_19`, `r21_frab1` and
        // `r21_Grabc1`, NCBI BLAST+ 2.17.0 rc 0).
        let mut holders: FxHashMap<u32, Vec<(usize, usize)>> = FxHashMap::default();
        for (set, answer) in answers.iter().enumerate() {
            let (Ok(Some(Finds::One(at))) | Err(SubjectMiss::UntitledTie { first: at, .. })) =
                answer
            else {
                continue;
            };
            for id in held.subjects[*at].ids() {
                let handle = self.ids.entry(id).handle;
                let is_bound = self.state(handle).is_some_and(HandleState::is_bound);
                if let Some(handle) =
                    handle.filter(|handle| !is_bound && bound.contains_key(handle))
                {
                    holders.entry(handle).or_default().push((set, *at));
                }
            }
        }
        for (handle, holders) in holders {
            let turn = bound[&handle];
            let (now, later): (Vec<_>, Vec<_>) = holders
                .into_iter()
                .partition(|&(set, _)| set < turn as usize);
            let mut now: Vec<usize> = now.into_iter().map(|(_, at)| at).collect();
            now.sort_unstable();
            now.dedup();
            let Some((&first, others)) = now.split_first() else {
                continue;
            };
            let mut answer = first_added(held.subjects, first, others.iter().copied(), self.tied);
            // NCBI warns where it makes the title of a later untitled holder.
            let value = |at: usize| held.subjects[at].value().value;
            let untitled_later = (later.iter().map(|&(_, at)| at))
                .filter(|&at| value(at) != value(first) && held.subjects[at].title().is_none());
            let mut untitled: Vec<usize> = untitled_later.collect();
            if !untitled.is_empty() && !matches!(answer, Ok(Some(Finds::Several))) {
                if let Err(SubjectMiss::UntitledTie { untitled: ties, .. }) = &answer {
                    untitled.extend(ties);
                }
                untitled.sort_unstable();
                untitled.dedup();
                answer = Err(SubjectMiss::UntitledTie { first, untitled });
            }
            self.state_mut(handle).resolved = Some((answer, turn));
        }
        // The handles that the lookups bound stay bound for the later objects, to that Bioseq.
        let hits = self.risk.as_ref().filter(|_| self.shared && !self.readded);
        let rebound: Vec<_> = (hits.iter().flat_map(|risk| risk.hits.iter().flatten()))
            .filter_map(|id| {
                let entry = self.id_entry(id);
                let handle = entry.handle?;
                let turn = bound.remove(&handle)?;
                let free = !self.state(entry.handle).is_some_and(HandleState::is_bound);
                free.then(|| {
                    (
                        handle,
                        (self.lookup(held, &entry, id, self.blockers()), turn),
                    )
                })
            })
            .collect();
        for (handle, answer) in rebound {
            self.state_mut(handle).resolved = Some(answer);
        }
        let mut headers = std::mem::take(&mut self.headers);
        let mut index = plan.headers;
        for answer in &mut headers {
            let subject = (index.as_mut()).and_then(|at| next_header_subject(at, self.found.len()));
            if let Some(id) = subject.and_then(|at| held.subjects[at].best_id()) {
                *answer = self.lookup(held, &self.id_entry(id), id, self.blockers());
            }
        }
        self.headers = headers;
        answers
    }

    /// LOSAT's words for what the titles made can change; `None` where they change nothing.
    fn risk_of(&self, bioseqs: (&[Bioseq<'_>], &[QueryEntry<'_>])) -> Option<&'static str> {
        if self.titles_bind(bioseqs) {
            return Some(UNTITLED_BINDS);
        }
        self.dates_mix(bioseqs).then_some(PDB_DATED)
    }

    /// Each handle that the object looks up, with the place of the Bioseq that it gives: those
    /// bound, and the query Bioseqs' own ids (a report's header looks them up).
    fn asked<'s>(
        &'s self,
        (subjects, queries): (&'s [Bioseq<'_>], &'s [QueryEntry<'_>]),
    ) -> impl Iterator<Item = (Cow<'s, [u8]>, usize)> + 's {
        let bound = (0u32..)
            .zip(&self.states)
            .filter_map(move |(handle, state)| {
                let place = place_of(&state.answer()?, subjects.len())?;
                Some((Cow::Borrowed(self.ids.handle_key(handle)), place))
            });
        let heads = queries.iter().enumerate().flat_map(move |(at, query)| {
            (query.seq_ids().into_iter().flatten())
                .filter(|_| query.request_bioseq)
                .filter_map(ScopeHandle::of)
                .map(move |key| (Cow::Owned(key.0), subjects.len() + at))
        });
        bound.chain(heads)
    }

    // NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:1788-1800, 3138-3205
    // NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:2505-2524
    /// Whether a title that the report makes of a Bioseq of the request without one ([`untitled`])
    /// can change what a lookup of the object finds: NCBI makes it through `GetSynonyms`, which
    /// binds to that Bioseq every handle not bound before that is one of its ids' or that one of
    /// them matches in reverse (`reverse_matches_text`). In any order: a handle that the object
    /// looks up and that gives another Bioseq. Line RG-F3 item WKF-L3, review 18 H-2: cells
    /// `r18_z2` and `r18_z5` (NCBI BLAST+ 2.17.0 rc 0, each twice).
    fn titles_bind(&self, (subjects, queries): (&[Bioseq<'_>], &[QueryEntry<'_>])) -> bool {
        let mut own: FxHashMap<ScopeHandle, Vec<usize>> = FxHashMap::default();
        let mut by_accession: FxHashMap<Vec<u8>, Vec<_>> = FxHashMap::default();
        for place in (0..self.titled.len()).filter(|&place| self.titled[place]) {
            let bioseq = match subjects.get(place) {
                Some(subject) => Some(*subject),
                None => queries[place - subjects.len()].bioseq(),
            };
            for id in (bioseq.filter(|&bioseq| untitled(bioseq)).iter()).flat_map(|b| b.ids()) {
                if let Some(handle) = ScopeHandle::of(id) {
                    own.entry(handle).or_default().push(place);
                }
                if let Some(accession) = id.textseq().and_then(|text| text.accession.as_ref()) {
                    (by_accession.entry(accession.to_ascii_lowercase()))
                        .or_default()
                        .push((id, place));
                }
            }
        }
        if own.is_empty() {
            return false;
        }
        self.asked((subjects, queries)).any(|(key, given)| {
            // The key of another id than a local one: `1`, then `mask_handle_key_into`'s.
            let text = key.strip_prefix(&[1]).and_then(text_handle_of_key);
            let matched = text.iter().flat_map(|text| {
                (by_accession.get(text.accession).into_iter().flatten())
                    .filter(|(id, _)| reverse_matches_text(id, text))
                    .map(|&(_, place)| place)
            });
            let held = own.get(&*key).into_iter().flatten().copied();
            matched.chain(held).any(|place| place != given)
        })
    }

    // NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_tree.cpp:3552-3572
    // NCBI reference (598d8ae6): c++/src/objmgr/scope_info.cpp:865-882
    /// Whether the object looks up a PDB id without a release date that a Bioseq of the request
    /// holds and another one holds with a date: `FindMatch` leaves the date out, so NCBI's scope can
    /// give either. Line RG-F3 item WKF-L3: cells `c2t_21_41`, `c2t_1_47`, `c2t_21_37` and
    /// `c2t_22_77` (NCBI BLAST+ 2.17.0 rc 0, each twice).
    fn dates_mix(&self, (subjects, queries): (&[Bioseq<'_>], &[QueryEntry<'_>])) -> bool {
        // The handles without the date, each with the place of a Bioseq that holds one with it
        // (`true`) or without (LOSAT's handle of a date that packs is that of the id without it,
        // `pdb_normalized`).
        let mut held: FxHashMap<ScopeHandle, Vec<(usize, bool)>> = FxHashMap::default();
        let bioseqs = (subjects.iter().map(|&bioseq| Some(bioseq)))
            .chain((queries.iter()).map(|query| query.bioseq().filter(|_| query.request_bioseq)));
        for (place, bioseq) in bioseqs.enumerate() {
            for id in bioseq.iter().flat_map(|bioseq| bioseq.ids()) {
                let ParsedSeqId::Pdb(pdb) = id else {
                    continue;
                };
                let mut note = |id: &ParsedSeqId, dated: bool| {
                    if let Some(handle) = ScopeHandle::of(id) {
                        held.entry(handle).or_default().push((place, dated));
                    }
                };
                if pdb.rel.is_none() {
                    note(id, false);
                } else {
                    matching_ids(id).iter().for_each(|id| note(id, true));
                }
            }
        }
        if !held.values().flatten().any(|&(_, dated)| dated) {
            return false;
        }
        self.asked((subjects, queries)).any(|(key, _)| {
            let holders = || held.get(&*key).into_iter().flatten();
            holders().any(|&(with, dated)| {
                dated && holders().any(|&(place, dated)| !dated && place != with)
            })
        })
    }

    // NCBI reference (598d8ae6): c++/src/objmgr/data_source.cpp:1439-1471
    // NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:2117-2157, 2935-2966
    /// The lookup of `id` that no answer kept answers: [`Self::unkept`]; after the `-subject`
    /// Bioseqs were added again ([`Self::readded`]), the data source's, where it holds `id` a
    /// [`SubjectMiss::Conflict`] (found before no longer counts: both copies hold it), several
    /// alike too: each copy's walk takes one of them (`x_GetSeqMatch`), the data source's one
    /// where the ranks of the first object's records order them ([`subject_finds`]), else the
    /// first added, whose length is sure where all of them have one (`by_address` otherwise).
    fn unresolved(
        &self,
        held: ScopeHeld<'_, '_>,
        own: &OwnKeys,
        id: &ParsedSeqId,
        blockers: NameBlockers<'_>,
    ) -> ScopeAnswer {
        if !self.readded {
            return self.unkept(held, own, id, blockers);
        }
        match self.finds_in(held, false, own, id, blockers) {
            Ok(Some(Finds::One(source))) | Err(SubjectMiss::UntitledTie { first: source, .. }) => {
                Err(SubjectMiss::Conflict {
                    source,
                    by_address: false,
                })
            }
            Ok(Some(Finds::Several)) => {
                let (holders, _) = walk_holders(held.subjects, |_| false, id, blockers)?;
                let length = |&(_, at): &(&ParsedSeqId, usize)| held.subjects[at].length();
                match holders.first() {
                    Some(first) => Err(SubjectMiss::Conflict {
                        source: first.1,
                        by_address: holders.iter().any(|holder| length(holder) != length(first)),
                    }),
                    None => Ok(Some(Finds::Several)),
                }
            }
            other => other,
        }
    }

    /// Notes the `-subject` Bioseq at `at` as found before.
    fn found_now(&mut self, subjects: &[Bioseq<'_>], at: usize) {
        if !self.found[at] {
            self.found[at] = true;
            for id in subjects[at].ids() {
                self.before.add(at, id);
            }
        }
    }

    // NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:1857-1880, 2195-2240
    // NCBI reference (598d8ae6): c++/src/objmgr/scope_info.cpp:865-882
    /// The one lookup of `id` (`GetBioseqHandle`): the answer kept for its handle; else, its
    /// handle made, `Err` with the query Bioseqs that the query data source, which the scope asks
    /// first, finds (`held.queries_hold`; no `-subject` Bioseq is bound), else the lookup among
    /// the Bioseqs found before, then by the data source ([`Self::unresolved`]), whose answer the
    /// scope keeps (the Bioseq found is then one found before).
    fn find_after_queries(
        &mut self,
        held: ScopeHeld<'_, '_>,
        id: &ParsedSeqId,
    ) -> std::result::Result<ScopeAnswer, Finds> {
        self.find_asked(held, (None, id))
    }

    /// [`Self::find_after_queries`] of the Seq-id `id` with the number of its entry in this
    /// scope's table, where the caller has it.
    fn find_asked(
        &mut self,
        held: ScopeHeld<'_, '_>,
        (number, id): Asked<'_>,
    ) -> std::result::Result<ScopeAnswer, Finds> {
        let entry = match number {
            Some(number) => {
                debug_assert_eq!(self.ids.find(id), Ok(number));
                self.ids.at(number)
            }
            None => self.ids.entry(id),
        };
        if let Some(answer) = (self.state(entry.handle)).and_then(HandleState::answer) {
            return answer;
        }
        self.find_unbound(held, entry, id)
    }

    /// [`Self::find_after_queries`] of `id`, whose entry `entry` has no handle bound before.
    fn find_unbound(
        &mut self,
        held: ScopeHeld<'_, '_>,
        entry: IdEntry,
        id: &ParsedSeqId,
    ) -> std::result::Result<ScopeAnswer, Finds> {
        if let Some(handles) = &mut self.handles {
            handles.add_ids([id]);
        }
        let titled = (self.state(entry.handle)).and_then(|state| state.titled);
        if let Some((at, _)) = titled.filter(|_| self.readded) {
            let answer = Ok(Some(Finds::One(at)));
            self.keep(held.subjects, entry.handle, &answer);
            return Ok(answer);
        }
        if let Some(queries) = self.queries_found(held, entry, id) {
            return Err(queries);
        }
        let answer = self.unresolved(held, &entry.own, id, self.blockers());
        self.keep(held.subjects, entry.handle, &answer);
        Ok(answer)
    }

    // NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:1857-1880, 2195-2240
    /// The query Bioseqs that the query data source, which the scope asks first, finds for `id`
    /// (its entry `entry`; `held.queries_hold`: of a run of query locations, the query Bioseqs of
    /// the XML2/JSON objects before), kept as the
    /// binding of its handle where it has one (`IdEntry::handle`): NCBI's scope binds
    /// a handle at its first resolution (`x_GetBioseq_Info` keeps the `CBioseq_ScopeInfo` found),
    /// so a later lookup of the handle reads the binding ([`Self::find_after_queries`]), as it
    /// reads a `-subject` Bioseq's (`HandleState::resolved`).
    fn queries_found(
        &mut self,
        held: ScopeHeld<'_, '_>,
        entry: IdEntry,
        id: &ParsedSeqId,
    ) -> Option<Finds> {
        let queries = (held.queries_hold).and_then(|holds| holds(&entry, id, self.blockers()))?;
        if let Some(at) = entry.handle {
            self.state_mut(at).queries = Some(queries);
        }
        Some(queries)
    }

    /// The `-subject` Bioseqs' answer of [`Self::find_after_queries`]: none where a query Bioseq
    /// answers ([`Self::queries_answer`]: in a run of query locations only one that an earlier
    /// XML2/JSON object added).
    fn find(&mut self, held: ScopeHeld<'_, '_>, id: &ParsedSeqId) -> ScopeAnswer {
        self.find_after_queries(held, id).unwrap_or(Ok(None))
    }

    /// Whether a query Bioseq, or several, answers the lookup of `id`
    /// ([`Self::find_after_queries`]), not the `-subject` Bioseqs.
    fn queries_answer(&mut self, held: ScopeHeld<'_, '_>, id: &ParsedSeqId) -> bool {
        self.find_after_queries(held, id).is_err()
    }

    // NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:3280-3369
    // NCBI reference (598d8ae6): c++/src/objmgr/scope_info.cpp:974-1000
    /// The prefetch's lookup of `id` (`GetBioseqHandles`): a handle resolved
    /// before keeps its answer; else the data source's, which the scope keeps (`GetBlobs` sets
    /// the match of the data source, whatever was found before). Returns whether no `-subject`
    /// Bioseq holds it.
    fn find_by_source(&mut self, held: ScopeHeld<'_, '_>, id: &ParsedSeqId) -> bool {
        let entry = self.ids.entry(id);
        if let Some((answer, _)) =
            (self.state(entry.handle)).and_then(|state| state.resolved.as_ref())
        {
            return matches!(answer, Ok(None));
        }
        let answer = self.finds_in(held, false, &entry.own, id, self.blockers());
        self.keep(held.subjects, entry.handle, &answer);
        matches!(answer, Ok(None))
    }

    /// What the scope gives a reader for `id` (its entry `entry`, [`Self::id_entry`]) after the object's lookups
    /// ([`Self::replay`]): the answer kept for its handle, else the lookup among the Bioseqs
    /// found before, then by the data source ([`Self::unresolved`]), with the handles' unpacked
    /// accessions `blockers`
    /// (not kept: a site that the replay does not make).
    fn lookup(
        &self,
        held: ScopeHeld<'_, '_>,
        entry: &IdEntry,
        id: &ParsedSeqId,
        blockers: NameBlockers<'_>,
    ) -> ScopeAnswer {
        match (self.state(entry.handle)).and_then(|state| state.resolved.as_ref()) {
            Some((answer, _)) => answer.clone(),
            None => self.unresolved(held, &entry.own, id, blockers),
        }
    }

    /// Whether the scope keeps an answer for the handle of the entry `entry` (`HandleState::resolved`: of the object's
    /// lookups, of an XML2/JSON object 2..N also an earlier object's, [`Self::seed`]), which its
    /// lookup gives before the query data source asks ([`Self::find_after_queries`]); the rows'
    /// readers take it first too (`ScopeBioseqs::queries_holding_own`).
    fn keeps(&self, entry: &IdEntry) -> bool {
        (self.state(entry.handle)).is_some_and(|state| state.resolved.is_some())
    }

    /// The entry of `id` in the object's table, which its readers take ([`Handles::read`]).
    fn id_entry(&self, id: &ParsedSeqId) -> IdEntry {
        self.ids.read(id)
    }

    // NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:659-698, 716-788
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:750-767, 811-812, 1479
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:778-838
    /// NCBI's lookups of the object in its order, in a format `format` whose Seq-aligns `plan`
    /// gives (`None`: `WriteArchive`'s, or a lookup again of an earlier object's locations: the
    /// locations alone), for the query locations `locations`; returns each location's answer.
    /// 1. The prefetch, where it runs: `s_ExtractSeqidsAndRanges` makes the handles of the
    ///    first subject id of each family that `CSeq_id::CompareOrdered` takes as one among
    ///    every Seq-align (cut rows too, [`family_firsts`]), and `GetBioseqHandles` resolves
    ///    them by the data source ([`Self::find_by_source`]); an id that none holds and that
    ///    NCBI's servers are asked for is refused ([`PREFETCH_ELSEWHERE`]). Where one of NCBI's
    ///    exceptions ends its reads, none (where LOSAT refuses them, `prefetch_object` refuses).
    /// 2. The rows of the result sets of an earlier object's held XML2/JSON report that the
    ///    object flushes (`plan.held`), whose `Hit`s NCBI makes at the flush.
    /// 3. For each result set in order: its query location's lookup where the format makes one
    ///    (`plan.locations`; SAM does not), then of each Seq-align of the first `plan.cut`
    ///    subjects (`PruneSeqalign`) the Seq-ids of the rows that the format looks up
    ///    (`plan.rows`; the organism report's [`RowIds::TaxSubjects`] and the pairwise reports'
    ///    two passes [`RowIds::Pairwise`] read the set their own way), up to a Seq-align whose
    ///    read throws. Where outfmt 7's header names a `-subject` Bioseq (`plan.headers`), the
    ///    lookup of its subject's best id comes after the location's and before the rows
    ///    (`x_CreateSubjectBioseq`, at the run's index, [`next_header_subject`]; design check
    ///    C4: cell `Ql_L7`), whose answer the header reads ([`Self::header`]). Without the
    ///    location lookups, each location's answer is the state's after them ([`Self::lookup`]).
    ///
    /// A run of query Bioseqs has no locations (`ScopeBioseqs::replay_subjects`): its result
    /// sets' lookups alone, where the query data source answers first (`held.queries_hold`,
    /// [`Self::find_after_queries`]; the prefetch resolves by the `-subject` Bioseqs' data source
    /// only the family firsts that no query Bioseq holds).
    fn replay(
        &mut self,
        held: ScopeHeld<'_, '_>,
        plan: Option<&ReplayPlan<'_, '_>>,
        locations: &[&ParsedSeqId],
        format: FormatsName,
    ) -> Result<Vec<ScopeAnswer>> {
        let Some((plan, read)) = plan else {
            return Ok((locations.iter()).map(|id| self.find(held, id)).collect());
        };
        self.replay_prefetch(held, (plan, *read), format)?;
        Ok(self.replay_rows(held, plan, locations))
    }

    /// The first step of [`Self::replay`], the lookups of the prefetch, which read its `read`:
    /// the one that can refuse.
    fn replay_prefetch(
        &mut self,
        held: ScopeHeld<'_, '_>,
        (plan, read): (&PrefetchAligns<'_, '_>, Option<&PrefetchRead<'_>>),
        format: FormatsName,
    ) -> Result<()> {
        if let Some(firsts) = read.and_then(PrefetchRead::firsts) {
            if let Some(handles) = &mut self.handles {
                handles.add_ids(firsts.iter().map(|&(_, id)| id));
            }
            // The object's Seq-ids: its subjects' families and its result sets' queries (in the
            // table already where its rows are numbered).
            if plan.numbered.is_none() {
                self.ids.reserve(firsts.len() + plan.sets.len());
            }
            for &(_, id) in firsts {
                // `GetBlobs` asks the data sources by priority: the query data source's ids are
                // not asked of the `-subject` Bioseqs' (and their handles are bound).
                let entry = self.ids.entry(id);
                let state = self.state(entry.handle);
                if state.is_some_and(|state| state.queries.is_some()) {
                    continue;
                }
                if self.queries_found(held, entry, id).is_some() {
                    continue;
                }
                // NCBI's servers are asked for an unheld id ([`PREFETCH_ELSEWHERE`]).
                if self.find_by_source(held, id) && !asks_no_server(id) {
                    return Err(refused_in(format, PREFETCH_ELSEWHERE));
                }
            }
        }
        Ok(())
    }

    /// The steps of [`Self::replay`] after the prefetch's.
    fn replay_rows(
        &mut self,
        held: ScopeHeld<'_, '_>,
        plan: &PrefetchAligns<'_, '_>,
        locations: &[&ParsedSeqId],
    ) -> Vec<ScopeAnswer> {
        let mut answers = Vec::with_capacity(locations.len());
        // The rows of a held report that the object's flush makes (`plan.held`), at the
        // prefetch's turn: no location of theirs is looked up again (`QueryScope::query_lookup`).
        let mut stopped = false;
        for (at, set) in plan.held.iter().enumerate() {
            if stopped {
                break;
            }
            let read = match plan.numbered {
                Some(numbered) => self.numbered_rows(held, numbered.held, at),
                None => self.rows_of(held, set, plan.rows, plan.cut),
            };
            stopped = !read;
        }
        let mut header = plan.headers;
        for at in 0..locations.len().max(plan.sets.len()) {
            // The lookups of the result set `at` (`KeptAnswers::keep_from`; the prefetch's: turn 0).
            self.turn = u32::try_from(at).map_or(u32::MAX, |at| at.saturating_add(1));
            if let Some(location) = locations.get(at).filter(|_| plan.locations) {
                answers.push(self.find(held, location));
            }
            if matches!(plan.rows, RowIds::QuerySubject) {
                self.query_title(held, locations.get(at).copied(), at);
            }
            if let Some(index) = header.as_mut().filter(|_| at < plan.sets.len()) {
                // The header's lookups stop where its text stops (`subject_header_texts`).
                let subjects = held.subjects;
                match next_header_subject(index, subjects.len()).and_then(|s| subjects[s].best_id())
                {
                    Some(id) => {
                        let answer = self.find(held, id);
                        self.headers.push(answer);
                    }
                    None => header = None,
                }
            }
            let Some(set) = plan.sets.get(at).filter(|_| !stopped) else {
                continue;
            };
            let first = set.start;
            let set = &plan.alignments[set.clone()];
            let read = match plan.rows {
                RowIds::Pairwise {
                    descriptions,
                    alignments,
                    order,
                    ..
                } => self.pairwise_rows(held, set, order, (descriptions, alignments)),
                RowIds::TaxSubjects(steps) => self.tax_rows(held, set, steps),
                RowIds::RefTarget { subject_reference } => {
                    self.sam_rows(held, (first, set), subject_reference)
                }
                rows => match plan.numbered {
                    Some(numbered) => self.numbered_rows(held, numbered.own, at),
                    None => self.rows_of(held, set, rows, plan.cut),
                },
            };
            stopped = !read;
        }
        self.note_risk(held, plan);
        if self.risk.as_ref().is_some_and(|risk| risk.why.is_some()) {
            answers = self.answer_by_ids(held, plan, locations);
        } else if !plan.locations {
            answers = (locations.iter())
                .map(|id| self.lookup(held, &self.id_entry(id), id, self.blockers()))
                .collect();
        }
        answers
    }

    /// The lookups of the Seq-ids that the rows `rows` make of each Seq-align (each segment where
    /// [`RowIds::split`]) of the first `cut` subjects of the result set `set` (`PruneSeqalign`,
    /// [`RowIds::walk`]), each answer saying whether a Bioseq was found ([`Self::found_by`]);
    /// `false` where a read throws (the lookups end there).
    fn rows_of(
        &mut self,
        held: ScopeHeld<'_, '_>,
        set: &[V<'_>],
        rows: RowIds<'_>,
        cut: u32,
    ) -> bool {
        let Ok(kept) = super::archive::prune_seqalign_len(set, cut, |_, _| {}) else {
            return false;
        };
        let mut aligns = iter_set(&set[..kept], rows.split());
        if let RowIds::QuerySubject = rows {
            return self.hit_rows(
                held,
                aligns.map(|align| {
                    let id = |row| Some((None, align.seq_id(row).ok()?));
                    Some([id(0)?, id(1)?])
                }),
            );
        }
        aligns.all(|align| rows.walk(&align, |_, id| self.found_by(held, (None, id))))
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml_format.cpp:131-164, 372-375, 480-497
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:131-150, 357-360
    /// The lookups of the XML, XML2 and JSON reports ([`RowIds::QuerySubject`]) of the Seq-aligns
    /// whose query and subject ids are `rows`: the first subject id of each hit ([`HitTitles`]),
    /// whose Bioseq's title the report makes ([`Self::hit_title`]), then for each Seq-align
    /// the query's and, where that finds a Bioseq, the subject's (`IsNa` of the null handle throws
    /// before it). `false` where a read throws (`None`: the lookups end there). Line RG-F3, review
    /// 19 H-2 (cell `r19_x5_c`, NCBI BLAST+ 2.17.0 rc 0).
    fn hit_rows<'i>(
        &mut self,
        held: ScopeHeld<'_, '_>,
        rows: impl Iterator<Item = Option<[Asked<'i>; 2]>>,
    ) -> bool {
        let (mut hits, mut hit_number) = (HitTitles::default(), None);
        for row in rows {
            let Some([query, subject]) = row else {
                return false;
            };
            let same = subject.0.is_some() && subject.0 == hit_number;
            if !same && hits.starts(&subject.1) {
                self.found_by(held, subject);
                self.hit_title(held, subject.1);
                hit_number = subject.0;
            }
            if self.found_by(held, query) {
                self.found_by(held, subject);
            }
        }
        true
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml_format.cpp:552-566
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:585-596
    /// The title that the XML, XML2 and JSON reports make of the query `at`: of the Bioseq that its
    /// location `location` finds, else of the query Bioseq.
    fn query_title(&mut self, held: ScopeHeld<'_, '_>, location: Option<&ParsedSeqId>, at: usize) {
        if let Some(location) = location {
            self.hit_title(held, location);
        } else if let Some(bioseq) = held.queries.get(at).and_then(QueryEntry::bioseq) {
            self.made_title(held, (bioseq, &SubjectSource::Query(at)), true);
        }
    }

    /// The title made of the Bioseq that the kept lookup of the subject id `id` found.
    fn hit_title(&mut self, held: ScopeHeld<'_, '_>, id: &ParsedSeqId) {
        let handle = self.ids.entry(id).handle;
        let answer = (self.state(handle)).and_then(HandleState::answer);
        if let Some((bioseq, source)) = answer.and_then(|a| held.bioseq_of(a)).flatten() {
            self.made_title(held, (bioseq, &source), false);
        }
    }

    /// [`Self::rows_of`] the result set `set` of an XML2/JSON object's rows `rows`
    /// ([`RowIds::QuerySubject`]: the query's Seq-id, then the subject's, of each Seq-align that
    /// the pruning keeps), numbered in this scope's table: a handle bound before is looked up
    /// again without its Seq-id; `false` where a read throws (the lookups end there).
    fn numbered_rows(&mut self, held: ScopeHeld<'_, '_>, rows: &AlignRows<'_>, set: usize) -> bool {
        let Some(kept) = rows.whole_kept(set) else {
            return false;
        };
        let asked = |number| Some((Some(number), rows.id(number)?));
        self.hit_rows(
            held,
            (kept.iter()).map(|&[query, subject]| Some([asked(query)?, asked(subject)?])),
        )
    }

    // NCBI reference (598d8ae6): c++/src/objtools/format/cigar_formatter.cpp:166-173, 420-430
    // NCBI reference (598d8ae6): c++/src/objtools/format/sam_formatter.cpp:179-210
    /// The lookups of the SAM records of the result set `set`, whose first Seq-align is the
    /// object's `first`: for each record, in the report's order (`sam_archive::record_order`), the
    /// name of the target's Seq-id and of the reference's ([`Self::sam_name`]), then the
    /// reference's name is looked up, then the target's. The Seq-align's own ids are not. Keeps the
    /// names for the writer (`sam_names`); `false` where a read throws (the lookups end there, and
    /// the set has no names).
    fn sam_rows(
        &mut self,
        held: ScopeHeld<'_, '_>,
        (first, set): (usize, &[V<'_>]),
        subject_reference: bool,
    ) -> bool {
        let Some(records) = super::sam_archive::record_order(set, subject_reference) else {
            return false;
        };
        let mut names = vec![[SamNames::UNDECIDED; 2]; set.len()];
        let reference = usize::from(subject_reference);
        for (at, align) in records {
            for row in [1 - reference, reference] {
                let Ok(id) = align.seq_id(row) else {
                    return false;
                };
                if let Some(name) = self.sam_name(held, id) {
                    let (number, _) = self.ids.number(name);
                    (self.sam_names.ids.entry(number)).or_insert_with(|| name.clone());
                    names[at][row] = number;
                }
            }
            for number in [names[at][reference], names[at][1 - reference]] {
                if number == SamNames::UNDECIDED {
                    continue;
                }
                let entry = self.ids.at(number);
                if !(self.state(entry.handle)).is_some_and(HandleState::is_bound) {
                    let name = self.sam_names.ids[&number].clone();
                    let _ = self.find_unbound(held, entry, &name);
                }
            }
        }
        let rows = &mut self.sam_names.rows;
        rows.resize(first, [SamNames::UNDECIDED; 2]);
        rows.append(&mut names);
        true
    }

    // NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:2735-2786
    // NCBI reference (598d8ae6): c++/src/objmgr/data_source.cpp:1540-1546
    // NCBI reference (598d8ae6): c++/src/objmgr/util/sequence.cpp:598-599
    /// The name that NCBI's SAM formatter gives the Seq-id `id` of a record now
    /// (`CScope::GetAccVer`): an accession with a version is itself; else the accession of the
    /// Bioseq that a lookup of `id` itself found before; else that of the Bioseq that the data
    /// sources find, the queries' first, which binds nothing; `id` where there is none. `None`
    /// where the input alone does not decide it: several Bioseqs match alike, other handles
    /// decide whether one is found ([`SubjectMiss::Unsure`]), or `id` has no [`ScopeHandle`]
    /// (`giim`): NCBI finds none for it here and asks its servers.
    fn sam_name<'n, 'a: 'n, 'r: 'n>(
        &mut self,
        held: ScopeHeld<'_, 'r>,
        id: &'a ParsedSeqId,
    ) -> Option<&'n ParsedSeqId> {
        if let Some(handles) = &mut self.handles {
            handles.add_ids([id]);
        }
        if is_acc_ver(id) {
            return Some(id);
        }
        let entry = self.ids.entry(id);
        let bound = (self.state(Some(entry.handle?))).and_then(HandleState::answer);
        let found = match bound.and_then(|answer| held.bioseq_of(answer)) {
            Some(found) => Some(found),
            None => {
                let queries =
                    (held.queries_hold).and_then(|holds| holds(&entry, id, self.blockers()));
                let answer = queries.map_or_else(
                    || Ok(self.finds_in(held, false, &entry.own, id, self.blockers())),
                    Err,
                );
                if matches!(answer, Ok(Err(SubjectMiss::Unsure))) {
                    return None;
                }
                held.bioseq_of(answer)
            }
        };
        match found {
            None => Some(id),
            Some(found) => found.map(|(bioseq, _)| forced_accession(id, bioseq.ids())),
        }
    }

    /// The names of the two Seq-ids of the object's Seq-align `at`, the query's first
    /// ([`Self::sam_rows`]; `None`: undecided); `None` where the lookups ended before its set.
    fn sam_names(&self, at: usize) -> Option<[Option<&ParsedSeqId>; 2]> {
        let numbers = self.sam_names.rows.get(at)?;
        Some(numbers.map(|number| self.sam_names.ids.get(&number)))
    }

    /// The lookup of `id` ([`Self::find_asked`]) and whether it found a Bioseq: a query
    /// Bioseq, or a `-subject` Bioseq (the first added of an untitled tie,
    /// [`SubjectMiss::taken`]); a miss that LOSAT does not decide counts as found (its row
    /// refuses where it reads the answer).
    fn found_by(&mut self, held: ScopeHeld<'_, '_>, asked: Asked<'_>) -> bool {
        match self.find_asked(held, asked) {
            Err(_) => true,
            Ok(answer) => !matches!(answer.or_else(SubjectMiss::taken), Ok(None)),
        }
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/taxFormat.cpp:979-1034
    /// The organism report's lookups of the result set `set` ([`RowIds::TaxSubjects`]): the
    /// subject id of each Seq-align (`steps.ungapped`: of each piece of one, as the report reads
    /// them), but one that matches the previous id ([`PreviousTaxId`]); `false` where a read
    /// throws.
    fn tax_rows(&mut self, held: ScopeHeld<'_, '_>, set: &[V<'_>], steps: &TaxSteps) -> bool {
        let mut previous = PreviousTaxId::new(steps);
        for align in iter_set(set, steps.ungapped) {
            let Ok(id) = align.seq_id(1) else {
                return false;
            };
            if previous.skipped(id).is_some() {
                continue;
            }
            let found = held
                .bioseq_of(self.find_after_queries(held, id))
                .map(|found| {
                    found.map(|(bioseq, source)| {
                        self.made_title(held, (bioseq, &source), false);
                        (bioseq, held.deflines_field(&source))
                    })
                });
            previous.step_ended(id, (), found, &align);
        }
        true
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1517-1560
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:659-726, 1577-1590
    /// The pairwise and query-anchored reports' lookups of the result set `set`
    /// ([`RowIds::Pairwise`]), of its Seq-aligns in the order that the report reads them
    /// (`order`, [`ReportOrder::of_set`](super::pairwise::ReportOrder::of_set): the sort of
    /// `-sorthits` and `-sorthsps`; none where the report ends at the sort): the description
    /// table's where it runs (`descriptions` > 0 and the first Seq-align not `type global`,
    /// `s_IsGlobalSeqAlign`): `x_InitDefline` looks up the query id of the first Seq-align and
    /// reads the subject id of each Seq-align up to the end of the `descriptions`-th run of
    /// matching ids (`previous_id`, set at every Seq-align), then `x_DisplayDefline` the subject
    /// id of each run's first Seq-align and at once the id of the line of the Bioseq found
    /// ([`Self::line_lookups`], [`line_id`]); then the alignment display's, the query and subject ids
    /// of each Seq-align of the first `alignments` subjects (`PruneSeqalign` of the ordered
    /// Seq-aligns). `false` where a read throws.
    fn pairwise_rows(
        &mut self,
        held: ScopeHeld<'_, '_>,
        set: &[V<'_>],
        order: super::pairwise::ReportOrder,
        (descriptions, alignments): (usize, usize),
    ) -> bool {
        let Some(aligns) = order.of_set(set) else {
            return false;
        };
        let global = aligns.first().is_some_and(|align| align.is_global());
        if descriptions > 0 && !global {
            let mut described: Vec<(&ParsedSeqId, &ReadAlign<'_>)> = Vec::new();
            let mut previous: Option<&ParsedSeqId> = None;
            for (at, align) in aligns.iter().enumerate() {
                if described.len() >= descriptions {
                    break;
                }
                if at == 0 {
                    let Ok(query) = align.seq_id(0) else {
                        return false;
                    };
                    let _ = self.find(held, query);
                }
                let Ok(id) = align.seq_id(1) else {
                    return false;
                };
                if previous.is_none_or(|previous| compare(id, previous) != Sic::Yes) {
                    described.push((id, align));
                }
                previous = Some(id);
            }
            for (id, align) in described {
                self.line_lookups(held, id, align);
            }
        }
        let cut = u32::try_from(alignments).unwrap_or(u32::MAX);
        let Ok(kept) = super::archive::prune_seqalign_len(&aligns, cut, |_, _| {}) else {
            return false;
        };
        let rows = RowIds::Pairwise {
            descriptions,
            alignments,
            order,
            anchored: false,
        };
        let mut headings = HitTitles {
            headings: true,
            ..HitTitles::default()
        };
        aligns[..kept].iter().all(|align| {
            if !rows.walk(align, |_, id| self.found_by(held, (None, id))) {
                return false;
            }
            if let Some(id) = align.seq_id(1).ok().filter(|id| headings.starts(id)) {
                self.hit_title(held, id);
            }
            true
        })
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:433, 497-498, 1588
    /// The lookups of the description line of a hit whose subject id is `id` and whose first
    /// Seq-align is `align` (`x_GetDeflineInfo`): `id`, then, for the line's title, the id of the
    /// line that it shows of the Bioseq found ([`line_id`]), noted where it gives another answer
    /// than that Bioseq (`shows_other`). Where that id is `id`, the second lookup is the first one's
    /// and is not made again.
    fn line_lookups(&mut self, held: ScopeHeld<'_, '_>, id: &ParsedSeqId, align: &ReadAlign<'_>) {
        let Some(Some((bioseq, source))) = held.bioseq_of(self.find_after_queries(held, id)) else {
            return;
        };
        let line = line_id(bioseq, held.deflines_field(&source), align);
        let Some(display) = line.filter(|display| **display != *id) else {
            self.made_title(held, (bioseq, &source), true);
            return;
        };
        let answer = self.find_after_queries(held, &display);
        if let Some(Some((bioseq, source))) = held.bioseq_of(answer.clone()) {
            self.made_title(held, (bioseq, &source), true);
        }
        // A miss (also an untitled tie, whose later holders the reader notes) is the reader's to
        // judge.
        let own = !matches!(answer, Ok(Err(_)))
            && (held.bioseq_of(answer).flatten())
                .is_some_and(|(found, _)| found.place() == bioseq.place());
        self.shows_other |= !own;
    }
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
        ids: BelievedIds::of_bioseq(shown, SeqLocStrand::Unknown),
        length,
        nucleotide: !protein,
        bioseq_aa: false,
        title: acknowledged_text(&defline.ids, [title], believe),
        loaded: Some(subject.clone()),
        location: None,
        request_bioseq: false,
        obj1_source: None,
        row_subject: None,
        subject_scope: None,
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
/// (`query_load_texts`).
pub(super) fn located_loads(
    inputs: &ScopeInputs<'_>,
    queries: &[QueryEntry<'_>],
    subjects: &[Bioseq<'_>],
) -> Result<(Vec<usize>, Vec<u8>)> {
    // No Seq-align is walked here: the reader's fact decides nothing.
    let load_names = load_names(
        inputs.database.is_some(),
        queries,
        &[],
        &[],
        SeqIdsRead::ANY,
    );
    let scope = ScopeBioseqs::new(queries, subjects, inputs.loaders, load_names);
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
/// again at 0 past the object's last subject ([`next_header_subject`]). The texts stop before
/// the query whose index is past the object's subjects (an index kept from an object of more
/// subjects), where NCBI's `GetId` throws (the run's engine error). In a run of query locations
/// the Bioseq is the answer of the lookup that the object's scope made at the header's turn
/// (`SubjectScope::header`, after the result set's location and before its rows: design check
/// C4 of line RG-F3 item WKF-L3, cell `Ql_L7`, NCBI BLAST+ 2.17.0 rc 0, twice), read as the
/// queries' and then the `-subject` Bioseqs' lookups read it
/// ([`ScopeBioseqs::located_header_finds`]).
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
    for n in 0..count {
        let Some(at) = next_header_subject(&mut index, subjects.len()) else {
            break;
        };
        let Some(id) = subjects[at].best_id() else {
            return Err(refused("a subject Bioseq without an id that names it"));
        };
        let entry = scope.id_entry(id);
        let refuse = |miss: SubjectMiss| refused(&miss.words());
        // A run of query locations (`query_of`): the answer that the locations' replay kept for
        // the header.
        let has_locations = !scope.query_of.is_empty();
        if let Some(located) = scope.subject_scope.get().filter(|_| has_locations) {
            let answer = located
                .header(n)
                .expect("the replay looks up the subject of each header")
                .clone();
            let shown = match scope
                .located_header_finds(answer, &entry.own, id)
                .map_err(refuse)?
            {
                Some(Finds::One(at)) => subjects[at],
                None => {
                    return Err(refused(
                        "a subject id that names no -subject Bioseq of the request",
                    ))
                }
                Some(Finds::Several) => {
                    return Err(refused(&format!(
                        "a subject id that names several query Bioseqs, {PICKED_BY_ADDRESS}"
                    )))
                }
            };
            texts.push(acknowledged_title(shown, inputs.believe));
            continue;
        }
        let shown = match scope.queries_holding_own(&entry, id).map_err(refuse)? {
            Some(Finds::One(at)) => scope.queries[at].bioseq().expect("a query Bioseq"),
            None => match scope.subjects_holding(&entry, id).map_err(refuse)? {
                Some(Finds::One(at)) => scope.subjects[at],
                None => {
                    return Err(refused(
                        "a subject id that names no -subject Bioseq of the request",
                    ))
                }
                Some(Finds::Several) => {
                    return Err(refused(&format!(
                        "a subject id that names several -subject Bioseqs, {PICKED_BY_ADDRESS}"
                    )))
                }
            },
            _ => {
                return Err(refused(&format!(
                    "a subject id that names several query Bioseqs, {PICKED_BY_ADDRESS}"
                )))
            }
        };
        texts.push(acknowledged_title(shown, inputs.believe));
    }
    inputs.subject_index.set(index);
    Ok(texts)
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1024-1047
/// The position among the object's `subjects` `-subject` Bioseqs of the subject at the run's
/// index `index` that `x_CreateSubjectBioseq` looks up for an outfmt 7 header, the index then
/// moving on and starting again at 0 past the last; `None` where the index is past them (an
/// index kept from an object of more subjects: `GetId` throws).
fn next_header_subject(index: &mut u32, subjects: usize) -> Option<usize> {
    let at = *index as usize;
    if at >= subjects {
        return None;
    }
    *index += 1;
    if *index as usize >= subjects {
        *index = 0;
    }
    Some(at)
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
/// form that LOSAT does not read as NCBI, is refused (in the formats of the run, `format`). Equal
/// ids are one reference, so that a reader tells the Seq-ids apart by their addresses: that of the
/// object's rows where it numbers them (`rows`, [`AlignRows::prefetch_id`]), else the first read.
fn prefetch_reads<'a>(
    sets: &[std::ops::Range<usize>],
    alignments: &[V<'a>],
    rows: Option<&AlignRows<'a>>,
    format: FormatsName,
) -> Result<Option<Vec<&'a ParsedSeqId>>> {
    let mut ids = Vec::with_capacity(sets.iter().map(|set| set.len()).sum());
    let mut first_read: FxHashMap<&'a ParsedSeqId, ()> = FxHashMap::default();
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
                Ok(id) => {
                    let noted = rows.and_then(|rows| rows.prefetch_id(ids.len()));
                    debug_assert!(noted.is_none_or(|noted| noted == id), "the row of {id:?}");
                    ids.push(noted.unwrap_or_else(|| match first_read.entry(id) {
                        Entry::Occupied(held) => *held.key(),
                        Entry::Vacant(free) => {
                            free.insert(());
                            id
                        }
                    }));
                }
                Err(End::Ncbi(_)) => return Ok(None),
                Err(End::Refusal(error)) => return Err(error),
            }
        }
    }
    Ok(Some(ids))
}

/// The prefetch's one read of an object's Seq-aligns, where the prefetch runs (`prefetches`): the
/// subject id of each ([`prefetch_reads`]) and the family firsts among them ([`family_firsts`],
/// the Seq-ids that its bulk lookup asks), both of the archive's own values; `None` where one of
/// NCBI's exceptions ends the reads, and the error of a read that LOSAT refuses. The object's
/// driver makes it once; the replay's prefetch ([`SubjectScope::replay_prefetch`]) and
/// XML2/JSON's binding of the query data sources' Seq-ids (`structured.rs`
/// `ScopeBindings::prefetch_binds`) read its family firsts, none of a read that ended, and
/// [`prefetch_object`] takes it and ends where it ended.
pub(super) struct PrefetchRead<'a>(Result<Option<PrefetchIds<'a>>>);

/// The Seq-ids of a prefetch's read that did not end.
struct PrefetchIds<'a> {
    /// The subject id of each Seq-align, in order, equal ones by one reference.
    ids: Vec<&'a ParsedSeqId>,
    /// The family firsts among them, in order ([`family_firsts`]).
    firsts: Vec<Asked<'a>>,
}

impl<'a> PrefetchRead<'a> {
    /// The read of the Seq-aligns of `sets` among `alignments` in a format `format`; `None` where
    /// the limit `limit` of `PRE_FETCH_SEQS_LIMIT` leaves the prefetch out ([`prefetches`]).
    /// `rows` are the rows of `sets` where the object numbers them ([`AlignRows`]).
    pub(super) fn of(
        limit: Option<i32>,
        sets: &[std::ops::Range<usize>],
        alignments: &[V<'a>],
        rows: Option<&AlignRows<'a>>,
        format: FormatsName,
    ) -> Option<Self> {
        prefetches(limit, sets).then(|| {
            let ids = prefetch_reads(sets, alignments, rows, format);
            PrefetchRead(ids.map(|ids| {
                ids.map(|ids| {
                    let number = |at| rows.and_then(|rows| rows.prefetch_number(at));
                    let asked = (ids.iter().enumerate()).map(|(at, &id)| (number(at), id));
                    PrefetchIds {
                        firsts: family_firsts(asked),
                        ids,
                    }
                })
            }))
        })
    }

    /// The Seq-ids whose handles the prefetch makes, in order ([`family_firsts`]); `None` where
    /// the read ended.
    pub(super) fn firsts(&self) -> Option<&[Asked<'a>]> {
        let read = self.0.as_ref().ok()?.as_ref()?;
        Some(&read.firsts)
    }
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:666-697
/// The ids of `ids` (`prefetch_reads`) whose handles the prefetch makes, in order: the first of
/// each family that `CSeq_id::CompareOrdered` takes as one ([`ordered_key`]), the key of
/// `s_ExtractSeqidsAndRanges`'s map, from which alone it makes its handles. A later id of a
/// family gets its handle at its own lookup (line RG-F3 item WKF-L3, design check C1: cell `Qn`,
/// NCBI BLAST+ 2.17.0 rc 0, twice). The family of each reference is made once.
fn family_firsts<'i>(ids: impl Iterator<Item = Asked<'i>>) -> Vec<Asked<'i>> {
    let mut families = FxHashSet::default();
    let mut seen: FxHashSet<*const ParsedSeqId> = FxHashSet::default();
    ids.filter(|&(_, id)| seen.insert(std::ptr::from_ref(id)))
        .filter(|(_, id)| families.insert(ordered_key(id)))
        .collect()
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
    /// The Seq-ids that each row looks up ([`RowLookups`]), whose fields the reads follow.
    row_lookups: RowLookups<'p>,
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
    ids: FxHashMap<ScopeHandle, Option<u32>>,
    /// The handles of the loader's map that `ids` does not hold: ids without a key, and Seq-align
    /// ids that no definition line of their sequence holds.
    others: usize,
}

impl RowLoads {
    /// The load of the database sequence `ordinal` of the definition lines `subject`.
    fn add(&mut self, ordinal: u32, subject: &ParsedSubject) {
        let lines = subject.deflines().iter().flat_map(|line| line.ids.iter());
        for id in lines {
            let Some(key) = ScopeHandle::of(id) else {
                self.others += 1;
                continue;
            };
            let held = self.ids.entry(key).or_insert(Some(ordinal));
            if *held != Some(ordinal) {
                *held = None;
            }
        }
        let asked = ScopeHandle::of(subject.alignment_id());
        if asked.is_none_or(|key| !self.ids.contains_key(&key)) {
            self.others += 1;
        }
    }

    // NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:186
    /// The ordinal id of the sequence that the loader's map holds for the id `key`; `None` where
    /// no load registered it. Else why LOSAT refuses it: two sequences hold it, or the map, which
    /// keeps `MAP_HANDLES` handles, may have dropped it.
    fn holder(&self, key: &ScopeHandle) -> Result<Option<u32>, &'static str> {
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
    /// the letters of both rows or a translated row's query frame: the lookups of the query id in
    /// [`RowLookups`], each of which loads what it finds. `qlen` alone reads the length
    /// without a load, as `slen`.
    fn loads_query(&self, caught: bool, align: &ReadAlign<'_>) -> bool {
        let spec = self.spec;
        let RowLookups {
            query,
            letters,
            frames: [query_frame, _],
            ..
        } = self.row_lookups;
        if query {
            return true;
        }
        !caught
            && (letters || (query_frame && align.variant() == "std"))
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
        if (self.row_lookups.query || !subject_block) && self.loads_query(false, align) {
            self.add_query(loads, query);
        }
        let Some(key) = ScopeHandle::of(thrown.alignment_id()) else {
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
            .row_query(
                query_id,
                None,
                &mut self.lookups,
                &self.inputs.scope(),
                subjects,
            )
            .map_err(RowEnd::Refusal)?;
        let id = align
            .seq_id(1)
            .map_err(|stop| end_of(ReadStop::Stop(stop)))?;
        let s_idx = subjects
            .index_by(self.inputs, self.scope, id, |subjects, thrown| {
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
        let RowLookups {
            query: query_block,
            subject: subject_block,
            letters,
            frames,
            ..
        } = self.row_lookups;
        // A subject that no Bioseq holds: an empty Bioseq handle (`FailedLookup::empty_handle`).
        let no_bioseq = matches!(subjects.sources[s_idx], SubjectSource::NoBioseq(_));
        // Such a subject whose lookup in the database throws on the id: each load of it throws
        // that exception (`SubjectSource::load_throws`), at each read of the subject below
        // (`thrown_end`). Only a subject that no Bioseq holds is asked.
        let thrown = if no_bioseq {
            subjects.sources[s_idx].load_throws()
        } else {
            None
        };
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
        let translated = align.variant() == "std";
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
        if !query.found() && !plan.leaves && letters {
            let exception = crate::report::tabular::unresolved_row(query_id);
            return Err(at_row(
                crate::cli::NativeError::exception(&exception).into(),
            ));
        }
        if letters {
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
            for (i, key) in [query_key, subject_key].into_iter().enumerate() {
                if i == 1 && frames[i] {
                    if let Some(exception) = thrown {
                        return Err(thrown_end(exception, s_idx));
                    }
                }
                if frames[i] && strands[i] == Strand::Minus {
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
    fn what(self) -> &'static str {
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
/// Seq-aligns of `sets` (`INT_MAX` always loads).
fn prefetches(limit: Option<i32>, sets: &[std::ops::Range<usize>]) -> bool {
    let seq_aligns: usize = sets.iter().map(|set| set.len()).sum();
    match limit {
        None | Some(i32::MAX) => true,
        Some(0) => false,
        Some(limit) => i64::try_from(seq_aligns).unwrap_or(i64::MAX) <= i64::from(limit),
    }
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:658-690, 760-786
// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_aux.cpp:1110-1137
// NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:3320-3330
// NCBI reference (598d8ae6): c++/include/objmgr/tse_handle.hpp:452-456
/// The prefetch of an object that `prefetches` reads (the one owner for the tabular, pairwise and
/// structured reports): the ids and ranges of every Seq-align as the archive holds it
/// (`read`, [`PrefetchRead`]), then `LoadSequencesToScope`: `GetBioseqHandles` of every id, then a delta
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
pub(super) fn prefetch_object<'db, 'r>(
    read: PrefetchRead<'_>,
    sets: &[std::ops::Range<usize>],
    alignments: &[V<'_>],
    subjects: &mut Subjects<'db>,
    inputs: &ObjectInputs<'db>,
    scope: &ScopeBioseqs<'_, 'r>,
    made: Option<&mut MadeMaps>,
) -> Result<PrefetchRun> {
    let formats = inputs.formats();
    // `s_ExtractSeqidsAndRanges` makes the handles of the first subject id of each family before
    // the lookups (line RG-F3 item WKF, probe B7L: a later row's id blocks an earlier row's
    // lookup); the other ids' handles come at their rows' lookups (design check C1, cell `Qn`).
    let Some(PrefetchIds { mut ids, firsts }) = read.0? else {
        return Ok(PrefetchRun::THREW);
    };
<<<<<<< ours
    scope.note_handles(firsts.iter().map(|&(_, id)| id));
    // Without a database, `GetBioseqHandles` asks NCBI's servers for a first id that no Bioseq
    // of the request holds, before any null handle throws (design check C2, cells `Pa2_m2` and
    // `Pa3_m2`; [`PREFETCH_ELSEWHERE`]). An id whose holder the other handles decide is refused
    // at its turn below, not here.
    // Each Seq-id is asked once, by its one reference (`prefetch_reads`), here or in the null
    // handles' pass below: nothing between the two changes the scope.
    let mut unheld: FxHashMap<*const ParsedSeqId, bool> = FxHashMap::default();
    if inputs.database.is_none()
        && firsts.iter().any(|&(_, id)| {
            !asks_no_server(id)
                && scope.holds_none(id, None, formats).is_ok_and(|none| {
                    unheld.insert(std::ptr::from_ref(id), none);
                    none
                })
        })
    {
        return Err(refused_in(formats, PREFETCH_ELSEWHERE));
    }
    let unhandled: FxHashSet<ParsedSeqId> = if scope.keeps_handles() {
        let firsts: FxHashSet<&ParsedSeqId> = firsts.iter().map(|&(_, id)| id).collect();
        (ids.iter().copied())
            .filter(|id| !firsts.contains(id))
            .cloned()
            .collect()
    } else {
        FxHashSet::default()
    };
||||||| base
    // `s_ExtractSeqidsAndRanges` makes the handles of every Seq-align's subject id before the
    // lookups (line RG-F3 item WKF, probe B7L: a later row's id blocks an earlier row's lookup).
    scope.note_handles(ids.iter().copied());
=======
    if inputs.database.is_some() {
        take_asked_ids(&mut ids);
    }
    // `s_ExtractSeqidsAndRanges` makes the handles of the ids that it asks before the
    // lookups (line RG-F3 item WKF, probe B7L: a later row's id blocks an earlier row's lookup).
    scope.note_handles(ids.iter().copied());
>>>>>>> theirs
    let aligns = || {
        sets.iter()
            .flat_map(|set| iter_set(&alignments[set.clone()], false))
    };
    let flipped = |align: &ReadAlign<'_>| prefetch_flipped(align, formats);
    // Without a database the null handles throw before any load; with one every id is looked up
    // and loaded first (an id of `SubjectSource::NoBioseq` has no load), and the null handle of
    // such a subject throws after the loads.
    if inputs.database.is_none()
        && !keep_held(
            &mut ids,
            aligns(),
            |id| {
                let at = std::ptr::from_ref(id);
                if let Some(&none) = unheld.get(&at) {
                    return Ok(none);
                }
                let none = scope.holds_none(id, None, formats)?;
                unheld.insert(at, none);
                Ok(none)
            },
            flipped,
        )?
    {
        return Ok(PrefetchRun::THREW);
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
        return Ok(PrefetchRun {
            loaded: true,
            threw: true,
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
        subjects.unhandled = unhandled;
        return Ok(PrefetchRun {
            loaded: true,
            threw: true,
        });
    }
    if let Some(made) = made {
        prefetch_maps(sets, alignments, subjects, inputs, scope, made)?;
    }
    // The maps' reads of the ids make no handle.
    subjects.unhandled = unhandled;
    Ok(PrefetchRun {
        loaded: true,
        threw: false,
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
}

impl PrefetchRun {
    /// A prefetch that threw before its loads.
    const THREW: Self = Self {
        loaded: false,
        threw: true,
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
    mut unheld: impl FnMut(I) -> Result<bool>,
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
            let slot = if inputs.database.is_none() && scope.holds_none(id, None, formats)? {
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
/// `QueryLookups::entry` gives: a row's own query lies past the scope's queries) and the
/// subject `source` reads (`BioseqKey`, [`QueryEntry::bioseq_key`]): a database sequence's is
/// none.
pub(super) fn row_keys(
    (q_idx, query): (usize, &QueryEntry<'_>),
    source: &SubjectSource,
) -> [Option<BioseqKey>; 2] {
    [query.bioseq_key(q_idx), BioseqKey::of_subject(source)]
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
