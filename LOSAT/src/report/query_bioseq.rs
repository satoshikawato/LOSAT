//! The Bioseq of a query that NCBI's scope finds for a reported database sequence (line RG-KB
//! item 12, decision KB-12-1): one owner of "the query's Bioseq seen for this subject".
//!
//! NCBI's formatter adds the queries of a batch to its scope before the batch's reports and empties
//! it after them; under `-parse_deflines` a query's Bioseq holds the record's ids. A reported
//! database sequence whose Seq-align id is one of those ids (as the scope finds an id,
//! `seqid::defline_set::scope_keys`: a pdb id by its handle, so the query `pdb|1AB1|A` also holds
//! the id of a sequence stored as `pdb` 1AB1 with the chain 321 or 65 and no chain-id) is found as
//! that query in every report of the batch that reads the sequence's Bioseq: the tabular ids are the
//! query's, `stitle` and `salltitles` are `N/A` (the query's Bioseq has no Blast-def-line), `slen`
//! is the query record's length, and the taxonomy fields and the organism report have no taxid for
//! it. A batch of another scope shows the sequence as itself.
//!
//! [`FoundShown`] holds, for each reported pair of a searched query and a database sequence, the
//! query whose Bioseq the scope finds ([`FoundBioseq`]: the one carrier of another Bioseq's
//! record, `report::shown_bioseq::ShownBioseq`, with the query as its source, line RG item X7-2,
//! decision XT-X7-2b; one per found query and batch, shared by its pairs; the record as NCBI's
//! scope holds it: a Bioseq of those ids without a Blast-def-line, as a `-subject` record read under
//! `-parse_deflines`, `ParsedSubject::of_record`). The programs fill it where they check the
//! reported sequences against the batch's scope (`check`), and the
//! reports that read the sequence's Bioseq ask it by the query and the ordinal id
//! ([`FoundFrom::of`]); runs without such a sequence keep it empty and ask nothing else. It also
//! holds the pairs whose batch's scope finds the sequence by a generated id (`lcl|Query_N`, queries
//! read without `-parse_deflines`, [`FoundShown::note_generated_to`]): no Bioseq is kept for them
//! (the reports write the sequence's own record, which `check` compares with the query's), but the
//! scope answers the sequence's id with that query all the same, so NCBI's data loader gives no
//! other sequence's Bioseq for it ([`FoundFrom::scope_finds`],
//! `common::database::ShownHolders::shown`).
//!
//! NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:836-866

use std::collections::BTreeSet;
use std::sync::Arc;

use crate::blastinput::fasta_reader::believed::{Apart, BelievedIds, UnlikeLetters};
use crate::blastinput::query_batch::{BatchOfFind, RefusedFormats};
use crate::blastinput::seq_range::RecordPlacement;
use crate::report::db_subject::{ParsedSubject, SamLookup};
use crate::report::shown_bioseq::FoundBioseq;

/// A query record as the programs give it to [`FoundShown::note_found`] and
/// [`FoundShown::note_generated_to`]: its ids (`-parse_deflines`; `None` without the option: its
/// generated local id `local_id` then, `Query_N` or a PSSM query's local id), title, the length
/// and the letters of the whole record (empty where the caller has none), and what its Bioseq
/// gives beyond its letters and titles as the run's reports read it ([`ReadSource`]; `None` for a
/// FASTA record, whose Bioseq has none).
#[derive(Clone, Copy, Debug)]
pub struct QueryRecordRef<'r> {
    pub believed: Option<&'r BelievedIds>,
    /// The ids of the query's own record, of which `believed` may hold an earlier one's, of a query that
    /// repeats it (`FastaRecord::seq_loc_believed`); `None`: those of `believed`
    /// ([`QueryRecordRef::seq_loc_id`]).
    pub own: Option<&'r BelievedIds>,
    pub local_id: &'r str,
    pub title: &'r [u8],
    pub length: usize,
    pub letters: &'r [u8],
    pub source: Option<ReadSource<'r>>,
}

/// What a query's Bioseq gives beyond its letters and titles ([`QuerySource`]), with whether a
/// report of the run writes the title of that whole Bioseq where NCBI's scope finds the query for
/// a database sequence (`titles_read`, [`FoundWriters::reads_found_title`]).
#[derive(Clone, Copy, Debug)]
pub struct ReadSource<'r> {
    pub source: &'r QuerySource,
    /// `true` unless the caller knows that no report of the run writes it
    /// ([`QueryRecordRef::titles_read`]).
    pub titles_read: bool,
}

impl<'r> QueryRecordRef<'r> {
    /// The query record `record` as NCBI's scope holds its Bioseq: whole where a `-query_loc`
    /// range cut a record that keeps its uncut letters (`FastaRecord::source`: `-parse_deflines`
    /// or a kept defline; `FastaRecord::scope_letters`), so that a reported sequence that the scope
    /// finds as a located query shows that query's whole length and letters, as NCBI's does (line
    /// RG-XT item qloc-ownid); a cut record without them gives the letters it holds. A FASTA
    /// record's Bioseq gives nothing beyond its letters and titles (`QueryRecordRef::source`
    /// `None`).
    pub fn of(record: &'r crate::record::FastaRecord) -> Self {
        let letters = record.scope_letters();
        let believed = record.scope_believed();
        // A range's record keeps the length read, also where its letters are an earlier query's.
        let own_length = || Some(record.source.as_deref()?.uncut_length as usize);
        let apart = believed.is_some_and(|own| own.apart != Apart::No) && record.range_cut();
        QueryRecordRef {
            believed,
            own: record.seq_loc_believed(),
            local_id: &record.local_id,
            title: &record.title,
            length: (apart.then(own_length).flatten()).unwrap_or(letters.len()),
            letters,
            source: None,
        }
    }

    /// The ids of the record's Bioseq (none without `-parse_deflines`).
    pub(crate) fn bioseq_ids(self) -> &'r [crate::seqid::model::ParsedSeqId] {
        self.believed.map_or(&[], |believed| &believed.ids)
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_fasta_input.cpp:462-463
    /// The id of the query's Seq-loc, by which NCBI looks the query up (none without `-parse_deflines`):
    /// the best of the ids of its own record, not of an earlier one's that it repeats and shows. The one
    /// producer of it for every reader of a found query's checks.
    pub(crate) fn seq_loc_id(self) -> Option<&'r crate::seqid::model::ParsedSeqId> {
        self.own.or(self.believed).map(|own| &own.best)
    }

    /// Whether NCBI looks the query up by the id `id`: the handle of [`Self::seq_loc_id`].
    pub(crate) fn is_looked_up_by(self, id: &crate::seqid::model::ParsedSeqId) -> bool {
        self.seq_loc_id()
            .is_some_and(|own| has_handle_of(std::slice::from_ref(own), id))
    }

    /// Whether this is a repeated query that NCBI's scope holds as a Bioseq of its own, whose title
    /// and letters the record does not hold (`BelievedIds::apart`).
    pub(crate) fn is_apart(self) -> bool {
        self.believed
            .is_some_and(|believed| believed.apart != Apart::No)
    }

    /// This record with what its Bioseq gives beyond its letters and titles, `source` (the PSSM's
    /// query of `-in_pssm`: `pssm_search::PsiSearch::query_source`, the one query of its scope).
    pub fn with_source(self, source: Option<&'r QuerySource>) -> Self {
        QueryRecordRef {
            source: source.map(|source| ReadSource {
                source,
                titles_read: true,
            }),
            ..self
        }
    }

    /// This record in a run whose reports write the title of its whole Bioseq where NCBI's scope
    /// finds it for a database sequence where `read` ([`FoundWriters::reads_found_title`], the
    /// same for every call of a run): the one rule of the found record's titles that LOSAT does
    /// not make ([`QueryRecordRef::bioseq_record`]).
    pub(crate) fn titles_read(self, read: bool) -> Self {
        QueryRecordRef {
            source: self.source.map(|source| ReadSource {
                titles_read: read,
                ..source
            }),
            ..self
        }
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:156-190,498
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:356-417
    /// The Bioseq of this query with the Seq-ids `ids` as NCBI's scope holds it for a database
    /// sequence that the scope finds it for: a record without a Blast-def-line
    /// (`ParsedSubject::of_record`) whose titles `GenerateDefline` makes of the whole Bioseq
    /// (`ParsedSubject::with_bioseq_titles`, [`QuerySource::titles`]) where it holds more than
    /// titles, else of its title. The one maker of the found query's record and titles in every
    /// report: `report::shown_bioseq::FoundBioseq` and the held XML2 and JSON `Hit` of
    /// `report::blast_xml::SubjectNames::of_found_query`
    /// ([`QueryRecordRef::generated_bioseq_title`] is its title where the ids are generated).
    /// `None` where LOSAT does not make those titles ([`QuerySource::titles`] `Err`) and the run
    /// reads them ([`QueryRecordRef::found_titles`]).
    pub(crate) fn bioseq_record(self, ids: &BelievedIds) -> Option<ParsedSubject> {
        let record = ParsedSubject::of_record(ids, self.title);
        let replaced = || crate::seqid::defline_set::replaces_an_id(&ids.ids);
        Some(match self.found_titles(replaced).ok()? {
            Some(titles) => record.with_bioseq_titles(titles.clone()),
            None => record,
        })
    }

    /// `GenerateDefline` of this query's Bioseq whose one Seq-id is generated (`believed`
    /// `None`; a local id sets none of the generator's flags): the title of
    /// [`QueryRecordRef::bioseq_record`] of that id (`bioseq_title`), for the alignment heading
    /// (`leave_prefix_suffix` false, no flags) or the description table (true,
    /// `fLeavePrefixSuffix`), without making the record. `None` where LOSAT does not make it
    /// ([`QuerySource::titles`] `Err`) and the run reads it ([`QueryRecordRef::found_titles`]).
    pub(crate) fn generated_bioseq_title(
        self,
        protein: bool,
        leave_prefix_suffix: bool,
    ) -> Option<Result<crate::report::defline::Defline, crate::report::defline::UnknownEncoding>>
    {
        let replaced = || {
            crate::seqid::defline_set::replaces_an_id(
                &crate::blastinput::fasta_reader::believed::generated_ids(self.local_id),
            )
        };
        Some(match self.found_titles(replaced).ok()? {
            Some(titles) => titles.get(leave_prefix_suffix),
            None => crate::report::defline::generate_bioseq_defline(
                self.title,
                protein,
                leave_prefix_suffix,
                &crate::report::defline::BioseqFacts::default(),
            ),
        })
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:219-227
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:522-567,828-840
    /// The titles of this query's whole Bioseq as its found record holds them
    /// ([`QuerySource::titles`]): `Ok(None)` where they are those of its title (a FASTA record's,
    /// or a Bioseq of titles alone), `Err` with LOSAT's reason where LOSAT does not make them and
    /// the run reads them. NCBI makes a title only where its report reads it (as for a subject
    /// Bioseq, `blast_formatter::tabular::TitlesRead`): where no report of the run writes the
    /// found query's title (`ReadSource::titles_read`) and no Seq-id of the record is one that the
    /// title's first word replaces in the tables' ids (`replaced`: a `lcl|Subject_` or
    /// `gnl|BL_ORD_ID` id, `defline_set::replaces_an_id`, which `ParsedSubject::tabular_ids` makes
    /// for every found record), no report reads them, and the record keeps its title's.
    fn found_titles(
        self,
        replaced: impl FnOnce() -> bool,
    ) -> Result<Option<&'r crate::report::defline::BioseqTitles>, &'static str> {
        let Some(read) = self.source else {
            return Ok(None);
        };
        let source: &'r QuerySource = read.source;
        match &source.titles {
            None => Ok(None),
            Some(Ok(titles)) => Ok(Some(titles)),
            Some(Err(_)) if !read.titles_read && !replaced() => Ok(None),
            Some(Err(reason)) => Err(*reason),
        }
    }

    /// Whether a report of the run reads the titles of this query's whole Bioseq where LOSAT does
    /// not make them ([`QuerySource::titles`] `Err` and `ReadSource::titles_read`): the one part
    /// of [`QueryRecordRef::found_titles`] that differs between the walks of one call's formats
    /// (`per_format`), the rest being the query's own record. A walk where it holds makes no
    /// Bioseq of the query beside the query ([`FoundShown`]: both makers give none then), so the
    /// Bioseq made once per query is that of the walks where it does not.
    fn reads_unmade_titles(self) -> bool {
        self.source
            .is_some_and(|read| read.titles_read && matches!(read.source.titles, Some(Err(_))))
    }

    /// LOSAT's reason, after "a PSSM query", where it does not make the titles of this query's
    /// whole Bioseq that the run reads in the found record of its own Seq-ids
    /// ([`QueryRecordRef::found_titles`], which ends [`QueryRecordRef::bioseq_record`] then):
    /// `None` where it makes them or the record has no Seq-ids of its own.
    fn unmade_titles(self) -> Option<&'static str> {
        let ids = self.believed?;
        self.found_titles(|| crate::seqid::defline_set::replaces_an_id(&ids.ids))
            .err()
    }
}

/// What a query Bioseq that holds more than its letters and titles gives the reports of a
/// database sequence that NCBI's scope finds it for (`FoundBioseq`) and the reports' titles of
/// that query: a PSSM's query of `-in_pssm` may hold a BioSource or an Org-ref, whose taxids
/// NCBI's tables read (`writedb::deflines::descr_taxonomy`), and other descriptors or
/// annotations from which NCBI makes its titles; a FASTA query's Bioseq holds none.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct QuerySource {
    /// `staxid` and `staxids` of the Bioseq.
    pub taxonomy: crate::report::tabular::TabularTaxonomy,
    /// The titles that `GenerateDefline` makes of the whole Bioseq
    /// (`writedb::asn_source::lone_bioseq_titles`, the one maker of a Bioseq of a request's
    /// titles): the found record's in every report (`ParsedSubject::with_bioseq_titles`) and the
    /// query's own in the XML and JSON reports. `None` where the Bioseq holds titles alone,
    /// whose titles are those of the record's title as a FASTA record's; `Err` with LOSAT's
    /// reason (`LoneTitleEnd::reason`, after "a PSSM query") where LOSAT does not make them.
    pub titles: Option<Result<crate::report::defline::BioseqTitles, &'static str>>,
}

impl QuerySource {
    /// The titles of the whole query Bioseq of `source`, where LOSAT makes them and they are not
    /// those of its title ([`QuerySource::titles`]).
    pub fn titles_of(
        source: Option<&QuerySource>,
    ) -> Option<&crate::report::defline::BioseqTitles> {
        source.and_then(|source| source.titles.as_ref()?.as_ref().ok())
    }

    /// LOSAT's reason where it does not make the titles of the whole query Bioseq of `source`
    /// ([`QuerySource::titles`] `Err`).
    pub fn titles_refusal(source: Option<&QuerySource>) -> Option<&'static str> {
        source.and_then(|source| source.titles.as_ref()?.as_ref().err().copied())
    }
}

/// The searched queries whose scopes find a database sequence (`FoundShown::by_ordinal`): one
/// query without allocating, or a sorted set when several queries find the same sequence.
#[derive(Clone, Debug)]
enum FoundQueries {
    One(usize),
    Many(BTreeSet<usize>),
}

impl FoundQueries {
    fn insert(&mut self, query: usize) {
        match self {
            FoundQueries::One(existing) if *existing == query => {}
            FoundQueries::One(existing) => {
                let mut set = BTreeSet::new();
                set.insert(*existing);
                set.insert(query);
                *self = FoundQueries::Many(set);
            }
            FoundQueries::Many(set) => {
                set.insert(query);
            }
        }
    }

    fn any_in(&self, queries: std::ops::Range<usize>) -> bool {
        match self {
            FoundQueries::One(query) => queries.contains(query),
            FoundQueries::Many(set) => set.range(queries).next().is_some(),
        }
    }
}

/// One owner of the query Bioseqs that NCBI's scope finds for a run's reported database
/// sequences (module docs): by the searched query of the run that reports a sequence and the
/// sequence's ordinal id, the query of its batch whose Bioseq the scope finds.
///
/// The maps keyed by LOSAT's own numbers (searched queries, ordinal ids) hash with `FxHash`, as
/// the other maps of LOSAT's numbers do: no iteration of them reaches a report, and a found-heavy
/// run asks them for every reported pair (X7-2b P4-2: SipHash cost ~160 Ir per ask).
#[derive(Clone, Debug, Default)]
pub struct FoundShown {
    /// The notes of the call's one scope, and in a walk that notes each scope apart
    /// (`FoundWriters::split`) those of one batch's scope, which every report but outfmt 5 reads
    /// ([`ScopeNotes`]).
    notes: ScopeNotes,
    /// The notes of the run's scope (outfmt 5) where the call keeps them apart from one batch's
    /// (`FoundWriters::split`: the union of the call's formats refused a find that the two scopes
    /// take apart, `common::database::run_scope_refusal`, decision KB-65-PERFMT): made at the
    /// first such walk from `notes` as they stood, then noted by every walk that keeps the run's
    /// scope ([`NoteTo`]), and read by outfmt 5 ([`FoundFrom::in_scope`]). `None` on the ordinary
    /// path: one map, no other lookup.
    run_notes: Option<Box<ScopeNotes>>,
    /// By a scope's span (`QueryScopes::span_of`; beside outfmt 5 the run's and, for the
    /// description lines, a batch's, `QueryScopes::batch_span_of`): the searched queries of the
    /// span, and the records that a `-query_loc` range skips in its scope, as NCBI's scope finds
    /// them ([`SpanHolders`]), made at the span's first sequence that a query holds and read on,
    /// both kinds alike, as a later batch's caller has more of them (the scope of the run in
    /// outfmt 5), so that a span walks each record once; read again from the first by a walk that
    /// reads the call's batches again ([`FoundShown::walk_again`]).
    holders: rustc_hash::FxHashMap<std::ops::Range<usize>, SpanHolders>,
    /// The Bioseqs made, by searched query (`None`: one whose tabular ids LOSAT refuses, or whose
    /// own ids are replaced in the tables where LOSAT does not make its titles), by a walk that
    /// does not read the titles that LOSAT does not make
    /// ([`QueryRecordRef::reads_unmade_titles`]).
    made: rustc_hash::FxHashMap<usize, Option<Arc<FoundBioseq>>>,
    /// The Bioseqs made of queries found by a generated id, by that local id (`Query_N`, unique
    /// in the run; or the PSSM query's): one per found query, shared by its pairs, made as `made`
    /// is.
    made_generated: rustc_hash::FxHashMap<Box<str>, Option<Arc<FoundBioseq>>>,
    /// The run's first reports of the sequences that the scope finds as queries
    /// ([`FirstReports`]), noted by [`check`] and read by [`FoundShown::note_found`].
    first_reports: FirstReports,
    /// Whether NCBI writes the description line of the pair that the caller checks now, where the
    /// caller knows it ([`FoundShown::note_described_report`]).
    line_written: Option<bool>,
    /// The queries that BLASTN's DUST masks ([`FoundShown::note_dusted`]), by the scope that holds
    /// them; empty in every other run and where it masks none.
    dusted: DustedScopes,
    /// What the reports of the walk do not show of a found query.
    hidden: HiddenParts,
    /// Under a `-query_loc` range, by the scope's key of the Seq-align id and the ordinal of a
    /// sequence found: the first searched queries of the scope and of the batch that asked last
    /// whether NCBI surely takes the query found, and that query ([`Self::surely_takes`]), which
    /// another report of the batch in that scope does not ask again.
    ranged: rustc_hash::FxHashMap<(u64, u32), [usize; 3]>,
    /// So the sequences of several deflines whose ids the run noted without a refusal
    /// (`shown_ids::ShownIds`).
    ranged_lines: rustc_hash::FxHashSet<(u64, u32)>,
}

/// What no report of a walk shows ([`FoundWriters::hidden_parts`]) of the query that its scope finds
/// for a reported sequence: two queries of one accession and version that differ in a hidden part
/// alone give the same bytes.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash)]
struct HiddenParts {
    /// Every id of the found query, its accession and version too: the reports write its title alone.
    all_ids: bool,
    /// The found query's ids beyond an accession and its version.
    ids: HiddenIds,
    title: bool,
    length: bool,
    letters: bool,
    /// The title of the reporting query.
    reporter: bool,
    /// The ids of the reporting query, which a table writes as those of the query that it repeats.
    reporter_ids: HiddenIds,
    /// The length of the reporting query's Bioseq.
    reporter_length: bool,
    /// The letters of the reporting query, beyond the rows of its search ([`Self::in_search`]).
    reporter_letters: bool,
}

/// [`HiddenParts::ids`].
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, PartialOrd, Ord, Hash)]
enum HiddenIds {
    #[default]
    None,
    /// The types and the names, not the GI.
    Names,
    All,
}

impl HiddenParts {
    const ALL: Self = Self {
        all_ids: false,
        ids: HiddenIds::All,
        title: true,
        length: true,
        letters: true,
        reporter: true,
        reporter_ids: HiddenIds::All,
        reporter_length: true,
        reporter_letters: true,
    };

    /// What the lookups `lookup` of a display id do not show of the query found: the description
    /// lines (outfmt 0 to 4) show its title alone, SAM its length and with `SQ` (`letters`) its
    /// letters.
    fn of_lookup(lookup: DisplayLookup, letters: bool) -> Self {
        match lookup {
            DisplayLookup::Lines => Self {
                all_ids: true,
                title: false,
                ..Self::ALL
            },
            DisplayLookup::Rows => Self {
                length: false,
                letters: !letters,
                ..Self::ALL
            },
        }
    }

    /// Whether the reports show nothing that the Bioseq of a found query has unlike the record that
    /// LOSAT holds for it (`apart`).
    fn hides(self, apart: Apart) -> bool {
        match apart {
            Apart::No => true,
            Apart::Yes(unlike) => {
                (self.title || !unlike.title())
                    && (self.length || !unlike.length())
                    && (self.letters || unlike.letters() == UnlikeLetters::Same)
            }
        }
    }

    fn of_both(self, other: Self) -> Self {
        Self {
            all_ids: self.all_ids && other.all_ids,
            ids: self.ids.min(other.ids),
            title: self.title && other.title,
            length: self.length && other.length,
            letters: self.letters && other.letters,
            reporter: self.reporter && other.reporter,
            reporter_ids: self.reporter_ids.min(other.reporter_ids),
            reporter_length: self.reporter_length && other.reporter_length,
            reporter_letters: self.reporter_letters && other.reporter_letters,
        }
    }

    /// These of the reports of a search with a `-query_loc` range (`ranged`) or without one. The rows of
    /// a query that LOSAT searches in the letters of another one may be NCBI's: without a range they
    /// were written before, and stay so (line RG-XT's ruling of 2026-12-29); under one they were refused.
    fn in_search(self, ranged: bool) -> Self {
        Self {
            reporter_letters: self.reporter_letters && !ranged,
            ..self
        }
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/dust_filter.cpp:92-130
// NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:1788-1800, 3136-3205
/// The searched queries that BLASTN's DUST masks, among those of the scope. NCBI maps such a
/// query's masks to its Seq-loc at the batch's set-up, which asks the scope for the synonyms of the
/// query's Bioseq: every id that an id of it reverse-matches (`relation::reverse_match_keys`) and
/// that nothing looked up yet (`gb|X|` of a query `gb|X.1|`) is bound to that Bioseq then, before
/// any report, whatever better version the scope holds, where NCBI has read that id. LOSAT follows
/// the bind for the display ids of `-subject` records ([`FoundShown::dust_takes_other`]) and among
/// queries of one accession and version ([`FoundShown::dusts_first`]), and refuses the sequence where
/// it may decide otherwise ([`FoundShown::surely_takes`]), and the archive where an id is bound to
/// another query already ([`check_dusted_archive`]). A query of the bound id itself beside such a
/// query is refused before its batch's search (`fasta_reader::believed::duplicate_id`: an accession
/// with and without a version).
#[derive(Clone, Debug, Default)]
struct DustedQueries {
    /// The searched queries masked, ascending.
    queries: Vec<usize>,
    /// The first searched queries of the batches noted, ascending.
    batches: Vec<usize>,
    /// The handles of the ids with a name of the run's `-subject` records, which NCBI reads before its
    /// queries ([`check_dusted_archive`]).
    records: Option<rustc_hash::FxHashSet<u64>>,
    /// By the reverse-match keys of the ids of the first `read` of `queries`.
    bound: rustc_hash::FxHashMap<u64, DustedHolders>,
    read: usize,
    /// Whether one of `bound` holds another query ([`DustedHolders::other`]).
    rebinds: bool,
    /// The families of the ids without a version that a query would bind again so, where NCBI has them
    /// ([`check_unposted_synonyms`]).
    rebound: Vec<crate::seqid::mask_handle::PackedFamily>,
}

/// The masked queries of each scope that the call's reports keep at the batch noted last
/// ([`DustedQueries`]), by the first searched query of the scope's span (`QueryScopes::span_of`,
/// `QueryScopes::batch_span_of`): in a database search one batch's and, for outfmt 5, the run's; in
/// a `-subject` search the run's. A lookup in a span reads those of that span alone.
#[derive(Clone, Debug, Default)]
struct DustedScopes(Vec<(usize, DustedQueries)>);

impl DustedScopes {
    fn of(&mut self, first: usize) -> Option<&mut DustedQueries> {
        let mut scopes = self.0.iter_mut();
        Some(&mut scopes.find(|(start, _)| *start == first)?.1)
    }

    /// Notes the queries `masked` of the batch added last, in the scopes that start at the queries
    /// `starts`: every scope that starts elsewhere has ended.
    fn note(&mut self, batch: usize, starts: [usize; 2], masked: &[usize]) {
        self.0.retain(|(start, _)| starts.contains(start));
        for (at, &start) in starts.iter().enumerate() {
            if starts[..at].contains(&start) {
                continue;
            }
            let dusted = match self.of(start) {
                Some(dusted) => dusted,
                None if masked.is_empty() => continue,
                None => {
                    self.0.push((start, DustedQueries::default()));
                    &mut self.0.last_mut().expect("the scope pushed").1
                }
            };
            dusted.batches.push(batch);
            dusted.queries.extend(masked);
        }
    }
}

/// The masked queries that an id is bound to, or would be ([`DustedQueries::bound`]).
#[derive(Clone, Copy, Debug)]
struct DustedHolders {
    first: usize,
    /// The first after it whose Bioseq is another one.
    other: Option<usize>,
}

impl DustedQueries {
    /// Reads the ids of the masked queries before `end`: `false` where the caller does not give a
    /// query's record (`record`).
    fn read_to<'r>(
        &mut self,
        end: usize,
        record: &impl Fn(usize) -> Option<QueryRecordRef<'r>>,
    ) -> bool {
        use std::collections::hash_map::Entry;
        let to = self.queries.partition_point(|&query| query < end);
        for &query in self.queries.get(self.read..to).unwrap_or_default() {
            let Some(found) = record(query) else {
                return false;
            };
            // Its own id is bound to an earlier one, which NCBI's set-up then finds for it.
            if self.takes_id_of(found, query) {
                self.read += 1;
                continue;
            }
            let keys = found.bioseq_ids().iter().flat_map(|id| {
                let [own, unversioned] = crate::seqid::relation::reverse_match_keys(id)
                    .map_or([None; 2], |keys| keys.map(Some));
                [(own, None), (unversioned, Some(id))]
            });
            for (key, id) in keys.filter_map(|(key, id)| Some((key?, id))) {
                match self.bound.entry(key) {
                    Entry::Vacant(entry) => {
                        entry.insert(DustedHolders {
                            first: query,
                            other: None,
                        });
                    }
                    Entry::Occupied(mut entry) => {
                        let held = entry.get_mut();
                        // A repeat of the first holder is its Bioseq, whose synonyms are asked
                        // once: by its ids, which may be fewer, more or written otherwise.
                        let another = held.other.is_none()
                            && held.first != query
                            && record(held.first)
                                .is_none_or(|first| is_another_bioseq(found, first));
                        if another {
                            held.other = Some(query);
                            self.rebinds = true;
                            let family = id.and_then(crate::seqid::mask_handle::unversioned_family);
                            self.rebound.extend(family);
                        }
                    }
                }
            }
            self.read += 1;
        }
        true
    }

    // NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:3160-3205
    /// Whether an earlier masked query than `query`, of the record `found`, bound the id of its
    /// Seq-loc: `gb|X.1|` after `gb|X.1|NAME`, whose synonyms are the id without its name too; or an id
    /// with a name, `gb|X.1|NAME` after `gb|X.1|` or `gb|X.1|OTHER`, which the synonyms hold where NCBI had
    /// read it by then: with the batch of the two, or of a `-subject` record.
    fn takes_id_of(&self, found: QueryRecordRef<'_>, query: usize) -> bool {
        let Some(own) = found.seq_loc_id() else {
            return false;
        };
        let unnamed =
            |text: &crate::seqid::model::TextseqId| text.name.is_none() && text.release.is_none();
        let Some(text) = own.textseq() else {
            return false;
        };
        self.holders(own, query).is_some_and(|held| {
            let batch = self.batches.partition_point(|&batch| batch <= query);
            let known = |handle| (self.records.as_ref()).is_some_and(|held| held.contains(&handle));
            unnamed(text)
                || (batch.checked_sub(1)).is_some_and(|at| held.first >= self.batches[at])
                || crate::seqid::relation::exact_handle_key(own).is_some_and(known)
        })
    }

    /// The masked queries before `end` that the id `id` is bound to, as [`Self::read_to`] read them.
    fn holders(&self, id: &crate::seqid::model::ParsedSeqId, end: usize) -> Option<DustedHolders> {
        let [own, _] = crate::seqid::relation::reverse_match_keys(id)?;
        let held = self.bound.get(&own).filter(|held| held.first < end)?;
        Some(DustedHolders {
            other: held.other.filter(|&other| other < end),
            ..*held
        })
    }

    /// The query, of those before `end`, to which DUST bound the id `id`; `Err` where LOSAT does not
    /// tell which one.
    fn bound_to<'r>(
        &mut self,
        id: &crate::seqid::model::ParsedSeqId,
        end: usize,
        record: &impl Fn(usize) -> Option<QueryRecordRef<'r>>,
    ) -> Result<Option<usize>, NotNoted> {
        if !self.read_to(end, record) {
            return Err(NotNoted::NoHolder);
        }
        Ok(self.holders(id, end).map(|held| held.first))
    }
}

/// Whether the query `query`, with an id that the earlier query `first` holds too, is a Bioseq of its
/// own in NCBI's scope, not a repeat of `first` (`BelievedIds::is_apart_from`).
pub(crate) fn is_another_bioseq(query: QueryRecordRef<'_>, first: QueryRecordRef<'_>) -> bool {
    match (query.believed, first.believed) {
        (Some(query), Some(first)) => query.is_apart_from(first),
        _ => true,
    }
}

/// Whether one of the ids `ids` has the handle of `id`.
pub(crate) fn has_handle_of(
    ids: &[crate::seqid::model::ParsedSeqId],
    id: &crate::seqid::model::ParsedSeqId,
) -> bool {
    crate::seqid::mask_handle::with_handle_key(id, |handle| {
        (ids.iter()).any(|held| crate::seqid::relation::has_handle(held, handle))
    }) == Some(true)
}

/// Whether a query that the own keys of the id `id` find (weakly alone where `weak`) has the id itself: one
/// that does not (`gb|X|NAME` for `gb|X|`) matches it weakly, as others do that the key does not tell
/// (`gb|X.1|`).
fn holds_id(
    weak: bool,
    query: Option<QueryRecordRef<'_>>,
    id: &crate::seqid::model::ParsedSeqId,
) -> bool {
    weak || query.is_some_and(|query| has_handle_of(query.bioseq_ids(), id))
}

/// Whether BLASTN's DUST binds the id `id` to the masked query of the ids `ids`
/// ([`DustedQueries`]).
fn dust_binds(
    ids: &[crate::seqid::model::ParsedSeqId],
    id: &crate::seqid::model::ParsedSeqId,
) -> bool {
    use crate::seqid::relation::reverse_match_keys;
    let Some([bound, _]) = reverse_match_keys(id) else {
        return false;
    };
    let mut keys = ids.iter().filter_map(reverse_match_keys);
    keys.any(|keys| keys.contains(&bound))
}

/// Whether NCBI's scope finds a sequence of the ids `ids` for the id `own` of a query that it dropped
/// (`QueryScopes::reports_after_drop`) by more than the id's own handle, which LOSAT does not
/// follow.
fn takes_dropped_query<'i>(
    ids: impl Iterator<Item = &'i crate::seqid::model::ParsedSeqId> + Clone,
    own: &crate::seqid::model::ParsedSeqId,
) -> bool {
    let of_own = |held: &_| has_handle_of(std::slice::from_ref(held), own);
    !ids.clone().any(of_own)
        && (ids.clone()).any(|held| crate::seqid::relation::scope_finds(held, own))
}

/// The display id of a `-subject` record that is not its Seq-align id, the record's scope keys, and what
/// the id finds in the run's scope.
type DisplayFind<'f> = (
    &'f crate::seqid::model::ParsedSeqId,
    &'f crate::seqid::relation::ReportedKeys,
    crate::seqid::relation::Found,
);

/// The query whose title LOSAT showed before for a `-subject` record's display id, among the queries read
/// by then; `None`, a refusal, where the id finds several searched ones.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct ShownBefore {
    /// The one that the id's keys find, one with the id's own accession (`gb|X|NAME`, `ref|X|` for `gb|X|`)
    /// before one that the id matches weakly, else the first added.
    query: Option<usize>,
    /// Before #2498, which began to look at the queries that the range skips: the one searched query that
    /// the id's keys find.
    searched: Option<usize>,
}

impl ShownBefore {
    /// Of a searched query that the id finds alone.
    fn one(query: usize) -> Self {
        Self {
            query: Some(query),
            searched: Some(query),
        }
    }
}

/// The query that a lookup of a `-subject` record's display id takes among the queries read by then
/// ([`FoundShown::read_pick`]): whether it matches the id weakly alone, and its holder
/// ([`SpanHolders`]), `Err` where LOSAT does not tell which of several queries NCBI takes.
#[derive(Clone, Copy, Debug)]
struct ReadPick {
    weak: bool,
    holder: Result<usize, NotNoted>,
    /// Whether the run's scope tells that no other query read by then matches the id, which this
    /// one matches weakly: DUST binds the id to no other then ([`DustedQueries`]), since a query
    /// that it binds an id to has the id, or an accession that the id matches weakly.
    alone: bool,
    before: ShownBefore,
    /// Whether NCBI's walk may end at another query too, in the order of memory addresses, and `holder` is
    /// `before`: a report that takes it stands only where LOSAT wrote it so before
    /// ([`FoundShown::shown_before`]).
    as_before: bool,
}

impl ReadPick {
    /// What the lookup takes.
    fn taken(self) -> (bool, Result<usize, NotNoted>) {
        (self.weak, self.holder)
    }
}

// NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:984-1057
// NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:1769-1785
// NCBI reference (598d8ae6): c++/include/objmgr/impl/scope_info.hpp:569-572
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2310-2313
// NCBI reference (598d8ae6): c++/include/objmgr/impl/scope_impl.hpp:136
// NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:1803-1809
// NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:250-257
/// The one owner of the rule by which NCBI's scope resolves a reported sequence's Seq-id: at its
/// first lookup, and kept. NCBI BLAST+ 2.17.0 resolves a Seq-id's Bioseq when the scope first looks
/// it up (`x_InitBioseq_Info` resolves only at its init or where `NeedsReResolve`, which holds only
/// for an unresolved entry) and re-resolves, when a batch adds its records, only unresolved entries
/// of exactly the added ids (`x_ClearCacheOnNewData`). The reports look each reported sequence up:
/// the first lookup is at the report of the first batch that reports it, among the records that
/// the scope holds then (every batch read so far; the sequence itself where none matches), and
/// later batches take what it resolved. outfmt 5 keeps one scope over the run's batches (each
/// application reads one batch at a time into it); every other format's scope holds one batch
/// (`blast_format.cpp` resets it after each batch), so there the first lookup is the batch's own.
/// By the scope's key of the sequence's Seq-align id (`ReportedKeys::own`, LOSAT's form of the
/// handle by which the scope keeps each Seq-id's entry, `TSeq_idMap`, and looks it up,
/// `x_GetBioseq_Info`), the run's earliest searched query whose report holds it (`first`);
/// [`FoundShown::note_found`] takes the span that the scope holds at that report. Not by the
/// ordinal: deltablast's `-show_domain_hits` adds the domain database to the same scope, and its
/// sections' reports look up the domain database's sequences, whose ordinals are that database's
/// (a domain hit whose id a query has keeps the `-db` sequence of the same ordinal from its own
/// first lookup; NCBI BLAST+ 2.17.0 probe `a1_it2_sdh` of `m90/fx2011ac/r44`, row
/// `db.b5psi.dl.cdd0.it2`), and two ordinals of one Seq-id share the scope's entry.
/// One record per run: blastp's calls carry it from call to call (`RunRecords::first_reports`),
/// the other programs' walks hold one [`FoundShown`] for their run's batches, but blastx's holds
/// one for each of its reader batches (`ReportedSubjects` of `algorithm::blastx::database`).
///
/// A `-subject` search keeps one scope over the run's batches in every format (its formatter never
/// empties it), and some writers look a record's display id up apart from its Seq-align id
/// ([`FoundWriter::display_lookup`]): by the scope's key of that id (`ReportedKeys::display`), the
/// first of those lookups of each kind (`described`, by [`DisplayLookup`]; [`DescribedFirst`],
/// [`FoundShown::describe_record`]), and what they found (`read_picks`).
#[derive(Clone, Debug, Default)]
pub(crate) struct FirstReports {
    first: rustc_hash::FxHashMap<u64, usize>,
    /// Those of the display ids, made at the first of them: the calls of a run hand these notes on
    /// by value, and most runs look no display id up.
    displays: Option<Box<DisplayReports>>,
}

/// The lookups of the display ids of a run's `-subject` records ([`FirstReports`]).
#[derive(Clone, Debug, Default)]
struct DisplayReports {
    described: rustc_hash::FxHashMap<u64, [DescribedFirst; 2]>,
    /// What the lookups of `-subject` records' display ids found ([`FoundShown::read_pick`]), by the
    /// id's first own key, the number of records read by then (`QueryScopes::read_records_of`)
    /// and what the walk's reports do not show, which decides a pick among several
    /// ([`FoundShown::alike_holder`]): what a scope of whole batches finds does not change, for a
    /// later call and for a walk that reads the call's batches again alike.
    read_picks: rustc_hash::FxHashMap<(u64, usize, HiddenParts), Option<ReadPick>>,
    /// The largest span of the call's holders that those lookups made: a later batch's lookup reads
    /// on in its holders, so that a run keeps one reading of its queries, not one a batch.
    read_span: Option<std::ops::Range<usize>>,
    /// Between two calls ([`FoundShown::take_first_reports`]), the holders of `read_span`, in which
    /// the next call reads on.
    reading: Option<SpanHolders>,
}

/// How a writer looks the display id of a reported sequence up in NCBI's scope, apart from its
/// Seq-align id ([`FoundWriter::display_lookup`]).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum DisplayLookup {
    /// Each description line (outfmt 0 to 4), for its title.
    Lines,
    /// Each SAM record (outfmt 17) of a sequence that SAM names by its display id, for the length
    /// and the letters of its Bioseq.
    Rows,
}

/// Whether the report of a query looks the display id of a record that it reports up, by the kind
/// of lookup ([`DisplayLookup`]): `lines`, whether a description line writes the record; `rows`,
/// whether SAM records would.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct Looked {
    pub lines: Described,
    pub rows: Described,
}

impl Looked {
    pub(crate) const NONE: Self = Self {
        lines: Described::No,
        rows: Described::No,
    };

    fn of(self, lookup: DisplayLookup) -> Described {
        match lookup {
            DisplayLookup::Lines => self.lines,
            DisplayLookup::Rows => self.rows,
        }
    }
}

/// Whether the report of a query writes a description line (outfmt 0 to 4), or SAM records, of a
/// `-subject` record that the query reports, which look the record's display id up.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Described {
    Yes,
    /// The caller does not know (the query's final hit list may leave the record out, or hold it
    /// past `-num_descriptions`).
    Maybe,
    No,
}

impl Described {
    /// Of a record whose line each of the formats `formats` writes where `written` holds; `None`: not
    /// known before the reports.
    pub(crate) fn in_all<F>(formats: Option<&[F]>, written: impl Fn(&F) -> bool) -> Self {
        let Some(formats) = formats else {
            return Described::Maybe;
        };
        if formats.iter().all(&written) {
            Described::Yes
        } else if formats.iter().any(written) {
            Described::Maybe
        } else {
            Described::No
        }
    }
}

/// The run's first searched queries whose reports look one display id up by one kind of lookup
/// ([`FirstReports`]): `possible`, the first whose report may ([`Described::Yes`],
/// [`Described::Maybe`]), and `sure`, the first whose report does; `usize::MAX` where none.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct DescribedFirst {
    possible: usize,
    sure: usize,
}

impl DescribedFirst {
    const NONE: Self = Self {
        possible: usize::MAX,
        sure: usize::MAX,
    };

    fn note(&mut self, query: usize, described: Described) {
        if described != Described::No {
            self.possible = self.possible.min(query);
        }
        if described == Described::Yes {
            self.sure = self.sure.min(query);
        }
    }
}

impl FirstReports {
    /// The notes of the display ids, made where there are none.
    fn displays_mut(&mut self) -> &mut DisplayReports {
        self.displays.get_or_insert_default()
    }

    /// Notes that the searched query `query` reports the sequence whose reported keys are `keys`
    /// (by its Seq-align id's own key); returns the run's earliest query noted for that id so far,
    /// which is the first report of the sequence where the walks reach the queries in order (each
    /// program's walk: by batch, and by query in a batch). An id without a scope key (no query's
    /// id can be its handle) is noted nowhere: its first lookup is this report's.
    fn noted(&mut self, keys: &crate::seqid::relation::ReportedKeys, query: usize) -> usize {
        let Some(&key) = keys.own.first() else {
            return query;
        };
        let first = self.first.entry(key).or_insert(query);
        *first = (*first).min(query);
        *first
    }

    /// The run's first searched query noted that reports the sequence whose reported keys are
    /// `keys` ([`Self::noted`]).
    fn reported(&self, keys: &crate::seqid::relation::ReportedKeys) -> Option<usize> {
        keys.own
            .first()
            .and_then(|key| self.first.get(key))
            .copied()
    }

    /// Notes that the searched query `query` reports the `-subject` record whose reported keys are
    /// `keys`, looking its display id up as `looked` says.
    pub(crate) fn note_described(
        &mut self,
        keys: &crate::seqid::relation::ReportedKeys,
        query: usize,
        looked: Looked,
    ) {
        let Some(&key) = keys.display.first() else {
            return;
        };
        let described = &mut self.displays_mut().described;
        let firsts = described.entry(key).or_insert([DescribedFirst::NONE; 2]);
        for lookup in [DisplayLookup::Lines, DisplayLookup::Rows] {
            firsts[lookup as usize].note(query, looked.of(lookup));
        }
    }

    /// The first lookups of the kind `lookup` of the display id of the record whose reported keys
    /// are `keys`, which the searched query `query` reports: those noted, else that report's.
    fn described(
        &self,
        keys: &crate::seqid::relation::ReportedKeys,
        query: usize,
        lookup: DisplayLookup,
    ) -> DescribedFirst {
        let displays = self.displays.as_deref();
        let noted = displays.and_then(|displays| displays.described.get(keys.display.first()?));
        noted
            .map(|firsts| firsts[lookup as usize])
            .unwrap_or(DescribedFirst {
                possible: query,
                sure: query,
            })
    }

    /// The queries that the scope holds at the first lookup of a sequence that the searched query
    /// `first` reports first, within the scope's span `span` (the run's, or one batch's, which
    /// holds the batch whole): from the span's first to the end of the batch of the first report
    /// (`batch_span_of`), or the span's batch's where `first` is before the span (a scope of one
    /// batch, whose first lookup is the batch's own).
    fn held_span(
        first: usize,
        span: std::ops::Range<usize>,
        batch_span_of: impl Fn(usize) -> std::ops::Range<usize>,
    ) -> std::ops::Range<usize> {
        let end = batch_span_of(first.max(span.start)).end.min(span.end);
        span.start..end.max(span.start)
    }
}

/// The first reports of a run's `-subject` records ([`FirstReports`]) in a program that reads its
/// queries batch by batch: a record may be reported before a batch holds a query that the scope
/// finds it as, where the records' Seq-ids are not made yet. Until they are, by subject index
/// (20 bytes a record up to the last reported, and nothing looked up: an ordinary run); then in
/// the notes of [`FoundShown`].
#[derive(Clone, Debug, Default)]
pub(crate) struct RecordLookups {
    /// By subject index: the first query that reports the record, and the `possible` and `sure`
    /// first of the lookups of its display id ([`DescribedFirst`]), by [`DisplayLookup`];
    /// `u32::MAX` where none.
    unnamed: Vec<(u32, [[u32; 2]; 2])>,
}

impl RecordLookups {
    /// Notes the reported pairs `reported` of a batch (the run's searched query, the record's
    /// subject index, whether the query's report looks its display id up), into `seen`
    /// where the records' Seq-ids are made (`parsed`, by subject index), with those noted before.
    /// `displays`: whether a report of the run looks a display id up
    /// ([`FoundWriter::display_lookup`]), the same for every batch; without one, no reader asks
    /// for those lookups and none is noted.
    pub(crate) fn note(
        &mut self,
        seen: &mut FoundShown,
        parsed: Option<&[Option<Arc<ParsedSubject>>]>,
        reported: impl IntoIterator<Item = (usize, u32, Looked)>,
        displays: bool,
    ) {
        let first = &mut seen.first_reports;
        let kinds = [DisplayLookup::Lines, DisplayLookup::Rows];
        let kinds = if displays { &kinds[..] } else { &[] };
        let Some(parsed) = parsed else {
            for (query, index, looked) in reported {
                let query = u32::try_from(query).unwrap_or(u32::MAX - 1);
                let index = index as usize;
                if index >= self.unnamed.len() {
                    self.unnamed
                        .resize(index + 1, (u32::MAX, [[u32::MAX; 2]; 2]));
                }
                let (report, lookups) = &mut self.unnamed[index];
                *report = query.min(*report);
                for &lookup in kinds {
                    let [possible, sure] = &mut lookups[lookup as usize];
                    if looked.of(lookup) != Described::No {
                        *possible = query.min(*possible);
                    }
                    if looked.of(lookup) == Described::Yes {
                        *sure = query.min(*sure);
                    }
                }
            }
            return;
        };
        let keys_of = |index: usize| Some(parsed.get(index)?.as_deref()?.reported_keys());
        for (index, (report, lookups)) in std::mem::take(&mut self.unnamed).into_iter().enumerate()
        {
            let Some(keys) = keys_of(index).filter(|_| report != u32::MAX) else {
                continue;
            };
            first.noted(keys, report as usize);
            let query_of = |query: u32| match query {
                u32::MAX => usize::MAX,
                query => query as usize,
            };
            if let Some(&key) = keys.display.first().filter(|_| displays) {
                let described = &mut first.displays_mut().described;
                let firsts = described.entry(key).or_insert([DescribedFirst::NONE; 2]);
                for (first, [possible, sure]) in firsts.iter_mut().zip(lookups) {
                    first.possible = first.possible.min(query_of(possible));
                    first.sure = first.sure.min(query_of(sure));
                }
            }
        }
        for (query, index, looked) in reported {
            if let Some(keys) = keys_of(index as usize) {
                first.noted(keys, query);
                if displays {
                    first.note_described(keys, query, looked);
                }
            }
        }
    }
}

/// The finds that one scope of a call notes ([`FoundShown`]): its pairs of a searched query and a
/// database sequence, by either kind of id, and its description lines that write a found query's
/// title. The Bioseqs made and the scopes' readings of their queries are the call's
/// (`FoundShown::made`, `holders`): a query's Bioseq is made of its record alone.
#[derive(Clone, Debug, Default)]
pub(crate) struct ScopeNotes {
    pairs: rustc_hash::FxHashMap<(usize, u32), Arc<FoundBioseq>>,
    /// The pairs of a searched query and a database sequence that the query's scope finds by a
    /// generated id (`query_batch::GeneratedQueries::found`, noted by `check`); those whose
    /// caller gives the found query's record also have its Bioseq in `pairs`
    /// ([`FoundShown::note_generated_to`]).
    generated: rustc_hash::FxHashSet<(usize, u32)>,
    /// Every noted pair of both kinds (`pairs` and `generated`) by the database sequence's
    /// ordinal id, which answers in O(1) expected time which queries find a sequence without a
    /// walk of all pairs ([`FoundShown::finds`], [`FoundShown::finds_in`]).
    by_ordinal: rustc_hash::FxHashMap<u32, FoundQueries>,
    /// By the searched query of the run and the ordinal id of a reported sequence whose display
    /// id (not its Seq-align id) the scope of that query finds as a query: that query's Bioseq,
    /// whose title the sequence's description line writes ([`FoundShown::note_described`], line
    /// RG item X7-3). Apart from `pairs` and `by_ordinal`: the sequence's heading, `Length=`,
    /// rows and loads stay its own.
    described: rustc_hash::FxHashMap<(usize, u32), Arc<FoundBioseq>>,
    /// By the searched query of the run and the ordinal id of a reported sequence that the keys of
    /// that query's batch find a query for, where the reports write the sequence itself all the
    /// same ([`HiddenFind::AsItself`]) and its display id is its Seq-align id: the description
    /// line's lookup by that id is the same one ([`FoundFrom::writes_itself`]).
    as_itself: rustc_hash::FxHashSet<(usize, u32)>,
    /// As `described`, for the sequence's SAM records ([`DisplayLookup::Rows`]): that query's
    /// Bioseq, whose length and letters they write under the sequence's own id. Apart from
    /// `described`: the two lookups may come first at different reports of a run.
    rows: rustc_hash::FxHashMap<(usize, u32), Arc<FoundBioseq>>,
    /// The pairs of `pairs` whose query repeats the Seq-id of an earlier record of its scope
    /// (`query_batch::RepeatQuery`) and whose Bioseq is that record's, the one that the scope finds
    /// for the query's own Seq-id too ([`FoundShown::own_id_holder`]): the query's own Bioseq
    /// ([`FoundShown::of_with_own_in`]). Empty in a run without such a query.
    own_by_repeat: rustc_hash::FxHashSet<(usize, u32)>,
}

/// Why [`FoundShown::note_found`] does not note a sequence that the scope finds as a query: the
/// caller keeps LOSAT's refusal of it (`common::database::refuse_id_of_a_query`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum NotNoted {
    /// No query of the span holds the keys (its searched queries, and for a display id the
    /// records that a `-query_loc` range skips, `SeenRun::skipped`), or several do, or the one
    /// that holds them weakly, or by a name-only text id, is not one that NCBI's exact rule
    /// surely takes (`relation::weak_match_holds`).
    NoHolder,
    /// LOSAT does not write the holder's tabular ids as NCBI (`FoundBioseq::of_query`).
    Refused,
    /// LOSAT does not make the titles of the holder's whole Bioseq that a report of the run reads:
    /// its reason, after "a PSSM query" ([`QueryRecordRef::unmade_titles`]), which the refusal
    /// names ([`untitled_effect`]).
    Untitled(&'static str),
}

impl FoundShown {
    /// Whether no reported sequence is found as a query (by a `-parse_deflines` id or a
    /// generated id).
    pub fn is_empty(&self) -> bool {
        self.notes.is_empty()
    }

    /// The query Bioseq that the scope of the run's searched query `query` finds for the database
    /// sequence `ordinal`, where it finds one (the tests' view of the call's notes; the reports
    /// read [`FoundFrom::of`]).
    #[cfg(test)]
    pub fn of(&self, query: usize, ordinal: u32) -> Option<&FoundBioseq> {
        self.notes.of(query, ordinal)
    }

    /// The notes that a report keeping the scope `scope` reads (`FoundWriters::span_of`): the
    /// run's where the call keeps them apart ([`FoundShown::run_notes`]), else the call's.
    fn notes_of(&self, scope: crate::blastinput::query_batch::QueryScopeSpan) -> &ScopeNotes {
        match (&self.run_notes, scope) {
            (Some(run), crate::blastinput::query_batch::QueryScopeSpan::Run) => run,
            _ => &self.notes,
        }
    }

    /// Whether the call keeps the run's scope's notes apart from one batch's
    /// ([`FoundShown::run_notes`]): a report then reads the notes of the scope that it keeps
    /// ([`FoundFrom::in_scope`]), and so does every reader of a report's finds (its rows, their
    /// counts and checks: `blastp::blast_engine`'s record sets, [`FoundShown::views_read`]).
    pub(crate) fn keeps_scopes_apart(&self) -> bool {
        self.run_notes.is_some()
    }

    /// The views (numbered from the run's first searched query, [`FoundShown::numbered_from`]) of
    /// the notes that the reports of `writers` for which `reads` holds read in a database search,
    /// one per notes: the call's alone where it keeps one scope's notes, else those of each scope
    /// that such a report keeps (`FoundWriters::span_of`, [`FoundFrom::in_scope`]). The one
    /// reading of "which notes a format reads" for a check that a walk runs beside [`check`] on
    /// its writers (TBLASTX's rows past a found query's end, review rv2011b M1).
    pub(crate) fn views_read<'s>(
        &'s self,
        writers: &FoundWriters<'_>,
        reads: impl Fn(&FoundWriter<'_>) -> bool,
    ) -> impl Iterator<Item = FoundFrom<'s>> + 's {
        use crate::blastinput::query_batch::QueryScopeSpan;
        let read = |run: bool| {
            writers.writers.iter().enumerate().any(|(format, writer)| {
                reads(writer) && (writers.span_of(format, false) == QueryScopeSpan::Run) == run
            })
        };
        let apart = self.keeps_scopes_apart();
        let (batch, run) = (read(false), read(true));
        [
            (QueryScopeSpan::Batch, batch || (run && !apart)),
            (QueryScopeSpan::Run, run && apart),
        ]
        .into_iter()
        .filter(|&(_, read)| read)
        .map(move |(scope, _)| self.numbered_from(0).in_scope(scope))
    }

    /// The notes that `check` reads for a walk whose notes go `to` ([`NoteTo`]).
    fn notes_at(&self, to: NoteTo) -> &ScopeNotes {
        match (&self.run_notes, to) {
            (Some(run), NoteTo::RunNotes) => run,
            _ => &self.notes,
        }
    }

    // NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:283-310, 513
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2295-2314
    /// Whether the run's scope's notes ([`FoundShown::run_notes`], outfmt 5's) and the call's
    /// (one batch's) take other letters for the run's searched query `query` and the database
    /// sequence `ordinal`, whose own letters are `sequence()` ([`found_letters`]): Bioseqs of other
    /// letters, or a found query's Bioseq in one whose letters are not the whole sequence's, which
    /// the other takes (an earlier batch's query that is the sequence's own record has them). NCBI
    /// makes psiblast's next PSSM inside the round loop with the one scope of the command line,
    /// which it resets only after the query's last round and not at all for outfmt 5: each format's
    /// command line alone reads its own scope's find. `false` where the call keeps one scope's
    /// notes.
    fn scopes_take_other_letters(
        &self,
        query: usize,
        ordinal: u32,
        sequence: impl FnOnce() -> Option<Vec<u8>>,
    ) -> bool {
        let Some(run) = self.run_notes.as_deref() else {
            return false;
        };
        match (run.of(query, ordinal), self.notes.of(query, ordinal)) {
            (None, None) => false,
            (Some(run), Some(batch)) => run.letters() != batch.letters(),
            (Some(found), None) | (None, Some(found)) => {
                let whole = compare_found_letters(
                    found.letters(),
                    found.length(),
                    sequence().as_deref(),
                    &[0..found.length()],
                );
                !(whole.length && whole.aligned)
            }
        }
    }

    /// Whether one of the run's scope's notes (outfmt 5's) and the call's (one batch's) alone finds a
    /// query for the database sequence `ordinal` of the run's searched query `query`.
    fn in_one_scope_alone(&self, query: usize, ordinal: u32) -> bool {
        (self.run_notes.as_deref()).is_some_and(|run| {
            run.of(query, ordinal).is_some() != self.notes.of(query, ordinal).is_some()
        })
    }

    /// Where `check`'s walk notes the finds of the sequence `named` for the reports `writers`
    /// ([`NoteTo`], decision KB-65-PERFMT): a walk that notes each scope apart
    /// (`FoundWriters::split`, of one scope's formats, [`check`]) into its scope's notes, the run's
    /// made at the first such walk from the call's notes as they stood; another walk into the
    /// call's notes, and also into the run's where the call keeps them and the walk keeps the
    /// run's scope (a later batch's walk, whose union passes: its scopes take the same finds). A
    /// `-subject` record's scope is the run's in every format: its notes are the call's.
    fn notes_to(&mut self, named: Named<'_>, writers: Option<&FoundWriters<'_>>) -> NoteTo {
        let (Named::Database(_), Some(writers)) = (named, writers) else {
            return NoteTo::Notes;
        };
        if writers.split {
            if self.run_notes.is_none() {
                self.run_notes = Some(Box::new(self.notes.clone()));
            }
            return if writers.keeps_batch_scope() {
                NoteTo::Notes
            } else {
                NoteTo::RunNotes
            };
        }
        if self.run_notes.is_some() && writers.keeps_run_scope() {
            NoteTo::Both
        } else {
            NoteTo::Notes
        }
    }

    /// Calls `note` on each notes that `to` names, with `value`: moved into the one target, cloned
    /// only where both notes take it ([`NoteTo::Both`]), so that the ordinary path notes a find as
    /// before the scopes were kept apart (review rv2011b L1).
    fn note_in<T: Clone>(
        &mut self,
        to: NoteTo,
        value: T,
        mut note: impl FnMut(&mut ScopeNotes, T),
    ) {
        let run = match to {
            NoteTo::Notes => None,
            NoteTo::RunNotes | NoteTo::Both => self.run_notes.as_deref_mut(),
        };
        match (to, run) {
            (NoteTo::Both, Some(run)) => {
                note(run, value.clone());
                note(&mut self.notes, value);
            }
            (NoteTo::RunNotes, Some(run)) => note(run, value),
            (NoteTo::RunNotes, None) => {}
            _ => note(&mut self.notes, value),
        }
    }

    /// [`FoundShown::of_with_own_in`] of the call's notes (the tests' view; the reports read
    /// [`FoundFrom::of_with_own`]).
    #[cfg(test)]
    pub fn of_with_own(&self, query: usize, ordinal: u32) -> Option<(&FoundBioseq, bool)> {
        self.of_with_own_in(&self.notes, query, ordinal)
    }

    // NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnseq.cpp:213-262
    /// The query Bioseq that the notes `notes` (one scope's, [`FoundShown::notes_of`]) hold for
    /// the searched query `query` and the database sequence `ordinal`, with whether it is that
    /// query's own (line RG item X7-3): the Bioseq that the scope finds for the query's own
    /// Seq-id, which `CAlnMix` tells apart from the others by its handle, so that the
    /// query-anchored section of that query has it on both rows
    /// (`query_anchored::Hsps::set_query_bioseq`). It is the one made for the query (`made`), or
    /// for a query that repeats the Seq-id of an earlier record of its scope that record's
    /// (`ScopeNotes::own_by_repeat`).
    fn of_with_own_in<'s>(
        &'s self,
        notes: &'s ScopeNotes,
        query: usize,
        ordinal: u32,
    ) -> Option<(&'s FoundBioseq, bool)> {
        let found = notes.pairs.get(&(query, ordinal))?;
        let own = matches!(self.made.get(&query), Some(Some(own)) if Arc::ptr_eq(found, own))
            || (!notes.own_by_repeat.is_empty() && notes.own_by_repeat.contains(&(query, ordinal)));
        Some((Arc::as_ref(found), own))
    }

    /// The view of a call whose queries are the run's searched queries from `first`: of these
    /// finds, and of the description lines that write a found query's title
    /// ([`FoundFrom::described_query`], which a run with no find may hold alone).
    pub fn numbered_from(&self, first: usize) -> FoundFrom<'_> {
        let any = |notes: &ScopeNotes| {
            !notes.is_empty()
                || notes.describes_any()
                || !notes.rows.is_empty()
                || !notes.as_itself.is_empty()
        };
        let asks = any(&self.notes) || self.run_notes.as_deref().is_some_and(any);
        FoundFrom {
            seen: asks.then_some(self),
            first,
            end: usize::MAX,
            scope: crate::blastinput::query_batch::QueryScopeSpan::Batch,
        }
    }

    /// Whether the scope of some query of the run finds a query for the database sequence
    /// `ordinal` (a noted pair of any query, by either kind of id): NCBI's data loader may then
    /// not load it, so the lines of its record may not hold ids for others
    /// (`common::database::ShownHolders::shown`).
    pub fn finds(&self, ordinal: u32) -> bool {
        self.finds_in(0..usize::MAX, ordinal)
    }

    /// Whether the scope of some searched query of the run in `queries` finds a query for the
    /// database sequence `ordinal` (a noted pair, by either kind of id): for a batch's searched
    /// queries, whether the batch's scope finds one before NCBI's BLAST database data loader is
    /// asked (`common::database::PrefetchQueries::finds`, the run's record of a batch's loads).
    #[inline(never)]
    pub fn finds_in(&self, queries: std::ops::Range<usize>, ordinal: u32) -> bool {
        self.notes.finds_in(queries, ordinal)
    }

    /// Notes the pair of the run's searched query `query` and the database sequence `ordinal`
    /// whose Bioseq the scope finds as `found` (the occurrences of psiblast `-phi_pattern`,
    /// [`FoundFrom::of_occurrences`]).
    fn add_pair(&mut self, query: usize, ordinal: u32, found: Arc<FoundBioseq>) {
        self.notes.add_pair(query, ordinal, found);
    }

    /// [`FoundFrom::scope_finds`] of the call's notes, by the run's searched queries `queries`
    /// (the tests' view).
    #[cfg(test)]
    pub fn scope_finds(
        &self,
        queries: impl IntoIterator<Item = usize>,
        ordinal: u32,
    ) -> ScopeFinds {
        self.notes.scope_finds(queries, ordinal)
    }

    /// [`FoundShown::note_generated_to`] the call's notes (the tests' notes).
    #[cfg(test)]
    pub fn note_generated(
        &mut self,
        (query, ordinal): (usize, u32),
        found: Option<QueryRecordRef<'_>>,
        protein: bool,
    ) -> bool {
        self.note_generated_to(NoteTo::Notes, (query, ordinal), found, protein)
    }

    /// Notes that the scope of the run's searched query `query` finds a query for the database
    /// sequence `ordinal` by a generated id (`query_batch::GeneratedQueries::found`, `check`),
    /// with that query's Bioseq (line RG item X7-2b) where the caller gives its record `found`
    /// (`GeneratedQueries::found_record`), a protein query where `protein`; into the notes that
    /// `to` names ([`NoteTo`]). Returns whether the pair holds that Bioseq: `false` without a
    /// record, and where LOSAT does not make the titles of the query's whole Bioseq that a report
    /// of the run reads ([`QueryRecordRef::titles_read`]).
    fn note_generated_to(
        &mut self,
        to: NoteTo,
        (query, ordinal): (usize, u32),
        found: Option<QueryRecordRef<'_>>,
        protein: bool,
    ) -> bool {
        self.note_in(to, (), |notes, ()| {
            notes.generated.insert((query, ordinal));
            notes.note_ordinal(ordinal, query);
        });
        // No pair where LOSAT does not make the query's titles that a report reads: `check`
        // gives the effects of a generated-id find without a kept Bioseq.
        let Some(found) = found.filter(|found| !found.reads_unmade_titles()) else {
            return false;
        };
        let made = match self.made_generated.get(found.local_id) {
            Some(made) => made.clone(),
            None => {
                let made = FoundBioseq::of_generated(found, protein).map(Arc::new);
                self.made_generated
                    .insert(found.local_id.into(), made.clone());
                made
            }
        };
        let Some(made) = made else {
            return false;
        };
        self.note_in(to, made, |notes, made| {
            notes.pairs.insert((query, ordinal), made);
        });
        true
    }

    /// Notes that the scope of the run's searched query `query` (whose span of searched queries
    /// is `span`, `QueryScopes::span_of`) finds a query for the database sequence `ordinal`,
    /// whose keys are `keys` (`ParsedSubject::reported_keys`) and Seq-align id `reported`: the one
    /// searched query of the span that the scope finds by the Seq-align id itself
    /// (`QueryIndex::found`), or weakly where NCBI's exact rule of the pair takes one of the
    /// query's ids (`relation::weak_match_holds`; the weak keys are a superset of it: review 1 of
    /// line XT item X7-2a-1, B1, decision XT-X7-2b-2), as for a find by a name-only text id
    /// (decision XT-115-5). `record(h)` is
    /// the run's searched query `h` for each `h` of `known` (the queries the caller has; an end
    /// of `usize::MAX`: to the run's last searched query, past which it is `None`), a protein
    /// query where `protein`. `Err` where it is not noted ([`NotNoted`]): also where `known`
    /// does not hold the whole span (a query that the caller does not have could hold the id).
    #[cfg(test)]
    #[allow(clippy::too_many_arguments)]
    pub fn note<'r>(
        &mut self,
        query: usize,
        ordinal: u32,
        reported: (
            &crate::seqid::relation::ReportedKeys,
            &crate::seqid::model::ParsedSeqId,
        ),
        span: std::ops::Range<usize>,
        known: std::ops::Range<usize>,
        record: impl Fn(usize) -> Option<QueryRecordRef<'r>>,
        protein: bool,
    ) -> Result<(), NotNoted> {
        self.note_found(
            (query, None),
            ordinal,
            reported,
            None,
            (span, known, std::convert::identity),
            (record, None),
            protein,
            (OfSeveral::FirstAdded, NoteTo::Notes),
        )
        .map(|_| ())
    }

    /// Notes a `-parse_deflines` find with the scope's own weakness (`expected_weak`: from
    /// `QueryScopes::of_query(query).found(keys)` in `check`, none where that scope finds a later
    /// batch's query, which the walk does not hold): rejects a mismatch where `holders`
    /// finds an own-id query past `scope` (`true` vs `false`, review 2 of line XT item X7-2a-1,
    /// N3) or finds a searched query weakly when `scope` found a skipped query by its own id
    /// (`false` vs `true`). A find of several records: as `several` says ([`OfSeveral`]); noted
    /// into the notes that `to` names ([`NoteTo`]). `repeat`: where the query repeats the Seq-id
    /// of an earlier record of its scope (`QueryScopes::repeat`), the span of that scope, in which
    /// its own Seq-id's Bioseq is looked up ([`Self::own_id_holder`]).
    ///
    /// The scope is asked once for the find; only where it finds several records weakly
    /// (`Found::Several { weak: true }`, the versions of an unversioned id), it is asked again
    /// among those that NCBI's scope holds at the sequence's first lookup, the span that `first_lookup`
    /// gives of `span` (`FirstReports::held_span`: from the span's first to the end of the batch of
    /// the run's first searched query whose report holds the sequence), in which
    /// [`Self::span_holder`] takes its pick of several by the one rule of item b5-2 (decision
    /// KB-84-2011-B1 of line RG-KB). Where none of those finds the sequence, NCBI keeps the
    /// sequence itself, which [`check`] refuses (nothing is noted there). outfmt 5 of psiblast
    /// (one query a batch) and of deltablast with `-num_iterations` above 1 (one query a batch,
    /// `deltablast_app.cpp:236-240`) writes `gb|KCW91004.1|` at both queries of a file with `.1`
    /// then `.2`, and `.2` at both of one with `.2` then `.1`; deltablast's `-num_iterations` 1 of
    /// one batch of both writes `.2` (probes p1, p4, d1 and d3 of `m83/fx2011o/probe_n`). A find of
    /// several by the id itself (`weak: false`, a file that repeats an id) keeps the whole span:
    /// NCBI's reader takes such a file and reads the repeat as an interval of the earlier record;
    /// where the repeat is longer than that record the search fails (deltablast's probe d2 exits
    /// with status 3, and so does LOSAT; psiblast's p5 to p7 crash, where LOSAT refuses). A single
    /// find keeps the span too: the first lookup's rule for a single find of a later batch than the
    /// first report's is line RG-XT's (item X7-2h).
    ///
    /// A query that NCBI's scope holds apart from the earlier one that LOSAT reads it as a repeat of
    /// ([`QueryRecordRef::is_apart`]) is not written, but where the id was bound to a query before:
    /// at the first lookup, in a batch before its own (outfmt 5), or by BLASTN's DUST. NCBI then
    /// finds that query by the later one's own id too, as LOSAT does. So where the range skips the
    /// later one. Where the reports show nothing that tells the queries apart ([`HiddenParts`]), it is
    /// written, and of several of which LOSAT does not tell which one NCBI takes the first
    /// ([`Self::alike_holder`]); but not for a query that is itself shown as an earlier one
    /// ([`Self::is_shown_as_other`]).
    ///
    /// Gives the query noted, as [`Self::span_holder`] numbers it, and whether it is one of several.
    #[allow(clippy::too_many_arguments)]
    fn note_found<'r>(
        &mut self,
        (query, repeat): (usize, Option<std::ops::Range<usize>>),
        ordinal: u32,
        (keys, reported): (
            &crate::seqid::relation::ReportedKeys,
            &crate::seqid::model::ParsedSeqId,
        ),
        expected_weak: Option<bool>,
        (span, known, first_lookup): (
            std::ops::Range<usize>,
            std::ops::Range<usize>,
            impl Fn(std::ops::Range<usize>) -> std::ops::Range<usize>,
        ),
        (record, skipped): (
            impl Fn(usize) -> Option<QueryRecordRef<'r>>,
            Option<SkippedOf<'_, 'r>>,
        ),
        protein: bool,
        (several, to): (OfSeveral, NoteTo),
    ) -> Result<(usize, bool), NotNoted> {
        use crate::seqid::relation::Found;
        let first = span.start;
        let held = (&record, skipped);
        let holders = self.span_holders(span.clone(), known.clone(), held)?;
        let found = holders.index.found(keys);
        let taken = match found {
            Some(Found::Several { weak: true }) => {
                let span = first_lookup(span.clone());
                self.span_holder(span, known.clone(), held, several, |holders| {
                    (holders.found(keys), reported)
                })
            }
            found => holders.taken((found, reported), held, several),
        };
        let first_added = several == OfSeveral::FirstAdded;
        if taken.is_err()
            && matches!(found, Some(Found::Several { .. }))
            && self.holds_unmarked_repeat(reported, (span.clone(), known.clone()), held)
        {
            return Err(NotNoted::NoHolder);
        }
        let alike = match (found, taken) {
            (Some(Found::Several { weak }), Err(_)) if first_added => self
                .alike_holder(reported, (span.clone(), known.clone()), held)
                .map(|holder| (holder, weak)),
            _ => None,
        };
        let other_weak = |weak| expected_weak.is_some_and(|scope_weak| scope_weak != weak);
        if taken.is_ok_and(|(_, weak)| other_weak(weak)) {
            return Err(NotNoted::NoHolder);
        }
        let of = |holder| holder_record(holder, first, &record, skipped);
        // No record that the range skips repeats another: none is read again for it.
        let apart = taken.is_ok_and(|(holder, _)| {
            holder < SKIPPED_HOLDER && of(holder).is_some_and(QueryRecordRef::is_apart)
        });
        let shown = alike.map_or(taken, Ok);
        let mut made = shown.and_then(|taken| {
            let made = self.holder_bioseq(taken, reported, &of, protein)?;
            Ok((taken.0, made))
        });
        if first_added
            && (apart || alike.is_some())
            && self.is_shown_as_other(query, (span.clone(), known.clone()), held)
        {
            made = Err(NotNoted::NoHolder);
        }
        // A record that the range skips, beside queries of its accession and version that were there at
        // the first lookup, in a batch before the query's: those took the id then.
        let several_own = matches!(found, Some(Found::Several { weak: false }));
        let skipped_later = several_own
            && first_lookup(span.clone()).end <= query
            && made
                .as_ref()
                .is_ok_and(|&(holder, _)| holder >= SKIPPED_HOLDER);
        let refused = made.is_err() && (apart || taken.is_err());
        let mut bound_before = first_added && (skipped_later || refused);
        let mut by_dust = false;
        // So the later of several queries of the id that LOSAT writes: one whose record is the earlier
        // one's but for its ids, and in BLASTN's outfmt 5 one of a later batch, whose record is its own.
        if bound_before || first_added && (apart || several_own) {
            let looked_up = first_lookup(span.clone());
            let read_later =
                |(holder, _): (usize, bool)| holder < SKIPPED_HOLDER && holder >= looked_up.end;
            let refused = refused || taken.is_ok_and(read_later);
            let read_by_then = taken.is_ok_and(|(holder, _)| holder < looked_up.end);
            // Not where a report before the query's batch looked the id up and found none.
            let dusted = (read_by_then || taken.is_err())
                .then(|| self.dusts_first(reported, (span, known.clone()), held))
                .flatten()
                .filter(|&holder| holder < looked_up.end);
            by_dust = dusted.is_some();
            let bound = match dusted {
                Some(holder) => Ok((holder, true)),
                None if read_by_then => Err(NotNoted::NoHolder),
                None => self.span_holder(looked_up, known.clone(), held, several, |holders| {
                    (holders.found(keys), reported)
                }),
            };
            let another = |bound: (usize, bool)| taken != Ok(bound);
            if refused || bound.is_ok_and(another) {
                bound_before = true;
                made = bound.and_then(|bound| {
                    let made = self.holder_bioseq(bound, reported, &of, protein)?;
                    Ok((bound.0, made))
                });
            }
        }
        let (holder, made) = made?;
        let of_several = matches!(found, Some(Found::Several { .. }));
        // Bound to an earlier query, the id is that query's in the query's own Seq-loc too, and by
        // DUST every id of its accession and version.
        let binds_own = |own: QueryRecordRef<'_>| {
            if by_dust {
                let own = own.seq_loc_id();
                own.zip(of(holder))
                    .is_some_and(|(own, bound)| dust_binds(bound.bioseq_ids(), own))
            } else {
                own.is_looked_up_by(reported)
            }
        };
        let own_by_repeat = match repeat {
            Some(_) if bound_before && record(query).is_some_and(binds_own) => holder != query,
            Some(scope) if holder != query => {
                self.own_id_holder(query, scope, known, (&record, skipped))? == holder
            }
            _ => false,
        };
        self.note_in(to, made, |notes, made| {
            notes.add_pair(query, ordinal, made);
            if own_by_repeat {
                notes.own_by_repeat.insert((query, ordinal));
            }
        });
        Ok((holder, of_several))
    }

    /// A query of `span` that the id `id` finds, where the reports show nothing that tells the queries
    /// that it finds apart ([`HiddenParts`]): they have one accession and version, the first of them, or
    /// for the description lines one title, the first searched one. NCBI takes the first added of a
    /// handle, so a later query of the same handle is none of them.
    fn alike_holder<'r>(
        &mut self,
        id: &crate::seqid::model::ParsedSeqId,
        (span, known): (std::ops::Range<usize>, std::ops::Range<usize>),
        held: (
            &impl Fn(usize) -> Option<QueryRecordRef<'r>>,
            Option<SkippedOf<'_, 'r>>,
        ),
    ) -> Option<usize> {
        let hidden = self.hidden;
        if hidden.ids == HiddenIds::None {
            return None;
        }
        let start = span.start;
        let holders = self
            .span_holders(span, known, held)
            .ok()?
            .of_class(id, held);
        let mut handles = rustc_hash::FxHashSet::default();
        let mut first = None;
        let mut first_title = None;
        for holder in holders {
            let query = holder_record(holder, start, held.0, held.1)?;
            let found = |held: &&_| crate::seqid::relation::scope_finds(held, id);
            for held in query.bioseq_ids().iter().filter(found) {
                let handle = crate::seqid::relation::exact_handle_key(held);
                if handle.is_some_and(|handle| !handles.insert(handle)) {
                    continue;
                }
                let own = query.believed?;
                if hidden.all_ids {
                    // A title that NCBI makes of a Bioseq without one does not show a text id.
                    if query.title.is_empty() && held.textseq().is_none()
                        || *first_title.get_or_insert(query.title) != query.title
                        || !hidden.hides(own.apart)
                    {
                        return None;
                    }
                    if (first.as_ref()).is_none_or(|&(first, _)| first >= SKIPPED_HOLDER) {
                        first = Some((holder, None));
                    }
                    continue;
                }
                let text = held.textseq()?;
                let gi = (hidden.ids == HiddenIds::Names).then_some(own.gi);
                let accession = text.accession.as_ref()?.to_ascii_uppercase();
                let shown = Some((accession, text.version, gi));
                let (_, of_first) = first.get_or_insert_with(|| (holder, shown.clone()));
                if holder >= SKIPPED_HOLDER || *of_first != shown || !hidden.hides(own.apart) {
                    return None;
                }
            }
        }
        first.map(|(holder, _)| holder)
    }

    /// Whether the query `holder` is among the ends of NCBI's walk of the queries of `span` that the id
    /// `id` matches, which lie in the order of memory addresses (`relation::weak_match_ends`).
    fn walk_may_end_at<'r>(
        &mut self,
        holder: usize,
        id: &crate::seqid::model::ParsedSeqId,
        (span, known): (std::ops::Range<usize>, std::ops::Range<usize>),
        held: (
            &impl Fn(usize) -> Option<QueryRecordRef<'r>>,
            Option<SkippedOf<'_, 'r>>,
        ),
    ) -> bool {
        use crate::seqid::relation::{exact_handle_key, scope_finds, weak_match_ends};
        let start = span.start;
        let Ok(holders) = self.span_holders(span, known, held) else {
            return false;
        };
        let mut handles = rustc_hash::FxHashSet::default();
        let mut found = Vec::new();
        for of in holders.of_class(id, held) {
            let query = holder_record(of, start, held.0, held.1);
            let ids = query.map_or(&[][..], QueryRecordRef::bioseq_ids).iter();
            for of_query in ids.filter(|held| scope_finds(held, id)) {
                if exact_handle_key(of_query).is_none_or(|handle| handles.insert(handle)) {
                    found.push((of_query, of));
                }
            }
        }
        weak_match_ends(&found).contains(&Some(holder))
    }

    /// Whether one of the queries of `span` that the id `id` finds is a Bioseq apart from the first of
    /// them without the mark of it ([`QueryRecordRef::is_apart`]): after the run's first batch BLASTN's
    /// `-outfmt 5` holds the run's queries as they were read, so nothing tells whether that query's own
    /// report, written in the letters of the query that it repeats, is NCBI's.
    fn holds_unmarked_repeat<'r>(
        &mut self,
        id: &crate::seqid::model::ParsedSeqId,
        (span, known): (std::ops::Range<usize>, std::ops::Range<usize>),
        held: (
            &impl Fn(usize) -> Option<QueryRecordRef<'r>>,
            Option<SkippedOf<'_, 'r>>,
        ),
    ) -> bool {
        let start = span.start;
        let Ok(holders) = self.span_holders(span, known, held) else {
            return false;
        };
        let records = holders.holders.iter();
        let records = records.filter_map(|&holder| holder_record(holder, start, held.0, held.1));
        let found = |query: &QueryRecordRef<'_>| {
            let mut ids = query.bioseq_ids().iter();
            ids.any(|held| crate::seqid::relation::scope_finds(held, id))
        };
        let mut finds = records.filter(found);
        finds.next().is_some_and(|first| {
            finds.any(|query| !query.is_apart() && is_another_bioseq(query, first))
        })
    }

    /// Whether the reports show the query `query` of `span` with other letters, or another name, than
    /// NCBI's: those of an earlier query that LOSAT reads it as a repeat of, where NCBI finds a Bioseq
    /// of its own for the id of its Seq-loc ([`Apart`]).
    fn is_shown_as_other<'r>(
        &mut self,
        query: usize,
        (span, known): (std::ops::Range<usize>, std::ops::Range<usize>),
        held: (
            &impl Fn(usize) -> Option<QueryRecordRef<'r>>,
            Option<SkippedOf<'_, 'r>>,
        ),
    ) -> bool {
        let query_record = (held.0)(query);
        let seq_loc_id = query_record.and_then(QueryRecordRef::seq_loc_id);
        let own = query_record.and_then(|query| query.believed);
        let own = own.filter(|own| own.apart != Apart::No);
        let Some((own, seq_loc_id)) = own.zip(seq_loc_id) else {
            return false;
        };
        let hidden = self.hidden;
        let other = |own: &BelievedIds| match own.apart {
            Apart::No => false,
            Apart::Yes(unlike) => {
                let ids = match hidden.reporter_ids {
                    HiddenIds::None => true,
                    HiddenIds::Names => unlike.gi(),
                    HiddenIds::All => false,
                };
                ids || unlike.title() && !hidden.reporter
                    || unlike.length() && !hidden.reporter_length
                    || unlike.letters() == UnlikeLetters::Other && !hidden.reporter_letters
            }
        };
        let Ok(holders) = self.span_holders(span, known, held) else {
            return other(own);
        };
        // NCBI shows it as the first query of the handle of its Seq-loc's id, itself one that LOSAT
        // reads as a repeat or not.
        let earlier = holders.holders.iter().filter(|&&holder| holder < query);
        let bound = earlier
            .filter_map(|&holder| (held.0)(holder))
            .find(|earlier| has_handle_of(earlier.bioseq_ids(), seq_loc_id));
        other(bound.map_or(own, |bound| bound.believed.unwrap_or(own)))
    }

    // NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:3160-3205
    /// The query of `span` that BLASTN's DUST masks ([`DustedQueries::bound_to`]) where it is the
    /// first that the id `id` finds and has the accession and version of every other one that `id`
    /// finds: DUST bound their ids to it at its batch's set-up, before any lookup of theirs, so
    /// whichever of them a lookup of `id` finds is this query. `None` in every other case.
    fn dusts_first<'r>(
        &mut self,
        id: &crate::seqid::model::ParsedSeqId,
        (span, known): (std::ops::Range<usize>, std::ops::Range<usize>),
        held: (
            &impl Fn(usize) -> Option<QueryRecordRef<'r>>,
            Option<SkippedOf<'_, 'r>>,
        ),
    ) -> Option<usize> {
        use crate::seqid::relation::scope_finds;
        let record = |holder| holder_record(holder, span.start, held.0, held.1);
        let dusted = self.dusted.of(span.start)?;
        let bound = dusted.bound_to(id, span.end, held.0).ok()??;
        let binds = record(bound)?.bioseq_ids();
        let holders = &self.span_holders(span.clone(), known, held).ok()?.holders;
        let mut finds = holders.iter().filter(|&&holder| {
            let ids = record(holder).map_or(&[][..], QueryRecordRef::bioseq_ids);
            ids.iter().any(|held| scope_finds(held, id))
        });
        let first = finds.next() == Some(&bound);
        let binds_all = |&holder: &usize| {
            let ids = record(holder).map_or(&[][..], QueryRecordRef::bioseq_ids);
            let mut found = ids.iter().filter(|held| scope_finds(held, id));
            found.all(|held| dust_binds(binds, held))
        };
        (first && finds.all(binds_all)).then_some(bound)
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_fasta_input.cpp:395, 458-460
    /// Notes that the scope of the run's searched query `query` finds for the database sequence
    /// `ordinal` the input record `item` of the run, `record`, whole under `-query_loc` as NCBI's
    /// reader adds it to its scope, which is the sequence's own record
    /// ([`own_record_of_another_batch`]): that query's Bioseq, whose letters the rows read as the
    /// sequence's. `false`, with nothing noted, where LOSAT does not make it (its titles or its
    /// tabular ids).
    fn note_own_record(
        &mut self,
        to: NoteTo,
        (query, ordinal): (usize, u32),
        (item, record): (usize, QueryRecordRef<'_>),
        protein: bool,
    ) -> bool {
        if record.reads_unmade_titles() {
            return false;
        }
        // Keyed as a record that a range skips: by its number among the run's input records.
        let made = self
            .made
            .entry(SKIPPED_HOLDER.saturating_add(item))
            .or_insert_with(|| FoundBioseq::of_query(record, protein).map(Arc::new))
            .clone();
        let Some(made) = made else {
            return false;
        };
        self.note_in(to, made, |notes, made| notes.add_pair(query, ordinal, made));
        true
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_fasta_input.cpp:462-463
    // NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnseq.cpp:226-258
    /// The holder (as [`Self::span_holder`] numbers them) that NCBI's scope finds for the own
    /// Seq-id of the searched query `query`, the best choice of its ids, which its Seq-loc and its
    /// Seq-aligns' query row carry: for a query that repeats an earlier record's Seq-id
    /// (`query_batch::RepeatQuery`), that record, the first added ([`SpanHolders::first_added`]);
    /// every other query finds itself and is not asked. `CAlnMix` keys a row's sequence by the
    /// Bioseq so found, so a reported sequence that the scope finds as the same record has the
    /// query's own Bioseq. `Err` where the rule does not determine it: the caller then notes no
    /// find and LOSAT's refusal stays.
    #[cold]
    fn own_id_holder<'r>(
        &mut self,
        query: usize,
        span: std::ops::Range<usize>,
        known: std::ops::Range<usize>,
        (record, skipped): (
            &impl Fn(usize) -> Option<QueryRecordRef<'r>>,
            Option<SkippedOf<'_, 'r>>,
        ),
    ) -> Result<usize, NotNoted> {
        let own = record(query)
            .and_then(QueryRecordRef::seq_loc_id)
            .ok_or(NotNoted::NoHolder)?;
        self.span_holders(span, known, (record, skipped))?
            .first_added(own, (record, skipped))
            .ok_or(NotNoted::NoHolder)
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:433, 497-498
    /// Notes the query of `span` whose Bioseq NCBI's scope finds by the display id of the reported
    /// sequence `ordinal` (`display`, `ParsedSubject::display_other_id`; reported by the searched
    /// query `query`; its scope keys `keys`, `ParsedSubject::reported_keys`; `span`, `known`,
    /// `record` and `protein` as [`FoundShown::note_found`]'s): the description line (outfmt 0 to
    /// 4) looks its title up again by that id and writes that query's title, the line's id and
    /// the sequence's heading, `Length=` and rows staying the sequence's own (line RG item X7-3,
    /// [`FoundFrom::described_query`]). The query may be a record of the span's scope that a
    /// `-query_loc` range skips (`skipped`, `SeenRun::skipped`): NCBI's scope holds it as a
    /// searched one, and the line writes its title (item X7-3 b-6b, probe `b6b/pr`). Not where the display id is the Seq-align id's
    /// (`ParsedSubject::display_other_id`), where the scope finds the Seq-align id itself (the
    /// found query is then written whole, [`FoundFrom::of`]), nor where it does not note a
    /// Seq-align id's find ([`NotNoted`]: several queries as [`OfSeveral`] says, a weak
    /// find that NCBI's exact rule does not surely take; several under `several`
    /// [`OfSeveral::FirstAdded`] give the first added, item b5-2 of line RG-KB, or the earlier one
    /// that BLASTN's DUST bound the id to, [`Self::dusts_first`]). Noted into the
    /// notes that `to` names ([`NoteTo`]). The callers pass a `display`; only the tests pass none.
    pub(crate) fn note_described<'r>(
        &mut self,
        (query, ordinal): (usize, u32),
        (display, keys): (
            Option<&crate::seqid::model::ParsedSeqId>,
            &crate::seqid::relation::ReportedKeys,
        ),
        (span, known): (std::ops::Range<usize>, std::ops::Range<usize>),
        (record, skipped): (
            impl Fn(usize) -> Option<QueryRecordRef<'r>>,
            Option<SkippedOf<'_, 'r>>,
        ),
        protein: bool,
        (lookup, to): (DisplayLookup, NoteTo),
    ) -> Result<(), NotNoted> {
        let Some(display) = display else {
            return Err(NotNoted::NoHolder);
        };
        let first = span.start;
        let several = OfSeveral::FirstAdded;
        let held = (&record, skipped);
        let holders = self.span_holders(span.clone(), known.clone(), held)?;
        let found = holders.index.display_found(keys);
        let taken = holders.taken((found, display), held, several);
        let record = |holder| holder_record(holder, first, &record, skipped);
        // Where LOSAT does not write the first added, DUST may have bound the id to an earlier query.
        let written = |&(holder, _): &(usize, bool)| {
            holder < SKIPPED_HOLDER && !record(holder).is_some_and(QueryRecordRef::is_apart)
        };
        let holder = match taken.as_ref().is_ok_and(written) {
            true => taken?,
            false => {
                let bound = self.dusts_first(display, (span.clone(), known.clone()), held);
                match bound {
                    Some(bound) => (bound, true),
                    None => taken.or_else(|refused| {
                        let alike = self.alike_holder(display, (span, known), held);
                        let weak = found.is_some_and(crate::seqid::relation::Found::weak);
                        alike.map(|holder| (holder, weak)).ok_or(refused)
                    })?,
                }
            }
        };
        self.note_display_holder(
            (query, ordinal),
            (holder, display),
            &record,
            protein,
            (lookup, to),
        )
    }

    /// Notes the query `holder` (`span_holder`'s, and whether weakly; `record(holder)` its record)
    /// that the scope finds for the display id `display` of the sequence `ordinal`, which the
    /// searched query `query` reports, for the lookups of the kind `lookup`.
    fn note_display_holder<'r>(
        &mut self,
        (query, ordinal): (usize, u32),
        (holder, display): ((usize, bool), &crate::seqid::model::ParsedSeqId),
        record: &impl Fn(usize) -> Option<QueryRecordRef<'r>>,
        protein: bool,
        (lookup, to): (DisplayLookup, NoteTo),
    ) -> Result<(), NotNoted> {
        if self.notes_at(to).pairs.contains_key(&(query, ordinal)) {
            return Err(NotNoted::NoHolder);
        }
        let made = self.holder_bioseq(holder, display, record, protein)?;
        self.note_in(to, made, |notes, made| {
            let notes = match lookup {
                DisplayLookup::Lines => &mut notes.described,
                DisplayLookup::Rows => &mut notes.rows,
            };
            notes.insert((query, ordinal), made);
        });
        Ok(())
    }

    /// The query whose description title the reported sequence `ordinal` of the searched query
    /// `query` writes ([`FoundShown::note_described`]), if any (the tests' view of the call's
    /// notes; the reports read [`FoundFrom::described_query`]).
    #[cfg(test)]
    pub fn described_query(&self, query: usize, ordinal: u32) -> Option<&FoundBioseq> {
        self.notes.described_query(query, ordinal)
    }

    /// Whether a description line writes a found query's title in the call's notes (the tests'
    /// view; the reports read [`FoundFrom::describes_any`]).
    #[cfg(test)]
    pub fn describes_any(&self) -> bool {
        self.notes.describes_any()
    }

    /// The query of `span` that NCBI's scope finds by `find` of the span's queries (what their
    /// keys find, and the id looked up) ([`SpanHolders`], made at the span's first find and read
    /// on as a later batch's caller has more of them; a searched query by its number, a skipped
    /// record by [`SKIPPED_HOLDER`] and its number), and whether weakly: `Err` where `known` does
    /// not hold the whole span or the scope finds no single query. A find of several records gives
    /// the first added under `several` [`OfSeveral::FirstAdded`], none under
    /// [`OfSeveral::Refused`].
    fn span_holder<'r, 'i>(
        &mut self,
        span: std::ops::Range<usize>,
        known: std::ops::Range<usize>,
        (record, skipped): (
            &impl Fn(usize) -> Option<QueryRecordRef<'r>>,
            Option<SkippedOf<'_, 'r>>,
        ),
        several: OfSeveral,
        find: impl Fn(
            &crate::seqid::relation::QueryIndex,
        ) -> (
            Option<crate::seqid::relation::Found>,
            &'i crate::seqid::model::ParsedSeqId,
        ),
    ) -> Result<(usize, bool), NotNoted> {
        let holders = self.span_holders(span, known, (record, skipped))?;
        let found = find(&holders.index);
        holders.taken(found, (record, skipped), several)
    }

    /// Whether a query of `span` repeats one of the ids of the query that the Seq-align id of the keys
    /// `keys` finds in another handle ([`QueryRecordRef::is_apart`]).
    #[cold]
    fn repeats_found<'r>(
        &mut self,
        keys: &crate::seqid::relation::ReportedKeys,
        (span, known): (std::ops::Range<usize>, std::ops::Range<usize>),
        held: (
            &impl Fn(usize) -> Option<QueryRecordRef<'r>>,
            Option<SkippedOf<'_, 'r>>,
        ),
    ) -> bool {
        use crate::seqid::relation::{Found, OwnKeys, ReportedKeys};
        let first = span.start;
        let Ok(holders) = self.span_holders(span, known, held) else {
            return false;
        };
        let Some(Found::Query { item, .. }) = holders.index.found(keys) else {
            return false;
        };
        let record = |holder: usize| holder_record(holder, first, held.0, held.1);
        let ids = record(holders.holder(item)).map_or(&[][..], QueryRecordRef::bioseq_ids);
        let several = |id: &&_| {
            let found = holders.index.found(&ReportedKeys::of(id, None));
            matches!(found, Some(Found::Several { weak: false }))
        };
        let shared: Vec<OwnKeys> = ids.iter().filter(several).map(OwnKeys::of).collect();
        let repeats = |id: &_| {
            shared
                .iter()
                .any(|own| own.keys() == OwnKeys::of(id).keys())
        };
        !shared.is_empty()
            && (holders.holders.iter().filter_map(|&holder| record(holder)))
                .any(|query| query.is_apart() && query.bioseq_ids().iter().any(repeats))
    }

    /// Whether NCBI's scope surely takes the query `holder` of `span` ([`Self::note_found`]) for the
    /// Seq-align id of `subject`, by more than the keys tell: BLASTN's DUST bound the id to no other,
    /// and no other holds the id's own handle or a better weak one where `holder` has the id's key
    /// alone (`gb|X|NAME` for `gb|X|`, beside a query `gb|X.1|`: [`SpanHolders::first_added`]).
    fn surely_takes<'r>(
        &mut self,
        holder: usize,
        (span, known): (std::ops::Range<usize>, std::ops::Range<usize>),
        held: (
            &impl Fn(usize) -> Option<QueryRecordRef<'r>>,
            Option<SkippedOf<'_, 'r>>,
        ),
        subject: &ParsedSubject,
    ) -> bool {
        use crate::seqid::relation::Found;
        let id = subject.alignment_id();
        let dusted = self.dusted.of(span.start);
        match dusted.map(|dusted| dusted.bound_to(id, span.end, held.0)) {
            None | Some(Ok(None)) => {}
            Some(bound) => return bound == Ok(Some(holder)),
        }
        let Ok(holders) = self.span_holders(span, known, held) else {
            return false;
        };
        match holders.index.found(subject.reported_keys()) {
            Some(Found::Query { weak: false, .. }) => holders.first_added(id, held) == Some(holder),
            _ => true,
        }
    }

    /// What `find` of the queries of `span` finds ([`SpanHolders`], as [`Self::span_holder`]
    /// reads them; a query by its holder's number, never a later batch's): `Err` where `known`
    /// does not hold the whole span.
    fn span_find<'r>(
        &mut self,
        span: std::ops::Range<usize>,
        known: std::ops::Range<usize>,
        (record, skipped): (
            &impl Fn(usize) -> Option<QueryRecordRef<'r>>,
            Option<SkippedOf<'_, 'r>>,
        ),
        find: impl FnOnce(&crate::seqid::relation::QueryIndex) -> Option<crate::seqid::relation::Found>,
    ) -> Result<Option<crate::seqid::relation::Found>, NotNoted> {
        use crate::seqid::relation::Found;
        let holders = self.span_holders(span, known, (record, skipped))?;
        Ok(find(&holders.index).map(|found| match found {
            Found::Query { item, weak } => Found::Query {
                item: holders.holder(item),
                weak,
            },
            other => other,
        }))
    }

    /// The query whose title LOSAT showed before for a display id at the report of the searched query `at`
    /// ([`ShownBefore`]): in the rounds of psiblast and deltablast, whose caller holds the run's
    /// queries, one of all of them, where the range skips none. The reporting query's own is read alone and
    /// kept nowhere: a run asks it at each report of the record, an earlier one's (`at` is the record's
    /// first report or lookup) at each batch again ([`Self::read_pick`]).
    fn before_at(
        &mut self,
        find: DisplayFind<'_>,
        at: usize,
        of: (&crate::blastinput::query_batch::QueryScopes, usize),
        run: &SeenRun<'_, '_>,
    ) -> Option<ShownBefore> {
        let (scopes, query) = of;
        if !scopes.skips_records() && (run.record)(scopes.read_span_of(query).end).is_some() {
            return match find.2 {
                crate::seqid::relation::Found::Query { item, .. } => Some(ShownBefore::one(item)),
                _ => None,
            };
        }
        let span = scopes.read_span_of(at);
        let is_kept = self.first_reports.reported(find.1) == Some(at);
        if is_kept || span != scopes.read_span_of(query) {
            return Some(self.read_pick(find, (at, true), of, run).ok()??.before);
        }
        if let Some(item) = Self::one_read(find, at, scopes, run) {
            return Some(ShownBefore::one(item));
        }
        let (id, keys, _) = find;
        if scopes.takes_none_at(at, &keys.display, &keys.display_weak) {
            return None;
        }
        self.read_on(&span);
        let held = (&run.record, run.skipped);
        let holders = self.span_holders(span, run.known.clone(), held).ok()?;
        Some(holders.lookup(id, keys, held)?.before)
    }

    /// The query that the display id of `find` finds alone among those read by the report of the searched
    /// query `of`, where the scope's own find tells it ([`Self::read_pick`]).
    fn one_read(
        (id, _, found): DisplayFind<'_>,
        of: usize,
        scopes: &crate::blastinput::query_batch::QueryScopes,
        run: &SeenRun<'_, '_>,
    ) -> Option<usize> {
        let crate::seqid::relation::Found::Query { item, weak } = found else {
            return None;
        };
        let span = scopes.read_span_of(of);
        let is_told = item < scopes.read_records_of(of)
            && (span.start >= run.known.start && span.end <= run.known.end)
            && scopes.numbers_queries()
            && holds_id(weak, (run.record)(item), id);
        is_told.then_some(item)
    }

    /// The query whose title LOSAT wrote before for a display id at the report of the searched query
    /// `query`; `None` where it refused the report. A program that knows the written lines
    /// ([`Self::line_written`]) kept the title of the first (at the report of the query `first`), another
    /// the title of the first report of the record, and refused a later one that would be another.
    fn shown_before(
        &mut self,
        find: DisplayFind<'_>,
        first: usize,
        (scopes, query): (&crate::blastinput::query_batch::QueryScopes, usize),
        run: &SeenRun<'_, '_>,
    ) -> Option<usize> {
        if refused_before(find, (scopes, query), false) {
            return None;
        }
        let told = self.line_written.is_some();
        let reported = self.first_reports.reported(find.1).filter(|_| !told);
        let mut before = |at| self.before_at(find, at, (scopes, query), run)?.query;
        let now = before(query)?;
        let kept = before(reported.unwrap_or(first))?;
        (told || kept == now).then_some(kept)
    }

    /// Whether LOSAT wrote the report of the searched query `query` before too, by `[with #2498, before it]`,
    /// whose lines look the display id `display` up, with the title that they give (`line`: that of the
    /// query that the lines' first lookup takes, at the report of the query `first`; `None` in it: no
    /// query, or LOSAT does not tell which). Without a line (`line` `None`) no title shows. `found`: what
    /// the scope of `scopes` finds, of every query that the caller has read.
    fn wrote_before(
        &mut self,
        find: DisplayFind<'_>,
        (line, first): (Option<Option<usize>>, usize),
        (scopes, query): (&crate::blastinput::query_batch::QueryScopes, usize),
        run: &SeenRun<'_, '_>,
    ) -> [bool; 2] {
        use crate::seqid::relation::Found;
        let (display, _, found) = find;
        let read = scopes.read_records_of(query);
        match (found, line) {
            (_, Some(None)) => return [false; 2],
            // No other query is looked at where the scope finds one weakly alone.
            (Found::Query { item, weak: true }, _)
                if scopes.numbers_queries()
                    && item < read
                    && line.is_none_or(|taken| taken == Some(item)) =>
            {
                return [true; 2];
            }
            _ => {}
        }
        let before = self.shown_before(find, first, (scopes, query), run);
        // No query is read for a report that was refused.
        let searched = match before {
            Some(_) => self.before_at(find, query, (scopes, query), run),
            None => None,
        };
        let searched = searched.and_then(|before| before.searched);
        let (start, held) = (scopes.read_span_of(query).start, (&run.record, run.skipped));
        let record = |holder| holder_record(holder, start, held.0, held.1);
        let shows = |before: usize, taken: usize| {
            if before == taken {
                return true;
            }
            let (Some(before), Some(shown)) = (record(before), record(taken)) else {
                return false;
            };
            // A query that repeats a skipped record has its title, whose handle that `display` finds it
            // has.
            let mut found = shown.bioseq_ids().iter();
            let repeats = |id: &_| {
                crate::seqid::relation::scope_finds(id, display)
                    && has_handle_of(before.bioseq_ids(), id)
            };
            before.title == shown.title || found.any(repeats)
        };
        let mut wrote = [before, searched].map(|before| match (before, line.flatten()) {
            (Some(before), Some(taken)) => shows(before, taken),
            (one, _) => one.is_some(),
        });
        // #2498 looked at no query where the program knew that it writes no line.
        wrote[0] |= line.is_none()
            && self.line_written == Some(false)
            && !refused_before(find, (scopes, query), true);
        wrote
    }

    // NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:984-1057, 1769-1785
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:433, 497-498
    /// [`Self::note_described`] of the `-subject` record `ordinal`, whose display id `display` (not
    /// its Seq-align id, `ParsedSubject::display_other_id`) finds `found` in the scope `scopes` of
    /// the searched query `query`, for the reports of `run` that look it up as `lookup`: NCBI keeps
    /// the scope of a `-subject` search over the run's batches in every format, so they write what
    /// the first of these lookups found ([`FirstReports`]) among the queries that the scope held
    /// then (`QueryScopes::read_span_of`): the first added of the records that hold the id, skipped
    /// or searched, or where none did, the record itself, which every later lookup then gives too
    /// (nothing is noted). Where BLASTN's DUST bound the id to another query before, that query
    /// ([`FoundShown::dust_takes_other`]). Where the caller does not know which report looked the
    /// id up first ([`Described::Maybe`]), only what the first that may have and the first that
    /// surely did find alike. `Err` where LOSAT does not write the find ([`NotNoted`]), and where
    /// that first lookup took another Bioseq for the id of a searched query of a later batch
    /// ([`check_replaced_queries`]), or a find that LOSAT refused before ([`Self::wrote_before`])
    /// in a run whose reports show an id another way than NCBI's
    /// (`QueryScopes::refuses_shown_line`). Where a query repeats the record (`twin`,
    /// [`Named::Twin`]) and no lookup took another one (`QueryScopes::taken_at`), nothing is noted:
    /// the repeat's contents are the record's. Nothing where no report looked the id up
    /// ([`Described::No`]).
    fn describe_record(
        &mut self,
        (query, ordinal): (usize, u32),
        find: DisplayFind<'_>,
        scopes: &crate::blastinput::query_batch::QueryScopes,
        run: &SeenRun<'_, '_>,
        (lookup, twin, to): (DisplayLookup, bool, NoteTo),
    ) -> Result<(), NotNoted> {
        let (display, keys, found) = find;
        let line = lookup == DisplayLookup::Lines;
        let first = self.first_reports.described(keys, query, lookup);
        // What LOSAT refused before in every run stays so in a run whose ids NCBI shows otherwise. It
        // wrote the record that a query repeats, but where that query is of a later batch than another
        // that the id matches.
        let refused = |seen: &mut Self, shown: Option<Option<usize>>| {
            let (of, first) = ((scopes, query), first.possible.min(query));
            let wrote = match twin || !line {
                true => [!line || !hidden_before(keys, of); 2],
                false => seen.wrote_before(find, (shown, first), of, run),
            };
            wrote != [true; 2] && scopes.refuses_shown_line(wrote[0])
        };
        if first.possible > query || line && self.line_written == Some(false) {
            // No line looks the id up, or this report's does not.
            return match refused(self, None) {
                true => Err(NotNoted::NoHolder),
                false => Ok(()),
            };
        }
        // The two reports, one report where the caller knows the first; whether a later batch asks for what
        // it took again: not where this report stands for the first that surely did, not known yet.
        let sure = first.sure.min(query);
        let lookups = [(first.possible, true), (sure, first.sure <= query)];
        let lookups = &lookups[..1 + usize::from(first.possible != sure)];
        let mut looked = self.looked_up(find, lookups, (scopes, query), (run, twin));
        if let Ok(Some((picks, bound))) = &mut looked {
            for (pick, _) in picks
                .iter_mut()
                .zip(bound)
                .filter(|(_, bound)| bound.is_none())
            {
                let Some(pick) = pick.as_mut().filter(|pick| pick.as_before) else {
                    continue;
                };
                let before = self.shown_before(find, first.possible, (scopes, query), run);
                if pick.holder.ok() != before {
                    pick.holder = Err(NotNoted::NoHolder);
                }
            }
        }
        let shown = match &looked {
            Ok(Some((picks, bound))) => {
                (bound[0]).or_else(|| picks[0].and_then(|pick| pick.holder.ok()))
            }
            _ => None,
        };
        if refused(self, Some(shown)) {
            return Err(NotNoted::NoHolder);
        }
        let Some((picks, bound)) = looked? else {
            return Ok(());
        };
        let taken = |at: usize| {
            let (weak, holder) = picks[at].map(ReadPick::taken)?;
            Some((bound[at].map_or(holder, Ok), weak))
        };
        let (pick, shown) = (picks[0], taken(0));
        let took_another = pick.is_none_or(|pick| pick.weak);
        // NCBI looks a later repeat of the record up by the record's own id, so this lookup takes
        // no other query's place there; a query of the display id alone is looked up by that, and
        // so is the repeat's own SAM record.
        let repeat = lookup == DisplayLookup::Lines && twin && repeats_alone(scopes, query, keys);
        if shown != taken(lookups.len() - 1)
            || !found.weak()
                && took_another
                && !repeat
                && scopes.holds_later_batches(query)
                && scopes.later_searched_holds(query, &keys.display)
                && is_looked_up_from(scopes.read_span_of(first.possible).end, display, run, None)
        {
            return Err(NotNoted::NoHolder);
        }
        let Some((holder, weak)) = shown else {
            return Ok(());
        };
        let start = scopes.read_span_of(first.possible).start;
        let record = |holder| holder_record(holder, start, &run.record, run.skipped);
        self.note_display_holder(
            (query, ordinal),
            ((holder?, weak), display),
            &record,
            run.protein,
            (lookup, to),
        )
    }

    /// What the lookups of the display id `display` at the reports of the one or two queries `lookups` take
    /// ([`Self::read_pick`], with whether it is kept), and the query of another Bioseq that DUST bound the id to before each
    /// ([`Self::dust_takes_other`]); `None` where a query repeats the record (`twin`) and no lookup took
    /// another one.
    #[allow(clippy::type_complexity)]
    fn looked_up(
        &mut self,
        (display, keys, found): DisplayFind<'_>,
        lookups: &[(usize, bool)],
        (scopes, query): (&crate::blastinput::query_batch::QueryScopes, usize),
        (run, twin): (&SeenRun<'_, '_>, bool),
    ) -> Result<Option<([Option<ReadPick>; 2], [Option<usize>; 2])>, NotNoted> {
        let mut picks = [None; 2];
        let mut bound = [None; 2];
        let dusted = self.dusted.of(scopes.read_span_of(query).start).is_some();
        if dusted {
            for (at, &of) in lookups.iter().enumerate() {
                let find = (display, keys, found);
                let pick = self.read_pick(find, of, (scopes, query), run)?;
                picks[at] = pick;
                if !pick.is_some_and(|pick| pick.alone) {
                    let span = scopes.read_span_of(of.0);
                    bound[at] = self.dust_takes_other(display, pick, span, run)?;
                }
            }
        }
        let took_other = |&(of, _): &(usize, bool)| {
            scopes.taken_at(of, &keys.display, &keys.display_weak) == Some(true)
        };
        if twin && bound == [None; 2] && !lookups.iter().any(took_other) {
            return Ok(None);
        }
        if !dusted {
            for (at, &of) in lookups.iter().enumerate() {
                picks[at] = self.read_pick((display, keys, found), of, (scopes, query), run)?;
            }
        }
        Ok(Some((picks, bound)))
    }

    /// Notes, before the checks of the batch of BLASTN's from the searched query `first`, which of its
    /// queries the search masks (`masked`, by query; [`DustedQueries`]), in each scope of `scopes`
    /// that holds the batch.
    pub(crate) fn note_dusted(
        &mut self,
        first: usize,
        masked: impl IntoIterator<Item = bool>,
        scopes: &crate::blastinput::query_batch::QueryScopes,
    ) {
        let noted = masked.into_iter().enumerate();
        let masked: Vec<usize> = noted
            .filter_map(|(at, masked)| masked.then_some(first + at))
            .collect();
        let starts = [scopes.span_of(first), scopes.batch_span_of(first)];
        let starts = starts.map(|span| span.start);
        self.dusted.note(first, starts, &masked);
    }

    /// The queries that DUST masks in the scope from the searched query `first`, where they are
    /// several, of which one may bind an id of another's again ([`check_dusted_archive`]).
    fn dusted_several(&mut self, first: usize) -> Option<&mut DustedQueries> {
        (self.dusted.of(first)).filter(|dusted| dusted.queries.len() > 1)
    }

    /// Whether the scope from the searched query `first` holds several queries that DUST masks.
    pub(crate) fn dusts_several(&mut self, first: usize) -> bool {
        self.dusted_several(first).is_some()
    }

    /// The query to which DUST bound the display id `id` before ([`DustedQueries::bound_to`]), of
    /// those of `span`; `None` where it is `taken`, the holder that the rule of the first added gives.
    fn dust_other<'r>(
        &mut self,
        id: &crate::seqid::model::ParsedSeqId,
        taken: Result<usize, NotNoted>,
        span: &std::ops::Range<usize>,
        record: &impl Fn(usize) -> Option<QueryRecordRef<'r>>,
    ) -> Result<Option<usize>, NotNoted> {
        let Some(dusted) = self.dusted.of(span.start) else {
            return Ok(None);
        };
        let bound = dusted.bound_to(id, span.end, record)?;
        Ok(bound.filter(|&bound| taken != Ok(bound)))
    }

    /// Whether DUST may have bound the Seq-align id of `subject`, which queries of `span` have, to another
    /// one ([`Self::dust_other`]) than the first added of them.
    fn dusts_apart(
        &mut self,
        subject: &ParsedSubject,
        span: &std::ops::Range<usize>,
        run: &SeenRun<'_, '_>,
    ) -> bool {
        let (id, held) = (subject.alignment_id(), (&run.record, run.skipped));
        let holders = self.span_holders(span.clone(), run.known.clone(), held);
        let taken = holders.and_then(|holders| {
            let first = holders.first_added(id, held);
            first.ok_or(NotNoted::NoHolder)
        });
        self.dust_other(id, taken, span, &run.record) != Ok(None)
    }

    /// The query that NCBI shows for the display id `id` of a `-subject` record in the place of `pick`,
    /// what the lookup takes else, since DUST bound the id before ([`Self::dust_other`]). The bind is
    /// sure: NCBI read the records' ids before its queries, so that every query's set-up finds them.
    /// Where a query has the id itself, whose own set-up looks it up, only that of
    /// [`Self::dusts_first`]; else `Err`.
    fn dust_takes_other(
        &mut self,
        id: &crate::seqid::model::ParsedSeqId,
        pick: Option<ReadPick>,
        span: std::ops::Range<usize>,
        run: &SeenRun<'_, '_>,
    ) -> Result<Option<usize>, NotNoted> {
        let taken = pick.map_or(Err(NotNoted::NoHolder), |pick| pick.holder);
        let bound = self.dust_other(id, taken, &span, &run.record)?;
        if bound.is_none() || pick.is_some_and(|pick| pick.weak) {
            return Ok(bound);
        }
        let held = (&run.record, run.skipped);
        let first = self.dusts_first(id, (span, run.known.clone()), held);
        first.map(Some).ok_or(NotNoted::NoHolder)
    }

    /// Whether SAM of a database search (`target_letters`: with `SQ`) tells the query that DUST may
    /// have bound the display id `id` to ([`Self::dust_other`]) from `taken`: LOSAT does not
    /// tell whether the id was known to NCBI before. The two may be one Bioseq to `SR`, whose `@SQ`
    /// lines tell those of several records apart (`sam::SamKey::Found`).
    fn dust_may_show<'r>(
        &mut self,
        id: &crate::seqid::model::ParsedSeqId,
        taken: Result<usize, NotNoted>,
        span: &std::ops::Range<usize>,
        run: &SeenRun<'_, 'r>,
    ) -> bool {
        let bound = match self.dust_other(id, taken, span, &run.record) {
            Ok(None) => return false,
            Ok(Some(bound)) => bound,
            Err(_) => return true,
        };
        let record = |holder| holder_record(holder, span.start, &run.record, run.skipped);
        let (Ok(taken), Some(bound), Some(writers)) = (taken, record(bound), run.writers) else {
            return true;
        };
        let Some(taken) = record(taken).filter(|_| taken < SKIPPED_HOLDER) else {
            return true;
        };
        writers.writers.iter().any(|writer| {
            let FoundWriter::Sam {
                target_letters,
                subject_reference,
            } = *writer
            else {
                return false;
            };
            let same_letters =
                !taken.letters.is_empty() && taken.letters.eq_ignore_ascii_case(bound.letters);
            subject_reference
                || taken.length != bound.length
                || taken.is_apart()
                || target_letters && !same_letters
        })
    }

    // NCBI reference (598d8ae6): c++/src/objtools/format/sam_formatter.cpp:212-243
    /// Whether the SAM rows of the reports of `run` show that a sequence, which LOSAT writes with its own
    /// length and numbers (`placement`), is a query of `span` that the id `id` finds, one of which NCBI
    /// writes in its place: with `SQ` the letters and with `SR` the `@SQ` lines may; else the clips past
    /// the ends of the HSPs written (`ranges`) do, where every such query gives another one than the
    /// sequence. Nothing where the sequence has no row.
    fn sam_shows_other(
        &mut self,
        (id, placement, ranges): (
            &crate::seqid::model::ParsedSeqId,
            Option<RecordPlacement>,
            &[std::ops::Range<usize>],
        ),
        span: std::ops::Range<usize>,
        run: &SeenRun<'_, '_>,
    ) -> bool {
        let shows_more = |writer: &FoundWriter<'_>| {
            matches!(writer, FoundWriter::Sam { target_letters, subject_reference }
                if *target_letters || *subject_reference)
        };
        if ranges.is_empty() {
            return false;
        }
        let Some(placement) = placement else {
            return true;
        };
        if run
            .writers
            .is_none_or(|writers| writers.writers.iter().any(shows_more))
        {
            return true;
        }
        let (start, held) = (span.start, (&run.record, run.skipped));
        let Ok(holders) = self.span_holders(span, run.known.clone(), held) else {
            return true;
        };
        let record = |&holder: &usize| holder_record(holder, start, held.0, held.1);
        let found = (holders.holders.iter().filter_map(record)).filter(|query| {
            let mut ids = query.bioseq_ids().iter();
            ids.any(|held| crate::seqid::relation::scope_finds(held, id))
        });
        let mut others = found.map(|query| {
            let clip = |length: usize, end: usize| length.saturating_sub(end + placement.offset);
            let other = |range: &std::ops::Range<usize>| {
                clip(query.length, range.end) != clip(placement.length, range.end)
            };
            ranges.iter().any(other)
        });
        others.all(|other| other)
    }

    /// The query that the lookup of the display id `id` of a `-subject` record (of the reported keys
    /// `keys`) takes at the report of the searched query `of`, among the queries that the scope
    /// holds then (`QueryScopes::read_span_of`): the first added of several; `None` where none holds
    /// the id. `scopes` and the searched query whose batch the caller `run` reads. The scope's own
    /// find of the id there (`found`) tells it where it is of one query read by then: every other
    /// query read by then is one of the scope's, which the id then finds neither itself nor, where
    /// this one is found weakly, weakly; and where no record read by then holds the id
    /// (`QueryScopes::takes_none_at`). Else the holders do ([`SpanHolders`]): a span that ends at
    /// the caller's batch reads on in the holders of the batches before
    /// ([`DisplayReports::read_span`]), one that ends before is read for this lookup alone. Each
    /// such lookup that a later batch asks for again (`is_kept`) once for the run
    /// ([`DisplayReports::read_picks`]).
    /// `Err` where the caller does not hold the whole span, but where no record of it holds the id,
    /// which the scope's keys tell.
    fn read_pick(
        &mut self,
        (id, keys, found): DisplayFind<'_>,
        (of, is_kept): (usize, bool),
        (scopes, query): (&crate::blastinput::query_batch::QueryScopes, usize),
        run: &SeenRun<'_, '_>,
    ) -> Result<Option<ReadPick>, NotNoted> {
        let span = scopes.read_span_of(of);
        let read = scopes.read_records_of(of);
        let hidden = self.hidden;
        let at = keys.display.first().map(|&key| (key, read, hidden));
        let kept_at = at.filter(|_| is_kept);
        if let Some(item) = Self::one_read((id, keys, found), of, scopes, run) {
            let pick = ReadPick {
                weak: found.weak(),
                holder: Ok(item),
                alone: found.weak(),
                before: ShownBefore::one(item),
                as_before: false,
            };
            // Kept for the lookups of the later batches, whose scope may find several.
            if let Some(at) = kept_at {
                let picks = &mut self.first_reports.displays_mut().read_picks;
                picks.entry(at).or_insert(Some(pick));
            }
            return Ok(Some(pick));
        }
        let displays = self.first_reports.displays.as_deref();
        if let Some(pick) = displays.and_then(|displays| displays.read_picks.get(&at?)) {
            return Ok(*pick);
        }
        if scopes.takes_none_at(of, &keys.display, &keys.display_weak) {
            if let Some(at) = kept_at {
                let picks = &mut self.first_reports.displays_mut().read_picks;
                picks.insert(at, None);
            }
            return Ok(None);
        }
        let reads_on = span == scopes.read_span_of(query);
        if reads_on {
            self.read_on(&span);
        }
        let held = (&run.record, run.skipped);
        let kept = self.holders.contains_key(&span);
        let holders = self.span_holders(span.clone(), run.known.clone(), held)?;
        let mut pick = holders.lookup(id, keys, held);
        if let Some(pick) = pick.as_mut().filter(|pick| pick.holder.is_err()) {
            let of = (span.clone(), run.known.clone());
            let alike = self.alike_holder(id, of.clone(), held);
            // Whether LOSAT wrote a report so before, that report's check tells (`shown_before`).
            let before = (pick.before.query)
                .filter(|_| alike.is_none() && hidden.all_ids)
                .filter(|&before| self.walk_may_end_at(before, id, of, held));
            pick.as_before = before.is_some();
            pick.holder = alike.or(before).ok_or(NotNoted::NoHolder);
        }
        if !reads_on && !kept {
            self.holders.remove(&span);
        }
        if let Some(at) = kept_at {
            let picks = &mut self.first_reports.displays_mut().read_picks;
            picks.insert(at, pick);
        }
        Ok(pick)
    }

    /// Takes the holders of the largest span that [`Self::read_pick`] read before for `span`, which
    /// starts with it and ends after it, to read on in them; none that left out records of its
    /// caller ([`SpanHolders::cut`]).
    fn read_on(&mut self, span: &std::ops::Range<usize>) {
        let grows =
            |before: &std::ops::Range<usize>| before.start == span.start && before.end < span.end;
        let read_span = &mut self.first_reports.displays_mut().read_span;
        if let Some(before) = read_span.take_if(|before| grows(before)) {
            if let Some(holders) = self.holders.remove(&before).filter(|holders| !holders.cut) {
                self.holders.entry(span.clone()).or_insert(holders);
            }
        }
        read_span.get_or_insert_with(|| span.clone());
    }

    /// Whether a query that NCBI's scope holds at the first lookup of a reported sequence (from
    /// `span`'s first to the end of the batch of `first`, the run's first searched query that
    /// reports it: [`FirstReports::held_span`]) finds it by the reported keys `keys`, where the
    /// run's scope (`scopes`) of the searched query `query` finds a later batch's query by the
    /// Seq-align id itself ([`check`]): NCBI then searches the Bioseq that the lookup took in that
    /// later query's place. The walk reads the held queries that the caller gives (`known`,
    /// `record`, as [`Self::span_find`]'s); of an earlier batch than those, the scope's weak find
    /// of an earlier batch or of several queries, whose batches it does not tell
    /// (`QueryFinds::found_weakly`). A first lookup in an earlier call was taken apart by that
    /// call's check, for the same later query: `false` here.
    fn held_at_first_lookup<'r>(
        &mut self,
        (query, first): (usize, usize),
        (span, known): (std::ops::Range<usize>, std::ops::Range<usize>),
        (record, skipped): (
            &impl Fn(usize) -> Option<QueryRecordRef<'r>>,
            Option<SkippedOf<'_, 'r>>,
        ),
        scopes: &crate::blastinput::query_batch::QueryScopes,
        keys: &crate::seqid::relation::ReportedKeys,
    ) -> bool {
        let held = FirstReports::held_span(first, span, |query| scopes.batch_span_of(query));
        if held.end <= known.start {
            return false;
        }
        let walked = held.start.max(known.start)..held.end;
        let unwalked = held.start < walked.start
            && scopes
                .of_query(query)
                .found_weakly(keys)
                .is_some_and(|weak| {
                    matches!(
                        scopes.batch_of_find(query, weak),
                        BatchOfFind::Earlier | BatchOfFind::Untold
                    )
                });
        unwalked
            || !matches!(
                self.span_find(walked, known, (record, skipped), |holders| holders
                    .found(keys)),
                Ok(None)
            )
    }

    /// Notes that the searched query `query` reports the sequence whose reported keys are `keys`
    /// ([`FirstReports::noted`]); returns the run's first searched query that reports it.
    fn first_report(&mut self, keys: &crate::seqid::relation::ReportedKeys, query: usize) -> usize {
        self.first_reports.noted(keys, query)
    }

    /// [`FirstReports::note_described`] of the run's first reports, for the description line of the
    /// record `subject` in a program that writes no SAM and knows its lines before the reports
    /// (`report_prep::described_subjects`), of the pair that it checks next.
    pub(crate) fn note_described_report(
        &mut self,
        subject: &ParsedSubject,
        query: usize,
        lines: Described,
    ) {
        self.line_written = match lines {
            Described::Yes => Some(true),
            Described::Maybe => None,
            Described::No => Some(false),
        };
        let rows = Described::No;
        let keys = subject.reported_keys();
        self.first_reports
            .note_described(keys, query, Looked { lines, rows });
    }

    /// The run's first reports noted so far ([`FirstReports`]), which a caller whose calls each
    /// hold a [`FoundShown`] of their own carries to the next call ([`Self::with_first_reports`]).
    pub(crate) fn first_reports(&self) -> &FirstReports {
        &self.first_reports
    }

    /// The run's first reports noted so far, taken out of these notes, with the queries that their
    /// lookups read ([`DisplayReports::reading`]).
    pub(crate) fn take_first_reports(&mut self) -> FirstReports {
        let mut first_reports = std::mem::take(&mut self.first_reports);
        if let Some(displays) = first_reports.displays.as_deref_mut() {
            let read = displays.read_span.as_ref();
            displays.reading = read.and_then(|span| self.holders.remove(span));
        }
        first_reports
    }

    /// Takes the run's first reports noted by the calls before (`first_reports` of the last).
    pub(crate) fn with_first_reports(&mut self, mut first_reports: FirstReports) {
        if let Some(displays) = first_reports.displays.as_deref_mut() {
            let read = (displays.read_span.take(), displays.reading.take());
            if let (Some(span), Some(holders)) = read {
                self.holders.insert(span.clone(), holders);
                displays.read_span = Some(span);
            }
        }
        self.first_reports = first_reports;
    }

    /// The queries of `span` as [`Self::span_holder`] and [`Self::span_find`] read them
    /// ([`SpanHolders`], made at the span's first find and read on as a later batch's caller has
    /// more of them): `Err` where `known` does not hold the whole span.
    fn span_holders<'r>(
        &mut self,
        span: std::ops::Range<usize>,
        known: std::ops::Range<usize>,
        (record, skipped): (
            &impl Fn(usize) -> Option<QueryRecordRef<'r>>,
            Option<SkippedOf<'_, 'r>>,
        ),
    ) -> Result<&mut SpanHolders, NotNoted> {
        if span.start < known.start || span.end > known.end {
            return Err(NotNoted::NoHolder);
        }
        Ok(self
            .holders
            .entry(span.clone())
            .or_insert_with(|| SpanHolders::new(span.start))
            .read(span, (record, skipped)))
    }

    /// The Bioseq of the query `holder` (`span_holder`'s number, `record(holder)` its record) that
    /// the scope finds for the reported id `reported` (`weak`: weakly), made once per query: `Err`
    /// where the record does not hold that Bioseq ([`QueryRecordRef::is_apart`]) and a report shows
    /// what it does not hold ([`HiddenParts`]), a weak or name-only
    /// find is not one that NCBI's exact rule surely takes, or LOSAT refuses the query's tabular ids, or
    /// does not make the titles of its whole Bioseq that a report reads ([`NotNoted::Untitled`]).
    /// A holder whose record the caller does not give is none of this walk (`NoHolder`, nothing
    /// made): `made` keeps only what the query's own record decides, which every walk of the call
    /// reads alike (`per_format`), but for whether the walk reads the titles that LOSAT does not
    /// make ([`QueryRecordRef::reads_unmade_titles`]), which makes nothing.
    fn holder_bioseq<'r>(
        &mut self,
        (holder, weak): (usize, bool),
        reported: &crate::seqid::model::ParsedSeqId,
        record: &impl Fn(usize) -> Option<QueryRecordRef<'r>>,
        protein: bool,
    ) -> Result<Arc<FoundBioseq>, NotNoted> {
        let Some(found) = record(holder) else {
            return Err(NotNoted::NoHolder);
        };
        let apart = found.believed.map_or(Apart::No, |own| own.apart);
        if !self.hidden.hides(apart) || !holder_taken(weak, reported, found.believed) {
            return Err(NotNoted::NoHolder);
        }
        let not_made = || match found.unmade_titles() {
            Some(reason) => NotNoted::Untitled(reason),
            None => NotNoted::Refused,
        };
        if found.reads_unmade_titles() {
            return Err(not_made());
        }
        self.made
            .entry(holder)
            .or_insert_with(|| FoundBioseq::of_query(found, protein).map(Arc::new))
            .clone()
            .ok_or_else(not_made)
    }

    /// The query Bioseqs that the rows of a report read ([`FoundFrom::of`]) and that were made of
    /// records without their letters (`FoundBioseq::lacks_letters`), each with the record that it is
    /// of, for the caller to read those records again.
    pub(crate) fn lacking_letters(&self) -> Vec<(HolderRecord, &FoundBioseq)> {
        let notes = [Some(&self.notes), self.run_notes.as_deref()];
        let pairs = notes.into_iter().flatten().flat_map(|notes| &notes.pairs);
        let read: rustc_hash::FxHashSet<*const FoundBioseq> =
            pairs.map(|(_, bioseq)| Arc::as_ptr(bioseq)).collect();
        (self.made.iter())
            .filter_map(|(&holder, bioseq)| Some((HolderRecord::of(holder), bioseq.as_ref()?)))
            .filter(|(_, bioseq)| bioseq.lacks_letters() && read.contains(&Arc::as_ptr(bioseq)))
            .map(|(record, bioseq)| (record, &**bioseq))
            .collect()
    }

    /// Before a walk that reads the call's batches again from its first (`per_format`'s walks
    /// after the first, in a call of several batches): the scopes' queries are read again from
    /// each span's first ([`SpanHolders`]), as far as that walk's batch gives them, so that a walk
    /// does not find at an earlier batch a query that an earlier walk read at a later one. The
    /// Bioseqs made (by the query's record alone) and the noted finds (which every walk notes
    /// alike, `per_format`) stay.
    pub(crate) fn walk_again(&mut self) {
        self.holders.clear();
        if let Some(displays) = &mut self.first_reports.displays {
            displays.read_span = None;
        }
    }
}

/// Which notes of [`FoundShown`] a walk of `check` notes into ([`FoundShown::notes_to`]).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum NoteTo {
    /// The call's notes (`FoundShown::notes`): its one scope's, or one batch's scope's.
    Notes,
    /// The run's scope's notes (`FoundShown::run_notes`), apart from one batch's.
    RunNotes,
    /// Both: a walk whose formats' scopes take the same finds.
    Both,
}

impl ScopeNotes {
    fn is_empty(&self) -> bool {
        self.pairs.is_empty() && self.generated.is_empty()
    }

    fn of(&self, query: usize, ordinal: u32) -> Option<&FoundBioseq> {
        if self.pairs.is_empty() {
            return None;
        }
        self.pairs.get(&(query, ordinal)).map(Arc::as_ref)
    }

    fn add_pair(&mut self, query: usize, ordinal: u32, found: Arc<FoundBioseq>) {
        self.pairs.insert((query, ordinal), found);
        self.note_ordinal(ordinal, query);
    }

    fn note_ordinal(&mut self, ordinal: u32, query: usize) {
        self.by_ordinal
            .entry(ordinal)
            .and_modify(|found| found.insert(query))
            .or_insert(FoundQueries::One(query));
    }

    fn finds_in(&self, queries: std::ops::Range<usize>, ordinal: u32) -> bool {
        !queries.is_empty()
            && self
                .by_ordinal
                .get(&ordinal)
                .is_some_and(|found| found.any_in(queries))
    }

    fn scope_finds(&self, queries: impl IntoIterator<Item = usize>, ordinal: u32) -> ScopeFinds {
        if self.is_empty() {
            return ScopeFinds::default();
        }
        let (mut any, mut every, mut generated) = (false, true, false);
        for query in queries {
            any = true;
            let by_generated_id = self.generated.contains(&(query, ordinal));
            generated |= by_generated_id;
            every &= by_generated_id || self.of(query, ordinal).is_some();
        }
        ScopeFinds {
            every: any && every,
            generated,
        }
    }

    fn described_query(&self, query: usize, ordinal: u32) -> Option<&FoundBioseq> {
        if self.described.is_empty() {
            return None;
        }
        self.described.get(&(query, ordinal)).map(Arc::as_ref)
    }

    fn describes_any(&self) -> bool {
        !self.described.is_empty()
    }

    fn row_query(&self, query: usize, ordinal: u32) -> Option<&FoundBioseq> {
        if self.rows.is_empty() {
            return None;
        }
        self.rows.get(&(query, ordinal)).map(Arc::as_ref)
    }
}

/// Whether NCBI's exact rule surely takes the query whose ids are `held` (`None`: LOSAT has no
/// ids of it) for the reported Seq-align id `reported` found by the scope (`weak`: by a weak
/// match): a find by the id itself is always taken, a weak find or a find by a name-only text id
/// only where one of the query's ids passes `relation::weak_match_holds` (the weak keys are a
/// superset of NCBI's weak match, checklist item 3). One rule for `FoundShown`'s holders and for
/// `SubjectFinds::resolve`'s archive.
pub(crate) fn holder_taken(
    weak: bool,
    reported: &crate::seqid::model::ParsedSeqId,
    held: Option<&crate::blastinput::fasta_reader::believed::BelievedIds>,
) -> bool {
    // A name-only text id (no accession) found by its own key goes through the same rule: its key
    // holds no type and no release, which NCBI's exact handle (the same Seq-id choice and
    // release) needs (review 1 A2 of line XT item X7-2b, B2; the exact rule itself is a later
    // item, decision XT-115-5): `sp||NAMEY` is not noted for `gb||NAMEY` (where the refusal's
    // lookup finds the pair, LOSAT keeps its refusal; since line RG-X item X7-1w it finds none,
    // and row `db.x72.bp.name_only.f6.reject` writes NCBI's bytes).
    let name_only = reported
        .textseq()
        .is_some_and(|text| text.accession.is_none() && text.name.is_some());
    !(weak || name_only)
        || held.is_some_and(|held| {
            held.ids
                .iter()
                .any(|id| crate::seqid::relation::weak_match_holds(reported, id))
        })
}

/// The number of `FoundShown`'s holder of the first input record that a `-query_loc` range skips
/// (`SeenRun::skipped`): a skipped record `n` (its number among the run's input records) is the
/// holder `SKIPPED_HOLDER + n`, past every searched query's number and unique in the run, which
/// `FoundShown::made` keys (`SpanHolders` numbers its index by place, not by holder).
const SKIPPED_HOLDER: usize = usize::MAX / 4;

/// The query record that a Bioseq of [`FoundShown`] was made of
/// ([`FoundShown::lacking_letters`]).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum HolderRecord {
    /// The run's searched query of this number.
    Searched(usize),
    /// A record that a `-query_loc` range skips, by the number that its caller gave it
    /// ([`SkippedRecord::number`]).
    Skipped(usize),
}

impl HolderRecord {
    fn of(holder: usize) -> Self {
        match holder.checked_sub(SKIPPED_HOLDER) {
            None => HolderRecord::Searched(holder),
            Some(number) => HolderRecord::Skipped(number),
        }
    }
}

/// The queries of a scope's span as NCBI's scope finds them (`seqid::relation::QueryIndex`),
/// numbered by their place in the order that NCBI's reader adds them to the scope (`index`;
/// `holders` gives the holder of each place): the searched ones, read from the span's first as
/// far as the callers have them, and the records of the span's scope that a `-query_loc` range
/// skips, read from the scope's first as far as the callers have them (`SeenRun::skipped`, once
/// per caller: to its [`SkippedOf::end`]), each added where the reader reads it, after the
/// searched queries before it in the input (`SkippedRecord::after`). Both by `read`, so that in
/// outfmt 5's scope of the run a later batch's records join the holders as its reader adds them.
/// NCBI's reader adds every record to its scope (`blast_fasta_input.cpp:395`) before it throws
/// for a range that starts past the record's end (`blast_fasta_input.cpp:450-453`), which the
/// batch's loop passes over (`blast_input.cpp:153-155`): a lookup of a reported sequence's id
/// finds a skipped record (line RG item X7-3 b-6b, line RG-XT item qloc-ownid), and of several
/// records that hold an id the scope finds the first added, skipped or searched (`first_added`).
/// Cloned with the call's noted Bioseqs (`FoundShown`), as deltablast's batch prefetch asks a
/// later call's finds and puts them back (`ListedTitles::seen_state`).
#[derive(Clone, Debug)]
struct SpanHolders {
    index: crate::seqid::relation::QueryIndex,
    /// The holder of each place of `index`, in the order added: a searched query's number, a
    /// skipped record's [`SKIPPED_HOLDER`] and its number.
    holders: Vec<usize>,
    /// The span's first searched query.
    first: usize,
    /// The next searched query to read (`read`).
    next: usize,
    /// The next input record whose skip `read` asks: the [`SkippedOf::end`] of the last caller
    /// that read them.
    next_input: usize,
    /// The handles of the ids of the places added so far (`first_added`).
    handles: crate::seqid::relation::KeptHandles,
    /// Whether `read` left out records of its caller that the span's queries do not reach: a
    /// longer span cannot read on from here.
    cut: bool,
    /// Whether a skipped record is among `holders`, and the searched queries alone of the first so many
    /// places, made and read on by the lookups that ask for them ([`Self::found_searched`]).
    skips: bool,
    searched: Option<Box<(crate::seqid::relation::QueryIndex, usize)>>,
}

impl SpanHolders {
    /// The holders of a span from its first searched query `first`, none read yet.
    fn new(first: usize) -> Self {
        Self {
            index: crate::seqid::relation::QueryIndex::default(),
            holders: Vec::new(),
            first,
            next: first,
            next_input: 0,
            handles: Default::default(),
            cut: false,
            skips: false,
            searched: None,
        }
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_fasta_input.cpp:395
    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_fasta_input.cpp:450-453
    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_input.cpp:144-155
    /// Reads the records of the scope of `span` from the next ones not read, in the input's order,
    /// as far as the caller's batch holds them: the searched queries (`record`, from the next one)
    /// and the records that the `-query_loc` range skips (`skipped`, from the next input record to
    /// the caller's [`SkippedOf::end`]: asked once per caller, not at each lookup of its finds;
    /// `None`: the caller holds none). In outfmt 5's scope of the run, a later batch's call reads
    /// that batch's records into the holders that the batches before read. A span that ends before
    /// a searched query of the caller (`FoundShown::note_found`) ends with the batch of its last
    /// query, which that query filled: NCBI's reader ends a batch at the record that brings its
    /// letters to the batch's size, so the skipped records after it are the next batch's.
    fn read<'r>(
        &mut self,
        span: std::ops::Range<usize>,
        (record, skipped): (
            &impl Fn(usize) -> Option<QueryRecordRef<'r>>,
            Option<SkippedOf<'_, 'r>>,
        ),
    ) -> &mut Self {
        let Some(skipped) = skipped.filter(|skipped| self.next_input < skipped.end) else {
            // Every lookup but its caller's first: the queries read, or read on, alone.
            while let Some(found) = (self.next < span.end).then(|| record(self.next)).flatten() {
                self.add(self.next, found);
                self.next += 1;
            }
            return self;
        };
        let first = self.next;
        let from = std::mem::replace(&mut self.next_input, skipped.end);
        let skipped = (skipped.read)(self.first, from..skipped.end);
        let mut records = skipped.records.into_iter().peekable();
        for h in self.next..span.end {
            let Some(found) = record(h) else {
                break;
            };
            while let Some(due) = records.next_if(|due| due.after <= h - first) {
                self.add(SKIPPED_HOLDER.saturating_add(due.number), due.record);
            }
            self.add(h, found);
            self.next = h + 1;
        }
        let read = self.next - first;
        if self.next < span.end || skipped.searched <= read {
            while let Some(due) = records.next_if(|due| due.after <= read) {
                self.add(SKIPPED_HOLDER.saturating_add(due.number), due.record);
            }
        }
        self.cut |= records.next().is_some() || skipped.searched > read;
        self
    }

    /// Adds the record `found` of the holder `holder` at the next place.
    fn add(&mut self, holder: usize, found: QueryRecordRef<'_>) {
        let place = self.holders.len();
        for id in found.bioseq_ids() {
            self.index.add(place, id);
        }
        self.holders.push(holder);
        self.skips |= holder >= SKIPPED_HOLDER;
    }

    /// What the display id of the keys `keys` finds among the searched ones of these queries (`record`), a
    /// query by its holder.
    fn found_searched<'r>(
        &mut self,
        keys: &crate::seqid::relation::ReportedKeys,
        record: &impl Fn(usize) -> Option<QueryRecordRef<'r>>,
    ) -> Option<crate::seqid::relation::Found> {
        use crate::seqid::relation::Found;
        if self.skips {
            let (index, read) = &mut **self.searched.get_or_insert_default();
            let added = self.holders[*read..].iter();
            for &holder in added.filter(|&&holder| holder < SKIPPED_HOLDER) {
                let ids = record(holder).map_or(&[][..], QueryRecordRef::bioseq_ids);
                ids.iter().for_each(|id| index.add(holder, id));
            }
            *read = self.holders.len();
        }
        // The index of the searched ones alone numbers them by their holders.
        let index = self
            .searched
            .as_deref()
            .map_or(&self.index, |(index, _)| index);
        index.display_found(keys).map(|found| match found {
            Found::Query { item, weak } if !self.skips => Found::Query {
                item: self.holder(item),
                weak,
            },
            found => found,
        })
    }

    /// The holder that NCBI's scope takes of what a lookup of the id `id` found in `index`, and
    /// whether weakly ([`FoundShown::span_holder`]): `Err` where it takes no single one.
    fn taken<'r>(
        &mut self,
        (found, id): (
            Option<crate::seqid::relation::Found>,
            &crate::seqid::model::ParsedSeqId,
        ),
        (record, skipped): (
            &impl Fn(usize) -> Option<QueryRecordRef<'r>>,
            Option<SkippedOf<'_, 'r>>,
        ),
        several: OfSeveral,
    ) -> Result<(usize, bool), NotNoted> {
        use crate::seqid::relation::Found;
        // A query found weakly is written as one found by its own id where NCBI's exact rule of
        // the pair takes it, else LOSAT keeps its refusal (decision XT-X7-2b-2).
        match found {
            Some(Found::Query { item, weak }) => Ok((self.holder(item), weak)),
            // Several records of the span's scope (a query file that repeats an id): NCBI's scope
            // finds the first added (decision XT-X7-2g, settled by item b5-2 of line RG-KB),
            // which `SpanHolders::first_added` gives where it is determined; a `-subject`
            // record's by its Seq-align id stays refused (`OfSeveral::Refused`).
            Some(Found::Several { weak }) if several == OfSeveral::FirstAdded => self
                .first_added(id, (record, skipped))
                .map(|item| (item, weak))
                .ok_or(NotNoted::NoHolder),
            _ => Err(NotNoted::NoHolder),
        }
    }

    /// The holder at the place `place` of `index`.
    fn holder(&self, place: usize) -> usize {
        self.holders[place]
    }

    /// What a lookup of the display id `id` (the keys `keys`) takes of these queries, by the first added
    /// ([`ReadPick`], whose holder is not told of several that no order tells apart).
    fn lookup<'r>(
        &mut self,
        id: &crate::seqid::model::ParsedSeqId,
        keys: &crate::seqid::relation::ReportedKeys,
        held: (
            &impl Fn(usize) -> Option<QueryRecordRef<'r>>,
            Option<SkippedOf<'_, 'r>>,
        ),
    ) -> Option<ReadPick> {
        use crate::seqid::relation::Found;
        let found = self.index.display_found(keys)?;
        let searched = self.found_searched(keys, held.0);
        let mut weak = found.weak();
        let (holder, before) = match found {
            Found::Query { item, .. } => {
                let of_key = self.holder(item);
                let record = holder_record(of_key, self.first, held.0, held.1);
                let taken = match holds_id(weak, record, id) {
                    true => Some(of_key),
                    false => {
                        let taken = self.first_added(id, held);
                        weak = taken != Some(of_key);
                        taken
                    }
                };
                (taken, Some(of_key))
            }
            Found::Several { .. } => {
                let taken = self.first_added(id, held);
                let several = matches!(searched, Some(Found::Several { .. }));
                (taken, taken.filter(|_| !several))
            }
            _ => (None, None),
        };
        Some(ReadPick {
            weak,
            holder: holder.ok_or(NotNoted::NoHolder),
            alone: false,
            before: ShownBefore {
                query: before,
                searched: match searched {
                    Some(Found::Query { item, .. }) => Some(item),
                    _ => None,
                },
            },
            as_before: false,
        })
    }

    /// The holders to read for the queries of these that the id `id` finds, each handle's first added at
    /// least once, in the order added ([`AddedHandles::of_class`]; all of them for an id that is no text id).
    ///
    /// [`AddedHandles::of_class`]: crate::seqid::relation::AddedHandles::of_class
    fn of_class<'r>(
        &mut self,
        id: &crate::seqid::model::ParsedSeqId,
        held: (
            &impl Fn(usize) -> Option<QueryRecordRef<'r>>,
            Option<SkippedOf<'_, 'r>>,
        ),
    ) -> Vec<usize> {
        let Some(text) = id.textseq() else {
            return self.holders.clone();
        };
        let mut handles = std::mem::take(&mut self.handles);
        let ids_of = |place: usize| {
            holder_record(self.holder(place), self.first, held.0, held.1)
                .map_or(&[][..], QueryRecordRef::bioseq_ids)
        };
        let end = self.holders.len();
        let found = handles.read_to((|from| from..end, end), ids_of);
        let found = found.of_class(text).into_iter();
        let found = found.map(|place| self.holder(place)).collect();
        self.handles = handles;
        found
    }

    /// The holder that NCBI's scope finds for `id` where the keys of the span's records find
    /// several (a query file that repeats an id, read with `-parse_deflines`): its reader adds
    /// the records to the scope one by one, in the input's order, the skipped ones too, and the
    /// scope finds the first added that holds the id's own handle, else the first added of the
    /// weak handle that NCBI's walk of its set takes (`QueryIndex::first_added`, the rule that
    /// `blast_formatter`'s query Bioseqs follow; probe `m53/b5` of line RG-KB item b-5: the first
    /// record's title and letters, rc 0). `None` where that walk ends at two records (NCBI's
    /// choice follows the addresses of their records).
    fn first_added<'r>(
        &mut self,
        id: &crate::seqid::model::ParsedSeqId,
        (record, skipped): (
            &impl Fn(usize) -> Option<QueryRecordRef<'r>>,
            Option<SkippedOf<'_, 'r>>,
        ),
    ) -> Option<usize> {
        let mut handles = std::mem::take(&mut self.handles);
        let ids_of = |place: usize| {
            holder_record(self.holder(place), self.first, record, skipped)
                .map_or(&[][..], QueryRecordRef::bioseq_ids)
        };
        let queries = crate::seqid::relation::QueryFinds::Index(&self.index);
        let end = self.holders.len();
        let found = handles
            .first_added(queries, id, (|from| from..end, end), ids_of)
            .map(|place| self.holder(place));
        self.handles = handles;
        found
    }
}

/// The record of the holder `holder` of the span whose first searched query is `first`
/// (`SpanHolders`): a searched query's (`record`) or a skipped record's (`skipped`, read at that
/// record's input number alone: one that an earlier batch of the span's scope holds, as the
/// caller's batch holds it, too).
#[inline]
fn holder_record<'r>(
    holder: usize,
    first: usize,
    record: &impl Fn(usize) -> Option<QueryRecordRef<'r>>,
    skipped: Option<SkippedOf<'_, 'r>>,
) -> Option<QueryRecordRef<'r>> {
    match holder.checked_sub(SKIPPED_HOLDER) {
        None => record(holder),
        Some(n) => skipped_record(n, first, skipped?),
    }
}

/// The skipped record `n` of [`holder_record`].
#[inline(never)]
fn skipped_record<'r>(
    n: usize,
    first: usize,
    skipped: SkippedOf<'_, 'r>,
) -> Option<QueryRecordRef<'r>> {
    (skipped.read)(first, n..n + 1)
        .records
        .into_iter()
        .find_map(|skipped| (skipped.number == n).then_some(skipped.record))
}

/// The query Bioseq that a pairwise report shows for a database sequence
/// ([`FoundFrom::shown_query`]).
#[derive(Clone, Copy, Debug)]
pub enum ShownQuery<'a> {
    /// Found for the sequence's Seq-align id: the report writes the query's record.
    Found(&'a FoundBioseq),
    /// Named by the sequence's display id: its description line writes the query's title
    /// ([`FoundFrom::shown_query`]), or its SAM records the query's length and letters
    /// ([`FoundFrom::row_query`]).
    Described(&'a FoundBioseq),
}

impl<'a> ShownQuery<'a> {
    /// The query Bioseq found for the sequence's Seq-align id.
    pub(crate) fn found(self) -> Option<&'a FoundBioseq> {
        match self {
            ShownQuery::Found(found) => Some(found),
            ShownQuery::Described(_) => None,
        }
    }

    /// The query Bioseq, by either id.
    pub(crate) fn bioseq(self) -> &'a FoundBioseq {
        match self {
            ShownQuery::Found(bioseq) | ShownQuery::Described(bioseq) => bioseq,
        }
    }
}

/// [`FoundShown`] as a call whose queries are the run's searched queries from `first` asks it
/// (`FoundShown::numbered_from`), by the notes of the scope `scope` that its report keeps
/// ([`FoundFrom::in_scope`]; one batch's by default); the default asks nothing.
#[derive(Clone, Copy, Debug, Default)]
pub struct FoundFrom<'a> {
    seen: Option<&'a FoundShown>,
    first: usize,
    end: usize,
    scope: crate::blastinput::query_batch::QueryScopeSpan,
}

impl<'a> FoundFrom<'a> {
    /// This view as a report that keeps the scope `scope` reads it (`FoundWriters::span_of`,
    /// `QueryScopeSpan::of`): outfmt 5 of a database search reads the run's scope's notes where
    /// the call keeps them apart from one batch's ([`FoundShown::run_notes`], decision
    /// KB-65-PERFMT), every other report the call's.
    #[inline]
    pub(crate) fn in_scope(self, scope: crate::blastinput::query_batch::QueryScopeSpan) -> Self {
        Self { scope, ..self }
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2295-2314
    /// This view as the one walk of a call's loads reads it, whose formats answer `after` to a
    /// throw: by the run's scope where outfmt 5 alone reads the subjects (also after outfmt 8 or
    /// 11), else by one batch's, as the formats beside outfmt 5 read them (`scopes_apart`,
    /// `common::database::FormatBatches::scopes_apart`; also where `after` is a refusal, of formats
    /// that the call's other searches by hit list size write): a sequence that only outfmt 5's scope
    /// finds as a query is loaded and checked as those formats show it.
    pub(crate) fn in_loads_scope(
        self,
        after: super::db_subject::FormatThrow,
        scopes_apart: bool,
    ) -> Self {
        let run = after.keeps_scope() == Some(true) && !scopes_apart;
        self.in_scope(crate::blastinput::query_batch::QueryScopeSpan::of(
            false, run,
        ))
    }

    /// The notes of this view's scope ([`FoundShown::notes_of`]).
    #[inline]
    fn notes(&self) -> Option<&'a ScopeNotes> {
        self.seen.map(|seen| seen.notes_of(self.scope))
    }

    /// The query Bioseq that the scope of the call's query `query` finds for the database
    /// sequence `ordinal`.
    #[inline]
    pub fn of(&self, query: usize, ordinal: u32) -> Option<&'a FoundBioseq> {
        self.notes()?.of(self.first + query, ordinal)
    }

    /// The taxonomies of the query Bioseqs that the scopes of the call's queries find for
    /// database sequences ([`FoundFrom::of`], of this view's scope's notes), in any order: the
    /// taxids that their rows look up in the taxonomy database
    /// (`report::tabular::TabularNames::look_up`), as NCBI's `x_SetTaxInfo` and `x_SetTaxInfoAll`
    /// do for the found Bioseq.
    pub fn taxonomies(&self) -> impl Iterator<Item = &'a crate::report::tabular::TabularTaxonomy> {
        let calls = self.first..self.end;
        self.notes().into_iter().flat_map(move |notes| {
            let calls = calls.clone();
            notes
                .pairs
                .iter()
                .filter(move |((query, _), _)| calls.contains(query))
                .map(|(_, found)| found.taxonomy())
        })
    }

    /// The query Bioseq of [`FoundFrom::of`], with whether it is the call's query `query`'s own
    /// ([`FoundShown::of_with_own_in`]).
    #[inline]
    pub fn of_with_own(&self, query: usize, ordinal: u32) -> Option<(&'a FoundBioseq, bool)> {
        let seen = self.seen?;
        seen.of_with_own_in(seen.notes_of(self.scope), self.first + query, ordinal)
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/api/psi_pssm_input.cpp:440-447
    // psiblast's and deltablast's next or saved PSSM reads each included Seq-align's subject
    // range with a `CSeqVector` of its Seq-align id in the scope that the round's reports left,
    // which answers the id with a query's Bioseq before any data loader is asked (line RG-XT item
    // X7-2d, `blastp::blast_engine::psi_round::SubjectKeys::letters`).
    /// The query Bioseq whose letters a read by the Seq-align id of the database sequence (or
    /// `-subject` record) `ordinal` takes in the scope of the call's query `query`: `None` where
    /// the scope finds no query for it ([`FoundFrom::hides_ordinal`]), `Some(None)` where it finds
    /// one whose Bioseq LOSAT does not hold (a find by a generated id noted without the found
    /// query's record, [`FoundShown::note_generated_to`]).
    pub fn read_by_id(&self, query: usize, ordinal: u32) -> Option<Option<&'a FoundBioseq>> {
        match self.of(query, ordinal) {
            Some(bioseq) => Some(Some(bioseq)),
            None => self.hides_ordinal([query], ordinal).then_some(None),
        }
    }

    /// Whether some reported sequence is found as a query (not only described as one,
    /// [`FoundFrom::described_query`]).
    #[inline]
    pub fn any(&self) -> bool {
        self.notes().is_some_and(|notes| !notes.is_empty())
    }

    /// The query Bioseq whose title the description line of the database sequence `ordinal` in
    /// the pairwise report of the call's query `query` writes (`FoundShown::note_described`).
    #[inline]
    pub fn described_query(&self, query: usize, ordinal: u32) -> Option<&'a FoundBioseq> {
        self.notes()?.described_query(self.first + query, ordinal)
    }

    /// Whether a description line writes a found query's title in this view's scope
    /// ([`FoundFrom::described_query`]).
    #[inline]
    pub fn describes_any(&self) -> bool {
        self.notes().is_some_and(ScopeNotes::describes_any)
    }

    /// Whether the description line of the database sequence `ordinal` in the report of the call's
    /// query `query` writes the sequence's own title although the keys of the query's batch find a
    /// query for its id (`ScopeNotes::as_itself`): the refusals of the description tables
    /// (`common::database::refuse_display_ids_of_queries`), which ask those keys, leave it out.
    pub(crate) fn writes_itself(&self, query: usize, ordinal: u32) -> bool {
        self.notes()
            .is_some_and(|notes| notes.as_itself.contains(&(self.first + query, ordinal)))
    }

    /// Whether some reported sequence is found as a query or described as one ([`FoundFrom::any`],
    /// [`FoundFrom::described_query`]); where none is, `FoundShown::numbered_from` leaves the view
    /// empty and no report writes a found query's record.
    #[inline]
    pub fn shows_any(&self) -> bool {
        self.seen.is_some()
    }

    /// The query Bioseq whose record the pairwise reports write in the place of the database
    /// sequence `ordinal` of the call's query `query` (line RG item X7-3): the one that the scope
    /// finds for the sequence's Seq-align id ([`FoundFrom::of`]), else the one whose title its
    /// description line writes ([`FoundFrom::described_query`]).
    pub fn shown_query(&self, query: usize, ordinal: u32) -> Option<ShownQuery<'a>> {
        match self.of(query, ordinal) {
            Some(found) => Some(ShownQuery::Found(found)),
            None => self
                .described_query(query, ordinal)
                .map(ShownQuery::Described),
        }
    }

    /// The query Bioseq whose length and letters the SAM records (outfmt 17) of the call's query
    /// `query` write for the database sequence or `-subject` record `ordinal`: the one that the
    /// scope finds for its Seq-align id ([`FoundFrom::of`]), else the one that it finds for the
    /// display id that SAM names it by ([`DisplayLookup::Rows`]).
    #[inline]
    pub fn row_query(&self, query: usize, ordinal: u32) -> Option<ShownQuery<'a>> {
        match self.of(query, ordinal) {
            Some(found) => Some(ShownQuery::Found(found)),
            None => {
                (self.notes()?.row_query(self.first + query, ordinal)).map(ShownQuery::Described)
            }
        }
    }

    /// Whether the scope of some query of the run finds a query for the database sequence
    /// `ordinal` (`FoundShown::finds`); of a view of one batch ([`FoundFrom::narrow`]), whether
    /// that batch's does.
    pub fn finds(&self, ordinal: u32) -> bool {
        let first = if self.end == usize::MAX {
            0
        } else {
            self.first
        };
        self.notes()
            .is_some_and(|notes| notes.finds_in(first..self.end, ordinal))
    }

    /// Restricts this view to the query range `queries` (in the call's numbering), computing the
    /// run-numbered bounds once per batch for per-subject filters.
    #[inline]
    pub fn narrow(&self, queries: std::ops::Range<usize>) -> Self {
        let first = self.first.saturating_add(queries.start);
        let end = self.first.saturating_add(queries.end);
        Self {
            seen: self.seen.filter(|_| first < end),
            first,
            end,
            scope: self.scope,
        }
    }

    /// Whether the batch's scope ([`FoundFrom::narrow`]) finds a query for `ordinal`
    /// (`FoundShown::finds_in`).
    #[inline]
    pub fn finds_in_batch(&self, ordinal: u32) -> bool {
        self.notes()
            .is_some_and(|notes| notes.finds_in(self.first..self.end, ordinal))
    }

    /// A per-subject predicate for the batch's query range `queries` (in the call's numbering),
    /// precomputing the run-numbered bounds once per batch (`FoundFrom::narrow`).
    #[inline]
    pub fn in_batch(&self, queries: std::ops::Range<usize>) -> impl Fn(u32) -> bool + Copy + 'a {
        let batch = self.narrow(queries);
        move |ordinal| batch.finds_in_batch(ordinal)
    }

    /// Whether every reporting query (in the call's numbering) in `queries` finds a query for
    /// `ordinal` in its scope (`ScopeFinds::every`).
    pub fn hides_ordinal(&self, queries: impl IntoIterator<Item = usize>, ordinal: u32) -> bool {
        self.scope_finds(queries, ordinal).every
    }

    /// psiblast `-phi_pattern`: the query Bioseqs of the call's query `query` as the reports of
    /// its `results` pattern occurrences ask them, each occurrence a result of its own numbered
    /// from 0 (`FoundShown::numbered_from(0)` of the value): the scope of the query's batch
    /// finds the same query for a sequence in the report of every occurrence.
    #[cold]
    pub fn of_occurrences(&self, query: usize, results: usize) -> FoundShown {
        let mut occurrences = FoundShown::default();
        let Some(notes) = self.notes() else {
            return occurrences;
        };
        for (&(of, ordinal), bioseq) in &notes.pairs {
            if of == self.first + query {
                for occurrence in 0..results {
                    occurrences.add_pair(occurrence, ordinal, Arc::clone(bioseq));
                }
            }
        }
        occurrences
    }

    /// How the scopes of the reporting queries (in the call's numbering) in `queries`, the
    /// call's queries that report the database sequence `ordinal`, find a query for it
    /// ([`ScopeFinds`]): by a noted query Bioseq or a generated id
    /// ([`FoundShown::note_generated_to`]). NCBI's scope finds that query before calling the
    /// BLAST database data loader in each batch whose scope holds it. The one predicate of "the
    /// scope answers the sequence's id with a query" for both kinds of ids
    /// (`common::database::ShownHolders::shown`).
    pub fn scope_finds(
        &self,
        queries: impl IntoIterator<Item = usize>,
        ordinal: u32,
    ) -> ScopeFinds {
        let Some(notes) = self.notes() else {
            return ScopeFinds::default();
        };
        notes.scope_finds(queries.into_iter().map(|query| self.first + query), ordinal)
    }
}

/// How the scopes of a call's queries that report a database sequence find a query for its
/// Seq-align id (`FoundFrom::scope_finds`), which decides the record that the call's writers
/// write for it where its loads give another sequence's Bioseq
/// (`common::database::ShownHolders::shown`).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct ScopeFinds {
    /// The scope of every reporting query finds one (`FoundFrom::hides_ordinal`): NCBI's
    /// writers write the query's record in every batch.
    pub every: bool,
    /// The scope of some reporting query finds one by a generated id: NCBI's writers write the
    /// found query's record in its batch, which `check` lets through only where every report
    /// writes it as the sequence's own (`FoundWriters::generated_effect`).
    pub generated: bool,
}

/// The frame that NCBI's tabular formatter computes for a translated subject whose Bioseq handle
/// has length `bioseq_len`, from its 1-based alignment start `start1` (`s_start` in `tabular.cpp`,
/// which is the higher end on a minus strand) and strand `plus`.
///
/// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:1079-1083
/// NCBI reference (598d8ae6): c++/src/objtools/align_format/align_format_util.cpp:1233-1245
/// NCBI's `int` arithmetic, in 64 bits for a subject start of 2^31 or more (line RG-D2 item ls,
/// Owner Q-LS-OUT=A, 2026-11-30): a start and a length below 2^31 never overflow an `int` here,
/// so every frame of such values is NCBI's. The frame is -3..=3.
pub fn ncbi_frame(plus: bool, start1: i64, bioseq_len: usize) -> i32 {
    let start0 = start1 - 1;
    let frame = if plus {
        (start0 % 3) + 1
    } else {
        let diff = i64::from(bioseq_len as i32) - start0 - 1;
        -((diff % 3) + 1)
    };
    frame as i32
}

// NCBI reference (598d8ae6): c++/include/objtools/alnmgr/alnvec.hpp:288-310
// NCBI reference (598d8ae6): c++/include/objmgr/seq_vector_ci.hpp:517-525
// NCBI reference (598d8ae6): c++/src/objmgr/seq_vector_ci.cpp:631-644,720-728
// NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnvec.cpp:893-901
// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:970-986
/// Whether TBLASTX's table that reads the alignment's rows (`qseq`, `sseq`, the counts of the
/// default fields: `tblastx::report::translates_found_rows`) throws
/// `CAlnException::eTranslateFailure` when `GetWholeAlnSeqString` translates the subject row's
/// alignment slice (`[start0, end)` in 0-based nucleotide coordinates, strand `plus`) of a found
/// query Bioseq of length `seen_len`: `CSeqVector` clips at `seen_len` (empty when
/// `start0 >= seen_len` on plus, or when a minus-strand slice passes `seen_len` and its reversed
/// start wraps below zero), so only a plus-strand HSP straddling `seen_len` with a clipped length
/// not divisible by 3 throws.
pub fn tblastx_rows_throw(plus: bool, start0: usize, end: usize, seen_len: usize) -> bool {
    plus && start0 < seen_len && seen_len < end && !(seen_len - start0).is_multiple_of(3)
}

/// The first of the HSPs `spans` (the run's searched query, the subject's ordinal id, whether the
/// subject row is on the plus strand, and its 0-based nucleotide range `[start0, end)`) whose
/// subject row TBLASTX's tables, XML and JSON translate from a found query Bioseq noted in `seen`
/// (by the query's own, weak or generated id: [`FoundFrom::of`] of a view numbered from the run's
/// first searched query, of the notes that the translating reports read,
/// [`FoundShown::views_read`]) where [`tblastx_rows_throw`] holds: NCBI ends the run there, or
/// writes the query's XML or JSON report without its hits, so LOSAT refuses the sequence (the
/// callers, `tblastx::blast_engine::run_impl::refuse_rows_past_found_query_len` and
/// `check_found_records`).
pub(crate) fn first_rows_throw(
    seen: FoundFrom<'_>,
    spans: impl IntoIterator<Item = (usize, u32, bool, usize, usize)>,
) -> Option<(usize, u32)> {
    if !seen.any() {
        return None;
    }
    spans
        .into_iter()
        .find(|&(query, ordinal, plus, start0, end)| {
            seen.of(query, ordinal)
                .is_some_and(|found| tblastx_rows_throw(plus, start0, end, found.length()))
        })
        .map(|(query, ordinal, ..)| (query, ordinal))
}

/// One report of a run as the table of line RG item X7 sorts it: what it shows of a reported
/// database sequence that NCBI's scope finds as a query (`FoundWriters`).
#[derive(Clone, Copy, Debug)]
pub(crate) enum FoundWriter<'s> {
    /// The pairwise report (outfmt 0, also with `-html`): the found query's title and letters.
    Pairwise,
    /// The query-anchored formats (outfmt 1 to 4): the found query's title and letters.
    Anchored,
    /// BLAST XML (outfmt 5): the found query's title and letters; its scope is the run's
    /// (`FoundWriters::span_of`). Else as `Structured`.
    Xml,
    /// BLAST XML2 and JSON (outfmt 13 to 16): the found query's title and letters.
    Structured,
    /// A table (outfmt 6, 7, 10 and 20) or the organism report (outfmt 18, a `TabularSpec` of
    /// `TabularKind::TaxReport`) of these fields (`None`: the program's default fields of outfmt
    /// 6, 7 and 10).
    Table(Option<&'s crate::report::tabular::TabularSpec>),
    /// The organism report (outfmt 18) of a program that keeps no field list for it.
    TaxReport,
    /// SAM (outfmt 17): the target row's Bioseq, which is the subject's without `SR`, gives the
    /// CIGAR's trailing hard clip its length and, with `SQ`, SEQ its letters; with `SR` the
    /// subject's gives `@SQ LN:` its length (`target_letters`: `SQ` without `SR`;
    /// `subject_reference`: `SR`).
    Sam {
        target_letters: bool,
        subject_reference: bool,
    },
    /// The Seq-annots and the archive (outfmt 8, 9, 11 and 12), which write the Seq-align id alone.
    Annots,
    /// The archive (outfmt 11) of a `-subject` search, which writes every subject record's Bioseq,
    /// reported or not: NCBI writes there the found query's Bioseq in the subject's place (line
    /// RG-XT item X7-6, probe p812). A find by the query's own or weak id is written as that
    /// query's Bioseq where the program's rule writes such finds (`FoundWriters::finds_of`, which
    /// `query_batch::SubjectFinds::resolve` reads; `archive::RunRequests::with_found`, line RG-XT
    /// item X7-6c); a display find changes nothing.
    SubjectArchive,
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:675-706, 750-755
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:433, 497-498
// NCBI reference (598d8ae6): c++/src/objtools/format/sam_formatter.cpp:131-141, 179-187, 212-243
impl FoundWriter<'_> {
    /// Whether the report looks a reported sequence up in NCBI's scope by its Seq-align id: every
    /// one but the Seq-annots (outfmt 8, 9 and 12), which write the Seq-aligns as they are. Asked
    /// of a `-subject` search, whose archive is [`FoundWriter::SubjectArchive`].
    pub(crate) fn looks_seq_align_id_up(&self) -> bool {
        !matches!(self, FoundWriter::Annots)
    }

    /// The run's first searched query at whose report the writer looks the Seq-align id of a `-subject`
    /// record up that the query `reported` reports first ([`Self::looks_seq_align_id_up`]): the archive
    /// looks every record up at the run's first batch, reported there or not.
    fn first_own_lookup(&self, reported: usize) -> Option<usize> {
        let first = match self {
            FoundWriter::SubjectArchive => 0,
            _ => reported,
        };
        self.looks_seq_align_id_up().then_some(first)
    }

    /// How the report looks a reported sequence's display id up, apart from its Seq-align id: the
    /// one answer to "does this writer look the id up, and when" (when first in the run:
    /// [`FirstReports`]). The programs that note the lookups of a `-subject` run
    /// ([`RecordLookups::note`]'s `displays`) say the same from their own format types: BLASTN's
    /// `looks_display_ids_up`, TBLASTX's SAM number, BLASTX's none; a change here changes them. A
    /// description line writes the title of the Bioseq that it finds; SAM names the sequence by an
    /// accession of its Bioseq (`AdjustSeqIdType`, `ParsedSubject::sam_id`) and reads the length
    /// and the letters of the Bioseq that this id finds, at every record. No other report looks
    /// one up.
    pub(crate) fn display_lookup(&self) -> Option<DisplayLookup> {
        match self {
            FoundWriter::Pairwise | FoundWriter::Anchored => Some(DisplayLookup::Lines),
            FoundWriter::Sam { .. } => Some(DisplayLookup::Rows),
            _ => None,
        }
    }

    /// Whether NCBI's report makes a title for a `-subject` record without one (outfmt 0 to 5, 13
    /// to 16 and 18), which reads the records that its scope finds for the record's ids.
    pub(crate) fn makes_titles(&self) -> bool {
        match self {
            Self::Pairwise | Self::Anchored | Self::Xml | Self::Structured | Self::TaxReport => {
                true
            }
            Self::Table(spec) => spec.is_some_and(|spec| {
                matches!(spec.kind, crate::report::tabular::TabularKind::TaxReport)
            }),
            Self::Sam { .. } | Self::Annots | Self::SubjectArchive => false,
        }
    }
}

/// Whether the call's round makes psiblast's or deltablast's next or saved PSSM
/// (`FoundWriters::search_reads`), which reads the found query's letters by the Seq-align id in
/// the notes of one batch's scope (line RG-XT item X7-2d,
/// `blastp::blast_engine::psi_round::SubjectKeys::letters`), and which program's PSSM wording
/// applies where the run's scope (outfmt 5) and a batch's take other letters for a sequence
/// ([`scopes_pssm_refusal`]).
///
/// NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:296-310
/// NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:391-395,521-524,571-574
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum SearchReads {
    /// The search does not build a PSSM from the round's alignments.
    None,
    /// `psiblast` builds the next round's or saved PSSM from the round's alignments.
    Psiblast,
    /// `deltablast` builds the next round's or saved PSSM from the round's alignments.
    Deltablast,
}

impl SearchReads {
    /// The refusal effect text of the PSSM that the round makes ([`scopes_pssm_refusal`]).
    pub(crate) fn effect(self) -> Option<&'static str> {
        match self {
            SearchReads::None => None,
            SearchReads::Psiblast => Some(SEARCH_EFFECT),
            SearchReads::Deltablast => Some(DELTA_SEARCH_EFFECT),
        }
    }
}

/// Whether `program`'s default tabular fields (`FoundWriter::Table(None)`) read the found query
/// Bioseq's letters (`FoundMatch::aligned`): the single owner for both
/// [`FoundWriters::needs_found_letters`] and [`tabular_differs_for_generated_id`].
/// BLASTN's default fields do not fetch sequence letters; BLASTX throws before comparing letters.
///
/// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:900-986
fn default_tabular_reads_letters(program: crate::blastinput::app::Program) -> bool {
    use crate::blastinput::app::Program;
    !matches!(program, Program::Blastn | Program::Blastx)
}

/// Whether `program`'s rows of a reported sequence whose Bioseq the scope finds as a query read
/// that query's letters (`FoundBioseq::letters`, line RG item X7-2b: BLASTP's, with psiblast's,
/// deltablast's and rpsblast's, `blastp::blast_engine::report_prep::HeldLetters`; BLASTN's,
/// `blastn::pairwise::found_rows_into` and its SAM's `blastn::sam::add_blastn_sam`; TBLASTX's,
/// `tblastx::report::found_rows_into`, the translation of the found letters at the subject's
/// frame and range), so its reports write the query's Bioseq ([`FoundWriters::writes_found`]).
fn rows_read_found(program: crate::blastinput::app::Program) -> bool {
    use crate::blastinput::app::Program;
    matches!(
        program,
        Program::Blastp | Program::Blastn | Program::Tblastx
    )
}

/// Which finds of a reported database sequence as a query the call's reports may write as the
/// found query's Bioseq (`FoundWriters::finds`): the program's rule apart from its writers, the
/// one owner that both [`FoundWriters::shows_shown`] (own and weak ids under `-parse_deflines`)
/// and [`FoundWriters::writes_found`] (generated ids) read (line RG item X7-2b, review 1 A-B1,
/// A-S1).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum WrittenFinds {
    /// Finds by the query's own, weak and generated ids.
    All,
    /// Finds by a generated id only; a find by an own or weak id keeps LOSAT's refusal:
    /// RPSTBLASTN's (`blastx::report`).
    GeneratedOnly,
    /// Only reports that read no letters of the found query (`tabular_shows`, the organism report
    /// and Seq-annots) write an own or weak find; letter-reading tables and generated-id finds
    /// keep LOSAT's refusal (`writes_found` is false): psiblast's `-phi_pattern`, whose
    /// non-letter-reading occurrence tables and organism report show the query
    /// (`TabularSubjects::of_occurrences`, item PS8b), while its letter-reading occurrence lists
    /// are cloned before `HeldLetters::recounted` counts them on the found query's letters
    /// (decision XT-X7-2b-12: refused until line DBID's item phirc recounts the occurrence lists).
    WithoutRows,
    /// No find is written: psiblast's `-in_pssm` of a PSSM query whose Bioseq letters hold a
    /// lower-case iupacaa letter, which NCBI's found Bioseq shows and counts as it is (decision
    /// XT-115-6: refused as before X7-2b; the PSSM's letters in the found Bioseq are a later
    /// item). A find by a generated id then takes the comparison of
    /// [`FoundWriters::generated_effect`] (LOSAT's refusal where a report differs).
    Refused,
}

/// A run's reports as one owner of what they show for a reported database sequence that NCBI's
/// scope finds as a query (line RG item X7, decision XT-X7-1b): by the query's Seq-align id
/// (`query_batch::BatchQueries`) under `-parse_deflines` (`shows_shown`: KB-12's substitution,
/// `FoundShown::note`) or by a generated id (`writes_found`, else `generated_effect`).
#[derive(Clone, Debug)]
pub(crate) struct FoundWriters<'s> {
    pub program: crate::blastinput::app::Program,
    pub writers: Vec<FoundWriter<'s>>,
    /// Whether the call's round makes psiblast's or deltablast's next or saved PSSM, which reads
    /// the found query's letters in the notes of one batch's scope (line RG-XT item X7-2d): read
    /// only by [`check`]'s walk that notes each scope apart (`split`), which refuses a sequence
    /// whose letters the two scopes take apart ([`scopes_pssm_refusal`]); no report's verdict
    /// asks it.
    pub search_reads: SearchReads,
    /// Which finds the reports may write as the found query (the program's rule).
    pub finds: WrittenFinds,
    /// Whether the walk stands for each format's command line alone past LOSAT's refusals of a
    /// find of an earlier batch's query beside outfmt 5 ([`is_interim`]; [`Self::alone_view`]):
    /// a report whose scope holds one batch finds what that batch's scope alone finds (`check`).
    pub alone: bool,
    /// Whether the walk notes each scope's finds apart ([`FoundShown::run_notes`], [`check`]): set
    /// by [`per_format`] on its walks after the union of formats that keep the run's scope
    /// (outfmt 5) and one batch's refused a find that the two scopes take apart
    /// (`common::database::run_scope_refusal`, decision KB-65-PERFMT); `false` in every
    /// program's writers.
    pub split: bool,
}

impl FoundWriters<'_> {
    /// Whether any writer in `self` reads the found query Bioseq's letters
    /// (`FoundMatch::aligned`) for an HSP with Seq-align identities `num_ident`: `false` when only
    /// the length (`slen`, `sframe`/`frames`, SAM without `SQ` or with `SR`) or TBLASTX `qseq`
    /// straddling is needed, so callers can compare against `SeqDb`'s stored length without
    /// decoding the database sequence's letters.
    pub(crate) fn needs_found_letters(&self, num_ident: usize) -> bool {
        self.writers.iter().any(|writer| match *writer {
            FoundWriter::Sam { target_letters, .. } => target_letters,
            FoundWriter::Table(None) => default_tabular_reads_letters(self.program),
            FoundWriter::Table(Some(spec)) => {
                spec.kind != crate::report::tabular::TabularKind::TaxReport
                    && found_fields(spec, self.program, num_ident).letters
            }
            // The `-subject` archive reads no letter of a found query: it writes the Bioseq.
            FoundWriter::SubjectArchive => false,
            _ => false,
        })
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:946-986
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:791-792
    // NCBI reference (598d8ae6): c++/include/objtools/alnmgr/alnvec.hpp:297-309
    /// Whether a writer in `self` reads the aligned strings of an HSP's rows (NCBI's `CAlnVec`),
    /// which read the subject's bases through NCBI's data loader
    /// (`common::database::LoadedParts`): the pairwise report, the query-anchored formats, the XML
    /// and JSON family, SAM with `SQ` and without `SR`, and a table with `qseq`, `sseq`, `btop`,
    /// `positive` or `ppos`, or, except BLASTN's tables (which NCBI's BLASTN writes without
    /// fetching the sequences), `nident`, `mismatch` or `pident` (the default fields have the last
    /// two). The organism report and the Seq-annots read none.
    pub(crate) fn reads_aligned_rows(&self) -> bool {
        use crate::report::tabular::TabularField::*;
        let counts = self.program != crate::blastinput::app::Program::Blastn;
        self.writers.iter().any(|writer| match *writer {
            FoundWriter::Pairwise
            | FoundWriter::Anchored
            | FoundWriter::Xml
            | FoundWriter::Structured => true,
            FoundWriter::Table(None) => counts,
            FoundWriter::Table(Some(spec)) => {
                spec.kind != crate::report::tabular::TabularKind::TaxReport
                    && (spec.has_any(&[QuerySeq, SubjectSeq, Btop, Positives, PercentPositives])
                        || (counts && spec.has_any(&[NumIdentical, Mismatches, PercentIdentical])))
            }
            FoundWriter::Sam { target_letters, .. } => target_letters,
            FoundWriter::TaxReport | FoundWriter::Annots | FoundWriter::SubjectArchive => false,
        })
    }

    /// Whether every writer in `self` is a table known to write nothing of a query without rows
    /// (outfmt 6, 10 and 20; not the comment lines of outfmt 7).
    fn shows_rows_alone(&self) -> bool {
        use crate::report::tabular::TabularKind;
        self.writers.iter().all(|writer| {
            let FoundWriter::Table(Some(spec)) = writer else {
                return false;
            };
            !matches!(spec.kind, TabularKind::Commented | TabularKind::TaxReport)
        })
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/taxFormat.cpp:996-1000
    /// What no writer in `self` shows of a found query and of the reporting one ([`HiddenParts`]). The
    /// organism report lists no sequence without a taxid, as a found query is. The default fields of
    /// the tables (`None`) are those of outfmt 7 too, whose comments show the reporting query's title:
    /// as in every run before, LOSAT shows there the title of the query that it repeats.
    fn hidden_parts(&self) -> HiddenParts {
        use crate::report::tabular::{TabularField::*, TabularKind};
        // Every other field of ids writes an accession, with or without its version.
        let ids = |spec: &crate::report::tabular::TabularSpec, whole: &[_], gis: &[_]| {
            if spec.has_any(whole) {
                HiddenIds::None
            } else if spec.has_any(gis) {
                HiddenIds::Names
            } else {
                HiddenIds::All
            }
        };
        let organisms = HiddenParts {
            reporter: false,
            ..HiddenParts::ALL
        };
        let of = |writer: &FoundWriter<'_>| match *writer {
            FoundWriter::Annots => HiddenParts::ALL,
            FoundWriter::TaxReport => organisms,
            FoundWriter::Sam { target_letters, .. } => HiddenParts {
                length: false,
                letters: !target_letters,
                reporter_length: false,
                reporter_letters: !target_letters,
                ..HiddenParts::ALL
            },
            FoundWriter::Table(None) => {
                let blastn = self.program == crate::blastinput::app::Program::Blastn;
                HiddenParts {
                    length: blastn,
                    letters: blastn,
                    reporter_letters: blastn,
                    ..HiddenParts::ALL
                }
            }
            FoundWriter::Table(Some(spec)) if spec.kind == TabularKind::TaxReport => organisms,
            FoundWriter::Table(Some(spec)) => {
                let fields = found_fields(spec, self.program, 1);
                let letters = !(fields.letters || fields.throws);
                HiddenParts {
                    all_ids: false,
                    ids: ids(
                        spec,
                        &[SubjectSeqId, SubjectAllSeqIds],
                        &[SubjectGi, SubjectAllGis],
                    ),
                    title: true,
                    length: !(fields.length || fields.frames || fields.throws),
                    letters,
                    reporter: spec.kind != TabularKind::Commented,
                    reporter_ids: ids(spec, &[QuerySeqId], &[QueryGi]),
                    // `qcovhsp` is of the length searched, the query's own.
                    reporter_length: !spec.has_any(&[
                        QueryLength,
                        QueryCovSubject,
                        QueryCovUniqSubject,
                    ]),
                    reporter_letters: letters && !spec.has(QuerySeq),
                }
            }
            // Their labels are an accession and its version, or with `-show_gis` the GI.
            FoundWriter::Pairwise | FoundWriter::Anchored => HiddenParts {
                ids: HiddenIds::Names,
                reporter_ids: HiddenIds::All,
                ..HiddenParts::default()
            },
            FoundWriter::Xml | FoundWriter::Structured | FoundWriter::SubjectArchive => {
                HiddenParts {
                    reporter_ids: HiddenIds::All,
                    ..HiddenParts::default()
                }
            }
        };
        (self.writers.iter().map(of)).fold(HiddenParts::ALL, HiddenParts::of_both)
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:264,498
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/taxFormat.cpp:925-926
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:522-567,828-840
    /// Whether a writer in `self` writes the title that NCBI makes of the whole Bioseq of a query
    /// that the scope finds for a reported database sequence (`QuerySource::titles`): the
    /// pairwise report, the query-anchored formats, the XML and JSON family and the organism
    /// report (its line's title). The tables write none (`stitle` and `salltitles` read a
    /// Blast-def-line set alone, which the found Bioseq does not have: `N/A`; their ids read the
    /// title only for a `lcl|Subject_` or `gnl|BL_ORD_ID` id, which the found record's own rule
    /// keeps, `QueryRecordRef::found_titles`), nor do SAM (the Seq-ids) and the Seq-ids of the
    /// Seq-annots and the archive. The same for every call of a run: the run's formats.
    pub(crate) fn reads_found_title(&self) -> bool {
        self.writers.iter().any(|writer| match *writer {
            FoundWriter::Pairwise
            | FoundWriter::Anchored
            | FoundWriter::Xml
            | FoundWriter::Structured
            | FoundWriter::TaxReport => true,
            FoundWriter::Table(spec) => {
                spec.is_some_and(|spec| spec.kind == crate::report::tabular::TabularKind::TaxReport)
            }
            // The `-subject` archive writes the found query's Bioseq, not a title made of it.
            FoundWriter::Sam { .. } | FoundWriter::Annots | FoundWriter::SubjectArchive => false,
        })
    }
}

/// What NCBI does with a sequence found by a generated id in the pairwise report.
pub(crate) const PAIRWISE_EFFECT: &str =
    "shows that query in its place in the pairwise report (outfmt 0)";

/// What NCBI does with it in the query-anchored formats.
pub(crate) const QUERY_ANCHORED_EFFECT: &str =
    "shows that query in its place in the query-anchored formats (outfmt 1 to 4)";

/// What NCBI does with it in BLAST XML, XML2 and JSON (RPSBLAST gets the query's title for the
/// entry, BLASTX and RPSTBLASTN an exception from the Seq-align's conversion and half a document
/// or none; PS15a-1, PS15a-2); with outfmt 5 the formatter keeps its scope for the run, where a
/// later batch's query with that id is searched as the database sequence (`b1.bp.q2x.f5`).
pub(crate) const XML_EFFECT: &str = "takes that query for it in BLAST XML, XML2 and JSON (outfmt \
     5, 13 to 16), and with outfmt 5, whose scope it keeps for the run, searches a later batch's \
     query with that id as the database sequence";

/// What NCBI does with a database sequence that the run's scope of outfmt 5 finds as an earlier
/// batch's query, in a report of one call beside outfmt 5 whose own command line keeps the scope
/// of one batch (`FoundWriters::span_of`), which does not hold that query: that report shows the
/// sequence itself. A walk of both reports refuses the find ([`earlier_batch_refusal`]): every one
/// of a query read with `-parse_deflines`, after which each report's finds are noted apart and
/// written ([`per_format`]); one of a generated id where that report would write the found query
/// apart from the sequence (`FoundWriters::generated_effect`), whose bytes LOSAT's call does not
/// write yet (line RG item X7-2h, lead answers L17 and L18).
pub(crate) const EARLIER_BATCH_EFFECT: &str = "keeps the run's scope, which holds that query, \
     only for outfmt 5, and shows the sequence itself in the formats whose scope holds one batch";

/// What NCBI does with a database sequence that the run's scope of outfmt 5 finds as several
/// queries (`Found::Several`), in a report of one call beside outfmt 5 whose own command line
/// keeps the scope of one batch: that report finds a query for it only where the batch that
/// reports it holds one of them (then as that batch's scope takes it: the query, or by the Seq-id
/// type and release or the better weak match, `refuse_id_of_a_query`), else shows the sequence
/// itself. The scope does not tell their batches, so the words name both outcomes
/// ([`earlier_batch_refusal`] of [`EarlierFind::Several`]; line RG item X7-2h, lead decision
/// ad-RG-XT-78 of 2026-12-16).
pub(crate) const SEVERAL_QUERIES_EFFECT: &str = "keeps the run's scope, which holds them, only \
     for outfmt 5, and in the formats whose scope holds one batch can take one of them for it \
     where the query batch that reports it holds one, else shows the sequence itself";

/// [`SEVERAL_QUERIES_EFFECT`] of several queries found by the sequence's display id, which only
/// the description lines look up: only where the batches keep no keys, which no call reaches
/// (`common::database::DisplayIdScope::find`; review rv2011g L2 of line RG-KB).
pub(crate) const SEVERAL_DISPLAY_EFFECT: &str = "keeps the run's scope, which holds them, only \
     for outfmt 5, and in the description lines (outfmt 0 to 4), whose scope holds one batch, can \
     show the title of one of them where the query batch that reports it holds one, else shows \
     the sequence's own title";

/// What NCBI does with it in the tables and the organism report where they differ
/// (`tabular_differs_for_generated_id`).
pub(crate) const TABLE_EFFECT: &str = "takes that query for it in the tables (outfmt 6, 7, 10 and \
     20) whose fields show what it finds by that id and in the organism report (outfmt 18) of a \
     sequence with a taxid where a taxonomy database is found (BLASTX's and RPSTBLASTN's tables \
     can stop with an exception)";

// NCBI BLAST+ 2.17.0 (review RR3-b N2 of line RG X7-6, probe `RR3-b_work/n4`, 2026-12-09): with
// outfmt 15 and 16 the error is on stderr and the document has no report of that query
// (`{"BlastOutput2": [ ]}`, an empty `<BlastXML2>`); with outfmt 5 the query's `<Iteration>` and
// `<Iteration_hits>` are open when `</BlastOutput_iterations>` comes; each exits 0.
/// What NCBI does with it in TBLASTX's reports that translate the alignment's rows (the tables
/// that read them, BLAST XML, XML2 and JSON) where an HSP straddles the found query's end
/// ([`first_rows_throw`]).
pub(crate) const ROWS_EFFECT: &str = "stops with an exception in the tables (outfmt 6, 7, 10 and \
     20) whose fields read the alignment's rows and in BLAST JSON and XML2 files (outfmt 13 and \
     14), and in BLAST XML, XML2 and JSON (outfmt 5, 15 and 16) reports an error and exits 0 with \
     that query's report left out (outfmt 15 and 16) or its iteration left open (outfmt 5, not \
     well-formed XML), where an HSP passes the end of that query (TBLASTX)";

/// What NCBI does with it in psiblast's rounds after the first and in a saved PSSM.
pub(crate) const SEARCH_EFFECT: &str = "makes the next round's PSSM, or the PSSM it saves, from \
     that query's letters in its place (psiblast)";

/// What NCBI does with it in deltablast's rounds after the first and in a saved PSSM.
pub(crate) const DELTA_SEARCH_EFFECT: &str = "makes the next round's PSSM, or the PSSM it saves, \
     from that query's letters in its place (deltablast)";

/// What NCBI does with it in SAM where the found query's length or letters (or with `SR` its
/// Seq-id, which has an `@SQ` line of its own) are not the sequence's.
pub(crate) const SAM_EFFECT: &str = "takes that query's length (and with SQ its letters) for it \
     in SAM (outfmt 17)";

/// What NCBI does with it in the archive of a `-subject` search (`FoundWriter::SubjectArchive`).
pub(crate) const SUBJECT_ARCHIVE_EFFECT: &str =
    "writes that query's Bioseq in its place in the BLAST archive (outfmt 11)";

/// What NCBI does with it where the run loads it (`SeenRun::loads_found`) and its loads of a
/// sequence with a taxid write texts of the taxonomy database
/// (`common::database::TaxdbRun::loads_write_texts`).
pub(crate) const LOAD_EFFECT: &str =
    "loads nothing of it, where LOSAT's load writes the taxonomy database's messages";

impl FoundWriters<'_> {
    /// Whether every report shows NCBI's bytes for a sequence that the scope finds by its own
    /// Seq-align id under `-parse_deflines` (KB-12, `FoundShown::note`): a table that reads no
    /// letter of the found Bioseq and the organism report (`tabular_shows`), the Seq-annots and
    /// the archive, the pairwise report and the query-anchored formats where [`Self::finds_of`]
    /// gives [`WrittenFinds::All`] (line RG item X7-3), or every report writes the found query
    /// ([`Self::writes_found`]), in a program
    /// that writes own-id finds ([`WrittenFinds::All`]). psiblast's and deltablast's next or saved
    /// PSSM, made after the round's report, reads the found query's letters by the Seq-align id
    /// as NCBI's scope gives them, of several queries the one that NCBI's batches take
    /// (`FoundShown::note_found`, decision KB-84-2011-B1; line RG-XT item X7-2d,
    /// `blastp::blast_engine::psi_round::SubjectKeys::letters`), so a call that makes one writes
    /// these finds as any other call. The callers add the run's conditions (the taxonomy
    /// database's texts of a load). The verdict is the AND of
    /// [`Self::shows_one`] over the writers (line RG item X7-2h): each report shows NCBI's bytes
    /// as its own command line would, whatever the other formats of the call are; [`per_format`]
    /// asks the formats apart where the call's set fails.
    pub(crate) fn shows_shown(&self) -> bool {
        self.finds_gate() && self.writers.iter().all(|writer| self.shows_one(writer))
    }

    /// Whether the report `writer` of the call alone shows NCBI's bytes for a sequence that the
    /// scope finds by its own Seq-align id ([`Self::shows_shown`] of the one-writer set, line RG
    /// item X7-2h): the verdict of that format's command line run alone, which
    /// [`Self::shows_shown`] ANDs over the call's writers and [`per_format`] reads for each
    /// format apart.
    pub(crate) fn shows_one(&self, writer: &FoundWriter<'_>) -> bool {
        self.finds_gate() && (self.writes_one(writer) || self.shows_per_writer(writer))
    }

    /// The program's rule that every writer's own-id verdict shares: the program writes own-id
    /// and weak finds ([`WrittenFinds::All`] or [`WrittenFinds::WithoutRows`]).
    fn finds_gate(&self) -> bool {
        matches!(self.finds, WrittenFinds::All | WrittenFinds::WithoutRows)
    }

    /// The writer's own arm of [`Self::shows_one`] where it does not write the found query's
    /// Bioseq ([`Self::writes_one`]): the tables that read no letter of it, the organism report,
    /// the Seq-annots, the `-subject` archive and, where [`Self::finds_of`] gives
    /// [`WrittenFinds::All`], the pairwise report and the query-anchored formats.
    fn shows_per_writer(&self, writer: &FoundWriter<'_>) -> bool {
        match *writer {
            // The `-subject` archive writes the finds `SubjectFinds::resolve` hands it (resolve
            // refuses those that `finds_of` does not write; line RG-XT item X7-6c).
            FoundWriter::Annots | FoundWriter::TaxReport | FoundWriter::SubjectArchive => true,
            FoundWriter::Table(spec) => tabular_shows(spec, self.program),
            FoundWriter::Pairwise | FoundWriter::Anchored => {
                self.finds_of(writer) == WrittenFinds::All
            }
            _ => false,
        }
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:433, 497-498
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:2279-2331, 2479
    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1987-1990, 4495
    // NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnseq.cpp:213-262
    /// Which finds the writer `writer` of the call writes as the found query (line RG item X7-3,
    /// RG-XT's Q-XT2): the program's rule `finds` narrowed by the writer's family. The pairwise
    /// report (outfmt 0, also with `-html` and `-show_gis`) and the query-anchored formats
    /// (outfmt 1 to 4) write an own or weak find, every program's writers reading the found
    /// query's record for the description line, the heading and the rows' labels and its letters
    /// and length for the rows (each program's writers below); their generated-id finds keep
    /// [`PAIRWISE_EFFECT`] and [`QUERY_ANCHORED_EFFECT`] ([`Self::writes_found`]). The structured
    /// reports (BLAST XML, XML2 and JSON) answer [`WrittenFinds::Refused`] here: they write the
    /// found query where the program's rows read it ([`Self::writes_one`], line RG item X7-2c),
    /// which [`Self::shows_one`] reads for them, each format of a call alone (line RG item
    /// X7-2h). The `-subject` archive (outfmt 11) writes the program's rule `finds` as the found
    /// query's Bioseq in every program (`archive::RunRequests::with_found`, line RG-XT item X7-6c).
    ///
    /// Every program's pairwise report (outfmt 0) and query-anchored formats (outfmt 1 to 4) write a
    /// reported sequence whose Bioseq the scope finds as a query from that query's Bioseq (line RG
    /// item X7-3: NCBI's formatter reads the found Bioseq for the description line, the
    /// heading, `Length=` and the rows; in outfmt 1 to 4 `CAlnVec` reads its letters,
    /// `x_FillSeqid` labels its rows by its Seq-ids and a query's own Bioseq takes the query's row):
    /// BLASTP's, with psiblast's, deltablast's and rpsblast's (`report::pairwise::FoundRecords`,
    /// which `blastp::blast_engine::report_prep::HeldLetters` keeps beside the found letters and own
    /// pairs, read by `blastp::blast_engine::anchored::AnchoredSequences` too), and BLASTN's
    /// (`blastn::blast_engine::run`'s records, its rows `blastn::pairwise::Rows::found_at`, which
    /// `blastn::anchored::AnchoredSequences` reads too). Their description tables in outfmt 1 to 4
    /// are the pairwise report's. BLASTX's, RPSTBLASTN's too (`blastx::report`'s `found_records` and
    /// its rows, `pairwise_hits`: the found query's nucleotide letters as they are in the protein
    /// row's place, its length; `blastx::anchored::AnchoredSequences` reads them too), TBLASTX's
    /// (`tblastx::blast_engine::run_impl`'s `found_records` and its rows,
    /// `tblastx::report::PairwiseRows::hit`: the translation of the found query's letters that its
    /// tables read, `found_rows_into`, its length and frame, and NCBI's per-HSP skip where that
    /// translation throws, [`tblastx_rows_throw`]; `tblastx::anchored::AnchoredSequences` reads the
    /// found letters, which its sections translate), and TBLASTN's
    /// (`tblastn::stage_e_report::render`'s `found_list` and its rows, `found_query_rows`: the found
    /// protein query's letters as the display reads and translates them in the nucleotide row's
    /// place, `query_anchored::aln_vec::read_aln_rows` as blast_formatter's, its length and frame,
    /// and the per-HSP skip where that translation throws; `tblastn::anchored::AnchoredSequences`
    /// reads the found letters in the found Bioseq's molecule, `shown_bioseq::FoundBioseq::protein`)
    /// write them in both, with the query's own Bioseq on the query's row (line RG item X7-3 PR-D).
    pub(crate) fn finds_of(&self, writer: &FoundWriter<'_>) -> WrittenFinds {
        match writer {
            FoundWriter::Xml | FoundWriter::Structured => WrittenFinds::Refused,
            _ => self.finds,
        }
    }

    /// Whether a writer of the call reads the load of a reported sequence that the scope finds as
    /// a query, where the run's walk loads it (`SeenRun::loads_found`): the pairwise report and
    /// the query-anchored formats, which read the reported sequences one by one where the batch's
    /// prefetch fails (`db_subject::HitLoads::pairwise_report`) and end the program where that
    /// load throws (`ParsedSubject::lookup_throws`), where NCBI loads nothing of such a sequence
    /// and writes its report (probe `pr70thr` of line RG-KB, 2026-12-23: outfmt 0 to 4 of BLASTX
    /// and TBLASTN). The Seq-annots, the archive and the organism report (outfmt 8, 9, 11, 12 and
    /// 18) read no such load and write the same bytes with the guard of `check` as without it.
    /// BLASTX's and RPSTBLASTN's prefetch does not fail at the found sequence itself
    /// (`common::database::BatchPrefetch::prefetch_fails_in`): their reports read one by one only
    /// where the prefetch is off, throws at an unranged row or fails at another sequence. The guard
    /// refuses all the same, but for a profile past RPSTBLASTN's cut, which no report reads.
    /// Only BLASTX's walk (with RPSTBLASTN's) loads such a sequence for its reports (X7-3 PR-D);
    /// TBLASTN's leaves it out, but its loads still count the batch's prefetch as failed, and its
    /// default tables, BLAST XML and the organism report read a throw of the call's record
    /// (`common::database::BatchPrefetch::prefetch_fails_among`). BLASTP's walk
    /// leaves it out (`db_subject::CallReads::found`), as do BLASTN's and TBLASTX's, and
    /// psiblast's and deltablast's next or saved PSSM takes the found query's letters without a
    /// load (line RG-XT item X7-2d, `blastp::blast_engine::psi_round::SubjectKeys::letters`), so
    /// their reports write NCBI's bytes for a found sequence whose lookup throws (rows
    /// `db.fqb.q.it2.0` and `db.fqb.dl.qa.it2.0` of PS-FQB, #2022: `pdbdual`'s dual record).
    pub(crate) fn reads_found_loads(&self) -> bool {
        use crate::blastinput::app::Program;
        matches!(self.program, Program::Blastx | Program::Tblastn)
            && self
                .writers
                .iter()
                .any(|writer| matches!(writer, FoundWriter::Pairwise | FoundWriter::Anchored))
    }

    /// Whether the call's pairwise report (outfmt 0) and query-anchored formats (outfmt 1 to 4)
    /// write a `-subject` record that NCBI's scope finds as a query from that query's Bioseq
    /// (line RG-XT item X7-6, read by `query_batch::SubjectFinds::resolve`): BLASTP's, with
    /// psiblast's, deltablast's and rpsblast's (`blastp::blast_engine`'s `found_at` and
    /// `subject_described`, by subject index), and BLASTN's
    /// (`blastn::blast_engine::report_write::found_records`). BLASTX's, RPSTBLASTN's, TBLASTN's
    /// and TBLASTX's write the found query's Bioseq for a `-db` search's reported sequence
    /// ([`Self::finds_of`], line RG item X7-3 PR-D), not for a `-subject` record: there they keep
    /// LOSAT's refusal.
    pub(crate) fn pairwise_reads_subject_finds(&self) -> bool {
        use crate::blastinput::app::Program;
        matches!(self.program, Program::Blastp | Program::Blastn)
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:433, 497-498
    /// Whether the call's pairwise report (outfmt 0, also with `-html` and `-show_gis`) or
    /// query-anchored formats (outfmt 1 to 4, whose description tables are the pairwise
    /// report's) write in a description line the title of the query that NCBI's scope finds by
    /// the line's display id (line RG item X7-3, [`FoundShown::note_described`]): where such a
    /// writer writes own and weak finds ([`Self::finds_of`]); the description tables of a writer
    /// that does not write these finds refuse it on their own
    /// (`common::database::refuse_display_id_of_a_query`). A next or saved PSSM of psiblast and
    /// deltablast reads its subjects by their Seq-align ids, never by a display id, so a call that
    /// makes one writes the title as any other (line RG-XT item X7-2d).
    pub(crate) fn describes_found(&self) -> bool {
        self.writers.iter().any(|writer| {
            matches!(writer, FoundWriter::Pairwise | FoundWriter::Anchored)
                && self.finds_of(writer) == WrittenFinds::All
        })
    }

    /// The kinds of lookups of a display id that the call's writers make and LOSAT writes: the
    /// description lines' ([`Self::describes_found`]) and SAM's.
    pub(crate) fn display_lookups(&self) -> impl Iterator<Item = DisplayLookup> {
        let sam = self.finds == WrittenFinds::All
            && (self.writers.iter())
                .any(|writer| writer.display_lookup() == Some(DisplayLookup::Rows));
        let lines = self.describes_found().then_some(DisplayLookup::Lines);
        lines.into_iter().chain(sam.then_some(DisplayLookup::Rows))
    }

    /// Whether every report of the run writes NCBI's bytes for a reported sequence from the
    /// Bioseq of the query that the scope finds for it (line RG item X7-2b, decision XT-X7-2c:
    /// [`FoundShown`] holds it, by the query's own, weak or generated id): the tables (outfmt 6,
    /// 7, 10 and 20) and the organism report (outfmt 18) write the query's record, length and the
    /// rows of its letters (`report::row_letters::shown_subject_row`), the Seq-annots and the
    /// archive the Seq-align id, BLAST XML, XML2 and JSON (outfmt 5, 13 to 16, line RG item
    /// X7-2c) the query's names, `Hit_len` and the rows (`blast_xml::SubjectNameCache::hit`), in
    /// a program whose rows read the found query's letters ([`rows_read_found`]), and SAM
    /// (BLASTN's) the query's length and letters and the SAM id that `GetAccVer` gives from the
    /// Seq-align id and the query's ids (`ParsedSubject::sam_id_found_as`). The pairwise and
    /// query-anchored reports (X7-3) keep LOSAT's refusal of these finds (the pairwise report and
    /// the query-anchored formats write own and weak finds, [`Self::shows_shown`] by
    /// [`Self::finds_of`]). The rows of TBLASTX's tables, which NCBI ends where an HSP straddles
    /// the found query's end, are checked apart ([`first_rows_throw`]). Never where the program
    /// writes no find
    /// ([`WrittenFinds::Refused`]).
    pub(crate) fn writes_found(&self) -> bool {
        self.writes_here() && self.writers.iter().all(Self::in_written_family)
    }

    /// Whether the report `writer` alone writes the found query's Bioseq ([`Self::writes_found`]
    /// of the one-writer set, line RG item X7-2h): [`Self::shows_one`]'s letter-reading arm.
    pub(crate) fn writes_one(&self, writer: &FoundWriter<'_>) -> bool {
        self.writes_here() && Self::in_written_family(writer)
    }

    /// The program's side of [`Self::writes_found`]: it writes the finds by generated (and, with
    /// [`WrittenFinds::All`], own) ids and its rows read the found query's letters.
    fn writes_here(&self) -> bool {
        matches!(self.finds, WrittenFinds::All | WrittenFinds::GeneratedOnly)
            && rows_read_found(self.program)
    }

    /// The reports whose rows write the found query's Bioseq where the program's rows read it
    /// (not `FoundWriter::SubjectArchive`, which writes no generated-id find, nor the pairwise
    /// report and the query-anchored formats, whose own-id arm is [`Self::finds_of`]).
    fn in_written_family(writer: &FoundWriter<'_>) -> bool {
        matches!(
            writer,
            FoundWriter::Annots
                | FoundWriter::TaxReport
                | FoundWriter::Sam { .. }
                | FoundWriter::Table(_)
                | FoundWriter::Xml
                | FoundWriter::Structured
        )
    }

    /// What NCBI does that LOSAT does not for the reported database sequence `subject` that the
    /// scope finds by a generated id (`query_batch::GeneratedQueries`), for an HSP with the
    /// Seq-align's identities `num_ident` (1 where the caller does not have them: `nident` then
    /// counts as read), with the taxonomy database found (`taxdb`), whether the found query's id is
    /// the Seq-align id byte for byte (`spelled`, `GeneratedQueries::spells`), whether an HSP is on
    /// the subject's minus strand (`minus`, `ReportedHsps::minus`) and `found()`, how
    /// the found query's record compares with the sequence over the HSPs ([`FoundMatch`], asked
    /// only where a report reads the found letters or length): the effect of the first report that
    /// differs, `None` where every report is NCBI's bytes (the Seq-annots and
    /// the archive; SAM where the found query has the sequence's length, and with `SQ` without
    /// `SR` its letters over the HSPs; tables of fields that read nothing of the found query, or
    /// only its id, letters and a length that are the sequence's own there; the organism report
    /// of a sequence without a taxid, or without a taxonomy database; probes of line RG item X7,
    /// `x71/probe2`, `x71/fix2/ev2`, `x71/review2`). psiblast's and deltablast's next or saved
    /// PSSM reads the found query's letters as NCBI's (line RG-XT item X7-2d).
    pub(crate) fn generated_effect(
        &self,
        subject: &ParsedSubject,
        num_ident: usize,
        shows: (bool, bool, bool),
        found: &dyn Fn() -> FoundMatch,
    ) -> Option<&'static str> {
        self.generated_effect_beside((subject, false), num_ident, shows, found)
    }

    /// [`Self::generated_effect`] of reports whose tables write the found query's record where
    /// `noted` (psiblast's `-phi_pattern` and `-in_pssm` with a lower-case letter, whose rows
    /// count on the sequence's letters: [`WrittenFinds`]): their `sallgi` is NCBI's.
    fn generated_effect_beside(
        &self,
        (subject, noted): (&ParsedSubject, bool),
        num_ident: usize,
        (taxdb, spelled, minus): (bool, bool, bool),
        found: &dyn Fn() -> FoundMatch,
    ) -> Option<&'static str> {
        let lines = subject.defline_set().deflines.as_slice();
        let shows = FoundShows {
            // The found query has one line without a GI (`0`).
            all_gis: !noted && !matches!(lines, [line] if line.gi() == 0),
            ..FoundShows::query(subject.first_source_taxid().is_some(), spelled)
        };
        self.found_effect(shows, num_ident, (taxdb, minus), found)
    }

    /// What a report of the run writes apart where the record of the holder `held`
    /// (`report::shown_bioseq::ShownBioseq::record`, whose letters compare with the reported
    /// database sequence's as `found`, over the whole sequences) is written in the place of
    /// `subject`'s own record (of a protein database where `protein`, with the taxonomy database
    /// found where `taxdb`): `generated_effect`'s comparison with the holder for the found query,
    /// asked for a subject that the scope of some reporting query of the call finds by a
    /// generated id and that of another does not (`ScopeFinds`: NCBI writes the found query's
    /// record, which `check` lets through only where it writes as the subject's own, in the
    /// first's batch and the holder's in the other's; LOSAT writes one record per subject and
    /// call, `common::database::ShownHolders::shown`). The pairwise, query-anchored and structured
    /// reports count as apart; the holder's titles, the taxids of its lines, its lines in the
    /// organism report and its tabular ids
    /// (`tabular_ids`, each of the three where a table shows it, and `all_tabular_ids`,
    /// `sallseqid` and `sallacc`), with SAM's `SR` its Seq-id, its GIs (`sgi`, `sallgi`) and taxid
    /// as they compare with the subject's; `nident` counts as read, and TBLASTN's and TBLASTX's
    /// frames as on the minus strand where `minus` (`true` where the caller does not ask the
    /// call's HSPs). `sallseqid` and `sallacc` count as apart where the scope of another reporting
    /// query of the call finds the subject by a generated id (`generated`): NCBI writes the first
    /// word of that query's title there (NCBI BLAST+ 2.17.0, databases of row
    /// `db.hr2.bp.gmi3.gi.b1.6a`: `q2`). `None` where every report writes the same bytes for both.
    /// Also asked ([`shown_apart`]) of the reports that keep one batch's scope (`batch_view`) for a
    /// query of the reporting batch that an earlier batch's query hides
    /// ([`hidden_find_of_the_batch`]): `held` its record, `found` its letters compared over all the
    /// pair's HSPs. `listed`: the database has a positive list, whose Seq-aligns name the lines that
    /// the organism report reads (`use_this_seqid`, taxFormat.cpp:939-1012; no table reads them):
    /// they count as apart.
    pub(crate) fn held_effect(
        &self,
        (subject, held): (&ParsedSubject, &ParsedSubject),
        (protein, taxdb, minus, generated): (bool, bool, bool, bool),
        listed: bool,
        found: &dyn Fn() -> FoundMatch,
    ) -> Option<&'static str> {
        let all_ids = |record: &ParsedSubject| {
            let all = record.all_tabular_ids(protein).ok()?;
            (!all.failed).then_some(all.ids)
        };
        let tabular_ids = |record: &ParsedSubject| record.tabular_ids(protein).ok().flatten();
        let sam_name = |id: &crate::seqid::model::ParsedSeqId| {
            let mut name = Vec::new();
            crate::report::seqid::SeqId::Db(id).sam_name(&mut name);
            name
        };
        // Whether `same` holds of each line of the two records, line by line.
        let (held_all, own_all) = (all_ids(held), all_ids(subject));
        let all_same = |same: fn(
            &crate::report::tabular::DeflineIds,
            &crate::report::tabular::DeflineIds,
        ) -> bool| {
            matches!((&held_all, &own_all), (Some(held), Some(own))
                if held.len() == own.len() && held.iter().zip(own).all(|(held, own)| same(held, own)))
        };
        let own_ids = tabular_ids(subject);
        let titles = |record: &ParsedSubject| -> Vec<Option<Vec<u8>>> {
            (record.deflines().iter())
                .map(|defline| defline.title.as_deref().map(<[u8]>::to_vec))
                .collect()
        };
        // A record that is not a database sequence's has no taxid (`staxids` `N/A`).
        let taxids = |record: &ParsedSubject| match record.is_record() {
            true => Vec::new(),
            false => crate::report::tabular::TabularTaxonomy::of_deflines(record.deflines()).taxids,
        };
        let (held_taxids, own_taxids) = (taxids(held), taxids(subject));
        let spelled = |ids: [Vec<u8>; 3]| {
            let own_ids = own_ids.as_ref();
            std::array::from_fn(|id| own_ids.is_some_and(|own| own[id] == ids[id]))
        };
        let shows = FoundShows {
            taxid: held.first_source_taxid() != subject.first_source_taxid()
                || held.first_taxid() != subject.first_taxid(),
            spelled: tabular_ids(held).map_or([false; 3], spelled),
            all_spelled: [
                all_same(|held, own| held.id == own.id),
                all_same(|held, own| {
                    held.accession == own.accession && held.lineless == own.lineless
                }),
            ]
            .map(|same| same && !generated),
            sam_name: sam_name(subject.sam_id_found_as(held)) != sam_name(subject.sam_id()),
            other_id: held.alignment_id() != subject.alignment_id(),
            gi: held.tabular_gi() != subject.tabular_gi(),
            all_gis: !all_same(|held, own| held.gi == own.gi),
            titles: [
                held.is_record()
                    || subject.is_record()
                    || held.first_title() != subject.first_title(),
                held.is_record() || subject.is_record() || titles(held) != titles(subject),
            ],
            all_taxids: held_taxids != own_taxids,
            all_names: held_taxids != own_taxids,
            tax_lines: listed
                || (held_taxids.iter().chain(&own_taxids)).any(|&id| id != 0)
                    && held.tax_deflines(protein) != subject.tax_deflines(protein),
        };
        self.found_effect(shows, 1, (taxdb, minus), found)
    }

    // NCBI reference (598d8ae6): c++/src/objtools/format/sam_formatter.cpp:179-187, :445-452
    /// Whether a report of the run may show another record in a sequence's place apart whatever the
    /// records are (`found_effect`: the pairwise, query-anchored and structured reports, BLAST XML
    /// and the `-subject` archive; SAM with `SR`, whose `@SQ` line of a sequence depends on whether
    /// the query listed the scope's Bioseq before, for another sequence), so that no comparison of
    /// the records answers it.
    pub(crate) fn writes_records_apart(&self) -> bool {
        self.writers.iter().any(|writer| match writer {
            FoundWriter::Pairwise
            | FoundWriter::Anchored
            | FoundWriter::Xml
            | FoundWriter::Structured
            | FoundWriter::SubjectArchive => true,
            FoundWriter::Sam {
                subject_reference, ..
            } => *subject_reference,
            FoundWriter::Table(_) | FoundWriter::TaxReport | FoundWriter::Annots => false,
        })
    }

    /// The one per-writer comparison of a record that NCBI's formatters read in a reported
    /// database sequence's place with the sequence's own (`generated_effect`, `held_effect`):
    /// what it shows apart in the tables (`shows`), for an HSP with the Seq-align's identities
    /// `num_ident`, with the taxonomy database found (`taxdb`), whether an HSP is on the
    /// subject's minus strand (`minus`) and `found()`, how its letters compare.
    fn found_effect(
        &self,
        shows: FoundShows,
        num_ident: usize,
        (taxdb, minus): (bool, bool),
        found: &dyn Fn() -> FoundMatch,
    ) -> Option<&'static str> {
        self.writers.iter().find_map(|writer| match *writer {
            FoundWriter::Pairwise => Some(PAIRWISE_EFFECT),
            FoundWriter::Anchored => Some(QUERY_ANCHORED_EFFECT),
            FoundWriter::Xml | FoundWriter::Structured => Some(XML_EFFECT),
            FoundWriter::Table(spec) => tabular_differs_for_generated_id(
                spec,
                self.program,
                num_ident,
                (shows, taxdb, minus),
                found,
            )
            .then_some(TABLE_EFFECT),
            FoundWriter::TaxReport => {
                ((shows.taxid || shows.tax_lines) && taxdb).then_some(TABLE_EFFECT)
            }
            FoundWriter::Sam {
                target_letters,
                subject_reference,
            } => (shows.sam_name || subject_reference && shows.other_id || {
                let found = found();
                !found.length || (target_letters && !found.aligned)
            })
            .then_some(SAM_EFFECT),
            FoundWriter::Annots => None,
            FoundWriter::SubjectArchive => Some(SUBJECT_ARCHIVE_EFFECT),
        })
    }
}

impl<'s> FoundWriters<'s> {
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2310-2313
    /// The span of the scope that NCBI's formatter of the report at `format` (its position in
    /// the call's format list) keeps, as that format's command line alone: the run's with
    /// `-subject` (`subject`) and in BLAST XML (outfmt 5), else one batch's
    /// (`query_batch::QueryScopeSpan::of`; line RG item X7-2h, lead answers L15 and L17).
    pub(crate) fn span_of(
        &self,
        format: usize,
        subject: bool,
    ) -> crate::blastinput::query_batch::QueryScopeSpan {
        crate::blastinput::query_batch::QueryScopeSpan::of(
            subject,
            matches!(self.writers.get(format), Some(FoundWriter::Xml)),
        )
    }

    /// Whether a report of `self` in a database search keeps the scope of one batch
    /// (`span_of`): beside outfmt 5, whose scope is the run's, it does not find an earlier
    /// batch's query (`check`).
    fn keeps_batch_scope(&self) -> bool {
        (0..self.writers.len()).any(|format| self.keeps_one_batch(format))
    }

    /// Whether a report of `self` in a database search keeps the scope of the run (`span_of`:
    /// outfmt 5), which finds a later batch's query by its generated id
    /// (`query_batch::GeneratedQueries`; `check`, line RG item X7-2h, review RV2H-1 F1).
    pub(crate) fn keeps_run_scope(&self) -> bool {
        (0..self.writers.len()).any(|format| !self.keeps_one_batch(format))
    }

    /// The reports of `self` that keep the scope of one batch ([`Self::keeps_batch_scope`]'s),
    /// whose per-writer predicates tell where they show a find of an earlier batch's query apart
    /// from the sequence itself (`check`, line RG item X7-2h, lead answer L18): a copy made on the
    /// cold path only ([`Self::view`]).
    fn batch_view(&self) -> FoundWriters<'s> {
        self.view(|format| self.keeps_one_batch(format))
    }

    /// Whether the report at `format` of a database search keeps the scope of one batch
    /// (`span_of`).
    fn keeps_one_batch(&self, format: usize) -> bool {
        self.span_of(format, false) == crate::blastinput::query_batch::QueryScopeSpan::Batch
    }

    /// The call's reports `keep` names by their position in the call's format list (the writers
    /// are built 1:1 from it in every program), for the walks of [`per_format`]: a copy of the
    /// small writer list, made on the cold path only.
    pub(crate) fn view(&self, keep: impl Fn(usize) -> bool) -> FoundWriters<'s> {
        FoundWriters {
            program: self.program,
            writers: self
                .writers
                .iter()
                .enumerate()
                .filter(|&(index, _)| keep(index))
                .map(|(_, writer)| *writer)
                .collect(),
            search_reads: self.search_reads,
            finds: self.finds,
            alone: self.alone,
            split: self.split,
        }
    }

    /// [`Self::view`] of the report at `format` alone, walked as its command line alone past
    /// LOSAT's interim refusals ([`Self::alone`]; [`per_format`] where the call fails).
    fn alone_view(&self, format: usize) -> FoundWriters<'s> {
        FoundWriters {
            alone: true,
            ..self.view(|other| other == format)
        }
    }
}

/// The refusals of a call's formats, by their position in its format list ([`per_format`]): the
/// call's `FormatOutput`s, or the refusals alone where a program keeps them apart.
pub(crate) trait FormatRefusals {
    /// The number of formats.
    fn len(&self) -> usize;
    /// Whether format `format` failed alone (`FormatRefusal::refused`).
    fn refused(&self, format: usize) -> bool;
    /// `FormatRefusal::check` of format `format`.
    fn check(&mut self, format: usize, checked: anyhow::Result<()>) -> anyhow::Result<bool>;
    /// `FormatRefusal::end_if_all_failed` of these refusals: `FormatsAllFailed` where every format
    /// has failed alone (`refused`), else `Ok` (`BatchQueries::held`).
    fn end_if_all_failed(&self) -> anyhow::Result<()> {
        crate::api::local_blast::FormatRefusal::end_if_all_refused(
            (0..self.len()).map(|format| self.refused(format)),
        )
    }
}

/// The refusals behind a reference: the call's refusals where a program's walks reach them
/// through a cell shared by the loop's take of a batch and its report (BLASTX's
/// `native::SubjectFinding`).
impl<R: FormatRefusals + ?Sized> FormatRefusals for &mut R {
    fn len(&self) -> usize {
        (**self).len()
    }
    fn refused(&self, format: usize) -> bool {
        (**self).refused(format)
    }
    fn check(&mut self, format: usize, checked: anyhow::Result<()>) -> anyhow::Result<bool> {
        (**self).check(format, checked)
    }
}

impl FormatRefusals for [crate::api::local_blast::FormatOutput<'_>] {
    fn len(&self) -> usize {
        <[_]>::len(self)
    }
    fn refused(&self, format: usize) -> bool {
        self[format].refusal.refused()
    }
    fn check(&mut self, format: usize, checked: anyhow::Result<()>) -> anyhow::Result<bool> {
        self[format].refusal.check(checked)
    }
}

impl FormatRefusals for [&mut crate::api::local_blast::FormatRefusal] {
    fn len(&self) -> usize {
        <[_]>::len(self)
    }
    fn refused(&self, format: usize) -> bool {
        self[format].refused()
    }
    fn check(&mut self, format: usize, checked: anyhow::Result<()>) -> anyhow::Result<bool> {
        self[format].check(checked)
    }
}

impl FormatRefusals for [crate::api::local_blast::FormatRefusal] {
    fn len(&self) -> usize {
        <[_]>::len(self)
    }
    fn refused(&self, format: usize) -> bool {
        self[format].refused()
    }
    fn check(&mut self, format: usize, checked: anyhow::Result<()>) -> anyhow::Result<bool> {
        self[format].check(checked)
    }
}

/// The refusals of a call's formats where the walks of [`per_format`] run while the call's
/// `FormatOutput`s are borrowed shared (blastp's `report_prep::ReportPrep`): each format's
/// `FormatRefusal` as the call has it, and the errors of the formats that fail alone in these
/// walks, held until the caller gives them to their `FormatRefusal::check` ([`Self::into_alone`],
/// [`apply_alone`]). Nothing is allocated unless a format fails alone.
pub(crate) struct HeldRefusals<'f, 'o> {
    formats: &'f [crate::api::local_blast::FormatOutput<'o>],
    alone: Vec<Option<anyhow::Error>>,
}

impl<'f, 'o> HeldRefusals<'f, 'o> {
    /// The refusals of `formats`, none held.
    pub(crate) fn of(formats: &'f [crate::api::local_blast::FormatOutput<'o>]) -> Self {
        Self {
            formats,
            alone: Vec::new(),
        }
    }

    /// The errors of the formats that failed alone here, by position (empty where none did).
    pub(crate) fn into_alone(self) -> Vec<Option<anyhow::Error>> {
        self.alone
    }
}

impl FormatRefusals for HeldRefusals<'_, '_> {
    fn len(&self) -> usize {
        self.formats.len()
    }
    fn refused(&self, format: usize) -> bool {
        self.formats[format].refusal.refused()
            || self.alone.get(format).is_some_and(Option::is_some)
    }
    fn check(&mut self, format: usize, checked: anyhow::Result<()>) -> anyhow::Result<bool> {
        use crate::api::local_blast::FormatRefusal;
        if self.refused(format) {
            return Ok(false);
        }
        // The format's own contract (`FormatRefusal::check`), whose `Refused` is held here; the
        // place of a format of a call searched apart (`FailsCallAt`) notes the call's error. A
        // format of a call's shared search (`Diverges`) that diverges holds a mark of it, which
        // diverges the format where `apply_alone` gives it to its check.
        let mut refusal = match &self.formats[format].refusal {
            FormatRefusal::FailsAlone => FormatRefusal::FailsAlone,
            FormatRefusal::FailsCallAt(place) => FormatRefusal::FailsCallAt(place.clone()),
            FormatRefusal::Diverges(diverging) => FormatRefusal::Diverges(diverging.clone()),
            _ => FormatRefusal::FailsCall,
        };
        let written = refusal.check(checked)?;
        let held = match refusal {
            FormatRefusal::Refused(error) => Some(error),
            FormatRefusal::Diverged(_) => Some(crate::api::alone::Diverging::mark()),
            _ => None,
        };
        if let Some(error) = held {
            if self.alone.is_empty() {
                self.alone.resize_with(self.formats.len(), || None);
            }
            self.alone[format] = Some(error);
        }
        Ok(written)
    }
}

/// [`HeldRefusals::into_alone`]'s errors given to the `FormatRefusal::check` of their formats of
/// `formats` (each fails alone: `Refused`).
pub(crate) fn apply_alone(
    formats: &mut [crate::api::local_blast::FormatOutput<'_>],
    alone: Vec<Option<anyhow::Error>>,
) -> anyhow::Result<()> {
    for (format, error) in formats.iter_mut().zip(alone) {
        if let Some(error) = error {
            format.refusal.check(Err(error))?;
        }
    }
    Ok(())
}

/// The refusals that the writers of a call's pairwise formats (outfmt 0 to 4) make before any
/// format of the call is written (the description lines' and the query-anchored sections' of
/// BLASTN, TBLASTN and TBLASTX), each format's (line RG item X7-2h, review RV2H-1 A-F5): `refuse`
/// of each format of `formats` whose pairwise view `views` gives (by position, `None` for another
/// format) and that has not failed alone, in the order of the list, makes that format's refusals
/// in the order of its command line alone and is given to its `FormatRefusal::check`. A format
/// refuses only where its command line alone refuses, the call's error (`FailsCall`) is the first
/// refused format's alone error (lead answer Q1; a refusal that the format's command line alone
/// does not make, [`is_interim`], only where no format's refuses so: review RV2H-2 N3), and a
/// format that fails alone (`FailsAlone`, LOSAT Web's) leaves the others to write. BLASTX makes
/// these refusals in each format's report of a batch (`blastx::report::render_queries_with`),
/// whose error its `FormatRefusal` takes.
pub(crate) fn refuse_pairwise_formats(
    formats: &mut [crate::api::local_blast::FormatOutput<'_>],
    views: impl IntoIterator<Item = Option<crate::report::pairwise::PairwiseView>>,
    mut refuse: impl FnMut(crate::report::pairwise::PairwiseView) -> anyhow::Result<()>,
) -> anyhow::Result<()> {
    let mut interim = None;
    for (format, view) in formats.iter_mut().zip(views) {
        let Some(view) = view.filter(|_| !format.refusal.refused()) else {
            continue;
        };
        match format.refusal.check(refuse(view)) {
            Err(error) if is_interim(&error) => {
                interim.get_or_insert(error);
            }
            checked => {
                checked?;
            }
        }
    }
    interim.map_or(Ok(()), Err)
}

/// A refusal that the call makes once and that each format it concerns fails with, as its command
/// line alone does: those of the reports of dropped queries ([`DroppedQueries::refuse_batch_loads`]
/// takes the batch's loads, so it is not asked again for each format), which psiblast's and
/// deltablast's XML2 and JSON reports make (line RG item X7-2h, review RV2H-1 A3). The first
/// format that keeps it has the error itself ([`Self::own`]), any other a copy of its messages
/// ([`Self::copy`]).
#[derive(Debug)]
pub(crate) struct SharedRefusal {
    error: Option<anyhow::Error>,
    /// The messages of the error's chain, the error's own first.
    messages: Vec<String>,
}

impl SharedRefusal {
    #[cold]
    pub(crate) fn of(error: anyhow::Error) -> Self {
        Self {
            messages: error.chain().map(ToString::to_string).collect(),
            error: Some(error),
        }
    }

    /// The error for a format (or the call) that keeps it.
    pub(crate) fn own(&mut self) -> anyhow::Error {
        self.error.take().unwrap_or_else(|| self.copy())
    }

    /// An error of the same messages.
    pub(crate) fn copy(&self) -> anyhow::Error {
        let mut messages = self.messages.iter().rev().cloned();
        let cause = anyhow::Error::msg(messages.next().unwrap_or_default());
        messages.fold(cause, anyhow::Error::context)
    }
}

/// Gives `refusal` of the XML2 and JSON reports, made outside a call's walk of its formats
/// ([`per_format`]: before the search, at the end of a batch of rounds or at the rounds' epilog),
/// to the XML2 and JSON formats of `formats` that have not failed alone, in list order
/// (`FormatRefusal::check`): it fails the call, or those formats alone, and the others go on.
#[cold]
pub(crate) fn refuse_xml2_formats(
    formats: &mut [crate::api::local_blast::FormatOutput<'_>],
    refusal: anyhow::Error,
) -> anyhow::Result<()> {
    let mut refusal = SharedRefusal::of(refusal);
    for format in formats {
        if crate::report::db_subject::FormatThrow::is_xml2(format.outfmt)
            && !format.refusal.refused()
        {
            format.refusal.check(Err(refusal.own()))?;
        }
    }
    Ok(())
}

/// Which formats of the call a walk of [`per_format`] stands for.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum FormatWalk {
    /// Every format that has not failed alone: the one walk of the ordinary path.
    Live,
    /// Format `n` of the call's format list alone: NCBI's command line of that format.
    Alone(usize),
    /// The formats that stay after the singleton walks (possibly none): the walk whose notes the
    /// report reads.
    Passing,
}

/// The verdict of line RG item X7-2h: each format of one call decides its finds alone, as NCBI's
/// command line of that format would, where LOSAT used to judge once for the union of the call's
/// formats. `walk` is a program's pre-pass over the hit lists of a batch (or over the `-subject`
/// records), which notes the finds the reports write and returns `Err` where `writers` cannot
/// write one ([`FoundWriters::shows_shown`], [`check`], `SubjectFinds::resolve`); it is given the
/// writers it stands for and [`FormatWalk`].
/// 1. `walk` of the formats that have not failed alone: `Ok` is returned at once, which is the one
///    call of the ordinary path (no copy, no allocation: a call without a find, or with one
///    format that writes it, walks once).
/// 2. Else each live format is walked alone (the union's error stands for the one live format of
///    a call with one): `FormatRefusal::check` of its error, which fails the call
///    (`FailsCall`: the error of that format's command line alone) or the format only
///    (`FailsAlone`: dropped from now on). Where the call fails, a refusal that the format's
///    command line alone does not make ([`is_interim`]) is the call's error only where no format's
///    walk refuses alone: the format is walked again as its command line alone
///    ([`FoundWriters::alone_view`]), and the first format whose walk refuses so gives the error
///    (lead answer Q1, review RV2H-2 N3). Only this batch's walk goes on so: a refusal of the
///    format's command line alone in a later report of the batch or in a later batch is not
///    reached, as the call ends here. Where the union refuses a find that the run's scope
///    (outfmt 5) and one batch's take apart (`common::database::run_scope_refusal`: of several
///    queries, item b5-2 of line RG-KB; of an earlier batch's query; any refusal of a sequence by
///    an id that `-parse_deflines` read, [`check`]) and the live formats keep both scopes, the
///    walks from here note each scope's finds apart (`FoundWriters::split`, [`FoundShown::run_notes`];
///    decision KB-65-PERFMT): each format writes or fails as its command line alone, outfmt 5
///    with the run's scope's find and the other formats with their batch's.
/// 3. `walk` of the formats that stay is returned, its notes being the ones their reports read;
///    where none stays (every format failed alone, here or before this walk), nothing is walked
///    and `T::default()` is returned: the call writes no report, so a refusal that no format's
///    writers change (one that each format alone met) does not fail it either (a database
///    sequence's check of a later batch; BLASTX's and TBLASTN's `-subject` finds, whose refusal
///    of no writer is the run's, go through [`per_format_or_run_wide`]). A union that fails
///    where every live format alone passes is an error of the call (a refusal, never other
///    bytes), but in walks that note each scope apart, whose walk of the formats that stay checks
///    each scope's formats apart (`check`) and whose own error is then the call's.
///
/// The walks only add finds to what the caller notes (the pairs of a query and a sequence), and a
/// failed walk adds only what the formats that pass add too, so the walks of one call can share
/// the caller's notes, each scope's apart where the walks note them so (`FoundShown::notes_to`).
/// Which queries a scope holds is read per walk: a walk that reads the call's batches again from
/// its first (BLASTP's call of several batches) reads them after
/// [`FoundShown::walk_again`], which starts the scopes' reading over; a walk of one batch reads
/// the same queries in every walk. `refusals` is the call's formats, 1:1 with `writers.writers`.
pub(crate) fn per_format<T: Default, R: FormatRefusals + ?Sized>(
    writers: &FoundWriters<'_>,
    refusals: &mut R,
    mut walk: impl FnMut(&FoundWriters<'_>, FormatWalk) -> anyhow::Result<T>,
) -> anyhow::Result<T> {
    per_format_of(writers, refusals, |writers, at, _| walk(writers, at))
}

/// [`per_format`] whose `walk` is also given which of the call's formats (by position) the
/// writers it walks stand for: a check that reads more of a format than its [`FoundWriter`]
/// (`blastp::report_prep`'s checks of each throw answer's reports, [`per_answer`]).
pub(crate) fn per_format_of<T: Default, R: FormatRefusals + ?Sized>(
    writers: &FoundWriters<'_>,
    refusals: &mut R,
    mut walk: impl FnMut(&FoundWriters<'_>, FormatWalk, &dyn Fn(usize) -> bool) -> anyhow::Result<T>,
) -> anyhow::Result<T> {
    let formats = writers.writers.len();
    debug_assert_eq!(formats, refusals.len());
    let union = if (0..formats).any(|format| refusals.refused(format)) {
        walk(
            &writers.view(|format| !refusals.refused(format)),
            FormatWalk::Live,
            &|format| !refusals.refused(format),
        )
    } else {
        walk(writers, FormatWalk::Live, &|_| true)
    };
    let union = match union {
        Err(error) => error,
        done => return done,
    };
    let live: Vec<usize> = (0..formats)
        .filter(|&format| !refusals.refused(format))
        .collect();
    // The union's refusal of a find that the run's scope (outfmt 5) and one batch's take apart
    // (`common::database::run_scope_refusal`), where the live formats keep both: the walks after
    // it note each scope's finds apart (`FoundWriters::split`, decision KB-65-PERFMT).
    let keeps_run = |format: &usize| !writers.keeps_one_batch(*format);
    let split = is_run_scope(&union) && live.iter().any(keeps_run) && !live.iter().all(keeps_run);
    let mut union = Some(union);
    let mut stays = vec![false; formats];
    let mut interim = None;
    let mut any_failed = false;
    for &format in &live {
        let alone = if live.len() == 1 {
            Err(union.take().expect("the union's error is kept"))
        } else {
            walk(
                &FoundWriters {
                    split,
                    ..writers.view(|other| other == format)
                },
                FormatWalk::Alone(format),
                &|other| other == format,
            )
            .map(|_| ())
        };
        match alone {
            Ok(()) => stays[format] = true,
            Err(error) => {
                any_failed = true;
                match refusals.check(format, Err(error)) {
                    Ok(_) => {}
                    // Not the format's alone refusal: its walk goes on as its command line alone.
                    Err(error) if is_interim(&error) => {
                        match walk(
                            &FoundWriters {
                                split,
                                ..writers.alone_view(format)
                            },
                            FormatWalk::Alone(format),
                            &|other| other == format,
                        ) {
                            Err(alone) if !is_interim(&alone) => return Err(alone),
                            _ => {}
                        }
                        interim.get_or_insert(error);
                    }
                    Err(error) => return Err(error),
                }
            }
        }
    }
    if let Some(error) = interim {
        return Err(error);
    }
    match union {
        // Every format passes alone and the union does not: an error of the call, but where the
        // walks note each scope apart (`split`: the Passing walk then checks each scope's formats
        // apart, and its own error is the call's). Where every format failed alone before (no
        // live format), the walk of no writer is none.
        Some(error) if !any_failed && !live.is_empty() && !split => Err(error),
        _ if !stays.contains(&true) => Ok(T::default()),
        _ => {
            let passing = |format: usize| stays[format];
            let kept = |run: bool| live.iter().any(|f| stays[*f] && keeps_run(f) == run);
            walk(
                &FoundWriters {
                    split: split && kept(true) && kept(false),
                    ..writers.view(passing)
                },
                FormatWalk::Passing,
                &passing,
            )
        }
    }
}

/// The refusals of the formats of one throw answer of a call (`db_subject::FormatAnswers`) for
/// [`per_format`]: a format of another answer counts as failed, so the walks stand for this
/// answer's formats only; a format's check is the call's. Notes which format's check failed the
/// call (`failed`): the one whose error [`per_format`] returns.
struct AnswerRefusals<'r, 'a, R: FormatRefusals + ?Sized> {
    inner: &'r mut R,
    answers: &'a crate::report::db_subject::FormatAnswers,
    answer: usize,
    failed: Option<usize>,
}

impl<R: FormatRefusals + ?Sized> FormatRefusals for AnswerRefusals<'_, '_, R> {
    fn len(&self) -> usize {
        self.inner.len()
    }
    fn refused(&self, format: usize) -> bool {
        self.inner.refused(format) || self.answers.answer_of(format) != self.answer
    }
    fn check(&mut self, format: usize, checked: anyhow::Result<()>) -> anyhow::Result<bool> {
        let checked = self.inner.check(format, checked);
        // The error that `per_format` returns.
        if checked.is_err() {
            self.failed = Some(format);
        }
        checked
    }
}

/// [`per_format`] of each throw answer of the call (`answers`, line RG item X7-2h, lead answer
/// L14): the checks of an answer's formats read that answer's walk and records, which `walk`
/// takes by [`FormatWalk`] and the formats of the writers it is given. With one answer (a call
/// of one format, or of formats that answer alike), or where no format of the call is live, it is
/// [`per_format`] of the call itself, the one walk of the ordinary path. Else each answer that
/// has a live format is walked in the order of its first format, through [`AnswerRefusals`]: a
/// format that fails alone is dropped for the later answers too, and where formats fail the call
/// the error is that of the format of lowest position in the call's format list, each format's
/// error being its command line's alone; an answer whose first live format comes after the format
/// of that error is not walked. The answers' results are joined in their order. `walk` is given
/// the answer it walks and which of the call's formats the writers stand for ([`per_format_of`]).
pub(crate) fn per_answer<T, R>(
    writers: &FoundWriters<'_>,
    answers: &crate::report::db_subject::FormatAnswers,
    refusals: &mut R,
    mut walk: impl FnMut(
        &FoundWriters<'_>,
        FormatWalk,
        (usize, &dyn Fn(usize) -> bool),
    ) -> anyhow::Result<T>,
) -> anyhow::Result<T>
where
    T: Default + IntoIterator + Extend<<T as IntoIterator>::Item>,
    R: FormatRefusals + ?Sized,
{
    if answers.answers().len() == 1 || (0..refusals.len()).all(|format| refusals.refused(format)) {
        return per_format_of(writers, refusals, |writers, at, kept| {
            walk(
                writers,
                at,
                (crate::report::db_subject::FormatAnswers::FIRST, kept),
            )
        });
    }
    let mut joined = T::default();
    // The call's error so far: the position of its format, and the error.
    let mut call_error: Option<(usize, anyhow::Error)> = None;
    for answer in 0..answers.answers().len() {
        let mut refused = AnswerRefusals {
            inner: &mut *refusals,
            answers,
            answer,
            failed: None,
        };
        let Some(first) = (0..refused.len()).find(|&format| !refused.refused(format)) else {
            continue;
        };
        if call_error.as_ref().is_some_and(|(at, _)| *at < first) {
            continue;
        }
        match per_format_of(writers, &mut refused, |writers, at, kept| {
            walk(writers, at, (answer, kept))
        }) {
            Ok(done) => joined.extend(done),
            Err(error) => {
                let key = refused.failed.unwrap_or(first);
                if call_error.as_ref().is_none_or(|(known, _)| key < *known) {
                    call_error = Some((key, error));
                }
            }
        }
    }
    match call_error {
        Some((_, error)) => Err(error),
        None => Ok(joined),
    }
}

/// [`per_format`] of the `-subject` finds that BLASTX resolves where its loop takes a batch and
/// TBLASTN at its first batch (`query_batch::SubjectFinds::resolve`), whose refusal may be no
/// writer's (line RG item X7-2h, lead answer L12): a record that the remap's mapper takes for its
/// found query (NCBI's `eBadAlignment`, which stops every format) or that a later batch's query
/// finds is refused where no format is written. Such a refusal (the walk of no writer fails) is
/// the run's: it fails the call before the batch's search, under `FailsAlone` too, with the error
/// that `FailsCall` gives (the first live format's alone, step 3 of [`per_format`]; with one live
/// format or none, the walk's), and no format fails alone by it. A walk of more writers refuses
/// what a walk of fewer refuses, so every format refuses it alone; but for a refusal that some of
/// the call's formats do not make (`query_batch::RefusedFormats`: the `-subject` archive shows a
/// find of a later batch as itself), of which the walk of no writer returns no error, so that each
/// format is walked alone. Else [`per_format`]; the walk that finds no refusal is the one walk of
/// the ordinary path.
pub(crate) fn per_format_or_run_wide<T: Default, R: FormatRefusals + ?Sized>(
    writers: &FoundWriters<'_>,
    refusals: &mut R,
    mut walk: impl FnMut(&FoundWriters<'_>, FormatWalk) -> anyhow::Result<T>,
) -> anyhow::Result<T> {
    let refused = (0..refusals.len()).any(|format| refusals.refused(format));
    let view = refused.then(|| writers.view(|format| !refusals.refused(format)));
    let live = view.as_ref().unwrap_or(writers);
    let error = match walk(live, FormatWalk::Live) {
        Err(error) => error,
        done => return done,
    };
    if !live.writers.is_empty() && walk(&live.view(|_| false), FormatWalk::Live).is_ok() {
        // A refusal that a format's writers make: each format as alone.
        return per_format(writers, refusals, walk);
    }
    let mut live = (0..refusals.len()).filter(|&format| !refusals.refused(format));
    match (live.next(), live.next()) {
        (Some(first), Some(_)) => walk(
            &writers.view(|format| format == first),
            FormatWalk::Alone(first),
        )
        .and(Err(error)),
        _ => Err(error),
    }
}

/// LOSAT's refusal `refusal`, if any, of a batch that brings ids which NCBI shows another way into a run
/// that wrote a find, of each format of the call (`writers`, 1:1 with `refusals`) whose command line
/// alone it stops. A call of no format is refused itself.
pub(crate) fn refuse_shown_batch<'w, R: FormatRefusals + ?Sized>(
    refusal: Option<crate::blastinput::query_batch::ShownRefusal>,
    writers: impl FnOnce() -> FoundWriters<'w>,
    refusals: &mut R,
) -> anyhow::Result<()> {
    let Some(refusal) = refusal else {
        return Ok(());
    };
    let writers = writers();
    if writers.writers.is_empty() {
        return Err(refusal.into());
    }
    for (format, writer) in writers.writers.iter().enumerate() {
        if refusal.made_by(writer) && !refusals.refused(format) {
            refusals.check(format, Err(refusal.clone().into()))?;
        }
    }
    refusals.end_if_all_failed()
}

/// The verdict `judged` of a walk of a batch's `-subject` finds ([`per_format`],
/// [`per_format_or_run_wide`]) whose refusal ends each format's run alone where it is made (the
/// finds' resolution before the batch's search, or the check of its reported pairs after it):
/// where every format of the call (`refusals`) has now failed alone, there or before, the call
/// ends there too (`FormatsAllFailed`, [`FormatRefusals::end_if_all_failed`]), by the exit that
/// its caller gives the refusal, as each format's run alone ended with its refusal (line RG item
/// X7-2h PR 1, audit of the `-subject` finds checks). One pass over the formats where one is
/// still written.
pub(crate) fn ended_if_all_failed<T, R: FormatRefusals + ?Sized>(
    judged: anyhow::Result<T>,
    refusals: &R,
) -> anyhow::Result<T> {
    let judged = judged?;
    refusals.end_if_all_failed()?;
    Ok(judged)
}

/// What a record read in a reported database sequence's place shows apart from the sequence's own
/// in the tables (`FoundWriters::found_effect`, `tabular_differs_for_generated_id`).
#[derive(Clone, Copy, Debug)]
pub(crate) struct FoundShows {
    /// The sequence's taxid is not the record's (a query has none: `N/A` where the sequence has
    /// one).
    pub taxid: bool,
    /// The record's `sseqid`, `sacc` and `saccver`, each, are the sequence's (a found query's: all
    /// three where it spells the Seq-align id so, `GeneratedQueries::spells`).
    pub spelled: [bool; 3],
    /// The record's `sallseqid` and `sallacc` (the ids of its lines), each, are the sequence's (a
    /// query found by a generated id: the first word of its title, counted as apart).
    pub all_spelled: [bool; 2],
    /// SAM names the sequence otherwise where it reads the record
    /// (`ParsedSubject::sam_id_found_as`; not a query found by a generated id, which has that id
    /// alone).
    pub sam_name: bool,
    /// The record's Seq-id is another than the sequence's Seq-align id, whose handle finds it: SAM
    /// with `SR` writes an `@SQ` line for each (a query found by a generated id has that id).
    pub other_id: bool,
    /// The record's `sgi` is not the sequence's (a found query's is `0`, as that of a sequence
    /// whose Seq-align id is a local id).
    pub gi: bool,
    /// The record's `sallgi` (the GIs of its lines) is not the sequence's.
    pub all_gis: bool,
    /// The record's `stitle` is not the sequence's (a found query's is `N/A`), and its
    /// `salltitles`.
    pub titles: [bool; 2],
    /// The record's `staxids` is not the sequence's (a found query's is `N/A`).
    pub all_taxids: bool,
    /// The taxids of the record's lines, whose names the plural fields write, are not the
    /// sequence's (for a found query, `taxid` tells).
    pub all_names: bool,
    /// The record's lines in the organism report are not the sequence's, where one of the two has
    /// a taxid (for a found query, `taxid` tells).
    pub tax_lines: bool,
}

impl FoundShows {
    /// A query found by a generated id for a sequence of a taxid where `taxid` (`generated_effect`),
    /// which spells the Seq-align id where `spelled`, and of one definition line without a GI.
    pub(crate) fn query(taxid: bool, spelled: bool) -> Self {
        Self {
            taxid,
            spelled: [spelled; 3],
            all_spelled: [false; 2],
            sam_name: false,
            other_id: false,
            gi: false,
            all_gis: false,
            titles: [true; 2],
            all_taxids: true,
            all_names: false,
            tax_lines: false,
        }
    }
}

/// What a table's fields read of a reported database sequence that NCBI's scope finds as a
/// query (one field rule for both kinds of ids, `tabular_shows` and
/// `tabular_differs_for_generated_id`).
struct FoundFields {
    /// Fields of the found Bioseq's titles (`stitle`, `salltitles`, in the order of
    /// `FoundShows::titles`; `N/A` for a query).
    titles: [bool; 2],
    /// `staxids` (`N/A` for a query).
    all_taxids: bool,
    /// Fields of the ids of the found Bioseq's lines (`sallseqid`, `sallacc`, in the order of
    /// `FoundShows::all_spelled`).
    all_ids: [bool; 2],
    /// Fields of the found Bioseq's own id (`sseqid`, `sacc`, `saccver`, in the order of
    /// `FoundShows::spelled`): the Seq-align id where the found query spells it so
    /// (`GeneratedQueries::spells`).
    ids: [bool; 3],
    /// `sgi`: `0` for a found query and the sequence alike, a holder's own (`FoundShows::gi`).
    gi: bool,
    /// `sallgi`: a GI per line, a holder's or a sequence's of several lines (`FoundShows::all_gis`).
    all_gis: bool,
    /// TBLASTN's `sstrand`, which NCBI writes as `N/A` where the found Bioseq is a protein
    /// (`tabular.cpp`'s `subject_is_na`; the `-parse_deflines` substitution writes it so too).
    strand: bool,
    /// The found Bioseq's length (`slen`).
    length: bool,
    /// TBLASTN's and TBLASTX's subject frames (`sframe`, `frames`) where the alignment block
    /// opens (else NCBI writes `0`, probe `x71/fix3/p5` `tn.n_exact.f6frame`): NCBI's frame of a
    /// minus-strand subject row reads the found Bioseq's length (`GetFrame`), a plus-strand
    /// one only its start.
    frames: bool,
    /// Fields that read the found Bioseq's letters (`tabular_shows`).
    letters: bool,
    /// The sequence's taxid (`staxid`: `N/A` for a query).
    taxid: bool,
    /// Fields of the taxonomy database's names of the sequence's taxid (the names, the kingdoms:
    /// `N/A` for a query, and without a taxonomy database for the sequence too; probe
    /// `x71/fix2/rps18`).
    taxonomy: bool,
    /// Those of them of every taxid of the lines (`FoundShows::all_names`).
    all_names: bool,
    /// In BLASTX (and RPSTBLASTN, whose driver is BLASTX's) a field that enters the alignment
    /// block, which throws (`TabularSpec::opens_counts`).
    throws: bool,
}

/// `FoundFields` of `spec` (`Some`) in `program`, with the Seq-align's identities `num_ident`.
fn found_fields(
    spec: &crate::report::tabular::TabularSpec,
    program: crate::blastinput::app::Program,
    num_ident: usize,
) -> FoundFields {
    use crate::blastinput::app::Program;
    use crate::report::tabular::TabularField::*;
    let frames = spec.has_any(&[SubjectFrame, Frames]) && spec.opens_counts(&num_ident);
    FoundFields {
        titles: [SubjectTitle, SubjectAllTitles].map(|titles| spec.has(titles)),
        all_taxids: spec.has(SubjectTaxIds),
        all_ids: [SubjectAllSeqIds, SubjectAllAccessions].map(|ids| spec.has(ids)),
        ids: [SubjectSeqId, SubjectAccession, SubjectAccessionVersion].map(|id| spec.has(id)),
        gi: spec.has(SubjectGi),
        all_gis: spec.has(SubjectAllGis),
        strand: program == Program::Tblastn && spec.has(SubjectStrand),
        length: spec.has(SubjectLength),
        frames: matches!(program, Program::Tblastn | Program::Tblastx) && frames,
        letters: spec.has_any(&[SubjectSeq, Positives, PercentPositives, Btop])
            || (program != Program::Blastn
                && (spec.has_any(&[Mismatches, PercentIdentical])
                    || (spec.has(NumIdentical) && num_ident > 0)))
            || (program == Program::Blastn
                && spec.has(QuerySeq)
                && spec.has_any(&[Mismatches, PercentIdentical, NumIdentical]))
            || (program == Program::Tblastn && spec.has(QuerySeq)),
        taxid: spec.has(SubjectTaxId),
        taxonomy: spec.has_any(&[
            SubjectSciName,
            SubjectCommonName,
            SubjectBlastName,
            SubjectSuperKingdom,
            SubjectSciNames,
            SubjectCommonNames,
            SubjectBlastNames,
            SubjectSuperKingdoms,
        ]),
        all_names: spec.has_any(&[
            SubjectSciNames,
            SubjectCommonNames,
            SubjectBlastNames,
            SubjectSuperKingdoms,
        ]),
        throws: program == Program::Blastx && spec.opens_counts(&num_ident),
    }
}

/// Whether `program`'s tabular report of `spec` (`None`: the default fields; the organism report
/// too) shows NCBI's bytes for a database sequence that the scope finds as a query by its own
/// Seq-align id under `-parse_deflines` (KB-12's substitution, `FoundWriters::shows_shown`):
/// - In BLASTX, every field that enters the alignment block (`TabularSpec::opens_counts`:
///   `qstart`, `qend`, `sstart`, `send`, `length`, `gapopen`, `gaps`, `qframe`, `sstrand`, and
///   the letter-reading fields) converts the alignment with `CreateTranslatedDensegFromNADenseg`,
///   which throws because the nucleotide query Bioseq makes `subject_is_na` true on a Dense-seg
///   that already has widths: LOSAT refuses those fields. `sframe` and `frames` alone stay
///   outside the block (`0`, `0/0`).
/// - Elsewhere, fields that read the found Bioseq's letters (`sseq`, `btop`, `positive`, `ppos`;
///   outside BLASTN also `mismatch`, `pident`, `nident`; in BLASTN `qseq` combined with
///   `mismatch`, `pident` or `nident`, which enters the sequence block and recomputes identities
///   from the found Bioseq; in TBLASTN `qseq`, which translates the protein query Bioseq and
///   throws) keep LOSAT's refusal. `qseq` alone in BLASTP, BLASTN and (except when a plus-strand
///   subject HSP straddles the found query Bioseq's length with a clipped length not divisible by
///   3, [`tblastx_rows_throw`]) TBLASTX reads the real query's letters; `sframe` and `frames` in
///   TBLASTX and TBLASTN compute the frame from `FoundBioseq::length`.
///
/// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:900-1085
pub(crate) fn tabular_shows(
    spec: Option<&crate::report::tabular::TabularSpec>,
    program: crate::blastinput::app::Program,
) -> bool {
    use crate::blastinput::app::Program;
    let Some(spec) = spec else {
        // `6 qaccver saccver pident length mismatch ...`: BLASTN alone does not read letters.
        return program == Program::Blastn;
    };
    if spec.kind == crate::report::tabular::TabularKind::TaxReport {
        return true;
    }
    let fields = found_fields(spec, program, 1);
    if program == Program::Blastx {
        return !fields.throws;
    }
    !fields.letters
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:891-924
// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:958,985-986
// NCBI reference (598d8ae6): c++/src/objects/seqalign/Seq_align.cpp:964-968
// NCBI reference (598d8ae6): c++/src/objtools/align_format/taxFormat.cpp:996-1000
/// Whether `program`'s table of `spec` (`None`: the default fields of outfmt 6, 7 and 10) or
/// organism report differs for an HSP with the Seq-align's identities `num_ident` whose subject's
/// Seq-align id is a generated id (`lcl|Query_N`, or a PSSM query's local id) of a query of its
/// batch (`program` is the driver's: BLASTP for RPSBLAST and PSIBLAST, BLASTX for RPSTBLASTN).
/// NCBI's formatter finds that query by the id, so its row differs where it shows what it found
/// beyond the id (`FoundFields::titles` and `all_taxids`, and `all_ids` unless `shows.all_spelled`: a holder's,
/// `FoundWriters::held_effect`), the found query's id (`ids`, and the default fields'
/// `saccver`) unless the query spells it as the Seq-align id (`shows.spelled`: NCBI's scope finds a
/// local id in any case, `lcl|query_1` shows as `Query_1`; review 2 of X7-1, B1), TBLASTN's
/// `sstrand` (`strand`: `N/A` for the protein query; B2), the found query's length (`length`), and
/// TBLASTN's and TBLASTX's frames of a minus-strand subject row (`frames`, where an HSP is on
/// that strand, `minus`), unless it is the sequence's length (`found().length`), the letters of the alignment's subject row (`letters`;
/// `nident` where the block opens for it, `num_ident > 0`) unless the found query has the
/// sequence's letters over the HSP (`found().aligned`: NCBI then reads the letters that
/// LOSAT reads of the sequence; BLASTP `q` against its copy `lcl|Query_1`,
/// `tests/non_utf8_names` R3_7 and R7; a found query shorter than the HSP's end reads gaps there,
/// TBLASTX `0.000`, probe `x71/fix2/ev2` `tx.tail.f6`), TBLASTX's `qseq` where an HSP straddles
/// the found query's end (`found().unstraddled`; it translates the found Bioseq and can throw,
/// `tblastx_rows_throw`), and the sequence's taxid where it has
/// one (`shows.taxid`; a query has none: `N/A`), with a taxonomy database (`taxdb`) also its
/// names; in BLASTX and RPSTBLASTN, whose found query is nucleotide, every row that enters the
/// alignment block ends the run with an exception of the Seq-align's conversion. The organism
/// report differs for a subject with a taxid where a taxonomy database is found: without one,
/// NCBI lists neither (probe `tx.bp.qid.f18`; rows `db.x7.rps.of18coltax` and
/// `db.x7.rpstbn.of18coltax`). `sgi`, `sallgi` (but where `shows.gi`, `shows.all_gis`: a holder's,
/// `FoundWriters::held_effect`, and a sequence of several lines, `sallgi` `0;0`), the query's
/// letters, the scores and the
/// coordinates are NCBI's bytes (review S1 of PS15a-2; probes of line RG item X7, `x71/probe2`:
/// BLASTN's default fields are where the id is spelled so, its `sallseqid` and `stitle` are not).
pub(crate) fn tabular_differs_for_generated_id(
    spec: Option<&crate::report::tabular::TabularSpec>,
    program: crate::blastinput::app::Program,
    num_ident: usize,
    (shows, taxdb, minus): (FoundShows, bool, bool),
    found: &dyn Fn() -> FoundMatch,
) -> bool {
    use crate::blastinput::app::Program;
    let Some(spec) = spec else {
        // `saccver` shows the found query's id; `pident` and `mismatch` read the letters where
        // `default_tabular_reads_letters` holds (not BLASTN); BLASTX's block throws.
        return program == Program::Blastx
            || !shows.spelled[2]
            || (default_tabular_reads_letters(program) && !found().aligned);
    };
    if spec.kind == crate::report::tabular::TabularKind::TaxReport {
        return (shows.taxid || shows.tax_lines) && taxdb;
    }
    let fields = found_fields(spec, program, num_ident);
    let tblastx_qseq =
        program == Program::Tblastx && spec.has(crate::report::tabular::TabularField::QuerySeq);
    (0..2).any(|titles| fields.titles[titles] && shows.titles[titles])
        || (fields.all_taxids && shows.all_taxids)
        || (taxdb && fields.all_names && shows.all_names)
        || (0..3).any(|id| fields.ids[id] && !shows.spelled[id])
        || (0..2).any(|ids| fields.all_ids[ids] && !shows.all_spelled[ids])
        || (fields.gi && shows.gi)
        || (fields.all_gis && shows.all_gis)
        || fields.strand
        || (shows.taxid && (fields.taxid || (taxdb && fields.taxonomy)))
        || fields.throws
        || ((fields.length || (fields.frames && minus)) && !found().length)
        || (fields.letters && !found().aligned)
        || (tblastx_qseq && !found().unstraddled)
}

/// How the query record that NCBI's scope finds by the generated id of a reported database
/// sequence compares with that sequence (`compare_found`; `FoundMatch::default()`: neither, where
/// the found query is not compared, as a query of the other molecule).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub(crate) struct FoundMatch {
    /// The record has the sequence's length (`slen`; the frames of TBLASTN and TBLASTX; SAM's
    /// trailing hard clip and `@SQ LN:`).
    pub length: bool,
    /// Over the subject range of each HSP the record has the sequence's letters (the fields that
    /// read the letters of the alignment's subject row; SAM's SEQ; psiblast's PSSM).
    pub aligned: bool,
    /// No HSP's subject range straddles the record's end (TBLASTX's `qseq`, which throws only
    /// where one does, `tblastx_rows_throw`; a range wholly past the end translates nothing).
    pub unstraddled: bool,
}

// NCBI reference (598d8ae6): c++/src/objtools/readers/fasta.cpp:946-947 (a masked residue is
// kept in upper case)
// NCBI reference (598d8ae6): c++/src/objtools/readers/fasta.cpp:1351-1448 (`AssembleSeq`: a gap
// line's letters are residues of the record without `fNoSplit`)
// NCBI reference (598d8ae6): c++/src/algo/blast/api/psi_pssm_input.cpp:343,411-452 (the PSSM
// reads the subject over its alignment)
/// How the query record of length `length` whose whole letters are `record` (as the FASTA reader
/// keeps them: IUPAC, in lower case where the mask covers them; empty where the caller dropped
/// them, BLASTN's records of a run whose reports read no query letter, `x_query_drop`, which keeps
/// them where a report reads the found query's letters and the database has parsed Seq-ids,
/// `Rule::found_queries`: a sequence found without them compares as not the sequence's, which
/// LOSAT refuses) compares with the database sequence
/// `ordinal` of `db` over the subject ranges `ranges` (0-based, end exclusive, on its plus
/// strand) of the reported HSPs, as NCBI's formatter reads the found query's Bioseq: its residues
/// in upper case, a protein's as ncbieaa letters (`tabular.cpp`'s `SetAaCoding`). A `>?` gap
/// line's letters are the record's `X` (or `N`) in NCBI's Bioseq too: the BLAST input's reader
/// makes the gap residues (`fasta.cpp`'s `AssembleSeq` without `fNoSplit`; probe `x71/fix3/gap`:
/// `sseq` shows `XXX` there; review 2 of X7-1, S1). A range past the record's end, or past the
/// letters kept, is not the sequence's (NCBI reads gaps there). A sequence that the database
/// cannot read compares as neither (LOSAT refuses).
pub(crate) fn compare_found(
    record: &[u8],
    length: usize,
    db: &crate::seqdb::SeqDb,
    ordinal: u32,
    ranges: &[std::ops::Range<usize>],
) -> FoundMatch {
    compare_found_letters(
        record,
        length,
        found_letters(db, ordinal).as_deref(),
        ranges,
    )
}

/// [`SeenRun::placements`] of the sequence `ordinal` of the database `db`, which is searched whole.
pub(crate) fn whole_placement(db: &crate::seqdb::SeqDb, ordinal: u32) -> Option<RecordPlacement> {
    let length = found_length(db, ordinal)?;
    Some(RecordPlacement { offset: 0, length })
}

/// The stored length of the database sequence `ordinal` of `db` (`SeqDb::protein_length` or
/// `SeqDb::nucleotide_length`), `None` where the database cannot read it: avoids decoding the
/// sequence's letters when a report only checks the length or TBLASTX `qseq` straddling.
pub(crate) fn found_length(db: &crate::seqdb::SeqDb, ordinal: u32) -> Option<usize> {
    match db.seqtype() {
        crate::seqdb::SeqType::Protein => db.protein_length(ordinal).ok().map(|len| len as usize),
        crate::seqdb::SeqType::Nucleotide => db.nucleotide_length(ordinal).ok(),
    }
}

/// [`compare_found`] when only the sequence's length (`subject_length`, [`found_length`]) and
/// `unstraddled` are needed (`FoundMatch::aligned` is left `false`).
pub(crate) fn compare_found_length(
    length: usize,
    subject_length: Option<usize>,
    ranges: &[std::ops::Range<usize>],
) -> FoundMatch {
    let Some(subject_length) = subject_length else {
        return FoundMatch::default();
    };
    FoundMatch {
        length: subject_length == length,
        unstraddled: ranges
            .iter()
            .all(|range| !(range.start < length && length < range.end)),
        aligned: false,
    }
}

/// The letters of the database sequence `ordinal` of `db` as `compare_found` compares them (a
/// protein's as ncbieaa letters, a nucleotide's as IUPAC letters), `None` where the database
/// cannot read it: a caller that compares one sequence HSP by HSP reads them once.
pub(crate) fn found_letters(db: &crate::seqdb::SeqDb, ordinal: u32) -> Option<Vec<u8>> {
    match db.seqtype() {
        // In a buffer of exactly the sequence's bytes (`SeqDb::x_read_protein_head` of the whole
        // sequence: BLASTP's reports keep the pool's idle buffers for the subjects they show), the
        // letters written over the residues in place.
        crate::seqdb::SeqType::Protein => db
            .x_read_protein_head(ordinal, usize::MAX, (0, 0))
            .ok()
            .map(|(mut letters, residues)| {
                crate::sequence::stdaa_letters::x_protein_fasta_letters_between(
                    &mut letters,
                    residues,
                );
                letters
            }),
        crate::seqdb::SeqType::Nucleotide => db.loader_iupac(ordinal).ok(),
    }
}

/// [`compare_found`] of the sequence's letters `letters` ([`found_letters`]; `None`: neither).
pub(crate) fn compare_found_letters(
    record: &[u8],
    length: usize,
    letters: Option<&[u8]>,
    ranges: &[std::ops::Range<usize>],
) -> FoundMatch {
    let Some(letters) = letters else {
        return FoundMatch::default();
    };
    FoundMatch {
        length: letters.len() == length,
        unstraddled: ranges
            .iter()
            .all(|range| !(range.start < length && length < range.end)),
        aligned: ranges.iter().all(|range| {
            match (record.get(range.clone()), letters.get(range.clone())) {
                (Some(found), Some(letters)) => found
                    .iter()
                    .zip(letters)
                    .all(|(&residue, &letter)| residue.to_ascii_uppercase() == letter),
                _ => false,
            }
        }),
    }
}

/// The query record of `records` (a batch's input records, read without `-parse_deflines`) that
/// NCBI's scope finds by the Seq-align id of the reported sequence `subject`: the record whose
/// local id (`Query_N`) is that local string id, as the scope compares local ids, without case
/// (`query_batch::GeneratedQueries::found`).
pub(crate) fn found_record<'r>(
    subject: &ParsedSubject,
    records: &'r [crate::record::FastaRecord],
) -> Option<&'r crate::record::FastaRecord> {
    records.get(found_index(subject, records)?)
}

/// The index in `records` of [`found_record`].
pub(crate) fn found_index(
    subject: &ParsedSubject,
    records: &[crate::record::FastaRecord],
) -> Option<usize> {
    let crate::seqid::ParsedSeqId::Local(crate::seqid::model::ObjectId::Str(text)) =
        subject.alignment_id()
    else {
        return None;
    };
    records
        .iter()
        .position(|record| record.local_id.as_bytes().eq_ignore_ascii_case(text))
}

/// What `check` reads of a run besides the sequence: whether the run's conditions apart from its
/// reports let them show NCBI's bytes for a sequence that the scope finds as a query by its
/// `-parse_deflines` id (`can_show`: in a run that loads such a sequence, no text that the
/// taxonomy database writes at a load,
/// `common::database::TaxdbRun::loads_write_texts`; `check` adds the verdict of the walk's
/// reports, [`SeenRun::shows`]), the queries the caller has (`known`, ends
/// `usize::MAX` where they reach the run's last searched query) and `record(h)` of each, whether
/// the queries are proteins (`protein`), the run's reports (`writers`: also, for a sequence whose
/// display id alone the scope finds, whether a description line writes that query's title,
/// `FoundWriters::describes_found`, line RG item X7-3), whether its taxonomy
/// database is found (`taxdb`), whether the run loads a reported sequence that its scope finds as
/// a query (`loads_found`), whether a load of a sequence with a taxid writes the taxonomy
/// database's texts (`load_texts`, `loads_write_texts`) and `found(subject,
/// ordinal, ranges)`, how the query record that the scope finds by the generated id of the
/// sequence `subject` (ordinal id `ordinal`) compares with it over the HSPs' subject ranges
/// `ranges` ([`compare_found`]; [`NOT_COMPARED`] where the found query's molecule is not the
/// sequence's), for a sequence found by a generated id.
pub(crate) struct SeenRun<'s, 'r> {
    pub can_show: bool,
    pub known: std::ops::Range<usize>,
    pub record: &'s dyn Fn(usize) -> Option<QueryRecordRef<'r>>,
    /// The number of letters of each reported sequence and the place of the searched ones in it
    /// (`-subject_loc`), by its ordinal id, which SAM's rows under a `-query_loc` range ask
    /// ([`FoundShown::sam_shows_other`]); `None` ([`NO_PLACEMENTS`]) in a program without SAM.
    pub placements: &'s dyn Fn(u32) -> Option<RecordPlacement>,
    /// By the first searched query of a span (`QueryScopes::span_of`) and the input records not
    /// yet read, the input records of the span's scope that a `-query_loc` range skips
    /// (`seq_range::cut_queries`) as far as the caller's batch holds them ([`SkippedOf`]): NCBI's
    /// scope holds them, and a lookup of a reported sequence's id finds them, by its Seq-align id
    /// (`FoundShown::note_found`) or its display id (`FoundShown::note_described`; line RG item
    /// X7-3 b-6b, line RG-XT item qloc-ownid), the first added of several records too
    /// (`SpanHolders::first_added`). `None` where the caller holds no input record or its reports
    /// write no found query.
    pub skipped: Option<SkippedOf<'s, 'r>>,
    pub protein: bool,
    pub writers: Option<&'s FoundWriters<'s>>,
    /// The verdict of [`SeenRun::shows`] for this run's writers, with what they do not show, asked at
    /// the first found pair that reaches this run value and read at the others (once per run value: once per walk,
    /// once per batch in blastp, once per found pair for each part of a split walk), as each
    /// program asked it once per walk before the verdict had one owner (review rv2011d N4 of
    /// line RG-KB): `Default::default()` (not
    /// asked) in a walk's run; blastp's run of one batch of the walk, of the walk's writers,
    /// starts from a clone of the walk's (asked at most once per batch); [`check`]'s run of each
    /// scope's part of the writers (`FoundWriters::split`) asks its own.
    pub shown: std::cell::OnceCell<WalkVerdict>,
    pub taxdb: bool,
    /// Whether the run loads a reported sequence that its scope finds as a query, of which NCBI
    /// loads nothing: the walks of BLASTP, BLASTN and TBLASTX leave such a sequence out (step 0
    /// of line RG item X7-2a-2, `db_subject::CallReads::found`), and so do psiblast's and
    /// deltablast's PSSM reads after a round's report (line RG-XT item X7-2d,
    /// `blastp::blast_engine::database::PssmReads::after_reads`), but not the walks of BLASTX and
    /// RPSTBLASTN (X7-3 PR-D). TBLASTN's walk leaves it out too
    /// (`tblastn::database::found_keys`), but its prefetch and the texts of its reports' reads
    /// (`TblastnDatabase::batch_prefetch`) still read it. Its load's texts of the taxonomy
    /// database (`load_texts`) and its warning of a UTF8String header then keep LOSAT's refusal.
    /// So does a load that throws (`ParsedSubject::lookup_throws`) in the pairwise report and the
    /// query-anchored formats of BLASTX and RPSTBLASTN, which read their walk's load, and of
    /// TBLASTN, whose loads still count the batch's prefetch as failed there
    /// (`FoundWriters::reads_found_loads`; a generated-id find keeps their refusal anyway,
    /// `PAIRWISE_EFFECT`), until line RG-KB's item x73-finds passes the finds of BLASTX and
    /// RPSTBLASTN to their walks and TBLASTN's to its prefetch (`PrefetchQueries::finding`), and
    /// removes this guard
    /// (`common::database::BatchPrefetch::prefetch_fails_among`'s open case).
    pub loads_found: bool,
    pub load_texts: bool,
    pub found: &'s FoundCompare<'s>,
    /// The queries of the batches other than the reporting one, which outfmt 5's scope of the run
    /// finds beside the batch's ([`OtherBatches`]); `None` where the caller has none (BLASTX's
    /// and TBLASTN's queries, of the other molecule, are never a database sequence's own record)
    /// or the check keeps LOSAT's refusal of such a find.
    pub other_batches: Option<OtherBatches<'s, 'r>>,
}

/// [`SeenRun::placements`] of a program that writes no SAM.
pub(crate) const NO_PLACEMENTS: &dyn Fn(u32) -> Option<RecordPlacement> = &|_| None;

/// What the reports of a walk decide alike for every found pair ([`SeenRun::shown`]).
#[derive(Clone, Copy, Debug)]
pub(crate) struct WalkVerdict {
    /// [`SeenRun::shows`].
    shows: bool,
    /// [`FoundWriters::hidden_parts`]; none hidden without writers.
    hidden: HiddenParts,
}

/// `SeenRun::other_batches`: what `check` reads of a query of another batch than the one that
/// reports a database sequence, found by the run's scope of outfmt 5 (NCBI keeps that scope for
/// the run, `query_batch::BatchOfFind::Earlier` and `Later`): the record that the run's scope
/// numbers `item` (`record(item)`, whole under `-query_loc`) and the letters of the database
/// sequence `ordinal` as [`compare_found`] reads them (`letters(ordinal)`, [`found_letters`]), to
/// tell whether that query is the sequence's own record (`own_record`), and whether a data loader
/// that the scope asks before the database's answers the sequence's Seq-align id
/// (`domain(subject)`, [`ScopeDatabase::answers`] of deltablast's domain database of
/// `-show_domain_hits`; [`no_domain`] in every other run).
#[derive(Clone, Copy)]
pub(crate) struct OtherBatches<'s, 'r> {
    pub record: &'s dyn Fn(usize) -> Option<QueryRecordRef<'r>>,
    pub letters: &'s dyn Fn(u32) -> Option<Vec<u8>>,
    /// Whether the scope's load of a reported sequence (its record and ordinal id) by its
    /// Seq-align id throws in another database than its own: a deltablast domain section's `Hit`
    /// that `-db`'s loader is asked for (`ListedTitles::section_load_throws`); `false` elsewhere.
    pub load_throws: &'s dyn Fn(&ParsedSubject, u32) -> bool,
    pub domain: &'s dyn Fn(&ParsedSubject) -> bool,
    /// Whether the database's data loader gives a reported sequence (its record and ordinal id) itself for
    /// its Seq-align id, which the scope asks where it dropped the query that it had found by that id: not
    /// `gb|X|` in a database that holds `gb|X.1|` too, whose lookup can give that one first.
    pub reloads: &'s dyn Fn(&ParsedSubject, u32) -> bool,
}

/// `OtherBatches::domain` of a run whose scope asks no data loader before the database's.
pub(crate) fn no_domain(_: &ParsedSubject) -> bool {
    false
}

/// `SeenRun::found`: how the query record found by the generated id of a reported sequence
/// compares with it (`compare_found`; `need_letters` is `false` when only `length` / `unstraddled`
/// are read so the caller need not decode the sequence's letters).
pub(crate) type FoundCompare<'s> =
    dyn Fn(&ParsedSubject, u32, &[std::ops::Range<usize>], bool) -> FoundMatch + 's;

/// `SeenRun::found` of a run whose found query is never compared: a query of the other molecule
/// (BLASTX, RPSTBLASTN, TBLASTN), or a run whose reports keep LOSAT's refusal.
pub(crate) fn not_compared(
    _: &ParsedSubject,
    _: u32,
    _: &[std::ops::Range<usize>],
    _: bool,
) -> FoundMatch {
    FoundMatch::default()
}

/// [`not_compared`] as `SeenRun::found`.
pub(crate) const NOT_COMPARED: &FoundCompare<'static> = &not_compared;

/// The HSPs of a reported sequence as `check` reads them: the Seq-align's identities
/// (`num_ident`, 1 where the caller does not have them: `nident` then counts as read) and their
/// subject ranges (`ranges`, 0-based on the plus strand, asked only where a report reads the found
/// query's letters).
pub(crate) struct ReportedHsps<'h> {
    pub num_ident: usize,
    pub ranges: &'h dyn Fn() -> Vec<std::ops::Range<usize>>,
    /// Whether an HSP is on the subject's minus strand (TBLASTN's and TBLASTX's, whose frame
    /// there reads the found query's length; `false` in the programs without subject frames).
    pub minus: bool,
}

impl SeenRun<'_, '_> {
    /// Whether the reports `writers` of this walk show NCBI's bytes for a sequence that the scope
    /// finds by its own Seq-align id under `-parse_deflines`: the run's conditions (`can_show`)
    /// and the verdict of these reports, `FoundWriters::shows_shown` (a walk without writers:
    /// the run's conditions alone). The one owner of the verdict, which a walk that checks each
    /// scope's formats apart ([`check`], `FoundWriters::split`) reads for each part's writers as
    /// that part's command lines alone (review rv2011b M2). Asked once per run value
    /// ([`SeenRun::shown`]): once per walk, once per batch in blastp, once per found pair for each
    /// part of a split walk.
    fn shows(&self) -> bool {
        self.verdict().shows
    }

    fn verdict(&self) -> WalkVerdict {
        *self.shown.get_or_init(|| WalkVerdict {
            shows: self.can_show && self.writers.is_none_or(FoundWriters::shows_shown),
            hidden: self
                .writers
                .map_or_else(Default::default, FoundWriters::hidden_parts),
        })
    }
}

impl SeenRun<'static, 'static> {
    /// A run whose reports keep LOSAT's refusal of every such sequence (a function, not a
    /// `const`: [`SeenRun::shown`] is a cell).
    pub(crate) fn refused() -> Self {
        SeenRun {
            placements: NO_PLACEMENTS,
            can_show: false,
            known: 0..0,
            record: &no_record,
            skipped: None,
            protein: false,
            writers: None,
            shown: Default::default(),
            taxdb: false,
            loads_found: true,
            load_texts: true,
            found: NOT_COMPARED,
            other_batches: None,
        }
    }
}

/// No query record (`SeenRun::refused`).
fn no_record(_: usize) -> Option<QueryRecordRef<'static>> {
    None
}

/// The sequence that `check` names in LOSAT's refusals.
#[derive(Clone, Copy)]
pub(crate) enum Named<'a> {
    /// A database sequence, by its OID (`common::database::refuse_id_of_a_query`,
    /// `generated_refusal`).
    Database(&'a dyn Fn() -> crate::seqdb::Oid),
    /// A `-subject` record, which a query and it share the Seq-id `id` of (the matching id of the
    /// query that the scope finds, `query_batch::SubjectFinds::named`): every refusal is
    /// `id_scope::subject_find_refusal` (line RG-XT item X7-6); with what the check notes where
    /// several queries hold the record's id (`query_batch::SubjectFinds::check_name`).
    Record(&'a crate::seqid::ParsedSeqId, OfSeveral),
    /// A `-subject` record that a query repeats (the same ids, title and letters), where another
    /// query matches one of its ids weakly, whose Seq-id this is (`SubjectFinds::twins`): NCBI
    /// shows the record or that other query, by which of them its scope held when a report first
    /// looked the id up ([`check_twin`]).
    Twin(&'a crate::seqid::ParsedSeqId),
}

impl Named<'_> {
    /// LOSAT's refusal of the sequence `subject` that NCBI's scope finds as a query, a database
    /// sequence's where NCBI does `effect` with it and it was found by a generated id.
    fn generated_refusal(
        self,
        subject: &ParsedSubject,
        program: &str,
        effect: &str,
    ) -> anyhow::Error {
        match self {
            Named::Database(oid) => generated_refusal(subject, oid(), program, effect),
            Named::Record(id, _) | Named::Twin(id) => {
                crate::seqid::id_scope::subject_find_refusal(id, program)
            }
        }
    }

    /// LOSAT's refusal of the sequence `subject` that the run's scope of outfmt 5 finds as an
    /// earlier batch's query, or several queries (`find`), beside a report whose scope holds one
    /// batch ([`earlier_batch_refusal`]; `earlier_batch` asks it of a database sequence alone).
    fn earlier_batch_refusal(
        self,
        subject: &ParsedSubject,
        program: &str,
        find: EarlierFind,
    ) -> anyhow::Error {
        match self {
            Named::Database(oid) => earlier_batch_refusal(subject, oid(), program, find),
            Named::Record(id, _) | Named::Twin(id) => {
                crate::seqid::id_scope::subject_find_refusal(id, program)
            }
        }
    }

    /// What `check` notes for this sequence's find of several records of a span's scope by its
    /// Seq-align id ([`OfSeveral`]).
    fn of_several(self) -> OfSeveral {
        match self {
            Named::Database(_) => OfSeveral::FirstAdded,
            Named::Record(_, several) => several,
            Named::Twin(_) => OfSeveral::Refused,
        }
    }
}

/// What the walk notes for a find of several records of a span's scope (`Found::Several`: a query
/// file that repeats an id), the rule of [`FoundShown::span_holder`], the lookup that finds them.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub(crate) enum OfSeveral {
    /// The first added of them (`SpanHolders::first_added`, where it is determined): a database
    /// sequence's find (`Named::Database`; decision XT-X7-2g, settled by item b5-2 of line
    /// RG-KB), and a `-subject` record's by its display id, of the records that the scope holds at
    /// the first lookup of that id ([`FoundShown::describe_record`]), or by its Seq-align id, where
    /// that query is in the run's first batch (`Named::Record`, `query_batch::SubjectFinds::resolve`;
    /// line RG-XT item X7-2g-R3, rows `db.x72g.*.sub.*`).
    FirstAdded,
    /// None (`NotNoted::NoHolder`): any other `-subject` record's find of several queries by its
    /// Seq-align id, which LOSAT keeps refused (rows `db.x76.blastn.sev_later.f6.reject`,
    /// `db.x76.blastn.sev_other.f6.reject`): NCBI's scope of a `-subject` search keeps a sequence's
    /// first lookup for the run, which a batch before the found query's may have made.
    #[default]
    Refused,
}

/// `SeenRun::skipped`: the input records that a `-query_loc` range skips in NCBI's scope of a
/// span as far as the caller's batch holds them (the scope of one batch: the batch's; outfmt 5's
/// scope of the run: those of the batches before too, from the span's first batch), which a
/// lookup of a reported sequence's id finds as it finds the searched queries (line RG item X7-3
/// b-6b, line RG-XT item qloc-ownid). One form for every program; [`scope_skipped`] reads it of a
/// caller's records.
#[derive(Clone, Copy)]
pub(crate) struct SkippedOf<'s, 'r> {
    /// The input record past the caller's batch, one value per caller, from which it also reads
    /// (`read`): the holders of a span read its skipped records to it once per caller, not at
    /// each lookup of the caller's finds (`SpanHolders::read`).
    pub end: usize,
    /// `read(first, records)`: the skipped records of the scope of the span whose first searched
    /// query is `first` among the input records `records` (before `end`).
    pub read: &'s SkippedReader<'s, 'r>,
}

/// [`SkippedOf::read`].
pub(crate) type SkippedReader<'s, 'r> =
    dyn Fn(usize, std::ops::Range<usize>) -> SpanSkipped<'r> + 's;

/// The input records that a `-query_loc` range skips among those of a span's scope that a caller
/// read ([`SkippedOf::read`]).
#[derive(Clone, Debug, Default)]
pub(crate) struct SpanSkipped<'r> {
    /// The skipped records, in their order.
    pub records: Vec<SkippedRecord<'r>>,
    /// How many searched queries are among the input records read (0 where none is skipped).
    pub searched: usize,
}

/// An input record that a `-query_loc` range skips in a span's scope ([`SpanSkipped`]).
#[derive(Clone, Copy, Debug)]
pub(crate) struct SkippedRecord<'r> {
    /// Its number among the run's input records.
    pub number: usize,
    /// How many of the searched queries among the input records read come before it: NCBI's
    /// reader adds it to the scope after those (`SpanHolders::read`).
    pub after: usize,
    pub record: QueryRecordRef<'r>,
}

// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_fasta_input.cpp:395
// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_fasta_input.cpp:450-453
// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_input.cpp:153-155
/// [`SkippedOf::read`] of a caller whose span's scope, as far as its batch holds it, is the input
/// records `scope` (from the scope's first record, or the first the caller holds, to its batch's
/// last: `scope.end` is the caller's [`SkippedOf::end`]), of which `searched` are searched
/// queries, among the input records `read`: the records that the `-query_loc` range skips
/// (`skipped`, by input record from `base`: whether the range skips it), each as `record` gives it
/// (whole, `QueryRecordRef::of`). NCBI's reader adds them to the batch's scope before it throws
/// for their range, which the batch's loop passes over, so a lookup of a reported sequence's id
/// finds them as it finds the searched ones (line RG item X7-3 b-6b, line RG-XT item
/// qloc-ownid). A scope's input records are its searched queries and its skipped records, so a
/// scope that holds as many searched queries as input records holds no skipped record and nothing
/// is walked: every scope of a run without `-query_loc`, or whose range skips no record. A record
/// of `read` outside `scope` is none of it.
pub(crate) fn scope_skipped<'r>(
    (scope, searched): (std::ops::Range<usize>, usize),
    read: std::ops::Range<usize>,
    (base, skipped): (usize, &[bool]),
    record: impl Fn(usize) -> Option<QueryRecordRef<'r>>,
) -> SpanSkipped<'r> {
    let mut read_skipped = SpanSkipped::default();
    if scope.len() <= searched {
        return read_skipped;
    }
    for number in scope.start.max(read.start)..scope.end.min(read.end) {
        let skips = number.checked_sub(base).and_then(|at| skipped.get(at));
        if !skips.copied().unwrap_or(false) {
            read_skipped.searched += 1;
            continue;
        }
        if let Some(record) = record(number) {
            read_skipped.records.push(SkippedRecord {
                number,
                after: read_skipped.searched,
                record,
            });
        }
    }
    read_skipped
}

/// [`scope_skipped`] of a caller that holds the run's input records `records` (`skipped`, by input
/// record: whether the `-query_loc` range skips it) and reports the batch of the searched queries
/// `searched`, read from the input records `input` (whose end is the caller's
/// [`SkippedOf::end`]), for the span whose first searched query is `first`, among the input
/// records `read`: the batch's scope where `first` is the batch's first searched query, else
/// outfmt 5's scope of the run, from the run's first record (as the run's scope of generated ids,
/// `QueryScopes::with_whole_run_of`), each record whole (`QueryRecordRef::of`). TBLASTN's and
/// TBLASTX's checks.
pub(crate) fn batch_skipped<'r>(
    (first, read): (usize, std::ops::Range<usize>),
    (searched, input): (std::ops::Range<usize>, std::ops::Range<usize>),
    (records, skipped): (&'r [crate::record::FastaRecord], &[bool]),
) -> SpanSkipped<'r> {
    let start = if first == searched.start {
        input.start
    } else {
        0
    };
    scope_skipped(
        (start..input.end, searched.end.saturating_sub(first)),
        read,
        (0, skipped),
        |n| Some(QueryRecordRef::of(records.get(n)?)),
    )
}

/// The one check of line RG item X7 (decision XT-X7-1b) of the reported database sequence
/// `subject` (`named`: its OID, or the `-subject` record's shared Seq-id, line RG-XT item X7-6;
/// `ordinal` its ordinal id, a `-subject` record's index) of the run's searched query `query`,
/// against the queries that NCBI's scope holds for the query's batch (`queries`):
/// - `-parse_deflines` (`BatchQueries::Shown`): `common::database::refuse_id_of_a_query` (the
///   scope's one lookup, `QueryIndex::found`), unless
///   the scope finds a query of its batch for it by its own Seq-align id and the run's reports
///   show NCBI's bytes for such a sequence ([`SeenRun::shows`]): that query is then noted in
///   `seen` ([`FoundShown::note_found`]) and the reports take its Bioseq for the sequence (and
///   psiblast's and deltablast's next or saved PSSM its letters,
///   `blastp::blast_engine::psi_round::SubjectKeys::letters`). LOSAT keeps its refusal where
///   the run loads the sequence and its load writes a text ([`found_load_effect`], as for a
///   generated id: NCBI loads nothing of a sequence that its scope finds as a query) or throws in
///   a report that reads it (`ParsedSubject::lookup_throws`, `FoundWriters::reads_found_loads`:
///   BLASTX's, RPSTBLASTN's and TBLASTN's walks), where the id matches a query
///   weakly or is a name-only text id and NCBI's exact rule of the pair does not surely take
///   that query (`relation::weak_match_holds`), and where the holder is not one searched query
///   of the scope that the caller has,
///   or LOSAT does not write its tabular ids, or the title of its whole Bioseq where a report
///   writes that title ([`NotNoted`], [`QueryRecordRef::titles_read`]). Of several queries that
///   the id finds weakly, the pick among the records that the scope holds at the sequence's first
///   lookup ([`FoundShown::note_found`], [`FirstReports`], decision KB-84-2011-B1); none where
///   those find nothing (NCBI keeps the sequence itself: refused).
/// - A generated id (`BatchQueries::Generated`), for the HSPs `hsps` of the sequence: noted in
///   `seen` ([`FoundShown::note_generated_to`]: no holder is written for it); LOSAT's refusal
///   where a report writes the title of the found query's whole Bioseq, which LOSAT does not make
///   ([`note_generated_titled`]), and where a report differs for it
///   (`FoundWriters::generated_effect`, with whether the
///   found query spells the id so, `GeneratedQueries::spells`), and where the run loads the
///   sequence (`SeenRun::loads_found`; NCBI loads nothing of it) where it has a taxid and the
///   run's loads write the taxonomy database's texts (`SeenRun::load_texts`; probe
///   `bp.tax.badmagic` of `x71/fix2/ev2`) or where its load posts the warning of a UTF8String
///   header ([`found_load_effect`]); else nothing (every report is NCBI's bytes; psiblast's and
///   deltablast's next or saved PSSM reads the found query's letters as NCBI's, line RG-XT item
///   X7-2d).
/// - Either way, beside outfmt 5, whose scope NCBI keeps for the run, a find of an earlier batch's
///   query (of a generated id, where a report of one batch's scope shows it apart from the sequence
///   itself, `earlier_batch`): [`earlier_batch_refusal`], one text whether the Seq-align id is own,
///   weak or generated; a find of several queries by the Seq-align id, whose batches the scope does
///   not tell, gets its text of both outcomes of such a report ([`EarlierFind::Several`]). The display
///   id is no such find: outfmt 5 does not look it up, and the description lines' scope is one batch's.
/// - Under `-parse_deflines` every refusal of a walk of formats of both scopes is the run scope's
///   (`common::database::as_run_scope_refusal`): the call's later walks note each scope's finds
///   apart ([`per_format`]), so that each format writes or refuses as its command line alone. Such a
///   walk notes only what both scopes find alike: a query of the reporting batch.
/// - A walk that notes each scope apart (`FoundWriters::split`): each scope's formats as above,
///   then [`scopes_pssm_refusal`] where the round makes psiblast's or deltablast's next or saved
///   PSSM and the two scopes take other letters for the sequence
///   ([`FoundShown::scopes_take_other_letters`]): NCBI makes each format's PSSM of its own
///   scope's find, LOSAT one for the call. That error ends the call before the round's reports
///   (`ListedTitles::refuse_ids_of_queries` returns it to `resolve_seen_queries`, which
///   `prefetch_call` runs before the reports), as both parents of the merge refused such a call.
///
/// A `-subject` record (`Named::Record`, line RG-XT item X7-6, asked for the records of
/// `query_batch::SubjectFinds::finds` alone) is checked as a database sequence, and every refusal
/// is `id_scope::subject_find_refusal`.
#[allow(clippy::too_many_arguments)]
pub(crate) fn check(
    seen: &mut FoundShown,
    subject: &ParsedSubject,
    named: Named<'_>,
    (query, ordinal): (usize, u32),
    hsps: &ReportedHsps<'_>,
    queries: &crate::blastinput::query_batch::BatchQueries<'_>,
    run: &SeenRun<'_, '_>,
    program: &str,
) -> anyhow::Result<()> {
    // A walk that notes each scope apart (`FoundWriters::split`, decision KB-65-PERFMT) of
    // formats of both scopes: each scope's formats are checked apart, as their command lines
    // alone, into that scope's notes (`FoundShown::notes_to`), with the verdict of that part's
    // writers (`SeenRun::shows`, review rv2011b M2).
    let mut both_scopes = false;
    if let (Named::Database(oid), Some(writers)) = (named, run.writers) {
        both_scopes = writers.keeps_batch_scope() && writers.keeps_run_scope();
        if writers.split && both_scopes {
            for run_scope in [true, false] {
                let part = writers.view(|format| writers.keeps_one_batch(format) != run_scope);
                let run = SeenRun {
                    known: run.known.clone(),
                    writers: Some(&part),
                    shown: Default::default(),
                    ..*run
                };
                check(
                    seen,
                    subject,
                    named,
                    (query, ordinal),
                    hsps,
                    queries,
                    &run,
                    program,
                )?;
            }
            // psiblast's and deltablast's next or saved PSSM, made after the round's reports,
            // reads the found query's letters in the scope of each format's command line alone:
            // outfmt 5's the run's, every other format's its batch's; LOSAT makes one PSSM per
            // round of the call, of the letters that the batch's notes hold
            // (`blastp::blast_engine::psi_round::SubjectKeys::letters`, which reads
            // `ReportPrep::found_queries`, a view of one batch's scope; line RG-XT item X7-2d).
            // Where the two scopes take other letters for the sequence, that PSSM is not outfmt
            // 5's: refused where the round makes one. The error ends the call before the round's
            // reports (`ListedTitles::refuse_ids_of_queries` -> `resolve_seen_queries` ->
            // `prefetch_call`, before `report_call`).
            if let Some(effect) = writers.search_reads.effect() {
                let sequence = || (run.other_batches?.letters)(ordinal);
                if seen.scopes_take_other_letters(query, ordinal, sequence) {
                    return Err(scopes_pssm_refusal(subject, oid(), program, effect));
                }
            }
            // The formats of the scope that finds none load the sequence, the others do not: a text of
            // that load is theirs alone, which a search of all does not tell the formats' receivers.
            if load_effect(run, subject).is_some() && seen.in_one_scope_alone(query, ordinal) {
                return Err(scopes_texts_refusal(subject, oid(), program));
            }
            return Ok(());
        }
    }
    let checked = check_finds(
        seen,
        subject,
        named,
        (query, ordinal),
        hsps,
        queries,
        (run, both_scopes),
        program,
    );
    match queries {
        crate::blastinput::query_batch::BatchQueries::Shown(_) if both_scopes => {
            checked.map_err(crate::algorithm::common::database::as_run_scope_refusal)
        }
        _ => checked,
    }
}

/// [`check`] of a walk whose notes are one (`FoundWriters::split` of formats of both scopes is
/// checked a scope at a time), of formats of both scopes where `both_scopes`.
#[allow(clippy::too_many_arguments)]
fn check_finds(
    seen: &mut FoundShown,
    subject: &ParsedSubject,
    named: Named<'_>,
    (query, ordinal): (usize, u32),
    hsps: &ReportedHsps<'_>,
    queries: &crate::blastinput::query_batch::BatchQueries<'_>,
    (run, both_scopes): (&SeenRun<'_, '_>, bool),
    program: &str,
) -> anyhow::Result<()> {
    use crate::blastinput::query_batch::{BatchQueries, QueryScopes};
    let to = seen.notes_to(named, run.writers);
    // A found query whose whole Bioseq's titles LOSAT does not make is noted only where no
    // report of the run writes them (`QueryRecordRef::titles_read`); asked only after a find.
    let titles_read = || run.writers.is_none_or(FoundWriters::reads_found_title);
    let scopes = match queries {
        BatchQueries::Shown(scopes) => scopes,
        BatchQueries::Generated(generated) => {
            let Some(note) =
                note_generated_titled(seen, subject, (query, ordinal), generated, titles_read, to)
            else {
                return Ok(());
            };
            let Some(writers) = run.writers else {
                debug_assert!(
                    false,
                    "BatchQueries::Generated requires FoundWriters in SeenRun"
                );
                return Err(named.generated_refusal(subject, program, "takes that query for it"));
            };
            // A later batch's query (`GeneratedQueries::held_at_prefetch`), which the call's scope
            // holds for its outfmt 5: the reports that keep one batch's scope do not find it, as
            // their command lines alone, whose reader has not read it yet, and write the sequence
            // itself (line RG item X7-2h, review RV2H-1 F1). A walk of each format as its command
            // line alone (`FoundWriters::alone`) finds no earlier batch's query either.
            if matches!(named, Named::Database(_))
                && !writers.keeps_run_scope()
                && (!generated.held_at_prefetch(subject)
                    || writers.alone && generated.earlier_batch(subject))
            {
                return Ok(());
            }
            if let Some(reason) = note.unmade.filter(|_| !note.noted) {
                return Err(named.generated_refusal(subject, program, &untitled_effect(reason)));
            }
            // Whether the found query spells the id so, and how its record compares with the
            // sequence over the HSPs (asked once, where a report reads it).
            let spelled = || generated.spells(subject);
            let compared = std::cell::OnceCell::new();
            let found = || {
                *compared.get_or_init(|| {
                    let need_letters = writers.needs_found_letters(hsps.num_ident);
                    (run.found)(subject, ordinal, &(hsps.ranges)(), need_letters)
                })
            };
            // Beside outfmt 5, a report whose scope holds one batch does not find an earlier
            // batch's query: refused where such a report shows the found query apart from the
            // sequence itself (line RG item X7-2h, lead answers L17 and L18: until the call
            // writes each format's own finds).
            if earlier_batch(
                named,
                run,
                || generated.earlier_batch(subject),
                |batch| {
                    let shows = (run.taxdb, spelled(), hsps.minus);
                    batch
                        .generated_effect(subject, hsps.num_ident, shows, &found)
                        .is_some()
                },
            ) {
                return Err(named.earlier_batch_refusal(subject, program, EarlierFind::Generated));
            }
            let load_effect = found_load_effect(run, subject);
            // The reports write the found query's Bioseq (line RG item X7-2b), as the walk's notes
            // hold it (`FoundShown::notes_at`): its round's reports are NCBI's bytes;
            // psiblast's and deltablast's next or saved PSSM, made after them, reads its letters
            // as NCBI's (line RG-XT item X7-2d).
            if writers.writes_found() && seen.notes_at(to).of(query, ordinal).is_some() {
                return match load_effect {
                    Some(effect) => Err(named.generated_refusal(subject, program, effect)),
                    None => Ok(()),
                };
            }
            // The reports' own notes (`note_generated_find`) hold no query whose titles LOSAT does
            // not make, also where these do: such a report writes the sequence's record.
            let effect = writers
                .generated_effect_beside(
                    (subject, note.noted && note.unmade.is_none()),
                    hsps.num_ident,
                    (run.taxdb, spelled(), hsps.minus),
                    &found,
                )
                .or(load_effect);
            return match effect {
                Some(effect) => Err(named.generated_refusal(subject, program, effect)),
                None => Ok(()),
            };
        }
    };
    // Where NCBI makes reports after it drops their queries from its scope, whether it then finds the
    // sequence for the query `dropped`, by more than the handle by which LOSAT does.
    let after_drop = scopes.reports_after_drop();
    let takes_query = |dropped: Option<QueryRecordRef<'_>>| {
        let own = dropped.and_then(QueryRecordRef::seq_loc_id);
        let ids = subject.deflines().iter().flat_map(|line| &line.ids);
        own.is_some_and(|own| takes_dropped_query(ids, own))
    };
    let ranged_scope = scopes.ids_under_range();
    let ranged_key = || {
        let key = subject.reported_keys().own.first();
        (key.copied().unwrap_or_default(), ordinal)
    };
    // Of a report that NCBI makes after a drop the reporting query decides too.
    let ranged_kept = ranged_scope.is_some() && !after_drop;
    let noted_before =
        ranged_kept && subject.deflines().len() > 1 && seen.ranged_lines.contains(&ranged_key());
    if let (Named::Database(oid), Some(ranged), false) = (named, ranged_scope, noted_before) {
        let mut ids = subject.deflines().iter().flat_map(|line| &line.ids);
        let takes_query = after_drop && takes_query((run.record)(query));
        let verdict = ranged.note_shown_sequence(&mut ids, takes_query);
        if verdict.refuses_call(run.writers) {
            return Err(crate::algorithm::common::database::parsed_refusal(
                oid(),
                crate::blastinput::shown_ids::REFUSED,
                program,
            ));
        }
        if ranged_kept && subject.deflines().len() > 1 {
            seen.ranged_lines.insert(ranged_key());
        }
    }
    if let Named::Twin(_) = named {
        return check_twin(
            seen,
            (subject, named),
            (query, ordinal, hsps),
            scopes,
            (run, to),
            program,
        );
    }
    let keys = subject.reported_keys();
    let finds = scopes.of_query(query);
    let one_batch = || {
        matches!(named, Named::Database(_))
            && run
                .writers
                .is_some_and(|writers| !writers.keeps_run_scope())
    };
    // One lookup of the scope per reported sequence: the note and the refusal read the same find
    // (`common::database::refuse_id_of_a_query`).
    let letters = std::cell::OnceCell::new();
    let sequence = (subject, ordinal, &letters);
    let hidden =
        |found| hidden_find_of_the_batch(scopes, (query, keys), found, sequence, hsps, run);
    let looked_up = (query, keys, finds);
    let as_itself = |seen: &mut FoundShown| {
        if subject.display_other_id().is_none() {
            seen.note_in(to, (), |notes, ()| {
                notes.as_itself.insert((query, ordinal));
            });
        }
    };
    let seq_align = seq_align_find(seen, scopes, looked_up, run, one_batch, (hidden, as_itself));
    let Some((found, span, batch)) = seq_align else {
        return check_display_find(
            seen,
            (subject, named),
            (query, ordinal, hsps),
            scopes,
            (run, to),
            program,
        );
    };
    // A later batch's query that outfmt 5's scope of the run finds for a database sequence whose
    // load by its Seq-align id throws (`ParsedSubject::lookup_throws`, the one owner of that
    // throw; not where deltablast's domain database of `-show_domain_hits` serves the id, whose
    // Bioseq enters the kept scope: `ParsedSubject::loaded_by_domain`, refused below by
    // `own_record_of_another_batch`): decision XT-X7-2c-6's take needs a load that succeeds (NCBI's
    // load of the reporting batch puts the sequence's Bioseq into the kept scope, which then takes
    // it for that query). Where the load throws, nothing enters that scope: the reporting batch's
    // reports load the sequence as one that no query holds (`db_subject::HitLoads`, `FormatThrow`:
    // a catch, a stop or LOSAT's refusal of that throw), and the later batch searches and reports
    // its own query. Nothing is noted (probe of line PS item PS-FQB-O3 with `pdbdual`, NCBI BLAST+
    // 2.17.0: with the prefetch off, outfmt 5 writes the first query's `Hit` of the sequence as its
    // catch and the later query's report as its own). Before the note of the sequence's first
    // lookup (`first_report`, below): the lookup that throws resolves no Bioseq that the kept scope
    // could hold for the id, so the later batch's lookup, among the queries read by then, is the
    // first.
    // The same holds for a deltablast domain section's `Hit` that the domain database's loader does
    // not serve and whose load by `-db`'s throws (`OtherBatches::load_throws`; NCBI BLAST+ 2.17.0
    // with `pdbdualdomn`, `BATCH_SIZE=1` or two rounds: outfmt 5 writes the first query's `Hit`
    // `pdb|1AB1|A` `Unknown`, `Hit_len` 0, though the later query has that id).
    if batch == BatchOfFind::Later
        && matches!(named, Named::Database(_))
        && (subject.lookup_throws().is_some()
            || (run.other_batches).is_some_and(|other| (other.load_throws)(subject, ordinal)))
    {
        return Ok(());
    }
    // The first lookup of the sequence in the run (`FirstReports`, by that Seq-align id: a
    // `-show_domain_hits` section's domain database sequence is apart from the `-db` sequence of
    // its ordinal): noted at every report whose scope finds a query by its Seq-align id, read
    // where it finds several (`FoundShown::note_found`).
    let first = seen.first_report(keys, query);
    // An earlier batch's query beside outfmt 5: outfmt 5 shows that query's Bioseq, a report whose
    // scope holds one batch the sequence itself, or a query of the reporting batch that the
    // earlier one hides (`hidden_find_of_the_batch`). One note cannot hold both, so the walk
    // refuses every such find as the run scope's, before it notes the pair, and the later walks
    // note each scope's finds apart. No comparison of what the two would write is made here: the
    // Bioseqs of one id differ in ids, titles, taxids, letters, and in the other sequences that a
    // load of the one brings into the scope (reviews RV_R3FG G2 and RV_R3FI H1 to H4 of line RG-XT
    // item X7-2g-R3: each comparison left one of them out).
    if both_scopes && batch == BatchOfFind::Earlier {
        let find = EarlierFind::SeqAlign { weak: found.weak() };
        return Err(named.earlier_batch_refusal(subject, program, find));
    }
    // A find of several queries is noted as the first added of the span's records
    // (`FoundShown::span_holder`, item b5-2 of line RG-KB), where they find several weakly of the
    // records that the scope holds at the sequence's first lookup (`FoundShown::note_found`,
    // `FirstReports`, decision KB-84-2011-B1),
    // but a `-subject` record's of `OfSeveral::Refused` and where `several_kept_refused`. Where
    // outfmt 5's scope finds a later batch's query weakly, which the walk does not hold (as NCBI's
    // scope does not at the reporting batch), the walk's own find among the held records decides,
    // with its own weakness (no `expected_weak`; review rv2011n N2). Where it finds the later
    // query by the Seq-align id itself (`later_own_id`), that query's id is the handle that the
    // sequence's first lookup resolved (`FirstReports`): NCBI's scope, kept for the run, keeps
    // that resolution when it adds the later batch (NCBI 2.17.0 scope_impl.cpp:984-1057
    // `x_ClearCacheOnNewData` resolves again only the handles without a Bioseq; the lookup is the
    // batch's prefetch, blast_aux.cpp:1111 `LoadSequencesToScope`; blast_format.cpp:2296-2313
    // keeps the scope for outfmt 5 alone) and searches the Bioseq that it took then in the later
    // query's place: a query that it held then (`FoundShown::held_at_first_lookup`; probe
    // `pir_blastp_b1_f5` of `m87/fx2011x`, blastp, blastn, tblastx and psiblast with
    // `BATCH_SIZE=1`: the later query `pir|KCPIR7| later` is written as `pir||KCPIR7 reporting`),
    // which LOSAT refuses, else the sequence itself, which passes only as that query's own record
    // (`own_record_of_another_batch`): nothing is noted for it.
    let later_own_id = batch == BatchOfFind::Later && !found.weak();
    let later_span = later_own_id.then(|| span.clone());
    let scope_span = span.clone();
    let ranged = ranged_scope.map(|ranged| (ranged, span.clone()));
    let record = |holder| (run.record)(holder).map(|held| held.titles_read(titles_read()));
    let kept = several_kept_refused(named, run, batch);
    let throws_in_read = run.loads_found
        && run.writers.is_some_and(FoundWriters::reads_found_loads)
        && subject.lookup_throws().is_some();
    let notes = !later_own_id
        && !kept
        && run.shows()
        && found_load_effect(run, subject).is_none()
        && !throws_in_read;
    let noted = notes.then(|| {
        // The scope in which the query's own Seq-id finds an earlier record (`own_id_holder`):
        // the find's, not the queries held at the sequence's first lookup (`first_lookup`).
        let repeat = QueryScopes::repeat(Some(scopes), query).map(|_| span.clone());
        let first_lookup =
            |span| FirstReports::held_span(first, span, |query| scopes.batch_span_of(query));
        // Another query that repeats the found one's ids in another handle shows as that one, which
        // LOSAT wrote for no record found as either.
        let held = (&record, run.skipped);
        if matches!(named, Named::Record(..))
            && !QueryScopes::repeats_in(Some(scopes), span.clone()).is_empty()
            && seen.repeats_found(keys, (span.clone(), run.known.clone()), held)
        {
            return Err(NotNoted::NoHolder);
        }
        seen.hidden = run.verdict().hidden.in_search(ranged_scope.is_some());
        seen.note_found(
            (query, repeat),
            ordinal,
            (keys, subject.alignment_id()),
            (batch != BatchOfFind::Later).then(|| found.weak()),
            (span, run.known.clone(), first_lookup),
            (&record, run.skipped),
            run.protein,
            (named.of_several(), to),
        )
    });
    let noted = noted.map(|noted| {
        let (holder, of_several) = noted?;
        // The run's ids decide for a find under a range, and for a `-subject` record's of several
        // queries.
        let of_record = of_several && matches!(named, Named::Record(..));
        let (ranged, span) = match ranged {
            Some(ranged) => ranged,
            None if of_record => {
                let shown = scopes.ids_of_several().ok_or(NotNoted::NoHolder)?;
                (shown, scope_span)
            }
            None => return Ok(()),
        };
        let start = span.start;
        let taken = [start, scopes.batch_span_of(query).start, holder];
        if ranged_kept && seen.ranged.get(&ranged_key()) == Some(&taken) {
            return Ok(());
        }
        let (span, held) = ((span, run.known.clone()), (&record, run.skipped));
        let reloads = || {
            !found.weak()
                || (run.other_batches).is_none_or(|other| (other.reloads)(subject, ordinal))
        };
        let dropped = |holder| holder_record(holder, start, &record, run.skipped);
        let takes = seen.surely_takes(holder, span, held, subject)
            && !(after_drop && (takes_query(dropped(holder)) || !reloads()));
        match takes
            && !ranged
                .note_find(RefusedFormats::Every)
                .refuses_call(run.writers)
        {
            true => {
                if ranged_kept {
                    seen.ranged.insert(ranged_key(), taken);
                }
                Ok(())
            }
            false => Err(NotNoted::NoHolder),
        }
    });
    if noted == Some(Ok(())) {
        return Ok(());
    }
    // A find that is not noted (a weak find that NCBI's exact rule does not surely take, one
    // whose holder the caller does not have or whose tabular ids LOSAT refuses, a sequence that
    // the run loads, several queries whose first added NCBI's walk does not determine, a find of
    // several queries that `several_kept_refused` keeps) stays refused (lead answer L18). Of an
    // earlier batch's query, beside outfmt 5, its words are those of `earlier_batch_refusal`: a
    // report whose scope holds one batch shows the sequence itself, whatever NCBI's weak rule
    // takes. Of several queries
    // (`Found::Several`), whose batches the scope does not tell, beside outfmt 5 (the run's scope
    // with the batches' starts, `BatchOfFind::Untold`): the words of both outcomes of
    // such a report (`EarlierFind::Several`, lead decision ad-RG-XT-78). Every other find keeps
    // the refusal of the batch's scope (`refuse_id_of_a_query`), as outfmt 5 alone does, but that
    // of one query of another batch that is the sequence's own record
    // (`own_record_of_another_batch`). A later batch's passes with no pair noted: every report shows
    // what its loads give, and where that is another sequence, `ShownHolders::shown` refuses outfmt 5's
    // report that finds the query (`HitLoads::kept_instead`). An earlier batch's is noted as that record gives
    // it (`FoundShown::note_own_record`: under `-query_loc`, whose searched records are cut, and
    // where the caller no longer holds the searched query): outfmt 5 writes that query's Bioseq,
    // whose title has no last period. A later batch's query found by the Seq-align id itself is that
    // only where no query that NCBI's scope holds at the sequence's first lookup finds it
    // (`FoundShown::held_at_first_lookup`), else NCBI searches that held query in its place.
    let held_takes_later = later_span.is_some_and(|span| {
        seen.held_at_first_lookup(
            (query, first),
            (span, run.known.clone()),
            (&record, run.skipped),
            scopes,
            keys,
        )
    });
    let of_other = (found, batch);
    let own = (!held_takes_later)
        .then(|| {
            own_record_of_another_batch(named, (subject, ordinal), of_other, run.other_batches)
        })
        .flatten();
    if let Some((item, own)) = own {
        let own = own.titles_read(titles_read());
        if batch == BatchOfFind::Later {
            return Ok(());
        }
        if seen.note_own_record(to, (query, ordinal), (item, own), run.protein) {
            return Ok(());
        }
    }
    let beside = || matches!(batch, BatchOfFind::Earlier | BatchOfFind::Untold);
    if earlier_batch(named, run, beside, |_| true) {
        let weak = found.weak();
        let find = match batch {
            BatchOfFind::Untold => EarlierFind::Several {
                display: false,
                weak,
            },
            _ => EarlierFind::SeqAlign { weak },
        };
        return Err(named.earlier_batch_refusal(subject, program, find));
    }
    match named {
        Named::Database(oid) => {
            // A query that LOSAT does not note for the titles of its whole Bioseq that a report
            // reads: the words of that query's find by a generated id.
            let effect = match noted {
                Some(Err(NotNoted::Untitled(reason))) => Some(untitled_effect(reason)),
                _ => None,
            };
            crate::algorithm::common::database::refuse_id_of_a_query(
                subject,
                oid,
                Some(found),
                program,
                effect.as_deref(),
            )
        }
        Named::Record(id, _) | Named::Twin(id) => {
            Err(crate::seqid::id_scope::subject_find_refusal(id, program))
        }
    }
}

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:433, 497-498
// NCBI reference (598d8ae6): c++/src/objtools/format/sam_formatter.cpp:131-141, 179-187, 212-243
/// [`check`] of a sequence whose Seq-align id finds no query: the writers that look its display id
/// up again ([`FoundWriter::display_lookup`]) write what they find by it, the description lines
/// that query's title and SAM its length and letters ([`FoundShown::note_described`]; line RG item
/// X7-3, line RG-XT item qloc-ownid). What is not noted for a `-subject` record or for SAM is
/// refused here; for a database sequence's description line, by the description tables
/// (`common::database::refuse_display_id_of_a_query`). A sequence whose display id no query has is
/// noted by neither.
fn check_display_find(
    seen: &mut FoundShown,
    (subject, named): (&ParsedSubject, Named<'_>),
    (query, ordinal, hsps): (usize, u32, &ReportedHsps<'_>),
    scopes: &crate::blastinput::query_batch::QueryScopes,
    (run, to): (&SeenRun<'_, '_>, NoteTo),
    program: &str,
) -> anyhow::Result<()> {
    let Some(writers) = run.writers else {
        return Ok(());
    };
    let mut lookups = writers.display_lookups().peekable();
    if lookups.peek().is_none() {
        return Ok(());
    }
    let keys = subject.reported_keys();
    let finds = scopes.of_query(query);
    // None where the display id is the Seq-align id: that lookup is the one of `check`.
    let found = finds.display_found(keys);
    let found = found.and_then(|found| Some((found, subject.display_other_id()?)));
    let letters = |writer: &FoundWriter<'_>| matches!(writer, FoundWriter::Sam { target_letters, .. } if *target_letters);
    let letters = writers.writers.iter().any(letters);
    // SAM wrote every reported sequence itself before, but in a run of a `-subject` record that a query
    // of a later batch is found for (`SubjectFinds::resolve`): what LOSAT does not tell of its display
    // id stays so without a range, and under one where no row shows it.
    let sam_as_before = |seen: &mut FoundShown, id: &crate::seqid::model::ParsedSeqId| match scopes
        .ids_under_range()
    {
        None => scopes.note_shown_otherwise().is_ok(),
        Some(_) => {
            // The remap to the record's own numbers leaves this pair out where the query's id names it: a
            // record that this query repeats (`Named::Twin`).
            let own = (run.record)(query).and_then(QueryRecordRef::seq_loc_id);
            let kept = own.is_some_and(|own| {
                crate::seqid::relation::subject_remap_kept(own, subject.alignment_id())
            });
            let placement = (run.placements)(ordinal).map(|placement| RecordPlacement {
                offset: if kept { 0 } else { placement.offset },
                ..placement
            });
            let reported = (id, placement, &(hsps.ranges)()[..]);
            let span = match named {
                Named::Database(_) => scopes.batch_span_of(query),
                _ => scopes.read_span_of(query),
            };
            !seen.sam_shows_other(reported, span, run)
        }
    };
    for lookup in lookups {
        if lookup == DisplayLookup::Rows {
            match subject.sam_lookup() {
                SamLookup::SeqAlign => continue,
                SamLookup::Display => {}
                SamLookup::Other(id) => {
                    if finds.finds_id(id) && !sam_as_before(seen, id) {
                        return Err(sam_find_refusal(subject, named, id, program));
                    }
                    continue;
                }
            }
        }
        let Some((display, display_id)) = found else {
            continue;
        };
        seen.hidden = HiddenParts::of_lookup(lookup, letters);
        let Named::Database(_) = named else {
            // A `-subject` record has no description table that refuses what the line does not
            // note (several queries whose first added NCBI's walk does not determine, a weak or
            // name-only find that NCBI's exact rule does not surely take, a query whose tabular
            // ids LOSAT refuses): the check refuses it, as the read did before line RG-XT item
            // X7-6 (fix round F2, review R-a2 B1).
            let twin = matches!(named, Named::Twin(_));
            let described = seen.describe_record(
                (query, ordinal),
                (display_id, keys, display),
                scopes,
                run,
                (lookup, twin, to),
            );
            if described.is_err()
                && !(lookup == DisplayLookup::Rows && sam_as_before(seen, display_id))
            {
                return Err(named.generated_refusal(subject, program, ""));
            }
            continue;
        };
        // The query that the lookup finds is one of the batch's span, also where the run's scope
        // for outfmt 5 holds others that the display id matches: none for a later batch's query,
        // which the writer's scope does not hold.
        let span = scopes.batch_span_of(query);
        match lookup {
            DisplayLookup::Lines => {
                // Beside outfmt 5, the batch of the find as the tables' refusal asks it
                // (`QueryScopes::batch_of_display_find`). The line's scope of one batch does not hold
                // an earlier batch's query, and outfmt 5 looks no display id up: every format writes
                // the sequence itself.
                let (_, batch) = scopes.batch_of_display_find(query, keys, display);
                if batch == BatchOfFind::Earlier {
                    continue;
                }
            }
            DisplayLookup::Rows => {
                let held = (&run.record, run.skipped);
                let of_batch = seen.span_find(span.clone(), run.known.clone(), held, |holders| {
                    holders.display_found(keys)
                });
                if of_batch == Ok(None) {
                    continue;
                }
                // In a batch after the first the id may be known from an earlier report, so that
                // DUST binds it (`FoundShown::dust_other`); in the first it is not. Refused
                // also where only the `@SQ` lines of `SR` tell the two queries apart: LOSAT does not
                // tell whether the id was known.
                if span.start > 0 {
                    let several = OfSeveral::FirstAdded;
                    let taken = seen.span_holder(
                        span.clone(),
                        run.known.clone(),
                        held,
                        several,
                        |holders| (holders.display_found(keys), display_id),
                    );
                    let taken = taken.map(|(holder, _)| holder);
                    if seen.dust_may_show(display_id, taken, &span, run) {
                        if sam_as_before(seen, display_id) {
                            continue;
                        }
                        return Err(sam_find_refusal(subject, named, display_id, program));
                    }
                }
            }
        }
        let noted = seen.note_described(
            (query, ordinal),
            (Some(display_id), keys),
            (span, run.known.clone()),
            (run.record, run.skipped),
            run.protein,
            (lookup, to),
        );
        // What a description line does not note, the description tables refuse.
        if lookup == DisplayLookup::Rows && noted.is_err() && !sam_as_before(seen, display_id) {
            return Err(sam_find_refusal(subject, named, display_id, program));
        }
    }
    Ok(())
}

/// LOSAT's refusal of a sequence that SAM (outfmt 17) names by the id `id`, which finds a query
/// whose Bioseq LOSAT does not tell or does not write there ([`check_display_find`]).
#[cold]
fn sam_find_refusal(
    subject: &ParsedSubject,
    named: Named<'_>,
    id: &crate::seqid::model::ParsedSeqId,
    program: &str,
) -> anyhow::Error {
    let Named::Database(oid) = named else {
        return named.generated_refusal(subject, program, "");
    };
    let mut name = Vec::new();
    crate::seqid::label::fasta(id, &mut name);
    crate::algorithm::common::database::parsed_refusal(
        oid(),
        &format!(
            "has the id {}, by which SAM (outfmt 17) names it and which NCBI BLAST+'s scope can \
             match to a query of the query batch that reports it: NCBI BLAST+ then takes that \
             query's length (and with SQ its letters) for it",
            String::from_utf8_lossy(&name)
        ),
        program,
    )
}

/// [`check`] of a `-subject` record that a query repeats while another query matches its id weakly
/// ([`Named::Twin`]). NCBI's scope resolves each of the record's two ids at its first lookup in the
/// run ([`FirstReports`]): where it held the repeat then, or no query that the id matches, every
/// report shows the record's own contents, the repeat's alike, and nothing is noted. Where it held
/// the other query alone, NCBI shows that query for the record. By the Seq-align id, it also
/// searches that query in the place of the repeat, read later: refused. By the display id it does
/// not, since it looks the repeat up by its Seq-align id: written ([`check_display_find`]).
fn check_twin(
    seen: &mut FoundShown,
    (subject, named): (&ParsedSubject, Named<'_>),
    (query, ordinal, hsps): (usize, u32, &ReportedHsps<'_>),
    scopes: &crate::blastinput::query_batch::QueryScopes,
    (run, to): (&SeenRun<'_, '_>, NoteTo),
    program: &str,
) -> anyhow::Result<()> {
    let keys = subject.reported_keys();
    let first = seen.first_report(keys, query);
    let takes_other = |writer: &FoundWriter<'_>| {
        writer
            .first_own_lookup(first)
            .is_some_and(|first| scopes.taken_at(first, &keys.own, &keys.weak) == Some(true))
    };
    if (run.writers).is_some_and(|writers| writers.writers.iter().any(takes_other)) {
        return Err(named.generated_refusal(subject, program, ""));
    }
    check_display_find(
        seen,
        (subject, named),
        (query, ordinal, hsps),
        scopes,
        (run, to),
        program,
    )
}

/// Whether LOSAT refused, before the first lookups of the display ids were followed, a run in which a
/// `-subject` record's display id finds `found` in the run's scope (of the searched query `query`): one
/// query of a later batch than the run's first, several of such batches, or one with the id itself after
/// another query of an earlier batch ([`hidden_before`]). `unwritten`: a report without a description
/// line of the record looked at no several that the id matches weakly.
fn refused_before(
    (_, keys, found): DisplayFind<'_>,
    of: (&crate::blastinput::query_batch::QueryScopes, usize),
    unwritten: bool,
) -> bool {
    use crate::seqid::relation::{Found, RecordFound};
    let (scopes, query) = of;
    let find = RecordFound { found, own: false };
    let first = scopes.of_query(query).first_holder(keys.of_find(find));
    let asked = !(unwritten && matches!(found, Found::Several { weak: true }));
    asked && first.is_some_and(|first| scopes.is_of_later_batch(first)) || hidden_before(keys, of)
}

/// Whether a query with the display id of a `-subject` record itself is of a later batch than another
/// query that the id matches weakly (`QueryFinds::record_hidden`).
fn hidden_before(
    keys: &crate::seqid::relation::ReportedKeys,
    (scopes, query): (&crate::blastinput::query_batch::QueryScopes, usize),
) -> bool {
    let hidden = scopes.of_query(query).record_hidden(keys);
    hidden.is_some_and(|hidden| !scopes.same_batch(hidden.first, hidden.hider))
}

/// Whether the one query of the scope of the searched query `query` that holds the display id of
/// a `-subject` record (of the reported keys `keys`), which a query repeats ([`Named::Twin`]), is
/// that repeat: its Seq-loc's id is the record's Seq-align id, by which NCBI looks it up.
fn repeats_alone(
    scopes: &crate::blastinput::query_batch::QueryScopes,
    query: usize,
    keys: &crate::seqid::relation::ReportedKeys,
) -> bool {
    matches!(
        scopes.of_query(query).display_found(keys),
        Some(crate::seqid::relation::Found::Query { weak: false, .. })
    )
}

// NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:984-1057, 1769-1785
/// Whether a searched query from `start` on has the id `id` of a `-subject` record itself (its keys `own`),
/// which the report of the query `first` looked up before, and whose lookup took another Bioseq: another
/// query, or the record (not where that query repeats it, `twin`).
fn is_replaced(
    scopes: &crate::blastinput::query_batch::QueryScopes,
    (first, start): (usize, usize),
    (own, weak, id): (&[u64], &[u64], &crate::seqid::ParsedSeqId),
    twin: bool,
    (run, has_rows): (&SeenRun<'_, '_>, &dyn Fn(usize) -> bool),
) -> bool {
    first < start
        && scopes.later_searched_holds(start, own)
        && scopes.taken_at(first, own, weak).unwrap_or(!twin)
        && is_looked_up_from(start, id, run, Some(has_rows))
}

// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_fasta_input.cpp:462-463
// NCBI reference (598d8ae6): c++/src/objtools/format/sam_formatter.cpp:131-141, 179-187, 212-243
/// Whether NCBI looks a searched query from `from` on, of those that the caller `run` holds, up by
/// the id `id`: where its Seq-loc's id has the handle, not another id of it (`gi|7|gb|X.1|` for
/// `gb|X.1|`), but in SAM, which names a query that has rows (`has_rows`; `None`: not known) by its
/// accession and looks it up by that. `true` where the caller holds no query.
fn is_looked_up_from(
    from: usize,
    id: &crate::seqid::model::ParsedSeqId,
    run: &SeenRun<'_, '_>,
    has_rows: Option<&dyn Fn(usize) -> bool>,
) -> bool {
    let sam = |writer: &FoundWriter<'_>| matches!(writer, FoundWriter::Sam { .. });
    let sam = run
        .writers
        .is_some_and(|writers| writers.writers.iter().any(sam));
    let from = from.max(run.known.start);
    let mut later = (from..run.known.end)
        .map_while(|query| Some((query, (run.record)(query)?)))
        .peekable();
    later.peek().is_none()
        || later.any(|(query, record)| {
            match sam && has_rows.is_none_or(|has_rows| has_rows(query)) {
                true => has_handle_of(record.bioseq_ids(), id),
                false => record.is_looked_up_by(id),
            }
        })
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_setup_cxx.cpp:629-652
/// Whether no searched query from `start` on that NCBI looks up by the Seq-align id of one of the
/// protein records `records` of a BLASTX run has rows (`has_rows`), and the batch holds another query
/// with letters (`has_letters`). NCBI cannot read the record's letters as the query's (`Incompatible sequence
/// codings: 8 -> 4`), so such a query has no hits, and a batch of them alone fails the run (NCBI
/// BLAST+ 2.17.0, probe `bxl.py` of h/lead150/QLX).
#[cold]
fn unread_in_place(
    start: usize,
    records: &[(Named<'_>, &ParsedSubject)],
    run: &SeenRun<'_, '_>,
    (has_rows, has_letters): (&dyn Fn(usize) -> bool, &dyn Fn(usize) -> bool),
) -> bool {
    let mut another = false;
    let batch = start.max(run.known.start)..run.known.end;
    for (query, record) in batch.map_while(|query| Some((query, (run.record)(query)?))) {
        let in_place = |(_, subject): &(Named<'_>, &ParsedSubject)| {
            record.is_looked_up_by(subject.alignment_id())
        };
        if !records.iter().any(in_place) {
            another |= has_letters(query);
        } else if has_rows(query) {
            return false;
        }
    }
    another
}

// NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:984-1057, 1769-1785
/// LOSAT's refusal of a batch (from the run's searched query `start`) that holds a query whose id
/// a report of a batch before looked up for one of the found `-subject` records `records`
/// (`query_batch::SubjectFinds::records`), by its Seq-align id or by its display id, as the
/// writers of `run` look them up ([`FoundWriter::looks_seq_align_id_up`],
/// [`FoundWriter::display_lookup`]; [`FirstReports`], as the caller noted
/// them, [`RecordLookups`]), where the scope resolved the id then to another Bioseq than that
/// query's (the record itself, or a query that the id matches weakly): NCBI's scope keeps that
/// Bioseq for the run, sets the later query up with its letters and shows it as that query. Not
/// where the lookup took the record and the query repeats it ([`Named::Twin`]), nor by the display
/// id for a description line where that repeat alone holds it ([`repeats_alone`]): SAM looks the
/// repeat itself up by that id for the length and the letters of its own record. Nor in BLASTX's
/// tables where the later query has no rows ([`unread_in_place`]). `has_rows`: whether
/// a query of the batch has rows in the reports ([`is_looked_up_from`]); `other_molecule`: in BLASTX,
/// whose records are not of the queries' molecule, whether a query has letters of a base. In a
/// program that reads its queries batch by batch; one that reads them before its search refuses
/// the record at that first report ([`check`]).
pub(crate) fn check_replaced_queries<'s>(
    seen: &FoundShown,
    records: impl IntoIterator<Item = (Named<'s>, &'s ParsedSubject)>,
    (scopes, start): (&crate::blastinput::query_batch::QueryScopes, usize),
    (has_rows, other_molecule): (&dyn Fn(usize) -> bool, Option<&dyn Fn(usize) -> bool>),
    run: &SeenRun<'_, '_>,
    program: &str,
) -> anyhow::Result<()> {
    let Some(writers) = run.writers else {
        return Ok(());
    };
    // No report came before the run's first batch.
    if start == 0 {
        return Ok(());
    }
    let records: Vec<_> = records.into_iter().collect();
    let unread = other_molecule.is_some_and(|has_letters| {
        writers.shows_rows_alone() && unread_in_place(start, &records, run, (has_rows, has_letters))
    });
    for (named, subject) in records {
        let keys = subject.reported_keys();
        let reports = &seen.first_reports;
        let twin = matches!(named, Named::Twin(_));
        // Whether the report of the query `first` looked an id up for which a later batch's query
        // has the id itself (the keys `own`, and the handle of `id`), and took another Bioseq.
        let replaced = |first: usize, own: &[u64], weak: &[u64], id: &crate::seqid::ParsedSeqId| {
            is_replaced(
                scopes,
                (first, start),
                (own, weak, id),
                twin,
                (run, has_rows),
            )
        };
        let own = || {
            let id = subject.alignment_id();
            (reports.reported(keys)).is_some_and(|first| {
                let lookups = writers.writers.iter();
                let mut lookups = lookups.filter_map(|writer| writer.first_own_lookup(first));
                lookups.any(|first| replaced(first, &keys.own, &keys.weak, id))
            })
        };
        let display = |lookup: DisplayLookup| {
            let first = reports.described(keys, start, lookup).possible;
            let id = subject.display_other_id();
            id.is_some_and(|id| replaced(first, &keys.display, &keys.display_weak, id))
                && match lookup {
                    DisplayLookup::Lines => !(twin && repeats_alone(scopes, start, keys)),
                    DisplayLookup::Rows => matches!(subject.sam_lookup(), SamLookup::Display),
                }
        };
        if !unread && own()
            || writers.display_lookups().any(display)
                && (twin || scopes.of_query(start).found(keys).is_none())
        {
            return Err(named.generated_refusal(subject, program, ""));
        }
    }
    Ok(())
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:673-678
// NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:984-1057, 1769-1785
/// Notes that the run of the format of `writer` looks the found `-subject` record `subject` up by its
/// Seq-align id at the searched query `query`, whether a report shows it or not ([`FirstReports`]):
/// psiblast's and deltablast's prefetch reads the hits before `-max_target_seqs` cuts them, and their
/// PSSM reads the included ones beside every format. LOSAT's refusal where a later batch holds a query
/// with that id, whose place the Bioseq of the lookup takes for the run ([`is_replaced`]; NCBI BLAST+
/// 2.17.0, psiblast `-max_target_seqs 1`).
pub(crate) fn check_looked_up(
    seen: &mut FoundShown,
    (named, subject): (Named<'_>, &ParsedSubject),
    (scopes, query): (&crate::blastinput::query_batch::QueryScopes, usize),
    (writer, run): (&FoundWriter<'_>, &SeenRun<'_, '_>),
    program: &str,
) -> anyhow::Result<()> {
    let keys = subject.reported_keys();
    seen.first_report(keys, query);
    let looked_up = writer.first_own_lookup(query).unwrap_or(query);
    let (own, weak) = (keys.own.as_slice(), keys.weak.as_slice());
    let twin = matches!(named, Named::Twin(_));
    let later = (looked_up, scopes.read_span_of(query).end);
    let id = subject.alignment_id();
    match is_replaced(scopes, later, (own, weak, id), twin, (run, &|_| true)) {
        true => Err(named.generated_refusal(subject, program, "")),
        false => Ok(()),
    }
}

// NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:3136-3157
// NCBI reference (598d8ae6): c++/src/app/blast/blastn_app.cpp:183-184
/// LOSAT's refusal of BLASTN's archive (outfmt 11) of a `-subject` search with the records
/// `subjects`, reported or not, where DUST masks two queries read so far that would each bind one
/// id of a record ([`DustedQueries`]): NCBI posts `(1202.17) CScope::GetSynonyms: ... is resolved to
/// another Bioseq` for the second, which the archive holds among its messages, and LOSAT does not; and
/// of one whose record, in the batch that `archived` is of (the run's first), LOSAT writes as another query
/// than the one that DUST bound its id to before (`archived`: the records that the archive writes as a query,
/// each with the id that the refusal names, `query_batch::SubjectFinds::archived`).
/// A `-db` search has no such id before a report of it, and posts none.
pub(crate) fn check_dusted_archive<'s>(
    seen: &mut FoundShown,
    (subjects, archived): (
        impl IntoIterator<Item = &'s ParsedSubject> + Clone,
        impl IntoIterator<Item = (&'s crate::seqid::ParsedSeqId, &'s ParsedSubject)>,
    ),
    scopes: &crate::blastinput::query_batch::QueryScopes,
    run: &SeenRun<'_, '_>,
    program: &str,
) -> anyhow::Result<()> {
    let archive = |writer: &FoundWriter<'_>| matches!(writer, FoundWriter::SubjectArchive);
    let archives = (run.writers).is_some_and(|writers| writers.writers.iter().any(archive));
    let Some(dusted) = seen.dusted.of(0).filter(|_| archives) else {
        return Ok(());
    };
    let mut archived = archived.into_iter().peekable();
    if dusted.queries.len() < 2 && archived.peek().is_none() {
        return Ok(());
    }
    if dusted.records.is_none() {
        let ids = (subjects.clone().into_iter()).flat_map(ParsedSubject::bioseq_ids);
        let named = |id: &&crate::seqid::model::ParsedSeqId| {
            id.textseq().is_some_and(|text| text.name.is_some())
        };
        let named = ids.filter(named);
        dusted.records = Some(
            named
                .filter_map(crate::seqid::relation::exact_handle_key)
                .collect(),
        );
    }
    let span = scopes.read_span_of(0);
    if let Some((named, _)) = archived.find(|(_, subject)| seen.dusts_apart(subject, &span, run)) {
        return Err(crate::seqid::id_scope::subject_find_refusal(named, program));
    }
    let Some(dusted) = seen.dusted_several(0) else {
        return Ok(());
    };
    let read = dusted.read_to(usize::MAX, &run.record);
    if read && !dusted.rebinds {
        return Ok(());
    }
    refuse_unposted_synonyms(dusted, scopes)?;
    let rebound = |id: &&crate::seqid::model::ParsedSeqId| {
        let held = dusted.holders(id, usize::MAX);
        held.map_or(!read, |held| held.other.is_some())
    };
    let mut ids = subjects.into_iter().flat_map(ParsedSubject::bioseq_ids);
    match ids.find(rebound) {
        Some(id) => Err(crate::seqid::id_scope::subject_find_refusal(id, program)),
        None => Ok(()),
    }
}

// NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_tree.cpp:1301-1328, 1581-1628
// NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:3136-3157
/// Of the queries `record` of one batch of a `-db` search, from the searched query `first`, which
/// BLASTN writes to its archive, LOSAT's refusal of a run with a find that was refused before
/// (`shown_ids::ShownIds`) where DUST masks two queries `gb|X.1|` and `gb|X.2|`: NCBI posts the warning of [`check_dusted_archive`] for `gb|X|`,
/// which no record has, once the process has read any id of that handle tree (one type, or GenBank,
/// EMBL and DDBJ) without a version, of that prefix and number of digits. A run without such a find is
/// written without the warning, as before.
pub(crate) fn check_unposted_synonyms<'r>(
    seen: &mut FoundShown,
    (first, record): (usize, impl Fn(usize) -> Option<QueryRecordRef<'r>>),
    scopes: &crate::blastinput::query_batch::QueryScopes,
) -> anyhow::Result<()> {
    let Some(dusted) = seen.dusted_several(first) else {
        return Ok(());
    };
    dusted.read_to(usize::MAX, &record);
    refuse_unposted_synonyms(dusted, scopes)
}

/// [`check_unposted_synonyms`] of the masked queries read, in a `-subject` search too.
fn refuse_unposted_synonyms(
    dusted: &DustedQueries,
    scopes: &crate::blastinput::query_batch::QueryScopes,
) -> anyhow::Result<()> {
    match dusted
        .rebound
        .iter()
        .any(|family| scopes.has_read_family(family))
    {
        true => scopes.note_shown_otherwise(),
        false => Ok(()),
    }
}

/// What NCBI does with a found PSSM query whose whole Bioseq's titles LOSAT does not make
/// (`reason`, after "a PSSM query": [`QuerySource::titles`] `Err`) where a report of the run
/// writes them: the one text of the refusals of a sequence that the scope finds as that query,
/// by a generated id ([`note_generated_titled`]) or by its own ([`NotNoted::Untitled`]).
pub(crate) fn untitled_effect(reason: &str) -> String {
    format!("writes that query in its place with its title, a PSSM query {reason}")
}

/// `check`'s refusal, before the round's reports (the error ends the call in `prefetch_call`), of
/// a database sequence `subject` (`oid`) that a call of outfmt 5 and formats of one batch's scope
/// notes apart (`FoundWriters::split`) where the two scopes take other letters for it
/// ([`FoundShown::scopes_take_other_letters`]) and the round makes psiblast's or deltablast's next
/// or saved PSSM (`effect`, `SearchReads::effect`): NCBI makes each format's PSSM of its own
/// scope's find, LOSAT one PSSM for the call's formats.
fn scopes_pssm_refusal(
    subject: &ParsedSubject,
    oid: crate::seqdb::Oid,
    program: &str,
    effect: &str,
) -> anyhow::Error {
    crate::algorithm::common::database::parsed_refusal(
        oid,
        &format!(
            "has the Seq-align id {}, which the run's scope (outfmt 5) and the scope of its \
             query batch (the other formats) find as queries of other letters, or as a query in \
             one of them only: NCBI BLAST+ {effect}, of each format's own scope, and LOSAT \
             makes one PSSM for the formats of a search",
            String::from_utf8_lossy(&subject.alignment_fasta())
        ),
        program,
    )
}

/// `check`'s refusal, as [`scopes_pssm_refusal`], where one of the two scopes alone finds a query for
/// the sequence ([`FoundShown::in_one_scope_alone`]) and its load, which the other's formats make, posts a
/// message ([`load_effect`]): each format's run alone has its own messages.
fn scopes_texts_refusal(
    subject: &ParsedSubject,
    oid: crate::seqdb::Oid,
    program: &str,
) -> anyhow::Error {
    crate::algorithm::common::database::parsed_refusal(
        oid,
        &format!(
            "has the Seq-align id {}, which one alone of the run's scope (outfmt 5) and the scope of \
             its query batch (the other formats) finds as a query: NCBI BLAST+ loads the sequence, \
             with a message, for the formats of the other",
            String::from_utf8_lossy(&subject.alignment_fasta())
        ),
        program,
    )
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:707-740, 2295-2314
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml_format.cpp:552-566
/// The query, its number in the run's scope and its record, that the run's scope of outfmt 5 finds
/// by its own Seq-align id for a database sequence (`named`; `subject`, ordinal id `ordinal`) in
/// another batch than the reporting one (`found`, of the batch `batch`,
/// `QueryScopes::batch_of_find`), where that query is the sequence's own record ([`own_record`] of
/// `other`'s record and letters: the same ids, title and letters, LOSAT's own rule for `-db`,
/// Owner-delegated, in docs/decisions/OWNER_DECISIONS.d/2105.md; the criterion of Owner decision
/// 15, which X7-6 superseded for `-subject`, Q-X76-15=A): `check` lets the sequence through. Of a
/// later batch: NCBI's formatter writes the reporting query's XML before its reader reads that
/// batch, so the report shows the sequence itself (its prefetch loads it from the database), and
/// its scope, kept for the run, then takes that Bioseq for the later query, which it searches and
/// shows as the database sequence (decision XT-X7-2c-6): nothing is noted. Of an earlier batch:
/// outfmt 5's walk alone, where it did not note the searched query (`SeenRun::shows`,
/// [`NotNoted`]): the report writes the query's Bioseq ([`FoundShown::note_own_record`]). Probe
/// `self3` of line RG-XT item X7-2h (h/lead90/SELF.md, NCBI BLAST+ 2.17.0): a self-search of more
/// than one batch against a database made of the query file writes every format (blastp, blastn,
/// tblastx, psiblast). A record that differs (another title, ids, letters, a taxid), a weak find
/// and a find of several queries keep LOSAT's refusal (`refuse_id_of_a_query`), and so does a
/// sequence whose Seq-align id deltablast's domain database of `-show_domain_hits` answers
/// (`other.domain`): its loader comes before `-db`'s (`deltablast_app.cpp:252-256`), so NCBI's
/// scope takes the domain database's Bioseq for the id, or its load throws. Of a later batch, what
/// the scope keeps for the later query is then not the `-db` record (NCBI writes the domain
/// sequence's title as that query's, or stops where that sequence is shorter than the query). Asked
/// only where `check` refuses otherwise: it reads the sequence's letters.
fn own_record_of_another_batch<'r>(
    named: Named<'_>,
    (subject, ordinal): (&ParsedSubject, u32),
    (found, batch): (crate::seqid::relation::Found, BatchOfFind),
    other: Option<OtherBatches<'_, 'r>>,
) -> Option<(usize, QueryRecordRef<'r>)> {
    let (Named::Database(_), BatchOfFind::Earlier | BatchOfFind::Later, Some(other)) =
        (named, batch, other)
    else {
        return None;
    };
    let crate::seqid::relation::Found::Query { item, weak: false } = found else {
        return None;
    };
    (other.record)(item)
        .filter(|record| own_record(subject, *record, || (other.letters)(ordinal)))
        .filter(|_| !(other.domain)(subject))
        .map(|record| (item, record))
}

/// Whether the query record `record` (read under `-parse_deflines`) is the database sequence
/// `subject`'s own record, as NCBI's formatters read a Bioseq of either: the sequence has one
/// definition line, without a taxid and without a UTF8String read, whose Seq-ids are the
/// record's ids in their order and whose title is the record's title, and `letters()` (the
/// sequence's letters, [`found_letters`]) are the record's whole letters as [`compare_found`]
/// compares them (a record whose letters the caller dropped is not the sequence's).
fn own_record(
    subject: &ParsedSubject,
    record: QueryRecordRef<'_>,
    letters: impl FnOnce() -> Option<Vec<u8>>,
) -> bool {
    let Some(believed) = record.believed.filter(|_| !record.is_apart()) else {
        return false;
    };
    let set = subject.defline_set();
    let [line] = set.deflines.as_slice() else {
        return false;
    };
    if set.utf8
        || line.taxid.is_some_and(|taxid| taxid != 0)
        || line.ids != believed.ids
        || line.title.as_deref().unwrap_or_default() != record.title
    {
        return false;
    }
    let whole = compare_found_letters(
        record.letters,
        record.length,
        letters().as_deref(),
        &[0..record.length],
    );
    whole.length && whole.aligned
}

/// What the Seq-align id of a reported sequence (its scope keys `keys`, reported by the searched
/// query `query`, whose scope is `finds`) finds for `check`: the find, the span of the queries whose Bioseqs
/// `FoundShown::note_found` walks for it, and its batch (`QueryScopes::batch_of_find`), else
/// `None` (the display id's lookup follows). A walk of formats that keep one batch's
/// scope alone (`one_batch`: none is outfmt 5, `FoundWriters::keeps_run_scope`; asked only for a
/// find of another batch's query or of several queries) finds what the reporting batch's scope
/// finds, as their command lines alone: no later or earlier batch's query, which only outfmt 5's
/// scope of the run holds, but a query that the other one hides there
/// (`QueryScopes::batch_of_seq_align_find`, `hidden`: [`hidden_find_of_the_batch`]; review RV2H-1
/// B2-1), and of several queries of the run, the batch's one query, or its several, else nothing,
/// as the display id's lookup finds (`FoundShown::note_described`; review RV2H-2 N2). A sequence
/// that the batch's keys find a query for and that these formats write as itself all the same is
/// given to `as_itself`. Where the walk's notes do not hold the batch's span (`run.known`), a find
/// of several queries stays the run's (`BatchOfFind::Untold`).
fn seq_align_find(
    seen: &mut FoundShown,
    scopes: &crate::blastinput::query_batch::QueryScopes,
    (query, keys, finds): (
        usize,
        &crate::seqid::relation::ReportedKeys,
        crate::seqid::relation::QueryFinds<'_>,
    ),
    run: &SeenRun<'_, '_>,
    one_batch: impl FnOnce() -> bool,
    (hidden, as_itself): (
        impl FnOnce(crate::seqid::relation::Found) -> HiddenFind,
        impl FnOnce(&mut FoundShown),
    ),
) -> Option<(
    crate::seqid::relation::Found,
    std::ops::Range<usize>,
    BatchOfFind,
)> {
    let found = finds.found(keys)?;
    let batch = scopes.batch_of_find(query, found);
    if batch == BatchOfFind::Reporting || !one_batch() {
        return Some((found, scopes.span_of(query), batch));
    }
    let span = scopes.batch_span_of(query);
    // Without the run's records (BLASTX, TBLASTN), the batch's span tells what it finds, below.
    if batch == BatchOfFind::Earlier && run.other_batches.is_some() {
        return match hidden(found) {
            HiddenFind::Query(hidden) => Some((hidden, span, BatchOfFind::Reporting)),
            HiddenFind::AsItself => {
                as_itself(seen);
                None
            }
            HiddenFind::None => None,
        };
    }
    let (found, batch) = match batch {
        BatchOfFind::Later => scopes.batch_of_seq_align_find(query, keys, found),
        _ => (found, batch),
    };
    match batch {
        BatchOfFind::Later => None,
        BatchOfFind::Reporting => Some((found, span, batch)),
        BatchOfFind::Earlier | BatchOfFind::Untold => {
            let batch_find = seen.span_find(
                span.clone(),
                run.known.clone(),
                (&run.record, run.skipped),
                |holders| holders.found(keys),
            );
            match batch_find {
                Ok(None) => None,
                Ok(Some(own)) => Some((own, span, BatchOfFind::Reporting)),
                Err(_) => Some((found, scopes.span_of(query), batch)),
            }
        }
    }
}

/// Whether `check` keeps refused, not noted, a find of the run's scope whose batches the scope
/// does not tell (`batch`, `BatchOfFind::Untold`: several queries) where reports beside outfmt 5
/// keep one batch's scope ([`earlier_batch`], false for a `-subject` record, whose find of several
/// queries `OfSeveral::Refused` keeps refused): their scope may take another query or none, and
/// `check` refuses it in the words of both outcomes (`EarlierFind::Several`, lead decision
/// ad-RG-XT-78), after which the walks note each scope's finds apart and each format writes its
/// own scope's find ([`per_format`], `FoundWriters::split`; decision KB-65-PERFMT). Every other
/// find of several queries is noted where NCBI's scope takes one (`FoundShown::note_found`,
/// decision KB-84-2011-B1 of line RG-KB, which replaced the refusal of such finds in the rounds
/// that make a PSSM: NCBI BLAST+ 2.17.0's bytes there are those of the batches' rule).
fn several_kept_refused(named: Named<'_>, run: &SeenRun<'_, '_>, batch: BatchOfFind) -> bool {
    batch == BatchOfFind::Untold && earlier_batch(named, run, || true, |_| true)
}

/// What the reporting batch's scope finds for a database sequence whose Seq-align id an earlier
/// batch's query has ([`hidden_find_of_the_batch`]).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum HiddenFind {
    /// No query of the batch.
    None,
    /// The batch's keys find a query, but the reports that keep the batch's scope write the
    /// sequence itself: NCBI's weak rule surely takes no query of the batch, or no report shows one
    /// that it may take apart from the sequence.
    AsItself,
    /// This find of the batch: a query that a report shows apart from the sequence.
    Query(crate::seqid::relation::Found),
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2310-2313
// NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_tree.cpp:1438-1489
/// What the reporting batch's scope finds for the database sequence `subject` (`sequence`: with its
/// ordinal id and the cell of its letters; keys `keys`, reported by the searched query `query` with
/// the HSPs `hsps`) where a query of an earlier batch (`found`) has the Seq-align id itself and so
/// hides it in the run's scope. The command line alone of a format that keeps one batch's scope
/// shows a query of the batch that the id matches weakly, outfmt 5's the earlier one (NCBI BLAST+
/// 2.17.0, `gb|AAQ00009|` before `gb|AAQ00009.1|` for the sequence `gb|AAQ00009|`, `BATCH_SIZE=1`).
/// In a walk of both kinds of formats `check` refuses it in the words of several queries
/// (`EarlierFind::Several`), after which the walks note each scope's finds apart ([`per_format`];
/// decision KB-65-PERFMT) and the part of one batch's formats takes the hidden find
/// ([`seq_align_find`]). Hidden are the batch's records (skipped by a `-query_loc` range too)
/// that NCBI's weak rule takes or may take (`relation::weak_match_may_hold`), as far as a report
/// writes another value for one than for the sequence ([`shown_apart`]: a table's `saccver` is
/// `AB12` for `pir||AB12` and the sequence `pir|AB12|`, a description line's title is not). Where
/// none does, either answer of NCBI's rule gives the bytes of the sequence itself. The batch's
/// scope holds the handles of its own records, so an unpacked accession of theirs surely blocks the
/// name match of a packed `pir` or `prf` accession in its tree (`pir|AB34|NAMEX` beside
/// `pir||AB12`: NCBI writes the sequence `pir|AB12|`); a tree that they leave open can be blocked by
/// another handle of the run. A walk without the run's records (BLASTX, TBLASTN) takes every hidden
/// find as shown apart.
fn hidden_find_of_the_batch(
    scopes: &crate::blastinput::query_batch::QueryScopes,
    (query, keys): (usize, &crate::seqid::relation::ReportedKeys),
    found: crate::seqid::relation::Found,
    sequence: ReportedSequence<'_>,
    hsps: &ReportedHsps<'_>,
    run: &SeenRun<'_, '_>,
) -> HiddenFind {
    use crate::seqid::relation::{asks_name_blockers, weak_match_may_hold, NameBlockers};
    if found.weak() {
        return HiddenFind::None;
    }
    let (hidden, of_hidden) = scopes.batch_of_seq_align_find(query, keys, found);
    if of_hidden == BatchOfFind::Earlier {
        return HiddenFind::None;
    }
    let (Some(other), Some(records)) = (run.other_batches, scopes.batch_records_of(query)) else {
        return HiddenFind::Query(hidden);
    };
    let believed = |item: usize| (other.record)(item).and_then(|record| record.believed);
    let reported = sequence.0.alignment_id();
    let handles = asks_name_blockers(reported).then(|| {
        crate::seqid::mask_handle::UnpackedAccessions::of(
            records
                .clone()
                .filter_map(believed)
                .flat_map(|believed| &believed.ids)
                .filter_map(crate::seqid::mask_handle::unpacked_accession),
        )
    });
    let blockers = handles.as_ref().map_or(NameBlockers::Unknown, |handles| {
        NameBlockers::Known(handles, handles.now())
    });
    let view = run.writers.map(FoundWriters::batch_view);
    let apart = |held: QueryRecordRef<'_>| {
        held.believed.is_some_and(|believed| {
            believed
                .ids
                .iter()
                .any(|id| weak_match_may_hold(reported, id, blockers))
        }) && shown_apart(held, sequence, hsps, (view.as_ref(), run))
    };
    if records
        .clone()
        .any(|item| (other.record)(item).is_some_and(apart))
    {
        HiddenFind::Query(hidden)
    } else {
        HiddenFind::AsItself
    }
}

/// A reported database sequence as [`shown_apart`] compares a query with it: its record, its
/// ordinal id and the cell of its letters (`OtherBatches::letters`), read once for the pair.
type ReportedSequence<'a> = (
    &'a ParsedSubject,
    u32,
    &'a std::cell::OnceCell<Option<Vec<u8>>>,
);

/// Whether the reports `writers` (`None`: not known) of the walk `run` write another value for the
/// query record `held`, which a scope of NCBI's finds for the reported sequence `sequence`, than
/// for the sequence itself (`FoundWriters::held_effect`, the letters compared over the pair's HSPs
/// `hsps`), or the round's next or saved PSSM reads other letters
/// (`FoundWriters::search_reads`): the comparison of a query of the batch that an earlier batch's
/// query hides ([`hidden_find_of_the_batch`]) with the sequence, where NCBI's weak rule may take
/// that query or not. Apart too where NCBI's scope may get no Bioseq of the sequence for its id
/// (`ParsedSubject::empty_handle`): the reports then write `Unknown` for it, not its record. Not
/// asked of the earlier batch's query itself, which `check` always takes apart beside outfmt 5.
fn shown_apart(
    held: QueryRecordRef<'_>,
    (subject, ordinal, letters): ReportedSequence<'_>,
    hsps: &ReportedHsps<'_>,
    (writers, run): (Option<&FoundWriters<'_>>, &SeenRun<'_, '_>),
) -> bool {
    let (Some(writers), Some(other), Some(believed)) = (writers, run.other_batches, held.believed)
    else {
        return true;
    };
    if subject.empty_handle() {
        return true;
    }
    let compared = std::cell::OnceCell::new();
    let compared = || {
        *compared.get_or_init(|| {
            let letters = letters.get_or_init(|| (other.letters)(ordinal));
            compare_found_letters(
                held.letters,
                held.length,
                letters.as_deref(),
                &(hsps.ranges)(),
            )
        })
    };
    if writers.search_reads.effect().is_some() && !compared().aligned {
        return true;
    }
    held.bioseq_record(believed).is_none_or(|record| {
        writers
            .held_effect(
                (subject, &record),
                (run.protein, run.taxdb, hsps.minus, false),
                false,
                &compared,
            )
            .is_some()
    })
}

/// Whether `check` refuses a find of an earlier batch's query (`of_earlier`, asked only then; of
/// several queries, whether the scope is the run's beside formats of one batch, which may not
/// hold them) for a database sequence (`named`) in the reports `run.writers`: where one of them
/// keeps the scope of one batch (`FoundWriters::span_of`), which does not hold that query, while
/// the call's scope is the run's for its outfmt 5 (line RG item X7-2h, lead answer L17), and those
/// reports (`FoundWriters::batch_view`) show the find apart from the sequence itself (`apart`,
/// asked last: the per-writer predicate of the find's kind; lead answer L18). A `-subject`
/// record's scope is the run's in every format.
fn earlier_batch(
    named: Named<'_>,
    run: &SeenRun<'_, '_>,
    of_earlier: impl FnOnce() -> bool,
    apart: impl FnOnce(&FoundWriters<'_>) -> bool,
) -> bool {
    matches!(named, Named::Database(_))
        && run.writers.is_some_and(|writers| {
            writers.keeps_batch_scope() && of_earlier() && apart(&writers.batch_view())
        })
}

/// What NCBI does that LOSAT does not for the reported database sequence `subject`, which the
/// scope of the reporting query finds as a query, where the run `run` loads it
/// (`SeenRun::loads_found`: the walks of BLASTX and RPSTBLASTN and the prefetch of TBLASTN, line
/// RG item X7-3 PR-D), of which NCBI loads nothing: the taxonomy database's texts of a load of a
/// sequence with a taxid (`SeenRun::load_texts`), or the warning of a UTF8String header. The one
/// rule of both kinds of finds in `check`: `None` where the run does not load it or its load
/// writes nothing.
pub(crate) fn found_load_effect(
    run: &SeenRun<'_, '_>,
    subject: &ParsedSubject,
) -> Option<&'static str> {
    load_effect(run, subject).filter(|_| run.loads_found)
}

/// What a load of the database sequence `subject` posts in the run `run`, in the words of
/// [`found_load_effect`]; `None` where it posts nothing.
fn load_effect(run: &SeenRun<'_, '_>, subject: &ParsedSubject) -> Option<&'static str> {
    if run.load_texts && subject.first_source_taxid().is_some() {
        return Some(LOAD_EFFECT);
    }
    subject
        .scope_utf8_read()
        .is_some()
        .then_some("loads nothing of it where LOSAT posts the warning of its header")
}

// NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:513
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2295-2314
// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdb.cpp:903-916
// NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:2160-2173
// NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_tree.cpp:1494-1507
// NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:230-330
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:586-594
/// The other side of a database sequence with the id of a query (module docs): the XML2 and JSON
/// reports (outfmt 13 to 16) of psiblast's and deltablast's FASTA queries against a database are
/// made after NCBI's loop has dropped each query from its scope
/// (`blast_xml2::Xml2Run::query_dropped`), with the queries of the batch whose result makes the
/// report in it (`scope`; `None` where the epilog makes it). A lookup of the query's Seq-id
/// (`query_id`, the Seq-id of its Seq-loc: the generated `lcl|Query_N` or the best of the ids that
/// `-parse_deflines` read) finds a query of that scope by it or weakly (`QueryFinds::found` of
/// `ReportedKeys::of`: own keys and `weak_keys`, as NCBI's `GetMatchingHandles` with
/// `eAllowWeakMatch`),
/// else reaches the BLAST database data loaders (`databases`, in the scope's order), each of which
/// serves the database sequence that its database's lookup gives where `x_GetOid` keeps it and
/// the Bioseq it builds holds the id (`ScopeDatabase::serves`, the rule of the domain loader's
/// answers for reported sequences, `ListedTitles::domain_shown`), and else leaves the id to the
/// next loader: deltablast's `-show_domain_hits` puts the domain database's loader ahead of
/// `-db`'s (probes `x.q2.nd0.15` and `x.qpd.16` of the second review of line PS item PS15b-6;
/// review 35 of line RG item X7-2c: the query `gb|AB000001|` is no find of a database whose
/// `lcl|AB000001` its lookup gives, cells `gbq.pd.f15` and `gbq.ps.pd.f15`, and the query
/// `lcl|AB000001` is `-db`'s find where the domain database's lookup gives its
/// `gb|AB000001.1|`, cell `ab.pd.f15`). NCBI's report shows the found sequence's id, title and
/// letters for the query, and the report of the query before shows its hit with that id as this
/// query (NCBI BLAST+
/// 2.17.0, probes `x.ps.qid`, `x.ps.q2n`, `x.pd.nohitE` of line PS item PS15b-4; a query of a
/// later batch with the id: `C.dup.it1.15` and `C2.gap.it1.15` of the review of item PS15b-6; a
/// weak match in a later batch such as `gb|AB000001|` finding `gb|AB000001.1|` or
/// `ref|AB000001.1|`, or `sp||NAMEC_HUMAN` <-> `sp|P01003.1|NAMEC_HUMAN`: probes of PR #1875 R2).
/// LOSAT refuses a query that the scope finds (`Err` with the refusal). The database sequence that
/// a loader serves is the query's Bioseq in its report (`DroppedFind`): LOSAT gives it
/// (`Ok(Some(DroppedLoad::Find))`: the index of its database in `databases` and its OID), the
/// first OID of the lookup that `x_GetOid` keeps (`common::database::loader_oid`; where several
/// sequences hold the id, NCBI's lookup tries no other: cells `s1.lcl.f15` and `s2.gb.f15` of
/// review 36 of line RG item X7-2c, m1); a query that no loader serves is `Ok(None)`. Where
/// `x_GetOid` keeps the lookup's sequence but none of its definition lines holds the id or its
/// local form, the load throws (`Served::Throws`: `GetBioseqNoData`'s `oid headers do not contain
/// target gi/seq_id`), which neither the object manager nor the loader catches: the walk of the
/// loaders ends there, and the report's `catch` writes the query by its Seq-loc id, as for a
/// query that no loader serves (`Ok(Some(DroppedLoad::Throws))`, with the database's index and
/// the OID; probes `o3.*` and `dl.*` of line PS item PS-FQB-O3, NCBI BLAST+ 2.17.0: the query
/// `pdb|1AB1|A` with `-parse_deflines` against `pdbdual`, whose sequence `dual` the lookup gives
/// for that id, by psiblast and deltablast in rounds 1 to 3 and outfmt 13 to 16; in a run of two
/// batches `two.ps.pz.*`, `two.ps.zp.*` and `two.dl.zp.*`). The `Hit` of that sequence in the
/// query's report is the catch's too (`DroppedReport::hit`), in a run of one batch or several.
/// No query is refused for such a load: where the prefetch of a batch without the query loads
/// that sequence, NCBI's run stops there with its database error, which the run's prefetch
/// writes (`common::database::batch_prefetch`; probes `two.ps.pn.*` and `two.ps.np.*`
/// of PS-FQB-O3). `x_GetOid` answers first the
/// ids that the loader's loads registered: where the query's batch loads another sequence of
/// `-db` that holds the id, NCBI shows that one, which the run refuses at the end of the batch
/// (`DroppedQueries::refuse_batch_loads`, review 37 of X7-2c, F1; with the loads of every call of
/// the batch, deltablast's one call for each query: F1d, and review 38 of X7-2c, A1). The domain
/// database of `-show_domain_hits` is refused likewise at the end of the batch where a sequence
/// of it that the run's domain loader loads holds the id (`Unsure::DomainLoaded`, from the
/// answer's [`DomainAsk`]; cells `g2a.dl.f15` and `g2b.dl.f15` of review 37 of X7-2c, F1d), and
/// `-db` there where another of its sequences holds the id (`ScopeDatabase::other_holder`,
/// `Unsure::DomainReports`: LOSAT records none of `-db`'s loads that the domain reports make). With
/// several searched batches (`batches`), LOSAT also refuses a query whose id another sequence of a database holds, or holds
/// as an id the search takes as the same (one that differs from it in letter case alone, or the same accession under
/// GenBank, EMBL or DDBJ), that the loader does not give for it
/// (`ScopeDatabase::other_holder`): NCBI's scope can take the two ids for one once another
/// batch's prefetch has loaded that sequence, and its report then shows that sequence for the
/// query (probes `qc_then_other.f15` and `unrel_then_other.f15` of line RG item X7-2c, round
/// fixF12, NCBI BLAST+ 2.17.0: the query `lcl|myprot` of a run of two psiblast queries shown as
/// the database's `lcl|MyProt`, whether or not its own report holds that sequence); where no
/// other batch has loaded it, NCBI writes the report as in one batch (row
/// `db.x72c.ps.q2_mut_then_c.f15`, review 30 E2-1), and the refusal is an over-refusal (item
/// X7-2g). In a run of one batch the report shows the query by its Seq-loc id, and the `Hit` of
/// such a sequence is the catch's (`DroppedReport::hit`).
///
/// Where the list puts version 5 databases with and without the accession table side by side,
/// NCBI's lookup of a text id throws (`DB contains no accession info.`) and the report's `catch`
/// writes the query by its Seq-loc id, as for a query that the lookup does not find (probes
/// `m.a.nohit`, `m.c.nohit` and the `d.mh` cases of line PS item PS15b-4, whose prefetch stops
/// the run first, line DBID's `common::database::batch_prefetch`), but the data loader gives a
/// sequence that the run has loaded for any id that it holds (`common::database` at
/// `stop_lookup_unsure`). So such a query is `Ok` where no sequence of the databases with the
/// table holds its id (`ScopeDatabase::indexed`, the lookup in those files,
/// `SeqidLookup::in_indexed_files`), and refused where one does. LOSAT also refuses a query whose
/// lookup fails otherwise, or whose database's lookup files do not open (`lookup` `None`). Where
/// the domain database's lookup throws (a domain database of one volume without the accession
/// table) and its files with the table do not hold the id, LOSAT asks `-db` next and refuses a
/// query that `-db` holds: an over-refusal, as NCBI's lookup stops at that throw (the object
/// manager catches only `CBlobStateException` there, scope_impl.cpp:2160-2173, the BLAST database
/// loader catches nothing, bdbloader.cpp:230-330) and the formatter's catch writes the query as
/// one not found (blastxml2_format.cpp:586-594); no row reaches that state. LOSAT also refuses a
/// query whose lookup reads a header that holds a UTF8String while the run has not posted NCBI's
/// warning of it (`Unsure::Utf8`: the version check of the lookup itself, or the read of the
/// sequence that it gives): the loader's read of that header posts it, whether it keeps the
/// sequence or not. The callers ask for every searched FASTA query of a run
/// that writes those reports (`blast_xml2::queries_dropped`) before its search, so a warning that
/// NCBI posts during the search makes that refusal an over-refusal. With the answer, what
/// deltablast's domain loader of `-show_domain_hits` answered for the id in a run of one query
/// batch (`LoaderLoads::Domain`; `None` in other runs), which the run checks at the end of the
/// batch against that loader's loads ([`DomainAsk`]).
pub(crate) fn found_dropped_query(
    query_id: &crate::seqid::ParsedSeqId,
    scope: Option<crate::seqid::relation::QueryFinds<'_>>,
    databases: &[ScopeDatabase<'_, '_>],
    batches: usize,
    program: &str,
) -> anyhow::Result<(Option<DroppedLoad>, Option<DomainAsk>)> {
    let mut id = Vec::new();
    crate::seqid::label::fasta(query_id, &mut id);
    let id = String::from_utf8_lossy(&id);
    // NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_tree.cpp:1494-1507
    // Own keys and weak keys (`ReportedKeys::of`), as NCBI's scope matches the dropped query's
    // Seq-id against the batch in scope (`GetMatchingHandles` with `eAllowWeakMatch`, e.g. an
    // unversioned accession finding a versioned one or a Swiss-Prot name matching an accession
    // with that name).
    let keys = crate::seqid::relation::ReportedKeys::of(query_id, None);
    if scope.is_some_and(|scope| scope.found(&keys).is_some()) {
        anyhow::bail!(
            "the query {id} has a Seq-id that NCBI BLAST+'s scope matches with a query read in a \
             later batch: NCBI BLAST+ makes the XML2 and JSON reports (outfmt 13 to 16) of \
             psiblast's and deltablast's FASTA queries against a database after it drops the \
             query from its scope, with that batch's queries in it, and shows the later query for \
             this one; this is not supported by LOSAT's {program}"
        );
    }
    let mut domain = None;
    for (index, database) in databases.iter().enumerate() {
        let loads = LoaderLoads::of(index, databases.len(), batches);
        let (served, loaded) = database.serves_loading(query_id, loads)?;
        if loads == LoaderLoads::Domain {
            domain = Some(DomainAsk {
                given: served.given(),
                loaded,
            });
        }
        match served {
            Served::Nothing => continue,
            Served::Kept(oid) => return Ok((Some(DroppedLoad::Find(index, oid)), domain)),
            Served::Throws(oid) => return Ok((Some(DroppedLoad::Throws(index, oid)), domain)),
            Served::Unsure(unsure) => {
                return Err(database.unsure_refusal(AskedId::Query(&id), unsure, batches, program));
            }
        }
    }
    Ok((None, domain))
}

/// What deltablast's domain loader of `-show_domain_hits` answers NCBI's scope for a Seq-id in a
/// run of one query batch (`LoaderLoads::Domain`), before the search for a dropped query
/// ([`found_dropped_query`]) or for a domain database sequence that a dropped query's report
/// shows (`DroppedReport::hit_asking`): the domain loader's loads, which the search makes, may
/// answer it otherwise, so the run checks it at the end of the batch against them
/// (`DroppedQueries::refuse_batch_loads`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct DomainAsk {
    /// The sequence that the loader gives for the id ([`Served::given`]).
    given: Option<u32>,
    /// The sequence whose load registers its ids at the ask ([`ScopeDatabase::serves_loading`]).
    loaded: Option<u32>,
}

impl DomainAsk {
    /// The sequence that the loader's `x_GetOid` gives for the id at the ask, whether the scope
    /// takes its Bioseq or not and whether its load throws or not: a load of that sequence by
    /// another id registers nothing that answers the id otherwise
    /// (`DroppedQueries::refuse_batch_loads`).
    fn asked_oid(self) -> Option<u32> {
        self.given.or(self.loaded)
    }
}

/// The domain loader's answer for the Seq-align id of a domain database sequence that a dropped
/// query's report shows past that loader ([`DroppedReport::hit_asking`]), with that id.
pub(crate) type HitAsk = (crate::seqid::ParsedSeqId, DomainAsk);

// NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:2160-2173
// NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/cached_sequence.cpp:58
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:579-597
/// What NCBI's scope gives a dropped query for its Seq-id where a database's data loader answers
/// it ([`found_dropped_query`]): each with the index of that database among the scope's databases
/// and the OID of the sequence that the loader gives.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum DroppedLoad {
    /// The Bioseq of the sequence ([`Served::Kept`]), which the report shows for the query
    /// ([`DroppedFind`]).
    Find(usize, u32),
    /// The sequence's load throws ([`Served::Throws`]), which ends the scope's walk of its
    /// loaders: the report's `catch` writes the query by its Seq-loc id, as for a query that no
    /// loader serves, and the `Hit` of a sequence with the query's Seq-id the catch's
    /// (`DroppedHit::Caught`).
    Throws(usize, u32),
}

// NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_tree.hpp:767
// NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_tree.cpp:1064-1112
/// The database sequences that hold `query_id` or an id that differs from it in letter case alone
/// (`case_folded_oids`, `case_variant_oids`), which NCBI's scope can take for one Seq-id
/// (`ScopeDatabase::other_holder`, `found_dropped_query`).
fn case_holders(
    lookup: &crate::seqdb::lookup::SeqidLookup<'_>,
    query_id: &crate::seqid::ParsedSeqId,
) -> Result<Vec<u32>, crate::seqdb::SeqDbError> {
    let mut oids = lookup.case_folded_oids(query_id)?;
    oids.extend(lookup.case_variant_oids(query_id)?);
    Ok(oids)
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:129-153
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:268-310
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:579-597
// NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnvec.cpp:279-297
// NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/cached_sequence.cpp:58
/// The database sequence that NCBI's scope gives a dropped query in its XML2 and JSON report
/// (`found_dropped_query`): the Bioseq that the data loader makes for the query's Seq-id (the ids
/// and title of the first definition line that holds it, `DeflineSet::bioseq_defline`). The
/// report's `Search` shows its id (`GetSeqIdString`, `seqid::label::seq_id_string`) and generated
/// title with the query's own length, and each `Hsp` reads its letters at the query's positions,
/// a gap past its end (`CAlnVec::GetWholeAlnSeqString`), and counts identities, positives and
/// the midline on those rows (probes `m.*`, `p0.*` and `x.*` of line RG item X7-2c, NCBI BLAST+
/// 2.17.0).
#[derive(Debug)]
pub(crate) struct DroppedFind {
    /// `Search_query-id`.
    pub(crate) id: Vec<u8>,
    /// `Search_query-title` (none where empty).
    pub(crate) title: Vec<u8>,
    /// The sequence's letters (iupacaa).
    letters: Vec<u8>,
}

impl DroppedFind {
    // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1306-1360
    // NCBI reference (598d8ae6): c++/src/objmgr/util/create_defline.cpp:1004-1011
    /// The Bioseq of the sequence `oid` (the lookup's OID) of the protein database `database`
    /// for the Seq-id `query_id`, which its data loader keeps and builds ([`Served::Kept`]): the
    /// definition line that holds the handle's Seq-id (`db_subject::loader_seq_id`), of the lines
    /// that the loader builds the Bioseq of (`common::database::bioseq_lines`: also an ordinal
    /// header's, which NCBI shows for a query `gnl|BL_ORD_ID|n` as `BL_ORD_ID:n` with the
    /// sequence's title, probe `o1.15` of slice M5 of line RG item X7-2c; such a query id is
    /// refused where it is read, `believed::refused_id`). A sequence without such a line is no
    /// find: its load throws ([`Served::Throws`]), and a read of it is LOSAT's internal error.
    /// Refused: a title that NCBI makes of the
    /// taxonomy database's name of its source (`defline::bioseq_title_from_source`), a title
    /// whose generation fails or reads past its end, and a letter outside NCBIstdaa; the refusal
    /// names the sequence with the database's words (`ScopeDatabase::sequence`).
    pub(crate) fn read(
        database: &ScopeDatabase<'_, '_>,
        oid: u32,
        query_id: &crate::seqid::ParsedSeqId,
        program: &str,
    ) -> anyhow::Result<Self> {
        let mut label = Vec::new();
        crate::seqid::label::fasta(query_id, &mut label);
        let label = String::from_utf8_lossy(&label);
        let sequence = database.sequence;
        let refused = |what: &str| {
            anyhow::anyhow!(
                "the query {label} has the Seq-id of the {sequence} {oid}, {what}: NCBI BLAST+ \
                 shows that sequence for the query in the XML2 and JSON reports (outfmt 13 to \
                 16) of psiblast's and deltablast's FASTA queries against a database; this is not \
                 supported by LOSAT's {program}"
            )
        };
        let seqdb = database.seqdb;
        let ordinal = seqdb.ordinal_of(oid);
        let set = crate::algorithm::common::database::bioseq_lines(seqdb, ordinal)?;
        let loader_id = crate::report::db_subject::loader_seq_id(query_id);
        // `ScopeDatabase::serves` answers `Served::Kept` only where this line exists
        // (`common::database::kept_bioseq` of the same lines and Seq-id), else `Served::Throws`:
        // a read of a sequence without it is a caller's error, not an answer of NCBI's.
        let line = set.bioseq_defline(&loader_id).ok_or_else(|| {
            anyhow::anyhow!(
                "LOSAT internal error: the query {label} was read as the {sequence} {oid}, none \
                 of whose definition lines holds its Seq-id"
            )
        })?;
        let defline = &set.deflines[line];
        let mut id = Vec::new();
        crate::seqid::label::seq_id_string(&defline.ids, &mut id);
        let stored = defline.title.as_deref().unwrap_or_default();
        let mut facts = crate::report::defline::bioseq_facts(&defline.ids);
        facts.has_source = set.first_source_taxid(Some(&*loader_id)).is_some();
        if facts.has_source
            && crate::report::defline::bioseq_title_from_source(stored, || facts.clone())
        {
            return Err(refused(
                "whose title NCBI BLAST+ makes from the taxonomy database's name of its source",
            ));
        }
        let title =
            match crate::report::defline::generate_bioseq_defline(stored, true, false, &facts) {
                Ok(defline) if !defline.reads_past_end => defline.text,
                _ => return Err(refused("whose title NCBI BLAST+ cannot generate")),
            };
        let letters = seqdb
            .read_sequence(ordinal)?
            .protein(0)
            .iter()
            .map(|&code| {
                crate::algorithm::pssm_search::in_pssm::NCBISTDAA_TO_AMINOACID
                    .get(usize::from(code))
                    .copied()
            })
            .collect::<Option<Vec<u8>>>()
            .ok_or_else(|| refused("with a letter outside NCBIstdaa"))?;
        Ok(DroppedFind { id, title, letters })
    }

    /// The row of an `Hsp` of the query whose row is `row` (a FASTA query's: `-` only for its
    /// gaps) and whose first residue is at the query position `first` (0-based), as NCBI shows it
    /// with this sequence's letters (`out`): each residue the letter at its position, `-` past the
    /// sequence's end.
    pub(crate) fn row(&self, row: &[u8], first: usize, out: &mut Vec<u8>) {
        out.clear();
        let mut letters = self.letters.iter().skip(first);
        out.extend(row.iter().map(|&letter| match letter {
            b'-' => b'-',
            _ => letters.next().copied().unwrap_or(b'-'),
        }));
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:411-416
/// A query whose XML2 and JSON report NCBI makes after it dropped the query from its scope
/// (`found_dropped_query`), as the run checked it before its search: the database sequence that
/// the scope gives for its Seq-id (`find`), the own key of that Seq-id (the Seq-loc's,
/// `defline_set::scope_keys`), by which the scope's handle of the id ties a reported sequence to
/// the dropped query (`hit`), and the Seq-id with `-db`'s answer for it, which the run checks at
/// the end of the query's batch against the sequences that the batch loads
/// (`DroppedQueries::refuse_batch_loads`).
#[derive(Debug)]
pub(crate) struct DroppedQuery {
    /// The database sequence that the report shows for the query, if any.
    pub(crate) find: Option<DroppedFind>,
    /// The own key of the query's Seq-loc id (at most one, `defline_set::scope_keys_with`).
    own: Option<u64>,
    /// The query's Seq-loc id.
    id: crate::seqid::ParsedSeqId,
    /// What `-db`'s data loader served for the id before the search (`found_dropped_query`):
    /// `Some(Some(oid))` the sequence that the scope takes, `Some(None)` none; `None` where
    /// deltablast's domain database served the query, so that NCBI's scope asks `-db` nothing.
    database: Option<Option<u32>>,
    /// What deltablast's domain loader of `-show_domain_hits` answered for the id before the
    /// search in a run of one query batch ([`found_dropped_query`]), which the run checks at the
    /// end of the batch against that loader's loads (`DroppedQueries::refuse_batch_loads`);
    /// `None` in other runs.
    domain: Option<DomainAsk>,
}

/// What the report of a dropped query shows for a reported sequence (`DroppedReport::hit`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum DroppedHit {
    /// The database's names and length of the sequence (`SubjectNameCache::hit` of no query).
    Database,
    /// The names that the `catch` of the `Hit` writes where its scope's handle or
    /// `GenerateDefline` threw (`Hit` of its Seq-align id alone;
    /// `blast_xml::SubjectNames::of_caught_load`), with the length that `sequence::GetLength`
    /// reads by that id from the first of the scope's data loaders whose lookup gives a sequence
    /// for it: the domain database's of deltablast's `-show_domain_hits`, whose loader the scope
    /// asks before `-db`'s (`ScopeDatabase::sequence_length`; rows `db.fqb.o3.dl.doms.it1.15`
    /// and `.16`), else `-db`'s (the sequence's own, or that of the sequence that the database's
    /// lookup of the id gives where its Bioseq's build throws or whose Bioseq the scope does not
    /// get for the id, `ParsedSubject::given_length`):
    /// the scope no longer holds the query's Bioseq for the id, or the load of the id throws
    /// (`DroppedLoad::Throws`, or the domain loader's `Served::Throws`; `DroppedReport::hit`).
    Caught,
    /// Refused: the scope of the query's batch found a query for the sequence's Seq-align id when
    /// the call loaded it, and the domain database's data loader (`DroppedReport::domain`) may
    /// serve a sequence for the id (`ScopeDatabase::serves_loading`: `Served::Kept`,
    /// `Unsure::OtherBatch` in a run of several batches, `Unsure::Unindexed`; in a run of one
    /// batch the run checks the domain loader's loads at its end,
    /// `DroppedQueries::refuse_batch_loads`), which NCBI's scope shows in its place once it has
    /// dropped the query,
    /// or LOSAT cannot tell whether it does (`Unsure::LookupFails`, a header read that fails).
    Domain,
    /// Refused: as `Domain`, but the domain database's lookup of the Seq-align id reads a header
    /// that holds a UTF8String while the run has not posted NCBI's warning of it (`Unsure::Utf8`):
    /// the domain loader's read of that header posts it. The OID of that sequence; `None` for a
    /// record of the lookup's version check that no OID of the database names.
    DomainUtf8(Option<u32>),
}

impl DroppedHit {
    /// LOSAT's refusal of the reported sequence of OID `oid` for this answer, `Ok` for the
    /// answers that the report writes.
    pub(crate) fn refuse(
        self,
        oid: impl Fn() -> crate::seqdb::Oid,
        program: &str,
    ) -> anyhow::Result<()> {
        match self {
            DroppedHit::Database | DroppedHit::Caught => Ok(()),
            DroppedHit::Domain => Err(crate::algorithm::common::database::parsed_refusal(
                oid(),
                "has the Seq-align id of a query of its query batch (read with -parse_deflines, or \
                 generated), for which the data loader of the domain database (-rpsdb) may serve a \
                 sequence of that database, or LOSAT cannot tell from its lookup whether it does: \
                 with -show_domain_hits, NCBI BLAST+'s scope asks that loader for the id once it \
                 has dropped the query, and shows the domain database sequence that it serves in \
                 this sequence's place in the XML2 and JSON report",
                program,
            )),
            DroppedHit::DomainUtf8(domain) => {
                let read = domain.map_or_else(
                    || "a sequence of it that no OID names".to_owned(),
                    |domain| format!("its sequence {domain}"),
                );
                Err(crate::algorithm::common::database::parsed_refusal(
                    oid(),
                    &format!(
                        "has the Seq-align id of a query of its query batch (read with \
                         -parse_deflines, or generated), for which NCBI BLAST+'s data loader of \
                         the domain database (-rpsdb) reads the header of {read}, which holds a \
                         UTF8String: with -show_domain_hits, NCBI BLAST+ makes that read once its \
                         scope has dropped the query (the XML2 and JSON report), and posts its \
                         warning of the UTF8String there unless the run has posted it before"
                    ),
                    program,
                ))
            }
        }
    }
}

impl DroppedQuery {
    /// The record of the query whose Seq-loc id is `query_id`, whose find is `find` and for whose
    /// id `-db`'s data loader served `database` ([`DroppedQuery::database`]).
    pub(crate) fn new(
        query_id: &crate::seqid::ParsedSeqId,
        find: Option<DroppedFind>,
        database: Option<Option<u32>>,
    ) -> Self {
        let mut own = None;
        crate::seqid::defline_set::scope_keys_with(query_id, |key| own = Some(key));
        DroppedQuery {
            find,
            own,
            id: query_id.clone(),
            database,
            domain: None,
        }
    }

    /// The record with what deltablast's domain loader answered for the query's id
    /// ([`DroppedQuery::domain`]).
    pub(crate) fn with_domain(mut self, domain: Option<DomainAsk>) -> Self {
        self.domain = domain;
        self
    }

    /// Whether NCBI's scope asks `-db`'s data loader for the query's Seq-id
    /// ([`DroppedQuery::database`]), so that the run checks it against its batch's loads
    /// (`DroppedQueries::refuse_batch_loads`).
    pub(crate) fn asks_database(&self) -> bool {
        self.database.is_some()
    }
}

// NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:252-256
// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2376-2394
/// NCBI's scope where it makes the XML2 and JSON report of a query that it dropped from the
/// scope (`found_dropped_query`), as it decides what the report shows for each reported sequence
/// (`hit`): the run's record of the query and deltablast's domain database. The call's prefetch
/// asks with both and refuses what the report cannot show (`ListedTitles::refuse_dropped_hits`);
/// the writer, after it, asks with the record alone (`SubjectNameCache::held`). A reported
/// sequence whose Seq-align id the scope there finds as a query of the batch whose result makes
/// the report is that query's record, which the held report's walk makes
/// (`blastp::held_report::MadeRecord::of_found`, where the scope that makes the report finds it).
#[derive(Clone, Copy, Default)]
pub(crate) struct DroppedReport<'a> {
    /// The query's record, where the run checked it (`DroppedQueries::of`).
    pub(crate) query: Option<&'a DroppedQuery>,
    /// deltablast's `-show_domain_hits` where `-rpsdb` is not `-db`: the domain database, which
    /// NCBI's scope asks before `-db` (`deltablast_app.cpp:252-256`), for the reports of `-db`'s
    /// sequences that the scope of the query's batch found as a query when the call loaded them
    /// (`ListedTitles::refuse_dropped_hits`; the domain loader's answers for the others are the
    /// call's domain records, `ListedTitles::domain_shown`, which every report writes).
    pub(crate) domain: Option<ReportDomain<'a>>,
}

/// deltablast's domain database of a dropped query's report ([`DroppedReport::domain`]), with
/// whether the run searches several query batches: the domain loader's loads that LOSAT does not
/// know before the search are then the other batches' too (`LoaderLoads::OtherBatches`), else the
/// run's domain sections' and reports' (`LoaderLoads::Domain`), against which the run checks the
/// report's asks at the end of the batch ([`DomainAsk`], `DroppedQueries::note_hit_asks`).
#[derive(Clone, Copy)]
pub(crate) struct ReportDomain<'a> {
    /// The domain database.
    pub(crate) database: &'a ScopeDatabase<'a, 'a>,
    /// Whether the run searches several query batches (not `DroppedQueries::one_batch`).
    pub(crate) several_batches: bool,
}

impl ReportDomain<'_> {
    /// The domain loader's loads that LOSAT does not know before the search.
    fn loads(self) -> LoaderLoads {
        if self.several_batches {
            LoaderLoads::OtherBatches
        } else {
            LoaderLoads::Domain
        }
    }
}

impl DroppedReport<'_> {
    /// This report for a reported sequence that the scope of the query's batch found as a query
    /// when the call loaded it or not (`found`: `ListedTitles::queries_finding` of the query,
    /// `Some(true)` where it did), as `ListedTitles::refuse_dropped_hits` asks `hit`: the domain
    /// database is asked only for a sequence found so (the query's Bioseq that the call's records
    /// hold, which the drop takes from the scope); for the others the domain loader's answers are
    /// the call's domain records (`ListedTitles::domain_shown`), and the report is asked without
    /// it. `found` is not asked without a domain database.
    pub(crate) fn narrowed(self, found: impl FnOnce() -> Option<bool>) -> Self {
        if self.domain.is_some() && found() == Some(true) {
            self
        } else {
            DroppedReport {
                domain: None,
                ..self
            }
        }
    }

    // NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_tree.hpp:767
    // NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_tree.cpp:1954-1962
    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blastxml2_format.cpp:411-416
    // NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:2945-2961
    /// What the report shows for the reported sequence `subject`, where no query of the batch
    /// whose result makes the report has the sequence's Seq-align id (one that does, by an own or
    /// a weak key, or as its generated id `lcl|Query_N`, shows that later query's Bioseq: probes
    /// `other_then_qc.f15`, `other_then_unrel.f15` and `other_then_exact.f15` of line RG item
    /// X7-2c, round fixF12, NCBI BLAST+ 2.17.0, the `Hit` of `lcl|MyProt` is the second query,
    /// `"title": "q second"`; without `-parse_deflines`, review 30 of X7-2c, C1,
    /// `ga.ps.serp_lig.f15`, the `Hit` of the database's `lcl|Query_2` is the second query,
    /// `"title": "second q two"`, its `len` the query's; the held report's walk makes that record,
    /// `blastp::held_report::MadeRecord::of_found`, which takes this answer's place):
    /// - [`DroppedHit::Domain`] where the domain database's data loader may serve a sequence for
    ///   the Seq-align id, or LOSAT cannot tell whether it does (`ScopeDatabase::serves_loading`
    ///   with `LoaderLoads::Domain`, other than `Served::Nothing`, `Served::Throws` of a sequence that
    ///   the query's catch shows (below) and `Unsure::Utf8`; `x_GetOid`'s rule
    ///   is `ListedTitles::domain_shown`'s, `common::database::loader_oid`; asked only for a
    ///   sequence that the scope of the query's batch found as a query,
    ///   `ListedTitles::refuse_dropped_hits`): NCBI shows the domain database's sequence once
    ///   the query has left its scope (review 29 of
    ///   X7-2c, A3 F2 and F3: deltablast `-show_domain_hits`, the `Hit` of `-db`'s `lcl|Query_1`,
    ///   the generated id of the query, is the domain sequence), which the call's records do not
    ///   hold: they hold the query's Bioseq that the reports made before the drop show. The
    ///   domain loader's answers for the other sequences are the call's domain records (line DBID
    ///   item dlz, `ListedTitles::domain_shown`), the same in this report as in every other one
    ///   (probes `pz.f15`, `dlb_b_show.pd.f15` of round r35 of X7-2c). Where the domain loader
    ///   serves nothing for the id (`lcl|AB000001` where the domain database's lookup gives its
    ///   `gb|AB000001.1|`, cell `ab2.pd.f15` of review 35 of X7-2c), the scope asks `-db`'s.
    ///   [`DroppedHit::DomainUtf8`] where the loader's lookup reads a header that posts NCBI's
    ///   warning of a UTF8String (`Unsure::Utf8`), whether it serves a sequence or not.
    /// - The catch's names ([`DroppedHit::Caught`]) where no lookup found the query (`find` none)
    ///   and the sequence's Seq-align id has an own key of the query's Seq-loc id (an id that
    ///   differs from it in letter case alone, `lcl|MyProt` for the query `lcl|myprot`: the
    ///   scope's handle of the id is the query's, which it no longer holds, so `GenerateDefline`
    ///   throws; probes `qc_case.f13`-`f16`, `qc_case_mut.f15` and `qc_case_long.f15` of round
    ///   fixF12: the `Hit`'s one `HitDescr` is that id, its `len` the sequence's). In a run of
    ///   several batches NCBI's scope finds such a sequence for the query instead, which
    ///   `found_dropped_query` refuses. So too where the load of the query's own Seq-id throws
    ///   (`DroppedLoad::Throws`, `find` none), in a run of one batch or several: the scope asks
    ///   the loader again for the sequence's id, whose load throws as well (probes `o3.*` of line
    ///   PS item PS-FQB-O3; with two batches `two.ps.pz.*`, `two.ps.zp.*`, `two.dl.zp.*`, NCBI
    ///   BLAST+ 2.17.0: the `Hit` of `dual`, Seq-align id `pdb|1AB1|A`, for the query
    ///   `pdb|1AB1|A`; against `pdbdualx`, the `Hit` of X, whose Seq-align id `pdb|1AB1|A` the
    ///   lookup gives `dual` for, for the query `pdb|1AB1|A` of X's letters, has `len` 220, the
    ///   length of `dual`, row `db.fqb.o3.ps.qx.it1.15`). So too where the domain loader's load of
    ///   the Seq-align id throws
    ///   (`Served::Throws` with `LoaderLoads::Domain`): the scope asks that loader first, the throw
    ///   ends its walk of the loaders, and the `Hit`'s `catch` writes the sequence, with the
    ///   length that the domain loader gives for the id where its lookup gives a sequence
    ///   (`ScopeDatabase::sequence_length`, `SubjectNameCache::make_dropped`; rows
    ///   `db.fqb.o3.dl.dom.it1.15` and `db.fqb.o3.dl.doms.it1.15`, NCBI BLAST+ 2.17.0: deltablast
    ///   `-show_domain_hits` with a domain database of `pdbdual`'s sequences, the same `Hit` of
    ///   `dual`, whose `len` is that of the domain database's `dual`: 220 with `pdbdualdom`, 200
    ///   with `pdbdualdoms`, where `-db`'s is 220). The report's writer makes the catch's
    ///   names by the query's own catch alone (`SubjectNameCache::caught`). Where that catch does
    ///   not hold (a Seq-align id that is the query's by a weak key alone, a query with a find,
    ///   or another query's report: probe `dl.dom.it0.np.15` of the review of PS-FQB-O3, NCBI
    ///   BLAST+ 2.17.0, deltablast `-num_iterations 0` of `qn0` then `pdb|1AB1|A`, whose report of
    ///   `qn0` made after the queries left the scope writes the `Hit` of `dual` as the catch,
    ///   `len` 220) but `-db`'s own load of the id throws alike
    ///   (`ParsedSubject::bioseq_load_throws`: the same exception of the same build), the
    ///   sequence's own catch writes the same `Hit` ([`DroppedHit::Database`]: `HitNames::of`,
    ///   `SubjectNames::of_thrown`, with the domain loader's length first); else such a sequence
    ///   is refused ([`DroppedHit::Domain`]).
    /// - Else the database's ([`DroppedHit::Database`]).
    pub(crate) fn hit(&self, subject: &ParsedSubject) -> DroppedHit {
        self.hit_asking(subject).0
    }

    /// [`Self::hit`], with the domain loader's answer for the sequence's Seq-align id where the
    /// report shows the sequence past the domain loader in a run of one query batch (its ask
    /// serves nothing, or a sequence whose load throws and whose catch the report writes): the
    /// domain loader's loads may answer the id otherwise, so the run checks it at the end of the
    /// batch ([`DomainAsk`]).
    pub(crate) fn hit_asking(&self, subject: &ParsedSubject) -> (DroppedHit, Option<HitAsk>) {
        let keys = subject.reported_keys();
        let caught = self.query.is_some_and(|query| {
            query.find.is_none() && query.own.is_some_and(|own| keys.own.contains(&own))
        });
        let mut ask = None;
        if let Some(domain) = self.domain {
            let loads = domain.loads();
            let Ok((served, loaded)) = domain
                .database
                .serves_loading(subject.alignment_id(), loads)
            else {
                return (DroppedHit::Domain, None);
            };
            match served {
                Served::Nothing => {}
                // The catch of the domain loader's throw: the query's catch below writes it
                // (`SubjectNameCache::caught`, which asks no domain database here), with the
                // length that the domain loader gives (`SubjectNameCache::make_dropped`).
                // Or the catch of the sequence's own load where `-db`'s load of the id throws
                // alike (`DroppedHit::Database`, whose names are that catch's).
                Served::Throws(_) if caught || subject.bioseq_load_throws() => {}
                Served::Unsure(Unsure::Utf8(record)) => {
                    let oid = domain.database.seqdb.record_oid(record);
                    return (DroppedHit::DomainUtf8(oid), None);
                }
                _ => return (DroppedHit::Domain, None),
            }
            if loads == LoaderLoads::Domain {
                let given = served.given();
                ask = Some((subject.alignment_id().clone(), DomainAsk { given, loaded }));
            }
        }
        let hit = if caught {
            DroppedHit::Caught
        } else {
            DroppedHit::Database
        };
        (hit, ask)
    }
}

/// The run's dropped queries (`DroppedQuery`) whose reports can differ from a query's that no
/// lookup finds: the queries with a find or whose own load throws (`DroppedLoad`), and in a run
/// of one searched batch the queries that it checked (at most two; in a run of several,
/// `found_dropped_query` refuses another query that a reported sequence would tie to it,
/// `DroppedReport::hit`). Each is keyed by the query's number among the
/// run's searched queries (the batches' numbers), one entry per query whatever its ids: two
/// queries can share their ids and so their local id (`FastaRecord::local_id`, `gb|AB000001.1|`
/// and `lcl|AB000001.1` both `AB000001.1` with `-parse_deflines`; review 38 of line RG item X7-2c,
/// B1). Set once where the run checks its queries before its search
/// (`blast_engine::refuse_held_xml2_reports`) and read by its XML2 and JSON reports
/// (`blastp::blast_xml`, by `BlastpXml::searched_base` and the call's query) and its calls'
/// checks (`blast_engine::refuse_dropped_hits`, by `BlastpRanges::searched_base` and the call's
/// query); a run of the resolved options shares them with its rounds. With them, whether the run
/// searches one query batch alone (`one_batch`), and the loads of the open batch's calls so far
/// (`batch_loads`). The rule of the check of their Seq-ids against `-db`'s loads after the search
/// (review 38 of line RG item X7-2c, A1 and A3): a batch's dropped queries that ask `-db` are
/// checked once, at the end of the batch, against the loads of every call of the batch (and in a
/// run of one batch the run's record of `-db`'s loads), in one walk of those sequences
/// (`refuse_batch_loads`).
#[derive(Debug, Default)]
pub(crate) struct DroppedQueries {
    /// The dropped queries by their number among the run's searched queries, and `one_batch`.
    queries: std::sync::OnceLock<(Vec<(usize, DroppedQuery)>, bool)>,
    /// The open batch's first searched query and the OIDs of `-db` that its calls have loaded so
    /// far (`refuse_batch_loads`); `None` between batches.
    batch_loads: std::sync::Mutex<Option<(usize, Vec<u32>)>>,
    /// The domain loader's answers for the Seq-align ids of the domain database sequences that the
    /// reports of the dropped queries show past that loader in a run of one query batch
    /// (`note_hit_asks`), which the run checks at the end of the batch against its loads.
    hit_asks: std::sync::Mutex<Vec<HitAsk>>,
    /// The OIDs of the domain database that deltablast's domain loader of `-show_domain_hits`
    /// loads for the calls' reports in a run of one query batch (`note_domain_loads`), which the
    /// run checks at the end of the batch (`refuse_batch_loads`).
    domain_loads: std::sync::Mutex<Vec<u32>>,
}

impl DroppedQueries {
    /// The run searches its batches again from the first one (BLASTP's `x_hand_over`): no batch is
    /// open (`batch_loads`). No NCBI counterpart.
    pub(crate) fn restart_batch_loads(&self) {
        *(self.batch_loads.lock()).unwrap_or_else(std::sync::PoisonError::into_inner) = None;
    }

    /// Sets the run's dropped queries (`queries`: each with its number among the run's searched
    /// queries), and whether the run searches one query batch alone (`one_batch`); the searches of
    /// one call (`api::run`'s, of one query set) set the same ones, and the first stays.
    pub(crate) fn set(&self, mut queries: Vec<(usize, DroppedQuery)>, one_batch: bool) {
        queries.sort_unstable_by_key(|&(query, _)| query);
        debug_assert!(
            queries.windows(2).all(|pair| pair[0].0 < pair[1].0),
            "one entry per searched query"
        );
        let _ = self.queries.set((queries, one_batch));
    }

    /// Records the domain loader's answers `asks` of a call's checks of its dropped queries'
    /// reports (`DroppedReport::hit_asking`, `blast_engine::refuse_dropped_hits`), which the run
    /// checks at the end of the batch against the domain loader's loads ([`DomainAsk`]).
    pub(crate) fn note_hit_asks(&self, asks: Vec<HitAsk>) {
        if asks.is_empty() {
            return;
        }
        self.hit_asks
            .lock()
            .expect("the dropped queries' domain asks")
            .extend(asks);
    }

    // NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:266-272
    /// Records the OIDs `loads` of the domain database that deltablast's domain loader of
    /// `-show_domain_hits` loads for a call's reports (`ListedTitles::domain_shown`, the sequences
    /// that it keeps for the reported sequences' Seq-align ids, and `ListedTitles::section_shown`,
    /// the domain sections' sequences that it reads; each load registers the sequence's ids,
    /// `RegisterIds`), in a run of one query batch whose queries are set: the run checks them at
    /// the end of the batch (`refuse_batch_loads`); a run of several batches refuses every other
    /// holder before the search (`LoaderLoads::OtherBatches`).
    pub(crate) fn note_domain_loads(&self, loads: Vec<u32>) {
        if loads.is_empty() || !self.one_batch() {
            return;
        }
        self.domain_loads
            .lock()
            .expect("the domain loader's loads")
            .extend(loads);
    }

    /// The dropped query whose number among the run's searched queries is `query`, if the run
    /// checked it.
    pub(crate) fn of(&self, query: usize) -> Option<&DroppedQuery> {
        let queries = &self.queries.get()?.0;
        let index = queries
            .binary_search_by_key(&query, |&(number, _)| number)
            .ok()?;
        Some(&queries[index].1)
    }

    /// Whether the run searches one query batch alone (`false` before the queries are set): there
    /// the check of a batch's dropped queries after the search reads the run's record of `-db`'s
    /// loads too (`refuse_batch_loads`); in a run of several, the check before the search refuses
    /// every other holder of the query's id (`LoaderLoads::OtherBatches`).
    pub(crate) fn one_batch(&self) -> bool {
        self.queries.get().is_some_and(|&(_, one_batch)| one_batch)
    }

    /// The find of the query whose number among the run's searched queries is `query`, if any.
    pub(crate) fn find(&self, query: usize) -> Option<&DroppedFind> {
        self.of(query)?.find.as_ref()
    }

    /// The dropped queries of the batch whose searched queries are `batch`, by their numbers.
    fn of_batch(&self, batch: std::ops::Range<usize>) -> &[(usize, DroppedQuery)] {
        let Some((queries, _)) = self.queries.get() else {
            return &[];
        };
        let start = queries.partition_point(|&(query, _)| query < batch.start);
        let end = queries.partition_point(|&(query, _)| query < batch.end);
        &queries[start..end.max(start)]
    }

    /// Whether a dropped query of the batch whose searched queries are `batch` asks `-db`'s loader
    /// for its Seq-id (`DroppedQuery::asks_database`): only then do the batch's calls make their
    /// loads for `refuse_batch_loads`.
    pub(crate) fn asks_database(&self, batch: std::ops::Range<usize>) -> bool {
        self.of_batch(batch)
            .iter()
            .any(|(_, query)| query.asks_database())
    }

    // NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:291
    // NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:364-368
    // NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:256-264
    // NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:513
    // NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:380-388
    /// LOSAT's refusal of a dropped query of the batch whose searched queries are `batch` where a
    /// sequence of `-db` (`database`) that the batch loads, other than the one that `-db`'s loader
    /// served for the query's Seq-id before the search, holds an id of that Seq-id's handle
    /// (`ScopeDatabase::loaded_holder`): NCBI's prefetch registers every id of the sequences it
    /// loads (`RegisterIds`), `x_GetOid` answers those ids before its lookup, and NCBI makes the
    /// query's report after the batch, so that report can show that sequence for the query.
    /// The rule: a batch's dropped queries that ask `-db` are checked once, at the end of the
    /// batch (`ends_batch`: the call that holds the batch whole, else the end of psiblast's query
    /// after its last round or of a deltablast batch after its last call), against the loads of
    /// every call of the batch (`call_loads`, OIDs, which each call of the batch hands on here,
    /// made only where such a query is) and in a run of one batch the run's record of `-db`'s
    /// loads (`record`, OIDs), in one walk of those sequences that reads each header at most
    /// once. NCBI prefetches a deltablast batch once for all its queries before their reports
    /// (cells `sd.dl.f15`, `sc.dl.f15` and `sr.dl.f15` of review 38 of line RG item X7-2c, A1,
    /// NCBI BLAST+ 2.17.0: the first query `gb|AB000001|` shown as the database's sequence 1,
    /// `gb|AB000001|` on its second definition line, which only a later query's hit loads (the
    /// second query's in `sd` and `sr`, the third's in `sc`)),
    /// where LOSAT makes a call for each query, and LOSAT's check in each call read every loaded
    /// header again (A3). The refusal names the batch's first such query with its first holder
    /// (`Unsure::Loaded`). At the end of the batch, deltablast's domain database of
    /// `-show_domain_hits` (`domain`) is checked likewise (`refuse_domain_loads`), whether a
    /// query asks `-db` or not.
    pub(crate) fn refuse_batch_loads(
        &self,
        batch: std::ops::Range<usize>,
        call_loads: impl FnOnce() -> Vec<u32>,
        ends_batch: bool,
        database: &ScopeDatabase<'_, '_>,
        domain: Option<&ScopeDatabase<'_, '_>>,
        record: impl FnOnce() -> Vec<u32>,
        program: &str,
    ) -> anyhow::Result<()> {
        let queries = self.of_batch(batch.clone());
        if queries.iter().any(|(_, query)| query.asks_database()) {
            let mut loads = {
                let mut open = self.batch_loads.lock().expect("the open batch's loads");
                let mut loads = match open.take() {
                    Some((start, loads)) if start == batch.start => loads,
                    before => {
                        debug_assert!(before.is_none(), "the batch before was checked at its end");
                        Vec::new()
                    }
                };
                loads.extend(call_loads());
                if !ends_batch {
                    *open = Some((batch.start, loads));
                    return Ok(());
                }
                loads
            };
            if self.one_batch() {
                loads.extend(record());
            }
            loads.sort_unstable();
            loads.dedup();
            let asking: Vec<(&crate::seqid::ParsedSeqId, Option<u32>)> = queries
                .iter()
                .filter_map(|(_, query)| Some((&query.id, query.database?)))
                .collect();
            if let Some((query, unsure)) = database.loaded_holder(&asking, loads)? {
                let mut id = Vec::new();
                crate::seqid::label::fasta(asking[query].0, &mut id);
                return Err(database.unsure_refusal(
                    AskedId::Query(&String::from_utf8_lossy(&id)),
                    unsure,
                    1,
                    program,
                ));
            }
        }
        match domain {
            Some(domain) if ends_batch => self.refuse_domain_loads(queries, domain, program),
            _ => Ok(()),
        }
    }

    // NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:364-381
    // NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:266-272
    // NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/cached_sequence.cpp:58
    /// LOSAT's refusal, at the end of a deltablast run's one query batch with `-show_domain_hits`,
    /// of a Seq-id that the domain database's data loader (`domain`) was asked for past the
    /// search ([`DomainAsk`]: a dropped query's of `queries`, `DroppedQuery::domain`, and the
    /// Seq-align ids of the domain database sequences that their reports show past that loader,
    /// `note_hit_asks`) where a sequence of that database that the run's domain loader loads,
    /// other than the one that its `x_GetOid` gives for the id at the ask
    /// (`DomainAsk::asked_oid`), holds an id of that Seq-id's handle (`ScopeDatabase::loaded_holder`
    /// on the domain database): NCBI's prefetch of the batch's main and domain results comes
    /// before every report of the batch, each load registers the ids of its sequence
    /// (`RegisterIds`), and `x_GetOid` answers those ids before its lookup, so NCBI's scope can
    /// take that sequence for the id (probes `g2a.dl.f15` and `g2b.dl.f15` of review 37 of line
    /// RG item X7-2c, F1d, NCBI BLAST+ 2.17.0: the query `lcl|AB000001` shown as the domain
    /// database's `gb|BB000001.1|`, whose second definition line holds that id, where the domain
    /// loader's lookup gives its `gb|AB000001.1|` first and the query's own domain section, or an
    /// earlier query's, loaded `gb|BB000001.1|`). The loads: the run's record of the loader's loads for the
    /// calls' reports (`note_domain_loads`) and the asks' own (`DomainAsk::loaded`: a load whose
    /// Bioseq does not hold the id registers its ids, one whose build throws, before
    /// `RegisterIds`, none); the asks of a later report are counted too. Where no such sequence
    /// holds the id, the domain loader gives what its lookup gives (probe `dl.domn.q.it1` of the
    /// review of line PS item PS-FQB-O3, NCBI BLAST+ 2.17.0: deltablast `-show_domain_hits
    /// -rpsdb pdbdualdomn` with the query `pdb|1AB1|A`, which the domain loader does not keep in
    /// the sequence that its lookup gives, and which no sequence that the run loads from the
    /// domain database holds, writes the query by its Seq-id and `-db`'s `Hit` of it). The
    /// refusal names the first such Seq-id (the queries' in their order, then the reports'), as
    /// a query's or a reported sequence's ([`AskedId`]), with its first holder
    /// (`Unsure::DomainLoaded`).
    fn refuse_domain_loads(
        &self,
        queries: &[(usize, DroppedQuery)],
        domain: &ScopeDatabase<'_, '_>,
        program: &str,
    ) -> anyhow::Result<()> {
        let hit_asks = std::mem::take(&mut *self.hit_asks.lock().expect("the domain asks"));
        let mut loads = std::mem::take(&mut *self.domain_loads.lock().expect("the domain loads"));
        let asks: Vec<(&crate::seqid::ParsedSeqId, DomainAsk)> = queries
            .iter()
            .filter_map(|(_, query)| Some((&query.id, query.domain?)))
            .chain(hit_asks.iter().map(|(id, ask)| (id, *ask)))
            .collect();
        if asks.is_empty() {
            return Ok(());
        }
        // The queries' asks come first: those past them are the reports' (`AskedId::Reported`).
        let queries_asked = asks.len() - hit_asks.len();
        loads.extend(asks.iter().filter_map(|(_, ask)| ask.loaded));
        loads.sort_unstable();
        loads.dedup();
        let asking: Vec<(&crate::seqid::ParsedSeqId, Option<u32>)> = asks
            .iter()
            .map(|&(id, ask)| (id, ask.asked_oid()))
            .collect();
        match domain.loaded_holder(&asking, loads)? {
            None => Ok(()),
            Some((ask, unsure)) => {
                let unsure = match unsure {
                    Unsure::Loaded(oid) => Unsure::DomainLoaded(oid),
                    unsure => unsure,
                };
                let mut id = Vec::new();
                crate::seqid::label::fasta(asking[ask].0, &mut id);
                let id = String::from_utf8_lossy(&id);
                let asked = match ask < queries_asked {
                    true => AskedId::Query(&id),
                    false => AskedId::Reported(&id),
                };
                Err(domain.unsure_refusal(asked, unsure, 1, program))
            }
        }
    }
}

/// How LOSAT's refusals of a dropped query (`ScopeDatabase::unsure_refusal`: `Unsure::OtherBatch`,
/// `Loaded`, `DomainLoaded` and `DomainReports`) say what the database sequence holds of the
/// query's Seq-id: the id, or one of its handle (`ScopeDatabase::handle_holder`, the test of all
/// four), such as one that differs from it in letter case alone or the same accession under
/// GenBank, EMBL or DDBJ (`emb|AB000001.1|` for the query `gb|AB000001.1|`, cell
/// `R38a_work/cells/emb.dl.f15` of review 38 of line RG item X7-2c, A2).
const HOLDS_THE_ID: &str = "which holds the id or one that the search takes as the same id, such \
                            as one that differs from it in letter case alone or the same accession \
                            under GenBank, EMBL or DDBJ";

/// The Seq-id that LOSAT's refusal of a dropped query's ask (`ScopeDatabase::unsure_refusal`)
/// names, by its FASTA label: the query's own (`Query`), or the Seq-align id of a sequence that
/// the query's report shows (`Reported`, a [`HitAsk`] of [`DroppedQueries::refuse_batch_loads`]),
/// which is no query's id (review 1 of PS-FQBO3-L, R1-5).
#[derive(Clone, Copy, Debug)]
enum AskedId<'a> {
    Query(&'a str),
    Reported(&'a str),
}

impl AskedId<'_> {
    /// The words that name the Seq-id at the start of the refusal.
    fn opening(self) -> String {
        match self {
            AskedId::Query(id) => format!("the query {id}"),
            AskedId::Reported(id) => format!("the sequence {id} that a query's report shows"),
        }
    }

    /// Where NCBI BLAST+ can show the database sequence that the refusal names.
    fn shown_place(self) -> &'static str {
        match self {
            AskedId::Query(_) => "for the query",
            AskedId::Reported(_) => "in that sequence's place",
        }
    }
}

/// A BLAST database whose data loader NCBI's scope asks for a dropped query's Seq-id
/// ([`found_dropped_query`], and at the end of the query's batch
/// [`DroppedQueries::refuse_batch_loads`], which reads `seqdb` alone) and for a reported
/// sequence's Seq-align id (`DroppedReport::domain`): the database (`seqdb`), the lookup of its
/// ids (`lookup`, `None` where its lookup files do not open), that lookup in its files with the
/// accession table (`indexed`), and the words that name its sequences in the refusal (`sequence`:
/// [`DATABASE_SEQUENCE`] for `-db`). NCBI's warning of a UTF8String header comes once per process
/// (`Unsure::Utf8`): deltablast's domain database shares `-db`'s state of it
/// (`crate::seqdb::SeqDb::share_utf8_post_of`), so `seqdb` alone tells whether the run posted it.
pub(crate) struct ScopeDatabase<'l, 'd> {
    pub(crate) sequence: &'static str,
    pub(crate) seqdb: &'l crate::seqdb::SeqDb,
    pub(crate) lookup: Option<&'l crate::seqdb::lookup::SeqidLookup<'d>>,
    pub(crate) indexed: Option<&'l crate::seqdb::lookup::SeqidLookup<'d>>,
}

/// The lookups of a database of NCBI's scope that a [`ScopeDatabase`] reads (`lookup`,
/// `indexed`), opened once for the database (`seqdb`): of its ids, and of its ids in its files
/// with the accession table; `None` where its lookup files do not open.
pub(crate) struct ScopeLookups<'d> {
    seqdb: &'d crate::seqdb::SeqDb,
    lookup: Option<crate::seqdb::lookup::SeqidLookup<'d>>,
    indexed: Option<crate::seqdb::lookup::SeqidLookup<'d>>,
}

impl<'d> ScopeLookups<'d> {
    /// The lookups of `seqdb`.
    pub(crate) fn of(seqdb: &'d crate::seqdb::SeqDb) -> Self {
        ScopeLookups {
            seqdb,
            lookup: seqdb.seqid_lookup().ok(),
            indexed: seqdb
                .seqid_lookup()
                .ok()
                .map(crate::seqdb::lookup::SeqidLookup::in_indexed_files),
        }
    }

    /// The database of the scope that these lookups read, named `sequence` in the refusals
    /// ([`ScopeDatabase`]'s fields).
    pub(crate) fn database<'l>(&'l self, sequence: &'static str) -> ScopeDatabase<'l, 'd> {
        ScopeDatabase {
            sequence,
            seqdb: self.seqdb,
            lookup: self.lookup.as_ref(),
            indexed: self.indexed.as_ref(),
        }
    }
}

// NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:252-256
// NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:2945-2961
/// The domain database's part of the length that NCBI's scope reads by a reported sequence's
/// Seq-align id where it holds no Bioseq for it (`GetSequenceLength`, which asks the scope's
/// data loaders in their order; `ParsedSubject::caught_length`): deltablast's domain database
/// of `-show_domain_hits` where `-rpsdb` is not `-db` (`domain`; `None`: the scope
/// has none, or the report reads no such length), whose loader the scope asks before `-db`'s,
/// in the reports of `-db` and in the domain sections alike. Its lookups are opened at the first
/// subject that asks, once for the report call that holds this: the XML2 and JSON `Hit` after
/// the `catch` of its load (`blast_xml::SubjectNameCache::with_caught_domain`) and the tabular
/// `slen` of every row that reads nothing else of its subject (`TabularSpec::light_length`;
/// `blastp::tabular::TabularSubjects::Database`), whether the subject's load throws
/// ([`CaughtLengthRead::thrown`]), gives an empty handle ([`CaughtLengthRead::given`], as the XML2
/// and JSON `Hit` of such a subject) or its Bioseq ([`CaughtLengthRead::light`], by its parsed
/// Seq-align id or `gnl|BL_ORD_ID|<OID>`).
pub struct CaughtLength<'d> {
    domain: Option<&'d crate::seqdb::SeqDb>,
    lookups: std::cell::OnceCell<ScopeLookups<'d>>,
}

impl<'d> CaughtLength<'d> {
    /// The length of `domain`'s domain database, read by none where `domain` is `None`.
    pub fn of(domain: Option<&'d crate::seqdb::SeqDb>) -> Self {
        CaughtLength {
            domain,
            lookups: std::cell::OnceCell::new(),
        }
    }
}

/// The reader of [`CaughtLength`], its one form: the reports hold it as `dyn CaughtLengthRead`,
/// which stays covariant in its lifetime where the cell of the lookups is not (the reports
/// shorten the lifetimes of what they hold: `blastp::tabular::TabularSubjects::of_occurrences`,
/// `blast_xml::SubjectNameCache` in a held report).
pub trait CaughtLengthRead {
    // NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:312-319
    /// The length that the domain database's loader reads by the Seq-align id `id` of a database
    /// sequence (`ScopeDatabase::sequence_length`, whether the loader keeps that sequence for the
    /// id or not; for `gnl|BL_ORD_ID|N`, the domain database's OID N); `None` where the scope has
    /// no domain database or its lookup gives no sequence. Refused in `program`'s words where
    /// LOSAT cannot tell it.
    fn domain_length(
        &self,
        id: &crate::seqid::ParsedSeqId,
        program: &str,
    ) -> anyhow::Result<Option<usize>>;

    /// Whether the scope has a domain database whose loader is asked: without one,
    /// [`Self::domain_length`] gives `None` for every id, so a reader that would build the id for
    /// it alone builds none ([`Self::light`]).
    fn has_domain(&self) -> bool;

    /// The length other than `subject`'s own that NCBI's scope reads by its Seq-align id without
    /// its Bioseq (`ParsedSubject::caught_length` of [`Self::domain_length`]).
    fn given(&self, subject: &ParsedSubject, program: &str) -> anyhow::Result<Option<usize>> {
        Ok(subject.caught_length(self.domain_length(subject.alignment_id(), program)?))
    }

    /// The length that NCBI writes after the `catch` of the load of `subject`, whose own length
    /// is `own` (`ParsedSubject::thrown_length`): the domain database is asked only where the
    /// scope reads the length (`ParsedSubject::throw_keeps_length`).
    fn thrown(&self, subject: &ParsedSubject, own: usize, program: &str) -> anyhow::Result<usize> {
        let domain = if subject.throw_keeps_length() {
            self.domain_length(subject.alignment_id(), program)?
        } else {
            None
        };
        Ok(subject.thrown_length(own, domain))
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:891-898
    // NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:2945-2961
    /// The tabular `slen` of the database sequence of the Seq-align id that `id` gives (its parsed
    /// one, else `gnl|BL_ORD_ID|<OID>`; built only where the scope has a domain database,
    /// [`Self::has_domain`], and what the scope holds needs it), whose load does not throw, in a
    /// row that reads nothing else of it
    /// (`TabularSpec::light_length`), `read` being the length that the report reads of it without
    /// the domain database (its own record's, or its holder's where the report reads a holder's
    /// record, `HeldLetters::length`, as `ParsedSubject::read_length` gives it for a sequence with
    /// parsed Seq-ids): NCBI's scope reads
    /// the length of the Bioseq that it holds for the Seq-align id, else asks its loaders in their
    /// order, the domain database's first ([`Self::domain_length`]). So what the scope of the
    /// report's batch holds for the id comes first (`held`, given `id`, which it calls only where
    /// the Seq-ids that a prefetch loaded decide): the Bioseq that a prefetch of the batch
    /// or an earlier round's PSSM loaded from `-db`, `read`, and the domain database is not asked;
    /// else, where the domain database gives none or `read`, `read`; else, where the scope holds
    /// nothing, the domain database's length; refused in `program`'s words where LOSAT does not
    /// tell which.
    fn light<'i>(
        &self,
        id: &dyn Fn() -> std::borrow::Cow<'i, crate::seqid::ParsedSeqId>,
        read: usize,
        held: &dyn Fn(&dyn Fn() -> std::borrow::Cow<'i, crate::seqid::ParsedSeqId>) -> HeldBioseq,
        program: &str,
    ) -> anyhow::Result<usize> {
        if !self.has_domain() {
            return Ok(read);
        }
        let held = held(id);
        if held == HeldBioseq::Loaded {
            return Ok(read);
        }
        let id = id();
        let domain = match self.domain_length(&id, program)? {
            Some(domain) if domain != read => domain,
            _ => return Ok(read),
        };
        match held {
            HeldBioseq::Loaded => Ok(read),
            HeldBioseq::Nothing => Ok(domain),
            HeldBioseq::Untold(why) => {
                let mut label = Vec::new();
                crate::seqid::label::fasta(&id, &mut label);
                let label = String::from_utf8_lossy(&label);
                let sequence = DOMAIN_DATABASE_SEQUENCE;
                Err(anyhow::anyhow!(
                    "the slen of {label} in this tabular report is the length of the sequence \
                     that NCBI BLAST+ holds for that Seq-id ({read} in the -db database) where \
                     it holds one, else that of the {sequence} ({domain}), which \
                     LOSAT cannot tell where {why}; this is not supported by LOSAT's {program}"
                ))
            }
        }
    }
}

/// What NCBI's scope of a report's batch holds of a database sequence whose load gives its Bioseq
/// (it neither throws nor gives an empty handle, `ParsedSubject::empty_handle`) when a tabular row
/// reads its length by the Seq-align id alone ([`CaughtLengthRead::light`]):
/// the scope is new for each query batch (`ResetScopeHistory`) and kept across the rounds of its
/// query, and only a prefetch of the batch, a row that reads the sequence or the PSSM of an
/// earlier round of the query loads it there.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum HeldBioseq {
    /// The Bioseq that the batch's prefetch of the reported sequences, the prefetch of its domain
    /// results by this Seq-id ([`DomainLoads`]) or the PSSM of an earlier round of the query
    /// loaded from `-db`.
    Loaded,
    /// Nothing: no prefetch of the batch ran before the report or loaded the sequence by this
    /// Seq-id, no row of the report reads the sequence and the report is of its batch's first
    /// round.
    Nothing,
    /// What LOSAT does not follow, with the words of why.
    Untold(&'static str),
}

// NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:363-368
// NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:405-417
/// The prefetch that NCBI runs in the scope of a report's batch before the report besides the
/// report's own ([`HeldBioseq::of`]): with one round, deltablast prefetches the batch's `-db`
/// results and then its domain results before it formats the domain sections of
/// `-show_domain_hits` and the `-db` reports; with rounds, it formats the sections before any
/// prefetch.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum PrefetchBefore {
    /// None: a report of `-db` without domain sections or with rounds, whose prefetch is its own,
    /// or a domain section with rounds.
    None,
    /// `-db`'s prefetch of the batch of a domain section with one round, as the `-db` call of
    /// the section's query reads its subjects (`HitLoads::prefetch_of_report`).
    Db(crate::report::db_subject::ReportRead),
    /// `-db`'s prefetch of the batch of a domain section with one round where LOSAT does not
    /// know it: no `-db` call of the section's query follows the section.
    Unknown,
    /// What the prefetch of the domain results of the batch of a `-db` report with one round
    /// holds of the row's subject by its Seq-align id ([`DomainLoads::held`]).
    Domain(HeldBioseq),
}

// NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:363-368
// NCBI reference (598d8ae6): c++/src/app/blast/blast_app_util.cpp:727-754
// NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:1813-1826
// NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:2934-2961
/// What deltablast's prefetch of a batch's domain results (`-show_domain_hits`, one round) loads
/// from `-db` in the scope before the batch's `-db` reports ([`PrefetchBefore::Domain`]): it
/// loads each domain subject by its Seq-align id, which the scope's loaders resolve in their
/// order, so it loads `-db`'s Bioseq for the ids for which the domain database's loader serves
/// none (a domain section's records of `-db`, `ListedTitles::section_shown`), and the scope then
/// finds that Bioseq by that exact id (`x_FindBioseq_Info`), whose length `GetSequenceLength`
/// reads before it asks the loaders. The default is a prefetch that LOSAT does not know.
#[derive(Debug, Default, PartialEq, Eq)]
pub struct DomainLoads {
    /// How the batch's domain sections read their subjects (their prefetch's `ReportRead`, one
    /// for the batch): it runs (`one_by_one` off), does not, or fails; `None` where LOSAT does not
    /// know it.
    read: Option<crate::report::db_subject::ReportRead>,
    /// The handle keys of the ids of the loaded `-db` Bioseqs: `Some(ordinal)` for a Seq-align
    /// id by which the prefetch loaded the Bioseq of that ordinal id, `None` for the Bioseqs'
    /// other ids and an id asked for two Bioseqs, by which LOSAT does not tell what the scope
    /// finds.
    ids: std::collections::HashMap<crate::report::db_subject::HandleKey, Option<u32>>,
    /// Whether the prefetch loaded a `-db` Bioseq, for a row's id without a handle key.
    loads_any: bool,
}

impl DomainLoads {
    /// The loads of the domain prefetch whose sections read their subjects as `read` and that
    /// loaded `loaded` from `-db`: each Bioseq's Seq-align id asked, its ordinal id and its ids.
    pub fn of<'i>(
        read: Option<crate::report::db_subject::ReportRead>,
        loaded: impl IntoIterator<
            Item = (
                &'i crate::seqid::ParsedSeqId,
                u32,
                &'i [crate::seqid::ParsedSeqId],
            ),
        >,
    ) -> Self {
        use crate::report::db_subject::{handle_key, HandleKey};
        // Notes `key` as an id of the sequence of `ordinal` (`None`: of none by that exact id),
        // or of none where it is noted for another.
        fn hold(
            ids: &mut std::collections::HashMap<HandleKey, Option<u32>>,
            key: HandleKey,
            ordinal: Option<u32>,
        ) {
            let held = ids.entry(key).or_insert(ordinal);
            if *held != ordinal {
                *held = None;
            }
        }
        let loaded: Vec<_> = loaded.into_iter().collect();
        let mut ids = std::collections::HashMap::new();
        for &(asked, ordinal, _) in &loaded {
            if let Some(key) = handle_key(asked) {
                hold(&mut ids, key, Some(ordinal));
            }
        }
        // A loaded Bioseq's other ids, but those asked for the same sequence.
        for &(_, ordinal, bioseq_ids) in &loaded {
            for key in bioseq_ids.iter().filter_map(handle_key) {
                if ids.get(&key) != Some(&Some(ordinal)) {
                    hold(&mut ids, key, None);
                }
            }
        }
        DomainLoads {
            read,
            ids,
            loads_any: !loaded.is_empty(),
        }
    }

    /// What the scope holds by the Seq-align id `id` of the `-db` sequence of ordinal id
    /// `ordinal` after the prefetch: its Bioseq where the prefetch loaded it by that id; nothing
    /// where the prefetch did not run or loaded nothing by that id; refused where it fails, LOSAT
    /// does not know it, or the id is one of a loaded Bioseq's that the prefetch did not ask for
    /// that sequence.
    pub fn held(&self, id: &crate::seqid::ParsedSeqId, ordinal: u32) -> HeldBioseq {
        const MAY_HAVE: &str = "the prefetch of the query batch's domain results, which runs \
                                before this report, may have loaded it";
        match self.read {
            None => HeldBioseq::Untold(
                "the prefetch of the query batch's domain results, which runs before this \
                 report, is unknown",
            ),
            Some(read) if read.prefetch_fails => HeldBioseq::Untold(
                "the prefetch of the query batch's domain results, which runs before this \
                 report, fails",
            ),
            Some(read) if read.one_by_one => HeldBioseq::Nothing,
            Some(_) => match crate::report::db_subject::handle_key(id) {
                Some(key) => match self.ids.get(&key) {
                    Some(&Some(held)) if held == ordinal => HeldBioseq::Loaded,
                    Some(_) => HeldBioseq::Untold(MAY_HAVE),
                    None => HeldBioseq::Nothing,
                },
                None if self.loads_any => HeldBioseq::Untold(MAY_HAVE),
                None => HeldBioseq::Nothing,
            },
        }
    }
}

impl HeldBioseq {
    // NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:291
    // NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:306-308
    // NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:391
    // NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:521
    // NCBI reference (598d8ae6): c++/src/app/blast/deltablast_app.cpp:571
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/psi_pssm_input.cpp:442-446
    /// What the scope of a report holds of a sequence whose load does not throw before the row of
    /// `fetch` reads its length (`read`: how the report reads its subjects, `None` where LOSAT
    /// does not know it; `fetch`: which rows of the report read the subject,
    /// `TabularSpec::subject_fetch`; `first_round`: the report is of its batch's first round;
    /// `pssm_read`: whether an earlier round of the query read the sequence for its PSSM, as one
    /// of its inclusion set (`IterationState::ever_found`); `before`: the prefetch that runs in
    /// the batch's scope before the report besides its own, [`PrefetchBefore`]; `fetch`,
    /// `pssm_read` and `before` are asked only where they decide).
    /// The PSSM of a round reads the aligned subject of each Hit that it includes through the
    /// run's scope (`PsiBlastComputePssmFromAlignment` takes it, and
    /// `CPsiBlastInputData::x_GetSubjectSequence` reads each subject by its Seq-align id there),
    /// which every later round of the query keeps, so such a sequence is held. A failed prefetch
    /// may have loaded the sequence before its failure, a row that reads it loads it for the rows
    /// after (the HSPs of one subject and the subjects of the queries before in the batch), the
    /// prefetch or a field of an earlier round's report loads the sequences that it reports, and
    /// `-db`'s prefetch before a domain section loads the batch's `-db` results, which LOSAT
    /// follows in none of these; the prefetch of the batch's domain results before a `-db`
    /// report it follows by the Seq-ids that it loads ([`DomainLoads`]).
    pub fn of(
        read: Option<crate::report::db_subject::ReportRead>,
        fetch: impl Fn() -> crate::report::tabular::SubjectFetch,
        first_round: bool,
        pssm_read: impl Fn() -> bool,
        before: impl FnOnce() -> PrefetchBefore,
    ) -> Self {
        match read {
            Some(read) if !read.one_by_one => HeldBioseq::Loaded,
            _ if pssm_read() => HeldBioseq::Loaded,
            None => HeldBioseq::Untold("the query batch's prefetch is unknown"),
            Some(read) if read.prefetch_fails => {
                HeldBioseq::Untold("the prefetch of the query batch's reported sequences fails")
            }
            Some(_) if fetch() != crate::report::tabular::SubjectFetch::Never => {
                HeldBioseq::Untold("a field of the report reads the sequence")
            }
            Some(_) if !first_round => HeldBioseq::Untold(
                "the prefetch or report of an earlier round of the query batch may have loaded it",
            ),
            Some(_) => match before() {
                PrefetchBefore::None => HeldBioseq::Nothing,
                PrefetchBefore::Db(db) if db.one_by_one && !db.prefetch_fails => {
                    HeldBioseq::Nothing
                }
                PrefetchBefore::Db(_) | PrefetchBefore::Unknown => HeldBioseq::Untold(
                    "the prefetch of the -db results of the query batch, which runs before this \
                     domain report, may have loaded it",
                ),
                PrefetchBefore::Domain(held) => held,
            },
        }
    }
}

impl CaughtLengthRead for CaughtLength<'_> {
    fn has_domain(&self) -> bool {
        self.domain.is_some()
    }

    fn domain_length(
        &self,
        id: &crate::seqid::ParsedSeqId,
        program: &str,
    ) -> anyhow::Result<Option<usize>> {
        let Some(domain) = self.domain else {
            return Ok(None);
        };
        self.lookups
            .get_or_init(|| ScopeLookups::of(domain))
            .database(DOMAIN_DATABASE_SEQUENCE)
            .sequence_length(id, program)
    }
}

/// What a BLAST database's data loader serves NCBI's scope for a Seq-id
/// ([`ScopeDatabase::serves_loading`]).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Served {
    /// Nothing, and the scope asks its next loader: the lookup gives no sequence, `x_GetOid` does
    /// not keep the one it gives (no id of it compares equal to the id), or the Bioseq that the
    /// loader builds of it does not hold the id (`kept_bioseq`).
    Nothing,
    /// The sequence of this OID, which the lookup gives and `x_GetOid` keeps: the scope takes its
    /// Bioseq for the id, built of the definition line that holds the id or its local form
    /// (`common::database::kept_bioseq`; [`DroppedFind::read`] reads that line).
    Kept(u32),
    /// The sequence of this OID, which the lookup gives and `x_GetOid` keeps, but none of whose
    /// definition lines holds the id or its local form: its load throws (`GetBioseqNoData`,
    /// `oid headers do not contain target gi/seq_id`), which nothing in the scope catches, so the
    /// scope asks no further loader and the caller's own `catch` decides
    /// ([`found_dropped_query`]).
    Throws(u32),
    /// What LOSAT cannot decide.
    Unsure(Unsure),
}

/// Why [`ScopeDatabase::serves_loading`] cannot decide what the data loader serves ([`Served::Unsure`]),
/// with the sequence that NCBI's loader may serve or whose header it reads.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Unsure {
    /// The lookup of the id fails, other than for the lack of the accession table, or the
    /// database's lookup files do not open.
    LookupFails,
    /// In a run of several query batches, this sequence holds an id of the Seq-id's handle (the
    /// id, or one that the handle takes as the same: one that differs from it in letter case alone,
    /// or the same accession under GenBank, EMBL or DDBJ), and the loader does not give it for the Seq-id (`ScopeDatabase::other_holder`): once
    /// another batch's search has loaded it, NCBI's scope can take it for the id.
    OtherBatch(u32),
    /// The lookup throws for the lack of the accession table, and this sequence of the files with
    /// the table holds the id, which NCBI's loader gives once the run has loaded it.
    Unindexed(u32),
    /// The loader's lookup of the id reads this header record, which holds a UTF8String where a
    /// VisibleString is expected, while the run has not posted NCBI's warning of it: the version
    /// check of the lookup itself, or the read of the sequence that it gives before `x_GetOid`'s
    /// test of the ids (`common::database::LoaderOid::LookupUtf8`, `HeaderUtf8`). NCBI posts the
    /// warning there, whether the loader then serves a sequence or not (review 36 of line RG item
    /// X7-2c, B1, cells `u1.gb.f15`, `u2.lcl.f15`; review 36b, F1). LOSAT does not post it there.
    Utf8(crate::seqdb::VolumeRecord),
    /// `x_GetOid` keeps this sequence, and whether NCBI's scope takes its Bioseq for the id the
    /// Seq-id handles that the run holds besides its own decide
    /// (`seqid::relation::LoadedFind::Unsure`, `common::database::ScopeBioseq::sure`; line RG-KB
    /// item 12i-c).
    KeptFind(u32),
    /// After the search: the loads of the dropped query's batch load this sequence, which holds an
    /// id of the Seq-id's handle and is not the one that the loader's lookup gives for it
    /// (`ScopeDatabase::loaded_holder`): the load registers its ids (`RegisterIds`), which
    /// `x_GetOid` answers before its lookup, so NCBI's scope can take it for the id.
    Loaded(u32),
    /// deltablast's domain database with `-show_domain_hits`, after the search: the run's domain
    /// sections, or the reports that show a domain database sequence, load this sequence, which
    /// holds an id of the Seq-id's handle and is not the one that the domain loader gives for
    /// the Seq-id (`DroppedQueries::refuse_batch_loads`, `LoaderLoads::Domain`): the domain
    /// loader, which NCBI's scope asks first, then gives it for the id.
    DomainLoaded(u32),
    /// `-db` in deltablast's run of one query batch with `-show_domain_hits`: this sequence holds
    /// an id of the Seq-id's handle, and `-db`'s loader does not give it for the Seq-id
    /// (`ScopeDatabase::other_holder`, `LoaderLoads::DomainReports`): the run's domain reports
    /// load a `-db` sequence for each of their Seq-align ids that the domain loader does not give,
    /// which LOSAT records nowhere, and `-db`'s loader then gives it for the id.
    DomainReports(u32),
}

/// What LOSAT knows, before the search, of the loads of a database's data loader that NCBI's
/// scope asks for a dropped query's Seq-id ([`ScopeDatabase::serves_loading`]): where it does not know
/// them, another sequence that holds an id of the Seq-id's handle may answer it from the loader's
/// `m_Ids` (`ScopeDatabase::other_holder`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum LoaderLoads {
    /// `-db`'s loads in a run of one query batch, which the search tells
    /// (`ScopeDatabase::loaded_holder`, `DroppedQueries::refuse_batch_loads`).
    AfterSearch,
    /// The loads of the other batches of a run of several query batches (`Unsure::OtherBatch`).
    OtherBatches,
    /// The domain loader's loads of a deltablast run of one query batch with `-show_domain_hits`
    /// (its domain sections, and the reports that show a domain database sequence), which the
    /// run records and checks at the end of the batch ([`DomainAsk`],
    /// `DroppedQueries::refuse_batch_loads`, `Unsure::DomainLoaded`; in a run of several batches
    /// `OtherBatches`).
    Domain,
    /// `-db`'s loads in a deltablast run of one query batch with `-show_domain_hits`: with the
    /// batch's, those of its domain sections (a domain hit's Seq-align id that the domain loader
    /// does not give is `-db`'s loader's to answer), which no record holds
    /// (`Unsure::DomainReports`).
    DomainReports,
    /// Any load of a deltablast run with `-show_domain_hits`, for an id whose own ask registers
    /// nothing: the `Hit` written as a load of the id that gives no sequence
    /// (`ListedTitles::refuse_held_catch`), and [`ScopeDatabase::answers`]. As `OtherBatches`
    /// (`Unsure::OtherBatch`), but the sequence that the lookup gives first for the id is no other
    /// holder where all its ids have the id's handle: only the id's own ask looks it up, whose
    /// load the loader does not keep or which throws. By another of its ids the run can load it.
    /// Nor is a later sequence of the lookup each of whose ids has the id's handle and is looked up
    /// as the first one (`db_subject::loader_seq_id`; a `pdb` id with or without its `chain-id`):
    /// no run loads it.
    AnyOfRun,
    /// As `AnyOfRun`, for an id whose `Hit` is written as the sequence that the loader serves for it
    /// (`ListedTitles::refuse_held_catch`): that sequence is no other holder, whatever its ids.
    ServedOfRun,
    /// As `AnyOfRun`, of the sequences whose load by the id throws alone (no definition line holds
    /// the id or its local form): a run whose prefetch asks for the id and whose formats read
    /// nothing of the subject writes the same bytes with any other holder, and stops there.
    ThrownOfRun,
}

/// What [`ScopeDatabase::holder_beside`] finds.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum HolderBeside {
    /// No other sequence holds the Seq-id.
    None,
    /// The sequence of this OID does.
    Sequence(u32),
    /// The lookup does not open or fails.
    Unsure,
}

impl Served {
    /// The sequence that the loader gives for the id, whether its load throws or not.
    pub(crate) fn given(self) -> Option<u32> {
        match self {
            Served::Kept(oid) | Served::Throws(oid) => Some(oid),
            Served::Nothing | Served::Unsure(_) => None,
        }
    }
}

impl LoaderLoads {
    /// `OtherBatches` in a run of several query batches, else `AfterSearch` (tests).
    #[cfg(test)]
    pub(crate) fn of_batches(several_batches: bool) -> Self {
        if several_batches {
            LoaderLoads::OtherBatches
        } else {
            LoaderLoads::AfterSearch
        }
    }

    /// The loads that LOSAT does not know of the `index`th of the scope's databases `databases`
    /// (its order: deltablast's domain database of `-show_domain_hits` before `-db`, the last) in
    /// a run of `batches` searched query batches ([`found_dropped_query`]).
    fn of(index: usize, databases: usize, batches: usize) -> Self {
        if batches >= 2 {
            LoaderLoads::OtherBatches
        } else if index + 1 < databases {
            LoaderLoads::Domain
        } else if databases >= 2 {
            LoaderLoads::DomainReports
        } else {
            LoaderLoads::AfterSearch
        }
    }
}

impl ScopeDatabase<'_, '_> {
    // NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:230-330
    // NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:380-424
    /// What this database's data loader serves NCBI's scope for the Seq-id `id`: `x_GetOid` of
    /// the loader (`common::database::loader_oid`: the lookup's first OID, which it keeps where
    /// one of its ids compares equal to the handle's Seq-id, `db_subject::loader_seq_id`), and
    /// the scope takes the Bioseq of the kept sequence where the definition line that the load
    /// builds it of holds that id (`common::database::KeptHeader::into_bioseq`, also of an
    /// ordinal header's lines, line RG-KB item 12i-b). Where the lookup throws for
    /// the lack of the accession table, its files with the table answer whether a sequence holds
    /// the id (`indexed`; NCBI's lookup gives such a sequence once the run has loaded it). Where
    /// LOSAT does not know the loader's loads before the ask (`loads`: in a run of several query
    /// batches, and both loaders of deltablast's `-show_domain_hits`), LOSAT is unsure where
    /// another sequence holds an id of the id's handle (`other_holder`); `-db`'s loads in a run of
    /// one batch are known after the search alone, which asks them then (`loaded_holder`). LOSAT
    /// is unsure too where the lookup fails, where the loader's lookup reads a header that posts
    /// NCBI's warning of a UTF8String (`Unsure::Utf8`), and where the rest of the run's handles
    /// decide whether the scope takes the kept sequence for the id (`Unsure::KeptFind`). With it,
    /// the sequence whose load registers its ids in the loader (`RegisterIds`) at this ask, if
    /// any: the one that `x_GetOid` keeps, where its load does not throw, whether the scope then
    /// takes it for the id or not (`Served::Kept`, or `Served::Nothing` of a Bioseq that does not
    /// hold the id); `None` where LOSAT is unsure. `Err`: the read of a sequence's header fails.
    pub(crate) fn serves_loading(
        &self,
        id: &crate::seqid::ParsedSeqId,
        loads: LoaderLoads,
    ) -> Result<(Served, Option<u32>), crate::seqdb::SeqDbError> {
        let served = self.served(id, loads);
        // LOSAT's own lookups (`other_holder`, `indexed`) read what NCBI's loader does not: their
        // notes of a UTF8String read are no post of NCBI's (as at `database_may_hold`).
        for lookup in [self.lookup, self.indexed].into_iter().flatten() {
            let _ = lookup.take_utf8();
        }
        served
    }

    /// Whether this database, deltablast's domain database of `-show_domain_hits`, may answer the
    /// Seq-align id of the `-db` sequence `subject` before `-db`'s loader is asked: it gives a
    /// sequence, its load throws, or LOSAT cannot tell ([`Self::serves_loading`]), also where
    /// another of its sequences holds the id, which a load of the run registers
    /// (`LoaderLoads::AnyOfRun`): the caller's run is of several query batches or rounds.
    pub(crate) fn answers(&self, subject: &ParsedSubject) -> bool {
        !matches!(
            self.serves_loading(subject.alignment_id(), LoaderLoads::AnyOfRun),
            Ok((Served::Nothing, _))
        )
    }

    /// What [`Self::serves_loading`] answers, without the sequence whose load registers its ids.
    #[cfg(test)]
    pub(crate) fn serves(
        &self,
        id: &crate::seqid::ParsedSeqId,
        loads: LoaderLoads,
    ) -> Result<Served, crate::seqdb::SeqDbError> {
        Ok(self.serves_loading(id, loads)?.0)
    }

    /// [`Self::serves_loading`] before LOSAT's own lookups drop their notes.
    fn served(
        &self,
        id: &crate::seqid::ParsedSeqId,
        loads: LoaderLoads,
    ) -> Result<(Served, Option<u32>), crate::seqdb::SeqDbError> {
        use crate::algorithm::common::database::LoaderOid;
        let Some(lookup) = self.lookup else {
            return Ok((Served::Unsure(Unsure::LookupFails), None));
        };
        // NCBI posts its warning of a UTF8String once per process: by either database of the
        // scope, whose state they share (`SeqDb::share_utf8_post_of`).
        let utf8_posted = self.seqdb.utf8_posted();
        let loader_id = crate::report::db_subject::loader_seq_id(id);
        let answer = crate::algorithm::common::database::loader_oid(
            self.seqdb,
            lookup,
            id,
            &loader_id,
            utf8_posted,
        )?;
        let (holders, served, loaded) = match answer {
            LoaderOid::LookupUtf8(record) | LoaderOid::HeaderUtf8(record) => {
                return Ok((Served::Unsure(Unsure::Utf8(record)), None));
            }
            LoaderOid::LookupFails(error)
                if error.ncbi_message().as_deref()
                    == Some(crate::seqdb::tax_files::NO_ACCESSION_INFO.as_bytes()) =>
            {
                let Some(indexed) = self.indexed else {
                    return Ok((Served::Unsure(Unsure::LookupFails), None));
                };
                match indexed.seqid_to_oids(id, true) {
                    Ok(oids) => match oids.first() {
                        None => (indexed, Served::Nothing, None),
                        Some(&oid) => return Ok((Served::Unsure(Unsure::Unindexed(oid)), None)),
                    },
                    Err(_) => return Ok((Served::Unsure(Unsure::LookupFails), None)),
                }
            }
            LoaderOid::LookupFails(_) => return Ok((Served::Unsure(Unsure::LookupFails), None)),
            LoaderOid::NotFound | LoaderOid::NotKept => (lookup, Served::Nothing, None),
            LoaderOid::Kept(kept) => {
                let (_, read) = kept
                    .header
                    .into_bioseq(self.seqdb, kept.ordinal, &loader_id)?;
                // A `pir` or `prf` accession alone of up to 4 letters then digits whose Bioseq's
                // line holds that name alone: the rest of the run's handles decide whether the
                // scope takes the kept sequence for the id (`LoadedFind::Unsure`, line RG-KB
                // item 12i-c).
                let Some(read) = read.sure() else {
                    return Ok((Served::Unsure(Unsure::KeptFind(kept.oid)), None));
                };
                // NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/cached_sequence.cpp:58
                // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1328-1354
                // The load builds the Bioseq of the first definition line that holds the id or its
                // local form, and throws where none does.
                let served = if read.throws {
                    Served::Throws(kept.oid)
                } else if read.bioseq {
                    Served::Kept(kept.oid)
                } else {
                    Served::Nothing
                };
                // NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:266-272
                // The load registers the sequence's ids (`RegisterIds`) once the Bioseq's build,
                // which throws first, is done: whether the scope then takes it for the id or not.
                (lookup, served, (!read.throws).then_some(kept.oid))
            }
        };
        // The domain loader's loads in a run of one batch wait for the end of the batch, as `-db`'s
        // do (`DroppedQueries::refuse_batch_loads`, from the answer's `DomainAsk`).
        if matches!(
            loads,
            LoaderLoads::OtherBatches
                | LoaderLoads::DomainReports
                | LoaderLoads::AnyOfRun
                | LoaderLoads::ServedOfRun
                | LoaderLoads::ThrownOfRun
        ) {
            if let Some(unsure) = self.other_holder(holders, id, served.given(), loads)? {
                return Ok((Served::Unsure(unsure), None));
            }
        }
        Ok((served, loaded))
    }

    // NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:312-319
    // NCBI reference (598d8ae6): c++/src/objmgr/data_source.cpp:1629-1646
    /// The length that this database's data loader gives NCBI's scope for the Seq-id `id`
    /// without a Bioseq (`GetSequenceLength`, which the scope asks where it holds no Bioseq for
    /// the id): that of the sequence whose OID the lookup gives first (`SeqidToOid`), whether
    /// `x_GetOid` keeps it or not and whether its Bioseq's build throws ([`Self::serves_loading`]'s
    /// `Served::Kept`, `Served::Throws` and `Served::Nothing` of a sequence that the loader does
    /// not keep alike); `None` where the lookup gives none, and the scope asks its next loader.
    /// Refused (`program`'s words) where LOSAT cannot tell it: the lookup fails, a sequence of the
    /// files without the accession table holds the id (`serves`' `Unsure::LookupFails` and
    /// `Unsure::Unindexed`), or the lookup reads a header that holds a UTF8String while the run has
    /// not posted NCBI's warning of it, which that read posts.
    pub(crate) fn sequence_length(
        &self,
        id: &crate::seqid::ParsedSeqId,
        program: &str,
    ) -> anyhow::Result<Option<usize>> {
        let length = self.read_length(id, program);
        // As in `serves`: the notes of LOSAT's own lookups are no post of NCBI's.
        for lookup in [self.lookup, self.indexed].into_iter().flatten() {
            let _ = lookup.take_utf8();
        }
        length
    }

    /// [`Self::sequence_length`] before the lookups drop their notes.
    fn read_length(
        &self,
        id: &crate::seqid::ParsedSeqId,
        program: &str,
    ) -> anyhow::Result<Option<usize>> {
        let refused = |why: &str| {
            let mut label = Vec::new();
            crate::seqid::label::fasta(id, &mut label);
            let label = String::from_utf8_lossy(&label);
            let sequence = self.sequence;
            anyhow::anyhow!(
                "the length of {label} that NCBI BLAST+ reads by that Seq-id without its sequence \
                 (the tabular slen, and the Hit of the XML2 and JSON reports, outfmt 13 to 16, \
                 after the catch of its load) is that of the {sequence} that NCBI BLAST+'s data \
                 loader gives for that Seq-id, if any, which LOSAT cannot tell: {why}; this is not \
                 supported by LOSAT's {program}"
            )
        };
        let fails = "the lookup of the id fails";
        let Some(lookup) = self.lookup else {
            return Err(refused(fails));
        };
        // A note of an earlier lookup is not this ask's (as at `common::database::loader_oid`).
        let _ = lookup.take_utf8();
        let found = lookup.seqid_to_oid(id);
        // Posted by either database of the scope, whose state they share, as at `serves`.
        if lookup.take_utf8().is_some() && !self.seqdb.utf8_posted() {
            return Err(refused(
                "the lookup reads a header that holds a UTF8String, and NCBI BLAST+ posts its \
                 warning of it at that read",
            ));
        }
        let oid = match found {
            Ok(Some(oid)) => oid,
            Ok(None) => return Ok(None),
            Err(error)
                if error.ncbi_message().as_deref()
                    == Some(crate::seqdb::tax_files::NO_ACCESSION_INFO.as_bytes()) =>
            {
                return match self.indexed.map(|indexed| indexed.seqid_to_oids(id, true)) {
                    Some(Ok(oids)) if oids.is_empty() => Ok(None),
                    Some(Ok(_)) => Err(refused(
                        "a sequence of its files without the accession table holds the id",
                    )),
                    Some(Err(_)) | None => Err(refused(fails)),
                };
            }
            Err(_) => return Err(refused(fails)),
        };
        let length = self.seqdb.protein_length(self.seqdb.ordinal_of(oid))?;
        Ok(Some(length as usize))
    }

    // NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:382-388
    // NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/cached_sequence.cpp:98-110
    // NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_tree.cpp:1064-1112
    /// The first sequence other than `served` (the one the loader gives for `id`, if any) that
    /// holds an id of the handle of `id` (`common::database::header_holds_handle`: the id itself,
    /// or one that the handle takes for it, such as one that differs from it in letter case alone
    /// or the same accession under GenBank, EMBL or DDBJ, `seqid::mask_handle::mask_handle_key`;
    /// the refusals' words, `HOLDS_THE_ID`), of those that `lookup` gives for `id` and for its
    /// keys in another letter case (`case_holders`). A load of that sequence registers the id for
    /// it (`RegisterIds`), which `x_GetOid` answers before its lookup, and NCBI's scope can take
    /// it for `id` once another batch's search has loaded it (probes `qc_then_other.f15` and
    /// `unrel_then_other.f15` of line RG item X7-2c, round fixF12), or, of `-db` with
    /// `-show_domain_hits`, once a domain report has had `-db`'s loader load it (the domain
    /// database's loads in a run of one batch are checked at its end,
    /// `DroppedQueries::refuse_batch_loads`). A Seq-id that no pure key names (a `giim` id)
    /// counts every sequence the lookups give.
    /// With `loads` `AnyOfRun` the sequences left out are not `served` but the first that the
    /// lookup gives for `id`, where each of its ids has that handle, and each other one whose
    /// every id has that handle and a lookup that gives that first one; `ServedOfRun` leaves out
    /// `served` too; `ThrownOfRun` counts, of those that `AnyOfRun` does, the sequences whose load
    /// by `id` throws. `Unsure::DomainReports` (`loads` `DomainReports`) or `Unsure::OtherBatch`
    /// (the others) of that sequence, `Unsure::LookupFails` where those lookups fail; `Err`: the
    /// read of a header fails.
    fn other_holder(
        &self,
        lookup: &crate::seqdb::lookup::SeqidLookup<'_>,
        id: &crate::seqid::ParsedSeqId,
        served: Option<u32>,
        loads: LoaderLoads,
    ) -> Result<Option<Unsure>, crate::seqdb::SeqDbError> {
        let key = crate::seqid::mask_handle::mask_handle_key(id);
        if matches!(key, Ok(None)) {
            return Ok(None);
        }
        let Ok((first, mut oids)) = lookup.seqid_to_oids(id, true).and_then(|mut oids| {
            let first = oids.first().copied();
            oids.extend(case_holders(lookup, id)?);
            Ok((first, oids))
        }) else {
            return Ok(Some(Unsure::LookupFails));
        };
        let of_run = matches!(
            loads,
            LoaderLoads::AnyOfRun | LoaderLoads::ServedOfRun | LoaderLoads::ThrownOfRun
        );
        if of_run {
            // NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1328-1354
            let loader_id = crate::report::db_subject::loader_seq_id(id);
            let mut loadable = Vec::new();
            for oid in oids {
                let header = self.seqdb.read_header(self.seqdb.ordinal_of(oid))?;
                let set = match &header {
                    crate::seqdb::SequenceHeader::Parsed(set) => Some(set),
                    crate::seqdb::SequenceHeader::Ordinal(_) => None,
                };
                // The ask of `id` gives `first`, not kept, whose load throws or which is the one
                // shown; no id of another sequence that is left out gives that sequence.
                let gives_first = |own| {
                    let own = crate::report::db_subject::loader_seq_id(own);
                    matches!(lookup.seqid_to_oid(&own), Ok(found) if found == first)
                };
                let never_loaded = set
                    .zip(key.as_ref().ok().and_then(Option::as_ref))
                    .is_some_and(|(set, key)| {
                        set.ids().all(|own| {
                            crate::seqid::relation::has_handle(own, key)
                                && (Some(oid) == first || gives_first(own))
                        })
                    });
                let counts = loads != LoaderLoads::ThrownOfRun
                    || set.is_some_and(|set| set.bioseq_defline(&loader_id).is_none());
                if counts && !never_loaded {
                    loadable.push(oid);
                }
            }
            oids = loadable;
        }
        let left_out = served.filter(|_| !of_run || loads == LoaderLoads::ServedOfRun);
        // `-db`'s loads of the domain reports: every other holder, as LOSAT records none of them;
        // follow-up: exact answer from the run-wide m_Ids record on Scope::loads(), item dlzmid,
        // line DBID. The loads of a run of one batch (`AfterSearch`, `Domain`) are checked at its
        // end (`served` asks this for the other loads alone).
        let unsure = match loads {
            LoaderLoads::DomainReports => Unsure::DomainReports,
            LoaderLoads::OtherBatches
            | LoaderLoads::AnyOfRun
            | LoaderLoads::ServedOfRun
            | LoaderLoads::ThrownOfRun
            | LoaderLoads::AfterSearch
            | LoaderLoads::Domain => Unsure::OtherBatch,
        };
        Ok(self.handle_holder(&key, oids, left_out)?.map(unsure))
    }

    // NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/bdbloader.cpp:380-388
    // NCBI reference (598d8ae6): c++/src/objtools/data_loaders/blastdb/cached_sequence.cpp:98-110
    /// The first of `queries` (in their order; each a dropped query's Seq-id with the sequence
    /// that the loader's lookup gives for it and the scope takes, if any) for which one of the
    /// sequences `loaded` (OIDs), other than that served one, holds an id of the handle of its
    /// Seq-id (the test of `handle_holder` and `other_holder`), by its index in `queries`, with
    /// the first such sequence of `loaded` (`Unsure::Loaded`): the loads of the batch of a dropped
    /// query (its prefetch, or the reads of its reports and PSSM where the prefetch is off)
    /// register every id of each sequence they load (`RegisterIds`), and `x_GetOid` answers those
    /// ids before its lookup, so NCBI's scope can take that sequence for the dropped query in its
    /// report (cells `m1b.ps.f15`, `m1a.ps.f15`, `m1b.dl.f15` and `m1a.dl.f15` of review 37 of
    /// line RG item X7-2c, F1, NCBI BLAST+ 2.17.0: the query `lcl|AB000001` shown as the
    /// database's `gb|BB000001.1|`, whose second definition line holds that id). One walk of
    /// `loaded` for all the queries: each header is read at most once, and only while a query
    /// whose test reads it can still come first (review 38 of X7-2c, A3). `Err`: the read of a
    /// header fails.
    pub(crate) fn loaded_holder(
        &self,
        queries: &[(&crate::seqid::ParsedSeqId, Option<u32>)],
        loaded: impl IntoIterator<Item = u32>,
    ) -> Result<Option<(usize, Unsure)>, crate::seqdb::SeqDbError> {
        let keys: Vec<_> = queries
            .iter()
            .map(|&(id, served)| (crate::seqid::mask_handle::mask_handle_key(id), served))
            .collect();
        // The queries that can still come first, by index: none whose Seq-id has no handle of its
        // own (`handle_holder`).
        let mut open: Vec<usize> = (0..keys.len())
            .filter(|&query| !matches!(keys[query].0, Ok(None)))
            .collect();
        let mut found = None;
        for oid in loaded {
            if open.is_empty() {
                break;
            }
            let mut header = None;
            for &query in &open {
                let (key, served) = &keys[query];
                if Some(oid) == *served {
                    continue;
                }
                let holds = match key {
                    Ok(Some(key)) => {
                        if header.is_none() {
                            header = Some(self.seqdb.read_header(self.seqdb.ordinal_of(oid))?);
                        }
                        header.as_ref().is_some_and(|header| {
                            crate::algorithm::common::database::header_holds_handle(header, key)
                        })
                    }
                    // No pure key names the Seq-id (a `giim` id): each sequence may hold it.
                    _ => true,
                };
                if holds {
                    found = Some((query, Unsure::Loaded(oid)));
                    break;
                }
            }
            // A later query than the one found can no longer come first.
            if let Some((first, _)) = found {
                open.retain(|&query| query < first);
            }
        }
        Ok(found)
    }

    // NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_tree.cpp:1064-1112
    /// Whether a sequence of this database other than `shown` holds the Seq-id `id`
    /// ([`ScopeDatabase::visit_holders`]). `Err`: the read of a header fails.
    pub(crate) fn holder_beside(
        &self,
        id: &crate::seqid::ParsedSeqId,
        shown: Option<u32>,
    ) -> Result<HolderBeside, crate::seqdb::SeqDbError> {
        let mut found = HolderBeside::None;
        let looked = self.visit_holders(id, shown, |oid, _| {
            found = HolderBeside::Sequence(oid);
            Ok(true)
        })?;
        Ok(if looked { found } else { HolderBeside::Unsure })
    }

    /// Calls `visit` with the OID and the header of each sequence of this database other than
    /// `shown` that holds the Seq-id `id`: an id of its handle, or one that NCBI's scope matches
    /// with it (`CSeq_id::Match`: the same accession and version with another name or none), of
    /// those that the lookup gives for `id` and for its keys in another letter case
    /// (`case_holders`), until `visit` gives `true`. `false` where the lookup does not open or
    /// fails. `Err`: the read of a header fails, or `visit`'s.
    pub(crate) fn visit_holders(
        &self,
        id: &crate::seqid::ParsedSeqId,
        shown: Option<u32>,
        mut visit: impl FnMut(
            u32,
            &crate::seqdb::SequenceHeader,
        ) -> Result<bool, crate::seqdb::SeqDbError>,
    ) -> Result<bool, crate::seqdb::SeqDbError> {
        use crate::algorithm::common::database::{header_holds_handle, header_holds_match};
        let Some(lookup) = self.lookup else {
            return Ok(false);
        };
        let oids = lookup.seqid_to_oids(id, true).and_then(|mut oids| {
            oids.extend(case_holders(lookup, id)?);
            Ok(oids)
        });
        // LOSAT's own lookup: its notes are no post of NCBI's (as in `serves_loading`).
        let _ = lookup.take_utf8();
        let Ok(oids) = oids else {
            return Ok(false);
        };
        let key = crate::seqid::mask_handle::mask_handle_key(id);
        for oid in oids.into_iter().filter(|&oid| Some(oid) != shown) {
            let header = self.seqdb.read_header(self.seqdb.ordinal_of(oid))?;
            let holds = match &key {
                Ok(Some(key)) => {
                    header_holds_handle(&header, key) || header_holds_match(&header, id)
                }
                _ => true,
            };
            if holds && visit(oid, &header)? {
                break;
            }
        }
        Ok(true)
    }

    /// The first of `oids`, other than `served`, whose header holds an id of the handle whose key
    /// is `key` (`seqid::mask_handle::mask_handle_key` of the Seq-id;
    /// `common::database::header_holds_handle`): none where the Seq-id has no handle of its own
    /// (`Ok(None)`), each of them where no pure key names it (`Err`, a `giim` id). `Err`: the
    /// read of a header fails.
    fn handle_holder(
        &self,
        key: &Result<Option<Vec<u8>>, crate::seqid::mask_handle::TreeHandle>,
        oids: impl IntoIterator<Item = u32>,
        served: Option<u32>,
    ) -> Result<Option<u32>, crate::seqdb::SeqDbError> {
        if matches!(key, Ok(None)) {
            return Ok(None);
        }
        for oid in oids.into_iter().filter(|&oid| Some(oid) != served) {
            let holds = match key {
                Ok(Some(key)) => crate::algorithm::common::database::header_holds_handle(
                    &self.seqdb.read_header(self.seqdb.ordinal_of(oid))?,
                    key,
                ),
                _ => true,
            };
            if holds {
                return Ok(Some(oid));
            }
        }
        Ok(None)
    }

    /// LOSAT's refusal of the dropped query whose Seq-id, or the Seq-align id of a sequence that
    /// its report shows (`asked`, [`AskedId`]), this database's data loader answers with what
    /// LOSAT cannot decide (`unsure`: [`found_dropped_query`]'s, in a run of `batches` searched
    /// query batches, which `Unsure::OtherBatch` names, and
    /// [`DroppedQueries::refuse_batch_loads`]'s).
    fn unsure_refusal(
        &self,
        asked: AskedId<'_>,
        unsure: Unsure,
        batches: usize,
        program: &str,
    ) -> anyhow::Error {
        let sequence = self.sequence;
        let opening = asked.opening();
        let found = match unsure {
            Unsure::Utf8(record) => {
                return anyhow::anyhow!(
                    "{opening} has a Seq-id for which NCBI BLAST+'s data loader reads the \
                     header of {name}, which holds a UTF8String: NCBI BLAST+ makes the XML2 and \
                     JSON reports (outfmt 13 to 16) of psiblast's and deltablast's FASTA queries \
                     against a database after it drops the query from its scope, and posts its \
                     warning of the UTF8String at that read unless the run has posted it before; \
                     this is not supported by LOSAT's {program}",
                    name = self.record_words(record)
                );
            }
            Unsure::LookupFails => format!("a {sequence} (the lookup of the id fails)"),
            // The words of that answer are those of every refusal of it (`UNSURE_FIND`).
            Unsure::KeptFind(oid) => format!(
                "the {sequence} {oid}, {}",
                crate::seqid::relation::UNSURE_FIND
            ),
            Unsure::OtherBatch(oid) => format!(
                "the {sequence} {oid}, {HOLDS_THE_ID}, in a run of {batches} query batches (NCBI \
                 BLAST+ can take that sequence for the id once another batch's search has found \
                 it)"
            ),
            Unsure::Unindexed(oid) => format!(
                "the {sequence} {oid} (NCBI BLAST+'s lookup of the id fails on a database without \
                 the accession table, but gives that sequence once the run has loaded it)"
            ),
            Unsure::Loaded(oid) => format!(
                "the {sequence} {oid}, {HOLDS_THE_ID}, and which the query's batch loads for its \
                 reports (NCBI BLAST+'s data loader gives a sequence that it has loaded for each \
                 id that it holds, before its lookup)"
            ),
            Unsure::DomainLoaded(oid) => format!(
                "the {sequence} {oid}, {HOLDS_THE_ID} (NCBI BLAST+'s scope asks the domain \
                 database's data loader first, which gives a sequence that the run's domain \
                 reports have loaded for each id that it holds, before its lookup)"
            ),
            Unsure::DomainReports(oid) => format!(
                "the {sequence} {oid}, {HOLDS_THE_ID} (NCBI BLAST+'s data loader gives a sequence \
                 that it has loaded for each id that it holds, before its lookup, and the run's \
                 domain reports load one for each of their Seq-align ids that the domain \
                 database's data loader does not give)"
            ),
        };
        anyhow::anyhow!(
            "{opening} has the Seq-id of {found}: NCBI BLAST+ makes the XML2 and JSON reports \
             (outfmt 13 to 16) of psiblast's and deltablast's FASTA queries against a database \
             after it drops the query from its scope, and can show that {sequence} {place}; \
             this is not supported by LOSAT's {program}",
            place = asked.shown_place()
        )
    }

    /// How LOSAT's refusals name the header record `record` of this database: `the <sequence>
    /// <OID>`, or where no OID names it, `SeqDb::record_name` and the words of its sequences.
    fn record_words(&self, record: crate::seqdb::VolumeRecord) -> String {
        match self.seqdb.record_oid(record) {
            Some(oid) => format!("the {} {oid}", self.sequence),
            None => format!("{}, a {}", self.seqdb.record_name(record), self.sequence),
        }
    }
}

/// [`ScopeDatabase::sequence`] of `-db`.
pub(crate) const DATABASE_SEQUENCE: &str = "database sequence";

/// [`ScopeDatabase::sequence`] of deltablast's domain database (`-show_domain_hits`).
pub(crate) const DOMAIN_DATABASE_SEQUENCE: &str = "domain database (-rpsdb) sequence";

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2310-2313
/// The query records of the batches before, which NCBI's scope keeps in outfmt 5 (the formatter
/// empties it after each batch, outfmt 5 excepted), that a run whose loop drops each batch's
/// records keeps for a later batch's reports (line RG item X7-2c, decision XT-X7-2c-3): BLASTN's
/// outfmt 5 against a database with streamed queries or a library caller's packed ones. A later
/// batch's report of a database sequence that the scope finds as such a query shows that query's
/// Bioseq (its id, title, length and letters,
/// `query_batch::GeneratedQueries::found_record`), whether the loop keeps the scope of the
/// batches read (`run.rs`'s `xml_scope`, where the database's prefetch can stop) or not (the
/// scope of a batch is then these records' and the batch's, [`EarlierQueries::scope_with`]): one
/// numbering, the run's input record numbers. When a batch's records are dropped (not the run's
/// last batch: a run of one batch keeps and looks up nothing), each record is kept only where the
/// database may hold one of its ids (`keep_batch`, [`database_may_hold`]); a sequence with the id
/// of a query not kept is one that the database does not hold, so no batch reports it. One store
/// for the ids that `-parse_deflines` read and the generated ones (`Query_N`).
#[derive(Debug, Default)]
pub(crate) struct EarlierQueries {
    /// The run's input record number of each record kept, ascending.
    numbers: Vec<usize>,
    /// The records kept, without the reader's messages.
    records: Vec<crate::record::FastaRecord>,
    /// The input length of each record kept (its letters are kept where a report reads them).
    lengths: Vec<usize>,
}

impl EarlierQueries {
    /// The lookup of the database `db` that decides which records a run keeps
    /// ([`database_may_hold`]): its LMDB files with the accession table only
    /// (`SeqidLookup::in_indexed_files`: a version 5 file without it, makeblastdb's default without
    /// `-parse_seqids`, whose Seq-align ids are `gnl|BL_ORD_ID|n`, holds no local id), none where
    /// its lookup files do not open ([`EarlierLookup::new`]).
    pub(crate) fn database_lookup(db: &crate::seqdb::SeqDb) -> EarlierLookup<'_> {
        EarlierLookup::new(
            db.seqid_lookup()
                .ok()
                .map(crate::seqdb::lookup::SeqidLookup::in_indexed_files),
        )
    }

    /// Keeps the records `records` of a batch whose records the loop drops (the first of them the
    /// run's input record `first`, their input lengths `lengths`) whose ids (`index_of_shown`'s:
    /// the ids that `-parse_deflines` read, else the generated local id) the database of `lookup`
    /// may hold ([`database_may_hold`], one id after another until one may be held; a generated
    /// id by its letters, [`database_may_hold_generated`]).
    pub(crate) fn keep_batch(
        &mut self,
        first: usize,
        records: &[crate::record::FastaRecord],
        lengths: &[usize],
        lookup: &EarlierLookup<'_>,
    ) {
        for (at, (record, &length)) in records.iter().zip(lengths).enumerate() {
            let held = match record.believed() {
                Some(believed) => believed.ids.iter().any(|id| database_may_hold(lookup, id)),
                None => database_may_hold_generated(lookup, &record.local_id),
            };
            if held {
                self.numbers.push(first + at);
                self.records.push(crate::record::FastaRecord {
                    warnings: Vec::new(),
                    ..record.clone()
                });
                self.lengths.push(length);
            }
        }
    }

    /// NCBI's scope of a batch's reports where the loop does not keep the scope of the batches
    /// read (`run.rs`'s `xml_scope`): the records kept and the batch's input records `batch`, the
    /// first of them the run's input record `first`, each numbered by its input record of the run
    /// (the records that it does not keep are those whose ids the database does not hold, so the
    /// scope finds no other query for a sequence that the database reports).
    pub(crate) fn scope_with(
        &self,
        first: usize,
        batch: &[crate::record::FastaRecord],
    ) -> crate::seqid::relation::QueryIndex {
        let kept = self
            .numbers
            .iter()
            .copied()
            .zip(self.records.iter().map(std::slice::from_ref));
        crate::blastinput::query_batch::index_of_numbered_records(
            kept.chain(std::iter::once((first, batch))),
        )
    }

    /// The records kept, in the order read.
    pub(crate) fn records(&self) -> &[crate::record::FastaRecord] {
        &self.records
    }

    /// The record kept of the run's input record `number` and its input length.
    pub(crate) fn record(&self, number: usize) -> Option<(&crate::record::FastaRecord, usize)> {
        let at = self.numbers.binary_search(&number).ok()?;
        Some((&self.records[at], self.lengths[at]))
    }

    /// The record kept that NCBI's scope finds by the Seq-align id of the reported sequence
    /// `subject` ([`found_index`]) and its input length.
    pub(crate) fn found(
        &self,
        subject: &ParsedSubject,
    ) -> Option<(&crate::record::FastaRecord, usize)> {
        let at = found_index(subject, &self.records)?;
        Some((&self.records[at], self.lengths[at]))
    }

    /// The number of records kept.
    #[cfg(test)]
    pub(crate) fn len(&self) -> usize {
        self.records.len()
    }
}

/// The lookup of a database that decides which records of the batches before a run keeps
/// ([`EarlierQueries::database_lookup`]), with its answer, asked once for the run, to whether a
/// lookup of a generated id can find a sequence at all (line RG item X7-2c, round P4b: the
/// lookups of each dropped query's id cost a run whose database holds none ~9,000 instructions a
/// query, NCBI nothing).
pub(crate) struct EarlierLookup<'d> {
    /// The lookup of the database's ids; `None` where its lookup files do not open.
    lookup: Option<crate::seqdb::lookup::SeqidLookup<'d>>,
    /// Whether a lookup of a generated id `lcl|Query_N` may find a sequence of the database
    /// (`SeqidLookup::may_find_generated_ids`; a failing question: it may, as a failing lookup).
    generated: bool,
}

impl<'d> EarlierLookup<'d> {
    /// The lookup `lookup` (`None`: lookup files that do not open), asked whether a lookup of a
    /// generated id may find a sequence.
    pub(crate) fn new(lookup: Option<crate::seqdb::lookup::SeqidLookup<'d>>) -> Self {
        let generated = lookup
            .as_ref()
            .is_none_or(|lookup| lookup.may_find_generated_ids().unwrap_or(true));
        Self { lookup, generated }
    }
}

/// Whether the database of `lookup` ([`EarlierQueries::database_lookup`]) may hold a sequence that
/// NCBI's scope finds as a query with the Seq-id `id` ([`EarlierQueries::keep_batch`]). Only a
/// generated id `lcl|Query_N` is looked up (`relation::generated_number`, any letter case): by
/// itself and by the holders of its key in upper case (`SeqidLookup::case_folded_oids`), as NCBI's
/// scope finds it in any case, and only where a lookup of a generated id may find a sequence at
/// all (`EarlierLookup::generated`, a necessary condition of a find: the same records kept); a
/// database whose files have no accession table holds none. Any other id may be held: BLASTN
/// streams no records whose ids `-parse_deflines` read (`run.rs`'s `x_reports_streamed`), and a
/// lookup of a text id by its key can miss a sequence for which NCBI's scope finds the query (a
/// query `gb||NAME` for a sequence `gb|ACC.1|NAME`, whose version 5 key is its accession; review
/// A2 of decision XT-X7-2c-3). An id whose lookup fails (a file that does not open or read) may be
/// held. LOSAT's own lookup: what it notes of the headers it reads is dropped.
pub(crate) fn database_may_hold(
    lookup: &EarlierLookup<'_>,
    id: &crate::seqid::ParsedSeqId,
) -> bool {
    let (Some(seqids), Some(_)) = (
        lookup.lookup.as_ref(),
        crate::seqid::relation::generated_number(id),
    ) else {
        return true;
    };
    if !lookup.generated {
        return false;
    }
    let held = seqids
        .seqid_to_oid(id)
        .and_then(|oid| Ok(oid.is_some() || !seqids.case_folded_oids(id)?.is_empty()))
        .unwrap_or(true);
    let _ = seqids.take_utf8();
    held
}

/// [`database_may_hold`] of the generated local id of a record read without `-parse_deflines`
/// (`believed::generated_ids` of its letters `local_id`), which makes the id only where the
/// database may hold a generated id: a run whose database holds none reads no file and makes no
/// id for each record it drops.
pub(crate) fn database_may_hold_generated(lookup: &EarlierLookup<'_>, local_id: &str) -> bool {
    if lookup.lookup.is_none()
        || crate::seqid::relation::generated_text_number(local_id.as_bytes()).is_none()
    {
        return true;
    }
    lookup.generated
        && crate::blastinput::fasta_reader::believed::generated_ids(local_id)
            .iter()
            .any(|id| database_may_hold(lookup, id))
}

/// Whether the scope of a batch's queries finds a query for the reported database sequence
/// `subject` by a generated id (`generated`, `query_batch::GeneratedQueries::found`), noted in
/// `seen` for the run's searched query `query` and the sequence's ordinal id `ordinal` where it
/// does and NCBI's scope at the batch's prefetch holds that query
/// (`GeneratedQueries::held_at_prefetch`: not a later batch's of outfmt 5, which the prefetch
/// looks up and loads, `common::database::PrefetchQueries::finds`) ([`FoundShown::note_generated_to`]:
/// the scope answers the id with that query, never with another sequence's Bioseq,
/// `common::database::ShownHolders::shown`): the first step of `check`, which BLASTP also takes
/// before it decides the holders of its reported subjects
/// (`blast_engine::report_prep::note_generated_ids`). Every find counts for the refusal (outfmt 5
/// refuses each: `XML_EFFECT`).
pub(crate) fn note_generated_find(
    seen: &mut FoundShown,
    subject: &ParsedSubject,
    (query, ordinal): (usize, u32),
    generated: &crate::blastinput::query_batch::GeneratedQueries<'_>,
) -> bool {
    note_generated_titled(
        seen,
        subject,
        (query, ordinal),
        generated,
        || true,
        NoteTo::Notes,
    )
    .is_some()
}

/// [`note_generated_find`] into the notes that `to` names (`check`, [`NoteTo`]), in a run whose
/// reports write the title of the found query's whole Bioseq where `titles_read`
/// ([`FoundWriters::reads_found_title`]; else the record is noted with the titles of its title,
/// [`QueryRecordRef::titles_read`]): `None` where the scope finds no query for `subject`. A query
/// that is not noted because LOSAT does not make its titles is refused: the reports would write
/// the sequence's own record in the place of the query that NCBI writes.
fn note_generated_titled(
    seen: &mut FoundShown,
    subject: &ParsedSubject,
    (query, ordinal): (usize, u32),
    generated: &crate::blastinput::query_batch::GeneratedQueries<'_>,
    titles_read: impl FnOnce() -> bool,
    to: NoteTo,
) -> Option<GeneratedNote> {
    let found = generated.found(subject)?;
    if !generated.held_at_prefetch(subject) {
        return Some(GeneratedNote::default());
    }
    let record = generated.found_record(found);
    let record = record.map(|(record, protein)| (record.titles_read(titles_read()), protein));
    let noted = seen.note_generated_to(
        to,
        (query, ordinal),
        record.map(|(record, _)| record),
        record.is_some_and(|(_, protein)| protein),
    );
    let source = record.and_then(|(record, _)| record.source);
    Some(GeneratedNote {
        noted,
        unmade: QuerySource::titles_refusal(source.map(|read| read.source)),
    })
}

/// What [`note_generated_titled`] noted of a query that the scope finds.
#[derive(Default)]
struct GeneratedNote {
    /// The notes hold the found query's Bioseq.
    noted: bool,
    /// LOSAT's reason, after "a PSSM query", where it does not make the titles of that whole
    /// Bioseq ([`QuerySource::titles`] `Err`).
    unmade: Option<&'static str>,
}

/// What the refusals of a sequence found by a generated id call that id: the local id that LOSAT
/// generates for a FASTA query read without `-parse_deflines` (`Query_N`), or the id of the PSSM
/// query of `-in_pssm` that a report shows as a local id (`lcl|myprot`).
pub(crate) const GENERATED_QUERY_ID: &str = "the id of a query (generated, or the PSSM's)";

/// LOSAT's refusal of the reported database sequence `subject` (OID `oid`) whose Seq-align id
/// NCBI's scope finds as the generated id of a query of the batch that reports it, where NCBI
/// does `effect` with it (`FoundWriters::generated_effect`).
pub(crate) fn generated_refusal(
    subject: &ParsedSubject,
    oid: crate::seqdb::Oid,
    program: &str,
    effect: &str,
) -> anyhow::Error {
    crate::algorithm::common::database::parsed_refusal(
        oid,
        &format!(
            "has the Seq-id {}, {GENERATED_QUERY_ID} in the query batch that reports it: NCBI \
             BLAST+ {effect}",
            String::from_utf8_lossy(&subject.alignment_fasta())
        ),
        program,
    )
}

/// How the run's scope of outfmt 5 finds an earlier batch's query, or several queries, for a
/// database sequence ([`earlier_batch_refusal`]).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum EarlierFind {
    /// By its Seq-align id, the id of a query read with `-parse_deflines` (`weak`: by LOSAT's
    /// weak keys, which NCBI's weak rule can take, surely or not: the words say "can match").
    SeqAlign { weak: bool },
    /// By its Seq-align id, the generated id of a query read without `-parse_deflines`
    /// ([`GENERATED_QUERY_ID`]).
    Generated,
    /// By its Seq-align id, or by its display id (`display`), the id of several queries read with
    /// `-parse_deflines` (`weak` as `SeqAlign`'s), of batches that the scope does not tell: the
    /// batch that reports the sequence may hold one of them or none ([`SEVERAL_QUERIES_EFFECT`],
    /// [`SEVERAL_DISPLAY_EFFECT`]).
    Several { display: bool, weak: bool },
}

/// LOSAT's refusal of the reported database sequence `subject` (OID `oid`) that the scope of the
/// call's outfmt 5, which NCBI keeps for the run, finds as a query of an earlier query batch
/// (`find`), beside a report whose scope holds one batch and shows the sequence itself
/// ([`EARLIER_BATCH_EFFECT`]; line RG item X7-2h, lead answers L17 and L18): the one text of the
/// refusal whatever the id that finds the query, until the call writes each format's own finds.
/// Of several queries ([`EarlierFind::Several`]), whose batches the scope does not tell, the text
/// names both outcomes of such a report ([`SEVERAL_QUERIES_EFFECT`], by the display id
/// [`SEVERAL_DISPLAY_EFFECT`]; lead decision ad-RG-XT-78).
pub(crate) fn earlier_batch_refusal(
    subject: &ParsedSubject,
    oid: crate::seqdb::Oid,
    program: &str,
    find: EarlierFind,
) -> anyhow::Error {
    let (line, id, of_line) = match find {
        EarlierFind::Several { display: true, .. } => {
            let mut display = Vec::new();
            if let Some(id) = subject.display_id() {
                crate::seqid::label::fasta(id, &mut display);
            }
            ("display id", display, " (the id of its description line)")
        }
        EarlierFind::SeqAlign { .. }
        | EarlierFind::Generated
        | EarlierFind::Several { display: false, .. } => {
            ("Seq-align id", subject.alignment_fasta(), "")
        }
    };
    let query = match find {
        EarlierFind::Generated => "the generated id of an earlier query batch's query",
        EarlierFind::SeqAlign { weak: false } => {
            "the id of an earlier query batch's query read with -parse_deflines"
        }
        EarlierFind::SeqAlign { weak: true } => {
            "which NCBI BLAST+'s scope can match weakly to the id of an earlier query batch's \
             query read with -parse_deflines"
        }
        EarlierFind::Several { weak: false, .. } => {
            "the id of several queries of the run read with -parse_deflines"
        }
        EarlierFind::Several { weak: true, .. } => {
            "which NCBI BLAST+'s scope can match weakly to the ids of several queries of the run \
             read with -parse_deflines"
        }
    };
    let effect = match find {
        EarlierFind::SeqAlign { .. } | EarlierFind::Generated => EARLIER_BATCH_EFFECT,
        EarlierFind::Several { display: false, .. } => SEVERAL_QUERIES_EFFECT,
        EarlierFind::Several { display: true, .. } => SEVERAL_DISPLAY_EFFECT,
    };
    let reason = format!(
        "has the {line} {}{of_line}, {query}: NCBI BLAST+ {effect}",
        String::from_utf8_lossy(&id)
    );
    // A find by a generated id: that report alone shows the sequence itself. By the Seq-align id,
    // outfmt 5 alone writes the find of the run's scope and a report of one batch's that of its
    // batch, or the sequence itself, which the call's walks then note apart
    // (`common::database::run_scope_refusal`, [`per_format`]). By the display id, the report alone
    // may refuse several queries (where NCBI's walk does not determine the batch's first added).
    match find {
        EarlierFind::Generated => {
            crate::algorithm::common::database::interim_refusal(oid, &reason, program)
        }
        EarlierFind::Several { display: true, .. } => {
            crate::algorithm::common::database::parsed_refusal(oid, &reason, program)
        }
        EarlierFind::SeqAlign { .. } | EarlierFind::Several { display: false, .. } => {
            crate::algorithm::common::database::run_scope_refusal(oid, &reason, program)
        }
    }
}

/// Whether `error` is LOSAT's refusal of a find by a Seq-id that `-parse_deflines` read in a walk of
/// formats of the run's scope and of one batch's (`common::database::run_scope_refusal`,
/// `as_run_scope_refusal`): the call's later
/// walks note each scope's finds apart ([`per_format`], `FoundWriters::split`).
fn is_run_scope(error: &anyhow::Error) -> bool {
    error
        .downcast_ref::<crate::algorithm::common::database::ParsedRefusal>()
        .is_some_and(crate::algorithm::common::database::ParsedRefusal::of_run_scope)
}

/// Whether `error` is LOSAT's refusal of a find of an earlier batch's query by its generated id
/// beside outfmt 5
/// ([`earlier_batch_refusal`], `common::database::interim_refusal`): the format's command line
/// alone shows the sequence itself there, so where the call fails (`FailsCall`) its error is that
/// of the first format whose command line alone refuses, this refusal only where none does
/// ([`per_format`], [`refuse_pairwise_formats`]; lead answer Q1, review RV2H-2 N3).
pub(crate) fn is_interim(error: &anyhow::Error) -> bool {
    error
        .downcast_ref::<crate::algorithm::common::database::ParsedRefusal>()
        .is_some_and(crate::algorithm::common::database::ParsedRefusal::interim)
}

#[cfg(test)]
#[path = "query_bioseq_tests.rs"]
mod tests;
