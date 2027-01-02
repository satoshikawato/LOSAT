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

use crate::blastinput::fasta_reader::believed::BelievedIds;
use crate::blastinput::query_batch::BatchOfFind;
use crate::report::db_subject::ParsedSubject;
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
    /// The query record `record` as the FASTA reader read it.
    pub fn of(record: &'r crate::record::FastaRecord) -> Self {
        QueryRecordRef {
            believed: record.believed(),
            local_id: &record.local_id,
            title: &record.title,
            length: record.seq().len(),
            letters: record.seq(),
            source: None,
        }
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
    /// report: `report::shown_bioseq::FoundBioseq`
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
    /// them ([`SpanHolders`]), made at the span's first sequence that a query holds and read on as
    /// a later batch's caller has more of them (the scope of the run in outfmt 5), so that a span
    /// walks each query once; read again from the first by a walk that reads the call's batches
    /// again.
    holders: rustc_hash::FxHashMap<std::ops::Range<usize>, SpanHolders>,
    /// The Bioseqs made, by searched query (`None`: one whose tabular ids LOSAT refuses, or whose
    /// own ids are replaced in the tables where LOSAT does not make its titles), by a walk that
    /// does not read the titles that LOSAT does not make
    /// ([`QueryRecordRef::reads_unmade_titles`]).
    made: rustc_hash::FxHashMap<usize, Option<Arc<FoundBioseq>>>,
    /// The run's first reports of the sequences that the scope finds as queries
    /// ([`FirstReports`]), noted by [`check`] and read by [`FoundShown::several_span`].
    first_reports: FirstReports,
    /// Whether NCBI writes the description line of the pair that the caller checks now
    /// ([`FoundShown::line_written`]).
    line_written: Option<bool>,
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
/// [`FoundShown::several_span`] takes the span that the scope holds at that report. Not by the
/// ordinal: deltablast's `-show_domain_hits` adds the domain database to the same scope, and its
/// sections' reports look up the domain database's sequences, whose ordinals are that database's
/// (a domain hit whose id a query has keeps the `-db` sequence of the same ordinal from its own
/// first lookup; NCBI BLAST+ 2.17.0 probe `a1_it2_sdh` of `m90/fx2011ac/r44`, row
/// `db.b5psi.dl.cdd0.it2`), and two ordinals of one Seq-id share the scope's entry.
/// One record per run: blastp's calls carry it from call to call (`RunRecords::first_reports`),
/// the other programs' walks hold one [`FoundShown`] for their run's batches.
#[derive(Clone, Debug, Default)]
pub(crate) struct FirstReports {
    first: rustc_hash::FxHashMap<u64, usize>,
    /// By the display id's own key (`ReportedKeys::display`), the holder ([`SpanHolders`]) that
    /// the run's scope found for a `-subject` record's display id at the first reported pair
    /// whose walk found one ([`FoundShown::note_described`] under [`OfSeveral::Refused`]): NCBI
    /// keeps the one scope of a `-subject` run over its batches, and with it what the first
    /// lookup of the id resolved. A pair whose walk found no query is not kept. A database
    /// search's description lines keep none here: their scope holds one batch.
    described: rustc_hash::FxHashMap<u64, FirstDescribed>,
}

/// The holder found at the first reported pair for a display id ([`FirstReports::described`]).
#[derive(Clone, Copy, Debug)]
struct FirstDescribed {
    holder: usize,
    /// Whether the id finds the holder weakly.
    weak: bool,
    /// Whether NCBI surely wrote the line of a pair that found the holder
    /// ([`FoundShown::line_written`]): the line alone looks the id up.
    written: bool,
}

impl FirstReports {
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
    /// walk of all pairs ([`ScopeNotes::finds_in`]).
    by_ordinal: rustc_hash::FxHashMap<u32, FoundQueries>,
    /// By the searched query of the run and the ordinal id of a reported sequence whose display
    /// id (not its Seq-align id) the scope of that query finds as a query: that query's Bioseq,
    /// whose title the sequence's description line writes ([`FoundShown::note_described`], line
    /// RG item X7-3). Apart from `pairs` and `by_ordinal`: the sequence's heading, `Length=`,
    /// rows and loads stay its own.
    described: rustc_hash::FxHashMap<(usize, u32), Arc<FoundBioseq>>,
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
    /// counts and checks: `blastp::blast_engine`'s record sets).
    pub(crate) fn keeps_scopes_apart(&self) -> bool {
        self.run_notes.is_some()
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

    /// Whether the notes have a find or a described line for a report to read: where they have
    /// none, [`FoundShown::numbered_from`] gives the empty view.
    fn shows_any(&self) -> bool {
        let any = |notes: &ScopeNotes| !notes.is_empty() || notes.describes_any();
        any(&self.notes) || self.run_notes.as_deref().is_some_and(any)
    }

    /// The notes, with the run's searched query `first` of the call's first, as a call keeps them
    /// from its prefetch to its reports: none where [`FoundShown::numbered_from`] would give the
    /// empty view.
    pub fn kept_from(self, first: usize) -> Option<Box<(Self, usize)>> {
        self.shows_any().then(|| Box::new((self, first)))
    }

    /// The view of a call whose queries are the run's searched queries from `first`: of these
    /// finds, and of the description lines that write a found query's title
    /// ([`FoundFrom::described_query`], which a run with no find may hold alone).
    pub fn numbered_from(&self, first: usize) -> FoundFrom<'_> {
        FoundFrom {
            seen: self.shows_any().then_some(self),
            first,
            end: usize::MAX,
            scope: crate::blastinput::query_batch::QueryScopeSpan::Batch,
        }
    }

    /// Whether the scope of some query of the run finds a query for the database sequence
    /// `ordinal` (a noted pair of any query, by either kind of id): NCBI's data loader may then
    /// not load it, so the lines of its record may not hold ids for others
    /// (`common::database::ShownHolders::shown`; the tests' view).
    #[cfg(test)]
    pub fn finds(&self, ordinal: u32) -> bool {
        self.finds_in(0..usize::MAX, ordinal)
    }

    /// Whether the scope of some searched query of the run in `queries` finds a query for the
    /// database sequence `ordinal` (a noted pair, by either kind of id): for a batch's searched
    /// queries, whether the batch's scope finds one before NCBI's BLAST database data loader is
    /// asked (the tests' view).
    #[cfg(test)]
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
            (span, known),
            (record, &no_skipped),
            protein,
        )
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
        (span, known): (std::ops::Range<usize>, std::ops::Range<usize>),
        (record, skipped): (
            impl Fn(usize) -> Option<QueryRecordRef<'r>>,
            &SkippedOf<'_, 'r>,
        ),
        protein: bool,
    ) -> Result<(), NotNoted> {
        let first = span.start;
        let (holder, weak) = self.span_holder(
            span,
            known.clone(),
            (&record, skipped),
            |holders| (holders.found(keys), reported),
        )?;
        if expected_weak.is_some_and(|scope_weak| scope_weak != weak) {
            return Err(NotNoted::NoHolder);
        }
        let own_by_repeat = match repeat {
            Some(scope) if holder != query => {
                self.own_id_holder(query, scope, known, (&record, skipped))? == holder
            }
            _ => false,
        };
        let record = |holder| holder_record(holder, first, &record, skipped);
        let made = self.holder_bioseq((holder, weak), reported, &record, protein)?;
        self.notes.add_pair(query, ordinal, made);
        if own_by_repeat {
            self.notes.own_by_repeat.insert((query, ordinal));
        }
        Ok(())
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
            &SkippedOf<'_, 'r>,
        ),
    ) -> Result<usize, NotNoted> {
        let own = record(query)
            .and_then(|query| query.believed)
            .ok_or(NotNoted::NoHolder)?;
        self.span_holders(span, known, (record, skipped))?
            .first_added(&own.best, (record, skipped))
            .ok_or(NotNoted::NoHolder)
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:433, 497-498
    /// Notes the query of `span` whose Bioseq NCBI's scope finds by the display id of the reported
    /// sequence `subject` (`ordinal`, reported by the searched query `query`; its scope keys
    /// `keys`, `ParsedSubject::reported_keys`; `span`, `known`, `record` and `protein` as
    /// [`FoundShown::note_found`]'s): the description line (outfmt 0 to
    /// 4) looks its title up again by that id and writes that query's title, the line's id and
    /// the sequence's heading, `Length=` and rows staying the sequence's own (line RG item X7-3,
    /// [`FoundFrom::described_query`]). The query may be a record of the span's scope that a
    /// `-query_loc` range skips (`skipped`, `SeenRun::skipped`): NCBI's scope holds it as a
    /// searched one, and the line writes its title (item X7-3 b-6b, probe `b6b/pr`). Not where the display id is the Seq-align id's
    /// (`ParsedSubject::display_other_id`), where the scope finds the Seq-align id itself (the
    /// found query is then written whole, [`FoundFrom::of`]), nor where it does not note a
    /// Seq-align id's find ([`NotNoted`]: several queries under [`OfSeveral::Refused`], a weak
    /// find that NCBI's exact rule does not surely take; several under `several`
    /// [`OfSeveral::FirstAdded`] give the first added, item b5-2 of line RG-KB). A `-subject`
    /// record's (`several` [`OfSeveral::Refused`]) is not noted either where the scope found
    /// another query for the display id at an earlier pair of the run
    /// (`FirstReports::described`) whose line NCBI may not have written: where it wrote the line
    /// ([`Self::line_written`]), its scope keeps that query for the later pairs. Noted into the
    /// notes that `to` names ([`NoteTo`]).
    pub(crate) fn note_described<'r>(
        &mut self,
        (query, ordinal): (usize, u32),
        (subject, keys): (&ParsedSubject, &crate::seqid::relation::ReportedKeys),
        (span, known): (std::ops::Range<usize>, std::ops::Range<usize>),
        (record, skipped): (
            impl Fn(usize) -> Option<QueryRecordRef<'r>>,
            &SkippedOf<'_, 'r>,
        ),
        protein: bool,
    ) -> Result<(), NotNoted> {
        let Some(display) = subject.display_other_id() else {
            return Err(NotNoted::NoHolder);
        };
        if self.notes.pairs.contains_key(&(query, ordinal)) {
            return Err(NotNoted::NoHolder);
        }
        let first = span.start;
        let (mut holder, mut weak) =
            self.span_holder(span, known, (&record, skipped), |holders| {
                (holders.display_found(keys), display)
            })?;
        if let Some(&key) = keys.display.first() {
            let written = self.line_written == Some(true);
            let kept = self.first_reports.described.entry(key);
            let kept = kept.or_insert(FirstDescribed {
                holder,
                weak,
                written,
            });
            if kept.holder == holder {
                kept.written |= written;
            } else if kept.written {
                (holder, weak) = (kept.holder, kept.weak);
            } else {
                return Err(NotNoted::NoHolder);
            }
        }
        let record = |holder| holder_record(holder, first, &record, skipped);
        let made = self.holder_bioseq((holder, weak), display, &record, protein)?;
        self.notes.described.insert((query, ordinal), made);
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
    /// not hold the whole span, the scope finds no single query, or the query it finds is a
    /// searched one past the skipped records that the holders hold
    /// ([`SpanHolders::found_holder`]). A find of several records gives the first added under
    /// `several` [`OfSeveral::FirstAdded`], and under [`OfSeveral::Refused`] where the searched
    /// queries alone do not give several.
    fn span_holder<'r, 'i>(
        &mut self,
        span: std::ops::Range<usize>,
        known: std::ops::Range<usize>,
        (record, skipped): (
            &impl Fn(usize) -> Option<QueryRecordRef<'r>>,
            &SkippedOf<'_, 'r>,
        ),
        find: impl Fn(
            &crate::seqid::relation::QueryIndex,
        ) -> (
            Option<crate::seqid::relation::Found>,
            &'i crate::seqid::model::ParsedSeqId,
        ),
    ) -> Result<(usize, bool), NotNoted> {
        use crate::seqid::relation::Found;
        let holders = self.span_holders(span, known, (record, skipped))?;
        // A query found weakly is written as one found by its own id where NCBI's exact rule of
        // the pair takes it, else LOSAT keeps its refusal (decision XT-X7-2b-2).
        match find(&holders.index) {
            (Some(Found::Query { item, weak }), _) => holders
                .found_holder(item)
                .map(|holder| (holder, weak))
                .ok_or(NotNoted::NoHolder),
            // Several records of the span's scope (a query file that repeats an id): NCBI's scope
            // finds the first added (decision XT-X7-2g, settled by item b5-2 of line RG-KB),
            // which `SpanHolders::first_added` gives where it is determined; a `-subject`
            // record's stays refused where several searched queries hold the id
            // (`OfSeveral::Refused`).
            (Some(Found::Several { weak }), id)
                if !matches!(
                    find(&holders.searched_alone(record).index).0,
                    Some(Found::Several { .. })
                ) =>
            {
                holders
                    .first_added(id, (record, skipped))
                    .map(|item| (item, weak))
                    .ok_or(NotNoted::NoHolder)
            }
            _ => Err(NotNoted::NoHolder),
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
            &SkippedOf<'_, 'r>,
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

    /// The queries among which NCBI's scope takes what the reported keys `keys` find in `span`
    /// (as [`Self::span_find`] reads it): `span` itself, but where those queries find several
    /// records weakly (`Found::Several { weak: true }`, the versions of an unversioned id), the
    /// queries that the scope holds at the sequence's first lookup ([`FirstReports`]: from the
    /// span's first to the end of the batch of `first`, the run's first searched query whose report
    /// holds the sequence; `batch_span_of`, `QueryScopes::batch_span_of`), in which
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
    fn several_span<'r>(
        &mut self,
        (span, first): (std::ops::Range<usize>, usize),
        known: std::ops::Range<usize>,
        (record, skipped): (
            &impl Fn(usize) -> Option<QueryRecordRef<'r>>,
            &SkippedOf<'_, 'r>,
        ),
        batch_span_of: impl Fn(usize) -> std::ops::Range<usize>,
        keys: &crate::seqid::relation::ReportedKeys,
    ) -> std::ops::Range<usize> {
        use crate::seqid::relation::Found;
        let found = self.span_find(span.clone(), known, (record, skipped), |holders| {
            holders.found(keys)
        });
        if !matches!(found, Ok(Some(Found::Several { weak: true }))) {
            return span;
        }
        FirstReports::held_span(first, span, batch_span_of)
    }

    /// Notes that the searched query `query` reports the sequence whose reported keys are `keys`
    /// ([`FirstReports::noted`]); returns the run's first searched query that reports it.
    fn first_report(&mut self, keys: &crate::seqid::relation::ReportedKeys, query: usize) -> usize {
        self.first_reports.noted(keys, query)
    }

    /// The run's first reports noted so far ([`FirstReports`]), which a caller whose calls each
    /// hold a [`FoundShown`] of their own carries to the next call ([`Self::with_first_reports`]).
    pub(crate) fn first_reports(&self) -> &FirstReports {
        &self.first_reports
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:498, 686-700, 853
    /// Whether every report of the call that writes description lines writes that of the pair
    /// checked next, or none does (`x_pairwise_par::described_subjects`): the line alone looks the
    /// title up by the display id, so the scope of a `-subject` run keeps what the first written
    /// line found, and a pair without a line looks nothing up. `None`, unless a caller says so,
    /// where it is not known (BLASTN's lists are not finished at its check) or the reports differ.
    pub(crate) fn line_written(&mut self, written: Option<bool>) {
        self.line_written = written;
    }

    /// Takes the run's first reports noted by the calls before (`first_reports` of the last).
    pub(crate) fn with_first_reports(&mut self, first_reports: FirstReports) {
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
            &SkippedOf<'_, 'r>,
        ),
    ) -> Result<&mut SpanHolders, NotNoted> {
        if span.start < known.start || span.end > known.end {
            return Err(NotNoted::NoHolder);
        }
        Ok(self
            .holders
            .entry(span.clone())
            .or_insert_with(|| SpanHolders::from(span.start))
            .read(span, (record, skipped)))
    }

    /// The Bioseq of the query `holder` (`span_holder`'s number, `record(holder)` its record) that
    /// the scope finds for the reported id `reported` (`weak`: weakly), made once per query: `Err` where a weak or name-only find is
    /// not one that NCBI's exact rule surely takes, or LOSAT refuses the query's tabular ids, or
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
        if !holder_taken(weak, reported, found.believed) {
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

/// The queries of a scope's span as NCBI's scope finds them (`seqid::relation::QueryIndex`),
/// numbered by their place in the order that NCBI's reader adds them to the scope (`index`;
/// `holders` gives the holder of each place): the searched ones, read from the span's first as
/// far as the callers have them (`read`), and the records of the span's scope that a
/// `-query_loc` range skips (`SeenRun::skipped`), each added where the reader reads it, after the
/// searched queries before it in the input (`SkippedRecord::after`). NCBI's reader adds every
/// record to its scope (`blast_fasta_input.cpp:395`) before it throws for a range that starts
/// past the record's end (`blast_fasta_input.cpp:450-453`), which the batch's loop passes over
/// (`blast_input.cpp:153-155`): a description line's lookup by a display id finds a skipped
/// record (line RG item X7-3 b-6b), and of several records that hold an id the scope finds the
/// first added, skipped or searched (`first_added`). Cloned with the call's noted Bioseqs
/// (`FoundShown`), as deltablast's batch prefetch asks a later call's finds and puts them back
/// (`ListedTitles::seen_state`).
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
    /// How many of the span's skipped records (`SeenRun::skipped`, in their order) `read` has
    /// added, and whether any is left to add: also where the producer gives those of the batches
    /// read so far alone (`SpanSkipped::covers`), which it is asked again after `read` reads
    /// more queries.
    skipped_added: usize,
    skipped_left: bool,
    /// The searched query from which the span's scope may hold skipped records that `read` did
    /// not add (`SpanSkipped::covers`).
    skipped_through: usize,
    /// The handles of the ids of the places added so far (`first_added`), made by the first
    /// lookup whose keys find several of them, and made again after `read` adds more. A plain
    /// field that `first_added` lends to the scope's rule as its cell: the report's threads
    /// share `FoundShown`, which a `OnceCell` would keep from being `Sync`.
    handles: Option<crate::seqid::relation::AddedHandles>,
}

impl SpanHolders {
    /// The holders of a span from its first searched query `first`, none read yet.
    fn from(first: usize) -> Self {
        Self {
            index: crate::seqid::relation::QueryIndex::default(),
            holders: Vec::new(),
            first,
            next: first,
            skipped_added: 0,
            skipped_left: true,
            skipped_through: 0,
            handles: None,
        }
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_fasta_input.cpp:395
    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_fasta_input.cpp:450-453
    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_input.cpp:153-155
    /// Reads the queries of `span` from the next one not read, as far as `record` gives them (to
    /// the end of the caller's batch), each after the skipped records of the span's scope that
    /// come before it (`skipped`), and then those that come before the next query: in outfmt 5's
    /// scope of the run, a later batch's call reads that batch's queries into the holders that
    /// the batches before read.
    fn read<'r>(
        &mut self,
        span: std::ops::Range<usize>,
        (record, skipped): (
            &impl Fn(usize) -> Option<QueryRecordRef<'r>>,
            &SkippedOf<'_, 'r>,
        ),
    ) -> &mut Self {
        let mut skipped_records = None;
        let read_before = (self.next, self.holders.is_empty());
        for h in self.next.max(span.start)..span.end {
            let Some(found) = record(h) else {
                break;
            };
            self.add_skipped(h - self.first, skipped, &mut skipped_records);
            self.add(h, found);
            self.next = h + 1;
        }
        // Nothing more read since the last call: the skipped records are those added then.
        if read_before == (self.next, false) {
            return self;
        }
        self.add_skipped(self.next - self.first, skipped, &mut skipped_records);
        self
    }

    /// Adds the skipped records of the span's scope (`skipped`, fetched into `records` at the
    /// first that is due) that the reader reads before the searched query `due` of the span
    /// (`SkippedRecord::after` not above it), from the first not added.
    fn add_skipped<'r>(
        &mut self,
        due: usize,
        skipped: &SkippedOf<'_, 'r>,
        records: &mut Option<SpanSkipped<'r>>,
    ) {
        if !self.skipped_left {
            return;
        }
        let records = records.get_or_insert_with(|| skipped(self.first));
        // The most that a call of the span's gave: a later batch's caller that holds the records
        // of its own batch alone gives none of the span's (`SpanSkipped::default`).
        self.skipped_through = self
            .skipped_through
            .max(self.first.saturating_add(records.covers));
        while let Some(next) = records.records.get(self.skipped_added) {
            if next.after > due {
                return;
            }
            self.add(SKIPPED_HOLDER.saturating_add(next.number), next.record);
            self.skipped_added += 1;
        }
        self.skipped_left = records.covers != usize::MAX;
    }

    /// The holders without the skipped records: the searched queries read so far.
    fn searched_alone<'r>(&self, record: &impl Fn(usize) -> Option<QueryRecordRef<'r>>) -> Self {
        let mut searched = SpanHolders::from(self.first);
        for place in 0..self.holders.len() {
            let holder = self.holder(place);
            if holder >= SKIPPED_HOLDER {
                continue;
            }
            if let Some(found) = record(holder) {
                searched.add(holder, found);
            }
        }
        searched
    }

    /// Adds the record `found` of the holder `holder` at the next place.
    fn add(&mut self, holder: usize, found: QueryRecordRef<'_>) {
        let place = self.holders.len();
        for id in found.believed.iter().flat_map(|believed| &believed.ids) {
            self.index.add(place, id);
        }
        self.holders.push(holder);
        self.handles = None;
    }

    /// The holder at the place `place` of `index`.
    fn holder(&self, place: usize) -> usize {
        self.holders[place]
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_fasta_input.cpp:450-453
    /// The holder at the place `place` of `index` that the span's scope surely finds there:
    /// `None` for a searched query past the skipped records that the holders hold
    /// (`skipped_through`; line RG-KB item b-6b-L2: outfmt 5's scope of the run holds later
    /// batches' skipped records too, and one that holds the id may come before it). The one
    /// filter of a single holder and of the first added of several (`first_added`; review rv_b57
    /// LOW-1 of item b5-2).
    fn found_holder(&self, place: usize) -> Option<usize> {
        let holder = self.holder(place);
        (holder >= SKIPPED_HOLDER || holder < self.skipped_through).then_some(holder)
    }

    /// The holder that NCBI's scope finds for `id` where the keys of the span's records find
    /// several (a query file that repeats an id, read with `-parse_deflines`): its reader adds
    /// the records to the scope one by one, in the input's order, the skipped ones too, and the
    /// scope finds the first added that holds the id's own handle, else the first added of the
    /// weak handle that NCBI's walk of its set takes (`QueryIndex::first_added`, the rule that
    /// `blast_formatter`'s query Bioseqs follow; probe `m53/b5` of line RG-KB item b-5: the first
    /// record's title and letters, rc 0). `None` where that walk ends at two records (NCBI's
    /// choice follows the addresses of their records), and where it would be a searched query
    /// past the skipped records that the holders hold (`found_holder`).
    fn first_added<'r>(
        &mut self,
        id: &crate::seqid::model::ParsedSeqId,
        (record, skipped): (
            &impl Fn(usize) -> Option<QueryRecordRef<'r>>,
            &SkippedOf<'_, 'r>,
        ),
    ) -> Option<usize> {
        let handles = self
            .handles
            .take()
            .map_or_else(std::cell::OnceCell::new, std::cell::OnceCell::from);
        let skipped_records = if self.skipped_added == 0 {
            Vec::new()
        } else {
            skipped(self.first).records
        };
        let ids_of = |place: usize| {
            let holder = self.holder(place);
            let found = match holder.checked_sub(SKIPPED_HOLDER) {
                None => record(holder),
                Some(n) => skipped_records
                    .binary_search_by_key(&n, |skipped| skipped.number)
                    .ok()
                    .map(|at| skipped_records[at].record),
            };
            found
                .and_then(|found| found.believed)
                .into_iter()
                .flat_map(|believed| &believed.ids)
        };
        let places = self.holders.len();
        let found = self
            .index
            .first_added(
                (&crate::seqid::relation::OwnKeys::of(id), id),
                &handles,
                || (0..places).flat_map(move |place| ids_of(place).map(move |id| (place, id))),
                ids_of,
            )
            .and_then(|place| self.found_holder(place));
        self.handles = handles.into_inner();
        found
    }
}

/// The record of the holder `holder` of the span whose first searched query is `first`
/// (`SpanHolders`): a searched query's (`record`) or a skipped record's (`skipped`).
fn holder_record<'r>(
    holder: usize,
    first: usize,
    record: &impl Fn(usize) -> Option<QueryRecordRef<'r>>,
    skipped: &SkippedOf<'_, 'r>,
) -> Option<QueryRecordRef<'r>> {
    match holder.checked_sub(SKIPPED_HOLDER) {
        None => record(holder),
        Some(n) => skipped(first)
            .records
            .into_iter()
            .find_map(|skipped| (skipped.number == n).then_some(skipped.record)),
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
    /// subject's gives `@SQ LN:` its length (`target_letters`: `SQ` without `SR`).
    Sam { target_letters: bool },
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

/// Whether `program`'s rows of a reported sequence whose Bioseq the scope finds as a query read
/// that query's letters (`FoundBioseq::letters`, line RG item X7-2b: psiblast's and deltablast's,
/// whose driver is BLASTP's, `blastp::blast_engine::report_prep::HeldLetters`), so its reports
/// write the query's Bioseq ([`FoundWriters::writes_found`]). The reports of every other program
/// write each sequence as itself and ask no find.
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
            FoundWriter::Sam { target_letters } => target_letters,
            FoundWriter::TaxReport | FoundWriter::Annots | FoundWriter::SubjectArchive => false,
        })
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
    /// (`FoundShown::several_span`, decision KB-84-2011-B1; line RG-XT item X7-2d,
    /// `blastp::blast_engine::psi_round::SubjectKeys::letters`), so a call that makes one writes
    /// these finds as any other call. The callers add the run's conditions
    /// (`-query_loc`, the taxonomy database's texts of a load). The verdict is the AND of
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
    /// The pairwise report (outfmt 0) and the query-anchored formats (outfmt 1 to 4) of psiblast and
    /// deltablast (the hits of every other program are their own records) write a
    /// reported sequence whose Bioseq the scope finds as a query from that query's Bioseq (line RG
    /// item X7-3: NCBI's formatter reads the found Bioseq for the description line, the
    /// heading, `Length=` and the rows; in outfmt 1 to 4 `CAlnVec` reads its letters,
    /// `x_FillSeqid` labels its rows by its Seq-ids and a query's own Bioseq takes the query's row):
    /// psiblast's and deltablast's (`report::pairwise::FoundRecords`, which
    /// `blastp::blast_engine::report_prep::HeldLetters` keeps beside the found letters and own
    /// pairs, read by `blastp::blast_engine::anchored::AnchoredSequences` too). Their description
    /// tables in outfmt 1 to 4 are the pairwise report's.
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
    /// A program whose hits are their own records (every one but psiblast and deltablast) asks this
    /// of no call. psiblast's and deltablast's walk leaves such a sequence out
    /// (`db_subject::CallReads::found`), and their next or saved PSSM takes the found query's letters
    /// without a load (line RG-XT item X7-2d, `blastp::blast_engine::psi_round::SubjectKeys::letters`), so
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

    /// Whether the report `writer` alone writes the found query's Bioseq ([`Self::writes_found`]
    /// of the one-writer set, line RG item X7-2h): [`Self::shows_one`]'s letter-reading arm.
    pub(crate) fn writes_one(&self, writer: &FoundWriter<'_>) -> bool {
        self.writes_here() && Self::in_written_family(writer)
    }

    /// The program's side of [`Self::writes_found`]: it writes every find
    /// ([`WrittenFinds::All`]) and its rows read the found query's letters.
    fn writes_here(&self) -> bool {
        self.finds == WrittenFinds::All && rows_read_found(self.program)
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

/// The refusals behind a reference.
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
/// format that fails alone (`FailsAlone`, LOSAT Web's) leaves the others to write.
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
/// line alone does: those of a check that takes the batch's loads, so that it is not
/// asked again for each format (line RG item X7-2h, review RV2H-1 A3). The first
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
///    queries, item b5-2 of line RG-KB) and the live formats keep both scopes, the walks from
///    here note each scope's finds apart (`FoundWriters::split`, [`FoundShown::run_notes`];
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
/// its first (BLASTP's call of several batches) starts the scopes'
/// reading over; a walk of one batch reads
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
///   3) TBLASTX reads the real query's letters; `sframe` and `frames` in
///   TBLASTX and TBLASTN compute the frame from `FoundBioseq::length`.
///
/// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:900-1085
pub(crate) fn tabular_shows(
    spec: Option<&crate::report::tabular::TabularSpec>,
    program: crate::blastinput::app::Program,
) -> bool {
    use crate::blastinput::app::Program;
    use crate::report::tabular::TabularField::*;
    let Some(spec) = spec else {
        // `6 qaccver saccver pident length mismatch ...`: BLASTN alone does not read letters.
        return program == Program::Blastn;
    };
    if spec.kind == crate::report::tabular::TabularKind::TaxReport {
        return true;
    }
    if program == Program::Blastx {
        return !spec.opens_counts(&1);
    }
    let reads_letters = spec.has_any(&[SubjectSeq, Positives, PercentPositives, Btop])
        || match program {
            Program::Blastn => {
                spec.has(QuerySeq)
                    && spec.has_any(&[Mismatches, PercentIdentical, NumIdentical])
            }
            _ => {
                spec.has_any(&[Mismatches, PercentIdentical, NumIdentical])
                    || (program == Program::Tblastn && spec.has(QuerySeq))
            }
        };
    !reads_letters
}

/// What `check` reads of a run besides the sequence: whether the run's conditions apart from its
/// reports let them show NCBI's bytes for a sequence that the scope finds as a query by its
/// `-parse_deflines` id (`can_show`: no `-query_loc` range, and in a run that loads such a
/// sequence no text that the taxonomy database writes at a load,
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
/// `ranges` ([`compare_found_letters`]; [`NOT_COMPARED`] where the found query's molecule is not the
/// sequence's), for a sequence found by a generated id.
pub(crate) struct SeenRun<'s, 'r> {
    pub can_show: bool,
    pub known: std::ops::Range<usize>,
    pub record: &'s dyn Fn(usize) -> Option<QueryRecordRef<'r>>,
    /// By the first searched query of a span (`QueryScopes::span_of`), the input records of the
    /// span's scope that a `-query_loc` range skips (`seq_range::cut_queries`), in their order,
    /// each with its number among the run's input records and its place among the searched
    /// queries ([`SkippedRecord`]): NCBI's scope holds them, and a description line's lookup by a
    /// display id finds them (`FoundShown::note_described`; line RG item X7-3 b-6b), the first
    /// added of several records too (`SpanHolders::first_added`). [`no_skipped`] where the run skips
    /// none or its reports write no found title.
    pub skipped: &'s SkippedOf<'s, 'r>,
    pub protein: bool,
    pub writers: Option<&'s FoundWriters<'s>>,
    /// The verdict of [`SeenRun::shows`] for this run's writers, asked at the first found pair
    /// that reaches this run value and read at the others (once per run value: once per walk,
    /// once per batch in blastp, once per found pair for each part of a split walk), as each
    /// program asked it once per walk before the verdict had one owner (review rv2011d N4 of
    /// line RG-KB): `Default::default()` (not
    /// asked) in a walk's run; blastp's run of one batch of the walk, of the walk's writers,
    /// starts from a clone of the walk's (asked at most once per batch); [`check`]'s run of each
    /// scope's part of the writers (`FoundWriters::split`) asks its own.
    pub shown: std::cell::OnceCell<bool>,
    /// Whether the run loads a reported sequence that its scope finds as a query, of which NCBI
    /// loads nothing: the walks of psiblast and deltablast leave such a sequence out (step 0
    /// of line RG item X7-2a-2, `db_subject::CallReads::found`), and so do their PSSM reads after a
    /// round's report (line RG-XT item X7-2d,
    /// `blastp::blast_engine::database::PssmReads::after_reads`). A load's texts of the taxonomy
    /// database (`load_texts`) and its warning of a UTF8String header then keep LOSAT's refusal.
    pub loads_found: bool,
    pub load_texts: bool,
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
        *self
            .shown
            .get_or_init(|| self.can_show && self.writers.is_none_or(FoundWriters::shows_shown))
    }
}

/// `SeenRun::skipped`: the input records that a `-query_loc` range skips in the scope of the span
/// whose first searched query is the argument.
pub(crate) type SkippedOf<'s, 'r> = dyn Fn(usize) -> SpanSkipped<'r> + 's;

/// The input records that a `-query_loc` range skips in a span's scope (`SeenRun::skipped`): those
/// of the batch of the span's first searched query, or those of every batch read so far where the
/// caller holds them (a `-subject` run, whose one scope keeps its batches).
#[derive(Clone, Debug, Default)]
pub(crate) struct SpanSkipped<'r> {
    /// The skipped records, in their order.
    pub records: Vec<SkippedRecord<'r>>,
    /// How many searched queries of the span, from its first, come before the end of the batch of
    /// `records` (`usize::MAX` where the run skips no record, `span_skipped`): past them the
    /// span's scope may hold skipped records that `records` does not give (in outfmt 5's scope of
    /// the run, a later batch's), and `SpanHolders::found_holder` takes no searched query there.
    pub covers: usize,
}

/// An input record that a `-query_loc` range skips in a span's scope (`SeenRun::skipped`).
#[derive(Clone, Copy, Debug)]
pub(crate) struct SkippedRecord<'r> {
    /// Its number among the run's input records.
    pub number: usize,
    /// How many searched queries of the span the reader reads before it: NCBI's reader adds it to
    /// the scope after those (`SpanHolders`; a span starts at a batch's first searched query,
    /// `QueryScopes::span_of`).
    pub after: usize,
    pub record: QueryRecordRef<'r>,
}

/// `SeenRun::skipped` of a run that skips no record, or whose reports write no found title.
pub(crate) fn no_skipped<'r>(_: usize) -> SpanSkipped<'r> {
    SpanSkipped {
        records: Vec::new(),
        covers: usize::MAX,
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_fasta_input.cpp:450-453
/// `SeenRun::skipped` of a run under `-query_loc`, the one producer of BLASTP's, BLASTN's, BLASTX's
/// (RPSTBLASTN's too), TBLASTN's and TBLASTX's: the records that the range skips among `batch` (the
/// input records of the batch of the span's first searched query, each with its number among the
/// run's input records, whether the range skips it, and what `record` makes its record of; `None`
/// where the caller does not hold that batch), of which `covers` searched queries of the span from
/// its first come before the batch's end; `no_skipped` where the range skips none of the run's
/// input records (`run_skipped`, the run's `seq_range::QueryInput::skipped`; `None` where the
/// caller does not hold every record's flag): NCBI's reader skips a record only where the range
/// starts past its end, so the span's scope then holds no skipped record, outfmt 5's scope of the
/// run included, and no record that the holders do not hold comes before a searched query (review
/// rv2_b59 LOW-A of line RG-KB item b5-2).
pub(crate) fn span_skipped<'r, R>(
    run_skipped: Option<&[bool]>,
    batch: Option<impl Iterator<Item = (usize, bool, R)>>,
    covers: usize,
    record: impl Fn(R) -> QueryRecordRef<'r>,
) -> SpanSkipped<'r> {
    if run_skipped.is_some_and(|skipped| !skipped.contains(&true)) {
        return no_skipped(0);
    }
    let Some(batch) = batch else {
        return SpanSkipped::default();
    };
    let mut after = 0;
    let mut records = Vec::new();
    for (number, skip, found) in batch {
        if !skip {
            after += 1;
            continue;
        }
        records.push(SkippedRecord {
            number,
            after,
            record: record(found),
        });
    }
    SpanSkipped { records, covers }
}

/// The one check of line RG item X7 (decision XT-X7-1b) of the reported `-subject` record
/// `subject` (`id` the Seq-id that a query and it share, `query_batch::SubjectFinds::named`;
/// `ordinal` its subject index; line RG-XT item X7-6, asked for the records of
/// `query_batch::SubjectFinds::finds` alone) of the run's searched query `query`, against the
/// queries that NCBI's scope holds for the query's batch (`scopes`, under `-parse_deflines`: the
/// scope's one lookup, `QueryIndex::found`). Where the scope finds a query for it by its own
/// Seq-align id and the run's reports show NCBI's bytes for such a sequence ([`SeenRun::shows`]),
/// that query is noted in `seen` ([`FoundShown::note_found`]) and the reports take its Bioseq for
/// the sequence (and psiblast's and deltablast's next or saved PSSM its letters,
/// `blastp::blast_engine::psi_round::SubjectKeys::letters`). LOSAT keeps its refusal
/// (`id_scope::subject_find_refusal`) where the run loads the sequence and its load writes a text
/// ([`found_load_effect`]: NCBI loads nothing of a sequence that its scope finds as a query) or
/// throws in a report that reads it (`ParsedSubject::lookup_throws`,
/// `FoundWriters::reads_found_loads`), where the id matches a query weakly or is a name-only text
/// id and NCBI's exact rule of the pair does not surely take that query
/// (`relation::weak_match_holds`), and where the holder is not one searched query of the scope
/// that the caller has, or LOSAT does not write its tabular ids, or the title of its whole Bioseq
/// where a report writes that title ([`NotNoted`], [`QueryRecordRef::titles_read`]). Of several
/// queries that the id finds weakly, the pick among the records that the scope holds at the
/// sequence's first lookup ([`FoundShown::several_span`], [`FirstReports`], decision
/// KB-84-2011-B1).
pub(crate) fn check(
    seen: &mut FoundShown,
    subject: &ParsedSubject,
    id: &crate::seqid::ParsedSeqId,
    (query, ordinal): (usize, u32),
    scopes: &crate::blastinput::query_batch::QueryScopes,
    run: &SeenRun<'_, '_>,
    program: &str,
) -> anyhow::Result<()> {
    let refusal = || crate::seqid::id_scope::subject_find_refusal(id, program);
    // A found query whose whole Bioseq's titles LOSAT does not make is noted only where no
    // report of the run writes them (`QueryRecordRef::titles_read`); asked only after a find.
    let titles_read = || run.writers.is_none_or(FoundWriters::reads_found_title);
    let keys = subject.reported_keys();
    let finds = scopes.of_query(query);
    // A record found as several queries, none of them of the run's first batch: a batch before may
    // have looked the record's id up, a lookup that NCBI's scope keeps for the run. Asked of the
    // run's scope: the reporting batch may hold one of them alone.
    let several_later = |found: crate::seqid::relation::Found, own: bool| {
        let find = crate::seqid::relation::RecordFound { found, own };
        matches!(found, crate::seqid::relation::Found::Several { .. })
            && finds
                .first_query_of(keys, find)
                .is_some_and(|first| first >= scopes.read_items().start)
    };
    let Some(found) = finds.found(keys) else {
        // Line RG item X7-3: the pairwise report's description line looks the title up again by
        // the display id (`FoundShown::note_described`). Only where the scope finds a query by
        // that id (`QueryFinds::display_found`).
        let display = finds
            .display_found(keys)
            .filter(|_| run.writers.is_some_and(FoundWriters::describes_found))
            .map(|found| scopes.batch_of_display_find(query, keys, found))
            // A walk of each format as its command line alone: its scope of one batch does not
            // hold an earlier batch's query.
            .filter(|&(_, batch)| {
                !(run.writers.is_some_and(|writers| writers.alone) && batch == BatchOfFind::Earlier)
            });
        if let Some((display, _)) = display {
            // NCBI writes no line of the pair, and nothing else reads the display id.
            if seen.line_written == Some(false) {
                return Ok(());
            }
            if several_later(display, false) {
                return Err(refusal());
            }
            // The query that the line finds is one of the batch's span, also where the run's
            // scope for outfmt 5 holds others that the display id matches: none for a later
            // batch's query, which the line's scope does not hold. What the line does not note
            // (several searched queries, a weak or name-only find that NCBI's exact rule does not
            // surely take, a query whose tabular ids LOSAT refuses) is refused here: a `-subject`
            // record has no description table that refuses it (fix round F2, review R-a2 B1).
            seen.note_described(
                (query, ordinal),
                (subject, keys),
                (scopes.batch_span_of(query), run.known.clone()),
                (run.record, run.skipped),
                run.protein,
            )
            .map_err(|_| refusal())?;
        }
        return Ok(());
    };
    if several_later(found, true) {
        return Err(refusal());
    }
    let (span, batch) = (
        scopes.span_of(query),
        scopes.batch_of_find(query, found),
    );
    // The first lookup of the sequence in the run (`FirstReports`, by that Seq-align id): noted at
    // every report whose scope finds a query by its Seq-align id, read where it finds several
    // (`several_span`).
    let first = seen.first_report(keys, query);
    // Where outfmt 5's scope finds a later batch's query weakly, which the walk does not hold (as
    // NCBI's scope does not at the reporting batch), the walk's own find among the held records
    // decides, with its own weakness (no `expected_weak`; review rv2011n N2). Where it finds the
    // later query by the Seq-align id itself (`later_own_id`), that query's id is the handle that
    // the sequence's first lookup resolved (`FirstReports`): NCBI's scope, kept for the run, keeps
    // that resolution when it adds the later batch (NCBI 2.17.0 scope_impl.cpp:984-1057
    // `x_ClearCacheOnNewData` resolves again only the handles without a Bioseq; the lookup is the
    // batch's prefetch, blast_aux.cpp:1111 `LoadSequencesToScope`; blast_format.cpp:2296-2313
    // keeps the scope for outfmt 5 alone) and searches the Bioseq that it took then in the later
    // query's place, which LOSAT refuses.
    let later_own_id = batch == BatchOfFind::Later && !found.weak();
    let record = |holder| (run.record)(holder).map(|held| held.titles_read(titles_read()));
    let throws_in_read = run.loads_found
        && run.writers.is_some_and(FoundWriters::reads_found_loads)
        && subject.lookup_throws().is_some();
    let notes = run.shows() && found_load_effect(run, subject).is_none() && !throws_in_read;
    let noted = notes && {
        // The scope in which the query's own Seq-id finds an earlier record (`own_id_holder`):
        // the find's, not the queries held at the sequence's first lookup (`several_span`).
        let repeat = crate::blastinput::query_batch::QueryScopes::repeat(Some(scopes), query)
            .map(|_| span.clone());
        let span = seen.several_span(
            (span, first),
            run.known.clone(),
            (&record, run.skipped),
            |query| scopes.batch_span_of(query),
            keys,
        );
        seen.note_found(
            (query, repeat),
            ordinal,
            (keys, subject.alignment_id()),
            (batch != BatchOfFind::Later).then(|| found.weak()),
            (span, run.known.clone()),
            (&record, run.skipped),
            run.protein,
        )
        .is_ok()
    };
    // A find that is not noted (a weak find that NCBI's exact rule does not surely take, one
    // whose holder the caller does not have or whose tabular ids LOSAT refuses, a sequence that
    // the run loads, several searched queries) stays refused (lead answer L18).
    if noted && !later_own_id {
        return Ok(());
    }
    Err(refusal())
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
    if !run.loads_found {
        return None;
    }
    if run.load_texts && subject.first_source_taxid().is_some() {
        return Some(LOAD_EFFECT);
    }
    subject
        .scope_utf8_read()
        .is_some()
        .then_some("loads nothing of it where LOSAT posts the warning of its header")
}

/// Whether `error` is LOSAT's refusal of a find of several queries of the run's scope beside a
/// report whose scope holds one batch (`common::database::run_scope_refusal`): the call's later
/// walks note each scope's finds apart ([`per_format`], `FoundWriters::split`).
fn is_run_scope(error: &anyhow::Error) -> bool {
    error
        .downcast_ref::<crate::algorithm::common::database::ParsedRefusal>()
        .is_some_and(crate::algorithm::common::database::ParsedRefusal::of_run_scope)
}

/// Whether `error` is LOSAT's refusal of a find of one query of an earlier batch beside outfmt 5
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
