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
//! read without `-parse_deflines`, [`FoundShown::note_generated`]): no Bioseq is kept for them
//! (the reports write the sequence's own record, which `check` compares with the query's), but the
//! scope answers the sequence's id with that query all the same, so NCBI's data loader gives no
//! other sequence's Bioseq for it ([`FoundShown::scope_finds`],
//! `common::database::ShownHolders::shown`).
//!
//! NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:836-866

use std::collections::BTreeSet;
use std::sync::Arc;

use crate::blastinput::fasta_reader::believed::BelievedIds;
use crate::report::db_subject::ParsedSubject;
use crate::report::shown_bioseq::FoundBioseq;

/// A query record as the programs give it to [`FoundShown::note_found`] and
/// [`FoundShown::note_generated`]: its ids (`-parse_deflines`; `None` without the option: its
/// generated local id `local_id` then, `Query_N` or a PSSM query's local id), title, the length
/// and the letters of the whole record (empty where the caller has none).
#[derive(Clone, Copy, Debug)]
pub struct QueryRecordRef<'r> {
    pub believed: Option<&'r BelievedIds>,
    pub local_id: &'r str,
    pub title: &'r [u8],
    pub length: usize,
    pub letters: &'r [u8],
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
        }
    }
}

/// The searched queries whose scopes find a database sequence (`FoundShown::by_ordinal`): one
/// query without allocating, or a sorted set when several queries find the same sequence.
#[derive(Debug)]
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
#[derive(Debug, Default)]
pub struct FoundShown {
    pairs: rustc_hash::FxHashMap<(usize, u32), Arc<FoundBioseq>>,
    /// By the first searched query of a scope's span (`QueryScopes::span_of`): the searched
    /// queries of the span as NCBI's scope finds them (`seqid::relation::QueryIndex`, numbered by
    /// searched query), made at the span's first sequence that a query holds, so that a batch's
    /// queries are walked once.
    holders: rustc_hash::FxHashMap<usize, crate::seqid::relation::QueryIndex>,
    /// The Bioseqs made, by searched query (`None`: one whose tabular ids LOSAT refuses).
    made: rustc_hash::FxHashMap<usize, Option<Arc<FoundBioseq>>>,
    /// The pairs of a searched query and a database sequence that the query's scope finds by a
    /// generated id (`query_batch::GeneratedQueries::found`, noted by `check`); those whose
    /// caller gives the found query's record also have its Bioseq in `pairs`
    /// ([`FoundShown::note_generated`]).
    generated: rustc_hash::FxHashSet<(usize, u32)>,
    /// The Bioseqs made of queries found by a generated id, by that local id (`Query_N`, unique
    /// in the run; or the PSSM query's): one per found query, shared by its pairs.
    made_generated: rustc_hash::FxHashMap<Box<str>, Arc<FoundBioseq>>,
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
}

impl FoundShown {
    /// Whether no reported sequence is found as a query (by a `-parse_deflines` id or a
    /// generated id).
    pub fn is_empty(&self) -> bool {
        self.pairs.is_empty() && self.generated.is_empty()
    }

    /// The query Bioseq that the scope of the run's searched query `query` finds for the database
    /// sequence `ordinal`, where it finds one.
    pub fn of(&self, query: usize, ordinal: u32) -> Option<&FoundBioseq> {
        if self.pairs.is_empty() {
            return None;
        }
        self.pairs.get(&(query, ordinal)).map(Arc::as_ref)
    }

    // NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnmix.cpp:210-226
    /// The query Bioseq of [`FoundShown::of`], with whether it is the searched query `query`'s
    /// own (line RG item X7-3): the one Bioseq made for the query (`made`), which `CAlnMix` tells
    /// apart from the others by its handle, so that the query-anchored section of that query has
    /// it on both rows (`query_anchored::Hsps::set_query_bioseq`).
    pub fn of_with_own(&self, query: usize, ordinal: u32) -> Option<(&FoundBioseq, bool)> {
        let found = self.pairs.get(&(query, ordinal))?;
        let own = matches!(self.made.get(&query), Some(Some(own)) if Arc::ptr_eq(found, own));
        Some((Arc::as_ref(found), own))
    }

    /// The view of a call whose queries are the run's searched queries from `first`: of these
    /// finds, and of the description lines that write a found query's title
    /// ([`FoundShown::described_query`], which a run with no find may hold alone).
    pub fn numbered_from(&self, first: usize) -> FoundFrom<'_> {
        FoundFrom {
            seen: (!self.is_empty() || self.describes_any()).then_some(self),
            first,
            end: usize::MAX,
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
        !queries.is_empty()
            && self
                .by_ordinal
                .get(&ordinal)
                .is_some_and(|found| found.any_in(queries))
    }

    /// Notes the pair of the run's searched query `query` and the database sequence `ordinal`
    /// whose Bioseq the scope finds as `found` ([`FoundShown::note_found`], and the occurrences of
    /// psiblast `-phi_pattern`, [`FoundFrom::of_occurrences`]).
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

    /// How the scopes of the reporting queries in `queries` (a call's queries that report the
    /// database sequence `ordinal`) find a query for it ([`ScopeFinds`]): by a noted query Bioseq
    /// or a generated id ([`FoundShown::note_generated`]). NCBI's scope finds that query before
    /// calling the BLAST database data loader in each batch whose scope holds it. The one
    /// predicate of "the scope answers the sequence's id with a query" for both kinds of ids
    /// (`common::database::ShownHolders::shown`).
    pub fn scope_finds(
        &self,
        queries: impl IntoIterator<Item = usize>,
        ordinal: u32,
    ) -> ScopeFinds {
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

    /// Notes that the scope of the run's searched query `query` finds a query for the database
    /// sequence `ordinal` by a generated id (`query_batch::GeneratedQueries::found`, `check`),
    /// with that query's Bioseq (line RG item X7-2b) where the caller gives its record `found`
    /// (`GeneratedQueries::found_record`), a protein query where `protein`.
    pub fn note_generated(
        &mut self,
        (query, ordinal): (usize, u32),
        found: Option<QueryRecordRef<'_>>,
        protein: bool,
    ) {
        self.generated.insert((query, ordinal));
        self.note_ordinal(ordinal, query);
        let Some(found) = found else {
            return;
        };
        let made = match self.made_generated.get(found.local_id) {
            Some(made) => made.clone(),
            None => {
                let made = Arc::new(FoundBioseq::of_generated(found, protein));
                self.made_generated
                    .insert(found.local_id.into(), made.clone());
                made
            }
        };
        self.pairs.insert((query, ordinal), made);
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
            query,
            ordinal,
            reported,
            None,
            (span, known),
            (record, &no_skipped),
            protein,
        )
    }

    /// Notes a `-parse_deflines` find with the scope's own weakness (`expected_weak`: from
    /// `QueryScopes::of_query(query).found(keys)` in `check`): rejects a mismatch where `holders`
    /// finds an own-id query past `scope` (`true` vs `false`, review 2 of line XT item X7-2a-1,
    /// N3) or finds a searched query weakly when `scope` found a skipped query by its own id
    /// (`false` vs `true`).
    #[allow(clippy::too_many_arguments)]
    fn note_found<'r>(
        &mut self,
        query: usize,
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
        let (holder, weak) = self.span_holder(span, known, (&record, skipped), |holders| {
            holders.found(keys)
        })?;
        if expected_weak.is_some_and(|scope_weak| scope_weak != weak) {
            return Err(NotNoted::NoHolder);
        }
        let record = |holder| holder_record(holder, first, &record, skipped);
        let made = self.holder_bioseq((holder, weak), reported, &record, protein)?;
        self.add_pair(query, ordinal, made);
        Ok(())
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:404-405, 433, 497-498
    /// Notes the query of `span` whose Bioseq NCBI's scope finds by the display id of the reported
    /// sequence `subject` (`ordinal`, reported by the searched query `query`; its scope keys
    /// `keys`, `ParsedSubject::reported_keys`; `span`, `known`, `record` and `protein` as
    /// [`FoundShown::note_found`]'s): the description line (outfmt 0 to
    /// 4) looks its title up again by that id and writes that query's title, the line's id and
    /// the sequence's heading, `Length=` and rows staying the sequence's own (line RG item X7-3,
    /// [`FoundShown::described_query`]). The query may be a record of the span's scope that a
    /// `-query_loc` range skips (`skipped`, `SeenRun::skipped`): NCBI's scope holds it as a
    /// searched one, and the line writes its title (item X7-3 b-6b, probe `b6b/pr`). Not where the display id is the Seq-align id's
    /// (`ParsedSubject::display_other_id`), where the scope finds the Seq-align id itself (the
    /// found query is then written whole, [`FoundShown::of`]), nor where it does not note a
    /// Seq-align id's find ([`NotNoted`]: several queries, a weak find that NCBI's exact rule
    /// does not surely take).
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
        if self.pairs.contains_key(&(query, ordinal)) {
            return Err(NotNoted::NoHolder);
        }
        let first = span.start;
        let holder = self.span_holder(span, known, (&record, skipped), |holders| {
            holders.display_found(keys)
        })?;
        let record = |holder| holder_record(holder, first, &record, skipped);
        let made = self.holder_bioseq(holder, display, &record, protein)?;
        self.described.insert((query, ordinal), made);
        Ok(())
    }

    /// The query whose description title the reported sequence `ordinal` of the searched query
    /// `query` writes ([`FoundShown::note_described`]), if any.
    pub fn described_query(&self, query: usize, ordinal: u32) -> Option<&FoundBioseq> {
        if self.described.is_empty() {
            return None;
        }
        self.described.get(&(query, ordinal)).map(Arc::as_ref)
    }

    /// Whether a description line writes a found query's title ([`FoundShown::described_query`]).
    pub fn describes_any(&self) -> bool {
        !self.described.is_empty()
    }

    /// The query of `span` that NCBI's scope finds by `find` of the span's queries (`holders_of`,
    /// made at the span's first find; a searched query by its number, a skipped record by
    /// [`SKIPPED_HOLDER`] and its number), and whether weakly: `Err` where `known` does not hold
    /// the whole span or the scope finds no single query.
    fn span_holder<'r>(
        &mut self,
        span: std::ops::Range<usize>,
        known: std::ops::Range<usize>,
        (record, skipped): (
            &impl Fn(usize) -> Option<QueryRecordRef<'r>>,
            &SkippedOf<'_, 'r>,
        ),
        find: impl FnOnce(&crate::seqid::relation::QueryIndex) -> Option<crate::seqid::relation::Found>,
    ) -> Result<(usize, bool), NotNoted> {
        if span.start < known.start || span.end > known.end {
            return Err(NotNoted::NoHolder);
        }
        let holders = self
            .holders
            .entry(span.start)
            .or_insert_with(|| holders_of(span, record, skipped));
        // Several queries of the span (`Found::Several`): which Bioseq the scope gives is not
        // determined, LOSAT keeps its refusal (decision XT-X7-2g); a query found weakly is
        // written as one found by its own id where NCBI's exact rule of the pair takes it, else
        // LOSAT keeps its refusal (decision XT-X7-2b-2).
        match find(holders) {
            Some(crate::seqid::relation::Found::Query { item, weak }) => Ok((item, weak)),
            _ => Err(NotNoted::NoHolder),
        }
    }

    /// The Bioseq of the query `holder` (`span_holder`'s number, `record(holder)` its record) that
    /// the scope finds for the reported id `reported` (`weak`: weakly), made once per query: `Err` where a weak or name-only find is
    /// not one that NCBI's exact rule surely takes, or LOSAT refuses the query's tabular ids.
    fn holder_bioseq<'r>(
        &mut self,
        (holder, weak): (usize, bool),
        reported: &crate::seqid::model::ParsedSeqId,
        record: &impl Fn(usize) -> Option<QueryRecordRef<'r>>,
        protein: bool,
    ) -> Result<Arc<FoundBioseq>, NotNoted> {
        // A name-only text id (no accession) found by its own key goes through the same rule: its key
        // holds no type and no release, which NCBI's exact handle (the same Seq-id choice and
        // release) needs (review 1 A2 of line XT item X7-2b, B2; the exact rule itself is a later
        // item, decision XT-115-5): `sp||NAMEY` is not noted for `gb||NAMEY` (where the refusal's
        // lookup finds the pair, LOSAT keeps its refusal; since line RG-X item X7-1w it finds none,
        // and row `db.x72.bp.name_only.f6.reject` writes NCBI's bytes).
        let name_only = reported
            .textseq()
            .is_some_and(|text| text.accession.is_none() && text.name.is_some());
        if (weak || name_only)
            && !record(holder).is_some_and(|found| {
                found
                    .believed
                    .iter()
                    .flat_map(|believed| &believed.ids)
                    .any(|id| crate::seqid::relation::weak_match_holds(reported, id))
            })
        {
            return Err(NotNoted::NoHolder);
        }
        self.made
            .entry(holder)
            .or_insert_with(|| {
                record(holder)
                    .and_then(|found| FoundBioseq::of_query(found, protein))
                    .map(Arc::new)
            })
            .clone()
            .ok_or(NotNoted::Refused)
    }
}

/// The number of `FoundShown`'s holder of the first input record that a `-query_loc` range skips
/// (`SeenRun::skipped`): a skipped record `n` (its number among the run's input records) is the
/// holder `SKIPPED_HOLDER + n`, past every searched query's number and unique in the run, which
/// `FoundShown::made` keys; its `relation::Held` (shifted left by one in a `u64`) fits.
const SKIPPED_HOLDER: usize = usize::MAX / 4;

/// The queries of `span` as NCBI's scope finds them: the searched ones numbered by searched
/// query, `record(h)` the run's searched query `h` (`None` past the run's last), then the records
/// of the span's scope that a `-query_loc` range skips (`skipped`, numbered from
/// [`SKIPPED_HOLDER`]). NCBI's reader adds those to its scope as it adds the searched ones
/// (`blast_fasta_input.cpp:395`) before it throws for a range that starts past the record's
/// end (`blast_fasta_input.cpp:450-453`), which the batch's loop passes over
/// (`blast_input.cpp:153-155`), and a description line's lookup by a display id finds them
/// (line RG item X7-3 b-6b).
fn holders_of<'r>(
    span: std::ops::Range<usize>,
    record: &impl Fn(usize) -> Option<QueryRecordRef<'r>>,
    skipped: &SkippedOf<'_, 'r>,
) -> crate::seqid::relation::QueryIndex {
    let first = span.start;
    let mut holders = crate::seqid::relation::QueryIndex::default();
    for h in span {
        let Some(found) = record(h) else {
            break;
        };
        for id in found.believed.iter().flat_map(|believed| &believed.ids) {
            holders.add(h, id);
        }
    }
    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_fasta_input.cpp:395
    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_fasta_input.cpp:450-453
    // NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_input.cpp:153-155
    // The skipped records stay in the scope that the reader added them to.
    for (n, found) in skipped(first) {
        for id in found.believed.iter().flat_map(|believed| &believed.ids) {
            holders.add(SKIPPED_HOLDER.saturating_add(n), id);
        }
    }
    holders
}

/// The record of the holder `holder` of the span whose first searched query is `first`
/// (`holders_of`): a searched query's (`record`) or a skipped record's (`skipped`).
fn holder_record<'r>(
    holder: usize,
    first: usize,
    record: &impl Fn(usize) -> Option<QueryRecordRef<'r>>,
    skipped: &SkippedOf<'_, 'r>,
) -> Option<QueryRecordRef<'r>> {
    match holder.checked_sub(SKIPPED_HOLDER) {
        None => record(holder),
        Some(n) => skipped(first)
            .into_iter()
            .find_map(|(at, found)| (at == n).then_some(found)),
    }
}

/// The query Bioseq that a pairwise report shows for a database sequence
/// ([`FoundFrom::shown_query`]).
#[derive(Clone, Copy, Debug)]
pub enum ShownQuery<'a> {
    /// Found for the sequence's Seq-align id: the report writes the query's record.
    Found(&'a FoundBioseq),
    /// Named by the sequence's display id: its description line writes the query's title.
    Described(&'a FoundBioseq),
}

/// [`FoundShown`] as a call whose queries are the run's searched queries from `first` asks it
/// (`FoundShown::numbered_from`); the default asks nothing.
#[derive(Clone, Copy, Debug, Default)]
pub struct FoundFrom<'a> {
    seen: Option<&'a FoundShown>,
    first: usize,
    end: usize,
}

impl<'a> FoundFrom<'a> {
    /// The query Bioseq that the scope of the call's query `query` finds for the database
    /// sequence `ordinal`.
    #[inline]
    pub fn of(&self, query: usize, ordinal: u32) -> Option<&'a FoundBioseq> {
        self.seen?.of(self.first + query, ordinal)
    }

    /// The query Bioseq of [`FoundFrom::of`], with whether it is the call's query `query`'s own
    /// (`FoundShown::of_with_own`).
    #[inline]
    pub fn of_with_own(&self, query: usize, ordinal: u32) -> Option<(&'a FoundBioseq, bool)> {
        self.seen?.of_with_own(self.first + query, ordinal)
    }

    /// Whether some reported sequence is found as a query (not only described as one,
    /// [`FoundFrom::described_query`]).
    #[inline]
    pub fn any(&self) -> bool {
        self.seen.is_some_and(|seen| !seen.is_empty())
    }

    /// The query Bioseq whose title the description line of the database sequence `ordinal` in
    /// the pairwise report of the call's query `query` writes (`FoundShown::described_query`).
    #[inline]
    pub fn described_query(&self, query: usize, ordinal: u32) -> Option<&'a FoundBioseq> {
        self.seen?.described_query(self.first + query, ordinal)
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

    /// Whether the scope of some query of the run finds a query for the database sequence
    /// `ordinal` (`FoundShown::finds`).
    pub fn finds(&self, ordinal: u32) -> bool {
        self.seen.is_some_and(|seen| seen.finds(ordinal))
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
        }
    }

    /// Whether the batch's scope ([`FoundFrom::narrow`]) finds a query for `ordinal`
    /// (`FoundShown::finds_in`).
    #[inline]
    pub fn finds_in_batch(&self, ordinal: u32) -> bool {
        self.seen
            .is_some_and(|seen| seen.finds_in(self.first..self.end, ordinal))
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
        let Some(seen) = self.seen else {
            return occurrences;
        };
        for (&(of, ordinal), bioseq) in &seen.pairs {
            if of == self.first + query {
                for occurrence in 0..results {
                    occurrences.add_pair(occurrence, ordinal, Arc::clone(bioseq));
                }
            }
        }
        occurrences
    }

    /// How the scopes of the reporting queries (in the call's numbering) in `queries` find a
    /// query for `ordinal` (`FoundShown::scope_finds`).
    pub fn scope_finds(
        &self,
        queries: impl IntoIterator<Item = usize>,
        ordinal: u32,
    ) -> ScopeFinds {
        let Some(seen) = self.seen else {
            return ScopeFinds::default();
        };
        seen.scope_finds(queries.into_iter().map(|query| self.first + query), ordinal)
    }
}

/// How the scopes of a call's queries that report a database sequence find a query for its
/// Seq-align id (`FoundShown::scope_finds`), which decides the record that the call's writers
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
pub fn ncbi_frame(plus: bool, start1: i32, bioseq_len: usize) -> i32 {
    let start0 = start1.wrapping_sub(1);
    if plus {
        (start0 % 3) + 1
    } else {
        let diff = (bioseq_len as i32).wrapping_sub(start0).wrapping_sub(1);
        -((diff % 3) + 1)
    }
}

// NCBI reference (598d8ae6): c++/include/objtools/alnmgr/alnvec.hpp:288-310
// NCBI reference (598d8ae6): c++/include/objmgr/seq_vector_ci.hpp:517-525
// NCBI reference (598d8ae6): c++/src/objmgr/seq_vector_ci.cpp:631-644,720-728
// NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnvec.cpp:893-901
// NCBI reference (598d8ae6): c++/src/objtools/align_format/tabular.cpp:970-986
/// Whether TBLASTX's table that reads the alignment's rows (`qseq`, `sseq`, the counts of the
/// default fields, `tblastx::report::TblastxOutputFormat::reads_rows`) throws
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
/// subject row TBLASTX's tables translate from a found query Bioseq noted in `seen` (by the
/// query's own, weak or generated id: [`FoundShown::of`]) where [`tblastx_rows_throw`] holds:
/// NCBI ends the run there, so LOSAT refuses the sequence (the caller,
/// `tblastx::blast_engine::run_impl::refuse_rows_past_found_query_len`).
pub(crate) fn first_rows_throw(
    seen: &FoundShown,
    spans: impl IntoIterator<Item = (usize, u32, bool, usize, usize)>,
) -> Option<(usize, u32)> {
    if seen.is_empty() {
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
    /// BLAST XML, XML2 and JSON (outfmt 5, 13 to 16): the found query's title and letters.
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
}

/// Whether the search itself reads the found query Bioseq's letters to build a PSSM
/// (`FoundWriters::search_reads`), and which program's PSSM wording applies when those letters
/// differ from the database sequence's over an HSP.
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
    /// Whether the search reads the found query's letters for a PSSM.
    pub(crate) fn reads(self) -> bool {
        !matches!(self, SearchReads::None)
    }

    /// The refusal effect text when the found query's letters differ over an HSP.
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

// NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:404-405, 433, 497-498
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:2279-2331, 2479
// NCBI reference (598d8ae6): c++/src/objtools/align_format/showalign.cpp:1987-1990, 4495
// NCBI reference (598d8ae6): c++/src/objtools/alnmgr/alnmix.cpp:210-226
/// Whether `program`'s pairwise report (outfmt 0) and query-anchored formats (outfmt 1 to 4)
/// write a reported sequence whose Bioseq the scope finds as a query from that query's Bioseq
/// (line RG item X7-3: NCBI's formatter reads the found Bioseq for the description line, the
/// heading, `Length=` and the rows; in outfmt 1 to 4 `CAlnVec` reads its letters,
/// `x_FillSeqid` labels its rows by its Seq-ids and a query's own Bioseq takes the query's row):
/// BLASTP's, with psiblast's, deltablast's and rpsblast's (`report::pairwise::FoundRecords`,
/// which `blastp::blast_engine::report_prep::HeldLetters` keeps beside the found letters and own
/// pairs, read by `blastp::blast_engine::anchored::AnchoredSequences` too), and BLASTN's
/// (`blastn::blast_engine::run`'s records, its rows `blastn::pairwise::Rows::found_at`, which
/// `blastn::anchored::AnchoredSequences` reads too). Their description tables in outfmt 1 to 4
/// are the pairwise report's.
fn pairwise_reads_found(program: crate::blastinput::app::Program) -> bool {
    use crate::blastinput::app::Program;
    matches!(program, Program::Blastp | Program::Blastn)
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
    /// psiblast's PSSM searches (`-in_pssm`, `-in_msa` and the rounds after the first, whose one
    /// query is the PSSM's, found by its id through the generated path; `Refused` where the PSSM
    /// query's Bioseq letters are not its record's).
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
    /// Whether the search itself reads the found query's letters: psiblast's and deltablast's
    /// calls that make a PSSM of a round's alignments, whose next round then differs in every
    /// format.
    pub search_reads: SearchReads,
    /// Which finds the reports may write as the found query (the program's rule).
    pub finds: WrittenFinds,
}

impl FoundWriters<'_> {
    /// Whether any writer in `self` (or `search_reads`) reads the found query Bioseq's letters
    /// (`FoundMatch::aligned`) for an HSP with Seq-align identities `num_ident`: `false` when only
    /// the length (`slen`, `sframe`/`frames`, SAM without `SQ` or with `SR`) or TBLASTX `qseq`
    /// straddling is needed, so callers can compare against `SeqDb`'s stored length without
    /// decoding the database sequence's letters.
    pub(crate) fn needs_found_letters(&self, num_ident: usize) -> bool {
        self.search_reads.reads()
            || self.writers.iter().any(|writer| match *writer {
                FoundWriter::Sam { target_letters } => target_letters,
                FoundWriter::Table(None) => default_tabular_reads_letters(self.program),
                FoundWriter::Table(Some(spec)) => {
                    spec.kind != crate::report::tabular::TabularKind::TaxReport
                        && found_fields(spec, self.program, num_ident).letters
                }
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
            FoundWriter::Pairwise | FoundWriter::Anchored | FoundWriter::Structured => true,
            FoundWriter::Table(None) => counts,
            FoundWriter::Table(Some(spec)) => {
                spec.kind != crate::report::tabular::TabularKind::TaxReport
                    && (spec.has_any(&[QuerySeq, SubjectSeq, Btop, Positives, PercentPositives])
                        || (counts && spec.has_any(&[NumIdentical, Mismatches, PercentIdentical])))
            }
            FoundWriter::Sam { target_letters } => target_letters,
            FoundWriter::TaxReport | FoundWriter::Annots => false,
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

/// What NCBI does with it in the tables and the organism report where they differ
/// (`tabular_differs_for_generated_id`).
pub(crate) const TABLE_EFFECT: &str = "takes that query for it in the tables (outfmt 6, 7, 10 and \
     20) whose fields show what it finds by that id and in the organism report (outfmt 18) of a \
     sequence with a taxid where a taxonomy database is found (BLASTX's and RPSTBLASTN's tables \
     can stop with an exception)";

/// What NCBI does with it in TBLASTX's tables that read the alignment's rows where an HSP
/// straddles the found query's end ([`first_rows_throw`]).
pub(crate) const ROWS_EFFECT: &str = "stops with an exception in the tables (outfmt 6, 7, 10 and \
     20) whose fields read the alignment's rows, where an HSP passes the end of that query \
     (TBLASTX)";

/// What NCBI does with it in psiblast's rounds after the first and in a saved PSSM.
pub(crate) const SEARCH_EFFECT: &str = "makes the next round's PSSM, or the PSSM it saves, from \
     that query's letters in its place (psiblast)";

/// What NCBI does with it in deltablast's rounds after the first and in a saved PSSM.
pub(crate) const DELTA_SEARCH_EFFECT: &str = "makes the next round's PSSM, or the PSSM it saves, \
     from that query's letters in its place (deltablast)";

/// What NCBI does with it in SAM where the found query's length or letters are not the sequence's.
pub(crate) const SAM_EFFECT: &str = "takes that query's length (and with SQ its letters) for it \
     in SAM (outfmt 17)";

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
    /// that writes own-id finds ([`WrittenFinds::All`]). A call whose search reads the found
    /// letters for a PSSM (`search_reads`) refuses an own-id find at once, where a generated-id
    /// find writes the round and refuses the next PSSM only where the letters differ over an HSP
    /// (`check`, [`AfterRoundReport`]): psiblast's and deltablast's own-id check compares no
    /// found letters over the HSPs (`blastp::blast_engine::resolve_seen_queries`, whose
    /// `SeenRun::found` is [`NOT_COMPARED`]). The callers add the run's conditions
    /// (`-query_loc`, the taxonomy database's texts of a load).
    pub(crate) fn shows_shown(&self) -> bool {
        matches!(self.finds, WrittenFinds::All | WrittenFinds::WithoutRows)
            && !self.search_reads.reads()
            && (self.writes_found()
                || self.writers.iter().all(|writer| match *writer {
                    FoundWriter::Annots | FoundWriter::TaxReport => true,
                    FoundWriter::Table(spec) => tabular_shows(spec, self.program),
                    FoundWriter::Pairwise | FoundWriter::Anchored => {
                        self.finds_of(writer) == WrittenFinds::All
                    }
                    _ => false,
                }))
    }

    /// Which finds the writer `writer` of the call writes as the found query (line RG item X7-3,
    /// RG-XT's Q-XT2): the program's rule `finds` narrowed by the writer's family. The pairwise
    /// report (outfmt 0, also with `-html` and `-show_gis`) and the query-anchored formats
    /// (outfmt 1 to 4) write an own or weak find where the program's writers read the found
    /// query's record for the description line, the heading and the rows' labels and its letters
    /// and length for the rows ([`pairwise_reads_found`]); their generated-id finds keep
    /// [`PAIRWISE_EFFECT`] and [`QUERY_ANCHORED_EFFECT`] ([`Self::writes_found`]). The structured
    /// reports (X7-2c) keep LOSAT's refusal.
    pub(crate) fn finds_of(&self, writer: &FoundWriter<'_>) -> WrittenFinds {
        match writer {
            FoundWriter::Pairwise | FoundWriter::Anchored if pairwise_reads_found(self.program) => {
                self.finds
            }
            FoundWriter::Pairwise | FoundWriter::Anchored | FoundWriter::Structured => {
                WrittenFinds::Refused
            }
            _ => self.finds,
        }
    }

    // NCBI reference (598d8ae6): c++/src/objtools/align_format/showdefline.cpp:404-405, 433, 497-498
    /// Whether the call's pairwise report (outfmt 0, also with `-html` and `-show_gis`) or
    /// query-anchored formats (outfmt 1 to 4, whose description tables are the pairwise
    /// report's) write in a description line the title of the query that NCBI's scope finds by
    /// the line's display id (line RG item X7-3, [`FoundShown::note_described`]): where such a
    /// writer writes own and weak finds ([`Self::finds_of`]), in a call whose search makes no
    /// PSSM of the found letters (`search_reads`, as [`Self::shows_shown`]): psiblast's and
    /// deltablast's rounds that make a PSSM (`-num_iterations` 2 or more,
    /// `-save_pssm_after_last_round`) refuse the title, and the description tables of a writer
    /// that does not write these finds refuse it on their own
    /// (`common::database::refuse_display_id_of_a_query`).
    pub(crate) fn describes_found(&self) -> bool {
        self.writers.iter().any(|writer| {
            matches!(writer, FoundWriter::Pairwise | FoundWriter::Anchored)
                && self.finds_of(writer) == WrittenFinds::All
        }) && !self.search_reads.reads()
    }

    /// Whether every report of the run writes NCBI's bytes for a reported sequence from the
    /// Bioseq of the query that the scope finds for it (line RG item X7-2b, decision XT-X7-2c:
    /// [`FoundShown`] holds it, by the query's own, weak or generated id): the tables (outfmt 6,
    /// 7, 10 and 20) and the organism report (outfmt 18) write the query's record, length and the
    /// rows of its letters (`report::row_letters::shown_subject_row`), the Seq-annots and the
    /// archive the Seq-align id, in a program whose rows read the found query's letters
    /// ([`rows_read_found`]), and SAM (BLASTN's) the query's length and letters and the SAM id
    /// that `GetAccVer` gives from the Seq-align id and the query's ids
    /// (`ParsedSubject::sam_id_found_as`). The pairwise, query-anchored and structured reports
    /// (X7-2c, X7-3) keep LOSAT's refusal of these finds (the pairwise report and the
    /// query-anchored formats write own and weak finds, [`Self::shows_shown`] by
    /// [`Self::finds_of`]). The
    /// rows of TBLASTX's tables, which NCBI ends where an HSP straddles the found query's end,
    /// are checked apart ([`first_rows_throw`]). Never where the program writes no find
    /// ([`WrittenFinds::Refused`]).
    pub(crate) fn writes_found(&self) -> bool {
        matches!(self.finds, WrittenFinds::All | WrittenFinds::GeneratedOnly)
            && rows_read_found(self.program)
            && self.writers.iter().all(|writer| {
                matches!(
                    writer,
                    FoundWriter::Annots
                        | FoundWriter::TaxReport
                        | FoundWriter::Sam { .. }
                        | FoundWriter::Table(_)
                )
            })
    }

    /// What NCBI does that LOSAT does not for the reported database sequence `subject` that the
    /// scope finds by a generated id (`query_batch::GeneratedQueries`), for an HSP with the
    /// Seq-align's identities `num_ident` (1 where the caller does not have them: `nident` then
    /// counts as read), with the taxonomy database found (`taxdb`), whether the found query's id is
    /// the Seq-align id byte for byte (`spelled`, `GeneratedQueries::spells`), whether an HSP is on
    /// the subject's minus strand (`minus`, `ReportedHsps::minus`) and `found()`, how
    /// the found query's record compares with the sequence over the HSPs ([`FoundMatch`], asked
    /// only where a report reads the found letters or length): the effect of the first report that
    /// differs, then psiblast's next PSSM or the one it saves ([`SEARCH_EFFECT`], which NCBI makes
    /// after the round's report), `None` where every report is NCBI's bytes (the Seq-annots and
    /// the archive; SAM where the found query has the sequence's length, and with `SQ` without
    /// `SR` its letters over the HSPs; tables of fields that read nothing of the found query, or
    /// only its id, letters and a length that are the sequence's own there; the organism report
    /// of a sequence without a taxid, or without a taxonomy database; psiblast's PSSM of letters
    /// that are the sequence's over the HSPs; probes of line RG item X7, `x71/probe2`,
    /// `x71/fix2/ev2`, `x71/review2`).
    pub(crate) fn generated_effect(
        &self,
        subject: &ParsedSubject,
        num_ident: usize,
        (taxdb, spelled, minus): (bool, bool, bool),
        found: &dyn Fn() -> FoundMatch,
    ) -> Option<&'static str> {
        let shows = FoundShows::query(subject.first_source_taxid().is_some(), spelled);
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
    /// call, `common::database::ShownHolders::shown`). The holder's names, titles and the
    /// pairwise, query-anchored and structured reports count as apart; its tabular ids
    /// (`tabular_ids`), GIs (`sgi`, `sallgi`) and taxid as they compare with the subject's;
    /// `nident` counts as read and TBLASTN's and TBLASTX's frames as on the minus strand (the
    /// call's HSPs are not asked). `None` where every report writes the same bytes for both.
    pub(crate) fn held_effect(
        &self,
        (subject, held): (&ParsedSubject, &ParsedSubject),
        (protein, taxdb): (bool, bool),
        found: FoundMatch,
    ) -> Option<&'static str> {
        let all_gis = |record: &ParsedSubject| {
            let all = record.all_tabular_ids(protein).ok()?;
            Some(all.ids.iter().map(|ids| ids.gi).collect::<Vec<_>>())
        };
        let tabular_ids = |record: &ParsedSubject| record.tabular_ids(protein).ok().flatten();
        let held_gis = all_gis(held);
        let shows = FoundShows {
            taxid: held.first_source_taxid() != subject.first_source_taxid()
                || held.first_taxid() != subject.first_taxid(),
            spelled: tabular_ids(held).is_some_and(|ids| Some(ids) == tabular_ids(subject)),
            gi: held.tabular_gi() != subject.tabular_gi(),
            all_gis: held_gis.is_none() || held_gis != all_gis(subject),
        };
        self.found_effect(shows, 1, (taxdb, true), &|| found)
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
        self.writers
            .iter()
            .find_map(|writer| match *writer {
                FoundWriter::Pairwise => Some(PAIRWISE_EFFECT),
                FoundWriter::Anchored => Some(QUERY_ANCHORED_EFFECT),
                FoundWriter::Structured => Some(XML_EFFECT),
                FoundWriter::Table(spec) => tabular_differs_for_generated_id(
                    spec,
                    self.program,
                    num_ident,
                    (shows, taxdb, minus),
                    found,
                )
                .then_some(TABLE_EFFECT),
                FoundWriter::TaxReport => (shows.taxid && taxdb).then_some(TABLE_EFFECT),
                FoundWriter::Sam { target_letters } => {
                    let found = found();
                    (!found.length || (target_letters && !found.aligned)).then_some(SAM_EFFECT)
                }
                FoundWriter::Annots => None,
            })
            .or_else(|| self.search_reads.effect().filter(|_| !found().aligned))
    }
}

/// What a record read in a reported database sequence's place shows apart from the sequence's own
/// in the tables (`FoundWriters::found_effect`, `tabular_differs_for_generated_id`).
#[derive(Clone, Copy, Debug)]
pub(crate) struct FoundShows {
    /// The sequence's taxid is not the record's (a query has none: `N/A` where the sequence has
    /// one).
    pub taxid: bool,
    /// The record's `sseqid`, `sacc` and `saccver` are the sequence's (a found query's: where it
    /// spells the Seq-align id so, `GeneratedQueries::spells`).
    pub spelled: bool,
    /// The record's `sgi` is not the sequence's (a found query's is `0`, as that of a sequence
    /// whose Seq-align id is a local id).
    pub gi: bool,
    /// The record's `sallgi` (the GIs of its lines) is not the sequence's.
    pub all_gis: bool,
}

impl FoundShows {
    /// A query found by a generated id for a sequence of a taxid where `taxid` (`generated_effect`),
    /// which spells the Seq-align id where `spelled`.
    pub(crate) fn query(taxid: bool, spelled: bool) -> Self {
        Self {
            taxid,
            spelled,
            gi: false,
            all_gis: false,
        }
    }
}

/// What a table's fields read of a reported database sequence that NCBI's scope finds as a
/// query (one field rule for both kinds of ids, `tabular_shows` and
/// `tabular_differs_for_generated_id`).
struct FoundFields {
    /// Fields that show what the scope finds beyond the Seq-align id: its ids and titles
    /// (`sallseqid`, `sallacc`, `stitle`, `salltitles`) and `staxids` (`N/A` for a query).
    names: bool,
    /// Fields of the found Bioseq's own id (`sseqid`, `sacc`, `saccver`): the Seq-align id where
    /// the found query spells it so (`GeneratedQueries::spells`).
    ids: bool,
    /// `sgi`: `0` for a found query and the sequence alike, a holder's own (`FoundShows::gi`).
    gi: bool,
    /// `sallgi`: a holder's lines' (`FoundShows::all_gis`).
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
        names: spec.has_any(&[
            SubjectAllSeqIds,
            SubjectAllAccessions,
            SubjectTitle,
            SubjectAllTitles,
            SubjectTaxIds,
        ]),
        ids: spec.has_any(&[SubjectSeqId, SubjectAccession, SubjectAccessionVersion]),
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
/// beyond the id (`FoundFields::names`), the found query's id (`ids`, and the default fields'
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
/// `FoundWriters::held_effect`), the query's letters, the scores and the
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
            || !shows.spelled
            || (default_tabular_reads_letters(program) && !found().aligned);
    };
    if spec.kind == crate::report::tabular::TabularKind::TaxReport {
        return shows.taxid && taxdb;
    }
    let fields = found_fields(spec, program, num_ident);
    let tblastx_qseq =
        program == Program::Tblastx && spec.has(crate::report::tabular::TabularField::QuerySeq);
    fields.names
        || (fields.ids && !shows.spelled)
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

/// What `check` reads of a run besides the sequence: whether its reports show NCBI's bytes for a
/// sequence that the scope finds as a query by its `-parse_deflines` id (`shows`,
/// `FoundWriters::shows_shown` of the run's reports, and in a run that loads such a sequence no
/// text that the taxonomy database writes at a load,
/// `common::database::TaxdbRun::loads_write_texts`), the queries the caller has (`known`, ends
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
    pub shows: bool,
    pub known: std::ops::Range<usize>,
    pub record: &'s dyn Fn(usize) -> Option<QueryRecordRef<'r>>,
    /// By the first searched query of a span (`QueryScopes::span_of`), the input records of the
    /// span's scope that a `-query_loc` range skips (`seq_range::cut_queries`), in their order,
    /// each with its number among the run's input records: NCBI's scope holds them, and a
    /// description line's lookup by a display id finds them (`FoundShown::note_described`; line
    /// RG item X7-3 b-6b). [`no_skipped`] where the run skips none or its reports write no found
    /// title.
    pub skipped: &'s SkippedOf<'s, 'r>,
    pub protein: bool,
    pub writers: Option<&'s FoundWriters<'s>>,
    pub taxdb: bool,
    /// Whether the run loads a reported sequence that its scope finds as a query, of which NCBI
    /// loads nothing: the walks of BLASTP, BLASTN and TBLASTX leave such a sequence out (step 0
    /// of line RG item X7-2a-2, `db_subject::CallReads::found`), but not psiblast's and
    /// deltablast's PSSM reads after a round's report (`FoundWriters::search_reads`; X7-2d) nor
    /// the walks of BLASTX, TBLASTN and RPSTBLASTN (X7-4). Its load's texts of the taxonomy
    /// database (`load_texts`) and its warning of a UTF8String header then keep LOSAT's refusal.
    pub loads_found: bool,
    pub load_texts: bool,
    pub found: &'s FoundCompare<'s>,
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

impl SeenRun<'static, 'static> {
    /// A run whose reports keep LOSAT's refusal of every such sequence.
    pub(crate) const REFUSED: Self = SeenRun {
        shows: false,
        known: 0..0,
        record: &no_record,
        skipped: &no_skipped,
        protein: false,
        writers: None,
        taxdb: false,
        loads_found: true,
        load_texts: true,
        found: NOT_COMPARED,
    };
}

/// No query record (`SeenRun::REFUSED`).
fn no_record(_: usize) -> Option<QueryRecordRef<'static>> {
    None
}

/// `SeenRun::skipped`: the input records that a `-query_loc` range skips in the scope of the span
/// whose first searched query is the argument, each with its number among the run's input
/// records.
pub(crate) type SkippedOf<'s, 'r> = dyn Fn(usize) -> Vec<(usize, QueryRecordRef<'r>)> + 's;

/// `SeenRun::skipped` of a run that skips no record, or whose reports write no found title.
pub(crate) fn no_skipped<'r>(_: usize) -> Vec<(usize, QueryRecordRef<'r>)> {
    Vec::new()
}

/// The one check of line RG item X7 (decision XT-X7-1b) of the reported database sequence
/// `subject` (`oid` its OID, `ordinal` its ordinal id) of the run's searched query `query`, against
/// the queries that NCBI's scope holds for the query's batch (`queries`):
/// - `-parse_deflines` (`BatchQueries::Shown`): `common::database::refuse_id_of_a_query` (the
///   scope's one lookup, `QueryIndex::found`), unless
///   the scope finds a query of its batch for it by its own Seq-align id and the run's reports
///   show NCBI's bytes for such a sequence (`run.shows`, `SeenRun`): that query is then noted in
///   `seen` ([`FoundShown::note_found`]) and the reports take its Bioseq for the sequence. LOSAT
///   keeps its refusal where the run loads the sequence (`SeenRun::loads_found`) and its load
///   posts the warning of a UTF8String header (`ParsedSubject::scope_utf8_read`: NCBI loads
///   nothing of a sequence that its scope finds as a query), where the id matches a query
///   weakly or is a name-only text id and NCBI's exact rule of the pair does not surely take
///   that query (`relation::weak_match_holds`), and where the holder is not one searched query
///   of the scope that the caller has,
///   or LOSAT does not write its tabular ids ([`NotNoted`]).
/// - A generated id (`BatchQueries::Generated`), for the HSPs `hsps` of the sequence: noted in
///   `seen` ([`FoundShown::note_generated`]: no holder is written for it); LOSAT's
///   refusal where a report differs for it (`FoundWriters::generated_effect`, with whether the
///   found query spells the id so, `GeneratedQueries::spells`), and where the run loads the
///   sequence (`SeenRun::loads_found`; NCBI loads nothing of it) where it has a taxid and the
///   run's loads write the taxonomy database's texts (`SeenRun::load_texts`; probe
///   `bp.tax.badmagic` of `x71/fix2/ev2`) or where its load posts the warning of a UTF8String
///   header; then [`AfterRoundReport`] where only psiblast's next PSSM differs; else nothing
///   (every report is NCBI's bytes).
#[allow(clippy::too_many_arguments)]
pub(crate) fn check(
    seen: &mut FoundShown,
    subject: &ParsedSubject,
    oid: impl Fn() -> crate::seqdb::Oid,
    (query, ordinal): (usize, u32),
    hsps: &ReportedHsps<'_>,
    queries: &crate::blastinput::query_batch::BatchQueries<'_>,
    run: &SeenRun<'_, '_>,
    program: &str,
) -> anyhow::Result<()> {
    use crate::blastinput::query_batch::BatchQueries;
    let scopes = match queries {
        BatchQueries::Shown(scopes) => scopes,
        BatchQueries::Generated(generated) => {
            if !note_generated_find(seen, subject, (query, ordinal), generated) {
                return Ok(());
            }
            let Some(writers) = run.writers else {
                debug_assert!(
                    false,
                    "BatchQueries::Generated requires FoundWriters in SeenRun"
                );
                return Err(generated_refusal(
                    subject,
                    oid(),
                    program,
                    "takes that query for it",
                ));
            };
            let load_effect = (run.loads_found
                && run.load_texts
                && subject.first_source_taxid().is_some())
            .then_some(LOAD_EFFECT)
            .or_else(|| {
                (run.loads_found && subject.scope_utf8_read().is_some())
                    .then_some("loads nothing of it where LOSAT posts the warning of its header")
            });
            // The reports write the found query's Bioseq (line RG item X7-2b): its round's
            // reports are NCBI's bytes; psiblast's and deltablast's next or saved PSSM, made
            // after them, reads its letters (X7-2d).
            if writers.writes_found() && seen.of(query, ordinal).is_some() {
                if let Some(effect) = load_effect {
                    return Err(generated_refusal(subject, oid(), program, effect));
                }
                let Some(effect) = writers.search_reads.effect() else {
                    return Ok(());
                };
                return if (run.found)(subject, ordinal, &(hsps.ranges)(), true).aligned {
                    Ok(())
                } else {
                    Err(AfterRoundReport(generated_refusal(subject, oid(), program, effect)).into())
                };
            }
            let need_letters = writers.needs_found_letters(hsps.num_ident);
            let found = std::cell::OnceCell::new();
            let effect = writers.generated_effect(
                subject,
                hsps.num_ident,
                (run.taxdb, generated.spells(subject), hsps.minus),
                &|| {
                    *found.get_or_init(|| {
                        (run.found)(subject, ordinal, &(hsps.ranges)(), need_letters)
                    })
                },
            );
            let search_effect = writers.search_reads.effect();
            let report_effect = effect
                .filter(|&effect| Some(effect) != search_effect)
                .or(load_effect);
            return match (report_effect, effect) {
                (Some(effect), _) => Err(generated_refusal(subject, oid(), program, effect)),
                // psiblast's / deltablast's next PSSM, or the one it saves, made after the
                // round's report.
                (None, Some(effect)) => {
                    Err(AfterRoundReport(generated_refusal(subject, oid(), program, effect)).into())
                }
                (None, None) => Ok(()),
            };
        }
    };
    let keys = subject.reported_keys();
    let finds = scopes.of_query(query);
    // One lookup of the scope per reported sequence: the note and the refusal read the same find
    // (`common::database::refuse_id_of_a_query`).
    let Some(found) = finds.found(keys) else {
        // Line RG item X7-3: the pairwise report's description line looks the title up again by
        // the display id (`FoundShown::note_described`); what it does not note, the description
        // tables refuse (`common::database::refuse_display_id_of_a_query`). Only where the scope
        // finds a query by that id (`QueryFinds::display_found`, the refusal's own lookup): a
        // sequence whose display id no query has is noted by neither.
        if finds.display_found(keys).is_some()
            && run.writers.is_some_and(FoundWriters::describes_found)
        {
            let _ = seen.note_described(
                (query, ordinal),
                (subject, keys),
                (scopes.span_of(query), run.known.clone()),
                (run.record, run.skipped),
                run.protein,
            );
        }
        return Ok(());
    };
    if run.shows
        && !matches!(found, crate::seqid::relation::Found::Several { .. })
        && (!run.loads_found || subject.scope_utf8_read().is_none())
        && seen
            .note_found(
                query,
                ordinal,
                (keys, subject.alignment_id()),
                Some(found.weak()),
                (scopes.span_of(query), run.known.clone()),
                (run.record, run.skipped),
                run.protein,
            )
            .is_ok()
    {
        return Ok(());
    }
    crate::algorithm::common::database::refuse_id_of_a_query(subject, oid, Some(found), program)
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
/// serves the database sequence that its database's lookup gives (`ScopeDatabase::lookup`,
/// `SeqidLookup::seqid_to_oid`): deltablast's `-show_domain_hits` puts the domain database's
/// loader ahead of `-db`'s (probes `x.q2.nd0.15` and `x.qpd.16` of the second review of line PS
/// item PS15b-6). NCBI's report shows the found sequence's id, title and letters for the query,
/// and the report of the query before shows its hit with that id as this query (NCBI BLAST+
/// 2.17.0, probes `x.ps.qid`, `x.ps.q2n`, `x.pd.nohitE` of line PS item PS15b-4; a query of a
/// later batch with the id: `C.dup.it1.15` and `C2.gap.it1.15` of the review of item PS15b-6; a
/// weak match in a later batch such as `gb|AB000001|` finding `gb|AB000001.1|` or
/// `ref|AB000001.1|`, or `sp||NAMEC_HUMAN` <-> `sp|P01003.1|NAMEC_HUMAN`: probes of PR #1875 R2).
/// LOSAT refuses such a query (`Err` with the refusal); a query that neither lookup finds is `Ok`.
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
/// one not found (blastxml2_format.cpp:586-594); no row reaches that state. The callers ask for
/// every searched FASTA query of a run that writes those reports (`blast_xml2::queries_dropped`)
/// before its search.
pub(crate) fn refuse_found_dropped_query(
    query_id: &crate::seqid::ParsedSeqId,
    scope: Option<crate::seqid::relation::QueryFinds<'_>>,
    databases: &[ScopeDatabase<'_, '_>],
    program: &str,
) -> anyhow::Result<()> {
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
    for database in databases {
        let sequence = database.sequence;
        let fails = || format!("a {sequence} (the lookup of the id fails)");
        let found = match database.lookup.map(|lookup| lookup.seqid_to_oid(query_id)) {
            Some(Ok(None)) => continue,
            Some(Ok(Some(oid))) => format!("the {sequence} {oid}"),
            Some(Err(error))
                if error.ncbi_message().as_deref()
                    == Some(crate::seqdb::tax_files::NO_ACCESSION_INFO.as_bytes()) =>
            {
                match database
                    .indexed
                    .map(|indexed| indexed.seqid_to_oids(query_id, true))
                {
                    Some(Ok(oids)) => match oids.first() {
                        None => continue,
                        Some(oid) => format!(
                            "the {sequence} {oid} (NCBI BLAST+'s lookup of the id fails on a database \
                             without the accession table, but gives that sequence once the run \
                             has loaded it)"
                        ),
                    },
                    Some(Err(_)) | None => fails(),
                }
            }
            Some(Err(_)) | None => fails(),
        };
        anyhow::bail!(
            "the query {id} has the Seq-id of {found}: NCBI BLAST+ makes the XML2 and JSON \
             reports (outfmt 13 to 16) of psiblast's and deltablast's FASTA queries against a \
             database after it drops the query from its scope, and shows that database sequence \
             for the query; this is not supported by LOSAT's {program}"
        )
    }
    Ok(())
}

/// A BLAST database whose data loader NCBI's scope asks for a dropped query's Seq-id
/// ([`refuse_found_dropped_query`]): the lookup of its ids (`lookup`, `None` where its lookup files
/// do not open), that lookup in its files with the accession table (`indexed`), and the words that
/// name its sequences in the refusal (`sequence`: [`DATABASE_SEQUENCE`] for `-db`).
pub(crate) struct ScopeDatabase<'l, 'd> {
    pub(crate) sequence: &'static str,
    pub(crate) lookup: Option<&'l crate::seqdb::lookup::SeqidLookup<'d>>,
    pub(crate) indexed: Option<&'l crate::seqdb::lookup::SeqidLookup<'d>>,
}

/// [`ScopeDatabase::sequence`] of `-db`.
pub(crate) const DATABASE_SEQUENCE: &str = "database sequence";

/// [`ScopeDatabase::sequence`] of deltablast's domain database (`-show_domain_hits`).
pub(crate) const DOMAIN_DATABASE_SEQUENCE: &str = "domain database (-rpsdb) sequence";

/// Whether the scope of a batch's queries finds a query for the reported database sequence
/// `subject` by a generated id (`generated`, `query_batch::GeneratedQueries::found`), noted in
/// `seen` for the run's searched query `query` and the sequence's ordinal id `ordinal` where it
/// does and NCBI's scope at the batch's prefetch holds that query
/// (`GeneratedQueries::held_at_prefetch`: not a later batch's of outfmt 5, which the prefetch
/// looks up and loads, `common::database::PrefetchQueries::finds`) ([`FoundShown::note_generated`]:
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
    let Some(found) = generated.found(subject) else {
        return false;
    };
    if generated.held_at_prefetch(subject) {
        let record = generated.found_record(found);
        seen.note_generated(
            (query, ordinal),
            record.map(|(record, _)| record),
            record.is_some_and(|(_, protein)| protein),
        );
    }
    true
}

/// What the refusals of a sequence found by a generated id call that id: the local id that LOSAT
/// generates for a FASTA query read without `-parse_deflines` (`Query_N`), or the id of the PSSM
/// query of `-in_pssm` that a report shows as a local id (`lcl|myprot`).
pub(crate) const GENERATED_QUERY_ID: &str = "the id of a query (generated, or the PSSM's)";

// NCBI reference (598d8ae6): c++/src/app/blast/psiblast_app.cpp:281-310 (the round's report,
// then `ComputePssmForNextIteration` of the query's Bioseq and the round's Seq-aligns)
/// `check`'s refusal of a sequence found by a generated id whose only difference is psiblast's
/// next PSSM, or the one it saves ([`SEARCH_EFFECT`]): NCBI makes that PSSM after the report of
/// the round, so the caller writes the round's report first and gives the refusal where the
/// PSSM is made (the round's outcome, `rounds::RoundOutcome::next`; the PSSM that one round of
/// `-save_pssm_after_last_round` saves, after its query's report, `psiblast::pssm::PssmStop`,
/// line RG item X7-1r), or none where the round makes no PSSM (review 2 of line RG item X7-1, S4).
#[derive(Debug)]
pub(crate) struct AfterRoundReport(pub(crate) anyhow::Error);

impl std::fmt::Display for AfterRoundReport {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "{}", self.0)
    }
}

impl std::error::Error for AfterRoundReport {}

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

#[cfg(test)]
#[path = "query_bioseq_tests.rs"]
mod tests;
