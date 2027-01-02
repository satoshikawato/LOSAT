//! The records of the sequences that a hit aligned.
//!
//! In an archive object without a database the subject's record is the one with exactly the hit's
//! Seq-id. An archive can hold another sequence under that id (the writer of a `-subject` archive
//! looks each record up by its id again, and a query location is an id alone, also in an object
//! with a database), so where a record can stand in another's place the archive's own count of
//! identical letters tells whether it is the aligned one ([`prove`], [`prove_located`]). What it
//! does not tell is refused, and so is, where the object shows that a sequence was lost
//! ([`OwnRecords::shows_a_loss`]), an id by which no search names the record that has it
//! ([`names`]).

use std::cell::RefCell;
use std::hash::{Hash, Hasher};
use std::ops::Range;

use anyhow::Result;
use rustc_hash::{FxHashMap, FxHashSet, FxHasher};

use super::formatter_options::gapped_search;
use super::refusals::Refusal;
use super::tabular::{
    bioseq_aa, genetic_codes, map_sequence, object_queries, prefetch_object, prefetches,
    LetterCache, ObjectInputs, QueryLookups, ScopeBioseqs, SubjectSource, Subjects,
};
use crate::blastinput::db_mask::MaskKind;
use crate::report::archive::read::options::EProgram;
use crate::report::archive::read::queries::seq_vector::SeqMap;
use crate::report::archive::read::request::{Bioseq, Queries, Request, Subject};
use crate::report::query_anchored::aln_vec::{AlnMap, MapBuffers};
use crate::report::serial::asn_types::table::{member, named};
use crate::report::serial::asn_types::view::V;
use crate::report::serial::asn_types::Value;
use crate::report::serial::seqalign::Strand;
use crate::report::serial::seqalign_read::{iter_set, PairDenseg, ReadAlign};
use crate::report::tabular_seqalign::{
    pair_denseg, row_extent, GeneticCodes, RowLetters, RowSource,
};
use crate::seqdb::{MaskChoice, MaskRanges, SeqDb, SeqType};
use crate::seqid::defline_set::{compare, match_keys_hashed, Sic};
use crate::seqid::relation::weak_match_may_hold;
use crate::seqid::ParsedSeqId;

/// The records of a list by each of their Seq-ids: the first that holds it, and all of them where
/// two that are not equal do.
#[derive(Default)]
struct Records<'r> {
    first: FxHashMap<&'r ParsedSeqId, usize>,
    unlike: FxHashMap<&'r ParsedSeqId, Vec<usize>>,
    /// The places whose record has an id that another place holds too.
    repeated: FxHashSet<usize>,
    /// The ids that more than one place holds, by equal records or unlike ones.
    held_twice: FxHashSet<&'r ParsedSeqId>,
}

fn equal(one: Bioseq<'_>, other: Bioseq<'_>) -> bool {
    one.place() == other.place() || one.value().value == other.value().value
}

// NCBI reference (598d8ae6): c++/src/algo/blast/blastinput/blast_fasta_input.cpp:463
// NCBI reference (598d8ae6): c++/src/algo/blast/api/seqinfosrc_seqvec.cpp:61-77
// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_seqalign.cpp:1579-1586, 1770-1773
/// Whether a search names the sequence of `record` by `id`: by its best id
/// (`FindBestChoice` by `BestRank`), which the locations of the queries and of the `-subject`
/// sequences have, and so the Seq-aligns. Where the record has `id` as another of its ids, the
/// sequence searched was another one.
fn names(record: Bioseq<'_>, id: &ParsedSeqId) -> bool {
    record.best_id() == Some(id)
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:2295-2301
/// The query records of an archive's objects without a database, by a hash of what a report shows
/// of each ([`QueriesBefore::mark`]). NCBI's search keeps the queries of its earlier batches in the
/// scope of a `-subject` search, so the records of a later object can be theirs. The batches of one
/// search are objects one after the other of one program, one service and one number of `-subject`
/// records; the queries of an object that differs in these are none of the next one's scope.
#[derive(Clone, Default)]
pub(super) struct QueriesBefore {
    /// The search of `earlier` ([`QueriesBefore::begin`]).
    search: u64,
    /// Those of the search's objects before the current one.
    earlier: FxHashSet<u64>,
    current: Vec<u64>,
}

impl QueriesBefore {
    /// Equal for equal records.
    fn mark(record: Bioseq<'_>) -> u64 {
        let mut state = FxHasher::default();
        (record.best_id(), record.length(), record.title()).hash(&mut state);
        state.finish()
    }

    /// The object of `request` begins.
    pub(super) fn begin(&mut self, request: &Request) {
        let subjects = request.subject.bioseqs().len();
        let mut state = FxHasher::default();
        (&request.program, &request.service, subjects).hash(&mut state);
        let search = state.finish();
        if self.search != search {
            self.search = search;
            self.earlier.clear();
        }
    }

    pub(super) fn next_object(&mut self) {
        self.earlier.extend(self.current.drain(..));
    }

    pub(super) fn note<'r>(&mut self, queries: impl Iterator<Item = Bioseq<'r>>) {
        self.current.extend(queries.map(Self::mark));
    }

    /// Whether `record` can be a query's of an earlier object.
    pub(super) fn hold(&self, record: Bioseq<'_>) -> bool {
        !self.earlier.is_empty() && self.earlier.contains(&Self::mark(record))
    }
}

impl<'r> Records<'r> {
    /// The records that `get` gives for the places below `count` (`None`: none there).
    fn new(count: usize, get: impl Fn(usize) -> Option<Bioseq<'r>>) -> Self {
        let mut records = Records::default();
        records.first.reserve(count);
        for at in 0..count {
            let Some(bioseq) = get(at) else { continue };
            for id in bioseq.ids() {
                let first = *records.first.entry(id).or_insert(at);
                let held = |at: usize| get(at).is_some_and(|held| equal(held, bioseq));
                if first == at {
                    continue;
                }
                records.repeated.extend([first, at]);
                records.held_twice.insert(id);
                if held(first) {
                    continue;
                }
                let holders = records.unlike.entry(id).or_insert_with(|| vec![first]);
                if !holders.iter().any(|&at| held(at)) {
                    holders.push(at);
                }
            }
        }
        records
    }

    /// The records that hold `id`, the first first; equal ones are one.
    fn holding(&self, id: &ParsedSeqId) -> impl Iterator<Item = usize> + '_ {
        let unlike = self.unlike.get(id);
        let first = self.first.get(id).filter(|_| unlike.is_none());
        first
            .into_iter()
            .chain(unlike.into_iter().flatten())
            .copied()
    }
}

/// Whether NCBI's lookup of `id` takes the id `held`, or may.
fn matches(id: &ParsedSeqId, held: &ParsedSeqId) -> bool {
    compare(id, held) == Sic::Yes || weak_match_may_hold(id, held)
}

/// The record of a hit's subject.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum Own {
    /// A query's, by its place.
    Query(usize),
    /// A `-subject` record, by its place.
    Subject(usize),
}

/// The query and `-subject` records of an object without a database, by exact Seq-id.
pub(super) struct OwnRecords<'r> {
    queries: Vec<Option<Bioseq<'r>>>,
    subjects: Vec<Bioseq<'r>>,
    by_query: Records<'r>,
    by_subject: Records<'r>,
    /// Whether the object is the archive's first, where the first of unlike records counts.
    first_object: bool,
    /// The ids of the queries' records that the `-subject` list holds too, by their keys
    /// (`match_keys_hashed`).
    listed_queries: FxHashMap<u64, Vec<&'r ParsedSeqId>>,
    /// The places of the `-subject` records that can be queries of the objects before
    /// ([`QueriesBefore::hold`]).
    earlier_listed: FxHashSet<usize>,
    /// The ids asked that match no record.
    held_by_none: RefCell<FxHashSet<ParsedSeqId>>,
}

impl<'r> OwnRecords<'r> {
    /// Of the queries `queries` (a location's is the `-subject` record found for it, `None` where
    /// none is) and the records `subjects`.
    pub(super) fn new(
        queries: Vec<Option<Bioseq<'r>>>,
        subjects: Vec<Bioseq<'r>>,
        first_object: bool,
    ) -> Self {
        OwnRecords {
            by_query: Records::new(queries.len(), |at| queries[at]),
            by_subject: Records::new(subjects.len(), |at| Some(subjects[at])),
            queries,
            subjects,
            first_object,
            listed_queries: FxHashMap::default(),
            earlier_listed: FxHashSet::default(),
            held_by_none: RefCell::default(),
        }
    }

    /// Whether the `-subject` list holds the record `query`.
    fn lists(&self, query: Bioseq<'r>) -> bool {
        query.ids().any(|id| {
            let mut places = self.by_subject.holding(id);
            places.any(|at| equal(self.subjects[at], query))
        })
    }

    /// The records with the places of the queries among them, those of the objects before
    /// (`before`) too: what [`OwnRecords::shows_a_loss`] and [`OwnRecords::in_a_like_place`] read.
    fn with_listed_queries(mut self, before: &QueriesBefore) -> Self {
        self.earlier_listed = (0..self.subjects.len())
            .filter(|&at| before.hold(self.subjects[at]))
            .collect();
        let queries = self.queries.iter().flatten().copied();
        let queries = queries.filter(|&query| self.lists(query));
        let mut listed: FxHashMap<u64, Vec<&ParsedSeqId>> = FxHashMap::default();
        let earlier = self.earlier_listed.iter().map(|&at| self.subjects[at]);
        for query in queries.chain(earlier) {
            for id in query.ids() {
                match_keys_hashed::<FxHasher>(id, |key| {
                    listed.entry(key).or_default().push(id);
                });
            }
        }
        self.listed_queries = listed;
        self
    }

    /// The `-subject` record of a query location's Seq-id; `None` where no record matches it.
    pub(super) fn located(&self, id: &ParsedSeqId) -> Result<Option<usize>> {
        match self.by_subject.holding(id).next() {
            Some(_) if !self.first_object && self.by_subject.unlike.contains_key(id) => {
                Err(lost(id))
            }
            Some(at) => Ok(Some(at)),
            None => self.no_exact(id).map(|()| None),
        }
    }

    /// The records with the queries `queries` in place of those held.
    fn with_queries(mut self, queries: Vec<Option<Bioseq<'r>>>) -> Self {
        self.by_query = Records::new(queries.len(), |at| queries[at]);
        self.queries = queries;
        self
    }

    /// The record of the hit's subject `id`; `None` where no record matches it. A `-subject` record
    /// equal to a query's of the id is that query's.
    pub(super) fn subject(&self, id: &ParsedSeqId) -> Result<Option<Own>> {
        let query = |of: Option<Bioseq<'r>>| {
            (self.by_query.holding(id)).find(|&q| match (of, self.queries[q]) {
                (Some(of), Some(held)) => equal(of, held),
                _ => of.is_none(),
            })
        };
        let listed = self.by_subject.first.contains_key(id);
        if let Some(q) = (!listed).then(|| query(None)).flatten() {
            return Ok(Some(Own::Query(q)));
        }
        Ok(self
            .located(id)?
            .map(|at| query(Some(self.subjects[at])).map_or(Own::Subject(at), Own::Query)))
    }

    /// The number of the record of the hit's subject `id` (from 1), 0 where none is known.
    fn number(&self, id: &ParsedSeqId) -> u32 {
        let at = match self.subject(id) {
            Ok(Some(Own::Query(q))) => 1 + q,
            Ok(Some(Own::Subject(at))) => 1 + self.queries.len() + at,
            _ => 0,
        };
        u32::try_from(at).unwrap_or(u32::MAX)
    }

    /// Whether a record is found for the hit's subject `id`.
    pub(super) fn holds(&self, id: &ParsedSeqId) -> Result<bool> {
        if self.by_query.first.contains_key(id) || self.by_subject.first.contains_key(id) {
            return Ok(true);
        }
        self.no_exact(id).map(|()| false)
    }

    /// An `id` that no record has exactly: refused where a record's id matches it, as the archive
    /// then lost the sequence.
    fn no_exact(&self, id: &ParsedSeqId) -> Result<()> {
        if self.held_by_none.borrow().contains(id) {
            return Ok(());
        }
        let mut bioseqs = self.queries.iter().flatten().chain(&self.subjects);
        if bioseqs.any(|bioseq| bioseq.ids().any(|held| matches(id, held))) {
            return Err(lost(id));
        }
        self.held_by_none.borrow_mut().insert(id.clone());
        Ok(())
    }

    // NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1072-1087
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/objmgr_query_data.cpp:60-69
    /// Whether the object shows that its writer lost a sequence. NCBI writes in each place of the
    /// `-subject` list the record that its scope gives for the best id of the place's sequence. That
    /// is another one only where a query's record stands there, or another `-subject` sequence's,
    /// which then has two places, or has the id with the sequence that it displaced. So where no
    /// record and no id has two places and no query's record is listed, each id is of its own
    /// record, also where the writer named a sequence by another id than NCBI's search does.
    fn shows_a_loss(&self) -> bool {
        !self.by_subject.repeated.is_empty()
            || !self.by_query.repeated.is_empty()
            || !self.listed_queries.is_empty()
    }

    // NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:2117-2157
    // NCBI reference (598d8ae6): c++/src/objmgr/scope_info.cpp:865-884
    /// Whether the `-subject` list holds a query's record under an id that only matches the hit's
    /// `id`: NCBI's lookup of `id` takes that record before a `-subject` one of exactly `id`, so
    /// the one of `id` stands in the place of another sequence.
    fn in_a_like_place(&self, id: &ParsedSeqId) -> bool {
        if self.listed_queries.is_empty() {
            return false;
        }
        let mut like = false;
        let is_like = |&held: &&ParsedSeqId| held != id && matches(id, held);
        // An accession alone of these two can match a name, whose key is another.
        if matches!(id, ParsedSeqId::Pir(_) | ParsedSeqId::Prf(_)) {
            return self.listed_queries.values().flatten().any(&is_like);
        }
        match_keys_hashed::<FxHasher>(id, |key| {
            let mut held = self.listed_queries.get(&key).into_iter().flatten();
            like |= held.any(&is_like);
        });
        like
    }

    /// The record of the hit's subject `id`, and whether no other sequence can stand in its place.
    /// A hit that is shown (`hits`) is refused where two places of the `-subject` list hold its
    /// id, and, in an object that lost a sequence ([`OwnRecords::shows_a_loss`]), where no search
    /// names the record by it ([`names`]).
    fn hit(&self, id: &ParsedSeqId, hits: Hits) -> Result<Option<(Own, bool)>> {
        let Some(own) = self.subject(id)? else {
            return Ok(None);
        };
        let record = match own {
            Own::Query(at) => self.queries[at],
            Own::Subject(at) => Some(self.subjects[at]),
        };
        let named = record.is_some_and(|record| names(record, id));
        let lost_here = || self.by_subject.held_twice.contains(id) || !named && self.shows_a_loss();
        if hits == Hits::Shown && lost_here() {
            return Err(lost(id));
        }
        let alone = match own {
            Own::Query(_) => false,
            Own::Subject(at) => {
                named
                    && !self.by_subject.repeated.contains(&at)
                    && !self.earlier_listed.contains(&at)
            }
        };
        Ok(Some((own, alone && !self.in_a_like_place(id))))
    }
}

/// Which subject ids of an object's Seq-aligns are of one hit: those that match
/// (`CSeq_id::Match`, NCBI's rule) and name one record. Two records whose ids only match are two
/// hits.
#[derive(Debug, Default, PartialEq, Eq)]
pub(super) struct HitIds {
    /// The number of each id's record (from 1) where ids that match can name several; else, and
    /// with a database, empty: the ids tell.
    records: FxHashMap<ParsedSeqId, u32>,
}

impl HitIds {
    /// Of the subject ids of `alignments`, those of an object without a database whose records are
    /// `records`; an id whose record is not known is told by its match alone.
    pub(super) fn of(records: &OwnRecords<'_>, alignments: &[V<'_>]) -> Self {
        let mut found: FxHashMap<&ParsedSeqId, u32> = FxHashMap::default();
        let mut last = None;
        for align in iter_set(alignments, true) {
            let Ok(id) = align.seq_id(1) else { continue };
            if last.replace(id) != Some(id) {
                found.entry(id).or_insert_with(|| records.number(id));
            }
        }
        // Ids that match share a key.
        let mut holders: FxHashMap<u64, u32> = FxHashMap::default();
        let mut apart = false;
        for (&id, &record) in &found {
            match_keys_hashed::<FxHasher>(id, |key| {
                apart |= *holders.entry(key).or_insert(record) != record;
            });
        }
        let records = match apart {
            true => found.into_iter().map(|(id, at)| (id.clone(), at)).collect(),
            false => FxHashMap::default(),
        };
        HitIds { records }
    }

    /// Whether the match of two ids tells whether they are of one hit.
    pub(super) fn tell(&self) -> bool {
        self.records.is_empty()
    }

    /// The number of the record of `id`; 0 where the ids tell.
    pub(super) fn record(&self, id: &ParsedSeqId) -> u32 {
        if self.tell() {
            return 0;
        }
        self.records.get(id).copied().unwrap_or(0)
    }

    /// Whether the subject ids `a` and `b` are of one hit.
    #[inline]
    pub(super) fn same(&self, a: &ParsedSeqId, b: &ParsedSeqId) -> bool {
        compare(a, b) == Sic::Yes && (self.tell() || self.record(a) == self.record(b))
    }
}

/// Whether the report shows the hits' sequences or what belongs to them (a title, a length), or
/// copies the archive's records and hits as they stand (`-outfmt 11`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum Hits {
    Shown,
    Copied,
}

/// The refusal of a hit of `id` whose sequence the archive does not hold.
pub(super) fn lost(id: &ParsedSeqId) -> anyhow::Error {
    let mut text = Vec::new();
    crate::seqid::label::fasta(id, &mut text);
    Refusal::LostSequence(String::from_utf8_lossy(&text).into_owned()).into()
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1066-1088
// NCBI reference (598d8ae6): c++/src/algo/blast/api/objmgr_query_data.cpp:60-69
// NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:148-168, 187-211, 231-246
// NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_objmgr_tools.cpp:308-321
// (NCBI's archive writer and formatter look each sequence up by its id alone.)
/// Which subject ids of an object without a database are of one hit. Before its first byte, a hit
/// whose record is not the sequence aligned is refused: the identical letters of the two records
/// along the Seq-align are not the archive's count (`num_ident`). A letter that a search replaces,
/// or an ambiguous one, may count or not (tblastn's counts leave out masked letters, which is not
/// told here: refused). A row whose records can stand in no other's place ([`OwnRecords::hit`])
/// reads no letter; a Seq-align without a count is left to the formats.
///
/// Near variants have equal counts, so of what is shown these are refused whatever the count: a
/// hit whose id two places of the `-subject` list hold (NCBI lists one of two unlike records in
/// both); in an object that lost a sequence ([`OwnRecords::shows_a_loss`]), a hit or a query of an
/// id by which no search names the record that has it ([`names`]); and a query's location of such an
/// id in any object, as the archive holds no record of the query that would show its loss. (A query
/// record is the sequence searched: NCBI's search and its archive writer read it by one location in
/// one scope, but the `-subject` records in two.)
pub(super) fn prove(
    inputs: &ObjectInputs<'_>,
    request: &Request,
    sets: &[Range<usize>],
    alignments: &[V<'_>],
    hits: Hits,
) -> Result<HitIds> {
    let first_object = inputs.loaders.first_object();
    let (ungapped, codes) = (
        !gapped_search(inputs.searched),
        genetic_codes(inputs.searched),
    );
    // NCBI reference (598d8ae6): c++/include/algo/blast/api/sseqloc.hpp:79-95
    // NCBI reference (598d8ae6): c++/src/algo/blast/api/blast_setup_cxx.cpp:800-810
    // NCBI reference (598d8ae6): c++/src/algo/blast/core/blast_engine.c:1462-1464
    // NCBI's search reads a translated `-subject` record by the standard code, whatever
    // `-db_gencode` says; LOSAT's by the option.
    let standard = (codes.numbers[1] > 1).then(|| GeneticCodes::new(codes.numbers[0], 1));
    let nucleotide_query = request.query_is_nucleotide();
    let subjects = request.subject.bioseqs();
    let queries: Vec<Option<Bioseq<'_>>> =
        request.queries.bioseqs().into_iter().map(Some).collect();
    let mut records = OwnRecords::new(queries, subjects, first_object);
    let shown = hits == Hits::Shown;
    let before = inputs.loaders.queries_before(request);
    // The places of the locations' records, and which of them a whole hit proves to be the query's.
    let mut places: Vec<Option<usize>> = Vec::new();
    let mut whole: Vec<bool> = Vec::new();
    if records.queries.is_empty() {
        for loc in request.queries.seq_locs() {
            // NCBI reference (598d8ae6): c++/src/algo/blast/api/search_strategy.cpp:649-656
            places.push(match super::tabular::location_id(&loc) {
                Some(id) => {
                    let at = records.located(id)?;
                    if shown && at.is_some_and(|at| !names(records.subjects[at], id)) {
                        return Err(lost(id));
                    }
                    at
                }
                None => None,
            });
        }
        let queries = places.iter().map(|at| at.map(|at| records.subjects[at]));
        let queries = queries.collect();
        records = records.with_queries(queries).with_listed_queries(&before);
        for (loc, query) in request.queries.seq_locs().zip(&records.queries) {
            let length = query.and_then(Bioseq::length);
            if let Some(id) = length.and_then(|length| other_end(&loc, request, length)) {
                return Err(lost(id));
            }
        }
        // Two locations of one record: it is not both queries'.
        let mut located = FxHashSet::default();
        let twice: FxHashSet<usize> = (places.iter().flatten().copied())
            .filter(|&at| !located.insert(at))
            .collect();
        whole = whole_queries(sets, request, |q, length, set| {
            let alone = |at: &usize| {
                !records.by_subject.repeated.contains(at)
                    && !records.earlier_listed.contains(at)
                    && !twice.contains(at)
            };
            let Some(at) = places[q].filter(alone) else {
                return false;
            };
            let own = |align: &ReadAlign<'_>| match align.seq_id(1).map(|id| records.subject(id)) {
                Ok(Ok(Some(Own::Query(own)))) => own == q,
                _ => false,
            };
            records.subjects[at].length() == Some(length)
                && iter_set(&alignments[set], false)
                    .any(|align| is_whole(&align, length) && own(&align))
        });
    } else {
        records = records.with_listed_queries(&before);
    }
    let located = !places.is_empty();
    // The maps read last: the rows of a query and a hit read the same two.
    let mut maps: [Option<(usize, SeqMap<'_>)>; 2] = [None, None];
    // The subject's id of the row before, and what `OwnRecords::hit` gives for it.
    let mut last: Option<(&ParsedSeqId, Option<(Own, bool)>)> = None;
    for (q, set) in sets.iter().enumerate() {
        // The query's id of the row before, and whether the query's record alone has its place.
        let mut named: Option<(&ParsedSeqId, bool)> = None;
        // In a later batch NCBI's scope can give the `-subject` record of a query's id for the query,
        // also one of the other molecule, with which its search finds nothing.
        if shown && set.is_empty() {
            let query = records.queries.get(q).copied().flatten();
            let other = query.filter(|&query| nucleotide_query == bioseq_aa(query));
            let listed = other.filter(|&query| records.lists(query));
            if let Some(id) = listed.and_then(Bioseq::best_id) {
                return Err(lost(id));
            }
        }
        for align in iter_set(&alignments[set.clone()], ungapped && !set.is_empty()) {
            let Ok(id) = align.seq_id(1) else { continue };
            let found = match last.filter(|&(of, _)| of == id) {
                Some((_, found)) => found,
                None => records.hit(id, hits)?,
            };
            last = Some((id, found));
            let (Some((own, alone)), Some(&Some(query))) = (found, records.queries.get(q)) else {
                continue;
            };
            let query_id = align.seq_id(0).unwrap_or(id);
            // A record of the other molecule under the query's id is another sequence.
            if nucleotide_query == bioseq_aa(query) {
                return Err(lost(query_id));
            }
            let proven = if located {
                // The letters that a proven query's record shares with a hit's place are the
                // subject's too.
                whole[q]
                    && match own {
                        Own::Subject(_) => alone,
                        Own::Query(at) => {
                            let length = records.queries[at].and_then(Bioseq::length);
                            whole[at] && length.is_some_and(|len| subject_within(&align, len))
                        }
                    }
            } else {
                let (_, query_alone) = match named.filter(|&(last, _)| last == query_id) {
                    Some(known) => known,
                    None if names(query, query_id) => {
                        (query_id, !records.by_query.repeated.contains(&q))
                    }
                    None if shown && records.shows_a_loss() => return Err(lost(query_id)),
                    None => (query_id, false),
                };
                named = Some((query_id, query_alone));
                query_alone && alone
            };
            if proven {
                continue;
            }
            let Ok(count) = align.scores().map(|scores| scores.num_ident) else {
                continue;
            };
            if count < 0 {
                continue;
            }
            let subject = match own {
                Own::Query(at) => records.queries[at].unwrap_or(query),
                Own::Subject(at) => records.subjects[at],
            };
            let mut fits = |codes: &GeneticCodes| {
                identical(&align, [query, subject], &mut maps, codes)
                    .is_some_and(|(low, high)| (low..=high).contains(&count))
            };
            if !fits(&codes) && !standard.as_ref().is_some_and(fits) {
                return Err(lost(id));
            }
        }
    }
    drop(before);
    let queries = records.queries.iter().flatten().copied();
    inputs.loaders.note_queries(queries);
    Ok(HitIds::of(&records, alignments))
}

/// Of each query location, whether it has Seq-aligns, begins at its query's first letter and holds
/// for `proven` (its place, its length, its set).
fn whole_queries(
    sets: &[Range<usize>],
    request: &Request,
    mut proven: impl FnMut(usize, i64, Range<usize>) -> bool,
) -> Vec<bool> {
    let locs = request.queries.seq_locs().zip(sets).enumerate();
    locs.map(|(q, (loc, set))| match loc.choice() {
        ("int", int) if !set.is_empty() && int.field(member::seq_interval::FROM).int() == 0 => {
            let length = int.field(member::seq_interval::TO).int() + 1;
            proven(q, length, set.clone())
        }
        _ => false,
    })
    .collect()
}

/// The value of the object's own option `name`, of the kind `kind`.
fn own_param<'r>(request: &'r Request, name: &[u8], kind: &str) -> Option<V<'r>> {
    let mut params = request.params().iter().filter(|param| param.name == name);
    params.find_map(|param| match param.value().choice() {
        (choice, value) if choice == kind => Some(value),
        _ => None,
    })
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/search_strategy.cpp:500-516
// NCBI reference (598d8ae6): c++/src/algo/blast/api/seqsrc_seqdb.cpp:318-355
/// The algorithm of `db` whose masks the search wrote over the letters of the database's sequences
/// before it counted the identical ones (`-db_hard_mask`, by its name or its id).
fn hard_mask(request: &Request, db: &SeqDb) -> Option<i32> {
    let kind = own_param(request, b"SubjectMaskingType", "integer")?.int();
    if kind != MaskKind::Hard as i64 {
        return None;
    }
    let algorithms = db.mask_algorithms().ok()?;
    let choice = match own_param(request, b"DbFilteringAlgorithmKey", "string") {
        Some(name) => MaskChoice::Name(name.str()),
        None => {
            let id = own_param(request, b"DbFilteringAlgorithmId", "integer")?.int();
            MaskChoice::Id(i32::try_from(id).ok()?)
        }
    };
    choice.id_in(Some(algorithms))
}

// NCBI reference (598d8ae6): c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1518-1539
/// The letters `held` of the sequence `ordinal` of `db`, from its place `from` on, with `X` (`N` in
/// a nucleotide) over those that `algorithm` masked; `None` where its masks do not read.
fn masked_letters(
    (db, algorithm): (&SeqDb, i32),
    (ordinal, protein): (u32, bool),
    (held, from): (&[u8], u64),
) -> Option<Vec<u8>> {
    let at = db.locate_oid(db.oid(ordinal).get()).ok()?;
    let MaskRanges::Ranges(ranges) = db.mask_ranges_at(at, algorithm).ok()? else {
        return None;
    };
    let ranges = ranges
        .iter()
        .map(|&(start, end)| (start.into(), end.into()));
    let letter = if protein { b'X' } else { b'N' };
    Some(written_over((held, from), ranges, letter))
}

/// The letters `held` of a sequence, from its place `from` on, with `letter` over the half-open
/// `ranges` of the sequence.
fn written_over(
    (held, from): (&[u8], u64),
    ranges: impl Iterator<Item = (u64, u64)>,
    letter: u8,
) -> Vec<u8> {
    let mut letters = held.to_vec();
    let place = |at: u64| at.saturating_sub(from).min(held.len() as u64) as usize;
    for (start, end) in ranges {
        if let Some(masked) = letters.get_mut(place(start)..place(end)) {
            masked.fill(letter);
        }
    }
    letters
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/deltablast.cpp:90-127
/// The half-open ranges of the query `id` that `-lcase_masking` masked in a deltablast search,
/// whose PSSM has `X` for each of their letters: its counts leave them out. None in the other
/// programs, which count the letters of the query itself.
fn masked_in_pssm<'r>(
    request: &'r Request,
    id: &'r ParsedSeqId,
) -> impl Iterator<Item = (u64, u64)> + 'r {
    let delta = request.service == b"delta_blast";
    let params = request.params().iter().filter(move |_| delta);
    params
        .filter(|param| param.name == b"LCaseMask")
        .filter_map(|param| match param.value().choice() {
            ("query-mask", mask) => Some(mask.field(member::blast4_mask::LOCATIONS).items()),
            _ => None,
        })
        .flatten()
        .filter_map(|loc| match loc.choice() {
            ("packed-int", ranges) => Some(ranges.items()),
            _ => None,
        })
        .flatten()
        .filter(move |int| int.field(member::seq_interval::ID).seq_id() == id)
        .map(|int| {
            let end = |at| int.field(at).int().max(0) as u64;
            let (from, to) = (member::seq_interval::FROM, member::seq_interval::TO);
            (end(from), end(to) + 1)
        })
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/search_strategy.cpp:586-607
/// The id of the query location `loc` where it does not end as one of a record of `length` letters
/// does, at the last letter or by a `-query_loc`: the record is not the query's. The `-query_loc`
/// is the object's own (`RequiredEnd` of `request`), not that of the file's first search, whose
/// options NCBI's formatter keeps. NCBI writes it as it cuts the first query, which can be shorter
/// than a later one, and none where it leaves that one whole (a later query that it cuts is
/// refused then).
fn other_end<'r>(loc: &V<'r>, request: &Request, length: i64) -> Option<&'r ParsedSeqId> {
    let required = own_param(request, b"RequiredEnd", "integer").map(|end| end.int() & 0xFFFF_FFFF);
    let ends = required.map_or(length - 1, |end| end.min(length - 1))..length;
    match loc.choice() {
        ("int", int) if !ends.contains(&int.field(member::seq_interval::TO).int()) => {
            Some(int.field(member::seq_interval::ID).seq_id())
        }
        _ => None,
    }
}

/// Whether `align` pairs a whole query of `length` letters with the first letters of its subject,
/// all identical by the archive's count: the subject begins with the query.
fn is_whole(align: &ReadAlign<'_>, length: i64) -> bool {
    align
        .scores()
        .is_ok_and(|scores| scores.num_ident == length)
        && align.pair_dense_seg().is_ok_and(|pair| {
            pair.numseg() == 1
                && [pair.start(0), pair.start(1)] == [0, 0]
                && pair.widths == [1; 2]
                && !pair.strands.contains(&Strand::Minus)
        })
}

/// Whether the subject's row of `align` lies within a record of `length` letters.
fn subject_within(align: &ReadAlign<'_>, length: i64) -> bool {
    align.pair_dense_seg().is_ok_and(|pair| {
        let lens = pair.lens().iter().enumerate();
        pair.widths == [1; 2]
            && lens
                .filter(|&(segment, _)| pair.has_letters(2 * segment + 1))
                .all(|(segment, &len)| pair.start(2 * segment + 1) + i64::from(len) <= length)
    })
}

/// The queries of the last object of an XML2 or JSON document that holds no PSSM: those of the user,
/// of the query that the rounds after it search for ([`round_query`]).
pub(super) enum UserQueries {
    /// The records of the object, as read.
    Records(Queries),
    /// The database sequences that the object's locations name: the Seq-id and the ordinal id.
    Database(Vec<(ParsedSeqId, u32)>),
}

/// A query as a joined XML2 or JSON report compares it with the one before: a query Bioseq, or a
/// location with the sequence found for it.
#[derive(Clone, Copy)]
pub(super) enum JoinQuery<'r> {
    Record(Bioseq<'r>),
    Listed(V<'r>, Bioseq<'r>),
    Database(V<'r>, u32),
}

impl JoinQuery<'_> {
    /// Whether the two are one query: the whole records are equal, and the locations.
    pub(super) fn is(self, other: JoinQuery<'_>) -> bool {
        match (self, other) {
            (JoinQuery::Record(one), JoinQuery::Record(other)) => equal(one, other),
            (JoinQuery::Listed(at, one), JoinQuery::Listed(loc, other)) => {
                at.value == loc.value && equal(one, other)
            }
            (JoinQuery::Database(at, one), JoinQuery::Database(loc, other)) => {
                at.value == loc.value && one == other
            }
            _ => false,
        }
    }
}

/// Where the last query of an object is, among its queries and, for a location, the sequences.
#[derive(Clone, Copy, Debug)]
pub(super) enum QueryPlace {
    Record(usize),
    /// The location and the `-subject` record.
    Listed(usize, usize),
    /// The location and the ordinal id of the database's sequence.
    Database(usize, u32),
}

/// The last query of the objects before, without a PSSM, for [`JoinQuery`].
pub(super) enum LastQuery {
    /// A record of [`UserQueries::Records`], by its place.
    Record(usize),
    Listed(Value, Value),
    Database(Value, u32),
}

impl LastQuery {
    /// The query at `place` of an object of the queries `queries` and the subject `subject`, which
    /// no longer needs them (the records of a Bioseq-set are kept as [`UserQueries`]).
    pub(super) fn of(place: QueryPlace, queries: &mut Queries, subject: Subject) -> Option<Self> {
        let mut location = |at: usize| match queries {
            Queries::SeqLocList(locs) if at < locs.len() => Some(locs.swap_remove(at)),
            _ => None,
        };
        match (place, subject) {
            (QueryPlace::Record(at), _) => Some(LastQuery::Record(at)),
            (QueryPlace::Listed(q, at), Subject::Sequences(mut records)) if at < records.len() => {
                Some(LastQuery::Listed(location(q)?, records.swap_remove(at)))
            }
            (QueryPlace::Listed(..), _) => None,
            (QueryPlace::Database(q, ordinal), _) => {
                Some(LastQuery::Database(location(q)?, ordinal))
            }
        }
    }

    /// Whether the query is `query`; `users` are the records kept.
    pub(super) fn is(&self, users: Option<&UserQueries>, query: JoinQuery<'_>) -> bool {
        let location = |loc| V::new(named::SEQ_LOC, loc);
        match self {
            &LastQuery::Record(at) => match users {
                Some(UserQueries::Records(queries)) => (queries.bioseqs().get(at))
                    .is_some_and(|&record| JoinQuery::Record(record).is(query)),
                _ => false,
            },
            LastQuery::Listed(loc, record) => {
                let record = Bioseq::of(V::new(named::BIOSEQ, record));
                JoinQuery::Listed(location(loc), record).is(query)
            }
            LastQuery::Database(loc, ordinal) => {
                JoinQuery::Database(location(loc), *ordinal).is(query)
            }
        }
    }
}

/// The letters of `bioseq`, `None` where it stores none or not as many as it has.
pub(super) fn letters_of(bioseq: Bioseq<'_>) -> Option<Vec<u8>> {
    bioseq.seq_data()?;
    let (map, mut out) = (SeqMap::of(bioseq).ok()?, Vec::new());
    let end = map.length().ok()?;
    let whole = bioseq.length() == Some(i64::from(end));
    whole.then(|| map.letters(0, end, &mut out)).map(|()| out)
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/search_strategy.cpp:586-607
/// The start of the `-query_loc` of the object of `request`, its own `RequiredStart`: the options
/// that NCBI's formatter keeps are those of the file's first search. None where the range leaves
/// the object's first query whole.
pub(super) fn range_start(request: &Request) -> Option<u32> {
    let start = own_param(request, b"RequiredStart", "integer")?.int();
    u32::try_from(start & 0xFFFF_FFFF).ok()
}

/// Whether a PSSM of `length` letters can be of a query of `held` letters: the whole query, or the
/// part of it that begins at `start`, the `-query_loc` of its search.
pub(super) fn holds_part(held: i64, start: Option<u32>, length: i64) -> bool {
    held == length || start.is_some_and(|start| i64::from(start) + length <= held)
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/deltablast.cpp:90-127
/// The letters of the user's query `held` in the places of the letters `next` of a round's PSSM,
/// which has `X` where the search replaced or masked one, and of deltablast's the `-query_loc`
/// alone, which begins at `start` in `held`. `None` where the PSSM is not of that query.
fn part_of_round<'h>(held: &'h [u8], start: Option<u32>, next: &[u8]) -> Option<&'h [u8]> {
    let part = match held.len() == next.len() {
        true => held,
        false => held.get(start? as usize..)?.get(..next.len())?,
    };
    let mut pairs = part.iter().zip(next);
    pairs
        .all(|(held, next)| held == next || *next == b'X')
        .then_some(part)
}

/// Whether a round whose query has the letters `next` can be of the query of the round before,
/// `held` ([`part_of_round`]).
pub(super) fn one_query(held: &[u8], start: Option<u32>, next: &[u8]) -> bool {
    part_of_round(held, start, next).is_some()
}

/// The query record `bioseq` of a later round's PSSM with the letters of the user's query, for an
/// XML2 or JSON document: the PSSM's has `X` where the search replaced or masked one, and is of
/// the `-query_loc` from `start` on ([`part_of_round`]). `None` where the user's query has the same
/// letters there, or is another sequence (another id or length, another letter). `database` gives
/// the letters of the database's sequence of an ordinal id that can hold as many as asked
/// ([`holds_part`]). No letter is read before the lengths agree, nor of a record that stores none.
pub(super) fn round_query(
    users: &UserQueries,
    start: Option<u32>,
    database: impl Fn(u32, i64) -> Option<Vec<u8>>,
    bioseq: Bioseq<'_>,
) -> Option<Value> {
    let length = bioseq.length()?;
    let given = match users {
        UserQueries::Records(queries) => {
            let mut records = queries.bioseqs().into_iter();
            let record = records.find(|record| record.best_id() == bioseq.best_id())?;
            holds_part(record.length()?, start, length).then(|| letters_of(record))??
        }
        UserQueries::Database(sequences) => {
            let named = |(id, _): &&(ParsedSeqId, u32)| bioseq.ids().any(|held| held == id);
            let &(_, ordinal) = sequences.iter().find(named)?;
            bioseq.seq_data()?;
            database(ordinal, length)?
        }
    };
    let searched = letters_of(bioseq)?;
    let given = part_of_round(&given, start, &searched)?;
    if given == searched {
        return None;
    }
    let mut shown = bioseq.value().value.clone();
    let inst = member_mut(&mut shown, member::bioseq::INST.at)?;
    *member_mut(inst, member::seq_inst::SEQ_DATA.at)? = Value::Choice(
        member::seq_data::NCBIEAA.at,
        Box::new(Value::Str(given.to_vec())),
    );
    Some(shown)
}

/// The member at `at` of the SEQUENCE `value`, where set.
fn member_mut(value: &mut Value, at: u16) -> Option<&mut Value> {
    let Value::Sequence(members) = value else {
        return None;
    };
    let mut members = members.iter_mut();
    members.find(|(of, _)| *of == at).map(|(_, value)| value)
}

/// Refuses the unlike `-subject` records of one id in an object after the archive's first
/// (Q-LATER-TIE=A), for `-outfmt 11`, which writes each record.
pub(super) fn check_listed(request: &Request, first_object: bool) -> Result<()> {
    let subjects = request.subject.bioseqs();
    let unlike = Records::new(subjects.len(), |at| Some(subjects[at])).unlike;
    match unlike.iter().min_by_key(|(_, holders)| holders[1]) {
        Some((id, _)) if !first_object => Err(lost(id)),
        _ => Ok(()),
    }
}

/// [`HitIds`] of an object without a database for the formats that show no sequence.
pub(super) fn hit_ids(request: &Request, alignments: &[V<'_>], first_object: bool) -> HitIds {
    let queries = request.queries.bioseqs().into_iter().map(Some).collect();
    let records = OwnRecords::new(queries, request.subject.bioseqs(), first_object);
    HitIds::of(&records, alignments)
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:187-221
/// [`prove`] for the queries that are locations in an object with a database: NCBI's formatter
/// takes the database's record of a location's id as the query, also where the query was another
/// sequence. The lookups are the report's own, in its order, on a copy of the run's loaders (the
/// report makes them again). Of the letters that the search masked in the database ([`hard_mask`])
/// a hit's count has all or none, and none of those of the query that a PSSM does not hold
/// ([`masked_in_pssm`]; [`can_count`]). A hit whose lookup fails is not proved: the report ends
/// there, or its limit of hits leaves that one out.
pub(super) fn prove_located(
    inputs: &ObjectInputs<'_>,
    request: &Request,
    sets: &[Range<usize>],
    alignments: &[V<'_>],
) -> Result<()> {
    if database_whole(inputs, request, sets, alignments) {
        return Ok(());
    }
    let loaders = inputs.loaders.clone();
    let inputs = &ObjectInputs {
        loaders: &loaders,
        ..*inputs
    };
    let format = inputs.formats();
    let listed = request.subject.bioseqs();
    let (Ok(queries), Ok(limit)) = (
        object_queries(inputs, &request.queries, &listed, format),
        crate::blastinput::app::prefetch_seqs_limit(),
    ) else {
        return Ok(());
    };
    let scope = ScopeBioseqs::of_object(inputs, &queries, &listed, sets, alignments);
    let (mut subjects, mut lookups) = (Subjects::default(), QueryLookups::new());
    if sets.len() > queries.len() {
        return Ok(());
    }
    if prefetches(limit, sets) {
        // Where the prefetch fails, each lookup below is made for itself.
        let _ = prefetch_object(sets, alignments, &mut subjects, inputs, &scope, None);
    }
    let (of_scope, codes) = (inputs.scope(), genetic_codes(inputs.searched));
    let mut cache = LetterCache::new(format);
    // The counts of rpsblast and rpstblastn leave out the letters that the search masked.
    let masked = matches!(
        inputs.options.program,
        EProgram::RpsBlast | EProgram::RpsTblastn
    );
    let hard_mask = (inputs.database).and_then(|(_, db)| Some((db, hard_mask(request, db)?)));
    let ungapped = !inputs.formatter.gapped;
    let mut locs = request.queries.seq_locs();
    for (q, set) in sets.iter().enumerate() {
        subjects.begin_query();
        let Ok(block) = lookups.block_query(&scope, q, &of_scope, &mut subjects) else {
            return Ok(());
        };
        let block = lookups.entry(&queries, block);
        let loc = locs.next();
        if let Some(loc) = loc.as_ref().filter(|_| block.found()) {
            if let Some(id) = other_end(loc, request, block.length) {
                return Err(lost(id));
            }
        }
        let lower_case: Vec<(u64, u64)> = (loc.as_ref().and_then(super::tabular::location_id))
            .map_or_else(Vec::new, |id| masked_in_pssm(request, id).collect());
        for align in iter_set(&alignments[set.clone()], ungapped && !set.is_empty()) {
            let (Ok(query), Ok(id)) = (align.seq_id(0), align.seq_id(1)) else {
                continue;
            };
            let count = align.scores().map_or(-1, |scores| scores.num_ident);
            let row = scope.row_query(q, query, &mut lookups, &of_scope, &mut subjects);
            let (Ok(at), Ok(subject)) = (row, subjects.index_of(inputs, &scope, id)) else {
                continue;
            };
            let (entry, source) = (lookups.entry(&queries, at), &subjects.sources[subject]);
            if count < 0 || !entry.found() || matches!(source, SubjectSource::NoBioseq(_)) {
                continue;
            }
            let protein =
                source.found_protein(&listed, &queries, inputs.database.map(|(_, db)| db));
            let nucleotide = [!entry.found_protein(), !protein];
            let fits = converted(&align, nucleotide).and_then(|pair| {
                let codes = codes.display_for_widths(pair.widths);
                let (range, plus) = (row_extent(&pair, 1), Some([true; 2]));
                let row = (at, entry);
                let letters = cache.letters(range, plus, codes, &scope, inputs, source, row);
                let letters = letters.ok()?;
                let under_hard_mask = match (hard_mask, source, letters.subject.letters) {
                    (
                        Some(mask),
                        &SubjectSource::Database { ordinal, .. },
                        RowSource::Held(held, from),
                    ) => masked_letters(mask, (ordinal, protein), (held, from)),
                    _ => None,
                };
                let in_pssm = match letters.query.letters {
                    RowSource::Held(held, from) if !lower_case.is_empty() => {
                        let ranges = lower_case.iter().copied();
                        Some(written_over((held, from), ranges, b'X'))
                    }
                    _ => None,
                };
                let written = [in_pssm, under_hard_mask];
                let fits = |low: i64, high: i64| (masked || low <= count) && count <= high;
                can_count(&pair, nucleotide, letters, &written, fits)
            });
            if fits != Some(true) {
                return Err(lost(query));
            }
        }
    }
    Ok(())
}

/// Whether each query location with hits, by whose id all its rows name it, is the database's one
/// sequence of that id: a hit on it is the whole query ([`is_whole`]), and it is no longer. The
/// prefetch has loaded it before the report looks the id up, which finds it by the id itself; the
/// loads of the archive's earlier objects hold no other sequence of the id, as the database has
/// none. The database is taken for the one that was searched: under one that was changed since,
/// the counts of the archive tell nothing. A location without hits ends where its sequence does.
fn database_whole(
    inputs: &ObjectInputs<'_>,
    request: &Request,
    sets: &[Range<usize>],
    alignments: &[V<'_>],
) -> bool {
    let Some((_, db)) = inputs.database else {
        return false;
    };
    let limit = crate::blastinput::app::prefetch_seqs_limit();
    if !limit.is_ok_and(|limit| prefetches(limit, sets)) {
        return false;
    }
    let Ok(lookup) = db.seqid_lookup() else {
        return false;
    };
    let only = |id: &ParsedSeqId| match lookup.seqid_to_oids(id, true).as_deref() {
        Ok(&[oid]) => Some(oid),
        _ => None,
    };
    let length_of = |oid: u32| {
        let ordinal = db.ordinal_of(oid);
        match db.seqtype() {
            SeqType::Protein => db.protein_length(ordinal).ok().map(i64::from),
            _ => db.nucleotide_length_i64(ordinal).ok(),
        }
    };
    let locs: Vec<V<'_>> = request.queries.seq_locs().collect();
    let whole = whole_queries(sets, request, |q, length, set| {
        let Some(query) = super::tabular::location_id(&locs[q]) else {
            return false;
        };
        let Some(oid) = only(query) else {
            return false;
        };
        if length_of(oid) != Some(length) {
            return false;
        }
        // A row looks its query up by its own Seq-align's id.
        let mut whole = false;
        for align in iter_set(&alignments[set], false) {
            if !align.seq_id(0).is_ok_and(|id| id == query) {
                return false;
            }
            whole = whole
                || is_whole(&align, length)
                    && (align.seq_id(1)).is_ok_and(|id| id == query || only(id) == Some(oid));
        }
        whole
    });
    let within = |loc: &V<'_>| {
        let length = super::tabular::location_id(loc)
            .and_then(only)
            .and_then(length_of);
        length.is_some_and(|length| other_end(loc, request, length).is_none())
    };
    let mut queries = sets.iter().zip(&locs).zip(whole);
    queries.all(|((set, loc), whole)| whole || (set.is_empty() && within(loc)))
}

/// The least and the most identical letters of the records `bioseqs` along `align`; `None` where
/// they do not read.
fn identical<'r>(
    align: &ReadAlign<'_>,
    bioseqs: [Bioseq<'r>; 2],
    maps: &mut [Option<(usize, SeqMap<'r>)>; 2],
    codes: &GeneticCodes,
) -> Option<(i64, i64)> {
    for (bioseq, map) in bioseqs.into_iter().zip(maps.iter_mut()) {
        if map
            .as_ref()
            .is_none_or(|&(place, _)| place != bioseq.place())
        {
            *map = Some((bioseq.place(), SeqMap::of(bioseq).ok()?));
        }
    }
    let [Some((_, query)), Some((_, subject))] = maps else {
        return None;
    };
    let nucleotide = [!query.is_protein(), !subject.is_protein()];
    let pair = converted(align, nucleotide)?;
    let letters = RowLetters {
        query: map_sequence(Some(query)),
        subject: map_sequence(Some(subject)),
        codes: codes.display_for_widths(pair.widths),
    };
    letters_alike(&pair, nucleotide, &letters)
}

/// The Dense-seg of `align` between records of which `nucleotide` says whether each is one; `None`
/// where it is not of such records.
fn converted(align: &ReadAlign<'_>, nucleotide: [bool; 2]) -> Option<PairDenseg> {
    let pair = align.converted_dense_seg(nucleotide == [true; 2]).ok()?;
    // A row of width 3 is a translated nucleotide record, the other row then a protein or another.
    let molecules_fit = match pair.widths.map(|width| width == 3) {
        [false, false] => nucleotide[0] == nucleotide[1],
        translated => nucleotide == translated,
    };
    molecules_fit.then_some(pair)
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/seqsrc_seqdb.cpp:324-355
/// Whether the identical letters of `letters` along `pair` can be a count that `fits` takes (the
/// least and the most of them); `None` where they do not read. `written` are the held letters of
/// the query and of the subject with the masks of the search over them: a count leaves out all
/// pairs under the query's (a PSSM's), and all or none of those under the subject's (`blastp
/// -ungapped` counts on the letters of the database itself).
fn can_count<'r>(
    pair: &PairDenseg,
    nucleotide: [bool; 2],
    mut letters: RowLetters<'r>,
    written: &'r [Option<Vec<u8>>; 2],
    fits: impl Fn(i64, i64) -> bool,
) -> Option<bool> {
    let (low, high) = letters_alike(pair, nucleotide, &letters)?;
    let [query, subject] = written;
    let mut left_out = 0;
    if let (Some(query), RowSource::Held(_, from)) = (query, letters.query.letters) {
        letters.query.letters = RowSource::Held(query, from);
        left_out = low - letters_alike(pair, nucleotide, &letters)?.0;
    }
    let all = fits(low - left_out, high - left_out);
    let (false, Some(subject), RowSource::Held(_, from)) = (all, subject, letters.subject.letters)
    else {
        return Some(all);
    };
    letters.subject.letters = RowSource::Held(subject, from);
    left_out = low - letters_alike(pair, nucleotide, &letters)?.0;
    Some(fits(low - left_out, high - left_out))
}

/// The least and the most identical letters of `letters` along `pair`; `None` where they do not
/// read.
fn letters_alike(
    pair: &PairDenseg,
    nucleotide: [bool; 2],
    letters: &RowLetters<'_>,
) -> Option<(i64, i64)> {
    let denseg = pair_denseg(pair);
    let mut buffers = MapBuffers::default();
    let aln = AlnMap::new_in(&denseg, &mut buffers).ok()?;
    let mut rows = [Vec::new(), Vec::new()];
    for (row, out) in rows.iter_mut().enumerate() {
        aln.whole_aln_letters(row, letters, out).ok()?;
    }
    let [one, other] = rows;
    if one.len() != other.len() {
        return None;
    }
    let kinds = match nucleotide == [true; 2] && pair.widths == [1; 2] {
        true => &NUCLEOTIDE_KINDS,
        false => &PROTEIN_KINDS,
    };
    let (mut low, mut high) = (0, 0);
    for (&a, &b) in one.iter().zip(&other) {
        let kind = kinds[usize::from(a)] & kinds[usize::from(b)];
        let same = u8::from(a == b);
        low += i64::from(kind >> 1 & same);
        high += i64::from(kind & (!(kind >> 1) | same) & 1);
    }
    Some((low, high))
}

/// What a letter of a row can count: 0 a gap, 1 a letter that a search may replace or that is
/// ambiguous, 3 one that is itself.
static NUCLEOTIDE_KINDS: [u8; 256] = letter_kinds(b"ACGT");
static PROTEIN_KINDS: [u8; 256] = letter_kinds(b"ACDEFGHIKLMNPQRSTVWY");

const fn letter_kinds(plain: &[u8]) -> [u8; 256] {
    let mut kinds = [0; 256];
    kinds[b'*' as usize] = 1;
    let mut letter = 0;
    while letter < 128 {
        if (letter as u8).is_ascii_alphabetic() {
            kinds[letter] = 1;
        }
        letter += 1;
    }
    let mut at = 0;
    while at < plain.len() {
        kinds[plain[at] as usize] = 3;
        at += 1;
    }
    kinds
}

#[cfg(test)]
#[path = "own_record_tests.rs"]
mod tests;
