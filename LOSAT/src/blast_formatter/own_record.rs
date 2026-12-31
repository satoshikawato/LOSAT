//! The records of the sequences that a hit aligned.
//!
//! In an archive object without a database the subject's record is the one with exactly the hit's
//! Seq-id. An archive can hold another sequence under that id (the writer of a `-subject` archive
//! looks each record up by its id again, and a query location is an id alone, also in an object
//! with a database), so where a record can stand in another's place the archive's own count of
//! identical letters tells whether it is the aligned one ([`prove`], [`prove_located`]). What it
//! does not tell is refused.

use std::cell::RefCell;
use std::ops::Range;

use anyhow::Result;
use rustc_hash::{FxHashMap, FxHashSet, FxHasher};

use super::refusals::Refusal;
use super::tabular::{
    bioseq_aa, genetic_codes, map_sequence, object_queries, prefetch_object, prefetches,
    LetterCache, ObjectInputs, QueryLookups, ScopeBioseqs, SubjectSource, Subjects,
};
use crate::report::archive::read::options::EProgram;
use crate::report::archive::read::queries::seq_vector::SeqMap;
use crate::report::archive::read::request::{Bioseq, Queries, Request};
use crate::report::query_anchored::aln_vec::{AlnMap, MapBuffers};
use crate::report::serial::asn_types::table::member;
use crate::report::serial::asn_types::view::V;
use crate::report::serial::asn_types::Value;
use crate::report::serial::seqalign::Strand;
use crate::report::serial::seqalign_read::{iter_set, PairDenseg, ReadAlign};
use crate::report::tabular_seqalign::{pair_denseg, row_extent, GeneticCodes, RowLetters};
use crate::seqdb::SeqType;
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
            held_by_none: RefCell::default(),
        }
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
        let matches =
            |held: &ParsedSeqId| compare(id, held) == Sic::Yes || weak_match_may_hold(id, held);
        if bioseqs.any(|bioseq| bioseq.ids().any(matches)) {
            return Err(lost(id));
        }
        self.held_by_none.borrow_mut().insert(id.clone());
        Ok(())
    }

    /// Whether another sequence than the aligned one can stand in the place of a record of a row
    /// of the query `q` whose subject is `own`: a query's record in a subject's place, or a record
    /// that has an id of another place, also an equal one (NCBI lists one of two unlike records in
    /// both places).
    fn shared(&self, q: usize, own: Own) -> bool {
        self.by_query.repeated.contains(&q)
            || match own {
                Own::Query(_) => true,
                Own::Subject(at) => self.by_subject.repeated.contains(&at),
            }
    }

    /// Whether the record of the query `q` has exactly the id `id`.
    fn names_query(&self, q: usize, id: &ParsedSeqId) -> bool {
        (self.queries[q]).is_some_and(|record| record.ids().any(|held| held == id))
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
// (NCBI's archive writer and formatter look each sequence up by its id alone.)
/// Which subject ids of an object without a database are of one hit. Before its first byte, a hit
/// whose record is not the sequence aligned is refused: the identical letters of the two records
/// along the Seq-align are not the archive's count (`num_ident`). A letter that a search replaces,
/// or an ambiguous one, may count or not (tblastn's counts leave out masked letters, which is not
/// told here: refused). A row whose records can stand in no other's place
/// ([`OwnRecords::shared`]) reads no letter; a Seq-align without a count is left to the formats.
///
/// A shown hit whose id two places of the `-subject` list hold is refused whatever its count:
/// NCBI lists one of two unlike records in both places, and near variants have equal counts.
pub(super) fn prove(
    inputs: &ObjectInputs<'_>,
    request: &Request,
    sets: &[Range<usize>],
    alignments: &[V<'_>],
    hits: Hits,
) -> Result<HitIds> {
    let first_object = inputs.loaders.first_object();
    let (ungapped, codes) = (!inputs.formatter.gapped, genetic_codes(inputs.options));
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
    // The places of the locations' records, and which of them a whole hit proves to be the query's.
    let mut places: Vec<Option<usize>> = Vec::new();
    let mut whole: Vec<bool> = Vec::new();
    if records.queries.is_empty() {
        for loc in request.queries.seq_locs() {
            places.push(match super::tabular::location_id(&loc) {
                Some(id) => records.located(id)?,
                None => None,
            });
        }
        let queries = places.iter().map(|at| at.map(|at| records.subjects[at]));
        let queries = queries.collect();
        records = records.with_queries(queries);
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
            let alone =
                |at: &usize| !records.by_subject.repeated.contains(at) && !twice.contains(at);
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
    }
    let located = !places.is_empty();
    // The maps read last: the rows of a query and a hit read the same two.
    let mut maps: [Option<(usize, SeqMap<'_>)>; 2] = [None, None];
    for (q, set) in sets.iter().enumerate() {
        // The query's id of the row before, and whether the query's record has it.
        let mut named: Option<(&ParsedSeqId, bool)> = None;
        for align in iter_set(&alignments[set.clone()], ungapped && !set.is_empty()) {
            let Ok(id) = align.seq_id(1) else { continue };
            let (Some(own), Some(&Some(query))) = (records.subject(id)?, records.queries.get(q))
            else {
                continue;
            };
            if hits == Hits::Shown && records.by_subject.held_twice.contains(id) {
                return Err(lost(id));
            }
            let query_id = align.seq_id(0).unwrap_or(id);
            // A record of the other molecule under the query's id is another sequence too.
            if nucleotide_query == bioseq_aa(query) {
                return Err(lost(query_id));
            }
            let proven = if located {
                // The letters that a proven query's record shares with a hit's place are the
                // subject's too.
                whole[q]
                    && match own {
                        Own::Subject(at) => !records.by_subject.repeated.contains(&at),
                        Own::Query(at) => {
                            let length = records.queries[at].and_then(Bioseq::length);
                            whole[at] && length.is_some_and(|len| subject_within(&align, len))
                        }
                    }
            } else {
                let (_, named) = *named.insert(
                    named
                        .filter(|&(last, _)| last == query_id)
                        .unwrap_or_else(|| (query_id, records.names_query(q, query_id))),
                );
                named && !records.shared(q, own)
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

// NCBI reference (598d8ae6): c++/src/algo/blast/api/search_strategy.cpp:586-607
/// The id of the query location `loc` where it does not end as one of a record of `length` letters
/// does, at the last letter or by a `-query_loc`: the record is not the query's. The `-query_loc`
/// is the object's own (`RequiredEnd` of `request`), not that of the file's first search, whose
/// options NCBI's formatter keeps. NCBI writes it as it cuts the first query, which can be shorter than a later one, and none where
/// it leaves that one whole (a later query that it cuts is refused then).
fn other_end<'r>(loc: &V<'r>, request: &Request, length: i64) -> Option<&'r ParsedSeqId> {
    let required = (request.params().iter())
        .filter(|param| param.name == b"RequiredEnd")
        .find_map(|param| match param.value().choice() {
            ("integer", end) => Some(i64::from(end.int() as u32)),
            _ => None,
        });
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

/// The query record `bioseq` of a later round's PSSM with the letters of the user's query, for an
/// XML2 or JSON document: the PSSM's has `X` where the search replaced an `O`. `None` where
/// the user's query has the same letters, or is another sequence (another id or length, another
/// letter). `database` gives the letters of the database's sequence of an ordinal id that is
/// as long as asked. No letter is read before the lengths agree, nor of a record that stores none.
pub(super) fn round_query(
    users: &UserQueries,
    database: impl Fn(u32, i64) -> Option<Vec<u8>>,
    bioseq: Bioseq<'_>,
) -> Option<Value> {
    let length = bioseq.length()?;
    let letters = |bioseq: Bioseq<'_>| {
        bioseq.seq_data()?;
        let (map, mut out) = (SeqMap::of(bioseq).ok()?, Vec::new());
        let end = map.length().ok().filter(|&end| i64::from(end) == length)?;
        map.letters(0, end, &mut out);
        Some(out)
    };
    let given = match users {
        UserQueries::Records(queries) => {
            let mut records = queries.bioseqs().into_iter();
            let record = records.find(|record| record.best_id() == bioseq.best_id())?;
            (record.length() == Some(length)).then(|| letters(record))??
        }
        UserQueries::Database(sequences) => {
            let named = |(id, _): &&(ParsedSeqId, u32)| bioseq.ids().any(|held| held == id);
            let &(_, ordinal) = sequences.iter().find(named)?;
            bioseq.seq_data()?;
            database(ordinal, length)?
        }
    };
    let searched = letters(bioseq)?;
    let replaced = |(&given, &searched): (&u8, &u8)| (given, searched) == (b'O', b'X');
    let mut pairs = given.iter().zip(&searched);
    if given == searched
        || given.len() != searched.len()
        || !pairs.all(|pair| pair.0 == pair.1 || replaced(pair))
    {
        return None;
    }
    let mut shown = bioseq.value().value.clone();
    let inst = member_mut(&mut shown, member::bioseq::INST.at)?;
    *member_mut(inst, member::seq_inst::SEQ_DATA.at)? =
        Value::Choice(member::seq_data::NCBIEAA.at, Box::new(Value::Str(given)));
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
/// report makes them again). A hit whose lookup fails is not proved: the report ends there, or its
/// limit of hits leaves that one out.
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
    let (of_scope, codes) = (inputs.scope(), genetic_codes(inputs.options));
    let mut cache = LetterCache::new(format);
    // The counts of rpsblast and rpstblastn leave out the letters that the search masked.
    let masked = matches!(
        inputs.options.program,
        EProgram::RpsBlast | EProgram::RpsTblastn
    );
    let ungapped = !inputs.formatter.gapped;
    let mut locs = request.queries.seq_locs();
    for (q, set) in sets.iter().enumerate() {
        subjects.begin_query();
        let Ok(block) = lookups.block_query(&scope, q, &of_scope, &mut subjects) else {
            return Ok(());
        };
        let block = lookups.entry(&queries, block);
        if let Some(loc) = locs.next().filter(|_| block.found()) {
            if let Some(id) = other_end(&loc, request, block.length) {
                return Err(lost(id));
            }
        }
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
            let range = converted(&align, nucleotide).and_then(|pair| {
                let codes = codes.display_for_widths(pair.widths);
                let (range, plus) = (row_extent(&pair, 1), Some([true; 2]));
                let row = (at, entry);
                let letters = cache.letters(range, plus, codes, &scope, inputs, source, row);
                letters_alike(&pair, nucleotide, &letters.ok()?)
            });
            if !range.is_some_and(|(low, high)| (masked || low <= count) && count <= high) {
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
