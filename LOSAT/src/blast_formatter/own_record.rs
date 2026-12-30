//! The record of the sequence that a hit aligned, in an archive object without a database.
//!
//! The record is the one with exactly the hit's Seq-id. An archive can hold another sequence under
//! that id (the writer of a `-subject` archive looks each record up by its id again, and a query
//! location is an id alone), so where the id is shared the archive's own count of identical letters
//! tells whether the record is the aligned one ([`prove`]). What it does not tell is refused.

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
use crate::report::archive::read::request::{Bioseq, Request};
use crate::report::query_anchored::aln_vec::{AlnMap, MapBuffers};
use crate::report::serial::asn_types::view::V;
use crate::report::serial::seqalign_read::{iter_set, PairDenseg, ReadAlign};
use crate::report::tabular_seqalign::{pair_denseg, row_extent, GeneticCodes, RowLetters};
use crate::seqid::defline_set::{compare, match_keys_hashed, Sic};
use crate::seqid::relation::{weak_match_holds_with, NameBlockers};
use crate::seqid::ParsedSeqId;

/// The records of a list by each of their Seq-ids: the first that holds it, and all of them where
/// two that are not equal do.
#[derive(Default)]
struct Records<'r> {
    first: FxHashMap<&'r ParsedSeqId, usize>,
    unlike: FxHashMap<&'r ParsedSeqId, Vec<usize>>,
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
                if first == at || held(first) {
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
        let matches = |held: &ParsedSeqId| {
            compare(id, held) == Sic::Yes || weak_match_holds_with(id, held, NameBlockers::Unknown)
        };
        if bioseqs.any(|bioseq| bioseq.ids().any(matches)) {
            return Err(lost(id));
        }
        self.held_by_none.borrow_mut().insert(id.clone());
        Ok(())
    }

    /// Whether another sequence than the aligned one can stand under the ids of a row of the query
    /// `q` (`located`: a location) and the subject `id`, whose record is `own`.
    fn shared(&self, q: usize, located: bool, id: &ParsedSeqId, own: Own) -> bool {
        let query_shared = || {
            let mut ids = self.queries[q].into_iter().flat_map(Bioseq::ids);
            ids.any(|id| self.by_query.unlike.contains_key(id))
        };
        located
            || matches!(own, Own::Query(_))
            || self.by_subject.unlike.contains_key(id)
            || query_shared()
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

/// The refusal of a hit of `id` whose sequence the archive does not hold.
pub(super) fn lost(id: &ParsedSeqId) -> anyhow::Error {
    let mut text = Vec::new();
    crate::seqid::label::fasta(id, &mut text);
    Refusal::LostSequence(String::from_utf8_lossy(&text).into_owned()).into()
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/remote_blast.cpp:405-468
/// Which subject ids of an object without a database are of one hit. Before its first byte, a hit
/// whose record under a shared id is not the sequence aligned is refused: the identical letters of
/// the two records along the Seq-align are not the archive's count (`num_ident`). A letter that a
/// search replaces, or an ambiguous one, may count or not. A row whose id is not shared reads no
/// letter; a Seq-align without a count, or that the formats cannot read, is left to them.
pub(super) fn prove(
    inputs: &ObjectInputs<'_>,
    request: &Request,
    sets: &[Range<usize>],
    alignments: &[V<'_>],
) -> Result<HitIds> {
    let first_object = inputs.loaders.first_object();
    let (ungapped, codes) = (!inputs.formatter.gapped, genetic_codes(inputs.options));
    let nucleotide_query = inputs.options.program.query_is_nucleotide();
    let subjects = request.subject.bioseqs();
    let mut queries: Vec<Option<Bioseq<'_>>> =
        request.queries.bioseqs().into_iter().map(Some).collect();
    let mut located = false;
    if queries.is_empty() {
        let records = OwnRecords::new(Vec::new(), subjects.clone(), first_object);
        for loc in request.queries.seq_locs() {
            located = true;
            let at = match super::tabular::location_id(&loc) {
                Some(id) => records.located(id)?,
                None => None,
            };
            queries.push(at.map(|at| subjects[at]));
        }
    }
    let records = OwnRecords::new(queries, subjects, first_object);
    // The maps read last: the rows of a query and a hit read the same two.
    let mut maps: [Option<(usize, SeqMap<'_>)>; 2] = [None, None];
    for (q, set) in sets.iter().enumerate() {
        for align in iter_set(&alignments[set.clone()], ungapped && !set.is_empty()) {
            let Ok(id) = align.seq_id(1) else { continue };
            let (Some(own), Some(&Some(query))) = (records.subject(id)?, records.queries.get(q))
            else {
                continue;
            };
            // A protein under a nucleotide query's id is another sequence too.
            if nucleotide_query && bioseq_aa(query) {
                return Err(lost(align.seq_id(0).unwrap_or(id)));
            }
            if !records.shared(q, located, id, own) {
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
            let range = identical(&align, [query, subject], &mut maps, &codes);
            if !range.is_some_and(|(low, high)| (low..=high).contains(&count)) {
                return Err(lost(id));
            }
        }
    }
    Ok(HitIds::of(&records, alignments))
}

/// [`HitIds`] of an object without a database for the formats that show no sequence.
pub(super) fn hit_ids(request: &Request, alignments: &[V<'_>], first_object: bool) -> HitIds {
    let queries = request.queries.bioseqs().into_iter().map(Some).collect();
    let records = OwnRecords::new(queries, request.subject.bioseqs(), first_object);
    HitIds::of(&records, alignments)
}

// NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:180-221
/// [`prove`] for the queries that are locations in an object with a database: NCBI's formatter
/// takes the database's record of a location's id as the query, also where the query was another
/// sequence. The lookups are the report's own, in its order, on a copy of the run's loaders (the
/// report makes them again); where one fails, the report itself ends there.
pub(super) fn prove_located(
    inputs: &ObjectInputs<'_>,
    request: &Request,
    sets: &[Range<usize>],
    alignments: &[V<'_>],
) -> Result<()> {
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
    if sets.len() > queries.len()
        || (prefetches(limit, sets)
            && prefetch_object(sets, alignments, &mut subjects, inputs, &scope, None).is_err())
    {
        return Ok(());
    }
    let (of_scope, codes) = (inputs.scope(), genetic_codes(inputs.options));
    let mut cache = LetterCache::new(format);
    // The counts of rpsblast and rpstblastn leave out the letters that the search masked.
    let masked = matches!(
        inputs.options.program,
        EProgram::RpsBlast | EProgram::RpsTblastn
    );
    let ungapped = !inputs.formatter.gapped;
    for (q, set) in sets.iter().enumerate() {
        subjects.begin_query();
        if (lookups.block_query(&scope, q, &of_scope, &mut subjects)).is_err() {
            return Ok(());
        }
        for align in iter_set(&alignments[set.clone()], ungapped && !set.is_empty()) {
            let (Ok(query), Ok(id)) = (align.seq_id(0), align.seq_id(1)) else {
                continue;
            };
            let count = align.scores().map_or(-1, |scores| scores.num_ident);
            let row = scope.row_query(q, query, &mut lookups, &of_scope, &mut subjects);
            let (Ok(at), Ok(subject)) = (row, subjects.index_of(inputs, &scope, id)) else {
                return Ok(());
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
    let plain: &[u8] = match nucleotide == [true; 2] && pair.widths == [1; 2] {
        true => b"ACGT",
        false => b"ACDEFGHIKLMNPQRSTVWY",
    };
    let (mut low, mut high) = (0, 0);
    for (a, b) in one.iter().zip(&other) {
        let gap = |letter: u8| !letter.is_ascii_alphabetic() && letter != b'*';
        if gap(*a) || gap(*b) {
            continue;
        }
        let sure = plain.contains(a) && plain.contains(b);
        low += i64::from(sure && a == b);
        high += i64::from(!sure || a == b);
    }
    Some((low, high))
}

#[cfg(test)]
#[path = "own_record_tests.rs"]
mod tests;
