//! The record of the sequence that a hit aligned, in an archive object without a database.
//!
//! The record is the one with exactly the hit's Seq-id. An archive can hold another sequence under
//! that id (the writer of a `-subject` archive looks each record up by its id again, and a query
//! location is an id alone), so where the id is shared the archive's own count of identical letters
//! tells whether the record is the aligned one ([`prove`]). What it does not tell is refused.

use std::cell::RefCell;
use std::ops::Range;

use anyhow::Result;
use rustc_hash::{FxHashMap, FxHashSet};

use super::refusals::Refusal;
use super::tabular::map_sequence;
use crate::report::archive::read::queries::seq_vector::SeqMap;
use crate::report::archive::read::request::{Bioseq, Request};
use crate::report::query_anchored::aln_vec::{AlnMap, MapBuffers};
use crate::report::serial::asn_types::view::V;
use crate::report::serial::seqalign_read::{iter_set, ReadAlign};
use crate::report::tabular_seqalign::{pair_denseg, GeneticCodes, RowLetters};
use crate::seqid::defline_set::{compare, Sic};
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

/// The refusal of a hit of `id` whose sequence the archive does not hold.
fn lost(id: &ParsedSeqId) -> anyhow::Error {
    let mut text = Vec::new();
    crate::seqid::label::fasta(id, &mut text);
    Refusal::LostSequence(String::from_utf8_lossy(&text).into_owned()).into()
}

// NCBI reference (598d8ae6): c++/src/algo/blast/api/remote_blast.cpp:405-468
/// Refuses an object without a database, before its first byte, where a hit's record under a shared
/// id is not the sequence aligned: the identical letters of the two records along the Seq-align are
/// not the archive's count (`num_ident`). A letter that a search replaces, or an ambiguous one, may
/// count or not. A row whose id is not shared reads no letter; a Seq-align without a count, or
/// that the formats cannot read, is left to them.
pub(super) fn prove(
    request: &Request,
    sets: &[Range<usize>],
    alignments: &[V<'_>],
    (ungapped, first_object): (bool, bool),
    codes: &GeneticCodes,
) -> Result<()> {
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
            let range = identical(&align, [query, subject], &mut maps, codes);
            if !range.is_some_and(|(low, high)| (low..=high).contains(&count)) {
                return Err(lost(id));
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
    let pair = align
        .converted_dense_seg(nucleotide[0] && nucleotide[1])
        .ok()?;
    // A row of width 3 is a translated nucleotide record, the other row then a protein or another.
    let translated = pair.widths.map(|width| width == 3);
    let molecules_fit = match translated {
        [false, false] => nucleotide[0] == nucleotide[1],
        _ => nucleotide == translated,
    };
    if !molecules_fit {
        return None;
    }
    let denseg = pair_denseg(&pair);
    let mut buffers = MapBuffers::default();
    let aln = AlnMap::new_in(&denseg, &mut buffers).ok()?;
    let letters = RowLetters {
        query: map_sequence(Some(query)),
        subject: map_sequence(Some(subject)),
        codes: codes.display_for_widths(pair.widths),
    };
    let mut rows = [Vec::new(), Vec::new()];
    for (row, out) in rows.iter_mut().enumerate() {
        aln.whole_aln_letters(row, &letters, out).ok()?;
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
