//! The Bioseqs that NCBI's `-outfmt 11` writes in the places of an archive's query and `-subject`
//! Bioseqs: `WriteArchive` makes each place a whole Seq-loc of an id of its Bioseq and writes the
//! Bioseq that the formatter's scope finds for that id, which is another one where several Bioseqs
//! of the request hold the id or an id that it matches.

use rustc_hash::FxHashMap;

use super::refusals::ARCHIVE_FORMATS;
use super::subject_scope::dates_mix;
use super::tabular::refused_in;
use crate::report::archive::read::request::Bioseq;
use crate::seqid::mask_handle::{handle_tree, mask_handle_key};
use crate::seqid::relation::{finds_name, AddedHandles, Finds, NameBlockers};
use crate::seqid::ParsedSeqId;

/// What LOSAT refuses where NCBI's choice of a Bioseq follows memory addresses.
const UNEQUAL_COPIES: &str = "-subject sequences that are not equal and share a Seq-id, or have \
     Seq-ids that match, in a later search of the archive";

/// What LOSAT refuses where NCBI's scope finds a Bioseq only by an id made before its own, else
/// ends the run.
const GIIMPORT_ID: &str = "a sequence whose shown Seq-id is a Giimport-id, or that has two \
     Seq-ids of one kind beside one";

/// What LOSAT refuses where NCBI's match of two PDB ids leaves out the release date that only one of
/// them has (`dates_mix`), which the handles here keep.
const DATED_CHAIN: &str =
    "a PDB chain that several sequences of the request hold, one with a release date";

/// What LOSAT refuses where the walk of the matching handles ends at two Bioseqs.
const SEVERAL_FOUND: &str = "a Seq-id that matches the Seq-ids of several sequences of the request";

/// The ids of a request's Bioseqs, where one may find another Bioseq than its own.
pub(super) struct SharedIds {
    /// The keys of `CSeq_id::Match` of the ids, each with its Bioseq (the queries first), sorted.
    keys: Vec<(u64, usize)>,
}

impl SharedIds {
    /// Those of `queries` and `subjects`, `None` where no two Bioseqs have a key alike and none has
    /// a `giim` id or an accession that finds another id's name (`finds_name`): every id then finds
    /// its own Bioseq (an ordinary archive).
    pub(super) fn of(queries: &[Bioseq<'_>], subjects: &[Bioseq<'_>]) -> Option<SharedIds> {
        let mut keys = Vec::with_capacity(2 * (queries.len() + subjects.len()));
        let mut more = false;
        for (at, bioseq) in queries.iter().chain(subjects).enumerate() {
            for id in bioseq.ids() {
                more |= matches!(id, ParsedSeqId::Giim(_)) || finds_name(id);
                super::archive::alike_key(id, |key| keys.push((key, at)));
            }
        }
        keys.sort_unstable();
        keys.dedup();
        let shared = more || keys.windows(2).any(|two| two[0].0 == two[1].0);
        shared.then_some(SharedIds { keys })
    }

    /// Whether two of the Bioseqs from the place `from` on (the `-subject` ones) that have a key
    /// alike are not equal.
    fn unequal_from(&self, bioseqs: &[Bioseq<'_>], from: usize) -> bool {
        let alike = self.keys.chunk_by(|a, b| a.0 == b.0);
        alike.into_iter().any(|group| {
            let first = group.partition_point(|&(_, at)| at < from);
            let mut rest = group[first..].iter().map(|&(_, at)| bioseqs[at]);
            let Some(one) = rest.next() else {
                return false;
            };
            rest.any(|other| other.value().value != one.value().value)
        })
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1066-1088
// NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:2117-2156
// NCBI reference (598d8ae6): c++/src/objmgr/scope_info.cpp:832-939, 1243-1252
/// The scope's lookups of the places, in NCBI's order. A lookup asks the query Bioseqs, then the
/// `-subject` Bioseqs (a lower priority), of these first those found before (`x_GetSeqMatch`), then
/// all of them; the scope keeps what it found for the handle. The query Bioseqs, which are added to
/// the scope itself, are locked in it from then on, as those found before are.
struct Places<'b, 'a> {
    /// The query Bioseqs, then the `-subject` ones from the place `split` on.
    bioseqs: &'b [Bioseq<'a>],
    split: usize,
    queries: AddedHandles,
    found: AddedHandles,
    subjects: AddedHandles,
    bound: FxHashMap<Vec<u8>, usize>,
}

impl Places<'_, '_> {
    /// The Bioseq that the scope finds for `id`, `None` for one that it finds none for.
    fn find(&mut self, id: &ParsedSeqId) -> anyhow::Result<Option<usize>> {
        let handle = match mask_handle_key(id) {
            Ok(Some(handle)) => handle,
            Ok(None) => return Ok(None),
            Err(_) => return Err(refused_in(ARCHIVE_FORMATS, GIIMPORT_ID)),
        };
        if let Some(&bound) = self.bound.get(&handle) {
            return Ok(Some(bound));
        }
        let bioseqs = self.bioseqs;
        let ids_of = |at: usize| bioseqs[at].ids();
        let asked = [&self.queries, &self.found, &self.subjects];
        let found = asked
            .into_iter()
            .find_map(|handles| handles.finds(id, NameBlockers::Unknown, None, ids_of));
        let at = match found {
            Some(Finds::One(at)) => at,
            Some(Finds::Several) => return Err(refused_in(ARCHIVE_FORMATS, SEVERAL_FOUND)),
            None => return Ok(None),
        };
        if at >= self.split {
            self.found.extend(ids_of(at).map(|id| (at, id)), ids_of);
        }
        self.bound.insert(handle, at);
        Ok(Some(at))
    }
}

/// The Bioseqs that NCBI writes for a request ([`found_in_places`]).
#[derive(Default)]
pub(super) struct Found<'a> {
    /// Of each query location, `None` where no `-subject` Bioseq holds its id.
    pub(super) located: Vec<Option<Bioseq<'a>>>,
    /// In the place of each query Bioseq.
    pub(super) queries: Vec<Bioseq<'a>>,
    /// In the place of each `-subject` Bioseq.
    pub(super) subjects: Vec<Bioseq<'a>>,
}

/// Whether two ids of `bioseq` are of one handle tree beside a `giim` id: NCBI ends the run where
/// the two are one handle, which `add_bioseq` leaves unchecked with a `giim` id.
fn giim_beside_ids_alike(bioseq: Bioseq<'_>) -> bool {
    let mut trees = 0u32;
    bioseq.ids().any(|id| matches!(id, ParsedSeqId::Giim(_)))
        && bioseq.ids().any(|id| {
            let tree = 1 << handle_tree(id);
            let held = trees & tree != 0;
            trees |= tree;
            held
        })
}

/// The Bioseqs that NCBI writes in the places of the request's query Bioseqs `queries` and
/// `-subject` Bioseqs `subjects`, whose ids are `shared`. Each query's place is found by its first
/// id (`x_QueryBioseqToSSeqLoc`), each subject's by its best id (`FindBestChoice` by `BestRank`).
/// With query locations (`queries` empty) their ids `located` are looked up first. In a search
/// after the archive's `first` NCBI adds unequal `-subject` copies of an id in the order of their
/// addresses: refused (`SharedIds::unequal_from`). Of unequal copies in the first one the first
/// added is written (`PD-LOSAT-NCBI-DEFECTS`, the Owner's Q-2182-HEAP=A: NCBI writes a later one
/// where it lies lower in memory).
pub(super) fn found_in_places<'a>(
    shared: &SharedIds,
    queries: Vec<Bioseq<'a>>,
    subjects: Vec<Bioseq<'a>>,
    located: &[&ParsedSeqId],
    first: bool,
) -> anyhow::Result<Found<'a>> {
    let split = queries.len();
    let mut bioseqs = queries;
    bioseqs.extend(subjects);
    if !first && shared.unequal_from(&bioseqs, split) {
        return Err(refused_in(ARCHIVE_FORMATS, UNEQUAL_COPIES));
    }
    if bioseqs.iter().any(|&bioseq| giim_beside_ids_alike(bioseq)) {
        return Err(refused_in(ARCHIVE_FORMATS, GIIMPORT_ID));
    }
    if dates_mix(bioseqs.iter().copied()) {
        return Err(refused_in(ARCHIVE_FORMATS, DATED_CHAIN));
    }
    let ids_of = |at: usize| bioseqs[at].ids();
    let handles = |places: std::ops::Range<usize>| {
        AddedHandles::new(
            places.flat_map(|at| ids_of(at).map(move |id| (at, id))),
            ids_of,
        )
    };
    let mut places = Places {
        bioseqs: &bioseqs,
        split,
        queries: handles(0..split),
        found: AddedHandles::default(),
        subjects: handles(split..bioseqs.len()),
        bound: FxHashMap::default(),
    };
    let mut found = Found::default();
    for id in located {
        let at = places.find(id)?;
        found.located.push(at.map(|at| bioseqs[at]));
    }
    for (at, bioseq) in bioseqs.iter().enumerate() {
        let (id, written) = if at < split {
            (bioseq.ids().next(), &mut found.queries)
        } else {
            (bioseq.best_id(), &mut found.subjects)
        };
        let at = id.map_or(Ok(None), |id| places.find(id))?.unwrap_or(at);
        written.push(bioseqs[at]);
    }
    Ok(found)
}

#[cfg(test)]
#[path = "archive_places_tests.rs"]
mod archive_places_tests;
