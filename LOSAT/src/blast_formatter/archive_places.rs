//! The Bioseqs that NCBI's `-outfmt 11` writes in the places of an archive's query and `-subject`
//! Bioseqs: `WriteArchive` makes each place a whole Seq-loc of an id of its Bioseq and writes the
//! Bioseq that the formatter's scope finds for that id, which is another one where several Bioseqs
//! of the request hold the id or an id that it matches.

use rustc_hash::FxHashMap;

use super::refusals::ARCHIVE_FORMATS;
use super::tabular::refused_in;
use crate::report::archive::read::request::Bioseq;
use crate::seqid::mask_handle::{handle_tree, mask_handle_key};
use crate::seqid::relation::{finds_name, AddedHandles, Finds, NameBlockers};
use crate::seqid::ParsedSeqId;

/// What LOSAT refuses where NCBI's choice of a Bioseq follows memory addresses.
const UNEQUAL_COPIES: &str =
    "-subject sequences that are not equal and have one Seq-id, in a later search of the archive";

/// What LOSAT refuses where NCBI's scope finds a Bioseq only by an id made before its own, else
/// ends the run.
const GIIMPORT_ID: &str = "a sequence whose shown Seq-id is a Giimport-id, or that has two \
     Seq-ids of one kind beside one";

/// What LOSAT refuses where NCBI's match of PDB ids decides (`SharedIds::pdb_ids_differ`).
const PDB_IDS: &str =
    "a PDB chain that several sequences of the request hold in Seq-ids that are not equal";

/// What LOSAT refuses where NCBI's scope lacks a query Bioseq (`HasRawSequenceData`).
const NO_DATA: &str = "a query without sequence data";

/// What LOSAT refuses where the walk of the matching handles ends at two Bioseqs.
const SEVERAL_FOUND: &str = "a Seq-id that matches the Seq-ids of several sequences of the request";

/// The ids of a request's Bioseqs, where one may find another Bioseq than its own.
pub(super) struct SharedIds {
    /// The keys of `CSeq_id::Match` of the ids, each with its Bioseq (the queries first), sorted.
    keys: Vec<(u64, usize)>,
}

impl SharedIds {
    /// Those of `queries` and `subjects`, `None` where no two Bioseqs have a key alike, none has a
    /// `giim` id or an accession that finds another id's name (`finds_name`), and each query beside
    /// `subjects` has its data: every id then finds its own Bioseq (an ordinary archive). With a
    /// database (`subjects` empty) its loader finds a query without data.
    pub(super) fn of(queries: &[Bioseq<'_>], subjects: &[Bioseq<'_>]) -> Option<SharedIds> {
        let mut keys = Vec::with_capacity(2 * (queries.len() + subjects.len()));
        let mut more = !subjects.is_empty() && queries.iter().any(|query| !query.has_raw_data());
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

    // NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_tree.cpp:3466-3481, 3552-3572
    /// Whether several Bioseqs, one of them a `-subject` one (from the place `split` on), hold PDB
    /// ids of one molecule and chain (`alike_key`) that are not one handle. NCBI's scope finds the
    /// Bioseq of one by the other where the release date of only one is in its handle, or where a
    /// `chain` stands beside another `chain-id`, which the handles here do not. Two unlike dates,
    /// which NCBI keeps apart, are among them too.
    fn pdb_ids_differ(&self, bioseqs: &[Bioseq<'_>], split: usize) -> bool {
        let alike = self.keys.chunk_by(|a, b| a.0 == b.0);
        let mut alike = alike.filter(|group| group.len() > 1 && group[group.len() - 1].1 >= split);
        alike.any(|group| {
            let ids = group.iter().flat_map(|&(key, at)| {
                bioseqs[at].ids().filter(move |id| {
                    let mut own = None;
                    super::archive::alike_key(id, |key| own = Some(key));
                    matches!(id, ParsedSeqId::Pdb(_)) && own == Some(key)
                })
            });
            let mut handles = ids.filter_map(|id| mask_handle_key(id).ok().flatten());
            let first = handles.next();
            first.is_some_and(|first| handles.any(|handle| handle != first))
        })
    }
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1066-1088
// NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:301-333, 2117-2156
// NCBI reference (598d8ae6): c++/src/objmgr/scope_info.cpp:832-939, 1048-1071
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

/// Whether two of `bioseqs` that hold one handle are not equal.
fn unequal_copies(bioseqs: &[Bioseq<'_>]) -> bool {
    let mut holders: FxHashMap<Vec<u8>, usize> = FxHashMap::default();
    bioseqs.iter().enumerate().any(|(at, bioseq)| {
        let mut handles = bioseq
            .ids()
            .filter_map(|id| mask_handle_key(id).ok().flatten());
        handles.any(|handle| {
            let first = *holders.entry(handle).or_insert(at);
            first != at && bioseqs[first].value().value != bioseq.value().value
        })
    })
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
/// addresses: refused (`unequal_copies`). Of unequal copies in the first one the first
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
    if !first && unequal_copies(&bioseqs[split..]) {
        return Err(refused_in(ARCHIVE_FORMATS, UNEQUAL_COPIES));
    }
    if bioseqs.iter().any(|&bioseq| giim_beside_ids_alike(bioseq)) {
        return Err(refused_in(ARCHIVE_FORMATS, GIIMPORT_ID));
    }
    // NCBI reference (598d8ae6): c++/src/app/blast/blast_formatter.cpp:148-168
    // NCBI does not add the run's first query Bioseq without data to its scope.
    if bioseqs[..split].iter().any(|query| !query.has_raw_data()) {
        return Err(refused_in(ARCHIVE_FORMATS, NO_DATA));
    }
    if shared.pdb_ids_differ(&bioseqs, split) {
        return Err(refused_in(ARCHIVE_FORMATS, PDB_IDS));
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
