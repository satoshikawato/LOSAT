//! The Bioseqs that NCBI's `-outfmt 11` writes in the places of an archive's query and `-subject`
//! Bioseqs: `WriteArchive` makes each place a whole Seq-loc of an id of its Bioseq and writes the
//! Bioseq that the formatter's scope finds for that id, which is another one where several Bioseqs
//! of the request hold the id or an id that it matches.

use rustc_hash::FxHashMap;

use super::refusals::ARCHIVE_FORMATS;
use super::tabular::refused_in;
use crate::report::archive::read::request::Bioseq;
use crate::seqid::mask_handle::mask_handle_key;
use crate::seqid::relation::{AddedHandles, Finds};
use crate::seqid::ParsedSeqId;

/// What LOSAT refuses where NCBI's choice of a Bioseq follows memory addresses or the order of
/// lookups that LOSAT does not make.
const UNEQUAL_COPIES: &str = "-subject sequences that are not equal and share a Seq-id, or have \
     Seq-ids that match, in a later search of the archive or with queries given as locations";

/// What LOSAT refuses where the walk of the matching handles ends at two Bioseqs.
const SEVERAL_FOUND: &str = "a Seq-id that matches the Seq-ids of several sequences of the request";

/// The ids of a request's Bioseqs that another of its Bioseqs may have or match.
pub(super) struct SharedIds {
    /// The keys of `CSeq_id::Match` of the ids, each with its Bioseq (the queries first), sorted.
    keys: Vec<(u64, u32)>,
}

impl SharedIds {
    /// Those of `queries` and `subjects`, `None` where no two Bioseqs have a key alike: every id
    /// then finds its own Bioseq (an ordinary archive).
    pub(super) fn of(queries: &[Bioseq<'_>], subjects: &[Bioseq<'_>]) -> Option<SharedIds> {
        let mut keys = Vec::with_capacity(2 * (queries.len() + subjects.len()));
        for (at, bioseq) in queries.iter().chain(subjects).enumerate() {
            for id in bioseq.ids() {
                super::archive::alike_key(id, |key| keys.push((key, at as u32)));
            }
        }
        keys.sort_unstable();
        keys.dedup();
        let shared = keys.windows(2).any(|two| two[0].0 == two[1].0);
        shared.then_some(SharedIds { keys })
    }

    /// Whether two of the Bioseqs from the place `from` on (the `-subject` ones) that have a key
    /// alike are not equal.
    fn unequal_from(&self, bioseqs: &[Bioseq<'_>], from: usize) -> bool {
        let alike = self.keys.chunk_by(|a, b| a.0 == b.0);
        alike.into_iter().any(|group| {
            let first = group.partition_point(|&(_, at)| (at as usize) < from);
            let mut rest = group[first..].iter().map(|&(_, at)| bioseqs[at as usize]);
            let Some(one) = rest.next() else {
                return false;
            };
            rest.any(|other| other.value().value != one.value().value)
        })
    }
}

/// The Bioseqs of one data source of the scope: all that were added, and those found so far.
#[derive(Default)]
struct Source {
    all: AddedHandles,
    found: AddedHandles,
    /// The Bioseqs found, in the order found: `found` names them by their place here.
    order: Vec<usize>,
}

// NCBI reference (598d8ae6): c++/src/algo/blast/format/blast_format.cpp:1066-1088
// NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:2117-2156
// NCBI reference (598d8ae6): c++/src/objmgr/scope_info.cpp:865-938
/// The scope's lookups of the places, in NCBI's order. A lookup asks the query Bioseqs, then the
/// `-subject` Bioseqs (a lower priority), and in each first those found before
/// (`x_GetSeqMatch`), then all of them; the scope keeps what it found for the handle.
struct Places<'b, 'a> {
    bioseqs: &'b [Bioseq<'a>],
    sources: [Source; 2],
    bound: FxHashMap<Vec<u8>, usize>,
}

impl Places<'_, '_> {
    /// The Bioseq that the scope finds for `id`; `own`, the place's, for an id without a handle.
    fn find(&mut self, id: &ParsedSeqId, own: usize) -> anyhow::Result<usize> {
        let Ok(Some(handle)) = mask_handle_key(id) else {
            return Ok(own);
        };
        if let Some(&bound) = self.bound.get(&handle) {
            return Ok(bound);
        }
        let bioseqs = self.bioseqs;
        for source in &mut self.sources {
            let order = &source.order;
            let before = source.found.finds_now(id, |at| bioseqs[order[at]].ids());
            let found = match before {
                Some(Finds::One(at)) => order[at],
                Some(Finds::Several) => return Err(refused_in(ARCHIVE_FORMATS, SEVERAL_FOUND)),
                None => match source.all.finds_now(id, |at| bioseqs[at].ids()) {
                    Some(Finds::One(at)) => {
                        source.order.push(at);
                        let (order, place) = (&source.order, source.order.len() - 1);
                        let ids = bioseqs[at].ids().map(|id| (place, id));
                        source.found.extend(ids, |at| bioseqs[order[at]].ids());
                        at
                    }
                    Some(Finds::Several) => return Err(refused_in(ARCHIVE_FORMATS, SEVERAL_FOUND)),
                    None => continue,
                },
            };
            self.bound.insert(handle, found);
            return Ok(found);
        }
        Ok(own)
    }
}

/// The Bioseqs that NCBI writes in the places of the request's query Bioseqs `queries` (none for
/// query locations) and `-subject` Bioseqs `subjects`, whose ids are `shared`. Each query's place
/// is found by its first id (`x_QueryBioseqToSSeqLoc`), each subject's by its best id
/// (`FindBestChoice` by `BestRank`). `ordered`: the archive's first search, of query Bioseqs. In a
/// later one NCBI adds unequal `-subject` copies of an id in the order of their addresses, and with
/// query locations its other lookups come before: refused where that can decide
/// (`SharedIds::unequal_from`). Of unequal copies the first added is written
/// (`PD-LOSAT-NCBI-DEFECTS` exception #2182: NCBI writes a later one where it lies lower in memory).
pub(super) fn found_in_places<'a>(
    shared: &SharedIds,
    queries: Vec<Bioseq<'a>>,
    subjects: Vec<Bioseq<'a>>,
    ordered: bool,
) -> anyhow::Result<(Vec<Bioseq<'a>>, Vec<Bioseq<'a>>)> {
    let split = queries.len();
    let mut bioseqs = queries;
    bioseqs.extend(subjects);
    if !ordered && shared.unequal_from(&bioseqs, split) {
        return Err(refused_in(ARCHIVE_FORMATS, UNEQUAL_COPIES));
    }
    let ids_of = |at: usize| bioseqs[at].ids();
    let source = |places: std::ops::Range<usize>| Source {
        all: AddedHandles::new(
            places.flat_map(|at| ids_of(at).map(move |id| (at, id))),
            ids_of,
        ),
        ..Source::default()
    };
    let mut places = Places {
        bioseqs: &bioseqs,
        sources: [source(0..split), source(split..bioseqs.len())],
        bound: FxHashMap::default(),
    };
    let mut written = Vec::with_capacity(bioseqs.len());
    for (at, bioseq) in bioseqs.iter().enumerate() {
        let id = if at < split {
            bioseq.ids().next()
        } else {
            bioseq.best_id()
        };
        let found = id.map_or(Ok(at), |id| places.find(id, at))?;
        written.push(bioseqs[found]);
    }
    let subjects = written.split_off(split);
    Ok((written, subjects))
}
