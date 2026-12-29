//! Which Bioseqs the sources of a scope hold, by handle: one index for all of them, so that a
//! lookup meets only the sources that can answer it, however many there are.

use std::cmp::Reverse;
use std::ops::Range;

use rustc_hash::FxHashMap;

use super::ids::Handle;
use super::loader::{BioseqId, Process};
use super::Reason;
use crate::seqid::relation::{weak_match_ends_of, HandleRank};

/// A source's priority and its number among those of that priority: the order in which they are
/// asked (c++/include/objmgr/impl/priority.hpp:67). It stays when other sources are added.
pub(super) type Place = (i32, u32);

/// What a source that holds an id gives for it.
pub(super) type Pick = (Place, Result<BioseqId, Reason>);

#[derive(Clone, Debug)]
struct Holders {
    first: (Place, BioseqId),
    more: Vec<(Place, BioseqId)>,
}

impl Holders {
    fn all(&self) -> impl Iterator<Item = (Place, BioseqId)> + '_ {
        std::iter::once(self.first).chain(self.more.iter().copied())
    }
}

/// The held Bioseqs with each handle, in the order added.
#[derive(Clone, Debug, Default)]
pub(super) struct Held(FxHashMap<Handle, Holders>);

impl Held {
    pub(super) fn has(&self, place: Place, handle: Handle, bioseq: BioseqId) -> bool {
        self.0
            .get(&handle)
            .is_some_and(|own| own.all().any(|held| held == (place, bioseq)))
    }

    pub(super) fn add(&mut self, place: Place, handle: Handle, bioseq: BioseqId) {
        self.0
            .entry(handle)
            .and_modify(|own| own.more.push((place, bioseq)))
            .or_insert(Holders {
                first: (place, bioseq),
                more: Vec::new(),
            });
    }

    /// The end of every source's entries at a reset.
    pub(super) fn clear(&mut self) {
        super::scope::empty(&mut self.0);
    }

    /// `x_FindBestTSE` of each source of `within` that has the handle, in their order: of several
    /// Bioseqs one that a lookup gave before, else the first added (OM/scope_info.cpp:920-939).
    fn best(
        &self,
        process: &Process,
        within: &Range<Place>,
        handle: Handle,
    ) -> Vec<(Place, BioseqId)> {
        let Some(own) = self.0.get(&handle) else {
            return Vec::new();
        };
        let mut best: Vec<_> = own
            .all()
            .filter(|(place, _)| within.contains(place))
            .collect();
        best.sort_by_key(|&(place, bioseq)| (place, Reverse(process.bioseq(bioseq).resolved)));
        best.dedup_by_key(|&mut (place, _)| place);
        best
    }

    /// What the sources of `within`, all of one priority, hold for `asked`, in their order: the
    /// exact handle, else the walk of the matching ones (OM/scope_info.cpp:865-882). `matching`
    /// keeps these from one call to the next, as long as no loader is asked: a load makes and ends
    /// handles.
    pub(super) fn picks(
        &self,
        process: &Process,
        within: &Range<Place>,
        asked: Handle,
        matching: &mut Option<Vec<Handle>>,
    ) -> Vec<Pick> {
        if self.0.is_empty() || within.is_empty() {
            return Vec::new();
        }
        let exact = self.best(process, within, asked);
        let mut picks: Vec<Pick> = exact.iter().map(|&(place, own)| (place, Ok(own))).collect();
        if exact.len() == (within.end.1 - within.start.1) as usize {
            return picks;
        }
        let mut weak: Vec<(Place, HandleRank, BioseqId)> = Vec::new();
        for &handle in &*matching.get_or_insert_with(|| process.ids.matching(asked)) {
            let held = self.best(process, within, handle).into_iter();
            let rank = process.ids.rank(handle);
            weak.extend(
                held.filter(|(place, _)| exact.binary_search_by_key(place, |own| own.0).is_err())
                    .map(|(place, bioseq)| (place, rank, bioseq)),
            );
        }
        if weak.is_empty() {
            return picks;
        }
        // Stable: the handles of one source stay in the order of `matching`.
        weak.sort_by_key(|&(place, ..)| place);
        for held in weak.chunk_by(|a, b| a.0 == b.0) {
            let walked = walk(held).transpose();
            picks.extend(walked.map(|pick| (held[0].0, pick)));
        }
        picks.sort_by_key(|&(place, _)| place);
        picks
    }

    #[cfg(test)]
    pub(super) fn bytes(&self) -> usize {
        self.0.capacity() * (size_of::<Holders>() + 12)
    }
}

/// The Bioseq at which the walk of one source's matching handles ends.
fn walk(held: &[(Place, HandleRank, BioseqId)]) -> Result<Option<BioseqId>, Reason> {
    let first = held[0].2;
    if held.iter().all(|&(.., bioseq)| bioseq == first) {
        return Ok(Some(first));
    }
    let ranks: Vec<HandleRank> = held.iter().map(|&(_, rank, _)| rank).collect();
    let mut ends = weak_match_ends_of(&ranks, |_| true)
        .into_iter()
        .flatten()
        .map(|at| held[at].2);
    let end = ends.next();
    match ends.all(|other| Some(other) == end) {
        true => Ok(end),
        false => Err(Reason::HandleOrder),
    }
}
