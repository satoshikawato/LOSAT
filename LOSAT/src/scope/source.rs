//! What a scope holds of one data source (`CDataSource_ScopeInfo`).

use rustc_hash::FxHashMap;

use super::ids::Handle;
use super::loader::{BioseqId, Process};
use super::{Database, Reason, Stop};
use crate::seqid::model::ParsedSeqId;
use crate::seqid::relation::weak_match_ends_of;

#[derive(Clone, Debug, Default)]
pub(super) struct Source {
    pub(super) loader: Option<u8>,
    /// The source of FASTA queries, whose entries win over those of one priority
    /// (OM/scope_impl.cpp:2138-2147).
    pub(super) editable: bool,
    pub(super) held: Vec<BioseqId>,
    /// The held Bioseqs with each handle, in the order added.
    pub(super) index: FxHashMap<Handle, Holders>,
}

#[derive(Clone, Debug)]
pub(super) struct Holders {
    first: BioseqId,
    more: Vec<BioseqId>,
}

impl Source {
    pub(super) fn take(&mut self, process: &mut Process, bioseq: BioseqId) {
        let handles = &process.bioseq(bioseq).handles;
        let holders = handles.first().and_then(|handle| self.index.get(handle));
        if holders.is_some_and(|own| own.first == bioseq || own.more.contains(&bioseq)) {
            return;
        }
        for (at, &handle) in handles.iter().enumerate() {
            if handles[..at].contains(&handle) {
                continue;
            }
            self.index
                .entry(handle)
                .and_modify(|own| own.more.push(bioseq))
                .or_insert(Holders {
                    first: bioseq,
                    more: Vec::new(),
                });
        }
        self.held.push(bioseq);
        process.hold(bioseq);
    }

    pub(super) fn clear(&mut self, process: &mut Process) {
        self.held
            .drain(..)
            .for_each(|bioseq| process.release(bioseq));
        super::scope::empty(&mut self.index);
    }

    /// `x_FindBestTSE`: of several Bioseqs with the handle one that a lookup gave before, else the
    /// first added (OM/scope_info.cpp:920-939).
    fn holding(&self, process: &Process, handle: Handle) -> Option<BioseqId> {
        let own = self.index.get(&handle)?;
        let mut all = std::iter::once(own.first).chain(own.more.iter().copied());
        all.find(|&bioseq| !own.more.is_empty() && process.bioseq(bioseq).resolved)
            .or(Some(own.first))
    }

    /// The exact handle, else the walk of the matching ones (OM/scope_info.cpp:865-882).
    pub(super) fn pick(
        &self,
        process: &Process,
        asked: Handle,
    ) -> Result<Option<BioseqId>, Reason> {
        if self.index.is_empty() {
            return Ok(None);
        }
        if let Some(bioseq) = self.holding(process, asked) {
            return Ok(Some(bioseq));
        }
        let (mut ranks, mut holders) = (Vec::new(), Vec::new());
        for handle in process.ids.matching(asked) {
            if let Some(bioseq) = self.holding(process, handle) {
                ranks.push(process.ids.rank(handle));
                holders.push(bioseq);
            }
        }
        let Some(&first) = holders.first() else {
            return Ok(None);
        };
        if holders.iter().all(|&bioseq| bioseq == first) {
            return Ok(Some(first));
        }
        let mut ends = weak_match_ends_of(&ranks, |_| true)
            .into_iter()
            .flatten()
            .map(|at| holders[at]);
        let end = ends.next();
        match ends.all(|other| Some(other) == end) {
            true => Ok(end),
            false => Err(Reason::HandleOrder),
        }
    }

    /// A single lookup: what is held, then the loader (OM/scope_info.cpp:832-853,
    /// OM/data_source.cpp:1439-1492).
    pub(super) fn resolve(
        &mut self,
        process: &mut Process,
        db: &dyn Database,
        asked: Handle,
        id: &ParsedSeqId,
    ) -> Result<Option<BioseqId>, Stop> {
        if let Some(bioseq) = self.pick(process, asked).map_err(Stop::Undetermined)? {
            return Ok(Some(bioseq));
        }
        let Some(loader) = self.loader else {
            return Ok(None);
        };
        let loaded = process.load(db, loader, asked, id)?;
        Ok(self.take_answer(process, asked, loaded))
    }

    fn take_answer(
        &mut self,
        process: &mut Process,
        asked: Handle,
        loaded: Option<BioseqId>,
    ) -> Option<BioseqId> {
        let bioseq = loaded.filter(|&bioseq| process.answers(bioseq, asked))?;
        self.take(process, bioseq);
        Some(bioseq)
    }

    /// The bulk lookup of a piece: a loader loads every id, whatever is held
    /// (OM/scope_info.cpp:974-999, OM/data_source.cpp:2005-2067). The answers are in the order that
    /// `piece` has afterwards.
    pub(super) fn bulk(
        &mut self,
        process: &mut Process,
        db: &dyn Database,
        piece: &mut [(Handle, &ParsedSeqId)],
    ) -> Result<Vec<Result<Option<BioseqId>, Reason>>, Stop> {
        let Some(loader) = self.loader else {
            return Ok(piece
                .iter()
                .map(|&(handle, _)| self.pick(process, handle))
                .collect());
        };
        let loaded = process.load_piece(db, loader, piece)?;
        let answers = piece
            .iter()
            .zip(loaded)
            .map(|(&(handle, _), got)| Ok(self.take_answer(process, handle, got?)));
        Ok(answers.collect())
    }

    #[cfg(test)]
    pub(super) fn bytes(&self) -> usize {
        self.held.capacity() * 4 + self.index.capacity() * (size_of::<Holders>() + 12)
    }
}
