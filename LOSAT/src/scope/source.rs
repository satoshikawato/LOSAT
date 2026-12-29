//! What a scope holds of one data source (`CDataSource_ScopeInfo`).

use std::collections::VecDeque;

use super::held::{Held, Place};
use super::ids::Handle;
use super::loader::{BioseqId, Process};
use super::{Database, Reason, Stop, Throw};
use crate::seqid::model::ParsedSeqId;

/// The blobs that a scope keeps locked after their last handle (OM/scope_info.cpp:67, 78).
const LAST_USED: usize = 10;

#[derive(Clone, Debug, Default)]
pub(super) struct Source {
    pub(super) place: Place,
    pub(super) loader: Option<u8>,
    /// The source of FASTA queries, whose entries win over those of one priority
    /// (OM/scope_impl.cpp:2138-2147).
    pub(super) editable: bool,
    pub(super) held: Vec<BioseqId>,
    /// `m_TSE_UnlockQueue`: the blobs used last, the latest at the end, each with a lock.
    last_used: VecDeque<BioseqId>,
    /// The blobs that a prefetch linked to its virtual Bioseq, each with a lock.
    linked: Vec<BioseqId>,
}

impl Source {
    pub(super) fn of_loader(loader: u8) -> Self {
        Self {
            loader: Some(loader),
            ..Self::default()
        }
    }

    pub(super) fn of_queries() -> Self {
        Self {
            editable: true,
            ..Self::default()
        }
    }

    pub(super) fn take(&mut self, process: &mut Process, held: &mut Held, bioseq: BioseqId) {
        let handles = &process.bioseq(bioseq).handles;
        // Only a loader gives a Bioseq a second time.
        let first = handles.first().filter(|_| self.loader.is_some());
        if first.is_some_and(|&handle| held.has(self.place, handle, bioseq)) {
            return;
        }
        for (at, &handle) in handles.iter().enumerate() {
            if !handles[..at].contains(&handle) {
                held.add(self.place, handle, bioseq);
            }
        }
        self.held.push(bioseq);
        process.hold(bioseq);
    }

    /// A handle of the blob is taken and given back (OM/scope_info.cpp:555-600).
    pub(super) fn used(
        &mut self,
        process: &mut Process,
        db: &dyn Database,
        bioseq: BioseqId,
    ) -> Result<(), Throw> {
        if self.loader.is_some() {
            process.lock(db, bioseq)?;
            self.give_back(process, bioseq);
        }
        Ok(())
    }

    /// The last handle goes; its lock becomes that of the last ten.
    pub(super) fn give_back(&mut self, process: &mut Process, bioseq: BioseqId) {
        if let Some(at) = self.last_used.iter().position(|&other| other == bioseq) {
            self.last_used.remove(at);
            process.unlock(bioseq);
        }
        self.last_used.push_back(bioseq);
        if self.last_used.len() > LAST_USED {
            let out = self.last_used.pop_front();
            process.unlock(out.expect("more than ten"));
        }
    }

    /// `AddUsedTSE`: a lock until the reset (OM/scope_info.cpp:1245-1267).
    pub(super) fn link(&mut self, process: &mut Process, db: &dyn Database, bioseq: BioseqId) {
        if !process.bioseq(bioseq).linked && process.lock(db, bioseq).is_ok() {
            process.bioseq_mut(bioseq).linked = true;
            self.linked.push(bioseq);
        }
    }

    /// `ResetDS` (OM/scope_info.cpp:622-648); the scope clears the index.
    pub(super) fn clear(&mut self, process: &mut Process) {
        if let Some(loader) = self.loader {
            for &bioseq in &self.held {
                let bioseq = process.bioseq_mut(bioseq);
                (bioseq.resolved, bioseq.synonyms, bioseq.linked) = (false, false, false);
            }
            self.linked.extend(self.last_used.drain(..));
            process.unlock_all(loader, &self.linked);
            self.linked = Vec::new();
        }
        self.held
            .drain(..)
            .for_each(|bioseq| process.release(bioseq));
    }

    /// The loader's part of a single lookup, where the source holds nothing for the id
    /// (OM/scope_info.cpp:832-853, OM/data_source.cpp:1439-1492).
    pub(super) fn load(
        &mut self,
        process: &mut Process,
        held: &mut Held,
        db: &dyn Database,
        asked: Handle,
        id: &ParsedSeqId,
    ) -> Result<Option<BioseqId>, Stop> {
        let Some(loader) = self.loader else {
            return Ok(None);
        };
        let loaded = process.load(db, loader, asked, id)?;
        let answer = self.take_answer(process, held, asked, loaded);
        if let Some(bioseq) = answer {
            self.give_back(process, bioseq);
        }
        Ok(answer)
    }

    /// The loaded blob, if it answers; else its lock goes.
    fn take_answer(
        &mut self,
        process: &mut Process,
        held: &mut Held,
        asked: Handle,
        loaded: Option<BioseqId>,
    ) -> Option<BioseqId> {
        let bioseq = loaded?;
        if process.answers(bioseq, asked) {
            self.take(process, held, bioseq);
            return Some(bioseq);
        }
        process.unlock(bioseq);
        None
    }

    /// The bulk lookup of a piece by `loader`, this source's: it loads every id, whatever is held
    /// (OM/scope_info.cpp:974-999, OM/data_source.cpp:2005-2067). The answers are in the order that
    /// `piece` has afterwards, each with a lock.
    pub(super) fn bulk(
        &mut self,
        process: &mut Process,
        held: &mut Held,
        db: &dyn Database,
        loader: u8,
        piece: &mut [(Handle, &ParsedSeqId)],
    ) -> Result<Vec<Result<Option<BioseqId>, Reason>>, Stop> {
        let loaded = process.load_piece(db, loader, piece)?;
        let answers = piece
            .iter()
            .zip(loaded)
            .map(|(&(handle, _), got)| Ok(self.take_answer(process, held, handle, got?)));
        Ok(answers.collect())
    }

    #[cfg(test)]
    pub(super) fn bytes(&self) -> usize {
        (self.held.capacity() + self.linked.capacity()) * 4
    }
}
