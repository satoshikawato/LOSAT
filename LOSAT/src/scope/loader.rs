//! The BLAST database data loader: the OIDs that it remembers (`m_Ids`) and its loaded blobs.

use std::cell::RefCell;
use std::collections::VecDeque;

use rustc_hash::{FxHashMap, FxHashSet};

use super::ids::{Handle, Handles};
use super::{Database, Index, Origin, Reason, Record, Records, Stop, Throw, ThrowKind};
use crate::seqid::model::ParsedSeqId;
use crate::seqid::relation::matches;

/// A Bioseq of the state, valid while a source or a loader's cache holds it.
pub(crate) type BioseqId = u32;

/// `m_Ids` (BDB/bdbloader.cpp:186).
const REMEMBERED_IDS: usize = 1000;
/// The unlocked blobs that a data source keeps (OM/data_source.cpp:93-95).
const UNLOCKED_BLOBS: usize = 10;
/// An `m_Ids` value that depends on the order of two loads.
const UNSURE: u32 = u32::MAX;
const NONE: u32 = u32::MAX;

/// One entry of the scope: a query, a subject record, or a loader's blob (OID, asked id).
#[derive(Clone, Debug)]
pub(super) struct Bioseq {
    pub(super) origin: Origin,
    pub(super) number: u32,
    pub(super) record: Record,
    pub(super) line: u32,
    pub(super) handles: Box<[Handle]>,
    /// A lookup of this scope gave it (OM/scope_info.cpp:920-939).
    pub(super) resolved: bool,
    /// Its synonyms were asked in this scope (OM/scope_impl.cpp:3160-3198).
    pub(super) synonyms: bool,
    /// A prefetch keeps it (`m_UsedByTSE`).
    pub(super) linked: bool,
    /// The sources that hold it, and its loader while it is loaded.
    holders: u32,
    /// The handle that a loader's blob was asked by (BDB/bdbloader.cpp:209, 446).
    asked: Handle,
    loaded: bool,
    /// What keeps a loaded blob from the loader's cache (`m_LockCounter`).
    locks: u32,
}

#[derive(Clone, Copy, Debug)]
struct Slot {
    handle: Handle,
    oid: u32,
    /// Only if a blob was loaded again was the handle registered; else the index answers.
    unsure: bool,
    older: u32,
    newer: u32,
}

/// `limited_size_map`: every use moves a handle to the newest place
/// (c++/include/util/limited_size_map.hpp:200-275).
#[derive(Clone, Debug)]
struct RememberedIds {
    slots: Vec<Slot>,
    at: FxHashMap<Handle, u32>,
    oldest: u32,
    newest: u32,
}

impl RememberedIds {
    fn unlink(&mut self, at: u32) {
        let Slot { older, newer, .. } = self.slots[at as usize];
        match older {
            NONE => self.oldest = newer,
            older => self.slots[older as usize].newer = newer,
        }
        match newer {
            NONE => self.newest = older,
            newer => self.slots[newer as usize].older = older,
        }
    }

    fn link_newest(&mut self, at: u32) {
        let older = std::mem::replace(&mut self.newest, at);
        (self.slots[at as usize].older, self.slots[at as usize].newer) = (older, NONE);
        match older {
            NONE => self.oldest = at,
            older => self.slots[older as usize].newer = at,
        }
    }

    fn peek(&self, handle: Handle) -> Option<(u32, bool)> {
        let slot = &self.slots[*self.at.get(&handle)? as usize];
        Some((slot.oid, slot.unsure))
    }

    fn get(&mut self, handle: Handle) -> Option<(u32, bool)> {
        let at = *self.at.get(&handle)?;
        self.unlink(at);
        self.link_newest(at);
        self.peek(handle)
    }

    fn put(&mut self, handle: Handle, oid: u32, unsure: bool, ids: &mut Handles) {
        if self.get(handle).is_some() {
            let slot = &mut self.slots[self.newest as usize];
            (slot.oid, slot.unsure) = (oid, unsure);
            return;
        }
        ids.hold(handle);
        let slot = Slot {
            handle,
            oid,
            unsure,
            older: NONE,
            newer: NONE,
        };
        let at = match self.slots.len() < REMEMBERED_IDS {
            true => {
                self.slots.push(slot);
                self.slots.len() as u32 - 1
            }
            false => {
                let at = self.oldest;
                self.unlink(at);
                let out = std::mem::replace(&mut self.slots[at as usize], slot).handle;
                self.at.remove(&out);
                ids.release(out);
                at
            }
        };
        self.at.insert(handle, at);
        self.link_newest(at);
    }
}

#[derive(Clone, Debug)]
struct Loader {
    remembered: RememberedIds,
    /// The blobs that are loaded or in a scope, by (OID, asked id) (BDB/bdbloader.cpp:209, 446).
    blobs: FxHashMap<(u32, Handle), BioseqId>,
    /// `m_Blob_Cache`: the loaded blobs without a lock, the oldest first, each with the number of
    /// its release: those of one number were released in the order of addresses.
    unlocked: VecDeque<(BioseqId, u64)>,
    releases: u64,
    /// The keys of blobs that such an order may have kept.
    maybe_loaded: FxHashSet<(u32, Handle)>,
}

/// The database for a group of loads whose order may decide: it is asked before the loads and by
/// them, each id and record once.
struct Once<'a> {
    db: &'a dyn Database,
    oids: RefCell<FxHashMap<ParsedSeqId, Result<Option<u32>, Throw>>>,
    records: RefCell<FxHashMap<u32, Result<Record, Throw>>>,
}

impl<'a> Once<'a> {
    fn new(db: &'a dyn Database) -> Self {
        Self {
            db,
            oids: RefCell::default(),
            records: RefCell::default(),
        }
    }
}

impl Index for Once<'_> {
    fn oid(&self, loader: u8, id: &ParsedSeqId) -> Result<Option<u32>, Throw> {
        if let Some(known) = self.oids.borrow().get(id) {
            return known.clone();
        }
        let oid = self.db.oid(loader, id);
        self.oids.borrow_mut().insert(id.clone(), oid.clone());
        oid
    }
}

impl Records for Once<'_> {
    fn length(&self, loader: u8, oid: u32) -> u32 {
        self.db.length(loader, oid)
    }
    fn record(&self, loader: u8, oid: u32) -> Result<Record, Throw> {
        let mut records = self.records.borrow_mut();
        let read = || self.db.record(loader, oid);
        records.entry(oid).or_insert_with(read).clone()
    }
    fn letters(&self, loader: u8, oid: u32) -> Result<(), Throw> {
        self.db.letters(loader, oid)
    }
}

/// What outlives a scope: the handles, the Bioseqs and the loaders.
#[derive(Clone, Debug, Default)]
pub(super) struct Process {
    pub(super) ids: Handles,
    bioseqs: Vec<Option<Bioseq>>,
    free: Vec<BioseqId>,
    loaders: Vec<Loader>,
}

impl Process {
    pub(super) fn add_loader(&mut self) -> u8 {
        let remembered = RememberedIds {
            slots: Vec::new(),
            at: FxHashMap::default(),
            oldest: NONE,
            newest: NONE,
        };
        self.loaders.push(Loader {
            remembered,
            blobs: FxHashMap::default(),
            unlocked: VecDeque::new(),
            releases: 0,
            maybe_loaded: FxHashSet::default(),
        });
        self.loaders.len() as u8 - 1
    }

    pub(super) fn bioseq(&self, id: BioseqId) -> &Bioseq {
        self.bioseqs[id as usize].as_ref().expect("a held Bioseq")
    }

    pub(super) fn bioseq_mut(&mut self, id: BioseqId) -> &mut Bioseq {
        self.bioseqs[id as usize].as_mut().expect("a held Bioseq")
    }

    /// The Bioseq of `record` with the ids of its line `line`; the caller holds it once.
    pub(super) fn add_bioseq(
        &mut self,
        origin: Origin,
        number: u32,
        record: Record,
        line: u32,
    ) -> BioseqId {
        let handles = record.lines.deflines[line as usize]
            .ids
            .iter()
            .map(|id| self.ids.intern(id))
            .collect();
        let bioseq = Bioseq {
            origin,
            number,
            record,
            line,
            handles,
            resolved: false,
            synonyms: false,
            linked: false,
            holders: 1,
            asked: 0,
            loaded: false,
            locks: 0,
        };
        let id = self.free.pop().unwrap_or(self.bioseqs.len() as BioseqId);
        match self.bioseqs.get_mut(id as usize) {
            Some(slot) => *slot = Some(bioseq),
            None => self.bioseqs.push(Some(bioseq)),
        }
        id
    }

    pub(super) fn hold(&mut self, id: BioseqId) {
        self.bioseq_mut(id).holders += 1;
    }

    pub(super) fn release(&mut self, id: BioseqId) {
        let bioseq = self.bioseq_mut(id);
        bioseq.holders -= 1;
        if bioseq.holders > 0 {
            return;
        }
        let bioseq = self.bioseqs[id as usize].take().expect("a held Bioseq");
        self.free.push(id);
        if let Origin::Loader(loader) = bioseq.origin {
            let blobs = &mut self.loaders[loader as usize].blobs;
            blobs.remove(&(bioseq.number, bioseq.asked));
            self.ids.release(bioseq.asked);
        }
        let handles = bioseq.handles.iter();
        handles.for_each(|&handle| self.ids.release(handle));
    }

    /// A blob gets a lock; one that was dropped is loaded again, and registers its ids again
    /// (OM/scope_info.cpp:578-600, BDB/bdbloader.cpp:449-462). Queries and subjects have none.
    pub(super) fn lock(&mut self, db: &dyn Database, id: BioseqId) -> Result<(), Throw> {
        let bioseq = self.bioseq(id);
        let Origin::Loader(loader) = bioseq.origin else {
            return Ok(());
        };
        let (oid, asked, locks) = (bioseq.number, bioseq.asked, bioseq.locks);
        if !bioseq.loaded {
            let record = db.record(loader, oid)?;
            self.register(loader, oid, asked, &record);
            db.letters(loader, oid)?;
            self.bioseq_mut(id).loaded = true;
            self.hold(id);
        } else if locks == 0 {
            // OM/data_source.cpp:2374-2392
            self.loaders[loader as usize]
                .unlocked
                .retain(|&(other, _)| other != id);
        }
        self.bioseq_mut(id).locks += 1;
        Ok(())
    }

    /// A lock goes; the last leaves the blob to the loader's cache of ten.
    pub(super) fn unlock(&mut self, id: BioseqId) {
        if let Some(loader) = self.drop_lock(id) {
            self.keep_unlocked(loader, &[id]);
        }
    }

    /// The loader whose blob has lost its last lock.
    fn drop_lock(&mut self, id: BioseqId) -> Option<u8> {
        let bioseq = self.bioseq_mut(id);
        let Origin::Loader(loader) = bioseq.origin else {
            return None;
        };
        bioseq.locks -= 1;
        (bioseq.locks == 0).then_some(loader)
    }

    /// The end of a scope's locks, all at one time: `m_TSE_LockSet` lets them go in the order of
    /// addresses (OM/scope_info.cpp:636-646, c++/include/objmgr/impl/tse_lock.hpp:162).
    pub(super) fn unlock_all(&mut self, loader: u8, locked: &[BioseqId]) {
        let last = |id: &BioseqId| self.drop_lock(*id).is_some();
        let released: Vec<BioseqId> = locked.iter().copied().filter(last).collect();
        self.keep_unlocked(loader, &released);
    }

    /// `x_ReleaseLastTSELock` (OM/data_source.cpp:2326-2370).
    fn keep_unlocked(&mut self, loader: u8, released: &[BioseqId]) {
        let own = &mut self.loaders[loader as usize];
        own.releases += 1;
        let number = own.releases;
        own.unlocked.extend(released.iter().map(|&id| (id, number)));
        if own.unlocked.len() >= UNLOCKED_BLOBS {
            let gone = std::mem::take(&mut own.maybe_loaded);
            gone.iter().for_each(|&(_, asked)| self.ids.release(asked));
        }
        let own = &mut self.loaders[loader as usize];
        let mut excess = own.unlocked.len().saturating_sub(UNLOCKED_BLOBS);
        let mut dropped = Vec::new();
        while excess > 0 {
            let number = own.unlocked[0].1;
            let tied = own.unlocked.partition_point(|&(_, other)| other <= number);
            let unsure = tied > excess;
            dropped.extend(own.unlocked.drain(..tied).map(|(id, _)| (id, unsure)));
            excess = excess.saturating_sub(tied);
        }
        for (id, unsure) in dropped {
            let bioseq = self.bioseq_mut(id);
            bioseq.loaded = false;
            let key = (bioseq.number, bioseq.asked);
            if unsure {
                self.ids.hold(key.1);
                self.loaders[loader as usize].maybe_loaded.insert(key);
            }
            self.release(id);
        }
    }

    /// Every id of every line, before the letters (BDB/cached_sequence.cpp:46-110). Where the blob
    /// may still have been loaded, only what both cases remember is sure.
    fn register(&mut self, loader: u8, oid: u32, asked: Handle, record: &Record) {
        let own = &mut self.loaders[loader as usize];
        let maybe = own.maybe_loaded.remove(&(oid, asked));
        if maybe {
            self.ids.release(asked);
        }
        for held in record.lines.deflines.iter().flat_map(|line| &line.ids) {
            let handle = self.ids.intern(held);
            let (oid, unsure) = match own.remembered.peek(handle) {
                Some((other, _)) if maybe && other != oid => (UNSURE, false),
                Some((_, unsure)) if maybe => (oid, unsure),
                None if maybe => (oid, true),
                _ => (oid, false),
            };
            own.remembered.put(handle, oid, unsure, &mut self.ids);
            self.ids.release(handle);
        }
    }

    /// Whether a lookup of `asked` finds the Bioseq when it is asked alone.
    pub(super) fn answers(&self, bioseq: BioseqId, asked: Handle) -> bool {
        let handles = &self.bioseq(bioseq).handles;
        handles.contains(&asked)
            || self
                .ids
                .matching(asked)
                .iter()
                .any(|other| handles.contains(other))
    }

    /// `x_GetOid` (BDB/bdbloader.cpp:379-424): a remembered OID is not checked, a found one is by
    /// the header, a failure is not remembered. With the record where it was read.
    fn oid(
        &mut self,
        db: &dyn Database,
        loader: u8,
        id: &ParsedSeqId,
        asked: Handle,
    ) -> Result<Option<(u32, Option<Record>)>, Stop> {
        let remembered = &mut self.loaders[loader as usize].remembered;
        match remembered.get(asked) {
            Some((UNSURE, _)) => return Err(Stop::Undetermined(Reason::LoadOrder)),
            Some((oid, true)) if db.oid(loader, id)? != Some(oid) => {
                return Err(Stop::Undetermined(Reason::LoadOrder))
            }
            Some((oid, _)) => return Ok(Some((oid, None))),
            None => {}
        }
        // From 127 on a chain number without a chain-id finds no record (rule 2.19: NCBI's runs).
        if matches!(id, ParsedSeqId::Pdb(pdb) if pdb.chain_id.is_none() && pdb.chain.is_some_and(|chain| !(1..127).contains(&chain)))
        {
            return Ok(None);
        }
        let Some(oid) = db.oid(loader, id)? else {
            return Ok(None);
        };
        let record = db.record(loader, oid)?;
        if !record
            .lines
            .deflines
            .iter()
            .flat_map(|line| &line.ids)
            .any(|held| matches(id, held))
        {
            return Ok(None);
        }
        remembered.put(asked, oid, false, &mut self.ids);
        Ok(Some((oid, Some(record))))
    }

    /// `GetRecords` (BDB/bdbloader.cpp:230-290, 441-462): the blob of `asked`, with a lock for the
    /// caller.
    pub(super) fn load(
        &mut self,
        db: &dyn Database,
        loader: u8,
        asked: Handle,
        id: &ParsedSeqId,
    ) -> Result<Option<BioseqId>, Stop> {
        // The loader gets the handle's id (SEQ/seq_id_tree.cpp:3293-3310).
        let id = &self.ids.written(id);
        let Some((oid, record)) = self.oid(db, loader, id, asked)? else {
            return Ok(None);
        };
        if let Some(&blob) = self.loaders[loader as usize].blobs.get(&(oid, asked)) {
            self.lock(db, blob)?;
            return Ok(Some(blob));
        }
        let record = record.map_or_else(|| db.record(loader, oid), Ok)?;
        // c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1332-1357
        let Some(line) = record.lines.bioseq_defline(id) else {
            let text = "Error: oid headers do not contain target gi/seq_id.".into();
            return Err(Throw {
                kind: ThrowKind::Database,
                text,
            }
            .into());
        };
        self.register(loader, oid, asked, &record);
        db.letters(loader, oid)?;
        let blob = self.add_bioseq(Origin::Loader(loader), oid, record, line as u32);
        self.ids.hold(asked);
        let bioseq = self.bioseq_mut(blob);
        (bioseq.asked, bioseq.loaded, bioseq.locks) = (asked, true, 1);
        let blobs = &mut self.loaders[loader as usize].blobs;
        blobs.insert((oid, asked), blob);
        Ok(Some(blob))
    }

    /// The loads of a piece in the order of `CSeq_id_Handle::operator<`
    /// (OM/data_source.cpp:2005-2060, c++/include/objects/seq/seq_id_handle.hpp:201-207).
    pub(super) fn load_piece(
        &mut self,
        db: &dyn Database,
        loader: u8,
        piece: &mut [(Handle, &ParsedSeqId)],
    ) -> Result<Vec<Result<Option<BioseqId>, Reason>>, Stop> {
        piece.sort_by_key(|&(handle, _)| self.ids.rank(handle).order);
        let mut loaded = Vec::with_capacity(piece.len());
        let mut rest = &piece[..];
        while let Some(&(first, _)) = rest.first() {
            let order = self.ids.rank(first).order;
            let (tied, after) = rest.split_at(
                rest.partition_point(|&(handle, _)| self.ids.rank(handle).order <= order),
            );
            rest = after;
            let once = Once::new(db);
            let db: &dyn Database = if tied.len() < 2 { db } else { &once };
            let unsure = self.order_decides(db, loader, tied);
            for &(handle, id) in tied {
                let got = match self.load(db, loader, handle, id) {
                    Err(Stop::Undetermined(why)) => Err(why),
                    Err(throw) => {
                        // The map of the locks goes from its last key to its first.
                        let locked = loaded.into_iter().rev().filter_map(Result::ok).flatten();
                        locked.for_each(|blob| self.unlock(blob));
                        return Err(throw);
                    }
                    Ok(Some(blob)) if unsure.contains(&handle) => {
                        self.unlock(blob);
                        Err(Reason::LoadOrder)
                    }
                    Ok(got) => Ok(got),
                };
                loaded.push(got);
            }
            for handle in unsure {
                self.loaders[loader as usize]
                    .remembered
                    .put(handle, UNSURE, false, &mut self.ids);
            }
        }
        Ok(loaded)
    }

    /// The handles of `tied`, loaded in the order of addresses, whose record that order decides:
    /// another load of `tied` registers them with its own OID.
    fn order_decides(
        &self,
        db: &dyn Database,
        loader: u8,
        tied: &[(Handle, &ParsedSeqId)],
    ) -> FxHashSet<Handle> {
        let mut unsure = FxHashSet::default();
        if tied.len() < 2 {
            return unsure;
        }
        let remembered = &self.loaders[loader as usize].remembered;
        let oids: FxHashMap<Handle, Option<u32>> = tied
            .iter()
            .map(|&(handle, id)| {
                (
                    handle,
                    remembered
                        .peek(handle)
                        .map(|(oid, _)| oid)
                        .or_else(|| db.oid(loader, id).ok().flatten()),
                )
            })
            .collect();
        for (&handle, &oid) in &oids {
            let Some(record) = oid
                .filter(|&oid| oid != UNSURE)
                .and_then(|oid| db.record(loader, oid).ok())
            else {
                continue;
            };
            let held = record
                .lines
                .deflines
                .iter()
                .flat_map(|line| &line.ids)
                .filter_map(|id| self.ids.find(id));
            unsure.extend(held.filter(|other| {
                *other != handle && oids.get(other).is_some_and(|&own| own != oid)
            }));
        }
        unsure
    }

    #[cfg(test)]
    pub(super) fn bytes(&self) -> usize {
        let handles: usize = self
            .bioseqs
            .iter()
            .flatten()
            .map(|bioseq| bioseq.handles.len() * 4 + 16)
            .sum();
        let loaders: usize = self
            .loaders
            .iter()
            .map(|own| {
                own.remembered.slots.capacity() * 20
                    + own.remembered.at.capacity() * 10
                    + own.blobs.capacity() * 13
                    + own.maybe_loaded.capacity() * 9
            })
            .sum();
        self.ids.bytes() + self.bioseqs.capacity() * size_of::<Option<Bioseq>>() + handles + loaders
    }
}
