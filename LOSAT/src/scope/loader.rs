//! The BLAST database data loader: the OIDs that it remembers (`m_Ids`) and its loaded blobs.

use rustc_hash::{FxHashMap, FxHashSet};

use super::ids::{Handle, Handles};
use super::{Database, Origin, Reason, Record, Stop, Throw, ThrowKind};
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
    holders: u32,
}

#[derive(Clone, Copy, Debug)]
struct Slot {
    handle: Handle,
    oid: u32,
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

    fn peek(&self, handle: Handle) -> Option<u32> {
        self.at.get(&handle).map(|&at| self.slots[at as usize].oid)
    }

    fn get(&mut self, handle: Handle) -> Option<u32> {
        let at = *self.at.get(&handle)?;
        self.unlink(at);
        self.link_newest(at);
        Some(self.slots[at as usize].oid)
    }

    fn put(&mut self, handle: Handle, oid: u32, ids: &mut Handles) {
        if self.get(handle).is_some() {
            self.slots[self.newest as usize].oid = oid;
            return;
        }
        ids.hold(handle);
        let slot = Slot {
            handle,
            oid,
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
    /// The blobs by (OID, asked id) (BDB/bdbloader.cpp:209, 446), each with its last use.
    blobs: FxHashMap<(u32, Handle), (BioseqId, u64)>,
    uses: u64,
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
            uses: 0,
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
            holders: 1,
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
        if bioseq.holders == 0 {
            let bioseq = self.bioseqs[id as usize].take().expect("a held Bioseq");
            self.free.push(id);
            bioseq
                .handles
                .iter()
                .for_each(|&handle| self.ids.release(handle));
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
    /// the header, a failure is not remembered.
    fn oid(
        &mut self,
        db: &dyn Database,
        loader: u8,
        id: &ParsedSeqId,
        asked: Handle,
    ) -> Result<Option<u32>, Stop> {
        let remembered = &mut self.loaders[loader as usize].remembered;
        match remembered.get(asked) {
            Some(UNSURE) => return Err(Stop::Undetermined(Reason::LoadOrder)),
            Some(oid) => return Ok(Some(oid)),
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
        remembered.put(asked, oid, &mut self.ids);
        Ok(Some(oid))
    }

    /// `GetRecords` (BDB/bdbloader.cpp:230-290, 441-462): the blob of `asked`, which the loader's
    /// cache holds.
    pub(super) fn load(
        &mut self,
        db: &dyn Database,
        loader: u8,
        asked: Handle,
        id: &ParsedSeqId,
    ) -> Result<Option<BioseqId>, Stop> {
        // The loader gets the handle's id (SEQ/seq_id_tree.cpp:3293-3310).
        let id = &self.ids.written(id);
        let Some(oid) = self.oid(db, loader, id, asked)? else {
            return Ok(None);
        };
        let own = &mut self.loaders[loader as usize];
        own.uses += 1;
        if let Some((bioseq, used)) = own.blobs.get_mut(&(oid, asked)) {
            *used = own.uses;
            return Ok(Some(*bioseq));
        }
        let used = own.uses;
        let record = db.record(loader, oid)?;
        // c++/src/objtools/blast/seqdb_reader/seqdbvol.cpp:1332-1357
        let Some(line) = record.lines.bioseq_defline(id) else {
            let text = "Error: oid headers do not contain target gi/seq_id.".into();
            return Err(Throw {
                kind: ThrowKind::Database,
                text,
            }
            .into());
        };
        // Every id of every line, before the letters (BDB/cached_sequence.cpp:46-110).
        for held in record.lines.deflines.iter().flat_map(|line| &line.ids) {
            let handle = self.ids.intern(held);
            self.loaders[loader as usize]
                .remembered
                .put(handle, oid, &mut self.ids);
            self.ids.release(handle);
        }
        db.letters(loader, oid)?;
        let bioseq = self.add_bioseq(Origin::Loader(loader), oid, record, line as u32);
        self.ids.hold(asked);
        self.loaders[loader as usize]
            .blobs
            .insert((oid, asked), (bioseq, used));
        Ok(Some(bioseq))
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
            let unsure = self.order_decides(db, loader, tied);
            for &(handle, id) in tied {
                let got = match self.load(db, loader, handle, id) {
                    Err(Stop::Undetermined(why)) => Err(why),
                    got => Ok(got?),
                };
                loaded.push(if unsure.contains(&handle) {
                    Err(Reason::LoadOrder)
                } else {
                    got
                });
            }
            for handle in unsure {
                self.loaders[loader as usize]
                    .remembered
                    .put(handle, UNSURE, &mut self.ids);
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

    /// The end of a scope's locks: the last ten blobs stay (OM/data_source.cpp:2326-2370).
    pub(super) fn unlock(&mut self, loader: u8) {
        let blobs = &mut self.loaders[loader as usize].blobs;
        let mut out = Vec::new();
        if blobs.len() > UNLOCKED_BLOBS {
            let mut uses: Vec<u64> = blobs.values().map(|&(_, used)| used).collect();
            let at = uses.len() - UNLOCKED_BLOBS;
            let first = *uses.select_nth_unstable(at).1;
            blobs.retain(|&(_, asked), &mut (bioseq, used)| {
                if used < first {
                    out.push((asked, bioseq));
                }
                used >= first
            });
            if blobs.capacity() > 64 {
                blobs.shrink_to(2 * UNLOCKED_BLOBS);
            }
        }
        let kept: Vec<BioseqId> = blobs.values().map(|&(bioseq, _)| bioseq).collect();
        for bioseq in kept {
            let bioseq = self.bioseq_mut(bioseq);
            (bioseq.resolved, bioseq.synonyms) = (false, false);
        }
        for (asked, bioseq) in out {
            self.ids.release(asked);
            self.release(bioseq);
        }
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
                own.remembered.slots.capacity() * 16
                    + own.remembered.at.capacity() * 10
                    + own.blobs.capacity() * 27
            })
            .sum();
        self.ids.bytes() + self.bioseqs.capacity() * size_of::<Option<Bioseq>>() + handles + loaders
    }
}
