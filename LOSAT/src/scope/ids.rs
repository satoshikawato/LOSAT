//! The Seq-id handles that exist in the process (`CSeq_id_Mapper`), each counted by its holders.

use std::collections::BTreeSet;
use std::sync::Arc;

use rustc_hash::FxHashMap;

use crate::seqid::mask_handle::{
    handle_seq_id, mask_handle_key, mask_info_key, textseq_pack_prefix, textseq_packs,
    unpacked_accession, UnpackedAccessions,
};
use crate::seqid::model::ParsedSeqId;
use crate::seqid::relation::{
    class_keys, has_handle, hash_handle_bytes, matching_ids, weak_match_holds_with, HandleRank,
    NameBlockers,
};

/// A `CSeq_id_Handle`, valid while it is held.
pub(super) type Handle = u32;

#[derive(Clone, Debug)]
struct Entry {
    id: Arc<ParsedSeqId>,
    rank: HandleRank,
    packed: bool,
    holders: u32,
}

/// The `CSeq_id_Info` that packed handles share (SEQ/seq_id_tree.cpp:1165-1183).
#[derive(Clone, Debug)]
struct Info {
    first: Arc<ParsedSeqId>,
    handles: u32,
}

#[derive(Clone, Debug, Default)]
pub(super) struct Handles {
    entries: Vec<Option<Entry>>,
    free: Vec<Handle>,
    /// Each handle under its own key and under its accession's and name's (`class_keys`).
    keys: BTreeSet<(u64, Handle)>,
    infos: FxHashMap<Vec<u8>, Info>,
}

/// The handle's bytes; a `giim` id, whose handle depends on the ids before it, by its value.
fn key_of(id: &ParsedSeqId) -> Option<Vec<u8>> {
    mask_handle_key(id).unwrap_or_else(|_| Some(format!("{id:?}").into_bytes()))
}

fn info_key(id: &ParsedSeqId) -> Vec<u8> {
    mask_info_key(id)
        .ok()
        .flatten()
        .expect("a packed Seq-id has an info")
}

fn packs(id: &ParsedSeqId) -> bool {
    id.textseq().is_some_and(textseq_packs)
}

impl Handles {
    fn entry(&self, handle: Handle) -> &Entry {
        self.entries[handle as usize]
            .as_ref()
            .expect("a held handle")
    }

    fn under(&self, key: u64) -> impl Iterator<Item = Handle> + '_ {
        self.keys
            .range((key, 0)..=(key, Handle::MAX))
            .map(|&(_, handle)| handle)
    }

    fn find_key(&self, key: &[u8]) -> Option<Handle> {
        self.under(hash_handle_bytes(key)).find(|&handle| {
            let id = &self.entry(handle).id;
            has_handle(id, key)
                || matches!(**id, ParsedSeqId::Giim(_)) && key_of(id).as_deref() == Some(key)
        })
    }

    pub(super) fn find(&self, id: &ParsedSeqId) -> Option<Handle> {
        self.find_key(&key_of(id)?)
    }

    /// `CSeq_id_Handle::GetHandle`; the caller holds it once.
    pub(super) fn intern(&mut self, id: &ParsedSeqId) -> Handle {
        let key = key_of(id);
        if let Some(handle) = key.as_deref().and_then(|key| self.find_key(key)) {
            self.hold(handle);
            return handle;
        }
        let (id, packed) = (Arc::new(id.clone()), packs(id));
        if packed {
            // The info keeps the id that made it (SEQ/seq_id_tree.cpp:1176-1178).
            let info = self.infos.entry(info_key(&id)).or_insert_with(|| Info {
                first: id.clone(),
                handles: 0,
            });
            info.handles += 1;
        }
        let handle = self.free.pop().unwrap_or(self.entries.len() as Handle);
        // An id with neither accession nor name gets a new handle at every call.
        self.keys
            .extend(key.iter().map(|key| (hash_handle_bytes(key), handle)));
        self.keys.extend(
            id.textseq()
                .into_iter()
                .flat_map(class_keys)
                .map(|key| (key, handle)),
        );
        let entry = Some(Entry {
            rank: HandleRank::of(&id),
            id,
            packed,
            holders: 1,
        });
        match self.entries.get_mut(handle as usize) {
            Some(slot) => *slot = entry,
            None => self.entries.push(entry),
        }
        handle
    }

    pub(super) fn hold(&mut self, handle: Handle) {
        self.entries[handle as usize]
            .as_mut()
            .expect("a held handle")
            .holders += 1;
    }

    /// The last holder's release ends the handle, and the last handle's its info
    /// (SEQ/seq_id_tree.cpp:1259-1262, 1306-1318).
    pub(super) fn release(&mut self, handle: Handle) {
        let slot = &mut self.entries[handle as usize];
        let entry = slot.as_mut().expect("a held handle");
        entry.holders -= 1;
        if entry.holders > 0 {
            return;
        }
        let Entry { id, packed, .. } = slot.take().expect("a held handle");
        self.free.push(handle);
        for key in key_of(&id)
            .iter()
            .map(|key| hash_handle_bytes(key))
            .chain(id.textseq().into_iter().flat_map(class_keys))
        {
            self.keys.remove(&(key, handle));
        }
        if packed {
            let key = info_key(&id);
            let info = self
                .infos
                .get_mut(&key)
                .expect("a packed handle has an info");
            info.handles -= 1;
            if info.handles == 0 {
                self.infos.remove(&key);
            }
        }
    }

    pub(super) fn id(&self, handle: Handle) -> &Arc<ParsedSeqId> {
        &self.entry(handle).id
    }

    pub(super) fn rank(&self, handle: Handle) -> HandleRank {
        self.entry(handle).rank
    }

    /// `GetSeqId()` of the id's handle: with the type of the first id of its info
    /// (SEQ/seq_id_tree.cpp:965).
    pub(super) fn written(&self, id: &ParsedSeqId) -> ParsedSeqId {
        let first = match packs(id) {
            true => self.infos.get(&info_key(id)).map(|info| &info.first),
            false => self.find(id).map(|handle| self.id(handle)),
        };
        handle_seq_id(first.map_or(id, |first| first), id)
    }

    /// The other handles that may answer for `asked`, weakly too (`GetMatchingHandles`,
    /// SEQ/seq_id_mapper.cpp:186-215, SEQ/seq_id_tree.cpp:1436-1507).
    pub(super) fn matching(&self, asked: Handle) -> Vec<Handle> {
        let id = &self.entry(asked).id;
        let Some(text) = id.textseq() else {
            return matching_ids(id)
                .iter()
                .filter_map(|other| self.find(other))
                .collect();
        };
        let others = || {
            let held = class_keys(text).flat_map(|key| self.under(key));
            held.filter(|&held| held != asked)
        };
        // A tree with an unpacked accession of the prefix skips the name of a `pir` or `prf`
        // accession (SEQ/seq_id_tree.cpp:1438-1460): all handles are asked for one only where an id
        // of a name alone is held.
        let name_alone = |held: Handle| {
            self.id(held)
                .textseq()
                .is_some_and(|own| own.accession.is_none())
        };
        let by_name = matches!(**id, ParsedSeqId::Pir(_) | ParsedSeqId::Prf(_))
            && textseq_pack_prefix(text).is_some()
            && others().any(name_alone);
        let unpacked = by_name.then(|| {
            UnpackedAccessions::of(
                self.entries
                    .iter()
                    .flatten()
                    .filter_map(|entry| unpacked_accession(&entry.id)),
            )
        });
        let blockers = unpacked.as_ref().map_or(NameBlockers::Unknown, |held| {
            NameBlockers::Known(held, held.now())
        });
        let mut found: Vec<Handle> = others()
            .filter(|&held| weak_match_holds_with(id, self.id(held), blockers))
            .collect();
        found.sort_unstable();
        found.dedup();
        found
    }

    /// The handles that a Bioseq with the id `handle` is bound to, each held once for the caller:
    /// the set of `GetReverseMatchingHandles` in its order (SEQ/seq_id_tree.cpp:1300-1340,
    /// 1581-1628), then the id without name and release, also where the set has it
    /// (OM/scope_impl.cpp:3160-3198).
    pub(super) fn reverse_matching(&mut self, handle: Handle) -> Vec<Handle> {
        let id = self.id(handle).clone();
        let Some((text, accession)) = id
            .textseq()
            .and_then(|text| Some((text, text.accession.as_ref()?)))
        else {
            self.hold(handle);
            return vec![handle];
        };
        let plain = |version: Option<i32>| {
            let mut plain = (*id).clone();
            let own = plain.textseq_mut().expect("a Textseq-id");
            (own.version, own.name, own.release) = (version, None, None);
            plain
        };
        self.hold(handle);
        let mut found = vec![handle];
        for version in [text.version, None]
            .into_iter()
            .take(1 + usize::from(text.version.is_some()))
        {
            let plain = plain(version);
            // A packed handle exists as soon as its info does (SEQ/seq_id_tree.cpp:1593-1603).
            if packs(&plain) && self.infos.contains_key(&info_key(&plain)) {
                found.push(self.intern(&plain));
            }
        }
        let tree = self.rank(handle).tree;
        let unpacked: Vec<Handle> = class_keys(text)
            .flat_map(|key| self.under(key))
            .filter(|&held| {
                let entry = self.entry(held);
                let other = entry.id.textseq().expect("a class holds Textseq-ids");
                !entry.packed
                    && entry.rank.tree == tree
                    && other
                        .accession
                        .as_ref()
                        .is_some_and(|other| other.eq_ignore_ascii_case(accession))
                    && (other.version.is_none() || other.version == text.version)
            })
            .collect();
        for held in unpacked {
            self.hold(held);
            found.push(held);
        }
        let mut seen = Vec::new();
        found.retain(|&held| {
            let new = !seen.contains(&held);
            match new {
                true => seen.push(held),
                false => self.release(held),
            }
            new
        });
        found.sort_by_key(|&held| self.rank(held).order);
        if text.version.is_some() && (text.name.is_some() || text.release.is_some()) {
            found.push(self.intern(&plain(text.version)));
        }
        found
    }

    #[cfg(test)]
    pub(super) fn bytes(&self) -> usize {
        let text =
            |part: &Option<Vec<u8>>| part.as_ref().map_or(0, |part| part.capacity().max(16) + 8);
        let ids: usize = self
            .entries
            .iter()
            .flatten()
            .map(|entry| {
                24 + size_of::<ParsedSeqId>()
                    + entry.id.textseq().map_or(32, |own| {
                        text(&own.accession) + text(&own.name) + text(&own.release)
                    })
            })
            .sum();
        self.entries.capacity() * size_of::<Option<Entry>>()
            + ids
            + self.keys.len() * 24
            + self.infos.len() * 120
    }

    #[cfg(test)]
    pub(super) fn len(&self) -> usize {
        self.entries.len() - self.free.len()
    }
}
