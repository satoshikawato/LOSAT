//! NCBI's warnings of the synonyms that DUST asks its scope for and that are resolved to another
//! Bioseq (`QueryScopes::bind_dusted`): one line a synonym,
//! `Warning: (1202.17) [blastn] CScope::GetSynonyms: Bioseq[<ids>]: id <id> is resolved to another
//! Bioseq[<ids>]`, each id as its handle's `AsString()` writes it.
//!
//! NCBI takes the handles that one id matches from a set (`CSeq_id_Handle::TMatches`), ordered by
//! the packed number, then by the address of the handle's info: an accession that packs comes
//! before the others, whose order is not determined. LOSAT writes those in the order in which the
//! run reads them (Owner-delegated, decision D16 of line RG-XT item pp-names-distinct-bioseq).
// NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:3135-3205
// NCBI reference (598d8ae6): c++/src/objmgr/scope_info.cpp:2153-2163
// NCBI reference (598d8ae6): c++/include/objects/seq/seq_id_handle.hpp:149-158

use std::sync::Arc;

use crate::blastinput::fasta_reader::believed::BelievedIds;
use crate::blastinput::fasta_reader::FastaRecord;
use crate::seqid::mask_handle::{self, AccessionForm};
use crate::seqid::ParsedSeqId;

/// Which synonyms of a Bioseq's id a handle is of; the id by its place among the record's ids with
/// a handle form (`Peer::forms`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum Synonyms {
    /// The handles that the id reverse-matches.
    Matching(usize),
    /// The id without its name and release.
    Nameless(usize),
}

/// A synonym of the record `record` that the scope has resolved to the record `held` (their
/// numbers in the scope).
pub(super) struct FailedBind {
    pub(super) record: usize,
    pub(super) of: Synonyms,
    pub(super) handle: Vec<u8>,
    pub(super) held: usize,
}

/// The lines of the warnings, and whether they are surely NCBI's in their order and text.
pub(super) struct ScopeWarnings {
    pub(super) lines: Vec<u8>,
    pub(super) exact: bool,
}

/// The records whose ids the warnings write.
pub(super) struct Texts<'r> {
    /// The batch's records, of which the first is `before` in the scope.
    pub(super) batch: &'r [FastaRecord],
    pub(super) before: usize,
    /// The ids of a record of the batches before.
    pub(super) earlier: &'r dyn Fn(usize) -> Option<Arc<BelievedIds>>,
}

impl Texts<'_> {
    /// NCBI's lines of the failed binds `failed` in the program `program`; `None` where the ids of
    /// a record are not at hand.
    pub(super) fn warnings(
        &self,
        failed: &mut [FailedBind],
        program: &str,
    ) -> Option<ScopeWarnings> {
        let mut warnings = ScopeWarnings {
            lines: Vec::new(),
            exact: true,
        };
        let packs = |handle: &[u8]| AccessionForm::of(handle).is_some_and(|form| form.packs());
        for same in failed.chunk_by_mut(|a, b| (a.record, a.of) == (b.record, b.of)) {
            same.sort_by_key(|bind| !packs(&bind.handle));
            let unpacked = same.iter().filter(|bind| !packs(&bind.handle)).count();
            warnings.exact &= unpacked < 2;
            for bind in same.iter() {
                let asks = self.ids_of(bind.record)?;
                let id = self.id_of(bind, &asks)?;
                warnings.exact &= !packs(&bind.handle) || self.one_alternative(&id);
                let lines = &mut warnings.lines;
                lines.extend_from_slice(b"Warning: (1202.17) [");
                lines.extend_from_slice(program.to_ascii_lowercase().as_bytes());
                lines.extend_from_slice(b"] CScope::GetSynonyms: Bioseq[");
                push_ids(&asks.ids, lines);
                lines.extend_from_slice(b"]: id ");
                crate::seqid::label::fasta(&id, lines);
                lines.extend_from_slice(b" is resolved to another Bioseq[");
                push_ids(&self.ids_of(bind.held)?.ids, lines);
                lines.extend_from_slice(b"]\n");
            }
        }
        Some(warnings)
    }

    /// The ids of the record `record` of the scope.
    fn ids_of(&self, record: usize) -> Option<Arc<BelievedIds>> {
        match record.checked_sub(self.before) {
            Some(place) => self.batch.get(place)?.believed_shared(),
            None => (self.earlier)(record),
        }
    }

    /// The Seq-id of the handle of `bind`, a synonym of the record with the ids `asks`: the id of
    /// the record that it is resolved to or of the batch's first that holds it, else the asking
    /// id without its name.
    fn id_of(&self, bind: &FailedBind, asks: &BelievedIds) -> Option<ParsedSeqId> {
        let mut form = Vec::new();
        let mut holds = |id: &ParsedSeqId| {
            form.clear();
            crate::seqid::relation::query_handle_into(id, &mut form) && form == bind.handle
        };
        let held = self.ids_of(bind.held)?;
        if let Some(id) = held.ids.iter().find(|id| holds(id)) {
            return Some(id.clone());
        }
        let in_batch = self.batch.iter().filter_map(FastaRecord::believed);
        if let Some(id) = in_batch.flat_map(|ids| &ids.ids).find(|id| holds(id)) {
            return Some(id.clone());
        }
        (held.ids.iter().chain(&asks.ids)).find_map(|id| {
            let nameless = without_name(id)?;
            holds(&nameless).then_some(nameless)
        })
    }

    /// Whether every id of the run that shares the info of the packed handle of `id`
    /// (`mask_handle::mask_info_key`) has its alternative, which the handle's text takes from the
    /// first of them.
    fn one_alternative(&self, id: &ParsedSeqId) -> bool {
        let Ok(Some(info)) = mask_handle::mask_info_key(id) else {
            return true;
        };
        let other = |held: &ParsedSeqId| {
            std::mem::discriminant(held) != std::mem::discriminant(id)
                && mask_handle::mask_info_key(held).is_ok_and(|key| key.as_ref() == Some(&info))
        };
        let batch = self.batch.iter().filter_map(FastaRecord::believed);
        !batch.flat_map(|ids| &ids.ids).any(other)
            && !(0..self.before)
                .any(|record| (self.earlier)(record).is_some_and(|ids| ids.ids.iter().any(other)))
    }
}

/// `CBioseq_ScopeInfo::IdString` of a Bioseq with the ids `ids`.
fn push_ids(ids: &[ParsedSeqId], out: &mut Vec<u8>) {
    for (at, id) in ids.iter().enumerate() {
        if at > 0 {
            out.extend_from_slice(b" | ");
        }
        crate::seqid::label::fasta(id, out);
    }
}

/// The Textseq-id `id` without its name and release.
fn without_name(id: &ParsedSeqId) -> Option<ParsedSeqId> {
    let mut nameless = id.clone();
    let text = nameless.textseq_mut()?;
    text.name = None;
    text.release = None;
    Some(nameless)
}
