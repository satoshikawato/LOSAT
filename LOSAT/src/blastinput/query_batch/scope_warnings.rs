//! NCBI's warnings of the synonyms that DUST, or a report that writes the title of a record without
//! one, asks its scope for and that are resolved to another Bioseq (`QueryScopes::bind_dusted`,
//! `QueryScopes::tell_reports`): one line a synonym,
//! `Warning: (1202.17) [blastn] CScope::GetSynonyms: Bioseq[<ids>]: id <id> is resolved to another
//! Bioseq[<ids>]`, each id as its handle's `AsString()` writes it. `wording::INTERNAL_NAMES` has
//! LOSAT's words for the method's name (`Seq-id synonyms: `).
//!
//! NCBI takes the handles that one id matches from a set (`CSeq_id_Handle::TMatches`), ordered by
//! the packed number, then by the address of the handle's info: an accession that packs comes
//! before the others, whose order is not determined. LOSAT writes those in the order in which the
//! run reads them (Owner-delegated, decision D18 of line RG-XT item pp-names-distinct-bioseq).
//!
//! A handle's text is its info's first Seq-id's but for what the handle keeps of its own
//! (`mask_handle::handle_seq_id`): a packed GenBank, EMBL or DDBJ id has the type of the first id
//! with its prefix, number of digits and version. The first is known among the ids of the batch
//! and those at hand of the batches before (`Infos`).
// NCBI reference (598d8ae6): c++/src/objmgr/scope_impl.cpp:3135-3205
// NCBI reference (598d8ae6): c++/src/objmgr/scope_info.cpp:2153-2163
// NCBI reference (598d8ae6): c++/include/objects/seq/seq_id_handle.hpp:149-158

use std::sync::Arc;

use rustc_hash::FxHashMap;

use crate::blastinput::fasta_reader::believed::BelievedIds;
use crate::blastinput::fasta_reader::FastaRecord;
use crate::seqid::mask_handle::{self, textseq_pack_prefix, AccessionForm};
use crate::seqid::scope_log::{FailedBind, ScopeLog, Synonyms, Taken};
use crate::seqid::ParsedSeqId;

/// Whether the synonyms are of one id of one Bioseq.
fn same_id(one: &FailedBind, other: &FailedBind) -> bool {
    (one.record, one.of) == (other.record, other.of)
}

/// The Seq-ids that made the infos of a run's handles (`mask_handle::mask_info_key`), by info: the
/// first that made each, and whether another of the run would have made it with another text.
#[derive(Default)]
struct Infos(FxHashMap<Vec<u8>, (ParsedSeqId, bool)>);

/// Whether the info of two Seq-ids of one info has the same text by either: the same type and
/// letter case of the prefix where it packs, else the same id.
fn alike(first: &ParsedSeqId, id: &ParsedSeqId) -> bool {
    match (first.textseq(), id.textseq()) {
        (Some(text), Some(own)) if mask_handle::textseq_packs(own) => {
            std::mem::discriminant(first) == std::mem::discriminant(id)
                && textseq_pack_prefix(text) == textseq_pack_prefix(own)
        }
        _ => first == id,
    }
}

impl Infos {
    fn note(&mut self, id: &ParsedSeqId) {
        if let Ok(Some(key)) = mask_handle::mask_info_key(id) {
            let (first, mixed) = self.0.entry(key).or_insert_with(|| (id.clone(), false));
            *mixed |= !alike(first, id);
        }
    }

    fn of(&self, id: &ParsedSeqId) -> Option<&(ParsedSeqId, bool)> {
        self.0.get(&mask_handle::mask_info_key(id).ok()??)
    }

    /// The Seq-id of the handle that `GetHandle` of `id` gives.
    fn shown(&self, id: &ParsedSeqId) -> ParsedSeqId {
        self.of(id).map_or_else(
            || id.clone(),
            |(first, _)| mask_handle::handle_seq_id(first, id),
        )
    }

    /// The Seq-id of the handle of `id` as a tree keeps it, with no letter case of `id`'s own.
    fn kept(&self, id: &ParsedSeqId) -> ParsedSeqId {
        let Some((first, _)) = self.of(id) else {
            return id.clone();
        };
        let mut cased = id.clone();
        let prefix = first.textseq().and_then(textseq_pack_prefix);
        let own = cased.textseq_mut().and_then(|text| text.accession.as_mut());
        match (prefix, own) {
            (Some(prefix), Some(own)) => {
                own[..prefix.len()].copy_from_slice(prefix);
                mask_handle::handle_seq_id(first, &cased)
            }
            _ => first.clone(),
        }
    }

    /// Whether every id of the run would have given the handle of `id` this text.
    fn one_text(&self, id: &ParsedSeqId) -> bool {
        (self.of(id)).is_none_or(|(first, mixed)| !mixed && alike(first, id))
    }
}

/// The records whose ids the warnings write.
pub(super) struct Texts<'r> {
    /// The batch's records, of which the first is `before` in the scope.
    pub(super) batch: &'r [FastaRecord],
    pub(super) before: usize,
    /// The log of the scope, which holds the ids of the records that share an accession with the
    /// batch's: the `-subject` records and those of the batches before.
    pub(super) log: &'r ScopeLog,
    /// The records of `log` before the batch's (`Texts::of_log`), made where a line asks them.
    pub(super) records: std::cell::OnceCell<Vec<(usize, Taken, &'r BelievedIds)>>,
    /// The ids of the records asked of the batches before (`DustAsks::earlier`).
    pub(super) read_earlier: &'r dyn Fn(&[usize]) -> Vec<Option<Arc<BelievedIds>>>,
    /// Whether the batch's are the first Seq-ids of the run: the first batch of a database search.
    pub(super) first_ids: bool,
}

/// Whether the handle packs, so that NCBI's set of handles orders it before the others.
fn packs(handle: &[u8]) -> bool {
    AccessionForm::of(handle).is_some_and(|form| form.packs())
}

/// Whether `handle` is the handle of the Seq-id `id`.
fn is_handle_of(id: &ParsedSeqId, handle: &[u8]) -> bool {
    crate::seqid::scope_log::form_of(id).is_some_and(|form| form == handle)
}

impl<'r> Texts<'r> {
    /// NCBI's lines, in LOSAT's words, of the failed binds `failed` in the program `program`, which
    /// are put in their order; `None` where the ids of a record are not at hand.
    pub(super) fn warnings(&self, failed: &mut [FailedBind], program: &str) -> Option<Vec<u8>> {
        let mut lines = Vec::new();
        if failed.is_empty() {
            return Some(lines);
        }
        let infos = self.infos(self.of_log().map(|(batch, _, ids)| (batch, ids)));
        let method = crate::wording::internal_names_text("CScope::GetSynonyms: ");
        for same in failed.chunk_by_mut(same_id) {
            same.sort_by_key(|bind| !packs(&bind.handle));
            for bind in same.iter() {
                lines.extend_from_slice(b"Warning: (1202.17) [");
                lines.extend_from_slice(program.to_ascii_lowercase().as_bytes());
                lines.extend_from_slice(b"] ");
                lines.extend_from_slice(method.as_bytes());
                lines.extend_from_slice(b"Bioseq[");
                push_ids(&infos, &self.ids_of(bind.record)?.ids, &mut lines);
                lines.extend_from_slice(b"]: id ");
                crate::seqid::label::fasta(&self.shown_id(&infos, bind)?, &mut lines);
                lines.extend_from_slice(b" is resolved to another Bioseq[");
                push_ids(&infos, &self.ids_of(bind.held)?.ids, &mut lines);
                lines.extend_from_slice(b"]\n");
            }
        }
        Some(lines)
    }

    /// Whether the lines of `failed` (`warnings`) are surely NCBI's, in their order and text: no
    /// two handles for one id that both pack or both do not, and no Seq-id whose text NCBI may take from
    /// another of the run. Reads every record of the batches before.
    pub(super) fn exact(&self, failed: &[FailedBind]) -> bool {
        if failed.is_empty() {
            return true;
        }
        let before: Vec<usize> = (0..self.before).collect();
        let before = match before.as_slice() {
            [] => Vec::new(),
            before => (self.read_earlier)(before),
        };
        let subjects = (self.of_log()).filter(|(_, taken, _)| matches!(taken, Taken::Record(_)));
        // Every order gives one text of an id that `sure` takes.
        let before = before.iter().flatten().map(|ids| (0, &**ids));
        let infos = self.infos(subjects.map(|(batch, _, ids)| (batch, ids)).chain(before));
        let sure = |id: &ParsedSeqId| {
            infos.one_text(id) && (self.first_ids || mask_handle::handle_fasta_is_own(id))
        };
        failed.chunk_by(same_id).all(|same| {
            // Two handles of one accession that pack have one number too (`gb|X.1|`, `gb|X|`).
            let packed = same.iter().filter(|bind| packs(&bind.handle)).count();
            packed < 2
                && same.len() - packed < 2
                && same.iter().all(|bind| {
                    [bind.record, bind.held].into_iter().all(|record| {
                        (self.ids_of(record)).is_some_and(|ids| ids.ids.iter().all(sure))
                    }) && self.shown_id(&infos, bind).is_some_and(|id| sure(&id))
                })
        })
    }

    /// The records of the log before the batch's (`ScopeLog::records`).
    fn of_log(&self) -> impl Iterator<Item = (usize, Taken, &'r BelievedIds)> + '_ {
        let records = self.records.get_or_init(|| self.log.records());
        records
            .iter()
            .copied()
            .filter(|&(_, taken, _)| match taken {
                Taken::Record(_) | Taken::Sequence(_) => true,
                Taken::Query(number) => number < self.before,
            })
    }

    /// The infos of the ids of the records `before` before the batch's, each with its batch, then of
    /// the batch's, each behind those that the synonyms of the batches before it took without their
    /// name.
    fn infos<'i>(&self, before: impl Iterator<Item = (usize, &'i BelievedIds)>) -> Infos {
        let mut infos = Infos::default();
        let nameless = self.log.nameless();
        let mut nameless = nameless.into_iter().peekable();
        let mut note_nameless = |infos: &mut Infos, batch: usize| {
            while let Some((_, record, at)) = nameless.next_if(|&(of, ..)| of < batch) {
                let id = self.id_at(record, at);
                if let Some(id) = id.and_then(|id| without_name(id, false)) {
                    infos.note(&id);
                }
            }
        };
        for (batch, ids) in before {
            note_nameless(&mut infos, batch);
            ids.ids.iter().for_each(|id| infos.note(id));
        }
        note_nameless(&mut infos, self.log.batch());
        self.log.strays().iter().for_each(|id| infos.note(id));
        for ids in self.batch.iter().filter_map(FastaRecord::believed) {
            ids.ids.iter().for_each(|id| infos.note(id));
        }
        note_nameless(&mut infos, usize::MAX);
        infos
    }

    /// The ids of the record `record` of the scope.
    fn ids_of(&self, record: Taken) -> Option<&BelievedIds> {
        match record {
            Taken::Query(number) if number >= self.before => {
                self.batch.get(number - self.before)?.believed()
            }
            _ => self.log.ids_of(record),
        }
    }

    /// The id at the place `at` of the ids of the record `record`.
    fn id_at(&self, record: Taken, at: usize) -> Option<&ParsedSeqId> {
        self.ids_of(record)?.ids.get(at)
    }

    /// The Seq-id that NCBI writes of the handle of `bind`: the asking id itself or without its
    /// name, as it spells it, else the id of the handle that the tree gave for it.
    fn shown_id(&self, infos: &Infos, bind: &FailedBind) -> Option<ParsedSeqId> {
        let (Synonyms::Nameless(at) | Synonyms::Matching(at)) = bind.of;
        let asks = self.id_at(bind.record, at)?;
        match bind.of {
            Synonyms::Nameless(_) => return Some(infos.shown(&without_name(asks, false)?)),
            Synonyms::Matching(_) if is_handle_of(asks, &bind.handle) => {
                return Some(infos.shown(asks));
            }
            Synonyms::Matching(_) => {}
        }
        let holds = |id: &&ParsedSeqId| is_handle_of(id, &bind.handle);
        let held = self.ids_of(bind.held)?;
        let of_held = held.ids.iter().find(holds);
        if let Some(id) = of_held.or_else(|| self.log.first_id_of(&bind.handle)) {
            return Some(infos.kept(id));
        }
        // An id that no record holds: a sequence's that a query was found for.
        if let Some(id) = self.log.stray(&bind.handle) {
            return Some(infos.kept(id));
        }
        // Else one of these without its name, or the accession alone.
        (held.ids.iter().chain(&self.ids_of(bind.record)?.ids))
            .flat_map(|id| [without_name(id, false), without_name(id, true)])
            .flatten()
            .find(|id| holds(&id))
            .map(|id| infos.kept(&id))
    }
}

/// `CBioseq_ScopeInfo::IdString` of a Bioseq with the ids `ids`.
fn push_ids(infos: &Infos, ids: &[ParsedSeqId], out: &mut Vec<u8>) {
    for (at, id) in ids.iter().enumerate() {
        if at > 0 {
            out.extend_from_slice(b" | ");
        }
        crate::seqid::label::fasta(&infos.shown(id), out);
    }
}

/// The Textseq-id `id` without its name and release, and without its version where `bare`.
fn without_name(id: &ParsedSeqId, bare: bool) -> Option<ParsedSeqId> {
    let mut nameless = id.clone();
    let text = nameless.textseq_mut()?;
    text.name = None;
    text.release = None;
    text.version = text.version.filter(|_| !bare);
    Some(nameless)
}
