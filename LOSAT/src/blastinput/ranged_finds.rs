//! LOSAT's one rule on the finds of a `-query_loc` search under `-parse_deflines` (line RG-XT item
//! qloc-ownid): a reported sequence that NCBI's scope finds as a query, by its Seq-align id, is
//! written only in a run whose ids LOSAT shows as NCBI does ([`RangedFinds`]). Every such find was
//! refused before the item, so a run that this rule refuses is refused as before.

use std::sync::{Mutex, MutexGuard, PoisonError};

use rustc_hash::FxHashMap;

use crate::seqid::mask_handle::{packed_genbank_family, PackedGenbankFamily};
use crate::seqid::model::ParsedSeqId;
use crate::seqid::relation::{exact_handle_key, other_handles_share_key, OwnKeys};

/// What a run with a `-query_loc` range read of its ids, for the refusal of its finds. Two kinds of
/// ids show another way in NCBI's reports than in LOSAT's, in any report of the run, with a find or
/// without:
/// - two queries of one scope with one accession and version (or number) in two handles
///   (`gb|X.1|NAMEA` and `gb|X.1|`): NCBI's scope holds both, LOSAT reads the second as a repeat of
///   the first (`query_batch::Meets::Repeat`) and searches and shows the first for it;
/// - an id of a handle that NCBI read before in another spelling, which the handle gives back in
///   that one ([`handle_gives_back`]).
///
/// A run without a find writes them as without `-query_loc` (line RG-XT item
/// query-repeat-other-handle); one with a find is refused where the second of the two comes, the
/// find or the id: at the find's check (`report::query_bioseq::check`), at a later batch's reading
/// (`query_batch::QueryScopes::add_batch_records`) or at a later reported sequence.
#[derive(Debug, Default)]
pub(crate) struct RangedFinds(Mutex<Noted>);

/// What the refusals of a run name ([`RangedFinds`]), after the batch or the sequence that brings
/// the second of the two.
pub(crate) const REFUSED: &str =
    "comes in a run that reports a sequence found as a query and that has ids which NCBI BLAST+ \
     shows in the type, name or record that it read first";

#[derive(Debug, Default)]
struct Noted {
    /// Whether a report wrote a find.
    found: bool,
    /// Whether an id shows another way in NCBI's reports.
    misread: bool,
    /// Whether the `-subject` records are noted.
    records: bool,
    /// By the scope's key of an id that other handles share (`seqid::defline_set::scope_keys`),
    /// the handle of the first query of the scope with it.
    queries: FxHashMap<u64, Option<u64>>,
    /// The first id read of each handle that does not give back what it is asked by.
    first: FxHashMap<Spelled, ParsedSeqId>,
}

/// What NCBI's handles keep one spelling for.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
enum Spelled {
    /// The packed GenBank, EMBL and DDBJ accessions of one prefix, digit count and version, which
    /// keep one type.
    // NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_tree.cpp:936-966, 1161-1185
    Family(PackedGenbankFamily),
    /// Another handle, by its key.
    Handle(u64),
}

impl Spelled {
    /// `None` for an id that its handle gives back as it is written.
    fn of(id: &ParsedSeqId) -> Option<Self> {
        if let Some(family) = packed_genbank_family(id) {
            return Some(Spelled::Family(family));
        }
        let named = id.textseq().is_some_and(|text| text.name.is_some());
        let keeps = named || matches!(id, ParsedSeqId::Patent(_));
        keeps.then(|| exact_handle_key(id).map(Spelled::Handle))?
    }
}

impl Noted {
    /// Notes the id `id` as NCBI read it.
    fn note_spelling(&mut self, id: &ParsedSeqId) {
        use std::collections::hash_map::Entry;
        let Some(spelled) = Spelled::of(id) else {
            return;
        };
        match self.first.entry(spelled) {
            Entry::Vacant(place) => {
                place.insert(id.clone());
            }
            Entry::Occupied(first) => self.misread |= !handle_gives_back(id, first.get()),
        }
    }

    fn refused(&self) -> bool {
        self.found && self.misread
    }
}

impl RangedFinds {
    fn noted(&self) -> MutexGuard<'_, Noted> {
        self.0.lock().unwrap_or_else(PoisonError::into_inner)
    }

    /// Notes the ids `ids` of a query record that NCBI's reader adds to its scope; `searched`:
    /// whether the range leaves it a searched interval (a repeat that it skips is shown nowhere).
    pub(crate) fn note_query(&self, ids: &[ParsedSeqId], searched: bool) {
        let mut noted = self.noted();
        for id in ids {
            noted.note_spelling(id);
            if !other_handles_share_key(id) {
                continue;
            }
            let Some(&key) = OwnKeys::of(id).keys().first() else {
                continue;
            };
            let handle = exact_handle_key(id);
            let first = *noted.queries.entry(key).or_insert(handle);
            noted.misread |= searched && (handle.is_none() || first != handle);
        }
    }

    /// The scope of the queries noted ends (`query_batch::QueryScopeSpan::Batch`).
    pub(crate) fn end_scope(&self) {
        self.noted().queries.clear();
    }

    /// Whether the caller gives the ids of the run's `-subject` records now ([`Self::note_record`]):
    /// once a run.
    pub(crate) fn takes_records(&self) -> bool {
        !std::mem::replace(&mut self.noted().records, true)
    }

    /// Notes the ids `ids` of a `-subject` record.
    pub(crate) fn note_record(&self, ids: &[ParsedSeqId]) {
        let mut noted = self.noted();
        ids.iter().for_each(|id| noted.note_spelling(id));
    }

    /// Notes the ids `ids` of a database sequence that a report shows; whether the run is refused
    /// there.
    pub(crate) fn refuses_sequence<'i>(&self, ids: impl Iterator<Item = &'i ParsedSeqId>) -> bool {
        let mut noted = self.noted();
        ids.for_each(|id| noted.note_spelling(id));
        noted.refused()
    }

    /// Notes that a report writes a find; whether the run is refused there.
    pub(crate) fn refuses_find(&self) -> bool {
        let mut noted = self.noted();
        noted.found = true;
        noted.refused()
    }

    /// Whether the run is refused at a batch whose queries are noted.
    pub(crate) fn refuses_batch(&self) -> bool {
        self.noted().refused()
    }
}

// NCBI reference (598d8ae6): c++/include/objects/seq/seq_id_handle.hpp:161-170, 193-200, 300-312
// (`m_Variant`, the letter case, which `operator==` does not compare and `GetSeqId` gives back)
/// Whether NCBI shows the id `id` with its own letters where its scope first read the id `first` of
/// the same handle: the handle gives back the letter case of an accession, a local or general id
/// and a PDB id, not the type (`gb`, `emb`, `dbj`) nor the case of a name or a patent's country
/// (NCBI BLAST+ 2.17.0, 2026-12-28).
fn handle_gives_back(id: &ParsedSeqId, first: &ParsedSeqId) -> bool {
    match (id.textseq(), first.textseq()) {
        (Some(text), Some(other)) => {
            id.alternative() == first.alternative()
                && text.name == other.name
                && text.release == other.release
        }
        _ => {
            let cased = matches!(
                id,
                ParsedSeqId::Local(_) | ParsedSeqId::General(_) | ParsedSeqId::Pdb(_)
            );
            cased || id == first
        }
    }
}
