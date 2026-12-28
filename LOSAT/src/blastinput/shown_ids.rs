//! Whether LOSAT shows the ids of a run under `-parse_deflines` as NCBI does ([`ShownIds`]): the one
//! rule that refuses the finds which LOSAT writes since line RG-XT item qloc-ownid, in a run whose
//! other reports show an id otherwise. Every such find was refused before, so such a run is refused
//! as before.

use std::hash::BuildHasher;
use std::sync::{Mutex, MutexGuard, PoisonError};

use rustc_hash::{FxBuildHasher, FxHashMap};

use crate::blastinput::fasta_reader::believed::BelievedIds;
use crate::seqid::mask_handle::{packed_genbank_family, PackedGenbankFamily};
use crate::seqid::model::ParsedSeqId;
use crate::seqid::relation::{exact_handle_key, OwnKeys};

/// The ids of a run that LOSAT shows another way than NCBI, with a find or without:
/// - of a query that LOSAT reads as a repeat of an earlier one of its scope
///   (`query_batch::Meets::Repeat`), by an id of one accession and version (or number) in another
///   handle (`gb|X.1|` after `gb|X.1|NAMEA`), which NCBI's scope holds beside it, or with another
///   best id, which NCBI's messages show;
/// - of a handle that NCBI read before in another spelling, which the handle gives back
///   ([`handle_gives_back`]).
///
/// A run without a find writes them as before (line RG-XT item query-repeat-other-handle). Two kinds
/// of finds are refused beside them, where the second of the two comes, the find or the id:
/// - of a sequence found by its Seq-align id in a `-query_loc` search: at the find's check
///   (`report::query_bioseq::check`), at a later batch's reading
///   (`query_batch::QueryScopes::add_batch_records`) or at a later reported sequence;
/// - of a `-subject` record whose display id finds one query of a later batch than the run's first
///   (`query_batch::SubjectFinds::resolve`), or at a later batch's reading. Without a range the ids
///   are noted from the first such find on: an ordinary run keeps none.
#[derive(Debug, Default)]
pub(crate) struct ShownIds {
    noted: Mutex<Noted>,
    /// Whether NCBI makes reports of the run after it drops their query from its scope, which then
    /// finds the query's id among the database's ([`Self::with_dropped_queries`]).
    drops_queries: bool,
}

/// What the refusals of a run name ([`ShownIds`]), after the batch or the sequence that brings the
/// second of the two.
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
    /// By the scope's key of an id (`seqid::defline_set::scope_keys`), the first query of the scope
    /// with it.
    queries: FxHashMap<u64, FirstQuery>,
    /// The first id read of each handle that does not give back what it is asked by.
    first: FxHashMap<Spelled, ParsedSeqId>,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct FirstQuery {
    /// The key of the id's handle.
    handle: Option<u64>,
    /// The key of the query's best id as it is written.
    best: u64,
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

/// How a query record is read of which [`ShownIds::note_query`] notes the ids.
#[derive(Clone, Copy, Debug)]
pub(crate) struct ReadAs {
    /// Whether a report shows it: not a record that the range skips.
    pub(crate) searched: bool,
    /// Whether it repeats an earlier query of its scope.
    pub(crate) repeats: bool,
}

impl ShownIds {
    /// With `drops`: whether the run writes XML2 or JSON reports of queries that NCBI drops from
    /// its scope before (`report::blast_xml2::queries_dropped`).
    pub(crate) fn with_dropped_queries(self, drops: bool) -> Self {
        Self {
            drops_queries: drops,
            ..self
        }
    }

    /// Whether a find is written only of a query with the reported sequence's own handle, by which
    /// NCBI's scope finds the sequence for a query that it dropped.
    pub(crate) fn finds_own_handles_alone(&self) -> bool {
        self.drops_queries
    }

    fn noted(&self) -> MutexGuard<'_, Noted> {
        self.noted.lock().unwrap_or_else(PoisonError::into_inner)
    }

    /// Notes the ids of a query record that NCBI's reader adds to its scope. A repeat of a query
    /// that is not noted (one that the caller no longer holds) counts as shown another way.
    pub(crate) fn note_query(&self, query: &BelievedIds, read: ReadAs) {
        use std::collections::hash_map::Entry;
        let mut noted = self.noted();
        let best = FxBuildHasher.hash_one(&query.best);
        for id in &query.ids {
            noted.note_spelling(id);
            let Some(&key) = OwnKeys::of(id).keys().first() else {
                continue;
            };
            let query = FirstQuery {
                handle: exact_handle_key(id),
                best,
            };
            let misread = match noted.queries.entry(key) {
                Entry::Vacant(place) => {
                    place.insert(query);
                    read.repeats
                }
                Entry::Occupied(first) => *first.get() != query,
            };
            noted.misread |= read.searched && misread;
        }
    }

    /// Notes a repeat of a query whose ids the caller no longer holds.
    pub(crate) fn note_unread_repeat(&self) {
        self.noted().misread = true;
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

#[cfg(test)]
#[path = "shown_ids_tests.rs"]
mod tests;
