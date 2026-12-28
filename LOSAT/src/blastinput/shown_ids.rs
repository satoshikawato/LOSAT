//! Whether LOSAT shows the ids of a run under `-parse_deflines` as NCBI does ([`ShownIds`]): the one
//! rule that refuses a `-subject` record that several queries find, which LOSAT writes since line
//! RG-XT item X7-2g-R3, in a run whose reports show an id otherwise. Every such find was refused
//! before, so such a run is refused as before.

use std::cell::OnceCell;
use std::sync::{Mutex, MutexGuard, PoisonError};

use rustc_hash::{FxHashMap, FxHashSet};

use crate::blastinput::fasta_reader::believed::BelievedIds;
use crate::report::db_subject::{is_acc_ver, text_accession};
use crate::report::query_bioseq::{ButIn, OfSeveral, QueryRecordRef};
use crate::seqid::mask_handle::{
    general_info_id, handle_fasta_is_own, info_spelling, packed_genbank_family, PackedGenbankFamily,
};
use crate::seqid::model::ParsedSeqId;
use crate::seqid::relation::{exact_handle_key, AddedHandles, OwnKeys, QueryFinds};

/// What a run whose `-subject` records are found as queries (`query_batch::SubjectFinds`) reads of
/// its ids: the records' first, as NCBI's readers do, then the queries', each once and in the order
/// read, whatever the number of batches. LOSAT shows an id another way than NCBI
/// ([`OfSeveral::Refused`]):
/// - of a query with an id of an earlier one by the scopes' keys (`defline_set::scope_keys`: the
///   accession and version) but not by its handle (`gb|X.1|` and `tpe|X.1|`, or two names): the
///   scopes read it as a repeat of that query (`query_batch::Meets::Repeat`) and show the earlier
///   one's id for it, where NCBI's holds both;
/// - of a record or a query with an id that its handle gives back in another spelling, the one that
///   NCBI read first ([`Noted::shows_otherwise`]): the type of a packed GenBank, EMBL or DDBJ
///   accession is that of the first id of its prefix, number of digits and version (`gb|Y.1|` for
///   `emb|Y.1|` after `gb|X.1|`), the letters of a name or a patent those of the first (`NAMEA` for
///   `namea`), and so those of a general id past its first 64, whatever its number.
///
/// A query that repeats an earlier one's handle is shown by that one's id, so its own spelling
/// shows only in the formats of [`ButIn`] ([`OfSeveral::FirstAddedBut`]).
///
/// Kept with the scopes of the run's queries (`query_batch::QueryScopes::read_items`). A caller that
/// holds the queries reads the ids from the first batch at which a report can write one of several
/// queries: none in a run of which one query, that no later one repeats, finds each record. One that
/// lets a batch's queries go reads them from the first batch that finds a record. A query then
/// costs the test of its ids alone ([`Noted::shows_otherwise`]): the scope's index told at the add which
/// query repeats an earlier one ([`ShownIds::repeats`]), and tells which queries have the key of a record
/// (`QueryFinds::later_holders`), so no key is made again; the queries that a find of several asks for are
/// read only there ([`ShownIds::first_added`]).
#[derive(Debug, Default)]
pub(crate) struct ShownIds {
    /// The queries that repeat an earlier one's ids, ascending, each with that one, by the scope's
    /// numbers.
    repeats: Vec<(usize, usize)>,
    /// The earlier queries of `repeats`.
    repeated: FxHashSet<usize>,
    noted: Mutex<Noted>,
}

#[derive(Debug, Default)]
struct Noted {
    /// Whether the `-subject` records are noted, and the scope's number below which the queries are,
    /// with how many of `ShownIds::repeats`.
    records: bool,
    read: usize,
    repeats: usize,
    // NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_tree.cpp:936-966, 1161-1185
    /// The type (`ParsedSeqId::alternative`) first read of the packed GenBank, EMBL and DDBJ
    /// accessions of one prefix, digit count and version, which keep one.
    types: FxHashMap<PackedGenbankFamily, u8>,
    /// By its key, of the info of another handle that does not give back all of an id (a general id's
    /// for every number, `mask_handle::general_info_id`), what it keeps of the first id read
    /// (`mask_handle::info_spelling`).
    first: FxHashMap<u64, u64>,
    /// From which number of queries read on (0: of a record's id) an id shows another way: in every
    /// report, and in the formats of [`ButIn`].
    misread: Option<usize>,
    aligns: Option<usize>,
    sam: Option<usize>,
    several: Several,
}

/// What the finds of several queries read ([`ShownIds::first_added`]), nothing before the first.
#[derive(Debug, Default)]
struct Several {
    /// By a key that several queries have, those past the first one that repeat no earlier query
    /// ([`ShownIds::repeats`]), of the first `later` of the index's (`QueryFinds::later_holders`).
    holders: FxHashMap<u64, Vec<usize>>,
    later: usize,
    /// The ids of the queries asked for, which a later batch asks where the caller no longer holds
    /// the query (BLASTX's).
    ids: FxHashMap<usize, Box<[ParsedSeqId]>>,
    /// By the record's subject index and whether by its Seq-align id.
    taken: FxHashMap<(u32, bool), Taken>,
}

/// Of the queries that an id of a `-subject` record finds, the one that NCBI's scope takes.
#[derive(Debug, Default)]
struct Taken {
    /// The queries that hold a key of the id, ascending, and whether the caller no longer held one.
    held: Vec<usize>,
    gone: bool,
    /// Their handles, each added once, where the keys tell no query (`QueryFinds::first_added`).
    handles: OnceCell<AddedHandles>,
    /// The query taken of `held`, which stays while they do.
    query: Option<usize>,
}

impl Noted {
    // NCBI reference (598d8ae6): c++/include/objects/seq/seq_id_handle.hpp:300-313
    /// Notes the id `id` as NCBI read it; whether NCBI shows it otherwise than it is written, as the
    /// first id read of its handle's info gives it back.
    fn shows_otherwise(&mut self, id: &ParsedSeqId) -> bool {
        if let Some(family) = packed_genbank_family(id) {
            let read = id.alternative();
            return *self.types.entry(family).or_insert(read) != read;
        }
        if handle_fasta_is_own(id) {
            return false;
        }
        let info = general_info_id(id);
        match info_spelling(&info).zip(exact_handle_key(&info)) {
            Some((spelling, handle)) => *self.first.entry(handle).or_insert(spelling) != spelling,
            None => false,
        }
    }

    /// Notes the ids `query` of the query `item`; `first`: of one that repeats an earlier query's ids,
    /// that query's (`None`: the caller no longer holds them).
    fn note_query(
        &mut self,
        item: usize,
        query: &BelievedIds,
        first: Option<Option<&BelievedIds>>,
    ) {
        let (mut otherwise, mut best_otherwise) = (false, false);
        for id in &query.ids {
            if self.shows_otherwise(id) {
                otherwise = true;
                best_otherwise |= *id == query.best;
            }
        }
        let read = item + 1;
        match first {
            None => since(&mut self.misread, read, otherwise),
            Some(first) => {
                since(&mut self.aligns, read, otherwise);
                let same = first.is_some_and(|first| same_handles(query, first));
                since(&mut self.misread, read, !same);
                let named =
                    first.is_some_and(|first| sam_names_alike(query, first, best_otherwise));
                since(&mut self.sam, read, !named);
            }
        }
    }

    /// What the records and the first `end` queries tell of a find of several queries.
    fn several(&self, end: usize) -> OfSeveral {
        let by = |from: Option<usize>| from.is_some_and(|from| from <= end);
        let but = ButIn {
            aligns: by(self.aligns),
            sam: by(self.sam),
        };
        match by(self.misread) {
            true => OfSeveral::Refused,
            false if but == ButIn::default() => OfSeveral::FirstAdded,
            false => OfSeveral::FirstAddedBut(but),
        }
    }
}

/// Notes in `from` the number `read` of queries read, where `holds` and none is noted yet.
fn since(from: &mut Option<usize>, read: usize, holds: bool) {
    if holds {
        from.get_or_insert(read);
    }
}

/// Whether each id of the query `query`, which repeats the ids of the query `first`, has the handle
/// of the id of `first` that it repeats: of the one with its scope key.
#[cold]
fn same_handles(query: &BelievedIds, first: &BelievedIds) -> bool {
    query.ids.iter().all(|id| {
        let own = OwnKeys::of(id);
        let repeated = (first.ids.iter()).find(|first| OwnKeys::of(first).keys() == own.keys());
        exact_handle_key(id)
            .is_some_and(|handle| repeated.and_then(exact_handle_key) == Some(handle))
    })
}

// NCBI reference (598d8ae6): c++/src/objtools/format/sam_formatter.cpp:122-142
/// Whether LOSAT names the query `query`, which repeats the ids of the query `first`, in SAM as NCBI
/// does, which names it by the id of its Seq-loc (`report::sam::fasta_sam_id`): an accession with its
/// version as it is, for another id the accession of the Bioseq that the scope finds for it, in NCBI
/// the repeated query's (`X.1` for `gi|5|` after `gi|5|gb|X.1|`), else the id as its handle gives it
/// back (`best_otherwise`: otherwise than written).
#[cold]
fn sam_names_alike(query: &BelievedIds, first: &BelievedIds, best_otherwise: bool) -> bool {
    if is_acc_ver(&query.best) {
        return true;
    }
    let name = text_name(query);
    name == text_name(first) && (name.is_some() || !best_otherwise)
}

/// The name in SAM (`report::seqid::SeqId::sam_name`) of the text Seq-id that names a query of the ids
/// `query` whose best id is no accession with a version (`text_accession`); `None` where it has none.
fn text_name(query: &BelievedIds) -> Option<Vec<u8>> {
    let id = text_accession(&query.ids)?;
    let mut name = Vec::new();
    crate::report::seqid::SeqId::Db(id).sam_name(&mut name);
    Some(name)
}

impl ShownIds {
    fn noted(&self) -> MutexGuard<'_, Noted> {
        self.noted.lock().unwrap_or_else(PoisonError::into_inner)
    }

    /// The notes of the queries `queries` before any is read: those that repeat an earlier one, as
    /// the scope tells them at its add (`query_batch::Meets::Repeat`).
    #[cfg(test)]
    pub(crate) fn of_queries(queries: &[impl std::borrow::Borrow<BelievedIds>]) -> Self {
        let key = |id: &ParsedSeqId| OwnKeys::of(id).keys().first().copied();
        let mut shown = Self::default();
        for (item, query) in queries.iter().enumerate() {
            let repeated = |first: &BelievedIds| {
                let holds = |id| first.ids.iter().any(|first| key(first) == key(id));
                query.borrow().ids.iter().all(holds)
            };
            let first = (queries[..item].iter()).position(|first| repeated(first.borrow()));
            if let Some(first) = first {
                shown.add_repeat(item, first);
            }
        }
        shown
    }

    /// Notes that the query `item` that the scope adds repeats the ids of the query `first`.
    pub(crate) fn add_repeat(&mut self, item: usize, first: usize) {
        self.repeats.push((item, first));
        self.repeated.insert(first);
    }

    /// Whether the reports can write one of several queries for a record of which the scope finds the
    /// query `item` alone: they show a query that repeats its ids with them.
    pub(crate) fn repeats(&self, item: usize) -> bool {
        !self.repeated.is_empty() && self.repeated.contains(&item)
    }

    /// Whether the ids are read ([`Self::read_to`]).
    #[cfg(test)]
    pub(crate) fn is_read(&self) -> bool {
        self.noted().records
    }

    /// Reads on to the query of the scope's number `end`: the queries added since the last call,
    /// each by its record's own ids (`record`), after the ids `records` of the `-subject` records,
    /// which the first call reads. What those ids tell of a find of several queries. A query that the
    /// caller no longer holds, where the first call comes after its batch, may show any id otherwise.
    pub(crate) fn read_to<'s, 'r>(
        &self,
        end: usize,
        records: impl Iterator<Item = &'s ParsedSeqId>,
        record: &dyn Fn(usize) -> Option<QueryRecordRef<'r>>,
    ) -> OfSeveral {
        let mut noted = self.noted();
        let noted = &mut *noted;
        if !std::mem::replace(&mut noted.records, true) {
            for id in records {
                let otherwise = noted.shows_otherwise(id);
                since(&mut noted.misread, 0, otherwise);
            }
        }
        for item in noted.read..end {
            let first = (self.repeats.get(noted.repeats))
                .filter(|&&(repeat, _)| repeat == item)
                .map(|&(_, first)| first);
            noted.repeats += usize::from(first.is_some());
            let Some(query) = record(item) else {
                since(&mut noted.misread, item + 1, true);
                continue;
            };
            if let Some(query) = query.believed {
                let first = first.map(|first| record(first).and_then(|first| first.believed));
                noted.note_query(item, query, first);
            }
        }
        noted.read = noted.read.max(end);
        noted.several(end)
    }

    /// The query, by its number in the scope `queries` of the queries read, below `end`, that
    /// NCBI's scope takes of those that the id `id` of the `-subject` record `subject` finds, its
    /// Seq-align id where `own`, by the keys `keys` (`QueryFinds::first_added`; `record` as
    /// [`Self::read_to`]'s). The keys tell the queries that the id can find, so no other is read;
    /// `None` also where the caller no longer holds one of them. Nor is a query that repeats an
    /// earlier one: where [`Self::read_to`] does not refuse, it holds no handle that the earlier one
    /// does not, and the first added is taken.
    pub(crate) fn first_added<'r>(
        &self,
        queries: QueryFinds<'_>,
        (subject, own): (u32, bool),
        (id, keys): (&ParsedSeqId, [&[u64]; 2]),
        end: usize,
        record: &dyn Fn(usize) -> Option<QueryRecordRef<'r>>,
    ) -> Option<usize> {
        let mut noted = self.noted();
        let Several {
            holders,
            later: read,
            ids,
            taken,
        } = &mut noted.several;
        let keys = || keys.into_iter().flatten();
        let later = queries.later_holders();
        while let Some(&(key, item)) = later.get(*read).filter(|&&(_, item)| item < end) {
            *read += 1;
            if self
                .repeats
                .binary_search_by_key(&item, |&(item, _)| item)
                .is_err()
            {
                holders.entry(key).or_default().push(item);
            }
        }
        let mut held: Vec<usize> = keys()
            .filter_map(|&key| queries.first_holder(key))
            .chain(keys().filter_map(|key| holders.get(key)).flatten().copied())
            .filter(|&item| item < end)
            .collect();
        held.sort_unstable();
        held.dedup();
        let taken = taken.entry((subject, own)).or_default();
        if !held.starts_with(&taken.held) {
            *taken = Taken::default();
        }
        let new = &held[taken.held.len()..];
        if new.is_empty() && !held.is_empty() {
            return taken.query;
        }
        taken.gone |= !new.iter().all(|item| {
            ids.contains_key(item)
                || record(*item)
                    .and_then(|query| query.believed)
                    .map(|query| ids.insert(*item, query.ids.to_vec().into()))
                    .is_some()
        });
        let ids_of = &|item: usize| ids.get(&item).into_iter().flat_map(|ids| ids.iter());
        let added = |items: &[usize]| {
            let ids = |item| ids_of(item).map(move |id| (item, id));
            items.iter().copied().flat_map(ids).collect::<Vec<_>>()
        };
        if let Some(handles) = taken.handles.get_mut() {
            handles.extend(added(new), ids_of);
        }
        taken.query = match taken.gone {
            true => None,
            false => {
                let sought = (&OwnKeys::of(id), id);
                queries.first_added(sought, &taken.handles, || added(&held), ids_of)
            }
        };
        taken.held = held;
        taken.query
    }
}

#[cfg(test)]
#[path = "shown_ids_tests.rs"]
mod tests;
