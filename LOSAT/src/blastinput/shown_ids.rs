//! Whether LOSAT shows the ids of a run under `-parse_deflines` as NCBI does ([`ShownIds`]): the one
//! rule that refuses a `-subject` record that several queries find, which LOSAT writes since line
//! RG-XT item X7-2g-R3, in a run whose reports show an id otherwise. Every such find was refused
//! before, so such a run is refused as before.

use std::hash::{DefaultHasher, Hasher};
use std::sync::{Mutex, MutexGuard, PoisonError};

use rustc_hash::{FxHashMap, FxHashSet};

use crate::blastinput::fasta_reader::believed::BelievedIds;
use crate::report::db_subject::{is_acc_ver, text_accession};
use crate::report::query_bioseq::{ButIn, OfSeveral, QueryRecordRef};
use crate::seqid::mask_handle::{
    general_info_id, handle_fasta_is_own, info_spelling, packed_genbank_family, PackedGenbankFamily,
};
use crate::seqid::model::ParsedSeqId;
use crate::seqid::relation::{
    exact_handle_key, key_holds_other_handles, kind_keys, KeptHandles, OwnKeys, QueryFinds,
    ReportedKeys,
};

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
/// Kept with the scopes of the run's queries (`query_batch::QueryScopes::read_items`), empty and
/// without an allocation in a run without such a record.
#[derive(Debug, Default)]
pub(crate) struct ShownIds {
    noted: Mutex<Noted>,
}

#[derive(Debug, Default)]
struct Noted {
    /// Whether the `-subject` records are noted, and the scope's number below which the queries are.
    records: bool,
    read: usize,
    /// Whether a query read repeats an id of an earlier one ([`ShownIds::repeats`]).
    repeats: bool,
    /// By the scope's key of an id (`seqid::defline_set::scope_keys`), of the first query with it.
    queries: FxHashMap<u64, FirstQuery>,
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
    /// The queries' handles, for the find of several ([`ShownIds::first_added`]).
    handles: KeptHandles,
    /// The keys by which the scope looks a `-subject` record up (`ReportedKeys`), and by their
    /// numbers the ids of the queries with one of them, which a later batch asks where the caller no
    /// longer holds the query (BLASTX's).
    sought: FxHashSet<u64>,
    found: FxHashMap<usize, Box<[ParsedSeqId]>>,
}

/// The first query with an id, as a later one that repeats it is compared with it: by 64-bit hashes,
/// as the run does not keep the ids of every query.
#[derive(Clone, Copy, Debug)]
struct FirstQuery {
    /// The id's handle: its scope key where that holds no other handle's ids
    /// (`key_holds_other_handles`), else `exact_handle_key`; 0 for an id without one.
    handle: u64,
    /// The name of the query's text Seq-id in SAM ([`text_name`]).
    text: u64,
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

    /// Notes the ids `query` of the query read last, its own; whether an id of a record finds it.
    fn note_query(&mut self, query: &BelievedIds) -> bool {
        let mut sought = false;
        let text = text_name(query);
        let (mut repeated, mut best_otherwise) = (None, false);
        for id in &query.ids {
            let otherwise = self.shows_otherwise(id);
            best_otherwise |= otherwise && *id == query.best;
            // An id has one key at most.
            let key = OwnKeys::of(id).keys().first().copied();
            let handle = match key {
                Some(key) if !key_holds_other_handles(id) => key,
                _ => exact_handle_key(id).unwrap_or(0),
            };
            sought = sought
                || key.is_some_and(|key| self.sought.contains(&key))
                || holds_kind_key(id, &self.sought);
            let Some(first) = key.and_then(|key| self.queries.get(&key).copied()) else {
                since(&mut self.misread, self.read, otherwise);
                if let Some(key) = key {
                    self.queries.insert(key, FirstQuery { handle, text });
                }
                continue;
            };
            self.repeats = true;
            let other_handle = handle == 0 || first.handle != handle;
            since(&mut self.misread, self.read, other_handle);
            since(&mut self.aligns, self.read, otherwise);
            repeated = Some(first.text);
        }
        // NCBI reference (598d8ae6): c++/src/objtools/format/sam_formatter.cpp:122-142
        // SAM names a query by the id of its Seq-loc (`report::sam::fasta_sam_id`): an accession
        // with its version as it is, for another id the accession of the Bioseq that the scope
        // finds for it, in NCBI the repeated query's (`X.1` for `gi|5|` after `gi|5|gb|X.1|`), else
        // the id as its handle gives it back.
        let otherwise = repeated.is_some_and(|first| {
            !is_acc_ver(&query.best) && (first != text || (text == 0 && best_otherwise))
        });
        since(&mut self.sam, self.read, otherwise);
        sought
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

/// Whether one of `sought` is a key by which an id that `id` does not equal finds it weakly.
fn holds_kind_key(id: &ParsedSeqId, sought: &FxHashSet<u64>) -> bool {
    let mut keys = Vec::new();
    kind_keys(id, &mut keys);
    keys.iter().any(|key| sought.contains(key))
}

/// The name in SAM (`report::seqid::SeqId::sam_name`) of the text Seq-id that names a query of the ids
/// `query` whose best id is no accession with a version (`text_accession`), as its hash; 0 where it
/// has none.
fn text_name(query: &BelievedIds) -> u64 {
    let Some(id) = text_accession(&query.ids) else {
        return 0;
    };
    let mut name = Vec::new();
    crate::report::seqid::SeqId::Db(id).sam_name(&mut name);
    let mut hasher = DefaultHasher::new();
    hasher.write(&name);
    hasher.finish() | 1
}

impl ShownIds {
    fn noted(&self) -> MutexGuard<'_, Noted> {
        self.noted.lock().unwrap_or_else(PoisonError::into_inner)
    }

    /// Reads on to the query of the scope's number `end`: the queries added since the last call,
    /// each by its record's own ids (`record`), after the `-subject` records `records` (the ids of
    /// each, and the keys by which the scope looks it up), which the first call reads. What those ids
    /// tell of a find of several queries.
    pub(crate) fn read_to<'s, 'r>(
        &self,
        end: usize,
        records: impl Iterator<Item = (&'s [ParsedSeqId], &'s ReportedKeys)>,
        record: &dyn Fn(usize) -> Option<QueryRecordRef<'r>>,
    ) -> OfSeveral {
        let mut noted = self.noted();
        let noted = &mut *noted;
        if !std::mem::replace(&mut noted.records, true) {
            for (ids, keys) in records {
                for id in ids {
                    let otherwise = noted.shows_otherwise(id);
                    since(&mut noted.misread, 0, otherwise);
                }
                for keys in [&keys.own, &keys.weak, &keys.display, &keys.display_weak] {
                    noted.sought.extend(keys);
                }
            }
        }
        for item in noted.read..end {
            noted.read = item + 1;
            if let Some(query) = record(item).and_then(|record| record.believed) {
                if noted.note_query(query) {
                    noted.found.insert(item, query.ids.to_vec().into());
                }
            }
        }
        noted.several(end)
    }

    /// Whether a query read so far has an id of an earlier one by the scopes' keys: the reports show
    /// it with that one's ids, so their check can find several queries for a record of which the
    /// scope finds one.
    pub(crate) fn repeats(&self) -> bool {
        self.noted().repeats
    }

    /// The query, by its number in the scope `queries` of the queries read, below `end`, that
    /// NCBI's scope takes of the several that the id `id` of a `-subject` record finds
    /// (`QueryFinds::first_added`; `record` as [`Self::read_to`]'s).
    pub(crate) fn first_added<'r>(
        &self,
        queries: QueryFinds<'_>,
        id: &ParsedSeqId,
        end: usize,
        record: &dyn Fn(usize) -> Option<QueryRecordRef<'r>>,
    ) -> Option<usize> {
        let mut noted = self.noted();
        let Noted { handles, found, .. } = &mut *noted;
        let ids_of = |item: usize| {
            let kept = found.get(&item).map(|ids| &ids[..]);
            kept.or_else(|| Some(&record(item)?.believed?.ids[..]))
                .into_iter()
                .flatten()
        };
        handles.first_added(queries, id, end, ids_of)
    }
}

#[cfg(test)]
#[path = "shown_ids_tests.rs"]
mod tests;
