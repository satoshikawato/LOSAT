//! Whether LOSAT shows the ids of a run under `-parse_deflines` as NCBI does ([`ShownIds`]): the one
//! rule that refuses a `-subject` record that several queries find, which LOSAT writes since line
//! RG-XT item X7-2g-R3, in a run whose reports show an id otherwise. Every such find was refused
//! before, so such a run is refused as before.

use std::sync::{Mutex, MutexGuard, PoisonError};

use rustc_hash::FxHashMap;

use crate::blastinput::fasta_reader::believed::BelievedIds;
use crate::report::db_subject::{is_acc_ver, text_accession};
use crate::report::query_bioseq::{ButIn, OfSeveral, QueryRecordRef, SeveralWritten};
use crate::seqid::mask_handle::{
    handle_fasta_is_own, handle_seq_id, packed_genbank_family, PackedGenbankFamily,
};
use crate::seqid::model::ParsedSeqId;
use crate::seqid::relation::{exact_handle_key, KeptHandles, OwnKeys, QueryFinds};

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
///   `namea`).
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
    /// By the scope's key of an id (`seqid::defline_set::scope_keys`), of the first query with it.
    queries: FxHashMap<u64, FirstQuery>,
    // NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_tree.cpp:936-966, 1161-1185
    /// The type (`ParsedSeqId::alternative`) first read of the packed GenBank, EMBL and DDBJ
    /// accessions of one prefix, digit count and version, which keep one.
    types: FxHashMap<PackedGenbankFamily, u8>,
    /// By its key, the first id read of another handle that does not give back what it is asked by.
    first: FxHashMap<u64, ParsedSeqId>,
    /// From which number of queries read on (0: of a record's id) an id shows another way: in every
    /// report, and in the formats of [`ButIn`].
    misread: Option<usize>,
    aligns: Option<usize>,
    sam: Option<usize>,
    /// The queries' handles, for the find of several ([`ShownIds::first_added`]).
    handles: KeptHandles,
    /// What the reports of the batches so far wrote of such finds.
    written: SeveralWritten,
}

/// The first query with an id, as a later one that repeats it is compared with it.
#[derive(Debug)]
struct FirstQuery {
    /// The id's handle (`exact_handle_key`).
    handle: Option<u64>,
    /// The name of the query's text Seq-id in SAM (`text_accession`), if it has one.
    text: Option<Box<[u8]>>,
}

impl Noted {
    // NCBI reference (598d8ae6): c++/include/objects/seq/seq_id_handle.hpp:300-313
    /// Notes the id `id` as NCBI read it; whether NCBI shows it otherwise than it is written, as the
    /// first id read of its handle's info gives it back (`mask_handle::handle_seq_id`).
    fn shows_otherwise(&mut self, id: &ParsedSeqId) -> bool {
        use std::collections::hash_map::Entry;
        if let Some(family) = packed_genbank_family(id) {
            let read = id.alternative();
            return *self.types.entry(family).or_insert(read) != read;
        }
        if handle_fasta_is_own(id) {
            return false;
        }
        let Some(handle) = exact_handle_key(id) else {
            return false;
        };
        match self.first.entry(handle) {
            Entry::Vacant(place) => {
                place.insert(id.clone());
                false
            }
            Entry::Occupied(first) => handle_seq_id(first.get(), id) != *id,
        }
    }

    /// Notes the ids `query` of the query read last, its own.
    fn note_query(&mut self, query: &BelievedIds) {
        let mut text = None;
        for id in &query.ids {
            let otherwise = self.shows_otherwise(id);
            // An id has one key at most.
            let Some(key) = OwnKeys::of(id).keys().first().copied() else {
                since(&mut self.misread, self.read, otherwise);
                continue;
            };
            let handle = exact_handle_key(id);
            let Some(first) = self.queries.get(&key) else {
                since(&mut self.misread, self.read, otherwise);
                let text = text.get_or_insert_with(|| text_accession(&query.ids).map(sam_name));
                let text = text.clone();
                self.queries.insert(key, FirstQuery { handle, text });
                continue;
            };
            let other_handle = handle.is_none() || first.handle != handle;
            let sam = self.sam_names_otherwise(query, first);
            since(&mut self.misread, self.read, other_handle);
            since(&mut self.aligns, self.read, otherwise);
            since(&mut self.sam, self.read, sam);
        }
    }

    // NCBI reference (598d8ae6): c++/src/objtools/format/sam_formatter.cpp:122-142
    /// Whether SAM names the query of the ids `query`, which repeats the query `first`, by another
    /// name than NCBI (`report::sam::fasta_sam_id`): NCBI asks the id of the query's Seq-loc, as
    /// its handle gives it back, for the accession of the Bioseq that the scope finds for it, the
    /// first one's (`X.1` for `gi|5|` after `gi|5|gb|X.1|`).
    fn sam_names_otherwise(&self, query: &BelievedIds, first: &FirstQuery) -> bool {
        let best = &query.best;
        if is_acc_ver(best) {
            return false;
        }
        let written = sam_name(text_accession(&query.ids).unwrap_or(best));
        if let Some(text) = &first.text {
            return *text != written;
        }
        let read = exact_handle_key(best).and_then(|handle| self.first.get(&handle));
        let named = read.map(|read| sam_name(&handle_seq_id(read, best)));
        named.unwrap_or_else(|| sam_name(best)) != written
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

/// The name of the Seq-id `id` in SAM (`report::seqid::SeqId::sam_name`).
fn sam_name(id: &ParsedSeqId) -> Box<[u8]> {
    let mut name = Vec::new();
    crate::report::seqid::SeqId::Db(id).sam_name(&mut name);
    name.into_boxed_slice()
}

impl ShownIds {
    fn noted(&self) -> MutexGuard<'_, Noted> {
        self.noted.lock().unwrap_or_else(PoisonError::into_inner)
    }

    /// Reads on to the query of the scope's number `end`: the queries added since the last call,
    /// each by its record's own ids (`record`), after the ids `records` of the `-subject` records,
    /// which the first call reads. What those ids tell of a find of several queries.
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
            noted.read = item + 1;
            if let Some(query) = record(item).and_then(|record| record.believed) {
                noted.note_query(query);
            }
        }
        noted.several(end)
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
        let ids_of = |item: usize| {
            (record(item).and_then(|found| found.believed).into_iter())
                .flat_map(|believed| &believed.ids)
        };
        (self.noted().handles).first_added(queries, id, end, ids_of)
    }

    /// Adds `written`, what the reports of a batch wrote of the finds of several queries, to what
    /// those of the batches before did; all of it.
    pub(crate) fn note_written(&self, written: SeveralWritten) -> SeveralWritten {
        let mut noted = self.noted();
        noted.written.found |= written.found;
        noted.written.described |= written.described;
        noted.written
    }
}

#[cfg(test)]
#[path = "shown_ids_tests.rs"]
mod tests;
