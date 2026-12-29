//! Whether LOSAT shows the ids of a run under `-parse_deflines` as NCBI does ([`ShownIds`]): the one
//! rule that refuses the finds which LOSAT writes since line RG-XT item qloc-ownid, in a run whose
//! other reports show an id otherwise. Every such find was refused before, so such a run is refused
//! as before.

use std::hash::BuildHasher;
use std::sync::{Mutex, MutexGuard, PoisonError};

use rustc_hash::{FxBuildHasher, FxHashMap};

use crate::blastinput::fasta_reader::believed::BelievedIds;
use crate::seqid::mask_handle::{packed_family, PackedFamily};
use crate::seqid::model::ParsedSeqId;
use crate::seqid::relation::{exact_handle_key, OwnKeys};

/// The ids of a run that LOSAT shows another way than NCBI, with a find or without:
/// - of a query that LOSAT reads as a repeat of an earlier one of its scope
///   (`query_batch::Meets::Repeat`), by an id of one accession and version (or number) in another
///   handle (`gb|X.1|` after `gb|X.1|NAMEA`), which NCBI's scope holds beside it, or with another
///   best id, which NCBI's messages show;
/// - of a handle that NCBI read before in another spelling, which the handle gives back
///   ([`handle_gives_back`]);
/// - of a query that NCBI dropped from its scope before its report, which its own id finds as a
///   database sequence;
/// - in BLASTN's archive, of a masked query whose accession without its version is bound to another
///   one, of which NCBI posts a warning that the archive holds
///   (`report::query_bioseq::check_unposted_synonyms`);
/// - in SAM without a `-query_loc` range, of a sequence written as itself whose display id finds a
///   query of which LOSAT does not tell that NCBI shows it (`report::query_bioseq::check`; under a
///   range such a sequence is refused where a row shows it).
///
/// A run without a find writes them as before (line RG-XT item query-repeat-other-handle). Two kinds
/// of finds are refused beside them, where the second of the two comes, the find or the id:
/// - of a sequence found by its Seq-align id in a `-query_loc` search: at the find's check
///   (`report::query_bioseq::check`), at a later batch's reading
///   (`query_batch::QueryScopes::add_batch_records`) or at a later reported sequence;
/// - of a `-subject` record that LOSAT refused with #2498 in every run
///   (`query_batch::SubjectFinds::resolve`, `query_batch::refused_with_2498`), or in a description line
///   that LOSAT refused or wrote with another title before
///   (`report::query_bioseq::FoundShown::wrote_before`), or at a later batch's reading.
///
/// Each format of a library call is refused as its command line alone: the finds that the
/// description lines alone write ([`FindOf::Lines`]) refuse no other format
/// (`report::query_bioseq::refuse_shown_batch`), nor their own beside an id that their reports do not
/// show another way: `emb|X.1|` that NCBI holds as `gb`, but of DELTABLAST under a range
/// ([`FindOf::refused_lines`]).
///
/// An ordinary run keeps none of it (`query_batch::QueryScopes::with_query_range`,
/// `query_batch::QueryScopes::with_subject_ids`); the library's calls of one run share theirs
/// (`query_batch::BatchScope`), as NCBI's one process does.
#[derive(Debug, Default)]
pub(crate) struct ShownIds {
    noted: Mutex<Noted>,
}

/// What the refusals of a run name ([`ShownIds`]), after the batch or the sequence that brings the
/// second of the two.
pub(crate) const REFUSED: &str =
    "comes in a run that reports a sequence found as a query and that has ids which NCBI BLAST+ \
     shows in the type, name or record that it read first";

/// The reports that write a find which LOSAT refused before.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub(crate) enum FindOf {
    /// The description lines (outfmt 0 to 4) alone.
    Lines,
    /// Those of every format.
    Reports,
}

impl FindOf {
    /// Of a find of the description lines that LOSAT refused with #2498, in a run of `program`, with a
    /// `-query_loc` range or not (`ranged`). Under a range DELTABLAST's reports show the types of the
    /// queries too: NCBI writes other statistics for `emb|X.1|` after `gb|Y.1|` of one series (NCBI
    /// BLAST+ 2.17.0, 2026-12-29), so what #2498 refused stays so beside them.
    pub(crate) fn refused_lines(program: &str, ranged: bool) -> Self {
        match program == "DELTABLAST" && ranged {
            true => Self::Reports,
            false => Self::Lines,
        }
    }
}

#[derive(Debug, Default)]
struct Noted {
    /// Whether a report wrote a find, and whether the description lines alone wrote one.
    found: bool,
    found_lines: bool,
    /// Whether an id shows another way in NCBI's reports, and whether in those with description lines:
    /// not a type, nor the letters of a name beside an accession, which they do not write, nor of two
    /// queries of one title and one sequence.
    misread: bool,
    misread_lines: bool,
    /// Whether the `-subject` records are noted.
    records: bool,
    /// Whether a query of the scope has an id of an earlier one.
    met: bool,
    /// The queries' ids that `queries` does not hold yet: read where a report wrote a find, or at the
    /// end of a scope in which a query met another, so that a run without either only lists them.
    unread: Vec<QueryId>,
    /// By the scope's key of an id (`seqid::defline_set::scope_keys`), of the first query of the
    /// scope with it: [`QueryId::written`], and the query as LOSAT shows a later one that repeats it.
    queries: FxHashMap<u64, (u64, ShownQuery)>,
    /// By [`QueryId::handle`], the first query of the scope with it, as which NCBI shows a later one.
    handles: FxHashMap<u64, ShownQuery>,
    /// The number of queries noted.
    count: usize,
    // NCBI reference (598d8ae6): c++/src/objects/seq/seq_id_tree.cpp:936-966, 1161-1185
    /// The type (`ParsedSeqId::alternative`) first read of the packed accessions of one tree, prefix,
    /// digit count and version, which keep one (GenBank, EMBL and DDBJ share a tree): of the family last
    /// asked, and of all where the run has several.
    last: Option<(PackedFamily, u8)>,
    types: FxHashMap<PackedFamily, u8>,
    /// By its key, the first id read of another handle that does not give back what it is asked by.
    first: FxHashMap<u64, ParsedSeqId>,
}

/// An id of a query that the scope holds.
#[derive(Clone, Copy, Debug)]
struct QueryId {
    /// The scope's key of the id.
    key: u64,
    /// The hash of the id and of the query's best one, as they are written.
    written: u64,
    /// The keys of the id's handle and of the best one's, by which NCBI finds the query; 0: it has none.
    handle: u64,
    best_handle: u64,
    query: ShownQuery,
    searched: bool,
    repeats: bool,
}

/// A query as the description lines show it: its number among those noted, and [`ReadAs::contents`].
#[derive(Clone, Copy, Debug)]
struct ShownQuery {
    number: usize,
    contents: u64,
}

impl ShownQuery {
    /// Whether the lines show this query and `other` alike.
    fn is_as(self, other: Self) -> bool {
        self.number == other.number || self.contents != 0 && self.contents == other.contents
    }
}

impl Noted {
    /// Reads the ids of `unread`: whether one of a searched query has the key of an earlier query's
    /// that is written another way, or is one of a repeat that the earlier query does not have.
    fn read_ids(&mut self) {
        use std::collections::hash_map::Entry;
        let (mut any, mut any_unlike) = (false, false);
        for id in self.unread.drain(..) {
            if id.handle != 0 {
                self.handles.entry(id.handle).or_insert(id.query);
            }
            let (misread, unlike) = match self.queries.entry(id.key) {
                Entry::Vacant(place) => {
                    place.insert((id.written, id.query));
                    (id.repeats, true)
                }
                Entry::Occupied(first) => {
                    let &(written, first) = first.get();
                    let shown = self.handles.get(&id.best_handle).unwrap_or(&id.query);
                    (written != id.written, !shown.is_as(first))
                }
            };
            any |= id.searched && misread;
            any_unlike |= id.searched && misread && unlike;
        }
        self.note_misread(any, any_unlike);
    }

    /// Notes, where `misread`, an id that shows another way, with `lines` in the reports with
    /// description lines too.
    fn note_misread(&mut self, misread: bool, lines: bool) {
        self.misread |= misread;
        self.misread_lines |= misread && lines;
    }

    /// Notes the id `id` as NCBI read it; `repeats`: of a query that repeats an earlier one, whose spelling
    /// the description lines of LOSAT show for it, as NCBI's do.
    fn note_spelling(&mut self, id: &ParsedSeqId, repeats: bool) {
        use std::collections::hash_map::Entry;
        // Every other id's handle gives back what it is asked by, but a patent's.
        let named = match id.textseq() {
            Some(text) => text.name.is_some(),
            None => matches!(id, ParsedSeqId::Patent(_)),
        };
        if !named {
            if let Some(family) = packed_family(id) {
                self.note_type(family, id.alternative());
            }
            return;
        }
        let Some(handle) = exact_handle_key(id) else {
            return;
        };
        match self.first.entry(handle) {
            Entry::Vacant(place) => {
                place.insert(id.clone());
            }
            Entry::Occupied(first) => {
                let misread = !handle_gives_back(id, first.get());
                let lines = !repeats && id.textseq().is_none_or(|text| text.accession.is_none());
                self.note_misread(misread, lines);
            }
        }
    }

    /// Notes the type `read` of an accession of the family `family`.
    fn note_type(&mut self, family: PackedFamily, read: u8) {
        match self.last {
            Some((last, first)) if last == family => self.note_misread(read != first, false),
            last => {
                self.types.extend(last);
                let first = *self.types.get(&family).unwrap_or(&read);
                self.note_misread(read != first, false);
                self.last = Some((family, first));
            }
        }
    }

    /// Whether a run whose reports are of the formats that `lines` tells (whether one of them writes
    /// description lines) is refused.
    fn refused(&self, lines: bool) -> bool {
        self.misread && self.found || lines && self.misread_lines && self.found_lines
    }
}

/// [`ReadAs::contents`] of a query of `program` of the title `title` and the letters `letters`. BLASTN's
/// report of a query without a hit shows how many letters it has alone (the other programs' statistics
/// follow them), so two of one title and one length are alike there; of one that has a hit, whose rows LOSAT
/// searches in the first one's letters, it is written as with #2498.
pub(crate) fn contents_of(program: &str, title: &[u8], letters: &[u8]) -> u64 {
    let shown: &[u8] = if program == "BLASTN" { &[] } else { letters };
    let hash = FxBuildHasher.hash_one((title, letters.len(), shown));
    hash.max(1)
}

/// How a query record is read of which [`QueryNotes::note`] notes the ids.
#[derive(Clone, Copy, Debug)]
pub(crate) struct ReadAs {
    /// The hash of its title and letters ([`contents_of`]); 0: not known, unlike every other query's.
    pub(crate) contents: u64,
    /// Whether a report shows it: not a record that the range skips.
    pub(crate) searched: bool,
    /// Whether it has an id of an earlier query of its scope, and whether it repeats that one.
    pub(crate) met: bool,
    pub(crate) repeats: bool,
}

/// The notes of the queries of a batch ([`ShownIds::of_queries`]).
pub(crate) struct QueryNotes<'s>(MutexGuard<'s, Noted>);

impl QueryNotes<'_> {
    /// Notes the ids of a query record that NCBI's reader adds to its scope. An id of a repeat that
    /// the earlier query does not have (`gi|7|gb|X.1|` after `gb|X.1|`) is shown another way. `keys`:
    /// the scope's keys of its ids, in their order.
    pub(crate) fn note(&mut self, query: &BelievedIds, read: ReadAs, keys: &[u64]) {
        let noted = &mut *self.0;
        noted.met |= read.met;
        let written = FxBuildHasher.hash_one(&query.best);
        let handle_of = |id: &ParsedSeqId| exact_handle_key(id).unwrap_or(0);
        let best_handle = handle_of(&query.best);
        let number = noted.count;
        noted.count += 1;
        let read_as = |id: &ParsedSeqId, key: u64, written: u64| QueryId {
            key,
            written,
            handle: handle_of(id),
            best_handle,
            query: ShownQuery {
                number,
                contents: read.contents,
            },
            searched: read.searched,
            repeats: read.repeats,
        };
        if let ([id], &[key]) = (query.ids.as_slice(), keys) {
            noted.unread.push(read_as(id, key, written));
        } else {
            // Not every id has a key.
            let each = keys.len() == query.ids.len();
            for (at, id) in query.ids.iter().enumerate() {
                let key = match each {
                    true => Some(keys[at]),
                    false => OwnKeys::of(id).keys().first().copied(),
                };
                let is_best = query.ids.len() == 1 || *id == query.best;
                let written = match is_best {
                    true => written,
                    false => FxBuildHasher.hash_one((written, id)),
                };
                noted
                    .unread
                    .extend(key.map(|key| read_as(id, key, written)));
            }
        }
        let mut ids = query.ids.iter();
        ids.for_each(|id| noted.note_spelling(id, read.repeats));
        if noted.found || noted.found_lines {
            noted.read_ids();
        }
    }
}

impl ShownIds {
    fn noted(&self) -> MutexGuard<'_, Noted> {
        self.noted.lock().unwrap_or_else(PoisonError::into_inner)
    }

    /// The notes of a batch of `count` queries ([`QueryNotes::note`]).
    pub(crate) fn of_queries(&self, count: usize) -> QueryNotes<'_> {
        let mut noted = self.noted();
        noted.unread.reserve(count);
        QueryNotes(noted)
    }

    /// The scope of the queries noted ends (`query_batch::QueryScopeSpan::Batch`).
    pub(crate) fn end_scope(&self) {
        let mut noted = self.noted();
        if std::mem::take(&mut noted.met) {
            noted.read_ids();
        }
        noted.unread.clear();
        noted.queries.clear();
        noted.handles.clear();
    }

    /// Whether the caller gives the ids of the run's `-subject` records now ([`Self::note_record`]):
    /// once a run.
    pub(crate) fn takes_records(&self) -> bool {
        !std::mem::replace(&mut self.noted().records, true)
    }

    /// Notes the ids `ids` of a `-subject` record.
    pub(crate) fn note_record(&self, ids: &[ParsedSeqId]) {
        let mut noted = self.noted();
        ids.iter().for_each(|id| noted.note_spelling(id, false));
    }

    /// Notes the ids `ids` of a database sequence that a report shows, and with `takes_query` that
    /// NCBI shows it for the reporting query, which its scope dropped; whether the run is refused
    /// there.
    pub(crate) fn refuses_sequence<'i>(
        &self,
        ids: impl Iterator<Item = &'i ParsedSeqId>,
        takes_query: bool,
    ) -> bool {
        let mut noted = self.noted();
        noted.note_misread(takes_query, true);
        ids.for_each(|id| noted.note_spelling(id, false));
        noted.refused(true)
    }

    /// Notes that the reports `of` write a find; whether they are refused there.
    pub(crate) fn refuses_find(&self, of: FindOf) -> bool {
        let mut noted = self.noted();
        match of {
            FindOf::Reports => noted.found = true,
            FindOf::Lines => noted.found_lines = true,
        }
        noted.read_ids();
        noted.refused(true)
    }

    /// Whether the run has read an id of the family `family`.
    pub(crate) fn has_read(&self, family: &PackedFamily) -> bool {
        let noted = self.noted();
        noted.types.contains_key(family) || noted.last.is_some_and(|(last, _)| last == *family)
    }

    /// Notes that an id shows another way in a report without description lines.
    pub(crate) fn note_otherwise(&self) {
        self.noted().note_misread(true, false);
    }

    /// Whether the reports are refused at a batch whose queries are noted: `lines`, whether one of
    /// them writes description lines.
    pub(crate) fn refuses_batch(&self, lines: bool) -> bool {
        self.noted().refused(lines)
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
